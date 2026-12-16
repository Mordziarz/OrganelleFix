#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Biostrings)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

parse_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0L) return(default)
  if (length(idx) > 1L) stop("Argument provided multiple times: ", flag, call. = FALSE)
  if (idx == length(args) || startsWith(args[idx + 1L], "--")) {
    stop("Missing value for argument: ", flag, call. = FALSE)
  }
  args[idx + 1L]
}

fasta_file   <- parse_arg("--fasta")
gff_file     <- parse_arg("--gff")
sample_id    <- parse_arg("--sample-id")
min_len      <- as.numeric(parse_arg("--min-len", "30"))
min_identity <- as.numeric(parse_arg("--min-identity", "90"))
max_gap      <- as.numeric(parse_arg("--max-gap", "50"))
min_spacer   <- as.numeric(parse_arg("--min-spacer", "20"))
evalue       <- as.numeric(parse_arg("--evalue", "1000"))
word_size    <- as.integer(parse_arg("--word-size", "7"))
num_threads  <- max(1L, as.integer(parse_arg("--threads", "1")))

if (is.null(fasta_file) || !nzchar(fasta_file) || !file.exists(fasta_file) || dir.exists(fasta_file)) {
  stop("Error: FASTA file not found: ", fasta_file, call. = FALSE)
}
fasta_file <- normalizePath(fasta_file, mustWork = TRUE)

if (is.null(sample_id) || !nzchar(sample_id)) {
  sample_id <- sub("\\.[^.]+$", "", basename(fasta_file))
}
if (grepl("[/\\\\]", sample_id)) {
  stop("Error: sample-id must not contain directory separators.", call. = FALSE)
}

if (!is.null(gff_file) && !nzchar(gff_file)) gff_file <- NULL
if (!is.null(gff_file)) {
  if (!file.exists(gff_file) || dir.exists(gff_file)) {
    stop("Error: BED annotation file not found: ", gff_file, call. = FALSE)
  }
  gff_file <- normalizePath(gff_file, mustWork = TRUE)
}

blastn_path <- Sys.which("blastn")
if (!nzchar(blastn_path)) {
  stop("Error: blastn was not found in PATH.", call. = FALSE)
}

deduplicate_repeat_pairs <- function(dt) {
  if (nrow(dt) == 0L) return(dt)
  dt <- copy(dt)

  locus1_first <- (dt$Start1 < dt$Start2) | (dt$Start1 == dt$Start2 & dt$End1 <= dt$End2)
  dt[, `:=`(
    PairStart1 = ifelse(locus1_first, Start1, Start2),
    PairEnd1   = ifelse(locus1_first, End1, End2),
    PairStart2 = ifelse(locus1_first, Start2, Start1),
    PairEnd2   = ifelse(locus1_first, End2, End1)
  )]
  dt[, PairKey := paste(Sequence, Type, PairStart1, PairEnd1, PairStart2, PairEnd2, sep = "|")]
  setorder(dt, PairKey, -BitScore, -Length, -Identity, Evalue)
  dt <- unique(dt, by = "PairKey")
  dt[, c("PairStart1", "PairEnd1", "PairStart2", "PairEnd2", "PairKey") := NULL]
  dt[]
}

merge_blast_hsps <- function(dt, max_gap = 50) {
  if (nrow(dt) == 0L) return(dt)
  dt <- copy(dt)
  setorder(dt, Type, Sequence, Start1, Start2)

  res_list <- list()
  result_idx <- 0L

  for (tp in unique(dt$Type)) {
    sub_dt <- dt[Type == tp]
    for (seq_id in unique(sub_dt$Sequence)) {
      pair_dt <- sub_dt[Sequence == seq_id]
      setorder(pair_dt, Start1, Start2)

      merged_rows <- list()
      curr <- pair_dt[1L]

      if (nrow(pair_dt) > 1L) {
        for (i in 2:nrow(pair_dt)) {
          nxt <- pair_dt[i]
          gap1 <- nxt$Start1 - curr$End1 - 1
          gap2 <- if (tp %in% c("Forward", "Complement")) {
            nxt$Start2 - curr$End2 - 1
          } else {
            curr$Start2 - nxt$End2 - 1
          }

          compatible <- (
            gap1 >= 0 && gap2 >= 0 &&
              gap1 <= max_gap && gap2 <= max_gap &&
              abs(gap1 - gap2) <= max_gap
          )

          if (compatible) {
            old_length <- as.numeric(curr$Length)
            next_length <- as.numeric(nxt$Length)
            combined_length <- old_length + next_length
            if (combined_length > 0) {
              curr$Identity <- (as.numeric(curr$Identity) * old_length +
                                  as.numeric(nxt$Identity) * next_length) / combined_length
            }
            curr$Length     <- combined_length
            curr$Mismatches <- as.numeric(curr$Mismatches) + as.numeric(nxt$Mismatches)
            curr$GapOpens   <- as.numeric(curr$GapOpens) + as.numeric(nxt$GapOpens)
            curr$BitScore   <- as.numeric(curr$BitScore) + as.numeric(nxt$BitScore)
            curr$Evalue     <- min(as.numeric(curr$Evalue), as.numeric(nxt$Evalue))
            curr$Start1     <- min(curr$Start1, nxt$Start1)
            curr$End1       <- max(curr$End1, nxt$End1)
            curr$Start2     <- min(curr$Start2, nxt$Start2)
            curr$End2       <- max(curr$End2, nxt$End2)
          } else {
            merged_rows[[length(merged_rows) + 1L]] <- curr
            curr <- nxt
          }
        }
      }

      merged_rows[[length(merged_rows) + 1L]] <- curr
      result_idx <- result_idx + 1L
      res_list[[result_idx]] <- rbindlist(merged_rows, fill = TRUE)
    }
  }

  if (length(res_list) == 0L) return(dt[0L])
  rbindlist(res_list, fill = TRUE)
}

find_repeats_4types_blast <- function(fasta_path, min_len, min_identity, evalue,
                                      word_size, min_spacer, max_gap, num_threads) {
  raw_data <- readDNAStringSet(fasta_path)
  if (length(raw_data) == 0L) return(data.table())

  all_seq_results <- list()
  outfmt <- "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"
  expected_columns <- c(
    "Query", "Subject", "Identity", "Length", "Mismatches", "GapOpens",
    "qstart", "qend", "sstart", "send", "Evalue", "BitScore"
  )

  for (seq_idx in seq_along(raw_data)) {
    genome_seq <- raw_data[seq_idx]
    seq_id <- names(genome_seq)
    if (is.null(seq_id) || is.na(seq_id) || !nzchar(trimws(seq_id))) {
      seq_id <- paste0("seq_", seq_idx)
    } else {
      seq_id <- sub("\\s+.*$", "", trimws(seq_id))
    }
    names(genome_seq) <- seq_id

    n <- width(genome_seq)[1L]
    if (n < min_len) next

    seqs <- list(
      Forward     = genome_seq,
      Reverse     = reverse(genome_seq),
      Complement  = complement(genome_seq),
      Palindromic = reverseComplement(genome_seq)
    )

    query_tmp <- tempfile(fileext = ".fasta")
    writeXStringSet(genome_seq, query_tmp)
    type_results <- list()

    for (tp in names(seqs)) {
      subject_seq <- seqs[[tp]]
      names(subject_seq) <- paste0(seq_id, "_", tp)

      subject_tmp <- tempfile(fileext = ".fasta")
      blast_out   <- tempfile(fileext = ".tsv")
      writeXStringSet(subject_seq, subject_tmp)

      status <- tryCatch(
        system2(
          blastn_path,
          args = c(
            "-query", shQuote(normalizePath(query_tmp)),
            "-subject", shQuote(normalizePath(subject_tmp)),
            "-task", "blastn-short",
            "-word_size", as.character(word_size),
            "-evalue", as.character(evalue),
            "-strand", "plus",
            "-dust", "no",
            "-soft_masking", "false",
            "-num_threads", as.character(num_threads),
            "-outfmt", shQuote(outfmt),
            "-out", shQuote(blast_out)
          ),
          stdout = FALSE,
          stderr = FALSE
        ),
        error = function(e) 127L
      )

      unlink(subject_tmp)
      if (status != 0L || !file.exists(blast_out) || is.na(file.info(blast_out)$size) || file.info(blast_out)$size == 0) {
        unlink(blast_out)
        next
      }

      dt <- tryCatch(fread(blast_out, header = FALSE, sep = "\t", showProgress = FALSE),
                     error = function(e) data.table())
      unlink(blast_out)
      if (nrow(dt) == 0L || ncol(dt) != length(expected_columns)) next

      setnames(dt, expected_columns)
      dt <- dt[Length >= min_len & Identity >= min_identity]
      if (nrow(dt) == 0L) next

      dt[, `:=`(Start1 = pmin(qstart, qend), End1 = pmax(qstart, qend))]
      if (tp %in% c("Reverse", "Palindromic")) {
        dt[, `:=`(Start2 = n - pmax(sstart, send) + 1, End2 = n - pmin(sstart, send) + 1)]
      } else {
        dt[, `:=`(Start2 = pmin(sstart, send), End2 = pmax(sstart, send))]
      }

      dt <- dt[!(Start1 == Start2 & End1 == End2)]
      if (nrow(dt) == 0L) next

      dt[, Gap := fifelse(End1 < Start2, Start2 - End1 - 1,
                          fifelse(End2 < Start1, Start1 - End2 - 1, -1))]
      dt <- dt[Gap >= min_spacer]
      if (nrow(dt) == 0L) next

      dt[, `:=`(Type = tp, Sequence = seq_id)]
      type_results[[tp]] <- dt
    }

    unlink(query_tmp)
    if (length(type_results) == 0L) next

    seq_dt <- rbindlist(type_results, fill = TRUE)
    seq_dt <- merge_blast_hsps(seq_dt, max_gap = max_gap)
    if (nrow(seq_dt) == 0L) next

    seq_dt[, Gap := fifelse(End1 < Start2, Start2 - End1 - 1,
                            fifelse(End2 < Start1, Start1 - End2 - 1, -1))]
    seq_dt <- seq_dt[Gap >= min_spacer]
    if (nrow(seq_dt) == 0L) next

    seq_dt <- deduplicate_repeat_pairs(seq_dt)
    seq_dt[, Orientation := fifelse(Type %in% c("Forward", "Complement"), "Direct", "Inverted")]

    all_seq_results[[seq_idx]] <- seq_dt[, .(
      Sequence, Type, Orientation,
      Start1, End1, Start2, End2,
      Length, Identity = round(Identity, 3), Mismatches, GapOpens,
      Gap, Evalue, BitScore
    )]
  }

  if (length(all_seq_results) == 0L) return(data.table())
  final_dt <- rbindlist(all_seq_results, fill = TRUE)
  setorder(final_dt, Sequence, Type, Start1, Start2)
  final_dt
}

cat(sprintf(
  "[REPEATS] Running BLAST detection for %s (min_len=%g, min_id=%g, max_gap=%g, min_spacer=%g, threads=%d)...\n",
  sample_id, min_len, min_identity, max_gap, min_spacer, num_threads
))

repeats_dt <- find_repeats_4types_blast(
  fasta_file, min_len, min_identity, evalue, word_size, min_spacer, max_gap, num_threads
)

if (nrow(repeats_dt) > 0L && !is.null(gff_file) && file.exists(gff_file) && file.info(gff_file)$size > 0) {
  bed_dt <- tryCatch(
    fread(gff_file, sep = "\t", header = FALSE, quote = "", fill = TRUE, showProgress = FALSE),
    error = function(e) data.table()
  )

  if (nrow(bed_dt) > 0L && ncol(bed_dt) >= 4L) {
    gff_genes <- data.table(
      ID    = as.character(bed_dt$V1),
      Name  = as.character(bed_dt$V4),
      start = suppressWarnings(as.numeric(bed_dt$V2)) + 1,
      end   = suppressWarnings(as.numeric(bed_dt$V3))
    )[!is.na(start) & !is.na(end)]
  } else {
    gff_genes <- data.table(ID = character(), Name = character(), start = numeric(), end = numeric())
  }

  get_gene_context <- function(start_pos, end_pos, gff_subset) {
    res <- character(length(start_pos))
    if (nrow(gff_subset) == 0L) return(rep("Not Provided", length(start_pos)))

    for (i in seq_along(start_pos)) {
      s <- min(start_pos[i], end_pos[i])
      e <- max(start_pos[i], end_pos[i])
      if (is.na(s) || is.na(e)) { res[i] <- NA_character_; next }

      overlapped <- gff_subset[start <= e & end >= s]
      if (nrow(overlapped) > 0L) {
        res[i] <- paste(unique(overlapped$Name), collapse = ", ")
      } else {
        left_genes  <- gff_subset[end < s]
        right_genes <- gff_subset[start > e]
        left_name   <- if (nrow(left_genes) > 0L) left_genes[which.max(end)]$Name else "Start"
        right_name  <- if (nrow(right_genes) > 0L) right_genes[which.min(start)]$Name else "End"
        res[i] <- paste0("Intergenic (", left_name, " - ", right_name, ")")
      }
    }
    res
  }

  for (seq_id in unique(repeats_dt$Sequence)) {
    chrom_subset <- gff_genes[ID == seq_id]
    if (nrow(chrom_subset) == 0L) chrom_subset <- gff_genes
    seq_rows <- which(repeats_dt$Sequence == seq_id)
    repeats_dt[seq_rows, Context1 := get_gene_context(Start1, End1, chrom_subset)]
    repeats_dt[seq_rows, Context2 := get_gene_context(Start2, End2, chrom_subset)]
  }
} else if (nrow(repeats_dt) > 0L) {
  repeats_dt[, `:=`(Context1 = "Not Provided", Context2 = "Not Provided")]
} else {
  repeats_dt <- data.table(
    Sequence = character(), Type = character(), Orientation = character(),
    Start1 = numeric(), End1 = numeric(), Start2 = numeric(), End2 = numeric(),
    Length = numeric(), Identity = numeric(), Mismatches = numeric(), GapOpens = numeric(),
    Gap = numeric(), Evalue = numeric(), BitScore = numeric(),
    Context1 = character(), Context2 = character()
  )
}

out_name <- paste0(sample_id, "_repeats_results.csv")
fwrite(repeats_dt, out_name, sep = ",", na = "NA")
cat(sprintf("[REPEATS] Completed %s: %d repeat pairs saved to %s\n", sample_id, nrow(repeats_dt), out_name))
