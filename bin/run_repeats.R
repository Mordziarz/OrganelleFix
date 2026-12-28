#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Biostrings)
  library(data.table)
})

options(scipen = 999)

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
evalue       <- as.numeric(parse_arg("--evalue", "0.001"))
word_size    <- as.integer(parse_arg("--word-size", "7"))
num_threads  <- suppressWarnings(as.integer(parse_arg("--threads", "1")))
if (is.na(num_threads) || num_threads < 1L) num_threads <- 1L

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

is_low_complexity <- function(seqs) {
  vapply(seqs, function(s) {
    n <- nchar(s)
    if (n == 0L) return(TRUE)
    acgt   <- gsub("[^ACGT]", "", s)
    n_acgt <- nchar(acgt)
    if (n_acgt == 0L || (n_acgt / n) < 0.90) return(TRUE)

    chars  <- base::strsplit(acgt, "", fixed = TRUE)[[1L]]
    counts <- tabulate(match(chars, c("A", "C", "G", "T")), nbins = 4L)
    if (max(counts) / n_acgt > 0.80) return(TRUE)

    stripped <- gsub("([ACGT]{1,3})\\1{3,}", "", acgt, perl = TRUE)
    if ((n_acgt - nchar(stripped)) / n_acgt >= 0.70) return(TRUE)

    FALSE
  }, logical(1L), USE.NAMES = FALSE)
}

canonicalize_arms <- function(dt) {
  if (nrow(dt) == 0L) return(dt)
  swap <- (dt$Start1 > dt$Start2) | (dt$Start1 == dt$Start2 & dt$End1 > dt$End2)
  if (any(swap)) {
    tmp_s <- dt$Start1[swap]
    tmp_e <- dt$End1[swap]
    dt[swap, `:=`(
      Start1 = Start2,
      End1   = End2,
      Start2 = tmp_s,
      End2   = tmp_e
    )]
  }
  dt
}

merge_blast_hsps <- function(dt, max_gap = 50, min_identity = 90, min_spacer = 20) {
  if (nrow(dt) == 0L || max_gap <= 0) return(dt)
  dt <- copy(dt)

  # Remove mirror self-BLAST duplicates (A,B)/(B,A) before chaining
  setorder(dt, Sequence, Type, Start1, End1, Start2, End2, -BitScore)
  dt <- unique(dt, by = c("Sequence", "Type", "Start1", "End1", "Start2", "End2"))
  dt[, IdentMatches := round((as.numeric(Identity) / 100) * as.numeric(Length))]

  res_list   <- list()
  result_idx <- 0L
  max_indel_diff <- min(max_gap, 15)

  for (tp in unique(dt$Type)) {
    sub_dt <- dt[Type == tp]
    is_direct <- tp %in% c("Forward", "Complement")

    for (seq_id in unique(sub_dt$Sequence)) {
      pair_dt <- sub_dt[Sequence == seq_id]
      if (is_direct) {
        setorder(pair_dt, Start1, Start2, -BitScore)
      } else {
        setorder(pair_dt, Start1, -Start2, -BitScore)
      }

      chains <- list()
      closed <- list()

      for (i in seq_len(nrow(pair_dt))) {
        nxt <- pair_dt[i]

        if (length(chains) > 0L) {
          keep_active <- logical(length(chains))
          for (ci in seq_along(chains)) {
            if ((nxt$Start1 - chains[[ci]]$End1 - 1) > max_gap) {
              closed[[length(closed) + 1L]] <- chains[[ci]]
            } else {
              keep_active[ci] <- TRUE
            }
          }
          chains <- chains[keep_active]
        }

        merged <- FALSE
        best_ci <- NA_integer_
        best_gap_sum <- Inf

        for (ci in seq_along(chains)) {
          curr <- chains[[ci]]
          gap1 <- nxt$Start1 - curr$End1 - 1
          gap2 <- if (is_direct) {
            nxt$Start2 - curr$End2 - 1
          } else {
            curr$Start2 - nxt$End2 - 1
          }

          if (gap1 >= 0 && gap2 >= 0 &&
              gap1 <= max_gap && gap2 <= max_gap &&
              abs(gap1 - gap2) <= max_indel_diff) {
            new_s1 <- min(curr$Start1, nxt$Start1)
            new_e1 <- max(curr$End1, nxt$End1)
            new_s2 <- min(curr$Start2, nxt$Start2)
            new_e2 <- max(curr$End2, nxt$End2)

            if (new_e1 < new_s2 && (new_s2 - new_e1 - 1) >= min_spacer) {
              span1    <- new_e1 - new_s1 + 1
              span2    <- new_e2 - new_s2 + 1
              new_len  <- max(span1, span2)
              new_id_m <- as.numeric(curr$IdentMatches) + as.numeric(nxt$IdentMatches)
              new_id   <- (new_id_m / new_len) * 100

              if (new_id >= min_identity && (gap1 + gap2) < best_gap_sum) {
                best_gap_sum <- gap1 + gap2
                best_ci <- ci
              }
            }
          }
        }

        if (!is.na(best_ci)) {
          curr <- chains[[best_ci]]
          new_s1 <- min(curr$Start1, nxt$Start1)
          new_e1 <- max(curr$End1, nxt$End1)
          new_s2 <- min(curr$Start2, nxt$Start2)
          new_e2 <- max(curr$End2, nxt$End2)
          span1  <- new_e1 - new_s1 + 1
          span2  <- new_e2 - new_s2 + 1
          new_len  <- max(span1, span2)
          new_id_m <- as.numeric(curr$IdentMatches) + as.numeric(nxt$IdentMatches)

          curr$Start1       <- as.integer(new_s1)
          curr$End1         <- as.integer(new_e1)
          curr$Start2       <- as.integer(new_s2)
          curr$End2         <- as.integer(new_e2)
          curr$Length       <- as.numeric(new_len)
          curr$Identity     <- (new_id_m / new_len) * 100
          curr$IdentMatches <- new_id_m
          curr$Mismatches   <- as.numeric(curr$Mismatches) + as.numeric(nxt$Mismatches)
          curr$GapOpens     <- as.numeric(curr$GapOpens) + as.numeric(nxt$GapOpens) + 1
          curr$BitScore     <- as.numeric(curr$BitScore) + as.numeric(nxt$BitScore)
          curr$Evalue       <- min(as.numeric(curr$Evalue), as.numeric(nxt$Evalue))
          chains[[best_ci]] <- curr
          merged <- TRUE
        }

        if (!merged) {
          chains[[length(chains) + 1L]] <- nxt
        }
      }

      all_rows <- c(closed, chains)
      result_idx <- result_idx + 1L
      res_list[[result_idx]] <- rbindlist(all_rows, fill = TRUE)
    }
  }

  if (length(res_list) == 0L) return(dt[0L])
  out <- rbindlist(res_list, fill = TRUE)
  out[, IdentMatches := NULL]
  out
}

deduplicate_repeat_pairs_overlap <- function(dt, min_overlap = 0.70) {
  if (nrow(dt) <= 1L) return(dt)
  dt <- copy(dt)
  dt <- canonicalize_arms(dt)

  type_prio <- c("Palindromic" = 1L, "Forward" = 2L, "Reverse" = 3L, "Complement" = 4L)
  dt[, TypePrio := type_prio[Type]]
  dt[is.na(TypePrio), TypePrio := 5L]

  setorder(dt, -BitScore, -Length, -Identity, TypePrio, Start1, Start2)

  n_rows <- nrow(dt)
  s1 <- dt$Start1; e1 <- dt$End1
  s2 <- dt$Start2; e2 <- dt$End2

  keep_flags <- logical(n_rows)
  kept_s1 <- integer(n_rows); kept_e1 <- integer(n_rows)
  kept_s2 <- integer(n_rows); kept_e2 <- integer(n_rows)
  n_kept <- 0L

  for (i in seq_len(n_rows)) {
    if (n_kept == 0L) {
      n_kept <- 1L
      keep_flags[i] <- TRUE
      kept_s1[1L] <- s1[i]; kept_e1[1L] <- e1[i]
      kept_s2[1L] <- s2[i]; kept_e2[1L] <- e2[i]
      next
    }

    idx_k <- seq_len(n_kept)
    ks1 <- kept_s1[idx_k]; ke1 <- kept_e1[idx_k]
    ks2 <- kept_s2[idx_k]; ke2 <- kept_e2[idx_k]

    ov1 <- pmin(e1[i], ke1) - pmax(s1[i], ks1) + 1
    ov2 <- pmin(e2[i], ke2) - pmax(s2[i], ks2) + 1

    len1_max <- pmax(e1[i] - s1[i] + 1, ke1 - ks1 + 1)
    len2_max <- pmax(e2[i] - s2[i] + 1, ke2 - ks2 + 1)

    is_dup <- any(
      ov1 > 0 & ov2 > 0 &
        (ov1 / len1_max) >= min_overlap &
        (ov2 / len2_max) >= min_overlap
    )

    if (!is_dup) {
      n_kept <- n_kept + 1L
      keep_flags[i] <- TRUE
      kept_s1[n_kept] <- s1[i]; kept_e1[n_kept] <- e1[i]
      kept_s2[n_kept] <- s2[i]; kept_e2[n_kept] <- e2[i]
    }
  }

  out <- dt[keep_flags]
  out[, TypePrio := NULL]
  out[]
}

find_repeats_4types_blast <- function(fasta_path, min_len, min_identity, evalue,
                                      word_size, min_spacer, max_gap) {
  raw_data <- readDNAStringSet(fasta_path)
  if (length(raw_data) == 0L) return(list(dt = data.table(), n_seqs = 0L))

  all_seq_results <- list()
  outfmt <- "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"
  expected_columns <- c(
    "Query", "Subject", "Identity", "Length", "Mismatches", "GapOpens",
    "qstart", "qend", "sstart", "send", "Evalue", "BitScore"
  )
  pre_merge_min_len <- max(20, floor(min_len * 0.6))

  for (seq_idx in seq_along(raw_data)) {
    genome_seq <- raw_data[seq_idx]
    seq_id <- names(genome_seq)
    if (is.null(seq_id) || is.na(seq_id) || !nzchar(trimws(seq_id))) {
      seq_id <- paste0("seq_", seq_idx)
    } else {
      seq_id <- sub("\\s+.*$", "", trimws(seq_id))
    }
    names(genome_seq) <- seq_id

    seq_str <- toupper(as.character(genome_seq[[1L]]))
    n <- nchar(seq_str)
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

    tryCatch({
      for (tp in names(seqs)) {
        subject_seq <- seqs[[tp]]
        names(subject_seq) <- paste0(seq_id, "_", tp)

        subject_tmp <- tempfile(fileext = ".fasta")
        blast_out   <- tempfile(fileext = ".tsv")
        blast_err   <- tempfile(fileext = ".err")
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
              "-outfmt", shQuote(outfmt),
              "-out", shQuote(blast_out)
            ),
            stdout = FALSE,
            stderr = blast_err
          ),
          error = function(e) 127L
        )

        err_msg <- if (file.exists(blast_err) && file.info(blast_err)$size > 0) {
          paste(readLines(blast_err, warn = FALSE), collapse = " | ")
        } else ""
        unlink(c(subject_tmp, blast_err))

        if (status != 0L || !file.exists(blast_out) ||
            is.na(file.info(blast_out)$size) || file.info(blast_out)$size == 0) {
          if (status != 0L) {
            warning(sprintf("[REPEATS] blastn exited with status %d for %s (%s): %s", status, seq_id, tp, err_msg))
          }
          unlink(blast_out)
          next
        }

        dt <- tryCatch(fread(blast_out, header = FALSE, sep = "\t", showProgress = FALSE),
                       error = function(e) data.table())
        unlink(blast_out)
        if (nrow(dt) == 0L || ncol(dt) != length(expected_columns)) next

        setnames(dt, expected_columns)
        dt <- dt[Length >= pre_merge_min_len & Identity >= min_identity]
        if (nrow(dt) == 0L) next

        dt[, `:=`(Start1 = as.integer(pmin(qstart, qend)), End1 = as.integer(pmax(qstart, qend)))]
        if (tp %in% c("Reverse", "Palindromic")) {
          dt[, `:=`(
            Start2 = as.integer(n - pmax(sstart, send) + 1L),
            End2   = as.integer(n - pmin(sstart, send) + 1L)
          )]
        } else {
          dt[, `:=`(Start2 = as.integer(pmin(sstart, send)), End2 = as.integer(pmax(sstart, send)))]
        }

        dt <- dt[!(Start1 == Start2 & End1 == End2)]
        if (nrow(dt) == 0L) next

        dt <- canonicalize_arms(dt)
        dt[, Gap := Start2 - End1 - 1L]
        dt <- dt[Gap >= min_spacer]
        if (nrow(dt) == 0L) next

        dt[, `:=`(Type = tp, Sequence = seq_id)]
        type_results[[tp]] <- dt
      }
    }, finally = unlink(query_tmp))

    if (length(type_results) == 0L) next

    seq_dt <- rbindlist(type_results, fill = TRUE)
    n_raw  <- nrow(seq_dt)

    seq_dt <- merge_blast_hsps(
      seq_dt,
      max_gap      = max_gap,
      min_identity = min_identity,
      min_spacer   = min_spacer
    )
    if (nrow(seq_dt) == 0L) next

    seq_dt <- canonicalize_arms(seq_dt)
    seq_dt[, Gap := Start2 - End1 - 1L]
    seq_dt <- seq_dt[Gap >= min_spacer & Length >= min_len & Identity >= min_identity]
    if (nrow(seq_dt) == 0L) next

    n_pre_lc <- nrow(seq_dt)
    arm1_seq <- substring(seq_str, seq_dt$Start1, seq_dt$End1)
    arm2_seq <- substring(seq_str, seq_dt$Start2, seq_dt$End2)
    lc_mask  <- is_low_complexity(arm1_seq) | is_low_complexity(arm2_seq)
    seq_dt   <- seq_dt[!lc_mask]
    n_lc_drop <- n_pre_lc - nrow(seq_dt)
    if (nrow(seq_dt) == 0L) {
      cat(sprintf("[REPEATS] %s: %d raw hits -> all filtered as low-complexity/SSR.\n", seq_id, n_raw))
      next
    }

    n_pre_dedup <- nrow(seq_dt)
    seq_dt      <- deduplicate_repeat_pairs_overlap(seq_dt, min_overlap = 0.70)
    n_dup_drop  <- n_pre_dedup - nrow(seq_dt)

    cat(sprintf(
      "[REPEATS] %s: %d raw -> %d after merge -> -%d low-complexity/SSR -> -%d overlapping/cross-type dup -> %d final.\n",
      seq_id, n_raw, n_pre_lc, n_lc_drop, n_dup_drop, nrow(seq_dt)
    ))

    seq_dt[, Orientation := fifelse(Type %in% c("Forward", "Complement"), "Direct", "Inverted")]

    all_seq_results[[seq_idx]] <- seq_dt[, .(
      Sequence, Type, Orientation,
      Start1, End1, Start2, End2,
      Length   = as.integer(round(Length)),
      Identity = round(Identity, 3),
      Mismatches, GapOpens, Gap, Evalue, BitScore
    )]
  }

  if (length(all_seq_results) == 0L) return(list(dt = data.table(), n_seqs = length(raw_data)))
  final_dt <- rbindlist(all_seq_results, fill = TRUE)
  setorder(final_dt, Sequence, Type, Start1, Start2)
  list(dt = final_dt, n_seqs = length(raw_data))
}

cat(sprintf(
  "[REPEATS] Running BLAST detection for %s (min_len=%g, min_id=%g, max_gap=%g, min_spacer=%g, evalue=%g)...\n",
  sample_id, min_len, min_identity, max_gap, min_spacer, evalue
))

res_obj      <- find_repeats_4types_blast(fasta_file, min_len, min_identity, evalue, word_size, min_spacer, max_gap)
repeats_dt   <- res_obj$dt
n_fasta_seqs <- res_obj$n_seqs

if (nrow(repeats_dt) > 0L && !is.null(gff_file) && file.exists(gff_file) && file.info(gff_file)$size > 0) {
  bed_dt <- tryCatch(
    fread(gff_file, sep = "\t", header = FALSE, quote = "", fill = TRUE, showProgress = FALSE),
    error = function(e) data.table()
  )

  if (nrow(bed_dt) > 0L && ncol(bed_dt) >= 4L) {
    gff_genes <- data.table(
      ID    = as.character(bed_dt$V1),
      Name  = as.character(bed_dt$V4),
      Type  = if (ncol(bed_dt) >= 5L) as.character(bed_dt$V5) else "gene",
      start = suppressWarnings(as.numeric(bed_dt$V2)) + 1,
      end   = suppressWarnings(as.numeric(bed_dt$V3))
    )[!is.na(start) & !is.na(end)]
  } else {
    gff_genes <- data.table(ID = character(), Name = character(), Type = character(), start = numeric(), end = numeric())
  }

  get_gene_context <- function(start_pos, end_pos, gff_subset) {
    res <- character(length(start_pos))
    if (nrow(gff_subset) == 0L) return(rep("Not Provided", length(start_pos)))

    exonic_dt      <- gff_subset[tolower(Type) %in% c("cds", "trna", "rrna")]
    gene_dt        <- gff_subset[tolower(Type) == "gene"]
    exon_names_low <- unique(tolower(exonic_dt$Name))

    # Build flanking gene table: all 'gene' spans PLUS orphan CDS/tRNA/rRNA without a parent 'gene' row
    if (nrow(gene_dt) > 0L) {
      if (nrow(exonic_dt) > 0L) {
        is_orphan <- vapply(seq_len(nrow(exonic_dt)), function(k) {
          !any(gene_dt$start <= exonic_dt$start[k] & gene_dt$end >= exonic_dt$end[k])
        }, logical(1L))
        flank_dt <- rbindlist(list(gene_dt, exonic_dt[is_orphan]), use.names = TRUE, fill = TRUE)
      } else {
        flank_dt <- gene_dt
      }
    } else {
      flank_dt <- gff_subset
    }

    for (i in seq_along(start_pos)) {
      s <- min(start_pos[i], end_pos[i])
      e <- max(start_pos[i], end_pos[i])
      if (is.na(s) || is.na(e)) { res[i] <- NA_character_; next }

      ov_ex <- if (nrow(exonic_dt) > 0L) exonic_dt[start <= e & end >= s] else exonic_dt
      if (nrow(ov_ex) > 0L) {
        res[i] <- paste(unique(paste0(ov_ex$Name, " (", ov_ex$Type, ")")), collapse = ", ")
        next
      }

      ov_gn <- if (nrow(gene_dt) > 0L) gene_dt[start <= e & end >= s] else gff_subset[start <= e & end >= s]
      if (nrow(ov_gn) > 0L) {
        lbl <- ifelse(tolower(ov_gn$Name) %in% exon_names_low, paste0(ov_gn$Name, " (Intron)"), ov_gn$Name)
        res[i] <- paste(unique(lbl), collapse = ", ")
        next
      }

      left_genes  <- flank_dt[end < s]
      right_genes <- flank_dt[start > e]
      left_name   <- if (nrow(left_genes) > 0L) left_genes[which.max(end)]$Name else "Start"
      right_name  <- if (nrow(right_genes) > 0L) right_genes[which.min(start)]$Name else "End"
      res[i] <- paste0("Intergenic (", left_name, " - ", right_name, ")")
    }
    res
  }

  allow_single_fallback <- (n_fasta_seqs == 1L && uniqueN(gff_genes$ID) == 1L)
  for (seq_id in unique(repeats_dt$Sequence)) {
    chrom_subset <- gff_genes[ID == seq_id]
    if (nrow(chrom_subset) == 0L && allow_single_fallback) chrom_subset <- gff_genes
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
    Length = integer(), Identity = numeric(), Mismatches = numeric(), GapOpens = numeric(),
    Gap = numeric(), Evalue = numeric(), BitScore = numeric(),
    Context1 = character(), Context2 = character()
  )
}

out_name <- paste0(sample_id, "_repeats_results.csv")
fwrite(repeats_dt, out_name, sep = ",", na = "NA")
cat(sprintf("[REPEATS] Completed %s: %d repeat pairs saved to %s\n", sample_id, nrow(repeats_dt), out_name))
