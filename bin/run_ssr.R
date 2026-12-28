#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

options(scipen = 999)

args <- commandArgs(trailingOnly = TRUE)

parse_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) > 0L && idx[1L] < length(args)) return(args[idx[1L] + 1L])
  default
}

fasta_file <- parse_arg("--fasta")
gff_file   <- parse_arg("--gff")
sample_id  <- parse_arg("--sample-id", "sample")

min_reps <- c(
  Mono  = as.integer(parse_arg("--min-mono", "12")),
  Di    = as.integer(parse_arg("--min-di", "6")),
  Tri   = as.integer(parse_arg("--min-tri", "4")),
  Tetra = as.integer(parse_arg("--min-tetra", "3")),
  Penta = as.integer(parse_arg("--min-penta", "3")),
  Hexa  = as.integer(parse_arg("--min-hexa", "3"))
)

if (is.null(fasta_file) || !file.exists(fasta_file)) {
  stop("FASTA file not found: ", fasta_file, call. = FALSE)
}

empty_ssr_dt <- function() {
  data.table(
    ID = character(),
    Class = character(),
    Base = character(),
    Start = integer(),
    End = integer(),
    Len = integer(),
    Count = integer(),
    SSR = character(),
    Gene_Context = character()
  )
}

analyze_ssr_fast <- function(fasta_path, min_reps) {
  lines <- readLines(fasta_path, warn = FALSE)
  header_indices <- grep("^>", lines)
  if (length(header_indices) == 0L) return(empty_ssr_dt()[, !"Gene_Context"])

  class_names <- c("Mono", "Di", "Tri", "Tetra", "Penta", "Hexa")
  all_results <- list()
  res_idx <- 0L

  for (h in seq_along(header_indices)) {
    start_idx <- header_indices[h]
    end_idx   <- if (h < length(header_indices)) header_indices[h + 1L] - 1L else length(lines)
    if (start_idx >= end_idx) next

    raw_id   <- sub("^>", "", lines[start_idx])
    seq_id   <- strsplit(trimws(raw_id), "\\s+")[[1L]][1L]
    full_seq <- toupper(gsub("\\s+", "", paste(lines[(start_idx + 1L):end_idx], collapse = "")))
    n        <- nchar(full_seq)
    if (n == 0L) next

    for (m_len in 1:6) {
      cls      <- class_names[m_len]
      req_reps <- min_reps[[cls]]
      if (is.na(req_reps) || req_reps < 2L || n < m_len * req_reps) next

      pat <- sprintf("(?=(([ACGT]{%d})\\2{%d,}))", m_len, req_reps - 1L)
      m   <- gregexpr(pat, full_seq, perl = TRUE)[[1L]]
      if (length(m) == 1L && m[1L] == -1L) next

      cap_start <- attr(m, "capture.start")[, 1L]
      cap_len   <- attr(m, "capture.length")[, 1L]
      motifs    <- substring(full_seq, cap_start, cap_start + m_len - 1L)

      if (m_len > 1L) {
        is_primitive <- !grepl("^(.+)\\1+$", motifs, perl = TRUE)
        cap_start <- cap_start[is_primitive]
        cap_len   <- cap_len[is_primitive]
        motifs    <- motifs[is_primitive]
      }
      if (length(cap_start) == 0L) next

      ends <- cap_start + cap_len - 1L
      res_idx <- res_idx + 1L
      all_results[[res_idx]] <- data.table(
        ID        = seq_id,
        Class     = cls,
        Motif_Len = m_len,
        Base      = motifs,
        Start     = as.integer(cap_start),
        End       = as.integer(ends),
        Len       = as.integer(cap_len),
        Count     = as.integer(cap_len / m_len),
        SSR       = substring(full_seq, cap_start, ends)
      )
    }
  }

  if (res_idx == 0L) return(empty_ssr_dt()[, !"Gene_Context"])

  dt <- rbindlist(all_results)
  setorder(dt, ID, -Len, Motif_Len, Start)

  kept_list <- list()
  k_idx <- 0L

  for (curr_id in unique(dt$ID)) {
    sub_dt <- dt[ID == curr_id]
    n_rows <- nrow(sub_dt)
    starts <- sub_dt$Start
    ends   <- sub_dt$End

    keep_flags <- logical(n_rows)
    kept_s <- integer(0)
    kept_e <- integer(0)

    for (i in seq_len(n_rows)) {
      s_i <- starts[i]
      e_i <- ends[i]
      if (length(kept_s) == 0L || !any(kept_s <= e_i & kept_e >= s_i)) {
        keep_flags[i] <- TRUE
        kept_s <- c(kept_s, s_i)
        kept_e <- c(kept_e, e_i)
      }
    }

    k_idx <- k_idx + 1L
    kept_list[[k_idx]] <- sub_dt[keep_flags]
  }

  final_dt <- rbindlist(kept_list)
  setorder(final_dt, ID, Start)
  final_dt[, Motif_Len := NULL]
  final_dt
}

cat(sprintf("[SSR] Analyzing sample %s (thresholds: %s)...\n",
            sample_id, paste(names(min_reps), min_reps, sep = "=", collapse = ", ")))

ssr_results <- analyze_ssr_fast(fasta_file, min_reps)

if (nrow(ssr_results) > 0L && !is.null(gff_file) && file.exists(gff_file) && file.info(gff_file)$size > 0) {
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

  get_gene_context_chr <- function(start_pos, end_pos, chr_genes) {
    res <- character(length(start_pos))
    if (nrow(chr_genes) == 0L) return(rep("Not Provided", length(start_pos)))

    exonic_dt      <- chr_genes[tolower(Type) %in% c("cds", "trna", "rrna")]
    gene_dt        <- chr_genes[tolower(Type) == "gene"]
    pseudo_dt      <- chr_genes[tolower(Type) %in% c("pseudogene", "pseudo")]
    exon_names_low <- unique(tolower(exonic_dt$Name))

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
      flank_dt <- if (nrow(exonic_dt) > 0L) exonic_dt else chr_genes[!(tolower(Type) %in% c("pseudogene", "pseudo"))]
    }

    for (i in seq_along(start_pos)) {
      s <- min(start_pos[i], end_pos[i])
      e <- max(start_pos[i], end_pos[i])

      ov_ex <- if (nrow(exonic_dt) > 0L) exonic_dt[start <= e & end >= s] else exonic_dt
      if (nrow(ov_ex) > 0L) {
        res[i] <- paste(unique(paste0(ov_ex$Name, " (", ov_ex$Type, ")")), collapse = ", ")
        next
      }

      if (nrow(gene_dt) > 0L) {
        ov_gn <- gene_dt[start <= e & end >= s]
        if (nrow(ov_gn) > 0L) {
          lbl <- ifelse(tolower(ov_gn$Name) %in% exon_names_low, paste0(ov_gn$Name, " (Intron)"), ov_gn$Name)
          res[i] <- paste(unique(lbl), collapse = ", ")
          next
        }
      }

      if (nrow(pseudo_dt) > 0L) {
        ov_ps <- pseudo_dt[start <= e & end >= s]
        if (nrow(ov_ps) > 0L) {
          res[i] <- paste(unique(paste0(ov_ps$Name, " (pseudogene)")), collapse = ", ")
          next
        }
      }

      left_genes  <- flank_dt[end < s]
      right_genes <- flank_dt[start > e]
      left_name   <- if (nrow(left_genes) > 0L) left_genes[which.max(end)]$Name else "Start"
      right_name  <- if (nrow(right_genes) > 0L) right_genes[which.min(start)]$Name else "End"
      res[i] <- paste0("Intergenic (", left_name, " - ", right_name, ")")
    }
    res
  }


  n_fasta_seqs <- length(grep("^>", readLines(fasta_file, warn = FALSE)))
  allow_single_fallback <- (n_fasta_seqs == 1L && uniqueN(gff_genes$ID) == 1L)
  ssr_results[, Gene_Context := "Not Provided"]
  for (seq_id in unique(ssr_results$ID)) {
    chr_genes <- gff_genes[ID == seq_id]
    if (nrow(chr_genes) == 0L && allow_single_fallback) chr_genes <- gff_genes
    rows_idx <- which(ssr_results$ID == seq_id)
    ssr_results[rows_idx, Gene_Context := get_gene_context_chr(Start, End, chr_genes)]
  }

} else if (nrow(ssr_results) > 0L) {
  ssr_results[, Gene_Context := "Not Provided"]
} else {
  ssr_results <- empty_ssr_dt()
}

out_name <- paste0(sample_id, "_ssr_results.csv")
fwrite(ssr_results, out_name, sep = ",", na = "NA")
cat(sprintf("[SSR] Completed %s: %d SSRs saved to %s\n", sample_id, nrow(ssr_results), out_name))
