#!/usr/bin/env Rscript

options(scipen = 999)

suppressPackageStartupMessages({
  library(metablastr)
  library(circlize)
  library(Biostrings)
  library(dplyr)
  library(rstatix)
  library(ggplot2)
  library(car)
  library(ggpubr)
  library(transgenomes)
})

args <- commandArgs(trailingOnly = TRUE)

parse_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) > 0 && idx[1] < length(args)) return(args[idx[1] + 1])
  default
}

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0) dirname(sub("^--file=", "", script_arg[1])) else "."
utils_path <- file.path(script_dir, "plot_utils.R")
if (!file.exists(utils_path)) {
  stop("Missing helper script: ", utils_path, call. = FALSE)
}
source(utils_path)

mt_fasta     <- parse_arg("--mt-fasta")
pt_fasta     <- parse_arg("--pt-fasta")
mt_bed_in    <- parse_arg("--mt-bed")
pt_bed_in    <- parse_arg("--pt-bed")
sample_id    <- parse_arg("--sample-id", "sample")
min_length   <- as.numeric(parse_arg("--min-length", "40"))
min_identity <- as.numeric(parse_arg("--min-identity", "70"))
evalue_cut   <- as.numeric(parse_arg("--evalue", "0.000001"))
gene_buffer  <- as.numeric(parse_arg("--gene-buffer", "20"))
trans_buffer <- as.numeric(parse_arg("--trans-buffer", "20"))
plot_colors  <- parse_arg("--plot-colors", "")
plot_format  <- parse_arg("--plot-format", "pdf")
plot_width   <- as.numeric(parse_arg("--plot-width", "10"))
plot_height  <- as.numeric(parse_arg("--plot-height", "8"))
plot_dpi     <- as.numeric(parse_arg("--plot-dpi", "300"))

prepare_bed_df <- function(bed_path) {
  empty_df <- data.frame(
    V1 = character(0),
    V2 = numeric(0),
    V3 = numeric(0),
    V4 = character(0),
    stringsAsFactors = FALSE
  )

  if (is.null(bed_path) || !file.exists(bed_path) || file.info(bed_path)$size == 0) {
    return(empty_df)
  }

  lines <- readLines(bed_path, warn = FALSE)
  tl <- trimws(lines)
  lines <- lines[nzchar(tl) & !startsWith(tl, "#") & !startsWith(tl, "track ") & !startsWith(tl, "browser ")]
  if (length(lines) == 0) return(empty_df)

  split_tab <- strsplit(lines, "\t", fixed = TRUE)
  has_tabs  <- all(lengths(split_tab) >= 4)
  tokens    <- if (has_tabs) split_tab else strsplit(trimws(lines), "\\s+")
  tokens    <- tokens[lengths(tokens) >= 4]
  if (length(tokens) == 0) return(empty_df)

  chrom <- vapply(tokens, `[`, character(1), 1)
  s_raw <- suppressWarnings(as.numeric(vapply(tokens, `[`, character(1), 2)))
  e_raw <- suppressWarnings(as.numeric(vapply(tokens, `[`, character(1), 3)))
  name  <- vapply(tokens, `[`, character(1), 4)
  ftype <- vapply(tokens, function(x) if (length(x) >= 5) tolower(trimws(x[5])) else "", character(1))

  keep <- !is.na(chrom) & nzchar(chrom) &
          !is.na(s_raw) & !is.na(e_raw) &
          is.finite(s_raw) & is.finite(e_raw) &
          !is.na(name) & nzchar(name)

  if (sum(!keep) > 0) {
    warning(sprintf("[TRANSGENOMES] Dropped %d malformed/NA BED row(s) from %s", sum(!keep), basename(bed_path)))
  }

  chrom <- chrom[keep]
  s_val <- pmin(s_raw[keep], e_raw[keep])
  e_val <- pmax(s_raw[keep], e_raw[keep])
  name  <- name[keep]
  ftype <- ftype[keep]

  if (any(ftype == "gene")) {
    is_gene      <- ftype == "gene"
    gene_keys    <- paste(chrom[is_gene], s_val[is_gene], e_val[is_gene], sep = "|")
    is_orphan_nc <- (ftype %in% c("cds", "rrna", "trna")) &
      !(paste(chrom, s_val, e_val, sep = "|") %in% gene_keys)
    keep_feat <- is_gene | is_orphan_nc
    chrom <- chrom[keep_feat]
    s_val <- s_val[keep_feat]
    e_val <- e_val[keep_feat]
    name  <- name[keep_feat]
  }

  valid_len <- e_val > s_val
  data.frame(
    V1 = chrom[valid_len],
    V2 = s_val[valid_len],
    V3 = e_val[valid_len],
    V4 = name[valid_len],
    stringsAsFactors = FALSE
  )
}

mt_bed_df <- prepare_bed_df(mt_bed_in)
pt_bed_df <- prepare_bed_df(pt_bed_in)

cat(sprintf("[TRANSGENOMES] %s: mt_bed=%d valid rows, pt_bed=%d valid rows\n",
            sample_id, nrow(mt_bed_df), nrow(pt_bed_df)))

default_colors <- c(
  "mt_sector"    = "orange",
  "pt_sector"    = "darkgreen",
  "mt_to_pt"     = "firebrick1",
  "pt_to_mt"     = "dodgerblue1",
  "unidentified" = "grey80"
)
cols <- load_module_colors(plot_colors, "transgenomes", default_colors)

cat(sprintf(
  "[TRANSGENOMES] Running transfer_function for %s (min_length=%g, min_identity=%g, evalue=%g)...\n",
  sample_id, min_length, min_identity, evalue_cut
))

transfer_function_out <- transfer_function(
  fasta_mt       = mt_fasta,
  fasta_pt       = pt_fasta,
  bed_mt         = mt_bed_df,
  bed_pt         = pt_bed_df,
  min_length     = min_length,
  evalue_cut_off = evalue_cut,
  min_identity   = min_identity,
  gene_buffer    = gene_buffer,
  trans_buffer   = trans_buffer
)

if (is.null(transfer_function_out)) {
  cat(sprintf("[TRANSGENOMES] %s: 0 BLAST hits passed thresholds.\n", sample_id))
  write.csv(data.frame(), "transfers_table.csv", row.names = FALSE)
  quit(save = "no", status = 0)
}

transfers_df <- if (is.data.frame(transfer_function_out)) {
  transfer_function_out
} else if (is.list(transfer_function_out) && "transfers" %in% names(transfer_function_out)) {
  transfer_function_out$transfers
} else {
  as.data.frame(transfer_function_out)
}

cat(sprintf("[TRANSGENOMES] %s: detected %d transfer rows.\n", sample_id, nrow(transfers_df)))
write.csv(transfers_df, "transfers_table.csv", row.names = FALSE)

if (nrow(transfers_df) == 0) {
  cat(sprintf("[TRANSGENOMES] %s: 0 transfers detected, skipping plots.\n", sample_id))
  quit(save = "no", status = 0)
}

circ_width  <- max(plot_width, 10)
circ_height <- max(plot_height, 8)

out_p1 <- open_plot_device("transfers_plot1", plot_format, circ_width, circ_height, plot_dpi)
ok_p1  <- TRUE
tryCatch({
  circlize::circos.clear()
  plot_transfers(
    transfer_function_out = transfer_function_out,
    mt_sector_col         = unname(cols["mt_sector"]),
    pt_sector_col         = unname(cols["pt_sector"]),
    mt_to_pt_col          = unname(cols["mt_to_pt"]),
    pt_to_mt_col          = unname(cols["pt_to_mt"]),
    unidentified_col      = unname(cols["unidentified"])
  )
}, error = function(e) {
  ok_p1 <<- FALSE
  warning("[TRANSGENOMES] transfers_plot1 failed: ", e$message)
}, finally = {
  circlize::circos.clear()
  if (dev.cur() > 1L) dev.off()
})
if (!ok_p1 && file.exists(out_p1)) unlink(out_p1)

p2 <- plot_transfers2(
  transfer_function_out = transfer_function_out,
  normalization         = TRUE,
  chromosome_gap        = 0.1,
  transparency          = 0.5,
  mt_sector_col         = unname(cols["mt_sector"]),
  pt_sector_col         = unname(cols["pt_sector"]),
  mt_to_pt_col          = unname(cols["mt_to_pt"]),
  pt_to_mt_col          = unname(cols["pt_to_mt"]),
  unidentified_col      = unname(cols["unidentified"])
)
save_custom_plot(p2, "transfers_plot2", plot_format, circ_width, circ_height, plot_dpi)

cat("[TRANSGENOMES] Analysis, table, and plots generated successfully for ", sample_id, "\n", sep = "")
