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

format_bed <- function(bed_path, out_path) {
  if (is.null(bed_path) || !file.exists(bed_path) || file.info(bed_path)$size == 0) {
    file.create(out_path)
    return(0L)
  }

  dt <- read.table(
    bed_path,
    sep = "\t",
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
  )

  if (ncol(dt) < 4) {
    dt <- read.table(
      bed_path,
      header = FALSE,
      quote = "",
      comment.char = "",
      stringsAsFactors = FALSE
    )
  }

  if (nrow(dt) == 0 || ncol(dt) < 4) {
    file.create(out_path)
    return(0L)
  }

  if (ncol(dt) >= 5) {
    gene_rows <- dt[tolower(trimws(as.character(dt[, 5]))) == "gene", , drop = FALSE]
    if (nrow(gene_rows) > 0) {
      dt <- gene_rows
    }
  }

  dt_4 <- dt[, 1:4, drop = FALSE]
  dt_4[, 2] <- as.integer(dt_4[, 2])
  dt_4[, 3] <- as.integer(dt_4[, 3])

  write.table(
    dt_4,
    out_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  nrow(dt_4)
}

mt_bed_clean <- "mt_clean.bed"
pt_bed_clean <- "pt_clean.bed"

n_mt <- format_bed(mt_bed_in, mt_bed_clean)
n_pt <- format_bed(pt_bed_in, pt_bed_clean)
cat(sprintf("[TRANSGENOMES] %s: mt_bed=%d rows, pt_bed=%d rows\n", sample_id, n_mt, n_pt))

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
  bed_mt         = mt_bed_clean,
  bed_pt         = pt_bed_clean,
  min_length     = min_length,
  evalue_cut_off = evalue_cut,
  min_identity   = min_identity,
  gene_buffer    = gene_buffer,
  trans_buffer   = trans_buffer
)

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

open_plot_device("transfers_plot1", plot_format, circ_width, circ_height, plot_dpi)
circlize::circos.clear()
p1 <- plot_transfers(
  transfer_function_out = transfer_function_out,
  mt_sector_col         = unname(cols["mt_sector"]),
  pt_sector_col         = unname(cols["pt_sector"]),
  mt_to_pt_col          = unname(cols["mt_to_pt"]),
  pt_to_mt_col          = unname(cols["pt_to_mt"]),
  unidentified_col      = unname(cols["unidentified"])
)
if (inherits(p1, c("gg", "ggplot", "grob", "gtable"))) print(p1)
circlize::circos.clear()
dev.off()

open_plot_device("transfers_plot2", plot_format, circ_width, circ_height, plot_dpi)
circlize::circos.clear()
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
if (inherits(p2, c("gg", "ggplot", "grob", "gtable"))) print(p2)
circlize::circos.clear()
dev.off()

cat("[TRANSGENOMES] Analysis, table, and plots generated successfully for ", sample_id, "\n", sep = "")
