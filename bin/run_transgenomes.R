#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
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
    return(invisible(NULL))
  }

  dt <- fread(bed_path, sep = "\t", header = FALSE, quote = "", fill = TRUE,
              data.table = FALSE, showProgress = FALSE)
  if (nrow(dt) == 0 || ncol(dt) < 4) {
    file.create(out_path)
    return(invisible(NULL))
  }

  if (ncol(dt) >= 5) {
    gene_rows <- dt[tolower(trimws(as.character(dt[, 5]))) == "gene", , drop = FALSE]
    if (nrow(gene_rows) > 0) {
      dt <- gene_rows
    }
  }

  write.table(dt[, 1:4, drop = FALSE], out_path, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
}

mt_bed_clean <- "mt_clean.bed"
pt_bed_clean <- "pt_clean.bed"
format_bed(mt_bed_in, mt_bed_clean)
format_bed(pt_bed_in, pt_bed_clean)

default_colors <- c(
  "mt_sector"    = "#FFA500",
  "pt_sector"    = "#006400",
  "mt_to_pt"     = "#FF3030",
  "pt_to_mt"     = "#1E90FF",
  "unidentified" = "#CCCCCC"
)
cols <- load_module_colors(plot_colors, "transgenomes", default_colors)

cat(sprintf("[TRANSGENOMES] Running transfer_function for %s (min_len=%g, min_id=%g, evalue=%g)...\n",
            sample_id, min_length, min_identity, evalue_cut))

transfer_function_out <- tryCatch(
  transfer_function(
    fasta_mt       = mt_fasta,
    fasta_pt       = pt_fasta,
    bed_mt         = mt_bed_clean,
    bed_pt         = pt_bed_clean,
    min_length     = min_length,
    evalue_cut_off = evalue_cut,
    min_identity   = min_identity,
    gene_buffer    = gene_buffer,
    trans_buffer   = trans_buffer
  ),
  error = function(e) {
    warning("transfer_function failed for ", sample_id, ": ", conditionMessage(e))
    NULL
  }
)

if (is.null(transfer_function_out)) {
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

write.csv(transfers_df, "transfers_table.csv", row.names = FALSE)

if (nrow(transfers_df) > 0) {
  open_plot_device("transfers_plot1", plot_format, plot_width, plot_height, plot_dpi)
  tryCatch({
    plot_transfers(
      transfer_function_out = transfer_function_out,
      mt_sector_col         = unname(cols["mt_sector"]),
      pt_sector_col         = unname(cols["pt_sector"]),
      mt_to_pt_col          = unname(cols["mt_to_pt"]),
      pt_to_mt_col          = unname(cols["pt_to_mt"]),
      unidentified_col      = unname(cols["unidentified"])
    )
  }, error = function(e) {
    warning("plot_transfers skipped for ", sample_id, ": ", conditionMessage(e))
  })
  dev.off()

  open_plot_device("transfers_plot2", plot_format, plot_width, plot_height, plot_dpi)
  tryCatch({
    plot_transfers2(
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
  }, error = function(e) {
    warning("plot_transfers2 skipped for ", sample_id, ": ", conditionMessage(e))
  })
  dev.off()
} else {
  cat(sprintf("[TRANSGENOMES] No transfers detected for %s; skipping circular plots.\n", sample_id))
}

cat("[TRANSGENOMES] Completed for ", sample_id, "\n", sep = "")
