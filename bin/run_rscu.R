#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(seqinr)
  library(rstatix)
  library(ggpubr)
  library(patchwork)
  library(forcats)
  library(phylogram)
  library(circlize)
  library(ComplexHeatmap)
  library(smplot2)
  library(ggtree)
  library(stats)
  library(stringr)
  library(RSCUcaller)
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

samples_arg   <- parse_arg("--samples")
cds_arg       <- parse_arg("--cds-files")
heatmap_color <- parse_arg("--heatmap-color", "red_blue")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(samples_arg) || is.null(cds_arg)) {
  stop("Missing required arguments: --samples and --cds-files", call. = FALSE)
}

sample_names <- trimws(unlist(strsplit(samples_arg, ",", fixed = TRUE)))
cds_files    <- trimws(unlist(strsplit(cds_arg, ",", fixed = TRUE)))

if (length(sample_names) != length(cds_files) || length(sample_names) == 0) {
  stop("Mismatch between number of --samples and --cds-files.", call. = FALSE)
}

samples_table <- data.frame(
  sequence_path = normalizePath(cds_files, mustWork = TRUE),
  sample_name   = sample_names,
  stringsAsFactors = FALSE
)

write.csv(samples_table, "rscu_samples_table.csv", row.names = FALSE)

prepare_fasta(samples_table = samples_table, file_out = "combined_cds.fasta")
rscu_res_global <- get_RSCU(merged_sequences = "combined_cds.fasta")

rscu_matrix <- get_matrix(get_RSCU_out = rscu_res_global)
write.csv(rscu_matrix, "rscu_matrix_output.csv")

rscu_matrix_plastome   <- rscu_matrix[grepl("_plastome$", rownames(rscu_matrix), ignore.case = TRUE), , drop = FALSE]
rscu_matrix_mitogenome <- rscu_matrix[grepl("_mitogenome$", rownames(rscu_matrix), ignore.case = TRUE), , drop = FALSE]

if (nrow(rscu_matrix_plastome) > 0) {
  write.csv(rscu_matrix_plastome, "rscu_matrix_output_plastome.csv")
}
if (nrow(rscu_matrix_mitogenome) > 0) {
  write.csv(rscu_matrix_mitogenome, "rscu_matrix_output_mitogenome.csv")
}

rscu_res_plastome   <- rscu_res_global %>% filter(grepl("_plastome$", Species, ignore.case = TRUE))
rscu_res_mitogenome <- rscu_res_global %>% filter(grepl("_mitogenome$", Species, ignore.case = TRUE))

rscu_res_plastome$Species   <- sub("_plastome$", "", rscu_res_plastome$Species, ignore.case = TRUE)
rscu_res_mitogenome$Species <- sub("_mitogenome$", "", rscu_res_mitogenome$Species, ignore.case = TRUE)

hm_width  <- max(plot_width, 12)
hm_height <- max(plot_height, 7)

if (nrow(rscu_res_plastome) > 0 && length(unique(rscu_res_plastome$Species)) >= 2) {
  open_plot_device("rscu_heatmap_plastome", plot_format, hm_width, hm_height, plot_dpi)
  tryCatch({
    heatmap_RSCU(get_RSCU_out = rscu_res_plastome, select = "heatmap", heatmap_color = heatmap_color)
  }, error = function(e) {
    warning("Plastome heatmap skipped: ", e$message)
  })
  dev.off()
}

if (nrow(rscu_res_mitogenome) > 0 && length(unique(rscu_res_mitogenome$Species)) >= 2) {
  open_plot_device("rscu_heatmap_mitogenome", plot_format, hm_width, hm_height, plot_dpi)
  tryCatch({
    heatmap_RSCU(get_RSCU_out = rscu_res_mitogenome, select = "heatmap", heatmap_color = heatmap_color)
  }, error = function(e) {
    warning("Mitogenome heatmap skipped: ", e$message)
  })
  dev.off()
}

for (i in seq_along(sample_names)) {
  s_name <- sample_names[i]
  s_file <- samples_table$sequence_path[i]

  open_plot_device(paste0("rscu_histogram_", s_name), plot_format, plot_width, plot_height, plot_dpi)
  tryCatch({
    single_table <- data.frame(
      sequence_path = s_file,
      sample_name   = s_name,
      stringsAsFactors = FALSE
    )
    single_fasta <- paste0("temp_", s_name, "_cds.fasta")
    prepare_fasta(samples_table = single_table, file_out = single_fasta)

    single_res <- get_RSCU(merged_sequences = single_fasta)
    p <- single_histogram(get_RSCU_out = single_res, title = paste("RSCU Histogram -", s_name))
    if (!is.null(p)) print(p)

    if (file.exists(single_fasta)) file.remove(single_fasta)
  }, error = function(e) {
    warning("Could not generate histogram for sample ", s_name, ": ", e$message)
  })
  dev.off()
}

cat("[RSCU] Analysis, matrices, and plots generated successfully.\n")
