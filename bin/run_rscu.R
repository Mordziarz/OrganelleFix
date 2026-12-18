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
  if (length(idx) > 0L && idx[1L] < length(args)) return(args[idx[1L] + 1L])
  default
}

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) dirname(sub("^--file=", "", script_arg[1L])) else "."
utils_path <- file.path(script_dir, "plot_utils.R")
if (!file.exists(utils_path)) {
  stop("Missing helper script: ", utils_path, call. = FALSE)
}
source(utils_path)

samples_arg    <- parse_arg("--samples")
cds_arg        <- parse_arg("--cds-files")
heatmap_color  <- parse_arg("--heatmap-color", "red_blue")
plot_colors    <- parse_arg("--plot-colors", "")
mito_color_arg <- parse_arg("--mito-color", "")
pt_color_arg   <- parse_arg("--plastome-color", "")
plot_format    <- parse_arg("--plot-format", "pdf")
plot_width     <- as.numeric(parse_arg("--plot-width", "10"))
plot_height    <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi       <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(samples_arg) || is.null(cds_arg)) {
  stop("Missing required arguments: --samples and --cds-files", call. = FALSE)
}

sample_names <- trimws(unlist(strsplit(samples_arg, ",", fixed = TRUE)))
cds_files    <- trimws(unlist(strsplit(cds_arg, ",", fixed = TRUE)))

if (length(sample_names) != length(cds_files) || length(sample_names) == 0L) {
  stop("Mismatch between number of --samples and --cds-files.", call. = FALSE)
}

default_rscu_colors <- c(
  "Mitogenome" = "#00CD00",
  "Plastome"   = "#FFA500"
)
rscu_cols <- load_module_colors(plot_colors, "rscu", default_rscu_colors)
if (!is.null(mito_color_arg) && nzchar(trimws(mito_color_arg)) && tolower(trimws(mito_color_arg)) != "null") {
  rscu_cols["Mitogenome"] <- trimws(mito_color_arg)
}
if (!is.null(pt_color_arg) && nzchar(trimws(pt_color_arg)) && tolower(trimws(pt_color_arg)) != "null") {
  rscu_cols["Plastome"] <- trimws(pt_color_arg)
}
pair_cols <- c(
  "Mitogenome" = unname(rscu_cols["Mitogenome"]),
  "Plastome"   = unname(rscu_cols["Plastome"])
)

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

if (nrow(rscu_matrix_plastome) > 0L) {
  write.csv(rscu_matrix_plastome, "rscu_matrix_output_plastome.csv")
}
if (nrow(rscu_matrix_mitogenome) > 0L) {
  write.csv(rscu_matrix_mitogenome, "rscu_matrix_output_mitogenome.csv")
}

rscu_res_plastome   <- rscu_res_global %>% filter(grepl("_plastome$", Species, ignore.case = TRUE))
rscu_res_mitogenome <- rscu_res_global %>% filter(grepl("_mitogenome$", Species, ignore.case = TRUE))

rscu_res_plastome$Species   <- sub("_plastome$", "", rscu_res_plastome$Species, ignore.case = TRUE)
rscu_res_mitogenome$Species <- sub("_mitogenome$", "", rscu_res_mitogenome$Species, ignore.case = TRUE)

hm_width  <- max(plot_width, 12)
hm_height <- max(plot_height, 7)

if (nrow(rscu_res_plastome) > 0L && length(unique(rscu_res_plastome$Species)) >= 2L) {
  open_plot_device("rscu_heatmap_plastome", plot_format, hm_width, hm_height, plot_dpi)
  tryCatch({
    heatmap_RSCU(get_RSCU_out = rscu_res_plastome, select = "heatmap", heatmap_color = heatmap_color)
  }, error = function(e) {
    warning("Plastome heatmap skipped: ", e$message)
  })
  dev.off()
}

if (nrow(rscu_res_mitogenome) > 0L && length(unique(rscu_res_mitogenome$Species)) >= 2L) {
  open_plot_device("rscu_heatmap_mitogenome", plot_format, hm_width, hm_height, plot_dpi)
  tryCatch({
    heatmap_RSCU(get_RSCU_out = rscu_res_mitogenome, select = "heatmap", heatmap_color = heatmap_color)
  }, error = function(e) {
    warning("Mitogenome heatmap skipped: ", e$message)
  })
  dev.off()
}

# Individual per-genome RSCU histograms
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

# Paired Mitogenome vs. Plastome RSCU histograms (for samples having both organelles)
all_species <- unique(as.character(rscu_res_global$Species))
pt_species  <- all_species[grepl("_plastome$", all_species, ignore.case = TRUE)]
mt_species  <- all_species[grepl("_mitogenome$", all_species, ignore.case = TRUE)]

pt_map     <- setNames(pt_species, sub("_plastome$", "", pt_species, ignore.case = TRUE))
mt_map     <- setNames(mt_species, sub("_mitogenome$", "", mt_species, ignore.case = TRUE))
paired_ids <- sort(intersect(names(pt_map), names(mt_map)))

pair_width  <- max(plot_width, 9)
pair_height <- max(plot_height, 7.5)

for (sid in paired_ids) {
  tryCatch({
    mt_lbl   <- unname(mt_map[sid])
    pt_lbl   <- unname(pt_map[sid])
    pair_res <- rscu_res_global %>% filter(Species %in% c(mt_lbl, pt_lbl))
    pair_res$Species <- ifelse(pair_res$Species == mt_lbl, "Mitogenome", "Plastome")

    p_pair <- histogram_RSCU(get_RSCU_out = pair_res, title = "")
    if (!is.null(p_pair)) {
      sc_fill  <- scale_fill_manual(values = pair_cols)
      sc_color <- scale_color_manual(values = pair_cols)
      p_pair <- suppressMessages(
        if (inherits(p_pair, "patchwork")) {
          p_pair & sc_fill & sc_color
        } else {
          p_pair + sc_fill + sc_color
        }
      )
      save_custom_plot(
        p_pair,
        paste0("rscu_paired_histogram_", sid),
        plot_format,
        pair_width,
        pair_height,
        plot_dpi
      )
    }
  }, error = function(e) {
    warning("Could not generate paired RSCU histogram for ", sid, ": ", e$message)
  })
}

cat(sprintf(
  "[RSCU] Analysis, matrices, and plots generated successfully (%d paired mitogenome/plastome histograms).\n",
  length(paired_ids)
))
