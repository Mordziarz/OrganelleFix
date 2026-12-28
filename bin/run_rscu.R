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

options(scipen = 999)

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

samples_arg     <- parse_arg("--samples")
cds_arg         <- parse_arg("--cds-files")
plastome_code   <- as.integer(parse_arg("--plastome-code", "11"))
mitogenome_code <- as.integer(parse_arg("--mitogenome-code", "1"))
heatmap_color   <- parse_arg("--heatmap-color", "red_blue")
plot_colors     <- parse_arg("--plot-colors", "")
mito_color_arg  <- parse_arg("--mito-color", "")
pt_color_arg    <- parse_arg("--plastome-color", "")
plot_format     <- parse_arg("--plot-format", "pdf")
plot_width      <- as.numeric(parse_arg("--plot-width", "10"))
plot_height     <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi        <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(samples_arg) || is.null(cds_arg)) {
  stop("Missing required arguments: --samples and --cds-files", call. = FALSE)
}

sample_names <- trimws(unlist(strsplit(samples_arg, ",", fixed = TRUE)))
cds_files    <- trimws(unlist(strsplit(cds_arg, ",", fixed = TRUE)))

if (length(sample_names) != length(cds_files) || length(sample_names) == 0L) {
  stop("Mismatch between number of --samples and --cds-files.", call. = FALSE)
}

filter_valid_cds_fasta <- function(in_fa, out_fa, gcode) {
  if (!file.exists(in_fa) || file.info(in_fa)$size == 0) return(0L)
  fa <- seqinr::read.fasta(in_fa, seqtype = "DNA", set.attributes = TRUE)
  kept_seqs  <- list()
  kept_names <- character(0)

  for (nm in names(fa)) {
    dna <- gsub("[^A-Z]", "", toupper(seqinr::c2s(fa[[nm]])))
    n <- nchar(dna)
    if (n < 6L || (n %% 3L != 0L)) next

    last_c <- tolower(substr(dna, n - 2L, n))
    last_aa <- suppressWarnings(tryCatch(
      seqinr::translate(seqinr::s2c(last_c), numcode = gcode, ambiguous = TRUE),
      error = function(e) NA_character_
    ))
    body <- if (length(last_aa) == 1L && !is.na(last_aa) && identical(last_aa, "*")) {
      substr(dna, 1L, n - 3L)
    } else {
      dna
    }
    if (nchar(body) < 3L) next

    aa_vec <- suppressWarnings(tryCatch(
      seqinr::translate(seqinr::s2c(tolower(body)), numcode = gcode, ambiguous = TRUE),
      error = function(e) NULL
    ))
    if (is.null(aa_vec) || any(aa_vec == "*", na.rm = TRUE)) next

    kept_seqs[[length(kept_seqs) + 1L]] <- seqinr::s2c(tolower(dna))
    kept_names <- c(kept_names, nm)
  }

  if (length(kept_seqs) > 0L) {
    seqinr::write.fasta(sequences = kept_seqs, names = kept_names, file.out = out_fa)
  }
  length(kept_seqs)
}

clean_dir <- tempfile("rscu_clean_cds_")
dir.create(clean_dir, showWarnings = FALSE, recursive = TRUE)
on.exit(unlink(clean_dir, recursive = TRUE), add = TRUE)

valid_paths <- character(0)
valid_names <- character(0)

for (i in seq_along(sample_names)) {
  sn <- sample_names[i]
  fp <- normalizePath(cds_files[i], mustWork = TRUE)
  gcode <- if (grepl("_mitogenome$", sn, ignore.case = TRUE)) mitogenome_code else plastome_code
  out_fa <- file.path(clean_dir, paste0(sn, "_valid.fasta"))
  n_kept <- filter_valid_cds_fasta(fp, out_fa, gcode)
  cat(sprintf("[RSCU] %s: kept %d valid in-frame CDS (table %d)\n", sn, n_kept, gcode))
  if (n_kept > 0L) {
    valid_paths <- c(valid_paths, out_fa)
    valid_names <- c(valid_names, sn)
  }
}

if (length(valid_names) == 0L) {
  stop("No valid in-frame CDS sequences available for RSCU analysis.", call. = FALSE)
}

default_rscu_colors <- c(
  "Mitogenome" = "green3",
  "Plastome"   = "orange1"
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
  sequence_path = valid_paths,
  sample_name   = valid_names,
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

rscu_res_plastome   <- rscu_res_global %>% filter(grepl("_plastome$", Species, ignore.case = TRUE)) %>% droplevels()
rscu_res_mitogenome <- rscu_res_global %>% filter(grepl("_mitogenome$", Species, ignore.case = TRUE)) %>% droplevels()

rscu_res_plastome$Species   <- sub("_plastome$", "", as.character(rscu_res_plastome$Species), ignore.case = TRUE)
rscu_res_mitogenome$Species <- sub("_mitogenome$", "", as.character(rscu_res_mitogenome$Species), ignore.case = TRUE)

hm_width  <- max(plot_width, 14)
hm_height <- max(plot_height, 7)

render_heatmap_safe <- function(res_df, prefix) {
  out_file <- open_plot_device(prefix, plot_format, hm_width, hm_height, plot_dpi)
  ok <- TRUE
  tryCatch({
    heatmap_RSCU(get_RSCU_out = res_df, select = "heatmap", heatmap_color = heatmap_color)
  }, error = function(e) {
    ok <<- FALSE
    warning(sprintf("Heatmap %s skipped: %s", prefix, e$message))
  }, finally = {
    if (dev.cur() > 1L) dev.off()
  })
  if (!ok && file.exists(out_file)) unlink(out_file)
}

if (nrow(rscu_res_plastome) > 0L && length(unique(rscu_res_plastome$Species)) >= 2L) {
  render_heatmap_safe(rscu_res_plastome, "rscu_heatmap_plastome")
}

if (nrow(rscu_res_mitogenome) > 0L && length(unique(rscu_res_mitogenome$Species)) >= 2L) {
  render_heatmap_safe(rscu_res_mitogenome, "rscu_heatmap_mitogenome")
}

for (s_name in valid_names) {
  tryCatch({
    single_res <- rscu_res_global %>% filter(Species == s_name) %>% droplevels()
    if (nrow(single_res) == 0L) next
    p <- single_histogram(get_RSCU_out = single_res, title = paste("RSCU Histogram -", s_name))
    if (!is.null(p)) {
      out_file <- open_plot_device(paste0("rscu_histogram_", s_name), plot_format, plot_width, plot_height, plot_dpi)
      ok <- TRUE
      tryCatch(
        print(p),
        error = function(e) {
          ok <<- FALSE
          warning("Could not render histogram for sample ", s_name, ": ", e$message)
        },
        finally = if (dev.cur() > 1L) dev.off()
      )
      if (!ok && file.exists(out_file)) unlink(out_file)
    }
  }, error = function(e) {
    warning("Could not generate histogram for sample ", s_name, ": ", e$message)
  })
}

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
    pair_res <- rscu_res_global %>% filter(Species %in% c(mt_lbl, pt_lbl)) %>% droplevels()
    pair_res$Species <- ifelse(as.character(pair_res$Species) == mt_lbl, "Mitogenome", "Plastome")

    p_pair <- suppressMessages(
      histogram_RSCU(get_RSCU_out = pair_res, title = "") +
        scale_fill_manual(values = pair_cols)
    )
    if (!is.null(p_pair)) {
      out_file <- open_plot_device(paste0("rscu_paired_histogram_", sid), plot_format, pair_width, pair_height, plot_dpi)
      ok <- TRUE
      tryCatch(
        print(p_pair),
        error = function(e) {
          ok <<- FALSE
          warning("Could not render paired RSCU histogram for ", sid, ": ", e$message)
        },
        finally = if (dev.cur() > 1L) dev.off()
      )
      if (!ok && file.exists(out_file)) unlink(out_file)
    }
  }, error = function(e) {
    warning("Could not generate paired RSCU histogram for ", sid, ": ", e$message)
  })
}

cat(sprintf(
  "[RSCU] Analysis, matrices, and plots generated successfully (%d paired mitogenome/plastome histograms).\n",
  length(paired_ids)
))
