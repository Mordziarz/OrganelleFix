#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

options(scipen = 999)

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

organelle      <- parse_arg("--organelle", "organelle")
length_dev_pct <- as.numeric(parse_arg("--length-dev-pct", "20"))
plot_colors    <- parse_arg("--plot-colors", "")
plot_format    <- parse_arg("--plot-format", "pdf")
plot_width     <- as.numeric(parse_arg("--plot-width", "10"))
plot_height    <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi       <- as.numeric(parse_arg("--plot-dpi", "300"))

read_tsvs <- function(pattern) {
  files <- sort(list.files(pattern = pattern, full.names = TRUE))
  if (length(files) == 0L) return(data.table())
  dts <- lapply(files, function(f) {
    tryCatch(
      fread(f, sep = "\t", colClasses = list(character = c("sample_id", "organelle", "comparison_group"))),
      error = function(e) NULL
    )
  })
  dts <- Filter(function(x) !is.null(x) && nrow(x) > 0L, dts)
  if (length(dts) == 0L) return(data.table())
  rbindlist(dts, fill = TRUE)
}

asm_dt   <- read_tsvs("_qc_assembly\\.tsv$")
cds_dt   <- read_tsvs("_qc_cds\\.tsv$")
issue_dt <- read_tsvs("_qc_issues\\.tsv$")

if (nrow(issue_dt) == 0L) {
  issue_dt <- data.table(
    sample_id = character(), organelle = character(), comparison_group = character(),
    feature = character(), severity = character(), issue_type = character(),
    details = character(), suggested_action = character()
  )
}

all_samples   <- unique(asm_dt$sample_id)
n_samples     <- length(all_samples)
sample_groups <- setNames(asm_dt$comparison_group, asm_dt$sample_id)

comp_issues <- list()

if (nrow(cds_dt) > 0L && n_samples >= 2L) {
  cds_dt[, length_bp := suppressWarnings(as.numeric(length_bp))]

  per_sample_gene <- cds_dt[!is.na(length_bp) & length_bp > 0, .(
    rep_len = max(length_bp)
  ), by = .(sample_id, gene)]

  gene_stats <- per_sample_gene[, .(
    n_present  = .N,
    median_len = median(rep_len),
    max_len    = max(rep_len),
    min_len    = min(rep_len)
  ), by = gene]

  cds_joined <- merge(cds_dt, gene_stats, by = "gene", all.x = TRUE)

  if (n_samples >= 3L) {
    outliers <- cds_joined[
      n_present >= 3L & median_len > 0 &
        (abs(length_bp - median_len) / median_len * 100 > length_dev_pct)
    ]
    if (nrow(outliers) > 0L) {
      outliers[, pct_diff := round((length_bp - median_len) / median_len * 100, 1)]
      comp_issues[[length(comp_issues) + 1L]] <- outliers[, .(
        sample_id = sample_id,
        organelle = organelle,
        comparison_group = comparison_group,
        feature = gene,
        severity = "WARNING",
        issue_type = "ortholog_length_outlier",
        details = sprintf("CDS '%s' is %d bp vs cohort median %.0f bp (%+.1f%%).",
                          record_id, as.integer(length_bp), median_len, pct_diff),
        suggested_action = "Check for truncated/extended exons or annotation boundary shifts."
      )]
    }
  } else {
    pair_outliers <- gene_stats[n_present == 2L & max_len > 0 & ((max_len - min_len) / max_len * 100 > length_dev_pct)]
    if (nrow(pair_outliers) > 0L) {
      for (g in pair_outliers$gene) {
        sub_g <- per_sample_gene[gene == g]
        for (sid in unique(sub_g$sample_id)) {
          comp_issues[[length(comp_issues) + 1L]] <- data.table(
            sample_id = sid,
            organelle = organelle,
            comparison_group = unname(sample_groups[sid]),
            feature = g,
            severity = "WARNING",
            issue_type = "ortholog_length_discrepancy",
            details = sprintf("CDS length differs by >%g%% between the 2 samples (%d vs %d bp).",
                              length_dev_pct, as.integer(min(sub_g$rep_len)), as.integer(max(sub_g$rep_len))),
            suggested_action = "Compare CDS boundaries between both samples."
          )
        }
      }
    }
  }

  if (n_samples >= 3L) {
    min_core <- if (n_samples == 3L) 2L else as.integer(ceiling(0.7 * n_samples))
    core_genes <- gene_stats[n_present >= min_core & n_present < n_samples, gene]
    for (g in core_genes) {
      present_s <- unique(per_sample_gene[gene == g, sample_id])
      missing_s <- setdiff(all_samples, present_s)
      for (ms in missing_s) {
        comp_issues[[length(comp_issues) + 1L]] <- data.table(
          sample_id = ms,
          organelle = organelle,
          comparison_group = unname(sample_groups[ms]),
          feature = g,
          severity = "WARNING",
          issue_type = "missing_core_gene",
          details = sprintf("Gene '%s' is present in %d/%d samples but missing in '%s'.",
                            g, length(present_s), n_samples, ms),
          suggested_action = "Verify whether gene is genuinely lost, misnamed, or missed during annotation."
        )
      }
    }
  }
}

if (length(comp_issues) > 0L) {
  issue_dt <- rbindlist(c(list(issue_dt), comp_issues), fill = TRUE)
}

severity_rank <- c("ERROR" = 1L, "WARNING" = 2L, "INFO" = 3L)
if (nrow(issue_dt) > 0L) {
  issue_dt[, sev_ord := severity_rank[severity]]
  setorder(issue_dt, sev_ord, sample_id, feature)
  issue_dt[, sev_ord := NULL]
}

if (nrow(asm_dt) > 0L) {
  if (nrow(issue_dt) > 0L) {
    comp_counts <- issue_dt[sample_id %in% all_samples, .(
      total_errors   = sum(severity == "ERROR"),
      total_warnings = sum(severity == "WARNING"),
      total_info     = sum(severity == "INFO")
    ), by = sample_id]
    asm_dt <- merge(asm_dt, comp_counts, by = "sample_id", all.x = TRUE)
    asm_dt[is.na(total_errors),   total_errors   := 0L]
    asm_dt[is.na(total_warnings), total_warnings := 0L]
    asm_dt[is.na(total_info),     total_info     := 0L]
  } else {
    asm_dt[, `:=`(total_errors = 0L, total_warnings = 0L, total_info = 0L)]
  }
}

fwrite(asm_dt,   paste0(organelle, "_qc_assembly_summary.tsv"), sep = "\t")
fwrite(issue_dt, paste0(organelle, "_curation_report.tsv"),     sep = "\t")

default_qc_colors <- c(
  "OK"      = "#2B9348",
  "INFO"    = "#4EA8DE",
  "WARNING" = "#F4A261",
  "ERROR"   = "#D62828",
  "ABSENT"  = "#E9ECEF"
)
qc_colors <- load_module_colors(plot_colors, "qc_status", default_qc_colors)

status_priority <- c("ERROR" = 4L, "WARNING" = 3L, "INFO" = 2L, "OK" = 1L)

if (nrow(cds_dt) > 0L && n_samples > 0L) {
  if (nrow(issue_dt) > 0L) {
    len_warn <- issue_dt[
      issue_type %in% c("ortholog_length_outlier", "ortholog_length_discrepancy"),
      .(sample_id, gene = feature)
    ]
    if (nrow(len_warn) > 0L) {
      cds_dt[len_warn, on = .(sample_id, gene), status := fifelse(status == "ERROR", "ERROR", "WARNING")]
    }
  }

  cds_worst <- cds_dt[, .(
    status = status[which.max(status_priority[status])]
  ), by = .(sample_id, gene)]

  grid_dt <- CJ(sample_id = sort(all_samples), gene = sort(unique(cds_dt$gene)))
  grid_dt <- merge(grid_dt, cds_worst, by = c("sample_id", "gene"), all.x = TRUE)
  grid_dt[is.na(status), status := "ABSENT"]
  grid_dt[, status := factor(status, levels = c("OK", "INFO", "WARNING", "ERROR", "ABSENT"))]

  wide_mat <- dcast(grid_dt, gene ~ sample_id, value.var = "status")
  fwrite(wide_mat, paste0(organelle, "_gene_presence_matrix.tsv"), sep = "\t")

  n_genes   <- uniqueN(grid_dt$gene)
  hm_width  <- max(plot_width,  min(28, 3 + n_genes * 0.16))
  hm_height <- max(plot_height, min(20, 2.5 + n_samples * 0.35))

  p_hm <- ggplot(grid_dt, aes(x = gene, y = sample_id, fill = status)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_manual(values = qc_colors, drop = FALSE) +
    theme_bw(base_size = 10) +
    labs(
      title = paste("OrganelleFix Annotation QC -", tools::toTitleCase(organelle)),
      x = "Gene", y = "Sample", fill = "CDS Status"
    ) +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
      axis.text.y = element_text(face = "italic"),
      panel.grid = element_blank()
    )

  save_custom_plot(p_hm, paste0(organelle, "_qc_gene_status_heatmap"), plot_format, hm_width, hm_height, plot_dpi)
} else {
  fwrite(data.table(gene = character()), paste0(organelle, "_gene_presence_matrix.tsv"), sep = "\t")
}

if (nrow(asm_dt) > 0L) {
  sev_levels <- c("ERROR", "WARNING", "INFO")
  bar_dt <- if (nrow(issue_dt) > 0L) {
    issue_dt[sample_id %in% all_samples, .N, by = .(sample_id, comparison_group, severity)]
  } else {
    data.table(sample_id = all_samples, comparison_group = asm_dt$comparison_group, severity = "INFO", N = 0L)
  }

  bar_grid <- merge(
    CJ(sample_id = all_samples, severity = sev_levels),
    asm_dt[, .(sample_id, comparison_group)],
    by = "sample_id", all.x = TRUE
  )
  bar_dt <- merge(bar_grid, bar_dt[, .(sample_id, severity, N)], by = c("sample_id", "severity"), all.x = TRUE)
  bar_dt[is.na(N), N := 0L]
  bar_dt[, severity := factor(severity, levels = sev_levels)]

  p_bar <- ggplot(bar_dt, aes(x = sample_id, y = N, fill = severity)) +
    geom_col(position = "stack", width = 0.65) +
    coord_flip() +
    scale_fill_manual(values = qc_colors[sev_levels], drop = FALSE) +
    theme_bw(base_size = 11) +
    labs(
      title = paste("Curation Issues Summary -", tools::toTitleCase(organelle)),
      x = "Sample", y = "Number of Flagged Issues", fill = "Severity"
    ) +
    theme(axis.text.y = element_text(face = "italic"))

  n_groups <- uniqueN(bar_dt$comparison_group)
  if (n_groups >= 2L && !all(bar_dt$comparison_group == "Unassigned")) {
    p_bar <- p_bar + facet_grid(comparison_group ~ ., scales = "free_y", space = "free_y")
  }

  save_custom_plot(p_bar, paste0(organelle, "_qc_issues_overview"), plot_format, plot_width, plot_height, plot_dpi)
}

cat(sprintf("[QC_SUMMARY] Completed comparative QC for %s (%d samples, %d issues logged).\n",
            organelle, n_samples, nrow(issue_dt)))
