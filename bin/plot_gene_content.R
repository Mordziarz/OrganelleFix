#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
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

input_file    <- parse_arg("--input")
organelle     <- parse_arg("--organelle", "organelle")
target_org    <- tolower(trimws(organelle))
samples_table <- parse_arg("--samples-table", "")
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(input_file) || !file.exists(input_file)) {
  stop("Gene content table not found: ", input_file, call. = FALSE)
}

dt <- fread(input_file, sep = "\t", data.table = TRUE)

default_gc_colors <- c(
  "0"      = "#F0F0F0",
  "1"      = "#4E79A7",
  "2"      = "#F28E2B",
  "3+"     = "#D55E00",
  "absent" = "#E5E5E5"
)
gc_cols <- load_module_colors(plot_colors, "gene_content", default_gc_colors)

if (nrow(dt) == 0L) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No annotated genes found for gene content matrix") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_gene_copy_heatmap"), plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

# Optional comparison_group metadata
group_map <- character(0)
if (nzchar(samples_table) && file.exists(samples_table)) {
  st <- tryCatch(fread(samples_table, data.table = TRUE), error = function(e) data.table())
  if (all(c("sample_id", "organelle") %in% names(st))) {
    st[, sample_id := trimws(as.character(sample_id))]
    st[, organelle := tolower(trimws(as.character(organelle)))]
    if (!("comparison_group" %in% names(st))) st[, comparison_group := "Unassigned"]
    st[is.na(comparison_group) | !nzchar(trimws(comparison_group)), comparison_group := "Unassigned"]
    st_sub <- st[organelle == target_org]
    if (nrow(st_sub) > 0L) {
      group_map <- setNames(trimws(as.character(st_sub$comparison_group)), st_sub$sample_id)
    }
  }
}

dt[, sample_id := trimws(as.character(sample_id))]
dt[, copy_count := as.integer(copy_count)]
dt[, max_introns := as.integer(max_introns)]
dt[, Comparison_Group := ifelse(sample_id %in% names(group_map), unname(group_map[sample_id]), "Unassigned")]

use_grp_facets <- length(unique(dt$Comparison_Group[dt$Comparison_Group != "Unassigned"])) >= 2L

dt[, copy_class := fifelse(
  copy_count == 0L, "Absent (0)",
  fifelse(copy_count == 1L, "Single-copy (1)",
          fifelse(copy_count == 2L, "Duplicated (2)", "Multi-copy (3+)"))
)]
dt[, copy_class := factor(copy_class, levels = c("Absent (0)", "Single-copy (1)", "Duplicated (2)", "Multi-copy (3+)"))]
dt[, cell_lbl := ifelse(copy_count >= 2L, as.character(copy_count), "")]

copy_palette <- c(
  "Absent (0)"      = unname(gc_cols["0"]),
  "Single-copy (1)" = unname(gc_cols["1"]),
  "Duplicated (2)"  = unname(gc_cols["2"]),
  "Multi-copy (3+)" = unname(gc_cols["3+"])
)

# Preserve input gene order (top to bottom)
gene_ord <- unique(dt$gene)
grp_ord  <- unique(dt$functional_group)
dt[, gene := factor(gene, levels = rev(gene_ord))]
dt[, functional_group := factor(functional_group, levels = grp_ord)]

n_sp <- length(unique(dt$sample_id))
n_g  <- length(gene_ord)

# ------------------------------------------------------------------
# 1. Full pan-gene copy-number heatmap
# ------------------------------------------------------------------
hm_w <- min(18, max(plot_width * 0.75, n_sp * 0.75 + 4.0))
hm_h <- min(38, max(plot_height, n_g * 0.19 + 2.2))

p_full <- ggplot(dt, aes(x = sample_id, y = gene, fill = copy_class)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = cell_lbl), size = 2.6, color = "white", fontface = "bold") +
  scale_fill_manual(values = copy_palette, drop = FALSE) +
  labs(title = "", x = NULL, y = NULL, fill = "Gene Copy Number") +
  theme_bw(base_size = 9.5) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1, face = "italic", size = 9),
    axis.text.y        = element_text(face = "italic", size = 7.5),
    strip.text.y       = element_text(angle = 0, face = "bold", size = 8),
    strip.text.x       = element_text(face = "bold", size = 9),
    panel.grid         = element_blank(),
    legend.position    = "top"
  )

if (use_grp_facets) {
  p_full <- p_full + facet_grid(functional_group ~ Comparison_Group, scales = "free", space = "free")
} else {
  p_full <- p_full + facet_grid(functional_group ~ ., scales = "free_y", space = "free_y")
}

save_custom_plot(p_full, paste0(organelle, "_gene_copy_heatmap"), plot_format, hm_w, hm_h, plot_dpi)

# ------------------------------------------------------------------
# 2. Focused heatmap of variable genes (lost or duplicated across taxa)
# ------------------------------------------------------------------
if (n_sp >= 2L) {
  var_genes <- dt[, .(n_states = uniqueN(copy_count)), by = gene][n_states >= 2L]$gene
  if (length(var_genes) > 0L) {
    vdt <- dt[gene %in% var_genes]
    vh  <- min(28, max(5.0, length(var_genes) * 0.25 + 2.2))

    p_var <- ggplot(vdt, aes(x = sample_id, y = gene, fill = copy_class)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = ifelse(copy_count > 0L, as.character(copy_count), "")),
                size = 2.8, color = "white", fontface = "bold") +
      scale_fill_manual(values = copy_palette, drop = FALSE) +
      labs(title = "", x = NULL, y = NULL, fill = "Gene Copy Number") +
      theme_bw(base_size = 10) +
      theme(
        axis.text.x     = element_text(angle = 45, hjust = 1, face = "italic", size = 9.5),
        axis.text.y     = element_text(face = "italic", size = 8.5),
        strip.text.y    = element_text(angle = 0, face = "bold", size = 8.5),
        panel.grid      = element_blank(),
        legend.position = "top"
      )

    if (use_grp_facets) {
      p_var <- p_var + facet_grid(functional_group ~ Comparison_Group, scales = "free", space = "free")
    } else {
      p_var <- p_var + facet_grid(functional_group ~ ., scales = "free_y", space = "free_y")
    }

    save_custom_plot(p_var, paste0(organelle, "_gene_variable_heatmap"), plot_format, hm_w, vh, plot_dpi)
  }
}

# ------------------------------------------------------------------
# 3. Intron-containing genes heatmap
# ------------------------------------------------------------------
intr_genes <- dt[copy_count > 0L, .(max_i = max(max_introns, na.rm = TRUE)), by = gene][max_i >= 1L]$gene
if (length(intr_genes) > 0L) {
  idt <- copy(dt[gene %in% intr_genes])
  idt[, intron_class := fifelse(
    copy_count == 0L, "Gene absent",
    fifelse(max_introns == 0L, "0 introns",
            fifelse(max_introns == 1L, "1 intron",
                    fifelse(max_introns == 2L, "2 introns", "3+ introns")))
  )]
  idt[, intron_class := factor(
    intron_class,
    levels = c("Gene absent", "0 introns", "1 intron", "2 introns", "3+ introns")
  )]
  idt[, intr_lbl := ifelse(copy_count > 0L & max_introns > 0L, as.character(max_introns), "")]

  intron_palette <- c(
    "Gene absent" = unname(gc_cols["absent"]),
    "0 introns"   = "#D6EAF8",
    "1 intron"    = "#5DADE2",
    "2 introns"   = "#2E86C1",
    "3+ introns"  = "#1B4F72"
  )

  ih <- min(28, max(5.0, length(intr_genes) * 0.28 + 2.2))

  p_intr <- ggplot(idt, aes(x = sample_id, y = gene, fill = intron_class)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = intr_lbl), size = 2.8, color = "white", fontface = "bold") +
    scale_fill_manual(values = intron_palette, drop = FALSE) +
    labs(title = "", x = NULL, y = NULL, fill = "Introns per Gene") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x     = element_text(angle = 45, hjust = 1, face = "italic", size = 9.5),
      axis.text.y     = element_text(face = "italic", size = 8.5),
      strip.text.y    = element_text(angle = 0, face = "bold", size = 8.5),
      panel.grid      = element_blank(),
      legend.position = "top"
    )

  if (use_grp_facets) {
    p_intr <- p_intr + facet_grid(functional_group ~ Comparison_Group, scales = "free", space = "free")
  } else {
    p_intr <- p_intr + facet_grid(functional_group ~ ., scales = "free_y", space = "free_y")
  }

  save_custom_plot(p_intr, paste0(organelle, "_intron_heatmap"), plot_format, hm_w, ih, plot_dpi)
}

cat(sprintf("[GENE_CONTENT_PLOT] Generated gene-copy and intron heatmaps for %s (%d genes, %d samples).\n",
            organelle, n_g, n_sp))
