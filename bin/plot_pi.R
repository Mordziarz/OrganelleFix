#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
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

input_file       <- parse_arg("--input")
gene_window_file <- parse_arg("--gene-window-input", "")
organelle        <- parse_arg("--organelle", "organelle")
plot_colors      <- parse_arg("--plot-colors", "")
plot_format      <- parse_arg("--plot-format", "pdf")
plot_width       <- as.numeric(parse_arg("--plot-width", "10"))
plot_height      <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi         <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(input_file) || !file.exists(input_file)) {
  stop("Pi diversity table not found: ", input_file, call. = FALSE)
}

dt <- fread(input_file, sep = "\t", na.strings = c("NA", ""), data.table = TRUE)

default_pi_colors <- c(
  "normal"         = "#3B7EA1",
  "hotspot"        = "#D95F02",
  "mean_line"      = "#333333",
  "threshold_line" = "#B22222"
)
pi_cols <- load_module_colors(plot_colors, "pi", default_pi_colors)

div_palette <- c(
  "Standard"                = unname(pi_cols["normal"]),
  "Hotspot (> Mean + 1 SD)" = unname(pi_cols["hotspot"])
)

if (nrow(dt) == 0L || !nzchar(gene_window_file) || !file.exists(gene_window_file) || file.info(gene_window_file)$size == 0) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No shared genes available for per-gene sliding-window Pi diversity") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_pi_sliding_window_per_gene"), plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

if (!("genomic_order" %in% names(dt))) dt[, genomic_order := seq_len(.N)]

dt[, pi := suppressWarnings(as.numeric(pi))]
dt[, aligned_length_bp := suppressWarnings(as.numeric(aligned_length_bp))]
dt[, genomic_order := as.integer(genomic_order)]
dt[, Hotspot_Status := ifelse(toupper(as.character(is_hotspot)) == "TRUE", "Hotspot (> Mean + 1 SD)", "Standard")]
dt[, Hotspot_Status := factor(Hotspot_Status, levels = c("Standard", "Hotspot (> Mean + 1 SD)"))]

mean_pi <- mean(dt$pi, na.rm = TRUE)
sd_pi   <- if (sum(!is.na(dt$pi)) >= 2L) sd(dt$pi, na.rm = TRUE) else 0
thr_pi  <- mean_pi + sd_pi

gw_dt <- fread(gene_window_file, sep = "\t", na.strings = c("NA", ""), data.table = TRUE)
if (nrow(gw_dt) > 0L) {
  gw_dt[, `:=`(
    midpoint = suppressWarnings(as.numeric(midpoint)),
    pi       = suppressWarnings(as.numeric(pi))
  )]
  gw_dt <- gw_dt[!is.na(midpoint) & !is.na(pi)]
}

if (nrow(gw_dt) == 0L) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No valid sliding-window records available") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_pi_sliding_window_per_gene"), plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

gene_meta <- dt[, .(
  gene           = as.character(gene),
  genomic_order  = genomic_order,
  gene_len       = aligned_length_bp,
  gene_pi        = pi,
  Hotspot_Status = Hotspot_Status
)]
gw_dt <- merge(gw_dt, gene_meta, by = "gene", all.x = TRUE)
gw_dt[, n_win := .N, by = gene]

order_dt <- unique(gw_dt[, .(gene, genomic_order, gene_len)])[order(genomic_order, gene)]
gw_dt[, gene_ordered := factor(gene, levels = order_dt$gene)]

gw_multi  <- gw_dt[n_win >= 2L][order(gene_ordered, midpoint)]
gw_single <- gw_dt[n_win == 1L]

# 1. Faceted overview split gene by gene (genomic order)
n_genes <- nrow(order_dt)
n_cols  <- min(6L, max(2L, as.integer(ceiling(sqrt(n_genes)))))
n_rows  <- as.integer(ceiling(n_genes / n_cols))

facet_width  <- min(24, max(plot_width, n_cols * 2.6))
facet_height <- min(45, max(plot_height, n_rows * 1.7 + 1.5))

gw_y_max <- max(gw_dt$pi, thr_pi, na.rm = TRUE)
if (!is.finite(gw_y_max) || gw_y_max <= 0) gw_y_max <- 0.01

p_facet <- ggplot(gw_dt, aes(x = midpoint, y = pi, color = Hotspot_Status, fill = Hotspot_Status)) +
  geom_hline(yintercept = mean_pi, linetype = "dashed",
             color = unname(pi_cols["mean_line"]), linewidth = 0.4) +
  scale_color_manual(values = div_palette, drop = FALSE) +
  scale_fill_manual(values = div_palette, drop = FALSE) +
  facet_wrap(~ gene_ordered, scales = "free_x", ncol = n_cols) +
  coord_cartesian(ylim = c(0, gw_y_max * 1.08)) +
  labs(
    title = "",
    x     = "Window midpoint within gene (bp)",
    y     = expression("Sliding-window nucleotide diversity (" * pi * ")"),
    color = "Divergence Class",
    fill  = "Divergence Class"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.text      = element_text(face = "italic", size = 8.5),
    axis.text.x     = element_text(size = 7),
    axis.text.y     = element_text(size = 7),
    legend.position = "top"
  )

if (nrow(gw_multi) > 0L) {
  p_facet <- p_facet +
    geom_area(data = gw_multi, aes(group = 1), alpha = 0.22, color = NA) +
    geom_line(data = gw_multi, aes(group = 1), linewidth = 0.55)
}
if (nrow(gw_single) > 0L) {
  p_facet <- p_facet + geom_point(data = gw_single, size = 1.6)
}
if (is.finite(sd_pi) && sd_pi > 0) {
  p_facet <- p_facet + geom_hline(
    yintercept = thr_pi,
    linetype   = "dotted",
    color      = unname(pi_cols["threshold_line"]),
    linewidth  = 0.45
  )
}

save_custom_plot(
  p_facet,
  paste0(organelle, "_pi_sliding_window_per_gene"),
  plot_format,
  facet_width,
  facet_height,
  plot_dpi
)

# 2. Individual sliding-window plot per gene
per_gene_dir <- "per_gene_sliding_windows"
dir.create(per_gene_dir, showWarnings = FALSE, recursive = TRUE)

for (g_name in order_dt$gene) {
  sub_dt <- gw_dt[gene == g_name][order(midpoint)]
  if (nrow(sub_dt) == 0L) next
  g_stat <- as.character(sub_dt$Hotspot_Status[1L])
  g_col  <- if (!is.na(g_stat) && g_stat == "Hotspot (> Mean + 1 SD)") {
    unname(pi_cols["hotspot"])
  } else {
    unname(pi_cols["normal"])
  }
  g_pi  <- sub_dt$gene_pi[1L]
  g_len <- sub_dt$gene_len[1L]
  if (is.na(g_len) || g_len <= 0) g_len <- max(sub_dt$gene_end, sub_dt$midpoint, na.rm = TRUE)
  y_top <- max(sub_dt$pi, thr_pi, 1e-4, na.rm = TRUE) * 1.15

  p_g <- ggplot(sub_dt, aes(x = midpoint, y = pi)) +
    geom_hline(yintercept = mean_pi, linetype = "dashed",
               color = unname(pi_cols["mean_line"]), linewidth = 0.55) +
    coord_cartesian(xlim = c(0, g_len), ylim = c(0, y_top)) +
    labs(
      title    = g_name,
      subtitle = sprintf("Aligned CDS = %d bp | Gene Pi = %.5f | Windows = %d", round(g_len), g_pi, nrow(sub_dt)),
      x        = "Window midpoint within gene (bp)",
      y        = expression("Nucleotide diversity (" * pi * ")")
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "italic", size = 13))

  if (nrow(sub_dt) >= 2L) {
    p_g <- p_g +
      geom_area(fill = g_col, alpha = 0.22) +
      geom_line(color = g_col, linewidth = 0.8) +
      geom_point(color = g_col, size = 1.6)
  } else {
    p_g <- p_g + geom_point(color = g_col, size = 3.0)
  }

  if (is.finite(sd_pi) && sd_pi > 0) {
    p_g <- p_g + geom_hline(
      yintercept = thr_pi,
      linetype   = "dotted",
      color      = unname(pi_cols["threshold_line"]),
      linewidth  = 0.65
    )
  }

  safe_g <- gsub("[^a-zA-Z0-9._-]", "_", g_name)
  out_prefix <- file.path(per_gene_dir, paste0(organelle, "_", safe_g, "_pi_sliding_window"))
  save_custom_plot(p_g, out_prefix, plot_format, plot_width, plot_height, plot_dpi)
}

cat(sprintf("[PI_PLOT] Generated per-gene sliding-window plots for %s (%d genes).\n", organelle, n_genes))
