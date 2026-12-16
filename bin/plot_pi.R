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

input_file  <- parse_arg("--input")
organelle   <- parse_arg("--organelle", "organelle")
plot_colors <- parse_arg("--plot-colors", "")
plot_format <- parse_arg("--plot-format", "pdf")
plot_width  <- as.numeric(parse_arg("--plot-width", "10"))
plot_height <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi    <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(input_file) || !file.exists(input_file)) {
  stop("Pi diversity table not found: ", input_file, call. = FALSE)
}

dt <- fread(input_file, sep = "\t", data.table = TRUE)

default_pi_colors <- c(
  "normal"         = "#3B7EA1",
  "hotspot"        = "#D95F02",
  "mean_line"      = "#333333",
  "threshold_line" = "#B22222"
)
pi_cols <- load_module_colors(plot_colors, "pi", default_pi_colors)

if (nrow(dt) == 0L) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No shared genes available for Pi diversity") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_pi_per_gene"), plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

dt[, pi := as.numeric(pi)]
dt[, pis_pct := as.numeric(pis_pct)]
dt[, variable_pct := as.numeric(variable_pct)]
dt[, Hotspot_Status := ifelse(toupper(as.character(is_hotspot)) == "TRUE", "Hotspot (> Mean + 1 SD)", "Standard")]
dt[, Hotspot_Status := factor(Hotspot_Status, levels = c("Standard", "Hotspot (> Mean + 1 SD)"))]

setorder(dt, -pi, -pis_pct, gene)
dt[, gene := factor(gene, levels = unique(gene))]

mean_pi <- mean(dt$pi, na.rm = TRUE)
sd_pi   <- if (nrow(dt) >= 2L) sd(dt$pi, na.rm = TRUE) else 0
thr_pi  <- mean_pi + sd_pi

# 1. Bar plot of Pi across all genes (ordered by Pi descending)
bar_width <- min(22, max(plot_width, nrow(dt) * 0.19))

p1 <- ggplot(dt, aes(x = gene, y = pi, fill = Hotspot_Status)) +
  geom_col(width = 0.78) +
  geom_hline(yintercept = mean_pi, linetype = "dashed",
             color = unname(pi_cols["mean_line"]), linewidth = 0.6) +
  scale_fill_manual(
    values = c(
      "Standard"               = unname(pi_cols["normal"]),
      "Hotspot (> Mean + 1 SD)" = unname(pi_cols["hotspot"])
    ),
    drop = FALSE
  ) +
  labs(
    title = "",
    x     = "Gene",
    y     = expression("Nucleotide diversity (" * pi * ")"),
    fill  = "Divergence Class"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 8.5),
    legend.position = "top"
  )

if (is.finite(sd_pi) && sd_pi > 0) {
  p1 <- p1 + geom_hline(
    yintercept = thr_pi,
    linetype   = "dotted",
    color      = unname(pi_cols["threshold_line"]),
    linewidth  = 0.7
  )
}

save_custom_plot(p1, paste0(organelle, "_pi_per_gene"), plot_format, bar_width, plot_height, plot_dpi)

# 2. Functional category distribution of Pi
cat_order <- dt[, .(med_pi = median(pi, na.rm = TRUE)), by = functional_category][order(med_pi)]$functional_category
dt[, functional_category := factor(functional_category, levels = cat_order)]

p2 <- ggplot(dt, aes(x = functional_category, y = pi)) +
  geom_boxplot(fill = unname(pi_cols["normal"]), alpha = 0.35, outlier.shape = NA) +
  geom_jitter(aes(color = Hotspot_Status), width = 0.18, size = 2.2, alpha = 0.85) +
  scale_color_manual(
    values = c(
      "Standard"               = unname(pi_cols["normal"]),
      "Hotspot (> Mean + 1 SD)" = unname(pi_cols["hotspot"])
    ),
    drop = FALSE
  ) +
  coord_flip() +
  labs(
    title = "",
    x     = "Functional Category",
    y     = expression("Nucleotide diversity (" * pi * ")"),
    color = "Divergence Class"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

cat_height <- max(plot_height, length(cat_order) * 0.38)
save_custom_plot(p2, paste0(organelle, "_pi_by_category"), plot_format, plot_width, cat_height, plot_dpi)

# 3. Barcode candidate scatter plot: Pi vs PIS% (only meaningful when PIS > 0, i.e., >= 4 taxa)
if (max(dt$pis_pct, na.rm = TRUE) > 0) {
  hot_dt <- dt[Hotspot_Status == "Hotspot (> Mean + 1 SD)"]
  p3 <- ggplot(dt, aes(x = pi, y = pis_pct, color = Hotspot_Status)) +
    geom_point(size = 2.6, alpha = 0.85) +
    scale_color_manual(
      values = c(
        "Standard"               = unname(pi_cols["normal"]),
        "Hotspot (> Mean + 1 SD)" = unname(pi_cols["hotspot"])
      ),
      drop = FALSE
    ) +
    labs(
      title = "",
      x     = expression("Nucleotide diversity (" * pi * ")"),
      y     = "Parsimony-informative sites (%)",
      color = "Divergence Class"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")

  if (nrow(hot_dt) > 0L) {
    p3 <- p3 + geom_text(
      data = hot_dt,
      aes(label = gene),
      fontface = "italic",
      size = 3.2,
      vjust = -0.7,
      check_overlap = TRUE,
      show.legend = FALSE
    )
  }

  save_custom_plot(p3, paste0(organelle, "_pi_vs_pis"), plot_format, plot_width, plot_height, plot_dpi)
}

cat(sprintf("[PI_PLOT] Generated Pi diversity plots for %s (%d genes).\n", organelle, nrow(dt)))
