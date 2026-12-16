#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggridges)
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

input_file       <- parse_arg("--input")
window_file      <- parse_arg("--window-input", "")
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

dt <- fread(input_file, sep = "\t", data.table = TRUE)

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

if (nrow(dt) == 0L) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No shared genes available for Pi diversity") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_pi_per_gene"), plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

if (!("genomic_order" %in% names(dt))) dt[, genomic_order := seq_len(.N)]

dt[, pi := as.numeric(pi)]
dt[, pis_pct := as.numeric(pis_pct)]
dt[, variable_pct := as.numeric(variable_pct)]
dt[, genomic_order := as.integer(genomic_order)]
dt[, Hotspot_Status := ifelse(toupper(as.character(is_hotspot)) == "TRUE", "Hotspot (> Mean + 1 SD)", "Standard")]
dt[, Hotspot_Status := factor(Hotspot_Status, levels = c("Standard", "Hotspot (> Mean + 1 SD)"))]

setorder(dt, -pi, -pis_pct, gene)
dt[, gene := factor(gene, levels = unique(gene))]

mean_pi <- mean(dt$pi, na.rm = TRUE)
sd_pi   <- if (nrow(dt) >= 2L) sd(dt$pi, na.rm = TRUE) else 0
thr_pi  <- mean_pi + sd_pi

# ------------------------------------------------------------------
# 1. Sliding-window Pi plot along concatenated CDS (genomic order)
# ------------------------------------------------------------------
if (nzchar(window_file) && file.exists(window_file) && file.info(window_file)$size > 0) {
  win_dt <- fread(window_file, sep = "\t", data.table = TRUE)
  if (nrow(win_dt) >= 2L) {
    win_dt[, `:=`(
      midpoint = as.numeric(midpoint),
      pi       = as.numeric(pi),
      is_hot   = toupper(as.character(is_hotspot)) == "TRUE"
    )]

    w_mean <- mean(win_dt$pi, na.rm = TRUE)
    w_sd   <- sd(win_dt$pi, na.rm = TRUE)
    w_thr  <- w_mean + w_sd
    w_max  <- max(win_dt$pi, na.rm = TRUE)

    peak_dt <- data.table()
    if (any(win_dt$is_hot)) {
      hot_idx <- which(win_dt$is_hot)
      grp_id  <- cumsum(c(1L, diff(hot_idx) > 1L))
      hot_sub <- win_dt[hot_idx]
      hot_sub[, cluster := grp_id]
      peak_dt <- hot_sub[, .SD[which.max(pi)], by = cluster]
      peak_dt[, peak_label := vapply(strsplit(as.character(genes_covered), ",", fixed = TRUE), function(g) {
        if (length(g) <= 2L) paste(g, collapse = "/") else paste0(g[1L], "/", g[2L], "+")
      }, character(1L))]
      setorder(peak_dt, -pi)
      if (nrow(peak_dt) > 15L) peak_dt <- peak_dt[1:15]
    }

    sw_width <- max(plot_width, 12)
    p_sw <- ggplot(win_dt, aes(x = midpoint / 1000, y = pi)) +
      geom_area(fill = unname(pi_cols["normal"]), alpha = 0.20) +
      geom_line(color = unname(pi_cols["normal"]), linewidth = 0.7) +
      geom_hline(yintercept = w_mean, linetype = "dashed",
                 color = unname(pi_cols["mean_line"]), linewidth = 0.55) +
      labs(
        title = "",
        x     = "Concatenated CDS position (kb, genomic gene order)",
        y     = expression("Nucleotide diversity (" * pi * ")")
      ) +
      theme_bw(base_size = 11)

    if (is.finite(w_sd) && w_sd > 0) {
      p_sw <- p_sw + geom_hline(
        yintercept = w_thr,
        linetype   = "dotted",
        color      = unname(pi_cols["threshold_line"]),
        linewidth  = 0.7
      )
    }

    if (nrow(peak_dt) > 0L) {
      p_sw <- p_sw +
        geom_point(data = peak_dt, color = unname(pi_cols["hotspot"]), size = 2.3) +
        geom_text(
          data = peak_dt,
          aes(label = peak_label),
          color = unname(pi_cols["hotspot"]),
          fontface = "italic",
          size = 3.0,
          vjust = -0.65,
          check_overlap = TRUE
        ) +
        coord_cartesian(ylim = c(0, max(w_max * 1.18, 1e-4)))
    }

    save_custom_plot(p_sw, paste0(organelle, "_pi_sliding_window"), plot_format, sw_width, plot_height, plot_dpi)
  }
}

# ------------------------------------------------------------------
# 2. Per-gene sliding-window plots (faceted overview + individual files)
#    and per-gene ridgeline density plot
# ------------------------------------------------------------------
if (nzchar(gene_window_file) && file.exists(gene_window_file) && file.info(gene_window_file)$size > 0) {
  gw_dt <- fread(gene_window_file, sep = "\t", data.table = TRUE)
  if (nrow(gw_dt) > 0L) {
    gw_dt[, `:=`(
      midpoint = as.numeric(midpoint),
      pi       = as.numeric(pi)
    )]

    gene_meta <- dt[, .(
      gene           = as.character(gene),
      genomic_order  = genomic_order,
      gene_pi        = pi,
      Hotspot_Status = Hotspot_Status
    )]
    gw_dt <- merge(gw_dt, gene_meta, by = "gene", all.x = TRUE)
    gw_dt[, n_win := .N, by = gene]

    # 2A. Faceted sliding-window plot split gene by gene (genomic order)
    order_dt <- unique(gw_dt[, .(gene, genomic_order)])[order(genomic_order, gene)]
    gw_dt[, gene_ordered := factor(gene, levels = order_dt$gene)]

    gw_multi  <- gw_dt[n_win >= 2L][order(gene_ordered, midpoint)]
    gw_single <- gw_dt[n_win == 1L]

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
        x     = "Position within gene (bp)",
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
      p_facet <- p_facet +
        geom_point(data = gw_single, size = 1.6)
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

    # 2B. Individual sliding-window file per gene
    per_gene_dir <- "per_gene_sliding_windows"
    dir.create(per_gene_dir, showWarnings = FALSE, recursive = TRUE)

    for (g_name in order_dt$gene) {
      sub_dt <- gw_dt[gene == g_name][order(midpoint)]
      g_stat <- as.character(sub_dt$Hotspot_Status[1L])
      g_col  <- if (!is.na(g_stat) && g_stat == "Hotspot (> Mean + 1 SD)") {
        unname(pi_cols["hotspot"])
      } else {
        unname(pi_cols["normal"])
      }
      g_pi   <- sub_dt$gene_pi[1L]
      y_top  <- max(sub_dt$pi, thr_pi, 1e-4, na.rm = TRUE) * 1.15

      p_g <- ggplot(sub_dt, aes(x = midpoint, y = pi)) +
        geom_hline(yintercept = mean_pi, linetype = "dashed",
                   color = unname(pi_cols["mean_line"]), linewidth = 0.55) +
        coord_cartesian(ylim = c(0, y_top)) +
        labs(
          title    = g_name,
          subtitle = sprintf("Gene Pi = %.5f | Windows = %d", g_pi, nrow(sub_dt)),
          x        = "Position within gene (bp)",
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
        p_g <- p_g +
          geom_point(color = g_col, size = 3.0)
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

    # 2C. Per-gene density (ridgeline) plot from intra-gene sliding windows
    gw_stats <- gw_dt[, .(
      n_win   = .N,
      sd_win  = sd(pi, na.rm = TRUE),
      max_win = max(pi, na.rm = TRUE)
    ), by = gene]

    valid_ridge_genes <- gw_stats[n_win >= 3L & !is.na(sd_win) & sd_win > 0]$gene
    ridge_dt <- gw_dt[gene %in% valid_ridge_genes]

    if (nrow(ridge_dt) >= 3L && length(valid_ridge_genes) >= 1L) {
      gene_ord <- ridge_dt[, .(mean_win_pi = mean(pi, na.rm = TRUE)), by = gene][order(mean_win_pi)]$gene
      ridge_dt[, gene := factor(gene, levels = gene_ord)]

      x_cap <- quantile(ridge_dt$pi, probs = 0.99, na.rm = TRUE)
      x_max <- max(ridge_dt$pi, na.rm = TRUE)
      if (!is.finite(x_max) || x_max <= 0) x_max <- 0.01
      xlim_upper <- if (is.finite(x_cap) && x_cap > 0 && x_max > x_cap * 1.8) x_cap * 1.25 else x_max * 1.05

      ridge_height <- min(45, max(plot_height, length(gene_ord) * 0.26 + 1.5))

      p_ridge <- ggplot(ridge_dt, aes(x = pi, y = gene, fill = Hotspot_Status)) +
        ggridges::geom_density_ridges(
          alpha = 0.72,
          scale = 1.15,
          rel_min_height = 0.01,
          linewidth = 0.35
        ) +
        geom_vline(xintercept = mean_pi, linetype = "dashed",
                   color = unname(pi_cols["mean_line"]), linewidth = 0.5) +
        scale_fill_manual(values = div_palette, drop = FALSE) +
        coord_cartesian(xlim = c(0, xlim_upper)) +
        labs(
          title = "",
          x     = expression("Intra-gene sliding-window nucleotide diversity (" * pi * ")"),
          y     = "Gene",
          fill  = "Divergence Class"
        ) +
        theme_bw(base_size = 10) +
        theme(
          axis.text.y     = element_text(face = "italic", size = 8.5),
          legend.position = "top"
        )

      if (is.finite(sd_pi) && sd_pi > 0) {
        p_ridge <- p_ridge + geom_vline(
          xintercept = thr_pi,
          linetype   = "dotted",
          color      = unname(pi_cols["threshold_line"]),
          linewidth  = 0.65
        )
      }

      save_custom_plot(p_ridge, paste0(organelle, "_pi_density_per_gene"), plot_format, plot_width, ridge_height, plot_dpi)
    }
  }
}

# ------------------------------------------------------------------
# 3. Global density plot of gene-level Pi distribution
# ------------------------------------------------------------------
if (nrow(dt) >= 3L && is.finite(sd_pi) && sd_pi > 0) {
  p_dens <- ggplot(dt, aes(x = pi)) +
    geom_density(fill = unname(pi_cols["normal"]), color = unname(pi_cols["normal"]),
                 alpha = 0.30, linewidth = 0.9) +
    geom_rug(aes(color = Hotspot_Status), sides = "b", alpha = 0.85, linewidth = 0.6) +
    geom_vline(xintercept = mean_pi, linetype = "dashed",
               color = unname(pi_cols["mean_line"]), linewidth = 0.65) +
    geom_vline(xintercept = thr_pi, linetype = "dotted",
               color = unname(pi_cols["threshold_line"]), linewidth = 0.75) +
    scale_color_manual(values = div_palette, drop = FALSE) +
    labs(
      title = "",
      x     = expression("Gene-level nucleotide diversity (" * pi * ")"),
      y     = "Density",
      color = "Divergence Class"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")

  save_custom_plot(p_dens, paste0(organelle, "_pi_density_global"), plot_format, plot_width, plot_height, plot_dpi)
}

# ------------------------------------------------------------------
# 4. Bar plot of Pi across all genes (ordered by Pi descending)
# ------------------------------------------------------------------
bar_width <- min(22, max(plot_width, nrow(dt) * 0.19))

p1 <- ggplot(dt, aes(x = gene, y = pi, fill = Hotspot_Status)) +
  geom_col(width = 0.78) +
  geom_hline(yintercept = mean_pi, linetype = "dashed",
             color = unname(pi_cols["mean_line"]), linewidth = 0.6) +
  scale_fill_manual(values = div_palette, drop = FALSE) +
  labs(
    title = "",
    x     = "Gene",
    y     = expression("Nucleotide diversity (" * pi * ")"),
    fill  = "Divergence Class"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 8.5),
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

# ------------------------------------------------------------------
# 5. Functional category distribution of Pi
# ------------------------------------------------------------------
cat_order <- dt[, .(med_pi = median(pi, na.rm = TRUE)), by = functional_category][order(med_pi)]$functional_category
dt[, functional_category := factor(functional_category, levels = cat_order)]

p2 <- ggplot(dt, aes(x = functional_category, y = pi)) +
  geom_boxplot(fill = unname(pi_cols["normal"]), alpha = 0.35, outlier.shape = NA) +
  geom_jitter(aes(color = Hotspot_Status), width = 0.18, size = 2.2, alpha = 0.85) +
  scale_color_manual(values = div_palette, drop = FALSE) +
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

# ------------------------------------------------------------------
# 6. Barcode candidate scatter plot: Pi vs PIS% (when PIS > 0)
# ------------------------------------------------------------------
if (max(dt$pis_pct, na.rm = TRUE) > 0) {
  hot_dt <- dt[Hotspot_Status == "Hotspot (> Mean + 1 SD)"]
  p3 <- ggplot(dt, aes(x = pi, y = pis_pct, color = Hotspot_Status)) +
    geom_point(size = 2.6, alpha = 0.85) +
    scale_color_manual(values = div_palette, drop = FALSE) +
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

cat(sprintf("[PI_PLOT] Generated Pi diversity, per-gene sliding-window, and density plots for %s (%d genes).\n",
            organelle, nrow(dt)))
