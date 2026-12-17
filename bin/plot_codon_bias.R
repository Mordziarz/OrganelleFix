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
samples_table <- parse_arg("--samples-table", "")
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(input_file) || !file.exists(input_file)) {
  stop("Codon bias table not found: ", input_file, call. = FALSE)
}

dt <- fread(input_file, sep = "\t", na.strings = c("NA", ""), data.table = TRUE)

default_cb_colors <- c(
  "curve"        = "#B22222",
  "regression"   = "#1B4F72",
  "neutral_line" = "#555555",
  "mean_point"   = "#D95F02"
)
cb_cols <- load_module_colors(plot_colors, "codon_bias", default_cb_colors)

if (nrow(dt) == 0L) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No CDS met minimum length for codon bias analysis") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_enc_plot"), plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

num_cols <- c("gc12", "gc3", "gc3s", "enc", "enc_expected", "enc_ratio", "pr2_a3_at3", "pr2_g3_gc3")
for (cc in intersect(num_cols, names(dt))) {
  dt[, (cc) := suppressWarnings(as.numeric(get(cc)))]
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
    st_sub <- st[organelle == tolower(trimws(organelle))]
    st_sub <- st[st$organelle == tolower(trimws(organelle))]
    if (nrow(st_sub) > 0L) {
      group_map <- setNames(trimws(as.character(st_sub$comparison_group)), st_sub$sample_id)
    }
  }
}

dt[, sample_id := trimws(as.character(sample_id))]
dt[, Comparison_Group := ifelse(sample_id %in% names(group_map), unname(group_map[sample_id]), "Unassigned")]

samples_uniq <- sort(unique(dt$sample_id))
n_sp   <- length(samples_uniq)
n_cols <- min(4L, max(1L, as.integer(ceiling(sqrt(n_sp)))))
n_rows <- as.integer(ceiling(n_sp / n_cols))

grid_w <- min(18, max(plot_width,  n_cols * 3.8))
grid_h <- min(22, max(plot_height, n_rows * 3.4 + 1.2))

fg_palette <- c(
  "Photosynthesis"            = "#2E8B57",
  "Oxidative phosphorylation" = "#D95F02",
  "Genetic system"            = "#3B7EA1",
  "Cytochrome c biogenesis"   = "#7570B3",
  "Other plastid genes"       = "#8C564B",
  "Other mitochondrial genes" = "#8C564B"
)

# ------------------------------------------------------------------
# 1. ENC-plot (ENC vs GC3s + Wright 1990 expected curve)
# ------------------------------------------------------------------
s_seq <- seq(0.01, 0.99, length.out = 200)
wright_df <- data.frame(
  gc3s = s_seq,
  enc  = pmin(61, pmax(20, 2 + s_seq + 29 / (s_seq^2 + (1 - s_seq)^2)))
)

x_min_enc <- max(0, floor(min(dt$gc3s, na.rm = TRUE) * 10) / 10 - 0.05)
x_max_enc <- min(1, ceiling(max(dt$gc3s, na.rm = TRUE) * 10) / 10 + 0.05)
if (x_max_enc - x_min_enc < 0.35) {
  mid <- (x_min_enc + x_max_enc) / 2
  x_min_enc <- max(0, mid - 0.20)
  x_max_enc <- min(1, mid + 0.20)
}

p_enc <- ggplot(dt, aes(x = gc3s, y = enc)) +
  geom_line(
    data = wright_df,
    aes(x = gc3s, y = enc),
    inherit.aes = FALSE,
    color = unname(cb_cols["curve"]),
    linewidth = 0.85
  ) +
  geom_point(aes(color = functional_group), size = 2.0, alpha = 0.82) +
  scale_color_manual(values = fg_palette, drop = TRUE) +
  coord_cartesian(xlim = c(x_min_enc, x_max_enc), ylim = c(20, 62)) +
  facet_wrap(~ sample_id, ncol = n_cols) +
  labs(
    title = "",
    x     = "GC3s (synonymous 3rd codon position GC)",
    y     = "Effective Number of Codons (ENC)",
    color = "Functional Group"
  ) +
  theme_bw(base_size = 10) +
  theme(
    strip.text      = element_text(face = "italic", size = 9.5),
    legend.position = "top"
  )

save_custom_plot(p_enc, paste0(organelle, "_enc_plot"), plot_format, grid_w, grid_h, plot_dpi)

# ------------------------------------------------------------------
# 2. Neutrality plot (GC12 vs GC3 + OLS regression)
# ------------------------------------------------------------------
reg_labels <- list()
for (sp in samples_uniq) {
  sub <- dt[sample_id == sp & !is.na(gc3) & !is.na(gc12)]
  lbl <- ""
  if (nrow(sub) >= 3L && sd(sub$gc3) > 0) {
    fit <- tryCatch(lm(gc12 ~ gc3, data = sub), error = function(e) NULL)
    if (!is.null(fit)) {
      sm <- summary(fit)
      sl <- coef(fit)[2L]
      ic <- coef(fit)[1L]
      r2 <- sm$r.squared
      pv <- if (nrow(sm$coefficients) >= 2L) sm$coefficients[2L, 4L] else NA_real_
      lbl <- sprintf("y = %.3fx + %.3f\nR² = %.3f, p = %.2g", sl, ic, r2, pv)
    }
  }
  reg_labels[[sp]] <- data.table(sample_id = sp, reg_lbl = lbl)
}
reg_dt <- rbindlist(reg_labels)

x_lim_n <- range(dt$gc3, na.rm = TRUE)
y_lim_n <- range(dt$gc12, na.rm = TRUE)
x_pad_n <- max(0.05, diff(x_lim_n) * 0.12)
y_pad_n <- max(0.05, diff(y_lim_n) * 0.18)

p_neut <- ggplot(dt, aes(x = gc3, y = gc12)) +
  geom_abline(
    slope = 1, intercept = 0,
    linetype = "dashed",
    color = unname(cb_cols["neutral_line"]),
    linewidth = 0.55
  ) +
  geom_point(aes(color = functional_group), size = 2.0, alpha = 0.82) +
  geom_smooth(
    method = "lm", se = TRUE,
    color = unname(cb_cols["regression"]),
    fill  = unname(cb_cols["regression"]),
    alpha = 0.16,
    linewidth = 0.8
  ) +
  geom_text(
    data = reg_dt,
    aes(x = Inf, y = Inf, label = reg_lbl),
    inherit.aes = FALSE,
    hjust = 1.06, vjust = 1.15,
    size = 2.8, color = "#111111"
  ) +
  scale_color_manual(values = fg_palette, drop = TRUE) +
  coord_cartesian(
    xlim = c(max(0, x_lim_n[1L] - x_pad_n), min(1, x_lim_n[2L] + x_pad_n)),
    ylim = c(max(0, y_lim_n[1L] - y_pad_n), min(1, y_lim_n[2L] + y_pad_n))
  ) +
  facet_wrap(~ sample_id, ncol = n_cols) +
  labs(
    title = "",
    x     = "GC3 (3rd codon position GC)",
    y     = "GC12 (mean of 1st and 2nd codon position GC)",
    color = "Functional Group"
  ) +
  theme_bw(base_size = 10) +
  theme(
    strip.text      = element_text(face = "italic", size = 9.5),
    legend.position = "top"
  )

save_custom_plot(p_neut, paste0(organelle, "_neutrality_plot"), plot_format, grid_w, grid_h, plot_dpi)

# ------------------------------------------------------------------
# 3. PR2-bias plot (A3/(A3+T3) vs G3/(G3+C3) on 4-fold degenerate codons)
# ------------------------------------------------------------------
pr2_dt <- dt[!is.na(pr2_a3_at3) & !is.na(pr2_g3_gc3)]
if (nrow(pr2_dt) > 0L) {
  pr2_means <- pr2_dt[, .(
    mean_g3 = mean(pr2_g3_gc3, na.rm = TRUE),
    mean_a3 = mean(pr2_a3_at3, na.rm = TRUE)
  ), by = sample_id]
  pr2_means[, mean_lbl := sprintf("Mean: (%.2f, %.2f)", mean_g3, mean_a3)]

  p_pr2 <- ggplot(pr2_dt, aes(x = pr2_g3_gc3, y = pr2_a3_at3)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = unname(cb_cols["neutral_line"]), linewidth = 0.55) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = unname(cb_cols["neutral_line"]), linewidth = 0.55) +
    geom_point(aes(color = functional_group), size = 2.0, alpha = 0.78) +
    geom_point(
      data = pr2_means,
      aes(x = mean_g3, y = mean_a3),
      inherit.aes = FALSE,
      shape = 18, size = 3.8,
      color = unname(cb_cols["mean_point"])
    ) +
    geom_text(
      data = pr2_means,
      aes(x = 0.03, y = 0.97, label = mean_lbl),
      inherit.aes = FALSE,
      hjust = 0, vjust = 1,
      size = 2.8, fontface = "bold",
      color = unname(cb_cols["mean_point"])
    ) +
    scale_color_manual(values = fg_palette, drop = TRUE) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    facet_wrap(~ sample_id, ncol = n_cols) +
    labs(
      title = "",
      x     = "G3 / (G3 + C3) at 4-fold degenerate sites",
      y     = "A3 / (A3 + T3) at 4-fold degenerate sites",
      color = "Functional Group"
    ) +
    theme_bw(base_size = 10) +
    theme(
      strip.text      = element_text(face = "italic", size = 9.5),
      legend.position = "top"
    )

  save_custom_plot(p_pr2, paste0(organelle, "_pr2_bias_plot"), plot_format, grid_w, grid_h, plot_dpi)
}

# ------------------------------------------------------------------
# 4. ENC ratio distribution across samples ((ENC_exp - ENC) / ENC_exp)
# ------------------------------------------------------------------
use_facets <- length(unique(dt$Comparison_Group[dt$Comparison_Group != "Unassigned"])) >= 2L
p_ratio <- ggplot(dt, aes(x = sample_id, y = enc_ratio)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = unname(cb_cols["curve"]), linewidth = 0.55) +
  geom_boxplot(fill = "#3B7EA1", alpha = 0.35, outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(color = functional_group), width = 0.16, size = 1.7, alpha = 0.78) +
  scale_color_manual(values = fg_palette, drop = TRUE) +
  coord_flip() +
  labs(
    title = "",
    x     = "Sample",
    y     = expression("ENC ratio  [" * (ENC[exp] - ENC[obs]) / ENC[exp] * "]"),
    color = "Functional Group"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.y     = element_text(face = "italic"),
    legend.position = "top"
  )

if (use_facets) {
  p_ratio <- p_ratio + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
}

ratio_h <- max(plot_height, n_sp * 0.55 + 1.8)
save_custom_plot(p_ratio, paste0(organelle, "_enc_ratio_dist"), plot_format, plot_width, ratio_h, plot_dpi)

cat(sprintf("[CODON_BIAS_PLOT] Generated ENC, Neutrality, PR2, and ENC-ratio plots for %s (%d samples).\n",
            organelle, n_sp))
