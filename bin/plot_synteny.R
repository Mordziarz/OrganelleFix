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

genomes_file  <- parse_arg("--genomes")
links_file    <- parse_arg("--links")
pairwise_file <- parse_arg("--pairwise")
organelle     <- parse_arg("--organelle", "organelle")
target_org    <- tolower(trimws(organelle))
samples_table <- parse_arg("--samples-table", "")
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

gen_dt <- fread(genomes_file, sep = "\t", na.strings = c("NA", ""), data.table = TRUE)
lnk_dt <- if (file.exists(links_file) && file.info(links_file)$size > 0) {
  fread(links_file, sep = "\t", data.table = TRUE)
} else data.table()
pw_dt <- if (file.exists(pairwise_file) && file.info(pairwise_file)$size > 0) {
  fread(pairwise_file, sep = "\t", data.table = TRUE)
} else data.table()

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

default_syn_colors <- c(
  "collinear" = "#3B7EA1",
  "inverted"  = "#D95F02",
  "backbone"  = "#2C3E50"
)
syn_cols <- load_module_colors(plot_colors, "synteny", default_syn_colors)

orient_palette <- c(
  "Collinear (+)" = unname(syn_cols["collinear"]),
  "Inverted (-)"  = unname(syn_cols["inverted"])
)

if (nrow(gen_dt) < 2L) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "At least 2 genomes are required for synteny analysis") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_synteny_ribbons"), plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

setorder(gen_dt, track_order)
n_sp <- nrow(gen_dt)
gen_dt[, y_pos := rev(seq_len(n_sp))]
gen_dt[, len_kb := as.numeric(total_bp) / 1000]
gen_dt[, Comparison_Group := ifelse(sample_id %in% names(group_map), unname(group_map[sample_id]), "Unassigned")]
show_grp <- length(unique(gen_dt$Comparison_Group[gen_dt$Comparison_Group != "Unassigned"])) >= 2L

gen_dt[, track_label := ifelse(
  show_grp & Comparison_Group != "Unassigned",
  sprintf("%s\n[%s | %.1f kb]", sample_id, Comparison_Group, len_kb),
  sprintf("%s\n(%.1f kb)", sample_id, len_kb)
)]

# 1. Stacked collinearity ribbon plot across adjacent genomes
bar_h <- 0.085
y_map <- setNames(gen_dt$y_pos, gen_dt$sample_id)

poly_dt <- data.table()
if (nrow(lnk_dt) > 0L) {
  lnk_dt[, `:=`(
    qstart = as.numeric(qstart) / 1000,
    qend   = as.numeric(qend) / 1000,
    sstart = as.numeric(sstart) / 1000,
    send   = as.numeric(send) / 1000,
    length = as.numeric(length),
    Orient = ifelse(tolower(orientation) == "inverted", "Inverted (-)", "Collinear (+)")
  )]
  lnk_dt[, draw_ord := ifelse(Orient == "Inverted (-)", 2L, 1L)]
  setorder(lnk_dt, draw_ord, length)
  lnk_dt[, poly_id := seq_len(.N)]

  poly_list <- vector("list", nrow(lnk_dt))
  for (k in seq_len(nrow(lnk_dt))) {
    r  <- lnk_dt[k]
    y1 <- unname(y_map[r$sample_1]) - bar_h
    y2 <- unname(y_map[r$sample_2]) + bar_h
    if (is.na(y1) || is.na(y2)) next
    poly_list[[k]] <- data.table(
      poly_id = r$poly_id,
      Orient  = r$Orient,
      x       = c(r$qstart, r$qend, r$send, r$sstart),
      y       = c(y1, y1, y2, y2)
    )
  }
  poly_dt <- rbindlist(Filter(Negate(is.null), poly_list))
  if (nrow(poly_dt) > 0L) {
    poly_dt[, Orient := factor(Orient, levels = c("Collinear (+)", "Inverted (-)"))]
  }
}

# Contig break markers for multi-contig assemblies
brk_list <- list()
if ("contig_breaks_bp" %in% names(gen_dt)) {
  for (i in seq_len(nrow(gen_dt))) {
    bstr <- gen_dt$contig_breaks_bp[i]
    if (!is.na(bstr) && nzchar(bstr)) {
      bvals <- suppressWarnings(as.numeric(unlist(strsplit(as.character(bstr), ";", fixed = TRUE))))
      bvals <- bvals[is.finite(bvals) & bvals > 0]
      if (length(bvals) > 0L) {
        brk_list[[length(brk_list) + 1L]] <- data.table(
          x    = bvals / 1000,
          ymin = gen_dt$y_pos[i] - bar_h,
          ymax = gen_dt$y_pos[i] + bar_h
        )
      }
    }
  }
}
brk_dt <- if (length(brk_list) > 0L) rbindlist(brk_list) else data.table()

max_kb <- max(gen_dt$len_kb, na.rm = TRUE)
p_rib <- ggplot()

if (nrow(poly_dt) > 0L) {
  p_rib <- p_rib + geom_polygon(
    data = poly_dt,
    aes(x = x, y = y, group = poly_id, fill = Orient),
    alpha = 0.55,
    color = NA
  )
}

p_rib <- p_rib +
  geom_rect(
    data = gen_dt,
    aes(xmin = 0, xmax = len_kb, ymin = y_pos - bar_h, ymax = y_pos + bar_h),
    fill = unname(syn_cols["backbone"]),
    color = "#111111",
    linewidth = 0.35
  )

if (nrow(brk_dt) > 0L) {
  p_rib <- p_rib + geom_segment(
    data = brk_dt,
    aes(x = x, xend = x, y = ymin, yend = ymax),
    color = "white",
    linewidth = 0.65
  )
}

p_rib <- p_rib +
  scale_fill_manual(values = orient_palette, drop = FALSE) +
  scale_y_continuous(
    breaks = gen_dt$y_pos,
    labels = gen_dt$track_label,
    limits = c(0.65, n_sp + 0.35)
  ) +
  scale_x_continuous(
    limits = c(0, max_kb * 1.02),
    expand = c(0.01, 0.01)
  ) +
  labs(
    title = "",
    x     = "Genome position (kb)",
    y     = NULL,
    fill  = "Synteny Block Orientation"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.y        = element_text(face = "italic", size = 9.5, color = "#111111"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = "top"
  )

rib_width  <- max(plot_width, 12)
rib_height <- max(plot_height, n_sp * 1.15 + 1.4)
save_custom_plot(p_rib, paste0(organelle, "_synteny_ribbons"), plot_format, rib_width, rib_height, plot_dpi)

# 2. Pairwise synteny dotplots (faceted)
if (nrow(pw_dt) > 0L) {
  pw_dt[, `:=`(
    qstart = as.numeric(qstart) / 1000,
    qend   = as.numeric(qend) / 1000,
    sstart = as.numeric(sstart) / 1000,
    send   = as.numeric(send) / 1000,
    Orient = ifelse(tolower(orientation) == "inverted", "Inverted (-)", "Collinear (+)"),
    pair   = paste0(sample_1, " vs ", sample_2)
  )]
  pw_dt[, Orient := factor(Orient, levels = c("Collinear (+)", "Inverted (-)"))]

  all_pairs <- unique(pw_dt$pair)
  if (length(all_pairs) > 15L) {
    adj_pairs <- unique(paste0(lnk_dt$sample_1, " vs ", lnk_dt$sample_2))
    keep_pairs <- if (length(adj_pairs) > 0L) adj_pairs else all_pairs[1:15]
    pw_dt <- pw_dt[pair %in% keep_pairs]
    all_pairs <- unique(pw_dt$pair)
  }
  pw_dt[, pair := factor(pair, levels = all_pairs)]

  n_panels <- length(all_pairs)
  n_cols   <- min(4L, max(1L, as.integer(ceiling(sqrt(n_panels)))))
  n_rows   <- as.integer(ceiling(n_panels / n_cols))

  dot_width  <- min(20, max(plot_width, n_cols * 3.8))
  dot_height <- min(24, max(plot_height, n_rows * 3.5 + 1.2))

  p_dot <- ggplot(pw_dt, aes(x = qstart, y = sstart, xend = qend, yend = send, color = Orient)) +
    geom_segment(linewidth = 0.85, alpha = 0.85) +
    scale_color_manual(values = orient_palette, drop = FALSE) +
    facet_wrap(~ pair, scales = "free", ncol = n_cols) +
    labs(
      title = "",
      x     = "Genome 1 position (kb)",
      y     = "Genome 2 position (kb)",
      color = "Orientation"
    ) +
    theme_bw(base_size = 10) +
    theme(
      strip.text      = element_text(face = "italic", size = 9),
      legend.position = "top"
    )

  save_custom_plot(p_dot, paste0(organelle, "_synteny_dotplots"), plot_format, dot_width, dot_height, plot_dpi)
}

cat(sprintf("[SYNTENY_PLOT] Saved synteny ribbon and dotplot figures for %s (%d genomes).\n", organelle, n_sp))
