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

samples_table <- parse_arg("--samples-table", "")
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

target_org <- "plastome"
group_map  <- character(0)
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

tsv_files <- sort(list.files(pattern = "_ir_boundaries\\.tsv$"))
tsv_files <- tsv_files[tsv_files != "plastome_ir_boundaries.tsv"]

dt_list <- lapply(tsv_files, function(f) {
  tryCatch(fread(f, sep = "\t", na.strings = c("NA", ""), data.table = TRUE), error = function(e) NULL)
})
dt_list <- Filter(function(x) !is.null(x) && nrow(x) > 0L, dt_list)

if (length(dt_list) == 0L) {
  fwrite(data.table(sample_id = character(), ir_status = character()), "plastome_ir_boundaries.tsv", sep = "\t")
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No plastome IR boundary data available") +
    theme_void()
  save_custom_plot(p_empty, "plastome_ir_structure", plot_format, plot_width, plot_height, plot_dpi)
  quit(save = "no", status = 0)
}

dt <- rbindlist(dt_list, fill = TRUE)
dt[, sample_id := trimws(as.character(sample_id))]
dt[, Comparison_Group := ifelse(sample_id %in% names(group_map), unname(group_map[sample_id]), "Unassigned")]
setorder(dt, Comparison_Group, sample_id)

num_cols <- c("total_bp", "lsc_bp", "lsc_pct", "ssc_bp", "ssc_pct", "irb_bp", "irb_pct", "ira_bp", "ira_pct", "ir_identity")
for (cc in intersect(num_cols, names(dt))) {
  dt[, (cc) := suppressWarnings(as.numeric(get(cc)))]
}

fwrite(dt, "plastome_ir_boundaries.tsv", sep = "\t", na = "NA")

# Group comparison statistics (if >= 2 comparison groups and >= 4 IR-detected plastomes)
ir_ok <- dt[ir_status == "IR_detected" & !is.na(lsc_bp) & !is.na(irb_bp) & !is.na(ssc_bp)]
valid_groups <- unique(ir_ok$Comparison_Group[ir_ok$Comparison_Group != "Unassigned"])
if (length(valid_groups) >= 2L && nrow(ir_ok[Comparison_Group %in% valid_groups]) >= 4L) {
  stat_dt <- ir_ok[Comparison_Group %in% valid_groups]
  stat_dt[, ir_mean_bp := (irb_bp + ira_bp) / 2]

  metrics <- c("total_bp", "lsc_bp", "ssc_bp", "ir_mean_bp")
  stat_rows <- list()

  for (m in metrics) {
    grp_sum <- stat_dt[, .(
      metric    = m,
      n         = .N,
      mean_bp   = round(mean(get(m), na.rm = TRUE), 1),
      sd_bp     = round(sd(get(m), na.rm = TRUE), 1),
      median_bp = round(median(get(m), na.rm = TRUE), 1)
    ), by = Comparison_Group]

    t_res <- tryCatch({
      fml <- as.formula(paste(m, "~ Comparison_Group"))
      if (length(valid_groups) == 2L) {
        wt <- wilcox.test(fml, data = stat_dt, exact = FALSE)
        list(method = "Wilcoxon rank-sum", stat = unname(wt$statistic), p = wt$p.value)
      } else {
        kt <- kruskal.test(fml, data = stat_dt)
        list(method = "Kruskal-Wallis", stat = unname(kt$statistic), p = kt$p.value)
      }
    }, error = function(e) list(method = "NA", stat = NA_real_, p = NA_real_))

    grp_sum[, `:=`(
      test_method    = t_res$method,
      test_statistic = round(as.numeric(t_res$stat), 4),
      p_value        = signif(as.numeric(t_res$p), 4)
    )]
    stat_rows[[m]] <- grp_sum
  }

  fwrite(rbindlist(stat_rows), "plastome_ir_group_stats.tsv", sep = "\t", na = "NA")
}

default_ir_colors <- c(
  "LSC"   = "#4E79A7",
  "IRb"   = "#F28E2B",
  "SSC"   = "#59A14F",
  "IRa"   = "#E15759",
  "No_IR" = "#999999"
)
ir_cols <- load_module_colors(plot_colors, "ir", default_ir_colors)
reg_levels <- c("LSC", "IRb", "SSC", "IRa", "No_IR")

# Build long table for structure & proportion plots
long_list <- list()
for (i in seq_len(nrow(dt))) {
  r <- dt[i]
  if (r$ir_status == "IR_detected" && !is.na(r$lsc_bp)) {
    long_list[[i]] <- data.table(
      sample_id        = r$sample_id,
      Comparison_Group = r$Comparison_Group,
      Region           = c("LSC", "IRb", "SSC", "IRa"),
      Length_bp        = c(r$lsc_bp, r$irb_bp, r$ssc_bp, r$ira_bp),
      Pct              = c(r$lsc_pct, r$irb_pct, r$ssc_pct, r$ira_pct)
    )
  } else {
    long_list[[i]] <- data.table(
      sample_id        = r$sample_id,
      Comparison_Group = r$Comparison_Group,
      Region           = "No_IR",
      Length_bp        = r$total_bp,
      Pct              = 100.0
    )
  }
}
long_dt <- rbindlist(long_list)
long_dt[, Region := factor(Region, levels = reg_levels)]
long_dt[, sample_id := factor(sample_id, levels = rev(unique(dt$sample_id)))]
long_dt[, Length_kb := Length_bp / 1000]
long_dt[, lbl_kb := ifelse(Pct >= 6, sprintf("%.1f kb", Length_kb), "")]
long_dt[, lbl_pct := ifelse(Pct >= 6, sprintf("%.1f%%", Pct), "")]

use_facets <- length(unique(dt$Comparison_Group[dt$Comparison_Group != "Unassigned"])) >= 2L
dyn_height <- max(plot_height, nrow(dt) * 0.45 + 1.8)

# ------------------------------------------------------------------
# 1. Quadripartite structure bar plot (bp / kb)
# ------------------------------------------------------------------
p_struct <- ggplot(long_dt, aes(x = sample_id, y = Length_kb, fill = Region)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.68, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = lbl_kb),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 3.0, color = "white", fontface = "bold"
  ) +
  coord_flip() +
  scale_fill_manual(values = ir_cols, drop = TRUE) +
  labs(title = "", x = "Sample", y = "Plastome Region Length (kb)", fill = "Region") +
  theme_bw(base_size = 11) +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "top")

if (use_facets) {
  p_struct <- p_struct + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
}
save_custom_plot(p_struct, "plastome_ir_structure", plot_format, plot_width, dyn_height, plot_dpi)

# ------------------------------------------------------------------
# 2. Proportional quadripartite composition (%)
# ------------------------------------------------------------------
p_prop <- ggplot(long_dt, aes(x = sample_id, y = Pct, fill = Region)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.68, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = lbl_pct),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 3.0, color = "white", fontface = "bold"
  ) +
  coord_flip() +
  scale_fill_manual(values = ir_cols, drop = TRUE) +
  labs(title = "", x = "Sample", y = "Plastome Composition (%)", fill = "Region") +
  theme_bw(base_size = 11) +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "top")

if (use_facets) {
  p_prop <- p_prop + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
}
save_custom_plot(p_prop, "plastome_ir_proportions", plot_format, plot_width, dyn_height, plot_dpi)

# ------------------------------------------------------------------
# 3. Comparative JLB / JSB / JSA / JLA junction schematic (IRscope-style)
# ------------------------------------------------------------------
if (nrow(ir_ok) > 0L) {
  n_sp <- nrow(ir_ok)
  ir_ok[, y_idx := rev(seq_len(n_sp))]

  # Track schematic coordinates:
  # LSC: 0.0 -> 2.0 | JLB = 2.0 | IRb: 2.0 -> 4.0 | JSB = 4.0
  # SSC: 4.0 -> 6.0 | JSA = 6.0 | IRa: 6.0 -> 8.0 | JLA = 8.0 | LSC: 8.0 -> 10.0
  bar_half <- 0.16
  seg_list <- list()
  lbl_list <- list()
  reg_txt_list <- list()

  format_j_label <- function(spanning, gene, l_bp, r_bp, l_gene, l_dist, r_gene, r_dist) {
    if (!is.na(spanning) && toupper(as.character(spanning)) == "TRUE") {
      return(list(
        is_span = TRUE,
        center  = sprintf("%s\n(%s | %s bp)", gene, l_bp, r_bp),
        left    = "",
        right   = ""
      ))
    }
    l_str <- if (!is.na(l_gene) && nzchar(l_gene)) sprintf("%s (%s bp)", l_gene, l_dist) else ""
    r_str <- if (!is.na(r_gene) && nzchar(r_gene)) sprintf("%s (%s bp)", r_gene, r_dist) else ""
    list(is_span = FALSE, center = "", left = l_str, right = r_str)
  }

  for (i in seq_len(n_sp)) {
    r <- ir_ok[i]
    y <- r$y_idx

    seg_list[[i]] <- data.table(
      sample_id = r$sample_id,
      Region    = c("LSC", "IRb", "SSC", "IRa", "LSC"),
      xmin      = c(0.0, 2.0, 4.0, 6.0, 8.0),
      xmax      = c(2.0, 4.0, 6.0, 8.0, 10.0),
      ymin      = y - bar_half,
      ymax      = y + bar_half
    )

    reg_txt_list[[i]] <- data.table(
      x     = c(1.0, 3.0, 5.0, 7.0, 9.0),
      y     = y,
      label = c(
        sprintf("LSC\n%s bp", format(round(r$lsc_bp), big.mark = ",")),
        sprintf("IRb\n%s bp", format(round(r$irb_bp), big.mark = ",")),
        sprintf("SSC\n%s bp", format(round(r$ssc_bp), big.mark = ",")),
        sprintf("IRa\n%s bp", format(round(r$ira_bp), big.mark = ",")),
        "LSC"
      )
    )

    j_specs <- list(
      list(x = 2.0, pref = "jlb"),
      list(x = 4.0, pref = "jsb"),
      list(x = 6.0, pref = "jsa"),
      list(x = 8.0, pref = "jla")
    )

    for (js in j_specs) {
      p <- js$pref
      info <- format_j_label(
        r[[paste0(p, "_spanning")]],
        r[[paste0(p, "_gene")]],
        r[[paste0(p, "_left_bp")]],
        r[[paste0(p, "_right_bp")]],
        r[[paste0(p, "_left_gene")]],
        r[[paste0(p, "_left_dist")]],
        r[[paste0(p, "_right_gene")]],
        r[[paste0(p, "_right_dist")]]
      )
      if (info$is_span) {
        lbl_list[[length(lbl_list) + 1L]] <- data.table(
          x = js$x, y = y + bar_half + 0.10, label = info$center,
          hjust = 0.5, vjust = 0.0, is_span = TRUE
        )
      } else {
        if (nzchar(info$left)) {
          lbl_list[[length(lbl_list) + 1L]] <- data.table(
            x = js$x - 0.08, y = y + bar_half + 0.10, label = info$left,
            hjust = 1.0, vjust = 0.0, is_span = FALSE
          )
        }
        if (nzchar(info$right)) {
          lbl_list[[length(lbl_list) + 1L]] <- data.table(
            x = js$x + 0.08, y = y - bar_half - 0.10, label = info$right,
            hjust = 0.0, vjust = 1.0, is_span = FALSE
          )
        }
      }
    }
  }

  seg_dt     <- rbindlist(seg_list)
  reg_txt_dt <- rbindlist(reg_txt_list)
  lbl_dt     <- if (length(lbl_list) > 0L) rbindlist(lbl_list) else data.table()

  seg_dt[, Region := factor(Region, levels = c("LSC", "IRb", "SSC", "IRa"))]

  j_headers <- data.table(
    x     = c(2.0, 4.0, 6.0, 8.0),
    y     = n_sp + 0.72,
    label = c("JLB\n(LSC/IRb)", "JSB\n(IRb/SSC)", "JSA\n(SSC/IRa)", "JLA\n(IRa/LSC)")
  )

  p_junc <- ggplot() +
    geom_vline(xintercept = c(2.0, 4.0, 6.0, 8.0), linetype = "dashed", color = "grey45", linewidth = 0.5) +
    geom_rect(
      data = seg_dt,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Region),
      color = "white", linewidth = 0.35
    ) +
    geom_text(
      data = reg_txt_dt,
      aes(x = x, y = y, label = label),
      color = "white", size = 2.6, fontface = "bold", lineheight = 0.9
    ) +
    geom_text(
      data = j_headers,
      aes(x = x, y = y, label = label),
      size = 3.3, fontface = "bold", color = "#222222", lineheight = 0.95
    ) +
    scale_fill_manual(values = ir_cols, drop = TRUE) +
    scale_y_continuous(
      breaks = ir_ok$y_idx,
      labels = ir_ok$sample_id,
      limits = c(0.35, n_sp + 0.98)
    ) +
    scale_x_continuous(limits = c(0, 10), expand = c(0.01, 0.01)) +
    labs(title = "", x = NULL, y = NULL, fill = "Region") +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x     = element_blank(),
      axis.ticks.x    = element_blank(),
      axis.text.y     = element_text(face = "italic", size = 10, color = "#111111"),
      panel.grid      = element_blank(),
      legend.position = "bottom"
    )

  if (nrow(lbl_dt) > 0L) {
    span_dt  <- lbl_dt[is_span == TRUE]
    flank_dt <- lbl_dt[is_span == FALSE]

    if (nrow(span_dt) > 0L) {
      p_junc <- p_junc + geom_text(
        data = span_dt,
        aes(x = x, y = y, label = label, vjust = vjust),
        hjust = 0.5, size = 2.6, fontface = "bold.italic", color = "#B22222", lineheight = 0.9
      )
    }
    if (nrow(flank_dt) > 0L) {
      p_junc <- p_junc + geom_text(
        data = flank_dt,
        aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
        size = 2.4, fontface = "italic", color = "#222222"
      )
    }
  }

  junc_width  <- max(plot_width, 13)
  junc_height <- max(plot_height, n_sp * 1.25 + 1.8)
  save_custom_plot(p_junc, "plastome_ir_junctions", plot_format, junc_width, junc_height, plot_dpi)
}

cat(sprintf("[IR_SUMMARY] Summarized %d plastomes (%d with IR detected).\n", nrow(dt), nrow(ir_ok)))
