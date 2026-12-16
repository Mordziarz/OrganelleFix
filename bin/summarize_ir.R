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

samples_table   <- parse_arg("--samples-table", "")
junction_window <- as.numeric(parse_arg("--junction-window", "3000"))
plot_colors     <- parse_arg("--plot-colors", "")
plot_format     <- parse_arg("--plot-format", "pdf")
plot_width      <- as.numeric(parse_arg("--plot-width", "10"))
plot_height     <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi        <- as.numeric(parse_arg("--plot-dpi", "300"))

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
ir_cols    <- load_module_colors(plot_colors, "ir", default_ir_colors)
reg_levels <- c("LSC", "IRb", "SSC", "IRa", "No_IR")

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
# 1. Quadripartite structure bar plot (kb)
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
# 3. True-scale JLB / JSB / JSA / JLA junction plot (real bp scale)
# ------------------------------------------------------------------
jgene_files <- sort(list.files(pattern = "_ir_junction_genes\\.tsv$"))
jg_list <- lapply(jgene_files, function(f) {
  tryCatch(fread(f, sep = "\t", na.strings = c("NA", ""), data.table = TRUE), error = function(e) NULL)
})
jg_list <- Filter(function(x) !is.null(x) && nrow(x) > 0L, jg_list)

if (nrow(ir_ok) > 0L) {
  n_sp <- nrow(ir_ok)
  ir_ok[, y_idx := rev(seq_len(n_sp))]
  ir_ok[, y_label := sprintf("%s\n(LSC %.1f | IR %.1f | SSC %.1f kb)",
                             sample_id, lsc_bp / 1000, (irb_bp + ira_bp) / 2000, ssc_bp / 1000)]

  j_meta <- data.table(
    junction       = c("JLB", "JSB", "JSA", "JLA"),
    left_region    = c("LSC", "IRb", "SSC", "IRa"),
    right_region   = c("IRb", "SSC", "IRa", "LSC"),
    junction_title = c("JLB (LSC | IRb)", "JSB (IRb | SSC)", "JSA (SSC | IRa)", "JLA (IRa | LSC)")
  )
  j_levels <- j_meta$junction_title

  W <- if (is.finite(junction_window) && junction_window > 0) junction_window else 3000
  bar_h <- 0.065

  # Backbone colored region segments (-W..0 = left region, 0..+W = right region)
  bg_rows <- list()
  for (i in seq_len(n_sp)) {
    y <- ir_ok$y_idx[i]
    for (j in seq_len(nrow(j_meta))) {
      jm <- j_meta[j]
      bg_rows[[length(bg_rows) + 1L]] <- data.table(
        junction_title = jm$junction_title,
        Region         = jm$left_region,
        xmin = -W, xmax = 0, ymin = y - bar_h, ymax = y + bar_h
      )
      bg_rows[[length(bg_rows) + 1L]] <- data.table(
        junction_title = jm$junction_title,
        Region         = jm$right_region,
        xmin = 0, xmax = W, ymin = y - bar_h, ymax = y + bar_h
      )
    }
  }
  bg_dt <- rbindlist(bg_rows)
  bg_dt[, junction_title := factor(junction_title, levels = j_levels)]
  bg_dt[, Region := factor(Region, levels = c("LSC", "IRb", "SSC", "IRa"))]

  # Merge junction gene coordinates
  jg_dt <- if (length(jg_list) > 0L) rbindlist(jg_list, fill = TRUE) else data.table()
  if (nrow(jg_dt) > 0L) {
    jg_dt[, sample_id := trimws(as.character(sample_id))]
    jg_dt <- merge(jg_dt, ir_ok[, .(sample_id, y_idx)], by = "sample_id", all = FALSE)
    jg_dt <- merge(jg_dt, j_meta[, .(junction, junction_title)], by = "junction", all.x = TRUE)
    jg_dt[, junction_title := factor(junction_title, levels = j_levels)]
    jg_dt[, `:=`(
      rel_start        = as.numeric(rel_start),
      rel_end          = as.numeric(rel_end),
      dist_to_junction = as.numeric(dist_to_junction),
      left_bp          = suppressWarnings(as.numeric(left_bp)),
      right_bp         = suppressWarnings(as.numeric(right_bp)),
      is_span          = toupper(as.character(spanning)) == "TRUE",
      in_win           = toupper(as.character(in_window)) == "TRUE"
    )]

    in_dt  <- jg_dt[in_win == TRUE]
    out_dt <- jg_dt[in_win == FALSE]

    # Classify gene tracks: + strand above backbone, - strand below backbone
    if (nrow(in_dt) > 0L) {
      in_dt[, `:=`(
        plot_xmin  = pmax(rel_start, -W),
        plot_xmax  = pmin(rel_end, W),
        gene_class = ifelse(is_span, "Spanning boundary",
                            ifelse(strand == "-", "Gene (- strand)", "Gene (+ strand)")),
        ymin       = ifelse(strand == "-", y_idx - 0.25, y_idx + 0.08),
        ymax       = ifelse(strand == "-", y_idx - 0.08, y_idx + 0.25),
        lbl_y      = ifelse(strand == "-", y_idx - 0.28, y_idx + 0.28),
        lbl_vjust  = ifelse(strand == "-", 1.0, 0.0)
      )]
      in_dt[, plot_xmid := (plot_xmin + plot_xmax) / 2]

      # Mark closest flanking gene on each side so we show distance in bp
      in_dt[, is_closest := FALSE]
      for (sp in unique(in_dt$sample_id)) {
        for (jn in unique(in_dt$junction)) {
          for (sd in c("left", "right")) {
            idx <- which(in_dt$sample_id == sp & in_dt$junction == jn & in_dt$side == sd)
            if (length(idx) > 0L) {
              best_i <- idx[which.min(in_dt$dist_to_junction[idx])]
              in_dt$is_closest[best_i] <- TRUE
            }
          }
        }
      }

      in_dt[, gene_label := ifelse(
        is_span,
        sprintf("%s (%d | %d bp)", gene, round(left_bp), round(right_bp)),
        ifelse(is_closest, sprintf("%s (%d bp)", gene, round(dist_to_junction)), gene)
      )]
    }

    if (nrow(out_dt) > 0L) {
      out_dt[, `:=`(
        edge_x     = ifelse(side == "left", -W * 0.96, W * 0.96),
        edge_hjust = ifelse(side == "left", 0.0, 1.0),
        edge_y     = y_idx + 0.14,
        edge_lbl   = ifelse(
          side == "left",
          sprintf("<- %s (%s bp)", gene, format(round(dist_to_junction), big.mark = ",")),
          sprintf("%s (%s bp) ->", gene, format(round(dist_to_junction), big.mark = ","))
        )
      )]
    }
  } else {
    in_dt  <- data.table()
    out_dt <- data.table()
  }

  fill_palette <- c(
    "LSC"               = unname(ir_cols["LSC"]),
    "IRb"               = unname(ir_cols["IRb"]),
    "SSC"               = unname(ir_cols["SSC"]),
    "IRa"               = unname(ir_cols["IRa"]),
    "Gene (+ strand)"   = "#2B5C8F",
    "Gene (- strand)"   = "#2E8B57",
    "Spanning boundary" = "#C0392B"
  )

  x_breaks <- c(-W, -W / 2, 0, W / 2, W)
  x_labels <- ifelse(
    x_breaks == 0, "0",
    sprintf("%+.1f kb", x_breaks / 1000)
  )

  p_junc <- ggplot() +
    geom_rect(
      data = bg_dt,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Region),
      alpha = 0.72, color = NA
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#222222", linewidth = 0.55) +
    facet_wrap(~ junction_title, nrow = 1) +
    scale_fill_manual(
      values = fill_palette,
      breaks = names(fill_palette),
      drop   = TRUE
    ) +
    scale_x_continuous(
      limits = c(-W, W),
      breaks = x_breaks,
      labels = x_labels,
      expand = c(0.02, 0.02)
    ) +
    scale_y_continuous(
      breaks = ir_ok$y_idx,
      labels = ir_ok$y_label,
      limits = c(0.42, n_sp + 0.58)
    ) +
    labs(
      title = "",
      x     = "Distance from IR junction (real bp scale; 0 = boundary)",
      y     = NULL,
      fill  = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      strip.text       = element_text(face = "bold", size = 10),
      strip.background = element_rect(fill = "#F0F2F5", color = "grey70"),
      axis.text.y      = element_text(face = "italic", size = 8.5, color = "#111111"),
      axis.text.x      = element_text(size = 8),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = "bottom"
    ) +
    guides(fill = guide_legend(nrow = 1))

  if (nrow(in_dt) > 0L) {
    non_span <- in_dt[is_span == FALSE]
    span_sub <- in_dt[is_span == TRUE]

    if (nrow(non_span) > 0L) {
      p_junc <- p_junc +
        geom_rect(
          data = non_span,
          aes(xmin = plot_xmin, xmax = plot_xmax, ymin = ymin, ymax = ymax, fill = gene_class),
          color = "white", linewidth = 0.25
        ) +
        geom_text(
          data = non_span,
          aes(x = plot_xmid, y = lbl_y, label = gene_label, vjust = lbl_vjust),
          size = 2.4, fontface = "italic", color = "#222222", check_overlap = TRUE
        )
    }

    if (nrow(span_sub) > 0L) {
      p_junc <- p_junc +
        geom_rect(
          data = span_sub,
          aes(xmin = plot_xmin, xmax = plot_xmax, ymin = ymin, ymax = ymax, fill = gene_class),
          color = "#6E0000", linewidth = 0.5
        ) +
        geom_text(
          data = span_sub,
          aes(x = plot_xmid, y = lbl_y, label = gene_label, vjust = lbl_vjust),
          size = 2.5, fontface = "bold.italic", color = "#B22222", check_overlap = TRUE
        )
    }
  }

  if (nrow(out_dt) > 0L) {
    p_junc <- p_junc + geom_text(
      data = out_dt,
      aes(x = edge_x, y = edge_y, label = edge_lbl, hjust = edge_hjust),
      size = 2.2, fontface = "italic", color = "grey40", check_overlap = TRUE
    )
  }

  junc_width  <- max(plot_width, 15)
  junc_height <- max(plot_height, n_sp * 1.25 + 1.8)
  save_custom_plot(p_junc, "plastome_ir_junctions", plot_format, junc_width, junc_height, plot_dpi)
}

cat(sprintf("[IR_SUMMARY] Summarized %d plastomes (%d with IR detected).\n", nrow(dt), nrow(ir_ok)))
