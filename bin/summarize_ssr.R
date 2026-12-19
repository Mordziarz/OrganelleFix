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

organelle     <- parse_arg("--organelle", "organelle")
target_org    <- tolower(trimws(organelle))
samples_table <- parse_arg("--samples-table", "")
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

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

csv_files <- sort(list.files(pattern = "_ssr_results\\.csv$"))
suffix_re <- paste0("_", organelle, "_ssr_results\\.csv$")

dt_list <- list()
sample_counts <- list()

for (f in csv_files) {
  s_name <- sub(suffix_re, "", basename(f))
  if (s_name == basename(f)) s_name <- sub("_ssr_results\\.csv$", "", basename(f))

  grp <- if (s_name %in% names(group_map)) unname(group_map[s_name]) else "Unassigned"
  dt_temp <- tryCatch(fread(f, sep = ",", showProgress = FALSE), error = function(e) data.table())

  sample_counts[[s_name]] <- data.table(
    Species = s_name,
    Organelle = organelle,
    Comparison_Group = grp,
    Total_SSRs = nrow(dt_temp)
  )

  if (nrow(dt_temp) > 0L) {
    dt_temp[, `:=`(Species = s_name, Organelle = organelle, Comparison_Group = grp)]
    dt_list[[f]] <- dt_temp
  }
}

full_ssr_table <- if (length(dt_list) > 0L) {
  rbindlist(dt_list, fill = TRUE)
} else {
  data.table(
    ID = character(), Class = character(), Base = character(),
    Start = integer(), End = integer(), Len = integer(),
    Count = integer(), SSR = character(), Gene_Context = character(),
    Species = character(), Organelle = character(), Comparison_Group = character()
  )
}

per_sample_dt <- if (length(sample_counts) > 0L) rbindlist(sample_counts) else data.table(
  Species = character(), Organelle = character(), Comparison_Group = character(), Total_SSRs = integer()
)

fwrite(full_ssr_table, paste0(organelle, "_ssr_summary.csv"), sep = ",")
fwrite(per_sample_dt,  paste0(organelle, "_ssr_counts_per_sample.tsv"), sep = "\t")

valid_groups <- unique(per_sample_dt$Comparison_Group[per_sample_dt$Comparison_Group != "Unassigned"])
if (length(valid_groups) >= 2L && nrow(per_sample_dt) >= 4L) {
  stat_dt <- per_sample_dt[Comparison_Group %in% valid_groups]
  grp_summary <- stat_dt[, .(
    n_samples   = .N,
    mean_ssrs   = round(mean(Total_SSRs), 2),
    sd_ssrs     = round(sd(Total_SSRs), 2),
    median_ssrs = median(as.numeric(Total_SSRs))
  ), by = Comparison_Group]

  test_res <- tryCatch({
    if (length(valid_groups) == 2L) {
      wt <- wilcox.test(Total_SSRs ~ Comparison_Group, data = stat_dt, exact = FALSE)
      list(method = "Wilcoxon rank-sum", statistic = unname(wt$statistic), p_value = wt$p.value)
    } else {
      kt <- kruskal.test(Total_SSRs ~ Comparison_Group, data = stat_dt)
      list(method = "Kruskal-Wallis", statistic = unname(kt$statistic), p_value = kt$p.value)
    }
  }, error = function(e) list(method = "NA", statistic = NA_real_, p_value = NA_real_))

  grp_summary[, `:=`(
    test_method    = test_res$method,
    test_statistic = round(as.numeric(test_res$statistic), 4),
    p_value        = signif(as.numeric(test_res$p_value), 4)
  )]
  fwrite(grp_summary, paste0(organelle, "_ssr_group_stats.tsv"), sep = "\t")
}

default_ssr_colors <- c(
  "Mono"  = "#E41A1C",
  "Di"    = "#377EB8",
  "Tri"   = "#4DAF4A",
  "Tetra" = "#984EA3",
  "Penta" = "#FF7F00",
  "Hexa"  = "#E6AB02"
)
ssr_colors   <- load_module_colors(plot_colors, "ssr", default_ssr_colors)
class_levels <- names(default_ssr_colors)

use_facets <- length(valid_groups) >= 2L

if (nrow(full_ssr_table) > 0L) {
  all_sp <- sort(unique(per_sample_dt$Species))

  bar_dt <- full_ssr_table[, .(Count = .N), by = .(Species, Comparison_Group, Class)]
  zero_sp <- per_sample_dt[Total_SSRs == 0L, .(Species, Comparison_Group, Class = class_levels[1L], Count = 0L)]
  bar_dt <- rbindlist(list(bar_dt, zero_sp), use.names = TRUE, fill = TRUE)
  bar_dt[, Class := factor(Class, levels = class_levels)]
  bar_dt[, Species := factor(Species, levels = rev(all_sp))]

  full_ssr_table[, Class := factor(Class, levels = class_levels)]
  full_ssr_table[, Species := factor(Species, levels = rev(all_sp))]

  p1 <- ggplot(bar_dt, aes(x = Species, y = Count, fill = Class)) +
    geom_col(position = "stack") +
    coord_flip() +
    scale_fill_manual(values = ssr_colors, drop = FALSE) +
    labs(title = "", x = "Sample", y = "Count", fill = "SSR Class") +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "right")

  p2 <- ggplot(full_ssr_table, aes(x = Species, y = Len, color = Class)) +
    geom_jitter(width = 0.2, size = 2.2, alpha = 0.8) +
    coord_flip() +
    scale_color_manual("SSR Class", values = ssr_colors, drop = FALSE) +
    labs(title = "", x = "Sample", y = "SSR Length (bp)") +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "right")

  if (use_facets) {
    p1 <- p1 + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
    p2 <- p2 + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
  }

  save_custom_plot(p1, paste0(organelle, "_ssr_counts"),  plot_format, plot_width, plot_height, plot_dpi)
  save_custom_plot(p2, paste0(organelle, "_ssr_lengths"), plot_format, plot_width, plot_height, plot_dpi)
} else {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No SSRs detected") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_ssr_counts"),  plot_format, plot_width, plot_height, plot_dpi)
  save_custom_plot(p_empty, paste0(organelle, "_ssr_lengths"), plot_format, plot_width, plot_height, plot_dpi)
}

cat(sprintf("[SSR_SUMMARY] %s: %d total SSRs across %d samples.\n",
            organelle, nrow(full_ssr_table), nrow(per_sample_dt)))
