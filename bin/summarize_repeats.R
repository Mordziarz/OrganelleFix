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

csv_files <- sort(list.files(pattern = "_repeats_results\\.csv$"))
suffix_re <- paste0("_", organelle, "_repeats_results\\.csv$")

dt_list <- list()
sample_counts <- list()

for (f in csv_files) {
  s_name <- sub(suffix_re, "", basename(f))
  if (s_name == basename(f)) s_name <- sub("_repeats_results\\.csv$", "", basename(f))

  grp <- if (s_name %in% names(group_map)) unname(group_map[s_name]) else "Unassigned"
  dt_temp <- tryCatch(fread(f, sep = ",", showProgress = FALSE), error = function(e) data.table())

  sample_counts[[s_name]] <- data.table(
    Species = s_name,
    Organelle = organelle,
    Comparison_Group = grp,
    Total_Repeats = nrow(dt_temp)
  )

  if (nrow(dt_temp) > 0L) {
    dt_temp[, `:=`(
      Species          = s_name,
      Organelle        = organelle,
      Comparison_Group = grp,
      Size_Class       = fifelse(as.numeric(Length) >= 1000, "Large (>=1 kb)", "Dispersed (<1 kb)")
    )]
    dt_list[[f]] <- dt_temp
  }
}

full_repeats_table <- if (length(dt_list) > 0L) {
  rbindlist(dt_list, fill = TRUE)
} else {
  data.table(
    Sequence = character(), Type = character(), Orientation = character(),
    Start1 = numeric(), End1 = numeric(), Start2 = numeric(), End2 = numeric(),
    Length = numeric(), Identity = numeric(), Context1 = character(), Context2 = character(),
    Species = character(), Organelle = character(), Comparison_Group = character(),
    Size_Class = character()
  )
}

per_sample_dt <- if (length(sample_counts) > 0L) rbindlist(sample_counts) else data.table(
  Species = character(), Organelle = character(), Comparison_Group = character(), Total_Repeats = integer()
)

fwrite(full_repeats_table, paste0(organelle, "_repeats_summary.csv"), sep = ",")
fwrite(per_sample_dt,      paste0(organelle, "_repeats_counts_per_sample.tsv"), sep = "\t")

valid_groups <- unique(per_sample_dt$Comparison_Group[per_sample_dt$Comparison_Group != "Unassigned"])
if (length(valid_groups) >= 2L && nrow(per_sample_dt) >= 4L) {
  stat_dt <- per_sample_dt[Comparison_Group %in% valid_groups]
  grp_summary <- stat_dt[, .(
    n_samples      = .N,
    mean_repeats   = round(mean(Total_Repeats), 2),
    sd_repeats     = round(sd(Total_Repeats), 2),
    median_repeats = median(as.numeric(Total_Repeats))
  ), by = Comparison_Group]

  test_res <- tryCatch({
    if (length(valid_groups) == 2L) {
      wt <- wilcox.test(Total_Repeats ~ Comparison_Group, data = stat_dt, exact = FALSE)
      list(method = "Wilcoxon rank-sum", statistic = unname(wt$statistic), p_value = wt$p.value)
    } else {
      kt <- kruskal.test(Total_Repeats ~ Comparison_Group, data = stat_dt)
      list(method = "Kruskal-Wallis", statistic = unname(kt$statistic), p_value = kt$p.value)
    }
  }, error = function(e) list(method = "NA", statistic = NA_real_, p_value = NA_real_))

  grp_summary[, `:=`(
    test_method    = test_res$method,
    test_statistic = round(as.numeric(test_res$statistic), 4),
    p_value        = signif(as.numeric(test_res$p_value), 4)
  )]
  fwrite(grp_summary, paste0(organelle, "_repeats_group_stats.tsv"), sep = "\t")
}

default_repeat_colors <- c(
  "Forward"     = "#E41A1C",
  "Reverse"     = "#377EB8",
  "Complement"  = "#4DAF4A",
  "Palindromic" = "#984EA3"
)
repeat_colors <- load_module_colors(plot_colors, "repeats", default_repeat_colors)
type_levels   <- names(default_repeat_colors)

use_facets <- length(valid_groups) >= 2L

if (nrow(full_repeats_table) > 0L) {
  all_sp <- sort(unique(per_sample_dt$Species))

  bar_dt <- full_repeats_table[, .(Count = .N), by = .(Species, Comparison_Group, Type)]
  zero_sp <- per_sample_dt[Total_Repeats == 0L, .(Species, Comparison_Group, Type = type_levels[1L], Count = 0L)]
  bar_dt <- rbindlist(list(bar_dt, zero_sp), use.names = TRUE, fill = TRUE)
  bar_dt[, Type := factor(Type, levels = type_levels)]
  bar_dt[, Species := factor(Species, levels = rev(all_sp))]

  full_repeats_table[, Type := factor(Type, levels = type_levels)]
  full_repeats_table[, Species := factor(Species, levels = rev(all_sp))]
  full_repeats_table[, Length := as.numeric(Length)]

  p1 <- ggplot(bar_dt, aes(x = Species, y = Count, fill = Type)) +
    geom_col(position = "stack") +
    coord_flip() +
    scale_fill_manual(values = repeat_colors, drop = FALSE) +
    labs(title = "", x = "Sample", y = "Count", fill = "Repeat Type") +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "right")

  use_log <- max(full_repeats_table$Length, na.rm = TRUE) >= 1000
  p2 <- ggplot(full_repeats_table, aes(x = Species, y = Length, color = Type)) +
    geom_jitter(width = 0.2, size = 2.2, alpha = 0.8) +
    coord_flip() +
    scale_color_manual("Repeat Type", values = repeat_colors, drop = FALSE) +
    labs(
      title = "",
      x = "Sample",
      y = if (use_log) "Length (bp, log10 scale)" else "Length (bp)"
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "right")

  if (use_log) {
    p2 <- p2 + scale_y_log10()
  }

  if (use_facets) {
    p1 <- p1 + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
    p2 <- p2 + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
  }

  save_custom_plot(p1, paste0(organelle, "_repeats_counts"),  plot_format, plot_width, plot_height, plot_dpi)
  save_custom_plot(p2, paste0(organelle, "_repeats_lengths"), plot_format, plot_width, plot_height, plot_dpi)
} else {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No dispersed repeats detected") +
    theme_void()
  save_custom_plot(p_empty, paste0(organelle, "_repeats_counts"),  plot_format, plot_width, plot_height, plot_dpi)
  save_custom_plot(p_empty, paste0(organelle, "_repeats_lengths"), plot_format, plot_width, plot_height, plot_dpi)
}

cat(sprintf("[REPEATS_SUMMARY] %s: %d total repeat pairs across %d samples.\n",
            organelle, nrow(full_repeats_table), nrow(per_sample_dt)))
