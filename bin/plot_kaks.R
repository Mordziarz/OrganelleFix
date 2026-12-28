#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggridges)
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

input_file    <- parse_arg("--input", "kaks_summary.csv")
organelle     <- parse_arg("--organelle", "organelle")
target_org    <- tolower(trimws(organelle))
samples_table <- parse_arg("--samples-table", "")
min_ks        <- as.numeric(parse_arg("--min-ks", "0.005"))
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))
if (is.na(min_ks) || min_ks <= 0) min_ks <- 1e-5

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

df_raw <- fread(input_file, sep = ",", fill = TRUE, data.table = FALSE)
sample_cols <- setdiff(names(df_raw), c("gene", "parameter", "Functional_Category"))

default_sel_colors <- c(
  "Purifying (Ka/Ks < 0.5)"                = "#1874CD",
  "Relaxed purifying (0.5 <= Ka/Ks < 1.0)" = "#FFC125",
  "Neutral (Ka/Ks = 1.0)"                  = "#999999",
  "Positive (Ka/Ks > 1.0)"                 = "#EE2C2C"
)
selection_colors <- load_module_colors(plot_colors, "kaks", default_sel_colors)
sel_levels <- names(default_sel_colors)

cat_colors <- load_gene_category_colors(plot_colors)

df_wide_stats <- if (nrow(df_raw) > 0L && length(sample_cols) > 0L) {
  df_raw %>%
    select(gene, parameter, Functional_Category, all_of(sample_cols)) %>%
    pivot_longer(cols = all_of(sample_cols), names_to = "sample", values_to = "val") %>%
    mutate(val = suppressWarnings(as.numeric(val))) %>%
    pivot_wider(names_from = parameter, values_from = val)
} else {
  data.frame(gene = character(), Functional_Category = character(), sample = character(),
             Ka = numeric(), Ks = numeric(), stringsAsFactors = FALSE)
}

n_low_ks <- 0L
if (all(c("Ka", "Ks") %in% names(df_wide_stats)) && nrow(df_wide_stats) > 0L) {
  df_pos_ks <- df_wide_stats %>% filter(!is.na(Ka) & !is.na(Ks) & Ks > 0)
  n_low_ks <- sum(df_pos_ks$Ks < min_ks, na.rm = TRUE)

  df_wide_stats <- df_pos_ks %>%
    filter(Ks >= min_ks) %>%
    mutate(
      Ka_Ks = Ka / Ks,
      Comparison_Group = ifelse(sample %in% names(group_map), unname(group_map[sample]), "Unassigned"),
      selection_type = case_when(
        Ka_Ks < 0.5 ~ sel_levels[1L],
        Ka_Ks >= 0.5 & Ka_Ks < 1.0 ~ sel_levels[2L],
        Ka_Ks == 1.0 ~ sel_levels[3L],
        Ka_Ks > 1.0 ~ sel_levels[4L]
      ),
      selection_type = factor(selection_type, levels = sel_levels)
    ) %>%
    filter(is.finite(Ka_Ks))
} else {
  df_wide_stats <- data.frame(
    gene = character(), Functional_Category = character(), sample = character(),
    Ka = numeric(), Ks = numeric(), Ka_Ks = numeric(),
    Comparison_Group = character(), selection_type = factor(character(), levels = sel_levels),
    stringsAsFactors = FALSE
  )
}

fwrite(df_wide_stats, paste0(organelle, "_kaks_long.tsv"), sep = "\t", na = "NA")

if (nrow(df_wide_stats) == 0L) {
  p_empty <- ggplot() +
    annotate("text", x = 0, y = 0, label = sprintf("No valid Ka/Ks values (Ks >= %g) available", min_ks)) +
    theme_void()
  for (nm in c("scatter", "ridges", "density", "selection")) {
    save_custom_plot(p_empty, paste0(organelle, "_kaks_", nm), plot_format, plot_width, plot_height, plot_dpi)
  }
  cat(sprintf("[KAKS_PLOT] No valid Ka/Ks data (Ks >= %g) for %s; saved placeholder plots.\n", min_ks, organelle))
  quit(save = "no", status = 0)
}

present_cats <- unique(df_wide_stats$Functional_Category)
missing_cats <- setdiff(present_cats, names(cat_colors))
if (length(missing_cats) > 0L) {
  cat_colors[missing_cats] <- "#8C564B"
}
cat_levels <- intersect(names(cat_colors), present_cats)
df_wide_stats$Functional_Category <- factor(df_wide_stats$Functional_Category, levels = cat_levels)

max_kaks <- max(df_wide_stats$Ka_Ks, na.rm = TRUE)
if (!is.finite(max_kaks) || max_kaks <= 0) max_kaks <- 1.0

pA <- ggplot(df_wide_stats, aes(x = Ks, y = Ka, color = Functional_Category, size = Ka_Ks)) +
  geom_point(alpha = 0.72) +
  geom_abline(slope = 1, linetype = "dashed", color = "black", linewidth = 0.8) +
  scale_color_manual(values = cat_colors, drop = TRUE) +
  scale_size_continuous(range = c(1.2, 5), name = "Ka/Ks ratio") +
  theme_bw(base_size = 11) +
  labs(title = "", x = "Ks", y = "Ka", color = "Functional Category") +
  theme(legend.position = "right")
save_custom_plot(pA, paste0(organelle, "_kaks_scatter"), plot_format, plot_width, plot_height, plot_dpi)

cat_stats <- df_wide_stats %>%
  group_by(Functional_Category) %>%
  summarise(n = n(), sd_v = sd(Ka_Ks, na.rm = TRUE), .groups = "drop") %>%
  filter(n >= 2L & !is.na(sd_v) & sd_v > 0)

df_dense <- df_wide_stats %>% filter(Functional_Category %in% cat_stats$Functional_Category)

pB <- if (nrow(df_dense) >= 2L) {
  ggplot(df_dense, aes(x = Ka_Ks, y = Functional_Category, fill = Functional_Category)) +
    geom_density_ridges(alpha = 0.75, scale = 0.9, rel_min_height = 0.01) +
    scale_fill_manual(values = cat_colors, drop = TRUE) +
    coord_cartesian(xlim = c(0, max_kaks * 1.05)) +
    theme_bw(base_size = 11) +
    labs(title = "", x = "Ka/Ks ratio", y = "Functional Category") +
    theme(legend.position = "none")
} else {
  ggplot(df_wide_stats, aes(x = Ka_Ks, y = Functional_Category, color = Functional_Category)) +
    geom_jitter(height = 0.15, size = 2.5, alpha = 0.8) +
    scale_color_manual(values = cat_colors, drop = TRUE) +
    theme_bw(base_size = 11) +
    labs(title = "", x = "Ka/Ks ratio", y = "Functional Category") +
    theme(legend.position = "none")
}
save_custom_plot(pB, paste0(organelle, "_kaks_ridges"), plot_format, plot_width, plot_height, plot_dpi)

pC <- if (nrow(df_dense) >= 2L) {
  ggplot(df_dense, aes(x = Ka_Ks, color = Functional_Category, fill = Functional_Category)) +
    geom_density(alpha = 0.2, linewidth = 0.9) +
    geom_vline(xintercept = c(0.5, 1.0), linetype = "dotted", color = "red", linewidth = 0.8) +
    scale_color_manual(values = cat_colors, drop = TRUE) +
    scale_fill_manual(values = cat_colors, drop = TRUE) +
    coord_cartesian(xlim = c(0, max_kaks * 1.05)) +
    theme_bw(base_size = 11) +
    labs(title = "", x = "Ka/Ks ratio", y = "Density", color = "Functional Category", fill = "Functional Category") +
    theme(legend.position = "right")
} else {
  ggplot(df_wide_stats, aes(x = Ka_Ks)) +
    geom_histogram(bins = 20, fill = "steelblue", alpha = 0.7) +
    geom_vline(xintercept = c(0.5, 1.0), linetype = "dotted", color = "red", linewidth = 0.8) +
    theme_bw(base_size = 11) +
    labs(title = "", x = "Ka/Ks ratio", y = "Count")
}
save_custom_plot(pC, paste0(organelle, "_kaks_density"), plot_format, plot_width, plot_height, plot_dpi)

df_bar <- df_wide_stats %>%
  drop_na(selection_type) %>%
  count(selection_type, name = "Count", .drop = FALSE) %>%
  mutate(
    prop  = if (sum(Count) > 0) Count / sum(Count) * 100 else 0,
    Label = paste0("n = ", Count, "\n(", round(prop, 1), "%)")
  )

max_bar <- max(df_bar$Count, na.rm = TRUE)
if (!is.finite(max_bar) || max_bar <= 0) max_bar <- 1

pD <- ggplot(df_bar, aes(x = selection_type, y = Count, fill = selection_type)) +
  geom_col(color = NA, width = 0.6) +
  geom_text(aes(label = Label), hjust = -0.15, size = 3.5, fontface = "bold") +
  scale_fill_manual(values = selection_colors, drop = FALSE) +
  theme_bw(base_size = 11) +
  labs(title = "", x = "Selection Category", y = "Number of Gene Comparisons") +
  theme(
    legend.position = "none",
    axis.text.y = element_text(face = "bold"),
    plot.margin = margin(0.8, 1.2, 0.8, 0.8, "cm")
  ) +
  scale_y_continuous(limits = c(0, max_bar * 1.25), expand = c(0, 0)) +
  coord_flip()
save_custom_plot(pD, paste0(organelle, "_kaks_selection"), plot_format, plot_width, plot_height, plot_dpi)

# Group-level statistics aggregated per sample first (avoids gene x sample pseudoreplication)
valid_groups <- unique(df_wide_stats$Comparison_Group[df_wide_stats$Comparison_Group != "Unassigned"])
if (length(valid_groups) >= 2L) {
  stat_df <- df_wide_stats %>% filter(Comparison_Group %in% valid_groups)
  per_sample_kaks <- stat_df %>%
    group_by(sample, Comparison_Group) %>%
    summarise(
      n_genes     = n(),
      median_kaks = median(Ka_Ks, na.rm = TRUE),
      mean_kaks   = mean(Ka_Ks, na.rm = TRUE),
      .groups = "drop"
    )

  grp_summary <- per_sample_kaks %>%
    group_by(Comparison_Group) %>%
    summarise(
      n_samples          = n(),
      n_gene_comparisons = sum(n_genes),
      mean_kaks          = round(mean(median_kaks, na.rm = TRUE), 4),
      sd_kaks            = round(sd(median_kaks, na.rm = TRUE), 4),
      median_kaks        = round(median(median_kaks, na.rm = TRUE), 4),
      .groups = "drop"
    )

  test_res <- if (nrow(per_sample_kaks) >= 4L) {
    tryCatch({
      if (length(valid_groups) == 2L) {
        wt <- wilcox.test(median_kaks ~ Comparison_Group, data = per_sample_kaks, exact = FALSE)
        list(method = "Wilcoxon rank-sum (per-sample medians)", statistic = unname(wt$statistic), p_value = wt$p.value)
      } else {
        kt <- kruskal.test(median_kaks ~ Comparison_Group, data = per_sample_kaks)
        list(method = "Kruskal-Wallis (per-sample medians)", statistic = unname(kt$statistic), p_value = kt$p.value)
      }
    }, error = function(e) list(method = "NA", statistic = NA_real_, p_value = NA_real_))
  } else {
    list(method = "Insufficient samples (n < 4)", statistic = NA_real_, p_value = NA_real_)
  }

  grp_summary$test_method    <- test_res$method
  grp_summary$test_statistic <- round(as.numeric(test_res$statistic), 4)
  grp_summary$p_value        <- signif(as.numeric(test_res$p_value), 4)
  fwrite(grp_summary, paste0(organelle, "_kaks_group_stats.tsv"), sep = "\t", na = "NA")

  pE <- ggplot(stat_df, aes(x = Comparison_Group, y = Ka_Ks, fill = Comparison_Group)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.5, size = 1.8) +
    geom_hline(yintercept = 1.0, linetype = "dashed", color = "firebrick2") +
    theme_bw(base_size = 11) +
    labs(title = "", x = "Comparison Group", y = "Ka/Ks ratio") +
    theme(legend.position = "none")
  save_custom_plot(pE, paste0(organelle, "_kaks_by_group"), plot_format, plot_width, plot_height, plot_dpi)
}

cat(sprintf("[KAKS_PLOT] Generated Ka/Ks plots and tidy table for %s (%d comparisons; %d excluded with Ks < %g).\n",
            organelle, nrow(df_wide_stats), n_low_ks, min_ks))
