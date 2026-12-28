#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(data.table)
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

tree_file     <- parse_arg("--tree")
organelle     <- parse_arg("--organelle", "organelle")
target_org    <- tolower(trimws(organelle))
samples_table <- parse_arg("--samples-table", "")
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(tree_file) || !file.exists(tree_file) || file.info(tree_file)$size == 0) {
  stop("Tree file not found or empty: ", tree_file, call. = FALSE)
}

tree <- ape::read.tree(tree_file)
if (is.null(tree) || length(tree$tip.label) < 2L) {
  stop("Could not parse a valid phylogenetic tree from: ", tree_file, call. = FALSE)
}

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

tip_groups <- ifelse(
  tree$tip.label %in% names(group_map),
  unname(group_map[tree$tip.label]),
  "Unassigned"
)
valid_groups <- unique(tip_groups[tip_groups != "Unassigned"])
use_groups   <- length(valid_groups) >= 2L

tip_df <- data.frame(
  label            = tree$tip.label,
  Comparison_Group = tip_groups,
  stringsAsFactors = FALSE
)

default_phylo_colors <- c(
  "branch"    = "#2C3E50",
  "bootstrap" = "#B22222"
)
phylo_cols <- load_module_colors(plot_colors, "phylogeny", default_phylo_colors)

p <- ggtree::ggtree(tree, ladderize = TRUE, linewidth = 0.75, color = unname(phylo_cols["branch"]))

max_x <- max(p$data$x, na.rm = TRUE)
if (!is.finite(max_x) || max_x <= 0) {
  max_x <- 1.0
}
label_offset <- max_x * 0.025
max_chars    <- max(nchar(tree$tip.label), 10L)
x_expand     <- max(1.38, 1.15 + max_chars * 0.016)

p <- p + ggtree::geom_text2(
  aes(
    subset = !isTip & !is.na(label) & nzchar(trimws(as.character(label))),
    label  = label
  ),
  hjust = -0.15,
  vjust = -0.45,
  size  = 3.2,
  color = unname(phylo_cols["bootstrap"])
)

if (use_groups) {
  p <- p %<+% tip_df +
    ggtree::geom_tippoint(aes(color = Comparison_Group), size = 3.0) +
    ggtree::geom_tiplab(fontface = "italic", size = 3.8, offset = label_offset) +
    labs(color = "Comparison Group") +
    theme(legend.position = "right")
} else {
  p <- p +
    ggtree::geom_tiplab(fontface = "italic", size = 3.8, offset = label_offset)
}

p <- p +
  ggtree::geom_treescale(fontsize = 3.2, linesize = 0.5) +
  ggplot2::coord_cartesian(xlim = c(0, max_x * x_expand), clip = "off") +
  theme(plot.margin = margin(t = 8, r = 18, b = 8, l = 8))

n_tips       <- length(tree$tip.label)
final_height <- max(plot_height, n_tips * 0.45 + 1.2)
final_width  <- max(plot_width, 9 + max_chars * 0.08)

out_prefix <- paste0(organelle, "_phylogeny_tree")
save_custom_plot(p, out_prefix, plot_format, final_width, final_height, plot_dpi)
cat(sprintf("[PHYLO_PLOT] Saved tree figure %s.%s (%d taxa).\n", out_prefix, plot_format, n_tips))
