load_module_colors <- function(colors_csv, module_name, defaults) {
  palette <- defaults
  if (is.null(colors_csv) || !nzchar(colors_csv) || !file.exists(colors_csv)) {
    return(palette)
  }

  dt <- tryCatch(
    data.table::fread(colors_csv, header = TRUE, data.table = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(dt) || !all(c("module", "category", "color") %in% names(dt))) {
    warning("Invalid plot_colors CSV (expected columns: module,category,color). Using defaults.")
    return(palette)
  }

  sub_dt <- dt[tolower(trimws(dt$module)) == tolower(module_name), , drop = FALSE]
  if (nrow(sub_dt) == 0L) return(palette)

  for (i in seq_len(nrow(sub_dt))) {
    cat_key <- trimws(sub_dt$category[i])
    col_val <- trimws(sub_dt$color[i])
    if (nzchar(cat_key) && nzchar(col_val)) {
      palette[cat_key] <- col_val
    }
  }
  palette
}

save_custom_plot <- function(plot_obj, prefix, fmt = "pdf", width = 10, height = 6, dpi = 300) {
  fmt <- tolower(trimws(fmt))
  if (!(fmt %in% c("pdf", "png", "svg"))) {
    warning(sprintf("Unsupported plot_format '%s', falling back to 'pdf'.", fmt))
    fmt <- "pdf"
  }

  out_file <- paste0(prefix, ".", fmt)
  if (fmt == "svg") {
    ggplot2::ggsave(
      filename = out_file, plot = plot_obj,
      device = grDevices::svg, width = width, height = height, units = "in"
    )
  } else {
    ggplot2::ggsave(
      filename = out_file, plot = plot_obj,
      width = width, height = height, units = "in", dpi = dpi
    )
  }
  invisible(out_file)
}

open_plot_device <- function(prefix, fmt = "pdf", width = 10, height = 6, dpi = 300) {
  fmt <- tolower(trimws(fmt))
  if (!(fmt %in% c("pdf", "png", "svg"))) {
    warning(sprintf("Unsupported plot_format '%s', falling back to 'pdf'.", fmt))
    fmt <- "pdf"
  }

  out_file <- paste0(prefix, ".", fmt)
  if (fmt == "pdf") {
    grDevices::pdf(out_file, width = width, height = height)
  } else if (fmt == "png") {
    grDevices::png(out_file, width = width, height = height, units = "in", res = dpi)
  } else if (fmt == "svg") {
    grDevices::svg(out_file, width = width, height = height)
  }
  invisible(out_file)
}


