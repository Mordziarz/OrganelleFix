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

classify_gene_category <- function(gene_name, organelle = "plastome", feat_class = NULL) {
  fc  <- if (is.null(feat_class) || is.na(feat_class)) "" else tolower(trimws(as.character(feat_class)))
  g   <- if (is.null(gene_name)  || is.na(gene_name))  "" else tolower(gsub("[^a-zA-Z0-9]", "", as.character(gene_name)))
  org <- tolower(trimws(as.character(organelle)))

  if (fc %in% c("pseudogene", "pseudo")) return("Pseudogene")
  if (fc == "rrna" || grepl("^rrn", g)) return("Ribosomal RNA")
  if (fc == "trna" || grepl("^trn", g)) return("Transfer RNA")


  if (org %in% c("plastome", "chloroplast", "plastid", "cp")) {
    if (grepl("^psa[a-z0-9]*$", g) || g %in% c("pafi", "pafii", "ycf3", "ycf4")) return("Photosystem I")
    if (grepl("^psb[a-z0-9]*$", g) || g == "pbf1") return("Photosystem II")
    if (grepl("^pet[a-z0-9]*$", g)) return("Cytochrome b6f")
    if (grepl("^atp[a-z0-9]*$", g)) return("ATP synthase")
    if (grepl("^ndh[a-z0-9]*$", g)) return("NADH dehydrogenase")
    if (g == "rbcl") return("Rubisco")
    if (grepl("^rpo[a-z0-9]*$", g)) return("RNA polymerase")
    if (grepl("^rps[a-z0-9]*$", g)) return("Ribosomal proteins (SSU)")
    if (grepl("^rpl[a-z0-9]*$", g)) return("Ribosomal proteins (LSU)")
    return("Other plastid CDS")
  }

  if (grepl("^nad[0-9]+[a-z]*$", g)) return("Complex I (nad)")
  if (grepl("^sdh[a-z0-9]*$", g)) return("Complex II (sdh)")
  if (grepl("^cob[0-9]*$", g) || g == "cytb") return("Complex III (cob)")
  if (grepl("^cox[0-9]+[a-z]*$", g)) return("Complex IV (cox)")
  if (grepl("^atp[0-9]+[a-z]*$", g)) return("ATP synthase")
  if (grepl("^ccm", g)) return("Cytochrome c biogenesis")
  if (grepl("^rps[a-z0-9]*$", g)) return("Ribosomal proteins (SSU)")
  if (grepl("^rpl[a-z0-9]*$", g)) return("Ribosomal proteins (LSU)")
  "Other mito CDS"
}

load_gene_category_colors <- function(colors_csv) {
  defaults <- c(
    "Photosystem I"            = "#1B7837",
    "Photosystem II"           = "#4DAF4A",
    "Cytochrome b6f"           = "#008B8B",
    "ATP synthase"             = "#8DB600",
    "NADH dehydrogenase"       = "#E6AB02",
    "Rubisco"                  = "#006400",
    "RNA polymerase"           = "#D95F02",
    "Complex I (nad)"          = "#E6AB02",
    "Complex II (sdh)"         = "#A6761D",
    "Complex III (cob)"        = "#008B8B",
    "Complex IV (cox)"         = "#1B7837",
    "Cytochrome c biogenesis"  = "#7570B3",
    "Ribosomal proteins (SSU)" = "#E7298A",
    "Ribosomal proteins (LSU)" = "#B2182B",
    "Other plastid CDS"        = "#7570B3",
    "Other mito CDS"           = "#8C564B",
    "Ribosomal RNA"            = "#984EA3",
    "Transfer RNA"             = "#2166AC",
    "Pseudogene"               = "#999999"
  )
  load_module_colors(colors_csv, "gene_category", defaults)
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
      device = grDevices::svg, width = width, height = height, units = "in", limitsize = F
    )
  } else {
    ggplot2::ggsave(
      filename = out_file, plot = plot_obj,
      width = width, height = height, units = "in", dpi = dpi, limitsize = F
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
