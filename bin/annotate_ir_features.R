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

mode          <- tolower(trimws(parse_arg("--mode", "ssr")))
feat_str      <- parse_arg("--feature-files", "")
bed_str       <- parse_arg("--ir-beds", "")
tsv_str       <- parse_arg("--ir-tsvs", "")
samples_table <- parse_arg("--samples-table", "")
plot_colors   <- parse_arg("--plot-colors", "")
plot_format   <- parse_arg("--plot-format", "pdf")
plot_width    <- as.numeric(parse_arg("--plot-width", "10"))
plot_height   <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi      <- as.numeric(parse_arg("--plot-dpi", "300"))

split_files <- function(s) {
  if (is.null(s) || !nzchar(trimws(s))) return(character(0))
  fs <- trimws(unlist(strsplit(s, ",", fixed = TRUE)))
  fs[nzchar(fs) & file.exists(fs)]
}

feat_files <- split_files(feat_str)
bed_files  <- split_files(bed_str)
tsv_files  <- split_files(tsv_str)

group_map <- character(0)
if (nzchar(samples_table) && file.exists(samples_table)) {
  st <- tryCatch(fread(samples_table, data.table = TRUE), error = function(e) data.table())
  if (all(c("sample_id", "organelle") %in% names(st))) {
    st[, sample_id := trimws(as.character(sample_id))]
    st[, organelle := tolower(trimws(as.character(organelle)))]
    if (!("comparison_group" %in% names(st))) st[, comparison_group := "Unassigned"]
    st[is.na(comparison_group) | !nzchar(trimws(comparison_group)), comparison_group := "Unassigned"]
    st_sub <- st[organelle == "plastome"]
    if (nrow(st_sub) > 0L) {
      group_map <- setNames(trimws(as.character(st_sub$comparison_group)), st_sub$sample_id)
    }
  }
}

ir_meta_list <- lapply(tsv_files, function(f) {
  tryCatch(fread(f, sep = "\t", na.strings = c("NA", ""), data.table = TRUE), error = function(e) NULL)
})
ir_meta_list <- Filter(function(x) !is.null(x) && nrow(x) > 0L, ir_meta_list)
ir_meta <- if (length(ir_meta_list) > 0L) rbindlist(ir_meta_list, fill = TRUE) else data.table()
if (nrow(ir_meta) > 0L) {
  ir_meta[, sample_id := trimws(as.character(sample_id))]
  for (cc in intersect(c("total_bp", "lsc_bp", "irb_bp", "ssc_bp", "ira_bp"), names(ir_meta))) {
    ir_meta[, (cc) := suppressWarnings(as.numeric(get(cc)))]
  }
}

ir_beds_map <- list()
for (bf in bed_files) {
  sid <- sub("_ir_regions\\.bed$", "", basename(bf))
  if (file.info(bf)$size == 0) {
    ir_beds_map[[sid]] <- data.table()
    next
  }
  bdt <- tryCatch(
    fread(bf, sep = "\t", header = FALSE, showProgress = FALSE),
    error = function(e) data.table()
  )
  if (nrow(bdt) > 0L && ncol(bdt) >= 4L) {
    ir_beds_map[[sid]] <- data.table(
      start  = as.numeric(bdt$V2) + 1,
      end    = as.numeric(bdt$V3),
      region = trimws(as.character(bdt$V4))
    )
  } else {
    ir_beds_map[[sid]] <- data.table()
  }
}

find_col <- function(nms, patterns) {
  low <- tolower(nms)
  for (pat in patterns) {
    hit <- which(grepl(pat, low))
    if (length(hit) > 0L) return(nms[hit[1L]])
  }
  NULL
}

infer_sample_id <- function(dt, filepath, known_samples) {
  sc <- find_col(names(dt), c("^sample_id$", "^sample$", "^species$", "^genome$", "^sequence$"))
  if (!is.null(sc)) {
    val <- trimws(as.character(dt[[sc]][1L]))
    if (!is.na(val) && nzchar(val)) {
      val_clean <- sub("_(plastome|mitogenome)(_contig[0-9]+)?$", "", val, ignore.case = TRUE)
      if (val_clean %in% known_samples) return(val_clean)
      if (val %in% known_samples) return(val)
      if (length(known_samples) == 0L) return(val_clean)
    }
  }
  bn <- basename(filepath)
  if (length(known_samples) > 0L) {
    ks <- known_samples[order(-nchar(known_samples))]
    for (s in ks) {
      if (startsWith(bn, paste0(s, "_")) || startsWith(bn, paste0(s, "."))) return(s)
    }
  }
  sub("_(plastome|mitogenome)?_?(ssr|repeats|microsat).*$", "", bn, ignore.case = TRUE)
}

assign_region <- function(s_vec, e_vec, reg_dt) {
  n <- length(s_vec)
  if (is.null(reg_dt) || nrow(reg_dt) == 0L) return(rep("No_IR", n))
  out <- rep("Other", n)
  for (i in seq_len(n)) {
    s <- s_vec[i]; e <- e_vec[i]
    if (is.na(s) || is.na(e)) { out[i] <- "NA"; next }
    if (e < s) { tmp <- s; s <- e; e <- tmp }
    ov <- reg_dt[start <= e & end >= s]$region
    uov <- unique(ov)
    if (length(uov) == 1L) {
      out[i] <- uov[1L]
    } else if (length(uov) > 1L) {
      out[i] <- "Junction"
    } else {
      mid <- (s + e) / 2
      ov_m <- reg_dt[start <= mid & end >= mid]$region
      out[i] <- if (length(ov_m) > 0L) ov_m[1L] else "Other"
    }
  }
  out
}

is_canonical_ir_pair <- function(s1, e1, s2, e2, reg_dt) {
  n <- length(s1)
  if (is.null(reg_dt) || nrow(reg_dt) == 0L) return(rep(FALSE, n))
  irb <- reg_dt[region == "IRb"]
  ira <- reg_dt[region == "IRa"]
  if (nrow(irb) != 1L || nrow(ira) != 1L) return(rep(FALSE, n))

  irb_len <- irb$end - irb$start + 1
  ira_len <- ira$end - ira$start + 1

  ov_1b <- pmax(0, pmin(e1, irb$end) - pmax(s1, irb$start) + 1)
  ov_2a <- pmax(0, pmin(e2, ira$end) - pmax(s2, ira$start) + 1)
  ov_1a <- pmax(0, pmin(e1, ira$end) - pmax(s1, ira$start) + 1)
  ov_2b <- pmax(0, pmin(e2, irb$end) - pmax(s2, irb$start) + 1)

  match_ba <- (ov_1b / irb_len >= 0.80) & (ov_2a / ira_len >= 0.80)
  match_ab <- (ov_1a / ira_len >= 0.80) & (ov_2b / irb_len >= 0.80)
  match_ba | match_ab
}

default_ir_colors <- c(
  "LSC"      = "#4E79A7",
  "IRb"      = "#F28E2B",
  "SSC"      = "#59A14F",
  "IRa"      = "#E15759",
  "Junction" = "#8E44AD",
  "No_IR"    = "#999999",
  "Other"    = "#CCCCCC",
  "NA"       = "#E5E5E5"
)
ir_cols <- load_module_colors(plot_colors, "ir", default_ir_colors)

known_samples <- unique(c(names(ir_beds_map), if (nrow(ir_meta) > 0L) ir_meta$sample_id else character(0)))

if (mode == "ssr") {
  out_ann <- "plastome_ssr_annotated_ir.tsv"
  out_sum <- "plastome_ssr_ir_summary.tsv"

  all_rows <- list()
  for (f in feat_files) {
    if (file.info(f)$size == 0) next
    dt <- tryCatch(fread(f, data.table = TRUE, showProgress = FALSE), error = function(e) data.table())
    if (nrow(dt) == 0L) next

    sid <- infer_sample_id(dt, f, known_samples)
    c_start <- find_col(names(dt), c("^start$", "^ssr_start$", "^start_pos$", "^pos_start$", "^begin$", "^position$", "^pos$"))
    c_end   <- find_col(names(dt), c("^end$", "^ssr_end$", "^end_pos$", "^pos_end$", "^stop$"))
    c_len   <- find_col(names(dt), c("^length$", "^ssr_length$", "^len$", "^size$"))
    c_type  <- find_col(names(dt), c("^type$", "^ssr_type$", "^motif_type$", "^class$", "^unit_type$"))
    c_motif <- find_col(names(dt), c("^motif$", "^repeat_unit$", "^unit$", "^ssr_motif$"))

    if (is.null(c_start)) {
      cat(sprintf("[SSR_IR] Warning: no start column found in %s (cols: %s)\n", basename(f), paste(names(dt), collapse = ",")))
      next
    }

    s_vec <- suppressWarnings(as.numeric(dt[[c_start]]))
    if (!is.null(c_end)) {
      e_vec <- suppressWarnings(as.numeric(dt[[c_end]]))
    } else if (!is.null(c_len)) {
      e_vec <- s_vec + suppressWarnings(as.numeric(dt[[c_len]])) - 1
    } else {
      e_vec <- s_vec
    }

    ssr_type <- rep("All", nrow(dt))
    if (!is.null(c_type)) {
      ssr_type <- trimws(as.character(dt[[c_type]]))
    } else if (!is.null(c_motif)) {
      mlen <- nchar(gsub("[^A-Za-z]", "", as.character(dt[[c_motif]])))
      type_lut <- c("1" = "Mono", "2" = "Di", "3" = "Tri", "4" = "Tetra", "5" = "Penta", "6" = "Hexa")
      ssr_type <- ifelse(as.character(mlen) %in% names(type_lut), unname(type_lut[as.character(mlen)]), "Other")
    }

    reg_dt <- ir_beds_map[[sid]]
    dt[, `:=`(
      sample_id        = sid,
      Comparison_Group = ifelse(sid %in% names(group_map), unname(group_map[sid]), "Unassigned"),
      SSR_Start        = s_vec,
      SSR_End          = e_vec,
      SSR_Class        = ssr_type,
      IR_Region        = assign_region(s_vec, e_vec, reg_dt)
    )]
    all_rows[[length(all_rows) + 1L]] <- dt
  }

  if (length(all_rows) == 0L) {
    fwrite(data.table(sample_id = character(), IR_Region = character()), out_ann, sep = "\t")
    fwrite(data.table(sample_id = character(), IR_Region = character(), count = integer()), out_sum, sep = "\t")
    cat("[SSR_IR] No plastome SSR rows found.\n")
    quit(save = "no", status = 0)
  }

  ann_dt <- rbindlist(all_rows, fill = TRUE)
  fwrite(ann_dt, out_ann, sep = "\t", na = "NA")

  reg_order <- c("LSC", "IRb", "SSC", "IRa", "Junction", "No_IR", "Other", "NA")
  sum_rows <- list()

  for (sid in sort(unique(ann_dt$sample_id))) {
    sub <- ann_dt[sample_id == sid]
    grp <- sub$Comparison_Group[1L]
    tot_n <- nrow(sub)
    im <- if (nrow(ir_meta) > 0L) ir_meta[sample_id == sid] else data.table()

    has_ir <- nrow(im) > 0L && im$ir_status[1L] == "IR_detected"
    if (has_ir) {
      reg_lens <- c(LSC = im$lsc_bp[1L], IRb = im$irb_bp[1L], SSC = im$ssc_bp[1L], IRa = im$ira_bp[1L])
      base_regs <- names(reg_lens)
      extra_regs <- setdiff(unique(sub$IR_Region), base_regs)
      all_regs <- c(base_regs, extra_regs)
    } else {
      reg_lens <- c(No_IR = if (nrow(im) > 0L) im$total_bp[1L] else NA_real_)
      all_regs <- unique(sub$IR_Region)
    }

    for (rg in all_regs) {
      cnt <- sum(sub$IR_Region == rg, na.rm = TRUE)
      rlen <- if (rg %in% names(reg_lens)) unname(reg_lens[rg]) else NA_real_
      dens <- if (!is.na(rlen) && rlen > 0) round(cnt / (rlen / 1000), 4) else NA_real_
      sum_rows[[length(sum_rows) + 1L]] <- data.table(
        sample_id        = sid,
        Comparison_Group = grp,
        IR_Region        = rg,
        count            = cnt,
        pct              = if (tot_n > 0L) round(cnt / tot_n * 100, 2) else 0,
        region_bp        = rlen,
        density_per_kb   = dens
      )
    }
  }

  sum_dt <- rbindlist(sum_rows)
  sum_dt[, IR_Region := factor(IR_Region, levels = intersect(reg_order, unique(IR_Region)))]
  setorder(sum_dt, Comparison_Group, sample_id, IR_Region)
  fwrite(sum_dt, out_sum, sep = "\t", na = "NA")

  use_facets <- length(unique(sum_dt$Comparison_Group[sum_dt$Comparison_Group != "Unassigned"])) >= 2L
  dyn_height <- max(plot_height, length(unique(sum_dt$sample_id)) * 0.45 + 1.8)
  sum_dt[, sample_id := factor(sample_id, levels = rev(unique(sample_id)))]

  p_cnt <- ggplot(sum_dt, aes(x = sample_id, y = count, fill = IR_Region)) +
    geom_col(position = position_stack(reverse = TRUE), width = 0.68, color = "white", linewidth = 0.25) +
    coord_flip() +
    scale_fill_manual(values = ir_cols, drop = TRUE) +
    labs(title = "", x = "Sample", y = "SSR Count", fill = "Plastome Region") +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "top")

  if (use_facets) {
    p_cnt <- p_cnt + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
  }
  save_custom_plot(p_cnt, "plastome_ssr_ir_counts", plot_format, plot_width, dyn_height, plot_dpi)

  dens_dt <- sum_dt[IR_Region %in% c("LSC", "IRb", "SSC", "IRa") & !is.na(density_per_kb)]
  if (nrow(dens_dt) > 0L) {
    p_dens <- ggplot(dens_dt, aes(x = sample_id, y = density_per_kb, fill = IR_Region)) +
      geom_col(position = position_dodge(width = 0.78), width = 0.72) +
      coord_flip() +
      scale_fill_manual(values = ir_cols, drop = TRUE) +
      labs(title = "", x = "Sample", y = "SSR Density (SSRs / kb)", fill = "Plastome Region") +
      theme_bw(base_size = 11) +
      theme(axis.text.y = element_text(face = "italic"), legend.position = "top")

    if (use_facets) {
      p_dens <- p_dens + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
    }
    save_custom_plot(p_dens, "plastome_ssr_ir_density", plot_format, plot_width, max(dyn_height, 5.5), plot_dpi)
  }

  valid_types <- unique(ann_dt$SSR_Class[!(ann_dt$SSR_Class %in% c("All", "NA", ""))])
  if (length(valid_types) >= 2L) {
    default_ssr_colors <- c(
      "Mono" = "#E41A1C", "Di" = "#377EB8", "Tri" = "#4DAF4A",
      "Tetra" = "#984EA3", "Penta" = "#FF7F00", "Hexa" = "#E6AB02", "Other" = "#999999"
    )
    ssr_cols <- load_module_colors(plot_colors, "ssr", default_ssr_colors)

    type_dt <- ann_dt[IR_Region %in% c("LSC", "IRb", "SSC", "IRa"), .N, by = .(sample_id, IR_Region, SSR_Class)]
    if (nrow(type_dt) > 0L) {
      type_dt[, IR_Region := factor(IR_Region, levels = c("LSC", "IRb", "SSC", "IRa"))]
      type_dt[, SSR_Class := factor(SSR_Class, levels = intersect(c("Mono", "Di", "Tri", "Tetra", "Penta", "Hexa", "Other"), unique(SSR_Class)))]
      p_type <- ggplot(type_dt, aes(x = IR_Region, y = N, fill = SSR_Class)) +
        geom_col(width = 0.7) +
        facet_wrap(~ sample_id, scales = "free_y") +
        scale_fill_manual(values = ssr_cols, drop = TRUE) +
        labs(title = "", x = "Plastome Region", y = "SSR Count", fill = "SSR Type") +
        theme_bw(base_size = 10) +
        theme(strip.text = element_text(face = "italic"), legend.position = "top")

      save_custom_plot(p_type, "plastome_ssr_ir_by_type", plot_format, max(plot_width, 10), plot_height, plot_dpi)
    }
  }

  cat(sprintf("[SSR_IR] Annotated %d plastome SSRs across %d samples.\n", nrow(ann_dt), length(unique(ann_dt$sample_id))))
  quit(save = "no", status = 0)
}

if (mode == "repeats") {
  out_ann <- "plastome_repeats_annotated_ir.tsv"
  out_sum <- "plastome_repeats_ir_summary.tsv"

  collapse_ir <- function(r) ifelse(r %in% c("IRa", "IRb"), "IR", r)

  make_region_pair <- function(r1, r2) {
    n <- length(r1)
    out <- character(n)
    rank_map <- c("LSC" = 1L, "IR" = 2L, "SSC" = 3L, "Junction" = 4L, "No_IR" = 5L, "Other" = 6L, "NA" = 7L)
    for (i in seq_len(n)) {
      a <- collapse_ir(r1[i])
      b <- collapse_ir(r2[i])
      if (a == "No_IR" || b == "No_IR") {
        out[i] <- "No_IR"
      } else if (a == "Junction" || b == "Junction") {
        out[i] <- "Junction"
      } else if (a %in% c("Other", "NA") || b %in% c("Other", "NA")) {
        out[i] <- "Other"
      } else {
        ra <- if (a %in% names(rank_map)) rank_map[a] else 9L
        rb <- if (b %in% names(rank_map)) rank_map[b] else 9L
        out[i] <- if (ra <= rb) paste0(a, "-", b) else paste0(b, "-", a)
      }
    }
    out
  }

  all_rows <- list()
  dropped_ir_total <- 0L

  for (f in feat_files) {
    if (file.info(f)$size == 0) next
    dt <- tryCatch(fread(f, data.table = TRUE, showProgress = FALSE), error = function(e) data.table())
    if (nrow(dt) == 0L) next

    sid <- infer_sample_id(dt, f, known_samples)
    c_s1  <- find_col(names(dt), c("^start1$", "^start_1$", "^pos1$", "^pos_1$", "^qstart$", "^copy1_start$", "^s1$"))
    c_e1  <- find_col(names(dt), c("^end1$", "^end_1$", "^qend$", "^copy1_end$", "^e1$"))
    c_s2  <- find_col(names(dt), c("^start2$", "^start_2$", "^pos2$", "^pos_2$", "^sstart$", "^copy2_start$", "^s2$"))
    c_e2  <- find_col(names(dt), c("^end2$", "^end_2$", "^send$", "^copy2_end$", "^e2$"))
    c_len <- find_col(names(dt), c("^length$", "^repeat_length$", "^len$", "^size$", "^alignment_length$"))
    c_typ <- find_col(names(dt), c("^type$", "^repeat_type$", "^class$", "^category$"))

    if (is.null(c_s1) || is.null(c_s2)) {
      cat(sprintf("[REPEATS_IR] Warning: missing coordinate pairs in %s (cols: %s)\n", basename(f), paste(names(dt), collapse = ",")))
      next
    }

    s1 <- suppressWarnings(as.numeric(dt[[c_s1]]))
    s2 <- suppressWarnings(as.numeric(dt[[c_s2]]))
    len_v <- if (!is.null(c_len)) suppressWarnings(as.numeric(dt[[c_len]])) else rep(1, nrow(dt))
    e1 <- if (!is.null(c_e1)) suppressWarnings(as.numeric(dt[[c_e1]])) else (s1 + len_v - 1)
    e2 <- if (!is.null(c_e2)) suppressWarnings(as.numeric(dt[[c_e2]])) else (s2 + len_v - 1)

    reg_dt <- ir_beds_map[[sid]]

    canon_ir_mask <- is_canonical_ir_pair(s1, e1, s2, e2, reg_dt)
    if (any(canon_ir_mask)) {
      dropped_ir_total <- dropped_ir_total + sum(canon_ir_mask)
      dt <- dt[!canon_ir_mask]
      s1 <- s1[!canon_ir_mask]; e1 <- e1[!canon_ir_mask]
      s2 <- s2[!canon_ir_mask]; e2 <- e2[!canon_ir_mask]
      if (nrow(dt) == 0L) next
    }

    rep_type <- if (!is.null(c_typ)) trimws(as.character(dt[[c_typ]])) else rep("All", nrow(dt))
    r1 <- assign_region(s1, e1, reg_dt)
    r2 <- assign_region(s2, e2, reg_dt)

    dt[, `:=`(
      sample_id        = sid,
      Comparison_Group = ifelse(sid %in% names(group_map), unname(group_map[sid]), "Unassigned"),
      Repeat_Class     = rep_type,
      Region_1         = r1,
      Region_2         = r2,
      Region_Pair      = make_region_pair(r1, r2)
    )]
    all_rows[[length(all_rows) + 1L]] <- dt
  }

  if (length(all_rows) == 0L) {
    fwrite(data.table(sample_id = character(), Region_Pair = character()), out_ann, sep = "\t")
    fwrite(data.table(sample_id = character(), Region_Pair = character(), count = integer()), out_sum, sep = "\t")
    cat("[REPEATS_IR] No plastome dispersed repeat rows found.\n")
    quit(save = "no", status = 0)
  }

  ann_dt <- rbindlist(all_rows, fill = TRUE)
  fwrite(ann_dt, out_ann, sep = "\t", na = "NA")

  pair_order <- c("LSC-LSC", "IR-IR", "SSC-SSC", "LSC-IR", "IR-SSC", "LSC-SSC", "Junction", "No_IR", "Other")
  pair_palette <- c(
    "LSC-LSC"  = "#4E79A7",
    "IR-IR"    = "#E15759",
    "SSC-SSC"  = "#59A14F",
    "LSC-IR"   = "#F28E2B",
    "IR-SSC"   = "#76B7B2",
    "LSC-SSC"  = "#B07AA1",
    "Junction" = "#8E44AD",
    "No_IR"    = "#999999",
    "Other"    = "#CCCCCC"
  )

  sum_dt <- ann_dt[, .(count = .N), by = .(sample_id, Comparison_Group, Region_Pair)]
  sum_dt[, total_sample := sum(count), by = sample_id]
  sum_dt[, pct := round(count / total_sample * 100, 2)]
  sum_dt[, Region_Pair := factor(Region_Pair, levels = intersect(pair_order, unique(Region_Pair)))]
  setorder(sum_dt, Comparison_Group, sample_id, Region_Pair)
  fwrite(sum_dt, out_sum, sep = "\t", na = "NA")

  use_facets <- length(unique(sum_dt$Comparison_Group[sum_dt$Comparison_Group != "Unassigned"])) >= 2L
  dyn_height <- max(plot_height, length(unique(sum_dt$sample_id)) * 0.45 + 1.8)
  sum_dt[, sample_id := factor(sample_id, levels = rev(unique(sample_id)))]

  p_pairs <- ggplot(sum_dt, aes(x = sample_id, y = count, fill = Region_Pair)) +
    geom_col(position = position_stack(reverse = TRUE), width = 0.68, color = "white", linewidth = 0.25) +
    coord_flip() +
    scale_fill_manual(values = pair_palette, drop = TRUE) +
    labs(title = "", x = "Sample", y = "Dispersed Repeat Count", fill = "Region Pair") +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "top")

  if (use_facets) {
    p_pairs <- p_pairs + facet_grid(Comparison_Group ~ ., scales = "free_y", space = "free_y")
  }
  save_custom_plot(p_pairs, "plastome_repeats_ir_pairs", plot_format, plot_width, dyn_height, plot_dpi)

  valid_types <- unique(ann_dt$Repeat_Class[!(ann_dt$Repeat_Class %in% c("All", "NA", ""))])
  if (length(valid_types) >= 2L) {
    default_rep_colors <- c(
      "Forward" = "#E41A1C", "Reverse" = "#377EB8",
      "Complement" = "#4DAF4A", "Palindromic" = "#984EA3"
    )
    rep_cols <- load_module_colors(plot_colors, "repeats", default_rep_colors)

    type_dt <- ann_dt[, .N, by = .(sample_id, Region_Pair, Repeat_Class)]
    type_dt[, Region_Pair := factor(Region_Pair, levels = intersect(pair_order, unique(Region_Pair)))]

    p_rtype <- ggplot(type_dt, aes(x = Region_Pair, y = N, fill = Repeat_Class)) +
      geom_col(width = 0.7) +
      facet_wrap(~ sample_id, scales = "free_y") +
      scale_fill_manual(values = rep_cols, drop = TRUE) +
      labs(title = "", x = "Plastome Region Pair", y = "Dispersed Repeat Count", fill = "Repeat Type") +
      theme_bw(base_size = 10) +
      theme(
        strip.text      = element_text(face = "italic"),
        axis.text.x     = element_text(angle = 35, hjust = 1),
        legend.position = "top"
      )

    save_custom_plot(p_rtype, "plastome_repeats_ir_by_type", plot_format, max(plot_width, 10), plot_height, plot_dpi)
  }

  cat(sprintf("[REPEATS_IR] Annotated %d plastome dispersed repeats across %d samples (%d canonical IR pairs excluded).\n",
              nrow(ann_dt), length(unique(ann_dt$sample_id)), dropped_ir_total))
}
