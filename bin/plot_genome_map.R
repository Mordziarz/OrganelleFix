#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Biostrings)
  library(circlize)
  library(data.table)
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

fasta_file   <- parse_arg("--fasta")
cds_file     <- parse_arg("--cds", "")
bed_file     <- parse_arg("--bed", "")
sample_id    <- parse_arg("--sample-id", "sample")
organelle    <- tolower(trimws(parse_arg("--organelle", "plastome")))
gc_window    <- as.integer(parse_arg("--gc-window", "500"))
ir_min_len   <- as.integer(parse_arg("--ir-min-len", "5000"))
ir_min_id    <- as.numeric(parse_arg("--ir-min-identity", "95"))
plot_colors  <- parse_arg("--plot-colors", "")
plot_format  <- parse_arg("--plot-format", "pdf")
plot_width   <- as.numeric(parse_arg("--plot-width", "10"))
plot_height  <- as.numeric(parse_arg("--plot-height", "6"))
plot_dpi     <- as.numeric(parse_arg("--plot-dpi", "300"))

if (is.null(fasta_file) || !file.exists(fasta_file)) {
  stop("FASTA file not found: ", fasta_file, call. = FALSE)
}

seqs <- readDNAStringSet(fasta_file)
if (length(seqs) == 0L) {
  stop("Empty FASTA file: ", fasta_file, call. = FALSE)
}
names(seqs) <- sub("\\s+.*$", "", trimws(names(seqs)))

total_bp <- sum(width(seqs))
lf <- colSums(letterFrequency(seqs, letters = c("A", "C", "G", "T"), as.prob = FALSE))
atgc_sum <- sum(lf)
global_gc_pct <- if (atgc_sum > 0) (lf["G"] + lf["C"]) / atgc_sum * 100 else 0

sectors_df <- data.frame(
  chr   = names(seqs),
  start = rep(0, length(seqs)),
  end   = as.numeric(width(seqs)),
  stringsAsFactors = FALSE
)
chr_len_map <- setNames(sectors_df$end, sectors_df$chr)

cat_palette <- load_gene_category_colors(plot_colors)

default_ir_colors <- c(
  "LSC" = "#4E79A7",
  "IRb" = "#F28E2B",
  "SSC" = "#59A14F",
  "IRa" = "#E15759"
)
ir_cols <- load_module_colors(plot_colors, "ir", default_ir_colors)

# ------------------------------------------------------------------
# Helper: accurately count total loci & unique genes from BED
# (handles cis-spliced exons, trans-spliced genes, IR copies, and origin wrap)
# ------------------------------------------------------------------
count_organelle_loci <- function(bdt, spans_ref, target_class, org, clen_map) {
  if (nrow(bdt) == 0L) return(list(total = 0L, unique = 0L))
  has_explicit <- any(bdt$ftype %in% c("cds", "trna", "rrna"))

  if (target_class == "CDS") {
    sub <- if (has_explicit) bdt[ftype == "cds"] else bdt[!(category %in% c("Transfer RNA", "Ribosomal RNA"))]
  } else if (target_class == "tRNA") {
    sub <- if (has_explicit) bdt[ftype == "trna"] else bdt[category == "Transfer RNA"]
  } else {
    sub <- if (has_explicit) bdt[ftype == "rrna"] else bdt[category == "Ribosomal RNA"]
  }

  if (nrow(sub) == 0L) return(list(total = 0L, unique = 0L))

  sub <- copy(sub)
  sub[, gkey := tolower(gsub("[^a-zA-Z0-9.-]", "", name))]
  sub <- sub[nzchar(gkey)]
  if (nrow(sub) == 0L) return(list(total = 0L, unique = 0L))

  n_unique <- uniqueN(sub$gkey)
  trans_spliced <- c("nad1", "nad2", "nad5", "rps12")
  max_gap <- if (target_class == "tRNA") {
    3000
  } else if (org %in% c("plastome", "chloroplast", "plastid", "cp")) {
    5000
  } else {
    20000
  }

  sp_dt <- if (!is.null(spans_ref) && nrow(spans_ref) > 0L) {
    tmp <- copy(spans_ref)
    tmp[, gkey := tolower(gsub("[^a-zA-Z0-9.-]", "", name))]
    tmp
  } else {
    data.table()
  }

  total_loci <- 0L
  for (gk in unique(sub$gkey)) {
    if (target_class == "CDS" && (gk %in% trans_spliced)) {
      total_loci <- total_loci + 1L
      next
    }

    gsub_dt <- sub[gkey == gk]
    cs_keys <- unique(gsub_dt[, .(chr, strand)])

    for (r_idx in seq_len(nrow(cs_keys))) {
      ch <- cs_keys$chr[r_idx]
      st <- cs_keys$strand[r_idx]
      ex <- unique(gsub_dt[chr == ch & strand == st, .(start, end)])
      setorder(ex, start, end)

      # Merge overlapping intervals first
      m_s <- ex$start[1L]; m_e <- ex$end[1L]
      merged_s <- numeric(0); merged_e <- numeric(0)
      if (nrow(ex) > 1L) {
        for (j in 2:nrow(ex)) {
          if (ex$start[j] <= m_e) {
            m_e <- max(m_e, ex$end[j])
          } else {
            merged_s <- c(merged_s, m_s); merged_e <- c(merged_e, m_e)
            m_s <- ex$start[j]; m_e <- ex$end[j]
          }
        }
      }
      merged_s <- c(merged_s, m_s); merged_e <- c(merged_e, m_e)

      # Group exons under parent 'gene' spans when available; cluster leftovers by gap
      parent_sp <- if (nrow(sp_dt) > 0L) sp_dt[chr == ch & gkey == gk & strand == st] else data.table()
      loc_s <- numeric(0); loc_e <- numeric(0)
      assigned <- rep(FALSE, length(merged_s))

      if (nrow(parent_sp) > 0L) {
        setorder(parent_sp, start, end)
        for (p in seq_len(nrow(parent_sp))) {
          ps <- parent_sp$start[p]; pe <- parent_sp$end[p]
          inside <- which(!assigned & merged_s >= ps & merged_e <= pe)
          if (length(inside) > 0L) {
            assigned[inside] <- TRUE
            loc_s <- c(loc_s, ps)
            loc_e <- c(loc_e, pe)
          }
        }
      }

      unass <- which(!assigned)
      if (length(unass) > 0L) {
        cur_s <- merged_s[unass[1L]]; cur_e <- merged_e[unass[1L]]
        if (length(unass) > 1L) {
          for (u in unass[-1L]) {
            gap <- merged_s[u] - cur_e
            if (target_class == "tRNA") {
              can_merge <- (min(cur_e - cur_s, merged_e[u] - merged_s[u]) < 65) &&
                           (max(cur_e - cur_s, merged_e[u] - merged_s[u]) <= 200) &&
                           (gap <= max_gap)
            } else {
              can_merge <- (nrow(parent_sp) == 0L) && (gap <= max_gap)
            }
            if (can_merge) {
              cur_e <- max(cur_e, merged_e[u])
            } else {
              loc_s <- c(loc_s, cur_s); loc_e <- c(loc_e, cur_e)
              cur_s <- merged_s[u]; cur_e <- merged_e[u]
            }
          }
        }
        loc_s <- c(loc_s, cur_s); loc_e <- c(loc_e, cur_e)
      }

      # Merge circular origin wrap-around split (e.g., produced by orient_genome.py)
      n_loc <- length(loc_s)
      clen <- if (ch %in% names(clen_map)) unname(clen_map[ch]) else NA_real_
      if (n_loc >= 2L && !is.na(clen) && any(loc_s <= 10) && any(loc_e >= clen - 10)) {
        n_loc <- n_loc - 1L
      }
      total_loci <- total_loci + n_loc
    }
  }

  list(total = as.integer(total_loci), unique = as.integer(n_unique))
}

count_cds_from_fasta <- function(fa_path) {
  if (is.null(fa_path) || !nzchar(fa_path) || !file.exists(fa_path) || file.info(fa_path)$size == 0) {
    return(NULL)
  }
  hdrs <- grep("^>", readLines(fa_path, warn = FALSE), value = TRUE)
  if (length(hdrs) == 0L) return(list(total = 0L, unique = 0L))

  gnames <- vapply(hdrs, function(h) {
    m <- regmatches(h, regexpr("gene=[^[:space:]]+", h, ignore.case = TRUE))
    raw <- if (length(m) == 1L && nzchar(m)) sub("^gene=", "", m, ignore.case = TRUE) else sub("^>", "", strsplit(h, "\\s+")[[1L]][1L])
    tolower(gsub("[^a-zA-Z0-9.-]", "", raw))
  }, character(1L), USE.NAMES = FALSE)
  gnames <- gnames[nzchar(gnames)]

  list(total = length(hdrs), unique = length(unique(gnames)))
}

# ------------------------------------------------------------------
# Load BED annotations (exons vs gene spans for intron display)
# ------------------------------------------------------------------
exons_dt <- data.table()
spans_dt <- data.table()
label_dt <- data.table()
n_cds <- 0L; n_trna <- 0L; n_rrna <- 0L
n_cds_uniq <- 0L; n_trna_uniq <- 0L; n_rrna_uniq <- 0L

if (nzchar(bed_file) && file.exists(bed_file) && file.info(bed_file)$size > 0) {
  raw_bed <- tryCatch(
    fread(
      bed_file,
      sep = "\t",
      header = FALSE,
      quote = "",
      fill = TRUE,
      na.strings = character(0),
      colClasses = "character",
      showProgress = FALSE
    ),
    error = function(e) data.table()
  )

  if (nrow(raw_bed) > 0L && ncol(raw_bed) >= 4L) {
    bed_dt <- data.table(
      chr    = trimws(as.character(raw_bed$V1)),
      start  = suppressWarnings(as.numeric(raw_bed$V2)),
      end    = suppressWarnings(as.numeric(raw_bed$V3)),
      name   = trimws(as.character(raw_bed$V4)),
      ftype  = if (ncol(raw_bed) >= 5L) tolower(trimws(as.character(raw_bed$V5))) else "gene",
      strand = if (ncol(raw_bed) >= 6L) trimws(as.character(raw_bed$V6)) else "+"
    )

    bed_dt[is.na(ftype) | !nzchar(ftype) | ftype == "na", ftype := "gene"]
    bed_dt[is.na(strand) | !(strand %in% c("+", "-")), strand := "+"]

    bed_dt <- bed_dt[
      !is.na(chr) & !is.na(name) & !is.na(start) & !is.na(end) &
      chr %in% sectors_df$chr &
      nzchar(name) &
      tolower(name) != "unnamed"
    ]

    if (nrow(bed_dt) > 0L) {
      bed_dt[, `:=`(
        s_tmp = pmax(0, pmin(start, end)),
        e_tmp = pmin(chr_len_map[chr], pmax(start, end))
      )]
      bed_dt[, `:=`(start = s_tmp, end = e_tmp, s_tmp = NULL, e_tmp = NULL)]
      bed_dt <- bed_dt[end > start]
    }

    if (nrow(bed_dt) > 0L) {
      bed_dt[, category := mapply(
        classify_gene_category,
        gene_name  = name,
        feat_class = ftype,
        MoreArgs   = list(organelle = organelle),
        SIMPLIFY   = TRUE,
        USE.NAMES  = FALSE
      )]
      bed_dt[, color := ifelse(category %in% names(cat_palette), unname(cat_palette[category]), "#8C564B")]

      exonic <- bed_dt[ftype %in% c("cds", "trna", "rrna")]
      genes  <- bed_dt[ftype == "gene"]

      if (nrow(exonic) > 0L) {
        exons_dt <- exonic
        spans_dt <- genes
      } else {
        exons_dt <- bed_dt
      }

      if (nrow(genes) > 0L) {
        gene_keys <- paste(genes$chr, genes$start, genes$end, sep = "|")
        orphan_ex <- exonic[!(paste(chr, start, end, sep = "|") %in% gene_keys)]
        if (nrow(orphan_ex) > 0L) {
          keep_orphan <- vapply(seq_len(nrow(orphan_ex)), function(k) {
            r <- orphan_ex[k]
            !any(genes$chr == r$chr & genes$start <= r$start & genes$end >= r$end)
          }, logical(1L))
          orphan_ex <- orphan_ex[keep_orphan]
        }
        label_dt <- rbindlist(list(genes, orphan_ex), fill = TRUE)
      } else {
        label_dt <- exons_dt[, .(
          start    = min(start),
          end      = max(end),
          category = category[1L],
          color    = color[1L]
        ), by = .(chr, name, strand)]
      }

      label_dt <- unique(label_dt[, .(chr, start, end, name, category, color)], by = c("chr", "start", "end", "name"))
      setorder(label_dt, chr, start, end)

      cds_fa_cnt <- count_cds_from_fasta(cds_file)
      cds_cnt    <- if (!is.null(cds_fa_cnt)) cds_fa_cnt else count_organelle_loci(bed_dt, spans_dt, "CDS", organelle, chr_len_map)
      trna_cnt   <- count_organelle_loci(bed_dt, spans_dt, "tRNA", organelle, chr_len_map)
      rrna_cnt   <- count_organelle_loci(bed_dt, spans_dt, "rRNA", organelle, chr_len_map)

      n_cds  <- cds_cnt$total;  n_cds_uniq  <- cds_cnt$unique
      n_trna <- trna_cnt$total; n_trna_uniq <- trna_cnt$unique
      n_rrna <- rrna_cnt$total; n_rrna_uniq <- rrna_cnt$unique
    }
  }
}

# ------------------------------------------------------------------
# Compute sliding-window GC content & GC skew
# ------------------------------------------------------------------
eff_win  <- max(200L, min(gc_window, as.integer(round(total_bp / 180))))
eff_step <- max(100L, as.integer(round(eff_win / 2)))

gc_list <- list()
for (i in seq_along(seqs)) {
  chr_name <- names(seqs)[i]
  seq_str  <- toupper(as.character(seqs[[i]]))
  n        <- nchar(seq_str)
  if (n < 50L) next

  w <- min(eff_win, n)
  starts <- seq(1L, max(1L, n - w + 1L), by = eff_step)
  ends   <- pmin(n, starts + w - 1L)

  sub_seqs <- DNAStringSet(substring(seq_str, starts, ends))
  freqs    <- letterFrequency(sub_seqs, letters = c("A", "C", "G", "T"), as.prob = FALSE)
  gc_cnt   <- freqs[, "G"] + freqs[, "C"]
  tot_cnt  <- rowSums(freqs)

  gc_pct  <- ifelse(tot_cnt > 0, (gc_cnt / tot_cnt) * 100, global_gc_pct)
  gc_skew <- ifelse(gc_cnt > 0, (freqs[, "G"] - freqs[, "C"]) / gc_cnt, 0)

  gc_list[[i]] <- data.frame(
    chr     = chr_name,
    start   = starts - 1,
    end     = ends,
    gc_pct  = gc_pct,
    gc_skew = gc_skew,
    stringsAsFactors = FALSE
  )
}
gc_df <- if (length(gc_list) > 0L) do.call(rbind, gc_list) else data.frame()

# ------------------------------------------------------------------
# Optional IR detection for plastomes (single circular chromosome)
# ------------------------------------------------------------------
detect_plastome_ir_regions <- function(fa_path, chr_name, genome_len, min_len, min_id) {
  blastn_bin <- Sys.which("blastn")
  if (!nzchar(blastn_bin) || genome_len < min_len * 2L) return(NULL)

  tmp_out <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp_out), add = TRUE)

  status <- tryCatch(
    system2(
      blastn_bin,
      args = c(
        "-query", shQuote(fa_path),
        "-subject", shQuote(fa_path),
        "-strand", "minus",
        "-dust", "no",
        "-soft_masking", "false",
        "-evalue", "1e-10",
        "-outfmt", shQuote("6 qstart qend sstart send length pident bitscore"),
        "-out", shQuote(tmp_out)
      ),
      stdout = FALSE, stderr = FALSE
    ),
    error = function(e) 127L
  )

  if (status != 0L || !file.exists(tmp_out) || file.info(tmp_out)$size == 0) return(NULL)
  dt <- tryCatch(fread(tmp_out, header = FALSE, sep = "\t", showProgress = FALSE), error = function(e) data.table())
  if (nrow(dt) == 0L || ncol(dt) < 7L) return(NULL)
  setnames(dt, c("qstart", "qend", "sstart", "send", "length", "pident", "bitscore"))

  dt[, `:=`(
    q1 = pmin(qstart, qend), q2 = pmax(qstart, qend),
    s1 = pmin(sstart, send), s2 = pmax(sstart, send)
  )]
  dt <- dt[(q2 < s1 | s2 < q1) & pident >= min_id]
  if (nrow(dt) == 0L) return(NULL)

  dt[, `:=`(
    a1 = fifelse(q1 < s1, q1, s1),
    a2 = fifelse(q1 < s1, q2, s2),
    b1 = fifelse(q1 < s1, s1, q1),
    b2 = fifelse(q1 < s1, s2, q2)
  )]
  dt[, min_arm := pmin(a2 - a1 + 1, b2 - b1 + 1)]
  dt <- dt[min_arm >= min_len & (a2 - a1 + 1 + b2 - b1 + 1) < genome_len]
  if (nrow(dt) == 0L) return(NULL)

  setorder(dt, -min_arm, -bitscore, -pident)
  best <- dt[1L]

  a1 <- best$a1; a2 <- best$a2; b1 <- best$b1; b2 <- best$b2
  len_in   <- b1 - a2 - 1
  len_wrap <- (genome_len - b2) + (a1 - 1)

  rows <- list()
  if (len_wrap >= len_in) {
    if (a1 > 1) rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = 0, end = a1 - 1, region = "LSC")
    if (b2 < genome_len) rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = b2, end = genome_len, region = "LSC")
    rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = a1 - 1, end = a2, region = "IRb")
    if (len_in > 0) rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = a2, end = b1 - 1, region = "SSC")
    rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = b1 - 1, end = b2, region = "IRa")
  } else {
    if (a1 > 1) rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = 0, end = a1 - 1, region = "SSC")
    if (b2 < genome_len) rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = b2, end = genome_len, region = "SSC")
    rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = a1 - 1, end = a2, region = "IRa")
    if (len_in > 0) rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = a2, end = b1 - 1, region = "LSC")
    rows[[length(rows) + 1L]] <- data.frame(chr = chr_name, start = b1 - 1, end = b2, region = "IRb")
  }
  do.call(rbind, rows)
}

ir_df <- NULL
if (organelle %in% c("plastome", "chloroplast", "plastid", "cp") && nrow(sectors_df) == 1L) {
  ir_df <- detect_plastome_ir_regions(fasta_file, sectors_df$chr[1L], sectors_df$end[1L], ir_min_len, ir_min_id)
}

# ------------------------------------------------------------------
# Render circular genome map + legend panel
# ------------------------------------------------------------------
map_width  <- max(plot_width, 12.5)
map_height <- max(plot_height, 9.5)
out_prefix <- paste0(sample_id, "_", organelle, "_genome_map")

open_plot_device(out_prefix, plot_format, map_width, map_height, plot_dpi)

layout(matrix(c(1, 2), nrow = 1), widths = c(3.35, 1.35))
par(mar = c(0.4, 0.4, 0.4, 0.4), xpd = NA)

circlize::circos.clear()
gap_deg <- if (nrow(sectors_df) == 1L) 2 else max(1, min(3, 30 / nrow(sectors_df)))
circlize::circos.par(
  start.degree    = 90,
  gap.degree      = gap_deg,
  track.margin    = c(0.01, 0.01),
  cell.padding    = c(0, 0, 0, 0),
  points.overflow.warning = FALSE
)

circlize::circos.genomicInitialize(sectors_df, plotType = NULL)

# Track 1: Non-overlapping radial gene labels (outside)
if (nrow(label_dt) > 0L) {
  lbl_df  <- as.data.frame(label_dt[, .(chr, start, end, name)])
  lbl_col <- label_dt$color
  lbl_cex <- if (nrow(lbl_df) > 120L) 0.46 else if (nrow(lbl_df) > 80L) 0.54 else 0.62

  circlize::circos.genomicLabels(
    lbl_df,
    labels.column     = 4,
    side              = "outside",
    cex               = lbl_cex,
    col               = lbl_col,
    line_col          = "grey55",
    line_lwd          = 0.5,
    connection_height = circlize::mm_h(3.5),
    labels_height     = 0.21,
    padding           = 0.08,
    niceFacing        = TRUE,
    font              = 3
  )
}

# Track 2: Genes (+ strand outer half, - strand inner half, with kb axis drawn ON TOP)
exons_df <- if (nrow(exons_dt) > 0L) as.data.frame(exons_dt) else data.frame()
spans_df <- if (nrow(spans_dt) > 0L) as.data.frame(spans_dt) else data.frame()

circlize::circos.track(
  ylim         = c(-1.32, 1.0),
  track.height = 0.16,
  bg.border    = NA,
  panel.fun    = function(x, y) {
    chr_i <- circlize::CELL_META$sector.index
    xlim  <- circlize::CELL_META$xlim

    if (nrow(spans_df) > 0L) {
      sp_chr <- spans_df[spans_df$chr == chr_i, , drop = FALSE]
      if (nrow(sp_chr) > 0L) {
        y_mid <- ifelse(sp_chr$strand == "-", -0.45, 0.49)
        circlize::circos.segments(sp_chr$start, y_mid, sp_chr$end, y_mid, col = sp_chr$color, lwd = 0.7)
      }
    }

    if (nrow(exons_df) > 0L) {
      ex_chr <- exons_df[exons_df$chr == chr_i, , drop = FALSE]
      if (nrow(ex_chr) > 0L) {
        ybot <- ifelse(ex_chr$strand == "-", -0.82, 0.08)
        ytop <- ifelse(ex_chr$strand == "-", -0.08, 0.90)
        circlize::circos.rect(
          ex_chr$start, ybot, ex_chr$end, ytop,
          col    = ex_chr$color,
          border = ex_chr$color,
          lwd    = 0.3
        )
      }
    }

    circlize::circos.lines(xlim, c(0, 0), col = "grey30", lwd = 0.9)

    step_kb <- if (total_bp >= 400000) 50000 else if (total_bp >= 200000) 25000 else 10000
    at_pos  <- seq(0, xlim[2], by = step_kb)
    if (length(at_pos) > 1L && nrow(sectors_df) == 1L && (xlim[2] - tail(at_pos, 1L)) < step_kb * 0.35) {
      at_pos <- at_pos[-length(at_pos)]
    }

    circlize::circos.axis(
      h                 = "bottom",
      direction         = "outside",
      major.at          = at_pos,
      labels            = paste0(round(at_pos / 1000), "k"),
      labels.cex        = 0.50,
      col               = "grey35",
      labels.col        = "#111111",
      lwd               = 0.65,
      major.tick.length = 0.10,
      labels.niceFacing = TRUE
    )
  }
)

# Track 3: Sliding-window GC content (%)
if (nrow(gc_df) > 0L) {
  gc_min <- max(0, floor((min(gc_df$gc_pct, na.rm = TRUE) - 5) / 5) * 5)
  gc_max <- min(100, ceiling((max(gc_df$gc_pct, na.rm = TRUE) + 5) / 5) * 5)
  if (gc_max <= gc_min) { gc_min <- 0; gc_max <- 100 }

  circlize::circos.track(
    ylim         = c(gc_min, gc_max),
    track.height = 0.11,
    bg.col       = "#F7F7F7",
    bg.border    = "grey80",
    bg.lwd       = 0.5,
    panel.fun    = function(x, y) {
      chr_i <- circlize::CELL_META$sector.index
      xlim  <- circlize::CELL_META$xlim
      sub   <- gc_df[gc_df$chr == chr_i, , drop = FALSE]
      if (nrow(sub) > 0L) {
        xm <- (sub$start + sub$end) / 2
        circlize::circos.lines(
          xm, sub$gc_pct,
          area     = TRUE,
          baseline = global_gc_pct,
          col      = "#7A8B99",
          border   = "#3E4E5E",
          lwd      = 0.45
        )
      }
      circlize::circos.lines(xlim, c(global_gc_pct, global_gc_pct), col = "#B22222", lty = 2, lwd = 0.55)
    }
  )
}

# Track 4: Plastome LSC/IRb/SSC/IRa ring OR GC skew ring
if (!is.null(ir_df) && nrow(ir_df) > 0L) {
  circlize::circos.track(
    ylim         = c(0, 1),
    track.height = 0.085,
    bg.border    = NA,
    panel.fun    = function(x, y) {
      chr_i <- circlize::CELL_META$sector.index
      sub   <- ir_df[ir_df$chr == chr_i, , drop = FALSE]
      if (nrow(sub) > 0L) {
        r_cols <- ifelse(sub$region %in% names(ir_cols), unname(ir_cols[sub$region]), "#999999")
        circlize::circos.rect(sub$start, 0.1, sub$end, 0.9, col = r_cols, border = "white", lwd = 0.6)
        for (rg in unique(sub$region)) {
          rsub <- sub[sub$region == rg, , drop = FALSE]
          rsub$len <- rsub$end - rsub$start
          best_r <- rsub[which.max(rsub$len), , drop = FALSE]
          tot_r_len <- sum(rsub$len)
          if (best_r$len / total_bp >= 0.05) {
            circlize::circos.text(
              (best_r$start + best_r$end) / 2, 0.5,
              labels     = sprintf("%s (%.1f kb)", rg, tot_r_len / 1000),
              cex        = 0.58,
              col        = "white",
              font       = 2,
              facing     = "bending.inside",
              niceFacing = TRUE
            )
          }
        }
      }
    }
  )
} else if (nrow(gc_df) > 0L) {
  sk_lim <- max(0.25, quantile(abs(gc_df$gc_skew), 0.99, na.rm = TRUE) * 1.1)
  circlize::circos.track(
    ylim         = c(-sk_lim, sk_lim),
    track.height = 0.085,
    bg.col       = "#FAFAFA",
    bg.border    = "grey85",
    bg.lwd       = 0.5,
    panel.fun    = function(x, y) {
      chr_i <- circlize::CELL_META$sector.index
      xlim  <- circlize::CELL_META$xlim
      sub   <- gc_df[gc_df$chr == chr_i, , drop = FALSE]
      if (nrow(sub) > 0L) {
        xm <- (sub$start + sub$end) / 2
        pos_y <- pmax(0, sub$gc_skew)
        neg_y <- pmin(0, sub$gc_skew)
        circlize::circos.lines(xm, pos_y, area = TRUE, baseline = 0, col = "#2A9D8F", border = NA)
        circlize::circos.lines(xm, neg_y, area = TRUE, baseline = 0, col = "#E76F51", border = NA)
      }
      circlize::circos.lines(xlim, c(0, 0), col = "grey45", lwd = 0.45)
    }
  )
}

# Center annotation
org_label <- if (organelle == "plastome") "Plastome" else if (organelle == "mitogenome") "Mitogenome" else organelle
text(0, 0.09, labels = sample_id, cex = 1.15, font = 4, col = "#111111")
text(0, 0.01, labels = org_label, cex = 0.90, font = 2, col = "#444444")
text(0, -0.06, labels = sprintf("%s bp | GC: %.2f%%", format(total_bp, big.mark = ","), global_gc_pct),
     cex = 0.80, col = "#222222")
text(0, -0.125, labels = sprintf("%d CDS | %d tRNA | %d rRNA", n_cds, n_trna, n_rrna),
     cex = 0.74, col = "#444444")
if (n_cds != n_cds_uniq || n_trna != n_trna_uniq || n_rrna != n_rrna_uniq) {
  text(0, -0.18, labels = sprintf("(%d / %d / %d unique)", n_cds_uniq, n_trna_uniq, n_rrna_uniq),
       cex = 0.64, col = "#777777")
}

circlize::circos.clear()

# Panel 2: Clean side legend
par(mar = c(0.5, 0.1, 0.5, 0.5))
plot.new()

present_cats <- if (nrow(exons_dt) > 0L) intersect(names(cat_palette), unique(exons_dt$category)) else character(0)
if (length(present_cats) > 0L) {
  legend(
    "topleft",
    inset     = c(0.0, 0.06),
    title     = "Functional Categories",
    title.adj = 0,
    legend    = present_cats,
    fill      = unname(cat_palette[present_cats]),
    border    = NA,
    bty       = "n",
    cex       = 0.80,
    y.intersp = 1.05
  )
}

track_notes <- c(
  "Outer ring: + strand genes",
  "Inner ring: - strand genes",
  sprintf("Grey ring: GC%% (dashed = %.1f%%)", global_gc_pct)
)
if (!is.null(ir_df) && nrow(ir_df) > 0L) {
  track_notes <- c(track_notes, "Innermost: LSC / IRb / SSC / IRa")
} else {
  track_notes <- c(track_notes, "Innermost: GC skew (+teal / -coral)")
}

legend(
  "bottomleft",
  inset     = c(0.0, 0.08),
  title     = "Track Guide",
  title.adj = 0,
  legend    = track_notes,
  bty       = "n",
  cex       = 0.74,
  text.col  = "#333333",
  y.intersp = 1.15
)

dev.off()
cat(sprintf(
  "[GENOME_MAP] Saved circular map %s.%s (%s bp, %d CDS [%d uniq] | %d tRNA [%d uniq] | %d rRNA [%d uniq]).\n",
  out_prefix, plot_format, format(total_bp, big.mark = ","),
  n_cds, n_cds_uniq, n_trna, n_trna_uniq, n_rrna, n_rrna_uniq
))
