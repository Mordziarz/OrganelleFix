#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(seqinr)
  library(data.table)
  library(dplyr)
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

organelle     <- parse_arg("--organelle")
samples_arg   <- parse_arg("--samples")
cds_arg       <- parse_arg("--cds_files")
reference_arg <- parse_arg("--reference", "auto")
genetic_code  <- as.integer(parse_arg("--genetic-code", "11"))
num_threads   <- max(1L, as.integer(parse_arg("--threads", "1")))
min_codons    <- max(3L, as.integer(parse_arg("--min-codons", "10")))

if (is.null(organelle) || is.null(samples_arg) || is.null(cds_arg)) {
  stop("Missing required arguments: --organelle, --samples, or --cds_files", call. = FALSE)
}

samples   <- trimws(unlist(strsplit(samples_arg, ",", fixed = TRUE)))
cds_files <- trimws(unlist(strsplit(cds_arg, ",", fixed = TRUE)))

if (length(samples) != length(cds_files) || length(samples) < 2L) {
  stop("Need >= 2 samples with matching CDS files.", call. = FALSE)
}

if (is.null(reference_arg) || !nzchar(reference_arg) ||
    tolower(reference_arg) %in% c("null", "auto")) {
  ref_sample <- samples[1L]
  cat(sprintf("[KAKS] No reference specified; using first sample as reference: %s\n", ref_sample))
} else if (!(reference_arg %in% samples)) {
  stop(sprintf("Specified --reference '%s' not found among samples: %s",
               reference_arg, paste(samples, collapse = ", ")), call. = FALSE)
} else {
  ref_sample <- reference_arg
}

if (!(genetic_code %in% c(1L, 11L))) {
  warning("seqinr::kaks() assumes standard codon degeneracy (tables 1/11); results for genetic_code=",
          genetic_code, " should be interpreted with caution.")
}

cat(sprintf("[KAKS] Organelle: %s | samples: %d | ref: %s | genetic_code: %d | min_codons: %d\n",
            organelle, length(samples), ref_sample, genetic_code, min_codons))

normalize_name <- function(header) {
  header_clean <- gsub("^>", "", header)
  if (grepl("gene=", header_clean, ignore.case = TRUE)) {
    m <- sub(".*gene=([^[:space:];|\\]\\)]+).*", "\\1", header_clean, ignore.case = TRUE)
    return(tolower(gsub("[^a-zA-Z0-9]", "", m)))
  }

  parts <- unlist(strsplit(header_clean, "[_[:space:]\\[\\]():|;]+"))
  parts <- parts[parts != ""]

  gene_regex <- paste0(
    "^(",
    "nad[0-9a-z]{1,2}|cox[0-9]{1,2}|cob|cytb|atp[0-9a-z]{1,2}|",
    "psa[a-z0-9]{1,2}|psb[a-z0-9]{1,2}|pet[a-z0-9]{1,2}|rpo[a-z0-9]{1,2}|",
    "rps[0-9]{1,2}[a-z]?|rpl[0-9]{1,2}[a-z]?|ccm[a-z0-9]{1,3}|sdh[0-9a-z]{1,2}|",
    "ycf[0-9]{1,2}|ndh[a-z0-9]{1,2}|chl[a-z]|cys[a-z]|",
    "rbcl|accd|cema|ccsa|clpp1?|mttb|tatc|matk|matr|infa|tufa|lhba|pafi|pafii|pbf1|rtl|",
    "orf[0-9]+[a-z]?",
    ")$"
  )

  for (p in parts) {
    p_clean <- tolower(gsub("[^a-zA-Z0-9]", "", p))
    if (nzchar(p_clean) && grepl(gene_regex, p_clean)) {
      return(p_clean)
    }
  }

  for (p in rev(parts)) {
    p_clean <- tolower(gsub("[^a-zA-Z0-9]", "", p))
    if (nzchar(p_clean) && !(p_clean %in% c("cds", "plastome", "mitogenome", "gene")) &&
        !grepl("^[0-9]+$", p_clean)) {
      return(p_clean)
    }
  }
  "unnamed"
}

prepare_coding_seq <- function(dna_seq, code) {
  dna_seq <- toupper(gsub("[^A-Z]", "", dna_seq))
  n <- nchar(dna_seq)
  if (n < 6L || (n %% 3L != 0L)) return(NULL)

  last_codon <- substr(dna_seq, n - 2L, n)
  last_aa <- suppressWarnings(tryCatch(
    seqinr::translate(seqinr::s2c(last_codon), numcode = code, ambiguous = TRUE),
    error = function(e) NULL
  ))
  if (!is.null(last_aa) && identical(last_aa[1L], "*")) {
    dna_seq <- substr(dna_seq, 1L, n - 3L)
  }
  if (nchar(dna_seq) < 3L) return(NULL)

  aa_vec <- suppressWarnings(tryCatch(
    seqinr::translate(seqinr::s2c(dna_seq), numcode = code, ambiguous = TRUE),
    error = function(e) NULL
  ))
  if (is.null(aa_vec) || any(aa_vec == "*")) return(NULL)

  list(dna = dna_seq, aa = paste(aa_vec, collapse = ""), len = nchar(dna_seq))
}

codon_align_pair <- function(ref_entry, qry_entry, min_shared_codons = 10L) {
  tmp_aa  <- tempfile(fileext = ".faa")
  tmp_aln <- paste0(tmp_aa, ".aln")
  tmp_dna <- paste0(tmp_aa, ".codon.fna")
  on.exit(unlink(c(tmp_aa, tmp_aln, tmp_dna)), add = TRUE)

  writeLines(c(">REF", ref_entry$aa, ">QRY", qry_entry$aa), tmp_aa)

  status <- system2(
    "mafft",
    args = c("--auto", "--quiet", "--thread", "1", tmp_aa),
    stdout = tmp_aln,
    stderr = FALSE
  )
  if (
    status != 0L ||
    !file.exists(tmp_aln) ||
    is.na(file.info(tmp_aln)$size) ||
    file.info(tmp_aln)$size == 0
  ) {
    return(NULL)
  }

  aln_aa <- tryCatch(
    read.fasta(tmp_aln, seqtype = "AA", as.string = TRUE, forceDNAtolower = FALSE),
    error = function(e) NULL
  )
  if (is.null(aln_aa) || !("REF" %in% names(aln_aa)) || !("QRY" %in% names(aln_aa))) {
    return(NULL)
  }

  back_translate <- function(aa_aligned, dna_str) {
    aa_chars <- strsplit(toupper(as.character(aa_aligned)[1L]), "", fixed = TRUE)[[1L]]
    n_codons <- nchar(dna_str) / 3L
    if (sum(aa_chars != "-") != n_codons) return(NULL)

    codons <- substring(dna_str, seq(1L, nchar(dna_str), by = 3L), seq(3L, nchar(dna_str), by = 3L))
    out <- character(length(aa_chars))
    c_idx <- 1L
    for (k in seq_along(aa_chars)) {
      if (aa_chars[k] == "-") {
        out[k] <- "---"
      } else {
        out[k] <- codons[c_idx]
        c_idx <- c_idx + 1L
      }
    }
    out
  }

  ref_codons <- back_translate(aln_aa[["REF"]], ref_entry$dna)
  qry_codons <- back_translate(aln_aa[["QRY"]], qry_entry$dna)
  if (is.null(ref_codons) || is.null(qry_codons) || length(ref_codons) != length(qry_codons)) {
    return(NULL)
  }

  shared_codons <- sum(ref_codons != "---" & qry_codons != "---")
  if (shared_codons < min_shared_codons) {
    return(NULL)
  }

  writeLines(c(">REF", paste(ref_codons, collapse = ""), ">QRY", paste(qry_codons, collapse = "")), tmp_dna)
  tryCatch(read.alignment(file = tmp_dna, format = "fasta"), error = function(e) NULL)
}

sample_data <- list()
all_genes   <- character(0)

for (i in seq_along(samples)) {
  s_name <- samples[i]
  c_path <- cds_files[i]
  if (!file.exists(c_path) || file.info(c_path)$size == 0) {
    warning("CDS file missing or empty: ", c_path)
    sample_data[[s_name]] <- list()
    next
  }

  fa <- read.fasta(c_path, seqtype = "DNA", set.attributes = TRUE)
  genes_list <- list()
  skipped_invalid <- 0L

  for (idx in seq_along(fa)) {
    rec    <- fa[[idx]]
    annot  <- getAnnot(rec)
    g_name <- normalize_name(annot)
    if (!nzchar(g_name) || g_name == "unnamed") next

    seq_str <- toupper(c2s(rec))
    entry   <- prepare_coding_seq(seq_str, genetic_code)
    if (is.null(entry)) {
      skipped_invalid <- skipped_invalid + 1L
      next
    }

    if (is.null(genes_list[[g_name]]) || entry$len > genes_list[[g_name]]$len) {
      genes_list[[g_name]] <- entry
    }
  }

  cat(sprintf("[KAKS] Sample %s: %d valid translatable genes (%d invalid/frameshift/internal-stop CDS skipped).\n",
              s_name, length(genes_list), skipped_invalid))
  sample_data[[s_name]] <- genes_list
  all_genes <- union(all_genes, names(genes_list))
}

all_genes   <- sort(all_genes)
output_rows <- list()

for (gene in all_genes) {
  if (!nzchar(gene) || is.null(sample_data[[ref_sample]][[gene]])) next

  ref_entry <- sample_data[[ref_sample]][[gene]]
  category  <- classify_gene_category(gene, organelle, "CDS")

  ka_row   <- list(gene = gene, parameter = "Ka",    Functional_Category = category)
  ks_row   <- list(gene = gene, parameter = "Ks",    Functional_Category = category)
  kaks_row <- list(gene = gene, parameter = "Ka/Ks", Functional_Category = category)

  for (s in samples) {
    if (s == ref_sample) {
      ka_row[[s]]   <- 0.0
      ks_row[[s]]   <- 0.0
      kaks_row[[s]] <- NA_real_
      next
    }

    qry_entry <- sample_data[[s]][[gene]]
    if (is.null(qry_entry)) {
      ka_row[[s]] <- NA_real_; ks_row[[s]] <- NA_real_; kaks_row[[s]] <- NA_real_
      next
    }

    aln_obj <- codon_align_pair(ref_entry, qry_entry, min_shared_codons = min_codons)
    if (is.null(aln_obj) || length(aln_obj$nam) < 2L) {
      ka_row[[s]] <- NA_real_; ks_row[[s]] <- NA_real_; kaks_row[[s]] <- NA_real_
      next
    }

    kaks_res <- suppressWarnings(tryCatch(kaks(aln_obj), error = function(e) NULL))
    if (is.null(kaks_res) || !is.list(kaks_res) || is.null(kaks_res$ka) || is.null(kaks_res$ks)) {
      ka_row[[s]] <- NA_real_; ks_row[[s]] <- NA_real_; kaks_row[[s]] <- NA_real_
      next
    }

    ka_val <- as.numeric(kaks_res$ka)[1L]
    ks_val <- as.numeric(kaks_res$ks)[1L]

    if (is.na(ka_val) || is.na(ks_val) || !is.finite(ka_val) || !is.finite(ks_val) ||
        ka_val >= 9.99 || ks_val >= 9.99 || ka_val < -0.05 || ks_val < -0.05) {
      ka_row[[s]] <- NA_real_; ks_row[[s]] <- NA_real_; kaks_row[[s]] <- NA_real_
    } else {
      ka_val <- max(0.0, ka_val)
      ks_val <- max(0.0, ks_val)
      ka_row[[s]]   <- round(ka_val, 5)
      ks_row[[s]]   <- round(ks_val, 5)
      kaks_row[[s]] <- if (ks_val >= 1e-5) round(ka_val / ks_val, 4) else NA_real_
    }
  }

  output_rows[[length(output_rows) + 1L]] <- as.data.frame(ka_row,   stringsAsFactors = FALSE, check.names = FALSE)
  output_rows[[length(output_rows) + 1L]] <- as.data.frame(ks_row,   stringsAsFactors = FALSE, check.names = FALSE)
  output_rows[[length(output_rows) + 1L]] <- as.data.frame(kaks_row, stringsAsFactors = FALSE, check.names = FALSE)
}

out_file <- paste0(organelle, "_kaks_summary.csv")
if (length(output_rows) == 0L) {
  warning("No Ka/Ks results could be computed for ", organelle)
  empty_df <- data.frame(gene = character(), parameter = character(), Functional_Category = character(),
                         stringsAsFactors = FALSE)
  for (s in samples) empty_df[[s]] <- numeric()
  fwrite(empty_df, out_file, sep = ",", na = "NA")
} else {
  final_dt <- bind_rows(output_rows)
  fwrite(final_dt, out_file, sep = ",", na = "NA")
  cat(sprintf("[KAKS] Saved %d genes (%d rows) to %s\n", length(output_rows) / 3L, nrow(final_dt), out_file))
}
