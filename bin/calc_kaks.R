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

organelle     <- parse_arg("--organelle")
samples_arg   <- parse_arg("--samples")
cds_arg       <- parse_arg("--cds_files")
reference_arg <- parse_arg("--reference", "auto")
genetic_code  <- as.integer(parse_arg("--genetic-code", "11"))
num_threads   <- max(1L, as.integer(parse_arg("--threads", "1")))

if (is.null(organelle) || is.null(samples_arg) || is.null(cds_arg)) {
  stop("Missing required arguments: --organelle, --samples, or --cds_files", call. = FALSE)
}

samples   <- trimws(unlist(strsplit(samples_arg, ",", fixed = TRUE)))
cds_files <- trimws(unlist(strsplit(cds_arg, ",", fixed = TRUE)))

if (length(samples) != length(cds_files) || length(samples) < 2L) {
  stop("Need >= 2 samples with matching CDS files.", call. = FALSE)
}

if (is.null(reference_arg) || !nzchar(reference_arg) ||
    tolower(reference_arg) %in% c("null", "auto") ||
    !(reference_arg %in% samples)) {
  ref_sample <- samples[1L]
  cat(sprintf("[KAKS] No matching reference specified; using first sample as reference: %s\n", ref_sample))
} else {
  ref_sample <- reference_arg
}

cat(sprintf("[KAKS] Organelle: %s | samples: %d | ref: %s | genetic_code: %d | threads: %d\n",
            organelle, length(samples), ref_sample, genetic_code, num_threads))

get_functional_category <- function(gene_name, organelle_type = "plastome") {
  gene <- tolower(gsub("[^a-zA-Z0-9]", "", gene_name))
  org  <- tolower(organelle_type)

  if (grepl("^rrn", gene)) return("Ribosomal RNA")
  if (grepl("^trn", gene)) return("Transfer RNA")

  if (org %in% c("chloroplast", "plastid", "cp", "plastome")) {
    if (grepl("^psa[a-z0-9]*$", gene)) return("Photosystem I")
    if (grepl("^psb[a-z0-9]*$", gene) || gene == "pbf1") return("Photosystem II")
    if (grepl("^pet[a-z0-9]*$", gene)) return("Cytochrome b6f complex")
    if (gene == "rbcl") return("Rubisco large subunit")
    if (grepl("^ndh[a-z0-9]*$", gene)) return("NADH dehydrogenase-like complex")
    if (grepl("^atp[a-z0-9]*$", gene)) return("ATP synthase")
    if (grepl("^rpo[a-z0-9]*$", gene)) return("RNA polymerase")
    if (grepl("^rps[a-z0-9]*$", gene)) return("Small ribosomal subunit")
    if (grepl("^rpl[a-z0-9]*$", gene)) return("Large ribosomal subunit")
    if (gene == "matk") return("RNA processing and splicing")
    if (gene == "clpp") return("Protein processing and degradation")
    if (gene == "accd") return("Fatty acid biosynthesis")
    if (gene == "ccsa") return("Cytochrome c biogenesis")
    if (gene == "cema") return("Envelope membrane protein")
    if (gene == "infa") return("Translation initiation")
    if (gene == "tufa") return("Translation elongation")
    if (grepl("^ycf", gene)) return("Other plastid protein")
    return("Other plastid genes")
  }

  if (org %in% c("mitochondrion", "mitochondria", "mt", "mitogenome")) {
    if (grepl("^nad[0-9]+[a-z]*$", gene)) return("Respiratory complex I")
    if (grepl("^sdh[a-z0-9]*$", gene)) return("Succinate dehydrogenase / complex II")
    if (grepl("^cob[0-9]*$", gene)) return("Cytochrome b / complex III")
    if (grepl("^cox[0-9]+$", gene)) return("Cytochrome c oxidase / complex IV")
    if (grepl("^atp[0-9]+$", gene)) return("ATP synthase")
    if (grepl("^rps[a-z0-9]*$", gene)) return("Small ribosomal subunit")
    if (grepl("^rpl[a-z0-9]*$", gene)) return("Large ribosomal subunit")
    if (gene == "matr") return("RNA processing and splicing")
    if (grepl("^ccm", gene)) return("Cytochrome c biogenesis")
    if (gene == "mttb") return("Transport membrane protein")
    return("Other mitochondrial genes")
  }

  "Other or unclassified genes"
}

normalize_name <- function(header) {
  header_clean <- gsub("^>", "", header)
  if (grepl("gene=", header_clean, ignore.case = TRUE)) {
    m <- sub(".*gene=([^\\s]+).*", "\\1", header_clean, ignore.case = TRUE)
    return(tolower(gsub("[^a-zA-Z0-9]", "", m)))
  }

  parts <- unlist(strsplit(header_clean, "[_\\s\\[\\]()]+"))
  parts <- parts[parts != ""]
  known_patterns <- c("nad", "cox", "cob", "atp", "psa", "psb", "pet", "rpo",
                      "rps", "rpl", "rrn", "trn", "ccm", "sdh", "matr", "matk",
                      "ycf", "rbcl", "accd", "cema", "ccsa", "ndh", "clpp", "mttb")
  for (p in parts) {
    p_lower <- tolower(p)
    for (kp in known_patterns) {
      if (grepl(kp, p_lower)) return(gsub("[^a-zA-Z0-9]", "", p_lower))
    }
  }
  if (length(parts) > 0L) return(tolower(gsub("[^a-zA-Z0-9]", "", parts[length(parts)])))
  "unnamed"
}

prepare_coding_seq <- function(dna_seq, code) {
  dna_seq <- toupper(gsub("[^A-Z]", "", dna_seq))
  n <- nchar(dna_seq)
  if (n < 6L || (n %% 3L != 0L)) return(NULL)

  # Strip terminal stop codon if present
  last_codon <- substr(dna_seq, n - 2L, n)
  if (last_codon %in% c("TAA", "TAG", "TGA")) {
    dna_seq <- substr(dna_seq, 1L, n - 3L)
  }
  if (nchar(dna_seq) < 3L) return(NULL)

  aa_vec <- suppressWarnings(seqinr::translate(seqinr::s2c(dna_seq), numcode = code, ambiguous = TRUE))
  if (any(aa_vec == "*")) return(NULL)

  list(dna = dna_seq, aa = paste(aa_vec, collapse = ""), len = nchar(dna_seq))
}

codon_align_pair <- function(ref_entry, qry_entry, ref_name, qry_name, threads = 1L) {
  tmp_aa  <- tempfile(fileext = ".faa")
  tmp_aln <- paste0(tmp_aa, ".aln")
  tmp_dna <- paste0(tmp_aa, ".codon.fna")
  on.exit(unlink(c(tmp_aa, tmp_aln, tmp_dna)), add = TRUE)

  writeLines(c(paste0(">", ref_name), ref_entry$aa, paste0(">", qry_name), qry_entry$aa), tmp_aa)

  status <- system2(
    "mafft",
    args = c("--auto", "--quiet", "--thread", as.character(threads), tmp_aa),
    stdout = tmp_aln,
    stderr = FALSE
  )
  if (status != 0L || !file.exists(tmp_aln) || is.na(file.info(tmp_aln)$size) \vert{}\vert{} file.info(tmp_aln)$size == 0) {
    return(NULL)
  }

  aln_aa <- tryCatch(read.fasta(tmp_aln, seqtype = "AA", as.string = TRUE, forceDNAtolower = FALSE),
                     error = function(e) NULL)
  if (is.null(aln_aa) || !(ref_name %in% names(aln_aa)) || !(qry_name %in% names(aln_aa))) {
    return(NULL)
  }

  back_translate <- function(aa_aligned, dna_str) {
    aa_chars <- strsplit(toupper(as.character(aa_aligned)), "", fixed = TRUE)[[1L]]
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
    paste(out, collapse = "")
  }

  ref_dna_aln <- back_translate(aln_aa[[ref_name]][[1L]], ref_entry$dna)
  qry_dna_aln <- back_translate(aln_aa[[qry_name]][[1L]], qry_entry$dna)
  if (is.null(ref_dna_aln) || is.null(qry_dna_aln) || nchar(ref_dna_aln) != nchar(qry_dna_aln)) {
    return(NULL)
  }

  writeLines(c(paste0(">", ref_name), ref_dna_aln, paste0(">", qry_name), qry_dna_aln), tmp_dna)
  tryCatch(read.alignment(file = tmp_dna, format = "fasta"), error = function(e) NULL)
}

# --- Load CDS per sample (choose best valid single copy per gene) ---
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

  for (seq_name in names(fa)) {
    annot  <- getAnnot(fa[[seq_name]])
    g_name <- normalize_name(annot)
    if (!nzchar(g_name) || g_name == "unnamed") next

    seq_str <- toupper(c2s(fa[[seq_name]]))
    entry   <- prepare_coding_seq(seq_str, genetic_code)
    if (is.null(entry)) {
      skipped_invalid <- skipped_invalid + 1L
      next
    }

    # Deterministically keep longest valid copy if duplicated (e.g. IR copies)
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
  category  <- get_functional_category(gene, organelle)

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

    aln_obj <- codon_align_pair(ref_entry, qry_entry, ref_sample, s, threads = num_threads)
    if (is.null(aln_obj) || length(aln_obj$nam) < 2L) {
      ka_row[[s]] <- NA_real_; ks_row[[s]] <- NA_real_; kaks_row[[s]] <- NA_real_
      next
    }

    kaks_res <- suppressWarnings(tryCatch(kaks(aln_obj), error = function(e) NULL))
    if (is.null(kaks_res) || !is.list(kaks_res) || is.null(kaks_res$ka) \vert{}\vert{} is.null(kaks_res$ks)) {
      ka_row[[s]] <- NA_real_; ks_row[[s]] <- NA_real_; kaks_row[[s]] <- NA_real_
      next
    }

    ka_val <- as.numeric(kaks_res$ka)[1L]
    ks_val <- as.numeric(kaks_res$ks)[1L]

    # seqinr::kaks uses 9.999999 as sentinel for saturated / undefined distance
    if (is.na(ka_val) || is.na(ks_val) || !is.finite(ka_val) || !is.finite(ks_val) ||
        ka_val < 0 || ks_val < 0 || ka_val >= 9.99 || ks_val >= 9.99) {
      ka_row[[s]] <- NA_real_; ks_row[[s]] <- NA_real_; kaks_row[[s]] <- NA_real_
    } else {
      ka_row[[s]]   <- round(ka_val, 5)
      ks_row[[s]]   <- round(ks_val, 5)
      kaks_row[[s]] <- if (ks_val > 0) round(ka_val / ks_val, 4) else NA_real_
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
