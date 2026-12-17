#!/usr/bin/env python3
import argparse
import csv
import math
import os
import re
import statistics
import sys
from collections import defaultdict
from Bio import SeqIO
from Bio.Data import CodonTable

VALID_BASES = {"A", "C", "G", "T"}


def parse_arguments():
    p = argparse.ArgumentParser(
        description="Calculate ENC, GC12/GC3 (Neutrality), and PR2-bias metrics per CDS across samples."
    )
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--cds_files", required=True, nargs="+", help="List of CDS FASTA files")
    p.add_argument("--genetic-code", type=int, default=11, help="NCBI translation table (11=plastid, 1=plant mito)")
    p.add_argument("--min-len", type=int, default=300, help="Minimum CDS length (bp) for codon bias metrics")
    return p.parse_args()


def normalize_gene_name(header):
    m = re.search(r"gene=([^\s]+)", header, re.IGNORECASE)
    if m:
        gname = m.group(1)
    else:
        parts = header.replace(">", "").split("_")
        gname = "unnamed"
        for p in parts:
            if len(p) >= 2 and p[0].isalpha() and p[1].islower():
                gname = p
                break
        if gname == "unnamed" and len(parts) > 1:
            gname = parts[1]
    cleaned = re.sub(r"[^a-zA-Z0-9._-]", "", gname)
    return cleaned if cleaned else "unnamed"


def broad_functional_group(gene_name, organelle):
    g = re.sub(r"[^a-zA-Z0-9]", "", gene_name).lower()
    org = organelle.lower()

    if org in ("plastome", "chloroplast", "plastid", "cp"):
        if re.match(r"^(psa|psb|pet|atp|ndh)", g) or g in ("rbcl", "pbf1"):
            return "Photosynthesis"
        if re.match(r"^(rps|rpl|rpo)", g) or g in ("matk", "infa", "tufa"):
            return "Genetic system"
        return "Other plastid genes"

    if re.match(r"^(nad|sdh|cob|cox|atp)", g):
        return "Oxidative phosphorylation"
    if re.match(r"^(rps|rpl)", g) or g == "matr":
        return "Genetic system"
    if g.startswith("ccm"):
        return "Cytochrome c biogenesis"
    return "Other mitochondrial genes"


def build_codon_sets(genetic_code):
    table = CodonTable.unambiguous_dna_by_id[genetic_code]
    fwd = table.forward_table
    stops = set(table.stop_codons)

    aa_to_codons = defaultdict(list)
    for codon, aa in fwd.items():
        aa_to_codons[aa].append(codon)

    deg_groups = defaultdict(list)  # degeneracy k -> list of AAs
    syn_codons = set()
    for aa, codons in aa_to_codons.items():
        k = len(codons)
        deg_groups[k].append(aa)
        if k >= 2:
            syn_codons.update(codons)

    # Identify strictly 4-fold degenerate codon boxes (all 4 bases at pos 3 encode same AA)
    fourfold_codons = set()
    for b1 in "ACGT":
        for b2 in "ACGT":
            box = [b1 + b2 + b3 for b3 in "ACGT"]
            if all(c in fwd for c in box):
                aas = {fwd[c] for c in box}
                if len(aas) == 1:
                    fourfold_codons.update(box)

    return fwd, stops, aa_to_codons, deg_groups, syn_codons, fourfold_codons


def expected_enc_wright(s):
    """Wright (1990) expected ENC under purely mutational GC3s bias."""
    denom = s * s + (1.0 - s) * (1.0 - s)
    val = 2.0 + s + (29.0 / denom)
    return min(61.0, max(20.0, val))


def compute_gene_codon_bias(seq_str, fwd, stops, aa_to_codons, deg_groups, syn_codons, fourfold_codons, min_len):
    dna = re.sub(r"[^A-Z]", "", seq_str.upper())
    if len(dna) < min_len or len(dna) % 3 != 0:
        return None

    # Trim terminal stop codon if present
    if dna[-3:] in stops:
        dna = dna[:-3]
    if len(dna) < min_len:
        return None

    codons = [dna[i:i + 3] for i in range(0, len(dna), 3)]
    valid_codons = []
    for c in codons:
        if c in stops:
            # Skip genes with internal stop codons (pseudogenes / frameshifts)
            return None
        if len(c) == 3 and all(b in VALID_BASES for b in c) and c in fwd:
            valid_codons.append(c)

    n_codons = len(valid_codons)
    if n_codons * 3 < min_len:
        return None

    # Base composition by codon position
    gc_all = gc1 = gc2 = gc3 = 0
    syn_gc3 = syn_tot = 0
    ff_A = ff_T = ff_G = ff_C = 0
    codon_counts = defaultdict(int)

    for c in valid_codons:
        codon_counts[c] += 1
        b1, b2, b3 = c[0], c[1], c[2]
        if b1 in ("G", "C"):
            gc1 += 1
            gc_all += 1
        if b2 in ("G", "C"):
            gc2 += 1
            gc_all += 1
        if b3 in ("G", "C"):
            gc3 += 1
            gc_all += 1

        if c in syn_codons:
            syn_tot += 1
            if b3 in ("G", "C"):
                syn_gc3 += 1

        if c in fourfold_codons:
            if b3 == "A":
                ff_A += 1
            elif b3 == "T":
                ff_T += 1
            elif b3 == "G":
                ff_G += 1
            elif b3 == "C":
                ff_C += 1

    if syn_tot == 0:
        return None

    gc_tot_frac = gc_all / (3.0 * n_codons)
    gc1_frac = gc1 / n_codons
    gc2_frac = gc2 / n_codons
    gc3_frac = gc3 / n_codons
    gc12_frac = (gc1_frac + gc2_frac) / 2.0
    gc3s_frac = syn_gc3 / syn_tot

    # Wright (1990) ENC calculation
    fk_vals = {}
    for k in (2, 3, 4, 6):
        f_list = []
        for aa in deg_groups.get(k, []):
            cnts = [codon_counts[c] for c in aa_to_codons[aa]]
            n_aa = sum(cnts)
            if n_aa > 1:
                sum_p2 = sum((cnt / n_aa) ** 2 for cnt in cnts)
                f_aa = (n_aa * sum_p2 - 1.0) / (n_aa - 1.0)
                f_list.append(f_aa)
        if f_list:
            fk_vals[k] = sum(f_list) / len(f_list)
        else:
            fk_vals[k] = None

    # Standard Wright (1990) imputation for missing 3-fold (Ile)
    if fk_vals[3] is None or fk_vals[3] <= 0:
        if fk_vals[2] and fk_vals[4] and fk_vals[2] > 0 and fk_vals[4] > 0:
            fk_vals[3] = (fk_vals[2] + fk_vals[4]) / 2.0
        else:
            fk_vals[3] = 1.0 / 3.0

    for k in (2, 3, 4, 6):
        if fk_vals[k] is None or fk_vals[k] <= 0:
            fk_vals[k] = 1.0 / k

    enc_raw = 2.0 + (9.0 / fk_vals[2]) + (1.0 / fk_vals[3]) + (5.0 / fk_vals[4]) + (3.0 / fk_vals[6])
    enc = min(61.0, max(20.0, enc_raw))
    enc_exp = expected_enc_wright(gc3s_frac)
    enc_ratio = (enc_exp - enc) / enc_exp if enc_exp > 0 else 0.0

    a3_at3 = (ff_A / (ff_A + ff_T)) if (ff_A + ff_T) > 0 else None
    g3_gc3 = (ff_G / (ff_G + ff_C)) if (ff_G + ff_C) > 0 else None

    return {
        "cds_len_bp": n_codons * 3,
        "n_codons": n_codons,
        "gc": round(gc_tot_frac, 4),
        "gc1": round(gc1_frac, 4),
        "gc2": round(gc2_frac, 4),
        "gc12": round(gc12_frac, 4),
        "gc3": round(gc3_frac, 4),
        "gc3s": round(gc3s_frac, 4),
        "enc": round(enc, 3),
        "enc_expected": round(enc_exp, 3),
        "enc_ratio": round(enc_ratio, 4),
        "pr2_a3_at3": round(a3_at3, 4) if a3_at3 is not None else "NA",
        "pr2_g3_gc3": round(g3_gc3, 4) if g3_gc3 is not None else "NA",
        "n_fourfold_codons": ff_A + ff_T + ff_G + ff_C,
    }


def ols_slope_r2(xs, ys):
    n = len(xs)
    if n < 3:
        return "NA", "NA"
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx <= 0:
        return "NA", "NA"
    slope = sxy / sxx
    r2 = (sxy * sxy) / (sxx * syy) if syy > 0 else 0.0
    return round(slope, 4), round(r2, 4)


def main():
    args = parse_arguments()
    if len(args.samples) != len(args.cds_files):
        print("[ERROR] Number of samples does not match number of CDS files.", file=sys.stderr)
        sys.exit(1)

    fwd, stops, aa_to_codons, deg_groups, syn_codons, fourfold_codons = build_codon_sets(args.genetic_code)

    gene_fields = [
        "sample_id", "gene", "functional_group", "cds_len_bp", "n_codons",
        "gc", "gc1", "gc2", "gc12", "gc3", "gc3s",
        "enc", "enc_expected", "enc_ratio",
        "pr2_a3_at3", "pr2_g3_gc3", "n_fourfold_codons",
    ]
    summary_fields = [
        "sample_id", "n_genes_analyzed", "mean_enc", "sd_enc",
        "mean_enc_ratio", "mean_gc", "mean_gc12", "mean_gc3", "mean_gc3s",
        "neutrality_slope", "neutrality_r2",
        "mean_pr2_a3_at3", "mean_pr2_g3_gc3",
    ]

    all_rows = []
    summary_rows = []

    for sample, cds_path in zip(args.samples, args.cds_files):
        if not os.path.exists(cds_path) or os.path.getsize(cds_path) == 0:
            continue

        # Keep longest valid copy per unique gene per sample (avoid inflating stats with IR duplicates)
        best_per_gene = {}
        for rec in SeqIO.parse(cds_path, "fasta"):
            gname = normalize_gene_name(rec.description)
            if gname == "unnamed":
                continue
            metrics = compute_gene_codon_bias(
                str(rec.seq), fwd, stops, aa_to_codons, deg_groups,
                syn_codons, fourfold_codons, args.min_len
            )
            if metrics is None:
                continue
            gkey = gname.lower()
            prev = best_per_gene.get(gkey)
            if prev is None or metrics["cds_len_bp"] > prev["cds_len_bp"]:
                best_per_gene[gkey] = {
                    "sample_id": sample,
                    "gene": gname,
                    "functional_group": broad_functional_group(gname, args.organelle),
                    **metrics,
                }

        s_rows = sorted(best_per_gene.values(), key=lambda r: r["gene"].lower())
        all_rows.extend(s_rows)

        if s_rows:
            encs = [r["enc"] for r in s_rows]
            ratios = [r["enc_ratio"] for r in s_rows]
            gcs = [r["gc"] for r in s_rows]
            gc12s = [r["gc12"] for r in s_rows]
            gc3s_raw = [r["gc3"] for r in s_rows]
            gc3s_syn = [r["gc3s"] for r in s_rows]
            a3s = [r["pr2_a3_at3"] for r in s_rows if r["pr2_a3_at3"] != "NA"]
            g3s = [r["pr2_g3_gc3"] for r in s_rows if r["pr2_g3_gc3"] != "NA"]
            slope, r2 = ols_slope_r2(gc3s_raw, gc12s)

            summary_rows.append({
                "sample_id": sample,
                "n_genes_analyzed": len(s_rows),
                "mean_enc": round(statistics.mean(encs), 3),
                "sd_enc": round(statistics.stdev(encs), 3) if len(encs) >= 2 else 0.0,
                "mean_enc_ratio": round(statistics.mean(ratios), 4),
                "mean_gc": round(statistics.mean(gcs), 4),
                "mean_gc12": round(statistics.mean(gc12s), 4),
                "mean_gc3": round(statistics.mean(gc3s_raw), 4),
                "mean_gc3s": round(statistics.mean(gc3s_syn), 4),
                "neutrality_slope": slope,
                "neutrality_r2": r2,
                "mean_pr2_a3_at3": round(statistics.mean(a3s), 4) if a3s else "NA",
                "mean_pr2_g3_gc3": round(statistics.mean(g3s), 4) if g3s else "NA",
            })

    with open(f"{args.organelle}_codon_bias_per_gene.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=gene_fields, delimiter="\t")
        w.writeheader()
        w.writerows(all_rows)

    with open(f"{args.organelle}_codon_bias_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=summary_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    print(
        f"[CODON_BIAS] {args.organelle}: analyzed {len(all_rows)} CDS entries across "
        f"{len(summary_rows)} samples (min_len={args.min_len} bp)."
    )


if __name__ == "__main__":
    main()
