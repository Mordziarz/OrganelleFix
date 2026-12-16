#!/usr/bin/env python3
import argparse
import csv
import math
import os
import re
import statistics
import subprocess
import sys
from Bio import SeqIO
from Bio.Seq import Seq

VALID_BASES = {"A", "C", "G", "T"}


def parse_arguments():
    p = argparse.ArgumentParser(
        description="Compute per-gene and sliding-window nucleotide diversity (Pi), S, PIS, and Watterson's theta."
    )
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--cds_files", required=True, nargs="+", help="List of CDS FASTA files")
    p.add_argument("--genetic-code", type=int, default=11, help="NCBI translation table (11=plastid, 1=plant mito)")
    p.add_argument("--min-occupancy", type=float, default=1.0, help="Min fraction of samples required per gene (0-1)")
    p.add_argument("--window-size", type=int, default=600, help="Sliding window size (bp) across concatenated CDS")
    p.add_argument("--step-size", type=int, default=200, help="Sliding window step (bp) across concatenated CDS")
    p.add_argument("--gene-window", type=int, default=90, help="Intra-gene sliding window size (bp) for density plots")
    p.add_argument("--gene-step", type=int, default=15, help="Intra-gene sliding window step (bp) for density plots")
    p.add_argument("--threads", type=int, default=1, help="Number of CPU threads for MAFFT")
    return p.parse_args()


def normalize_name(header):
    m = re.search(r"gene=([^\s]+)", header, re.IGNORECASE)
    if m:
        gene_name = m.group(1)
    else:
        parts = header.replace(">", "").split("_")
        gene_name = "unnamed"
        for p in parts:
            if len(p) >= 2 and p[0].isalpha() and p[1].islower():
                gene_name = p
                break
        if gene_name == "unnamed" and len(parts) > 1:
            gene_name = parts[1]
    cleaned = re.sub(r"[^a-zA-Z0-9]", "", gene_name).lower()
    return cleaned if cleaned else "unnamed"


def extract_genomic_start(header):
    m = re.search(r"location=\[(\d+):", header)
    return int(m.group(1)) if m else None


def get_functional_category(gene_name, organelle_type="plastome"):
    gene = re.sub(r"[^a-zA-Z0-9]", "", gene_name).lower()
    org = organelle_type.lower()

    if gene.startswith("rrn"):
        return "Ribosomal RNA"
    if gene.startswith("trn"):
        return "Transfer RNA"

    if org in ("chloroplast", "plastid", "cp", "plastome"):
        if re.match(r"^psa[a-z0-9]*$", gene):
            return "Photosystem I"
        if re.match(r"^psb[a-z0-9]*$", gene) or gene == "pbf1":
            return "Photosystem II"
        if re.match(r"^pet[a-z0-9]*$", gene):
            return "Cytochrome b6f complex"
        if gene == "rbcl":
            return "Rubisco large subunit"
        if re.match(r"^ndh[a-z0-9]*$", gene):
            return "NADH dehydrogenase-like complex"
        if re.match(r"^atp[a-z0-9]*$", gene):
            return "ATP synthase"
        if re.match(r"^rpo[a-z0-9]*$", gene):
            return "RNA polymerase"
        if re.match(r"^rps[a-z0-9]*$", gene):
            return "Small ribosomal subunit"
        if re.match(r"^rpl[a-z0-9]*$", gene):
            return "Large ribosomal subunit"
        if gene == "matk":
            return "RNA processing and splicing"
        if gene == "clpp":
            return "Protein processing and degradation"
        if gene == "accd":
            return "Fatty acid biosynthesis"
        if gene == "ccsa":
            return "Cytochrome c biogenesis"
        if gene == "cema":
            return "Envelope membrane protein"
        if gene == "infa":
            return "Translation initiation"
        if gene == "tufa":
            return "Translation elongation"
        if gene.startswith("ycf"):
            return "Other plastid protein"
        return "Other plastid genes"

    if org in ("mitochondrion", "mitochondria", "mt", "mitogenome"):
        if re.match(r"^nad[0-9]+[a-z]*$", gene):
            return "Respiratory complex I"
        if re.match(r"^sdh[a-z0-9]*$", gene):
            return "Succinate dehydrogenase / complex II"
        if re.match(r"^cob[0-9]*$", gene):
            return "Cytochrome b / complex III"
        if re.match(r"^cox[0-9]+$", gene):
            return "Cytochrome c oxidase / complex IV"
        if re.match(r"^atp[0-9]+$", gene):
            return "ATP synthase"
        if re.match(r"^rps[a-z0-9]*$", gene):
            return "Small ribosomal subunit"
        if re.match(r"^rpl[a-z0-9]*$", gene):
            return "Large ribosomal subunit"
        if gene == "matr":
            return "RNA processing and splicing"
        if gene.startswith("ccm"):
            return "Cytochrome c biogenesis"
        if gene == "mttb":
            return "Transport membrane protein"
        return "Other mitochondrial genes"

    return "Other or unclassified genes"


def evaluate_cds(seq_str, genetic_code, genomic_start=None):
    dna = re.sub(r"[^A-Z]", "", seq_str.upper())
    if len(dna) < 6 or len(dna) % 3 != 0:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna), "pos": genomic_start}

    trimmed = dna[:-3] if dna[-3:] in ("TAA", "TAG", "TGA") else dna
    if len(trimmed) < 3:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna), "pos": genomic_start}

    try:
        aa = str(Seq(trimmed).translate(table=genetic_code))
    except Exception:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna), "pos": genomic_start}

    if "*" in aa:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna), "pos": genomic_start}

    return {"dna": trimmed, "aa": aa, "valid_codon": True, "len": len(trimmed), "pos": genomic_start}


def parse_cds(fasta_path, genetic_code):
    genes = {}
    if not os.path.exists(fasta_path) or os.path.getsize(fasta_path) == 0:
        return genes

    for rec in SeqIO.parse(fasta_path, "fasta"):
        gname = normalize_name(rec.description)
        if gname == "unnamed":
            continue
        gpos = extract_genomic_start(rec.description)
        entry = evaluate_cds(str(rec.seq), genetic_code, genomic_start=gpos)
        if entry["len"] == 0:
            continue

        prev = genes.get(gname)
        if prev is None or (entry["valid_codon"], entry["len"]) > (prev["valid_codon"], prev["len"]):
            genes[gname] = entry

    return genes


def run_mafft(input_fa, output_fa, threads):
    cmd = ["mafft", "--auto", "--quiet", "--thread", str(max(1, threads)), input_fa]
    with open(output_fa, "w") as out:
        subprocess.run(cmd, stdout=out, check=True)


def back_translate(aa_aligned, dna_seq):
    codons = [dna_seq[i:i + 3] for i in range(0, len(dna_seq), 3)]
    non_gaps = sum(1 for c in aa_aligned if c != "-")
    if non_gaps != len(codons):
        return None

    out = []
    idx = 0
    for ch in aa_aligned:
        if ch == "-":
            out.append("---")
        else:
            out.append(codons[idx])
            idx += 1
    return "".join(out)


def align_gene(gene, present_samples, sample_data, threads):
    all_codon_valid = all(sample_data[s][gene]["valid_codon"] for s in present_samples)

    if all_codon_valid:
        tmp_in = f"temp_pi_{gene}.faa"
        tmp_out = f"aligned_pi_{gene}.faa"
        try:
            with open(tmp_in, "w") as fh:
                for s in present_samples:
                    fh.write(f">{s}\n{sample_data[s][gene]['aa']}\n")
            run_mafft(tmp_in, tmp_out, threads)

            aln_dna = {}
            ok = True
            for rec in SeqIO.parse(tmp_out, "fasta"):
                bt = back_translate(str(rec.seq).upper(), sample_data[rec.id][gene]["dna"])
                if bt is None:
                    ok = False
                    break
                aln_dna[rec.id] = bt

            if ok and len(aln_dna) == len(present_samples):
                return aln_dna, "codon"
        finally:
            for fp in (tmp_in, tmp_out):
                if os.path.exists(fp):
                    os.remove(fp)

    tmp_in = f"temp_pi_{gene}.fna"
    tmp_out = f"aligned_pi_{gene}.fna"
    try:
        with open(tmp_in, "w") as fh:
            for s in present_samples:
                fh.write(f">{s}\n{sample_data[s][gene]['dna']}\n")
        run_mafft(tmp_in, tmp_out, threads)
        aln_dna = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(tmp_out, "fasta")}
        return aln_dna, "nucleotide"
    finally:
        for fp in (tmp_in, tmp_out):
            if os.path.exists(fp):
                os.remove(fp)


def compute_site_arrays(seqs):
    """Precompute per-column Nei (1987) site Pi, validity, S, and PIS arrays."""
    n = len(seqs)
    aln_len = len(seqs[0]) if n > 0 else 0

    site_pi = [0.0] * aln_len
    site_valid = [0] * aln_len
    site_complete = [0] * aln_len
    site_var = [0] * aln_len
    site_pis = [0] * aln_len

    for pos in range(aln_len):
        cA = cC = cG = cT = 0
        for s in seqs:
            b = s[pos]
            if b == "A":
                cA += 1
            elif b == "C":
                cC += 1
            elif b == "G":
                cG += 1
            elif b == "T":
                cT += 1

        k = cA + cC + cG + cT
        if k == n:
            site_complete[pos] = 1
        if k < 2:
            continue

        site_valid[pos] = 1
        sum_sq = cA * cA + cC * cC + cG * cG + cT * cT
        diff_pairs_x2 = k * k - sum_sq
        site_pi[pos] = diff_pairs_x2 / (k * (k - 1))

        if diff_pairs_x2 > 0:
            site_var[pos] = 1
            ge2 = (cA >= 2) + (cC >= 2) + (cG >= 2) + (cT >= 2)
            if ge2 >= 2:
                site_pis[pos] = 1

    return site_pi, site_valid, site_complete, site_var, site_pis


def prefix_sum(arr):
    out = [0] * (len(arr) + 1)
    acc = 0
    for i, v in enumerate(arr):
        acc += v
        out[i + 1] = acc
    return out


def compute_window_stats(site_pi, site_valid, site_var, site_pis, win_size, step_size):
    """Fast O(1)-per-window sliding window metrics via prefix sums."""
    aln_len = len(site_pi)
    if aln_len == 0:
        return []

    w = max(1, min(win_size, aln_len))
    step = max(1, step_size)

    p_pi = prefix_sum(site_pi)
    p_val = prefix_sum(site_valid)
    p_var = prefix_sum(site_var)
    p_pis = prefix_sum(site_pis)

    starts = list(range(0, aln_len - w + 1, step))
    if not starts:
        starts = [0]
    elif starts[-1] + w < aln_len and (aln_len - (starts[-1] + w)) >= max(1, step // 2):
        starts.append(aln_len - w)

    windows = []
    for idx, s in enumerate(starts, start=1):
        e = s + w  # exclusive 0-based
        n_val = p_val[e] - p_val[s]
        n_var = p_var[e] - p_var[s]
        n_pis = p_pis[e] - p_pis[s]
        pi_w = (p_pi[e] - p_pi[s]) / n_val if n_val > 0 else 0.0
        windows.append({
            "window_id": idx,
            "start": s + 1,
            "end": e,
            "midpoint": round((s + 1 + e) / 2.0, 1),
            "valid_sites": n_val,
            "variable_sites_S": n_var,
            "pis_count": n_pis,
            "pi": round(pi_w, 6),
        })
    return windows


def main():
    args = parse_arguments()
    if len(args.samples) != len(args.cds_files):
        print("[ERROR] The number of samples does not match the number of CDS files!", file=sys.stderr)
        sys.exit(1)

    n_samples = len(args.samples)
    if n_samples < 2:
        print("[ERROR] Pi diversity requires >= 2 samples.", file=sys.stderr)
        sys.exit(1)

    sample_data = {}
    all_genes = set()
    for sample, cds_path in zip(args.samples, args.cds_files):
        parsed = parse_cds(cds_path, args.genetic_code)
        sample_data[sample] = parsed
        all_genes.update(parsed.keys())
        print(f"[PI] Sample {sample}: {len(parsed)} unique genes parsed from {cds_path}")

    min_occ = min(1.0, max(0.0, args.min_occupancy))
    min_required = max(2, int(math.ceil(n_samples * min_occ)))

    def gene_sort_key(g):
        for s in args.samples:
            if g in sample_data[s] and sample_data[s][g]["pos"] is not None:
                return (0, sample_data[s][g]["pos"], g)
        return (1, 0, g)

    selected_genes = []
    for gene in sorted(all_genes, key=gene_sort_key):
        present = [s for s in args.samples if gene in sample_data[s]]
        if len(present) >= min_required:
            selected_genes.append((gene, present))

    gene_fields = [
        "gene",
        "functional_category",
        "genomic_order",
        "n_samples",
        "occupancy_pct",
        "alignment_mode",
        "aligned_length_bp",
        "complete_sites",
        "valid_sites",
        "variable_sites_S",
        "variable_pct",
        "pis_count",
        "pis_pct",
        "pi",
        "theta_w",
        "supermatrix_start",
        "supermatrix_end",
        "is_hotspot",
    ]

    win_fields = [
        "window_id",
        "start",
        "end",
        "midpoint",
        "valid_sites",
        "variable_sites_S",
        "pis_count",
        "pi",
        "genes_covered",
        "is_hotspot",
    ]

    gwin_fields = [
        "gene",
        "functional_category",
        "window_id",
        "gene_start",
        "gene_end",
        "midpoint",
        "valid_sites",
        "variable_sites_S",
        "pis_count",
        "pi",
    ]

    out_tsv = f"{args.organelle}_pi_diversity.tsv"
    out_win_tsv = f"{args.organelle}_pi_sliding_window.tsv"
    out_gwin_tsv = f"{args.organelle}_pi_gene_windows.tsv"

    if not selected_genes:
        print(
            f"[WARNING] No genes met min_occupancy={min_occ} ({min_required}/{n_samples} samples) for {args.organelle}.",
            file=sys.stderr,
        )
        with open(out_tsv, "w", newline="") as fh:
            csv.DictWriter(fh, fieldnames=gene_fields, delimiter="\t").writeheader()
        with open(out_win_tsv, "w", newline="") as fh:
            csv.DictWriter(fh, fieldnames=win_fields, delimiter="\t").writeheader()
        with open(out_gwin_tsv, "w", newline="") as fh:
            csv.DictWriter(fh, fieldnames=gwin_fields, delimiter="\t").writeheader()
        sys.exit(0)

    print(
        f"[PI] {args.organelle}: computing Pi & sliding windows for {len(selected_genes)} genes "
        f"(supermatrix={args.window_size}/{args.step_size} bp, gene={args.gene_window}/{args.gene_step} bp)..."
    )

    rows = []
    gene_window_rows = []
    super_pi = []
    super_valid = []
    super_var = []
    super_pis = []
    gene_spans = []  # (start_1based, end_1based, gene_name)
    curr_pos = 1

    for order_idx, (gene, present) in enumerate(selected_genes, start=1):
        aln_map, mode = align_gene(gene, present, sample_data, args.threads)
        aln_len = len(next(iter(aln_map.values())))
        if aln_len == 0:
            continue

        present_seqs = [aln_map[s] for s in present if s in aln_map]
        site_pi, site_valid, site_complete, site_var, site_pis = compute_site_arrays(present_seqs)

        valid_cnt = sum(site_valid)
        complete_cnt = sum(site_complete)
        var_cnt = sum(site_var)
        pis_cnt = sum(site_pis)
        pi_val = (sum(site_pi) / valid_cnt) if valid_cnt > 0 else 0.0

        n_pres = len(present_seqs)
        a1 = sum(1.0 / k for k in range(1, n_pres))
        theta_w = (var_cnt / a1) / valid_cnt if (valid_cnt > 0 and a1 > 0) else 0.0
        var_pct = (var_cnt / valid_cnt * 100.0) if valid_cnt > 0 else 0.0
        pis_pct = (pis_cnt / valid_cnt * 100.0) if valid_cnt > 0 else 0.0

        fcat = get_functional_category(gene, args.organelle)
        sm_start = curr_pos
        sm_end = curr_pos + aln_len - 1
        curr_pos = sm_end + 1
        gene_spans.append((sm_start, sm_end, gene))

        super_pi.extend(site_pi)
        super_valid.extend(site_valid)
        super_var.extend(site_var)
        super_pis.extend(site_pis)

        rows.append({
            "gene": gene,
            "functional_category": fcat,
            "genomic_order": order_idx,
            "n_samples": n_pres,
            "occupancy_pct": round(n_pres / n_samples * 100.0, 1),
            "alignment_mode": mode,
            "aligned_length_bp": aln_len,
            "complete_sites": complete_cnt,
            "valid_sites": valid_cnt,
            "variable_sites_S": var_cnt,
            "variable_pct": round(var_pct, 3),
            "pis_count": pis_cnt,
            "pis_pct": round(pis_pct, 3),
            "pi": round(pi_val, 6),
            "theta_w": round(theta_w, 6),
            "supermatrix_start": sm_start,
            "supermatrix_end": sm_end,
            "is_hotspot": "FALSE",
        })

        # Intra-gene sliding windows for per-gene density plots
        g_wins = compute_window_stats(site_pi, site_valid, site_var, site_pis, args.gene_window, args.gene_step)
        for gw in g_wins:
            gene_window_rows.append({
                "gene": gene,
                "functional_category": fcat,
                "window_id": gw["window_id"],
                "gene_start": gw["start"],
                "gene_end": gw["end"],
                "midpoint": gw["midpoint"],
                "valid_sites": gw["valid_sites"],
                "variable_sites_S": gw["variable_sites_S"],
                "pis_count": gw["pis_count"],
                "pi": gw["pi"],
            })

    # Gene-level hotspot classification (Mean + 1 SD)
    pi_vals = [r["pi"] for r in rows]
    if len(pi_vals) >= 2:
        mean_pi = statistics.mean(pi_vals)
        sd_pi = statistics.stdev(pi_vals)
        threshold = mean_pi + sd_pi
        for r in rows:
            if sd_pi > 0 and r["pi"] > threshold and r["pi"] > 0:
                r["is_hotspot"] = "TRUE"
    else:
        mean_pi = pi_vals[0] if pi_vals else 0.0
        sd_pi = 0.0
        threshold = mean_pi

    rows.sort(key=lambda r: (-r["pi"], -r["pis_pct"], r["gene"]))

    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=gene_fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    hotspots = [r for r in rows if r["is_hotspot"] == "TRUE"]
    if hotspots:
        with open(f"{args.organelle}_pi_hotspots.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=gene_fields, delimiter="\t")
            w.writeheader()
            w.writerows(hotspots)

    with open(out_gwin_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=gwin_fields, delimiter="\t")
        w.writeheader()
        w.writerows(gene_window_rows)

    # Supermatrix sliding window (genomic gene order)
    sm_windows = compute_window_stats(super_pi, super_valid, super_var, super_pis, args.window_size, args.step_size)
    sm_pi_vals = [w["pi"] for w in sm_windows]
    if len(sm_pi_vals) >= 2:
        sm_mean = statistics.mean(sm_pi_vals)
        sm_sd = statistics.stdev(sm_pi_vals)
        sm_thr = sm_mean + sm_sd
    else:
        sm_mean = sm_pi_vals[0] if sm_pi_vals else 0.0
        sm_sd = 0.0
        sm_thr = sm_mean

    for w in sm_windows:
        ws, we = w["start"], w["end"]
        covered = [g for (gs, ge, g) in gene_spans if gs <= we and ge >= ws]
        w["genes_covered"] = ",".join(covered) if covered else "NA"
        w["is_hotspot"] = "TRUE" if (sm_sd > 0 and w["pi"] > sm_thr and w["pi"] > 0) else "FALSE"

    with open(out_win_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=win_fields, delimiter="\t")
        w.writeheader()
        w.writerows(sm_windows)

    print(
        f"[PI] {args.organelle}: {len(rows)} genes (mean Pi={mean_pi:.5f}, hotspots={len(hotspots)}) | "
        f"{len(sm_windows)} supermatrix windows | {len(gene_window_rows)} intra-gene windows."
    )


if __name__ == "__main__":
    main()
