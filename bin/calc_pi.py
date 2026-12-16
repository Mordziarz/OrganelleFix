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
        description="Compute per-gene nucleotide diversity (Pi), segregating sites (S), PIS, and Watterson's theta."
    )
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--cds_files", required=True, nargs="+", help="List of CDS FASTA files")
    p.add_argument("--genetic-code", type=int, default=11, help="NCBI translation table (11=plastid, 1=plant mito)")
    p.add_argument("--min-occupancy", type=float, default=1.0, help="Min fraction of samples required per gene (0-1)")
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


def evaluate_cds(seq_str, genetic_code):
    dna = re.sub(r"[^A-Z]", "", seq_str.upper())
    if len(dna) < 6 or len(dna) % 3 != 0:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    trimmed = dna[:-3] if dna[-3:] in ("TAA", "TAG", "TGA") else dna
    if len(trimmed) < 3:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    try:
        aa = str(Seq(trimmed).translate(table=genetic_code))
    except Exception:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    if "*" in aa:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    return {"dna": trimmed, "aa": aa, "valid_codon": True, "len": len(trimmed)}


def parse_cds(fasta_path, genetic_code):
    genes = {}
    if not os.path.exists(fasta_path) or os.path.getsize(fasta_path) == 0:
        return genes

    for rec in SeqIO.parse(fasta_path, "fasta"):
        gname = normalize_name(rec.description)
        if gname == "unnamed":
            continue
        entry = evaluate_cds(str(rec.seq), genetic_code)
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


def compute_diversity_metrics(seqs):
    n = len(seqs)
    if n < 2:
        return None

    aln_len = len(seqs[0])
    if aln_len == 0:
        return None

    complete_sites = 0
    valid_sites = 0
    variable_sites = 0
    pis_sites = 0

    for pos in range(aln_len):
        col = [s[pos] for s in seqs if s[pos] in VALID_BASES]
        k = len(col)
        if k == n:
            complete_sites += 1
        if k < 2:
            continue

        valid_sites += 1
        counts = {}
        for b in col:
            counts[b] = counts.get(b, 0) + 1

        if len(counts) >= 2:
            variable_sites += 1
            if sum(1 for c in counts.values() if c >= 2) >= 2:
                pis_sites += 1

    # Pairwise nucleotide diversity (Nei & Li 1979) with pairwise deletion of gaps/N
    pair_diffs = []
    for i in range(n):
        si = seqs[i]
        for j in range(i + 1, n):
            sj = seqs[j]
            compared = 0
            diffs = 0
            for pos in range(aln_len):
                bi = si[pos]
                bj = sj[pos]
                if bi in VALID_BASES and bj in VALID_BASES:
                    compared += 1
                    if bi != bj:
                        diffs += 1
            if compared > 0:
                pair_diffs.append(diffs / compared)

    pi_val = sum(pair_diffs) / len(pair_diffs) if pair_diffs else 0.0

    # Watterson's theta per valid site
    a1 = sum(1.0 / k for k in range(1, n))
    theta_w = (variable_sites / a1) / valid_sites if (valid_sites > 0 and a1 > 0) else 0.0

    var_pct = (variable_sites / valid_sites * 100.0) if valid_sites > 0 else 0.0
    pis_pct = (pis_sites / valid_sites * 100.0) if valid_sites > 0 else 0.0

    return {
        "aligned_length_bp": aln_len,
        "complete_sites": complete_sites,
        "valid_sites": valid_sites,
        "variable_sites_S": variable_sites,
        "variable_pct": round(var_pct, 3),
        "pis_count": pis_sites,
        "pis_pct": round(pis_pct, 3),
        "pi": round(pi_val, 6),
        "theta_w": round(theta_w, 6),
    }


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

    selected_genes = []
    for gene in sorted(all_genes):
        present = [s for s in args.samples if gene in sample_data[s]]
        if len(present) >= min_required:
            selected_genes.append((gene, present))

    fieldnames = [
        "gene",
        "functional_category",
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
        "is_hotspot",
    ]

    out_tsv = f"{args.organelle}_pi_diversity.tsv"

    if not selected_genes:
        print(
            f"[WARNING] No genes met min_occupancy={min_occ} ({min_required}/{n_samples} samples) for {args.organelle}.",
            file=sys.stderr,
        )
        with open(out_tsv, "w", newline="") as fh:
            csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t").writeheader()
        sys.exit(0)

    print(
        f"[PI] {args.organelle}: computing nucleotide diversity for {len(selected_genes)} genes "
        f"(min_occupancy={min_occ}, >={min_required}/{n_samples} samples, threads={args.threads})..."
    )

    rows = []
    for gene, present in selected_genes:
        aln_map, mode = align_gene(gene, present, sample_data, args.threads)
        seqs = [aln_map[s] for s in present if s in aln_map]
        metrics = compute_diversity_metrics(seqs)
        if metrics is None:
            continue

        rows.append({
            "gene": gene,
            "functional_category": get_functional_category(gene, args.organelle),
            "n_samples": len(seqs),
            "occupancy_pct": round(len(seqs) / n_samples * 100.0, 1),
            "alignment_mode": mode,
            **metrics,
            "is_hotspot": "FALSE",
        })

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
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    hotspots = [r for r in rows if r["is_hotspot"] == "TRUE"]
    if hotspots:
        with open(f"{args.organelle}_pi_hotspots.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
            w.writeheader()
            w.writerows(hotspots)

    print(
        f"[PI] {args.organelle}: saved {len(rows)} genes to {out_tsv} "
        f"(mean Pi={mean_pi:.5f}, SD={sd_pi:.5f}, hotspot threshold={threshold:.5f}, hotspots={len(hotspots)})."
    )


if __name__ == "__main__":
    main()
