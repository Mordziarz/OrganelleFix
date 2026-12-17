#!/usr/bin/env python3
import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from Bio import SeqIO


def parse_arguments():
    p = argparse.ArgumentParser(
        description="Compute pairwise BLASTN synteny blocks (collinear and inverted) for ribbon plots and dotplots."
    )
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--genomes", required=True, nargs="+", help="List of genome FASTA files")
    p.add_argument("--min-len", type=int, default=500, help="Minimum BLAST hit length (bp)")
    p.add_argument("--min-identity", type=float, default=80.0, help="Minimum BLAST percent identity")
    p.add_argument("--evalue", type=str, default="1e-10", help="BLASTN E-value threshold")
    p.add_argument("--threads", type=int, default=1, help="Number of CPU threads")
    return p.parse_args()


def index_genome(fasta_path):
    """Compute cumulative 0-based contig offsets so multi-contig mitogenomes plot linearly."""
    offsets = {}
    total_bp = 0
    n_contigs = 0
    primary_chr = "NA"
    max_len = -1

    for rec in SeqIO.parse(fasta_path, "fasta"):
        seq_len = len(rec.seq)
        offsets[rec.id] = total_bp
        total_bp += seq_len
        n_contigs += 1
        if seq_len > max_len:
            max_len = seq_len
            primary_chr = rec.id

    return {
        "offsets": offsets,
        "total_bp": total_bp,
        "n_contigs": n_contigs,
        "primary_chr": primary_chr,
    }


def run_pairwise_blast(query_fa, subject_fa, q_offsets, s_offsets, min_len, min_identity, evalue, threads):
    if not shutil.which("blastn"):
        print("[ERROR] blastn not found in PATH.", file=sys.stderr)
        sys.exit(1)

    with tempfile.NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as tmp:
        out_path = tmp.name

    try:
        cmd = [
            "blastn",
            "-query", query_fa,
            "-subject", subject_fa,
            "-dust", "no",
            "-soft_masking", "false",
            "-evalue", str(evalue),
            "-num_threads", str(max(1, threads)),
            "-outfmt", "6 qseqid sseqid qstart qend sstart send length pident bitscore",
            "-out", out_path,
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        hits = []
        if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            with open(out_path, "r") as fh:
                for line in fh:
                    cols = line.strip().split("\t")
                    if len(cols) < 9:
                        continue
                    qchr = cols[0].strip()
                    schr = cols[1].strip()
                    aln_len = int(cols[6])
                    pident = float(cols[7])
                    if aln_len < min_len or pident < min_identity:
                        continue

                    q_off = q_offsets.get(qchr, 0)
                    s_off = s_offsets.get(schr, 0)
                    qs = int(cols[2]) + q_off
                    qe = int(cols[3]) + q_off
                    ss = int(cols[4]) + s_off
                    se = int(cols[5]) + s_off
                    bitscore = float(cols[8])

                    orientation = "collinear" if ss <= se else "inverted"
                    hits.append({
                        "qchr": qchr,
                        "schr": schr,
                        "qstart": qs,
                        "qend": qe,
                        "sstart": ss,
                        "send": se,
                        "length": aln_len,
                        "pident": round(pident, 3),
                        "bitscore": round(bitscore, 1),
                        "orientation": orientation,
                    })

        # Sort by bitscore descending so top syntenic blocks are prioritized
        hits.sort(key=lambda h: (h["bitscore"], h["length"]), reverse=True)
        return hits
    finally:
        if os.path.exists(out_path):
            os.remove(out_path)


def merged_bp(intervals):
    if not intervals:
        return 0
    iv = sorted((min(a, b), max(a, b)) for a, b in intervals)
    total = 0
    cur_s, cur_e = iv[0]
    for s, e in iv[1:]:
        if s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    total += cur_e - cur_s + 1
    return total


def main():
    args = parse_arguments()
    if len(args.samples) != len(args.genomes):
        print("[ERROR] Number of samples does not match number of genome FASTA files.", file=sys.stderr)
        sys.exit(1)

    n = len(args.samples)
    if n < 2:
        print("[ERROR] Synteny analysis requires >= 2 samples.", file=sys.stderr)
        sys.exit(1)

    genome_info = {}
    genome_rows = []
    for idx, (sid, gpath) in enumerate(zip(args.samples, args.genomes), start=1):
        info = index_genome(gpath)
        info["path"] = gpath
        info["track_order"] = idx
        genome_info[sid] = info
        genome_rows.append({
            "sample_id": sid,
            "track_order": idx,
            "total_bp": info["total_bp"],
            "n_contigs": info["n_contigs"],
            "primary_chr": info["primary_chr"],
        })

    # Run all pairs for <= 8 genomes (full dotplot coverage); for > 8 genomes run adjacent pairs
    pairs = []
    if n <= 8:
        for i in range(n):
            for j in range(i + 1, n):
                pairs.append((i, j, j == i + 1))
    else:
        for i in range(n - 1):
            pairs.append((i, i + 1, True))

    adjacent_links = []
    pairwise_links = []
    summary_rows = []

    print(
        f"[SYNTENY] {args.organelle}: running {len(pairs)} pairwise BLASTN comparisons "
        f"(min_len={args.min_len} bp, min_id={args.min_identity}%)..."
    )

    for i, j, is_adj in pairs:
        s1 = args.samples[i]
        s2 = args.samples[j]
        g1 = genome_info[s1]
        g2 = genome_info[s2]

        hits = run_pairwise_blast(
            g1["path"],
            g2["path"],
            g1["offsets"],
            g2["offsets"],
            min_len=args.min_len,
            min_identity=args.min_identity,
            evalue=args.evalue,
            threads=args.threads,
        )

        col_iv = []
        inv_iv = []
        all_iv = []
        for h in hits:
            row = {
                "sample_1": s1,
                "sample_2": s2,
                "track_1": g1["track_order"],
                "track_2": g2["track_order"],
                "qstart": h["qstart"],
                "qend": h["qend"],
                "sstart": h["sstart"],
                "send": h["send"],
                "length": h["length"],
                "pident": h["pident"],
                "bitscore": h["bitscore"],
                "orientation": h["orientation"],
            }
            pairwise_links.append(row)
            if is_adj:
                adjacent_links.append(row)

            iv_q = (h["qstart"], h["qend"])
            all_iv.append(iv_q)
            if h["orientation"] == "collinear":
                col_iv.append(iv_q)
            else:
                inv_iv.append(iv_q)

        q_len = max(1, g1["total_bp"])
        cov_all = merged_bp(all_iv)
        cov_col = merged_bp(col_iv)
        cov_inv = merged_bp(inv_iv)
        n_col = sum(1 for h in hits if h["orientation"] == "collinear")
        n_inv = sum(1 for h in hits if h["orientation"] == "inverted")
        mean_id = round(sum(h["pident"] * h["length"] for h in hits) / sum(h["length"] for h in hits), 3) if hits else 0.0

        summary_rows.append({
            "sample_1": s1,
            "sample_2": s2,
            "is_adjacent": "TRUE" if is_adj else "FALSE",
            "sample_1_bp": g1["total_bp"],
            "sample_2_bp": g2["total_bp"],
            "n_blocks_total": len(hits),
            "n_blocks_collinear": n_col,
            "n_blocks_inverted": n_inv,
            "covered_q_bp": cov_all,
            "covered_q_pct": round(cov_all / q_len * 100.0, 2),
            "collinear_q_bp": cov_col,
            "collinear_q_pct": round(cov_col / q_len * 100.0, 2),
            "inverted_q_bp": cov_inv,
            "inverted_q_pct": round(cov_inv / q_len * 100.0, 2),
            "weighted_mean_pident": mean_id,
        })

    link_fields = [
        "sample_1", "sample_2", "track_1", "track_2",
        "qstart", "qend", "sstart", "send",
        "length", "pident", "bitscore", "orientation",
    ]
    genome_fields = ["sample_id", "track_order", "total_bp", "n_contigs", "primary_chr"]
    summary_fields = [
        "sample_1", "sample_2", "is_adjacent", "sample_1_bp", "sample_2_bp",
        "n_blocks_total", "n_blocks_collinear", "n_blocks_inverted",
        "covered_q_bp", "covered_q_pct", "collinear_q_bp", "collinear_q_pct",
        "inverted_q_bp", "inverted_q_pct", "weighted_mean_pident",
    ]

    with open(f"{args.organelle}_synteny_genomes.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=genome_fields, delimiter="\t")
        w.writeheader()
        w.writerows(genome_rows)

    with open(f"{args.organelle}_synteny_links.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=link_fields, delimiter="\t")
        w.writeheader()
        w.writerows(adjacent_links)

    with open(f"{args.organelle}_synteny_pairwise.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=link_fields, delimiter="\t")
        w.writeheader()
        w.writerows(pairwise_links)

    with open(f"{args.organelle}_synteny_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=summary_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    print(
        f"[SYNTENY] {args.organelle}: saved {len(adjacent_links)} adjacent ribbon links and "
        f"{len(pairwise_links)} total pairwise blocks."
    )


if __name__ == "__main__":
    main()
