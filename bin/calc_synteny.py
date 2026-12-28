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
        description="Compute pairwise BLASTN synteny blocks (1-to-1 filtered ribbons/summary and full dotplots)."
    )
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--genomes", required=True, nargs="+", help="List of genome FASTA files")
    p.add_argument("--min-len", type=int, default=500, help="Minimum BLAST hit length (bp)")
    p.add_argument("--min-identity", type=float, default=80.0, help="Minimum BLAST percent identity")
    p.add_argument("--evalue", type=str, default="1e-10", help="BLASTN E-value threshold")
    p.add_argument("--max-overlap", type=float, default=0.20, help="Max overlap fraction allowed per arm in 1-to-1 synteny filtering")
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


def overlap_bp_with_set(interval, kept_intervals):
    a, b = min(interval), max(interval)
    ovs = []
    for ks, ke in kept_intervals:
        s = max(a, ks)
        e = min(b, ke)
        if s <= e:
            ovs.append((s, e))
    return merged_bp(ovs)


def filter_one_to_one_blocks(hits, q_len, s_len, max_overlap=0.20):
    """
    Greedy 1-to-1 synteny block selection (analogous to delta-filter -1).
    Prevents plastome IRb<->IRa cross-hits and dispersed repeat spaghetti from
    inflating inverted synteny in ribbon plots and summary metrics, while
    preserving genuine rearrangements (e.g., SSC inversions).
    """
    if not hits:
        return []

    q_denom = max(1, q_len)
    s_denom = max(1, s_len)

    def rank_key(h):
        q_mid = ((h["qstart"] + h["qend"]) / 2.0) / q_denom
        s_mid = ((h["sstart"] + h["send"]) / 2.0) / s_denom
        pos_diff = abs(q_mid - s_mid)
        is_col = 1.0 if h["orientation"] == "collinear" else 0.0
        # Gentle tie-break favoring collinearity (+1%) and relative positional proximity (-0.5%)
        eff_score = h["bitscore"] * (1.0 + 0.01 * is_col - 0.005 * pos_diff)
        return (eff_score, h["bitscore"], h["length"])

    ordered = sorted(hits, key=rank_key, reverse=True)
    kept = []
    kept_q = []
    kept_s = []

    for h in ordered:
        q_iv = (min(h["qstart"], h["qend"]), max(h["qstart"], h["qend"]))
        s_iv = (min(h["sstart"], h["send"]), max(h["sstart"], h["send"]))
        q_span = max(1, q_iv[1] - q_iv[0] + 1)
        s_span = max(1, s_iv[1] - s_iv[0] + 1)

        q_ov = overlap_bp_with_set(q_iv, kept_q) / q_span
        s_ov = overlap_bp_with_set(s_iv, kept_s) / s_span

        if q_ov <= max_overlap and s_ov <= max_overlap:
            kept.append(h)
            kept_q.append(q_iv)
            kept_s.append(s_iv)

    kept.sort(key=lambda h: (h["qstart"], h["qend"]))
    return kept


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
        f"(min_len={args.min_len} bp, min_id={args.min_identity}%, 1-to-1 max_overlap={args.max_overlap})..."
    )

    for i, j, is_adj in pairs:
        s1 = args.samples[i]
        s2 = args.samples[j]
        g1 = genome_info[s1]
        g2 = genome_info[s2]

        raw_hits = run_pairwise_blast(
            g1["path"],
            g2["path"],
            g1["offsets"],
            g2["offsets"],
            min_len=args.min_len,
            min_identity=args.min_identity,
            evalue=args.evalue,
            threads=args.threads,
        )

        # Keep all raw hits for pairwise dotplots (preserves IR/repeat anti-diagonals)
        for h in raw_hits:
            pairwise_links.append({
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
            })

        # Filter to 1-to-1 primary syntenic blocks for ribbons and summary statistics
        one_to_one = filter_one_to_one_blocks(
            raw_hits,
            q_len=g1["total_bp"],
            s_len=g2["total_bp"],
            max_overlap=args.max_overlap,
        )

        col_iv = []
        inv_iv = []
        all_iv = []
        for h in one_to_one:
            if is_adj:
                adjacent_links.append({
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
                })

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
        n_col = sum(1 for h in one_to_one if h["orientation"] == "collinear")
        n_inv = sum(1 for h in one_to_one if h["orientation"] == "inverted")
        tot_len_1to1 = sum(h["length"] for h in one_to_one)
        mean_id = round(sum(h["pident"] * h["length"] for h in one_to_one) / tot_len_1to1, 3) if tot_len_1to1 > 0 else 0.0

        summary_rows.append({
            "sample_1": s1,
            "sample_2": s2,
            "is_adjacent": "TRUE" if is_adj else "FALSE",
            "sample_1_bp": g1["total_bp"],
            "sample_2_bp": g2["total_bp"],
            "n_blocks_raw": len(raw_hits),
            "n_blocks_total": len(one_to_one),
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
        "n_blocks_raw", "n_blocks_total", "n_blocks_collinear", "n_blocks_inverted",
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
        f"[SYNTENY] {args.organelle}: saved {len(adjacent_links)} 1-to-1 adjacent ribbon links and "
        f"{len(pairwise_links)} total raw pairwise blocks for dotplots."
    )


if __name__ == "__main__":
    main()
