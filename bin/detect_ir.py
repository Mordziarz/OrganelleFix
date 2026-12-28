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
        description="Detect plastome LSC/IRb/SSC/IRa structure and annotate JLB/JSB/JSA/JLA boundary genes."
    )
    p.add_argument("--fasta", required=True, help="Plastome FASTA file")
    p.add_argument("--bed", default=None, help="Annotation BED file (6-column)")
    p.add_argument("--sample-id", required=True, help="Sample identifier")
    p.add_argument("--min-len", type=int, default=5000, help="Minimum inverted repeat arm length (bp)")
    p.add_argument("--min-identity", type=float, default=95.0, help="Minimum IR percent identity")
    p.add_argument("--max-gap", type=int, default=500, help="Max gap (bp) allowed when chaining split IR HSPs")
    p.add_argument("--junction-window", type=int, default=3000, help="Window (+/- bp) around each junction for plotting")
    p.add_argument("--threads", type=int, default=1, help="Unused with -subject; retained for CLI compatibility")
    return p.parse_args()


def load_bed_features(bed_path, target_chrom, is_single_contig):
    if not bed_path or not os.path.exists(bed_path) or os.path.getsize(bed_path) == 0:
        return []

    raw_rows = []
    with open(bed_path, "r") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            chrom = parts[0].strip()
            try:
                start_1 = int(parts[1]) + 1
                end_1 = int(parts[2])
            except ValueError:
                continue
            if end_1 < start_1:
                start_1, end_1 = end_1, start_1
            name = parts[3].strip()
            ftype = parts[4].strip().lower() if len(parts) >= 5 else "gene"
            strand = parts[5].strip() if len(parts) >= 6 else "+"
            if strand not in ("+", "-"):
                strand = "+"
            if not name or name.lower() == "unnamed":
                continue
            raw_rows.append({
                "chrom": chrom,
                "start": start_1,
                "end": end_1,
                "name": name,
                "ftype": ftype,
                "strand": strand,
            })

    if not raw_rows:
        return []

    chrom_rows = [r for r in raw_rows if r["chrom"] == target_chrom]
    unique_bed_chroms = {r["chrom"] for r in raw_rows}
    if chrom_rows:
        rows = chrom_rows
    elif is_single_contig and len(unique_bed_chroms) == 1:
        rows = raw_rows
    else:
        return []

    has_gene = any(r["ftype"] == "gene" for r in rows)
    if has_gene:
        gene_rows = [r for r in rows if r["ftype"] == "gene"]
        gene_keys = {(r["start"], r["end"]) for r in gene_rows}
        orphan_nc = [
            r for r in rows
            if r["ftype"] in ("rrna", "trna", "cds") and (r["start"], r["end"]) not in gene_keys
        ]
        selected = list(gene_rows)
        for o in orphan_nc:
            inside_gene = any(g["start"] <= o["start"] and o["end"] <= g["end"] for g in gene_rows)
            if not inside_gene:
                selected.append(o)
    else:
        selected = rows

    seen = set()
    dedup = []
    for r in selected:
        key = (r["name"], r["start"], r["end"], r["strand"])
        if key not in seen:
            seen.add(key)
            dedup.append(r)

    dedup.sort(key=lambda r: (r["start"], r["end"]))
    return dedup


def run_self_blast_minus(fasta_path, target_chrom):
    if not shutil.which("blastn"):
        print("[ERROR] blastn not found in PATH.", file=sys.stderr)
        sys.exit(1)

    with tempfile.NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as tmp:
        out_path = tmp.name

    try:
        cmd = [
            "blastn",
            "-query", fasta_path,
            "-subject", fasta_path,
            "-strand", "minus",
            "-dust", "no",
            "-soft_masking", "false",
            "-evalue", "1e-10",
            "-outfmt", "6 qseqid sseqid qstart qend sstart send length pident nident bitscore",
            "-out", out_path,
        ]
        res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            print(f"[ERROR] blastn failed (code {res.returncode}): {res.stderr.strip()}", file=sys.stderr)
            sys.exit(res.returncode)

        hsps = []
        if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            with open(out_path, "r") as fh:
                for line in fh:
                    cols = line.strip().split("\t")
                    if len(cols) < 10:
                        continue
                    if cols[0].strip() != target_chrom or cols[1].strip() != target_chrom:
                        continue
                    q1, q2 = sorted((int(cols[2]), int(cols[3])))
                    s1, s2 = sorted((int(cols[4]), int(cols[5])))
                    if not (q2 < s1 or s2 < q1):
                        continue
                    if q1 < s1:
                        a1, a2, b1, b2 = q1, q2, s1, s2
                    else:
                        a1, a2, b1, b2 = s1, s2, q1, q2

                    hsps.append({
                        "a1": a1,
                        "a2": a2,
                        "b1": b1,
                        "b2": b2,
                        "aln_len": int(cols[6]),
                        "pident": float(cols[7]),
                        "nident": int(cols[8]),
                        "bitscore": float(cols[9]),
                    })
        return hsps
    finally:
        if os.path.exists(out_path):
            os.remove(out_path)


def chain_minus_hsps(hsps, max_gap, min_identity):
    if not hsps:
        return []

    best_by_coord = {}
    for h in hsps:
        key = (h["a1"], h["a2"], h["b1"], h["b2"])
        if key not in best_by_coord or h["bitscore"] > best_by_coord[key]["bitscore"]:
            best_by_coord[key] = h

    cand = [h for h in best_by_coord.values() if (h["a2"] - h["a1"] + 1) >= 500]
    if not cand:
        return []

    cand.sort(key=lambda h: (h["a1"], -h["b2"], -h["bitscore"]))

    chains = []
    for h in cand:
        placed = False
        for ch in chains:
            gap_a = h["a1"] - ch["a2"] - 1
            gap_b = ch["b1"] - h["b2"] - 1
            if -50 <= gap_a <= max_gap and -50 <= gap_b <= max_gap and abs(gap_a - gap_b) <= max_gap:
                new_a1 = min(ch["a1"], h["a1"])
                new_a2 = max(ch["a2"], h["a2"])
                new_b1 = min(ch["b1"], h["b1"])
                new_b2 = max(ch["b2"], h["b2"])
                if new_a2 < new_b1:
                    span_max = max(new_a2 - new_a1 + 1, new_b2 - new_b1 + 1)
                    ov_a = max(0, ch["a2"] - h["a1"] + 1)
                    added_ident = max(0, h["nident"] - ov_a)
                    new_nident = ch["nident"] + added_ident
                    eff_id = (new_nident / span_max) * 100.0 if span_max > 0 else 0.0
                    if eff_id >= min_identity:
                        ch["a1"] = new_a1
                        ch["a2"] = new_a2
                        ch["b1"] = new_b1
                        ch["b2"] = new_b2
                        ch["nident"] = new_nident
                        ch["pident"] = min(100.0, eff_id)
                        ch["bitscore"] += h["bitscore"]
                        placed = True
                        break
        if not placed:
            chains.append(dict(h))

    return cand + chains


def detect_best_ir(fasta_path, target_chrom, genome_len, min_len, min_identity, max_gap):
    hsps = run_self_blast_minus(fasta_path, target_chrom)
    if not hsps:
        return None

    candidates = chain_minus_hsps(hsps, max_gap=max_gap, min_identity=min_identity)
    valid = []
    for c in candidates:
        len_a = c["a2"] - c["a1"] + 1
        len_b = c["b2"] - c["b1"] + 1
        if min(len_a, len_b) >= min_len and c["pident"] >= min_identity and c["a2"] < c["b1"]:
            if len_a + len_b < genome_len:
                valid.append(c)

    if not valid:
        return None

    valid.sort(
        key=lambda c: (
            min(c["a2"] - c["a1"] + 1, c["b2"] - c["b1"] + 1),
            c["bitscore"],
            c["pident"],
        ),
        reverse=True,
    )
    return valid[0]


def circular_dist_upstream(pos_end, target_pos, genome_len):
    if pos_end <= target_pos:
        return target_pos - pos_end
    return (genome_len - pos_end) + target_pos


def circular_dist_downstream(target_pos, pos_start, genome_len):
    if pos_start >= target_pos:
        return pos_start - target_pos
    return (genome_len - target_pos) + pos_start


def annotate_junction(genes, left_end, right_start, left_reg, right_reg, genome_len):
    empty = {
        "spanning": "FALSE",
        "gene": "NA",
        "left_bp": "NA",
        "right_bp": "NA",
        "left_gene": "NA",
        "left_dist": "NA",
        "right_gene": "NA",
        "right_dist": "NA",
        "annotation": "NA",
    }
    if not genes:
        return empty

    spanning_hits = []
    if right_start == left_end + 1:
        for g in genes:
            if g["start"] <= left_end and g["end"] >= right_start:
                ov_left = left_end - g["start"] + 1
                ov_right = g["end"] - right_start + 1
                spanning_hits.append((g, ov_left, ov_right))
    elif left_end == genome_len and right_start == 1:
        at_end = {g["name"]: g for g in genes if g["end"] == genome_len}
        at_start = {g["name"]: g for g in genes if g["start"] == 1}
        for name in sorted(set(at_end.keys()) & set(at_start.keys())):
            ov_left = at_end[name]["end"] - at_end[name]["start"] + 1
            ov_right = at_start[name]["end"] - at_start[name]["start"] + 1
            spanning_hits.append((at_end[name], ov_left, ov_right))

    if spanning_hits:
        spanning_hits.sort(key=lambda x: (x[1] + x[2], min(x[1], x[2])), reverse=True)
        primary_g, ov_l, ov_r = spanning_hits[0]
        ann_parts = [
            f"{g['name']} ({l_bp} bp in {left_reg} | {r_bp} bp in {right_reg})"
            for g, l_bp, r_bp in spanning_hits
        ]
        return {
            "spanning": "TRUE",
            "gene": primary_g["name"],
            "left_bp": ov_l,
            "right_bp": ov_r,
            "left_gene": primary_g["name"],
            "left_dist": 0,
            "right_gene": primary_g["name"],
            "right_dist": 0,
            "annotation": "; ".join(ann_parts),
        }

    best_left = None
    best_left_d = genome_len + 1
    best_right = None
    best_right_d = genome_len + 1

    for g in genes:
        d_l = circular_dist_upstream(g["end"], left_end, genome_len)
        if d_l < best_left_d:
            best_left_d = d_l
            best_left = g["name"]

        d_r = circular_dist_downstream(right_start, g["start"], genome_len)
        if d_r < best_right_d:
            best_right_d = d_r
            best_right = g["name"]

    l_lbl = f"{best_left} ({best_left_d} bp in {left_reg})" if best_left else "NA"
    r_lbl = f"{best_right} ({best_right_d} bp in {right_reg})" if best_right else "NA"

    return {
        "spanning": "FALSE",
        "gene": f"{best_left}/{best_right}" if (best_left and best_right) else "NA",
        "left_bp": "NA",
        "right_bp": "NA",
        "left_gene": best_left or "NA",
        "left_dist": best_left_d if best_left else "NA",
        "right_gene": best_right or "NA",
        "right_dist": best_right_d if best_right else "NA",
        "annotation": f"{l_lbl} | {r_lbl}",
    }


def collect_junction_window_genes(sample_id, genes, junction_name, left_end, right_start,
                                  left_reg, right_reg, genome_len, window_bp):
    """Extract all genes with exact signed bp coordinates relative to junction (0 = boundary)."""
    if not genes:
        return []

    cut0 = right_start - 1
    origin_merged_names = set()
    entries = []

    if left_end == genome_len and right_start == 1:
        at_end = {g["name"]: g for g in genes if g["end"] == genome_len}
        at_start = {g["name"]: g for g in genes if g["start"] == 1}
        for name in sorted(set(at_end.keys()) & set(at_start.keys())):
            origin_merged_names.add(name)
            g_l = at_end[name]
            g_r = at_start[name]
            ov_l = g_l["end"] - g_l["start"] + 1
            ov_r = g_r["end"] - g_r["start"] + 1
            entries.append({
                "sample_id": sample_id,
                "junction": junction_name,
                "left_region": left_reg,
                "right_region": right_reg,
                "gene": name,
                "ftype": g_l["ftype"],
                "strand": g_l["strand"],
                "gene_len": ov_l + ov_r,
                "rel_start": -ov_l,
                "rel_end": ov_r,
                "spanning": "TRUE",
                "left_bp": ov_l,
                "right_bp": ov_r,
                "dist_to_junction": 0,
                "side": "spanning",
                "in_window": "TRUE",
            })

    for g in genes:
        if g["name"] in origin_merged_names and (g["end"] == genome_len or g["start"] == 1):
            continue

        s0 = g["start"] - 1
        e0 = g["end"]
        mid0 = (s0 + e0) / 2.0
        delta = (mid0 - cut0) % genome_len
        if delta > genome_len / 2.0:
            delta -= genome_len
        shift = delta - (mid0 - cut0)

        rel_s = int(round((s0 - cut0) + shift))
        rel_e = int(round((e0 - cut0) + shift))
        g_len = e0 - s0

        if rel_s < 0 < rel_e:
            spanning = "TRUE"
            left_bp = -rel_s
            right_bp = rel_e
            dist = 0
            side = "spanning"
        elif rel_e <= 0:
            spanning = "FALSE"
            left_bp = "NA"
            right_bp = "NA"
            dist = -rel_e
            side = "left"
        else:
            spanning = "FALSE"
            left_bp = "NA"
            right_bp = "NA"
            dist = rel_s
            side = "right"

        in_win = (rel_e >= -window_bp) and (rel_s <= window_bp)
        entries.append({
            "sample_id": sample_id,
            "junction": junction_name,
            "left_region": left_reg,
            "right_region": right_reg,
            "gene": g["name"],
            "ftype": g["ftype"],
            "strand": g["strand"],
            "gene_len": g_len,
            "rel_start": rel_s,
            "rel_end": rel_e,
            "spanning": spanning,
            "left_bp": left_bp,
            "right_bp": right_bp,
            "dist_to_junction": dist,
            "side": side,
            "in_window": "TRUE" if in_win else "FALSE",
        })

    selected = [e for e in entries if e["in_window"] == "TRUE"]
    selected_keys = {(e["gene"], e["rel_start"], e["rel_end"]) for e in selected}

    for side_key in ("left", "right"):
        side_cands = [e for e in entries if e["side"] == side_key]
        if side_cands:
            closest = min(side_cands, key=lambda x: x["dist_to_junction"])
            ckey = (closest["gene"], closest["rel_start"], closest["rel_end"])
            if ckey not in selected_keys:
                selected.append(closest)
                selected_keys.add(ckey)

    selected.sort(key=lambda x: (x["rel_start"], x["rel_end"]))
    return selected


def write_regions_bed(bed_out_path, chrom, lsc_intervals, irb_interval, ssc_intervals, ira_interval):
    rows = []
    for s, e in lsc_intervals:
        if e >= s:
            rows.append((chrom, s - 1, e, "LSC", "region", "+"))
    rows.append((chrom, irb_interval[0] - 1, irb_interval[1], "IRb", "region", "+"))
    for s, e in ssc_intervals:
        if e >= s:
            rows.append((chrom, s - 1, e, "SSC", "region", "+"))
    rows.append((chrom, ira_interval[0] - 1, ira_interval[1], "IRa", "region", "-"))

    rows.sort(key=lambda r: (r[1], r[2]))
    with open(bed_out_path, "w") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def main():
    args = parse_arguments()
    records = list(SeqIO.parse(args.fasta, "fasta"))
    if not records:
        print(f"[ERROR] No sequences found in {args.fasta}", file=sys.stderr)
        sys.exit(1)

    rec = max(records, key=lambda r: len(r.seq))
    chrom = rec.id
    genome_len = len(rec.seq)

    genes = load_bed_features(args.bed, chrom, is_single_contig=(len(records) == 1))
    best_ir = detect_best_ir(
        args.fasta,
        target_chrom=chrom,
        genome_len=genome_len,
        min_len=args.min_len,
        min_identity=args.min_identity,
        max_gap=args.max_gap,
    )

    fieldnames = [
        "sample_id", "chromosome", "total_bp", "ir_status",
        "lsc_bp", "lsc_pct", "ssc_bp", "ssc_pct",
        "irb_bp", "irb_pct", "ira_bp", "ira_pct", "ir_identity",
        "irb_start", "irb_end", "ira_start", "ira_end",
        "jlb_pos", "jsb_pos", "jsa_pos", "jla_pos",
        "jlb_spanning", "jlb_gene", "jlb_left_bp", "jlb_right_bp",
        "jlb_left_gene", "jlb_left_dist", "jlb_right_gene", "jlb_right_dist", "jlb_annotation",
        "jsb_spanning", "jsb_gene", "jsb_left_bp", "jsb_right_bp",
        "jsb_left_gene", "jsb_left_dist", "jsb_right_gene", "jsb_right_dist", "jsb_annotation",
        "jsa_spanning", "jsa_gene", "jsa_left_bp", "jsa_right_bp",
        "jsa_left_gene", "jsa_left_dist", "jsa_right_gene", "jsa_right_dist", "jsa_annotation",
        "jla_spanning", "jla_gene", "jla_left_bp", "jla_right_bp",
        "jla_left_gene", "jla_left_dist", "jla_right_gene", "jla_right_dist", "jla_annotation",
    ]

    jgene_fields = [
        "sample_id", "junction", "left_region", "right_region",
        "gene", "ftype", "strand", "gene_len",
        "rel_start", "rel_end", "spanning", "left_bp", "right_bp",
        "dist_to_junction", "side", "in_window",
    ]

    out_tsv = f"{args.sample_id}_ir_boundaries.tsv"
    out_jgene_tsv = f"{args.sample_id}_ir_junction_genes.tsv"

    if best_ir is None:
        row = {k: "NA" for k in fieldnames}
        row.update({
            "sample_id": args.sample_id,
            "chromosome": chrom,
            "total_bp": genome_len,
            "ir_status": "No_IR_detected",
        })
        with open(out_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
            w.writeheader()
            w.writerow(row)
        with open(out_jgene_tsv, "w", newline="") as fh:
            csv.DictWriter(fh, fieldnames=jgene_fields, delimiter="\t").writeheader()
        open(f"{args.sample_id}_ir_regions.bed", "w").close()
        print(f"[IR] {args.sample_id}: No inverted repeat >= {args.min_len} bp detected (total={genome_len} bp).")
        sys.exit(0)

    a1, a2 = best_ir["a1"], best_ir["a2"]
    b1, b2 = best_ir["b1"], best_ir["b2"]

    len_in = b1 - a2 - 1
    len_wrap = (genome_len - b2) + (a1 - 1)

    wrap_intervals = []
    if b2 < genome_len:
        wrap_intervals.append((b2 + 1, genome_len))
    if a1 > 1:
        wrap_intervals.append((1, a1 - 1))
    in_intervals = [(a2 + 1, b1 - 1)] if len_in > 0 else []

    if len_wrap >= len_in:
        lsc_bp, ssc_bp = len_wrap, len_in
        lsc_intervals, ssc_intervals = wrap_intervals, in_intervals
        irb_start, irb_end = a1, a2
        ira_start, ira_end = b1, b2

        jlb_left_end = a1 - 1 if a1 > 1 else genome_len
        jlb_right_start = a1
        jsb_left_end = a2
        jsb_right_start = a2 + 1
        jsa_left_end = b1 - 1
        jsa_right_start = b1
        jla_left_end = b2
        jla_right_start = b2 + 1 if b2 < genome_len else 1
    else:
        lsc_bp, ssc_bp = len_in, len_wrap
        lsc_intervals, ssc_intervals = in_intervals, wrap_intervals
        irb_start, irb_end = b1, b2
        ira_start, ira_end = a1, a2

        jlb_left_end = b1 - 1
        jlb_right_start = b1
        jsb_left_end = b2
        jsb_right_start = b2 + 1 if b2 < genome_len else 1
        jsa_left_end = a1 - 1 if a1 > 1 else genome_len
        jsa_right_start = a1
        jla_left_end = a2
        jla_right_start = a2 + 1

    irb_bp = irb_end - irb_start + 1
    ira_bp = ira_end - ira_start + 1

    jlb = annotate_junction(genes, jlb_left_end, jlb_right_start, "LSC", "IRb", genome_len)
    jsb = annotate_junction(genes, jsb_left_end, jsb_right_start, "IRb", "SSC", genome_len)
    jsa = annotate_junction(genes, jsa_left_end, jsa_right_start, "SSC", "IRa", genome_len)
    jla = annotate_junction(genes, jla_left_end, jla_right_start, "IRa", "LSC", genome_len)

    jgene_rows = []
    for jname, le, rs, lreg, rreg in (
        ("JLB", jlb_left_end, jlb_right_start, "LSC", "IRb"),
        ("JSB", jsb_left_end, jsb_right_start, "IRb", "SSC"),
        ("JSA", jsa_left_end, jsa_right_start, "SSC", "IRa"),
        ("JLA", jla_left_end, jla_right_start, "IRa", "LSC"),
    ):
        jgene_rows.extend(
            collect_junction_window_genes(
                args.sample_id, genes, jname, le, rs, lreg, rreg, genome_len, args.junction_window
            )
        )

    row = {
        "sample_id": args.sample_id,
        "chromosome": chrom,
        "total_bp": genome_len,
        "ir_status": "IR_detected",
        "lsc_bp": lsc_bp,
        "lsc_pct": round(lsc_bp / genome_len * 100.0, 2),
        "ssc_bp": ssc_bp,
        "ssc_pct": round(ssc_bp / genome_len * 100.0, 2),
        "irb_bp": irb_bp,
        "irb_pct": round(irb_bp / genome_len * 100.0, 2),
        "ira_bp": ira_bp,
        "ira_pct": round(ira_bp / genome_len * 100.0, 2),
        "ir_identity": round(best_ir["pident"], 3),
        "irb_start": irb_start,
        "irb_end": irb_end,
        "ira_start": ira_start,
        "ira_end": ira_end,
        "jlb_pos": jlb_right_start,
        "jsb_pos": jsb_left_end,
        "jsa_pos": jsa_right_start,
        "jla_pos": jla_left_end,
    }

    for pref, jdata in (("jlb", jlb), ("jsb", jsb), ("jsa", jsa), ("jla", jla)):
        for k, v in jdata.items():
            row[f"{pref}_{k}"] = v

    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerow(row)

    with open(out_jgene_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=jgene_fields, delimiter="\t")
        w.writeheader()
        w.writerows(jgene_rows)

    write_regions_bed(
        f"{args.sample_id}_ir_regions.bed",
        chrom,
        lsc_intervals,
        (irb_start, irb_end),
        ssc_intervals,
        (ira_start, ira_end),
    )

    print(
        f"[IR] {args.sample_id}: LSC={lsc_bp} bp | IRb={irb_bp} bp | SSC={ssc_bp} bp | IRa={ira_bp} bp "
        f"(id={best_ir['pident']:.2f}%, {len(jgene_rows)} junction-window genes)"
    )


if __name__ == "__main__":
    main()
