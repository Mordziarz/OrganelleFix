#!/usr/bin/env python3
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def parse_arguments():
    p = argparse.ArgumentParser(
        description="Re-orient a circular organellar genome FASTA, BED, and CDS location metadata to match a reference."
    )
    p.add_argument("--fasta", required=True, help="Input genome FASTA")
    p.add_argument("--bed", required=True, help="Input 6-column annotation BED")
    p.add_argument("--cds", default=None, help="Input CDS FASTA (optional; updates location metadata)")
    p.add_argument("--reference", required=True, help="Reference genome FASTA")
    p.add_argument("--sample-id", required=True, help="Sample identifier")
    p.add_argument("--organelle", required=True, help="Organelle type (plastome/mitogenome)")
    p.add_argument("--anchor-len", type=int, default=5000, help="Prefix length (bp) of reference used as primary anchor")
    p.add_argument("--min-identity", type=float, default=70.0, help="Minimum BLAST identity (%) for anchor hit")
    p.add_argument("--min-hit-len", type=int, default=300, help="Minimum BLAST alignment length (bp) for anchor hit")
    p.add_argument("--out-fasta", required=True, help="Output oriented FASTA")
    p.add_argument("--out-cds", default=None, help="Output CDS FASTA with updated location coordinates")
    p.add_argument("--out-bed", required=True, help="Output oriented BED")
    p.add_argument("--out-report", required=True, help="Output orientation summary TSV")
    p.add_argument("--threads", type=int, default=1, help="Unused with -subject; retained for CLI compatibility")
    return p.parse_args()


def run_blast(query_fa, subject_fa):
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
            "-evalue", "1e-5",
            "-outfmt", "6 qstart qend sstart send length pident bitscore",
            "-out", out_path,
        ]
        res = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            print(f"[ERROR] blastn failed (code {res.returncode}): {res.stderr.strip()}", file=sys.stderr)
            sys.exit(res.returncode)

        hits = []
        if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            with open(out_path, "r") as fh:
                for line in fh:
                    cols = line.strip().split("\t")
                    if len(cols) < 7:
                        continue
                    hits.append({
                        "qstart": int(cols[0]),
                        "qend": int(cols[1]),
                        "sstart": int(cols[2]),
                        "send": int(cols[3]),
                        "length": int(cols[4]),
                        "pident": float(cols[5]),
                        "bitscore": float(cols[6]),
                    })
        return hits
    finally:
        if os.path.exists(out_path):
            os.remove(out_path)


def find_orientation(query_seq, ref_seq, anchor_len, min_identity, min_hit_len):
    """Find strand and 0-based left-rotation shift aligning query_seq to ref_seq origin."""
    L = len(query_seq)
    if str(query_seq).upper() == str(ref_seq).upper():
        return {
            "status": "identical_to_reference",
            "reverse_complement": False,
            "shift_bp": 0,
            "anchor_mode": "exact",
            "hit_len": L,
            "hit_pident": 100.0,
            "ref_qstart": 1,
        }

    with tempfile.TemporaryDirectory() as tmpdir:
        q2_fa = os.path.join(tmpdir, "query_2x.fasta")
        anc_fa = os.path.join(tmpdir, "ref_anchor.fasta")
        full_fa = os.path.join(tmpdir, "ref_full.fasta")

        with open(q2_fa, "w") as fh:
            fh.write(f">query_2x\n{str(query_seq).upper()}{str(query_seq).upper()}\n")

        anc_n = min(len(ref_seq), max(500, anchor_len))
        with open(anc_fa, "w") as fh:
            fh.write(f">ref_anchor\n{str(ref_seq[:anc_n]).upper()}\n")

        # 1. Primary pass: align reference prefix (origin anchor) against doubled circular query
        hits = run_blast(anc_fa, q2_fa)
        valid = [h for h in hits if h["length"] >= min_hit_len and h["pident"] >= min_identity]
        anchor_mode = "origin_prefix"

        if valid:
            valid.sort(key=lambda h: (-h["bitscore"], h["qstart"]))
            top_score = valid[0]["bitscore"]
            near_top = [h for h in valid if h["bitscore"] >= top_score * 0.75]
            best = min(near_top, key=lambda h: (h["qstart"], -h["bitscore"]))
        else:
            # 2. Fallback pass: full reference vs doubled query (filter strong blocks before qstart tie-break)
            with open(full_fa, "w") as fh:
                fh.write(f">ref_full\n{str(ref_seq).upper()}\n")
            hits = run_blast(full_fa, q2_fa)
            valid = [h for h in hits if h["length"] >= min_hit_len and h["pident"] >= min_identity]
            anchor_mode = "full_genome_fallback"

            if not valid:
                return {
                    "status": "no_anchor_hit",
                    "reverse_complement": False,
                    "shift_bp": 0,
                    "anchor_mode": "none",
                    "hit_len": 0,
                    "hit_pident": 0.0,
                    "ref_qstart": "NA",
                }

            top_score = max(h["bitscore"] for h in valid)
            near_top = [h for h in valid if h["bitscore"] >= top_score * 0.75]
            best = min(near_top, key=lambda h: (h["qstart"], -h["bitscore"]))

        rev_comp = best["sstart"] > best["send"]
        if not rev_comp:
            orig_0 = (best["sstart"] - 1) - (best["qstart"] - 1)
            shift = orig_0 % L
        else:
            i0 = (best["sstart"] - 1) % L
            rc_idx = L - 1 - i0
            shift = (rc_idx - (best["qstart"] - 1)) % L

        status = "unchanged" if (not rev_comp and shift == 0) else "reoriented"
        return {
            "status": status,
            "reverse_complement": rev_comp,
            "shift_bp": shift,
            "anchor_mode": anchor_mode,
            "hit_len": best["length"],
            "hit_pident": round(best["pident"], 2),
            "ref_qstart": best["qstart"],
        }


def transform_bed(in_bed, out_bed, target_chrom, genome_len, rev_comp, shift):
    if not os.path.exists(in_bed) or os.path.getsize(in_bed) == 0:
        open(out_bed, "w").close()
        return 0

    out_rows = []
    split_count = 0

    with open(in_bed, "r") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue

            chrom = parts[0].strip()
            try:
                s = int(parts[1])
                e = int(parts[2])
            except ValueError:
                continue
            if e < s:
                s, e = e, s
            s = max(0, min(genome_len, s))
            e = max(0, min(genome_len, e))
            if e <= s:
                continue

            rest = parts[3:]

            if chrom != target_chrom:
                out_rows.append((chrom, s, e, rest))
                continue

            if rev_comp:
                s, e = genome_len - e, genome_len - s
                if len(rest) >= 3:
                    st = rest[2].strip()
                    if st == "+":
                        rest[2] = "-"
                    elif st == "-":
                        rest[2] = "+"

            w = e - s
            if shift == 0 or w >= genome_len:
                out_rows.append((chrom, s, e, rest))
            else:
                ns = (s - shift) % genome_len
                ne = ns + w
                if ne <= genome_len:
                    out_rows.append((chrom, ns, ne, rest))
                else:
                    split_count += 1
                    out_rows.append((chrom, ns, genome_len, list(rest)))
                    if ne - genome_len > 0:
                        out_rows.append((chrom, 0, ne - genome_len, list(rest)))

    out_rows.sort(key=lambda r: (r[0], r[1], r[2]))
    with open(out_bed, "w") as out:
        for chrom, s, e, rest in out_rows:
            out.write("\t".join([chrom, str(s), str(e)] + rest) + "\n")

    return split_count


def transform_cds_locations(in_cds, out_cds, genome_len, rev_comp, shift):
    if not in_cds or not out_cds:
        return
    if not os.path.exists(in_cds) or os.path.getsize(in_cds) == 0:
        open(out_cds, "w").close()
        return

    if not rev_comp and shift == 0:
        shutil.copyfile(in_cds, out_cds)
        return

    loc_re = re.compile(r"location=\[(\d+):(\d+)\]")
    updated = []
    for rec in SeqIO.parse(in_cds, "fasta"):
        desc = rec.description
        m = loc_re.search(desc)
        if m:
            s = max(0, min(genome_len, int(m.group(1))))
            e = max(0, min(genome_len, int(m.group(2))))
            if e < s:
                s, e = e, s
            if rev_comp:
                s, e = genome_len - e, genome_len - s
            w = e - s
            ns = (s - shift) % genome_len if shift > 0 else s
            ne = min(genome_len, ns + w)
            desc = loc_re.sub(f"location=[{ns}:{ne}]", desc, count=1)
        rec.description = desc
        updated.append(rec)

    SeqIO.write(updated, out_cds, "fasta")


def write_report(report_path, row):
    fieldnames = [
        "sample_id", "organelle", "chromosome", "genome_bp",
        "status", "reverse_complement", "shift_bp",
        "anchor_mode", "ref_qstart", "hit_len", "hit_pident", "split_bed_features",
    ]
    with open(report_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerow(row)


def main():
    args = parse_arguments()

    q_recs = list(SeqIO.parse(args.fasta, "fasta"))
    r_recs = list(SeqIO.parse(args.reference, "fasta"))
    if not q_recs or not r_recs:
        print("[ERROR] Empty query or reference FASTA.", file=sys.stderr)
        sys.exit(1)

    if len(q_recs) > 1:
        shutil.copyfile(args.fasta, args.out_fasta)
        if os.path.exists(args.bed):
            shutil.copyfile(args.bed, args.out_bed)
        else:
            open(args.out_bed, "w").close()
        if args.cds and args.out_cds:
            if os.path.exists(args.cds):
                shutil.copyfile(args.cds, args.out_cds)
            else:
                open(args.out_cds, "w").close()
        write_report(args.out_report, {
            "sample_id": args.sample_id,
            "organelle": args.organelle,
            "chromosome": f"{len(q_recs)}_contigs",
            "genome_bp": sum(len(r.seq) for r in q_recs),
            "status": "multi_contig_skipped",
            "reverse_complement": False,
            "shift_bp": 0,
            "anchor_mode": "none",
            "ref_qstart": "NA",
            "hit_len": 0,
            "hit_pident": 0.0,
            "split_bed_features": 0,
        })
        print(f"[ORIENT] {args.sample_id} ({args.organelle}): multi-contig ({len(q_recs)}), skipped rotation.")
        sys.exit(0)

    q_rec = q_recs[0]
    r_rec = max(r_recs, key=lambda r: len(r.seq))
    q_seq = q_rec.seq.upper()
    L = len(q_seq)

    res = find_orientation(
        query_seq=q_seq,
        ref_seq=r_rec.seq.upper(),
        anchor_len=args.anchor_len,
        min_identity=args.min_identity,
        min_hit_len=args.min_hit_len,
    )

    rev_comp = res["reverse_complement"]
    shift = res["shift_bp"]

    new_seq = q_seq.reverse_complement() if rev_comp else q_seq
    if shift > 0:
        new_seq = new_seq[shift:] + new_seq[:shift]

    out_rec = SeqRecord(new_seq, id=q_rec.id, name=q_rec.name, description=q_rec.description)
    SeqIO.write([out_rec], args.out_fasta, "fasta")

    split_cnt = transform_bed(args.bed, args.out_bed, q_rec.id, L, rev_comp, shift)
    transform_cds_locations(args.cds, args.out_cds, L, rev_comp, shift)

    write_report(args.out_report, {
        "sample_id": args.sample_id,
        "organelle": args.organelle,
        "chromosome": q_rec.id,
        "genome_bp": L,
        "status": res["status"],
        "reverse_complement": rev_comp,
        "shift_bp": shift,
        "anchor_mode": res["anchor_mode"],
        "ref_qstart": res["ref_qstart"],
        "hit_len": res["hit_len"],
        "hit_pident": res["hit_pident"],
        "split_bed_features": split_cnt,
    })

    print(
        f"[ORIENT] {args.sample_id} ({args.organelle}): status={res['status']}, "
        f"revcomp={rev_comp}, shift={shift} bp, anchor={res['anchor_mode']}, split_bed={split_cnt}"
    )


if __name__ == "__main__":
    main()
