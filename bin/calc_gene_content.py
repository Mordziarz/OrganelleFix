#!/usr/bin/env python3
import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict
from Bio import SeqIO


def parse_arguments():
    p = argparse.ArgumentParser(
        description="Build gene copy-number and intron-count matrices from BED annotations and CDS FASTA files."
    )
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--beds", required=True, nargs="+", help="List of 6-column annotation BED files")
    p.add_argument("--cds_files", required=True, nargs="+", help="List of CDS FASTA files (fallback)")
    return p.parse_args()


def clean_gene_name(raw_name):
    name = raw_name.strip()
    if not name or name.lower() in ("unnamed", "na", "none", "."):
        return None, None
    # Remove trailing copy / exon tags like _copy1, _exon2, _1, -copy2 while preserving tRNA anticodons (trnL-UAA)
    name = re.sub(r"([_-](copy|exon|part)\d*)$", "", name, flags=re.IGNORECASE)
    name = re.sub(r"(_\d+)$", "", name)
    name = name.strip()
    if not name:
        return None, None
    key = re.sub(r"[^a-zA-Z0-9-]", "", name).lower()
    if not key:
        return None, None
    return key, name


def classify_feature(gene_key, ftype):
    ft = (ftype or "").strip().lower()
    if ft == "rrna" or gene_key.startswith("rrn"):
        return "rRNA"
    if ft == "trna" or gene_key.startswith("trn"):
        return "tRNA"
    return "CDS"


def functional_group(gene_key, feat_class, organelle):
    if feat_class == "rRNA":
        return "Ribosomal RNA"
    if feat_class == "tRNA":
        return "Transfer RNA"

    g = re.sub(r"[^a-z0-9]", "", gene_key)
    org = organelle.lower()

    if org in ("plastome", "chloroplast", "plastid", "cp"):
        if re.match(r"^(psa|psb)", g) or g == "pbf1":
            return "Photosystem I & II"
        if re.match(r"^(pet|atp)", g) or g == "rbcl":
            return "Cytochrome / ATP / Rubisco"
        if re.match(r"^ndh", g):
            return "NADH dehydrogenase"
        if re.match(r"^(rps|rpl)", g):
            return "Ribosomal proteins"
        if re.match(r"^rpo", g):
            return "RNA polymerase"
        return "Other plastid CDS"

    if re.match(r"^nad[0-9]", g):
        return "Complex I (nad)"
    if re.match(r"^(sdh|cob|cox|atp)", g):
        return "Complexes II-V"
    if re.match(r"^(rps|rpl)", g):
        return "Ribosomal proteins"
    if g.startswith("ccm"):
        return "Cytochrome c biogenesis"
    return "Other mito CDS"


def load_bed_gene_stats(bed_path, organelle):
    """Extract per-gene copy number, max exons, and max introns from 6-col BED."""
    gene_spans = defaultdict(list)    # key -> list of (chr, start, end, strand)
    exon_feats = defaultdict(list)    # key -> list of (chr, start, end, strand, ftype)
    display_votes = defaultdict(Counter)

    if os.path.exists(bed_path) and os.path.getsize(bed_path) > 0:
        with open(bed_path, "r") as fh:
            for raw_line in fh:
                if not raw_line.strip() or raw_line.startswith("#"):
                    continue
                parts = raw_line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                chrom = parts[0].strip()
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError:
                    continue
                if end < start:
                    start, end = end, start
                if end <= start:
                    continue

                key, disp = clean_gene_name(parts[3])
                if key is None:
                    continue

                ftype = parts[4].strip().lower() if len(parts) >= 5 and parts[4].strip() else "gene"
                strand = parts[5].strip() if len(parts) >= 6 and parts[5].strip() in ("+", "-") else "+"
                display_votes[key][disp] += 1

                if ftype == "gene":
                    gene_spans[key].append((chrom, start, end, strand))
                elif ftype in ("cds", "trna", "rrna", "exon"):
                    exon_feats[key].append((chrom, start, end, strand, ftype))
                else:
                    gene_spans[key].append((chrom, start, end, strand))

    max_intron_gap = 5000 if organelle.lower() == "plastome" else 15000
    all_keys = set(gene_spans.keys()) | set(exon_feats.keys())
    results = {}

    for key in all_keys:
        spans = sorted(set(gene_spans.get(key, [])))
        exons_raw = exon_feats.get(key, [])
        # Deduplicate exact exon coordinates
        exon_dedup = {}
        for ch, s, e, st, ft in exons_raw:
            ek = (ch, s, e, st)
            if ek not in exon_dedup or exon_dedup[ek] == "exon":
                exon_dedup[ek] = ft
        exons = [(ch, s, e, st, ft) for (ch, s, e, st), ft in sorted(exon_dedup.items())]

        ft_votes = [ft for _, _, _, _, ft in exons if ft in ("cds", "trna", "rrna")]
        primary_ft = Counter(ft_votes).most_common(1)[0][0] if ft_votes else "gene"
        fclass = classify_feature(key, primary_ft)

        copy_exon_counts = []
        if spans:
            # Match exons inside each annotated gene locus
            matched_exon_idx = set()
            for ch, gs, ge, gst in spans:
                ex_in = []
                for idx, (ech, es, ee, est, _) in enumerate(exons):
                    if ech != ch:
                        continue
                    ov = min(ge, ee) - max(gs, es)
                    elen = max(1, ee - es)
                    if ov > 0 and (ov / elen) >= 0.5:
                        ex_in.append(idx)
                        matched_exon_idx.add(idx)
                copy_exon_counts.append(max(1, len(ex_in)))

            # Count orphan exons outside any gene span as additional loci
            orphans = [exons[i] for i in range(len(exons)) if i not in matched_exon_idx]
            if orphans:
                by_cs = defaultdict(list)
                for ch, es, ee, est, _ in orphans:
                    by_cs[(ch, est)].append((es, ee))
                for _, ivs in by_cs.items():
                    ivs.sort()
                    cur_end = ivs[0][1]
                    cur_cnt = 1
                    for es, ee in ivs[1:]:
                        if es - cur_end <= max_intron_gap:
                            cur_end = max(cur_end, ee)
                            cur_cnt += 1
                        else:
                            copy_exon_counts.append(cur_cnt)
                            cur_end = ee
                            cur_cnt = 1
                    copy_exon_counts.append(cur_cnt)
        elif exons:
            # BED has only CDS/tRNA/rRNA rows: cluster nearby exons on same chr+strand
            by_cs = defaultdict(list)
            for ch, es, ee, est, _ in exons:
                by_cs[(ch, est)].append((es, ee))
            for _, ivs in by_cs.items():
                ivs.sort()
                cur_end = ivs[0][1]
                cur_cnt = 1
                for es, ee in ivs[1:]:
                    if es - cur_end <= max_intron_gap:
                        cur_end = max(cur_end, ee)
                        cur_cnt += 1
                    else:
                        copy_exon_counts.append(cur_cnt)
                        cur_end = ee
                        cur_cnt = 1
                copy_exon_counts.append(cur_cnt)

        copy_count = len(copy_exon_counts)
        max_exons = max(copy_exon_counts) if copy_exon_counts else 0
        max_introns = max(0, max_exons - 1)

        results[key] = {
            "copy_count": copy_count,
            "max_exons": max_exons,
            "max_introns": max_introns,
            "feature_class": fclass,
        }

    return results, display_votes


def supplement_from_cds(cds_path, results, display_votes):
    """Fallback: ensure CDS genes present in cds.fasta are not missed if BED was partial."""
    if not os.path.exists(cds_path) or os.path.getsize(cds_path) == 0:
        return
    cds_counts = Counter()
    for rec in SeqIO.parse(cds_path, "fasta"):
        m = re.search(r"gene=([^\s]+)", rec.description, re.IGNORECASE)
        raw = m.group(1) if m else rec.id
        key, disp = clean_gene_name(raw)
        if key is None:
            continue
        display_votes[key][disp] += 1
        cds_counts[key] += 1

    for key, cnt in cds_counts.items():
        if key not in results:
            results[key] = {
                "copy_count": cnt,
                "max_exons": 1,
                "max_introns": 0,
                "feature_class": classify_feature(key, "cds"),
            }


def main():
    args = parse_arguments()
    if not (len(args.samples) == len(args.beds) == len(args.cds_files)):
        print("[ERROR] Mismatched counts for --samples, --beds, and --cds_files.", file=sys.stderr)
        sys.exit(1)

    sample_stats = {}
    global_votes = defaultdict(Counter)
    global_class = defaultdict(Counter)

    for sid, bed_p, cds_p in zip(args.samples, args.beds, args.cds_files):
        res, votes = load_bed_gene_stats(bed_p, args.organelle)
        supplement_from_cds(cds_p, res, votes)
        sample_stats[sid] = res
        for k, vc in votes.items():
            global_votes[k].update(vc)
        for k, info in res.items():
            global_class[k][info["feature_class"]] += 1

    all_keys = sorted(global_class.keys())
    canon_name = {
        k: global_votes[k].most_common(1)[0][0] if global_votes[k] else k
        for k in all_keys
    }
    canon_class = {
        k: global_class[k].most_common(1)[0][0]
        for k in all_keys
    }
    canon_group = {
        k: functional_group(k, canon_class[k], args.organelle)
        for k in all_keys
    }

    # Sort genes cleanly by feature class, functional group, then name
    class_rank = {"CDS": 1, "rRNA": 2, "tRNA": 3}
    ordered_keys = sorted(
        all_keys,
        key=lambda k: (class_rank.get(canon_class[k], 9), canon_group[k], canon_name[k].lower())
    )

    long_rows = []
    copy_matrix = []
    intron_matrix = []

    for k in ordered_keys:
        gname = canon_name[k]
        fclass = canon_class[k]
        fgroup = canon_group[k]

        copy_row = {"gene": gname, "feature_class": fclass, "functional_group": fgroup}
        intron_row = {"gene": gname, "feature_class": fclass, "functional_group": fgroup}
        has_any_intron = False

        for sid in args.samples:
            info = sample_stats[sid].get(k)
            if info is None:
                cc = 0
                me = 0
                mi = 0
                st = "Absent"
            else:
                cc = info["copy_count"]
                me = info["max_exons"]
                mi = info["max_introns"]
                st = "Single-copy" if cc == 1 else "Duplicated"
                if mi > 0:
                    has_any_intron = True

            copy_row[sid] = cc
            intron_row[sid] = mi if cc > 0 else "NA"

            long_rows.append({
                "sample_id": sid,
                "gene": gname,
                "feature_class": fclass,
                "functional_group": fgroup,
                "copy_count": cc,
                "max_exons": me,
                "max_introns": mi,
                "status": st,
            })

        copy_matrix.append(copy_row)
        if has_any_intron:
            intron_matrix.append(intron_row)

    # Per-sample summary table
    summary_rows = []
    for sid in args.samples:
        st_map = sample_stats[sid]
        n_uniq = len(st_map)
        n_tot = sum(v["copy_count"] for v in st_map.values())
        n_cds = sum(1 for k, v in st_map.items() if canon_class[k] == "CDS")
        n_trna = sum(1 for k, v in st_map.items() if canon_class[k] == "tRNA")
        n_rrna = sum(1 for k, v in st_map.items() if canon_class[k] == "rRNA")
        n_dup = sum(1 for v in st_map.values() if v["copy_count"] >= 2)
        n_intr = sum(1 for v in st_map.values() if v["max_introns"] >= 1)
        n_miss = len(ordered_keys) - n_uniq

        summary_rows.append({
            "sample_id": sid,
            "unique_genes": n_uniq,
            "total_gene_copies": n_tot,
            "unique_cds": n_cds,
            "unique_trna": n_trna,
            "unique_rrna": n_rrna,
            "duplicated_genes": n_dup,
            "intron_containing_genes": n_intr,
            "absent_vs_pangenome": n_miss,
        })

    long_fields = [
        "sample_id", "gene", "feature_class", "functional_group",
        "copy_count", "max_exons", "max_introns", "status",
    ]
    mat_fields = ["gene", "feature_class", "functional_group"] + list(args.samples)
    sum_fields = [
        "sample_id", "unique_genes", "total_gene_copies",
        "unique_cds", "unique_trna", "unique_rrna",
        "duplicated_genes", "intron_containing_genes", "absent_vs_pangenome",
    ]

    with open(f"{args.organelle}_gene_content_long.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=long_fields, delimiter="\t")
        w.writeheader()
        w.writerows(long_rows)

    with open(f"{args.organelle}_gene_copy_matrix.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=mat_fields, delimiter="\t")
        w.writeheader()
        w.writerows(copy_matrix)

    with open(f"{args.organelle}_intron_matrix.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=mat_fields, delimiter="\t")
        w.writeheader()
        w.writerows(intron_matrix)

    with open(f"{args.organelle}_gene_content_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sum_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    print(
        f"[GENE_CONTENT] {args.organelle}: {len(ordered_keys)} pan-genes across {len(args.samples)} samples "
        f"({len(intron_matrix)} intron-containing genes)."
    )


if __name__ == "__main__":
    main()
