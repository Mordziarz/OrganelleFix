#!/usr/bin/env python3
import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict
from Bio import SeqIO

GENERIC_PLACEHOLDERS = {
    "unnamed", "na", "none", ".", "gene", "cds", "trna", "rrna",
    "exon", "intron", "misc_feature", "repeat_region", "source",
    "region", "regulatory", "orf", "unknown",
}

SKIP_FEATURE_TYPES = {
    "intron", "repeat_region", "misc_feature", "source", "region",
    "regulatory", "ncrna", "origin", "rep_origin",
}

RRNA_ALIASES = {
    "16s": ("rrn16", "rrn16"),
    "16srrna": ("rrn16", "rrn16"),
    "rrn16": ("rrn16", "rrn16"),
    "rrn16s": ("rrn16", "rrn16"),
    "rrs": ("rrn16", "rrn16"),
    "23s": ("rrn23", "rrn23"),
    "23srrna": ("rrn23", "rrn23"),
    "rrn23": ("rrn23", "rrn23"),
    "rrn23s": ("rrn23", "rrn23"),
    "rrl": ("rrn23", "rrn23"),
    "45s": ("rrn4.5", "rrn4.5"),
    "4.5s": ("rrn4.5", "rrn4.5"),
    "4.5srrna": ("rrn4.5", "rrn4.5"),
    "45srrna": ("rrn4.5", "rrn4.5"),
    "rrn4.5": ("rrn4.5", "rrn4.5"),
    "rrn4.5s": ("rrn4.5", "rrn4.5"),
    "rrn45": ("rrn4.5", "rrn4.5"),
    "5s": ("rrn5", "rrn5"),
    "5srrna": ("rrn5", "rrn5"),
    "rrn5": ("rrn5", "rrn5"),
    "rrn5s": ("rrn5", "rrn5"),
    "rrf": ("rrn5", "rrn5"),
    "18s": ("rrn18", "rrn18"),
    "18srrna": ("rrn18", "rrn18"),
    "rrn18": ("rrn18", "rrn18"),
    "rrn18s": ("rrn18", "rrn18"),
    "26s": ("rrn26", "rrn26"),
    "26srrna": ("rrn26", "rrn26"),
    "rrn26": ("rrn26", "rrn26"),
    "rrn26s": ("rrn26", "rrn26"),
}

AA3_TO_AA1 = {
    "ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C",
    "gln": "Q", "glu": "E", "gly": "G", "his": "H", "ile": "I",
    "leu": "L", "lys": "K", "met": "M", "fmet": "fM", "phe": "F",
    "pro": "P", "ser": "S", "thr": "T", "trp": "W", "tyr": "Y",
    "val": "V",
}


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
    if not name:
        return None, None

    # Strip gene= prefix if present
    name = re.sub(r"^gene=", "", name, flags=re.IGNORECASE).strip()
    # Remove trailing copy / exon / fragment suffixes while preserving tRNA anticodons (trnA-UGC)
    name = re.sub(r"([_-](copy|exon|part|frag)\d*)$", "", name, flags=re.IGNORECASE)
    name = re.sub(r"(_\d+)$", "", name).strip()

    low = name.lower()
    if not low or low in GENERIC_PLACEHOLDERS:
        return None, None

    # Canonicalize rRNA synonyms (16S -> rrn16, 4.5S -> rrn4.5, etc.)
    compact = re.sub(r"[^a-z0-9.]", "", low)
    if compact in RRNA_ALIASES:
        return RRNA_ALIASES[compact]

    # Canonicalize tRNA-Pro / tRNA-Ala(UGC) -> trnP / trnA-UGC
    m_trna = re.match(r"^trna[-_\s]*([a-z]{3,4})(?:[-_\s(]*([acgut]{3})\)?)?$", low)
    if m_trna:
        aa3 = m_trna.group(1)
        anticodon = m_trna.group(2)
        if aa3 in AA3_TO_AA1:
            aa1 = AA3_TO_AA1[aa3]
            if anticodon:
                ac = anticodon.upper().replace("T", "U")
                disp = f"trn{aa1}-{ac}"
            else:
                disp = f"trn{aa1}"
            return disp.lower(), disp

    # Standardize DNA anticodon T -> U in trnX-ACG style names
    m_trn = re.match(r"^(trn[a-z]{1,2})[-_\s(]+([acgut]{3})\)?$", low)
    if m_trn:
        prefix = m_trn.group(1)
        aa_part = prefix[3:]
        aa_fmt = aa_part[0].upper() + aa_part[1:] if len(aa_part) == 1 else (aa_part[0].lower() + aa_part[1:].upper())
        ac = m_trn.group(2).upper().replace("T", "U")
        disp = f"trn{aa_fmt}-{ac}"
        return disp.lower(), disp

    key = re.sub(r"[^a-zA-Z0-9.-]", "", name).lower()
    if not key or key in GENERIC_PLACEHOLDERS:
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


def merge_overlapping_spans(spans):
    """Merge overlapping or identical (chrom, start, end, strand) intervals for the same gene."""
    if not spans:
        return []
    by_cs = defaultdict(list)
    for ch, s, e, st in spans:
        by_cs[(ch, st)].append((s, e))

    merged = []
    for (ch, st), ivs in by_cs.items():
        ivs.sort()
        cur_s, cur_e = ivs[0]
        for s, e in ivs[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                merged.append((ch, cur_s, cur_e, st))
                cur_s, cur_e = s, e
        merged.append((ch, cur_s, cur_e, st))

    merged.sort()
    return merged


def cluster_exons(exons, max_intron_gap):
    """Cluster nearby exon fragments on the same (chrom, strand) into loci."""
    by_cs = defaultdict(list)
    for ch, es, ee, est, _ in exons:
        by_cs[(ch, est)].append((es, ee))

    copy_exon_counts = []
    for _, ivs in by_cs.items():
        ivs.sort()
        # First deduplicate overlapping exon rows
        dedup_ivs = []
        cur_s, cur_e = ivs[0]
        for s, e in ivs[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                dedup_ivs.append((cur_s, cur_e))
                cur_s, cur_e = s, e
        dedup_ivs.append((cur_s, cur_e))

        cur_end = dedup_ivs[0][1]
        cur_cnt = 1
        for es, ee in dedup_ivs[1:]:
            if es - cur_end <= max_intron_gap:
                cur_end = max(cur_end, ee)
                cur_cnt += 1
            else:
                copy_exon_counts.append(cur_cnt)
                cur_end = ee
                cur_cnt = 1
        copy_exon_counts.append(cur_cnt)

    return copy_exon_counts


def load_bed_gene_stats(bed_path, organelle):
    """Extract per-gene copy number, max exons, and max introns from 6-col BED."""
    gene_spans = defaultdict(list)
    exon_feats = defaultdict(list)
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

                ftype = parts[4].strip().lower() if len(parts) >= 5 and parts[4].strip() else "gene"
                if ftype in SKIP_FEATURE_TYPES:
                    continue

                key, disp = clean_gene_name(parts[3])
                if key is None:
                    continue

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
        spans = merge_overlapping_spans(gene_spans.get(key, []))
        exons_raw = exon_feats.get(key, [])

        exon_dedup = {}
        for ch, s, e, st, ft in exons_raw:
            ek = (ch, s, e, st)
            if ek not in exon_dedup or exon_dedup[ek] == "exon":
                exon_dedup[ek] = ft
        exons = [(ch, s, e, st, ft) for (ch, s, e, st), ft in sorted(exon_dedup.items())]

        ft_votes = [ft for _, _, _, _, ft in exons if ft in ("cds", "trna", "rrna")]
        primary_ft = Counter(ft_votes).most_common(1)[0][0] if ft_votes else "gene"
        fclass = classify_feature(key, primary_ft)

        # If a BED labeled split tRNA exons as 'gene' (no outer span), cluster tiny (<65 bp) same-strand pieces
        if fclass == "tRNA" and spans and not exons and all((e - s) < 65 for _, s, e, _ in spans):
            pseudo_exons = [(ch, s, e, st, "trna") for ch, s, e, st in spans]
            copy_exon_counts = cluster_exons(pseudo_exons, min(3000, max_intron_gap))
        elif spans:
            copy_exon_counts = []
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

            orphans = [exons[i] for i in range(len(exons)) if i not in matched_exon_idx]
            if orphans:
                copy_exon_counts.extend(cluster_exons(orphans, max_intron_gap))
        elif exons:
            copy_exon_counts = cluster_exons(exons, max_intron_gap)
        else:
            copy_exon_counts = []

        copy_count = len(copy_exon_counts)
        max_exons = max(copy_exon_counts) if copy_exon_counts else 0
        max_introns = max(0, max_exons - 1)

        if copy_count > 0:
            results[key] = {
                "copy_count": copy_count,
                "max_exons": max_exons,
                "max_introns": max_introns,
                "feature_class": fclass,
            }

    return results, display_votes


def supplement_from_cds(cds_path, results, display_votes):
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
