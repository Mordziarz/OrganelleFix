#!/usr/bin/env python3
import argparse
import os
import re
import shutil
import sys
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def sanitize_name(name):
    if not name:
        return "unnamed"
    cleaned = re.sub(r"\s+", "_", str(name).strip())
    return cleaned if cleaned else "unnamed"


def product_to_ncrna_name(product_str, feat_type):
    if not product_str:
        return None
    p = str(product_str).strip()
    if feat_type == "rRNA":
        m = re.search(r"(\d+(?:\.\d+)?)\s*S", p, re.IGNORECASE)
        if m:
            return f"rrn{m.group(1)}"
        clean = sanitize_name(p)
        return clean if re.search(r"(^rrn|rRNA)", clean, re.IGNORECASE) else f"rRNA_{clean}"
    if feat_type == "tRNA":
        clean = sanitize_name(p)
        return clean if re.search(r"(^trn|tRNA)", clean, re.IGNORECASE) else f"tRNA_{clean}"
    return None


def clean_gene_name(name):
    if not name or name == "unnamed" or str(name).startswith("unnamed_"):
        return "unnamed"
    cleaned = re.sub(r"[^a-zA-Z0-9]", "", str(name)).lower()
    return cleaned if cleaned else "unnamed"


def is_valid_file(path):
    return (
        path
        and path != "None"
        and os.path.exists(path)
        and "NO_" not in os.path.basename(path)
        and os.path.getsize(path) > 0
    )


def extract_circular_seq(seq_rec, start, end, strand):
    try:
        if start <= end:
            sub_seq = seq_rec.seq[start:end]
        else:
            sub_seq = seq_rec.seq[start:] + seq_rec.seq[:end]
        if strand == "-":
            sub_seq = sub_seq.reverse_complement()
        return sub_seq
    except Exception:
        return Seq("")


def cluster_bed_exons(entries, max_intron_gap=10000):
    """Fallback clustering when BED lacks enclosing 'gene' intervals."""
    ordered = sorted(entries, key=lambda x: (x["start"], x["end"]))
    clusters = []
    curr_cluster = [ordered[0]]
    curr_end = ordered[0]["end"]

    for entry in ordered[1:]:
        if entry["start"] - curr_end <= max_intron_gap:
            curr_cluster.append(entry)
            curr_end = max(curr_end, entry["end"])
        else:
            clusters.append(curr_cluster)
            curr_cluster = [entry]
            curr_end = entry["end"]

    clusters.append(curr_cluster)
    return clusters


def main():
    parser = argparse.ArgumentParser(description="Genome preparation supporting GenBank and FASTA+BED.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--fasta", default=None)
    parser.add_argument("--gbk", default=None)
    parser.add_argument("--bed", default=None)
    parser.add_argument("--max-intron-gap", type=int, default=10000)
    args = parser.parse_args()

    sample_id = args.sample_id
    has_fasta = is_valid_file(args.fasta)
    has_gbk = is_valid_file(args.gbk)
    has_bed = is_valid_file(args.bed)

    if not has_fasta and not has_gbk and not has_bed:
        print(f"Error for sample {sample_id}: No valid input files provided!", file=sys.stderr)
        sys.exit(1)

    bed_rows = []
    cds_records = []
    copy_counts = Counter()

    if has_gbk:
        records = list(SeqIO.parse(args.gbk, "genbank"))
        if not records:
            print(f"Error for sample {sample_id}: GenBank file contains no records.", file=sys.stderr)
            sys.exit(1)

        SeqIO.write(records, "genome.fasta", "fasta")

        for record in records:
            chrom = record.id

            locus_to_ncrna = {}
            coord_to_ncrna = {}
            for feat in record.features:
                if feat.type in ("rRNA", "tRNA") and "gene" not in feat.qualifiers:
                    ltag = feat.qualifiers.get("locus_tag", [None])[0]
                    prod = feat.qualifiers.get("product", [None])[0]
                    nc_name = product_to_ncrna_name(prod, feat.type)
                    if nc_name:
                        if ltag:
                            locus_to_ncrna[ltag] = nc_name
                        coord_to_ncrna[(int(feat.location.start), int(feat.location.end))] = nc_name

            for feat in record.features:
                if feat.type not in ("gene", "CDS", "tRNA", "rRNA"):
                    continue
                if "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers:
                    continue

                if "gene" in feat.qualifiers:
                    raw_name = feat.qualifiers["gene"][0]
                else:
                    ltag = feat.qualifiers.get("locus_tag", [None])[0]
                    prod = feat.qualifiers.get("product", [None])[0]
                    ckey = (int(feat.location.start), int(feat.location.end))
                    raw_name = (
                        locus_to_ncrna.get(ltag)
                        or coord_to_ncrna.get(ckey)
                        or product_to_ncrna_name(prod, feat.type)
                        or ltag
                        or "unnamed"
                    )

                safe_name = sanitize_name(raw_name)
                parts = list(feat.location.parts) if hasattr(feat.location, "parts") else [feat.location]

                for part in parts:
                    p_strand = "+" if (part.strand is None or part.strand >= 0) else "-"
                    bed_rows.append((chrom, int(part.start), int(part.end), safe_name, feat.type, p_strand))

                if feat.type == "CDS":
                    gkey = clean_gene_name(safe_name)
                    if gkey == "unnamed":
                        continue
                    try:
                        full_cds_seq = feat.extract(record.seq)
                    except Exception as exc:
                        print(f"[WARNING] {sample_id}: failed to extract CDS '{safe_name}': {exc}", file=sys.stderr)
                        continue

                    if len(full_cds_seq) == 0:
                        continue

                    copy_counts[gkey] += 1
                    copy_idx = copy_counts[gkey]
                    min_start = min(int(p.start) for p in parts)
                    max_end = max(int(p.end) for p in parts)
                    strand_set = {p.strand for p in parts if p.strand is not None}
                    if strand_set == {1}:
                        strand_lbl = "+"
                    elif strand_set == {-1}:
                        strand_lbl = "-"
                    else:
                        strand_lbl = "mixed"

                    fid = f"{chrom}_{safe_name}_CDS_copy{copy_idx}_{min_start}_{max_end}_{strand_lbl}"
                    desc = f"gene={safe_name} type=CDS copy={copy_idx} exons={len(parts)} location=[{min_start}:{max_end}]"
                    cds_records.append(SeqRecord(full_cds_seq, id=fid, description=desc))

    elif has_fasta and has_bed:
        shutil.copy(args.fasta, "genome.fasta")
        with open(args.bed, "r") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 6:
                    continue
                chrom, s_str, e_str, name, ftype, strand = parts[:6]
                try:
                    bed_rows.append((chrom, int(s_str), int(e_str), sanitize_name(name), ftype, strand))
                except ValueError:
                    continue

        genome_dict = SeqIO.to_dict(SeqIO.parse("genome.fasta", "fasta"))
        cds_groups = defaultdict(list)
        gene_spans = defaultdict(list)

        for chrom, start, end, name, ftype, strand in bed_rows:
            if chrom not in genome_dict:
                continue
            gkey = clean_gene_name(name)
            if gkey == "unnamed":
                continue
            ft = ftype.upper()
            if ft == "CDS":
                cds_groups[(chrom, gkey, strand)].append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "name": name,
                    "gkey": gkey,
                    "strand": strand,
                })
            elif ft == "GENE":
                span = (start, end)
                if span not in gene_spans[(chrom, gkey, strand)]:
                    gene_spans[(chrom, gkey, strand)].append(span)

        for (chrom, gkey, strand), entries in cds_groups.items():
            seq_rec = genome_dict[chrom]
            spans = sorted(
                gene_spans.get((chrom, gkey, strand), []),
                key=lambda sp: (sp[1] - sp[0], sp[0]),
            )

            clusters = []
            if spans:
                assigned = defaultdict(list)
                unassigned = []
                for entry in entries:
                    matched_span = None
                    for sp in spans:
                        if sp[0] <= entry["start"] and entry["end"] <= sp[1]:
                            matched_span = sp
                            break
                    if matched_span is not None:
                        assigned[matched_span].append(entry)
                    else:
                        unassigned.append(entry)

                for sp in sorted(assigned.keys()):
                    clusters.append(assigned[sp])
                if unassigned:
                    clusters.extend(cluster_bed_exons(unassigned, max_intron_gap=args.max_intron_gap))
            else:
                clusters = cluster_bed_exons(entries, max_intron_gap=args.max_intron_gap)

            for cluster in clusters:
                if strand == "-":
                    cluster.sort(key=lambda x: x["start"], reverse=True)
                else:
                    cluster.sort(key=lambda x: x["start"])

                full_cds_seq = Seq("")
                for entry in cluster:
                    full_cds_seq += extract_circular_seq(seq_rec, entry["start"], entry["end"], strand)

                if len(full_cds_seq) == 0:
                    continue

                copy_counts[gkey] += 1
                copy_idx = copy_counts[gkey]
                min_start = min(e["start"] for e in cluster)
                max_end = max(e["end"] for e in cluster)
                orig_name = cluster[0]["name"]

                fid = f"{chrom}_{orig_name}_CDS_copy{copy_idx}_{min_start}_{max_end}_{strand}"
                desc = f"gene={orig_name} type=CDS copy={copy_idx} exons={len(cluster)} location=[{min_start}:{max_end}]"
                cds_records.append(SeqRecord(full_cds_seq, id=fid, description=desc))
    else:
        print(
            f"Error for sample {sample_id}: Invalid input combination. Provide either gbk OR (fasta + bed).",
            file=sys.stderr,
        )
        sys.exit(1)

    bed_rows.sort(key=lambda x: (x[0], x[1], -x[2]))
    with open("annotations.bed", "w") as bed_file:
        for chrom, start, end, name, ftype, strand in bed_rows:
            bed_file.write(f"{chrom}\t{start}\t{end}\t{name}\t{ftype}\t{strand}\n")

    SeqIO.write(cds_records, "CDS.fasta", "fasta")
    print(f"[PREPARE_GENOME] {sample_id}: extracted {len(cds_records)} CDS records ({len(copy_counts)} unique genes).")


if __name__ == "__main__":
    main()
