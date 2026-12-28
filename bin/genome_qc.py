#!/usr/bin/env python3
import argparse
import csv
import os
import re
from collections import Counter
from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq

ALT_START_CODONS = {"ACG", "GTG", "TTG", "CTG", "ATT", "ATC"}


def parse_args():
    p = argparse.ArgumentParser(description="Assembly and annotation QC for organellar genomes.")
    p.add_argument("--sample-id", required=True)
    p.add_argument("--organelle", required=True)
    p.add_argument("--group", default="Unassigned")
    p.add_argument("--genome", required=True)
    p.add_argument("--cds", required=True)
    p.add_argument("--bed", required=True)
    p.add_argument("--genetic-code", type=int, default=11)
    p.add_argument("--max-n-pct", type=float, default=1.0)
    p.add_argument("--min-plastome-bp", type=int, default=80000)
    p.add_argument("--max-plastome-bp", type=int, default=250000)
    p.add_argument("--min-mitogenome-bp", type=int, default=100000)
    return p.parse_args()


def extract_gene_name(record):
    m = re.search(r"gene=([^\s]+)", record.description)
    if m:
        raw = m.group(1)
    else:
        parts = record.id.split("_")
        raw = parts[1] if len(parts) > 1 else record.id
    cleaned = re.sub(r"[^a-zA-Z0-9]", "", raw).lower()
    return cleaned if cleaned else "unnamed"


def add_issue(issues, sample_id, organelle, group, feature, severity, issue_type, details, action):
    issues.append({
        "sample_id": sample_id,
        "organelle": organelle,
        "comparison_group": group,
        "feature": feature,
        "severity": severity,
        "issue_type": issue_type,
        "details": details,
        "suggested_action": action,
    })


def safe_translate_internal_stops(seq_str, genetic_code, stop_codons):
    """Translate CDS safely even when ambiguous IUPAC codons could encode stop/AA."""
    try:
        prot = str(Seq(seq_str).translate(table=genetic_code))
        int_stops = prot[:-1].count("*") if len(prot) > 1 else 0
        return int_stops, 0
    except Exception:
        codons = [seq_str[i:i + 3] for i in range(0, len(seq_str) - 3, 3)]
        int_stops = 0
        ambig_stop_codons = 0
        for c in codons:
            if c in stop_codons:
                int_stops += 1
            elif any(b not in "ACGT" for b in c):
                try:
                    aa = str(Seq(c).translate(table=genetic_code))
                    if aa == "*":
                        int_stops += 1
                except Exception:
                    ambig_stop_codons += 1
        return int_stops, ambig_stop_codons


def main():
    args = parse_args()
    issues = []

    codon_table = CodonTable.unambiguous_dna_by_id[args.genetic_code]
    stop_codons = set(codon_table.stop_codons)

    genome_records = list(SeqIO.parse(args.genome, "fasta")) if os.path.exists(args.genome) else []
    contig_lengths = {rec.id: len(rec.seq) for rec in genome_records}
    num_contigs = len(genome_records)
    total_len = sum(contig_lengths.values())

    full_seq = "".join(str(rec.seq).upper() for rec in genome_records)
    gc_count = full_seq.count("G") + full_seq.count("C")
    acgt_count = sum(full_seq.count(b) for b in "ACGT")
    n_count = full_seq.count("N")
    ambig_count = total_len - acgt_count - n_count

    gc_pct = round((gc_count / acgt_count) * 100.0, 2) if acgt_count > 0 else 0.0
    n_pct = round((n_count / total_len) * 100.0, 4) if total_len > 0 else 0.0

    if total_len == 0:
        add_issue(
            issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
            "ERROR", "empty_assembly", "Genome FASTA contains 0 bp.",
            "Provide a valid assembled FASTA or GenBank sequence."
        )

    if args.organelle == "plastome":
        if num_contigs > 1:
            add_issue(
                issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
                "WARNING", "fragmented_plastome",
                f"Plastome has {num_contigs} contigs (expected 1 circular chromosome).",
                "Check assembly completeness and scaffold/circularize before comparative analyses."
            )
        if total_len > 0 and (total_len < args.min_plastome_bp or total_len > args.max_plastome_bp):
            add_issue(
                issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
                "WARNING", "unusual_genome_size",
                f"Plastome length ({total_len} bp) outside typical range ({args.min_plastome_bp}-{args.max_plastome_bp} bp).",
                "Verify whether assembly is incomplete, contains duplicated regions, or belongs to a reduced/expanded lineage."
            )
    elif args.organelle == "mitogenome":
        if num_contigs > 1:
            add_issue(
                issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
                "INFO", "multi_contig_mitogenome",
                f"Mitogenome has {num_contigs} contigs.",
                "Confirm whether multi-chromosomal structure is biological or reflects assembly fragmentation."
            )
        if total_len > 0 and total_len < args.min_mitogenome_bp:
            add_issue(
                issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
                "WARNING", "unusual_genome_size",
                f"Mitogenome length ({total_len} bp) is below {args.min_mitogenome_bp} bp.",
                "Verify mitogenome assembly completeness."
            )

    if n_pct > args.max_n_pct:
        add_issue(
            issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
            "ERROR", "high_n_content",
            f"Assembly contains {n_count} N bases ({n_pct}% > {args.max_n_pct}%).",
            "Polish or gap-close the assembly; high N content biases SSR, repeat, and CDS analyses."
        )
    elif n_count > 0:
        add_issue(
            issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
            "WARNING", "contains_gaps_N",
            f"Assembly contains {n_count} N bases ({n_pct}%).",
            "Inspect gap regions and consider polishing if they overlap coding genes."
        )

    if ambig_count > 0:
        add_issue(
            issues, args.sample_id, args.organelle, args.group, "ASSEMBLY",
            "WARNING", "ambiguous_iupac_bases",
            f"Assembly contains {ambig_count} non-ACGTN IUPAC ambiguous bases.",
            "Resolve ambiguous sites from read pileups if possible."
        )

    feature_counts = Counter()
    invalid_bed_coords = 0
    if os.path.exists(args.bed) and os.path.getsize(args.bed) > 0:
        with open(args.bed, "r") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                chrom, s_str, e_str, _, ftype = parts[:5]
                feature_counts[ftype.upper()] += 1
                try:
                    s_val, e_val = int(s_str), int(e_str)
                    clen = contig_lengths.get(chrom)
                    if clen is None or s_val < 0 or e_val < 0 or s_val > clen or e_val > clen:
                        invalid_bed_coords += 1
                except ValueError:
                    invalid_bed_coords += 1
    else:
        add_issue(
            issues, args.sample_id, args.organelle, args.group, "ANNOTATION",
            "ERROR", "missing_annotations", "Annotations BED file is empty.",
            "Verify input GenBank or BED annotations."
        )

    if invalid_bed_coords > 0:
        add_issue(
            issues, args.sample_id, args.organelle, args.group, "ANNOTATION",
            "ERROR", "invalid_bed_coordinates",
            f"{invalid_bed_coords} BED entries have out-of-bounds coordinates or unknown contig IDs.",
            "Ensure FASTA headers match BED chromosome names and coordinates stay within contig lengths."
        )

    cds_rows = []
    cds_records = list(SeqIO.parse(args.cds, "fasta")) if os.path.exists(args.cds) else []
    gene_copy_counts = Counter(extract_gene_name(rec) for rec in cds_records)

    for gene, cnt in sorted(gene_copy_counts.items()):
        if cnt > 1:
            add_issue(
                issues, args.sample_id, args.organelle, args.group, gene,
                "INFO", "multi_copy_cds",
                f"Gene '{gene}' has {cnt} CDS copies (e.g., IR duplicates or paralogs).",
                "Verify whether multiple copies are expected (such as inverted repeats)."
            )

    cds_ok = cds_warn = cds_err = 0

    for rec in cds_records:
        gene = extract_gene_name(rec)
        seq_str = str(rec.seq).upper().replace("-", "")
        seq_len = len(seq_str)
        acgt_cds = sum(seq_str.count(b) for b in "ACGT")
        cds_gc = round(((seq_str.count("G") + seq_str.count("C")) / acgt_cds) * 100.0, 2) if acgt_cds > 0 else 0.0
        has_ambig = acgt_cds < seq_len

        start_codon = seq_str[:3] if seq_len >= 3 else "NA"
        stop_codon = seq_str[-3:] if seq_len >= 3 else "NA"
        internal_stops = "NA"
        status = "OK"

        if seq_len < 3:
            status = "ERROR"
            add_issue(
                issues, args.sample_id, args.organelle, args.group, gene,
                "ERROR", "too_short_cds",
                f"CDS '{rec.id}' is shorter than 3 bp ({seq_len} bp).",
                "Remove spurious annotation or fix feature coordinates."
            )
        elif seq_len % 3 != 0:
            status = "ERROR"
            add_issue(
                issues, args.sample_id, args.organelle, args.group, gene,
                "ERROR", "frameshift_length",
                f"CDS '{rec.id}' length ({seq_len} bp) is not divisible by 3.",
                "Inspect exon boundaries, indels in assembly, or annotate as pseudogene."
            )
        else:
            if has_ambig:
                status = "WARNING"
                add_issue(
                    issues, args.sample_id, args.organelle, args.group, gene,
                    "WARNING", "cds_ambiguous_bases",
                    f"CDS '{rec.id}' contains {seq_len - acgt_cds} ambiguous base(s).",
                    "Polish sequence over coding region to improve translation and Ka/Ks accuracy."
                )

            int_stops, ambig_stop_codons = safe_translate_internal_stops(seq_str, args.genetic_code, stop_codons)
            internal_stops = str(int_stops)

            if ambig_stop_codons > 0:
                if status != "ERROR":
                    status = "WARNING"
                add_issue(
                    issues, args.sample_id, args.organelle, args.group, gene,
                    "WARNING", "cds_ambiguous_stop_codon",
                    f"CDS '{rec.id}' contains {ambig_stop_codons} ambiguous IUPAC codon(s) that may translate to a stop codon.",
                    "Resolve ambiguous base(s) in the CDS before translation-based analyses."
                )

            if int_stops > 0:
                status = "ERROR"
                add_issue(
                    issues, args.sample_id, args.organelle, args.group, gene,
                    "ERROR", "internal_stop_codon",
                    f"CDS '{rec.id}' has {int_stops} internal stop codon(s) (table {args.genetic_code}).",
                    "Check exon splicing/strand, verify RNA editing sites, or re-annotate as pseudogene."
                )

            if start_codon != "ATG":
                if start_codon in ALT_START_CODONS:
                    if status == "OK":
                        status = "INFO"
                    add_issue(
                        issues, args.sample_id, args.organelle, args.group, gene,
                        "INFO", "alternative_start_codon",
                        f"CDS '{rec.id}' starts with '{start_codon}' instead of ATG.",
                        "Often biological in plant organelles (e.g., C-to-U RNA editing creating AUG); verify if expected."
                    )
                else:
                    if status != "ERROR":
                        status = "WARNING"
                    add_issue(
                        issues, args.sample_id, args.organelle, args.group, gene,
                        "WARNING", "invalid_start_codon",
                        f"CDS '{rec.id}' starts with non-canonical codon '{start_codon}'.",
                        "Verify 5' CDS boundary, reading frame, or strand orientation."
                    )

            if stop_codon not in stop_codons:
                if status != "ERROR":
                    status = "WARNING"
                add_issue(
                    issues, args.sample_id, args.organelle, args.group, gene,
                    "WARNING", "missing_stop_codon",
                    f"CDS '{rec.id}' ends with '{stop_codon}' instead of a canonical stop codon ({'/'.join(sorted(stop_codons))}).",
                    "Verify 3' CDS boundary or check whether stop codon is generated by RNA editing."
                )

        if status == "ERROR":
            cds_err += 1
        elif status == "WARNING":
            cds_warn += 1
        else:
            cds_ok += 1

        cds_rows.append({
            "sample_id": args.sample_id,
            "organelle": args.organelle,
            "comparison_group": args.group,
            "gene": gene,
            "record_id": rec.id,
            "length_bp": seq_len,
            "gc_pct": cds_gc,
            "start_codon": start_codon,
            "stop_codon": stop_codon,
            "internal_stops": internal_stops,
            "status": status,
        })

    prefix = f"{args.sample_id}_{args.organelle}"

    n_err = sum(1 for x in issues if x["severity"] == "ERROR")
    n_warn = sum(1 for x in issues if x["severity"] == "WARNING")
    n_info = sum(1 for x in issues if x["severity"] == "INFO")

    assembly_row = {
        "sample_id": args.sample_id,
        "organelle": args.organelle,
        "comparison_group": args.group,
        "num_contigs": num_contigs,
        "total_length_bp": total_len,
        "gc_pct": gc_pct,
        "n_count": n_count,
        "n_pct": n_pct,
        "iupac_ambig_count": ambig_count,
        "bed_gene_entries": feature_counts.get("GENE", 0),
        "bed_cds_entries": feature_counts.get("CDS", 0),
        "bed_trna_entries": feature_counts.get("TRNA", 0),
        "bed_rrna_entries": feature_counts.get("RRNA", 0),
        "cds_total": len(cds_records),
        "cds_unique_genes": len(gene_copy_counts),
        "cds_ok_or_info": cds_ok,
        "cds_warning": cds_warn,
        "cds_error": cds_err,
        "issues_error": n_err,
        "issues_warning": n_warn,
        "issues_info": n_info,
    }

    with open(f"{prefix}_qc_assembly.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(assembly_row.keys()), delimiter="\t")
        w.writeheader()
        w.writerow(assembly_row)

    cds_fields = [
        "sample_id", "organelle", "comparison_group", "gene", "record_id",
        "length_bp", "gc_pct", "start_codon", "stop_codon", "internal_stops", "status"
    ]
    with open(f"{prefix}_qc_cds.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cds_fields, delimiter="\t")
        w.writeheader()
        w.writerows(cds_rows)

    issue_fields = [
        "sample_id", "organelle", "comparison_group", "feature",
        "severity", "issue_type", "details", "suggested_action"
    ]
    with open(f"{prefix}_qc_issues.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=issue_fields, delimiter="\t")
        w.writeheader()
        w.writerows(issues)

    print(
        f"[QC] {prefix}: {total_len} bp, {num_contigs} contig(s), {len(cds_records)} CDS "
        f"(ERROR={n_err}, WARNING={n_warn}, INFO={n_info})"
    )


if __name__ == "__main__":
    main()
