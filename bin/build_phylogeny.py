#!/usr/bin/env python3
import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq


def parse_arguments():
    p = argparse.ArgumentParser(description="Build codon-aligned supermatrix and run IQ-TREE for organellar genomes.")
    p.add_argument("--organelle", required=True, help="Organelle name (plastome/mitogenome)")
    p.add_argument("--samples", required=True, nargs="+", help="List of sample IDs")
    p.add_argument("--cds_files", required=True, nargs="+", help="List of CDS fasta files")
    p.add_argument("--genetic-code", type=int, default=11, help="NCBI translation table (11=plastid, 1=plant mito)")
    p.add_argument("--min-occupancy", type=float, default=1.0, help="Min fraction of samples required per gene (0-1)")
    p.add_argument("--model", default="MFP", help="IQ-TREE substitution model")
    p.add_argument("--bootstrap", type=int, default=1000, help="UFBoot replicates (0 to disable)")
    p.add_argument("--partitioned", action="store_true", help="Pass NEXUS gene partitions (-p) to IQ-TREE")
    p.add_argument("--threads", type=int, default=1, help="Number of CPU threads")
    p.add_argument("--outgroup", default=None, help="Outgroup sample ID for IQ-TREE rooting")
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


def evaluate_cds(seq_str, genetic_code, stop_codons):
    dna = re.sub(r"[^A-Z]", "", seq_str.upper())
    if len(dna) < 6 or len(dna) % 3 != 0:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    trimmed = dna[:-3] if dna[-3:] in stop_codons else dna
    if len(trimmed) < 3:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    try:
        aa = str(Seq(trimmed).translate(table=genetic_code))
    except Exception:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    if "*" in aa:
        return {"dna": dna, "aa": None, "valid_codon": False, "len": len(dna)}

    return {"dna": trimmed, "aa": aa, "valid_codon": True, "len": len(trimmed)}


def parse_cds(fasta_path, genetic_code, stop_codons):
    genes = {}
    if not os.path.exists(fasta_path) or os.path.getsize(fasta_path) == 0:
        return genes

    for rec in SeqIO.parse(fasta_path, "fasta"):
        gname = normalize_name(rec.description)
        if gname == "unnamed":
            continue
        entry = evaluate_cds(str(rec.seq), genetic_code, stop_codons)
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
        tmp_in = f"temp_{gene}.faa"
        tmp_out = f"aligned_{gene}.faa"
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

    tmp_in = f"temp_{gene}.fna"
    tmp_out = f"aligned_{gene}.fna"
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


def detect_iqtree_binary():
    for candidate in ("iqtree3", "iqtree2", "iqtree"):
        if shutil.which(candidate):
            return candidate
    return None


def main():
    args = parse_arguments()
    if len(args.samples) != len(args.cds_files):
        print("[ERROR] The number of samples does not match the number of CDS files!", file=sys.stderr)
        sys.exit(1)

    stop_codons = set(CodonTable.unambiguous_dna_by_id[args.genetic_code].stop_codons)

    sample_data = {}
    all_gene_names = set()
    for sample, cds_path in zip(args.samples, args.cds_files):
        parsed = parse_cds(cds_path, args.genetic_code, stop_codons)
        sample_data[sample] = parsed
        all_gene_names.update(parsed.keys())
        print(f"[PHYLO] Sample {sample}: {len(parsed)} unique genes parsed from {cds_path}")

    n_samples = len(args.samples)
    min_occ = min(1.0, max(0.0, args.min_occupancy))
    min_required = max(2, int(math.ceil(n_samples * min_occ)))

    selected_genes = []
    for gene in sorted(all_gene_names):
        present = [s for s in args.samples if gene in sample_data[s]]
        if len(present) >= min_required:
            selected_genes.append((gene, present))

    if not selected_genes:
        print(
            f"[ERROR] No genes met min_occupancy={min_occ} ({min_required}/{n_samples} samples) for {args.organelle}!",
            file=sys.stderr,
        )
        sys.exit(1)

    print(
        f"[PHYLO] {args.organelle}: aligning {len(selected_genes)} genes "
        f"(min_occupancy={min_occ}, >={min_required}/{n_samples} samples, threads={args.threads})..."
    )

    aligned_sequences = {sample: [] for sample in args.samples}
    gene_summary_rows = []
    partitions = []
    curr_pos = 1

    for gene, present in selected_genes:
        aln_map, mode = align_gene(gene, present, sample_data, args.threads)
        aln_len = len(next(iter(aln_map.values())))
        gap_str = "-" * aln_len

        for sample in args.samples:
            aligned_sequences[sample].append(aln_map.get(sample, gap_str))

        start_pos = curr_pos
        end_pos = curr_pos + aln_len - 1
        partitions.append((gene, start_pos, end_pos))
        curr_pos = end_pos + 1

        gene_summary_rows.append({
            "gene": gene,
            "n_samples_present": len(present),
            "occupancy_pct": round(len(present) / n_samples * 100.0, 1),
            "alignment_mode": mode,
            "aligned_length_bp": aln_len,
            "supermatrix_start": start_pos,
            "supermatrix_end": end_pos,
        })

    supermatrix_file = f"{args.organelle}_supermatrix.fasta"
    partitions_file = f"{args.organelle}_partitions.nex"

    with open(supermatrix_file, "w") as fh:
        for sample in args.samples:
            fh.write(f">{sample}\n{''.join(aligned_sequences[sample])}\n")

    with open(f"{args.organelle}_phylogeny_genes.tsv", "w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "gene", "n_samples_present", "occupancy_pct",
                "alignment_mode", "aligned_length_bp", "supermatrix_start", "supermatrix_end",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(gene_summary_rows)

    with open(partitions_file, "w") as fh:
        fh.write("#nexus\nbegin sets;\n")
        for gene, s_pos, e_pos in partitions:
            fh.write(f"    charset {gene} = {s_pos}-{e_pos};\n")
        fh.write("end;\n")

    total_len = curr_pos - 1
    codon_cnt = sum(1 for r in gene_summary_rows if r["alignment_mode"] == "codon")
    print(
        f"[PHYLO] Created {supermatrix_file} ({total_len} bp, {len(selected_genes)} genes: "
        f"{codon_cnt} codon, {len(selected_genes) - codon_cnt} nucleotide)."
    )

    if n_samples < 3:
        print(f"[WARNING] IQ-TREE requires >= 3 sequences ({n_samples} provided). Skipping tree inference.")
        sys.exit(0)

    iqtree_bin = detect_iqtree_binary()
    if not iqtree_bin:
        print("[ERROR] Neither 'iqtree3', 'iqtree2', nor 'iqtree' binary found in PATH!", file=sys.stderr)
        sys.exit(1)

    model_arg = args.model
    if args.partitioned and model_arg.upper() == "MFP":
        model_arg = "MFP+MERGE"

    iqtree_cmd = [
        iqtree_bin,
        "-s", supermatrix_file,
        "-st", "DNA",
        "-m", model_arg,
        "-nt", str(max(1, args.threads)),
        "-pre", f"{args.organelle}_iqtree",
        "-redo",
    ]

    if args.partitioned:
        iqtree_cmd.extend(["-p", partitions_file])
        print(f"[PHYLO] Partitioned mode enabled (-p {partitions_file}, -m {model_arg}).")
    else:
        print(f"[PHYLO] Unpartitioned supermatrix mode (-m {model_arg}).")

    if args.bootstrap > 0:
        if n_samples >= 4:
            bb_reps = args.bootstrap
            if bb_reps < 1000:
                print(f"[WARNING] IQ-TREE UFBoot requires >= 1000 replicates ({bb_reps} given). Using 1000.")
                bb_reps = 1000
            iqtree_cmd.extend(["-bb", str(bb_reps)])
        else:
            print(f"[WARNING] IQ-TREE UFBoot (-bb) requires >= 4 taxa ({n_samples} provided). Running ML tree without UFBoot.")

    if args.outgroup:
        if args.outgroup not in args.samples:
            print(f"[ERROR] Specified outgroup '{args.outgroup}' is not present in samples list: {args.samples}", file=sys.stderr)
            sys.exit(1)
        iqtree_cmd.extend(["-o", args.outgroup])
        print(f"[PHYLO] Rooting IQ-TREE with outgroup: {args.outgroup}")

    print(f"[PHYLO] Running: {' '.join(iqtree_cmd)}")
    res = subprocess.run(iqtree_cmd)
    if res.returncode != 0:
        print(f"[ERROR] IQ-TREE exited with code {res.returncode}", file=sys.stderr)
        sys.exit(res.returncode)

    print(f"[PHYLO] Phylogenetic tree for {args.organelle} generated successfully.")


if __name__ == "__main__":
    main()
