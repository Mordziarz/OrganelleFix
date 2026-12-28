process TRANSGENOMES {
    tag "$sample_id"
    label 'process_medium'
    publishDir "${params.outdir}/transgenomes_results/${sample_id}", mode: 'copy'

    input:
    tuple val(sample_id), path(mt_fasta), path(mt_bed), path(pt_fasta), path(pt_bed)
    path plot_colors_csv

    output:
    path "transfers_plot1.*", optional: true, emit: plot1
    path "transfers_plot2.*", optional: true, emit: plot2
    path "transfers_table.csv",               emit: table

    script:
    """
    python3 - << 'PYEOF'
from collections import defaultdict

def collapse_bed(in_bed, out_bed):
    rows = []
    with open(in_bed) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\\n").split("\\t")
            if len(p) < 4:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                continue
            if e < s:
                s, e = e, s
            if e <= s:
                continue
            ft = p[4].strip().lower() if len(p) >= 5 and p[4].strip() else "gene"
            st = p[5].strip() if len(p) >= 6 and p[5].strip() in ("+", "-") else "+"
            rows.append((p[0].strip(), s, e, p[3].strip(), ft, st))

    # 1. Merge overlapping 'gene' spans for the same (chrom, gene, strand)
    gene_groups = defaultdict(list)
    non_genes = []
    for c, s, e, n, ft, st in rows:
        if ft in ("pseudogene", "pseudo"):
            continue
        if ft == "gene":
            gene_groups[(c, n.lower(), st)].append((s, e, n))
        else:
            non_genes.append((c, s, e, n, ft, st))


    merged_genes = []
    for (c, gkey, st), ivs in gene_groups.items():
        ivs.sort(key=lambda x: (x[0], x[1]))
        cs, ce, cn = ivs[0]
        for s, e, n in ivs[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                merged_genes.append((c, cs, ce, cn, st))
                cs, ce, cn = s, e, n
        merged_genes.append((c, cs, ce, cn, st))

    # 2. Keep orphan CDS/tRNA/rRNA not covered by any parent 'gene' span
    kept = [(c, s, e, n) for c, s, e, n, _ in merged_genes]
    seen = {(c, s, e, n.lower()) for c, s, e, n in kept}

    for c, s, e, n, ft, st in non_genes:
        covered = any(
            gc == c and gn.lower() == n.lower() and gs <= s and e <= ge
            for gc, gs, ge, gn, _ in merged_genes
        )
        if covered:
            continue
        key = (c, s, e, n.lower())
        if key not in seen:
            seen.add(key)
            kept.append((c, s, e, n))

    kept.sort(key=lambda r: (r[0], r[1], -r[2], r[3].lower()))
    with open(out_bed, "w") as out:
        for c, s, e, n in kept:
            out.write(f"{c}\\t{s}\\t{e}\\t{n}\\n")

collapse_bed("${mt_bed}", "mt_transgenomes.bed")
collapse_bed("${pt_bed}", "pt_transgenomes.bed")
PYEOF

    Rscript ${projectDir}/bin/run_transgenomes.R \
        --mt-fasta "${mt_fasta}" \
        --mt-bed "mt_transgenomes.bed" \
        --pt-fasta "${pt_fasta}" \
        --pt-bed "pt_transgenomes.bed" \
        --sample-id "${sample_id}" \
        --min-length ${params.trans_min_length} \
        --min-identity ${params.trans_min_identity} \
        --evalue ${params.trans_evalue} \
        --gene-buffer ${params.trans_gene_buffer} \
        --trans-buffer ${params.trans_buffer} \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
