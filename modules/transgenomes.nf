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
import sys

def collapse_bed(in_bed, out_bed):
    rows = []
    with open(in_bed) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\\n").split("\\t")
            if len(p) < 6:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                continue
            rows.append((p[0], s, e, p[3], p[4], p[5]))

    gene_spans = [(c, s, e, n.lower()) for c, s, e, n, ft, _ in rows if ft == "gene"]
    kept = []
    seen = set()
    for c, s, e, n, ft, st in rows:
        if ft != "gene":
            covered = any(
                gc == c and gn == n.lower() and gs <= s and e <= ge
                for gc, gs, ge, gn in gene_spans
            )
            if covered:
                continue
        key = (c, s, e, n.lower(), st)
        if key not in seen:
            seen.add(key)
            kept.append((c, s, e, n, ft, st))

    kept.sort(key=lambda r: (r[0], r[1], -r[2], r[3].lower()))
    with open(out_bed, "w") as out:
        for r in kept:
            out.write("\\t".join(map(str, r)) + "\\n")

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
