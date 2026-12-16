process SSR_ANALYSIS {
    tag "${meta.sample_id}_${meta.organelle}"
    label 'process_medium'

    publishDir "${params.outdir}/ssr/per_sample/${meta.organelle}", mode: 'copy'

    input:
    tuple val(meta), path(genome), path(cds), path(bed)

    output:
    tuple val(meta.organelle), path("${meta.sample_id}_${meta.organelle}_ssr_results.csv"), emit: sample_csv

    script:
    """
    Rscript ${projectDir}/bin/run_ssr.R \
        --fasta "${genome}" \
        --gff "${bed}" \
        --sample-id "${meta.sample_id}_${meta.organelle}" \
        --min-mono ${params.ssr_min_mono} \
        --min-di ${params.ssr_min_di} \
        --min-tri ${params.ssr_min_tri} \
        --min-tetra ${params.ssr_min_tetra} \
        --min-penta ${params.ssr_min_penta} \
        --min-hexa ${params.ssr_min_hexa}
    """
}

process SSR_SUMMARY {
    tag "SSR_Summary_${organelle}"
    label 'process_low'

    publishDir "${params.outdir}/ssr/summary/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), path(csv_files)
    path plot_colors_csv
    path samples_table_csv

    output:
    path "${organelle}_ssr_summary.csv",                 emit: summary_csv
    path "${organelle}_ssr_counts_per_sample.tsv",       emit: counts_tsv
    path "${organelle}_ssr_group_stats.tsv", optional: true, emit: group_stats
    path "${organelle}_ssr_*.*",                         emit: summary_plots

    script:
    """
    Rscript ${projectDir}/bin/summarize_ssr.R \
        --organelle "${organelle}" \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
