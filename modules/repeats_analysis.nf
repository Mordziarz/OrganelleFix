process REPEATS_ANALYSIS {
    tag "${meta.sample_id}_${meta.organelle}"
    label 'process_medium'

    publishDir "${params.outdir}/repeats/per_sample/${meta.organelle}", mode: 'copy'

    input:
    tuple val(meta), path(genome), path(cds), path(bed)

    output:
    tuple val(meta.organelle), path("${meta.sample_id}_${meta.organelle}_repeats_results.csv"), emit: sample_csv

    script:
    """
    Rscript ${projectDir}/bin/run_repeats.R \
        --fasta "${genome}" \
        --gff "${bed}" \
        --sample-id "${meta.sample_id}_${meta.organelle}" \
        --min-len ${params.repeat_min_len} \
        --min-identity ${params.repeat_min_identity} \
        --max-gap ${params.repeat_max_gap} \
        --min-spacer ${params.repeat_min_spacer} \
        --evalue ${params.repeat_evalue} \
        --word-size ${params.repeat_word_size} \
        --threads ${task.cpus}
    """
}

process REPEATS_SUMMARY {
    tag "Repeats_Summary_${organelle}"
    label 'process_low'

    publishDir "${params.outdir}/repeats/summary/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), path(csv_files)
    path plot_colors_csv
    path samples_table_csv

    output:
    path "${organelle}_repeats_summary.csv",                 emit: summary_csv
    path "${organelle}_repeats_counts_per_sample.tsv",       emit: counts_tsv
    path "${organelle}_repeats_group_stats.tsv", optional: true, emit: group_stats
    path "${organelle}_repeats_*.*",                         emit: summary_plots

    script:
    """
    Rscript ${projectDir}/bin/summarize_repeats.R \
        --organelle "${organelle}" \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
