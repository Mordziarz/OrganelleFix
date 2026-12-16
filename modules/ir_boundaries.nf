process IR_BOUNDARIES {
    tag "${meta.sample_id}_plastome"
    label 'process_low'

    publishDir "${params.outdir}/ir_boundaries/per_sample", mode: 'copy'

    input:
    tuple val(meta), path(genome), path(cds), path(bed)

    output:
    path "${meta.sample_id}_ir_boundaries.tsv",               emit: sample_tsv
    path "${meta.sample_id}_ir_junction_genes.tsv",           emit: junction_genes_tsv
    path "${meta.sample_id}_ir_regions.bed",  optional: true, emit: regions_bed

    script:
    """
    python3 ${projectDir}/bin/detect_ir.py \
        --fasta "${genome}" \
        --bed "${bed}" \
        --sample-id "${meta.sample_id}" \
        --min-len ${params.ir_min_len} \
        --min-identity ${params.ir_min_identity} \
        --max-gap ${params.ir_max_gap} \
        --junction-window ${params.ir_junction_window} \
        --threads ${task.cpus}
    """
}

process IR_SUMMARY {
    tag "IR_Summary_plastome"
    label 'process_low'

    publishDir "${params.outdir}/ir_boundaries/summary", mode: 'copy'

    input:
    path tsv_files
    path junction_tsv_files
    path plot_colors_csv
    path samples_table_csv

    output:
    path "plastome_ir_boundaries.tsv",                   emit: summary_tsv
    path "plastome_ir_group_stats.tsv", optional: true,  emit: group_stats
    path "plastome_ir_*.*",                              emit: plots

    script:
    """
    Rscript ${projectDir}/bin/summarize_ir.R \
        --samples-table "${samples_table_csv}" \
        --junction-window ${params.ir_junction_window} \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
