process IR_BOUNDARIES {
    tag "${meta.sample_id}_plastome"
    label 'process_low'

    publishDir "${params.outdir}/ir_boundaries/per_sample", mode: 'copy'

    input:
    tuple val(meta), path(genome), path(cds), path(bed)

    output:
    path "${meta.sample_id}_ir_boundaries.tsv",                          emit: sample_tsv
    path "${meta.sample_id}_ir_junction_genes.tsv",                      emit: junction_genes_tsv
    tuple val(meta.sample_id), path("${meta.sample_id}_ir_regions.bed"), emit: regions_bed

    script:
    """
    python3 ${projectDir}/bin/detect_ir.py \
        --fasta "${genome}" \
        --bed "${bed}" \
        --sample-id "${meta.sample_id}" \
        --min-len ${params.ir_min_len} \
        --min-identity ${params.ir_min_identity} \
        --max-gap ${params.ir_max_gap} \
        --junction-window ${params.ir_junction_window}
    """
}

process IR_SUMMARY {
    tag "IR_Summary_plastome"
    label 'process_low'

    publishDir "${params.outdir}/ir_boundaries/summary", mode: 'copy'

    input:
    path tsv_files
    path plot_colors_csv
    path samples_table_csv

    output:
    path "plastome_ir_boundaries.tsv",                  emit: summary_tsv
    path "plastome_ir_group_stats.tsv", optional: true, emit: group_stats
    path "plastome_ir_*.*",                             emit: plots

    script:
    """
    Rscript ${projectDir}/bin/summarize_ir.R \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}

process SSR_IR_SUMMARY {
    tag "SSR_IR_plastome"
    label 'process_low'

    publishDir "${params.outdir}/ssr/plastome/ir_regions", mode: 'copy'

    input:
    path ssr_files
    path ir_beds
    path ir_tsvs
    path plot_colors_csv
    path samples_table_csv

    output:
    path "plastome_ssr_annotated_ir.tsv",                emit: annotated_tsv
    path "plastome_ssr_ir_summary.tsv",                  emit: summary_tsv
    path "plastome_ssr_ir_*.*",          optional: true, emit: plots

    script:
    def feat_arg = (ssr_files instanceof Collection ? ssr_files : [ssr_files]).collect { it.toString() }.join(',')
    def bed_arg  = (ir_beds   instanceof Collection ? ir_beds   : [ir_beds]).collect   { it.toString() }.join(',')
    def tsv_arg  = (ir_tsvs   instanceof Collection ? ir_tsvs   : [ir_tsvs]).collect   { it.toString() }.join(',')

    """
    Rscript ${projectDir}/bin/annotate_ir_features.R \
        --mode ssr \
        --feature-files "${feat_arg}" \
        --ir-beds "${bed_arg}" \
        --ir-tsvs "${tsv_arg}" \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}

process REPEATS_IR_SUMMARY {
    tag "Repeats_IR_plastome"
    label 'process_low'

    publishDir "${params.outdir}/repeats/plastome/ir_regions", mode: 'copy'

    input:
    path repeat_files
    path ir_beds
    path ir_tsvs
    path plot_colors_csv
    path samples_table_csv

    output:
    path "plastome_repeats_annotated_ir.tsv",                emit: annotated_tsv
    path "plastome_repeats_ir_summary.tsv",                  emit: summary_tsv
    path "plastome_repeats_ir_*.*",          optional: true, emit: plots

    script:
    def feat_arg = (repeat_files instanceof Collection ? repeat_files : [repeat_files]).collect { it.toString() }.join(',')
    def bed_arg  = (ir_beds      instanceof Collection ? ir_beds      : [ir_beds]).collect      { it.toString() }.join(',')
    def tsv_arg  = (ir_tsvs      instanceof Collection ? ir_tsvs      : [ir_tsvs]).collect      { it.toString() }.join(',')

    """
    Rscript ${projectDir}/bin/annotate_ir_features.R \
        --mode repeats \
        --feature-files "${feat_arg}" \
        --ir-beds "${bed_arg}" \
        --ir-tsvs "${tsv_arg}" \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
