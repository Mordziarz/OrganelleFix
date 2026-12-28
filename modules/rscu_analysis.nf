process RSCU_ANALYSIS {
    label 'process_medium'
    publishDir "${params.outdir}/rscu_results", mode: 'copy'

    input:
    tuple val(sample_ids), path(cds_files)
    path plot_colors_csv

    output:
    path "combined_cds.fasta",                                emit: combined_fasta
    path "rscu_samples_table.csv",                            emit: table
    path "rscu_matrix_output.csv",                            emit: matrix_global
    path "rscu_matrix_output_plastome.csv",   optional: true, emit: matrix_plastome
    path "rscu_matrix_output_mitogenome.csv", optional: true, emit: matrix_mitogenome
    path "rscu_heatmap_plastome.*",           optional: true, emit: heatmap_plastome
    path "rscu_heatmap_mitogenome.*",         optional: true, emit: heatmap_mitogenome
    path "rscu_histogram_*.*",                optional: true, emit: histograms
    path "rscu_paired_histogram_*.*",         optional: true, emit: paired_histograms

    script:
    def ids_str      = (sample_ids instanceof Collection ? sample_ids : [sample_ids]).join(',')
    def files_str    = (cds_files  instanceof Collection ? cds_files  : [cds_files]).join(',')
    def hm_color     = params.containsKey('rscu_heatmap_color') ? params.rscu_heatmap_color : 'red_blue'
    def mito_col_arg = (params.containsKey('rscu_mito_color') && params.rscu_mito_color) ? "--mito-color \"${params.rscu_mito_color}\"" : ""
    def pt_col_arg   = (params.containsKey('rscu_plastome_color') && params.rscu_plastome_color) ? "--plastome-color \"${params.rscu_plastome_color}\"" : ""
    """
    Rscript ${projectDir}/bin/run_rscu.R \
        --samples "${ids_str}" \
        --cds-files "${files_str}" \
        --plastome-code ${params.qc_plastome_code} \
        --mitogenome-code ${params.qc_mitogenome_code} \
        --heatmap-color "${hm_color}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi} ${mito_col_arg} ${pt_col_arg}
    """
}
