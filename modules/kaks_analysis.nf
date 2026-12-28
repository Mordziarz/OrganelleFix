process KAKS_ANALYSIS {
    tag "KaKs_${organelle}"
    label 'process_medium'

    publishDir "${params.outdir}/kaks/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), val(sample_ids), path(cds_files)
    path plot_colors_csv
    path samples_table_csv

    output:
    path "${organelle}_kaks_summary.csv",                     emit: summary_csv
    path "${organelle}_kaks_long.tsv",                        emit: long_tsv
    path "${organelle}_kaks_group_stats.tsv", optional: true, emit: group_stats
    path "${organelle}_kaks_*.*",             optional: true, emit: plots

    script:
    def samples_str  = (sample_ids instanceof Collection ? sample_ids : [sample_ids]).join(',')
    def cds_str      = (cds_files  instanceof Collection ? cds_files  : [cds_files]).join(',')
    def ref_org      = (organelle == 'plastome') ? params.ks_ka_reference_plastome : params.ks_ka_reference_mitogenome
    def ref_val      = ref_org ? ref_org : 'auto'
    def genetic_code = (organelle == 'plastome') ? params.qc_plastome_code : params.qc_mitogenome_code

    """
    Rscript ${projectDir}/bin/calc_kaks.R \
        --organelle "${organelle}" \
        --samples "${samples_str}" \
        --cds_files "${cds_str}" \
        --reference "${ref_val}" \
        --genetic-code ${genetic_code} \
        --threads ${task.cpus}

    Rscript ${projectDir}/bin/plot_kaks.R \
        --input "${organelle}_kaks_summary.csv" \
        --organelle "${organelle}" \
        --samples-table "${samples_table_csv}" \
        --min-ks ${params.kaks_min_ks} \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
