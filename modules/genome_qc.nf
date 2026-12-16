process GENOME_QC {
    tag "${meta.sample_id}_${meta.organelle}"
    label 'process_low'

    publishDir "${params.outdir}/qc/per_sample/${meta.organelle}", mode: 'copy'

    input:
    tuple val(meta), path(genome), path(cds), path(bed)

    output:
    tuple val(meta.organelle), path("*_qc_assembly.tsv"), path("*_qc_cds.tsv"), path("*_qc_issues.tsv"), emit: qc_files

    script:
    def genetic_code = (meta.organelle == 'plastome') ? params.qc_plastome_code : params.qc_mitogenome_code
    def group_val    = meta.group ? meta.group : 'Unassigned'
    """
    python3 ${projectDir}/bin/genome_qc.py \
        --sample-id "${meta.sample_id}" \
        --organelle "${meta.organelle}" \
        --group "${group_val}" \
        --genome "${genome}" \
        --cds "${cds}" \
        --bed "${bed}" \
        --genetic-code ${genetic_code} \
        --max-n-pct ${params.qc_max_n_pct} \
        --min-plastome-bp ${params.qc_min_plastome_bp} \
        --max-plastome-bp ${params.qc_max_plastome_bp} \
        --min-mitogenome-bp ${params.qc_min_mitogenome_bp}
    """
}

process QC_SUMMARY {
    tag "QC_Summary_${organelle}"
    label 'process_low'

    publishDir "${params.outdir}/qc/summary/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), path(assembly_tsvs), path(cds_tsvs), path(issue_tsvs)
    path plot_colors_csv

    output:
    path "${organelle}_qc_assembly_summary.tsv", emit: assembly_summary
    path "${organelle}_curation_report.tsv",     emit: curation_report
    path "${organelle}_gene_presence_matrix.tsv", emit: presence_matrix
    path "${organelle}_qc_*.*", optional: true,  emit: plots

    script:
    """
    Rscript ${projectDir}/bin/qc_summary.R \
        --organelle "${organelle}" \
        --length-dev-pct ${params.qc_length_dev_pct} \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
