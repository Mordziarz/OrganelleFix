process GENE_CONTENT {
    tag "GeneContent_${organelle}"
    label 'process_low'

    publishDir "${params.outdir}/gene_content/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), val(sample_ids), path(genome_files), path(bed_files), path(cds_files)
    path plot_colors_csv
    path samples_table_csv

    output:
    path "${organelle}_gene_content_long.tsv",             emit: long_tsv
    path "${organelle}_gene_copy_matrix.tsv",              emit: copy_matrix_tsv
    path "${organelle}_intron_matrix.tsv",                 emit: intron_matrix_tsv
    path "${organelle}_gene_content_summary.tsv",          emit: summary_tsv
    path "${organelle}_gene_reconciliation.tsv",           emit: reconciliation_tsv
    path "${organelle}_gene_*.*",          optional: true, emit: gene_plots
    path "${organelle}_intron_*.*",        optional: true, emit: intron_plots

    script:
    def samples_arg = (sample_ids   instanceof Collection ? sample_ids   : [sample_ids]).collect   { "\"${it}\"" }.join(' ')
    def genomes_arg = (genome_files instanceof Collection ? genome_files : [genome_files]).collect { "\"${it}\"" }.join(' ')
    def beds_arg    = (bed_files    instanceof Collection ? bed_files    : [bed_files]).collect    { "\"${it}\"" }.join(' ')
    def cds_arg     = (cds_files    instanceof Collection ? cds_files    : [cds_files]).collect    { "\"${it}\"" }.join(' ')

    """
    python3 ${projectDir}/bin/calc_gene_content.py \
        --organelle "${organelle}" \
        --samples ${samples_arg} \
        --genomes ${genomes_arg} \
        --beds ${beds_arg} \
        --cds_files ${cds_arg}

    Rscript ${projectDir}/bin/plot_gene_content.R \
        --input "${organelle}_gene_content_long.tsv" \
        --organelle "${organelle}" \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
