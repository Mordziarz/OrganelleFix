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
    Rscript ${projectDir}/bin/run_transgenomes.R \
        --mt-fasta "${mt_fasta}" \
        --mt-bed "${mt_bed}" \
        --pt-fasta "${pt_fasta}" \
        --pt-bed "${pt_bed}" \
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
