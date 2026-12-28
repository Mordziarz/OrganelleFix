process CODON_BIAS {
    tag "CodonBias_${organelle}"
    label 'process_low'

    publishDir "${params.outdir}/codon_bias/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), val(sample_ids), path(cds_files)
    path plot_colors_csv
    path samples_table_csv

    output:
    path "${organelle}_codon_bias_per_gene.tsv",           emit: per_gene_tsv
    path "${organelle}_codon_bias_summary.tsv",            emit: summary_tsv
    path "${organelle}_enc_plot.*",        optional: true, emit: enc_plot
    path "${organelle}_neutrality_plot.*", optional: true, emit: neutrality_plot
    path "${organelle}_pr2_bias_plot.*",   optional: true, emit: pr2_plot
    path "${organelle}_enc_ratio_dist.*",  optional: true, emit: enc_ratio_plot

    script:
    def samples_arg  = (sample_ids instanceof Collection ? sample_ids : [sample_ids]).collect { "\"${it}\"" }.join(' ')
    def cds_arg      = (cds_files  instanceof Collection ? cds_files  : [cds_files]).collect  { "\"${it}\"" }.join(' ')
    def genetic_code = (organelle == 'plastome') ? params.qc_plastome_code : params.qc_mitogenome_code

    """
    python3 ${projectDir}/bin/calc_codon_bias.py \
        --organelle "${organelle}" \
        --samples ${samples_arg} \
        --cds_files ${cds_arg} \
        --genetic-code ${genetic_code} \
        --min-len ${params.codon_min_len}

    Rscript ${projectDir}/bin/plot_codon_bias.R \
        --input "${organelle}_codon_bias_per_gene.tsv" \
        --organelle "${organelle}" \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
