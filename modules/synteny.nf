process SYNTENY {
    tag "Synteny_${organelle}"
    label 'process_medium'

    publishDir "${params.outdir}/synteny/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), val(sample_ids), path(genome_files)
    path plot_colors_csv
    path samples_table_csv

    output:
    path "${organelle}_synteny_genomes.tsv",                   emit: genomes_tsv
    path "${organelle}_synteny_links.tsv",                     emit: links_tsv
    path "${organelle}_synteny_pairwise.tsv",                  emit: pairwise_tsv
    path "${organelle}_synteny_summary.tsv",                   emit: summary_tsv
    path "${organelle}_synteny_*.*",           optional: true, emit: plots

    script:
    def samples_arg = (sample_ids   instanceof Collection ? sample_ids   : [sample_ids]).collect   { "\"${it}\"" }.join(' ')
    def genomes_arg = (genome_files instanceof Collection ? genome_files : [genome_files]).collect { "\"${it}\"" }.join(' ')

    """
    python3 ${projectDir}/bin/calc_synteny.py \
        --organelle "${organelle}" \
        --samples ${samples_arg} \
        --genomes ${genomes_arg} \
        --min-len ${params.synteny_min_len} \
        --min-identity ${params.synteny_min_identity} \
        --evalue ${params.synteny_evalue}

    Rscript ${projectDir}/bin/plot_synteny.R \
        --genomes "${organelle}_synteny_genomes.tsv" \
        --links "${organelle}_synteny_links.tsv" \
        --pairwise "${organelle}_synteny_pairwise.tsv" \
        --organelle "${organelle}" \
        --samples-table "${samples_table_csv}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
