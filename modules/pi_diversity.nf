process PI_DIVERSITY {
    tag "Pi_${organelle}"
    label 'process_medium'

    publishDir "${params.outdir}/pi_diversity/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), val(sample_ids), path(cds_files)
    path plot_colors_csv

    output:
    path "${organelle}_pi_diversity.tsv",                      emit: summary_tsv
    path "${organelle}_pi_hotspots.tsv",       optional: true, emit: hotspots_tsv
    path "${organelle}_pi_sliding_window.tsv", optional: true, emit: sliding_window_tsv
    path "${organelle}_pi_gene_windows.tsv",   optional: true, emit: gene_windows_tsv
    path "${organelle}_pi_*.*",                optional: true, emit: plots
    path "per_gene_sliding_windows",           optional: true, emit: per_gene_plots

    script:
    def samples_arg  = sample_ids.collect { "\"${it}\"" }.join(' ')
    def cds_arg      = cds_files.collect  { "\"${it}\"" }.join(' ')
    def genetic_code = (organelle == 'plastome') ? params.qc_plastome_code : params.qc_mitogenome_code

    """
    python3 ${projectDir}/bin/calc_pi.py \
        --organelle "${organelle}" \
        --samples ${samples_arg} \
        --cds_files ${cds_arg} \
        --genetic-code ${genetic_code} \
        --min-occupancy ${params.pi_min_occupancy} \
        --window-size ${params.pi_window_size} \
        --step-size ${params.pi_step_size} \
        --gene-window ${params.pi_gene_window} \
        --gene-step ${params.pi_gene_step} \
        --threads ${task.cpus}

    Rscript ${projectDir}/bin/plot_pi.R \
        --input "${organelle}_pi_diversity.tsv" \
        --window-input "${organelle}_pi_sliding_window.tsv" \
        --gene-window-input "${organelle}_pi_gene_windows.tsv" \
        --organelle "${organelle}" \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
