process GENOME_MAP {
    tag "${meta.sample_id}_${meta.organelle}"
    label 'process_low'

    publishDir "${params.outdir}/genome_maps/${meta.organelle}", mode: 'copy'

    input:
    tuple val(meta), path(genome), path(cds), path(bed), path(ir_bed)
    path plot_colors_csv

    output:
    path "${meta.sample_id}_${meta.organelle}_genome_map.*", emit: map_plot

    script:
    """
    Rscript ${projectDir}/bin/plot_genome_map.R \
        --fasta "${genome}" \
        --cds "${cds}" \
        --bed "${bed}" \
        --ir-bed "${ir_bed}" \
        --sample-id "${meta.sample_id}" \
        --organelle "${meta.organelle}" \
        --gc-window ${params.map_gc_window} \
        --ir-min-len ${params.ir_min_len} \
        --ir-min-identity ${params.ir_min_identity} \
        --plot-colors "${plot_colors_csv}" \
        --plot-format "${params.plot_format}" \
        --plot-width ${params.plot_width} \
        --plot-height ${params.plot_height} \
        --plot-dpi ${params.plot_dpi}
    """
}
