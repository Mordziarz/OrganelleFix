process ORIENT_GENOME {
    tag "${meta.sample_id}_${meta.organelle}"
    label 'process_low'

    publishDir "${params.outdir}/oriented_genomes/${meta.organelle}", mode: 'copy'

    input:
    tuple val(meta), path(genome), path(cds), path(bed), path(ref_fasta, stageAs: 'orient_reference.fasta')

    output:
    tuple val(meta),
          path("${meta.sample_id}_${meta.organelle}_oriented_genome.fasta"),
          path("${meta.sample_id}_${meta.organelle}_oriented_CDS.fasta"),
          path("${meta.sample_id}_${meta.organelle}_oriented_annotations.bed"), emit: genome_data
    path "${meta.sample_id}_${meta.organelle}_orientation_report.tsv",          emit: report

    script:
    """
    python3 ${projectDir}/bin/orient_genome.py \
        --fasta "${genome}" \
        --bed "${bed}" \
        --cds "${cds}" \
        --reference "orient_reference.fasta" \
        --sample-id "${meta.sample_id}" \
        --organelle "${meta.organelle}" \
        --anchor-len ${params.orient_anchor_len} \
        --min-identity ${params.orient_min_identity} \
        --min-hit-len ${params.orient_min_hit_len} \
        --out-fasta "${meta.sample_id}_${meta.organelle}_oriented_genome.fasta" \
        --out-cds "${meta.sample_id}_${meta.organelle}_oriented_CDS.fasta" \
        --out-bed "${meta.sample_id}_${meta.organelle}_oriented_annotations.bed" \
        --out-report "${meta.sample_id}_${meta.organelle}_orientation_report.tsv"
    """
}