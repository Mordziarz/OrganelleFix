process PHYLOGENY {
    tag "Phylogeny_${organelle}"
    label 'process_high'

    publishDir "${params.outdir}/phylogeny/${organelle}", mode: 'copy'

    input:
    tuple val(organelle), val(sample_ids), path(cds_files)
    path plot_colors_csv
    path samples_table_csv

    output:
    path "${organelle}_supermatrix.fasta",                 emit: alignment_file
    path "${organelle}_partitions.nex",   optional: true,  emit: partitions
    path "${organelle}_phylogeny_genes.tsv",               emit: gene_summary
    path "*.treefile",                    optional: true,  emit: tree_file
    path "*.iqtree",                      optional: true,  emit: report
    path "*.log",                         optional: true,  emit: iqtree_log
    path "${organelle}_phylogeny_tree.*", optional: true,  emit: tree_plot

    script:
    def samples_arg  = (sample_ids instanceof Collection ? sample_ids : [sample_ids]).collect { "\"${it}\"" }.join(' ')
    def cds_arg      = (cds_files  instanceof Collection ? cds_files  : [cds_files]).collect  { "\"${it}\"" }.join(' ')
    def outgroup_val = (organelle == 'plastome') ? params.outgroup_plastome : params.outgroup_mitogenome
    def outgroup_arg = outgroup_val ? "--outgroup \"${outgroup_val}\"" : ""
    def part_arg     = (params.containsKey('phylo_partitioned') && params.phylo_partitioned) ? "--partitioned" : ""
    def genetic_code = (organelle == 'plastome') ? params.qc_plastome_code : params.qc_mitogenome_code

    """
    python3 ${projectDir}/bin/build_phylogeny.py \
        --organelle "${organelle}" \
        --samples ${samples_arg} \
        --cds_files ${cds_arg} \
        --genetic-code ${genetic_code} \
        --min-occupancy ${params.phylo_min_occupancy} \
        --model "${params.iqtree_model}" \
        --bootstrap ${params.iqtree_bootstrap} \
        --threads ${task.cpus} \
        ${part_arg} \
        ${outgroup_arg}

    if [ -s "${organelle}_iqtree.treefile" ]; then
        Rscript ${projectDir}/bin/plot_tree.R \
            --tree "${organelle}_iqtree.treefile" \
            --organelle "${organelle}" \
            --samples-table "${samples_table_csv}" \
            --plot-colors "${plot_colors_csv}" \
            --plot-format "${params.plot_format}" \
            --plot-width ${params.plot_width} \
            --plot-height ${params.plot_height} \
            --plot-dpi ${params.plot_dpi}
    fi
    """
}
