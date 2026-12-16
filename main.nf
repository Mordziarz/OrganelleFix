nextflow.enable.dsl = 2

include { PREPARE_GENOME }                    from './modules/prepare_genome'
include { GENOME_QC; QC_SUMMARY }             from './modules/genome_qc'
include { RSCU_ANALYSIS }                     from './modules/rscu_analysis'
include { TRANSGENOMES }                      from './modules/transgenomes'
include { SSR_ANALYSIS; SSR_SUMMARY }         from './modules/ssr_analysis'
include { REPEATS_ANALYSIS; REPEATS_SUMMARY } from './modules/repeats_analysis'
include { KAKS_ANALYSIS }                     from './modules/kaks_analysis'
include { PHYLOGENY }                         from './modules/phylogeny'

workflow {
    if (!params.samples_table) {
        error "Missing required parameter: --samples_table."
    }

    log.info """\
        ==============================================
        OrganelleFix v${workflow.manifest.version}
        ==============================================
        samples_table : ${params.samples_table}
        outdir        : ${params.outdir}
        mode          : ${params.qc_only ? 'QC ONLY (--qc_only)' : 'FULL / MODULAR'}
        modules       : qc=${params.run_qc || params.qc_only}, rscu=${!params.qc_only && params.run_rscu}, transgenomes=${!params.qc_only && params.run_transgenomes}, ssr=${!params.qc_only && params.run_ssr}, repeats=${!params.qc_only && params.run_repeats}, kaks=${!params.qc_only && params.run_kaks}, phylogeny=${!params.qc_only && params.run_phylogeny}
        plot_format   : ${params.plot_format} (${params.plot_width}x${params.plot_height}, ${params.plot_dpi} dpi)
        plot_colors   : ${params.plot_colors}
        ==============================================
        """.stripIndent()

    ch_samples_table = Channel.value(file(params.samples_table, checkIfExists: true))
    ch_plot_colors   = Channel.value(
        file(params.plot_colors ?: "${projectDir}/assets/plot_colors.csv", checkIfExists: true)
    )

    input_ch = Channel
        .fromPath(params.samples_table, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (!row.sample_id || !row.organelle) {
                error "Invalid CSV row: required columns 'sample_id' and 'organelle' cannot be empty."
            }

            def sample_id = row.sample_id.trim()
            def organelle = row.organelle.trim().toLowerCase()
            if (!(organelle in ['plastome', 'mitogenome'])) {
                error "Invalid organelle '${row.organelle}' for sample '${sample_id}'. Expected 'plastome' or 'mitogenome'."
            }

            def group = (row.comparison_group && row.comparison_group.trim()) ? row.comparison_group.trim() : 'Unassigned'

            def meta = [
                sample_id: sample_id,
                organelle: organelle,
                group    : group
            ]

            def fasta = (row.fasta_path && row.fasta_path.trim()) ? file(row.fasta_path.trim(), checkIfExists: true) : file("${launchDir}/NO_FASTA_${sample_id}_${organelle}")
            def gbk   = (row.gbk_path   && row.gbk_path.trim())   ? file(row.gbk_path.trim(),   checkIfExists: true) : file("${launchDir}/NO_GBK_${sample_id}_${organelle}")
            def bed   = (row.bed_path   && row.bed_path.trim())   ? file(row.bed_path.trim(),   checkIfExists: true) : file("${launchDir}/NO_BED_${sample_id}_${organelle}")

            return tuple(meta, fasta, gbk, bed)
        }

    PREPARE_GENOME(input_ch)

    if (params.run_qc || params.qc_only) {
        GENOME_QC(PREPARE_GENOME.out.genome_data)

        ch_qc_grouped = GENOME_QC.out.qc_files
            .groupTuple(by: 0)

        QC_SUMMARY(ch_qc_grouped, ch_plot_colors)
    }

    if (!params.qc_only) {

        // 4a. RSCU analysis
        if (params.run_rscu) {
            ch_all_cds = PREPARE_GENOME.out.genome_data
                .map { meta, genome, cds, bed ->
                    tuple("${meta.sample_id}_${meta.organelle}", cds)
                }
                .toList()
                .filter { list -> list.size() > 0 }
                .map { list ->
                    def sorted = list.sort { it[0] }
                    tuple(sorted.collect { it[0] }, sorted.collect { it[1] })
                }

            RSCU_ANALYSIS(ch_all_cds)
        }

        if (params.run_transgenomes) {
            ch_transgenomes_input = PREPARE_GENOME.out.genome_data
                .map { meta, genome, cds, bed -> tuple(meta.sample_id, meta.organelle, genome, bed) }
                .groupTuple(by: 0)
                .filter { sample_id, organelles, genomes, beds ->
                    organelles.contains('plastome') && organelles.contains('mitogenome')
                }
                .map { sample_id, organelles, genomes, beds ->
                    def pt_idx = organelles.indexOf('plastome')
                    def mt_idx = organelles.indexOf('mitogenome')
                    tuple(sample_id, genomes[mt_idx], beds[mt_idx], genomes[pt_idx], beds[pt_idx])
                }

            TRANSGENOMES(ch_transgenomes_input, ch_plot_colors)
        }

        if (params.run_ssr) {
            SSR_ANALYSIS(PREPARE_GENOME.out.genome_data)

            ch_ssr_grouped = SSR_ANALYSIS.out.sample_csv
                .groupTuple(by: 0)

            SSR_SUMMARY(ch_ssr_grouped, ch_plot_colors, ch_samples_table)
        }

        if (params.run_repeats) {
            REPEATS_ANALYSIS(PREPARE_GENOME.out.genome_data)

            ch_repeats_grouped = REPEATS_ANALYSIS.out.sample_csv
                .groupTuple(by: 0)

            REPEATS_SUMMARY(ch_repeats_grouped, ch_plot_colors, ch_samples_table)
        }

        ch_plastome_cds = PREPARE_GENOME.out.genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }
            .map { meta, genome, cds, bed -> tuple(meta.sample_id, cds) }
            .toList()
            .filter { list -> list.size() > 0 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple('plastome', sorted.collect { it[0] }, sorted.collect { it[1] })
            }

        ch_mitogenome_cds = PREPARE_GENOME.out.genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'mitogenome' }
            .map { meta, genome, cds, bed -> tuple(meta.sample_id, cds) }
            .toList()
            .filter { list -> list.size() > 0 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple('mitogenome', sorted.collect { it[0] }, sorted.collect { it[1] })
            }

        ch_organelle_cds = ch_plastome_cds.mix(ch_mitogenome_cds)

        if (params.run_kaks) {
            ch_kaks_input = ch_organelle_cds
                .filter { organelle, sample_ids, cds_files -> sample_ids.size() >= 2 }

            KAKS_ANALYSIS(ch_kaks_input, ch_plot_colors, ch_samples_table)
        }

        if (params.run_phylogeny) {
            ch_phylo_input = ch_organelle_cds
                .filter { organelle, sample_ids, cds_files -> sample_ids.size() >= 3 }

            PHYLOGENY(ch_phylo_input)
        }
    }
}
