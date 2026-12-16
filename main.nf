nextflow.enable.dsl = 2

include { PREPARE_GENOME }                    from './modules/prepare_genome'
include { GENOME_QC; QC_SUMMARY }             from './modules/genome_qc'
include { RSCU_ANALYSIS }                     from './modules/rscu_analysis'
include { TRANSGENOMES }                      from './modules/transgenomes'
include { SSR_ANALYSIS; SSR_SUMMARY }         from './modules/ssr_analysis'
include { REPEATS_ANALYSIS; REPEATS_SUMMARY } from './modules/repeats_analysis'
include { KAKS_ANALYSIS }                     from './modules/kaks_analysis'
include { PI_DIVERSITY }                      from './modules/pi_diversity'
include { IR_BOUNDARIES; IR_SUMMARY }         from './modules/ir_boundaries'
include { GENOME_MAP }                        from './modules/genome_map'
include { PHYLOGENY }                         from './modules/phylogeny'

workflow {
    if (!params.samples_table) {
        error "Missing required parameter: --samples_table."
    }

    def resolveInputPath = { String rawPath ->
        def p = rawPath.trim()
        def f = file(p)
        if (f.exists()) return f
        def projFile = file("${projectDir}/${p}")
        if (projFile.exists()) return projFile
        error "Input file not found: '${p}' (checked '${f}' and '${projFile}')."
    }

    def valid_modules = ['qc', 'rscu', 'transgenomes', 'ssr', 'repeats', 'kaks', 'pi', 'ir', 'map', 'phylogeny']
    def selected_modules = [] as Set

    if (params.qc_only) {
        selected_modules = ['qc'] as Set
    } else if (params.modules && params.modules.toString().trim().toLowerCase() != 'all') {
        selected_modules = params.modules.toString()
            .split(',')
            .collect { it.trim().toLowerCase() }
            .findAll { it } as Set

        def unknown = selected_modules - valid_modules
        if (unknown) {
            error "Unknown module(s) in --modules: ${unknown.join(', ')}. Valid options: ${valid_modules.join(', ')} or 'all'."
        }
    } else {
        if (params.run_qc)           selected_modules << 'qc'
        if (params.run_rscu)         selected_modules << 'rscu'
        if (params.run_transgenomes) selected_modules << 'transgenomes'
        if (params.run_ssr)          selected_modules << 'ssr'
        if (params.run_repeats)      selected_modules << 'repeats'
        if (params.run_kaks)         selected_modules << 'kaks'
        if (params.run_pi)           selected_modules << 'pi'
        if (params.run_ir)           selected_modules << 'ir'
        if (params.run_map)          selected_modules << 'map'
        if (params.run_phylogeny)    selected_modules << 'phylogeny'
    }

    def samples_table_file = resolveInputPath(params.samples_table.toString())
    def plot_colors_file   = resolveInputPath((params.plot_colors ?: "${projectDir}/assets/plot_colors.csv").toString())

    log.info """\
        ==============================================
        OrganelleFix v${workflow.manifest.version}
        ==============================================
        samples_table : ${samples_table_file}
        outdir        : ${params.outdir}
        modules       : ${selected_modules.toList().sort().join(', ')}
        plot_format   : ${params.plot_format} (${params.plot_width}x${params.plot_height},${params.plot_dpi} dpi)
        plot_colors   : ${plot_colors_file}
        ==============================================
        """.stripIndent()

    ch_samples_table = Channel.value(samples_table_file)
    ch_plot_colors   = Channel.value(plot_colors_file)

    input_ch = Channel
        .fromPath(samples_table_file, checkIfExists: true)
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

            def fasta = (row.fasta_path && row.fasta_path.trim()) ? resolveInputPath(row.fasta_path) : file("${launchDir}/NO_FASTA_${sample_id}_${organelle}")
            def gbk   = (row.gbk_path   && row.gbk_path.trim())   ? resolveInputPath(row.gbk_path)   : file("${launchDir}/NO_GBK_${sample_id}_${organelle}")
            def bed   = (row.bed_path   && row.bed_path.trim())   ? resolveInputPath(row.bed_path)   : file("${launchDir}/NO_BED_${sample_id}_${organelle}")

            return tuple(meta, fasta, gbk, bed)
        }

    PREPARE_GENOME(input_ch)

    if ('qc' in selected_modules) {
        GENOME_QC(PREPARE_GENOME.out.genome_data)

        ch_qc_grouped = GENOME_QC.out.qc_files
            .groupTuple(by: 0)

        QC_SUMMARY(ch_qc_grouped, ch_plot_colors)
    }

    if ('rscu' in selected_modules) {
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

    if ('transgenomes' in selected_modules) {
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

    if ('ssr' in selected_modules) {
        SSR_ANALYSIS(PREPARE_GENOME.out.genome_data)

        ch_ssr_grouped = SSR_ANALYSIS.out.sample_csv
            .groupTuple(by: 0)

        SSR_SUMMARY(ch_ssr_grouped, ch_plot_colors, ch_samples_table)
    }

    if ('repeats' in selected_modules) {
        REPEATS_ANALYSIS(PREPARE_GENOME.out.genome_data)

        ch_repeats_grouped = REPEATS_ANALYSIS.out.sample_csv
            .groupTuple(by: 0)

        REPEATS_SUMMARY(ch_repeats_grouped, ch_plot_colors, ch_samples_table)
    }

    if ('ir' in selected_modules) {
        ch_plastome_ir = PREPARE_GENOME.out.genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }

        IR_BOUNDARIES(ch_plastome_ir)
        IR_SUMMARY(
            IR_BOUNDARIES.out.sample_tsv.collect(),
            IR_BOUNDARIES.out.junction_genes_tsv.collect(),
            ch_plot_colors,
            ch_samples_table
        )
    }

    if ('map' in selected_modules) {
        GENOME_MAP(PREPARE_GENOME.out.genome_data, ch_plot_colors)
    }

    if ('kaks' in selected_modules || 'pi' in selected_modules || 'phylogeny' in selected_modules) {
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

        if ('kaks' in selected_modules) {
            ch_kaks_input = ch_organelle_cds
                .filter { organelle, sample_ids, cds_files -> sample_ids.size() >= 2 }

            KAKS_ANALYSIS(ch_kaks_input, ch_plot_colors, ch_samples_table)
        }

        if ('pi' in selected_modules) {
            ch_pi_input = ch_organelle_cds
                .filter { organelle, sample_ids, cds_files -> sample_ids.size() >= 2 }

            PI_DIVERSITY(ch_pi_input, ch_plot_colors)
        }

        if ('phylogeny' in selected_modules) {
            ch_phylo_input = ch_organelle_cds
                .filter { organelle, sample_ids, cds_files -> sample_ids.size() >= 3 }

            PHYLOGENY(ch_phylo_input, ch_plot_colors, ch_samples_table)
        }
    }
}
