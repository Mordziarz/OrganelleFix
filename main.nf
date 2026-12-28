nextflow.enable.dsl = 2

include { PREPARE_GENOME }                                                from './modules/prepare_genome'
include { ORIENT_GENOME }                                                 from './modules/orient_genome'
include { GENOME_QC; QC_SUMMARY }                                         from './modules/genome_qc'
include { RSCU_ANALYSIS }                                                 from './modules/rscu_analysis'
include { CODON_BIAS }                                                    from './modules/codon_bias'
include { TRANSGENOMES }                                                  from './modules/transgenomes'
include { SSR_ANALYSIS; SSR_SUMMARY }                                     from './modules/ssr_analysis'
include { REPEATS_ANALYSIS; REPEATS_SUMMARY }                             from './modules/repeats_analysis'
include { IR_BOUNDARIES; IR_SUMMARY; SSR_IR_SUMMARY; REPEATS_IR_SUMMARY } from './modules/ir_boundaries'
include { GENOME_MAP }                                                    from './modules/genome_map'
include { SYNTENY }                                                       from './modules/synteny'
include { GENE_CONTENT }                                                  from './modules/gene_content'
include { KAKS_ANALYSIS }                                                 from './modules/kaks_analysis'
include { PI_DIVERSITY }                                                  from './modules/pi_diversity'
include { PHYLOGENY }                                                     from './modules/phylogeny'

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

    def resolveOptionalFile = { String rawPath ->
        def p = rawPath.trim()
        def f = file(p)
        if (f.isFile()) return f
        def projFile = file("${projectDir}/${p}")
        if (projFile.isFile()) return projFile
        return null
    }

    def valid_modules = [
        'qc', 'rscu', 'codon_bias', 'transgenomes', 'ssr', 'repeats',
        'kaks', 'pi', 'ir', 'map', 'synteny', 'gene_content', 'phylogeny'
    ]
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
        if (params.run_codon_bias)   selected_modules << 'codon_bias'
        if (params.run_transgenomes) selected_modules << 'transgenomes'
        if (params.run_ssr)          selected_modules << 'ssr'
        if (params.run_repeats)      selected_modules << 'repeats'
        if (params.run_kaks)         selected_modules << 'kaks'
        if (params.run_pi)           selected_modules << 'pi'
        if (params.run_ir)           selected_modules << 'ir'
        if (params.run_map)          selected_modules << 'map'
        if (params.run_synteny)      selected_modules << 'synteny'
        if (params.run_gene_content) selected_modules << 'gene_content'
        if (params.run_phylogeny)    selected_modules << 'phylogeny'
    }

    def samples_table_file = resolveInputPath(params.samples_table.toString())
    def plot_colors_file   = resolveInputPath((params.plot_colors ?: "${projectDir}/assets/plot_colors.csv").toString())

    def orient_pt = (params.orient_ref_plastome   && params.orient_ref_plastome.toString().trim())   ? params.orient_ref_plastome.toString().trim()   : null
    def orient_mt = (params.orient_ref_mitogenome && params.orient_ref_mitogenome.toString().trim()) ? params.orient_ref_mitogenome.toString().trim() : null

    log.info """\
        ==============================================
        OrganelleFix v${workflow.manifest.version}
        ==============================================
        samples_table : ${samples_table_file}
        outdir        : ${params.outdir}
        modules       : ${selected_modules.toList().sort().join(', ')}
        orient_ref_pt : ${orient_pt ?: 'none'}
        orient_ref_mt : ${orient_mt ?: 'none'}
        plot_format   : ${params.plot_format} (${params.plot_width}x${params.plot_height}, ${params.plot_dpi} dpi)
        plot_colors   : ${plot_colors_file}
        ==============================================
        """.stripIndent()

    ch_samples_table = Channel.value(samples_table_file)
    ch_plot_colors   = Channel.value(plot_colors_file)

    def seen_pairs = Collections.synchronizedSet(new HashSet())
    def row_counter = new java.util.concurrent.atomic.AtomicInteger(0)

    input_ch = Channel
        .fromPath(samples_table_file, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (!row.sample_id || !row.organelle) {
                error "Invalid CSV row: required columns 'sample_id' and 'organelle' cannot be empty."
            }

            def sample_id = row.sample_id.trim()
            if (sample_id =~ /[\s,\/\\]/) {
                error "Invalid sample_id '${sample_id}': must not contain whitespace, commas, or path separators."
            }

            def organelle = row.organelle.trim().toLowerCase()
            if (!(organelle in ['plastome', 'mitogenome'])) {
                error "Invalid organelle '${row.organelle}' for sample '${sample_id}'. Expected 'plastome' or 'mitogenome'."
            }

            def pair_key = "${sample_id}::${organelle}"
            if (!seen_pairs.add(pair_key)) {
                error "Duplicate entry in samples_table for sample_id='${sample_id}' and organelle='${organelle}'."
            }

            def group = (row.comparison_group && row.comparison_group.trim()) ? row.comparison_group.trim() : 'Unassigned'

            def meta = [
                sample_id: sample_id,
                organelle: organelle,
                group    : group,
                row_idx  : row_counter.incrementAndGet()
            ]

            def fasta = (row.fasta_path && row.fasta_path.trim()) ? resolveInputPath(row.fasta_path) : file("${launchDir}/NO_FASTA_${sample_id}_${organelle}")
            def gbk   = (row.gbk_path   && row.gbk_path.trim())   ? resolveInputPath(row.gbk_path)   : file("${launchDir}/NO_GBK_${sample_id}_${organelle}")
            def bed   = (row.bed_path   && row.bed_path.trim())   ? resolveInputPath(row.bed_path)   : file("${launchDir}/NO_BED_${sample_id}_${organelle}")

            return tuple(meta, fasta, gbk, bed)
        }

    PREPARE_GENOME(input_ch)

    if (orient_pt || orient_mt) {
        ch_pt_raw = PREPARE_GENOME.out.genome_data.filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }
        ch_mt_raw = PREPARE_GENOME.out.genome_data.filter { meta, genome, cds, bed -> meta.organelle == 'mitogenome' }

        ch_to_orient   = Channel.empty()
        ch_pass_orient = Channel.empty()

        if (orient_pt) {
            def ref_pt_file = resolveOptionalFile(orient_pt)
            def ch_ref_pt
            if (ref_pt_file) {
                ch_ref_pt = Channel.value(ref_pt_file)
            } else {
                ch_ref_pt = ch_pt_raw
                    .toList()
                    .flatMap { items ->
                        if (items.isEmpty()) return []
                        def match = items.find { it[0].sample_id == orient_pt }
                        if (!match) {
                            error "Orientation reference '${orient_pt}' not found as a file or as a plastome sample_id."
                        }
                        return [match[1]]
                    }
                    .first()
            }

            ch_to_orient = ch_to_orient.mix(ch_pt_raw.combine(ch_ref_pt))
        } else {
            ch_pass_orient = ch_pass_orient.mix(ch_pt_raw)
        }

        if (orient_mt) {
            def ref_mt_file = resolveOptionalFile(orient_mt)
            def ch_ref_mt
            if (ref_mt_file) {
                ch_ref_mt = Channel.value(ref_mt_file)
            } else {
                ch_ref_mt = ch_mt_raw
                    .toList()
                    .flatMap { items ->
                        if (items.isEmpty()) return []
                        def match = items.find { it[0].sample_id == orient_mt }
                        if (!match) {
                            error "Orientation reference '${orient_mt}' not found as a file or as a mitogenome sample_id."
                        }
                        return [match[1]]
                    }
                    .first()
            }

            ch_to_orient = ch_to_orient.mix(ch_mt_raw.combine(ch_ref_mt))
        } else {
            ch_pass_orient = ch_pass_orient.mix(ch_mt_raw)
        }

        ORIENT_GENOME(ch_to_orient)
        ch_genome_data = ch_pass_orient.mix(ORIENT_GENOME.out.genome_data)
    } else {
        ch_genome_data = PREPARE_GENOME.out.genome_data
    }

    if ('qc' in selected_modules) {
        GENOME_QC(ch_genome_data)

        ch_qc_grouped = GENOME_QC.out.qc_files
            .groupTuple(by: 0)

        QC_SUMMARY(ch_qc_grouped, ch_plot_colors)
    }

    if ('rscu' in selected_modules) {
        ch_all_cds = ch_genome_data
            .map { meta, genome, cds, bed ->
                tuple("${meta.sample_id}_${meta.organelle}", cds)
            }
            .toList()
            .filter { list -> list.size() > 0 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple(sorted.collect { it[0] }, sorted.collect { it[1] })
            }

        RSCU_ANALYSIS(ch_all_cds, ch_plot_colors)
    }

    if ('transgenomes' in selected_modules) {
        ch_transgenomes_input = ch_genome_data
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

    def need_ir = ('ir' in selected_modules || 'ssr' in selected_modules || 'repeats' in selected_modules || 'map' in selected_modules)
    if (need_ir) {
        ch_plastome_ir = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }

        IR_BOUNDARIES(ch_plastome_ir)

        ch_ir_beds_list = IR_BOUNDARIES.out.regions_bed
            .map { sid, bed -> bed }
            .collect()

        if ('ir' in selected_modules) {
            IR_SUMMARY(
                IR_BOUNDARIES.out.sample_tsv.collect(),
                ch_plot_colors,
                ch_samples_table
            )
        }
    }

    if ('ssr' in selected_modules) {
        SSR_ANALYSIS(ch_genome_data)

        ch_ssr_grouped = SSR_ANALYSIS.out.sample_csv
            .groupTuple(by: 0)

        SSR_SUMMARY(ch_ssr_grouped, ch_plot_colors, ch_samples_table)

        ch_plastome_ssr_files = SSR_ANALYSIS.out.sample_csv
            .filter { it[0] == 'plastome' }
            .map { it[1] }
            .collect()

        SSR_IR_SUMMARY(
            ch_plastome_ssr_files,
            ch_ir_beds_list,
            IR_BOUNDARIES.out.sample_tsv.collect(),
            ch_plot_colors,
            ch_samples_table
        )
    }

    if ('repeats' in selected_modules) {
        REPEATS_ANALYSIS(ch_genome_data)

        ch_repeats_grouped = REPEATS_ANALYSIS.out.sample_csv
            .groupTuple(by: 0)

        REPEATS_SUMMARY(ch_repeats_grouped, ch_plot_colors, ch_samples_table)

        ch_plastome_rep_files = REPEATS_ANALYSIS.out.sample_csv
            .filter { it[0] == 'plastome' }
            .map { it[1] }
            .collect()

        REPEATS_IR_SUMMARY(
            ch_plastome_rep_files,
            ch_ir_beds_list,
            IR_BOUNDARIES.out.sample_tsv.collect(),
            ch_plot_colors,
            ch_samples_table
        )
    }

    if ('map' in selected_modules) {
        ch_pt_map = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }
            .map { meta, genome, cds, bed -> tuple(meta.sample_id, meta, genome, cds, bed) }
            .join(IR_BOUNDARIES.out.regions_bed, by: 0)
            .map { sid, meta, genome, cds, bed, ir_bed -> tuple(meta, genome, cds, bed, ir_bed) }

        ch_mt_map = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'mitogenome' }
            .map { meta, genome, cds, bed ->
                tuple(meta, genome, cds, bed, file("${launchDir}/NO_IR_BED_${meta.sample_id}"))
            }

        GENOME_MAP(ch_pt_map.mix(ch_mt_map), ch_plot_colors)
    }

    if ('synteny' in selected_modules) {
        ch_pt_syn = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }
            .map { meta, genome, cds, bed -> tuple(meta.row_idx, meta.sample_id, genome) }
            .toList()
            .filter { list -> list.size() >= 2 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple('plastome', sorted.collect { it[1] }, sorted.collect { it[2] })
            }

        ch_mt_syn = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'mitogenome' }
            .map { meta, genome, cds, bed -> tuple(meta.row_idx, meta.sample_id, genome) }
            .toList()
            .filter { list -> list.size() >= 2 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple('mitogenome', sorted.collect { it[1] }, sorted.collect { it[2] })
            }

        SYNTENY(ch_pt_syn.mix(ch_mt_syn), ch_plot_colors, ch_samples_table)
    }

    if ('gene_content' in selected_modules) {
        ch_pt_gc = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }
            .map { meta, genome, cds, bed -> tuple(meta.sample_id, genome, bed, cds) }
            .toList()
            .filter { list -> list.size() > 0 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple(
                    'plastome',
                    sorted.collect { it[0] },
                    sorted.collect { it[1] },
                    sorted.collect { it[2] },
                    sorted.collect { it[3] }
                )
            }

        ch_mt_gc = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'mitogenome' }
            .map { meta, genome, cds, bed -> tuple(meta.sample_id, genome, bed, cds) }
            .toList()
            .filter { list -> list.size() > 0 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple(
                    'mitogenome',
                    sorted.collect { it[0] },
                    sorted.collect { it[1] },
                    sorted.collect { it[2] },
                    sorted.collect { it[3] }
                )
            }

        GENE_CONTENT(ch_pt_gc.mix(ch_mt_gc), ch_plot_colors, ch_samples_table)
    }

    if ('kaks' in selected_modules || 'pi' in selected_modules || 'phylogeny' in selected_modules || 'codon_bias' in selected_modules) {
        ch_plastome_cds = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'plastome' }
            .map { meta, genome, cds, bed -> tuple(meta.sample_id, cds) }
            .toList()
            .filter { list -> list.size() > 0 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple('plastome', sorted.collect { it[0] }, sorted.collect { it[1] })
            }

        ch_mitogenome_cds = ch_genome_data
            .filter { meta, genome, cds, bed -> meta.organelle == 'mitogenome' }
            .map { meta, genome, cds, bed -> tuple(meta.sample_id, cds) }
            .toList()
            .filter { list -> list.size() > 0 }
            .map { list ->
                def sorted = list.sort { it[0] }
                tuple('mitogenome', sorted.collect { it[0] }, sorted.collect { it[1] })
            }

        ch_organelle_cds = ch_plastome_cds.mix(ch_mitogenome_cds)

        if ('codon_bias' in selected_modules) {
            CODON_BIAS(ch_organelle_cds, ch_plot_colors, ch_samples_table)
        }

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
