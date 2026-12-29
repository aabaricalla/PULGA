#!/usr/bin/env nextflow
/*
================================================================================
 PULGA (Protein-guided Unreferenced Long-read Genome Assembler) v1.3.0
 Pipeline Nextflow DSL2 para Ensamblaje, Curación y Anotación de Genomas Organelares
 Compatible con Nextflow 24.04+ y 25.10.3+
================================================================================
*/

nextflow.enable.dsl = 2

// ── Incluir Módulos DSL2 ─────────────────────────────────────────────────────
include { CHECK_SIFS                    } from './modules/local/check_sifs'
include { VALIDATE_INPUTS               } from './modules/local/validate_inputs'
include { DOWNLOAD_ENA                  } from './modules/local/download_ena'
include { DOWNLOAD_SRA                  } from './modules/local/download_sra'
include { PARTIAL_FETCH_ENA as PARTIAL_FETCH_ENA_S1;
          PARTIAL_FETCH_ENA as PARTIAL_FETCH_ENA_S2;
          PARTIAL_FETCH_ENA as PARTIAL_FETCH_ENA_S3;
          PARTIAL_CHECK_DEPTH as PARTIAL_CHECK_DEPTH_S1;
          PARTIAL_CHECK_DEPTH as PARTIAL_CHECK_DEPTH_S2;
          PARTIAL_CHECK_DEPTH as PARTIAL_CHECK_DEPTH_S3 } from './modules/local/partial_download'
include { READ_STATS_INITIAL;
          READ_STATS_FILTERED;
          COMPARE_READ_STATS;
          RUN_NANOPLOT                  } from './modules/local/read_stats'
include { ANALYZE_DIAMOND_HITS          } from './modules/local/diamond_analysis'
include { DIAMOND_BLASTX; FILTER_DIAMOND } from './modules/local/diamond'
include { DIAMOND_ALIGN_ASSEMBLY; FILTER_ASSEMBLY } from './modules/local/filter_assembly'
include { FIRST_ASSEMBLY_HIFIASM        } from './modules/local/assemble_hifiasm'
include { FIRST_ASSEMBLY_FLYE           } from './modules/local/assemble_flye'
include { FIRST_ASSEMBLY_AUTOCYCLER     } from './modules/local/assemble_autocycler'
include { MINIMAP2_SELF_ALIGNMENT; CIRCULARIZE_ASSEMBLY } from './modules/local/circularize'
include { MEDAKA_POLISH                 } from './modules/local/polishing'
include { ANNOTATE_ASSEMBLY;
          PLOT_MITOS_ANNOTATION         } from './modules/local/mitos'
include { ANNOTATE_MITOFINDER;
          ANNOTATE_MITOFINDER as ANNOTATE_MITOFINDER_CURATED } from './modules/local/mitofinder'
include { COMPARE_ANNOTATIONS           } from './modules/local/annotation_compare'
include { ROTATE_ASSEMBLY               } from './modules/local/rotate_and_shift'
include { BUSCORG_PREPARE_CANDIDATES;
          BUSCORG_DIAMOND_SEARCH;
          BUSCORG_EVALUATE;
          BUSCORG_PLOT                  } from './modules/local/buscorg'
include { MAP_ORIGINAL_TO_ASSEMBLY;
          SAM_TO_SORTED_BAM_ASSEMBLY;
          CALCULATE_DEPTH;
          COUNT_MAPPED_READS;
          CALCULATE_ASSEMBLY_STATS      } from './modules/local/depth'
include { GBDRAW_PLOT                   } from './modules/local/gbdraw'
include { RUN_BANDAGE_INFO              } from './modules/local/bandage'
include { CHECK_GENE_ORDER              } from './modules/local/gene_order'
include { DOWNLOAD_REFERENCE_MITOGENOME;
          COMPARE_ASSEMBLY_TO_REFERENCE;
          PARSE_REFERENCE_COMPARISON;
          COMPARE_ASSEMBLY_DNADIFF;
          COMPARE_ASSEMBLY_NUCDIFF      } from './modules/local/reference_compare'
include { DOWNLOAD_HOST_MITOGENOME;
          MAP_TO_HOST;
          HOST_SAM_TO_BAM               } from './modules/local/host_mapping'
include { MAP_DRAFT_TO_ASSEMBLY;
          SAM_TO_SORTED_BAM_DRAFT;
          CORRECT_HOMOPOLYMER_FRAMESHIFTS;
          ANNOTATE_CURATED_ASSEMBLY;
          PLOT_MITOS_ANNOTATION_CURATED } from './modules/local/homopolymer_curation'
include { GENERATE_FINAL_REPORT         } from './modules/local/report'
include { BAM_CONTINUITY_AUDIT          } from './modules/local/bam_audit'
include { MERGE_ANNOTATIONS             } from './modules/local/merge_annotations'
include { COHORT_SUMMARY                } from './modules/local/cohort_summary'
include { BUSCORG_ONLY                  } from './subworkflows/local/buscorg_only'
include { ANNOTATE_ONLY                 } from './subworkflows/local/annotate_only'

// ── Funciones Auxiliares ─────────────────────────────────────────────────────
def normalize_null_token(val) {
    if (!val) return ""
    def s = val.toString().trim()
    if (s == "" || s.toLowerCase() in ["-", "na", "nan", "none", "null"]) {
        return ""
    }
    return s
}

def get_sample_id(row) {
    def especie = row.especie ? row.especie.trim().replaceAll(" ", "_") : "sample"
    def sra = normalize_null_token(row.proyectoSRA)
    return sra ? "${especie}_${sra}" : "${especie}"
}

def get_clado_dir(clado) {
    if (!clado) return "unclassified"
    def clado_str = clado.trim()
    def match = (clado_str =~ /(?i)clado[_\s]?([1-5C])/)
    if (match) {
        return "clado_${match[0][1].toUpperCase()}"
    } else if (clado_str.toUpperCase() ==~ /^[1-5C]$/) {
        return "clado_${clado_str.toUpperCase()}"
    }
    return "unclassified"
}

def resolve_diamond_db(meta) {
    // 1. Si el usuario especificó explícitamente --protein_db, fallar si no existe (sin fallback silencioso)
    if (params.protein_db && params.protein_db.toString().trim() != "") {
        def p_raw = params.protein_db.toString().trim()
        for (cand in [file(p_raw), file("${projectDir}/${p_raw}")]) {
            if (cand.exists() && cand.isFile()) return cand
        }
        error "ERROR: --protein_db '${p_raw}' fue especificado explícitamente pero no existe (muestra '${meta.id}')."
    }
    // 2. Si la tabla de muestras especificó base_datos_proteica, fallar si no existe (sin fallback silencioso)
    if (meta.base_datos_proteica && meta.base_datos_proteica.trim() != "") {
        def m_raw = meta.base_datos_proteica.trim()
        for (cand in [file(m_raw), file("${projectDir}/${m_raw}")]) {
            if (cand.exists() && cand.isFile()) return cand
        }
        error "ERROR: base_datos_proteica '${m_raw}' indicada para '${meta.id}' no existe."
    }
    // 3. Resolución automática por clado -> pan-Nematoda
    def candidates = []
    if (meta.clado_dir && meta.clado_dir != "unclassified") {
        candidates.add(file("${projectDir}/resources/databases/${meta.clado_dir}_pcgs.dmnd"))
    }
    candidates.add(file("${projectDir}/resources/databases/nematoda_all_clades_pcgs.dmnd"))
    candidates.add(file("${projectDir}/resources/mt_prot.dmnd"))
    for (cand in candidates) {
        if (cand.exists() && cand.isFile()) return cand
    }
    error "No se encontró ninguna base de datos proteica DIAMOND válida para la muestra '${meta.id}'."
}

def find_existing_fastq(meta, outdir) {
    if (meta.fastq_path && meta.fastq_path != "") {
        def f = file(meta.fastq_path)
        if (!f.exists()) {
            f = file("${projectDir}/${meta.fastq_path}")
        }
        if (f.exists() && f.isFile() && f.size() > 100) return f
        error "ERROR: FASTQ local especificado para '${meta.id}' no existe o está vacío (<=100 bytes): '${meta.fastq_path}'."
    }
    if (!params.reuse_existing_outputs) {
        return null
    }
    def candidates = [
        file("${outdir}/data/${meta.id}/${meta.id}.fq.gz"),
        file("${outdir}/data/${meta.id}/${meta.id}.fastq.gz"),
        file("${outdir}/data/${meta.id}/${meta.id}.fq"),
        file("${outdir}/data/${meta.id}/${meta.id}.fastq")
    ]
    if (meta.proyectoSRA) {
        candidates.addAll([
            file("${outdir}/data/${meta.especie}_ONT_${meta.proyectoSRA}/${meta.especie}_ONT_${meta.proyectoSRA}.fq.gz"),
            file("${outdir}/data/${meta.especie}_ONT_${meta.proyectoSRA}/${meta.especie}_ONT_${meta.proyectoSRA}.fastq.gz"),
            file("${outdir}/data/${meta.especie}_PACBIO_${meta.proyectoSRA}/${meta.especie}_PACBIO_${meta.proyectoSRA}.fq.gz"),
            file("${outdir}/data/${meta.especie}_PACBIO_${meta.proyectoSRA}/${meta.especie}_PACBIO_${meta.proyectoSRA}.fastq.gz"),
            file("${outdir}/data/${meta.proyectoSRA}.fastq.gz"),
            file("${outdir}/data/${meta.proyectoSRA}.fq.gz")
        ])
    }
    for (cand in candidates) {
        if (cand.exists() && cand.isFile() && cand.size() > 100) return cand
    }
    return null
}

def find_existing_reference(meta, outdir) {
    if (!params.reuse_existing_outputs) {
        return null
    }
    // Si el usuario especificó una referencia explícita nueva, no reutilizar ciegamente archivos genéricos previos
    if (meta.referencia && meta.referencia != "") {
        return null
    }
    def paths_to_check = [
        "${outdir}/${meta.clado_dir}/${meta.id}"
    ]
    if (meta.proyectoSRA) {
        paths_to_check.add("${outdir}/${meta.clado_dir}/${meta.especie}_ONT_${meta.proyectoSRA}")
        paths_to_check.add("${outdir}/${meta.clado_dir}/${meta.especie}_PACBIO_${meta.proyectoSRA}")
    }
    for (base_dir in paths_to_check) {
        for (sub in ["13_reference_comparison", ""]) {
            def d = sub ? "${base_dir}/${sub}" : base_dir
            def fasta = file("${d}/reference_mitogenome.fasta")
            def gb    = file("${d}/reference_mitogenome.gb")
            def gff   = file("${d}/reference_mitogenome.gff")
            if (fasta.exists() && fasta.size() > 50 && gb.exists() && gb.size() > 50 && gff.exists() && gff.size() > 50) {
                return [fasta, gb, gff]
            }
        }
    }
    return null
}

def find_existing_host_ref(hospedador, outdir) {
    if (!params.reuse_existing_outputs) {
        return null
    }
    def cand = file("${outdir}/data/host_references/${hospedador}_mitogenome.fasta")
    if (cand.exists() && cand.size() > 50) return cand
    return null
}

def find_existing_initial_stats(meta, outdir) {
    if (!params.reuse_existing_outputs) {
        return null
    }
    for (sub in ["01_read_stats", ""]) {
        def d = sub ? "${outdir}/${meta.clado_dir}/${meta.id}/${sub}" : "${outdir}/${meta.clado_dir}/${meta.id}"
        def pdf = file("${d}/${meta.id}_initial_read_stats.pdf")
        def tsv = file("${d}/${meta.id}_initial_read_stats.tsv")
        if (pdf.exists() && pdf.size() > 100 && tsv.exists() && tsv.size() > 20) {
            return [pdf, tsv]
        }
    }
    return null
}

// ── Flujo de Trabajo Principal ───────────────────────────────────────────────
workflow {
    // Validación temprana (fail-fast) de parámetros de control críticos
    def run_mode = (params.mode ?: 'all').toString().toLowerCase()
    if (!(run_mode in ['all', 'annotate', 'buscorg'])) {
        error "ERROR: --mode '${run_mode}' inválido. Opciones implementadas: 'all', 'annotate', 'buscorg'."
    }
    if (!(params.assembler in ['autocycler', 'flye', 'hifiasm'])) {
        error "ERROR: --assembler '${params.assembler}' inválido. Opciones permitidas: 'autocycler', 'flye', 'hifiasm'."
    }
    if (!(params.annotator in ['mitos', 'mitofinder', 'both'])) {
        error "ERROR: --annotator '${params.annotator}' inválido. Opciones permitidas: 'mitos', 'mitofinder', 'both'."
    }
    if (!(params.rotation_annotator in ['mitos', 'mitofinder'])) {
        error "ERROR: --rotation_annotator '${params.rotation_annotator}' inválido. Opciones permitidas: 'mitos', 'mitofinder'."
    }

    log.info """
    ============================================================================
     P U L G A   v1.3.0   (Nextflow DSL2 Organellar Genome Pipeline)
     Protein-guided Unreferenced Long-read Genome Assembler · iB3 (UBA-CONICET)
    ============================================================================
     Execution Mode      : ${run_mode}
     Samples Table       : ${params.samples_table}
     Direct FASTA        : ${params.fasta ?: 'N/A'}
     Output Dir          : ${params.outdir}
     SIF Dir             : ${params.sif_dir}
     Assembler           : ${params.assembler}
     Polishing           : ${params.polishing} (Mode: ${params.medaka_mode})
     NUMT Filter         : ${params.filter_numts} (len>=${params.numt_min_read_len}, cov<${params.numt_max_cov_frac})
     BAM Continuity Audit: ${params.enable_bam_audit} (Curate whole: ${params.curate_whole_assembly})
     Annotator           : ${params.annotator} (Merge+.tbl: ${params.merge_annotations}, Rotation: ${params.rotation_gene})
     BUSCOrg             : ${params.enable_buscorg} (Lineage: ${params.buscorg_lineage})
     Cohort Summary      : ${params.enable_cohort_summary}
    ============================================================================
    """.stripIndent()

    // 0. Verificación y auto-descarga modular de imágenes SIF (se omite en -profile docker)
    if (params.use_docker_images) {
        ch_sifs_ready = Channel.value(true)
    } else {
        CHECK_SIFS()
        ch_sifs_ready = CHECK_SIFS.out.ready
    }

    // ── Modos independientes ligeros (estilo MitoZ: --mode buscorg / --mode annotate) ──
    if (run_mode in ['buscorg', 'annotate']) {
        if (!params.fasta) {
            error "ERROR: --mode '${run_mode}' requiere especificar --fasta <ruta_ensamble.fasta>."
        }
        def in_fa = file(params.fasta, checkIfExists: true)
        def no_peptides = file("${projectDir}/resources/NO_PEPTIDES")
        def meta_direct = [
            id          : params.sample_id ?: in_fa.baseName,
            especie     : params.species ?: in_fa.baseName,
            clado       : params.clade ?: 'unclassified',
            clado_dir   : get_clado_dir(params.clade ?: 'unclassified'),
            proyectoSRA : ''
        ]
        ch_direct = ch_sifs_ready.map { tuple(meta_direct, in_fa) }
        ch_direct_db = ch_sifs_ready.map { resolve_diamond_db(meta_direct) }
        if (run_mode == 'buscorg') {
            ch_b_in = ch_direct.map { meta, fa -> tuple(meta, fa, no_peptides) }
            BUSCORG_ONLY(ch_b_in, ch_direct_db)
        } else {
            ANNOTATE_ONLY(ch_direct, ch_direct_db)
        }
        return
    }

    if (params.singularity_bind && params.singularity_bind.toString().trim() != "") {
        log.info "[SINGULARITY] Bind montado explícitamente: ${params.singularity_bind}"
    }

    // 1. Validar tabla de muestras y preflight (bloqueado por CHECK_SIFS)
    ch_samples_tsv = Channel.fromPath(params.samples_table, checkIfExists: true)
    VALIDATE_INPUTS(ch_sifs_ready, ch_samples_tsv)
    ch_preflight_gate = VALIDATE_INPUTS.out.ok.first()

    // 2. Parsear muestras desde TSV (bloqueado hasta aprobar VALIDATE_INPUTS)
    ch_raw_parsed = Channel
        .fromPath(params.samples_table, checkIfExists: true)
        .splitCsv(sep: '\t', header: true)
        .filter { row -> row.especie && !row.especie.trim().startsWith('#') }
        .map { row ->
            def s_id = get_sample_id(row)
            def c_dir = get_clado_dir(row.clado)
            def sra_clean = normalize_null_token(row.proyectoSRA)
            def fq_clean = normalize_null_token(row.fastq)
            def host_clean = normalize_null_token(row.hospedador).replaceAll('\\s+', '_')
            def ref_clean = normalize_null_token(row.referencia)

            // Asignación y verificación de base_datos_proteica
            def raw_db = normalize_null_token(row.base_datos_proteica)
            def db_assigned = raw_db
            if (!db_assigned) {
                if (c_dir != "unclassified" && file("${projectDir}/resources/databases/${c_dir}_pcgs.dmnd").exists()) {
                    db_assigned = "resources/databases/${c_dir}_pcgs.dmnd"
                    log.info "[DB_AUTO] Muestra '${s_id}': base_datos_proteica vacía. Asignada automáticamente: '${db_assigned}'."
                } else if (file("${projectDir}/resources/databases/nematoda_all_clades_pcgs.dmnd").exists()) {
                    db_assigned = "resources/databases/nematoda_all_clades_pcgs.dmnd"
                    log.info "[DB_AUTO] Muestra '${s_id}': asignada base pan-Nematoda: '${db_assigned}'."
                }
            } else if (c_dir != "unclassified") {
                def db_name_lower = db_assigned.toLowerCase()
                def c_dir_lower = c_dir.toLowerCase()
                if (!(c_dir == "clado_2" && db_name_lower.contains("nematoda_all_clades")) &&
                    !db_name_lower.contains(c_dir_lower) && !db_name_lower.contains("nematoda_all_clades")) {
                    log.warn "[DB_MISMATCH] Muestra '${s_id}' (${c_dir}) usa base '${db_assigned}'."
                }
            }

            def meta = [
                id:                   s_id,
                especie:              row.especie.trim().replaceAll(" ", "_"),
                clado:                row.clado ? row.clado.trim() : "",
                clado_dir:            c_dir,
                proyectoSRA:          sra_clean,
                base_datos_proteica:  db_assigned,
                fastq_path:           fq_clean,
                platform:             row.Pacbio_ONT ? row.Pacbio_ONT.trim().toUpperCase() : "ONT",
                read_type:            row.tipo_dato ? row.tipo_dato.trim() : "",
                hospedador:           host_clean,
                referencia:           ref_clean,
                genome_size:          row.genome_size ? row.genome_size.trim() : "15000"
            ]
            return meta
        }

    // Gate real: ninguna muestra avanza hasta que CHECK_SIFS y VALIDATE_INPUTS hayan terminado con éxito
    ch_parsed_samples = ch_preflight_gate
        .combine(ch_raw_parsed)
        .map { ok_file, meta -> meta }

    // 3. Obtención de lecturas (evaluación atómica con .branch para eliminar carreras TOCTOU)
    ch_fastq_branch = ch_parsed_samples
        .map { meta -> tuple(meta, find_existing_fastq(meta, params.outdir)) }
        .branch { meta, existing ->
            has_local: existing != null
            need_sra:  existing == null && meta.proyectoSRA != ""
            missing:   true
        }

    ch_fastq_branch.missing.map { meta, _ ->
        error "ERROR [INPUT_ERROR]: Muestra '${meta.id}' no posee archivo FASTQ local válido (>100 bytes) ni accesión proyectoSRA."
    }

    ch_with_fastq = ch_fastq_branch.has_local.map { meta, existing ->
        log.info "[REUSE] Muestra '${meta.id}': FastQ preexistente detectado (${existing}). Omitiendo descarga."
        tuple(meta, existing)
    }

    // Evaluar descarga parcial escalonada (Módulo #1) vs descarga clásica ENA/SRA
    ch_partial_ok_reads = Channel.empty()
    if (params.enable_partial_download) {
        def steps_raw = params.partial_download_steps.toString().split(',').collect { it.trim() }.findAll { it && it.toLowerCase() != 'full' }
        def s1_gb = steps_raw.size() > 0 ? steps_raw[0] : "1"
        def s2_gb = steps_raw.size() > 1 ? steps_raw[1] : "2"
        def s3_gb = steps_raw.size() > 2 ? steps_raw[2] : "5"

        // Escalón 1 (por defecto 1 GB)
        PARTIAL_FETCH_ENA_S1(ch_fastq_branch.need_sra.map { meta, _ -> tuple(meta, s1_gb) })
        PARTIAL_CHECK_DEPTH_S1(PARTIAL_FETCH_ENA_S1.out.chunk.map { meta, sg, fq, mj -> tuple(meta, sg, fq, mj, resolve_diamond_db(meta)) })
        ch_s1_branch = PARTIAL_CHECK_DEPTH_S1.out.checked.branch { meta, sg, fq, dec_f, tsv ->
            def d = dec_f.exists() ? dec_f.text.trim() : "ESCALATE"
            ok:       d.startsWith("OK")
            escalate: true
        }

        // Escalón 2 (por defecto 2 GB)
        PARTIAL_FETCH_ENA_S2(ch_s1_branch.escalate.map { meta, sg, fq, dec_f, tsv -> tuple(meta, s2_gb) })
        PARTIAL_CHECK_DEPTH_S2(PARTIAL_FETCH_ENA_S2.out.chunk.map { meta, sg, fq, mj -> tuple(meta, sg, fq, mj, resolve_diamond_db(meta)) })
        ch_s2_branch = PARTIAL_CHECK_DEPTH_S2.out.checked.branch { meta, sg, fq, dec_f, tsv ->
            def d = dec_f.exists() ? dec_f.text.trim() : "ESCALATE"
            ok:       d.startsWith("OK")
            escalate: true
        }

        // Escalón 3 (por defecto 5 GB)
        PARTIAL_FETCH_ENA_S3(ch_s2_branch.escalate.map { meta, sg, fq, dec_f, tsv -> tuple(meta, s3_gb) })
        PARTIAL_CHECK_DEPTH_S3(PARTIAL_FETCH_ENA_S3.out.chunk.map { meta, sg, fq, mj -> tuple(meta, sg, fq, mj, resolve_diamond_db(meta)) })
        ch_s3_branch = PARTIAL_CHECK_DEPTH_S3.out.checked.branch { meta, sg, fq, dec_f, tsv ->
            def d = dec_f.exists() ? dec_f.text.trim() : "ESCALATE"
            ok:       d.startsWith("OK")
            escalate: true
        }

        ch_partial_ok_reads = ch_s1_branch.ok.map { meta, sg, fq, dec_f, tsv -> tuple(meta, fq) }
            .mix(ch_s2_branch.ok.map { meta, sg, fq, dec_f, tsv -> tuple(meta, fq) })
            .mix(ch_s3_branch.ok.map { meta, sg, fq, dec_f, tsv -> tuple(meta, fq) })

        ch_need_full = PARTIAL_FETCH_ENA_S1.out.fallback.map { meta, _ -> meta }
            .mix(PARTIAL_FETCH_ENA_S2.out.fallback.map { meta, _ -> meta })
            .mix(PARTIAL_FETCH_ENA_S3.out.fallback.map { meta, _ -> meta })
            .mix(ch_s3_branch.escalate.map { meta, sg, fq, dec_f, tsv -> meta })
    } else {
        ch_need_full = ch_fastq_branch.need_sra.map { meta, _ -> meta }
    }

    // Evaluar presencia de enadownloader DESPUÉS de CHECK_SIFS (vía ch_parsed_samples ya gateado)
    ch_sra_route = ch_need_full
        .branch { meta ->
            def can_ena = params.use_docker_images || params.use_host_enadownloader || file("${params.sif_dir}/enadownloader.sif").exists()
            via_ena:    can_ena
            direct_sra: true
        }

    DOWNLOAD_ENA(ch_sra_route.via_ena)
    ch_fallback_sra = DOWNLOAD_ENA.out.fallback_file.map { meta, marker -> meta }
    ch_for_sra = ch_sra_route.direct_sra.mix(ch_fallback_sra)

    DOWNLOAD_SRA(ch_for_sra)
    ch_all_reads = ch_with_fastq
        .mix(ch_partial_ok_reads)
        .mix(DOWNLOAD_ENA.out.fastq)
        .mix(DOWNLOAD_SRA.out.fastq)

    // 4. Estadísticas iniciales de calidad (con detección atómica .branch)
    ch_init_stats_branch = ch_all_reads
        .map { meta, fastq -> tuple(meta, fastq, find_existing_initial_stats(meta, params.outdir)) }
        .branch { meta, fastq, stats ->
            existing: stats != null
            compute:  true
        }

    ch_existing_initial_stats = ch_init_stats_branch.existing.map { meta, fastq, stats ->
        log.info "[REUSE] Muestra '${meta.id}': Estadísticas iniciales preexistentes detectadas. Omitiendo cálculo."
        tuple(meta, stats[0], stats[1])
    }

    READ_STATS_INITIAL(ch_init_stats_branch.compute.map { meta, fastq, _ -> tuple(meta, fastq) })
    ch_initial_stats_out = ch_existing_initial_stats.mix(READ_STATS_INITIAL.out.stats)

    if (params.enable_nanoplot) {
        RUN_NANOPLOT(ch_all_reads)
    }

    // 5. Filtrado mitocondrial con DIAMOND
    ch_diamond_input = ch_all_reads.map { meta, fastq ->
        tuple(meta, fastq, resolve_diamond_db(meta))
    }
    DIAMOND_BLASTX(ch_diamond_input)
    FILTER_DIAMOND(DIAMOND_BLASTX.out.results)

    // Análisis de alineamientos DIAMOND (Boxplot pident + UpSet plot de genes codificantes)
    ANALYZE_DIAMOND_HITS(DIAMOND_BLASTX.out.results.map { meta, outfmt6, fastq -> tuple(meta, outfmt6) })

    ch_filtered_reads = FILTER_DIAMOND.out.filtered.map { meta, tsv, mt_fastq -> tuple(meta, mt_fastq) }

    // Estadísticas post-filtrado mitocondrial y reporte comparativo
    READ_STATS_FILTERED(ch_filtered_reads)

    ch_compare_stats_input = ch_initial_stats_out.map { meta, pdf, tsv -> tuple(meta, tsv) }
        .join(READ_STATS_FILTERED.out.stats.map { meta, pdf, tsv -> tuple(meta, tsv) })
    COMPARE_READ_STATS(ch_compare_stats_input)

    // 6. Ensamblaje Primario según ensamblador seleccionado
    def no_meta_json = file("${projectDir}/resources/NO_FILE")
    if (params.assembler == "hifiasm") {
        FIRST_ASSEMBLY_HIFIASM(ch_filtered_reads)
        ch_raw_assembly = FIRST_ASSEMBLY_HIFIASM.out.assembly
        ch_assembly_provenance = ch_raw_assembly.map { meta, fa, gfa -> tuple(meta, no_meta_json) }
    } else if (params.assembler == "flye") {
        FIRST_ASSEMBLY_FLYE(ch_filtered_reads)
        ch_raw_assembly = FIRST_ASSEMBLY_FLYE.out.assembly
        ch_assembly_provenance = ch_raw_assembly.map { meta, fa, gfa -> tuple(meta, no_meta_json) }
    } else {
        ch_autocycler_input = ch_filtered_reads.join(DIAMOND_BLASTX.out.results.map { meta, outfmt6, al -> tuple(meta, outfmt6) })
        FIRST_ASSEMBLY_AUTOCYCLER(ch_autocycler_input)
        ch_raw_assembly = FIRST_ASSEMBLY_AUTOCYCLER.out.assembly
        ch_assembly_provenance = FIRST_ASSEMBLY_AUTOCYCLER.out.provenance
    }

    // 7. Auto-alineamiento minimap2 del ensamble crudo
    MINIMAP2_SELF_ALIGNMENT(ch_raw_assembly)

    // 8. Búsqueda de genes mitocondriales en contigs del ensamble con DIAMOND
    ch_diamond_assembly_input = ch_raw_assembly.map { meta, fasta, gfa ->
        tuple(meta, fasta, resolve_diamond_db(meta))
    }
    DIAMOND_ALIGN_ASSEMBLY(ch_diamond_assembly_input)

    // 9. Filtrado inteligente del ensamble (unipartito vs multipartito guiado por DIAMOND)
    ch_filter_input = MINIMAP2_SELF_ALIGNMENT.out.paf_tuple
        .join(DIAMOND_ALIGN_ASSEMBLY.out.diamond_tsv)
        .join(ANALYZE_DIAMOND_HITS.out.counts)
    FILTER_ASSEMBLY(ch_filter_input)
    ch_filtered_assembly = FILTER_ASSEMBLY.out.assembly

    // 10. Análisis de grafo GFA con Bandage sobre el ensamble filtrado
    RUN_BANDAGE_INFO(ch_filtered_assembly.map { meta, fasta, gfa -> tuple(meta, gfa) })

    // 11. Reporte de circularización (mantenido para trazabilidad, mientras el reporte final consume FILTER_ASSEMBLY.out.topology_json)
    CIRCULARIZE_ASSEMBLY(MINIMAP2_SELF_ALIGNMENT.out.paf_tuple)

    // Mitogenoma de referencia NCBI (evaluación atómica con .branch)
    ch_ref_branch = ch_parsed_samples
        .map { meta -> tuple(meta, find_existing_reference(meta, params.outdir)) }
        .branch { meta, ref_files ->
            existing: ref_files != null
            download: true
        }

    ch_with_ref = ch_ref_branch.existing.map { meta, ref_files ->
        log.info "[REUSE] Muestra '${meta.id}': Mitogenoma de referencia preexistente detectado (${ref_files[0]}). Omitiendo descarga."
        tuple(meta, ref_files[0], ref_files[1], ref_files[2])
    }

    DOWNLOAD_REFERENCE_MITOGENOME(ch_ref_branch.download.map { meta, _ -> meta })
    ch_all_references = ch_with_ref.mix(DOWNLOAD_REFERENCE_MITOGENOME.out.ref)

    // 12. Pulido de consenso con Medaka (condicionado por params.polishing)
    if (params.polishing) {
        ch_polishing_input = ch_filtered_assembly
            .map { meta, fasta, gfa -> tuple(meta, fasta) }
            .join(ch_all_reads)
        MEDAKA_POLISH(ch_polishing_input)
        ch_polished_assembly = MEDAKA_POLISH.out.polished
        ch_polishing_status = MEDAKA_POLISH.out.status
    } else {
        ch_polished_assembly = ch_filtered_assembly.map { meta, fasta, gfa -> tuple(meta, fasta) }
        ch_polishing_status = ch_filtered_assembly.map { meta, fasta, gfa -> tuple(meta, no_meta_json) }
    }

    // 13. Anotación funcional preliminar: MITOS2, MitoFinder o Ambos
    ch_mitos_out = Channel.empty()
    ch_mf_out = Channel.empty()

    if (params.annotator in ['mitos', 'both']) {
        ANNOTATE_ASSEMBLY(ch_polished_assembly)
        ch_mitos_out = ANNOTATE_ASSEMBLY.out.annotation
        PLOT_MITOS_ANNOTATION(ch_mitos_out.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, fa, bed) })
    }

    if (params.annotator in ['mitofinder', 'both']) {
        ch_mf_input = ch_polished_assembly
            .join(ch_all_references.map { meta, fa, gb, gff -> tuple(meta, gb) })
        ANNOTATE_MITOFINDER(ch_mf_input)
        ch_mf_out = ANNOTATE_MITOFINDER.out.annotation
    }

    // Seleccionar anotación primaria según params.annotator y params.rotation_annotator
    def use_mf_primary = (params.annotator == 'mitofinder') || (params.annotator == 'both' && params.rotation_annotator == 'mitofinder')
    def ch_prelim_annotation = use_mf_primary ? ch_mf_out : ch_mitos_out
    def ch_prelim_gff = ch_prelim_annotation.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, gff) }

    // 14-16. Curación de Homopolímeros (condicionada por params.correct_homopolymers)
    def no_hp_file = file("${projectDir}/resources/NO_HOMOPOLYMER_TSV")
    if (params.correct_homopolymers) {
        ch_draft_map_input = ch_polished_assembly.join(ch_all_reads)
        MAP_DRAFT_TO_ASSEMBLY(ch_draft_map_input)
        SAM_TO_SORTED_BAM_DRAFT(MAP_DRAFT_TO_ASSEMBLY.out.sam_tuple)

        ch_curation_input = SAM_TO_SORTED_BAM_DRAFT.out.bam_tuple.join(ch_prelim_gff)
        CORRECT_HOMOPOLYMER_FRAMESHIFTS(ch_curation_input)

        ch_curation_branch = CORRECT_HOMOPOLYMER_FRAMESHIFTS.out.result.branch { meta, fasta, tsv, vcf, count_txt ->
            def raw_txt = count_txt.exists() ? count_txt.text.trim() : "0"
            def count = raw_txt.isInteger() ? raw_txt.toInteger() : 0
            has_corrections: count > 0
            no_corrections:  true
        }

        ch_for_reannotation = ch_curation_branch.has_corrections.map { meta, fasta, tsv, vcf, count_txt -> tuple(meta, fasta) }

        // Re-anotar con el/los anotador(es) configurados para mantener 100% de coherencia
        ch_mitos_curated = Channel.empty()
        ch_mf_curated = Channel.empty()

        if (params.annotator in ['mitos', 'both']) {
            ANNOTATE_CURATED_ASSEMBLY(ch_for_reannotation)
            ch_mitos_curated = ANNOTATE_CURATED_ASSEMBLY.out.annotation
            PLOT_MITOS_ANNOTATION_CURATED(ch_mitos_curated.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, fa, bed) })
        }
        if (params.annotator in ['mitofinder', 'both']) {
            ch_mf_curated_input = ch_for_reannotation
                .join(ch_all_references.map { meta, fa, gb, gff -> tuple(meta, gb) })
            ANNOTATE_MITOFINDER_CURATED(ch_mf_curated_input)
            ch_mf_curated = ANNOTATE_MITOFINDER_CURATED.out.annotation
        }

        ch_mitos_no_corr = ch_curation_branch.no_corrections
            .map { meta, fasta, tsv, vcf, count_txt -> tuple(meta, tsv) }
            .join(ch_mitos_out)
            .map { meta, tsv, fa, bed, gff, gb, seq, faa -> tuple(meta, fa, bed, gff, gb, seq, faa) }
        ch_mitos_final = ch_mitos_curated.mix(ch_mitos_no_corr)

        ch_mf_no_corr = ch_curation_branch.no_corrections
            .map { meta, fasta, tsv, vcf, count_txt -> tuple(meta, tsv) }
            .join(ch_mf_out)
            .map { meta, tsv, fa, bed, gff, gb, seq, faa -> tuple(meta, fa, bed, gff, gb, seq, faa) }
        ch_mf_final = ch_mf_curated.mix(ch_mf_no_corr)

        ch_for_rotation = use_mf_primary ? ch_mf_final : ch_mitos_final
        ch_hp_tsv_for_report = CORRECT_HOMOPOLYMER_FRAMESHIFTS.out.result.map { meta, fa, tsv, vcf, c -> tuple(meta, tsv) }
    } else {
        ch_mitos_final = ch_mitos_out
        ch_mf_final = ch_mf_out
        ch_for_rotation = ch_prelim_annotation
        ch_hp_tsv_for_report = ch_polished_assembly.map { meta, fa -> tuple(meta, no_hp_file) }
    }

    // 17. Rotación orientada (por defecto a trnF / tRNA-Phe en unipartitos; en multipartitos solo rota el contig objetivo)
    ROTATE_ASSEMBLY(ch_for_rotation)

    // 18. Comparación integral de anotaciones (MITOS2 vs MitoFinder vs RefSeq sobre la misma versión del ensamble)
    def no_mf_file = file("${projectDir}/resources/NO_FILE_MF")
    def no_mitos_file = file("${projectDir}/resources/NO_FILE_MITOS")

    if (params.annotator == 'both') {
        ch_comp_input = ch_mitos_final.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, gff) }
            .join(ch_mf_final.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, gff) })
            .join(ch_all_references.map { meta, fa, gb, gff -> tuple(meta, gb) })
    } else if (params.annotator == 'mitos') {
        ch_comp_input = ch_mitos_final.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, gff, no_mf_file) }
            .join(ch_all_references.map { meta, fa, gb, gff -> tuple(meta, gb) })
            .map { meta, mitos_gff, no_mf, ref_gb -> tuple(meta, mitos_gff, no_mf, ref_gb) }
    } else {
        ch_comp_input = ch_mf_final.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, no_mitos_file, gff) }
            .join(ch_all_references.map { meta, fa, gb, gff -> tuple(meta, gb) })
            .map { meta, no_mitos, mf_gff, ref_gb -> tuple(meta, no_mitos, mf_gff, ref_gb) }
    }
    COMPARE_ANNOTATIONS(ch_comp_input)

    // 19. Chequeo de orden génico (sobre el ensamble pulido y rotado)
    CHECK_GENE_ORDER(ROTATE_ASSEMBLY.out.rotated.map { meta, fa, bed, gff, gb -> tuple(meta, gff) })

    // 19b. BUSCOrg — Evaluación de completitud organelar (DIAMOND + HMMER + Infernal opcional)
    if (params.enable_buscorg) {
        ch_buscorg_base = ROTATE_ASSEMBLY.out.rotated
            .map { meta, fa, bed, gff, gb -> tuple(meta, fa) }
            .join(ch_for_rotation.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, faa) })

        BUSCORG_PREPARE_CANDIDATES(ch_buscorg_base)
        BUSCORG_DIAMOND_SEARCH(
            BUSCORG_PREPARE_CANDIDATES.out.candidates.map { meta, cand_faa ->
                tuple(meta, cand_faa, resolve_diamond_db(meta))
            }
        )
        ch_buscorg_eval_in = ch_buscorg_base.join(BUSCORG_DIAMOND_SEARCH.out.hits)
        BUSCORG_EVALUATE(ch_buscorg_eval_in)
        BUSCORG_PLOT(BUSCORG_EVALUATE.out.results.map { meta, txt, tsv, js -> tuple(meta, js) })
    }

    // 20. Mapeo final contra ensamble pulido y rotado, y cálculo de profundidad exacta
    ch_depth_input = ROTATE_ASSEMBLY.out.rotated
        .map { meta, fa, bed, gff, gb -> tuple(meta, fa) }
        .join(ch_all_reads)
    MAP_ORIGINAL_TO_ASSEMBLY(ch_depth_input)
    SAM_TO_SORTED_BAM_ASSEMBLY(MAP_ORIGINAL_TO_ASSEMBLY.out.sam_tuple)
    CALCULATE_DEPTH(SAM_TO_SORTED_BAM_ASSEMBLY.out.bam_tuple)
    COUNT_MAPPED_READS(SAM_TO_SORTED_BAM_ASSEMBLY.out.bam_tuple)

    // 20b. Auditoría BAM de variantes sobre todo el ensamble y detección de hard-clipping interno (v1.3.0)
    // SAM_TO_SORTED_BAM_ASSEMBLY.out.bam_tuple ya emite tuple(meta, assembly_fasta, bam, bai)
    if (params.enable_bam_audit) {
        BAM_CONTINUITY_AUDIT(SAM_TO_SORTED_BAM_ASSEMBLY.out.bam_tuple)
    }

    // 20c. Consenso dual de anotación + exportador NCBI table2asn .tbl (en el mismo marco de coordenadas pre-rotación)
    def no_merge_file = file("${projectDir}/resources/NO_FILE")
    if (params.merge_annotations) {
        if (params.annotator == 'both') {
            ch_prim_merge = (use_mf_primary ? ch_mf_final : ch_mitos_final).map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, gff) }
            ch_sec_merge  = (use_mf_primary ? ch_mitos_final : ch_mf_final).map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, gff) }
            ch_merge_in = ch_prim_merge
                .join(ch_sec_merge, remainder: true)
                .map { meta, prim_gff, sec_gff -> tuple(meta, prim_gff, sec_gff ?: no_merge_file) }
        } else {
            ch_merge_in = ch_for_rotation.map { meta, fa, bed, gff, gb, seq, faa -> tuple(meta, gff, no_merge_file) }
        }
        MERGE_ANNOTATIONS(ch_merge_in)
    }

    // Estadísticas del ensamble definitivo
    ch_assembly_stats_input = ROTATE_ASSEMBLY.out.rotated.map { meta, fa, bed, gff, gb -> tuple(meta, fa) }
        .join(CALCULATE_DEPTH.out.depth)
        .join(ch_initial_stats_out.map { meta, pdf, tsv -> tuple(meta, tsv) })
        .join(COUNT_MAPPED_READS.out.count)
    CALCULATE_ASSEMBLY_STATS(ch_assembly_stats_input)

    // 21. Diagrama circular con gbdraw (sobre el ensamble pulido y rotado con profundidad exacta)
    ch_gbdraw_input = ROTATE_ASSEMBLY.out.rotated
        .map { meta, fa, bed, gff, gb -> tuple(meta, gb) }
        .join(CALCULATE_DEPTH.out.depth)
    GBDRAW_PLOT(ch_gbdraw_input)

    // 22. Comparación con mitogenoma de referencia NCBI (sobre ensamble pulido y rotado)
    ch_ref_comp_input = ch_all_references
        .join(ROTATE_ASSEMBLY.out.rotated.map { meta, fa, bed, gff, gb -> tuple(meta, fa) })
    COMPARE_ASSEMBLY_TO_REFERENCE(ch_ref_comp_input)
    PARSE_REFERENCE_COMPARISON(COMPARE_ASSEMBLY_TO_REFERENCE.out.sam_tuple)

    // 23. Comparación de alta sensibilidad y variantes estructurales con dnadiff y NucDiff
    ch_diff_input = ch_all_references
        .map { meta, fa, gb, gff -> tuple(meta, fa) }
        .join(ROTATE_ASSEMBLY.out.rotated.map { meta, fa, bed, gff, gb -> tuple(meta, fa) })
    COMPARE_ASSEMBLY_DNADIFF(ch_diff_input)
    if (params.enable_nucdiff) {
        COMPARE_ASSEMBLY_NUCDIFF(ch_diff_input)
    }

    // 24. Mapeo diagnóstico al mitogenoma del hospedador (si está definido)
    ch_hosts = ch_parsed_samples
        .filter { meta -> meta.hospedador && meta.hospedador != "" }
        .map { meta -> meta.hospedador }
        .unique()

    ch_host_branch = ch_hosts
        .map { host -> tuple(host, find_existing_host_ref(host, params.outdir)) }
        .branch { host, existing ->
            existing: existing != null
            download: true
        }

    ch_existing_host_refs = ch_host_branch.existing.map { host, existing ->
        log.info "[REUSE] Hospedador '${host}': Mitogenoma preexistente detectado (${existing}). Omitiendo descarga."
        tuple(host, existing)
    }

    DOWNLOAD_HOST_MITOGENOME(ch_host_branch.download.map { host, _ -> host })
    ch_all_host_refs = ch_existing_host_refs.mix(DOWNLOAD_HOST_MITOGENOME.out.host_ref)

    ch_map_host_input = ch_filtered_reads
        .filter { meta, fq -> meta.hospedador && meta.hospedador != "" }
        .map { meta, fq -> tuple(meta.hospedador, meta, fq) }
        .combine(ch_all_host_refs, by: 0)
        .map { host, meta, fq, host_fa -> tuple(meta, fq, host_fa) }
    MAP_TO_HOST(ch_map_host_input)
    HOST_SAM_TO_BAM(MAP_TO_HOST.out.sam)

    // 25. Consolidación de Reporte Final (TXT y PDF) — incluye topología filtrada, comparación dual y metadatos de rotación
    ch_report_input = ch_initial_stats_out.map { meta, pdf, tsv -> tuple(meta, tsv) }
        .join(ch_raw_assembly.map { meta, fa, gfa -> tuple(meta, fa) })
        .join(ROTATE_ASSEMBLY.out.rotated.map { meta, fa, bed, gff, gb -> tuple(meta, fa, gff) })
        .join(CALCULATE_ASSEMBLY_STATS.out.stats)
        .join(CHECK_GENE_ORDER.out.check)
        .join(PARSE_REFERENCE_COMPARISON.out.report)
        .join(GBDRAW_PLOT.out.plots.map { meta, png, svg -> tuple(meta, png) })
        .join(CALCULATE_DEPTH.out.depth)
        .join(FILTER_ASSEMBLY.out.topology_json)
        .join(COMPARE_READ_STATS.out.comparison.map { meta, pdf, tsv -> tuple(meta, tsv) })
        .join(ch_hp_tsv_for_report)
        .join(COMPARE_ANNOTATIONS.out.comparison.map { meta, tsv, txt -> tuple(meta, tsv) })
        .join(ROTATE_ASSEMBLY.out.rotation_json)
        .join(ch_assembly_provenance)
        .join(ch_polishing_status)
        .map { meta, init_tsv, raw_fa, fin_fa, fin_gff, asm_stats, g_chk, ref_rep, gb_png, depth_tsv, topo_json, filt_comp, hp_tsv, ann_comp, rot_json, prov_json, pol_json ->
            tuple(meta, init_tsv, raw_fa, fin_fa, asm_stats, fin_gff, g_chk, ref_rep, gb_png, depth_tsv, topo_json, filt_comp, hp_tsv, ann_comp, rot_json, prov_json, pol_json)
        }

    GENERATE_FINAL_REPORT(ch_report_input)

    // 26. Resumen automático consolidado de cohorte al finalizar todas las muestras (sincronizado con reporte, BUSCOrg y BAM audit)
    if (params.enable_cohort_summary) {
        ch_cohort_barrier = GENERATE_FINAL_REPORT.out.reports.map { it[0].id }
        if (params.enable_buscorg) {
            ch_cohort_barrier = ch_cohort_barrier.mix(BUSCORG_EVALUATE.out.results.map { it[0].id })
        }
        if (params.enable_bam_audit) {
            ch_cohort_barrier = ch_cohort_barrier.mix(BAM_CONTINUITY_AUDIT.out.summary.map { it[0].id })
        }
        COHORT_SUMMARY(ch_cohort_barrier.collect())
    }
}

// =============================================================================
// Gestión del flujo al completar y alternativas de limpieza segura
// =============================================================================
workflow.onComplete {
    def status_msg = workflow.success ? "EXITOSO" : "CON ERRORES (Código: ${workflow.exitStatus})"
    log.info """
    ============================================================================
     RESUMEN DE EJECUCIÓN (Trazabilidad y Consumo de Recursos)
    ============================================================================
     Estado Global       : ${status_msg}
     Nombre de Corrida   : ${workflow.runName}
     Inicio              : ${workflow.start}
     Fin                 : ${workflow.complete}
     Duración Total      : ${workflow.duration}
     Directorio Salida   : ${params.outdir}
     
     Reportes de Recursos y Tiempos:
       - Línea de Tiempo : ${params.outdir}/pipeline_info/${params.run_id}/execution_timeline.html
       - Reporte Consumo : ${params.outdir}/pipeline_info/${params.run_id}/execution_report.html
       - Trazabilidad TSV: ${params.outdir}/pipeline_info/${params.run_id}/execution_trace.tsv
       - Diagrama DAG    : ${params.outdir}/pipeline_info/${params.run_id}/pipeline_dag.html
    ============================================================================
    """.stripIndent()

    if (workflow.success) {
        if (params.clean_work) {
            def currentWork = file(workflow.workDir)
            if (currentWork.name != "work" && currentWork.parent && currentWork.parent.name == "work") {
                currentWork.deleteDir()
                log.info """
                ============================================================================
                 Pipeline completado exitosamente!
                 Directorio de trabajo de esta corrida específica (${currentWork}) eliminado correctamente.
                ============================================================================
                """.stripIndent()
            } else {
                log.info """
                ============================================================================
                 Pipeline completado exitosamente!
                 AVISO DE LIMPIEZA SEGURA MULTI-CORRIDA:
                 Para purgar de forma 100% segura únicamente los archivos de esta corrida:
                    nextflow clean ${workflow.runName} -f
                ============================================================================
                """.stripIndent()
            }
        } else {
            log.info """
            ============================================================================
             Pipeline completado exitosamente!
             Los archivos de trabajo de la corrida '${workflow.runName}' se conservan en '${workflow.workDir}'.
             (Para purgar únicamente los temporales de esta corrida: nextflow clean ${workflow.runName} -f)
            ============================================================================
            """.stripIndent()
        }
    } else {
        log.info """
        ============================================================================
         Pipeline finalizado con error (código de salida: ${workflow.exitStatus}).
         Se conservan los archivos intermedios en 'work' para depuración y -resume.
        ============================================================================
        """.stripIndent()
    }
}
