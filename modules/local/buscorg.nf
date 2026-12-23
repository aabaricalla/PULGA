// =============================================================================
// modules/local/buscorg.nf
// BUSCOrg (BUSCO de Organelas — Módulo #3):
// Evaluación dual (proteínas anotadas + traducción 6 marcos) combinando
// DIAMOND blastp + HMMER 3.4 hmmsearch + Infernal 1.1.5 cmsearch opcional
// =============================================================================

process BUSCORG_DIAMOND_SEARCH {
    tag "${meta.id}"

    input:
        tuple val(meta), path(candidates_faa), path(diamond_db)

    output:
        tuple val(meta), path("${meta.id}_buscorg_diamond.tsv"), emit: hits

    script:
    """
    if [ -s "${candidates_faa}" ]; then
        diamond blastp \\
            -d "${diamond_db}" \\
            -q "${candidates_faa}" \\
            -o "${meta.id}_buscorg_diamond.tsv" \\
            --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore \\
            --evalue 1e-3 \\
            -k 5 \\
            --sensitive \\
            -p ${task.cpus} || touch "${meta.id}_buscorg_diamond.tsv"
    else
        touch "${meta.id}_buscorg_diamond.tsv"
    fi
    """

    stub:
    """
    printf "annot|cox1\\tCOX1_ref\\t95.0\\t500\\t510\\t510\\t1e-180\\t900.0\\n" > "${meta.id}_buscorg_diamond.tsv"
    """
}

process BUSCORG_EVALUATE {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/11_buscorg", mode: 'copy', pattern: "*_buscorg_*"

    input:
        tuple val(meta), path(assembly_fasta), path(peptides_faa), path(diamond_tsv)

    output:
        tuple val(meta),
              path("${meta.id}_buscorg_short_summary.txt"),
              path("${meta.id}_buscorg_per_gene.tsv"),
              path("${meta.id}_buscorg_summary.json"), emit: results

    script:
    def gcode = params.mitos_gencode ?: params.genetic_code ?: 5
    def cm_primary = "${params.mitos_refdir}/${params.mitos_refseqver}/ncRNA"
    def cm_fallback = "${params.buscorg_profiles_dir}/ncRNA"
    def cm_dir_resolved = file(cm_primary).exists() ? cm_primary : (file(cm_fallback).exists() ? cm_fallback : "")
    def cm_arg = (params.buscorg_include_rna && cm_dir_resolved) ? "--cm-dir \"${cm_dir_resolved}\"" : ""
    """
    python3 "${projectDir}/bin/run_buscorg.py" \\
        --fasta "${assembly_fasta}" \\
        --proteins "${peptides_faa}" \\
        --diamond-tsv "${diamond_tsv}" \\
        --lineage "${params.buscorg_lineage}" \\
        --clade "${meta.clado_dir}" \\
        --profiles-dir "${params.buscorg_profiles_dir}" \\
        --genetic-code ${gcode} \\
        --cpus ${task.cpus} \\
        ${cm_arg} \\
        --out-prefix "${meta.id}"
    """

    stub:
    """
    printf "# BUSCOrg stub\\n# PCG Completeness: C:100.0%%[S:100.0%%,D:0.0%%],F:0.0%%,M:0.0%%,n:12\\n" > "${meta.id}_buscorg_short_summary.txt"
    printf "gene\\tcategory\\tstatus\\tsource\\tevidence\\tprotein_id\\tlength_aa\\tref_median_aa\\tcoverage_pct\\tdiamond_evalue\\thmm_evalue\\tinternal_stops\\tcopies\\n" > "${meta.id}_buscorg_per_gene.tsv"
    printf '{"tool":"BUSCOrg","version":"1.0.0","lineage":"nematoda_mt_12","pcg_notation":"C:100.0%%[S:100.0%%,D:0.0%%],F:0.0%%,M:0.0%%,n:12","pcg_counts":{"S":12,"D":0,"F":0,"M":0},"pcg_expected":12}\\n' > "${meta.id}_buscorg_summary.json"
    """
}

process BUSCORG_PLOT {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/11_buscorg", mode: 'copy'

    input:
        tuple val(meta), path(summary_json)

    output:
        tuple val(meta), path("${meta.id}_buscorg_plot.png"), path("${meta.id}_buscorg_plot.svg"), emit: plots

    script:
    def lang = (params.report_lang ?: 'en').toString().toLowerCase()
    """
    python3 "${projectDir}/bin/plot_buscorg.py" \\
        --summary-json "${summary_json}" \\
        --sample-id "${meta.id}" \\
        --out-prefix "${meta.id}" \\
        --lang "${lang}"
    """

    stub:
    """
    touch "${meta.id}_buscorg_plot.png" "${meta.id}_buscorg_plot.svg"
    """
}

process BUSCORG_PREPARE_CANDIDATES {
    tag "${meta.id}"

    input:
        tuple val(meta), path(assembly_fasta), path(peptides_faa)

    output:
        tuple val(meta), path("${meta.id}_buscorg_candidates.faa"), emit: candidates

    script:
    def gcode = params.mitos_gencode ?: params.genetic_code ?: 5
    """
    python3 "${projectDir}/bin/run_buscorg.py" \\
        --fasta "${assembly_fasta}" \\
        --proteins "${peptides_faa}" \\
        --genetic-code ${gcode} \\
        --out-prefix "${meta.id}" \\
        --emit-candidates-only "${meta.id}_buscorg_candidates.faa"
    """

    stub:
    """
    printf ">annot|cox1\\nMKTLLV\\n" > "${meta.id}_buscorg_candidates.faa"
    """
}
