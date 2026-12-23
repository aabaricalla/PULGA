// =============================================================================
// modules/local/cohort_summary.nf (PULGA v1.3.0)
// Colector automático de resumen de cohorte al final de corridas multi-muestra
// =============================================================================

process COHORT_SUMMARY {
    tag "cohort_summary"
    publishDir "${params.outdir}/cohort_summary", mode: 'copy'

    input:
        val(done_signals)

    output:
        path("cohort_summary.tsv"), emit: tsv
        path("cohort_summary.md"), emit: md

    script:
    def abs_outdir = file(params.outdir).toAbsolutePath().toString()
    """
    python3 "${projectDir}/bin/cohort_summary.py" \
        --outdir "${abs_outdir}" \
        --out-tsv cohort_summary.tsv \
        --out-md cohort_summary.md
    """

    stub:
    """
    echo -e 'clade\tsample_id\tqc_flags' > cohort_summary.tsv
    echo '# PULGA v1.3.0 — Cohort Summary (stub)' > cohort_summary.md
    """
}
