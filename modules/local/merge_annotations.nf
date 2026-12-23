// =============================================================================
// modules/local/merge_annotations.nf (PULGA v1.3.0)
// Consenso dual (MITOS2 primario + rescate MitoFinder) + exportador NCBI .tbl
// =============================================================================

process MERGE_ANNOTATIONS {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/10_annotation_comparison/consensus", mode: 'copy'

    input:
        tuple val(meta), path(primary_gff), path(secondary_gff)

    output:
        tuple val(meta), path("${meta.id}_consensus.gff"), emit: gff
        tuple val(meta), path("${meta.id}_ncbi.tbl"), emit: tbl
        tuple val(meta), path("${meta.id}_merge_summary.json"), emit: summary

    script:
    def sec_arg = (secondary_gff && secondary_gff.name != 'NO_FILE') ? "--secondary-gff \"${secondary_gff}\"" : ""
    """
    python3 "${projectDir}/bin/merge_annotations_and_tbl.py" \
        --primary-gff "${primary_gff}" \
        ${sec_arg} \
        --out-gff "${meta.id}_consensus.gff" \
        --out-tbl "${meta.id}_ncbi.tbl" \
        --out-json "${meta.id}_merge_summary.json"
    """

    stub:
    """
    cp "${primary_gff}" "${meta.id}_consensus.gff"
    echo '>Feature stub' > "${meta.id}_ncbi.tbl"
    echo '{"primary_features": 0, "rescued_from_secondary": 0, "total_consensus_features": 0}' > "${meta.id}_merge_summary.json"
    """
}
