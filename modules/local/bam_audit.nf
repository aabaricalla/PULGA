// =============================================================================
// modules/local/bam_audit.nf (PULGA v1.3.0)
// Auditoría BAM de variantes sobre todo el ensamble y detector de hard-clipping
// =============================================================================

process BAM_CONTINUITY_AUDIT {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/08_homopolymer_curation/bam_audit", mode: 'copy'

    input:
        tuple val(meta), path(assembly), path(bam), path(bai)

    output:
        tuple val(meta), path("${meta.id}_audited.fasta"), emit: fasta
        tuple val(meta), path("${meta.id}_bam_audit_summary.json"), emit: summary
        tuple val(meta), path("${meta.id}_bam_variants.vcf"), emit: vcf
        tuple val(meta), path("${meta.id}_clipping_hotspots.tsv"), emit: hotspots

    script:
    def curate_flag = (params.curate_whole_assembly?.toString() == "true") ? "--curate-whole-assembly" : ""
    """
    python3 "${projectDir}/bin/bam_continuity_audit.py" \
        --fasta "${assembly}" \
        --bam "${bam}" \
        --sample-id "${meta.id}" \
        --out-prefix "${meta.id}" \
        --min-mapq ${params.depth_min_mapq ?: 10} \
        ${curate_flag}
    """

    stub:
    """
    cp "${assembly}" "${meta.id}_audited.fasta"
    echo '{"sample_id": "${meta.id}", "internal_clipping_hotspots": [], "residual_snvs": 0, "residual_indels": 0}' > "${meta.id}_bam_audit_summary.json"
    echo '##fileformat=VCFv4.2' > "${meta.id}_bam_variants.vcf"
    echo -e 'chrom\tbin_start\tbin_end\tclipped_reads' > "${meta.id}_clipping_hotspots.tsv"
    """
}
