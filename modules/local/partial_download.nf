// =============================================================================
// modules/local/partial_download.nf
// Descarga parcial escalonada adaptativa (Módulo #1) vía HTTP Range en ENA
// con validación de integridad gzip/FASTQ y verificación de profundidad MT
// =============================================================================

process PARTIAL_FETCH_ENA {
    tag "${meta.id} (${step_gb}GB)"
    maxForks 2
    errorStrategy 'retry'
    maxRetries 2

    input:
        tuple val(meta), val(step_gb)

    output:
        tuple val(meta), val(step_gb), path("${meta.id}_step${step_gb}gb.fq.gz"), path("${meta.id}_step${step_gb}gb_meta.json"), optional: true, emit: chunk
        tuple val(meta), path("${meta.id}_step${step_gb}gb.fallback"), optional: true, emit: fallback

    script:
    def acc = meta.proyectoSRA
    def max_bytes = (step_gb.toString().toLowerCase() == "full") ? 0L : (long)(Double.parseDouble(step_gb.toString()) * 1073741824L)
    """
    set +e
    python3 "${projectDir}/bin/partial_fetch_and_validate.py" \\
        --accession "${acc}" \\
        --max-bytes ${max_bytes} \\
        --out-fastq "${meta.id}_step${step_gb}gb.fq.gz" \\
        --out-meta "${meta.id}_step${step_gb}gb_meta.json"
    rc=\$?
    set -e

    if [ "\$rc" -ne 0 ] || [ ! -s "${meta.id}_step${step_gb}gb.fq.gz" ]; then
        rm -f "${meta.id}_step${step_gb}gb.fq.gz" "${meta.id}_step${step_gb}gb_meta.json"
        echo "[PARTIAL_FETCH] ENA no disponible o sin lecturas válidas para ${acc} (rc=\$rc). Delegando a fallback."
        touch "${meta.id}_step${step_gb}gb.fallback"
    fi
    """

    stub:
    """
    printf "@read1\\nACGTACGTACGTACGT\\n+\\nIIIIIIIIIIIIIIII\\n" | gzip -c > "${meta.id}_step${step_gb}gb.fq.gz"
    cat << 'EOF' > "${meta.id}_step${step_gb}gb_meta.json"
{"accession":"${meta.proyectoSRA}","source":"ena_http_range","requested_bytes":1073741824,"downloaded_bytes":1024,"remote_total_bytes":5000000000,"is_complete_remote":false,"http_status":206,"valid_reads":100,"valid_bases":1000000,"detected_format":"fastq","gzip_ok":true}
EOF
    """
}

process PARTIAL_CHECK_DEPTH {
    tag "${meta.id} (${step_gb}GB)"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/01_read_stats", mode: 'copy', pattern: "*_partial_depth.tsv"

    input:
        tuple val(meta), val(step_gb), path(fastq), path(meta_json), path(diamond_db)

    output:
        tuple val(meta), val(step_gb), path(fastq), path("${meta.id}_step${step_gb}gb_decision.txt"), path("${meta.id}_step${step_gb}gb_partial_depth.tsv"), emit: checked

    script:
    def gcode = params.diamond_query_gencode ?: params.genetic_code ?: 5
    def gsize = meta.genome_size ? meta.genome_size : 15000
    def min_depth = params.min_mito_depth ?: 30
    """
    diamond blastx \\
        -d "${diamond_db}" \\
        -q "${fastq}" \\
        -o "hits_step${step_gb}gb.tsv" \\
        --outfmt 6 qseqid qlen pident length \\
        --query-gencode ${gcode} \\
        --long-reads \\
        --evalue 1e-3 \\
        -k 5 \\
        -p ${task.cpus} || touch "hits_step${step_gb}gb.tsv"

    # Calcular profundidad mitocondrial única (bases de lecturas con hit >= min_pident / genome_size)
    mt_bases=\$(awk -v minp="${params.diamond_min_pident}" -v minl="${params.diamond_min_length}" '
        \$3 + 0 >= minp && \$4 + 0 >= minl {
            if (!seen[\$1]++) {
                total += \$2
            }
        }
        END { print (total + 0) }
    ' "hits_step${step_gb}gb.tsv")

    mt_reads=\$(awk -v minp="${params.diamond_min_pident}" -v minl="${params.diamond_min_length}" '
        \$3 + 0 >= minp && \$4 + 0 >= minl {
            if (!seen[\$1]++) count++
        }
        END { print (count + 0) }
    ' "hits_step${step_gb}gb.tsv")

    est_depth=\$(awk -v b="\$mt_bases" -v g="${gsize}" 'BEGIN { printf "%.2f", (g > 0 ? b / g : 0) }')
    is_complete=\$(grep -o '"is_complete_remote":[[:space:]]*true' "${meta_json}" >/dev/null 2>&1 && echo "true" || echo "false")

    decision="ESCALATE"
    if [ "\$is_complete" = "true" ]; then
        decision="OK_COMPLETE"
    elif awk -v d="\$est_depth" -v m="${min_depth}" 'BEGIN { exit !(d >= m) }'; then
        decision="OK_DEPTH"
    fi

    echo "\$decision" > "${meta.id}_step${step_gb}gb_decision.txt"

    cat << EOF > "${meta.id}_step${step_gb}gb_partial_depth.tsv"
sample_id	step_gb	mt_reads	mt_bases	genome_size	est_mito_depth_x	min_mito_depth_x	is_complete_remote	decision
${meta.id}	${step_gb}	\${mt_reads}	\${mt_bases}	${gsize}	\${est_depth}	${min_depth}	\${is_complete}	\${decision}
EOF
    echo "[PARTIAL_DEPTH] ${meta.id} step=${step_gb}GB | mt_reads=\${mt_reads} | mt_bases=\${mt_bases} | depth=\${est_depth}x (min=${min_depth}x) | decision=\${decision}"
    rm -f "hits_step${step_gb}gb.tsv"
    """

    stub:
    """
    echo "OK_DEPTH" > "${meta.id}_step${step_gb}gb_decision.txt"
    printf "sample_id\\tstep_gb\\tmt_reads\\tmt_bases\\tgenome_size\\test_mito_depth_x\\tmin_mito_depth_x\\tis_complete_remote\\tdecision\\n${meta.id}\\t${step_gb}\\t500\\t1000000\\t15000\\t66.67\\t30\\tfalse\\tOK_DEPTH\\n" > "${meta.id}_step${step_gb}gb_partial_depth.tsv"
    """
}
