// =============================================================================
// modules/local/polishing.nf
// Pulido de consenso con Medaka para lecturas Oxford Nanopore (ONT)
// Soporta modo cascada (Pass 1 HAC -> Pass 2 SUP) y modo de ronda única
// =============================================================================

process MEDAKA_POLISH {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/05_polishing", mode: 'copy'
    
    input:
        tuple val(meta), path(assembly), path(fastq)
        
    output:
        tuple val(meta), path("final_assembly_polished.fasta"), emit: polished
        tuple val(meta), path("polishing_status.json"), emit: status
        
    script:
    def plat = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def dtype = (meta.read_type ?: meta.tipo_dato ?: "nano-hq").toString().toLowerCase()
    def is_hifi = (dtype.contains("hifi") || plat.contains("PACBIO"))
    def is_ont = (plat.contains("ONT") || plat.contains("NANOPORE")) && !is_hifi
    def do_polish = (params.polishing.toString() == "true")
    def mode = params.medaka_mode ?: "auto"
    def auto_model = dtype.contains("raw") ? (params.medaka_model_r9 ?: "r941_min_sup_g507") : (params.medaka_model_r10 ?: "r1041_e82_400bps_sup_v5.0.0")
    """
    run_medaka_safe() {
        local rc=0
        medaka_consensus "\$@" || rc=\$?
        # Propagar señales de OOM/HPC (137, 139, 140, 143) para habilitar errorStrategy retry con mayor RAM
        if [ "\$rc" -eq 137 ] || [ "\$rc" -eq 139 ] || [ "\$rc" -eq 140 ] || [ "\$rc" -eq 143 ]; then
            exit "\$rc"
        fi
        return 0
    }

    POLISH_STATUS="skipped_disabled"
    POLISH_MODEL="none"

    if [ "${is_hifi}" = "true" ]; then
        echo "[PULGA] Lecturas PacBio/HiFi detectadas (${plat}/${dtype}): se omite Medaka (pulidor específico ONT; la auditoría BAM de ensamble completo verificará el consenso)."
        POLISH_STATUS="skipped_hifi"
        cp "${assembly}" final_assembly_polished.fasta
    elif [ "${do_polish}" = "true" ] && [ "${is_ont}" = "true" ] && [ -s "${assembly}" ]; then
        if [ "${mode}" = "auto" ]; then
            echo "[+] Ejecutando Medaka v2 en modo AUTO (${dtype} -> modelo '${auto_model}')..."
            POLISH_MODEL="${auto_model}"
            rm -rf medaka_out
            rm -f "${assembly}.fai" "${assembly}.map-ont.mmi" "${assembly}.mmi"
            run_medaka_safe \
                -i "${fastq}" \
                -d "${assembly}" \
                -o medaka_out \
                -t ${task.cpus} \
                -m "${auto_model}"
            if [ -s "medaka_out/consensus.fasta" ]; then
                POLISH_STATUS="polished_auto"
                cp medaka_out/consensus.fasta final_assembly_polished.fasta
            else
                echo "[ADVERTENCIA] Medaka AUTO ('${auto_model}') no generó consenso. Usando ensamble original SIN PULIR."
                POLISH_STATUS="failed_unpolished_fallback"
                cp "${assembly}" final_assembly_polished.fasta
            fi
        elif [ "${mode}" = "cascade" ]; then
            echo "[+] Ejecutando Medaka Modo CASCADA (Paso 1: HAC '${params.medaka_model_hac}', Paso 2: SUP '${params.medaka_model_sup}')..."
            POLISH_MODEL="${params.medaka_model_hac}->${params.medaka_model_sup}"
            rm -rf medaka_out_p1 medaka_out_p2
            rm -f "${assembly}.fai" "${assembly}.map-ont.mmi" "${assembly}.mmi"
            
            echo "[+] Medaka Ronda 1 (HAC)..."
            run_medaka_safe \
                -i "${fastq}" \
                -d "${assembly}" \
                -o medaka_out_p1 \
                -t ${task.cpus} \
                -m "${params.medaka_model_hac}"
                
            DRAFT_P2="${assembly}"
            if [ -s "medaka_out_p1/consensus.fasta" ]; then
                echo "[+] Ronda 1 (HAC) exitosa. Iniciando Ronda 2 (SUP)..."
                DRAFT_P2="medaka_out_p1/consensus.fasta"
                rm -f "\${DRAFT_P2}.fai" "\${DRAFT_P2}.map-ont.mmi" "\${DRAFT_P2}.mmi"
            else
                echo "[!] Ronda 1 (HAC) no generó consenso. Intentando Ronda 2 directamente sobre ensamble base..."
            fi
            
            run_medaka_safe \
                -i "${fastq}" \
                -d "\${DRAFT_P2}" \
                -o medaka_out_p2 \
                -t ${task.cpus} \
                -m "${params.medaka_model_sup}"
                
            if [ -s "medaka_out_p2/consensus.fasta" ]; then
                echo "[+] Medaka Cascada (HAC -> SUP) completado exitosamente."
                POLISH_STATUS="polished_cascade"
                cp medaka_out_p2/consensus.fasta final_assembly_polished.fasta
            elif [ -s "medaka_out_p1/consensus.fasta" ]; then
                echo "[!] Ronda 2 falló. Utilizando resultado de Ronda 1 (HAC)."
                POLISH_STATUS="polished_r1_only"
                cp medaka_out_p1/consensus.fasta final_assembly_polished.fasta
            else
                echo "[ADVERTENCIA] Ambas rondas de Medaka fallaron. Usando ensamble original SIN PULIR."
                POLISH_STATUS="failed_unpolished_fallback"
                cp "${assembly}" final_assembly_polished.fasta
            fi
        else
            MODEL="${params.medaka_model}"
            if [ "${mode}" = "hac" ]; then
                MODEL="${params.medaka_model_hac}"
            elif [ "${mode}" = "sup" ]; then
                MODEL="${params.medaka_model_sup}"
            fi
            POLISH_MODEL="\${MODEL}"
            echo "Ejecutando pulido con Medaka monorronda (modelo: \${MODEL})..."
            rm -rf medaka_out
            rm -f "${assembly}.fai" "${assembly}.map-ont.mmi" "${assembly}.mmi"
            
            run_medaka_safe \
                -i "${fastq}" \
                -d "${assembly}" \
                -o medaka_out \
                -t ${task.cpus} \
                -m "\${MODEL}"
                
            if [ -s "medaka_out/consensus.fasta" ]; then
                POLISH_STATUS="polished_single"
                cp medaka_out/consensus.fasta final_assembly_polished.fasta
            else
                echo "[ADVERTENCIA] Medaka falló o no generó consenso. Usando ensamble original SIN PULIR."
                POLISH_STATUS="failed_unpolished_fallback"
                cp "${assembly}" final_assembly_polished.fasta
            fi
        fi
    else
        echo "Pulido omitido (No ONT o desactivado). Copiando directo."
        cp "${assembly}" final_assembly_polished.fasta
    fi

    cat << EOF > polishing_status.json
{
  "sample_id": "${meta.id}",
  "platform": "${plat}",
  "read_type": "${dtype}",
  "mode": "${mode}",
  "model": "\${POLISH_MODEL}",
  "status": "\${POLISH_STATUS}"
}
EOF
    """

    stub:
    """
    cp ${assembly} final_assembly_polished.fasta
    printf '{"sample_id":"${meta.id}","status":"stub"}\n' > polishing_status.json
    """
}
