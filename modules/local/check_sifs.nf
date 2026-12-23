// =============================================================================
// modules/local/check_sifs.nf
// Verificación y auto-descarga de imágenes Singularity (SIF)
// =============================================================================

process CHECK_SIFS {
    tag "check_sifs"
    label 'local'
    
    output:
        val true, emit: ready
        
    script:
    def mode_val = (params.mode ?: 'all').toString().toLowerCase()
    def mode_flag = "--mode ${mode_val}"
    def mf_flag = (mode_val == 'all' && params.annotator in ['mitofinder', 'both'] && !params.mitofinder_sif) ? "--with-mitofinder" : ""
    def np_flag = (mode_val == 'all' && params.enable_nanoplot?.toString() == "true") ? "--with-nanoplot" : ""
    def nd_flag = (mode_val == 'all' && params.enable_nucdiff?.toString() == "true") ? "--with-nucdiff" : ""
    """
    echo "========================================================"
    echo " Verificando imágenes Singularity en: ${params.sif_dir} (modo: ${mode_val})"
    echo "========================================================"
    mkdir -p "${params.sif_dir}"
    
    # Comprobar estado con bin/download_sifs.sh --check respetando --mode, params.sif_dir y params.mitos_refseqver
    if [ -f "${projectDir}/bin/download_sifs.sh" ]; then
        if SIF_DIR="${params.sif_dir}" MITOS_REFDIR="${params.mitos_refdir}" MITOS_REFSEQVER="${params.mitos_refseqver}" bash "${projectDir}/bin/download_sifs.sh" ${mode_flag} ${mf_flag} ${np_flag} ${nd_flag} --check; then
            echo "Todas las imágenes SIF y bases requeridas para modo '${mode_val}' están verificadas."
        else
            echo "Recursos faltantes detectados para modo '${mode_val}'."
            if [ "${params.auto_download_sifs}" = "true" ]; then
                echo "Descargando recursos faltantes automáticamente..."
                SIF_DIR="${params.sif_dir}" MITOS_REFDIR="${params.mitos_refdir}" MITOS_REFSEQVER="${params.mitos_refseqver}" bash "${projectDir}/bin/download_sifs.sh" ${mode_flag} ${mf_flag} ${np_flag} ${nd_flag}
            else
                echo "ERROR: Faltan imágenes SIF o bases y auto_download_sifs=false." >&2
                echo "Descarga solo lo necesario con: SIF_DIR=${params.sif_dir} bash bin/download_sifs.sh ${mode_flag} ${mf_flag} ${np_flag} ${nd_flag}" >&2
                exit 1
            fi
        fi
    else
        echo "ERROR: Script bin/download_sifs.sh no encontrado en ${projectDir}/bin/" >&2
        exit 1
    fi
    """

    stub:
    """
    echo "Stub check SIFs OK"
    """
}
