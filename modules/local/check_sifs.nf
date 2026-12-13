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
    """
    echo "========================================================"
    echo " Verificando imágenes Singularity en: ${params.sif_dir}"
    echo "========================================================"
    mkdir -p "${params.sif_dir}"
    
    # Comprobar estado con bin/download_sifs.sh --check respetando params.sif_dir y params.mitos_refseqver
    if [ -f "${projectDir}/bin/download_sifs.sh" ]; then
        if SIF_DIR="${params.sif_dir}" MITOS_REFDIR="${params.mitos_refdir}" MITOS_REFSEQVER="${params.mitos_refseqver}" bash "${projectDir}/bin/download_sifs.sh" --check; then
            echo "Todas las imágenes SIF y base MITOS2 están presentes y verificadas."
        else
            echo "Recursos faltantes detectados."
            if [ "${params.auto_download_sifs}" = "true" ]; then
                echo "Descargando recursos faltantes automáticamente..."
                SIF_DIR="${params.sif_dir}" MITOS_REFDIR="${params.mitos_refdir}" MITOS_REFSEQVER="${params.mitos_refseqver}" bash "${projectDir}/bin/download_sifs.sh"
            else
                echo "ERROR: Faltan imágenes SIF o base MITOS2 y auto_download_sifs=false." >&2
                echo "Copia o descarga los recursos con: SIF_DIR=${params.sif_dir} bash bin/download_sifs.sh" >&2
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
