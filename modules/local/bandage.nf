// =============================================================================
// modules/local/bandage.nf
// Análisis del grafo de ensamble con Bandage CLI
// =============================================================================

process RUN_BANDAGE_INFO {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/filtered_assembly", mode: 'copy'
    
    input:
        tuple val(meta), path(graph)
        
    output:
        tuple val(meta), path("bandage_info.txt"), emit: info
        
    script:
    """
    export QT_QPA_PLATFORM=offscreen
    if [ -s "${graph}" ]; then
        Bandage info "${graph}" > bandage_info.txt 2> bandage.log || ( \
            cat bandage.log >&2; \
            echo "Bandage Info: No se pudo obtener estadísticas del grafo." > bandage_info.txt \
        )
    else
        echo "Bandage Info: Grafo GFA vacío o no disponible." > bandage_info.txt
    fi
    """

    stub:
    """
    echo "Nodes: 1" > bandage_info.txt
    """
}
