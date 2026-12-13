// =============================================================================
// modules/local/gene_order.nf
// Verificación del orden y hebra de genes anotados
// =============================================================================

process CHECK_GENE_ORDER {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/mitos_annotation", mode: 'copy'
    
    input:
        tuple val(meta), path(gff)
        
    output:
        tuple val(meta), path("check_gene_order.txt"), emit: check
        
    script:
    """
    if [ -s "${gff}" ]; then
        python3 ${projectDir}/bin/check_gene_order.py \
            "${gff}" \
            "${params.rotation_gene}" \
            check_gene_order.txt
    else
        echo "Anotación GFF vacía." > check_gene_order.txt
    fi
    """

    stub:
    """
    echo "ESTADO: Stub OK" > check_gene_order.txt
    """
}
