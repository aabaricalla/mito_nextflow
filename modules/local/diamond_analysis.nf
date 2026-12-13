// =============================================================================
// modules/local/diamond_analysis.nf
// Análisis de alineamientos DIAMOND (Boxplot pident + UpSet Plot de genes por read)
// =============================================================================

process ANALYZE_DIAMOND_HITS {
    tag "${meta.id}"
    label 'matplotlib'
    container "${params.sif_dir}/matplotlib.sif"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/diamond", mode: 'copy'
    
    input:
        tuple val(meta), path(outfmt6)
        
    output:
        tuple val(meta), 
              path("${meta.id}_diamond_pident_boxplot.pdf"), 
              path("${meta.id}_diamond_pident_boxplot.png"), 
              path("${meta.id}_diamond_genes_upset.pdf"), 
              path("${meta.id}_diamond_genes_upset.png"), 
              path("${meta.id}_diamond_gene_counts.tsv"), 
              emit: plots
        tuple val(meta),
              path("${meta.id}_diamond_gene_counts.tsv"),
              emit: counts
              
    script:
    """
    python3 ${projectDir}/bin/analyze_diamond_hits.py \
        ${outfmt6} \
        "${meta.id}" \
        "${meta.id}" \
        "${meta.id}_diamond_gene_counts.tsv"
    """

    stub:
    """
    touch "${meta.id}_diamond_pident_boxplot.pdf"
    touch "${meta.id}_diamond_pident_boxplot.png"
    touch "${meta.id}_diamond_genes_upset.pdf"
    touch "${meta.id}_diamond_genes_upset.png"
    printf "# Resumen DIAMOND stub\n[SECCION 2: DISTRIBUCION DE GENES POR LECTURA]\n4\t20\n" > "${meta.id}_diamond_gene_counts.tsv"
    """
}
