// =============================================================================
// modules/local/annotation_compare.nf
// Comparación integral de anotaciones (MITOS2 vs MitoFinder vs Referencia RefSeq)
// =============================================================================

process COMPARE_ANNOTATIONS {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/annotation_comparison", mode: 'copy'
    
    input:
        tuple val(meta), path(mitos_gff), path(mf_gff), path(ref_gb)
        
    output:
        tuple val(meta), 
              path("${meta.id}_annotation_comparison.tsv"), 
              path("${meta.id}_annotation_summary.txt"), 
              emit: comparison
        
    script:
    def mitos_arg = mitos_gff.name != "NO_FILE_MITOS" ? "--mitos-gff ${mitos_gff}" : ""
    def mf_arg    = mf_gff.name != "NO_FILE_MF" ? "--mitofinder-gff ${mf_gff}" : ""
    def ref_arg   = ref_gb.name != "NO_FILE_REF" ? "--ref-gb ${ref_gb}" : ""
    """
    python3 ${projectDir}/bin/compare_annotations_all.py \
        --sample-id "${meta.id}" \
        ${mitos_arg} \
        ${mf_arg} \
        ${ref_arg} \
        --output-tsv "${meta.id}_annotation_comparison.tsv" \
        --output-summary "${meta.id}_annotation_summary.txt"
    """

    stub:
    """
    touch "${meta.id}_annotation_comparison.tsv" "${meta.id}_annotation_summary.txt"
    """
}
