// =============================================================================
// modules/local/report.nf
// Generación del reporte final consolidado en formatos TXT y PDF
// =============================================================================

process GENERATE_FINAL_REPORT {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), 
              path(initial_stats_tsv), 
              path(raw_fasta), 
              path(final_fasta), 
              path(assembly_stats_tsv), 
              path(mitos_gff), 
              path(gene_check), 
              path(ref_compare), 
              path(gbdraw_png), 
              path(depth_tsv), 
              path(circ_json),
              path(filtering_comp_tsv),
              path(homopolymer_tsv),
              path(annotation_comp_tsv),
              path(rotation_json)
              
    output:
        tuple val(meta), path("${meta.id}_final_summary_report.txt"), path("${meta.id}_final_summary_report.pdf"), emit: reports
        
    script:
    def hp_arg = (homopolymer_tsv && homopolymer_tsv.name != "NO_HOMOPOLYMER_TSV") ? "${homopolymer_tsv}" : "NONE"
    def ac_arg = (annotation_comp_tsv && annotation_comp_tsv.name != "NO_ANNOT_COMP") ? "${annotation_comp_tsv}" : "NONE"
    def rot_arg = (rotation_json && rotation_json.name != "NO_ROTATION_JSON") ? "${rotation_json}" : "NONE"
    """
    python3 ${projectDir}/bin/generate_final_report.py \
        "${meta.id}" \
        "${initial_stats_tsv}" \
        "${raw_fasta}" \
        "${final_fasta}" \
        "${assembly_stats_tsv}" \
        "${mitos_gff}" \
        "${gene_check}" \
        "${ref_compare}" \
        "${gbdraw_png}" \
        "${depth_tsv}" \
        "${circ_json}" \
        "${meta.id}_final_summary_report.txt" \
        "${meta.id}_final_summary_report.pdf" \
        "${filtering_comp_tsv}" \
        "${hp_arg}" \
        "${ac_arg}" \
        "${rot_arg}"
    """

    stub:
    """
    touch "${meta.id}_final_summary_report.txt"
    touch "${meta.id}_final_summary_report.pdf"
    """
}
