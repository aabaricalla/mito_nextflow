// =============================================================================
// modules/local/circularize.nf
// Detección de circularidad mediante auto-alineación minimap2 y grafos GFA
// =============================================================================

process MINIMAP2_SELF_ALIGNMENT {
    tag "${meta.id}"
    
    input:
        tuple val(meta), path(fasta), path(graph)
        
    output:
        tuple val(meta), path(fasta), path(graph), path("minimap_self_alignment.paf"), emit: paf_tuple
        
    script:
    """
    if [ -s "${fasta}" ]; then
        # -P -N 50 retiene solapamientos secundarios terminales (sin suprimirlos por -p 0.8 frente a la diagonal)
        minimap2 -t ${task.cpus} -P -N 50 -x asm5 "${fasta}" "${fasta}" > minimap_self_alignment.paf
    else
        touch minimap_self_alignment.paf
    fi
    """

    stub:
    """
    touch minimap_self_alignment.paf
    """
}

process CIRCULARIZE_ASSEMBLY {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(fasta), path(graph), path(paf)
        
    output:
        tuple val(meta), path("final_assembly_circularization_report.json"), emit: json
        
    script:
    """
    python3 ${projectDir}/bin/circularize.py \
        --fasta "${fasta}" \
        --paf "${paf}" \
        --gfa-dir . \
        --output-json final_assembly_circularization_report.json
    """

    stub:
    """
    echo '{"circular": true, "overlap_detected": false, "overlap_size": 0, "gfa_circular": true, "gfa_reason": "stub", "trimmed_bases": 0}' > final_assembly_circularization_report.json
    """
}
