// =============================================================================
// modules/local/assemble_hifiasm.nf
// Ensamblaje mitocondrial primario con Hifiasm (ONT / PacBio HiFi)
// =============================================================================

process FIRST_ASSEMBLY_HIFIASM {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/first_assembly", mode: 'copy'
    
    input:
        tuple val(meta), path(fastq)
        
    output:
        tuple val(meta), path("hifiasm_assembly.fasta"), path("hifiasm_assembly_graph.gfa"), emit: assembly
        
    script:
    def ont_flag = (meta.platform && meta.platform.toUpperCase().contains("ONT")) ? "--ont" : ""
    """
    n_reads=\$(gzip -cdf "${fastq}" 2>/dev/null | awk 'END {print int(NR/4)}')
    echo "Lecturas disponibles para ensamble Hifiasm: \$n_reads"
    
    if [ "\$n_reads" -lt 5 ]; then
        echo "ADVERTENCIA: Insuficientes lecturas (<5) para ensamble completo."
        touch hifiasm_assembly.fasta hifiasm_assembly_graph.gfa
    else
        hifiasm \
            -t ${task.cpus} \
            -l 0 \
            ${ont_flag} \
            -o hifiasm_assembly \
            "${fastq}"
            
        gfa_file="hifiasm_assembly.bp.p_ctg.gfa"
        if [ -s "\$gfa_file" ]; then
            cp "\$gfa_file" hifiasm_assembly_graph.gfa
            awk '/^S/ && \$3 != "*"{print ">"\$2;print \$3}' "\$gfa_file" > hifiasm_assembly.fasta
        elif [ -s "hifiasm_assembly.p_ctg.gfa" ]; then
            cp "hifiasm_assembly.p_ctg.gfa" hifiasm_assembly_graph.gfa
            awk '/^S/ && \$3 != "*"{print ">"\$2;print \$3}' "hifiasm_assembly.p_ctg.gfa" > hifiasm_assembly.fasta
        else
            echo "Hifiasm no generó contigos primarios."
            touch hifiasm_assembly.fasta hifiasm_assembly_graph.gfa
        fi
    fi
    """

    stub:
    """
    touch hifiasm_assembly.fasta
    touch hifiasm_assembly_graph.gfa
    """
}
