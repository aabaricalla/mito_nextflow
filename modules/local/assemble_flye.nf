// =============================================================================
// modules/local/assemble_flye.nf
// Ensamblaje con Flye (genoma completo o por gen)
// =============================================================================

def get_flye_read_flag(meta) {
    def platform = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_type = meta.read_type ? meta.read_type.toLowerCase() : ""
    
    if (platform == "ONT") {
        return (read_type in ["nano-raw", "r9"]) ? "--nano-raw" : "--nano-hq"
    } else if (platform == "PACBIO") {
        return (read_type in ["pacbio-raw", "clr"]) ? "--pacbio-raw" : "--pacbio-hifi"
    }
    return "--nano-hq"
}

process FIRST_ASSEMBLY_FLYE {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/first_assembly", mode: 'copy'
    
    input:
        tuple val(meta), path(fastq)
        
    output:
        tuple val(meta), path("flye_assembly.fasta"), path("flye_assembly_graph.gfa"), emit: assembly
        
    script:
    def read_flag   = get_flye_read_flag(meta)
    def keep_hap    = params.flye_keep_haplotypes ? "--keep-haplotypes" : ""
    def meta_flag   = params.flye_meta ? "--meta" : "--genome-size ${meta.genome_size ?: 15000}"
    """
    n_reads=\$(gzip -cdf "${fastq}" 2>/dev/null | awk 'END {print int(NR/4)}')
    echo "Lecturas disponibles para Flye: \$n_reads"
    
    if [ "\$n_reads" -lt 5 ]; then
        echo "ADVERTENCIA: Insuficientes lecturas (<5) para Flye."
        touch flye_assembly.fasta flye_assembly_graph.gfa
    else
        overlap=\$(python3 ${projectDir}/bin/get_n50_overlap.py "${fastq}" ${params.flye_min_overlap_default} 0.90)
        echo "[FLYE] Solapamiento dinámico N90 calculado: \${overlap} pb"
        flye \
            -t ${task.cpus} \
            ${read_flag} "${fastq}" \
            --out-dir flye_out \
            -i ${params.flye_iterations} \
            -m \${overlap} \
            ${keep_hap} \
            ${meta_flag} || true
            
        if [ -s "flye_out/assembly.fasta" ]; then
            mv flye_out/assembly.fasta flye_assembly.fasta
            mv flye_out/assembly_graph.gfa flye_assembly_graph.gfa
        else
            echo "Flye no generó ensamblaje válido."
            touch flye_assembly.fasta flye_assembly_graph.gfa
        fi
    fi
    """

    stub:
    """
    touch flye_assembly.fasta
    touch flye_assembly_graph.gfa
    """
}
