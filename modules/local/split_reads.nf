// =============================================================================
// modules/local/split_reads.nf
// Particionado de lecturas mitocondriales por gen para modo fallback
// =============================================================================

process SPLIT_READS {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/split_reads", mode: 'copy'
    
    input:
        tuple val(meta), path(tsv), path(fastq)
        
    output:
        tuple val(meta), path("*.fq.gz"), emit: gene_fastqs
        
    script:
    def mt_genes = [
        "ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB",
        "NAD1", "NAD2", "NAD3", "NAD4", "NAD4l", "NAD5", "NAD6"
    ]
    def genes_str = mt_genes.join(" ")
    """
    rm -f *.txt
    
    # Agrupar IDs por gen
    if [ -s "${tsv}" ]; then
        awk -F'\\t' '{
            gene = \$2;
            sub(/;\$/, "", gene);
            gene = toupper(gene);
            if (gene == "COB") gene = "CYTB";
            print \$1 >> (gene ".txt")
        }' ${tsv}
    fi
    
    for gen in ${genes_str}; do
        id_file="\${gen}.txt"
        out_fq="\${gen}.fq.gz"
        if [ -s "\$id_file" ]; then
            seqkit grep -f "\$id_file" ${fastq} -o "\$out_fq"
        else
            echo -n "" | gzip -c > "\$out_fq"
        fi
        rm -f "\$id_file"
    done
    """
}

process CONCATENATE_GENES {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/flye", mode: 'copy'
    
    input:
        tuple val(meta), path(assemblies)
        
    output:
        tuple val(meta), path("final_assembly.fasta"), emit: assembly
        
    script:
    """
    touch final_assembly.fasta
    for f in \$(ls *_assembly.fasta 2>/dev/null | sort); do
        if [ -s "\$f" ]; then
            gen_name=\$(echo "\$f" | sed 's/_assembly.fasta//')
            sed "s/^>/>\${gen_name}_/" "\$f" >> final_assembly.fasta
        fi
    done
    """
}
