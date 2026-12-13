// =============================================================================
// modules/local/reference_compare.nf
// Descarga de mitogenoma de referencia ANOTADO y comparación de variantes/sintenia
// =============================================================================

process DOWNLOAD_REFERENCE_MITOGENOME {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        val meta
        
    output:
        tuple val(meta), 
              path("reference_mitogenome.fasta"), 
              path("reference_mitogenome.gb"), 
              path("reference_mitogenome.gff"), 
              emit: ref
        
    script:
    def ref_val = meta.referencia ? meta.referencia : ""
    def clado_val = meta.clado ? meta.clado : ""
    """
    python3 ${projectDir}/bin/download_reference_mitogenome.py \
        "${meta.especie}" \
        "${ref_val}" \
        reference_mitogenome.fasta \
        reference_mitogenome.gb \
        reference_mitogenome.gff \
        "${clado_val}"
    """

    stub:
    """
    echo ">reference_mitogenome" > reference_mitogenome.fasta
    echo "ATGCATGCATGC" >> reference_mitogenome.fasta
    touch reference_mitogenome.gb
    touch reference_mitogenome.gff
    """
}

process COMPARE_ASSEMBLY_TO_REFERENCE {
    tag "${meta.id}"
    
    input:
        tuple val(meta), path(ref_fasta), path(ref_gb), path(ref_gff), path(assembly)
        
    output:
        tuple val(meta), path(ref_gff), path("reference_comparison.sam"), emit: sam_tuple
        
    script:
    """
    if [ ! -s "${ref_fasta}" ] || grep -q ">no_reference_available" "${ref_fasta}" || [ ! -s "${assembly}" ]; then
        echo "Referencia no disponible o ensamble vacío. Omitiendo alineamiento."
        touch reference_comparison.sam
    else
        minimap2 -t ${task.cpus} --MD --sam-hit-only -ax asm20 "${ref_fasta}" "${assembly}" > reference_comparison.sam
    fi
    """

    stub:
    """
    touch reference_comparison.sam
    """
}

process PARSE_REFERENCE_COMPARISON {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(ref_gff), path(sam)
        
    output:
        tuple val(meta), path("${meta.id}_reference_comparison.txt"), emit: report
        
    script:
    """
    python3 ${projectDir}/bin/compare_assembly_to_ref.py \
        ${sam} \
        "${meta.id}_reference_comparison.txt" \
        ${ref_gff}
    """

    stub:
    """
    echo "Reference comparison stub" > "${meta.id}_reference_comparison.txt"
    """
}

process COMPARE_ASSEMBLY_DNADIFF {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/dnadiff", mode: 'copy'
    
    input:
        tuple val(meta), path(ref_fasta), path(assembly)
        
    output:
        tuple val(meta), 
              path("${meta.id}_dnadiff.report"), 
              path("${meta.id}_dnadiff.snps"), 
              path("${meta.id}_dnadiff.coords"), 
              emit: dnadiff_out
        
    script:
    """
    if [ ! -s "${ref_fasta}" ] || grep -q ">no_reference_available" "${ref_fasta}" || [ ! -s "${assembly}" ]; then
        echo "Referencia no disponible o ensamble vacío. Omitiendo dnadiff."
        touch "${meta.id}_dnadiff.report" "${meta.id}_dnadiff.snps" "${meta.id}_dnadiff.coords"
    else
        dnadiff -p "${meta.id}_dnadiff" "${ref_fasta}" "${assembly}" || true
        if [ -f "${meta.id}_dnadiff.1coords" ]; then
            cp "${meta.id}_dnadiff.1coords" "${meta.id}_dnadiff.coords"
        fi
        touch "${meta.id}_dnadiff.report" "${meta.id}_dnadiff.snps" "${meta.id}_dnadiff.coords"
    fi
    """

    stub:
    """
    touch "${meta.id}_dnadiff.report" "${meta.id}_dnadiff.snps" "${meta.id}_dnadiff.coords"
    """
}

process COMPARE_ASSEMBLY_NUCDIFF {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/nucdiff", mode: 'copy'
    
    input:
        tuple val(meta), path(ref_fasta), path(assembly)
        
    output:
        tuple val(meta), 
              path("${meta.id}_ref_snps.gff"), 
              path("${meta.id}_ref_struct.gff"), 
              path("${meta.id}_ref_snps.vcf"), 
              path("${meta.id}_stat.out"), 
              emit: nucdiff_out
        
    script:
    """
    if [ ! -s "${ref_fasta}" ] || grep -q ">no_reference_available" "${ref_fasta}" || [ ! -s "${assembly}" ]; then
        echo "Referencia no disponible o ensamble vacío. Omitiendo NucDiff."
        touch "${meta.id}_ref_snps.gff" "${meta.id}_ref_struct.gff" "${meta.id}_ref_snps.vcf" "${meta.id}_stat.out"
    else
        rm -rf nuc_out
        # Ejecución de NucDiff v2.0.3 para detección precisa de SNPs, InDels y variantes estructurales
        nucdiff --vcf yes --proc ${task.cpus} "${ref_fasta}" "${assembly}" nuc_out "${meta.id}" || true
        
        if [ -d "nuc_out/results" ]; then
            cp nuc_out/results/*_ref_snps.gff "${meta.id}_ref_snps.gff" 2>/dev/null || touch "${meta.id}_ref_snps.gff"
            cp nuc_out/results/*_ref_struct.gff "${meta.id}_ref_struct.gff" 2>/dev/null || touch "${meta.id}_ref_struct.gff"
            cp nuc_out/results/*_ref_snps.vcf "${meta.id}_ref_snps.vcf" 2>/dev/null || touch "${meta.id}_ref_snps.vcf"
            cp nuc_out/results/*_stat.out "${meta.id}_stat.out" 2>/dev/null || touch "${meta.id}_stat.out"
        else
            touch "${meta.id}_ref_snps.gff" "${meta.id}_ref_struct.gff" "${meta.id}_ref_snps.vcf" "${meta.id}_stat.out"
        fi
    fi
    """

    stub:
    """
    touch "${meta.id}_ref_snps.gff" "${meta.id}_ref_struct.gff" "${meta.id}_ref_snps.vcf" "${meta.id}_stat.out"
    """
}
