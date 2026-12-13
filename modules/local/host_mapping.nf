// =============================================================================
// modules/local/host_mapping.nf
// Descarga del genoma mitocondrial del hospedador y mapeo de lecturas de nematodo
// =============================================================================

process DOWNLOAD_HOST_MITOGENOME {
    tag "${hospedador}"
    publishDir "${params.outdir}/data/host_references", mode: 'copy'
    
    input:
        val hospedador
        
    output:
        tuple val(hospedador), path("${hospedador}_mitogenome.fasta"), emit: host_ref
        
    script:
    """
    python3 ${projectDir}/bin/download_host_mitogenome.py \
        "${hospedador}" \
        "${hospedador}_mitogenome.fasta"
    """

    stub:
    """
    echo ">${hospedador}_mitogenome" > "${hospedador}_mitogenome.fasta"
    echo "ATGCATGCATGC" >> "${hospedador}_mitogenome.fasta"
    """
}

process MAP_TO_HOST {
    tag "${meta.id}"
    
    input:
        tuple val(meta), path(reads), path(host_ref)
        
    output:
        tuple val(meta), path("${meta.id}_mapped_to_host.sam"), emit: sam
        
    script:
    def platform = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_type = meta.read_type ? meta.read_type.toLowerCase() : ""
    def preset = (platform == "ONT") ? "-ax map-ont" : ((read_type in ["pacbio-raw", "clr"]) ? "-ax map-pb" : "-ax map-hifi")
    """
    if [ -s "${host_ref}" ] && [ -s "${reads}" ]; then
        minimap2 -t ${task.cpus} --sam-hit-only ${preset} "${host_ref}" "${reads}" > "${meta.id}_mapped_to_host.sam"
    else
        touch "${meta.id}_mapped_to_host.sam"
    fi
    """

    stub:
    """
    touch "${meta.id}_mapped_to_host.sam"
    """
}

process HOST_SAM_TO_BAM {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/host_mapping", mode: 'copy'
    
    input:
        tuple val(meta), path(sam)
        
    output:
        tuple val(meta), path("${meta.id}_mapped_to_host.bam"), emit: bam
        
    script:
    """
    if [ -s "${sam}" ]; then
        samtools sort -@ ${task.cpus} -o "${meta.id}_mapped_to_host.bam" "${sam}"
    else
        touch "${meta.id}_mapped_to_host.bam"
    fi
    """

    stub:
    """
    touch "${meta.id}_mapped_to_host.bam"
    """
}
