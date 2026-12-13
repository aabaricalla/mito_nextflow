// =============================================================================
// modules/local/homopolymer_curation.nf
// Mapeo preliminar de lecturas, curación de homopolímeros en CDS guiada por
// lecturas (BAM) y marcos de lectura (ORF), seguida de re-anotación funcional
// sobre el ensamble curado previo al rotado y análisis comparativos.
// =============================================================================

def get_depth_minimap_preset(meta) {
    def platform = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_type = meta.read_type ? meta.read_type.toLowerCase() : ""
    
    if (platform == "ONT") {
        return "-ax map-ont"
    } else if (platform == "PACBIO") {
        if (read_type in ["pacbio-raw", "clr"]) {
            return "-ax map-pb"
        }
        return "-ax map-hifi"
    }
    return "-ax map-ont"
}

process MAP_DRAFT_TO_ASSEMBLY {
    tag "${meta.id}"
    
    input:
        tuple val(meta), path(assembly), path(reads)
        
    output:
        tuple val(meta), path(assembly), path("${meta.id}_draft.sam"), emit: sam_tuple
        
    script:
    def preset = get_depth_minimap_preset(meta)
    """
    if [ -s "${assembly}" ]; then
        minimap2 -t ${task.cpus} --sam-hit-only ${preset} ${assembly} ${reads} > "${meta.id}_draft.sam"
    else
        touch "${meta.id}_draft.sam"
    fi
    """

    stub:
    """
    touch "${meta.id}_draft.sam"
    """
}

process SAM_TO_SORTED_BAM_DRAFT {
    tag "${meta.id}"
    
    input:
        tuple val(meta), path(assembly), path(sam)
        
    output:
        tuple val(meta), path(assembly), path("${meta.id}_draft.bam"), path("${meta.id}_draft.bam.bai"), emit: bam_tuple
        
    script:
    """
    if [ -s "${sam}" ]; then
        samtools sort -@ ${task.cpus} -o "${meta.id}_draft.bam" ${sam}
        samtools index -@ ${task.cpus} "${meta.id}_draft.bam"
    else
        touch "${meta.id}_draft.bam" "${meta.id}_draft.bam.bai"
    fi
    """

    stub:
    """
    touch "${meta.id}_draft.bam" "${meta.id}_draft.bam.bai"
    """
}

process CORRECT_HOMOPOLYMER_FRAMESHIFTS {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/homopolymer_curation", mode: 'copy'
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", pattern: "${meta.id}_curated.fasta", mode: 'copy'
    
    input:
        tuple val(meta), path(assembly), path(bam), path(bai), path(gff)
        
    output:
        tuple val(meta), 
              path("${meta.id}_curated.fasta"), 
              path("${meta.id}_homopolymer_corrections.tsv"), 
              path("${meta.id}_homopolymer_corrections.vcf"), 
              path("corrections_count.txt"), 
              emit: result
        
    script:
    def gff_arg = (gff && gff.name != "NO_GFF") ? "--gff ${gff}" : ""
    def species_clean = meta.especie ? meta.especie.replaceAll('_', ' ') : ''
    def srr_val = meta.proyectoSRA ?: ''
    """
    if [ -s "${assembly}" ]; then
        python3 ${projectDir}/bin/correct_homopolymer_frameshifts.py \
            --assembly "${assembly}" \
            --bam "${bam}" \
            ${gff_arg} \
            --sample-id "${meta.id}" \
            --species "${species_clean}" \
            --srr "${srr_val}" \
            --genetic-code ${params.genetic_code ?: 5} \
            --min-homopolymer ${params.min_homopolymer_len ?: 3} \
            --min-depth ${params.min_read_depth ?: 5} \
            --out-fasta "${meta.id}_curated.fasta" \
            --out-tsv "${meta.id}_homopolymer_corrections.tsv" \
            --out-vcf "${meta.id}_homopolymer_corrections.vcf"
    else
        echo "Ensamble vacío. Omitiendo curación de homopolímeros."
        touch "${meta.id}_curated.fasta"
        echo -e "chrom\tposition_assembly\tgene\tstrand\thomopolymer_motif\thomopolymer_length\tread_depth_bam\taction\tbase\tinternal_stops_before\tinternal_stops_after\trestored_protein_length_aa\tconfidence" > "${meta.id}_homopolymer_corrections.tsv"
        echo "##fileformat=VCFv4.2" > "${meta.id}_homopolymer_corrections.vcf"
        echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" >> "${meta.id}_homopolymer_corrections.vcf"
    fi

    NUM_CORR=\$(grep -v "^chrom" "${meta.id}_homopolymer_corrections.tsv" | grep -v "^#" | grep -c '[^[:space:]]' || true)
    echo "\${NUM_CORR:-0}" > corrections_count.txt
    """

    stub:
    """
    cp "${assembly}" "${meta.id}_curated.fasta"
    echo -e "chrom\tposition_assembly\tgene\tstrand\thomopolymer_motif\thomopolymer_length\tread_depth_bam\taction\tbase\tinternal_stops_before\tinternal_stops_after\trestored_protein_length_aa\tconfidence" > "${meta.id}_homopolymer_corrections.tsv"
    echo "##fileformat=VCFv4.2" > "${meta.id}_homopolymer_corrections.vcf"
    echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" >> "${meta.id}_homopolymer_corrections.vcf"
    echo "0" > corrections_count.txt
    """
}

process ANNOTATE_CURATED_ASSEMBLY {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/homopolymer_curation", mode: 'copy'
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", pattern: "plots", mode: 'copy', saveAs: { filename -> "mitos_plots_curated" }
    
    input:
        tuple val(meta), path(curated_fasta)
        
    output:
        tuple val(meta), 
              path("${meta.id}_curated.fasta"), 
              path("${meta.id}_curated.bed"), 
              path("${meta.id}_curated.gff"), 
              path("${meta.id}_curated.gb"), 
              path("${meta.id}_curated.seq"), 
              path("${meta.id}_curated_peptides.fasta"), 
              emit: annotation
        path("${meta.id}_curated_peptides.fasta"), emit: peptides
        path("plots"), optional: true, emit: plots
        path("${meta.id}_curated.png"), optional: true, emit: png_plot
        path("${meta.id}_curated.svg"), optional: true, emit: svg_plot
        
    script:
    def species_clean = meta.especie ? meta.especie.replaceAll('_', ' ') : ''
    def srr_val = meta.proyectoSRA ?: ''
    def gencode = params.mitos_gencode ?: params.genetic_code
    """
    if [ -s "${curated_fasta}" ]; then
        python3 ${projectDir}/bin/run_mitos_annotation.py \
            "${curated_fasta}" \
            ${gencode} \
            "${params.mitos_refdir}" \
            "${params.mitos_refseqver}" \
            . \
            ${task.cpus} \
            "${meta.id}_curated" \
            "${species_clean}" \
            "${srr_val}" \
            --finovl ${params.mitos_finovl ?: 80} \
            --cutoff ${params.mitos_cutoff ?: 0.4} \
            --maxtrnaovl ${params.mitos_maxtrnaovl ?: 15} \
            ${params.mitos_ncbicode ? '--ncbicode' : '--no-ncbicode'} \
            ${params.mitos_sensitive ? '--sensitive' : '--no-sensitive'}
            
        mv result.bed "${meta.id}_curated.bed"
        mv result.gff "${meta.id}_curated.gff"
        mv result.gb "${meta.id}_curated.gb"
        mv result.seq "${meta.id}_curated.seq"
        [ -f "result.png" ] && mv result.png "${meta.id}_curated.png"
        [ -f "result.svg" ] && mv result.svg "${meta.id}_curated.svg"
        if [ -s "result.faa" ]; then
            cp result.faa "${meta.id}_curated.faa"
            mv result.faa "${meta.id}_curated_peptides.fasta"
        else
            touch "${meta.id}_curated.faa" "${meta.id}_curated_peptides.fasta"
        fi
    else
        touch "${meta.id}_curated.bed" "${meta.id}_curated.gff" "${meta.id}_curated.gb" "${meta.id}_curated.seq" "${meta.id}_curated.faa" "${meta.id}_curated.png" "${meta.id}_curated.svg" "${meta.id}_curated_peptides.fasta"
    fi
    """

    stub:
    """
    touch "${meta.id}_curated.bed" "${meta.id}_curated.gff" "${meta.id}_curated.gb" "${meta.id}_curated.seq" "${meta.id}_curated.faa" "${meta.id}_curated.png" "${meta.id}_curated.svg" "${meta.id}_curated_peptides.fasta"
    """
}
