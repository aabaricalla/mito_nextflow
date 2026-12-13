// =============================================================================
// modules/local/mitos.nf
// Anotación funcional y estructural del mitogenoma con MITOS2
// Generación y publicación de secuencias de péptidos codificados
// =============================================================================

process ANNOTATE_ASSEMBLY {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/mitos_annotation", mode: 'copy'
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", pattern: "plots", mode: 'copy', saveAs: { filename -> "mitos_plots" }
    
    input:
        tuple val(meta), path(fasta)
        
    output:
        tuple val(meta), 
              path(fasta), 
              path("result.bed"), 
              path("result.gff"), 
              path("result.gb"), 
              path("result.seq"), 
              path("${meta.id}_peptides.fasta"), 
              emit: annotation
        path("${meta.id}_peptides.fasta"), emit: peptides
        path("plots"), optional: true, emit: plots
        path("result.png"), optional: true, emit: png_plot
        path("result.svg"), optional: true, emit: svg_plot
        
    script:
    def species_clean = meta.especie ? meta.especie.replaceAll('_', ' ') : ''
    def srr_val = meta.proyectoSRA ?: ''
    def gencode = params.mitos_gencode ?: params.genetic_code
    """
    if [ -s "${fasta}" ]; then
        python3 ${projectDir}/bin/run_mitos_annotation.py \
            "${fasta}" \
            ${gencode} \
            "${params.mitos_refdir}" \
            "${params.mitos_refseqver}" \
            . \
            ${task.cpus} \
            "${meta.id}" \
            "${species_clean}" \
            "${srr_val}" \
            --finovl ${params.mitos_finovl ?: 80} \
            --cutoff ${params.mitos_cutoff ?: 0.4} \
            --maxtrnaovl ${params.mitos_maxtrnaovl ?: 15} \
            ${params.mitos_ncbicode ? '--ncbicode' : '--no-ncbicode'} \
            ${params.mitos_sensitive ? '--sensitive' : '--no-sensitive'}
            
        if [ -s "result.faa" ]; then
            cp result.faa "${meta.id}_peptides.fasta"
        else
            touch result.faa "${meta.id}_peptides.fasta"
        fi
    else
        touch result.bed result.gff result.gb result.seq result.faa result.png result.svg "${meta.id}_peptides.fasta"
    fi
    """

    stub:
    """
    touch result.bed result.gff result.gb result.seq result.faa result.png result.svg "${meta.id}_peptides.fasta"
    """
}
