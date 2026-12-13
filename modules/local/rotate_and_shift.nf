// =============================================================================
// modules/local/rotate_and_shift.nf
// Rotación del genoma mitocondrial (por defecto COX1 hebra forward) y cambio de coordenadas
// Publicación de genoma, anotaciones y archivo FASTA de péptidos codificados
// =============================================================================

process ROTATE_ASSEMBLY {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(fasta), path(bed), path(gff), path(gb), path(seq), path(peptides, stageAs: 'input_peptides.fasta')
        
    output:
        tuple val(meta), path("${meta.id}.fasta"), path("${meta.id}.bed"), path("${meta.id}.gff"), path("${meta.id}.gb"), emit: rotated
        tuple val(meta), path("${meta.id}_rotation_info.json"), emit: rotation_json
        path("${meta.id}_peptides.fasta"), emit: peptides
        
    script:
    def species_clean = meta.especie ? meta.especie.replaceAll('_', ' ') : ''
    def srr_val = meta.proyectoSRA ?: ''
    """
    if [ "${params.rotate_assembly}" = "true" ] && [ -s "${fasta}" ]; then
        python3 ${projectDir}/bin/rotate_and_shift.py \
            --fasta-in "${fasta}" \
            --bed-in "${bed}" \
            --gff-in "${gff}" \
            --gb-in "${gb}" \
            --rotation-gene "${params.rotation_gene}" \
            --sample-id "${meta.id}" \
            --species "${species_clean}" \
            --srr "${srr_val}" \
            --fasta-out "${meta.id}.fasta" \
            --bed-out "${meta.id}.bed" \
            --gff-out "${meta.id}.gff" \
            --gb-out "${meta.id}.gb" \
            --json-out "${meta.id}_rotation_info.json"
    else
        echo "Rotación desactivada o archivo vacío. Copiando directamente."
        cp "${fasta}" "${meta.id}.fasta"
        cp "${bed}" "${meta.id}.bed"
        cp "${gff}" "${meta.id}.gff"
        cp "${gb}" "${meta.id}.gb"
        echo '{"rotated": false, "rotation_gene": "${params.rotation_gene}", "rotation_start_pos": 0}' > "${meta.id}_rotation_info.json"
    fi

    if [ -s "${peptides}" ]; then
        cp "${peptides}" "${meta.id}_peptides.fasta"
    else
        touch "${meta.id}_peptides.fasta"
    fi
    """

    stub:
    """
    touch "${meta.id}.fasta" "${meta.id}.bed" "${meta.id}.gff" "${meta.id}.gb" "${meta.id}_peptides.fasta"
    echo '{"rotated": true, "rotation_gene": "${params.rotation_gene}", "rotation_start_pos": 0, "rotation_strand": "+"}' > "${meta.id}_rotation_info.json"
    """
}
