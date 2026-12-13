// =============================================================================
// modules/local/validate_inputs.nf
// Validación de datos y tabla de muestras antes de ejecutar el pipeline
// =============================================================================

process VALIDATE_INPUTS {
    tag "preflight_validation"
    publishDir "${params.outdir}/validation/${params.run_id}", mode: 'copy'
    
    input:
        val sifs_ready
        path samples_tsv
        
    output:
        path "preflight.ok", emit: ok
        
    script:
    """
    python3 ${projectDir}/bin/validate_pipeline_inputs.py \
        --samples "${samples_tsv}" \
        --project-dir "${projectDir}" \
        --mitos-refdir "${params.mitos_refdir}" \
        --mitos-refseqver "${params.mitos_refseqver}" \
        --assembler "${params.assembler}" \
        --annotator "${params.annotator}" \
        --output preflight.ok
    """

    stub:
    """
    echo "OK" > preflight.ok
    """
}
