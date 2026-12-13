// =============================================================================
// modules/local/diamond.nf
// Búsqueda de lecturas con DIAMOND blastx y filtrado de hits mitocondriales
// =============================================================================

process DIAMOND_BLASTX {
    tag "${meta.id}"
    label 'diamond'
    container "${params.sif_dir}/diamond.sif"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/diamond", mode: 'copy', overwrite: true,
        pattern: "mt_${meta.id}.outfmt6"
    
    input:
        tuple val(meta), path(fastq), path(db)
        
    output:
        tuple val(meta), path("mt_${meta.id}.outfmt6"), path("mt_${meta.id}_aligned.*"), emit: results
        
    script:
    def gencode = params.diamond_query_gencode ?: params.genetic_code
    """
    # Detectar formato de entrada (comprimida o plana vía gzip -cdf) y verificar calidad Phred=0 (dummy '!')
    if (gzip -cdf "${fastq}" 2>/dev/null | head -n 1 | grep -q "^>"); then
        alfmt="fasta"
        al_ext="fa"
        echo "[DIAMOND] Entrada detectada como FASTA. Extrayendo lecturas alineadas en FASTA."
    else
        # Leer solo las primeras 12 líneas (evita descomprimir archivos WGS multi-GB)
        sample_quals=\$(gzip -cdf "${fastq}" 2>/dev/null | head -n 12 | sed -n '4p;8p;12p' | tr -d '\n\r' | cut -c 1-100)
        num_excl=\$(echo "\$sample_quals" | tr -cd '!' | wc -c)
        total_chars=\${#sample_quals}
        
        if [ "\$total_chars" -gt 0 ] && [ "\$num_excl" -ge \$((total_chars * 9 / 10)) ]; then
            echo "[DIAMOND] Detectada calidad Phred=0 ('!') en FASTQ de entrada (dummy quality). Emitiendo lecturas en FASTA para conversión limpia a Q40."
            alfmt="fasta"
            al_ext="fa"
        else
            alfmt="fastq"
            al_ext="fq"
        fi
    fi

    diamond blastx \
        -p ${task.cpus} \
        -d "${db}" \
        -q "${fastq}" \
        -o "mt_${meta.id}.outfmt6" \
        -f 6 ${params.diamond_outfmt_fields} \
        -k 0 \
        --long-reads \
        --query-gencode ${gencode} \
        --unal 0 \
        --alfmt "\$alfmt" \
        --al "mt_${meta.id}_aligned.\${al_ext}"
        
    if [ -f "mt_${meta.id}_aligned.\${al_ext}" ]; then
        gzip -c "mt_${meta.id}_aligned.\${al_ext}" > "mt_${meta.id}_aligned.\${al_ext}.gz"
        rm -f "mt_${meta.id}_aligned.\${al_ext}"
    else
        : | gzip -c > "mt_${meta.id}_aligned.\${al_ext}.gz"
    fi
    """

    stub:
    """
    touch "mt_${meta.id}.outfmt6"
    echo "@dummy" > dummy.fq
    echo "ATGC" >> dummy.fq
    echo "+" >> dummy.fq
    echo "IIII" >> dummy.fq
    gzip -c dummy.fq > "mt_${meta.id}_aligned.fq.gz"
    rm -f dummy.fq
    """
}

process FILTER_DIAMOND {
    tag "${meta.id}"
    label 'matplotlib'
    container "${params.sif_dir}/matplotlib.sif"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/diamond", mode: 'copy', overwrite: true
    
    input:
        tuple val(meta), path(hits), path(aligned_reads)
        
    output:
        tuple val(meta), path("mt_${meta.id}_filtrado.tsv"), path("mt_${meta.id}.fq.gz"), emit: filtered
        
    script:
    def filter_iqr = params.filter_iqr_outliers ? "true" : "false"
    """
    python3 ${projectDir}/bin/filter_diamond.py \
        ${hits} \
        ${params.diamond_min_pident} \
        ${params.diamond_min_length} \
        mt_${meta.id}_filtrado.tsv \
        ${filter_iqr}

    python3 ${projectDir}/bin/convert_to_fastq.py \
        ${aligned_reads} \
        mt_${meta.id}.fq.gz \
        mt_${meta.id}_filtrado.tsv
    """

    stub:
    """
    touch "mt_${meta.id}_filtrado.tsv"
    echo "@dummy" > dummy.fq
    echo "ATGC" >> dummy.fq
    echo "+" >> dummy.fq
    echo "IIII" >> dummy.fq
    gzip -c dummy.fq > "mt_${meta.id}.fq.gz"
    rm -f dummy.fq
    """
}
