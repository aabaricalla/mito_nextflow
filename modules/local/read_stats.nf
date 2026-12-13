// =============================================================================
// modules/local/read_stats.nf
// Reportes de calidad y estadísticas de lecturas (Raw, Filtradas y Comparación)
// =============================================================================

process READ_STATS_INITIAL {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(reads)
        
    output:
        tuple val(meta), path("${meta.id}_initial_read_stats.pdf"), path("${meta.id}_initial_read_stats.tsv"), emit: stats
        
    script:
    def title = "${meta.id} (Inicial Raw)"
    """
    python3 ${projectDir}/bin/read_stats_minimal.py \
        ${reads} \
        "${meta.id}_initial_read_stats.pdf" \
        "${title}" \
        "${meta.id}_initial_read_stats.tsv"
    """

    stub:
    """
    touch "${meta.id}_initial_read_stats.pdf"
    echo -e "metric\tvalue\ntotal_reads\t1000\ntotal_bases\t5000000\nn50_read_length\t5000\nmean_read_length\t5000.0\nmedian_read_length\t5000.0\nmax_read_length\t15000\nmin_read_length\t500\nmean_read_quality\t12.5\nmedian_read_quality\t12.8" > "${meta.id}_initial_read_stats.tsv"
    """
}

process READ_STATS_FILTERED {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(filtered_reads)
        
    output:
        tuple val(meta), path("${meta.id}_filtered_read_stats.pdf"), path("${meta.id}_filtered_read_stats.tsv"), emit: stats
        
    script:
    def title = "${meta.id} (Filtrado DIAMOND MT)"
    """
    python3 ${projectDir}/bin/read_stats_minimal.py \
        ${filtered_reads} \
        "${meta.id}_filtered_read_stats.pdf" \
        "${title}" \
        "${meta.id}_filtered_read_stats.tsv"
    """

    stub:
    """
    touch "${meta.id}_filtered_read_stats.pdf"
    echo -e "metric\tvalue\ntotal_reads\t100\ntotal_bases\t600000\nn50_read_length\t6000\nmean_read_length\t6000.0\nmedian_read_length\t6000.0\nmax_read_length\t15000\nmin_read_length\t800\nmean_read_quality\t13.0\nmedian_read_quality\t13.2" > "${meta.id}_filtered_read_stats.tsv"
    """
}

process COMPARE_READ_STATS {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(raw_tsv), path(filtered_tsv)
        
    output:
        tuple val(meta), path("${meta.id}_filtering_comparison.pdf"), path("${meta.id}_filtering_comparison.tsv"), emit: comparison
        
    script:
    """
    python3 ${projectDir}/bin/compare_read_stats.py \
        ${raw_tsv} \
        ${filtered_tsv} \
        "${meta.id}_filtering_comparison.pdf" \
        "${meta.id}" \
        "${meta.id}_filtering_comparison.tsv"
    """

    stub:
    """
    touch "${meta.id}_filtering_comparison.pdf"
    echo -e "metric\traw_reads\tfiltered_mt_reads\tretention_pct\ntotal_reads\t1000\t100\t10.00%\ntotal_bases\t5000000\t600000\t12.00%" > "${meta.id}_filtering_comparison.tsv"
    """
}

process RUN_NANOPLOT {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/nanoplot", mode: 'copy'
    
    input:
        tuple val(meta), path(reads)
        
    output:
        tuple val(meta), path("nanoplot_out/${meta.id}_NanoPlot-report.html"), path("nanoplot_out/*"), emit: results
        
    script:
    """
    mkdir -p nanoplot_out
    if command -v NanoPlot >/dev/null 2>&1; then
        NanoPlot \
            -t ${task.cpus} \
            --fastq "${reads}" \
            -o nanoplot_out \
            -p "${meta.id}_" \
            --title "${meta.id} Quality Assessment (NanoPlot)" \
            --plots dot || true
    else
        echo "[NANOPLOT] NanoPlot no disponible en el contenedor/entorno; omitiendo reporte interactivo."
    fi
        
    if [ ! -f "nanoplot_out/${meta.id}_NanoPlot-report.html" ]; then
        touch "nanoplot_out/${meta.id}_NanoPlot-report.html"
    fi
    """

    stub:
    """
    mkdir -p nanoplot_out
    touch "nanoplot_out/${meta.id}_NanoPlot-report.html"
    touch "nanoplot_out/${meta.id}_LengthvsQualityScatterPlot_dot.png"
    touch "nanoplot_out/${meta.id}_NanoStats.txt"
    """
}
