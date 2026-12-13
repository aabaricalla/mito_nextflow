// =============================================================================
// modules/local/download_sra.nf
// Descarga directa desde NCBI SRA con fasterq-dump (usando sra_tools.sif)
// =============================================================================

process DOWNLOAD_SRA {
    tag "${meta.id}"
    publishDir "${params.outdir}/data/${meta.id}", mode: 'copy', pattern: "*.fq.gz", enabled: params.keep_raw_fastq
    
    input:
        val meta
        
    output:
        tuple val(meta), path("${meta.id}.fq.gz"), emit: fastq
        
    script:
    def accession = meta.proyectoSRA
    def sra_tmp = params.sra_tmpdir ?: "tmp_sra"
    """
    set -euo pipefail
    SRA_BASE="\${TMPDIR:-${sra_tmp}}"
    SRA_TMP_DIR="\${SRA_BASE}/sra_${meta.id}_\$\$"
    mkdir -p "\${SRA_TMP_DIR}"
    trap 'rm -rf "\${SRA_TMP_DIR}"' EXIT
    export HOME="\$PWD"
    echo "Descargando ${accession} desde NCBI SRA con fasterq-dump (tmpdir: \${SRA_TMP_DIR})..."
    
    fasterq-dump --threads ${task.cpus} --split-3 -m 100MB -O . -t "\${SRA_TMP_DIR}" "${accession}"
    
    shopt -s nullglob
    files=(${accession}*.fastq)
    if [ \${#files[@]} -gt 0 ]; then
        cat "\${files[@]}" | gzip -c > "${meta.id}.fq.gz"
        rm -f "\${files[@]}"
        echo "[SUCCESS] Muestra ${accession} descargada mediante fasterq-dump."
    else
        echo "ERROR: fasterq-dump no generó archivos fastq para ${accession}."
        exit 1
    fi
    """

    stub:
    """
    echo "@dummy_read_1" > dummy.fq
    echo "ACGTACGTACGTACGT" >> dummy.fq
    echo "+" >> dummy.fq
    echo "IIIIIIIIIIIIIIII" >> dummy.fq
    gzip -c dummy.fq > "${meta.id}.fq.gz"
    rm -f dummy.fq
    """
}
