// =============================================================================
// modules/local/mitofinder.nf
// Anotación funcional y estructural del mitogenoma con MitoFinder 1.4.1
// =============================================================================

process ANNOTATE_MITOFINDER {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/mitofinder_annotation", mode: 'copy'
    
    input:
        tuple val(meta), path(assembly), path(ref_gb)
        
    output:
        tuple val(meta), 
              path(assembly), 
              path("${meta.id}_mitofinder.bed"), 
              path("${meta.id}_mitofinder.gff"), 
              path("${meta.id}_mitofinder.gb"), 
              path("${meta.id}_mitofinder.seq"), 
              path("${meta.id}_mitofinder_peptides.fasta"), 
              emit: annotation
        
    script:
    def gencode = params.mitos_gencode ?: (params.genetic_code ?: 5)
    """
    HAS_CDS=false
    if [ -s "${ref_gb}" ] && grep -qE "^\\s+CDS\\s+" "${ref_gb}"; then
        HAS_CDS=true
    fi

    if [ ! -s "${assembly}" ] || grep -q "LOCUS       no_reference" "${ref_gb}" || [ "\${HAS_CDS}" != "true" ]; then
        echo "[AVISO] Referencia ausente, vacía o sin genes codificantes (CDS) anotados."
        echo "        MitoFinder requiere un mitogenoma de referencia anotado para guiar su predicción."
        echo "        Omitiendo MitoFinder de forma limpia. El pipeline utilizará MITOS2."
        touch "${meta.id}_mitofinder.bed" "${meta.id}_mitofinder.gff" "${meta.id}_mitofinder.gb" "${meta.id}_mitofinder.seq" "${meta.id}_mitofinder_peptides.fasta"
    else
        echo "[+] Ejecutando MitoFinder (${task.cpus} hilos, código ${gencode}, ESTRICTAMENTE SIN INTRONES)..."
        rm -rf "${meta.id}"
        
        mitofinder \
            -a "${assembly}" \
            -r "${ref_gb}" \
            -o "${gencode}" \
            -p ${task.cpus} \
            -j "${meta.id}" \
            --override || true
            
        RES_DIR="\$(find . -maxdepth 2 -type d -name '*_Final_Results' | head -n 1)"
        if [ -n "\${RES_DIR}" ] && [ -d "\${RES_DIR}" ]; then
            echo "[+] MitoFinder completado con éxito. Procesando archivos finales desde \${RES_DIR}..."
            
            # Soportar tanto 1 contig (*_mtDNA_contig.gb) como multipartitos (*_mtDNA_contig_*.gb)
            GB_FILES=\$(find "\${RES_DIR}" -type f \\( -name '*_mtDNA_contig*.gb' -o -name '*_final_genes.gb' \\) | sort)
            GFF_FILES=\$(find "\${RES_DIR}" -type f -name '*_mtDNA_contig*.gff' | sort)
            FAA_FILES=\$(find "\${RES_DIR}" -type f \\( -name '*_protein.fasta' -o -name '*_AA.fasta' -o -name '*.faa' \\) | sort)
            
            if [ -n "\${GB_FILES}" ]; then
                cat \${GB_FILES} > "${meta.id}_mitofinder.gb"
            else
                touch "${meta.id}_mitofinder.gb"
            fi
            
            if [ -n "\${GFF_FILES}" ]; then
                cat \${GFF_FILES} > "${meta.id}_mitofinder.gff"
            else
                touch "${meta.id}_mitofinder.gff"
            fi
            
            if [ -n "\${FAA_FILES}" ]; then
                cat \${FAA_FILES} > "${meta.id}_mitofinder_peptides.fasta"
            else
                touch "${meta.id}_mitofinder_peptides.fasta"
            fi
        else
            echo "[!] No se encontró el directorio de resultados finales de MitoFinder."
            touch "${meta.id}_mitofinder.gb" "${meta.id}_mitofinder.gff" "${meta.id}_mitofinder_peptides.fasta"
        fi
        
        # Generar BED y SEQ a partir de GFF o GenBank
        python3 - << 'EOF'
import os
import re

gff_file = "${meta.id}_mitofinder.gff"
bed_file = "${meta.id}_mitofinder.bed"
seq_file = "${meta.id}_mitofinder.seq"

with open(bed_file, 'w') as f_bed:
    if os.path.exists(gff_file) and os.path.getsize(gff_file) > 0:
        with open(gff_file, 'r') as f_gff:
            for line in f_gff:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 9:
                    continue
                chrom = parts[0]
                start = str(int(parts[3]) - 1)
                end = parts[4]
                strand = parts[6]
                attrs = parts[8]
                name = parts[2]
                m_name = re.search(r'(?:Name|gene|ID)=([^;]+)', attrs)
                if m_name:
                    name = m_name.group(1).strip()
                f_bed.write(f"{chrom}\\t{start}\\t{end}\\t{name}\\t0\\t{strand}\\n")

with open(seq_file, 'w') as f_seq:
    f_seq.write("MitoFinder_Annotation\\n")
EOF
    fi
    """

    stub:
    """
    touch "${meta.id}_mitofinder.bed" "${meta.id}_mitofinder.gff" "${meta.id}_mitofinder.gb" "${meta.id}_mitofinder.seq" "${meta.id}_mitofinder_peptides.fasta"
    """
}
