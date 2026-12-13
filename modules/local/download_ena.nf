// =============================================================================
// modules/local/download_ena.nf
// Descarga de lecturas desde ENA:
// 1. enadownloader (Sanger Pathogens, con validación MD5 y reintentos)
// 2. Consulta API REST de ENA vía Python nativo (sin depender de curl)
// Si no hay FastQ disponible en ENA, emite a fallback_file para DOWNLOAD_SRA
// =============================================================================

process DOWNLOAD_ENA {
    tag "${meta.id}"
    publishDir "${params.outdir}/data/${meta.id}", mode: 'copy', pattern: "*.fq.gz", enabled: params.keep_raw_fastq
    
    input:
        val meta
        
    output:
        tuple val(meta), path("${meta.id}.fq.gz"), optional: true, emit: fastq
        tuple val(meta), path("${meta.id}.fallback"), optional: true, emit: fallback_file
        
    script:
    def accession = meta.proyectoSRA
    """
    mkdir -p tmp_ena tmp_ena_api
    echo "${accession}" > sra_acc.txt
    acc_type="run"
    if [[ "${accession}" =~ ^(PRJ|ERP|SRP|DRP) ]]; then
        acc_type="study"
    elif [[ "${accession}" =~ ^(SAM|ERS|SRS|DRS) ]]; then
        acc_type="sample"
    fi
    
    success=false
    
    # ── 1. Intento primario con enadownloader ──────────────────────────────────
    if command -v enadownloader >/dev/null 2>&1; then
        echo "Ejecutando enadownloader para ${accession} (tipo: \${acc_type})..."
        if enadownloader -i sra_acc.txt -t "\${acc_type}" -d -o tmp_ena -r 5; then
            ena_files=\$(find tmp_ena -type f \\( -name "*.fastq.gz" -o -name "*.fq.gz" \\) 2>/dev/null)
            if [ -n "\$ena_files" ]; then
                echo "enadownloader descargó exitosamente: \$ena_files"
                cat \$ena_files > "${meta.id}.fq.gz"
                if [ -s "${meta.id}.fq.gz" ] && gzip -t "${meta.id}.fq.gz" 2>/dev/null; then
                    success=true
                    echo "[SUCCESS] Muestra ${accession} descargada mediante enadownloader."
                else
                    rm -f "${meta.id}.fq.gz"
                fi
            fi
        fi
    fi
    
    # ── 2. Fallback de API REST de ENA con Python nativo (todos los runs) ──────
    if [ "\$success" = "false" ]; then
        echo "Consultando API REST de ENA mediante Python para ${accession}..."
        if python3 - << 'PYEOF'
import urllib.request, json, os, sys

acc = "${accession}"
url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields=fastq_ftp&format=json"

try:
    req = urllib.request.urlopen(url, timeout=30)
    data = json.loads(req.read().decode('utf-8'))
    urls_all = []
    for row in (data or []):
        ftp_str = row.get('fastq_ftp') or ''
        for u in ftp_str.split(';'):
            u = u.strip()
            if u:
                urls_all.append(u)
    if urls_all:
        for idx, u in enumerate(urls_all, 1):
            if u.startswith("ftp://"):
                u = "https://" + u[len("ftp://"):]
            elif not u.startswith("http"):
                u = "https://" + u if u.startswith("ftp") else "https://ftp.sra.ebi.ac.uk/" + u
            fn = os.path.join("tmp_ena_api", f"{idx:03d}_" + os.path.basename(u))
            print(f"Descargando {u} -> {fn}...")
            urllib.request.urlretrieve(u, fn)
        sys.exit(0)
    else:
        print(f"No hay URLs de FastQ procesadas en ENA para {acc}.")
        sys.exit(1)
except Exception as e:
    print(f"Error consultando ENA via Python: {e}")
    sys.exit(1)
PYEOF
        then
            downloaded=\$(find tmp_ena_api -type f \\( -name "*.fastq.gz" -o -name "*.fq.gz" \\) | sort)
            if [ -n "\$downloaded" ]; then
                cat \$downloaded > "${meta.id}.fq.gz"
                if [ -s "${meta.id}.fq.gz" ] && gzip -t "${meta.id}.fq.gz" 2>/dev/null; then
                    success=true
                    echo "[SUCCESS] Muestra ${accession} descargada directamente de ENA."
                else
                    rm -f "${meta.id}.fq.gz"
                fi
            fi
        fi
    fi
    
    # ── 3. Si ENA no posee FastQ, limpiar posibles parciales y delegar a SRA ───
    if [ "\$success" = "false" ]; then
        rm -f "${meta.id}.fq.gz"
        echo "[INFO] ENA no posee FastQ para ${accession}. Delegando a DOWNLOAD_SRA (fasterq-dump)..."
        touch "${meta.id}.fallback"
    fi
    
    rm -rf tmp_ena tmp_ena_api sra_acc.txt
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
