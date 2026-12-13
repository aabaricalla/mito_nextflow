#!/usr/bin/env python3
import sys
import os
import urllib.request
import urllib.parse
import json
import time

def fetch_url(url):
    for i in range(3):
        try:
            with urllib.request.urlopen(url, timeout=30) as response:
                return response.read()
        except Exception as e:
            print(f"Intento {i+1} falló: {e}", file=sys.stderr)
            time.sleep(2)
    return None

def main():
    if len(sys.argv) < 3:
        sys.exit("Uso: download_host_mitogenome.py <organismo_hospedador> <output_fasta>")
    
    organism = sys.argv[1].strip()
    out_file = sys.argv[2].strip()
    
    # Reemplazar guiones bajos por espacios para la búsqueda en NCBI
    organism_clean = organism.replace("_", " ")
    
    # Si el archivo de destino ya existe y es válido, omitir descarga
    if os.path.exists(out_file) and os.path.getsize(out_file) > 50:
        print(f"Mitogenoma de referencia del hospedador ya existe en '{out_file}'. Omitiendo descarga.", file=sys.stderr)
        return
        
    print(f"Buscando mitocondrial de referencia para: '{organism_clean}' en NCBI...", file=sys.stderr)
    
    # Consultas Entrez ordenadas por nivel de especificidad
    queries = [
        f'"{organism_clean}"[Organism] AND mitochondrion[Title] AND (complete genome[Title] OR complete sequence[Title])',
        f'"{organism_clean}"[Organism] AND mitochondrion[Title]',
        f'"{organism_clean}"[Organism] AND (mitochondrial DNA OR mitogenome)'
    ]
    
    ids = []
    for q in queries:
        encoded_q = urllib.parse.quote_plus(q)
        search_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&term={encoded_q}&retmode=json&retmax=5"
        
        res = fetch_url(search_url)
        if res:
            try:
                data = json.loads(res.decode('utf-8'))
                id_list = data.get("esearchresult", {}).get("idlist", [])
                if id_list:
                    ids = id_list
                    break
            except Exception as e:
                print(f"Error parseando JSON de búsqueda: {e}", file=sys.stderr)
        time.sleep(1)
        
    if not ids:
        sys.exit(f"ERROR: No se encontró ningún mitocondrial para '{organism_clean}' en NCBI.")
        
    top_id = ids[0]
    print(f"ID encontrado: {top_id}. Descargando FASTA...", file=sys.stderr)
    
    fetch_url_fasta = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={top_id}&rettype=fasta&retmode=text"
    fasta_data = fetch_url(fetch_url_fasta)
    
    if not fasta_data:
        sys.exit(f"ERROR: Falló la descarga de FASTA para ID {top_id}")
        
    with open(out_file, 'wb') as f:
        f.write(fasta_data)
        
    print(f"Mitocondrial de referencia guardado en: {out_file}", file=sys.stderr)

if __name__ == '__main__':
    main()
