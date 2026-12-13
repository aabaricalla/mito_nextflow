#!/usr/bin/env python3
"""
bin/build_clade_protein_databases.py
Construye sets de bases de datos proteicas de referencia mitocondriales por clado
(Clados 1, 3, 4, 5 y Clado C) para DIAMOND a partir de genomas completos de Nematoda
en NCBI RefSeq/GenBank.
Nota: Clado 2 (Enoplia + Triplonchida) carece de mitogenomas completos en NCBI, por lo
que sus muestras se derivan automáticamente a la base global pan-Nematoda.
Genera además la base de datos global unificada (nematoda_all_clades_pcgs) y la matriz
completa de presencia/ausencia de los 13 PCGs (atp6, atp8, cox1-3, cytb, nd1-6, nd4l)
por especie y taxID.

Formato estandarizado de header compatible con downstream del pipeline:
>{GENE}_{Species_Sin_Espacios}_{Accession} [gene={GENE}] [organism={Especie}] [taxid={TaxID}] [clade={Clade}] [length={len}]
"""

import sys
import os
import re
import io
import time
import json
import csv
import urllib.request
import urllib.parse
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

CLADE_QUERIES = {
    "clado_1": "(Dorylaimia[Organism] OR Dorylaimida[Organism] OR Mononchida[Organism] OR Trichinellida[Organism] OR Mermithida[Organism] OR Dioctophymatida[Organism] OR Isolaimida[Organism] OR Longidoridae[Organism]) AND mitochondrion[filter] AND (complete[prop] OR complete genome[title])",
    # Clado 2 (Enoplia y Triplonchida): No cuenta actualmente con mitogenomas completos anotados con CDS en NCBI.
    # Por diseño filogenético, sus muestras se procesan automáticamente con la base nematoda_all_clades_pcgs.dmnd.
    "clado_3": "(Spirurina[Organism] OR Ascaridida[Organism] OR Oxyurida[Organism] OR Camallanida[Organism] OR Spiruromorpha[Organism] OR Gnathostomatidae[Organism] OR Rhigonematida[Organism]) AND mitochondrion[filter] AND (complete[prop] OR complete genome[title])",
    "clado_4": "(Tylenchina[Organism] OR Tylenchomorpha[Organism] OR Panagrolaimomorpha[Organism] OR Cephalobomorpha[Organism] OR Drilonematoidea[Organism] OR Aphelenchoidea[Organism] OR Tylenchida[Organism] OR Aphelenchida[Organism]) AND mitochondrion[filter] AND (complete[prop] OR complete genome[title]) NOT (Plectida[Organism] OR Monhysterida[Organism] OR Araeolaimida[Organism] OR Chromadorida[Organism] OR Desmodorida[Organism] OR Desmoscolecida[Organism])",
    "clado_5": "(Rhabditina[Organism] OR Rhabditomorpha[Organism] OR Strongylida[Organism] OR Diplogasteromorpha[Organism] OR Bunonematidae[Organism] OR Rhabditidae[Organism]) AND mitochondrion[filter] AND (complete[prop] OR complete genome[title])",
    "clado_C": "(Plectida[Organism] OR Plectoidea[Organism] OR Monhysterida[Organism] OR Araeolaimida[Organism] OR Chromadorida[Organism] OR Desmodorida[Organism] OR Desmoscolecida[Organism] OR Chromadorea[Organism]) AND mitochondrion[filter] AND (complete[prop] OR complete genome[title]) NOT (Rhabditina[Organism] OR Spirurina[Organism] OR Tylenchina[Organism])"
}

# 13 PCGs canónicos
CANONICAL_PCGS = [
    'ATP6', 'ATP8',
    'COX1', 'COX2', 'COX3',
    'CYTB',
    'ND1', 'ND2', 'ND3', 'ND4', 'ND4L', 'ND5', 'ND6'
]

GENE_SYNONYMS = {
    # ATP synthases
    'ATP6': 'ATP6', 'AT6': 'ATP6', 'ATPASE6': 'ATP6', 'ATPASE 6': 'ATP6', 'ATP SYNTHASE F0 SUBUNIT 6': 'ATP6', 'ATP SYNTHASE SUBUNIT 6': 'ATP6',
    'ATP8': 'ATP8', 'AT8': 'ATP8', 'ATPASE8': 'ATP8', 'ATPASE 8': 'ATP8', 'ATP SYNTHASE F0 SUBUNIT 8': 'ATP8', 'ATP SYNTHASE SUBUNIT 8': 'ATP8',
    # Cytochrome oxidases
    'COX1': 'COX1', 'CO1': 'COX1', 'COI': 'COX1', 'CYTOCHROME C OXIDASE SUBUNIT 1': 'COX1', 'CYTOCHROME C OXIDASE SUBUNIT I': 'COX1', 'CYTOCHROME OXIDASE SUBUNIT 1': 'COX1', 'CYTOCHROME OXIDASE SUBUNIT I': 'COX1',
    'COX2': 'COX2', 'CO2': 'COX2', 'COII': 'COX2', 'CYTOCHROME C OXIDASE SUBUNIT 2': 'COX2', 'CYTOCHROME C OXIDASE SUBUNIT II': 'COX2', 'CYTOCHROME OXIDASE SUBUNIT 2': 'COX2', 'CYTOCHROME OXIDASE SUBUNIT II': 'COX2',
    'COX3': 'COX3', 'CO3': 'COX3', 'COIII': 'COX3', 'CYTOCHROME C OXIDASE SUBUNIT 3': 'COX3', 'CYTOCHROME C OXIDASE SUBUNIT III': 'COX3', 'CYTOCHROME OXIDASE SUBUNIT 3': 'COX3', 'CYTOCHROME OXIDASE SUBUNIT III': 'COX3',
    # Cytochrome b
    'CYTB': 'CYTB', 'COB': 'CYTB', 'CYTOCHROME B': 'CYTB', 'CYTOCHROME B SUBUNIT': 'CYTB',
    # NADH dehydrogenases
    'ND1': 'ND1', 'NAD1': 'ND1', 'NADH1': 'ND1', 'NADH DEHYDROGENASE SUBUNIT 1': 'ND1',
    'ND2': 'ND2', 'NAD2': 'ND2', 'NADH2': 'ND2', 'NADH DEHYDROGENASE SUBUNIT 2': 'ND2',
    'ND3': 'ND3', 'NAD3': 'ND3', 'NADH3': 'ND3', 'NADH DEHYDROGENASE SUBUNIT 3': 'ND3',
    'ND4': 'ND4', 'NAD4': 'ND4', 'NADH4': 'ND4', 'NADH DEHYDROGENASE SUBUNIT 4': 'ND4',
    'ND4L': 'ND4L', 'NAD4L': 'ND4L', 'NADH4L': 'ND4L', 'NADH DEHYDROGENASE SUBUNIT 4L': 'ND4L',
    'ND5': 'ND5', 'NAD5': 'ND5', 'NADH5': 'ND5', 'NADH DEHYDROGENASE SUBUNIT 5': 'ND5',
    'ND6': 'ND6', 'NAD6': 'ND6', 'NADH6': 'ND6', 'NADH DEHYDROGENASE SUBUNIT 6': 'ND6'
}

def standardize_gene(gene_raw, product_raw=""):
    g = gene_raw.strip().upper().replace('_', ' ').replace('-', '')
    p = product_raw.strip().upper().replace('_', ' ').replace('-', '')
    
    if g in GENE_SYNONYMS:
        return GENE_SYNONYMS[g]
    if p in GENE_SYNONYMS:
        return GENE_SYNONYMS[p]
        
    for k, v in GENE_SYNONYMS.items():
        if len(k) >= 3 and (k == g or k == p or f" {k} " in f" {g} " or f" {k} " in f" {p} "):
            return v
    return None

def clean_species_name(name):
    # Remueve aislamientos/cepas complejas para agrupar taxonómicamente
    # Ej: "Caenorhabditis elegans VC20019" -> "Caenorhabditis elegans"
    parts = name.strip().split()
    if len(parts) >= 2:
        return f"{parts[0]}_{parts[1]}"
    return parts[0] if parts else "Unknown_sp"

def sanitize_str(s):
    return re.sub(r'[^A-Za-z0-9_]', '', s.replace(' ', '_'))

def ncbi_request_with_retry(url, retries=5, delay=2):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'MitoNextflow/2.0 (ab82@sanger.ac.uk)'})
            with urllib.request.urlopen(req, timeout=45) as resp:
                return resp.read().decode('utf-8', errors='replace')
        except Exception as e:
            if attempt < retries - 1:
                time.sleep(delay * (attempt + 1))
            else:
                print(f"[ERROR] Falló consulta NCBI tras {retries} intentos: {url}\n  Detalle: {e}", file=sys.stderr)
                return None

def search_clade_accessions(clade_name, query, cache_dir):
    cache_file = os.path.join(cache_dir, f"{clade_name}_uids.json")
    if os.path.exists(cache_file):
        with open(cache_file, "r") as f:
            return json.load(f)
            
    print(f"[{clade_name.upper()}] Consultando NCBI Nuccore...")
    params = {'db': 'nuccore', 'term': query, 'retmode': 'json', 'retmax': 1500}
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{urllib.parse.urlencode(params)}"
    data_str = ncbi_request_with_retry(url)
    if not data_str:
        return []
    data = json.loads(data_str)
    id_list = data['esearchresult']['idlist']
    with open(cache_file, "w") as f:
        json.dump(id_list, f)
    print(f"[{clade_name.upper()}] Encontrados {len(id_list)} registros candidatos.")
    return id_list

def fetch_summaries_and_deduplicate(uids, cache_dir, clade_name):
    cache_file = os.path.join(cache_dir, f"{clade_name}_selected_accessions.json")
    if os.path.exists(cache_file):
        with open(cache_file, "r") as f:
            return json.load(f)

    print(f"[{clade_name.upper()}] Obteniendo resúmenes taxonómicos para {len(uids)} UIDs...")
    records_by_species = defaultdict(list)
    
    for i in range(0, len(uids), 200):
        chunk = uids[i:i+200]
        params = {'db': 'nuccore', 'id': ','.join(chunk), 'retmode': 'json'}
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?{urllib.parse.urlencode(params)}"
        data_str = ncbi_request_with_retry(url)
        if not data_str:
            continue
        sdata = json.loads(data_str).get('result', {})
        for uid in chunk:
            item = sdata.get(uid)
            if not item: continue
            acc = item.get('caption', '')
            title = item.get('title', '')
            slen = int(item.get('slen', 0))
            taxid = str(item.get('taxid', ''))
            
            # Extraer nombre científico de title o fallback
            # Títulos típicos: "Caenorhabditis elegans mitochondrion, complete genome"
            m = re.match(r'^([A-Z][a-z]+ [a-z]+)', title)
            sp_name = m.group(1) if m else title.split()[0] if title else f"TaxID_{taxid}"
            
            # Prioridad: RefSeq (NC_) tiene prioridad 1, GenBank prioridad 2
            is_refseq = 1 if acc.startswith("NC_") else 2
            records_by_species[sp_name].append({
                'acc': acc,
                'uid': uid,
                'taxid': taxid,
                'species': sp_name,
                'length': slen,
                'is_refseq': is_refseq,
                'title': title
            })
            
    # Deduplicar: 1 representante por especie (menor is_refseq, mayor length)
    selected = []
    for sp_name, cand_list in records_by_species.items():
        cand_list.sort(key=lambda x: (x['is_refseq'], -x['length']))
        best = cand_list[0]
        selected.append(best)
        
    selected.sort(key=lambda x: x['species'])
    with open(cache_file, "w") as f:
        json.dump(selected, f, indent=2)
    print(f"[{clade_name.upper()}] Seleccionadas {len(selected)} especies no redundantes de {len(uids)} accesiones.")
    return selected

def download_genbank_records(selected_records, cache_dir, clade_name):
    gb_dir = os.path.join(cache_dir, "genbank_records")
    os.makedirs(gb_dir, exist_ok=True)
    
    needed_accs = [r['acc'] for r in selected_records if not os.path.exists(os.path.join(gb_dir, f"{r['acc']}.gb"))]
    print(f"[{clade_name.upper()}] Descargando {len(needed_accs)} registros GenBank completos (ya en caché: {len(selected_records) - len(needed_accs)})...")
    
    # Descargar en lotes de 20
    for i in range(0, len(needed_accs), 20):
        chunk = needed_accs[i:i+20]
        params = {'db': 'nuccore', 'id': ','.join(chunk), 'rettype': 'gbwithparts', 'retmode': 'text'}
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{urllib.parse.urlencode(params)}"
        gb_text = ncbi_request_with_retry(url)
        if not gb_text:
            continue
            
        # Parsear registros individuales
        for record_str in gb_text.split("//\n"):
            record_str = record_str.strip()
            if not record_str:
                continue
            # Obtener VERSION / ACCESSION
            m = re.search(r'VERSION\s+([A-Z0-9_\.]+)', record_str)
            if m:
                acc_ver = m.group(1).strip()
                # Extraer base accession si hay version
                base_acc = acc_ver.split('.')[0]
                # Guardar bajo el acc original solicitado
                target_acc = None
                for c in chunk:
                    if c == acc_ver or c.startswith(base_acc):
                        target_acc = c
                        break
                if not target_acc:
                    target_acc = acc_ver
                with open(os.path.join(gb_dir, f"{target_acc}.gb"), "w", encoding="utf-8") as f:
                    f.write(record_str + "\n//\n")
                    
    return gb_dir

def parse_and_extract_pcgs(selected_records, gb_dir, clade_name):
    """
    Extrae los 13 PCGs de cada archivo GenBank, estandarizando nomenclatura y encabezados.
    """
    clade_peptides = []
    matrix_rows = []
    
    for r in selected_records:
        acc = r['acc']
        sp = r['species']
        clean_sp = sanitize_str(clean_species_name(sp))
        gb_file = os.path.join(gb_dir, f"{acc}.gb")
        
        if not os.path.exists(gb_file) or os.path.getsize(gb_file) < 50:
            continue
            
        try:
            with open(gb_file, "r", encoding="utf-8", errors="replace") as f:
                rec = SeqIO.read(f, "genbank")
        except Exception as e:
            # Probar parse iterativo si tiene multipartes
            try:
                with open(gb_file, "r", encoding="utf-8", errors="replace") as f:
                    records = list(SeqIO.parse(f, "genbank"))
                    rec = records[0] if records else None
            except Exception:
                rec = None
                
        if not rec:
            continue
            
        # Extraer taxid exacto del feature source si existe
        taxid = r.get('taxid', '')
        for feat in rec.features:
            if feat.type == 'source':
                for dbx in feat.qualifiers.get('db_xref', []):
                    if dbx.startswith('taxon:'):
                        taxid = dbx.split(':')[1]
                        break
                        
        found_genes = {}
        for feat in rec.features:
            if feat.type == 'CDS':
                g_raw = feat.qualifiers.get('gene', [''])[0]
                p_raw = feat.qualifiers.get('product', [''])[0]
                std_gene = standardize_gene(g_raw, p_raw)
                
                if not std_gene:
                    continue
                    
                # Extraer traducción
                trans = feat.qualifiers.get('translation', [''])[0].strip().replace('*', '')
                if not trans:
                    # Traducir con código genético 5 de invertebrados mitocondriales
                    try:
                        nuc_seq = feat.extract(rec.seq)
                        trans = str(nuc_seq.translate(table=5, to_stop=True))
                    except Exception:
                        trans = ""
                        
                if len(trans) >= 25:
                    # Guardar el más largo si hay duplicados
                    if std_gene not in found_genes or len(trans) > len(found_genes[std_gene]):
                        found_genes[std_gene] = trans
                        
        # Registrar secuencias FASTA
        for gene_name in sorted(found_genes.keys()):
            pep_seq = found_genes[gene_name]
            header = f">{gene_name}_{clean_sp}_{acc} [gene={gene_name}] [organism={sp}] [taxid={taxid}] [clade={clade_name}] [length={len(pep_seq)}]"
            clade_peptides.append((header, pep_seq))
            
        # Fila de matriz de presencia/ausencia
        row_dict = {
            'Clado': clade_name,
            'Accession': acc,
            'Especie': sp,
            'TaxID': taxid,
            'Total_PCGs': len(found_genes)
        }
        for g in CANONICAL_PCGS:
            row_dict[g] = '+' if g in found_genes else '-'
            
        matrix_rows.append(row_dict)
        
    return clade_peptides, matrix_rows

def build_diamond_db(sif_path, faa_path, dmnd_path):
    import shutil
    import subprocess
    print(f"[DIAMOND] Compilando base binaria '{os.path.basename(dmnd_path)}'...")
    out_dir = os.path.dirname(os.path.abspath(dmnd_path))
    if os.path.exists(sif_path) and shutil.which("singularity"):
        cmd = ["singularity", "exec", "-B", f"{out_dir}:{out_dir}", sif_path, "diamond", "makedb", "--in", faa_path, "-d", dmnd_path, "--quiet"]
    else:
        diamond_bin = os.environ.get("DIAMOND_BIN") or shutil.which("diamond") or "diamond"
        cmd = [diamond_bin, "makedb", "--in", faa_path, "-d", dmnd_path, "--quiet"]
    res = subprocess.run(cmd)
    if res.returncode != 0:
        print(f"[ERROR] Error al compilar {dmnd_path} con DIAMOND (retcode: {res.returncode})", file=sys.stderr)
        return False
    print(f"[ÉXITO] Base {os.path.basename(dmnd_path)} compilada exitosamente.")
    return True

def main():
    root_dir = os.environ.get("MITO_NEXTFLOW_DIR") or os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    out_dir = os.path.join(root_dir, "resources", "databases")
    cache_dir = os.path.join(out_dir, ".ncbi_cache")
    sif_path = os.path.join(root_dir, "resources", "singularity", "diamond.sif")
    
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(cache_dir, exist_ok=True)
    
    all_nematoda_peptides = []
    all_matrix_rows = []
    clade_stats = {}
    
    for clade_name, query in CLADE_QUERIES.items():
        print("=" * 70)
        print(f"PROCESANDO {clade_name.upper()}")
        print("=" * 70)
        
        uids = search_clade_accessions(clade_name, query, cache_dir)
        selected = fetch_summaries_and_deduplicate(uids, cache_dir, clade_name)
        gb_dir = download_genbank_records(selected, cache_dir, clade_name)
        peptides, rows = parse_and_extract_pcgs(selected, gb_dir, clade_name)
        
        # Escribir FASTA de clado
        clade_faa = os.path.join(out_dir, f"{clade_name}_pcgs.faa")
        with open(clade_faa, "w", encoding="utf-8") as f:
            for h, s in peptides:
                f.write(f"{h}\n")
                for j in range(0, len(s), 70):
                    f.write(s[j:j+70] + "\n")
                    
        # Compilar DIAMOND DB
        clade_dmnd = os.path.join(out_dir, f"{clade_name}_pcgs.dmnd")
        build_diamond_db(sif_path, clade_faa, clade_dmnd)
        
        all_nematoda_peptides.extend(peptides)
        all_matrix_rows.extend(rows)
        clade_stats[clade_name] = {
            'total_species': len(rows),
            'total_peptides': len(peptides),
            'faa_size_kb': os.path.getsize(clade_faa) / 1024.0,
            'dmnd_size_kb': os.path.getsize(clade_dmnd) / 1024.0 if os.path.exists(clade_dmnd) else 0.0
        }
        
    # Escribir y compilar la base global Pan-Nematoda
    print("=" * 70)
    print("COMPILANDO BASE DE DATOS UNIFICADA: nematoda_all_clades_pcgs")
    print("=" * 70)
    all_faa = os.path.join(out_dir, "nematoda_all_clades_pcgs.faa")
    with open(all_faa, "w", encoding="utf-8") as f:
        for h, s in all_nematoda_peptides:
            f.write(f"{h}\n")
            for j in range(0, len(s), 70):
                f.write(s[j:j+70] + "\n")
                
    all_dmnd = os.path.join(out_dir, "nematoda_all_clades_pcgs.dmnd")
    build_diamond_db(sif_path, all_faa, all_dmnd)
    
    # Escribir tabla TSV y CSV de Presencia/Ausencia con manejo de archivos bloqueados (ej. Excel abierto)
    cols = ['Clado', 'Accession', 'Especie', 'TaxID'] + CANONICAL_PCGS + ['Total_PCGs']
    tsv_path = os.path.join(out_dir, "nematoda_pcg_presence_absence_table.tsv")
    csv_path = os.path.join(out_dir, "nematoda_pcg_presence_absence_table.csv")
    
    try:
        with open(tsv_path, "w", encoding="utf-8", newline="") as f_tsv:
            writer_tsv = csv.DictWriter(f_tsv, fieldnames=cols, delimiter="\t")
            writer_tsv.writeheader()
            for r in all_matrix_rows:
                writer_tsv.writerow(r)
    except PermissionError:
        tsv_path = os.path.join(out_dir, "nematoda_pcg_presence_absence_table_updated.tsv")
        print(f"[AVISO] Archivo TSV original bloqueado en otro proceso. Guardando en '{os.path.basename(tsv_path)}'...")
        with open(tsv_path, "w", encoding="utf-8", newline="") as f_tsv:
            writer_tsv = csv.DictWriter(f_tsv, fieldnames=cols, delimiter="\t")
            writer_tsv.writeheader()
            for r in all_matrix_rows:
                writer_tsv.writerow(r)

    try:
        with open(csv_path, "w", encoding="utf-8", newline="") as f_csv:
            writer_csv = csv.DictWriter(f_csv, fieldnames=cols)
            writer_csv.writeheader()
            for r in all_matrix_rows:
                writer_csv.writerow(r)
    except PermissionError:
        csv_path = os.path.join(out_dir, "nematoda_pcg_presence_absence_table_updated.csv")
        print(f"[AVISO] Archivo CSV original bloqueado en otro proceso. Guardando en '{os.path.basename(csv_path)}'...")
        with open(csv_path, "w", encoding="utf-8", newline="") as f_csv:
            writer_csv = csv.DictWriter(f_csv, fieldnames=cols)
            writer_csv.writeheader()
            for r in all_matrix_rows:
                writer_csv.writerow(r)
            
    print(f"\n[TABLAS GENERADAS]")
    print(f"  TSV: {tsv_path} ({len(all_matrix_rows)} filas)")
    print(f"  CSV: {csv_path} ({len(all_matrix_rows)} filas)")
    
    # Generar Reporte Markdown Resumen
    summary_md_path = os.path.join(out_dir, "nematoda_pcg_presence_absence_summary.md")
    with open(summary_md_path, "w", encoding="utf-8") as f_md:
        f_md.write("# Resumen de Bases de Datos de Proteínas Mitocondriales de Nematoda y Presencia de PCGs\n\n")
        f_md.write("## 1. Cobertura de Bases de Datos por Clado\n\n")
        f_md.write("| Clado | Especies Representadas | Total Péptidos PCGs | Tamaño FASTA (KB) | Tamaño DIAMOND (KB) |\n")
        f_md.write("| :--- | :---: | :---: | :---: | :---: |\n")
        for cname in sorted(clade_stats.keys()):
            st = clade_stats[cname]
            f_md.write(f"| **{cname}** | {st['total_species']} | {st['total_peptides']} | {st['faa_size_kb']:.1f} KB | {st['dmnd_size_kb']:.1f} KB |\n")
        f_md.write(f"| **Total Pan-Nematoda** | **{len(all_matrix_rows)}** | **{len(all_nematoda_peptides)}** | **{os.path.getsize(all_faa)/1024.0:.1f} KB** | **{os.path.getsize(all_dmnd)/1024.0:.1f} KB** |\n\n")
        
        f_md.write("## 2. Frecuencia de Presencia Génica por Clado (%)\n\n")
        f_md.write("| Clado | N | " + " | ".join(CANONICAL_PCGS) + " |\n")
        f_md.write("| :--- | :---: | " + " | ".join([":---:" for _ in CANONICAL_PCGS]) + " |\n")
        
        for cname in sorted(clade_stats.keys()):
            clade_rows = [r for r in all_matrix_rows if r['Clado'] == cname]
            n_sp = len(clade_rows)
            pcts = []
            for g in CANONICAL_PCGS:
                cnt = sum(1 for r in clade_rows if r[g] == '+')
                pct = (cnt / n_sp * 100.0) if n_sp > 0 else 0.0
                pcts.append(f"{pct:.0f}%")
            f_md.write(f"| **{cname}** | {n_sp} | " + " | ".join(pcts) + " |\n")
            
        f_md.write("\n> [!NOTE]\n")
        f_md.write("> * **Clado 2 (Enoplia + Triplonchida)**: Actualmente no existen en NCBI GenBank/RefSeq mitogenomas completos anotados con CDS para Enoplia ni Triplonchida (únicamente se dispone de códigos de barra parciales de COX1). Por diseño del pipeline, las muestras de Clado 2 se procesan automáticamente con la base de datos unificada `nematoda_all_clades_pcgs.dmnd`.\n")
        f_md.write("> * **Clado C (Chromadorea Basal / Plectida)**: Comprende mitogenomas de referencia completos de *Plectida* (*Plectus*) y basales marinos.\n")
        f_md.write("> * **ATP8**: Obsérvese la pérdida canónica de `ATP8` en los clados cromadóreos (Clados 3, 4, 5 y C) frente a su preservación en el Clado 1 (*Trichinellida* / *Dorylaimia*).\n")
        
    print(f"  Resumen Markdown: {summary_md_path}")
    print("\n¡Ejecución completada exitosamente!")

if __name__ == '__main__':
    main()
