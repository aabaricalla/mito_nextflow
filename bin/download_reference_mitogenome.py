#!/usr/bin/env python3
"""
bin/download_reference_mitogenome.py
Descarga y procesa el mitogenoma de referencia ANOTADO desde NCBI (o archivo local),
generando la terna de artefactos sincronizados:
  1. reference_mitogenome.fasta (secuencia de nucleótidos)
  2. reference_mitogenome.gb    (registro GenBank completo con tabla de features)
  3. reference_mitogenome.gff   (anotaciones estándar GFF3 de genes, CDS, tRNA, rRNA)
"""
import sys
import os
import urllib.request
import urllib.parse
import json
import shutil
import re
import time

def parse_genbank_to_fasta_and_gff(gb_path, fasta_path, gff_path):
    """Convierte el archivo GenBank (.gb) a FASTA y GFF3 usando BioPython (con fallback nativo)."""
    try:
        from Bio import SeqIO
        records = list(SeqIO.parse(gb_path, "genbank"))
        if not records:
            raise ValueError(f"No se pudieron leer registros GenBank en '{gb_path}'.")
            
        # 1. Escribir FASTA
        with open(fasta_path, "w") as f_fa:
            for r in records:
                f_fa.write(f">{r.id} {r.description}\n")
                seq_str = str(r.seq)
                for i in range(0, len(seq_str), 70):
                    f_fa.write(seq_str[i:i+70] + "\n")
                    
        # 2. Escribir GFF3
        with open(gff_path, "w") as f_gff:
            f_gff.write("##gff-version 3\n")
            for r in records:
                f_gff.write(f"##sequence-region {r.id} 1 {len(r.seq)}\n")
                for f in r.features:
                    if f.type.lower() in ("source",):
                        continue
                    try:
                        start = int(f.location.start) + 1
                        end = int(f.location.end)
                    except Exception:
                        continue
                    strand = "+" if f.location.strand == 1 else ("-" if f.location.strand == -1 else ".")
                    gene = f.qualifiers.get("gene", [""])[0]
                    product = f.qualifiers.get("product", [""])[0]
                    locus_tag = f.qualifiers.get("locus_tag", [""])[0]
                    note = f.qualifiers.get("note", [""])[0]
                    name = gene or product or locus_tag or f.type
                    phase = "0" if f.type.lower() == "cds" else "."
                    attrs = [f"ID={name}", f"Name={name}"]
                    if gene: attrs.append(f"gene={gene}")
                    if product: attrs.append(f"product={product}")
                    if locus_tag: attrs.append(f"locus_tag={locus_tag}")
                    if note: attrs.append(f"note={note}")
                    attr_str = ";".join(attrs)
                    f_gff.write(f"{r.id}\tNCBI_RefSeq\t{f.type}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attr_str}\n")
        print(f"Extracción exitosa mediante BioPython: {fasta_path} y {gff_path}")
        return True
    except Exception as e:
        print(f"[AVISO] BioPython no disponible o falló ({e}). Utilizando analizador nativo...", file=sys.stderr)
        return native_parse_genbank_to_fasta_and_gff(gb_path, fasta_path, gff_path)

def native_parse_genbank_to_fasta_and_gff(gb_path, fasta_path, gff_path):
    """Analizador estándar nativo de GenBank a FASTA y GFF3 sin dependencias externas."""
    with open(gb_path, "r", encoding="utf-8", errors="replace") as f:
        lines = f.readlines()
        
    seq_id = "mitogenome_ref"
    origin_found = False
    seq_chunks = []
    features_lines = []
    in_features = False
    
    for line in lines:
        if line.startswith("VERSION"):
            parts = line.strip().split()
            if len(parts) >= 2:
                seq_id = parts[1]
        elif line.startswith("ACCESSION") and seq_id == "mitogenome_ref":
            parts = line.strip().split()
            if len(parts) >= 2:
                seq_id = parts[1]
        elif line.startswith("FEATURES"):
            in_features = True
            continue
        elif line.startswith("ORIGIN"):
            in_features = False
            origin_found = True
            continue
        elif line.startswith("//"):
            in_features = False
            origin_found = False
            continue
            
        if in_features:
            features_lines.append(line)
        elif origin_found:
            # Eliminar dígitos y espacios
            clean_chunk = re.sub(r'[\d\s]+', '', line).upper()
            seq_chunks.append(clean_chunk)
            
    full_seq = "".join(seq_chunks)
    if not full_seq:
        print("Error: No se encontró secuencia de nucleótidos en el registro GenBank.", file=sys.stderr)
        return False
        
    # Escribir FASTA
    with open(fasta_path, "w") as f_fa:
        f_fa.write(f">{seq_id} complete mitochondrial reference genome\n")
        for i in range(0, len(full_seq), 70):
            f_fa.write(full_seq[i:i+70] + "\n")
            
    # Parsear Features
    feature_blocks = []
    curr_feat = None
    for line in features_lines:
        if line.startswith("     ") and not line.startswith("      "):
            # Nuevo feature (5 espacios iniciales)
            parts = line.strip().split(None, 1)
            if parts:
                ftype = parts[0]
                floc = parts[1] if len(parts) > 1 else ""
                curr_feat = {"type": ftype, "loc": floc, "quals": {}}
                feature_blocks.append(curr_feat)
        elif curr_feat:
            sline = line.strip()
            if sline.startswith("/"):
                m = re.match(r'/([^=]+)="?(.*?)"?$', sline)
                if m:
                    qkey, qval = m.group(1), m.group(2)
                    curr_feat["quals"][qkey] = qval
                    
    # Escribir GFF3
    with open(gff_path, "w") as f_gff:
        f_gff.write("##gff-version 3\n")
        f_gff.write(f"##sequence-region {seq_id} 1 {len(full_seq)}\n")
        for feat in feature_blocks:
            ftype = feat["type"]
            if ftype.lower() in ("source",):
                continue
            floc = feat["loc"]
            strand = "-" if "complement" in floc else "+"
            # Extraer coordenadas
            nums = re.findall(r'\d+', floc)
            if len(nums) >= 2:
                start = min(int(nums[0]), int(nums[-1]))
                end = max(int(nums[0]), int(nums[-1]))
            elif len(nums) == 1:
                start = end = int(nums[0])
            else:
                continue
                
            quals = feat["quals"]
            gene = quals.get("gene", "")
            product = quals.get("product", "")
            locus_tag = quals.get("locus_tag", "")
            name = gene or product or locus_tag or ftype
            phase = "0" if ftype.lower() == "cds" else "."
            attrs = [f"ID={name}", f"Name={name}"]
            if gene: attrs.append(f"gene={gene}")
            if product: attrs.append(f"product={product}")
            if locus_tag: attrs.append(f"locus_tag={locus_tag}")
            f_gff.write(f"{seq_id}\tNCBI_RefSeq\t{ftype}\t{start}\t{end}\t.\t{strand}\t{phase}\t{';'.join(attrs)}\n")
            
    print(f"Extracción nativa completada con éxito: {fasta_path} y {gff_path}")
    return True

def download_ncbi_genbank(accession, out_gb_path):
    """Descarga el registro completo GenBank (con anotaciones) de NCBI por accession."""
    clean_acc = accession.strip()
    print(f"Descargando registro GenBank anotado para '{clean_acc}' desde NCBI...")
    
    # 1. Intentar con rettype=gbwithparts (para genomas con ensambles segmentados/completos)
    url_gbwithparts = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={clean_acc}&rettype=gbwithparts&retmode=text"
    for attempt in range(1, 4):
        try:
            req = urllib.request.Request(url_gbwithparts, headers={'User-Agent': 'Mozilla/5.0 (Bioinformatics Pipeline)'})
            with urllib.request.urlopen(req, timeout=40) as response, open(out_gb_path, 'wb') as out:
                content = response.read()
                if len(content) > 100:
                    out.write(content)
                    print(f"Descarga GenBank completada (intento {attempt}): {out_gb_path}")
                    return True
        except Exception as e:
            print(f"Intento {attempt} falló ({e}). Reintentando...", file=sys.stderr)
            time.sleep(2)
            
    # 2. Fallback a rettype=gb
    url_gb = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={clean_acc}&rettype=gb&retmode=text"
    try:
        req = urllib.request.Request(url_gb, headers={'User-Agent': 'Mozilla/5.0 (Bioinformatics Pipeline)'})
        with urllib.request.urlopen(req, timeout=40) as response, open(out_gb_path, 'wb') as out:
            content = response.read()
            if len(content) > 100:
                out.write(content)
                print(f"Descarga GenBank estándar completada: {out_gb_path}")
                return True
    except Exception as e:
        print(f"Error descargando GenBank para {clean_acc}: {e}", file=sys.stderr)
        
    return False

def has_cds_features(gb_path):
    """Verifica si el archivo GenBank contiene anotaciones de genes codificantes (CDS)."""
    if not os.path.exists(gb_path) or os.path.getsize(gb_path) < 100:
        return False
    try:
        from Bio import SeqIO
        records = list(SeqIO.parse(gb_path, "genbank"))
        for r in records:
            cds_count = sum(1 for f in r.features if f.type.lower() == "cds" or f.type.lower() == "gene")
            if cds_count > 0:
                return True
        return False
    except Exception:
        # Fallback textual rápido
        with open(gb_path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                stripped = line.strip()
                if stripped.startswith("CDS ") or stripped.startswith("gene "):
                    return True
        return False

def search_ncbi_ref(species):
    """Busca en NCBI Nuccore el mitogenoma completo de referencia más idóneo, priorizando registros RefSeq anotados."""
    species_clean = species.strip().replace("_", " ")
    print(f"Buscando mitogenoma de referencia anotado para '{species_clean}' en NCBI...")
    
    genus = species_clean.split()[0]
    
    # Lista priorizada de consultas
    query_tiers = [
        # Tier 1: RefSeq curado estricto con título de genoma completo
        (f'"{species_clean}"[Organism] AND mitochondrion[Filter] AND ("complete genome"[Title] OR "complete sequence"[Title]) AND srcdb_refseq[PROP]', "RefSeq específico curado"),
        # Tier 2: RefSeq con filtro general
        (f'"{species_clean}"[Organism] AND mitochondrion[Filter] AND complete genome AND refseq[filter]', "RefSeq específico con filtro general"),
        # Tier 3: Búsqueda amplia de genoma completo de la especie
        (f'"{species_clean}"[Organism] AND mitochondrion[Filter] AND complete genome', "GenBank general de la especie"),
        # Tier 4: RefSeq curado por género
        (f'"{genus}"[Organism] AND mitochondrion[Filter] AND ("complete genome"[Title] OR "complete sequence"[Title]) AND srcdb_refseq[PROP]', f"RefSeq del género '{genus}'"),
        # Tier 5: GenBank general del género
        (f'"{genus}"[Organism] AND mitochondrion[Filter] AND complete genome', f"GenBank general del género '{genus}'")
    ]

    all_candidate_ids = []
    seen_ids = set()

    for term, label in query_tiers:
        term_encoded = urllib.parse.quote_plus(term)
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=nuccore&term={term_encoded}&retmode=json&retmax=10"
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (Bioinformatics Pipeline)'})
            with urllib.request.urlopen(req, timeout=30) as response:
                data = json.loads(response.read().decode('utf-8'))
                id_list = data.get('esearchresult', {}).get('idlist', [])
                new_ids = [i for i in id_list if i not in seen_ids]
                if new_ids:
                    print(f"[{label}] Encontrados {len(new_ids)} candidatos.")
                    all_candidate_ids.extend(new_ids)
                    seen_ids.update(new_ids)
                    # Si ya encontramos candidatos en RefSeq específico, no necesitamos bajar al género
                    if "RefSeq específico" in label:
                        break
        except Exception as e:
            print(f"Error en consulta [{label}]: {e}", file=sys.stderr)

    return all_candidate_ids

CLADE_DEFAULTS = {
    "1": ("Trichuris trichiura", "NC_017750.1"),
    "2": ("Xiphinema americanum", "NC_005928.1"),
    "3": ("Ascaris lumbricoides", "NC_016198.1"),
    "4": ("Meloidogyne incognita", "NC_024097.1"),
    "5": ("Caenorhabditis elegans", "NC_001328.1"),
    "C": ("Plectus aquatilis", "KX017524.1")
}

def normalize_clade(clade_str):
    """Normaliza identificador de clado a número de 1 a 5 o C (sin confundir la 'C' inicial de 'Clado')."""
    if not clade_str:
        return None
    s = str(clade_str).strip()
    # Eliminar prefijo explícito 'clado'/'clade' antes de buscar dígitos, 'C' o numerales romanos
    s_stripped = re.sub(r'^(?:clado|clade)[_\s-]*', '', s, flags=re.IGNORECASE).strip()
    m = re.match(r'^([1-5C])(?:\b|$)', s_stripped, re.IGNORECASE)
    if m:
        return m.group(1).upper()
    roman_map = {'III': '3', 'II': '2', 'IV': '4', 'V': '5', 'I': '1', 'C': 'C'}
    for rom, val in roman_map.items():
        if re.search(rf'\b{rom}\b', s_stripped, re.IGNORECASE):
            return val
    m_digit = re.search(r'\b([1-5])\b', s_stripped)
    if m_digit:
        return m_digit.group(1)
    return None

def create_minimal_genbank_from_fasta(fasta_path, gb_path):
    """Genera un archivo GenBank sintético mínimo a partir de un FASTA para sincronizar la terna."""
    try:
        from Bio import SeqIO
        records = list(SeqIO.parse(fasta_path, "fasta"))
        if records:
            r = records[0]
            r.annotations["molecule_type"] = "DNA"
            r.annotations["topology"] = "circular"
            from Bio.SeqFeature import SeqFeature, FeatureLocation
            source_feat = SeqFeature(
                FeatureLocation(0, len(r.seq)),
                type="source",
                qualifiers={"organism": ["unannotated_reference"], "organelle": ["mitochondrion"]}
            )
            r.features = [source_feat]
            with open(gb_path, "w") as f_gb:
                SeqIO.write(r, f_gb, "genbank")
            return True
    except Exception:
        pass

    # Fallback nativo sin dependencias
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as f_fa:
        lines = f_fa.readlines()
    seq_lines = [l.strip().upper() for l in lines if not l.startswith(">")]
    full_seq = "".join(seq_lines)
    seq_len = len(full_seq) or 1
    with open(gb_path, "w", encoding="utf-8") as f_gb:
        f_gb.write(f"LOCUS       unannotated_ref       {seq_len} bp    DNA     circular UNC 01-JAN-2020\n")
        f_gb.write("DEFINITION  Unannotated mitochondrial reference genome.\n")
        f_gb.write("FEATURES             Location/Qualifiers\n")
        f_gb.write(f"     source          1..{seq_len}\n")
        f_gb.write("                     /organelle=\"mitochondrion\"\n")
        f_gb.write("ORIGIN\n")
        for i in range(0, len(full_seq), 60):
            chunk = full_seq[i:i+60]
            f_gb.write(f"{i+1:>9} {chunk}\n")
        f_gb.write("//\n")
    return True

def main():
    if len(sys.argv) < 4:
        sys.exit("Uso: download_reference_mitogenome.py <species_name> <referencia_value> <out_fasta> [out_gb] [out_gff] [clado]")
        
    species = sys.argv[1]
    raw_ref = sys.argv[2].strip()
    out_fasta = sys.argv[3]
    out_gb = sys.argv[4] if len(sys.argv) > 4 else os.path.splitext(out_fasta)[0] + ".gb"
    out_gff = sys.argv[5] if len(sys.argv) > 5 else os.path.splitext(out_fasta)[0] + ".gff"
    clade = sys.argv[6].strip() if len(sys.argv) > 6 else ""

    # Normalizar ref_value
    ref_value = "" if raw_ref.lower() in ("na", "none", "-", ".", "null", "") else raw_ref
    
    # Crear directorios de destino
    for p in (out_fasta, out_gb, out_gff):
        p_dir = os.path.dirname(p)
        if p_dir:
            os.makedirs(p_dir, exist_ok=True)
            
    # Caso 0: Los 3 archivos ya existen y son válidos
    if (os.path.exists(out_fasta) and os.path.getsize(out_fasta) > 50 and
        os.path.exists(out_gb) and os.path.getsize(out_gb) > 50 and
        os.path.exists(out_gff) and os.path.getsize(out_gff) > 50):
        print(f"Mitogenoma de referencia anotado ya existente en: {out_fasta}, {out_gb}, {out_gff}. Omitiendo.")
        return

    success = False

    # Caso 1: Archivo local provisto
    if ref_value and os.path.exists(ref_value):
        print(f"Procesando archivo de referencia local '{ref_value}'...")
        lower_ref = ref_value.lower()
        if lower_ref.endswith((".gb", ".gbk", ".genbank")):
            shutil.copy2(ref_value, out_gb)
            success = parse_genbank_to_fasta_and_gff(out_gb, out_fasta, out_gff)
        elif lower_ref.endswith((".fa", ".fasta", ".fna")):
            shutil.copy2(ref_value, out_fasta)
            # Buscar hermano .gb o .gff
            base_no_ext = os.path.splitext(ref_value)[0]
            cand_gb = None
            cand_gff = None
            for ext in [".gb", ".gbk", ".genbank"]:
                if os.path.exists(base_no_ext + ext):
                    cand_gb = base_no_ext + ext
                    shutil.copy2(cand_gb, out_gb)
                    break
            for ext in [".gff", ".gff3"]:
                if os.path.exists(base_no_ext + ext):
                    cand_gff = base_no_ext + ext
                    shutil.copy2(cand_gff, out_gff)
                    break
            if cand_gb and not cand_gff:
                parse_genbank_to_fasta_and_gff(out_gb, out_fasta, out_gff)
            elif not cand_gb:
                # Referencia FASTA pura sin anotaciones: crear GB y GFF sintéticos mínimos
                print(f"[AVISO] Referencia local '{ref_value}' provista en formato FASTA sin anotaciones (.gb/.gff). Generando artefactos sintéticos para compatibilidad.")
                create_minimal_genbank_from_fasta(out_fasta, out_gb)
                if not os.path.exists(out_gff) or os.path.getsize(out_gff) == 0:
                    with open(out_gff, "w", encoding="utf-8") as f_gff:
                        f_gff.write("##gff-version 3\n# Reference mitogenome sequence provided without structural annotations\n")
            success = True
            
    # Caso 2: Se especificó un ID de NCBI (Accession)
    elif ref_value and not os.path.exists(ref_value):
        if download_ncbi_genbank(ref_value, out_gb):
            success = parse_genbank_to_fasta_and_gff(out_gb, out_fasta, out_gff)
        else:
            print(f"[ADVERTENCIA] No se pudo descargar el Accession '{ref_value}'. Buscando por especie...", file=sys.stderr)

    # Caso 3: Búsqueda taxonómica en NCBI por especie/género
    if not success:
        candidate_ids = search_ncbi_ref(species)
        for cand_id in candidate_ids:
            print(f"Probando candidato NCBI ID '{cand_id}'...")
            if download_ncbi_genbank(cand_id, out_gb):
                if has_cds_features(out_gb):
                    print(f"[ÉXITO] Candidato '{cand_id}' verificado con genes anotados (CDS).")
                    success = parse_genbank_to_fasta_and_gff(out_gb, out_fasta, out_gff)
                    if success:
                        break
                else:
                    print(f"[AVISO] El candidato '{cand_id}' no contiene anotaciones CDS (posible ensamble sin anotar). Probando siguiente candidato...", file=sys.stderr)
                    if os.path.exists(out_gb):
                        os.remove(out_gb)

    # Caso 4: Fallback por Clado de Nematodo
    if not success:
        norm_c = normalize_clade(clade)
        if norm_c and norm_c in CLADE_DEFAULTS:
            def_sp, def_acc = CLADE_DEFAULTS[norm_c]
            print(f"[CLADO {norm_c}] Asignando mitogenoma de referencia curado oficial para Clado {norm_c}: {def_sp} ({def_acc})...")
            if download_ncbi_genbank(def_acc, out_gb):
                if has_cds_features(out_gb):
                    print(f"[ÉXITO] Referencia por clado '{def_acc}' ({def_sp}) verificada con anotaciones CDS completas.")
                    success = parse_genbank_to_fasta_and_gff(out_gb, out_fasta, out_gff)
                else:
                    print(f"[AVISO] Registro por clado {def_acc} carece de CDS.", file=sys.stderr)

    # Fallback final si todo falla
    if not success or not os.path.exists(out_fasta) or os.path.getsize(out_fasta) < 20:
        print("[ADVERTENCIA CRÍTICA] No se pudo obtener un mitogenoma de referencia anotado. Generando artefactos placeholder.")
        with open(out_fasta, "w", encoding="utf-8") as f:
            f.write(">no_reference_available\nN\n")
        with open(out_gb, "w", encoding="utf-8") as f:
            f.write("LOCUS       no_reference               1 bp    DNA     circular UNC 01-JAN-2020\n//\n")
        with open(out_gff, "w", encoding="utf-8") as f:
            f.write("##gff-version 3\n")

if __name__ == '__main__':
    main()
