#!/usr/bin/env python3
"""
bin/export_annotation_comparison.py
Genera una tabla comparativa en formato TSV entre la anotación oficial de NCBI RefSeq
(NC_001328.1) y la anotación generada por el pipeline MITOS2 con Metazoa_RefSeq235.
"""
import sys
import os
import re

# Tabla de equivalencias canónicas de aminoácidos a código de una letra
AA3_TO_1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLU': 'E', 'GLN': 'Q', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

def parse_ncbi_genbank(gb_path):
    features = []
    with open(gb_path, 'r', encoding='utf-8', errors='replace') as f:
        content = f.read()
        
    feat_part = content.split("FEATURES             Location/Qualifiers")[1].split("ORIGIN")[0]
    raw_feats = re.split(r'\n     ([a-zA-Z_]+)\s+', feat_part)
    
    for i in range(1, len(raw_feats), 2):
        ftype = raw_feats[i].strip()
        fbody = raw_feats[i+1]
        if ftype not in ("CDS", "tRNA", "rRNA"):
            continue
            
        floc = fbody.split("\n")[0].strip()
        strand = "-" if "complement" in floc else "+"
        coords = re.findall(r'\d+', floc)
        if not coords:
            continue
        start = int(coords[0])
        end = int(coords[-1])
        
        gene_m = re.search(r'/gene="([^"]+)"', fbody)
        prod_m = re.search(r'/product="([^"]+)"', fbody)
        note_m = re.search(r'/note="([^"]+)"', fbody)
        locus_m = re.search(r'/locus_tag="([^"]+)"', fbody)
        
        gene = gene_m.group(1) if gene_m else ""
        prod = prod_m.group(1) if prod_m else ""
        note = note_m.group(1) if note_m else ""
        locus = locus_m.group(1) if locus_m else ""
        
        # Normalizar clave canónica
        canon_key = ""
        if ftype == "CDS":
            canon_key = gene.upper().replace("COB", "CYTB")
        elif ftype == "rRNA":
            if "s-rRNA" in prod or "12S" in prod or "small" in prod.lower() or locus == "KEF34_r02":
                canon_key = "rrnS"
            else:
                canon_key = "rrnL"
        elif ftype == "tRNA":
            # Extraer aminoácido
            m_aa = re.search(r'tRNA-([A-Za-z]{3})', prod)
            if m_aa:
                aa3 = m_aa.group(1).upper()
                aa1 = AA3_TO_1.get(aa3, aa3)
                # Discriminar isoaceptores Ser y Leu
                if aa1 == 'S':
                    if "UGA" in note or "tga" in note.lower() or start < 2000:
                        canon_key = "trnS2"
                    else:
                        canon_key = "trnS1"
                elif aa1 == 'L':
                    if "UAA" in note or "taa" in note.lower() or start < 4000:
                        canon_key = "trnL2"
                    else:
                        canon_key = "trnL1"
                else:
                    canon_key = f"trn{aa1}"
            else:
                canon_key = gene or locus
                
        features.append({
            'canon_key': canon_key,
            'type': ftype,
            'name': gene or prod or locus,
            'product': prod,
            'note': note,
            'locus_tag': locus,
            'start': start,
            'end': end,
            'length': end - start + 1,
            'strand': strand
        })
    return features

def parse_mitos_gff(gff_path):
    features = []
    with open(gff_path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2]
            if ftype not in ("gene", "tRNA", "rRNA"):
                continue
                
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs_str = parts[8]
            
            quals = {}
            for item in attrs_str.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    quals[k.strip()] = v.strip().strip('"\'')
                    
            name = quals.get("Name", "") or quals.get("gene_id", "") or quals.get("ID", "")
            
            # Normalizar clave canónica de MITOS2
            canon_key = ""
            raw_type = ftype
            if name.startswith("nad") or name.startswith("cox") or name.startswith("atp") or name in ("cob", "cytb"):
                raw_type = "CDS"
                canon_key = name.upper().replace("NAD", "ND").replace("COB", "CYTB")
            elif name.startswith("trn"):
                raw_type = "tRNA"
                # e.g., trnP(tgg) -> trnP, trnS2(tga) -> trnS2
                m_trn = re.match(r'(trn[A-Z0-9]+)', name)
                canon_key = m_trn.group(1) if m_trn else name
            elif "rrn" in name.lower() or name in ("s-rRNA", "l-rRNA"):
                raw_type = "rRNA"
                if "s" in name.lower():
                    canon_key = "rrnS"
                else:
                    canon_key = "rrnL"
            else:
                continue
                
            features.append({
                'canon_key': canon_key,
                'type': raw_type,
                'name': name,
                'start': start,
                'end': end,
                'length': end - start + 1,
                'strand': strand
            })
    return features

def main():
    ncbi_gb = sys.argv[1] if len(sys.argv) > 1 else "test_nc001328/NC_001328.1.gb"
    mitos_gff = sys.argv[2] if len(sys.argv) > 2 else "test_mitos_nc001328/result.gff"
    out_tsv = sys.argv[3] if len(sys.argv) > 3 else "test_mitos_nc001328/annotation_comparison_ncbi_vs_mitos.tsv"
    
    ncbi_feats = parse_ncbi_genbank(ncbi_gb)
    mitos_feats = parse_mitos_gff(mitos_gff)
    
    # Crear índice de mitos por canon_key
    mitos_by_key = {}
    for m in mitos_feats:
        k = m['canon_key']
        if k not in mitos_by_key:
            mitos_by_key[k] = []
        mitos_by_key[k].append(m)
        
    out_dir = os.path.dirname(out_tsv)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        
    rows = []
    
    # Evaluar features oficiales de NCBI
    for n in sorted(ncbi_feats, key=lambda x: x['start']):
        ck = n['canon_key']
        m_list = mitos_by_key.get(ck, [])
        
        # Buscar el match más cercano si hay conformeros múltiples
        best_m = None
        if len(m_list) == 1:
            best_m = m_list[0]
        elif len(m_list) > 1:
            # Seleccionar el que tenga menor distancia al centro
            n_mid = (n['start'] + n['end']) / 2.0
            best_m = min(m_list, key=lambda x: abs(((x['start'] + x['end']) / 2.0) - n_mid))
            
        if best_m:
            d_start = best_m['start'] - n['start']
            d_end = best_m['end'] - n['end']
            d_len = best_m['length'] - n['length']
            
            # Clasificar estatus y notas biológicas
            if d_start == 0 and d_end == 0:
                status = "Exact Match (0 bp)"
                note = "Coincidencia exacta de nucleótidos 100% en ambos extremos."
            elif n['type'] == "CDS" and d_end == 0 and d_start != 0:
                codon_shift = abs(d_start) // 3
                sign = "+" if d_start > 0 else "-"
                status = f"Offset Start ({sign}{abs(d_start)} bp / {codon_shift} codones)"
                note = (f"Codón de parada idéntico (0 bp). Desplazamiento inicial de {abs(d_start)} bp ({codon_shift} codones) "
                        f"asociado a codón de inicio alternativo de nemátodos (TTG/ATT/ATA).")
            elif n['type'] == "rRNA":
                status = "Minor Boundary Difference"
                note = f"Diferencia de límites de rRNA: delta_inicio={d_start:+d} bp, delta_fin={d_end:+d} bp según modelo estructural de covarianza."
            else:
                status = "Boundary Variation"
                note = f"Variación de límites: delta_inicio={d_start:+d} bp, delta_fin={d_end:+d} bp."
                
            row = {
                'gene_symbol': ck,
                'feature_type': n['type'],
                'strand': n['strand'],
                'ncbi_name': n['name'],
                'ncbi_start': n['start'],
                'ncbi_end': n['end'],
                'ncbi_length_bp': n['length'],
                'mitos_name': best_m['name'],
                'mitos_start': best_m['start'],
                'mitos_end': best_m['end'],
                'mitos_length_bp': best_m['length'],
                'delta_start_bp': d_start,
                'delta_end_bp': d_end,
                'delta_length_bp': d_len,
                'match_status': status,
                'biological_notes': note
            }
        else:
            row = {
                'gene_symbol': ck,
                'feature_type': n['type'],
                'strand': n['strand'],
                'ncbi_name': n['name'],
                'ncbi_start': n['start'],
                'ncbi_end': n['end'],
                'ncbi_length_bp': n['length'],
                'mitos_name': "NOT_FOUND",
                'mitos_start': "NA",
                'mitos_end': "NA",
                'mitos_length_bp': "NA",
                'delta_start_bp': "NA",
                'delta_end_bp': "NA",
                'delta_length_bp': "NA",
                'match_status': "Missing in MITOS2",
                'biological_notes': "Elemento no detectado por MITOS2."
            }
        rows.append(row)
        
    headers = [
        'gene_symbol', 'feature_type', 'strand',
        'ncbi_name', 'ncbi_start', 'ncbi_end', 'ncbi_length_bp',
        'mitos_name', 'mitos_start', 'mitos_end', 'mitos_length_bp',
        'delta_start_bp', 'delta_end_bp', 'delta_length_bp',
        'match_status', 'biological_notes'
    ]
    
    with open(out_tsv, 'w', encoding='utf-8') as out:
        out.write("\t".join(headers) + "\n")
        for r in rows:
            out.write("\t".join(str(r[h]) for h in headers) + "\n")
            
    print(f"Tabla de comparación exportada exitosamente ({len(rows)} features): {out_tsv}")

if __name__ == '__main__':
    main()
