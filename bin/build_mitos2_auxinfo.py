#!/usr/bin/env python3
"""
bin/build_mitos2_auxinfo.py
Genera un archivo auxinfo.json para MITOS2 a partir de las secuencias FASTA
de featureProt y featureNuc de RefSeq 235 (MitoPilot bundle), heredando
los modelos de covarianza y matrices de codones (código genético 5 y otros)
de la base de referencia base de MITOS2.
"""

import sys
import os
import json
from collections import OrderedDict

def get_fasta_lengths(fasta_path, is_protein=True):
    lengths = OrderedDict()
    if not os.path.exists(fasta_path):
        return lengths
        
    current_id = None
    current_full_header = None
    current_len = 0
    
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line_str = line.strip()
            if not line_str:
                continue
            if line_str.startswith(">"):
                if current_id is not None:
                    # Si es proteína, la longitud en auxinfo se guarda en nucleótidos (* 3)
                    nt_len = current_len * 3 if is_protein else current_len
                    lengths[current_id] = nt_len
                    if current_full_header != current_id:
                        lengths[current_full_header] = nt_len
                        
                header_content = line_str[1:].strip()
                current_id = header_content.split()[0]
                current_full_header = header_content
                current_len = 0
            else:
                current_len += len(line_str)
                
    if current_id is not None:
        nt_len = current_len * 3 if is_protein else current_len
        lengths[current_id] = nt_len
        if current_full_header != current_id:
            lengths[current_full_header] = nt_len
            
    return lengths

def build_auxinfo(base_auxinfo_path, feature_prot_dir, feature_nuc_dir, output_auxinfo_path):
    print(f"Cargando auxinfo base: {base_auxinfo_path}...")
    with open(base_auxinfo_path, "r", encoding="utf-8") as f:
        data = json.load(f, object_pairs_hook=OrderedDict)
        
    new_fas2len = OrderedDict()
    
    # Preservar OH y OL del auxinfo base
    if "fas2len" in data:
        if "OH" in data["fas2len"]:
            new_fas2len["OH"] = data["fas2len"]["OH"]
        if "OL" in data["fas2len"]:
            new_fas2len["OL"] = data["fas2len"]["OL"]
            
    # Procesar cada gen proteico en featureProt
    print(f"Procesando featureProt desde {feature_prot_dir}...")
    valid_genes = {
        "atp6", "atp8", "atp9", "cob", "cox1", "cox2", "cox3", "dpo", "forf", 
        "horf", "lagli", "morf", "msh1", "mttb", "nad1", "nad2", "nad3", 
        "nad4", "nad4l", "nad5", "nad6", "orf314"
    }
    if os.path.isdir(feature_prot_dir):
        for fname in sorted(os.listdir(feature_prot_dir)):
            if fname.endswith(".fas"):
                gene_name = os.path.splitext(fname)[0].lower()
                if gene_name not in valid_genes:
                    print(f"  [OMITIDO] {gene_name}: no es un feature estándar soportado por MITOS2")
                    continue
                fpath = os.path.join(feature_prot_dir, fname)
                gene_lengths = get_fasta_lengths(fpath, is_protein=True)
                new_fas2len[gene_name] = gene_lengths
                print(f"  - {gene_name}: {len(gene_lengths)} secuencias procesadas")
                
    # Asignar el nuevo fas2len
    data["fas2len"] = new_fas2len
    
    print(f"Escribiendo auxinfo actualizado en {output_auxinfo_path}...")
    with open(output_auxinfo_path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=3)
        
    print(f"auxinfo.json generado exitosamente ({os.path.getsize(output_auxinfo_path)} bytes).")

def main():
    if len(sys.argv) < 5:
        sys.exit("Uso: build_mitos2_auxinfo.py <base_auxinfo.json> <featureProt_dir> <featureNuc_dir> <output_auxinfo.json>")
        
    base_aux = sys.argv[1]
    prot_dir = sys.argv[2]
    nuc_dir = sys.argv[3]
    out_aux = sys.argv[4]
    
    build_auxinfo(base_aux, prot_dir, nuc_dir, out_aux)

if __name__ == '__main__':
    main()
