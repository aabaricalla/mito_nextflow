#!/usr/bin/env python3
import sys
import re

def main():
    if len(sys.argv) < 5:
        sys.exit("Uso: filter_diamond.py <hits_tsv> <min_pident> <min_length> <output_tsv> [filter_iqr_outliers]")
    
    hits_file = sys.argv[1]
    min_pident = float(sys.argv[2])
    min_length = int(sys.argv[3])
    out_file = sys.argv[4]
    filter_iqr = False
    if len(sys.argv) > 5:
        filter_iqr = sys.argv[5].strip().lower() in ('true', '1', 'yes', '--filter-iqr-outliers')
    
    # Si el filtrado IQR está activo, realizar una pasada previa para determinar el bigote inferior de Tukey
    effective_min_pident = min_pident
    if filter_iqr:
        all_pidents = []
        with open(hits_file, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 5:
                    try:
                        all_pidents.append(float(parts[4]))
                    except ValueError:
                        pass
        if len(all_pidents) >= 4:
            all_pidents.sort()
            n = len(all_pidents)
            q1 = all_pidents[int(n * 0.25)]
            q3 = all_pidents[int(n * 0.75)]
            iqr = q3 - q1
            iqr_cutoff = q1 - 1.5 * iqr
            effective_min_pident = max(min_pident, iqr_cutoff)
            print(f"[filter_diamond] Filtrado IQR de Outliers ACTIVO:\n"
                  f"  - Total alineamientos: {n:,}\n"
                  f"  - Q1: {q1:.2f}% | Q3: {q3:.2f}% | IQR: {iqr:.2f}%\n"
                  f"  - Límite inferior (Q1 - 1.5*IQR): {iqr_cutoff:.2f}%\n"
                  f"  - Umbral de identidad efectivo aplicado: {effective_min_pident:.2f}% (min_pident base: {min_pident:.2f}%)")
        else:
            print(f"[filter_diamond] Alineamientos insuficientes ({len(all_pidents)}) para calcular IQR. Usando min_pident={min_pident}%.")

    # Expresión regular para extraer el nombre del gen (compatible con GEN_especie_acc y prefijos_GEN_...)
    # Ejemplos: "COX1_Trichuris_trichiura_NC_017750.1" -> "COX1", "Drenale_ATP6_prot" -> "ATP6"
    gene_pattern = re.compile(r'(?:^|_)(ATP\d*|COX\d|CYTB|ND\d*L?|NAD\d*L?)', re.IGNORECASE)
    
    # Diccionario para almacenar el mejor hit por lectura: qseqid -> (bitscore, gen)
    best_hits = {}
    
    with open(hits_file, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 14:
                continue
            
            qseqid = parts[0]
            sseqid = parts[1]
            try:
                pident = float(parts[4])
                length = int(parts[5])
                bitscore = float(parts[13])
            except ValueError:
                continue
                
            # Aplicar filtros de calidad (con umbral efectivo, que incluye corte IQR si aplica)
            if pident >= effective_min_pident and length >= min_length:
                # Extraer nombre del gen
                match = gene_pattern.search(sseqid)
                if match:
                    gen = match.group(1).upper()
                else:
                    # En caso de que no tenga prefijo, se usa el sseqid completo
                    gen = sseqid.upper()
                
                # Quedarse con el hit de mayor bitscore por lectura
                if qseqid not in best_hits or bitscore > best_hits[qseqid][0]:
                    best_hits[qseqid] = (bitscore, gen)
                    
    with open(out_file, 'w') as out:
        for qseqid, (bitscore, gen) in best_hits.items():
            out.write(f"{qseqid}\t{gen}\n")

if __name__ == '__main__':
    main()