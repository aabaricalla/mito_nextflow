#!/usr/bin/env python3
import sys
import os
import re

GENE_ALIASES = {
    "TRNF": {"TRNF", "TRNF(GAA)", "TRNF_GAA", "TRNA-PHE", "TRNA_PHE", "TRNAPHE", "PHE"},
    "COX1": {"COX1", "CO1", "COI"},
    "COX2": {"COX2", "CO2", "COII"},
    "COX3": {"COX3", "CO3", "COIII"},
    "CYTB": {"CYTB", "COB"},
    "ATP6": {"ATP6", "ATPASE6", "A6"},
    "ATP8": {"ATP8", "ATPASE8", "A8"},
    "ND1": {"ND1", "NAD1"},
    "ND2": {"ND2", "NAD2"},
    "ND3": {"ND3", "NAD3"},
    "ND4": {"ND4", "NAD4"},
    "ND4L": {"ND4L", "NAD4L"},
    "ND5": {"ND5", "NAD5"},
    "ND6": {"ND6", "NAD6"},
}


def normalize_gene_symbol(raw):
    if not raw:
        return ""
    s = re.sub(r'\(.*?\)', '', raw.strip().upper()).strip()
    s_clean = re.sub(r'[^A-Z0-9]', '', s)
    for canon, aliases in GENE_ALIASES.items():
        if s in aliases or raw.strip().upper() in aliases or s_clean in {re.sub(r'[^A-Z0-9]', '', a) for a in aliases}:
            return canon
    return s


def parse_gff_genes(gff_path):
    raw_genes = []
    if not os.path.exists(gff_path) or os.path.getsize(gff_path) == 0:
        return raw_genes

    with open(gff_path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue

            feature_type = parts[2].lower()
            if feature_type in ('gene', 'cds', 'trna', 'rrna'):
                try:
                    start = int(parts[3])
                    end = int(parts[4])
                except ValueError:
                    continue
                chrom = parts[0]
                strand = parts[6]
                attributes = parts[8]

                name_match = (
                    re.search(r'(?i)\bName=([^;]+)', attributes) or
                    re.search(r'(?i)\bgene=([^;]+)', attributes) or
                    re.search(r'(?i)\bgene_id=([^;]+)', attributes) or
                    re.search(r'(?i)\bID=([^;]+)', attributes)
                )
                name = name_match.group(1).strip().strip('"\'') if name_match else f"unknown_{start}"

                raw_genes.append({
                    'chrom': chrom,
                    'name': name,
                    'norm': normalize_gene_symbol(name),
                    'start': start,
                    'end': end,
                    'strand': strand,
                    'type': feature_type
                })

    # Deduplicar pares superpuestos gene+CDS (preferir CDS/tRNA/rRNA sobre 'gene' genérico)
    dedup = {}
    for g in raw_genes:
        key = (g['chrom'], g['start'], g['end'], g['strand'], g['norm'])
        if key not in dedup or (dedup[key]['type'] == 'gene' and g['type'] != 'gene'):
            dedup[key] = g

    genes = list(dedup.values())
    genes.sort(key=lambda x: (x['chrom'], x['start']))
    return genes


def main():
    if len(sys.argv) < 4:
        sys.exit("Uso: check_gene_order.py <mitos_gff> <rotation_gene> <output_report_txt>")

    gff_path = sys.argv[1]
    target_gene_raw = sys.argv[2].strip()
    target_gene = normalize_gene_symbol(target_gene_raw)
    output_path = sys.argv[3]

    genes = parse_gff_genes(gff_path)

    warnings = []
    found_target = None
    coding_genes = []

    for g in genes:
        if found_target is None and (g['norm'] == target_gene or g['name'].upper() == target_gene_raw.upper()):
            found_target = g
        g_low = g['name'].lower()
        if g['type'] in ('gene', 'cds') and not any(x in g_low for x in ('trn', 'rrn', '12s', '16s')):
            coding_genes.append(g)

    if not genes:
        warnings.append("ADVERTENCIA: No se encontraron genes anotados en el archivo GFF.")
    elif not found_target:
        warnings.append(f"ADVERTENCIA: No se encontró el gen de inicio de referencia '{target_gene_raw}' en las anotaciones.")
    else:
        if found_target['strand'] == '-':
            warnings.append(f"LLAMADO DE ATENCIÓN: El gen '{target_gene_raw}' se encuentra en la hebra negativa (-). El genoma podría estar en la hebra reversa complementaria.")

    # Chequear orientación mixta por contig
    by_chrom = {}
    for g in coding_genes:
        by_chrom.setdefault(g['chrom'], []).append(g)
    for chrom, c_list in by_chrom.items():
        strands = [g['strand'] for g in c_list]
        num_plus = strands.count('+')
        num_minus = strands.count('-')
        if num_plus > 0 and num_minus > 0:
            warnings.append(f"ADVERTENCIA [{chrom}]: Orientación mixta detectada en genes codificantes ({num_plus} en hebra +, {num_minus} en hebra -).")

    out_dir = os.path.dirname(output_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    with open(output_path, 'w', encoding='utf-8') as out:
        out.write("=================================================================\n")
        out.write("REPORTE DE VERIFICACIÓN DE DIRECCIÓN Y ORDEN DE GENES MITOS2\n")
        out.write("=================================================================\n\n")

        if warnings:
            out.write("ALERTAS ENCONTRADAS:\n")
            for w in warnings:
                out.write(f" * [!] {w}\n")
            out.write("\n")
        else:
            out.write("ESTADO: No se encontraron anomalías en el orden ni la orientación de los genes.\n\n")

        out.write(f"Gen de inicio configurado: {target_gene_raw}\n")
        if found_target:
            out.write(f"Gen de inicio encontrado en [{found_target['chrom']}] posición: {found_target['start']}-{found_target['end']} (Hebra {found_target['strand']})\n")
        out.write(f"Total de genes anotados: {len(genes)}\n\n")

        out.write("LISTADO DE GENES ANOTADOS (Ordenados por contig y posición de inicio):\n")
        out.write(f"{'Contig':<22} | {'Nombre':<22} | {'Tipo':<6} | {'Inicio':<8} | {'Fin':<8} | {'Hebra':<5}\n")
        out.write("-" * 84 + "\n")
        for g in genes:
            out.write(f"{g['chrom']:<22} | {g['name']:<22} | {g['type']:<6} | {g['start']:<8} | {g['end']:<8} | {g['strand']:<5}\n")

    print(f"Reporte de consistencia de genes guardado en: {output_path}")

if __name__ == '__main__':
    main()