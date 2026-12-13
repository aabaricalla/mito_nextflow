#!/usr/bin/env python3
"""
bin/compare_assembly_to_ref.py
Compara los contigs ensamblados contra el mitogenoma de referencia (SAM de minimap2),
y enriquece las discrepancias (SNPs, InDels) cruzando las coordenadas con las
anotaciones génicas del mitogenoma de referencia (GFF3).
"""
import sys
import os
import re

def parse_md_tag(md_str):
    diffs = []
    tokens = re.findall(r'(\d+|\^[A-Za-z]+|[A-Za-z])', md_str)
    
    ref_offset = 0
    for tok in tokens:
        if tok.isdigit():
            ref_offset += int(tok)
        elif tok.startswith('^'):
            del_bases = tok[1:].upper()
            diffs.append(('deletion', ref_offset, del_bases))
            ref_offset += len(del_bases)
        else:
            diffs.append(('mismatch', ref_offset, tok.upper()))
            ref_offset += len(tok)
            
    return diffs

def parse_reference_gff(gff_path):
    features = []
    if not gff_path or not os.path.exists(gff_path) or os.path.getsize(gff_path) == 0:
        return features

    with open(gff_path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            
            ftype = parts[2]
            if ftype.lower() in ('source', 'region'):
                continue
                
            try:
                start = int(parts[3])
                end = int(parts[4])
            except ValueError:
                continue
                
            strand = parts[6]
            attrs_str = parts[8]
            
            # Parsear atributos
            quals = {}
            for item in attrs_str.split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    quals[k.strip()] = v.strip().strip('"\'')
                    
            gene_name = quals.get('gene') or quals.get('Name') or quals.get('product') or quals.get('ID') or ftype
            features.append({
                'seqid': parts[0],
                'type': ftype,
                'start': start,
                'end': end,
                'strand': strand,
                'name': gene_name,
                'product': quals.get('product', ''),
                'gene': quals.get('gene', '')
            })
            
    return features

def find_features_for_pos(pos, features, rname=None):
    matches = []
    has_rname = rname and any(f.get('seqid') == rname for f in features)
    for feat in features:
        if has_rname and feat.get('seqid') != rname:
            continue
        if feat['start'] <= pos <= feat['end']:
            matches.append(feat)
            
    if not matches:
        return None
        
    # Preferir CDS, tRNA, rRNA sobre 'gene' genérico
    prioritized = sorted(matches, key=lambda x: 0 if x['type'].upper() in ('CDS', 'TRNA', 'RRNA') else 1)
    best = prioritized[0]
    return f"{best['name']} ({best['type']}, hebra {best['strand']})"

def parse_sam_alignments(sam_path):
    alignments = []
    
    if not os.path.exists(sam_path) or os.path.getsize(sam_path) == 0:
        return alignments

    with open(sam_path, 'r') as f:
        for line in f:
            if line.startswith('@') or not line.strip():
                continue
            parts = line.strip().split('\t')
            if len(parts) < 11:
                continue
            
            qname = parts[0]
            flag = int(parts[1])
            rname = parts[2]
            pos = int(parts[3])
            cigar = parts[5]
            
            if (flag & 0x104) != 0 or rname == '*' or pos == 0 or cigar == '*':
                continue
                
            strand = '+' if (flag & 16) == 0 else '-'
            
            md_tag = None
            nm_tag = None
            for p in parts[11:]:
                if p.startswith('MD:Z:'):
                    md_tag = p[5:]
                elif p.startswith('NM:i:'):
                    try:
                        nm_tag = int(p[5:])
                    except ValueError:
                        pass
                        
            alignments.append({
                'qname': qname,
                'rname': rname,
                'pos': pos,
                'cigar': cigar,
                'strand': strand,
                'md': md_tag,
                'nm': nm_tag
            })
            
    return alignments

def analyze_cigar_and_md(alignment):
    cigar = alignment['cigar']
    md = alignment['md']
    pos = alignment['pos']
    
    cigar_ops = [(int(ln), op) for ln, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar)]
    
    q_len = 0
    ref_span = 0
    insertions_count = 0
    deletions_count = 0
    ins_events = []
    cigar_del_events = []
    
    curr_ref_offset = 0
    curr_query_offset = 0
    
    for ln, op in cigar_ops:
        if op in ('M', '=', 'X'):
            q_len += ln
            ref_span += ln
            curr_ref_offset += ln
            curr_query_offset += ln
        elif op == 'I':
            q_len += ln
            insertions_count += ln
            ins_events.append(('insertion', pos + curr_ref_offset, ln))
            curr_query_offset += ln
        elif op == 'D':
            ref_span += ln
            deletions_count += ln
            cigar_del_events.append((pos + curr_ref_offset, 'N' * ln))
            curr_ref_offset += ln
        elif op == 'S':
            q_len += ln
            curr_query_offset += ln
        elif op == 'H':
            pass
            
    snps = []
    dels = []
    has_md = bool(md)
    
    if md:
        md_diffs = parse_md_tag(md)
        for dtype, offset, val in md_diffs:
            ref_pos = pos + offset
            if dtype == 'mismatch':
                snps.append((ref_pos, val))
            elif dtype == 'deletion':
                dels.append((ref_pos, val))
    elif cigar_del_events:
        dels = cigar_del_events
                
    return {
        'qname': alignment['qname'],
        'rname': alignment['rname'],
        'pos': pos,
        'strand': alignment['strand'],
        'ref_span': ref_span,
        'q_len': q_len,
        'insertions_bp': insertions_count,
        'deletions_bp': deletions_count,
        'has_md': has_md,
        'nm': alignment['nm'],
        'snps': snps,
        'dels': dels,
        'ins': ins_events
    }

def main():
    if len(sys.argv) < 3:
        sys.exit("Uso: compare_assembly_to_ref.py <minimap_sam> <output_report_txt> [reference_gff]")
        
    sam_path = sys.argv[1]
    output_path = sys.argv[2]
    ref_gff_path = sys.argv[3] if len(sys.argv) > 3 else None
    
    ref_features = parse_reference_gff(ref_gff_path) if ref_gff_path else []
    alignments = parse_sam_alignments(sam_path)
    
    out_dir = os.path.dirname(output_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        
    with open(output_path, 'w', encoding='utf-8') as out:
        out.write("=================================================================\n")
        out.write("REPORTE DE DIFERENCIAS Y COMPARACIÓN CONTRA MITOGENOMA DE REFERENCIA\n")
        out.write("=================================================================\n\n")
        
        if not alignments:
            is_no_ref = False
            if os.path.exists(sam_path):
                with open(sam_path, 'r', encoding='utf-8', errors='ignore') as f_sam:
                    head = f_sam.read(500)
                    if "no_reference_available" in head or len(head.strip()) == 0:
                        is_no_ref = True
            if ref_gff_path and os.path.exists(ref_gff_path):
                with open(ref_gff_path, 'r', encoding='utf-8', errors='ignore') as f_gff:
                    gff_head = f_gff.read(500)
                    if "no_reference" in gff_head or len(gff_head.strip()) <= 30:
                        is_no_ref = True

            if is_no_ref:
                out.write("ESTADO: Comparación omitida (Mitogenoma de referencia no disponible o no especificado).\n")
                out.write("El pipeline completó la anotación funcional y estructural de forma autónoma con MITOS2.\n")
            else:
                out.write("ESTADO: No se encontraron alineamientos significativos contra la referencia.\n")
                out.write("El ensamble podría estar altamente divergente o el archivo de referencia no es adecuado.\n")
            print(f"Reporte de comparación generado en: {output_path}")
            return
            
        out.write(f"Total de contigs/moléculas alineadas: {len(alignments)}\n")
        if ref_features:
            out.write(f"Anotaciones de referencia cargadas: {len(ref_features)} features funcionales\n\n")
        else:
            out.write("ESTADO: Comparación de secuencia completada (Mitogenoma de referencia sin anotaciones funcionales).\n")
            out.write("Anotaciones de referencia: No disponibles (análisis puramente posicional de secuencia, SNPs e InDels).\n\n")
            
        for idx, al in enumerate(alignments, 1):
            stats = analyze_cigar_and_md(al)
            
            nm = stats['nm'] if stats['nm'] is not None else (len(stats['snps']) + stats['deletions_bp'] + stats['insertions_bp'])
            denom = stats['ref_span'] + stats['insertions_bp']
            identity = 100.0
            if denom > 0:
                if stats['has_md']:
                    matches = stats['ref_span'] - len(stats['snps']) - sum(len(d[1]) for d in stats['dels'])
                else:
                    matches = denom - nm
                identity = (matches / denom) * 100.0
                if identity < 0:
                    identity = 0.0
            
            out.write(f"Contig #{idx}: {stats['qname']}\n")
            if not stats['has_md']:
                out.write("  - ADVERTENCIA: El SAM no contiene etiquetas MD:Z (ejecutar minimap2 con --MD para detalle exacto de SNPs).\n")
            out.write(f"  - Referencia alineada: {stats['rname']}\n")
            out.write(f"  - Posición de inicio en referencia: {stats['pos']}\n")
            out.write(f"  - Hebra de alineamiento: {stats['strand']}\n")
            out.write(f"  - Longitud del contig (incl. softclipping): {stats['q_len']} bp\n")
            out.write(f"  - Cobertura sobre la referencia: {stats['ref_span']} bp\n")
            out.write(f"  - Identidad de secuencia aprox: {identity:.2f}%\n")
            out.write(f"  - Distancia de edición (NM): {nm}\n")
            out.write(f"  - Cantidad de SNPs detectados: {len(stats['snps'])}\n")
            out.write(f"  - Cantidad de Deleciones detectadas: {len(stats['dels'])}\n")
            out.write(f"  - Cantidad de Inserciones detectadas: {len(stats['ins'])}\n\n")
            
            # Recolectar todas las diferencias
            all_diffs = []
            for pos_ref, base in stats['snps']:
                feat_annot = find_features_for_pos(pos_ref, ref_features, rname=stats['rname']) if ref_features else "N/A (sin anotación)"
                all_diffs.append((pos_ref, 'SNP', f"RefBase: {base}", feat_annot or "Intergénico"))
            for pos_ref, bases in stats['dels']:
                feat_annot = find_features_for_pos(pos_ref, ref_features, rname=stats['rname']) if ref_features else "N/A (sin anotación)"
                all_diffs.append((pos_ref, 'DEL', f"Eliminado: {bases} ({len(bases)} bp)", feat_annot or "Intergénico"))
            for _, pos_ref, ln in stats['ins']:
                feat_annot = find_features_for_pos(pos_ref, ref_features, rname=stats['rname']) if ref_features else "N/A (sin anotación)"
                all_diffs.append((pos_ref, 'INS', f"Insertado: {ln} bp", feat_annot or "Intergénico"))
                
            all_diffs.sort(key=lambda x: x[0])
            
            # Resumen agrupado por feature/gen de referencia
            if ref_features and all_diffs:
                gene_counts = {}
                for _, dtype, _, gname in all_diffs:
                    if gname not in gene_counts:
                        gene_counts[gname] = {'SNP': 0, 'DEL': 0, 'INS': 0}
                    gene_counts[gname][dtype] += 1
                    
                out.write("  Resumen de discrepancias por elemento funcional de la referencia:\n")
                out.write(f"    {'Elemento / Gen de Referencia':<35} | {'SNPs':<6} | {'DELs':<6} | {'INS':<6} | {'Total':<6}\n")
                out.write("    " + "-" * 67 + "\n")
                for gname, counts in sorted(gene_counts.items(), key=lambda x: sum(x[1].values()), reverse=True):
                    tot = counts['SNP'] + counts['DEL'] + counts['INS']
                    out.write(f"    {gname:<35} | {counts['SNP']:<6} | {counts['DEL']:<6} | {counts['INS']:<6} | {tot:<6}\n")
                out.write("\n")
                
            if all_diffs:
                out.write("  Detalle de diferencias (ordenado por posición en la referencia):\n")
                out.write(f"    {'Pos. Ref':<10} | {'Tipo':<5} | {'Detalle':<32} | {'Elemento Anotado':<30}\n")
                out.write("    " + "-" * 85 + "\n")
                for d in all_diffs[:60]:
                    out.write(f"    {d[0]:<10} | {d[1]:<5} | {d[2]:<32} | {d[3]:<30}\n")
                if len(all_diffs) > 60:
                    out.write(f"    ... y {len(all_diffs) - 60} diferencias adicionales omitidas en este resumen.\n")
            out.write("\n" + "="*50 + "\n\n")
            
    print(f"Reporte de comparación contra referencia guardado en: {output_path}")

if __name__ == '__main__':
    main()
