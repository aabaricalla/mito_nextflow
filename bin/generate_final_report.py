#!/usr/bin/env python3
import sys
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp')
import re
import json
import textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

def get_fasta_metrics(fasta_path):
    if not os.path.exists(fasta_path) or os.path.getsize(fasta_path) == 0:
        return 0, 0, 0.0
    
    lengths = []
    total_len = 0
    gc_count = 0
    with open(fasta_path, 'r') as f:
        seq = []
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if seq:
                    s = "".join(seq).upper()
                    lengths.append(len(s))
                    total_len += len(s)
                    gc_count += s.count('G') + s.count('C')
                    seq = []
            else:
                seq.append(line)
        if seq:
            s = "".join(seq).upper()
            lengths.append(len(s))
            total_len += len(s)
            gc_count += s.count('G') + s.count('C')
            
    num_contigs = len(lengths)
    gc_content = (gc_count / total_len * 100) if total_len > 0 else 0.0
    return num_contigs, total_len, gc_content

def parse_initial_stats(stats_path):
    metrics = {}
    if not os.path.exists(stats_path):
        return metrics
    with open(stats_path, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                metrics[parts[0]] = parts[1]
    return metrics

def safe_int(val, default=0):
    try:
        return int(float(val))
    except (ValueError, TypeError):
        return default

def parse_comparison_tsv(comp_path):
    data = {}
    if comp_path and os.path.exists(comp_path) and os.path.getsize(comp_path) > 0:
        with open(comp_path, 'r') as f:
            header = f.readline().strip().split('\t')
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    metric = parts[0]
                    data[metric] = {
                        'raw': parts[1],
                        'filtered': parts[2],
                        'retention': parts[3]
                    }
    return data

def parse_assembly_stats(stats_path):
    molecules = []
    if not os.path.exists(stats_path):
        return molecules
    with open(stats_path, 'r') as f:
        header = f.readline().strip().split('\t')
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) == len(header):
                row = dict(zip(header, parts))
                molecules.append(row)
    return molecules

def normalize_gene_name(raw_name):
    if not raw_name:
        return ""
    n = raw_name.strip().upper().replace("(", "_").replace(")", "").replace("-", "_")
    if n.startswith("GENE_"):
        n = n[5:]
    elif n.startswith("TRANSCRIPT_"):
        n = n[11:]
        
    aliases = {
        'COB': 'CYTB',
        'CO1': 'COX1', 'COXI': 'COX1',
        'CO2': 'COX2', 'COXII': 'COX2',
        'CO3': 'COX3', 'COXIII': 'COX3',
        'ND1': 'NAD1', 'ND2': 'NAD2', 'ND3': 'NAD3',
        'ND4': 'NAD4', 'ND4L': 'NAD4L', 'ND5': 'NAD5', 'ND6': 'NAD6',
        'A6': 'ATP6', 'A8': 'ATP8',
    }
    return aliases.get(n, n)

def parse_annotation_comparison_tsv(tsv_path):
    data = {}
    if tsv_path and os.path.exists(tsv_path) and os.path.getsize(tsv_path) > 0:
        with open(tsv_path, 'r') as f:
            header = f.readline().strip().split('\t')
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 8:
                    sym = normalize_gene_name(parts[0])
                    data[sym] = {
                        'raw_symbol': parts[0],
                        'ref_len': parts[1],
                        'ref_coords': parts[2],
                        'mitos_len': parts[3],
                        'mitos_coords': parts[4],
                        'mitofinder_len': parts[5],
                        'mitofinder_coords': parts[6],
                        'status': parts[7]
                    }
    return data

def parse_mitos_gff(gff_path):
    # Set estándar de 13 PCGs y 2 rRNAs en mitocondrias de metazoos
    standard_pcgs = {"ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "NAD1", "NAD2", "NAD3", "NAD4", "NAD4L", "NAD5", "NAD6"}

    found_pcgs = set()
    found_rrnas = set()
    tRNAs_count = 0
    seen_loci = set()
    genes_list = []

    if os.path.exists(gff_path) and os.path.getsize(gff_path) > 0:
        with open(gff_path, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 9:
                    continue
                feature_type = parts[2].lower()
                # Ignorar sub-features redundantes para evitar conteo 2-3x
                if feature_type not in ('gene', 'cds', 'trna', 'rrna'):
                    continue
                chrom, start_s, end_s, strand = parts[0], parts[3], parts[4], parts[6]
                attributes = parts[8]
                # Priorizar Name=/gene= sobre ID=
                name_match = (
                    re.search(r'(?i)\bName=([^;]+)', attributes)
                    or re.search(r'(?i)\bgene=([^;]+)', attributes)
                    or re.search(r'(?i)\bID=([^;]+)', attributes)
                )
                if name_match:
                    raw_name = name_match.group(1).strip().strip('"\'')
                    name = normalize_gene_name(raw_name)
                    locus_key = (chrom, start_s, end_s, strand, name)
                    if locus_key in seen_loci:
                        continue
                    seen_loci.add(locus_key)
                    genes_list.append(name)
                    if name in standard_pcgs:
                        found_pcgs.add(name)
                    elif feature_type == 'rrna' or "RRNL" in name or "16S" in name:
                        if "RRNS" in name or "12S" in name:
                            found_rrnas.add("RRNS")
                        else:
                            found_rrnas.add("RRNL")
                    elif "RRNS" in name or "12S" in name:
                        found_rrnas.add("RRNS")
                    elif feature_type == 'trna' or name.startswith('TRN'):
                        tRNAs_count += 1

    standard_pcgs_list = list(standard_pcgs)
    lost_pcgs = [g for g in standard_pcgs_list if g not in found_pcgs]

    return {
        'found_pcgs': list(found_pcgs),
        'lost_pcgs': lost_pcgs,
        'found_rrnas': list(found_rrnas),
        'tRNAs_count': tRNAs_count,
        'total_genes': len(genes_list)
    }

def read_file_content(path):
    if not os.path.exists(path):
        return "No disponible.\n"
    with open(path, 'r') as f:
        return f.read()

def parse_homopolymer_tsv(tsv_path):
    corrections = []
    if tsv_path and os.path.exists(tsv_path) and os.path.getsize(tsv_path) > 0:
        with open(tsv_path, 'r') as f:
            header = None
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split('\t')
                if header is None:
                    header = [p.lower() for p in parts]
                else:
                    if len(parts) == len(header):
                        corrections.append(dict(zip(header, parts)))
    return corrections

def main():
    if len(sys.argv) < 14:
        sys.exit("Uso: generate_final_report.py <sample_id> <initial_stats_tsv> <raw_fasta> <final_fasta> <assembly_stats_tsv> <mitos_gff> <gene_check_txt> <ref_compare_txt> <gbdraw_png> <depth_tsv> <circularization_json> <output_txt> <output_pdf> [filtering_comp_tsv]")
        
    sample_id = sys.argv[1]
    initial_stats_path = sys.argv[2]
    raw_fasta_path = sys.argv[3]
    final_fasta_path = sys.argv[4]
    assembly_stats_path = sys.argv[5]
    mitos_gff_path = sys.argv[6]
    gene_check_path = sys.argv[7]
    ref_compare_path = sys.argv[8]
    gbdraw_png_path = sys.argv[9]
    depth_tsv_path = sys.argv[10]
    circ_json_path = sys.argv[11]
    output_txt = sys.argv[12]
    output_pdf = sys.argv[13]
    filtering_comp_path = sys.argv[14] if len(sys.argv) > 14 and sys.argv[14] not in ("", "NONE") else None
    homopolymer_tsv_path = sys.argv[15] if len(sys.argv) > 15 and sys.argv[15] not in ("", "NONE") else None
    annotation_comp_path = sys.argv[16] if len(sys.argv) > 16 and sys.argv[16] not in ("", "NONE") else None
    rotation_json_path = sys.argv[17] if len(sys.argv) > 17 and sys.argv[17] not in ("", "NONE") else None
    
    # 1. Cargar datos
    read_metrics = parse_initial_stats(initial_stats_path)
    comp_data = parse_comparison_tsv(filtering_comp_path)
    hp_corrections = parse_homopolymer_tsv(homopolymer_tsv_path)
    raw_contigs, raw_len, raw_gc = get_fasta_metrics(raw_fasta_path)
    final_contigs, final_len, final_gc = get_fasta_metrics(final_fasta_path)
    molecules = parse_assembly_stats(assembly_stats_path)
    gene_metrics = parse_mitos_gff(mitos_gff_path)
    
    # Cargar datos de comparación de anotaciones (Anotación Dual) desde argumento explícito o fallback local
    if annotation_comp_path and os.path.exists(annotation_comp_path):
        dual_data = parse_annotation_comparison_tsv(annotation_comp_path)
    else:
        sample_dir = os.path.dirname(os.path.abspath(final_fasta_path))
        comparison_tsv_auto = os.path.join(sample_dir, "annotation_comparison", f"{sample_id}_annotation_comparison.tsv")
        dual_data = parse_annotation_comparison_tsv(comparison_tsv_auto)
    
    # Cargar JSON de circularización / topología filtrada
    circ_data = {}
    if os.path.exists(circ_json_path) and os.path.getsize(circ_json_path) > 0:
        try:
            with open(circ_json_path, 'r') as f:
                circ_data = json.load(f)
            # Compatibilidad con assembly_topology.json de FILTER_ASSEMBLY
            if "circular" not in circ_data and "circular_contigs" in circ_data:
                circ_data["circular"] = int(circ_data.get("circular_contigs", 0)) > 0
                circ_data.setdefault("gfa_reason", circ_data.get("topology", ""))
        except Exception as e:
            print(f"Error cargando JSON de circularización: {e}", file=sys.stderr)

    # Fusionar metadatos de rotación emitidos por ROTATE_ASSEMBLY
    if rotation_json_path and os.path.exists(rotation_json_path) and os.path.getsize(rotation_json_path) > 0:
        try:
            with open(rotation_json_path, 'r') as f:
                rot_data = json.load(f)
            circ_data.update(rot_data)
        except Exception as e:
            print(f"Error cargando JSON de rotación: {e}", file=sys.stderr)
            
    # Determinar tipo de ensamble
    assembly_type = "Molécula Única (Cromosoma Mitocondrial Consolidado)"
    if final_contigs > 1:
        assembly_type = "Múltiples Moléculas (Fallback por Gen - Fragmentado)"
    elif final_contigs == 0:
        assembly_type = "Ensamblaje Fallido o Vacío"
        
    # 2. Generar Reporte de Texto (TXT)
    with open(output_txt, 'w') as out:
        out.write("=================================================================\n")
        out.write(f"REPORTE CONSOLIDADO FINAL DEL PIPELINE DE MITOGENOMAS\n")
        out.write(f"Muestra: {sample_id}\n")
        out.write("=================================================================\n\n")
        
        out.write("1. METADATOS DE ARCHIVOS\n")
        out.write(f"  - FASTA Consenso Original:  {raw_fasta_path}\n")
        out.write(f"  - FASTA Ensamblaje Final:   {final_fasta_path}\n")
        out.write(f"  - Tipo de Ensamblaje:       {assembly_type}\n\n")
        
        out.write("2. MÉTRICAS DE LECTURAS Y FILTRADO MITOCONDRIAL (DIAMOND)\n")
        out.write(f"  - Total Lecturas Crudas:    {int(float(read_metrics.get('total_reads', 0))):,}\n")
        out.write(f"  - Total Bases Crudas:       {int(float(read_metrics.get('total_bases', 0))):,} bp\n")
        out.write(f"  - N50 Lecturas Crudas:      {int(float(read_metrics.get('n50_read_length', 0))):,} bp\n")
        raw_qual_val = read_metrics.get('mean_read_quality', 'NA')
        try:
            raw_qual_str = f"{float(raw_qual_val):.2f}"
        except (ValueError, TypeError):
            raw_qual_str = "NA (FASTA)"
        out.write(f"  - Calidad Media (Phred):    {raw_qual_str}\n")
        if comp_data:
            tot_r = comp_data.get('total_reads', {})
            tot_b = comp_data.get('total_bases', {})
            n50_r = comp_data.get('n50_read_length', {})
            out.write(f"  - Lecturas Filtradas (MT):  {safe_int(tot_r.get('filtered', 0)):,} (Retención: {tot_r.get('retention', '-')})\n")
            out.write(f"  - Bases Filtradas (MT):     {safe_int(tot_b.get('filtered', 0)):,} bp (Retención: {tot_b.get('retention', '-')})\n")
            out.write(f"  - N50 Lecturas Filtradas:   {safe_int(n50_r.get('filtered', 0)):,} bp\n")
        out.write("\n")
        
        out.write("3. CHEQUEO DE CIRCULARIZACIÓN Y RECORTE\n")
        is_circ = circ_data.get("circular", False)
        out.write(f"  - ¿Es circular?:            {'Sí' if is_circ else 'No'}\n")
        if is_circ:
            out.write(f"  - Método de detección:     Minimap2: {circ_data.get('overlap_detected', False)} | GFA: {circ_data.get('gfa_circular', False)} ({circ_data.get('gfa_reason', '')})\n")
            out.write(f"  - Solapamiento recortado:   {circ_data.get('trimmed_bases', 0)} pb\n")
            if circ_data.get("rotated", False):
                out.write(f"  - Rotación a gen diana:     Sí, rotado a '{circ_data.get('rotation_gene', 'COX1')}' (Posición: {circ_data.get('rotation_start_pos', 0)}, Hebra: {circ_data.get('rotation_strand', '+')})\n")
            else:
                out.write("  - Rotación a gen diana:     No realizada o fallida.\n")
        out.write("\n")
        
        out.write("4. MÉTRICAS DEL ENSAMBLAJE (ANTES VS DESPUÉS DE CORRECCIÓN/PULIDO)\n")
        out.write(f"  - Contigs Iniciales (Crudo): {raw_contigs}\n")
        out.write(f"  - Longitud Inicial (Crudo):  {raw_len:,} bp\n")
        out.write(f"  - GC Inicial (Crudo):        {raw_gc:.2f}%\n")
        out.write(f"  - Contigs Finales (Pulido):  {final_contigs}\n")
        out.write(f"  - Longitud Final (Pulido):   {final_len:,} bp\n")
        out.write(f"  - GC Final (Pulido):         {final_gc:.2f}%\n\n")
        
        out.write("5. MÉTRICAS DE VALIDACIÓN Y COBERTURA (MAPEO)\n")
        if molecules:
            # Tomar del primer contig
            m = molecules[0]
            mapped_cnt = int(float(m.get('mapped_reads', 0)))
            out.write(f"  - Lecturas Mapeadas:        {mapped_cnt:,}\n")
            mapped_n50_raw = m.get('mapped_reads_n50', m.get('mapped_n50', 0))
            try:
                mapped_n50_int = int(float(mapped_n50_raw))
                if mapped_n50_int > 0:
                    out.write(f"  - N50 Lecturas Mapeadas:    {mapped_n50_int:,} bp\n")
            except:
                pass
            out.write(f"  - Lecturas Totales:         {int(float(m.get('total_reads', 0))):,}\n")
            out.write(f"  - Tasa Global Mapeo:        {m.get('mapping_rate (%)', '0.00')}%\n")
            out.write("  - Desglose por contig en ensamble:\n")
            for mol in molecules:
                out.write(f"    * Molécula: {mol['molecule_id']} | Longitud: {mol['length']} bp | Profundidad Promedio: {float(mol['average_depth']):.2f}x\n")
        else:
            out.write("  - No hay datos de mapeo o cobertura disponibles.\n")
        out.write("\n")
        
        out.write("6. RESUMEN DE GENES MITOCONDRIALES (MITOS2 Y ANOTACIÓN DUAL)\n")
        out.write(f"  - Total Genes Anotados:     {gene_metrics['total_genes']}\n")
        out.write(f"  - Proteínas Codificantes:   {len(gene_metrics['found_pcgs'])}/13 (Anotadas por MITOS2)\n")
        out.write(f"  - RNAs Ribosomales (rRNAs): {len(gene_metrics['found_rrnas'])}/2\n")
        out.write(f"  - RNAs de Transferencia:    {gene_metrics['tRNAs_count']}\n")
        if gene_metrics['lost_pcgs']:
            out.write(f"  - [!] Genes No Anotados por MITOS2: {', '.join(sorted(gene_metrics['lost_pcgs']))}\n")
        else:
            out.write("  - [✓] Todos los 13 genes codificantes mitocondriales fueron recuperados por MITOS2.\n")
            
        if dual_data:
            dual_recovered = []
            for g in sorted(gene_metrics['lost_pcgs']):
                entry = dual_data.get(g)
                if not entry and g.startswith("NAD"):
                    entry = dual_data.get("ND" + g[3:])
                if entry and entry['mitofinder_len'] != "NOT_FOUND":
                    dual_recovered.append(f"{g} (recuperado por MitoFinder: {entry['mitofinder_len']} bp, {entry['status']})")
            if dual_recovered:
                out.write("  - [✓] RECUPERACIÓN COMPLEMENTARIA (Anotación DUAL):\n")
                for r in dual_recovered:
                    out.write(f"    * {r}\n")
        out.write("\n")
        
        out.write("7. CHEQUEO DE ORIENTACIÓN Y DIRECCIÓN DE GENES\n")
        out.write(read_file_content(gene_check_path))
        out.write("\n")
        
        out.write("8. COMPARACIÓN CONTRA MITOCONDRIAL DE REFERENCIA\n")
        out.write(read_file_content(ref_compare_path))
        out.write("\n")
        
        out.write("9. AUDITORÍA Y CURACIÓN DE HOMOPOLÍMEROS EN LECTURAS (BAM)\n")
        out.write("=================================================================\n")
        if hp_corrections:
            out.write(f"Total de genes con marcos de lectura corregidos: {len(hp_corrections)}\n")
            out.write("\n[!] AVISO METODOLÓGICO (EVIDENCIA DE LECTURAS ONT):\n")
            out.write("Se deja constancia de que los marcos de lectura de estos genes fueron corregidos por\n")
            out.write("existir evidencia directa de lecturas (BAM) que soportan la región homopolimérica y\n")
            out.write("eliminan los codones de parada prematuros provocados por la compresión homopolimérica de ONT.\n\n")
            out.write("Detalle de sitios curados:\n")
            for c in hp_corrections:
                gene = c.get('gene', 'CDS')
                pos = c.get('position_assembly', '-')
                motif = c.get('homopolymer_motif', '-')
                hp_len = c.get('homopolymer_length', '-')
                depth = c.get('read_depth_bam', '-')
                action = c.get('action', '-')
                base = c.get('base', '')
                stops_b = c.get('internal_stops_before', '-')
                stops_a = c.get('internal_stops_after', '-')
                prot_len = c.get('restored_protein_length_aa', '-')
                out.write(f"  - Gen {gene} (Locus {pos}): Homopolímero {motif} ({hp_len} pb) | "
                          f"Cobertura BAM: {depth}x | Acción: {action} {base} | "
                          f"Codones Stop: {stops_b} -> {stops_a} (Proteína restaurada: {prot_len} aa)\n")
        else:
            out.write("No se requirieron correcciones de homopolímeros en regiones CDS o no hubo evidencia suficiente.\n")
        out.write("\n")
        
    print(f"Reporte TXT consolidado final guardado en: {output_txt}")
    
    # 3. Generar Reporte PDF (Multipage con Gráficos e Imágenes)
    with PdfPages(output_pdf) as pdf:
        
        # ── PÁGINA 1: Tabla de Estadísticas y Métricas ──
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.axis('off')
        
        # Opción A: Jerarquía visual de dos líneas
        wrapped_sample = textwrap.fill(sample_id, width=45)
        fig.text(0.5, 0.965, "Reporte Consolidado Mitogenoma", ha='center', va='top',
                 fontsize=16, fontweight='bold', color='#1a365d')
        fig.text(0.5, 0.932, f"Muestra: {wrapped_sample}", ha='center', va='top',
                 fontsize=12, color='#4a5568')
        
        # Tabla estructurada (profundidad ponderada por longitud en ensambles multicontig)
        mapped_val = molecules[0].get('mapped_reads', '0') if molecules else '0'
        mapped_n50_val = molecules[0].get('mapped_reads_n50', molecules[0].get('mapped_n50', '0')) if molecules else '0'
        map_rate_val = molecules[0].get('mapping_rate (%)', '0.00') if molecules else '0.00'
        if molecules:
            try:
                tot_l = sum(float(m.get('length', 0)) for m in molecules)
                avg_depth_val = (
                    sum(float(m.get('length', 0)) * float(m.get('average_depth', 0)) for m in molecules) / tot_l
                    if tot_l > 0 else float(molecules[0].get('average_depth', 0))
                )
            except Exception:
                avg_depth_val = 0.0
        else:
            avg_depth_val = 0.0
        
        try:
            mapped_val_int = f"{int(float(mapped_val)):,}"
        except:
            mapped_val_int = mapped_val
            
        try:
            n50_num = int(float(mapped_n50_val))
            mapped_n50_str = f"{n50_num:,} bp" if n50_num > 0 else "NA"
        except:
            mapped_n50_str = "NA"
            
        circ_status_str = "No circular"
        if circ_data.get("circular", False):
            circ_status_str = f"Sí (Recorte: {circ_data.get('trimmed_bases', 0)} pb"
            if circ_data.get("rotated", False):
                circ_status_str += f", Rotado a {circ_data.get('rotation_gene', 'COX1')})"
            else:
                circ_status_str += ")"
                
        table_data = [
            ["Categoría", "Métrica / Parámetro", "Valor"],
            ["Estructura", "Tipo de Ensamblaje", assembly_type],
            ["Estructura", "Circularización", circ_status_str],
            ["Lecturas", "Total Lecturas Crudas", f"{int(float(read_metrics.get('total_reads', 0))):,}"],
            ["Lecturas", "Longitud N50 reads", f"{int(float(read_metrics.get('n50_read_length', 0))):,} bp"],
            ["Lecturas", "Calidad Media (Phred)", raw_qual_str]
        ]
        
        if comp_data:
            tot_r = comp_data.get('total_reads', {})
            tot_b = comp_data.get('total_bases', {})
            n50_r = comp_data.get('n50_read_length', {})
            table_data.extend([
                ["Filtrado MT", "Reads Retenidas (DIAMOND)", f"{safe_int(tot_r.get('filtered', 0)):,} ({tot_r.get('retention', '-')})"],
                ["Filtrado MT", "Bases Retenidas (DIAMOND)", f"{safe_int(tot_b.get('filtered', 0)):,} bp ({tot_b.get('retention', '-')})"],
                ["Filtrado MT", "N50 Reads Filtradas", f"{safe_int(n50_r.get('filtered', 0)):,} bp"]
            ])
            
        table_data.extend([
            ["Corrección", "Contigs Iniciales (Crudo)", f"{raw_contigs}"],
            ["Corrección", "Longitud Inicial (Crudo)", f"{raw_len:,} bp"],
            ["Corrección", "Contigs Finales (Pulido)", f"{final_contigs}"],
            ["Corrección", "Longitud Final (Pulido)", f"{final_len:,} bp"],
            ["Corrección", "GC Contenido Final", f"{final_gc:.2f}%"],
            ["Mapeo", "Lecturas Mapeadas a Ensamble", mapped_val_int],
            ["Mapeo", "N50 Lecturas Mapeadas", mapped_n50_str],
            ["Mapeo", "Tasa Global de Mapeo", f"{map_rate_val}%"],
            ["Mapeo", "Profundidad Promedio", f"{float(avg_depth_val):.2f}x"],
            ["Anotación", "Genes Totales Anotados", f"{gene_metrics['total_genes']}"],
            ["Anotación", "Proteínas Recuperadas (MITOS2)", f"{len(gene_metrics['found_pcgs'])}/13"],
            ["Anotación", "rRNAs Recuperados", f"{len(gene_metrics['found_rrnas'])}/2"],
            ["Anotación", "tRNAs Detectados", f"{gene_metrics['tRNAs_count']}"]
        ])
        
        if dual_data:
            exact_cnt = sum(1 for v in dual_data.values() if "Exact" in str(v.get("status", "")))
            table_data.append(["Anotación Dual", "Concordancia MITOS2/MitoFinder", f"{exact_cnt}/{len(dual_data)} elementos exactos"])
        
        if hp_corrections:
            table_data.append(["Curación", "Homopolímeros Curados (BAM)", f"{len(hp_corrections)} genes ({', '.join([c.get('gene', '') for c in hp_corrections])})"])
        
        table = ax.table(cellText=table_data, colWidths=[0.25, 0.45, 0.3], loc='center', cellLoc='left')
        table.auto_set_font_size(False)
        table.set_fontsize(8.5)
        table.scale(1.2, 1.45)
        
        # Estilizar
        for i in range(len(table_data)):
            for j in range(3):
                cell = table[(i, j)]
                if i == 0:
                    cell.set_text_props(weight='bold', color='white')
                    cell.set_facecolor('#2b6cb0')
                else:
                    if i % 2 == 0:
                        cell.set_facecolor('#f7fafc')
                    else:
                        cell.set_facecolor('#edf2f7')
                        
        ax.text(0.5, 0.05, f"Generado automáticamente por el Pipeline de Mitogenomas", ha='center', fontsize=8, color='gray')
        pdf.savefig(fig, dpi=300)
        plt.close()
        
        # ── PÁGINA 2: Visualización Genómica con gbdraw ──
        fig, ax = plt.subplots(figsize=(11, 8.5))
        ax.axis('off')
        fig.suptitle(f"Mapa del Genoma Mitocondrial Anotado - {sample_id}", fontsize=14, fontweight='bold', color='#1a365d')
        
        if os.path.exists(gbdraw_png_path):
            try:
                img = plt.imread(gbdraw_png_path)
                ax.set_position([0.02, 0.04, 0.96, 0.90])
                ax.imshow(img, interpolation='lanczos', resample=True)
            except Exception as e:
                ax.text(0.5, 0.5, f"Error cargando imagen de gbdraw:\n{e}", ha='center', va='center', color='red')
        else:
            ax.text(0.5, 0.5, "La visualización circular (gbdraw) no está disponible.", ha='center', va='center', color='orange')
            
        pdf.savefig(fig, dpi=300)
        plt.close()
        
        # ── PÁGINA 3: Histograma de Cobertura y Profundidad ──
        fig, ax = plt.subplots(figsize=(11, 8.5))
        fig.suptitle(f"Perfil de Profundidad de Secuenciación - {sample_id}", fontsize=16, fontweight='bold', color='#1a365d')
        
        if os.path.exists(depth_tsv_path) and os.path.getsize(depth_tsv_path) > 0:
            positions = []
            depths = []
            contig_boundaries = []
            try:
                offset = 0
                prev_chrom = None
                max_pos_in_chrom = 0
                with open(depth_tsv_path, 'r') as f:
                    for line in f:
                        parts = line.strip().split('\t')
                        if len(parts) >= 3:
                            chrom_d = parts[0]
                            pos_d = int(parts[1])
                            dep_d = float(parts[2])
                            if prev_chrom is not None and chrom_d != prev_chrom:
                                offset += max_pos_in_chrom
                                contig_boundaries.append(offset)
                                max_pos_in_chrom = 0
                            prev_chrom = chrom_d
                            if pos_d > max_pos_in_chrom:
                                max_pos_in_chrom = pos_d
                            positions.append(offset + pos_d)
                            depths.append(dep_d)

                # Graficar sin zigzag en ensambles multicontig
                ax.plot(positions, depths, color='#3182ce', linewidth=1.5, label='Profundidad por base')
                ax.fill_between(positions, depths, color='#3182ce', alpha=0.3)
                for b_pos in contig_boundaries:
                    ax.axvline(b_pos, color='#718096', linestyle=':', linewidth=1.0)
                ax.set_xlabel("Posición Acumulada en el Genoma (bp)" if contig_boundaries else "Posición en el Genoma (bp)")
                ax.set_ylabel("Profundidad de Lectura (x)")
                ax.grid(True, linestyle='--', alpha=0.5)
                mean_d = np.mean(depths) if depths else 0.0
                ax.axhline(mean_d, color='#e53e3e', linestyle='--', label=f'Promedio ({mean_d:.1f}x)')
                ax.legend()
            except Exception as e:
                ax.text(0.5, 0.5, f"Error graficando perfil de profundidad:\n{e}", ha='center', va='center', color='red')
        else:
            ax.text(0.5, 0.5, "Los datos de profundidad por base no están disponibles.", ha='center', va='center', color='orange')
            
        pdf.savefig(fig, dpi=300)
        plt.close()

        # ── PÁGINA 4: Reporte de Genes y Referencia (Texto en PDF) ──
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.axis('off')
        fig.suptitle(f"Chequeo de Consistencia y Comparación - {sample_id}", fontsize=14, fontweight='bold', color='#1a365d')
        
        # Leer textos
        g_check = read_file_content(gene_check_path)
        ref_comp = read_file_content(ref_compare_path)
        
        # Unir y recortar para que quepa en una página
        text_lines = []
        text_lines.append("ORIENTACIÓN Y DIRECCIÓN DE GENES:")
        for line in g_check.split('\n')[:18]:
            text_lines.append(f"  {line}")
        text_lines.append("\n" + "-"*50 + "\n")
        text_lines.append("COMPARACIÓN CONTRA REFERENCIA NCBI:")
        for line in ref_comp.split('\n')[:22]:
            text_lines.append(f"  {line}")
            
        full_text = "\n".join(text_lines)
        ax.text(0.05, 0.9, full_text, fontsize=8, family='monospace', va='top', ha='left')
        
        pdf.savefig(fig, dpi=300)
        plt.close()
        
    print(f"Reporte PDF de alta calidad guardado en: {output_pdf}")

if __name__ == '__main__':
    main()
