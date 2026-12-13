#!/usr/bin/env python3
"""
bin/filter_assembly_contigs.py
Filtrado inteligente de ensambles mitocondriales con soporte completo para genomas
unipartitos (canónicos) y multipartitos (minicírculos con 1 o pocos genes).

Incorpora evaluación multicriterio:
  - Topología circular confirmada (GFA self-loop, Minimap2 end overlap, GFA circular tags)
  - Presencia y diversidad de genes mitocondriales estándar (PCGs)
  - Porcentaje de identidad (pident) y significancia de hits DIAMOND
  - Profundidad de cobertura (dp de GFA o TSV externo)
  - Proximidad a longitudes canónicas

Genera:
  - FASTA filtrado (solo contigs mitocondriales seleccionados)
  - GFA filtrado (subgrafo con segmentos y enlaces de los contigs seleccionados)
  - TSV con el reporte detallado contig por contig (incluyendo cobertura, pident y score)
  - JSON con la topología del mitogenoma (unipartite vs multipartite, longitud total, genes)
"""

import sys
import os
import re
import json
import argparse
from collections import defaultdict

# Genes mitocondriales estándar (PCGs) — ordenados de alias más largo a más corto para evitar colisiones
STANDARD_PCGS = {
    "ND4L": ["ND4L", "NAD4L"],
    "COX3": ["COX3", "COIII", "CO3"],
    "COX2": ["COX2", "COII", "CO2"],
    "COX1": ["COX1", "COI", "CO1"],
    "ATP6": ["ATP6", "ATPASE6"],
    "ATP8": ["ATP8", "ATPASE8"],
    "CYTB": ["CYTB", "CYTOCHROMEB", "COB"],
    "ND1": ["ND1", "NAD1"],
    "ND2": ["ND2", "NAD2"],
    "ND3": ["ND3", "NAD3"],
    "ND4": ["ND4", "NAD4"],
    "ND5": ["ND5", "NAD5"],
    "ND6": ["ND6", "NAD6"],
}

EXACT_ALIAS_MAP = {}
for _std, _aliases in STANDARD_PCGS.items():
    for _a in _aliases:
        EXACT_ALIAS_MAP[_a] = _std
EXACT_ALIAS_MAP["A6"] = "ATP6"
EXACT_ALIAS_MAP["A8"] = "ATP8"


def normalize_gene_name(raw_name):
    if not raw_name:
        return None
    # 1. Coincidencia exacta por token separado por '_', '|', '-', ' ', '/'
    tokens = [t.upper() for t in re.split(r'[_\|\-\s/:;]+', str(raw_name).strip()) if t]
    for tok in tokens:
        if tok in EXACT_ALIAS_MAP:
            return EXACT_ALIAS_MAP[tok]
    # 2. Fallback con límites de palabra sobre el string original (alias más largos primero)
    upper_raw = str(raw_name).upper()
    for std_name, aliases in STANDARD_PCGS.items():
        for alias in aliases:
            if re.search(rf'(?<![A-Z0-9]){re.escape(alias)}(?![A-Z0-9])', upper_raw):
                return std_name
    return None

def normalize_id(seq_id):
    """
    Normaliza identificadores de contigs/nodos para permitir emparejar
    nombres alternativos generados por ensambladores (ej. 'contig_3' <-> 'edge_3' <-> 'segment_3').
    """
    if not seq_id:
        return ""
    clean = re.sub(r'^(?:contig_?|edge_?|segment_?|ctg_?|s_?(?=\d))', '', str(seq_id), flags=re.IGNORECASE)
    return clean.strip()

def parse_fasta(fasta_path):
    records = []
    if not fasta_path or not os.path.exists(fasta_path):
        return records
        
    current_id = None
    current_seq = []
    
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records.append({
                        "id": current_id,
                        "seq": "".join(current_seq),
                        "len": len("".join(current_seq))
                    })
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
                
    if current_id is not None:
        records.append({
            "id": current_id,
            "seq": "".join(current_seq),
            "len": len("".join(current_seq))
        })
    return records

def parse_minimap2_paf_circularity(paf_path, min_overlap=150):
    circular_contigs = {}
    circular_contigs_norm = {}
    if not paf_path or not os.path.exists(paf_path):
        return circular_contigs, circular_contigs_norm
        
    with open(paf_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 12:
                continue
            qname, qlen, qstart, qend, strand, tname, tlen, tstart, tend, nmatch, alnlen = parts[:11]
            qlen, qstart, qend, tlen, tstart, tend, nmatch, alnlen = map(
                int, [qlen, qstart, qend, tlen, tstart, tend, nmatch, alnlen]
            )
            
            if qname == tname and strand == "+" and alnlen > 0:
                # Geometría estricta extremo-contra-extremo opuesto (evita falsos positivos de la diagonal principal)
                is_start_overlap = (qstart < 500) and (qend < qlen - 500) and (tstart > 500) and (tend > tlen - 500)
                is_end_overlap = (tstart < 500) and (tend < tlen - 500) and (qstart > 500) and (qend > qlen - 500)
                identity = nmatch / float(alnlen)
                curr_overlap = abs(qend - qstart)
                if (is_start_overlap or is_end_overlap) and min_overlap <= curr_overlap < (0.5 * qlen) and identity >= 0.85:
                    ev = f"Minimap2 overlap ({curr_overlap} bp, id={identity*100:.1f}%)"
                    circular_contigs[qname] = ev
                    circular_contigs_norm[normalize_id(qname)] = ev
    return circular_contigs, circular_contigs_norm

def parse_gfa(gfa_path):
    segments = {}
    links = []
    headers = []
    others = []
    gfa_circular = {}
    gfa_circular_norm = {}
    gfa_depth = {}
    gfa_depth_norm = {}
    
    if not gfa_path or not os.path.exists(gfa_path):
        return headers, segments, links, others, gfa_circular, gfa_circular_norm, gfa_depth, gfa_depth_norm
        
    with open(gfa_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line_str = line.strip()
            if not line_str:
                continue
            parts = line_str.split("\t")
            tag = parts[0]
            
            if tag == "H":
                headers.append(line_str)
            elif tag == "S":
                seg_id = parts[1]
                seq = parts[2] if len(parts) > 2 else ""
                rest = parts[3:] if len(parts) > 3 else []
                segments[seg_id] = {
                    "seq": seq,
                    "tags": rest,
                    "raw": line_str
                }
                # Chequear tags de circularidad y profundidad
                for t in rest:
                    t_upper = t.upper()
                    # Parsear profundidad / cobertura (dp:f, cv:f, km:f, depth:f)
                    m_dp = re.match(r'^(?:dp|cv|km|depth):[fi]:([0-9.]+)', t, re.IGNORECASE)
                    if m_dp:
                        try:
                            val = float(m_dp.group(1))
                            gfa_depth[seg_id] = val
                            gfa_depth_norm[normalize_id(seg_id)] = val
                        except ValueError:
                            pass
                    
                    # Chequear tags de circularidad explícitos (excluyendo RC: y negaciones como circular=false / non_circular)
                    if t_upper.startswith("RC:") or "FALSE" in t_upper or "NON_CIRCULAR" in t_upper or "LINEAR" in t_upper:
                        continue
                    if t_upper in ("C:I:1", "TP:Z:CIRCULAR", "CIRCULAR=TRUE", "CIRCULAR:Z:TRUE", "CIRCULAR:I:1") or re.match(r'^.*CIRCULAR[=:](?:TRUE|1|YES)$', t_upper):
                        ev = f"GFA tag ({t})"
                        gfa_circular[seg_id] = ev
                        gfa_circular_norm[normalize_id(seg_id)] = ev
            elif tag == "L":
                from_seg = parts[1]
                from_ori = parts[2]
                to_seg = parts[3]
                to_ori = parts[4]
                overlap = parts[5] if len(parts) > 5 else "0M"
                rest = parts[6:] if len(parts) > 6 else []
                links.append({
                    "from": from_seg,
                    "from_ori": from_ori,
                    "to": to_seg,
                    "to_ori": to_ori,
                    "overlap": overlap,
                    "tags": rest,
                    "raw": line_str
                })
                # Self-loop directo con misma orientación (ej. edge_3+ -> edge_3+ o edge_3- -> edge_3-; excluye hairpins +/-)
                if from_seg == to_seg and from_ori == to_ori:
                    ev = f"GFA self-loop ({from_seg}{from_ori}->{to_seg}{to_ori})"
                    gfa_circular[from_seg] = ev
                    gfa_circular_norm[normalize_id(from_seg)] = ev
            else:
                others.append(line_str)
                
    return headers, segments, links, others, gfa_circular, gfa_circular_norm, gfa_depth, gfa_depth_norm

def parse_diamond_tsv(tsv_path):
    """
    Parsea salida blastx outfmt 6 contra base de proteínas mitocondriales.
    Formato: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
    Retorna:
      - contig_genes: contig_id -> set(genes_identificados)
      - contig_genes_norm: norm_id -> set(genes_identificados)
      - contig_avg_pident: contig_id -> float (promedio pident en genes mt)
      - contig_avg_pident_norm: norm_id -> float
    """
    contig_genes = defaultdict(set)
    contig_genes_norm = defaultdict(set)
    contig_pidents = defaultdict(list)
    contig_pidents_norm = defaultdict(list)
    
    if not tsv_path or not os.path.exists(tsv_path):
        return contig_genes, contig_genes_norm, {}, {}
        
    with open(tsv_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            qseqid = parts[0]
            sseqid = parts[1]
            pident = 0.0
            if len(parts) >= 3:
                try:
                    pident = float(parts[2])
                except ValueError:
                    pident = 0.0
            
            gene = normalize_gene_name(sseqid)
            if not gene:
                for field in sseqid.split("_"):
                    field_gene = normalize_gene_name(field)
                    if field_gene:
                        gene = field_gene
                        break
            if gene:
                contig_genes[qseqid].add(gene)
                contig_genes_norm[normalize_id(qseqid)].add(gene)
                if pident > 0:
                    contig_pidents[qseqid].append(pident)
                    contig_pidents_norm[normalize_id(qseqid)].append(pident)

    contig_avg_pident = {cid: sum(pids)/len(pids) for cid, pids in contig_pidents.items() if pids}
    contig_avg_pident_norm = {nid: sum(pids)/len(pids) for nid, pids in contig_pidents_norm.items() if pids}
    
    return contig_genes, contig_genes_norm, contig_avg_pident, contig_avg_pident_norm

def parse_diamond_read_counts(counts_tsv_path):
    """
    Parsea SAMPLE_diamond_gene_counts.tsv generado por ANALYZE_DIAMOND_HITS.
    Extrae la cantidad máxima de genes mitocondriales presentes en una sola lectura
    con sustento (num_reads >= 1).
    """
    if not counts_tsv_path or not os.path.exists(counts_tsv_path):
        return None
        
    max_genes = 0
    in_section2 = False
    
    with open(counts_tsv_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if "[SECCION 2:" in line.upper():
                in_section2 = True
                continue
            elif line.startswith("[") and in_section2:
                break
                
            if in_section2:
                parts = line.split("\t")
                if len(parts) >= 2:
                    try:
                        n_genes = int(parts[0])
                        n_reads = int(parts[1])
                        # Requerir soporte mínimo (>= 3 lecturas) para evitar falsos unipartitos por una sola lectura quimérica
                        if n_reads >= 3 and n_genes > max_genes:
                            max_genes = n_genes
                    except ValueError:
                        continue
                        
    return max_genes if max_genes > 0 else None

def compute_contig_score(c, coverage_weight=3.0, identity_weight=2.0, target_len=15000.0):
    """
    Calcula una puntuación ponderada para evaluar la probabilidad de que un contig
    sea el genoma mitocondrial canónico o prioritario.
    """
    circ_score = 50.0 if c["is_circular"] else 0.0
    gene_score = c["pcg_count"] * 10.0
    
    # Identidad: escala 0 a 100 -> puntuación base 0 a 10
    id_score = (c["pident"] / 10.0) * identity_weight
    
    # Cobertura: escala amortiguada para evitar que saturaciones dominen
    cov_val = max(c["coverage"], 0.0)
    cov_score = (min(cov_val, 1000.0) / 50.0) * coverage_weight
    
    # Desviación de longitud frente al objetivo canónico (~15 kb)
    len_kb_diff = abs(c["len"] - target_len) / 1000.0
    len_penalty = min(len_kb_diff * 1.5, 20.0)
    
    total = circ_score + gene_score + id_score + cov_score - len_penalty
    return round(total, 2)

def main():
    parser = argparse.ArgumentParser(description="Filtrado multipartito-aware y multicriterio de ensambles mitocondriales.")
    parser.add_argument("--fasta", required=True, help="FASTA crudo del ensamble")
    parser.add_argument("--gfa", help="GFA crudo del ensamble")
    parser.add_argument("--paf", help="PAF de auto-alineación Minimap2")
    parser.add_argument("--diamond-tsv", help="TSV outfmt6 de DIAMOND blastx contra proteínas mt")
    parser.add_argument("--diamond-read-counts", help="TSV con conteo de genes por lectura (SAMPLE_diamond_gene_counts.tsv)")
    parser.add_argument("--coverage-tsv", help="TSV opcional con cobertura por contig (contig_id\tcoverage)")
    parser.add_argument("--coverage-weight", type=float, default=3.0, help="Peso del factor cobertura en la puntuación (default: 3.0)")
    parser.add_argument("--identity-weight", type=float, default=2.0, help="Peso del factor percent identity en la puntuación (default: 2.0)")
    parser.add_argument("--target-len", type=float, default=15000.0, help="Longitud canónica esperada en pb (default: 15000.0)")
    parser.add_argument("--min-circle-len", type=int, default=800, help="Tamaño mínimo para minicírculo (default: 800 bp)")
    parser.add_argument("--min-genes-linear", type=int, default=1, help="Mínimo de genes para retener contigs lineales (default: 1)")
    parser.add_argument("--mode", default="auto", choices=["auto", "unipartite", "multipartite", "circular_only", "diamond_genes", "all"],
                        help="Modo de filtrado: auto, unipartite, multipartite, circular_only, diamond_genes, all (default: auto)")
    parser.add_argument("--out-fasta", required=True, help="Archivo FASTA filtrado de salida")
    parser.add_argument("--out-gfa", required=True, help="Archivo GFA filtrado de salida")
    parser.add_argument("--out-tsv", required=True, help="Reporte TSV de contigs")
    parser.add_argument("--out-json", required=True, help="Reporte JSON de topología")
    args = parser.parse_args()

    # 1. Leer FASTA
    records = parse_fasta(args.fasta)
    if not records:
        print(f"ADVERTENCIA: Archivo FASTA '{args.fasta}' vacío o sin contigs.")
        open(args.out_fasta, "w").close()
        open(args.out_gfa, "w").close()
        with open(args.out_tsv, "w") as f:
            f.write("contig_id\tlength\tcoverage\tavg_pident\tis_circular\tcircularity_evidence\tpcg_count\tpcg_genes\tscore\tdecision\treason\n")
        with open(args.out_json, "w") as f:
            json.dump({"topology": "empty", "total_contigs_kept": 0, "total_length_bp": 0, "contigs": []}, f, indent=2)
        return

    # 2. Leer Circularidad PAF y GFA (con soporte para ID exacto y normalizado)
    paf_circ, paf_circ_norm = parse_minimap2_paf_circularity(args.paf)
    headers, gfa_segments, gfa_links, gfa_others, gfa_circ, gfa_circ_norm, gfa_depth, gfa_depth_norm = parse_gfa(args.gfa)
    
    # 3. Leer Hits e Identidad de DIAMOND sobre el ensamble
    contig_genes, contig_genes_norm, contig_avg_pident, contig_avg_pident_norm = parse_diamond_tsv(args.diamond_tsv)

    # 3b. Leer cobertura externa si está presente
    ext_coverage = {}
    if args.coverage_tsv and os.path.exists(args.coverage_tsv):
        with open(args.coverage_tsv, "r", encoding="utf-8", errors="replace") as f_cov:
            for line in f_cov:
                parts = line.strip().split("\t")
                if len(parts) >= 2:
                    try:
                        ext_coverage[parts[0]] = float(parts[1])
                    except ValueError:
                        pass

    # 4. Inferencia empírica de arquitectura mediante lecturas de DIAMOND
    max_genes_in_read = parse_diamond_read_counts(args.diamond_read_counts)
    inferred_architecture = "unknown"
    if max_genes_in_read is not None:
        if max_genes_in_read >= 3:
            inferred_architecture = "unipartite"
        elif max_genes_in_read in [1, 2]:
            inferred_architecture = "multipartite"

    print(f"[FILTER_ASSEMBLY] Máximo de genes mitocondriales continuos en una sola lectura: {max_genes_in_read}")
    print(f"[FILTER_ASSEMBLY] Arquitectura empírica inferida por DIAMOND: {inferred_architecture.upper()}")

    # 5. Clasificar cada contig
    contigs_data = []
    for rec in records:
        c_id = rec["id"]
        c_len = rec["len"]
        norm_id = normalize_id(c_id)
        
        # Evidencia de circularidad (coincidencia directa o por ID normalizado)
        circ_ev = []
        if c_id in paf_circ:
            circ_ev.append(paf_circ[c_id])
        elif norm_id in paf_circ_norm:
            circ_ev.append(paf_circ_norm[norm_id])
            
        if c_id in gfa_circ:
            circ_ev.append(gfa_circ[c_id])
        elif norm_id in gfa_circ_norm:
            circ_ev.append(gfa_circ_norm[norm_id])
            
        is_circ = len(circ_ev) > 0
        evidence_str = "; ".join(circ_ev) if is_circ else "None"
        
        # Genes mitocondriales identificados
        genes = set(contig_genes.get(c_id, set()))
        if not genes and norm_id in contig_genes_norm:
            genes = set(contig_genes_norm[norm_id])
        sorted_genes = sorted(list(genes))
        pcg_count = len(sorted_genes)
        
        # Porcentaje de identidad promedio
        pident = contig_avg_pident.get(c_id, contig_avg_pident_norm.get(norm_id, 0.0))

        # Cobertura (TSV externo > GFA tag dp/cv/km > 0.0)
        cov = ext_coverage.get(c_id, ext_coverage.get(norm_id, gfa_depth.get(c_id, gfa_depth_norm.get(norm_id, 0.0))))

        item = {
            "id": c_id,
            "norm_id": norm_id,
            "len": c_len,
            "seq": rec["seq"],
            "coverage": cov,
            "pident": pident,
            "is_circular": is_circ,
            "evidence": evidence_str,
            "genes": sorted_genes,
            "pcg_count": pcg_count,
            "score": 0.0,
            "decision": "DISCARDED",
            "reason": ""
        }
        item["score"] = compute_contig_score(item, coverage_weight=args.coverage_weight, identity_weight=args.identity_weight, target_len=args.target_len)
        contigs_data.append(item)

    # 6. Algoritmo Inteligente de Selección
    kept_contigs = set()
    kept_contigs_norm = set()
    
    all_circular_contigs = [c for c in contigs_data if c["is_circular"]]
    
    # Determinar modo efectivo
    effective_mode = args.mode
    if effective_mode == "auto":
        if inferred_architecture == "unipartite":
            effective_mode = "unipartite"
        elif inferred_architecture == "multipartite":
            effective_mode = "multipartite"

    print(f"[FILTER_ASSEMBLY] Modo de filtrado efectivo: {effective_mode.upper()}")

    if effective_mode == "all":
        for c in contigs_data:
            c["decision"] = "KEPT"
            c["reason"] = "Modo 'all' activado (sin filtrado)"
            kept_contigs.add(c["id"])
            kept_contigs_norm.add(c["norm_id"])

    elif effective_mode == "diamond_genes":
        for c in contigs_data:
            if c["pcg_count"] >= args.min_genes_linear:
                c["decision"] = "KEPT"
                c["reason"] = f"Retenido por genes DIAMOND ({c['pcg_count']} genes: {','.join(c['genes'])}, cov={c['coverage']:.1f}x, id={c['pident']:.1f}%)"
                kept_contigs.add(c["id"])
                kept_contigs_norm.add(c["norm_id"])
            else:
                c["reason"] = f"Descartado en modo diamond_genes ({c['pcg_count']} < {args.min_genes_linear} PCGs)"

    elif effective_mode == "circular_only":
        for c in contigs_data:
            if c["is_circular"]:
                if c["len"] >= args.min_circle_len:
                    c["decision"] = "KEPT"
                    c["reason"] = f"Circular confirmado ({c['evidence']}, cov={c['coverage']:.1f}x, id={c['pident']:.1f}%)"
                    kept_contigs.add(c["id"])
                    kept_contigs_norm.add(c["norm_id"])
                else:
                    c["reason"] = f"Circular menor al mínimo ({c['len']} < {args.min_circle_len} bp)"
            else:
                c["reason"] = "Lineal descartado (modo circular_only)"

    elif effective_mode == "unipartite":
        # En genoma unipartito DEBE existir 1 único cromosoma mitocondrial canónico.
        # Prioridad 1: Círculo con genes mitocondriales con mayor puntuación multicriterio
        circ_with_pcgs = [c for c in all_circular_contigs if c["pcg_count"] >= 1 and c["len"] >= args.min_circle_len]
        
        if circ_with_pcgs:
            # Seleccionar el círculo con la puntuación compuesta más alta
            best = max(circ_with_pcgs, key=lambda x: (x["score"], x["pcg_count"], x["pident"]))
            best["decision"] = "KEPT"
            best["reason"] = (f"Genoma unipartito: círculo canónico seleccionado "
                              f"(score={best['score']}, {best['pcg_count']} genes: {','.join(best['genes'])}, "
                              f"{best['len']} pb, cov={best['coverage']:.1f}x, id={best['pident']:.1f}%, {best['evidence']})")
            kept_contigs.add(best["id"])
            kept_contigs_norm.add(best["norm_id"])
            
            for c in contigs_data:
                if c["id"] != best["id"]:
                    if not c["is_circular"]:
                        c["reason"] = f"Descartado: contig lineal nuclear/fragmento en genoma unipartito ({c['pcg_count']} genes, {c['len']} pb, cov={c['coverage']:.1f}x)"
                    else:
                        c["reason"] = f"Descartado: círculo secundario/menor score ({c['score']} vs {best['score']}, {c['pcg_count']} genes, {c['len']} pb)"
        else:
            # Si no hay círculo con PCGs, evaluar contigs lineales con genes mitocondriales
            linear_with_pcgs = [c for c in contigs_data if c["pcg_count"] >= args.min_genes_linear]
            if linear_with_pcgs:
                best = max(linear_with_pcgs, key=lambda x: (x["score"], x["pcg_count"], x["pident"]))
                best["decision"] = "KEPT"
                best["reason"] = (f"Genoma unipartito lineal: mejor candidato seleccionado "
                                  f"(score={best['score']}, {best['pcg_count']} genes, {best['len']} pb, cov={best['coverage']:.1f}x, id={best['pident']:.1f}%)")
                kept_contigs.add(best["id"])
                kept_contigs_norm.add(best["norm_id"])
                for c in contigs_data:
                    if c["id"] != best["id"]:
                        c["reason"] = f"Descartado: contig redundante en genoma unipartito ({c['pcg_count']} genes, {c['len']} pb, cov={c['coverage']:.1f}x)"
            else:
                # Fallback al contig con mejor puntuación general
                longest = max(contigs_data, key=lambda x: (x["score"], x["len"]))
                longest["decision"] = "KEPT"
                longest["reason"] = f"Fallback al mejor candidato disponible ({longest['len']} pb, sin genes confirmados)"
                kept_contigs.add(longest["id"])
                kept_contigs_norm.add(longest["norm_id"])

    elif effective_mode == "multipartite" or effective_mode == "auto":
        # Modo Multipartito / Auto general: soporta múltiples minicírculos independientes
        if all_circular_contigs:
            for c in all_circular_contigs:
                if c["pcg_count"] >= 1 and c["len"] >= args.min_circle_len:
                    c["decision"] = "KEPT"
                    c["reason"] = f"Círculo mitocondrial ({c['pcg_count']} genes: {','.join(c['genes'])}, cov={c['coverage']:.1f}x, id={c['pident']:.1f}%)"
                    kept_contigs.add(c["id"])
                    kept_contigs_norm.add(c["norm_id"])
                elif c["pcg_count"] == 0 and c["len"] >= args.min_circle_len:
                    # Minicírculo candidato por topología circular (ej. rRNA/tRNA-only, incluso si el GFA no trae tags dp:)
                    has_any_cov_info = any(x["coverage"] > 0 for x in contigs_data)
                    if c["coverage"] > 0 or not has_any_cov_info:
                        c["decision"] = "KEPT"
                        c["reason"] = f"Minicírculo candidato por topología circular ({c['len']} bp, cov={c['coverage']:.1f}x, sin PCGs)"
                        kept_contigs.add(c["id"])
                        kept_contigs_norm.add(c["norm_id"])
                    else:
                        c["reason"] = f"Círculo descartado por cobertura 0x y ausencia de genes"
                else:
                    c["reason"] = f"Circular menor al mínimo ({c['len']} < {args.min_circle_len} bp)"

            # Rescatar contigs lineales solo si aportan genes no presentes en ningún círculo
            genes_in_kept_circles = set()
            for c in contigs_data:
                if c["id"] in kept_contigs:
                    genes_in_kept_circles.update(c["genes"])

            for c in contigs_data:
                if not c["is_circular"] and c["pcg_count"] >= args.min_genes_linear:
                    missing_genes = set(c["genes"]) - genes_in_kept_circles
                    if missing_genes:
                        c["decision"] = "KEPT"
                        c["reason"] = f"Lineal rescatado: aporta genes faltantes ({','.join(missing_genes)}, cov={c['coverage']:.1f}x, id={c['pident']:.1f}%)"
                        kept_contigs.add(c["id"])
                        kept_contigs_norm.add(c["norm_id"])
                    else:
                        c["reason"] = "Lineal descartado: genes ya cubiertos en círculos"
                elif not c["is_circular"]:
                    c["reason"] = "Lineal descartado (sin genes mitocondriales)"
        else:
            # Caso donde ningún contig circularizó
            max_genes = max((c["pcg_count"] for c in contigs_data), default=0)
            if max_genes >= args.min_genes_linear:
                for c in contigs_data:
                    if c["pcg_count"] >= args.min_genes_linear:
                        c["decision"] = "KEPT"
                        c["reason"] = f"Lineal mitocondrial ({c['pcg_count']} genes: {','.join(c['genes'])}, cov={c['coverage']:.1f}x, id={c['pident']:.1f}%)"
                        kept_contigs.add(c["id"])
                        kept_contigs_norm.add(c["norm_id"])
                    else:
                        c["reason"] = f"Lineal sin genes mitocondriales ({c['pcg_count']} genes)"
            else:
                longest = max(contigs_data, key=lambda x: (x["score"], x["len"]))
                longest["decision"] = "KEPT"
                longest["reason"] = f"Fallback al mejor candidato disponible ({longest['len']} pb, sin genes confirmados)"
                kept_contigs.add(longest["id"])
                kept_contigs_norm.add(longest["norm_id"])

    # Seguridad: evitar salida vacía tomando el mejor contig
    if not kept_contigs and contigs_data:
        best_contig = max(contigs_data, key=lambda x: (x["is_circular"], x["score"], x["pcg_count"], x["len"]))
        best_contig["decision"] = "KEPT"
        best_contig["reason"] = f"Fallback seguro al mejor candidato disponible (score={best_contig['score']})"
        kept_contigs.add(best_contig["id"])
        kept_contigs_norm.add(best_contig["norm_id"])

    # 7. Escribir FASTA Filtrado
    with open(args.out_fasta, "w", encoding="utf-8") as f_fa:
        for c in contigs_data:
            if c["id"] in kept_contigs:
                circ_tag = "circular=true" if c["is_circular"] else "circular=false"
                genes_tag = f"genes={','.join(c['genes']) if c['genes'] else 'none'}"
                cov_tag = f"coverage={c['coverage']:.1f}"
                id_tag = f"pident={c['pident']:.1f}"
                f_fa.write(f">{c['id']} length={c['len']} {circ_tag} {cov_tag} {id_tag} {genes_tag}\n")
                seq = c["seq"]
                for i in range(0, len(seq), 80):
                    f_fa.write(seq[i:i+80] + "\n")

    # 8. Escribir GFA Filtrado (reconociendo IDs normalizados ej. edge_3 <-> contig_3)
    with open(args.out_gfa, "w", encoding="utf-8") as f_gfa:
        for h in headers:
            f_gfa.write(h + "\n")
        # Segmentos conservados
        for seg_id, seg_info in gfa_segments.items():
            seg_norm = normalize_id(seg_id)
            if seg_id in kept_contigs or seg_norm in kept_contigs_norm:
                f_gfa.write(seg_info["raw"] + "\n")
        # Enlaces conservados
        for link in gfa_links:
            from_norm = normalize_id(link["from"])
            to_norm = normalize_id(link["to"])
            if (link["from"] in kept_contigs or from_norm in kept_contigs_norm) and \
               (link["to"] in kept_contigs or to_norm in kept_contigs_norm):
                f_gfa.write(link["raw"] + "\n")

    # 9. Escribir Reporte TSV
    with open(args.out_tsv, "w", encoding="utf-8") as f_tsv:
        f_tsv.write("contig_id\tlength\tcoverage\tavg_pident\tis_circular\tcircularity_evidence\tpcg_count\tpcg_genes\tscore\tdecision\treason\n")
        for c in contigs_data:
            genes_str = ",".join(c["genes"]) if c["genes"] else "none"
            f_tsv.write(f"{c['id']}\t{c['len']}\t{c['coverage']:.1f}\t{c['pident']:.1f}\t{c['is_circular']}\t{c['evidence']}\t{c['pcg_count']}\t{genes_str}\t{c['score']}\t{c['decision']}\t{c['reason']}\n")

    # 10. Escribir JSON de Topología
    kept_list = [c for c in contigs_data if c["id"] in kept_contigs]
    total_len = sum(c["len"] for c in kept_list)
    all_circ = all(c["is_circular"] for c in kept_list) if kept_list else False
    all_genes = sorted(list(set(g for c in kept_list for g in c["genes"])))
    
    if len(kept_list) == 1 and all_circ:
        topo = "unipartite_circular"
    elif len(kept_list) > 1 and all_circ:
        topo = "multipartite_circular"
    elif len(kept_list) > 1:
        topo = "multipartite_mixed"
    elif len(kept_list) == 1 and not all_circ:
        topo = "unipartite_linear"
    else:
        topo = "none"

    topology_data = {
        "topology": topo,
        "mode": effective_mode,
        "inferred_architecture": inferred_architecture,
        "max_genes_in_read": max_genes_in_read,
        "total_contigs_raw": len(contigs_data),
        "total_contigs_kept": len(kept_list),
        "total_length_bp": total_len,
        "all_circular": all_circ,
        "unique_pcgs_covered": all_genes,
        "pcg_count_total": len(all_genes),
        "contigs": [
            {
                "id": c["id"],
                "length": c["len"],
                "coverage": c["coverage"],
                "avg_pident": c["pident"],
                "circular": c["is_circular"],
                "evidence": c["evidence"],
                "pcg_count": c["pcg_count"],
                "score": c["score"],
                "genes": c["genes"]
            }
            for c in kept_list
        ]
    }
    
    with open(args.out_json, "w", encoding="utf-8") as f_json:
        json.dump(topology_data, f_json, indent=2)

    print(f"[FILTER_ASSEMBLY] Completado exitosamente:")
    print(f"  - Contigs crudos: {len(contigs_data)} | Conservados: {len(kept_list)}")
    print(f"  - Topología clasificada: {topo.upper()}")
    print(f"  - Longitud total seleccionada: {total_len} pb")
    print(f"  - Genes mitocondriales recuperados: {len(all_genes)} ({', '.join(all_genes) if all_genes else 'ninguno'})")

if __name__ == '__main__':
    main()