#!/usr/bin/env python3
import sys
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp')
import textwrap
from collections import defaultdict, Counter
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# Lista canónica de genes codificantes de proteínas mitocondriales (PCGs)
PCG_ORDER = [
    'ATP6', 'ATP8',
    'COX1', 'COX2', 'COX3',
    'CYTB',
    'ND1', 'ND2', 'ND3', 'ND4', 'ND4L', 'ND5', 'ND6'
]

ALIAS_MAP = {
    'CO1': 'COX1', 'CO2': 'COX2', 'CO3': 'COX3',
    'COI': 'COX1', 'COII': 'COX2', 'COIII': 'COX3',
    'COB': 'CYTB',
    'AT6': 'ATP6', 'AT8': 'ATP8',
    'NAD1': 'ND1', 'NAD2': 'ND2', 'NAD3': 'ND3',
    'NAD4': 'ND4', 'NAD4L': 'ND4L', 'NAD5': 'ND5', 'NAD6': 'ND6'
}

def extract_pcg_gene(sseqid):
    """
    Extrae el gen de sseqid con formato 'GEN_genero_especie'.
    Normaliza sinónimos (COB->CYTB, NAD#->ND#) y filtra solo genes de proteínas.
    """
    raw_gen = sseqid.strip().split('_')[0].upper().replace('-', '')
    norm_gen = ALIAS_MAP.get(raw_gen, raw_gen)
    if norm_gen in PCG_ORDER:
        return norm_gen
    return None

def parse_diamond_outfmt6(hits_file):
    pidents = []
    read_pcgs = defaultdict(set)
    total_alignments = 0
    
    if not os.path.exists(hits_file) or os.path.getsize(hits_file) == 0:
        return pidents, read_pcgs, total_alignments
        
    with open(hits_file, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 5:
                continue
            total_alignments += 1
            qseqid = parts[0]
            sseqid = parts[1]
            try:
                pident = float(parts[4])
                pidents.append(pident)
            except ValueError:
                pass
                
            gene = extract_pcg_gene(sseqid)
            if gene:
                read_pcgs[qseqid].add(gene)
                
    return pidents, read_pcgs, total_alignments

def plot_pident_boxplot(pidents, out_prefix, sample_name, total_hits):
    fig, ax = plt.subplots(figsize=(8, 6))
    
    if not pidents:
        ax.text(0.5, 0.5, "Sin alineamientos DIAMOND disponibles", ha='center', va='center', fontsize=12, color='gray')
        ax.axis('off')
    else:
        p_arr = np.array(pidents)
        q1 = np.percentile(p_arr, 25)
        median = np.median(p_arr)
        q3 = np.percentile(p_arr, 75)
        mean_val = np.mean(p_arr)
        
        bp = ax.boxplot(p_arr, patch_artist=True, widths=0.4,
                        boxprops=dict(facecolor='#63b3ed', color='#2b6cb0', linewidth=1.5),
                        medianprops=dict(color='#c53030', linewidth=2.0),
                        whiskerprops=dict(color='#2b6cb0', linewidth=1.5),
                        capprops=dict(color='#2b6cb0', linewidth=1.5),
                        flierprops=dict(marker='o', markerfacecolor='#e2e8f0', markeredgecolor='#a0aec0', markersize=3, alpha=0.5))
        
        wrapped_sample = textwrap.fill(sample_name, width=45)
        ax.set_title(f"Distribución de Identidad de Alineamientos (pident)\nMuestra: {wrapped_sample}",
                     fontsize=13, fontweight='bold', color='#1a365d')
        ax.set_ylabel("Porcentaje de Identidad (% pident)", fontsize=11, fontweight='bold')
        ax.set_xticks([1])
        ax.set_xticklabels([f"Todos los hits de DIAMOND\n(N = {len(pidents):,} alineamientos)"], fontsize=10)
        ax.grid(True, linestyle='--', alpha=0.5, axis='y')
        ax.set_ylim(max(0, np.min(p_arr) - 5), min(105, np.max(p_arr) + 5))
        
        info_text = (
            f"Métricas de pident:\n"
            f"  • Total hits: {len(pidents):,}\n"
            f"  • Media: {mean_val:.2f}%\n"
            f"  • Mediana: {median:.2f}%\n"
            f"  • Q1 - Q3: {q1:.2f}% - {q3:.2f}%\n"
            f"  • Mín - Máx: {np.min(p_arr):.2f}% - {np.max(p_arr):.2f}%"
        )
        ax.text(0.98, 0.05, info_text, transform=ax.transAxes, fontsize=10,
                verticalalignment='bottom', horizontalalignment='right',
                bbox=dict(boxstyle='round,pad=0.5', facecolor='#f7fafc', edgecolor='#cbd5e0'))

    plt.tight_layout()
    plt.savefig(f"{out_prefix}_diamond_pident_boxplot.png", dpi=300)
    plt.savefig(f"{out_prefix}_diamond_pident_boxplot.pdf")
    plt.close()
    print(f"Boxplot guardado en: {out_prefix}_diamond_pident_boxplot.png/.pdf")

def plot_upset(read_pcgs, out_prefix, sample_name, max_combos=25):
    """
    Genera un UpSet Plot nativo en Matplotlib ordenado primero por
    cantidad de genes (mayoría/todos los genes primero, luego menor cantidad).
    """
    combo_counts = Counter()
    gene_totals = Counter()
    reads_per_gene_count = Counter()
    
    for qseqid, genes in read_pcgs.items():
        if not genes:
            continue
        sorted_genes = tuple(sorted(list(genes), key=lambda g: PCG_ORDER.index(g) if g in PCG_ORDER else 99))
        combo_counts[sorted_genes] += 1
        reads_per_gene_count[len(genes)] += 1
        for g in genes:
            gene_totals[g] += 1
            
    fig = plt.figure(figsize=(13, 8.5))
    
    if not combo_counts:
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, "Sin lecturas con genes mitocondriales identificados", ha='center', va='center', fontsize=14, color='gray')
        ax.axis('off')
        plt.savefig(f"{out_prefix}_diamond_genes_upset.png", dpi=300)
        plt.savefig(f"{out_prefix}_diamond_genes_upset.pdf")
        plt.close()
        return combo_counts, reads_per_gene_count
        
    # Ordenar combinaciones por frecuencia descendente (estándar canónico UpSet para visibilizar combinaciones más abundantes)
    sorted_combos = sorted(combo_counts.keys(), key=lambda c: (-combo_counts[c], -len(c)))
    
    # Limitar para legibilidad si hay demasiadas combinaciones
    displayed_combos = sorted_combos[:max_combos]
    combo_values = [combo_counts[c] for c in displayed_combos]
    
    # Genes presentes en las combinaciones mostradas (respetando orden estándar)
    present_genes = [g for g in PCG_ORDER if any(g in c for c in displayed_combos)]
    if not present_genes:
        present_genes = sorted(list(set(g for c in displayed_combos for g in c)))
        
    n_combos = len(displayed_combos)
    n_genes = len(present_genes)
    
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.5, 5], height_ratios=[3, 2.5], hspace=0.10, wspace=0.08,
                           top=0.88, bottom=0.10, left=0.08, right=0.96)
    
    wrapped_sample = textwrap.fill(sample_name, width=50)
    fig.text(0.5, 0.965, "Intersección de Genes Mitocondriales por Lectura (UpSet Plot)", ha='center', va='top',
             fontsize=15, fontweight='bold', color='#1a365d')
    fig.text(0.5, 0.932, f"Muestra: {wrapped_sample}", ha='center', va='top',
             fontsize=12, color='#4a5568')
    
    # ── 1. Panel Superior Derecho: Barras de intersección ──
    ax_top = fig.add_subplot(gs[0, 1])
    bars = ax_top.bar(range(n_combos), combo_values, color='#3182ce', edgecolor='black', linewidth=0.8, width=0.65)
    ax_top.set_ylabel("N° de Lecturas", fontsize=11, fontweight='bold')
    ax_top.set_xlim(-0.5, n_combos - 0.5)
    ax_top.set_xticks([])
    ax_top.grid(True, linestyle='--', alpha=0.4, axis='y')
    
    # Anotar valores sobre las barras
    max_v = max(combo_values) if combo_values else 1
    for bar in bars:
        h = bar.get_height()
        ax_top.text(bar.get_x() + bar.get_width() / 2.0, h + max_v * 0.015, f"{int(h):,}",
                    ha='center', va='bottom', fontsize=8, rotation=0 if n_combos <= 15 else 45)
    ax_top.set_ylim(0, max_v * 1.15)
    
    # ── 2. Panel Superior Izquierdo: Resumen de genes por read ──
    ax_pie = fig.add_subplot(gs[0, 0])
    ax_pie.axis('off')
    
    total_reads_with_pcg = len(read_pcgs)
    reads_multi = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 2)
    pct_multi = (reads_multi / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0
    reads_full = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 10)
    pct_full = (reads_full / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0
    reads_single = reads_per_gene_count.get(1, 0)
    pct_single = (reads_single / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0

    summary_lines = [
        f"Total lecturas con PCGs: {total_reads_with_pcg:,}",
        f" • Multi-gen (>=2): {reads_multi:,} ({pct_multi:.1f}%)",
        f" • Mitogenoma (>=10): {reads_full:,} ({pct_full:.1f}%)",
        f" • Gen único (NUMTs): {reads_single:,} ({pct_single:.1f}%)",
        "",
        f"Combinaciones distintas: {len(combo_counts):,}",
        "",
        "Desglose Genes/Lectura:"
    ]
    for k in sorted(reads_per_gene_count.keys(), reverse=True):
        cnt = reads_per_gene_count[k]
        pct = (cnt / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0
        summary_lines.append(f"  {k:2d} gen{'es' if k > 1 else '  '}: {cnt:,} ({pct:.1f}%)")
        
    ax_pie.text(0.05, 0.98, "\n".join(summary_lines), transform=ax_pie.transAxes,
                fontsize=9.5, verticalalignment='top', family='monospace',
                bbox=dict(boxstyle='round,pad=0.5', facecolor='#edf2f7', edgecolor='#cbd5e0'))
    
    # ── 3. Panel Inferior Izquierdo: Barras horizontales de total por gen ──
    ax_left = fig.add_subplot(gs[1, 0])
    gene_counts_ordered = [gene_totals[g] for g in present_genes]
    y_pos = np.arange(n_genes)
    ax_left.barh(y_pos, gene_counts_ordered, color='#4a5568', edgecolor='black', height=0.6)
    ax_left.set_yticks(y_pos)
    ax_left.set_yticklabels(present_genes, fontsize=10, fontweight='bold')
    ax_left.invert_xaxis()
    ax_left.invert_yaxis()
    ax_left.set_xlabel("Total reads con gen", fontsize=9, fontweight='bold')
    ax_left.grid(True, linestyle='--', alpha=0.4, axis='x')
    
    # ── 4. Panel Inferior Derecho: Matriz de puntos y conexiones ──
    ax_matrix = fig.add_subplot(gs[1, 1], sharex=ax_top)
    ax_matrix.set_xlim(-0.5, n_combos - 0.5)
    ax_matrix.set_ylim(n_genes - 0.5, -0.5)
    ax_matrix.set_yticks([])
    
    # Dibujar fondo alternado para las filas
    for i in range(n_genes):
        if i % 2 == 0:
            ax_matrix.axhspan(i - 0.5, i + 0.5, color='#f7fafc', zorder=0)
            
    # Dibujar puntos y líneas verticales
    for col_idx, combo in enumerate(displayed_combos):
        active_row_indices = [present_genes.index(g) for g in combo if g in present_genes]
        
        # Puntos inactivos (grises claros)
        for r_idx in range(n_genes):
            ax_matrix.plot(col_idx, r_idx, marker='o', color='#e2e8f0', markersize=9, zorder=2)
            
        # Línea vertical conectora
        if len(active_row_indices) > 1:
            ax_matrix.plot([col_idx, col_idx], [min(active_row_indices), max(active_row_indices)],
                           color='#2b6cb0', linewidth=2.5, zorder=3)
            
        # Puntos activos (azules oscuros)
        for r_idx in active_row_indices:
            ax_matrix.plot(col_idx, r_idx, marker='o', color='#2b6cb0', markersize=9, zorder=4)
            
    ax_matrix.grid(False)
    ax_matrix.set_xlabel("Combinaciones de genes ordenadas por frecuencia descendente (más abundantes → menos)",
                         fontsize=10, fontweight='bold', labelpad=10)
    
    plt.savefig(f"{out_prefix}_diamond_genes_upset.png", dpi=300)
    plt.savefig(f"{out_prefix}_diamond_genes_upset.pdf")
    plt.close()
    print(f"UpSet Plot guardado en: {out_prefix}_diamond_genes_upset.png/.pdf")
    
    return combo_counts, reads_per_gene_count

def write_tsv_reports(pidents, combo_counts, reads_per_gene_count, out_tsv):
    with open(out_tsv, 'w') as out:
        out.write("# ========================================================\n")
        out.write("# Resumen de Hits DIAMOND y Genes por Lectura\n")
        out.write("# ========================================================\n\n")
        
        out.write("[SECCION 1: METRICAS DE IDENTIDAD (PIDENT)]\n")
        out.write("metric\tvalue\n")
        out.write(f"total_alignments\t{len(pidents)}\n")
        if pidents:
            p_arr = np.array(pidents)
            out.write(f"mean_pident\t{np.mean(p_arr):.2f}\n")
            out.write(f"median_pident\t{np.median(p_arr):.2f}\n")
            out.write(f"q1_pident\t{np.percentile(p_arr, 25):.2f}\n")
            out.write(f"q3_pident\t{np.percentile(p_arr, 75):.2f}\n")
            out.write(f"min_pident\t{np.min(p_arr):.2f}\n")
            out.write(f"max_pident\t{np.max(p_arr):.2f}\n")
        else:
            out.write("mean_pident\tNA\nmedian_pident\tNA\n")
            
        out.write("\n[SECCION 2: DISTRIBUCION DE CANTIDAD DE GENES POR LECTURA]\n")
        out.write("num_genes_in_read\tnum_reads\n")
        for k in sorted(reads_per_gene_count.keys(), reverse=True):
            out.write(f"{k}\t{reads_per_gene_count[k]}\n")
            
        out.write("\n[SECCION 2B: CLASIFICACION DE LECTURAS (GEN UNICO VS MULTI-GEN)]\n")
        out.write("category\tnum_reads\tpercentage\n")
        total_reads = sum(reads_per_gene_count.values())
        reads_multi = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 2)
        reads_single = reads_per_gene_count.get(1, 0)
        reads_full = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 10)
        out.write(f"total_reads_with_pcgs\t{total_reads}\t100.0%\n")
        out.write(f"multi_gene_reads_ge_2\t{reads_multi}\t{(reads_multi/total_reads*100 if total_reads else 0):.2f}%\n")
        out.write(f"complete_genome_reads_ge_10\t{reads_full}\t{(reads_full/total_reads*100 if total_reads else 0):.2f}%\n")
        out.write(f"single_gene_numts_eq_1\t{reads_single}\t{(reads_single/total_reads*100 if total_reads else 0):.2f}%\n")

        out.write("\n[SECCION 3: COMBINACIONES ESPECIFICAS DE GENES (ORDENADAS POR FRECUENCIA)]\n")
        out.write("gene_combination\tnum_genes\tnum_reads\n")
        sorted_combos = sorted(combo_counts.keys(), key=lambda c: (-combo_counts[c], -len(c)))
        for c in sorted_combos:
            out.write(f"{'+'.join(c)}\t{len(c)}\t{combo_counts[c]}\n")
            
    print(f"Reporte tabular guardado en: {out_tsv}")

def main():
    if len(sys.argv) < 4:
        sys.exit("Uso: analyze_diamond_hits.py <mt_hits.outfmt6> <output_prefix> <sample_name> [output_tsv]")
        
    hits_file = sys.argv[1]
    out_prefix = sys.argv[2]
    sample_name = sys.argv[3]
    out_tsv = sys.argv[4] if len(sys.argv) > 4 else f"{out_prefix}_diamond_gene_counts.tsv"
    
    print(f"Analizando hits brutos de DIAMOND en: {hits_file}...")
    pidents, read_pcgs, total_hits = parse_diamond_outfmt6(hits_file)
    print(f"Total de alineamientos brutos: {total_hits:,}")
    print(f"Total de lecturas con genes PCG identificados: {len(read_pcgs):,}")
    
    plot_pident_boxplot(pidents, out_prefix, sample_name, total_hits)
    combo_counts, reads_per_gene_count = plot_upset(read_pcgs, out_prefix, sample_name)
    write_tsv_reports(pidents, combo_counts, reads_per_gene_count, out_tsv)

if __name__ == '__main__':
    main()
