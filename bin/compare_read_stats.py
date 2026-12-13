#!/usr/bin/env python3
import sys
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp')
import textwrap
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.backends.backend_pdf import PdfPages

def parse_tsv_stats(tsv_path):
    stats = {}
    if not os.path.exists(tsv_path):
        return stats
    with open(tsv_path, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                stats[parts[0]] = parts[1]
    return stats

def safe_float(val, default=0.0):
    try:
        return float(val)
    except (ValueError, TypeError):
        return default

def safe_int(val, default=0):
    try:
        return int(float(val))
    except (ValueError, TypeError):
        return default

def generate_comparison_report(raw_tsv, filtered_tsv, out_pdf, sample_name, out_tsv):
    raw_stats = parse_tsv_stats(raw_tsv)
    filt_stats = parse_tsv_stats(filtered_tsv)
    
    raw_reads = safe_int(raw_stats.get('total_reads', 0))
    filt_reads = safe_int(filt_stats.get('total_reads', 0))
    pct_reads = (filt_reads / raw_reads * 100) if raw_reads > 0 else 0.0
    
    raw_bases = safe_int(raw_stats.get('total_bases', 0))
    filt_bases = safe_int(filt_stats.get('total_bases', 0))
    pct_bases = (filt_bases / raw_bases * 100) if raw_bases > 0 else 0.0
    
    raw_n50 = safe_int(raw_stats.get('n50_read_length', 0))
    filt_n50 = safe_int(filt_stats.get('n50_read_length', 0))
    
    raw_mean_len = safe_float(raw_stats.get('mean_read_length', 0))
    filt_mean_len = safe_float(filt_stats.get('mean_read_length', 0))
    
    raw_med_len = safe_float(raw_stats.get('median_read_length', 0))
    filt_med_len = safe_float(filt_stats.get('median_read_length', 0))
    
    raw_qual = raw_stats.get('mean_read_quality', 'NA')
    filt_qual = filt_stats.get('mean_read_quality', 'NA')
    
    # ── Guardar TSV comparativo ──
    with open(out_tsv, 'w') as out:
        out.write("metric\traw_reads\tfiltered_mt_reads\tretention_pct\n")
        out.write(f"total_reads\t{raw_reads}\t{filt_reads}\t{pct_reads:.4f}%\n")
        out.write(f"total_bases\t{raw_bases}\t{filt_bases}\t{pct_bases:.4f}%\n")
        out.write(f"n50_read_length\t{raw_n50}\t{filt_n50}\t-\n")
        out.write(f"mean_read_length\t{raw_mean_len:.1f}\t{filt_mean_len:.1f}\t-\n")
        out.write(f"median_read_length\t{raw_med_len:.1f}\t{filt_med_len:.1f}\t-\n")
        out.write(f"mean_read_quality\t{raw_qual}\t{filt_qual}\t-\n")
    print(f"TSV comparativo guardado en: {out_tsv}")
    
    # ── Guardar PDF comparativo ──
    with PdfPages(out_pdf) as pdf:
        # Página 1: Tabla y métricas clave con 2 plots lado a lado
        fig = plt.figure(figsize=(8.5, 11))
        gs = gridspec.GridSpec(2, 2, height_ratios=[1.1, 1.0], hspace=0.35, wspace=0.32,
                               top=0.88, bottom=0.08, left=0.10, right=0.92)
        
        # Opción A: Jerarquía visual de dos líneas
        wrapped_sample = textwrap.fill(sample_name, width=45)
        fig.text(0.5, 0.965, "Comparación de Filtrado Mitocondrial (DIAMOND)", ha='center', va='top',
                 fontsize=15, fontweight='bold', color='#1a365d')
        fig.text(0.5, 0.932, f"Muestra: {wrapped_sample}", ha='center', va='top',
                 fontsize=12, color='#4a5568')
        
        # Panel superior: Tabla comparativa (abarca ambas columnas)
        ax_table = fig.add_subplot(gs[0, :])
        ax_table.axis('off')
        table_data = [
            ["Métrica de Lectura", "Antes (Raw)", "Después (Filtrado MT)", "Retención / Cambio"],
            ["Total de Lecturas", f"{raw_reads:,}", f"{filt_reads:,}", f"{pct_reads:.2f}% de reads"],
            ["Total de Bases", f"{raw_bases:,} bp", f"{filt_bases:,} bp", f"{pct_bases:.2f}% de bases"],
            ["N50 de Lecturas", f"{raw_n50:,} bp", f"{filt_n50:,} bp", f"{filt_n50 - raw_n50:+,} bp"],
            ["Longitud Promedio", f"{raw_mean_len:,.1f} bp", f"{filt_mean_len:,.1f} bp", f"{filt_mean_len - raw_mean_len:+,.1f} bp"],
            ["Longitud Mediana", f"{raw_med_len:,.1f} bp", f"{filt_med_len:,.1f} bp", f"{filt_med_len - raw_med_len:+,.1f} bp"],
            ["Calidad Phred (Mean)", str(raw_qual), str(filt_qual), "-"]
        ]
        
        table = ax_table.table(cellText=table_data, loc='center', cellLoc='center')
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        table.scale(1.15, 1.8)
        
        # Estilizar encabezado
        for j in range(4):
            table[(0, j)].set_facecolor('#2b6cb0')
            table[(0, j)].set_text_props(weight='bold', color='white')
            
        for i in range(1, len(table_data)):
            bg = '#f7fafc' if i % 2 == 0 else '#edf2f7'
            for j in range(4):
                table[(i, j)].set_facecolor(bg)
                
        # ── Panel Inferior Izquierdo: Cantidad de Lecturas ──
        ax_reads = fig.add_subplot(gs[1, 0])
        labels = ['Raw (Inicial)', 'Filtrado MT']
        reads_vals = [raw_reads, filt_reads]
        colors = ['#a0aec0', '#3182ce']
        
        bars_r = ax_reads.bar(labels, reads_vals, color=colors, edgecolor='black', width=0.55)
        ax_reads.set_ylabel("Cantidad de Lecturas", fontsize=10, fontweight='bold')
        ax_reads.set_title("Cantidad de Lecturas", fontsize=11, fontweight='bold', color='#1a365d')
        ax_reads.grid(True, linestyle='--', alpha=0.4, axis='y')
        max_r = max(raw_reads, filt_reads, 1)
        ax_reads.set_ylim(0, max_r * 1.18)
        
        # Anotaciones numéricas y porcentaje sobre barras de lecturas
        for idx, bar in enumerate(bars_r):
            h = bar.get_height()
            txt = f"{int(h):,}"
            if idx == 1:
                txt += f"\n({pct_reads:.2f}%)"
            ax_reads.text(bar.get_x() + bar.get_width()/2.0, h + max_r * 0.02, txt,
                          ha='center', va='bottom', fontsize=9, fontweight='bold',
                          color='#2b6cb0' if idx == 1 else '#2d3748')
                          
        # ── Panel Inferior Derecho: Total de Bases (con escala adaptativa Mb o Gb) ──
        ax_bases = fig.add_subplot(gs[1, 1])
        use_gb = (raw_bases >= 1e9)
        unit = "Gb" if use_gb else "Mb"
        scale = 1e9 if use_gb else 1e6
        
        bases_vals = [raw_bases / scale, filt_bases / scale]
        bars_b = ax_bases.bar(labels, bases_vals, color=colors, edgecolor='black', width=0.55)
        ax_bases.set_ylabel(f"Total de Bases ({unit})", fontsize=10, fontweight='bold')
        ax_bases.set_title("Total de Bases", fontsize=11, fontweight='bold', color='#1a365d')
        ax_bases.grid(True, linestyle='--', alpha=0.4, axis='y')
        max_b = max(bases_vals[0], bases_vals[1], 0.01)
        ax_bases.set_ylim(0, max_b * 1.18)
        
        # Anotaciones numéricas y porcentaje sobre barras de bases
        for idx, bar in enumerate(bars_b):
            h = bar.get_height()
            txt = f"{h:,.2f} {unit}"
            if idx == 1:
                txt += f"\n({pct_bases:.2f}%)"
            ax_bases.text(bar.get_x() + bar.get_width()/2.0, h + max_b * 0.02, txt,
                          ha='center', va='bottom', fontsize=9, fontweight='bold',
                          color='#2b6cb0' if idx == 1 else '#2d3748')
                          
        pdf.savefig(fig)
        plt.close()
        
    print(f"PDF comparativo guardado en: {out_pdf}")

def main():
    if len(sys.argv) < 6:
        sys.exit("Uso: compare_read_stats.py <raw_stats.tsv> <filtered_stats.tsv> <out_pdf> <sample_name> <out_tsv>")
        
    raw_tsv = sys.argv[1]
    filtered_tsv = sys.argv[2]
    out_pdf = sys.argv[3]
    sample_name = sys.argv[4]
    out_tsv = sys.argv[5]
    
    generate_comparison_report(raw_tsv, filtered_tsv, out_pdf, sample_name, out_tsv)

if __name__ == '__main__':
    main()
