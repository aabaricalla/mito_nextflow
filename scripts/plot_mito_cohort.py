#!/usr/bin/env python3
"""
plot_mito_cohort.py
-------------------
Genera 4 paneles gráficos de calidad de publicación (300 DPI PNG + PDF vectorial)
a partir de los TSVs producidos por `analyze_mito_cohort.py`:
  1. `01_overview_clades_circularity`: totales por clado, estado de circularidad y éxito por tecnología.
  2. `02_assembly_metrics_distributions`: longitud, %GC, profundidad media y retención mitocondrial.
  3. `03_gene_completeness_heatmap`: frecuencia de detección de los 13 PCGs y 2 rRNAs por clado.
  4. `04_variants_sv_snp_landscape`: identidad dnadiff vs SNPs y SVs (NucDiff) filtrados a referencias exact_species.

Compatible con `resources/singularity/matplotlib.sif` (headless Agg + MPLCONFIGDIR=/tmp).
"""

import argparse
import collections
import csv
import os
import sys

os.environ.setdefault("MPLCONFIGDIR", "/tmp")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PCG_RRNA_COLS = [
    "COX1", "COX2", "COX3", "CYTB", "ATP6", "ATP8",
    "NAD1", "NAD2", "NAD3", "NAD4", "NAD4L", "NAD5", "NAD6",
    "RRNS", "RRNL",
]


def safe_float(val, default=0.0):
    try:
        if val is None or str(val).strip() in ("", "NA", "None", "nan"):
            return default
        return float(val)
    except (ValueError, TypeError):
        return default


def safe_int(val, default=0):
    try:
        if val is None or str(val).strip() in ("", "NA", "None", "nan"):
            return default
        return int(float(val))
    except (ValueError, TypeError):
        return default


def load_tsv(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return []
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save_dual(fig, out_prefix):
    fig.savefig(f"{out_prefix}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{out_prefix}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_overview(master, out_dir):
    clades = sorted({r["clado"] for r in master}) if master else []
    techs = sorted({f"{r.get('Pacbio_ONT') or 'NA'}/{r.get('tipo_dato') or 'NA'}" for r in master}) if master else []
    fig_w = max(13, 0.9 * (len(clades) + len(techs)) + 6)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(fig_w, 6.0))

    if not master:
        for ax in (ax1, ax2):
            ax.text(0.5, 0.5, "Sin muestras disponibles", ha="center", va="center")
        save_dual(fig, os.path.join(out_dir, "01_overview_clades_circularity"))
        return

    statuses = ["Complete_Circular", "Multipartite_Circular", "Complete_Linear", "Partial_Assembly", "Failed_Empty"]
    colors = ["#1b9e77", "#66a61e", "#386cb0", "#fdae61", "#d7191c"]

    x = np.arange(len(clades))
    bottom = np.zeros(len(clades))
    for st, col in zip(statuses, colors):
        vals = np.array([sum(1 for r in master if r["clado"] == cl and r["assembly_status"] == st) for cl in clades])
        if vals.sum() > 0:
            ax1.bar(x, vals, bottom=bottom, label=st, color=col, edgecolor="white", linewidth=0.5)
            bottom += vals

    for xi, tot in enumerate(bottom):
        ax1.text(xi, tot + max(0.3, tot * 0.02), f"{int(tot)}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(clades, rotation=30, ha="right")
    ax1.set_ylabel("Número de muestras")
    ax1.set_title("A. Mitogenomas ensamblados y circularidad por Clado", pad=22)
    ax1.set_ylim(0, max(bottom.max() * 1.28, 2))
    ax1.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=2)
    ax1.grid(axis="y", alpha=0.25, linestyle="--")

    tx = np.arange(len(techs))
    t_comp = np.array([sum(1 for r in master if f"{r.get('Pacbio_ONT') or 'NA'}/{r.get('tipo_dato') or 'NA'}" == t and r["assembly_status"] in ("Complete_Circular", "Multipartite_Circular", "Complete_Linear")) for t in techs])
    t_part = np.array([sum(1 for r in master if f"{r.get('Pacbio_ONT') or 'NA'}/{r.get('tipo_dato') or 'NA'}" == t and r["assembly_status"] in ("Partial_Assembly", "Failed_Empty")) for t in techs])

    ax2.bar(tx, t_comp, label="Completo (Circular/Lineal >=11 PCGs)", color="#2b8cbe", edgecolor="white")
    ax2.bar(tx, t_part, bottom=t_comp, label="Parcial / Fallido", color="#bdbdbd", edgecolor="white")
    for xi, (c_v, p_v) in enumerate(zip(t_comp, t_part)):
        tot = c_v + p_v
        pct = (c_v / tot * 100.0) if tot else 0.0
        ax2.text(xi, tot + max(0.2, tot * 0.02), f"{c_v}/{tot}\n({pct:.0f}%)", ha="center", va="bottom", fontsize=8)
    ax2.set_xticks(tx)
    ax2.set_xticklabels(techs, rotation=30, ha="right")
    ax2.set_ylabel("Número de muestras")
    ax2.set_title("B. Tasa de éxito por Tecnología de Secuenciación", pad=22)
    ax2.set_ylim(0, max((t_comp + t_part).max() * 1.28, 2))
    ax2.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=2)
    ax2.grid(axis="y", alpha=0.25, linestyle="--")

    fig.tight_layout()
    save_dual(fig, os.path.join(out_dir, "01_overview_clades_circularity"))


def plot_distributions(master, out_dir):
    clades = sorted({r["clado"] for r in master}) if master else []
    fig_w = max(13, len(clades) * 1.4 + 6)
    fig, axes = plt.subplots(2, 2, figsize=(fig_w, 9))
    if not clades:
        for ax in axes.ravel():
            ax.text(0.5, 0.5, "Sin datos", ha="center", va="center")
        save_dual(fig, os.path.join(out_dir, "02_assembly_metrics_distributions"))
        return

    rng = np.random.RandomState(42)
    metrics = [
        ("assembly_bp", "A. Longitud de Ensamble (bp)", "bp", False),
        ("gc_pct", "B. Contenido GC (%)", "% GC", False),
        ("mean_depth", "C. Profundidad Media Ponderada (x)", "Profundidad (x)", True),
        ("mt_retention_pct", "D. Retención Mitocondrial DIAMOND (%)", "% lecturas mtDNA", False),
    ]
    for ax, (col, title, ylabel, use_log) in zip(axes.ravel(), metrics):
        data_groups = []
        valid_labels = []
        for cl in clades:
            vals = [safe_float(r.get(col)) for r in master if r["clado"] == cl and safe_float(r.get(col)) > 0]
            if vals:
                data_groups.append(vals)
                valid_labels.append(cl)
        if data_groups:
            bp = ax.boxplot(data_groups, patch_artist=True, showfliers=True)
            for patch in bp["boxes"]:
                patch.set_facecolor("#74a9cf")
                patch.set_alpha(0.75)
            for idx, vals in enumerate(data_groups, start=1):
                if len(vals) <= 80:
                    jitter = rng.normal(0, 0.04, size=len(vals))
                    ax.scatter(np.full(len(vals), idx) + jitter, vals, color="#045a8d", s=16, alpha=0.75, zorder=3)
            ax.set_xticks(np.arange(1, len(valid_labels) + 1))
            ax.set_xticklabels(valid_labels, rotation=30, ha="right")
            if use_log:
                ax.set_yscale("log")
        else:
            ax.text(0.5, 0.5, "Sin valores > 0", ha="center", va="center", transform=ax.transAxes)
        ax.set_title(title)
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", alpha=0.25, linestyle="--")

    fig.tight_layout()
    save_dual(fig, os.path.join(out_dir, "02_assembly_metrics_distributions"))


def plot_gene_heatmap(gene_mat, out_dir):
    clades = sorted({r["clado"] for r in gene_mat}) if gene_mat else []
    fig_h = max(5.0, 0.85 * len(clades) + 2.5)
    fig, ax = plt.subplots(figsize=(13, fig_h))
    if not gene_mat:
        ax.text(0.5, 0.5, "Sin datos de anotación génica", ha="center", va="center")
        save_dual(fig, os.path.join(out_dir, "03_gene_completeness_heatmap"))
        return

    mat = np.zeros((len(clades), len(PCG_RRNA_COLS)))
    counts_per_clade = []
    for i, cl in enumerate(clades):
        sub = [r for r in gene_mat if r["clado"] == cl]
        counts_per_clade.append(len(sub))
        for j, g in enumerate(PCG_RRNA_COLS):
            present = sum(1 for r in sub if safe_int(r.get(g)) > 0)
            mat[i, j] = (present / len(sub) * 100.0) if sub else 0.0

    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0, vmax=100)
    ax.set_xticks(np.arange(len(PCG_RRNA_COLS)))
    ax.set_xticklabels(PCG_RRNA_COLS, rotation=35, ha="right", fontsize=9)
    ax.set_yticks(np.arange(len(clades)))
    ax.set_yticklabels([f"{cl} (n={n})" for cl, n in zip(clades, counts_per_clade)], fontsize=9)

    for i in range(len(clades)):
        for j in range(len(PCG_RRNA_COLS)):
            val = mat[i, j]
            txt_col = "white" if val >= 55 else "black"
            ax.text(j, i, f"{val:.0f}%", ha="center", va="center", color=txt_col, fontsize=8)

    cbar = fig.colorbar(im, ax=ax, shrink=0.85)
    cbar.set_label("% de muestras con gen anotado")
    ax.set_title("Completitud de Genes Mitocondriales (13 PCGs + 2 rRNAs) por Clado")
    fig.tight_layout()
    save_dual(fig, os.path.join(out_dir, "03_gene_completeness_heatmap"))


def plot_variants_landscape(master, sv_details, out_dir):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.8))
    exact_ref = [
        r for r in master
        if r.get("ref_match_tier") == "exact_species" and safe_float(r.get("dnadiff_avg_identity_1to1")) > 0
    ]

    if exact_ref:
        clades = sorted({r["clado"] for r in exact_ref})
        colors = plt.cm.tab10(np.arange(len(clades)) % 10)
        for cl, col in zip(clades, colors):
            sub = [r for r in exact_ref if r["clado"] == cl]
            xs = [safe_float(r.get("dnadiff_avg_identity_1to1")) for r in sub]
            ys = [safe_int(r.get("nucdiff_vcf_snps")) for r in sub]
            sz = [min(450, 45 + 15 * safe_int(r.get("nucdiff_sv_struct_count"))) for r in sub]
            ax1.scatter(xs, ys, s=sz, color=col, alpha=0.8, edgecolors="black", linewidths=0.5, label=f"{cl} (n={len(sub)})")
        ax1.set_xlabel("Identidad 1-a-1 dnadiff vs Referencia exact_species (%)")
        ax1.set_ylabel("SNPs (NucDiff VCF)")
        ax1.set_title("A. Divergencia Intraespecífica (tamaño = SVs, tope 450 pt²)")
        ax1.legend(frameon=False, fontsize=8)
        ax1.grid(alpha=0.25, linestyle="--")
    else:
        ax1.text(0.5, 0.5, "Sin comparaciones con referencia exact_species", ha="center", va="center", transform=ax1.transAxes)
        ax1.set_title("A. Divergencia Intraespecífica vs Referencia")

    exact_svs = [r for r in sv_details if r.get("ref_match_tier") == "exact_species"]
    if exact_svs:
        sv_counts = collections.Counter(r["sv_type"] for r in exact_svs)
        top_sv = sv_counts.most_common(10)
        labels = [k for k, _ in top_sv][::-1]
        vals = [v for _, v in top_sv][::-1]
        y = np.arange(len(labels))
        ax2.barh(y, vals, color="#e6550d", alpha=0.85, edgecolor="white")
        for yi, v in enumerate(vals):
            ax2.text(v + max(0.2, max(vals) * 0.02), yi, str(v), va="center", fontsize=9)
        ax2.set_yticks(y)
        ax2.set_yticklabels(labels, fontsize=9)
        ax2.set_xlabel("Cantidad total de eventos (exact_species)")
        ax2.set_xlim(0, max(vals) * 1.18)
        ax2.set_title("B. Espectro de SVs (NucDiff GFF, solo exact_species)")
        ax2.grid(axis="x", alpha=0.25, linestyle="--")
    else:
        ax2.text(0.5, 0.5, "Sin SVs sobre referencias exact_species", ha="center", va="center", transform=ax2.transAxes)
        ax2.set_title("B. Espectro de Variantes Estructurales")

    fig.tight_layout()
    save_dual(fig, os.path.join(out_dir, "04_variants_sv_snp_landscape"))


def main():
    parser = argparse.ArgumentParser(description="Genera gráficos resumen del cohorte mito_nextflow.")
    parser.add_argument("--analysis-dir", default="cohort_analysis", help="Carpeta con salida de analyze_mito_cohort.py")
    parser.add_argument("--out-dir", default=None, help="Carpeta para guardar figuras (defecto: <analysis-dir>/plots)")
    args = parser.parse_args()

    master_file = os.path.join(args.analysis_dir, "cohort_samples_master.tsv")
    if not os.path.isfile(master_file):
        sys.exit(f"[ERROR] No se encontró '{master_file}'. Ejecute primero analyze_mito_cohort.py.")

    out_dir = args.out_dir or os.path.join(args.analysis_dir, "plots")
    os.makedirs(out_dir, exist_ok=True)

    master = load_tsv(master_file)
    gene_mat = load_tsv(os.path.join(args.analysis_dir, "cohort_gene_presence_matrix.tsv"))
    sv_details = load_tsv(os.path.join(args.analysis_dir, "cohort_sv_snp_details.tsv"))

    plot_overview(master, out_dir)
    plot_distributions(master, out_dir)
    plot_gene_heatmap(gene_mat, out_dir)
    plot_variants_landscape(master, sv_details, out_dir)

    print(f"[OK] Gráficos PNG (300 DPI) y PDF generados en: {out_dir}")


if __name__ == "__main__":
    main()
