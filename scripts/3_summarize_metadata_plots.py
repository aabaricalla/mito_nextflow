#!/usr/bin/env python3
"""
3_summarize_metadata_plots.py
-----------------------------
Genera un resumen analítico completo con gráficos de alta resolución y tablas de
frecuencia a partir de los metadatos de lecturas largas de nematodos.

Salidas bilingües:
- Genera dashboards gráficos en PNG y PDF (300 DPI) en ESPAÑOL e INGLÉS.
- Genera reportes estructurados en Markdown en ESPAÑOL e INGLÉS.
- Exporta tablas TSV estándar.

Mejoras visuales:
- Límites de ejes ampliados (xlim/ylim con margen del 25-30%) para evitar desbordes.
- Tipografía de alto contraste: texto blanco con delineado negro o cajas estilizadas de fondo (badges).
- Soporte para los 5 clados oficiales de NCBI Taxonomy (Blaxter et al. 1998).
- Alertas de sobre-representación (>25-30%) y sub-representación (<3% o singletons).
"""

import argparse
import csv
import math
import os
import re
import sys
from collections import Counter, defaultdict

try:
    from nematode_taxonomy import (
        CLADE_NAMES,
        classify_nematode,
        clean_scientific_name,
        get_genus,
        normalize_species_name
    )
except ImportError:
    script_dir = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, script_dir)
    from nematode_taxonomy import (
        CLADE_NAMES,
        classify_nematode,
        clean_scientific_name,
        get_genus,
        normalize_species_name
    )


# Intento de importar Matplotlib
MATPLOTLIB_AVAILABLE = False
try:
    import matplotlib
    matplotlib.use("Agg")  # Backend no interactivo para entornos headless/HPC
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    from matplotlib.ticker import MaxNLocator
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False


TRANSLATIONS = {
    "es": {
        "title": "Catálogo Completo de Lecturas Largas de ADN en Nematoda (NCBI-SRA & CNCB-GSA)",
        "panel_a_title": "A. Distribución por Clado (Blaxter 1998 / NCBI Taxonomy)",
        "panel_a_ylabel": "Número de Corridas (Runs)",
        "clade_labels": ["Clado I", "Clado II", "Clado III", "Clado IV", "Clado V", "Clado C", "No Det."],
        "panel_b_title": "B. Distribución por Plataforma (PacBio vs Nanopore)",
        "panel_c_title": "C. Modelos de Secuenciadores Más Utilizados",
        "panel_c_xlabel": "Número de Corridas",
        "unspecified": "No especificado",
        "panel_d_title": "D. Estrategia de Secuenciación (Assay Type)",
        "panel_d_ylabel": "Número de Corridas",
        "panel_e_title": "E. Top 12 Especies con Mayor Cobertura",
        "panel_e_xlabel": "Número de Corridas",
        "panel_f_title": "F. Distribución de Longitud Media de Lectura (bp)",
        "panel_f_xlabel": "Log10 Longitud de Lectura",
        "panel_f_ylabel": "Frecuencia (Corridas)",
        "file_prefix": "dashboard_metadatos_nematodos_es"
    },
    "en": {
        "title": "Global Catalog of Nematoda DNA Long Reads (NCBI-SRA & CNCB-GSA)",
        "panel_a_title": "A. Clade Distribution (Blaxter 1998 / NCBI Taxonomy)",
        "panel_a_ylabel": "Number of Sequencing Runs",
        "clade_labels": ["Clade I", "Clade II", "Clade III", "Clade IV", "Clade V", "Clade C", "Unclass."],
        "panel_b_title": "B. Sequencing Platform (PacBio vs Nanopore)",
        "panel_c_title": "C. Most Frequent Sequencer Instruments",
        "panel_c_xlabel": "Number of Runs",
        "unspecified": "Unspecified",
        "panel_d_title": "D. Sequencing Strategy (Assay Type)",
        "panel_d_ylabel": "Number of Runs",
        "panel_e_title": "E. Top 12 Nematode Species with Highest Coverage",
        "panel_e_xlabel": "Number of Runs",
        "panel_f_title": "F. Mean Read Length Distribution (bp)",
        "panel_f_xlabel": "Log10 Read Length",
        "panel_f_ylabel": "Frequency (Runs)",
        "file_prefix": "dashboard_nematode_metadata_en"
    }
}


def calculate_quantiles(values):
    """Calcula cuantiles básicos (min, q25, mediana, q75, max) en listas numéricas."""
    if not values:
        return {"min": 0, "q25": 0, "median": 0, "q75": 0, "max": 0, "mean": 0}
    s = sorted(values)
    n = len(s)
    def q(p):
        idx = p * (n - 1)
        i = int(idx)
        rem = idx - i
        if i + 1 < n:
            return s[i] * (1 - rem) + s[i + 1] * rem
        return s[i]
    return {
        "min": s[0],
        "q25": q(0.25),
        "median": q(0.50),
        "q75": q(0.75),
        "max": s[-1],
        "mean": sum(s) / n
    }


def analyze_representation(counter, total, over_thresh_pct=25.0, sub_thresh_pct=3.0, min_sub_count=1):
    """
    Evalúa si las categorías están sobre o subrepresentadas en comparación al conjunto.
    Retorna diccionario: item -> {'count': int, 'pct': float, 'status': str, 'badge': str}
    """
    results = {}
    if total == 0:
        return results

    for item, cnt in counter.items():
        pct = (cnt / total) * 100.0
        if pct >= over_thresh_pct:
            status = "SOBRE-REPRESENTADO"
            badge = "⚠️ [SOBRE]"
        elif (pct < sub_thresh_pct and total >= 20) or cnt <= min_sub_count:
            status = "SUB-REPRESENTADO"
            badge = "🔻 [SUB]"
        else:
            status = "EQUILIBRADO"
            badge = "✅ [NORMAL]"

        results[item] = {
            "count": cnt,
            "pct": pct,
            "status": status,
            "badge": badge
        }
    return results


def format_species_label(name):
    """
    Formatea el nombre de la especie para Matplotlib mathtext:
    - Si es binomio ('Genus species'): '$\\it{Genus\\ species}$'
    - Si es informal ('Genus sp.'): '$\\it{Genus}$ sp.'
    - Si es superior ('Taxon'): 'Taxon'
    """
    if not name:
        return ""
    parts = name.split()
    if len(parts) == 2 and parts[1].lower() in ["sp.", "sp"]:
        return r"$\it{" + parts[0] + r"}$ sp."
    elif len(parts) == 2:
        return r"$\it{" + parts[0] + r"\ " + parts[1] + r"}$"
    return name


def format_species_markdown(name):
    """Formatea el nombre en Markdown con cursiva en el género."""
    if not name:
        return ""
    parts = name.split()
    if len(parts) == 2 and parts[1].lower() in ["sp.", "sp"]:
        return f"*{parts[0]}* sp."
    elif len(parts) == 2:
        return f"*{parts[0]} {parts[1]}*"
    return f"*{name}*"


def generate_single_plot(data_summary, output_dir, lang="es"):
    """Genera el dashboard gráfico multipanel en PNG y PDF a 300 DPI para un idioma dado ('es' o 'en')."""
    if not MATPLOTLIB_AVAILABLE:
        return None, None

    tr = TRANSLATIONS.get(lang, TRANSLATIONS["es"])
    os.makedirs(output_dir, exist_ok=True)
    
    file_prefix = tr["file_prefix"]
    png_path = os.path.join(output_dir, f"{file_prefix}.png")
    pdf_path = os.path.join(output_dir, f"{file_prefix}.pdf")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "axes.labelweight": "semibold",
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "figure.titlesize": 15,
        "figure.titleweight": "bold",
        "grid.color": "#e2e8f0",
        "grid.linestyle": "--",
        "grid.linewidth": 0.6
    })

    fig, axes = plt.subplots(3, 2, figsize=(16, 19))
    fig.subplots_adjust(hspace=0.38, wspace=0.30)
    fig.suptitle(tr["title"], y=0.985)

    total_runs = data_summary["total_runs"]

    badge_style = dict(
        boxstyle="round,pad=0.25",
        facecolor="#0f223d",
        edgecolor="#ffffff",
        linewidth=0.9,
        alpha=0.95
    )

    # ──────────────────────────────────────────────────────────────────────────
    # Panel 1 (A): Distribución por Clado Taxonómico
    # ──────────────────────────────────────────────────────────────────────────
    ax1 = axes[0, 0]
    clade_order = ["clado_1", "clado_2", "clado_3", "clado_4", "clado_5", "clado_C", "clado_desconocido"]
    clade_labels = tr["clade_labels"]
    clade_counts = [data_summary["clade_counts"].get(c, 0) for c in clade_order]
    clade_colors = ["#1d3557", "#2a6f97", "#014f86", "#2a9d8f", "#5a189a", "#e76f51", "#6c757d"]

    bars1 = ax1.bar(clade_labels, clade_counts, color=clade_colors, edgecolor="#0f223d", linewidth=0.9)
    ax1.set_title(tr["panel_a_title"])
    ax1.set_ylabel(tr["panel_a_ylabel"])
    ax1.grid(axis="y")
    
    max_c = max(clade_counts) if clade_counts else 1
    ax1.set_ylim(0, max_c * 1.30)

    for bar in bars1:
        yval = bar.get_height()
        pct = (yval / total_runs * 100) if total_runs > 0 else 0
        txt = f"{yval:,}\n({pct:.1f}%)"
        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            yval + (max_c * 0.03),
            txt,
            ha="center",
            va="bottom",
            color="white",
            fontweight="bold",
            fontsize=8,
            bbox=badge_style,
            clip_on=False
        )

    # ──────────────────────────────────────────────────────────────────────────
    # Panel 2 (B): Plataforma Tecnológica
    # ──────────────────────────────────────────────────────────────────────────
    ax2 = axes[0, 1]
    plat_counts = data_summary["platform_counts"]
    p_labels = list(plat_counts.keys())
    p_vals = list(plat_counts.values())
    p_colors = ["#1d3557", "#e76f51"] if len(p_labels) <= 2 else ["#1d3557", "#2a9d8f", "#e76f51"]

    wedges, texts, autotexts = ax2.pie(
        p_vals, labels=p_labels, autopct="%1.1f%%",
        startangle=140, colors=p_colors,
        wedgeprops=dict(width=0.45, edgecolor="white", linewidth=2.5),
        textprops=dict(fontweight="bold", fontsize=10)
    )
    for at in autotexts:
        at.set_color("white")
        at.set_fontsize(9.5)
        at.set_weight("bold")
        at.set_path_effects([pe.withStroke(linewidth=2.5, foreground="black")])
    ax2.set_title(tr["panel_b_title"])

    # ──────────────────────────────────────────────────────────────────────────
    # Panel 3 (C): Modelos de Secuenciadores
    # ──────────────────────────────────────────────────────────────────────────
    ax3 = axes[1, 0]
    model_top = data_summary["model_counts"].most_common(8)
    if model_top:
        m_names = [m[0] if m[0] else tr["unspecified"] for m in reversed(model_top)]
        m_vals = [m[1] for m in reversed(model_top)]
        bars3 = ax3.barh(m_names, m_vals, color="#2a6f97", edgecolor="#0f223d", linewidth=0.8)
        ax3.set_title(tr["panel_c_title"])
        ax3.set_xlabel(tr["panel_c_xlabel"])
        ax3.grid(axis="x")

        max_m = max(m_vals) if m_vals else 1
        ax3.set_xlim(0, max_m * 1.30)

        for idx, val in enumerate(m_vals):
            pct = (val / total_runs * 100) if total_runs > 0 else 0
            txt = f" {val:,} ({pct:.1f}%) "
            ax3.text(
                val + (max_m * 0.02),
                idx,
                txt,
                va="center",
                ha="left",
                color="white",
                fontweight="bold",
                fontsize=8,
                bbox=badge_style,
                clip_on=False
            )
    else:
        ax3.text(0.5, 0.5, "N/A", ha="center", va="center")

    # ──────────────────────────────────────────────────────────────────────────
    # Panel 4 (D): Tipos de Ensayo (Assay Type)
    # ──────────────────────────────────────────────────────────────────────────
    ax4 = axes[1, 1]
    strat_top = data_summary["strategy_counts"].most_common(6)
    if strat_top:
        s_names = [s[0] if s[0] else "Other" for s in strat_top]
        s_vals = [s[1] for s in strat_top]
        s_colors = [
            "#2a9d8f" if s.upper() in ["WGS", "WGA"] else "#e76f51"
            for s in s_names
        ]
        bars4 = ax4.bar(s_names, s_vals, color=s_colors, edgecolor="#0f223d", linewidth=0.8)
        ax4.set_title(tr["panel_d_title"])
        ax4.set_ylabel(tr["panel_d_ylabel"])
        ax4.grid(axis="y")
        ax4.tick_params(axis="x", rotation=20)

        max_s = max(s_vals) if s_vals else 1
        ax4.set_ylim(0, max_s * 1.30)

        for bar in bars4:
            yval = bar.get_height()
            pct = (yval / total_runs * 100) if total_runs > 0 else 0
            txt = f"{yval:,}\n({pct:.1f}%)"
            ax4.text(
                bar.get_x() + bar.get_width() / 2,
                yval + (max_s * 0.03),
                txt,
                ha="center",
                va="bottom",
                color="white",
                fontweight="bold",
                fontsize=8,
                bbox=badge_style,
                clip_on=False
            )
    else:
        ax4.text(0.5, 0.5, "N/A", ha="center", va="center")

    # ──────────────────────────────────────────────────────────────────────────
    # Panel 5 (E): Top 12 Especies Más Secuenciadas
    # ──────────────────────────────────────────────────────────────────────────
    ax5 = axes[2, 0]
    sp_top = data_summary["species_counts"].most_common(12)
    if sp_top:
        sp_names = [format_species_label(s[0]) for s in reversed(sp_top)]
        sp_vals = [s[1] for s in reversed(sp_top)]
        bars5 = ax5.barh(sp_names, sp_vals, color="#1d3557", edgecolor="#0f223d", linewidth=0.8)
        ax5.set_title(tr["panel_e_title"])
        ax5.set_xlabel(tr["panel_e_xlabel"])
        ax5.grid(axis="x")

        max_sp = max(sp_vals) if sp_vals else 1
        ax5.set_xlim(0, max_sp * 1.32)

        for idx, val in enumerate(sp_vals):
            pct = (val / total_runs * 100) if total_runs > 0 else 0
            txt = f" {val:,} ({pct:.1f}%) "
            ax5.text(
                val + (max_sp * 0.02),
                idx,
                txt,
                va="center",
                ha="left",
                color="white",
                fontweight="bold",
                fontsize=8,
                bbox=badge_style,
                clip_on=False
            )
    else:
        ax5.text(0.5, 0.5, "N/A", ha="center", va="center")

    # ──────────────────────────────────────────────────────────────────────────
    # Panel 6 (F): Rendimiento y Longitud de Lectura
    # ──────────────────────────────────────────────────────────────────────────
    ax6 = axes[2, 1]
    lengths = [l for l in data_summary["lengths"] if l > 0]
    if lengths:
        log_lengths = [math.log10(l) for l in lengths]
        n_bins = min(30, max(15, len(lengths) // 50))
        n, bins, patches = ax6.hist(log_lengths, bins=n_bins, color="#014f86", edgecolor="#0f223d", alpha=0.9)
        ax6.set_title(tr["panel_f_title"])
        ax6.set_xlabel(tr["panel_f_xlabel"])
        ax6.set_ylabel(tr["panel_f_ylabel"])
        ax6.grid(axis="y")

        milestones = [1000, 5000, 10000, 20000, 50000]
        y_max = ax6.get_ylim()[1]
        for m in milestones:
            lm = math.log10(m)
            if min(log_lengths) - 0.2 <= lm <= max(log_lengths) + 0.2:
                ax6.axvline(lm, color="#e76f51", linestyle="--", linewidth=1.2, alpha=0.85)
                ax6.text(
                    lm, y_max * 0.88, f" {m//1000}kb ",
                    fontsize=8, color="white", fontweight="bold",
                    bbox=dict(boxstyle="square,pad=0.15", facecolor="#e76f51", edgecolor="none", alpha=0.9),
                    rotation=90, clip_on=False
                )
    else:
        ax6.text(0.5, 0.5, "N/A", ha="center", va="center")

    plt.tight_layout(rect=[0, 0.02, 1, 0.965])
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"[GRÁFICOS ({lang.upper()})] Exportados en:\n  - {png_path}\n  - {pdf_path}", flush=True)

    # Si es español, mantener también los nombres tradicionales sin sufijo para compatibilidad
    if lang == "es":
        compat_png = os.path.join(output_dir, "dashboard_metadatos_nematodos.png")
        compat_pdf = os.path.join(output_dir, "dashboard_metadatos_nematodos.pdf")
        if compat_png != png_path:
            import shutil
            shutil.copyfile(png_path, compat_png)
            shutil.copyfile(pdf_path, compat_pdf)

    return png_path, pdf_path


def generate_bilingual_plots(data_summary, output_dir):
    """Genera las salidas en PNG y PDF tanto en Español como en Inglés."""
    if not MATPLOTLIB_AVAILABLE:
        print("[AVISO] Matplotlib no está instalado. Omitiendo generación de imágenes gráficas.", file=sys.stderr)
        return {}

    outputs = {}
    es_png, es_pdf = generate_single_plot(data_summary, output_dir, lang="es")
    en_png, en_pdf = generate_single_plot(data_summary, output_dir, lang="en")
    outputs["es"] = {"png": es_png, "pdf": es_pdf}
    outputs["en"] = {"png": en_png, "pdf": en_pdf}
    return outputs


def export_markdown_report_es(data_summary, output_file, png_path=None):
    """Genera el reporte ejecutivo en Español."""
    os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
    total_runs = data_summary["total_runs"]
    unique_species = len(data_summary["species_counts"])
    unique_genera = len(data_summary["genus_counts"])
    unique_projects = len(data_summary["bioprojects"])
    total_gb = data_summary["total_bases"] / 1e9

    with open(output_file, "w", encoding="utf-8") as md:
        md.write("# Reporte Estadístico: Catálogo Completo de Lecturas Largas en Nematoda (NCBI-SRA & CNCB-GSA)\n\n")
        md.write("Este informe sintetiza la disponibilidad, distribución taxonómica por clados basada en linaje oficial de **NCBI Taxonomy** (Blaxter et al. 1998), tecnologías de secuenciación y advertencias de sesgo metodológico.\n\n")

        md.write("## 1. Métricas Globales del Conjunto\n\n")
        md.write("| Métrica | Valor Total |\n")
        md.write("| :--- | :--- |\n")
        md.write(f"| **Total de Corridas (Runs)** | **{total_runs:,}** |\n")
        md.write(f"| **Especies Únicas Identificadas** | **{unique_species:,}** |\n")
        md.write(f"| **Géneros Únicos Representados** | **{unique_genera:,}** |\n")
        md.write(f"| **BioProyectos Únicos** | **{unique_projects:,}** |\n")
        md.write(f"| **Rendimiento Total Secuenciado** | **{total_gb:,.2f} Gb** |\n")
        md.write(f"| **Corridas de Genoma Completo (WGS / WGA)** | **{data_summary['wgs_count']:,}** ({(data_summary['wgs_count']/total_runs*100) if total_runs else 0:.1f}%) |\n")
        md.write(f"| **Corridas No-WGS/WGA (Alertadas/Comentadas)** | **{data_summary['non_wgs_count']:,}** ({(data_summary['non_wgs_count']/total_runs*100) if total_runs else 0:.1f}%) |\n\n")

        md.write("## 2. Análisis de Representación por Clado Taxonómico (NCBI Taxonomy / Blaxter 1998)\n\n")
        md.write("| Clado | Grupo Taxonómico (NCBI Taxonomy) | Corridas | % del Total | Estado de Representación |\n")
        md.write("| :--- | :--- | :--- | :--- | :--- |\n")
        clade_rep = data_summary["clade_representation"]
        for c_id in ["clado_1", "clado_2", "clado_3", "clado_4", "clado_5", "clado_desconocido"]:
            c_name = CLADE_NAMES.get(c_id, c_id)
            info = clade_rep.get(c_id, {"count": 0, "pct": 0.0, "status": "SUB-REPRESENTADO", "badge": "🔻 [SUB]"})
            md.write(f"| `{c_id}` | {c_name} | {info['count']:,} | {info['pct']:.1f}% | {info['badge']} **{info['status']}** |\n")
        md.write("\n")

        md.write("## 3. Advertencias de Representación Taxonómica (Especies y Géneros)\n\n")
        md.write("### 3.1. Géneros con Sesgo Extremo\n\n")
        md.write("| Género | Corridas | % Total | Alerta de Sesgo |\n")
        md.write("| :--- | :--- | :--- | :--- |\n")
        genus_rep = data_summary["genus_representation"]
        over_genera = [g for g in genus_rep.items() if g[1]["status"] == "SOBRE-REPRESENTADO"]
        sub_genera = [g for g in genus_rep.items() if g[1]["count"] == 1]
        if over_genera:
            for g, inf in sorted(over_genera, key=lambda x: -x[1]["count"]):
                md.write(f"| *{g.capitalize()}* | {inf['count']:,} | {inf['pct']:.1f}% | ⚠️ **Sobre-representado** |\n")
        else:
            md.write("| Ninguno | - | - | Distribución equitativa |\n")
        md.write("\n")
        md.write(f"*Diversidad:* Se registraron **{len(sub_genera)} géneros con una única corrida disponible** (singletons).\n\n")

        md.write("### 3.2. Top 15 Especies Más Secuenciadas\n\n")
        md.write("| Especie | Clado | Corridas | % Total | Estado |\n")
        md.write("| :--- | :--- | :--- | :--- | :--- |\n")
        sp_rep = data_summary["species_representation"]
        for sp, cnt in data_summary["species_counts"].most_common(15):
            inf = sp_rep.get(sp, {})
            c_id, _ = classify_nematode(sp)
            badge = "⚠️ [DOMINANTE]" if inf.get("pct", 0) >= 15.0 else ("✅ [EQUILIBRADO]" if cnt > 1 else "🔻 [ÚNICA]")
            md.write(f"| {format_species_markdown(sp)} | `{c_id}` | {cnt:,} | {inf.get('pct', 0):.1f}% | {badge} |\n")
        md.write("\n")

        md.write("## 4. Distribución Tecnológica e Instrumental\n\n")
        md.write("| Plataforma | Corridas | % Total |\n")
        md.write("| :--- | :--- | :--- |\n")
        for plat, cnt in data_summary["platform_counts"].items():
            pct = (cnt / total_runs * 100) if total_runs else 0
            md.write(f"| **{plat}** | {cnt:,} | {pct:.1f}% |\n")
        md.write("\n")

        md.write("### Modelos de Secuenciadores Principales\n\n")
        md.write("| Modelo de Equipo | Plataforma Sugerida | Corridas | % Total |\n")
        md.write("| :--- | :--- | :--- | :--- |\n")
        for mod, cnt in data_summary["model_counts"].most_common(10):
            m_label = mod if mod else "No especificado"
            pct = (cnt / total_runs * 100) if total_runs else 0
            md.write(f"| {m_label} | {data_summary['model_to_platform'].get(mod, '-')} | {cnt:,} | {pct:.1f}% |\n")
        md.write("\n")

        if png_path and os.path.isfile(png_path):
            md.write("## 5. Panel Gráfico Consolidado\n\n")
            md.write(f"![Dashboard Metadatos Nematodos]({png_path})\n\n")

    print(f"[REPORTE (ES)] Guardado en: {output_file}", flush=True)


def export_markdown_report_en(data_summary, output_file, png_path=None):
    """Generates the executive summary report in English."""
    os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
    total_runs = data_summary["total_runs"]
    unique_species = len(data_summary["species_counts"])
    unique_genera = len(data_summary["genus_counts"])
    unique_projects = len(data_summary["bioprojects"])
    total_gb = data_summary["total_bases"] / 1e9

    CLADE_NAMES_EN = {
        "clado_1": "Clade I (Dorylaimia: Trichinellida, Mermithida, Dorylaimida, Mononchida)",
        "clado_2": "Clade II (Enoplia: Triplonchida, Enoplida, Monhysterida)",
        "clado_3": "Clade III (Spirurina: Ascaridida, Spirurida, Oxyurida, Rhigonematida)",
        "clado_4": "Clade IV (Tylenchina: Tylenchida, Aphelenchida, Strongyloides, Steinernema)",
        "clado_5": "Clade V (Rhabditina: Rhabditomorpha, Diplogasteromorpha, Strongylida)",
        "clado_desconocido": "Unclassified Clade"
    }

    with open(output_file, "w", encoding="utf-8") as md:
        md.write("# Statistical Report: Comprehensive Nematoda Long-Read Sequencing Catalog (NCBI-SRA & CNCB-GSA)\n\n")
        md.write("This report summarizes dataset availability, taxonomic clade distribution based on official **NCBI Taxonomy** lineages (Blaxter et al. 1998), sequencing platforms, and representation bias warnings.\n\n")

        md.write("## 1. Global Metrics\n\n")
        md.write("| Metric | Total Value |\n")
        md.write("| :--- | :--- |\n")
        md.write(f"| **Total Sequencing Runs** | **{total_runs:,}** |\n")
        md.write(f"| **Unique Species Identified** | **{unique_species:,}** |\n")
        md.write(f"| **Unique Genera Represented** | **{unique_genera:,}** |\n")
        md.write(f"| **Unique BioProjects** | **{unique_projects:,}** |\n")
        md.write(f"| **Total Sequenced Yield** | **{total_gb:,.2f} Gb** |\n")
        md.write(f"| **Whole Genome Sequencing (WGS / WGA)** | **{data_summary['wgs_count']:,}** ({(data_summary['wgs_count']/total_runs*100) if total_runs else 0:.1f}%) |\n")
        md.write(f"| **Non-WGS/WGA Runs (Alerted / Commented)** | **{data_summary['non_wgs_count']:,}** ({(data_summary['non_wgs_count']/total_runs*100) if total_runs else 0:.1f}%) |\n\n")

        md.write("## 2. Taxonomic Clade Representation Analysis (NCBI Taxonomy / Blaxter 1998)\n\n")
        md.write("| Clade | Taxonomic Group (NCBI Taxonomy) | Runs | % Total | Representation Status |\n")
        md.write("| :--- | :--- | :--- | :--- | :--- |\n")
        clade_rep = data_summary["clade_representation"]
        for c_id in ["clado_1", "clado_2", "clado_3", "clado_4", "clado_5", "clado_desconocido"]:
            c_name = CLADE_NAMES_EN.get(c_id, c_id)
            info = clade_rep.get(c_id, {"count": 0, "pct": 0.0, "status": "SUB-REPRESENTED", "badge": "🔻 [SUB]"})
            stat_en = "OVER-REPRESENTED" if "SOBRE" in info["status"] else ("SUB-REPRESENTED" if "SUB" in info["status"] else "BALANCED")
            md.write(f"| `{c_id}` | {c_name} | {info['count']:,} | {info['pct']:.1f}% | {info['badge']} **{stat_en}** |\n")
        md.write("\n")

        md.write("## 3. Taxonomic Representation Bias Warnings (Species and Genera)\n\n")
        md.write("### 3.1. Genera with Extreme Bias\n\n")
        md.write("| Genus | Runs | % Total | Bias Alert |\n")
        md.write("| :--- | :--- | :--- | :--- |\n")
        genus_rep = data_summary["genus_representation"]
        over_genera = [g for g in genus_rep.items() if g[1]["status"] == "SOBRE-REPRESENTADO"]
        sub_genera = [g for g in genus_rep.items() if g[1]["count"] == 1]
        if over_genera:
            for g, inf in sorted(over_genera, key=lambda x: -x[1]["count"]):
                md.write(f"| *{g.capitalize()}* | {inf['count']:,} | {inf['pct']:.1f}% | ⚠️ **Over-represented** (Accounts for a disproportionate share) |\n")
        else:
            md.write("| None | - | - | Balanced genus distribution |\n")
        md.write("\n")
        md.write(f"*Diversity Note:* There are **{len(sub_genera)} sub-represented genera** with only a single run available (singletons).\n\n")

        md.write("### 3.2. Top 15 Most Sequenced Species\n\n")
        md.write("| Species | Clade | Runs | % Total | Status |\n")
        md.write("| :--- | :--- | :--- | :--- | :--- |\n")
        sp_rep = data_summary["species_representation"]
        for sp, cnt in data_summary["species_counts"].most_common(15):
            inf = sp_rep.get(sp, {})
            c_id, _ = classify_nematode(sp)
            badge = "⚠️ [DOMINANT]" if inf.get("pct", 0) >= 15.0 else ("✅ [BALANCED]" if cnt > 1 else "🔻 [SINGLETON]")
            md.write(f"| {format_species_markdown(sp)} | `{c_id}` | {cnt:,} | {inf.get('pct', 0):.1f}% | {badge} |\n")
        md.write("\n")

        md.write("## 4. Platform and Technology Distribution\n\n")
        md.write("| Platform | Runs | % Total |\n")
        md.write("| :--- | :--- | :--- |\n")
        for plat, cnt in data_summary["platform_counts"].items():
            pct = (cnt / total_runs * 100) if total_runs else 0
            md.write(f"| **{plat}** | {cnt:,} | {pct:.1f}% |\n")
        md.write("\n")

        md.write("### Primary Sequencer Instruments\n\n")
        md.write("| Instrument Model | Suggested Platform | Runs | % Total |\n")
        md.write("| :--- | :--- | :--- | :--- |\n")
        for mod, cnt in data_summary["model_counts"].most_common(10):
            m_label = mod if mod else "Unspecified"
            pct = (cnt / total_runs * 100) if total_runs else 0
            md.write(f"| {m_label} | {data_summary['model_to_platform'].get(mod, '-')} | {cnt:,} | {pct:.1f}% |\n")
        md.write("\n")

        if png_path and os.path.isfile(png_path):
            md.write("## 5. Visual Dashboard\n\n")
            md.write(f"![Nematode Metadata Dashboard]({png_path})\n\n")

    print(f"[REPORT (EN)] Saved to: {output_file}", flush=True)


def safe_write_tsv(filepath, write_func):
    """Intenta escribir el archivo TSV; si está bloqueado por otro proceso (p.ej. Excel en Windows), guarda en _updated.tsv."""
    try:
        with open(filepath, "w", newline="", encoding="utf-8") as f:
            write_func(f)
        return filepath
    except (PermissionError, OSError):
        base, ext = os.path.splitext(filepath)
        alt_path = f"{base}_updated{ext}"
        try:
            with open(alt_path, "w", newline="", encoding="utf-8") as f:
                write_func(f)
            print(f"[AVISO] '{os.path.basename(filepath)}' está abierto/bloqueado por otro proceso. Guardado en: {alt_path}", file=sys.stderr)
            return alt_path
        except Exception as e:
            print(f"[ERROR] No se pudo guardar TSV {filepath}: {e}", file=sys.stderr)
            return None


def export_tsv_summaries(data_summary, output_dir):
    """Exporta tablas TSV de resumen para clados, especies y plataformas."""
    os.makedirs(output_dir, exist_ok=True)
    total_runs = data_summary["total_runs"]

    # 1. Resumen por Clado
    clade_tsv = os.path.join(output_dir, "resumen_clados.tsv")
    def write_clades(f):
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["clado_id", "clado_nombre", "corridas", "porcentaje", "estado_representacion"])
        clade_rep = data_summary["clade_representation"]
        for c_id in ["clado_1", "clado_2", "clado_3", "clado_4", "clado_5", "clado_desconocido"]:
            inf = clade_rep.get(c_id, {"count": 0, "pct": 0.0, "status": "SUB-REPRESENTADO"})
            writer.writerow([c_id, CLADE_NAMES.get(c_id, c_id), inf["count"], f"{inf['pct']:.2f}%", inf["status"]])
    safe_write_tsv(clade_tsv, write_clades)

    # 2. Resumen por Especie
    sp_tsv = os.path.join(output_dir, "resumen_especies.tsv")
    def write_species(f):
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["especie", "clado", "corridas", "porcentaje", "estado_representacion"])
        sp_rep = data_summary["species_representation"]
        for sp, cnt in data_summary["species_counts"].most_common():
            inf = sp_rep.get(sp, {"pct": 0.0, "status": "EQUILIBRADO"})
            c_id, _ = classify_nematode(sp)
            writer.writerow([sp, c_id, cnt, f"{inf['pct']:.2f}%", inf["status"]])
    safe_write_tsv(sp_tsv, write_species)

    # 3. Resumen por Plataforma
    plat_tsv = os.path.join(output_dir, "resumen_plataformas.tsv")
    def write_plat(f):
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["plataforma", "corridas", "porcentaje"])
        for plat, cnt in data_summary["platform_counts"].items():
            pct = (cnt / total_runs * 100) if total_runs else 0
            writer.writerow([plat, cnt, f"{pct:.2f}%"])
    safe_write_tsv(plat_tsv, write_plat)

    print(f"[TABLAS TSV] Exportadas en: {output_dir}/ (resumen_clados.tsv, resumen_especies.tsv, resumen_plataformas.tsv)", flush=True)


def main():
    parser = argparse.ArgumentParser(
        description="Genera resumen estadístico completo, advertencias de representación y gráficos bilingües (ES y EN)."
    )
    parser.add_argument("--input", "-i", required=True, help="Archivo TSV con metadatos maestros (generado por el script 1)")
    parser.add_argument("--output-dir", "-o", default="summary_report", help="Directorio de destino para reportes y gráficos")
    parser.add_argument("--lang", choices=["es", "en", "both"], default="both", help="Idioma de los gráficos y reportes (es, en, o both)")

    args = parser.parse_args()

    if not os.path.isfile(args.input):
        print(f"[ERROR] Archivo no encontrado: {args.input}", file=sys.stderr)
        sys.exit(1)

    rows = []
    with open(args.input, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(row)

    if not rows:
        print(f"[ERROR] Archivo vacío: {args.input}", file=sys.stderr)
        sys.exit(1)

    print(f"[ANALIZANDO] Analizando metadatos de {len(rows)} corridas...", flush=True)

    total_runs = len(rows)
    clade_counts = Counter()
    species_counts = Counter()
    genus_counts = Counter()
    platform_counts = Counter()
    model_counts = Counter()
    strategy_counts = Counter()
    bioprojects = set()
    model_to_platform = {}
    lengths = []
    bases_list = []
    wgs_count = 0
    non_wgs_count = 0

    for r in rows:
        raw_sp = clean_scientific_name(r.get("ScientificName", "Desconocido"))
        sp = normalize_species_name(raw_sp)
        species_counts[sp] += 1
        gen = get_genus(sp)
        if gen:
            genus_counts[gen] += 1

        cl = r.get("clado", "")
        if not cl or cl == "clado_desconocido":
            cl, _ = classify_nematode(sp, tax_id=r.get("TaxID", ""))
        clade_counts[cl] += 1

        plat = r.get("Platform", "OTRA").strip()
        platform_counts[plat] += 1

        mod = r.get("Model", "").strip()
        model_counts[mod] += 1
        if mod and plat:
            model_to_platform[mod] = plat

        strat = r.get("LibraryStrategy", "").strip()
        strategy_counts[strat] += 1
        if strat.upper() in ["WGS", "WGA"]:
            wgs_count += 1
        else:
            non_wgs_count += 1

        bp = r.get("BioProject", "").strip()
        if bp:
            bioprojects.add(bp)

        try:
            b = float(r.get("Bases", 0) or 0)
            if b > 0:
                bases_list.append(b)
        except ValueError:
            pass

        try:
            l = float(r.get("AvgLength", 0) or 0)
            if l > 0:
                lengths.append(l)
        except ValueError:
            pass

    clade_rep = analyze_representation(clade_counts, total_runs, over_thresh_pct=30.0, sub_thresh_pct=3.0, min_sub_count=3)
    species_rep = analyze_representation(species_counts, total_runs, over_thresh_pct=15.0, sub_thresh_pct=0.5, min_sub_count=1)
    genus_rep = analyze_representation(genus_counts, total_runs, over_thresh_pct=25.0, sub_thresh_pct=1.0, min_sub_count=1)

    data_summary = {
        "total_runs": total_runs,
        "clade_counts": clade_counts,
        "clade_representation": clade_rep,
        "species_counts": species_counts,
        "species_representation": species_rep,
        "genus_counts": genus_counts,
        "genus_representation": genus_rep,
        "platform_counts": platform_counts,
        "model_counts": model_counts,
        "model_to_platform": model_to_platform,
        "strategy_counts": strategy_counts,
        "bioprojects": bioprojects,
        "total_bases": sum(bases_list),
        "lengths": lengths,
        "wgs_count": wgs_count,
        "non_wgs_count": non_wgs_count
    }

    # Imprimir resumen de advertencias en consola
    print("\n" + "=" * 80, flush=True)
    print("  EVALUACIÓN DE REPRESENTACIÓN TAXONÓMICA Y SESGOS", flush=True)
    print("=" * 80, flush=True)
    print(">> SESGOS POR CLADO (NCBI Taxonomy / Blaxter 1998):")
    for c_id, inf in clade_rep.items():
        if inf["status"] != "EQUILIBRADO":
            print(f"  {inf['badge']} {CLADE_NAMES.get(c_id, c_id)}: {inf['count']:,} corridas ({inf['pct']:.1f}%) -> {inf['status']}", flush=True)

    print("\n>> GÉNEROS SOBRE-REPRESENTADOS (>25% de los datos):")
    over_g = [g for g in genus_rep.items() if g[1]["status"] == "SOBRE-REPRESENTADO"]
    if over_g:
        for g, inf in over_g:
            print(f"  ⚠️ Genero '{g.capitalize()}': {inf['count']:,} corridas ({inf['pct']:.1f}%)", flush=True)
    else:
        print("  (Ningún género sobrepasa el 25% del total)")

    print(f"\n>> GÉNEROS SUB-REPRESENTADOS: {sum(1 for g in genus_rep.values() if g['count'] == 1):,} géneros con una única corrida.", flush=True)
    print("=" * 80 + "\n", flush=True)

    # Generación de gráficos según idioma solicitado
    plots = {}
    if args.lang in ["es", "both"]:
        p_es = generate_single_plot(data_summary, args.output_dir, lang="es")
        plots["es"] = p_es
        md_es = os.path.join(args.output_dir, "resumen_nematodos_longreads_es.md")
        export_markdown_report_es(data_summary, md_es, png_path=p_es[0])
        # Compatibilidad con nombre anterior
        export_markdown_report_es(data_summary, os.path.join(args.output_dir, "resumen_nematodos_longreads.md"), png_path=p_es[0])

    if args.lang in ["en", "both"]:
        p_en = generate_single_plot(data_summary, args.output_dir, lang="en")
        plots["en"] = p_en
        md_en = os.path.join(args.output_dir, "summary_nematode_longreads_en.md")
        export_markdown_report_en(data_summary, md_en, png_path=p_en[0])

    # Exportar TSVs
    export_tsv_summaries(data_summary, args.output_dir)

    print(f"\n[ÉXITO] Todo el análisis y visualización bilingüe han concluido exitosamente.", flush=True)


if __name__ == "__main__":
    main()
