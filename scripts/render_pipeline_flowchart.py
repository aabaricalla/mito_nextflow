#!/usr/bin/env python3
"""
render_pipeline_flowchart.py
-----------------------------
Genera diagramas de flujo de alta resolución (300 DPI) para la arquitectura de
mito_nextflow v1.1.0 en Español e Inglés, optimizados para pósters científicos
y documentación técnica.
"""

import os
os.environ.setdefault("MPLCONFIGDIR", "/tmp")
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
import matplotlib.patches as patches

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR = os.path.join(SCRIPT_DIR, "poster_assets")
os.makedirs(OUTPUT_DIR, exist_ok=True)

LANGUAGES = {
    "es": {
        "title": "Arquitectura Modular del Pipeline mito_nextflow v1.1.0 (Nextflow DSL2)",
        "subtitle": "Flujo completo de extremo a extremo en 6 etapas (Singularity / Apptainer / Docker)",
        "steps": [
            (
                "1. Preflight & QC",
                "CHECK_SIFS -> VALIDATE_INPUTS\nReuso local / ENA / SRA\nEstadísticas crudas + NanoPlot\n(opcional)",
                "#2196F3",
            ),
            (
                "2. Captura DIAMOND",
                "DIAMOND BLASTX (--long-reads)\nCódigo genético maestro (5)\nFiltro MT + FASTQ Q40\nBoxplot, UpSet & Pre/Post QC",
                "#FF9800",
            ),
            (
                "3. Ensamble & Filtro",
                "Autocycler (4 suites, sin NECAT)\nHifiasm (-l 0) / Flye (N90)\nMinimap2 Self + DIAMOND Contigs\nFILTER_ASSEMBLY + Bandage GFA",
                "#4CAF50",
            ),
            (
                "4. Pulido & Curación",
                "Medaka HAC->SUP (opcional)\nAnotación prelim (MITOS2 / MF)\nCuración homopolímeros BAM\nRe-anotación si count > 0",
                "#9C27B0",
            ),
            (
                "5. Rotación & Sintenia",
                "ROTATE_ASSEMBLY a trnF (Phe)\n(Unipartito; en multipartito\nsolo contig objetivo)\nCOMPARE_ANNOTATIONS + Sintenia",
                "#E91E63",
            ),
            (
                "6. Cobertura & Reporte",
                "Profundidad (-Q 10) & -F 2308\nMapa circular gbdraw (PNG/SVG)\nRefSeq (Clados 1-5+C) / NucDiff\nHospedador + Reporte TXT/PDF",
                "#00BCD4",
            ),
        ],
        "filename": "pipeline_flowchart_es.png",
    },
    "en": {
        "title": "mito_nextflow v1.1.0 Modular Pipeline Architecture (Nextflow DSL2)",
        "subtitle": "End-to-end 6-stage mitogenome workflow (Singularity / Apptainer / Docker)",
        "steps": [
            (
                "1. Preflight & QC",
                "CHECK_SIFS -> VALIDATE_INPUTS\nLocal reuse / ENA / SRA\nRaw read stats + NanoPlot\n(optional)",
                "#2196F3",
            ),
            (
                "2. DIAMOND Capture",
                "DIAMOND BLASTX (--long-reads)\nMaster genetic code (5)\nMT filter + Q40 FASTQ\nBoxplot, UpSet & Pre/Post QC",
                "#FF9800",
            ),
            (
                "3. Assembly & Filter",
                "Autocycler (4 suites, no NECAT)\nHifiasm (-l 0) / Flye (N90)\nMinimap2 Self + DIAMOND Contigs\nFILTER_ASSEMBLY + Bandage GFA",
                "#4CAF50",
            ),
            (
                "4. Polish & Curation",
                "Medaka HAC->SUP (optional)\nPrelim annot (MITOS2 / MF)\nBAM homopolymer curation\nRe-annotation when count > 0",
                "#9C27B0",
            ),
            (
                "5. Rotation & Synteny",
                "ROTATE_ASSEMBLY to trnF (Phe)\n(Unipartite; target contig\nonly in multipartite)\nCOMPARE_ANNOTATIONS + Synteny",
                "#E91E63",
            ),
            (
                "6. Depth & Report",
                "Depth (-Q 10) & -F 2308 count\ngbdraw circular map (PNG/SVG)\nRefSeq (Clades 1-5+C) / NucDiff\nHost diag + TXT/PDF Report",
                "#00BCD4",
            ),
        ],
        "filename": "pipeline_flowchart_en.png",
    },
}


def render_flowchart(lang="en"):
    cfg = LANGUAGES[lang]
    fig, ax = plt.subplots(figsize=(15.5, 5.8), dpi=300)
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")
    ax.axis("off")

    steps = cfg["steps"]
    n_steps = len(steps)
    box_w = 2.15
    box_h = 2.85
    spacing = 0.38
    total_w = n_steps * box_w + (n_steps - 1) * spacing
    start_x = (15.5 - total_w) / 2.0
    y_pos = 1.15

    # Título y subtítulo
    ax.text(
        7.75, 5.08, cfg["title"],
        ha="center", va="center", fontsize=15.5, fontweight="bold", color="#0f223d",
    )
    ax.text(
        7.75, 4.60, cfg["subtitle"],
        ha="center", va="center", fontsize=10.0, color="#475569",
    )

    for i, (title, desc, color) in enumerate(steps):
        x = start_x + i * (box_w + spacing)

        # Sombra de la caja
        shadow = patches.FancyBboxPatch(
            (x + 0.04, y_pos - 0.04), box_w, box_h,
            boxstyle="round,pad=0.10,rounding_size=0.14",
            facecolor="#e2e8f0", edgecolor="none", zorder=1,
        )
        ax.add_patch(shadow)

        # Caja principal
        rect = patches.FancyBboxPatch(
            (x, y_pos), box_w, box_h,
            boxstyle="round,pad=0.10,rounding_size=0.14",
            facecolor="#f8fafc", edgecolor=color, linewidth=2.2, zorder=2,
        )
        ax.add_patch(rect)

        # Header de la caja
        header_h = 0.56
        header_rect = patches.FancyBboxPatch(
            (x, y_pos + box_h - header_h), box_w, header_h,
            boxstyle="round,pad=0.10,rounding_size=0.14",
            facecolor=color, edgecolor=color, linewidth=1.0, zorder=3,
        )
        ax.add_patch(header_rect)

        # Texto del header
        ax.text(
            x + box_w / 2.0, y_pos + box_h - header_h / 2.0, title,
            ha="center", va="center", fontsize=9.2, fontweight="bold",
            color="#ffffff", zorder=4,
        )

        # Texto del cuerpo
        ax.text(
            x + box_w / 2.0, y_pos + (box_h - header_h) / 2.0 - 0.02, desc,
            ha="center", va="center", fontsize=7.9, color="#1e293b",
            multialignment="center", linespacing=1.42, zorder=4,
        )

        # Flecha conectora
        if i < n_steps - 1:
            arrow_x = x + box_w + 0.08
            arrow_y = y_pos + box_h / 2.0
            ax.annotate(
                "", xy=(arrow_x + spacing - 0.16, arrow_y), xytext=(arrow_x, arrow_y),
                arrowprops=dict(arrowstyle="-|>", color="#0f223d", lw=2.2, mutation_scale=14),
                zorder=5,
            )

    ax.set_xlim(0, 15.5)
    ax.set_ylim(0.5, 5.5)

    out_path = os.path.join(OUTPUT_DIR, cfg["filename"])
    svg_path = os.path.splitext(out_path)[0] + ".svg"
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor=fig.get_facecolor(), edgecolor="none")
    fig.savefig(svg_path, format="svg", bbox_inches="tight", facecolor=fig.get_facecolor(), edgecolor="none")
    plt.close(fig)
    print(f"[OK] Diagramas generados: {out_path} y {svg_path}")
    return out_path


if __name__ == "__main__":
    render_flowchart("es")
    render_flowchart("en")
