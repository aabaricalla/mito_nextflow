#!/usr/bin/env python3
"""
run_standalone_gbdraw.py
Ejecución autónoma de gbdraw circular sobre los resultados generados por el pipeline,
incorporando las etiquetas y nombres de genes (--labels out) y reemplazando las imágenes
PNG y SVG en las carpetas de resultados.
"""

import os
import sys
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

RESULTS_BASE = Path("/mnt/d/mitogenomas/mito_nextflow/results")
SIF_PATH = Path("/mnt/d/mitogenomas/mito_nextflow/resources/singularity/gbdraw.sif")

def check_svg_labels(svg_path: Path):
    """Analiza el SVG generado para listar etiquetas embebidas (<textPath>) y externas (<text>)."""
    try:
        tree = ET.parse(svg_path)
        root = tree.getroot()
        textpaths = []
        texts = []
        for elem in root.iter():
            tag = elem.tag.split("}")[-1] if "}" in elem.tag else elem.tag
            if tag == "textPath" and elem.text:
                t = elem.text.strip()
                if t and not t.endswith("kbp"):
                    textpaths.append(t)
            elif tag == "text" and elem.text:
                t = elem.text.strip()
                if t and not any(kw in t for kw in ["bp", "GC", "tRNA", "CDS", "rRNA", "Depth", "skew"]):
                    texts.append(t)
        return textpaths, texts
    except Exception as e:
        return [f"Error parsing SVG: {e}"], []

def process_sample(sample_dir: Path):
    sample_id = sample_dir.name
    print(f"\n=======================================================")
    print(f"Procesando muestra: {sample_id}")
    print(f"Directorio: {sample_dir}")

    # Detectar archivos GenBank y Depth
    # Caso 1: Archivo estándar
    gb_std = sample_dir / f"{sample_id}.gb"
    depth_file = sample_dir / f"{sample_id}_depth.tsv"
    prefix_std = sample_dir / f"{sample_id}_mitogenome_plot"

    targets = []
    if gb_std.exists() and depth_file.exists():
        targets.append(("estándar", gb_std, depth_file, prefix_std))

    # Caso 2: Archivo curado (si existe)
    gb_curated = sample_dir / f"{sample_id}_curated.gb"
    prefix_curated = sample_dir / f"{sample_id}_curated_mitogenome_plot"
    if gb_curated.exists() and depth_file.exists():
        targets.append(("curado", gb_curated, depth_file, prefix_curated))

    if not targets:
        # Fallback de búsqueda para nombres como Litoditis_marina
        gbs = list(sample_dir.glob("*.gb"))
        depths = list(sample_dir.glob("*_depth.tsv"))
        if gbs and depths:
            for gb in gbs:
                p_name = gb.stem + "_mitogenome_plot"
                targets.append(("genbank_detectado", gb, depths[0], sample_dir / p_name))

    if not targets:
        print(f"  [AVISO] No se encontraron pares .gb y _depth.tsv en {sample_dir}. Omitiendo.")
        return False

    success_all = True
    for tag, gb_path, depth_path, out_prefix in targets:
        print(f"  -> Generando gráfico circular ({tag}):")
        print(f"     GBK:   {gb_path.name}")
        print(f"     Depth: {depth_path.name}")
        print(f"     Out:   {out_prefix.name}.{{png,svg}}")

        cmd = [
            "singularity", "exec",
            "-B", "/mnt/d:/mnt/d",
            str(SIF_PATH),
            "gbdraw", "circular",
            "--gbk", str(gb_path),
            "--depth", str(depth_path),
            "-o", str(out_prefix),
            "-f", "png,svg",
            "-p", "psyche",
            "--separate_strands",
            "--labels", "out"
        ]

        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if res.returncode != 0:
            print(f"  [ERROR] Falló gbdraw:")
            print(res.stderr)
            success_all = False
            continue

        png_file = Path(f"{out_prefix}.png")
        svg_file = Path(f"{out_prefix}.svg")

        if png_file.exists() and svg_file.exists() and png_file.stat().st_size > 0 and svg_file.stat().st_size > 0:
            png_kb = png_file.stat().st_size / 1024
            svg_kb = svg_file.stat().st_size / 1024
            textpaths, texts = check_svg_labels(svg_file)
            print(f"  [OK] Creados con éxito:")
            print(f"       PNG: {png_file.name} ({png_kb:.1f} KB)")
            print(f"       SVG: {svg_file.name} ({svg_kb:.1f} KB)")
            print(f"       Genes embebidos detectados ({len(textpaths)}): {', '.join(textpaths[:8])}{'...' if len(textpaths) > 8 else ''}")
            print(f"       Etiquetas externas detectadas ({len(texts)}): {', '.join(texts[:6])}{'...' if len(texts) > 6 else ''}")
        else:
            print(f"  [ERROR] Archivos de salida no creados o vacíos.")
            success_all = False

    return success_all

def main():
    if not SIF_PATH.exists():
        print(f"ERROR: Contenedor SIF no encontrado en {SIF_PATH}")
        sys.exit(1)

    print("=================================================================")
    print(" INICIO DE REGENERACIÓN AUTÓNOMA DE DIAGRAMAS CIRCULARES GBDRAW ")
    print(" Configuración: -p psyche --separate_strands --labels out       ")
    print("=================================================================")

    target_dirs = []
    for clade_dir in sorted(RESULTS_BASE.glob("clado_*")):
        for sample_dir in sorted(clade_dir.iterdir()):
            if sample_dir.is_dir() and not sample_dir.name.startswith("."):
                target_dirs.append(sample_dir)

    print(f"Total de directorios detectados: {len(target_dirs)}")
    processed = 0
    failed = 0

    for s_dir in target_dirs:
        ok = process_sample(s_dir)
        if ok:
            processed += 1
        else:
            failed += 1

    print("\n=======================================================")
    print(f" RESUMEN FINAL: {processed} muestras procesadas correctamente, {failed} fallidas/omitidas.")
    print("=======================================================")

if __name__ == "__main__":
    main()
