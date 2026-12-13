#!/usr/bin/env python3
"""Validate all local prerequisites before the workflow starts expensive jobs."""

import argparse
import os
import sys
import re

try:
    import yaml
except ImportError:
    yaml = None


NULL_TOKENS = {"", "-", "na", "nan", "none", "null"}


def is_value(value):
    return value is not None and str(value).strip().lower() not in NULL_TOKENS


def compute_sample_id(row):
    especie = str(row.get("especie", "")).strip().replace(" ", "_") or "sample"
    acc = row.get("proyectoSRA")
    if is_value(acc):
        return f"{especie}_{str(acc).strip()}"
    return especie


def check_file(path, label, errors, project_dir=None):
    if os.path.isfile(path):
        return True
    if project_dir and os.path.isfile(os.path.join(project_dir, path)):
        return True
    errors.append(f"{label}: no existe o no es un archivo accesible: {path}")
    return False


def main():
    parser = argparse.ArgumentParser(description="Validate mitogenome pipeline inputs.")
    parser.add_argument("--config", required=False, default="", help="Deprecated legacy YAML (ignored when Nextflow params are passed)")
    parser.add_argument("--samples", required=True)
    parser.add_argument("--project-dir", required=False, default="")
    parser.add_argument("--mitos-refdir", required=False, default="")
    parser.add_argument("--mitos-refseqver", required=False, default="")
    parser.add_argument("--assembler", required=False, default="")
    parser.add_argument("--annotator", required=False, default="")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    project_dir = args.project_dir or os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    errors = []

    if args.assembler and args.assembler not in {"autocycler", "flye", "hifiasm"}:
        errors.append(f"Ensamblador inválido '{args.assembler}'. Valores permitidos: autocycler, flye, hifiasm.")
    if args.annotator and args.annotator not in {"mitos", "mitofinder", "both"}:
        errors.append(f"Anotador inválido '{args.annotator}'. Valores permitidos: mitos, mitofinder, both.")

    required_columns = {
        "especie", "clado", "proyectoSRA", "base_datos_proteica",
        "fastq", "Pacbio_ONT", "tipo_dato",
    }
    with open(args.samples, encoding="utf-8") as handle:
        rows = list(__import__("csv").DictReader(
            (line for line in handle if line.strip() and not line.lstrip().startswith("#")), delimiter="\t"
        ))
        columns = set(rows[0].keys()) if rows else set()

    missing_columns = sorted(required_columns - columns)
    if missing_columns:
        errors.append("Faltan columnas obligatorias en samples.tsv: " + ", ".join(missing_columns))
    if not rows:
        errors.append("samples.tsv no contiene muestras activas.")

    seen_ids = {}
    default_all_db = os.path.join(project_dir, "resources", "databases", "nematoda_all_clades_pcgs.dmnd")

    for index, row in enumerate(rows, start=2):
        sample = str(row.get("especie", "")).strip() or f"fila {index}"
        sample_id = compute_sample_id(row)
        if sample_id in seen_ids:
            errors.append(f"ID de muestra duplicado '{sample_id}' (filas {seen_ids[sample_id]} y {index}): causaría colisiones en joins y publishDir.")
        else:
            seen_ids[sample_id] = index

        clado = str(row.get("clado", "")).strip()
        fastq = row.get("fastq")
        accession = row.get("proyectoSRA")
        database = row.get("base_datos_proteica")
        if not is_value(fastq) and not is_value(accession):
            errors.append(f"{sample}: se requiere fastq local o proyectoSRA.")
        if is_value(fastq):
            check_file(str(fastq).strip(), f"{sample} FASTQ", errors, project_dir)

        clado_clean = ""
        m_c = re.search(r'(?i)(?:clado[_\s]?)?([1-5C])\b', clado)
        if m_c:
            clado_clean = f"clado_{m_c.group(1).upper()}"

        if not is_value(database):
            if clado_clean:
                default_db = os.path.join(project_dir, "resources", "databases", f"{clado_clean}_pcgs.dmnd")
                if os.path.isfile(default_db):
                    print(f"[INFO] Muestra '{sample_id}': base_datos_proteica vacía. Se utilizará automáticamente: {clado_clean}_pcgs.dmnd")
                elif os.path.isfile(default_all_db):
                    print(f"[INFO] Muestra '{sample_id}': base del clado '{clado_clean}' no encontrada; fallback automático a nematoda_all_clades_pcgs.dmnd.")
                else:
                    errors.append(f"{sample_id}: base_datos_proteica vacía y no se encontró '{default_db}' ni '{default_all_db}'.")
            else:
                if os.path.isfile(default_all_db):
                    print(f"[INFO] Muestra '{sample_id}': base_datos_proteica y clado vacíos. Se utilizará: nematoda_all_clades_pcgs.dmnd")
                else:
                    errors.append(f"{sample_id}: falta base_datos_proteica y no se encontró '{default_all_db}'.")
        else:
            db_path = str(database).strip()
            if check_file(db_path, f"{sample_id} base DIAMOND", errors, project_dir):
                if clado_clean:
                    db_name_lower = os.path.basename(db_path).lower()
                    if clado_clean.lower() not in db_name_lower and "nematoda_all_clades" not in db_name_lower:
                        print(f"[ADVERTENCIA] Muestra '{sample_id}': Pertenece a '{clado}', pero su base es '{os.path.basename(db_path)}'.", file=sys.stderr)

    # MITOS DB check (validar directorio padre y subdirectorio refseqver si fue especificado)
    mitos_refdir = args.mitos_refdir or os.path.join(project_dir, "resources", "mitos_db")
    if not os.path.isdir(str(mitos_refdir)):
        errors.append(f"Base MITOS no encontrada o no es un directorio válido (ruta buscada: {mitos_refdir})")
    elif args.mitos_refseqver:
        ver_dir = os.path.join(str(mitos_refdir), args.mitos_refseqver)
        if not os.path.isdir(ver_dir):
            errors.append(f"Versión MITOS2 '{args.mitos_refseqver}' no encontrada en '{ver_dir}'.")

    if errors:
        print("Validación inicial fallida:", file=sys.stderr)
        print("\n".join(f" - {error}" for error in errors), file=sys.stderr)
        sys.exit(1)

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as handle:
        handle.write("OK\n")
    print(f"Validación inicial correcta: {len(rows)} muestra(s).")


if __name__ == "__main__":
    main()
