#!/usr/bin/env python3
"""
2_generate_mito_samplesheet.py
------------------------------
Genera las hojas de entrada (samples.tsv) formateadas estrictamente para el
pipeline Nextflow DSL2 'mito_nextflow'.

Características:
- Ordenamiento estricto por especie para maximizar la reutilización de referencias mitocondriales.
- Recomendación automática de plataforma ('PacBio' u 'ONT') y tipo de dato ('hifi', 'pacbio-raw', 'nano-hq', 'nano-raw')
  según el equipo secuenciador y las características de corrida.
- Validación de Assay Type (LibraryStrategy): corridas WGS/WGA se mantienen activas;
  cualquier otro tipo genera una alerta destacada y se incluye comentada con '#' para proteger la ejecución.
- Particionado por lotes (batching): parámetro '-n' / '--batch-size' (0 = tabla única con todo; n > 0 = lotes de n muestras).
- Soporte para pre-descarga o asignación de mitogenomas de referencia compartidos por especie para evitar descargas redundantes.
- Requerimiento explícito de la base de datos de proteínas DIAMOND (--dmnd o --fasta-proteins).
"""

import argparse
import csv
import io
import json
import os
import re
import sys
import urllib.parse
import urllib.request

try:
    from nematode_taxonomy import (
        classify_nematode,
        clean_scientific_name,
        normalize_species_name,
        load_taxonomy_cache
    )
except ImportError:
    script_dir = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, script_dir)
    from nematode_taxonomy import (
        classify_nematode,
        clean_scientific_name,
        normalize_species_name,
        load_taxonomy_cache
    )


def recommend_platform_and_type(platform_str, model_str, avg_len=0, strategy="", selection=""):
    """
    Infiere y recomienda la plataforma y el tipo de dato para mito_nextflow:
    - Pacbio_ONT: 'PacBio' u 'ONT'
    - tipo_dato:
      * PacBio: 'hifi' (Revio, Sequel II/IIe CCS) vs 'pacbio-raw' (RS II, Sequel CLR)
      * ONT:    'nano-hq' (PromethION, GridION, R10) vs 'nano-raw' (MinION R9, raw)
    """
    platform_norm = str(platform_str).strip().upper()
    model_norm = str(model_str).strip().lower()
    strategy_norm = str(strategy).strip().upper()
    selection_norm = str(selection).strip().lower()

    is_pacbio = "PACBIO" in platform_norm or any(k in model_norm for k in ["revio", "sequel", "pacbio"])
    is_ont = "NANOPORE" in platform_norm or "OXFORD" in platform_norm or any(k in model_norm for k in ["minion", "gridion", "promethion", "flongle"])

    if is_pacbio:
        platform_rec = "PacBio"
        # Detección de HiFi (Revio, Sequel IIe, Sequel II o longitud típica de inserto HiFi)
        if any(hifi_kw in model_norm for hifi_kw in ["revio", "sequel ii", "sequel_2", "sequel 2", "ccs", "hifi"]):
            tipo_rec = "hifi"
            reason = f"Equipo PacBio HiFi ({model_str or 'Revio/Sequel II'})"
        elif any(clr_kw in model_norm for clr_kw in ["rs ii", "rs_ii", "rsii", "pacbio rs"]) or "clr" in model_norm:
            tipo_rec = "pacbio-raw"
            reason = f"Equipo PacBio tradicional CLR ({model_str or 'RS II'})"
        else:
            # Si el modelo es ambiguo (p.ej. 'Sequel' a secas), evaluar longitud media
            if avg_len > 0 and avg_len < 25000 and "pcr" not in selection_norm:
                tipo_rec = "hifi"
                reason = f"Modelo {model_str} con longitud media {avg_len} bp (probable HiFi)"
            else:
                tipo_rec = "pacbio-raw"
                reason = f"Modelo {model_str} tratado como lectura larga estándar"

    elif is_ont:
        platform_rec = "ONT"
        # Detección de High Quality (PromethION, GridION, P2 Solo, químicos R10)
        if any(hq_kw in model_norm for hq_kw in ["promethion", "gridion", "p2", "mk1c", "r10", "dorado"]):
            tipo_rec = "nano-hq"
            reason = f"Equipo Nanopore alta precisión ({model_str or 'PromethION/GridION'})"
        elif any(raw_kw in model_norm for raw_kw in ["minion", "flongle", "r9"]):
            tipo_rec = "nano-raw"
            reason = f"Equipo Nanopore ({model_str or 'MinION'}) modo estándar/R9"
        else:
            tipo_rec = "nano-hq"
            reason = f"Equipo ONT ({model_str}) recomendado como nano-hq"

    else:
        # Fallback genérico si no especifica plataforma clara
        if "pacbio" in str(platform_str).lower():
            platform_rec = "PacBio"
            tipo_rec = "hifi"
            reason = "Plataforma PacBio genérica"
        else:
            platform_rec = "ONT"
            tipo_rec = "nano-hq"
            reason = "Plataforma ONT por defecto"

    return platform_rec, tipo_rec, reason


def find_or_fetch_reference_mitogenome(species, ref_dir, auto_download=False):
    """
    Verifica si existe un mitogenoma de referencia local para la especie o busca en NCBI RefSeq.
    Retorna la ruta al archivo o el número de acceso si se encuentra.
    """
    if not species:
        return ""

    species_slug = species.strip().replace(" ", "_").lower()
    
    # 1. Verificar si existe en el directorio local de referencias
    if ref_dir and os.path.isdir(ref_dir):
        for ext in [".fasta", ".fa", ".fna", ".gb", ".genbank"]:
            candidate = os.path.join(ref_dir, f"{species_slug}{ext}")
            if os.path.isfile(candidate) and os.path.getsize(candidate) > 50:
                return candidate
            candidate_full = os.path.join(ref_dir, f"{species.replace(' ', '_')}_mitogenome{ext}")
            if os.path.isfile(candidate_full) and os.path.getsize(candidate_full) > 50:
                return candidate_full

    # 2. Si se solicita auto-descarga y no existe localmente, consultar NCBI
    if auto_download and ref_dir:
        os.makedirs(ref_dir, exist_ok=True)
        query = f'"{species}"[Organism] AND ("complete genome"[Title] OR "mitochondrion"[Title]) AND mitochondrion[filter] AND refseq[filter]'
        esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        params = {"db": "nuccore", "term": query, "retmode": "json", "retmax": "1"}
        try:
            req = urllib.request.Request(esearch_url + "?" + urllib.parse.urlencode(params), headers={"User-Agent": "MitoRefFinder/1.0"})
            with urllib.request.urlopen(req, timeout=10) as resp:
                data = json.loads(resp.read().decode())
                id_list = data.get("esearchresult", {}).get("idlist", [])
                if id_list:
                    uid = id_list[0]
                    # Descargar FASTA
                    efetch_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={uid}&rettype=fasta&retmode=text"
                    with urllib.request.urlopen(efetch_url, timeout=15) as f_resp:
                        fasta_content = f_resp.read().decode("utf-8")
                        if len(fasta_content) > 100:
                            target_file = os.path.join(ref_dir, f"{species_slug}_mitogenome.fasta")
                            with open(target_file, "w", encoding="utf-8") as out_f:
                                out_f.write(fasta_content)
                            print(f"[REFERENCIA] Descargado mitogenoma RefSeq para '{species}': {target_file}", flush=True)
                            return target_file
        except Exception as e:
            print(f"[ADVERTENCIA] Falló descarga de referencia RefSeq para '{species}': {e}", file=sys.stderr)

    return ""


def main():
    parser = argparse.ArgumentParser(
        description="Genera tablas TSV (samples.tsv) formateadas para mito_nextflow a partir de metadatos de lectura larga."
    )
    parser.add_argument("--input", "-i", required=True, help="Archivo TSV con metadatos (generado por el script 1)")
    parser.add_argument("--output", "-o", default="samples.tsv", help="Ruta o prefijo para la tabla TSV de salida")
    parser.add_argument("--dmnd", "--diamond-db", help="Ruta a la base de datos de proteínas DIAMOND (.dmnd)")
    parser.add_argument("--fasta-proteins", help="Ruta alternativa a un archivo FASTA de proteínas para DIAMOND")
    parser.add_argument("-n", "--batch-size", type=int, default=0, help="Número de muestras por tabla (0 = una sola tabla con todas)")
    parser.add_argument("--ref-dir", default="references", help="Directorio centralizado con mitogenomas de referencia")
    parser.add_argument("--fetch-refs", action="store_true", help="Descarga automáticamente de NCBI RefSeq el mitogenoma de referencia de cada especie única si no existe localmente")
    parser.add_argument("--default-clado", default="clado_5", help="Clado por defecto si la taxonomía no lo determina (defecto: clado_5)")
    parser.add_argument("--fastq-dir", help="Directorio local con archivos FASTQ preexistentes para mapear automáticamente")
    parser.add_argument("--genome-size", default="15000", help="Tamaño genómico mitocondrial esperado (defecto: 15000)")

    args = parser.parse_args()

    # Validar base de datos proteica requerida
    diamond_db = args.dmnd
    if not diamond_db and args.fasta_proteins:
        diamond_db = args.fasta_proteins

    if not diamond_db:
        print("[AVISO] No se especificó --dmnd ni --fasta-proteins.", file=sys.stderr, flush=True)
        # Si se ejecuta interactivamente, solicitar al usuario
        if sys.stdin.isatty():
            try:
                diamond_db = input("Por favor, ingrese la ruta del archivo .dmnd o fasta proteico: ").strip()
            except (EOFError, KeyboardInterrupt):
                diamond_db = ""

        if not diamond_db:
            print("\n[ERROR CRÍTICO] mito_nextflow requiere obligatoriamente una base de datos de proteínas DIAMOND.", file=sys.stderr)
            print("Por favor especifique: --dmnd /ruta/a/referencia.dmnd (ejemplo: /data/pam/team333/ab82/data/mito/config/celegans.dmnd)", file=sys.stderr)
            sys.exit(1)

    if not os.path.isfile(args.input):
        print(f"[ERROR] Archivo de entrada no encontrado: {args.input}", file=sys.stderr)
        sys.exit(1)

    # Leer metadatos del Script 1
    rows = []
    with open(args.input, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(row)

    if not rows:
        print(f"[ERROR] El archivo de entrada no contiene registros: {args.input}", file=sys.stderr)
        sys.exit(1)

    print(f"[PROCESANDO] Total de registros leídos: {len(rows)}", flush=True)

    # Cargar caché de taxonomía para clasificación oficial por NCBI Taxonomy si existe
    tax_cache = load_taxonomy_cache()

    # ORDENAMIENTO ESTRICTO POR ESPECIE (Requerimiento de usuario: correr con una única referencia agrupada)
    # y luego por identificador de corrida. Agrupa informalmente 'Genero sp.' para compartir referencia.
    rows.sort(key=lambda r: (normalize_species_name(r.get("ScientificName", "")).lower(), r.get("Run", "")))

    # Extraer especies únicas para gestión de referencias (agrupadas como 'Genero sp.')
    unique_species = sorted(list({normalize_species_name(r.get("ScientificName", "")) for r in rows if r.get("ScientificName")}))
    print(f"[ESPECIES] Se identificaron {len(unique_species)} especies únicas/grupos en el conjunto.", flush=True)

    # Pre-cargar o buscar referencias mitocondriales
    species_references = {}
    if args.ref_dir or args.fetch_refs:
        os.makedirs(args.ref_dir, exist_ok=True)
        for sp in unique_species:
            ref_path = find_or_fetch_reference_mitogenome(sp, args.ref_dir, auto_download=args.fetch_refs)
            if ref_path:
                species_references[sp] = ref_path

    # Procesar filas y generar registros para mito_nextflow
    processed_samples = []
    wgs_count = 0
    non_wgs_count = 0
    alerts = []

    for index, row in enumerate(rows, start=1):
        raw_name = clean_scientific_name(row.get("ScientificName", f"sample_{index}"))
        species = normalize_species_name(raw_name)
        run_acc = row.get("Run", "").strip()
        platform_raw = row.get("Platform", "")
        model_raw = row.get("Model", "")
        strategy = row.get("LibraryStrategy", "").strip()
        selection = row.get("LibrarySelection", "").strip()
        tax_id = row.get("TaxID", "").strip()
        clado = row.get("clado", "")
        if not clado or clado == "clado_desconocido":
            clado, _ = classify_nematode(species, tax_id=tax_id, cache=tax_cache, default=args.default_clado)

        try:
            avg_len = float(row.get("AvgLength", 0) or 0)
        except ValueError:
            avg_len = 0

        # Recomendación de plataforma y tipo de dato
        rec_platform, rec_tipo_dato, reason = recommend_platform_and_type(
            platform_raw, model_raw, avg_len=avg_len, strategy=strategy, selection=selection
        )

        # FASTQ local opcional
        local_fastq = ""
        if args.fastq_dir and os.path.isdir(args.fastq_dir):
            for ext in [".fastq.gz", ".fq.gz", ".fastq", ".fq"]:
                cand = os.path.join(args.fastq_dir, f"{run_acc}{ext}")
                if os.path.isfile(cand):
                    local_fastq = cand
                    break

        # Referencia mitocondrial
        ref_val = species_references.get(species, "")

        # Verificación de Assay Type:
        # WGS o WGA -> Secuenciación genómica completa
        # Cualquier otro valor -> ALERTA y la fila queda COMENTADA con '#'
        is_complete_genome = strategy.upper() in ["WGS", "WGA"]

        if is_complete_genome:
            wgs_count += 1
            is_commented = False
        else:
            non_wgs_count += 1
            is_commented = True
            disp_name = f"{species} (orig: {raw_name})" if raw_name != species else species
            msg = f"[ALERTA ASSAY TYPE] Corrida '{run_acc}' ({disp_name}): assay type='{strategy or 'NO_ESPECIFICADO'}' (no WGS/WGA). Se incluye comentada con '#' en la tabla."
            alerts.append(msg)

        sample_entry = {
            "is_commented": is_commented,
            "especie": species,
            "clado": clado,
            "proyectoSRA": run_acc,
            "base_datos_proteica": diamond_db,
            "fastq": local_fastq,
            "Pacbio_ONT": rec_platform,
            "tipo_dato": rec_tipo_dato,
            "hospedador": "",
            "referencia": ref_val,
            "genome_size": args.genome_size,
            "strategy": strategy,
            "recommendation_reason": reason
        }
        processed_samples.append(sample_entry)

    # Imprimir alertas de Assay Type
    if alerts:
        print("\n" + "=" * 80, flush=True)
        print(f"  ALERTAS DE ASSAY TYPE ({len(alerts)} corridas no-WGS/WGA detectadas)", flush=True)
        print("=" * 80, flush=True)
        for al in alerts[:15]:  # Mostrar las primeras 15 para no inundar consola
            print(f" - {al}", flush=True)
        if len(alerts) > 15:
            print(f" ... y {len(alerts) - 15} alertas adicionales similares.", flush=True)
        print("Nota: Estas muestras quedan prefijadas con '#' para no comprometer los ensambles del pipeline.\n", flush=True)

    print(f"[ESTADÍSTICAS]")
    print(f"  - Muestras WGS / WGA activas     : {wgs_count}")
    print(f"  - Muestras no-WGS/WGA (comentadas): {non_wgs_count}")

    # Columnas exactas requeridas por mito_nextflow
    columns = [
        "especie",
        "clado",
        "proyectoSRA",
        "base_datos_proteica",
        "fastq",
        "Pacbio_ONT",
        "tipo_dato",
        "hospedador",
        "referencia"
    ]

    # Particionamiento en lotes (batching)
    batch_size = args.batch_size
    batches = []

    if batch_size <= 0:
        # Lote único con todas las muestras
        batches.append((args.output, processed_samples))
    else:
        # Dividir en bloques de tamaño batch_size
        base_name, ext = os.path.splitext(args.output)
        if not ext:
            ext = ".tsv"
        total_batches = (len(processed_samples) + batch_size - 1) // batch_size
        for i in range(total_batches):
            chunk = processed_samples[i * batch_size : (i + 1) * batch_size]
            b_path = f"{base_name}_batch_{i + 1:03d}{ext}"
            batches.append((b_path, chunk))

    # Escritura de los archivos TSV
    for b_path, b_samples in batches:
        os.makedirs(os.path.dirname(os.path.abspath(b_path)) or ".", exist_ok=True)
        with open(b_path, "w", newline="", encoding="utf-8") as out_f:
            # Escribir cabecera estándar
            out_f.write("\t".join(columns) + "\n")
            for item in b_samples:
                row_vals = [str(item.get(col, "")) for col in columns]
                line_str = "\t".join(row_vals)
                if item["is_commented"]:
                    out_f.write("#" + line_str + "\n")
                else:
                    out_f.write(line_str + "\n")

        print(f"[GENERADO] Tabla TSV: {b_path} ({len(b_samples)} muestras; {sum(1 for s in b_samples if not s['is_commented'])} activas).", flush=True)

    # Si se crearon múltiples lotes, generar un archivo de manifiesto general
    if len(batches) > 1:
        manifest_path = os.path.join(os.path.dirname(os.path.abspath(args.output)) or ".", "batches_manifest.tsv")
        with open(manifest_path, "w", newline="", encoding="utf-8") as man_f:
            man_f.write("batch_file\ttotal_samples\tactive_wgs\tcommented\tspecies_list\n")
            for b_path, b_samples in batches:
                act = sum(1 for s in b_samples if not s['is_commented'])
                comm = sum(1 for s in b_samples if s['is_commented'])
                sp_list = "; ".join(sorted(list({s['especie'] for s in b_samples})))
                man_f.write(f"{os.path.basename(b_path)}\t{len(b_samples)}\t{act}\t{comm}\t{sp_list}\n")
        print(f"[MANIFIESTO] Resumen de lotes guardado en: {manifest_path}", flush=True)

    print("\n[ÉXITO] Generación de tablas de entrada finalizada correctamente.", flush=True)


if __name__ == "__main__":
    main()
