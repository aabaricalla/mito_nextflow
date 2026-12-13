#!/usr/bin/env python3
"""
1_fetch_nematode_longreads.py
-----------------------------
Consulta masiva y extracción programática de metadatos de lecturas largas (PacBio y Nanopore)
de ADN de nematodos (Phylum Nematoda, TaxID 6231) desde NCBI-SRA y CNCB-GSA.

Mejoras incorporadas:
- Búsqueda incremental persistente: guarda el estado (.sra_query_state.json) y actualiza
  únicamente las corridas nuevas o modificadas desde la última fecha registrada.
- Re-clasificación biológica oficial basada en linaje de NCBI Taxonomy (con caché persistente).
- Deduplicación rigurosa con trazabilidad: columna 'repository_source' ('NCBI_SRA', 'CNCB_GSA', 'BOTH').
- Filtro estricto de ADN genómico (excluye metagenomas y transcriptomas).
"""

import argparse
import csv
from datetime import datetime
import io
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

try:
    from nematode_taxonomy import (
        classify_nematode,
        clean_scientific_name,
        fetch_ncbi_taxonomies,
        load_taxonomy_cache
    )
except ImportError:
    script_dir = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, script_dir)
    from nematode_taxonomy import (
        classify_nematode,
        clean_scientific_name,
        fetch_ncbi_taxonomies,
        load_taxonomy_cache
    )


USER_AGENT = "MitoNematodeMiner/2.0 (Research Pipeline; mailto:mitogenomas@pipeline.local)"


def make_request(url, params=None, headers=None, timeout=20, max_retries=2, delay=1):
    """Realiza una petición HTTP con reintentos y manejo de cabeceras."""
    if params:
        url = url + "?" + urllib.parse.urlencode(params)
    
    req_headers = {"User-Agent": USER_AGENT}
    if headers:
        req_headers.update(headers)

    req = urllib.request.Request(url, headers=req_headers)

    for attempt in range(1, max_retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                content_type = resp.headers.get("Content-Type", "")
                data = resp.read()
                return data, content_type
        except Exception as e:
            if attempt == max_retries:
                return None, ""
            time.sleep(delay * attempt)
    return None, ""


def get_state_file_path(output_path):
    """Genera la ruta del archivo de estado de búsqueda incremental."""
    base_dir = os.path.dirname(os.path.abspath(output_path))
    base_name = os.path.basename(output_path)
    state_filename = f".{base_name}.state.json"
    return os.path.join(base_dir, state_filename)


def load_query_state(state_path):
    """Carga el estado de la última búsqueda guardada."""
    if os.path.isfile(state_path):
        try:
            with open(state_path, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            return {}
    return {}


def save_query_state(state_path, state_data):
    """Persiste el estado de la búsqueda actual."""
    os.makedirs(os.path.dirname(os.path.abspath(state_path)), exist_ok=True)
    try:
        with open(state_path, "w", encoding="utf-8") as f:
            json.dump(state_data, f, indent=2)
    except Exception as e:
        print(f"[AVISO ESTADO] No se pudo guardar estado: {e}", file=sys.stderr)


def load_existing_tsv(tsv_path):
    """Carga corridas previamente guardadas en el archivo TSV de salida."""
    existing_runs = {}
    if os.path.isfile(tsv_path):
        try:
            with open(tsv_path, "r", encoding="utf-8") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    r_id = row.get("Run", "").strip()
                    if r_id:
                        existing_runs[r_id] = row
        except Exception as e:
            print(f"[AVISO TSV] Error leyendo TSV preexistente: {e}", file=sys.stderr)
    return existing_runs


def query_ncbi_sra(taxid=6231, limit=0, since_date=None, email=None, api_key=None, verbose=True):
    """
    Consulta NCBI-SRA para el taxón y plataformas PacBio/Nanopore filtrando solo ADN.
    Soporta búsqueda incremental filtrando por fecha (since_date en formato YYYY/MM/DD).
    """
    if verbose:
        modo_str = f"incremental desde {since_date}" if since_date else "completa (histórico)"
        print(f"[NCBI-SRA] Iniciando consulta {modo_str} para TaxID: {taxid}...", flush=True)

    # Filtro base estricto para Entrez SRA
    base_term = (
        f"txid{taxid}[Organism:exp] AND "
        f'("OXFORD_NANOPORE"[Platform] OR "PACBIO_SMRT"[Platform]) AND '
        f'("biomol dna"[Properties] OR "source genomic"[Properties]) NOT '
        f'"metagenomic"[LibrarySource]'
    )

    if since_date:
        term = f'{base_term} AND ("{since_date}"[PDAT] : "3000"[PDAT] OR "{since_date}"[MDAT] : "3000"[MDAT])'
    else:
        term = base_term

    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    search_params = {
        "db": "sra",
        "term": term,
        "usehistory": "y",
        "retmode": "json",
        "retmax": "10"
    }
    if email:
        search_params["email"] = email
    if api_key:
        search_params["api_key"] = api_key

    data, _ = make_request(esearch_url, search_params)
    if not data:
        print("[NCBI-SRA] No se pudo obtener respuesta de ESearch.", file=sys.stderr)
        return {}

    try:
        search_json = json.loads(data.decode("utf-8"))
        result = search_json.get("esearchresult", {})
        total_count = int(result.get("count", 0))
        webenv = result.get("webenv")
        query_key = result.get("querykey")
    except Exception as e:
        print(f"[NCBI-SRA] Error decodificando respuesta ESearch: {e}", file=sys.stderr)
        return {}

    if total_count == 0 or not webenv:
        if verbose:
            print("[NCBI-SRA] No se encontraron registros nuevos.", flush=True)
        return {}

    to_fetch = total_count if (limit <= 0 or limit > total_count) else limit
    if verbose:
        print(f"[NCBI-SRA] {total_count} corridas detectadas. Descargando metadatos para {to_fetch} corridas...", flush=True)

    efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    batch_size = 500
    ncbi_runs = {}

    for start in range(0, to_fetch, batch_size):
        chunk_size = min(batch_size, to_fetch - start)
        if verbose:
            print(f"  -> Descargando bloque {start + 1} a {start + chunk_size} de {to_fetch}...", flush=True)

        fetch_params = {
            "db": "sra",
            "WebEnv": webenv,
            "query_key": query_key,
            "rettype": "runinfo",
            "retmode": "text",
            "retstart": str(start),
            "retmax": str(chunk_size)
        }
        if email:
            fetch_params["email"] = email
        if api_key:
            fetch_params["api_key"] = api_key

        csv_bytes, _ = make_request(efetch_url, fetch_params)
        if not csv_bytes:
            continue

        try:
            csv_text = csv_bytes.decode("utf-8", errors="replace")
            reader = csv.DictReader(io.StringIO(csv_text))
            for row in reader:
                run_acc = row.get("Run", "").strip()
                if not run_acc:
                    continue

                lib_source = row.get("LibrarySource", "").strip().upper()
                if lib_source in ["METAGENOMIC", "TRANSCRIPTOMIC", "VIRAL RNA", "OTHER"]:
                    continue

                platform = row.get("Platform", "").strip().upper()
                if "PACBIO" in platform:
                    norm_platform = "PACBIO_SMRT"
                elif "NANOPORE" in platform or "OXFORD" in platform:
                    norm_platform = "OXFORD_NANOPORE"
                else:
                    norm_platform = platform

                ncbi_runs[run_acc] = {
                    "Run": run_acc,
                    "Experiment": row.get("Experiment", "").strip(),
                    "BioProject": row.get("BioProject", "").strip(),
                    "BioSample": row.get("BioSample", "").strip(),
                    "ScientificName": clean_scientific_name(row.get("ScientificName", "")),
                    "TaxID": row.get("TaxID", "").strip(),
                    "clado": "",  # Se asignará tras resolver linaje oficial de NCBI Taxonomy
                    "clado_evidence": "",
                    "Platform": norm_platform,
                    "Model": row.get("Model", "").strip(),
                    "LibraryStrategy": row.get("LibraryStrategy", "").strip(),
                    "LibrarySource": lib_source or "GENOMIC",
                    "LibrarySelection": row.get("LibrarySelection", "").strip(),
                    "LibraryLayout": row.get("LibraryLayout", "").strip(),
                    "Spots": row.get("spots", "0").strip(),
                    "Bases": row.get("bases", "0").strip(),
                    "AvgLength": row.get("avgLength", "0").strip(),
                    "ReleaseDate": row.get("ReleaseDate", "").strip(),
                    "Center": row.get("CenterName", "").strip(),
                    "repository_source": "NCBI_SRA"
                }
        except Exception as e:
            print(f"[NCBI-SRA] Error procesando bloque CSV: {e}", file=sys.stderr)

        time.sleep(0.35 if api_key else 0.7)

    if verbose:
        print(f"[NCBI-SRA] Extracción finalizada: {len(ncbi_runs)} corridas de ADN retenidas.", flush=True)
    return ncbi_runs


def query_cncb_gsa(limit=0, verbose=True):
    """
    Consulta CNCB-GSA (BIG Search API) para conjuntos de nematodos y lectura larga.
    Extrae proyectos nativos CRA y corridas CRR asociadas mediante getRunInfo.
    """
    if verbose:
        print("[CNCB-GSA] Consultando Genome Sequence Archive (CNCB-NGDC)...", flush=True)

    queries = [
        "Nematoda",
        "Caenorhabditis pacbio",
        "Caenorhabditis nanopore",
        "Meloidogyne pacbio",
        "Meloidogyne nanopore",
        "Brugia pacbio",
        "Trichuris pacbio"
    ]

    base_search_url = "https://ngdc.cncb.ac.cn/search/api/specific"
    cra_projects = set()
    gsa_runs = {}

    for q_term in queries:
        params = {
            "db": "gsa",
            "q": q_term,
            "page": "1",
            "size": "50"
        }
        data, _ = make_request(base_search_url, params, headers={"Accept": "application/json"}, timeout=10, max_retries=1)
        if not data:
            continue

        try:
            resp_json = json.loads(data.decode("utf-8"))
            items = resp_json.get("result", {}).get("data", {}).get("data", [])
            for item in items:
                item_id = item.get("id", "")
                item_url = item.get("url", "")
                cra_match = re.search(r"(CRA\d+)", item_url) or re.search(r"(CRA\d+)", item_id)
                if cra_match:
                    cra_projects.add(cra_match.group(1))
        except Exception:
            pass
        time.sleep(0.2)

    if verbose:
        print(f"[CNCB-GSA] Proyectos nativos CRA identificados: {len(cra_projects)} ({', '.join(sorted(cra_projects)) if cra_projects else 'ninguno nuevo'}).", flush=True)

    runinfo_url = "https://ngdc.cncb.ac.cn/gsa/search/getRunInfo"
    for cra_acc in cra_projects:
        data, _ = make_request(runinfo_url, {"acc": cra_acc}, timeout=15, max_retries=1)
        if not data:
            continue

        try:
            csv_text = data.decode("utf-8", errors="replace")
            reader = csv.DictReader(io.StringIO(csv_text))
            for row in reader:
                run_acc = row.get("Run", "").strip()
                if not run_acc:
                    continue

                lib_source = row.get("LibrarySource", "").strip().upper()
                if lib_source in ["METAGENOMIC", "TRANSCRIPTOMIC", "VIRAL RNA"]:
                    continue

                platform = row.get("Platform", "").strip().upper()
                if "PACBIO" in platform:
                    norm_platform = "PACBIO_SMRT"
                elif "NANOPORE" in platform or "OXFORD" in platform:
                    norm_platform = "OXFORD_NANOPORE"
                else:
                    norm_platform = platform

                gsa_runs[run_acc] = {
                    "Run": run_acc,
                    "Experiment": row.get("Experiment", "").strip(),
                    "BioProject": row.get("BioProject", cra_acc).strip(),
                    "BioSample": row.get("BioSample", "").strip(),
                    "ScientificName": clean_scientific_name(row.get("ScientificName", "")),
                    "TaxID": row.get("TaxID", "").strip(),
                    "clado": "",
                    "clado_evidence": "",
                    "Platform": norm_platform,
                    "Model": row.get("Model", "").strip(),
                    "LibraryStrategy": row.get("LibraryStrategy", "").strip(),
                    "LibrarySource": lib_source or "GENOMIC",
                    "LibrarySelection": row.get("LibrarySelection", "").strip(),
                    "LibraryLayout": row.get("LibraryLayout", "").strip(),
                    "Spots": row.get("spots", "0").strip(),
                    "Bases": row.get("bases", "0").strip(),
                    "AvgLength": row.get("avgLength", "0").strip(),
                    "ReleaseDate": row.get("ReleaseDate", "").strip(),
                    "Center": row.get("Center", "").strip(),
                    "repository_source": "CNCB_GSA"
                }
        except Exception as e:
            print(f"[CNCB-GSA] Error procesando getRunInfo para {cra_acc}: {e}", file=sys.stderr, flush=True)

    if verbose:
        print(f"[CNCB-GSA] Total de corridas nativas procesadas desde GSA: {len(gsa_runs)}.", flush=True)
    return gsa_runs


def annotate_clades(runs_dict, email=None, api_key=None, verbose=True):
    """
    Resuelve el linaje oficial de NCBI Taxonomy para todos los TaxIDs únicos y
    asigna el clado según Blaxter et al. 1998 a cada corrida.
    """
    unique_taxids = {r.get("TaxID", "").strip() for r in runs_dict.values() if r.get("TaxID", "").strip().isdigit()}
    if verbose:
        print(f"[TAXONOMÍA] Resolviendo linaje oficial para {len(unique_taxids)} TaxIDs únicos...", flush=True)

    tax_cache = fetch_ncbi_taxonomies(unique_taxids, email=email, api_key=api_key, verbose=verbose)

    for run_acc, meta in runs_dict.items():
        sci_name = meta.get("ScientificName", "")
        tid = meta.get("TaxID", "")
        clade, evidence = classify_nematode(sci_name, tax_id=tid, cache=tax_cache)
        meta["clado"] = clade
        meta["clado_evidence"] = evidence


def merge_and_deduplicate(base_runs, new_ncbi_runs, new_gsa_runs, verbose=True):
    """
    Unifica las corridas previas con las nuevas de NCBI y GSA asegurando cero duplicados.
    Actualiza la etiqueta repository_source ('NCBI_SRA', 'CNCB_GSA', 'BOTH').
    """
    if verbose:
        print("[UNIFICACIÓN] Fusionando y deduplicando corridas...", flush=True)

    combined = dict(base_runs)

    # 1. Integrar nuevos de NCBI
    for run_acc, meta in new_ncbi_runs.items():
        if run_acc in combined:
            # Si ya existía, preservar procedencia
            prev_src = combined[run_acc].get("repository_source", "NCBI_SRA")
            if "CNCB_GSA" in prev_src:
                meta["repository_source"] = "BOTH"
            combined[run_acc].update(meta)
        else:
            combined[run_acc] = dict(meta)

    # 2. Integrar nuevos de GSA
    both_count = 0
    for run_acc, gsa_meta in new_gsa_runs.items():
        if run_acc in combined:
            combined[run_acc]["repository_source"] = "BOTH"
            both_count += 1
            for k, v in gsa_meta.items():
                if k != "repository_source" and not combined[run_acc].get(k) and v:
                    combined[run_acc][k] = v
        else:
            combined[run_acc] = dict(gsa_meta)

    if verbose:
        ncbi_count = sum(1 for r in combined.values() if r.get("repository_source") == "NCBI_SRA")
        gsa_count = sum(1 for r in combined.values() if r.get("repository_source") == "CNCB_GSA")
        both_c = sum(1 for r in combined.values() if r.get("repository_source") == "BOTH")
        print(f"[RESUMEN UNIFICADO]")
        print(f"  - Total registros únicos en catálogo : {len(combined)}")
        print(f"  - Solo NCBI-SRA                      : {ncbi_count}")
        print(f"  - Solo CNCB-GSA                      : {gsa_count}")
        print(f"  - Ambos repositorios (INSDC espejo)  : {both_c}", flush=True)

    return combined


def export_metadata_tsv(runs_dict, output_path):
    """Exporta el diccionario de metadatos unificado a un archivo TSV estandarizado."""
    fieldnames = [
        "Run",
        "Experiment",
        "BioProject",
        "BioSample",
        "ScientificName",
        "TaxID",
        "clado",
        "clado_evidence",
        "Platform",
        "Model",
        "LibraryStrategy",
        "LibrarySource",
        "LibrarySelection",
        "LibraryLayout",
        "Spots",
        "Bases",
        "AvgLength",
        "ReleaseDate",
        "Center",
        "repository_source"
    ]

    # Ordenar por especie y luego por Run
    sorted_runs = sorted(runs_dict.values(), key=lambda r: (r.get("ScientificName", ""), r.get("Run", "")))

    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    with open(output_path, "w", newline="", encoding="utf-8") as out_f:
        writer = csv.DictWriter(out_f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in sorted_runs:
            filtered_row = {k: row.get(k, "") for k in fieldnames}
            writer.writerow(filtered_row)

    print(f"[ÉXITO] Tabla maestra de metadatos guardada en: {output_path} ({len(sorted_runs)} registros).", flush=True)


def main():
    parser = argparse.ArgumentParser(
        description="Consulta NCBI-SRA y CNCB-GSA con soporte incremental y clasificación por NCBI Taxonomy."
    )
    parser.add_argument("--taxid", type=int, default=6231, help="NCBI TaxID de Nematoda (defecto: 6231)")
    parser.add_argument("--limit-ncbi", type=int, default=0, help="Límite de registros a descargar de NCBI (0 = todos)")
    parser.add_argument("--output", "-o", default="nematoda_longreads_metadata.tsv", help="Ruta del archivo TSV de salida")
    parser.add_argument("--email", default="", help="Correo electrónico para NCBI Entrez")
    parser.add_argument("--api-key", default="", help="Clave de API para NCBI Entrez (10 req/s)")
    parser.add_argument("--force-refresh", action="store_true", help="Ignora la búsqueda incremental y descarga todo desde cero")
    parser.add_argument("--skip-gsa", action="store_true", help="Omitir la consulta a CNCB-GSA")
    parser.add_argument("--skip-ncbi", action="store_true", help="Omitir la consulta a NCBI-SRA")
    parser.add_argument("--quiet", action="store_true", help="Suprime mensajes de progreso detallados")

    args = parser.parse_args()
    verbose = not args.quiet

    start_time = time.time()
    current_search_date = datetime.now().strftime("%Y/%m/%d")

    # Gestión de estado de búsqueda incremental
    state_file = get_state_file_path(args.output)
    state = load_query_state(state_file)
    existing_runs = load_existing_tsv(args.output) if os.path.isfile(args.output) else {}

    since_date = None
    if not args.force_refresh and state.get("last_search_date") and existing_runs:
        since_date = state["last_search_date"]
        if verbose:
            print(f"[INCREMENTAL] Búsqueda previa detectada ({since_date}). Se consultarán únicamente corridas desde esa fecha.", flush=True)
    else:
        if verbose and not args.force_refresh:
            print("[COMPLETA] No se detectó búsqueda previa. Ejecutando descarga completa...", flush=True)
        elif verbose and args.force_refresh:
            print("[FORZADA] Bandera --force-refresh activa. Re-descargando catálogo completo...", flush=True)
        existing_runs = {}

    ncbi_results = {}
    if not args.skip_ncbi:
        ncbi_results = query_ncbi_sra(
            taxid=args.taxid,
            limit=args.limit_ncbi,
            since_date=since_date,
            email=args.email,
            api_key=args.api_key,
            verbose=verbose
        )

    gsa_results = {}
    if not args.skip_gsa:
        gsa_results = query_cncb_gsa(limit=0, verbose=verbose)

    # Fusionar registros existentes con nuevos
    unified = merge_and_deduplicate(existing_runs, ncbi_results, gsa_results, verbose=verbose)

    if not unified:
        print("[AVISO] No se obtuvieron registros de los repositorios.", file=sys.stderr)
        sys.exit(1)

    # Clasificación taxonómica oficial por linaje de NCBI Taxonomy
    annotate_clades(unified, email=args.email, api_key=args.api_key, verbose=verbose)

    # Exportar TSV
    export_metadata_tsv(unified, args.output)

    # Guardar nuevo estado incremental
    new_state = {
        "last_search_date": current_search_date,
        "last_timestamp": datetime.utcnow().isoformat() + "Z",
        "total_runs": len(unified),
        "taxid": args.taxid
    }
    save_query_state(state_file, new_state)

    elapsed = time.time() - start_time
    if verbose:
        print(f"[FINALIZADO] Proceso completado en {elapsed:.1f} segundos. Estado guardado en: {state_file}", flush=True)


if __name__ == "__main__":
    main()
