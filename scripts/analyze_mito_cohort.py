#!/usr/bin/env python3
"""
analyze_mito_cohort.py
----------------------
Suite de análisis post-ejecución para `mito_nextflow`.
Escanea el directorio de resultados (`results/clado_*/<sample_id>/`), cruza con
metadatos de SRA/GSA (`nematoda_longreads_metadata.tsv`) y genera:
  1. `cohort_samples_master.tsv`: métricas consolidadas por muestra (lecturas,
     ensamblaje, profundidad ponderada, GC, circularidad post-filtrado, genes
     anotados, orden génico rotado, homopolímeros, SNPs y SVs estratificados por
     nivel taxonómico de la referencia NCBI).
  2. `cohort_clade_summary.tsv`: estadísticos agregados por clado.
  3. `cohort_species_summary.tsv`: resumen por especie y tecnología (PacBio vs ONT).
  4. `cohort_gene_presence_matrix.tsv`: matriz de presencia de PCGs y rRNAs.
  5. `cohort_gene_orders.tsv`: catálogo de órdenes génicos rotados y frecuencias.
  6. `cohort_sv_snp_details.tsv`: tabla detallada de variantes estructurales (SVs).
  7. `cohort_exports/all_complete_mitogenomes.fasta` y `all_peptides.fasta` (streaming).
  8. `cohort_summary_report.md`: informe ejecutivo en Markdown.

Compatible con Python 3 estándar y con `resources/singularity/matplotlib.sif`.
"""

import argparse
import collections
import csv
import glob
import json
import os
import re
import statistics
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)

CORE_12_PCGS = [
    "COX1", "COX2", "COX3", "CYTB",
    "ATP6",
    "NAD1", "NAD2", "NAD3", "NAD4", "NAD4L", "NAD5", "NAD6",
]
ALL_13_PCGS = CORE_12_PCGS[:5] + ["ATP8"] + CORE_12_PCGS[5:]
RRNA_GENES = ["RRNS", "RRNL"]

GENE_ALIASES = {
    "COB": "CYTB",
    "CO1": "COX1", "COXI": "COX1",
    "CO2": "COX2", "COXII": "COX2",
    "CO3": "COX3", "COXIII": "COX3",
    "ND1": "NAD1", "ND2": "NAD2", "ND3": "NAD3",
    "ND4": "NAD4", "ND4L": "NAD4L", "ND5": "NAD5", "ND6": "NAD6",
    "A6": "ATP6", "A8": "ATP8",
    "12S": "RRNS", "S-RRNA": "RRNS", "RRN12": "RRNS",
    "16S": "RRNL", "L-RRNA": "RRNL", "RRN16": "RRNL",
}


def normalize_gene_symbol(raw_name):
    if not raw_name:
        return ""
    s = raw_name.strip().upper()
    if s.startswith("-"):
        s = s[1:]
    for prefix in ("GENE_", "TRANSCRIPT_"):
        if s.startswith(prefix):
            s = s[len(prefix):]
    s = re.sub(r"\(.*?\)", "", s)
    s = re.sub(r"_\d+$", "", s)
    s = s.replace("-", "_")
    return GENE_ALIASES.get(s, s)


def safe_float(val, default=0.0):
    try:
        if val is None or str(val).strip() in ("", "NA", "na", "None", "nan"):
            return default
        return float(val)
    except (ValueError, TypeError):
        return default


def safe_int(val, default=0):
    try:
        if val is None or str(val).strip() in ("", "NA", "na", "None", "nan"):
            return default
        return int(float(val))
    except (ValueError, TypeError):
        return default


def resolve_default_path(cli_val, default_name):
    if cli_val:
        if os.path.exists(cli_val):
            return cli_val
        cand_repo = os.path.join(REPO_ROOT, cli_val)
        if os.path.exists(cand_repo):
            return cand_repo
        return cli_val
    for base in (os.getcwd(), REPO_ROOT):
        cand = os.path.join(base, default_name)
        if os.path.exists(cand):
            return cand
    return default_name


def load_metadata_lookup(metadata_path, samples_paths):
    """Construye índices por Run y por sample_id esperado en mito_nextflow."""
    meta_by_run = {}
    if metadata_path and os.path.isfile(metadata_path):
        with open(metadata_path, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                meta_by_run[row["Run"].strip()] = row
    elif metadata_path:
        print(f"[AVISO] No se encontró tabla de metadatos '{metadata_path}'. Campos SRA/BioSample quedarán vacíos.", file=sys.stderr)

    tsv_files = []
    for sp_arg in samples_paths:
        if os.path.isdir(sp_arg):
            tsv_files.extend(sorted(glob.glob(os.path.join(sp_arg, "**", "*.tsv"), recursive=True)))
        elif os.path.isfile(sp_arg):
            tsv_files.append(sp_arg)

    if not tsv_files:
        print(f"[AVISO] No se encontraron tablas samples TSV en {samples_paths}. Tecnología/BioSample quedarán sin mapear.", file=sys.stderr)

    sample_lookup = {}
    for tsv_path in tsv_files:
        if os.path.basename(tsv_path) in ("batches_manifest.tsv", "dedup_biosample_report.tsv", "pilot_diversity_summary.tsv"):
            continue
        try:
            with open(tsv_path, "r", encoding="utf-8") as f:
                header_line = f.readline()
                if not header_line:
                    continue
                header = header_line.rstrip("\r\n").split("\t")
                if "especie" not in header or "proyectoSRA" not in header:
                    continue
                for line in f:
                    line = line.rstrip("\r\n")
                    stripped = line.lstrip()
                    if not stripped:
                        continue
                    if stripped.startswith("#"):
                        stripped = stripped[1:].lstrip()
                    parts = stripped.split("\t")
                    if len(parts) < 5:
                        continue
                    while len(parts) < len(header):
                        parts.append("")
                    row = dict(zip(header, parts))
                    sp = row.get("especie", "").strip().replace(" ", "_")
                    sra = row.get("proyectoSRA", "").strip()
                    if sra.lower() in ("-", "na", "none", "null"):
                        sra = ""
                    m = meta_by_run.get(sra, {})
                    info = {
                        "especie": row.get("especie", "").strip(),
                        "clado": row.get("clado", "").strip(),
                        "proyectoSRA": sra,
                        "BioSample": m.get("BioSample", ""),
                        "Platform": m.get("Platform", ""),
                        "Model": m.get("Model", ""),
                        "Pacbio_ONT": row.get("Pacbio_ONT", "").strip(),
                        "tipo_dato": row.get("tipo_dato", "").strip(),
                        "LibraryStrategy": m.get("LibraryStrategy", ""),
                        "raw_sra_gbp": round(safe_int(m.get("Bases")) / 1e9, 3) if m else 0.0,
                    }
                    if sra:
                        sample_lookup[f"{sp}_{sra}"] = info
                        sample_lookup[f"{sp}_ONT_{sra}"] = info
                        sample_lookup[f"{sp}_PACBIO_{sra}"] = info
                        sample_lookup[sra] = info
                    elif sp and sp not in sample_lookup:
                        # Registrar por especie únicamente si la fila corresponde a entrada local sin SRA
                        sample_lookup[sp] = info
        except Exception:
            continue
    return meta_by_run, sample_lookup


def parse_fasta_seqs(fasta_path):
    records = []
    if not fasta_path or not os.path.isfile(fasta_path) or os.path.getsize(fasta_path) == 0:
        return records, 0, 0, 0, 0.0, 0
    cur_h = None
    cur_s = []
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_h is not None:
                    records.append((cur_h, "".join(cur_s)))
                cur_h = line[1:].strip()
                cur_s = []
            else:
                cur_s.append(line)
        if cur_h is not None:
            records.append((cur_h, "".join(cur_s)))
    if not records:
        return records, 0, 0, 0, 0.0, 0
    lengths = [len(s) for _, s in records]
    tot = sum(lengths)
    gc = sum(s.upper().count("G") + s.upper().count("C") for _, s in records)
    ns = sum(s.upper().count("N") for _, s in records)
    gc_pct = (gc / tot * 100.0) if tot > 0 else 0.0
    return records, len(records), tot, max(lengths), round(gc_pct, 2), ns


def parse_kv_tsv(path):
    data = {}
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return data
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2:
                data[parts[0].strip()] = parts[1].strip()
    return data


def parse_filtering_comparison(path):
    res = {}
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return res
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            m = row.get("metric", "").strip()
            if m:
                res[m] = row
    return res


def parse_assembly_stats(path):
    rows = []
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return rows
    with open(path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rows.append(row)
    return rows


def parse_gff_annotations(gff_path):
    """
    Extrae PCGs, rRNAs, tRNAs, OH, circularidad y orden génico desde GFF3.
    Deduplica por (seqid, start, norm_gene) para evitar doble conteo cuando
    coexisten filas 'gene' y 'CDS' en el mismo locus.
    """
    pcgs = collections.Counter()
    rrnas = collections.Counter()
    trnas = collections.Counter()
    oh_count = 0
    region_flags = []
    ordered_features = []

    if not gff_path or not os.path.isfile(gff_path) or os.path.getsize(gff_path) == 0:
        return pcgs, rrnas, trnas, oh_count, None, ordered_features

    seen_pcg_loci = set()
    seen_rrna_loci = set()
    seen_trna_loci = set()

    with open(gff_path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            seqid = parts[0].strip()
            ftype = parts[2].strip()
            start = safe_int(parts[3])
            strand = parts[6].strip()
            attrs = parts[8]

            if ftype == "region" and "Is_circular=" in attrs:
                region_flags.append("is_circular=true" in attrs.lower())
                continue

            name_m = (
                re.search(r"(?i)\bName=([^;\s]+)", attrs)
                or re.search(r"(?i)\bgene=([^;\s]+)", attrs)
                or re.search(r"(?i)\bgene_id=([^;\s]+)", attrs)
                or re.search(r"(?i)\bID=([^;\s]+)", attrs)
            )
            raw_name = name_m.group(1).strip("'\"") if name_m else ""
            norm = normalize_gene_symbol(raw_name)
            if not norm:
                continue

            if ftype in ("gene", "CDS"):
                if norm in ALL_13_PCGS:
                    locus = (seqid, start, norm)
                    if locus not in seen_pcg_loci:
                        seen_pcg_loci.add(locus)
                        pcgs[norm] += 1
                        ordered_features.append((seqid, start, strand, norm))
            elif ftype == "rRNA":
                if norm in RRNA_GENES:
                    locus = (seqid, start, norm)
                    if locus not in seen_rrna_loci:
                        seen_rrna_loci.add(locus)
                        rrnas[norm] += 1
                        ordered_features.append((seqid, start, strand, norm))
            elif ftype == "tRNA":
                locus = (seqid, start, norm)
                if locus not in seen_trna_loci:
                    seen_trna_loci.add(locus)
                    trnas[norm] += 1
            elif ftype == "origin_of_replication":
                oh_count += 1

    ordered_features.sort(key=lambda x: (x[0], x[1]))
    gff_circular = all(region_flags) if region_flags else None
    return pcgs, rrnas, trnas, oh_count, gff_circular, ordered_features


def build_rotated_gene_order(ordered_features, geneorder_path, check_path):
    """
    Construye el orden génico preferentemente desde el GFF final rotado (post-curación);
    usa result.geneorder solo como respaldo si el GFF no contiene rasgos.
    """
    order_str = ""
    if ordered_features:
        tokens = []
        for _, _, strand, norm in ordered_features:
            sign = "-" if strand == "-" else ""
            tokens.append(f"{sign}{norm}")
        order_str = " ".join(tokens)
    elif geneorder_path and os.path.isfile(geneorder_path) and os.path.getsize(geneorder_path) > 0:
        tokens = []
        with open(geneorder_path, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith(">"):
                    continue
                for tok in line.split():
                    sign = "-" if tok.startswith("-") else ""
                    norm = normalize_gene_symbol(tok)
                    if norm in ALL_13_PCGS or norm in RRNA_GENES:
                        tokens.append(f"{sign}{norm}")
        order_str = " ".join(tokens)

    status = "UNKNOWN"
    if check_path and os.path.isfile(check_path):
        with open(check_path, "r", encoding="utf-8", errors="ignore") as f:
            txt = f.read()
        txt_up = txt.upper()
        if "NO SE ENCONTRARON ANOMAL" in txt_up:
            status = "OK"
        elif any(k in txt_up for k in ("ALERTAS ENCONTRADAS", "LLAMADO DE ATENCI", "HEBRA NEGATIVA", "ANOMAL", "ADVERTENCIA", "INVERT")):
            status = "ANOMALY"
        elif "VACÍA" in txt_up or "VACIA" in txt_up:
            status = "EMPTY"
    return order_str, status


def parse_annotation_summary(path):
    res = {"mitos_100pct": 0, "mitofinder_100pct": 0, "concordance_exact": 0, "ref_elements": 0}
    if not path or not os.path.isfile(path):
        return res
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        txt = f.read()
    m_tot = re.search(r"elementos biológicos indexados:\s*(\d+)", txt)
    m_mf = re.search(r"MitoFinder\s*:\s*(\d+)\s*/\s*(\d+)", txt)
    m_mt = re.search(r"MITOS2\s*:\s*(\d+)\s*/\s*(\d+)", txt)
    m_conc = (
        re.search(r"Concordancia exacta[^:]*:\s*(\d+)\s*/\s*(\d+)", txt)
        or re.search(r"Elementos con longitud 100% coincidente[^:]*:\s*(\d+)\s*/\s*(\d+)", txt)
    )
    if m_tot:
        res["ref_elements"] = int(m_tot.group(1))
    if m_mf:
        res["mitofinder_100pct"] = int(m_mf.group(1))
    if m_mt:
        res["mitos_100pct"] = int(m_mt.group(1))
    if m_conc:
        res["concordance_exact"] = int(m_conc.group(1))
    return res


def parse_reference_metadata(ref_fa, ref_gb, query_species):
    """Clasifica el nivel taxonómico de la referencia NCBI frente a la especie consultada."""
    if not os.path.isfile(ref_fa) or os.path.getsize(ref_fa) < 50:
        return False, "", "", "none"
    with open(ref_fa, "r", encoding="utf-8", errors="ignore") as f:
        first_line = f.readline()
    if first_line.startswith(">no_reference_available"):
        return False, "", "", "none"

    ref_acc = ""
    ref_org = ""
    if os.path.isfile(ref_gb) and os.path.getsize(ref_gb) > 50:
        with open(ref_gb, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("VERSION") and not ref_acc:
                    parts = line.split()
                    if len(parts) >= 2:
                        ref_acc = parts[1].strip()
                elif line.startswith("ACCESSION") and not ref_acc:
                    parts = line.split()
                    if len(parts) >= 2:
                        ref_acc = parts[1].strip()
                elif line.strip().startswith("ORGANISM") and not ref_org:
                    ref_org = line.strip()[len("ORGANISM"):].strip()
                    break

    q_words = [w.lower() for w in query_species.replace("_", " ").split() if w]
    r_words = [w.lower() for w in ref_org.replace("_", " ").split() if w]
    q_bin = " ".join(q_words[:2])
    r_bin = " ".join(r_words[:2])

    if not ref_org:
        tier = "unknown_ref"
    elif q_bin and r_bin and q_bin == r_bin:
        tier = "exact_species"
    elif q_words and r_words and q_words[0] == r_words[0]:
        tier = "congeneric"
    else:
        tier = "clade_fallback"
    return True, ref_acc, ref_org, tier


def parse_nucdiff_stat(path):
    res = {
        "nucdiff_total": 0,
        "nucdiff_substitutions": 0,
        "nucdiff_insertions": 0,
        "nucdiff_deletions": 0,
        "nucdiff_translocations": 0,
        "nucdiff_relocations": 0,
        "nucdiff_reshufflings": 0,
        "nucdiff_inversions": 0,
        "nucdiff_uncovered_regions": 0,
        "nucdiff_uncovered_bp": 0,
    }
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return res
    key_map = {
        "Total number": "nucdiff_total",
        "Insertions": "nucdiff_insertions",
        "Deletions": "nucdiff_deletions",
        "Substitutions": "nucdiff_substitutions",
        "Translocations": "nucdiff_translocations",
        "Relocations": "nucdiff_relocations",
        "Reshufflings": "nucdiff_reshufflings",
        "Inversions": "nucdiff_inversions",
        "Uncovered ref regions num": "nucdiff_uncovered_regions",
        "Uncovered ref regions len": "nucdiff_uncovered_bp",
    }
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2 and parts[0].strip() in key_map:
                res[key_map[parts[0].strip()]] = safe_int(parts[1])
    return res


def parse_nucdiff_struct_gff(path, sample_id, clado, species, ref_tier):
    sv_rows = []
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return sv_rows
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k.strip()] = v.strip()
            sv_len = safe_int(attrs.get("blk_len") or attrs.get("ins_len") or attrs.get("del_len") or (safe_int(parts[4]) - safe_int(parts[3]) + 1))
            sv_rows.append({
                "sample_id": sample_id,
                "clado": clado,
                "especie": species,
                "ref_match_tier": ref_tier,
                "sv_id": attrs.get("ID", ""),
                "sv_type": attrs.get("Name", parts[2]),
                "ref_seq": parts[0],
                "ref_start": parts[3],
                "ref_end": parts[4],
                "sv_len": sv_len,
                "query_seq": attrs.get("query_sequence", ""),
                "query_coord": attrs.get("query_coord", ""),
                "query_dir": attrs.get("query_dir", ""),
            })
    return sv_rows


def parse_nucdiff_vcf(path):
    total, snps, indels = 0, 0, 0
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return total, snps, indels
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 5:
                continue
            total += 1
            ref, alt = parts[3].strip(), parts[4].strip()
            alts = [a.strip() for a in alt.split(",") if a.strip()]
            if len(ref) == 1 and ref != "." and alts and all(len(a) == 1 and a != "." for a in alts):
                snps += 1
            else:
                indels += 1
    return total, snps, indels


def parse_dnadiff_report(path):
    res = {
        "dnadiff_ref_bp": 0,
        "dnadiff_qry_bp": 0,
        "dnadiff_aligned_ref_pct": 0.0,
        "dnadiff_aligned_qry_pct": 0.0,
        "dnadiff_avg_identity_1to1": 0.0,
        "dnadiff_breakpoints_qry": 0,
        "dnadiff_relocations_qry": 0,
        "dnadiff_translocations_qry": 0,
        "dnadiff_inversions_qry": 0,
        "dnadiff_total_snps": 0,
        "dnadiff_total_gsnps": 0,
    }
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return res
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        txt = f.read()

    def grab_two(label):
        m = re.search(rf"^{re.escape(label)}\s+([^\s]+)\s+([^\s]+)", txt, flags=re.M)
        return (m.group(1), m.group(2)) if m else (None, None)

    r_bp, q_bp = grab_two("TotalBases")
    if r_bp:
        res["dnadiff_ref_bp"] = safe_int(r_bp)
        res["dnadiff_qry_bp"] = safe_int(q_bp)

    m_al = re.search(r"^AlignedBases\s+\d+\(([\d.]+)%\)\s+\d+\(([\d.]+)%\)", txt, flags=re.M)
    if m_al:
        res["dnadiff_aligned_ref_pct"] = safe_float(m_al.group(1))
        res["dnadiff_aligned_qry_pct"] = safe_float(m_al.group(2))

    m_id = re.search(r"1-to-1.*?\n.*?AvgIdentity\s+([\d.]+)\s+([\d.]+)", txt, flags=re.S)
    if m_id:
        res["dnadiff_avg_identity_1to1"] = safe_float(m_id.group(2))

    for lbl, key in [
        ("Breakpoints", "dnadiff_breakpoints_qry"),
        ("Relocations", "dnadiff_relocations_qry"),
        ("Translocations", "dnadiff_translocations_qry"),
        ("Inversions", "dnadiff_inversions_qry"),
        ("TotalSNPs", "dnadiff_total_snps"),
        ("TotalGSNPs", "dnadiff_total_gsnps"),
    ]:
        _, qv = grab_two(lbl)
        if qv:
            res[key] = safe_int(qv)
    return res


def discover_sample_dirs(results_dir):
    """Descubre directorios de muestras dentro de results_dir (incluye fallos tempranos)."""
    discovered = []
    if not os.path.isdir(results_dir):
        return discovered

    abs_res = os.path.abspath(results_dir)
    root_base = os.path.basename(abs_res)
    skip_dirs = {
        "work", ".nextflow", "pipeline_info", "data", "validation",
        "mitos_annotation", "nucdiff", "dnadiff", "first_assembly",
        "filtered_assembly", "depth", "diamond", "homopolymer_curation",
        "annotation_comparison", "mitofinder_annotation", "host_mapping",
    }

    for root, dirs, files in os.walk(abs_res):
        rel = os.path.relpath(root, abs_res)
        parts = [] if rel == "." else rel.split(os.sep)
        dirs[:] = [d for d in dirs if d not in skip_dirs and not d.startswith("test_")]

        is_sample = (
            "final_assembly_circularization_report.json" in files
            or any(f.endswith("_assembly_stats.tsv") for f in files)
            or any(f.endswith("_final_summary_report.txt") for f in files)
            or any(f.endswith("_initial_read_stats.tsv") for f in files)
        )
        if is_sample:
            sample_id = os.path.basename(root)
            if len(parts) >= 2 and parts[0].startswith("clado_"):
                clado = parts[0]
            elif root_base.startswith("clado_"):
                clado = root_base
            else:
                clado = "unknown"
            discovered.append((clado, sample_id, root))
            dirs[:] = []
    discovered.sort(key=lambda x: (x[0], x[1]))
    return discovered


def infer_species_and_sra(sample_id, sample_lookup):
    if sample_id in sample_lookup:
        info = sample_lookup[sample_id]
        return info["especie"], info["proyectoSRA"], info
    m = re.match(r"^(.+?)_(?:ONT_|PACBIO_)?((?:SRR|ERR|DRR|CRR)\d+)$", sample_id)
    if m:
        sp = m.group(1).replace("_", " ")
        sra = m.group(2)
        info = sample_lookup.get(sra, {})
        return sp, sra, info
    return sample_id.replace("_", " "), "", {}


def find_first_existing(sample_dir, candidates):
    for rel in candidates:
        p = os.path.join(sample_dir, rel)
        if os.path.isfile(p):
            return p
    return ""


def write_tsv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        if rows:
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(
        description="Consolida y analiza resultados completos de mito_nextflow."
    )
    parser.add_argument("--results-dir", default="results", help="Directorio results/ de mito_nextflow")
    parser.add_argument("--metadata", default=None, help="Metadatos maestros (nematoda_longreads_metadata.tsv)")
    parser.add_argument("--samples", nargs="+", default=None, help="Tabla(s) samples TSV o carpeta (ej. batches_farm22)")
    parser.add_argument("--out-dir", default="cohort_analysis", help="Carpeta de salida del análisis")
    args = parser.parse_args()

    metadata_path = resolve_default_path(args.metadata, "nematoda_longreads_metadata.tsv")
    if args.samples:
        samples_paths = [resolve_default_path(s, s) for s in args.samples]
    else:
        samples_paths = [resolve_default_path(None, "samples_mito_nextflow.tsv")]

    _, sample_lookup = load_metadata_lookup(metadata_path, samples_paths)
    sample_dirs = discover_sample_dirs(args.results_dir)
    if not sample_dirs:
        sys.exit(f"[AVISO] No se encontraron muestras procesadas en: {args.results_dir}")

    print(f"[INFO] Muestras detectadas en '{args.results_dir}': {len(sample_dirs)}", flush=True)

    os.makedirs(args.out_dir, exist_ok=True)
    export_dir = os.path.join(args.out_dir, "cohort_exports")
    os.makedirs(export_dir, exist_ok=True)

    master_rows = []
    gene_matrix_rows = []
    sv_detail_rows = []
    gene_order_counter = collections.Counter()
    gene_order_clades = collections.defaultdict(collections.Counter)

    complete_fa_path = os.path.join(export_dir, "all_complete_mitogenomes.fasta")
    peptides_fa_path = os.path.join(export_dir, "all_peptides.fasta")
    complete_fa_count = 0
    peptides_fa_count = 0

    with open(complete_fa_path, "w", encoding="utf-8") as fa_out, open(peptides_fa_path, "w", encoding="utf-8") as pep_out:
        for clado, sample_id, sdir in sample_dirs:
            species, sra, meta_info = infer_species_and_sra(sample_id, sample_lookup)
            if clado == "unknown" and meta_info.get("clado"):
                clado = meta_info["clado"]

            # 1. Read stats & DIAMOND retention
            init_stats = parse_kv_tsv(find_first_existing(sdir, [f"{sample_id}_initial_read_stats.tsv"]))
            filt_stats = parse_kv_tsv(find_first_existing(sdir, [f"{sample_id}_filtered_read_stats.tsv"]))
            comp_stats = parse_filtering_comparison(find_first_existing(sdir, [f"{sample_id}_filtering_comparison.tsv"]))

            raw_reads = safe_int(init_stats.get("total_reads") or comp_stats.get("total_reads", {}).get("raw_reads"))
            raw_bases = safe_int(init_stats.get("total_bases") or comp_stats.get("total_bases", {}).get("raw_reads"))
            raw_n50 = safe_int(init_stats.get("n50_read_length") or comp_stats.get("n50_read_length", {}).get("raw_reads"))
            mt_reads = safe_int(filt_stats.get("total_reads") or comp_stats.get("total_reads", {}).get("filtered_mt_reads"))
            mt_bases = safe_int(filt_stats.get("total_bases") or comp_stats.get("total_bases", {}).get("filtered_mt_reads"))
            mt_n50 = safe_int(filt_stats.get("n50_read_length") or comp_stats.get("n50_read_length", {}).get("filtered_mt_reads"))
            ret_str = comp_stats.get("total_reads", {}).get("retention_pct", "").replace("%", "")
            mt_retention_pct = safe_float(ret_str, default=(mt_reads / raw_reads * 100.0 if raw_reads else 0.0))

            # 2. Assembly FASTA & depth ponderada por longitud de contig
            fasta_path = find_first_existing(sdir, [f"{sample_id}.fasta", "final_assembly_polished.fasta"])
            fasta_recs, n_contigs, fasta_bp, longest_contig_bp, gc_pct, n_ambig = parse_fasta_seqs(fasta_path)

            asm_rows = parse_assembly_stats(find_first_existing(sdir, [f"{sample_id}_assembly_stats.tsv"]))
            n_mols = len(asm_rows) if asm_rows else n_contigs
            w_depth_num, w_depth_den = 0.0, 0
            for r in asm_rows:
                c_len = safe_int(r.get("length"), default=1)
                c_dep = safe_float(r.get("average_depth"))
                w_depth_num += c_dep * max(c_len, 1)
                w_depth_den += max(c_len, 1)
            mean_depth = round(w_depth_num / w_depth_den, 2) if w_depth_den > 0 else 0.0
            mapped_reads = safe_int(asm_rows[0].get("mapped_reads")) if asm_rows else 0
            mapped_n50 = safe_int(asm_rows[0].get("mapped_reads_n50")) if asm_rows else 0
            mapping_rate = safe_float(asm_rows[0].get("mapping_rate (%)")) if asm_rows else 0.0

            # 3. Circularidad: priorizar topología POST-FILTRADO (filtered_assembly/assembly_topology.json)
            topo_json_path = os.path.join(sdir, "filtered_assembly", "assembly_topology.json")
            circ_json_path = os.path.join(sdir, "final_assembly_circularization_report.json")
            topo_data = {}
            circ_data = {}
            if os.path.isfile(topo_json_path):
                try:
                    with open(topo_json_path, "r", encoding="utf-8") as f:
                        topo_data = json.load(f)
                except Exception:
                    topo_data = {}
            if os.path.isfile(circ_json_path):
                try:
                    with open(circ_json_path, "r", encoding="utf-8") as f:
                        circ_data = json.load(f)
                except Exception:
                    circ_data = {}

            # 4. Anotación GFF & orden génico rotado
            gff_path = find_first_existing(sdir, [f"{sample_id}.gff", os.path.join("mitos_annotation", "result.gff")])
            pcgs, rrnas, trnas, oh_count, gff_circ, ordered_feats = parse_gff_annotations(gff_path)

            if "all_circular" in topo_data:
                is_circular = bool(topo_data.get("all_circular"))
                circ_source = "filtered_topology_json"
            elif "circular" in circ_data:
                is_circular = bool(circ_data.get("circular"))
                circ_source = "raw_circularization_json"
            else:
                is_circular = bool(gff_circ)
                circ_source = "gff_region"

            gfa_circular = bool(circ_data.get("gfa_circular", False))
            overlap_detected = bool(circ_data.get("overlap_detected", False))
            overlap_size = safe_int(circ_data.get("overlap_size"))

            n_pcgs_12 = sum(1 for g in CORE_12_PCGS if pcgs[g] > 0)
            n_pcgs_13 = sum(1 for g in ALL_13_PCGS if pcgs[g] > 0)
            has_atp8 = int(pcgs["ATP8"] > 0)
            n_rrnas = sum(1 for g in RRNA_GENES if rrnas[g] > 0)
            n_trnas = sum(1 for k, v in trnas.items() if v > 0)
            n_trna_copies = sum(trnas.values())
            missing_12 = ";".join(g for g in CORE_12_PCGS if pcgs[g] == 0)
            has_dup_core_pcg = any(pcgs[g] > 1 for g in CORE_12_PCGS)
            is_potential_concatemer = int(fasta_bp > 24000 or (n_mols == 1 and has_dup_core_pcg))

            geneorder_path = os.path.join(sdir, "mitos_annotation", "result.geneorder")
            check_order_path = os.path.join(sdir, "mitos_annotation", "check_gene_order.txt")
            gene_order_str, gene_order_status = build_rotated_gene_order(ordered_feats, geneorder_path, check_order_path)
            if gene_order_str:
                gene_order_counter[gene_order_str] += 1
                gene_order_clades[gene_order_str][clado] += 1

            ann_comp_files = glob.glob(os.path.join(sdir, "annotation_comparison", "*_annotation_summary.txt"))
            ann_comp = parse_annotation_summary(ann_comp_files[0] if ann_comp_files else "")

            # 5. Homopolímeros & hospedador
            hp_count_path = os.path.join(sdir, "homopolymer_curation", "corrections_count.txt")
            hp_corrections = 0
            if os.path.isfile(hp_count_path):
                with open(hp_count_path, "r", encoding="utf-8") as f:
                    hp_corrections = safe_int(f.read().strip())

            host_bams = glob.glob(os.path.join(sdir, "host_mapping", "*.bam"))
            host_bam_present = bool(host_bams and os.path.isfile(host_bams[0]))

            # 6. Referencia NCBI (con match_tier taxonómico), NucDiff y dnadiff
            ref_fa = os.path.join(sdir, "reference_mitogenome.fasta")
            ref_gb = os.path.join(sdir, "reference_mitogenome.gb")
            has_ref, ref_acc, ref_org, ref_tier = parse_reference_metadata(ref_fa, ref_gb, species)

            nuc_stat = parse_nucdiff_stat(find_first_existing(sdir, [os.path.join("nucdiff", f"{sample_id}_stat.out")]))
            nuc_svs = parse_nucdiff_struct_gff(
                find_first_existing(sdir, [os.path.join("nucdiff", f"{sample_id}_ref_struct.gff")]),
                sample_id, clado, species, ref_tier,
            )
            sv_detail_rows.extend(nuc_svs)
            sv_type_cnt = collections.Counter(r["sv_type"] for r in nuc_svs)
            vcf_tot, vcf_snps, vcf_indels = parse_nucdiff_vcf(
                find_first_existing(sdir, [os.path.join("nucdiff", f"{sample_id}_ref_snps.vcf")])
            )
            dnadiff = parse_dnadiff_report(
                find_first_existing(sdir, [os.path.join("dnadiff", f"{sample_id}_dnadiff.report")])
            )

            # 7. Clasificación estricta de completitud
            if fasta_bp == 0:
                asm_status = "Failed_Empty"
            elif is_circular and n_mols == 1 and n_pcgs_12 >= 11 and n_rrnas >= 1 and 10000 <= fasta_bp <= 30000:
                asm_status = "Complete_Circular"
            elif is_circular and n_mols > 1 and n_pcgs_12 >= 8:
                asm_status = "Multipartite_Circular"
            elif not is_circular and n_mols == 1 and n_pcgs_12 >= 11 and fasta_bp >= 10000:
                asm_status = "Complete_Linear"
            else:
                asm_status = "Partial_Assembly"

            # 8. Exports FASTA en streaming
            if fasta_recs and asm_status in ("Complete_Circular", "Multipartite_Circular", "Complete_Linear"):
                for idx_c, (_, seq) in enumerate(fasta_recs, start=1):
                    new_hdr = f">{sample_id}|contig={idx_c}|clado={clado}|species={species.replace(' ', '_')}|status={asm_status}|circular={is_circular}|len={len(seq)}"
                    fa_out.write(f"{new_hdr}\n{seq}\n")
                    complete_fa_count += 1

            pep_path = find_first_existing(sdir, [f"{sample_id}_peptides.fasta", os.path.join("mitos_annotation", f"{sample_id}_peptides.fasta")])
            pep_recs, *_ = parse_fasta_seqs(pep_path)
            for hdr, seq in pep_recs:
                pep_out.write(f">{sample_id}|{clado}|{hdr}\n{seq}\n")
                peptides_fa_count += 1

            master_rows.append({
                "sample_id": sample_id,
                "clado": clado,
                "especie": species,
                "proyectoSRA": sra,
                "BioSample": meta_info.get("BioSample", ""),
                "Pacbio_ONT": meta_info.get("Pacbio_ONT", ""),
                "tipo_dato": meta_info.get("tipo_dato", ""),
                "Model": meta_info.get("Model", ""),
                "assembly_status": asm_status,
                "circular": is_circular,
                "circularity_source": circ_source,
                "gfa_circular": gfa_circular,
                "overlap_detected": overlap_detected,
                "overlap_size": overlap_size,
                "n_molecules": n_mols,
                "assembly_bp": fasta_bp,
                "longest_contig_bp": longest_contig_bp,
                "gc_pct": gc_pct,
                "n_ambig_bp": n_ambig,
                "is_potential_concatemer": is_potential_concatemer,
                "mean_depth": mean_depth,
                "mapped_reads": mapped_reads,
                "mapped_reads_n50": mapped_n50,
                "mapping_rate_pct": mapping_rate,
                "raw_reads": raw_reads,
                "raw_bases": raw_bases,
                "raw_n50": raw_n50,
                "mt_reads": mt_reads,
                "mt_bases": mt_bases,
                "mt_n50": mt_n50,
                "mt_retention_pct": round(mt_retention_pct, 4),
                "n_pcgs_12core": n_pcgs_12,
                "n_pcgs_13all": n_pcgs_13,
                "has_atp8": has_atp8,
                "n_rrnas": n_rrnas,
                "n_trnas_unique": n_trnas,
                "n_trnas_copies": n_trna_copies,
                "n_oh_regions": oh_count,
                "missing_core_pcgs": missing_12,
                "gene_order_status": gene_order_status,
                "homopolymer_corrections": hp_corrections,
                "mitos_100pct_genes": ann_comp["mitos_100pct"],
                "mitofinder_100pct_genes": ann_comp["mitofinder_100pct"],
                "annotators_concordance": ann_comp["concordance_exact"],
                "host_bam_present": host_bam_present,
                "has_ncbi_reference": has_ref,
                "ref_accession": ref_acc,
                "ref_species": ref_org,
                "ref_match_tier": ref_tier,
                "dnadiff_avg_identity_1to1": dnadiff["dnadiff_avg_identity_1to1"],
                "dnadiff_aligned_qry_pct": dnadiff["dnadiff_aligned_qry_pct"],
                "dnadiff_breakpoints": dnadiff["dnadiff_breakpoints_qry"],
                "dnadiff_total_snps": dnadiff["dnadiff_total_snps"],
                "nucdiff_total_events": nuc_stat["nucdiff_total"],
                "nucdiff_substitutions": nuc_stat["nucdiff_substitutions"],
                "nucdiff_insertions": nuc_stat["nucdiff_insertions"],
                "nucdiff_deletions": nuc_stat["nucdiff_deletions"],
                "nucdiff_inversions": nuc_stat["nucdiff_inversions"],
                "nucdiff_relocations": nuc_stat["nucdiff_relocations"],
                "nucdiff_translocations": nuc_stat["nucdiff_translocations"],
                "nucdiff_sv_struct_count": len(nuc_svs),
                "nucdiff_sv_duplications": sv_type_cnt.get("duplication", 0) + sv_type_cnt.get("tandem_duplication", 0),
                "nucdiff_vcf_total": vcf_tot,
                "nucdiff_vcf_snps": vcf_snps,
                "nucdiff_vcf_indels": vcf_indels,
            })

            g_row = {"sample_id": sample_id, "clado": clado, "especie": species, "assembly_status": asm_status}
            for g in ALL_13_PCGS + RRNA_GENES:
                g_row[g] = pcgs[g] if g in ALL_13_PCGS else rrnas[g]
            g_row["TRNA_UNIQUE"] = n_trnas
            gene_matrix_rows.append(g_row)

    if complete_fa_count == 0:
        print("[AVISO] No hubo mitogenomas completos para exportar a all_complete_mitogenomes.fasta.", file=sys.stderr)
    if peptides_fa_count == 0:
        print("[AVISO] No hubo péptidos anotados para exportar a all_peptides.fasta.", file=sys.stderr)

    master_cols = list(master_rows[0].keys())
    gmat_cols = list(gene_matrix_rows[0].keys())
    sv_cols = ["sample_id", "clado", "especie", "ref_match_tier", "sv_id", "sv_type", "ref_seq", "ref_start", "ref_end", "sv_len", "query_seq", "query_coord", "query_dir"]

    master_path = os.path.join(args.out_dir, "cohort_samples_master.tsv")
    gmat_path = os.path.join(args.out_dir, "cohort_gene_presence_matrix.tsv")
    sv_path = os.path.join(args.out_dir, "cohort_sv_snp_details.tsv")
    gorder_path = os.path.join(args.out_dir, "cohort_gene_orders.tsv")
    clade_sum_path = os.path.join(args.out_dir, "cohort_clade_summary.tsv")
    sp_sum_path = os.path.join(args.out_dir, "cohort_species_summary.tsv")

    write_tsv(master_path, master_rows, master_cols)
    write_tsv(gmat_path, gene_matrix_rows, gmat_cols)
    write_tsv(sv_path, sv_detail_rows, sv_cols)

    with open(gorder_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["order_id", "count", "clades_breakdown", "gene_order"])
        for idx, (g_ord, cnt) in enumerate(gene_order_counter.most_common(), start=1):
            c_str = "; ".join(f"{k}:{v}" for k, v in sorted(gene_order_clades[g_ord].items()))
            writer.writerow([f"GO_{idx:03d}", cnt, c_str, g_ord])

    # Resumen por clado (variantes estratificadas estrictamente a referencias exact_species)
    by_clade = collections.defaultdict(list)
    for r in master_rows:
        by_clade[r["clado"]].append(r)
    clade_sum_rows = []
    for cl in sorted(by_clade.keys()):
        rs = by_clade[cl]
        valid_bp = [r["assembly_bp"] for r in rs if r["assembly_bp"] > 0]
        valid_dp = [r["mean_depth"] for r in rs if r["mean_depth"] > 0]
        exact_refs = [r for r in rs if r["ref_match_tier"] == "exact_species"]
        valid_id = [r["dnadiff_avg_identity_1to1"] for r in exact_refs if r["dnadiff_avg_identity_1to1"] > 0]
        clade_sum_rows.append({
            "clado": cl,
            "total_samples": len(rs),
            "unique_species": len({r["especie"] for r in rs}),
            "complete_circular": sum(1 for r in rs if r["assembly_status"] == "Complete_Circular"),
            "multipartite_circular": sum(1 for r in rs if r["assembly_status"] == "Multipartite_Circular"),
            "complete_linear": sum(1 for r in rs if r["assembly_status"] == "Complete_Linear"),
            "partial_or_failed": sum(1 for r in rs if r["assembly_status"] in ("Partial_Assembly", "Failed_Empty")),
            "median_bp": int(statistics.median(valid_bp)) if valid_bp else 0,
            "mean_depth": round(statistics.mean(valid_dp), 2) if valid_dp else 0.0,
            "mean_pcgs_12core": round(statistics.mean(r["n_pcgs_12core"] for r in rs), 2),
            "samples_with_atp8": sum(r["has_atp8"] for r in rs),
            "n_exact_species_ref": len(exact_refs),
            "mean_dnadiff_identity_exact_ref": round(statistics.mean(valid_id), 2) if valid_id else 0.0,
            "total_nucdiff_svs_exact_ref": sum(r["nucdiff_sv_struct_count"] for r in exact_refs),
            "total_nucdiff_snps_exact_ref": sum(r["nucdiff_vcf_snps"] for r in exact_refs),
        })
    write_tsv(clade_sum_path, clade_sum_rows, list(clade_sum_rows[0].keys()))

    # Resumen por especie y tecnología (filtrando ceros en profundidad y variantes)
    by_sp_tech = collections.defaultdict(list)
    for r in master_rows:
        by_sp_tech[(r["especie"], r["clado"], r["Pacbio_ONT"], r["tipo_dato"])].append(r)
    sp_sum_rows = []
    for (sp, cl, plat, td), rs in sorted(by_sp_tech.items()):
        valid_bp = [r["assembly_bp"] for r in rs if r["assembly_bp"] > 0]
        valid_dp = [r["mean_depth"] for r in rs if r["mean_depth"] > 0]
        exact_refs = [r for r in rs if r["ref_match_tier"] == "exact_species"]
        sp_sum_rows.append({
            "especie": sp,
            "clado": cl,
            "Pacbio_ONT": plat,
            "tipo_dato": td,
            "n_samples": len(rs),
            "unique_biosamples": len({r["BioSample"] for r in rs if r["BioSample"]}),
            "n_circular": sum(1 for r in rs if r["circular"]),
            "median_bp": int(statistics.median(valid_bp)) if valid_bp else 0,
            "max_pcgs_12core": max(r["n_pcgs_12core"] for r in rs),
            "mean_depth": round(statistics.mean(valid_dp), 2) if valid_dp else 0.0,
            "n_exact_species_ref": len(exact_refs),
            "mean_snps_vcf_exact_ref": round(statistics.mean(r["nucdiff_vcf_snps"] for r in exact_refs), 1) if exact_refs else 0.0,
            "mean_sv_struct_exact_ref": round(statistics.mean(r["nucdiff_sv_struct_count"] for r in exact_refs), 1) if exact_refs else 0.0,
        })
    write_tsv(sp_sum_path, sp_sum_rows, list(sp_sum_rows[0].keys()))

    tot = len(master_rows)
    n_circ = sum(1 for r in master_rows if r["circular"])
    n_comp = sum(1 for r in master_rows if r["assembly_status"] in ("Complete_Circular", "Multipartite_Circular", "Complete_Linear"))
    exact_sv_total = sum(r["nucdiff_sv_struct_count"] for r in master_rows if r["ref_match_tier"] == "exact_species")
    md_lines = [
        "# Reporte Consolidado del Cohorte `mito_nextflow`",
        "",
        "## 1. Resumen Global",
        f"- **Muestras procesadas analizadas**: **{tot}** ({len({r['especie'] for r in master_rows})} especies únicas)",
        f"- **Mitogenomas completos (Circulares + Lineales >=11 PCGs)**: **{n_comp}** ({(n_comp/tot*100):.1f}%)",
        f"- **Mitogenomas circulares confirmados (post-filtrado)**: **{n_circ}** ({(n_circ/tot*100):.1f}%)",
        f"- **Órdenes génicos rotados únicos detectados**: **{len(gene_order_counter)}**",
        f"- **Variantes estructurales NucDiff (solo referencias exact_species)**: **{exact_sv_total}** (total bruto incluyendo fallbacks: {len(sv_detail_rows)})",
        "",
        "## 2. Resumen por Clado",
        "",
        "| Clado | Muestras | Especies | Circulares (Unip.) | Multip. | Mediana (bp) | Prof. Media | PCGs (/12) | Ref Exactas | %ID Ref Exacta | SVs (Ref Exacta) | SNPs (Ref Exacta) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for cr in clade_sum_rows:
        md_lines.append(
            f"| `{cr['clado']}` | {cr['total_samples']} | {cr['unique_species']} | "
            f"{cr['complete_circular']} | {cr['multipartite_circular']} | {cr['median_bp']} | "
            f"{cr['mean_depth']}x | {cr['mean_pcgs_12core']} | {cr['n_exact_species_ref']} | "
            f"{cr['mean_dnadiff_identity_exact_ref']}% | {cr['total_nucdiff_svs_exact_ref']} | {cr['total_nucdiff_snps_exact_ref']} |"
        )
    md_lines.extend([
        "",
        "## 3. Archivos Generados",
        f"- Tabla maestra por muestra: `{master_path}`",
        f"- Resumen por clado / especie: `{clade_sum_path}`, `{sp_sum_path}`",
        f"- Matriz de presencia génica y órdenes génicos: `{gmat_path}`, `{gorder_path}`",
        f"- Detalle SVs y exports FASTA: `{sv_path}`, `{export_dir}/`",
    ])
    with open(os.path.join(args.out_dir, "cohort_summary_report.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(md_lines) + "\n")

    print(f"[OK] Análisis del cohorte completado en '{args.out_dir}': {tot} muestras ({n_comp} completas, {n_circ} circulares).")


if __name__ == "__main__":
    main()
