#!/usr/bin/env python3
"""
generate_farm22_batches.py
--------------------------
Genera una carpeta estructurada de tablas TSV (`batches_farm22/`) para la ejecución
escalonada de `mito_nextflow` en el clúster Sanger `farm22` (LSF + Singularity).

Características principales:
1. Deduplicación por `(especie, BioSample, Pacbio_ONT, tipo_dato)` para evitar
   procesar múltiples corridas técnicas del mismo individuo con la misma tecnología,
   eligiendo la corrida representativa en rango óptimo (2-50 Gbp).
2. Separación estricta por clado (`by_clade/clado_1..5/`, más clados extra si existen)
   con lotes balanceados por volumen de descarga (~100-150 Gbp por batch) y tope de muestras.
3. Aislamiento en `high_volume/` de especies con gran volumen (>= 10 entradas
   únicas BioSample+tech y Heterodera schachtii), también particionadas a ~100-150 Gbp,
   y archivo de corridas no-WGS comentadas (`archived_non_wgs/`).
4. Listado curado de diversidad y multi-tecnología (`pilot_diversity/`) equilibrado
   en los 5 clados, priorizando pares PacBio+ONT y diversidad de géneros/familias.
5. Asignación de bases proteicas DIAMOND por clado (`clado_X_pcgs.dmnd` y
   `nematoda_all_clades_pcgs.dmnd` para `clado_2`).
"""

import argparse
import collections
import csv
import json
import os
import sys

SAMPLESHEET_COLUMNS = [
    "especie",
    "clado",
    "proyectoSRA",
    "base_datos_proteica",
    "fastq",
    "Pacbio_ONT",
    "tipo_dato",
    "hospedador",
    "referencia",
]

CLADE_ORDER = ["clado_1", "clado_2", "clado_3", "clado_4", "clado_5", "clado_C"]

CLADE_DB_MAP = {
    "clado_1": "resources/databases/clado_1_pcgs.dmnd",
    "clado_2": "resources/databases/nematoda_all_clades_pcgs.dmnd",
    "clado_3": "resources/databases/clado_3_pcgs.dmnd",
    "clado_4": "resources/databases/clado_4_pcgs.dmnd",
    "clado_5": "resources/databases/clado_5_pcgs.dmnd",
    "clado_C": "resources/databases/clado_C_pcgs.dmnd",
}


def safe_int(val, default=0):
    try:
        if val is None or str(val).strip() in ("", "NA", "na", "None", "nan"):
            return default
        return int(float(val))
    except (ValueError, TypeError):
        return default


def safe_float(val, default=0.0):
    try:
        if val is None or str(val).strip() in ("", "NA", "na", "None", "nan"):
            return default
        return float(val)
    except (ValueError, TypeError):
        return default


def gbp(bases):
    return bases / 1e9


def get_clade_db(clado):
    return CLADE_DB_MAP.get(clado, "resources/databases/nematoda_all_clades_pcgs.dmnd")


def slugify_dir(name):
    """Genera nombres de subcarpeta seguros tanto en Linux como en Windows/NTFS (sin '.' final)."""
    s = name.strip().replace(" ", "_").replace("/", "_").rstrip("._ ")
    return s or "unknown_species"


def load_taxonomy_lineage(cache_path):
    """Carga lineage -> (order, family) desde taxonomy_cache.json si existe."""
    tax_info = {}
    if not cache_path or not os.path.isfile(cache_path):
        print(f"[AVISO] No se encontró taxonomy_cache.json en '{cache_path}'. Diversidad por familia degradada.", file=sys.stderr)
        return tax_info
    try:
        with open(cache_path, "r", encoding="utf-8") as f:
            data = json.load(f)
        for taxid, entry in data.items():
            lineage = entry.get("lineage", "")
            parts = [p.strip() for p in lineage.split(";") if p.strip()]
            family = next((p for p in parts if p.endswith("idae")), "")
            order = next((p for p in parts if p.endswith("ida") and not p.endswith("idae") and p != "Nematoda"), "")
            tax_info[str(taxid)] = {
                "order": order,
                "family": family,
                "lineage": lineage,
            }
    except Exception as exc:
        print(f"[AVISO] Error leyendo '{cache_path}': {exc}", file=sys.stderr)
    return tax_info


def select_representative_run(candidates):
    """
    Selecciona 1 corrida representativa dentro de un grupo
    (especie, clado, BioSample, Pacbio_ONT, tipo_dato):
      1. Si hay corridas en [2 Gbp, 50 Gbp], elige la de mayor tamaño dentro de ese rango.
      2. Si todas superan 50 Gbp, elige la menor (> 50 Gbp) para evitar descargas extremas.
      3. Si todas son < 2 Gbp, elige la de mayor tamaño (< 2 Gbp).
    """
    sweet = [c for c in candidates if 2e9 <= c["bases"] <= 50e9]
    if sweet:
        best = max(sweet, key=lambda c: (c["bases"], c["avg_len"], c["run"]))
        reason = "max_in_2_50Gbp"
    else:
        over = [c for c in candidates if c["bases"] > 50e9]
        if over:
            best = min(over, key=lambda c: (c["bases"], c["run"]))
            reason = "min_above_50Gbp"
        else:
            best = max(candidates, key=lambda c: (c["bases"], c["avg_len"], c["run"]))
            reason = "max_below_2Gbp"
    if len(candidates) == 1:
        reason = "single_run"
    return best, reason


def write_samplesheet(path, rows, commented=False):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    try:
        with open(path, "w", newline="", encoding="utf-8") as f:
            f.write("\t".join(SAMPLESHEET_COLUMNS) + "\n")
            for r in rows:
                vals = [str(r.get(col, "")) for col in SAMPLESHEET_COLUMNS]
                line = "\t".join(vals)
                f.write(("#" + line if commented else line) + "\n")
    except PermissionError:
        print(f"[AVISO] Permiso denegado al sobrescribir '{path}' (archivo abierto en otro proceso). Ciérralo y vuelve a ejecutar.", file=sys.stderr)
        return False
    return True


def pack_entries_into_batches(entries, target_gbp=125.0, max_gbp=150.0, max_samples=30):
    """
    Empaqueta entradas en lotes balanceados <= max_gbp y <= max_samples muestras,
    manteniendo juntas las corridas de una misma especie siempre que quepan.
    Retorna lista de tuplas (is_megarun_bool, [entries]).
    """
    megaruns = []
    normal_entries = []
    for e in entries:
        if gbp(e["bases"]) > max_gbp:
            megaruns.append(e)
        else:
            normal_entries.append(e)

    by_sp = collections.defaultdict(list)
    for e in normal_entries:
        by_sp[e["especie"]].append(e)

    blocks = []
    for sp in sorted(by_sp.keys()):
        sp_runs = sorted(by_sp[sp], key=lambda x: (-x["bases"], x["proyectoSRA"]))
        cur_block = []
        cur_gbp = 0.0
        for r in sp_runs:
            r_gbp = gbp(r["bases"])
            if cur_block and (cur_gbp + r_gbp > max_gbp or len(cur_block) >= max_samples):
                blocks.append((sp, cur_gbp, cur_block))
                cur_block = [r]
                cur_gbp = r_gbp
            else:
                cur_block.append(r)
                cur_gbp += r_gbp
        if cur_block:
            blocks.append((sp, cur_gbp, cur_block))

    blocks.sort(key=lambda b: (-b[1], b[0]))
    bins = []
    for sp, b_gbp, b_items in blocks:
        placed = False
        b_len = len(b_items)
        for bn in bins:
            if (
                any(x["especie"] == sp for x in bn["items"])
                and bn["gbp"] + b_gbp <= max_gbp
                and len(bn["items"]) + b_len <= max_samples
            ):
                bn["items"].extend(b_items)
                bn["gbp"] += b_gbp
                placed = True
                break
        if not placed:
            for bn in bins:
                if bn["gbp"] + b_gbp <= target_gbp and len(bn["items"]) + b_len <= max_samples:
                    bn["items"].extend(b_items)
                    bn["gbp"] += b_gbp
                    placed = True
                    break
        if not placed:
            for bn in bins:
                if bn["gbp"] + b_gbp <= max_gbp and len(bn["items"]) + b_len <= max_samples:
                    bn["items"].extend(b_items)
                    bn["gbp"] += b_gbp
                    placed = True
                    break
        if not placed:
            bins.append({"gbp": b_gbp, "items": list(b_items)})

    # Ordenar bins de mayor a menor carga (dejando el remanente al final)
    bins.sort(key=lambda bn: (-bn["gbp"], -len(bn["items"])))

    result = []
    for bn in bins:
        bn["items"].sort(key=lambda x: (x["especie"].lower(), x["proyectoSRA"]))
        result.append((False, bn["items"]))
    for mr in sorted(megaruns, key=lambda x: (-x["bases"], x["especie"])):
        result.append((True, [mr]))
    return result


def score_pilot_run(entry):
    """Puntúa una corrida para el piloto: prefiere 2-30 Gbp y tecnologías HiFi / nano-hq; penaliza 0-base."""
    g = gbp(entry["bases"])
    if entry["bases"] <= 0:
        size_score = 120.0
    elif 2.0 <= g <= 30.0:
        size_score = 0.0
    elif 0.5 <= g < 2.0:
        size_score = 10.0 + (2.0 - g)
    elif 30.0 < g <= 60.0:
        size_score = 15.0 + (g - 30.0) / 10.0
    elif g > 60.0:
        size_score = 50.0 + g / 10.0
    else:
        size_score = 40.0 + (0.5 - g) * 20.0

    td = entry["tipo_dato"]
    tech_pen = {"hifi": 0.0, "nano-hq": 0.5, "nano-raw": 3.0, "pacbio-raw": 4.0}.get(td, 5.0)
    return (size_score + tech_pen, abs(g - 12.0), entry["proyectoSRA"])


def build_diversity_pilot(dedup_entries, per_clade_species=13, dual_cap_per_clade=8):
    """
    Construye un listado piloto balanceado entre los 5 clados:
    - Prioriza especies con ambas tecnologías (PacBio + ONT)
    - Maximiza diversidad de géneros y familias por clado
    - Prefiere tamaños moderados (~2-30 Gbp) para ejecución rápida
    """
    by_clade_sp = collections.defaultdict(lambda: collections.defaultdict(list))
    for e in dedup_entries:
        if e["bases"] > 0:
            by_clade_sp[e["clado"]][e["especie"]].append(e)

    pilot_rows = []
    pilot_summary = []
    global_selected_species = set()

    for clado in CLADE_ORDER:
        sp_map = by_clade_sp.get(clado, {})
        dual_candidates = []
        single_candidates = []

        for sp, runs in sp_map.items():
            is_sp_level = not sp.endswith(" sp.") and " " in sp
            genus = sp.split()[0] if sp else sp
            family_raw = runs[0].get("family", "")
            family_key = family_raw or genus

            pb_runs = [r for r in runs if r["Pacbio_ONT"] == "PacBio"]
            ont_runs = [r for r in runs if r["Pacbio_ONT"] == "ONT"]

            if pb_runs and ont_runs:
                # Preferir pares del mismo BioSample cuando estén disponibles
                by_bs_pb = {r["BioSample"]: r for r in pb_runs}
                by_bs_ont = {r["BioSample"]: r for r in ont_runs}
                shared_bs = set(by_bs_pb) & set(by_bs_ont)
                if shared_bs:
                    best_bs = min(
                        shared_bs,
                        key=lambda bs: score_pilot_run(by_bs_pb[bs])[0] + score_pilot_run(by_bs_ont[bs])[0],
                    )
                    best_pb, best_ont = by_bs_pb[best_bs], by_bs_ont[best_bs]
                    tag = "Dual PacBio+ONT (same BioSample)"
                else:
                    best_pb = min(pb_runs, key=score_pilot_run)
                    best_ont = min(ont_runs, key=score_pilot_run)
                    tag = "Dual PacBio+ONT (diff BioSample)"
                pair_score = (
                    0 if is_sp_level else 1,
                    score_pilot_run(best_pb)[0] + score_pilot_run(best_ont)[0],
                    sp,
                )
                dual_candidates.append((pair_score, sp, genus, family_raw, family_key, [best_pb, best_ont], tag))
            else:
                best_any = min(runs, key=score_pilot_run)
                single_score = (
                    0 if is_sp_level else 1,
                    score_pilot_run(best_any)[0],
                    sp,
                )
                single_candidates.append((single_score, sp, genus, family_raw, family_key, [best_any], f"Single {best_any['Pacbio_ONT']}/{best_any['tipo_dato']}"))

        dual_candidates.sort(key=lambda x: x[0])
        single_candidates.sort(key=lambda x: x[0])

        seen_genera = set()
        seen_families = set()
        clade_selected = []

        for pass_mode in ("new_family_genus", "new_genus", "any"):
            for cand in dual_candidates:
                if len(clade_selected) >= dual_cap_per_clade or len(clade_selected) >= per_clade_species:
                    break
                _, sp, genus, family_raw, family_key, sel_runs, tag = cand
                if sp in global_selected_species:
                    continue
                if pass_mode == "new_family_genus" and (genus in seen_genera or family_key in seen_families):
                    continue
                if pass_mode == "new_genus" and genus in seen_genera:
                    continue
                global_selected_species.add(sp)
                seen_genera.add(genus)
                seen_families.add(family_key)
                clade_selected.append((sp, genus, family_raw or "UNKNOWN", sel_runs, tag))

        for pass_mode in ("new_family_genus", "new_genus", "any"):
            for cand in single_candidates + dual_candidates:
                if len(clade_selected) >= per_clade_species:
                    break
                _, sp, genus, family_raw, family_key, sel_runs, tag = cand
                if sp in global_selected_species:
                    continue
                if pass_mode == "new_family_genus" and (genus in seen_genera or family_key in seen_families):
                    continue
                if pass_mode == "new_genus" and genus in seen_genera:
                    continue
                global_selected_species.add(sp)
                seen_genera.add(genus)
                seen_families.add(family_key)
                clade_selected.append((sp, genus, family_raw or "UNKNOWN", sel_runs, tag))

        for sp, genus, family_disp, sel_runs, tag in sorted(clade_selected, key=lambda x: x[0]):
            for r in sel_runs:
                pilot_rows.append(r)
                pilot_summary.append({
                    "clado": clado,
                    "especie": sp,
                    "genero": genus,
                    "familia": family_disp,
                    "proyectoSRA": r["proyectoSRA"],
                    "BioSample": r["BioSample"],
                    "Pacbio_ONT": r["Pacbio_ONT"],
                    "tipo_dato": r["tipo_dato"],
                    "Model": r["Model"],
                    "gbp": f"{gbp(r['bases']):.2f}",
                    "criterio_seleccion": tag,
                })

    return pilot_rows, pilot_summary


def main():
    parser = argparse.ArgumentParser(
        description="Genera lotes TSV escalonados por clado y tamaño para farm22."
    )
    parser.add_argument("--metadata", default="nematoda_longreads_metadata.tsv", help="Ruta a nematoda_longreads_metadata.tsv")
    parser.add_argument("--samples", default="samples_mito_nextflow.tsv", help="Ruta a samples_mito_nextflow.tsv")
    parser.add_argument("--outdir", default="batches_farm22", help="Carpeta raíz de salida para los batches")
    parser.add_argument("--taxonomy-cache", default=None, help="Ruta a taxonomy_cache.json (opcional)")
    parser.add_argument("--target-gbp", type=float, default=125.0, help="Tamaño objetivo por batch en Gbp (defecto: 125.0)")
    parser.add_argument("--max-gbp", type=float, default=150.0, help="Tamaño máximo por batch en Gbp (defecto: 150.0)")
    parser.add_argument("--max-samples-per-batch", type=int, default=30, help="Máximo de muestras por batch (defecto: 30)")
    parser.add_argument("--high-vol-threshold", type=int, default=10, help="Mínimo de entradas BioSample+tech para aislar en high_volume/ (defecto: 10)")
    parser.add_argument("--pilot-per-clade", type=int, default=13, help="Especies por clado en el listado piloto de diversidad (defecto: 13)")
    args = parser.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    tax_cache_path = args.taxonomy_cache or os.path.join(script_dir, "taxonomy_cache.json")
    tax_cache = load_taxonomy_lineage(tax_cache_path)

    if not os.path.isfile(args.metadata) or not os.path.isfile(args.samples):
        sys.exit(f"[ERROR] No se encontraron {args.metadata} o {args.samples}")

    meta_by_run = {}
    with open(args.metadata, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meta_by_run[row["Run"].strip()] = row

    active_raw = []
    commented_h_schachtii = []
    commented_other = []
    missing_meta_runs = []

    with open(args.samples, "r", encoding="utf-8") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        for line in f:
            line = line.rstrip("\r\n")
            stripped = line.lstrip()
            if not stripped:
                continue
            is_comm = stripped.startswith("#")
            clean_line = stripped[1:].lstrip() if is_comm else line
            parts = clean_line.split("\t")
            if is_comm and len(parts) < 6:
                continue  # Comentario en prosa, no una fila de muestra comentada
            while len(parts) < len(header):
                parts.append("")
            row = dict(zip(header, parts))
            run = row.get("proyectoSRA", "").strip()
            if not row.get("especie", "").strip() or not run:
                continue
            m = meta_by_run.get(run)
            if m is None:
                m = {}
                if not is_comm:
                    missing_meta_runs.append(run)
            bases = safe_int(m.get("Bases"))
            avg_len = safe_float(m.get("AvgLength"))
            taxid = str(m.get("TaxID") or "").strip()
            t_info = tax_cache.get(taxid, {})
            clado_norm = row.get("clado", "").strip() or "clado_desconocido"

            entry = {
                "especie": row["especie"].strip(),
                "clado": clado_norm,
                "proyectoSRA": run,
                "base_datos_proteica": get_clade_db(clado_norm),
                "fastq": row.get("fastq", "").strip(),
                "Pacbio_ONT": row.get("Pacbio_ONT", "").strip(),
                "tipo_dato": row.get("tipo_dato", "").strip(),
                "hospedador": row.get("hospedador", "").strip(),
                "referencia": row.get("referencia", "").strip(),
                "BioSample": (m.get("BioSample") or f"NO_BIOSAMPLE_{run}").strip(),
                "Platform": m.get("Platform", "").strip(),
                "Model": m.get("Model", "").strip(),
                "LibraryStrategy": m.get("LibraryStrategy", "").strip(),
                "TaxID": taxid,
                "family": t_info.get("family", ""),
                "order": t_info.get("order", ""),
                "bases": bases,
                "avg_len": avg_len,
                "run": run,
            }
            if is_comm:
                if entry["especie"] == "Heterodera schachtii":
                    commented_h_schachtii.append(entry)
                else:
                    commented_other.append(entry)
            else:
                active_raw.append(entry)

    if missing_meta_runs:
        print(f"[AVISO] {len(missing_meta_runs)} corridas activas no encontradas en metadata (bases=0): {missing_meta_runs[:5]}", file=sys.stderr)

    # Deduplicar por (especie, clado, BioSample, Pacbio_ONT, tipo_dato)
    groups = collections.defaultdict(list)
    for e in active_raw:
        key = (e["especie"], e["clado"], e["BioSample"], e["Pacbio_ONT"], e["tipo_dato"])
        groups[key].append(e)

    dedup_entries = []
    dedup_report_rows = []
    for key in sorted(groups.keys()):
        cands = groups[key]
        best, reason = select_representative_run(cands)
        dedup_entries.append(best)
        discarded = [c for c in cands if c["run"] != best["run"]]
        dedup_report_rows.append({
            "especie": key[0],
            "clado": key[1],
            "BioSample": key[2],
            "Pacbio_ONT": key[3],
            "tipo_dato": key[4],
            "n_runs_total": len(cands),
            "selected_run": best["run"],
            "selected_gbp": f"{gbp(best['bases']):.3f}",
            "discarded_runs": ",".join(c["run"] for c in discarded),
            "discarded_gbp_sum": f"{gbp(sum(c['bases'] for c in discarded)):.3f}",
            "selection_reason": reason,
        })

    # Separar especies de alto volumen
    sp_counts = collections.Counter(e["especie"] for e in dedup_entries)
    high_vol_species = {sp for sp, cnt in sp_counts.items() if cnt >= args.high_vol_threshold}
    high_vol_species.add("Heterodera schachtii")

    main_by_clade = collections.defaultdict(list)
    hv_by_species = collections.defaultdict(list)
    for e in dedup_entries:
        if e["especie"] in high_vol_species:
            hv_by_species[e["especie"]].append(e)
        else:
            main_by_clade[e["clado"]].append(e)

    os.makedirs(args.outdir, exist_ok=True)
    manifest_rows = []

    def register_batch(rel_path, group, clado, rows, status="ACTIVE_WGS"):
        tot_gbp = sum(gbp(r["bases"]) for r in rows)
        spp = sorted({r["especie"] for r in rows})
        techs = collections.Counter(f"{r['Pacbio_ONT']}/{r['tipo_dato']}" for r in rows)
        tech_str = "; ".join(f"{k}:{v}" for k, v in sorted(techs.items()))
        manifest_rows.append({
            "batch_file": rel_path.replace("\\", "/"),
            "group": group,
            "clado": clado,
            "status": status,
            "n_samples": len(rows),
            "n_species": len(spp),
            "total_gbp": f"{tot_gbp:.2f}",
            "technologies": tech_str,
            "species_preview": "; ".join(spp[:8]) + (" ..." if len(spp) > 8 else ""),
        })

    # Escribir by_clade/ incluyendo cualquier clado fuera de CLADE_ORDER
    all_clades_main = CLADE_ORDER + sorted(set(main_by_clade.keys()) - set(CLADE_ORDER))
    for clado in all_clades_main:
        entries = main_by_clade.get(clado, [])
        if not entries:
            continue
        packed = pack_entries_into_batches(
            entries, target_gbp=args.target_gbp, max_gbp=args.max_gbp, max_samples=args.max_samples_per_batch
        )
        normal_idx = 0
        mega_idx = 0
        for is_mega, b_rows in packed:
            if is_mega:
                mega_idx += 1
                fname = f"{clado}_megarun_{mega_idx:02d}.tsv"
            else:
                normal_idx += 1
                fname = f"{clado}_batch_{normal_idx:02d}.tsv"
            rel = os.path.join("by_clade", clado, fname)
            write_samplesheet(os.path.join(args.outdir, rel), b_rows, commented=False)
            register_batch(rel, "by_clade", clado, b_rows, status="ACTIVE_MEGARUN" if is_mega else "ACTIVE_WGS")

    # Escribir high_volume/
    for sp in sorted(hv_by_species):
        sp_slug = slugify_dir(sp)
        sp_entries = hv_by_species.get(sp, [])
        if sp == "Heterodera schachtii":
            if sp_entries:
                packed_hs = pack_entries_into_batches(
                    sp_entries, target_gbp=args.target_gbp, max_gbp=args.max_gbp, max_samples=args.max_samples_per_batch
                )
                for idx_hs, (is_mega, b_rows) in enumerate(packed_hs, start=1):
                    fname = f"{sp_slug}_wgs.tsv" if len(packed_hs) == 1 else f"{sp_slug}_wgs_batch_{idx_hs:02d}.tsv"
                    rel_wgs = os.path.join("high_volume", sp_slug, fname)
                    write_samplesheet(os.path.join(args.outdir, rel_wgs), b_rows, commented=False)
                    register_batch(rel_wgs, "high_volume", "clado_4", b_rows, status="ACTIVE_MEGARUN" if is_mega else "ACTIVE_WGS")
            if commented_h_schachtii:
                rel_arch = os.path.join("high_volume", sp_slug, f"{sp_slug}_other_archived.tsv")
                write_samplesheet(os.path.join(args.outdir, rel_arch), commented_h_schachtii, commented=True)
                register_batch(rel_arch, "high_volume_archived", "clado_4", commented_h_schachtii, status="ARCHIVED_COMMENTED_NON_WGS")
        else:
            if not sp_entries:
                continue
            clado_label = ";".join(sorted({e["clado"] for e in sp_entries}))
            packed = pack_entries_into_batches(
                sp_entries, target_gbp=args.target_gbp, max_gbp=args.max_gbp, max_samples=args.max_samples_per_batch
            )
            normal_idx = 0
            mega_idx = 0
            for is_mega, b_rows in packed:
                if is_mega:
                    mega_idx += 1
                    fname = f"{sp_slug}_megarun_{mega_idx:02d}.tsv"
                else:
                    normal_idx += 1
                    fname = f"{sp_slug}_batch_{normal_idx:02d}.tsv"
                rel = os.path.join("high_volume", sp_slug, fname)
                write_samplesheet(os.path.join(args.outdir, rel), b_rows, commented=False)
                register_batch(rel, "high_volume", clado_label, b_rows, status="ACTIVE_MEGARUN" if is_mega else "ACTIVE_WGS")

    # Escribir archived_non_wgs/
    if commented_other:
        rel_nonwgs = os.path.join("archived_non_wgs", "non_wgs_commented_other.tsv")
        write_samplesheet(os.path.join(args.outdir, rel_nonwgs), commented_other, commented=True)
        register_batch(rel_nonwgs, "archived_non_wgs", "mixed", commented_other, status="ARCHIVED_COMMENTED_NON_WGS")

    # Generar listado curado de diversidad (pilot_diversity/)
    pilot_rows, pilot_summary = build_diversity_pilot(dedup_entries, per_clade_species=args.pilot_per_clade)
    pilot_rows_sorted = sorted(pilot_rows, key=lambda x: (x["clado"], x["especie"].lower(), x["Pacbio_ONT"], x["proyectoSRA"]))
    rel_pilot_all = os.path.join("pilot_diversity", "pilot_diversity_all.tsv")
    write_samplesheet(os.path.join(args.outdir, rel_pilot_all), pilot_rows_sorted, commented=False)
    register_batch(rel_pilot_all, "pilot_diversity_master", "all_6_clades", pilot_rows_sorted, status="PILOT_CURATED")

    pilot_packed = pack_entries_into_batches(
        pilot_rows_sorted, target_gbp=args.target_gbp, max_gbp=args.max_gbp, max_samples=args.max_samples_per_batch
    )
    for idx, (is_mega, b_rows) in enumerate(pilot_packed, start=1):
        fname = f"pilot_diversity_batch_{idx:02d}.tsv"
        rel_p = os.path.join("pilot_diversity", fname)
        write_samplesheet(os.path.join(args.outdir, rel_p), b_rows, commented=False)
        register_batch(rel_p, "pilot_diversity", "mixed_6_clades", b_rows, status="PILOT_CURATED")

    pilot_sum_path = os.path.join(args.outdir, "pilot_diversity", "pilot_diversity_summary.tsv")
    try:
        with open(pilot_sum_path, "w", newline="", encoding="utf-8") as f:
            cols = ["clado", "especie", "genero", "familia", "proyectoSRA", "BioSample", "Pacbio_ONT", "tipo_dato", "Model", "gbp", "criterio_seleccion"]
            writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            writer.writeheader()
            writer.writerows(pilot_summary)
    except PermissionError:
        print(f"[AVISO] Permiso denegado al sobrescribir '{pilot_sum_path}' (archivo abierto en otro proceso).", file=sys.stderr)

    dedup_path = os.path.join(args.outdir, "dedup_biosample_report.tsv")
    with open(dedup_path, "w", newline="", encoding="utf-8") as f:
        cols = ["especie", "clado", "BioSample", "Pacbio_ONT", "tipo_dato", "n_runs_total", "selected_run", "selected_gbp", "discarded_runs", "discarded_gbp_sum", "selection_reason"]
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(dedup_report_rows)

    manifest_path = os.path.join(args.outdir, "batches_manifest.tsv")
    with open(manifest_path, "w", newline="", encoding="utf-8") as f:
        cols = ["batch_file", "group", "clado", "status", "n_samples", "n_species", "total_gbp", "technologies", "species_preview"]
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest_rows)

    total_active_raw_gbp = sum(gbp(r["bases"]) for r in active_raw)
    total_dedup_gbp = sum(gbp(r["bases"]) for r in dedup_entries)
    pilot_gbp = sum(gbp(r["bases"]) for r in pilot_rows_sorted)
    pilot_spp = len({r["especie"] for r in pilot_rows_sorted})
    pilot_dual_spp = len({r["especie"] for r in pilot_summary if "Dual" in r["criterio_seleccion"]})

    readme_lines = [
        "# Plan de Ejecución Escalonada en `farm22` (`mito_nextflow`)",
        "",
        "## Resumen de Curación y Deduplicación",
        f"- **Corridas WGS/WGA brutas activas**: {len(active_raw)} ({total_active_raw_gbp:.2f} Gbp)",
        f"- **Entradas únicas `(especie, BioSample, Pacbio_ONT, tipo_dato)`**: **{len(dedup_entries)}** ({total_dedup_gbp:.2f} Gbp) — eliminadas {len(active_raw) - len(dedup_entries)} réplicas técnicas del mismo BioSample y tecnología.",
        f"- **Lotes principales por clado (`by_clade/`)**: {sum(len(v) for v in main_by_clade.values())} entradas en {len({e['especie'] for v in main_by_clade.values() for e in v})} especies.",
        f"- **Especies de alto volumen aisladas (`high_volume/`, >= {args.high_vol_threshold} entradas o *H. schachtii*)**: {len(high_vol_species)} especies ({sum(len(v) for v in hv_by_species.values())} WGS activas + {len(commented_h_schachtii)} *H. schachtii* `OTHER` archivadas).",
        f"- **Piloto de diversidad y multi-tecnología (`pilot_diversity/`)**: **{len(pilot_rows_sorted)} corridas** en **{pilot_spp} especies** ({pilot_dual_spp} con pares PacBio+ONT, {pilot_gbp:.2f} Gbp totales).",
        "",
        "## Distribución de Batches por Clado (`by_clade/`)",
        "",
        "| Clado | Batches Normales | Mega-runs (>150 Gbp) | Muestras | Especies | Volumen Total (Gbp) | Base DIAMOND asignada |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
    ]
    for clado in all_clades_main:
        c_rows = [m for m in manifest_rows if m["group"] == "by_clade" and m["clado"] == clado]
        n_norm = sum(1 for m in c_rows if m["status"] == "ACTIVE_WGS")
        n_mega = sum(1 for m in c_rows if m["status"] == "ACTIVE_MEGARUN")
        c_entries = main_by_clade.get(clado, [])
        c_gbp = sum(gbp(e["bases"]) for e in c_entries)
        c_spp = len({e["especie"] for e in c_entries})
        readme_lines.append(f"| `{clado}` | {n_norm} | {n_mega} | {len(c_entries)} | {c_spp} | {c_gbp:.2f} | `{get_clade_db(clado)}` |")

    readme_lines.extend([
        "",
        "## Piloto de Diversidad por Clado (`pilot_diversity/`)",
        "",
        "| Clado | Muestras | Especies | Especies Dual PacBio+ONT | Volumen (Gbp) |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ])
    for clado in CLADE_ORDER:
        p_c = [r for r in pilot_rows_sorted if r["clado"] == clado]
        p_spp = len({r["especie"] for r in p_c})
        p_dual = len({r["especie"] for r in pilot_summary if r["clado"] == clado and "Dual" in r["criterio_seleccion"]})
        readme_lines.append(f"| `{clado}` | {len(p_c)} | {p_spp} | {p_dual} | {sum(gbp(r['bases']) for r in p_c):.2f} |")

    readme_lines.extend([
        "",
        "## Orden Recomendado de Lanzamiento en `farm22`",
        "1. Pre-descargar SIFs una sola vez antes de lanzar lotes: `bash bin/download_sifs.sh`.",
        "2. Validar DAG sin contaminar `results/`: `bash scripts/run_batch_farm22.sh --samples batches_farm22/pilot_diversity/pilot_diversity_batch_01.tsv --dry-run`.",
        "3. Ejecutar los lotes de `pilot_diversity/` secuencialmente (ej. desde un job coordinador LSF o `screen`/`tmux`):",
        "   `bash scripts/run_batch_farm22.sh --samples batches_farm22/pilot_diversity/pilot_diversity_batch_01.tsv --queue normal --clean-work`",
        "4. Continuar por clado desde los de menor volumen (`clado_1`, `clado_2`, `clado_3`, `clado_4`, `clado_C`, `clado_5`).",
        "5. Evaluar resultados del piloto antes de decidir cuántos lotes de `high_volume/` (*H. schachtii*, *C. elegans*, etc.) procesar.",
        "6. Analizar el cohorte al finalizar cada etapa:",
        "   `python3 scripts/analyze_mito_cohort.py --results-dir results --out-dir cohort_analysis`",
        "   `singularity exec -B /lustre:/lustre resources/singularity/matplotlib.sif python3 scripts/plot_mito_cohort.py --analysis-dir cohort_analysis`",
    ])

    with open(os.path.join(args.outdir, "README_batches.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(readme_lines) + "\n")

    print(f"[OK] Batches generados en: {args.outdir}")
    print(f"     Entradas activas brutas : {len(active_raw)} -> Deduplicadas BioSample+tech: {len(dedup_entries)}")
    print(f"     Lotes en manifiesto     : {len(manifest_rows)}")
    print(f"     Piloto de diversidad    : {len(pilot_rows_sorted)} corridas, {pilot_spp} especies, {pilot_gbp:.2f} Gbp")


if __name__ == "__main__":
    main()
