#!/usr/bin/env python3
"""
bin/compare_annotations_all.py
Compara de manera exhaustiva y flexible las anotaciones mitocondriales entre:
  1. MITOS2 vs MitoFinder (cuando ambos están activos)
  2. Anotador(es) vs Genoma de Referencia Curado de NCBI RefSeq (cuando está disponible)

Genera:
  - Tabla TSV estructurada con detalles de cada gen/ARN.
  - Reporte de resumen en texto/markdown con estadísticas de concordancia y completitud.
"""

import sys
import os
import re
import argparse
from collections import defaultdict

AA3_TO_1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLU': 'E', 'GLN': 'Q', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

def _disambiguate_trna(core_letter, full_ctx):
    """Desambigua isoaceptores estándar de metazoos: trnL1(CUN)/trnL2(UUR) y trnS1(AGN)/trnS2(UCN)."""
    ctx = full_ctx.upper()
    if core_letter == "L":
        if any(k in ctx for k in ("L1", "CUN", "TAG", "CTN", "CTA", "CTG", "CTC", "CTT")):
            return "trnL1"
        if any(k in ctx for k in ("L2", "UUR", "TAA", "TTR", "TTA", "TTG", "UUA", "UUG")):
            return "trnL2"
        return "trnL"
    if core_letter == "S":
        if any(k in ctx for k in ("S1", "AGN", "GCT", "TCT", "AGY", "AGC", "AGT", "AGU", "AGA", "AGG")):
            return "trnS1"
        if any(k in ctx for k in ("S2", "UCN", "TGA", "TCN", "TCA", "TCG", "TCC", "TCT", "UCU", "UCC", "UCA", "UCG")):
            return "trnS2"
        return "trnS"
    return f"trn{core_letter}"


def normalize_canon_key(name, ftype, note=""):
    """Normaliza identificadores a claves canónicas universales (evaluando tipo antes de subcadenas)."""
    if not name:
        return "UNKNOWN"
    n = name.strip().upper().replace("(", "_").replace(")", "").replace("-", "_")
    ft = ftype.upper()
    full_ctx = f"{n} {note.upper()}"

    # 1. tRNAs primero (evita que trnD coincida con 'ND' de CDS; evaluar TRNA_<AA3> antes de TRN<1-letra>)
    if ft == "TRNA" or n.startswith("TRN") or "TRNA" in n:
        m_aa = re.search(r'TRNA[_\s]+([A-Z]{3})', full_ctx)
        if m_aa and m_aa.group(1) in AA3_TO_1:
            return _disambiguate_trna(AA3_TO_1[m_aa.group(1)], full_ctx)
        m3 = re.match(r'^TRN([A-Z]{3})(?:_|$)', n)
        if m3 and m3.group(1) in AA3_TO_1:
            return _disambiguate_trna(AA3_TO_1[m3.group(1)], full_ctx)
        m = re.match(r'^TRN([A-Z])([12])?(?:_|$)', n)
        if m:
            letter = m.group(1)
            iso = m.group(2)
            if iso:
                return f"trn{letter}{iso}"
            return _disambiguate_trna(letter, full_ctx)
        return name

    # 2. rRNAs (sin usar '"S" in n', que confundía 16S/large subunit con rrnS)
    if ft == "RRNA" or "RRN" in n or "12S" in n or "16S" in n or "RIBOSOMAL" in full_ctx:
        if any(k in full_ctx for k in ("12S", "RRNS", "S_RRNA", "S-RRNA", "SMALL")):
            return "rrnS"
        if any(k in full_ctx for k in ("16S", "RRNL", "L_RRNA", "L-RRNA", "LARGE")):
            return "rrnL"
        return "rrnL"

    # 3. Proteínas (CDS) — alias más largos primero (ND4L antes de ND4, COIII/COII antes de COI)
    clean = n.replace("NAD", "ND").replace("COB", "CYTB")
    clean = re.sub(r'^GENE_', '', clean)
    clean = re.sub(r'^COIII\b', 'COX3', clean)
    clean = re.sub(r'^COII\b', 'COX2', clean)
    clean = re.sub(r'^COI\b', 'COX1', clean)
    clean = re.sub(r'^CO([1-3])\b', r'COX\1', clean)
    m_pcg = re.match(r'^(ND4L|ND[1-6]|COX[1-3]|ATP[68]|CYTB)(?:_|\b|$)', clean)
    if m_pcg:
        return m_pcg.group(1)
    if ft == "CDS":
        return clean

    return name

def parse_gff(gff_path):
    """Parsea un archivo GFF3 extrayendo anotaciones con claves canónicas."""
    features = []
    if not os.path.exists(gff_path) or os.path.getsize(gff_path) == 0:
        return features

    with open(gff_path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            ftype = parts[2]
            if ftype.lower() in ('region', 'source', 'chromosome', 'contig', 'exon', 'ncrna_gene'):
                continue

            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs_str = parts[8]

            attrs = {}
            for item in attrs_str.split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    attrs[k.strip()] = v.strip().strip('"\'')

            name = attrs.get('gene') or attrs.get('Name') or attrs.get('ID') or attrs.get('locus_tag') or ftype
            note = attrs.get('product') or attrs.get('Note') or attrs.get('note') or ""
            canon = normalize_canon_key(name, ftype, note)

            features.append({
                'canon_key': canon,
                'name': name,
                'type': ftype,
                'start': start,
                'end': end,
                'length': end - start + 1,
                'strand': strand,
                'note': note
            })
    return features

def _gb_location_span(floc):
    """Calcula (start, end, length) soportando ubicaciones join(...) que cruzan el origen circular."""
    pairs = re.findall(r'(\d+)\.\.(\d+)', floc)
    if pairs:
        starts = [int(a) for a, _ in pairs]
        ends = [int(b) for _, b in pairs]
        total_len = sum(abs(int(b) - int(a)) + 1 for a, b in pairs)
        return starts[0], ends[-1], total_len
    coords = re.findall(r'\d+', floc)
    if not coords:
        return None, None, 0
    s, e = int(coords[0]), int(coords[-1])
    return s, e, abs(e - s) + 1


def parse_genbank(gb_path):
    """Parsea archivo GenBank (uno o múltiples registros) extrayendo features con claves canónicas."""
    features = []
    if not os.path.exists(gb_path) or os.path.getsize(gb_path) == 0:
        return features

    with open(gb_path, 'r', encoding='utf-8', errors='replace') as f:
        content = f.read()

    if "FEATURES             Location/Qualifiers" not in content:
        return features

    # Iterar sobre todos los registros GenBank del archivo
    for record_block in content.split("//"):
        if "FEATURES             Location/Qualifiers" not in record_block:
            continue
        feat_part = record_block.split("FEATURES             Location/Qualifiers", 1)[1].split("ORIGIN", 1)[0]
        raw_feats = re.split(r'\n     ([a-zA-Z_]+)\s+', feat_part)

        for i in range(1, len(raw_feats), 2):
            ftype = raw_feats[i].strip()
            fbody = raw_feats[i+1]
            if ftype not in ("CDS", "tRNA", "rRNA", "gene"):
                continue

            # Acumular líneas de ubicación multilínea (hasta el primer qualifier '/')
            loc_lines = []
            for ln in fbody.split("\n"):
                stripped = ln.strip()
                if stripped.startswith("/"):
                    break
                if stripped:
                    loc_lines.append(stripped)
            floc = "".join(loc_lines)
            strand = "-" if "complement" in floc else "+"
            start, end, length = _gb_location_span(floc)
            if start is None:
                continue

            gene_m = re.search(r'/gene="([^"]+)"', fbody)
            prod_m = re.search(r'/product="([^"]+)"', fbody)
            note_m = re.search(r'/note="([^"]+)"', fbody)
            codon_m = re.search(r'/codon_recognized="([^"]+)"', fbody)
            anti_m = re.search(r'/anticodon=\(([^)]+)\)', fbody)
            locus_m = re.search(r'/locus_tag="([^"]+)"', fbody)

            gene = gene_m.group(1) if gene_m else ""
            prod = prod_m.group(1) if prod_m else ""
            note = note_m.group(1) if note_m else ""
            codon = codon_m.group(1) if codon_m else ""
            anti = anti_m.group(1) if anti_m else ""
            locus = locus_m.group(1) if locus_m else ""

            name = gene or prod or locus or ftype
            extra_ctx = " ".join(x for x in (prod, note, codon, anti) if x)
            canon = normalize_canon_key(name, ftype, extra_ctx)

            features.append({
                'canon_key': canon,
                'name': name,
                'type': ftype,
                'start': start,
                'end': end,
                'length': length,
                'strand': strand,
                'note': prod or note
            })
    return features

def main():
    parser = argparse.ArgumentParser(description="Comparador Integral de Anotaciones Mitocondriales")
    parser.add_argument("--sample-id", required=True, help="Identificador de la muestra")
    parser.add_argument("--mitos-gff", help="Ruta a result.gff de MITOS2")
    parser.add_argument("--mitofinder-gff", help="Ruta al archivo GFF de MitoFinder")
    parser.add_argument("--ref-gb", help="Ruta al archivo GenBank de referencia curada")
    parser.add_argument("--output-tsv", required=True, help="Ruta TSV de salida")
    parser.add_argument("--output-summary", required=True, help="Ruta de texto resumen de salida")
    args = parser.parse_args()

    mitos_feats = parse_gff(args.mitos_gff) if args.mitos_gff else []
    mf_feats = parse_gff(args.mitofinder_gff) if args.mitofinder_gff else []
    ref_feats = parse_genbank(args.ref_gb) if args.ref_gb else []

    has_ref = len(ref_feats) > 0 and not any("no_reference" in str(f.get('name', '')) for f in ref_feats)
    has_mitos = len(mitos_feats) > 0
    has_mf = len(mf_feats) > 0

    # Indexar anotaciones por canon_key priorizando CDS/tRNA/rRNA sobre 'gene' genérico
    def index_by_key(feats):
        idx = defaultdict(list)
        for f in feats:
            idx[f['canon_key']].append(f)
        for k in idx:
            idx[k].sort(key=lambda x: 0 if x['type'].upper() in ('CDS', 'TRNA', 'RRNA') else 1)
        return idx

    mitos_idx = index_by_key(mitos_feats)
    mf_idx = index_by_key(mf_feats)
    ref_idx = index_by_key(ref_feats)

    # Universo de genes a evaluar
    all_keys = set()
    if has_ref:
        all_keys.update(ref_idx.keys())
    if has_mitos:
        all_keys.update(mitos_idx.keys())
    if has_mf:
        all_keys.update(mf_idx.keys())

    # Ordenar priorizando proteínas, rRNAs y tRNAs
    def sort_order(k):
        if k.startswith("ND") or k.startswith("COX") or k.startswith("ATP") or k == "CYTB":
            return (0, k)
        elif k.startswith("rrn"):
            return (1, k)
        elif k.startswith("trn"):
            return (2, k)
        return (3, k)

    sorted_keys = sorted(all_keys, key=sort_order)

    rows = []
    stat_exact_mitos = 0
    stat_exact_mf = 0
    stat_both_agree = 0
    total_eval = 0

    for k in sorted_keys:
        if k in ("UNKNOWN", "gene"):
            continue

        r_f = ref_idx[k][0] if k in ref_idx else None
        m_f = mitos_idx[k][0] if k in mitos_idx else None
        mf_f = mf_idx[k][0] if k in mf_idx else None

        ref_len = r_f['length'] if r_f else "NA"
        ref_coords = f"{r_f['start']}-{r_f['end']}({r_f['strand']})" if r_f else "NA"

        mitos_len = m_f['length'] if m_f else "NOT_FOUND"
        mitos_coords = f"{m_f['start']}-{m_f['end']}({m_f['strand']})" if m_f else "NOT_FOUND"

        mf_len = mf_f['length'] if mf_f else "NOT_FOUND"
        mf_coords = f"{mf_f['start']}-{mf_f['end']}({mf_f['strand']})" if mf_f else "NOT_FOUND"

        # Comparaciones
        status = "OK"
        notes = []

        if has_ref and r_f:
            total_eval += 1
            if m_f and m_f['length'] == r_f['length']:
                stat_exact_mitos += 1
            if mf_f and mf_f['length'] == r_f['length']:
                stat_exact_mf += 1

            if m_f and mf_f and m_f['length'] == mf_f['length']:
                stat_both_agree += 1

            if m_f and mf_f:
                if m_f['length'] == r_f['length'] and mf_f['length'] == r_f['length']:
                    status = "Both Exact 100%"
                elif mf_f['length'] == r_f['length']:
                    status = "MitoFinder Exact 100%"
                elif m_f['length'] == r_f['length']:
                    status = "MITOS2 Exact 100%"
                else:
                    status = "Both Length Variation"
            elif mf_f:
                status = "MitoFinder Only"
            elif m_f:
                status = "MITOS2 Only"
            else:
                status = "Missing in Both"
        elif has_mitos and has_mf:
            total_eval += 1
            if m_f and mf_f:
                if m_f['length'] == mf_f['length']:
                    stat_both_agree += 1
                    status = "Exact Length Agreement"
                else:
                    diff = mf_f['length'] - m_f['length']
                    status = f"Length Difference ({diff:+d} bp)"
            elif m_f:
                status = "MITOS2 Only"
            elif mf_f:
                status = "MitoFinder Only"

        row = {
            "gene_symbol": k,
            "ref_length_bp": ref_len,
            "ref_coordinates": ref_coords,
            "mitos_length_bp": mitos_len,
            "mitos_coordinates": mitos_coords,
            "mitofinder_length_bp": mf_len,
            "mitofinder_coordinates": mf_coords,
            "comparison_status": status
        }
        rows.append(row)

    # Escribir TSV
    headers = [
        "gene_symbol", "ref_length_bp", "ref_coordinates",
        "mitos_length_bp", "mitos_coordinates",
        "mitofinder_length_bp", "mitofinder_coordinates",
        "comparison_status"
    ]

    os.makedirs(os.path.dirname(os.path.abspath(args.output_tsv)), exist_ok=True)
    with open(args.output_tsv, 'w', encoding='utf-8') as out:
        out.write("\t".join(headers) + "\n")
        for r in rows:
            out.write("\t".join(str(r[h]) for h in headers) + "\n")

    # Escribir Resumen
    with open(args.output_summary, 'w', encoding='utf-8') as s:
        s.write(f"========================================================================\n")
        s.write(f" REPORTE COMPARATIVO DE ANOTACIONES: {args.sample_id}\n")
        s.write(f"========================================================================\n")
        s.write(f"Anotadores evaluados: ")
        if has_mitos and has_mf:
            s.write("MITOS2 y MitoFinder (Anotación DUAL)\n")
        elif has_mitos:
            s.write("MITOS2\n")
        elif has_mf:
            s.write("MitoFinder\n")
        else:
            s.write("Ninguno\n")

        s.write(f"Referencia curada RefSeq disponible: {'Sí' if has_ref else 'No'}\n")
        s.write(f"Total de elementos biológicos indexados: {len(rows)}\n\n")

        if has_ref:
            s.write(f"--- Desempeño vs Referencia Oficial ---\n")
            s.write(f"  * Genes al 100% de longitud canónica en MitoFinder : {stat_exact_mf} / {total_eval}\n")
            s.write(f"  * Genes al 100% de longitud canónica en MITOS2      : {stat_exact_mitos} / {total_eval}\n")
            s.write(f"  * Concordancia exacta entre ambos anotadores       : {stat_both_agree} / {total_eval}\n\n")
        elif has_mitos and has_mf:
            s.write(f"--- Concordancia Directa MITOS2 vs MitoFinder ---\n")
            s.write(f"  * Elementos con longitud 100% coincidente: {stat_both_agree} / {total_eval}\n\n")
        elif has_mitos:
            pcg_keys = {f['canon_key'] for f in mitos_feats if f['canon_key'].startswith(("ND", "COX", "ATP")) or f['canon_key'] == "CYTB"}
            pcgs = len(pcg_keys)
            trnas = sum(1 for f in mitos_feats if f['type'].upper() == 'TRNA')
            rrnas = sum(1 for f in mitos_feats if f['type'].upper() == 'RRNA')
            s.write(f"--- Anotación Basada en MITOS2 (de novo Covariance Models / RefSeq Metazoa) ---\n")
            s.write(f"  * Total de elementos biológicos anotados por MITOS2: {len(mitos_feats)}\n")
            s.write(f"  * Genes codificantes de proteínas (CDS)            : {pcgs}\n")
            s.write(f"  * ARNs de transferencia (tRNA)                      : {trnas}\n")
            s.write(f"  * ARNs ribosomales (rRNA)                          : {rrnas}\n\n")

        s.write(f"Detalle exportado en: {args.output_tsv}\n")

    print(f"[+] Comparación de anotaciones completada exitosamente: {args.output_tsv}")

if __name__ == '__main__':
    main()