#!/usr/bin/env python3
"""
bin/correct_homopolymer_frameshifts.py

Detección y curación de indels en homopolímeros sustentada en evidencia real de
indels en lecturas mapeadas (BAM) y restauración funcional de marcos abiertos de
lectura (CDS) mitocondriales. Soporta ensambles unipartitos y multipartitos.
"""

import sys
import os
import re
import argparse

# Tablas de código genético mitocondrial (NCBI)
GENETIC_CODES = {
    5: {  # Invertebrados (nemátodos, artrópodos, moluscos)
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'TGT': 'C', 'TGC': 'C', 'TGA': 'W', 'TGG': 'W',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'M', 'ATG': 'M',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'S', 'AGG': 'S',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
    },
    2: {  # Vertebrados
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'TGT': 'C', 'TGC': 'C', 'TGA': 'W', 'TGG': 'W',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'M', 'ATG': 'M',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGT': 'S', 'AGC': 'S', 'AGA': '*', 'AGG': '*',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
    }
}


def translate(dna, code_table):
    """Traduce secuencia de ADN a aminoácidos usando el código genético dado."""
    dna = dna.upper()
    aa = []
    for i in range(0, len(dna) - 2, 3):
        codon = dna[i:i + 3]
        aa.append(code_table.get(codon, 'X'))
    return ''.join(aa)


def count_internal_stops(aa_seq):
    """Cuenta codones de parada prematuros (excluyendo el codón de parada final si existe)."""
    if not aa_seq:
        return 0
    if aa_seq.endswith('*'):
        return aa_seq[:-1].count('*')
    return aa_seq.count('*')


def reverse_complement(dna):
    comp = str.maketrans('ATGCURYKMSWBDHVNatgcurykmswbdhvn', 'TACGAYRMKWSVHDBNtacgayrmkwsvhdbn')
    return dna.translate(comp)[::-1]


def read_fasta(fasta_file):
    headers = []
    seqs = []
    current_h = None
    current_s = []
    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_h is not None:
                    headers.append(current_h)
                    seqs.append(''.join(current_s))
                    current_s = []
                current_h = line[1:].split()[0]
            else:
                current_s.append(line)
        if current_h is not None:
            headers.append(current_h)
            seqs.append(''.join(current_s))
    return headers, seqs


def find_homopolymers(seq, min_len=3):
    """
    Encuentra todos los tractos homopoliméricos de longitud >= min_len.
    Retorna lista de tuplas (start_0idx, end_0idx_excl, base, length).
    """
    homopolymers = []
    for match in re.finditer(r'([ATGCatgc])\1{' + str(min_len - 1) + r',}', seq):
        start = match.start()
        end = match.end()
        base = match.group(1).upper()
        length = end - start
        homopolymers.append((start, end, base, length))
    return homopolymers


def parse_candidate_cds_regions(gff_file):
    """
    Identifica regiones CDS candidatas a partir del GFF (MITOS2 o referencia).
    Preserva 'chrom' y 'strand', prioriza filas CDS sobre 'gene' duplicadas,
    y agrupa fragmentos del mismo gen (ej. nad5_0 y nad5_1) por (chrom, gen, hebra).
    """
    raw_cds = []
    if not gff_file or not os.path.exists(gff_file):
        return []

    with open(gff_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 9:
                continue
            chrom, source, ftype, start_s, end_s, score, strand, phase, attrs = parts[:9]
            if ftype.lower() in ('cds', 'gene'):
                name_match = re.search(r'(?:Name|ID|gene_id|gene)=([^;]+)', attrs)
                name = name_match.group(1) if name_match else "CDS"
                if any(x in name.lower() for x in ('trn', 'rrn', 'trna', 'rrna', '12s', '16s')):
                    continue
                try:
                    start = int(start_s)
                    end = int(end_s)
                except ValueError:
                    continue
                raw_cds.append({
                    'chrom': chrom,
                    'ftype': ftype.lower(),
                    'name': name,
                    'start': start,
                    'end': end,
                    'strand': strand,
                    'attrs': attrs
                })

    has_cds_key = set()
    for item in raw_cds:
        if item['ftype'] == 'cds':
            clean_name = re.sub(r'^gene_', '', item['name'], flags=re.IGNORECASE)
            clean_name = re.sub(r'(_[0-9]+|_part[0-9]+)$', '', clean_name, flags=re.IGNORECASE).upper()
            has_cds_key.add((item['chrom'], clean_name, item['strand']))

    grouped = {}
    for item in raw_cds:
        clean_name = re.sub(r'^gene_', '', item['name'], flags=re.IGNORECASE)
        clean_name = re.sub(r'(_[0-9]+|_part[0-9]+)$', '', clean_name, flags=re.IGNORECASE).upper()
        key = (item['chrom'], clean_name, item['strand'])
        if item['ftype'] == 'gene' and key in has_cds_key:
            continue
        grouped.setdefault(key, []).append(item)

    intervals = []
    for (chrom, gene_name, strand), fragments in grouped.items():
        min_start = min(f['start'] for f in fragments)
        max_end = max(f['end'] for f in fragments)
        intervals.append({
            'chrom': chrom,
            'gene': gene_name,
            'start': min_start,
            'end': max_end,
            'strand': strand,
            'fragment_count': len(fragments)
        })

    intervals.sort(key=lambda x: (x['chrom'], x['start']))
    return intervals


def load_all_bam_depths(bam_obj, chrom, length):
    """Carga profundidad y soporte real de indels (+1/-1) por posición en un barrido del BAM."""
    depth_dict = {}
    indel_dict = {}
    target_ref = chrom
    if target_ref not in bam_obj.references:
        if len(bam_obj.references) == 1:
            target_ref = bam_obj.references[0]
            print(f"Nota: Cromosoma '{chrom}' no encontrado en BAM; usando única referencia '{target_ref}'.", file=sys.stderr)
        else:
            print(f"Aviso: Cromosoma '{chrom}' no encontrado en encabezados BAM ({list(bam_obj.references)}).", file=sys.stderr)
            return depth_dict, indel_dict
    try:
        for col in bam_obj.pileup(target_ref, 0, length, truncate=True, stepper='nofilter'):
            pos = col.pos
            n_reads = 0
            n_ins = 0
            n_del = 0
            for pr in col.pileups:
                if pr.alignment.is_unmapped or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                n_reads += 1
                if pr.indel > 0:
                    n_ins += 1
                elif pr.indel < 0 or pr.is_del:
                    n_del += 1
            depth_dict[pos] = n_reads
            if n_ins > 0 or n_del > 0:
                indel_dict[pos] = (n_ins, n_del)
    except Exception as e:
        print(f"Aviso al escanear BAM pileup: {e}", file=sys.stderr)
    return depth_dict, indel_dict


def main():
    parser = argparse.ArgumentParser(description="Curación de homopolímeros en CDS guiada por evidencia real de lecturas BAM y marcos de lectura.")
    parser.add_argument("--assembly", required=True, help="FASTA del ensamble ensamblado/rotado")
    parser.add_argument("--bam", required=True, help="BAM de lecturas mapeadas contra el ensamble")
    parser.add_argument("--gff", default="", help="GFF de anotación preliminar (MITOS2 o referencia)")
    parser.add_argument("--sample-id", default="sample", help="Identificador de la muestra")
    parser.add_argument("--species", default="", help="Binomial species name")
    parser.add_argument("--srr", default="", help="SRA/ENA run accession if applicable")
    parser.add_argument("--genetic-code", type=int, default=5, help="Código genético mitocondrial NCBI (5=Invertebrados, 2=Vertebrados)")
    parser.add_argument("--min-homopolymer", type=int, default=3, help="Longitud mínima de homopolímero a evaluar")
    parser.add_argument("--min-depth", type=int, default=5, help="Cobertura mínima requerida en el BAM")
    parser.add_argument("--min-indel-frac", type=float, default=0.10, help="Fracción mínima de lecturas BAM con evidencia de indel en el homopolímero")
    parser.add_argument("--out-fasta", required=True, help="Ruta de salida para FASTA curado")
    parser.add_argument("--out-tsv", required=True, help="Ruta de salida para reporte TSV")
    parser.add_argument("--out-vcf", required=True, help="Ruta de salida para VCF de correcciones")
    args = parser.parse_args()

    import pysam

    headers, seqs = read_fasta(args.assembly)
    if not headers:
        print(f"ERROR: No se encontraron secuencias en {args.assembly}", file=sys.stderr)
        sys.exit(1)

    if args.genetic_code not in GENETIC_CODES:
        print(f"ADVERTENCIA: Código genético {args.genetic_code} no soportado; usando tabla 5 por defecto.", file=sys.stderr)
    code_table = GENETIC_CODES.get(args.genetic_code, GENETIC_CODES[5])

    print("=== Curación de Homopolímeros y Restauración de CDS ===")
    print(f"Muestra: {args.sample_id} | Contigs: {len(headers)}")
    print(f"Código genético: {args.genetic_code} | Mín homopolímero: {args.min_homopolymer} pb | Mín cobertura BAM: {args.min_depth}x | Mín soporte indel BAM: {args.min_indel_frac:.0%}")

    all_candidate_cds = parse_candidate_cds_regions(args.gff)
    print(f"Intervalos CDS candidatos totales a evaluar: {len(all_candidate_cds)}")

    bam_file = pysam.AlignmentFile(args.bam, "rb")
    is_multipartite = len(headers) > 1
    all_corrections = []
    curated_records = []

    for chrom, orig_seq in zip(headers, seqs):
        depth_dict, indel_dict = load_all_bam_depths(bam_file, chrom, len(orig_seq))
        contig_cds = [c for c in all_candidate_cds if c['chrom'] == chrom] if is_multipartite else all_candidate_cds
        homopolymers = find_homopolymers(orig_seq, min_len=args.min_homopolymer)
        contig_corrections = []

        for cds in contig_cds:
            c_start = cds['start']
            c_end = cds['end']
            c_strand = cds['strand']
            c_gene = cds['gene']
            if c_start < 1 or c_end > len(orig_seq) or c_start >= c_end:
                continue

            cds_orig_dna = orig_seq[c_start - 1 : c_end]
            if c_strand == '-':
                cds_orig_dna = reverse_complement(cds_orig_dna)

            trans_orig = translate(cds_orig_dna, code_table)
            stops_orig = count_internal_stops(trans_orig)
            modulo_orig = len(cds_orig_dna) % 3

            if modulo_orig == 0 and stops_orig == 0:
                continue

            cds_hps = [
                hp for hp in homopolymers
                if (c_start - 1) <= hp[0] and hp[1] <= c_end
            ]
            if not cds_hps:
                continue

            best_repair = None
            best_rank = None

            for hp_start, hp_end, hp_base, hp_len in cds_hps:
                tract_positions = range(max(0, hp_start - 1), min(len(orig_seq), hp_end + 1))
                depth = max((depth_dict.get(p, 0) for p in tract_positions), default=0)
                if depth < args.min_depth:
                    continue
                ins_reads = max((indel_dict.get(p, (0, 0))[0] for p in tract_positions), default=0)
                del_reads = max((indel_dict.get(p, (0, 0))[1] for p in tract_positions), default=0)
                ins_frac = (ins_reads / depth) if depth > 0 else 0.0
                del_frac = (del_reads / depth) if depth > 0 else 0.0

                rel_pos = hp_end - (c_start - 1)
                rc_hp_base = reverse_complement(hp_base)

                # Probar Inserción (+1) con evidencia BAM
                if ins_frac >= args.min_indel_frac and ins_reads >= 2:
                    if c_strand == '+':
                        sim_dna_ins = cds_orig_dna[:rel_pos] + hp_base + cds_orig_dna[rel_pos:]
                    else:
                        idx_rc = len(cds_orig_dna) - rel_pos
                        sim_dna_ins = cds_orig_dna[:idx_rc] + rc_hp_base + cds_orig_dna[idx_rc:]

                    trans_ins = translate(sim_dna_ins, code_table)
                    stops_ins = count_internal_stops(trans_ins)
                    mod_ins = len(sim_dna_ins) % 3
                    if mod_ins == 0 and stops_ins < stops_orig:
                        rank = (stops_ins, -ins_frac, -hp_len)
                        if best_rank is None or rank < best_rank:
                            best_rank = rank
                            best_repair = {
                                'chrom': chrom,
                                'pos': hp_end,
                                'gene': c_gene,
                                'strand': c_strand,
                                'hp_seq': hp_base * hp_len,
                                'hp_len': hp_len,
                                'depth': depth,
                                'indel_reads': ins_reads,
                                'indel_frac': ins_frac,
                                'action': 'INSERTION',
                                'base': hp_base,
                                'stops_before': stops_orig,
                                'stops_after': stops_ins,
                                'aa_len': len(trans_ins),
                                'confidence': 'HIGH' if (stops_ins == 0 and ins_frac >= 0.25) else 'MEDIUM'
                            }

                # Probar Deleción (-1) con evidencia BAM
                if del_frac >= args.min_indel_frac and del_reads >= 2:
                    if c_strand == '+':
                        sim_dna_del = cds_orig_dna[:rel_pos - 1] + cds_orig_dna[rel_pos:]
                    else:
                        idx_rc = len(cds_orig_dna) - rel_pos
                        sim_dna_del = cds_orig_dna[:idx_rc] + cds_orig_dna[idx_rc + 1:]

                    trans_del = translate(sim_dna_del, code_table)
                    stops_del = count_internal_stops(trans_del)
                    mod_del = len(sim_dna_del) % 3
                    if mod_del == 0 and stops_del < stops_orig:
                        rank = (stops_del, -del_frac, -hp_len)
                        if best_rank is None or rank < best_rank:
                            best_rank = rank
                            best_repair = {
                                'chrom': chrom,
                                'pos': hp_end,
                                'gene': c_gene,
                                'strand': c_strand,
                                'hp_seq': hp_base * hp_len,
                                'hp_len': hp_len,
                                'depth': depth,
                                'indel_reads': del_reads,
                                'indel_frac': del_frac,
                                'action': 'DELETION',
                                'base': hp_base,
                                'stops_before': stops_orig,
                                'stops_after': stops_del,
                                'aa_len': len(trans_del),
                                'confidence': 'HIGH' if (stops_del == 0 and del_frac >= 0.25) else 'MEDIUM'
                            }

            if best_repair:
                contig_corrections.append(best_repair)

        # Deduplicar correcciones si dos CDS solapados seleccionan la misma posición
        dedup_by_pos = {}
        for c in contig_corrections:
            if c['pos'] not in dedup_by_pos or c['indel_frac'] > dedup_by_pos[c['pos']]['indel_frac']:
                dedup_by_pos[c['pos']] = c
        contig_corrections = list(dedup_by_pos.values())

        curated_seq_list = list(orig_seq)
        for c in sorted(contig_corrections, key=lambda x: x['pos'], reverse=True):
            pos_0idx = c['pos']
            if c['action'] == 'INSERTION':
                curated_seq_list.insert(pos_0idx, c['base'])
            elif c['action'] == 'DELETION':
                curated_seq_list.pop(pos_0idx - 1)
            print(
                f" -> Corrección [{chrom}] en {c['gene']} (Locus {c['pos']}): "
                f"Homopolímero {c['hp_seq']} ({c['hp_len']} pb) | "
                f"BAM: {c['depth']}x (soporte indel: {c['indel_reads']} lecturas / {c['indel_frac']:.1%}) | "
                f"Acción: {c['action']} {c['base']} | Stops: {c['stops_before']} -> {c['stops_after']}"
            )

        curated_seq = ''.join(curated_seq_list)
        curated_records.append((chrom, orig_seq, curated_seq, contig_corrections))
        all_corrections.extend(contig_corrections)

    bam_file.close()
    print(f"\nTotal correcciones aplicadas: {len(all_corrections)}")

    sample_id = args.sample_id.strip() if args.sample_id else headers[0]
    species = args.species.strip()
    srr = args.srr.strip()

    # Escribir FASTA Curado (preservando todos los contigs)
    with open(args.out_fasta, 'w') as f_fa:
        for chrom, orig_seq, curated_seq, c_corrs in curated_records:
            out_id = chrom if is_multipartite else f"{sample_id}_curated"
            desc_parts = [out_id]
            if species:
                desc_parts.append(f"[organism={species}]")
            if srr:
                desc_parts.append(f"[isolate={srr}]")
            desc_parts.append(f"[homopolymer_frameshifts_curated={len(c_corrs)}]")
            desc_parts.append("[topology=circular] [completeness=complete]")
            f_fa.write(f">{' '.join(desc_parts)}\n")
            for i in range(0, len(curated_seq), 60):
                f_fa.write(curated_seq[i:i + 60] + '\n')

    # Escribir TSV de auditoría
    with open(args.out_tsv, 'w') as f_tsv:
        f_tsv.write("chrom\tposition_assembly\tgene\tstrand\thomopolymer_motif\thomopolymer_length\t"
                    "read_depth_bam\taction\tbase\tinternal_stops_before\tinternal_stops_after\t"
                    "restored_protein_length_aa\tconfidence\n")
        for c in sorted(all_corrections, key=lambda x: (x['chrom'], x['pos'])):
            f_tsv.write(f"{c['chrom']}\t{c['pos']}\t{c['gene']}\t{c['strand']}\t{c['hp_seq']}\t{c['hp_len']}\t"
                        f"{c['depth']}\t{c['action']}\t{c['base']}\t{c['stops_before']}\t{c['stops_after']}\t"
                        f"{c['aa_len']}\t{c['confidence']}\n")

    # Escribir VCF de correcciones aplicadas (VCFv4.2 referidas a orig_seq)
    orig_by_chrom = {chrom: orig_seq for chrom, orig_seq, _, _ in curated_records}
    with open(args.out_vcf, 'w') as f_vcf:
        f_vcf.write("##fileformat=VCFv4.2\n")
        f_vcf.write("##source=correct_homopolymer_frameshifts.py\n")
        f_vcf.write("##INFO=<ID=GENE,Number=1,Type=String,Description=\"Target mitochondrial gene\">\n")
        f_vcf.write("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read depth in mapped BAM\">\n")
        f_vcf.write("##INFO=<ID=AD_INDEL,Number=1,Type=Integer,Description=\"Reads supporting indel in BAM\">\n")
        f_vcf.write("##INFO=<ID=AF_INDEL,Number=1,Type=Float,Description=\"Fraction of reads supporting indel in BAM\">\n")
        f_vcf.write("##INFO=<ID=HPLEN,Number=1,Type=Integer,Description=\"Length of homopolymer tract\">\n")
        f_vcf.write("##INFO=<ID=STOPS_BEFORE,Number=1,Type=Integer,Description=\"Internal stop codons before repair\">\n")
        f_vcf.write("##INFO=<ID=STOPS_AFTER,Number=1,Type=Integer,Description=\"Internal stop codons after repair\">\n")
        f_vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c in sorted(all_corrections, key=lambda x: (x['chrom'], x['pos'])):
            orig_seq = orig_by_chrom[c['chrom']]
            pos = c['pos']
            if c['action'] == 'INSERTION':
                vcf_pos = pos
                ref = orig_seq[pos - 1]
                alt = ref + c['base']
            else:
                vcf_pos = max(1, pos - 1)
                if pos >= 2:
                    ref = orig_seq[pos - 2 : pos]
                    alt = orig_seq[pos - 2]
                else:
                    ref = orig_seq[0:2]
                    alt = orig_seq[1]
            info = (
                f"GENE={c['gene']};DP={c['depth']};AD_INDEL={c['indel_reads']};"
                f"AF_INDEL={c['indel_frac']:.3f};HPLEN={c['hp_len']};"
                f"STOPS_BEFORE={c['stops_before']};STOPS_AFTER={c['stops_after']}"
            )
            f_vcf.write(f"{c['chrom']}\t{vcf_pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\n")

    print("Archivos emitidos exitosamente:")
    print(f"  FASTA Curado: {args.out_fasta}")
    print(f"  TSV Auditoría: {args.out_tsv}")
    print(f"  VCF Correcciones: {args.out_vcf}")


if __name__ == "__main__":
    main()
