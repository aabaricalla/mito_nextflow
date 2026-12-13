#!/usr/bin/env python3
import sys
import os
import re
import json
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation


GENE_ALIASES = {
    "TRNF": {"TRNF", "TRNF(GAA)", "TRNF_GAA", "TRNA-PHE", "TRNA_PHE", "TRNAPHE", "PHE"},
    "COX1": {"COX1", "CO1", "COI"},
    "COX2": {"COX2", "CO2", "COII"},
    "COX3": {"COX3", "CO3", "COIII"},
    "CYTB": {"CYTB", "COB"},
    "ATP6": {"ATP6", "ATPASE6", "A6"},
    "ATP8": {"ATP8", "ATPASE8", "A8"},
    "ND1": {"ND1", "NAD1"},
    "ND2": {"ND2", "NAD2"},
    "ND3": {"ND3", "NAD3"},
    "ND4": {"ND4", "NAD4"},
    "ND4L": {"ND4L", "NAD4L"},
    "ND5": {"ND5", "NAD5"},
    "ND6": {"ND6", "NAD6"},
}

STANDARD_PCGS = {
    "ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "COB",
    "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
    "NAD1", "NAD2", "NAD3", "NAD4", "NAD4L", "NAD5", "NAD6",
}


def normalize_feature_name(raw_name):
    if not raw_name:
        return ""
    s = raw_name.strip().upper()
    s_no_paren = re.sub(r'\(.*?\)', '', s).strip()
    s_clean = re.sub(r'[^A-Z0-9]', '', s_no_paren)
    for canon, aliases in GENE_ALIASES.items():
        if s in aliases or s_no_paren in aliases or s_clean in {re.sub(r'[^A-Z0-9]', '', a) for a in aliases}:
            return canon
    return s_no_paren


def parse_bed_file(bed_path):
    features = []
    if not os.path.exists(bed_path):
        return features
    with open(bed_path, "r") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            features.append({
                "chrom": parts[0],
                "start": int(parts[1]),
                "end": int(parts[2]),
                "name": parts[3],
                "score": parts[4],
                "strand": parts[5]
            })
    return features


def find_target_gene(bed_features, target_name, allow_fallback=True):
    target_norm = normalize_feature_name(target_name)
    target_upper = target_name.strip().upper()

    # 1. Exact or canonical alias match
    for f in bed_features:
        if f["name"].strip().upper() == target_upper or normalize_feature_name(f["name"]) == target_norm:
            return f

    # 2. Partial/case-insensitive match (avoiding short spurious matches)
    if len(target_upper) >= 3:
        for f in bed_features:
            if target_upper in f["name"].upper():
                return f

    if not allow_fallback:
        return None

    # 3. Fallback to COX1 if default was trnF and trnF was not annotated
    if target_norm != "COX1":
        for f in bed_features:
            if normalize_feature_name(f["name"]) == "COX1":
                return f

    # 4. Fallback to the first protein-coding gene on the forward strand
    for f in bed_features:
        name_clean = re.sub(r'\(.*?\)', '', f["name"]).upper()
        if name_clean in STANDARD_PCGS and f["strand"] == "+":
            return f

    # 5. Fallback to any protein-coding gene
    for f in bed_features:
        name_clean = re.sub(r'\(.*?\)', '', f["name"]).upper()
        if name_clean in STANDARD_PCGS:
            return f

    # 6. Absolute fallback: first feature in the BED file
    if bed_features:
        return bed_features[0]

    return None


def shift_coords(start, end, strand, seq_len, rotate_start, reverse_comp):
    """
    Shifts 0-based half-open [start, end) coordinates of a feature given rotation parameters.
    Preserves end == seq_len when (end - rotate_start) % seq_len == 0 for non-empty intervals.
    """
    orig_len = end - start
    if reverse_comp:
        new_start = seq_len - end
        new_end = seq_len - start
        if strand == "+":
            new_strand = "-"
        elif strand == "-":
            new_strand = "+"
        else:
            new_strand = strand
        rotated_start = (new_start - rotate_start) % seq_len
        rotated_end = (new_end - rotate_start) % seq_len
    else:
        rotated_start = (start - rotate_start) % seq_len
        rotated_end = (end - rotate_start) % seq_len
        new_strand = strand

    if orig_len > 0 and rotated_end == 0:
        rotated_end = seq_len

    return rotated_start, rotated_end, new_strand


def _shift_single_location(location, seq_len, rotate_start, reverse_comp):
    """Returns a list of 1 or 2 FeatureLocation parts (never nested CompoundLocation)."""
    start = int(location.start)
    end = int(location.end)
    if location.strand == 1:
        strand = "+"
    elif location.strand == -1:
        strand = "-"
    else:
        strand = "."

    new_s, new_e, new_strand = shift_coords(start, end, strand, seq_len, rotate_start, reverse_comp)
    bio_strand = 1 if new_strand == "+" else (-1 if new_strand == "-" else None)

    if new_s > new_e:
        if new_e == 0:
            return [FeatureLocation(new_s, seq_len, strand=bio_strand)]
        part_hi = FeatureLocation(new_s, seq_len, strand=bio_strand)
        part_lo = FeatureLocation(0, new_e, strand=bio_strand)
        # On minus strand, Biopython extract() concatenates parts in biological 5'->3' order
        if bio_strand == -1:
            return [part_lo, part_hi]
        return [part_hi, part_lo]
    return [FeatureLocation(new_s, new_e, strand=bio_strand)]


def shift_location(location, seq_len, rotate_start, reverse_comp):
    """
    Shifts a BioPython FeatureLocation or CompoundLocation without producing nested CompoundLocations.
    """
    if isinstance(location, CompoundLocation):
        source_parts = list(reversed(location.parts)) if reverse_comp else list(location.parts)
        flat_parts = []
        for part in source_parts:
            flat_parts.extend(_shift_single_location(part, seq_len, rotate_start, reverse_comp))
        if len(flat_parts) == 1:
            return flat_parts[0]
        return CompoundLocation(flat_parts)

    parts = _shift_single_location(location, seq_len, rotate_start, reverse_comp)
    if len(parts) == 1:
        return parts[0]
    return CompoundLocation(parts)


def rotate_genbank(gb_in, gb_out, target_chrom, new_chrom, species, srr, rotated_seq, seq_len, rotate_start, reverse_comp, is_multipartite=False, did_rotate=True):
    """
    Parses, rotates and shifts features of a GenBank file.
    In multipartite genomes, ONLY target_chrom is rotated; all other contigs remain completely untouched.
    """
    if not os.path.exists(gb_in):
        return False

    records = list(SeqIO.parse(gb_in, "genbank"))
    new_records = []

    for record in records:
        is_target = did_rotate and (
            (not is_multipartite and len(records) == 1)
            or (target_chrom is not None and record.id == target_chrom)
        )
        if is_target:
            record.seq = rotated_seq
            if new_chrom and not is_multipartite:
                record.id = new_chrom
                record.name = new_chrom[:16]
            if species:
                if srr:
                    record.description = f"{species} ({srr}) mitochondrion, complete genome"
                else:
                    record.description = f"{species} mitochondrion, complete genome"
                record.annotations["organism"] = species
                record.annotations["source"] = species
            record.annotations["molecule_type"] = "DNA"
            record.annotations["topology"] = "circular"

            new_features = []
            has_cds = any(f.type == "CDS" for f in record.features)
            has_source = False
            for feature in record.features:
                if feature.type == "source":
                    has_source = True
                    feature.location = FeatureLocation(0, seq_len, strand=1)
                    if species:
                        feature.qualifiers["organism"] = [species]
                    if srr:
                        feature.qualifiers["isolate"] = [srr]
                    feature.qualifiers["mol_type"] = ["genomic DNA"]
                    feature.qualifiers["organelle"] = ["mitochondrion"]
                    new_features.append(feature)
                    continue
                try:
                    shifted_loc = shift_location(feature.location, seq_len, rotate_start, reverse_comp)
                    feature.location = shifted_loc
                    new_features.append(feature)

                    # Ensure protein-coding genes have a corresponding CDS feature for gbdraw
                    if not has_cds and feature.type == "gene":
                        gname = str(feature.qualifiers.get("gene", [""])[0]).lower()
                        if not any(x in gname for x in ("trn", "rrn", "12s", "16s")):
                            cds_qualifiers = dict(feature.qualifiers)
                            if "product" not in cds_qualifiers:
                                cds_qualifiers["product"] = cds_qualifiers.get("gene", ["protein"])
                            new_features.append(SeqFeature(shifted_loc, type="CDS", qualifiers=cds_qualifiers))
                except Exception as e:
                    print(f"Warning: Could not shift feature {feature.type} {feature.qualifiers.get('gene', [''])[0]}: {e}")

            if not has_source:
                sq = {"mol_type": ["genomic DNA"], "organelle": ["mitochondrion"]}
                if species:
                    sq["organism"] = [species]
                if srr:
                    sq["isolate"] = [srr]
                new_features.insert(0, SeqFeature(FeatureLocation(0, seq_len, strand=1), type="source", qualifiers=sq))

            record.features = new_features
        new_records.append(record)

    with open(gb_out, "w") as out:
        SeqIO.write(new_records, out, "genbank")
    return True


def rotate_gff(gff_in, gff_out, target_chrom, new_chrom, seq_len, rotate_start, reverse_comp, is_multipartite=False, did_rotate=True):
    """
    Parses, rotates and shifts coordinates of a GFF file.
    In multipartite genomes, ONLY target_chrom lines are shifted; all other contigs are written verbatim.
    Origin-wrapping features emit both split intervals so no sequence range is truncated.
    """
    if not os.path.exists(gff_in):
        return False

    with open(gff_in, "r") as f_in, open(gff_out, "w") as f_out:
        for line in f_in:
            if line.startswith("#") or not line.strip():
                f_out.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                f_out.write(line)
                continue

            chrom = parts[0]
            is_target = did_rotate and (
                (not is_multipartite)
                or (target_chrom is not None and chrom == target_chrom)
            )
            if is_target:
                if new_chrom and not is_multipartite:
                    parts[0] = new_chrom
                start = int(parts[3]) - 1  # 0-based inclusive
                end = int(parts[4])        # 0-based exclusive
                strand = parts[6]

                new_s, new_e, new_strand = shift_coords(start, end, strand, seq_len, rotate_start, reverse_comp)

                if new_s > new_e:
                    p1 = list(parts)
                    p1[3] = str(new_s + 1)
                    p1[4] = str(seq_len)
                    p1[6] = new_strand
                    f_out.write("\t".join(p1) + "\n")
                    if new_e > 0:
                        p2 = list(parts)
                        p2[3] = "1"
                        p2[4] = str(new_e)
                        p2[6] = new_strand
                        f_out.write("\t".join(p2) + "\n")
                else:
                    parts[3] = str(new_s + 1)
                    parts[4] = str(new_e)
                    parts[6] = new_strand
                    f_out.write("\t".join(parts) + "\n")
            else:
                f_out.write(line)
    return True


def rotate_bed(bed_in, bed_out, target_chrom, new_chrom, seq_len, rotate_start, reverse_comp, is_multipartite=False, did_rotate=True):
    """
    Parses, rotates and shifts coordinates of a BED file.
    In multipartite genomes, ONLY target_chrom lines are shifted; all other contigs are written verbatim.
    Origin-wrapping features emit both split intervals so no sequence range is truncated.
    """
    if not os.path.exists(bed_in):
        return False

    with open(bed_in, "r") as f_in, open(bed_out, "w") as f_out:
        for line in f_in:
            if not line.strip() or line.startswith("#"):
                f_out.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                f_out.write(line)
                continue

            chrom = parts[0]
            is_target = did_rotate and (
                (not is_multipartite)
                or (target_chrom is not None and chrom == target_chrom)
            )
            if is_target:
                if new_chrom and not is_multipartite:
                    parts[0] = new_chrom
                start = int(parts[1])
                end = int(parts[2])
                strand = parts[5]

                new_s, new_e, new_strand = shift_coords(start, end, strand, seq_len, rotate_start, reverse_comp)

                if new_s > new_e:
                    p1 = list(parts)
                    p1[1] = str(new_s)
                    p1[2] = str(seq_len)
                    p1[5] = new_strand
                    f_out.write("\t".join(p1) + "\n")
                    if new_e > 0:
                        p2 = list(parts)
                        p2[1] = "0"
                        p2[2] = str(new_e)
                        p2[5] = new_strand
                        f_out.write("\t".join(p2) + "\n")
                else:
                    parts[1] = str(new_s)
                    parts[2] = str(new_e)
                    parts[5] = new_strand
                    f_out.write("\t".join(parts) + "\n")
            else:
                f_out.write(line)
    return True


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Rotate circular genome assembly and its annotations.")
    parser.add_argument("--fasta-in", required=True, help="Input polished assembly FASTA")
    parser.add_argument("--bed-in", required=True, help="Input unrotated BED annotation")
    parser.add_argument("--gff-in", required=True, help="Input unrotated GFF annotation")
    parser.add_argument("--gb-in", required=True, help="Input unrotated GenBank annotation")
    parser.add_argument("--rotation-gene", default="trnF", help="Target gene to rotate to (default: trnF / tRNA-Phe)")
    parser.add_argument("--sample-id", default="", help="Normalized sample identifier")
    parser.add_argument("--species", default="", help="Binomial species name")
    parser.add_argument("--srr", default="", help="SRA/ENA run accession if applicable")

    parser.add_argument("--fasta-out", required=True, help="Output rotated assembly FASTA")
    parser.add_argument("--bed-out", required=True, help="Output rotated BED annotation")
    parser.add_argument("--gff-out", required=True, help="Output rotated GFF annotation")
    parser.add_argument("--gb-out", required=True, help="Output rotated GenBank annotation")
    parser.add_argument("--json-out", default="", help="Optional output JSON with rotation metadata")
    args = parser.parse_args()

    # 1. Read assembly FASTA
    records = list(SeqIO.parse(args.fasta_in, "fasta"))
    if not records:
        sys.exit("Error: Input FASTA is empty.")

    is_multipartite = len(records) > 1
    bed_features = parse_bed_file(args.bed_in)

    # 2. Locate target gene:
    #    - Unipartite: rotate to trnF (or requested --rotation-gene) with PCG fallback
    #    - Multipartite: rotate ONLY the contig bearing --rotation-gene (if found); never rotate the rest
    target = find_target_gene(bed_features, args.rotation_gene, allow_fallback=(not is_multipartite))

    target_chrom = target["chrom"] if target else None
    target_record = None
    if target_chrom:
        for r in records:
            if r.id == target_chrom:
                target_record = r
                break

    if not is_multipartite and target_record is None:
        target_record = records[0]
        target_chrom = target_record.id

    did_rotate = False
    rotate_start = 0
    reverse_comp = False
    seq_len = len(target_record.seq) if target_record else 0
    rotated_seq = target_record.seq if target_record else None

    if target and target_record is not None:
        print(f"Target gene '{target['name']}' found on contig '{target_chrom}' at {target['start']}-{target['end']} ({target['strand']})")
        reverse_comp = (target["strand"] == "-")
        if reverse_comp:
            rc_seq = target_record.seq.reverse_complement()
            rotate_start = seq_len - target["end"]
            rotated_seq = rc_seq[rotate_start:] + rc_seq[:rotate_start]
        else:
            rotate_start = target["start"]
            rotated_seq = target_record.seq[rotate_start:] + target_record.seq[:rotate_start]
        did_rotate = True
        mode_label = "multipartite (target contig only; remaining contigs unrotated)" if is_multipartite else "unipartite"
        print(f"Rotating genome [{mode_label}] relative to start base {rotate_start} (Reverse complement: {reverse_comp})")
    else:
        if is_multipartite:
            print(f"Multipartite assembly ({len(records)} contigs): target gene '{args.rotation_gene}' not found; keeping all contigs unrotated.")
        else:
            print(f"Warning: Target gene '{args.rotation_gene}' not found in annotations. Keeping original sequence start.")

    sample_id = args.sample_id.strip() if args.sample_id else (target_record.id if target_record else records[0].id)
    species = args.species.strip()
    srr = args.srr.strip()

    if target_record is not None:
        if did_rotate:
            target_record.seq = rotated_seq
        if not is_multipartite:
            target_record.id = sample_id
            target_record.name = sample_id[:16]
            desc_parts = [sample_id]
            if species:
                desc_parts.append(f"[organism={species}]")
            if srr:
                desc_parts.append(f"[isolate={srr}]")
            desc_parts.append("[topology=circular] [completeness=complete]")
            target_record.description = " ".join(desc_parts)

    # Write FASTA out (all records; non-target contigs preserved untouched)
    with open(args.fasta_out, "w") as f_out:
        SeqIO.write(records, f_out, "fasta")

    # Rotate annotations (only target_chrom in multipartite mode)
    new_chrom_arg = sample_id if not is_multipartite else None
    rotate_bed(args.bed_in, args.bed_out, target_chrom, new_chrom_arg, seq_len, rotate_start, reverse_comp, is_multipartite=is_multipartite, did_rotate=did_rotate)
    rotate_gff(args.gff_in, args.gff_out, target_chrom, new_chrom_arg, seq_len, rotate_start, reverse_comp, is_multipartite=is_multipartite, did_rotate=did_rotate)
    rotate_genbank(args.gb_in, args.gb_out, target_chrom, new_chrom_arg, species, srr, rotated_seq, seq_len, rotate_start, reverse_comp, is_multipartite=is_multipartite, did_rotate=did_rotate)

    if args.json_out:
        meta_out = {
            "rotated": did_rotate,
            "rotation_gene": target["name"] if (did_rotate and target) else args.rotation_gene,
            "requested_gene": args.rotation_gene,
            "target_chrom": target_chrom if did_rotate else None,
            "rotation_start_pos": rotate_start if did_rotate else 0,
            "rotation_strand": target["strand"] if (did_rotate and target) else None,
            "reverse_complement": reverse_comp,
            "is_multipartite": is_multipartite,
            "contig_count": len(records),
        }
        with open(args.json_out, "w", encoding="utf-8") as jf:
            json.dump(meta_out, jf, indent=2)

    print("Coordinates successfully shifted for GFF, BED and GenBank annotations.")


if __name__ == '__main__':
    main()

