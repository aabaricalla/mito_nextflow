#!/usr/bin/env python3
import sys
import os
import argparse
import subprocess
import re
from Bio import SeqIO

def normalize_feature(feature):
    ftype = feature.type
    if ftype not in ['CDS', 'rRNA', 'tRNA']:
        return None
    
    gene_name = feature.qualifiers.get('gene', [None])[0]
    product_name = feature.qualifiers.get('product', [None])[0]
    locus_tag = feature.qualifiers.get('locus_tag', [None])[0]
    
    name = gene_name or product_name or locus_tag
    if not name:
        return None
    
    name = name.strip().upper()
    
    if ftype == 'CDS':
        if name in ["COX1", "COI", "CO1"]: return "COX1"
        if name in ["COX2", "COII", "CO2"]: return "COX2"
        if name in ["COX3", "COIII", "CO3"]: return "COX3"
        if name in ["CYTB", "COB", "COB1", "COB2"]: return "CYTB"
        if name in ["ATP6", "A6"]: return "ATP6"
        if name in ["ATP8", "A8"] or "SUBUNIT 8" in name or "SUB 8" in name: return "ATP8"
        match_nd = re.match(r'^(?:NAD|ND)(\d[L]?)$', name)
        if match_nd:
            return f"ND{match_nd.group(1)}"
        return name

    elif ftype == 'rRNA':
        if "SMALL" in name or "12S" in name or "RRNS" in name or "SSU" in name or "S-RRNA" in name or "SRNA" in name:
            return "RRNS"
        if "LARGE" in name or "16S" in name or "RRNL" in name or "LSU" in name or "L-RRNA" in name or "LRNA" in name:
            return "RRNL"
        return name

    elif ftype == 'tRNA':
        name_clean = name.replace("-", "").replace("_", "").replace(" ", "")
        if name_clean.startswith("TRNA"):
            name_clean = name_clean[4:]
        elif name_clean.startswith("TRN"):
            name_clean = name_clean[3:]
        
        codon = feature.qualifiers.get('codon_recognized', [None])[0]
        if codon:
            codon = codon.upper()
            
        if "LEU" in name_clean or name_clean == "L":
            if codon:
                # Convención estándar metazoos/MITOS2: trnL1(CUN) y trnL2(UUR)
                if "CUN" in codon: return "TRNL1"
                if "UUR" in codon: return "TRNL2"
            if "1" in name_clean: return "TRNL1"
            if "2" in name_clean: return "TRNL2"
            return "TRNL"
            
        if "SER" in name_clean or name_clean == "S":
            if codon:
                if "AGN" in codon: return "TRNS1"
                if "UCN" in codon: return "TRNS2"
            if "1" in name_clean: return "TRNS1"
            if "2" in name_clean: return "TRNS2"
            return "TRNS"
            
        aa_map = {
            "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
            "ILE": "I", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
        }
        for aa_3, aa_1 in aa_map.items():
            if aa_3 in name_clean:
                return f"TRN{aa_1}"
                
        if len(name_clean) == 1 and name_clean in aa_map.values():
            return f"TRN{name_clean}"
            
        if name_clean in ["S1", "S2", "L1", "L2"]:
            return f"TRN{name_clean}"
            
        return f"TRN{name_clean}"

    return None

def get_adjacencies(genes):
    adj = set()
    if len(genes) < 2:
        return adj
    # For a circular genome, adjacent genes wrap around
    for i in range(len(genes)):
        g1 = genes[i]['label']
        g2 = genes[(i + 1) % len(genes)]['label']
        if g1 != g2:
            adj.add(frozenset({g1, g2}))
    return adj

def main():
    parser = argparse.ArgumentParser(description="Multi-Genome GenBank Synteny Plotter and Block Detector using gggenomes.")
    parser.add_argument("--dir", required=True, help="Directory containing GenBank files.")
    parser.add_argument("--exclude", nargs="*", default=[], help="GenBank filenames to exclude.")
    parser.add_argument("--out", default="multi_synteny_plot.png", help="Path to output plot image.")
    parser.add_argument("--blocks", default="syntenic_blocks.tsv", help="Path to output syntenic blocks TSV file.")
    parser.add_argument("--width", type=float, default=20.0, help="Plot width in inches.")
    parser.add_argument("--height", type=float, default=14.0, help="Plot height in inches.")
    parser.add_argument("--title", default="Mitochondrial Synteny Map (Normalized)", help="Plot title.")
    parser.add_argument("--min-block-size", type=int, default=3, help="Minimum number of genes in a syntenic block.")
    parser.add_argument("--start-gene", default="COX1", help="Gene name to align and anchor to the start of the plot.")
    args = parser.parse_args()

    start_gene = args.start_gene.upper().strip()
    if start_gene in ["NAD5", "ND5"]:
        start_gene = "ND5"

    # Find and parse GenBank files
    gb_files = []
    for f in os.listdir(args.dir):
        if f.endswith(('.gb', '.gbk', '.genbank')) and f not in args.exclude:
            gb_files.append(os.path.join(args.dir, f))
            
    if not gb_files:
        print("Error: No GenBank files found in target directory after exclusions.")
        sys.exit(1)
        
    print(f"Found {len(gb_files)} GenBank files to compare.")

    # 1. First parse all GenBank files and extract raw records
    raw_genomes = []
    seen_bin_ids = set()
    for path in gb_files:
        records = list(SeqIO.parse(path, "genbank"))
        if not records:
            continue
        record0 = records[0]
        organism = record0.annotations.get('organism', 'Unknown')
        # Use first record id as seq_id
        seq_id = record0.id
        bin_id = f"{organism} ({seq_id})"
        if bin_id in seen_bin_ids:
            print(f"  Warning: duplicate genome {bin_id} found (from file {os.path.basename(path)}), skipping.")
            continue
        seen_bin_ids.add(bin_id)
        
        raw_genomes.append({
            "path": path,
            "filename": os.path.basename(path),
            "organism": organism,
            "seq_id": seq_id,
            "bin_id": bin_id,
            "records": records
        })
        
    # 2. Find a reference genome (must be single-record)
    ref_genome_raw = None
    for rg in raw_genomes:
        if len(rg["records"]) == 1:
            ref_genome_raw = rg
            break
    if not ref_genome_raw:
        # Fallback to first parsed genome if all are multi-record
        ref_genome_raw = raw_genomes[0]
        
    print(f"\nUsing {ref_genome_raw['bin_id']} as reference to order contigs/records of multi-record genomes.")
    
    # Extract reference gene order for alignment
    ref_genes = {}
    seen_ref = set()
    for feat in ref_genome_raw["records"][0].features:
        norm = normalize_feature(feat)
        if norm:
            start = int(feat.location.start) + 1
            end = int(feat.location.end)
            strand = "+" if feat.strand == 1 else "-"
            key = (norm, start, end, strand)
            if key in seen_ref:
                continue
            seen_ref.add(key)
            if norm not in ref_genes:
                ref_genes[norm] = {
                    "mid": (start + end) / 2,
                    "strand": strand
                }
                
    # 3. Process each raw genome
    genomes_data = []
    for rg in raw_genomes:
        records = rg["records"]
        bin_id = rg["bin_id"]
        
        if len(records) == 1:
            # Single-record genome
            record = records[0]
            feats_list = []
            seen_keys = set()
            for feat in record.features:
                norm = normalize_feature(feat)
                if norm:
                    start = int(feat.location.start) + 1
                    end = int(feat.location.end)
                    strand = "+" if feat.strand == 1 else "-"
                    key = (norm, start, end, strand)
                    if key in seen_keys:
                        continue
                    seen_keys.add(key)
                    feats_list.append({
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "type": feat.type,
                        "label": norm
                    })
            feats_list.sort(key=lambda x: x["start"])
            
            genomes_data.append({
                "filename": rg["filename"],
                "seq_id": rg["seq_id"],
                "bin_id": bin_id,
                "length": len(record.seq),
                "features": feats_list,
                "adjacencies": get_adjacencies(feats_list)
            })
            
        else:
            # Multi-record genome
            print(f"Aligning and ordering contigs of multi-record genome {bin_id} against reference...")
            contig_data = []
            for r in records:
                matches = []
                seen_qry = set()
                all_feats = []
                for feat in r.features:
                    norm = normalize_feature(feat)
                    if norm:
                        start = int(feat.location.start) + 1
                        end = int(feat.location.end)
                        strand = "+" if feat.strand == 1 else "-"
                        key = (norm, start, end, strand)
                        if key in seen_qry:
                            continue
                        seen_qry.add(key)
                        
                        feat_obj = {
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "type": feat.type,
                            "label": norm
                        }
                        all_feats.append(feat_obj)
                        
                        if norm in ref_genes:
                            matches.append({
                                "name": norm,
                                "q_start": start,
                                "q_end": end,
                                "q_strand": strand,
                                "r_mid": ref_genes[norm]["mid"],
                                "r_strand": ref_genes[norm]["strand"],
                                "type": feat.type
                            })
                
                # Representative position
                cds_matches = [m for m in matches if m["type"] == "CDS"]
                if cds_matches:
                    rep_ref_pos = min(m["r_mid"] for m in cds_matches)
                elif matches:
                    rep_ref_pos = sum(m["r_mid"] for m in matches) / len(matches)
                else:
                    rep_ref_pos = float('inf')
                    
                # Determine orientation
                should_flip = False
                if len(matches) >= 2:
                    sorted_matches = sorted(matches, key=lambda x: x["q_start"])
                    R = [m["r_mid"] for m in sorted_matches]
                    concordant = 0
                    discordant = 0
                    for i in range(len(R)):
                        for j in range(i + 1, len(R)):
                            if R[i] < R[j]:
                                concordant += 1
                            elif R[i] > R[j]:
                                discordant += 1
                    if discordant > concordant:
                        should_flip = True
                elif len(matches) == 1:
                    m = matches[0]
                    if m["q_strand"] != m["r_strand"]:
                        should_flip = True
                        
                contig_data.append({
                    "record": r,
                    "length": len(r.seq),
                    "rep_ref_pos": rep_ref_pos,
                    "should_flip": should_flip,
                    "features": all_feats,
                    "matches": matches
                })
            
            # Sort query contigs
            contig_data.sort(key=lambda x: (x["rep_ref_pos"] == float('inf'), x["rep_ref_pos"]))
            
            # Concatenate
            feats_list = []
            current_offset = 0
            for idx, c in enumerate(contig_data, 1):
                r_len = c["length"]
                flip = c["should_flip"]
                print(f"  Contig {idx}: {c['record'].id} (len={r_len}), should_flip={flip}, matches={[m['name'] for m in c['matches']]}")
                for f in c["features"]:
                    if flip:
                        start = current_offset + (r_len - f["end"] + 1)
                        end = current_offset + (r_len - f["start"] + 1)
                        strand = "-" if f["strand"] == "+" else "+"
                    else:
                        start = current_offset + f["start"]
                        end = current_offset + f["end"]
                        strand = f["strand"]
                    feats_list.append({
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "type": f["type"],
                        "label": f["label"]
                    })
                current_offset += r_len
                
            genomes_data.append({
                "filename": rg["filename"],
                "seq_id": rg["seq_id"],
                "bin_id": bin_id,
                "length": current_offset,
                "features": feats_list,
                "adjacencies": get_adjacencies(feats_list)
            })

    # Order genomes using nearest neighbor greedy algorithm based on adjacency similarity
    print("\nOrdering genomes to minimize crossed lines...")
    ordered = [genomes_data[0]]
    remaining = genomes_data[1:]
    
    while remaining:
        curr = ordered[-1]
        # Find remaining with highest similarity
        best_sim = -1
        best_idx = 0
        for idx, r in enumerate(remaining):
            sim = len(curr["adjacencies"].intersection(r["adjacencies"]))
            if sim > best_sim:
                best_sim = sim
                best_idx = idx
        ordered.append(remaining.pop(best_idx))
        
    print("Genome order selected:")
    for idx, g in enumerate(ordered, 1):
        print(f"  {idx}. {g['bin_id']} (len={g['length']} bp, genes={len(g['features'])})")

    # Orient and rotate genomes so start_gene starts at 1 and is on the positive strand
    print(f"\nRotating and orienting genomes so {start_gene} starts at 1 on the positive strand...")
    oriented = []
    for g in ordered:
        L = g["length"]
        features = g["features"]
        
        # Find anchor gene
        anchor_feat = None
        for f in features:
            if f["label"] == start_gene:
                anchor_feat = f
                break
                
        if not anchor_feat:
            print(f"  Warning: {start_gene} not found in {g['bin_id']}, skipping rotation.")
            g["oriented_features"] = features
            oriented.append(g)
            continue
            
        # 1. Flip if anchor is on the negative strand
        should_flip = (anchor_feat["strand"] == "-")
        if should_flip:
            flipped_features = []
            for f in features:
                start = L - f["end"] + 1
                end = L - f["start"] + 1
                strand = "-" if f["strand"] == "+" else "+"
                flipped_features.append({
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "type": f["type"],
                    "label": f["label"]
                })
            # Re-sort and find anchor again
            flipped_features.sort(key=lambda x: x["start"])
            features = flipped_features
            for f in features:
                if f["label"] == start_gene:
                    anchor_feat = f
                    break
        
        # 2. Shift so anchor starts at 1
        S_anchor = anchor_feat["start"]
        shift = S_anchor - 1
        
        shifted_features = []
        for f in features:
            start_s = (f["start"] - 1 - shift) % L + 1
            end_s = (f["end"] - 1 - shift) % L + 1
            if start_s > end_s:
                end_s += L
            shifted_features.append({
                "start": start_s,
                "end": end_s,
                "strand": f["strand"],
                "type": f["type"],
                "label": f["label"]
            })
            
        # Sort and save
        shifted_features.sort(key=lambda x: x["start"])
        g["oriented_features"] = shifted_features
        g["should_flip"] = should_flip
        oriented.append(g)
        print(f"  Rotated {g['bin_id']}: flipped={should_flip}, shift={shift} bp")

    blocks_records = []
    for i in range(len(oriented) - 1):
        gA = oriented[i]
        gB = oriented[i + 1]
        
        shared_names = set(f["label"] for f in gA["oriented_features"]).intersection(f["label"] for f in gB["oriented_features"])
        if not shared_names:
            continue
            
        shared_A = [f for f in gA["oriented_features"] if f["label"] in shared_names]
        shared_B = [f for f in gB["oriented_features"] if f["label"] in shared_names]
        
        indices_B = {f["label"]: idx for idx, f in enumerate(shared_B)}
        
        # Find linear consecutive blocks
        current_block = []
        current_dir = None
        
        def save_block(block, direction):
            if len(block) >= args.min_block_size:
                gene_str = " -> ".join(block) if direction == 1 else " <- ".join(block)
                blocks_records.append({
                    "genome_A": gA["bin_id"],
                    "genome_B": gB["bin_id"],
                    "block_size": len(block),
                    "direction": "Direct" if direction == 1 else "Inverted",
                    "genes": gene_str
                })

        for idx, f in enumerate(shared_A):
            name = f["label"]
            idx_B = indices_B[name]
            
            if not current_block:
                current_block.append(name)
                continue
                
            prev_name = current_block[-1]
            prev_idx_B = indices_B[prev_name]
            diff = idx_B - prev_idx_B
            
            if len(current_block) == 1:
                if diff == 1:
                    current_dir = 1
                    current_block.append(name)
                elif diff == -1:
                    current_dir = -1
                    current_block.append(name)
                else:
                    save_block(current_block, current_dir)
                    current_block = [name]
                    current_dir = None
            else:
                if diff == current_dir:
                    current_block.append(name)
                else:
                    save_block(current_block, current_dir)
                    current_block = [name]
                    current_dir = None
                    
        save_block(current_block, current_dir)

    # Write blocks to TSV file
    print(f"Writing syntenic blocks to: {args.blocks}...")
    with open(args.blocks, "w") as out_f:
        out_f.write("Genome_A\tGenome_B\tBlock_Size\tDirection\tGenes\n")
        for b in blocks_records:
            out_f.write(f"{b['genome_A']}\t{b['genome_B']}\t{b['block_size']}\t{b['direction']}\t{b['genes']}\n")

    # Build final tables for R (scaling to 100%)
    seqs_tsv = ["bin_id\tseq_id\tlength"]
    feats_tsv = ["seq_id\tstart\tend\tstrand\tfeat_id\ttype\tlabel"]
    links_tsv = ["seq_id\tstart\tend\tseq_id2\tstart2\tend2\tlabel\ttype"]
    
    feat_counter = 0
    
    for g in oriented:
        L = g["length"]
        # Scale factor
        scale = 100.0 / L if L > 0 else 1.0
        
        # Write sequence record
        seqs_tsv.append(f"{g['bin_id']}\t{g['seq_id']}\t100.0")
        
        # Write oriented features
        for f in g["oriented_features"]:
            feat_counter += 1
            start_scaled = f["start"] * scale
            end_scaled = f["end"] * scale
            feats_tsv.append(f"{g['seq_id']}\t{start_scaled}\t{end_scaled}\t{f['strand']}\tf_{feat_counter}\t{f['type']}\t{f['label']}")

    # Write links between consecutive tracks
    for i in range(len(oriented) - 1):
        gA = oriented[i]
        gB = oriented[i + 1]
        
        scale_A = 100.0 / gA["length"]
        scale_B = 100.0 / gB["length"]
        
        # Find matching genes
        genes_A_map = {f["label"]: f for f in gA["oriented_features"]}
        genes_B_map = {f["label"]: f for f in gB["oriented_features"]}
        
        for name in set(genes_A_map.keys()).intersection(genes_B_map.keys()):
            fA = genes_A_map[name]
            fB = genes_B_map[name]
            
            links_tsv.append(
                f"{gA['seq_id']}\t{fA['start'] * scale_A}\t{fA['end'] * scale_A}\t"
                f"{gB['seq_id']}\t{fB['start'] * scale_B}\t{fB['end'] * scale_B}\t"
                f"{name}\t{fA['type']}"
            )

    # Write temporary TSVs
    print("Writing temporary tables for R...")
    with open("tmp_multi_seqs.tsv", "w") as f:
        f.write("\n".join(seqs_tsv) + "\n")
    with open("tmp_multi_feats.tsv", "w") as f:
        f.write("\n".join(feats_tsv) + "\n")
    with open("tmp_multi_links.tsv", "w") as f:
        f.write("\n".join(links_tsv) + "\n")

    # Generate temporary R script
    # Maintain the sleek aesthetic: thin gene arrows, colored by gene name, 10-column legend
    # For multiple tracks, R needs to retain the order we computed. We set bin_id levels to our ordered bin_ids!
    bin_id_levels = ", ".join(f'"{g["bin_id"]}"' for g in oriented)
    
    r_code = f"""
library(gggenomes)
library(readr)
library(ggplot2)
library(dplyr)

seq_tbl <- read_tsv("tmp_multi_seqs.tsv", col_types = cols())
feat_tbl <- read_tsv("tmp_multi_feats.tsv", col_types = cols())
link_tbl <- read_tsv("tmp_multi_links.tsv", col_types = cols())

# Lock the order of genomes as calculated in Python
seq_tbl$bin_id <- factor(seq_tbl$bin_id, levels = c({bin_id_levels}))

# Create plot
p <- gggenomes(seqs = seq_tbl, feats = feat_tbl, links = link_tbl, spacing = 0) +
  geom_seq() +
  geom_bin_label(size = 3.5, fontface = "bold", expand_left = 0.4) +
  geom_link(aes(fill = label), alpha = 0.35) +
  geom_gene(aes(fill = label), size = 3, linewidth = 0.2) +
  geom_gene_tag(aes(label = ifelse(type %in% c("CDS", "rRNA"), label, "")), nudge_y = 0.15, check_overlap = TRUE, angle = 60, size = 2.5) +
  scale_x_continuous(labels = function(x) paste0(x, '%')) +
  theme_minimal() +
  labs(
    title = "{args.title}",
    subtitle = "Links represent gene-to-gene collinear synteny",
    x = "Genomic Position (%)",
    y = NULL,
    fill = "Gene"
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 11, color = "darkgray"),
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(10, 15, 10, 15, "pt")
  ) +
  guides(fill = guide_legend(ncol = 10))

# Save plot
ggsave("{args.out}", plot = p, width = {args.width}, height = {args.height}, dpi = 300)
print(paste("Saved multi-track synteny plot to:", "{args.out}"))
"""

    with open("tmp_run_multi_gggenomes.R", "w") as f:
        f.write(r_code)

    # Resolve Rscript dynamically (env var RSCRIPT_BIN or PATH, portable across hosts)
    import shutil
    rscript_bin = os.environ.get("RSCRIPT_BIN") or shutil.which("Rscript") or "Rscript"
    print(f"Executing R script using {rscript_bin}...")
    
    # Run the R script. Since this script is running inside Windows, we execute it via wsl if platform is windows
    if sys.platform == "win32":
        def to_wsl_path(win_path):
            abs_p = os.path.abspath(win_path)
            match = re.match(r'^([a-zA-Z]):\\(.*)$', abs_p)
            if match:
                drive = match.group(1).lower()
                rest = match.group(2).replace('\\', '/')
                return f"/mnt/{drive}/{rest}"
            return abs_p.replace('\\', '/')

        wsl_out = to_wsl_path(args.out)
        with open("tmp_run_multi_gggenomes.R", "r") as f:
            content = f.read()
        content = content.replace(args.out, wsl_out)
        with open("tmp_run_multi_gggenomes.R", "w") as f:
            f.write(content)
            
        cmd = ["wsl", rscript_bin, "tmp_run_multi_gggenomes.R"]
    else:
        cmd = [rscript_bin, "tmp_run_multi_gggenomes.R"]
        
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error running R script: {e}")
        sys.exit(1)
    finally:
        # Clean up temporary files
        print("Cleaning up temporary files...")
        for temp_file in ["tmp_multi_seqs.tsv", "tmp_multi_feats.tsv", "tmp_multi_links.tsv", "tmp_run_multi_gggenomes.R"]:
            if os.path.exists(temp_file):
                os.remove(temp_file)
                
    print("Multi-Genome Synteny plot and block detection complete!")

if __name__ == '__main__':
    main()
