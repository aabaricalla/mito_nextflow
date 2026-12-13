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
        if name in ["ATP8", "A8"]: return "ATP8"
        match_nd = re.match(r'^(?:NAD|ND)(\d[L]?)$', name)
        if match_nd:
            return f"ND{match_nd.group(1)}"
        return name

    elif ftype == 'rRNA':
        if "SMALL" in name or "12S" in name or "RRNS" in name or "SSU" in name or name == "RRNS":
            return "RRNS"
        if "LARGE" in name or "16S" in name or "RRNL" in name or "LSU" in name or name == "RRNL":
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

def main():
    parser = argparse.ArgumentParser(description="Parse GenBank files and generate synteny plot using gggenomes.")
    parser.add_argument("--gb1", required=True, help="Path to reference GenBank file (single or multi-record).")
    parser.add_argument("--gb2", required=True, help="Path to query GenBank file (to align and orient against gb1).")
    parser.add_argument("--out", default="synteny_plot.png", help="Path to output plot image.")
    parser.add_argument("--width", type=float, default=18.0, help="Plot width in inches.")
    parser.add_argument("--height", type=float, default=8.0, help="Plot height in inches.")
    parser.add_argument("--title", default="Mitochondrial Synteny Comparison", help="Title of the plot.")
    parser.add_argument("--ref-name", default="Reference", help="Label for the reference track.")
    parser.add_argument("--qry-name", default="Query", help="Label for the query track.")
    parser.add_argument("--scale-percent", action="store_true", default=True, help="Scale tracks to 100% instead of raw base pairs (default: True).")
    parser.add_argument("--no-scale", action="store_false", dest="scale_percent", help="Disable 100% scaling and plot in raw base pairs.")
    args = parser.parse_args()

    # Verify input files
    if not os.path.exists(args.gb1):
        print(f"Error: Reference GenBank file not found: {args.gb1}")
        sys.exit(1)
    if not os.path.exists(args.gb2):
        print(f"Error: Query GenBank file not found: {args.gb2}")
        sys.exit(1)

    print(f"Parsing reference GenBank: {args.gb1}")
    ref_records = list(SeqIO.parse(args.gb1, "genbank"))
    print(f"Parsing query GenBank: {args.gb2}")
    qry_records = list(SeqIO.parse(args.gb2, "genbank"))

    # Map reference features to normalized names for collinearity
    # For simplicity, we assume the reference is already collinear or a single chromosome
    ref_genes = {}
    ref_feats_list = []
    seen_ref = set()

    for r in ref_records:
        for feat in r.features:
            norm = normalize_feature(feat)
            if norm:
                start = int(feat.location.start) + 1
                end = int(feat.location.end)
                strand = "+" if feat.strand == 1 else "-"
                
                # Deduplicate
                key = (r.id, norm, start, end, strand)
                if key in seen_ref:
                    continue
                seen_ref.add(key)
                
                # Save first occurrence for mapping
                if norm not in ref_genes:
                    ref_genes[norm] = {
                        "seq_id": r.id,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "mid": (start + end) / 2
                    }
                ref_feats_list.append({
                    "seq_id": r.id,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "type": feat.type,
                    "label": norm
                })

    print(f"Extracted {len(ref_feats_list)} reference features ({len(ref_genes)} unique gene names).")

    # Analyze query contigs for collinearity and orientation
    contig_data = []
    for r in qry_records:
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
        
        # Determine representative position on reference (prioritizing CDS)
        cds_matches = [m for m in matches if m["type"] == "CDS"]
        if cds_matches:
            rep_ref_pos = min(m["r_mid"] for m in cds_matches)
        elif matches:
            rep_ref_pos = sum(m["r_mid"] for m in matches) / len(matches)
        else:
            rep_ref_pos = float('inf')
            
        # Determine orientation (should we flip the contig?)
        should_flip = False
        if len(matches) >= 2:
            # Sort matching genes by their start position on query contig
            sorted_matches = sorted(matches, key=lambda x: x["q_start"])
            R = [m["r_mid"] for m in sorted_matches]
            # Sign test (Kendall's tau numerator)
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
            # Compare strand of the single matching gene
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

    # Sort query contigs by representative reference position
    # Contigs with no matches go to the end
    contig_data.sort(key=lambda x: (x["rep_ref_pos"] == float('inf'), x["rep_ref_pos"]))

    print("\nQuery contigs alignment and ordering:")
    for idx, c in enumerate(contig_data, 1):
        print(f"  {idx}. {c['record'].id} (len={c['length']}): Rep Ref Pos = {c['rep_ref_pos']:.1f}, Should Flip = {c['should_flip']}, Matches = {[m['name'] for m in c['matches']]}")

    # Calculate scale factors if requested
    L_ref_total = sum(len(r.seq) for r in ref_records)
    L_qry_total = sum(c["length"] for c in contig_data)
    
    if args.scale_percent:
        scale_ref = 100.0 / L_ref_total if L_ref_total > 0 else 1.0
        scale_qry = 100.0 / L_qry_total if L_qry_total > 0 else 1.0
        print(f"Scaling tracks to 100%:")
        print(f"  Reference total length: {L_ref_total} bp (scale factor = {scale_ref})")
        print(f"  Query total length: {L_qry_total} bp (scale factor = {scale_qry})")
    else:
        scale_ref = 1.0
        scale_qry = 1.0
        print(f"No scaling applied (plotting in raw base pairs).")

    # Build final tables for R
    # 1. Seqs table
    seqs_tsv = ["bin_id\tseq_id\tlength"]
    # Reference contigs
    for r in ref_records:
        seqs_tsv.append(f"{args.ref_name}\t{r.id}\t{len(r.seq) * scale_ref}")
    # Query contigs (in sorted order)
    for c in contig_data:
        seqs_tsv.append(f"{args.qry_name}\t{c['record'].id}\t{c['length'] * scale_qry}")

    # 2. Feats table
    feats_tsv = ["seq_id\tstart\tend\tstrand\tfeat_id\ttype\tlabel"]
    feat_counter = 0
    
    # Reference features
    for f in ref_feats_list:
        feat_counter += 1
        feats_tsv.append(f"{f['seq_id']}\t{f['start'] * scale_ref}\t{f['end'] * scale_ref}\t{f['strand']}\tf_{feat_counter}\t{f['type']}\t{f['label']}")

    # Query features (with flipping applied if necessary)
    for c in contig_data:
        r_id = c["record"].id
        L = c["length"]
        flip = c["should_flip"]
        
        for f in c["features"]:
            feat_counter += 1
            if flip:
                start = L - f["end"] + 1
                end = L - f["start"] + 1
                strand = "-" if f["strand"] == "+" else "+"
            else:
                start = f["start"]
                end = f["end"]
                strand = f["strand"]
            
            # Scale coordinates
            start_scaled = start * scale_qry
            end_scaled = end * scale_qry
            
            feats_tsv.append(f"{r_id}\t{start_scaled}\t{end_scaled}\t{strand}\tf_{feat_counter}\t{f['type']}\t{f['label']}")

    # 3. Links table
    links_tsv = ["seq_id\tstart\tend\tseq_id2\tstart2\tend2\tlabel\ttype"]
    # For each query feature, if it matches a reference feature, write a link
    for c in contig_data:
        r_id = c["record"].id
        L = c["length"]
        flip = c["should_flip"]
        
        for f in c["features"]:
            norm = f["label"]
            if norm in ref_genes:
                ref_info = ref_genes[norm]
                # Query coordinates (flipped if necessary)
                if flip:
                    q_start = L - f["end"] + 1
                    q_end = L - f["start"] + 1
                else:
                    q_start = f["start"]
                    q_end = f["end"]
                
                # Scale query coordinates
                q_start_scaled = q_start * scale_qry
                q_end_scaled = q_end * scale_qry
                # Scale reference coordinates
                r_start_scaled = ref_info['start'] * scale_ref
                r_end_scaled = ref_info['end'] * scale_ref
                
                links_tsv.append(f"{r_id}\t{q_start_scaled}\t{q_end_scaled}\t{ref_info['seq_id']}\t{r_start_scaled}\t{r_end_scaled}\t{norm}\t{f['type']}")

    # Write tables to temporary TSV files in current directory
    print("\nWriting temporary data files...")
    with open("tmp_synteny_seqs.tsv", "w") as f:
        f.write("\n".join(seqs_tsv) + "\n")
    with open("tmp_synteny_feats.tsv", "w") as f:
        f.write("\n".join(feats_tsv) + "\n")
    with open("tmp_synteny_links.tsv", "w") as f:
        f.write("\n".join(links_tsv) + "\n")

    # Generate temporary R script
    x_axis_label = "Genomic Position (%)" if args.scale_percent else "Genomic Position (bp)"
    spacing_val = 0 if args.scale_percent else 1000
    
    r_scale_x = ""
    if args.scale_percent:
        r_scale_x = "  scale_x_continuous(labels = function(x) paste0(x, '%')) +"

    r_code = f"""
library(gggenomes)
library(readr)
library(ggplot2)

seqs <- read_tsv("tmp_synteny_seqs.tsv", col_types = cols())
feats <- read_tsv("tmp_synteny_feats.tsv", col_types = cols())
links <- read_tsv("tmp_synteny_links.tsv", col_types = cols())

# Ensure factor order of bins is Reference, then Query
seqs$bin_id <- factor(seqs$bin_id, levels = c("{args.ref_name}", "{args.qry_name}"))

# Create plot
p <- gggenomes(seqs = seqs, feats = feats, links = links, spacing = {spacing_val}) +
  geom_seq() +
  geom_bin_label(size = 4, fontface = "bold", expand_left = 0.4) +
  geom_link(aes(fill = label), alpha = 0.35) +
  geom_gene(aes(fill = label), size = 3, linewidth = 0.2) +
  geom_gene_tag(aes(label = label), nudge_y = 0.1, check_overlap = TRUE, angle = 60, size = 2.5) +
{r_scale_x}
  theme_minimal() +
  labs(
    title = "{args.title}",
    subtitle = "Links represent gene-to-gene collinear synteny",
    x = "{x_axis_label}",
    y = NULL,
    fill = "Gene"
  ) +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 10, color = "darkgray"),
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(10, 15, 10, 15, "pt")
  ) +
  guides(fill = guide_legend(ncol = 10))

# Save plot
ggsave("{args.out}", plot = p, width = {args.width}, height = {args.height}, dpi = 300)
print(paste("Saved synteny plot to:", "{args.out}"))
"""
    
    with open("tmp_run_gggenomes.R", "w") as f:
        f.write(r_code)

    # Resolve Rscript dynamically (env var RSCRIPT_BIN or PATH, portable across hosts)
    import shutil
    rscript_bin = os.environ.get("RSCRIPT_BIN") or shutil.which("Rscript") or "Rscript"
    print(f"Executing R script using {rscript_bin}...")
    
    # If running on Windows, wrap command in 'wsl'
    if sys.platform == "win32":
        cmd = ["wsl", rscript_bin, "tmp_run_gggenomes.R"]
    else:
        cmd = [rscript_bin, "tmp_run_gggenomes.R"]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        print(res.stdout)
    except subprocess.CalledProcessError as e:
        print("Error executing R script:")
        print("STDOUT:", e.stdout)
        print("STDERR:", e.stderr)
        sys.exit(e.returncode)
    finally:
        # Clean up temporary files
        print("Cleaning up temporary files...")
        for tmp_file in ["tmp_synteny_seqs.tsv", "tmp_synteny_feats.tsv", "tmp_synteny_links.tsv", "tmp_run_gggenomes.R"]:
            if os.path.exists(tmp_file):
                os.remove(tmp_file)

    print("Synteny plot generation complete!")

if __name__ == "__main__":
    main()
