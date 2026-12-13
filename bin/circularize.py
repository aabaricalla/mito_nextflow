#!/usr/bin/env python3
import sys
import os
import subprocess
import json

def run_cmd(cmd):
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return res.returncode, res.stdout, res.stderr

def parse_gfa_for_circularity(gfa_path):
    if not os.path.exists(gfa_path):
        return False, "GFA file not found"

    links = []
    segments = set()

    with open(gfa_path, "r") as f:
        for line in f:
            parts = line.strip().split("\t")
            if not parts:
                continue
            if parts[0] == "S" and len(parts) >= 2:
                segments.add(parts[1])
            elif parts[0] == "L" and len(parts) >= 5:
                links.append((parts[1], parts[2], parts[3], parts[4]))

    # 1. Self-loop directo respetando orientación (ej. s1+ -> s1+ o s1- -> s1-; excluye hairpins +/-)
    for f_seg, f_ori, t_seg, t_ori in links:
        if f_seg == t_seg and f_ori == t_ori:
            return True, f"Self-loop link on segment {f_seg} ({f_ori}->{t_ori})"

    # 2. Grafo bidirigido con nodos orientados (seg, ori) — evita falsos ciclos 2-nodos por enlaces rc
    adj = {}
    for f_seg, f_ori, t_seg, t_ori in links:
        adj.setdefault((f_seg, f_ori), set()).add((t_seg, t_ori))

    visited = set()
    rec_stack = set()

    def dfs(node):
        visited.add(node)
        rec_stack.add(node)
        for neighbor in adj.get(node, ()):
            if neighbor not in visited:
                if dfs(neighbor):
                    return True
            elif neighbor in rec_stack:
                return True
        rec_stack.remove(node)
        return False

    for node in list(adj.keys()):
        if node not in visited:
            if dfs(node):
                return True, f"Directed oriented cycle detected in GFA graph starting at {node[0]}{node[1]}"

    return False, "No circular paths found in GFA"

def check_gfa_directories(gfa_dir):
    if not gfa_dir or not os.path.exists(gfa_dir):
        return False, "No GFA directory specified or path does not exist"
        
    for root, dirs, files in os.walk(gfa_dir):
        for file in files:
            if file.endswith("5_final.gfa") or file.endswith(".gfa"):
                gfa_path = os.path.join(root, file)
                is_circ, reason = parse_gfa_for_circularity(gfa_path)
                if is_circ:
                    return True, f"Found circular GFA in {gfa_path}: {reason}"
                    
    return False, "No GFA indicated circularity"

def main():
    import argparse
    parser = argparse.ArgumentParser(description="Circularization check using minimap2.")
    parser.add_argument("--fasta", required=True, help="Input assembly FASTA")
    parser.add_argument("--gfa-dir", help="Directory containing GFA graphs (Autocycler)")
    parser.add_argument("--min-overlap", type=int, default=200, help="Minimum overlap size (bp)")
    parser.add_argument("--output-json", required=True, help="Output report JSON file")
    parser.add_argument("--paf", help="PAF file from minimap2 auto-alignment")
    args = parser.parse_args()
    
    log_data = {
        "circular": False,
        "overlap_detected": False,
        "overlap_size": 0,
        "gfa_circular": False,
        "gfa_reason": "",
        "trimmed_bases": 0 # kept at 0 because we don't trim
    }

    # 1. Chequear circularidad en GFA
    is_circ_gfa, gfa_reason = check_gfa_directories(args.gfa_dir)
    log_data["gfa_circular"] = is_circ_gfa
    log_data["gfa_reason"] = gfa_reason
    if is_circ_gfa:
        log_data["circular"] = True
        print(f"GFA indica circularidad: {gfa_reason}")

    # 2. Correr minimap2 auto-alineación o leer PAF pre-calculado
    if args.paf:
        if os.path.exists(args.paf):
            print(f"Leyendo PAF pre-calculado: {args.paf}")
            with open(args.paf, "r") as f:
                stdout = f.read()
            rc = 0
        else:
            print(f"ERROR: Archivo PAF no encontrado: {args.paf}", file=sys.stderr)
            stdout = ""
            rc = 1
    else:
        print("Ejecutando minimap2 auto-alineación...")
        cmd = ["minimap2", "-P", "-N", "50", "-x", "asm5", args.fasta, args.fasta]
        rc, stdout, stderr = run_cmd(cmd)
    
    overlap_found = False
    overlap_size = 0
    
    if rc == 0 and stdout.strip():
        for line in stdout.splitlines():
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            qname, qlen, qstart, qend, strand, tname, tlen, tstart, tend, nmatch, alnlen = parts[:11]
            qlen, qstart, qend, tlen, tstart, tend, nmatch, alnlen = map(
                int, [qlen, qstart, qend, tlen, tstart, tend, nmatch, alnlen]
            )
            
            if qname == tname and strand == "+" and alnlen > 0:
                is_start_overlap = (qstart < 500) and (qend < qlen - 500) and (tstart > 500) and (tend > tlen - 500)
                is_end_overlap = (tstart < 500) and (tend < tlen - 500) and (qstart > 500) and (qend > qlen - 500)
                identity = nmatch / float(alnlen)
                curr_overlap = abs(qend - qstart)
                if (is_start_overlap or is_end_overlap) and args.min_overlap <= curr_overlap < (0.5 * qlen) and identity >= 0.85:
                    if curr_overlap > overlap_size:
                        overlap_size = curr_overlap
                        overlap_found = True

    if overlap_found:
        log_data["overlap_detected"] = True
        log_data["overlap_size"] = overlap_size
        log_data["circular"] = True
        print(f"Solapamiento detectado por minimap2: {overlap_size} pb.")
    else:
        print("No se detectó solapamiento terminal por minimap2.")

    with open(args.output_json, "w") as f_json:
        json.dump(log_data, f_json, indent=4)

if __name__ == '__main__':
    main()