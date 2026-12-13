#!/usr/bin/env python3
import sys
import os

def read_fasta_lengths(fasta_path):
    lengths = {}
    current_id = None
    current_seq_len = 0
    
    if not os.path.exists(fasta_path) or os.path.getsize(fasta_path) == 0:
        return lengths

    with open(fasta_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_id is not None:
                    lengths[current_id] = current_seq_len
                current_id = line[1:].split()[0]
                current_seq_len = 0
            else:
                current_seq_len += len(line)
        if current_id is not None:
            lengths[current_id] = current_seq_len
            
    return lengths

def calculate_average_depth(depth_path):
    depth_stats = {}
    
    if not os.path.exists(depth_path) or os.path.getsize(depth_path) == 0:
        return depth_stats

    with open(depth_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 3:
                continue
            mol_id = parts[0]
            try:
                depth_val = float(parts[2])
            except ValueError:
                continue
            
            if mol_id not in depth_stats:
                depth_stats[mol_id] = {'sum': 0.0, 'count': 0}
            depth_stats[mol_id]['sum'] += depth_val
            depth_stats[mol_id]['count'] += 1
            
    return depth_stats

def main():
    if len(sys.argv) < 4:
        sys.exit("Uso: calculate_assembly_stats.py <final_assembly.fasta> <depth.tsv> <output_stats.tsv> [initial_read_stats.tsv] [mapped_reads.txt]")
        
    fasta_path = sys.argv[1]
    depth_path = sys.argv[2]
    output_path = sys.argv[3]
    initial_stats_path = sys.argv[4] if len(sys.argv) > 4 else None
    mapped_reads_path = sys.argv[5] if len(sys.argv) > 5 else None
    
    lengths = read_fasta_lengths(fasta_path)
    depths = calculate_average_depth(depth_path)
    
    total_reads = 0
    if initial_stats_path and os.path.exists(initial_stats_path):
        try:
            with open(initial_stats_path, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2 and parts[0] == 'total_reads':
                        total_reads = int(parts[1])
                        break
        except Exception as e:
            print(f"Error leyendo {initial_stats_path}: {e}", file=sys.stderr)
            
    mapped_reads = 0
    mapped_n50 = 0
    if mapped_reads_path and os.path.exists(mapped_reads_path):
        try:
            with open(mapped_reads_path, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        key = parts[0].strip().lower()
                        if key == 'mapped_reads':
                            mapped_reads = int(float(parts[1]))
                        elif key in ('mapped_reads_n50', 'mapped_n50'):
                            mapped_n50 = int(float(parts[1]))
                    elif len(parts) == 1 and parts[0]:
                        try:
                            mapped_reads = int(parts[0])
                        except ValueError:
                            pass
        except Exception as e:
            print(f"Error leyendo {mapped_reads_path}: {e}", file=sys.stderr)
            
    mapping_rate = 0.0
    if total_reads > 0:
        mapping_rate = (mapped_reads / total_reads) * 100.0
        
    # Asegurar que el directorio de salida existe
    out_dir = os.path.dirname(output_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        
    with open(output_path, 'w') as out:
        if initial_stats_path or mapped_reads_path:
            out.write("molecule_id\tlength\taverage_depth\tmapped_reads\tmapped_reads_n50\ttotal_reads\tmapping_rate (%)\n")
        else:
            out.write("molecule_id\tlength\taverage_depth\n")
            
        for mol_id in sorted(lengths.keys()):
            length = lengths[mol_id]
            avg_depth = 0.0
            if mol_id in depths and depths[mol_id]['count'] > 0:
                avg_depth = depths[mol_id]['sum'] / depths[mol_id]['count']
            if initial_stats_path or mapped_reads_path:
                out.write(f"{mol_id}\t{length}\t{avg_depth:.2f}\t{mapped_reads}\t{mapped_n50}\t{total_reads}\t{mapping_rate:.2f}\n")
            else:
                out.write(f"{mol_id}\t{length}\t{avg_depth:.2f}\n")
            
    print(f"Estadísticas de ensamblaje guardadas en: {output_path}")

if __name__ == '__main__':
    main()