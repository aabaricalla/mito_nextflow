#!/usr/bin/env python3
import sys
import os
import subprocess

def main():
    if len(sys.argv) < 3:
        sys.exit("Uso: get_mapped_reads_stats.py <bam_file> <output_txt>")
        
    bam_file = sys.argv[1]
    out_file = sys.argv[2]
    
    count = 0
    n50 = 0
    
    if os.path.exists(bam_file) and os.path.getsize(bam_file) > 0:
        try:
            # -F 2308 descarta no mapeadas (0x4), secundarias (0x100) y suplementarias (0x800, ej. cruce circular)
            proc = subprocess.Popen(['samtools', 'view', '-F', '2308', bam_file],
                                    stdout=subprocess.PIPE, text=True, bufsize=1048576)
            lens = []
            for line in proc.stdout:
                parts = line.split('\t')
                if len(parts) > 9 and parts[9] != '*':
                    lens.append(len(parts[9]))
            rc = proc.wait()
            if rc != 0:
                print(f"ERROR: samtools view retornó código {rc} para {bam_file}", file=sys.stderr)
                sys.exit(rc)
            
            count = len(lens)
            if count > 0:
                lens.sort(reverse=True)
                half = sum(lens) / 2.0
                cum = 0
                for l in lens:
                    cum += l
                    if cum >= half:
                        n50 = l
                        break
        except Exception as e:
            print(f"Error procesando BAM {bam_file}: {e}", file=sys.stderr)
            
    with open(out_file, 'w') as out:
        out.write(f"mapped_reads\t{count}\n")
        out.write(f"mapped_reads_n50\t{n50}\n")
    print(f"Estadísticas de mapeo: {count} lecturas, N50 = {n50} bp -> {out_file}")

if __name__ == '__main__':
    main()
