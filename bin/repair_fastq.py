#!/usr/bin/env python3
"""
repair_fastq.py
Valida y repara archivos FASTQ extraídos por DIAMOND.
Si las lecturas provenían de un FASTA, DIAMOND deja la 4ta línea de calidad vacía.
Este script asegura que cada secuencia tenga una línea de calidad del mismo tamaño (dummy 'I' = Phred Q40),
haciendo el archivo 100% compatible con analizadores y ensambladores estrictos como Autocycler, Rust, Hifiasm y Flye.
"""
import gzip
import sys
import os

def open_file(path, mode):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)

def main():
    if len(sys.argv) < 3:
        sys.exit("Uso: repair_fastq.py <input_fastq[.gz]> <output_fastq[.gz]>")
        
    in_path = sys.argv[1]
    out_path = sys.argv[2]
    
    repaired_count = 0
    total_count = 0
    
    with open_file(in_path, "rt") as inf, open_file(out_path, "wt") as outf:
        while True:
            header = inf.readline()
            if not header:
                break
            seq = inf.readline().strip()
            plus = inf.readline()
            qual = inf.readline().strip()
            
            total_count += 1
            if len(qual) != len(seq):
                qual = "I" * len(seq)
                repaired_count += 1
                
            outf.write(header + seq + "\n" + (plus if plus.strip() else "+\n") + qual + "\n")
            
    print(f"[repair_fastq] Procesadas {total_count} lecturas ({repaired_count} con calidades sintéticas añadidas).")

if __name__ == "__main__":
    main()
