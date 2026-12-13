#!/usr/bin/env python3
"""
convert_to_fastq.py
Convierte lecturas FASTA o FASTQ extraídas de DIAMOND en un archivo FASTQ
válido y comprimido (.fq.gz). Si la entrada es FASTA o tiene calidades faltantes,
asigna calidades sintéticas Phred Q40 ('I' * len(secuencia)) para cumplir
rigurosamente con la especificación FASTQ requerida por Autocycler, Rust, Hifiasm y Flye.
"""
import sys
import gzip
import os

def is_gzipped(path):
    with open(path, 'rb') as f:
        return f.read(2) == b'\x1f\x8b'

def open_input(path):
    if is_gzipped(path):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, 'rt', encoding='utf-8', errors='replace')

def is_dummy_quality(qual):
    """
    Detecta si la cadena de calidad FASTQ corresponde a calidades 'dummy' Phred=0 ('!')
    o valores artificiales muy bajos (<= 2) generados por SRA o secuenciadores en subreads crudos.
    """
    if not qual:
        return True
    sample = qual[:200]
    dummy_count = sum(1 for c in sample if c in '!#"')
    return (dummy_count / len(sample)) >= 0.85

def main():
    if len(sys.argv) < 3:
        sys.exit("Uso: convert_to_fastq.py <input.fa|.fq|.gz> <output.fq.gz> [allowed_reads_tsv]")
        
    in_path = sys.argv[1]
    out_path = sys.argv[2]
    allowed_tsv = sys.argv[3] if len(sys.argv) > 3 else None
    
    if not os.path.exists(in_path) or os.path.getsize(in_path) == 0:
        with gzip.open(out_path, 'wt') as outf:
            pass
        print(f"[convert_to_fastq] Archivo de entrada vacío o no encontrado: {in_path}")
        return

    allowed_ids = None
    if allowed_tsv:
        allowed_ids = set()
        if os.path.exists(allowed_tsv) and os.path.getsize(allowed_tsv) > 0:
            with open(allowed_tsv, 'r') as f:
                for line in f:
                    parts = line.strip().split()
                    if parts:
                        allowed_ids.add(parts[0].lstrip('@').lstrip('>'))
        print(f"[convert_to_fastq] Filtrando por {len(allowed_ids)} lecturas permitidas desde {allowed_tsv}")

    # Detectar si es FASTA o FASTQ leyendo la primera línea no vacía
    is_fasta = False
    with open_input(in_path) as test_f:
        for line in test_f:
            line = line.strip()
            if line:
                if line.startswith('>'):
                    is_fasta = True
                break

    count = 0
    with open_input(in_path) as inf, gzip.open(out_path, 'wt', compresslevel=6) as outf:
        if is_fasta:
            # Procesar FASTA -> FASTQ
            header = None
            seq_parts = []
            for line in inf:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if header is not None and seq_parts:
                        if allowed_ids is None or header in allowed_ids:
                            seq = "".join(seq_parts).upper()
                            qual = "I" * len(seq)
                            outf.write(f"@{header}\n{seq}\n+\n{qual}\n")
                            count += 1
                    header = line[1:].split()[0]
                    seq_parts = []
                else:
                    seq_parts.append(line)
            if header is not None and seq_parts:
                if allowed_ids is None or header in allowed_ids:
                    seq = "".join(seq_parts).upper()
                    qual = "I" * len(seq)
                    outf.write(f"@{header}\n{seq}\n+\n{qual}\n")
                    count += 1
            print(f"[convert_to_fastq] Convertidas {count} lecturas de FASTA a FASTQ con calidades Q40.")
        else:
            # Procesar FASTQ existente y asegurar paridad de calidad
            dummy_replaced = 0
            while True:
                h = inf.readline()
                if not h:
                    break
                h_clean = h.strip()
                if not h_clean:
                    continue
                seq = inf.readline().strip()
                p = inf.readline()
                q = inf.readline().strip()
                
                header_tokens = h_clean.lstrip('@').split()
                if not header_tokens:
                    continue
                read_id = header_tokens[0]
                if allowed_ids is not None and read_id not in allowed_ids:
                    continue
                    
                count += 1
                if len(q) != len(seq) or is_dummy_quality(q):
                    q = "I" * len(seq)
                    dummy_replaced += 1
                outf.write(h.strip() + "\n" + seq + "\n+\n" + q + "\n")
            if dummy_replaced > 0:
                print(f"[convert_to_fastq] Procesadas {count} lecturas FASTQ ({dummy_replaced} con calidades dummy Phred=0 reemplazadas por Q40).")
            else:
                print(f"[convert_to_fastq] Procesadas {count} lecturas FASTQ asegurando integridad de calidades.")

if __name__ == '__main__':
    main()
