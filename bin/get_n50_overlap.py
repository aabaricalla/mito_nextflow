#!/usr/bin/env python3
"""
bin/get_n50_overlap.py
Calcula dinámicamente la métrica Nx (por defecto N90) de las lecturas para
el parámetro de solapamiento mínimo (-m) de Flye.
Al usar N90, el 90% de las bases secuenciadas provienen de lecturas de al menos
esta longitud, garantizando conectividad en el grafo de ensamblaje.
"""
import sys
import gzip

def get_nx(fastq_path, fraction=0.90):
    lengths = []
    total_len = 0
    
    # Abre archivos comprimidos o planos de forma transparente
    opener = gzip.open if fastq_path.endswith('.gz') else open
    mode = 'rt' if fastq_path.endswith('.gz') else 'r'
    
    try:
        with opener(fastq_path, mode) as f:
            while True:
                header = f.readline()
                if not header:
                    break
                seq = f.readline().strip()
                f.readline() # plus
                f.readline() # qual
                l = len(seq)
                lengths.append(l)
                total_len += l
    except Exception:
        return 0

    if not lengths:
        return 0

    lengths.sort(reverse=True)
    target_len = total_len * fraction
    running_sum = 0
    for length in lengths:
        running_sum += length
        if running_sum >= target_len:
            return length
    return lengths[-1]

def main():
    if len(sys.argv) < 3:
        sys.exit("Uso: get_n50_overlap.py <fastq> <fallback_overlap> [fraction=0.90]")
        
    fastq_path = sys.argv[1]
    fallback = int(sys.argv[2])
    fraction = float(sys.argv[3]) if len(sys.argv) > 3 else 0.90
    
    n_metric = get_nx(fastq_path, fraction=fraction)

    if n_metric <= 0:
        min_overlap = max(1000, min(10000, fallback))
    else:
        # Redondear hacia abajo al centenar más cercano y acotar al rango válido de Flye [1000, 10000]
        min_overlap = (n_metric // 100) * 100
        min_overlap = max(1000, min(10000, min_overlap))

    print(min_overlap)

if __name__ == '__main__':
    main()
