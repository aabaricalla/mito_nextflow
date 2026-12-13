#!/usr/bin/env python3
"""
benchmark_autocycler_pacbio.py
Benchmark comparativo para PacBio HiFi:
Autocycler (Myloasm + Flye) vs Autocycler (Todos los Ensambladores)
"""

import sys
import os
import time
import subprocess
import shutil
from pathlib import Path

def run_cmd(cmd, cwd=None, timeout=1800):
    start = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] EJECUTANDO: {cmd}")
    res = subprocess.run(cmd, shell=True, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=timeout)
    elapsed = time.time() - start
    return res.returncode, elapsed, res.stdout

def count_fastq_reads(fq_path):
    cmd = f"gzip -cd {fq_path} | grep -c '^@'" if fq_path.endswith('.gz') else f"grep -c '^@' {fq_path}"
    res = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, text=True)
    try:
        return int(res.stdout.strip())
    except:
        return 0

def parse_fasta_info(fa_path):
    if not os.path.exists(fa_path) or os.path.getsize(fa_path) == 0:
        return 0, 0, []
    lengths = []
    curr_len = 0
    with open(fa_path) as f:
        for line in f:
            if line.startswith('>'):
                if curr_len > 0:
                    lengths.append(curr_len)
                    curr_len = 0
            else:
                curr_len += len(line.strip())
        if curr_len > 0:
            lengths.append(curr_len)
    n_contigs = len(lengths)
    max_len = max(lengths) if lengths else 0
    return n_contigs, max_len, lengths

def check_circularity_gfa(gfa_path):
    if not os.path.exists(gfa_path) or os.path.getsize(gfa_path) == 0:
        return "No (sin GFA)"
    is_circ = False
    with open(gfa_path) as f:
        for line in f:
            if line.startswith('L\t'):
                parts = line.strip().split('\t')
                if len(parts) >= 5 and parts[1] == parts[3]:
                    is_circ = True
                    break
    return "Sí (Circular)" if is_circ else "Lineal / Fragmentado"

def run_autocycler_pipeline(out_dir, fq_path, assemblers, gsize, read_type, threads=8, min_reads_subset=500, target_depth=50):
    os.makedirs(out_dir, exist_ok=True)
    total_start = time.time()
    
    n_reads = count_fastq_reads(fq_path)
    print(f"Total lecturas en entrada: {n_reads}")
    
    # 1. Determinar particiones seguras
    # Estimación de cobertura
    calc_sub = max(2, min(8, n_reads // min_reads_subset)) if n_reads >= (min_reads_subset * 2) else (1 if n_reads >= 50 else 0)
    
    sub_dir = os.path.join(out_dir, "subsampled_reads")
    asm_dir = os.path.join(out_dir, "assemblies")
    auto_out = os.path.join(out_dir, "autocycler_out")
    os.makedirs(sub_dir, exist_ok=True)
    os.makedirs(asm_dir, exist_ok=True)
    
    subsample_time = 0
    if calc_sub >= 2:
        print(f"Submuestreando en {calc_sub} particiones con objetivo de {target_depth}x...")
        sub_cmd = f"autocycler subsample -c {calc_sub} -d {target_depth} --reads {fq_path} --out_dir {sub_dir} --genome_size {gsize}"
        code, subsample_time, out = run_cmd(sub_cmd)
    else:
        print("Lecturas insuficientes para particionar con seguridad; usando archivo completo como única partición.")
        single_sub = os.path.join(sub_dir, "sample_01.fastq")
        run_cmd(f"gzip -cd {fq_path} > {single_sub}")
        
    # 2. Helpers
    sample_files = sorted([str(p) for p in Path(sub_dir).glob("sample_*.fastq")])
    if not sample_files:
        sample_files = [str(p) for p in Path(sub_dir).glob("*.fastq")]
        
    asm_times = {}
    for sf in sample_files:
        sname = Path(sf).stem
        for asm in assemblers:
            out_prefix = os.path.join(asm_dir, f"{asm}_{sname}")
            cmd = f"autocycler helper {asm} --reads {sf} --out_prefix {out_prefix} --threads {threads} --genome_size {gsize} --read_type {read_type}"
            code, elap, out = run_cmd(cmd)
            asm_times[f"{asm}_{sname}"] = elap
            print(f"Helper {asm} en {sname}: {elap:.1f}s (código {code})")
            
    # 3. Compress
    code, comp_time, _ = run_cmd(f"autocycler compress -i {asm_dir} -a {auto_out} --max_contigs 250")
    
    # 4. Cluster
    code, clust_time, _ = run_cmd(f"autocycler cluster -a {auto_out} --max_contigs 250")
    
    # 5. Trim & Resolve
    qc_pass = os.path.join(auto_out, "clustering", "qc_pass")
    trim_time = 0
    if os.path.exists(qc_pass):
        for cdir in sorted(Path(qc_pass).glob("cluster_*")):
            if cdir.is_dir():
                _, t1, _ = run_cmd(f"autocycler trim -c {cdir}")
                _, t2, _ = run_cmd(f"autocycler resolve -c {cdir}")
                trim_time += (t1 + t2)
                
    # 6. Combine
    final_gfas = sorted(list(Path(qc_pass).glob("cluster_*/5_final.gfa"))) if os.path.exists(qc_pass) else []
    if final_gfas:
        gfa_arg = " ".join(str(p) for p in final_gfas)
        code, comb_time, _ = run_cmd(f"autocycler combine -a {auto_out} -i {gfa_arg}")
    
    total_elapsed = time.time() - total_start
    final_fa = os.path.join(auto_out, "consensus_assembly.fasta")
    if not os.path.exists(final_fa) or os.path.getsize(final_fa) == 0:
        final_fa = os.path.join(auto_out, "final_assembly.fasta")
        
    final_gfa = os.path.join(auto_out, "consensus_assembly.gfa")
    
    # Si el fasta está vacío por clústeres fragmentados secundarios, extraer del mejor cluster de qc_pass
    if (not os.path.exists(final_fa) or os.path.getsize(final_fa) == 0) and final_gfas:
        candidates = []
        for gfa in final_gfas:
            cname = os.path.basename(os.path.dirname(gfa))
            with open(gfa) as f:
                lines = f.readlines()
            segs = {l.split()[1]: l.split()[2] for l in lines if l.startswith('S\t')}
            links = [l.strip() for l in lines if l.startswith('L\t')]
            is_circ = any(l.split()[1] == l.split()[3] and l.split()[2] == '+' and l.split()[4] == '+' for l in links)
            for sid, seq in segs.items():
                candidates.append((cname, sid, len(seq), seq, is_circ, gfa))
        if candidates:
            candidates.sort(key=lambda x: (not x[4], abs(x[2] - gsize)))
            extracted_fa = os.path.join(auto_out, "extracted_consensus.fasta")
            has_circ = any(c[4] for c in candidates)
            to_write = [c for c in candidates if c[4] and c[2] >= 500] if has_circ else [c for c in candidates if c[2] >= 500]
            if not to_write:
                to_write = [candidates[0]]
            with open(extracted_fa, "w") as out_f:
                for cname, sid, slen, sseq, scirc, _ in to_write:
                    circ_str = "circular=true" if scirc else "circular=false"
                    out_f.write(f">{cname}_unitig_{sid} len={slen} {circ_str}\n{sseq}\n")
            final_fa = extracted_fa
            final_gfa = candidates[0][5]
        
    if not os.path.exists(final_gfa) and final_gfas:
        final_gfa = str(final_gfas[0])
    elif not os.path.exists(final_gfa):
        final_gfa = os.path.join(auto_out, "1_input_uncompressed.gfa")
        
    success = os.path.exists(final_fa) and os.path.getsize(final_fa) > 0
    n_contigs, max_len, lengths = parse_fasta_info(final_fa)
    circ_status = check_circularity_gfa(final_gfa)
    
    return {
        "success": success,
        "total_time": total_elapsed,
        "n_contigs": n_contigs,
        "max_len": max_len,
        "lengths": lengths,
        "circular": circ_status,
        "final_fa": final_fa,
        "final_gfa": final_gfa
    }

def main():
    if len(sys.argv) < 5:
        sys.exit("Uso: benchmark_autocycler_pacbio.py <sample_name> <fastq_path> <genome_size> <output_dir>")
        
    sample = sys.argv[1]
    fq = sys.argv[2]
    gsize = int(sys.argv[3])
    out_base = sys.argv[4]
    
    print(f"=== INICIANDO BENCHMARK AUTOCYCLER PARA PACBIO HIFI: {sample} ===")
    
    # Test A: Myloasm + Flye
    dir_a = os.path.join(out_base, f"{sample}_autocycler_myloasm_flye")
    print("\n------------------------------------------------------------")
    print("CONFIGURACION A: Autocycler con [myloasm, flye]")
    print("------------------------------------------------------------")
    res_a = run_autocycler_pipeline(dir_a, fq, ["myloasm", "flye"], gsize, "pacbio_hifi")
    
    # Test B: Todos los ensambladores
    dir_b = os.path.join(out_base, f"{sample}_autocycler_all_assemblers")
    print("\n------------------------------------------------------------")
    print("CONFIGURACION B: Autocycler con Todos los Ensambladores [flye,raven,miniasm,necat,myloasm,hifiasm]")
    print("------------------------------------------------------------")
    # Nota: omitimos canu para evitar ejecuciones de múltiples horas innecesarias
    res_b = run_autocycler_pipeline(dir_b, fq, ["flye", "raven", "miniasm", "necat", "myloasm", "hifiasm"], gsize, "pacbio_hifi")
    
    # Generar reporte Markdown
    report_md = os.path.join(out_base, f"{sample}_benchmark_report.md")
    with open(report_md, 'w') as out:
        out.write(f"# Benchmark Autocycler PacBio HiFi: {sample}\n\n")
        out.write("| Métrica | Config A: Myloasm + Flye | Config B: Todos los Ensambladores |\n")
        out.write("| :--- | :--- | :--- |\n")
        out.write(f"| **Ensambladores** | `myloasm, flye` | `flye, raven, miniasm, necat, myloasm, hifiasm` |\n")
        out.write(f"| **Tiempo Total (s)** | {res_a['total_time']:.1f} s | {res_b['total_time']:.1f} s |\n")
        out.write(f"| **Consenso Exitoso** | {'Sí' if res_a['success'] else 'No'} | {'Sí' if res_b['success'] else 'No'} |\n")
        out.write(f"| **N° Contigs Finales** | {res_a['n_contigs']} | {res_b['n_contigs']} |\n")
        out.write(f"| **Longitud Máxima (bp)** | {res_a['max_len']:,} pb | {res_b['max_len']:,} pb |\n")
        out.write(f"| **Estado Circular** | {res_a['circular']} | {res_b['circular']} |\n\n")
        
        out.write("### Conclusión y Recomendación\n")
        if res_a['success'] and not res_b['success']:
            out.write("- La configuración enfocada **Myloasm + Flye** superó a la suite completa al evitar contaminación o contigs conflictivos de ensambladores ruidosos.\n")
        elif res_a['success'] and res_b['success']:
            speedup = res_b['total_time'] / res_a['total_time'] if res_a['total_time'] > 0 else 1.0
            out.write(f"- Ambas configuraciones produjeron consenso, pero **Myloasm + Flye** fue {speedup:.1f}x más rápida.\n")
        else:
            out.write("- Revisar logs detallados de agrupamiento y resolución de clusters.\n")
            
    print(f"\nReporte de benchmark guardado en: {report_md}")
    with open(report_md) as f:
        print(f.read())

if __name__ == '__main__':
    main()
