// =============================================================================
// modules/local/assemble_autocycler.nf
// Ensamblaje consenso con Autocycler, suites empíricas purgadas y particionado dinámico
// =============================================================================

def get_flye_read_flag(meta) {
    def platform = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_type = meta.read_type ? meta.read_type.toLowerCase() : ""
    
    if (platform == "ONT") {
        return (read_type == "nano-raw" || read_type == "r9") ? "--nano-raw" : "--nano-hq"
    } else if (platform == "PACBIO") {
        return (read_type in ["pacbio-raw", "clr"]) ? "--pacbio-raw" : "--pacbio-hifi"
    }
    return "--nano-hq"
}

def get_autocycler_read_type(meta) {
    def platform = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_type = meta.read_type ? meta.read_type.toLowerCase() : ""
    
    if (platform == "ONT") {
        return (read_type == "nano-raw" || read_type == "r9") ? "ont_r9" : "ont_r10"
    } else if (platform == "PACBIO") {
        return (read_type in ["pacbio-raw", "clr"]) ? "pacbio_clr" : "pacbio_hifi"
    }
    return "ont_r10"
}

def get_autocycler_assemblers(meta, params) {
    if (params.autocycler_assemblers && params.autocycler_assemblers.toString().trim() != "") {
        return params.autocycler_assemblers
    }
    def platform = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_type = meta.read_type ? meta.read_type.toLowerCase() : ""
    
    if (platform == "PACBIO") {
        if (read_type in ["pacbio-raw", "clr"]) {
            return params.autocycler_assemblers_pacbio_raw ?: "flye,raven,canu,redbean"
        } else {
            return params.autocycler_assemblers_pacbio_hifi ?: "myloasm,flye,miniasm,raven"
        }
    } else if (platform == "ONT") {
        if (read_type in ["nano-raw", "r9"]) {
            return params.autocycler_assemblers_ont_raw ?: "miniasm,raven,canu"
        } else {
            return params.autocycler_assemblers_ont_hq ?: "miniasm,hifiasm,flye,redbean"
        }
    }
    return "myloasm,flye,miniasm,raven"
}

process FIRST_ASSEMBLY_AUTOCYCLER {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/first_assembly", mode: 'copy'
    
    input:
        tuple val(meta), path(fastq), path(diamond_outfmt6)
        
    output:
        tuple val(meta), path("autocycler_assembly.fasta"), path("autocycler_assembly_graph.gfa"), emit: assembly
        
    script:
    def genome_size = meta.genome_size ? meta.genome_size : 15000
    def platform    = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_flag   = get_flye_read_flag(meta)
    def autocycler_read_type = get_autocycler_read_type(meta)
    def selected_assemblers = get_autocycler_assemblers(meta, params)
    def target_subsample_depth = params.autocycler_subsample_depth ?: 25
    def min_subset_reads = params.autocycler_min_reads_subset ?: 15
    """
    cat << 'EOF' > calculate_effective_depth.py
import gzip, os, sys

target_gsize = int(sys.argv[1]) if int(sys.argv[1]) > 0 else 14000
fastq_file = sys.argv[2]
outfmt6_file = sys.argv[3] if len(sys.argv) > 3 else ""

PCGS = {'ATP6', 'ATP8', 'COX1', 'COX2', 'COX3', 'CYTB', 'ND1', 'ND2', 'ND3', 'ND4', 'ND4L', 'ND5', 'ND6'}
ALIASES = {
    'CO1': 'COX1', 'CO2': 'COX2', 'CO3': 'COX3',
    'COI': 'COX1', 'COII': 'COX2', 'COIII': 'COX3',
    'COB': 'CYTB', 'AT6': 'ATP6', 'AT8': 'ATP8',
    'NAD1': 'ND1', 'NAD2': 'ND2', 'NAD3': 'ND3',
    'NAD4': 'ND4', 'NAD4L': 'ND4L', 'NAD5': 'ND5', 'NAD6': 'ND6'
}

read_pcgs = {}
if outfmt6_file and os.path.exists(outfmt6_file) and os.path.getsize(outfmt6_file) > 0:
    with open(outfmt6_file) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 2: continue
            rid = parts[0]
            raw_gene = parts[1].split('_')[0].upper().replace('-', '')
            gene = ALIASES.get(raw_gene, raw_gene)
            if gene in PCGS:
                if rid not in read_pcgs:
                    read_pcgs[rid] = set()
                read_pcgs[rid].add(gene)

multi_gene_rids = {rid for rid, genes in read_pcgs.items() if len(genes) >= 2}

total_reads = 0
total_bases = 0
multi_gene_bases = 0

open_fn = gzip.open if fastq_file.endswith('.gz') else open
with open_fn(fastq_file, 'rt') as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip()
        f.readline()
        f.readline()
        total_reads += 1
        slen = len(s)
        total_bases += slen
        rid = h.strip().split()[0][1:]
        if rid in multi_gene_rids:
            multi_gene_bases += slen

effective_bases = multi_gene_bases if multi_gene_bases > 0 else total_bases
effective_depth = effective_bases / target_gsize
total_depth = total_bases / target_gsize

target_sub_depth = float(sys.argv[4]) if len(sys.argv) > 4 and float(sys.argv[4]) > 0 else 25.0
if effective_depth < target_sub_depth:
    subsamples = 0
else:
    subsamples = max(2, min(8, int(effective_depth / target_sub_depth)))

with open('effective_depth_info.txt', 'w') as out:
    out.write(f"export TOTAL_READS={total_reads}\\n")
    out.write(f"export MULTI_GENE_READS={len(multi_gene_rids)}\\n")
    out.write(f"export TOTAL_BASES={total_bases}\\n")
    out.write(f"export MULTI_GENE_BASES={multi_gene_bases}\\n")
    out.write(f"export TOTAL_DEPTH={total_depth:.1f}\\n")
    out.write(f"export EFFECTIVE_DEPTH={effective_depth:.1f}\\n")
    out.write(f"export CALC_SUBSAMPLES={subsamples}\\n")
EOF
    python3 calculate_effective_depth.py "${genome_size}" "${fastq}" "${diamond_outfmt6}" "${target_subsample_depth}"
    source effective_depth_info.txt
    
    echo "[AUTOCYCLER] Lecturas totales: \$TOTAL_READS | Lecturas multi-gen: \$MULTI_GENE_READS"
    echo "[AUTOCYCLER] Bases totales: \$TOTAL_BASES pb | Bases multi-gen: \$MULTI_GENE_BASES pb"
    echo "[AUTOCYCLER] Profundidad total: \${TOTAL_DEPTH}x | Profundidad efectiva (multi-gen): \${EFFECTIVE_DEPTH}x"
    echo "[AUTOCYCLER] Suite seleccionada: ${selected_assemblers} | Read type: ${autocycler_read_type}"
    
    if [ "\$TOTAL_READS" -lt 5 ]; then
        echo "ADVERTENCIA: Insuficientes lecturas (<5) para Autocycler."
        touch autocycler_assembly.fasta autocycler_assembly_graph.gfa
    else
        target_gsize=${genome_size}
        if [ "\$target_gsize" -le 0 ]; then target_gsize=15000; fi
        
        calc_subsamples=\$CALC_SUBSAMPLES
        min_subset_depth=${target_subsample_depth}
        
        # Guarda contra inanición de particiones por baja cantidad de lecturas
        reads_per_sub=\$(awk -v r="\$TOTAL_READS" -v c="\$calc_subsamples" 'BEGIN { print (c > 0 ? int(r / c) : 0) }')
        if [ "\$calc_subsamples" -ge 2 ] && [ "\$reads_per_sub" -lt "${min_subset_reads}" ]; then
            echo "[AUTOCYCLER] Lecturas por partición (\$reads_per_sub) inferiores al umbral seguro (${min_subset_reads})."
            safe_sub=\$(awk -v r="\$TOTAL_READS" -v m="${min_subset_reads}" 'BEGIN { print int(r / m) }')
            if [ "\$safe_sub" -ge 2 ]; then
                echo "[AUTOCYCLER] Ajustando a \$safe_sub particiones de al menos ${min_subset_reads} lecturas."
                calc_subsamples=\$safe_sub
            else
                echo "[AUTOCYCLER] Profundidad/lecturas insuficientes para particionar con seguridad. Omitiendo particionado para no diluir cobertura."
                calc_subsamples=0
            fi
        fi
        
        if [ "\$calc_subsamples" -lt 2 ]; then
            echo "[AUTOCYCLER] Cobertura efectiva (<25x) o lecturas insuficientes para particionar. Bypass directo a ensamble sobre 100% de lecturas."
            run_autocycler=false
        else
            echo "[AUTOCYCLER] Submuestreo adaptativo configurado: \${calc_subsamples} particiones con objetivo de \${min_subset_depth}x cada una."
            run_autocycler=true
        fi
        
        if [ "\$run_autocycler" = true ]; then
            mkdir -p subsampled_reads assemblies autocycler_out
            
            # 1. Subsample
            autocycler subsample \
                -c \${calc_subsamples} \
                -d \${min_subset_depth} \
                --reads ${fastq} \
                --out_dir subsampled_reads \
                --genome_size \${target_gsize} || true
                
            # 2. Ensambles con helpers
            for sample_file in subsampled_reads/sample_*.fastq; do
                if [ -f "\$sample_file" ]; then
                    sample_name=\$(basename "\$sample_file" .fastq)
                    for asm in ${selected_assemblers.replace(',', ' ')}; do
                        echo "Ejecutando helper \$asm sobre \$sample_name..."
                        autocycler helper "\$asm" \
                            --reads "\$sample_file" \
                            --out_prefix "assemblies/\${asm}_\${sample_name}" \
                            --threads ${task.cpus} \
                            --genome_size \${target_gsize} \
                            --read_type ${autocycler_read_type} || true
                    done
                fi
            done
            
            # 3. Compress
            if [ "\$(ls assemblies/*.fasta 2>/dev/null | wc -l)" -gt 0 ]; then
                autocycler compress \
                    -i assemblies \
                    -a autocycler_out \
                    --max_contigs ${params.autocycler_max_contigs} || true
            fi
            
            # 4. Cluster
            if [ -f "autocycler_out/input_assemblies.gfa" ] || [ -f "autocycler_out/1_input_uncompressed.gfa" ]; then
                if [ -f "autocycler_out/input_assemblies.gfa" ]; then
                    cp autocycler_out/input_assemblies.gfa autocycler_assembly_graph.gfa
                else
                    cp autocycler_out/1_input_uncompressed.gfa autocycler_assembly_graph.gfa
                fi
                autocycler cluster \
                    -a autocycler_out \
                    --max_contigs ${params.autocycler_max_contigs} || true
            else
                touch autocycler_assembly_graph.gfa
            fi
            
            # 5. Trim & Resolve
            if [ -d "autocycler_out/clustering/qc_pass" ]; then
                for cluster_dir in autocycler_out/clustering/qc_pass/cluster_*; do
                    if [ -d "\$cluster_dir" ]; then
                        autocycler trim -c "\$cluster_dir" || true
                        autocycler resolve -c "\$cluster_dir" || true
                    fi
                done
            fi
            
            # 6. Combine
            gfa_list=\$(ls autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa 2>/dev/null | tr '\n' ' ' || echo "")
            if [ -n "\$gfa_list" ]; then
                autocycler combine -a autocycler_out -i \$gfa_list || true
            fi
            
            if [ -s "autocycler_out/consensus_assembly.fasta" ]; then
                echo "[AUTOCYCLER] Consenso generado exitosamente por Autocycler."
                cp autocycler_out/consensus_assembly.fasta autocycler_assembly.fasta
                if [ -s "autocycler_out/consensus_assembly.gfa" ]; then
                    cp autocycler_out/consensus_assembly.gfa autocycler_assembly_graph.gfa
                fi
            elif [ -s "autocycler_out/final_assembly.fasta" ]; then
                echo "[AUTOCYCLER] Consenso generado exitosamente por Autocycler."
                cp autocycler_out/final_assembly.fasta autocycler_assembly.fasta
                if [ -s "autocycler_out/final_assembly.gfa" ]; then
                    cp autocycler_out/final_assembly.gfa autocycler_assembly_graph.gfa
                fi
            elif [ -d "autocycler_out/clustering/qc_pass" ] && [ "\$(ls autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa 2>/dev/null | wc -l)" -gt 0 ]; then
                echo "[AUTOCYCLER] Extrayendo contigos resueltos de qc_pass..."
                python3 -c "
import glob, os
clusters = sorted(glob.glob('autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa'))
candidates = []
for gfa in clusters:
    cname = os.path.basename(os.path.dirname(gfa))
    with open(gfa) as f:
        lines = [l.rstrip('\\n') for l in f]
    segs = {}
    seg_tags = {}
    circ_segs = set()
    seg_links = []
    for l in lines:
        p = l.split('\\t')
        if p[0] == 'S' and len(p) >= 3:
            segs[p[1]] = p[2]
            seg_tags[p[1]] = p[3:]
        elif p[0] == 'L' and len(p) >= 5:
            seg_links.append(p)
            if p[1] == p[3] and p[2] == p[4]:
                circ_segs.add(p[1])
    for sid, seq in segs.items():
        candidates.append((cname, sid, len(seq), seq, sid in circ_segs, seg_tags.get(sid, []), seg_links))

if candidates:
    candidates.sort(key=lambda x: (not x[4], abs(x[2] - \${target_gsize})))
    has_circ = any(c[4] for c in candidates)
    to_write = [c for c in candidates if c[4] and c[2] >= 500] if has_circ else [c for c in candidates if c[2] >= 500]
    if not to_write:
        to_write = [candidates[0]]
    with open('autocycler_assembly.fasta', 'w') as out_f, open('autocycler_assembly_graph.gfa', 'w') as out_g:
        out_g.write('H\\tVN:Z:1.0\\n')
        for cname, sid, slen, sseq, scirc, stags, slinks in to_write:
            new_id = f'{cname}_unitig_{sid}'
            circ_str = 'circular=true' if scirc else 'circular=false'
            out_f.write(f'>{new_id} len={slen} {circ_str}\\n{sseq}\\n')
            tag_part = ('\\t' + '\\t'.join(stags)) if stags else ''
            out_g.write(f'S\\t{new_id}\\t{sseq}{tag_part}\\n')
            if scirc:
                out_g.write(f'L\\t{new_id}\\t+\\t{new_id}\\t+\\t0M\\n')
    print(f'[AUTOCYCLER] Extraído exitosamente {len(to_write)} contig(s) resueltos desde qc_pass')
" || true
            fi
        fi
        
        # ── Fallback Universal Especializado sobre 100% de lecturas ──
        if [ ! -s "autocycler_assembly.fasta" ]; then
            echo "[AUTOCYCLER] Ensamblado por particiones no produjo consenso o fue omitido (<25x)."
            echo "[FALLBACK] Ejecutando ensamble de respaldo sobre 100% de lecturas con suite: ${selected_assemblers}..."
            mkdir -p fallback_assemblies fallback_autocycler_out
            
            for asm in ${selected_assemblers.replace(',', ' ')}; do
                echo "[FALLBACK] Ensamblando con \$asm sobre 100% de lecturas..."
                autocycler helper "\$asm" \
                    --reads "${fastq}" \
                    --out_prefix "fallback_assemblies/\${asm}_all" \
                    --threads ${task.cpus} \
                    --genome_size \${target_gsize} \
                    --read_type ${autocycler_read_type} || true
            done
            
            # Combinar ensambles en Autocycler consensus sobre 100% de lecturas
            if [ "\$(ls fallback_assemblies/*.fasta 2>/dev/null | wc -l)" -gt 0 ]; then
                autocycler compress \
                    -i fallback_assemblies \
                    -a fallback_autocycler_out \
                    --max_contigs ${params.autocycler_max_contigs} || true
                    
                if [ -f "fallback_autocycler_out/input_assemblies.gfa" ] || [ -f "fallback_autocycler_out/1_input_uncompressed.gfa" ]; then
                    autocycler cluster \
                        -a fallback_autocycler_out \
                        --max_contigs ${params.autocycler_max_contigs} || true
                        
                    if [ -d "fallback_autocycler_out/clustering/qc_pass" ]; then
                        for cdir in fallback_autocycler_out/clustering/qc_pass/cluster_*; do
                            if [ -d "\$cdir" ]; then
                                autocycler trim -c "\$cdir" || true
                                autocycler resolve -c "\$cdir" || true
                            fi
                        done
                        fallback_gfas=\$(ls fallback_autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa 2>/dev/null | tr '\n' ' ' || echo "")
                        if [ -n "\$fallback_gfas" ]; then
                            autocycler combine -a fallback_autocycler_out -i \$fallback_gfas || true
                        fi
                    fi
                fi
            fi
            
            if [ -s "fallback_autocycler_out/consensus_assembly.fasta" ]; then
                echo "[FALLBACK] Autocycler consenso sobre 100% de lecturas completado exitosamente."
                cp fallback_autocycler_out/consensus_assembly.fasta autocycler_assembly.fasta
                if [ -s "fallback_autocycler_out/consensus_assembly.gfa" ]; then
                    cp fallback_autocycler_out/consensus_assembly.gfa autocycler_assembly_graph.gfa
                fi
            elif [ -s "fallback_autocycler_out/final_assembly.fasta" ]; then
                echo "[FALLBACK] Autocycler consenso sobre 100% de lecturas completado exitosamente."
                cp fallback_autocycler_out/final_assembly.fasta autocycler_assembly.fasta
                if [ -s "fallback_autocycler_out/final_assembly.gfa" ]; then
                    cp fallback_autocycler_out/final_assembly.gfa autocycler_assembly_graph.gfa
                elif [ -f "fallback_autocycler_out/clustering/qc_pass/cluster_001/5_final.gfa" ]; then
                    cp fallback_autocycler_out/clustering/qc_pass/cluster_001/5_final.gfa autocycler_assembly_graph.gfa
                elif [ -f "fallback_autocycler_out/input_assemblies.gfa" ]; then
                    cp fallback_autocycler_out/input_assemblies.gfa autocycler_assembly_graph.gfa
                elif [ -f "fallback_autocycler_out/1_input_uncompressed.gfa" ]; then
                    cp fallback_autocycler_out/1_input_uncompressed.gfa autocycler_assembly_graph.gfa
                fi
            elif [ -d "fallback_autocycler_out/clustering/qc_pass" ] && [ "\$(ls fallback_autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa 2>/dev/null | wc -l)" -gt 0 ]; then
                echo "[FALLBACK] Extrayendo contigos resueltos de fallback qc_pass..."
                python3 -c "
import glob, os
clusters = sorted(glob.glob('fallback_autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa'))
candidates = []
for gfa in clusters:
    cname = os.path.basename(os.path.dirname(gfa))
    with open(gfa) as f:
        lines = [l.rstrip('\\n') for l in f]
    segs = {}
    seg_tags = {}
    circ_segs = set()
    for l in lines:
        p = l.split('\\t')
        if p[0] == 'S' and len(p) >= 3:
            segs[p[1]] = p[2]
            seg_tags[p[1]] = p[3:]
        elif p[0] == 'L' and len(p) >= 5 and p[1] == p[3] and p[2] == p[4]:
            circ_segs.add(p[1])
    for sid, seq in segs.items():
        candidates.append((cname, sid, len(seq), seq, sid in circ_segs, seg_tags.get(sid, [])))

if candidates:
    candidates.sort(key=lambda x: (not x[4], abs(x[2] - \${target_gsize})))
    has_circ = any(c[4] for c in candidates)
    to_write = [c for c in candidates if c[4] and c[2] >= 500] if has_circ else [c for c in candidates if c[2] >= 500]
    if not to_write:
        to_write = [candidates[0]]
    with open('autocycler_assembly.fasta', 'w') as out_f, open('autocycler_assembly_graph.gfa', 'w') as out_g:
        out_g.write('H\\tVN:Z:1.0\\n')
        for cname, sid, slen, sseq, scirc, stags in to_write:
            new_id = f'{cname}_unitig_{sid}'
            circ_str = 'circular=true' if scirc else 'circular=false'
            out_f.write(f'>{new_id} len={slen} {circ_str}\\n{sseq}\\n')
            tag_part = ('\\t' + '\\t'.join(stags)) if stags else ''
            out_g.write(f'S\\t{new_id}\\t{sseq}{tag_part}\\n')
            if scirc:
                out_g.write(f'L\\t{new_id}\\t+\\t{new_id}\\t+\\t0M\\n')
    print(f'[FALLBACK] Extraído exitosamente {len(to_write)} contigos resueltos desde fallback qc_pass')
" || true
            else
                echo "[FALLBACK] Seleccionando mejor ensamble individual generado en fallback..."
                python3 -c "
import glob, os, shutil
fas = sorted(glob.glob('fallback_assemblies/*.fasta'))
candidates = []
for fa in fas:
    tool = os.path.basename(fa).replace('_all.fasta', '')
    gfa = fa.replace('.fasta', '.gfa')
    circ_segs = set()
    if os.path.exists(gfa):
        with open(gfa) as f:
            for line in f:
                if line.startswith('L\\t'):
                    p = line.strip().split('\\t')
                    if len(p) >= 5 and p[1] == p[3] and p[2] == p[4]:
                        circ_segs.add(p[1])
    with open(fa) as f:
        seqs = {}
        cid = None
        for line in f:
            if line.startswith('>'):
                cid = line.strip().split()[0][1:]
                seqs[cid] = []
            elif cid:
                seqs[cid].append(line.strip())
    for cid, s_list in seqs.items():
        s = ''.join(s_list)
        if len(s) >= 500:
            candidates.append((tool, cid, len(s), s, cid in circ_segs, fa, gfa))

if candidates:
    candidates.sort(key=lambda x: (not x[4], abs(x[2] - \${target_gsize})))
    best = candidates[0]
    shutil.copyfile(best[5], 'autocycler_assembly.fasta')
    if os.path.exists(best[6]):
        shutil.copyfile(best[6], 'autocycler_assembly_graph.gfa')
    else:
        open('autocycler_assembly_graph.gfa', 'w').close()
    print(f'[FALLBACK] Seleccionado ensamble {best[0]} ({best[2]} bp, circular={best[4]})')
" || true
            fi
            
            # Respaldo Flye independiente (último recurso si ningún helper pudo ensamblar)
            if [ ! -s "autocycler_assembly.fasta" ]; then
                echo "[FALLBACK] Intentando respaldo de último recurso con Flye..."
                if [ -f "${projectDir}/bin/get_n50_overlap.py" ]; then
                    overlap=\$(python3 ${projectDir}/bin/get_n50_overlap.py ${fastq} 1000 0.90)
                else
                    overlap=1000
                fi
                flye ${read_flag} ${fastq} \
                    -o flye_fallback \
                    -t ${task.cpus} \
                    -m \${overlap} \
                    --genome-size \${target_gsize} \
                    --meta 2>&1 || true
                
                if [ -s "flye_fallback/assembly.fasta" ]; then
                    cp flye_fallback/assembly.fasta autocycler_assembly.fasta
                    cp flye_fallback/assembly_graph.gfa autocycler_assembly_graph.gfa
                    echo "[FALLBACK] Flye generó ensamble exitosamente."
                fi
            fi
            
            if [ ! -s "autocycler_assembly.fasta" ]; then
                echo "ADVERTENCIA: Ningún ensamblador de la suite pudo producir contigos."
                touch autocycler_assembly.fasta
            fi
            if [ ! -s "autocycler_assembly_graph.gfa" ]; then
                touch autocycler_assembly_graph.gfa
            fi
        fi
    fi
    """

    stub:
    """
    touch autocycler_assembly.fasta
    touch autocycler_assembly_graph.gfa
    """
}
