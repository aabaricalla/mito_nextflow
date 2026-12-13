// =============================================================================
// modules/local/depth.nf
// Mapeo de lecturas contra el ensamble final y cálculo de cobertura y profundidad
// =============================================================================

def get_depth_minimap_preset(meta) {
    def platform = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def read_type = meta.read_type ? meta.read_type.toLowerCase() : ""
    
    if (platform == "ONT") {
        return "-ax map-ont"
    } else if (platform == "PACBIO") {
        if (read_type in ["pacbio-raw", "clr"]) {
            return "-ax map-pb"
        }
        return "-ax map-hifi"
    }
    return "-ax map-ont"
}

process MAP_ORIGINAL_TO_ASSEMBLY {
    tag "${meta.id}"
    
    input:
        tuple val(meta), path(assembly), path(reads)
        
    output:
        tuple val(meta), path(assembly), path("${meta.id}_to_assembly.sam"), emit: sam_tuple
        
    script:
    def preset = get_depth_minimap_preset(meta)
    """
    if [ -s "${assembly}" ]; then
        # Map reads to assembled mitogenome with SAM output format (-a) and mapped hits only (--sam-hit-only)
        minimap2 -t ${task.cpus} --sam-hit-only ${preset} "${assembly}" "${reads}" > "${meta.id}_to_assembly.sam"
    else
        touch "${meta.id}_to_assembly.sam"
    fi
    """

    stub:
    """
    touch "${meta.id}_to_assembly.sam"
    """
}

process SAM_TO_SORTED_BAM_ASSEMBLY {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/depth", mode: 'copy'
    
    input:
        tuple val(meta), path(assembly), path(sam)
        
    output:
        tuple val(meta), path(assembly), path("${meta.id}_to_assembly.bam"), path("${meta.id}_to_assembly.bam.bai"), emit: bam_tuple
        
    script:
    """
    if [ -s "${sam}" ]; then
        samtools sort -@ ${task.cpus} -o "${meta.id}_to_assembly.bam" "${sam}"
        samtools index -@ ${task.cpus} "${meta.id}_to_assembly.bam"
    else
        touch "${meta.id}_to_assembly.bam" "${meta.id}_to_assembly.bam.bai"
    fi
    """

    stub:
    """
    touch "${meta.id}_to_assembly.bam" "${meta.id}_to_assembly.bam.bai"
    """
}

process CALCULATE_DEPTH {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(assembly), path(bam), path(bai)
        
    output:
        tuple val(meta), path("${meta.id}_depth.tsv"), emit: depth
        
    script:
    def mapq_filter = (params.depth_min_mapq != null && params.depth_min_mapq.toString().toInteger() > 0) ? "-Q ${params.depth_min_mapq}" : ""
    """
    if [ -s "${bam}" ]; then
        samtools depth -aa ${mapq_filter} -o "${meta.id}_depth.tsv" "${bam}"
        max_d=\$(awk '{if(\$3>max) max=\$3} END {print max+0}' "${meta.id}_depth.tsv")
        if [ "\$max_d" -eq 0 ]; then
            mapped_reads=\$(samtools view -c -F 4 "${bam}" 2>/dev/null || echo 0)
            if [ "\$mapped_reads" -gt 20 ]; then
                echo "[DEPTH] Detectadas \$mapped_reads lecturas mapeadas con MAPQ=0. Recalculando profundidad con -Q 0."
                samtools depth -aa -Q 0 -o "${meta.id}_depth.tsv" "${bam}"
            fi
        fi
    else
        touch "${meta.id}_depth.tsv"
    fi
    """

    stub:
    """
    echo -e "contig_1\t1\t50" > "${meta.id}_depth.tsv"
    """
}

process COUNT_MAPPED_READS {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/depth", mode: 'copy'
    
    input:
        tuple val(meta), path(assembly), path(bam), path(bai)
        
    output:
        tuple val(meta), path("${meta.id}_mapped_reads.txt"), emit: count
        
    script:
    """
    if [ -s "${bam}" ]; then
        # Nativo en samtools.sif (sin depender de python3); -F 2308 descarta unmapped (0x4), secondary (0x100) y supplementary (0x800)
        samtools view -F 2308 "${bam}" | awk '{if(\$10!="*") print length(\$10)}' | sort -nr > mapped_lens.tmp
        awk '
            { lens[NR]=\$1; tot+=\$1 }
            END {
                if (NR == 0) {
                    print "mapped_reads\t0";
                    print "mapped_reads_n50\t0";
                } else {
                    half = tot / 2.0;
                    cum = 0; n50 = 0;
                    for (i=1; i<=NR; i++) {
                        cum += lens[i];
                        if (cum >= half) { n50 = lens[i]; break; }
                    }
                    print "mapped_reads\t" NR;
                    print "mapped_reads_n50\t" n50;
                }
            }
        ' mapped_lens.tmp > "${meta.id}_mapped_reads.txt"
        rm -f mapped_lens.tmp
    else
        echo -e "mapped_reads\\t0\\nmapped_reads_n50\\t0" > "${meta.id}_mapped_reads.txt"
    fi
    """

    stub:
    """
    echo -e "mapped_reads\\t100\\nmapped_reads_n50\\t5000" > "${meta.id}_mapped_reads.txt"
    """
}

process CALCULATE_ASSEMBLY_STATS {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(fasta), path(depth), path(initial_stats_tsv), path(mapped_reads)
        
    output:
        tuple val(meta), path("${meta.id}_assembly_stats.tsv"), emit: stats
        
    script:
    """
    python3 ${projectDir}/bin/calculate_assembly_stats.py \
        "${fasta}" \
        "${depth}" \
        "${meta.id}_assembly_stats.tsv" \
        "${initial_stats_tsv}" \
        "${mapped_reads}"
    """

    stub:
    """
    echo -e "molecule_id\\tlength\\taverage_depth\\tmapped_reads\\tmapped_reads_n50\\ttotal_reads\\tmapping_rate (%)" > "${meta.id}_assembly_stats.tsv"
    echo -e "${meta.id}\\t15000\\t50.0\\t100\\t5000\\t1000\\t10.00" >> "${meta.id}_assembly_stats.tsv"
    """
}
