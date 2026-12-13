// =============================================================================
// modules/local/filter_assembly.nf
// Filtrado inteligente de ensambles (multipartito-aware: unipartito vs minicírculos)
// Genera FASTA y GFA filtrados conteniendo únicamente las moléculas mitocondriales
// =============================================================================

process DIAMOND_ALIGN_ASSEMBLY {
    tag "${meta.id}"
    label 'diamond'
    container "${params.sif_dir}/diamond.sif"
    
    input:
        tuple val(meta), path(fasta), path(db)
        
    output:
        tuple val(meta), path("assembly_mt_hits.tsv"), emit: diamond_tsv
        
    script:
    def gencode = params.diamond_query_gencode ?: params.genetic_code
    """
    if [ -s "${fasta}" ]; then
        # --long-reads (--range-culling -F 15) y -k 0 evitan que un solo gen (ej. COX1) consuma todos los hits del contig
        diamond blastx \
            -p ${task.cpus} \
            -d "${db}" \
            -q "${fasta}" \
            -o assembly_mt_hits.tsv \
            -f 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
            -k 0 \
            --long-reads \
            --query-gencode ${gencode} \
            --evalue 1e-4 \
            --unal 0
    else
        touch assembly_mt_hits.tsv
    fi
    """

    stub:
    """
    touch assembly_mt_hits.tsv
    """
}

process FILTER_ASSEMBLY {
    tag "${meta.id}"
    label 'matplotlib'
    container "${params.sif_dir}/matplotlib.sif"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}/filtered_assembly", mode: 'copy'
    
    input:
        tuple val(meta), path(fasta), path(gfa), path(paf), path(diamond_tsv), path(diamond_counts_tsv)
        
    output:
        tuple val(meta), path("filtered_assembly.fasta"), path("filtered_assembly.gfa"), emit: assembly
        tuple val(meta), path("assembly_filtering_report.tsv"), emit: report_tsv
        tuple val(meta), path("assembly_topology.json"), emit: topology_json
        
    script:
    def target_len = meta.genome_size ? meta.genome_size : 15000
    """
    counts_arg=""
    if [ -f "${diamond_counts_tsv}" ] && [ -s "${diamond_counts_tsv}" ]; then
        counts_arg="--diamond-read-counts ${diamond_counts_tsv}"
    fi

    python3 ${projectDir}/bin/filter_assembly_contigs.py \
        --fasta "${fasta}" \
        --gfa "${gfa}" \
        --paf "${paf}" \
        --diamond-tsv "${diamond_tsv}" \
        \$counts_arg \
        --target-len ${target_len} \
        --min-circle-len ${params.min_circle_len} \
        --min-genes-linear ${params.min_genes_linear} \
        --mode ${params.assembly_filter_mode} \
        --out-fasta "filtered_assembly.fasta" \
        --out-gfa "filtered_assembly.gfa" \
        --out-tsv "assembly_filtering_report.tsv" \
        --out-json "assembly_topology.json"
    """

    stub:
    """
    touch filtered_assembly.fasta
    touch filtered_assembly.gfa
    echo -e "contig_id\tlength\tis_circular\tcircularity_evidence\tcoverage\tpcg_count\tavg_pident\tscore\tpcg_genes\tdecision\treason" > assembly_filtering_report.tsv
    echo '{"topology": "unipartite_circular", "circular": true, "circular_contigs": 1, "total_contigs": 1}' > assembly_topology.json
    """
}
