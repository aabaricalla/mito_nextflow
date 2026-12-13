# Full Pipeline Workflow — `mito_nextflow` v1.1.0 (English)

> For the extended technical reference (per-stage sub-diagrams and complete process/container/parameter matrix), see [WORKFLOW.md](WORKFLOW.md).

## Complete Pipeline DAG (`main.nf` v1.1.0)

```mermaid
flowchart TD
    %% =========================================================================
    %% STAGE 1: GATED PREFLIGHT, INGESTION & INITIAL QC
    %% =========================================================================
    subgraph Stage1 ["Stage 1: Gated Preflight, Ingestion & Initial QC"]
        direction TB
        INPUT[("samples.tsv\n(species, clade, SRA/fastq, host, reference)")]
        CHECK_SIFS["CHECK_SIFS\n(verifies/downloads 18 SIFs & RefSeq235;\nskipped under -profile docker)"]
        VALIDATE["VALIDATE_INPUTS\n(validates TSV, unique IDs, DBs & RefSeq235)"]
        BRANCH_FQ{"Atomic .branch:\nlocal FASTQ exists?"}
        REUSE_FQ["Direct reuse of\nlocal FASTQ"]
        DL_ENA["DOWNLOAD_ENA\n(enadownloader, maxForks=2)"]
        DL_SRA["DOWNLOAD_SRA\n(fasterq-dump, maxForks=2)"]
        ALL_READS(["ch_all_reads"])
        STATS_INIT["READ_STATS_INITIAL\n(reused if present)"]
        NANOPLOT["RUN_NANOPLOT\n(optional: enable_nanoplot=true)"]

        INPUT --> CHECK_SIFS --> VALIDATE --> BRANCH_FQ
        BRANCH_FQ -- "Yes" --> REUSE_FQ --> ALL_READS
        BRANCH_FQ -- "No (via ENA)" --> DL_ENA --> ALL_READS
        DL_ENA -- "fallback" --> DL_SRA
        BRANCH_FQ -- "No (direct SRA)" --> DL_SRA --> ALL_READS
        ALL_READS --> STATS_INIT
        ALL_READS -. "conditional" .-> NANOPLOT
    end

    %% =========================================================================
    %% STAGE 2: MITOCHONDRIAL CAPTURE (DIAMOND BLASTX)
    %% =========================================================================
    subgraph Stage2 ["Stage 2: Mitochondrial Read Capture (DIAMOND BLASTX)"]
        direction TB
        DIAMOND["DIAMOND_BLASTX\n(--long-reads, gzip -cdf, gencode=5)"]
        FILT_DIA["FILTER_DIAMOND\n(filter_diamond.py + convert_to_fastq.py Q40)"]
        ANALYZE_DIA["ANALYZE_DIAMOND_HITS\n(pident Boxplot, UpSet & PCG/read counts)"]
        STATS_FILT["READ_STATS_FILTERED"]
        COMP_STATS["COMPARE_READ_STATS\n(pre vs post filtering)"]

        ALL_READS --> DIAMOND
        DIAMOND --> FILT_DIA
        DIAMOND --> ANALYZE_DIA
        FILT_DIA --> STATS_FILT
        STATS_INIT --> COMP_STATS
        STATS_FILT --> COMP_STATS
    end

    %% =========================================================================
    %% STAGE 3: DE NOVO ASSEMBLY & TOPOLOGICAL FILTERING
    %% =========================================================================
    subgraph Stage3 ["Stage 3: De Novo Assembly & Topological Filtering"]
        direction TB
        SEL_ASM{"params.assembler"}
        AUTOCYCLER["FIRST_ASSEMBLY_AUTOCYCLER (default)\n(4 empirical suites, no NECAT,\ndynamic depth partitioning=25x)"]
        HIFIASM["FIRST_ASSEMBLY_HIFIASM\n(-l 0)"]
        FLYE["FIRST_ASSEMBLY_FLYE\n(N90 overlap clamped 1-10 kb)"]
        RAW_ASM(["ch_raw_assembly\n(FASTA + GFA)"])
        SELF_MM2["MINIMAP2_SELF_ALIGNMENT\n(-P -N 50)"]
        DIA_ASM["DIAMOND_ALIGN_ASSEMBLY\n(--long-reads -k 0)"]
        FILT_ASM["FILTER_ASSEMBLY\n(unipartite vs multipartite,\nassembly_topology.json)"]
        BANDAGE["RUN_BANDAGE_INFO\n(filtered_assembly/bandage_info.txt)"]
        CIRC_AUDIT["CIRCULARIZE_ASSEMBLY\n(audit side-branch)"]
        DL_REF["DOWNLOAD_REFERENCE_MITOGENOME\n(parallel: Clades 1-5 + Clade C KX017524.1)"]

        FILT_DIA --> SEL_ASM
        SEL_ASM -- "autocycler" --> AUTOCYCLER --> RAW_ASM
        DIAMOND -. "outfmt6" .-> AUTOCYCLER
        SEL_ASM -- "hifiasm" --> HIFIASM --> RAW_ASM
        SEL_ASM -- "flye" --> FLYE --> RAW_ASM
        RAW_ASM --> SELF_MM2
        RAW_ASM --> DIA_ASM
        SELF_MM2 --> FILT_ASM
        DIA_ASM --> FILT_ASM
        ANALYZE_DIA -. "pcg_counts" .-> FILT_ASM
        FILT_ASM --> BANDAGE
        SELF_MM2 --> CIRC_AUDIT
        VALIDATE -. "parallel" .-> DL_REF
    end

    %% =========================================================================
    %% STAGE 4: POLISHING, PRELIM ANNOTATION & BAM CURATION
    %% =========================================================================
    subgraph Stage4 ["Stage 4: Polishing, Prelim Annotation & BAM Homopolymer Curation"]
        direction TB
        POL_CHK{"params.polishing?"}
        MEDAKA["MEDAKA_POLISH\n(cascade HAC -> SUP)"]
        POL_ASM(["ch_polished_assembly"])
        ANN_CHK{"params.annotator"}
        MITOS_PRE["ANNOTATE_ASSEMBLY\n(MITOS2 RefSeq235, parallel multi-contig)"]
        MF_PRE["ANNOTATE_MITOFINDER\n(multi-contig, intronless)"]
        PRIM_ANN["Primary annotation\n(params.rotation_annotator)"]
        HP_CHK{"correct_homopolymers?"}
        MAP_DRAFT["MAP_DRAFT_TO_ASSEMBLY"]
        BAM_DRAFT["SAM_TO_SORTED_BAM_DRAFT"]
        CURATE["CORRECT_HOMOPOLYMER_FRAMESHIFTS\n(real BAM pileup --min-indel-frac,\nmultipartite, minus-strand RC, VCFv4.2)"]
        CNT_CHK{"count > 0?"}
        REANN_M["ANNOTATE_CURATED_ASSEMBLY (MITOS2)"]
        REANN_MF["ANNOTATE_MITOFINDER_CURATED"]
        FINAL_ANN(["Synchronized Final Annotation"])

        FILT_ASM --> POL_CHK
        POL_CHK -- "true" --> MEDAKA --> POL_ASM
        ALL_READS -. "reads" .-> MEDAKA
        POL_CHK -- "false" --> POL_ASM
        POL_ASM --> ANN_CHK
        ANN_CHK -- "mitos / both" --> MITOS_PRE --> PRIM_ANN
        ANN_CHK -- "mitofinder / both" --> MF_PRE --> PRIM_ANN
        DL_REF -. "ref.gb" .-> MF_PRE
        PRIM_ANN --> HP_CHK
        HP_CHK -- "true" --> MAP_DRAFT --> BAM_DRAFT --> CURATE --> CNT_CHK
        POL_ASM -. "draft" .-> MAP_DRAFT
        ALL_READS -. "reads" .-> MAP_DRAFT
        CNT_CHK -- "Yes" --> REANN_M --> FINAL_ANN
        CNT_CHK -- "Yes (if MF enabled)" --> REANN_MF --> FINAL_ANN
        DL_REF -. "ref.gb" .-> REANN_MF
        CNT_CHK -- "No" --> FINAL_ANN
        HP_CHK -- "false" --> FINAL_ANN
    end

    %% =========================================================================
    %% STAGE 5: trnF ROTATION, DUAL COMPARISON & SYNTENY
    %% =========================================================================
    subgraph Stage5 ["Stage 5: Oriented Rotation (trnF), Dual Comparison & Synteny"]
        direction TB
        ROTATE["ROTATE_ASSEMBLY\n(default: trnF / tRNA-Phe;\nunipartite rotates to trnF;\nmultipartite rotates target contig only)"]
        COMP_ANN["COMPARE_ANNOTATIONS\n(MITOS2 vs MitoFinder vs RefSeq)"]
        GENE_ORD["CHECK_GENE_ORDER\n(synteny starting at trnF)"]

        FINAL_ANN --> ROTATE
        FINAL_ANN --> COMP_ANN
        DL_REF -. "ref.gb" .-> COMP_ANN
        ROTATE --> GENE_ORD
    end

    %% =========================================================================
    %% STAGE 6: DEPTH, VISUALIZATION, COMPARATIVE GENOMICS, HOST & REPORT
    %% =========================================================================
    subgraph Stage6 ["Stage 6: Depth Profiling, Visualization, Comparative Genomics & Report"]
        direction TB
        MAP_ORIG["MAP_ORIGINAL_TO_ASSEMBLY"]
        BAM_ORIG["SAM_TO_SORTED_BAM_ASSEMBLY"]
        DEPTH["CALCULATE_DEPTH\n(-Q 10, fallback -Q 0)"]
        COUNT_R["COUNT_MAPPED_READS\n(samtools view -F 2308)"]
        ASM_STATS["CALCULATE_ASSEMBLY_STATS"]
        GBDRAW["GBDRAW_PLOT\n(3x PNG + SVG)"]
        REF_MM2["COMPARE_ASSEMBLY_TO_REFERENCE\n(minimap2 --MD)"]
        REF_PARSE["PARSE_REFERENCE_COMPARISON"]
        DNADIFF["COMPARE_ASSEMBLY_DNADIFF\n(MUMmer4)"]
        NUCDIFF["COMPARE_ASSEMBLY_NUCDIFF\n(SVs)"]
        HOST_DIAG["DOWNLOAD_HOST_MITOGENOME ->\nMAP_TO_HOST -> HOST_SAM_TO_BAM\n(optional diagnostic if host != '')"]
        REPORT["GENERATE_FINAL_REPORT\n(consolidated TXT & PDF)"]

        ROTATE --> MAP_ORIG --> BAM_ORIG
        ALL_READS -. "reads" .-> MAP_ORIG
        BAM_ORIG --> DEPTH
        BAM_ORIG --> COUNT_R
        DEPTH --> ASM_STATS
        COUNT_R --> ASM_STATS
        STATS_INIT -. "init_tsv" .-> ASM_STATS
        ROTATE --> GBDRAW
        DEPTH --> GBDRAW
        ROTATE --> REF_MM2 --> REF_PARSE
        DL_REF --> REF_MM2
        ROTATE --> DNADIFF
        ROTATE --> NUCDIFF
        DL_REF --> DNADIFF
        DL_REF --> NUCDIFF
        FILT_DIA -. "optional" .-> HOST_DIAG

        ASM_STATS --> REPORT
        GENE_ORD --> REPORT
        REF_PARSE --> REPORT
        GBDRAW --> REPORT
        DEPTH --> REPORT
        FILT_ASM -. "topology_json" .-> REPORT
        COMP_STATS -. "filt_comp" .-> REPORT
        CURATE -. "hp_tsv" .-> REPORT
        COMP_ANN -. "comparison_tsv" .-> REPORT
        ROTATE -. "rotation_json" .-> REPORT
    end
```

## Visual Stage Maps (`nf-metro`)

| Scope | English | Spanish |
| :--- | :--- | :--- |
| **Full Pipeline (Stages 1–6)** | [mito_metro_global_en.svg](docs/images/mito_metro_global_en.svg) · [Source `.mmd`](docs/images/mito_metro_global_en.mmd) | [mito_metro_global.svg](docs/images/mito_metro_global.svg) · [Fuente `.mmd`](docs/images/mito_metro_global.mmd) |
| **Stages 1 & 2 (Preflight, QC & DIAMOND)** | [mito_metro_stage_1_2_en.svg](docs/images/mito_metro_stage_1_2_en.svg) | [mito_metro_etapa_1_2.svg](docs/images/mito_metro_etapa_1_2.svg) |
| **Stages 3 & 4 (Assembly, Filter, Polish & Curation)** | [mito_metro_stage_3_4_en.svg](docs/images/mito_metro_stage_3_4_en.svg) | [mito_metro_etapa_3_4.svg](docs/images/mito_metro_etapa_3_4.svg) |
| **Stages 5 & 6 (`trnF` Rotation, Depth & Report)** | [mito_metro_stage_5_6_en.svg](docs/images/mito_metro_stage_5_6_en.svg) | [mito_metro_etapa_5_6.svg](docs/images/mito_metro_etapa_5_6.svg) |
| **Poster Architecture (SVG)** | [pipeline_flowchart_en.svg](scripts/poster_assets/pipeline_flowchart_en.svg) | [pipeline_flowchart_es.svg](scripts/poster_assets/pipeline_flowchart_es.svg) |