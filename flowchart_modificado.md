# Flujo de Trabajo Completo — `mito_nextflow` v1.1.0 (Español)

> Para la referencia técnica ampliada (sub-diagramas por etapa y matriz completa de contenedores y parámetros), consulta [WORKFLOW.md](WORKFLOW.md).

## Diagrama Completo del Pipeline (`main.nf` v1.1.0)

```mermaid
flowchart TD
    %% =========================================================================
    %% ETAPA 1: PREFLIGHT GATEADO, INGESTA Y CONTROL DE CALIDAD INICIAL
    %% =========================================================================
    subgraph Stage1 ["Etapa 1: Preflight Gateado, Ingesta y QC Inicial"]
        direction TB
        INPUT[("samples.tsv\n(especie, clado, SRA/fastq, hospedador, referencia)")]
        CHECK_SIFS["CHECK_SIFS\n(verifica/descarga 18 SIFs y RefSeq235;\nomitido en -profile docker)"]
        VALIDATE["VALIDATE_INPUTS\n(valida TSV, IDs únicos, DBs y RefSeq235)"]
        BRANCH_FQ{"Evaluación atómica\n(.branch): FASTQ local?"}
        REUSE_FQ["Reutilización directa\nde FASTQ local"]
        DL_ENA["DOWNLOAD_ENA\n(enadownloader, maxForks=2)"]
        DL_SRA["DOWNLOAD_SRA\n(fasterq-dump, maxForks=2)"]
        ALL_READS(["ch_all_reads"])
        STATS_INIT["READ_STATS_INITIAL\n(reuso si ya existe)"]
        NANOPLOT["RUN_NANOPLOT\n(opcional: enable_nanoplot=true)"]

        INPUT --> CHECK_SIFS --> VALIDATE --> BRANCH_FQ
        BRANCH_FQ -- "Sí" --> REUSE_FQ --> ALL_READS
        BRANCH_FQ -- "No (vía ENA)" --> DL_ENA --> ALL_READS
        DL_ENA -- "fallback" --> DL_SRA
        BRANCH_FQ -- "No (directo SRA)" --> DL_SRA --> ALL_READS
        ALL_READS --> STATS_INIT
        ALL_READS -. "condicional" .-> NANOPLOT
    end

    %% =========================================================================
    %% ETAPA 2: CAPTURA MITOCONDRIAL CON DIAMOND
    %% =========================================================================
    subgraph Stage2 ["Etapa 2: Captura Mitocondrial (DIAMOND BLASTX)"]
        direction TB
        DIAMOND["DIAMOND_BLASTX\n(--long-reads, gzip -cdf, gencode=5)"]
        FILT_DIA["FILTER_DIAMOND\n(filter_diamond.py + convert_to_fastq.py Q40)"]
        ANALYZE_DIA["ANALYZE_DIAMOND_HITS\n(Boxplot pident, UpSet & conteo PCG/read)"]
        STATS_FILT["READ_STATS_FILTERED"]
        COMP_STATS["COMPARE_READ_STATS\n(pre vs post filtrado)"]

        ALL_READS --> DIAMOND
        DIAMOND --> FILT_DIA
        DIAMOND --> ANALYZE_DIA
        FILT_DIA --> STATS_FILT
        STATS_INIT --> COMP_STATS
        STATS_FILT --> COMP_STATS
    end

    %% =========================================================================
    %% ETAPA 3: ENSAMBLE DE NOVO Y FILTRADO TOPOLÓGICO
    %% =========================================================================
    subgraph Stage3 ["Etapa 3: Ensamble De Novo y Filtrado Topológico"]
        direction TB
        SEL_ASM{"params.assembler"}
        AUTOCYCLER["FIRST_ASSEMBLY_AUTOCYCLER (default)\n(suites recomendadas por tipo de dato,\nparticionado dinámico depth=25)"]
        HIFIASM["FIRST_ASSEMBLY_HIFIASM\n(-l 0)"]
        FLYE["FIRST_ASSEMBLY_FLYE\n(overlap N90 acotado 1-10 kb)"]
        RAW_ASM(["ch_raw_assembly\n(FASTA + GFA)"])
        SELF_MM2["MINIMAP2_SELF_ALIGNMENT\n(-P -N 50)"]
        DIA_ASM["DIAMOND_ALIGN_ASSEMBLY\n(--long-reads -k 0)"]
        FILT_ASM["FILTER_ASSEMBLY\n(unipartito vs multipartito,\nassembly_topology.json)"]
        BANDAGE["RUN_BANDAGE_INFO\n(filtered_assembly/bandage_info.txt)"]
        CIRC_AUDIT["CIRCULARIZE_ASSEMBLY\n(rama de auditoría)"]
        DL_REF["DOWNLOAD_REFERENCE_MITOGENOME\n(paralelo: Clados 1-5 + Clado C KX017524.1)"]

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
        VALIDATE -. "paralelo" .-> DL_REF
    end

    %% =========================================================================
    %% ETAPA 4: PULIDO, ANOTACIÓN PRELIMINAR Y CURACIÓN BAM
    %% =========================================================================
    subgraph Stage4 ["Etapa 4: Pulido, Anotación Preliminar y Curación de Homopolímeros"]
        direction TB
        POL_CHK{"params.polishing?"}
        MEDAKA["MEDAKA_POLISH\n(cascada HAC -> SUP)"]
        POL_ASM(["ch_polished_assembly"])
        ANN_CHK{"params.annotator"}
        MITOS_PRE["ANNOTATE_ASSEMBLY\n(MITOS2 RefSeq235, paralelo multi-contig)"]
        MF_PRE["ANNOTATE_MITOFINDER\n(multi-contig, sin intrones)"]
        PRIM_ANN["Selección primaria\n(params.rotation_annotator)"]
        HP_CHK{"correct_homopolymers?"}
        MAP_DRAFT["MAP_DRAFT_TO_ASSEMBLY"]
        BAM_DRAFT["SAM_TO_SORTED_BAM_DRAFT"]
        CURATE["CORRECT_HOMOPOLYMER_FRAMESHIFTS\n(pileup BAM --min-indel-frac,\nmultipartito, hebra -, VCFv4.2)"]
        CNT_CHK{"count > 0?"}
        REANN_M["ANNOTATE_CURATED_ASSEMBLY (MITOS2)"]
        REANN_MF["ANNOTATE_MITOFINDER_CURATED"]
        FINAL_ANN(["Anotación Final Sincronizada"])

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
        CNT_CHK -- "Sí" --> REANN_M --> FINAL_ANN
        CNT_CHK -- "Sí (si MF activo)" --> REANN_MF --> FINAL_ANN
        DL_REF -. "ref.gb" .-> REANN_MF
        CNT_CHK -- "No" --> FINAL_ANN
        HP_CHK -- "false" --> FINAL_ANN
    end

    %% =========================================================================
    %% ETAPA 5: ROTACIÓN trnF, COMPARACIÓN DUAL Y SINTENIA
    %% =========================================================================
    subgraph Stage5 ["Etapa 5: Rotación Orientada (trnF), Comparación Dual y Sintenia"]
        direction TB
        ROTATE["ROTATE_ASSEMBLY\n(default: trnF / tRNA-Phe;\nunipartito rota a trnF;\nmultipartito solo rota contig objetivo)"]
        COMP_ANN["COMPARE_ANNOTATIONS\n(MITOS2 vs MitoFinder vs RefSeq)"]
        GENE_ORD["CHECK_GENE_ORDER\n(sintenia desde trnF)"]

        FINAL_ANN --> ROTATE
        FINAL_ANN --> COMP_ANN
        DL_REF -. "ref.gb" .-> COMP_ANN
        ROTATE --> GENE_ORD
    end

    %% =========================================================================
    %% ETAPA 6: COBERTURA, VISUALIZACIÓN, COMPARACIÓN Y REPORTE
    %% =========================================================================
    subgraph Stage6 ["Etapa 6: Profundidad, Visualización, Genómica Comparada, Hospedador y Reporte"]
        direction TB
        MAP_ORIG["MAP_ORIGINAL_TO_ASSEMBLY"]
        BAM_ORIG["SAM_TO_SORTED_BAM_ASSEMBLY"]
        DEPTH["CALCULATE_DEPTH\n(-Q 10, fallback -Q 0)"]
        COUNT_R["COUNT_MAPPED_READS\n(samtools view -F 2308)"]
        ASM_STATS["CALCULATE_ASSEMBLY_STATS"]
        GBDRAW["GBDRAW_PLOT\n(PNG 3x + SVG)"]
        REF_MM2["COMPARE_ASSEMBLY_TO_REFERENCE\n(minimap2 --MD)"]
        REF_PARSE["PARSE_REFERENCE_COMPARISON"]
        DNADIFF["COMPARE_ASSEMBLY_DNADIFF\n(MUMmer4)"]
        NUCDIFF["COMPARE_ASSEMBLY_NUCDIFF\n(SVs)"]
        HOST_DIAG["DOWNLOAD_HOST_MITOGENOME ->\nMAP_TO_HOST -> HOST_SAM_TO_BAM\n(diagnóstico opcional si hospedador != '')"]
        REPORT["GENERATE_FINAL_REPORT\n(TXT y PDF consolidado)"]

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
        FILT_DIA -. "opcional" .-> HOST_DIAG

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

## Mapas Visuales por Etapas (`nf-metro`)

| Alcance | Español | Inglés |
| :--- | :--- | :--- |
| **Proceso completo (Etapas 1–6)** | [mito_metro_global.svg](docs/images/mito_metro_global.svg) · [Fuente `.mmd`](docs/images/mito_metro_global.mmd) | [mito_metro_global_en.svg](docs/images/mito_metro_global_en.svg) · [Source `.mmd`](docs/images/mito_metro_global_en.mmd) |
| **Etapas 1 y 2 (Preflight, QC y DIAMOND)** | [mito_metro_etapa_1_2.svg](docs/images/mito_metro_etapa_1_2.svg) | [mito_metro_stage_1_2_en.svg](docs/images/mito_metro_stage_1_2_en.svg) |
| **Etapas 3 y 4 (Ensamble, Filtro, Pulido y Curación)** | [mito_metro_etapa_3_4.svg](docs/images/mito_metro_etapa_3_4.svg) | [mito_metro_stage_3_4_en.svg](docs/images/mito_metro_stage_3_4_en.svg) |
| **Etapas 5 y 6 (Rotación `trnF`, Cobertura y Reporte)** | [mito_metro_etapa_5_6.svg](docs/images/mito_metro_etapa_5_6.svg) | [mito_metro_stage_5_6_en.svg](docs/images/mito_metro_stage_5_6_en.svg) |
| **Diagrama de Póster (SVG)** | [pipeline_flowchart_es.svg](scripts/poster_assets/pipeline_flowchart_es.svg) | [pipeline_flowchart_en.svg](scripts/poster_assets/pipeline_flowchart_en.svg) |
