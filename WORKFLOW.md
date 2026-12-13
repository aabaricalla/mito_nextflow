# Flujo de Trabajo Técnico — `mito_nextflow` v1.1.0

Documento canónico de arquitectura, dependencias de procesos y reglas biológicas del pipeline Nextflow DSL2 **`mito_nextflow` v1.1.0** (compatible con Nextflow `>=24.04.0` y `25.10.3+`).

> **Artículo base y alcance**: Basado en Macchiaroli, N., Baricalla, A. A., Fernandez-Shanahan, T., Ingravidi, M. L., Sananez, I., Arce, L. F., Franchini, G., & Kamenetzky, L. (2026), *Genome skimming reveals a multipartite mitochondrial genome in the parasitic nematode Dioctophyme renale*, **BMC Genomics** ([`10.1186/s12864-026-13332-3`](https://link.springer.com/article/10.1186/s12864-026-13332-3)). Testeado en genomas mitocondriales de nematodos y diseñado para metazoos en general (otros grupos de metazoos o eucariotas serán evaluados en futuras revisiones; la lógica para plástidos de plantas debería ser similar, aunque aún no ha sido testeada).
>
> **Bases de datos de referencia (`Metazoa_RefSeq235` + DIAMOND v2.1.25)**: Zenodo [`10.5281/zenodo.25141159`](https://doi.org/10.5281/zenodo.25141159) · Documentación de construcción: [docs/MITOS2_REFSEQ235_DB.md](docs/MITOS2_REFSEQ235_DB.md).

---

## 1. Vista Panorámica del Pipeline Completo

### Mapa de Tránsito (`nf-metro` — Proceso Completo)

![Red de Tránsito Global de mito_nextflow v1.1.0](docs/images/mito_metro_global.svg)

> Fuente `nf-metro`: [mito_metro_global.mmd](docs/images/mito_metro_global.mmd) · Versión en inglés: [mito_metro_global_en.svg](docs/images/mito_metro_global_en.svg) · Diagrama de póster (SVG): [pipeline_flowchart_es.svg](scripts/poster_assets/pipeline_flowchart_es.svg)

### Diagrama de Flujo Global (DAG `main.nf` v1.1.0)

```mermaid
flowchart TD
    %% ── ETAPA 1: PREFLIGHT, INGESTA Y QC ──
    subgraph E1 ["Etapa 1: Preflight Gateado, Ingesta y QC Inicial"]
        direction TB
        S0["samples.tsv & params"] --> CS["CHECK_SIFS\n(omitido en -profile docker)"]
        CS --> VI["VALIDATE_INPUTS\n(RefSeq235, Clado 2, IDs únicos)"]
        VI --> BR{"branch: FASTQ local?"}
        BR -- "Sí (reuso atómico)" --> RL["Lecturas locales"]
        BR -- "No + proyectoSRA" --> ENA["DOWNLOAD_ENA\n(maxForks=2)"]
        ENA -- "fallback" --> SRA["DOWNLOAD_SRA\n(maxForks=2)"]
        BR -- "Sin enadownloader" --> SRA
        RL --> READS["ch_all_reads"]
        ENA --> READS
        SRA --> READS
        READS --> RSI["READ_STATS_INITIAL\n(reuso si existe)"]
        READS -. "enable_nanoplot=true" .-> NP["RUN_NANOPLOT"]
    end

    %% ── ETAPA 2: CAPTURA MITOCONDRIAL ──
    subgraph E2 ["Etapa 2: Captura Mitocondrial (DIAMOND)"]
        direction TB
        READS --> DB["DIAMOND_BLASTX\n(--long-reads, gencode=5)"]
        DB --> FD["FILTER_DIAMOND\n(filter_diamond.py + Q40)"]
        DB --> ADH["ANALYZE_DIAMOND_HITS\n(Boxplot, UpSet, PCG/read)"]
        FD --> RSF["READ_STATS_FILTERED"]
        RSI --> CRS["COMPARE_READ_STATS"]
        RSF --> CRS
    end

    %% ── ETAPA 3: ENSAMBLE Y FILTRADO TOPOLÓGICO ──
    subgraph E3 ["Etapa 3: Ensamble De Novo y Filtrado Topológico"]
        direction TB
        FD --> ASM{"params.assembler"}
        ASM -- "autocycler (default)" --> AC["FIRST_ASSEMBLY_AUTOCYCLER\n(suites por tipo de dato)"]
        ASM -- "hifiasm" --> HF["FIRST_ASSEMBLY_HIFIASM\n(-l 0)"]
        ASM -- "flye" --> FL["FIRST_ASSEMBLY_FLYE\n(N90 overlap 1-10 kb)"]
        DB -. "outfmt6" .-> AC
        AC --> RAW["ch_raw_assembly"]
        HF --> RAW
        FL --> RAW
        RAW --> MSA["MINIMAP2_SELF_ALIGNMENT\n(-P -N 50)"]
        RAW --> DAA["DIAMOND_ALIGN_ASSEMBLY\n(--long-reads -k 0)"]
        MSA --> FA["FILTER_ASSEMBLY\n(Uni/Multipartito + topology.json)"]
        DAA --> FA
        ADH -. "counts" .-> FA
        FA --> BI["RUN_BANDAGE_INFO\n(filtered_assembly/)"]
        MSA --> CA["CIRCULARIZE_ASSEMBLY\n(auditoría)"]
        VI -. "paralelo" .-> DREF["DOWNLOAD_REFERENCE_MITOGENOME\n(Clados 1-5 + Clado C)"]
    end

    %% ── ETAPA 4: PULIDO, ANOTACIÓN PRELIMINAR Y CURACIÓN BAM ──
    subgraph E4 ["Etapa 4: Pulido, Anotación Preliminar y Curación BAM"]
        direction TB
        FA --> POL{"params.polishing"}
        POL -- "true (default)" --> MED["MEDAKA_POLISH\n(HAC -> SUP)"]
        READS -. "reads" .-> MED
        POL -- "false" --> SKIPP["Sin pulido"]
        MED --> P_ASM["ch_polished_assembly"]
        SKIPP --> P_ASM

        P_ASM --> ANN{"params.annotator"}
        ANN -- "mitos / both" --> MIT["ANNOTATE_ASSEMBLY\n(MITOS2 de novo multi-ref)"]
        ANN -- "mitofinder / both" --> MF["ANNOTATE_MITOFINDER\n(basado en referencia)"]
        DREF -. "ref.gb" .-> MF

        MIT --> PRIM["Anotación primaria\n(rotation_annotator)"]
        MF --> PRIM

        PRIM --> HP{"correct_homopolymers"}
        HP -- "true (default)" --> MD["MAP_DRAFT_TO_ASSEMBLY"]
        P_ASM -. "draft" .-> MD
        READS -. "reads" .-> MD
        MD --> BD["SAM_TO_SORTED_BAM_DRAFT"]
        BD --> CHF["CORRECT_HOMOPOLYMER_FRAMESHIFTS\n(pileup BAM + VCFv4.2)"]
        CHF --> CNT{"count > 0?"}
        CNT -- "Sí" --> REANN["ANNOTATE_CURATED_ASSEMBLY &\nANNOTATE_MITOFINDER_CURATED"]
        CNT -- "No" --> REUSE["Reusar anotación preliminar"]
        HP -- "false" --> REUSE
        REANN --> FINAL_ANN["ch_mitos_final / ch_mf_final"]
        REUSE --> FINAL_ANN
    end

    %% ── ETAPA 5: ROTACIÓN trnF, COMPARACIÓN DUAL Y SINTENIA ──
    subgraph E5 ["Etapa 5: Rotación trnF, Comparación Dual y Sintenia"]
        direction TB
        FINAL_ANN --> ROT["ROTATE_ASSEMBLY\n(trnF en unipartito;\nsolo contig objetivo en multipartito)"]
        FINAL_ANN --> CMP["COMPARE_ANNOTATIONS\n(MITOS2 vs MitoFinder vs RefSeq)"]
        DREF -. "ref.gb" .-> CMP
        ROT --> GO["CHECK_GENE_ORDER\n(sintenia desde trnF)"]
    end

    %% ── ETAPA 6: PROFUNDIDAD, VISUALIZACIÓN, COMPARACIÓN Y REPORTE ──
    subgraph E6 ["Etapa 6: Cobertura, Genómica Comparada, Hospedador y Reporte"]
        direction TB
        ROT --> MAPO["MAP_ORIGINAL_TO_ASSEMBLY"]
        READS -. "reads" .-> MAPO
        MAPO --> BAMO["SAM_TO_SORTED_BAM_ASSEMBLY"]
        BAMO --> DEP["CALCULATE_DEPTH\n(-Q 10, fallback -Q 0)"]
        BAMO --> CMR["COUNT_MAPPED_READS\n(samtools view -F 2308)"]
        DEP --> ASTAT["CALCULATE_ASSEMBLY_STATS"]
        CMR --> ASTAT
        RSI -. "init_tsv" .-> ASTAT
        ROT --> GBD["GBDRAW_PLOT\n(PNG 3x + SVG)"]
        DEP --> GBD

        ROT --> CREF["COMPARE_ASSEMBLY_TO_REFERENCE\n(minimap2 --MD)"]
        DREF --> CREF
        CREF --> PREF["PARSE_REFERENCE_COMPARISON"]
        ROT --> DNA["COMPARE_ASSEMBLY_DNADIFF"]
        ROT --> NUC["COMPARE_ASSEMBLY_NUCDIFF"]
        DREF --> DNA
        DREF --> NUC

        FD -. "si hospedador != ''" .-> HMAP["DOWNLOAD_HOST_MITOGENOME ->\nMAP_TO_HOST -> HOST_SAM_TO_BAM\n(diagnóstico)"]

        ASTAT --> REP["GENERATE_FINAL_REPORT\n(TXT & PDF consolidado)"]
        GO --> REP
        PREF --> REP
        GBD --> REP
        DEP --> REP
        FA -. "topology_json" .-> REP
        CRS -. "filt_comp" .-> REP
        CHF -. "hp_tsv" .-> REP
        CMP -. "comparison" .-> REP
        ROT -. "rotation_json" .-> REP
    end
```

---

## 2. Flujo Detallado por Etapas

### Recorrido 1 — Etapas 1 y 2: Preflight Gateado, Ingesta, QC y Captura Mitocondrial

![Recorrido 1: Etapas 1 y 2](docs/images/mito_metro_etapa_1_2.svg)

> Fuente `nf-metro`: [mito_metro_etapa_1_2.mmd](docs/images/mito_metro_etapa_1_2.mmd) · Inglés: [mito_metro_stage_1_2_en.svg](docs/images/mito_metro_stage_1_2_en.svg)

```mermaid
flowchart LR
    A["samples.tsv"] --> B["CHECK_SIFS\n(skip en docker)"]
    B --> C["VALIDATE_INPUTS\n(IDs únicos, DBs, RefSeq235)"]
    C --> D["ch_parsed_samples\n(gateado)"]
    D --> E{"FASTQ local?"}
    E -- "Sí" --> H["ch_all_reads"]
    E -- "No (ENA)" --> F["DOWNLOAD_ENA"]
    F -- "fallback" --> G["DOWNLOAD_SRA"]
    E -- "No (SRA)" --> G
    F --> H
    G --> H
    H --> I["READ_STATS_INITIAL"]
    H -. "opcional" .-> J["RUN_NANOPLOT"]
    H --> K["DIAMOND_BLASTX\n(--long-reads, gencode 5)"]
    K --> L["FILTER_DIAMOND\n(Q40 FASTQ)"]
    K --> M["ANALYZE_DIAMOND_HITS\n(Boxplot + UpSet + PCG/read)"]
    L --> N["READ_STATS_FILTERED"]
    I --> O["COMPARE_READ_STATS"]
    N --> O
```

- **Gateo estricto de preflight**: ninguna muestra inicia descargas ni procesamiento hasta que `CHECK_SIFS` (verificación/descarga de `.sif` y base `Metazoa_RefSeq235`, omitido en `-profile docker`) y `VALIDATE_INPUTS` finalicen con éxito.
- **Resolución de base proteica DIAMOND**: 1) columna `base_datos_proteica` en `samples.tsv`; 2) `resources/databases/clado_X_pcgs.dmnd` según `clado` (con fallback automático de Clado 2 a pan-Nematoda); 3) `resources/databases/nematoda_all_clades_pcgs.dmnd`; 4) `params.protein_db`.
- **Normalización Q40**: `FILTER_DIAMOND` extrae lecturas con hits válidos (`diamond_min_pident = 30`, `diamond_min_length = 30`) y aplica `convert_to_fastq.py` para normalizar calidades Phred=0 a Q40 cuando es requerido por ensambladores.

---

### Recorrido 2 — Etapas 3 y 4: Ensamble De Novo, Filtrado Topológico, Pulido y Curación BAM

![Recorrido 2: Etapas 3 y 4](docs/images/mito_metro_etapa_3_4.svg)

> Fuente `nf-metro`: [mito_metro_etapa_3_4.mmd](docs/images/mito_metro_etapa_3_4.mmd) · Inglés: [mito_metro_stage_3_4_en.svg](docs/images/mito_metro_stage_3_4_en.svg)

```mermaid
flowchart LR
    R["mt_reads.fq.gz"] --> A1["FIRST_ASSEMBLY_AUTOCYCLER\n(suites por tipo de dato)"]
    R --> A2["FIRST_ASSEMBLY_HIFIASM (-l 0)"]
    R --> A3["FIRST_ASSEMBLY_FLYE (N90)"]
    A1 --> RAW["ch_raw_assembly"]
    A2 --> RAW
    A3 --> RAW
    RAW --> MS["MINIMAP2_SELF_ALIGNMENT"]
    RAW --> DA["DIAMOND_ALIGN_ASSEMBLY"]
    MS --> FA["FILTER_ASSEMBLY\n(Uni/Multipartito + topology.json)"]
    DA --> FA
    FA --> BG["RUN_BANDAGE_INFO"]
    MS --> CI["CIRCULARIZE_ASSEMBLY (auditoría)"]
    FA --> MP["MEDAKA_POLISH (opcional)"]
    MP --> AN1["ANNOTATE_ASSEMBLY (MITOS2)"]
    MP --> AN2["ANNOTATE_MITOFINDER"]
    AN1 --> MD["MAP_DRAFT -> BAM_DRAFT"]
    AN2 --> MD
    MD --> CH["CORRECT_HOMOPOLYMER_FRAMESHIFTS"]
    CH -- "count > 0" --> RE["Re-anotación sincronizada\n(MITOS2 / MitoFinder)"]
    CH -- "count == 0" --> KE["Reusar anotación preliminar"]
```

- **Ensambladores en Autocycler**: el contenedor incluye 12 ensambladores (`canu`, `flye`, `hifiasm`, `ilesta`, `lja`, `metamdbg`, `miniasm`, `myloasm`, `nextdenovo`, `plassembler`, `raven`, `redbean`) seleccionables vía `--autocycler_assemblers`. Con `params.autocycler_assemblers = null`, aplica automáticamente combinaciones testeadas para acortar tiempos de trabajo según plataforma y tipo de lectura:
  - PacBio HiFi: `myloasm,flye,miniasm,raven`
  - ONT HQ (Q20+/SUP): `miniasm,hifiasm,flye,redbean`
  - ONT raw: `miniasm,raven,canu`
  - PacBio raw: `flye,raven,canu,redbean`
- **Anotación dual complementaria**: **MITOS2** realiza anotación *de novo* basada en una base de datos de múltiples referencias (`Metazoa_RefSeq235`), mientras que **MitoFinder** realiza anotación basada en referencia (GenBank).
- **Orden real de filtrado topológico**: `MINIMAP2_SELF_ALIGNMENT` y `DIAMOND_ALIGN_ASSEMBLY` se ejecutan **antes** de `FILTER_ASSEMBLY`, permitiendo clasificar con precisión cromosomas circulares unipartitos vs minicírculos multipartitos y generar `assembly_topology.json`. `RUN_BANDAGE_INFO` inspecciona el grafo filtrado (`filtered_assembly/bandage_info.txt`).
- **Curación de homopolímeros guiada por BAM**: corre **después** del pulido y la anotación preliminar. Usa pileup BAM real (`--min-indel-frac`, `min_homopolymer_len = 3`, `min_read_depth = 5`), soporta genomas multipartitos y cadena negativa (base complementaria), y exporta VCFv4.2. Solo si `count > 0` dispara re-anotación (`ANNOTATE_CURATED_ASSEMBLY` y/o `ANNOTATE_MITOFINDER_CURATED`), garantizando 100% de coherencia entre anotadores.

---

### Recorrido 3 — Etapas 5 y 6: Rotación `trnF`, Comparación Dual, Profundidad, Genómica Comparada y Reporte

![Recorrido 3: Etapas 5 y 6](docs/images/mito_metro_etapa_5_6.svg)

> Fuente `nf-metro`: [mito_metro_etapa_5_6.mmd](docs/images/mito_metro_etapa_5_6.mmd) · Inglés: [mito_metro_stage_5_6_en.svg](docs/images/mito_metro_stage_5_6_en.svg)

```mermaid
flowchart LR
    IN["Anotación Final\n(Curada o Prelim)"] --> ROT["ROTATE_ASSEMBLY\n(trnF Uni / Obj Multi)"]
    IN --> CMP["COMPARE_ANNOTATIONS\n(MITOS2 vs MF vs RefSeq)"]
    ROT --> GO["CHECK_GENE_ORDER"]
    ROT --> M1["MAP_ORIGINAL_TO_ASSEMBLY"]
    M1 --> B1["SAM_TO_SORTED_BAM_ASSEMBLY"]
    B1 --> DP["CALCULATE_DEPTH (-Q 10)"]
    B1 --> CT["COUNT_MAPPED_READS (-F 2308)"]
    DP --> ST["CALCULATE_ASSEMBLY_STATS"]
    CT --> ST
    ROT --> GB["GBDRAW_PLOT (PNG/SVG)"]
    DP --> GB
    ROT --> RF["COMPARE_ASSEMBLY_TO_REFERENCE"]
    RF --> PR["PARSE_REFERENCE_COMPARISON"]
    ROT --> DN["COMPARE_ASSEMBLY_DNADIFF"]
    ROT --> ND["COMPARE_ASSEMBLY_NUCDIFF"]
    H0["Lecturas MT + hospedador"] -. "opcional" .-> HM["DOWNLOAD_HOST -> MAP_TO_HOST -> BAM"]
    ST --> RP["GENERATE_FINAL_REPORT\n(TXT & PDF)"]
    GO --> RP
    PR --> RP
    GB --> RP
    CMP --> RP
    ROT -. "rotation_json" .-> RP
```

- **Regla de rotación (`ROTATE_ASSEMBLY`)**:
  - Por defecto `params.rotation_gene = "trnF"` (**tRNA-Phe**).
  - En genomas **unipartitos**, reorienta y desplaza coordenadas (FASTA, BED, GFF3, GenBank) al inicio de `trnF` en hebra `+`.
  - En genomas **multipartitos**, rota **exclusivamente** el contig que contiene el gen objetivo (`trnF`) y **no rota el resto de contigs**, preservando íntegras todas sus coordenadas y anotaciones.
  - Emite `${meta.id}_rotation_info.json` y `${meta.id}_peptides.fasta`.
- **Profundidad y conteo rigurosos**: `CALCULATE_DEPTH` aplica `-Q 10` (configurable con `params.depth_min_mapq`, con fallback automático `-Q 0` si la cobertura filtrada fuera nula) y `COUNT_MAPPED_READS` cuenta lecturas primarias mapeadas con `samtools view -F 2308` (excluyendo no mapeadas `0x4`, secundarias `0x100` y suplementarias `0x800`).
- **Mapeo diagnóstico al hospedador**: cuando la columna `hospedador` está presente en `samples.tsv`, descarga su mitogenoma de referencia y mapea las lecturas mitocondriales filtradas en `host_mapping/` para auditar posible contaminación cruzada (no sustrae lecturas antes del ensamblaje).

---

## 3. Matriz Completa de Procesos (`main.nf` v1.1.0)

| Etapa | Proceso | Módulo (`modules/local/`) | Contenedor | Condición / Notas clave |
| :---: | :--- | :--- | :--- | :--- |
| 1 | `CHECK_SIFS` | `check_sifs.nf` | Host (local) | Omitido si `use_docker_images=true` |
| 1 | `VALIDATE_INPUTS` | `validate_inputs.nf` | `matplotlib` | Gatea todo el DAG; valida IDs y RefSeq235 |
| 1 | `DOWNLOAD_ENA` | `download_ena.nf` | `enadownloader` | `maxForks=2`, reintento 3x, fallback a SRA |
| 1 | `DOWNLOAD_SRA` | `download_sra.nf` | `sra_tools` | `maxForks=2`, reintento 3x (`fasterq-dump`) |
| 1 | `READ_STATS_INITIAL` | `read_stats.nf` | `matplotlib` | Se reutiliza si ya existe en `outdir` |
| 1 | `RUN_NANOPLOT` | `read_stats.nf` | `nanoplot` | Solo si `enable_nanoplot=true` |
| 2 | `DIAMOND_BLASTX` | `diamond.nf` | `diamond` | `--long-reads`, `gzip -cdf`, `genetic_code=5` |
| 2 | `FILTER_DIAMOND` | `diamond.nf` | `matplotlib` | Filtra hits + `convert_to_fastq.py` (Q40) |
| 2 | `ANALYZE_DIAMOND_HITS` | `diamond_analysis.nf` | `matplotlib` | Boxplot, UpSet y conteo PCGs por lectura |
| 2 | `READ_STATS_FILTERED` | `read_stats.nf` | `matplotlib` | QC post-enriquecimiento mitocondrial |
| 2 | `COMPARE_READ_STATS` | `read_stats.nf` | `matplotlib` | Comparativa pre vs post filtrado |
| 3 | `FIRST_ASSEMBLY_AUTOCYCLER` | `assemble_autocycler.nf` | `autocycler` | Default; suites por tipo de dato; `depth=25` |
| 3 | `FIRST_ASSEMBLY_HIFIASM` | `assemble_hifiasm.nf` | `hifiasm` | Si `assembler="hifiasm"` (`-l 0`) |
| 3 | `FIRST_ASSEMBLY_FLYE` | `assemble_flye.nf` | `flye` | Si `assembler="flye"` (N90 `[1000,10000]`) |
| 3 | `MINIMAP2_SELF_ALIGNMENT` | `circularize.nf` | `minimap2` | Auto-alineamiento `-P -N 50` (PAF) |
| 3 | `DIAMOND_ALIGN_ASSEMBLY` | `filter_assembly.nf` | `diamond` | Genes mitocondriales en contigs (`-k 0`) |
| 3 | `FILTER_ASSEMBLY` | `filter_assembly.nf` | `matplotlib` | Clasificación uni/multipartito + JSON |
| 3 | `RUN_BANDAGE_INFO` | `bandage.nf` | `bandage` | Publica en `filtered_assembly/` |
| 3 | `CIRCULARIZE_ASSEMBLY` | `circularize.nf` | `matplotlib` | Rama de auditoría de circularización |
| 3 | `DOWNLOAD_REFERENCE_MITOGENOME` | `reference_compare.nf` | `matplotlib` | Paralelo; Clados 1–5 + **Clado C** (`KX017524.1`) |
| 4 | `MEDAKA_POLISH` | `polishing.nf` | `medaka` | Si `polishing=true`; cascada HAC→SUP |
| 4 | `ANNOTATE_ASSEMBLY` | `mitos.nf` | `mitos` | MITOS2 *de novo* multi-referencia (`Metazoa_RefSeq235`) |
| 4 | `ANNOTATE_MITOFINDER` | `mitofinder.nf` | `mitohifi-ont` | MitoFinder basado en referencia (`annotator` en `['mitofinder','both']`) |
| 4 | `MAP_DRAFT_TO_ASSEMBLY` | `homopolymer_curation.nf` | `minimap2` | Si `correct_homopolymers=true` |
| 4 | `SAM_TO_SORTED_BAM_DRAFT` | `homopolymer_curation.nf` | `samtools` | BAM ordenado e indexado del borrador |
| 4 | `CORRECT_HOMOPOLYMER_FRAMESHIFTS` | `homopolymer_curation.nf` | `medaka` | Pileup BAM real (`pysam`), multipartito, VCFv4.2 |
| 4 | `ANNOTATE_CURATED_ASSEMBLY` | `homopolymer_curation.nf` | `mitos` | Re-anota MITOS2 si `count > 0` |
| 4 | `ANNOTATE_MITOFINDER_CURATED` | `mitofinder.nf` | `mitohifi-ont` | Re-anota MitoFinder si `count > 0` |
| 5 | `ROTATE_ASSEMBLY` | `rotate_and_shift.nf` | `mitos` | `trnF` unipartito; solo contig objetivo multi |
| 5 | `COMPARE_ANNOTATIONS` | `annotation_compare.nf` | `matplotlib` | MITOS2 vs MitoFinder vs RefSeq |
| 5 | `CHECK_GENE_ORDER` | `gene_order.nf` | `matplotlib` | Sintenia relativa a `params.rotation_gene` |
| 6 | `MAP_ORIGINAL_TO_ASSEMBLY` | `depth.nf` | `minimap2` | Mapeo final contra ensamble rotado |
| 6 | `SAM_TO_SORTED_BAM_ASSEMBLY` | `depth.nf` | `samtools` | BAM final ordenado e indexado |
| 6 | `CALCULATE_DEPTH` | `depth.nf` | `samtools` | Profundidad por base (`-Q 10`, fallback `-Q 0`) |
| 6 | `COUNT_MAPPED_READS` | `depth.nf` | `samtools` | Lecturas primarias (`samtools view -F 2308`) |
| 6 | `CALCULATE_ASSEMBLY_STATS` | `depth.nf` | `matplotlib` | Longitud, GC, cobertura media/mediana |
| 6 | `GBDRAW_PLOT` | `gbdraw.nf` | `gbdraw` | Mapa circular PNG (3x) y SVG |
| 6 | `COMPARE_ASSEMBLY_TO_REFERENCE` | `reference_compare.nf` | `minimap2` | Alineamiento `--MD` vs RefSeq |
| 6 | `PARSE_REFERENCE_COMPARISON` | `reference_compare.nf` | `matplotlib` | Identidad, cobertura y brechas vs RefSeq |
| 6 | `COMPARE_ASSEMBLY_DNADIFF` | `reference_compare.nf` | `mummer4` | Variantes SNP/indel MUMmer4 |
| 6 | `COMPARE_ASSEMBLY_NUCDIFF` | `reference_compare.nf` | `nucdiff` | Variantes estructurales (SVs) |
| 6 | `DOWNLOAD_HOST_MITOGENOME` | `host_mapping.nf` | `matplotlib` | Opcional si `hospedador` está definido |
| 6 | `MAP_TO_HOST` / `HOST_SAM_TO_BAM` | `host_mapping.nf` | `minimap2`/`samtools` | Diagnóstico de contaminación de hospedador |
| 6 | `GENERATE_FINAL_REPORT` | `report.nf` | `matplotlib` | Reporte ejecutivo TXT y PDF consolidado |
