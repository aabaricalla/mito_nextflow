# `mito_nextflow` — Pipeline Nextflow DSL2 para Ensamblaje y Anotación de Mitogenomas (`v1.1.0`)

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.0-23aa62.svg)](https://www.nextflow.io/)
[![Version](https://img.shields.io/badge/version-1.1.0-blue.svg)](nextflow.config)
[![Containers](https://img.shields.io/badge/containers-Singularity%20%7C%20Apptainer%20%7C%20Docker-orange.svg)](bin/download_sifs.sh)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25141159.svg)](https://doi.org/10.5281/zenodo.25141159)

> **Idioma / Language**: [Español](#español) · [English](#english) · **Flujo técnico**: [WORKFLOW.md](WORKFLOW.md) · **Bases de datos (`Metazoa_RefSeq235` + DIAMOND)**: [docs/MITOS2_REFSEQ235_DB.md](docs/MITOS2_REFSEQ235_DB.md) · **Desarrollo y tests**: [DEVELOPMENT_AND_TESTS.md](DEVELOPMENT_AND_TESTS.md)

---

<a id="español"></a>

## Español

### Índice

1. [Descripción General, Artículo Base y Alcance](#es-descripcion)
2. [Red de Tránsito y Diagramas del Pipeline](#es-diagramas)
3. [Requisitos, Instalación y Descarga Automática](#es-requisitos)
4. [Formato de la Tabla de Muestras (`config/samples.tsv`)](#es-muestras)
5. [Uso Rápido y Perfiles de Ejecución](#es-uso)
6. [Referencia Completa de Parámetros y Ensambladores en Autocycler](#es-parametros)
7. [Arquitectura del Repositorio y Entregables](#es-arquitectura)
8. [Notas Metodológicas y Control de Calidad](#es-metodologia)

<a id="es-descripcion"></a>
### 1. Descripción General

**`mito_nextflow` v1.1.0** es un pipeline modular en **Nextflow DSL2** para el ensamblaje *de novo*, curación, anotación funcional dual, análisis comparativo y generación de reportes consolidados de genomas mitocondriales (*mitogenomas*) a partir de lecturas largas (**Oxford Nanopore** y **PacBio HiFi/CLR**).

> **Artículo base y alcance taxonómico**:
> Este flujo de trabajo está basado en **Macchiaroli, N., Baricalla, A. A., Fernandez-Shanahan, T., Ingravidi, M. L., Sananez, I., Arce, L. F., Franchini, G., & Kamenetzky, L. (2026)**, *Genome skimming reveals a multipartite mitochondrial genome in the parasitic nematode Dioctophyme renale*, **BMC Genomics**, DOI: [`10.1186/s12864-026-13332-3`](https://link.springer.com/article/10.1186/s12864-026-13332-3).
> Ha sido **testeado extensivamente en genomas mitocondriales de nematodos** (unipartitos y multipartitos), pero está diseñado para funcionar en **metazoos** en general. Otros grupos de metazoos o eucariotas serán evaluados en futuras revisiones; la lógica para **plástidos de plantas** debería ser similar, aunque aún no ha sido testeada.

### Características Principales (`v1.1.0`)

1. **Ejecución automática, autocontenida y reanudable (`Nextflow DSL2`)**: preparado para ejecutarse de extremo a extremo de manera automática, descargando los programas (contenedores Singularity, Apptainer o Docker) y bases de datos sin requerir instalaciones manuales en el sistema operativo. Además, permite **reanudar una corrida exactamente desde el último paso completado** mediante `-resume` ante interrupciones o ajustes de parámetros.
2. **Validación previa y captura mitocondrial (`DIAMOND`)**: verifica automáticamente contenedores, bases y tabla de muestras antes de iniciar; luego enriquece las lecturas mitocondriales a partir de archivos locales o accesiones públicas de ENA/SRA y genera diagnósticos de calidad pre y post filtrado.
3. **Ensamblaje *de novo* consenso y detección de arquitectura unipartita o multipartita**: utiliza **Autocycler** como ensamblador principal (con soporte alternativo para **Hifiasm** y **Flye**), evalúa la topología circular y el contenido génico de cada contig, retiene tanto mitogenomas unipartitos como minicírculos multipartitos e inspecciona los grafos con **Bandage**.
4. **Pulido neuronal y curación de homopolímeros guiada por lecturas**: aplica pulido opcional con **Medaka** y corrige errores de homopolímeros en genes codificantes únicamente cuando existe evidencia real de lecturas en el alineamiento BAM, re-anotando automáticamente el genoma si se aplican cambios.
5. **Anotación dual complementaria y rotación orientada a `trnF`**:
   - **MITOS2**: anotación ***de novo*** basada en una base de datos de múltiples referencias (`Metazoa_RefSeq235`, perfiles proteicos y modelos de covarianza de ARN).
   - **MitoFinder**: anotación **basada en referencia** utilizando un mitogenoma de referencia en formato GenBank.
   - **Rotación (`trnF`)**: en genomas unipartitos orienta el cromosoma iniciando en `trnF` (tRNA-Phe); en genomas multipartitos rota únicamente el contig objetivo sin alterar los contigs restantes.
6. **Cobertura, visualización, genómica comparada y reporte ejecutivo**: calcula perfiles de profundidad, genera mapas circulares de publicación (`gbdraw`), compara anotaciones y variantes contra referencias de NCBI (`minimap2`, `dnadiff`, `NucDiff`), incluye mapeo diagnóstico opcional al mitogenoma del hospedador y compila un reporte final consolidado en TXT y PDF.

---

<a id="es-diagramas"></a>
### 2. Red de Tránsito y Diagramas del Pipeline

#### Vista Global del Proceso Completo (Etapas 1 a 6)

![Red de Tránsito Global de mito_nextflow v1.1.0](docs/images/mito_metro_global.svg)

> Código fuente `nf-metro`: [mito_metro_global.mmd](docs/images/mito_metro_global.mmd) *(genera HTML interactivo con `bash bin/render_metro_map.sh`)* · Diagrama de póster (SVG vectorial): [pipeline_flowchart_es.svg](scripts/poster_assets/pipeline_flowchart_es.svg) · Flujograma Mermaid completo: [WORKFLOW.md](WORKFLOW.md) y [flowchart_modificado.md](flowchart_modificado.md).

#### Leyenda de Líneas del Mapa de Metro (`nf-metro`)

| Línea | Color Hex | Etapa y Alcance |
| :--- | :---: | :--- |
| **Ingreso, Preflight y QC** | `#2196F3` | Etapa 1: `CHECK_SIFS` → `VALIDATE_INPUTS`, reuso local/ENA/SRA, `READ_STATS_INITIAL` y `RUN_NANOPLOT` |
| **Captura Mitocondrial** | `#FF9800` | Etapa 2: `DIAMOND_BLASTX` (`--long-reads`), `FILTER_DIAMOND` (Q40), `ANALYZE_DIAMOND_HITS` y `COMPARE_READ_STATS` |
| **Ensamble y Filtrado** | `#4CAF50` | Etapa 3: Autocycler/Hifiasm/Flye → `MINIMAP2_SELF` + `DIAMOND_ALIGN` → `FILTER_ASSEMBLY` + Bandage + RefSeq |
| **Pulido y Curación BAM** | `#9C27B0` | Etapa 4: `MEDAKA_POLISH` → Anotación preliminar → `CORRECT_HOMOPOLYMER_FRAMESHIFTS` → Re-anotación (`count > 0`) |
| **Rotación y Sintenia** | `#E91E63` | Etapa 5: `ROTATE_ASSEMBLY` (`trnF`), `COMPARE_ANNOTATIONS` (MITOS2/MF/RefSeq) y `CHECK_GENE_ORDER` |
| **Cobertura y Reporte** | `#00BCD4` | Etapa 6: Profundidad (`-Q 10`, `-F 2308`), `gbdraw`, `dnadiff`/`NucDiff`, diagnóstico hospedador y Reporte Final |

#### Vistas Detalladas por Etapas

##### Recorrido 1 — Etapas 1 y 2: Preflight Gateado, Ingesta, QC y Captura DIAMOND

![Recorrido 1: Etapas 1 y 2](docs/images/mito_metro_etapa_1_2.svg)

##### Recorrido 2 — Etapas 3 y 4: Ensamble De Novo, Filtrado Topológico, Pulido y Curación BAM

![Recorrido 2: Etapas 3 y 4](docs/images/mito_metro_etapa_3_4.svg)

##### Recorrido 3 — Etapas 5 y 6: Rotación `trnF`, Comparación Dual, Cobertura, Genómica y Reporte

![Recorrido 3: Etapas 5 y 6](docs/images/mito_metro_stage_5_6.svg)

#### Diagrama Resumido del DAG (`main.nf` v1.1.0)

```mermaid
flowchart LR
    S1["1. Preflight & QC\nCHECK_SIFS -> VALIDATE_INPUTS\nLocal/ENA/SRA + Stats/NanoPlot"]
    S2["2. Captura DIAMOND\nDIAMOND_BLASTX (gencode=5)\nFILTER_DIAMOND Q40 + UpSet"]
    S3["3. Ensamble & Filtro\nAutocycler / Hifiasm / Flye\nMinimap2+DIAMOND -> FILTER_ASSEMBLY\nBandage GFA + RefSeq (1-5+C)"]
    S4["4. Pulido & Curación BAM\nMedaka (opcional) -> MITOS2/MF\nPileup BAM Homopolímeros\nRe-anotación si count > 0"]
    S5["5. Rotación & Sintenia\nROTATE_ASSEMBLY (trnF)\nCOMPARE_ANNOTATIONS\nCHECK_GENE_ORDER"]
    S6["6. Cobertura & Reporte\nDepth (-Q10) & Count (-F2308)\ngbdraw + dnadiff/NucDiff\nHospedador + Reporte TXT/PDF"]

    S1 --> S2 --> S3 --> S4 --> S5 --> S6
```

---

<a id="es-requisitos"></a>
### 3. Requisitos e Instalación

- **Nextflow**: versión **`>= 24.04.0`** (verificado con Nextflow `25.10.3`).
- **Motor de contenedores**: **Singularity / Apptainer** (por defecto) o **Docker** (`-profile docker`).
- **Java**: OpenJDK 17+ (requerido por Nextflow 24.04+).

#### Verificación y Descarga de Contenedores y Bases de Datos (18 SIFs + Zenodo `Metazoa_RefSeq235` & DIAMOND v2.1.25)

> Las bases de referencia (`Metazoa_RefSeq235` de MITOS2 y las bases DIAMOND por clado compiladas con **DIAMOND `v2.1.25`**) están alojadas en Zenodo ([`10.5281/zenodo.25141159`](https://doi.org/10.5281/zenodo.25141159)). Consulta el procedimiento completo de construcción en [docs/MITOS2_REFSEQ235_DB.md](docs/MITOS2_REFSEQ235_DB.md).

```bash
# Verificar qué contenedores SIF o bases faltan
bash bin/download_sifs.sh --check

# Descargar automáticamente los 18 SIFs, Metazoa_RefSeq235 y las bases DIAMOND desde Zenodo (con verificación SHA-256)
bash bin/download_sifs.sh

# Preparar tabla de muestras a partir de la plantilla pública
cp config/samples.example.tsv config/samples.tsv
```

| Contenedor SIF | Herramienta / Rol | Procesos que lo utilizan |
| :--- | :--- | :--- |
| `matplotlib.sif` | Python 3 + Matplotlib + NumPy (stdlib, sin Biopython) | `VALIDATE_INPUTS`, `FILTER_DIAMOND`, `READ_STATS_*`, `COMPARE_READ_STATS`, `ANALYZE_DIAMOND_HITS`, `FILTER_ASSEMBLY`, `CIRCULARIZE_ASSEMBLY`, `COMPARE_ANNOTATIONS`, `CHECK_GENE_ORDER`, `CALCULATE_ASSEMBLY_STATS`, `PARSE_REFERENCE_COMPARISON`, `DOWNLOAD_REFERENCE_*`, `DOWNLOAD_HOST_*`, `GENERATE_FINAL_REPORT` |
| `diamond.sif` | DIAMOND v2.1.25 | `DIAMOND_BLASTX`, `DIAMOND_ALIGN_ASSEMBLY` |
| `autocycler.sif` | Autocycler (consenso multi-ensamblador) | `FIRST_ASSEMBLY_AUTOCYCLER` |
| `hifiasm.sif` | Hifiasm v0.25.0 | `FIRST_ASSEMBLY_HIFIASM` |
| `flye.sif` | Flye v2.9.3 | `FIRST_ASSEMBLY_FLYE` |
| `minimap2.sif` | Minimap2 v2.24 | `MINIMAP2_SELF_ALIGNMENT`, `MAP_DRAFT_*`, `MAP_ORIGINAL_*`, `COMPARE_ASSEMBLY_TO_REFERENCE`, `MAP_TO_HOST` |
| `samtools.sif` | Samtools v1.15 | `SAM_TO_SORTED_BAM_*`, `CALCULATE_DEPTH`, `COUNT_MAPPED_READS`, `HOST_SAM_TO_BAM` |
| `medaka.sif` | Medaka v1.7.2 + `pysam` | `MEDAKA_POLISH`, `CORRECT_HOMOPOLYMER_FRAMESHIFTS` |
| `mitos.sif` | MITOS2 v2.1.10 + Biopython | `ANNOTATE_ASSEMBLY`, `ANNOTATE_CURATED_ASSEMBLY`, `ROTATE_ASSEMBLY` |
| `mitohifi-ont.sif` | MitoFinder | `ANNOTATE_MITOFINDER`, `ANNOTATE_MITOFINDER_CURATED` |
| `gbdraw.sif` | gbdraw v0.11.0 + CairoSVG | `GBDRAW_PLOT` |
| `bandage.sif` | Bandage v0.8.1 | `RUN_BANDAGE_INFO` |
| `mummer4.sif` | MUMmer4 `dnadiff` v4.0.0 | `COMPARE_ASSEMBLY_DNADIFF` |
| `nucdiff.sif` | NucDiff v2.0.3 | `COMPARE_ASSEMBLY_NUCDIFF` |
| `nanoplot.sif` | NanoPlot v1.42.0 | `RUN_NANOPLOT` |
| `enadownloader.sif` | Sanger ENA downloader v2.3.5 | `DOWNLOAD_ENA` |
| `sra_tools.sif` | NCBI SRA Toolkit v3.1.1 | `DOWNLOAD_SRA` |
| `seqkit.sif` | SeqKit v2.8.2 (utilitario opcional) | Uso CLI independiente |

---

<a id="es-muestras"></a>
### 4. Formato de la Tabla de Muestras (`config/samples.tsv`)

Archivo separado por tabuladores (`TSV`). Las líneas vacías o que comienzan con `#` se ignoran. Los valores vacíos o tokens `-`, `NA`, `NaN`, `none`, `null` se normalizan como ausentes.

| Columna | Obligatoria | Descripción |
| :--- | :---: | :--- |
| `especie` | Sí | Nombre científico (los espacios se convierten a `_` en `sample_id`). |
| `clado` | Sí | Clado taxonómico (`1`–`5`, `clado_1`–`clado_5`, `C` o `clado_C`). Define subcarpeta de salida y referencia fallback. |
| `proyectoSRA` | Condicional | Accesión SRA/ENA (`SRR...`/`ERR...`). Requerida si no se provee `fastq` local. |
| `base_datos_proteica` | No | Ruta al `.dmnd`. Si se omite: 1) `resources/databases/clado_X_pcgs.dmnd` (Clado 2 usa pan-Nematoda), 2) `nematoda_all_clades_pcgs.dmnd`, 3) `params.protein_db`. |
| `fastq` | Condicional | Ruta a archivo FASTQ/FASTQ.GZ local. Si existe y tiene >100 bytes, omite la descarga remota. |
| `Pacbio_ONT` | No | Plataforma: `ONT` (por defecto) o `PACBIO`. |
| `tipo_dato` | No | Subtipo de lectura (`hifi`, `pacbio-raw`, `nano-hq`, `nano-raw`) para elegir suite de Autocycler y preset de minimap2/Flye. |
| `hospedador` | No | Especie hospedadora para **mapeo diagnóstico opcional** de lecturas mitocondriales filtradas contra el mitogenoma del hospedador (`host_mapping/`). No realiza sustracción nuclear previa al ensamblaje. |
| `referencia` | No | Accesión NCBI explícita (ej. `NC_001328.1`). Si se omite, se busca la especie en NCBI o se utiliza la referencia por clado. |
| `genome_size` | No | Tamaño esperado en bp (por defecto `15000`). |

#### Referencias Mitocondriales por Clado (Fallback Automático)

| Clado | Especie de Referencia | Accesión NCBI |
| :---: | :--- | :--- |
| **Clado 1** | *Trichinella spiralis* | `NC_002681.1` |
| **Clado 2** | *Romanomermis culicivorax* | `NC_008640.1` |
| **Clado 3** | *Ascaris suum* | `NC_001327.1` |
| **Clado 4** | *Bursaphelenchus xylophilus* | `NC_023208.1` |
| **Clado 5** | *Caenorhabditis elegans* | `NC_001328.1` |
| **Clado C** | *Plectus aquatilis* | `KX017524.1` |

---

<a id="es-uso"></a>
### 5. Uso Rápido y Perfiles de Ejecución

```bash
# 1. Verificación instantánea del DAG sin ejecutar herramientas reales
nextflow run main.nf -stub-run

# 2. Ejecución local con Singularity (por defecto)
nextflow run main.nf --samples_table config/samples.tsv --outdir results -resume

# 3. Ejecución con Docker (omite CHECK_SIFS y usa imágenes OCI)
nextflow run main.nf -profile docker --samples_table config/samples.tsv --outdir results

# 4. Ejecución en clúster HPC (LSF o Slurm)
nextflow run main.nf -profile lsf --queue normal --samples_table config/samples.tsv --outdir results
nextflow run main.nf -profile slurm --queue standard --samples_table config/samples.tsv --outdir results

# 5. Cambiar ensamblador, desactivar pulido/curación o fijar gen de rotación
nextflow run main.nf --assembler hifiasm --polishing false --correct_homopolymers false --rotation_gene COX1
```

#### Perfiles Disponibles (`nextflow.config`)

| Perfil | Motor / Contenedores | Comportamiento Clave |
| :--- | :--- | :--- |
| `standard` / `singularity` | Local + Singularity | Montajes automáticos (`get_auto_binds()`) + verificación de SIFs |
| `apptainer` | Local + Apptainer | Equivalente a `singularity` usando Apptainer |
| `docker` | Local + Docker | Activa `use_docker_images = true`, desactiva `auto_download_sifs` y omite `CHECK_SIFS` |
| `lsf` / `slurm` | HPC LSF / Slurm + Singularity | `max_cpus = 16`, `auto_download_sifs = false`, `queueSize = 60`, reintento automático en OOM/walltime (`140, 143, 137, 104, 134, 139`) |
| `test` | Local + Singularity | Preconfigura `samples_table = config/samples.tsv` y `assembler = "hifiasm"` |

---

<a id="es-parametros"></a>
### 6. Referencia Completa de Parámetros (`nextflow.config` v1.1.0)

| Parámetro | Valor por Defecto | Descripción |
| :--- | :--- | :--- |
| `samples_table` | `${projectDir}/config/samples.tsv` | Tabla de metadatos de muestras |
| `outdir` | `results` | Directorio raíz de resultados |
| `sif_dir` | `${projectDir}/resources/singularity` | Carpeta de imágenes `.sif` |
| `auto_download_sifs` | `true` | Descarga automática de `.sif` faltantes (`false` en `docker`/`lsf`/`slurm`) |
| `use_docker_images` | `false` | Usa imágenes OCI Docker en lugar de `.sif` locales |
| `assembler` | `autocycler` | Ensamblador primario: `autocycler`, `hifiasm` o `flye` |
| `autocycler_subsample_depth` | `25` | Profundidad objetivo por subconjunto en Autocycler |
| `autocycler_min_reads_subset` | `15` | Mínimo de lecturas por subconjunto en Autocycler |
| `autocycler_max_contigs` | `250` | Límite máximo de contigs aceptados por Autocycler |
| `autocycler_assemblers` | `null` | Lista explícita de ensambladores (`null` aplica la combinación recomendada según tipo de dato) |
| `assembly_filter_mode` | `auto` | Modo de filtrado: `auto`, `circular_only`, `diamond_genes`, `unipartite`, `multipartite`, `all` |
| `min_circle_len` | `800` | Longitud mínima (bp) para retener minicírculos |
| `min_genes_linear` | `1` | Mínimo de PCGs para retener contigs lineales |
| `polishing` | `true` | Activa `MEDAKA_POLISH` |
| `medaka_mode` | `cascade` | `cascade` (HAC → SUP), `sup`, `hac` o `single` |
| `annotator` | `both` | Motor de anotación: `both`, `mitos` (*de novo* multi-referencia) o `mitofinder` (basado en referencia) |
| `rotation_annotator` | `mitos` | Fuente primaria si `annotator="both"`: `mitos` o `mitofinder` |
| `mitofinder_sif` | `null` | Ruta opcional personalizada al SIF de MitoFinder (`null` → `mitohifi-ont.sif`) |
| `genetic_code` | `5` | Código genético maestro (`5` Invertebrados, `2` Vertebrados); heredado por DIAMOND y MITOS2 |
| `diamond_query_gencode` | `null` | Override de código genético para DIAMOND (`null` hereda `genetic_code`) |
| `mitos_gencode` | `null` | Override de código genético para MITOS2 (`null` hereda `genetic_code`) |
| `mitos_refseqver` | `Metazoa_RefSeq235` | Versión de base de referencia MITOS2 |
| `correct_homopolymers` | `true` | Activa curación de homopolímeros guiada por pileup BAM |
| `min_homopolymer_len` | `3` | Longitud mínima de corrida homopolimérica evaluada |
| `min_read_depth` | `5` | Cobertura mínima de lecturas BAM requerida para aplicar corrección |
| `depth_min_mapq` | `10` | MAPQ mínimo en `CALCULATE_DEPTH` (fallback automático a `0`) |
| `rotate_assembly` | `true` | Activa `ROTATE_ASSEMBLY` |
| `rotation_gene` | `trnF` | Gen origen de rotación (unipartito a `trnF`; multipartito solo rota contig objetivo) |
| `diamond_min_pident` | `30` | Identidad mínima (%) en `FILTER_DIAMOND` |
| `diamond_min_length` | `30` | Longitud mínima de alineamiento (aa) en `FILTER_DIAMOND` |
| `filter_iqr_outliers` | `false` | Activa filtro IQR de outliers de identidad en `FILTER_DIAMOND` |
| `enable_nanoplot` | `false` | Ejecuta `RUN_NANOPLOT` sobre las lecturas iniciales |
| `max_cpus` / `max_memory` / `max_time` | CPUs host / `64.GB` / `72.h` | Límites globales; los procesos pesados acotan CPUs (`Math.min(16, max_cpus)` o `Math.min(8, max_cpus)`) |
| `clean_work` | `false` | Limpieza del subdirectorio de trabajo dedicado si la corrida termina con éxito |

#### Ensambladores en Autocycler y Sugerencias por Tipo de Dato

**Autocycler** puede ejecutarse combinando **todos los ensambladores** incluidos en el contenedor mediante `--autocycler_assemblers`:
`canu`, `flye`, `hifiasm`, `ilesta`, `lja`, `metamdbg`, `miniasm`, `myloasm`, `nextdenovo`, `plassembler`, `raven`, `redbean`.

Para **acortar tiempos de cómputo manteniendo alta calidad de consenso**, cuando `autocycler_assemblers = null` (valor por defecto), el pipeline selecciona automáticamente una de las siguientes **combinaciones testeadas según el tipo de dato**:
- **PacBio HiFi**: `myloasm,flye,miniasm,raven`
- **ONT HQ (Q20+ / R10)**: `miniasm,hifiasm,flye,redbean`
- **ONT raw (R9)**: `miniasm,raven,canu`
- **PacBio raw (CLR)**: `flye,raven,canu,redbean`

---

<a id="es-arquitectura"></a>
### 7. Arquitectura del Repositorio y Entregables

#### Estructura del Proyecto

```text
mito_nextflow/
├── main.nf                           # Orquestación DSL2 (v1.1.0)
├── nextflow.config                   # Parámetros, perfiles, DOCKER_IMAGES y auto-binds
├── WORKFLOW.md                       # Flujo técnico detallado (global + 6 etapas)
├── README.md                         # Documentación bilingüe (ES / EN) + HTML / PDF
├── AGENTS.md                         # Guía arquitectónica y reglas para agentes IA
├── DEVELOPMENT_AND_TESTS.md          # Registro de utilidades offline y tests
├── flowchart_modificado.md           # Flujograma Mermaid completo (ES)
├── flowchart_modificado_en.md        # Flujograma Mermaid completo (EN)
├── config/samples.tsv                # Tabla de muestras de entrada
├── docs/images/                      # 8 mapas nf-metro (.mmd, .svg, .png, _interactive.html)
├── bin/                              # Scripts Python/Bash del pipeline y utilidades CLI
├── modules/local/                    # 25 módulos atómicos Nextflow DSL2 (.nf)
├── scripts/                          # Minería SRA/GSA, cohorte y render_pipeline_flowchart.py
├── tests/test_core_pipeline_scripts.py # Suite automatizada de pruebas unitarias
└── resources/                        # singularity/ (18 SIFs), databases/ (.dmnd), mitos_db/
```

#### Estructura de Salidas por Muestra (`results/<clado_dir>/<sample_id>/`)

| Subdirectorio / Archivo | Contenido Principal |
| :--- | :--- |
| `read_stats/` | `{sample_id}_initial_read_stats.{pdf,tsv}`, `{sample_id}_filtered_read_stats.{pdf,tsv}`, comparativa pre/post y `nanoplot/` (si está activo) |
| `diamond/` | `{sample_id}.outfmt6`, lecturas MT filtradas Q40 (`mt_{sample_id}.fq.gz`), boxplot, UpSet plot y tabla PCGs/lectura |
| `assembly/` | Ensamble crudo (`assembly.fasta`, `assembly.gfa`) de Autocycler, Hifiasm o Flye |
| `filtered_assembly/` | Contigs filtrados (`filtered_assembly.fasta`, `.gfa`), `assembly_topology.json` y **`bandage_info.txt`** |
| `circularization/` | Auto-alineamiento PAF y reporte de auditoría de circularización |
| `polishing/` | Consenso pulido con Medaka (`polished_assembly.fasta`) |
| `mitos_annotation/` | Anotación MITOS2 (`result.gff`, `result.bed`, `result.gb`, `result.faa`, `result.fas`) |
| `mitofinder_annotation/` | Anotación MitoFinder multi-contig (`*_mitofinder.{gff,gb,faa,...}`) |
| `homopolymer_curation/` | BAM del borrador, tabla de indels reparados (`*_homopolymer_corrections.tsv`), **`VCFv4.2`** y re-anotación curada (si `count > 0`) |
| `rotated/` | Mitogenoma definitivo rotado a `trnF` (`FASTA`, `BED`, `GFF3`, `GB`), **`{sample_id}_rotation_info.json`** y **`{sample_id}_peptides.fasta`** |
| `annotation_comparison/` | **`{sample_id}_annotation_comparison.tsv`** y resumen textual (MITOS2 vs MitoFinder vs RefSeq) |
| `gene_order/` | Reporte de sintenia y orden génico relativo a `trnF` |
| `depth/` | BAM final ordenado/indexado, profundidad (`-Q 10`), conteo de lecturas primarias (`-F 2308`) y estadísticas del ensamble |
| `gbdraw/` | Mapa circular de publicación (`{sample_id}_mitogenome_plot.png` 3× y `.svg`) |
| `reference_comparison/`, `dnadiff/`, `nucdiff/` | Alineamiento `minimap2 --MD`, identidad/cobertura, SNPs/indels MUMmer4 y SVs NucDiff |
| `host_mapping/` | Mapeo diagnóstico opcional al mitogenoma del hospedador (BAM ordenado + estadísticas) |
| `{sample_id}_final_report.{txt,pdf}` | Reporte ejecutivo consolidado integrando métricas, topología, rotación, homopolímeros y comparación dual |
| `results/pipeline_info/{run_id}/` | `execution_timeline.html`, `execution_report.html`, `execution_trace.tsv` y `pipeline_dag.html` |

---

<a id="es-metodologia"></a>
### 8. Notas Metodológicas y Control de Calidad

- **Cálculo de profundidad y cobertura**: para evitar sesgos de alineamientos suplementarios (`0x800`) o secundarios (`0x100`), `COUNT_MAPPED_READS` filtra con `samtools view -F 2308`, mientras que `CALCULATE_DEPTH` usa calidad de mapeo `MAPQ >= 10` (`-Q 10`, con fallback automático `-Q 0` si el perfil filtrado resulta nulo).
- **Curación de homopolímeros con evidencia real**: un desplazamiento de marco en CDS solo se corrige si el pileup BAM en la corrida homopolimérica ($\ge 3$ bp, profundidad $\ge 5\times$) respalda la inserción/deleción por encima del umbral `--min-indel-frac`. En genes sobre hebra `-`, la base insertada se traduce a su complemento reverso antes de escribir el FASTA curado y el registro `VCFv4.2`.
- **Invariante de rotación multipartita**: en mitogenomas segmentados en múltiples minicírculos (frecuentes en nematodos como *Globodera* o linajes basales), si un contig $c_i \neq c_{\text{objetivo}}$, sus coordenadas permanecen invariantes ($x' = x$), evitando rupturas de anotaciones o artefactos en contigs sin `trnF`.
- **Concurrencia y resiliencia**: los procesos intensivos acotan automáticamente sus hilos (`Math.min(16, params.max_cpus)` para DIAMOND/ensambladores y `Math.min(8, params.max_cpus)` para Minimap2/MITOS2/MitoFinder/Medaka); las descargas remotas (`DOWNLOAD_ENA`, `DOWNLOAD_SRA`, `DOWNLOAD_REFERENCE_MITOGENOME`, `DOWNLOAD_HOST_MITOGENOME`) limitan concurrencia con `maxForks = 2` y reintentan automáticamente ante fallos transitorios de red.
- **Pruebas y reproducibilidad**: la integridad lógica de los scripts Python puede comprobarse en segundos con:
  ```bash
  singularity exec -B . resources/singularity/mitos.sif \
      python3 -m unittest discover -s tests -p "test_core_pipeline_scripts.py" -v
  ```

---

<a id="english"></a>

## English

### Table of Contents

1. [Overview, Reference Paper & Taxonomic Scope](#en-overview)
2. [Pipeline Transit Network & Diagrams](#en-diagrams)
3. [Requirements, Installation & Automatic Downloads](#en-requirements)
4. [Sample Sheet Format (`config/samples.tsv`)](#en-samples)
5. [Quick Start & Execution Profiles](#en-quickstart)
6. [Complete Parameter Reference & Autocycler Assemblers](#en-parameters)
7. [Repository Layout & Deliverables](#en-layout)
8. [Methodological Notes & Quality Control](#en-methodology)

<a id="en-overview"></a>
### 1. Overview

**`mito_nextflow` v1.1.0** is a modular **Nextflow DSL2** pipeline for *de novo* assembly, curation, dual functional annotation, comparative genomics, and consolidated reporting of mitochondrial genomes (*mitogenomes*) from long-read sequencing data (**Oxford Nanopore** and **PacBio HiFi/CLR**).

> **Reference paper & taxonomic scope**:
> This workflow is based on **Macchiaroli, N., Baricalla, A. A., Fernandez-Shanahan, T., Ingravidi, M. L., Sananez, I., Arce, L. F., Franchini, G., & Kamenetzky, L. (2026)**, *Genome skimming reveals a multipartite mitochondrial genome in the parasitic nematode Dioctophyme renale*, **BMC Genomics**, DOI: [`10.1186/s12864-026-13332-3`](https://link.springer.com/article/10.1186/s12864-026-13332-3).
> It has been **extensively tested on nematode mitochondrial genomes** (both unipartite and multipartite) and is designed to work across **metazoans** in general. Other metazoan or eukaryotic lineages will be evaluated in future revisions; the overall logic for **plant plastids** should be similar, although it has not yet been tested.

### Key Features (`v1.1.0`)

1. **Automated, self-contained & resumable execution (`Nextflow DSL2`)**: designed for end-to-end automated execution with automatic download of software containers (Singularity, Apptainer, or Docker) and reference databases—requiring no manual bioinformatics installs on the host OS—and full **checkpoint resumption (`-resume`)** from the last completed step.
2. **Preflight validation & mitochondrial read capture (`DIAMOND`)**: verifies containers, databases, and input sheets before starting, enriches mitochondrial reads from local FASTQs or public ENA/SRA accessions, and reports pre- vs post-filtering QC metrics.
3. **Consensus *de novo* assembly & unipartite/multipartite topology filtering**: uses **Autocycler** as default consensus assembler (with **Hifiasm** and **Flye** alternatives), evaluates circularity and mitochondrial gene content to retain both unipartite chromosomes and multipartite minicircles, and inspects assembly graphs with **Bandage**.
4. **Neural polishing & read-backed homopolymer curation**: applies optional **Medaka** consensus polishing and repairs homopolymer frameshifts in coding genes only when supported by real read evidence in the BAM pileup, automatically re-annotating whenever edits are applied.
5. **Complementary dual annotation & `trnF`-oriented rotation**:
   - **MITOS2**: ***de novo* annotation** backed by a multi-reference database (`Metazoa_RefSeq235`, protein profiles and RNA covariance models).
   - **MitoFinder**: **reference-based annotation** guided by a GenBank reference mitogenome.
   - **Rotation (`trnF`)**: rotates unipartite chromosomes to start at `trnF` (tRNA-Phe); in multipartite genomes, rotates only the target contig while leaving all remaining contigs untouched.
6. **Coverage, publication plots, comparative genomics & executive report**: computes depth profiles, generates publication-ready circular maps (`gbdraw`), compares annotations and variants against NCBI references (`minimap2`, `dnadiff`, `NucDiff`), supports optional diagnostic host mitogenome mapping, and compiles a consolidated TXT/PDF report.

---

<a id="en-diagrams"></a>
### 2. Pipeline Transit Network & Diagrams

#### Full Pipeline View (Stages 1 to 6)

![mito_nextflow v1.1.0 Global Transit Network](docs/images/mito_metro_global_en.svg)

> `nf-metro` source: [mito_metro_global_en.mmd](docs/images/mito_metro_global_en.mmd) *(generate interactive HTML via `bash bin/render_metro_map.sh`)* · High-res poster diagram (vector SVG): [pipeline_flowchart_en.svg](scripts/poster_assets/pipeline_flowchart_en.svg) · Full Mermaid DAG: [WORKFLOW.md](WORKFLOW.md) and [flowchart_modificado_en.md](flowchart_modificado_en.md).

#### Metro Map Line Legend (`nf-metro`)

| Line | Hex Color | Stage & Scope |
| :--- | :---: | :--- |
| **Ingestion, Preflight & QC** | `#2196F3` | Stage 1: `CHECK_SIFS` → `VALIDATE_INPUTS`, local/ENA/SRA ingestion, `READ_STATS_INITIAL` & `RUN_NANOPLOT` |
| **Mitochondrial Capture** | `#FF9800` | Stage 2: `DIAMOND_BLASTX` (`--long-reads`), `FILTER_DIAMOND` (Q40), `ANALYZE_DIAMOND_HITS` & `COMPARE_READ_STATS` |
| **Assembly & Filtering** | `#4CAF50` | Stage 3: Autocycler/Hifiasm/Flye → `MINIMAP2_SELF` + `DIAMOND_ALIGN` → `FILTER_ASSEMBLY` + Bandage + RefSeq |
| **Polishing & BAM Curation** | `#9C27B0` | Stage 4: `MEDAKA_POLISH` → Prelim annotation → `CORRECT_HOMOPOLYMER_FRAMESHIFTS` → Re-annotation (`count > 0`) |
| **Rotation & Synteny** | `#E91E63` | Stage 5: `ROTATE_ASSEMBLY` (`trnF`), `COMPARE_ANNOTATIONS` (MITOS2/MF/RefSeq) & `CHECK_GENE_ORDER` |
| **Coverage & Report** | `#00BCD4` | Stage 6: Depth (`-Q 10`, `-F 2308`), `gbdraw`, `dnadiff`/`NucDiff`, host diagnostic & Final Report |

#### Detailed Per-Stage Views

##### Route 1 — Stages 1 & 2: Gated Preflight, Ingestion, QC & DIAMOND Capture

![Route 1: Stages 1 and 2](docs/images/mito_metro_stage_1_2_en.svg)

##### Route 2 — Stages 3 & 4: De Novo Assembly, Topological Filter, Polishing & BAM Curation

![Route 2: Stages 3 and 4](docs/images/mito_metro_stage_3_4_en.svg)

##### Route 3 — Stages 5 & 6: `trnF` Rotation, Dual Comparison, Depth, Comparative Genomics & Report

![Route 3: Stages 5 and 6](docs/images/mito_metro_stage_5_6_en.svg)

#### Compact DAG Summary (`main.nf` v1.1.0)

```mermaid
flowchart LR
    S1["1. Preflight & QC\nCHECK_SIFS -> VALIDATE_INPUTS\nLocal/ENA/SRA + Stats/NanoPlot"]
    S2["2. DIAMOND Capture\nDIAMOND_BLASTX (gencode=5)\nFILTER_DIAMOND Q40 + UpSet"]
    S3["3. Assembly & Filter\nAutocycler / Hifiasm / Flye\nMinimap2+DIAMOND -> FILTER_ASSEMBLY\nBandage GFA + RefSeq (1-5+C)"]
    S4["4. Polish & BAM Curation\nMedaka (optional) -> MITOS2/MF\nBAM Pileup Homopolymers\nRe-annotate when count > 0"]
    S5["5. Rotation & Synteny\nROTATE_ASSEMBLY (trnF)\nCOMPARE_ANNOTATIONS\nCHECK_GENE_ORDER"]
    S6["6. Depth & Report\nDepth (-Q10) & Count (-F2308)\ngbdraw + dnadiff/NucDiff\nHost diag + TXT/PDF Report"]

    S1 --> S2 --> S3 --> S4 --> S5 --> S6
```

---

<a id="en-requirements"></a>
### 3. Requirements & Installation

- **Nextflow**: version **`>= 24.04.0`** (verified on Nextflow `25.10.3`).
- **Container Engine**: **Singularity / Apptainer** (default) or **Docker** (`-profile docker`).
- **Java**: OpenJDK 17+.

#### Container & Reference Database Download (18 SIFs + Zenodo `Metazoa_RefSeq235` & DIAMOND v2.1.25)

> Reference databases (`Metazoa_RefSeq235` for MITOS2 and clade-specific DIAMOND databases built with **DIAMOND `v2.1.25`**) are hosted on Zenodo ([`10.5281/zenodo.25141159`](https://doi.org/10.5281/zenodo.25141159)). Full construction details are documented in [docs/MITOS2_REFSEQ235_DB.md](docs/MITOS2_REFSEQ235_DB.md).

```bash
# Check missing SIF containers or databases
bash bin/download_sifs.sh --check

# Automatically download all 18 SIF containers, Metazoa_RefSeq235, and clade DIAMOND DBs from Zenodo (SHA-256 verified)
bash bin/download_sifs.sh

# Create your sample sheet from the public template
cp config/samples.example.tsv config/samples.tsv
```

| SIF Container | Tool / Role | Used By Processes |
| :--- | :--- | :--- |
| `matplotlib.sif` | Python 3 + Matplotlib + NumPy (stdlib only, no Biopython) | `VALIDATE_INPUTS`, `FILTER_DIAMOND`, `READ_STATS_*`, `COMPARE_READ_STATS`, `ANALYZE_DIAMOND_HITS`, `FILTER_ASSEMBLY`, `CIRCULARIZE_ASSEMBLY`, `COMPARE_ANNOTATIONS`, `CHECK_GENE_ORDER`, `CALCULATE_ASSEMBLY_STATS`, `PARSE_REFERENCE_COMPARISON`, `DOWNLOAD_REFERENCE_*`, `DOWNLOAD_HOST_*`, `GENERATE_FINAL_REPORT` |
| `diamond.sif` | DIAMOND v2.1.25 | `DIAMOND_BLASTX`, `DIAMOND_ALIGN_ASSEMBLY` |
| `autocycler.sif` | Autocycler (multi-assembler consensus) | `FIRST_ASSEMBLY_AUTOCYCLER` |
| `hifiasm.sif` | Hifiasm v0.25.0 | `FIRST_ASSEMBLY_HIFIASM` |
| `flye.sif` | Flye v2.9.3 | `FIRST_ASSEMBLY_FLYE` |
| `minimap2.sif` | Minimap2 v2.24 | `MINIMAP2_SELF_ALIGNMENT`, `MAP_DRAFT_*`, `MAP_ORIGINAL_*`, `COMPARE_ASSEMBLY_TO_REFERENCE`, `MAP_TO_HOST` |
| `samtools.sif` | Samtools v1.15 | `SAM_TO_SORTED_BAM_*`, `CALCULATE_DEPTH`, `COUNT_MAPPED_READS`, `HOST_SAM_TO_BAM` |
| `medaka.sif` | Medaka v1.7.2 + `pysam` | `MEDAKA_POLISH`, `CORRECT_HOMOPOLYMER_FRAMESHIFTS` |
| `mitos.sif` | MITOS2 v2.1.10 + Biopython | `ANNOTATE_ASSEMBLY`, `ANNOTATE_CURATED_ASSEMBLY`, `ROTATE_ASSEMBLY` |
| `mitohifi-ont.sif` | MitoFinder | `ANNOTATE_MITOFINDER`, `ANNOTATE_MITOFINDER_CURATED` |
| `gbdraw.sif` | gbdraw v0.11.0 + CairoSVG | `GBDRAW_PLOT` |
| `bandage.sif` | Bandage v0.8.1 | `RUN_BANDAGE_INFO` |
| `mummer4.sif` | MUMmer4 `dnadiff` v4.0.0 | `COMPARE_ASSEMBLY_DNADIFF` |
| `nucdiff.sif` | NucDiff v2.0.3 | `COMPARE_ASSEMBLY_NUCDIFF` |
| `nanoplot.sif` | NanoPlot v1.42.0 | `RUN_NANOPLOT` |
| `enadownloader.sif` | Sanger ENA downloader v2.3.5 | `DOWNLOAD_ENA` |
| `sra_tools.sif` | NCBI SRA Toolkit v3.1.1 | `DOWNLOAD_SRA` |
| `seqkit.sif` | SeqKit v2.8.2 (optional utility) | Standalone CLI |

---

<a id="en-samples"></a>
### 4. Sample Sheet Format (`config/samples.tsv`)

Tab-separated file (`TSV`). Blank lines and `#`-commented lines are skipped. Tokens `-`, `NA`, `NaN`, `none`, and `null` are normalized to empty values.

| Column | Required | Description |
| :--- | :---: | :--- |
| `especie` | Yes | Scientific name (spaces converted to `_` in `sample_id`). |
| `clado` | Yes | Taxonomic clade (`1`–`5`, `clado_1`–`clado_5`, `C`, or `clado_C`). Controls output directory and fallback reference. |
| `proyectoSRA` | Conditional | SRA/ENA accession (`SRR...`/`ERR...`). Required when no local `fastq` is provided. |
| `base_datos_proteica` | No | Path to `.dmnd`. Fallback order: 1) `resources/databases/clado_X_pcgs.dmnd` (Clade 2 falls back to pan-Nematoda), 2) `nematoda_all_clades_pcgs.dmnd`, 3) `params.protein_db`. |
| `fastq` | Conditional | Path to local FASTQ/FASTQ.GZ (>100 bytes skips remote download). |
| `Pacbio_ONT` | No | Sequencing platform: `ONT` (default) or `PACBIO`. |
| `tipo_dato` | No | Read subtype (`hifi`, `pacbio-raw`, `nano-hq`, `nano-raw`) selecting Autocycler suite and minimap2/Flye presets. |
| `hospedador` | No | Host species for **optional diagnostic mapping** of filtered mitochondrial reads against the host mitogenome (`host_mapping/`). Does not perform pre-assembly nuclear read subtraction. |
| `referencia` | No | Explicit NCBI accession (e.g. `NC_001328.1`). Otherwise queried by species or clade fallback. |
| `genome_size` | No | Expected mitogenome length in bp (default `15000`). |

#### Clade Reference Mitogenomes (Automatic Fallback)

| Clade | Reference Species | NCBI Accession |
| :---: | :--- | :--- |
| **Clade 1** | *Trichinella spiralis* | `NC_002681.1` |
| **Clade 2** | *Romanomermis culicivorax* | `NC_008640.1` |
| **Clade 3** | *Ascaris suum* | `NC_001327.1` |
| **Clade 4** | *Bursaphelenchus xylophilus* | `NC_023208.1` |
| **Clade 5** | *Caenorhabditis elegans* | `NC_001328.1` |
| **Clade C** | *Plectus aquatilis* | `KX017524.1` |

---

<a id="en-quickstart"></a>
### 5. Quick Start & Execution Profiles

```bash
# 1. Instant DAG dry-run without real data
nextflow run main.nf -stub-run

# 2. Local execution with Singularity (default)
nextflow run main.nf --samples_table config/samples.tsv --outdir results -resume

# 3. Docker execution (skips CHECK_SIFS and pulls OCI images directly)
nextflow run main.nf -profile docker --samples_table config/samples.tsv --outdir results

# 4. HPC cluster execution (LSF or Slurm)
nextflow run main.nf -profile lsf --queue normal --samples_table config/samples.tsv --outdir results
nextflow run main.nf -profile slurm --queue standard --samples_table config/samples.tsv --outdir results

# 5. Override assembler, polishing/curation, or rotation anchor
nextflow run main.nf --assembler hifiasm --polishing false --correct_homopolymers false --rotation_gene COX1
```

#### Available Profiles (`nextflow.config`)

| Profile | Executor / Containers | Key Behavior |
| :--- | :--- | :--- |
| `standard` / `singularity` | Local + Singularity | Automatic host bind mounts (`get_auto_binds()`) + SIF verification |
| `apptainer` | Local + Apptainer | Equivalent to `singularity` using Apptainer |
| `docker` | Local + Docker | Sets `use_docker_images = true`, disables `auto_download_sifs`, skips `CHECK_SIFS` |
| `lsf` / `slurm` | HPC LSF / Slurm + Singularity | `max_cpus = 16`, `auto_download_sifs = false`, `queueSize = 60`, auto-retry on OOM/walltime (`140, 143, 137, 104, 134, 139`) |
| `test` | Local + Singularity | Preconfigures `samples_table = config/samples.tsv` and `assembler = "hifiasm"` |

---

<a id="en-parameters"></a>
### 6. Complete Parameter Reference (`nextflow.config` v1.1.0)

| Parameter | Default Value | Description |
| :--- | :--- | :--- |
| `samples_table` | `${projectDir}/config/samples.tsv` | Input sample metadata TSV |
| `outdir` | `results` | Root output directory |
| `sif_dir` | `${projectDir}/resources/singularity` | Directory storing `.sif` containers |
| `auto_download_sifs` | `true` | Auto-download missing `.sif` files (`false` under `docker`/`lsf`/`slurm`) |
| `use_docker_images` | `false` | Use OCI Docker images instead of local `.sif` files |
| `assembler` | `autocycler` | Primary assembler: `autocycler`, `hifiasm`, or `flye` |
| `autocycler_subsample_depth` | `25` | Target coverage per Autocycler read subset |
| `autocycler_min_reads_subset` | `15` | Minimum reads per Autocycler subset |
| `autocycler_max_contigs` | `250` | Maximum contigs accepted by Autocycler |
| `autocycler_assemblers` | `null` | Explicit assembler list (`null` selects the recommended combination for each read type) |
| `assembly_filter_mode` | `auto` | Filter mode: `auto`, `circular_only`, `diamond_genes`, `unipartite`, `multipartite`, `all` |
| `min_circle_len` | `800` | Minimum length (bp) for retaining minicircles |
| `min_genes_linear` | `1` | Minimum PCGs required to retain linear contigs |
| `polishing` | `true` | Enable `MEDAKA_POLISH` |
| `medaka_mode` | `cascade` | `cascade` (HAC → SUP), `sup`, `hac`, or `single` |
| `annotator` | `both` | Annotation engine: `both`, `mitos` (*de novo* multi-reference), or `mitofinder` (reference-based) |
| `rotation_annotator` | `mitos` | Primary source when `annotator="both"`: `mitos` or `mitofinder` |
| `mitofinder_sif` | `null` | Optional custom MitoFinder SIF path (`null` → `mitohifi-ont.sif`) |
| `genetic_code` | `5` | Master genetic code (`5` Invertebrate, `2` Vertebrate); inherited by DIAMOND and MITOS2 |
| `diamond_query_gencode` | `null` | DIAMOND genetic code override (`null` inherits `genetic_code`) |
| `mitos_gencode` | `null` | MITOS2 genetic code override (`null` inherits `genetic_code`) |
| `mitos_refseqver` | `Metazoa_RefSeq235` | MITOS2 reference database version |
| `correct_homopolymers` | `true` | Enable BAM pileup-guided homopolymer frameshift curation |
| `min_homopolymer_len` | `3` | Minimum homopolymer run length evaluated |
| `min_read_depth` | `5` | Minimum BAM read depth required to apply an indel edit |
| `depth_min_mapq` | `10` | Minimum MAPQ in `CALCULATE_DEPTH` (automatic fallback to `0`) |
| `rotate_assembly` | `true` | Enable `ROTATE_ASSEMBLY` |
| `rotation_gene` | `trnF` | Rotation anchor (unipartite to `trnF`; multipartite rotates target contig only) |
| `diamond_min_pident` | `30` | Minimum percent identity in `FILTER_DIAMOND` |
| `diamond_min_length` | `30` | Minimum alignment length (aa) in `FILTER_DIAMOND` |
| `filter_iqr_outliers` | `false` | Enable IQR identity outlier filtering in `FILTER_DIAMOND` |
| `enable_nanoplot` | `false` | Run `RUN_NANOPLOT` on initial reads |
| `max_cpus` / `max_memory` / `max_time` | Host CPUs / `64.GB` / `72.h` | Global caps; heavy steps bound threads (`Math.min(16, max_cpus)` or `Math.min(8, max_cpus)`) |
| `clean_work` | `false` | Delete dedicated run work subdirectory on clean completion |

#### Autocycler Assemblers & Tested Read-Type Suggestions

**Autocycler** can run with **all assemblers** included in the container via `--autocycler_assemblers`:
`canu`, `flye`, `hifiasm`, `ilesta`, `lja`, `metamdbg`, `miniasm`, `myloasm`, `nextdenovo`, `plassembler`, `raven`, `redbean`.

To **shorten runtimes while preserving high consensus accuracy**, when `autocycler_assemblers = null` (default), the pipeline automatically selects one of the following **tested combinations by read type**:
- **PacBio HiFi**: `myloasm,flye,miniasm,raven`
- **ONT HQ (Q20+ / R10)**: `miniasm,hifiasm,flye,redbean`
- **ONT raw (R9)**: `miniasm,raven,canu`
- **PacBio raw (CLR)**: `flye,raven,canu,redbean`

---

<a id="en-layout"></a>
### 7. Repository Layout & Deliverables

#### Repository Structure

```text
mito_nextflow/
├── main.nf                           # DSL2 orchestration entrypoint (v1.1.0)
├── nextflow.config                   # Parameters, profiles, DOCKER_IMAGES & auto-binds
├── WORKFLOW.md                       # Detailed technical workflow (global + 6 stages)
├── README.md                         # Bilingual documentation (ES / EN) + HTML / PDF
├── AGENTS.md                         # Architectural guide & coding rules for AI agents
├── DEVELOPMENT_AND_TESTS.md          # Offline utilities, benchmarks & unit tests registry
├── flowchart_modificado.md           # Full Mermaid flowchart (ES)
├── flowchart_modificado_en.md        # Full Mermaid flowchart (EN)
├── config/samples.tsv                # Input sample sheet
├── docs/images/                      # 8 nf-metro maps (.mmd, .svg, .png, _interactive.html)
├── bin/                              # Pipeline Python/Bash helper scripts & CLI tools
├── modules/local/                    # 25 atomic Nextflow DSL2 modules (.nf)
├── scripts/                          # SRA/GSA mining, cohort scripts & render_pipeline_flowchart.py
├── tests/test_core_pipeline_scripts.py # Automated regression unit test suite
└── resources/                        # singularity/ (18 SIFs), databases/ (.dmnd), mitos_db/
```

#### Per-Sample Deliverables (`results/<clado_dir>/<sample_id>/`)

| Subdirectory / File | Key Contents |
| :--- | :--- |
| `read_stats/` | `{sample_id}_initial_read_stats.{pdf,tsv}`, `{sample_id}_filtered_read_stats.{pdf,tsv}`, pre/post comparison & optional `nanoplot/` |
| `diamond/` | `{sample_id}.outfmt6`, Q40 filtered MT reads (`mt_{sample_id}.fq.gz`), boxplot, UpSet plot & per-read PCG counts |
| `assembly/` | Raw `assembly.fasta` and `assembly.gfa` from Autocycler, Hifiasm, or Flye |
| `filtered_assembly/` | Filtered `filtered_assembly.fasta` / `.gfa`, `assembly_topology.json`, and **`bandage_info.txt`** |
| `circularization/` | Self-alignment PAF and circularization audit report |
| `polishing/` | Medaka consensus (`polished_assembly.fasta`) |
| `mitos_annotation/` | MITOS2 annotation (`result.gff`, `result.bed`, `result.gb`, `result.faa`, `result.fas`) |
| `mitofinder_annotation/` | Multi-contig MitoFinder annotation (`*_mitofinder.{gff,gb,faa,...}`) |
| `homopolymer_curation/` | Draft BAM, repaired indels table (`*_homopolymer_corrections.tsv`), **`VCFv4.2`**, and curated re-annotation (if `count > 0`) |
| `rotated/` | Final `trnF`-rotated mitogenome (`FASTA`, `BED`, `GFF3`, `GB`), **`{sample_id}_rotation_info.json`**, and **`{sample_id}_peptides.fasta`** |
| `annotation_comparison/` | **`{sample_id}_annotation_comparison.tsv`** & summary (MITOS2 vs MitoFinder vs RefSeq) |
| `gene_order/` | Synteny & gene-order check relative to `trnF` |
| `depth/` | Final sorted/indexed BAM, depth profile (`-Q 10`), primary mapped-read count (`-F 2308`), and assembly statistics |
| `gbdraw/` | Publication-ready circular plot (`{sample_id}_mitogenome_plot.png` 3× and `.svg`) |
| `reference_comparison/`, `dnadiff/`, `nucdiff/` | `minimap2 --MD` alignment, identity/coverage summary, MUMmer4 SNPs/indels, and NucDiff SVs |
| `host_mapping/` | Optional diagnostic mapping against the host mitogenome (sorted BAM + stats) |
| `{sample_id}_final_report.{txt,pdf}` | Consolidated executive report integrating assembly metrics, topology, rotation, homopolymers, and dual annotation comparison |
| `results/pipeline_info/{run_id}/` | `execution_timeline.html`, `execution_report.html`, `execution_trace.tsv`, and `pipeline_dag.html` |

---

<a id="en-methodology"></a>
### 8. Methodological Notes & Quality Control

- **Depth & read-count rigor**: to avoid double-counting supplementary (`0x800`) or secondary (`0x100`) alignments, `COUNT_MAPPED_READS` uses `samtools view -F 2308`, while `CALCULATE_DEPTH` enforces `MAPQ >= 10` (`-Q 10`, with automatic fallback to `-Q 0` if filtered coverage is empty).
- **Evidence-backed homopolymer curation**: CDS frameshift edits are applied only when real BAM pileup evidence across the homopolymer run ($\ge 3$ bp, depth $\ge 5\times$) exceeds `--min-indel-frac`. On minus-strand genes, the inserted base is reverse-complemented prior to writing the curated FASTA and `VCFv4.2` record.
- **Multipartite rotation invariant**: in multipartite mitogenomes (common in *Globodera* and basal nematode clades), for every contig $c_i \neq c_{\text{target}}$, coordinates remain invariant ($x' = x$), preserving annotations intact without rotating non-target minicircles.
- **Concurrency & resilience**: heavy steps cap CPU allocation (`Math.min(16, params.max_cpus)` for DIAMOND/assemblers; `Math.min(8, params.max_cpus)` for Minimap2/MITOS2/MitoFinder/Medaka); remote downloads (`DOWNLOAD_ENA`, `DOWNLOAD_SRA`, `DOWNLOAD_REFERENCE_MITOGENOME`, `DOWNLOAD_HOST_MITOGENOME`) throttle concurrency via `maxForks = 2` with automatic retries.
- **Automated testing & reproducibility**: verify core Python script invariants in seconds via:
  ```bash
  singularity exec -B . resources/singularity/mitos.sif \
      python3 -m unittest discover -s tests -p "test_core_pipeline_scripts.py" -v
  ```
