# Suite de Scripts: Minería, Preparación, Análisis de Cohorte y Gráficos para `mito_nextflow`

Conjunto de herramientas modulares en Python y Bash ubicadas en `scripts/` para la consulta masiva en repositorios internacionales (**NCBI-SRA** y **CNCB-GSA**), generación de tablas `samples.tsv` compatibles con **`mito_nextflow` v1.1.0**, análisis estadístico de cohortes de mitogenomas y renderizado de figuras de póster.

---

## Ubicación y Estructura

Todos los scripts residen en el directorio `scripts/` relativo a la raíz del repositorio `mito_nextflow`:

```text
scripts/
├── nematode_taxonomy.py            # Clasificador taxonómico (Clados 1-5 + Clado C) basado en NCBI Taxonomy
├── taxonomy_cache.json             # Caché local de linajes oficiales de NCBI Taxonomy
├── 1_fetch_nematode_longreads.py   # Consulta masiva, deduplicación e historial incremental (SRA + GSA)
├── 2_generate_mito_samplesheet.py  # Generador de samples.tsv (orden por especie, batching y alertas)
├── 3_summarize_metadata_plots.py   # Dashboard gráfico (PNG/PDF 300 DPI) y reporte de sesgos
├── generate_farm22_batches.py      # Generador de lotes de ejecución distribuidos para HPC (Sanger Farm22/LSF)
├── run_batch_farm22.sh             # Lanzador de lotes en clúster LSF
├── analyze_mito_cohort.py          # Agregador de métricas de cohorte sobre resultados de mito_nextflow
├── plot_mito_cohort.py             # Gráficos comparativos multi-especie de la cohorte ensamblada
├── run_mitophast_phylogeny.sh      # Pipeline auxiliar de filogenómica mitocondrial (MitoPhAST)
├── render_pipeline_flowchart.py    # Generador de diagramas de arquitectura 300 DPI (ES / EN)
├── generate_poster_pptx.py         # Generador automatizado de póster científico (PPTX)
├── build_presentation_deck.py      # Generador de diapositivas técnicas
├── export_poster_pdf.ps1           # Exportador auxiliar de póster a PDF en Windows
├── run_all.sh                      # Runner integral para el flujo de minería y preparación
└── README.md                       # Documentación de uso
```

---

## 1. Consulta y Minería Incremental (`1_fetch_nematode_longreads.py`)

Consulta directamente las APIs de **NCBI Entrez** (`esearch` + `efetch` en SRA) y el **Genome Sequence Archive (CNCB-NGDC)** mediante BIG Search y `getRunInfo`.

### Características Principales
- **Búsqueda Incremental y Persistencia**: Guarda la fecha de la última consulta en `.nematoda_longreads_metadata.tsv.state.json`. En corridas posteriores consulta solo corridas nuevas o modificadas (usar `--force-refresh` para refresco histórico completo).
- **Filtro estricto de ADN**: Solo corridas genómicas (`LibrarySource = GENOMIC`), excluyendo metagenomas y ARN.
- **Tecnologías de lectura larga**: PacBio SMRT (`PACBIO_SMRT`) y Oxford Nanopore (`OXFORD_NANOPORE`).
- **Deduplicación rigurosa**: Unifica registros INSDC replicados en GSA con etiqueta `BOTH` (`repository_source`: `NCBI_SRA`, `CNCB_GSA` o `BOTH`).
- **Clasificación taxonómica oficial (`nematode_taxonomy.py`)**: Resuelve el linaje de cada `TaxID` contra NCBI Taxonomy asignando los clados de Blaxter et al. (1998) (`Clado 1` Dorylaimia, `Clado 2` Enoplia/Triplonchida/Monhysterida, `Clado 3` Spirurina, `Clado 4` Tylenchina, `Clado 5` Rhabditina) así como el soporte extendido para **`clado_C`** (Chromadoria basales / Plectida / Desmodorida / Araeolaimida, referencia *Plectus aquatilis* `KX017524.1`).

### Uso
```bash
# Búsqueda incremental (o completa inicial)
python3 scripts/1_fetch_nematode_longreads.py -o ../nematoda_longreads_metadata.tsv

# Refresco histórico completo
python3 scripts/1_fetch_nematode_longreads.py --force-refresh -o ../nematoda_longreads_metadata.tsv
```

---

## 2. Generación de Tablas `samples.tsv` (`2_generate_mito_samplesheet.py`)

Transforma los metadatos crudos en tablas `samples.tsv` listas para `mito_nextflow`:

1. **Ordenamiento por Especie**: Agrupa corridas de la misma especie para maximizar la reutilización de referencias mitocondriales.
2. **Clasificación de Plataforma y Tipo de Dato**:
   - **PacBio**: `hifi` (Revio, Sequel II/IIe CCS) vs `pacbio-raw` (RS II / Sequel CLR).
   - **Oxford Nanopore**: `nano-hq` (PromethION, GridION, P2 Solo, química R10/Q20+) vs `nano-raw` (MinION R9 / lecturas crudas).
3. **Validación de `LibraryStrategy`**: Mantiene activas filas `WGS`/`WGA` y comenta con `#` otras estrategias (`AMPLICON`, `RNA-Seq`, `OTHER`) emitiendo una advertencia en consola.
4. **Particionado por Lotes**: `-n 0` genera una sola tabla consolidada; `-n <N>` genera lotes `samples_batch_001.tsv`... más `batches_manifest.tsv`.
5. **Base de Datos DIAMOND**: Permite especificar `--dmnd <archivo.dmnd>` o dejar vacío para que `mito_nextflow` resuelva automáticamente `resources/databases/clado_X_pcgs.dmnd` (con fallback a `nematoda_all_clades_pcgs.dmnd`).

### Uso
```bash
python3 scripts/2_generate_mito_samplesheet.py \
    -i ../nematoda_longreads_metadata.tsv \
    -o config/samples_mito_nextflow.tsv \
    --dmnd resources/databases/nematoda_all_clades_pcgs.dmnd \
    -n 0
```

---

## 3. Resumen de Metadatos y Gráficos (`3_summarize_metadata_plots.py`)

Genera alertas de sesgos taxonómicos, un dashboard gráfico de 6 paneles a 300 DPI (PNG/PDF), un informe `resumen_nematodos_longreads.md` y tablas `resumen_clados.tsv`, `resumen_especies.tsv` y `resumen_plataformas.tsv`.

```bash
singularity exec -B . resources/singularity/matplotlib.sif \
    python3 scripts/3_summarize_metadata_plots.py \
    -i ../nematoda_longreads_metadata.tsv \
    -o ../reporte_longreads_nematodos/
```

---

## 4. Análisis de Cohorte, Lotes HPC y Diagramas de Arquitectura

### Análisis y visualización de cohorte (`analyze_mito_cohort.py` y `plot_mito_cohort.py`)
Recopilan métricas finales de múltiples corridas de `mito_nextflow` (longitudes, cobertura, PCGs anotados, topología unipartita/multipartita, comparativas MITOS2 vs MitoFinder y distancias contra RefSeq) y generan gráficos resumen de cohorte.

### Generación de lotes para HPC (`generate_farm22_batches.py` y `run_batch_farm22.sh`)
Dividen listas grandes de muestras en sub-lotes balanceados y generan scripts de envío para clústeres LSF (`-profile lsf`).

### Diagrama de arquitectura del pipeline (`render_pipeline_flowchart.py`)
Genera los diagramas de arquitectura de 6 etapas en alta resolución (300 DPI) en español e inglés (`scripts/poster_assets/pipeline_flowchart_es.png` y `pipeline_flowchart_en.png`) reflejando `mito_nextflow` v1.1.0:

```bash
singularity exec -B . resources/singularity/matplotlib.sif \
    python3 scripts/render_pipeline_flowchart.py
```

---

## 5. Ejecución Integral del Flujo de Minería

```bash
bash scripts/run_all.sh
```
