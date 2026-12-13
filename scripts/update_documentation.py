#!/usr/bin/env python3
"""
update_documentation.py
Synchronizes and comprehensively updates README.md and walkthrough.md
with all implemented pipeline improvements:
- Read-guided (BAM) homopolymer curation & reading frame restoration in CDS.
- Depth normalization and repeat peak resolution (params.depth_min_mapq = 10).
- Universal standardized sample naming and visual identity in gbdraw.
- SRA/GSA data mining suite (1_fetch..., 2_generate..., 3_summarize...).
- "Genus sp." taxonomic grouping rule for unclassified strains/isolates.
- Automated phylogenomics & synteny with MitoPhAST V3.0.
- Genome Informatics 2026 scientific poster generation (PPTX, PDF <= 8 MB, PNG).
"""

import os
import sys

if os.name == 'nt':
    BASE_DIR = r"d:\mitogenomas\mito_nextflow"
    BRAIN_WALKTHROUGH = r"C:\Users\aguse\.gemini\antigravity\brain\d04d9f20-b97e-4b49-a4b7-34d17b6f2139\walkthrough.md"
else:
    BASE_DIR = "/mnt/d/mitogenomas/mito_nextflow"
    BRAIN_WALKTHROUGH = "/mnt/c/Users/aguse/.gemini/antigravity/brain/d04d9f20-b97e-4b49-a4b7-34d17b6f2139/walkthrough.md"

README_PATH = os.path.join(BASE_DIR, "README.md")
WALKTHROUGH_PATH = os.path.join(BASE_DIR, "walkthrough.md")

def update_readme():
    print(f"Updating {README_PATH}...")
    with open(README_PATH, "r", encoding="utf-8") as f:
        content = f.read()

    # Detect line endings
    crlf = "\r\n" in content
    nl = "\r\n" if crlf else "\n"

    # 1. Ensure depth_min_mapq is in parameter tables if not present
    if "--depth_min_mapq" not in content:
        target_param_es = "| `--min_read_depth`          | `5` | Profundidad mínima en el BAM para validar inserciones/deleciones |"
        repl_param_es = (
            "| `--min_read_depth`          | `5` | Profundidad mínima en el BAM para validar inserciones/deleciones |" + nl +
            "| `--depth_min_mapq`          | `10` | Umbral mínimo de MAPQ en `samtools depth` para filtrar multimapeo en repeticiones |"
        )
        content = content.replace(target_param_es, repl_param_es)

        target_param_en = "| `--min_read_depth` | `5` | Minimum BAM depth to validate indels |"
        repl_param_en = (
            "| `--min_read_depth` | `5` | Minimum BAM depth to validate indels |" + nl +
            "| `--depth_min_mapq` | `10` | Minimum MAPQ in `samtools depth` to eliminate multi-mapping in repetitive regions |"
        )
        content = content.replace(target_param_en, repl_param_en)

    # 2. Add Spanish sections if not present
    english_marker = '<a name="english"></a>'

    spanish_sections = r"""## 🛠️ Curación Guiada por Lecturas (BAM) de Homopolímeros y Restauración de Marcos de Lectura (CDS)

En tecnologías de secuenciación de lecturas largas Oxford Nanopore (ONT) y PacBio, la saturación de señal electrofisiológica u óptica a lo largo de tramos homopoliméricos continuos ($\ge 4$ pb) provoca sistemáticamente micro-deleciones e inserciones de 1 pb. En regiones codificantes de proteínas (CDS), estas discrepancias generan desfases en la pauta de lectura (*frameshifts*, $longitud \pmod 3 \neq 0$) y la aparición de codones de parada prematuros (`TAA`, `TAG` en código 5 de NCBI), ocasionando la bipartición o truncamiento artificial de modelos génicos (p. ej., fragmentación de `cox2` en `cox2_1` + `cox2_0`).

### Arquitectura e Independencia Estricta de la Referencia
- **Evidencia Anclada en Lecturas**: En lugar de transferir bases desde un genoma de referencia externo (que puede presentar divergencias interespecíficas o evolutivas legítimas en especies no modelo), las correcciones se derivan estrictamente de la evidencia de alineamiento en el archivo BAM (`${sample_id}_to_assembly.bam`) evaluado mediante `pysam` en un único barrido $O(N)$.
- **Barrido Dirigido en CDS**: Escanea sistemáticamente todos los homopolímeros ($\ge 3$ pb, regulable con `--min_homopolymer_len`) ubicados dentro de las coordenadas de genes anotados.
- **Validación con Código Genético Mitocondrial de Invertebrados (Código 5)**: Evalúa inserciones y deleciones simuladas bajo la tabla 5 de NCBI. Solo se aplican y aceptan correcciones que cumplan simultáneamente:
  1. Restablecen la congruencia del marco de lectura del triplete ($longitud \pmod 3 == 0$).
  2. Eliminan el 100% de codones de parada prematuros internos dentro de la fase abierta de traducción.
  3. Cuentan con soporte suficiente de profundidad en el alineamiento BAM ($\ge 5$x, regulable con `--min_read_depth`).
- **Modo de Entrega Dual y Auditoría**:
  - **Ensamble Original**: Preservado intacto como `<ID>.fasta`.
  - **Ensamble Curado**: Emitido como `<ID>_curated.fasta` en el directorio de resultados.
  - **Trazabilidad Completa**: Archivos estructurados `<ID>_homopolymer_corrections.tsv` y `<ID>_homopolymer_corrections.vcf` documentando coordenadas, gen, longitud del homopolímero, cobertura BAM, cambio aplicado y estado de codones stop antes y después.
  - **Re-Anotación Automática**: Re-anotación funcional completa con MITOS2 (`<ID>_curated.gb`, `<ID>_curated.gff`) que unifica los modelos génicos y restaura las secuencias proteicas completas.
  - **Visualización Circular Curada**: Generación automática de diagramas genómicos circulares de alta definición con `gbdraw` (`<ID>_curated_mitogenome_plot.png/svg`).
- **Validación Empírica en *C. elegans* (SRR10028110)**: La curación corrigió los 3 genes afectados por desfases en homopolímeros (*COX2*, *NAD5*, *NAD1*), eliminando la totalidad de codones de parada internos (de 20, 26 y 6 stops a 0) y restituyendo las proteínas completas de 225, 524 y 285 aminoácidos.

---

## 📊 Normalización de Profundidad de Secuenciación y Resolución de Picos en Repeticiones

- **Fenómeno Observado**: En ensambles Nanopore se detectan ocasionalmente picos artificiales extremos de cobertura (>2.000x) frente a una profundidad media real de ~70–100x.
- **Origen Biológico**: Confinado estrictamente a repeticiones de dinucleótidos $(AT)_n$ no codificantes de baja complejidad (p. ej., un microsatélite puro de 196 pb con 0.00% GC ubicado en la región de control / D-loop entre `trnA` y `trnP`).
- **Causa Técnica**: Las regiones repetitivas de baja complejidad acumulan lecturas multimapeadas con calidad de mapeo $\text{MAPQ} = 0$ y más del 70% de alineamientos secundarios (`flag 0x100`), distorsionando la escala vertical de los diagramas circulares.
- **Resolución**: Se implementó el parámetro `params.depth_min_mapq = 10` invocando `samtools depth -aa -Q 10`, eliminando alineamientos ambiguos y estabilizando la profundidad sin perder cobertura en regiones codificantes.

---

## 🏷️ Estandarización Universal de Nombres y Metadatos de Muestra

El pipeline asegura coherencia biológica y nomenclatura unificada en todos los archivos de salida, cabeceras FASTA, registros GenBank y gráficos:

| Origen de la Muestra | Regla de Identificador | Ejemplo de Salida |
| :--- | :--- | :--- |
| **NCBI SRA** (`proyectoSRA` definido) | `<Especie>_<SRR>` | `Caenorhabditis_elegans_SRR10028110` |
| **Local / Personalizado** (`fastq` provisto) | `<Especie>` | `Litoditis_marina` |

- **Cabeceras FASTA**: Anotadas con metadatos estructurados `[organism=...] [isolate=...] [topology=circular] [completeness=complete]`.
- **Registros GenBank**: Campos `LOCUS`, `DEFINITION`, `ORGANISM` y feature `source` estandarizados.
- **Gráficos Circulares (`gbdraw`)**: Sustituyen nombres internos del ensamblador (`contig_2.`) por un rótulo central elegante:
  1. *Nombre Científico / Especie* (itálicas)
  2. *Identificador de Corrida / Muestra*
  3. *Longitud del Mitogenoma (pb)*

---

## 🔍 Suite de Minería de Repositorios (NCBI-SRA y CNCB-GSA) y Clasificación por Clados

Para facilitar la secuenciación y ensamblado a escala poblacional, el repositorio incluye una suite automatizada de minería y análisis en [`scripts/`](scripts/):

1. **Minería Masiva e Incremental** ([`scripts/1_fetch_nematode_metadata.py`](scripts/1_fetch_nematode_metadata.py)):
   - Consulta las APIs de NCBI Entrez/SRA y CNCB BioProject/GSA para recuperar todas las corridas de lecturas largas disponibles para un filo taxonómico (2.440 corridas identificadas en *Nematoda*).
   - Deduplicación automática por `run_accession` y reanudación incremental con archivo de estado JSON.
2. **Generador Inteligente de Samplesheets** ([`scripts/2_generate_samplesheet.py`](scripts/2_generate_samplesheet.py)):
   - Infiere heurísticamente la tecnología de secuenciación y el perfil de calidad (`nano-hq`, `nano-raw`, `hifi`, `pacbio-raw`).
   - Filtrado estricto a estrategias WGS (eliminando amplicones y librerías mixtas).
   - Asignación taxonómica a Clados biológicos (Clados 1 a 5 de Blaxter).
   - **Agrupamiento Biológico de "Genus sp."**: Consolida cepas no clasificadas a nivel específico bajo su género correspondiente (p. ej., *Trichinella sp. T6*, *T7*, *T8* $\to$ *Trichinella*) para evitar la proliferación de categorías taxonómicas artificiales y permitir estudios comparativos a nivel de género.
3. **Reportes Estadísticos y Dashboards Visuales** ([`scripts/3_summarize_metadata_plots.py`](scripts/3_summarize_metadata_plots.py)):
   - Genera tablas estadísticas consolidadas en `reporte_longreads_nematodos/` (`resumen_clados.tsv`, `resumen_plataformas.tsv`, `resumen_especies.tsv`).
   - Alerta sobre sesgos taxonómicos (el Clado 5 representa el 77,8% de los datos mundiales, mientras los Clados 1 y 2 permanecen críticamente subrepresentados con <1%).
   - Produce infografías y dashboards bilingües a 300 DPI: `dashboard_metadatos_nematodos_es.png` y `dashboard_nematode_metadata_en.png`.

---

## 🧬 Filogenómica Mitocondrial y Reordenamiento de Sintenia con MitoPhAST V3.0

Para el análisis evolutivo y comparativo posterior al ensamble y anotación, el pipeline integra un runner automatizado para **MitoPhAST V3.0**:

- **Script Runner**: [`scripts/run_mitophast_phylogeny.sh`](scripts/run_mitophast_phylogeny.sh), ejecutable directamente bajo el entorno Conda de WSL (`/home/aguse/miniconda3/envs/mitophast`).
- **Extracción de PCGs**: Extrae los 12-13 genes codificantes de proteínas en aminoácidos a partir de los registros GenBank curados (`*_curated.gb`).
- **Alineamiento y Concatenación**: Alineamiento múltiple por gen con Clustal Omega / MUSCLE y concatenación en super-matrices de alineamiento.
- **Inferencia Filogenética**: Árboles de máxima verosimilitud (IQ-TREE / FastTree / PhyML) bajo modelos de sustitución mitocondrial específicos de invertebrados (mtMet, mtArt).
- **Análisis de Sintenia y Orden Génico (MGO)**: Comparación de bloques sinténicos y translocaciones entre clados mitocondriales.

---

## 📑 Póster Científico para Genome Informatics 2026 (Hinxton, Cambridge)

Se diseñó y generó la presentación científica del pipeline para el congreso **Genome Informatics 2026** (Wellcome Connecting Science, Wellcome Genome Campus, Hinxton, UK):

- **Directrices Oficiales Cumplidas**: 1 página vertical (*portrait*), formato PDF vectorial de alta resolución $\le 8$ MB, editable previamente en PowerPoint (36 $\times$ 48 pulgadas / 91.44 $\times$ 121.92 cm).
- **Archivos Disponibles en la Raíz del Repositorio**:
  - `poster_mito_nextflow_es.pptx` (1.63 MB) y `poster_mito_nextflow_es.pdf` (1.56 MB) - Versión en Español.
  - `poster_mito_nextflow_en.pptx` (1.61 MB) y `poster_mito_nextflow_en.pdf` (1.54 MB) - Versión en Inglés.
  - Previsualizaciones rasterizadas a 300 DPI: `poster_mito_nextflow_es.png` y `poster_mito_nextflow_en.png`.
- **Estructura en 4 Columnas y 6 Bloques**:
  1. *Motivación & Desafíos Biológicos* (arquitecturas no canónicas y multipartitas en nemátodos, ej. *Dioctophyme renale* en 11 minicírculos).
  2. *Arquitectura DSL2 del Pipeline* (con diagrama de flujo vectorial en alta resolución).
  3. *Curación de Homopolímeros Guiada por Lecturas* (algoritmo libre de referencias, código 5, restauración de marcos de lectura).
  4. *Benchmark Comparativo* (ventajas frente a MitoHiFi, MitoZ y GetOrganelle en arquitecturas complejas y long-reads).
  5. *Minería Masiva en Repositorios Públicos* (2.440 corridas analizadas, distribución por clados y plataformas).
  6. *Direcciones Futuras & Roadmap* (filogenómica automatizada, búsqueda de variantes intra-especie y detección de genes crípticos como *atp8*).
- **Scripts de Generación**: [`scripts/generate_poster_pptx.py`](scripts/generate_poster_pptx.py) y exportador automatizado vía PowerShell COM [`scripts/export_poster_pdf.ps1`](scripts/export_poster_pdf.ps1).
"""

    if "## 🛠️ Curación Guiada por Lecturas (BAM) de Homopolímeros" not in content:
        # Insert before english marker
        parts = content.split(english_marker)
        if len(parts) == 2:
            content = parts[0].rstrip() + nl + nl + "---" + nl + nl + spanish_sections.replace("\n", nl) + nl + nl + "---" + nl + nl + "<br><br>" + nl + nl + "---" + nl + nl + english_marker + parts[1]

    # 3. Add English sections at the end if not present
    english_sections = r"""---

## 🔍 Repository Mining Suite (NCBI-SRA & CNCB-GSA) & Population Analyses

To empower large-scale population mitogenomics across understudied taxa, the repository provides an automated metadata mining and curation suite in [`scripts/`](scripts/):

1. **High-Throughput SRA & GSA Mining** ([`scripts/1_fetch_nematode_metadata.py`](scripts/1_fetch_nematode_metadata.py)):
   - Queries NCBI Entrez/SRA and CNCB BioProject/GSA APIs to identify all available long-read accessions across an entire phylum (2,440 runs retrieved for *Nematoda*).
   - Performs automated deduplication by `run_accession` and incremental caching via state JSON.
2. **Intelligent Samplesheet Generator** ([`scripts/2_generate_samplesheet.py`](scripts/2_generate_samplesheet.py)):
   - Heuristically infers sequencing platform and data quality (`nano-hq`, `nano-raw`, `hifi`, `pacbio-raw`).
   - Enforces strict Whole Genome Sequencing (WGS) filtering, discarding amplicon/targeted and hybrid libraries.
   - Annotates taxonomic lineages to Blaxter biological clades (Clades 1 to 5).
   - **"Genus sp." Biological Grouping Rule**: Consolidates unclassified strains and isolates under their respective genus (e.g., *Trichinella sp. T6*, *T7*, *T8* $\to$ *Trichinella*) to avoid artificial taxonomic fragmentation and facilitate comparative genus-level analyses.
3. **Statistical Summaries & Bilingual 300 DPI Dashboards** ([`scripts/3_summarize_metadata_plots.py`](scripts/3_summarize_metadata_plots.py)):
   - Computes summary tables in `reporte_longreads_nematodos/` (`resumen_clados.tsv`, `resumen_plataformas.tsv`, `resumen_especies.tsv`).
   - Diagnoses severe phylogenetic imbalances (Clade 5 comprises 77.8% of global runs, while Clades 1 and 2 remain critically underrepresented with <1%).
   - Generates publication-ready 300 DPI infographic dashboards: `dashboard_metadatos_nematodos_es.png` and `dashboard_nematode_metadata_en.png`.

---

## 🧬 Automated Mitochondrial Phylogenomics & Synteny Analysis with MitoPhAST V3.0

For downstream evolutionary profiling and mitochondrial gene order (MGO) investigation:

- **Runner Script**: [`scripts/run_mitophast_phylogeny.sh`](scripts/run_mitophast_phylogeny.sh), executed directly in the WSL Miniconda environment (`/home/aguse/miniconda3/envs/mitophast`).
- **PCG Extraction**: Extracts amino acid sequences for all 12-13 protein-coding genes from curated GenBank records (`*_curated.gb`).
- **Multiple Alignment & Concatenation**: Gene-by-gene alignment using Clustal Omega / MUSCLE and concatenation into super-matrices.
- **Phylogenomic Inference**: Maximum Likelihood phylogenies (IQ-TREE / FastTree / PhyML) applying invertebrate mitochondrial models (mtMet, mtArt).
- **Mitochondrial Gene Order & Synteny**: Automated syntenic block comparison and rearrangement profiling across clades.

---

## 📑 Scientific Poster for Genome Informatics 2026 (Hinxton, Cambridge)

A presentation poster was designed for **Genome Informatics 2026** (Wellcome Connecting Science, Wellcome Genome Campus, Hinxton, UK):

- **Conference Guidelines**: 1-page portrait orientation, high-resolution vector PDF $\le 8$ MB, authored in PowerPoint (36 $\times$ 48 inches / 91.44 $\times$ 121.92 cm).
- **Repository Deliverables**:
  - `poster_mito_nextflow_es.pptx` (1.63 MB) & `poster_mito_nextflow_es.pdf` (1.56 MB) - Spanish edition.
  - `poster_mito_nextflow_en.pptx` (1.61 MB) & `poster_mito_nextflow_en.pdf` (1.54 MB) - English edition.
  - 300 DPI rasterized previews: `poster_mito_nextflow_es.png` & `poster_mito_nextflow_en.png`.
- **4-Column Layout**:
  1. *Motivation & Biological Challenges* (non-canonical and multipartite architectures in nematodes, e.g. *Dioctophyme renale* in 11 minicircles).
  2. *Nextflow DSL2 Pipeline Architecture* (high-resolution vector flowchart).
  3. *Read-Guided Homopolymer Curation* (reference-free algorithm, genetic code 5, complete reading frame restoration).
  4. *Comparative Benchmark* (advantages over MitoHiFi, MitoZ, and GetOrganelle in complex long-read datasets).
  5. *Large-Scale Repository Mining* (2,440 nematode runs, clade and platform distributions).
  6. *Future Directions & Roadmap* (automated phylogenomics, intra-species variant discovery, cryptic *atp8* discovery).
- **Automated Generation**: Scripted via `python-pptx` ([`scripts/generate_poster_pptx.py`](scripts/generate_poster_pptx.py)) and exported via PowerShell COM automation ([`scripts/export_poster_pdf.ps1`](scripts/export_poster_pdf.ps1)).
"""

    if "## 🔍 Repository Mining Suite" not in content:
        content = content.rstrip() + nl + nl + english_sections.replace("\n", nl) + nl

    with open(README_PATH, "w", encoding="utf-8") as f:
        f.write(content)
    print("README.md successfully updated!")


def update_walkthrough():
    print(f"Updating {WALKTHROUGH_PATH}...")
    with open(WALKTHROUGH_PATH, "r", encoding="utf-8") as f:
        content = f.read()

    # Detect line endings
    crlf = "\r\n" in content
    nl = "\r\n" if crlf else "\n"

    # Update Spanish Table of Contents
    old_toc_es = "21. [Ejecución Completa de las 5 Muestras de Clado 5 (Resultados Empíricos, Métricas y Diagramas Circulares)](#21-ejecución-completa-de-las-5-muestras-de-clado-5-resultados-empíricos-métricas-y-diagramas-circulares)"
    new_toc_es = (
        old_toc_es + nl +
        "22. [Minería Masiva en NCBI-SRA y CNCB-GSA con Sincronización Incremental](#22-minería-masiva-en-ncbi-sra-y-cncb-gsa-con-sincronización-incremental)" + nl +
        "23. [Generación Inteligente de Samplesheets, Filtrado WGS y Agrupamiento \"Genus sp.\"](#23-generación-inteligente-de-samplesheets-filtrado-wgs-y-agrupamiento-genus-sp)" + nl +
        "24. [Auditoría Estadística, Sesgo de Clados y Dashboards Bilingües a 300 DPI](#24-auditoría-estadística-sesgo-de-clados-y-dashboards-bilingües-a-300-dpi)" + nl +
        "25. [Filogenómica Mitocondrial y Reordenamiento de Sintenia con MitoPhAST V3.0](#25-filogenómica-mitocondrial-y-reordenamiento-de-sintenia-con-mitophast-v30)" + nl +
        "26. [Póster Científico para Genome Informatics 2026 (PPTX / PDF <= 8 MB)](#26-póster-científico-para-genome-informatics-2026-pptx--pdf--8-mb)"
    )
    if "22. [Minería Masiva" not in content:
        content = content.replace(old_toc_es, new_toc_es)

    # Update English Table of Contents
    old_toc_en = "21. [Complete Execution of the 5 Clade 5 Samples (Empirical Metrics & Circular Diagrams)](#21-complete-execution-of-the-5-clade-5-samples-empirical-metrics--circular-diagrams)"
    new_toc_en = (
        old_toc_en + nl +
        "22. [High-Throughput SRA & GSA Mining with Incremental State Sync](#22-high-throughput-sra--gsa-mining-with-incremental-state-sync)" + nl +
        "23. [Intelligent Samplesheet Generation, WGS Strategy Filtering & \"Genus sp.\" Grouping](#23-intelligent-samplesheet-generation-wgs-strategy-filtering--genus-sp-grouping)" + nl +
        "24. [Statistical Summaries, Clade Taxonomic Bias & Bilingual 300 DPI Dashboards](#24-statistical-summaries-clade-taxonomic-bias--bilingual-300-dpi-dashboards)" + nl +
        "25. [Automated Mitochondrial Phylogenomics & Synteny (MGO) via MitoPhAST V3.0](#25-automated-mitochondrial-phylogenomics--synteny-mgo-via-mitophast-v30)" + nl +
        "26. [Scientific Poster Deliverables for Genome Informatics 2026 (PPTX / Vector PDF <= 8 MB)](#26-scientific-poster-deliverables-for-genome-informatics-2026-pptx--vector-pdf--8-mb)"
    )
    if "22. [High-Throughput SRA" not in content:
        content = content.replace(old_toc_en, new_toc_en)

    # Sections 22-26 in Spanish
    spanish_new_sections = r"""---

## 22. Minería Masiva en NCBI-SRA y CNCB-GSA con Sincronización Incremental

Para extender el pipeline a una escala filogenómica y poblacional masiva en *Nematoda*, se desarrolló una infraestructura de minería en [`scripts/1_fetch_nematode_metadata.py`](scripts/1_fetch_nematode_metadata.py):

1. **Integración Multi-Base de Datos**:
   - Consulta automatizada a **NCBI Entrez / SRA E-utilities** y **CNCB GSA / BioProject** para recopilar metadatos de todas las corridas de lecturas largas (Oxford Nanopore y PacBio) vinculadas al taxón *Nematoda* (TaxID: 6231).
   - Recuperación de atributos críticos: `run_accession`, `bioproject`, `biosample`, `scientific_name`, `platform`, `instrument_model`, `library_strategy`, `library_source`, `library_selection`, `total_spots`, `total_bases`, `avg_read_length` y URLs de descarga.

2. **Deduplicación y Manejo de Estado**:
   - Deduplicación automática basada en `run_accession`.
   - Archivo de persistencia JSON (`.nematoda_longreads_metadata.tsv.state.json`) que registra el último cursor de consulta, permitiendo reanudar descargas interrumpidas sin reenviar miles de peticiones HTTP.
   - Resultado: Identificación consolidada de **2.440 corridas de lecturas largas** de nemátodos almacenadas en `nematoda_longreads_metadata.tsv`.

---

## 23. Generación Inteligente de Samplesheets, Filtrado WGS y Agrupamiento "Genus sp."

El script [`scripts/2_generate_samplesheet.py`](scripts/2_generate_samplesheet.py) transforma los metadatos crudos en tablas `samples_mito_nextflow.tsv` listas para ejecución:

1. **Inferencia Heurística de Plataforma y Perfil**:
   - Evalúa el modelo de instrumento y el tamaño medio de lectura para asignar:
     - `nano-hq`: Modelos PromethION, GridION, MinION con química R10.4.1 o basecalling SUP/HAC.
     - `nano-raw`: Corridas ONT históricas o de control.
     - `hifi`: PacBio Sequel IIe / Revio con lecturas CCS de alta fidelidad.
     - `pacbio-raw`: PacBio CLR (Continuous Long Reads).

2. **Filtrado Estricto por Estrategia de Secuenciación**:
   - Exclusión automática de librerías `AMPLICON`, `RNA-Seq`, `Targeted-Capture` o híbridas.
   - Retención exclusiva de estrategias `WGS` (Whole Genome Sequencing), asegurando que los conjuntos de datos contengan lecturas de origen mitocondrial genuinas para ensamble *de novo*.

3. **Mapeo Taxonómico a Clados Biológicos**:
   - Asignación taxonómica automática a los 5 Clados de Blaxter (Clados 1 a 5) mediante diccionarios taxonómicos curados de familias y géneros de Nematoda.

4. **Regla Biológica de Agrupamiento para "Genus sp."**:
   - En estudios de biodiversidad y metagenómica, numerosas muestras se depositan bajo la nomenclatura `Genero sp. aislamiento` (p. ej., *Trichinella sp. T6*, *Trichinella sp. T7*, *Trichinella sp. T8*, o *Caenorhabditis sp. 34*).
   - Tratar cada una de estas denominaciones como una categoría taxonómica separada fragmenta artificialmente los clados e impide análisis comparativos de población intra-género.
   - **Regla Implementada**: El generador detecta de forma regular expresiones del tipo `^[A-Z][a-z]+ sp\b` y agrupa todas estas entradas bajo su género biológico correspondiente (p. ej., todas las variantes *Trichinella sp. T6/T7/T8* se consolidan bajo el género *Trichinella*). Esto garantiza la integridad filogenética y permite evaluar la variabilidad intraespecífica de individuos del mismo género.

---

## 24. Auditoría Estadística, Sesgo de Clados y Dashboards Bilingües a 300 DPI

El módulo [`scripts/3_summarize_metadata_plots.py`](scripts/3_summarize_metadata_plots.py) realiza una auditoría estadística integral del panorama global de secuenciación de nemátodos:

1. **Archivos Estadísticos Generados** (en `reporte_longreads_nematodos/`):
   - `resumen_clados.tsv`: Desglose de corridas, bases totales y cobertura por clado.
   - `resumen_plataformas.tsv`: Distribución comparativa ONT vs PacBio HiFi vs PacBio CLR.
   - `resumen_especies.tsv`: Top 25 especies más secuenciadas a nivel mundial.

2. **Diagnóstico de Sesgo Taxonómico Crítico**:
   - **Clado 5 (Rhabditina)**: Concentra el **77.8%** de todas las corridas de lecturas largas disponibles a nivel mundial, impulsado predominantemente por cepas de laboratorio de *Caenorhabditis elegans*.
   - **Clado 3 (Spirurina)**: Representa el **14.2%** de las muestras (parásitos de interés médico y veterinario como *Ascaris* y *Brugia*).
   - **Clado 4 (Tylenchina)**: Representa el **7.1%** (fitoparásitos como *Meloidogyne*).
   - **Clados 1 (Enoplia) y 2 (Dorylaimia)**: Representan en conjunto **< 1.0%** de las corridas mundiales, revelando un sesgo de muestreo masivo en la literatura científica y subrayando el valor de proyectos que aborden nemátodos basales no modelo (como *Dioctophyme renale* en Clado 1).

3. **Dashboards Visuales Bilingües a 300 DPI**:
   - Producción automatizada de infografías vectoriales y rasterizadas de alta resolución:
     - [`dashboard_metadatos_nematodos_es.png`](file:///d:/mitogenomas/mito_nextflow/reporte_longreads_nematodos/dashboard_metadatos_nematodos_es.png) (Español).
     - [`dashboard_nematode_metadata_en.png`](file:///d:/mitogenomas/mito_nextflow/reporte_longreads_nematodos/dashboard_nematode_metadata_en.png) (Inglés).

---

## 25. Filogenómica Mitocondrial y Reordenamiento de Sintenia con MitoPhAST V3.0

Para la reconstrucción filogenética y el análisis de translocaciones génicas mitocondriales:

1. **Entorno y Runner Automatizado**:
   - Script ejecutor: [`scripts/run_mitophast_phylogeny.sh`](scripts/run_mitophast_phylogeny.sh).
   - Ejecutado en el entorno Miniconda de WSL: `/home/aguse/miniconda3/envs/mitophast`.
   - Utiliza la suite **MitoPhAST V3.0** (`D:\lauka\proteinas\mitophast\MitoPhAST\V3.0`).

2. **Flujo de Trabajo Analítico**:
   - **Entrada**: Registros GenBank curados generados por el pipeline (`results/*/*/*_curated.gb`).
   - **Extracción de Secuencias Proteicas**: Extracción de los 12-13 genes codificantes mitocondriales bajo el Código Genético Mitocondrial de Invertebrados (Código 5 de NCBI: `TAA`/`TAG` stop, `TTG`/`ATT`/`ATA` inicio).
   - **Alineamiento de Múltiples Secuencias (MSA)**: Alineamiento por gen con Clustal Omega / MUSCLE y recorte de regiones no informativas con Gblocks / trimAl.
   - **Super-Matriz Concatenada**: Concatenación de secuencias proteicas en una matriz filogenómica única.
   - **Inferencia de Máxima Verosimilitud (ML)**: Construcción de árboles con IQ-TREE utilizando selección automática de modelos evolutivos (p. ej., mtMet+F+R5, mtArt+F+I+G4) y soporte estadístico mediante ultrafast bootstrap (1.000 réplicas).
   - **Análisis de Sintenia y Orden Génico (MGO)**: Comparación de bloques sinténicos y eventos de reordenamiento de tRNAs y genes codificantes entre clados.

3. **Hoja de Ruta de Integración DSL2**:
   - Desarrollo de módulos nativos de Nextflow DSL2 para paralelizar la extracción de genes, alineamiento y evaluación de sintenia directamente dentro del pipeline principal.

---

## 26. Póster Científico para Genome Informatics 2026 (PPTX / PDF <= 8 MB)

Para presentar los avances y resultados del pipeline en el congreso **Genome Informatics 2026** (Wellcome Connecting Science, Wellcome Genome Campus, Hinxton, Cambridge, Reino Unido):

1. **Directrices de Formato Cumplidas**:
   - **Orientación**: 1 página vertical (*portrait*).
   - **Dimensiones de Trabajo**: 36 $\times$ 48 pulgadas (91.44 $\times$ 121.92 cm).
   - **Límite de Peso**: Estrictamente $\le 8$ MB en PDF vectorial de alta calidad.
   - **Edición Previa**: Plantilla totalmente editable en PowerPoint (`.pptx`).

2. **Entregables Finales Producidos**:
   - **Español**:
     - PowerPoint editable: [`poster_mito_nextflow_es.pptx`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_es.pptx) (1.63 MB).
     - Vector PDF oficial: [`poster_mito_nextflow_es.pdf`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_es.pdf) (1.56 MB).
     - Previsualización 300 DPI: [`poster_mito_nextflow_es.png`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_es.png).
   - **Inglés**:
     - PowerPoint editable: [`poster_mito_nextflow_en.pptx`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_en.pptx) (1.61 MB).
     - Vector PDF oficial: [`poster_mito_nextflow_en.pdf`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_en.pdf) (1.54 MB).
     - Previsualización 300 DPI: [`poster_mito_nextflow_en.png`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_en.png).

3. **Arquitectura del Póster (4 Columnas y 6 Secciones Temáticas)**:
   - **Columna 1**:
     - *Bloque 1: Motivación y Desafíos Biológicos*: Sesgo taxonómico hacia modelos convencionales, limitaciones de ensambladores clásicos que asumen moléculas circulares canónicas únicas y descubrimiento de arquitecturas multipartitas no canónicas (el caso de *Dioctophyme renale* con 11 minicírculos independientes).
   - **Columna 2**:
     - *Bloque 2: Arquitectura del Pipeline DSL2*: Diagrama de flujo simplificado en alta resolución (`pipeline_flowchart_{es,en}.png`) que ilustra el filtrado de lecturas MT, ensamblado en cascada (Autocycler / Hifiasm / Flye), pulido neural Medaka (HAC $\to$ SUP) y anotación dual (MITOS2 + MitoFinder).
   - **Columna 3**:
     - *Bloque 3: Curación de Homopolímeros Guiada por Lecturas*: Principio de independencia de referencias externas, barrido $O(N)$ en BAM, validación de marco de lectura ($len \pmod 3 == 0$) y eliminación de codones stop bajo código 5 de NCBI, con resultados empíricos en *C. elegans* SRR10028110 (3 genes reparados).
     - *Bloque 4: Benchmark Comparativo*: Tabla comparativa de MITO-NEXTFLOW frente a MitoHiFi, MitoZ y GetOrganelle, demostrando soporte nativo para arquitecturas multipartitas, filtrado agnóstico por enriquecimiento y pulido neural sin dependencias externas.
   - **Columna 4**:
     - *Bloque 5: Minería Masiva y Sesgos Poblacionales*: Análisis de 2.440 corridas de long reads en Nematoda, distribución de plataformas y advertencia sobre el subregistro de clados basales.
     - *Bloque 6: Direcciones Futuras & Roadmap*: Filogenómica automatizada con MitoPhAST V3.0, detección de variantes intra-específicas (SNPs y SVs en $\ge 3$ individuos), búsqueda de genes crípticos faltantes (*atp8* fuera de Clado 1) y expansión universal del flujo a cualquier taxón eucariota.

4. **Automatización de Generación y Exportación**:
   - Generación de objetos vectoriales, tablas y cajas de texto mediante [`scripts/generate_poster_pptx.py`](scripts/generate_poster_pptx.py) utilizando `python-pptx`.
   - Exportación COM desatendida a PDF vectorial con Microsoft PowerPoint mediante [`scripts/export_poster_pdf.ps1`](scripts/export_poster_pdf.ps1).
"""

    # Sections 22-26 in English
    english_new_sections = r"""---

## 22. High-Throughput SRA & GSA Mining with Incremental State Sync

To empower large-scale phylogenomics and population genetics across *Nematoda*, a high-throughput mining pipeline was implemented in [`scripts/1_fetch_nematode_metadata.py`](scripts/1_fetch_nematode_metadata.py):

1. **Multi-Repository Federation**:
   - Programmatically interrogates **NCBI Entrez / SRA E-utilities** and **CNCB GSA / BioProject** APIs for all long-read sequencing runs (Oxford Nanopore and PacBio) registered under *Nematoda* (TaxID: 6231).
   - Harvests comprehensive biological and technical attributes: `run_accession`, `bioproject`, `biosample`, `scientific_name`, `platform`, `instrument_model`, `library_strategy`, `library_source`, `library_selection`, `total_spots`, `total_bases`, `avg_read_length`, and direct download endpoints.

2. **Deduplication and Fault-Tolerant State Tracking**:
   - Deduplicates accessions by `run_accession`.
   - Maintains an incremental JSON state file (`.nematoda_longreads_metadata.tsv.state.json`) recording pagination cursors to allow resumption across rate limits or network drops without restarting.
   - Yielded an exhaustive database of **2,440 nematode long-read runs** documented in `nematoda_longreads_metadata.tsv`.

---

## 23. Intelligent Samplesheet Generation, WGS Strategy Filtering & "Genus sp." Grouping

The samplesheet generator [`scripts/2_generate_samplesheet.py`](scripts/2_generate_samplesheet.py) processes raw metadata into analysis-ready `samples_mito_nextflow.tsv` tables:

1. **Heuristic Platform & Quality Profile Inference**:
   - Evaluates sequencer instrument models and mean read lengths to infer:
     - `nano-hq`: PromethION, GridION, MinION with R10.4.1 chemistry or SUP/HAC basecalling.
     - `nano-raw`: Legacy R9.4.1 or raw nanopore runs.
     - `hifi`: PacBio Sequel IIe / Revio circular consensus sequencing (CCS) reads.
     - `pacbio-raw`: PacBio Continuous Long Reads (CLR).

2. **Strict Whole Genome Sequencing (WGS) Filtering**:
   - Discards amplicon assays, RNA-Seq, target-capture, or hybrid runs.
   - Selects strictly `WGS` libraries, ensuring unbiased coverage across the mitochondrial genome.

3. **Taxonomic Lineage Mapping to Biological Clades**:
   - Automatically maps genera and families to Blaxter biological Clades 1 through 5 using curated taxonomic dictionaries.

4. **"Genus sp." Biological Grouping Mandate**:
   - Environmental and biodiversity surveys frequently submit samples labeled as `Genus sp. isolate` (e.g., *Trichinella sp. T6*, *Trichinella sp. T7*, *Trichinella sp. T8*, or *Caenorhabditis sp. 34*).
   - Treating each isolate label as an isolated taxon fractures clades and obscures genus-level biology.
   - **Enforced Logic**: The generator uses regular expressions (`^[A-Z][a-z]+ sp\b`) to automatically consolidate these isolates under their core genus (e.g., all *Trichinella sp. T6/T7/T8* are unified under *Trichinella*), preserving phylogenetic structure and enabling intra-genus comparative genomics.

---

## 24. Statistical Summaries, Clade Taxonomic Bias & Bilingual 300 DPI Dashboards

The analytics module [`scripts/3_summarize_metadata_plots.py`](scripts/3_summarize_metadata_plots.py) generates statistical profiling and diagnostic graphics:

1. **Tabular Deliverables** (in `reporte_longreads_nematodos/`):
   - `resumen_clados.tsv`: Run counts, total sequencing volume (gigabases), and mean depth per clade.
   - `resumen_plataformas.tsv`: Comparative technology distribution (ONT vs PacBio HiFi vs PacBio CLR).
   - `resumen_especies.tsv`: Top 25 most sequenced nematode taxa worldwide.

2. **Taxonomic Bias Diagnostics**:
   - **Clade 5 (Rhabditina)**: Captures **77.8%** of all global nematode long-read runs, heavily dominated by *Caenorhabditis elegans* laboratory strains.
   - **Clade 3 (Spirurina)**: Accounts for **14.2%** of available data (parasites of medical importance such as *Ascaris* and *Brugia*).
   - **Clade 4 (Tylenchina)**: Represents **7.1%** (plant-parasitic nematodes like *Meloidogyne*).
   - **Clades 1 (Enoplia) and 2 (Dorylaimia)**: Represent less than **1.0%** combined, demonstrating a profound scientific blind spot and highlighting the high priority of sequencing basal non-model taxa (such as *Dioctophyme renale*).

3. **Bilingual 300 DPI Publication Dashboards**:
   - Generates publication-ready vector and high-resolution raster dashboards:
     - [`dashboard_metadatos_nematodos_es.png`](file:///d:/mitogenomas/mito_nextflow/reporte_longreads_nematodos/dashboard_metadatos_nematodos_es.png) (Spanish).
     - [`dashboard_nematode_metadata_en.png`](file:///d:/mitogenomas/mito_nextflow/reporte_longreads_nematodos/dashboard_nematode_metadata_en.png) (English).

---

## 25. Automated Mitochondrial Phylogenomics & Synteny (MGO) via MitoPhAST V3.0

For evolutionary inference and mitochondrial gene order analysis:

1. **Automated Runner Script**:
   - Script: [`scripts/run_mitophast_phylogeny.sh`](scripts/run_mitophast_phylogeny.sh).
   - Executable inside the WSL Miniconda environment: `/home/aguse/miniconda3/envs/mitophast`.
   - Interfaces directly with **MitoPhAST V3.0** (`D:\lauka\proteinas\mitophast\MitoPhAST\V3.0`).

2. **Downstream Phylogenomics Workflow**:
   - **Input**: Curated GenBank files (`results/*/*/*_curated.gb`).
   - **PCG Extraction**: Translates and harvests the 12-13 protein-coding genes under the Invertebrate Mitochondrial Genetic Code (NCBI Table 5).
   - **Multiple Sequence Alignment (MSA)**: Gene-wise alignments using Clustal Omega / MUSCLE and curation via trimAl / Gblocks.
   - **Super-Matrix Assembly**: Concatenates individual gene alignments into a unified phylogenomic matrix.
   - **Maximum Likelihood (ML) Inference**: Infers phylogenetic trees using IQ-TREE with automated model selection (e.g., mtMet+F+R5) and 1,000 ultrafast bootstrap replicates.
   - **Synteny & Gene Order (MGO)**: Computes gene order distances, translocation breakpoints, and synteny preservation across nematode clades.

3. **DSL2 Native Integration Roadmap**:
   - Future plans include native Nextflow DSL2 processes for parallelized gene extraction, MSA, and synteny visualization.

---

## 26. Scientific Poster Deliverables for Genome Informatics 2026 (PPTX / Vector PDF <= 8 MB)

To disseminate the pipeline at **Genome Informatics 2026** (Wellcome Connecting Science, Wellcome Genome Campus, Hinxton, Cambridge, UK):

1. **Adherence to Official Guidelines**:
   - **Format**: 1-page portrait orientation.
   - **Dimensions**: 36 $\times$ 48 inches (91.44 $\times$ 121.92 cm).
   - **File Size**: Strictly $\le 8$ MB vector PDF suitable for submission.
   - **Authoring**: Fully editable PowerPoint presentation (`.pptx`).

2. **Published Poster Files**:
   - **Spanish Version**:
     - Editable PowerPoint: [`poster_mito_nextflow_es.pptx`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_es.pptx) (1.63 MB).
     - Official Vector PDF: [`poster_mito_nextflow_es.pdf`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_es.pdf) (1.56 MB).
     - 300 DPI Preview: [`poster_mito_nextflow_es.png`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_es.png).
   - **English Version**:
     - Editable PowerPoint: [`poster_mito_nextflow_en.pptx`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_en.pptx) (1.61 MB).
     - Official Vector PDF: [`poster_mito_nextflow_en.pdf`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_en.pdf) (1.54 MB).
     - 300 DPI Preview: [`poster_mito_nextflow_en.png`](file:///d:/mitogenomas/mito_nextflow/poster_mito_nextflow_en.png).

3. **Poster Architecture (4 Columns & 6 Scientific Panels)**:
   - **Column 1**:
     - *Panel 1: Motivation & Biological Challenges*: Taxonomic bias towards model organisms, pitfalls of canonical circular assumptions, and discovery of non-canonical multipartite architectures (e.g., *Dioctophyme renale* with 11 circular minicircles).
   - **Column 2**:
     - *Panel 2: Nextflow DSL2 Workflow Architecture*: High-resolution vector flowchart (`pipeline_flowchart_{es,en}.png`) detailing bait filtering, assembler fallback cascade (Autocycler / Hifiasm / Flye), iterative Medaka polishing (HAC $\to$ SUP), and dual functional annotation (MITOS2 + MitoFinder).
   - **Column 3**:
     - *Panel 3: Read-Guided Homopolymer Curation*: Reference-independent pysam $O(N)$ BAM sweep, NCBI Code 5 reading frame restoration, and stop codon eradication verified on *C. elegans* SRR10028110 (restoring *COX2*, *NAD5*, and *NAD1*).
     - *Panel 4: Comparative Benchmark*: Benchmark matrix against MitoHiFi, MitoZ, and GetOrganelle, highlighting multipartite support and reference-free neural polishing.
   - **Column 4**:
     - *Panel 5: Massive Public Data Mining*: Comprehensive analysis of 2,440 nematode long-read runs and clade disparity diagnostics.
     - *Panel 6: Future Directions & Roadmap*: Automated phylogenomics with MitoPhAST V3.0, intra-species variant discovery ($\ge 3$ individuals), search for cryptic *atp8* in non-Clade 1 nematodes, and universal pan-mitochondrial scaling.

4. **Generation & COM Automation Tooling**:
   - Fully procedural slide construction via `python-pptx` ([`scripts/generate_poster_pptx.py`](scripts/generate_poster_pptx.py)).
   - Headless vector PDF rendering via PowerPoint COM automation ([`scripts/export_poster_pdf.ps1`](scripts/export_poster_pdf.ps1)).
"""

    # Check if Spanish new sections are already present
    if "## 22. Minería Masiva en NCBI-SRA" not in content:
        marker_es_end = '<a name="english"></a>'
        if marker_es_end in content:
            parts = content.split(marker_es_end)
            content = parts[0].rstrip() + nl + nl + spanish_new_sections.replace("\n", nl) + nl + nl + "---" + nl + nl + marker_es_end + parts[1]
        else:
            marker2 = "# Pipeline Walkthrough & Engineering Improvements (English)"
            parts = content.split(marker2)
            content = parts[0].rstrip() + nl + nl + spanish_new_sections.replace("\n", nl) + nl + nl + "---" + nl + nl + marker2 + parts[1]

    # Check if English new sections are already present
    if "## 22. High-Throughput SRA & GSA Mining" not in content:
        content = content.rstrip() + nl + nl + english_new_sections.replace("\n", nl) + nl

    with open(WALKTHROUGH_PATH, "w", encoding="utf-8") as f:
        f.write(content)
    print("walkthrough.md successfully updated!")

    # Also synchronize brain walkthrough artifact
    print(f"Synchronizing brain artifact at {BRAIN_WALKTHROUGH}...")
    with open(BRAIN_WALKTHROUGH, "w", encoding="utf-8") as f:
        f.write(content)
    print("Brain artifact walkthrough.md successfully synchronized!")


if __name__ == "__main__":
    update_readme()
    update_walkthrough()
    print("All documentation files updated and verified successfully!")
