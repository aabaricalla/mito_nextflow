# Registro de Scripts de Desarrollo, Benchmarking y Testeo Interno

Este documento proporciona un registro formal de los scripts auxiliares, utilidades de visualización y suites de pruebas ubicados en `bin/` y `tests/` que complementan el desarrollo, calibración, documentación y verificación de **`mito_nextflow` v1.1.0**, pero que **no son ejecutados directamente dentro del grafo DAG principal de Nextflow (`main.nf`)**.

---

## Clasificación de Scripts Auxiliares y Pruebas

```text
mito_nextflow/
├── tests/
│   └── test_core_pipeline_scripts.py      # Suite automatizada de pruebas unitarias (unittest)
└── bin/ (Scripts fuera del DAG principal de Nextflow)
    ├── Documentación y Diagramas
    │   └── render_metro_map.sh            # Renderizado portable nf-metro (8 mapas x 4 formatos)
    ├── Benchmarking y Evaluación Algorítmica
    │   ├── benchmark_autocycler_pacbio.py
    │   └── benchmark_autocycler_pacbio.sh
    ├── Construcción de Recursos y Bases de Datos
    │   ├── build_clade_protein_databases.py
    │   └── build_mitos2_auxinfo.py
    ├── Diagnóstico DIAMOND y Comparación de Anotaciones
    │   ├── analyze_diamond_multigene_reads.py
    │   └── export_annotation_comparison.py
    ├── Pruebas de Curación y Anotación
    │   ├── test_curated_annotation.sh
    │   ├── adjust_depth_for_curated.py
    │   └── run_gbdraw_curated.sh
    ├── Regeneración Autónoma de Gráficos y Sintenia
    │   ├── run_standalone_gbdraw.py
    │   ├── plot_synteny_genbank.py
    │   └── plot_multi_synteny.py
    └── Utilidades de Datos
        └── repair_fastq.py
```

---

## 1. Suite Automatizada de Pruebas Unitarias y Verificación DAG

### `tests/test_core_pipeline_scripts.py`
* **Propósito**: Valida automáticamente las invariantes críticas de los scripts centrales de `mito_nextflow` v1.1.0 sin necesidad de datos reales pesados.
* **Cobertura de pruebas**:
  - `rotate_and_shift.py`: rotación orientada a `trnF` (tRNA-Phe) en genomas unipartitos, preservación de genes que cruzan el origen circular y **regla multipartita** (rotar únicamente el contig que porta `trnF` y dejar intactos todos los demás contigs en FASTA, BED, GFF3 y GenBank).
  - `compare_annotations_all.py`: normalización de nombres de genes (`tRNA-Asp` → `trnD`, `16S`, `trnL1(CUN)`, `trnL2(UUR)`, `trnS1`, `trnS2`) y comparación MITOS2 vs MitoFinder vs RefSeq.
  - `filter_assembly_contigs.py`: clasificación topológica unipartita vs multipartita y emisión de `assembly_topology.json`.
  - `correct_homopolymer_frameshifts.py`: manejo de hebra negativa (complemento reverso), evidencia de pileup BAM y emisión de VCFv4.2.
  - `validate_pipeline_inputs.py`: validación de tabla TSV, IDs duplicados, `Metazoa_RefSeq235` y fallback de Clado 2.
* **Ejecución recomendada**:
  ```bash
  # 1. Pruebas unitarias dentro de mitos.sif (incluye Biopython)
  singularity exec -B . resources/singularity/mitos.sif \
      python3 -m unittest discover -s tests -p "test_core_pipeline_scripts.py" -v

  # 2. Verificación completa del DAG de Nextflow (sin datos reales)
  nextflow run main.nf -stub-run

  # 3. Verificación de los 18 contenedores SIF y base MITOS2 RefSeq235
  bash bin/download_sifs.sh --check
  ```

---

## 2. Generación de Diagramas de Flujo (`nf-metro`)

### `bin/render_metro_map.sh`
* **Propósito**: Renderiza automáticamente los 8 archivos `.mmd` de `docs/images/` (global + 3 recorridos por etapas, en español e inglés) en 4 formatos cada uno (`.svg`, `.png`, `_animated.svg` e `_interactive.html`, total 32 artefactos).
* **Portabilidad**: Resuelve el binario `nf-metro` en orden de prioridad: variable de entorno `NF_METRO_BIN`, luego `PATH` (`command -v nf-metro`), y finalmente entornos conda locales (`~/miniconda3/envs/nfmetro/bin/nf-metro`).
* **Uso**:
  ```bash
  bash bin/render_metro_map.sh
  ```

---

## 3. Diagnóstico DIAMOND y Exportación de Comparaciones

### `bin/analyze_diamond_multigene_reads.py`
* **Propósito**: Analiza archivos `outfmt6` de DIAMOND para cuantificar lecturas largas que abarcan múltiples genes codificantes mitocondriales (PCGs), facilitando la inspección de lecturas quiméricas, cobertura multigen y filtros por número de genes por lectura.
* **Tipo**: Diagnóstico offline de enriquecimiento mitocondrial.

### `bin/export_annotation_comparison.py`
* **Propósito**: Exporta y consolida tablas comparativas de anotaciones (MITOS2 vs MitoFinder vs RefSeq) en lote a partir de resultados ya ejecutados, sin necesidad de relanzar el pipeline completo.
* **Tipo**: Post-procesamiento y auditoría de cohortes.

---

## 4. Benchmarking y Evaluación Algorítmica

### `benchmark_autocycler_pacbio.py` / `benchmark_autocycler_pacbio.sh`
* **Propósito**: Evaluar comparativamente combinaciones de ensambladores (*suites*) en Autocycler para datos PacBio HiFi (`myloasm + flye` vs suite completa con `miniasm`, `raven`, `hifiasm`).
* **Entradas**: FASTQ de lecturas HiFi de *C. elegans* o *C. briggsae*.
* **Salidas**: Tablas TSV y métricas de circularización, longitud de monómero, tiempos de CPU y memoria RAM.
* **Por qué no está en el DAG**: Arnés experimental que calibró las 4 combinaciones recomendadas por tipo de dato configuradas en `nextflow.config`.

---

## 5. Construcción de Recursos y Bases de Datos

### `build_clade_protein_databases.py`
* **Propósito**: Extrae los genes codificantes mitocondriales (PCGs) de mitogenomas de referencia en NCBI GenBank a lo largo de especies de nematodos clasificadas por clado (Clados 1–5 y **Clado C**). Compila las bases binarias de DIAMOND (`clado_*_pcgs.dmnd` y `nematoda_all_clades_pcgs.dmnd`) y genera la matriz de presencia/ausencia de PCGs (`nematoda_pcg_presence_absence_table.tsv`).
* **Entradas**: `resources/databases/reference_mitogenomes.gbk` (o directorio de GenBanks anotados).
* **Salidas**: Archivos `.dmnd` en `resources/databases/` y tablas de presencia/ausencia.

### `build_mitos2_auxinfo.py`
* **Propósito**: Genera índices auxiliares y metadatos requeridos por bases personalizadas de MITOS2 (`Metazoa_RefSeq235`).

---

## 6. Pruebas de Curación y Anotación Offline

### `test_curated_annotation.sh`
* **Propósito**: Ejecuta una corrida aislada de MITOS2 dentro de `mitos.sif` sobre un ensamble curado por homopolímeros (`*_curated.fasta`), verificando la recuperación de marcos de lectura y salida GenBank/GFF3.

### `adjust_depth_for_curated.py`
* **Propósito**: Utilidad de depuración para simular y desplazar coordenadas de profundidad (`_depth.tsv`) tras inserciones/deleciones exploratorias.

### `run_gbdraw_curated.sh`
* **Propósito**: Script bash para invocar manualmente `gbdraw circular` sobre salidas curadas de prueba y validar paletas y etiquetas.

---

## 7. Regeneración Autónoma de Gráficos y Sintenia

### `run_standalone_gbdraw.py`
* **Propósito**: Ejecuta de forma independiente el renderizado de diagramas circulares con `gbdraw circular` (`--labels out`) sobre directorios de resultados previos, regenerando `<sample_id>_mitogenome_plot.png` y `.svg` sin re-ejecutar el pipeline.

### `plot_synteny_genbank.py` y `plot_multi_synteny.py`
* **Propósito**: Generan gráficos lineales de sintenia génica por pares o multi-especie a partir de archivos `.gb`, destacando inversiones, translocaciones y reordenamientos mitocondriales.

---

## 8. Utilidades de Saneamiento de Datos

### `repair_fastq.py`
* **Propósito**: Inspecciona archivos FASTQ sin calidades e inyecta calidades sintéticas Phred Q40 (`I`) de longitud exacta.
* **Nota**: En el pipeline principal esta normalización se ejecuta directamente mediante `bin/convert_to_fastq.py` dentro de `FILTER_DIAMOND`.
