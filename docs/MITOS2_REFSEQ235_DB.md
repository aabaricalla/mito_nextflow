# Bases de Datos de Referencia de `mito_nextflow` (`Metazoa_RefSeq235` + DIAMOND por Clado)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25141159.svg)](https://doi.org/10.5281/zenodo.25141159)

Este documento describe en detalle **cómo se construyó la base de datos personalizada `Metazoa_RefSeq235` para MITOS2**, cómo se compilaron las **bases proteicas DIAMOND por clado de Nematoda**, qué versiones exactas de software se utilizaron y cómo descargarlas o reconstruirlas de manera 100% reproducible.

> **Distribución oficial en Zenodo**:
> - **Concept DOI (siempre apunta a la última versión)**: [`10.5281/zenodo.25141159`](https://doi.org/10.5281/zenodo.25141159)
> - **Version DOI (`v1.0.0`)**: [`10.5281/zenodo.25141160`](https://zenodo.org/records/25141160)
> - **Autor**: Agustin Baricalla (CONICET, ORCID: [`0000-0002-7246-2998`](https://orcid.org/0000-0002-7246-2998))

---

## 1. Base de Datos MITOS2: `Metazoa_RefSeq235`

### 1.1. Motivación

La base de datos estándar distribuida históricamente con MITOS2 (`refseq81m`, Zenodo `record/4284483`) se basa en **NCBI RefSeq Release 81 (~2017)** y presenta una cobertura limitada para numerosos linajes divergentes de metazoos —en particular nematodos no modelo (Clados 1, 2, 4 y Clado C / Chromadorea basales)—, lo que produce anotaciones incompletas o desplazamientos en límites de genes codificantes (PCGs) como `atp8`, `nad2`, `nad4l` o `nad6`.

**`Metazoa_RefSeq235`** actualiza todo el repertorio de referencia proteico de MITOS2 a **NCBI RefSeq Release 235 (Metazoa, >15,700 mitogenomas)** preservando intactos los modelos de covarianza de ARN (`Infernal` `.cm`) y las matrices estadísticas internas requeridas por MITOS2 v2.1.10.

### 1.2. Estructura e Inventario Verificado (`170.30 MB`, 210 archivos)

| Componente | Archivos | Tamaño sin comprimir | Descripción |
| :--- | :---: | :---: | :--- |
| `featureProt/` | 180 | 143.75 MB | Secuencias proteicas FASTA (`.fas`) de los 22 features proteicos soportados por MITOS2 desde **NCBI RefSeq 235** + índices BLAST+ (`makeblastdb -dbtype prot`: `.psq`, `.pin`, `.phr`, `.pdb`, `.pjs`, `.pot`, `.ptf`, `.pto`) |
| `auxinfo.json` | 1 | 17.01 MB | Metadatos JSON reconstruidos con [`bin/build_mitos2_auxinfo.py`](../bin/build_mitos2_auxinfo.py): hereda `inner`, `len_pval`, `start`, `stop` y longitudes de `OH`/`OL` de `refseq81m`, y recalcula `fas2len` ($\text{aa} \times 3$) sobre las proteínas de RefSeq 235 |
| `featureNuc/` | 4 | 6.96 MB | Secuencias e índices BLAST nucleotídicos para orígenes de replicación (`OH`: 5,209 entradas; `OL`: 1,208 entradas) |
| `ncRNA/` | 25 | 2.58 MB | Modelos de covarianza Infernal (`.cm`) para los 22 tRNAs, `rrnS` (12S), `rrnL` (16S) y `OL` heredados de `refseq81m` |
| **Total** | **210** | **170.30 MB** | Empaquetado en `Metazoa_RefSeq235.tar.gz` (**38 MB**) |

#### Cobertura de entradas por gen en `auxinfo.json` (`fas2len`)

> *Nota*: `build_mitos2_auxinfo.py` indexa cada proteína tanto por su identificador corto como por su encabezado completo para garantizar compatibilidad con todos los modos de búsqueda de MITOS2 (por lo que el número de claves en `fas2len` es ~2× el número de secuencias FASTA únicas).

| Gen / Feature | Entradas en `fas2len` | Gen / Feature | Entradas en `fas2len` | Gen / Feature | Entradas en `fas2len` |
| :--- | :---: | :--- | :---: | :--- | :---: |
| `cox1` | 31,432 | `nad5` | 31,420 | `OH` | 5,209 |
| `nad1` | 31,432 | `nad3` | 31,418 | `OL` | 1,208 |
| `cox2` | 31,428 | `nad4l` | 31,418 | `msh1` | 238 |
| `cox3` | 31,428 | `nad6` | 31,414 | `orf314` | 50 |
| `nad4` | 31,426 | `cob` | 31,410 | `forf` | 40 |
| `nad2` | 31,420 | `atp6` | 30,986 | `lagli` | 16 |
| `atp8` | 29,952 | `dpo` / `horf` | 14 / 14 | `mttb` | 12 |

### 1.3. Cómo se Construyó `Metazoa_RefSeq235` (Procedimiento Reproducible)

1. **Base estructural de partida (`refseq81m`)**:
   - Se descargó la base oficial de referencia de MITOS2 (`refseq81m`, Zenodo [`record/4284483`](https://zenodo.org/record/4284483)).
   - Se copiaron íntegramente los subdirectorios `ncRNA/` (25 modelos `.cm` de tRNAs, `rrnS`, `rrnL` y `OL`) y `featureNuc/` (`OH` y `OL`) dentro del nuevo directorio `Metazoa_RefSeq235/`.
2. **Actualización de proteínas a NCBI RefSeq Release 235 (`featureProt/`)**:
   - Se incorporaron los archivos `.fas` de proteínas mitocondriales de **NCBI RefSeq Release 235 (Metazoa)** (paquete curado estilo MitoPilot), reteniendo estrictamente los 22 features proteicos soportados por el motor de MITOS2 (`atp6`, `atp8`, `atp9`, `cob`, `cox1`, `cox2`, `cox3`, `dpo`, `forf`, `horf`, `lagli`, `morf`, `msh1`, `mttb`, `nad1`, `nad2`, `nad3`, `nad4`, `nad4l`, `nad5`, `nad6`, `orf314`).
   - Cada archivo `featureProt/<gen>.fas` se indexó como base de proteínas BLAST+ dentro del contenedor `mitos.sif` (MITOS2 `v2.1.10`):
     ```bash
     for fas in Metazoa_RefSeq235/featureProt/*.fas; do
         singularity exec -B . resources/singularity/mitos.sif \
             makeblastdb -in "$fas" -dbtype prot
     done
     ```
3. **Reconstrucción de `auxinfo.json`**:
   - MITOS2 requiere un archivo `auxinfo.json` sincronizado con las secuencias de `featureProt/` para calcular coberturas relativas, puntajes de longitud y límites de inicio/fin de CDS.
   - Se ejecutó [`bin/build_mitos2_auxinfo.py`](../bin/build_mitos2_auxinfo.py), que carga `refseq81m/auxinfo.json` (preservando `inner`, `len_pval`, `start`, `stop` y las longitudes de `OH`/`OL`) y recalcula `fas2len` en nucleótidos ($\text{longitud aa} \times 3$) para cada gen proteico de RefSeq 235:
     ```bash
     python3 bin/build_mitos2_auxinfo.py \
         resources/mitos_db/refseq81m/auxinfo.json \
         resources/mitos_db/Metazoa_RefSeq235/featureProt \
         resources/mitos_db/Metazoa_RefSeq235/featureNuc \
         resources/mitos_db/Metazoa_RefSeq235/auxinfo.json
     ```
4. **Validación funcional**:
   - Verificada con `runmitos.py --refdir resources/mitos_db --refseqver Metazoa_RefSeq235 --code 5` dentro de `mitos.sif` (`quay.io/biocontainers/mitos:2.1.10--pyhdfd78af_0`) sobre mitogenomas unipartitos y multipartitos de nematodos.

---

## 2. Bases de Datos DIAMOND por Clado de Nematoda (`nematoda_clade_diamond_dbs.tar.gz`)

### 2.1. Versión Exacta de DIAMOND y Compatibilidad

> [!IMPORTANT]
> **Versión exacta de DIAMOND utilizada para compilar los archivos `.dmnd`**:
> - **DIAMOND**: **`v2.1.25`** (build **`179`**, contenedor `quay.io/biocontainers/diamond:2.1.25--he361c42_0`)
> - **Formato binario de base de datos (`Database format version`)**: **`3`**
> - **Total en `nematoda_all_clades_pcgs.dmnd`**: **`5,539` secuencias proteicas** (`1,572,019` aminoácidos)

El paquete incluye **tanto los índices binarios `.dmnd` precompilados como los archivos fuente `.faa`**. Si ejecutas `mito_nextflow` con una versión distinta de DIAMOND incompatible con el formato `3`, puedes regenerar cualquier `.dmnd` en menos de 2 segundos directamente desde los `.faa` incluidos:

```bash
for faa in resources/databases/*_pcgs.faa; do
    diamond makedb --in "$faa" -d "${faa%.faa}"
done
```

### 2.2. Construcción e Inventario (`2.3 MB` comprimido, 15 archivos)

Las bases fueron construidas a partir de mitogenomas de nematodos en NCBI GenBank mediante [`bin/build_clade_protein_databases.py`](../bin/build_clade_protein_databases.py), agrupando los genes codificantes mitocondriales (PCGs) según la clasificación taxonómica por clados:

- `clado_1_pcgs.{dmnd,faa}` — Clado 1 (*Dorylaimia*)
- `clado_3_pcgs.{dmnd,faa}` — Clado 3 (*Spirurina*)
- `clado_4_pcgs.{dmnd,faa}` — Clado 4 (*Tylenchina*)
- `clado_5_pcgs.{dmnd,faa}` — Clado 5 (*Rhabditina*)
- `clado_C_pcgs.{dmnd,faa}` — Clado C (*Chromadorea* basales / *Plectida*, *Desmodorida*, *Araeolaimida*)
- `nematoda_all_clades_pcgs.{dmnd,faa}` — Base pan-Nematoda consolidada (utilizada también automáticamente como fallback para Clado 2)
- `nematoda_pcg_presence_absence_table.{tsv,csv}` y `nematoda_pcg_presence_absence_summary.md` — Matriz y resumen de presencia/ausencia de PCGs por especie/clado.

---

## 3. Verificación de Integridad (`SHA-256`) e Instalación

| Archivo | Tamaño | SHA-256 |
| :--- | :---: | :--- |
| `Metazoa_RefSeq235.tar.gz` | 38 MB | `d8100b8493bb76cfad5ba718906f8ce445e5034a58a5f2bc71d7f6b8aaead725` |
| `nematoda_clade_diamond_dbs.tar.gz` | 2.3 MB | `f4c2bdc7ff3494d3df03b626445f4923f395460b7d587fd8800148fe145e4649` |

### Instalación Automática (`bin/download_sifs.sh`)

```bash
# Descarga automática de los 18 contenedores SIF, Metazoa_RefSeq235 y las bases DIAMOND v2.1.25 desde Zenodo (con verificación SHA-256)
bash bin/download_sifs.sh
```

### Instalación Manual desde Zenodo (`v1.0.0` — `10.5281/zenodo.25141160`)

```bash
# 1. Descargar archivos desde Zenodo (API oficial)
UA="mito_nextflow/1.1.0 (https://github.com/aabaricalla/mito_nextflow)"
curl -L -f -A "$UA" -o Metazoa_RefSeq235.tar.gz "https://zenodo.org/api/records/25141160/files/Metazoa_RefSeq235.tar.gz/content"
curl -L -f -A "$UA" -o nematoda_clade_diamond_dbs.tar.gz "https://zenodo.org/api/records/25141160/files/nematoda_clade_diamond_dbs.tar.gz/content"
curl -L -f -A "$UA" -o SHA256SUMS.txt "https://zenodo.org/api/records/25141160/files/SHA256SUMS.txt/content"

# 2. Verificar integridad
sha256sum -c SHA256SUMS.txt

# 3. Extraer base MITOS2 Metazoa_RefSeq235
mkdir -p resources/mitos_db
tar -xzf Metazoa_RefSeq235.tar.gz -C resources/mitos_db/

# 4. Extraer bases DIAMOND por clado (DIAMOND v2.1.25)
mkdir -p resources/databases
tar -xzf nematoda_clade_diamond_dbs.tar.gz -C resources/databases/
```

---

## 4. Política de Versionado Futuro (Zenodo DOI Versioning)

Este conjunto de bases de datos se publica en Zenodo con **versionado de DOI**:
- La versión actual (`v1.0.0`) corresponde a **NCBI RefSeq 235** + bases DIAMOND de Nematoda compiladas con **DIAMOND `v2.1.25`**.
- Futuras versiones (`v2.0.0`, etc.) incorporarán nuevos mitogenomas y proteínas ensambladas y curadas por el proyecto, manteniendo intactos los DOIs de versiones previas para garantizar reproducibilidad exacta de los análisis ya publicados.

---

## 5. Referencias y Créditos

- **Flujo de trabajo base (`mito_nextflow`)**: Macchiaroli N., Baricalla A.A., Fernandez-Shanahan T., Ingravidi M.L., Sananez I., Arce L.F., Franchini G., Kamenetzky L. (2026). *Genome skimming reveals a multipartite mitochondrial genome in the parasitic nematode Dioctophyme renale*. BMC Genomics. DOI: [`10.1186/s12864-026-13332-3`](https://link.springer.com/article/10.1186/s12864-026-13332-3).
- **MITOS2**: Donath A. et al. (2019). *Improved annotation of protein-coding genes boundaries in metazoan mitochondrial genomes*. Nucleic Acids Research, 47(20):10543–10552. Base estructural `refseq81m`: Zenodo `10.5281/zenodo.4284483`.
- **DIAMOND**: Buchfink B., Reuter K., Drost H.-G. (2021). *Sensitive protein alignments at tree-of-life scale using DIAMOND*. Nature Methods, 18:366–368.
- **NCBI RefSeq**: O'Leary N.A. et al. (2016). *Reference sequence (RefSeq) database at NCBI: current status, taxonomic expansion, and functional annotation*. Nucleic Acids Research, 44(D1):D733–D745.
