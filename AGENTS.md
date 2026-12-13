# AGENTS.md — Guidelines for AI Coding Agents in `mito_nextflow`

> **Note for AI Agents**: This document is the primary source of truth for the architecture, design principles, container mechanics, execution environments, and coding conventions in `mito_nextflow` **v1.1.0**. Read this carefully before creating or modifying any Nextflow processes, configuration files, or Python helper scripts.

---

## 1. Project Mission & Core Philosophy

`mito_nextflow` is a Nextflow DSL2 (`>=24.04.0`) bioinformatic pipeline designed for end-to-end mitochondrial genome (*mitogenome*) capture, de novo assembly, topological filtering (unipartite & multipartite), neural polishing, dual functional annotation (MITOS2 *de novo* multi-reference + MitoFinder reference-based), BAM-guided homopolymer curation, oriented rotation (`trnF`), synteny evaluation, comparative genomics, and consolidated reporting. Based on Macchiaroli, Baricalla et al. (2026), *BMC Genomics* ([`10.1186/s12864-026-13332-3`](https://link.springer.com/article/10.1186/s12864-026-13332-3)); tested on nematode mitogenomes and designed for metazoans in general (other metazoan/eukaryote groups to be evaluated in future revisions; plant plastid logic should be similar but remains untested).

### Core Principles:
1. **Universal Portability (Dual-Environment Compatibility)**:
   - Must run seamlessly in **Local Workstations / WSL2** (development, testing, single-sample runs) and on **HPC Clusters / Sanger Farm** (LSF/Slurm, batch runs, high throughput).
   - Paths must never be hardcoded to a specific machine. Always use Nextflow parameter interpolation (`${projectDir}`, `${params.sif_dir}`, `${params.outdir}`).
2. **Containerized by Design (Singularity / Apptainer / Docker)**:
   - Zero-dependency host requirement. All bioinformatics tools, compilers, and specialized Python runtimes live inside **18 modular `.sif` containers** in `resources/singularity/` (17 directly invoked by pipeline processes + `seqkit.sif` as an optional standalone utility), or equivalent OCI Docker images via `-profile docker` (`params.use_docker_images = true`).
   - Never assume tools (`diamond`, `flye`, `samtools`, `matplotlib`, `medaka`, `NanoPlot`, `mummer4`, `nucdiff`) exist on the host OS.
3. **Simplicity & Predictable Defaults**:
   - Out-of-the-box execution defaults to safe local execution (`executor = 'local'`).
   - Never submit jobs to HPC clusters (`bsub`/LSF or `sbatch`/Slurm) unless `-profile lsf` or `-profile slurm` is explicitly requested.
4. **Biological Rules (v1.1.0)**:
   - **Master Genetic Code**: `params.genetic_code = 5` (Invertebrate Mitochondrial) is inherited automatically by `diamond_query_gencode` and `mitos_gencode` when they are `null`.
   - **Oriented Rotation (`ROTATE_ASSEMBLY`)**: Defaults to `params.rotation_gene = "trnF"` (**tRNA-Phe**). In **unipartite** genomes, rotates the chromosome to `trnF` (`+` strand). In **multipartite** genomes, rotates **only** the contig carrying the target gene and leaves all other contigs unrotated.
   - **BAM-Guided Homopolymer Curation**: Runs *after* polishing and preliminary annotation, requires real BAM pileup indel evidence (`--min-indel-frac`), supports multipartite genomes and minus-strand reverse-complement bases, emits VCFv4.2, and triggers synchronized re-annotation (`ANNOTATE_CURATED_ASSEMBLY` and/or `ANNOTATE_MITOFINDER_CURATED`) only when `count > 0`.
5. **Self-Contained & Verified**:
   - Every process must provide a valid `stub:` block so the entire directed acyclic graph (DAG) can be verified instantly with `nextflow run main.nf -stub-run`.

---

## 2. Directory Layout & Architecture

```text
mito_nextflow/
├── main.nf                              # DSL2 orchestration entrypoint (v1.1.0)
├── nextflow.config                      # Configuration, resource limits, profiles, DOCKER_IMAGES & auto-mounts
├── WORKFLOW.md                          # Canonical technical workflow specification (global + per-stage DAGs)
├── README.md                            # Bilingual user documentation (ES / EN) (+ HTML / PDF exports)
├── AGENTS.md                            # This developer & AI guide
├── DEVELOPMENT_AND_TESTS.md             # Registry of offline utilities, benchmarks & unit tests
├── flowchart_modificado.md              # Full pipeline Mermaid flowchart (ES)
├── flowchart_modificado_en.md           # Full pipeline Mermaid flowchart (EN)
├── config/
│   └── samples.tsv                      # Primary input metadata table
├── docs/images/                         # nf-metro source (.mmd) & rendered assets (.svg/.png/_interactive.html)
├── bin/                                 # Pipeline helper scripts & CLI utilities
│   ├── analyze_diamond_hits.py          # DIAMOND pident boxplots, UpSet & per-read PCG counts
│   ├── analyze_diamond_multigene_reads.py # Multi-gene DIAMOND read diagnostics
│   ├── calculate_assembly_stats.py      # Length, depth, GC content & mapped read metrics
│   ├── check_gene_order.py              # Synteny & gene order validator (relative to rotation_gene)
│   ├── circularize.py                   # Terminal overlap circularity audit
│   ├── compare_annotations_all.py       # MITOS2 vs MitoFinder vs RefSeq annotation comparator
│   ├── compare_assembly_to_ref.py       # Global alignment parser against NCBI reference
│   ├── compare_read_stats.py            # Pre- vs post-filtering read QC comparison
│   ├── convert_to_fastq.py              # Phred=0 -> Q40 FASTQ normalizer
│   ├── correct_homopolymer_frameshifts.py # BAM pileup-guided homopolymer curation (VCFv4.2)
│   ├── download_host_mitogenome.py      # Host mitochondrial genome fetcher (diagnostic)
│   ├── download_reference_mitogenome.py # NCBI reference fetcher (Clades 1-5 + Clade C KX017524.1)
│   ├── download_sifs.sh                 # 18-container & MITOS2 RefSeq235 verifier/downloader
│   ├── export_annotation_comparison.py  # Standalone annotation comparison exporter
│   ├── filter_assembly_contigs.py       # Unipartite vs multipartite contig filter + topology JSON
│   ├── filter_diamond.py                # Mitochondrial read extractor
│   ├── generate_final_report.py         # Consolidated executive TXT/PDF report compiler
│   ├── get_mapped_reads_stats.py        # Primary mapped-read statistics helper
│   ├── get_n50_overlap.py               # Flye N90 dynamic overlap calculator ([1000, 10000])
│   ├── read_stats_minimal.py            # NanoPlot-style bivariate read QC
│   ├── render_metro_map.sh              # Portable nf-metro renderer (8 maps x 4 formats)
│   ├── rotate_and_shift.py              # Circular rotation (trnF default; target contig only in multipartite)
│   ├── run_mitos_annotation.py          # Parallel multi-contig MITOS2 runner
│   └── validate_pipeline_inputs.py      # Preflight validator (TSV, unique IDs, DBs, RefSeq235)
├── modules/local/                       # Atomic Nextflow DSL2 process modules (25 .nf files)
│   ├── annotation_compare.nf            # COMPARE_ANNOTATIONS (MITOS2 vs MitoFinder vs RefSeq)
│   ├── assemble_autocycler.nf           # FIRST_ASSEMBLY_AUTOCYCLER (12 assemblers; 4 tuned suites)
│   ├── assemble_flye.nf                 # FIRST_ASSEMBLY_FLYE
│   ├── assemble_hifiasm.nf              # FIRST_ASSEMBLY_HIFIASM (-l 0)
│   ├── bandage.nf                       # RUN_BANDAGE_INFO (filtered_assembly/)
│   ├── check_sifs.nf                    # CHECK_SIFS (gates VALIDATE_INPUTS)
│   ├── circularize.nf                   # MINIMAP2_SELF_ALIGNMENT & CIRCULARIZE_ASSEMBLY
│   ├── depth.nf                         # MAP_ORIGINAL, BAM, CALCULATE_DEPTH (-Q 10), COUNT_MAPPED_READS (-F 2308)
│   ├── diamond.nf                       # DIAMOND_BLASTX & FILTER_DIAMOND
│   ├── diamond_analysis.nf              # ANALYZE_DIAMOND_HITS
│   ├── download_ena.nf                  # DOWNLOAD_ENA (maxForks=2, fallback to SRA)
│   ├── download_sra.nf                  # DOWNLOAD_SRA (maxForks=2, fasterq-dump)
│   ├── filter_assembly.nf               # DIAMOND_ALIGN_ASSEMBLY & FILTER_ASSEMBLY
│   ├── gbdraw.nf                        # GBDRAW_PLOT (PNG 3x + SVG)
│   ├── gene_order.nf                    # CHECK_GENE_ORDER
│   ├── homopolymer_curation.nf          # MAP_DRAFT, BAM_DRAFT, CORRECT_HOMOPOLYMER_FRAMESHIFTS, ANNOTATE_CURATED
│   ├── host_mapping.nf                  # Diagnostic host mitogenome mapping
│   ├── mitofinder.nf                    # ANNOTATE_MITOFINDER (& ANNOTATE_MITOFINDER_CURATED alias)
│   ├── mitos.nf                         # ANNOTATE_ASSEMBLY (MITOS2 RefSeq235)
│   ├── polishing.nf                     # MEDAKA_POLISH (cascade HAC -> SUP)
│   ├── read_stats.nf                    # READ_STATS_INITIAL/FILTERED, COMPARE_READ_STATS, RUN_NANOPLOT
│   ├── reference_compare.nf             # RefSeq download, minimap2 --MD, dnadiff, NucDiff
│   ├── report.nf                        # GENERATE_FINAL_REPORT
│   ├── rotate_and_shift.nf              # ROTATE_ASSEMBLY (trnF, rotation_info.json, peptides.fasta)
│   └── validate_inputs.nf               # VALIDATE_INPUTS (gates sample parsing)
├── scripts/                             # Metadata mining, cohort analysis & poster flowchart rendering
├── tests/
│   └── test_core_pipeline_scripts.py    # Automated regression unit test suite (unittest)
└── resources/
    ├── singularity/                     # Singularity image cache (18 .sif files)
    ├── databases/                       # Clade-specific & pan-Nematoda DIAMOND .dmnd databases
    ├── mitos_db/Metazoa_RefSeq235/      # MITOS2 metazoan HMM models & reference database
    └── NO_FILE_MF / NO_FILE_MITOS / NO_HOMOPOLYMER_TSV  # Sentinel placeholders for optional channels
```

---

## 3. Container Rules: Centralized Resolution & Tool Matrix

### The Common Pitfall:
Biocontainer images are purpose-built and stripped of unnecessary software:
- `diamond.sif` (`quay.io/biocontainers/diamond`): Contains **only** the `diamond` binary (no `matplotlib` or scientific Python stack).
- `matplotlib.sif` (`quay.io/biocontainers/matplotlib`): Contains Python 3, `matplotlib`, and `numpy` (**stdlib only — NO Biopython**).
- `mitos.sif` (`quay.io/biocontainers/mitos`): Contains MITOS2 **and Biopython** (used by `ANNOTATE_*`, `ROTATE_ASSEMBLY`, and the unit test suite).
- `medaka.sif` (`ontresearch/medaka`): Contains Medaka **and `pysam`** (used by `MEDAKA_POLISH` and `CORRECT_HOMOPOLYMER_FRAMESHIFTS`).

### Golden Rule for Nextflow Modules:
Container assignment is centralized in [`nextflow.config`](nextflow.config) via `resolve_container('<tool>')` so that `-profile standard/singularity/apptainer` uses `${params.sif_dir}/<tool>.sif` while `-profile docker` automatically switches to OCI Docker images (`DOCKER_IMAGES`). Inside `modules/local/*.nf`, declare the process name matching the `withName` selector in `nextflow.config` and avoid hardcoding machine paths.

### Complete SIF Container Matrix (18 images):

| Container SIF | Primary Role | Used By Processes |
| :--- | :--- | :--- |
| `matplotlib.sif` | Python 3, Matplotlib, NumPy (no Biopython) | `VALIDATE_INPUTS`, `FILTER_DIAMOND`, `READ_STATS_*`, `COMPARE_READ_STATS`, `ANALYZE_DIAMOND_HITS`, `CHECK_GENE_ORDER`, `CIRCULARIZE_ASSEMBLY`, `CALCULATE_ASSEMBLY_STATS`, `FILTER_ASSEMBLY`, `COMPARE_ANNOTATIONS`, `PARSE_REFERENCE_COMPARISON`, `DOWNLOAD_REFERENCE_MITOGENOME`, `DOWNLOAD_HOST_MITOGENOME`, `GENERATE_FINAL_REPORT` |
| `diamond.sif` | DIAMOND ultra-fast protein aligner | `DIAMOND_BLASTX`, `DIAMOND_ALIGN_ASSEMBLY` |
| `flye.sif` | Flye de novo assembler | `FIRST_ASSEMBLY_FLYE` |
| `hifiasm.sif` | Hifiasm high-fidelity assembler | `FIRST_ASSEMBLY_HIFIASM` |
| `autocycler.sif` | Autocycler multi-assembler consensus | `FIRST_ASSEMBLY_AUTOCYCLER` |
| `minimap2.sif` | Minimap2 long-read aligner | `MINIMAP2_SELF_ALIGNMENT`, `COMPARE_ASSEMBLY_TO_REFERENCE`, `MAP_TO_HOST`, `MAP_ORIGINAL_TO_ASSEMBLY`, `MAP_DRAFT_TO_ASSEMBLY` |
| `samtools.sif` | SAM/BAM manipulation, depth, indexing, read counting | `SAM_TO_SORTED_BAM_ASSEMBLY`, `SAM_TO_SORTED_BAM_DRAFT`, `CALCULATE_DEPTH`, `COUNT_MAPPED_READS`, `HOST_SAM_TO_BAM` |
| `mitos.sif` | MITOS2 mitogenome annotator & Biopython rotation | `ANNOTATE_ASSEMBLY`, `ANNOTATE_CURATED_ASSEMBLY`, `ROTATE_ASSEMBLY` |
| `mitohifi-ont.sif` | MitoFinder mitogenome annotator | `ANNOTATE_MITOFINDER`, `ANNOTATE_MITOFINDER_CURATED` |
| `medaka.sif` | Medaka polishing & `pysam` homopolymer curation | `MEDAKA_POLISH`, `CORRECT_HOMOPOLYMER_FRAMESHIFTS` |
| `gbdraw.sif` | Circular genome vector/raster rendering | `GBDRAW_PLOT` |
| `bandage.sif` | Bandage graph topology inspector | `RUN_BANDAGE_INFO` |
| `mummer4.sif` | MUMmer4 `dnadiff` reference alignment | `COMPARE_ASSEMBLY_DNADIFF` |
| `nucdiff.sif` | NucDiff structural variant comparison | `COMPARE_ASSEMBLY_NUCDIFF` |
| `nanoplot.sif` | NanoPlot interactive long-read QC | `RUN_NANOPLOT` |
| `sra_tools.sif` | NCBI SRA Toolkit (`fasterq-dump`) | `DOWNLOAD_SRA` |
| `enadownloader.sif` | Sanger ENA fastq downloader | `DOWNLOAD_ENA` |
| `seqkit.sif` | FASTA/FASTQ manipulation (optional utility) | Standalone CLI |

---

## 4. Execution Profiles & Executor Policy

In `nextflow.config`:
- **Default Executor**: Explicitly set to `executor = 'local'`.
- **CPU Allocation**: Heavy processes cap concurrency cleanly (`Math.min(16, params.max_cpus)` for DIAMOND/assemblers; `Math.min(8, params.max_cpus)` for Minimap2/MITOS2/MitoFinder/Medaka; `maxForks = 2` for network downloads).
- **Profiles**:
  - `standard` / `singularity` / `apptainer`: Runs `.sif` containers with dynamic host binds (`get_auto_binds()`).
  - `docker`: Sets `params.use_docker_images = true` and `params.auto_download_sifs = false` (skips `CHECK_SIFS` and pulls OCI Docker images directly).
  - `lsf` / `slurm`: Enables distributed HPC submission (`max_cpus = 16`, `auto_download_sifs = false`, retry on OOM/walltime exit codes `[140, 143, 137, 104, 134, 139]`).
  - `test`: Local singularity profile preconfigured with `assembler = "hifiasm"`.

### Dynamic Singularity Bind Mounts (`get_auto_binds()`):
Never hardcode `-B /my/path` into configs. `nextflow.config` dynamically resolves `projectDir`, `launchDir`, `params.outdir`, `params.singularity_bind`, and absolute paths found inside `samples.tsv`, binding each parent directory safely (with separate `-B` flags).

---

## 5. Coding Standards for AI Agents

### 1. Python Scripts in `bin/`:
- **Headless Matplotlib**: Every script importing `matplotlib` must configure headless rendering and writable cache:
  ```python
  import os
  os.environ.setdefault('MPLCONFIGDIR', '/tmp')
  import matplotlib
  matplotlib.use('Agg')
  import matplotlib.pyplot as plt
  ```
- **Dual Visual Output**: Save both raster (`dpi=300` PNG) and vector (PDF/SVG) outputs when generating plots.
- **Graceful Error Handling & Fallbacks**: Never crash with uncaught exceptions on empty inputs (e.g., 0 DIAMOND hits or 0 mapped reads); emit valid header-only TSVs or informative placeholders and exit cleanly.

### 2. Nextflow Modules in `modules/local/`:
- **Preserve Stubs**: Every process must maintain a functional `stub:` block matching its `output:` declarations.
- **Explicit Inputs/Outputs**: Use structured tuple channels (`tuple val(meta), path(...)`).
- **PublishDir Convention**: Publish to `${params.outdir}/${meta.clado_dir}/${meta.id}/<stage>` with `mode: 'copy'`.

---

## 6. Testing & Safe Verification Playbook

When modifying code or documentation, verify changes in order of safety:

1. **Automated Unit Test Suite (Core Python Logic)**:
   ```bash
   singularity exec -B . resources/singularity/mitos.sif \
       python3 -m unittest discover -s tests -p "test_core_pipeline_scripts.py" -v
   ```
   *Validates `rotate_and_shift.py` (unipartite `trnF` + multipartite target-only invariant), `compare_annotations_all.py`, `filter_assembly_contigs.py`, `correct_homopolymer_frameshifts.py`, and `validate_pipeline_inputs.py`.*

2. **Syntax & DAG Dry Run (Always Safe)**:
   ```bash
   nextflow run main.nf -stub-run
   ```
   *Validates Groovy syntax, process connections, channel signatures, and `nextflow.config` without touching real sequencing data.*

3. **Container & Database Check (Safe & Fast)**:
   ```bash
   bash bin/download_sifs.sh --check
   ```
   *Reports presence and sizes of all **18 `.sif` images** and the MITOS2 `Metazoa_RefSeq235` database.*

4. **Workflow Diagrams Regeneration**:
   ```bash
   bash bin/render_metro_map.sh
   singularity exec -B . resources/singularity/matplotlib.sif python3 scripts/render_pipeline_flowchart.py
   ```
   *Rebuilds all 8 `nf-metro` maps (SVG, PNG, animated SVG, interactive HTML) and both 300-DPI poster flowcharts.*
