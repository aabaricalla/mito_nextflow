#!/usr/bin/env bash
# ==============================================================================
# run_batch_farm22.sh
# ------------------------------------------------------------------------------
# Launcher escalonado de mito_nextflow para lotes TSV en Sanger farm22 (LSF).
# Mantiene un --outdir compartido (reutilización de resultados y referencias),
# aísla workDir y sesión .nextflow por lote (evitando locks concurrentes),
# y protege recursos Lustre/TMPDIR/Singularity en farm22.
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"

OUTDIR="${BASE_DIR}/results"
OUTDIR_EXPLICIT="false"
WORK_ROOT="${BASE_DIR}/work_batches"
LOG_DIR="${BASE_DIR}/logs_farm22"
PROFILE="lsf"
QUEUE=""
ASSEMBLER="autocycler"
CLEAN_WORK="false"
KEEP_RAW_FASTQ="false"
RESUME="false"
DRY_RUN="false"
MAX_CPUS=""
MAX_MEM=""
SAMPLES_FILES=()

usage() {
    cat <<EOF
Uso:
  bash scripts/run_batch_farm22.sh --samples <lote.tsv> [opciones]

Opciones:
  -s, --samples <file.tsv>    Archivo TSV del lote (puede repetirse varias veces)
  -o, --outdir <dir>          Directorio de salida compartido (defecto: ${BASE_DIR}/results; en --dry-run: results_dry_run)
  -w, --work-root <dir>       Raíz de workDirs aislados por lote (defecto: ${BASE_DIR}/work_batches)
  -p, --profile <name>        Perfil Nextflow (defecto: lsf; ej. lsf, slurm, singularity)
  -q, --queue <name>          Cola LSF/Slurm opcional (--queue para nextflow)
  -a, --assembler <name>      Ensamblador: autocycler | hifiasm | flye (defecto: autocycler)
      --max-cpus <N>          Límite opcional de CPUs por proceso
      --max-mem <STR>         Límite opcional de memoria (ej. 64.GB)
      --keep-raw-fastq        Conserva copias de FASTQs crudos en <outdir>/data/ (por defecto false para ahorrar Lustre)
      --clean-work            Elimina el workDir aislado de este lote si finaliza exitoso
      --resume                Activa -resume de Nextflow (reutiliza sesión aislada del lote)
      --dry-run               Ejecuta en modo -stub-run para validar sintaxis y DAG
  -h, --help                  Muestra esta ayuda

Ejemplos:
  # Prueba DAG sin contaminar results/:
  bash scripts/run_batch_farm22.sh -s batches_farm22/pilot_diversity/pilot_diversity_batch_09.tsv --dry-run

  # Ejecución real en farm22 (LSF) desde un job coordinador o login node:
  bash scripts/run_batch_farm22.sh -s batches_farm22/pilot_diversity/pilot_diversity_batch_09.tsv --queue normal --clean-work
EOF
}

require_arg() {
    if [[ $# -lt 2 ]] || [[ -z "${2:-}" ]]; then
        echo "[ERROR] La opción '$1' requiere un argumento." >&2
        exit 1
    fi
}

abs_path() {
    local p="$1"
    if [[ "$p" == /* ]]; then
        echo "$p"
    else
        echo "$(pwd)/$p"
    fi
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -s|--samples)
            require_arg "$1" "${2:-}"
            SAMPLES_FILES+=("$2")
            shift 2
            ;;
        -o|--outdir)
            require_arg "$1" "${2:-}"
            OUTDIR="$2"
            OUTDIR_EXPLICIT="true"
            shift 2
            ;;
        -w|--work-root)
            require_arg "$1" "${2:-}"
            WORK_ROOT="$2"
            shift 2
            ;;
        -p|--profile)
            require_arg "$1" "${2:-}"
            PROFILE="$2"
            shift 2
            ;;
        -q|--queue)
            require_arg "$1" "${2:-}"
            QUEUE="$2"
            shift 2
            ;;
        -a|--assembler)
            require_arg "$1" "${2:-}"
            ASSEMBLER="$2"
            shift 2
            ;;
        --max-cpus)
            require_arg "$1" "${2:-}"
            MAX_CPUS="$2"
            shift 2
            ;;
        --max-mem)
            require_arg "$1" "${2:-}"
            MAX_MEM="$2"
            shift 2
            ;;
        --keep-raw-fastq)
            if [[ "${2:-}" == "true" || "${2:-}" == "false" ]]; then
                KEEP_RAW_FASTQ="$2"
                shift 2
            else
                KEEP_RAW_FASTQ="true"
                shift
            fi
            ;;
        --clean-work)
            if [[ "${2:-}" == "true" || "${2:-}" == "false" ]]; then
                CLEAN_WORK="$2"
                shift 2
            else
                CLEAN_WORK="true"
                shift
            fi
            ;;
        --resume)
            RESUME="true"
            shift
            ;;
        --dry-run)
            DRY_RUN="true"
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "[ERROR] Argumento desconocido: $1" >&2
            usage
            exit 1
            ;;
    esac
done

if [[ ${#SAMPLES_FILES[@]} -eq 0 ]]; then
    echo "[ERROR] Debe especificar al menos un archivo con --samples <lote.tsv>." >&2
    usage
    exit 1
fi

if ! command -v nextflow &> /dev/null; then
    echo "[ERROR] 'nextflow' no se encuentra en el PATH." >&2
    exit 1
fi

if [[ "${DRY_RUN}" == "true" && "${OUTDIR_EXPLICIT}" == "false" ]]; then
    OUTDIR="${BASE_DIR}/results_dry_run"
fi

OUTDIR="$(abs_path "${OUTDIR}")"
WORK_ROOT="$(abs_path "${WORK_ROOT}")"
LOG_DIR="$(abs_path "${LOG_DIR}")"

mkdir -p "${OUTDIR}" "${WORK_ROOT}" "${LOG_DIR}" "${WORK_ROOT}/.singularity_tmp"

# Aislar cachés y scratch de JVM / Singularity fuera de $HOME y /tmp
export NXF_OPTS="${NXF_OPTS:--Xms512m -Xmx4g}"
export NXF_SINGULARITY_CACHEDIR="${NXF_SINGULARITY_CACHEDIR:-${BASE_DIR}/resources/singularity}"
export SINGULARITY_CACHEDIR="${SINGULARITY_CACHEDIR:-${BASE_DIR}/resources/singularity}"
export SINGULARITY_TMPDIR="${SINGULARITY_TMPDIR:-${WORK_ROOT}/.singularity_tmp}"
export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-${WORK_ROOT}/.singularity_tmp}"

for SAMPLE_FILE in "${SAMPLES_FILES[@]}"; do
    if [[ ! -f "${SAMPLE_FILE}" ]] && [[ -f "${BASE_DIR}/${SAMPLE_FILE}" ]]; then
        SAMPLE_FILE="${BASE_DIR}/${SAMPLE_FILE}"
    fi
    if [[ ! -f "${SAMPLE_FILE}" ]]; then
        echo "[ERROR] No se encontró el archivo TSV: ${SAMPLE_FILE}" >&2
        exit 1
    fi
    SAMPLE_ABS="$(cd "$(dirname "${SAMPLE_FILE}")" && pwd)/$(basename "${SAMPLE_FILE}")"

    ACTIVE_COUNT=$(awk 'NR>1 && $0 !~ /^[[:space:]]*#/ && NF>0 {c++} END {print c+0}' "${SAMPLE_ABS}")
    if [[ "${ACTIVE_COUNT}" -eq 0 ]]; then
        echo "[AVISO] '${SAMPLE_ABS}' no contiene filas activas (solo archivadas/comentadas). Se omite." >&2
        continue
    fi

    BATCH_NAME="$(basename "${SAMPLE_ABS}" .tsv)"
    BATCH_WORK="${WORK_ROOT}/${BATCH_NAME}"
    SESSION_DIR="${WORK_ROOT}/.nf_sessions/${BATCH_NAME}"
    BATCH_LOG="${LOG_DIR}/${BATCH_NAME}.nextflow.log"
    RUN_NAME="${BATCH_NAME}_$(date +%Y%m%d_%H%M%S)"
    mkdir -p "${BATCH_WORK}" "${SESSION_DIR}"

    CMD=(
        nextflow -log "${BATCH_LOG}" run "${BASE_DIR}/main.nf"
        -profile "${PROFILE}"
        -work-dir "${BATCH_WORK}"
        --samples_table "${SAMPLE_ABS}"
        --outdir "${OUTDIR}"
        --assembler "${ASSEMBLER}"
        --keep_raw_fastq "${KEEP_RAW_FASTQ}"
        --run_id "${RUN_NAME}"
    )

    if [[ -n "${QUEUE}" ]]; then
        CMD+=(--queue "${QUEUE}")
    fi
    if [[ -n "${MAX_CPUS}" ]]; then
        CMD+=(--max_cpus "${MAX_CPUS}")
    fi
    if [[ -n "${MAX_MEM}" ]]; then
        CMD+=(--max_memory "${MAX_MEM}")
    fi
    if [[ "${RESUME}" == "true" ]]; then
        CMD+=(-resume)
    else
        CMD+=(-name "${RUN_NAME}")
    fi
    if [[ "${DRY_RUN}" == "true" ]]; then
        CMD+=(-stub-run)
    fi

    echo "=============================================================================="
    echo " Lanzando lote  : ${BATCH_NAME} (${ACTIVE_COUNT} muestras activas)"
    echo " Tabla TSV      : ${SAMPLE_ABS}"
    echo " Outdir común   : ${OUTDIR}"
    echo " WorkDir aislado: ${BATCH_WORK}"
    echo " Sesión NF      : ${SESSION_DIR}"
    echo " Log Nextflow   : ${BATCH_LOG}"
    echo " Perfil         : ${PROFILE} ${QUEUE:+(cola: ${QUEUE})}"
    echo " Keep raw FASTQ : ${KEEP_RAW_FASTQ}"
    echo "=============================================================================="

    STATUS=0
    (cd "${SESSION_DIR}" && "${CMD[@]}") || STATUS=$?

    if [[ ${STATUS} -eq 0 ]] && [[ "${CLEAN_WORK}" == "true" ]] && [[ "${DRY_RUN}" != "true" ]]; then
        echo "[LIMPIEZA] Lote '${BATCH_NAME}' completado con éxito. Eliminando workDir aislado: ${BATCH_WORK}"
        rm -rf "${BATCH_WORK}"
    elif [[ ${STATUS} -ne 0 ]]; then
        echo "[ERROR] El lote '${BATCH_NAME}' falló con código ${STATUS}. Se conserva ${BATCH_WORK} para -resume." >&2
        exit "${STATUS}"
    fi
done

echo "[OK] Ejecución de lote(s) finalizada correctamente."
