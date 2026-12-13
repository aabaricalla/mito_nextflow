#!/usr/bin/env bash
# run_mitophast_phylogeny.sh
# ---------------------------
# Ejecuta el análisis filogenético y de orden génico (sintenia) automatizado
# mediante MitoPhAST V3.0 sobre los GenBanks anotados por mito_nextflow.
#
# Uso:
#   ./run_mitophast_phylogeny.sh <directorio_con_genbanks> <directorio_salida> [num_hilos]

set -euo pipefail

MITOPHAST_ENV="/home/aguse/miniconda3/envs/mitophast"
MITOPHAST_SCRIPT="/mnt/d/lauka/proteinas/mitophast/MitoPhAST/V3.0/run_pipeline.pl"

INPUT_DIR="${1:-/mnt/d/mitogenomas/mito_nextflow/results}"
OUTPUT_DIR="${2:-/mnt/d/mitogenomas/mito_nextflow/results/phylogeny_mitophast}"
THREADS="${3:-4}"

echo "================================================================================"
echo "  MITO-NEXTFLOW -> MITOPHAST V3.0 FILOGENIA Y ANÁLISIS DE ORDEN GÉNICO"
echo "================================================================================"
echo "Directorio de entrada: ${INPUT_DIR}"
echo "Directorio de salida : ${OUTPUT_DIR}"
echo "Hilos de cómputo     : ${THREADS}"
echo "Entorno Miniconda    : ${MITOPHAST_ENV}"
echo "================================================================================"

if [ ! -f "${MITOPHAST_SCRIPT}" ]; then
    echo "[ERROR] No se encontró el script de MitoPhAST en: ${MITOPHAST_SCRIPT}"
    exit 1
fi

if [ ! -d "${MITOPHAST_ENV}" ]; then
    echo "[ERROR] No se encontró el entorno miniconda en: ${MITOPHAST_ENV}"
    exit 1
fi

mkdir -p "${OUTPUT_DIR}"

# Directorio temporal para recolectar GenBanks anotados
COLLECTED_DIR="${OUTPUT_DIR}/collected_genbanks"
mkdir -p "${COLLECTED_DIR}"

echo "[1/3] Recolectando archivos GenBank (*.gb, *.genbank) de resultados..."
find "${INPUT_DIR}" -type f \( -name "*curated*.gb" -o -name "*mitogenome*.gb" \) -exec cp {} "${COLLECTED_DIR}/" \;

TOTAL_GB=$(find "${COLLECTED_DIR}" -type f -name "*.gb" | wc -l)
echo "      Total de genomas anotados encontrados: ${TOTAL_GB}"

if [ "${TOTAL_GB}" -lt 2 ]; then
    echo "[AVISO] Se requieren al menos 2 genomas para reconstrucción filogenética."
fi

echo "[2/3] Ejecutando MitoPhAST V3.0 (Código Genético 5 - Invertebrados, orientación COX1)..."
"${MITOPHAST_ENV}/bin/perl" "${MITOPHAST_SCRIPT}" \
    -in "${COLLECTED_DIR}" \
    -out "${OUTPUT_DIR}/analysis" \
    --summarize \
    --build_trees \
    -mito_gcode 5 \
    -mode custom \
    -pcg all \
    -chars nt \
    --gene_order \
    -ori COX1 \
    -cpu "${THREADS}" \
    -interactive off

echo "[3/3] Análisis filogenético y de sintenia completado con éxito."
echo "Resultados disponibles en: ${OUTPUT_DIR}/analysis"
