#!/usr/bin/env bash
# =============================================================================
# bin/benchmark_autocycler_pacbio.sh
# Ejecuta el benchmark de Autocycler dentro del contenedor de Singularity
# =============================================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"
SIF="${ROOT_DIR}/resources/singularity/autocycler.sif"
OUT_DIR="${ROOT_DIR}/benchmark_results_pacbio"

mkdir -p "$OUT_DIR"

echo "================================================================="
echo " BENCHMARK PACBIO HIFI: Autocycler (Myloasm+Flye) vs (Todos)     "
echo "================================================================="

# Set 1: Litoditis marina
LIT_FQ="${ROOT_DIR}/results/clado_5/Litoditis_marina/diamond/mt_Litoditis_marina.fq.gz"
if [ -f "$LIT_FQ" ]; then
    echo "Ejecutando Benchmark sobre Litoditis marina..."
    singularity exec -B /mnt/d:/mnt/d "$SIF" python3 \
        "${ROOT_DIR}/bin/benchmark_autocycler_pacbio.py" \
        "Litoditis_marina" \
        "$LIT_FQ" \
        15000 \
        "$OUT_DIR"
else
    echo "ADVERTENCIA: No se encontró FASTQ de Litoditis marina en $LIT_FQ"
fi

# Set 2: Caenorhabditis elegans
CE_FQ="${ROOT_DIR}/results/clado_5/Caenorhabditis_elegans_SRR32616304/diamond/mt_Caenorhabditis_elegans_SRR32616304.fq.gz"
if [ -f "$CE_FQ" ]; then
    echo "Ejecutando Benchmark sobre Caenorhabditis elegans (SRR32616304)..."
    singularity exec -B /mnt/d:/mnt/d "$SIF" python3 \
        "${ROOT_DIR}/bin/benchmark_autocycler_pacbio.py" \
        "Caenorhabditis_elegans_SRR32616304" \
        "$CE_FQ" \
        13794 \
        "$OUT_DIR"
else
    echo "ADVERTENCIA: No se encontró FASTQ de C. elegans en $CE_FQ"
fi

echo "Benchmark completado. Resultados en $OUT_DIR"
