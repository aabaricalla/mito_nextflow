#!/usr/bin/env bash
set -e
source /home/aguse/miniconda3/etc/profile.d/conda.sh
conda activate nf
export PATH="/home/aguse/miniconda3/envs/singularity/bin:$PATH"

BASE_DIR="/mnt/d/mitogenomas/mito_nextflow"
SAMPLE_DIR="${BASE_DIR}/results/clado_5/Caenorhabditis_elegans_ONT_SRR10028110"
CURATED_DIR="${SAMPLE_DIR}/homopolymer_curation"
OUT_DIR="${CURATED_DIR}/annotation"

mkdir -p "${OUT_DIR}"

CURATED_FASTA="${CURATED_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated.fasta"
INPUT_FASTA="${OUT_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated.fasta"

# Estandarizar cabecera FASTA a contig_2 para coincidir con la nomenclatura de coordenadas
awk '/^>/ {print ">contig_2"; next} {print}' "${CURATED_FASTA}" > "${INPUT_FASTA}"

echo "=== Paso 1: Ejecutando MITOS2 en Ensamble Curado ==="
singularity exec \
    --no-home --pid \
    -B "${BASE_DIR}" -B /mnt,/mnt/d,/mnt/c \
    "${BASE_DIR}/resources/singularity/mitos.sif" \
    python3 "${BASE_DIR}/bin/run_mitos_annotation.py" \
        "${INPUT_FASTA}" \
        5 \
        "${BASE_DIR}/resources/mitos_db" \
        "Metazoa_RefSeq235" \
        "${OUT_DIR}" \
        8

echo "=== Anotación MITOS2 completada exitosamente ==="
