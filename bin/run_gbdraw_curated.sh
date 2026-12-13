#!/usr/bin/env bash
set -e
source /home/aguse/miniconda3/etc/profile.d/conda.sh
conda activate nf
export PATH="/home/aguse/miniconda3/envs/singularity/bin:$PATH"

BASE_DIR="/mnt/d/mitogenomas/mito_nextflow"
ANNOT_DIR="${BASE_DIR}/results/clado_5/Caenorhabditis_elegans_ONT_SRR10028110/homopolymer_curation/annotation"
CURATED_DIR="${BASE_DIR}/results/clado_5/Caenorhabditis_elegans_ONT_SRR10028110/homopolymer_curation"

GB_FILE="${ANNOT_DIR}/result.gb"
DEPTH_FILE="${ANNOT_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated_depth.tsv"
COLORS_TSV="${BASE_DIR}/resources/gbdraw_colors.tsv"
PREFIX="${ANNOT_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated_mitogenome_plot"

COLOR_OPT=""
if [ -s "${COLORS_TSV}" ]; then
    COLOR_OPT="-d ${COLORS_TSV} -p psyche"
fi

echo "=== Generando Gráfico Circular con gbdraw (PNG) ==="
singularity exec \
    --no-home --pid \
    -B "${BASE_DIR}" -B /mnt,/mnt/d,/mnt/c \
    "${BASE_DIR}/resources/singularity/gbdraw.sif" \
    gbdraw circular \
        --gbk "${GB_FILE}" \
        --depth "${DEPTH_FILE}" \
        -o "${PREFIX}" \
        -f png \
        ${COLOR_OPT} \
        --depth_color '#4A90E2' \
        --track_type middle \
        -l bottom \
        --labels out \
        --resolve_overlaps \
        --legend_box_size 60 \
        --legend_font_size 50 \
        --label_font_size 32 \
        --definition_font_size 36 \
        --depth_tick_font_size 20 || \
singularity exec \
    --no-home --pid \
    -B "${BASE_DIR}" -B /mnt,/mnt/d,/mnt/c \
    "${BASE_DIR}/resources/singularity/gbdraw.sif" \
    gbdraw circular \
        --gbk "${GB_FILE}" \
        --depth "${DEPTH_FILE}" \
        -o "${PREFIX}" \
        -f png \
        ${COLOR_OPT} \
        --depth_color '#4A90E2' \
        --track_type middle \
        -l bottom

echo "=== Generando Gráfico Circular con gbdraw (SVG) ==="
singularity exec \
    --no-home --pid \
    -B "${BASE_DIR}" -B /mnt,/mnt/d,/mnt/c \
    "${BASE_DIR}/resources/singularity/gbdraw.sif" \
    gbdraw circular \
        --gbk "${GB_FILE}" \
        --depth "${DEPTH_FILE}" \
        -o "${PREFIX}" \
        -f svg \
        ${COLOR_OPT} \
        --depth_color '#4A90E2' \
        --track_type middle \
        -l bottom \
        --labels out \
        --resolve_overlaps \
        --legend_box_size 60 \
        --legend_font_size 50 \
        --label_font_size 32 \
        --definition_font_size 36 \
        --depth_tick_font_size 20 || \
singularity exec \
    --no-home --pid \
    -B "${BASE_DIR}" -B /mnt,/mnt/d,/mnt/c \
    "${BASE_DIR}/resources/singularity/gbdraw.sif" \
    gbdraw circular \
        --gbk "${GB_FILE}" \
        --depth "${DEPTH_FILE}" \
        -o "${PREFIX}" \
        -f svg \
        ${COLOR_OPT} \
        --depth_color '#4A90E2' \
        --track_type middle \
        -l bottom

# Copiar también los gráficos al directorio homopolymer_curation para fácil acceso
cp "${PREFIX}.png" "${CURATED_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated_mitogenome_plot.png"
cp "${PREFIX}.svg" "${CURATED_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated_mitogenome_plot.svg"

# Estandarizar nombres de la anotación final en homopolymer_curation/
cp "${GB_FILE}" "${CURATED_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated.gb"
cp "${ANNOT_DIR}/result.gff" "${CURATED_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated.gff"
cp "${ANNOT_DIR}/result.bed" "${CURATED_DIR}/Caenorhabditis_elegans_ONT_SRR10028110_curated.bed"

echo "=== Proceso de visualización con gbdraw completado exitosamente ==="
