#!/usr/bin/env bash
# ==============================================================================
# PIPELINE DE DESCUBRIMIENTO, PROCESAMIENTO Y ANÁLISIS DE LONG READS DE NEMATODOS
# ==============================================================================
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"
DMND_DEFAULT="${BASE_DIR}/config/celegans.dmnd"
MATPLOTLIB_SIF="${BASE_DIR}/resources/singularity/matplotlib.sif"

echo "=============================================================================="
echo " PASO 1: Consulta y Extracción de Metadatos (NCBI-SRA & CNCB-GSA)"
echo "=============================================================================="
python3 "${SCRIPT_DIR}/1_fetch_nematode_longreads.py" \
    --output "${BASE_DIR}/nematoda_longreads_metadata.tsv" \
    "$@"

echo ""
echo "=============================================================================="
echo " PASO 2: Generación de Tabla(s) de Entrada para mito_nextflow (samples.tsv)"
echo "=============================================================================="
python3 "${SCRIPT_DIR}/2_generate_mito_samplesheet.py" \
    --input "${BASE_DIR}/nematoda_longreads_metadata.tsv" \
    --output "${BASE_DIR}/samples_mito_nextflow.tsv" \
    --dmnd "${DMND_DEFAULT}" \
    -n 0

echo ""
echo "=============================================================================="
echo " PASO 3: Resumen Estadístico, Alertas de Representación y Gráficos"
echo "=============================================================================="
if command -v singularity &> /dev/null && [ -f "${MATPLOTLIB_SIF}" ]; then
    singularity exec -B "/mnt/d:/mnt/d" "${MATPLOTLIB_SIF}" \
        python3 "${SCRIPT_DIR}/3_summarize_metadata_plots.py" \
        --input "${BASE_DIR}/nematoda_longreads_metadata.tsv" \
        --output-dir "${BASE_DIR}/reporte_longreads_nematodos"
else
    python3 "${SCRIPT_DIR}/3_summarize_metadata_plots.py" \
        --input "${BASE_DIR}/nematoda_longreads_metadata.tsv" \
        --output-dir "${BASE_DIR}/reporte_longreads_nematodos"
fi

echo ""
echo "=============================================================================="
echo " ¡TODOS LOS PASOS SE COMPLETARON CON ÉXITO!"
echo " Archivos generados en ${BASE_DIR}:"
echo "  - Metadatos Maestros  : ${BASE_DIR}/nematoda_longreads_metadata.tsv"
echo "  - Estado Incremental  : ${BASE_DIR}/.nematoda_longreads_metadata.tsv.state.json"
echo "  - Tabla mito_nextflow : ${BASE_DIR}/samples_mito_nextflow.tsv"
echo "  - Reporte y Gráficos  : ${BASE_DIR}/reporte_longreads_nematodos/"
echo "=============================================================================="
