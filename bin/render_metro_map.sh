#!/usr/bin/env bash
# =============================================================================
# bin/render_metro_map.sh
# Renderizado automatizado de mapas de metro estilo nf-core con Seqera nf-metro
# Genera mapas globales y sub-recorridos en español e inglés (SVG, PNG, HTML)
# =============================================================================

set -euo pipefail

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DOCS_IMG="${BASE_DIR}/docs/images"

# Resolución portable de nf-metro: variable de entorno -> PATH -> conda local
if [[ -n "${NF_METRO_BIN:-}" && -x "${NF_METRO_BIN}" ]]; then
    NF_METRO="${NF_METRO_BIN}"
elif command -v nf-metro &>/dev/null; then
    NF_METRO="$(command -v nf-metro)"
elif [[ -x "${HOME}/miniconda3/envs/nfmetro/bin/nf-metro" ]]; then
    NF_METRO="${HOME}/miniconda3/envs/nfmetro/bin/nf-metro"
elif [[ -x "/home/aguse/miniconda3/envs/nfmetro/bin/nf-metro" ]]; then
    NF_METRO="/home/aguse/miniconda3/envs/nfmetro/bin/nf-metro"
else
    echo "Error: nf-metro no encontrado en PATH ni en entornos conda conocidos." >&2
    echo "Configura NF_METRO_BIN=/ruta/a/nf-metro o instala con:" >&2
    echo "  conda create -n nfmetro python=3.11 -y && conda activate nfmetro && pip install nf-metro" >&2
    exit 1
fi

echo "================================================================="
echo "Renderizando Mapas de Metro (nf-metro) para mito_nextflow"
echo "Binario nf-metro   : ${NF_METRO}"
echo "Directorio salida  : ${DOCS_IMG}"
echo "================================================================="

mkdir -p "${DOCS_IMG}"

MAPS=(
    "mito_metro_global"
    "mito_metro_etapa_1_2"
    "mito_metro_etapa_3_4"
    "mito_metro_etapa_5_6"
    "mito_metro_global_en"
    "mito_metro_stage_1_2_en"
    "mito_metro_stage_3_4_en"
    "mito_metro_stage_5_6_en"
)

for map in "${MAPS[@]}"; do
    mmd_file="${DOCS_IMG}/${map}.mmd"
    if [ -f "${mmd_file}" ]; then
        echo "Procesando ${map}..."
        "${NF_METRO}" render "${mmd_file}" \
            -o "${DOCS_IMG}/${map}.svg" \
            -o "${DOCS_IMG}/${map}.png" \
            -o "${DOCS_IMG}/${map}_interactive.html"

        "${NF_METRO}" render --animate "${mmd_file}" \
            -o "${DOCS_IMG}/${map}_animated.svg"
    else
        echo "Aviso: Archivo ${mmd_file} no encontrado, omitiendo."
    fi
done

echo "================================================================="
echo "Renderizado completado con éxito."
echo "Archivos generados en ${DOCS_IMG}:"
ls -lh "${DOCS_IMG}"/mito_metro_*
echo "================================================================="
