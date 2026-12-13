// =============================================================================
// modules/local/gbdraw.nf
// Visualización gráfica circular del mitogenoma y track de profundidad con gbdraw
// Configuración original con paleta psyche y renderizado de ultra-alta resolución (CairoSVG 3x)
// =============================================================================

process GBDRAW_PLOT {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(gb), path(depth)
        
    output:
        tuple val(meta), path("${meta.id}_mitogenome_plot.png"), path("${meta.id}_mitogenome_plot.svg"), emit: plots
        
    script:
    def prefix = "${meta.id}_mitogenome_plot"
    """
    if [ -s "${gb}" ]; then
        if [ -s "${depth}" ]; then
            gbdraw circular \
                --gbk "${gb}" \
                --depth "${depth}" \
                -o "${prefix}" \
                -f png,svg \
                -p psyche \
                --separate_strands \
                --labels out || \
            gbdraw circular \
                --gbk "${gb}" \
                -o "${prefix}" \
                -f png,svg \
                -p psyche \
                --separate_strands \
                --labels out || true
        else
            gbdraw circular \
                --gbk "${gb}" \
                -o "${prefix}" \
                -f png,svg \
                -p psyche \
                --separate_strands \
                --labels out || true
        fi

        # En GenBank multiregistro, gbdraw puede emitir ${prefix}_<contig>.svg/.png
        if [ ! -f "${prefix}.svg" ]; then
            first_svg=\$(ls ${prefix}_*.svg 2>/dev/null | head -n 1 || true)
            [ -n "\$first_svg" ] && cp -f "\$first_svg" "${prefix}.svg"
        fi
        if [ ! -f "${prefix}.png" ]; then
            first_png=\$(ls ${prefix}_*.png 2>/dev/null | head -n 1 || true)
            [ -n "\$first_png" ] && cp -f "\$first_png" "${prefix}.png"
        fi

        if [ -s "${prefix}.svg" ]; then
            cairosvg "${prefix}.svg" -o "${prefix}.tmp.png" --scale 3 && mv -f "${prefix}.tmp.png" "${prefix}.png" || rm -f "${prefix}.tmp.png"
        fi
    fi
    [ -f "${prefix}.png" ] || touch "${prefix}.png"
    [ -f "${prefix}.svg" ] || touch "${prefix}.svg"
    """

    stub:
    """
    touch "${meta.id}_mitogenome_plot.png" "${meta.id}_mitogenome_plot.svg"
    """
}
