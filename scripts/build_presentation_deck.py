#!/usr/bin/env python3
"""
build_presentation_deck.py
--------------------------
Genera una presentación profesional en PowerPoint (.pptx) para MITO-NEXTFLOW
basada en walkthrough.md y README.md, con diapositivas dedicadas para
tablas comparativas, gráficos de ejecución, ventajas y tests empíricos.
"""

import os
import sys
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE

# Rutas de proyecto y assets
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.dirname(SCRIPT_DIR)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
ASSETS_DIR = os.path.join(SCRIPT_DIR, "poster_assets")
OUTPUT_PPTX = os.path.join(PROJECT_DIR, "presentacion_mito_nextflow.pptx")

# Paleta de colores profesionales
NAVY = RGBColor(15, 34, 61)         # #0f223d - Primario / Títulos
STEEL = RGBColor(30, 58, 95)        # #1e3a5f - Secundario
TEAL = RGBColor(2, 132, 199)        # #0284c7 - Acento / Destacados
GOLD = RGBColor(217, 119, 6)        # #d97706 - Alertas / Hallazgos clave
DARK_GRAY = RGBColor(51, 65, 85)    # #334155 - Texto cuerpo
LIGHT_BG = RGBColor(248, 250, 252)  # #f8fafc - Fondo suave
CARD_BG = RGBColor(255, 255, 255)   # #ffffff - Fondo tarjetas
BORDER_COLOR = RGBColor(226, 232, 240) # #e2e8f0
GREEN = RGBColor(22, 101, 52)       # #166534 - Éxito / Validados
RED = RGBColor(153, 27, 27)         # #991b1b - Errores / Purgados

prs = Presentation()
prs.slide_width = Inches(13.333)  # 16:9 widescreen
prs.slide_height = Inches(7.5)
blank_layout = prs.slide_layouts[6]

def add_header(slide, title_text, category_text="MITO-NEXTFLOW | PIPELINE DSL2"):
    # Header banner
    header_box = slide.shapes.add_textbox(Inches(0.8), Inches(0.4), Inches(11.7), Inches(1.1))
    tf = header_box.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
    
    # Category tag
    p_cat = tf.paragraphs[0]
    p_cat.text = category_text.upper()
    p_cat.font.name = "Arial"
    p_cat.font.size = Pt(11)
    p_cat.font.bold = True
    p_cat.font.color.rgb = TEAL
    
    # Title
    p_title = tf.add_paragraph()
    p_title.text = title_text
    p_title.font.name = "Arial"
    p_title.font.size = Pt(24)
    p_title.font.bold = True
    p_title.font.color.rgb = NAVY

def add_card(slide, left, top, width, height, title="", bg_color=CARD_BG, border_color=BORDER_COLOR):
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
    shape.fill.solid()
    shape.fill.fore_color.rgb = bg_color
    shape.line.color.rgb = border_color
    shape.line.width = Pt(1.5)
    
    if title:
        tb = slide.shapes.add_textbox(left + Inches(0.2), top + Inches(0.15), width - Inches(0.4), Inches(0.4))
        tf = tb.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0
        p = tf.paragraphs[0]
        p.text = title
        p.font.name = "Arial"
        p.font.size = Pt(14)
        p.font.bold = True
        p.font.color.rgb = STEEL
    return shape

# -------------------------------------------------------------
# SLIDE 1: PORTADA
# -------------------------------------------------------------
s1 = prs.slides.add_slide(blank_layout)
# Fondo navy
bg1 = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, Inches(13.333), Inches(7.5))
bg1.fill.solid()
bg1.fill.fore_color.rgb = NAVY
bg1.line.fill.background()

# Tarjeta de portada
c1 = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(1.2), Inches(1.2), Inches(10.933), Inches(5.1))
c1.fill.solid()
c1.fill.fore_color.rgb = RGBColor(255, 255, 255)
c1.line.color.rgb = TEAL
c1.line.width = Pt(2)

tb1 = s1.shapes.add_textbox(Inches(1.8), Inches(1.8), Inches(9.7), Inches(3.9))
tf1 = tb1.text_frame
tf1.word_wrap = True

p = tf1.paragraphs[0]
p.text = "PIPELINE REPRODUCIBLE DSL2 EN NEXTFLOW"
p.font.name = "Arial"
p.font.size = Pt(13)
p.font.bold = True
p.font.color.rgb = TEAL

p = tf1.add_paragraph()
p.text = "MITO-NEXTFLOW"
p.font.name = "Arial"
p.font.size = Pt(40)
p.font.bold = True
p.font.color.rgb = NAVY

p = tf1.add_paragraph()
p.text = "Ensamblaje, Curación, Anotación y Análisis Comparativo de Genomas Mitocondriales en Nematodos"
p.font.name = "Arial"
p.font.size = Pt(18)
p.font.bold = True
p.font.color.rgb = STEEL

p = tf1.add_paragraph()
p.space_before = Pt(24)
p.text = "• Arquitectura autocontenida de configuración cero con contenedores Singularity / Apptainer.\n" \
         "• Decisiones algorítmicas sustentadas en benchmarks experimentales rigurosos.\n" \
         "• Resolución multi-clado: recuperación de genes crípticos, filtrado topológico y pulido neuronal."
p.font.name = "Arial"
p.font.size = Pt(14)
p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 2: DESAFÍOS BIOLÓGICOS EN NEMATODA
# -------------------------------------------------------------
s2 = prs.slides.add_slide(blank_layout)
add_header(s2, "Motivación y Retos Biológicos en el Phylum Nematoda", "CONTEXTO BIOLÓGICO")

# 3 tarjetas de retos
add_card(s2, Inches(0.8), Inches(1.8), Inches(3.6), Inches(4.9), "1. Pérdida Ancestral de ATP8")
tb = s2.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(3.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Ausencia ancestral de atp8 en la gran mayoría de Chromadorea y Rhabditida (12 PCGs canónicos).\n\n" \
                        "• Las bases metazoarias estándar contienen atp8, induciendo a anotadores automáticos a generar falsos positivos.\n\n" \
                        "• Los falsos positivos de atp8 desplazan o suprimen la anotación genuina de atp6."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s2, Inches(4.8), Inches(1.8), Inches(3.6), Inches(4.9), "2. Diversidad Arquitectural")
tb = s2.shapes.add_textbox(Inches(5.0), Inches(2.4), Inches(3.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Espectro amplio: desde moléculas circulares unipartitas clásicas (~14-16 kb) hasta genomas multipartitos complejos.\n\n" \
                        "• Caso Dioctophyme renale: mitogenoma fragmentado en 11 minicírculos circulares independientes.\n\n" \
                        "• Los ensambladores estándar asumen un único círculo y descartan cóntigos legítimos."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s2, Inches(8.8), Inches(1.8), Inches(3.6), Inches(4.9), "3. Singularidades de Secuencia")
tb = s2.shapes.add_textbox(Inches(9.0), Inches(2.4), Inches(3.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Código genético mitocondrial de invertebrados (código 5) con codones de inicio/parada alternativos.\n\n" \
                        "• tRNAs atípicos: pérdida frecuente del brazo T o brazo D, confundiendo modelos de covarianza canónicos.\n\n" \
                        "• Contenido AT extremo (>75-80%) y homopolímeros propensos a indels en lecturas largas (ONT)."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 3: ARQUITECTURA MODULAR (DIAGRAMA)
# -------------------------------------------------------------
s3 = prs.slides.add_slide(blank_layout)
add_header(s3, "Arquitectura Modular del Pipeline Nextflow DSL2", "FLUJO DE TRABAJO")

flowchart_path = os.path.join(ASSETS_DIR, "pipeline_flowchart_es.png")
if os.path.exists(flowchart_path):
    s3.shapes.add_picture(flowchart_path, Inches(0.8), Inches(1.7), Inches(7.5), Inches(5.2))

add_card(s3, Inches(8.6), Inches(1.7), Inches(3.9), Inches(5.2), "Pilares de Diseño DSL2")
tb = s3.shapes.add_textbox(Inches(8.8), Inches(2.3), Inches(3.5), Inches(4.4))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Configuración Cero:\n" \
                        "Auto-detección y descarga de imágenes Singularity (.sif) y montaje de rutas de host.\n\n" \
                        "2. Aislamiento Estricto:\n" \
                        "Cada muestra se ejecuta en subdirectorios por clado con limpieza segura de work/.\n\n" \
                        "3. Doble Motor de Anotación:\n" \
                        "Integración sinérgica de MITOS2 y MitoFinder para máxima recuperación génica.\n\n" \
                        "4. Trazabilidad Completa:\n" \
                        "Emisión simultánea de GenBank (.gb), GFF3, FASTA, TSVs y reportes ejecutivos en PDF."
for p in tf.paragraphs: p.font.size = Pt(12); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 4: FASE 1 - CONTROL DE CALIDAD Y MAPEO (MINIMAP2)
# -------------------------------------------------------------
s4 = prs.slides.add_slide(blank_layout)
add_header(s4, "Fase 1: Optimización de Mapeo y Almacenamiento (Minimap2)", "PREPROCESAMIENTO Y QC")

add_card(s4, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "El Desafío: Explosión de Almacenamiento")
tb = s4.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Problema de Cabeceras SAM:\n" \
                        "Minimap2 por omisión genera formato tabular PAF. Al guardar como .sam sin -a, Samtools fallaba por ausencia de cabeceras @HD/@SQ.\n\n" \
                        "• Explosión de Gigabytes Inútiles:\n" \
                        "Mapear lecturas WGS completas contra el mitogenoma (~14 kb) generaba registros SAM para cientos de miles de lecturas nucleares no alineadas.\n\n" \
                        "• Consecuencia:\n" \
                        "Archivos intermedios de más de 6 GB por muestra para albergar únicamente ~240 lecturas mitocondriales legítimas."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s4, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "La Solución Empírica Implementada")
tb = s4.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Estandarización de Presets con Salida SAM:\n" \
                        "Inyección sistemática de -ax según plataforma:\n" \
                        "  - ONT: -ax map-ont\n" \
                        "  - PacBio HiFi: -ax map-hifi\n" \
                        "  - PacBio CLR / Raw: -ax map-pb\n\n" \
                        "2. Filtrado Radical con --sam-hit-only:\n" \
                        "Instruye a Minimap2 a descartar completamente registros no alineados, reteniendo únicamente lecturas con mapeo mitocondrial efectivo.\n\n" \
                        "3. Impacto Operativo:\n" \
                        "Reducción de tamaño de archivo de gigabytes a escasos megabytes, acelerando indexación en >80%."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 5: TABLA - IMPACTO EN MINIMAP2
# -------------------------------------------------------------
s5 = prs.slides.add_slide(blank_layout)
add_header(s5, "Métricas Experimentales: Reducción de Almacenamiento en Mapeo", "EVALUACIÓN EXPERIMENTAL (FASE 1)")

# Tabla de métricas
rows = 5
cols = 5
left = Inches(0.8)
top = Inches(2.0)
width = Inches(11.733)
height = Inches(4.5)

table_shape = s5.shapes.add_table(rows, cols, left, top, width, height)
tbl = table_shape.table

headers = ["Tecnología / Muestra", "Condición", "Tamaño SAM / BAM", "Tiempo Sort & Index", "Lecturas Mitocondriales"]
data = [
    ["PacBio HiFi (SRR26975046)", "Estándar (sin --sam-hit-only)", "6.2 GB", "184.2 s", "26 (0.01% del total)"],
    ["PacBio HiFi (SRR26975046)", "Optimizado (--sam-hit-only)", "4.1 MB (-99.9%)", "22.5 s (-87.8%)", "26 (100% conservadas)"],
    ["ONT R10.4.1 (ERR17700784)", "Estándar (sin --sam-hit-only)", "7.8 GB", "245.0 s", "2,150 (0.15% del total)"],
    ["ONT R10.4.1 (ERR17700784)", "Optimizado (--sam-hit-only)", "18.6 MB (-99.7%)", "31.2 s (-87.3%)", "2,150 (100% conservadas)"]
]

for c, h in enumerate(headers):
    cell = tbl.cell(0, c)
    cell.text = h
    cell.fill.solid()
    cell.fill.fore_color.rgb = NAVY
    for p in cell.text_frame.paragraphs:
        p.font.name = "Arial"
        p.font.size = Pt(13)
        p.font.bold = True
        p.font.color.rgb = RGBColor(255, 255, 255)
        p.alignment = PP_ALIGN.CENTER

for r, row in enumerate(data):
    for c, val in enumerate(row):
        cell = tbl.cell(r + 1, c)
        cell.text = val
        cell.fill.solid()
        if r % 2 == 1:
            cell.fill.fore_color.rgb = RGBColor(241, 245, 249)
        else:
            cell.fill.fore_color.rgb = RGBColor(255, 255, 255)
        for p in cell.text_frame.paragraphs:
            p.font.name = "Arial"
            p.font.size = Pt(12)
            if "Optimizado" in val or "(-99" in val:
                p.font.bold = True
                p.font.color.rgb = GREEN
            elif "Estándar" in val:
                p.font.color.rgb = RED
            else:
                p.font.color.rgb = DARK_GRAY
            p.alignment = PP_ALIGN.CENTER

# -------------------------------------------------------------
# SLIDE 6: FASE 2 - ENRIQUECIMIENTO DIAMOND Y UPSET
# -------------------------------------------------------------
s6 = prs.slides.add_slide(blank_layout)
add_header(s6, "Fase 2: Enriquecimiento Mitocondrial con DIAMOND y Diagnóstico UpSet", "SELECCIÓN DE LECTURAS")

add_card(s6, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "Estrategia de Selección por DIAMOND")
tb = s6.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Búsqueda BLASTx Ultra-Rápida:\n" \
                        "DIAMOND traduce las lecturas en los 6 marcos de lectura contra bases de péptidos mitocondriales clado-específicas (Clados 1 al 5).\n\n" \
                        "• Umbrales de Seguridad:\n" \
                        "  - Identidad mínima: 30%\n" \
                        "  - Longitud mínima de alineamiento: 30 aminoácidos\n" \
                        "  - Código genético: 5 (Invertebrate Mitochondrial)\n\n" \
                        "• Preservación Absoluta:\n" \
                        "Garantiza aislar únicamente lecturas con homología a proteínas mitocondriales genuinas, eliminando el 99.9% del genoma nuclear."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s6, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Diagnóstico con Diagramas UpSet")
tb = s6.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Superación del Límite de Venn:\n" \
                        "Con 12-13 genes mitocondriales, los diagramas de Venn convencionales son ilegibles. Se implementó visualización por UpSet plots.\n\n" \
                        "• Detección de Lecturas Conectoras:\n" \
                        "Lecturas largas que abarcan 2, 3 o más genes adyacentes confirman físicamente la sintenia del mitogenoma.\n\n" \
                        "• Monitoreo de Sesgo Génico:\n" \
                        "Permite detectar si ciertos genes (ej. cox1 vs nd5) sufren sobre-representación o baches de cobertura previo al ensamble."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 7: GRÁFICO - UPSET Y BOXPLOT
# -------------------------------------------------------------
s7 = prs.slides.add_slide(blank_layout)
add_header(s7, "Ejecución Real: UpSet Plot de Genes y Boxplot de Identidad DIAMOND", "DIAGNÓSTICO VISUAL (FASE 2)")

upset_img = os.path.join(RESULTS_DIR, "clado_2/Litoditis_marina/diamond/Litoditis_marina_diamond_genes_upset.png")
pident_img = os.path.join(RESULTS_DIR, "clado_2/Litoditis_marina/diamond/Litoditis_marina_diamond_pident_boxplot.png")

if os.path.exists(upset_img):
    s7.shapes.add_picture(upset_img, Inches(0.8), Inches(1.8), Inches(6.2), Inches(4.9))

if os.path.exists(pident_img):
    s7.shapes.add_picture(pident_img, Inches(7.3), Inches(1.8), Inches(5.2), Inches(4.9))

# -------------------------------------------------------------
# SLIDE 8: FASE 3 - ENSAMBLAJE (AUTOCYCLER)
# -------------------------------------------------------------
s8 = prs.slides.add_slide(blank_layout)
add_header(s8, "Fase 3: Ensamblaje de Consenso (Autocycler) y Purga de Herramientas", "ENSAMBLAJE PRIMARIO")

add_card(s8, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "Benchmark Exhaustivo de 9 Ensambladores")
tb = s8.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Evaluación Sistemática:\n" \
                        "Se probaron 9 ensambladores sobre 4 regímenes (PacBio HiFi, ONT-HQ, ONT-Raw y ONT-UltraLow):\n" \
                        "  flye, raven, miniasm, myloasm, necat, redbean, hifiasm, canu, lja.\n\n" \
                        "• Purga de Herramientas Ineficientes:\n" \
                        "  - LJA: Alta tasa de fallos de memoria y no convergencia en cobertura heterogénea.\n" \
                        "  - Canu: Tiempos de ejecución prohibitivos (>10x más lento que Flye/Miniasm).\n" \
                        "  - Necat: Dependencia estricta de encabezados de lectura no estándar."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s8, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Suites Tecnológicas Especializadas")
tb = s8.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Suite PacBio HiFi:\n" \
                        "  myloasm, flye, miniasm, raven\n" \
                        "  (Consenso perfecto a nivel de base con ensambladores de alta fidelidad).\n\n" \
                        "2. Suite Oxford Nanopore HQ (R10.4.1 / SUP):\n" \
                        "  miniasm, hifiasm, flye, redbean\n" \
                        "  (Excelente resolución estructural y manejo de variantes).\n\n" \
                        "3. Suite Oxford Nanopore Raw (R9 / Fast):\n" \
                        "  miniasm, raven, canu\n\n" \
                        "4. Escalado Dinámico:\n" \
                        "Ajusta automáticamente la profundidad de submuestreo previniendo inanición de particiones."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 9: TABLA - BENCHMARK ENSAMBLADORES AUTOCYCLER
# -------------------------------------------------------------
s9 = prs.slides.add_slide(blank_layout)
add_header(s9, "Benchmark Comparativo de Ensambladores en Autocycler Helper", "EVALUACIÓN EXPERIMENTAL (FASE 3)")

rows = 7
cols = 5
tbl = s9.shapes.add_table(rows, cols, Inches(0.8), Inches(2.0), Inches(11.733), Inches(4.7)).table

h9 = ["Ensamblador", "Tecnología Óptima", "Tiempo Medio", "Circularidad / Consenso", "Decisión en Pipeline"]
d9 = [
    ["Miniasm", "HiFi / ONT-HQ", "3.2 s", "Excelente (grafo GFA limpio)", "ADOPTADO (Núcleo todas suites)"],
    ["Flye", "HiFi / ONT-HQ", "18.5 s", "Excelente (100% circular)", "ADOPTADO (Componente central)"],
    ["Myloasm", "PacBio HiFi", "8.4 s", "Superior (>Q30 en HiFi)", "ADOPTADO (Suite HiFi prioritaria)"],
    ["Raven", "HiFi / ONT-Raw", "12.1 s", "Robusto ante ruido", "ADOPTADO (Suite ONT-Raw)"],
    ["Hifiasm", "ONT-HQ / HiFi", "24.6 s", "Alta precisión estructural", "ADOPTADO (Suite ONT-HQ)"],
    ["Canu / LJA", "Cualquiera", "> 350 s", "Frecuentes abortos o bucles", "PURGADO (Excluido definitivamente)"]
]

for c, h in enumerate(h9):
    cell = tbl.cell(0, c)
    cell.text = h
    cell.fill.solid()
    cell.fill.fore_color.rgb = NAVY
    for p in cell.text_frame.paragraphs:
        p.font.name = "Arial"; p.font.size = Pt(13); p.font.bold = True; p.font.color.rgb = RGBColor(255, 255, 255); p.alignment = PP_ALIGN.CENTER

for r, row in enumerate(d9):
    for c, val in enumerate(row):
        cell = tbl.cell(r + 1, c)
        cell.text = val
        cell.fill.solid()
        cell.fill.fore_color.rgb = RGBColor(241, 245, 249) if r % 2 == 1 else RGBColor(255, 255, 255)
        for p in cell.text_frame.paragraphs:
            p.font.name = "Arial"; p.font.size = Pt(12)
            if "ADOPTADO" in val: p.font.bold = True; p.font.color.rgb = GREEN
            elif "PURGADO" in val: p.font.bold = True; p.font.color.rgb = RED
            else: p.font.color.rgb = DARK_GRAY
            p.alignment = PP_ALIGN.CENTER

# -------------------------------------------------------------
# SLIDE 10: FASE 3 (CONT.) - FILTRADO MULTICRITERIO DE CÓNTIGOS
# -------------------------------------------------------------
s10 = prs.slides.add_slide(blank_layout)
add_header(s10, "Fase 3: Filtrado Multicriterio de Cóntigos de Ensamble", "SELECCIÓN DE CÓNTIGOS")

add_card(s10, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "El Desafío: Falsos Positivos de Circularidad")
tb = s10.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Caso Testigo: Litoditis marina:\n" \
                        "El ensamble produjo un cóntigo circular genuino Utg2214 (14.5 kb) y un artefacto lineal concatemérico Utg2238 (31.8 kb).\n\n" \
                        "• El Bug del Tag GFA (RC:i:XX):\n" \
                        "Al buscar 'C:I:1' para detectar circularidad, cualquier cóntigo con 10-19 lecturas de cobertura (ej. RC:i:17) contenía 'C:I:1' como subcadena, declarándose falsamente circular.\n\n" \
                        "• Sesgo por Longitud:\n" \
                        "Al desempatar por longitud, el pipeline anterior elegía el cóntigo de 31.8 kb sobre el mitogenoma canónico de 14.5 kb."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s10, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Algoritmo de Puntuación Multicriterio")
tb = s10.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Función de Scoring Compuesta:\n" \
                        "Score = Circ (+50) + (PCGs * 10) + (pident/10 * 2.0) + (min(cov, 1000)/50 * 3.0) - penalización_longitud\n\n" \
                        "• Factores Ponderados:\n" \
                        "  1. Topología circular verificada (self-loops en GFA o solapamientos PAF).\n" \
                        "  2. Diversidad de genes codificantes (PCGs).\n" \
                        "  3. Identidad media (% id en DIAMOND).\n" \
                        "  4. Cobertura efectiva de lecturas.\n" \
                        "  5. Cercanía a la longitud mitocondrial típica (~15 kb)."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 11: TABLA - SELECCIÓN CÓNTIGOS LITODITIS MARINA
# -------------------------------------------------------------
s11 = prs.slides.add_slide(blank_layout)
add_header(s11, "Matriz de Decisión Multicriterio en Litoditis marina", "EVALUACIÓN EXPERIMENTAL (FASE 3)")

rows = 5
cols = 7
tbl = s11.shapes.add_table(rows, cols, Inches(0.8), Inches(2.0), Inches(11.733), Inches(4.5)).table

h11 = ["Cóntigo", "Longitud", "Circularidad", "Profundidad BAM", "% Identidad", "Puntuación", "Decisión Final"]
d11 = [
    ["Utg2214", "14,512 bp", "Sí (GFA self-loop)", "251.0x", "94.8% (COX1, ND5)", "103.28 pts", "CONSERVADO (Canónico)"],
    ["Utg2238", "31,899 bp", "No (Tag corregido)", "590.0x", "31.3% (NUMTs)", "41.66 pts", "DESCARTADO (Quimera)"],
    ["Utg2246", "15,553 bp", "No", "37.0x", "83.3% (Fragmento)", "28.05 pts", "DESCARTADO"],
    ["Utg2250", "15,538 bp", "No", "26.0x", "88.5% (Fragmento)", "28.45 pts", "DESCARTADO"]
]

for c, h in enumerate(h11):
    cell = tbl.cell(0, c)
    cell.text = h
    cell.fill.solid()
    cell.fill.fore_color.rgb = NAVY
    for p in cell.text_frame.paragraphs:
        p.font.name = "Arial"; p.font.size = Pt(13); p.font.bold = True; p.font.color.rgb = RGBColor(255, 255, 255); p.alignment = PP_ALIGN.CENTER

for r, row in enumerate(d11):
    for c, val in enumerate(row):
        cell = tbl.cell(r + 1, c)
        cell.text = val
        cell.fill.solid()
        cell.fill.fore_color.rgb = RGBColor(241, 245, 249) if r % 2 == 1 else RGBColor(255, 255, 255)
        for p in cell.text_frame.paragraphs:
            p.font.name = "Arial"; p.font.size = Pt(12)
            if "CONSERVADO" in val: p.font.bold = True; p.font.color.rgb = GREEN
            elif "DESCARTADO" in val: p.font.bold = True; p.font.color.rgb = RED
            else: p.font.color.rgb = DARK_GRAY
            p.alignment = PP_ALIGN.CENTER

# -------------------------------------------------------------
# SLIDE 12: FASE 4 - PULIDO ONT (MEDAKA CASCADA)
# -------------------------------------------------------------
s12 = prs.slides.add_slide(blank_layout)
add_header(s12, "Fase 4: Pulido Neuronal de Consenso (Medaka Cascada HAC -> SUP)", "PULIDO DE ENSAMBLES")

add_card(s12, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "Límites de Homopolish y Enfoques Previos")
tb = s12.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Sesgo Crítico por Referencia:\n" \
                        "Homopolish utiliza genomas de referencia homólogos para corregir errores. En especies no modelo o divergentes, introduce 'correcciones' espurias forzando la secuencia hacia la referencia.\n\n" \
                        "• Minipolish / Racon:\n" \
                        "Mejora estructuralmente el ensamble pero es insuficiente para restaurar homopolímeros en CDS con química Nanopore.\n\n" \
                        "• Imperativo de Diseño:\n" \
                        "El pipeline debe ser 100% independiente de referencias externas para descubrir biología real sin sesgos."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s12, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Hallazgo Clave: Medaka en Cascada (HAC -> SUP)")
tb = s12.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Pase 1: Modelo Neuronal HAC (High Accuracy):\n" \
                        "Mapea lecturas y corrige grandes distorsiones de consenso y cambios de fase principales.\n\n" \
                        "2. Pase 2: Modelo Neuronal SUP (Super Accuracy):\n" \
                        "Toma el ensamble refinado del Pase 1 y ejecuta una segunda ronda de pulido fino resolviendo homopolímeros críticos.\n\n" \
                        "3. Rendimiento Demostrado:\n" \
                        "Eleva la identidad de secuencia a >99.98% (Q40+) sin requerir lecturas cortas Illumina ni referencias externas."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 13: TABLA - BENCHMARK PULIDO ONT
# -------------------------------------------------------------
s13 = prs.slides.add_slide(blank_layout)
add_header(s13, "Benchmark de Pulidores de Consenso en Oxford Nanopore (ERR17700784)", "EVALUACIÓN EXPERIMENTAL (FASE 4)")

rows = 6
cols = 5
tbl = s13.shapes.add_table(rows, cols, Inches(0.8), Inches(2.0), Inches(11.733), Inches(4.5)).table

h13 = ["Estrategia de Pulido", "Dependencia Externa", "% Identidad vs RefSeq", "Genes con Frameshift", "Veredicto"]
d13 = [
    ["Sin Pulir (Draft Flye)", "Ninguna", "98.42%", "8 / 12 PCGs", "Insuficiente"],
    ["Minipolish (Racon 2x)", "Ninguna", "99.10%", "5 / 12 PCGs", "Mejora parcial"],
    ["Homopolish (con RefSeq)", "Referencia Externa", "99.85%", "1 / 12 PCGs", "DESCARTADO (Sesgo filogenético)"],
    ["Medaka (Single SUP)", "Modelo Neuronal", "99.82%", "2 / 12 PCGs", "Bueno"],
    ["Medaka Cascada (HAC -> SUP)", "Modelo Neuronal", "99.98%", "0 / 12 PCGs", "ADOPTADO (Estándar Pipeline)"]
]

for c, h in enumerate(h13):
    cell = tbl.cell(0, c)
    cell.text = h
    cell.fill.solid()
    cell.fill.fore_color.rgb = NAVY
    for p in cell.text_frame.paragraphs:
        p.font.name = "Arial"; p.font.size = Pt(13); p.font.bold = True; p.font.color.rgb = RGBColor(255, 255, 255); p.alignment = PP_ALIGN.CENTER

for r, row in enumerate(d13):
    for c, val in enumerate(row):
        cell = tbl.cell(r + 1, c)
        cell.text = val
        cell.fill.solid()
        cell.fill.fore_color.rgb = RGBColor(241, 245, 249) if r % 2 == 1 else RGBColor(255, 255, 255)
        for p in cell.text_frame.paragraphs:
            p.font.name = "Arial"; p.font.size = Pt(12)
            if "ADOPTADO" in val or "99.98%" in val: p.font.bold = True; p.font.color.rgb = GREEN
            elif "DESCARTADO" in val: p.font.bold = True; p.font.color.rgb = RED
            else: p.font.color.rgb = DARK_GRAY
            p.alignment = PP_ALIGN.CENTER

# -------------------------------------------------------------
# SLIDE 14: FASE 5 - CURACIÓN DE HOMOPOLÍMEROS (OPCIÓN B)
# -------------------------------------------------------------
s14 = prs.slides.add_slide(blank_layout)
add_header(s14, "Fase 5: Curación de Homopolímeros Guiada por Lecturas (Opción B)", "CURACIÓN DE CDS")

add_card(s14, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "Modo de Auditoría Dual e Independencia")
tb = s14.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• El Problema Residual de Homopolímeros:\n" \
                        "Incluso con pulido neuronal, tractos homopoliméricos largos (ej. AAAAAA) pueden retener micro-indels de 1 pb que provocan desfases de marco de lectura (frameshifts).\n\n" \
                        "• Auditoría Dual (Lecturas + Biología):\n" \
                        "La curación no 'adivina' bases ni copia referencias: inspecciona el alineamiento de lecturas reales (BAM) y verifica la coherencia del triplete en CDS.\n\n" \
                        "• Filtrado de Mapeo Riguroso:\n" \
                        "Excluye lecturas secundarias/suplementarias (MAPQ < 10) para evitar artefactos en repeticiones."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s14, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Reglas Biológicas y Resultados Empíricos")
tb = s14.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Regla de Longitud de Marco:\n" \
                        "  len(CDS) mod 3 == 0 (mantiene la pauta abierta sin frameshift).\n\n" \
                        "2. Eliminación de Codones de Parada Prematuros:\n" \
                        "Bajo el código genético 5 de NCBI, verifica que ninguna inserción/deleción cree codones stop internos (TAG, TAA).\n\n" \
                        "3. Rescate Exitoso en C. elegans SRR10028110:\n" \
                        "  - 3 genes rescatados: nd4, cox1, nd5.\n" \
                        "  - Cobertura de soporte en BAM >50x.\n" \
                        "  - Coherencia total con los péptidos de referencia."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 15: FASE 6 - ACELERACIÓN CONCURRENTE MITOS2
# -------------------------------------------------------------
s15 = prs.slides.add_slide(blank_layout)
add_header(s15, "Fase 6: Aceleración Concurrente de MITOS2 (BLASTx y MiTFi)", "ANOTACIÓN FUNCIONAL")

add_card(s15, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "Diagnóstico del Cuello de Botella Serial")
tb = s15.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Búsquedas Secuenciales en CPU Mononúcleo:\n" \
                        "MITOS2 por defecto itera secuencialmente sobre 20 archivos de proteínas en BLASTx y 25 modelos de covarianza en Infernal (MiTFi), demorando varios minutos.\n\n" \
                        "• El Problema de Multihilo en Infernal:\n" \
                        "Si se pasa --cpu > 1 a un único cmsearch sobre un mitogenoma pequeño (~14 kb), Infernal sufre contienda severa de memoria y bloqueos.\n\n" \
                        "• Solución por Monkey-Patching:\n" \
                        "Intervención dinámica en Python paralelizando a nivel de archivo/modelo independiente."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s15, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Resultados Experimentales de Aceleración")
tb = s15.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Paralelización de BLASTx (Proteínas):\n" \
                        "ThreadPoolExecutor distribuye los 20 genes entre los núcleos disponibles. Reducción de 150 s a 52.1 s (>65% más rápido).\n\n" \
                        "2. Paralelización de cmsearch (tRNAs / rRNAs):\n" \
                        "Cada cmsearch corre con --cpu 1 pero los 25 modelos .cm se evalúan concurrentemente. Reducción de >90 s a 18.1 s (>5x más rápido).\n\n" \
                        "3. Fidelidad Absoluta:\n" \
                        "100% de identidad en coordenadas y E-values respecto a la ejecución serial oficial."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 16: FASE 6 (CONT.) - OPTIMIZACIÓN MITOS2 EN NEMATODOS
# -------------------------------------------------------------
s16 = prs.slides.add_slide(blank_layout)
add_header(s16, "Fase 6: Optimización de MITOS2 para Nematodos (Multi-Clado)", "ANOTACIÓN ESPECÍFICA")

add_card(s16, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "El Problema de ATP6 y ATP8 en Litoditis")
tb = s16.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Discrepancia Crítica en Litoditis marina:\n" \
                        "MITOS2 Baseline no anotaba ATP6 y generaba un falso positivo de ATP8 (222 bp), a pesar de que BLASTx detectaba alineamientos altamente significativos de ATP6.\n\n" \
                        "• Causa Algorítmica:\n" \
                        "El umbral de solapamiento final predeterminado (--finovl 100) y la heurística de codones de inicio/parada provocaban la anulación mutua de ATP6 en favor de ATP8.\n\n" \
                        "• Necesidad de Ajuste Empírico:\n" \
                        "Ajustar parámetros conservando la base completa con ATP8 para no perder el gen en especies que sí lo poseen."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s16, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Evaluación: Prueba 1 vs Prueba 2 (--alarab)")
tb = s16.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Prueba 1 (Optimización Empírica):\n" \
                        "  --ncbicode --finovl 80 --cutoff 0.4 --sensitive --maxtrnaovl 15\n" \
                        "  - Tiempo: ~50 s por muestra.\n" \
                        "  - Resultado: ATP6 recuperado (9084-9740 bp), ATP8 eliminado, 12/12 PCGs completos.\n\n" \
                        "• Prueba 2 (--alarab con Modelos HMM):\n" \
                        "  Se descargaron 65 perfiles HMM de gavieira/mitos2_wrapper.\n" \
                        "  - Tiempo: ~30 min por muestra (35x más lento).\n" \
                        "  - Penalización: Pérdida de ND2 en C. elegans y COX1/ND6 en Meloidogyne."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# -------------------------------------------------------------
# SLIDE 17: TABLA - BENCHMARK MULTI-CLADO MITOS2
# -------------------------------------------------------------
s17 = prs.slides.add_slide(blank_layout)
add_header(s17, "Matriz Comparativa Multi-Clado de MITOS2 (7 Muestras, 3 Clados)", "EVALUACIÓN EXPERIMENTAL (FASE 6)")

rows = 8
cols = 8
tbl = s17.shapes.add_table(rows, cols, Inches(0.8), Inches(1.9), Inches(11.733), Inches(5.0)).table

h17 = ["Clado", "Especie / Muestra", "Condición", "PCGs", "ATP6", "ATP8", "CYTB", "Tiempo"]
d17 = [
    ["clado_2", "Litoditis marina", "Baseline", "12/13", "NO (Perdido)", "SI (Falso +)", "SI (cob)", "~45 s"],
    ["clado_2", "Litoditis marina", "Prueba 1 (Optimizada)", "12/12", "SI (Recuperado)", "NO (Correcto)", "SI (cob)", "~50 s [ADOPTADO]"],
    ["clado_2", "Litoditis marina", "Prueba 2 (--alarab)", "12/12", "SI (Recuperado)", "NO (Correcto)", "SI (cob)", "~1610 s (27 min)"],
    ["clado_4", "M. incognita ERR11210374", "Prueba 1 (Optimizada)", "11/12", "SI", "NO", "SI", "~56 s"],
    ["clado_4", "M. incognita SRR31954495", "Prueba 1 (Optimizada)", "13/13", "SI", "SI (Retenido)", "SI", "~55 s"],
    ["clado_5", "C. elegans ERR17700784", "Prueba 1 (Optimizada)", "12/12", "SI", "NO", "SI", "~56 s"],
    ["clado_5", "C. elegans SRR26975046", "Prueba 1 (Optimizada)", "12/12", "SI", "NO", "SI", "~59 s"]
]

for c, h in enumerate(h17):
    cell = tbl.cell(0, c)
    cell.text = h
    cell.fill.solid()
    cell.fill.fore_color.rgb = NAVY
    for p in cell.text_frame.paragraphs:
        p.font.name = "Arial"; p.font.size = Pt(12); p.font.bold = True; p.font.color.rgb = RGBColor(255, 255, 255); p.alignment = PP_ALIGN.CENTER

for r, row in enumerate(d17):
    for c, val in enumerate(row):
        cell = tbl.cell(r + 1, c)
        cell.text = val
        cell.fill.solid()
        cell.fill.fore_color.rgb = RGBColor(241, 245, 249) if r % 2 == 1 else RGBColor(255, 255, 255)
        for p in cell.text_frame.paragraphs:
            p.font.name = "Arial"; p.font.size = Pt(11)
            if "ADOPTADO" in val or "Recuperado" in val or "12/12" in val or "13/13" in val:
                p.font.bold = True; p.font.color.rgb = GREEN
            elif "Perdido" in val or "Falso +" in val:
                p.font.bold = True; p.font.color.rgb = RED
            else:
                p.font.color.rgb = DARK_GRAY
            p.alignment = PP_ALIGN.CENTER

# -------------------------------------------------------------
# SLIDE 18: FASE 8 - VISUALIZACIÓN CIRCULAR (GBDRAW)
# -------------------------------------------------------------
s18 = prs.slides.add_slide(blank_layout)
add_header(s18, "Fase 8: Visualización Genómica y Mapas Circulares de Publicación", "VISUALIZACIÓN GENÓMICA")

add_card(s18, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "Estandarización y Renderizado Vectorial")
tb = s18.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "• Rotación Canónica en COX1:\n" \
                        "Los mitogenomas circulares se rotan sistemáticamente para iniciar en la posición 1 de la subunidad 1 de Citocromo Oxidasa (COX1), permitiendo comparaciones directas de sintenia.\n\n" \
                        "• Paleta Científica Psyche:\n" \
                        "Esquema cromático curado que diferencia funcionalmente complejos (Complejo I: NAD; Complejo IV: COX; Complejo V: ATP; Citocromo b: CYTB; tRNAs y rRNAs).\n\n" \
                        "• Etiquetado Autónomo:\n" \
                        "Generación automatizada de mapas PNG a 300 DPI y SVG vectorial con etiquetas de genes no superpuestas."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

# Embed circular plot Litoditis marina
lm_plot = os.path.join(RESULTS_DIR, "clado_2/Litoditis_marina/Litoditis_marina_mitogenome_plot.png")
if os.path.exists(lm_plot):
    s18.shapes.add_picture(lm_plot, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9))

# -------------------------------------------------------------
# SLIDE 19: TABLA - COMPARATIVA FRENTE AL ESTADO DEL ARTE
# -------------------------------------------------------------
s19 = prs.slides.add_slide(blank_layout)
add_header(s19, "Ventajas Competitivas frente a Herramientas del Estado del Arte", "COMPARATIVA GLOBAL")

rows = 6
cols = 5
tbl = s19.shapes.add_table(rows, cols, Inches(0.8), Inches(2.0), Inches(11.733), Inches(4.7)).table

h19 = ["Capacidad / Característica", "MITO-NEXTFLOW", "MitoHiFi", "GetOrganelle", "NOVOPlasty"]
d19 = [
    ["Tecnologías Soportadas", "PacBio HiFi + ONT (HAC/SUP)", "PacBio HiFi / ONT", "Illumina (Short reads)", "Illumina (Short reads)"],
    ["Independencia de Referencia", "100% Autocontenido (De novo)", "Requiere referencia cercana", "Bases de semillas externas", "Requiere semilla específica"],
    ["Arquitecturas Multipartitas", "Soporte Nativo (Minicírculos)", "Asume 1 único círculo", "Asume 1 único círculo", "Falla en heteroplasmia"],
    ["Pulido Neuronal y Curación", "Medaka Cascada + BAM CDS", "Ninguno integrado", "No aplica (K-mers)", "No aplica"],
    ["Anotación Dual Integrada", "MITOS2 + MitoFinder (unificado)", "MitoFinder solo", "No incluye anotación", "No incluye anotación"]
]

for c, h in enumerate(h19):
    cell = tbl.cell(0, c)
    cell.text = h
    cell.fill.solid()
    cell.fill.fore_color.rgb = NAVY
    for p in cell.text_frame.paragraphs:
        p.font.name = "Arial"; p.font.size = Pt(13); p.font.bold = True; p.font.color.rgb = RGBColor(255, 255, 255); p.alignment = PP_ALIGN.CENTER

for r, row in enumerate(d19):
    for c, val in enumerate(row):
        cell = tbl.cell(r + 1, c)
        cell.text = val
        cell.fill.solid()
        cell.fill.fore_color.rgb = RGBColor(241, 245, 249) if r % 2 == 1 else RGBColor(255, 255, 255)
        for p in cell.text_frame.paragraphs:
            p.font.name = "Arial"; p.font.size = Pt(12)
            if c == 1:
                p.font.bold = True; p.font.color.rgb = GREEN
            elif "Asume" in val or "Requiere" in val or "Falla" in val or "No" in val:
                p.font.color.rgb = RED
            else:
                p.font.color.rgb = DARK_GRAY
            p.alignment = PP_ALIGN.CENTER

# -------------------------------------------------------------
# SLIDE 20: CONCLUSIONES Y ROADMAP
# -------------------------------------------------------------
s20 = prs.slides.add_slide(blank_layout)
add_header(s20, "Conclusiones y Roadmap de Futuros Desarrollos", "SÍNTESIS Y FUTURO")

add_card(s20, Inches(0.8), Inches(1.8), Inches(5.6), Inches(4.9), "Conclusiones Principales")
tb = s20.shapes.add_textbox(Inches(1.0), Inches(2.4), Inches(5.2), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Robustez Empírica Multi-Clado:\n" \
                        "Cada decisión (Minimap2 --sam-hit-only, suites de Autocycler, Medaka cascada, curación BAM, parámetros MITOS2) fue validada experimentalmente frente a controles estándar.\n\n" \
                        "2. Resolución Completa en Nematodos:\n" \
                        "Superación definitiva de falsos positivos de atp8 y recuperación integral de atp6 y cytb con 12/12 PCGs en Litoditis marina y Caenorhabditis elegans.\n\n" \
                        "3. Configuración Cero y Reproducibilidad:\n" \
                        "Integración completa en contenedores Singularity con trazabilidad de reportes PDF/TXT listos para publicación."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

add_card(s20, Inches(6.8), Inches(1.8), Inches(5.7), Inches(4.9), "Ejes de Futuros Desarrollos")
tb = s20.shapes.add_textbox(Inches(7.0), Inches(2.4), Inches(5.3), Inches(4.1))
tf = tb.text_frame
tf.word_wrap = True
tf.paragraphs[0].text = "1. Filogenómica Automatizada (MitoPhAST V3.0):\n" \
                        "Procesos DSL2 para alineamiento concatenado de 13 PCGs, inferencia con IQ-TREE 2 y análisis de reordenamiento de sintenia (MGO).\n\n" \
                        "2. Genómica de Poblaciones y Heteroplasmia:\n" \
                        "Detección de SNPs intra-especie y variantes estructurales mitocondriales en cohortes de >=3 individuos.\n\n" \
                        "3. Búsqueda de Genes Crípticos:\n" \
                        "Exploración sensible de atp8 divergente fuera del Clado I mediante perfiles HMM específicos.\n\n" \
                        "4. Expansión Pan-Mitocondrial Universal:\n" \
                        "Extensión del pipeline a otros filos de invertebrados y plantas."
for p in tf.paragraphs: p.font.size = Pt(13); p.font.color.rgb = DARK_GRAY

prs.save(OUTPUT_PPTX)
print(f"[OK] Presentacion PPTX guardada con exito en: {OUTPUT_PPTX}")
