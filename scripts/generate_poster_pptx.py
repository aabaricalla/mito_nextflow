#!/usr/bin/env python3
"""
generate_poster_pptx.py
-----------------------
Genera el póster científico en formato PowerPoint (.pptx) para 'mito_nextflow'
en dos versiones: Español (para corrección rápida) e Inglés (para presentación oficial
en Genome Informatics 2026, Wellcome Connecting Science, Hinxton, Cambridge, UK).

Especificaciones:
- Orientación: Vertical (Portrait, 36" x 48" / ~A0)
- Página: 1 página única (≤ 8 MB al exportar a PDF)
- Contenido:
  1. Motivación y retos en Nematoda
  2. Minería masiva y resolución taxonómica (2,440 corridas, Clados I a V)
  3. Arquitectura del pipeline y diagrama de flujo modular
  4. Benchmarks reales (Litoditis marina 3.3x y rescate C. elegans Phred=0)
  5. Tabla comparativa frente a MitoHiFi, GetOrganelle y NOVOPlasty
  6. Ejes de Futuros Desarrollos:
     - Filogenia con MitoPhAST V3.0 (código genético 5 e IQ-TREE 2)
     - Variantes intra-especie y SVs (>=3 individuos)
     - Análisis de sintenia y reordenamientos inter/intra-clados
     - Búsqueda sensible de atp8 críptico fuera del Clado I
     - Expansión pan-mitocondrial universal
     - Exclusión de pulido híbrido
"""

import os
import sys
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.enum.text import PP_ALIGN
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.dirname(SCRIPT_DIR)
ASSETS_DIR = os.path.join(SCRIPT_DIR, "poster_assets")

# Paleta de colores profesionales de publicación
NAVY = RGBColor(15, 34, 61)       # #0f223d
TEAL = RGBColor(42, 157, 143)     # #2a9d8f
LIGHT_TEAL = RGBColor(94, 234, 212) # #5eead4
CORAL = RGBColor(231, 111, 81)    # #e76f51
SLATE_DARK = RGBColor(30, 41, 59) # #1e293b
CARD_BG = RGBColor(248, 250, 252) # #f8fafc
BORDER_COL = RGBColor(203, 213, 225) # #cbd5e1
WHITE = RGBColor(255, 255, 255)
ROW_ALT = RGBColor(241, 245, 249)

DATA_ES = {
    "lang": "es",
    "filename": os.path.join(PROJECT_DIR, "poster_mito_nextflow_es.pptx"),
    "conf_badge": "WELLCOME CONNECTING SCIENCE | GENOME INFORMATICS 2026 (Hinxton, Cambridge, UK)",
    "title": "MITO-NEXTFLOW: Pipeline Automatizado en Nextflow DSL2 para el Ensamblaje, Pulido y Análisis Sinténico de Mitogenomas de Nematodos a partir de Lecturas Largas",
    "authors": "Equipo de Bioinformática & Genómica Comparada de Nematodos",
    "affiliations": "Proyecto Mitogenomas | Soporte Multi-HPC con Contenedores Singularity",
    "badges": ["Nextflow DSL2", "PacBio HiFi & ONT", "Cebado Proteico Universal", "MitoPhAST V3.0", "Zero-Config HPC"],

    "sec1_title": "1. Motivación y Retos Mitogenómicos en Nematoda",
    "sec1_text": [
        "• Relevancia Biológica: Los nematodos constituyen un filo hiperdiverso de enorme impacto sanitario (parásitos humanos y animales), agropecuario (plagas de cultivos) y biomédico (C. elegans). Los mitogenomas (~14-20 kb) son esenciales para filogenómica y diagnóstico de especies crípticas.",
        "• Cuellos de Botella Bioinformáticos Extremos:",
        "  1. Contenido AT Extremo (>75-85%): Provoca caídas de cobertura y colapso de grafos en homopolímeros.",
        "  2. ARNt Atípicos (Arm-less): Pérdida de brazos T o D que confunden a anotadores convencionales.",
        "  3. Hiperdivergencia Nucleotídica: Impide el alineamiento por ADN (minimap2) contra referencias cercanas.",
        "  4. Calidades Phred=0 ('!'): Subreads de SRA con calidades dummy provocan ensambles vacíos.",
        "  5. NUMTs y ADN Repetitivo: Copias nucleares que contaminan y fragmentan ensamblajes lineales."
    ],

    "sec2_title": "2. Minería Masiva y Linajes Taxonómicos (NCBI & CNCB)",
    "sec2_text": [
        "• Minería Incremental Automatizada: Ingesta de 2.440 corridas de ADN (19,8 Terabases) y 404 especies.",
        "• Clasificación por Linaje Oficial de NCBI Taxonomy (Blaxter et al., 1998):",
        "  - Clado I (Dorylaimia: Trichinellida, Dorylaimida, Mermithida): 99 corridas (4.1%)",
        "  - Clado II (Enoplia: Triplonchida, Enoplida, Monhysterida): 169 corridas (6.9%)",
        "  - Clado III (Spirurina: Ascaridida, Spirurida, Oxyurida): 242 corridas (9.9%)",
        "  - Clado IV (Tylenchina: Tylenchida, Heterodera, Steinernema): 985 corridas (40.4% - Sesgo agrícola)",
        "  - Clado V (Rhabditina: Rhabditomorpha, C. elegans, Strongylida): 921 corridas (37.7% - Modelo)",
        "• Normalización 'Género sp.': 95 taxones informales agrupados en 33 grupos para reusar referencia única."
    ],

    "sec3_title": "3. Arquitectura e Innovaciones Clave del Pipeline",
    "sec3_text": [
        "• In Silico Baiting Universal: Traducción 6 marcos con DIAMOND BLASTX (>15.000 proteínas curadas) + depleción de hospedador. Rescata lecturas donde el alineamiento nucleotídico falla.",
        "• Normalización Dinámica Phred=0: Detección y conversión al vuelo de calidad '!' a Q40 sintética.",
        "• Ensamblaje Consenso Autocycler: Coordinación de Flye, Myloasm, Raven, Miniasm, NECAT y Hifiasm.",
        "• Filtrado Topológico en Grafos GFA: Detección de lazos circulares (self-loops) y purga de NUMTs.",
        "• Estandarización de Origen: Rotación y desfase automático al codón de inicio de COX1.",
        "• Pulido Neuronal y Curación en CDS: Medaka (HAC -> SUP) y corrección asistida por BAM de frameshifts en homopolímeros de regiones codificantes (sin pulido híbrido con Illumina).",
        "• Anotación Concurrente: MITOS2 (RefSeq235, código genético 5) + MitoFinder en paralelo."
    ],

    "sec4_title": "4. Benchmarks Reales y Desempeño en HPC",
    "sec4_text": [
        "• Litoditis marina (PacBio HiFi, 11.559 lecturas, 128 Mb):",
        "  - Config A (Myloasm + Flye): 283.7 s (4.7 min) vs Config B (6 ensambladores): 935.2 s (15.6 min).",
        "  - Veredicto: 3.3x más rápida en Config A con 100.00% de identidad y topología circular idéntica.",
        "  - Especificidad: 100% (816 contigs lineales nucleares y NUMTs purgados con éxito).",
        "• Rescate de Datos Ruidosos (C. elegans SRR32616304, 17.6% error, Phred=0):",
        "  - Ensambladores HiFi estrictos fallaron; la suite multi-algoritmo resolvió el mitogenoma circular completo de 13.945 pb con 99.74% de identidad vs RefSeq en ~7 minutos.",
        "• Métricas Trace DSL2: Consumo pico < 2.8 GB RAM; tiempo total de extremo a extremo < 7.5 min."
    ],

    "sec5_title": "5. Comparación con Otras Herramientas del Estado del Arte",

    "sec6_title": "6. Hoja de Ruta de Futuros Desarrollos e Integración",
    "sec6_items": [
        ("Alineamiento y Filogenia con MitoPhAST V3.0", "Integración automatizada con /home/aguse/miniconda3/envs/mitophast para extraer 12-13 PCGs + ARNr de GenBanks de mito_nextflow, código genético 5 y construcción de árboles de máxima verosimilitud en IQ-TREE 2 con UFBoot. Plan de migración futura a scripts nativos DSL2."),
        ("Variantes Intra-especie y SVs (≥ 3 Individuos)", "Detección automática de especies con múltiples aislamientos (ej. C. elegans, Heterodera, Trichinella) para emitir consenso, matriz de SNPs, heteroplasmia y variantes estructurales (SVs / duplicaciones en D-loop)."),
        ("Sintenia Génica Intra e Inter-Clados", "Módulo de análisis comparativo del orden génico (MGO) para mapear inversiones, transposiciones y reordenamientos entre los 5 clados de nematodos."),
        ("Búsqueda Sensible de ATP8 Críptico", "Identificación de genes atp8 no anotados fuera del Clado I mediante perfiles HMM (HMMER), micro-ORFs intergénicos y modelado de homología estructural."),
        ("Expansión Pan-Mitocondrial Universal", "Generalización de bases de datos de cebado DIAMOND y configuraciones para procesar cualquier especie eucariota con mitocondria y lecturas largas."),
        ("Descarte Explícito de Pulido Híbrido", "Focalización exclusiva en la precisión de lecturas largas (HiFi / ONT Q20+) y curación neuronal/BAM, eliminando la dependencia de lecturas cortas Illumina.")
    ],

    "footer_text": "MITO-NEXTFLOW | Pipeline en Nextflow DSL2 con Contenedores Singularity | GitHub: d:/mitogenomas/mito_nextflow | Soporte HPC: LSF, Slurm & Local | Genome Informatics 2026"
}

DATA_EN = {
    "lang": "en",
    "filename": os.path.join(PROJECT_DIR, "poster_mito_nextflow_en.pptx"),
    "conf_badge": "WELLCOME CONNECTING SCIENCE | GENOME INFORMATICS 2026 (Hinxton, Cambridge, UK)",
    "title": "MITO-NEXTFLOW: An Automated End-to-End DSL2 Pipeline for Scalable Long-Read Assembly, Polishing, and Synteny Analysis of Nematode Mitogenomes",
    "authors": "Nematode Comparative Genomics & Bioinformatics Team",
    "affiliations": "Mitogenomes Project | Zero-Config Multi-HPC Singularity Containerized Architecture",
    "badges": ["Nextflow DSL2", "PacBio HiFi & ONT", "Universal Protein Baiting", "MitoPhAST V3.0", "Zero-Config HPC"],

    "sec1_title": "1. Scientific Motivation & The Nematode Challenge",
    "sec1_text": [
        "• Biological Importance: Nematodes represent a hyperdiverse phylum of immense medical (filarial & intestinal parasites), agricultural (cyst & root-knot pests), and biomedical (C. elegans) impact. Complete mitogenomes (~14-20 kb) are essential for phylogenomics and cryptic species diagnosis.",
        "• 5 Extreme Bioinformatic Hurdles in Nematoda:",
        "  1. Extreme AT Bias (>75-85%): Causes coverage dropouts and assembly graph collapse at homopolymers.",
        "  2. Non-canonical tRNAs (Arm-less): Truncated T- or D-arms lead standard annotators to fail.",
        "  3. Hyper-divergence: Nucleotide DNA mapping (minimap2) collapses across divergent clades.",
        "  4. SRA Phred=0 ('!') Quality: Archived subreads with dummy quality scores yield empty assemblies.",
        "  5. Nuclear NUMTs & Repeats: Nuclear mitochondrial insertions contaminate linear assembly graphs."
    ],

    "sec2_title": "2. High-Throughput Mining & Taxonomic Lineage (2,440 Runs)",
    "sec2_text": [
        "• Automated Incremental Mining: Ingestion of 2,440 DNA runs (19.8 Terabases) and 404 species from SRA & GSA.",
        "• Official NCBI Taxonomy Lineage Resolution (Blaxter et al., 1998 Clades):",
        "  - Clade I (Dorylaimia: Trichinellida, Dorylaimida, Mermithida): 99 runs (4.1%)",
        "  - Clade II (Enoplia: Triplonchida, Enoplida, Monhysterida): 169 runs (6.9%)",
        "  - Clade III (Spirurina: Ascaridida, Spirurida, Oxyurida): 242 runs (9.9%)",
        "  - Clade IV (Tylenchina: Tylenchida, Heterodera, Steinernema): 985 runs (40.4% - Pest bias)",
        "  - Clade V (Rhabditina: Rhabditomorpha, C. elegans, Strongylida): 921 runs (37.7% - Model)",
        "• 'Genus sp.' Normalization: 95 informal strains collapsed into 33 shared-reference species groups."
    ],

    "sec3_title": "3. Pipeline Architecture & Methodological Innovations",
    "sec3_text": [
        "• In Silico Protein Baiting: 6-frame DIAMOND BLASTX translation against >15,000 curated mitochondrial proteins + host depletion. Rescues reads where nucleotide mapping fails.",
        "• Dynamic Phred=0 Normalizer: On-the-fly conversion of '!' dummy qualities to synthetic Q40.",
        "• Consensus Multi-Assembler: Autocycler coordinating Flye, Myloasm, Raven, Miniasm, NECAT, and Hifiasm.",
        "• GFA Graph Topology Filtering: Circular self-loop detection and complete purging of nuclear NUMTs.",
        "• Canonical Origin Rotation: Standardized coordinate rotation to the start codon of COX1 on the (+) strand.",
        "• Neural Polishing & CDS Curation: Medaka (HAC -> SUP) and BAM-assisted frameshift repair in CDS homopolymers (no Illumina hybrid polishing needed).",
        "• Concurrent Dual Annotation: MITOS2 (RefSeq235, code 5) + MitoFinder executed in parallel."
    ],

    "sec4_title": "4. Empirical Benchmarks & HPC Performance",
    "sec4_text": [
        "• Litoditis marina (PacBio HiFi, 11,559 reads, 128 Mb):",
        "  - Config A (Myloasm + Flye): 283.7 s (4.7 min) vs Config B (6 assemblers): 935.2 s (15.6 min).",
        "  - Verdict: 3.3x faster in Config A with 100.00% sequence identity and identical circular topology.",
        "  - Specificity: 100% (816 linear nuclear contigs and NUMTs purged completely).",
        "• Rescuing Noisy Data (C. elegans SRR32616304, 17.6% error, Phred=0):",
        "  - Pure HiFi assemblers failed; multi-assembler suite resolved full circular 13,945 bp mitogenome with 99.74% identity vs RefSeq in ~7 minutes.",
        "• DSL2 Trace Metrics: Peak RAM < 2.8 GB; total end-to-end execution time < 7.5 min per genome."
    ],

    "sec5_title": "5. State-of-the-Art Tool Comparison",

    "sec6_title": "6. Co-Designed Strategic Future Roadmap",
    "sec6_items": [
        ("Automated Phylogenomics with MitoPhAST V3.0", "Native execution via /home/aguse/miniconda3/envs/mitophast extracting 12-13 PCGs + rRNAs from mito_nextflow GenBanks, code 5, and IQ-TREE 2 ML inference with UFBoot. Planned transition to native DSL2 subworkflow."),
        ("Intra-Species Population Genomics & SVs (≥ 3 Runs)", "Automated multi-isolate triggering (e.g. C. elegans, Heterodera, Trichinella) yielding species consensus, SNP matrices, micro-heteroplasmy, and structural variants (SVs / D-loop tandem repeats)."),
        ("Gene Order Synteny Intra & Inter-Clades", "Comparative mitochondrial gene order (MGO) module mapping inversions, transpositions, and synteny breakpoints across Clades I-V."),
        ("Deep Search for Cryptic Missing ATP8", "Profile HMM (HMMER) and intergenic micro-ORF structural modeling targeting elusive atp8 genes outside Clade I."),
        ("Universal Pan-Mitochondrial Expansion", "Broadening DIAMOND protein databases and parameter profiles to assemble mitogenomes across ANY eukaryotic taxon with long reads."),
        ("Explicit Omission of Hybrid Polishing", "Exclusive reliance on high-accuracy long reads (HiFi / ONT Q20+) and neural/BAM curation, eliminating Illumina dependency.")
    ],

    "footer_text": "MITO-NEXTFLOW | Modular Nextflow DSL2 Pipeline with Singularity Containers | GitHub: d:/mitogenomas/mito_nextflow | HPC: LSF, Slurm & Local | Genome Informatics 2026"
}

def create_poster(data):
    prs = Presentation()
    # 36 inches x 48 inches (Portrait)
    prs.slide_width = Inches(36)
    prs.slide_height = Inches(48)
    blank_layout = prs.slide_layouts[6]
    slide = prs.slides.add_slide(blank_layout)

    # 1. Background Fill
    bg = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, Inches(36), Inches(48))
    bg.fill.solid()
    bg.fill.fore_color.rgb = RGBColor(241, 245, 249) # #f1f5f9
    bg.line.fill.background()

    # 2. Header Banner
    header = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.8), Inches(0.6), Inches(34.4), Inches(4.5))
    header.fill.solid()
    header.fill.fore_color.rgb = NAVY
    header.line.color.rgb = TEAL
    header.line.width = Pt(3.5)

    tf_h = header.text_frame
    tf_h.word_wrap = True
    tf_h.margin_left = Inches(0.6)
    tf_h.margin_right = Inches(0.6)
    tf_h.margin_top = Inches(0.3)

    # Badge de congreso
    p_badge = tf_h.paragraphs[0]
    p_badge.text = data["conf_badge"]
    p_badge.font.size = Pt(13)
    p_badge.font.bold = True
    p_badge.font.color.rgb = LIGHT_TEAL
    p_badge.alignment = PP_ALIGN.CENTER

    # Título principal
    p_title = tf_h.add_paragraph()
    p_title.text = data["title"]
    p_title.font.size = Pt(28)
    p_title.font.bold = True
    p_title.font.color.rgb = WHITE
    p_title.alignment = PP_ALIGN.CENTER

    # Autores y filiación
    p_auth = tf_h.add_paragraph()
    p_auth.text = f"{data['authors']}  |  {data['affiliations']}"
    p_auth.font.size = Pt(14)
    p_auth.font.color.rgb = RGBColor(226, 232, 240)
    p_auth.alignment = PP_ALIGN.CENTER

    # Badges tecnológicos en el banner
    badge_x = Inches(1.8)
    badge_y = Inches(4.3)
    badge_w = Inches(6.0)
    badge_h = Inches(0.55)
    for b_text in data["badges"]:
        b_shp = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, badge_x, badge_y, Inches(5.9), badge_h)
        b_shp.fill.solid()
        b_shp.fill.fore_color.rgb = RGBColor(30, 58, 95)
        b_shp.line.color.rgb = TEAL
        b_shp.line.width = Pt(1.5)
        tf_b = b_shp.text_frame
        tf_b.word_wrap = False
        tf_b.paragraphs[0].text = b_text
        tf_b.paragraphs[0].font.size = Pt(11)
        tf_b.paragraphs[0].font.bold = True
        tf_b.paragraphs[0].font.color.rgb = WHITE
        tf_b.paragraphs[0].alignment = PP_ALIGN.CENTER
        badge_x += Inches(6.3)

    # Helper para dibujar cajas de contenido
    def add_card(left, top, width, height, title):
        card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, height)
        card.fill.solid()
        card.fill.fore_color.rgb = CARD_BG
        card.line.color.rgb = BORDER_COL
        card.line.width = Pt(1.8)

        # Header de la tarjeta
        c_hdr = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, left, top, width, Inches(0.85))
        c_hdr.fill.solid()
        c_hdr.fill.fore_color.rgb = NAVY
        c_hdr.line.color.rgb = TEAL
        c_hdr.line.width = Pt(1.8)
        tf_c = c_hdr.text_frame
        tf_c.word_wrap = True
        tf_c.margin_left = Inches(0.3)
        tf_c.margin_top = Inches(0.15)
        p = tf_c.paragraphs[0]
        p.text = title
        p.font.size = Pt(15)
        p.font.bold = True
        p.font.color.rgb = WHITE
        return card

    # =========================================================================
    # COLUMNA 1 (Left = 0.8", Width = 10.6")
    # =========================================================================
    col1_left = Inches(0.8)
    col1_w = Inches(10.6)

    # Card 1: Motivación y Retos
    add_card(col1_left, Inches(5.4), col1_w, Inches(12.8), data["sec1_title"])
    tb1 = slide.shapes.add_textbox(col1_left + Inches(0.2), Inches(6.35), col1_w - Inches(0.4), Inches(11.6))
    tf1 = tb1.text_frame
    tf1.word_wrap = True
    for idx, line in enumerate(data["sec1_text"]):
        p = tf1.paragraphs[0] if idx == 0 else tf1.add_paragraph()
        p.text = line
        p.font.size = Pt(11.5)
        p.font.color.rgb = SLATE_DARK
        p.space_after = Pt(4)
        if "•" in line or "1." in line or "2." in line or "3." in line:
            p.font.bold = True

    # Card 2: Minería Masiva y Linajes Taxonómicos
    add_card(col1_left, Inches(18.5), col1_w, Inches(26.5), data["sec2_title"])
    tb2 = slide.shapes.add_textbox(col1_left + Inches(0.2), Inches(19.45), col1_w - Inches(0.4), Inches(11.5))
    tf2 = tb2.text_frame
    tf2.word_wrap = True
    for idx, line in enumerate(data["sec2_text"]):
        p = tf2.paragraphs[0] if idx == 0 else tf2.add_paragraph()
        p.text = line
        p.font.size = Pt(11)
        p.font.color.rgb = SLATE_DARK
        p.space_after = Pt(3)
        if "•" in line or "Clado" in line:
            p.font.bold = True

    # Inserción de Gráfico Dashboard en Col 1
    dash_img = os.path.join(PROJECT_DIR, "reporte_longreads_nematodos",
                            "dashboard_metadatos_nematodos_es.png" if data["lang"] == "es" else "dashboard_nematode_metadata_en.png")
    if os.path.isfile(dash_img):
        slide.shapes.add_picture(dash_img, col1_left + Inches(0.3), Inches(31.5), width=col1_w - Inches(0.6))

    # =========================================================================
    # COLUMNA 2 (Left = 12.0", Width = 12.0")
    # =========================================================================
    col2_left = Inches(12.0)
    col2_w = Inches(12.0)

    # Card 3: Arquitectura e Innovaciones Clave
    add_card(col2_left, Inches(5.4), col2_w, Inches(22.0), data["sec3_title"])

    # Diagrama de flujo
    flow_img = os.path.join(ASSETS_DIR, f"pipeline_flowchart_{data['lang']}.png")
    if os.path.isfile(flow_img):
        slide.shapes.add_picture(flow_img, col2_left + Inches(0.3), Inches(6.35), width=col2_w - Inches(0.6))

    tb3 = slide.shapes.add_textbox(col2_left + Inches(0.2), Inches(11.2), col2_w - Inches(0.4), Inches(16.0))
    tf3 = tb3.text_frame
    tf3.word_wrap = True
    for idx, line in enumerate(data["sec3_text"]):
        p = tf3.paragraphs[0] if idx == 0 else tf3.add_paragraph()
        p.text = line
        p.font.size = Pt(11)
        p.font.color.rgb = SLATE_DARK
        p.space_after = Pt(3)
        if "•" in line:
            p.font.bold = True

    # Card 4: Benchmarks Reales y Desempeño
    add_card(col2_left, Inches(27.7), col2_w, Inches(17.3), data["sec4_title"])
    tb4 = slide.shapes.add_textbox(col2_left + Inches(0.2), Inches(28.65), col2_w - Inches(0.4), Inches(8.5))
    tf4 = tb4.text_frame
    tf4.word_wrap = True
    for idx, line in enumerate(data["sec4_text"]):
        p = tf4.paragraphs[0] if idx == 0 else tf4.add_paragraph()
        p.text = line
        p.font.size = Pt(11)
        p.font.color.rgb = SLATE_DARK
        p.space_after = Pt(3)
        if "•" in line or "Veredicto:" in line:
            p.font.bold = True

    # Inserción de Mapa Circular gbdraw de Litoditis marina
    gbdraw_img = os.path.join(PROJECT_DIR, "results", "clado_5", "Litoditis_marina_c1", "Litoditis_marina_curated_mitogenome_plot.png")
    if os.path.isfile(gbdraw_img):
        slide.shapes.add_picture(gbdraw_img, col2_left + Inches(1.8), Inches(37.3), width=Inches(8.4))

    # =========================================================================
    # COLUMNA 3 (Left = 24.6", Width = 10.6")
    # =========================================================================
    col3_left = Inches(24.6)
    col3_w = Inches(10.6)

    # Card 5: Tabla Comparativa State of the Art
    add_card(col3_left, Inches(5.4), col3_w, Inches(16.2), data["sec5_title"])

    # Creación de Tabla Comparativa
    rows = 9
    cols = 4
    table_shape = slide.shapes.add_table(rows, cols, col3_left + Inches(0.2), Inches(6.4), col3_w - Inches(0.4), Inches(14.8))
    table = table_shape.table
    table.columns[0].width = Inches(3.2)
    table.columns[1].width = Inches(2.6)
    table.columns[2].width = Inches(2.2)
    table.columns[3].width = Inches(2.2)

    table_data_es = [
        ["Capacidad / Módulo", "mito_nextflow", "MitoHiFi v3.2", "GetOrganelle"],
        ["Orquestación", "Nextflow DSL2 (-resume)", "Python procedural", "Python procedural"],
        ["Plataformas", "PacBio + ONT universal", "PacBio HiFi (ONT exp)", "Solo lecturas cortas"],
        ["Soporte Phred=0", "Sí (Conversión Q40)", "No (Falla con '!')", "N/A"],
        ["Baiting / Filtrado", "DIAMOND BLASTX (Prot)", "minimap2 (ADN)", "k-mers (ADN)"],
        ["Sensibilidad Diverg.", "Muy Alta (6 marcos)", "Baja (ADN diverge)", "Media"],
        ["Ensamblador", "Autocycler (Consenso)", "Hifiasm único", "SPAdes modificado"],
        ["Pulido / Homopol.", "Medaka + Curación CDS", "Ninguno (solo lista)", "N/A"],
        ["Salidas Gráficas", "gbdraw circular + PDF", "Gráficos lineales", "Ninguna"]
    ]

    table_data_en = [
        ["Feature / Module", "mito_nextflow", "MitoHiFi v3.2", "GetOrganelle"],
        ["Orchestration", "Nextflow DSL2 (-resume)", "Python procedural", "Python procedural"],
        ["Platforms", "PacBio + ONT universal", "PacBio HiFi (ONT exp)", "Short-reads only"],
        ["Phred=0 Support", "Yes (Q40 conversion)", "No (Fails on '!')", "N/A"],
        ["Baiting Strategy", "DIAMOND BLASTX (Prot)", "minimap2 (DNA)", "k-mers (DNA)"],
        ["Divergence Sens.", "Very High (6 frames)", "Low (DNA diverges)", "Medium"],
        ["Assembler", "Autocycler (Consensus)", "Hifiasm only", "Modified SPAdes"],
        ["Polishing / Homop.", "Medaka + CDS Curation", "None (lists only)", "N/A"],
        ["Visual Outputs", "gbdraw circular + PDF", "Linear plots", "None"]
    ]

    t_data = table_data_es if data["lang"] == "es" else table_data_en

    for r_idx, row in enumerate(t_data):
        for c_idx, val in enumerate(row):
            cell = table.cell(r_idx, c_idx)
            cell.text = val
            p = cell.text_frame.paragraphs[0]
            p.font.size = Pt(8.5 if r_idx > 0 else 9.5)
            p.alignment = PP_ALIGN.CENTER if c_idx > 0 else PP_ALIGN.LEFT
            if r_idx == 0:
                p.font.bold = True
                p.font.color.rgb = WHITE
                cell.fill.solid()
                cell.fill.fore_color.rgb = NAVY
            else:
                p.font.color.rgb = SLATE_DARK
                cell.fill.solid()
                if c_idx == 1:
                    cell.fill.fore_color.rgb = RGBColor(230, 248, 245) # Destacado mito_nextflow
                    p.font.bold = True
                else:
                    cell.fill.fore_color.rgb = ROW_ALT if r_idx % 2 == 1 else WHITE

    # Card 6: Hoja de Ruta de Futuros Desarrollos
    add_card(col3_left, Inches(22.0), col3_w, Inches(23.0), data["sec6_title"])
    tb6 = slide.shapes.add_textbox(col3_left + Inches(0.2), Inches(22.95), col3_w - Inches(0.4), Inches(21.8))
    tf6 = tb6.text_frame
    tf6.word_wrap = True

    for idx, (item_title, item_desc) in enumerate(data["sec6_items"]):
        p_t = tf6.paragraphs[0] if idx == 0 else tf6.add_paragraph()
        p_t.text = f"★ {item_title}:"
        p_t.font.size = Pt(11)
        p_t.font.bold = True
        p_t.font.color.rgb = NAVY
        p_t.space_before = Pt(4)

        p_d = tf6.add_paragraph()
        p_d.text = item_desc
        p_d.font.size = Pt(10)
        p_d.font.color.rgb = SLATE_DARK
        p_d.space_after = Pt(4)

    # 3. Footer Banner
    footer = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.8), Inches(45.5), Inches(34.4), Inches(1.8))
    footer.fill.solid()
    footer.fill.fore_color.rgb = NAVY
    footer.line.color.rgb = TEAL
    footer.line.width = Pt(2.5)

    tf_f = footer.text_frame
    tf_f.word_wrap = True
    tf_f.margin_left = Inches(0.5)
    tf_f.margin_right = Inches(0.5)
    tf_f.margin_top = Inches(0.3)
    p_foot = tf_f.paragraphs[0]
    p_foot.text = data["footer_text"]
    p_foot.font.size = Pt(12)
    p_foot.font.bold = True
    p_foot.font.color.rgb = WHITE
    p_foot.alignment = PP_ALIGN.CENTER

    prs.save(data["filename"])
    print(f"[OK] Póster PowerPoint generado: {data['filename']}")
    return data["filename"]

if __name__ == "__main__":
    create_poster(DATA_ES)
    create_poster(DATA_EN)
