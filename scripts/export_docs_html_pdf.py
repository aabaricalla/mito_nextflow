#!/usr/bin/env python3
"""
export_docs_html_pdf.py
-----------------------
Compila archivos Markdown (README.md, WORKFLOW.md, etc.) a HTML autónomo
(con imágenes embebidas, Mermaid y KaTeX) y PDF con maquetación cuidada
(sin desbordamiento de tablas ni recorte de diagramas) usando Chrome/Edge headless.
"""

import base64
import html
import mimetypes
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


CSS_TEMPLATE = r"""
@page {
    size: A4 portrait;
    margin: 15mm 13mm 17mm 13mm;
    @top-left {
        content: "__DOC_TITLE__";
        font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, Roboto, Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
    @top-right {
        content: "mito_nextflow v1.1.0";
        font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, Roboto, Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
    }
    @bottom-center {
        content: counter(page) " / " counter(pages);
        font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, Roboto, Arial, sans-serif;
        font-size: 8pt;
        color: #475569;
    }
}

@page :first {
    @top-left { content: none; }
    @top-right { content: none; }
}

* {
    box-sizing: border-box;
}

html, body {
    margin: 0;
    padding: 0;
    background: #f8fafc;
    color: #1e293b;
    font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 10pt;
    line-height: 1.55;
    -webkit-print-color-adjust: exact;
    print-color-adjust: exact;
}

.doc-container {
    max-width: 980px;
    margin: 24px auto;
    background: #ffffff;
    padding: 36px 44px;
    border-radius: 10px;
    box-shadow: 0 4px 20px rgba(15, 23, 42, 0.08);
}

h1, h2, h3, h4, h5 {
    color: #0f223d;
    font-weight: 700;
    line-height: 1.25;
    margin-top: 1.35em;
    margin-bottom: 0.55em;
    break-after: avoid;
    page-break-after: avoid;
}

h1 {
    font-size: 20pt;
    margin-top: 0;
    padding-bottom: 8px;
    border-bottom: 3px solid #2196F3;
}

h2 {
    font-size: 14.5pt;
    padding-bottom: 5px;
    border-bottom: 1.5px solid #cbd5e1;
    color: #0f294a;
}

h3 {
    font-size: 12pt;
    color: #1e3a5f;
}

h4, h5 {
    font-size: 10.5pt;
    color: #334155;
}

p {
    margin: 0.45em 0 0.7em 0;
    text-align: left;
}

a {
    color: #0369a1;
    text-decoration: none;
}

a:hover {
    text-decoration: underline;
}

hr {
    border: none;
    border-top: 1.5px solid #e2e8f0;
    margin: 18px 0;
}

ul, ol {
    margin: 0.4em 0 0.75em 0;
    padding-left: 1.5em;
}

li {
    margin: 0.25em 0;
}

blockquote {
    margin: 0.75em 0;
    padding: 8px 14px;
    background: #f1f5f9;
    border-left: 4px solid #2196F3;
    border-radius: 0 6px 6px 0;
    color: #334155;
    font-size: 9.3pt;
    break-inside: avoid;
    page-break-inside: avoid;
}

blockquote p {
    margin: 0.2em 0;
}

code {
    font-family: "Cascadia Code", "Consolas", "Fira Code", "Courier New", monospace;
    font-size: 8.5pt;
    background: #f1f5f9;
    color: #0f172a;
    padding: 1px 4px;
    border-radius: 4px;
    overflow-wrap: anywhere;
    word-break: break-word;
}

pre {
    background: #0f172a;
    color: #e2e8f0;
    padding: 11px 14px;
    border-radius: 7px;
    overflow-x: auto;
    font-size: 8.2pt;
    line-height: 1.42;
    margin: 0.75em 0;
    white-space: pre-wrap;
    word-break: break-word;
    break-inside: avoid;
    page-break-inside: avoid;
}

pre code {
    background: transparent;
    color: inherit;
    padding: 0;
    font-size: inherit;
}

/* Badges row */
.badges-row {
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    align-items: center;
    margin: 6px 0 12px 0;
}

.badges-row img {
    height: 20px;
    width: auto;
    margin: 0;
    box-shadow: none;
    border-radius: 3px;
}

/* Figures & diagrams */
.figure-block {
    margin: 12px 0 14px 0;
    text-align: center;
    break-inside: avoid;
    page-break-inside: avoid;
}

.figure-block img {
    display: block;
    max-width: 100%;
    height: auto;
    margin: 0 auto;
    border-radius: 6px;
    border: 1px solid #cbd5e1;
    box-shadow: 0 2px 10px rgba(15, 23, 42, 0.08);
}

.figure-caption {
    font-size: 8.3pt;
    color: #475569;
    margin-top: 5px;
    font-style: italic;
}

.mermaid-wrapper {
    margin: 12px 0 14px 0;
    padding: 10px;
    background: #ffffff;
    border: 1px solid #cbd5e1;
    border-radius: 8px;
    text-align: center;
    break-inside: avoid;
    page-break-inside: avoid;
    overflow: hidden;
}

.mermaid-wrapper svg {
    max-width: 100% !important;
    height: auto !important;
    max-height: 220mm !important;
    display: block;
    margin: 0 auto;
}

/* Overflow-proof publication tables */
.table-wrapper {
    width: 100%;
    margin: 10px 0 14px 0;
}

table {
    width: 100%;
    max-width: 100%;
    table-layout: fixed;
    border-collapse: collapse;
    font-size: 8.3pt;
    line-height: 1.35;
    border: 1px solid #cbd5e1;
}

thead {
    display: table-header-group;
}

tr {
    break-inside: avoid;
    page-break-inside: avoid;
}

th {
    background: #0f294a;
    color: #ffffff;
    font-weight: 600;
    padding: 6px 6px;
    border: 1px solid #1e3a5f;
    text-align: left;
    overflow-wrap: anywhere;
    word-break: break-word;
    hyphens: auto;
}

td {
    padding: 5px 6px;
    border: 1px solid #cbd5e1;
    vertical-align: top;
    overflow-wrap: anywhere;
    word-break: break-word;
    hyphens: auto;
}

tbody tr:nth-child(even) {
    background: #f8fafc;
}

td code, th code {
    font-size: 7.6pt;
    padding: 0.5px 3px;
    overflow-wrap: anywhere;
    word-break: normal;
}

th code {
    background: rgba(255, 255, 255, 0.16);
    color: #ffffff;
}

.color-swatch {
    display: inline-block;
    width: 10px;
    height: 10px;
    border-radius: 2px;
    vertical-align: middle;
    margin-right: 4px;
    border: 1px solid rgba(0, 0, 0, 0.25);
}

.lang-break {
    page-break-before: always;
    break-before: page;
}

@media print {
    html, body {
        background: #ffffff;
        font-size: 9.2pt;
        line-height: 1.46;
    }
    .doc-container {
        max-width: 100%;
        width: 100%;
        margin: 0;
        padding: 0;
        box-shadow: none;
        border-radius: 0;
    }
    h1 { font-size: 17.5pt; }
    h2 { font-size: 13pt; margin-top: 1.15em; }
    h3 { font-size: 11pt; margin-top: 0.95em; }
    table { font-size: 7.6pt; }
    td code, th code { font-size: 7.1pt; }
    pre { font-size: 7.5pt; padding: 8px 10px; }
    a { color: #0369a1; }
    .figure-block img { max-height: 115mm; object-fit: contain; }
}
"""


def encode_local_image(src: str, base_dir: Path) -> str:
    if src.startswith(("http://", "https://", "data:")):
        return src
    img_path = (base_dir / src).resolve()
    if not img_path.exists() or not img_path.is_file():
        return src
    mime, _ = mimetypes.guess_type(str(img_path))
    if not mime:
        mime = "image/png"
    data = base64.b64encode(img_path.read_bytes()).decode("ascii")
    return f"data:{mime};base64,{data}"


def slugify(text: str) -> str:
    s = re.sub(r"`([^`]+)`", r"\1", text)
    s = re.sub(r"[^\w\s-]", "", s.lower(), flags=re.UNICODE)
    s = re.sub(r"\s+", "-", s.strip())
    return s


def render_inline(text: str, base_dir: Path, in_table: bool = False) -> str:
    # Protect inline code first
    code_tokens = []

    def _save_code(m):
        code_val = m.group(1)
        # Render hex color swatch if exact hex color like #2196F3
        if re.fullmatch(r"#[0-9A-Fa-f]{6}", code_val):
            rendered = (
                f'<span class="color-swatch" style="background:{code_val};"></span>'
                f"<code>{html.escape(code_val)}</code>"
            )
        else:
            escaped = html.escape(code_val)
            if in_table:
                # Allow clean line breaks after underscores and slashes inside table cells
                escaped = escaped.replace("_", "_<wbr>").replace("/", "/<wbr>")
            rendered = f"<code>{escaped}</code>"
        idx = len(code_tokens)
        code_tokens.append(rendered)
        return f"\x00CODE{idx}\x00"

    text = re.sub(r"`([^`]+)`", _save_code, text)

    # Protect inline LaTeX math $...$
    math_tokens = []

    def _save_math(m):
        idx = len(math_tokens)
        math_tokens.append(f'<span class="math-inline">${html.escape(m.group(1))}$</span>')
        return f"\x00MATH{idx}\x00"

    text = re.sub(r"(?<!\\)\$([^$\n]+?)(?<!\\)\$", _save_math, text)

    # Escape raw HTML outside protected tokens (except simple <a id="..."></a>)
    anchor_tokens = []

    def _save_anchor(m):
        idx = len(anchor_tokens)
        anchor_tokens.append(m.group(0))
        return f"\x00ANCH{idx}\x00"

    text = re.sub(r'<a\s+id="[^"]+">\s*</a>', _save_anchor, text)
    text = html.escape(text)

    # Linked badge images: [![alt](img)](href)
    def _linked_img(m):
        alt = m.group(1)
        img_src = encode_local_image(m.group(2), base_dir)
        href = m.group(3)
        return f'<a href="{href}"><img src="{img_src}" alt="{alt}"></a>'

    text = re.sub(r"\[!\[([^\]]*)\]\(([^)]+)\)\]\(([^)]+)\)", _linked_img, text)

    # Inline images: ![alt](src)
    def _inline_img(m):
        alt = m.group(1)
        img_src = encode_local_image(m.group(2), base_dir)
        return f'<img src="{img_src}" alt="{alt}">'

    text = re.sub(r"!\[([^\]]*)\]\(([^)]+)\)", _inline_img, text)

    # Links: [label](href)
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', text)

    # Bold + italic, bold (allowing nested *italic*), italic
    text = re.sub(r"\*\*\*([^*]+)\*\*\*", r"<strong><em>\1</em></strong>", text)
    text = re.sub(r"\*\*((?:[^*]|\*(?!\*))+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<!\w)\*([^*\n]+)\*(?!\w)", r"<em>\1</em>", text)

    # Restore tokens
    for idx, val in enumerate(anchor_tokens):
        text = text.replace(f"\x00ANCH{idx}\x00", val)
    for idx, val in enumerate(math_tokens):
        text = text.replace(f"\x00MATH{idx}\x00", val)
    for idx, val in enumerate(code_tokens):
        text = text.replace(f"\x00CODE{idx}\x00", val)

    return text


def split_table_row(line: str):
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    return [c.strip() for c in s.split("|")]


def compute_column_widths(headers, rows):
    n = len(headers)
    if n == 0:
        return []
    weights = []
    for col_idx in range(n):
        h_clean = re.sub(r"[`*_\[\]]", "", headers[col_idx])
        lengths = [len(h_clean)]
        for r in rows:
            cell = r[col_idx] if col_idx < len(r) else ""
            c_clean = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", cell)
            c_clean = re.sub(r"[`*_]", "", c_clean)
            lengths.append(len(c_clean))
        # Use 80th percentile length so one huge cell doesn't crush other columns
        lengths.sort()
        p80 = lengths[int(0.8 * (len(lengths) - 1))]
        w = max(8.0, min(62.0, float(p80) + 4.0))
        # Narrow columns like "Etapa", "Obligatoria", "Color Hex", "Clado"
        if max(lengths) <= 12:
            w = max(7.0, min(14.0, float(max(lengths)) + 3.0))
        weights.append(w)

    total = sum(weights)
    pcts = [round((w / total) * 100.0, 1) for w in weights]
    # Enforce sensible minimum width per column (8%) and re-normalize to 100%
    pcts = [max(8.5, p) for p in pcts]
    s = sum(pcts)
    pcts = [round((p / s) * 100.0, 1) for p in pcts]
    diff = round(100.0 - sum(pcts), 1)
    pcts[-1] = round(pcts[-1] + diff, 1)
    return pcts


def parse_markdown_to_html(md_text: str, base_dir: Path) -> str:
    lines = md_text.replace("\r\n", "\n").split("\n")
    out = []
    i = 0
    n = len(lines)

    while i < n:
        line = lines[i]
        stripped = line.strip()

        # Blank line
        if not stripped:
            i += 1
            continue

        # Explicit language anchor (start English section on fresh page in PDF)
        if stripped == '<a id="english"></a>':
            out.append('<div class="lang-break"></div><a id="english"></a>')
            i += 1
            continue
        if re.fullmatch(r'<a\s+id="[^"]+">\s*</a>', stripped):
            out.append(stripped)
            i += 1
            continue

        # Horizontal rule
        if re.fullmatch(r"[-*_]{3,}", stripped):
            out.append("<hr>")
            i += 1
            continue

        # Fenced code block or Mermaid block
        m_fence = re.match(r"^```(\w*)\s*$", stripped)
        if m_fence:
            lang = m_fence.group(1).lower()
            code_lines = []
            i += 1
            while i < n and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i])
                i += 1
            i += 1  # consume closing ```
            code_body = "\n".join(code_lines)
            if lang == "mermaid":
                out.append(
                    f'<div class="mermaid-wrapper"><div class="mermaid">\n{html.escape(code_body)}\n</div></div>'
                )
            else:
                cls = f' class="language-{lang}"' if lang else ""
                out.append(f"<pre><code{cls}>{html.escape(code_body)}</code></pre>")
            continue

        # Headings
        m_head = re.match(r"^(#{1,6})\s+(.+)$", stripped)
        if m_head:
            level = len(m_head.group(1))
            raw_title = m_head.group(2).strip()
            hid = slugify(raw_title)
            out.append(f'<h{level} id="{hid}">{render_inline(raw_title, base_dir)}</h{level}>')
            i += 1
            continue

        # Standalone image line -> Figure with caption
        m_img = re.fullmatch(r"!\[([^\]]*)\]\(([^)]+)\)", stripped)
        if m_img:
            alt = m_img.group(1)
            src = encode_local_image(m.group(2) if False else m_img.group(2), base_dir)
            cap = f'<div class="figure-caption">{html.escape(alt)}</div>' if alt else ""
            out.append(f'<div class="figure-block"><img src="{src}" alt="{html.escape(alt)}">{cap}</div>')
            i += 1
            continue

        # Badge line(s)
        if stripped.startswith("[!["):
            badge_lines = []
            while i < n and lines[i].strip().startswith("[!["):
                badge_lines.append(render_inline(lines[i].strip(), base_dir))
                i += 1
            out.append(f'<div class="badges-row">{" ".join(badge_lines)}</div>')
            continue

        # Blockquote
        if stripped.startswith(">"):
            bq_lines = []
            while i < n and lines[i].strip().startswith(">"):
                bq_lines.append(re.sub(r"^>\s?", "", lines[i].strip()))
                i += 1
            bq_html = "<br>".join(render_inline(l, base_dir) for l in bq_lines if l)
            out.append(f"<blockquote><p>{bq_html}</p></blockquote>")
            continue

        # Markdown Table
        if "|" in stripped and i + 1 < n and re.match(r"^\s*\|?[\s:-]+\|[\s|:-]*$", lines[i + 1]):
            headers = split_table_row(lines[i])
            align_cells = split_table_row(lines[i + 1])
            aligns = []
            for ac in align_cells:
                if ac.startswith(":") and ac.endswith(":"):
                    aligns.append("center")
                elif ac.endswith(":"):
                    aligns.append("right")
                else:
                    aligns.append("left")
            i += 2
            rows = []
            while i < n and "|" in lines[i] and lines[i].strip():
                rows.append(split_table_row(lines[i]))
                i += 1

            widths = compute_column_widths(headers, rows)
            colgroup = "".join(f'<col style="width:{w}%;">' for w in widths)
            thead_cells = []
            for idx, h_cell in enumerate(headers):
                al = aligns[idx] if idx < len(aligns) else "left"
                thead_cells.append(f'<th style="text-align:{al};">{render_inline(h_cell, base_dir, in_table=True)}</th>')

            tbody_rows = []
            for r in rows:
                tds = []
                for idx in range(len(headers)):
                    cell = r[idx] if idx < len(r) else ""
                    al = aligns[idx] if idx < len(aligns) else "left"
                    tds.append(f'<td style="text-align:{al};">{render_inline(cell, base_dir, in_table=True)}</td>')
                tbody_rows.append(f"<tr>{''.join(tds)}</tr>")

            out.append(
                f'<div class="table-wrapper"><table>'
                f"<colgroup>{colgroup}</colgroup>"
                f"<thead><tr>{''.join(thead_cells)}</tr></thead>"
                f"<tbody>{''.join(tbody_rows)}</tbody>"
                f"</table></div>"
            )
            continue

        # Unordered or Ordered List (with 1-level nesting support)
        if re.match(r"^(\s*)([-*+]|\d+\.)\s+", line):
            is_ordered = bool(re.match(r"^\s*\d+\.\s+", line))
            tag = "ol" if is_ordered else "ul"
            items_html = []
            while i < n and lines[i].strip():
                cur = lines[i]
                m_top = re.match(r"^(\s*)([-*+]|\d+\.)\s+(.*)$", cur)
                if not m_top:
                    break
                indent = len(m_top.group(1))
                item_text = render_inline(m_top.group(3).strip(), base_dir)
                i += 1
                sub_items = []
                while i < n and lines[i].strip():
                    m_sub = re.match(r"^(\s+)([-*+]|\d+\.)\s+(.*)$", lines[i])
                    if m_sub and len(m_sub.group(1)) > indent:
                        sub_items.append(f"<li>{render_inline(m_sub.group(3).strip(), base_dir)}</li>")
                        i += 1
                    elif lines[i].startswith("  ") and not re.match(r"^\s*```", lines[i]):
                        # Continuation line of same list item
                        item_text += " " + render_inline(lines[i].strip(), base_dir)
                        i += 1
                    else:
                        break
                if sub_items:
                    items_html.append(f"<li>{item_text}<ul>{''.join(sub_items)}</ul></li>")
                else:
                    items_html.append(f"<li>{item_text}</li>")
            out.append(f"<{tag}>{''.join(items_html)}</{tag}>")
            continue

        # Paragraph
        para_lines = []
        while (
            i < n
            and lines[i].strip()
            and not lines[i].strip().startswith(("#", ">", "```", "![", "[!["))
            and not re.fullmatch(r"[-*_]{3,}", lines[i].strip())
            and not re.match(r"^\s*([-*+]|\d+\.)\s+", lines[i])
            and not (
                "|" in lines[i]
                and i + 1 < n
                and re.match(r"^\s*\|?[\s:-]+\|[\s|:-]*$", lines[i + 1])
            )
        ):
            para_lines.append(lines[i].strip())
            i += 1
        out.append(f"<p>{render_inline(' '.join(para_lines), base_dir)}</p>")

    return "\n".join(out)


def build_html_document(md_path: Path) -> str:
    md_text = md_path.read_text(encoding="utf-8")
    m_title = re.search(r"^#\s+(.+)$", md_text, flags=re.MULTILINE)
    doc_title = re.sub(r"`([^`]+)`", r"\1", m_title.group(1).strip()) if m_title else md_path.stem
    body_html = parse_markdown_to_html(md_text, md_path.parent)
    css = CSS_TEMPLATE.replace("__DOC_TITLE__", doc_title.replace('"', "'"))

    return f"""<!DOCTYPE html>
<html lang="es">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{html.escape(doc_title)}</title>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">
<style>
{css}
</style>
</head>
<body>
<div class="doc-container">
{body_html}
</div>
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js"
    onload="renderMathInElement(document.body, {{delimiters: [{{left: '$$', right: '$$', display: true}}, {{left: '$', right: '$', display: false}}]}});"></script>
<script src="https://cdn.jsdelivr.net/npm/mermaid@10/dist/mermaid.min.js"></script>
<script>
document.addEventListener("DOMContentLoaded", async () => {{
    if (typeof mermaid !== "undefined") {{
        mermaid.initialize({{
            startOnLoad: false,
            theme: "default",
            securityLevel: "loose",
            flowchart: {{
                useMaxWidth: true,
                htmlLabels: true,
                curve: "basis",
                nodeSpacing: 32,
                rankSpacing: 38
            }},
            themeVariables: {{
                fontSize: "12px",
                fontFamily: "Segoe UI, Arial, sans-serif",
                primaryColor: "#eff6ff",
                primaryBorderColor: "#2196F3",
                primaryTextColor: "#0f172a",
                lineColor: "#475569"
            }}
        }});
        try {{
            await mermaid.run({{ querySelector: ".mermaid" }});
            document.querySelectorAll(".mermaid svg").forEach(svg => {{
                svg.removeAttribute("height");
                svg.style.maxWidth = "100%";
                svg.style.height = "auto";
            }});
        }} catch (e) {{
            console.error("Mermaid render error:", e);
        }}
    }}
}});
</script>
</body>
</html>
"""


def find_browser() -> str:
    candidates = [
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        "/mnt/c/Program Files/Google/Chrome/Application/chrome.exe",
        "/mnt/c/Program Files (x86)/Microsoft/Edge/Application/msedge.exe",
        shutil.which("google-chrome"),
        shutil.which("chromium"),
        shutil.which("chromium-browser"),
        shutil.which("msedge"),
    ]
    for c in candidates:
        if c and os.path.exists(c):
            return c
    raise FileNotFoundError("No se encontró Chrome/Edge/Chromium para exportar PDF.")


def to_browser_paths(html_path: Path, pdf_path: Path, browser: str):
    if browser.startswith("/mnt/") and browser.endswith(".exe"):
        win_html = subprocess.check_output(["wslpath", "-w", str(html_path.resolve())], text=True).strip()
        win_pdf = subprocess.check_output(["wslpath", "-w", str(pdf_path.resolve())], text=True).strip()
        file_url = "file:///" + win_html.replace("\\", "/")
        return file_url, win_pdf
    return html_path.resolve().as_uri(), str(pdf_path.resolve())


def render_pdf(html_path: Path, pdf_path: Path):
    browser = find_browser()
    file_url, out_pdf = to_browser_paths(html_path, pdf_path, browser)
    cmd = [
        browser,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--run-all-compositor-stages-before-draw",
        "--virtual-time-budget=12000",
        "--no-pdf-header-footer",
        f"--print-to-pdf={out_pdf}",
        file_url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not pdf_path.exists() or pdf_path.stat().st_size == 0:
        raise RuntimeError(
            f"Error exportando PDF ({pdf_path}): rc={res.returncode}\nSTDERR: {res.stderr}"
        )


def export_markdown(md_path: Path):
    html_path = md_path.with_suffix(".html")
    pdf_path = md_path.with_suffix(".pdf")
    html_content = build_html_document(md_path)
    html_path.write_text(html_content, encoding="utf-8")
    print(f"[OK] HTML generado: {html_path} ({html_path.stat().st_size / 1024:.1f} KB)")
    render_pdf(html_path, pdf_path)
    print(f"[OK] PDF generado : {pdf_path} ({pdf_path.stat().st_size / 1024:.1f} KB)")


def main():
    repo_root = Path(__file__).resolve().parent.parent
    targets = [Path(p) for p in sys.argv[1:]] if len(sys.argv) > 1 else [
        repo_root / "README.md",
        repo_root / "WORKFLOW.md",
    ]
    for md_path in targets:
        if not md_path.exists():
            print(f"[ERROR] Archivo no encontrado: {md_path}", file=sys.stderr)
            sys.exit(1)
        export_markdown(md_path)


if __name__ == "__main__":
    main()
