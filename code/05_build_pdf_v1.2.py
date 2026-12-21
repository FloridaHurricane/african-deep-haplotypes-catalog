#!/usr/bin/env python3
"""Compile African_Deep_Haplotypes_Catalog_v1.2.md -> PDF via HTML + headless Chrome.
Clean academic layout with neutral running header/footer (zero internal labels).
"""
import os, re, subprocess, argparse
from pathlib import Path
import markdown

# Paths resolved relative to the repository root (parent of code/); override with CLI flags.
BASE = str(Path(__file__).resolve().parent.parent)
_ap = argparse.ArgumentParser(description='Compile the v1.2 manuscript Markdown to PDF.')
_ap.add_argument('--md', default=os.path.join(BASE, 'African_Deep_Haplotypes_Catalog_v1.2.md'))
_ap.add_argument('--pdf', default=os.path.join(BASE, 'African_Deep_Haplotypes_Catalog_v1.2.pdf'))
_args = _ap.parse_args()
MD_PATH = _args.md
HTML_PATH = os.path.join(BASE, 'code', '_build_v1.2.html')
PDF_PATH = _args.pdf

src = open(MD_PATH).read()
body = markdown.markdown(src, extensions=['tables', 'sane_lists'])
# Fix relative image paths since HTML is in code/
body = body.replace('src="figures/', 'src="../figures/')

body = re.sub(r'(</p>\s*)<p><em>(Figure \d+\..*?)</em></p>', r'\1<p class="caption"><em>\2</em></p>', body, flags=re.S)
body = re.sub(r'(</table>\s*)<p><em>(Table \d+\..*?)</em></p>', r'\1<p class="table-caption"><em>\2</em></p>', body, flags=re.S)
body = re.sub(r'(<h2>Abstract</h2>\s*)(.*?)(\s*<hr />)', r'\1<div class="abstract">\2</div>\3', body, flags=re.S)
body = re.sub(r'(<h2>7\. References</h2>)', r'\1<div class="refs">', body)
if '<div class="refs">' in body:
    body += '</div>'

css = """
@page {
  size: Letter;
  margin: 0.78in 0.72in 0.80in 0.72in;
  @top-right {
    content: "African Deep Haplotypes Catalog — v1.2";
    font-family: 'DejaVu Sans', sans-serif;
    font-size: 7.5pt;
    color: #6c7a89;
  }
  @bottom-center {
    content: "Page " counter(page) " of " counter(pages);
    font-family: 'DejaVu Sans', sans-serif;
    font-size: 7.5pt;
    color: #6c7a89;
  }
}
@page :first {
  @top-right { content: none; }
}
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body { font-family: 'Tinos', 'Liberation Serif', 'Times New Roman', serif; font-size: 10.0pt; line-height: 1.38; color: #1b1b1b; }
h1 { font-size: 16.0pt; line-height: 1.22; margin: 0 0 8px 0; color: #102a43; }
h2 { font-size: 13.0pt; color: #1f4e79; margin: 15px 0 6px 0; page-break-after: avoid; border-bottom: 0.8px solid #d9e2ec; padding-bottom: 2px; }
h3 { font-size: 11.0pt; color: #1f4e79; margin: 11px 0 4px 0; page-break-after: avoid; }
h4 { font-size: 10.2pt; color: #243b53; margin: 9px 0 3px 0; page-break-after: avoid; }
p { margin: 0 0 6.5px 0; text-align: justify; hyphens: auto; }
ul, ol { margin: 0 0 7px 0; padding-left: 20px; }
li { margin-bottom: 3px; text-align: justify; }
hr { border: 0; border-top: 1px solid #1f4e79; margin: 8px 0; }
code { font-family: 'DejaVu Sans Mono', monospace; font-size: 8.0pt; background: #f1f5f9; padding: 0 2px; border-radius: 2px; }
img { display: block; max-width: 100%; margin: 8px auto 4px auto; page-break-inside: avoid; }
p.caption, p.table-caption { font-size: 8.4pt; line-height: 1.30; margin: 2px 0 10px 0; color: #334e68; text-align: justify; }
table { border-collapse: collapse; width: 100%; margin: 6px 0 4px 0; font-size: 7.2pt; page-break-inside: avoid; }
th { background: #e8eef4; border-bottom: 1.2px solid #1f4e79; border-top: 1.2px solid #1f4e79; padding: 2.8px 2.5px; text-align: center; font-weight: bold; }
td { border-bottom: 0.5px solid #cbd5e1; padding: 2.4px 2.5px; text-align: center; vertical-align: top; }
td:first-child, th:first-child { text-align: left; }
sub, sup { font-size: 72%; }
.abstract { background: #f4f7fa; border-left: 3px solid #1f4e79; padding: 8px 12px; margin-bottom: 8px; }
.abstract p { margin: 0; font-size: 9.5pt; }
.refs li { font-size: 8.5pt; margin-bottom: 2.2px; text-align: left; }
"""

html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>African Deep Haplotypes Catalog v1.2</title><style>{css}</style></head><body>{body}</body></html>"
open(HTML_PATH, 'w').write(html)

subprocess.run([
    'google-chrome', '--headless=new', '--disable-gpu', '--no-sandbox',
    '--no-pdf-header-footer', f'--print-to-pdf={PDF_PATH}',
    'file://' + HTML_PATH
], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
os.remove(HTML_PATH)
print('Built PDF:', PDF_PATH, 'size:', os.path.getsize(PDF_PATH), 'bytes')
