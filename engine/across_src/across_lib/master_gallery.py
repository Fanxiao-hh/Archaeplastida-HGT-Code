import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: master_gallery.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/master_gallery', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Self-contained interactive HTML Master Gallery aggregating all AcrossGenomes figures, iTOL bundles, and tables."""

import base64
import glob
import html
import os


def build_master_gallery_html(outdir, title="AcrossGenomes v2.0 — Cross-Genome HGT Master Report"):
    """Scan outdir for generated PNG previews, vector PDFs/SVGs, HTMLs, iTOL zip bundles, and TSV/XLSX tables,
    and emit a standalone navigable HTML report (`AcrossGenomes_Master_Report.html`).
    """
    outdir = os.path.abspath(outdir)
    pngs = sorted(
        p for p in glob.glob(os.path.join(outdir, "**", "*.png"), recursive=True)
        if "extras_optional" not in os.path.relpath(p, outdir).split(os.sep)
    )
    zips = sorted(glob.glob(os.path.join(outdir, "**", "*_itol_bundle.zip"), recursive=True))
    htmls = sorted(
        p for p in glob.glob(os.path.join(outdir, "**", "*.html"), recursive=True)
        if os.path.basename(p) != "AcrossGenomes_Master_Report.html"
    )
    tables = sorted(
        glob.glob(os.path.join(outdir, "**", "*.tsv"), recursive=True)
        + glob.glob(os.path.join(outdir, "**", "*.xlsx"), recursive=True)
    )

    cards = []
    for png in pngs:
        rel_png = os.path.relpath(png, outdir)
        base_no_ext = png[:-4]
        sec = os.path.relpath(os.path.dirname(png), outdir)
        links = [f'<a href="{html.escape(rel_png)}" target="_blank">PNG (300 dpi)</a>']
        for ext, lbl in ((".pdf", "Vector PDF"), (".svg", "Vector SVG")):
            if os.path.isfile(base_no_ext + ext):
                rel_v = os.path.relpath(base_no_ext + ext, outdir)
                links.append(f'<a href="{html.escape(rel_v)}" target="_blank">{lbl}</a>')
        cards.append(f"""
        <div class="card">
          <div class="card-hdr">
            <span class="badge">{html.escape(sec)}</span>
            <strong>{html.escape(os.path.basename(base_no_ext))}</strong>
            <span class="links">{' · '.join(links)}</span>
          </div>
          <a href="{html.escape(rel_png)}" target="_blank">
            <img src="{html.escape(rel_png)}" loading="lazy" alt="{html.escape(os.path.basename(png))}">
          </a>
        </div>
        """)

    itol_items = [
        f'<li><a href="{html.escape(os.path.relpath(z, outdir))}">{html.escape(os.path.relpath(z, outdir))}</a> '
        f'({os.path.getsize(z) // 1024:,} KB)</li>'
        for z in zips
    ]
    html_items = [
        f'<li><a href="{html.escape(os.path.relpath(h, outdir))}" target="_blank">{html.escape(os.path.relpath(h, outdir))}</a></li>'
        for h in htmls
    ]
    tbl_items = [
        f'<li><a href="{html.escape(os.path.relpath(t, outdir))}">{html.escape(os.path.relpath(t, outdir))}</a> '
        f'({os.path.getsize(t) // 1024:,} KB)</li>'
        for t in tables
    ]

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{html.escape(title)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
         margin: 0; padding: 24px 36px; background: #f8fafc; color: #0f172a; }}
  h1 {{ font-size: 22px; margin-bottom: 6px; }}
  .sub {{ color: #475569; font-size: 13px; margin-bottom: 20px; }}
  .meta-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr)); gap: 16px; margin-bottom: 24px; }}
  .meta-box {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 12px 16px; }}
  .meta-box h3 {{ margin: 0 0 8px; font-size: 14px; color: #1e3a8a; }}
  .meta-box ul {{ margin: 0; padding-left: 18px; font-size: 12.5px; line-height: 1.6; max-height: 180px; overflow-y: auto; }}
  .gallery {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(480px, 1fr)); gap: 20px; }}
  .card {{ background: #fff; border: 1px solid #cbd5e1; border-radius: 10px; overflow: hidden; box-shadow: 0 1px 3px rgba(0,0,0,0.05); }}
  .card-hdr {{ padding: 10px 14px; background: #f1f5f9; border-bottom: 1px solid #e2e8f0;
               display: flex; flex-wrap: wrap; gap: 8px; align-items: center; font-size: 13px; }}
  .badge {{ background: #dbeafe; color: #1d4ed8; font-weight: 600; padding: 2px 7px; border-radius: 4px; font-size: 11px; }}
  .links {{ margin-left: auto; font-size: 12px; }}
  .links a {{ color: #0284c7; text-decoration: none; font-weight: 500; }}
  .links a:hover {{ text-decoration: underline; }}
  .card img {{ width: 100%; height: auto; display: block; background: #fff; }}
</style>
</head>
<body>
  <h1>{html.escape(title)}</h1>
  <div class="sub">Dual-Track Output: Track A (Standard iTOL v6 Bundles + API Uploader) &amp; Track B (100% Offline Vector PDF/SVG + Interactive HTML)</div>
  <div class="meta-grid">
    <div class="meta-box">
      <h3>Track A: iTOL v6 Ready Bundles ({len(zips)})</h3>
      <ul>{''.join(itol_items) or '<li>None generated</li>'}</ul>
    </div>
    <div class="meta-box">
      <h3>Interactive ECharts Apps ({len(htmls)})</h3>
      <ul>{''.join(html_items) or '<li>None generated</li>'}</ul>
    </div>
    <div class="meta-box">
      <h3>Summary &amp; Supplementary Tables ({len(tables)})</h3>
      <ul>{''.join(tbl_items) or '<li>None generated</li>'}</ul>
    </div>
  </div>
  <div class="gallery">
    {''.join(cards)}
  </div>
</body>
</html>
"""
    report_path = os.path.join(outdir, "AcrossGenomes_Master_Report.html")
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(doc)
    return report_path
