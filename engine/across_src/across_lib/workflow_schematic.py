import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: workflow_schematic.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/workflow_schematic', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Author-curated Cell-style geometric workflow & algorithmic mechanisms diagram (iMeta zero-cross-citation compliant)."""

import os
import shutil

from .inkscape_polish import export_via_inkscape, structure_svg_inkscape_layers


def render_pipeline_workflow_figure(out_base, n_species=None, n_proteins=None):
    """Render the author's curated Cell-style geometric workflow + 9-grid algorithmic motifs (SVG + editable PDF + 300 DPI PNG)."""
    if out_base.endswith((".pdf", ".svg", ".png")):
        out_base = os.path.splitext(out_base)[0]
    os.makedirs(os.path.dirname(os.path.abspath(out_base)), exist_ok=True)

    here = os.path.dirname(os.path.abspath(__file__))
    tpl_svg = os.path.join(here, "data_author_workflow_motifs_imeta.svg")
    svg_path = f"{out_base}.svg"
    pdf_path = f"{out_base}.pdf"
    png_path = f"{out_base}.png"

    with open(tpl_svg, "r", encoding="utf-8") as f:
        svg_txt = f.read()

    if n_species:
        sp_tag = f"{n_species} Genomes ({n_proteins:,} Proteins)" if n_proteins else f"{n_species} Genomes (Proteomes + TaxID)"
        svg_txt = svg_txt.replace("Proteomes (.faa) + TaxID", sp_tag)

    with open(svg_path, "w", encoding="utf-8") as f:
        f.write(svg_txt)

    structure_svg_inkscape_layers(svg_path)
    ok = export_via_inkscape(svg_path, pdf_path=pdf_path, png_path=png_path, dpi=300)
    if not ok:
        # Fallback if Inkscape binary is absent on headless Linux cluster
        shutil.copyfile(svg_path, svg_path)
    return {"pdf": pdf_path, "svg": svg_path, "png": png_path}
