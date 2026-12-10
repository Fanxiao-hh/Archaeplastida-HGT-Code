import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: style.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/style', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Publication styling, palettes, editable-font rcParams, and Inkscape-enhanced vector export helpers."""

import os
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .inkscape_polish import export_via_inkscape, find_inkscape, structure_svg_inkscape_layers

# Publication-grade rcParams: Type 42 TrueType in PDF/PS & raw <text> in SVG (100% editable in Illustrator/Inkscape)
PUB_RCPARAMS = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.65,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "acrossgenomes_deterministic_v2",
    "figure.dpi": 150,
}

def apply_pub_style():
    plt.rcParams.update(PUB_RCPARAMS)

apply_pub_style()

# Universal taxonomic kingdom / supergroup palette (colorblind-aware, matching iMeta / Nature aesthetics)
KINGDOM_COLORS = {
    "Bacteria": "#2b7bba",
    "Archaea": "#756bb1",
    "Fungi": "#cb181d",
    "Metazoa": "#d95f02",
    "Chromalveolata": "#2ca25f",
    "SAR": "#2ca25f",
    "Viridiplantae": "#34a800",
    "Rhodophyta": "#c80c00",
    "Glaucophyta": "#2884a4",
    "Glaucocystophyceae": "#2884a4",
    "Amoebozoa": "#8c6d31",
    "Viruses": "#7c3aed",
    "Opisthokonta": "#bd9e39",
    "Other_Euk": "#fd8d3c",
    "Eukaryota": "#6baed6",
    "Unknown": "#bdbdbd",
}

# Exact pixel-calibrated focal clade colors matching original iMeta Figure 1A/1B + universal cross-domain support
FOCAL_KNOWN_COLORS = {
    # Archaeplastida (exact RGB hex extracted from original Figure1.tif)
    "Glaucophyta": "#2884a4",
    "Glaucocystophyceae": "#2884a4",
    "Rhodophyta": "#c80c00",
    "Viridiplantae": "#34a800",
    "Chlorophyta": "#40d414",
    "Streptophyta": "#34a800",
    "Prasinodermophyta": "#289888",
    # Metazoa
    "Chordata": "#2b5c8f",
    "Arthropoda": "#d95f02",
    "Mollusca": "#7570b3",
    "Nematoda": "#e7298a",
    "Cnidaria": "#66a61e",
    # Fungi
    "Ascomycota": "#d95f02",
    "Basidiomycota": "#7570b3",
    "Mucoromycota": "#1b9e77",
    # Prokaryotes (GTDB / modern NCBI & legacy synonyms)
    "Pseudomonadota": "#3182bd",
    "Proteobacteria": "#3182bd",
    "Bacillota": "#e6550d",
    "Firmicutes": "#e6550d",
    "Actinomycetota": "#756bb1",
    "Actinobacteria": "#756bb1",
    "Cyanobacteriota": "#1b9e77",
    "Cyanobacteria": "#1b9e77",
    "Bacteroidota": "#d95f02",
    "Bacteroidetes": "#d95f02",
    "Euryarchaeota": "#8c6bb1",
    "Halobacteriota": "#8c6bb1",
    "Thermoproteota": "#dd3497",
}

CLADE_CYCLE = [
    "#2884a4", "#c80c00", "#40d414", "#34a800", "#e67e22",
    "#7570b3", "#17becf", "#d95f02", "#8c564b", "#e377c2",
    "#bcbd22", "#636363", "#3182bd", "#e7298a", "#66a61e",
]

def assign_clade_colors(clade_names):
    """Deterministically assign colors to any set of clade names across any domain of life."""
    uniq = [c for c in dict.fromkeys(clade_names) if c]
    out = {}
    ci = 0
    for c in uniq:
        if c in FOCAL_KNOWN_COLORS:
            out[c] = FOCAL_KNOWN_COLORS[c]
        else:
            while CLADE_CYCLE[ci % len(CLADE_CYCLE)] in out.values() and ci < len(CLADE_CYCLE) * 2:
                ci += 1
            out[c] = CLADE_CYCLE[ci % len(CLADE_CYCLE)]
            ci += 1
    return out


def clean_species_display(sp_stem, sci_name=None, include_code=False):
    """Format a clean binomial / strain display name without hardcoded assumptions."""
    code_match = re.match(r"^(A\d{3}|[A-Z]\d{2,4})_", sp_stem)
    code = code_match.group(1) if code_match else ""
    if sci_name and not sci_name.isdigit():
        base = sci_name.strip()
        if include_code and code:
            return f"{base} ({code})"
        return base
    s = sp_stem
    if s.endswith(".pep_dir"):
        s = s[:-8]
    elif s.endswith("_dir"):
        s = s[:-4]
    if code_match:
        s = s[len(code_match.group(0)):]
    if "--" in s:
        s = s.split("--")[-1]
    return s.replace("_", " ").strip()


def save_pub_figure(fig, out_base, dpi=300, close=True, use_inkscape=True):
    """Export publication-ready layered SVG + TrueType vector PDF + high-DPI PNG simultaneously.

    When local Inkscape 1.4+ is available and use_inkscape=True, structures the SVG into semantic
    Inkscape layers (`00_Background_Canvas`, `01_Deterministic_Data_Tracks`,
    `02_Scientific_Illustrations`, `03_Typography_and_Labels`) and exports PDF & PNG via Inkscape CLI
    with pure-Python Matplotlib fallback if Inkscape is unavailable.
    """
    os.makedirs(os.path.dirname(os.path.abspath(out_base)), exist_ok=True)
    pdf_p = out_base + ".pdf"
    svg_p = out_base + ".svg"
    png_p = out_base + ".png"

    # 1) Always write master SVG first
    fig.savefig(svg_p, bbox_inches="tight", pad_inches=0.08, facecolor="white")
    structure_svg_inkscape_layers(svg_p)

    # 2) Export PDF & PNG via Inkscape CLI if available, otherwise fallback to Matplotlib Type-42 export
    ink = find_inkscape() if use_inkscape else None
    ink_ok = False
    if ink:
        ink_ok = export_via_inkscape(svg_p, pdf_path=pdf_p, png_path=png_p, dpi=dpi, inkscape_bin=ink)
    if not ink_ok:
        fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.08, facecolor="white")
        fig.savefig(png_p, dpi=dpi, bbox_inches="tight", pad_inches=0.08, facecolor="white")

    if close:
        plt.close(fig)
    return [pdf_p, svg_p, png_p]
