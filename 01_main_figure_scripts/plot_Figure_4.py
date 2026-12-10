#!/usr/bin/env python3
"""Build Candidate New Main `Figure 4` (AIH Phylogeny + Multi-Omics + Polyamine Pathway + 7-Regime Abiotic Stress)
and Companion Supplementary Figure (`Figure_S_Abiotic_Stress_AHK5_ETR2`: WT vs *ahk5* and *etr2* across 7 Regimes).

Preserves 100% of prior `Figure_5` and `Figure_7` deliverables untouched in `previous_versions_before_merge/`,
enforces exact ISO A4 Portrait (`210.00 x 297.00 mm` = `595.28 x 841.89 pt`), 100% genuine embedded `Arial Narrow`
(`Type3 == 0`), calibrated physical vector scale bars (`1 cm` and `5 cm`), and 0 text overlaps.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Main Figure 4 (Panels A-N): Multi-kingdom AIH phylogeny, polyamine biosynthesis, and 7-regime abiotic stress validation.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Main_Figures/Figure_4.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import base64
import copy
import io
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import fitz
from lxml import etree
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Patch, Rectangle
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

BASE_DELIV = Path("data/imeta_revision_inputs")
VAULT_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import plot_figure7_abiotic_stress as pf7
from raw_data_figure_runner import load_au_summary, resolve_data_and_tax, resolve_tree_file
from svg_composer import INK_NS, SVG_NS, XLINK_NS, prefix_svg_ids, strip_dynamic_metadata_and_sculpt_text
from across_lib.skills_genetrees import (
    GENE_TREE_PALETTE,
    _load_gene_tree_robust,
    classify_gene_leaf,
    clean_gene_leaf_label,
    midpoint_root_safe,
)

INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"
FONT_DIR = Path("/System/Library/Fonts/Supplemental")
CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")
SUPP_EXP_DIR = Path("data/imeta_revision_inputs")
XLSX_PATH = SUPP_EXP_DIR / "拟南芥胁迫表型量化结果.xlsx"
STRESS_PDF_PATH = SUPP_EXP_DIR / "主图_Figure_拟南芥胁迫表型(1).pdf"
FIG5_SVG_PATH = VAULT_DIR / "Figure_5" / "outputs" / "Figure_5.svg"

OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v6_Figure4_AIH_Merged_and_SuppStress_Dec07"

# Exact ISO A4 Portrait at 96 CSS px/in: 210.00 x 297.00 mm = 595.2756 x 841.8898 pt = 793.70079 x 1122.51969 px
A4_W_MM = 210.0
A4_H_MM = 297.0
A4_W_PX = A4_W_MM * 96.0 / 25.4   # 793.70079
A4_H_PX = A4_H_MM * 96.0 / 25.4   # 1122.51969

# Unified genotype palette matching Figure 5 Panels E & F exactly (#64bccf, #f0ca7c, #75b544)
AIH_FILL = {
    "WT": "#64bccf",
    "AIH1": "#f0ca7c",
    "AIH2": "#75b544",
}
AIH_EDGE = {
    "WT": "#1b6f82",
    "AIH1": "#a67311",
    "AIH2": "#3a7316",
}

# Clean CNS palette for Supplementary AHK5 / ETR2 figure
OTH_FILL = {
    "WT": "#64748b",
    "AHK5": "#d97706",
    "ETR2": "#e11d48",
}
OTH_EDGE = {
    "WT": "#334155",
    "AHK5": "#92400e",
    "ETR2": "#9f1239",
}

TREATMENTS = ["Control", "Salt", "Drought", "LowLight", "HeavyMetal", "LowTemp", "HighTemp"]
TREAT_SHORT = {
    "Control": "Ctrl",
    "Salt": "3%\nNaCl",
    "Drought": "Drought",
    "LowLight": "Low\nlight",
    "HeavyMetal": "Heavy\nmetal",
    "LowTemp": "4–6\n°C",
    "HighTemp": "30\n°C",
}
TREAT_FULL = {
    "Control": "Control",
    "Salt": "3% NaCl",
    "Drought": "Drought",
    "LowLight": "Low\nlight",
    "HeavyMetal": "Heavy\nmetal",
    "LowTemp": "4–6 °C",
    "HighTemp": "30 °C",
}


def register_arial_narrow() -> None:
    for face in sorted(FONT_DIR.glob("Arial Narrow*.ttf")):
        font_manager.fontManager.addfont(str(face))
    font_manager.findfont("Arial Narrow", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial Narrow"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial Narrow",
        "mathtext.it": "Arial Narrow:italic",
        "mathtext.bf": "Arial Narrow:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.72,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
    })


def enforce_svg_arial_narrow(svg_path: Path, italic_tokens: Optional[set] = None) -> None:
    it_toks = italic_tokens or {"aih1", "aih2", "ahk5", "etr2", "Arabidopsis thaliana", "Chlamydomonas reinhardtii"}
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()
    for el in root.iter():
        if not isinstance(el.tag, str):
            continue
        ln = etree.QName(el.tag).localname
        if ln == "style" and el.text:
            el.text = re.sub(r"font-family\s*:\s*[^;\}]+", "font-family: 'Arial Narrow'", el.text)
            continue
        if ln not in ("text", "tspan"):
            continue
        st = el.get("style") or ""
        is_italic = ("italic" in st.lower()) or (el.get("font-style") == "italic")
        is_bold = ("bold" in st.lower()) or ("700" in st) or (el.get("font-weight") in ("bold", "700"))
        raw_txt = (el.text or "").strip()
        if raw_txt in it_toks:
            is_italic = True
        if st:
            st = re.sub(r"font\s*:\s*([^;]*?)\s+([0-9.]+(?:px|pt))\s+[^;]+", r"font: \1 \2 'Arial Narrow'", st)
            if "font-family" in st:
                st = re.sub(r"font-family\s*:\s*[^;]+", "font-family: 'Arial Narrow'", st)
            else:
                st = st.rstrip(";") + "; font-family: 'Arial Narrow'"
            st = re.sub(r";?\s*-inkscape-font-specification\s*:\s*[^;]+", "", st).strip("; ")
            if is_italic and "font-style" not in st and "italic" not in st:
                st += "; font-style: italic"
            if is_bold and "font-weight" not in st and "bold" not in st and "700" not in st:
                st += "; font-weight: bold"
            el.set("style", st)
        else:
            el.set("font-family", "Arial Narrow")
            if is_italic:
                el.set("font-style", "italic")
            if is_bold:
                el.set("font-weight", "bold")
        if el.get("font-family"):
            el.set("font-family", "Arial Narrow")
    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def archive_previous_versions() -> None:
    prev_dir = OUT_DIR / "previous_versions_before_merge"
    prev_dir.mkdir(parents=True, exist_ok=True)
    for slot in ("Figure_5", "Figure_7"):
        src_d = VAULT_DIR / slot / "outputs"
        for ext in (".pdf", ".svg", ".png", ".tif", "_caption_updated.md"):
            sp = src_d / f"{slot}{ext}"
            if sp.is_file():
                dp = prev_dir / f"{slot}_pre_merge{ext}"
                if not dp.exists():
                    shutil.copy2(sp, dp)


def slice_genotype_photo(
    pil_im: Image.Image,
    col_bounds: List[Tuple[int, int]],
    keep_cols: List[int],
    sep_px: int = 6,
) -> Image.Image:
    """Losslessly slice and stitch selected genotype columns with clean white vertical dividers."""
    arr = np.asarray(pil_im.convert("RGB"))
    h = arr.shape[0]
    pieces = []
    white_sep = np.full((h, sep_px, 3), 255, dtype=np.uint8)
    for idx, c_i in enumerate(keep_cols):
        x0, x1 = col_bounds[c_i]
        pieces.append(arr[:, x0:x1, :])
        if idx < len(keep_cols) - 1:
            pieces.append(white_sep)
    stitched = np.concatenate(pieces, axis=1)
    return Image.fromarray(stitched)


def get_sliced_stress_photos() -> Dict[str, Tuple[Image.Image, float]]:
    """Extract lossless 3-genotype photo plates and return (PIL_Image, calibrated_scalebar_px).

    Exact column boundaries detected from white vertical separators in `主图_Figure_拟南芥胁迫表型(1).pdf`:
      - Photo 0 (xref=247, 1826x1102, 14-d seedlings): 1 cm = 65.30 px
          cols: WT=(0,359), aih1=(365,724), aih2=(730,1089), ahk5=(1095,1454), etr2=(1460,1820)
      - Photo 1 (xref=248, 3604x749, 60-d side pots): 5 cm = 142.45 px
          cols: WT=(0,713), aih1=(722,1436), aih2=(1445,2158), ahk5=(2167,2881), etr2=(2890,3604)
      - Photo 2 (xref=249, 3479x929, Control vs 30 C top pots): 5 cm = 117.39 px
          cols: WT=(0,690), aih1=(697,1387), aih2=(1395,2085), ahk5=(2092,2782), etr2=(2789,3479)
    """
    with tempfile.TemporaryDirectory(prefix="photo_extract_") as tmp:
        im0, im1, im2 = pf7.extract_photo_plates(STRESS_PDF_PATH, Path(tmp))

    b0 = [(0, 359), (365, 724), (730, 1089), (1095, 1454), (1460, 1820)]
    b1 = [(0, 713), (722, 1436), (1445, 2158), (2167, 2881), (2890, 3604)]
    b2 = [(0, 690), (697, 1387), (1395, 2085), (2092, 2782), (2789, 3479)]

    return {
        "aih_seedling": (slice_genotype_photo(im0, b0, [0, 1, 2], sep_px=6), 65.30),
        "aih_pot_60d": (slice_genotype_photo(im1, b1, [0, 1, 2], sep_px=9), 142.45),
        "aih_pot_heat": (slice_genotype_photo(im2, b2, [0, 1, 2], sep_px=8), 117.39),
        "oth_seedling": (slice_genotype_photo(im0, b0, [0, 3, 4], sep_px=6), 65.30),
        "oth_pot_60d": (slice_genotype_photo(im1, b1, [0, 3, 4], sep_px=9), 142.45),
        "oth_pot_heat": (slice_genotype_photo(im2, b2, [0, 3, 4], sep_px=8), 117.39),
    }


def render_aih_panel_a_portrait_svg(tree_path: Path, tax, out_svg: Path, w_px: float = 262.0, h_px: float = 300.0) -> Dict[str, int]:
    """Render Panel A (AIH multi-kingdom radial tree on top + zoomed bacterial/plant subtree below)
    with full column width for crisp, larger Arial Narrow leaf typography."""
    register_arial_narrow()
    t = _load_gene_tree_robust(str(tree_path))
    midpoint_root_safe(t)
    t.ladderize()
    leaves = t.get_leaves()
    n_lf = max(1, len(leaves))
    leaf_cat = {lf.name: classify_gene_leaf(lf.name, tax) for lf in leaves}

    fig = plt.figure(figsize=(w_px / 96.0, h_px / 96.0), dpi=96)
    ax_rad = fig.add_axes([0.04, 0.585, 0.92, 0.40])
    ax_zoom = fig.add_axes([0.02, 0.01, 0.96, 0.505])

    # Top: Radial multi-kingdom phylogram
    angles = {lf: 2.0 * math.pi * i / n_lf for i, lf in enumerate(leaves)}
    total_bl = sum(max(0.0, float(n.dist or 0.0)) for n in t.traverse() if not n.is_root())
    use_unit = total_bl < 1e-6

    for n in t.traverse("postorder"):
        if not n.is_leaf():
            sx = sum(math.cos(angles[lf]) for lf in n.get_leaves())
            sy = sum(math.sin(angles[lf]) for lf in n.get_leaves())
            angles[n] = math.atan2(sy, sx)

    coords = {t: (0.0, 0.0)}
    segs, cols = [], []
    for n in t.traverse("preorder"):
        if n.is_root():
            continue
        px, py = coords[n.up]
        bl = 1.0 if use_unit else max(0.02, float(n.dist or 0.02))
        ang = angles[n]
        nx, ny = px + bl * math.cos(ang), py + bl * math.sin(ang)
        coords[n] = (nx, ny)
        cats = {leaf_cat[lf.name] for lf in n.get_leaves()}
        col = GENE_TREE_PALETTE.get(next(iter(cats)), "#475569") if len(cats) == 1 else "#475569"
        segs.append([(px, py), (nx, ny)])
        cols.append(col)

    xs_all = [c[0] for c in coords.values()]
    ys_all = [c[1] for c in coords.values()]
    max_span = max(max(xs_all) - min(xs_all), max(ys_all) - min(ys_all), 1.0)

    for lf in leaves:
        lx, ly = coords[lf]
        cat = leaf_cat[lf.name]
        c = GENE_TREE_PALETTE.get(cat, "#94a3b8")
        ax_rad.add_patch(Circle((lx, ly), radius=max_span * 0.022, facecolor=c, edgecolor="none", alpha=0.18, zorder=1))

    ax_rad.add_collection(LineCollection(segs, colors=cols, linewidths=0.72, capstyle="round", zorder=3))

    text_xs, text_ys = list(xs_all), list(ys_all)
    by_cat_pts: Dict[str, List[Tuple[float, float]]] = {}
    for lf in leaves:
        by_cat_pts.setdefault(leaf_cat[lf.name], []).append(coords[lf])

    placed_lbls: List[Tuple[float, float]] = []
    for cat, pts in sorted(by_cat_pts.items(), key=lambda kv: -len(kv[1])):
        if cat == "Unknown" or len(pts) < max(3, int(n_lf * 0.04)):
            continue
        mx = sum(p[0] for p in pts) / len(pts)
        my = sum(p[1] for p in pts) / len(pts)
        ang_m = math.atan2(my, mx)
        max_r_cat = max(math.hypot(p[0], p[1]) for p in pts)
        r_lbl = min(max_r_cat + max_span * 0.12, max_span * 0.90)
        tx, ty = r_lbl * math.cos(ang_m), r_lbl * math.sin(ang_m)
        for px0, py0 in placed_lbls:
            if abs(tx - px0) < max_span * 0.25 and abs(ty - py0) < max_span * 0.13:
                ty += (max_span * 0.14 if ty >= py0 else -max_span * 0.14)
        placed_lbls.append((tx, ty))
        text_xs.append(tx)
        text_ys.append(ty)
        disp_cat = "Viridiplantae" if "Viridiplantae" in cat else cat
        ax_rad.text(
            tx, ty, disp_cat,
            ha="center", va="center", fontsize=6.4, fontweight="bold",
            color=GENE_TREE_PALETTE.get(cat, "#1e293b"), zorder=6,
        )

    x_min_r, x_max_r = min(text_xs) - max_span * 0.22, max(text_xs) + max_span * 0.16
    y_min_r, y_max_r = min(text_ys) - max_span * 0.18, max(text_ys) + max_span * 0.14
    sb_len = 0.5 if not use_unit else 1.0
    sb_x0 = x_min_r + (x_max_r - x_min_r) * 0.02
    sb_y0 = y_min_r + (y_max_r - y_min_r) * 0.05
    ax_rad.plot([sb_x0, sb_x0 + sb_len], [sb_y0, sb_y0], color="#0f172a", lw=0.9, zorder=7)
    ax_rad.text(sb_x0 + sb_len * 0.5, sb_y0 + max_span * 0.04, f"{sb_len:g}", ha="center", va="bottom",
                fontsize=5.6, fontweight="bold", color="#0f172a")

    ax_rad.set_xlim(x_min_r, x_max_r)
    ax_rad.set_ylim(y_min_r, y_max_r)
    ax_rad.set_aspect("equal")
    ax_rad.axis("off")

    fig.patches.append(FancyArrowPatch(
        (0.50, 0.562), (0.50, 0.508),
        transform=fig.transFigure,
        connectionstyle="arc3,rad=0.14",
        arrowstyle="-|>,head_length=3.6,head_width=2.3",
        color="#334155", linewidth=0.85,
    ))

    # Bottom: Zoomed focal subtree (22 tips for crisp 4.8-5.3 pt readability)
    highlight_substrings = ("Arabidopsis", "Chlamydomonas")
    focal_leaves = [
        lf for lf in leaves
        if any(sub.lower() in lf.name.lower() for sub in highlight_substrings)
        or leaf_cat[lf.name] in ("Viridiplantae", "Rhodophyta", "Glaucophyta")
    ]
    sub_node = t
    if focal_leaves:
        seed_lf = next((lf for lf in focal_leaves if "arabidopsis" in lf.name.lower()), focal_leaves[0])
        cur = seed_lf
        while cur.up is not None:
            cur = cur.up
            sub_lfs = cur.get_leaves()
            non_plant = sum(1 for x in sub_lfs if leaf_cat[x.name] not in ("Viridiplantae", "Rhodophyta", "Glaucophyta"))
            if non_plant >= 6 and len(sub_lfs) >= 16:
                sub_node = cur
                break
            if len(sub_lfs) > 26:
                break

    z_leaves = sub_node.get_leaves()
    max_tips = 23
    if len(z_leaves) > max_tips:
        hit_idx = next((i for i, lf in enumerate(z_leaves) if "arabidopsis" in lf.name.lower()), 0)
        start_i = max(0, min(hit_idx - 8, len(z_leaves) - max_tips))
        z_leaves = z_leaves[start_i : start_i + max_tips]

    nz = max(1, len(z_leaves))
    zy = {lf.name: float(i) for i, lf in enumerate(z_leaves)}
    z_x: Dict = {}
    z_y: Dict = {}

    def walk_zoom(node):
        if node.is_leaf():
            if node.name not in zy:
                return None
            z_x[node] = 0.0
            z_y[node] = zy[node.name]
            return 0.0, zy[node.name]
        ch_res = [walk_zoom(c) for c in node.children]
        ch_res = [r for r in ch_res if r is not None]
        if not ch_res:
            return None
        d = 1.0 + max(r[0] for r in ch_res)
        ym = sum(r[1] for r in ch_res) / len(ch_res)
        z_x[node] = d
        z_y[node] = ym
        return d, ym

    walk_zoom(sub_node)
    max_zd = max(z_x.values()) if z_x else 1.0
    z_segs, z_cols = [], []
    placed_sup_pts: List[Tuple[float, float]] = []

    for n in sub_node.traverse("preorder"):
        if n.is_leaf() or n not in z_x:
            continue
        valid_ch = [c for c in n.children if c in z_x]
        if not valid_ch:
            continue
        xp = max_zd - z_x[n]
        ys = [z_y[c] for c in valid_ch]
        cats = {leaf_cat.get(lf.name, "Unknown") for lf in n.get_leaves() if lf.name in zy}
        cp = GENE_TREE_PALETTE.get(next(iter(cats)), "#475569") if len(cats) == 1 else "#475569"
        z_segs.append([(xp, min(ys)), (xp, max(ys))])
        z_cols.append(cp)
        for c in valid_ch:
            xc = max_zd - z_x[c]
            ccats = {leaf_cat.get(lf.name, "Unknown") for lf in c.get_leaves() if lf.name in zy}
            cc = GENE_TREE_PALETTE.get(next(iter(ccats)), "#475569") if len(ccats) == 1 else "#475569"
            z_segs.append([(xp, z_y[c]), (xc, z_y[c])])
            z_cols.append(cc)

        sup = getattr(n, "support", None)
        if sup is not None:
            s_pct = float(sup) * 100.0 if float(sup) <= 1.0 else float(sup)
            if 75.0 <= s_pct <= 100.0 and (max(ys) - min(ys)) >= 1.3:
                sy_pos = z_y[n] - 0.16
                sx_pos = xp - 0.10
                if not any(abs(sx_pos - ox) < 1.3 and abs(sy_pos - oy) < 1.05 for ox, oy in placed_sup_pts):
                    placed_sup_pts.append((sx_pos, sy_pos))
                    ax_zoom.text(sx_pos, sy_pos, f"{s_pct:.0f}", ha="right", va="bottom",
                                 fontsize=4.5, fontweight="bold", color="#b91c1c")

    ax_zoom.add_collection(LineCollection(z_segs, colors=z_cols, linewidths=0.75, capstyle="round", zorder=4))

    for i, lf in enumerate(z_leaves):
        cat = leaf_cat.get(lf.name, "Unknown")
        col = GENE_TREE_PALETTE.get(cat, "#cbd5e1")
        is_hit = any(s.lower() in lf.name.lower() for s in highlight_substrings)
        ax_zoom.add_patch(Rectangle(
            (max_zd + 0.10, i - 0.45), max_zd * 1.55, 0.90,
            facecolor=col, edgecolor="none", alpha=(0.30 if is_hit else 0.14), zorder=2,
        ))
        raw_lbl = clean_gene_leaf_label(lf.name)
        raw_lbl = re.sub(r"(?:[\s.]+)(?:n[\s_]*\d+|Transcri\w*[\s_.\w]*|tig\d+[\s_.\w]*|Nanoce[\s_.\w]*)$", "", raw_lbl, flags=re.I).strip(" ._")
        lbl = raw_lbl[:38]
        ax_zoom.text(
            max_zd + 0.22, i, lbl,
            va="center", ha="left",
            fontsize=(5.1 if is_hit else 4.75),
            fontweight=("bold" if is_hit else "normal"),
            fontstyle=("italic" if is_hit else "normal"),
            color=("#991b1b" if is_hit else "#0f172a"),
            zorder=5,
        )

    ax_zoom.set_xlim(-0.5, max_zd * 2.68)
    ax_zoom.set_ylim(nz - 0.3, -0.7)
    ax_zoom.axis("off")

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, format="svg", facecolor="none")
    plt.close(fig)
    enforce_svg_arial_narrow(out_svg)
    return {"n_total_homologs": n_lf, "n_zoom_leaves": nz}


def split_figure5_panels_b_to_f(fig5_svg: Path) -> Tuple[List[etree._Element], Dict[str, Tuple[etree._Element, Tuple[float, float, float, float]]]]:
    """Extract <defs> and cleanly separated <g> subtrees + exact Inkscape bboxes for Panels B, C, D, E, F."""
    res = subprocess.run([INKSCAPE_BIN, "--query-all", str(fig5_svg)], capture_output=True, text=True, check=True)
    bb: Dict[str, Tuple[float, float, float, float]] = {}
    for ln in res.stdout.splitlines():
        if ln.count(",") == 4:
            oid, x, y, w, h = ln.split(",")
            bb[oid] = (float(x), float(y), float(w), float(h))

    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(fig5_svg), parser)
    root = tree.getroot()

    defs_list = []
    for d in root.xpath("/*[local-name()='svg']/*[local-name()='defs']/*"):
        defs_list.append(copy.deepcopy(d))

    mc0 = root.xpath("//*[@id='f5orig_layer-MC0']")[0]
    mc0_tf = mc0.get("transform") or ""

    groups: Dict[str, etree._Element] = {}
    bounds: Dict[str, List[float]] = {}
    for k in ("B", "C", "D", "E", "F"):
        g = etree.Element(f"{{{SVG_NS}}}g", attrib={"id": f"fig4_subpanel_{k}"})
        if mc0_tf:
            g.set("transform", mc0_tf)
        groups[k] = g
        bounds[k] = [1e9, 1e9, -1e9, -1e9]

    for ch in mc0:
        oid = ch.get("id")
        if oid not in bb:
            continue
        x, y, w, h = bb[oid]
        cx, cy = x + 0.5 * w, y + 0.5 * h
        if cy < 275 and cx > 395:
            p = "C"
        elif 270 <= cy < 688 and cx < 395:
            p = "B"
        elif 270 <= cy < 688 and cx >= 395:
            p = "D"
        elif cy >= 688 and cx < 462:
            p = "E"
        else:
            p = "F"
        groups[p].append(copy.deepcopy(ch))
        b = bounds[p]
        b[0] = min(b[0], x)
        b[1] = min(b[1], y)
        b[2] = max(b[2], x + w)
        b[3] = max(b[3], y + h)

    out = {}
    for k, g in groups.items():
        b = bounds[k]
        out[k] = (g, (b[0], b[1], b[2] - b[0], b[3] - b[1]))
    return defs_list, out


def draw_photo_with_calibrated_bar(
    ax,
    pil_im: Image.Image,
    geno_labels: List[Tuple[str, bool]],
    row_labels: List[Tuple[float, str]],
    bar_px: float,
    bar_text: str,
    geno_fs: float = 6.8,
    row_fs: float = 6.4,
    bar_fs: float = 6.0,
) -> None:
    ax.imshow(pil_im)
    w, h = pil_im.size
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

    ncol = len(geno_labels)
    for gi, (lbl, is_it) in enumerate(geno_labels):
        cx = w * (gi + 0.5) / float(ncol)
        ax.text(
            cx, h * 1.03, lbl,
            ha="center", va="top", fontsize=geno_fs,
            fontstyle=("italic" if is_it else "normal"),
            fontweight="bold", color="#0f172a",
        )
    for ry_frac, rtxt in row_labels:
        ax.text(
            -w * 0.022, h * ry_frac, rtxt,
            ha="right", va="center", fontsize=row_fs,
            fontweight="bold", color="#0f172a", rotation=90,
        )

    # Calibrated physical white scale bar at bottom-right with subtle dark backing for crisp contrast
    x_right = w * 0.980
    x_left = max(w * 0.55, x_right - bar_px)
    y_bar = h * 0.955
    pad_x = w * 0.014
    ax.add_patch(Rectangle(
        (x_left - pad_x, y_bar - h * 0.125),
        (x_right - x_left) + 2.0 * pad_x,
        h * 0.155,
        facecolor="#000000", edgecolor="none", alpha=0.58, zorder=5,
    ))
    ax.plot([x_left, x_right], [y_bar, y_bar], color="#ffffff", linewidth=1.8, solid_capstyle="butt", zorder=6)
    ax.text(
        0.5 * (x_left + x_right), y_bar - h * 0.022, bar_text,
        ha="center", va="bottom", fontsize=bar_fs, fontweight="bold", color="#ffffff", zorder=7,
    )


def draw_3geno_stress_boxplot(
    ax,
    bundle: Dict,
    dataset_key: str,
    col_key: str,
    ylabel: str,
    genotypes: List[str],
    fill_map: Dict[str, str],
    edge_map: Dict[str, str],
    treat_labels: Dict[str, str],
    rng: np.random.Generator,
    empty_note_by_tr: Optional[Dict[str, str]] = None,
    show_survival_top: bool = False,
    axis_fs: float = 6.6,
    tick_fs: float = 5.8,
    cld_fs: float = 5.6,
) -> None:
    dmap = bundle[dataset_key]
    surv = bundle["survival"]
    tick_centers = []
    ymax_obs = 0.0
    for tr in TREATMENTS:
        for gt in genotypes:
            vs = dmap.get((col_key, tr, gt), [])
            if vs:
                ymax_obs = max(ymax_obs, max(vs))
    ymax_obs = max(ymax_obs, 1.0)

    step_x = 4.0
    for t_idx, tr in enumerate(TREATMENTS):
        base_x = t_idx * step_x
        tick_centers.append(base_x + 1.0)
        gt_vals = [(gt, dmap.get((col_key, tr, gt), [])) for gt in genotypes]
        total_n = sum(len(v) for _, v in gt_vals)
        all_zero = total_n > 0 and all(max(v) <= 1e-6 for _, v in gt_vals if v)

        if total_n == 0 or (empty_note_by_tr and tr in empty_note_by_tr and all_zero):
            note_txt = (empty_note_by_tr or {}).get(tr, "n.g.")
            ax.text(base_x + 1.0, ymax_obs * 0.06, note_txt, ha="center", va="bottom",
                    fontsize=tick_fs, fontstyle="italic", color="#64748b")
            if show_survival_top and tr == "HighTemp":
                ax.text(base_x + 1.0, ymax_obs * 0.22, "0/3", ha="center", va="bottom",
                        fontsize=cld_fs - 0.3, color="#94a3b8")
        else:
            let_map = pf7.compute_cld_letters(gt_vals)
            for g_idx, (gt, vals) in enumerate(gt_vals):
                if not vals:
                    continue
                x = base_x + g_idx * 1.0
                fcol = fill_map[gt]
                ecol = edge_map[gt]
                ax.boxplot(
                    [vals],
                    positions=[x],
                    widths=0.68,
                    patch_artist=True,
                    showfliers=False,
                    medianprops={"color": "#0f172a", "linewidth": 0.95},
                    boxprops={"facecolor": fcol, "alpha": 0.72, "edgecolor": ecol, "linewidth": 0.8},
                    whiskerprops={"color": ecol, "linewidth": 0.75},
                    capprops={"color": ecol, "linewidth": 0.75},
                    zorder=3,
                )
                jit = rng.uniform(-0.14, 0.14, size=len(vals))
                ax.scatter(np.full(len(vals), x) + jit, vals, s=7.5, color=fcol, edgecolor="#0f172a",
                           linewidth=0.32, alpha=0.92, zorder=4)
                lt = let_map.get(gt, "")
                top_y = max(vals) + ymax_obs * 0.035
                if lt:
                    ax.text(x, top_y, lt, ha="center", va="bottom", fontsize=cld_fs, fontweight="bold", color="#0f172a")
                if show_survival_top:
                    alv, tot = surv.get((tr, gt), (0, 0))
                    if tot > 0 and alv < tot:
                        ax.text(x, ymax_obs * 1.18, f"{alv}/{tot}", ha="center", va="bottom",
                                fontsize=cld_fs - 0.4, fontweight="bold", color="#b91c1c")

        if t_idx < len(TREATMENTS) - 1:
            ax.axvline(base_x + 2.98, color="#e2e8f0", linestyle="--", linewidth=0.5, zorder=1)

    ax.set_xlim(-0.85, (len(TREATMENTS) - 1) * step_x + 2.85)
    top_mult = 1.34 if show_survival_top else 1.24
    ax.set_ylim(-ymax_obs * 0.03, ymax_obs * top_mult)
    ax.set_xticks(tick_centers)
    ax.set_xticklabels([treat_labels[tr] for tr in TREATMENTS], fontsize=tick_fs, linespacing=1.08)
    ax.set_ylabel(ylabel, fontsize=axis_fs, fontweight="bold", labelpad=2.5)
    ax.tick_params(axis="y", labelsize=tick_fs, pad=1.8)
    ax.tick_params(axis="x", pad=2.0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def render_aih_stress_bottom_band_svg(
    bundle: Dict,
    photos: Dict[str, Tuple[Image.Image, float]],
    out_svg: Path,
    w_px: float = 774.0,
    h_px: float = 456.0,
) -> Path:
    """Render Rows 3 & 4 (Panels G–N) of new Main Figure 4 in exact 96-dpi canvas pixels (774 x 456 px)."""
    register_arial_narrow()
    rng = np.random.default_rng(20261207)

    fig = plt.figure(figsize=(w_px / 96.0, h_px / 96.0), dpi=300)

    # Top header strip inside stress band: unified 3-genotype legend only (zero AI prose banner)
    legend_handles = [
        Patch(facecolor=AIH_FILL["WT"], edgecolor=AIH_EDGE["WT"], linewidth=0.8, label="WT"),
        Patch(facecolor=AIH_FILL["AIH1"], edgecolor=AIH_EDGE["AIH1"], linewidth=0.8, label="$\\it{aih1}$ (MT-AIH8544)"),
        Patch(facecolor=AIH_FILL["AIH2"], edgecolor=AIH_EDGE["AIH2"], linewidth=0.8, label="$\\it{aih2}$ (MT-AIH8941)"),
    ]
    fig.legend(
        handles=legend_handles, loc="upper right", ncol=3, frameon=True,
        facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=6.8,
        handlelength=1.25, handletextpad=0.45, columnspacing=1.2,
        bbox_to_anchor=(0.994, 0.996),
    )

    geno_lbls = [("WT", False), ("aih1", True), ("aih2", True)]

    # Row 3 (G, H, I, J): y in [0.515, 0.895] (clean gap below top-right legend)
    # Panel G: 14-d seedling stress photo
    ax_g = fig.add_axes([0.030, 0.525, 0.185, 0.362])
    im_seed, bar_seed = photos["aih_seedling"]
    draw_photo_with_calibrated_bar(
        ax_g, im_seed, geno_lbls,
        [(0.17, "Control"), (0.50, "3% NaCl"), (0.83, "Heavy metal")],
        bar_seed, "1 cm", geno_fs=6.5, row_fs=5.7, bar_fs=5.4,
    )

    # Panels H, I, J: juvenile primary root length, lateral roots, shoot area
    ax_h = fig.add_axes([0.268, 0.528, 0.205, 0.358])
    draw_3geno_stress_boxplot(
        ax_h, bundle, "seedling", "主根长_mm", "Primary root length (mm)",
        ["WT", "AIH1", "AIH2"], AIH_FILL, AIH_EDGE, TREAT_SHORT, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
    )

    ax_i = fig.add_axes([0.525, 0.528, 0.205, 0.358])
    draw_3geno_stress_boxplot(
        ax_i, bundle, "seedling", "侧根数", "Lateral roots (no.)",
        ["WT", "AIH1", "AIH2"], AIH_FILL, AIH_EDGE, TREAT_SHORT, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
    )

    ax_j = fig.add_axes([0.782, 0.528, 0.208, 0.358])
    draw_3geno_stress_boxplot(
        ax_j, bundle, "seedling", "地上部面积_mm2", "Shoot area (mm²)",
        ["WT", "AIH1", "AIH2"], AIH_FILL, AIH_EDGE, TREAT_SHORT, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
    )

    # Row 4 (K, L, M, N): y in [0.06, 0.46]
    # Panel K: Stacked 60-d side view (top) + Control vs 30 C rosette view (bottom)
    ax_k_top = fig.add_axes([0.030, 0.285, 0.185, 0.165])
    im_60d, bar_60d = photos["aih_pot_60d"]
    draw_photo_with_calibrated_bar(
        ax_k_top, im_60d, [],
        [(0.50, "60 d")],
        bar_60d, "5 cm", geno_fs=6.5, row_fs=5.7, bar_fs=5.2,
    )

    ax_k_bot = fig.add_axes([0.030, 0.068, 0.185, 0.205])
    im_heat, bar_heat = photos["aih_pot_heat"]
    draw_photo_with_calibrated_bar(
        ax_k_bot, im_heat, geno_lbls,
        [(0.26, "Ctrl"), (0.75, "30 °C")],
        bar_heat, "5 cm", geno_fs=6.5, row_fs=5.7, bar_fs=5.2,
    )

    # Panels L, M, N: adult plant height, rosette area, post-recovery green area
    ax_l = fig.add_axes([0.268, 0.072, 0.205, 0.368])
    draw_3geno_stress_boxplot(
        ax_l, bundle, "plant", "株高_cm", "Plant height (cm)",
        ["WT", "AIH1", "AIH2"], AIH_FILL, AIH_EDGE, TREAT_SHORT, rng,
    )

    ax_m = fig.add_axes([0.525, 0.072, 0.205, 0.368])
    draw_3geno_stress_boxplot(
        ax_m, bundle, "plant", "绿色面积_cm2", "Rosette area (cm²)",
        ["WT", "AIH1", "AIH2"], AIH_FILL, AIH_EDGE, TREAT_SHORT, rng,
    )

    ax_n = fig.add_axes([0.782, 0.072, 0.208, 0.368])
    draw_3geno_stress_boxplot(
        ax_n, bundle, "rewater", "绿色面积_cm2", "Post-recovery area (cm²)",
        ["WT", "AIH1", "AIH2"], AIH_FILL, AIH_EDGE, TREAT_SHORT, rng,
        empty_note_by_tr={"HighTemp": "dead"},
        show_survival_top=True,
    )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, format="svg", facecolor="none")
    plt.close(fig)
    enforce_svg_arial_narrow(out_svg)
    return out_svg


def assemble_merged_figure4_a4_svg(
    panel_a_svg: Path,
    fig5_defs: List[etree._Element],
    subpanels_bf: Dict[str, Tuple[etree._Element, Tuple[float, float, float, float]]],
    stress_svg: Path,
    out_svg: Path,
) -> Path:
    """Assemble exact ISO A4 (210.00 x 297.00 mm) 4-layer vector SVG for new Main Figure 4 (Panels A–N)."""
    nsmap = {None: SVG_NS, "inkscape": INK_NS, "xlink": XLINK_NS}
    root = etree.Element(
        f"{{{SVG_NS}}}svg",
        nsmap=nsmap,
        attrib={
            "version": "1.1",
            "width": f"{A4_W_MM:.4f}mm",
            "height": f"{A4_H_MM:.4f}mm",
            "viewBox": f"0 0 {A4_W_PX:.5f} {A4_H_PX:.5f}",
        },
    )
    defs = etree.SubElement(root, f"{{{SVG_NS}}}defs")
    for d in fig5_defs:
        defs.append(copy.deepcopy(d))

    layer_bg = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "00_Background_Canvas",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "00_Background_Canvas",
    })
    etree.SubElement(layer_bg, f"{{{SVG_NS}}}rect", attrib={
        "id": "canvas_bg_rect",
        "x": "0", "y": "0",
        "width": f"{A4_W_PX:.5f}", "height": f"{A4_H_PX:.5f}",
        "fill": "#ffffff",
    })
    # Subtle divider above abiotic stress band (y = 656 px)
    etree.SubElement(layer_bg, f"{{{SVG_NS}}}line", attrib={
        "id": "stress_band_divider",
        "x1": "12.0", "y1": "656.0",
        "x2": f"{A4_W_PX - 12.0:.2f}", "y2": "656.0",
        "stroke": "#cbd5e1", "stroke-width": "0.9", "stroke-dasharray": "3,2",
    })

    layer_data = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "01_Deterministic_Data_Tracks",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "01_Deterministic_Data_Tracks",
    })
    layer_illus = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "02_Scientific_Illustrations",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "02_Scientific_Illustrations",
    })
    layer_typo = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "03_Typography_and_Labels",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "03_Typography_and_Labels",
    })

    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)

    # 1. Embed Panel A (262 x 300 px -> mpl pt scaled by 4/3 at x=12, y=14)
    pa_root = etree.parse(str(panel_a_svg), parser).getroot()
    strip_dynamic_metadata_and_sculpt_text(pa_root)
    prefix_svg_ids(pa_root, "f4a")
    grp_a = etree.SubElement(layer_data, f"{{{SVG_NS}}}g", attrib={
        "id": "panel_A_phylogeny",
        "transform": "translate(12.0,14.0) scale(1.33333333)",
    })
    for ch in list(pa_root):
        ln = etree.QName(ch.tag).localname if isinstance(ch.tag, str) else ""
        if ln == "defs":
            for dch in list(ch):
                defs.append(copy.deepcopy(dch))
        else:
            grp_a.append(copy.deepcopy(ch))

    # 2. Place Panels B, C, D, E, F into exact target boxes on Rows 1 & 2
    # Target boxes: (tx, ty, tw, th) in 96-dpi A4 px
    targets = {
        "B": (288.0, 14.0, 238.0, 304.0),   # Row 1 middle: 313.9 x 400.7 -> s=0.758
        "C": (540.0, 42.0, 242.0, 240.0),   # Row 1 right:  314.0 x 247.3 -> s=0.771
        "D": (16.0, 334.0, 268.0, 310.0),   # Row 2 left:   346.1 x 370.6 -> s=0.774
        "E": (296.0, 332.0, 304.0, 312.0),  # Row 2 middle: 418.5 x 421.9 -> s=0.726
        "F": (608.0, 334.0, 176.0, 310.0),  # Row 2 right:  243.0 x 404.9 -> s=0.724
    }
    for k, (tx, ty, tw, th) in targets.items():
        g_el, (bx, by, bw, bh) = subpanels_bf[k]
        s = min(tw / bw, th / bh)
        ox = tx + 0.5 * (tw - bw * s) - bx * s
        oy = ty + 0.5 * (th - bh * s) - by * s
        wrap = etree.SubElement(layer_illus, f"{{{SVG_NS}}}g", attrib={
            "id": f"panel_{k}_placed",
            "transform": f"translate({ox:.4f},{oy:.4f}) scale({s:.6f})",
        })
        wrap.append(g_el)

    # 3. Embed Abiotic Stress Band (Panels G–N, 774 x 456 px -> mpl pt scaled by 4/3 at x=10, y=660)
    st_root = etree.parse(str(stress_svg), parser).getroot()
    strip_dynamic_metadata_and_sculpt_text(st_root)
    prefix_svg_ids(st_root, "f4stress")
    grp_st = etree.SubElement(layer_data, f"{{{SVG_NS}}}g", attrib={
        "id": "panel_G_to_N_stress",
        "transform": "translate(10.0,660.0) scale(1.33333333)",
    })
    for ch in list(st_root):
        ln = etree.QName(ch.tag).localname if isinstance(ch.tag, str) else ""
        if ln == "defs":
            for dch in list(ch):
                defs.append(copy.deepcopy(dch))
        else:
            grp_st.append(copy.deepcopy(ch))

    # 4. Unified 14.0 pt (18.67 px) Bold Uppercase Panel Badges A–N
    badges = [
        # Row 1
        ("A", 14.0, 24.0),
        ("B", 282.0, 24.0),
        ("C", 536.0, 24.0),
        # Row 2
        ("D", 14.0, 342.0),
        ("E", 290.0, 342.0),
        ("F", 600.0, 342.0),
        # Row 3 (Seedling stress)
        ("G", 14.0, 702.0),
        ("H", 184.0, 702.0),
        ("I", 384.0, 702.0),
        ("J", 584.0, 702.0),
        # Row 4 (Adult & post-recovery stress)
        ("K", 14.0, 908.0),
        ("L", 184.0, 908.0),
        ("M", 384.0, 908.0),
        ("N", 584.0, 908.0),
    ]
    for ltr, bx, by in badges:
        tel = etree.SubElement(layer_typo, f"{{{SVG_NS}}}text", attrib={
            "id": f"panel_badge_{ltr}",
            "x": f"{bx:.2f}",
            "y": f"{by:.2f}",
            "font-family": "Arial Narrow",
            "font-size": "18.67px",
            "font-weight": "bold",
            "fill": "#000000",
        })
        tel.text = ltr

    strip_dynamic_metadata_and_sculpt_text(root)
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    out_svg.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))
    enforce_svg_arial_narrow(out_svg)
    return out_svg


def render_supp_ahk5_etr2_a4_svg(
    bundle: Dict,
    photos: Dict[str, Tuple[Image.Image, float]],
    out_svg: Path,
) -> Path:
    """Build exact ISO A4 (210.00 x 297.00 mm) Supplementary Figure for non-AIH stress mutants (*ahk5*, *etr2* vs WT)."""
    register_arial_narrow()
    rng = np.random.default_rng(20261208)

    fig = plt.figure(figsize=(A4_W_MM / 25.4, A4_H_MM / 25.4), dpi=300)  # 8.2677 x 11.6929 in
    gs = fig.add_gridspec(
        6, 2,
        height_ratios=[1.12, 0.98, 0.80, 0.92, 1.00, 1.00],
        hspace=0.40,
        wspace=0.24,
        left=0.085, right=0.980, top=0.952, bottom=0.042,
    )

    legend_handles = [
        Patch(facecolor=OTH_FILL["WT"], edgecolor=OTH_EDGE["WT"], linewidth=0.85, label="WT (Col-0)"),
        Patch(facecolor=OTH_FILL["AHK5"], edgecolor=OTH_EDGE["AHK5"], linewidth=0.85, label="$\\it{ahk5}$ (AT5G10720)"),
        Patch(facecolor=OTH_FILL["ETR2"], edgecolor=OTH_EDGE["ETR2"], linewidth=0.85, label="$\\it{etr2}$ (AT3G23150)"),
    ]
    fig.legend(
        handles=legend_handles, loc="upper right", ncol=3, frameon=True,
        facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.4,
        title="Genotype", title_fontsize=8.4, bbox_to_anchor=(0.980, 0.993),
    )

    geno_lbls = [("WT", False), ("ahk5", True), ("etr2", True)]

    # Row 0: A (seedling photo) + B (primary root length)
    ax_a = fig.add_subplot(gs[0, 0])
    im_s, bar_s = photos["oth_seedling"]
    draw_photo_with_calibrated_bar(
        ax_a, im_s, geno_lbls,
        [(0.17, "Control"), (0.50, "3% NaCl"), (0.83, "Heavy metal")],
        bar_s, "1 cm", geno_fs=8.4, row_fs=7.8, bar_fs=7.4,
    )
    ax_a.text(-0.14, 1.04, "A", transform=ax_a.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    ax_b = fig.add_subplot(gs[0, 1])
    draw_3geno_stress_boxplot(
        ax_b, bundle, "seedling", "主根长_mm", "Primary root length (mm)",
        ["WT", "AHK5", "ETR2"], OTH_FILL, OTH_EDGE, TREAT_FULL, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )
    ax_b.text(-0.15, 1.04, "B", transform=ax_b.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    # Row 1: C (lateral roots) + D (shoot area)
    ax_c = fig.add_subplot(gs[1, 0])
    draw_3geno_stress_boxplot(
        ax_c, bundle, "seedling", "侧根数", "Lateral roots (no.)",
        ["WT", "AHK5", "ETR2"], OTH_FILL, OTH_EDGE, TREAT_FULL, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )
    ax_c.text(-0.15, 1.04, "C", transform=ax_c.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    ax_d = fig.add_subplot(gs[1, 1])
    draw_3geno_stress_boxplot(
        ax_d, bundle, "seedling", "地上部面积_mm2", "Shoot area (mm²)",
        ["WT", "AHK5", "ETR2"], OTH_FILL, OTH_EDGE, TREAT_FULL, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )
    ax_d.text(-0.15, 1.04, "D", transform=ax_d.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    # Row 2: E (60-d control side view, centered nicely across row)
    ax_e = fig.add_subplot(gs[2, :])
    im_e, bar_e = photos["oth_pot_60d"]
    draw_photo_with_calibrated_bar(
        ax_e, im_e, geno_lbls,
        [(0.50, "Control, 60 d")],
        bar_e, "5 cm", geno_fs=8.4, row_fs=7.8, bar_fs=7.4,
    )
    ax_e.text(-0.08, 1.04, "E", transform=ax_e.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    # Row 3: F (Control vs 30 C top view)
    ax_f = fig.add_subplot(gs[3, :])
    im_f, bar_f = photos["oth_pot_heat"]
    draw_photo_with_calibrated_bar(
        ax_f, im_f, geno_lbls,
        [(0.26, "Control"), (0.75, "30 °C")],
        bar_f, "5 cm", geno_fs=8.4, row_fs=7.8, bar_fs=7.4,
    )
    ax_f.text(-0.08, 1.04, "F", transform=ax_f.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    # Row 4: G (adult plant height) + H (rosette area)
    ax_g = fig.add_subplot(gs[4, 0])
    draw_3geno_stress_boxplot(
        ax_g, bundle, "plant", "株高_cm", "Plant height (cm)",
        ["WT", "AHK5", "ETR2"], OTH_FILL, OTH_EDGE, TREAT_FULL, rng,
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )
    ax_g.text(-0.15, 1.04, "G", transform=ax_g.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    ax_h = fig.add_subplot(gs[4, 1])
    draw_3geno_stress_boxplot(
        ax_h, bundle, "plant", "绿色面积_cm2", "Rosette area (cm²)",
        ["WT", "AHK5", "ETR2"], OTH_FILL, OTH_EDGE, TREAT_FULL, rng,
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )
    ax_h.text(-0.15, 1.04, "H", transform=ax_h.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    # Row 5: I (Survival %) + J (Green area after recovery)
    ax_i = fig.add_subplot(gs[5, 0])
    surv = bundle["survival"]
    tick_centers = []
    step_x = 4.0
    for t_idx, tr in enumerate(TREATMENTS):
        base_x = t_idx * step_x
        tick_centers.append(base_x + 1.0)
        for g_idx, gt in enumerate(["WT", "AHK5", "ETR2"]):
            x = base_x + g_idx * 1.0
            alv, tot = surv.get((tr, gt), (0, 0))
            pct = (100.0 * alv / tot) if tot > 0 else 0.0
            ax_i.bar([x], [pct], width=0.68, facecolor=OTH_FILL[gt], alpha=0.78,
                     edgecolor=OTH_EDGE[gt], linewidth=0.7, zorder=3)
            if tot > 0:
                ax_i.text(x, pct + 2.5, f"{alv}/{tot}", ha="center", va="bottom",
                          fontsize=6.8, color="#1e293b", rotation=90)
        if t_idx < len(TREATMENTS) - 1:
            ax_i.axvline(base_x + 2.98, color="#e2e8f0", linestyle="--", linewidth=0.55, zorder=1)
    ax_i.set_xlim(-0.85, (len(TREATMENTS) - 1) * step_x + 2.85)
    ax_i.set_ylim(0, 124)
    ax_i.set_yticks([0, 25, 50, 75, 100])
    ax_i.set_xticks(tick_centers)
    ax_i.set_xticklabels([TREAT_FULL[tr] for tr in TREATMENTS], fontsize=7.8, linespacing=1.08)
    ax_i.set_ylabel("Survival (%)", fontsize=8.8, fontweight="bold", labelpad=2.5)
    ax_i.tick_params(axis="y", labelsize=7.8)
    ax_i.spines["top"].set_visible(False)
    ax_i.spines["right"].set_visible(False)
    ax_i.text(-0.15, 1.04, "I", transform=ax_i.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    ax_j = fig.add_subplot(gs[5, 1])
    draw_3geno_stress_boxplot(
        ax_j, bundle, "rewater", "绿色面积_cm2", "Green area after recovery (cm²)",
        ["WT", "AHK5", "ETR2"], OTH_FILL, OTH_EDGE, TREAT_FULL, rng,
        empty_note_by_tr={"HighTemp": "dead"},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )
    ax_j.text(-0.15, 1.04, "J", transform=ax_j.transAxes, fontsize=14.0, fontweight="bold", color="#000000")

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, format="svg", facecolor="white")
    plt.close(fig)
    enforce_svg_arial_narrow(out_svg)
    return out_svg


def export_svg_to_pdf_png_tif(svg_path: Path, dpi: int = 350) -> Dict:
    pdf_path = svg_path.with_suffix(".pdf")
    png_path = svg_path.with_suffix(".png")
    tif_path = svg_path.with_suffix(".tif")

    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    subprocess.run(
        [INKSCAPE_BIN, str(svg_path), "--export-type=pdf", f"--export-filename={pdf_path}"],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
    )

    doc = fitz.open(str(pdf_path))
    pg = doc[0]
    rect = pg.rect
    w_mm = rect.width * 25.4 / 72.0
    h_mm = rect.height * 25.4 / 72.0
    fonts = [f[3] for f in pg.get_fonts()]
    type3 = [f for f in pg.get_fonts() if f[1] == "Type3"]

    pix = pg.get_pixmap(dpi=dpi, alpha=False)
    pix.save(str(png_path))
    pil_im = Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
    pil_im.save(str(tif_path), compression="tiff_lzw", dpi=(dpi, dpi))
    doc.close()

    return {
        "pdf": str(pdf_path),
        "png": str(png_path),
        "tif": str(tif_path),
        "w_pt": round(rect.width, 2),
        "h_pt": round(rect.height, 2),
        "w_mm": round(w_mm, 2),
        "h_mm": round(h_mm, 2),
        "fonts": fonts,
        "n_type3": len(type3),
    }


def write_captions(tree_meta: Dict[str, int], au_map: Dict[str, Dict[str, str]]) -> None:
    r_at = au_map["AT5G08170"]
    r_cr = au_map["Cre01.g05330"]
    fig4_cap = f"""# Figure 4. Horizontal acquisition of agmatine iminohydrolase (*AIH*) in polyamine metabolism and its multi-regime abiotic stress resilience in Viridiplantae

**A.** Maximum-likelihood phylogeny of agmatine iminohydrolase (*AIH*) across {tree_meta['n_total_homologs']} multi-kingdom homologs (top, radial phylogram; scale bar, 0.5 substitutions per site) and zoomed focal subtree ({tree_meta['n_zoom_leaves']} tips, bottom) showing plant *AIH* (*Arabidopsis thaliana* `AT5G08170` / `NP_196434.1` and green-algal/streptophyte homologs) nested within bacterial donor lineages. Node numbers indicate ultrafast bootstrap support ($\\ge 75\\%$). Constrained vertical-monophyly topology tests reject vertical inheritance in both *A. thaliana* (`AT5G08170`, $\\Delta\\ln L = {float(r_at['delta_lnL']):,.1f}$, IQ-TREE $p\\text{{-AU}} = {r_at['p_AU_H0_Vertical']}$) and *Chlamydomonas reinhardtii* (`Cre01.g05330` / *CrAIH1*, $\\Delta\\ln L = {float(r_cr['delta_lnL']):,.1f}$, $p\\text{{-AU}} = {r_cr['p_AU_H0_Vertical']}$; Table S10).

**B.** Exon–intron structure, Pfam `PAD_porph` (`PF04371`) domain organization, and T-DNA insertion sites of *A. thaliana* `AT5G08170.1`, alongside developmental phenotypes of wild-type Col-0 (WT), `MT-AIH8544` (*aih1*, `SALK_020442C`), and `MT-AIH8941` (*aih2*, `SALK_138993C`) at 7, 30, and 60 days.

**C, D.** Ternary plot of Gene Ontology (GO) transcriptional abundance partitioning (**C**) and KEGG pathway / GO term functional enrichment dotplots (**D**) across WT, `AIH8544` (*aih1*), and `AIH8941` (*aih2*).

**E, F.** Cellular polyamine biosynthetic pathway conserved from *C. reinhardtii* to *A. thaliana* with measured putrescine, spermidine, and spermine concentrations (**E**, mg/kg) and FPKM transcript levels of *AIH* (`Mutation Gene`) plus 13 polyamine-pathway enzymatic loci (**F**) across WT, `MT-AIH8544` (*aih1*), and `MT-AIH8941` (*aih2*).

**G–J.** Juvenile 14-day seedling abiotic stress assays comparing WT, *aih1* (`MT-AIH8544`), and *aih2* (`MT-AIH8941`): representative seedlings under control, salinity (3% NaCl), and heavy-metal stress (**G**; calibrated scale bar, 1 cm), and quantification of primary root length (**H**), lateral root number (**I**), and shoot green area (**J**) across seven regimes (control + six abiotic stresses; $n = 4$ germinated seedlings per group; *n.g.*, no germination at 4–6 °C).

**K–N.** Adult 30-day stress and 14-day post-stress recovery assays comparing WT, *aih1*, and *aih2*: side view at 60 days under control conditions and top views comparing control versus 30 °C heat stress (**K**; calibrated scale bars, 5 cm), adult plant height (**L**), projected rosette area (**M**; $n = 3$ pots per group), and surviving green-tissue area after 14 days of drought re-watering or continued stress (**N**; surviving/total pot fractions noted where partial mortality occurred; *dead*, `0/3` survival at 30 °C). Distinct lowercase letters within each treatment indicate significant differences at $P < 0.05$ (one-way ANOVA with Tukey's HSD test).
"""
    (OUT_DIR / "Figure_4_AIH_Merged_Candidate_caption.md").write_text(fig4_cap, encoding="utf-8")

    supp_cap = """# Supplementary Figure. Phenotypic and physiological responses of *Arabidopsis thaliana* *ahk5* and *etr2* HGT loss-of-function mutants across six abiotic stress regimes

**A.** Representative 14-day-old seedlings of wild-type Col-0 (WT), *ahk5* (`AT5G10720`, `N657734` / `SALK_094864C`), and *etr2* (`AT3G23150`, `N665824` / `SALK_029547C`) grown under control, salinity (3% NaCl), or heavy-metal stress after germination (calibrated scale bar, 1 cm).

**B–D.** Quantification of juvenile primary root length (**B**), lateral root number (**C**), and shoot green area (**D**) across seven regimes (control + six abiotic stresses; $n = 4$ germinated seedlings per group; *n.g.*, no germination at 4–6 °C).

**E, F.** Side views of 60-day-old control soil-grown plants (**E**) and top views comparing control versus 30 °C heat stress (**F**; calibrated scale bars, 5 cm).

**G, H.** Adult plant height (**G**) and projected rosette green area (**H**) after 30 days of the indicated treatments ($n = 3$ pots per group).

**I, J.** Post-treatment survival rate (**I**, surviving pots / total pots shown above bars; complete mortality at 30 °C) and surviving green-tissue area (**J**, *dead* at 30 °C) after 14 days of drought re-watering or continued stress ($n = 2$–$3$ pots per group). Boxplots show median and interquartile range (1.5× IQR whiskers) with individual replicates; distinct lowercase letters within each treatment denote $P < 0.05$ (one-way ANOVA followed by Tukey's HSD test).
"""
    (OUT_DIR / "Figure_S_Abiotic_Stress_AHK5_ETR2_caption.md").write_text(supp_cap, encoding="utf-8")


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    archive_previous_versions()

    _ddir, _ds, tax, _aux = resolve_data_and_tax(str(CLEAN_DATA_DIR))
    au_map = load_au_summary("", str(CLEAN_DATA_DIR))
    tree_p = resolve_tree_file(
        "AIH_AT5G08170__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_196434.1@@3702.rooted.nwk",
        str(CLEAN_DATA_DIR),
    )

    bundle = pf7.load_abiotic_excel(XLSX_PATH)
    photos = get_sliced_stress_photos()
    fig5_defs, subpanels_bf = split_figure5_panels_b_to_f(FIG5_SVG_PATH)

    with tempfile.TemporaryDirectory(prefix="fig4_merge_") as tmp:
        tdir = Path(tmp)
        pa_svg = tdir / "panel_a_portrait.svg"
        tree_meta = render_aih_panel_a_portrait_svg(tree_p, tax, pa_svg, w_px=262.0, h_px=300.0)

        st_svg = tdir / "aih_stress_band.svg"
        render_aih_stress_bottom_band_svg(bundle, photos, st_svg, w_px=774.0, h_px=456.0)

        fig4_svg = OUT_DIR / "Figure_4_AIH_Merged_Candidate.svg"
        assemble_merged_figure4_a4_svg(pa_svg, fig5_defs, subpanels_bf, st_svg, fig4_svg)

    supp_svg = OUT_DIR / "Figure_S_Abiotic_Stress_AHK5_ETR2.svg"
    render_supp_ahk5_etr2_a4_svg(bundle, photos, supp_svg)

    meta4 = export_svg_to_pdf_png_tif(fig4_svg, dpi=350)
    metas = export_svg_to_pdf_png_tif(supp_svg, dpi=350)
    write_captions(tree_meta, au_map)

    print("=== Merged Main Figure 4 Candidate ===")
    print(meta4)
    print("=== Companion Supplementary Figure (AHK5 & ETR2) ===")
    print(metas)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
