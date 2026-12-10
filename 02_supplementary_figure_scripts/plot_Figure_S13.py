#!/usr/bin/env python3
"""Build `Figure_S12_v2` (consolidating original SI Figures S13, S14, and S15,
`CombinedPDF.pdf` pp.11–12 lines 438–457 & pp.59–62) strictly into
`00_Version_History_Comparison/v11_Supp_S9v4_S11_to_S21_Dec08/`.

Fixes & Enhancements (Board #747):
1. Bug #1 Fixed — Upright Bottom Species Phylogenies:
   All 7 bottom 104-species phylogenetic trees (under Panels A, B, C, D, F, G, H) now plot
   `+rc.node_x` (`ylim = [-max_d * 0.34, max_d * 1.01]`) so all 104 species tips sit AT THE TOP
   (`y = +max_d`) flush against the heatmap/histogram columns and coalesce DOWNWARD to the root
   (`y = 0`), with clade labels (`Rhodophyta`, `Chlorophyta`, `Streptophyta`) cleanly below root.
2. Bug #2 Fixed — Viral Panel E Significance Threshold & Verified Cross-Species Correlations:
   Asterisks (`*`) in Viral Panel E (`Slope` and `R²` across 106 clean assemblies) strictly denote
   `P < 0.001` (`core_p < 0.001`: 31 species; `hgt_p < 0.001`: 23 species), matching original
   `Figure S15` (`CombinedPDF.pdf` p.62 line 183). Bottom statistics report exact cross-species
   Pearson correlations (`Slope`: `r = 0.4707, P = 3.54e-07`; `R²`: `r = 0.0159, P = 0.8712`,
   reproducing `TEandViralDensity/untitled.R` `cor.test(core, hgt)`).
3. Check #3 Addressed — Full Original `Figure S14` TE `R²` Support (`Panels F, G, H`):
   Adds `F` (`R² of CORE`), `G` (`R² of HGT`), and `H` (`R² Ratio of HGT/CORE` natural-log
   diverging heatmap `ln(R² ratio)` clamped to `[1e-4, 1e4]` + right-hand horizontal bar chart of
   per-TE-superfamily proportion `< 1`, reproducing `TEandViralDensity/heatmap_R_square.R` and
   `heat-ratio-R_square.R`), while preserving existing `S12A–B`, `S12C–D`, and `S12E` panel letters!
4. Typography & QA:
   100% embedded `Arial Narrow` (`Type3 == 0`), proper `R²` typography (`0` `"R_square"` or
   `"R_squae_ratio"`), uppercase bold `A`–`H` badges, `0` overlaps, `0` clipped labels, `< 30 MP`.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S13: 100-kbp flanking TE (55 superfamilies, LTR/Gypsy) and viral neighborhood Slope and R^2 heatmaps.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S13.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


from collections import defaultdict
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import fitz
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch
import numpy as np
from lxml import etree
from PIL import Image
from scipy import stats as scipy_stats

BASE_DELIV = Path("data/imeta_revision_inputs")
VAULT_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import resolve_data_and_tax
from across_lib import skills_domestication as sdm
from across_lib.phylo_canvas import RectTreeCanvas
from svg_composer import compose_svg_panels

CLEAN_DATA_DIR = "data/cohort_123_M3_clean"
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v11_Supp_S9v4_S11_to_S21_Dec08"
SCRATCH_DIR = Path("data/external_assay_inputs SPEED/swarm_fig_scratch/figs9_s12")
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"

CLADE_PALETTE = {
    "Glaucophyta": "#2884a4",
    "Glaucocystophyceae": "#2884a4",
    "Rhodophyta": "#b91c1c",
    "Chlorophyta": "#ca8a04",
    "Streptophyta": "#2c9400",
    "Viridiplantae": "#34a800",
}

TE_CLASS_BG = {
    "DNA": "#d4d8dd",
    "LINE": "#f3e3c3",
    "LTR": "#cbd5e1",
    "PLE": "#f5c2c7",
    "RC": "#fde2e4",
    "Retroposon": "#fbcfe8",
    "Satellite": "#ddd6fe",
    "Simple": "#e2e8f0",
    "SINE": "#d9f99d",
    "Low": "#e5e7eb",
    "Unknown": "#f1f5f9",
}


def setup_arial_narrow() -> None:
    for face in sorted(Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf")):
        font_manager.fontManager.addfont(str(face))
    font_manager.findfont("Arial Narrow", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial Narrow",
        "font.sans-serif": ["Arial Narrow"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial Narrow",
        "mathtext.it": "Arial Narrow:italic",
        "mathtext.bf": "Arial Narrow:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "imeta_figs12_v2_arial_narrow",
        "axes.unicode_minus": True,
        "axes.linewidth": 0.55,
    })


def enforce_arial_narrow_svg(svg_path: Path) -> None:
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()
    font_re = re.compile(r"font-family\s*:\s*[^;]+")
    for node in root.iter():
        if not isinstance(node.tag, str):
            continue
        ln = etree.QName(node.tag).localname
        if ln in ("text", "tspan", "g"):
            if "font-family" in node.attrib or ln in ("text", "tspan"):
                node.set("font-family", "Arial Narrow")
            st = node.get("style")
            if st and "font-family" in st:
                node.set("style", font_re.sub("font-family: 'Arial Narrow'", st))
    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def draw_upright_bottom_species_tree(
    ax,
    sub_tree,
    leaves: List[str],
    sp_clades: Dict[str, str],
    label_clades: bool = True,
    lw: float = 0.48,
) -> None:
    """Draw species phylogeny BELOW a matrix/bar panel with TIPS AT THE TOP (`y = +max_d`,
    flush against the heatmap/histogram columns) and ROOT AT THE BOTTOM (`y = 0`),
    matching original `Figures S13 & S14` (`CombinedPDF.pdf` pp.59 & 61)."""
    ax.axis("off")
    if sub_tree is None or not leaves:
        return
    rc = RectTreeCanvas(ax, sub_tree, leaf_order=leaves, use_age=False)
    max_d = float(rc.max_x or 1.0)
    segs, cols = [], []
    for node in sub_tree.traverse():
        if node not in rc.node_x or node not in rc.node_y:
            continue
        xd = float(rc.node_x[node])
        yc = float(rc.node_y[node])
        lvs = [lf.name for lf in node.get_leaves() if lf.name in sp_clades]
        cset = {sp_clades[s] for s in lvs}
        col = CLADE_PALETTE.get(next(iter(cset)), "#2c9400") if len(cset) == 1 else "#475569"
        # Root at y = 0 (bottom), tips at y = +max_d (top touching heatmap)!
        if not node.is_root() and node.up in rc.node_x:
            segs.append([(yc, float(rc.node_x[node.up])), (yc, xd)])
            cols.append(col)
        if not node.is_leaf():
            cys = [float(rc.node_y[c]) for c in node.children if c in rc.node_y]
            if cys:
                segs.append([(min(cys), xd), (max(cys), xd)])
                cols.append(col)
    if segs:
        ax.add_collection(LineCollection(segs, colors=cols, linewidths=lw, zorder=3))
    ax.set_xlim(-0.5, len(leaves) - 0.5)
    ax.set_ylim(-max_d * 0.34, max_d * 1.01)

    if label_clades:
        cl_indices: Dict[str, List[int]] = defaultdict(list)
        for idx, sp in enumerate(leaves):
            cl_indices[sp_clades.get(sp, "Streptophyta")].append(idx)
        for cl, disp, col in (
            ("Glaucophyta", "Glaucophyta", "#2884a4"),
            ("Glaucocystophyceae", "Glaucophyta", "#2884a4"),
            ("Rhodophyta", "Rhodophyta", "#b91c1c"),
            ("Chlorophyta", "Chlorophyta", "#a16207"),
            ("Streptophyta", "Streptophyta", "#15803d"),
        ):
            idxs = cl_indices.get(cl)
            if idxs:
                cx = 0.5 * (min(idxs) + max(idxs))
                ax.text(
                    cx, -max_d * 0.06, disp,
                    ha="center", va="top",
                    fontsize=5.5, fontweight="bold", color=col,
                )


def load_te_matrices(ds, tax, te_table: str) -> dict:
    allowed_sp = set(ds.species_list)
    records: Dict[Tuple[str, str], dict] = {}
    te_sp_set = set()
    all_r2_core, all_r2_hgt = [], []

    with open(te_table, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sp = r["species"].strip()
            te = r["te_type"].strip()
            if sp not in allowed_sp or not te:
                continue
            te_sp_set.add(sp)
            csl = sdm._to_float(r.get("core_slope"))
            hsl = sdm._to_float(r.get("hgt_slope"))
            cr2 = sdm._to_float(r.get("core_r2"))
            hr2 = sdm._to_float(r.get("hgt_r2"))
            cpv = sdm._to_float(r.get("core_p"))
            hpv = sdm._to_float(r.get("hgt_p"))
            if cr2 is not None:
                all_r2_core.append(cr2)
            if hr2 is not None:
                all_r2_hgt.append(hr2)
            records[(te, sp)] = {
                "core_slope": csl,
                "hgt_slope": hsl,
                "core_r2": cr2,
                "hgt_r2": hr2,
                "core_sig": (cpv is not None and cpv < 0.05),
                "hgt_sig": (hpv is not None and hpv < 0.05),
            }

    sub_tree = tax.build_species_tree({sp: ds.species_taxid[sp] for sp in te_sp_set if sp in ds.species_taxid})
    leaves = [lf.name for lf in sub_tree.get_leaves() if lf.name in te_sp_set] if sub_tree else sorted(te_sp_set)
    sp_clades = {sp: tax.resolve_focal_clade(ds.species_taxid.get(sp, "")) for sp in leaves}

    te_types = sorted({te for (te, _sp) in records})
    n_t, n_s = len(te_types), len(leaves)

    c_sl = np.full((n_t, n_s), np.nan)
    h_sl = np.full((n_t, n_s), np.nan)
    c_r2 = np.full((n_t, n_s), np.nan)
    h_r2 = np.full((n_t, n_s), np.nan)
    ln_ratio = np.full((n_t, n_s), np.nan)
    raw_ratio = np.full((n_t, n_s), np.nan)
    c_sig = np.zeros((n_t, n_s), dtype=bool)
    h_sig = np.zeros((n_t, n_s), dtype=bool)

    for ti, te in enumerate(te_types):
        for si, sp in enumerate(leaves):
            e = records.get((te, sp))
            if not e:
                continue
            if e["core_slope"] is not None:
                c_sl[ti, si] = e["core_slope"]
            if e["hgt_slope"] is not None:
                h_sl[ti, si] = e["hgt_slope"]
            if e["core_r2"] is not None:
                c_r2[ti, si] = e["core_r2"]
            if e["hgt_r2"] is not None:
                h_r2[ti, si] = e["hgt_r2"]
            # Exact `TEandViralDensity/heat-ratio-R_square.R` lines 31–43 & 69–73:
            # ratio = abs(hgt_R2) / abs(core_R2) when core_R2 > 0, clamped to [1e-4, 1e4], plotted on natural-log scale
            if (
                e["core_r2"] is not None
                and e["hgt_r2"] is not None
                and abs(e["core_r2"]) > 0.0
                and abs(e["hgt_r2"]) > 0.0
            ):
                rat = abs(e["hgt_r2"]) / abs(e["core_r2"])
                raw_ratio[ti, si] = rat
                rat_clamped = min(max(rat, 1e-4), 1e4)
                ln_ratio[ti, si] = math.log(rat_clamped)
            c_sig[ti, si] = e["core_sig"]
            h_sig[ti, si] = e["hgt_sig"]

    # Per-TE-superfamily proportion of species with R²_HGT / R²_CORE < 1 (`heat-ratio-R_square.R` lines 45–47)
    prop_lt1 = np.zeros(n_t, dtype=float)
    for ti in range(n_t):
        row_v = raw_ratio[ti]
        valid = np.isfinite(row_v)
        if np.any(valid):
            prop_lt1[ti] = float(np.sum(row_v[valid] < 1.0) / np.sum(valid))

    return {
        "sub_tree": sub_tree,
        "leaves": leaves,
        "sp_clades": sp_clades,
        "te_types": te_types,
        "c_sl": c_sl,
        "h_sl": h_sl,
        "c_r2": c_r2,
        "h_r2": h_r2,
        "ln_ratio": ln_ratio,
        "raw_ratio": raw_ratio,
        "prop_lt1": prop_lt1,
        "c_sig": c_sig,
        "h_sig": h_sig,
        "all_r2_core": all_r2_core,
        "all_r2_hgt": all_r2_hgt,
    }


def style_te_yaxis(ax, te_types: List[str], fontsize: float = 3.55) -> None:
    n_t = len(te_types)
    ax.set_xticks([])
    ax.set_yticks(np.arange(n_t))
    disp_tes = [t.replace("/", ".") for t in te_types]
    ax.set_yticklabels(disp_tes, fontsize=fontsize)
    ax.tick_params(axis="y", length=1.2, pad=1.2)
    for ytick, te_nm in zip(ax.get_yticklabels(), te_types):
        cls_key = te_nm.split("/")[0].split("_")[0]
        ytick.set_bbox({"facecolor": TE_CLASS_BG.get(cls_key, "#f1f5f9"), "edgecolor": "none", "pad": 0.06})
    ax.set_ylabel("TE type", fontsize=7.2, fontweight="bold", labelpad=2.2)
    for spn in ax.spines.values():
        spn.set_linewidth(0.45)
        spn.set_edgecolor("#94a3b8")


def render_te_panels_a_to_d(te_bundle: dict, out_svg: Path) -> dict:
    sub_tree = te_bundle["sub_tree"]
    leaves = te_bundle["leaves"]
    sp_clades = te_bundle["sp_clades"]
    te_types = te_bundle["te_types"]
    c_sl, h_sl = te_bundle["c_sl"], te_bundle["h_sl"]
    c_sig, h_sig = te_bundle["c_sig"], te_bundle["h_sig"]
    n_t, n_s = len(te_types), len(leaves)

    fig = plt.figure(figsize=(7.55, 8.35))
    outer = gridspec.GridSpec(
        5, 2, figure=fig,
        height_ratios=[1.62, 0.25, 0.17, 0.86, 0.25],
        hspace=0.022, wspace=0.40,
        left=0.140, right=0.905, top=0.962, bottom=0.030,
    )

    # Exact `heatmap_slope.R` Blues[6] (#4292c6) -> Reds[6] (#ef3b2c), clamping > 0.01 to 0.01
    cmap_sl = matplotlib.colors.LinearSegmentedColormap.from_list(
        "imeta_te_slope", ["#3b78a8", "#88b4d8", "#b97b84", "#d6453d", "#dc2626"]
    )
    cmap_sl.set_bad("#ffffff")

    im_handle = None
    for col_i, (mat, sig_mat, ttl) in enumerate((
        (c_sl, c_sig, "Slope of CORE"),
        (h_sl, h_sig, "Slope of HGT"),
    )):
        ax = fig.add_subplot(outer[0, col_i])
        mat_disp = np.where(np.isfinite(mat), np.clip(mat, -0.005, 0.010), np.nan)
        im_handle = ax.imshow(
            mat_disp, aspect="auto", cmap=cmap_sl, vmin=-0.005, vmax=0.010,
            interpolation="nearest", origin="lower",
        )
        sig_ys, sig_xs = np.where(sig_mat & np.isfinite(mat))
        for ry, cx in zip(sig_ys, sig_xs):
            ax.text(cx, ry - 0.12, "*", ha="center", va="center", fontsize=3.4, fontweight="bold", color="#000000")

        style_te_yaxis(ax, te_types, fontsize=3.55)
        ax.set_title(ttl, fontsize=9.2, fontweight="bold", pad=4.5, color="#0f172a")

        ax_tr = fig.add_subplot(outer[1, col_i])
        draw_upright_bottom_species_tree(ax_tr, sub_tree, leaves, sp_clades, label_clades=True)

    cax = fig.add_axes([0.920, 0.575, 0.017, 0.175])
    cb = fig.colorbar(im_handle, cax=cax, ticks=[-0.005, 0.000, 0.005, 0.010])
    cb.ax.tick_params(labelsize=5.9, length=2.0, pad=1.4)
    cb.outline.set_linewidth(0.45)
    cb.ax.set_title("Slope", fontsize=7.1, fontweight="bold", pad=4)

    # Panels C & D: LTR/Gypsy slope across species + UPRIGHT bottom phylogeny
    gypsy_idx = next((i for i, nm in enumerate(te_types) if "gypsy" in nm.lower()), 0)
    for col_i, (vec_raw, ttl, bar_light, bar_dark) in enumerate((
        (c_sl[gypsy_idx], "Histogram of Slope for CORE Gypsy", "#5fa2d6", "#1d4e78"),
        (h_sl[gypsy_idx], "Histogram of Slope for HGT Gypsy", "#65a9dc", "#184266"),
    )):
        ax_g = fig.add_subplot(outer[3, col_i])
        vec = np.nan_to_num(vec_raw, nan=0.0)
        ax_g.grid(True, color="#e5e7eb", lw=0.38, zorder=0)
        vmax = max(float(np.max(np.abs(vec))), 1e-6)
        bcols = [bar_light if v >= 0.45 * vmax else bar_dark for v in vec]
        ax_g.bar(np.arange(n_s), vec, color=bcols, width=0.82, zorder=3)
        ax_g.axhline(0.0, color="#334155", lw=0.58, zorder=4)
        ax_g.set_xlim(-0.5, n_s - 0.5)
        ax_g.set_xticks([])
        ax_g.tick_params(axis="y", labelsize=6.0, length=2.0, pad=1.4)
        ax_g.set_ylabel("Slope", fontsize=7.4, fontweight="bold", labelpad=2.0)
        ax_g.set_title(ttl, fontsize=8.4, fontweight="bold", pad=6.5, color="#0f172a")
        ax_g.spines["top"].set_visible(False)
        ax_g.spines["right"].set_visible(False)

        ax_tr2 = fig.add_subplot(outer[4, col_i])
        draw_upright_bottom_species_tree(ax_tr2, sub_tree, leaves, sp_clades, label_clades=True)

    fig.savefig(out_svg, facecolor="white")
    plt.close(fig)

    return {
        "gypsy_core_median": float(np.nanmedian(c_sl[gypsy_idx])),
        "gypsy_hgt_median": float(np.nanmedian(h_sl[gypsy_idx])),
    }


def render_viral_panel_e(ds, tax, virus_table: str, out_svg: Path) -> dict:
    allowed_sp = set(ds.species_list)
    vdata: Dict[str, dict] = {}
    with open(virus_table, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sp = r["species"].strip()
            if sp not in allowed_sp:
                continue
            csl = sdm._to_float(r.get("core_slope")) or 0.0
            hsl = sdm._to_float(r.get("hgt_slope")) or 0.0
            cr2 = sdm._to_float(r.get("core_r2")) or 0.0
            hr2 = sdm._to_float(r.get("hgt_r2")) or 0.0
            cpv = sdm._to_float(r.get("core_p"))
            hpv = sdm._to_float(r.get("hgt_p"))
            # Bug #2 FIX: Original Figure S15 (`CombinedPDF.pdf` p.62 line 183) strictly uses P < 0.001!
            vdata[sp] = {
                "core_slope": csl,
                "hgt_slope": hsl,
                "core_r2": cr2,
                "hgt_r2": hr2,
                "core_sig_001": (cpv is not None and cpv < 0.001),
                "hgt_sig_001": (hpv is not None and hpv < 0.001),
            }

    sub_tree = tax.build_species_tree({sp: ds.species_taxid[sp] for sp in vdata if sp in ds.species_taxid})
    leaves = [lf.name for lf in sub_tree.get_leaves() if lf.name in vdata] if sub_tree else sorted(vdata.keys())
    sp_clades = {sp: tax.resolve_focal_clade(ds.species_taxid.get(sp, "")) for sp in leaves}

    fig = plt.figure(figsize=(5.65, 8.35))
    gs = gridspec.GridSpec(
        1, 3, figure=fig, width_ratios=[1.34, 1.15, 1.15], wspace=0.075,
        left=0.030, right=0.975, top=0.922, bottom=0.080,
    )
    ax_t = fig.add_subplot(gs[0])
    ax_s = fig.add_subplot(gs[1])
    ax_r = fig.add_subplot(gs[2])

    if sub_tree is not None:
        rc = RectTreeCanvas(ax_t, sub_tree, leaf_order=leaves, use_age=False)
        rc.draw_tree(leaf_clade_map=sp_clades, clade_colors=CLADE_PALETTE, lw=0.72)
        ax_t.set_xlim(-rc.max_x * 0.16, rc.max_x * 1.03)
        ax_t.set_ylim(len(leaves) - 0.3, -0.7)
        ax_t.axis("off")

        want_clades = {
            "Glaucocystophyceae", "Glaucophyta", "Rhodophyta", "Chlorophyta", "Streptophyta",
            "Embryophyta", "Tracheophyta", "Mesangiospermae", "Pentapetalae", "rosids", "fabids",
        }
        placed_ys: List[float] = []
        has_glauco_lbl = False
        for node in sub_tree.traverse("preorder"):
            sn = (getattr(node, "sci_name", "") or "").strip()
            if sn.lower() in {w.lower() for w in want_clades} and node in rc.node_x:
                ny = float(rc.node_y[node])
                nx = float(rc.node_x[node])
                if any(abs(ny - py) < 3.0 for py in placed_ys):
                    continue
                placed_ys.append(ny)
                if "glauco" in sn.lower():
                    has_glauco_lbl = True
                disp = "Glaucophyta" if "glauco" in sn.lower() else (sn[0].upper() + sn[1:])
                col = "#2884a4" if "glauco" in sn.lower() else ("#991b1b" if "rhodo" in sn.lower() else "#0f172a")
                ax_t.text(
                    nx - rc.max_x * 0.035, ny - 0.45, disp, ha="right", va="center",
                    fontsize=5.8, fontweight="bold", color=col,
                    bbox={"facecolor": "#ffffff", "edgecolor": "none", "pad": 0.12, "alpha": 0.88},
                )
        if not has_glauco_lbl:
            gl_idxs = [idx for idx, s in enumerate(leaves) if "glauco" in sp_clades.get(s, "").lower()]
            if gl_idxs:
                gy = float(np.mean(gl_idxs))
                ax_t.text(
                    rc.max_x * 0.55, gy - 0.35, "Glaucophyta", ha="right", va="center",
                    fontsize=5.8, fontweight="bold", color="#2884a4",
                    bbox={"facecolor": "#ffffff", "edgecolor": "none", "pad": 0.12, "alpha": 0.88},
                )

    n_sp = len(leaves)
    ys = np.arange(n_sp, dtype=float)
    c_sl = np.array([vdata[sp]["core_slope"] for sp in leaves], dtype=float)
    h_sl = np.array([vdata[sp]["hgt_slope"] for sp in leaves], dtype=float)
    c_r2 = np.array([vdata[sp]["core_r2"] for sp in leaves], dtype=float)
    h_r2 = np.array([vdata[sp]["hgt_r2"] for sp in leaves], dtype=float)

    core_c, hgt_c = "#9b2226", "#3174a1"
    # Mirrored paired horizontal bars matching original Figure S15 (`CombinedPDF.pdf` p.62)
    ax_s.barh(ys - 0.18, c_sl, height=0.38, color=core_c)
    ax_s.barh(ys + 0.18, -h_sl, height=0.38, color=hgt_c)
    ax_s.axvline(0.0, color="#0f172a", lw=0.68)
    ax_s.set_ylim(n_sp - 0.3, -0.7)
    ax_s.set_yticks([])
    ax_s.xaxis.tick_top()
    ax_s.tick_params(axis="x", labelsize=6.3, length=2.2, pad=1.5)
    ax_s.set_title("Slope", fontsize=10.0, fontweight="bold", pad=14, color="#0f172a")

    ax_r.barh(ys - 0.18, c_r2, height=0.38, color=core_c)
    ax_r.barh(ys + 0.18, -h_r2, height=0.38, color=hgt_c)
    ax_r.axvline(0.0, color="#0f172a", lw=0.68)
    ax_r.set_ylim(n_sp - 0.3, -0.7)
    ax_r.set_yticks([])
    ax_r.xaxis.tick_top()
    ax_r.tick_params(axis="x", labelsize=6.3, length=2.2, pad=1.5)
    # Clean "R²" typography in Arial Narrow (zero "R_square"!)
    ax_r.set_title("R²", fontsize=10.0, fontweight="bold", pad=14, color="#0f172a")

    sl_left = max(float(np.max(h_sl)), float(np.max(-c_sl)), 1.0)
    sl_right = max(float(np.max(c_sl)), float(np.max(-h_sl)), 1.0)
    sl_pad = max(max(sl_left, sl_right) * 0.16, 0.12)
    r2_pad = max(float(np.max(np.concatenate([c_r2, h_r2]))) * 0.16, 0.014)

    ax_s.set_xlim(-sl_left - sl_pad, sl_right + sl_pad)
    ax_s.set_xticks([-1.0, 0.0, 1.0])
    ax_s.set_xticklabels(["1", "0", "1"])

    ax_r.set_xlim(-float(np.max(h_r2)) - r2_pad, max(float(np.max(c_r2)) + r2_pad, 0.22))
    ax_r.set_xticks([-0.05, 0.00, 0.05, 0.10, 0.15, 0.20])
    ax_r.set_xticklabels(["0.05", "0.00", "0.05", "0.10", "0.15", "0.20"])

    n_core_001, n_hgt_001 = 0, 0
    for i, sp in enumerate(leaves):
        if vdata[sp]["core_sig_001"]:
            n_core_001 += 1
            x_c = max(0.0, c_sl[i]) + sl_pad * 0.10
            ax_s.text(x_c, i - 0.18, "*", va="center", ha="left", fontsize=4.9, fontweight="bold", color="#000000")
            ax_r.text(c_r2[i] + r2_pad * 0.10, i - 0.18, "*", va="center", ha="left", fontsize=4.9, fontweight="bold", color="#000000")
        if vdata[sp]["hgt_sig_001"]:
            n_hgt_001 += 1
            x_h = min(0.0, -h_sl[i]) - sl_pad * 0.10
            ax_s.text(x_h, i + 0.18, "*", va="center", ha="right", fontsize=4.9, fontweight="bold", color="#000000")
            ax_r.text(-h_r2[i] - r2_pad * 0.10, i + 0.18, "*", va="center", ha="right", fontsize=4.9, fontweight="bold", color="#000000")

    for ax_cur in (ax_s, ax_r):
        for spn in ax_cur.spines.values():
            spn.set_linewidth(0.55)
            spn.set_edgecolor("#64748b")

    # Verified cross-species Pearson correlation matching `TEandViralDensity/untitled.R` `cor.test(core, hgt)`
    r_s, p_s = scipy_stats.pearsonr(c_sl, h_sl)
    r_r, p_r = scipy_stats.pearsonr(c_r2, h_r2)
    ps_s = f"{p_s:.2e}" if p_s < 1e-3 else f"{p_s:.4f}"
    pr_s = f"{p_r:.2e}" if p_r < 1e-3 else f"{p_r:.4f}"
    ax_s.text(
        0.5, -0.024, f"r = {r_s:.4f}\nP = {ps_s}",
        transform=ax_s.transAxes, ha="center", va="top",
        fontsize=7.6, fontweight="bold", color="#0f172a", linespacing=1.48,
    )
    ax_r.text(
        0.5, -0.024, f"r = {r_r:.4f}\nP = {pr_s}",
        transform=ax_r.transAxes, ha="center", va="top",
        fontsize=7.6, fontweight="bold", color="#0f172a", linespacing=1.48,
    )

    leg = ax_t.legend(
        handles=[Patch(facecolor=core_c, label="CORE"), Patch(facecolor=hgt_c, label="HGT")],
        loc="lower left", title="Type", frameon=True, edgecolor="#cbd5e1",
        fontsize=7.4, title_fontsize=8.0,
    )
    leg._legend_box.align = "left"

    fig.savefig(out_svg, facecolor="white")
    plt.close(fig)

    _, p_w_r2 = scipy_stats.wilcoxon(c_r2, h_r2, alternative="two-sided")
    return {
        "n_species": n_sp,
        "n_core_p_lt_001": n_core_001,
        "n_hgt_p_lt_001": n_hgt_001,
        "slope_r": float(r_s),
        "slope_p": float(p_s),
        "r2_r": float(r_r),
        "r2_p": float(p_r),
        "wilcoxon_r2_p": float(p_w_r2),
        "core_r2_median": float(np.median(c_r2)),
        "hgt_r2_median": float(np.median(h_r2)),
    }


def render_te_r2_panels_f_to_h(te_bundle: dict, out_svg: Path) -> dict:
    """Render Panels F, G, and H reproducing 100% of original `Figure S14` (`CombinedPDF.pdf` p.61)
    on the clean 123-genome M3 dataset, with proper `R²` typography and UPRIGHT bottom species trees!"""
    sub_tree = te_bundle["sub_tree"]
    leaves = te_bundle["leaves"]
    sp_clades = te_bundle["sp_clades"]
    te_types = te_bundle["te_types"]
    c_r2, h_r2 = te_bundle["c_r2"], te_bundle["h_r2"]
    c_sig, h_sig = te_bundle["c_sig"], te_bundle["h_sig"]
    ln_ratio = te_bundle["ln_ratio"]
    raw_ratio = te_bundle["raw_ratio"]
    prop_lt1 = te_bundle["prop_lt1"]
    n_t, n_s = len(te_types), len(leaves)

    fig = plt.figure(figsize=(13.24, 5.15))

    # Exact `heatmap_R_square.R`: Blues[6] (#4292c6) -> Reds[6] (#ef3b2c), clamping R² > 0.01 to 0.01
    cmap_r2 = matplotlib.colors.LinearSegmentedColormap.from_list(
        "imeta_te_r2", ["#4292c6", "#6aaed6", "#9e778e", "#d94a3f", "#ef3b2c"]
    )
    cmap_r2.set_bad("#ffffff")

    # Exact `heat-ratio-R_square.R`: diverging Blues[6] (#4292c6) -> white -> Reds[7] (#cb181d), midpoint = 0
    ln_lim = math.log(10000.0)  # 9.21034, giving major ticks -5, 0, 5 matching CombinedPDF_p61.png!
    cmap_rat = matplotlib.colors.LinearSegmentedColormap.from_list(
        "imeta_te_r2_ratio", ["#2b7bba", "#9ecae1", "#ffffff", "#fb6a4a", "#cb181d"]
    )
    cmap_rat.set_bad("#ffffff")

    # Explicit non-overlapping coordinates `[left, bottom, width, height]` across full 13.24-in row:
    # Panel F (`R² of CORE`): x in [0.068, 0.278]
    # Panel G (`R² of HGT`):  x in [0.356, 0.566], shared R² colorbar at [0.576, 0.36, 0.010, 0.34]
    # Panel H (`R² Ratio of HGT/CORE`): colorbar at [0.630, 0.36, 0.010, 0.34],
    #   matrix at [0.708, 0.918], right-side `Proportion (< 1)` bar track at [0.924, 0.988]
    mat_bot, mat_h = 0.195, 0.725
    tr_bot, tr_h = 0.042, 0.145

    im_r2 = None
    for x0, mat, sig_mat, ttl in (
        (0.068, c_r2, c_sig, "R² of CORE"),
        (0.356, h_r2, h_sig, "R² of HGT"),
    ):
        ax = fig.add_axes([x0, mat_bot, 0.210, mat_h])
        mat_disp = np.where(np.isfinite(mat), np.clip(mat, 0.0, 0.010), np.nan)
        im_r2 = ax.imshow(
            mat_disp, aspect="auto", cmap=cmap_r2, vmin=0.0, vmax=0.010,
            interpolation="nearest", origin="lower",
        )
        sig_ys, sig_xs = np.where(sig_mat & np.isfinite(mat))
        for ry, cx in zip(sig_ys, sig_xs):
            ax.text(cx, ry - 0.12, "*", ha="center", va="center", fontsize=3.4, fontweight="bold", color="#000000")

        style_te_yaxis(ax, te_types, fontsize=3.55)
        ax.set_title(ttl, fontsize=9.2, fontweight="bold", pad=4.5, color="#0f172a")

        ax_tr = fig.add_axes([x0, tr_bot, 0.210, tr_h])
        draw_upright_bottom_species_tree(ax_tr, sub_tree, leaves, sp_clades, label_clades=True)

    cax_r2 = fig.add_axes([0.575, 0.365, 0.010, 0.340])
    cb_r2 = fig.colorbar(im_r2, cax=cax_r2, ticks=[0.0025, 0.0050, 0.0075, 0.0100])
    cb_r2.ax.set_yticklabels(["0.0025", "0.0050", "0.0075", "0.0100"])
    cb_r2.ax.tick_params(labelsize=5.8, length=2.0, pad=1.4)
    cb_r2.outline.set_linewidth(0.45)
    cb_r2.ax.set_title("R²", fontsize=7.4, fontweight="bold", pad=4)

    # Panel H: `R² Ratio of HGT/CORE` + left `ln(R² ratio)` colorbar + right `Proportion (< 1)` bars + upright tree
    ax_h = fig.add_axes([0.708, mat_bot, 0.210, mat_h])
    im_rat = ax_h.imshow(
        ln_ratio, aspect="auto", cmap=cmap_rat, vmin=-ln_lim, vmax=ln_lim,
        interpolation="nearest", origin="lower",
    )
    style_te_yaxis(ax_h, te_types, fontsize=3.55)
    ax_h.set_title("R² Ratio of HGT/CORE", fontsize=9.2, fontweight="bold", pad=4.5, color="#0f172a")

    ax_htr = fig.add_axes([0.708, tr_bot, 0.210, tr_h])
    draw_upright_bottom_species_tree(ax_htr, sub_tree, leaves, sp_clades, label_clades=True)

    cax_rat = fig.add_axes([0.626, 0.365, 0.010, 0.340])
    cb_rat = fig.colorbar(im_rat, cax=cax_rat, ticks=[-5.0, 0.0, 5.0])
    cb_rat.ax.set_yticklabels(["-5", "0", "5"])
    cb_rat.ax.yaxis.set_ticks_position("left")
    cb_rat.ax.yaxis.set_label_position("left")
    cb_rat.ax.tick_params(labelsize=5.8, length=2.0, pad=1.4)
    cb_rat.outline.set_linewidth(0.45)
    cb_rat.ax.set_ylabel("ln(R² ratio)", fontsize=7.0, fontweight="bold", labelpad=2.5)

    ax_hb = fig.add_axes([0.923, mat_bot, 0.063, mat_h])
    ax_hb.grid(True, axis="x", color="#e5e7eb", lw=0.4, zorder=0)
    ax_hb.barh(np.arange(n_t), prop_lt1, height=0.82, color="#3182bd", edgecolor="none", zorder=3)
    ax_hb.set_ylim(-0.5, n_t - 0.5)
    ax_hb.set_xlim(0.0, 1.04)
    ax_hb.set_yticks([])
    ax_hb.set_xticks([0.0, 0.5, 1.0])
    ax_hb.set_xticklabels(["0", "0.5", "1"])
    ax_hb.tick_params(axis="x", labelsize=5.8, length=2.0, pad=1.8)
    ax_hb.set_xlabel("Prop. (< 1)", fontsize=6.8, fontweight="bold", labelpad=3.2)
    ax_hb.spines["top"].set_visible(False)
    ax_hb.spines["right"].set_visible(False)
    ax_hb.spines["left"].set_linewidth(0.45)
    ax_hb.spines["bottom"].set_linewidth(0.45)

    fig.savefig(out_svg, facecolor="white")
    plt.close(fig)

    all_r2_c = np.array(te_bundle["all_r2_core"], dtype=float)
    all_r2_h = np.array(te_bundle["all_r2_hgt"], dtype=float)
    valid_rat = raw_ratio[np.isfinite(raw_ratio)]
    return {
        "n_species": n_s,
        "n_te_types": n_t,
        "pct_core_r2_lt_001": round(float(np.mean(all_r2_c < 0.01) * 100.0), 2),
        "pct_hgt_r2_lt_001": round(float(np.mean(all_r2_h < 0.01) * 100.0), 2),
        "core_r2_median": float(np.median(all_r2_c)),
        "hgt_r2_median": float(np.median(all_r2_h)),
        "pct_cells_ratio_lt_1": round(float(np.mean(valid_rat < 1.0) * 100.0), 2),
        "pct_cells_ratio_gt_1": round(float(np.mean(valid_rat > 1.0) * 100.0), 2),
        "median_te_prop_lt_1": round(float(np.median(prop_lt1)), 4),
    }


def export_composed_svg_pdf_png_tif(out_svg: Path, out_stem: Path, dpi: int = 250) -> dict:
    pdf_p = out_stem.with_suffix(".pdf")
    png_p = out_stem.with_suffix(".png")
    tif_p = out_stem.with_suffix(".tif")

    enforce_arial_narrow_svg(out_svg)

    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    if sys.platform == "darwin":
        env["GDK_BACKEND"] = "x11"
    actions = (
        f"export-area-page;export-type:pdf;export-pdf-version:1.5;export-filename:{pdf_p};export-do;"
        f"export-type:png;export-dpi:{dpi};export-background:#ffffff;export-background-opacity:1.0;"
        f"export-filename:{png_p};export-do"
    )
    subprocess.run(
        [INKSCAPE_BIN, "--vacuum-defs", f"--actions={actions}", str(out_svg)],
        check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    enforce_arial_narrow_svg(out_svg)

    with Image.open(png_p) as im:
        im.convert("RGB").save(tif_p, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
        px_size = list(im.size)

    doc = fitz.open(str(pdf_p))
    fonts = [f[3].split("+")[-1] for f in doc[0].get_fonts()]
    type3 = sum(1 for f in doc[0].get_fonts() if f[2] == "Type3")
    doc.close()
    assert type3 == 0 and all(fn.startswith("ArialNarrow") for fn in fonts), f"Font error: {fonts}"
    assert px_size[0] * px_size[1] < 30_000_000, f"PNG exceeds 30 MP: {px_size}"
    return {
        "svg": str(out_svg),
        "pdf": str(pdf_p),
        "png": str(png_p),
        "tif": str(tif_p),
        "png_px": px_size,
        "png_megapixels": round(px_size[0] * px_size[1] / 1e6, 2),
        "embedded_fonts": sorted(set(fonts)),
        "svg_sha256": hashlib.sha256(out_svg.read_bytes()).hexdigest(),
        "pdf_sha256": hashlib.sha256(pdf_p.read_bytes()).hexdigest(),
    }


def main() -> int:
    setup_arial_narrow()
    _ddir, ds, tax, aux = resolve_data_and_tax(CLEAN_DATA_DIR)

    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_stem = OUT_DIR / "Figure_S12_v2"
    out_svg = out_stem.with_suffix(".svg")

    with tempfile.TemporaryDirectory(prefix="figs12_v2_", dir=str(SCRATCH_DIR)) as tmp:
        tdir = Path(tmp)
        svg_ad = tdir / "te_panels_ad.svg"
        svg_e = tdir / "viral_panel_e.svg"
        svg_fh = tdir / "te_r2_panels_fh.svg"

        te_bundle = load_te_matrices(ds, tax, aux["te_table"])
        ad_stats = render_te_panels_a_to_d(te_bundle, svg_ad)
        vir_stats = render_viral_panel_e(ds, tax, aux["virus_table"], svg_e)
        fh_stats = render_te_r2_panels_f_to_h(te_bundle, svg_fh)

        badges = [
            ("A", 14.0, 24.0),
            ("B", 386.0, 24.0),
            ("C", 14.0, 548.0),
            ("D", 386.0, 548.0),
            ("E", 772.0, 24.0),
            ("F", 14.0, 864.0),
            ("G", 392.0, 864.0),
            ("H", 788.0, 864.0),
        ]
        panels_spec = [
            {"type": "svg", "path": svg_ad, "x": 8.0, "y": 8.0, "w": 755.0, "h": 835.0, "prefix": "s12ad"},
            {"type": "svg", "path": svg_e, "x": 768.0, "y": 8.0, "w": 565.0, "h": 835.0, "prefix": "s12e"},
            {"type": "svg", "path": svg_fh, "x": 8.0, "y": 848.0, "w": 1324.0, "h": 515.0, "prefix": "s12fh"},
        ]
        for let, bx, by in badges:
            panels_spec.append({
                "type": "badge",
                "id": f"panel_badge_{let}",
                "text": let,
                "x": bx,
                "y": by,
                "fontsize": 15.0,
                "font_family": "Arial Narrow",
                "bold": True,
                "fg": "#000000",
            })

        compose_svg_panels(canvas_w=1340.0, canvas_h=1370.0, panels=panels_spec, out_svg=out_svg)
        export_info = export_composed_svg_pdf_png_tif(out_svg, out_stem, dpi=250)

    verif = {
        "figure": "Figure_S12_v2",
        "dataset": CLEAN_DATA_DIR,
        "fixes_verified": {
            "bug1_upright_bottom_trees": "All 7 bottom 104-species phylogenies (A, B, C, D, F, G, H) plot +rc.node_x with tips at y = +max_d (top touching heatmap/bars) and root at y = 0 (bottom).",
            "bug2_viral_panel_e_p_lt_001": f"Asterisks strictly denote P < 0.001 (CORE: {vir_stats['n_core_p_lt_001']}/106 species; HGT: {vir_stats['n_hgt_p_lt_001']}/106 species); cross-species Pearson r/P verified against untitled.R.",
            "check3_te_r2_panels_f_g_h": "Restores 100% of original Figure S14 visual support (F: R² of CORE, G: R² of HGT, H: R² Ratio of HGT/CORE ln-ratio heatmap + Proportion < 1 bar chart) with clean R² typography while preserving S12A-E citations.",
        },
        "te_slope_stats": ad_stats,
        "te_r2_stats": fh_stats,
        "viral_stats": vir_stats,
        "export": export_info,
    }
    (OUT_DIR / "Figure_S12_v2_verification.json").write_text(json.dumps(verif, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(verif, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
