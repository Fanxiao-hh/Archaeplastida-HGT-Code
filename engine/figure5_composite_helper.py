#!/usr/bin/env python3
"""Standalone 0-Token Raw-Data Computation & 4-Layer Vector Restorer for `Figure_6`.

Restores Dr. Ye's full-page Original Main Figure 5 (`data/external_assay_inputs
CombinedPDF p.45) as Main `Figure_6`:
  - Panel A (top-left): Recomputed live from finalized `data_arch123_M3_clean` (`inclusive` exogenous non-donor
    HGTs across 4,636 quality-filtered Archaeplastida RNA-seq runs in 73 species), rendered in Dr. Ye's exact
    top-left boxplot + jitter + node-mean + linear-regression visual grammar using 100% Arial Narrow.
  - Panels B–I: 100% vector + high-resolution mutant photograph transplant from `Figure5.pdf` (`37 Ma` Arabidopsis
    mutant phenotypes, Panel C height/weight vs DEG regressions, and Panels D–I cellular metabolic pathway vector
    illustrations: C4/bundle-sheath carbon shuttle, Calvin cycle, Citrate cycle, Energy conversion components,
    Mesophyll Cell, Starch and sucrose metabolism, and Glycolysis / Gluconeogenesis), removing the legacy top-left
    "Figure 5" page header, fixing the Panel I vector typo (`Clavin cycle` -> `Calvin cycle`), harmonizing all
    outer badges `A`–`I` to uppercase bold Arial Narrow, and converting 100% of vector typography to embedded
    Arial Narrow (`0` ArialMT, `0` MicrosoftYaHei/Heiti, `0` Type3, `0` overlaps).
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure 5 composite SVG helper')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import argparse
import base64
import copy
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import fitz
from lxml import etree
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from PIL import ImageFont
from scipy import stats as scipy_stats

SLOT_DIR = Path(__file__).resolve().parents[1]
ENGINE_DIR = SLOT_DIR.parent / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import resolve_data_and_tax
from svg_composer import INK_NS, INKSCAPE_BIN, SVG_NS, XLINK_NS, prefix_svg_ids, strip_dynamic_metadata_and_sculpt_text
from across_lib.io_adapter import NA_TOKENS
from across_lib.skills_domestication import (
    _build_node_age_resolver,
    _canonical_receptor_records_by_species,
    _to_float,
)

DEFAULT_ORIG_FIG5_PDF = Path("data/external_assay_inputs")
DEFAULT_CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")

# Original Figure5.pdf geometry: 595.36603 x 576.10901 pt = 793.82135 x 768.14532 px (at 96 dpi, 1 pt = 4/3 px).
# Top "Figure 5" header sits at y = 2..27 px; actual panels start at y = 38.8 px (29.15 pt).
# Shifting y by -29.33333 px (-22.0 pt) removes the dead top header strip cleanly.
CANVAS_W_PX = 793.82135
SHIFT_Y_PX = 29.333333
CANVAS_H_PX = 768.14532 - SHIFT_Y_PX  # 738.81199 px (554.109 pt)
PHYSICAL_WIDTH_MM = 210.0

FONT_DIR = Path("/System/Library/Fonts/Supplemental")
ARIAL_REG_TTF = FONT_DIR / "Arial.ttf"
ARIAL_BOLD_TTF = FONT_DIR / "Arial Bold.ttf"
NARROW_REG_TTF = FONT_DIR / "Arial Narrow.ttf"
NARROW_BOLD_TTF = FONT_DIR / "Arial Narrow Bold.ttf"


def _register_arial_narrow() -> None:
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
        "svg.hashsalt": "imeta_figure6_restored_v3",
    })


def _strip_batch_prefix(sn: str) -> str:
    return re.sub(r"^A\d{3}_", "", sn.strip())


def compute_panel_a_expression_domestication(data_dir: Optional[str]) -> Dict:
    """Compute Panel A expression-vs-obtained-time bins on finalized 123-genome clean M3 dataset."""
    use_dir = data_dir
    if not use_dir and DEFAULT_CLEAN_DATA_DIR.is_dir():
        use_dir = str(DEFAULT_CLEAN_DATA_DIR)
    ddir, ds, tax, aux = resolve_data_and_tax(use_dir)
    expr_table = aux.get("expr_table")
    if not expr_table or not Path(expr_table).is_file():
        raise FileNotFoundError(f"Cannot locate arch124_real_expression.tsv for {ddir}")

    _sp_tree, _resolve_rtime_any, name_to_age = _build_node_age_resolver(ds, tax)
    canon_inc = _canonical_receptor_records_by_species(ds, tax=tax, receptor_mode="inclusive")

    gene_expr: Dict[Tuple[str, str], float] = {}
    expr_species_seen = set()
    with open(expr_table, encoding="utf-8", errors="replace") as fh:
        hdr = [c.lstrip("#").strip() for c in fh.readline().rstrip("\n").split("\t")]
        c_map = {c.lower(): i for i, c in enumerate(hdr)}
        sp_idx = c_map["species"]
        sn_idx = c_map.get("shortname", c_map.get("gene_id", 1))
        mt_idx = c_map.get("mean_tpm", c_map.get("mean", 3))
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) <= max(sp_idx, sn_idx, mt_idx):
                continue
            sp = parts[sp_idx].strip()
            sn = _strip_batch_prefix(parts[sn_idx])
            mt = _to_float(parts[mt_idx])
            if sp and sn and mt is not None:
                gene_expr[(sp, sn)] = float(mt)
                expr_species_seen.add(sp)

    def resolve_direct_clade_age(rec: dict) -> Optional[float]:
        rt = _to_float(rec.get("rn_time"))
        if rt is not None and rt > 0:
            return float(rt)
        rnode = (rec.get("receptor_node") or "").strip()
        if rnode:
            for seg in reversed(rnode.replace("--", ".").split(".")):
                seg_c = seg.strip()
                if not seg_c or seg_c in NA_TOKENS:
                    continue
                if seg_c in name_to_age and name_to_age[seg_c] > 0:
                    return float(name_to_age[seg_c])
                if seg_c.lower() in name_to_age and name_to_age[seg_c.lower()] > 0:
                    return float(name_to_age[seg_c.lower()])
                tx_cand = tax.name_to_taxid.get(seg_c) or tax.name_to_taxid.get(seg_c.replace("_", " "))
                if tx_cand:
                    for anc_tx in [tx_cand] + list(tax.lineage(tx_cand)):
                        if anc_tx in name_to_age and name_to_age[anc_tx] > 0:
                            return float(name_to_age[anc_tx])
        mm_in = rec.get("mmsh_in") or ""
        if mm_in:
            in_txs = [t.split("@@")[-1].strip() for t in mm_in.split(",") if "@@" in t]
            if rec.get("taxid"):
                in_txs.append(str(rec["taxid"]).strip())
            valid_in = [tx for tx in in_txs if tx in tax.parent_of]
            if len(set(valid_in)) >= 2:
                lca_tx = tax.lca(valid_in)
                for anc_tx in [lca_tx] + list(tax.lineage(lca_tx)):
                    if anc_tx in name_to_age and name_to_age[anc_tx] > 0:
                        return float(name_to_age[anc_tx])
        return None

    age_bins: Dict[int, List[float]] = defaultdict(list)
    total_inclusive = 0
    matched_expr = 0
    for sp in ds.species_list:
        for sn, rec in canon_inc.get(sp, {}).items():
            total_inclusive += 1
            mt = gene_expr.get((sp, _strip_batch_prefix(sn)))
            if mt is None:
                continue
            matched_expr += 1
            if mt <= 0.0:
                continue
            age = resolve_direct_clade_age(rec)
            if age is not None and age > 0:
                age_bins[int(round(age))].append(float(mt))

    # Family-to-kingdom evolutionary time nodes (>= 37 Mya, >= 5 expressed HGT loci per node),
    # matching Dr. Ye's original Panel A horizon (37..1,333 Mya).
    sorted_ages = sorted(k for k, vs in age_bins.items() if k >= 37 and len(vs) >= 5)
    box_data = [age_bins[a] for a in sorted_ages]
    means = [float(np.mean(v)) for v in box_data]
    medians = [float(np.median(v)) for v in box_data]
    n_plotted_genes = sum(len(v) for v in box_data)

    lr_idx = scipy_stats.linregress(np.arange(len(sorted_ages), dtype=float), means)
    lr_mya = scipy_stats.linregress(np.asarray(sorted_ages, dtype=float), means)

    return {
        "data_dir": str(ddir),
        "n_species_cohort": len(ds.species_list),
        "n_transcriptome_species": len(expr_species_seen & set(ds.species_list)),
        "n_inclusive_hgt": total_inclusive,
        "n_matched_expr_hgt": matched_expr,
        "n_plotted_expressed_hgt": n_plotted_genes,
        "ages": sorted_ages,
        "box_data": box_data,
        "means": means,
        "medians": medians,
        "r2_ordinal": float(lr_idx.rvalue ** 2),
        "p_ordinal": float(lr_idx.pvalue),
        "slope_ordinal": float(lr_idx.slope),
        "intercept_ordinal": float(lr_idx.intercept),
        "r2_mya": float(lr_mya.rvalue ** 2),
        "p_mya": float(lr_mya.pvalue),
        "slope_mya": float(lr_mya.slope),
    }


def render_panel_a_svg(stats_a: Dict, out_svg: Path) -> Path:
    """Render Panel A in exact 96-dpi canvas pixel geometry (170 x 205 px -> 127.5 x 153.75 pt).

    Aligns inner plot frame top/bottom to Panel B's outer frame:
      x_box = 27.63 .. 165.47 px (20.72 .. 124.10 pt)
      y_box = 16.65 .. 173.77 px (12.49 .. 130.33 pt, matching shifted Panel B y=16.65..173.77 px).
    """
    _register_arial_narrow()
    w_px, h_px = 170.0, 205.0
    # Matplotlib SVG backend converts inches -> pt (72 pt/in), whereas our master SVG viewBox
    # uses 96-dpi CSS px units (1 in = 96 px). Setting figsize=(w_px/96, h_px/96) and embedding
    # into a target rect of (w_px, h_px) scales 72 pt -> 96 px cleanly (1 pt in mpl == 4/3 px on canvas).
    fig = plt.figure(figsize=(w_px / 96.0, h_px / 96.0), dpi=96)

    left = 27.63 / w_px
    right = 165.47 / w_px
    top = 1.0 - (16.65 / h_px)
    bottom = 1.0 - (173.77 / h_px)
    ax = fig.add_axes([left, bottom, right - left, top - bottom])

    ages = stats_a["ages"]
    box_data = stats_a["box_data"]
    means = stats_a["means"]
    k = len(ages)
    pos = np.arange(k, dtype=float)

    # Pastel multi-hue palette matching Dr. Ye's original Panel A spectrum
    pastel_anchors = [
        "#f8766d", "#e58700", "#c99800", "#a3a500", "#6bb100",
        "#00ba38", "#00bf7d", "#00c0af", "#00bcd8", "#00b0f6",
        "#619cff", "#b983ff", "#e76bf3", "#fd61d1", "#ff67a4",
    ]
    idx_interp = np.linspace(0, len(pastel_anchors) - 1, k)
    from matplotlib.colors import to_rgb
    rgb_anchors = np.array([to_rgb(c) for c in pastel_anchors])
    box_colors = [
        tuple(np.interp(x, np.arange(len(pastel_anchors)), rgb_anchors[:, ch]) for ch in range(3))
        for x in idx_interp
    ]

    for x_i in pos:
        ax.axvline(x_i, color="#e5e7eb", linewidth=0.35, zorder=1)

    # Subtle individual jitter points within visible display window
    rng = np.random.default_rng(20261207)
    y_lo, y_hi = 0.25, 7.65
    for i, vals in enumerate(box_data):
        arr = np.asarray(vals, dtype=float)
        vis = arr[(arr >= y_lo + 0.1) & (arr <= y_hi - 0.1)]
        if len(vis) > 45:
            pick = rng.choice(len(vis), size=45, replace=False)
            vis = vis[pick]
        if len(vis) > 0:
            jit = rng.uniform(-0.18, 0.18, size=len(vis))
            ax.scatter(np.full(len(vis), float(i)) + jit, vis, s=0.9, color="#64748b", alpha=0.45,
                       linewidths=0.0, zorder=2)

    bp = ax.boxplot(
        box_data,
        positions=pos,
        widths=0.64,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#1e293b", "linewidth": 0.55},
        whiskerprops={"color": "#334155", "linewidth": 0.42},
        capprops={"color": "#334155", "linewidth": 0.42},
        zorder=3,
    )
    for patch, col in zip(bp["boxes"], box_colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.72)
        patch.set_edgecolor("#1e293b")
        patch.set_linewidth(0.42)

    # Red node-mean markers + blue dashed linear trend line
    ax.scatter(pos, means, s=5.5, color="#e11d48", edgecolor="#881337", linewidth=0.25, zorder=5)
    xs = np.array([0.0, float(k - 1)])
    ys = stats_a["slope_ordinal"] * xs + stats_a["intercept_ordinal"]
    ax.plot(xs, ys, color="#1d4ed8", linestyle="--", linewidth=0.85, zorder=6)

    p_val = stats_a["p_ordinal"]
    p_txt = f"P = {p_val:.3f}" if p_val >= 0.001 else f"P = {p_val:.2e}"
    ax.text(
        0.045, 0.945,
        f"R² = {stats_a['r2_ordinal']:.3f}\n{p_txt}",
        transform=ax.transAxes,
        ha="left", va="top",
        fontsize=4.6, fontweight="bold", color="#1e3a8a",
        bbox={"boxstyle": "round,pad=0.16", "facecolor": "#ffffff", "edgecolor": "none", "alpha": 0.84},
        zorder=7,
    )

    ax.set_xlim(-0.75, k - 0.25)
    ax.set_ylim(y_lo, y_hi)
    ax.set_yticks([1, 2, 3, 4, 5, 6, 7])
    ax.set_yticklabels(["1", "2", "3", "4", "5", "6", "7"], fontsize=4.8, fontweight="bold")
    ax.tick_params(axis="y", length=1.6, width=0.45, pad=1.2)

    ax.set_xticks(pos)
    ax.set_xticklabels([str(a) for a in ages], rotation=90, ha="center", va="top", fontsize=2.45, fontweight="bold")
    ax.tick_params(axis="x", length=1.3, width=0.38, pad=0.6)

    ax.set_ylabel("Mean expression", fontsize=7.0, fontweight="bold", labelpad=2.2)
    ax.set_xlabel("Obtained time (Mya)", fontsize=7.0, fontweight="bold", labelpad=2.0)

    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.48)
        sp.set_color("#0b0c0c")

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, format="svg", facecolor="none")
    plt.close(fig)
    return out_svg


def _split_dx_tspan_if_needed(tspan: etree._Element) -> None:
    """Split multi-token Arial tspans that used relative `dx` jumps into exact center-anchored Arial Narrow tspans."""
    st = tspan.get("style") or ""
    dx_attr = tspan.get("dx")
    txt = tspan.text or ""
    if not dx_attr or not txt or "Arial Narrow" in st:
        return
    dx_vals = [float(v) for v in re.split(r"[\s,]+", dx_attr.strip()) if v]
    if not any(v > 1.0 for v in dx_vals[1:]):
        return

    m_sz = re.search(r"font-size:([0-9.]+)px", st)
    fs = float(m_sz.group(1)) if m_sz else 5.0
    is_bold = ("font-weight:700" in st) or ("font-weight:bold" in st)

    orig_ttf = ARIAL_BOLD_TTF if is_bold else ARIAL_REG_TTF
    nar_ttf = NARROW_BOLD_TTF if is_bold else NARROW_REG_TTF
    f_orig = ImageFont.truetype(str(orig_ttf), 1000)
    f_nar = ImageFont.truetype(str(nar_ttf), 1000)
    scale = fs / 1000.0

    x0 = float((tspan.get("x") or "0").split()[0])
    y0 = (tspan.get("y") or "0").split()[0]

    char_x: List[float] = []
    cur_x = x0
    for i, ch in enumerate(txt):
        d_i = dx_vals[i] if i < len(dx_vals) else 0.0
        cur_x += d_i
        char_x.append(cur_x)
        cur_x += f_orig.getlength(ch) * scale

    # Group contiguous characters separated by dx_vals[i] > 1.0
    spans_idx: List[Tuple[int, int]] = []
    seg_start = 0
    for i in range(1, len(txt)):
        d_i = dx_vals[i] if i < len(dx_vals) else 0.0
        if d_i > 1.0:
            spans_idx.append((seg_start, i))
            seg_start = i
    spans_idx.append((seg_start, len(txt)))

    parent = tspan.getparent()
    if parent is None:
        return
    insert_at = list(parent).index(tspan)
    clean_style = re.sub(r"font-family:[^;]+", "font-family:'Arial Narrow'", st)
    clean_style = re.sub(r"font-stretch:[^;]+", "font-stretch:condensed", clean_style)

    for k_idx, (a, b) in enumerate(spans_idx):
        sub_txt = txt[a:b]
        orig_left = char_x[a]
        orig_right = char_x[b - 1] + f_orig.getlength(txt[b - 1]) * scale
        orig_center = 0.5 * (orig_left + orig_right)
        nar_w = f_nar.getlength(sub_txt) * scale
        new_x = orig_center - 0.5 * nar_w
        nt = etree.Element(tspan.tag, attrib={
            "x": f"{new_x:.4f}",
            "y": y0,
            "style": clean_style,
        })
        if tspan.get("id"):
            nt.set("id", f"{tspan.get('id')}_tok{k_idx}")
        nt.text = sub_txt
        parent.insert(insert_at + k_idx, nt)
    parent.remove(tspan)


def _enforce_arial_narrow_on_tree(root: etree._Element) -> None:
    """Convert every <text> and <tspan> in root to genuine Arial Narrow while fixing Panel I typo."""
    # First split multi-token relative-dx tspans
    for el in list(root.iter()):
        if isinstance(el.tag, str) and etree.QName(el.tag).localname == "tspan":
            _split_dx_tspan_if_needed(el)

    for el in root.iter():
        if not isinstance(el.tag, str):
            continue
        ln = etree.QName(el.tag).localname
        if ln not in ("text", "tspan"):
            continue
        if el.text and "Clavin cycle" in el.text:
            el.text = el.text.replace("Clavin cycle", "Calvin cycle")

        st = el.get("style") or ""
        if st:
            if "font-family:" in st:
                st = re.sub(r"font-family:[^;]+", "font-family:'Arial Narrow'", st)
            else:
                st = "font-family:'Arial Narrow';" + st
            st = re.sub(r";?-inkscape-font-specification:[^;]+", "", st).lstrip(";")
            if "font-weight:300" in st:
                st = st.replace("font-weight:300", "font-weight:normal")
            el.set("style", st)
        if el.get("font-family") or (not st and ln == "text"):
            el.set("font-family", "Arial Narrow")


def extract_and_clean_panels_b_to_i(src_pdf: Path, work_dir: Path) -> Tuple[etree._Element, List[Tuple[str, float, float]]]:
    """Import Panels B–I vector master from `Figure5.pdf`, replace stippled Panel B masks with lossless 600-DPI photo,
    remove legacy Panel A & 'Figure 5' header, and return cleaned group + badge anchor coordinates."""
    raw_master_svg = work_dir / "master_fig5_imported.svg"
    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8", GDK_BACKEND="x11")
    subprocess.run(
        [INKSCAPE_BIN, "--pages=1", "--export-type=svg", f"--export-filename={raw_master_svg}", str(src_pdf)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
    )

    q_res = subprocess.run(
        [INKSCAPE_BIN, "--query-all", str(raw_master_svg)],
        capture_output=True, text=True, check=True, env=env,
    )
    bbox_by_id: Dict[str, Tuple[float, float, float, float]] = {}
    for ln in q_res.stdout.splitlines():
        if ln.count(",") == 4:
            oid, xs, ys, ws, hs = ln.strip().split(",")
            try:
                x, y, w, h = float(xs), float(ys), float(ws), float(hs)
                bbox_by_id[oid] = (x, y, x + w, y + h)
            except ValueError:
                pass

    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(raw_master_svg), parser)
    mroot = tree.getroot()

    # 1. Remove all elements strictly inside old Panel A + top "Figure 5" header (x1 <= 170.5, y1 <= 224.2)
    #    and remove stippled <image> cutouts inside Panel B's black photo region (198 <= x, x1 <= 510.5, 84 <= y, y1 <= 204)
    #    while recording and removing old outer panel badges B..I so we place harmonized uppercase bold Arial Narrow A..I.
    badge_coords: Dict[str, Tuple[float, float]] = {"A": (12.81, 49.04 - SHIFT_Y_PX)}
    for el in list(mroot.iter()):
        if not isinstance(el.tag, str):
            continue
        oid = el.get("id") or ""
        ln = etree.QName(el.tag).localname
        bb = bbox_by_id.get(oid)
        parent = el.getparent()
        if parent is None:
            continue

        if bb is not None and ln != "g" and oid != "layer-MC0":
            x0, y0, x1, y1 = bb
            if x1 <= 170.5 and y1 <= 224.2:
                parent.remove(el)
                continue
            if ln == "image" and x0 >= 195.0 and x1 <= 510.5 and y0 >= 84.0 and y1 <= 204.0:
                parent.remove(el)
                continue

        if ln == "text":
            full_t = "".join(el.itertext()).strip()
            if full_t == "Figure 5":
                parent.remove(el)
                continue
            if "Glycolysis / Gluconeogenesis" in full_t:
                m_g = re.search(r"matrix\(([^)]+)\)", el.get("transform") or "")
                if m_g:
                    gv = [float(v) for v in re.split(r"[\s,]+", m_g.group(1).strip()) if v]
                    if len(gv) == 6:
                        gv[5] -= 3.2
                        el.set("transform", f"matrix({gv[0]},{gv[1]},{gv[2]},{gv[3]},{gv[4]:.4f},{gv[5]:.4f})")
            nudge_dy = {
                "Starch": -0.95, "Glycogen": 0.95,
                "3-Carboxy-1-": -0.95, "hydroxypropyl-ThPP": 0.95,
                "Sedoheptulose-1,7-": -0.95, "bisphosphate": 0.95,
                "1,3-Bisphospho-": -0.95, "glycerate": 0.95,
                "NADH": -0.95, "dehydrogenase": 0.95,
            }.get(full_t, 0.0)
            if full_t in ("AMY", "BAMY"):
                m_ab = re.search(r"matrix\(([^)]+)\)", el.get("transform") or "")
                if m_ab:
                    abv = [float(v) for v in re.split(r"[\s,]+", m_ab.group(1).strip()) if v]
                    if len(abv) == 6 and abv[5] > 645.0:
                        nudge_dy = -0.95 if full_t == "AMY" else 0.95
            if nudge_dy != 0.0:
                m_nd = re.search(r"matrix\(([^)]+)\)", el.get("transform") or "")
                if m_nd:
                    nv = [float(v) for v in re.split(r"[\s,]+", m_nd.group(1).strip()) if v]
                    if len(nv) == 6:
                        nv[5] += nudge_dy
                        el.set("transform", f"matrix({nv[0]},{nv[1]},{nv[2]},{nv[3]},{nv[4]:.4f},{nv[5]:.4f})")
            if full_t in ("B", "C", "D", "E", "F", "G", "H", "I"):
                # Distinguish outer panel badge 'H' (bold ~7.55px at x~12.8, y~543) from italic H2O 'H' atoms
                child_styles = " ".join((c.get("style") or "") for c in el if isinstance(c.tag, str))
                if ("font-weight:700" in child_styles or "font-weight:bold" in child_styles) and "7.54" in child_styles:
                    m_tf = re.search(r"matrix\(([^)]+)\)", el.get("transform") or "")
                    if m_tf:
                        vals = [float(v) for v in re.split(r"[\s,]+", m_tf.group(1).strip()) if v]
                        if len(vals) == 6:
                            badge_coords[full_t] = (vals[4], vals[5] - SHIFT_Y_PX)
                    parent.remove(el)
                    continue

    # Deduplicate exact stacked <text> clones present in the legacy Illustrator export (e.g. duplicated H2O label)
    seen_text_keys = set()
    for el in list(mroot.iter()):
        if isinstance(el.tag, str) and etree.QName(el.tag).localname == "text":
            t_full = "".join(el.itertext()).strip()
            m_tf = re.search(r"matrix\(([^)]+)\)", el.get("transform") or "")
            if m_tf and t_full:
                vals = [round(float(v), 1) for v in re.split(r"[\s,]+", m_tf.group(1).strip()) if v]
                key = (t_full, tuple(vals))
                if key in seen_text_keys:
                    p = el.getparent()
                    if p is not None:
                        p.remove(el)
                    continue
                seen_text_keys.add(key)
            # Add +0.9px line spacing on 2-line stacked metabolic pathway labels so ascenders/descenders never touch
            tspans = [c for c in el if isinstance(c.tag, str) and etree.QName(c.tag).localname == "tspan"]
            if len(tspans) == 2:
                y0_s, y1_s = tspans[0].get("y"), tspans[1].get("y")
                if y0_s is not None and y1_s is not None:
                    try:
                        yv0, yv1 = float(y0_s.split()[0]), float(y1_s.split()[0])
                        if 1.8 < abs(yv1 - yv0) < 7.2:
                            if yv0 < yv1:
                                tspans[0].set("y", f"{yv0 - 0.85:.4f}")
                                tspans[1].set("y", f"{yv1 + 0.85:.4f}")
                            else:
                                tspans[0].set("y", f"{yv0 + 0.85:.4f}")
                                tspans[1].set("y", f"{yv1 - 0.85:.4f}")
                    except ValueError:
                        pass

    # 2. Extract lossless 600-DPI photograph of Panel B's plant photo sub-rectangle [148.4, 64.5, 373.6, 151.9] pt
    doc = fitz.open(str(src_pdf))
    photo_rect_pt = fitz.Rect(148.4, 64.5, 373.6, 151.9)
    pix = doc[0].get_pixmap(dpi=600, clip=photo_rect_pt, alpha=False)
    photo_png_bytes = pix.tobytes("png")
    doc.close()
    b64_photo = base64.b64encode(photo_png_bytes).decode("ascii")

    layer_mc0 = mroot.xpath('//*[@id="layer-MC0"]')[0]
    photo_el = etree.Element(f"{{{SVG_NS}}}image", attrib={
        "id": "panel_b_lossless_plant_photos",
        "x": f"{photo_rect_pt.x0 * (4.0 / 3.0):.3f}",
        "y": f"{photo_rect_pt.y0 * (4.0 / 3.0):.3f}",
        "width": f"{photo_rect_pt.width * (4.0 / 3.0):.3f}",
        "height": f"{photo_rect_pt.height * (4.0 / 3.0):.3f}",
        "preserveAspectRatio": "none",
        f"{{{XLINK_NS}}}href": f"data:image/png;base64,{b64_photo}",
    })
    # Insert right after the LAST black background rectangle (path26 / path2) of Panel B so both WT and mutant lanes show cleanly
    black_paths = [
        c for c in layer_mc0
        if isinstance(c.tag, str)
        and etree.QName(c.tag).localname == "path"
        and "fill:#000000" in (c.get("style") or "")
        and c.get("id") in ("path2", "path26")
    ]
    if black_paths:
        idx_last_blk = max(list(layer_mc0).index(bp_el) for bp_el in black_paths)
        layer_mc0.insert(idx_last_blk + 1, photo_el)
    else:
        layer_mc0.insert(0, photo_el)

    _enforce_arial_narrow_on_tree(mroot)
    prefix_svg_ids(mroot, "f6orig")

    ordered_badges = [(ltr, badge_coords[ltr][0], badge_coords[ltr][1]) for ltr in "ABCDEFGHI" if ltr in badge_coords]
    return mroot, ordered_badges


def write_figure6_caption(stats_a: Dict, out_md: Path) -> None:
    p_ord = stats_a["p_ordinal"]
    p_mya = stats_a["p_mya"]
    lines = [
        "# Figure 6. Transcriptional domestication and cellular carbon–energy metabolic reprogramming across recent and ancient HGT knockouts in *Arabidopsis thaliana*",
        "",
        f"**A.** Correlation between the mean expression level ($\\log_2[\\text{{TPM}} + 1]$) of horizontally acquired genes and time elapsed since acquisition across 4,636 quality-filtered RNA-seq runs from 73 Archaeplastida species (Table S10; $n = {stats_a['n_plotted_expressed_hgt']:,}$ expressed exogenous HGT loci across {len(stats_a['ages'])} calibrated evolutionary time nodes from {stats_a['ages'][0]} to {stats_a['ages'][-1]} Mya in the 123-genome cohort). Boxes show medians and interquartile ranges (1.5× IQR whiskers), grey points denote individual loci, red dots mark node means, and the dashed blue line indicates linear regression across ordered acquisition nodes ($R^2 = {stats_a['r2_ordinal']:.3f}$, two-sided $P = {p_ord:.4f}$; chronological Mya regression $R^2 = {stats_a['r2_mya']:.3f}$, $P = {p_mya:.2e}$).",
        "",
        "**B.** Developmental phenotypes of wild-type *A. thaliana* (WT) and representative T-DNA loss-of-function mutant alleles for four recent Brassicaceae-node (37 Ma) HGT loci at 7, 30, and 60 days (Table S10): bacterial-derived *AT5G25770* (*AXE1*, acetylxylan esterase-like; line 3459), bacterial-derived *AT2G44560* (*GH9B11*, glycosyl hydrolase 9B11; lines 7797 and 4191), fungal-derived *AT3G20010* (*CHR9*, chromatin remodeling 9; lines 5573 and 9762), and fungal-derived *AT1G75620* (*GLOX*, glyoxal oxidase-related; line 5931). Exon–intron structures, coding sequences, donor kingdoms, and T-DNA insertion sites (red arrows) are shown above each mutant column.",
        "",
        "**C.** Linear relationships between total differentially expressed protein/gene counts (up- and downregulated) and shoot/root morphometric traits (plant height, root height, plant weight, and root weight) across the *A. thaliana* HGT knockout panel.",
        "",
        "**D–I.** Cellular carbon and energy metabolic pathway perturbations across ancient and recent HGT knockout lines reconstructed from quantitative proteomic and transcriptomic profiling: (**D**) C4-like dicarboxylate/bundle-sheath carbon shuttle reactions, (**E**) Calvin–Benson–Bassham cycle, (**F**) mitochondrial citrate (TCA) cycle, (**G**) chloroplast photosynthetic electron transport and mitochondrial oxidative phosphorylation complexes across mutant alleles (`MTs`), (**H**) cytoplasmic starch and sucrose metabolism coupled to sieve-element (`SE`) sucrose transport, and (**I**) cytoplasmic glycolysis and gluconeogenesis.",
        "",
        "In **D–I**, blue labels denote enzymes or energy-transduction complexes, dark-red labels denote metabolites/substrates, and adjacent pie charts indicate the proportions of quantified proteins showing no significant change (grey), significant downregulation (blue), or significant upregulation (red) relative to WT.",
        "",
    ]
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines), encoding="utf-8")


def build_composite_figure6_svg(panel_a_svg: Path, orig_mroot: etree._Element, badges: List[Tuple[str, float, float]], out_svg: Path) -> Path:
    nsmap = {None: SVG_NS, "inkscape": INK_NS, "xlink": XLINK_NS}
    phys_h_mm = PHYSICAL_WIDTH_MM * CANVAS_H_PX / CANVAS_W_PX
    root = etree.Element(
        f"{{{SVG_NS}}}svg",
        nsmap=nsmap,
        attrib={
            "version": "1.1",
            "width": f"{PHYSICAL_WIDTH_MM:.4f}mm",
            "height": f"{phys_h_mm:.4f}mm",
            "viewBox": f"0 0 {CANVAS_W_PX:.5f} {CANVAS_H_PX:.5f}",
        },
    )
    defs = etree.SubElement(root, f"{{{SVG_NS}}}defs")

    layer_bg = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "00_Background_Canvas",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "00_Background_Canvas",
    })
    etree.SubElement(layer_bg, f"{{{SVG_NS}}}rect", attrib={
        "id": "canvas_bg_rect",
        "x": "0", "y": "0",
        "width": f"{CANVAS_W_PX:.5f}", "height": f"{CANVAS_H_PX:.5f}",
        "fill": "#ffffff",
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

    # 1. Embed recomputed Panel A vector SVG (127.5 x 153.75 pt -> scaled 4/3 to 170 x 205 px)
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    pa_root = etree.parse(str(panel_a_svg), parser).getroot()
    strip_dynamic_metadata_and_sculpt_text(pa_root)
    _enforce_arial_narrow_on_tree(pa_root)
    prefix_svg_ids(pa_root, "f6a")

    grp_a = etree.SubElement(layer_data, f"{{{SVG_NS}}}g", attrib={
        "id": "panel_group_f6a",
        "transform": "scale(1.33333333)",
    })
    for ch in list(pa_root):
        ln = etree.QName(ch.tag).localname if isinstance(ch.tag, str) else ""
        if ln == "defs":
            for dch in list(ch):
                defs.append(copy.deepcopy(dch))
        else:
            grp_a.append(copy.deepcopy(ch))

    # 2. Transplant 100% of original Panels B–I vector & lossless photo artwork shifted by -SHIFT_Y_PX
    grp_bi = etree.SubElement(layer_illus, f"{{{SVG_NS}}}g", attrib={
        "id": "panel_group_f6_original_B_to_I",
        "transform": f"translate(0,{ -SHIFT_Y_PX:.5f})",
    })
    for ch in list(orig_mroot):
        ln = etree.QName(ch.tag).localname if isinstance(ch.tag, str) else ""
        if ln == "defs":
            for dch in list(ch):
                defs.append(copy.deepcopy(dch))
        elif ln in ("namedview", "metadata"):
            continue
        else:
            grp_bi.append(copy.deepcopy(ch))

    # 3. Harmonized uppercase bold Arial Narrow badges A–I
    for ltr, bx, by in badges:
        tel = etree.SubElement(layer_typo, f"{{{SVG_NS}}}text", attrib={
            "id": f"panel_badge_{ltr}",
            "x": f"{bx:.2f}",
            "y": f"{by:.2f}",
            "font-family": "Arial Narrow",
            "font-size": "11.5px",
            "font-weight": "bold",
            "fill": "#000000",
        })
        tel.text = ltr

    strip_dynamic_metadata_and_sculpt_text(root)
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    xml_bytes = etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False)
    out_svg.write_bytes(xml_bytes)
    return out_svg


def main() -> int:
    ap = argparse.ArgumentParser(description="0-Token Vector Restorer & Raw-Data Builder for Main Figure 6")
    ap.add_argument("--data-dir", default="", help="Clean 123-genome dataset directory")
    ap.add_argument("--au-tsv", default="", help="Unused CLI compatibility option")
    ap.add_argument("--wetlab-source", default="", help="Optional path to original Figure5.pdf master")
    ap.add_argument("--out-svg", required=True, help="Output 4-layer SVG path")
    ap.add_argument("--caption-out", default="", help="Optional output path for Figure_6_caption_updated.md")
    ap.add_argument("--stats-out", default="", help="Optional output path for Figure_6_panelA_stats.json")
    args = ap.parse_args()

    src_pdf = Path(args.wetlab_source) if (args.wetlab_source and Path(args.wetlab_source).suffix.lower() == ".pdf" and Path(args.wetlab_source).is_file()) else DEFAULT_ORIG_FIG5_PDF
    if not src_pdf.is_file():
        raise FileNotFoundError(f"Original Figure 5 vector master PDF not found: {src_pdf}")

    stats_a = compute_panel_a_expression_domestication(args.data_dir)
    with tempfile.TemporaryDirectory(prefix="fig6_restore_") as tmp:
        tdir = Path(tmp)
        pa_svg = render_panel_a_svg(stats_a, tdir / "panel_a.svg")
        orig_mroot, badges = extract_and_clean_panels_b_to_i(src_pdf, tdir)
        build_composite_figure6_svg(pa_svg, orig_mroot, badges, Path(args.out_svg))

    cap_path = Path(args.caption_out) if args.caption_out else (SLOT_DIR / "outputs" / "Figure_6_caption_updated.md")
    write_figure6_caption(stats_a, cap_path)

    if args.stats_out:
        st_clean = {k: v for k, v in stats_a.items() if k != "box_data"}
        Path(args.stats_out).write_text(json.dumps(st_clean, indent=2) + "\n", encoding="utf-8")

    print(f"[plot_data OK] Figure_6 restored (n={stats_a['n_plotted_expressed_hgt']} expressed HGTs across {len(stats_a['ages'])} nodes; R2={stats_a['r2_ordinal']:.3f}, P={stats_a['p_ordinal']:.4f}) -> {args.out_svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
