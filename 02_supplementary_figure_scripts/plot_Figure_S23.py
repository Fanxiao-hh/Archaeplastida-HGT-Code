#!/usr/bin/env python3
"""Build v2 of `Figure_S_Abiotic_Stress_AHK5_ETR2` (Exact ISO A4 210.00 x 297.00 mm):
  - Enlarged Panel A (74.0 x 74.8 mm, ~3.8x larger area than v1) paired with Top-Right Genotype Legend + Panel B.
  - Side-by-side (`并列排`) Panels E (Control, 60 d side view) and F (Control vs 30 °C top view) with matched
    studio-black headroom and identical 84.4 x 37.6 mm column-filling frames.
  - Razor-sharp vertical alignment of left badges (A, C, E, G, I) and right badges (B, D, F, H, J),
    100% embedded Arial Narrow (`Type3 == 0`), calibrated vector scale bars (`1 cm`, `5 cm`), and `0` text overlaps.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S23: Arabidopsis ahk5 (AT5G10720) and etr2 (AT3G23150) 7-regime abiotic stress phenotypes and morphometrics.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S23.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import shutil
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from PIL import Image

V6_DIR = Path("data/imeta_revision_inputs")
sys.path.insert(0, str(V6_DIR))

import plot_Figure_4 as b4
import plot_figure7_abiotic_stress as pf7


def get_matched_oth_photos() -> Dict[str, Tuple[Image.Image, float]]:
    """Extract WT | ahk5 | etr2 photos with studio-black top headroom added to Photo E
    prior to column stitching so E and F share the exact 2.2454:1 aspect ratio side-by-side."""
    with tempfile.TemporaryDirectory(prefix="photo_v2_") as tmp:
        im0, im1, im2 = pf7.extract_photo_plates(b4.STRESS_PDF_PATH, Path(tmp))

    b0 = [(0, 359), (365, 724), (730, 1089), (1095, 1454), (1460, 1820)]
    b1 = [(0, 713), (722, 1436), (1445, 2158), (2167, 2881), (2890, 3604)]
    b2 = [(0, 690), (697, 1387), (1395, 2085), (2092, 2782), (2789, 3479)]

    seedling_im = b4.slice_genotype_photo(im0, b0, [0, 3, 4], sep_px=6)
    heat_im = b4.slice_genotype_photo(im2, b2, [0, 3, 4], sep_px=8)

    # Match Photo E aspect ratio (w=2159) to Photo F (2086 x 929 -> target h = round(2159 * 929 / 2086) = 962 px)
    arr1 = np.asarray(im1.convert("RGB"))
    target_h1 = int(round(2159.0 * heat_im.size[1] / float(heat_im.size[0])))
    pad_top = max(0, target_h1 - arr1.shape[0])
    if pad_top > 0:
        # Sample dark studio backdrop color (RGB ~ 2,2,2) from non-separator interior top pixels
        bg_rgb = np.median(arr1[:6, 20:300, :], axis=(0, 1)).astype(np.uint8)
        top_pad = np.broadcast_to(bg_rgb, (pad_top, arr1.shape[1], 3)).copy()
        arr1_padded = np.concatenate([top_pad, arr1], axis=0)
        im1_padded = Image.fromarray(arr1_padded)
    else:
        im1_padded = im1

    pot60_im = b4.slice_genotype_photo(im1_padded, b1, [0, 3, 4], sep_px=9)

    return {
        "oth_seedling": (seedling_im, 65.30),
        "oth_pot_60d": (pot60_im, 142.45),
        "oth_pot_heat": (heat_im, 117.39),
    }


def build_supp_v2(out_svg: Path) -> Dict:
    b4.register_arial_narrow()
    bundle = pf7.load_abiotic_excel(b4.XLSX_PATH)
    photos = get_matched_oth_photos()
    rng = np.random.default_rng(20261208)

    w_in = b4.A4_W_MM / 25.4   # 8.2677 in (210.0 mm)
    h_in = b4.A4_H_MM / 25.4   # 11.6929 in (297.0 mm)
    fig = plt.figure(figsize=(w_in, h_in), dpi=300)

    # Top-Right Genotype Legend (sits cleanly above Panel B; Col 2 = etr2 [MT-7734, orange], Col 3 = ahk5 [MT-5824, crimson])
    oth_fill_swapped = {"WT": b4.OTH_FILL["WT"], "ETR2": b4.OTH_FILL["AHK5"], "AHK5": b4.OTH_FILL["ETR2"]}
    oth_edge_swapped = {"WT": b4.OTH_EDGE["WT"], "ETR2": b4.OTH_EDGE["AHK5"], "AHK5": b4.OTH_EDGE["ETR2"]}
    legend_handles = [
        Patch(facecolor=oth_fill_swapped["WT"], edgecolor=oth_edge_swapped["WT"], linewidth=0.85, label="WT (Col-0)"),
        Patch(facecolor=oth_fill_swapped["ETR2"], edgecolor=oth_edge_swapped["ETR2"], linewidth=0.85, label="$\\it{etr2}$ (AT3G23150)"),
        Patch(facecolor=oth_fill_swapped["AHK5"], edgecolor=oth_edge_swapped["AHK5"], linewidth=0.85, label="$\\it{ahk5}$ (AT5G10720)"),
    ]
    fig.legend(
        handles=legend_handles, loc="upper right", ncol=3, frameon=True,
        facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.0,
        title="Genotype", title_fontsize=8.1,
        handlelength=1.25, handletextpad=0.45, columnspacing=0.95,
        bbox_to_anchor=(0.972, 0.988),
    )

    geno_lbls = [("WT", False), ("etr2", True), ("ahk5", True)]

    x_left = 0.084
    x_right = 0.564
    col_w = 0.402

    # --- Row 1: Large Panel A (74.0 x 74.8 mm) on Left + Panel B on Right ---
    im_s, bar_s = photos["oth_seedling"]
    a_h = 0.252                                              # 74.84 mm
    a_w = (a_h * b4.A4_H_MM) * (im_s.size[0] / im_s.size[1]) / b4.A4_W_MM  # 0.3525 (74.02 mm)
    # Center Panel A nicely inside the left column [0.084, 0.486] -> x0 = 0.084 + (0.402 - 0.3525)/2 = 0.1088
    ax_a = fig.add_axes([x_left + 0.5 * (col_w - a_w), 0.727, a_w, a_h])
    b4.draw_photo_with_calibrated_bar(
        ax_a, im_s, geno_lbls,
        [(0.17, "Control"), (0.50, "3% NaCl"), (0.83, "Heavy metal")],
        bar_s, "1 cm", geno_fs=8.8, row_fs=8.2, bar_fs=7.6,
    )

    treat_ctrl_map = dict(b4.TREAT_FULL, Control="Ctrl")

    ax_b = fig.add_axes([x_right, 0.727, col_w, 0.172])
    b4.draw_3geno_stress_boxplot(
        ax_b, bundle, "seedling", "主根长_mm", "Primary root length (mm)",
        ["WT", "ETR2", "AHK5"], oth_fill_swapped, oth_edge_swapped, treat_ctrl_map, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )

    # --- Row 2: Panel C (Lateral roots) + Panel D (Shoot area) ---
    ax_c = fig.add_axes([x_left, 0.550, col_w, 0.134])
    b4.draw_3geno_stress_boxplot(
        ax_c, bundle, "seedling", "侧根数", "Lateral roots (no.)",
        ["WT", "ETR2", "AHK5"], oth_fill_swapped, oth_edge_swapped, treat_ctrl_map, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )

    ax_d = fig.add_axes([x_right, 0.550, col_w, 0.134])
    b4.draw_3geno_stress_boxplot(
        ax_d, bundle, "seedling", "地上部面积_mm2", "Shoot area (mm²)",
        ["WT", "ETR2", "AHK5"], oth_fill_swapped, oth_edge_swapped, treat_ctrl_map, rng,
        empty_note_by_tr={"LowTemp": "n.g."},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )

    # --- Row 3: Side-by-side (`并列排`) Panel E (Control, 60 d) & Panel F (Control vs 30 °C) ---
    im_e, bar_e = photos["oth_pot_60d"]
    im_f, bar_f = photos["oth_pot_heat"]
    ef_h = (col_w * b4.A4_W_MM) * (im_f.size[1] / im_f.size[0]) / b4.A4_H_MM  # 0.1266 (37.60 mm)

    ax_e = fig.add_axes([x_left, 0.380, col_w, ef_h])
    b4.draw_photo_with_calibrated_bar(
        ax_e, im_e, geno_lbls,
        [(0.50, "Control, 60 d")],
        bar_e, "5 cm", geno_fs=8.6, row_fs=8.0, bar_fs=7.4,
    )

    ax_f = fig.add_axes([x_right, 0.380, col_w, ef_h])
    b4.draw_photo_with_calibrated_bar(
        ax_f, im_f, geno_lbls,
        [(0.26, "Control"), (0.75, "30 °C")],
        bar_f, "5 cm", geno_fs=8.6, row_fs=8.0, bar_fs=7.4,
    )

    # --- Row 4: Panel G (Plant height) + Panel H (Rosette area) ---
    ax_g = fig.add_axes([x_left, 0.208, col_w, 0.134])
    b4.draw_3geno_stress_boxplot(
        ax_g, bundle, "plant", "株高_cm", "Plant height (cm)",
        ["WT", "ETR2", "AHK5"], oth_fill_swapped, oth_edge_swapped, treat_ctrl_map, rng,
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )

    ax_h = fig.add_axes([x_right, 0.208, col_w, 0.134])
    b4.draw_3geno_stress_boxplot(
        ax_h, bundle, "plant", "绿色面积_cm2", "Rosette area (cm²)",
        ["WT", "ETR2", "AHK5"], oth_fill_swapped, oth_edge_swapped, treat_ctrl_map, rng,
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )

    # --- Row 5: Panel I (Survival %) + Panel J (Green area after recovery) ---
    ax_i = fig.add_axes([x_left, 0.036, col_w, 0.134])
    surv = bundle["survival"]
    tick_centers = []
    step_x = 4.0
    for t_idx, tr in enumerate(b4.TREATMENTS):
        base_x = t_idx * step_x
        tick_centers.append(base_x + 1.0)
        for g_idx, gt in enumerate(["WT", "ETR2", "AHK5"]):
            x = base_x + g_idx * 1.0
            alv, tot = surv.get((tr, gt), (0, 0))
            pct = (100.0 * alv / tot) if tot > 0 else 0.0
            ax_i.bar([x], [pct], width=0.68, facecolor=oth_fill_swapped[gt], alpha=0.78,
                     edgecolor=oth_edge_swapped[gt], linewidth=0.7, zorder=3)
            if tot > 0:
                ax_i.text(x, pct + 2.5, f"{alv}/{tot}", ha="center", va="bottom",
                          fontsize=6.8, color="#1e293b", rotation=90)
        if t_idx < len(b4.TREATMENTS) - 1:
            ax_i.axvline(base_x + 2.98, color="#e2e8f0", linestyle="--", linewidth=0.55, zorder=1)
    ax_i.set_xlim(-0.85, (len(b4.TREATMENTS) - 1) * step_x + 2.85)
    ax_i.set_ylim(0, 124)
    ax_i.set_yticks([0, 25, 50, 75, 100])
    ax_i.set_xticks(tick_centers)
    ax_i.set_xticklabels([treat_ctrl_map[tr] for tr in b4.TREATMENTS], fontsize=7.8, linespacing=1.08)
    ax_i.set_ylabel("Survival (%)", fontsize=8.8, fontweight="bold", labelpad=2.5)
    ax_i.tick_params(axis="y", labelsize=7.8, pad=1.8)
    ax_i.tick_params(axis="x", pad=2.0)
    ax_i.spines["top"].set_visible(False)
    ax_i.spines["right"].set_visible(False)

    ax_j = fig.add_axes([x_right, 0.036, col_w, 0.134])
    b4.draw_3geno_stress_boxplot(
        ax_j, bundle, "rewater", "绿色面积_cm2", "Green area after recovery (cm²)",
        ["WT", "ETR2", "AHK5"], oth_fill_swapped, oth_edge_swapped, treat_ctrl_map, rng,
        empty_note_by_tr={"HighTemp": "dead"},
        axis_fs=8.8, tick_fs=7.8, cld_fs=7.4,
    )

    # Strict vertically aligned 14.0 pt Bold Panel Badges (A, C, E, G, I at x=0.022; B, D, F, H, J at x=0.504)
    badge_coords = [
        ("A", 0.022, 0.982),
        ("B", 0.504, 0.908),
        ("C", 0.022, 0.692),
        ("D", 0.504, 0.692),
        ("E", 0.022, 0.514),
        ("F", 0.504, 0.514),
        ("G", 0.022, 0.350),
        ("H", 0.504, 0.350),
        ("I", 0.022, 0.178),
        ("J", 0.504, 0.178),
    ]
    for ltr, bx, by in badge_coords:
        fig.text(bx, by, ltr, fontsize=14.0, fontweight="bold", color="#000000", ha="left", va="top")

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, format="svg", facecolor="white")
    plt.close(fig)
    b4.enforce_svg_arial_narrow(out_svg)
    return b4.export_svg_to_pdf_png_tif(out_svg, dpi=350)


def main() -> int:
    v2_svg = V6_DIR / "Figure_S_Abiotic_Stress_AHK5_ETR2_v2.svg"
    meta = build_supp_v2(v2_svg)
    print("Built v2:", meta)
    # Also update the canonical candidate name while keeping v1_stackedEF & v2 side-by-side
    for ext in (".svg", ".pdf", ".png", ".tif"):
        shutil.copy2(V6_DIR / f"Figure_S_Abiotic_Stress_AHK5_ETR2_v2{ext}", V6_DIR / f"Figure_S_Abiotic_Stress_AHK5_ETR2{ext}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
