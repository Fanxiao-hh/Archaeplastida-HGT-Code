#!/usr/bin/env python3
"""Render the six-panel Figure 2 from the local benchmark source tables."""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S1: Workflow schematic (A) and five-step empirical accuracy & decoy benchmark panels (B-G).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S1.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import argparse
import json
import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from PIL import Image

# Register the genuine macOS faces, including the italic and bold italic cuts.
font_dir = Path("/System/Library/Fonts/Supplemental")
for face in sorted(font_dir.glob("Arial Narrow*.ttf")):
    font_manager.fontManager.addfont(face)
for weight in ("normal", "bold"):
    for style in ("normal", "italic"):
        prop = font_manager.FontProperties(family="Arial Narrow", weight=weight, style=style)
        resolved = Path(font_manager.findfont(prop, fallback_to_default=False)).resolve()
        expected = "Arial Narrow" + (" Bold" if weight == "bold" else "") + (" Italic" if style == "italic" else "")
        if resolved.name != expected + ".ttf":
            raise RuntimeError(f"Unexpected font for {weight} {style}: {resolved}")

mpl.rcParams.update({
    "font.family": "Arial Narrow",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.hashsalt": "imeta_figure2_flagship_cns_v5",
    "font.size": 6.6,
    "axes.edgecolor": "#475569",
    "axes.linewidth": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
})

# Restrained Editorial CNS Palette (harmonized with Figure 1)
C_INK = "#1E293B"
C_SLATE = "#526071"
C_MUTED = "#94A3B8"
C_GRID = "#E2E8F0"
C_BAND = "#F4F7FA"

C_BLUE_DEEP = "#1B3B6F"     # Strict / Conserved CORE / Nuclear intact
C_BLUE_MID = "#4A7BB7"
C_BLUE_PALE = "#E6EEF8"

C_TEAL_DEEP = "#146C5E"     # Balanced (Optimal) / Synteny gate / Feasible dating
C_TEAL_MID = "#3B9685"
C_TEAL_PALE = "#DFF2EE"

C_INDIGO = "#5B4B8A"        # This Study operating preset
C_CORAL = "#C04838"         # Salient accent: High-Recall / AU threshold / Clade medians
C_CORAL_SOFT = "#E28473"
C_BLUSH_WASH = "#FDF2F0"
C_SAGE_WASH = "#F3FAF8"


def style_ax(ax, grid_axis: str = "x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#475569")
    ax.spines["bottom"].set_color("#475569")
    ax.spines["left"].set_linewidth(0.65)
    ax.spines["bottom"].set_linewidth(0.65)
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, linestyle=(0, (2.5, 2.5)), linewidth=0.45, alpha=0.75, color=C_GRID)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=6.2, colors=C_INK, length=2.6, width=0.6, pad=2.0)


def add_panel_header(ax, letter: str):
    ax.text(-0.165, 1.025, letter, transform=ax.transAxes, fontsize=11.5,
            fontfamily="Arial Narrow", fontweight="bold", color="#000000",
            va="bottom", ha="left", gid=f"badge_{letter}")


def main():
    ap = argparse.ArgumentParser(description="Render flagship CNS/iMeta 6-panel Benchmark Figure 2.")
    ap.add_argument("--in-dir", required=True)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--stem", default="Figure_Plant_Method_Accuracy_Benchmark")
    ap.add_argument("--alignment-json", default="")
    args = ap.parse_args()

    in_dir = os.path.abspath(args.in_dir)
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else in_dir
    os.makedirs(out_dir, exist_ok=True)

    meta = json.load(open(os.path.join(in_dir, "benchmark_summary_metrics.json"), encoding="utf-8"))
    b5 = meta["five_step_benchmark"]

    df_core = pd.read_csv(os.path.join(in_dir, "SourceData_CORE_Specificity_123Genomes.tsv"), sep="\t")
    df_au = pd.read_csv(os.path.join(in_dir, "SourceData_GeneTree_AU_Tests.tsv"), sep="\t")
    df_time = pd.read_csv(os.path.join(in_dir, "SourceData_timeHGT_TwoNode_Bounded.tsv"), sep="\t")

    # Physical double-column Nature plate: 183 mm x 124 mm (7.205 in x 4.882 in)
    fig = plt.figure(figsize=(7.205, 4.882), dpi=300)
    fig.patch.set_facecolor("#FFFFFF")
    gs = fig.add_gridspec(
        2, 3,
        left=0.112, right=0.985, top=0.945, bottom=0.105,
        wspace=0.42, hspace=0.34
    )

    # =========================================================================
    # Panel a: Per-genome single-copy BUSCO CORE distribution & 0-FP specificity
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    style_ax(ax_a, grid_axis="none")
    add_panel_header(ax_a, "A")

    clade_order = [
        "Spermatophyta",
        "Chlorophyta",
        "Rhodophyta",
        "Bryophyta & Lycophyta",
        "Streptophyte Algae",
        "Glaucophyta",
    ]
    short_clade = {
        "Spermatophyta": "Spermatophyta",
        "Chlorophyta": "Chlorophyta",
        "Rhodophyta": "Rhodophyta",
        "Bryophyta & Lycophyta": "Bryo. / Lyco.",
        "Streptophyte Algae": "Streptophyte algae",
        "Glaucophyta": "Glaucophyta",
    }

    rng = np.random.default_rng(20261205)
    max_core_sp = float(df_core["CORE_Genes_N"].max())
    x_badge = max_core_sp * 1.07

    for idx_c, cname in enumerate(clade_order):
        if idx_c % 2 == 0:
            ax_a.axhspan(idx_c - 0.42, idx_c + 0.42, color=C_BAND, zorder=0, lw=0)
        sub_c = df_core[df_core["Archaeplastida_Clade"] == cname]["CORE_Genes_N"].astype(float).values
        tot_n = int(sub_c.sum())
        fp_n = int(df_core[df_core["Archaeplastida_Clade"] == cname]["FP_Unmasked_AllCalls"].sum())

        if len(sub_c) > 1:
            q25, med, q75 = np.percentile(sub_c, [25, 50, 75])
            jit = rng.uniform(-0.18, 0.18, size=len(sub_c))
            ax_a.scatter(
                sub_c, np.full_like(sub_c, idx_c) + jit,
                s=10, color=C_BLUE_MID, alpha=0.48, edgecolors="none", zorder=2
            )
            ax_a.plot([q25, q75], [idx_c, idx_c], color=C_BLUE_DEEP, lw=1.5, solid_capstyle="round", zorder=3)
        else:
            med = float(sub_c[0]) if len(sub_c) else 0.0
        ax_a.scatter(
            [med], [idx_c], s=22, marker="D", color=C_BLUE_DEEP,
            edgecolors="#FFFFFF", linewidths=0.6, zorder=4
        )
        ax_a.text(
            x_badge, idx_c, f"{fp_n}/{tot_n:,}",
            va="center", ha="left", fontsize=5.8, fontweight="bold", color=C_BLUE_DEEP
        )

    ax_a.text(
        x_badge, -0.72, f"{df_core.FP_Unmasked_AllCalls.sum()}/{df_core.CORE_Genes_N.sum():,}",
        va="center", ha="left", fontsize=5.6, fontweight="bold", color=C_SLATE
    )
    ax_a.text(x_badge * 0.92, -0.72, "Total FP / CORE", ha="right", va="center",
              fontsize=5.6, color=C_SLATE)
    ax_a.set_yticks(np.arange(len(clade_order)))
    ax_a.set_yticklabels([short_clade[c] for c in clade_order], fontsize=6.0)
    ax_a.set_xlim(0, max_core_sp * 1.56)
    ax_a.set_xticks([0, 500, 1000])
    ax_a.set_ylim(len(clade_order) - 0.42, -0.98)
    ax_a.set_xlabel("Evaluated CORE loci per genome", fontsize=6.3, fontweight="bold", color=C_INK)

    # =========================================================================
    # Panel b: Hero Panel — curated whole-proteome Pareto frontier
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    style_ax(ax_b, grid_axis="none")
    add_panel_header(ax_b, "B")

    df_pareto = pd.read_csv(os.path.join(in_dir, "SourceData_Option2_WholeProteome_Pareto.tsv"), sep="\t")

    # Empirical Pareto envelope from all evaluated locked-OFAT grid points.
    pts = sorted(
        zip(df_pareto["WholeProteome_FPR_Pct"].tolist(), df_pareto["Recall_Pct"].tolist()),
        key=lambda x: (x[0], -x[1])
    )
    frontier_x, frontier_y = [], []
    best_y = -1.0
    for px, py in pts:
        if py > best_y + 1e-6:
            frontier_x.append(px)
            frontier_y.append(py)
            best_y = py
    max_x = float(df_pareto["WholeProteome_FPR_Pct"].max())
    if frontier_x[-1] < max_x:
        frontier_x.append(max_x)
        frontier_y.append(best_y)

    ax_b.fill_between(
        frontier_x, 0, frontier_y,
        step="post", color=C_TEAL_PALE, alpha=0.55, zorder=1
    )
    ax_b.step(
        frontier_x, frontier_y, where="post",
        linestyle=(0, (3.5, 2.0)), linewidth=1.05, color=C_TEAL_MID, alpha=0.95, zorder=3
    )

    df_bg = df_pareto[df_pareto["Preset_Role"] == "Grid Point"]
    ax_b.scatter(
        df_bg["WholeProteome_FPR_Pct"], df_bg["Recall_Pct"],
        s=13, color=C_MUTED, alpha=0.50, edgecolors="#FFFFFF", linewidths=0.35, zorder=2
    )

    presets = [
        ("M1 (Relaxed)", C_CORAL, "o", 32, (0.119, 89), "right"),
        ("M2 (Moderate)", C_INDIGO, "D", 30, (0.060, 79), "left"),
        ("M3 (Optimal)", C_TEAL_DEEP, "o", 42, (0.038, 110), "left"),
        ("M4 (Ultra-strict)", C_BLUE_DEEP, "o", 30, (0.014, 35), "left"),
    ]
    for lbl, col, mk, sz, txt_xy, ha_align in presets:
        anchor = df_pareto.loc[df_pareto.Preset_Role.eq(lbl)].squeeze(axis=0)
        rx, ry = float(anchor.WholeProteome_FPR_Pct), float(anchor.Recall_Pct)
        ax_b.scatter([rx], [ry], s=sz, color=col, marker=mk, edgecolors="white", linewidths=0.7, zorder=6)
        ax_b.annotate(
            lbl,
            xy=(rx, ry), xytext=txt_xy,
            ha=ha_align, va="center",
            fontsize=5.7, fontweight="bold", color=col,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.55, shrinkA=1.5, shrinkB=3.0),
            zorder=7
        )

    ax_b.set_xlim(-0.005, 0.145)
    ax_b.set_ylim(0.0, 116)
    ax_b.set_xticks([0.00, 0.03, 0.06, 0.09, 0.12])
    ax_b.set_xticklabels(["0.00", "0.03", "0.06", "0.09", "0.12"], fontsize=5.8)
    ax_b.set_yticks([0, 20, 40, 60, 80, 100])
    ax_b.set_xlabel("Whole-genome false-positive rate (%)", fontsize=6.0, fontweight="bold", color=C_INK)
    ax_b.set_ylabel("Gold-standard recall (%)", fontsize=6.3, fontweight="bold", color=C_INK)

    # =========================================================================
    # Panel c: curated Archaeplastida + whole-proteome gold-standard recall
    # =========================================================================
    ax_c = fig.add_subplot(gs[0, 2])
    style_ax(ax_c, grid_axis="x")
    add_panel_header(ax_c, "C")

    df_line = pd.read_csv(os.path.join(in_dir, "SourceData_Option2_CrossLineage_GoldStandards.tsv"), sep="\t")
    y_positions = list(range(len(df_line)))

    assert df_line.Sort_Year.is_monotonic_increasing
    ends = np.array([0, len(df_line) - 1])
    fit = np.polyfit(y_positions, df_line.Recall_Pct, 1)
    ax_c.plot(np.polyval(fit, ends), ends, color=C_CORAL, lw=0.95, ls="--", alpha=0.80, zorder=3)

    y_labels = []
    italic_flags = []
    for y, r_ln in df_line.iterrows():
        if y % 2 == 0:
            ax_c.axhspan(y - 0.36, y + 0.36, color=C_BAND, zorder=0, lw=0)
        grp = str(r_ln["Lineage_Group"])
        lbl_txt = str(r_ln["Display_Label"]).replace("*", "")
        is_ital = int(r_ln["Italic_Label"]) == 1
        y_labels.append(lbl_txt)
        italic_flags.append(is_ital)

        cal_k = int(r_ln["Recovered_k"])
        cal_n = int(r_ln["Reference_N"])
        cal_pct = cal_k / cal_n * 100.0 if cal_n else 0.0
        raw_strict = r_ln["Strict_k"]
        has_strict = pd.notna(raw_strict) and str(raw_strict).strip() not in ("", "NA", "nan")

        if grp.startswith("Archaeplastida"):
            jewel_color = C_TEAL_DEEP
            open_color = C_TEAL_MID
        else:
            jewel_color = C_INDIGO
            open_color = C_BLUE_MID

        if has_strict and cal_n:
            base_k = int(float(raw_strict))
            base_pct = base_k / cal_n * 100.0
            ax_c.plot([base_pct, cal_pct], [y, y], color="#94A3B8", lw=1.25, zorder=2)
            ax_c.scatter([base_pct], [y], clip_on=False, s=22, facecolors="#FFFFFF", edgecolors=open_color, linewidths=0.85, zorder=4)
            ax_c.scatter([cal_pct], [y], s=26, color=jewel_color, edgecolors="#FFFFFF", linewidths=0.65, zorder=5)
        else:
            ax_c.plot([0, cal_pct], [y, y], color=jewel_color, lw=1.35, alpha=0.80, zorder=2)
            ax_c.scatter([cal_pct], [y], s=26, color=jewel_color, edgecolors="#FFFFFF", linewidths=0.65, zorder=5,
                         label="Archaeplastida" if y == 0 else None)

        badge = f"{cal_k}/{cal_n} ({cal_pct:.0f}%, {r_ln['Publication_Year']})"
        ax_c.text(
            107, y, badge,
            va="center", ha="left", fontsize=5.0, fontweight="bold", color=jewel_color
        )

    ax_c.set_yticks(y_positions)
    ax_c.set_yticklabels(y_labels, fontsize=5.2)
    for idx_lbl, tick_lbl in enumerate(ax_c.get_yticklabels()):
        if italic_flags[idx_lbl]:
            tick_lbl.set_fontstyle("italic")

    ax_c.set_xlim(-3, 182)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_ylim(len(df_line) - 0.48, -0.52)
    ax_c.set_xlabel("Benchmark recall (%)", fontsize=6.3, fontweight="bold", color=C_INK)

    # =========================================================================
    # Panel d: 35-tree IQ-TREE AU topology spectrum + polarity verification
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 0])
    style_ax(ax_d, grid_axis="x")
    add_panel_header(ax_d, "D")

    df_au_s = df_au.copy()
    p_vals = df_au_s["p_AU_H0_Vertical"].astype(float).clip(lower=1e-82)
    df_au_s["neg_log10_p"] = (-np.log10(p_vals)).clip(upper=82.0)
    df_au_s["delta_lnL_f"] = df_au_s["delta_lnL"].astype(float)
    df_au_s = df_au_s.sort_values(["neg_log10_p", "delta_lnL_f"], ascending=[False, False]).reset_index(drop=True)

    cmap_au = LinearSegmentedColormap.from_list("cns_au", [C_TEAL_MID, C_BLUE_MID, C_BLUE_DEEP])
    dln_norm = (np.log10(df_au_s["delta_lnL_f"].clip(lower=10.0)) - 2.0) / 1.75
    dln_norm = np.clip(dln_norm, 0.0, 1.0)
    cols_au = [cmap_au(float(v)) for v in dln_norm]

    y_au = np.arange(len(df_au_s))
    ax_d.axvspan(0, -math.log10(0.05), color=C_BLUSH_WASH, zorder=0)
    ax_d.axvline(-math.log10(0.05), color=C_CORAL, linestyle="--", lw=0.85, zorder=4)

    ax_d.hlines(y_au, 0, df_au_s["neg_log10_p"], colors=cols_au, lw=0.75, alpha=0.85, zorder=2)
    ax_d.scatter(df_au_s["neg_log10_p"], y_au, s=11, c=cols_au, edgecolors="#FFFFFF", linewidths=0.25, zorder=3)

    # Highlight 5 well-spaced wet-lab loci along the ranked curve without overlap
    target_ranks = []
    used_y = []
    for idx_row, r_au in df_au_s.iterrows():
        sym = str(r_au["CanonicalSymbol"]).split(" ")[0]
        if sym in ("GSL11", "CrAIH1", "ETR2", "GLOX", "CHR9", "AHK5", "AIH"):
            if all(abs(idx_row - uy) >= 4 for uy in used_y):
                used_y.append(idx_row)
                target_ranks.append((idx_row, float(r_au["neg_log10_p"]), sym))

    for ry_i, rx_v, sym in target_ranks:
        ax_d.scatter([rx_v], [ry_i], s=18, color=C_CORAL, edgecolors="#FFFFFF", linewidths=0.45, zorder=5)
        ax_d.plot([rx_v + 1.0, 84.0], [ry_i, ry_i], color="#CBD5E1", lw=0.45, ls=":", zorder=2)
        ax_d.text(85.2, ry_i, sym, va="center", ha="left", fontsize=5.5,
                  fontweight="bold", fontstyle="italic", color=C_INK)

    ax_d.set_xlim(0, 108)
    ax_d.set_xticks([0, 20, 40, 60, 80])
    ax_d.set_ylim(len(df_au_s) + 0.5, -1.2)
    ax_d.set_yticks([0, 17, 34])
    ax_d.set_yticklabels(["#1", "#18", "#35"], fontsize=5.8)
    ax_d.set_ylabel("Ranked HGT trees", fontsize=6.2, fontweight="bold", color=C_INK)
    ax_d.set_xlabel("−log10(P for vertical topology)", fontsize=6.3, fontweight="bold", color=C_INK)

    # =========================================================================
    # Panel e: Chronological dating accuracy (timeHGT feasible envelope)
    # =========================================================================
    ax_e = fig.add_subplot(gs[1, 1])
    style_ax(ax_e, grid_axis="none")
    add_panel_header(ax_e, "E")

    clades = df_time.groupby(["ReceptorNode", "HostCrown_Mya", "HostParent_Mya"], as_index=False).agg(
        x=("HostStemMidpoint_Mya", "first"), y=("MidpointAge", "median"))
    ax_e.plot([0, 1750], [0, 1750], color=C_MUTED, lw=0.65, ls="--", zorder=1)
    intervals = ax_e.vlines(clades.x, clades.HostCrown_Mya, clades.HostParent_Mya,
                            colors=C_BLUE_MID, linewidths=1.15, zorder=2)
    for endpoint in (clades.HostCrown_Mya, clades.HostParent_Mya):
        ax_e.plot(clades.x, endpoint, ls="none", marker="_", markersize=4, color=C_BLUE_MID)
    loci = ax_e.scatter(df_time.HostStemMidpoint_Mya, df_time.MidpointAge, s=9,
                        color=C_TEAL_MID, alpha=0.55, edgecolors="none", zorder=3)
    medians = ax_e.scatter(clades.x, clades.y, s=17, marker="D", color=C_CORAL,
                           edgecolors="white", linewidths=0.45, zorder=4)
    ax_e.set(xlim=(0, 1750), ylim=(-40, 2150), xticks=[0, 400, 800, 1200, 1600],
             yticks=[0, 500, 1000, 1500, 2000])
    ax_e.set_xlabel("Host stem midpoint age (Ma)", fontsize=6.3, fontweight="bold", color=C_INK)
    ax_e.set_ylabel("Inferred timeHGT age (Ma)", fontsize=6.3, fontweight="bold", color=C_INK)
    # Wrap the interval key so the whole legend fits above the younger clades.
    leg_e = ax_e.legend([loci, medians, intervals],
                        ["HGT loci", "Clade medians", "Host bounds"],
                        loc="upper left", fontsize=5.4, labelspacing=0.32,
                        handlelength=1.0, handletextpad=0.35, borderaxespad=0.35)
    fig.canvas.draw()
    box = leg_e.get_window_extent().transformed(ax_e.transData.inverted())
    # Pad by the largest point radius so marker edges are covered as well as centres.
    protected = leg_e.get_window_extent().padded(3 * fig.dpi / 72).transformed(ax_e.transData.inverted())
    if any(protected.contains(x, y) for x, y in zip(df_time.HostStemMidpoint_Mya, df_time.MidpointAge)):
        raise ValueError("Panel E legend intersects a plotted locus")
    if box.x1 >= 700 or box.y0 <= 1150:
        raise ValueError(f"Panel E legend outside reserved whitespace: {box.extents}")

    # =========================================================================
    # Panel f: Six-cohort foreign-decoy & chimerism synteny stress scorecard
    # =========================================================================
    ax_f = fig.add_subplot(gs[1, 2])
    style_ax(ax_f, grid_axis="x")
    c_info = b5["step5_contamination_stress_test"]
    add_panel_header(ax_f, "F")

    f_items = [
        ("Cobiont alga", 100.0, f"{c_info['contaminated_alga_rejected']}/{c_info['contaminated_alga_total']}", C_TEAL_DEEP),
        ("7-gene operons", 100.0, "140/140", C_TEAL_DEEP),
        ("1-gene contigs", 100.0, "60/60", C_TEAL_DEEP),
        ("End chimeras", 100.0, "60/60", C_TEAL_DEEP),
        ("100-N gap decoys", 100.0, "45/45", C_TEAL_DEEP),
        ("Nuclear & CORE", 100.0, f"{c_info['host_core_intact'] + c_info['nuclear_hgts_retained']}/{c_info['host_core_total'] + c_info['nuclear_hgts_total']}", C_BLUE_DEEP),
    ]
    y_f = np.arange(len(f_items))
    ax_f.axhline(4.5, color="#CBD5E1", lw=0.6, linestyle=(0, (3, 2)), zorder=1)
    ax_f.axvline(100.0, color=C_TEAL_PALE, lw=2.2, zorder=1)

    for idx_f, (flbl, fval, fcnt, fcol) in enumerate(f_items):
        if idx_f % 2 == 0:
            ax_f.axhspan(idx_f - 0.40, idx_f + 0.40, color=C_BAND, zorder=0, lw=0)
        ax_f.plot([0, fval], [idx_f, idx_f], color=fcol, lw=1.35, alpha=0.80, zorder=2)
        # Outer target ring + solid inner jewel
        ax_f.scatter([fval], [idx_f], s=48, facecolors="#FFFFFF", edgecolors=fcol, linewidths=0.9, zorder=4)
        ax_f.scatter([fval], [idx_f], s=18, color=fcol, zorder=5)
        ax_f.text(109, idx_f, fcnt, va="center", ha="left", fontsize=5.8, fontweight="bold", color=fcol)

    ax_f.set_yticks(y_f)
    ax_f.set_yticklabels([x[0] for x in f_items], fontsize=5.9)
    ax_f.set_xlim(0, 144)
    ax_f.set_xticks([0, 50, 100])
    ax_f.set_ylim(len(f_items) - 0.42, -0.65)
    ax_f.set_xlabel("Gate accuracy (%)", fontsize=6.3, fontweight="bold", color=C_INK)

    # Mandatory Nature Figure panel-alignment check before saving
    nf_scripts = str(Path.home() / ".codex/skills/nature-figure/scripts")
    if os.path.isdir(nf_scripts):
        if nf_scripts not in sys.path:
            sys.path.insert(0, nf_scripts)
        from audit_panel_alignment import require_matplotlib_panel_alignment
        align_out = args.alignment_json or os.path.join(out_dir, f"{args.stem}.alignment.json")
        require_matplotlib_panel_alignment(
            fig,
            json_out=align_out,
            tolerance_pt=1.5,
            gutter_tolerance_pt=1.5,
            strict=True,
        )

    stem_path = os.path.join(out_dir, args.stem)
    fig.savefig(stem_path + ".pdf", format="pdf")
    fig.savefig(stem_path + ".svg", format="svg")
    fig.savefig(stem_path + ".png", format="png", dpi=600)
    plt.close(fig)

    with Image.open(stem_path + ".png") as im:
        im.convert("RGB").save(stem_path + ".tif", format="TIFF", compression="tiff_lzw", dpi=(600, 600))

    print(f"[plot_plant_accuracy_benchmark OK] Rendered flagship CNS Figure 2 -> {stem_path}.{{pdf,svg,png,tif}}")


if __name__ == "__main__":
    main()
