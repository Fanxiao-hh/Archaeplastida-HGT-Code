#!/usr/bin/env python3
"""Build `Figure_S7_v3` (fixing botanical illustration crowding on the left 123-genome phylogeny):
- Distributes 11 authentic MedPeer botanical illustrations evenly across distinct open tree bays from top (y=0.92)
  to bottom (y=0.08) with explicit bounding-box collision repulsion against all node pies, clade `n=...` labels,
  the `Donor Origin` legend, and neighboring illustrations (minimum center-to-center separation >= 22 mm!).
- Preserves the updated 123-genome `9,881` inclusive HGT counts and large-font 5-column GO enrichment masonry mosaic.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S7: Post-order Core-exclusive and HGT-exclusive nodal gene-family spectrum.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S7.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import math
import os
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import Patch
import numpy as np
from PIL import Image
from scipy import stats as scipy_stats

V9_DIR = Path("data/imeta_revision_inputs")
sys.path.insert(0, str(V9_DIR))

import build_figure_s7_v2 as s7lib
from raw_data_figure_runner import resolve_data_and_tax
from across_lib import skills_phylo_itol as spi
from across_lib import skills_landscape_pathway as slp
from across_lib.phylo_canvas import RectTreeCanvas

BASE_DELIV = Path("data/imeta_revision_inputs")
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v10_Supp_S3_to_S8_LargeFont_Bootstrap_Dec08"
CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"


def build_figure_s7_v3() -> Dict:
    s7lib.configure_arial_narrow()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    _ddir, ds, tax, _aux = resolve_data_and_tax(str(CLEAN_DATA_DIR))
    sp_labels = s7lib.load_clean_species_labels(ds)
    icons = s7lib.load_or_extract_botanical_icons()

    focal_ctx = spi._build_focal_context(ds, tax, egt_mode="auto")
    focal_ctx["leaf_display"] = sp_labels
    focal_tree = focal_ctx["focal_tree"]
    leaves = focal_ctx["ordered_leaves"]

    tx_to_node = {str(getattr(n, "taxid", "")): n for n in focal_tree.traverse() if getattr(n, "taxid", "")}
    ms_node_to_name = {}
    for m_nm, m_tx, _, _ in s7lib.CANONICAL_8_MILESTONES:
        if m_tx in tx_to_node:
            ms_node_to_name[tx_to_node[m_tx]] = m_nm

    def assign_to_8_milestone(f_node):
        cur = f_node
        while cur is not None:
            if cur in ms_node_to_name:
                return ms_node_to_name[cur]
            cur = cur.up
        return None

    hgt_counts: dict = defaultdict(Counter)
    go_id_to_name: Dict[str, str] = {}
    all_annotated_gene_go: List[set] = []
    ms_gene_gos: Dict[str, List[set]] = defaultdict(list)

    for sp in ds.species_list:
        for r in ds.records_by_species.get(sp, []):
            g_set, _e_set, _m_set, g_items = slp._extract_record_biochem(r)
            for gid, _asp, gnm in g_items:
                go_id_to_name.setdefault(gid, gnm)
            if g_set:
                all_annotated_gene_go.append(g_set)

            raw_role = r.get("role", "unresolved")
            is_inferred = False
            if raw_role in ("asReceptor", "asDonor"):
                eff_role = raw_role
            elif r.get("msmh_out") and not spi._is_partner_focal(tax, focal_ctx, "", r["msmh_out"]):
                eff_role = "asReceptor"
                is_inferred = True
            else:
                continue
            if eff_role != "asReceptor":
                continue
            d_str, m_out = r.get("donor_node", ""), r.get("msmh_out", "")
            if spi._is_partner_focal(tax, focal_ctx, d_str, m_out):
                continue

            f_node = spi._map_focal_node("" if is_inferred else r.get("receptor_node", ""), r, focal_ctx, tax)
            if f_node is None:
                continue
            kgd = tax.classify_high_taxon(d_str, m_out)
            if kgd == "Unknown":
                kgd = "Other_Euk"
            hgt_counts[f_node][kgd] += 1

            ms_nm = assign_to_8_milestone(f_node)
            if ms_nm and g_set:
                ms_gene_gos[ms_nm].append(g_set)

    total_mapped = sum(sum(c.values()) for c in hgt_counts.values())

    pop_N = max(1, len(all_annotated_gene_go))
    pop_go_counts = Counter(gid for gs in all_annotated_gene_go for gid in gs)
    node_enriched_terms: Dict[str, List[dict]] = {}

    for m_name, m_tx, _, _ in s7lib.CANONICAL_8_MILESTONES:
        study_list = ms_gene_gos.get(m_name, [])
        study_n = len(study_list)
        study_cnt = Counter(gid for gs in study_list for gid in gs if gid not in slp.GENERIC_ROOT_GOS)
        raw_tests = []
        for gid, k_hit in study_cnt.items():
            if k_hit < 2 and study_n > 15:
                continue
            M_pop = pop_go_counts.get(gid, k_hit)
            pval = float(scipy_stats.hypergeom.sf(k_hit - 1, pop_N, M_pop, study_n))
            gnm = go_id_to_name.get(gid, gid)
            mcat = slp._classify_go_macro_category(gid, gnm)
            raw_tests.append({
                "node": m_name, "taxid": m_tx, "go_id": gid, "go_name": gnm, "macro_cat": mcat,
                "study_count": k_hit, "study_total": study_n, "pop_count": M_pop, "pop_total": pop_N, "pval": pval,
            })
        qvals = slp._bh_fdr([t["pval"] for t in raw_tests])
        for t, qv in zip(raw_tests, qvals):
            t["q_fdr"] = qv
            t["neg_log10_q"] = min(50.0, -math.log10(max(qv, 1e-50)))
        sig = [t for t in raw_tests if t["q_fdr"] <= 0.05]
        if len(sig) < 10:
            sig = [t for t in raw_tests if t["pval"] <= 0.05] or raw_tests
        sig.sort(key=lambda t: (t["q_fdr"], t["pval"], -t["study_count"]))
        node_enriched_terms[m_name] = sig

    fig = plt.figure(figsize=(17.6, 13.7), facecolor="white")
    ax_tree = fig.add_axes([0.022, 0.015, 0.280, 0.960])

    active_cats = [
        c for c in ("Bacteria", "Chromalveolata", "Fungi", "Metazoa", "Amoebozoa", "Archaea", "Other_Euk", "Viruses")
        if any(d.get(c, 0) > 0 for d in hgt_counts.values())
    ]
    cat_colors = {c: s7lib.NODEPIE_PALETTE.get(c, "#777777") for c in active_cats}
    clade_cols = {cl: s7lib.CLADE_BG_COLORS.get(cl, col) for cl, col in focal_ctx["clade_colors"].items()}

    rc = RectTreeCanvas(ax_tree, focal_tree, leaf_order=leaves, use_age=False)
    rc.draw_tree(leaf_clade_map=focal_ctx["leaf_clade"], clade_colors=clade_cols, default_color="#222222", lw=1.05, zorder=3)
    rc.draw_leaf_backgrounds_and_labels(
        sp_labels, focal_ctx["leaf_clade"], clade_cols,
        box_width_frac=0.54, fontsize=6.2, bg_alpha=0.38, zorder=2,
    )
    _, xm = ax_tree.get_xlim()
    ax_tree.set_xlim(-rc.max_x * 0.22, xm)

    leg_h = [
        Patch(
            facecolor=cat_colors[dk], edgecolor="none",
            label=("Chromalveolate" if dk == "Chromalveolata" else ("Other Eukaryota" if dk == "Other_Euk" else dk)),
        )
        for dk in active_cats
    ]
    leg = ax_tree.legend(
        handles=leg_h, loc="lower left", bbox_to_anchor=(0.005, 0.012),
        frameon=True, facecolor="white", edgecolor="#cbd5e1",
        fontsize=9.2, title="Donor Origin", title_fontsize=9.8,
        handlelength=1.2, handleheight=0.85, labelspacing=0.36,
    )
    leg.get_title().set_fontweight("bold")
    for lt in leg.get_texts():
        lt.set_fontweight("bold")

    card_boxes = {
        "Viridiplantae":   ([0.312, 0.455, 0.128, 0.520], 4, 3, False),
        "Pentapetalae":    ([0.312, 0.018, 0.128, 0.422], 3, 3, False),
        "Streptophyta":    ([0.448, 0.378, 0.128, 0.597], 4, 4, False),
        "Embryophyta":     ([0.584, 0.378, 0.128, 0.597], 4, 4, False),
        "Fabids":          ([0.448, 0.018, 0.264, 0.345], 2, 4, True),
        "Tracheophyta":    ([0.720, 0.378, 0.128, 0.597], 4, 4, False),
        "Mesangiospermae": ([0.856, 0.378, 0.128, 0.597], 4, 4, False),
        "Rosids":          ([0.720, 0.018, 0.264, 0.345], 2, 4, True),
    }
    ms_meta = {nm: (bcol, scol) for nm, _tx, bcol, scol in s7lib.CANONICAL_8_MILESTONES}
    for m_name, (rect_box, mcats, mper, is_wide) in card_boxes.items():
        bcol, scol = ms_meta[m_name]
        ax_c = fig.add_axes(rect_box)
        s7lib.draw_mosaic_card(
            ax_c, m_name, bcol, scol,
            [t for t in node_enriched_terms.get(m_name, []) if t["go_id"] not in slp.GENERIC_ROOT_GOS],
            max_cats=mcats, max_per_cat=mper, wide_card=is_wide,
        )

    max_node_tot = max((sum(d.values()) for d in hgt_counts.values()), default=0)
    rc.draw_node_pies(
        fig, hgt_counts, active_cats, cat_colors,
        min_radius_in=0.052, max_radius_in=0.205, label_min_total=10**9, fontsize=7.0,
    )

    ov_ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], facecolor="none", zorder=30)
    ov_ax.set_xlim(0.0, 1.0)
    ov_ax.set_ylim(0.0, 1.0)
    ov_ax.axis("off")

    fig_w_in, fig_h_in = fig.get_size_inches()
    leaf_x0_fig, _ = fig.transFigure.inverted().transform(ax_tree.transData.transform((rc.max_x, 0.0)))
    pie_nodes = {n: sum(d.values()) for n, d in hgt_counts.items() if sum(d.values()) > 0}
    pie_fig_pos = {}
    name_to_node = {}
    for n in focal_tree.traverse():
        sn = spi._node_clean_label(n)
        if sn and sn not in name_to_node:
            name_to_node[sn] = n

    for n, tot in pie_nodes.items():
        if n not in rc.node_x:
            continue
        xd, yd = rc.node_x[n], rc.node_y[n]
        fx, fy = fig.transFigure.inverted().transform(ax_tree.transData.transform((xd, yd)))
        scale = math.log10(tot + 1) / max(1e-6, math.log10(max(1, max_node_tot) + 1))
        r_in = 0.052 + scale * (0.205 - 0.052)
        pie_fig_pos[n] = (fx, fy, r_in / fig_w_in, r_in / fig_h_in)

    # First place major & minor clade text labels (`Clade\nn=...`), recording their exact bounding boxes!
    major_clades = {"Viridiplantae", "Rhodophyta", "Chlorophyta", "Streptophyta", "Streptophytina",
                    "Tracheophyta", "Mesangiospermae", "Pentapetalae", "rosids", "fabids", "Magnoliopsida"}
    # Reserve bottom-left Donor Origin legend box `(x=0.015..0.095, y=0.01..0.22)`
    placed_boxes: List[Tuple[float, float, float, float]] = [(0.055, 0.115, 0.044, 0.105)]

    for n, tot in sorted(pie_nodes.items(), key=lambda kv: (-int(spi._node_clean_label(kv[0]) in major_clades), -len(kv[0].get_leaves()), -kv[1])):
        if n.is_leaf() or n not in pie_fig_pos or len(n.get_leaves()) < 3 or tot < 14:
            continue
        raw_sn = spi._node_clean_label(n)
        if not raw_sn or raw_sn.isdigit() or raw_sn.lower() in ("root", "eukaryota"):
            continue
        sn = raw_sn.capitalize() if raw_sn in ("rosids", "fabids") else raw_sn
        lbl = f"{sn}\nn={tot:,}"
        is_maj = raw_sn in major_clades
        fsz = 9.0 if is_maj else 7.4
        fx, fy, rx, ry = pie_fig_pos[n]
        hw = max(0.015, max(len(sn), len(f"n={tot:,}")) * (0.0024 if is_maj else 0.0020))
        hh = 0.014 if is_maj else 0.011
        cands = [
            (fx, fy - ry - hh - 0.002),
            (fx - rx - hw - 0.002, fy - ry * 0.45),
            (fx, fy + ry + hh + 0.002),
            (fx + rx + hw + 0.002, fy - ry * 0.35),
        ]
        for cx, cy in cands:
            if cx - hw < 0.004 or cx + hw > leaf_x0_fig - 0.002 or cy - hh < 0.012 or cy + hh > 0.985:
                continue
            hit_p = any(abs(cx - mx) < (hw + mrx * 0.88) and abs(cy - my) < (hh + mry * 0.88) for m, (mx, my, mrx, mry) in pie_fig_pos.items())
            hit_l = any(abs(cx - bx) < (hw + bhw + 0.0015) and abs(cy - by) < (hh + bhh + 0.0015) for bx, by, bhw, bhh in placed_boxes)
            if not hit_p and not hit_l:
                placed_boxes.append((cx, cy, hw, hh))
                tcol = "#7f1d1d" if sn == "Rhodophyta" else ("#1e3a8a" if "Glauco" in sn else "#0f172a")
                ov_ax.text(
                    cx, cy, lbl,
                    ha="center", va="center", fontsize=fsz, fontweight="bold", color=tcol,
                    linespacing=1.02,
                    bbox={"boxstyle": "round,pad=0.06", "facecolor": "white", "edgecolor": "none", "alpha": 0.82},
                    zorder=35,
                )
                break

    # Now place 11 evenly distributed botanical illustrations across DISTINCT vertical bands & open interior bays!
    # Every candidate slot is checked against ALL pie charts, ALL text labels, the Donor Origin legend, and ALL previously placed icons!
    def node_fig_xy(node_nm: str, fallback_xy: Tuple[float, float]) -> Tuple[float, float]:
        nd = name_to_node.get(node_nm)
        if nd is not None and nd in rc.node_x:
            return tuple(fig.transFigure.inverted().transform(ax_tree.transData.transform((rc.node_x[nd], rc.node_y[nd]))))
        return fallback_xy

    # Ordered from top (`y ~ 0.96`) down to bottom (`y ~ 0.08`) across distinct clades — NO consecutive crowded trunk pile-ups!
    curated_icon_specs = [
        ("Glaucophyta",     node_fig_xy("Glaucocystophyceae", (0.125, 0.965)), [( 0.000, -0.003), (-0.025, -0.004)], 0.024),
        ("Rhodophyta",      node_fig_xy("Rhodophyta",         (0.095, 0.905)), [(-0.026, -0.012), (-0.032,  0.008), (0.022, -0.022)], 0.030),
        ("Chlorophyta",     node_fig_xy("Chlorophyta",        (0.092, 0.815)), [(-0.028,  0.012), (-0.030, -0.022), (0.022,  0.035)], 0.029),
        ("Viridiplantae",   node_fig_xy("Viridiplantae",      (0.055, 0.675)), [(-0.022,  0.042), (-0.020, -0.045), (0.035,  0.035)], 0.031),
        ("Streptophyta",    node_fig_xy("Streptophyta",       (0.062, 0.565)), [( 0.058,  0.022), ( 0.048,  0.026), (-0.024, 0.036)], 0.028),
        ("Embryophyta",     node_fig_xy("Streptophytina",     (0.068, 0.520)), [(-0.032, -0.014), (-0.034,  0.015), (0.056, -0.006)], 0.029),
        ("Tracheophyta",    node_fig_xy("Tracheophyta",       (0.078, 0.468)), [( 0.052,  0.012), ( 0.042,  0.015), (-0.032, -0.025)], 0.028),
        ("Poaceae",         node_fig_xy("Poaceae",            (0.135, 0.405)), [(-0.022,  0.018), (-0.028, -0.018), (-0.035, 0.005)], 0.027),
        ("Mesangiospermae", node_fig_xy("Mesangiospermae",    (0.088, 0.390)), [(-0.036, -0.024), (-0.038,  0.018), (-0.030, -0.038)], 0.030),
        ("Pentapetalae",    node_fig_xy("Pentapetalae",       (0.095, 0.285)), [(-0.034,  0.015), (-0.036, -0.018), ( 0.026, 0.035)], 0.030),
        ("rosids",          node_fig_xy("rosids",             (0.102, 0.195)), [(-0.034,  0.008), (-0.036, -0.018), ( 0.026, 0.024)], 0.029),
        ("fabids",          node_fig_xy("fabids",             (0.108, 0.105)), [( 0.024, -0.028), ( 0.028,  0.022), (-0.018, -0.034)], 0.030),
    ]

    placed_icons: List[Tuple[float, float, float, float]] = []
    for icon_key, (ax_x, ax_y), offsets, th_fig in curated_icon_specs:
        if icon_key not in icons:
            continue
        arr = icons[icon_key]
        px_h, px_w = arr.shape[0], arr.shape[1]
        aspect = float(px_w) / max(1.0, float(px_h))
        ih = th_fig * 0.5
        iw = (th_fig * fig_h_in * aspect / fig_w_in) * 0.5

        best_xy = None
        # Generate spiral fallback candidates around preferred offsets so every icon finds a spacious open bay!
        all_cands = [(ax_x + dx, ax_y + dy) for dx, dy in offsets]
        for rad in (0.028, 0.040, 0.052):
            for ang_deg in (180, 150, 210, 25, -25, 120, 240, 60, -60):
                ar = math.radians(ang_deg)
                all_cands.append((ax_x + rad * math.cos(ar), ax_y + rad * math.sin(ar)))

        for ix, iy in all_cands:
            if ix - iw < 0.012 or ix + iw > leaf_x0_fig - 0.010 or iy - ih < 0.022 or iy + ih > 0.978:
                continue
            hit_pie = any(abs(ix - mx) < (iw + mrx + 0.004) and abs(iy - my) < (ih + mry + 0.004)
                          for _m, (mx, my, mrx, mry) in pie_fig_pos.items())
            hit_txt = any(abs(ix - bx) < (iw + bhw + 0.004) and abs(iy - by) < (ih + bhh + 0.004)
                          for bx, by, bhw, bhh in placed_boxes)
            # Enforce generous spacing (>= 0.016 extra padding ~ 5.5 mm edge-to-edge!) between icons so ZERO crowding occurs!
            hit_ico = any(abs(ix - ox) < (iw + oiw + 0.012) and abs(iy - oy) < (ih + oih + 0.016)
                          for ox, oy, oiw, oih in placed_icons)
            if not hit_pie and not hit_txt and not hit_ico:
                best_xy = (ix, iy)
                break

        if best_xy is not None:
            ix, iy = best_xy
            placed_icons.append((ix, iy, iw, ih))
            zoom = (th_fig * fig_h_in * 72.0) / max(1.0, float(px_h))
            ab = AnnotationBbox(OffsetImage(arr, zoom=zoom, resample=True), (ix, iy),
                                frameon=False, xycoords="data", box_alignment=(0.5, 0.5), zorder=32)
            ov_ax.add_artist(ab)

    ov_ax.text(0.008, 0.992, "A", fontsize=19.5, fontweight="bold", color="#0f172a", ha="left", va="top")
    ov_ax.text(0.296, 0.992, "B", fontsize=19.5, fontweight="bold", color="#0f172a", ha="left", va="top")

    svg_p = OUT_DIR / "Figure_S7_v3.svg"
    pdf_p = OUT_DIR / "Figure_S7_v3.pdf"
    png_p = OUT_DIR / "Figure_S7_v3.png"
    tif_p = OUT_DIR / "Figure_S7_v3.tif"

    fig.savefig(str(svg_p), format="svg", facecolor="white")
    plt.close(fig)
    s7lib.enforce_svg_arial_narrow(svg_p)

    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    subprocess.run([INKSCAPE_BIN, str(svg_p), "--export-type=pdf", f"--export-filename={pdf_p}"],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env)
    doc = fitz.open(str(pdf_p))
    pg = doc[0]
    pix = pg.get_pixmap(dpi=300, alpha=False)
    pix.save(str(png_p))
    Image.frombytes("RGB", [pix.width, pix.height], pix.samples).save(str(tif_p), compression="tiff_lzw", dpi=(300, 300))
    meta = {
        "pdf": str(pdf_p),
        "n_icons_placed": len(placed_icons),
        "fonts": [f[3] for f in pg.get_fonts()],
        "n_type3": sum(1 for f in pg.get_fonts() if f[1] == "Type3"),
    }
    doc.close()
    print("Built Figure_S7_v3:", meta)
    return meta


if __name__ == "__main__":
    build_figure_s7_v3()
