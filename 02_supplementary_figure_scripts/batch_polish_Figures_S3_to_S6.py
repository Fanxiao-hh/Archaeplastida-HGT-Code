#!/usr/bin/env python3
"""Rebuild finalized `Figure_S3` (EGT tree), `Figure_S4` (HGT tree), `Figure_S5` (Phyla of Gene Origin),
and `Figure_S6` (Phyla of Gene Destination) with MAXIMIZED, BOLD, ZERO-COLLISION `Arial Narrow` typography
(`1.6x–2.0x` larger across every species label, phylum label, clade `n=...` callout, axis tick, title, and legend),
preserving 100% identical 123-genome `data_arch123_M3_clean` numbers.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Vector typography refinement across Figures S3-S6.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


from collections import Counter, defaultdict
import csv
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List

import fitz
from lxml import etree
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.collections import LineCollection
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
import numpy as np
from PIL import Image

BASE_DELIV = Path("data/imeta_revision_inputs")
VAULT_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import resolve_data_and_tax
from across_lib import style as _across_style
from across_lib import skills_phylo_itol as spi
from across_lib.phylo_canvas import RectTreeCanvas

CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v10_Supp_S3_to_S8_LargeFont_Bootstrap_Dec08"
FIN_SUPP_DIR = BASE_DELIV / "00_Finalized_Approved_Figures" / "Supplementary_Figures"
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"


def configure_arial_narrow() -> None:
    for face in sorted(Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf")):
        font_manager.fontManager.addfont(str(face))
    rc = {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial Narrow"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial Narrow",
        "mathtext.it": "Arial Narrow:italic",
        "mathtext.bf": "Arial Narrow:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
    }
    _across_style.PUB_RCPARAMS.update(rc)
    plt.rcParams.update(rc)


def enforce_svg_arial_narrow(svg_path: Path) -> None:
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()
    font_re = re.compile(r"font-family\s*:\s*[^;]+")
    for el in root.iter():
        if not isinstance(el.tag, str):
            continue
        if "font-family" in el.attrib:
            el.set("font-family", "Arial Narrow")
        st = el.get("style")
        if st and "font" in st:
            st_new = font_re.sub("font-family:'Arial Narrow'", st)
            st_new = re.sub(
                r"(font\s*:\s*(?:(?:italic|oblique|normal|bold|[0-9]{3})\s+)*[0-9.]+(?:px|pt)(?:/[0-9.]+(?:px|pt)?)?\s+)[^;]+",
                r"\1'Arial Narrow'",
                st_new,
            )
            el.set("style", st_new)
    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def export_all_formats(svg_p: Path, dpi: int = 300) -> Dict:
    pdf_p = svg_p.with_suffix(".pdf")
    png_p = svg_p.with_suffix(".png")
    tif_p = svg_p.with_suffix(".tif")
    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    subprocess.run([INKSCAPE_BIN, str(svg_p), "--export-type=pdf", f"--export-filename={pdf_p}"],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env)
    doc = fitz.open(str(pdf_p))
    pg = doc[0]
    pix = pg.get_pixmap(dpi=dpi, alpha=False)
    pix.save(str(png_p))
    Image.frombytes("RGB", [pix.width, pix.height], pix.samples).save(str(tif_p), compression="tiff_lzw", dpi=(dpi, dpi))
    meta = {
        "name": svg_p.stem,
        "fonts": [f[3] for f in pg.get_fonts()],
        "n_type3": sum(1 for f in pg.get_fonts() if f[1] == "Type3"),
    }
    doc.close()
    return meta


def load_clean_species_labels(ds) -> Dict[str, str]:
    tsv = VAULT_DIR / "Figure_S3" / "code" / "species_display.tsv"
    labels: Dict[str, str] = {}
    if tsv.is_file():
        with tsv.open(encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                labels[r["species_id"]] = r["display_name"].strip()
    for sp in ds.species_list:
        if sp not in labels:
            labels[sp] = _across_style.clean_species_display(sp)
    return labels


def format_clade_name(raw_nm: str) -> str:
    return raw_nm.capitalize() if raw_nm in ("rosids", "fabids") else raw_nm


def render_large_font_nodepie(
    focal_ctx: dict,
    node_to_counts: dict,
    palette_map: Dict[str, str],
    clade_bg_map: Dict[str, str],
    out_svg: Path,
) -> Dict:
    """Render Figure_S3 (EGT) or Figure_S4 (HGT) with maximized bold Arial Narrow typography & zero collisions."""
    focal_tree = focal_ctx["focal_tree"]
    leaves = focal_ctx["ordered_leaves"]
    n_leaves = len(leaves)

    active_cats = [
        c for c in ("Bacteria", "Chromalveolata", "Fungi", "Metazoa", "Amoebozoa", "Archaea", "Other_Euk", "Viruses")
        if any(d.get(c, 0) > 0 for d in node_to_counts.values())
    ]
    cat_colors = {c: palette_map.get(c, "#777777") for c in active_cats}
    leaf_txt = {lf: focal_ctx["leaf_display"].get(lf, lf) for lf in leaves}
    clade_cols = {cl: clade_bg_map.get(cl, col) for cl, col in focal_ctx["clade_colors"].items()}

    # Compact width (10.8 in) + generous row height (23.2 in -> 13.6 pt/row) so 9.8-pt species & 11-13 pt clade labels look huge!
    fig_w, fig_h = 10.8, 23.2
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    ax = fig.add_axes([0.035, 0.012, 0.945, 0.976])

    rcanvas = RectTreeCanvas(ax, focal_tree, leaf_order=leaves, use_age=False)
    rcanvas.draw_tree(
        leaf_clade_map=focal_ctx["leaf_clade"],
        clade_colors=clade_cols,
        default_color="#222222",
        lw=1.15,
        zorder=3,
    )
    rcanvas.draw_leaf_backgrounds_and_labels(
        leaf_to_text=leaf_txt,
        leaf_to_clade=focal_ctx["leaf_clade"],
        clade_colors=clade_cols,
        box_width_frac=0.50,
        fontsize=9.8,
        bg_alpha=0.40,
        zorder=2,
    )
    # Bolden all leaf species labels for crisp print legibility
    for t_el in ax.texts:
        t_el.set_fontweight("bold")

    _, x_max = ax.get_xlim()
    ax.set_xlim(-rcanvas.max_x * 0.19, x_max)

    origin_handles = [
        plt.Line2D(
            [0], [0],
            marker="o", color="none",
            markerfacecolor=cat_colors[c], markeredgecolor="none",
            markersize=10.5,
            label=("Chromalveolate" if c == "Chromalveolata" else ("Other Eukaryota" if c == "Other_Euk" else c)),
        )
        for c in active_cats
    ]
    clade_handles = [
        Patch(facecolor=clade_cols[cl], edgecolor="none", alpha=0.58, label=cl)
        for cl in dict.fromkeys(focal_ctx["leaf_clade"].get(lf, "") for lf in leaves) if cl
    ]

    leg1 = ax.legend(
        handles=origin_handles,
        title="Donor Origin",
        loc="lower left",
        bbox_to_anchor=(0.012, 0.012),
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e1",
        fontsize=12.2,
        title_fontsize=13.2,
        handletextpad=0.4,
        labelspacing=0.42,
    )
    leg1.get_title().set_fontweight("bold")
    for lt in leg1.get_texts():
        lt.set_fontweight("bold")
    leg1.set_zorder(15)
    ax.add_artist(leg1)

    leg2 = ax.legend(
        handles=clade_handles,
        title="Archaeplastida Clades",
        loc="lower left",
        bbox_to_anchor=(0.012, 0.032 + 0.0235 * (len(origin_handles) + 1.8)),
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e1",
        fontsize=12.0,
        title_fontsize=13.0,
        labelspacing=0.42,
    )
    leg2.get_title().set_fontweight("bold")
    for lt in leg2.get_texts():
        lt.set_fontweight("bold")
    leg2.set_zorder(15)

    max_node_tot = max((sum(d.values()) for d in node_to_counts.values()), default=0)
    rcanvas.draw_node_pies(
        fig,
        node_to_counts=node_to_counts,
        categories=active_cats,
        cat_colors=cat_colors,
        min_radius_in=0.062,
        max_radius_in=0.255,
        label_min_total=10**9,
        fontsize=8.0,
    )

    ov_ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], facecolor="none", zorder=25)
    ov_ax.set_xlim(0.0, 1.0)
    ov_ax.set_ylim(0.0, 1.0)
    ov_ax.axis("off")

    fig_w_in, fig_h_in = fig.get_size_inches()
    leaf_box_x0_fig, _ = fig.transFigure.inverted().transform(ax.transData.transform((rcanvas.max_x, 0.0)))

    pie_nodes = {n: sum(d.values()) for n, d in node_to_counts.items() if sum(d.values()) > 0}
    pie_fig_pos = {}
    for n, tot in pie_nodes.items():
        if n not in rcanvas.node_x:
            continue
        xd, yd = rcanvas.node_x[n], rcanvas.node_y[n]
        fx, fy = fig.transFigure.inverted().transform(ax.transData.transform((xd, yd)))
        scale = math.log10(tot + 1) / max(1e-6, math.log10(max(1, max_node_tot) + 1))
        r_in = 0.062 + scale * (0.255 - 0.062)
        pie_fig_pos[n] = (fx, fy, r_in / fig_w_in, r_in / fig_h_in)

    lbl_thresh = 2 if max_node_tot <= 2000 else 6
    # Reserve bottom-left legend exclusion box so no clade label ever overlaps legends!
    leg_excl_top = 0.032 + 0.0235 * (len(origin_handles) + len(clade_handles) + 4.2)
    placed_boxes = [(0.11, leg_excl_top * 0.5, 0.12, leg_excl_top * 0.52)]

    for n, tot in sorted(pie_nodes.items(), key=lambda kv: (-len(kv[0].get_leaves()), -kv[1])):
        if n not in pie_fig_pos:
            continue
        is_glauco_tip = n.is_leaf() and focal_ctx["leaf_clade"].get(n.name, "") in ("Glaucophyta", "Glaucocystophyceae")
        if n.is_leaf() and not is_glauco_tip:
            continue
        raw_sn = "Glaucocystophyceae" if is_glauco_tip else spi._node_clean_label(n)
        if not raw_sn or raw_sn.isdigit() or raw_sn.lower() in ("root", "eukaryota", "cellular organisms"):
            continue
        if not is_glauco_tip and (len(n.get_leaves()) < 3 or tot < lbl_thresh):
            continue

        sn = format_clade_name(raw_sn)
        lbl = f"{sn}\nn={tot:,}"
        fx, fy, rx, ry = pie_fig_pos[n]
        fs = 12.2 if tot >= 200 else (10.8 if tot >= 35 else 9.6)
        hw = max(0.030, max(len(sn), len(f"n={tot:,}")) * (0.0036 * fs / 8.5))
        hh = 0.0118 * (fs / 8.5)

        if is_glauco_tip:
            cands = [(fx - 0.25, fy - 0.010), (fx - 0.20, fy - 0.012)]
        else:
            cands = [
                (fx, fy - ry - hh - 0.0025),
                (fx - rx - hw - 0.004, fy - ry * 0.35),
                (fx - rx - hw - 0.004, fy + ry * 0.40),
                (fx, fy + ry + hh + 0.0025),
                (fx + rx + hw + 0.004, fy - ry * 0.35),
                (fx + rx + hw + 0.004, fy + ry * 0.40),
                (fx - rx - hw - 0.012, fy - ry - hh - 0.002),
                (fx + rx + hw + 0.010, fy - ry - hh - 0.002),
            ]

        for cx, cy in cands:
            if cx - hw < 0.004 or cx + hw > leaf_box_x0_fig - 0.004:
                continue
            if cy - hh < 0.006 or cy + hh > 0.994:
                continue
            hit_pie = any(
                abs(cx - mx) < (hw + mrx * 0.88) and abs(cy - my) < (hh + mry * 0.88)
                for m, (mx, my, mrx, mry) in pie_fig_pos.items()
            )
            hit_lbl = any(
                abs(cx - bx) < (hw + bhw + 0.002) and abs(cy - by) < (hh + bhh + 0.0018)
                for bx, by, bhw, bhh in placed_boxes
            )
            if not hit_pie and not hit_lbl:
                placed_boxes.append((cx, cy, hw, hh))
                ov_ax.text(
                    cx, cy, lbl,
                    ha="center", va="center",
                    fontsize=fs, fontweight="bold", color="#0f172a",
                    linespacing=1.02,
                    bbox={"boxstyle": "round,pad=0.06", "facecolor": "white", "edgecolor": "none", "alpha": 0.82},
                )
                break

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_svg), format="svg", facecolor="white")
    plt.close(fig)
    enforce_svg_arial_narrow(out_svg)
    return export_all_formats(out_svg)


def draw_large_vertical_bottom_species_tree(ax, focal_ctx):
    tree = focal_ctx["focal_tree"]
    leaves = focal_ctx["ordered_leaves"]
    n_sp = len(leaves)
    leaf_x = {lf: float(i) for i, lf in enumerate(leaves)}

    depths, node_x = {}, {}
    for n in tree.traverse("postorder"):
        if n.is_leaf():
            depths[n] = 0
            node_x[n] = leaf_x.get(n.name, 0.0)
        else:
            depths[n] = 1 + max(depths[c] for c in n.children)
            node_x[n] = sum(node_x[c] for c in n.children) / len(n.children)

    max_d = float(max(1, max(depths.values()) if depths else 1))
    node_y = {n: max_d - float(d) for n, d in depths.items()}
    band_h = max_d * 2.05

    clade_cols = {
        "Glaucophyta": "#2884a4",
        "Glaucocystophyceae": "#2884a4",
        "Rhodophyta": "#d9534f",
        "Chlorophyta": "#65c43b",
        "Streptophyta": "#3a8f3a",
    }
    for k, v in focal_ctx["clade_colors"].items():
        clade_cols.setdefault(k, v)

    def cl_col(node):
        cls = {focal_ctx["leaf_clade"].get(lf.name, "") for lf in node.get_leaves()} - {""}
        if len(cls) == 1:
            return clade_cols.get(next(iter(cls)), "#333333")
        return "#333333"

    segs, cols = [], []
    for n in tree.traverse("preorder"):
        if n.is_leaf():
            continue
        yp = node_y[n]
        xs = [node_x[c] for c in n.children]
        segs.append([(min(xs), yp), (max(xs), yp)])
        cols.append(cl_col(n))
        for c in n.children:
            xc, yc = node_x[c], node_y[c]
            segs.append([(xc, yp), (xc, yc)])
            cols.append(cl_col(c))
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=1.05, capstyle="round", zorder=3))

    # Maximized 8.4-pt bold-italic vertical species names across 123 columns (zero horizontal touch!)
    sp_fs = 8.4
    for i, lf in enumerate(leaves):
        cl = focal_ctx["leaf_clade"].get(lf, "")
        col = clade_cols.get(cl, "#dddddd")
        ax.add_patch(Rectangle((i - 0.5, 0.0), 1.0, max_d, facecolor=col, edgecolor="none", alpha=0.15, zorder=1))
        ax.add_patch(Rectangle((i - 0.5, max_d), 1.0, band_h, facecolor=col, edgecolor="none", alpha=0.42, zorder=2))
        disp = focal_ctx["leaf_display"].get(lf, lf)
        ax.text(
            i, max_d + band_h * 0.03, disp,
            rotation=90, va="bottom", ha="center",
            fontsize=sp_fs, fontweight="bold", fontstyle="italic", color="#0f172a", zorder=5,
        )

    runs = []
    cur_c, i0 = None, 0
    for i, lf in enumerate(leaves):
        cl = focal_ctx["leaf_clade"].get(lf, "")
        if cl != cur_c:
            if cur_c is not None:
                runs.append((cur_c, i0, i - 1))
            cur_c, i0 = cl, i
    if cur_c is not None:
        runs.append((cur_c, i0, n_sp - 1))

    for cl, s0, s1 in runs:
        if not cl:
            continue
        xm = (s0 + s1) / 2.0
        col = clade_cols.get(cl, "#222222")
        ax.plot([s0 - 0.35, s1 + 0.35], [-max_d * 0.07, -max_d * 0.07], color=col, lw=2.8, solid_capstyle="butt", zorder=5)
        if (s1 - s0) < 4:
            ax.text(
                xm + 0.2, -max_d * 0.14, cl,
                rotation=90, va="top", ha="center",
                fontsize=13.5, fontweight="bold", color=col, zorder=6,
            )
        else:
            ax.text(
                xm, -max_d * 0.14, cl,
                rotation=0, va="top", ha="center",
                fontsize=15.0, fontweight="bold", color=col, zorder=6,
            )

    ax.set_xlim(-0.5, n_sp - 0.5)
    ax.set_ylim(-max_d * 0.72, max_d + band_h * 1.04)
    ax.axis("off")


def render_large_font_abundance_matrix(
    partner_axis_title: str,
    phylum_sp_counts: dict,
    phylum_meta: dict,
    focal_ctx: dict,
    tax,
    out_svg: Path,
) -> Dict:
    """Render Figure_S5 (Origin) or Figure_S6 (Destination) with ~2x larger bold Arial Narrow fonts throughout."""
    focal_leaves = focal_ctx["ordered_leaves"]
    n_sp = len(focal_leaves)

    phylum_to_tx = {pk: meta["taxid"] for pk, meta in phylum_meta.items() if meta.get("taxid") in tax.parent_of}
    if phylum_to_tx:
        phy_tree = tax.build_species_tree(phylum_to_tx, collapse_singletons=True)
        phy_order = [lf.name for lf in phy_tree.get_leaves()]
        for pk in sorted(phylum_meta.keys()):
            if pk not in phy_order:
                phy_order.append(pk)
    else:
        phy_tree = None
        phy_order = sorted(phylum_meta.keys())

    n_phy = max(1, len(phy_order))
    mat = np.zeros((n_phy, n_sp), dtype=int)
    for i, pk in enumerate(phy_order):
        sp_cnt = phylum_sp_counts.get(pk, {})
        for j, sp in enumerate(focal_leaves):
            mat[i, j] = int(sp_cnt.get(sp, 0))

    row_totals = mat.sum(axis=1)
    max_cell = int(mat.max()) if mat.size > 0 else 0

    # Generous row height (0.24 in = 17.3 pt per phylum) & column width (0.135 in = 9.7 pt per species) so 11-pt & 8.4-pt bold fonts never collide!
    fig_h = max(15.5, n_phy * 0.240 + 6.8)
    fig_w = 24.2
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    gs = fig.add_gridspec(
        2, 3,
        width_ratios=[4.35, 16.5, 2.55],
        height_ratios=[max(4.6, n_phy * 0.225), 5.6],
        wspace=0.022,
        hspace=0.020,
        left=0.022, right=0.985, top=0.958, bottom=0.022,
    )

    ax_ptree = fig.add_subplot(gs[0, 0])
    ax_mat = fig.add_subplot(gs[0, 1])
    ax_bar = fig.add_subplot(gs[0, 2])
    ax_leg = fig.add_subplot(gs[1, 0])
    ax_stree = fig.add_subplot(gs[1, 1])
    ax_empty = fig.add_subplot(gs[1, 2])
    ax_empty.axis("off")

    palette = dict(spi.ORIGIN_PALETTE)
    phy_kgd_map = {pk: phylum_meta[pk]["kgd"] for pk in phy_order}
    if phy_tree is not None and len(phy_tree.get_leaves()) > 0:
        pcanvas = RectTreeCanvas(ax_ptree, phy_tree, leaf_order=[pk for pk in phy_order if pk in phylum_to_tx], use_age=False)
        pcanvas.draw_tree(leaf_clade_map=phy_kgd_map, clade_colors=palette, default_color="#444444", lw=1.05, zorder=3)
        max_px = pcanvas.max_x
        labeled_k = set()
        placed_ky = []
        for nd in phy_tree.traverse("preorder"):
            if nd.is_leaf():
                continue
            sn = spi._node_clean_label(nd)
            if sn in ("Bacteria", "Archaea", "Fungi", "Metazoa", "Chromalveolata", "Viruses", "Amoebozoa") and sn not in labeled_k and len(nd.get_leaves()) >= 2:
                xd, yd = pcanvas.node_x[nd], pcanvas.node_y[nd]
                if any(abs(yd - py) < 2.2 for py in placed_ky):
                    continue
                labeled_k.add(sn)
                placed_ky.append(yd)
                disp_sn = "Chromalveolate" if sn == "Chromalveolata" else sn
                ax_ptree.text(
                    xd - max_px * 0.02, yd, disp_sn,
                    ha="right", va="center", fontsize=12.0, fontweight="bold",
                    color=palette.get(sn, "#222222"),
                    bbox={"boxstyle": "round,pad=0.08", "facecolor": "white", "edgecolor": "none", "alpha": 0.88},
                    zorder=6,
                )
    else:
        max_px = 1.0

    # Large bold 10.8-pt phylum names!
    phy_fs = 10.8 if n_phy >= 70 else 11.4
    for i, pk in enumerate(phy_order):
        disp = phylum_meta[pk]["name"]
        kgd = phylum_meta[pk]["kgd"]
        col = palette.get(kgd, "#666666")
        ax_ptree.scatter([max_px * 1.02], [i], s=32, marker="s", color=col, zorder=5)
        ax_ptree.text(max_px * 1.06, i, disp, va="center", ha="left",
                      fontsize=phy_fs, fontweight="bold", color="#0f172a", zorder=5)

    ax_ptree.set_xlim(-max_px * 0.30, max_px * 2.28)
    ax_ptree.set_ylim(n_phy - 0.5, -0.5)
    ax_ptree.axis("off")
    ax_ptree.set_title(partner_axis_title, fontsize=17.5, fontweight="bold", pad=12, color="#0f172a")

    for i in range(n_phy):
        ax_mat.axhline(i, color="#e5e7eb", lw=0.45, zorder=0)
    for j in range(0, n_sp, 5):
        ax_mat.axvline(j, color="#f1f5f9", lw=0.4, zorder=0)

    max_area = 185.0
    def area_for_val(v):
        if max_cell <= 0 or v <= 0:
            return 0.0
        return 8.0 + (float(v) / float(max_cell)) * (max_area - 8.0)

    nz_rows, nz_cols = np.nonzero(mat)
    if len(nz_rows) > 0:
        xs = nz_cols.astype(float)
        ys = nz_rows.astype(float)
        vals = mat[nz_rows, nz_cols]
        areas = np.array([area_for_val(v) for v in vals])
        b_cols = [palette.get(phylum_meta[phy_order[r]]["kgd"], "#3182bd") for r in nz_rows]
        ax_mat.scatter(xs, ys, s=areas, c=b_cols, alpha=0.66, edgecolors=b_cols, linewidths=0.55, zorder=4)

    ax_mat.set_xlim(-0.5, n_sp - 0.5)
    ax_mat.set_ylim(n_phy - 0.5, -0.5)
    ax_mat.set_xticks([])
    ax_mat.set_yticks([])
    for spn in ax_mat.spines.values():
        spn.set_color("#cbd5e1")
        spn.set_linewidth(0.75)
    ax_mat.set_title("Absolute count distribution", fontsize=17.5, fontweight="bold", pad=12, color="#0f172a")

    bar_cols = [palette.get(phylum_meta[pk]["kgd"], "#3182bd") for pk in phy_order]
    ax_bar.barh(np.arange(n_phy), row_totals, height=0.68, color=bar_cols, alpha=0.90, edgecolor="none", zorder=3)
    ax_bar.set_ylim(n_phy - 0.5, -0.5)
    ax_bar.set_yticks([])
    rmax = max(1, int(row_totals.max())) if row_totals.size > 0 else 1
    ax_bar.set_xlim(0, rmax * 1.14)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.spines["left"].set_linewidth(0.95)
    ax_bar.spines["bottom"].set_linewidth(0.95)
    ax_bar.grid(axis="x", linestyle="--", lw=0.55, color="#cbd5e1", zorder=0)
    ax_bar.set_title("Absolute Count", fontsize=17.5, fontweight="bold", pad=12, color="#0f172a")
    ax_bar.tick_params(axis="x", labelsize=12.5, length=4.5, width=1.0)
    for tl in ax_bar.get_xticklabels():
        tl.set_fontweight("bold")

    draw_large_vertical_bottom_species_tree(ax_stree, focal_ctx)

    ax_leg.axis("off")
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)
    if max_cell > 0:
        ax_leg.text(0.03, 0.96, f"Bubble Scale (Max = {max_cell:,})", fontsize=14.2, fontweight="bold", color="#0f172a", va="top")
        for idx, pct in enumerate((0.25, 0.50, 0.75, 1.00)):
            val_ref = max(1, int(round(max_cell * pct)))
            yy = 0.81 - idx * 0.115
            ax_leg.scatter([0.14], [yy], s=area_for_val(val_ref), facecolor="none", edgecolor="#0f172a", linewidths=1.25)
            ax_leg.text(0.26, yy, f"{int(pct * 100)}% ({val_ref:,})", va="center", ha="left",
                        fontsize=12.8, fontweight="bold", color="#0f172a")

    present_k = list(dict.fromkeys(phylum_meta[pk]["kgd"] for pk in phy_order))
    k_handles = [
        Patch(
            facecolor=palette.get(k, "#666666"),
            edgecolor="none",
            alpha=0.88,
            label=("Chromalveolate" if k == "Chromalveolata" else ("Other Eukaryota" if k == "Other_Euk" else k)),
        )
        for k in present_k
    ]
    if k_handles:
        leg = ax_leg.legend(
            handles=k_handles,
            title="Outgroup Supergroups",
            loc="lower left",
            bbox_to_anchor=(0.01, 0.01),
            frameon=True,
            facecolor="white",
            edgecolor="#cbd5e1",
            fontsize=11.8,
            title_fontsize=13.2,
            ncol=2 if len(k_handles) > 4 else 1,
            columnspacing=0.9,
            handlelength=1.3,
        )
        leg.get_title().set_fontweight("bold")
        for lt in leg.get_texts():
            lt.set_fontweight("bold")

    fig.text(0.014, 0.990, "A", fontsize=22.5, fontweight="bold", color="#0f172a", ha="left", va="top")
    fig.text(0.205, 0.990, "B", fontsize=22.5, fontweight="bold", color="#0f172a", ha="left", va="top")
    fig.text(0.875, 0.990, "C", fontsize=22.5, fontweight="bold", color="#0f172a", ha="left", va="top")

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_svg), format="svg", facecolor="white")
    plt.close(fig)
    enforce_svg_arial_narrow(out_svg)
    return export_all_formats(out_svg)


def main() -> int:
    configure_arial_narrow()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIN_SUPP_DIR.mkdir(parents=True, exist_ok=True)

    _ddir, ds, tax, _aux = resolve_data_and_tax(str(CLEAN_DATA_DIR))
    sp_labels = load_clean_species_labels(ds)
    focal_ctx = spi._build_focal_context(ds, tax, egt_mode="auto")
    focal_ctx["leaf_display"] = sp_labels
    active_egt = focal_ctx["active_egt"]

    # 1. Tally EGT (Figure_S3), Inclusive HGT (Figure_S4), Origin Matrix (Figure_S5), Destination Matrix (Figure_S6)
    egt_counts: dict = defaultdict(Counter)
    hgt_counts: dict = defaultdict(Counter)
    rec_counts: dict = defaultdict(Counter)
    rec_meta: dict = {}
    don_counts: dict = defaultdict(Counter)
    don_meta: dict = {}

    for sp in ds.species_list:
        for r in ds.records_by_species.get(sp, []):
            raw_role = r.get("role", "unresolved")
            is_inferred = False
            if raw_role in ("asReceptor", "asDonor"):
                eff_role = raw_role
            elif r.get("msmh_out") and not spi._is_partner_focal(tax, focal_ctx, "", r["msmh_out"]):
                eff_role = "asReceptor"
                is_inferred = True
            else:
                eff_role = None

            if eff_role == "asReceptor":
                d_str, m_out = r.get("donor_node", ""), r.get("msmh_out", "")
                if not spi._is_partner_focal(tax, focal_ctx, d_str, m_out):
                    f_node = spi._map_focal_node("" if is_inferred else r.get("receptor_node", ""), r, focal_ctx, tax)
                    kgd = tax.classify_high_taxon(d_str, m_out)
                    if kgd == "Unknown":
                        kgd = "Other_Euk"
                    if f_node is not None:
                        hgt_counts[f_node][kgd] += 1
                        if tax.node_is_egt(d_str, m_out, active_egt):
                            egt_counts[f_node][kgd] += 1

                    seen_p = set()
                    tokens = [t.strip() for t in m_out.split(",") if t.strip()] or [""]
                    for tok in tokens:
                        if tok and spi._is_partner_focal(tax, focal_ctx, "", tok):
                            continue
                        p_nm, p_tx, pkgd = spi._resolve_partner_phylum_smart(tax, d_str, tok)
                        if not p_nm:
                            continue
                        pkey = f"{p_nm}__{p_tx}" if p_tx else p_nm
                        if pkey not in seen_p:
                            seen_p.add(pkey)
                            rec_counts[pkey][sp] += 1
                            rec_meta[pkey] = {"name": p_nm, "taxid": p_tx, "kgd": ("Other_Euk" if pkgd == "Unknown" else pkgd)}

            if raw_role == "asDonor":
                p_node_str, p_mmsh = spi._resolve_donor_partner_for_asdonor(r, tax, focal_ctx)
                if not spi._is_partner_focal(tax, focal_ctx, p_node_str, p_mmsh):
                    seen_p = set()
                    tokens = [t.strip() for t in (p_mmsh or "").split(",") if t.strip()] or [""]
                    for tok in tokens:
                        if tok and spi._is_partner_focal(tax, focal_ctx, "", tok):
                            continue
                        p_nm, p_tx, pkgd = spi._resolve_partner_phylum_smart(tax, p_node_str, tok)
                        if not p_nm:
                            continue
                        pkey = f"{p_nm}__{p_tx}" if p_tx else p_nm
                        if pkey not in seen_p:
                            seen_p.add(pkey)
                            don_counts[pkey][sp] += 1
                            don_meta[pkey] = {"name": p_nm, "taxid": p_tx, "kgd": ("Other_Euk" if pkgd == "Unknown" else pkgd)}

    pal_s3 = {"Bacteria": "#1f5aa6", "Chromalveolata": "#5c2d16", "Fungi": "#1b7837", "Metazoa": "#c67b3c",
              "Archaea": "#6a3d9a", "Amoebozoa": "#9e4b56", "Other_Euk": "#8c6d31", "Viruses": "#c55a99"}
    pal_s4 = {"Bacteria": "#1f5aa6", "Chromalveolata": "#7a6332", "Fungi": "#2b6e3f", "Metazoa": "#c67b3c",
              "Archaea": "#6a3d9a", "Amoebozoa": "#9e4b56", "Other_Euk": "#8c6d31", "Viruses": "#b85696"}
    bg_map = {"Glaucophyta": "#2b6cb0", "Glaucocystophyceae": "#2b6cb0", "Rhodophyta": "#e06d53",
              "Chlorophyta": "#a3d95b", "Streptophyta": "#52a752"}

    m3 = render_large_font_nodepie(focal_ctx, egt_counts, pal_s3, bg_map, OUT_DIR / "Figure_S3_LargeFont.svg")
    m4 = render_large_font_nodepie(focal_ctx, hgt_counts, pal_s4, bg_map, OUT_DIR / "Figure_S4_LargeFont.svg")
    m5 = render_large_font_abundance_matrix("Phyla of Gene Origin", rec_counts, rec_meta, focal_ctx, tax, OUT_DIR / "Figure_S5_LargeFont.svg")
    m6 = render_large_font_abundance_matrix("Phyla of Gene Destination", don_counts, don_meta, focal_ctx, tax, OUT_DIR / "Figure_S6_LargeFont.svg")

    # Promote all 4 finalized large-font plates directly into 00_Finalized_Approved_Figures/Supplementary_Figures/Figure_S3..S6!
    for idx in (3, 4, 5, 6):
        for ext in (".pdf", ".svg", ".png", ".tif"):
            shutil.copy2(OUT_DIR / f"Figure_S{idx}_LargeFont{ext}", FIN_SUPP_DIR / f"Figure_S{idx}{ext}")

    print("Built & promoted large-font S3..S6:", m3, m4, m5, m6)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
