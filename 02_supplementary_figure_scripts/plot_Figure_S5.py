#!/usr/bin/env python3
"""Standalone 0-Token Raw-Data Computation & 4-Layer SVG Builder for `Figure_S4`.

Reproduces Original iMeta Figure S4 / TU100Pro Figure S7 (`CombinedPDF.pdf` p.52):
Homologous abundance matrix of exogenous `asReceptor` HGT acquisitions (`inclusive` exogenous HGT cohort =
9,881 acquired genes across 123 quality-controlled Archaeplastida genomes) across external donor phyla (left
NCBI taxonomy tree) and 123 Archaeplastida species (bottom phylogeny), in 100% Arial Narrow, uppercase A/B/C
badges, clean italic species binomials, and zero AI banner titles.
LLM / API Token Cost: 0
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S5: External donor phyla abundance matrix (Phyla of Gene Origin; 114 phyla x 123 species).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S5.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import argparse
import csv
import math
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from lxml import etree

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch, Rectangle

SLOT_DIR = Path(__file__).resolve().parents[1]
CODE_DIR = Path(__file__).resolve().parent
ENGINE_DIR = SLOT_DIR.parent / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import resolve_data_and_tax
from svg_composer import sculpt_standalone_svg_to_4layers
from across_lib import style as _across_style
from across_lib import skills_phylo_itol as spi
from across_lib.phylo_canvas import RectTreeCanvas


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
        "svg.hashsalt": "imeta_figs4_arial_narrow_v1",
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
        if st and "font-family" in st:
            el.set("style", font_re.sub("font-family: 'Arial Narrow'", st))
    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def load_clean_species_labels(ds) -> dict[str, str]:
    tsv = CODE_DIR / "species_display.tsv"
    labels: dict[str, str] = {}
    if tsv.is_file():
        with tsv.open(encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                labels[r["species_id"]] = r["display_name"].strip()
    for sp in ds.species_list:
        if sp not in labels:
            labels[sp] = _across_style.clean_species_display(sp)
    return labels


def draw_vertical_bottom_species_tree(ax, focal_ctx):
    tree = focal_ctx["focal_tree"]
    leaves = focal_ctx["ordered_leaves"]
    n_sp = len(leaves)
    leaf_x = {lf: float(i) for i, lf in enumerate(leaves)}

    depths = {}
    node_x = {}
    for n in tree.traverse("postorder"):
        if n.is_leaf():
            depths[n] = 0
            node_x[n] = leaf_x.get(n.name, 0.0)
        else:
            depths[n] = 1 + max(depths[c] for c in n.children)
            node_x[n] = sum(node_x[c] for c in n.children) / len(n.children)

    max_d = float(max(1, max(depths.values()) if depths else 1))
    node_y = {n: max_d - float(d) for n, d in depths.items()}
    band_h = max_d * 1.28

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
            return clade_cols.get(next(iter(cls)), "#444444")
        return "#444444"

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
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.75, capstyle="round", zorder=3))

    sp_fs = max(4.4, min(5.6, 540.0 / max(40, n_sp)))
    for i, lf in enumerate(leaves):
        cl = focal_ctx["leaf_clade"].get(lf, "")
        col = clade_cols.get(cl, "#dddddd")
        ax.add_patch(Rectangle((i - 0.5, 0.0), 1.0, max_d, facecolor=col, edgecolor="none", alpha=0.14, zorder=1))
        ax.add_patch(Rectangle((i - 0.5, max_d), 1.0, band_h, facecolor=col, edgecolor="none", alpha=0.40, zorder=2))
        disp = focal_ctx["leaf_display"].get(lf, lf)
        ax.text(
            i, max_d + band_h * 0.03, disp,
            rotation=90, va="bottom", ha="center",
            fontsize=sp_fs, fontstyle="italic", color="#111111", zorder=5,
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
        ax.plot([s0 - 0.32, s1 + 0.32], [-max_d * 0.06, -max_d * 0.06], color=col, lw=2.0, solid_capstyle="butt", zorder=5)
        if (s1 - s0) < 4:
            ax.text(
                xm - 0.2, -max_d * 0.12, cl,
                rotation=90, va="top", ha="center",
                fontsize=8.8, fontweight="bold", color=col, zorder=6,
            )
        else:
            ax.text(
                xm, -max_d * 0.12, cl,
                rotation=0, va="top", ha="center",
                fontsize=9.2, fontweight="bold", color=col, zorder=6,
            )

    ax.set_xlim(-0.5, n_sp - 0.5)
    ax.set_ylim(-max_d * 0.58, max_d + band_h * 1.03)
    ax.axis("off")


def render_abundance_matrix(
    partner_axis_title: str,
    phylum_sp_counts: dict,
    phylum_meta: dict,
    focal_ctx: dict,
    tax,
    out_svg: Path,
    tsv_path: Path,
) -> dict:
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

    fig_h = max(12.2, n_phy * 0.195 + 4.8)
    fig_w = max(16.4, n_sp * 0.095 + 5.8)
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    gs = fig.add_gridspec(
        2, 3,
        width_ratios=[3.65, max(6.8, n_sp * 0.066), 1.65],
        height_ratios=[max(3.6, n_phy * 0.12), 2.55],
        wspace=0.025,
        hspace=0.022,
        left=0.03, right=0.98, top=0.955, bottom=0.025,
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
        pcanvas.draw_tree(leaf_clade_map=phy_kgd_map, clade_colors=palette, default_color="#555555", lw=0.75, zorder=3)
        max_px = pcanvas.max_x
        labeled_k = set()
        placed_ky = []
        for nd in phy_tree.traverse("preorder"):
            if nd.is_leaf():
                continue
            sn = spi._node_clean_label(nd)
            if sn in ("Bacteria", "Archaea", "Fungi", "Metazoa", "Chromalveolata", "Viruses", "Amoebozoa") and sn not in labeled_k and len(nd.get_leaves()) >= 2:
                xd, yd = pcanvas.node_x[nd], pcanvas.node_y[nd]
                if any(abs(yd - py) < 1.6 for py in placed_ky):
                    continue
                labeled_k.add(sn)
                placed_ky.append(yd)
                disp_sn = "Chromalveolate" if sn == "Chromalveolata" else sn
                ax_ptree.text(
                    xd - max_px * 0.025, yd, disp_sn,
                    ha="right", va="center", fontsize=7.0, fontweight="bold",
                    color=palette.get(sn, "#333333"),
                    bbox={"boxstyle": "round,pad=0.06", "facecolor": "white", "edgecolor": "none", "alpha": 0.85},
                    zorder=6,
                )
    else:
        max_px = 1.0

    phy_fs = max(5.6, min(7.4, 380.0 / max(25, n_phy)))
    for i, pk in enumerate(phy_order):
        disp = phylum_meta[pk]["name"]
        kgd = phylum_meta[pk]["kgd"]
        col = palette.get(kgd, "#666666")
        ax_ptree.scatter([max_px * 1.02], [i], s=16, marker="s", color=col, zorder=5)
        ax_ptree.text(max_px * 1.055, i, disp, va="center", ha="left", fontsize=phy_fs, color="#111111", zorder=5)

    ax_ptree.set_xlim(-max_px * 0.25, max_px * 2.00)
    ax_ptree.set_ylim(n_phy - 0.5, -0.5)
    ax_ptree.axis("off")
    ax_ptree.set_title(partner_axis_title, fontsize=10.5, fontweight="bold", pad=8)

    # Central Bubble Matrix
    for i in range(n_phy):
        ax_mat.axhline(i, color="#eeeeee", lw=0.35, zorder=0)
    for j in range(0, n_sp, 5):
        ax_mat.axvline(j, color="#f4f4f4", lw=0.3, zorder=0)

    max_area = max(36.0, min(220.0, (560.0 / max(15, n_phy)) ** 2 * 0.85))

    def area_for_val(v):
        if max_cell <= 0 or v <= 0:
            return 0.0
        return 4.5 + (float(v) / float(max_cell)) * (max_area - 4.5)

    nz_rows, nz_cols = np.nonzero(mat)
    if len(nz_rows) > 0:
        xs = nz_cols.astype(float)
        ys = nz_rows.astype(float)
        vals = mat[nz_rows, nz_cols]
        areas = np.array([area_for_val(v) for v in vals])
        b_cols = [palette.get(phylum_meta[phy_order[r]]["kgd"], "#3182bd") for r in nz_rows]
        ax_mat.scatter(xs, ys, s=areas, c=b_cols, alpha=0.62, edgecolors=b_cols, linewidths=0.45, zorder=4)

    ax_mat.set_xlim(-0.5, n_sp - 0.5)
    ax_mat.set_ylim(n_phy - 0.5, -0.5)
    ax_mat.set_xticks([])
    ax_mat.set_yticks([])
    for spn in ax_mat.spines.values():
        spn.set_color("#cccccc")
        spn.set_linewidth(0.55)
    ax_mat.set_title("Absolute count distribution", fontsize=10.5, fontweight="bold", pad=8)

    # Right Horizontal Bar Chart
    bar_cols = [palette.get(phylum_meta[pk]["kgd"], "#3182bd") for pk in phy_order]
    ax_bar.barh(np.arange(n_phy), row_totals, height=0.62, color=bar_cols, alpha=0.88, edgecolor="none", zorder=3)
    ax_bar.set_ylim(n_phy - 0.5, -0.5)
    ax_bar.set_yticks([])
    rmax = max(1, int(row_totals.max())) if row_totals.size > 0 else 1
    ax_bar.set_xlim(0, rmax * 1.12)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.grid(axis="x", linestyle="--", lw=0.4, color="#dcdcdc", zorder=0)
    ax_bar.set_title("Absolute Count", fontsize=10.5, fontweight="bold", pad=8)
    ax_bar.tick_params(axis="x", labelsize=7.8)

    # Bottom Vertical Species Tree
    draw_vertical_bottom_species_tree(ax_stree, focal_ctx)

    # Bottom-Left Scale + Supergroup Legend
    ax_leg.axis("off")
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)
    if max_cell > 0:
        ax_leg.text(0.06, 0.92, f"Bubble Scale (Max = {max_cell:,})", fontsize=8.6, fontweight="bold", color="#222222", va="top")
        for idx, pct in enumerate((0.25, 0.50, 0.75, 1.00)):
            val_ref = max(1, int(round(max_cell * pct)))
            yy = 0.77 - idx * 0.125
            ax_leg.scatter([0.16], [yy], s=area_for_val(val_ref), facecolor="none", edgecolor="#222222", linewidths=0.85)
            ax_leg.text(0.28, yy, f"{int(pct * 100)}% ({val_ref:,})", va="center", ha="left", fontsize=7.8, color="#222222")

    present_k = list(dict.fromkeys(phylum_meta[pk]["kgd"] for pk in phy_order))
    k_handles = [
        Patch(
            facecolor=palette.get(k, "#666666"),
            edgecolor="none",
            alpha=0.85,
            label=("Chromalveolate" if k == "Chromalveolata" else ("Other Eukaryota" if k == "Other_Euk" else k)),
        )
        for k in present_k
    ]
    if k_handles:
        leg = ax_leg.legend(
            handles=k_handles,
            title="Outgroup Supergroups",
            loc="lower left",
            bbox_to_anchor=(0.04, 0.01),
            frameon=True,
            facecolor="white",
            edgecolor="#dcdcdc",
            fontsize=7.6,
            title_fontsize=8.0,
            ncol=2 if len(k_handles) > 4 else 1,
        )
        leg.get_title().set_fontweight("bold")

    # Uppercase bold A, B, C badges aligned cleanly above the 3 columns (zero AI title banner!)
    fig.text(0.022, 0.985, "A", fontsize=15.5, fontweight="bold", color="#111111", ha="left", va="top")
    fig.text(0.305, 0.985, "B", fontsize=15.5, fontweight="bold", color="#111111", ha="left", va="top")
    fig.text(0.848, 0.985, "C", fontsize=15.5, fontweight="bold", color="#111111", ha="left", va="top")

    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    with tsv_path.open("w", encoding="utf-8") as wf:
        wf.write("phylum\ttaxid\tkingdom\ttotal_count\t" + "\t".join(focal_leaves) + "\n")
        for i, pk in enumerate(phy_order):
            m = phylum_meta[pk]
            wf.write(
                f"{m['name']}\t{m['taxid']}\t{m['kgd']}\t{int(row_totals[i])}\t"
                + "\t".join(str(int(mat[i, j])) for j in range(n_sp))
                + "\n"
            )

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    tmp_svg = out_svg.parent / f".tmp_{out_svg.stem}_mpl.svg"
    try:
        fig.savefig(str(tmp_svg), format="svg", facecolor="white", bbox_inches="tight", pad_inches=0.06)
        plt.close(fig)
        sculpt_standalone_svg_to_4layers(tmp_svg, out_svg, [])
        enforce_svg_arial_narrow(out_svg)
    finally:
        if tmp_svg.exists():
            tmp_svg.unlink()

    top_phyla = sorted(
        ((phylum_meta[pk]["name"], int(row_totals[i])) for i, pk in enumerate(phy_order)),
        key=lambda kv: -kv[1],
    )[:8]
    return {
        "n_phyla": len(phy_order),
        "n_species": n_sp,
        "total_assignments": int(row_totals.sum()),
        "max_cell": max_cell,
        "top_phyla": top_phyla,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="0-Token Raw-Data -> 4-Layer SVG Builder for Figure_S4")
    ap.add_argument("--data-dir", default="", help="Optional raw dataset directory override")
    ap.add_argument("--au-tsv", default="", help="Unused CLI compatibility option")
    ap.add_argument("--wetlab-source", default="", help="Unused CLI compatibility option")
    ap.add_argument("--out-svg", required=True, help="Output 4-layer SVG path")
    args = ap.parse_args()

    configure_arial_narrow()
    _ddir, ds, tax, _aux = resolve_data_and_tax(args.data_dir)
    sp_labels = load_clean_species_labels(ds)

    focal_ctx = spi._build_focal_context(ds, tax, egt_mode="auto")
    focal_ctx["leaf_display"] = sp_labels

    rec_counts: dict = defaultdict(Counter)
    rec_meta: dict = {}
    n_proteins = 0

    for sp in ds.species_list:
        for r in ds.records_by_species.get(sp, []):
            raw_role = r.get("role", "unresolved")
            if raw_role in ("asReceptor", "asDonor"):
                eff_role = raw_role
            elif r.get("msmh_out") and not spi._is_partner_focal(tax, focal_ctx, "", r["msmh_out"]):
                eff_role = "asReceptor"
            else:
                continue

            if eff_role == "asReceptor":
                d_str, m_out = r.get("donor_node", ""), r.get("msmh_out", "")
                if spi._is_partner_focal(tax, focal_ctx, d_str, m_out):
                    continue
                n_proteins += 1
                seen_p = set()
                tokens = [t.strip() for t in m_out.split(",") if t.strip()] or [""]
                for tok in tokens:
                    if tok and spi._is_partner_focal(tax, focal_ctx, "", tok):
                        continue
                    p_nm, p_tx, kgd = spi._resolve_partner_phylum_smart(tax, d_str, tok)
                    if not p_nm:
                        continue
                    pkey = f"{p_nm}__{p_tx}" if p_tx else p_nm
                    if pkey not in seen_p:
                        seen_p.add(pkey)
                        rec_counts[pkey][sp] += 1
                        rec_meta[pkey] = {
                            "name": p_nm,
                            "taxid": p_tx,
                            "kgd": ("Other_Euk" if kgd == "Unknown" else kgd),
                        }

    out_dir = SLOT_DIR / "outputs"
    stats = render_abundance_matrix(
        partner_axis_title="Phyla of Gene Origin",
        phylum_sp_counts=rec_counts,
        phylum_meta=rec_meta,
        focal_ctx=focal_ctx,
        tax=tax,
        out_svg=Path(args.out_svg),
        tsv_path=out_dir / "Figure_S4_Receptor_Phylum_Matrix_inclusive.tsv",
    )

    top_str = ", ".join(f"*{nm}* (`{cnt:,}`)" for nm, cnt in stats["top_phyla"])
    cap = [
        f"# Figure S4. Phylogenetic abundance matrix of external donor phyla across {stats['n_species']} Archaeplastida genomes (`asReceptor` HGT)",
        "",
        f"**A.** Left, NCBI taxonomic phylogeny of `{stats['n_phyla']}` external outgroup phyla/classes represented among donor homologs of `{n_proteins:,}` horizontally acquired Archaeplastida proteins (`inclusive` exogenous `asReceptor` HGT cohort across `{stats['n_species']}` genomes); bottom, species tree of `{stats['n_species']}` Archaeplastida assemblies colored by major focal clade (`Glaucophyta`, `Rhodophyta`, `Chlorophyta`, and `Streptophyta`).",
        "",
        f"**B.** Phylum-by-species homologous abundance matrix (`{stats['total_assignments']:,}` total protein-to-donor-phylum homolog assignments; bubble area scaled proportionally to single-cell maximum `{stats['max_cell']:,}`, with `25%`, `50%`, `75%`, and `100%` reference circles shown at lower left and bubble color denoting donor supergroup).",
        "",
        f"**C.** Cumulative horizontal gene counts across all `{stats['n_species']}` Archaeplastida genomes for each external donor phylum. Leading external donor phyla are {top_str}.",
    ]
    (out_dir / "Figure_S4_caption_updated.md").write_text("\n".join(cap) + "\n", encoding="utf-8")
    print(f"[plot_data OK] Figure_S4 raw layered SVG (phyla={stats['n_phyla']}, assignments={stats['total_assignments']:,}) -> {args.out_svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
