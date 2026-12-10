#!/usr/bin/env python3
"""Standalone 0-Token Raw-Data Computation & 4-Layer SVG Builder for `Figure_S2`.

Reproduces Original iMeta Figure S2 (vector reference `data/external_assay_inputs S3.pdf`):
Phylogenetic distribution of endosymbiotic gene transfer (`EGT asReceptor`, `inclusive` exogenous cohort)
across every evolutionary node of the finalized 123-genome Archaeplastida species tree, in 100% Arial Narrow,
with clean italic species binomials and zero AI banner titles.
LLM / API Token Cost: 0
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S3: Nodal phylogenetic distribution of 2,496 EGT genes across 123 Archaeplastida genomes.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S3.svg', help="Output figure or table path")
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
from matplotlib.patches import Circle, Patch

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
        "svg.hashsalt": "imeta_figs2_arial_narrow_v1",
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


NODEPIE_PALETTE = {
    "Bacteria": "#1f5aa6",
    "Chromalveolata": "#5c2d16",
    "Fungi": "#1b7837",
    "Metazoa": "#c67b3c",
    "Archaea": "#6a3d9a",
    "Amoebozoa": "#9e4b56",
    "Other_Euk": "#8c6d31",
    "Viruses": "#c55a99",
}

CLADE_BG_COLORS = {
    "Glaucophyta": "#2b6cb0",
    "Glaucocystophyceae": "#2b6cb0",
    "Rhodophyta": "#e06d53",
    "Chlorophyta": "#a3d95b",
    "Streptophyta": "#4da64d",
}


def format_clade_name(raw_nm: str) -> str:
    if raw_nm in ("rosids", "fabids"):
        return raw_nm.capitalize()
    return raw_nm


def render_clean_nodepie(
    focal_ctx: dict,
    node_to_counts: dict,
    out_svg: Path,
    tsv_out: Path,
) -> dict:
    focal_tree = focal_ctx["focal_tree"]
    leaves = focal_ctx["ordered_leaves"]
    n_leaves = len(leaves)

    active_cats = [
        c for c in ("Bacteria", "Chromalveolata", "Archaea", "Fungi", "Metazoa", "Amoebozoa", "Other_Euk", "Viruses")
        if any(d.get(c, 0) > 0 for d in node_to_counts.values())
    ]
    if not active_cats:
        active_cats = ["Bacteria", "Chromalveolata"]
    cat_colors = {c: NODEPIE_PALETTE.get(c, "#777777") for c in active_cats}

    leaf_txt = {lf: focal_ctx["leaf_display"].get(lf, lf) for lf in leaves}
    clade_cols = {cl: CLADE_BG_COLORS.get(cl, col) for cl, col in focal_ctx["clade_colors"].items()}

    fig_w, fig_h = 11.6, max(18.5, n_leaves * 0.168)
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    ax = fig.add_axes([0.045, 0.02, 0.92, 0.96])

    rcanvas = RectTreeCanvas(ax, focal_tree, leaf_order=leaves, use_age=False)
    rcanvas.draw_tree(
        leaf_clade_map=focal_ctx["leaf_clade"],
        clade_colors=clade_cols,
        default_color="#333333",
        lw=0.85,
        zorder=3,
    )
    rcanvas.draw_leaf_backgrounds_and_labels(
        leaf_to_text=leaf_txt,
        leaf_to_clade=focal_ctx["leaf_clade"],
        clade_colors=clade_cols,
        box_width_frac=0.38,
        fontsize=6.5,
        bg_alpha=0.42,
        zorder=2,
    )
    _, x_max = ax.get_xlim()
    ax.set_xlim(-rcanvas.max_x * 0.14, x_max)

    # Clean bottom-left legends (matching original Figure S3 / Figure S5 layout, zero AI title!)
    tot_by_cat = Counter()
    for d in node_to_counts.values():
        tot_by_cat.update(d)

    origin_handles = [
        plt.Line2D(
            [0], [0],
            marker="o", color="none",
            markerfacecolor=cat_colors[c], markeredgecolor="none",
            markersize=7.5,
            label=("Chromalveolate" if c == "Chromalveolata" else ("Other Eukaryota" if c == "Other_Euk" else c)),
        )
        for c in active_cats
    ]
    clade_handles = [
        Patch(facecolor=clade_cols[cl], edgecolor="none", alpha=0.55, label=cl)
        for cl in dict.fromkeys(focal_ctx["leaf_clade"].get(lf, "") for lf in leaves) if cl
    ]

    leg1 = ax.legend(
        handles=origin_handles,
        title="Donor Origin",
        loc="lower left",
        bbox_to_anchor=(0.02, 0.015),
        frameon=True,
        facecolor="white",
        edgecolor="#d8dee9",
        fontsize=8.2,
        title_fontsize=8.6,
        handletextpad=0.35,
    )
    leg1.get_title().set_fontweight("bold")
    leg1.set_zorder(15)
    ax.add_artist(leg1)

    leg2 = ax.legend(
        handles=clade_handles,
        title="Archaeplastida Clades",
        loc="lower left",
        bbox_to_anchor=(0.02, 0.030 + 0.018 * (len(origin_handles) + 2)),
        frameon=True,
        facecolor="white",
        edgecolor="#d8dee9",
        fontsize=8.0,
        title_fontsize=8.4,
    )
    leg2.get_title().set_fontweight("bold")
    leg2.set_zorder(15)

    max_node_tot = max((sum(d.values()) for d in node_to_counts.values()), default=0)
    rcanvas.draw_node_pies(
        fig,
        node_to_counts=node_to_counts,
        categories=active_cats,
        cat_colors=cat_colors,
        min_radius_in=0.052,
        max_radius_in=0.225,
        label_min_total=10**9,
        fontsize=6.2,
    )

    # Collision-free named evolutionary node labels on top-level overlay axes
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
        r_in = 0.052 + scale * (0.225 - 0.052)
        pie_fig_pos[n] = (fx, fy, r_in / fig_w_in, r_in / fig_h_in)

    lbl_thresh = 2 if max_node_tot <= 2000 else 5
    placed_boxes = []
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
        fs = 7.4 if tot >= 100 else (6.6 if tot >= 20 else 6.0)
        hw = max(0.024, max(len(sn), len(f"n={tot:,}")) * (0.0033 * fs / 6.2))
        hh = 0.0105 * (fs / 6.2)

        if is_glauco_tip:
            # Place Glaucocystophyceae label neatly on the long basal branch to the left of the tip
            cands = [(fx - 0.24, fy - 0.010), (fx - 0.20, fy - 0.012)]
        else:
            cands = [
                (fx, fy - ry - hh - 0.0025),
                (fx - rx - hw - 0.004, fy - ry * 0.35),
                (fx - rx - hw - 0.004, fy + ry * 0.35),
                (fx - rx - hw - 0.008, fy + ry * 0.85),
                (fx - rx - hw - 0.014, fy + ry * 1.18),
                (fx, fy + ry + hh + 0.0025),
                (fx - rx * 0.7 - hw, fy - ry - hh - 0.003),
            ]

        for cx, cy in cands:
            if cx - hw < 0.008 or cx + hw > leaf_box_x0_fig - 0.006:
                continue
            if cy - hh < 0.008 or cy + hh > 0.992:
                continue
            hit_pie = any(
                abs(cx - mx) < (hw + mrx * 0.90) and abs(cy - my) < (hh + mry * 0.90)
                for m, (mx, my, mrx, mry) in pie_fig_pos.items()
            )
            hit_lbl = any(
                abs(cx - bx) < (hw + bhw + 0.002) and abs(cy - by) < (hh + bhh + 0.0015)
                for bx, by, bhw, bhh in placed_boxes
            )
            if not hit_pie and not hit_lbl:
                placed_boxes.append((cx, cy, hw, hh))
                ov_ax.text(
                    cx, cy, lbl,
                    ha="center", va="center",
                    fontsize=fs, fontweight="bold", color="#1a1a1a",
                    linespacing=1.08,
                    bbox={"boxstyle": "round,pad=0.06", "facecolor": "white", "edgecolor": "none", "alpha": 0.78},
                )
                break

    tsv_out.parent.mkdir(parents=True, exist_ok=True)
    with tsv_out.open("w", encoding="utf-8") as wf:
        wf.write("node_name\ttaxid\tis_leaf\tn_species_descendants\ttotal_genes\t" + "\t".join(active_cats) + "\n")
        for n, d in sorted(node_to_counts.items(), key=lambda kv: -sum(kv[1].values())):
            tot = sum(d.values())
            if tot <= 0:
                continue
            wf.write(
                f"{format_clade_name(spi._node_clean_label(n))}\t{getattr(n, 'taxid', '')}\t{int(n.is_leaf())}\t"
                f"{len(n.get_leaves())}\t{tot}\t"
                + "\t".join(str(d.get(c, 0)) for c in active_cats)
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

    return {
        "total_genes": int(sum(tot_by_cat.values())),
        "nodes_with_pies": len(pie_nodes),
        "by_donor": dict(tot_by_cat),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="0-Token Raw-Data -> 4-Layer SVG Builder for Figure_S2")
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
    active_egt = focal_ctx["active_egt"]

    egt_counts: dict = defaultdict(Counter)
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
                continue

            if eff_role == "asReceptor":
                d_str, m_out = r.get("donor_node", ""), r.get("msmh_out", "")
                if spi._is_partner_focal(tax, focal_ctx, d_str, m_out):
                    continue
                if not tax.node_is_egt(d_str, m_out, active_egt):
                    continue
                f_node = spi._map_focal_node("" if is_inferred else r.get("receptor_node", ""), r, focal_ctx, tax)
                if f_node is None:
                    continue
                kgd = tax.classify_high_taxon(d_str, m_out)
                if kgd == "Unknown":
                    kgd = "Other_Euk"
                egt_counts[f_node][kgd] += 1

    out_dir = SLOT_DIR / "outputs"
    summary = render_clean_nodepie(
        focal_ctx=focal_ctx,
        node_to_counts=egt_counts,
        out_svg=Path(args.out_svg),
        tsv_out=out_dir / "Figure_S2_Receptor_EGT_node_counts.tsv",
    )

    top_nodes = sorted(
        ((format_clade_name(spi._node_clean_label(n)), sum(c.values())) for n, c in egt_counts.items() if not n.is_leaf()),
        key=lambda kv: -kv[1],
    )[:10]
    by_d = summary["by_donor"]
    donor_str = ", ".join(
        f"{'Chromalveolate' if k == 'Chromalveolata' else k} (`{v:,}`)"
        for k, v in sorted(by_d.items(), key=lambda kv: -kv[1])
    )
    node_str = ", ".join(f"*{nm}* (`n = {cnt:,}`)" for nm, cnt in top_nodes)

    cap = [
        f"# Figure S2. Phylogenetic distribution of endosymbiotic gene transfer (EGT-derived) acquisitions across evolutionary nodes of the {len(ds.species_list)}-genome Archaeplastida species tree",
        "",
        f"Rectangular NCBI-anchored species phylogeny across `{len(ds.species_list)}` quality-controlled Archaeplastida genomes (`1` Glaucophyta, `13` Rhodophyta, `37` Chlorophyta, and `72` Streptophyta) showing the nodal distribution and taxonomic donor composition of `{summary['total_genes']:,}` plastid/endosymbiosis-associated exogenous acquisitions (`asReceptor EGT`, `inclusive` exogenous cohort; `{summary['nodes_with_pies']}` internal and terminal nodes carrying >=1 event). Node pie area scales logarithmically with total EGT-associated genes placed at each evolutionary node (`n` values annotated beneath major named clades), segmented by donor lineage ({donor_str}). Prominent ancestral and major-clade EGT accumulations occur at {node_str}. Terminal species labels are colored by focal Archaeplastida clade (`Glaucophyta`, deep blue; `Rhodophyta`, coral red; `Chlorophyta`, light green; `Streptophyta`, dark green).",
    ]
    (out_dir / "Figure_S2_caption_updated.md").write_text("\n".join(cap) + "\n", encoding="utf-8")
    print(f"[plot_data OK] Figure_S2 raw layered SVG (EGT inclusive={summary['total_genes']:,}) -> {args.out_svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
