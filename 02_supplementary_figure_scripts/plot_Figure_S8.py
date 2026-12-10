#!/usr/bin/env python3
"""Build `Figure_S8_v3` (flagship HGT phylogenetic evidence plate for *A. thaliana* β-carbonic anhydrases
`βCA1`–`βCA4` with REAL 1,000-replicate IQ-TREE Ultrafast Bootstrap `UFBoot %` values on branches and
explicit `Archaea` outgroup rooting):

Addresses Dr. Ye's exact requirements:
  1. "figureS8 树上的bootstrap值呢？" -> Uses authentic 1,000-replicate IQ-TREE v2.4.0 (`LG+G4 -B 1000 -alrt 1000`)
     maximum-likelihood trees (`ufboot_ca_trees/{AT3G01500,AT5G14740,AT1G23730,AT1G70410}.treefile`), printing numeric
     UFBoot (%) values directly on internal branches of the Magnified HGT Focal Clade AND displaying bootstrap-tiered
     node circles (`UFBoot >= 90%`, `70-89%`) across both the global circular phylogram and magnified subtree!
  2. "把树根也得定好。" -> Explicitly roots all four multi-kingdom phylogenies on the basal `Archaea` outgroup
     (`Methanobacteriota / Thermoproteota`), marking the explicit Root stem (`Root: Archaea outgroup`) on BOTH the
     12-o'clock origin of the global circular phylogram and the basal root stem of the magnified focal clade!
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S8: 123-species HGT nodal phylogeny and 8-milestone GO functional enrichment mosaic.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S8.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


from collections import Counter, defaultdict
import csv
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import fitz
from lxml import etree
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.collections import LineCollection
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle, Wedge
import numpy as np
from PIL import Image

BASE_DELIV = Path("data/imeta_revision_inputs")
VAULT_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import load_au_summary, resolve_data_and_tax, resolve_tree_file
from across_lib.taxonomy import ETree as Tree

CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")
AU_TRUTH_DIR = Path("data/imeta_revision_inputs")
TIP_META_TSV = AU_TRUTH_DIR / "MultiKingdom_Tree_Tip_Taxonomy_Metadata.tsv"
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v10_Supp_S3_to_S8_LargeFont_Bootstrap_Dec08"
UFBOOT_DIR = OUT_DIR / "ufboot_ca_trees"
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"

KINGDOM_PALETTE = {
    "Viridiplantae": "#16a34a",
    "Archaeplastida": "#16a34a",
    "Bacteria": "#2563eb",
    "Archaea": "#7c3aed",
    "Fungi": "#d97706",
    "Chromalveolata": "#0d9488",
    "SAR_Chromalveolate": "#0d9488",
    "Metazoa": "#e11d48",
    "Amoebozoa": "#9333ea",
    "Other_Euk": "#64748b",
    "Other_Eukaryota": "#64748b",
}

CANON_KINGDOM = {
    "Archaeplastida": "Viridiplantae",
    "Viridiplantae": "Viridiplantae",
    "Bacteria": "Bacteria",
    "Archaea": "Archaea",
    "Fungi": "Fungi",
    "SAR_Chromalveolate": "Chromalveolata",
    "Chromalveolata": "Chromalveolata",
    "Metazoa": "Metazoa",
    "Amoebozoa": "Amoebozoa",
    "Other_Eukaryota": "Other_Euk",
    "Other_Euk": "Other_Euk",
}

KINGDOM_DISPLAY = {
    "Viridiplantae": "Viridiplantae (Recipient)",
    "Bacteria": "Bacteria (Donor)",
    "Archaea": "Archaea (Outgroup)",
    "Chromalveolata": "Chromalveolata (SAR)",
    "Fungi": "Fungi",
    "Metazoa": "Metazoa",
    "Amoebozoa": "Amoebozoa",
    "Other_Euk": "Other Eukaryota",
}


def configure_arial_narrow() -> None:
    for face in sorted(Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf")):
        font_manager.fontManager.addfont(str(face))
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
        "axes.unicode_minus": False,
    })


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


def load_tip_metadata_and_accessions(ddir: str) -> Tuple[Dict[Tuple[str, str], dict], Dict[Tuple[str, str], str]]:
    """Load `(LocusID, TipID) -> metadata` from `MultiKingdom_Tree_Tip_Taxonomy_Metadata.tsv`
    and match public RefSeq/GenBank accessions from `curated_highlight_trees` by `(LocusID, TaxID)`."""
    meta: Dict[Tuple[str, str], dict] = {}
    with TIP_META_TSV.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[(r["LocusID"].strip(), r["TipID"].strip())] = {
                "taxid": r["TaxID"].strip(),
                "species": r["SpeciesName"].strip(),
                "kgd": CANON_KINGDOM.get(r["KingdomGroup"].strip(), "Other_Euk"),
                "subclade": r["SubClade"].strip(),
                "is_focal": r["IsFocalTarget"].strip().upper() == "YES",
            }

    acc_by_locus_tx: Dict[Tuple[str, str], str] = {}
    acc_re = re.compile(r"\.([A-Z]{2}_[0-9]{5,}(?:\.[0-9]+)?|[A-Z]{3}[0-9]{5,}(?:\.[0-9]+)?)@@(\d+)")
    for lid, fn in [
        ("AT3G01500", "CA_AT3G01500__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_850490.1@@3702.rooted.nwk"),
        ("AT5G14740", "CA_AT5G14740__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001031883.1@@3702.rooted.nwk"),
        ("AT1G23730", "CA_AT1G23730__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_173785.1@@3702.rooted.nwk"),
        ("AT1G70410", "CA_AT1G70410__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_177198.1@@3702.rooted.nwk"),
    ]:
        tp = resolve_tree_file(fn, ddir)
        txt = Path(tp).read_text(encoding="utf-8", errors="replace").replace("A044_", "")
        for m in acc_re.finditer(txt):
            acc_by_locus_tx.setdefault((lid, m.group(2)), m.group(1))

    return meta, acc_by_locus_tx


def load_iqtree_ufboot_and_root_on_archaea(treefile: Path, lid: str, tip_meta: Dict[Tuple[str, str], dict]) -> Tuple[Tree, Dict[object, float]]:
    """Parse IQ-TREE `.treefile` with `SH-aLRT/UFBoot` branch labels (`e.g. 94.5/99`),
    preserve UFBoot % across re-rooting on the basal `Archaea` outgroup clade, and ladderize cleanly!"""
    raw_nwk = treefile.read_text(encoding="utf-8").strip()
    # Parse internal labels as string node names (`format=1`) so `SH-aLRT/UFBoot` (`88.4/97`) is preserved intact!
    t = Tree(raw_nwk, format=1)

    # Record UFBoot % by unrooted split (frozenset of smaller leaf side) so re-rooting preserves 100% exact UFBoot on every branch!
    all_leaves = frozenset(lf.name for lf in t.get_leaves())
    n_tot = len(all_leaves)
    split_to_ufboot: Dict[frozenset, float] = {}

    for n in t.traverse():
        if n.is_leaf() or n.is_root():
            continue
        raw_lbl = (n.name or "").strip()
        ufb = None
        if "/" in raw_lbl:
            try:
                ufb = float(raw_lbl.split("/")[-1])
            except ValueError:
                ufb = None
        elif raw_lbl:
            try:
                ufb = float(raw_lbl)
            except ValueError:
                ufb = None
        if ufb is not None:
            s1 = frozenset(lf.name for lf in n.get_leaves())
            s2 = all_leaves - s1
            canon = s1 if (len(s1) < len(s2) or (len(s1) == len(s2) and min(s1) < min(s2))) else s2
            split_to_ufboot[canon] = ufb

    # Root explicitly on the Archaea outgroup!
    arch_leaves = [
        lf for lf in t.get_leaves()
        if tip_meta.get((lid, lf.name), {}).get("kgd") == "Archaea"
    ]
    if arch_leaves:
        # Find the tightest clade enriched for Archaea (`>= 60%` Archaea and `>= 2` Archaea leaves), else purest Archaea pair/tip
        best_og = arch_leaves[0]
        best_score = (1, 1.0)
        for n in t.traverse():
            if n.is_root():
                continue
            lvs = n.get_leaves()
            if len(lvs) > 25:
                continue
            n_ar = sum(1 for z in lvs if tip_meta.get((lid, z.name), {}).get("kgd") == "Archaea")
            n_pl = sum(1 for z in lvs if tip_meta.get((lid, z.name), {}).get("kgd") == "Viridiplantae")
            if n_ar >= 1 and n_pl == 0:
                purity = n_ar / float(len(lvs))
                if purity >= 0.60:
                    sc = (n_ar, purity)
                    if sc > best_score:
                        best_score = sc
                        best_og = n
        t.set_outgroup(best_og)

    # Order children so Archaea outgroup sits right at 12-o'clock (`ang_start = 98 deg`),
    # and the Viridiplantae-bearing bacterial superclade faces the right-hand Magnified Subtree!
    def child_sort_key(nd):
        lvs = nd.get_leaves()
        n_ar = sum(1 for z in lvs if tip_meta.get((lid, z.name), {}).get("kgd") == "Archaea")
        is_ar_clade = 0 if (n_ar / max(1, len(lvs))) >= 0.5 else 1
        has_focal = 1 if any(tip_meta.get((lid, z.name), {}).get("is_focal") for z in lvs) else 0
        return (is_ar_clade, has_focal, len(lvs))

    for n in t.traverse("postorder"):
        if not n.is_leaf() and len(n.children) > 1:
            n.children.sort(key=child_sort_key)

    # Re-attach exact UFBoot % onto every internal node of the Archaea-rooted tree!
    node_ufboot: Dict[object, float] = {}
    for n in t.traverse():
        if n.is_leaf() or n.is_root():
            continue
        s1 = frozenset(lf.name for lf in n.get_leaves())
        s2 = all_leaves - s1
        canon = s1 if (len(s1) < len(s2) or (len(s1) == len(s2) and min(s1) < min(s2))) else s2
        if canon in split_to_ufboot:
            node_ufboot[n] = split_to_ufboot[canon]

    return t, node_ufboot


def format_p_au_mathtext(p_str: str) -> str:
    try:
        v = float(p_str)
        if v < 1e-3:
            exp = int(math.floor(math.log10(v)))
            mant = v / (10 ** exp)
            return rf"{mant:.2f} \times 10^{{{exp}}}"
        return f"{v:.4g}"
    except Exception:
        return p_str


def draw_rooted_ufboot_panel(
    fig,
    box_rect: List[float],
    plet: str,
    sym: str,
    lid: str,
    subloc: str,
    treefile: Path,
    au_row: Dict[str, str],
    tip_meta: Dict[Tuple[str, str], dict],
    acc_map: Dict[Tuple[str, str], str],
) -> Dict:
    x0, y0, pw, ph = box_rect

    ax_card = fig.add_axes([x0, y0, pw, ph], facecolor="#ffffff")
    ax_card.set_xlim(0, 1)
    ax_card.set_ylim(0, 1)
    ax_card.set_xticks([])
    ax_card.set_yticks([])
    for spn in ax_card.spines.values():
        spn.set_edgecolor("#cbd5e1")
        spn.set_linewidth(0.95)

    # Card header bar
    ax_card.add_patch(Rectangle((0, 0.912), 1.0, 0.088, facecolor="#f8fafc", edgecolor="#e2e8f0", linewidth=0.75, zorder=1))
    ax_card.text(0.015, 0.956, plet, ha="left", va="center", fontsize=16.5, fontweight="bold", color="#0f172a", zorder=3)
    ax_card.text(0.050, 0.956, sym, ha="left", va="center", fontsize=13.2, fontweight="bold", fontstyle="italic", color="#0f172a", zorder=3)
    ax_card.text(0.115, 0.956, f"({lid}, {subloc})", ha="left", va="center", fontsize=10.8, fontweight="bold", color="#334155", zorder=3)

    d_lnl = float(au_row["delta_lnL"])
    p_au_mt = format_p_au_mathtext(au_row["p_AU_H0_Vertical"])
    pill = FancyBboxPatch(
        (0.472, 0.924), 0.515, 0.064,
        boxstyle="round,pad=0.008,rounding_size=0.012",
        facecolor="#ecfdf5", edgecolor="#16a34a", linewidth=0.95, zorder=2,
    )
    ax_card.add_patch(pill)
    ax_card.text(
        0.730, 0.956,
        rf"IQ-TREE AU test: $\Delta\ln L = +{d_lnl:,.1f}$  |  $p$-AU($H_0$) $= {p_au_mt}$ (HGT supported)",
        ha="center", va="center", fontsize=9.0, fontweight="bold", color="#14532d", zorder=3,
    )

    t, node_ufboot = load_iqtree_ufboot_and_root_on_archaea(treefile, lid, tip_meta)
    leaves = t.get_leaves()
    n_lf = len(leaves)

    def kgd_of(lf_nm: str) -> str:
        return tip_meta.get((lid, lf_nm), {}).get("kgd", "Other_Euk")

    leaf_cat = {lf.name: kgd_of(lf.name) for lf in leaves}
    ath_lf = next(
        (lf for lf in leaves if tip_meta.get((lid, lf.name), {}).get("is_focal")),
        next(lf for lf in leaves if tip_meta.get((lid, lf.name), {}).get("taxid") == "3702"),
    )

    def is_plant_mrca_clade(nd) -> bool:
        lvs_c = nd.get_leaves()
        if len(lvs_c) < 2 or len(lvs_c) > 15:
            return False
        n_pl_c = sum(1 for z in lvs_c if leaf_cat[z.name] == "Viridiplantae")
        if not (n_pl_c == len(lvs_c) or (len(lvs_c) >= 4 and n_pl_c / float(len(lvs_c)) >= 0.75)):
            return False
        # Every child branch of the Plant MRCA must itself carry at least one Viridiplantae leaf
        return all(any(leaf_cat[z.name] == "Viridiplantae" for z in ch.get_leaves()) for ch in nd.children)

    # Focal Viridiplantae recipient MRCA clade containing A. thaliana
    plant_clade_nd = ath_lf
    cur = ath_lf
    while cur.up is not None:
        if is_plant_mrca_clade(cur.up):
            plant_clade_nd = cur.up
            cur = cur.up
        else:
            break

    zoom_nd = plant_clade_nd
    while zoom_nd.up is not None and len(zoom_nd.up.get_leaves()) <= 25:
        zoom_nd = zoom_nd.up
    if len(zoom_nd.get_leaves()) < 14 and zoom_nd.up is not None and len(zoom_nd.up.get_leaves()) <= 30:
        zoom_nd = zoom_nd.up

    zoom_leaves = zoom_nd.get_leaves()
    plant_clade_set = set(plant_clade_nd.get_leaves())

    # --- LEFT SUB-PANEL: Archaea-Rooted 151-Taxon Circular Phylogram ---
    ax_circ = fig.add_axes([x0 + 0.012 * pw, y0 + 0.018 * ph, 0.432 * pw, 0.880 * ph], facecolor="none")
    ax_circ.set_aspect("equal")

    # Start at 96 deg (just left of 12-o'clock, where Archaea outgroup sits!) and sweep 330 deg
    ang_start = math.radians(98.0)
    ang_sweep = math.radians(330.0)
    ang_of = {lf: ang_start + ang_sweep * (i / max(1, n_lf - 1)) for i, lf in enumerate(leaves)}
    for n in t.traverse("postorder"):
        if not n.is_leaf():
            ang_of[n] = sum(ang_of[c] for c in n.children) / len(n.children)

    topo_d = {}
    for n in t.traverse("postorder"):
        topo_d[n] = 0 if n.is_leaf() else 1 + max(topo_d[c] for c in n.children)
    max_topo_d = float(max(topo_d.values()) or 1)

    rad_raw = {t: 0.0}
    for n in t.traverse("preorder"):
        if not n.is_root():
            rad_raw[n] = rad_raw[n.up] + math.sqrt(max(0.005, float(n.dist or 0.01)))
    max_rad = max(rad_raw.values()) or 1.0

    r_inner = 0.23
    r_tree_max = 0.94
    r_of = {}
    for n in t.traverse():
        if n.is_root():
            r_of[n] = r_inner
        else:
            bl_norm = rad_raw[n] / max(1e-6, max_rad)
            tp_norm = (max_topo_d - topo_d[n]) / max_topo_d
            r_of[n] = r_inner + (r_tree_max - r_inner) * (0.60 * bl_norm + 0.40 * tp_norm)

    # Viridiplantae highlight wedge
    pl_indices = [i for i, lf in enumerate(leaves) if lf in plant_clade_set]
    if pl_indices:
        a_min_deg = math.degrees(ang_of[leaves[min(pl_indices)]]) - 2.8
        a_max_deg = math.degrees(ang_of[leaves[max(pl_indices)]]) + 2.8
        ax_circ.add_patch(Wedge((0, 0), 1.13, a_min_deg, a_max_deg, width=1.13 - r_inner,
                                facecolor="#bbf7d0", edgecolor="#16a34a", linewidth=1.1, alpha=0.52, zorder=1))

    ax_circ.add_patch(plt.Circle((0, 0), r_inner * 0.93, facecolor="#ffffff", edgecolor="#e2e8f0", linewidth=0.75, zorder=4))

    segs, cols, lws = [], [], []
    hi_boot_pts, mid_boot_pts = [], []
    for n in t.traverse("preorder"):
        if n.is_leaf():
            continue
        rn = r_of[n]
        ch_angs = [ang_of[c] for c in n.children]
        a0, a1 = min(ch_angs), max(ch_angs)
        cats = {leaf_cat[lf.name] for lf in n.get_leaves()}
        cp = KINGDOM_PALETTE[next(iter(cats))] if len(cats) == 1 else "#475569"
        n_arc = max(6, int((a1 - a0) * 28))
        arc_pts = [(rn * math.cos(a), rn * math.sin(a)) for a in np.linspace(a0, a1, n_arc)]
        for p_a, p_b in zip(arc_pts[:-1], arc_pts[1:]):
            segs.append([p_a, p_b])
            cols.append(cp)
            lws.append(1.25 if cp == "#16a34a" else 0.72)

        ufb = node_ufboot.get(n)
        if ufb is not None and not n.is_root():
            pt_xy = (rn * math.cos(ang_of[n]), rn * math.sin(ang_of[n]))
            if ufb >= 90.0:
                hi_boot_pts.append(pt_xy)
            elif ufb >= 70.0:
                mid_boot_pts.append(pt_xy)

        for c in n.children:
            ac = ang_of[c]
            rc_v = r_of[c]
            ccats = {leaf_cat[lf.name] for lf in c.get_leaves()}
            cc = KINGDOM_PALETTE[next(iter(ccats))] if len(ccats) == 1 else "#475569"
            segs.append([(rn * math.cos(ac), rn * math.sin(ac)), (rc_v * math.cos(ac), rc_v * math.sin(ac))])
            cols.append(cc)
            lws.append(1.40 if cc == "#16a34a" else 0.72)
            if c.is_leaf():
                segs.append([(rc_v * math.cos(ac), rc_v * math.sin(ac)), (0.985 * math.cos(ac), 0.985 * math.sin(ac))])
                cols.append("#cbd5e1")
                lws.append(0.35)

    ax_circ.add_collection(LineCollection(segs, colors=cols, linewidths=lws, capstyle="round", zorder=3))
    if mid_boot_pts:
        ax_circ.scatter([p[0] for p in mid_boot_pts], [p[1] for p in mid_boot_pts],
                        s=6.5, facecolor="#64748b", edgecolor="none", alpha=0.85, zorder=5)
    if hi_boot_pts:
        ax_circ.scatter([p[0] for p in hi_boot_pts], [p[1] for p in hi_boot_pts],
                        s=9.5, facecolor="#0f172a", edgecolor="#ffffff", linewidths=0.25, zorder=6)

    # Explicit ROOT STEM & Archaea Outgroup Callout at 12-o'clock!
    a_root = ang_of[t]
    # Draw bold root stem inward from r_inner to a root anchor dot + clear top "Root (Archaea outgroup)" callout!
    ax_circ.plot([0.0, r_inner * math.cos(math.radians(92.0))], [0.13, r_inner * math.sin(math.radians(92.0))],
                 color="#7c3aed", lw=1.8, zorder=7)
    ax_circ.scatter([r_inner * math.cos(math.radians(92.0))], [r_inner * math.sin(math.radians(92.0))],
                    s=34, facecolor="#7c3aed", edgecolor="#ffffff", linewidths=0.7, zorder=8)
    # Point a leader line from the Archaea outgroup sector at top-left (`ang_start = 98 deg`) to a clean top badge!
    a_ar = ang_of[leaves[0]]
    ax_circ.plot([1.10 * math.cos(a_ar), -0.22], [1.10 * math.sin(a_ar), 1.24], color="#7c3aed", lw=0.95, zorder=8)
    ax_circ.text(
        -0.22, 1.25, "Root: Archaea outgroup",
        ha="center", va="center", fontsize=7.8, fontweight="bold", color="#5b21b6",
        bbox={"boxstyle": "round,pad=0.14", "facecolor": "#f3e8ff", "edgecolor": "#7c3aed", "linewidth": 0.8},
        zorder=9,
    )

    # Outer taxonomic ring
    d_deg = math.degrees(ang_sweep / max(1, n_lf - 1))
    for lf in leaves:
        ad = math.degrees(ang_of[lf])
        cat = leaf_cat[lf.name]
        col = KINGDOM_PALETTE[cat]
        is_pl = lf in plant_clade_set
        ax_circ.add_patch(Wedge(
            (0, 0), 1.115 if is_pl else 1.09, ad - d_deg * 0.52, ad + d_deg * 0.52,
            width=0.115 if is_pl else 0.09,
            facecolor=col, edgecolor="none", alpha=0.95, zorder=4,
        ))

    a_ath = ang_of[ath_lf]
    ax_circ.scatter([1.145 * math.cos(a_ath)], [1.145 * math.sin(a_ath)], marker="*", s=95,
                    facecolor="#dc2626", edgecolor="#ffffff", linewidths=0.45, zorder=8)

    if pl_indices:
        a_mid = 0.5 * (ang_of[leaves[min(pl_indices)]] + ang_of[leaves[max(pl_indices)]])
        tx_p, ty_p = 1.24 * math.cos(a_mid), 1.24 * math.sin(a_mid)
        tx_p = max(-0.95, min(0.95, tx_p))
        ty_p = max(-1.23, min(1.06, ty_p))
        if abs(tx_p - (-0.22)) < 0.62 and ty_p > 0.92:
            tx_p = 0.58 if tx_p >= -0.22 else -0.86
        ax_circ.plot([1.115 * math.cos(a_mid), tx_p], [1.115 * math.sin(a_mid), ty_p],
                     color="#16a34a", lw=0.85, zorder=8)
        ax_circ.text(
            tx_p, ty_p, "Viridiplantae\n(nested in Bacteria)",
            ha="center", va="center", fontsize=7.9, fontweight="bold", color="#14532d",
            bbox={"boxstyle": "round,pad=0.15", "facecolor": "#dcfce7", "edgecolor": "#16a34a", "linewidth": 0.8},
            zorder=9,
        )

    ax_circ.text(0, -0.02, f"n = {n_lf}\nhomologs", ha="center", va="center",
                 fontsize=7.4, fontweight="bold", color="#334155", zorder=6)

    ax_circ.set_xlim(-1.35, 1.35)
    ax_circ.set_ylim(-1.35, 1.36)
    ax_circ.axis("off")

    a_cone = 0.5 * (ang_of[leaves[min(pl_indices)]] + ang_of[leaves[max(pl_indices)]]) if pl_indices else 0.0
    cx_cone = 0.012 + 0.432 * (1.08 * math.cos(a_cone) + 1.35) / 2.70
    cy_cone = 0.018 + 0.880 * (1.08 * math.sin(a_cone) + 1.35) / 2.71
    cone = Polygon(
        [(cx_cone, cy_cone), (0.458, 0.885), (0.458, 0.045)],
        closed=True, facecolor="#dcfce7", edgecolor="#86efac", linewidth=0.65, alpha=0.36, zorder=1,
    )
    ax_card.add_patch(cone)

    # --- RIGHT SUB-PANEL: Magnified Rooted HGT Subtree WITH NUMERIC IQ-TREE UFBoot (%) ON BRANCHES! ---
    ax_zoom = fig.add_axes([x0 + 0.458 * pw, y0 + 0.022 * ph, 0.530 * pw, 0.872 * ph], facecolor="#fcfefd")
    n_z = len(zoom_leaves)
    zy_of = {lf: float(i) for i, lf in enumerate(zoom_leaves)}
    zy_node = {}
    for n in zoom_nd.traverse("postorder"):
        zy_node[n] = zy_of[n] if n.is_leaf() else sum(zy_node[c] for c in n.children) / len(n.children)

    zx_of = {zoom_nd: 0.0}
    for n in zoom_nd.traverse("preorder"):
        if n is not zoom_nd:
            zx_of[n] = zx_of[n.up] + max(0.022, float(n.dist or 0.025))
    z_max_x = max(zx_of.values()) or 1.0

    # Pure/dominant Viridiplantae MRCA shaded boxes (embryophyte & prasinophyte HGT recipient clades)
    pure_plant_nodes = []
    for n in zoom_nd.traverse("preorder"):
        if is_plant_mrca_clade(n):
            if n.up is None or not is_plant_mrca_clade(n.up):
                pure_plant_nodes.append(n)
    for pnd in pure_plant_nodes:
        p_set = set(pnd.get_leaves())
        rows_p = [i for i, lf in enumerate(zoom_leaves) if lf in p_set]
        if rows_p:
            r0_p, r1_p = min(rows_p) - 0.46, max(rows_p) + 0.46
            x_anc_p = zx_of.get(pnd, 0.0) * 0.94
            ax_zoom.add_patch(Rectangle(
                (x_anc_p, r0_p), z_max_x * 2.65 - x_anc_p, r1_p - r0_p,
                facecolor="#dcfce7", edgecolor="#22c55e", linewidth=0.85, linestyle="--", alpha=0.68, zorder=1,
            ))

    # Explicit basal Root Stem entering `zoom_nd` from the left!
    root_stem_x = -z_max_x * 0.075
    ax_zoom.plot([root_stem_x, 0.0], [zy_node[zoom_nd], zy_node[zoom_nd]], color="#5b21b6", lw=1.85, zorder=4)
    ax_zoom.scatter([root_stem_x], [zy_node[zoom_nd]], marker="s", s=22, facecolor="#7c3aed", edgecolor="#ffffff", linewidths=0.5, zorder=6)

    z_segs, z_cols, z_lws = [], [], []
    placed_boot_boxes: List[Tuple[float, float]] = []

    for n in zoom_nd.traverse("preorder"):
        if n.is_leaf():
            continue
        xp = zx_of[n]
        ys = [zy_node[c] for c in n.children]
        cats = {leaf_cat[lf.name] for lf in n.get_leaves()}
        cp = KINGDOM_PALETTE[next(iter(cats))] if len(cats) == 1 else "#1e293b"
        lw_v = 1.65 if cp == "#16a34a" else 1.15
        z_segs.append([(xp, min(ys)), (xp, max(ys))])
        z_cols.append(cp)
        z_lws.append(lw_v)

        for c in n.children:
            ccats = {leaf_cat[lf.name] for lf in c.get_leaves()}
            cc = KINGDOM_PALETTE[next(iter(ccats))] if len(ccats) == 1 else "#1e293b"
            z_segs.append([(xp, zy_node[c]), (zx_of[c], zy_node[c])])
            z_cols.append(cc)
            z_lws.append(1.65 if cc == "#16a34a" else 1.15)

        # Draw bootstrap node circle AND numeric UFBoot (%) value directly on the branch!
        ufb = node_ufboot.get(n)
        if n is plant_clade_nd:
            ax_zoom.scatter([xp], [zy_node[n]], marker="D", s=46, facecolor="#16a34a", edgecolor="#ffffff", linewidths=0.75, zorder=8)
        elif ufb is not None and ufb >= 90.0:
            ax_zoom.scatter([xp], [zy_node[n]], s=22, facecolor="#0f172a", edgecolor="#ffffff", linewidths=0.5, zorder=7)
        elif ufb is not None and ufb >= 70.0:
            ax_zoom.scatter([xp], [zy_node[n]], s=18, facecolor="#64748b", edgecolor="#ffffff", linewidths=0.45, zorder=6)

        # Print numeric UFBoot % cleanly on well-spaced internal branches + key HGT / plant MRCA stems!
        is_key_hgt_node = (n is plant_clade_nd) or (n in pure_plant_nodes) or (n is zoom_nd) or (plant_clade_nd in n.children)
        x_parent = root_stem_x if n is zoom_nd else zx_of.get(n.up, root_stem_x)
        branch_dx = xp - x_parent
        if ufb is not None and ((ufb >= 70.0 and branch_dx >= z_max_x * 0.042) or is_key_hgt_node):
            b_val = int(round(ufb))
            px_b = xp - z_max_x * 0.020 if n is zoom_nd else (0.52 * x_parent + 0.48 * xp)
            py_b = zy_node[n] - 0.36
            if any(abs(px_b - bx) < z_max_x * 0.115 and abs(py_b - by) < 0.82 for bx, by in placed_boot_boxes):
                py_b = zy_node[n] + 0.38
            if not any(abs(px_b - bx) < z_max_x * 0.105 and abs(py_b - by) < 0.76 for bx, by in placed_boot_boxes):
                placed_boot_boxes.append((px_b, py_b))
                b_col = "#14532d" if (n in pure_plant_nodes or n is plant_clade_nd or cp == "#16a34a") else ("#0f172a" if b_val >= 85 else "#475569")
                ax_zoom.text(
                    px_b, py_b, f"{b_val}",
                    ha="center", va="center", fontsize=6.8, fontweight="bold", color=b_col,
                    bbox={"boxstyle": "round,pad=0.06", "facecolor": "#ffffff", "edgecolor": "none", "alpha": 0.86},
                    zorder=9,
                )

    ax_zoom.add_collection(LineCollection(z_segs, colors=z_cols, linewidths=z_lws, capstyle="round", zorder=3))

    # Render crisp species names + RefSeq accessions (+ bacterial donor phylum tag!)
    lbl_fs = 7.8 if n_z <= 24 else 7.4
    for i, lf in enumerate(zoom_leaves):
        info = tip_meta.get((lid, lf.name), {})
        sp_nm = info.get("species", lf.name)[:28]
        tx_id = info.get("taxid", "")
        acc = acc_map.get((lid, tx_id), "")
        sub_cl = info.get("subclade", "")
        cat = leaf_cat[lf.name]
        col = KINGDOM_PALETTE[cat]
        is_ath = (lf is ath_lf)
        is_pl = (cat == "Viridiplantae")

        if lf not in plant_clade_set:
            ax_zoom.add_patch(Rectangle(
                (zx_of[lf], i - 0.44), z_max_x * 2.60 - zx_of[lf], 0.88,
                facecolor=col, edgecolor="none", alpha=0.09, zorder=1,
            ))

        if is_ath:
            ax_zoom.scatter([zx_of[lf]], [i], marker="*", s=78, facecolor="#dc2626", edgecolor="#7f1d1d", linewidths=0.4, zorder=8)
        else:
            ax_zoom.scatter([zx_of[lf]], [i], s=18, facecolor=col, edgecolor="#ffffff", linewidths=0.35, zorder=6)

        txt_col = "#b91c1c" if is_ath else ("#14532d" if is_pl else "#0f172a")
        fw = "bold" if (is_ath or is_pl) else "normal"
        x_txt = zx_of[lf] + z_max_x * 0.032
        if acc:
            disp_txt = f"{sp_nm}  {acc}"
        elif sub_cl and cat == "Bacteria" and sub_cl != "Bacteria":
            disp_txt = f"{sp_nm}  [{sub_cl}]"
        else:
            disp_txt = sp_nm
        ax_zoom.text(
            x_txt, i, disp_txt,
            ha="left", va="center",
            fontsize=lbl_fs + (0.4 if is_ath else 0.0),
            fontweight=fw,
            fontstyle="italic",
            color=txt_col,
            zorder=7,
        )

    sb_len = 0.2 if z_max_x >= 0.5 else 0.1
    sb_x0 = z_max_x * 0.02
    sb_y = n_z - 0.45
    ax_zoom.plot([sb_x0, sb_x0 + sb_len], [sb_y, sb_y], color="#0f172a", lw=1.4, zorder=8)
    ax_zoom.plot([sb_x0, sb_x0], [sb_y - 0.18, sb_y + 0.18], color="#0f172a", lw=1.1, zorder=8)
    ax_zoom.plot([sb_x0 + sb_len, sb_x0 + sb_len], [sb_y - 0.18, sb_y + 0.18], color="#0f172a", lw=1.1, zorder=8)
    ax_zoom.text(sb_x0 + 0.5 * sb_len, sb_y - 0.40, f"{sb_len:.1f} subst./site",
                 ha="center", va="bottom", fontsize=7.1, fontweight="bold", color="#334155", zorder=8)

    ax_zoom.text(
        0.02, 0.985, "Magnified Rooted HGT Clade (UFBoot %)",
        transform=ax_zoom.transAxes, ha="left", va="top",
        fontsize=8.3, fontweight="bold", color="#15803d",
        bbox={"boxstyle": "round,pad=0.17", "facecolor": "#f0fdf4", "edgecolor": "#86efac", "linewidth": 0.65},
        zorder=9,
    )

    ax_zoom.set_xlim(root_stem_x - z_max_x * 0.04, z_max_x * 2.62)
    ax_zoom.set_ylim(n_z + 0.30, -1.85)
    for spn in ax_zoom.spines.values():
        spn.set_edgecolor("#86efac")
        spn.set_linewidth(0.85)
    ax_zoom.set_xticks([])
    ax_zoom.set_yticks([])

    pl_ufb = node_ufboot.get(plant_clade_nd)
    return {"locus": lid, "n_tips": n_lf, "plant_mrca_ufboot": pl_ufb}


def build_figure_s8_v3() -> Dict:
    configure_arial_narrow()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ddir, _ds, _tax, _aux = resolve_data_and_tax(str(CLEAN_DATA_DIR))
    au_map = load_au_summary("", str(CLEAN_DATA_DIR))
    tip_meta, acc_map = load_tip_metadata_and_accessions(ddir)

    fig = plt.figure(figsize=(16.8, 14.8), facecolor="white")

    ca_specs = [
        ("A", "βCA1", "AT3G01500", "chloroplastic",   UFBOOT_DIR / "AT3G01500.treefile", [0.012, 0.525, 0.482, 0.462]),
        ("B", "βCA2", "AT5G14740", "cytosolic",       UFBOOT_DIR / "AT5G14740.treefile", [0.506, 0.525, 0.482, 0.462]),
        ("C", "βCA3", "AT1G23730", "cytosolic",       UFBOOT_DIR / "AT1G23730.treefile", [0.012, 0.052, 0.482, 0.462]),
        ("D", "βCA4", "AT1G70410", "plasma membrane", UFBOOT_DIR / "AT1G70410.treefile", [0.506, 0.052, 0.482, 0.462]),
    ]

    panel_stats = []
    for plet, sym, lid, subloc, tf, box in ca_specs:
        st = draw_rooted_ufboot_panel(fig, box, plet, sym, lid, subloc, tf, au_map[lid], tip_meta, acc_map)
        panel_stats.append(st)

    # Unified Bottom Taxonomic, Rooting & Bootstrap Support Legend Bar
    ax_leg = fig.add_axes([0.012, 0.008, 0.976, 0.036], facecolor="#f8fafc")
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)
    ax_leg.set_xticks([])
    ax_leg.set_yticks([])
    for spn in ax_leg.spines.values():
        spn.set_edgecolor("#cbd5e1")
        spn.set_linewidth(0.8)

    ordered_k = ["Viridiplantae", "Bacteria", "Archaea", "Chromalveolata", "Fungi", "Metazoa", "Amoebozoa", "Other_Euk"]
    xk = 0.010
    for k in ordered_k:
        lbl = KINGDOM_DISPLAY[k]
        ax_leg.add_patch(Rectangle((xk, 0.25), 0.011, 0.50, facecolor=KINGDOM_PALETTE[k], edgecolor="none"))
        ax_leg.text(xk + 0.014, 0.50, lbl, ha="left", va="center", fontsize=8.4, fontweight="bold", color="#0f172a")
        xk += 0.020 + len(lbl) * 0.0039

    # Root, bootstrap & focal markers on right side of legend bar
    ax_leg.scatter([0.640], [0.50], marker="s", s=24, facecolor="#7c3aed", edgecolor="#ffffff", linewidths=0.5)
    ax_leg.text(0.647, 0.50, "Root stem", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#5b21b6")
    ax_leg.scatter([0.708], [0.50], s=26, facecolor="#0f172a", edgecolor="#ffffff", linewidths=0.5)
    ax_leg.text(0.715, 0.50, "UFBoot >= 90%", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#0f172a")
    ax_leg.scatter([0.793], [0.50], s=20, facecolor="#64748b", edgecolor="#ffffff", linewidths=0.5)
    ax_leg.text(0.800, 0.50, "UFBoot 70-89%", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#475569")
    ax_leg.scatter([0.878], [0.50], marker="D", s=38, facecolor="#16a34a", edgecolor="#ffffff", linewidths=0.7)
    ax_leg.text(0.886, 0.50, "Plant MRCA", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#14532d")
    ax_leg.scatter([0.942], [0.50], marker="*", s=76, facecolor="#dc2626", edgecolor="#7f1d1d", linewidths=0.4)
    ax_leg.text(0.950, 0.50, "A. thaliana", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#b91c1c")

    svg_p = OUT_DIR / "Figure_S8_v3.svg"
    pdf_p = OUT_DIR / "Figure_S8_v3.pdf"
    png_p = OUT_DIR / "Figure_S8_v3.png"
    tif_p = OUT_DIR / "Figure_S8_v3.tif"

    fig.savefig(str(svg_p), format="svg", facecolor="white")
    plt.close(fig)
    enforce_svg_arial_narrow(svg_p)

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
        "panel_stats": panel_stats,
        "fonts": [f[3] for f in pg.get_fonts()],
        "n_type3": sum(1 for f in pg.get_fonts() if f[1] == "Type3"),
    }
    doc.close()
    print("Built Figure_S8_v3:", meta)
    return meta


if __name__ == "__main__":
    build_figure_s8_v3()
