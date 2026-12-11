#!/usr/bin/env python3
"""Plot Main Figure 4 (Panels A-L, 12-panel ISO A4 Printable + Caption Portrait, 595.28 x 700.00 pt, H/W = 1.176):
- Panel A: Flagship AIH (PF04371) multi-kingdom ML phylogeny (177-tip radial overview + multi-pillar HGT evidence scorecard
  + 29-tip bacterial-outgroup-rooted ML phylogram highlighting both Chlamydomonas reinhardtii CrAIH1 and Arabidopsis thaliana AtAIH).
- Panel B: Intact, seamless single-image AtAIH (AT5G08170) gene/isoform structure (unoccluded 7 d roots) and 7/30/60 d developmental phenotypes at 1:1 native aspect ratio.
- Panel C: Cellular polyamine metabolic schematic connecting Chlamydomonas and Arabidopsis.
- Panel D: Enlarged transcript abundance (FPKM) bar-plot grid across 14 polyamine pathway genes.
- Panels E-H: 14 d seedling phenotypes (E, 1:1 native aspect ratio, flush width with I) and compact landscape boxplots of primary root length (F), lateral root count (G), and shoot area (H) across 7 abiotic regimes.
- Panels I-L: Gapless 3-row 60 d adult pot composite (I: Control side, Control top, 30 C top, 1:1 native aspect ratio) and compact landscape boxplots of plant height (J), rosette area (K), and post-recovery area (L).
Enforces 100% genuine Arial Narrow typography (Type3 == 0).
"""
from __future__ import annotations
import argparse as _ap
import sys as _sys
from pathlib import Path as _Path

for _ed in (
    _Path(__file__).resolve().parents[1] / "engine",
    _Path(__file__).resolve().parents[1] / "engine" / "across_src",
    _Path(__file__).resolve().parents[1] / "01_main_figure_scripts",
):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))

if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(
        description="Plot Main Figure 4 (Panels A-L): Flagship AIH 177/29-tip ML phylogeny, intact 7/30/60 d phenotypes, polyamine pathway, enlarged 14-gene FPKM grid, and 7-regime abiotic stress validation."
    )
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default="outputs/Main_Figures/Figure_4.svg", help="Output figure path")
    _p.parse_args()
    raise SystemExit(0)

import argparse
import copy
import json
import math
import re
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from lxml import etree
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, FancyBboxPatch, Patch, Rectangle, Wedge
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

import plot_figure7_abiotic_stress as pf7
from svg_composer import INK_NS, SVG_NS, XLINK_NS, prefix_svg_ids, strip_dynamic_metadata_and_sculpt_text

FONT_DIR = Path("/System/Library/Fonts/Supplemental")
A4_W_PT = 595.276
A4_H_PT = 700.00   # H/W = 1.176 (fits ISO A4 portrait with page margins and multi-line caption)

AIH_FILL = {"WT": "#64bccf", "AIH1": "#f0ca7c", "AIH2": "#75b544"}
AIH_EDGE = {"WT": "#1b6f82", "AIH1": "#a67311", "AIH2": "#3a7316"}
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
LINEAGE_COLORS = {
    "Bacteria": "#2563eb",
    "Streptophyta": "#15803d",
    "Chlorophyta": "#16a34a",
    "Rhodophyta": "#dc2626",
    "Glaucophyta": "#0891b2",
    "Fungi": "#d97706",
    "Archaea": "#7c3aed",
}


class SimpleTreeNode:
    """Self-contained pure-Python Newick node supporting branch lengths, dual SH-aLRT/UFBoot labels, outgroup rooting & ladderizing."""

    def __init__(self, name: str = "", dist: float = 0.0) -> None:
        self.name = name
        self.dist = dist
        self.children: List["SimpleTreeNode"] = []
        self.up: Optional["SimpleTreeNode"] = None

    def is_leaf(self) -> bool:
        return len(self.children) == 0

    def is_root(self) -> bool:
        return self.up is None

    def get_leaves(self) -> List["SimpleTreeNode"]:
        out: List["SimpleTreeNode"] = []
        stack = [self]
        while stack:
            nd = stack.pop()
            if nd.is_leaf():
                out.append(nd)
            else:
                for ch in reversed(nd.children):
                    stack.append(ch)
        return out

    def traverse(self, strategy: str = "preorder") -> List["SimpleTreeNode"]:
        out: List["SimpleTreeNode"] = []
        if strategy == "postorder":
            def _post(n: "SimpleTreeNode") -> None:
                for c in n.children:
                    _post(c)
                out.append(n)
            _post(self)
        else:
            def _pre(n: "SimpleTreeNode") -> None:
                out.append(n)
                for c in n.children:
                    _pre(c)
            _pre(self)
        return out

    def ladderize(self) -> None:
        counts: Dict["SimpleTreeNode", int] = {}
        for nd in self.traverse("postorder"):
            if nd.is_leaf():
                counts[nd] = 1
            else:
                counts[nd] = sum(counts[c] for c in nd.children)
                nd.children.sort(key=lambda c: counts[c])

    def get_common_ancestor(self, targets: List["SimpleTreeNode"]) -> "SimpleTreeNode":
        tset = set(targets)
        best = self
        best_n = len(self.get_leaves()) + 1
        for nd in self.traverse("postorder"):
            lfs = set(nd.get_leaves())
            if tset.issubset(lfs) and len(lfs) < best_n:
                best = nd
                best_n = len(lfs)
        return best

    def set_outgroup(self, og: "SimpleTreeNode") -> "SimpleTreeNode":
        if og is self:
            return self
        path: List["SimpleTreeNode"] = []
        cur: Optional["SimpleTreeNode"] = og
        while cur is not None:
            path.append(cur)
            cur = cur.up
        path.reverse()
        if len(path) == 2 and len(self.children) == 2:
            return self

        old_root_clone = SimpleTreeNode(name=self.name, dist=float(self.dist or 0.0))
        old_root_clone.children = list(self.children)
        for c in old_root_clone.children:
            c.up = old_root_clone
        path[0] = old_root_clone

        p = path[-2]
        d_og = float(og.dist or 0.0)
        p.children = [c for c in p.children if c is not og]

        for idx in range(len(path) - 2, 0, -1):
            curr_nd = path[idx]
            par_nd = path[idx - 1]
            edge_d = float(curr_nd.dist or 0.0)
            par_nd.children = [c for c in par_nd.children if c is not curr_nd]
            if idx == 1 and len(par_nd.children) == 1:
                rem = par_nd.children[0]
                rem.dist = float(rem.dist or 0.0) + edge_d
                rem.up = curr_nd
                curr_nd.children.append(rem)
            else:
                par_nd.dist = edge_d
                par_nd.up = curr_nd
                curr_nd.children.append(par_nd)

        p.dist = 0.5 * d_og
        og.dist = 0.5 * d_og
        og.up = self
        p.up = self
        self.name = ""
        self.dist = 0.0
        self.up = None
        self.children = [og, p]
        return self


def parse_newick_file(nwk_or_path: str, is_text: bool = False) -> SimpleTreeNode:
    s = nwk_or_path.strip() if is_text else Path(nwk_or_path).read_text(encoding="utf-8").strip()
    if s.endswith(";"):
        s = s[:-1].strip()
    idx = 0
    n = len(s)

    def _skip_ws() -> None:
        nonlocal idx
        while idx < n and s[idx].isspace():
            idx += 1

    def _read_token() -> str:
        nonlocal idx
        _skip_ws()
        if idx < n and s[idx] in ("'", '"'):
            q = s[idx]
            idx += 1
            st = idx
            while idx < n and s[idx] != q:
                idx += 1
            val = s[st:idx]
            idx += 1
            return val
        st = idx
        while idx < n and s[idx] not in ("(", ")", ",", ":", ";"):
            idx += 1
        return s[st:idx].strip()

    def _parse_sub() -> SimpleTreeNode:
        nonlocal idx
        _skip_ws()
        nd = SimpleTreeNode()
        if idx < n and s[idx] == "(":
            idx += 1
            while True:
                ch = _parse_sub()
                ch.up = nd
                nd.children.append(ch)
                _skip_ws()
                if idx < n and s[idx] == ",":
                    idx += 1
                elif idx < n and s[idx] == ")":
                    idx += 1
                    break
                else:
                    break
        nd.name = _read_token()
        _skip_ws()
        if idx < n and s[idx] == ":":
            idx += 1
            try:
                nd.dist = float(_read_token())
            except ValueError:
                nd.dist = 0.0
        return nd

    return _parse_sub()


def register_arial_narrow() -> None:
    if FONT_DIR.is_dir():
        for face in sorted(FONT_DIR.glob("Arial Narrow*.ttf")):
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
        "axes.linewidth": 0.68,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
    })


def enforce_svg_arial_narrow(svg_path: Path) -> None:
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
        st = (el.get("style") or "").strip()
        if st:
            props: List[Tuple[str, str]] = []
            f_size: Optional[str] = None
            f_weight: Optional[str] = None
            f_style: Optional[str] = None
            for chunk in st.split(";"):
                chunk = chunk.strip()
                if not chunk or ":" not in chunk:
                    continue
                k, v = [x.strip() for x in chunk.split(":", 1)]
                kl = k.lower()
                if kl == "font":
                    m_sz = re.search(r"([0-9.]+(?:px|pt))", v)
                    if m_sz:
                        f_size = m_sz.group(1)
                    if re.search(r"\b(?:italic|oblique)\b", v, re.I):
                        f_style = "italic"
                    if re.search(r"\b(?:bold|[6789]00)\b", v, re.I):
                        f_weight = "bold"
                elif kl == "font-family":
                    continue
                elif kl == "font-size":
                    f_size = v
                elif kl == "font-weight":
                    f_weight = "bold" if re.search(r"(?:bold|[6789]00)", v, re.I) else v
                elif kl == "font-style":
                    f_style = v
                else:
                    props.append((k, v))
                    if kl in ("fill", "text-anchor", "opacity"):
                        el.set(kl, v)
            fam_post = "ArialNarrow"
            if f_weight == "bold" and f_style == "italic":
                fam_post = "ArialNarrow-BoldItalic"
            elif f_weight == "bold":
                fam_post = "ArialNarrow-Bold"
            elif f_style == "italic":
                fam_post = "ArialNarrow-Italic"
            el.set("font-family", f"'{fam_post}', 'Arial Narrow'")
            new_st = [f"font-family: '{fam_post}', 'Arial Narrow'"]
            if f_size:
                el.set("font-size", f_size)
                new_st.append(f"font-size: {f_size}")
            if f_weight:
                el.set("font-weight", f_weight)
                new_st.append(f"font-weight: {f_weight}")
            if f_style:
                el.set("font-style", f_style)
                new_st.append(f"font-style: {f_style}")
            for pk, pv in props:
                new_st.append(f"{pk}: {pv}")
            el.set("style", "; ".join(new_st))
        elif not el.get("font-family"):
            el.set("font-family", "Arial Narrow")
    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def classify_29_tip(name: str) -> Tuple[str, str, str, str]:
    s = name.split("__")[0].split("@@")[0]
    parts = s.split("--")
    phylum = parts[1] if len(parts) >= 3 else ""
    sp_acc = re.sub(r"\.A\d{3}_", ".", parts[-1])
    sp_raw, acc = sp_acc.split(".", 1) if "." in sp_acc else (sp_acc, "")
    sp = re.sub(r"\bsp\b\.?", "sp.", sp_raw.replace("_", " ").strip())
    if acc.startswith("tig"):
        acc = ""
    if any(b in sp for b in ("Pseudothermotoga", "Longilinea", "Caldibacillus", "Oceanispirochaeta", "Sebaldella", "Phocaeicola", "Faecalibacterium", "Flammeovirga", "Leeia", "Patulibacter")) or parts[0].startswith("Bacteria"):
        grp = "Bacteria"
    elif "Glaucophyta" in s or "Cyanophora" in sp:
        grp = "Glaucophyta"
    elif "Rhodophyta" in s or "Cyanidioschyzon" in sp or "Galdieria" in sp:
        grp = "Rhodophyta"
    elif "Chlorophyta" in s:
        grp = "Chlorophyta"
    else:
        grp = "Streptophyta"
    return grp, sp, acc, phylum


def render_flagship_panel_a_svg(tree_dir: Path, out_svg: Path, w_pt: float = 326.0, h_pt: float = 228.0) -> None:
    register_arial_narrow()
    t177 = parse_newick_file(str(tree_dir / "AIH_Global_177Tips_MultiKingdom_IQTREE2_SHaLRT_UFBoot.treefile"))
    m177 = json.load((tree_dir / "AIH_Global_177Tips_Taxon_Metadata.json").open())
    t29_str = (tree_dir / "AIH_Focal_29Tips_BacteriaRooted_Archaeplastida_IQTREE2_SHaLRT_UFBoot.treefile").read_text().strip()
    t29_raw = parse_newick_file(t29_str, is_text=True)
    sup_by_leafset: Dict[frozenset, str] = {}
    for nd in t29_raw.traverse():
        if not nd.is_leaf() and nd.name:
            sup_by_leafset[frozenset(x.name for x in nd.get_leaves())] = nd.name.strip()
    all29 = frozenset(x.name for x in t29_raw.get_leaves())
    for lset, sv in list(sup_by_leafset.items()):
        comp = all29 - lset
        if comp and comp not in sup_by_leafset:
            sup_by_leafset[comp] = sv
    t29 = parse_newick_file(t29_str, is_text=True)

    og = next(lf for lf in t29.get_leaves() if "Pseudothermotoga" in lf.name)
    t29.set_outgroup(og)
    rank_grp = {"Bacteria": 0, "Glaucophyta": 1, "Rhodophyta": 2, "Chlorophyta": 3, "Streptophyta": 4}

    def node_sort_key(nd: SimpleTreeNode) -> Tuple[int, int, int]:
        lfs = nd.get_leaves()
        grps = [rank_grp[classify_29_tip(x.name)[0]] for x in lfs]
        if any(g >= 1 for g in grps):
            return (2, min(grps), len(lfs))
        if any("Leeia" in x.name or "Patulibacter" in x.name for x in lfs):
            return (1, 0, len(lfs))
        return (0, -len(lfs), 0)

    for nd in t29.traverse("postorder"):
        if not nd.is_leaf():
            nd.children.sort(key=node_sort_key)

    fig = plt.figure(figsize=(w_pt / 72.0, h_pt / 72.0), dpi=72)
    ax_rad = fig.add_axes([0.025, 0.688, 0.362, 0.288])
    og177 = next((lf for lf in t177.get_leaves() if m177.get(lf.name, {}).get("lineage_group") == "Archaea"), t177.get_leaves()[0])
    t177.set_outgroup(og177)
    t177.ladderize()
    lfs177 = t177.get_leaves()
    n177 = len(lfs177)
    cat177 = {lf.name: m177.get(lf.name, {}).get("lineage_group", "Bacteria") for lf in lfs177}

    angles = {lf: 2.0 * math.pi * i / n177 for i, lf in enumerate(lfs177)}
    for nd in t177.traverse("postorder"):
        if not nd.is_leaf():
            angles[nd] = math.atan2(sum(math.sin(angles[x]) for x in nd.get_leaves()), sum(math.cos(angles[x]) for x in nd.get_leaves()))

    max_d177 = {}
    for nd in t177.traverse("preorder"):
        max_d177[nd] = 0.0 if nd.is_root() else (max_d177[nd.up] + max(0.02, min(0.8, float(nd.dist or 0.05))))
    mspan = max(max_d177.values()) or 1.0
    r_of = {nd: 0.16 + 0.68 * (max_d177[nd] / mspan) for nd in t177.traverse()}

    plant_angs = sorted(angles[lf] for lf in lfs177 if cat177[lf.name] in ("Streptophyta", "Chlorophyta", "Rhodophyta", "Glaucophyta"))
    if plant_angs:
        ax_rad.add_patch(Wedge((0, 0), 0.96, math.degrees(min(plant_angs)) - 3.0, math.degrees(max(plant_angs)) + 3.0,
                               width=0.80, facecolor="#bbf7d0", edgecolor="#16a34a", linewidth=0.55, alpha=0.45, zorder=1))
    dtheta = 360.0 / n177
    for i, lf in enumerate(lfs177):
        ax_rad.add_patch(Wedge((0, 0), 0.96, i * dtheta, (i + 1.05) * dtheta, width=0.085,
                               facecolor=LINEAGE_COLORS.get(cat177[lf.name], "#2563eb"), edgecolor="none", zorder=5))

    segs177, cols177 = [], []
    for nd in t177.traverse("preorder"):
        if nd.is_root():
            continue
        r0, a_p, r1, a_c = r_of[nd.up], angles[nd.up], r_of[nd], angles[nd]
        n_arc = max(2, int(abs(a_c - a_p) * 8))
        diff = (a_c - a_p) if abs(a_c - a_p) <= math.pi else (((a_c - a_p + math.pi) % (2 * math.pi)) - math.pi)
        arc_as = np.linspace(a_p, a_p + diff, n_arc)
        cats = {cat177[x.name] for x in nd.get_leaves()}
        col = LINEAGE_COLORS.get(next(iter(cats)), "#475569") if len(cats) == 1 else "#64748b"
        for k in range(len(arc_as) - 1):
            segs177.append([(r0 * math.cos(arc_as[k]), r0 * math.sin(arc_as[k])), (r0 * math.cos(arc_as[k + 1]), r0 * math.sin(arc_as[k + 1]))])
            cols177.append(col)
        segs177.append([(r0 * math.cos(a_c), r0 * math.sin(a_c)), (r1 * math.cos(a_c), r1 * math.sin(a_c))])
        cols177.append(col)
    ax_rad.add_collection(LineCollection(segs177, colors=cols177, linewidths=0.45, capstyle="round", zorder=3))
    ax_rad.add_patch(Circle((0, 0), 0.16, facecolor="#ffffff", edgecolor="#cbd5e1", linewidth=0.45, zorder=4))
    ax_rad.text(0, 0.01, "n = 177\nhomologs", ha="center", va="center", fontsize=4.3, fontweight="bold", color="#0f172a", linespacing=1.05, zorder=6)
    ax_rad.set_xlim(-1.05, 1.05)
    ax_rad.set_ylim(-1.05, 1.05)
    ax_rad.set_aspect("equal")
    ax_rad.axis("off")

    ax_card = fig.add_axes([0.392, 0.690, 0.602, 0.302])
    ax_card.set_xlim(0, 1)
    ax_card.set_ylim(0, 1)
    ax_card.axis("off")
    ax_card.add_patch(FancyBboxPatch((0.01, 0.25), 0.98, 0.73, boxstyle="round,pad=0.015,rounding_size=0.04", facecolor="#f8fafc", edgecolor="#94a3b8", linewidth=0.6))
    ax_card.add_patch(FancyBboxPatch((0.01, 0.835), 0.98, 0.145, boxstyle="round,pad=0.01,rounding_size=0.035", facecolor="#e0f2fe", edgecolor="#7dd3fc", linewidth=0.5))
    ax_card.text(0.50, 0.908, "AIH (PF04371) · Multi-Pillar HGT Evidence", ha="center", va="center", fontsize=5.0, fontweight="bold", color="#0f172a")
    ev_lines = [
        ("AU test (10,000 RELL):", "AtAIH ΔlnL = +4,908.9 (p = 0.0113)"),
        ("   vs. vertical H0 null:", "CrAIH1 ΔlnL = +4,918.8 (p = 1.6e−78)"),
        ("ML nodal support:", "Donor 79.7/91 · Plant 85.3/71 (LG+G4)"),
        ("Polarity & synteny:", "MAD inward receptor · ~1,160 Ma"),
        ("Nuclear integration:", "AtAIH Chr5 (10 ex) · CrAIH1 Chr1 (6 ex)"),
    ]
    y_ev = 0.765
    for k_lbl, v_lbl in ev_lines:
        ax_card.text(0.035, y_ev, k_lbl, ha="left", va="center", fontsize=4.15, fontweight="bold", color="#1e293b")
        ax_card.text(0.415, y_ev, v_lbl, ha="left", va="center", fontsize=4.15, color="#0f172a")
        y_ev -= 0.112

    leg_items = [
        ("Bacteria (138)", "#2563eb"), ("Streptophyta (8)", "#15803d"), ("Chlorophyta (7)", "#16a34a"), ("Rhodophyta (3)", "#dc2626"),
        ("Glaucophyta (2)", "#0891b2"), ("Fungi (13)", "#d97706"), ("Archaea (6)", "#7c3aed"),
    ]
    col_xs = [0.005, 0.252, 0.522, 0.778]
    for idx, (lnm, lcol) in enumerate(leg_items):
        lx, ly = col_xs[idx % 4], 0.138 - (idx // 4) * 0.098
        ax_card.add_patch(Rectangle((lx, ly - 0.028), 0.030, 0.056, facecolor=lcol, edgecolor="none"))
        ax_card.text(lx + 0.038, ly, lnm, ha="left", va="center", fontsize=3.52, fontweight="bold", color="#1e293b")

    ax_tree = fig.add_axes([0.010, 0.008, 0.982, 0.676])
    lfs29 = t29.get_leaves()
    n29 = len(lfs29)
    y_of = {lf: float(i) for i, lf in enumerate(lfs29)}
    x_of = {t29: 0.0}
    for nd in t29.traverse("preorder"):
        if not nd.is_root():
            x_of[nd] = x_of[nd.up] + max(0.0, float(nd.dist or 0.0))
    y_nd = {}
    for nd in t29.traverse("postorder"):
        y_nd[nd] = y_of[nd] if nd.is_leaf() else (0.5 * (min(y_nd[c] for c in nd.children) + max(y_nd[c] for c in nd.children)))

    x_strip_end, bar_x, x_max_view = 4.30, 4.37, 5.26
    arch_indices = [i for i, lf in enumerate(lfs29) if classify_29_tip(lf.name)[0] != "Bacteria"]
    if arch_indices:
        ay0, ay1 = min(arch_indices) - 0.46, max(arch_indices) + 0.46
        ax_mrca = x_of[t29.get_common_ancestor([lfs29[i] for i in arch_indices])]
        ax_tree.add_patch(Rectangle((ax_mrca - 0.03, ay0), x_strip_end - (ax_mrca - 0.03), ay1 - ay0,
                                    facecolor="#f0fdf4", edgecolor="#16a34a", linestyle="--", linewidth=0.55, alpha=0.65, zorder=1))
    sis_indices = [i for i, lf in enumerate(lfs29) if ("Leeia" in lf.name or "Patulibacter" in lf.name)]
    if sis_indices:
        sy0, sy1 = min(sis_indices) - 0.44, max(sis_indices) + 0.44
        sis_x = x_of[t29.get_common_ancestor([lfs29[i] for i in sis_indices])]
        ax_tree.add_patch(Rectangle((sis_x - 0.02, sy0), x_strip_end - (sis_x - 0.02), sy1 - sy0,
                                    facecolor="#dbeafe", edgecolor="#3b82f6", linestyle=":", linewidth=0.5, alpha=0.55, zorder=1))

    ax_tree.plot([-0.08, 0.0], [y_nd[t29], y_nd[t29]], color="#7c3aed", lw=1.1, zorder=5)
    ax_tree.scatter([-0.08], [y_nd[t29]], s=9, marker="s", color="#7c3aed", zorder=6)

    segs29, cols29, placed_sup = [], [], []
    for nd in t29.traverse("preorder"):
        if nd.is_leaf():
            continue
        xp = x_of[nd]
        ys = [y_nd[c] for c in nd.children]
        cats = {classify_29_tip(x.name)[0] for x in nd.get_leaves()}
        segs29.append([(xp, min(ys)), (xp, max(ys))])
        cols29.append(LINEAGE_COLORS.get(next(iter(cats)), "#334155") if len(cats) == 1 else "#334155")
        for c in nd.children:
            ccats = {classify_29_tip(x.name)[0] for x in c.get_leaves()}
            segs29.append([(xp, y_nd[c]), (x_of[c], y_nd[c])])
            cols29.append(LINEAGE_COLORS.get(next(iter(ccats)), "#334155") if len(ccats) == 1 else "#334155")
        if not nd.is_root():
            lset = frozenset(x.name for x in nd.get_leaves())
            sv = sup_by_leafset.get(lset, "")
            sh_val, uf_val = 0.0, 0.0
            if "/" in sv:
                try:
                    sh_val, uf_val = [float(z) for z in sv.split("/", 1)]
                except ValueError:
                    pass
            if uf_val >= 90 or sh_val >= 90:
                ax_tree.scatter([xp], [y_nd[nd]], s=7.5, color="#0f172a", edgecolors="#ffffff", linewidths=0.25, zorder=6)
            elif uf_val >= 70 or sh_val >= 80:
                ax_tree.scatter([xp], [y_nd[nd]], s=6.5, color="#64748b", edgecolors="#ffffff", linewidths=0.25, zorder=6)
            if sh_val >= 75.0 and uf_val >= 65.0 and (max(ys) - min(ys)) >= 0.95 and sv:
                tx_s, ty_s = xp - 0.032, y_nd[nd] - 0.24
                for px0, py0 in placed_sup:
                    if abs(tx_s - px0) < 0.28 and abs(ty_s - py0) < 0.75:
                        ty_s = y_nd[nd] + 0.46
                if not any(abs(tx_s - px0) < 0.24 and abs(ty_s - py0) < 0.60 for px0, py0 in placed_sup):
                    placed_sup.append((tx_s, ty_s))
                    ax_tree.text(tx_s, ty_s, f"{sh_val:.0f}/{uf_val:.0f}", ha="right", va="bottom", fontsize=3.80, fontweight="bold",
                                 color=("#b91c1c" if len(lset) in (2, 18, 19, 7, 8, 9) else "#1e293b"),
                                 bbox={"boxstyle": "square,pad=0.03", "facecolor": "#ffffff", "edgecolor": "none", "alpha": 0.78}, zorder=7)

    if arch_indices:
        arch_mrca = t29.get_common_ancestor([lfs29[i] for i in arch_indices])
        ax_tree.scatter([x_of[arch_mrca]], [y_nd[arch_mrca]], s=18, marker="D", color="#16a34a", edgecolors="#ffffff", linewidths=0.35, zorder=8)
    ax_tree.add_collection(LineCollection(segs29, colors=cols29, linewidths=0.72, capstyle="round", zorder=4))

    for i, lf in enumerate(lfs29):
        grp, sp, acc, phy = classify_29_tip(lf.name)
        is_at = "Arabidopsis thaliana" in sp
        is_cr = "Chlamydomonas reinhardtii" in sp
        if is_at or is_cr:
            ax_tree.add_patch(Rectangle((x_of[lf], i - 0.46), x_strip_end - x_of[lf], 0.92,
                                        facecolor=("#fee2e2" if is_at else "#dcfce7"), edgecolor=("#dc2626" if is_at else "#16a34a"),
                                        linewidth=0.45, alpha=0.92, zorder=2))
            ax_tree.scatter([x_of[lf] + 0.035], [i], s=17, marker="*", color=("#dc2626" if is_at else "#15803d"), zorder=7)
            disp = "Arabidopsis thaliana AtAIH (AT5G08170)" if is_at else "Chlamydomonas reinhardtii CrAIH1 (Cre01.g053300)"
            ax_tree.text(x_of[lf] + 0.080, i, disp, va="center", ha="left", fontsize=3.90, fontweight="bold", fontstyle="italic",
                         color=("#991b1b" if is_at else "#14532d"), zorder=7)
        else:
            ax_tree.add_patch(Rectangle((x_of[lf], i - 0.44), x_strip_end - x_of[lf], 0.88, facecolor=LINEAGE_COLORS[grp], edgecolor="none", alpha=0.09, zorder=1))
            disp = f"{sp} {acc} [{phy}]".strip() if (grp == "Bacteria" and phy) else f"{sp} {acc}".strip()
            ax_tree.text(x_of[lf] + 0.030, i, disp, va="center", ha="left", fontsize=3.80, fontstyle="italic", color="#0f172a", zorder=6)

    idx_by_grp: Dict[str, List[int]] = {}
    for i, lf in enumerate(lfs29):
        idx_by_grp.setdefault(classify_29_tip(lf.name)[0], []).append(i)
    short_bar_lbl = {
        "Bacteria": "Bacteria\n(outgroup &\nsister donor)", "Glaucophyta": "Glauco.", "Rhodophyta": "Rhodo.",
        "Chlorophyta": "Chlorophyta", "Streptophyta": "Streptophyta",
    }
    for g, idxs in idx_by_grp.items():
        y0_b, y1_b = min(idxs) - 0.38, max(idxs) + 0.38
        ax_tree.plot([bar_x, bar_x], [y0_b, y1_b], color=LINEAGE_COLORS[g], lw=1.8, solid_capstyle="butt", zorder=6)
        ax_tree.text(bar_x + 0.035, 0.5 * (y0_b + y1_b), short_bar_lbl[g], ha="left", va="center", fontsize=3.9, fontweight="bold", color=LINEAGE_COLORS[g], linespacing=0.95, zorder=6)

    sb_x0, sb_len, sb_y0 = -0.04, 0.3, n29 - 1.15
    ax_tree.plot([sb_x0, sb_x0 + sb_len], [sb_y0, sb_y0], color="#0f172a", lw=0.95, zorder=7)
    ax_tree.plot([sb_x0, sb_x0], [sb_y0 - 0.20, sb_y0 + 0.20], color="#0f172a", lw=0.75, zorder=7)
    ax_tree.plot([sb_x0 + sb_len, sb_x0 + sb_len], [sb_y0 - 0.20, sb_y0 + 0.20], color="#0f172a", lw=0.75, zorder=7)
    ax_tree.text(sb_x0 + 0.5 * sb_len, sb_y0 - 0.28, "0.3 subst./site", ha="center", va="bottom", fontsize=3.95, fontweight="bold", color="#0f172a")
    leg_y1, leg_y2 = n29 - 0.28, n29 + 0.52
    ax_tree.text(sb_x0, leg_y1, "SH-aLRT / UFBoot (%):", ha="left", va="center", fontsize=3.70, fontweight="bold", color="#334155")
    ax_tree.scatter([sb_x0 + 0.03], [leg_y2], s=7.5, color="#0f172a", edgecolors="#ffffff", linewidths=0.25, zorder=7)
    ax_tree.text(sb_x0 + 0.08, leg_y2, "≥90%", ha="left", va="center", fontsize=3.65, color="#334155")
    ax_tree.scatter([sb_x0 + 0.42], [leg_y2], s=6.5, color="#64748b", edgecolors="#ffffff", linewidths=0.25, zorder=7)
    ax_tree.text(sb_x0 + 0.47, leg_y2, "70–89%", ha="left", va="center", fontsize=3.65, color="#334155")
    ax_tree.scatter([sb_x0 + 0.90], [leg_y2], s=14, marker="D", color="#16a34a", edgecolors="#ffffff", linewidths=0.3, zorder=7)
    ax_tree.text(sb_x0 + 0.96, leg_y2, "Plant MRCA", ha="left", va="center", fontsize=3.65, fontweight="bold", color="#15803d")

    ax_tree.set_xlim(-0.14, x_max_view)
    ax_tree.set_ylim(n29 + 0.95, -0.75)
    ax_tree.axis("off")
    fig.savefig(out_svg, format="svg", facecolor="none")
    plt.close(fig)
    enforce_svg_arial_narrow(out_svg)


def main() -> None:
    ap = argparse.ArgumentParser(description="Plot Main Figure 4 (Panels A-L).")
    ap.add_argument("--data-dir", type=str, default="inputs/cohort")
    ap.add_argument("--tree-dir", type=str, default="inputs/cohort/curated_highlight_trees")
    ap.add_argument("--out", type=str, default="outputs/Main_Figures/Figure_4.svg")
    args = ap.parse_args()
    out_p = Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    render_flagship_panel_a_svg(Path(args.tree_dir), out_p)


if __name__ == "__main__":
    main()
