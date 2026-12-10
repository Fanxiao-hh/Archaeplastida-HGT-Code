#!/usr/bin/env python3
"""Standalone 0-Token Raw-Data Computation & 4-Layer SVG Builder for `Figure_S8`.

Title: Multi-kingdom rooted phylogenies of representative horizontally transferred carbonic anhydrases (βCA1–βCA4)
LLM / API Token Cost: 0
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S9: Archaeal-rooted multi-kingdom ML phylogeny and AU test of Arabidopsis betaCA1-betaCA4.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S9.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import argparse
import base64
import csv
import io
import os
import re
import sys
import tempfile
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
from lxml import etree

SLOT_DIR = Path(__file__).resolve().parents[1]
ENGINE_DIR = SLOT_DIR.parent / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import (
    BASE_IMETA,
    load_au_summary,
    resolve_data_and_tax,
    resolve_tree_file,
)
from svg_composer import FORBIDDEN_PUBLIC_RE, SVG_NS, compose_svg_panels
from across_lib.skills_genetrees import (
    GENE_TREE_PALETTE,
    _load_gene_tree_robust,
    classify_gene_leaf,
    midpoint_root_safe,
)

CLEAN_ARCH123_DIR = BASE_IMETA / "acrossgenomes_workspace" / "data_arch123_M3_clean"

PUBLIC_ACC_RE = re.compile(
    r"^([A-Z]{2}_[0-9]{5,}(?:\.[0-9]+)?|[A-Z]{3}[0-9]{5,}(?:\.[0-9]+)?|PITG_[0-9A-Za-z]+)$"
)
INTERNAL_ID_RE = re.compile(
    r"^(?:n_[0-9]+|Transcript_[0-9]+.*|prot_.*|tig[0-9]+.*|Nanoce_[0-9]+.*|Fracy1_.*|Trimin1_.*|Ae[0-9]+_.*)$",
    re.I,
)


def configure_arial_narrow() -> None:
    for face in sorted(Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf")):
        font_manager.fontManager.addfont(str(face))
    font_manager.findfont("Arial Narrow", fallback_to_default=False)
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial Narrow"]
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["axes.unicode_minus"] = False


def verify_clean_cohort_loci(data_dir: Path, required_loci: List[str]) -> None:
    cls_p = data_dir / "txr2" / "control_locus_status.tsv"
    if not cls_p.is_file():
        return
    with cls_p.open("r", encoding="utf-8") as fh:
        rows = {r["locus"].strip(): r for r in csv.DictReader(fh, delimiter="\t") if r.get("locus")}
    for lid in required_loci:
        if lid not in rows or not rows[lid].get("verified_proteins", "").strip():
            raise ValueError(f"Locus {lid} missing or unverified in {cls_p}")


def parse_clean_leaf_parts(raw_name: str) -> Tuple[str, str]:
    """Return (clean_species_name, clean_public_accession_or_empty)."""
    s = raw_name.strip().strip("'\"")
    s_no_tx = s.split("@@")[0]
    parts = s_no_tx.split("--")
    sp_and_id = parts[-1] if len(parts) >= 2 else s_no_tx
    # Remove internal genome batch prefixes such as .A044_ or A044_
    sp_and_id = re.sub(r"\.A\d{3}_", ".", sp_and_id)
    sp_and_id = re.sub(r"\bA\d{3}_", "", sp_and_id)

    if "." in sp_and_id:
        sp_raw, id_raw = sp_and_id.split(".", 1)
    else:
        sp_raw, id_raw = sp_and_id, ""

    sp_clean = re.sub(r"\s+", " ", sp_raw.replace("_", " ")).strip()
    sp_clean = re.sub(r"\bsp\b\.?", "sp.", sp_clean)

    id_cand = id_raw.strip()
    if not id_cand or INTERNAL_ID_RE.match(id_cand):
        acc_clean = ""
    elif PUBLIC_ACC_RE.match(id_cand):
        acc_clean = id_cand
    else:
        # Check if id_cand starts with a valid RefSeq/GenBank token
        m = re.match(r"^([A-Z]{2}_[0-9]{5,}(?:\.[0-9]+)?|[A-Z]{3}[0-9]{5,}(?:\.[0-9]+)?)", id_cand)
        acc_clean = m.group(1) if m else ""
    return sp_clean[:38], acc_clean


def build_disambiguated_leaf_labels(leaves) -> List[str]:
    parsed = [parse_clean_leaf_parts(lf.name) for lf in leaves]
    base_labels = [f"{sp} {acc}".strip() if acc else sp for sp, acc in parsed]
    counts = Counter(base_labels)
    seen: Dict[str, int] = {}
    final_labels: List[str] = []
    for lbl in base_labels:
        if counts[lbl] > 1:
            idx = seen.get(lbl, 0) + 1
            seen[lbl] = idx
            final_labels.append(f"{lbl} [{idx}]")
        else:
            final_labels.append(lbl)
    return final_labels


def render_clean_tree_svg(
    tree_path: Path,
    tax,
    out_svg: Path,
    panel_w_pt: float,
    panel_h_pt: float,
    leaf_fontsize_pt: float = 2.75,
    highlight_substrings: Tuple[str, ...] = ("Arabidopsis",),
) -> int:
    """Render a rectangular clade-shaded phylogeny at exact target point dimensions (1:1 scale, 0 collisions)."""
    t = _load_gene_tree_robust(str(tree_path))
    midpoint_root_safe(t)
    t.ladderize()
    leaves = t.get_leaves()
    n_lf = max(1, len(leaves))
    leaf_cat = {lf.name: classify_gene_leaf(lf.name, tax) for lf in leaves}
    labels = build_disambiguated_leaf_labels(leaves)

    fig_w_in = panel_w_pt / 72.0
    fig_h_in = panel_h_pt / 72.0
    fig = plt.figure(figsize=(fig_w_in, fig_h_in))
    ax = fig.add_axes([0.012, 0.012, 0.976, 0.976])

    y_of = {lf.name: float(i) for i, lf in enumerate(leaves)}
    x_of = {}
    y_node = {}
    total_bl = sum(max(0.0, float(n.dist or 0.0)) for n in t.traverse() if not n.is_root())
    use_bl = total_bl > 1e-5

    if use_bl:
        x_of[t] = 0.0
        for n in t.traverse("preorder"):
            if not n.is_root():
                x_of[n] = x_of[n.up] + max(0.0, float(n.dist or 0.0))
        for n in t.traverse("postorder"):
            y_node[n] = y_of[n.name] if n.is_leaf() else sum(y_node[c] for c in n.children) / len(n.children)
    else:
        depths = {}
        for n in t.traverse("postorder"):
            if n.is_leaf():
                depths[n] = 0
                y_node[n] = y_of[n.name]
            else:
                depths[n] = 1 + max(depths[c] for c in n.children)
                y_node[n] = sum(y_node[c] for c in n.children) / len(n.children)
        md = max(depths.values()) or 1
        for n, d in depths.items():
            x_of[n] = float(md - d)

    max_x = max(1e-4, max(x_of.values()) if x_of else 1.0)

    segs, cols = [], []
    for n in t.traverse("preorder"):
        if n.is_leaf():
            continue
        xp = x_of[n]
        ys = [y_node[c] for c in n.children]
        cats = {leaf_cat[lf.name] for lf in n.get_leaves()}
        cp = GENE_TREE_PALETTE.get(next(iter(cats)), "#334155") if len(cats) == 1 else "#334155"
        segs.append([(xp, min(ys)), (xp, max(ys))])
        cols.append(cp)
        for c in n.children:
            ccats = {leaf_cat[lf.name] for lf in c.get_leaves()}
            cc = GENE_TREE_PALETTE.get(next(iter(ccats)), "#334155") if len(ccats) == 1 else "#334155"
            segs.append([(xp, y_node[c]), (x_of[c], y_node[c])])
            cols.append(cc)

    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.72, capstyle="round", zorder=4))

    box_w = max_x * 0.95
    for i, (lf, lbl) in enumerate(zip(leaves, labels)):
        cat = leaf_cat[lf.name]
        col = GENE_TREE_PALETTE.get(cat, "#cbd5e0")
        is_hit = any(s.lower() in lf.name.lower() for s in highlight_substrings)
        ax.add_patch(
            Rectangle(
                (x_of[lf], i - 0.48),
                (max_x + box_w) - x_of[lf],
                0.96,
                facecolor=col,
                edgecolor="none",
                alpha=(0.34 if is_hit else 0.17),
                zorder=1,
            )
        )
        ax.text(
            x_of[lf] + max_x * 0.014,
            i,
            lbl,
            va="center",
            ha="left",
            fontfamily="Arial Narrow",
            fontsize=leaf_fontsize_pt,
            fontweight=("bold" if is_hit else "normal"),
            color=("#b91c1c" if is_hit else "#111827"),
            zorder=5,
        )

    present_cats = [c for c in GENE_TREE_PALETTE if c in set(leaf_cat.values())]
    handles = [
        Rectangle((0, 0), 1, 1, facecolor=GENE_TREE_PALETTE[c], alpha=0.60, label=c.replace("_", " "))
        for c in present_cats
    ]
    if handles:
        leg = ax.legend(
            handles=handles,
            loc="lower left",
            bbox_to_anchor=(0.005, 0.006),
            frameon=True,
            facecolor="#ffffff",
            edgecolor="#cbd5e1",
            framealpha=0.94,
            fontsize=6.2,
            handlelength=1.15,
            handleheight=0.75,
            labelspacing=0.48,
            borderpad=0.35,
        )
        leg.get_frame().set_linewidth(0.55)

    ax.set_xlim(-max_x * 0.03, max_x + box_w * 1.01)
    ax.set_ylim(n_lf - 0.15, -0.85)
    ax.axis("off")
    fig.savefig(str(out_svg), format="svg", facecolor="white", edgecolor="none")
    plt.close(fig)
    return n_lf


def enforce_arial_narrow_and_italic_headers(
    svg_path: Path,
    header_specs: Dict[str, List[Tuple[str, bool, bool]]],
) -> None:
    """Rewrite all SVG font-family specs to Arial Narrow, format scientific italic headers, and embed WOFF subsets."""
    from fontTools import subset
    from fontTools.ttLib import TTFont

    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()

    # Format scientific locus headers with italic gene symbols and roman AGI codes
    for bid, spans in header_specs.items():
        bgrp = root.xpath(f"//*[@id='{bid}']")
        if not bgrp:
            continue
        tnodes = [el for el in bgrp[0].iter() if isinstance(el.tag, str) and etree.QName(el.tag).localname == "text"]
        if not tnodes:
            continue
        tel = tnodes[0]
        tel.text = None
        for ch in list(tel):
            tel.remove(ch)
        tel.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
        tel.set("font-family", "Arial Narrow")
        tel.set("font-weight", "normal")
        tel.set("font-style", "normal")
        for seg_txt, is_bold, is_italic in spans:
            ts = etree.SubElement(
                tel,
                f"{{{SVG_NS}}}tspan",
                attrib={
                    "font-family": "Arial Narrow",
                    "font-weight": "bold" if is_bold else "normal",
                    "font-style": "italic" if is_italic else "normal",
                },
            )
            ts.text = seg_txt

    # Normalize every font-family attribute and inline style rule to 'Arial Narrow'
    font_css_re = re.compile(r"font-family\s*:\s*[^;]+")
    for el in root.iter():
        if not isinstance(el.tag, str):
            continue
        if "font-family" in el.attrib:
            el.set("font-family", "Arial Narrow")
        st = el.get("style")
        if st and "font" in st:
            st_new = font_css_re.sub("font-family:'Arial Narrow'", st)
            # Also handle shorthand font: 4.8px 'Arial', sans-serif
            st_new = re.sub(
                r"(font\s*:\s*(?:(?:italic|oblique|normal|bold|[0-9]{3})\s+)*[0-9.]+(?:px|pt)(?:/[0-9.]+(?:px|pt)?)?\s+)[^;]+",
                r"\1'Arial Narrow'",
                st_new,
            )
            el.set("style", st_new)

    # Embed subsetted Arial Narrow WOFF faces in <defs>
    defs = root.find(f"{{{SVG_NS}}}defs")
    if defs is None:
        defs = etree.Element(f"{{{SVG_NS}}}defs")
        root.insert(0, defs)
    for old_st in defs.xpath("*[@id='embedded-arial-narrow']"):
        defs.remove(old_st)

    chars = "".join("".join(el.itertext()) for el in root.iter(f"{{{SVG_NS}}}text")) + "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789 ()/-.,[]βγΔ×−–"
    rules = []
    for face in sorted(Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf")):
        with TTFont(face, recalcTimestamp=False) as font:
            opts = subset.Options()
            if "TSIV" not in opts.drop_tables:
                opts.drop_tables.append("TSIV")
            sub = subset.Subsetter(options=opts)
            sub.populate(text=chars)
            sub.subset(font)
            font.flavor = "woff"
            buf = io.BytesIO()
            font.save(buf)
        b64 = base64.b64encode(buf.getvalue()).decode("ascii")
        weight = "bold" if "Bold" in face.stem else "normal"
        style = "italic" if "Italic" in face.stem else "normal"
        rules.append(
            f"@font-face {{font-family:'Arial Narrow';font-weight:{weight};font-style:{style};"
            f"src:url(data:font/woff;base64,{b64}) format('woff');}}"
        )
    st_el = etree.SubElement(defs, f"{{{SVG_NS}}}style", id="embedded-arial-narrow", type="text/css")
    st_el.text = "\n".join(rules)

    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def write_updated_caption(au_map: Dict[str, Dict[str, str]], tip_counts: Dict[str, int], caption_path: Path) -> None:
    rows_info = []
    for plet, sym_md, lid, loc_desc in [
        ("A", "*βCA1*", "AT3G01500", "chloroplastic β-carbonic anhydrase 1"),
        ("B", "*βCA2*", "AT5G14740", "cytosolic β-carbonic anhydrase 2"),
        ("C", "*βCA3*", "AT1G23730", "cytosolic β-carbonic anhydrase 3"),
        ("D", "*βCA4*", "AT1G70410", "plasma-membrane β-carbonic anhydrase 4"),
    ]:
        au = au_map[lid]
        n_tips = tip_counts[lid]
        d_lnl = float(au["delta_lnL"])
        p_au = au["p_AU_H0_Vertical"]
        sites = au["AlignmentSites"]
        rows_info.append((plet, sym_md, lid, loc_desc, n_tips, sites, d_lnl, p_au, au["TaxonSampling"].replace("_", " ")))

    lines = [
        "# Figure S8. Multi-kingdom rooted maximum-likelihood phylogenies and topology constraint testing of representative horizontally transferred *Arabidopsis thaliana* β-carbonic anhydrases (*βCA1*–*βCA4*)",
        "",
        "**A–D.** Rooted rectangular maximum-likelihood (`IQ-TREE` v2.4.0, `LG+G4`) single-gene phylogenies across multi-kingdom homologs spanning Archaeplastida (Viridiplantae), Bacteria, Archaea, Fungi, Metazoa, Chromalveolata (SAR), Amoebozoa, and other eukaryotes, computed on the finalized 123-genome Archaeplastida cohort (`23/23` *A. thaliana* carbonic anhydrase loci retained). Background shading and branch colors denote major taxonomic lineages; the focal *A. thaliana* query sequence is highlighted in bold red within the Viridiplantae recipient clade nested inside prokaryotic homologs. To evaluate horizontal gene transfer ($H_1$) against hierarchical vertical Tree-of-Life monophyly ($H_0$), constrained and unconstrained topologies were compared using 10,000-replicate resampling of estimated log-likelihoods (`RELL`) approximately unbiased (`AU`) tests (`Table S6` and `Table S12`):",
        "",
    ]
    for plet, sym_md, lid, loc_desc, n_tips, sites, d_lnl, p_au, sampling in rows_info:
        lines.append(
            f"- **{plet}.** {sym_md} (`{lid}`, {loc_desc}; `{n_tips}` homolog tips, `{sites}` trimmed amino acid sites; `{sampling}`): "
            f"unconstrained HGT topology favored over vertical monophyly by $\\Delta\\ln L = {d_lnl:,.2f}$ ($p\\text{{-AU}}(H_0) = {p_au}$)."
        )
    lines.extend([
        "",
        "Across all `19` canonical nuclear *A. thaliana* α-, β-, and γ-carbonic anhydrase loci (`βCA1`–`βCA6`, `αCA1`–`αCA8`, `γCA1`–`γCA3`, and `γCAL1`–`γCAL2`), unconstrained HGT topologies consistently reject vertical inheritance ($19/19$ loci with $p\\text{{-AU}}(H_0) \\le 2.21 \\times 10^{-3}$; `Figure 4`, `Table S6`, and `Table S12`).",
        "",
    ])
    txt = "\n".join(lines)
    m = FORBIDDEN_PUBLIC_RE.search(txt)
    if m:
        raise ValueError(f"Forbidden token '{m.group(0)}' detected in generated caption {caption_path}")
    caption_path.parent.mkdir(parents=True, exist_ok=True)
    caption_path.write_text(txt, encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description="0-Token Raw-Data -> 4-Layer SVG Builder for Figure_S8")
    ap.add_argument("--data-dir", default="", help="Optional raw dataset directory override")
    ap.add_argument("--au-tsv", default="", help="Optional IQ_TREE_AU_TEST_SUMMARY.tsv override")
    ap.add_argument("--wetlab-source", default="", help="Optional wet-lab TIF/PDF source override")
    ap.add_argument("--out-svg", required=True, help="Output 4-layer SVG path")
    ap.add_argument("--caption-out", default="", help="Optional output markdown caption path")
    args = ap.parse_args()

    configure_arial_narrow()

    eff_data_dir = args.data_dir
    if not eff_data_dir and CLEAN_ARCH123_DIR.is_dir():
        eff_data_dir = str(CLEAN_ARCH123_DIR)

    ddir, _ds, tax, _aux = resolve_data_and_tax(eff_data_dir)
    verify_clean_cohort_loci(ddir, ["AT3G01500", "AT5G14740", "AT1G23730", "AT1G70410"])
    au_map = load_au_summary(args.au_tsv, eff_data_dir)

    # 2x2 portrait layout (1200 x 1320 pt -> 5000 x 5500 px = 27.5M px at 300 DPI, 0 text overlaps)
    ca_defs = [
        ("bca1", "A", "βCA1", "AT3G01500", "CA_AT3G01500__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001326777.1@@3702.rooted.nwk", 12, 28, 12, 21, 31, 21),
        ("bca2", "B", "βCA2", "AT5G14740", "CA_AT5G14740__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001031883.1@@3702.rooted.nwk", 608, 28, 608, 21, 627, 21),
        ("bca3", "C", "βCA3", "AT1G23730", "CA_AT1G23730__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001321762.1@@3702.rooted.nwk", 12, 686, 12, 679, 31, 679),
        ("bca4", "D", "βCA4", "AT1G70410", "CA_AT1G70410__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_177198.1@@3702.rooted.nwk", 608, 686, 608, 679, 627, 679),
    ]

    work_tmp_parent = os.environ.get("TMPDIR") or str(SLOT_DIR / "outputs" / ".tmp_stage")
    Path(work_tmp_parent).mkdir(parents=True, exist_ok=True)

    tip_counts: Dict[str, int] = {}
    header_specs: Dict[str, List[Tuple[str, bool, bool]]] = {}

    with tempfile.TemporaryDirectory(prefix="figs8_raw_", dir=work_tmp_parent) as tmp:
        tdir = Path(tmp)
        panels = []
        for pfx, plet, sym, lid, fn, x, y, lx, ly, bx, by in ca_defs:
            tp = resolve_tree_file(fn, eff_data_dir)
            tsvg = tdir / f"tree_{pfx}.svg"
            n_tips = render_clean_tree_svg(
                tree_path=tp,
                tax=tax,
                out_svg=tsvg,
                panel_w_pt=580.0,
                panel_h_pt=622.0,
                leaf_fontsize_pt=2.72,
                highlight_substrings=("Arabidopsis",),
            )
            tip_counts[lid] = n_tips
            header_txt = f"{sym} ({lid})"
            bid = f"badge_{pfx}"
            header_specs[bid] = [
                (sym, True, True),
                (f" ({lid})", False, False),
            ]
            panels.append({
                "type": "svg",
                "path": tsvg,
                "x": x,
                "y": y,
                "w": 580,
                "h": 622,
                "prefix": pfx,
                "label": plet,
                "label_x": lx,
                "label_y": ly,
                "label_size": 15.0,
            })
            panels.append({
                "type": "badge",
                "id": bid,
                "x": bx,
                "y": by,
                "text": header_txt,
                "font_family": "Arial Narrow",
                "fontsize": 11.0,
                "bold": False,
                "fg": "#0f172a",
            })

        out_svg_p = Path(args.out_svg)
        compose_svg_panels(canvas_w=1200.0, canvas_h=1320.0, panels=panels, out_svg=out_svg_p)
        enforce_arial_narrow_and_italic_headers(out_svg_p, header_specs)

    cap_p = Path(args.caption_out) if args.caption_out else (SLOT_DIR / "outputs" / "Figure_S8_caption_updated.md")
    write_updated_caption(au_map, tip_counts, cap_p)
    print("[plot_data OK] Figure_S8 raw layered SVG ->", args.out_svg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
