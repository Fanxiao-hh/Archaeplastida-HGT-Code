#!/usr/bin/env python3
"""Standalone 0-Token Raw-Data Computation & 4-Layer SVG Builder for `Figure_S19`.

Title: Multi-kingdom rooted phylogeny, domain structure, and Arabidopsis mutant phenotype of APRT2 / APT2 (AT1G80050)
LLM / API Token Cost: 0
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S20: Rooted multi-kingdom ML tree, AU test, domain model, and mutant phenotype of APRT2 / APT2 (AT1G80050).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S20.svg', help="Output figure or table path")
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

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from lxml import etree
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
from PIL import Image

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


def verify_clean_cohort_locus(data_dir: Path, lid: str) -> None:
    cls_p = data_dir / "txr2" / "control_locus_status.tsv"
    if not cls_p.is_file():
        return
    with cls_p.open("r", encoding="utf-8") as fh:
        rows = {r["locus"].strip(): r for r in csv.DictReader(fh, delimiter="\t") if r.get("locus")}
    if lid not in rows or not rows[lid].get("verified_proteins", "").strip():
        raise ValueError(f"Locus {lid} missing or unverified in {cls_p}")


def parse_clean_leaf_parts(raw_name: str) -> Tuple[str, str]:
    s = raw_name.strip().strip("'\"")
    s_no_tx = s.split("@@")[0]
    parts = s_no_tx.split("--")
    sp_and_id = parts[-1] if len(parts) >= 2 else s_no_tx
    sp_and_id = re.sub(r"\.A\d{3}_", ".", sp_and_id)
    sp_and_id = re.sub(r"\bA\d{3}_", "", sp_and_id)

    if "." in sp_and_id:
        sp_raw, id_raw = sp_and_id.split(".", 1)
    else:
        sp_raw, id_raw = sp_and_id, ""

    sp_clean = re.sub(r"\s+", " ", sp_raw.replace("_", " ")).strip()
    if sp_clean.upper() in ("NA", "UNKNOWN", "") and len(parts) >= 2:
        fallback_lin = next(( seg for seg in reversed(parts[:-1]) if seg.strip() and seg.strip().upper() != "NA" ), "Unclassified")
        sp_clean = re.sub(r"\s+", " ", fallback_lin.replace("_", " ")).strip() + " sp."
    sp_clean = re.sub(r"\bsp\b\.?", "sp.", sp_clean)

    id_cand = id_raw.strip()
    if not id_cand or INTERNAL_ID_RE.match(id_cand):
        acc_clean = ""
    elif PUBLIC_ACC_RE.match(id_cand):
        acc_clean = id_cand
    else:
        m = re.match(r"^([A-Z]{2}_[0-9]{5,}(?:\.[0-9]+)?|[A-Z]{3}[0-9]{5,}(?:\.[0-9]+)?)", id_cand)
        acc_clean = m.group(1) if m else ""
    return sp_clean[:42], acc_clean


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


def extract_clean_right_plate(pdf_src: Optional[str], page_no: int, x_frac: float, out_png: Path) -> Path:
    """Extract 100% of original right-hand Arabidopsis mutant photography & T-DNA domain diagram while cleaning outer-margin border smudges."""
    pdf_p = Path(pdf_src) if pdf_src and Path(pdf_src).is_file() else (BASE_IMETA / "CombinedPDF.pdf")
    doc = fitz.open(str(pdf_p))
    pg = doc[page_no - 1]
    xref = pg.get_images(full=True)[0][0]
    pix = fitz.Pixmap(doc, xref)
    im = (
        Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
        if pix.n == 3
        else Image.frombytes("RGBA", [pix.width, pix.height], pix.samples).convert("RGB")
    )
    doc.close()
    arr = np.array(im)
    w, h = im.size
    black_cols = [x for x in range(int(w * 0.52), w) if np.mean(arr[int(h * 0.08) : int(h * 0.55), x] < 35) > 0.55]
    xb_min = min(black_cols) if black_cols else int(w * x_frac)
    xb_max = max(black_cols) if black_cols else (w - 1)
    black_rows = [y for y in range(0, int(h * 0.88)) if np.mean(arr[y, xb_min : xb_max + 1] < 35) > 0.55]
    yb_max = max(black_rows) if black_rows else int(h * 0.78)

    x0 = max(0, xb_min - 16)
    # Mask left-panel tree bleed cleanly across full height
    arr[:, : max(0, xb_min - 4)] = 255
    # Locate bottom of domain diagram text/ticks and whiten any faint outer margin shadow bands below it
    dom_slice = arr[yb_max + 2 : max(yb_max + 3, h - 12), xb_min : xb_max + 1]
    dy_hits = np.where(np.min(dom_slice, axis=2) < 180)[0]
    dom_y_end = (yb_max + 2 + int(dy_hits.max()) + 20) if len(dy_hits) > 0 else (h - 8)
    if xb_max + 4 < w:
        arr[:, xb_max + 4 :] = 255
    arr[:8, :] = 255
    if dom_y_end < h:
        arr[dom_y_end:, :] = 255

    out_png.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(arr).crop((x0, 0, w, h)).save(out_png, format="PNG")
    return out_png


def render_clean_tree_svg(
    tree_path: Path,
    tax,
    out_svg: Path,
    panel_w_pt: float = 660.0,
    panel_h_pt: float = 680.0,
    leaf_fontsize_pt: float = 2.95,
    highlight_substrings: Tuple[str, ...] = ("Arabidopsis",),
) -> int:
    t = _load_gene_tree_robust(str(tree_path))
    midpoint_root_safe(t)
    t.ladderize()
    leaves = t.get_leaves()
    n_lf = max(1, len(leaves))
    leaf_cat = {lf.name: classify_gene_leaf(lf.name, tax) for lf in leaves}
    labels = build_disambiguated_leaf_labels(leaves)

    # Adapt leaf font size cleanly when tip count is smaller (e.g. 122 tips in AT4G12440)
    eff_fs = min(3.35, max(leaf_fontsize_pt, (panel_h_pt / n_lf) * 0.66))

    fig = plt.figure(figsize=(panel_w_pt / 72.0, panel_h_pt / 72.0))
    ax = fig.add_axes([0.012, 0.010, 0.976, 0.980])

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

    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.78, capstyle="round", zorder=4))

    box_w = max_x * 0.96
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
            fontsize=eff_fs,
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
            fontsize=6.6,
            handlelength=1.15,
            handleheight=0.75,
            labelspacing=0.48,
            borderpad=0.38,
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
    from fontTools import subset
    from fontTools.ttLib import TTFont

    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()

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

    font_css_re = re.compile(r"font-family\s*:\s*[^;]+")
    for el in root.iter():
        if not isinstance(el.tag, str):
            continue
        if "font-family" in el.attrib:
            el.set("font-family", "Arial Narrow")
        st = el.get("style")
        if st and "font" in st:
            st_new = font_css_re.sub("font-family:'Arial Narrow'", st)
            st_new = re.sub(
                r"(font\s*:\s*(?:(?:italic|oblique|normal|bold|[0-9]{3})\s+)*[0-9.]+(?:px|pt)(?:/[0-9.]+(?:px|pt)?)?\s+)[^;]+",
                r"\1'Arial Narrow'",
                st_new,
            )
            el.set("style", st_new)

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


def write_updated_caption(au: Dict[str, str], n_tips: int, caption_path: Path) -> None:
    d_lnl = float(au["delta_lnL"])
    p_au = au["p_AU_H0_Vertical"]
    sites = au["AlignmentSites"]
    age_ma = au["AcquisitionNodeAge_Ma"]
    donor = au["DonorLineage"].replace("_", " ")
    sampling = au["TaxonSampling"].replace("_", " ")
    fig_num = "Figure_S19".replace("Figure_", "Figure ")

    lines = [
        f"# {fig_num}. Multi-kingdom rooted phylogeny, domain architecture, and *Arabidopsis thaliana* mutant phenotype of *APRT2* / *APT2* (`AT1G80050`)",
        "",
        f"**A.** Rooted rectangular maximum-likelihood (`IQ-TREE` v2.4.0, `LG+G4`) phylogeny of adenine phosphoribosyltransferase 2 (legacy label APRT2) (*APRT2* / *APT2*, `AT1G80050`; `{n_tips}` homolog tips across `{sites}` trimmed amino acid sites; taxonomic sampling: `{sampling}`), computed on the finalized 123-genome Archaeplastida cohort (`13/13` functionally validated *A. thaliana* loci retained). Background shading and branch colors indicate major taxonomic lineages, and the focal *A. thaliana* query protein is highlighted in bold red within the plant recipient clade (inferred donor lineage: {donor}; acquisition node age: `~{age_ma} Ma`). In 10,000-replicate `RELL` approximately unbiased (`AU`) topology constraint testing (`Table S10` and `Table S12`), the unconstrained HGT topology ($H_1$) significantly rejected hierarchical vertical Tree-of-Life monophyly ($H_0$) with $\\Delta\\ln L = {d_lnl:,.2f}$ and $p\\text{{-AU}}(H_0) = {p_au}$.",
        "",
        f"**B.** Phenotypic characterization of homozygous T-DNA insertion mutant alleles (`MT-5681` and `MT-8021`; see `Table S10` locus reconciliation for `N670501` / `SALK_031447C` and `N662062` / `SALK_034065C`) compared with wild-type (`WT`) *A. thaliana* (`10 cm` scale bar), with the phosphoribosyltransferase (`Pribosyltran`) domain architecture and T-DNA insertion sites (red arrows) shown beneath the photographs.",
        "",
    ]
    txt = "\n".join(lines)
    m = FORBIDDEN_PUBLIC_RE.search(txt)
    if m:
        raise ValueError(f"Forbidden token '{m.group(0)}' detected in generated caption {caption_path}")
    caption_path.parent.mkdir(parents=True, exist_ok=True)
    caption_path.write_text(txt, encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description="0-Token Raw-Data -> 4-Layer SVG Builder for Figure_S19")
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
    verify_clean_cohort_locus(ddir, "AT1G80050")
    au_map = load_au_summary(args.au_tsv, eff_data_dir)
    au = au_map["AT1G80050"]
    tp = resolve_tree_file("APRT2_AT1G80050__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001320554.1@@3702.rooted.nwk", eff_data_dir)

    work_tmp_parent = os.environ.get("TMPDIR") or str(SLOT_DIR / "outputs" / ".tmp_stage")
    Path(work_tmp_parent).mkdir(parents=True, exist_ok=True)

    pfx = "figure_s19"
    bid = "badge_figure_s19"
    header_specs = {
        bid: [
            ("APRT2", True, True),
            (" / ", True, False),
            ("APT2", True, True),
            (" (AT1G80050)", False, False),
        ]
    }

    with tempfile.TemporaryDirectory(prefix="figure_s19_raw_", dir=work_tmp_parent) as tmp:
        tdir = Path(tmp)
        tsvg = tdir / "tree_figure_s19.svg"
        n_tips = render_clean_tree_svg(
            tree_path=tp,
            tax=tax,
            out_svg=tsvg,
            panel_w_pt=660.0,
            panel_h_pt=680.0,
            leaf_fontsize_pt=2.95,
            highlight_substrings=("Arabidopsis",),
        )
        plate_png = extract_clean_right_plate(args.wetlab_source, 69, 0.625, tdir / "plate_figure_s19.png")
        panels = [
            {
                "type": "svg",
                "path": tsvg,
                "x": 12,
                "y": 28,
                "w": 660,
                "h": 680,
                "prefix": pfx,
                "label": "A",
                "label_x": 12,
                "label_y": 21,
                "label_size": 15.0,
            },
            {
                "type": "badge",
                "id": bid,
                "x": 32,
                "y": 21,
                "text": "APRT2 / APT2 (AT1G80050)",
                "font_family": "Arial Narrow",
                "fontsize": 11.2,
                "bold": False,
                "fg": "#0f172a",
            },
            {
                "type": "image",
                "id": "plate_figure_s19",
                "path": plate_png,
                "x": 688,
                "y": 56,
                "w": 420,
                "h": 622,
                "label": "B",
                "label_x": 684,
                "label_y": 21,
                "label_size": 15.0,
            },
        ] + [{'type': 'rect_mask', 'id': 'mask_s19_protein_len', 'x': 839.9, 'y': 598.58, 'w': 80.26, 'h': 11.7, 'fill': '#ffffff', 'top_layer': True}, {'type': 'badge', 'id': 'typo_patch_s19_protein_len', 'x': 841.0, 'y': 607.6, 'text': 'protein length (aa)', 'font_family': 'Arial Narrow', 'fontsize': 8.4, 'bold': False, 'fg': '#0f172a'}]

        out_svg_p = Path(args.out_svg)
        compose_svg_panels(canvas_w=1120.0, canvas_h=720.0, panels=panels, out_svg=out_svg_p)
        enforce_arial_narrow_and_italic_headers(out_svg_p, header_specs)

    cap_p = Path(args.caption_out) if args.caption_out else (SLOT_DIR / "outputs" / "Figure_S19_caption_updated.md")
    write_updated_caption(au, n_tips, cap_p)
    print("[plot_data OK] Figure_S19 raw layered SVG ->", args.out_svg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
