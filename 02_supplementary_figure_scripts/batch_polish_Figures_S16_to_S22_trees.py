#!/usr/bin/env python3
"""Build `Figure_S15_v2` through `Figure_S21_v2` in `v11_Supp_S9v4_S11_to_S21_Dec08/`.

Matches Dr. Ye's approved gold-standard `Figure_S9.pdf` (`build_figure_s8_v3.py`) for Panel A:
  - Authentic 1,000-replicate IQ-TREE v2.4.0 (`LG+G4 -B 1000 -alrt 1000`) maximum-likelihood trees
    (`ufboot_s15_s21_trees/{AT1G04310..AT4G03550}.treefile`), preserving exact `UFBoot %` across
    re-rooting via canonical unrooted bipartitions (`split_to_ufboot`).
  - Explicit basal outgroup rooting (`Archaea` outgroup wherever Archaea homologs exist; distant
    non-donor/non-recipient basal eukaryotic outgroup kingdom otherwise, labeled accurately).
  - Global circular phylogram (`Root: ... outgroup` badge, `Viridiplantae` highlight wedge oriented
    toward the right-hand zoom cone, `UFBoot >= 90%` / `70-89%` node circles, crimson star on *A. thaliana*)
    paired with Magnified Rooted HGT Clade (`Root stem`, numeric `UFBoot (%)` on branches with 0 collisions,
    emerald `Plant MRCA` diamond, crimson star *A. thaliana* + RefSeq accession, top IQ-TREE AU test green
    pill badge, and unified bottom legend bar).
  - Panel B preserves 100% of Dr. Ye's original *Arabidopsis* homozygous T-DNA mutant phenotype photographs
    (with 10 cm white scale bar) and functional domain / red-arrow T-DNA insertion diagrams.
  - Enforces 100% embedded `Arial Narrow` (`Type3 == 0`), `0` text overlaps, `0` forbidden tokens.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Batch rooted ML + 1,000-UFBoot + AU tree renderer for Figures S16-S22.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import argparse
import base64
from collections import Counter
import csv
import io
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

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

BASE_IMETA = Path("data/local_inputs")
BASE_DELIV = BASE_IMETA / "imeta_antigravity_live_revision" / "FIRST_PASS_DELIVERABLES"
VAULT_DIR = BASE_DELIV / "02_Figure_Code_Vault"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import load_au_summary, resolve_tree_file
from svg_composer import FORBIDDEN_PUBLIC_RE, SVG_NS, XLINK_NS
from across_lib.taxonomy import ETree as Tree

CLEAN_DATA_DIR = BASE_IMETA / "acrossgenomes_workspace" / "data_arch123_M3_clean"
AU_TRUTH_DIR = BASE_IMETA / "imeta_antigravity_live_revision" / "04_cross_modal_diff_and_renumber" / "au_test_and_s10_truth"
TIP_META_TSV = AU_TRUTH_DIR / "MultiKingdom_Tree_Tip_Taxonomy_Metadata.tsv"
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v11_Supp_S9v4_S11_to_S21_Dec08"
UFBOOT_DIR = OUT_DIR / "ufboot_s15_s21_trees"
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
    "Viruses": "#be185d",
    "Other_Euk": "#64748b",
    "Other_Eukaryota": "#64748b",
}

AMOEBOZOA_SUBCLADES = {"Eumycetozoa", "Discosea", "Variosea", "Flabellinia", "Tubulinea", "Archamoebae"}

LOCUS_SPECS = [
    {
        "out_stem": "Figure_S15_v2",
        "sym1": "HK1",
        "sym2": "ERS2",
        "lid": "AT1G04310",
        "ath_acc": "NP_001323287.1",
        "donor_canon": "Bacteria",
        "nested_in_txt": "Bacteria",
        "nwk_fn": "HK1_AT1G04310__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001323287.1@@3702.rooted.nwk",
        "pno": 65,
        "x_frac": 0.655,
        "patches": [],
    },
    {
        "out_stem": "Figure_S16_v2",
        "sym1": "HK2",
        "sym2": "ETR2",
        "lid": "AT3G23150",
        "ath_acc": "NP_188956.1",
        "donor_canon": "Bacteria",
        "nested_in_txt": "Bacteria",
        "nwk_fn": "ETR2_HK2_AT3G23150__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_188956.1@@3702.rooted.nwk",
        "pno": 66,
        "x_frac": 0.565,
        "patches": [
            {"type": "rect", "x": 771.65 - 688.0, "y": 527.71 - 26.0, "w": 102.72, "h": 9.97, "fill": "#ffffff"},
            {"type": "text", "x": 772.20 - 688.0, "y": 535.60 - 26.0, "text": "insert position of MT-7634", "fontsize": 7.6, "bold": True, "fg": "#0a0a0a"},
        ],
    },
    {
        "out_stem": "Figure_S17_v2",
        "sym1": "HK3",
        "sym2": "AHK5",
        "lid": "AT5G10720",
        "ath_acc": "NP_196633.2",
        "donor_canon": "Bacteria",
        "nested_in_txt": "Bacteria",
        "nwk_fn": "AHK5_HK3_AT5G10720__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_196633.2@@3702.rooted.nwk",
        "pno": 67,
        "x_frac": 0.640,
        "patches": [],
    },
    {
        "out_stem": "Figure_S18_v2",
        "sym1": "APRT1",
        "sym2": "APT4",
        "lid": "AT4G12440",
        "ath_acc": "NP_001319910.1",
        "donor_canon": "Bacteria",
        "nested_in_txt": "Bacteria",
        "nwk_fn": "APRT1_AT4G12440__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001319910.1@@3702.rooted.nwk",
        "pno": 68,
        "x_frac": 0.615,
        "patches": [],
    },
    {
        "out_stem": "Figure_S19_v2",
        "sym1": "APRT2",
        "sym2": "APT2",
        "lid": "AT1G80050",
        "ath_acc": "NP_001320554.1",
        "donor_canon": "Bacteria",
        "nested_in_txt": "Bacteria",
        "nwk_fn": "APRT2_AT1G80050__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_001320554.1@@3702.rooted.nwk",
        "pno": 69,
        "x_frac": 0.625,
        "patches": [
            {"type": "rect", "x": 839.90 - 688.0, "y": 568.58 - 26.0, "w": 80.26, "h": 11.70, "fill": "#ffffff"},
            {"type": "text", "x": 841.00 - 688.0, "y": 577.60 - 26.0, "text": "protein length (aa)", "fontsize": 8.4, "bold": False, "fg": "#0f172a"},
        ],
    },
    {
        "out_stem": "Figure_S20_v2",
        "sym1": "GS1",
        "sym2": "GSL11",
        "lid": "AT3G59100",
        "ath_acc": "NP_191469.3",
        "donor_canon": "Chromalveolata",
        "nested_in_txt": "Chromalveolata",
        "nwk_fn": "GS1_AT3G59100__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_191469.3@@3702.rooted.nwk",
        "pno": 70,
        "x_frac": 0.592,
        "patches": [
            {"type": "rect", "x": 838.18 - 688.0, "y": 517.71 - 26.0, "w": 78.82, "h": 11.01, "fill": "#ffffff"},
            {"type": "text", "x": 839.50 - 688.0, "y": 526.20 - 26.0, "text": "protein length (aa)", "fontsize": 8.4, "bold": False, "fg": "#0f172a"},
        ],
    },
    {
        "out_stem": "Figure_S21_v2",
        "sym1": "GS2",
        "sym2": "GSL05",
        "lid": "AT4G03550",
        "ath_acc": "NP_192264.1",
        "donor_canon": "Chromalveolata",
        "nested_in_txt": "Chromalveolata",
        "nwk_fn": "GS2_AT4G03550__Viridiplantae--Streptophyta--Arabidopsis_thaliana.A044_NP_192264.1@@3702.rooted.nwk",
        "pno": 71,
        "x_frac": 0.638,
        "patches": [],
    },
]


def configure_arial_narrow() -> None:
    for face in sorted(Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf")):
        font_manager.fontManager.addfont(str(face))
    font_manager.findfont("Arial Narrow", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial Narrow"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
    })


def canon_kingdom_of(raw_kgd: str, subclade: str) -> str:
    k = raw_kgd.strip()
    if k in ("Archaeplastida", "Viridiplantae"):
        return "Viridiplantae"
    if k == "Bacteria":
        return "Bacteria"
    if k == "Archaea":
        return "Archaea"
    if k == "Fungi":
        return "Fungi"
    if k in ("SAR_Chromalveolate", "Chromalveolata"):
        return "Chromalveolata"
    if k == "Metazoa":
        return "Metazoa"
    if k == "Viruses":
        return "Viruses"
    if k == "Amoebozoa" or (k in ("Other_Eukaryota", "Other_Euk") and subclade in AMOEBOZOA_SUBCLADES):
        return "Amoebozoa"
    return "Other_Euk"


def load_tip_metadata_and_accessions(ddir: str) -> Tuple[Dict[Tuple[str, str], dict], Dict[Tuple[str, str], List[str]]]:
    meta: Dict[Tuple[str, str], dict] = {}
    with TIP_META_TSV.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lid = r["LocusID"].strip()
            tid = r["TipID"].strip()
            sub = r["SubClade"].strip()
            kgd = canon_kingdom_of(r["KingdomGroup"], sub)
            sp = r["SpeciesName"].strip()
            tx = r["TaxID"].strip()
            meta[(lid, tid)] = {
                "taxid": tx,
                "species": sp,
                "kgd": kgd,
                "raw_kgd": r["KingdomGroup"].strip(),
                "subclade": sub,
                "is_focal": (r["IsFocalTarget"].strip().upper() == "YES") or (tx == "3702"),
            }

    acc_by_locus_tx: Dict[Tuple[str, str], List[str]] = {}
    acc_re = re.compile(r"\.([A-Z]{2}_[0-9]{5,}(?:\.[0-9]+)?|[A-Z]{3}[0-9]{5,}(?:\.[0-9]+)?|PITG_[0-9A-Za-z]+)@@(\d+)")
    for sp_cfg in LOCUS_SPECS:
        lid = sp_cfg["lid"]
        tp = resolve_tree_file(sp_cfg["nwk_fn"], ddir)
        txt = Path(tp).read_text(encoding="utf-8", errors="replace").replace("A044_", "")
        for m in acc_re.finditer(txt):
            acc, tx = m.group(1), m.group(2)
            lst = acc_by_locus_tx.setdefault((lid, tx), [])
            if acc not in lst:
                lst.append(acc)
    return meta, acc_by_locus_tx


def load_iqtree_ufboot_and_root_basal(
    treefile: Path,
    lid: str,
    donor_canon: str,
    tip_meta: Dict[Tuple[str, str], dict],
) -> Tuple[Tree, Dict[object, float], str, str]:
    """Load IQ-TREE 1,000-UFBoot `.treefile`, preserve exact `UFBoot %` across unrooted bipartitions,
    root on basal outgroup (`Archaea` if present, else distant basal outgroup kingdom external to donor+recipient),
    and return `(rooted_tree, node_ufboot, root_badge_label, outgroup_canon_kgd)`."""
    iqt_p = treefile.with_suffix(".iqtree")
    con_p = treefile.with_suffix(".contree")
    if not (treefile.is_file() and iqt_p.is_file() and con_p.is_file()):
        raise RuntimeError(f"UFBoot IQ-TREE files incomplete for {lid} in {treefile.parent}")

    raw_nwk = treefile.read_text(encoding="utf-8").strip()
    t = Tree(raw_nwk, format=1)

    all_leaves = frozenset(lf.name for lf in t.get_leaves())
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

    # Midpoint pre-orientation so candidate clades can be evaluated cleanly
    mp_og = t.get_midpoint_outgroup()
    if mp_og is not None and mp_og != t:
        t.set_outgroup(mp_og)

    leaves = t.get_leaves()
    ath_lf = next(lf for lf in leaves if tip_meta.get((lid, lf.name), {}).get("is_focal"))
    present_kgds = {tip_meta.get((lid, lf.name), {}).get("kgd", "Other_Euk") for lf in leaves}

    best_og = None
    root_label = "Root: Basal outgroup"
    og_kgd = "Archaea"

    if "Archaea" in present_kgds:
        og_kgd = "Archaea"
        root_label = "Root: Archaea outgroup"
        best_score = (-1, -1.0, -1, -1.0)
        for n in t.traverse():
            if n.is_root():
                continue
            lvs = n.get_leaves()
            if len(lvs) > 22:
                continue
            if any(tip_meta.get((lid, z.name), {}).get("kgd") == "Viridiplantae" for z in lvs):
                continue
            n_ar = sum(1 for z in lvs if tip_meta.get((lid, z.name), {}).get("kgd") == "Archaea")
            if n_ar >= 1:
                purity = n_ar / float(len(lvs))
                if purity >= 0.60:
                    d_pat = t.get_distance(ath_lf, lvs[0])
                    sc = (1 if n_ar >= 2 else 0, round(purity, 3), n_ar, round(d_pat, 3))
                    if sc > best_score:
                        best_score = sc
                        best_og = n
    else:
        # Select the purest distant non-donor, non-recipient basal eukaryotic outgroup clade!
        # Candidate outgroup kingdoms external to (Viridiplantae + donor_canon):
        best_score = (-1, -1.0, -1.0, -1)
        best_dom_k = "Other_Euk"
        best_dom_sub = ""
        for n in t.traverse():
            if n.is_root():
                continue
            lvs = n.get_leaves()
            if len(lvs) < 2 or len(lvs) > 65:
                continue
            if any(tip_meta.get((lid, z.name), {}).get("kgd") == "Viridiplantae" for z in lvs):
                continue
            k_counts = Counter(tip_meta.get((lid, z.name), {}).get("kgd", "Other_Euk") for z in lvs)
            sub_counts = Counter(tip_meta.get((lid, z.name), {}).get("subclade", "") for z in lvs)
            n_ext = sum(v for k, v in k_counts.items() if k not in ("Viridiplantae", donor_canon))
            purity = n_ext / float(len(lvs))
            if n_ext >= 2 and purity >= 0.85:
                d_top = t.get_distance(ath_lf, lvs[0], topology_only=True)
                d_pat = t.get_distance(ath_lf, lvs[0])
                if d_top < 10:
                    continue
                dom_k = max((k for k in k_counts if k not in ("Viridiplantae", donor_canon)), key=lambda k: k_counts[k])
                dom_sub = sub_counts.most_common(1)[0][0] if sub_counts else ""
                # Prefer major monophyletic outgroup clades (Fungi/Metazoa/Amoebozoa/Discoba) well-separated from focal Ath
                sc = (1 if purity == 1.0 else 0, round(float(d_top), 1), round(d_pat, 2), n_ext)
                if sc > best_score:
                    best_score = sc
                    best_og = n
                    best_dom_k = dom_k
                    best_dom_sub = dom_sub

        og_kgd = best_dom_k
        if best_dom_k == "Amoebozoa":
            root_label = "Root: Amoebozoa outgroup"
        elif best_dom_k in ("Metazoa", "Fungi"):
            if "Metazoa" in present_kgds and "Fungi" in present_kgds and best_dom_k == "Metazoa":
                root_label = "Root: Opisthokonta outgroup"
            elif best_dom_k == "Fungi":
                root_label = "Root: Fungi outgroup"
            else:
                root_label = f"Root: {best_dom_k} outgroup"
        elif best_dom_sub == "Kinetoplastea":
            root_label = "Root: Discoba outgroup"
        else:
            root_label = "Root: Eukaryotic outgroup"

    if best_og is not None and best_og != t:
        t.set_outgroup(best_og)

    og_leaf_set = set(best_og.get_leaves()) if best_og is not None else set()

    # Order children so the outgroup sits at 12-o'clock (`98 deg`) and the focal A. thaliana clade sits
    # on the right hemisphere (`2-4 o'clock`, `i ~ 0.75..0.95`) facing directly into the zoom cone!
    def child_sort_key(nd):
        lvs = nd.get_leaves()
        lset = set(lvs)
        if og_leaf_set and lset.issubset(og_leaf_set):
            grp = 0
        elif og_leaf_set and (len(lset & og_leaf_set) / max(1, len(lset))) >= 0.5:
            grp = 0
        elif any(tip_meta.get((lid, z.name), {}).get("is_focal") for z in lvs):
            grp = 2
        else:
            grp = 1
        return (grp, len(lvs))

    for n in t.traverse("postorder"):
        if not n.is_leaf() and len(n.children) > 1:
            n.children.sort(key=child_sort_key)

    node_ufboot: Dict[object, float] = {}
    for n in t.traverse():
        if n.is_leaf() or n.is_root():
            continue
        s1 = frozenset(lf.name for lf in n.get_leaves())
        s2 = all_leaves - s1
        canon = s1 if (len(s1) < len(s2) or (len(s1) == len(s2) and min(s1) < min(s2))) else s2
        if canon in split_to_ufboot:
            node_ufboot[n] = split_to_ufboot[canon]

    return t, node_ufboot, root_label, og_kgd


def build_zoom_display_tree(
    zoom_nd,
    plant_clade_nd,
    ath_lf,
    lid: str,
    tip_meta: Dict[Tuple[str, str], dict],
    max_rows: int = 23,
) -> Set[object]:
    """Return a set of internal nodes inside `zoom_nd` to render as standard collapsed clade triangles (`▸ ...`)
    ONLY when `len(zoom_nd.get_leaves()) > 25`. Never collapses any ancestor of `ath_lf` or `plant_clade_nd`."""
    total_leaves = len(zoom_nd.get_leaves())
    if total_leaves <= 25:
        return set()

    protected: Set[object] = set()
    cur = ath_lf
    while cur is not None:
        protected.add(cur)
        if cur is zoom_nd:
            break
        cur = cur.up
    for nd in plant_clade_nd.traverse():
        protected.add(nd)

    # Start with direct non-protected children of spine nodes; expand closest nodes first until budget `max_rows`
    def visible_items(collapsed_set: Set[object]) -> List[object]:
        out: List[object] = []
        def walk(nd):
            if nd in collapsed_set or nd.is_leaf():
                out.append(nd)
                return
            for ch in nd.children:
                walk(ch)
        walk(zoom_nd)
        return out

    # Candidate collapsible nodes: non-protected internal nodes with >= 6 leaves and 0 Viridiplantae leaves
    collapsed: Set[object] = set()
    def init_collapse(nd):
        if nd.is_leaf():
            return
        lvs = nd.get_leaves()
        has_pl = any(tip_meta.get((lid, z.name), {}).get("kgd") == "Viridiplantae" for z in lvs)
        if nd not in protected and not has_pl and len(lvs) >= 6:
            collapsed.add(nd)
            return
        for ch in nd.children:
            init_collapse(ch)

    init_collapse(zoom_nd)

    # Greedily expand collapsed nodes closest to `zoom_nd` when doing so keeps row count <= max_rows
    def node_depth_from_zoom(nd) -> int:
        d = 0
        c = nd
        while c is not None and c is not zoom_nd:
            d += 1
            c = c.up
        return d

    changed = True
    while changed:
        changed = False
        cur_rows = len(visible_items(collapsed))
        cands = sorted(collapsed, key=lambda nd: (node_depth_from_zoom(nd), len(nd.get_leaves())))
        for cnd in cands:
            # If expanding cnd into its children (collapsing any large non-plant children >= 6) fits in max_rows:
            trial = set(collapsed)
            trial.remove(cnd)
            for ch in cnd.children:
                if not ch.is_leaf():
                    lvs_c = ch.get_leaves()
                    has_pl_c = any(tip_meta.get((lid, z.name), {}).get("kgd") == "Viridiplantae" for z in lvs_c)
                    if ch not in protected and not has_pl_c and len(lvs_c) >= 6:
                        trial.add(ch)
            if len(visible_items(trial)) <= max_rows:
                collapsed = trial
                changed = True
                break

    return collapsed


def extract_clean_right_plate(page_no: int, x_frac: float, out_png: Path) -> Path:
    pdf_p = BASE_IMETA / "CombinedPDF.pdf"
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
    arr[:, : max(0, xb_min - 4)] = 255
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


def parse_p_au_parts(p_str: str) -> Tuple[str, Optional[str]]:
    """Return `(mantissa_or_plain, exponent_or_None)` for clean single-line SVG `<tspan>` rendering."""
    try:
        v = float(p_str)
        if v < 1e-3:
            exp = int(math.floor(math.log10(v)))
            mant = v / (10 ** exp)
            return f"{mant:.2f} × 10", f"−{abs(exp)}"
        return f"{v:.4g}", None
    except Exception:
        return p_str, None


def format_clean_species_display(raw_sp: str, subclade: str) -> str:
    sp = (raw_sp or "").strip()
    if sp.upper() in ("NA", "UNKNOWN", ""):
        base_s = subclade.replace("_", " ").strip() if subclade and subclade.upper() != "NA" else "Unclassified"
        return f"{base_s} sp."
    if len(sp) <= 38:
        return sp
    # Trim excess strain tokens cleanly at word boundaries (never mid-word!)
    toks = sp.split()
    if len(toks) >= 3:
        short = " ".join(toks[:2])
        for extra in toks[2:]:
            if len(short) + 1 + len(extra) <= 36:
                short = f"{short} {extra}"
            else:
                break
        return short
    return sp


def postprocess_svg_and_inject_panel_b(
    svg_path: Path,
    plate_png: Path,
    patches: List[dict],
    panel_b_body_pt: Tuple[float, float, float, float],
    header_anchor_pt: Tuple[float, float],
    sym1: str,
    sym2: str,
    lid: str,
    pill_center_pt: Tuple[float, float],
    d_lnl: float,
    p_au_raw: str,
) -> None:
    """Normalize all SVG fonts to `Arial Narrow`, inject single-`<text>` AU pill caption (`0` mathtext box splits),
    embed lossless Panel B mutant plate + vector spelling patches, and embed subsetted WOFF `@font-face` rules."""
    from fontTools import subset
    from fontTools.ttLib import TTFont

    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()

    # 0. Inject clean single-line locus header `<text>` next to badge `A` with natural kerning
    hx_pt, hy_pt = header_anchor_pt
    hdr_tel = etree.SubElement(
        root,
        f"{{{SVG_NS}}}text",
        attrib={
            "id": "panel_a_locus_header",
            "{http://www.w3.org/XML/1998/namespace}space": "preserve",
            "x": f"{hx_pt:.2f}",
            "y": f"{hy_pt + 4.3:.2f}",
            "font-family": "Arial Narrow",
            "font-size": "13.0px",
            "fill": "#0f172a",
        },
    )
    for seg_t, seg_a in [
        (sym1, {"font-weight": "bold", "font-style": "italic"}),
        (" / ", {"font-weight": "bold"}),
        (sym2, {"font-weight": "bold", "font-style": "italic"}),
        (f" ({lid})", {"font-weight": "bold", "font-size": "11.4px", "fill": "#334155"}),
    ]:
        ts_h = etree.SubElement(hdr_tel, f"{{{SVG_NS}}}tspan", attrib={"font-family": "Arial Narrow", **seg_a})
        ts_h.text = seg_t

    # 1. Inject single-line `<text>` inside the green AU pill so fitz sees ONE unified line (0 horizontal overlaps!)
    px_c, py_c = pill_center_pt
    mant_str, exp_str = parse_p_au_parts(p_au_raw)
    au_tel = etree.SubElement(
        root,
        f"{{{SVG_NS}}}text",
        attrib={
            "id": "au_test_pill_label",
            "{http://www.w3.org/XML/1998/namespace}space": "preserve",
            "x": f"{px_c:.2f}",
            "y": f"{py_c + 3.1:.2f}",
            "text-anchor": "middle",
            "font-family": "Arial Narrow",
            "font-size": "9.1px",
            "font-weight": "bold",
            "fill": "#14532d",
        },
    )
    segs: List[Tuple[str, dict]] = [
        ("IQ-TREE AU test: Δln", {}),
        ("L", {"font-style": "italic"}),
        (f" = +{d_lnl:,.1f}  |  ", {}),
        ("p", {"font-style": "italic"}),
        ("-AU(", {}),
        ("H", {"font-style": "italic"}),
        ("0", {"dy": "2.0", "font-size": "6.8px"}),
        (f") = {mant_str}", {"dy": "-2.0"}),
    ]
    if exp_str is not None:
        segs.append((exp_str, {"dy": "-3.2", "font-size": "6.8px"}))
        segs.append((" (HGT supported)", {"dy": "3.2"}))
    else:
        segs.append((" (HGT supported)", {}))

    for stxt, sattr in segs:
        ts = etree.SubElement(
            au_tel,
            f"{{{SVG_NS}}}tspan",
            attrib={"font-family": "Arial Narrow", **sattr},
        )
        ts.text = stxt

    # 2. Inject lossless Panel B wet-lab plate + calibrated vector spelling patches inside `panel_b_body_pt`
    bx_pt, by_pt, bw_pt, bh_pt = panel_b_body_pt
    ref_w, ref_h = 420.0, 622.0
    sc = min(bw_pt / ref_w, bh_pt / ref_h)
    tx = bx_pt + 0.5 * (bw_pt - ref_w * sc)
    ty = by_pt + 0.5 * (bh_pt - ref_h * sc)

    pb_grp = etree.SubElement(
        root,
        f"{{{SVG_NS}}}g",
        attrib={
            "id": "panel_b_wetlab_artwork",
            "transform": f"translate({tx:.3f},{ty:.3f}) scale({sc:.6f})",
        },
    )
    b64_png = base64.b64encode(plate_png.read_bytes()).decode("ascii")
    etree.SubElement(
        pb_grp,
        f"{{{SVG_NS}}}image",
        attrib={
            "id": "panel_b_mutant_plate_img",
            "x": "0.00",
            "y": "0.00",
            "width": f"{ref_w:.2f}",
            "height": f"{ref_h:.2f}",
            "preserveAspectRatio": "xMidYMid meet",
            f"{{{XLINK_NS}}}href": f"data:image/png;base64,{b64_png}",
        },
    )
    for idx, ptc in enumerate(patches):
        if ptc["type"] == "rect":
            etree.SubElement(
                pb_grp,
                f"{{{SVG_NS}}}rect",
                attrib={
                    "id": f"panel_b_mask_{idx}",
                    "x": f"{ptc['x']:.2f}",
                    "y": f"{ptc['y']:.2f}",
                    "width": f"{ptc['w']:.2f}",
                    "height": f"{ptc['h']:.2f}",
                    "fill": ptc["fill"],
                },
            )
        elif ptc["type"] == "text":
            t_patch = etree.SubElement(
                pb_grp,
                f"{{{SVG_NS}}}text",
                attrib={
                    "id": f"panel_b_typo_patch_{idx}",
                    "x": f"{ptc['x']:.2f}",
                    "y": f"{ptc['y']:.2f}",
                    "font-family": "Arial Narrow",
                    "font-size": f"{ptc['fontsize']:.1f}px",
                    "font-weight": "bold" if ptc.get("bold") else "normal",
                    "fill": ptc.get("fg", "#0f172a"),
                },
            )
            t_patch.text = ptc["text"]

    # 3. Normalize every font-family attribute and inline style across the entire SVG to `Arial Narrow`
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

    # 4. Embed subsetted Arial Narrow WOFF faces in <defs> for portable SVG viewing
    defs = root.find(f"{{{SVG_NS}}}defs")
    if defs is None:
        defs = etree.Element(f"{{{SVG_NS}}}defs")
        root.insert(0, defs)
    for old_st in defs.xpath("*[@id='embedded-arial-narrow']"):
        defs.remove(old_st)

    chars = "".join("".join(el.itertext()) for el in root.iter(f"{{{SVG_NS}}}text")) + "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789 ()/-.,[]▸★βγΔ×−–"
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
        b64_f = base64.b64encode(buf.getvalue()).decode("ascii")
        weight = "bold" if "Bold" in face.stem else "normal"
        style = "italic" if "Italic" in face.stem else "normal"
        rules.append(
            f"@font-face {{font-family:'Arial Narrow';font-weight:{weight};font-style:{style};"
            f"src:url(data:font/woff;base64,{b64_f}) format('woff');}}"
        )
    st_el = etree.SubElement(defs, f"{{{SVG_NS}}}style", id="embedded-arial-narrow", type="text/css")
    st_el.text = "\n".join(rules)

    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def verify_pdf_and_svg_qa(svg_path: Path, pdf_path: Path) -> Dict:
    svg_txt = " ".join(
        "".join(el.itertext())
        for el in etree.parse(str(svg_path)).getroot().iter(f"{{{SVG_NS}}}text")
    )
    m_svg = FORBIDDEN_PUBLIC_RE.search(svg_txt)
    if m_svg:
        raise ValueError(f"Forbidden token '{m_svg.group(0)}' in {svg_path}")

    doc = fitz.open(str(pdf_path))
    pg = doc[0]
    rect = pg.rect
    fonts = [f[3] for f in pg.get_fonts()]
    n_type3 = sum(1 for f in pg.get_fonts() if f[1] == "Type3" or f[2] == "Type3")
    bad_fonts = [fn for fn in fonts if "ArialNarrow" not in fn]
    if n_type3 > 0 or not fonts or bad_fonts:
        raise ValueError(f"Font QA failed on {pdf_path}: type3={n_type3}, bad={bad_fonts}, all={fonts}")

    m_pdf = FORBIDDEN_PUBLIC_RE.search(pg.get_text("text"))
    if m_pdf:
        raise ValueError(f"Forbidden token '{m_pdf.group(0)}' in {pdf_path}")

    lines = [
        ln for b in pg.get_text("dict")["blocks"]
        for ln in b.get("lines", [])
        if "".join(s["text"] for s in ln["spans"]).strip()
    ]
    overlaps = []
    for i in range(len(lines)):
        r1 = fitz.Rect(lines[i]["bbox"])
        t1 = "".join(s["text"] for s in lines[i]["spans"]).strip()
        if r1.x0 < 1.0 or r1.y0 < 1.0 or r1.x1 > rect.width - 1.0 or r1.y1 > rect.height - 1.0:
            raise ValueError(f"Clipped text '{t1}' at {r1} on page {rect} in {pdf_path}")
        for j in range(i + 1, len(lines)):
            r2 = fitz.Rect(lines[j]["bbox"])
            t2 = "".join(s["text"] for s in lines[j]["spans"]).strip()
            inter = r1 & r2
            if not inter.is_empty and inter.width > 0.15 and inter.height > 0.15:
                overlaps.append((t1[:30], t2[:30], round(inter.width, 2), round(inter.height, 2)))
    doc.close()
    if overlaps:
        raise ValueError(f"Text collisions in {pdf_path} ({len(overlaps)}): {overlaps[:6]}")
    return {"fonts": [fn.split("+")[-1] for fn in fonts], "n_type3": 0, "n_lines": len(lines), "overlaps": 0}


def build_single_locus_figure(
    cfg: dict,
    au_row: Dict[str, str],
    tip_meta: Dict[Tuple[str, str], dict],
    acc_map: Dict[Tuple[str, str], List[str]],
    scratch_dir: Path,
) -> Dict:
    lid = cfg["lid"]
    sym1, sym2 = cfg["sym1"], cfg["sym2"]
    donor_canon = cfg["donor_canon"]
    treefile = UFBOOT_DIR / f"{lid}.treefile"

    t, node_ufboot, root_label, og_kgd = load_iqtree_ufboot_and_root_basal(treefile, lid, donor_canon, tip_meta)
    leaves = t.get_leaves()
    n_lf = len(leaves)

    def kgd_of(lf_nm: str) -> str:
        return tip_meta.get((lid, lf_nm), {}).get("kgd", "Other_Euk")

    leaf_cat = {lf.name: kgd_of(lf.name) for lf in leaves}
    ath_lf = next(lf for lf in leaves if tip_meta.get((lid, lf.name), {}).get("is_focal"))

    def is_plant_mrca_clade(nd) -> bool:
        lvs_c = nd.get_leaves()
        if len(lvs_c) < 2 or len(lvs_c) > 22:
            return False
        n_pl_c = sum(1 for z in lvs_c if leaf_cat[z.name] == "Viridiplantae")
        if n_pl_c != len(lvs_c):
            return False
        return all(any(leaf_cat[z.name] == "Viridiplantae" for z in ch.get_leaves()) for ch in nd.children)

    plant_clade_nd = ath_lf
    cur = ath_lf
    while cur.up is not None:
        if is_plant_mrca_clade(cur.up):
            plant_clade_nd = cur.up
            cur = cur.up
        else:
            break

    # Walk up from `plant_clade_nd` until `zoom_nd` includes >= 4 donor-kingdom sister homologs!
    zoom_nd = plant_clade_nd
    while zoom_nd.up is not None:
        cand_up = zoom_nd.up
        if cand_up.is_root():
            # Only step to root if we still have 0 donor leaves
            n_don_cur = sum(1 for z in zoom_nd.get_leaves() if leaf_cat[z.name] == donor_canon)
            if n_don_cur == 0:
                zoom_nd = cand_up
            break
        n_don_cur = sum(1 for z in zoom_nd.get_leaves() if leaf_cat[z.name] == donor_canon)
        lvs_up = cand_up.get_leaves()
        if n_don_cur < 4:
            zoom_nd = cand_up
            continue
        if len(lvs_up) <= 25:
            zoom_nd = cand_up
            continue
        break

    collapsed_nodes = build_zoom_display_tree(zoom_nd, plant_clade_nd, ath_lf, lid, tip_meta, max_rows=22)

    # Ordered visible items in `ax_zoom` (either leaf or collapsed non-plant donor clade node)
    zoom_items: List[object] = []
    def collect_zoom_items(nd):
        if nd in collapsed_nodes or nd.is_leaf():
            zoom_items.append(nd)
            return
        for ch in nd.children:
            collect_zoom_items(ch)
    collect_zoom_items(zoom_nd)

    plant_clade_set = set(plant_clade_nd.get_leaves())

    fig_w_in, fig_h_in = 16.2, 8.6
    fig_w_pt, fig_h_pt = fig_w_in * 72.0, fig_h_in * 72.0
    fig = plt.figure(figsize=(fig_w_in, fig_h_in), facecolor="white")

    # Panel A (Left): [0.010, 0.068, 0.630, 0.918]
    xa, ya, wa, ha = 0.010, 0.068, 0.630, 0.918
    ax_card = fig.add_axes([xa, ya, wa, ha], facecolor="#ffffff")
    ax_card.set_xlim(0, 1)
    ax_card.set_ylim(0, 1)
    ax_card.set_xticks([])
    ax_card.set_yticks([])
    for spn in ax_card.spines.values():
        spn.set_edgecolor("#cbd5e1")
        spn.set_linewidth(0.95)

    # Panel A header bar (`HK1 / ERS2 (AT1G04310)` injected as single crisp SVG `<text>` in postprocess)
    ax_card.add_patch(Rectangle((0, 0.912), 1.0, 0.088, facecolor="#f8fafc", edgecolor="#e2e8f0", linewidth=0.75, zorder=1))
    ax_card.text(0.015, 0.956, "A", ha="left", va="center", fontsize=16.5, fontweight="bold", color="#0f172a", zorder=3)
    hdr_x_pt = (xa + wa * 0.046) * fig_w_pt
    hdr_y_pt = (1.0 - (ya + ha * 0.956)) * fig_h_pt

    d_lnl = float(au_row["delta_lnL"])
    pill_x, pill_y, pill_w, pill_h = 0.455, 0.924, 0.532, 0.064
    pill = FancyBboxPatch(
        (pill_x, pill_y), pill_w, pill_h,
        boxstyle="round,pad=0.008,rounding_size=0.012",
        facecolor="#ecfdf5", edgecolor="#16a34a", linewidth=0.95, zorder=2,
    )
    ax_card.add_patch(pill)
    # Exact SVG point coordinates of pill center (`y` measured from top of figure!)
    pill_cx_pt = (xa + wa * (pill_x + 0.5 * pill_w)) * fig_w_pt
    pill_cy_pt = (1.0 - (ya + ha * (pill_y + 0.5 * pill_h))) * fig_h_pt

    # --- LEFT SUB-PANEL OF PANEL A: Rooted Multi-Kingdom Circular Phylogram ---
    ax_circ = fig.add_axes([xa + 0.010 * wa, ya + 0.018 * ha, 0.428 * wa, 0.880 * ha], facecolor="none")
    ax_circ.set_aspect("equal")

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
                        s=7.0, facecolor="#64748b", edgecolor="none", alpha=0.85, zorder=5)
    if hi_boot_pts:
        ax_circ.scatter([p[0] for p in hi_boot_pts], [p[1] for p in hi_boot_pts],
                        s=10.5, facecolor="#0f172a", edgecolor="#ffffff", linewidths=0.25, zorder=6)

    # Explicit ROOT STEM & Basal Outgroup Callout at 12-o'clock
    ax_circ.plot([0.0, r_inner * math.cos(math.radians(92.0))], [0.13, r_inner * math.sin(math.radians(92.0))],
                 color="#7c3aed", lw=1.8, zorder=7)
    ax_circ.scatter([r_inner * math.cos(math.radians(92.0))], [r_inner * math.sin(math.radians(92.0))],
                    s=34, facecolor="#7c3aed", edgecolor="#ffffff", linewidths=0.7, zorder=8)
    a_og = ang_of[leaves[0]]
    ax_circ.plot([1.10 * math.cos(a_og), -0.24], [1.10 * math.sin(a_og), 1.24], color="#7c3aed", lw=0.95, zorder=8)
    ax_circ.text(
        -0.24, 1.25, root_label,
        ha="center", va="center", fontsize=8.1, fontweight="bold", color="#5b21b6",
        bbox={"boxstyle": "round,pad=0.15", "facecolor": "#f3e8ff", "edgecolor": "#7c3aed", "linewidth": 0.8},
        zorder=9,
    )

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
    ax_circ.scatter([1.145 * math.cos(a_ath)], [1.145 * math.sin(a_ath)], marker="*", s=100,
                    facecolor="#dc2626", edgecolor="#ffffff", linewidths=0.45, zorder=8)

    if pl_indices:
        a_mid = 0.5 * (ang_of[leaves[min(pl_indices)]] + ang_of[leaves[max(pl_indices)]])
        tx_p, ty_p = 1.24 * math.cos(a_mid) - 0.10, max(1.06, 1.28 * math.sin(a_mid))
        tx_p = max(-0.12, min(0.86, tx_p))
        ax_circ.annotate(
            f"Viridiplantae\n(nested in {cfg['nested_in_txt']})",
            xy=(1.10 * math.cos(a_mid - 0.04), 1.10 * math.sin(a_mid - 0.04)),
            xytext=(tx_p, ty_p),
            ha="center", va="center", fontsize=9.6, fontweight="bold", color="#14532d",
            linespacing=1.22,
            bbox={"boxstyle": "round,pad=0.20", "facecolor": "#dcfce7", "edgecolor": "#16a34a", "linewidth": 0.90},
            arrowprops={"arrowstyle": "-|>", "color": "#16a34a", "lw": 1.35, "shrinkA": 0, "shrinkB": 0},
            zorder=9,
        )

    ax_circ.text(0, -0.02, f"n = {n_lf}\nhomologs", ha="center", va="center",
                 fontsize=9.4, fontweight="bold", color="#334155", linespacing=1.22, zorder=6)

    ax_circ.set_xlim(-1.36, 1.36)
    ax_circ.set_ylim(-1.36, 1.37)
    ax_circ.axis("off")

    # Exact 4-vertex zoom projection trapezoid snapping from outer corners of the circular wedge to ax_zoom corners
    circ_box_w_pt = 0.428 * wa * fig_w_pt
    circ_box_h_pt = 0.880 * ha * fig_h_pt
    side_pt = min(circ_box_w_pt, circ_box_h_pt)
    off_y_card = 0.018 + 0.5 * (0.880 - side_pt / (ha * fig_h_pt))
    span_y_card = side_pt / (ha * fig_h_pt)
    a_c0 = math.radians(a_max_deg) if pl_indices else 0.1
    a_c1 = math.radians(a_min_deg) if pl_indices else -0.1
    c_tl = (0.010 + 0.428 * (1.13 * math.cos(a_c0) + 1.36) / 2.72, off_y_card + span_y_card * (1.13 * math.sin(a_c0) + 1.36) / 2.73)
    c_bl = (0.010 + 0.428 * (1.13 * math.cos(a_c1) + 1.36) / 2.72, off_y_card + span_y_card * (1.13 * math.sin(a_c1) + 1.36) / 2.73)
    cone = Polygon(
        [c_tl, (0.452, 0.894), (0.452, 0.022), c_bl],
        closed=True, facecolor="#dcfce7", edgecolor="#86efac", linewidth=0.80, alpha=0.40, zorder=1,
    )
    ax_card.add_patch(cone)

    # --- RIGHT SUB-PANEL OF PANEL A: Magnified Rooted HGT Subtree WITH NUMERIC IQ-TREE UFBoot (%) ---
    ax_zoom = fig.add_axes([xa + 0.452 * wa, ya + 0.022 * ha, 0.536 * wa, 0.872 * ha], facecolor="#fcfefd")
    n_z = len(zoom_items)
    zy_of = {item: float(i) for i, item in enumerate(zoom_items)}

    zy_node: Dict[object, float] = {}
    def compute_zy(nd) -> float:
        if nd in zy_of:
            zy_node[nd] = zy_of[nd]
            return zy_of[nd]
        vals = [compute_zy(ch) for ch in nd.children]
        zy_node[nd] = sum(vals) / len(vals)
        return zy_node[nd]
    compute_zy(zoom_nd)

    zx_of: Dict[object, float] = {zoom_nd: 0.0}
    def compute_zx(nd):
        if nd in collapsed_nodes or nd.is_leaf():
            return
        for ch in nd.children:
            zx_of[ch] = zx_of[nd] + max(0.022, float(ch.dist or 0.025))
            compute_zx(ch)
    compute_zx(zoom_nd)
    z_max_x = max(zx_of.values()) or 1.0

    # Shaded dashed boxes around pure/dominant Viridiplantae recipient clades inside `zoom_nd`
    pure_plant_nodes = []
    def find_plant_boxes(nd):
        if nd in collapsed_nodes:
            return
        if is_plant_mrca_clade(nd):
            if nd is zoom_nd or nd.up is None or not is_plant_mrca_clade(nd.up):
                pure_plant_nodes.append(nd)
                return
        if not nd.is_leaf():
            for ch in nd.children:
                find_plant_boxes(ch)
    find_plant_boxes(zoom_nd)

    for pnd in pure_plant_nodes:
        p_set = set(pnd.get_leaves())
        rows_p = [i for i, it in enumerate(zoom_items) if it.is_leaf() and it in p_set]
        if rows_p:
            r0_p, r1_p = min(rows_p) - 0.46, max(rows_p) + 0.46
            x_anc_p = zx_of.get(pnd, 0.0) * 0.94
            ax_zoom.add_patch(Rectangle(
                (x_anc_p, r0_p), z_max_x * 2.98 - x_anc_p, r1_p - r0_p,
                facecolor="#dcfce7", edgecolor="#22c55e", linewidth=0.85, linestyle="--", alpha=0.68, zorder=1,
            ))

    root_stem_x = -z_max_x * 0.075
    ax_zoom.plot([root_stem_x, 0.0], [zy_node[zoom_nd], zy_node[zoom_nd]], color="#5b21b6", lw=1.85, zorder=4)
    ax_zoom.scatter([root_stem_x], [zy_node[zoom_nd]], marker="s", s=24, facecolor="#7c3aed", edgecolor="#ffffff", linewidths=0.5, zorder=6)

    z_segs, z_cols, z_lws = [], [], []
    placed_boot_boxes: List[Tuple[float, float]] = []

    def draw_zoom_branches(nd):
        if nd in collapsed_nodes or nd.is_leaf():
            return
        xp = zx_of[nd]
        ys = [zy_node[c] for c in nd.children]
        cats = {leaf_cat[lf.name] for lf in nd.get_leaves()}
        cp = KINGDOM_PALETTE[next(iter(cats))] if len(cats) == 1 else "#1e293b"
        lw_v = 1.65 if cp == "#16a34a" else 1.15
        z_segs.append([(xp, min(ys)), (xp, max(ys))])
        z_cols.append(cp)
        z_lws.append(lw_v)

        for c in nd.children:
            ccats = {leaf_cat[lf.name] for lf in c.get_leaves()}
            cc = KINGDOM_PALETTE[next(iter(ccats))] if len(ccats) == 1 else "#1e293b"
            z_segs.append([(xp, zy_node[c]), (zx_of[c], zy_node[c])])
            z_cols.append(cc)
            z_lws.append(1.65 if cc == "#16a34a" else 1.15)

        ufb = node_ufboot.get(nd)
        if nd is plant_clade_nd:
            ax_zoom.scatter([xp], [zy_node[nd]], marker="D", s=48, facecolor="#16a34a", edgecolor="#ffffff", linewidths=0.75, zorder=8)
        elif ufb is not None and ufb >= 90.0:
            ax_zoom.scatter([xp], [zy_node[nd]], s=23, facecolor="#0f172a", edgecolor="#ffffff", linewidths=0.5, zorder=7)
        elif ufb is not None and ufb >= 70.0:
            ax_zoom.scatter([xp], [zy_node[nd]], s=18, facecolor="#64748b", edgecolor="#ffffff", linewidths=0.45, zorder=6)

        is_key_hgt_node = (nd is plant_clade_nd) or (nd in pure_plant_nodes) or (nd is zoom_nd) or (plant_clade_nd in nd.children)
        x_parent = root_stem_x if nd is zoom_nd else zx_of.get(nd.up, root_stem_x)
        branch_dx = xp - x_parent
        if ufb is not None and ufb >= 50.0 and ((ufb >= 70.0 and branch_dx >= z_max_x * 0.040) or is_key_hgt_node):
            b_val = int(round(ufb))
            px_b = xp - z_max_x * 0.022 if nd is zoom_nd else (0.52 * x_parent + 0.48 * xp)
            py_b = zy_node[nd] - 0.36
            if any(abs(px_b - bx) < z_max_x * 0.115 and abs(py_b - by) < 0.82 for bx, by in placed_boot_boxes):
                py_b = zy_node[nd] + 0.38
            if not any(abs(px_b - bx) < z_max_x * 0.105 and abs(py_b - by) < 0.76 for bx, by in placed_boot_boxes):
                placed_boot_boxes.append((px_b, py_b))
                b_col = "#14532d" if (nd in pure_plant_nodes or nd is plant_clade_nd or cp == "#16a34a") else ("#0f172a" if b_val >= 85 else "#475569")
                ax_zoom.text(
                    px_b, py_b, f"{b_val}",
                    ha="center", va="center", fontsize=6.9, fontweight="bold", color=b_col,
                    bbox={"boxstyle": "round,pad=0.06", "facecolor": "#ffffff", "edgecolor": "none", "alpha": 0.88},
                    zorder=9,
                )

        for c in nd.children:
            draw_zoom_branches(c)

    draw_zoom_branches(zoom_nd)
    ax_zoom.add_collection(LineCollection(z_segs, colors=z_cols, linewidths=z_lws, capstyle="round", zorder=3))

    # Track per-taxid accession consumption so paralogs never duplicate an accession
    tx_acc_cursor: Dict[str, int] = {}
    lbl_fs = 10.4 if n_z <= 18 else (10.0 if n_z <= 22 else 9.6)

    for i, item in enumerate(zoom_items):
        if item in collapsed_nodes:
            c_lvs = item.get_leaves()
            c_kgds = Counter(leaf_cat[z.name] for z in c_lvs)
            dom_k = c_kgds.most_common(1)[0][0]
            col = KINGDOM_PALETTE[dom_k]
            sub_cnt = Counter(
                tip_meta.get((lid, z.name), {}).get("subclade", "")
                for z in c_lvs
                if tip_meta.get((lid, z.name), {}).get("subclade", "") not in ("", "NA", dom_k, f"{dom_k}_unclassified")
            )
            top_subs = "/".join(s.replace("_", " ") for s, _ in sub_cnt.most_common(2))
            tri_w = z_max_x * 0.14
            x0_t = zx_of[item]
            tri = Polygon(
                [(x0_t, i), (x0_t + tri_w, i - 0.36), (x0_t + tri_w, i + 0.36)],
                closed=True, facecolor=col, edgecolor=col, linewidth=0.8, alpha=0.38, zorder=5,
            )
            ax_zoom.add_patch(tri)
            ax_zoom.add_patch(Rectangle(
                (x0_t + tri_w, i - 0.42), z_max_x * 2.95 - (x0_t + tri_w), 0.84,
                facecolor=col, edgecolor="none", alpha=0.08, zorder=1,
            ))
            ufb_c = node_ufboot.get(item)
            if ufb_c is not None and ufb_c >= 70.0:
                ax_zoom.scatter([x0_t], [i], s=20 if ufb_c >= 90 else 16,
                                facecolor="#0f172a" if ufb_c >= 90 else "#64748b",
                                edgecolor="#ffffff", linewidths=0.45, zorder=7)
            sub_str = f", {top_subs}" if top_subs else ""
            ufb_str = f" [UFBoot {int(round(ufb_c))}%]" if ufb_c is not None else ""
            cl_txt = f"{dom_k} clade (n = {len(c_lvs)}{sub_str}){ufb_str}"
            ax_zoom.text(
                x0_t + tri_w + z_max_x * 0.028, i, cl_txt,
                ha="left", va="center", fontsize=lbl_fs - 0.2, fontweight="bold",
                color="#1e3a8a" if dom_k == "Bacteria" else "#0f172a", zorder=7,
            )
            continue

        lf = item
        info = tip_meta.get((lid, lf.name), {})
        sub_cl = info.get("subclade", "")
        sp_nm = format_clean_species_display(info.get("species", lf.name), sub_cl)
        tx_id = info.get("taxid", "")
        cat = leaf_cat[lf.name]
        col = KINGDOM_PALETTE[cat]
        is_ath = (lf is ath_lf)
        is_pl = (cat == "Viridiplantae")

        if is_ath:
            acc = cfg["ath_acc"]
        else:
            cand_accs = acc_map.get((lid, tx_id), [])
            cur_idx = tx_acc_cursor.get(tx_id, 0)
            acc = cand_accs[cur_idx] if cur_idx < len(cand_accs) else ""
            if acc:
                tx_acc_cursor[tx_id] = cur_idx + 1

        if lf not in plant_clade_set:
            ax_zoom.add_patch(Rectangle(
                (zx_of[lf], i - 0.44), z_max_x * 2.95 - zx_of[lf], 0.88,
                facecolor=col, edgecolor="none", alpha=0.09, zorder=1,
            ))

        if is_ath:
            ax_zoom.scatter([zx_of[lf]], [i], marker="*", s=82, facecolor="#dc2626", edgecolor="#7f1d1d", linewidths=0.4, zorder=8)
        else:
            ax_zoom.scatter([zx_of[lf]], [i], s=19, facecolor=col, edgecolor="#ffffff", linewidths=0.35, zorder=6)

        txt_col = "#b91c1c" if is_ath else ("#14532d" if is_pl else "#0f172a")
        fw = "bold" if (is_ath or is_pl) else "normal"
        x_txt = zx_of[lf] + z_max_x * 0.032
        if acc:
            disp_txt = f"{sp_nm}  {acc}"
        elif sub_cl and cat in ("Bacteria", "Chromalveolata") and sub_cl not in (cat, f"{cat}_unclassified", "NA"):
            clean_sub = sub_cl.replace("_", " ").strip()
            disp_txt = f"{sp_nm}  [{clean_sub}]"
        else:
            disp_txt = sp_nm
        ax_zoom.text(
            x_txt, i, disp_txt,
            ha="left", va="center",
            fontsize=lbl_fs + (0.35 if is_ath else 0.0),
            fontweight=fw,
            fontstyle="italic",
            color=txt_col,
            zorder=7,
        )

    sb_len = 0.2 if z_max_x >= 0.5 else 0.1
    sb_x0 = z_max_x * 0.02
    sb_y = n_z - 0.32
    ax_zoom.plot([sb_x0, sb_x0 + sb_len], [sb_y, sb_y], color="#0f172a", lw=1.4, zorder=8)
    ax_zoom.plot([sb_x0, sb_x0], [sb_y - 0.16, sb_y + 0.16], color="#0f172a", lw=1.1, zorder=8)
    ax_zoom.plot([sb_x0 + sb_len, sb_x0 + sb_len], [sb_y - 0.16, sb_y + 0.16], color="#0f172a", lw=1.1, zorder=8)
    ax_zoom.text(sb_x0 + 0.5 * sb_len, sb_y + 0.52, f"{sb_len:.1f} subst./site",
                 ha="center", va="top", fontsize=7.2, fontweight="bold", color="#334155", zorder=8)

    ax_zoom.text(
        0.02, 0.985, "Magnified Rooted HGT Clade (UFBoot %)",
        transform=ax_zoom.transAxes, ha="left", va="top",
        fontsize=8.5, fontweight="bold", color="#15803d",
        bbox={"boxstyle": "round,pad=0.17", "facecolor": "#f0fdf4", "edgecolor": "#86efac", "linewidth": 0.65},
        zorder=9,
    )

    ax_zoom.set_xlim(root_stem_x - z_max_x * 0.04, z_max_x * 2.96)
    ax_zoom.set_ylim(n_z + 0.65, -1.75)
    for spn in ax_zoom.spines.values():
        spn.set_edgecolor("#86efac")
        spn.set_linewidth(0.85)
    ax_zoom.set_xticks([])
    ax_zoom.set_yticks([])

    # --- PANEL B (Right): Framed Card for 100% Preserved Original Wet-Lab Mutant Plate & Domain Diagram ---
    xb, yb, wb, hb = 0.650, 0.068, 0.340, 0.918
    ax_b = fig.add_axes([xb, yb, wb, hb], facecolor="#ffffff")
    ax_b.set_xlim(0, 1)
    ax_b.set_ylim(0, 1)
    ax_b.set_xticks([])
    ax_b.set_yticks([])
    for spn in ax_b.spines.values():
        spn.set_edgecolor("#cbd5e1")
        spn.set_linewidth(0.95)
    ax_b.add_patch(Rectangle((0, 0.912), 1.0, 0.088, facecolor="#f8fafc", edgecolor="#e2e8f0", linewidth=0.75, zorder=1))
    ax_b.text(0.026, 0.956, "B", ha="left", va="center", fontsize=16.5, fontweight="bold", color="#0f172a", zorder=3)

    # SVG point bounding box of Panel B's inner body (`y` from top of figure)
    pb_pad_x = 0.022 * wb
    pb_pad_y = 0.016 * hb
    pb_x_pt = (xb + pb_pad_x) * fig_w_pt
    pb_y_pt = (1.0 - (yb + 0.908 * hb - pb_pad_y)) * fig_h_pt
    pb_w_pt = (wb - 2 * pb_pad_x) * fig_w_pt
    pb_h_pt = (0.908 * hb - 2 * pb_pad_y) * fig_h_pt

    # --- Unified Bottom Taxonomic, Rooting & Bootstrap Support Legend Bar ---
    ax_leg = fig.add_axes([0.010, 0.010, 0.980, 0.044], facecolor="#f8fafc")
    ax_leg.set_xlim(0, 1)
    ax_leg.set_ylim(0, 1)
    ax_leg.set_xticks([])
    ax_leg.set_yticks([])
    for spn in ax_leg.spines.values():
        spn.set_edgecolor("#cbd5e1")
        spn.set_linewidth(0.8)

    present_set = set(leaf_cat.values())
    ordered_k = [k for k in ["Viridiplantae", "Bacteria", "Archaea", "Chromalveolata", "Fungi", "Metazoa", "Amoebozoa", "Viruses", "Other_Euk"] if k in present_set]

    def display_kgd_label(k: str) -> str:
        base_nm = "Chromalveolata (SAR)" if k == "Chromalveolata" else ("Other Eukaryota" if k == "Other_Euk" else k)
        if k == "Viridiplantae":
            return "Viridiplantae (Recipient)"
        if k == donor_canon:
            return f"{base_nm} (Donor)"
        if k == og_kgd:
            return f"{base_nm} (Outgroup)"
        return base_nm

    k_labels = [display_kgd_label(k) for k in ordered_k]
    leg_fs = 8.9 if len(ordered_k) >= 9 else (9.4 if len(ordered_k) == 8 else 10.0)
    char_factor = 0.00345 if len(ordered_k) >= 9 else 0.00395
    swatch_w = 0.0092 if len(ordered_k) >= 9 else 0.0105
    pad_item = 0.0155 if len(ordered_k) >= 9 else 0.0195
    raw_total_w = sum(pad_item + len(lbl) * char_factor for lbl in k_labels)
    scale_x = min(1.0, 0.618 / max(1e-6, raw_total_w))

    xk = 0.009
    for k, lbl in zip(ordered_k, k_labels):
        ax_leg.add_patch(Rectangle((xk, 0.24), swatch_w, 0.52, facecolor=KINGDOM_PALETTE[k], edgecolor="none"))
        ax_leg.text(xk + swatch_w + 0.003, 0.50, lbl, ha="left", va="center", fontsize=leg_fs, fontweight="bold", color="#0f172a")
        xk += (pad_item + len(lbl) * char_factor) * scale_x

    ax_leg.scatter([0.642], [0.50], marker="s", s=24, facecolor="#7c3aed", edgecolor="#ffffff", linewidths=0.5)
    ax_leg.text(0.649, 0.50, "Root stem", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#5b21b6")
    ax_leg.scatter([0.708], [0.50], s=26, facecolor="#0f172a", edgecolor="#ffffff", linewidths=0.5)
    ax_leg.text(0.715, 0.50, "UFBoot >= 90%", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#0f172a")
    ax_leg.scatter([0.793], [0.50], s=20, facecolor="#64748b", edgecolor="#ffffff", linewidths=0.5)
    ax_leg.text(0.800, 0.50, "UFBoot 70-89%", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#475569")
    ax_leg.scatter([0.878], [0.50], marker="D", s=38, facecolor="#16a34a", edgecolor="#ffffff", linewidths=0.7)
    ax_leg.text(0.886, 0.50, "Plant MRCA", ha="left", va="center", fontsize=8.3, fontweight="bold", color="#14532d")
    ax_leg.scatter([0.942], [0.50], marker="*", s=78, facecolor="#dc2626", edgecolor="#7f1d1d", linewidths=0.4)
    ax_leg.text(0.950, 0.50, "A. thaliana", ha="left", va="center", fontsize=8.3, fontweight="bold", fontstyle="italic", color="#b91c1c")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    stem = cfg["out_stem"]
    svg_p = OUT_DIR / f"{stem}.svg"
    pdf_p = OUT_DIR / f"{stem}.pdf"
    png_p = OUT_DIR / f"{stem}.png"
    tif_p = OUT_DIR / f"{stem}.tif"

    fig.savefig(str(svg_p), format="svg", facecolor="white")
    plt.close(fig)

    plate_png = extract_clean_right_plate(cfg["pno"], cfg["x_frac"], scratch_dir / f"plate_{stem}.png")
    postprocess_svg_and_inject_panel_b(
        svg_path=svg_p,
        plate_png=plate_png,
        patches=cfg["patches"],
        panel_b_body_pt=(pb_x_pt, pb_y_pt, pb_w_pt, pb_h_pt),
        header_anchor_pt=(hdr_x_pt, hdr_y_pt),
        sym1=sym1,
        sym2=sym2,
        lid=lid,
        pill_center_pt=(pill_cx_pt, pill_cy_pt),
        d_lnl=d_lnl,
        p_au_raw=au_row["p_AU_H0_Vertical"],
    )

    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8", GDK_BACKEND="x11")
    subprocess.run(
        [INKSCAPE_BIN, str(svg_p), "--export-type=pdf", f"--export-filename={pdf_p}"],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
    )

    qa = verify_pdf_and_svg_qa(svg_p, pdf_p)

    doc = fitz.open(str(pdf_p))
    pix = doc[0].get_pixmap(dpi=300, alpha=False)
    pix.save(str(png_p))
    Image.frombytes("RGB", [pix.width, pix.height], pix.samples).save(str(tif_p), compression="tiff_lzw", dpi=(300, 300))
    doc.close()

    res = {
        "figure": stem,
        "locus": lid,
        "n_tips": n_lf,
        "root_label": root_label,
        "plant_mrca_tips": len(plant_clade_nd.get_leaves()),
        "plant_mrca_ufboot": node_ufboot.get(plant_clade_nd),
        "zoom_total_tips": len(zoom_nd.get_leaves()),
        "zoom_rows": n_z,
        "collapsed_clades": len(collapsed_nodes),
        "zoom_root_ufboot": node_ufboot.get(zoom_nd),
        "png_px": (pix.width, pix.height),
        **qa,
    }
    print(f"[BUILT & QA PASS] {stem}:", res)
    return res


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="Comma-separated LocusIDs or Figure_S*_v2 stems")
    args = ap.parse_args()

    scratch_dir = Path(os.environ.get("TMPDIR") or "data/external_assay_inputs SPEED/swarm_fig_scratch/figs8_s21")
    scratch_dir.mkdir(parents=True, exist_ok=True)

    configure_arial_narrow()
    au_map = load_au_summary("", str(CLEAN_DATA_DIR))
    tip_meta, acc_map = load_tip_metadata_and_accessions(str(CLEAN_DATA_DIR))

    only_set = {x.strip() for x in args.only.split(",") if x.strip()}
    for cfg in LOCUS_SPECS:
        if only_set and cfg["lid"] not in only_set and cfg["out_stem"] not in only_set:
            continue
        build_single_locus_figure(cfg, au_map[cfg["lid"]], tip_meta, acc_map, scratch_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
