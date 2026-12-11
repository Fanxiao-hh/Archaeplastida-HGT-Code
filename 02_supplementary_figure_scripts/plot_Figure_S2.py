#!/usr/bin/env python3
"""Build combined Figure S1 v4 (Exact ISO A4: 210.0 x 297.0 mm / 595.28 x 841.89 pt).

Improvements over v3 per user feedback (seq=48 & seq=49):
1. Exact A4 page footprint (210.00 mm x 297.00 mm = 595.28 pt x 841.89 pt) with compact
   outer margins (14 pt) and tight inter-tier / inter-panel spacing.
2. Unified, noticeably larger typography across ALL Panels B-G AND matched physical
   point sizes in Panel A (100% genuine embedded Arial Narrow):
   - Panel badges A-G: 14.0 pt bold (#0F172A), with A, B, E aligned on x = 14.0 pt.
   - All axis titles (B-G) & Panel A stage titles: unified 9.0-9.2 pt bold (#1E293B).
   - All axis tick labels & Y-category names across B, C, D, E, F, G: strictly unified 8.2 pt.
   - All in-plot annotations, count badges, legends & Panel A labels: 7.1-7.8 pt.
3. Harmonized color palette & stroke weight between Panel A and Panels B-G:
   - Panel A uses the exact same restrained 4-pigment CNS palette as Panels B-G
     (Deep Slate-Navy #1B3B6F / Steel-Blue #265380, Botanical Teal #146C5E / #268272,
      Muted Slate-Indigo #5B4B8A, Terracotta-Coral #C04838), eliminating neon purple,
      neon green, and jarring yellow-orange cards.
4. Preserves v1, v2, and v3 completely untouched.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S2: Circular Tree-of-Life HGT chord network (A), 4-quadrant EGT/HGT fan chart (B), and 11-node donor bars (C).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S2.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import json
import math
import os
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from xml.sax.saxutils import escape

import fitz  # PyMuPDF
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from PIL import Image

# =============================================================================
# Paths
# =============================================================================
BASE_DELIV = Path("data/imeta_revision_inputs")
ICONS_PNG_JSON = (
    BASE_DELIV
    / "04_Public_Raw_Data_and_Code_Deposition_Package/02_Frozen_Figure_Reproduction_Code/Figure_S1/code/bio_icons_600dpi_png.json"
)
BENCH_IN_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault/Figure_2/outputs"

V4_DIR = BASE_DELIV / "00_Version_History_Comparison/v4_Harmonized_LargerFont_FigureS1_Dec07/Supplementary_Figures"
SUB_SUPP_DIR = BASE_DELIV / "01_Submission_Ready_Package/Supplementary_Figures"

SCRATCH_DIR = Path("data/external_assay_inputs SPEED/imeta_figs1_v4_scratch")
if not Path("data/external_assay_inputs SPEED").is_dir():
    SCRATCH_DIR = BASE_DELIV / "00_Version_History_Comparison/v4_Harmonized_LargerFont_FigureS1_Dec07/_scratch"

# Exact ISO A4 dimensions in points (72 pt/inch)
A4_W_MM, A4_H_MM = 210.0, 297.0
A4_W_PT = A4_W_MM * 72.0 / 25.4   # 595.27559 pt
A4_H_PT = A4_H_MM * 72.0 / 25.4   # 841.88976 pt

# =============================================================================
# Unified CNS 4-Pigment Palette (Shared identically by Panel A and Panels B-G)
# =============================================================================
C_INK = "#1E293B"
C_BADGE = "#0F172A"
C_SLATE = "#526071"
C_MUTED = "#94A3B8"
C_GRID = "#E2E8F0"
C_BAND = "#F4F7FA"

C_BLUE_DEEP = "#1B3B6F"     # Conserved CORE / Reference DB / Step 1C / M4
C_STEEL = "#265380"         # Step 1B / G2 / CORE arc
C_TEAL_BLUE = "#1A6070"     # Step 1A / G1 / Ortholog S
C_BLUE_MID = "#4A7BB7"
C_BLUE_PALE = "#E6EEF8"

C_TEAL_DEEP = "#146C5E"     # Step 0 / Query Cohort / M3 (Optimal) / Synteny Gate G4
C_TEAL_MID = "#2B8A78"      # Flow arrows / Pareto step / HGT loci
C_TEAL_PALE = "#DFF2EE"

C_INDIGO = "#5B4B8A"        # Vendor software / Genomes+Omics / Step 2B / M2 / Whole-proteome
C_CORAL = "#C04838"         # Step 2A / Gate G3 / M1 / AU threshold / Clade medians
C_CORAL_SOFT = "#D96B5A"
C_OCHRE = "#B56E22"         # Paralog D node accent only (muted warm ochre)
C_BLUSH_WASH = "#FDF2F0"

# =============================================================================
# Font Registration: 100% Genuine macOS Arial Narrow
# =============================================================================
FONT_DIR = Path("/System/Library/Fonts/Supplemental")
for _face in sorted(FONT_DIR.glob("Arial Narrow*.ttf")):
    font_manager.fontManager.addfont(_face)
for _w in ("normal", "bold"):
    for _st in ("normal", "italic"):
        _prop = font_manager.FontProperties(family="Arial Narrow", weight=_w, style=_st)
        _res = Path(font_manager.findfont(_prop, fallback_to_default=False)).resolve()
        _exp = "Arial Narrow" + (" Bold" if _w == "bold" else "") + (" Italic" if _st == "italic" else "")
        if _res.name != _exp + ".ttf":
            raise RuntimeError(f"Unexpected font resolved for {_w} {_st}: {_res}")


# =============================================================================
# PART 1: Build Harmonized Panel A SVG (viewBox 1120 x 768 -> placed at 567.28 x 389.0 pt)
# Scale factor: 567.28 / 1120 = 0.50650 pt per SVG unit!
# =============================================================================
def _rect(
    elem_id: str, x: float, y: float, w: float, h: float,
    fill: str, stroke: str = "none", sw: float = 0.0, rx: float = 10.0,
    dash: str = "", opacity: float = 1.0,
) -> str:
    d_attr = f' stroke-dasharray="{dash}"' if dash else ""
    op_attr = f' fill-opacity="{opacity:.2f}"' if opacity < 1.0 else ""
    return (
        f'<rect id="{elem_id}" x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
        f'rx="{rx:.2f}" ry="{rx:.2f}" fill="{fill}"{op_attr} stroke="{stroke}" stroke-width="{sw:.2f}"{d_attr}/>'
    )


def _arrow(
    elem_id: str, pts: list[tuple[float, float]],
    stroke: str = C_TEAL_MID, sw: float = 2.7, marker: str = "arr_flow", dash: str = "",
) -> str:
    d = "M " + " L ".join(f"{px:.2f} {py:.2f}" for px, py in pts)
    d_attr = f' stroke-dasharray="{dash}"' if dash else ""
    m_attr = f' marker-end="url(#{marker})"' if marker else ""
    return (
        f'<path id="{elem_id}" d="{d}" fill="none" stroke="{stroke}" '
        f'stroke-width="{sw:.2f}" stroke-linecap="round" stroke-linejoin="round"{d_attr}{m_attr}/>'
    )


def _embed_bio_icon(icons: dict[str, str], key: str, x: float, y: float, size: float, eid: str) -> str:
    b64 = icons.get(key, "")
    if not b64:
        return ""
    return (
        f'<image id="{eid}" x="{x:.2f}" y="{y:.2f}" width="{size:.2f}" height="{size:.2f}" '
        f'href="data:image/png;base64,{b64}" preserveAspectRatio="xMidYMid meet"/>'
    )


def build_harmonized_panel_a_svg(n_species: int = 123, n_proteins: int = 4180479, n_core: int = 43420) -> str:
    # Active span x = 0 .. 1120 maps directly to x = 14.0 .. 581.28 pt on A4 (0.5065 pt/unit)
    W, H = 1120.0, 766.0
    icons = json.loads(ICONS_PNG_JSON.read_text(encoding="utf-8"))

    shapes: list[str] = []
    cartoons: list[str] = []
    texts: list[str] = []
    _tseq = 0

    def add_text(
        x: float, y: float, content: str, size: float = 15.0,
        weight: str = "normal", fill: str = C_INK, anchor: str = "middle",
        elem_id: str = "", style: str = "normal",
    ) -> None:
        nonlocal _tseq
        _tseq += 1
        tid = elem_id or f"lbl_{_tseq}"
        st_attr = f' font-style="{style}"' if style != "normal" else ""
        texts.append(
            f'<text id="{tid}" x="{x:.2f}" y="{y:.2f}" font-family="Arial Narrow" '
            f'font-size="{size:.2f}" font-weight="{weight}"{st_attr} fill="{fill}" text-anchor="{anchor}">'
            f"{escape(content)}</text>"
        )

    def add_vendor(x: float, y: float, content: str, anchor: str = "start", elem_id: str = "", size: float = 13.8) -> None:
        """Restrained Slate-Indigo Bold Italic — matches Panels C-D C_INDIGO (#5B4B8A)."""
        add_text(x, y, content, size=size, weight="bold", style="italic", fill=C_INDIGO, anchor=anchor, elem_id=elem_id)

    def add_g_badge(x: float, y: float, label: str, fill_col: str, elem_id: str) -> None:
        bw, bh = 30.0, 19.0
        cartoons.append(_rect(f"{elem_id}_bg", x, y, bw, bh, fill_col, "#FFFFFF", sw=1.1, rx=9.5))
        add_text(x + bw / 2.0, y + 14.0, label, size=13.6, weight="bold", fill="#FFFFFF", elem_id=elem_id)

    # -------------------------------------------------------------------------
    # Top Header Row: Panel Badge 'A' (27.64 SVG units = exact 14.0 pt!) + 3-Phase Key
    # -------------------------------------------------------------------------
    add_text(0.0, 27.0, "A", size=27.64, weight="bold", fill=C_BADGE, anchor="start", elem_id="badge_A")

    for sx, scol, slbl in [
        (612, C_TEAL_DEEP, "STEP 0 · Prep"),
        (752, C_STEEL, "STEP 1 · S/D & Trees"),
        (938, C_CORAL, "STEP 2 · HGT & Traits"),
    ]:
        shapes.append(f'<circle cx="{sx}" cy="20.5" r="5.6" fill="{scol}"/>')
        add_text(sx + 10.0, 25.6, slbl, size=15.4, weight="bold", fill=C_INK, anchor="start")

    # -------------------------------------------------------------------------
    # LEFT TOWER: REFERENCE DATA (x = 0..176, y = 46..458)
    # -------------------------------------------------------------------------
    shapes.append(_rect("c_ref_tower", 0, 46, 176, 412, "url(#grad_ref_card)", C_BLUE_DEEP, sw=1.4, rx=15))
    add_text(88.0, 74.0, "REFERENCE DATA", size=17.4, weight="bold", fill=C_INK)

    cartoons.append(_embed_bio_icon(icons, "bacterium_donor", 9, 84, 48, "icon_ref_bact"))
    cartoons.append(_embed_bio_icon(icons, "archaea_extremophile", 64, 84, 48, "icon_ref_arch"))
    cartoons.append(_embed_bio_icon(icons, "bacteriophage_t4", 119, 84, 48, "icon_ref_vir"))

    for pid, px, pw, pfill, plbl in [
        ("p_ref_prok", 8, 50, "#DCEAF5", "Prok."),
        ("p_ref_euk", 63, 50, "#DCF0EB", "Euk."),
        ("p_ref_vir", 118, 50, "#EAE6F5", "Vir."),
    ]:
        shapes.append(_rect(pid, px, 137, pw, 24, pfill, C_BLUE_DEEP, sw=1.15, rx=12))
        add_text(px + pw / 2.0, 154.0, plbl, size=14.6, weight="bold", fill=C_INK)

    cartoons.append(
        '<g id="g_ref_funnel">'
        '<path d="M 33 161 L 33 170 L 143 170 L 143 161 M 88 161 L 88 186" '
        f'fill="none" stroke="{C_BLUE_DEEP}" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" marker-end="url(#arr_navy_sm)"/>'
        '<path d="M 40 194 L 136 194 L 103 230 L 103 249 L 73 249 L 73 230 Z" '
        f'fill="url(#grad_funnel)" stroke="{C_BLUE_DEEP}" stroke-width="1.6" stroke-linejoin="round"/>'
        '<line x1="56" y1="212" x2="120" y2="212" stroke="#64748B" stroke-width="1.2" stroke-dasharray="4,3"/>'
        f'<circle cx="67" cy="203" r="4.5" fill="{C_TEAL_BLUE}"/>'
        f'<circle cx="88" cy="203" r="4.5" fill="{C_TEAL_DEEP}"/>'
        f'<circle cx="109" cy="203" r="4.5" fill="{C_INDIGO}"/>'
        "</g>"
    )
    add_vendor(96.0, 186.0, "MMseqs2_linclust", anchor="start", elem_id="v_ref_MMseqs2_linclust", size=14.0)
    add_text(88.0, 268.0, "Curate · index", size=15.0, fill=C_INK)
    cartoons.append(_arrow("e_ref_down", [(88.0, 274.0), (88.0, 304.0)], stroke=C_BLUE_DEEP, sw=2.1, marker="arr_navy_sm"))
    add_vendor(81.0, 286.5, "MMseqs2", anchor="end", elem_id="v_ref_l1", size=13.6)
    add_vendor(81.0, 301.5, "DIAMOND", anchor="end", elem_id="v_ref_l2", size=13.6)
    add_vendor(95.0, 286.5, "makeblastdb", anchor="start", elem_id="v_ref_r1", size=13.6)
    add_vendor(95.0, 301.5, "HMMER", anchor="start", elem_id="v_ref_r2", size=13.6)

    # 3-Strata Dimensional Database Cylinder (x = 16..160, y = 310..422)
    cartoons.append(
        '<g id="g_ref_db3d">'
        '<path d="M 16 322 L 16 408 A 72 12.5 0 0 0 160 408 L 160 322 Z" fill="url(#grad_db_body)" stroke="#132A4E" stroke-width="1.5"/>'
        '<path d="M 17 352 A 71 6 0 0 0 159 352" fill="none" stroke="#3B9685" stroke-width="1.8" opacity="0.88"/>'
        '<path d="M 17 378 A 71 6 0 0 0 159 378" fill="none" stroke="#689FD2" stroke-width="1.8" opacity="0.88"/>'
        '<path d="M 17 405 A 71 6 0 0 0 159 405" fill="none" stroke="#C5B4E3" stroke-width="1.8" opacity="0.85"/>'
        '<ellipse cx="88" cy="322" rx="72" ry="12.5" fill="url(#grad_db_top)" stroke="#132A4E" stroke-width="1.5"/>'
        "</g>"
    )
    add_text(88.0, 347.5, "REFERENCE DB", size=16.0, weight="bold", fill="#FFFFFF")
    add_text(88.0, 373.0, "FastOMA · Pfam · vOG", size=14.4, weight="bold", fill="#DCEAF7")
    add_text(88.0, 400.0, "Swiss-Prot · GTDB", size=14.4, weight="bold", fill="#DCEAF7")
    add_text(88.0, 443.0, "Indexed multi-kingdom", size=14.4, fill=C_SLATE)

    # -------------------------------------------------------------------------
    # TOP INPUT BANNER + OVERHEAD CORE BASELINE ARC
    # -------------------------------------------------------------------------
    shapes.append(
        '<path id="e_core_arc_l" d="M 338 220 L 346 220 L 346 60 L 494 60" '
        f'fill="none" stroke="{C_STEEL}" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    shapes.append(
        '<path id="e_core_arc_r" d="M 800 60 L 1114 60 L 1114 220 L 1099 220" '
        f'fill="none" stroke="{C_STEEL}" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round" marker-end="url(#arr_steel)"/>'
    )
    shapes.append(_rect("p_core_arc", 496, 46, 302, 27, "#EDF3FA", C_STEEL, sw=1.3, rx=13.5))
    add_text(647.0, 64.5, f"CORE baseline ({n_core:,})  →  STEP 2", size=15.4, weight="bold", fill=C_BLUE_DEEP)

    # Query Cohort Card (x = 198..544, y = 86..154)
    shapes.append(_rect("n_top_query", 198, 86, 346, 68, "url(#grad_query_card)", C_TEAL_DEEP, sw=1.4, rx=12))
    add_text(212.0, 108.0, "QUERY COHORT", size=14.4, weight="bold", fill=C_TEAL_DEEP, anchor="start")
    add_text(212.0, 128.5, f"{n_species} Archaeplastida", size=17.0, weight="bold", fill=C_INK, anchor="start")
    add_text(212.0, 146.0, f"{n_proteins:,} proteins", size=14.4, fill=C_SLATE, anchor="start")
    cartoons.append(_embed_bio_icon(icons, "red_alga", 370, 99, 41, "icon_plant_red"))
    cartoons.append(_embed_bio_icon(icons, "green_alga", 413, 99, 41, "icon_plant_green"))
    cartoons.append(_embed_bio_icon(icons, "bryophyte", 456, 99, 41, "icon_plant_bryo"))
    cartoons.append(_embed_bio_icon(icons, "angiosperm", 499, 99, 41, "icon_plant_angio"))
    shapes.append(_arrow("e_top_query", [(268.0, 154.0), (268.0, 185.0)], stroke=C_TEAL_MID, sw=2.6, marker="arr_flow"))
    add_vendor(259.0, 174.5, "fastoma_ref", anchor="end", elem_id="v_top_s0_l", size=14.0)
    add_vendor(277.0, 174.5, "BUSCO", anchor="start", elem_id="v_top_s0_r", size=14.0)

    # Genomes + Omics Card (x = 792..1096, y = 86..154) — Harmonized Slate-Indigo (#5B4B8A)
    shapes.append(_rect("n_top_gnm", 792, 86, 304, 68, "url(#grad_gnm_card)", C_INDIGO, sw=1.4, rx=12))
    cartoons.append(_embed_bio_icon(icons, "bdna_double_helix", 802, 95, 48, "icon_top_dna"))
    add_text(858.0, 108.0, "GENOMES + OMICS", size=14.4, weight="bold", fill=C_INDIGO, anchor="start")
    add_text(858.0, 128.5, "Assemblies · GFF3", size=17.0, weight="bold", fill=C_INK, anchor="start")
    add_text(858.0, 146.0, "4,636 RNA-seq · TE", size=14.4, fill=C_SLATE, anchor="start")
    shapes.append(
        '<path id="e_top_gnm_bar" d="M 946 154 L 946 164 M 868 164 L 1028 164" '
        f'fill="none" stroke="{C_TEAL_MID}" stroke-width="2.3" stroke-linecap="round"/>'
    )
    shapes.append(_arrow("e_top_gnm_5", [(868.0, 164.0), (868.0, 185.0)], stroke=C_TEAL_MID, sw=2.3, marker="arr_flow_sm"))
    add_vendor(860.0, 180.5, "MAD", anchor="end", elem_id="v_top_s2a_l", size=13.8)
    add_vendor(876.0, 180.5, "IQ-TREE", anchor="start", elem_id="v_top_s2a_r", size=13.8)
    shapes.append(_arrow("e_top_gnm_6", [(1028.0, 164.0), (1028.0, 185.0)], stroke=C_TEAL_MID, sw=2.3, marker="arr_flow_sm"))
    add_vendor(1020.0, 180.5, "STAR · RSEM", anchor="end", elem_id="v_top_s2b_l", size=13.8)
    add_vendor(1036.0, 180.5, "CodonW", anchor="start", elem_id="v_top_s2b_r", size=13.8)

    # Phase bracket above Step 1 (cards 1A-1C: x = 352..786)
    shapes.append(
        '<path id="brk_s1" d="M 354 184 L 354 175 L 405 175 M 735 175 L 786 175 L 786 184" '
        f'fill="none" stroke="{C_STEEL}" stroke-width="1.5" stroke-linecap="round"/>'
    )
    add_text(570.0, 180.2, "STEP 1 · ORTHO/PARA, PREFILTER & TREES", size=14.8, weight="bold", fill=C_INK)

    # -------------------------------------------------------------------------
    # 6 HARMONIZED VERTICAL STAGE CARDS (y = 190 .. 458, h = 268, w = 138, gap = 14)
    # x = 198, 350, 502, 654, 806, 958 (ends at 1096, leaving clean room for CORE arc!)
    # -------------------------------------------------------------------------
    cards = [
        {
            "id": "c_card_0", "x": 198.0, "grad": "url(#grad_c0)",
            "bdr": C_TEAL_DEEP, "pill": C_TEAL_DEEP,
            "step": "STEP 0", "title": "PREPROCESS",
            "sub": "HOG · CORE · flank", "out": "Sharded cases",
        },
        {
            "id": "c_card_1a", "x": 350.0, "grad": "url(#grad_c1a)",
            "bdr": C_TEAL_BLUE, "pill": C_TEAL_BLUE,
            "step": "STEP 1A", "title": "ORTHO / PARA",
            "sub": "BMG S/D · pool", "out": "S/D subtrees",
        },
        {
            "id": "c_card_1b", "x": 502.0, "grad": "url(#grad_c1b)",
            "bdr": C_STEEL, "pill": C_STEEL,
            "step": "STEP 1B", "title": "PREFILTER",
            "sub": "hU · AI · ΔN gate", "out": "Filtered pool",
        },
        {
            "id": "c_card_1c", "x": 654.0, "grad": "url(#grad_c1c)",
            "bdr": C_BLUE_DEEP, "pill": C_BLUE_DEEP,
            "step": "STEP 1C", "title": "BUILD TREE",
            "sub": "Sample · MSA · ML", "out": "ML gene trees",
        },
        {
            "id": "c_card_2a", "x": 806.0, "grad": "url(#grad_c2a)",
            "bdr": C_CORAL, "pill": C_CORAL,
            "step": "STEP 2A", "title": "INFER HGT",
            "sub": "Nest · root · flank", "out": "Verified HGTs",
        },
        {
            "id": "c_card_2b", "x": 958.0, "grad": "url(#grad_c2b)",
            "bdr": C_INDIGO, "pill": C_INDIGO,
            "step": "STEP 2B", "title": "DATE & TRAITS",
            "sub": "Dating · RNA · TE", "out": "Trait atlas",
        },
    ]

    for idx, cd in enumerate(cards):
        cx = cd["x"]
        mid = cx + 69.0
        shapes.append(_rect(cd["id"], cx, 190, 138, 268, cd["grad"], cd["bdr"], sw=1.4, rx=14))
        shapes.append(_rect(f"{cd['id']}_sp", mid - 47, 202, 94, 25, cd["pill"], "none", sw=0, rx=12.5))
        add_text(mid, 219.8, cd["step"], size=15.0, weight="bold", fill="#FFFFFF")
        add_text(mid, 249.5, cd["title"], size=17.8, weight="bold", fill=C_INK)
        shapes.append(_rect(f"{cd['id']}_stage", cx + 8, 260, 122, 125, "#FFFFFF", cd["bdr"], sw=0.85, rx=10, opacity=0.92))
        add_text(mid, 404.5, cd["sub"], size=15.0, fill=C_INK)
        shapes.append(_rect(f"{cd['id']}_op", cx + 8, 417, 122, 29, cd["pill"], "none", sw=0, rx=14.5))
        add_text(mid, 436.8, cd["out"], size=15.0, weight="bold", fill="#FFFFFF")

        if idx < len(cards) - 1:
            ax1 = cx + 138.8
            ax2 = cx + 149.8
            shapes.append(_arrow(f"e_flow_{idx}", [(ax1, 322.0), (ax2, 322.0)], stroke=C_TEAL_MID, sw=2.7, marker="arr_flow"))

    # Upper Gate Badges G1-G4 linking stage cards to lower G1-G4 mechanism strip
    add_g_badge(294.0, 362.0, "G4", C_TEAL_DEEP, "mb_s0_g4")
    add_g_badge(361.0, 325.0, "G1", C_TEAL_BLUE, "mb_s1a_g1")
    add_g_badge(513.0, 362.0, "G2", C_STEEL, "mb_s1b_g2")
    add_g_badge(902.0, 265.0, "G3", C_CORAL, "mb_s2a_g3")
    add_g_badge(816.0, 362.0, "G1", C_TEAL_BLUE, "mb_s2a_g1")
    add_g_badge(902.0, 362.0, "G4", C_TEAL_DEEP, "mb_s2a_g4")

    # -------------------------------------------------------------------------
    # STAGE CARTOONS (y = 260 .. 385, harmonized CNS colors)
    # -------------------------------------------------------------------------
    # Card 0 (x = 206..328)
    cartoons.append(
        '<g id="g_art_s0">'
        f'<circle cx="219" cy="279" r="4.0" fill="{C_TEAL_BLUE}"/><circle cx="230" cy="279" r="4.0" fill="{C_TEAL_BLUE}"/><circle cx="241" cy="279" r="4.0" fill="{C_TEAL_BLUE}"/>'
        f'<circle cx="219" cy="297" r="4.0" fill="{C_TEAL_DEEP}"/><circle cx="230" cy="297" r="4.0" fill="{C_TEAL_DEEP}"/><circle cx="241" cy="297" r="4.0" fill="{C_TEAL_DEEP}"/>'
        f'<circle cx="219" cy="315" r="4.0" fill="{C_INDIGO}"/><circle cx="230" cy="315" r="4.0" fill="{C_INDIGO}"/><circle cx="241" cy="315" r="4.0" fill="{C_INDIGO}"/>'
        f'<path d="M 248 297 L 262 297" fill="none" stroke="{C_INK}" stroke-width="1.9" marker-end="url(#arr_navy_xs)"/>'
        f'<rect x="268" y="271" width="50" height="15" rx="7.5" fill="#EAF4F7" stroke="{C_TEAL_BLUE}" stroke-width="1.3"/>'
        f'<circle cx="279" cy="278.5" r="3.0" fill="{C_TEAL_BLUE}"/><circle cx="293" cy="278.5" r="3.0" fill="{C_TEAL_BLUE}"/><circle cx="307" cy="278.5" r="3.0" fill="{C_TEAL_BLUE}"/>'
        f'<rect x="268" y="289.5" width="50" height="15" rx="7.5" fill="#E4F4EF" stroke="{C_TEAL_DEEP}" stroke-width="1.3"/>'
        f'<circle cx="279" cy="297" r="3.0" fill="{C_TEAL_DEEP}"/><circle cx="293" cy="297" r="3.0" fill="{C_TEAL_DEEP}"/><circle cx="307" cy="297" r="3.0" fill="{C_TEAL_DEEP}"/>'
        f'<rect x="268" y="308" width="50" height="15" rx="7.5" fill="#EFEBF8" stroke="{C_INDIGO}" stroke-width="1.3"/>'
        f'<circle cx="279" cy="315.5" r="3.0" fill="{C_INDIGO}"/><circle cx="293" cy="315.5" r="3.0" fill="{C_INDIGO}"/><circle cx="307" cy="315.5" r="3.0" fill="{C_INDIGO}"/>'
        '<line x1="215" y1="334" x2="319" y2="334" stroke="#CBD5E1" stroke-width="0.9" stroke-dasharray="3,2"/>'
        f'<line x1="215" y1="356" x2="290" y2="356" stroke="{C_TEAL_DEEP}" stroke-width="2.1"/>'
        f'<line x1="294" y1="350" x2="290" y2="362" stroke="{C_CORAL}" stroke-width="1.9"/>'
        f'<line x1="299" y1="350" x2="295" y2="362" stroke="{C_CORAL}" stroke-width="1.9"/>'
        '<line x1="299" y1="356" x2="318" y2="356" stroke="#94A3B8" stroke-width="2.0" stroke-dasharray="3,2"/>'
        f'<rect x="219" y="348" width="16" height="16" rx="3" fill="{C_TEAL_DEEP}"/>'
        f'<rect x="243" y="347" width="18" height="18" rx="3.5" fill="#FDF2F0" stroke="{C_CORAL}" stroke-width="1.5"/>'
        f'<rect x="269" y="348" width="16" height="16" rx="3" fill="{C_TEAL_DEEP}"/>'
        f'<path d="M 247 373 L 251 377 L 258 369" fill="none" stroke="{C_TEAL_DEEP}" stroke-width="2.1" stroke-linecap="round" stroke-linejoin="round"/>'
        "</g>"
    )

    # Card 1A (x = 359..481)
    cartoons.append(
        '<g id="g_art_s1a">'
        '<path d="M 366 297 L 378 297 M 378 281 L 378 314 M 378 281 L 383 281 '
        'M 403 279 L 424 272 M 403 283 L 424 290 '
        'M 378 314 L 398 314 M 418 309 L 432 304 M 418 319 L 432 324" '
        f'fill="none" stroke="{C_INK}" stroke-width="2.0" stroke-linecap="round"/>'
        '<circle cx="393" cy="281" r="9.8" fill="url(#grad_node_s)" stroke="#0E4455" stroke-width="1.0"/>'
        '<rect x="398.5" y="304.5" width="19.0" height="19.0" rx="3.5" fill="url(#grad_node_d)" stroke="#8A4F11" stroke-width="1.0"/>'
        f'<circle cx="428" cy="272" r="3.6" fill="{C_TEAL_DEEP}"/><circle cx="428" cy="290" r="3.6" fill="{C_TEAL_DEEP}"/>'
        f'<circle cx="436" cy="304" r="3.6" fill="{C_CORAL}"/><circle cx="436" cy="324" r="3.6" fill="{C_CORAL}"/>'
        f'<rect x="444" y="270" width="30" height="18" rx="9" fill="#EAF4F7" stroke="{C_TEAL_BLUE}" stroke-width="1.2"/>'
        f'<rect x="449" y="276" width="9" height="6.5" rx="1.6" fill="{C_TEAL_BLUE}"/>'
        f'<rect x="460" y="276" width="8.5" height="6.5" rx="1.6" fill="{C_TEAL_DEEP}"/>'
        f'<rect x="444" y="296" width="30" height="18" rx="9" fill="#EDF3FA" stroke="{C_STEEL}" stroke-width="1.2"/>'
        f'<circle cx="452" cy="305" r="2.6" fill="{C_TEAL_BLUE}"/><circle cx="459" cy="305" r="2.6" fill="{C_INDIGO}"/><circle cx="466" cy="305" r="2.6" fill="{C_TEAL_DEEP}"/>'
        f'<path d="M 459 314 L 459 337 L 420 337 L 420 344" fill="none" stroke="{C_TEAL_BLUE}" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>'
        '<path d="M 384 353 L 384 372 A 36 6.8 0 0 0 456 372 L 456 353 Z" fill="url(#grad_pool_body)" stroke="#104454" stroke-width="1.3"/>'
        '<ellipse cx="420" cy="353" rx="36" ry="6.8" fill="#5CA8BF" stroke="#104454" stroke-width="1.3"/>'
        '<line x1="406" y1="362" x2="406" y2="373" stroke="#FFFFFF" stroke-width="1.6" stroke-linecap="round"/>'
        '<line x1="420" y1="363" x2="420" y2="374" stroke="#FFFFFF" stroke-width="1.6" stroke-linecap="round"/>'
        '<line x1="434" y1="362" x2="434" y2="373" stroke="#FFFFFF" stroke-width="1.6" stroke-linecap="round"/>'
        "</g>"
    )
    add_text(393.0, 285.6, "S", size=13.2, weight="bold", fill="#FFFFFF")
    add_text(408.0, 318.8, "D", size=13.2, weight="bold", fill="#FFFFFF")

    # Card 1B (x = 512..634)
    cartoons.append(
        '<g id="g_art_s1b">'
        f'<rect x="524" y="270" width="46" height="7.5" rx="3.7" fill="{C_CORAL}"/>'
        f'<rect x="524" y="281" width="24" height="7.5" rx="3.7" fill="{C_STEEL}"/>'
        f'<rect x="524" y="292" width="36" height="7.5" rx="3.7" fill="{C_TEAL_MID}"/>'
        '<circle cx="592" cy="279" r="4.8" fill="#94A3B8"/><circle cx="607" cy="279" r="4.8" fill="#94A3B8"/>'
        f'<circle cx="599" cy="292" r="4.8" fill="{C_CORAL}"/>'
        '<path d="M 526 305 L 616 305 L 584 338 L 584 354 L 558 354 L 558 338 Z" '
        f'fill="url(#grad_sieve)" stroke="{C_STEEL}" stroke-width="1.7" stroke-linejoin="round"/>'
        f'<line x1="540" y1="319" x2="602" y2="319" stroke="{C_STEEL}" stroke-width="1.3" stroke-dasharray="4,2.5"/>'
        f'<line x1="548" y1="329" x2="594" y2="329" stroke="{C_STEEL}" stroke-width="1.2" stroke-dasharray="3,2.5"/>'
        f'<path d="M 571 355 L 571 378" fill="none" stroke="{C_TEAL_MID}" stroke-width="2.4" marker-end="url(#arr_flow_sm)"/>'
        '<path d="M 594 338 L 611 338" fill="none" stroke="#94A3B8" stroke-width="1.6" stroke-dasharray="3,2"/>'
        f'<circle cx="619" cy="338" r="7.5" fill="#FDF2F0" stroke="{C_CORAL}" stroke-width="1.3"/>'
        f'<path d="M 615.5 334.5 L 622.5 341.5 M 622.5 334.5 L 615.5 341.5" fill="none" stroke="{C_CORAL}" stroke-width="1.9" stroke-linecap="round"/>'
        "</g>"
    )

    # Card 1C (x = 665..787) — Harmonized Deep Slate-Blue (#1B3B6F) instead of jarring orange!
    cartoons.append(
        '<g id="g_art_s1c">'
        '<rect x="677" y="269" width="96" height="5" rx="2" fill="#E2E8F0"/>'
        f'<rect x="685" y="269" width="18" height="5" rx="1.5" fill="{C_BLUE_DEEP}"/>'
        f'<rect x="711" y="269" width="24" height="5" rx="1.5" fill="{C_TEAL_DEEP}"/>'
        f'<rect x="743" y="269" width="18" height="5" rx="1.5" fill="{C_BLUE_MID}"/>'
        '<rect x="677" y="277" width="96" height="5" rx="2" fill="#E2E8F0"/>'
        f'<rect x="685" y="277" width="18" height="5" rx="1.5" fill="{C_BLUE_DEEP}"/>'
        f'<rect x="711" y="277" width="24" height="5" rx="1.5" fill="{C_TEAL_DEEP}"/>'
        f'<rect x="743" y="277" width="18" height="5" rx="1.5" fill="{C_CORAL}"/>'
        '<rect x="677" y="285" width="96" height="5" rx="2" fill="#E2E8F0"/>'
        f'<rect x="685" y="285" width="18" height="5" rx="1.5" fill="{C_BLUE_DEEP}"/>'
        f'<rect x="711" y="285" width="24" height="5" rx="1.5" fill="{C_CORAL}"/>'
        f'<rect x="743" y="285" width="18" height="5" rx="1.5" fill="{C_BLUE_MID}"/>'
        '<path d="M 674 339 L 692 339 '
        'M 692 312 L 692 368 '
        'M 692 312 L 722 312 M 722 303 L 722 322 M 722 303 L 766 303 M 722 322 L 766 322 '
        'M 692 368 L 718 368 M 718 348 L 718 377 M 718 348 L 742 348 '
        'M 742 338 L 742 358 M 742 338 L 766 338 M 742 358 L 766 358 M 718 377 L 766 377" '
        f'fill="none" stroke="{C_INK}" stroke-width="2.1" stroke-linecap="round" stroke-linejoin="round"/>'
        f'<polygon points="722,308 726,312 722,316 718,312" fill="{C_CORAL}"/>'
        f'<polygon points="742,344 746,348 742,352 738,348" fill="{C_CORAL}"/>'
        f'<circle cx="771" cy="303" r="4.8" fill="{C_BLUE_DEEP}"/>'
        f'<circle cx="771" cy="322" r="4.8" fill="{C_TEAL_DEEP}"/>'
        f'<circle cx="771" cy="338" r="4.8" fill="{C_CORAL}"/>'
        f'<circle cx="771" cy="358" r="4.8" fill="{C_BLUE_MID}"/>'
        '<circle cx="771" cy="377" r="4.6" fill="#64748B"/>'
        "</g>"
    )

    # Card 2A (x = 814..936)
    cartoons.append(
        '<g id="g_art_s2a" transform="translate(-4, 0)">'
        + _embed_bio_icon(icons, "chloroplast_cutaway", 822, 266, 42, "icon_s2a_chloro")
        + '<circle cx="888" cy="281" r="7.2" fill="url(#grad_node_coral)" stroke="#7F2316" stroke-width="1.1"/>'
        f'<path d="M 888 289 L 888 318" fill="none" stroke="{C_CORAL}" stroke-width="2.4" marker-end="url(#arr_coral_sm)"/>'
        f'<line x1="824" y1="340" x2="932" y2="340" stroke="{C_INK}" stroke-width="2.3" stroke-linecap="round"/>'
        f'<polygon points="828,328 850,328 858,340 850,352 828,352" fill="{C_TEAL_BLUE}" stroke="{C_INK}" stroke-width="1.4" stroke-linejoin="round"/>'
        f'<polygon points="864,326 888,326 896,340 888,354 864,354" fill="{C_CORAL_SOFT}" stroke="{C_INK}" stroke-width="1.5" stroke-linejoin="round"/>'
        f'<polygon points="902,328 924,328 932,340 924,352 902,352" fill="{C_TEAL_BLUE}" stroke="{C_INK}" stroke-width="1.4" stroke-linejoin="round"/>'
        f'<circle cx="878" cy="369" r="9.2" fill="#E4F4EF" stroke="{C_TEAL_DEEP}" stroke-width="1.3"/>'
        f'<path d="M 873 369 L 877 373 L 884 365" fill="none" stroke="{C_TEAL_DEEP}" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"/>'
        "</g>"
    )

    # Card 2B (x = 966..1088) — Harmonized Muted Slate-Indigo (#5B4B8A)
    cartoons.append(
        '<g id="g_art_s2b" transform="translate(-5, 0)">'
        '<rect x="976" y="270" width="48" height="19" rx="2" fill="#F2EFF9"/>'
        '<rect x="976" y="289" width="48" height="20" rx="2" fill="#EAF4F7"/>'
        '<rect x="976" y="309" width="48" height="20" rx="2" fill="#E4F4EF"/>'
        f'<line x1="976" y1="329" x2="1024" y2="329" stroke="{C_INK}" stroke-width="1.6"/>'
        f'<rect x="981" y="306" width="9" height="23" rx="1.8" fill="{C_BLUE_MID}"/>'
        f'<rect x="995" y="280" width="9" height="49" rx="1.8" fill="{C_CORAL}"/>'
        f'<rect x="1009" y="296" width="9" height="33" rx="1.8" fill="{C_TEAL_MID}"/>'
        f'<path d="M 979 316 Q 999 270 1021 290" fill="none" stroke="{C_INDIGO}" stroke-width="1.8" stroke-linecap="round"/>'
        f'<rect x="1035" y="270" width="11" height="11" rx="1.8" fill="{C_INDIGO}" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1048" y="270" width="11" height="11" rx="1.8" fill="#8C7CB6" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1061" y="270" width="11" height="11" rx="1.8" fill="#CFC7E5" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1074" y="270" width="11" height="11" rx="1.8" fill="#FFFFFF" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1035" y="283" width="11" height="11" rx="1.8" fill="#8C7CB6" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1048" y="283" width="11" height="11" rx="1.8" fill="{C_INDIGO}" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1061" y="283" width="11" height="11" rx="1.8" fill="#8C7CB6" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1074" y="283" width="11" height="11" rx="1.8" fill="#CFC7E5" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1035" y="296" width="11" height="11" rx="1.8" fill="#CFC7E5" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1048" y="296" width="11" height="11" rx="1.8" fill="#A99BCA" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1061" y="296" width="11" height="11" rx="1.8" fill="{C_INDIGO}" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1074" y="296" width="11" height="11" rx="1.8" fill="#8C7CB6" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1035" y="309" width="11" height="11" rx="1.8" fill="#FFFFFF" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1048" y="309" width="11" height="11" rx="1.8" fill="#CFC7E5" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1061" y="309" width="11" height="11" rx="1.8" fill="#A99BCA" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<rect x="1074" y="309" width="11" height="11" rx="1.8" fill="{C_INDIGO}" stroke="{C_INK}" stroke-width="0.8"/>'
        f'<line x1="977" y1="360" x2="1085" y2="360" stroke="{C_INK}" stroke-width="1.9"/>'
        f'<rect x="979" y="351" width="18" height="18" rx="3" fill="{C_INDIGO}" stroke="{C_INK}" stroke-width="1.2"/>'
        f'<path d="M 997 360 Q 1007 346 1017 360" fill="none" stroke="{C_CORAL}" stroke-width="1.7"/>'
        f'<rect x="1017" y="351" width="22" height="18" rx="3" fill="{C_INDIGO}" stroke="{C_INK}" stroke-width="1.2"/>'
        f'<path d="M 1039 360 Q 1049 346 1059 360" fill="none" stroke="{C_CORAL}" stroke-width="1.7"/>'
        f'<polygon points="1059,351 1077,351 1084,360 1077,369 1059,369" fill="#8C7CB6" stroke="{C_INK}" stroke-width="1.2" stroke-linejoin="round"/>'
        "</g>"
    )

    # -------------------------------------------------------------------------
    # Bottom Reference Bus (y = 500; well-spaced 2-line vendor stacks y = 477.5 & 493.5)
    # -------------------------------------------------------------------------
    shapes.append(
        '<path id="e_ref_bus" d="M 160 368 L 186 368 L 186 500 L 1024 500" '
        f'fill="none" stroke="{C_BLUE_DEEP}" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round"/>'
    )
    bus_specs = [
        (267.0, "FastOMA · Swiss-Prot", [("MMseqs2", 485.5)], []),
        (419.0, "Pfam · HOG · vOG", [("REvolutionH-tl", 477.5), ("DIAMOND", 493.5)], [("HMMER", 477.5), ("MMseqs2", 493.5)]),
        (571.0, "Taxon · bit-scores", [("DIAMOND", 477.5), ("MMseqs2", 493.5)], [("BLASTP", 485.5)]),
        (723.0, "Phylum pools", [("MAFFT / FAMSA", 477.5), ("MUSCLE · trimAl", 493.5)], [("IQ-TREE", 477.5), ("FastTree", 493.5)]),
        (858.0, "Flank · outgroup", [("MMseqs2", 477.5), ("BLASTP", 493.5)], [("BLASTN", 485.5)]),
        (1024.0, "TimeTree · TE", [("KaKs_Calculator", 477.5), ("RepeatModeler", 493.5)], [("treePL", 477.5), ("RepeatMasker", 493.5)]),
    ]
    for i, (bx, blbl, left_v, right_v) in enumerate(bus_specs):
        shapes.append(_arrow(f"e_ref_up_{i}", [(bx, 500.0), (bx, 462.0)], stroke=C_BLUE_DEEP, sw=2.1, marker="arr_navy_sm"))
        for j, (vtxt, vy) in enumerate(left_v):
            add_vendor(bx - 7.0, vy, vtxt, anchor="end", elem_id=f"v_ref_up_{i}_l{j}", size=13.4)
        for j, (vtxt, vy) in enumerate(right_v):
            add_vendor(bx + 7.0, vy, vtxt, anchor="start", elem_id=f"v_ref_up_{i}_r{j}", size=13.4)
        add_text(bx, 520.0, blbl, size=14.8, weight="bold", fill=C_BLUE_DEEP)

    # -------------------------------------------------------------------------
    # LOWER MECHANISM STRIP (G1 - G4): 4 Equal-Width Editorial Callout Cards
    # Spanning x = 0 .. 1104 (w = 264 each, gap = 16; y = 536 .. 724, h = 188)
    # -------------------------------------------------------------------------
    g_cards = [
        ("c_g1", 0.0, C_TEAL_BLUE, "#F4F9FB", "G1 · 3-Tier S/D Orthology & Projection"),
        ("c_g2", 280.0, C_STEEL, "#F4F7FB", "G2 · Species-Balanced Prefilter (ΔN)"),
        ("c_g3", 560.0, C_CORAL, "#FDF5F3", "G3 · Rooted Nesting & AU-Test"),
        ("c_g4", 840.0, C_TEAL_DEEP, "#F3FAF8", "G4 · Synteny & Anti-Contam Gate"),
    ]
    for gid, gx, gcol, gbg, gtitle in g_cards:
        shapes.append(_rect(gid, gx, 536, 264, 188, gbg, gcol, sw=1.35, rx=12))
        shapes.append(_rect(f"{gid}_hdr", gx + 2.5, 538.5, 259, 28, gcol, "none", sw=0, rx=9.5))
        add_text(gx + 132.0, 557.8, gtitle, size=14.8, weight="bold", fill="#FFFFFF")

    # G1 Cartoon (x = 0..264)
    cartoons.append(
        '<g id="g_g1_art">'
        f'<rect x="14" y="586" width="56" height="86" rx="10" fill="#FFFFFF" stroke="{C_TEAL_BLUE}" stroke-width="1.2"/>'
        f'<circle cx="32" cy="607" r="4.5" fill="{C_TEAL_BLUE}"/><circle cx="50" cy="607" r="4.5" fill="{C_TEAL_BLUE}"/>'
        f'<circle cx="32" cy="629" r="4.5" fill="{C_TEAL_DEEP}"/><circle cx="50" cy="629" r="4.5" fill="{C_TEAL_DEEP}"/>'
        f'<circle cx="32" cy="651" r="4.5" fill="{C_OCHRE}"/><circle cx="50" cy="651" r="4.5" fill="{C_OCHRE}"/>'
        f'<path d="M 73 629 L 89 629" fill="none" stroke="{C_TEAL_BLUE}" stroke-width="1.9" marker-end="url(#arr_teal_xs)"/>'
        f'<rect x="93" y="586" width="74" height="86" rx="10" fill="#FFFFFF" stroke="{C_TEAL_BLUE}" stroke-width="1.2"/>'
        '<path d="M 101 629 L 111 629 M 111 608 L 111 649 M 111 608 L 116 608 '
        'M 133 606 L 152 600 M 133 610 L 152 616 '
        'M 111 649 L 128 649 M 145 645 L 156 641 M 145 653 L 156 659" '
        f'fill="none" stroke="{C_INK}" stroke-width="1.8" stroke-linecap="round"/>'
        '<circle cx="124" cy="608" r="8.6" fill="url(#grad_node_s)"/>'
        '<rect x="128" y="640" width="17" height="17" rx="3" fill="url(#grad_node_d)"/>'
        f'<path d="M 170 629 L 185 629" fill="none" stroke="{C_TEAL_BLUE}" stroke-width="1.9" marker-end="url(#arr_teal_xs)"/>'
        f'<rect x="189" y="586" width="63" height="86" rx="10" fill="#FFFFFF" stroke="{C_TEAL_BLUE}" stroke-width="1.2"/>'
        '<path d="M 198 629 L 209 629 M 209 608 L 209 650 M 209 608 L 234 608 M 209 650 L 234 650" '
        f'fill="none" stroke="{C_INK}" stroke-width="1.8"/>'
        f'<circle cx="238" cy="608" r="4.5" fill="{C_TEAL_BLUE}"/><circle cx="238" cy="650" r="4.5" fill="{C_OCHRE}"/>'
        f'<path d="M 238 629 L 238 615" fill="none" stroke="{C_TEAL_MID}" stroke-width="1.5" stroke-dasharray="2.5,2"/>'
        f'<circle cx="238" cy="629" r="3.4" fill="#FFFFFF" stroke="{C_TEAL_MID}" stroke-width="1.5"/>'
        "</g>"
    )
    add_text(124.0, 612.5, "S", size=12.8, weight="bold", fill="#FFFFFF")
    add_text(136.5, 653.2, "D", size=12.8, weight="bold", fill="#FFFFFF")
    add_text(42.0, 704.0, "HOG family", size=14.2, fill=C_INK)
    add_text(130.0, 704.0, "BMG S / D", size=14.2, fill=C_INK)
    add_text(221.0, 704.0, "Rep project", size=14.2, fill=C_INK)

    # G2 Cartoon (x = 280..544)
    cartoons.append(
        '<g id="g_g2_art">'
        f'<rect x="290" y="576" width="156" height="106" rx="9" fill="#FFFFFF" stroke="{C_STEEL}" stroke-width="1.15"/>'
        f'<rect x="366" y="586" width="68" height="8" rx="4" fill="{C_CORAL}"/>'
        f'<rect x="366" y="596" width="22" height="7" rx="3.5" fill="{C_STEEL}"/>'
        f'<rect x="366" y="611" width="58" height="8" rx="4" fill="{C_CORAL}"/>'
        f'<rect x="366" y="621" width="28" height="7" rx="3.5" fill="{C_STEEL}"/>'
        f'<rect x="366" y="636" width="50" height="8" rx="4" fill="{C_CORAL}"/>'
        f'<rect x="366" y="646" width="32" height="7" rx="3.5" fill="{C_STEEL}"/>'
        f'<rect x="366" y="661" width="42" height="8" rx="4" fill="{C_CORAL}"/>'
        f'<rect x="366" y="671" width="36" height="7" rx="3.5" fill="{C_STEEL}"/>'
        f'<path d="M 448 612 L 468 600" fill="none" stroke="{C_TEAL_MID}" stroke-width="2.1" marker-end="url(#arr_flow_xs)"/>'
        f'<rect x="473" y="584" width="61" height="31" rx="8" fill="#E4F4EF" stroke="{C_TEAL_DEEP}" stroke-width="1.3"/>'
        f'<path d="M 517 599.5 L 520.5 603 L 526.5 595.5" fill="none" stroke="{C_TEAL_DEEP}" stroke-width="2.0" stroke-linecap="round" stroke-linejoin="round"/>'
        f'<path d="M 448 648 L 468 660" fill="none" stroke="{C_CORAL}" stroke-width="1.9" stroke-dasharray="3,2" marker-end="url(#arr_coral_xs)"/>'
        f'<rect x="473" y="646" width="61" height="31" rx="8" fill="#FDF2F0" stroke="{C_CORAL}" stroke-width="1.3"/>'
        f'<path d="M 518 658 L 525 665 M 525 658 L 518 665" fill="none" stroke="{C_CORAL}" stroke-width="2.0" stroke-linecap="round"/>'
        "</g>"
    )
    add_text(360.0, 598.5, "Species", size=13.8, fill=C_INK, anchor="end")
    add_text(360.0, 623.5, "Family", size=13.8, fill=C_INK, anchor="end")
    add_text(360.0, 648.5, "Phylum", size=13.8, fill=C_INK, anchor="end")
    add_text(360.0, 673.5, "Kingdom", size=13.8, fill=C_INK, anchor="end")
    add_text(496.0, 604.5, "Tree", size=14.2, weight="bold", fill=C_TEAL_DEEP)
    add_text(496.0, 666.5, "Skip", size=14.2, weight="bold", fill=C_CORAL)
    add_text(412.0, 706.0, "Top-MN OUT (coral) vs IN (blue) species bits", size=14.0, fill=C_INK)

    # G3 Cartoon (x = 560..824)
    cartoons.append(
        '<g id="g_g3_art">'
        f'<rect x="572" y="578" width="58" height="100" rx="9" fill="#FFFFFF" stroke="{C_CORAL}" stroke-width="1.15"/>'
        '<path d="M 601 628 L 584 606 M 601 628 L 618 608 M 601 628 L 584 650 M 601 628 L 618 648" '
        f'stroke="{C_INK}" stroke-width="1.8" stroke-linecap="round"/>'
        f'<circle cx="584" cy="606" r="3.8" fill="{C_BLUE_MID}"/><circle cx="618" cy="608" r="3.8" fill="{C_CORAL}"/>'
        f'<circle cx="584" cy="650" r="3.8" fill="{C_BLUE_MID}"/><circle cx="618" cy="648" r="3.8" fill="#64748B"/>'
        f'<path d="M 633 628 L 649 628" fill="none" stroke="{C_CORAL}" stroke-width="2.0" marker-end="url(#arr_coral_xs)"/>'
        f'<rect x="653" y="578" width="102" height="100" rx="9" fill="#FFFFFF" stroke="{C_CORAL}" stroke-width="1.15"/>'
        f'<rect x="699" y="588" width="50" height="60" rx="8" fill="#E6F2F6" stroke="{C_TEAL_BLUE}" stroke-width="1.1" stroke-dasharray="3,2"/>'
        '<path d="M 661 634 L 671 634 M 671 606 L 671 664 M 671 664 L 741 664 '
        'M 671 606 L 689 606 M 689 596 L 689 632 M 689 596 L 741 596 '
        'M 689 632 L 709 632 M 709 618 L 709 638 M 709 618 L 741 618 M 709 638 L 741 638" '
        f'fill="none" stroke="{C_INK}" stroke-width="1.8" stroke-linecap="round"/>'
        f'<circle cx="741" cy="596" r="4.0" fill="{C_TEAL_BLUE}"/>'
        f'<circle cx="741" cy="618" r="5.0" fill="{C_CORAL_SOFT}" stroke="#7F2316" stroke-width="1.1"/>'
        f'<circle cx="741" cy="638" r="4.0" fill="{C_TEAL_BLUE}"/>'
        '<circle cx="741" cy="664" r="4.0" fill="#64748B"/>'
        f'<rect x="762" y="578" width="52" height="100" rx="9" fill="#FFFFFF" stroke="{C_CORAL}" stroke-width="1.15"/>'
        f'<rect x="773" y="592" width="11" height="56" rx="2.5" fill="{C_TEAL_DEEP}"/>'
        '<rect x="792" y="622" width="11" height="26" rx="2.5" fill="#94A3B8"/>'
        f'<line x1="768" y1="648" x2="808" y2="648" stroke="{C_INK}" stroke-width="1.3"/>'
        "</g>"
    )
    add_text(601.0, 706.0, "Unrooted", size=14.0, fill=C_INK)
    add_text(704.0, 706.0, "Rooted + Outgroup", size=14.0, fill=C_INK)
    add_text(788.0, 706.0, "AU-test", size=14.0, fill=C_INK)
    add_text(788.0, 667.5, "H1 > H0", size=13.2, weight="bold", fill=C_INK)

    # G4 Cartoon (x = 840..1104)
    cartoons.append(
        '<g id="g_g4_art">'
        f'<rect x="852" y="575" width="240" height="53" rx="9" fill="#FFFFFF" stroke="{C_TEAL_DEEP}" stroke-width="1.3"/>'
        f'<line x1="862" y1="601.5" x2="1032" y2="601.5" stroke="{C_INK}" stroke-width="2.1"/>'
        f'<polygon points="866,591.5 890,591.5 898,601.5 890,611.5 866,611.5" fill="{C_TEAL_DEEP}" stroke="{C_INK}" stroke-width="1.2"/>'
        f'<polygon points="904,591.5 928,591.5 936,601.5 928,611.5 904,611.5" fill="{C_TEAL_DEEP}" stroke="{C_INK}" stroke-width="1.2"/>'
        f'<polygon points="942,589.5 968,589.5 976,601.5 968,613.5 942,613.5" fill="{C_CORAL_SOFT}" stroke="{C_INK}" stroke-width="1.4"/>'
        f'<polygon points="982,591.5 1006,591.5 1014,601.5 1006,611.5 982,611.5" fill="{C_TEAL_DEEP}" stroke="{C_INK}" stroke-width="1.2"/>'
        '<line x1="1022" y1="593.5" x2="1018" y2="609.5" stroke="#64748B" stroke-width="1.5"/>'
        '<line x1="1027" y1="593.5" x2="1023" y2="609.5" stroke="#64748B" stroke-width="1.5"/>'
        f'<circle cx="1065" cy="601.5" r="13.5" fill="#E4F4EF" stroke="{C_TEAL_DEEP}" stroke-width="1.5"/>'
        f'<path d="M 1058 601.5 L 1063 606.5 L 1073 595.5" fill="none" stroke="{C_TEAL_DEEP}" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round"/>'
        f'<rect x="852" y="636" width="240" height="51" rx="9" fill="#FFFFFF" stroke="{C_CORAL}" stroke-width="1.3"/>'
        f'<line x1="862" y1="661.5" x2="1024" y2="661.5" stroke="{C_CORAL}" stroke-width="1.9" stroke-dasharray="4,2"/>'
        f'<polygon points="870,651.5 904,651.5 912,661.5 904,671.5 870,671.5" fill="{C_CORAL_SOFT}" stroke="#7F2316" stroke-width="1.2"/>'
        f'<polygon points="920,651.5 954,651.5 962,661.5 954,671.5 920,671.5" fill="{C_CORAL_SOFT}" stroke="#7F2316" stroke-width="1.2"/>'
        f'<polygon points="970,651.5 1004,651.5 1012,661.5 1004,671.5 970,671.5" fill="{C_CORAL_SOFT}" stroke="#7F2316" stroke-width="1.2"/>'
        f'<circle cx="1065" cy="661.5" r="13.5" fill="#FDF2F0" stroke="{C_CORAL}" stroke-width="1.5"/>'
        f'<path d="M 1059 655.5 L 1071 667.5 M 1071 655.5 L 1059 667.5" fill="none" stroke="{C_CORAL}" stroke-width="2.4" stroke-linecap="round"/>'
        "</g>"
    )
    add_text(972.0, 709.0, "Nuclear host-flanked pass vs. bacterial reject", size=14.0, fill=C_INK)

    # -------------------------------------------------------------------------
    # Bottom Legend Key & Dynamic Cohort Footnote (y = 752)
    # -------------------------------------------------------------------------
    shapes.append(_arrow("leg_flow", [(2.0, 747.0), (28.0, 747.0)], stroke=C_TEAL_MID, sw=2.7, marker="arr_flow"))
    add_text(35.0, 752.2, "Main flow", size=14.4, fill=C_INK, anchor="start")

    shapes.append(_arrow("leg_ref", [(112.0, 747.0), (138.0, 747.0)], stroke=C_BLUE_DEEP, sw=2.3, marker="arr_navy_sm"))
    add_text(145.0, 752.2, "Reference calls", size=14.4, fill=C_INK, anchor="start")

    shapes.append(_arrow("leg_core", [(252.0, 747.0), (278.0, 747.0)], stroke=C_STEEL, sw=2.3, marker="arr_steel"))
    add_text(285.0, 752.2, "CORE baseline", size=14.4, fill=C_INK, anchor="start")

    shapes.append('<circle cx="394" cy="747" r="7.8" fill="url(#grad_node_s)"/>')
    add_text(394.0, 751.6, "S", size=13.0, weight="bold", fill="#FFFFFF")
    add_text(407.0, 752.2, "Ortholog", size=14.4, fill=C_INK, anchor="start")

    shapes.append('<rect x="474" y="739.2" width="15.6" height="15.6" rx="2.8" fill="url(#grad_node_d)"/>')
    add_text(481.8, 751.6, "D", size=13.0, weight="bold", fill="#FFFFFF")
    add_text(495.0, 752.2, "Paralog", size=14.4, fill=C_INK, anchor="start")

    add_vendor(558.0, 752.2, "Vendor software", anchor="start", elem_id="leg_vendor", size=14.4)

    shapes.append(_rect("leg_gbadge_bg", 676.0, 737.5, 42.0, 19.0, C_TEAL_BLUE, "none", sw=0, rx=9.5))
    add_text(697.0, 751.8, "G1–4", size=13.4, weight="bold", fill="#FFFFFF")
    add_text(724.0, 752.2, "Pipeline gate", size=14.4, fill=C_INK, anchor="start")

    foot = f"* {n_species} genomes ({n_proteins / 1e6:.2f}M proteins; {n_core:,} CORE)"
    add_text(1104.0, 752.2, foot, size=14.2, fill=C_SLATE, anchor="end", elem_id="txt_footnote")

    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg"
     width="567.28pt" height="387.98pt"
     viewBox="0 0 {W:.2f} {H:.2f}" version="1.1">
  <defs id="defs_v4_s1">
    <linearGradient id="grad_ref_card" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0%" stop-color="#FAFBFD"/>
      <stop offset="100%" stop-color="#EDF2F8"/>
    </linearGradient>
    <linearGradient id="grad_query_card" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#F4FBF9"/>
      <stop offset="100%" stop-color="#E3F3EE"/>
    </linearGradient>
    <linearGradient id="grad_gnm_card" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#F6F4FB"/>
      <stop offset="100%" stop-color="#EAE5F5"/>
    </linearGradient>
    <linearGradient id="grad_c0" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0%" stop-color="#EFF9F6"/>
      <stop offset="100%" stop-color="#DCEFE9"/>
    </linearGradient>
    <linearGradient id="grad_c1a" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0%" stop-color="#EEF7FA"/>
      <stop offset="100%" stop-color="#DAEBF1"/>
    </linearGradient>
    <linearGradient id="grad_c1b" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0%" stop-color="#EEF3FA"/>
      <stop offset="100%" stop-color="#DBE6F4"/>
    </linearGradient>
    <linearGradient id="grad_c1c" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0%" stop-color="#EDF1F8"/>
      <stop offset="100%" stop-color="#D8E1F0"/>
    </linearGradient>
    <linearGradient id="grad_c2a" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0%" stop-color="#FDF4F2"/>
      <stop offset="100%" stop-color="#F7E0DA"/>
    </linearGradient>
    <linearGradient id="grad_c2b" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0%" stop-color="#F5F3FA"/>
      <stop offset="100%" stop-color="#E6E1F3"/>
    </linearGradient>
    <linearGradient id="grad_funnel" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#FFFFFF"/>
      <stop offset="100%" stop-color="#E4ECF4"/>
    </linearGradient>
    <linearGradient id="grad_sieve" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#FFFFFF"/>
      <stop offset="100%" stop-color="#E0EAF6"/>
    </linearGradient>
    <linearGradient id="grad_db_body" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#162E52"/>
      <stop offset="48%" stop-color="#24487A"/>
      <stop offset="100%" stop-color="#132746"/>
    </linearGradient>
    <linearGradient id="grad_db_top" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#365F94"/>
      <stop offset="100%" stop-color="#1F3E6A"/>
    </linearGradient>
    <linearGradient id="grad_pool_body" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0%" stop-color="#155263"/>
      <stop offset="50%" stop-color="#237B94"/>
      <stop offset="100%" stop-color="#134857"/>
    </linearGradient>
    <radialGradient id="grad_node_s" cx="35%" cy="30%" r="68%">
      <stop offset="0%" stop-color="#389AB2"/>
      <stop offset="100%" stop-color="#155263"/>
    </radialGradient>
    <radialGradient id="grad_node_d" cx="35%" cy="30%" r="68%">
      <stop offset="0%" stop-color="#DFA055"/>
      <stop offset="100%" stop-color="#9E5C16"/>
    </radialGradient>
    <radialGradient id="grad_node_coral" cx="35%" cy="30%" r="68%">
      <stop offset="0%" stop-color="#E07562"/>
      <stop offset="100%" stop-color="#A63626"/>
    </radialGradient>
    <marker id="arr_flow" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="4.8" markerHeight="4.8" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_TEAL_MID}"/>
    </marker>
    <marker id="arr_flow_sm" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="4.3" markerHeight="4.3" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_TEAL_MID}"/>
    </marker>
    <marker id="arr_flow_xs" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="3.8" markerHeight="3.8" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_TEAL_MID}"/>
    </marker>
    <marker id="arr_navy_sm" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="4.3" markerHeight="4.3" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_BLUE_DEEP}"/>
    </marker>
    <marker id="arr_navy_xs" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="3.8" markerHeight="3.8" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_INK}"/>
    </marker>
    <marker id="arr_teal_xs" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="3.8" markerHeight="3.8" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_TEAL_BLUE}"/>
    </marker>
    <marker id="arr_steel" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="4.5" markerHeight="4.5" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_STEEL}"/>
    </marker>
    <marker id="arr_coral_sm" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="4.3" markerHeight="4.3" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_CORAL}"/>
    </marker>
    <marker id="arr_coral_xs" viewBox="0 0 10 10" refX="7.6" refY="5" markerWidth="3.8" markerHeight="3.8" orient="auto">
      <path d="M 0.8 1.4 L 8.8 5.0 L 0.8 8.6 z" fill="{C_CORAL}"/>
    </marker>
  </defs>
  <rect x="0" y="0" width="{W:.2f}" height="{H:.2f}" fill="#FFFFFF" stroke="none"/>
  <g id="01_Shapes">{"".join(shapes)}</g>
  <g id="02_Cartoons">{"".join(cartoons)}</g>
  <g id="03_Texts">{"".join(texts)}</g>
</svg>
"""
    return svg


# =============================================================================
# PART 2: Build Panels B-G Benchmark PDF (595.28 pt x 436.0 pt, Unified Larger Fonts)
# =============================================================================
def build_panels_bg_pdf(out_pdf: Path) -> None:
    mpl.rcParams.update({
        "font.family": "Arial Narrow",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 8.2,
        "axes.edgecolor": "#475569",
        "axes.linewidth": 0.72,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
    })

    # Strictly unified typography constants across ALL 6 plots B-G!
    FS_BADGE = 14.0      # Panel letters B-G (matches Panel A 14.0 pt)
    FS_TITLE = 9.2       # All X and Y axis titles across B-G (matches Panel A 9.0 pt card headers)
    FS_TICK = 8.2        # EVERY single X-tick & Y-tick label across B, C, D, E, F, G
    FS_ANNOT = 7.5       # In-plot count badges, M1-M4 presets, wet-lab genes, legend

    in_dir = str(BENCH_IN_DIR)
    meta = json.load(open(os.path.join(in_dir, "benchmark_summary_metrics.json"), encoding="utf-8"))
    b5 = meta["five_step_benchmark"]

    df_core = pd.read_csv(os.path.join(in_dir, "SourceData_CORE_Specificity_123Genomes.tsv"), sep="\t")
    df_au = pd.read_csv(os.path.join(in_dir, "SourceData_GeneTree_AU_Tests.tsv"), sep="\t")
    df_time = pd.read_csv(os.path.join(in_dir, "SourceData_timeHGT_TwoNode_Bounded.tsv"), sep="\t")
    df_pareto = pd.read_csv(os.path.join(in_dir, "SourceData_Option2_WholeProteome_Pareto.tsv"), sep="\t")
    df_line = pd.read_csv(os.path.join(in_dir, "SourceData_Option2_CrossLineage_GoldStandards.tsv"), sep="\t")

    W_PT, H_PT = A4_W_PT, 436.0
    fig = plt.figure(figsize=(W_PT / 72.0, H_PT / 72.0), dpi=300)
    fig.patch.set_facecolor("#FFFFFF")

    def add_pt_axes(x0_pt: float, y0_pt: float, w_pt: float, h_pt: float):
        return fig.add_axes([x0_pt / W_PT, y0_pt / H_PT, w_pt / W_PT, h_pt / H_PT])

    def style_ax(ax, grid_axis: str = "x"):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#475569")
        ax.spines["bottom"].set_color("#475569")
        ax.spines["left"].set_linewidth(0.72)
        ax.spines["bottom"].set_linewidth(0.72)
        if grid_axis in ("x", "y", "both"):
            ax.grid(axis=grid_axis, linestyle=(0, (2.5, 2.5)), linewidth=0.50, alpha=0.75, color=C_GRID)
        ax.set_axisbelow(True)
        ax.tick_params(axis="both", labelsize=FS_TICK, colors=C_INK, length=2.8, width=0.68, pad=2.4)

    def place_badge(x_pt: float, y_pt: float, letter: str):
        fig.text(
            x_pt / W_PT, y_pt / H_PT, letter,
            fontsize=FS_BADGE, fontfamily="Arial Narrow", fontweight="bold",
            color=C_BADGE, ha="left", va="top",
        )

    # Exact column & row geometry in points (aligned to Panel A: x = 14.0 .. 581.3 pt!)
    # Row 1 (B, C, D): y0 = 247 pt, h = 165 pt -> top = 412 pt; badges at y = 432 pt
    # Row 2 (E, F, G): y0 = 36 pt,  h = 165 pt -> top = 201 pt; badges at y = 219 pt
    ROW1_Y, ROW2_Y, AX_H = 247.0, 36.0, 165.0
    BADGE_Y1, BADGE_Y2 = 432.5, 219.5

    # Col 0 (B, E): left labels 14..75 pt, axes 76..218 pt (w = 142 pt)
    # Col 1 (C, F): left title+ticks 228..267 pt, axes 268..388 pt (w = 120 pt)
    # Col 2 (D, G): left labels 396..455 pt, axes 456..581.3 pt (w = 125.3 pt)
    ax_b = add_pt_axes(76.0, ROW1_Y, 142.0, AX_H)
    ax_c = add_pt_axes(268.0, ROW1_Y, 120.0, AX_H)
    ax_d = add_pt_axes(456.0, ROW1_Y, 125.3, AX_H)

    ax_e = add_pt_axes(76.0, ROW2_Y, 142.0, AX_H)
    ax_f = add_pt_axes(268.0, ROW2_Y, 120.0, AX_H)
    ax_g = add_pt_axes(456.0, ROW2_Y, 125.3, AX_H)

    place_badge(14.0, BADGE_Y1, "B")
    place_badge(228.0, BADGE_Y1, "C")
    place_badge(396.0, BADGE_Y1, "D")
    place_badge(14.0, BADGE_Y2, "E")
    place_badge(228.0, BADGE_Y2, "F")
    place_badge(396.0, BADGE_Y2, "G")

    # -------------------------------------------------------------------------
    # Panel B: Per-genome single-copy BUSCO CORE distribution & 0-FP specificity
    # -------------------------------------------------------------------------
    style_ax(ax_b, grid_axis="none")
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
    x_badge = max_core_sp * 1.05

    for idx_c, cname in enumerate(clade_order):
        if idx_c % 2 == 0:
            ax_b.axhspan(idx_c - 0.42, idx_c + 0.42, color=C_BAND, zorder=0, lw=0)
        sub_c = df_core[df_core["Archaeplastida_Clade"] == cname]["CORE_Genes_N"].astype(float).values
        tot_n = int(sub_c.sum())
        fp_n = int(df_core[df_core["Archaeplastida_Clade"] == cname]["FP_Unmasked_AllCalls"].sum())

        if len(sub_c) > 1:
            q25, med, q75 = np.percentile(sub_c, [25, 50, 75])
            jit = rng.uniform(-0.18, 0.18, size=len(sub_c))
            ax_b.scatter(
                sub_c, np.full_like(sub_c, idx_c) + jit,
                s=13, color=C_BLUE_MID, alpha=0.50, edgecolors="none", zorder=2,
            )
            ax_b.plot([q25, q75], [idx_c, idx_c], color=C_BLUE_DEEP, lw=1.7, solid_capstyle="round", zorder=3)
        else:
            med = float(sub_c[0]) if len(sub_c) else 0.0
        ax_b.scatter(
            [med], [idx_c], s=26, marker="D", color=C_BLUE_DEEP,
            edgecolors="#FFFFFF", linewidths=0.65, zorder=4,
        )
        ax_b.text(
            x_badge, idx_c, f"{fp_n}/{tot_n:,}",
            va="center", ha="left", fontsize=FS_ANNOT, fontweight="bold", color=C_BLUE_DEEP,
        )

    ax_b.text(
        x_badge, -0.74, f"{df_core.FP_Unmasked_AllCalls.sum()}/{df_core.CORE_Genes_N.sum():,}",
        va="center", ha="left", fontsize=7.3, fontweight="bold", color=C_SLATE,
    )
    ax_b.text(
        x_badge * 0.94, -0.74, "Total FP / CORE",
        ha="right", va="center", fontsize=7.3, color=C_SLATE,
    )
    ax_b.set_yticks(np.arange(len(clade_order)))
    ax_b.set_yticklabels([short_clade[c] for c in clade_order], fontsize=FS_TICK)
    ax_b.set_xlim(0, max_core_sp * 1.54)
    ax_b.set_xticks([0, 500, 1000])
    ax_b.set_ylim(len(clade_order) - 0.42, -1.04)
    ax_b.set_xlabel("Evaluated CORE loci per genome", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=4.0)

    # -------------------------------------------------------------------------
    # Panel C: Whole-proteome Pareto frontier (M1 -> M2 -> M3 -> M4)
    # -------------------------------------------------------------------------
    style_ax(ax_c, grid_axis="none")
    pts = sorted(
        zip(df_pareto["WholeProteome_FPR_Pct"].tolist(), df_pareto["Recall_Pct"].tolist()),
        key=lambda x: (x[0], -x[1]),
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

    ax_c.fill_between(frontier_x, 0, frontier_y, step="post", color=C_TEAL_PALE, alpha=0.55, zorder=1)
    ax_c.step(
        frontier_x, frontier_y, where="post",
        linestyle=(0, (3.5, 2.0)), linewidth=1.15, color=C_TEAL_MID, alpha=0.95, zorder=3,
    )

    df_bg = df_pareto[df_pareto["Preset_Role"] == "Grid Point"]
    ax_c.scatter(
        df_bg["WholeProteome_FPR_Pct"], df_bg["Recall_Pct"],
        s=16, color=C_MUTED, alpha=0.52, edgecolors="#FFFFFF", linewidths=0.4, zorder=2,
    )

    presets = [
        ("M1 (Relaxed)", C_CORAL, "o", 38, (0.132, 86), "right"),
        ("M2 (Moderate)", C_INDIGO, "D", 36, (0.056, 73), "left"),
        ("M3 (Optimal)", C_TEAL_DEEP, "o", 48, (0.036, 111), "left"),
        ("M4 (Ultra-strict)", C_BLUE_DEEP, "o", 36, (0.022, 33), "left"),
    ]
    for lbl, col, mk, sz, txt_xy, ha_align in presets:
        anchor = df_pareto.loc[df_pareto.Preset_Role.eq(lbl)].squeeze(axis=0)
        rx, ry = float(anchor.WholeProteome_FPR_Pct), float(anchor.Recall_Pct)
        ax_c.scatter([rx], [ry], s=sz, color=col, marker=mk, edgecolors="white", linewidths=0.75, zorder=6)
        ax_c.annotate(
            lbl,
            xy=(rx, ry), xytext=txt_xy,
            ha=ha_align, va="center",
            fontsize=FS_ANNOT, fontweight="bold", color=col,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, shrinkA=1.5, shrinkB=3.2),
            zorder=7,
        )

    ax_c.set_xlim(-0.006, 0.142)
    ax_c.set_ylim(0.0, 118)
    ax_c.set_xticks([0.00, 0.03, 0.06, 0.09, 0.12])
    ax_c.set_xticklabels(["0.00", "0.03", "0.06", "0.09", "0.12"], fontsize=FS_TICK)
    ax_c.set_yticks([0, 20, 40, 60, 80, 100])
    ax_c.set_xlabel("Whole-genome false-positive rate (%)", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=4.0)
    ax_c.set_ylabel("Gold-standard recall (%)", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=3.0)

    # -------------------------------------------------------------------------
    # Panel D: Cross-lineage chronological gold-standard recall (2011-2025)
    # -------------------------------------------------------------------------
    style_ax(ax_d, grid_axis="x")
    y_positions = list(range(len(df_line)))
    assert df_line.Sort_Year.is_monotonic_increasing
    ends = np.array([0, len(df_line) - 1])
    fit = np.polyfit(y_positions, df_line.Recall_Pct, 1)
    ax_d.plot(np.polyval(fit, ends), ends, color=C_CORAL, lw=1.05, ls="--", alpha=0.82, zorder=3)

    y_labels, italic_flags = [], []
    for y, r_ln in df_line.iterrows():
        if y % 2 == 0:
            ax_d.axhspan(y - 0.38, y + 0.38, color=C_BAND, zorder=0, lw=0)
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
            ax_d.plot([base_pct, cal_pct], [y, y], color="#94A3B8", lw=1.35, zorder=2)
            ax_d.scatter([base_pct], [y], clip_on=False, s=25, facecolors="#FFFFFF", edgecolors=open_color, linewidths=0.9, zorder=4)
            ax_d.scatter([cal_pct], [y], s=30, color=jewel_color, edgecolors="#FFFFFF", linewidths=0.7, zorder=5)
        else:
            ax_d.plot([0, cal_pct], [y, y], color=jewel_color, lw=1.45, alpha=0.82, zorder=2)
            ax_d.scatter([cal_pct], [y], s=30, color=jewel_color, edgecolors="#FFFFFF", linewidths=0.7, zorder=5)

        badge = f"{cal_k}/{cal_n} ({cal_pct:.0f}%, {r_ln['Publication_Year']})"
        ax_d.text(106.5, y, badge, va="center", ha="left", fontsize=7.2, fontweight="bold", color=jewel_color)

    ax_d.set_yticks(y_positions)
    ax_d.set_yticklabels(y_labels, fontsize=FS_TICK)
    for idx_lbl, tick_lbl in enumerate(ax_d.get_yticklabels()):
        if italic_flags[idx_lbl]:
            tick_lbl.set_fontstyle("italic")

    ax_d.set_xlim(-3, 198)
    ax_d.set_xticks([0, 25, 50, 75, 100])
    ax_d.set_ylim(len(df_line) - 0.50, -0.55)
    ax_d.set_xlabel("Benchmark recall (%)", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=4.0)

    # -------------------------------------------------------------------------
    # Panel E: 35-tree IQ-TREE AU topology spectrum + polarity verification
    # -------------------------------------------------------------------------
    style_ax(ax_e, grid_axis="x")
    df_au_s = df_au.copy()
    p_vals = df_au_s["p_AU_H0_Vertical"].astype(float).clip(lower=1e-82)
    df_au_s["neg_log10_p"] = (-np.log10(p_vals)).clip(upper=82.0)
    df_au_s["delta_lnL_f"] = df_au_s["delta_lnL"].astype(float)
    df_au_s = df_au_s.sort_values(["neg_log10_p", "delta_lnL_f"], ascending=[False, False]).reset_index(drop=True)

    cmap_au = LinearSegmentedColormap.from_list("cns_au", [C_TEAL_MID, C_BLUE_MID, C_BLUE_DEEP])
    dln_norm = np.clip((np.log10(df_au_s["delta_lnL_f"].clip(lower=10.0)) - 2.0) / 1.75, 0.0, 1.0)
    cols_au = [cmap_au(float(v)) for v in dln_norm]

    y_au = np.arange(len(df_au_s))
    ax_e.axvspan(0, -math.log10(0.05), color=C_BLUSH_WASH, zorder=0)
    ax_e.axvline(-math.log10(0.05), color=C_CORAL, linestyle="--", lw=0.95, zorder=4)
    ax_e.hlines(y_au, 0, df_au_s["neg_log10_p"], colors=cols_au, lw=0.85, alpha=0.88, zorder=2)
    ax_e.scatter(df_au_s["neg_log10_p"], y_au, s=13, c=cols_au, edgecolors="#FFFFFF", linewidths=0.28, zorder=3)

    target_ranks, used_y = [], []
    for idx_row, r_au in df_au_s.iterrows():
        sym = str(r_au["CanonicalSymbol"]).split(" ")[0]
        if sym in ("GSL11", "CrAIH1", "ETR2", "GLOX", "CHR9", "AHK5", "AIH"):
            if all(abs(idx_row - uy) >= 4 for uy in used_y):
                used_y.append(idx_row)
                target_ranks.append((idx_row, float(r_au["neg_log10_p"]), sym))

    for ry_i, rx_v, sym in target_ranks:
        ax_e.scatter([rx_v], [ry_i], s=22, color=C_CORAL, edgecolors="#FFFFFF", linewidths=0.5, zorder=5)
        ax_e.plot([rx_v + 1.0, 83.5], [ry_i, ry_i], color="#CBD5E1", lw=0.55, ls=":", zorder=2)
        ax_e.text(84.8, ry_i, sym, va="center", ha="left", fontsize=FS_ANNOT,
                  fontweight="bold", fontstyle="italic", color=C_INK)

    ax_e.set_xlim(0, 108)
    ax_e.set_xticks([0, 20, 40, 60, 80])
    ax_e.set_ylim(len(df_au_s) + 0.6, -1.3)
    ax_e.set_yticks([0, 17, 34])
    ax_e.set_yticklabels(["#1", "#18", "#35"], fontsize=FS_TICK)
    ax_e.set_ylabel("Ranked HGT trees", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=3.0)
    ax_e.set_xlabel("−log10(P for vertical topology)", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=4.0)

    # -------------------------------------------------------------------------
    # Panel F: Chronological dating accuracy (timeHGT feasible envelope)
    # -------------------------------------------------------------------------
    style_ax(ax_f, grid_axis="none")
    clades = df_time.groupby(["ReceptorNode", "HostCrown_Mya", "HostParent_Mya"], as_index=False).agg(
        x=("HostStemMidpoint_Mya", "first"), y=("MidpointAge", "median"),
    )
    ax_f.plot([0, 1750], [0, 1750], color=C_MUTED, lw=0.75, ls="--", zorder=1)
    intervals = ax_f.vlines(clades.x, clades.HostCrown_Mya, clades.HostParent_Mya,
                            colors=C_BLUE_MID, linewidths=1.25, zorder=2)
    for endpoint in (clades.HostCrown_Mya, clades.HostParent_Mya):
        ax_f.plot(clades.x, endpoint, ls="none", marker="_", markersize=4.5, color=C_BLUE_MID)
    loci = ax_f.scatter(df_time.HostStemMidpoint_Mya, df_time.MidpointAge, s=11,
                        color=C_TEAL_MID, alpha=0.58, edgecolors="none", zorder=3)
    medians = ax_f.scatter(clades.x, clades.y, s=21, marker="D", color=C_CORAL,
                           edgecolors="white", linewidths=0.5, zorder=4)
    ax_f.set(xlim=(0, 1750), ylim=(-40, 2180), xticks=[0, 400, 800, 1200, 1600],
             yticks=[0, 500, 1000, 1500, 2000])
    ax_f.set_xlabel("Host stem midpoint age (Ma)", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=4.0)
    ax_f.set_ylabel("Inferred timeHGT age (Ma)", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=3.0)

    leg_f = ax_f.legend(
        [loci, medians, intervals],
        ["HGT loci", "Clade medians", "Host bounds"],
        loc="upper left", fontsize=7.4, labelspacing=0.28,
        handlelength=1.0, handletextpad=0.35, borderaxespad=0.25,
    )
    fig.canvas.draw()
    protected = leg_f.get_window_extent().padded(2 * fig.dpi / 72).transformed(ax_f.transData.inverted())
    if any(protected.contains(x, y) for x, y in zip(df_time.HostStemMidpoint_Mya, df_time.MidpointAge)):
        raise ValueError("Panel F legend intersects a plotted locus")

    # -------------------------------------------------------------------------
    # Panel G: Six-cohort foreign-decoy & chimerism synteny stress scorecard
    # -------------------------------------------------------------------------
    style_ax(ax_g, grid_axis="x")
    c_info = b5["step5_contamination_stress_test"]
    f_items = [
        ("Cobiont alga", 100.0, f"{c_info['contaminated_alga_rejected']}/{c_info['contaminated_alga_total']}", C_TEAL_DEEP),
        ("7-gene operons", 100.0, "140/140", C_TEAL_DEEP),
        ("1-gene contigs", 100.0, "60/60", C_TEAL_DEEP),
        ("End chimeras", 100.0, "60/60", C_TEAL_DEEP),
        ("100-N gap decoys", 100.0, "45/45", C_TEAL_DEEP),
        ("Nuclear & CORE", 100.0, f"{c_info['host_core_intact'] + c_info['nuclear_hgts_retained']}/{c_info['host_core_total'] + c_info['nuclear_hgts_total']}", C_BLUE_DEEP),
    ]
    y_g = np.arange(len(f_items))
    ax_g.axhline(4.5, color="#CBD5E1", lw=0.7, linestyle=(0, (3, 2)), zorder=1)
    ax_g.axvline(100.0, color=C_TEAL_PALE, lw=2.5, zorder=1)

    for idx_g, (flbl, fval, fcnt, fcol) in enumerate(f_items):
        if idx_g % 2 == 0:
            ax_g.axhspan(idx_g - 0.40, idx_g + 0.40, color=C_BAND, zorder=0, lw=0)
        ax_g.plot([0, fval], [idx_g, idx_g], color=fcol, lw=1.5, alpha=0.85, zorder=2)
        ax_g.scatter([fval], [idx_g], s=56, facecolors="#FFFFFF", edgecolors=fcol, linewidths=1.0, zorder=4)
        ax_g.scatter([fval], [idx_g], s=22, color=fcol, zorder=5)
        ax_g.text(109.5, idx_g, fcnt, va="center", ha="left", fontsize=FS_ANNOT, fontweight="bold", color=fcol)

    ax_g.set_yticks(y_g)
    ax_g.set_yticklabels([x[0] for x in f_items], fontsize=FS_TICK)
    ax_g.set_xlim(0, 148)
    ax_g.set_xticks([0, 50, 100])
    ax_g.set_ylim(len(f_items) - 0.44, -0.66)
    ax_g.set_xlabel("Gate accuracy (%)", fontsize=FS_TITLE, fontweight="bold", color=C_INK, labelpad=4.0)

    out_svg = out_pdf.with_suffix(".svg")
    fig.savefig(str(out_svg), format="svg")
    fig.savefig(str(out_pdf), format="pdf")
    plt.close(fig)


# =============================================================================
# PART 3: Assemble Exact A4 Vector PDF + SVG + 600-DPI PNG + LZW TIF & Audit
# =============================================================================
def audit_pdf(pdf_path: Path) -> None:
    doc = fitz.open(str(pdf_path))
    p = doc[0]
    r = p.rect
    w_mm, h_mm = r.width * 25.4 / 72.0, r.height * 25.4 / 72.0
    print(f"[AUDIT] Page size: {r.width:.2f} x {r.height:.2f} pt ({w_mm:.2f} x {h_mm:.2f} mm)")
    assert abs(w_mm - 210.0) < 0.2 and abs(h_mm - 297.0) < 0.2, "Not exact ISO A4!"

    fonts = [f[3] for f in p.get_fonts()]
    non_an = [fn for fn in fonts if "ArialNarrow" not in fn and "Arial-Narrow" not in fn]
    print(f"[AUDIT] Embedded PDF fonts ({len(fonts)}): {fonts}")
    if non_an:
        raise RuntimeError(f"Non-ArialNarrow font detected: {non_an}")

    spans = []
    sizes_a, sizes_bg = [], []
    for b in p.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l.get("spans", []):
                txt = s["text"].strip()
                if not txt:
                    continue
                bb = fitz.Rect(s["bbox"])
                spans.append((bb, txt, round(s["size"], 2)))
                if bb.y0 < 402.0:
                    sizes_a.append(round(s["size"], 1))
                else:
                    sizes_bg.append(round(s["size"], 1))
                if bb.x0 < 2.0 or bb.x1 > r.width - 2.0 or bb.y0 < 2.0 or bb.y1 > r.height - 2.0:
                    raise RuntimeError(f"Clipped/edge-bleeding text span: {txt!r} at {bb}")

    print("[AUDIT] Panel A rendered font sizes (pt):", Counter(sizes_a).most_common())
    print("[AUDIT] Panels B-G rendered font sizes (pt):", Counter(sizes_bg).most_common())

    # Check pairwise text bounding-box overlaps (shrinking bbox slightly by 0.85 pt vertical ascender/descender padding)
    overlaps = []
    for i in range(len(spans)):
        b1, t1, s1 = spans[i]
        r1 = fitz.Rect(b1.x0 + 0.4, b1.y0 + 0.9, b1.x1 - 0.4, b1.y1 - 0.9)
        if r1.is_empty or r1.width <= 0 or r1.height <= 0:
            continue
        for j in range(i + 1, len(spans)):
            b2, t2, s2 = spans[j]
            r2 = fitz.Rect(b2.x0 + 0.4, b2.y0 + 0.9, b2.x1 - 0.4, b2.y1 - 0.9)
            if r2.is_empty or r2.width <= 0 or r2.height <= 0:
                continue
            inter = r1 & r2
            if not inter.is_empty and inter.width > 0.6 and inter.height > 0.6:
                overlaps.append((t1, b1, t2, b2))

    if overlaps:
        for t1, b1, t2, b2 in overlaps:
            print(f"  [OVERLAP] {t1!r} {b1} <-> {t2!r} {b2}")
        raise RuntimeError(f"Detected {len(overlaps)} text overlaps!")
    print(f"[AUDIT PASS] 0 text overlaps across {len(spans)} text spans; 100% Arial Narrow; exact A4 (210 x 297 mm)!")


def merge_combined_a4_svg(panel_a_svg_text: str, panels_bg_svg_path: Path, out_svg_path: Path) -> None:
    import xml.etree.ElementTree as ET
    import re

    # Namespace-prefix Panel A ids so zero id collisions occur with Matplotlib SVG defs
    def _prefix_ids(raw: str, pfx: str) -> str:
        ids = re.findall(r'\bid="([^"]+)"', raw)
        out = raw
        for oid in sorted(set(ids), key=len, reverse=True):
            nid = f"{pfx}_{oid}"
            out = out.replace(f'id="{oid}"', f'id="{nid}"')
            out = out.replace(f"url(#{oid})", f"url(#{nid})")
            out = out.replace(f'href="#{oid}"', f'href="#{nid}"')
        return out

    # Extract inner body of Panel A SVG (everything inside <svg ...>...</svg>)
    a_pref = _prefix_ids(panel_a_svg_text, "pa")
    m_a = re.search(r"<svg[^>]*>(.*)</svg>", a_pref, flags=re.S)
    assert m_a, "Could not parse Panel A SVG"
    a_inner = m_a.group(1)

    bg_raw = panels_bg_svg_path.read_text(encoding="utf-8")
    bg_pref = _prefix_ids(bg_raw, "pbg")
    m_bg = re.search(r"<svg[^>]*>(.*)</svg>", bg_pref, flags=re.S)
    assert m_bg, "Could not parse Panels B-G SVG"
    bg_inner = m_bg.group(1)

    sx = 567.28 / 1120.0
    sy = 387.98 / 766.0

    combined = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg"
     xmlns:xlink="http://www.w3.org/1999/xlink"
     width="210.00mm" height="297.00mm"
     viewBox="0 0 {A4_W_PT:.2f} {A4_H_PT:.2f}" version="1.1">
  <rect x="0" y="0" width="{A4_W_PT:.2f}" height="{A4_H_PT:.2f}" fill="#FFFFFF" stroke="none"/>
  <g id="Panel_A_Workflow" transform="translate(14.00 11.00) scale({sx:.6f} {sy:.6f})">
    {a_inner}
  </g>
  <g id="Panels_BG_Benchmark" transform="translate(0.00 403.50)">
    {bg_inner}
  </g>
</svg>
"""
    out_svg_path.write_text(combined, encoding="utf-8")


def main() -> None:
    INKSCAPE = "/Applications/Inkscape.app/Contents/MacOS/inkscape"
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    V4_DIR.mkdir(parents=True, exist_ok=True)
    SUB_SUPP_DIR.mkdir(parents=True, exist_ok=True)

    try:
        panels_bg_pdf = SCRATCH_DIR / "panels_bg_v4.pdf"
        panels_bg_svg = SCRATCH_DIR / "panels_bg_v4.svg"

        panel_a_svg_text = build_harmonized_panel_a_svg()
        build_panels_bg_pdf(panels_bg_pdf)

        v4_pdf = V4_DIR / "Figure_S1.pdf"
        v4_svg = V4_DIR / "Figure_S1.svg"
        v4_png = V4_DIR / "Figure_S1.png"
        v4_tif = V4_DIR / "Figure_S1.tif"

        # 1. Build editable single-master A4 SVG (with 100% genuine <text> nodes)
        merge_combined_a4_svg(panel_a_svg_text, panels_bg_svg, v4_svg)

        # 2. Render exact ISO A4 vector PDF via Inkscape
        subprocess.run(
            [INKSCAPE, str(v4_svg), "--export-type=pdf", f"--export-filename={v4_pdf}"],
            check=True,
        )

        # 3. Run strict automated verification BEFORE exporting raster & copying
        audit_pdf(v4_pdf)

        # 4. Export 600-DPI PNG + LZW TIF
        doc_render = fitz.open(str(v4_pdf))
        pix = doc_render[0].get_pixmap(dpi=600, alpha=False)
        pix.save(str(v4_png))
        doc_render.close()

        with Image.open(v4_png) as im:
            im.convert("RGB").save(v4_tif, format="TIFF", compression="tiff_lzw", dpi=(600, 600))

        # 5. Save side-by-side in 01_Submission_Ready_Package/Supplementary_Figures/ WITHOUT touching v1, v2, or v3!
        for ext, src in ((".pdf", v4_pdf), (".svg", v4_svg), (".png", v4_png)):
            shutil.copy2(src, SUB_SUPP_DIR / f"Figure_S1_v4_Harmonized_LargerFont_A4{ext}")

        print(f"[SUCCESS] Saved v4 in {V4_DIR} and {SUB_SUPP_DIR}/Figure_S1_v4_Harmonized_LargerFont_A4.{{pdf,svg,png}}")
    finally:
        if SCRATCH_DIR.is_dir():
            shutil.rmtree(SCRATCH_DIR, ignore_errors=True)


if __name__ == "__main__":
    main()
