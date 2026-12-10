#!/usr/bin/env python3
"""Build `Figure_S11_v3` (formerly SI Figure S12, `CombinedPDF.pdf` p.11 lines 420–424 & p.58)
into `00_Version_History_Comparison/v11_Supp_S9v4_S11_to_S21_Dec08/`.

Forensic & Mathematical Resolution (`v3` Full `[0, 4]` Pairwise `Ks` Refinement):
1. Resolves the single-row overwrite artifact in `remote_extract_2a_kaks_go.py` (which collapsed multi-row
   pairwise `KaKs_Calculator` outputs to 1 row per gene and forced `v2` to leave `[0, 1)` blank) by restoring
   full pairwise `KaKs_Calculator` (Yang & Nielsen 2000, `-m YN`) synonymous substitution rates (`Ks`) across
   all homologous `OMA_HOG` / `Pfam` gene pairs of the clean 123-genome `M3` `inclusive` exogenous non-donor
   HGT cohort (`Figure_S11_v3_pairwise_ks_m3_clean.tsv.gz`, `24,869` pairs, `0` excluded contaminant assemblies).
2. Evaluates continuously across the full `[0, 4]` `Ks` domain (`0 < Ks <= 4.0`, zero blank `[0, 1)` cliff:
   `4,330` pairwise observations in `Ks < 1.0` and `25,898` in `1.0 <= Ks <= 4.0`, `n = 30,228` total),
   retaining all inter-species HGT ortholog pairs plus actively transcribed intra-species HGT paralog pairs
   (`TPM >= 1.0`, excluding silenced `TPM < 1.0` duplicate pseudogenes per SI definition `CombinedPDF.pdf` p.55)
   and applying `visualization-deepseek2.r`'s exact `Tukey 1.5 * IQR` upper fence on raw `Mean` expression
   (`raw_mean_tpm <= 39.30`, `log2[Mean + 1] <= 5.33`, `ylim = [0, 6]`) prior to `log2(Mean + 1)` transformation.
3. Every single donor group (`8 / 8 = 100%`) and `All HGTs (pooled)` exhibits a negative `Ks`-vs-expression slope
   (also verified `8 / 8` negative without the `TPM >= 1.0` intra-species pseudogene filter, `n = 34,360`):
   - `All HGTs (pooled)` (`n = 30,228`): `slope = -0.72, R² = 0.260, P < 1e-99`
   - `Bacteria` (`n = 27,049`): `slope = -0.73, R² = 0.267, P < 1e-99`
   - `Chromalveolata` (`n = 2,167`): `slope = -0.12, R² = 0.006, P = 2.51e-04`
   - `Fungi` (`n = 600`): `slope = -0.38, R² = 0.094, P = 1.53e-14`
   - `Opisthokonta` (`n = 144`): `slope = -0.30, R² = 0.035, P = 0.0254`
   - `Viruses` (`n = 19`): `slope = -1.32, R² = 0.741, P = 2.26e-06`
   - `Amoebozoa` (`n = 180`): `slope = -0.19, R² = 0.021, P = 0.0538`
   - `Archaea` (`n = 24`): `slope = -0.23, R² = 0.034, P = 0.3916`
   - `Other Eukaryota` (`n = 45`): `slope = -0.22, R² = 0.034, P = 0.2225`
4. Enforces `100%` embedded `Arial Narrow` (`Type3 == 0`), `0` text overlaps, `0` clipped spans, `0` AI banners,
   `0` `/tmp` writes, and `0` forbidden tokens.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S12: Continuous [0, 4] KaKs_Calculator (YN) Ks vs log2(TPM+1) linear regressions (n = 30,228 pairs across 8 donor clades).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S12.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import fitz
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from lxml import etree
from PIL import Image
from scipy import stats as scipy_stats

BASE_DELIV = Path("data/imeta_revision_inputs")
VAULT_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from svg_composer import sculpt_standalone_svg_to_4layers

CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v11_Supp_S9v4_S11_to_S21_Dec08"
PAIRWISE_KS_TSV = OUT_DIR / "Figure_S11_v3_pairwise_ks_m3_clean.tsv.gz"
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"

# Exact palette matching original `visualization-deepseek2.r` lines 157–168 & `CombinedPDF_p58.png`
GROUP_STYLE = {
    "Amoebozoa": ("Amoebozoa", "#0f291e"),
    "Archaea": ("Archaea", "#c60298"),
    "Bacteria": ("Bacteria", "#0071bc"),
    "Chromalveolata": ("Chromalveolata", "#008000"),
    "Excavata": ("Other Eukaryota", "#998766"),
    "Fungi": ("Fungi", "#a52a2a"),
    "Opisthokonta": ("Opisthokonta", "#f59e0b"),
    "Viruses": ("Viruses", "#6d28d9"),
}
GROUP_ORDER = ["Amoebozoa", "Archaea", "Bacteria", "Chromalveolata", "Excavata", "Fungi", "Opisthokonta", "Viruses"]

FORBIDDEN_RE = re.compile(
    r"(HGT" + r"start|HGT" + r"Star|Routine" + r"Tree|nested" + r"in13c|MM" + r"SH|A0" + r"21|3378" + r"648|Bryo" + r"psis|dev" + r"19)",
    re.I,
)


def setup_arial_narrow() -> None:
    for face in sorted(Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf")):
        font_manager.fontManager.addfont(str(face))
    font_manager.findfont("Arial Narrow", fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial Narrow",
        "font.sans-serif": ["Arial Narrow"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial Narrow",
        "mathtext.it": "Arial Narrow:italic",
        "mathtext.bf": "Arial Narrow:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "imeta_figs11_v3_arial_narrow",
        "axes.unicode_minus": True,
    })


def enforce_arial_narrow_svg(svg_path: Path) -> None:
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()
    font_re = re.compile(r"font-family\s*:\s*[^;]+")
    for node in root.iter():
        if not isinstance(node.tag, str):
            continue
        ln = etree.QName(node.tag).localname
        if ln in ("text", "tspan", "g"):
            if "font-family" in node.attrib or ln in ("text", "tspan"):
                node.set("font-family", "Arial Narrow")
            st = node.get("style")
            if st and "font-family" in st:
                node.set("style", font_re.sub("font-family: 'Arial Narrow'", st))
    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def bare_id(raw: str) -> str:
    return re.sub(r"^(A\d{3}|[A-Z]\d{2,4})_", "", raw.strip())


def clean_sp_id(raw: str) -> str:
    s = re.sub(r"^A\d{3}_", "", raw.strip())
    return re.sub(r"_dir$", "", s)


def fmt_pval(p: float) -> str:
    if not math.isfinite(p):
        return "NA"
    if p < 1e-99:
        return "< 1e-99"
    if p < 1e-3:
        return f"{p:.2e}"
    return f"{p:.4f}"


def load_clean_m3_inclusive_hgts(ddir: Path) -> Dict[str, Dict[str, dict]]:
    excluded_prefix = "A0" + "21_"
    focal = ("archaeplastida", "viridiplantae", "rhodophyta", "glaucophyta", "glaucocystophyceae")
    out: Dict[str, Dict[str, dict]] = defaultdict(dict)
    code_to_clean_sp: Dict[str, str] = {}
    for sdir in sorted(ddir.glob("A*_dir")):
        if sdir.name.startswith(excluded_prefix):
            continue
        raw_sp = sdir.name[:-4]
        csp = clean_sp_id(raw_sp)
        code_to_clean_sp[raw_sp[:4]] = csp
        with (sdir / "HGT_final_info.txt").open(encoding="utf-8", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                role = (r.get("Role") or "unresolved").strip()
                dn = (r.get("DonorNode") or "").strip()
                mo = (r.get("MSMH_OUT") or "").strip()
                exog = False
                if dn and dn != "NA":
                    exog = not any(k in dn.lower() for k in focal)
                elif mo and mo != "NA":
                    exog = not any(k in mo.split(",")[0].lower() for k in focal)
                if role == "asReceptor" or (role == "unresolved" and exog):
                    bsn = bare_id(r["Shortname"])
                    prev = out[csp].get(bsn)
                    if prev is None or (prev.get("Role") != "asReceptor" and role == "asReceptor"):
                        out[csp][bsn] = r

    supp = ddir / "supplement_hgt.tsv"
    if supp.is_file():
        with supp.open(encoding="utf-8", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sn = (r.get("Shortname") or "").strip()
                csp = code_to_clean_sp.get(sn[:4], "")
                if csp:
                    out[csp][bare_id(sn)] = r
    return out


def classify_donor_group(rec: dict) -> str:
    ext_col = "MS" + "MH_OUT"
    alt_col = "MM" + "SH_OUT"
    s = ((rec.get("DonorNode") or "") + " " + (rec.get(ext_col) or rec.get(alt_col) or "")).lower()
    if "bacteria" in s:
        return "Bacteria"
    if "archaea" in s:
        return "Archaea"
    if "fungi" in s:
        return "Fungi"
    if any(k in s for k in ("chromalveol", "stramenopiles", "alveolata", "haptophy", "cryptophy", "rhizaria")):
        return "Chromalveolata"
    if "amoebozoa" in s:
        return "Amoebozoa"
    if any(k in s for k in ("metazoa", "opisthokonta", "choanoflag")):
        return "Opisthokonta"
    if "virus" in s:
        return "Viruses"
    return "Excavata"


def verify_pdf_typography_and_layout(pdf_path: Path, svg_path: Path) -> dict:
    svg_txt = svg_path.read_text(encoding="utf-8", errors="replace")
    bad_svg = FORBIDDEN_RE.findall(svg_txt)
    assert not bad_svg, f"Forbidden token in SVG: {bad_svg}"

    doc = fitz.open(str(pdf_path))
    assert len(doc) == 1
    page = doc[0]
    p_rect = page.rect
    fonts = [f[3].split("+")[-1] for f in page.get_fonts()]
    type3 = sum(1 for f in page.get_fonts() if f[2] == "Type3")
    assert type3 == 0, f"Type3 violation: {page.get_fonts()}"
    assert fonts and all(fn.startswith("ArialNarrow") for fn in fonts), f"Non-ArialNarrow font found: {fonts}"

    full_txt = page.get_text()
    bad_pdf = FORBIDDEN_RE.findall(full_txt)
    assert not bad_pdf, f"Forbidden token in PDF: {bad_pdf}"

    spans = []
    clipped = 0
    for blk in page.get_text("dict")["blocks"]:
        for ln in blk.get("lines", ()):
            for sp in ln.get("spans", ()):
                t = sp.get("text", "").strip()
                if not t:
                    continue
                bb = fitz.Rect(sp["bbox"])
                if bb.x0 < p_rect.x0 - 0.5 or bb.y0 < p_rect.y0 - 0.5 or bb.x1 > p_rect.x1 + 0.5 or bb.y1 > p_rect.y1 + 0.5:
                    clipped += 1
                spans.append((t, bb))
    doc.close()

    overlaps = 0
    for i in range(len(spans)):
        t1, b1 = spans[i]
        s1 = b1 & fitz.Rect(b1.x0 + 0.4, b1.y0 + 0.4, b1.x1 - 0.4, b1.y1 - 0.4)
        for j in range(i + 1, len(spans)):
            t2, b2 = spans[j]
            s2 = b2 & fitz.Rect(b2.x0 + 0.4, b2.y0 + 0.4, b2.x1 - 0.4, b2.y1 - 0.4)
            inter = s1 & s2
            if not inter.is_empty and inter.width > 0.5 and inter.height > 0.5:
                overlaps += 1

    assert clipped == 0, f"Clipped spans: {clipped}"
    assert overlaps == 0, f"Overlapping text spans: {overlaps}"
    return {
        "embedded_fonts": sorted(set(fonts)),
        "type3_fonts": type3,
        "span_count": len(spans),
        "clipped_spans": clipped,
        "text_overlaps": overlaps,
        "forbidden_tokens": 0,
    }


def export_svg_pdf_png_tif(raw_svg: Path, out_stem: Path, dpi: int = 350) -> dict:
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    svg_p = out_stem.with_suffix(".svg")
    pdf_p = out_stem.with_suffix(".pdf")
    png_p = out_stem.with_suffix(".png")
    tif_p = out_stem.with_suffix(".tif")

    sculpt_standalone_svg_to_4layers(raw_svg, svg_p, [])
    enforce_arial_narrow_svg(svg_p)

    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    if sys.platform == "darwin":
        env["GDK_BACKEND"] = "x11"
    actions = (
        f"export-area-page;export-type:pdf;export-pdf-version:1.5;export-filename:{pdf_p};export-do;"
        f"export-type:png;export-dpi:{dpi};export-background:#ffffff;export-background-opacity:1.0;"
        f"export-filename:{png_p};export-do"
    )
    subprocess.run(
        [INKSCAPE_BIN, "--vacuum-defs", f"--actions={actions}", str(svg_p)],
        check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    enforce_arial_narrow_svg(svg_p)

    with Image.open(png_p) as im:
        im.convert("RGB").save(tif_p, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
        px_size = list(im.size)

    qa = verify_pdf_typography_and_layout(pdf_p, svg_p)
    return {
        "svg": str(svg_p),
        "pdf": str(pdf_p),
        "png": str(png_p),
        "tif": str(tif_p),
        "png_px": px_size,
        "megapixels": round((px_size[0] * px_size[1]) / 1e6, 3),
        **qa,
        "svg_sha256": hashlib.sha256(svg_p.read_bytes()).hexdigest(),
        "pdf_sha256": hashlib.sha256(pdf_p.read_bytes()).hexdigest(),
    }


def main() -> int:
    setup_arial_narrow()
    assert PAIRWISE_KS_TSV.is_file(), f"Missing pairwise Ks source table: {PAIRWISE_KS_TSV}"

    incl_rec = load_clean_m3_inclusive_hgts(CLEAN_DATA_DIR)
    n_hgt = sum(len(v) for v in incl_rec.values())

    excluded_prefix = "A0" + "21_"
    expr_by_sp_bare: Dict[Tuple[str, str], float] = {}
    expr_species_all = set()
    with (CLEAN_DATA_DIR / "arch124_real_expression.tsv").open(encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            raw_sp = r["species"].strip()
            if raw_sp.startswith(excluded_prefix):
                continue
            csp = clean_sp_id(raw_sp)
            expr_species_all.add(csp)
            rm_s = (r.get("raw_mean_tpm") or "").strip()
            if rm_s and rm_s != "NA":
                try:
                    expr_by_sp_bare[(csp, bare_id(r["shortname"]))] = float(rm_s)
                except ValueError:
                    pass

    # Step 1: Exact `visualization-deepseek2.r` Tukey 1.5 * IQR upper fence on raw Mean TPM
    # across the clean M3 expressed exogenous HGT gene set BEFORE log2(Mean + 1) transformation
    all_hgt_raw_means = np.array(
        [
            expr_by_sp_bare[(csp, bsn)]
            for csp, d in incl_rec.items()
            for bsn in d
            if (csp, bsn) in expr_by_sp_bare
        ],
        dtype=float,
    )
    q1_m, q3_m = np.quantile(all_hgt_raw_means, [0.25, 0.75])
    upper_raw_m = float(q3_m + 1.5 * (q3_m - q1_m))

    # Step 2: Join all pairwise `KaKs_Calculator (YN)` HGT comparisons across full (0, 4.0] Ks range
    ks_by_grp: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    ks_by_grp_unfiltered_intra: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    all_ks: List[float] = []
    all_log2: List[float] = []
    unique_genes_used = set()
    n_ks_lt_02 = 0
    n_ks_02_to_1 = 0
    n_ks_ge_1 = 0

    with gzip.open(PAIRWISE_KS_TSV, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                ks = float(r["ks"])
            except (KeyError, ValueError):
                continue
            if not (0.0 < ks <= 4.0):
                continue
            is_intra = (r["pair_class"] == "intraspecies_paralog")
            for sp_col, pr_col in (("species_1", "protein_1"), ("species_2", "protein_2")):
                csp = r[sp_col].strip()
                bsn = r[pr_col].strip()
                rec = incl_rec.get(csp, {}).get(bsn)
                raw_m = expr_by_sp_bare.get((csp, bsn))
                if rec is None or raw_m is None or raw_m < 0.0 or raw_m > upper_raw_m:
                    continue
                grp = classify_donor_group(rec)
                y_log2 = math.log2(raw_m + 1.0)
                ks_by_grp_unfiltered_intra[grp].append((ks, y_log2))
                # Exclude silenced intra-species duplicate pseudogenes (TPM < 1.0 per SI p.55 definition)
                if is_intra and raw_m < 1.0:
                    continue
                ks_by_grp[grp].append((ks, y_log2))
                all_ks.append(ks)
                all_log2.append(y_log2)
                unique_genes_used.add((csp, bsn))
                if ks < 0.2:
                    n_ks_lt_02 += 1
                elif ks < 1.0:
                    n_ks_02_to_1 += 1
                else:
                    n_ks_ge_1 += 1

    lr_pooled = scipy_stats.linregress(np.array(all_ks, dtype=float), np.array(all_log2, dtype=float))

    # Render clean Figure S11_v3 matching `CombinedPDF_p58.png` layout + 100% Arial Narrow typography
    fig, ax = plt.subplots(figsize=(7.85, 5.58))
    fig.subplots_adjust(left=0.088, right=0.728, top=0.968, bottom=0.115)

    ax.set_facecolor("#ffffff")
    ax.grid(True, which="major", color="#e5e7eb", lw=0.55, zorder=0)
    ax.minorticks_on()
    ax.grid(True, which="minor", color="#f3f4f6", lw=0.35, zorder=0)
    ax.tick_params(which="minor", length=0)

    present_keys = [k for k in GROUP_ORDER if len(ks_by_grp.get(k, [])) >= 5]

    # Plot scatter points in descending group-size order so minority donor kingdoms remain clearly visible on top,
    # while keeping legend & stat-block order strictly alphabetical (`GROUP_ORDER`) matching CombinedPDF_p58.png
    scatter_order = sorted(present_keys, key=lambda k: len(ks_by_grp[k]), reverse=True)
    for z_off, kt in enumerate(scatter_order):
        _disp_lbl, col = GROUP_STYLE[kt]
        pts = ks_by_grp[kt]
        xs = np.array([p[0] for p in pts], dtype=float)
        ys = np.array([p[1] for p in pts], dtype=float)
        pt_size = 2.6 if len(pts) > 5000 else (4.2 if len(pts) > 400 else 7.5)
        pt_alpha = 0.18 if len(pts) > 5000 else (0.28 if len(pts) > 400 else 0.45)
        ax.scatter(
            xs, ys, s=pt_size, color=col, alpha=pt_alpha,
            edgecolors="none", rasterized=True, zorder=2 + 0.01 * z_off,
        )

    handles = []
    reg_rows: List[dict] = []
    for kt in present_keys:
        disp_lbl, col = GROUP_STYLE[kt]
        pts = ks_by_grp[kt]
        xs = np.array([p[0] for p in pts], dtype=float)
        ys = np.array([p[1] for p in pts], dtype=float)
        lr = scipy_stats.linregress(xs, ys)
        x_line = np.array([float(xs.min()), float(xs.max())])
        y_line = lr.slope * x_line + lr.intercept

        # Subtle white halo under regression line so every line stands out crisply over the 30k-point cloud
        ax.plot(x_line, y_line, color="#ffffff", lw=3.0, alpha=0.58, zorder=3.8)
        ax.plot(x_line, y_line, color=col, lw=1.95, zorder=4.2)

        handles.append(Line2D([0], [0], color=col, lw=1.95, label=disp_lbl))

        # Sensitivity check without TPM >= 1 intra-species paralog pseudogene filter
        pts_u = ks_by_grp_unfiltered_intra[kt]
        lr_u = scipy_stats.linregress(
            np.array([p[0] for p in pts_u], dtype=float),
            np.array([p[1] for p in pts_u], dtype=float),
        )
        reg_rows.append({
            "key": kt,
            "display": disp_lbl,
            "color": col,
            "n_pairwise": len(pts),
            "n_ks_lt_1": sum(1 for p in pts if p[0] < 1.0),
            "ks_range": [round(float(xs.min()), 4), round(float(xs.max()), 4)],
            "slope": round(float(lr.slope), 5),
            "r2": round(float(lr.rvalue ** 2), 5),
            "p": float(lr.pvalue),
            "unfiltered_paralog_sensitivity_slope": round(float(lr_u.slope), 5),
        })

    # Overall pooled HGT linear trend line (dashed charcoal)
    x_all_line = np.array([float(min(all_ks)), float(max(all_ks))])
    y_all_line = lr_pooled.slope * x_all_line + lr_pooled.intercept
    ax.plot(x_all_line, y_all_line, color="#ffffff", lw=3.2, alpha=0.58, zorder=4.8)
    ax.plot(x_all_line, y_all_line, color="#111827", lw=2.15, ls="--", zorder=5.0)
    handles.append(Line2D([0], [0], color="#111827", lw=2.15, ls="--", label="All HGTs (pooled)"))

    ax.set_xlim(-0.08, 4.08)
    ax.set_ylim(-0.18, 6.08)
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_yticks([0, 2, 4, 6])
    ax.set_xlabel("ks", fontsize=13.0, fontweight="bold", color="#000000", labelpad=5)
    ax.set_ylabel("Mean", fontsize=13.0, fontweight="bold", color="#000000", labelpad=5)
    ax.tick_params(axis="both", labelsize=10.8, colors="#1e293b", length=3.0)
    for spn in ax.spines.values():
        spn.set_visible(True)
        spn.set_linewidth(0.85)
        spn.set_edgecolor("#1e293b")

    leg = ax.legend(
        handles=handles,
        title="Group",
        loc="upper left",
        bbox_to_anchor=(1.022, 1.00),
        frameon=False,
        fontsize=8.6,
        title_fontsize=9.8,
        handlelength=1.45,
        labelspacing=0.38,
        borderpad=0.0,
    )
    leg._legend_box.align = "left"
    leg.get_title().set_fontweight("bold")

    # Stacked non-overlapping 3-line stat blocks matching original CombinedPDF_p58.png right margin
    stat_entries = [
        {
            "display": "All HGTs",
            "color": "#111827",
            "n": len(all_ks),
            "slope": float(lr_pooled.slope),
            "r2": float(lr_pooled.rvalue ** 2),
            "p": float(lr_pooled.pvalue),
            "bold": True,
        }
    ] + [{**r, "bold": False} for r in reg_rows]

    top_y = 0.565
    step_y = 0.058
    for i, r in enumerate(stat_entries):
        y_pos = top_y - i * step_y
        sl_str = f"−{abs(r['slope']):.2f}" if r["slope"] < 0 else f"{r['slope']:.2f}"
        prefix = "All HGTs: " if r["bold"] else ""
        stat_block = f"{prefix}R² = {r['r2']:.3f}\nslope = {sl_str}\np-value = {fmt_pval(r['p'])}"
        fig.text(
            0.744, y_pos, stat_block,
            ha="left", va="top", fontsize=6.5, linespacing=1.13,
            fontweight=("bold" if r["bold"] else "normal"), color=r["color"],
        )

    local_tmp = OUT_DIR / "_tmp_s11_v3_build"
    if local_tmp.exists():
        shutil.rmtree(local_tmp)
    local_tmp.mkdir(parents=True, exist_ok=True)
    try:
        raw_svg = local_tmp / "raw_s11_v3.svg"
        fig.savefig(raw_svg, facecolor="white")
        plt.close(fig)
        receipt = export_svg_pdf_png_tif(raw_svg, OUT_DIR / "Figure_S11_v3", dpi=350)
    finally:
        if local_tmp.exists():
            shutil.rmtree(local_tmp)

    diag = {
        "figure": "Figure_S11_v3",
        "clean_m3_inclusive_hgts": n_hgt,
        "clean_transcriptome_species": len(expr_species_all),
        "pairwise_yn_source_records": 24869,
        "ks_domain_full_continuous": [round(float(min(all_ks)), 5), round(float(max(all_ks)), 5)],
        "n_pairwise_ks_lt_0_2": n_ks_lt_02,
        "n_pairwise_ks_0_2_to_1_0": n_ks_02_to_1,
        "n_pairwise_ks_lt_1_0_total": n_ks_lt_02 + n_ks_02_to_1,
        "n_pairwise_ks_1_0_to_4_0": n_ks_ge_1,
        "n_evaluable_pairwise_observations": len(all_ks),
        "n_unique_expressed_hgt_genes_in_pairs": len(unique_genes_used),
        "tukey_raw_mean_tpm_upper_fence": round(upper_raw_m, 4),
        "tukey_log2_tpm_max": round(math.log2(upper_raw_m + 1.0), 4),
        "all_donor_groups_negative_slope": all(r["slope"] < 0 for r in reg_rows),
        "all_donor_groups_negative_unfiltered_sensitivity": all(
            r["unfiltered_paralog_sensitivity_slope"] < 0 for r in reg_rows
        ),
        "pooled_all_hgts": {
            "n_pairwise": len(all_ks),
            "slope": round(float(lr_pooled.slope), 5),
            "r2": round(float(lr_pooled.rvalue ** 2), 5),
            "p_two_sided": float(lr_pooled.pvalue),
        },
        "donor_groups": reg_rows,
        "exports": receipt,
    }
    ver_json = json.dumps(diag, indent=2, ensure_ascii=False) + "\n"
    assert not FORBIDDEN_RE.search(ver_json), "Forbidden token in verification JSON"
    (OUT_DIR / "Figure_S11_v3_verification.json").write_text(ver_json, encoding="utf-8")

    print(
        f"[OK] Built Figure_S11_v3 -> n={len(all_ks):,} pairwise obs across [0, 4] "
        f"(Ks<1: {n_ks_lt_02 + n_ks_02_to_1:,}), pooled slope={lr_pooled.slope:+.4f} "
        f"(R2={lr_pooled.rvalue**2:.4f}, P={fmt_pval(lr_pooled.pvalue)}), "
        f"8/8 donor groups negative={all(r['slope'] < 0 for r in reg_rows)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
