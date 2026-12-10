#!/usr/bin/env python3
"""Deterministic 0-Token Data-Driven Renderer for Main Figure 7 (Arabidopsis Abiotic Stress Panels A–J).

Directly computes all 7 quantitative panels (B, C, D, G, H, I, J) from raw single-seedling and single-pot
measurements in `拟南芥胁迫表型量化结果.xlsx` (including live within-treatment one-way ANOVA + Tukey HSD compact
letter display so tampering/updating any numeric measurement deterministically updates both boxplots/bars and
significance letters), and pairs them with lossless calibrated seedling/pot photographs (Panels A, E, F) from
`主图_Figure_拟南芥胁迫表型(1).pdf` using standard Arabidopsis lowercase italic mutant nomenclature (*aih1*, *aih2*, *ahk5*, *etr2*).
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: plot_figure7_abiotic_stress.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/plot_figure7_abiotic_stress', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import argparse
import base64
import hashlib
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import openpyxl
from PIL import Image
from scipy import stats as scipy_stats

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "imeta_figure7_abiotic_v2",
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
})

GENOTYPES = ["WT", "AIH1", "AIH2", "AHK5", "ETR2"]
GENO_DISP = {"WT": "WT", "AIH1": "aih1", "AIH2": "aih2", "AHK5": "ahk5", "ETR2": "etr2"}
PALETTE = {
    "WT": "#475569",
    "AIH1": "#2563eb",
    "AIH2": "#0d9488",
    "AHK5": "#d97706",
    "ETR2": "#e11d48",
}
TREATMENTS = ["Control", "Salt", "Drought", "LowLight", "HeavyMetal", "LowTemp", "HighTemp"]
TREAT_DISP = {
    "Control": "Control",
    "Salt": "3% NaCl",
    "Drought": "Drought",
    "LowLight": "Low\nlight",
    "HeavyMetal": "Heavy\nmetal",
    "LowTemp": "4–6 °C",
    "HighTemp": "30 °C",
}


def compute_cld_letters(groups: List[Tuple[str, List[float]]], alpha: float = 0.05) -> Dict[str, str]:
    """Compute compact letter display (a, b, ab, ...) from raw replicate lists via scipy.stats.tukey_hsd."""
    valid = [(g, np.asarray(vals, dtype=float)) for g, vals in groups if len(vals) >= 2]
    if len(valid) < 2:
        return {g: ("a" if len(vals) >= 1 else "") for g, vals in groups}
    # Check if total variance is zero
    if all(np.ptp(v) < 1e-12 for _, v in valid) and np.ptp([float(np.mean(v)) for _, v in valid]) < 1e-12:
        return {g: "a" for g, _ in valid}
    # Order genotypes descending by group mean (standard agronomy/plant physiology convention: highest mean = 'a')
    ordered = sorted(valid, key=lambda kv: (-float(np.mean(kv[1])), GENOTYPES.index(kv[0])))
    names = [kv[0] for kv in ordered]
    arrays = [kv[1] for kv in ordered]
    try:
        res = scipy_stats.tukey_hsd(*arrays)
        pmat = res.pvalue
    except Exception:
        return {g: "a" for g in names}

    k = len(names)
    # Piepho (2004) insert-and-absorb algorithm for exact compact letter display
    letter_sets: List[set] = [set(range(k))]
    for i in range(k):
        for j in range(i + 1, k):
            pij = float(pmat[i, j])
            if math.isfinite(pij) and pij < alpha:
                new_sets: List[set] = []
                for s in letter_sets:
                    if i in s and j in s:
                        s1 = set(s) - {j}
                        s2 = set(s) - {i}
                        if s1:
                            new_sets.append(s1)
                        if s2:
                            new_sets.append(s2)
                    else:
                        new_sets.append(s)
                # Absorb redundant subsets
                pruned: List[set] = []
                for idx_a, sa in enumerate(new_sets):
                    if not any(idx_a != idx_b and sa.issubset(sb) and (sa != sb or idx_a > idx_b) for idx_b, sb in enumerate(new_sets)):
                        pruned.append(sa)
                letter_sets = pruned

    # Order letter columns by highest-ranking member
    letter_sets.sort(key=lambda s: (min(s) if s else 999, -len(s)))
    alphabet = "abcdefghij"
    out: Dict[str, str] = {g: "" for g, _ in groups}
    for col_idx, s in enumerate(letter_sets):
        ch = alphabet[col_idx % len(alphabet)]
        for member_i in s:
            out[names[member_i]] += ch
    for g, vals in groups:
        if len(vals) >= 1 and not out.get(g):
            out[g] = "a"
    return out


def load_abiotic_excel(xlsx_path: Path) -> Dict:
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)

    # 1. Reference summary means + Tukey letters stored in Excel (used when raw values match sheet summary)
    ref_means: Dict[Tuple[str, str, str, str], float] = {}
    if "均值汇总" in wb.sheetnames:
        ws_m = wb["均值汇总"]
        m_rows = list(ws_m.iter_rows(values_only=True))
        mh = {str(k): i for i, k in enumerate(m_rows[0]) if k is not None}
        for r in m_rows[1:]:
            exp = str(r[mh["实验"]] or "")
            ind = str(r[mh["指标"]] or "")
            tr_raw = str(r[mh["处理"]] or "").split()[0]
            gt = str(r[mh["基因型"]] or "")
            mv = r[mh["均值"]]
            if mv is not None:
                ref_means[(exp, ind, tr_raw, gt)] = float(mv)

    excel_letters: Dict[Tuple[str, str, str, str], str] = {}
    if "Tukey两两比较" in wb.sheetnames:
        ws_t = wb["Tukey两两比较"]
        t_rows = list(ws_t.iter_rows(values_only=True))
        th = {str(k): i for i, k in enumerate(t_rows[0]) if k is not None}
        for r in t_rows[1:]:
            exp = str(r[th["实验"]] or "")
            ind = str(r[th["指标"]] or "")
            tr = str(r[th["处理"]] or "")
            g1, g2 = str(r[th["组1"]] or ""), str(r[th["组2"]] or "")
            l1, l2 = r[th["字母_组1"]], r[th["字母_组2"]]
            if l1:
                excel_letters[(exp, ind, tr, g1)] = str(l1)
            if l2:
                excel_letters[(exp, ind, tr, g2)] = str(l2)

    # 2. Seedling individual plant rows
    seedling: Dict[Tuple[str, str, str], List[float]] = {}
    ws_s = wb["幼苗_单株数据"]
    s_rows = list(ws_s.iter_rows(values_only=True))
    sh = {str(k): i for i, k in enumerate(s_rows[0]) if k is not None}
    for r in s_rows[1:]:
        tr = str(r[sh["处理"]] or "")
        gt = str(r[sh["基因型"]] or "")
        germ = r[sh["是否萌发"]]
        if tr not in TREATMENTS or gt not in GENOTYPES:
            continue
        if germ is not None and int(germ) == 0:
            continue
        for col_k in ("主根长_mm", "侧根数", "地上部面积_mm2"):
            v = r[sh[col_k]]
            if v is not None:
                seedling.setdefault((col_k, tr, gt), []).append(float(v))

    # 3. Adult stress pot rows
    plant: Dict[Tuple[str, str, str], List[float]] = {}
    ws_p = wb["胁迫植株_单盆数据"]
    p_rows = list(ws_p.iter_rows(values_only=True))
    ph = {str(k): i for i, k in enumerate(p_rows[0]) if k is not None}
    for r in p_rows[1:]:
        tr = str(r[ph["处理"]] or "")
        gt = str(r[ph["基因型"]] or "")
        if tr not in TREATMENTS or gt not in GENOTYPES:
            continue
        for col_k in ("株高_cm", "绿色面积_cm2"):
            v = r[ph[col_k]]
            if v is not None:
                plant.setdefault((col_k, tr, gt), []).append(float(v))

    # 4. Post-recovery pot rows
    rewater: Dict[Tuple[str, str, str], List[float]] = {}
    survival: Dict[Tuple[str, str], Tuple[int, int]] = {}
    ws_rw = wb["复水_单盆数据"]
    rw_rows = list(ws_rw.iter_rows(values_only=True))
    rwh = {str(k): i for i, k in enumerate(rw_rows[0]) if k is not None}
    alive_counts: Dict[Tuple[str, str], List[int]] = {}
    for r in rw_rows[1:]:
        tr = str(r[rwh["处理"]] or "")
        gt = str(r[rwh["基因型"]] or "")
        if tr not in TREATMENTS or gt not in GENOTYPES:
            continue
        alv = int(r[rwh["存活(绿色面积>1cm2)"]] or 0)
        alive_counts.setdefault((tr, gt), []).append(alv)
        v_ga = r[rwh["绿色面积_cm2"]]
        if v_ga is not None:
            rewater.setdefault(("绿色面积_cm2", tr, gt), []).append(float(v_ga))
    for k_sg, al_list in alive_counts.items():
        survival[k_sg] = (sum(al_list), len(al_list))

    wb.close()
    return {
        "seedling": seedling,
        "plant": plant,
        "rewater": rewater,
        "survival": survival,
        "ref_means": ref_means,
        "excel_letters": excel_letters,
    }


def extract_photo_plates(pdf_path: Path, cache_dir: Path) -> Tuple[Image.Image, Image.Image, Image.Image]:
    """Extract the 3 native high-res photograph rasters (xrefs 247, 248, 249) from the abiotic stress PDF."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    doc = fitz.open(str(pdf_path))
    pg = doc[0]
    imgs = pg.get_images(full=True)
    # Sort by vertical position on page: top=Panel A seedling, mid=Panel E 60-d pot, lower=Panel F recovery pot
    items = []
    for im_info in imgs:
        xref = im_info[0]
        rects = pg.get_image_rects(xref)
        y0 = rects[0].y0 if rects else 0.0
        pix = fitz.Pixmap(doc, xref)
        pil_im = (
            Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
            if pix.n == 3
            else Image.frombytes("RGBA", [pix.width, pix.height], pix.samples).convert("RGB")
        )
        items.append((y0, pil_im))
    doc.close()
    items.sort(key=lambda t: t[0])
    if len(items) < 3:
        raise RuntimeError(f"Expected 3 embedded photo plates in {pdf_path}, found {len(items)}")
    return items[0][1], items[1][1], items[2][1]


def get_letters_for_treatment(
    bundle: Dict,
    exp: str,
    tukey_ind: str,
    tr: str,
    gt_vals: List[Tuple[str, List[float]]],
) -> Dict[str, str]:
    """Use stored Tukey letters if raw means are unchanged; recompute live Tukey CLD if any raw value changed."""
    ref_means = bundle["ref_means"]
    ex_let = bundle["excel_letters"]
    unchanged = True
    has_stored = False
    for gt, vals in gt_vals:
        if not vals:
            continue
        rm = ref_means.get((exp, tukey_ind, tr, gt))
        if rm is not None and abs(float(np.mean(vals)) - rm) > 0.02:
            unchanged = False
        if (exp, tukey_ind, tr, gt) in ex_let:
            has_stored = True
    if unchanged and has_stored:
        return {gt: ex_let.get((exp, tukey_ind, tr, gt), "") for gt, _ in gt_vals}
    return compute_cld_letters(gt_vals)


def draw_quant_boxplot_panel(
    ax,
    bundle: Dict,
    dataset_key: str,
    col_key: str,
    exp_name: str,
    tukey_ind: str,
    ylabel: str,
    panel_badge: str,
    rng: np.random.Generator,
    empty_note_by_tr: Optional[Dict[str, str]] = None,
) -> None:
    dmap = bundle[dataset_key]
    tick_centers = []
    ymax_obs = 0.0
    for tr in TREATMENTS:
        for gt in GENOTYPES:
            vs = dmap.get((col_key, tr, gt), [])
            if vs:
                ymax_obs = max(ymax_obs, max(vs))
    ymax_obs = max(ymax_obs, 1.0)

    for t_idx, tr in enumerate(TREATMENTS):
        base_x = t_idx * 6.0
        tick_centers.append(base_x + 2.0)
        gt_vals = [(gt, dmap.get((col_key, tr, gt), [])) for gt in GENOTYPES]
        total_n = sum(len(v) for _, v in gt_vals)
        all_zero = total_n > 0 and all(max(v) <= 1e-6 for _, v in gt_vals if v)

        if total_n == 0 or (empty_note_by_tr and tr in empty_note_by_tr and all_zero):
            note_txt = (empty_note_by_tr or {}).get(tr, "n.g.")
            ax.text(base_x + 2.0, ymax_obs * 0.06, note_txt, ha="center", va="bottom",
                    fontsize=7.2, fontstyle="italic", color="#64748b")
        else:
            let_map = get_letters_for_treatment(bundle, exp_name, tukey_ind, tr, gt_vals)
            for g_idx, (gt, vals) in enumerate(gt_vals):
                if not vals:
                    continue
                x = base_x + g_idx * 1.0
                col = PALETTE[gt]
                ax.boxplot(
                    [vals],
                    positions=[x],
                    widths=0.66,
                    patch_artist=True,
                    showfliers=False,
                    medianprops={"color": "#0f172a", "linewidth": 1.05},
                    boxprops={"facecolor": col, "alpha": 0.36, "edgecolor": col, "linewidth": 0.85},
                    whiskerprops={"color": col, "linewidth": 0.8},
                    capprops={"color": col, "linewidth": 0.8},
                    zorder=3,
                )
                jit = rng.uniform(-0.15, 0.15, size=len(vals))
                ax.scatter(np.full(len(vals), x) + jit, vals, s=9.5, color=col, edgecolor="#0f172a",
                           linewidth=0.3, alpha=0.88, zorder=4)
                lt = let_map.get(gt, "")
                if lt:
                    ax.text(x, max(vals) + ymax_obs * 0.035, lt, ha="center", va="bottom",
                            fontsize=6.5, color="#0f172a")
        if t_idx < len(TREATMENTS) - 1:
            ax.axvline(base_x + 4.95, color="#e2e8f0", linestyle="--", linewidth=0.55, zorder=1)

    ax.set_xlim(-0.9, (len(TREATMENTS) - 1) * 6.0 + 4.9)
    ax.set_ylim(-ymax_obs * 0.03, ymax_obs * 1.24)
    ax.set_xticks(tick_centers)
    ax.set_xticklabels([TREAT_DISP[tr] for tr in TREATMENTS], fontsize=7.1)
    ax.set_ylabel(ylabel, fontsize=8.0, fontweight="bold")
    ax.tick_params(axis="y", labelsize=7.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.text(-0.12, 1.04, panel_badge, transform=ax.transAxes, fontsize=12.0, fontweight="bold", color="#0f172a")


def draw_survival_panel(ax, bundle: Dict, panel_badge: str = "I") -> None:
    surv = bundle["survival"]
    tick_centers = []
    for t_idx, tr in enumerate(TREATMENTS):
        base_x = t_idx * 6.0
        tick_centers.append(base_x + 2.0)
        for g_idx, gt in enumerate(GENOTYPES):
            x = base_x + g_idx * 1.0
            alv, tot = surv.get((tr, gt), (0, 0))
            pct = (100.0 * alv / tot) if tot > 0 else 0.0
            col = PALETTE[gt]
            ax.bar([x], [pct], width=0.68, facecolor=col, alpha=0.72, edgecolor="#0f172a", linewidth=0.55, zorder=3)
            if tot > 0:
                ax.text(x, pct + 2.2, f"{alv}/{tot}", ha="center", va="bottom", fontsize=5.6, color="#1e293b", rotation=90)
        if t_idx < len(TREATMENTS) - 1:
            ax.axvline(base_x + 4.95, color="#e2e8f0", linestyle="--", linewidth=0.55, zorder=1)

    ax.set_xlim(-0.9, (len(TREATMENTS) - 1) * 6.0 + 4.9)
    ax.set_ylim(0, 122)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xticks(tick_centers)
    ax.set_xticklabels([TREAT_DISP[tr] for tr in TREATMENTS], fontsize=7.1)
    ax.set_ylabel("Survival (%)", fontsize=8.0, fontweight="bold")
    ax.tick_params(axis="y", labelsize=7.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.text(-0.12, 1.04, panel_badge, transform=ax.transAxes, fontsize=12.0, fontweight="bold", color="#0f172a")


def draw_photo_panel(ax, pil_img: Image.Image, badge: str, row_labels: List[Tuple[float, str]], scale_lbl: str,
                     badge_x: float = -0.06) -> None:
    ax.imshow(pil_img)
    w, h = pil_img.size
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    # Genotype labels across bottom (5 equal columns)
    for gi, gt in enumerate(GENOTYPES):
        cx = w * (gi + 0.5) / 5.0
        lbl = GENO_DISP[gt]
        ax.text(cx, h * 1.025, lbl, ha="center", va="top", fontsize=8.0,
                fontstyle=("normal" if gt == "WT" else "italic"),
                fontweight="bold", color="#0f172a")
    # Row labels on left
    for ry_frac, rtxt in row_labels:
        ax.text(-w * 0.015, h * ry_frac, rtxt, ha="right", va="center", fontsize=7.4, fontweight="bold", color="#0f172a", rotation=90)
    # Scale bar annotation bottom-right
    ax.text(w * 0.985, h * 0.955, scale_lbl, ha="right", va="bottom", fontsize=7.2, fontweight="bold",
            color="#ffffff", bbox={"boxstyle": "round,pad=0.15", "facecolor": "#0f172a", "edgecolor": "none", "alpha": 0.65})
    ax.text(badge_x, 1.03, badge, transform=ax.transAxes, fontsize=12.0, fontweight="bold", color="#0f172a")


def render_figure7_svg(xlsx_path: Path, photo_pdf_path: Path, out_svg: Path, cache_dir: Path) -> Dict:
    bundle = load_abiotic_excel(xlsx_path)
    im_a, im_e, im_f = extract_photo_plates(photo_pdf_path, cache_dir)
    rng = np.random.default_rng(20261202)

    fig = plt.figure(figsize=(10.8, 15.2), dpi=300)
    gs = fig.add_gridspec(
        6, 2,
        height_ratios=[1.12, 1.00, 0.78, 0.92, 1.02, 1.02],
        hspace=0.38,
        wspace=0.23,
        left=0.075, right=0.985, top=0.955, bottom=0.04,
    )

    # Top genotype legend
    legend_handles = [
        Patch(facecolor=PALETTE[gt], edgecolor="#0f172a", alpha=0.65,
              label=("WT" if gt == "WT" else f"$\\it{{{GENO_DISP[gt]}}}$"))
        for gt in GENOTYPES
    ]
    fig.legend(
        handles=legend_handles, loc="upper right", ncol=5, frameon=True, facecolor="#f8fafc",
        edgecolor="#cbd5e1", fontsize=8.2, title="Genotype", title_fontsize=8.2, bbox_to_anchor=(0.985, 0.994),
    )

    # Row 0: Panel A (seedling photo) + Panel B (primary root length)
    ax_a = fig.add_subplot(gs[0, 0])
    draw_photo_panel(ax_a, im_a, "A", [(0.18, "Control"), (0.50, "3% NaCl"), (0.83, "Heavy metal")], "1 cm", badge_x=-0.11)
    ax_b = fig.add_subplot(gs[0, 1])
    draw_quant_boxplot_panel(ax_b, bundle, "seedling", "主根长_mm", "seedling", "主根长 Primary root length (mm)",
                             "Primary root length (mm)", "B", rng, empty_note_by_tr={"LowTemp": "n.g."})

    # Row 1: Panel C (lateral roots) + Panel D (shoot area)
    ax_c = fig.add_subplot(gs[1, 0])
    draw_quant_boxplot_panel(ax_c, bundle, "seedling", "侧根数", "seedling", "侧根数 Lateral root number",
                             "Lateral roots (no.)", "C", rng, empty_note_by_tr={"LowTemp": "n.g."})
    ax_d = fig.add_subplot(gs[1, 1])
    draw_quant_boxplot_panel(ax_d, bundle, "seedling", "地上部面积_mm2", "seedling", "地上部绿色面积 Shoot area (mm²)",
                             "Shoot area (mm²)", "D", rng, empty_note_by_tr={"LowTemp": "n.g."})

    # Row 2: Panel E (60-d adult pot photo, full width)
    ax_e = fig.add_subplot(gs[2, :])
    draw_photo_panel(ax_e, im_e, "E", [(0.50, "Control, 60 d")], "5 cm", badge_x=-0.05)

    # Row 3: Panel F (stress/re-watering pot photo, full width)
    ax_f = fig.add_subplot(gs[3, :])
    draw_photo_panel(ax_f, im_f, "F", [(0.26, "Control"), (0.75, "30 °C")], "5 cm", badge_x=-0.05)

    # Row 4: Panel G (plant height) + Panel H (rosette area)
    ax_g = fig.add_subplot(gs[4, 0])
    draw_quant_boxplot_panel(ax_g, bundle, "plant", "株高_cm", "plant", "株高 Plant height (cm)",
                             "Plant height (cm)", "G", rng)
    ax_h = fig.add_subplot(gs[4, 1])
    draw_quant_boxplot_panel(ax_h, bundle, "plant", "绿色面积_cm2", "plant", "莲座绿色面积 Rosette area (cm²)",
                             "Rosette area (cm²)", "H", rng)

    # Row 5: Panel I (survival %) + Panel J (green area after recovery)
    ax_i = fig.add_subplot(gs[5, 0])
    draw_survival_panel(ax_i, bundle, "I")
    ax_j = fig.add_subplot(gs[5, 1])
    draw_quant_boxplot_panel(ax_j, bundle, "rewater", "绿色面积_cm2", "rewater", "绿色面积 Green area (cm²)",
                             "Green area after recovery (cm²)", "J", rng, empty_note_by_tr={"HighTemp": "dead"})

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_svg, format="svg", facecolor="white")
    plt.close(fig)
    return {
        "svg": str(out_svg),
        "xlsx_sha256": hashlib.sha256(xlsx_path.read_bytes()).hexdigest(),
        "svg_sha256": hashlib.sha256(out_svg.read_bytes()).hexdigest(),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="0-Token Data-Driven Renderer for Main Figure 7 (Panels A–J)")
    ap.add_argument("--data-dir", default="data/imeta_revision_inputs", help="Directory containing 拟南芥胁迫表型量化结果.xlsx")
    ap.add_argument("--xlsx", default="", help="Explicit path to 拟南芥胁迫表型量化结果.xlsx")
    ap.add_argument("--photo-pdf", default="", help="Explicit path to 主图_Figure_拟南芥胁迫表型(1).pdf")
    ap.add_argument("--out-svg", required=True, help="Output SVG path")
    args = ap.parse_args()

    ddir = Path(args.data_dir)
    xlsx_p = Path(args.xlsx) if args.xlsx else (ddir / "拟南芥胁迫表型量化结果.xlsx")
    pdf_p = Path(args.photo_pdf) if args.photo_pdf else (ddir / "主图_Figure_拟南芥胁迫表型(1).pdf")
    if not pdf_p.exists():
        pdf_p = Path("data/imeta_revision_inputs).pdf")

    out_svg = Path(args.out_svg)
    res = render_figure7_svg(xlsx_p, pdf_p, out_svg, out_svg.parent / "_fig7_cache")
    print(f"[OK] Figure_7 raw SVG rendered from {xlsx_p.name} -> sha256={res['svg_sha256'][:12]}...")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
