import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: scientific_illustrations.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/scientific_illustrations', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Pure-vector scientific silhouettes and functional icons tagged for Inkscape layer separation (`illust_*`)."""

import math
import re
import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, PathPatch, Polygon, Rectangle, Wedge
from matplotlib.path import Path as MplPath


def _add(ax, patch, gid=None):
    if gid:
        patch.set_gid(gid)
    ax.add_patch(patch)
    return patch


def draw_lineage_silhouette(ax, kind, cx, cy, w, h, gid_prefix="illust_lineage"):
    """Draw a crisp publication-style vector botanical/organismal silhouette inside (cx-w/2..cx+w/2, cy-h/2..cy+h/2)."""
    k = (kind or "").lower()
    gid = f"{gid_prefix}_{re.sub(r'[^a-z0-9]+', '_', k)}" if "re" in globals() else f"{gid_prefix}_{k[:10]}"

    if "glauco" in k:
        # Biflagellate glaucophyte cell with two cyanelles
        _add(ax, Ellipse((cx, cy - h * 0.06), w * 0.56, h * 0.52, facecolor="#d0f0f8", edgecolor="#1e7494", lw=1.1, zorder=6), gid)
        _add(ax, Ellipse((cx - w * 0.10, cy - h * 0.08), w * 0.18, h * 0.24, facecolor="#0ea5e9", edgecolor="none", zorder=7), gid)
        _add(ax, Ellipse((cx + w * 0.11, cy - h * 0.05), w * 0.18, h * 0.24, facecolor="#0284c7", edgecolor="none", zorder=7), gid)
        t = np.linspace(0, 1, 16)
        ax.plot(cx - w * 0.05 - w * 0.22 * t, cy + h * 0.18 + h * 0.26 * np.sin(t * 2.1), color="#1e7494", lw=0.9, zorder=6, gid=gid)
        ax.plot(cx + w * 0.05 + w * 0.22 * t, cy + h * 0.18 + h * 0.26 * np.sin(t * 2.1), color="#1e7494", lw=0.9, zorder=6, gid=gid)

    elif "rhodo" in k:
        # Branching red macroalga frond (Chondrus / Gracilaria style)
        for ang, sc in [(-32, 0.78), (-12, 0.96), (10, 1.0), (30, 0.80), (-22, 0.62), (22, 0.65)]:
            rad = math.radians(ang)
            x1, y1 = cx, cy - h * 0.42
            x2 = cx + math.sin(rad) * w * 0.44 * sc
            y2 = cy - h * 0.42 + math.cos(rad) * h * 0.82 * sc
            xm = 0.5 * (x1 + x2) + math.sin(rad) * w * 0.08
            ym = 0.5 * (y1 + y2)
            p = MplPath([(x1, y1), (xm - w * 0.05, ym), (x2, y2), (xm + w * 0.05, ym), (x1, y1)],
                        [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3, MplPath.CURVE3, MplPath.CURVE3])
            _add(ax, PathPatch(p, facecolor="#dc2626", edgecolor="#991b1b", lw=0.65, alpha=0.88, zorder=6), gid)

    elif "chloroph" in k:
        # Chlamydomonas unicell with cup-shaped green chloroplast, pyrenoid & two flagella
        _add(ax, Ellipse((cx, cy - h * 0.06), w * 0.52, h * 0.58, facecolor="#bbf7d0", edgecolor="#16a34a", lw=1.05, zorder=6), gid)
        _add(ax, Wedge((cx, cy - h * 0.06), min(w, h) * 0.23, 195, 345, facecolor="#22c55e", edgecolor="none", zorder=7), gid)
        _add(ax, Circle((cx, cy - h * 0.16), min(w, h) * 0.07, facecolor="#15803d", edgecolor="white", lw=0.4, zorder=8), gid)
        t = np.linspace(0, 1, 16)
        ax.plot(cx - w * 0.03 - w * 0.24 * t, cy + h * 0.22 + h * 0.24 * np.sin(t * 2.4), color="#15803d", lw=0.85, zorder=6, gid=gid)
        ax.plot(cx + w * 0.03 + w * 0.24 * t, cy + h * 0.22 + h * 0.24 * np.sin(t * 2.4), color="#15803d", lw=0.85, zorder=6, gid=gid)

    elif "charo" in k or "strepto" in k:
        # Whorled Chara shoot
        ax.plot([cx, cx], [cy - h * 0.44, cy + h * 0.42], color="#15803d", lw=1.3, zorder=6, gid=gid)
        for yf, spn in [(-0.22, 0.36), (0.04, 0.30), (0.26, 0.22)]:
            yy = cy + h * yf
            for sgn in (-1, 1):
                ax.plot([cx, cx + sgn * w * spn], [yy, yy + h * 0.11], color="#22c55e", lw=1.0, zorder=6, gid=gid)
                ax.plot([cx, cx + sgn * w * spn * 0.75], [yy, yy + h * 0.16], color="#16a34a", lw=0.85, zorder=6, gid=gid)

    elif "bryo" in k or "embryo" in k:
        # Moss gametophyte cushion + two sporophyte capsules (aspect-safe: angle=0)
        _add(ax, Ellipse((cx, cy - h * 0.24), w * 0.76, h * 0.34, facecolor="#4ade80", edgecolor="#15803d", lw=0.9, zorder=6), gid)
        for dx, dy_top in [(-w * 0.12, 0.34), (w * 0.14, 0.26)]:
            ax.plot([cx + dx, cx + dx * 1.15], [cy - h * 0.12, cy + h * dy_top], color="#854d0e", lw=0.9, zorder=7, gid=gid)
            _add(ax, Ellipse((cx + dx * 1.22, cy + h * dy_top), w * 0.16, h * 0.12,
                             facecolor="#ca8a04", edgecolor="#713f12", lw=0.6, zorder=8), gid)

    elif "tracheo" in k or "pterido" in k or "fern" in k:
        # Pinnate fern frond
        ax.plot([cx - w * 0.06, cx + w * 0.04], [cy - h * 0.44, cy + h * 0.44], color="#166534", lw=1.25, zorder=6, gid=gid)
        for i in range(6):
            frac = i / 5.5
            yy = cy - h * 0.30 + frac * h * 0.68
            xx = cx - w * 0.05 + frac * w * 0.08
            span = w * (0.38 * (1.0 - 0.62 * frac))
            for sgn in (-1, 1):
                pts = [(xx, yy), (xx + sgn * span, yy + h * 0.06), (xx + sgn * span * 0.45, yy + h * 0.11)]
                _add(ax, Polygon(pts, closed=True, facecolor="#22c55e", edgecolor="#15803d", lw=0.5, zorder=7), gid)

    elif "gymno" in k or "magnolio" in k or "mesangio" in k:
        # Conifer / ancestral woody tree silhouette
        _add(ax, Rectangle((cx - w * 0.06, cy - h * 0.45), w * 0.12, h * 0.24, facecolor="#78350f", edgecolor="none", zorder=6), gid)
        for yf, wf in [(-0.24, 0.72), (-0.02, 0.56), (0.18, 0.38)]:
            pts = [(cx - w * wf / 2, cy + h * yf), (cx + w * wf / 2, cy + h * yf), (cx, cy + h * (yf + 0.30))]
            _add(ax, Polygon(pts, closed=True, facecolor="#15803d", edgecolor="#14532d", lw=0.6, zorder=7), gid)

    elif "gramin" in k or "monocot" in k or "liliop" in k:
        # Grass culms + golden grain panicle (aspect-safe: angle=0)
        for dx in (-w * 0.12, 0.0, w * 0.12):
            ax.plot([cx, cx + dx * 1.8], [cy - h * 0.42, cy + h * 0.24], color="#16a34a", lw=1.1, zorder=6, gid=gid)
            _add(ax, Ellipse((cx + dx * 2.0, cy + h * 0.31), w * 0.13, h * 0.22,
                             facecolor="#eab308", edgecolor="#a16207", lw=0.6, zorder=7), gid)

    elif "rosid" in k or "pentapet" in k:
        # Eudicot leafy stem with 5-petaled rose-pink blossom (aspect-safe: zero rotated Ellipses!)
        ax.plot([cx, cx], [cy - h * 0.42, cy + h * 0.16], color="#15803d", lw=1.25, zorder=6, gid=gid)
        _add(ax, Polygon([(cx, cy - h * 0.16), (cx - w * 0.28, cy - h * 0.04), (cx - w * 0.12, cy + h * 0.04)],
                         closed=True, facecolor="#22c55e", edgecolor="#15803d", lw=0.55, zorder=6), gid)
        _add(ax, Polygon([(cx, cy - h * 0.08), (cx + w * 0.28, cy + h * 0.04), (cx + w * 0.12, cy + h * 0.11)],
                         closed=True, facecolor="#22c55e", edgecolor="#15803d", lw=0.55, zorder=6), gid)
        fc_y = cy + h * 0.25
        for a in range(0, 360, 72):
            rx = cx + math.cos(math.radians(a)) * w * 0.13
            ry = fc_y + math.sin(math.radians(a)) * h * 0.11
            _add(ax, Ellipse((rx, ry), w * 0.18, h * 0.16, facecolor="#f43f5e", edgecolor="#be123c", lw=0.5, zorder=7), gid)
        _add(ax, Ellipse((cx, fc_y), w * 0.11, h * 0.10, facecolor="#facc15", edgecolor="none", zorder=8), gid)

    else:
        # Fabids / Legume plant with trifoliate leaves & symbiotic root nodules (aspect-safe!)
        ax.plot([cx, cx], [cy - h * 0.12, cy + h * 0.34], color="#15803d", lw=1.25, zorder=6, gid=gid)
        for sgn in (-1, 1):
            _add(ax, Polygon([(cx, cy + h * 0.10), (cx + sgn * w * 0.30, cy + h * 0.20), (cx + sgn * w * 0.14, cy + h * 0.28)],
                             closed=True, facecolor="#4ade80", edgecolor="#15803d", lw=0.55, zorder=7), gid)
        _add(ax, Ellipse((cx, cy + h * 0.34), w * 0.20, h * 0.18, facecolor="#4ade80", edgecolor="#15803d", lw=0.55, zorder=7), gid)
        # Taproot + lateral roots + pink nitrogen-fixing nodules
        ax.plot([cx, cx], [cy - h * 0.12, cy - h * 0.42], color="#78350f", lw=1.1, zorder=6, gid=gid)
        for sgn, yf in [(-1, -0.22), (1, -0.26), (-1, -0.34), (1, -0.36)]:
            ax.plot([cx, cx + sgn * w * 0.24], [cy + h * yf, cy + h * (yf - 0.08)], color="#78350f", lw=0.8, zorder=6, gid=gid)
            _add(ax, Ellipse((cx + sgn * w * 0.10, cy + h * (yf - 0.03)), w * 0.09, h * 0.08,
                             facecolor="#fb7185", edgecolor="#9f1239", lw=0.45, zorder=8), gid)


def draw_function_icon(ax, idx, cx, cy, w, h):
    """Draw a publication-grade scientific vector icon for each of the 8 functional categories in Figure 3."""
    gid = f"illust_func_icon_{idx}"
    if idx == 0:
        # 1. Cell wall development: hexagonal plant cell wall + plasma membrane + central vacuole
        ang = np.linspace(0, 2 * np.pi, 7)[:-1] + np.pi / 6
        outer = np.column_stack([cx + np.cos(ang) * w * 0.42, cy + np.sin(ang) * h * 0.44])
        inner = np.column_stack([cx + np.cos(ang) * w * 0.33, cy + np.sin(ang) * h * 0.35])
        _add(ax, Polygon(outer, closed=True, facecolor="#bbf7d0", edgecolor="#15803d", lw=1.5, zorder=6), gid)
        _add(ax, Polygon(inner, closed=True, facecolor="#ecfccb", edgecolor="#65a30d", lw=0.9, zorder=7), gid)
        _add(ax, Ellipse((cx + w * 0.03, cy), w * 0.34, h * 0.36, facecolor="#bae6fd", edgecolor="#0284c7", lw=0.7, alpha=0.8, zorder=8), gid)

    elif idx == 1:
        # 2. Lateral organ and root development: branching root architecture
        ax.plot([cx, cx], [cy + h * 0.42, cy - h * 0.44], color="#78350f", lw=2.0, zorder=6, gid=gid)
        for sgn, yf, span in [(-1, 0.22, 0.38), (1, 0.14, 0.40), (-1, -0.02, 0.32), (1, -0.10, 0.34), (-1, -0.24, 0.22), (1, -0.28, 0.20)]:
            x0, y0 = cx, cy + h * yf
            x1, y1 = cx + sgn * w * span, cy + h * (yf - 0.20)
            ax.plot([x0, (x0 + x1) * 0.5, x1], [y0, y0 - h * 0.05, y1], color="#92400e", lw=1.2, zorder=6, gid=gid)
            ax.plot([ (x0 + x1) * 0.55, (x0 + x1) * 0.55 + sgn * w * 0.10],
                    [ y0 - h * 0.07, y0 - h * 0.19], color="#b45309", lw=0.75, zorder=6, gid=gid)

    elif idx == 2:
        # 3. Response to salt & water stress: turgid cell + aquaporin channel + H2O / Na+ droplets
        _add(ax, FancyBboxPatch((cx - w * 0.38, cy - h * 0.38), w * 0.76, h * 0.76,
                                boxstyle="round,pad=0.02,rounding_size=0.8",
                                facecolor="#e0f2fe", edgecolor="#0284c7", lw=1.3, zorder=6), gid)
        _add(ax, Rectangle((cx - w * 0.07, cy - h * 0.38), w * 0.14, h * 0.76,
                           facecolor="#bae6fd", edgecolor="#0369a1", lw=0.8, zorder=7), gid)
        for dx, dy, col in [(-0.24, 0.18, "#2563eb"), (-0.22, -0.14, "#2563eb"), (0.22, 0.16, "#16a34a"), (0.24, -0.16, "#0284c7"), (0.18, 0.0, "#2563eb")]:
            _add(ax, Circle((cx + w * dx, cy + h * dy), min(w, h) * 0.065, facecolor=col, edgecolor="white", lw=0.4, zorder=8), gid)
        ax.annotate("", xy=(cx + w * 0.16, cy), xytext=(cx - w * 0.16, cy),
                    arrowprops={"arrowstyle": "-|>", "color": "#0369a1", "lw": 1.3}, zorder=9)

    elif idx == 3:
        # 4. Responses to biotic & abiotic stress: radiant sun + resilient green seedling on soil
        _add(ax, Rectangle((cx - w * 0.36, cy - h * 0.42), w * 0.72, h * 0.24, facecolor="#92400e", edgecolor="#78350f", lw=0.8, zorder=6), gid)
        _add(ax, Circle((cx - w * 0.24, cy + h * 0.28), min(w, h) * 0.13, facecolor="#f59e0b", edgecolor="#d97706", lw=0.9, zorder=7), gid)
        ax.plot([cx + w * 0.04, cx + w * 0.04], [cy - h * 0.18, cy + h * 0.26], color="#15803d", lw=1.5, zorder=7, gid=gid)
        _add(ax, Ellipse((cx - w * 0.10, cy + h * 0.12), w * 0.26, h * 0.13, angle=25, facecolor="#22c55e", edgecolor="#15803d", lw=0.6, zorder=8), gid)
        _add(ax, Ellipse((cx + w * 0.18, cy + h * 0.18), w * 0.26, h * 0.13, angle=-25, facecolor="#22c55e", edgecolor="#15803d", lw=0.6, zorder=8), gid)

    elif idx == 4:
        # 5. Nitrogen compound & metabolism: root nodule cross-section with pink leghemoglobin symbiosome core
        r_out = min(w, h) * 0.42
        _add(ax, Circle((cx, cy), r_out, facecolor="#fde68a", edgecolor="#92400e", lw=1.4, zorder=6), gid)
        _add(ax, Circle((cx, cy), r_out * 0.72, facecolor="#fecdd3", edgecolor="#be123c", lw=1.0, zorder=7), gid)
        for a in range(0, 360, 45):
            rx = cx + math.cos(math.radians(a)) * r_out * 0.42
            ry = cy + math.sin(math.radians(a)) * r_out * 0.42
            _add(ax, Ellipse((rx, ry), r_out * 0.28, r_out * 0.15, angle=a, facecolor="#9333ea", edgecolor="white", lw=0.35, zorder=8), gid)
        _add(ax, Circle((cx, cy), r_out * 0.16, facecolor="#7e22ce", edgecolor="white", lw=0.4, zorder=8), gid)

    elif idx == 5:
        # 6. Embryo development: longitudinal seed section showing testa, endosperm & green embryonic cotyledons
        _add(ax, Ellipse((cx, cy), w * 0.56, h * 0.84, facecolor="#d9f99d", edgecolor="#3f6212", lw=1.5, zorder=6), gid)
        _add(ax, Ellipse((cx, cy - h * 0.03), w * 0.40, h * 0.64, facecolor="#fef9c3", edgecolor="#65a30d", lw=0.8, zorder=7), gid)
        _add(ax, Ellipse((cx - w * 0.06, cy + h * 0.05), w * 0.13, h * 0.36, angle=8, facecolor="#16a34a", edgecolor="none", zorder=8), gid)
        _add(ax, Ellipse((cx + w * 0.06, cy + h * 0.05), w * 0.13, h * 0.36, angle=-8, facecolor="#15803d", edgecolor="none", zorder=8), gid)
        ax.plot([cx, cx], [cy - h * 0.24, cy - h * 0.06], color="#14532d", lw=1.5, zorder=8, gid=gid)

    elif idx == 6:
        # 7. Defense responses: botanical shield + emerging green leaf
        sh_pts = [
            (cx - w * 0.30, cy + h * 0.24),
            (cx + w * 0.30, cy + h * 0.24),
            (cx + w * 0.26, cy - h * 0.08),
            (cx, cy - h * 0.40),
            (cx - w * 0.26, cy - h * 0.08),
        ]
        _add(ax, Polygon(sh_pts, closed=True, facecolor="#dbeafe", edgecolor="#0284c7", lw=1.4, zorder=6), gid)
        _add(ax, Polygon([(cx - w * 0.20, cy + h * 0.16), (cx + w * 0.20, cy + h * 0.16),
                          (cx + w * 0.17, cy - h * 0.06), (cx, cy - h * 0.28), (cx - w * 0.17, cy - h * 0.06)],
                         closed=True, facecolor="#86efac", edgecolor="#16a34a", lw=0.8, zorder=7), gid)
        _add(ax, Ellipse((cx + w * 0.10, cy + h * 0.32), w * 0.30, h * 0.15, angle=28, facecolor="#22c55e", edgecolor="#15803d", lw=0.6, zorder=8), gid)

    else:
        # 8. Heavy metal detoxification: chelation ring + transition metal ion badges (Zn, Cu, Fe, Cd)
        r_ring = min(w, h) * 0.38
        _add(ax, Circle((cx, cy), r_ring, facecolor="none", edgecolor="#6366f1", lw=1.4, ls="--", zorder=6), gid)
        ions = [(-0.14, 0.14, "#16a34a", "Zn"), (0.14, 0.14, "#ea580c", "Cu"),
                (-0.14, -0.14, "#0284c7", "Fe"), (0.14, -0.14, "#7c3aed", "Cd")]
        for dx, dy, col, sym in ions:
            _add(ax, Rectangle((cx + w * dx - w * 0.11, cy + h * dy - h * 0.11), w * 0.22, h * 0.22,
                               facecolor=col, edgecolor="white", lw=0.6, alpha=0.9, zorder=7), gid)
            ax.text(cx + w * dx, cy + h * dy, sym, ha="center", va="center",
                    fontsize=5.8, fontweight="bold", color="white", zorder=8)


def draw_gene_pool_banner(ax, x0, y0, w, h):
    """Draw the rich microbial, viral & protist Gene Pool capsule at the bottom of Figure 3."""
    gid = "illust_gene_pool_banner"
    _add(ax, FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.25,rounding_size=2.4",
                            facecolor="#ecfeff", edgecolor="#a5f3fc", lw=2.2, zorder=4), gid)
    cy = y0 + h * 0.50

    # 1) Virus / capsid on left
    vx = x0 + w * 0.08
    _add(ax, Circle((vx, cy), min(w, h) * 0.26, facecolor="#334155", edgecolor="#0f172a", lw=0.8, zorder=6), gid)
    for a in range(0, 360, 45):
        ax.plot([vx, vx + math.cos(math.radians(a)) * w * 0.018],
                [cy, cy + math.sin(math.radians(a)) * h * 0.38], color="#ef4444", lw=0.9, zorder=5, gid=gid)

    # 2) Green flagellated bacterium
    bx1 = x0 + w * 0.22
    _add(ax, Ellipse((bx1, cy + h * 0.12), w * 0.075, h * 0.34, angle=14, facecolor="#86efac", edgecolor="#16a34a", lw=0.9, zorder=6), gid)
    t = np.linspace(0, 1, 18)
    ax.plot(bx1 + w * 0.036 + w * 0.05 * t, cy + h * 0.14 + h * 0.10 * np.sin(t * 6.0), color="#16a34a", lw=0.8, zorder=6, gid=gid)

    # 3) Archaea / orange coccus-rod
    ax_x = x0 + w * 0.34
    _add(ax, Ellipse((ax_x, cy - h * 0.16), w * 0.08, h * 0.30, facecolor="#fed7aa", edgecolor="#d97706", lw=0.9, zorder=6), gid)

    # 4) Bacteriophage in middle-left
    px = x0 + w * 0.45
    _add(ax, Polygon([(px - w * 0.012, cy + h * 0.15), (px + w * 0.012, cy + h * 0.15),
                      (px + w * 0.016, cy + h * 0.32), (px, cy + h * 0.42), (px - w * 0.016, cy + h * 0.32)],
                     closed=True, facecolor="#c4b5fd", edgecolor="#6d28d9", lw=0.8, zorder=6), gid)
    ax.plot([px, px], [cy + h * 0.15, cy - h * 0.15], color="#6d28d9", lw=1.0, zorder=6, gid=gid)
    for sgn in (-1, 1):
        ax.plot([px, px + sgn * w * 0.020], [cy - h * 0.15, cy - h * 0.34], color="#6d28d9", lw=0.75, zorder=6, gid=gid)

    # 5) Cyanobacterium / nucleoid bacterium in middle-right
    cx2 = x0 + w * 0.60
    _add(ax, Ellipse((cx2, cy - h * 0.04), w * 0.11, h * 0.44, facecolor="#bae6fd", edgecolor="#0284c7", lw=1.0, zorder=6), gid)
    ax.plot(cx2 - w * 0.035 + w * 0.07 * t, cy - h * 0.04 + h * 0.11 * np.sin(t * 10.0), color="#1d4ed8", lw=0.75, zorder=7, gid=gid)

    # 6) Flagellated eukaryotic protist (Chromalveolata) on right
    ex = x0 + w * 0.78
    _add(ax, Ellipse((ex, cy + h * 0.05), w * 0.09, h * 0.38, angle=-12, facecolor="#d9f99d", edgecolor="#4d7c0f", lw=0.9, zorder=6), gid)
    ax.plot(ex + w * 0.042 + w * 0.065 * t, cy + h * 0.08 + h * 0.12 * np.sin(t * 7.5), color="#4d7c0f", lw=0.8, zorder=6, gid=gid)

    # Floating exogenous DNA helices across the capsule
    for dx_f, dy_f, col_d in [(0.14, 0.24, "#2563eb"), (0.39, 0.22, "#dc2626"), (0.52, -0.20, "#9333ea"), (0.70, 0.22, "#0d9488"), (0.89, -0.14, "#ea580c")]:
        hx = x0 + w * dx_f + w * 0.045 * t
        hy1 = y0 + h * (0.5 + dy_f) + h * 0.07 * np.sin(t * 9.4)
        hy2 = y0 + h * (0.5 + dy_f) - h * 0.07 * np.sin(t * 9.4)
        ax.plot(hx, hy1, color=col_d, lw=0.85, zorder=6, gid=gid)
        ax.plot(hx, hy2, color=col_d, lw=0.85, alpha=0.65, zorder=6, gid=gid)
