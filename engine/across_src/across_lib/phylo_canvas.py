import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: phylo_canvas.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/phylo_canvas', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Track B: 100% Offline Pure-Python Publication Vector Tree Engine (Polar Circular + Rectangular + Node Pies + Bezier Chords)."""

import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Polygon, Rectangle, Wedge
from matplotlib.collections import LineCollection


def polar_to_xy(r, theta_rad):
    return r * math.cos(theta_rad), r * math.sin(theta_rad)


def arc_points(r, theta1, theta2, n_seg=36):
    if abs(theta2 - theta1) < 1e-6:
        return [polar_to_xy(r, theta1)]
    ts = np.linspace(theta1, theta2, max(4, int(abs(theta2 - theta1) * n_seg)))
    return [(r * math.cos(t), r * math.sin(t)) for t in ts]


class PolarTreeCanvas:
    """Renders circular phylogenetic trees with outer rings and internal Bezier chords on a standard Cartesian Axes
    (equal aspect ratio), ensuring crisp vector PDF/SVG primitives and distortion-free circular arcs.
    """

    def __init__(self, ax, tree, leaf_order=None, start_deg=12.0, end_deg=348.0,
                 r_root=0.16, r_tip=1.0, use_age=False):
        self.ax = ax
        self.tree = tree
        self.leaves = leaf_order if leaf_order is not None else [lf.name for lf in tree.get_leaves()]
        self.n_leaves = max(1, len(self.leaves))
        self.start_rad = math.radians(start_deg)
        self.end_rad = math.radians(end_deg)
        self.span_rad = self.end_rad - self.start_rad
        self.r_root = r_root
        self.r_tip = r_tip
        self.use_age = use_age

        self.node_theta = {}
        self.node_r = {}
        self.name_to_node = {}
        self._compute_layout()

        self.ax.set_aspect("equal")
        self.ax.axis("off")

    def _compute_layout(self):
        leaf_idx = {nm: i for i, nm in enumerate(self.leaves)}
        step = self.span_rad / self.n_leaves

        # Compute topological height or age
        max_h = 1.0
        if self.use_age and getattr(self.tree, "age_mya", 0):
            max_age = float(getattr(self.tree, "age_mya", 1.0)) or 1.0
            for n in self.tree.traverse("postorder"):
                self.name_to_node[n.name] = n
                tx = getattr(n, "taxid", "")
                if tx:
                    self.name_to_node[f"taxid_{tx}"] = n
                sn = getattr(n, "sci_name", "")
                if sn:
                    self.name_to_node.setdefault(sn, n)
                if n.is_leaf():
                    idx = leaf_idx.get(n.name, 0)
                    self.node_theta[n] = self.start_rad + (idx + 0.5) * step
                    self.node_r[n] = self.r_tip
                else:
                    chs = n.children
                    self.node_theta[n] = sum(self.node_theta[c] for c in chs) / len(chs)
                    age = float(getattr(n, "age_mya", 0.0))
                    frac = min(1.0, max(0.0, age / max_age))
                    self.node_r[n] = self.r_tip - frac * (self.r_tip - self.r_root)
        else:
            heights = {}
            for n in self.tree.traverse("postorder"):
                self.name_to_node[n.name] = n
                tx = getattr(n, "taxid", "")
                if tx:
                    self.name_to_node[f"taxid_{tx}"] = n
                sn = getattr(n, "sci_name", "")
                if sn:
                    self.name_to_node.setdefault(sn, n)
                if n.is_leaf():
                    heights[n] = 0
                    idx = leaf_idx.get(n.name, 0)
                    self.node_theta[n] = self.start_rad + (idx + 0.5) * step
                else:
                    heights[n] = 1 + max(heights[c] for c in n.children)
                    self.node_theta[n] = sum(self.node_theta[c] for c in n.children) / len(n.children)
            max_h = max(heights.values()) if heights else 1
            max_h = max(1, max_h)
            for n, h in heights.items():
                self.node_r[n] = self.r_tip - (h / max_h) * (self.r_tip - self.r_root)

    def resolve_clade_color(self, node, leaf_clade_map, clade_colors, default_color="#555555"):
        clades = {leaf_clade_map.get(lf.name, "") for lf in node.get_leaves()} - {""}
        if len(clades) == 1:
            cl = next(iter(clades))
            return clade_colors.get(cl, default_color)
        return default_color

    def draw_tree(self, leaf_clade_map=None, clade_colors=None, default_color="#666666", lw=0.75, zorder=4):
        leaf_clade_map = leaf_clade_map or {}
        clade_colors = clade_colors or {}
        segments = []
        seg_colors = []

        for n in self.tree.traverse("preorder"):
            if n.is_leaf():
                continue
            r_p = self.node_r[n]
            thetas = [self.node_theta[c] for c in n.children]
            t_min, t_max = min(thetas), max(thetas)
            col_p = self.resolve_clade_color(n, leaf_clade_map, clade_colors, default_color)
            pts = arc_points(r_p, t_min, t_max)
            for i in range(len(pts) - 1):
                segments.append([pts[i], pts[i + 1]])
                seg_colors.append(col_p)
            for c in n.children:
                r_c = self.node_r[c]
                t_c = self.node_theta[c]
                col_c = self.resolve_clade_color(c, leaf_clade_map, clade_colors, default_color)
                segments.append([polar_to_xy(r_p, t_c), polar_to_xy(r_c, t_c)])
                seg_colors.append(col_c)

        lc = LineCollection(segments, colors=seg_colors, linewidths=lw, capstyle="round", zorder=zorder)
        self.ax.add_collection(lc)

    def draw_colorstrip_ring(self, r_in, r_out, leaf_to_clade, clade_colors,
                             label_sectors=True, label_r_offset=0.05, label_fontsize=9.0, zorder=5):
        step = self.span_rad / self.n_leaves
        sector_runs = []
        cur_cl, start_i = None, 0

        for i, lf in enumerate(self.leaves):
            cl = leaf_to_clade.get(lf, "")
            col = clade_colors.get(cl, "#dddddd")
            t1 = self.start_rad + i * step
            t2 = t1 + step
            arc_in = arc_points(r_in, t1, t2, n_seg=8)
            arc_out = arc_points(r_out, t2, t1, n_seg=8)
            poly = Polygon(arc_in + arc_out, closed=True, facecolor=col, edgecolor=col, linewidth=0.2, zorder=zorder)
            self.ax.add_patch(poly)
            if cl != cur_cl:
                if cur_cl is not None:
                    sector_runs.append((cur_cl, start_i, i - 1))
                cur_cl, start_i = cl, i
        if cur_cl is not None:
            sector_runs.append((cur_cl, start_i, self.n_leaves - 1))

        if label_sectors:
            for cl, i0, i1 in sector_runs:
                if not cl or (i1 - i0 + 1) < max(1, int(self.n_leaves * 0.012)):
                    continue
                mid_t = self.start_rad + ((i0 + i1 + 1) / 2.0) * step
                deg = math.degrees(mid_t) % 360.0
                # Tangential arc label outside ring, upright for readability
                rot = deg - 90.0
                if 180.0 < deg < 360.0:
                    rot += 180.0
                x, y = polar_to_xy(r_out + label_r_offset, mid_t)
                col = clade_colors.get(cl, "#222222")
                self.ax.text(x, y, cl, rotation=rot, rotation_mode="anchor",
                             ha="center", va="center", fontsize=label_fontsize,
                             fontweight="bold", color=col, zorder=zorder + 2)

    def draw_bar_ring(self, r_in, r_out, leaf_to_val, color="#3b82bd", max_val=None, alpha=0.88, zorder=5):
        vals = [max(0.0, float(leaf_to_val.get(lf, 0.0))) for lf in self.leaves]
        vmax = max_val if (max_val and max_val > 0) else (max(vals) if vals and max(vals) > 0 else 1.0)
        step = self.span_rad / self.n_leaves
        pad = step * 0.12
        # Subtle baseline circle
        base_pts = arc_points(r_in, self.start_rad, self.end_rad, n_seg=40)
        self.ax.plot([p[0] for p in base_pts], [p[1] for p in base_pts], color="#cccccc", lw=0.4, zorder=zorder - 1)
        for i, v in enumerate(vals):
            if v <= 0:
                continue
            r_top = r_in + min(1.0, v / vmax) * (r_out - r_in)
            t1 = self.start_rad + i * step + pad
            t2 = self.start_rad + (i + 1) * step - pad
            pts = arc_points(r_in, t1, t2, n_seg=4) + arc_points(r_top, t2, t1, n_seg=4)
            self.ax.add_patch(Polygon(pts, closed=True, facecolor=color, edgecolor="none", alpha=alpha, zorder=zorder))

    def draw_leaf_labels(self, r_label, leaf_to_text, leaf_to_color=None, fontsize=5.2, italic=True, zorder=6):
        step = self.span_rad / self.n_leaves
        for i, lf in enumerate(self.leaves):
            txt = leaf_to_text.get(lf, lf)
            t = self.start_rad + (i + 0.5) * step
            deg = math.degrees(t) % 360.0
            if 90.0 < deg < 270.0:
                rot = deg + 180.0
                ha = "right"
            else:
                rot = deg
                ha = "left"
            x, y = polar_to_xy(r_label, t)
            col = (leaf_to_color or {}).get(lf, "#222222")
            self.ax.text(x, y, txt, rotation=rot, rotation_mode="anchor", ha=ha, va="center",
                         fontsize=fontsize, fontstyle=("italic" if italic else "normal"), color=col, zorder=zorder)

    def draw_bezier_chords(self, chord_items, r_attach=None, pull=0.14, min_lw=0.45, max_lw=5.5, alpha=0.55, zorder=3):
        """Draw cubic Bezier chords inside the circular tree (iTOL DATASET_CONNECTION style).
        chord_items: list of (src_node_obj, dst_node_obj, value, hex_color)
        """
        if not chord_items:
            return
        vmax = max(v for _, _, v, _ in chord_items) or 1.0
        for src_n, dst_n, val, col in sorted(chord_items, key=lambda x: x[2]):
            if src_n not in self.node_theta or dst_n not in self.node_theta:
                continue
            t1, t2 = self.node_theta[src_n], self.node_theta[dst_n]
            r1 = r_attach if r_attach is not None else self.node_r[src_n]
            r2 = r_attach if r_attach is not None else self.node_r[dst_n]
            p0 = polar_to_xy(r1, t1)
            p3 = polar_to_xy(r2, t2)
            c1 = polar_to_xy(r1 * pull, t1)
            c2 = polar_to_xy(r2 * pull, t2)
            lw = min_lw + math.sqrt(val / vmax) * (max_lw - min_lw)
            path = MplPath([p0, c1, c2, p3], [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
            patch = PathPatch(path, facecolor="none", edgecolor=col, lw=lw, alpha=alpha, capstyle="round", zorder=zorder)
            self.ax.add_patch(patch)

    def autoscale_limits(self, max_r=1.38):
        self.ax.set_xlim(-max_r, max_r)
        self.ax.set_ylim(-max_r, max_r)


class RectTreeCanvas:
    """Renders rectangular species/gene trees with clade background bands and distortion-free physical-circle node pies."""

    def __init__(self, ax, tree, leaf_order=None, use_age=False):
        self.ax = ax
        self.tree = tree
        self.leaves = leaf_order if leaf_order is not None else [lf.name for lf in tree.get_leaves()]
        self.n_leaves = max(1, len(self.leaves))
        self.use_age = use_age
        self.node_x = {}
        self.node_y = {}
        self.max_x = 1.0
        self._compute_layout()

    def _compute_layout(self):
        leaf_y = {nm: float(i) for i, nm in enumerate(self.leaves)}
        if self.use_age and getattr(self.tree, "age_mya", 0):
            max_age = float(getattr(self.tree, "age_mya", 1.0)) or 1.0
            self.max_x = max_age
            for n in self.tree.traverse("postorder"):
                if n.is_leaf():
                    self.node_y[n] = leaf_y.get(n.name, 0.0)
                    self.node_x[n] = max_age
                else:
                    self.node_y[n] = sum(self.node_y[c] for c in n.children) / len(n.children)
                    age = float(getattr(n, "age_mya", 0.0))
                    self.node_x[n] = max_age - age
        else:
            depths = {}
            for n in self.tree.traverse("postorder"):
                if n.is_leaf():
                    depths[n] = 0
                    self.node_y[n] = leaf_y.get(n.name, 0.0)
                else:
                    depths[n] = 1 + max(depths[c] for c in n.children)
                    self.node_y[n] = sum(self.node_y[c] for c in n.children) / len(n.children)
            max_d = max(depths.values()) if depths else 1
            self.max_x = float(max(1, max_d))
            for n, d in depths.items():
                self.node_x[n] = self.max_x - float(d)

    def draw_tree(self, leaf_clade_map=None, clade_colors=None, default_color="#555555", lw=0.85, zorder=3):
        leaf_clade_map = leaf_clade_map or {}
        clade_colors = clade_colors or {}

        def clade_col(node):
            cls = {leaf_clade_map.get(lf.name, "") for lf in node.get_leaves()} - {""}
            if len(cls) == 1:
                return clade_colors.get(next(iter(cls)), default_color)
            return default_color

        segs, cols = [], []
        for n in self.tree.traverse("preorder"):
            if n.is_leaf():
                continue
            xp, yp = self.node_x[n], self.node_y[n]
            ys = [self.node_y[c] for c in n.children]
            cp = clade_col(n)
            segs.append([(xp, min(ys)), (xp, max(ys))])
            cols.append(cp)
            for c in n.children:
                xc, yc = self.node_x[c], self.node_y[c]
                segs.append([(xp, yc), (xc, yc)])
                cols.append(clade_col(c))
        self.ax.add_collection(LineCollection(segs, colors=cols, linewidths=lw, capstyle="round", zorder=zorder))

    def draw_leaf_backgrounds_and_labels(self, leaf_to_text, leaf_to_clade, clade_colors,
                                         box_width_frac=0.38, fontsize=6.5, bg_alpha=0.65, zorder=2):
        w = self.max_x * box_width_frac
        x0 = self.max_x + self.max_x * 0.012
        for i, lf in enumerate(self.leaves):
            cl = leaf_to_clade.get(lf, "")
            col = clade_colors.get(cl, "#e0e0e0")
            rect = Rectangle((x0, i - 0.5), w, 1.0, facecolor=col, edgecolor="none", alpha=bg_alpha, zorder=zorder)
            self.ax.add_patch(rect)
            self.ax.text(x0 + w * 0.025, i, leaf_to_text.get(lf, lf), va="center", ha="left",
                         fontsize=fontsize, fontstyle="italic", color="#111111", zorder=zorder + 3)
        self.ax.set_xlim(-self.max_x * 0.08, x0 + w * 1.03)
        self.ax.set_ylim(self.n_leaves - 0.3, -0.7)
        self.ax.axis("off")

    def draw_node_pies(self, fig, node_to_counts, categories, cat_colors,
                       min_radius_in=0.055, max_radius_in=0.22, label_min_total=15, fontsize=6.2):
        """Draw true physical-circle pie charts at internal nodes using figure-inch inset axes
        so pies never deform into ellipses regardless of tree height/width!
        node_to_counts: {ete_node: {cat: count}}
        """
        totals = {n: sum(d.values()) for n, d in node_to_counts.items() if sum(d.values()) > 0}
        if not totals:
            return
        max_tot = max(totals.values())
        fig.canvas.draw()
        fig_w_in, fig_h_in = fig.get_size_inches()

        for n, tot in sorted(totals.items(), key=lambda kv: -kv[1]):
            if n not in self.node_x:
                continue
            xd, yd = self.node_x[n], self.node_y[n]
            disp_xy = self.ax.transData.transform((xd, yd))
            fx, fy = fig.transFigure.inverted().transform(disp_xy)

            # Log-scaled radius so both giant angiosperm nodes and smaller algal nodes remain crisp
            scale = math.log10(tot + 1) / max(1e-6, math.log10(max_tot + 1))
            r_in = min_radius_in + scale * (max_radius_in - min_radius_in)
            w_frac = (2.0 * r_in) / fig_w_in
            h_frac = (2.0 * r_in) / fig_h_in

            pie_ax = fig.add_axes([fx - w_frac / 2.0, fy - h_frac / 2.0, w_frac, h_frac], zorder=10)
            vals = [node_to_counts[n].get(c, 0) for c in categories]
            cols = [cat_colors[c] for c in categories]
            nz = [(v, col) for v, col in zip(vals, cols) if v > 0]
            if nz:
                pie_ax.pie(
                    [v for v, _ in nz],
                    colors=[col for _, col in nz],
                    startangle=90,
                    counterclock=False,
                    wedgeprops={"linewidth": 0.25, "edgecolor": "white"},
                )
            pie_ax.set_aspect("equal")
            pie_ax.axis("off")

            if tot >= label_min_total:
                sn = getattr(n, "sci_name", "") or n.name.split("|")[-1]
                lbl = f"{sn}\nn={tot:,}" if sn and not sn.isdigit() and len(n.get_leaves()) >= 3 else f"n={tot:,}"
                self.ax.text(xd, yd + max(0.8, self.n_leaves * 0.013), lbl,
                             ha="center", va="top", fontsize=fontsize, fontweight="bold",
                             color="#222222", zorder=12,
                             bbox={"boxstyle": "round,pad=0.12", "facecolor": "white", "edgecolor": "none", "alpha": 0.72})
