import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: skills_genetrees.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/skills_genetrees', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Single-gene phylogenetic tree renderer (Figure 4A radial/zoom + Figure S18-S24 rectangular clade-shaded + iTOL Track A)."""

import math
import os
import re
from collections import Counter

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle

from .itol_exporter import ITOLBundleBuilder
from .style import KINGDOM_COLORS, save_pub_figure
from .taxonomy import ETree


GENE_TREE_PALETTE = {
    "Plantae / Viridiplantae": "#2ca25f",
    "Viridiplantae": "#2ca25f",
    "Rhodophyta": "#cb181d",
    "Glaucophyta": "#08519c",
    "Bacteria": "#2b6cb0",
    "Archaea": "#6b46c1",
    "Chromalveolata": "#d97706",
    "Fungi": "#dd6b20",
    "Metazoa": "#97266d",
    "Amoebozoa": "#8c6d31",
    "Viruses": "#7c3aed",
    "Other_Euk": "#718096",
    "Unknown": "#a0aec0",
}


def clean_gene_leaf_label(raw_name):
    """Format a compact readable label from panplant_hgt_pipeline leaf string without internal batch codes."""
    s = raw_name.strip().strip("'\"")
    s_no_tx = s.split("@@")[0]
    parts = s_no_tx.split("--")
    sp_and_id = parts[-1] if len(parts) >= 3 else s_no_tx
    # Strip internal genome batch codes such as .A044 or A044_
    sp_and_id = re.sub(r"\.A\d{3}(?=[\s_.]|$)", " ", sp_and_id)
    sp_and_id = re.sub(r"\bA\d{3}_", "", sp_and_id)
    sp_and_id = re.sub(r"\s+", " ", sp_and_id.replace("_", " ")).strip()
    return sp_and_id[:48]


def midpoint_root_safe(tree, exclude_substrings=("@@9999999", "Excluded_Cobiont_Draft")):
    if exclude_substrings:
        keep = [lf for lf in tree.get_leaves() if not any(ex in lf.name for ex in exclude_substrings)]
        if len(keep) >= 4 and len(keep) < len(tree.get_leaves()):
            try:
                tree.prune(keep, preserve_branch_length=True)
            except Exception:
                pass
    try:
        out = tree.get_midpoint_outgroup()
        if out is not None and out != tree:
            tree.set_outgroup(out)
    except Exception:
        pass
    return tree


def classify_gene_leaf(leaf_name, tax):
    cat = tax.classify_high_taxon("", leaf_name)
    if cat == "Unknown":
        cat = tax.classify_high_taxon(leaf_name, "")
    return cat


def _load_gene_tree_robust(tree_path):
    """Load Newick file robustly regardless of single-quoted leaf labels or internal support format."""
    raw = open(tree_path, "r", encoding="utf-8", errors="replace").read().strip()
    # Clean single quotes around leaf names while sanitizing any internal spaces/parens inside quotes
    def _unquote(m):
        inner = m.group(1)
        clean = re.sub(r"[(),:;'\[\]\s]+", "_", inner)
        return clean
    cleaned = re.sub(r"'([^']*)'", _unquote, raw)
    for nw_str in (cleaned, raw):
        for fmt in (0, 1, 2, 5):
            for qflag in (False, True):
                try:
                    t = ETree(nw_str, format=fmt, quoted_node_names=qflag)
                    if len(t.get_leaves()) >= 3:
                        return t
                except Exception:
                    continue
    return ETree(cleaned, format=1)


def render_radial_zoom_gene_tree(tree_path, gene_symbol, subtitle_metrics, tax, out_base, highlight_substrings=()):
    """Reproduce Figure 4A style: Left unrooted/radial tree with colored kingdom arcs + Right zoomed focal recipient clade."""
    t = _load_gene_tree_robust(tree_path)
    midpoint_root_safe(t)
    t.ladderize()
    leaves = t.get_leaves()
    n_lf = max(1, len(leaves))

    leaf_cat = {lf.name: classify_gene_leaf(lf.name, tax) for lf in leaves}

    fig = plt.figure(figsize=(13.2, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.08)
    ax_rad = fig.add_subplot(gs[0, 0])
    ax_zoom = fig.add_subplot(gs[0, 1])

    # --- Panel Left: Unrooted / Radial equal-angle layout ---
    angles = {lf: 2.0 * math.pi * i / n_lf for i, lf in enumerate(leaves)}
    coords = {}

    # Compute branch lengths (fallback to unit branch lengths if all zero)
    total_bl = sum(max(0.0, float(n.dist or 0.0)) for n in t.traverse() if not n.is_root())
    use_unit = total_bl < 1e-6

    for n in t.traverse("postorder"):
        if not n.is_leaf():
            # circular mean weighted by leaf count
            sx = sum(math.cos(angles[lf]) for lf in n.get_leaves())
            sy = sum(math.sin(angles[lf]) for lf in n.get_leaves())
            angles[n] = math.atan2(sy, sx)

    coords[t] = (0.0, 0.0)
    segs, cols = [], []
    for n in t.traverse("preorder"):
        if n.is_root():
            continue
        px, py = coords[n.up]
        bl = 1.0 if use_unit else max(0.02, float(n.dist or 0.02))
        ang = angles[n]
        nx, ny = px + bl * math.cos(ang), py + bl * math.sin(ang)
        coords[n] = (nx, ny)
        cats = {leaf_cat[lf.name] for lf in n.get_leaves()}
        col = GENE_TREE_PALETTE.get(next(iter(cats)), "#4a5568") if len(cats) == 1 else "#4a5568"
        segs.append([(px, py), (nx, ny)])
        cols.append(col)

    # Soft shaded hulls/wedges around major monophyletic/contiguous kingdom clusters
    xs_all = [c[0] for c in coords.values()]
    ys_all = [c[1] for c in coords.values()]
    max_span = max(max(xs_all) - min(xs_all), max(ys_all) - min(ys_all), 1.0)

    for lf in leaves:
        lx, ly = coords[lf]
        cat = leaf_cat[lf.name]
        c = GENE_TREE_PALETTE.get(cat, "#a0aec0")
        ax_rad.add_patch(Circle((lx, ly), radius=max_span * 0.018, facecolor=c, edgecolor="none", alpha=0.18, zorder=1))

    ax_rad.add_collection(LineCollection(segs, colors=cols, linewidths=1.1, capstyle="round", zorder=3))

    # Label major taxonomic clusters around periphery & explicitly set radial axis bounds
    text_xs, text_ys = list(xs_all), list(ys_all)
    by_cat_pts = {}
    for lf in leaves:
        cat = leaf_cat[lf.name]
        by_cat_pts.setdefault(cat, []).append(coords[lf])
    for cat, pts in by_cat_pts.items():
        if cat == "Unknown" or len(pts) < max(2, int(n_lf * 0.04)):
            continue
        mx = sum(p[0] for p in pts) / len(pts)
        my = sum(p[1] for p in pts) / len(pts)
        # Anchor label just beyond the outermost leaf of this cluster along the mean direction
        ang_m = math.atan2(my, mx)
        max_r_cat = max(math.hypot(p[0], p[1]) for p in pts)
        r_lbl = min(max_r_cat + max_span * 0.07, max_span * 0.85)
        tx, ty = r_lbl * math.cos(ang_m), r_lbl * math.sin(ang_m)
        text_xs.append(tx)
        text_ys.append(ty)
        ax_rad.text(tx, ty, cat, ha="center", va="center", fontsize=8.5, fontweight="bold",
                    color=GENE_TREE_PALETTE.get(cat, "#333333"), zorder=6,
                    bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.78})

    pad_r = max_span * 0.12
    ax_rad.set_xlim(min(text_xs) - pad_r, max(text_xs) + pad_r)
    ax_rad.set_ylim(min(text_ys) - pad_r, max(text_ys) + pad_r)
    ax_rad.set_aspect("equal")
    ax_rad.axis("off")
    ax_rad.set_title(f"{gene_symbol} — Global Gene Phylogeny (n={n_lf} homologs)", fontsize=10, fontweight="bold", loc="left")
    if subtitle_metrics:
        ax_rad.text(0.01, 0.02, subtitle_metrics, transform=ax_rad.transAxes, fontsize=7.8,
                    color="#2d3748", bbox={"boxstyle": "round,pad=0.25", "facecolor": "#f7fafc", "edgecolor": "#cbd5e0"})

    # --- Panel Right: Zoomed Clade around Focal Query + Closest Sister Donor Clade ---
    focal_leaves = [
        lf for lf in leaves
        if any(sub.lower() in lf.name.lower() for sub in highlight_substrings)
        or leaf_cat[lf.name] in ("Viridiplantae", "Rhodophyta", "Glaucophyta")
    ]
    sub_node = t
    if focal_leaves:
        # Pick the focal leaf matching highlight_substrings first, walk up until subtree includes >=8 donor sister leaves
        seed_lf = next((lf for lf in focal_leaves if any(s.lower() in lf.name.lower() for s in highlight_substrings)), focal_leaves[0])
        cur = seed_lf
        while cur.up is not None:
            cur = cur.up
            sub_lfs = cur.get_leaves()
            non_plant = sum(1 for x in sub_lfs if leaf_cat[x.name] not in ("Viridiplantae", "Rhodophyta", "Glaucophyta"))
            if non_plant >= 6 and len(sub_lfs) >= 14:
                sub_node = cur
                break
            if len(sub_lfs) > 48:
                break

    z_leaves = sub_node.get_leaves()
    if len(z_leaves) > 52:
        z_leaves = z_leaves[:52]
    nz = max(1, len(z_leaves))
    zy = {lf.name: float(i) for i, lf in enumerate(z_leaves)}

    # Rectangular cladogram for zoomed subtree
    z_x, z_y = {}, {}
    def walk_zoom(node):
        if node.is_leaf():
            if node.name not in zy:
                return None
            z_x[node] = 0.0
            z_y[node] = zy[node.name]
            return 0.0, zy[node.name]
        ch_res = [walk_zoom(c) for c in node.children]
        ch_res = [r for r in ch_res if r is not None]
        if not ch_res:
            return None
        d = 1.0 + max(r[0] for r in ch_res)
        ym = sum(r[1] for r in ch_res) / len(ch_res)
        z_x[node] = d
        z_y[node] = ym
        return d, ym

    walk_zoom(sub_node)
    max_zd = max(z_x.values()) if z_x else 1.0
    z_segs, z_cols = [], []
    for n in sub_node.traverse("preorder"):
        if n.is_leaf() or n not in z_x:
            continue
        valid_ch = [c for c in n.children if c in z_x]
        if not valid_ch:
            continue
        xp = max_zd - z_x[n]
        ys = [z_y[c] for c in valid_ch]
        cats = {leaf_cat.get(lf.name, "Unknown") for lf in n.get_leaves() if lf.name in zy}
        cp = GENE_TREE_PALETTE.get(next(iter(cats)), "#4a5568") if len(cats) == 1 else "#4a5568"
        z_segs.append([(xp, min(ys)), (xp, max(ys))])
        z_cols.append(cp)
        for c in valid_ch:
            xc = max_zd - z_x[c]
            ccats = {leaf_cat.get(lf.name, "Unknown") for lf in c.get_leaves() if lf.name in zy}
            cc = GENE_TREE_PALETTE.get(next(iter(ccats)), "#4a5568") if len(ccats) == 1 else "#4a5568"
            z_segs.append([(xp, z_y[c]), (xc, z_y[c])])
            z_cols.append(cc)
        sup = getattr(n, "support", None)
        if sup is not None and sup >= 0.70 and sup != 1.0:
            sup_txt = f"{sup*100:.0f}" if sup <= 1.0 else f"{sup:.0f}"
            ax_zoom.text(xp - 0.08, z_y[n] - 0.22, sup_txt, ha="right", va="bottom", fontsize=6.0, color="#b91c1c")

    ax_zoom.add_collection(LineCollection(z_segs, colors=z_cols, linewidths=1.0, capstyle="round", zorder=4))

    for i, lf in enumerate(z_leaves):
        cat = leaf_cat.get(lf.name, "Unknown")
        col = GENE_TREE_PALETTE.get(cat, "#cbd5e0")
        is_hit = any(s.lower() in lf.name.lower() for s in highlight_substrings)
        ax_zoom.add_patch(Rectangle((max_zd + 0.12, i - 0.48), max_zd * 0.95, 0.96,
                                    facecolor=col, edgecolor="none", alpha=(0.30 if is_hit else 0.14), zorder=2))
        lbl = ("* " if is_hit else "") + clean_gene_leaf_label(lf.name)
        ax_zoom.text(max_zd + 0.22, i, lbl, va="center", ha="left",
                     fontsize=(6.8 if is_hit else 6.0),
                     fontweight=("bold" if is_hit else "normal"),
                     color=("#9b1c1c" if is_hit else "#1a202c"), zorder=5)

    ax_zoom.set_xlim(-0.4, max_zd * 2.12)
    ax_zoom.set_ylim(nz - 0.2, -0.8)
    ax_zoom.axis("off")
    ax_zoom.set_title("Nested Recipient & Sister Donor Subtree", fontsize=10, fontweight="bold", loc="left")

    return save_pub_figure(fig, out_base)


def render_rectangular_clade_gene_tree(tree_path, gene_symbol, subtitle_metrics, tax, out_base,
                                       itol_dir=None, highlight_substrings=()):
    """Reproduce Figure S18-S24 left-panel rectangular phylogeny with shaded taxonomic blocks + Track A iTOL bundle."""
    t = _load_gene_tree_robust(tree_path)
    midpoint_root_safe(t)
    t.ladderize()
    leaves = t.get_leaves()
    n_lf = max(1, len(leaves))
    leaf_cat = {lf.name: classify_gene_leaf(lf.name, tax) for lf in leaves}

    # Build Track A iTOL bundle
    if itol_dir:
        b = ITOLBundleBuilder(itol_dir, f"genetree_{gene_symbol}", tree_path=tree_path)
        b.add_labels({lf.name: clean_gene_leaf_label(lf.name) for lf in leaves})
        tc_rows = []
        for lf in leaves:
            cat = leaf_cat[lf.name]
            col = GENE_TREE_PALETTE.get(cat, "#a0aec0")
            tc_rows.append(("range", lf.name, col, cat))
            if any(s.lower() in lf.name.lower() for s in highlight_substrings):
                tc_rows.append(("label", lf.name, "#dc2626", "bold", "1.2"))
        b.add_tree_colors(tc_rows)
        b.finalize()

    # Rectangular phylogram / cladogram
    fig_h = max(4.8, min(14.0, n_lf * 0.16 + 1.2))
    fig, ax = plt.subplots(figsize=(8.8, fig_h))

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

    max_x = max(x_of.values()) if x_of else 1.0
    max_x = max(1e-4, max_x)

    segs, cols = [], []
    for n in t.traverse("preorder"):
        if n.is_leaf():
            continue
        xp = x_of[n]
        ys = [y_node[c] for c in n.children]
        cats = {leaf_cat[lf.name] for lf in n.get_leaves()}
        cp = GENE_TREE_PALETTE.get(next(iter(cats)), "#333333") if len(cats) == 1 else "#333333"
        segs.append([(xp, min(ys)), (xp, max(ys))])
        cols.append(cp)
        for c in n.children:
            ccats = {leaf_cat[lf.name] for lf in c.get_leaves()}
            cc = GENE_TREE_PALETTE.get(next(iter(ccats)), "#333333") if len(ccats) == 1 else "#333333"
            segs.append([(xp, y_node[c]), (x_of[c], y_node[c])])
            cols.append(cc)
        sup = getattr(n, "support", None)
        if sup is not None and sup >= 0.70 and sup != 1.0 and n_lf <= 95:
            sup_str = f"{sup:.2f}" if sup <= 1.0 else f"{sup:.0f}"
            ax.text(xp, y_node[n] - 0.18, sup_str, ha="right", va="bottom", fontsize=5.2, color="#4a5568")

    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.85, capstyle="round", zorder=4))

    box_w = max_x * 1.18
    for i, lf in enumerate(leaves):
        cat = leaf_cat[lf.name]
        col = GENE_TREE_PALETTE.get(cat, "#cbd5e0")
        is_hit = any(s.lower() in lf.name.lower() for s in highlight_substrings)
        ax.add_patch(Rectangle((x_of[lf], i - 0.5), (max_x + box_w) - x_of[lf], 1.0,
                               facecolor=col, edgecolor="none", alpha=(0.34 if is_hit else 0.18), zorder=1))
        lbl = clean_gene_leaf_label(lf.name)
        ax.text(x_of[lf] + max_x * 0.015, i, lbl, va="center", ha="left",
                fontsize=(6.2 if n_lf <= 75 else 4.8),
                fontweight=("bold" if is_hit else "normal"),
                color=("#b91c1c" if is_hit else "#111111"), zorder=5)

    # Legend for present kingdoms
    present_cats = [c for c in GENE_TREE_PALETTE if c in set(leaf_cat.values())]
    handles = [Rectangle((0, 0), 1, 1, facecolor=GENE_TREE_PALETTE[c], alpha=0.55, label=c) for c in present_cats]
    if handles:
        ax.legend(handles=handles, loc="lower left", frameon=True, facecolor="white", framealpha=0.88, fontsize=6.8)

    title = f"Phylogenetic Tree of {gene_symbol}"
    if subtitle_metrics:
        title += f"  ({subtitle_metrics})"
    ax.set_title(title, fontsize=9.5, fontweight="bold", loc="left", pad=6)
    ax.set_xlim(-max_x * 0.05, max_x + box_w * 1.02)
    ax.set_ylim(n_lf - 0.2, -0.8)
    ax.axis("off")

    return save_pub_figure(fig, out_base)


def run_skill_gene_trees(ds, tax, outdir, tree_dir=None, highlight="Arabidopsis,Chlamydomonas,A044,A017"):
    """Render all supplied Newick gene trees (.treefile / .nwk) in radial-zoom (Fig 4A) & rectangular (Fig S18-S24) styles + iTOL bundles."""
    os.makedirs(outdir, exist_ok=True)
    hl = tuple(x.strip() for x in (highlight or "").split(",") if x.strip())

    # Index metrics by shortname / accession substring for automatic subtitle annotation
    rec_index = {}
    for recs in ds.records_by_species.values():
        for r in recs:
            rec_index[r["shortname"]] = r
            rec_index[r["gene_name"]] = r

    raw_files = []
    if tree_dir and os.path.isfile(tree_dir):
        raw_files.append(tree_dir)
    elif tree_dir and os.path.isdir(tree_dir):
        for fn in sorted(os.listdir(tree_dir)):
            if fn.endswith((".treefile", ".nwk", ".tree")):
                raw_files.append(os.path.join(tree_dir, fn))

    # Deduplicate splice isoforms sharing the same locus symbol (preferring primary non-_iso RefSeq accession)
    chosen_by_sym = {}
    for tp in raw_files:
        stem = os.path.basename(tp)
        for ext in (".rooted.nwk", ".treefile", ".nwk", ".tree"):
            if stem.endswith(ext):
                stem = stem[:-len(ext)]
                break
        raw_sym = stem.split("__")[0] if "__" in stem else stem[:28]
        base_sym = raw_sym[:-4] if raw_sym.endswith("_iso") else raw_sym
        prio = (
            0 if not raw_sym.endswith("_iso") else 1,
            0 if ("NP_1" in stem or "NP_5" in stem or "XP_001689" in stem) else 1,
            stem,
        )
        if base_sym not in chosen_by_sym or prio < chosen_by_sym[base_sym][0]:
            chosen_by_sym[base_sym] = (prio, tp, stem)

    cand_items = [(sym, info[1], info[2]) for sym, info in sorted(chosen_by_sym.items())]

    generated = []
    for sym, tp, stem in cand_items:
        # Match HGT metrics if available
        matched = None
        acc_part = stem.split("__", 1)[-1] if "__" in stem else stem
        for k, r in rec_index.items():
            if k and (k == acc_part or k in acc_part):
                matched = r
                break
        metrics_txt = ""
        if matched:
            parts = []
            if matched.get("ai") is not None:
                parts.append(f"AI={matched['ai']:.1f}")
            if matched.get("hu") is not None:
                parts.append(f"hU={matched['hu']:.1f}")
            if matched.get("hbl") is not None:
                parts.append(f"hBL={matched['hbl']:.2f}")
            metrics_txt = ", ".join(parts)

        itol_sub = os.path.join(outdir, f"itol_{sym}")
        p_rect = render_rectangular_clade_gene_tree(
            tp, sym, metrics_txt, tax,
            os.path.join(outdir, f"GeneTree_{sym}_Rectangular"),
            itol_dir=itol_sub,
            highlight_substrings=hl,
        )
        generated.extend(p_rect)
        if "AIH" in sym.upper() or len(cand_items) <= 10:
            p_rad = render_radial_zoom_gene_tree(
                tp, sym, metrics_txt, tax,
                os.path.join(outdir, f"GeneTree_{sym}_RadialZoom"),
                highlight_substrings=hl,
            )
            generated.extend(p_rad)
    return generated
