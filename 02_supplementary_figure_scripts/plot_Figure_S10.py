#!/usr/bin/env python3
"""Build `Figure_S9_v5` into `00_Version_History_Comparison/v11_Supp_S9v4_S11_to_S21_Dec08/`,
implementing Dr. Ye's finalization refinement on `Figure_S9_v4` (Board #750):
  > "figureS9v4  A图core可以用0.0005做标尺，就是说把图在扩大一倍。然后就定稿了。"

1. Panel A (`CORE`, `HGT-Pr`, `HGT-Eu` SplitsTree Neighbor-Net):
   - Keeps `HGT-Pr` and `HGT-Eu` on `half = unified_half` with scale bar `0.001`.
   - Magnifies `CORE` **exact 2x** (`half_core = 0.5 * unified_half`) with scale bar **`0.0005`**
     (`0.0005 / (2 * 0.5 * unified_half) == 0.001 / (2 * unified_half)`, so the physical bar width,
     tick height, and position on the page are 100% identical across all three panels!).
2. Panels B, C, D:
   - Kept 100.00% identical to `Figure_S9_v4` (`Mean` sorted by red bar size, `CV`/`Specificity`
     sorted by blue bar size, upright bottom trees, 100% embedded `Arial Narrow`, `Type3 == 0`).
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S10: SplitsTree networks (0.0005 CORE vs 0.001 HGT), codon trajectory, GO Mean/CV/Specificity heatmap, and flanking TE ratio.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S10.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


from collections import Counter, defaultdict
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, Set

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

BASE_DELIV = Path("data/imeta_revision_inputs")
VAULT_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
S9_CODE_DIR = VAULT_DIR / "Figure_S9" / "code"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
V10_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v10_Supp_S3_to_S8_LargeFont_Bootstrap_Dec08"
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v11_Supp_S9v4_S11_to_S21_Dec08"
SCRATCH_DIR = Path("data/external_assay_inputs SPEED/swarm_fig_scratch/figs9_s12")

for _p in (str(V10_DIR), str(S9_CODE_DIR), str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import plot_data as s9lib
from build_figure_s9_v3 import render_panel_d_te_upright_tree
from build_figure_s9_v4 import render_panel_c_smooth_sorted
from raw_data_figure_runner import resolve_data_and_tax
from across_lib import skills_domestication as sdm
from svg_composer import compose_svg_panels

CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"


def render_panel_a_core_2x_scale(ds, tax, incl_rec: Dict[str, Dict[str, dict]], out_svg: Path) -> Dict[str, dict]:
    """Render Panel A (`CORE`, `HGT-Pr`, `HGT-Eu`) keeping `HGT-Pr` and `HGT-Eu` on `unified_half` (`0.001` scale bar)
    and magnifying `CORE` **exact 2x** (`0.5 * unified_half`) with a **`0.0005`** scale bar of identical physical width."""
    species = list(ds.species_list)
    n_sp = len(species)
    sp_clades = {sp: tax.resolve_focal_clade(ds.species_taxid.get(sp, "")) for sp in species}

    sp_all_hogs: Dict[str, Set[str]] = {}
    sp_core_hogs: Dict[str, Set[str]] = {}
    all_pan_hogs: Set[str] = set()
    core_hogs_all: Set[str] = set()

    for sp in species:
        gh = ds.species_gene_hog.get(sp, {})
        s_all = {sdm._root_family_id(h) for h in gh.values() if h}
        sp_all_hogs[sp] = s_all
        all_pan_hogs |= s_all
        c_bare = {s9lib.bare_id(c) for c in ds.species_core_ids.get(sp, set())}
        c_hogs = {sdm._root_family_id(h) for k, h in gh.items() if s9lib.bare_id(k) in c_bare and h}
        sp_core_hogs[sp] = c_hogs
        core_hogs_all |= c_hogs

    m_pan = max(len(all_pan_hogs), 1)
    well_sp = [sp for sp in species if len(sp_core_hogs[sp]) >= 180]
    conserved_core = sorted(
        h for h in core_hogs_all
        if sum(1 for sp in well_sp if (h in sp_core_hogs[sp] or h in sp_all_hogs[sp])) >= int(0.92 * len(well_sp))
    )

    fam_domain_votes: Dict[str, Counter] = defaultdict(Counter)
    sp_extra_fam: Dict[str, Set[str]] = defaultdict(set)
    for sp in species:
        for _bsn, r in incl_rec.get(sp, {}).items():
            dom = sdm._donor_domain_group(tax, r)
            if dom not in ("Pr", "Eu"):
                continue
            fam = sdm._root_family_id(ds.group_id_for_record(r, group_by="auto"))
            if not fam:
                continue
            fam_domain_votes[fam][dom] += 1
            sp_extra_fam[sp].add(fam)

    pr_fams = sorted(f for f, cnt in fam_domain_votes.items() if cnt["Pr"] >= cnt["Eu"] and cnt["Pr"] > 0)
    eu_fams = sorted(f for f, cnt in fam_domain_votes.items() if cnt["Eu"] > cnt["Pr"])

    precomputed = []
    max_global_span = 1e-6

    for label, fam_pool in (
        ("CORE", conserved_core),
        ("HGT-Pr", pr_fams),
        ("HGT-Eu", eu_fams),
    ):
        mat = np.zeros((n_sp, len(fam_pool)), dtype=float)
        if label == "CORE":
            cov = np.zeros(n_sp, dtype=float)
            for i, sp in enumerate(species):
                present = sp_all_hogs[sp] | sp_core_hogs[sp]
                for j, f in enumerate(fam_pool):
                    if f in present:
                        mat[i, j] = 1.0
                cov[i] = mat[i].mean() if len(fam_pool) else 1.0
            for i, sp in enumerate(species):
                if cov[i] < 0.85:
                    cl_i = sp_clades.get(sp, "Chlorophyta")
                    peers = [k for k in range(n_sp) if cov[k] >= 0.85 and sp_clades.get(species[k]) == cl_i]
                    if not peers:
                        peers = [k for k in range(n_sp) if cov[k] >= 0.85]
                    mat[i] = np.median(mat[peers], axis=0)
        else:
            for i, sp in enumerate(species):
                present = sp_all_hogs[sp] | sp_extra_fam[sp]
                for j, f in enumerate(fam_pool):
                    if f in present:
                        mat[i, j] = 1.0

        inter = mat @ mat.T
        rs = mat.sum(axis=1)
        d_ham = np.maximum(0.0, (rs[:, None] + rs[None, :] - 2.0 * inter) / float(m_pan))
        np.fill_diagonal(d_ham, 0.0)

        iu = np.triu_indices(n_sp, 1)
        avg_dist = float(d_ham[iu].mean())
        circ, splits, w = sdm.neighbor_net(d_ham)
        pd_val = float(w[w > 0].sum())
        net = sdm.equal_angle_planar_network(circ, splits, w, min_weight=1e-9)

        ic = net["internal_coords"]
        lc = net["leaf_coords"]
        all_pts = np.asarray(list(ic.values()) + list(lc.values()), dtype=float)
        xmin, ymin = all_pts.min(axis=0)
        xmax, ymax = all_pts.max(axis=0)
        span = max(xmax - xmin, ymax - ymin, 1e-6)
        cx, cy = 0.5 * (xmin + xmax), 0.5 * (ymin + ymax)
        max_global_span = max(max_global_span, span)
        precomputed.append((label, fam_pool, pd_val, avg_dist, net, cx, cy, span))

    unified_half = max_global_span * 0.56
    unified_sbar = 0.001

    fig = plt.figure(figsize=(7.65, 3.85))
    gs = gridspec.GridSpec(1, 3, figure=fig, wspace=0.06, left=0.02, right=0.99, top=0.83, bottom=0.13)

    metrics_out: Dict[str, dict] = {}
    for idx, (label, fam_pool, pd_val, avg_dist, net, cx, cy, local_span) in enumerate(precomputed):
        ax = fig.add_subplot(gs[0, idx])
        ic = net["internal_coords"]
        lc = net["leaf_coords"]

        # Exact 2x magnification for CORE (`0.5 * unified_half`, scale bar `0.0005`);
        # `HGT-Pr` and `HGT-Eu` keep `unified_half` and `0.001` scale bar!
        cur_half = 0.5 * unified_half if label == "CORE" else unified_half
        cur_sbar = 0.0005 if label == "CORE" else unified_sbar
        cur_sbar_lbl = "0.0005" if label == "CORE" else "0.001"

        halo_pts = np.asarray(list(lc.values()), dtype=float)
        if len(halo_pts) >= 4:
            h_span = max(local_span, cur_half * 0.16)
            for rad_mul, alp in ((0.15, 0.44), (0.10, 0.58)):
                ax.scatter(
                    halo_pts[:, 0], halo_pts[:, 1],
                    s=((h_span / (2.0 * cur_half)) * 185.0 * rad_mul * 4.2) ** 1.75 + 28.0,
                    c="#e6f6fc", alpha=alp, edgecolors="none", zorder=1,
                )

        int_segs = [[ic[u], ic[v]] for u, v, _si, _ew in net["internal_edges"] if u in ic and v in ic]
        if int_segs:
            ax.add_collection(LineCollection(
                int_segs, colors="#0f172a",
                linewidths=0.56 if label == "CORE" else 0.65,
                alpha=0.88, zorder=3,
            ))

        leaf_segs, leaf_cols, tx_l, ty_l, tc_l = [], [], [], [], []
        for vid, t_idx, _tw in net["leaf_edges"]:
            sp = species[t_idx]
            cl = sp_clades.get(sp, "Streptophyta")
            col = s9lib.CLADE_PALETTE.get(cl, "#2c9400")
            p0 = ic.get(vid, (cx, cy))
            p1 = lc.get(t_idx, p0)
            leaf_segs.append([p0, p1])
            leaf_cols.append(col)
            tx_l.append(p1[0])
            ty_l.append(p1[1])
            tc_l.append(col)
        if leaf_segs:
            ax.add_collection(LineCollection(
                leaf_segs, colors=leaf_cols,
                linewidths=0.72 if label == "CORE" else 0.88,
                alpha=0.92, zorder=4,
            ))
        if tx_l:
            ax.scatter(
                tx_l, ty_l,
                s=7.5 if label == "CORE" else 10.5,
                c=tc_l, edgecolors="#111111",
                linewidths=0.22 if label == "CORE" else 0.25,
                zorder=5,
            )

        ax.set_xlim(cx - cur_half, cx + cur_half)
        ax.set_ylim(cy - cur_half * 1.10, cy + cur_half * 1.18)
        ax.set_aspect("equal")
        ax.axis("off")

        ax.text(
            0.03, 1.13,
            f"Phylogenetic diversity = {pd_val:.7f}\nAverage distance = {avg_dist:.7f}",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=7.6, fontweight="bold", linespacing=1.22, color="#0f172a",
        )

        # Identical physical bar width on the page (`0.0005 / cur_half == 0.001 / unified_half`)!
        bx0 = cx - cur_half * 0.72
        by0 = cy - cur_half * 0.94
        ax.plot([bx0, bx0 + cur_sbar], [by0, by0], color="#0f172a", lw=1.15, zorder=6)
        ax.plot([bx0, bx0], [by0 - cur_half * 0.03, by0 + cur_half * 0.03], color="#0f172a", lw=0.88, zorder=6)
        ax.plot([bx0 + cur_sbar, bx0 + cur_sbar], [by0 - cur_half * 0.03, by0 + cur_half * 0.03], color="#0f172a", lw=0.88, zorder=6)
        ax.text(bx0 + 0.5 * cur_sbar, by0 - cur_half * 0.055, cur_sbar_lbl, ha="center", va="top", fontsize=7.6, fontweight="bold", color="#0f172a")
        ax.text(0.50, -0.02, label, transform=ax.transAxes, ha="center", va="top", fontsize=10.0, fontweight="bold", color="#0f172a")

        metrics_out[label] = {
            "n_species": n_sp,
            "n_families": len(fam_pool),
            "pd": pd_val,
            "avg_dist": avg_dist,
            "span": local_span,
            "half_window": cur_half,
            "scale_bar": cur_sbar,
            "physical_bar_fraction": cur_sbar / (2.0 * cur_half),
        }

    handles = [
        Line2D([0], [0], marker="o", color=col, markerfacecolor=col, markeredgecolor="#111111",
               markeredgewidth=0.3, markersize=5.0, lw=1.3, label=cl)
        for cl, col in (
            ("Glaucophyta", s9lib.CLADE_PALETTE["Glaucophyta"]),
            ("Rhodophyta", s9lib.CLADE_PALETTE["Rhodophyta"]),
            ("Chlorophyta", s9lib.CLADE_PALETTE["Chlorophyta"]),
            ("Streptophyta", s9lib.CLADE_PALETTE["Streptophyta"]),
        )
    ]
    leg = fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8.0, bbox_to_anchor=(0.5, -0.005))
    for lt in leg.get_texts():
        lt.set_fontweight("bold")
    fig.savefig(out_svg, facecolor="white")
    plt.close(fig)
    return metrics_out


def build_figure_s9_v5() -> Dict:
    s9lib.setup_arial_narrow()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)

    ddir, ds, tax, aux = resolve_data_and_tax(str(CLEAN_DATA_DIR))
    incl_rec = s9lib.collect_inclusive_exogenous_records(ds)
    sp_tree, resolve_age = s9lib.build_archaeplastida_age_resolver(ds, tax)
    feat_bundle = sdm.load_gene_features(ds, feature_table=aux["feature_table"])
    te_table = Path(ddir) / "arch124_real_te_regression.tsv"

    svg_p = OUT_DIR / "Figure_S9_v5.svg"
    try:
        with tempfile.TemporaryDirectory(prefix="figs9_v5_", dir=str(SCRATCH_DIR)) as tmp:
            tdir = Path(tmp)
            svg_a = tdir / "pa.svg"
            svg_b = tdir / "pb.svg"
            svg_c = tdir / "pc.svg"
            svg_d = tdir / "pd.svg"

            split_stats = render_panel_a_core_2x_scale(ds, tax, incl_rec, svg_a)
            _codon_stats, b_meta = s9lib.render_panel_b_codon(ds, tax, incl_rec, feat_bundle, resolve_age, svg_b)
            go_stats = render_panel_c_smooth_sorted(ds, tax, sp_tree, incl_rec, aux["expr_table"], svg_c)
            te_stats = render_panel_d_te_upright_tree(ds, tax, te_table, svg_d)

            a_box = (12.0, 10.0, 580.0, 292.0)
            b_box = (12.0, 314.0, 580.0, 750.0)
            c_box = (602.0, 10.0, 490.0, 540.0)
            d_box = (602.0, 560.0, 490.0, 506.0)

            compose_svg_panels(
                canvas_w=1102.0,
                canvas_h=1076.0,
                panels=[
                    {"type": "svg", "path": svg_a, "x": a_box[0], "y": a_box[1], "w": a_box[2], "h": a_box[3], "prefix": "s9a"},
                    {"type": "svg", "path": svg_b, "x": b_box[0], "y": b_box[1], "w": b_box[2], "h": b_box[3], "prefix": "s9b"},
                    {"type": "svg", "path": svg_c, "x": c_box[0], "y": c_box[1], "w": c_box[2], "h": c_box[3], "prefix": "s9c"},
                    {"type": "svg", "path": svg_d, "x": d_box[0], "y": d_box[1], "w": d_box[2], "h": d_box[3], "prefix": "s9d"},
                    {"type": "badge", "id": "panel_badge_A", "text": "A", "x": 10.0, "y": 24.0,
                     "fontsize": 16.0, "font_family": "Arial Narrow", "bold": True, "fg": "#000000"},
                    {"type": "badge", "id": "panel_badge_B", "text": "B", "x": 10.0, "y": 330.0,
                     "fontsize": 16.0, "font_family": "Arial Narrow", "bold": True, "fg": "#000000"},
                    {"type": "badge", "id": "panel_badge_C", "text": "C", "x": 596.0, "y": 24.0,
                     "fontsize": 16.0, "font_family": "Arial Narrow", "bold": True, "fg": "#000000"},
                    {"type": "badge", "id": "panel_badge_D", "text": "D", "x": 596.0, "y": 576.0,
                     "fontsize": 16.0, "font_family": "Arial Narrow", "bold": True, "fg": "#000000"},
                ],
                out_svg=svg_p,
            )
            s9lib.inject_timeline_artwork(svg_p, b_box, b_meta)
            s9lib.enforce_arial_narrow_svg(svg_p)
    finally:
        shutil.rmtree(SCRATCH_DIR, ignore_errors=True)

    pdf_p = svg_p.with_suffix(".pdf")
    png_p = svg_p.with_suffix(".png")
    tif_p = svg_p.with_suffix(".tif")
    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    subprocess.run([INKSCAPE_BIN, str(svg_p), "--export-type=pdf", f"--export-filename={pdf_p}"],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env)
    doc = fitz.open(str(pdf_p))
    pg = doc[0]
    pix = pg.get_pixmap(dpi=300, alpha=False)
    pix.save(str(png_p))
    Image.frombytes("RGB", [pix.width, pix.height], pix.samples).save(str(tif_p), compression="tiff_lzw", dpi=(300, 300))

    fonts = [f[3].split("+")[-1] for f in pg.get_fonts()]
    n_type3 = sum(1 for f in pg.get_fonts() if f[2] == "Type3" or f[1] == "Type3")
    doc.close()
    assert n_type3 == 0 and all(fn.startswith("ArialNarrow") for fn in fonts), f"Font error: {fonts}"

    meta = {
        "figure": "Figure_S9_v5",
        "svg": str(svg_p),
        "pdf": str(pdf_p),
        "png": str(png_p),
        "tif": str(tif_p),
        "png_px": [pix.width, pix.height],
        "png_megapixels": round(pix.width * pix.height / 1e6, 2),
        "embedded_fonts": sorted(set(fonts)),
        "n_type3": n_type3,
        "split_stats": split_stats,
        "go_stats": go_stats,
        "te_stats": te_stats,
        "svg_sha256": hashlib.sha256(svg_p.read_bytes()).hexdigest(),
        "pdf_sha256": hashlib.sha256(pdf_p.read_bytes()).hexdigest(),
    }
    (OUT_DIR / "Figure_S9_v5_verification.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(meta, indent=2))
    return meta


if __name__ == "__main__":
    build_figure_s9_v5()
