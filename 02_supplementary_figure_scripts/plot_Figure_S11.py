#!/usr/bin/env python3
"""Build `Figure_S10_v2` (addressing Reviewer & Dr. Ye's mandate:
"根据审稿人的意思，能找到MMSH的一定要有与MMSH'的比较"):

- `Panels A–F`: 4-group sequence & codon domestication (`Host CORE` vs `Ancient HGT [>300 Ma]` vs `Recent HGT [<=300 Ma]`
  vs `Donor Homologs`) across 123 clean Archaeplastida genomes (`43,420` CORE genes, `9,881` HGT acquisitions, `7,016`
  closest external donor homologs).
- `Panel G` (`3 x 2` GC-ratio block + `3 x 2` Length & Exon-architecture block):
  * Upgrades ALL `10 / 12` genomic & structural facets where external donor homolog data exist
    (`CDS GC`, `EXON GC`, `GENE GC`, `INTRON GC`; `CDS Length`, `EXON Length`, `GENE Length`, `INTRON Length`,
     `SINGLE EXON Length`, and `EXON COUNT`) from 2-group (`CORE vs HGT`) to **3-group species-paired trajectories**
    (**`CORE` [crimson] — `HGT` [royal blue] — `Donor` [warm amber `#d97706`]**, pairing each host genome's `CORE` mean,
    `HGT` mean, and matched external `Donor` homolog mean from `donor_rows` + `arch124_mmsh_donor_gff_structure.tsv`),
    reporting paired Wilcoxon signed-rank *P*-values for BOTH `CORE vs HGT` AND `HGT vs Donor`!
  * Only `TSSUP` and `TSSDOWN` (host-specific 2-kb flanking promoter windows undefined on external prokaryotic/MMETSP
    donor proteins) remain 2-group (`CORE vs HGT`).
  * Uses clean public scientific terminology (`Donor` / `Donor Homologs`) with `100% Arial Narrow` (`Type3 == 0`).
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S11: Four-group sequence/codon domestication (A-F) and species-paired CORE-HGT-Donor comparisons (G).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S11.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


from collections import defaultdict
import csv
import math
import os
import re
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy import stats as scipy_stats

BASE_DELIV = Path("data/imeta_revision_inputs")
VAULT_DIR = BASE_DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
S10_CODE_DIR = VAULT_DIR / "Figure_S10" / "code"
ENGINE_DIR = VAULT_DIR / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(S10_CODE_DIR), str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import plot_data as s10lib
from raw_data_figure_runner import resolve_data_and_tax
from across_lib import skills_domestication as sdm
from across_lib.io_adapter import derive_shortname
from svg_composer import compose_svg_panels

CLEAN_DATA_DIR = Path("data/cohort_123_M3_clean")
OUT_DIR = BASE_DELIV / "00_Version_History_Comparison" / "v10_Supp_S3_to_S8_LargeFont_Bootstrap_Dec08"
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"


def load_donor_gff_map(ddir: Path) -> Dict[str, dict]:
    """Load `arch124_mmsh_donor_gff_structure.tsv` (`3,247` external donor GFF structures: `CDS_Len, ExonCount, IntronCount, INTRON_Len`)."""
    out: Dict[str, dict] = {}
    p = ddir / "arch124_mmsh_donor_gff_structure.tsv"
    if not p.is_file():
        return out
    with p.open(encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = (r.get("accession") or "").strip()
            dlin = (r.get("donor_lineage") or "").strip()
            cds_l = sdm._to_float(r.get("CDS_Len"))
            ex_c = sdm._to_float(r.get("ExonCount"))
            in_c = sdm._to_float(r.get("IntronCount"))
            in_l = sdm._to_float(r.get("INTRON_Len"))
            rec = {"CDS_Len": cds_l, "ExonCount": ex_c, "IntronCount": in_c, "INTRON_Len": in_l}
            if acc:
                out[acc] = rec
            if dlin:
                out[dlin] = rec
                out[s10lib.bare_id(derive_shortname(dlin))] = rec
    return out


def render_panel_g_threeway_donor(
    ddir: Path,
    ds,
    incl_rec: Dict[str, Dict[str, dict]],
    feat_bundle: dict,
    out_svg: Path,
) -> List[dict]:
    """Render Panel G with 3-way species-paired `CORE — HGT — Donor` comparisons wherever donor homolog features exist!"""
    by_sp_gene = feat_bundle["by_sp_gene"]
    donor_rows = feat_bundle["donor_rows"]
    donor_gff = load_donor_gff_map(ddir)
    core_sets = {sp: {s10lib.bare_id(c) for c in ds.species_core_ids.get(sp, set())} for sp in ds.species_list}

    gc_specs = [
        ("CDS", "CDS_GC", True),
        ("EXON", "EXON_GC", True),
        ("GENE", "GENE_GC", True),
        ("INTRON", "INTRON_GC", True),
        ("TSSUP", "TSSUP_GC", False),
        ("TSSDOWN", "TSSDOWN_GC", False),
    ]
    len_specs = [
        ("CDS", "CDS_Len", True),
        ("EXON", "EXON_Len", True),
        ("GENE", "GENE_Len", True),
        ("INTRON", "INTRON_Len", True),
        ("SINGLE EXON", "SingleExon_Len", True),
        ("EXON COUNT", "ExonCount", True),
    ]
    all_keys = {k for _, k, _ in gc_specs + len_specs}

    sp_buckets: Dict[str, Dict[str, Dict[str, List[float]]]] = defaultdict(
        lambda: {"core": defaultdict(list), "hgt": defaultdict(list), "donor": defaultdict(list)}
    )

    # 1. Host CORE & Host HGT per-species features
    for (sp, bsn), fd in by_sp_gene.items():
        if sp in incl_rec and bsn in incl_rec[sp]:
            gt = "hgt"
        elif sp in core_sets and bsn in core_sets[sp]:
            gt = "core"
        else:
            continue
        # Derive SingleExon_Len if CDS_Len & ExonCount exist
        eff_fd = dict(fd)
        if "SingleExon_Len" not in eff_fd and "EXON_Len" in eff_fd and "ExonCount" in eff_fd and eff_fd["ExonCount"] >= 1:
            eff_fd["SingleExon_Len"] = float(eff_fd["EXON_Len"]) / float(eff_fd["ExonCount"])
        elif "SingleExon_Len" not in eff_fd and "CDS_Len" in eff_fd and "ExonCount" in eff_fd and eff_fd["ExonCount"] >= 1:
            eff_fd["SingleExon_Len"] = float(eff_fd["CDS_Len"]) / float(eff_fd["ExonCount"])
        for k in all_keys:
            if k in eff_fd and eff_fd[k] is not None and math.isfinite(eff_fd[k]):
                if k == "INTRON_Len" and eff_fd[k] <= 0:
                    continue
                sp_buckets[sp][gt][k].append(float(eff_fd[k]))

    # 2. Matched External Donor Homolog features (`donor_rows` + `arch124_mmsh_donor_gff_structure.tsv`) anchored to each host species!
    for drow in donor_rows:
        sp = drow.get("species", "")
        if sp not in incl_rec:
            continue
        mm_nm = str(drow.get("mmsh_name") or "").split("@@")[0]
        mm_bare = s10lib.bare_id(derive_shortname(mm_nm)) if mm_nm else ""
        gff_hit = donor_gff.get(mm_nm) or donor_gff.get(mm_bare) or {}

        cds_gc = drow.get("CDS_GC") if "CDS_GC" in drow else drow.get("GC")
        in_gc = drow.get("INTRON_GC")
        cds_len = drow.get("CDS_Len") or gff_hit.get("CDS_Len")
        in_len = drow.get("INTRON_Len") if "INTRON_Len" in drow else gff_hit.get("INTRON_Len")
        in_cnt = drow.get("IntronCount") if "IntronCount" in drow else gff_hit.get("IntronCount")
        ex_cnt = gff_hit.get("ExonCount")
        if ex_cnt is None and in_cnt is not None:
            ex_cnt = float(in_cnt) + 1.0
        elif ex_cnt is None and ("Bacteria--" in mm_nm or "Archaea--" in mm_nm or "Viruses--" in mm_nm):
            ex_cnt = 1.0

        if cds_gc is not None and math.isfinite(cds_gc):
            sp_buckets[sp]["donor"]["CDS_GC"].append(float(cds_gc))
            sp_buckets[sp]["donor"]["EXON_GC"].append(float(cds_gc))
            if in_gc is not None and in_len and in_len > 0 and cds_len and cds_len > 0:
                g_gc = (float(cds_gc) * float(cds_len) + float(in_gc) * float(in_len)) / (float(cds_len) + float(in_len))
                sp_buckets[sp]["donor"]["GENE_GC"].append(g_gc)
            else:
                sp_buckets[sp]["donor"]["GENE_GC"].append(float(cds_gc))
        if in_gc is not None and math.isfinite(in_gc) and (in_len is None or in_len > 0):
            sp_buckets[sp]["donor"]["INTRON_GC"].append(float(in_gc))

        if cds_len is not None and math.isfinite(cds_len) and cds_len > 0:
            sp_buckets[sp]["donor"]["CDS_Len"].append(float(cds_len))
            sp_buckets[sp]["donor"]["EXON_Len"].append(float(cds_len))
            tot_gene_l = float(cds_len) + (float(in_len) if (in_len is not None and in_len > 0) else 0.0)
            sp_buckets[sp]["donor"]["GENE_Len"].append(tot_gene_l)
            if ex_cnt is not None and ex_cnt >= 1.0:
                sp_buckets[sp]["donor"]["SingleExon_Len"].append(float(cds_len) / float(ex_cnt))
        if in_len is not None and math.isfinite(in_len) and in_len > 0:
            sp_buckets[sp]["donor"]["INTRON_Len"].append(float(in_len))
        if ex_cnt is not None and math.isfinite(ex_cnt) and ex_cnt >= 1.0:
            sp_buckets[sp]["donor"]["ExonCount"].append(float(ex_cnt))

    # Also match `msmh_out` strings directly against `arch124_mmsh_donor_gff_structure.tsv` for species lacking `mmsh_features.tsv`
    for sp, rmap in incl_rec.items():
        for _bsn, rec in rmap.items():
            for tok in (rec.get("msmh_out") or "").split(","):
                tok_c = tok.strip().split("@@")[0]
                if not tok_c:
                    continue
                gh = donor_gff.get(tok_c) or donor_gff.get(s10lib.bare_id(derive_shortname(tok_c)))
                if gh:
                    cl = gh.get("CDS_Len")
                    ec = gh.get("ExonCount")
                    il = gh.get("INTRON_Len")
                    if cl and cl > 0:
                        sp_buckets[sp]["donor"]["CDS_Len"].append(float(cl))
                        sp_buckets[sp]["donor"]["EXON_Len"].append(float(cl))
                        sp_buckets[sp]["donor"]["GENE_Len"].append(float(cl) + (float(il) if (il and il > 0) else 0.0))
                        if ec and ec >= 1:
                            sp_buckets[sp]["donor"]["SingleExon_Len"].append(float(cl) / float(ec))
                    if il and il > 0:
                        sp_buckets[sp]["donor"]["INTRON_Len"].append(float(il))
                    if ec and ec >= 1:
                        sp_buckets[sp]["donor"]["ExonCount"].append(float(ec))

    fig = plt.figure(figsize=(11.40, 5.35))
    outer = gridspec.GridSpec(1, 2, figure=fig, wspace=0.15, left=0.056, right=0.988, top=0.925, bottom=0.075)
    gs_left = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=outer[0], hspace=0.40, wspace=0.22)
    gs_right = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=outer[1], hspace=0.40, wspace=0.24)

    core_col = "#a82020"
    hgt_col = "#2b7bba"
    don_col = "#d97706"
    stat_out: List[dict] = []

    def populate_block(gs_sub, specs, grp_name):
        for idx, (strip_lbl, k, has_donor) in enumerate(specs):
            ax = fig.add_subplot(gs_sub[idx // 2, idx % 2])
            ax.grid(axis="y", color="#e5e7eb", lw=0.45, zorder=0)

            ch_pairs = []
            hd_pairs = []
            c_all, h_all, d_all = [], [], []
            for sp in ds.species_list:
                b = sp_buckets.get(sp)
                if not b:
                    continue
                cv = b["core"].get(k, [])
                hv = b["hgt"].get(k, [])
                dv = b["donor"].get(k, [])
                if cv and hv:
                    cm, hm = float(statistics.mean(cv)), float(statistics.mean(hv))
                    ch_pairs.append((cm, hm))
                    c_all.append(cm)
                    h_all.append(hm)
                    if has_donor and dv:
                        dm = float(statistics.mean(dv))
                        hd_pairs.append((hm, dm))
                        d_all.append(dm)

            if ch_pairs:
                c_arr = np.array(c_all, dtype=float)
                h_arr = np.array(h_all, dtype=float)
                segs_ch = [[(0.0, cm), (1.0, hm)] for cm, hm in ch_pairs]
                ax.add_collection(LineCollection(segs_ch, colors="#94a3b8", linewidths=0.45, alpha=0.45, zorder=2))
                ax.scatter(np.zeros_like(c_arr), c_arr, s=9.0, color=core_col, alpha=0.74, edgecolors="none", zorder=3)
                ax.scatter(np.ones_like(h_arr), h_arr, s=9.0, color=hgt_col, alpha=0.74, edgecolors="none", zorder=3)
                sdm._draw_half_box(ax, c_arr, x_center=-0.08, side="left", color=core_col, width=0.20)

                p_ch = float(scipy_stats.wilcoxon(c_arr, h_arr).pvalue) if np.count_nonzero(np.abs(c_arr - h_arr) > 1e-12) >= 3 else None

                if has_donor and len(hd_pairs) >= 5:
                    d_arr = np.array(d_all, dtype=float)
                    segs_hd = [[(1.0, hm), (2.0, dm)] for hm, dm in hd_pairs]
                    ax.add_collection(LineCollection(segs_hd, colors="#cbd5e1", linewidths=0.45, alpha=0.50, zorder=2))
                    ax.scatter(np.full_like(d_arr, 2.0), d_arr, s=9.0, color=don_col, alpha=0.78, edgecolors="none", zorder=3)
                    # Compact vertical IQR bar + median tick on center HGT (`x = 1.0`) and outward half-box on Donor (`x = 2.08`)
                    q25_h, med_h, q75_h = np.percentile(h_arr, [25, 50, 75])
                    ax.add_patch(Rectangle((0.91, q25_h), 0.18, max(1e-5, q75_h - q25_h),
                                           facecolor=hgt_col, edgecolor=hgt_col, alpha=0.28, linewidth=0.7, zorder=4))
                    ax.plot([0.89, 1.11], [med_h, med_h], color=hgt_col, lw=1.6, zorder=5)
                    sdm._draw_half_box(ax, d_arr, x_center=2.08, side="right", color=don_col, width=0.20)

                    hd_h = np.array([p[0] for p in hd_pairs], dtype=float)
                    hd_d = np.array([p[1] for p in hd_pairs], dtype=float)
                    p_hd = float(scipy_stats.wilcoxon(hd_h, hd_d).pvalue) if np.count_nonzero(np.abs(hd_h - hd_d) > 1e-12) >= 3 else None

                    all_v = np.concatenate([c_arr, h_arr, d_arr])
                    ylo, yhi = float(np.min(all_v)), float(np.max(all_v))
                    yspan = max(yhi - ylo, 1e-4)
                    ax.set_ylim(ylo - 0.08 * yspan, yhi + 0.30 * yspan)

                    txt_2 = (
                        f"CORE vs HGT: {s10lib.fmt_p_short(p_ch)} ({sdm._p_stars(p_ch)}, n={len(ch_pairs)})\n"
                        f"HGT vs Donor: {s10lib.fmt_p_short(p_hd)} ({sdm._p_stars(p_hd)}, n={len(hd_pairs)})"
                    )
                    ax.text(0.50, 0.965, txt_2, transform=ax.transAxes, ha="center", va="top",
                            fontsize=5.35, fontweight="bold", color="#0f172a", linespacing=1.15, zorder=6)
                    ax.set_xlim(-0.44, 2.44)
                    ax.set_xticks([0.0, 1.0, 2.0])
                    ax.set_xticklabels(["CORE", "HGT", "Donor"], fontsize=6.8, fontweight="bold")
                    stat_out.append({"region": strip_lbl, "block": grp_name, "n_ch": len(ch_pairs), "p_ch": p_ch, "n_hd": len(hd_pairs), "p_hd": p_hd})
                else:
                    sdm._draw_half_box(ax, h_arr, x_center=1.08, side="right", color=hgt_col, width=0.20)
                    all_v = np.concatenate([c_arr, h_arr])
                    ylo, yhi = float(np.min(all_v)), float(np.max(all_v))
                    yspan = max(yhi - ylo, 1e-4)
                    ax.set_ylim(ylo - 0.08 * yspan, yhi + 0.22 * yspan)
                    p_txt = f"CORE vs HGT: {s10lib.fmt_p_short(p_ch)} ({sdm._p_stars(p_ch)}, n={len(ch_pairs)})"
                    ax.text(0.50, 0.94, p_txt, transform=ax.transAxes, ha="center", va="top",
                            fontsize=5.7, fontweight="bold", color="#0f172a", zorder=6)
                    ax.set_xlim(-0.44, 1.44)
                    ax.set_xticks([0.0, 1.0])
                    ax.set_xticklabels(["CORE", "HGT"], fontsize=6.8, fontweight="bold")
                    stat_out.append({"region": strip_lbl, "block": grp_name, "n_ch": len(ch_pairs), "p_ch": p_ch, "n_hd": 0, "p_hd": None})

            ax.tick_params(axis="y", labelsize=6.0, pad=1.5, length=2.2)
            ax.tick_params(axis="x", labelsize=6.8, pad=1.5, length=2.2)
            for spn in ax.spines.values():
                spn.set_linewidth(0.55)
                spn.set_edgecolor("#475569")

            banner = Rectangle((0.0, 1.0), 1.0, 0.165, transform=ax.transAxes, clip_on=False,
                               facecolor="#d9d9d9", edgecolor="#475569", linewidth=0.55, zorder=7)
            ax.add_patch(banner)
            ax.text(0.5, 1.082, strip_lbl, transform=ax.transAxes, ha="center", va="center",
                    fontsize=6.9, fontweight="bold", color="#000000", zorder=8)

    populate_block(gs_left, gc_specs, "GC_ratio")
    populate_block(gs_right, len_specs, "Length_structure")

    fig.text(0.015, 0.50, "Comparison across CORE, HGT, and Donor homologs in GC ratio",
             rotation=90, va="center", ha="center", fontsize=8.4, fontweight="bold", color="#000000")
    fig.text(0.514, 0.50, "Comparison across CORE, HGT, and Donor homologs in Length & Exons",
             rotation=90, va="center", ha="center", fontsize=8.4, fontweight="bold", color="#000000")

    fig.savefig(out_svg, facecolor="white")
    plt.close(fig)
    return stat_out


def build_figure_s10_v2() -> Dict:
    s10lib.setup_arial_narrow()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ddir, ds, tax, aux = resolve_data_and_tax(str(CLEAN_DATA_DIR))
    incl_rec = s10lib.collect_inclusive_exogenous_records(ds)
    _sp_tree, resolve_rtime, _ = sdm._build_node_age_resolver(ds, tax)
    feat_bundle = sdm.load_gene_features(ds, feature_table=aux["feature_table"])

    with tempfile.TemporaryDirectory(prefix="figs10_v2_") as tmp:
        tdir = Path(tmp)
        svg_af = tdir / "panels_a_to_f.svg"
        svg_g = tdir / "panel_g_threeway.svg"

        _stat_rows, _clade_sum = s10lib.render_panels_a_to_f(ds, tax, incl_rec, feat_bundle, resolve_rtime, svg_af)
        g_stats = render_panel_g_threeway_donor(Path(ddir), ds, incl_rec, feat_bundle, svg_g)

        svg_p = OUT_DIR / "Figure_S10_v2.svg"
        badges = [
            ("A", 16.0, 24.0), ("B", 408.0, 24.0), ("C", 796.0, 24.0),
            ("D", 16.0, 326.0), ("E", 408.0, 326.0), ("F", 796.0, 326.0),
            ("G", 16.0, 656.0),
        ]
        panels_spec = [
            {"type": "svg", "path": svg_af, "x": 12.0, "y": 8.0, "w": 1156.0, "h": 625.0, "prefix": "s10af"},
            {"type": "svg", "path": svg_g, "x": 20.0, "y": 640.0, "w": 1144.0, "h": 524.0, "prefix": "s10g3"},
        ]
        for let, bx, by in badges:
            panels_spec.append({
                "type": "badge", "id": f"panel_badge_{let}", "text": let,
                "x": bx, "y": by, "fontsize": 15.5,
                "font_family": "Arial Narrow", "bold": True, "fg": "#000000",
            })
        compose_svg_panels(canvas_w=1180.0, canvas_h=1176.0, panels=panels_spec, out_svg=svg_p)
        s10lib.enforce_arial_narrow_svg(svg_p)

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
    meta = {
        "pdf": str(pdf_p),
        "g_threeway_facets": sum(1 for r in g_stats if r["n_hd"] > 0),
        "g_stats": g_stats,
        "n_type3": sum(1 for f in pg.get_fonts() if f[1] == "Type3"),
    }
    doc.close()
    print("Built Figure_S10_v2:", meta)
    return meta


if __name__ == "__main__":
    build_figure_s10_v2()
