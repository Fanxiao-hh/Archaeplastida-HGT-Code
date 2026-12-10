#!/usr/bin/env python3
"""Standalone 0-Token Raw-Data Computation & 4-Layer SVG Builder for `Figure_S5`.

Reproduces Original iMeta Figure S5 / TU100Pro Figure S8 (`CombinedPDF.pdf` p.53):
Phylogenetic distribution of orthologous groups (OGs) and outward homologs (`asDonor` HGT, `inclusive` cohort)
across 123 quality-controlled Archaeplastida genomes and external kingdoms/phyla, in 100% Arial Narrow,
uppercase A/B/C badges, clean italic species binomials, and zero AI banner titles.
LLM / API Token Cost: 0
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S6: Outward recipient phyla abundance matrix (Phyla of Gene Destination, asDonor; 71 phyla x 123 species).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S6.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

SLOT_DIR = Path(__file__).resolve().parents[1]
CODE_DIR = Path(__file__).resolve().parent
ENGINE_DIR = SLOT_DIR.parent / "_engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
S4_CODE = SLOT_DIR.parent / "Figure_S4" / "code"
for _p in (str(S4_CODE), str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import resolve_data_and_tax
from across_lib import skills_phylo_itol as spi
import importlib.util


def _load_s4_module():
    spec = importlib.util.spec_from_file_location("figs4_matrix_lib", str(S4_CODE / "plot_data.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    ap = argparse.ArgumentParser(description="0-Token Raw-Data -> 4-Layer SVG Builder for Figure_S5")
    ap.add_argument("--data-dir", default="", help="Optional raw dataset directory override")
    ap.add_argument("--au-tsv", default="", help="Unused CLI compatibility option")
    ap.add_argument("--wetlab-source", default="", help="Unused CLI compatibility option")
    ap.add_argument("--out-svg", required=True, help="Output 4-layer SVG path")
    args = ap.parse_args()

    s4_lib = _load_s4_module()
    s4_lib.configure_arial_narrow()
    _ddir, ds, tax, _aux = resolve_data_and_tax(args.data_dir)
    sp_labels = s4_lib.load_clean_species_labels(ds)

    focal_ctx = spi._build_focal_context(ds, tax, egt_mode="auto")
    focal_ctx["leaf_display"] = sp_labels

    don_counts: dict = defaultdict(Counter)
    don_meta: dict = {}
    n_donor_records = 0

    for sp in ds.species_list:
        for r in ds.records_by_species.get(sp, []):
            raw_role = r.get("role", "unresolved")
            if raw_role != "asDonor":
                continue
            p_node_str, p_mmsh = spi._resolve_donor_partner_for_asdonor(r, tax, focal_ctx)
            if spi._is_partner_focal(tax, focal_ctx, p_node_str, p_mmsh):
                continue
            n_donor_records += 1
            seen_p = set()
            tokens = [t.strip() for t in (p_mmsh or "").split(",") if t.strip()] or [""]
            for tok in tokens:
                if tok and spi._is_partner_focal(tax, focal_ctx, "", tok):
                    continue
                p_nm, p_tx, kgd = spi._resolve_partner_phylum_smart(tax, p_node_str, tok)
                if not p_nm:
                    continue
                pkey = f"{p_nm}__{p_tx}" if p_tx else p_nm
                if pkey not in seen_p:
                    seen_p.add(pkey)
                    don_counts[pkey][sp] += 1
                    don_meta[pkey] = {
                        "name": p_nm,
                        "taxid": p_tx,
                        "kgd": ("Other_Euk" if kgd == "Unknown" else kgd),
                    }

    out_dir = SLOT_DIR / "outputs"
    stats = s4_lib.render_abundance_matrix(
        partner_axis_title="Phyla of Gene Destination",
        phylum_sp_counts=don_counts,
        phylum_meta=don_meta,
        focal_ctx=focal_ctx,
        tax=tax,
        out_svg=Path(args.out_svg),
        tsv_path=out_dir / "Figure_S5_Donor_Phylum_Matrix_inclusive.tsv",
    )

    top_str = ", ".join(f"*{nm}* (`{cnt:,}`)" for nm, cnt in stats["top_phyla"])
    cap = [
        f"# Figure S5. Phylogenetic distribution of orthologous groups (OGs) from {stats['n_species']} Archaeplastida genomes across external recipient phyla (`asDonor` HGT)",
        "",
        f"**A.** Left, NCBI taxonomic phylogeny of `{stats['n_phyla']}` external outgroup phyla/classes paired with `{n_donor_records:,}` outward donor-direction (`asDonor`) transfer records across `{stats['n_species']}` quality-controlled Archaeplastida genomes; bottom, species tree of `{stats['n_species']}` Archaeplastida assemblies shaded by major clade (`Glaucophyta`, `Rhodophyta`, `Chlorophyta`, and `Streptophyta`).",
        "",
        f"**B.** Phylum-by-species homologous abundance matrix (`{stats['total_assignments']:,}` total outward homolog assignments; bubble area scaled proportionally to single-cell maximum `{stats['max_cell']:,}`, with `25%`, `50%`, `75%`, and `100%` reference circles at lower left and bubble color denoting external supergroup).",
        "",
        f"**C.** Cumulative outward gene-transfer counts across all `{stats['n_species']}` Archaeplastida genomes for each external phylum. Highest counts occur in secondary-plastid and microbial lineages including {top_str}.",
    ]
    (out_dir / "Figure_S5_caption_updated.md").write_text("\n".join(cap) + "\n", encoding="utf-8")
    print(f"[plot_data OK] Figure_S5 raw layered SVG (phyla={stats['n_phyla']}, assignments={stats['total_assignments']:,}) -> {args.out_svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
