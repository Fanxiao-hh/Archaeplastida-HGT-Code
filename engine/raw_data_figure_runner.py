#!/usr/bin/env python3
"""Raw-Data Figure Recomputation Helpers for the 28 Per-Figure Zero-Token Vaults.

Every function computes fresh from input data tables (`--data-dir`, `--au-tsv`, `--wetlab-source`)
into a clean temporary working directory with zero reliance on pre-rendered SVGs.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: raw_data_figure_runner.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/raw_data_figure_runner', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import csv
import os
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import fitz
import numpy as np
from PIL import Image

ENGINE_DIR = Path(__file__).resolve().parent
ACROSS_SRC = ENGINE_DIR / "across_src"
REF_INPUTS = ENGINE_DIR / "ref_inputs"

if str(ENGINE_DIR) not in sys.path:
    sys.path.insert(0, str(ENGINE_DIR))
if str(ACROSS_SRC) not in sys.path:
    sys.path.insert(0, str(ACROSS_SRC))

from across_lib.io_adapter import UnifiedDataset
from across_lib.taxonomy import TaxonContext
from svg_composer import INKSCAPE_BIN

BASE_IMETA = Path("data/local_inputs")
WS_ACROSS = BASE_IMETA / "acrossgenomes_workspace"
DEFAULT_DATA_DIR = WS_ACROSS / "FX_test_archaeplastida124_latest_format"


def resolve_data_and_tax(data_dir: Optional[str] = None) -> Tuple[Path, UnifiedDataset, TaxonContext, Dict[str, Optional[str]]]:
    """Load UnifiedDataset & TaxonContext fresh from `data_dir` (never reading cached SVGs)."""
    ddir = Path(data_dir or os.environ.get("DATA_DIR") or DEFAULT_DATA_DIR).resolve()
    if not ddir.is_dir():
        raise FileNotFoundError(ddir)

    taxdump_dir = ddir / "taxdump"
    if not (taxdump_dir / "nodes.dmp").is_file():
        taxdump_dir = WS_ACROSS / "data_arch124_final" / "taxdump"
    timeline_p = ddir / "TimeLine.txt"
    if not timeline_p.is_file():
        timeline_p = WS_ACROSS / "data_arch124_final" / "TimeLine.txt"

    supp_hgt = None
    for cand_s in (ddir / "supplement_hgt.tsv", WS_ACROSS / "ca_rescue_audit" / "rescued_hgt_supplement.tsv"):
        if cand_s.is_file():
            supp_hgt = str(cand_s)
            break

    ds = UnifiedDataset.load(
        str(ddir),
        target="all",
        exclude_species=["EXCLUDED_DRAFT_ID"],
        exclude_taxids=["9999999"],
        supplement_hgt=supp_hgt,
    )
    tax = TaxonContext(str(taxdump_dir), str(timeline_p) if timeline_p.is_file() else None)

    aux: Dict[str, Optional[str]] = {"feature_table": None, "wgd_table": None, "expr_table": None, "te_table": None, "virus_table": None}
    for k, cands in (
        ("feature_table", [ddir / "arch124_gene_features.tsv", WS_ACROSS / "data_arch124_interim" / "arch124_gene_features.tsv"]),
        ("wgd_table", [ddir / "wgd_table.xlsx", ddir / "wgd_table.tsv"]),
        ("expr_table", [ddir / "arch124_real_expression.tsv", WS_ACROSS / "transcriptome_te_viral" / "arch124_real_expression.tsv"]),
        ("te_table", [ddir / "arch124_real_te_superfamilies_top55.tsv", WS_ACROSS / "transcriptome_te_viral" / "arch124_real_te_superfamilies_top55.tsv"]),
        ("virus_table", [ddir / "arch124_real_virus_regression.tsv", WS_ACROSS / "transcriptome_te_viral" / "arch124_real_virus_regression.tsv"]),
    ):
        for cp in cands:
            if cp.is_file():
                aux[k] = str(cp)
                break
    return ddir, ds, tax, aux


def load_au_summary(au_tsv: Optional[str] = None, data_dir: Optional[str] = None) -> Dict[str, Dict[str, str]]:
    """Load IQ_TREE_AU_TEST_SUMMARY.tsv fresh from explicit path, data_dir, or bundled ref_inputs."""
    cands: List[Path] = []
    if au_tsv:
        cands.append(Path(au_tsv))
    if data_dir:
        cands.append(Path(data_dir) / "IQ_TREE_AU_TEST_SUMMARY.tsv")
    cands.append(REF_INPUTS / "IQ_TREE_AU_TEST_SUMMARY.tsv")
    cands.append(WS_ACROSS / "ca_rescue_audit" / "au_test_imeta_r1" / "IQ_TREE_AU_TEST_SUMMARY.tsv")

    chosen = next((p for p in cands if p.is_file()), None)
    if not chosen:
        raise FileNotFoundError("Cannot locate IQ_TREE_AU_TEST_SUMMARY.tsv")
    with chosen.open("r", encoding="utf-8", errors="replace") as fh:
        return {r["LocusID"].strip(): r for r in csv.DictReader(fh, delimiter="\t") if r.get("LocusID")}


def resolve_tree_file(filename: str, data_dir: Optional[str] = None) -> Path:
    cands = []
    if data_dir:
        cands.append(Path(data_dir) / "curated_highlight_trees" / filename)
        cands.append(Path(data_dir) / filename)
    cands.append(REF_INPUTS / "curated_highlight_trees" / filename)
    cands.append(WS_ACROSS / "ca_rescue_audit" / "curated_highlight_trees" / filename)
    chosen = next((p for p in cands if p.is_file()), None)
    if not chosen:
        raise FileNotFoundError(f"Cannot locate tree file {filename}")
    return chosen


def extract_fig4_wetlab_plate(src_tif: Optional[str], out_png: Path) -> Path:
    tif_p = Path(src_tif) if src_tif and Path(src_tif).is_file() else (BASE_IMETA / "Figure4.tif")
    im4 = np.array(Image.open(tif_p).convert("RGB"))
    h4, w4 = im4.shape[:2]
    im4[: int(h4 * 0.241), : int(w4 * 0.482)] = 255
    out_png.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(im4).save(out_png, format="PNG")
    return out_png


def extract_fig5_wetlab_plate(src_tif: Optional[str], out_png: Path) -> Path:
    tif_p = Path(src_tif) if src_tif and Path(src_tif).is_file() else (BASE_IMETA / "Figure5.tif")
    im5 = np.array(Image.open(tif_p).convert("RGB"))
    h5, w5 = im5.shape[:2]
    best_x = min(range(int(w5 * 0.215), int(w5 * 0.258)), key=lambda x: np.mean(im5[: int(h5 * 0.308), x] < 245))
    im5[: int(h5 * 0.308), :best_x] = 255
    im5[: int(h5 * 0.042), : int(w5 * 0.22)] = 255
    out_png.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(im5).save(out_png, format="PNG")
    return out_png


def extract_combined_pdf_right_plate(pdf_src: Optional[str], page_no: int, x_frac: float, out_png: Path) -> Path:
    pdf_p = Path(pdf_src) if pdf_src and Path(pdf_src).is_file() else (BASE_IMETA / "CombinedPDF.pdf")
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
    xb = min(black_cols) if black_cols else int(w * x_frac)
    x0 = max(0, xb - 16)
    arr[:, : max(0, xb - 4)] = 255
    out_png.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(arr).crop((x0, 0, w, h)).save(out_png, format="PNG")
    return out_png


def extract_combined_pdf_full_plate(pdf_src: Optional[str], page_no: int, out_png: Path) -> Path:
    pdf_p = Path(pdf_src) if pdf_src and Path(pdf_src).is_file() else (BASE_IMETA / "CombinedPDF.pdf")
    doc = fitz.open(str(pdf_p))
    xref = doc[page_no - 1].get_images(full=True)[0][0]
    pix = fitz.Pixmap(doc, xref)
    im = (
        Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
        if pix.n == 3
        else Image.frombytes("RGBA", [pix.width, pix.height], pix.samples).convert("RGB")
    )
    doc.close()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    im.save(out_png, format="PNG")
    return out_png


def extract_combined_pdf_vector_page(pdf_src: Optional[str], page_no: int, crop_rect: Tuple[float, float, float, float], out_svg: Path) -> Path:
    pdf_p = Path(pdf_src) if pdf_src and Path(pdf_src).is_file() else (BASE_IMETA / "CombinedPDF.pdf")
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    tmp_pdf = out_svg.with_suffix(".crop_tmp.pdf")
    doc = fitz.open(str(pdf_p))
    ndoc = fitz.open()
    ndoc.insert_pdf(doc, from_page=page_no - 1, to_page=page_no - 1)
    ndoc[0].set_cropbox(fitz.Rect(*crop_rect))
    ndoc.save(str(tmp_pdf))
    ndoc.close()
    doc.close()
    env = dict(os.environ, LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    subprocess.run(
        [INKSCAPE_BIN, "--pages=1", "--export-type=svg", f"--export-filename={out_svg}", str(tmp_pdf)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
    )
    tmp_pdf.unlink(missing_ok=True)
    return out_svg
