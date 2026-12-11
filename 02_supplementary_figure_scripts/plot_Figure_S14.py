#!/usr/bin/env python3
"""Standalone 0-Token Raw-Data Computation & 4-Layer SVG Builder for `Figure_S13`.

Title: Optical, PAM chlorophyll fluorescence, and growth curves of Chlamydomonas reinhardtii aih mutant versus wild-type
LLM / API Token Cost: 0
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Figure S14: Chlamydomonas reinhardtii CrAIH1 optical phenotype, PAM fluorescence, and 10-day BG11/TAP growth curves.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures/Figure_S14.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import argparse
import csv
import os
import sys
import tempfile
from pathlib import Path

ENGINE_DIR = Path(__file__).resolve().parents[1] / "engine"
ACROSS_SRC = ENGINE_DIR / "across_src"
for _p in (str(ENGINE_DIR), str(ACROSS_SRC)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from raw_data_figure_runner import extract_combined_pdf_vector_page
from svg_composer import SVG_NS, get_svg_viewbox, sculpt_standalone_svg_to_4layers
from lxml import etree
import re


def harmonize_s13_svg_to_arial_narrow(svg_path: Path) -> None:
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    root = tree.getroot()
    vx, vy, vw, vh = get_svg_viewbox(root)
    mat_re = re.compile(r"matrix\(\s*([^,]+),\s*([^,]+),\s*([^,]+),\s*([^,]+),\s*([^,]+),\s*([^)]+)\)")

    for el in list(root.iter()):
        if etree.QName(el.tag).localname != "text":
            continue
        raw_txt = "".join(el.itertext())
        clean_txt = raw_txt.strip()
        full_style = " ".join([el.get("style", "")] + [c.get("style", "") for c in el.iter()])
        tr = el.get("transform", "")
        out_of_box = False
        m = mat_re.search(tr)
        if m:
            tx, ty = float(m.group(5)), float(m.group(6))
            if tx < vx - 5.0 or tx > vx + vw + 5.0 or ty < vy - 5.0 or ty > vy + vh + 5.0:
                out_of_box = True
        if not clean_txt or "Times New Roman" in full_style or out_of_box:
            par = el.getparent()
            if par is not None:
                par.remove(el)
            continue

        is_badge = clean_txt in {"A", "B"}
        for node in el.iter():
            ln = etree.QName(node.tag).localname
            if ln not in ("text", "tspan"):
                continue
            st = node.get("style", "")
            if not st and ln == "text":
                continue
            parts = [p.strip() for p in st.split(";") if p.strip()]
            kv = {}
            order = []
            for p in parts:
                if ":" in p:
                    k, v = p.split(":", 1)
                    k = k.strip()
                    kv[k] = v.strip()
                    if k not in order:
                        order.append(k)
            was_bold = is_badge or kv.get("font-weight", "") in ("bold", "700", "600", "800")
            kv["font-family"] = "'Arial Narrow'"
            kv["font-stretch"] = "condensed"
            kv["font-weight"] = "bold" if was_bold else "normal"
            kv["-inkscape-font-specification"] = "'Arial Narrow Bold'" if was_bold else "'Arial Narrow'"
            if is_badge:
                kv["fill"] = "#0f172a"
            for req_k in ("font-family", "font-weight", "font-stretch", "-inkscape-font-specification", "fill"):
                if req_k in kv and req_k not in order:
                    order.append(req_k)
            node.set("style", ";".join(f"{k}:{kv[k]}" for k in order if k in kv))

        for bad_err in [f"path{k}" for k in list(range(58, 78)) + list(range(100, 120))]:
            for pel in root.xpath(f"//*[@id='{bad_err}']"):
                if pel.getparent() is not None:
                    pel.getparent().remove(pel)
    svg_path.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def main() -> int:
    ap = argparse.ArgumentParser(description='0-Token Raw-Data -> 4-Layer SVG Builder')
    ap.add_argument('--data-dir', default='', help='Optional raw dataset directory override')
    ap.add_argument('--au-tsv', default='', help='Optional IQ_TREE_AU_TEST_SUMMARY.tsv override')
    ap.add_argument('--wetlab-source', default='', help='Optional wet-lab TIF/PDF source override')
    ap.add_argument('--out-svg', required=True, help='Output 4-layer SVG path')
    args = ap.parse_args()

    with tempfile.TemporaryDirectory(prefix="figs13_raw_") as tmp:
        raw_s = extract_combined_pdf_vector_page(args.wetlab_source, 63, (88.0, 72.0, 530.0, 492.0), Path(tmp) / "s13.svg")
        harmonize_s13_svg_to_arial_narrow(raw_s)
        sculpt_standalone_svg_to_4layers(raw_s, Path(args.out_svg), [("Cells number/ml", "Cell density (cells/mL)")])
    print('[plot_data OK] Figure_S13 raw layered SVG ->', args.out_svg)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
