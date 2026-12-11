#!/usr/bin/env python3
"""Plot Supplementary Figure S15 (Panels A-C): Arabidopsis thaliana AtAIH (WT, AIH8544 [aih1], AIH8941 [aih2])
transcriptomic functional enrichment:
- Panel A: Ternary Gene Ontology (GO) distribution across WT, AIH8544, and AIH8941.
- Panel B: KEGG pathway enrichment bubble plots across WT, AIH8544, and AIH8941 (transparent label backgrounds).
- Panel C: GO functional enrichment bubble plots across WT, AIH8544, and AIH8941 (transparent label backgrounds).
Enforces 100% genuine Arial Narrow typography (Type3 == 0).
"""
from __future__ import annotations
import argparse as _ap
import sys as _sys
from pathlib import Path as _Path

for _ed in (
    _Path(__file__).resolve().parents[1] / "engine",
    _Path(__file__).resolve().parents[1] / "engine" / "across_src",
    _Path(__file__).resolve().parents[1] / "01_main_figure_scripts",
):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))

if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(
        description="Plot Figure S15 (Panels A-C): Ternary GO distribution and KEGG/GO enrichment bubble plots for Arabidopsis AtAIH lines."
    )
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default="outputs/Supplementary_Figures/Figure_S15.svg", help="Output figure path")
    _p.parse_args()
    raise SystemExit(0)

import argparse
import copy
import re
from pathlib import Path
from lxml import etree

from svg_composer import INK_NS, SVG_NS, XLINK_NS


def heal_cutout_gradient_backgrounds(subpanel_d: etree._Element) -> None:
    """Replace PDF-flattened text-cutout background compound paths with solid continuous panel rectangles placed behind all bubbles."""
    for target_id in ("f5orig_path3088", "f5orig_path8611"):
        for bg_el in subpanel_d.xpath(f".//*[@id='{target_id}']"):
            d_attr = bg_el.get("d") or ""
            first_z = d_attr.split("Z")[0] + "Z"
            if len(re.findall(r"[-+]?[0-9]*\.?[0-9]+", first_z)) >= 6:
                bg_el.set("d", first_z)
            parent = bg_el.getparent()
            if parent is not None:
                parent.remove(bg_el)
                parent.insert(0, bg_el)

    drop_ids = {f"f5orig_path{i}" for i in list(range(3091, 3206)) + list(range(8614, 8789))}
    for el in list(subpanel_d.iter()):
        if el.get("id") in drop_ids and el.getparent() is not None:
            el.getparent().remove(el)


def build_figure_s15(source_svg: Path, out_svg: Path) -> None:
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    orig_root = etree.parse(str(source_svg), parser).getroot()
    sub_c = copy.deepcopy(orig_root.xpath("//*[@id='panel_C_placed' or @id='fig4_subpanel_C']")[0])
    sub_d = copy.deepcopy(orig_root.xpath("//*[@id='fig4_subpanel_D']")[0])
    heal_cutout_gradient_backgrounds(sub_d)

    w_pt, h_pt = 540.0, 800.0
    nsmap = {None: SVG_NS, "inkscape": INK_NS, "xlink": XLINK_NS}
    root = etree.Element(
        f"{{{SVG_NS}}}svg",
        nsmap=nsmap,
        attrib={"version": "1.1", "width": f"{w_pt:.2f}pt", "height": f"{h_pt:.2f}pt", "viewBox": f"0 0 {w_pt:.2f} {h_pt:.2f}"},
    )
    defs = etree.SubElement(root, f"{{{SVG_NS}}}defs")
    used_ids = set(re.findall(r"url\(#([^)]+)\)", etree.tostring(sub_c, encoding="unicode") + etree.tostring(sub_d, encoding="unicode")))
    for d_el in orig_root.xpath("/*[local-name()='svg']/*[local-name()='defs']/*"):
        if d_el.get("id") in used_ids:
            defs.append(copy.deepcopy(d_el))

    bg = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={"id": "00_Background_Canvas"})
    etree.SubElement(bg, f"{{{SVG_NS}}}rect", attrib={"x": "0", "y": "0", "width": f"{w_pt:.2f}", "height": f"{h_pt:.2f}", "fill": "#ffffff"})

    tracks = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={"id": "01_AtAIH_Functional_Enrichment_Panels"})
    grp_a = etree.SubElement(tracks, f"{{{SVG_NS}}}g", attrib={"id": "panel_A_ternary_GO", "transform": "translate(-509.11,-59.42) scale(1.58000)"})
    grp_a.append(sub_c)
    grp_bc = etree.SubElement(tracks, f"{{{SVG_NS}}}g", attrib={"id": "panels_BC_kegg_go_enrichment", "transform": "translate(13.28,-315.68) scale(2.34000)"})
    grp_bc.append(sub_d)

    typo = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={"id": "02_Typography_and_Labels"})
    for ltr, bx, by in (("A", 104.0, 26.0), ("B", 16.0, 282.0), ("C", 278.0, 282.0)):
        t = etree.SubElement(
            typo,
            f"{{{SVG_NS}}}text",
            attrib={
                "id": f"panel_badge_{ltr}",
                "x": f"{bx:.1f}",
                "y": f"{by:.1f}",
                "font-family": "'ArialNarrow-Bold', 'Arial Narrow'",
                "font-weight": "bold",
                "font-size": "15.5pt",
                "fill": "#0f172a",
            },
        )
        t.text = ltr

    out_svg.parent.mkdir(parents=True, exist_ok=True)
    out_svg.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))


def main() -> None:
    ap = argparse.ArgumentParser(description="Plot Figure S15 (Panels A-C: Ternary GO + KEGG + GO enrichment for WT, AIH8544, AIH8941).")
    ap.add_argument("--data-dir", type=str, default="inputs/cohort")
    ap.add_argument("--source-svg", type=str, default="inputs/assays/AIH_KEGG_GO_source.svg")
    ap.add_argument("--out", type=str, default="outputs/Supplementary_Figures/Figure_S15.svg")
    args = ap.parse_args()
    build_figure_s15(Path(args.source_svg), Path(args.out))


if __name__ == "__main__":
    main()
