#!/usr/bin/env python3
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Main Figure 1 (Panels A-E): 123-genome HGT landscape (A), WGD normalization & paleopolyploidy milestones zeta/epsilon/tau/gamma/beta/alpha (B), FastOMA HOG copy-number classes (C), intron-containing gene prevalence (D), and coding exons per gene (E).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Main_Figures/Figure_1.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Recompute the three panels and assemble the portrait plate from local inputs."""
import argparse
import copy
import csv
import hashlib
import json
import sys
import tempfile
import shutil
from matplotlib import font_manager
from pathlib import Path

from lxml import etree

SLOT = Path(__file__).resolve().parent
ENGINE = Path(__file__).resolve().parents[1] / "engine"
sys.path[:0] = [str(ENGINE), str(ENGINE / "across_src")]
from raw_data_figure_runner import resolve_data_and_tax
from svg_composer import SVG_NS, compose_svg_panels, get_svg_viewbox, prefix_svg_ids
from across_lib import skills_landscape_pathway as landscape
from build_tables_S1_to_S11_and_fact_dict import compute_r24_wgd_copy_and_structure

CANVAS = (1260, 1726)
PANEL_A = (10, 6, 1240, 850)
PANEL_B = (10, 859, 1240, 585)
PANEL_C = (9, 1451, 1243, 265)
PHYSICAL_WIDTH_MM = 210
CLADES = {"Rhodophyta":"rhodophyta", "Chlorophyta":"chlorophyta",
          "Streptophyta":"streptophyta", "Embryophyta":"embryophyta",
          "Tracheophyta":"tracheophyta", "Magnoliopsida":"mesangiospermae",
          "Rosids":"rosids", "Fabids":"fabids"}

def panel(path, box, key):
    x,y,w,h=box
    return dict(type="svg", path=path, x=x, y=y, w=w, h=h, prefix=key)

def add_artwork(target, anchor_file):
    cache=SLOT/"inputs"/"plantae_illustrations"
    entries={g["key"]:g for g in json.loads((cache/"index.json").read_text())["groups"]}
    anchors=json.loads(anchor_file.read_text())["anchors"]
    if entries.keys()!=set(CLADES.values()) or anchors.keys()!=CLADES.keys():
        raise ValueError("Illustration cache and terminal anchor map disagree")
    parser=etree.XMLParser(resolve_entities=False,no_network=True,huge_tree=True)
    doc=etree.parse(str(target),parser)
    root=doc.getroot()
    layer,=root.xpath('//*[@id="02_Scientific_Illustrations"]')
    svg_tag=lambda tag:f"{{{SVG_NS}}}{tag}"
    # Use precisely the data panel's transform, including aspect-ratio centering.
    b_group,=root.xpath('//*[@id="panel_group_f1b"]')
    art=etree.SubElement(layer,svg_tag("g"),id="lineage_artwork",transform=b_group.get("transform"))
    for clade,key in CLADES.items():
        entry=entries[key]
        path=cache/entry["file"]
        if hashlib.sha256(path.read_bytes()).hexdigest()!=entry["sha256"]:
            raise ValueError(f"Altered cached illustration for {clade}")
        source=etree.parse(str(path),parser).getroot()
        prefix_svg_ids(source, "asset_"+key)
        vx,vy,vw,vh=get_svg_viewbox(source)
        b=anchors[clade]
        x,y,w,h=(float(b[field]) for field in ("x","y","w","h"))
        max_w,max_h=entry["max_display_size_mm_at_600_dpi"]
        units_per_mm=CANVAS[0]/PHYSICAL_WIDTH_MM
        scale=min(w/vw,h/vh,max_w*units_per_mm/vw,max_h*units_per_mm/vh)
        dx=x+(w-vw*scale)/2-vx*scale
        dy=y+(h-vh*scale)/2-vy*scale
        g=etree.SubElement(art,svg_tag("g"),id="lineage_"+key,
                           transform=f"translate({dx:.5f},{dy:.5f}) scale({scale:.8f})")
        for child in source:
            if isinstance(child.tag,str) and etree.QName(child).localname not in ("metadata","title","desc"):
                g.append(copy.deepcopy(child))
    # Drawing units describe layout. Physical width and height determine true export DPI.
    root.set("width",f"{PHYSICAL_WIDTH_MM}mm")
    root.set("height",f"{PHYSICAL_WIDTH_MM*CANVAS[1]/CANVAS[0]:.8f}mm")
    doc.write(str(target),encoding="utf-8",xml_declaration=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir",default="",help="Updated local cohort")
    # Retain the shared vault CLI options. This figure uses neither assay input.
    ap.add_argument("--au-tsv",default="")
    ap.add_argument("--wetlab-source",default="")
    ap.add_argument("--analysis-out", type=Path, help="Persist Figure 1 source tables and panel vectors")
    ap.add_argument("--out-svg",type=Path,required=True)
    args=ap.parse_args()
    if args.data_dir and not Path(args.data_dir).is_dir():
        ap.error("The requested data directory does not exist.")
    ddir,ds,tax,aux=resolve_data_and_tax(args.data_dir)
    with (SLOT/"inputs"/"species_display.tsv").open(encoding="utf-8") as f:
        display_rows = list(csv.DictReader(f, delimiter="\t"))
        labels={r["species_id"]:r["display_name"] for r in display_rows
                if str(ds.species_taxid.get(r["species_id"], ""))==r["source_taxid"]}
        contig_n50_map={}
        for r in display_rows:
            if str(ds.species_taxid.get(r["species_id"], "")) == r["source_taxid"]:
                try:
                    contig_n50_map[r["species_id"]] = float(r.get("contig_n50_bp") or 0.0)
                except ValueError:
                    contig_n50_map[r["species_id"]] = 0.0
    for face in Path("/System/Library/Fonts/Supplemental").glob("Arial Narrow*.ttf"):
        font_manager.fontManager.addfont(face)
    font_manager.findfont("Arial Narrow", fallback_to_default=False)
    with tempfile.TemporaryDirectory(prefix="fig1_landscape_") as tmp:
        t=Path(tmp); d=t/"dist"; w=t/"wgd"; c=t/"structure.svg"
        landscape.run_skill_distribution(ds,tax,str(d),group_by="auto",hi_thresh=10,receptor_mode="inclusive",species_labels=labels,
                                         contig_n50_map=contig_n50_map, contig_n50_threshold=10000.0, figure1_only=True)
        landscape.run_skill_wgd_function(ds,tax,str(w),wgd_table=aux["wgd_table"],receptor_mode="inclusive",species_labels=labels, figure1_only=True)
        summary, _, _ = compute_r24_wgd_copy_and_structure(data_dir=ddir, out_1c_override=c,
                                           figure1_truthful_labels=True, figure1_tax=tax,
                                           figure1_ds=ds, receptor_mode="inclusive")
        a=d/"Figure_1A_Distribution.svg"; b=w/"Figure_1B_WGD_Synergy.svg"
        points_per_unit = PHYSICAL_WIDTH_MM * 72 / (25.4 * CANVAS[0])
        panels = [panel(a, PANEL_A, "f1a"), panel(b, PANEL_B, "f1b"), panel(c, PANEL_C, "f1c")]
        for spec, letter, box in zip(panels.copy(), "ABC", (PANEL_A, PANEL_B, PANEL_C)):
            spec["strip_single_badges"] = [letter]
            panels.append(dict(type="badge", id="badge_"+letter, text=letter,
                               x=17, y=box[1]+28, fontsize=14/points_per_unit,
                               font_family="Arial Narrow", bold=True, fg="#000000"))
        compose_svg_panels(canvas_w=CANVAS[0], canvas_h=CANVAS[1],
                           panels=panels, out_svg=args.out_svg)
        if args.analysis_out:
            out = args.analysis_out
            for folder, name in ((d, "distribution"), (w, "wgd_function")):
                (out/name).mkdir(parents=True, exist_ok=True)
                for result in folder.iterdir():
                    if result.is_file():
                        shutil.copy2(result, out/name/result.name)
            (out/"wgd_function"/"figure1c_statistics.json").write_text(
                json.dumps(summary, indent=2, allow_nan=False)+"\n")
            (out/"wgd_function"/"figure1c_coverage.json").write_text(
                json.dumps(summary["matched_hog_coverage"], indent=2)+"\n")
        add_artwork(args.out_svg,w/"Figure_1B_WGD_Synergy.anchors.json")

if __name__=="__main__":
    main()
