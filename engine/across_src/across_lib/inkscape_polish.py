import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: inkscape_polish.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/inkscape_polish', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Inkscape 1.4+ headless SVG layer structuring, bounding-box inspection, and publication vector export."""

import os
import re
import shutil
import subprocess
from xml.etree import ElementTree as ET

INKSCAPE_CANDIDATES = (
    os.environ.get("INKSCAPE_BIN", ""),
    "/Applications/Inkscape.app/Contents/MacOS/inkscape",
    shutil.which("inkscape") or "",
)

SVG_NS = "http://www.w3.org/2000/svg"
INKSCAPE_NS = "http://www.inkscape.org/namespaces/inkscape"
SODIPODI_NS = "http://sodipodi.sourceforge.net/DTD/sodipodi-0.dtd"
XLINK_NS = "http://www.w3.org/1999/xlink"

ET.register_namespace("", SVG_NS)
ET.register_namespace("inkscape", INKSCAPE_NS)
ET.register_namespace("sodipodi", SODIPODI_NS)
ET.register_namespace("xlink", XLINK_NS)


def find_inkscape():
    """Return executable path to Inkscape CLI if installed, else None."""
    for cand in INKSCAPE_CANDIDATES:
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    return None


def structure_svg_inkscape_layers(svg_path):
    """Organize top-level Matplotlib SVG groups into clean, unlocked/locked Inkscape layers
    so scientists and AI illustration tools can click, toggle, and adjust layers in Inkscape.
    """
    if not os.path.isfile(svg_path):
        return False
    try:
        tree = ET.parse(svg_path)
        root = tree.getroot()
    except Exception:
        return False

    root.set(f"{{{INKSCAPE_NS}}}version", "1.4.4")

    # Locate Matplotlib's root figure_1 group (or top-level groups)
    fig_g = None
    for child in list(root):
        if child.tag.endswith("g") and child.attrib.get("id", "").startswith("figure_"):
            fig_g = child
            break
    target_parent = fig_g if fig_g is not None else root

    # Partition children into semantic Inkscape layers while preserving exact z-order within each layer:
    #   00_Background_Canvas
    #   01_Deterministic_Data_Tracks (axes patches, lines, polygons, heatmaps)
    #   02_Scientific_Illustrations  (any group tagged id starting with 'illust_' or 'icon_' or 'wgd_mark_')
    #   03_Typography_Labels         (all <g id="text_*"> / <text> elements kept on top for crisp readability)
    defs_elems = []
    bg_elems = []
    data_elems = []
    illust_elems = []
    text_elems = []

    def _has_only_text(elem):
        gid = elem.attrib.get("id", "")
        if gid.startswith("text_") or elem.tag.endswith("text"):
            return True
        return False

    def _extract_nested_texts_and_illusts(axes_g):
        """Split text_* and illust_* children out of axes_g into top layers while keeping geometry in place."""
        extracted_illust = []
        extracted_text = []
        for sub in list(axes_g):
            sid = sub.attrib.get("id", "")
            if sid.startswith(("illust_", "icon_", "silhouette_", "wgd_marker_")):
                axes_g.remove(sub)
                extracted_illust.append(sub)
            elif _has_only_text(sub):
                axes_g.remove(sub)
                extracted_text.append(sub)
            elif sub.tag.endswith("g") and sid.startswith(("legend_", "matplotlib.axis_")):
                # Keep legend boxes and ticks intact in typography/axes layer so boxes stay behind legend text
                axes_g.remove(sub)
                extracted_text.append(sub)
        return extracted_illust, extracted_text

    children = list(target_parent)
    for idx, ch in enumerate(children):
        tag_local = ch.tag.split("}")[-1]
        cid = ch.attrib.get("id", "")
        if tag_local in ("defs", "metadata", "style", "namedview"):
            defs_elems.append(ch)
        elif idx == 0 and cid.startswith("patch_"):
            bg_elems.append(ch)
        elif cid.startswith(("illust_", "icon_", "silhouette_", "wgd_marker_")):
            illust_elems.append(ch)
        elif _has_only_text(ch) or cid.startswith("legend_"):
            text_elems.append(ch)
        elif tag_local == "g" and cid.startswith("axes_"):
            sub_ill, sub_txt = _extract_nested_texts_and_illusts(ch)
            data_elems.append(ch)
            illust_elems.extend(sub_ill)
            text_elems.extend(sub_txt)
        else:
            data_elems.append(ch)

    for ch in children:
        target_parent.remove(ch)
    for d in defs_elems:
        target_parent.append(d)

    layer_specs = [
        ("layer_00_background", "00_Background_Canvas", bg_elems),
        ("layer_01_data_locked", "01_Deterministic_Data_Tracks", data_elems),
        ("layer_02_illustrations", "02_Scientific_Illustrations", illust_elems),
        ("layer_03_typography", "03_Typography_and_Labels", text_elems),
    ]
    for lid, llabel, elems in layer_specs:
        if not elems and lid != "layer_02_illustrations":
            continue
        lg = ET.Element(f"{{{SVG_NS}}}g", {
            "id": lid,
            f"{{{INKSCAPE_NS}}}groupmode": "layer",
            f"{{{INKSCAPE_NS}}}label": llabel,
        })
        for el in elems:
            lg.append(el)
        target_parent.append(lg)

    # Normalize font-family strings so Inkscape resolves Arial cleanly on macOS/Linux/Windows
    xml_bytes = ET.tostring(root, encoding="utf-8", xml_declaration=True)
    xml_str = xml_bytes.decode("utf-8")
    xml_str = re.sub(r"font-family:\s*['\"]?DejaVu Sans['\"]?", "font-family: Arial, Helvetica, sans-serif", xml_str)
    with open(svg_path, "w", encoding="utf-8") as wf:
        wf.write(xml_str)
    return True


def query_svg_bboxes(svg_path, inkscape_bin=None):
    """Query exact rendered bounding boxes (id -> (x, y, w, h)) via `inkscape --query-all`."""
    ink = inkscape_bin or find_inkscape()
    if not ink or not os.path.isfile(svg_path):
        return {}
    try:
        res = subprocess.run(
            [ink, "--query-all", svg_path],
            capture_output=True, text=True, timeout=45, check=False,
        )
        bboxes = {}
        for line in res.stdout.splitlines():
            parts = line.strip().split(",")
            if len(parts) == 5:
                try:
                    bboxes[parts[0]] = (float(parts[1]), float(parts[2]), float(parts[3]), float(parts[4]))
                except ValueError:
                    continue
        return bboxes
    except Exception:
        return {}


def export_via_inkscape(svg_path, pdf_path=None, png_path=None, dpi=300, inkscape_bin=None):
    """Export publication-grade TrueType vector PDF and high-DPI PNG from layered SVG via Inkscape CLI."""
    ink = inkscape_bin or find_inkscape()
    if not ink or not os.path.isfile(svg_path):
        return False
    ok = True
    try:
        if pdf_path:
            r_pdf = subprocess.run(
                [ink, svg_path, "--export-type=pdf", f"--export-filename={pdf_path}"],
                capture_output=True, text=True, timeout=90, check=False,
            )
            if r_pdf.returncode != 0 or not os.path.isfile(pdf_path):
                ok = False
        if png_path:
            r_png = subprocess.run(
                [ink, svg_path, "--export-type=png", f"--export-dpi={int(dpi)}",
                 "--export-background=#ffffff", "--export-background-opacity=1.0",
                 f"--export-filename={png_path}"],
                capture_output=True, text=True, timeout=90, check=False,
            )
            if r_png.returncode != 0 or not os.path.isfile(png_path):
                ok = False
        return ok
    except Exception:
        return False
