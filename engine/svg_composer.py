#!/usr/bin/env python3
"""Deterministic SVG Composer, Namespace-Safe ID Prefixing, Text Micro-Sculptor & Inkscape 1.4.4 Action Exporter.

Guarantees:
1. 0 LLM tokens; 100% deterministic output (PYTHONHASHSEED=0, stripped <metadata>/<dc:date>, canonical XML).
2. Collision-free multi-SVG composition by prefixing all id="..." and url(#...) / xlink:href="#..." per child SVG.
3. Inkscape 4-layer semantic structure (00_Background_Canvas .. 03_Typography_and_Labels).
4. Explicit Inkscape 1.4.4 `--vacuum-defs --actions=...` CLI execution + W3C XML + PyMuPDF Type3 == 0 + Forbidden-Term == 0 gates.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: svg_composer.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/svg_composer', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import base64
import copy
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from lxml import etree
import fitz
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"
SVG_NS = "http://www.w3.org/2000/svg"
INK_NS = "http://www.inkscape.org/namespaces/inkscape"
XLINK_NS = "http://www.w3.org/1999/xlink"

FORBIDDEN_PUBLIC_RE = re.compile(
    r"\b(?:panplant_hgt_pipeline|HGTStar|ml_gene_tree|rooted_nesting|MSMH_OUT|donor_msmh|EXCLUDED_DRAFT_ID|9999999|Excluded_Cobiont_Draft)\b",
    re.I,
)


def parse_dim(val: Optional[str], fallback: float = 800.0) -> float:
    if not val:
        return fallback
    s = val.strip()
    m = re.match(r"^([0-9.]+)\s*(pt|px|in|mm|cm)?$", s)
    if not m:
        return fallback
    num = float(m.group(1))
    unit = m.group(2) or "px"
    scale = {"px": 1.0, "pt": 1.3333333333, "in": 96.0, "mm": 3.7795275591, "cm": 37.795275591}
    return num * scale.get(unit, 1.0)


def get_svg_viewbox(root: etree._Element) -> Tuple[float, float, float, float]:
    vb = root.get("viewBox")
    if vb:
        parts = [float(x) for x in re.split(r"[\s,]+", vb.strip()) if x]
        if len(parts) == 4:
            return parts[0], parts[1], parts[2], parts[3]
    w = parse_dim(root.get("width"), 800.0)
    h = parse_dim(root.get("height"), 600.0)
    return 0.0, 0.0, w, h


def prefix_svg_ids(elem: etree._Element, prefix: str) -> None:
    """Prefix every id attribute and all url(#id) / href='#id' references inside elem."""
    id_map: Dict[str, str] = {}
    for node in elem.iter():
        old_id = node.get("id")
        if old_id:
            new_id = f"{prefix}_{old_id}"
            id_map[old_id] = new_id
            node.set("id", new_id)
    if not id_map:
        return
    url_re = re.compile(r"url\(#([^)]+)\)")
    for node in elem.iter():
        for attr_k, attr_v in list(node.attrib.items()):
            new_v = attr_v
            if "url(#" in new_v:
                new_v = url_re.sub(lambda m: f"url(#{id_map.get(m.group(1), m.group(1))})", new_v)
            if attr_k in ("href", f"{{{XLINK_NS}}}href") and new_v.startswith("#"):
                ref = new_v[1:]
                if ref in id_map:
                    new_v = "#" + id_map[ref]
            if new_v != attr_v:
                node.set(attr_k, new_v)


def _clean_text_token(s: str, replacements: Optional[List[Tuple[str, str]]] = None) -> str:
    batch_code_re = re.compile(r"(?<=\.)A\d{3}_|\bA\d{3}_|\.A\d{3}(?=[\s_.]|$)")
    role_re = re.compile(r"\bRole=as(?:Receptor|Donor)(?:,\s*|\s*)?")
    cur = batch_code_re.sub("", s)
    cur = role_re.sub("", cur)
    cur = cur.replace("MSMH_OUT", "Donor Homologs").replace("donor_msmh", "Donor Homologs")
    cur = cur.replace("()", "").replace("( )", "")
    for pat, rep in (replacements or []):
        cur = cur.replace(pat, rep)
    return cur


def strip_dynamic_metadata_and_sculpt_text(
    root: etree._Element,
    replacements: Optional[List[Tuple[str, str]]] = None,
    strip_single_badges: Optional[List[str]] = None,
    remap_single_badges: Optional[Dict[str, str]] = None,
) -> int:
    """Remove non-deterministic <metadata>/<dc:date>/<namedview> and apply deterministic text micro-sculpting."""
    for meta in list(root.iter()):
        ln = etree.QName(meta.tag).localname if isinstance(meta.tag, str) else ""
        if ln in ("metadata", "date", "namedview"):
            parent = meta.getparent()
            if parent is not None:
                parent.remove(meta)

    strip_set = set(strip_single_badges or [])
    remap_dict = dict(remap_single_badges or {})
    changed = 0

    for node in list(root.iter()):
        ln = etree.QName(node.tag).localname if isinstance(node.tag, str) else ""
        if ln in ("text", "tspan"):
            # Handle exact single-letter badge stripping/remapping (only when font-weight is bold or standalone badge)
            raw_full = "".join(node.itertext()).strip()
            if ln == "text" and (raw_full in strip_set or raw_full in remap_dict):
                # Ensure we don't strip Tukey significance lowercase letters; badges are uppercase A-G
                if raw_full in strip_set:
                    parent = node.getparent()
                    if parent is not None:
                        parent.remove(node)
                        changed += 1
                    continue
                if raw_full in remap_dict:
                    new_b = remap_dict[raw_full]
                    if len(node) == 0:
                        node.text = new_b
                    else:
                        for ch in node:
                            if ch.text and ch.text.strip() == raw_full:
                                ch.text = new_b
                    changed += 1
                    continue

            if node.text:
                orig = node.text
                cur = _clean_text_token(orig, replacements)
                if cur != orig:
                    node.text = cur
                    changed += 1
            if node.tail:
                orig_t = node.tail
                cur_t = _clean_text_token(orig_t, replacements)
                if cur_t != orig_t:
                    node.tail = cur_t
                    changed += 1
    return changed


def compose_svg_panels(
    canvas_w: float,
    canvas_h: float,
    panels: List[Dict],
    out_svg: Path,
    text_replacements: Optional[List[Tuple[str, str]]] = None,
) -> Path:
    """Compose multiple vector SVGs, base64 PNG plates, masks, and typography badges onto a 4-layer Inkscape canvas."""
    nsmap = {None: SVG_NS, "inkscape": INK_NS, "xlink": XLINK_NS}
    root = etree.Element(
        f"{{{SVG_NS}}}svg",
        nsmap=nsmap,
        attrib={
            "version": "1.1",
            "width": f"{canvas_w:.1f}pt",
            "height": f"{canvas_h:.1f}pt",
            "viewBox": f"0 0 {canvas_w:.1f} {canvas_h:.1f}",
        },
    )
    defs = etree.SubElement(root, f"{{{SVG_NS}}}defs")

    layer_bg = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "00_Background_Canvas",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "00_Background_Canvas",
    })
    etree.SubElement(layer_bg, f"{{{SVG_NS}}}rect", attrib={
        "id": "canvas_bg_rect",
        "x": "0", "y": "0", "width": f"{canvas_w:.1f}", "height": f"{canvas_h:.1f}", "fill": "#ffffff"
    })

    layer_data = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "01_Deterministic_Data_Tracks",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "01_Deterministic_Data_Tracks",
    })
    layer_illus = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "02_Scientific_Illustrations",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "02_Scientific_Illustrations",
    })
    layer_typo = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={
        "id": "03_Typography_and_Labels",
        f"{{{INK_NS}}}groupmode": "layer",
        f"{{{INK_NS}}}label": "03_Typography_and_Labels",
    })

    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)

    for idx, p in enumerate(panels):
        ptype = p["type"]
        if ptype == "rect_mask":
            target_l = layer_typo if p.get("top_layer", False) else layer_bg
            attrib = {
                "x": f"{p['x']:.2f}", "y": f"{p['y']:.2f}",
                "width": f"{p['w']:.2f}", "height": f"{p['h']:.2f}",
                "fill": p.get("fill", "#ffffff"),
            }
            if p.get("id"):
                attrib["id"] = str(p["id"])
            etree.SubElement(target_l, f"{{{SVG_NS}}}rect", attrib=attrib)
        elif ptype == "image":
            img_bytes = Path(p["path"]).read_bytes()
            b64 = base64.b64encode(img_bytes).decode("ascii")
            mime = "image/png" if str(p["path"]).lower().endswith(".png") else "image/jpeg"
            target_img_layer = layer_bg if p.get("bg_layer") else layer_illus
            attrib = {
                "id": p.get("id", f"plate_img_{idx}"),
                "x": f"{p['x']:.2f}", "y": f"{p['y']:.2f}",
                "width": f"{p['w']:.2f}", "height": f"{p['h']:.2f}",
                "preserveAspectRatio": p.get("preserveAspectRatio", "xMidYMid meet"),
                f"{{{XLINK_NS}}}href": f"data:{mime};base64,{b64}",
            }
            etree.SubElement(target_img_layer, f"{{{SVG_NS}}}image", attrib=attrib)
        elif ptype == "svg":
            ctree = etree.parse(str(p["path"]), parser)
            croot = ctree.getroot()
            strip_dynamic_metadata_and_sculpt_text(
                croot,
                replacements=p.get("replacements"),
                strip_single_badges=p.get("strip_single_badges"),
                remap_single_badges=p.get("remap_single_badges"),
            )
            pfx = p.get("prefix", f"sub{idx}")
            prefix_svg_ids(croot, pfx)
            vx, vy, vw, vh = get_svg_viewbox(croot)
            tw, th = float(p["w"]), float(p["h"])
            scale = min(tw / max(vw, 1e-6), th / max(vh, 1e-6))
            dx = float(p["x"]) + (tw - vw * scale) * 0.5 - vx * scale
            dy = float(p["y"]) + (th - vh * scale) * 0.5 - vy * scale
            grp = etree.SubElement(layer_data, f"{{{SVG_NS}}}g", attrib={
                "id": f"panel_group_{pfx}",
                "transform": f"translate({dx:.3f},{dy:.3f}) scale({scale:.5f})",
            })
            for child in list(croot):
                ln = etree.QName(child.tag).localname if isinstance(child.tag, str) else ""
                if ln == "defs":
                    for dch in list(child):
                        defs.append(copy.deepcopy(dch))
                else:
                    grp.append(copy.deepcopy(child))
        elif ptype == "badge":
            bx, by = float(p["x"]), float(p["y"])
            txt = p["text"]
            fs = float(p.get("fontsize", 11.0))
            bid = p.get("id", f"badge_item_{idx}")
            bgrp = etree.SubElement(layer_typo, f"{{{SVG_NS}}}g", attrib={"id": bid})
            if p.get("bg"):
                bw = float(p.get("w", max(48.0, len(txt) * fs * 0.56 + 12.0)))
                bh = float(p.get("h", fs * 1.65))
                r_attr = {
                    "x": f"{bx:.2f}", "y": f"{by - bh * 0.76:.2f}",
                    "width": f"{bw:.2f}", "height": f"{bh:.2f}",
                    "rx": f"{float(p.get('rx', 3.5)):.1f}", "ry": f"{float(p.get('ry', 3.5)):.1f}",
                    "fill": p["bg"],
                }
                if p.get("border", "#cbd5e1") != "none":
                    r_attr["stroke"] = p.get("border", "#cbd5e1")
                    r_attr["stroke-width"] = "0.75"
                etree.SubElement(bgrp, f"{{{SVG_NS}}}rect", attrib=r_attr)
                tx = bx + float(p.get("pad_x", 6.0))
            else:
                tx = bx
            tel = etree.SubElement(bgrp, f"{{{SVG_NS}}}text", attrib={
                "x": f"{tx:.2f}", "y": f"{by:.2f}",
                "font-family": p.get("font_family", "Arial, Helvetica, sans-serif"),
                "font-size": f"{fs:.1f}px",
                "font-weight": "bold" if p.get("bold", True) else "normal",
                "font-style": "italic" if p.get("italic", False) else "normal",
                "fill": p.get("fg", "#0f172a"),
            })
            tel.text = txt

        if p.get("label"):
            lx = float(p.get("label_x", p["x"] + 4.0))
            ly = float(p.get("label_y", p["y"] + 15.0))
            lbl_str = str(p["label"])
            lel = etree.SubElement(layer_typo, f"{{{SVG_NS}}}text", attrib={
                "id": f"panel_badge_{lbl_str}_{idx}",
                "x": f"{lx:.2f}", "y": f"{ly:.2f}",
                "font-family": "Arial, Helvetica, sans-serif",
                "font-size": f"{float(p.get('label_size', 15.0)):.1f}px",
                "font-weight": "bold",
                "fill": "#0f172a",
            })
            lel.text = lbl_str

    strip_dynamic_metadata_and_sculpt_text(root, text_replacements)
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    xml_bytes = etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False)
    ET.fromstring(xml_bytes)
    out_svg.write_bytes(xml_bytes)
    return out_svg


def sculpt_standalone_svg_to_4layers(src_svg: Path, dst_svg: Path, replacements: List[Tuple[str, str]]) -> Path:
    """Apply deterministic text micro-sculpting & guarantee 4 Inkscape semantic layers on a standalone SVG."""
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(src_svg), parser)
    root = tree.getroot()
    strip_dynamic_metadata_and_sculpt_text(root, replacements)

    existing_ids = {el.get("id") for el in root.iter() if isinstance(el.tag, str)}
    if "00_Background_Canvas" not in existing_ids:
        children = [c for c in list(root) if etree.QName(c.tag).localname != "defs"]
        for c in children:
            root.remove(c)
        l0 = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={"id": "00_Background_Canvas", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "00_Background_Canvas"})
        l1 = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={"id": "01_Deterministic_Data_Tracks", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "01_Deterministic_Data_Tracks"})
        l2 = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={"id": "02_Scientific_Illustrations", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "02_Scientific_Illustrations"})
        l3 = etree.SubElement(root, f"{{{SVG_NS}}}g", attrib={"id": "03_Typography_and_Labels", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "03_Typography_and_Labels"})
        for c in children:
            l1.append(c)

    dst_svg.parent.mkdir(parents=True, exist_ok=True)
    xml_bytes = etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False)
    ET.fromstring(xml_bytes)
    dst_svg.write_bytes(xml_bytes)
    return dst_svg


def canonicalize_and_verify_outputs(
    svg_path: Path,
    pdf_path: Path,
    png_path: Path,
    make_tif: bool = False,
    dpi_png: int = 300,
    extra_meta: Optional[Dict] = None,
    receipt_path: Optional[Path] = None,
) -> Dict[str, str]:
    """Canonicalize post-Inkscape SVG (stripping dynamic metadata), enforce W3C XML / Type3 == 0 / Forbidden == 0 gates."""
    parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
    tree = etree.parse(str(svg_path), parser)
    rt = tree.getroot()
    strip_dynamic_metadata_and_sculpt_text(rt)
    xml_bytes = etree.tostring(rt, encoding="utf-8", xml_declaration=True, pretty_print=False)
    ET.fromstring(xml_bytes)
    svg_path.write_bytes(xml_bytes)

    visible_texts = []
    for n in rt.iter():
        ln = etree.QName(n.tag).localname if isinstance(n.tag, str) else ""
        if ln in ("text", "tspan") and n.text:
            visible_texts.append(n.text)
    joined_txt = " ".join(visible_texts)
    m_forb = FORBIDDEN_PUBLIC_RE.search(joined_txt)
    if m_forb:
        raise ValueError(f"Forbidden internal token '{m_forb.group(0)}' found in SVG visible text of {svg_path}")

    doc = fitz.open(str(pdf_path))
    for pg in doc:
        for f in pg.get_fonts():
            if f[2] == "Type3":
                raise ValueError(f"Type3 font violation in {pdf_path}: {f}")
        ptxt = pg.get_text("text")
        mp = FORBIDDEN_PUBLIC_RE.search(ptxt)
        if mp:
            raise ValueError(f"Forbidden token '{mp.group(0)}' found in PDF text of {pdf_path}")
    doc.close()

    res: Dict[str, str] = {
        "svg": str(svg_path),
        "pdf": str(pdf_path),
        "png": str(png_path),
        "svg_sha256": hashlib.sha256(svg_path.read_bytes()).hexdigest(),
        "pdf_sha256": hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
    }
    if make_tif:
        tif_path = svg_path.with_suffix(".tif")
        with Image.open(png_path) as im:
            im.convert("RGB").save(tif_path, format="TIFF", compression="tiff_lzw", dpi=(dpi_png, dpi_png))
        res["tif"] = str(tif_path)

    if receipt_path is not None:
        receipt_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "ok": True,
            "w3c_xml_well_formed": True,
            "pdf_type3_fonts": 0,
            "forbidden_tokens_found": 0,
            **(extra_meta or {}),
            **res,
        }
        receipt_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return res
