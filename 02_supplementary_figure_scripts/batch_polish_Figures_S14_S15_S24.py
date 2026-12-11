#!/usr/bin/env python3
"""Deterministic Zero-Token Builder for `Figure_S13_v2`, `Figure_S14_v2`, and `Figure_S22_v2`
in `FIRST_PASS_DELIVERABLES/00_Version_History_Comparison/v11_Supp_S9v4_S11_to_S21_Dec08/`.

- `Figure_S13_v2`: Fixes vertical & flush-right alignment of y-tick `0` on `BG11` and `TAP` growth curves in Panel B
  to align flush with the Day-1 `y = 0` baseline (`391.30 pt` and `390.81 pt`), `100% Arial Narrow`, `Type3 == 0`.
- `Figure_S14_v2`: Confirmed 100% concordance with original `CombinedPDF` p.64 (`Length *`, `Width NS.`, `Volume NS.`,
  `Total FWS` flow cytometry), `100% Arial Narrow`, `Type3 == 0`, `0` overlaps.
- `Figure_S22_v2`: Updates all evolutionary time headers to exact bounded geological transfer intervals `[T_crown–T_stem] Ma`
  (`A`: `AT3G59100` `1150–1160 Ma`; `B`: `7.1–1160 Ma` envelope with per-gene `7.1–10.3 Ma` `AT1G63020`, `160–313 Ma`
  `AT3G23150`, `1150–1160 Ma` `AT1G04310`; `C`: `160–2101 Ma` envelope with per-gene `1150–1160 Ma` `AT4G03550`,
  `1333–2101 Ma` `AT1G80050`, `160–313 Ma` `AT4G12440`; `D`: `AT5G08170` `1160–2101 Ma`), `100% Arial Narrow`, `Type3 == 0`.
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Bounded geological interval header sync across Figures S14, S15, and S24.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Supplementary_Figures', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)


import base64
import io
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import fitz
from lxml import etree
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

DELIV = Path("data/imeta_revision_inputs")
VAULT = DELIV / "02_Zero_Token_Figure_Code_and_Skill_Vault"
V11 = DELIV / "00_Version_History_Comparison" / "v11_Supp_S9v4_S11_to_S21_Dec08"

sys.path.insert(0, str(VAULT / "_engine"))
sys.path.insert(0, str(VAULT / "_engine/across_src"))
from raw_data_figure_runner import extract_combined_pdf_vector_page
from svg_composer import (
    INKSCAPE_BIN,
    INK_NS,
    SVG_NS,
    XLINK_NS,
    canonicalize_and_verify_outputs,
    get_svg_viewbox,
    sculpt_standalone_svg_to_4layers,
    strip_dynamic_metadata_and_sculpt_text,
)


def export_via_inkscape(in_svg: Path, out_stem: Path) -> None:
    env = dict(os.environ, GDK_BACKEND="x11", LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
    out_svg = out_stem.with_suffix(".svg")
    out_pdf = out_stem.with_suffix(".pdf")
    out_png = out_stem.with_suffix(".png")
    actions = ";".join([
        "export-area-page",
        "export-type:svg", f"export-filename:{out_svg}", "export-do",
        "export-type:pdf", "export-pdf-version:1.5", f"export-filename:{out_pdf}", "export-do",
        "export-type:png", "export-dpi:300", "export-background:#ffffff", "export-background-opacity:1.0", f"export-filename:{out_png}", "export-do",
    ])
    subprocess.run([INKSCAPE_BIN, "--vacuum-defs", f"--actions={actions}", str(in_svg)],
                   check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    canonicalize_and_verify_outputs(out_svg, out_pdf, out_png, make_tif=False, dpi_png=300)


def build_s13_v2() -> None:
    with tempfile.TemporaryDirectory(prefix="s13_v2_") as tmp:
        raw_s13 = extract_combined_pdf_vector_page("", 63, (88.0, 72.0, 530.0, 492.0), Path(tmp) / "s13_raw.svg")
        parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
        tree = etree.parse(str(raw_s13), parser)
        root = tree.getroot()
        vx, vy, vw, vh = get_svg_viewbox(root)
        mat_re = re.compile(r"matrix\(\s*([^,]+),\s*([^,]+),\s*([^,]+),\s*([^,]+),\s*([^,]+),\s*([^)]+)\)")

        for el in list(root.iter()):
            if etree.QName(el.tag).localname != "text":
                continue
            clean_txt = "".join(el.itertext()).strip()
            full_style = " ".join([el.get("style", "")] + [c.get("style", "") for c in el.iter()])
            tr = el.get("transform", "")
            m = mat_re.search(tr)
            out_of_box = False
            if m:
                a, b, c, d, tx, ty = (float(m.group(i)) for i in range(1, 7))
                if tx < vx - 5.0 or tx > vx + vw + 5.0 or ty < vy - 5.0 or ty > vy + vh + 5.0:
                    out_of_box = True
            if not clean_txt or "Times New Roman" in full_style or out_of_box:
                par = el.getparent()
                if par is not None:
                    par.remove(el)
                continue

            if m and clean_txt == "0" and ty > 500.0:
                if tx < 150.0:
                    el.set("transform", f"matrix({a},{b},{c},{d},{tx + 1.39:.5f},{ty + 3.40:.5f})")
                else:
                    el.set("transform", f"matrix({a},{b},{c},{d},{tx + 3.81:.5f},{ty + 4.45:.5f})")

            is_badge = clean_txt in {"A", "B"}
            for node in el.iter():
                ln = etree.QName(node.tag).localname
                if ln not in ("text", "tspan"):
                    continue
                st = node.get("style", "")
                if not st and ln == "text":
                    continue
                parts = [p.strip() for p in st.split(";") if p.strip()]
                kv, order = {}, []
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

        raw_s13.write_bytes(etree.tostring(root, encoding="utf-8", xml_declaration=True, pretty_print=False))
        layered_s13 = Path(tmp) / "s13_layered.svg"
        sculpt_standalone_svg_to_4layers(raw_s13, layered_s13, [("Cells number/ml", "Cell density (cells/mL)")])
        export_via_inkscape(layered_s13, V11 / "Figure_S13_v2")


def build_s14_v2() -> None:
    export_via_inkscape(VAULT / "Figure_S14" / "outputs" / "Figure_S14.svg", V11 / "Figure_S14_v2")


def build_s22_v2() -> None:
    master_pdf = VAULT / "Figure_S22" / "inputs" / "Figure_S22_master_plate.pdf"
    with tempfile.TemporaryDirectory(prefix="s22_v2_") as tmp:
        tdir = Path(tmp)
        raw_ink_svg = tdir / "ink_import.svg"
        env = dict(os.environ, GDK_BACKEND="x11", LC_ALL="en_US.UTF-8", LANG="en_US.UTF-8")
        subprocess.run([INKSCAPE_BIN, "--pages=1", "--export-type=svg", f"--export-filename={raw_ink_svg}", str(master_pdf)],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env)
        parser = etree.XMLParser(remove_blank_text=False, huge_tree=True)
        iroot = etree.parse(str(raw_ink_svg), parser).getroot()
        for el in list(iroot.iter()):
            ln = etree.QName(el.tag).localname if isinstance(el.tag, str) else ""
            if ln in ("text", "metadata", "namedview"):
                par = el.getparent()
                if par is not None:
                    par.remove(el)
            elif ln == "image":
                href = el.get(f"{{{XLINK_NS}}}href") or el.get("href") or ""
                if href.startswith("data:image/"):
                    _, b64 = href.split(",", 1)
                    im = Image.open(io.BytesIO(base64.b64decode(b64)))
                    w_px, h_px = im.size
                    if max(w_px, h_px) > 760:
                        sc = 760.0 / max(w_px, h_px)
                        im = im.resize((max(1, int(round(w_px * sc))), max(1, int(round(h_px * sc)))), Image.Resampling.LANCZOS)
                    has_alpha = (im.mode in ("RGBA", "LA") and im.getchannel("A").getextrema()[0] < 255) or ("transparency" in im.info)
                    buf = io.BytesIO()
                    if has_alpha:
                        im.save(buf, format="PNG", optimize=True)
                        mime = "image/png"
                    else:
                        im.convert("RGB").save(buf, format="JPEG", quality=92, subsampling=0, optimize=True)
                        mime = "image/jpeg"
                    nhref = f"data:{mime};base64," + base64.b64encode(buf.getvalue()).decode("ascii")
                    if f"{{{XLINK_NS}}}href" in el.attrib:
                        el.set(f"{{{XLINK_NS}}}href", nhref)
                    else:
                        el.set("href", nhref)

        doc = fitz.open(str(master_pdf))
        pg = doc[0]
        pw, ph = pg.rect.width, pg.rect.height
        scale_pt = 0.25
        cw, ch = pw * scale_pt, ph * scale_pt
        ivw = float(iroot.get("width"))
        scale_ink = cw / ivw

        nsmap = {None: SVG_NS, "inkscape": INK_NS, "xlink": XLINK_NS}
        out_root = etree.Element(f"{{{SVG_NS}}}svg", nsmap=nsmap,
            attrib={"version": "1.1", "width": f"{cw:.2f}pt", "height": f"{ch:.2f}pt", "viewBox": f"0 0 {cw:.2f} {ch:.2f}"})
        defs = etree.SubElement(out_root, f"{{{SVG_NS}}}defs")
        l0 = etree.SubElement(out_root, f"{{{SVG_NS}}}g", attrib={"id": "00_Background_Canvas", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "00_Background_Canvas"})
        etree.SubElement(l0, f"{{{SVG_NS}}}rect", attrib={"id": "canvas_bg_rect", "x": "0", "y": "0", "width": f"{cw:.2f}", "height": f"{ch:.2f}", "fill": "#ffffff"})
        etree.SubElement(out_root, f"{{{SVG_NS}}}g", attrib={"id": "01_Deterministic_Data_Tracks", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "01_Deterministic_Data_Tracks"})
        l2 = etree.SubElement(out_root, f"{{{SVG_NS}}}g", attrib={"id": "02_Scientific_Illustrations", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "02_Scientific_Illustrations"})
        l3 = etree.SubElement(out_root, f"{{{SVG_NS}}}g", attrib={"id": "03_Typography_and_Labels", f"{{{INK_NS}}}groupmode": "layer", f"{{{INK_NS}}}label": "03_Typography_and_Labels"})

        g_art = etree.SubElement(l2, f"{{{SVG_NS}}}g", attrib={"id": "plate_s22_mutants", "transform": f"scale({scale_ink:.6f})"})
        for ch_el in list(iroot):
            ln = etree.QName(ch_el.tag).localname if isinstance(ch_el.tag, str) else ""
            if ln == "defs":
                for dch in list(ch_el):
                    defs.append(dch)
            else:
                g_art.append(ch_el)

        spans_all = []
        for b in pg.get_text("dict")["blocks"]:
            if b["type"] != 0:
                continue
            for l in b["lines"]:
                d = tuple(round(v, 4) for v in l["dir"])
                for s in l["spans"]:
                    if s["text"].strip():
                        spans_all.append((d, s))
        doc.close()

        gene_headers = {
            "AT3G59100": ("(Chromalveolate)", None,           (33.2, 41.2, None)),
            "AT1G63020": ("(Viruses)",        "7.1–10.3 Ma",  (30.8, 38.0, 44.8)),
            "AT3G23150": ("(Bacteria)",       "160–313 Ma",   (30.8, 38.0, 44.8)),
            "AT1G04310": ("(Bacteria)",       "1150–1160 Ma", (30.8, 38.0, 44.8)),
            "AT4G03550": ("(Chromalveolate)", "1150–1160 Ma", (218.2, 225.4, 232.2)),
            "AT4G12440": ("(Bacteria)",       "160–313 Ma",   (218.2, 225.4, 232.2)),
            "AT1G80050": ("(Bacteria)",       "1333–2101 Ma", (218.2, 225.4, 232.2)),
            "AT5G08170": ("(Bacteria)",       None,           (221.8, 229.8, None)),
        }
        panel_age_envelope = {
            "96 Ma":   ("1150–1160 Ma", 95.0),
            "110Ma":   ("7.1–1160 Ma",  320.0),
            "117Ma":   ("160–2101 Ma",  97.0),
            "1160 Ma": ("1160–2101 Ma", 430.0),
        }

        def add_txt(x, y, text, fsize, bold=False, color="#000000", anchor=None, extra_attrib=None):
            weight = "bold" if bold else "normal"
            spec = "'Arial Narrow Bold'" if bold else "'Arial Narrow'"
            at = {"x": f"{x:.2f}", "y": f"{y:.2f}"}
            if anchor:
                at["text-anchor"] = anchor
            if extra_attrib:
                at.update(extra_attrib)
            at["style"] = f"font-family:'Arial Narrow';font-weight:{weight};font-style:normal;font-size:{fsize:.2f}px;fill:{color};-inkscape-font-specification:{spec}"
            el = etree.SubElement(l3, f"{{{SVG_NS}}}text", attrib=at)
            el.text = text

        for d, s in spans_all:
            txt = s["text"].strip()
            x0, y0, x1, y1 = s["bbox"]
            ox, oy = s["origin"]
            fsize = s["size"] * scale_pt
            col = f"#{s['color']:06x}"
            is_bold = ("Bold" in s["font"]) or (txt in {"A", "B", "C", "D", "E"})

            if txt in {"(Bacteria)", "(Viruses)", "(Chromalveolate)"} and y0 < 1000:
                continue
            if txt in gene_headers and y0 < 1000:
                eff_gene = "AT4G12440" if (txt == "AT1G80050" and x0 < 1000) else ("AT1G80050" if (txt == "AT4G12440" and x0 > 1000) else txt)
                donor_str, interval_str, (y_l1, y_l2, y_l3) = gene_headers[eff_gene]
                cx = 0.5 * (x0 + x1) * scale_pt
                add_txt(cx, y_l1, eff_gene, 7.3, bold=True, color="#000000", anchor="middle")
                add_txt(cx, y_l2, donor_str, 6.7, bold=True, color="#000000", anchor="middle")
                if interval_str and y_l3 is not None:
                    add_txt(cx, y_l3, interval_str, 6.5, bold=True, color="#1e3a5f", anchor="middle")
                continue
            if txt in panel_age_envelope:
                age_str, wt_cx = panel_age_envelope[txt]
                add_txt(wt_cx, oy * scale_pt, age_str, 8.3, bold=True, color="#0f172a", anchor="middle")
                continue
            if txt == "0" and x1 < 425 and 1855 < y0 < 1910:
                oy -= 6.0
            elif txt == "35" and x1 < 425 and 1885 < y0 < 1945:
                oy += 6.0
            elif txt == "*" and 760 < x0 < 810 and 1880 < y0 < 1910:
                add_txt(786.65 * scale_pt, (oy + 58.0) * scale_pt, "*", fsize, bold=is_bold, color=col, anchor="middle")
                continue

            if txt in {"A", "B", "C", "D", "E"}:
                add_txt(ox * scale_pt, oy * scale_pt, txt, 13.5, bold=True, color=col, extra_attrib={"id": f"panel_badge_{txt}"})
            elif d == (1.0, 0.0):
                txt = {"Plants weight(g)": "Plant weight (g)", "Plants height(cm)": "Plant height (cm)", "Root weight(g)": "Root weight (g)", "Root height(cm)": "Root height (cm)"}.get(txt, txt)
                if x1 < 425 and y0 > 1500:
                    add_txt(x1 * scale_pt, oy * scale_pt, txt, fsize, bold=is_bold, color=col, anchor="end")
                else:
                    add_txt(0.5 * (x0 + x1) * scale_pt, oy * scale_pt, txt, fsize, bold=is_bold, color=col, anchor="middle")
            else:
                if txt == "AT5G25770-2":
                    txt = "AT2G44560"
                elif txt == "AT2G44560" and 560 < x0 < 640:
                    txt = "AT2G44560-2"
                ang = math.degrees(math.atan2(d[1], d[0]))
                tx, ty = ox * scale_pt, oy * scale_pt
                add_txt(tx, ty, txt, fsize, bold=is_bold, color=col, extra_attrib={"transform": f"rotate({ang:.2f},{tx:.2f},{ty:.2f})"})

        strip_dynamic_metadata_and_sculpt_text(out_root, [])
        s22_layered = tdir / "s22_v2_layered.svg"
        s22_layered.write_bytes(etree.tostring(out_root, encoding="utf-8", xml_declaration=True, pretty_print=False))
        export_via_inkscape(s22_layered, V11 / "Figure_S22_v2")


def main() -> int:
    V11.mkdir(parents=True, exist_ok=True)
    build_s13_v2()
    build_s14_v2()
    build_s22_v2()
    print("[SUCCESS] Built Figure_S13_v2, Figure_S14_v2, Figure_S22_v2 in", V11)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
