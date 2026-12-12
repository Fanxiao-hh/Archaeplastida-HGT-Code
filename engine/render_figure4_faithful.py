#!/usr/bin/env python3
"""Faithful renderer for Figure 4.

Composites clean 123-genome M3 quantitative data and 100% genuine Arial Narrow
typography directly onto the lossless author artwork template extracted from
original Figure3.pdf (595.276 x 664.596 pt).
"""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure 3 helper: render_figure4_faithful.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import argparse
import json
import math
from pathlib import Path
from lxml import etree as E
import fitz
from PIL import Image

import figure4_statistics as fs

SLOT = Path(__file__).resolve().parents[1]
INPUT = SLOT / "inputs"

FONT_REG = Path("/System/Library/Fonts/Supplemental/Arial Narrow.ttf")
FONT_BOLD = Path("/System/Library/Fonts/Supplemental/Arial Narrow Bold.ttf")

SPHERES = [
    (35.28, 368.92),
    (96.72, 359.80),
    (164.64, 350.92),
    (234.96, 339.88),
    (304.56, 340.36),
    (373.68, 355.72),
    (424.08, 358.60),
    (478.32, 370.60),
]

TERM_COLORS_DRAW = [
    "#669669",
    "#a17767",
    "#6b79ba",
    "#e85e37",
    "#c46aaa",
    "#66bc46",
    "#2ea4d1",
    "#816f9e",
]

CAT_COLS = [
    (36.51, 487.5, 516.77, 541.10, ["Cell wall", "development"], "#669669"),
    (100.56, 502.8, 543.16, 566.68, ["Lateral organ and", "root development"], "#a17767"),
    (169.44, 512.8, 547.00, 573.88, ["Response to salt", "& water stress"], "#6b79ba"),
    (236.40, 516.3, 552.28, 581.08, ["Response to biotic", "& abiotic stress"], "#e85e37"),
    (309.12, 513.5, 555.64, 582.04, ["Nitrogen Compound", "and Metabolism"], "#c46aaa"),
    (373.44, 509.3, 545.56, 570.04, ["Embryo", "Development"], "#3eb549"),
    (426.24, 499.6, 531.17, 555.20, ["Defense", "Responses"], "#1e72b2"),
    (479.70, 486.4, 512.95, 546.77, ["Heavy Metal", "Detoxification", "Mechanisms"], "#663b91"),
]

TOP_TAXA = [
    (47.82, 86.2, "Glaucophyta", "#2ca599", 6.0),
    (94.10, 86.2, "Rhodophyta", "#7e2225", 6.2),
    (132.93, 86.2, "Chlorophyta", "#598c44", 5.9),
    (176.31, 86.2, "Charophyceae", "#37914e", 6.2),
    (220.29, 86.2, "Bryophyta", "#596937", 6.2),
    (265.07, 86.2, "Pteridophyta", "#2e8a8a", 6.2),
    (318.06, 85.9, "Gymnospermae", "#92c54e", 6.1),
    (363.22, 85.9, "Gramineae", "#c495c3", 6.1),
    (410.61, 85.9, "Rosales", "#e13234", 6.2),
    (462.20, 85.9, "Glycine", "#6f4d2b", 6.2),
]

MILESTONE_BOXES = [
    (111.12, "Viridiplantae", "1160 Ma", "#377f44", 6.3),
    (160.84, "Streptophyta", "1150 Ma", "#81482a", 6.3),
    (210.81, "Embryophyta", "427.4 Ma", "#2b6338", 6.3),
    (260.94, "Tracheophyta", "423.0 Ma", "#7f8084", 6.3),
    (311.13, "Mesangiospermae", "306.95 Ma", "#323463", 5.6),
    (361.06, "Pentapetalae", "196.0 Ma", "#ee2d2a", 6.3),
    (410.75, "Rosids", "163.5 Ma", "#f99c32", 6.3),
    (462.20, "Fabids", "125.0 Ma", "#7a2b7f", 6.3),
]

TRACK_BOUNDS = {
    "Streptophyta": (143.4, 169.1, "#436538"),
    "Chlorophyta": (172.0, 197.8, "#61bb46"),
    "Rhodophyta": (200.7, 226.5, "#c03a3b"),
    "Glaucophyta": (228.4, 254.2, "#2b9fa3"),
}

SUBCLADE_CALLOUTS = {
    "Streptophyta": [
        (110.5, 152.5, "Streptophyta", "#81482a"),
        (294.0, 155.8, "Embryophyta", "#2b6338"),
        (335.0, 161.2, "Tracheophyta", "#6b6c70"),
        (381.0, 151.0, "Mesangiospermae", "#323463"),
        (475.0, 148.8, "Pentapetalae", "#ee2d2a"),
        (477.0, 155.2, "Rosids", "#f99c32"),
        (478.0, 161.6, "Fabids", "#7a2b7f"),
    ],
    "Chlorophyta": [
        (112.0, 180.0, "Chlorophyta", "#598c44"),
        (264.0, 191.5, "Chlamydomonadales", "#6c9c43"),
        (331.0, 188.5, "Mamiellales", "#7fb84d"),
    ],
    "Rhodophyta": [
        (44.5, 209.5, "Rhodophyta", "#a92325"),
        (84.5, 208.5, "Bangiophyceae", "#b02b2d"),
        (128.0, 212.8, "Porphyridiaceae", "#b53437"),
        (127.0, 219.8, "Cyanidiaceae", "#c43f42"),
        (232.0, 222.8, "Florideophyceae", "#c03a3b"),
        (356.0, 220.2, "Gracilariaceae", "#d74e53"),
        (408.0, 219.8, "Bangiaceae", "#c94246"),
    ],
    "Glaucophyta": [
        (253.0, 242.0, "Glaucocystophyceae", "#2ca599"),
    ],
}


def hex_to_rgb01(h: str) -> tuple[float, float, float]:
    h = h.lstrip("#")
    return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0)


class DualCanvas:
    """Simultaneously writes exact vector primitives & genuine Arial Narrow text to PDF and SVG."""

    def __init__(self, template_pdf: Path, template_svg: Path):
        self.doc = fitz.open(str(template_pdf))
        self.page = self.doc[0]
        self.page.insert_font(fontname="ANB", fontfile=str(FONT_BOLD))
        self.page.insert_font(fontname="ANR", fontfile=str(FONT_REG))
        self.fb = fitz.Font(fontfile=str(FONT_BOLD))
        self.fr = fitz.Font(fontfile=str(FONT_REG))

        parser = E.XMLParser(remove_blank_text=False)
        self.svg_tree = E.parse(str(template_svg), parser)
        self.svg_root = self.svg_tree.getroot()
        ns = "http://www.w3.org/2000/svg"
        self.ns = ns
        style_el = E.Element(f"{{{ns}}}style")
        style_el.text = "text { font-family: 'Arial Narrow', ArialNarrow, sans-serif; }"
        self.svg_root.insert(0, style_el)
        self.g_data = E.SubElement(self.svg_root, f"{{{ns}}}g", id="01_Deterministic_Data_Tracks")
        self.g_text = E.SubElement(self.svg_root, f"{{{ns}}}g", id="03_Typography_and_Labels")

    def text(self, x: float, y: float, txt: str, size: float, bold: bool = True, color: str = "#101214", align: str = "center", rotate: int = 0):
        fobj = self.fb if bold else self.fr
        fname = "ANB" if bold else "ANR"
        rgb = hex_to_rgb01(color)
        w = fobj.text_length(txt, fontsize=size)

        if rotate == 90:
            # 90 deg counter-clockwise vertical label centered at (x, y)
            pt = fitz.Point(x + size * 0.34, y + w / 2.0)
            self.page.insert_text(pt, txt, fontname=fname, fontsize=size, color=rgb, rotate=90)
            el = E.SubElement(
                self.g_text,
                f"{{{self.ns}}}text",
                x=f"{x:.2f}",
                y=f"{y:.2f}",
                fill=color,
                transform=f"rotate(-90 {x:.2f} {y:.2f})",
            )
            el.set("font-size", f"{size:.2f}px")
            el.set("font-weight", "bold" if bold else "normal")
            el.set("text-anchor", "middle")
            el.set("dominant-baseline", "central")
            el.text = txt
            return

        if align == "center":
            x0 = x - w / 2.0
            anchor = "middle"
        elif align == "end":
            x0 = x - w
            anchor = "end"
        else:
            x0 = x
            anchor = "start"

        self.page.insert_text(fitz.Point(x0, y), txt, fontname=fname, fontsize=size, color=rgb)
        el = E.SubElement(self.g_text, f"{{{self.ns}}}text", x=f"{x:.2f}", y=f"{y:.2f}", fill=color)
        el.set("font-size", f"{size:.2f}px")
        el.set("font-weight", "bold" if bold else "normal")
        el.set("text-anchor", anchor)
        el.text = txt

    def subscript_formula(self, x: float, y: float, base: str, sub: str, size: float = 6.8, sub_size: float = 4.5, color: str = "#101214"):
        rgb = hex_to_rgb01(color)
        wb = self.fb.text_length(base, fontsize=size)
        self.page.insert_text(fitz.Point(x, y), base, fontname="ANB", fontsize=size, color=rgb)
        self.page.insert_text(fitz.Point(x + wb + 0.15, y + 1.4), sub, fontname="ANB", fontsize=sub_size, color=rgb)

        el = E.SubElement(self.g_text, f"{{{self.ns}}}text", x=f"{x:.2f}", y=f"{y:.2f}", fill=color)
        el.set("font-size", f"{size:.2f}px")
        el.set("font-weight", "bold")
        el.text = base
        ts = E.SubElement(el, f"{{{self.ns}}}tspan", dy="1.4", dx="0.15")
        ts.set("font-size", f"{sub_size:.2f}px")
        ts.text = sub

    def line(self, x0: float, y0: float, x1: float, y1: float, color: str = "#101214", lw: float = 0.6):
        sh = self.page.new_shape()
        sh.draw_line(fitz.Point(x0, y0), fitz.Point(x1, y1))
        sh.finish(color=hex_to_rgb01(color), width=lw, lineCap=0)
        sh.commit()
        el = E.SubElement(
            self.g_data,
            f"{{{self.ns}}}line",
            x1=f"{x0:.2f}",
            y1=f"{y0:.2f}",
            x2=f"{x1:.2f}",
            y2=f"{y1:.2f}",
            stroke=color,
        )
        el.set("stroke-width", f"{lw:.2f}")

    def polyline(self, pts: list[tuple[float, float]], color: str, lw: float = 0.65):
        if len(pts) < 2:
            return
        sh = self.page.new_shape()
        sh.draw_polyline([fitz.Point(px, py) for px, py in pts])
        sh.finish(color=hex_to_rgb01(color), width=lw, lineJoin=1, lineCap=1)
        sh.commit()
        el = E.SubElement(
            self.g_data,
            f"{{{self.ns}}}polyline",
            fill="none",
            stroke=color,
            points=" ".join(f"{px:.2f},{py:.2f}" for px, py in pts),
        )
        el.set("stroke-width", f"{lw:.2f}")
        el.set("stroke-linejoin", "round")
        el.set("stroke-linecap", "round")

    def bezier_ribbon(self, p0: tuple[float, float], p1: tuple[float, float], p2: tuple[float, float], p3: tuple[float, float], color: str, lw: float, opacity: float = 0.86):
        sh = self.page.new_shape()
        sh.draw_bezier(fitz.Point(*p0), fitz.Point(*p1), fitz.Point(*p2), fitz.Point(*p3))
        sh.finish(color=hex_to_rgb01(color), width=lw, stroke_opacity=opacity, lineCap=1)
        sh.commit()
        d_str = f"M {p0[0]:.2f},{p0[1]:.2f} C {p1[0]:.2f},{p1[1]:.2f} {p2[0]:.2f},{p2[1]:.2f} {p3[0]:.2f},{p3[1]:.2f}"
        el = E.SubElement(self.g_data, f"{{{self.ns}}}path", d=d_str, fill="none", stroke=color)
        el.set("stroke-width", f"{lw:.2f}")
        el.set("stroke-opacity", f"{opacity:.2f}")
        el.set("stroke-linecap", "round")

    def circle_fill(self, cx: float, cy: float, r: float, fill: str, stroke: str | None = None, lw: float = 0.35):
        sh = self.page.new_shape()
        sh.draw_circle(fitz.Point(cx, cy), r)
        sh.finish(
            fill=hex_to_rgb01(fill),
            color=hex_to_rgb01(stroke) if stroke else None,
            width=lw if stroke else 0,
        )
        sh.commit()
        el = E.SubElement(self.g_data, f"{{{self.ns}}}circle", cx=f"{cx:.2f}", cy=f"{cy:.2f}", r=f"{r:.2f}", fill=fill)
        if stroke:
            el.set("stroke", stroke)
            el.set("stroke-width", f"{lw:.2f}")

    def pie(self, cx: float, cy: float, r: float, counts: list[int], colors: list[str]):
        tot = sum(counts)
        if tot <= 0:
            return
        nz = [(v, c) for v, c in zip(counts, colors) if v > 0]
        if len(nz) == 1:
            self.circle_fill(cx, cy, r, nz[0][1], stroke="#ffffff", lw=0.25)
            return
        ang = -math.pi / 2.0
        for val, col in nz:
            sweep = 2.0 * math.pi * (val / tot)
            steps = max(6, int(math.ceil(sweep / (math.pi / 18.0))))
            arc_pts = [(cx, cy)]
            for k in range(steps + 1):
                a = ang + sweep * (k / steps)
                arc_pts.append((cx + r * math.cos(a), cy + r * math.sin(a)))
            arc_pts.append((cx, cy))

            sh = self.page.new_shape()
            sh.draw_polyline([fitz.Point(px, py) for px, py in arc_pts])
            sh.finish(fill=hex_to_rgb01(col), color=(1.0, 1.0, 1.0), width=0.22, closePath=True, lineJoin=1)
            sh.commit()

            x1, y1 = cx + r * math.cos(ang), cy + r * math.sin(ang)
            x2, y2 = cx + r * math.cos(ang + sweep), cy + r * math.sin(ang + sweep)
            large = 1 if sweep > math.pi else 0
            d_str = f"M {cx:.2f},{cy:.2f} L {x1:.2f},{y1:.2f} A {r:.2f},{r:.2f} 0 {large},1 {x2:.2f},{y2:.2f} Z"
            el = E.SubElement(self.g_data, f"{{{self.ns}}}path", d=d_str, fill=col, stroke="#ffffff")
            el.set("stroke-width", "0.22")
            ang += sweep

    def save_all(self, out_stem: Path, dpi_png: int = 300):
        out_stem.parent.mkdir(parents=True, exist_ok=True)
        pdf_p = out_stem.with_suffix(".pdf")
        svg_p = out_stem.with_suffix(".svg")
        png_p = out_stem.with_suffix(".png")
        tif_p = out_stem.with_suffix(".tif")

        self.doc.subset_fonts()
        self.doc.save(str(pdf_p), garbage=4, deflate=True, no_new_id=True)
        self.svg_tree.write(str(svg_p), encoding="utf-8", xml_declaration=True)

        check_doc = fitz.open(str(pdf_p))
        pix = check_doc[0].get_pixmap(dpi=dpi_png, alpha=False)
        pix.save(str(png_p))
        im = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
        im.save(str(tif_p), format="TIFF", compression="tiff_lzw", dpi=(dpi_png, dpi_png))
        check_doc.close()


def render(data_dir: Path, out_stem: Path, stats_dir: Path | None = None) -> dict:
    art_prov = json.loads((INPUT / "artwork_provenance.json").read_text(encoding="utf-8"))
    line_colors = art_prov["swatches"]["line"]
    pie_colors = art_prov["swatches"]["pie"]
    terminals = art_prov["terminal_centers"]

    st = fs.compute(data_dir)
    if stats_dir is not None:
        fs.write_outputs(st, stats_dir)

    cv = DualCanvas(INPUT / "figure4_author_artwork.pdf", INPUT / "figure4_author_artwork.svg")

    # 1. Top 10 Taxon Strip Labels & 8 Dated Milestone Box Labels
    for xc, yb, label, col, sz in TOP_TAXA:
        cv.text(xc, yb, label, sz, bold=True, color=col, align="center")

    for xc, title, date_s, col, sz in MILESTONE_BOXES:
        cv.text(xc, 108.3, title, sz, bold=True, color=col, align="center")
        cv.text(xc, 115.0, date_s, 5.1, bold=True, color="#101214", align="center")

    # 2. Bold Explicit Geological Timeline Header: 1200 .. 0 (Mya)
    for mya in (1200, 1000, 800, 600, 400, 200):
        cv.text(fs.xage(mya), 140.2, str(mya), 9.6, bold=True, color="#101214", align="center")
    cv.text(498.5, 140.2, "0 (Mya)", 9.6, bold=True, color="#101214", align="start")

    # 3. Four Clade Temporal HGT Gene Family Count Tracks
    cv.text(7.8, 199.0, "HGT Gene Family Counts", 9.3, bold=True, color="#101214", rotate=90)
    for track in fs.TRACKS:
        y_top, y_bot, wm_col = TRACK_BOUNDS[track]
        xs, yy, top_val, _ = fs.curves(st, track)
        mid_val = top_val // 2
        y_span = (y_bot - 0.3) - (y_top + 1.8)
        for tick_v in (0, mid_val, top_val):
            yt = (y_bot - 0.3) - y_span * (tick_v / top_val)
            cv.line(22.4, yt, 24.7, yt, color="#101214", lw=0.45)
            dy_lbl = 0.6 if tick_v == 0 else (2.9 if tick_v == top_val else 1.8)
            cv.text(21.6, yt + dy_lbl, str(tick_v), 5.3, bold=True, color="#101214", align="end")

        # Draw 8 donor curves (draw Bacteria last among active curves or in donor order)
        for d_idx in (0, 2, 3, 4, 5, 6, 7, 1):
            arr = yy[d_idx]
            pts = [(float(xv), float((y_bot - 0.3) - y_span * (yv / top_val))) for xv, yv in zip(xs, arr)]
            lw = 0.80 if float(arr.max()) > 0.25 else 0.42
            cv.polyline(pts, color=line_colors[d_idx], lw=lw)

        cv.text(185.0, y_bot - 4.8, track, 10.4, bold=True, color=wm_col, align="center")
        for cx, cy, lbl, lcol in SUBCLADE_CALLOUTS[track]:
            cv.text(cx, cy, lbl, 4.7, bold=True, color=lcol, align="center")

    # 4. Paleoclimate CO2 & O2 Axis Labels + Carbonic Anhydrase Label
    cv.text(33.8, 286.5, "Percentage", 9.1, bold=True, color="#101214", rotate=90)
    for yt, lbl in [(269.6, "0.4%"), (275.9, "0.2%"), (282.2, "0.0%"), (289.2, "30%"), (294.5, "20%"), (299.8, "10%"), (305.1, "0%")]:
        cv.text(57.2, yt, lbl, 5.5, bold=True, color="#101214", align="end")
    cv.text(397.5, 269.6, "Carbonic Anhydrase", 8.5, bold=True, color="#792123", align="center")

    # 5. Bipartite Curved GO Innovation Network (8 Milestone Spheres -> 8 Functional Terminals)
    go_mat = st["milestone_category_GO_numbers"]
    scale_ref = 100.0
    # Draw thinner background links first, thicker foreground links on top
    links = []
    for i, (sx, sy) in enumerate(SPHERES):
        for j, (tx, ty) in enumerate(terminals):
            g_cnt = go_mat[i][j]
            if g_cnt > 0:
                links.append((g_cnt, i, j, sx, sy, tx, ty))
    links.sort(key=lambda item: item[0])

    for g_cnt, i, j, sx, sy, tx, ty in links:
        lw = 0.28 + 2.72 * min(g_cnt / scale_ref, 1.15)
        p0 = (sx, sy + 5.25)
        p3 = (tx, ty)
        dy = max(12.0, p3[1] - p0[1])
        dx = tx - sx
        # Graceful concave-up catenary ribbon curvature matching original Figure3.pdf
        p1 = (sx + 0.14 * dx, p0[1] + 0.68 * dy)
        p2 = (sx + 0.56 * dx, p3[1] + min(5.5, 0.012 * abs(dx)))
        cv.bezier_ribbon(p0, p1, p2, p3, color=fs.COLORS[j], lw=lw, opacity=0.85)

    # Re-stamp the 8 solid colored terminal circles cleanly over ribbon endpoints
    for j, (tx, ty) in enumerate(terminals):
        cv.circle_fill(tx, ty, 4.83, fill=TERM_COLORS_DRAW[j])

    # 6. Eight Scaled Donor-Composition Pie Charts, Bold Counts, and Category Rounded Box Labels
    totals = st["category_totals"]
    c_min, c_max = min(totals), max(totals)
    for j, (xc, icon_bot, box_top, box_bot, lines, col) in enumerate(CAT_COLS):
        cnt = totals[j]
        y_cnt_base = box_top - 2.8
        cv.text(xc, y_cnt_base, f"{cnt:,}", 6.9, bold=True, color=col, align="center")

        top_lim = icon_bot + 1.8
        bot_lim = y_cnt_base - 6.8
        max_fit_r = max(3.6, 0.48 * (bot_lim - top_lim))
        frac = (cnt - c_min) / max(1, c_max - c_min)
        r_des = 4.6 + 6.8 * math.sqrt(frac)
        r_pie = min(r_des, max_fit_r)
        cy_pie = bot_lim - r_pie - 0.6
        cv.pie(xc, cy_pie, r_pie, st["category_donors"][j], pie_colors)

        n_ln = len(lines)
        line_step = 9.3 if n_ln == 2 else 8.8
        yc_box = 0.5 * (box_top + box_bot)
        first_base = yc_box - 0.5 * (n_ln - 1) * line_step + 2.6
        sz_cat = 7.9 if j not in (1, 3, 4) else 7.6
        for k, ln in enumerate(lines):
            cv.text(xc, first_base + k * line_step, ln, sz_cat, bold=True, color=col, align="center")

    # 7. Right-Hand Legends & Bottom Section Titles
    cv.text(519.0, 165.0, "Line color", 9.4, bold=True, color="#101214", align="start")
    line_ys = [174.27, 182.79, 191.31, 199.83, 208.36, 216.88, 225.40, 233.92]
    for yc, d_lbl in zip(line_ys, fs.DONORS):
        cv.text(531.5, yc + 2.1, d_lbl, 6.3, bold=True, color="#101214", align="start")

    cv.text(519.0, 279.0, "Shadow color", 9.4, bold=True, color="#101214", align="start")
    cv.rect_fill(516.12, 288.68, 17.64, 5.30, fill="#bce0c3", stroke=None)
    cv.line(516.12, 288.68, 533.76, 288.68, color="#2b673b", lw=0.95)
    cv.subscript_formula(537.5, 293.6, "CO", "2", size=6.9, sub_size=4.6)
    cv.rect_fill(516.12, 301.90, 17.64, 5.30, fill="#b4e0f5", stroke=None)
    cv.line(516.12, 301.90, 533.76, 301.90, color="#3177aa", lw=0.95)
    cv.subscript_formula(537.5, 306.8, "O", "2", size=6.9, sub_size=4.6)

    cv.text(519.0, 378.8, "Line thickness", 9.4, bold=True, color="#101214", align="start")
    for yc, go_tier in [(390.23, 100), (398.26, 50), (406.45, 25)]:
        lw_leg = 0.28 + 2.72 * (go_tier / scale_ref)
        cv.line(516.2, yc, 533.7, yc, color="#101214", lw=lw_leg)
        cv.text(537.8, yc + 2.2, f"{go_tier} GO Term", 6.4, bold=True, color="#101214", align="start")

    cv.text(519.0, 482.5, "Pie color", 9.4, bold=True, color="#101214", align="start")
    pie_ys = [493.42, 502.89, 512.35, 521.81, 531.27, 540.73, 550.19]
    for yc, p_lbl in zip(pie_ys, fs.PIE):
        cv.text(529.5, yc + 2.2, p_lbl, 6.4, bold=True, color="#101214", align="start")

    cv.text(3.5, 576.8, "Function Terms", 12.0, bold=True, color="#7e2225", align="start")
    cv.text(448.6, 626.8, "GENE POOL", 13.4, bold=True, color="#26aedd", align="start")

    cv.save_all(out_stem, dpi_png=300)
    return st


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True, type=Path)
    ap.add_argument("--out-stem", required=True, type=Path)
    ap.add_argument("--stats-dir", type=Path, default=None)
    args = ap.parse_args()
    st = render(args.data_dir.resolve(), args.out_stem.resolve(), args.stats_dir.resolve() if args.stats_dir else None)
    print(f"[render_figure4_faithful OK] {st['acquisitions']} acquisitions, {st['root_families']} families -> {args.out_stem}.{{pdf,svg,png,tif}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
