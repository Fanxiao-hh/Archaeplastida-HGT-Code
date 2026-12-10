import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: itol_exporter.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/itol_exporter', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Track A: Native iTOL v6 annotation dataset generator + zero-dependency batch API uploader/exporter."""

import os
import shutil
import zipfile


PUSH_SCRIPT_TEMPLATE = r'''#!/usr/bin/env python3
"""Zero-dependency iTOL batch uploader & vector exporter for this acrossgenomes bundle.

Usage:
  # 1) Drag-and-drop mode (Free, no API key required):
  #    Open https://itol.embl.de/upload.cgi, upload tree.nwk, then drag any *.txt dataset onto the tree!
  #
  # 2) Automated API batch upload + PDF/SVG export (Requires iTOL subscription API key & project name):
  python3 push_to_itol.py --api-key "$ITOL_API_KEY" --project "MyProject" --format pdf,svg
"""
import argparse
import os
import sys
import urllib.parse
import urllib.request
import uuid


def post_multipart(url, fields, files):
    boundary = "----AcrossGenomesITOL" + uuid.uuid4().hex
    body = bytearray()
    for k, v in fields.items():
        body.extend(f"--{boundary}\r\n".encode())
        body.extend(f'Content-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n'.encode())
    for field_name, filename, data_bytes in files:
        body.extend(f"--{boundary}\r\n".encode())
        body.extend(
            f'Content-Disposition: form-data; name="{field_name}"; filename="{filename}"\r\n'
            f"Content-Type: application/zip\r\n\r\n".encode()
        )
        body.extend(data_bytes)
        body.extend(b"\r\n")
    body.extend(f"--{boundary}--\r\n".encode())
    req = urllib.request.Request(
        url,
        data=bytes(body),
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read()


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    default_zip = os.path.join(here, "__BUNDLE_ZIP__")
    ap = argparse.ArgumentParser(description="Upload iTOL bundle zip and optionally export PDF/SVG.")
    ap.add_argument("--zip", default=default_zip, help="Bundle zip path")
    ap.add_argument("--api-key", default=os.environ.get("ITOL_API_KEY", ""), help="iTOL subscription API key")
    ap.add_argument("--project", default=os.environ.get("ITOL_PROJECT", ""), help="Existing iTOL project name")
    ap.add_argument("--tree-name", default="__BUNDLE_NAME__", help="Display tree name on iTOL")
    ap.add_argument("--display-mode", default="2", choices=["1", "2", "3"],
                    help="1=rectangular, 2=circular, 3=unrooted")
    ap.add_argument("--format", default="pdf,svg", help="Comma-separated export formats (pdf,svg,png,eps)")
    ap.add_argument("--outdir", default=here, help="Directory for exported figures")
    args = ap.parse_args()

    if not args.api_key or not args.project:
        sys.exit(
            "[INFO] iTOL batch_uploader.cgi requires a paid subscription --api-key and --project.\n"
            f"       For free interactive use, upload {os.path.join(here, '00_tree.nwk')} to https://itol.embl.de/\n"
            "       and drag-and-drop the generated *.txt annotation files from this folder!"
        )
    with open(args.zip, "rb") as f:
        zbytes = f.read()

    print(f"[iTOL] Uploading {args.zip} ({len(zbytes):,} bytes) to batch_uploader.cgi ...")
    raw = post_multipart(
        "https://itol.embl.de/batch_uploader.cgi",
        {"APIkey": args.api_key, "projectName": args.project, "treeName": args.tree_name},
        [("zipFile", os.path.basename(args.zip), zbytes)],
    ).decode("utf-8", errors="replace").strip()
    print(raw)

    tree_id = None
    for line in raw.splitlines():
        if line.startswith("SUCCESS"):
            tree_id = line.split(":", 1)[1].strip()
            break
    if not tree_id:
        sys.exit("[ERR] Upload did not return SUCCESS: <tree_id>")

    os.makedirs(args.outdir, exist_ok=True)
    for fmt in [x.strip() for x in args.format.split(",") if x.strip()]:
        params = urllib.parse.urlencode({
            "tree": tree_id,
            "format": fmt,
            "displayMode": args.display_mode,
            "datasets_visible": "0,1,2,3,4,5,6,7,8,9",
            "ignore_branch_length": "1",
        }).encode("utf-8")
        req = urllib.request.Request("https://itol.embl.de/batch_downloader.cgi", data=params, method="POST")
        out_file = os.path.join(args.outdir, f"{args.tree_name}_itol.{fmt}")
        with urllib.request.urlopen(req, timeout=120) as resp, open(out_file, "wb") as wf:
            wf.write(resp.read())
        print(f"[iTOL] Exported -> {out_file}")


if __name__ == "__main__":
    main()
'''


def _q(s):
    """Sanitize tab-delimited token for iTOL."""
    return str(s).replace("\t", " ").replace("\n", " ").strip()


class ITOLBundleBuilder:
    """Builds standard iTOL v6 tree + annotation dataset files and packages a ready-to-upload zip."""

    def __init__(self, outdir, bundle_name, tree_path=None, tree_newick_str=None):
        self.outdir = os.path.abspath(outdir)
        self.bundle_name = bundle_name
        os.makedirs(self.outdir, exist_ok=True)
        self.files = []
        self.seq = 1
        self.tree_dst = os.path.join(self.outdir, "00_tree.tree")
        if tree_path and os.path.isfile(tree_path):
            shutil.copyfile(tree_path, self.tree_dst)
            self.files.append(self.tree_dst)
        elif tree_newick_str:
            with open(self.tree_dst, "w", encoding="utf-8") as f:
                f.write(tree_newick_str.strip() + "\n")
            self.files.append(self.tree_dst)

    def _next_path(self, suffix):
        p = os.path.join(self.outdir, f"{self.seq:02d}_{suffix}.txt")
        self.seq += 1
        self.files.append(p)
        return p

    def add_labels(self, id_to_label):
        """LABELS template: maps internal/leaf IDs to clean display names."""
        p = self._next_path("LABELS")
        with open(p, "w", encoding="utf-8") as f:
            f.write("LABELS\nSEPARATOR TAB\nDATA\n")
            for nid, lbl in id_to_label.items():
                f.write(f"{_q(nid)}\t{_q(lbl)}\n")
        return p

    def add_tree_colors(self, entries):
        """TREE_COLORS template.
        entries: iterable of tuples:
          - ('range', node_id, hex_color, clade_label)
          - ('branch', node_id, hex_color, 'normal', width_float)
          - ('clade', node_id, hex_color, 'normal', width_float)
          - ('label', node_id, hex_color, 'italic', size_factor)
        """
        p = self._next_path("TREE_COLORS")
        with open(p, "w", encoding="utf-8") as f:
            f.write("TREE_COLORS\nSEPARATOR TAB\nDATA\n")
            for row in entries:
                f.write("\t".join(_q(x) for x in row) + "\n")
        return p

    def add_colorstrip(self, dataset_label, color, node_to_color_label, strip_width=25, margin=5):
        """DATASET_COLORSTRIP: outer taxonomic ring."""
        p = self._next_path(f"COLORSTRIP_{dataset_label.replace(' ', '_')}")
        legend_map = {}
        for _nid, (col, cl_lbl) in node_to_color_label.items():
            if cl_lbl and cl_lbl not in legend_map:
                legend_map[cl_lbl] = col
        with open(p, "w", encoding="utf-8") as f:
            f.write("DATASET_COLORSTRIP\nSEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{_q(dataset_label)}\n")
            f.write(f"COLOR\t{color}\n")
            f.write(f"STRIP_WIDTH\t{strip_width}\n")
            f.write(f"MARGIN\t{margin}\n")
            f.write("SHOW_INTERNAL\t0\n")
            if legend_map:
                f.write(f"LEGEND_TITLE\t{_q(dataset_label)}\n")
                f.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(legend_map)) + "\n")
                f.write("LEGEND_COLORS\t" + "\t".join(legend_map.values()) + "\n")
                f.write("LEGEND_LABELS\t" + "\t".join(_q(k) for k in legend_map.keys()) + "\n")
            f.write("DATA\n")
            for nid, (col, cl_lbl) in node_to_color_label.items():
                f.write(f"{_q(nid)}\t{col}\t{_q(cl_lbl)}\n")
        return p

    def add_multibar(self, dataset_label, field_labels, field_colors, node_to_values, align_fields=0, width=160, margin=8):
        """DATASET_MULTIBAR: stacked or grouped outer bar chart."""
        p = self._next_path(f"MULTIBAR_{dataset_label.replace(' ', '_')}")
        with open(p, "w", encoding="utf-8") as f:
            f.write("DATASET_MULTIBAR\nSEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{_q(dataset_label)}\n")
            f.write(f"COLOR\t{field_colors[0] if field_colors else '#4669a4'}\n")
            f.write("FIELD_LABELS\t" + "\t".join(_q(x) for x in field_labels) + "\n")
            f.write("FIELD_COLORS\t" + "\t".join(field_colors) + "\n")
            f.write(f"LEGEND_TITLE\t{_q(dataset_label)}\n")
            f.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(field_labels)) + "\n")
            f.write("LEGEND_COLORS\t" + "\t".join(field_colors) + "\n")
            f.write("LEGEND_LABELS\t" + "\t".join(_q(x) for x in field_labels) + "\n")
            f.write(f"ALIGN_FIELDS\t{align_fields}\n")
            f.write(f"WIDTH\t{width}\n")
            f.write(f"MARGIN\t{margin}\n")
            f.write("DATA\n")
            for nid, vals in node_to_values.items():
                f.write(_q(nid) + "\t" + "\t".join(str(v) for v in vals) + "\n")
        return p

    def add_simplebar(self, dataset_label, color, node_to_value, width=120, margin=8):
        """DATASET_SIMPLEBAR: single value bar chart."""
        p = self._next_path(f"SIMPLEBAR_{dataset_label.replace(' ', '_')}")
        with open(p, "w", encoding="utf-8") as f:
            f.write("DATASET_SIMPLEBAR\nSEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{_q(dataset_label)}\n")
            f.write(f"COLOR\t{color}\n")
            f.write(f"WIDTH\t{width}\n")
            f.write(f"MARGIN\t{margin}\n")
            f.write("DATA\n")
            for nid, v in node_to_value.items():
                f.write(f"{_q(nid)}\t{v}\n")
        return p

    def add_heatmap(self, dataset_label, field_labels, node_to_row, color_min="#ffffff", color_max="#111111", strip_width=4, margin=8):
        """DATASET_HEATMAP: matrix track."""
        p = self._next_path(f"HEATMAP_{dataset_label.replace(' ', '_')}")
        with open(p, "w", encoding="utf-8") as f:
            f.write("DATASET_HEATMAP\nSEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{_q(dataset_label)}\n")
            f.write(f"COLOR\t{color_max}\n")
            f.write("FIELD_LABELS\t" + "\t".join(_q(x) for x in field_labels) + "\n")
            f.write(f"COLOR_MIN\t{color_min}\n")
            f.write(f"COLOR_MAX\t{color_max}\n")
            f.write(f"STRIP_WIDTH\t{strip_width}\n")
            f.write(f"MARGIN\t{margin}\n")
            f.write("SHOW_LABELS\t0\n")
            f.write("DATA\n")
            for nid, vals in node_to_row.items():
                f.write(_q(nid) + "\t" + "\t".join(str(v) for v in vals) + "\n")
        return p

    def add_piechart(self, dataset_label, field_labels, field_colors, node_to_radius_vals):
        """DATASET_PIECHART: internal or external node scaled pie charts (reproduces Fig S2-S5).
        node_to_radius_vals: {node_id: (position, radius, [val1, val2, ...])}
          position = -1 places pie directly on internal/leaf node; 0..1 places on branch; >1 places outside tree.
        """
        p = self._next_path(f"PIECHART_{dataset_label.replace(' ', '_')}")
        with open(p, "w", encoding="utf-8") as f:
            f.write("DATASET_PIECHART\nSEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{_q(dataset_label)}\n")
            f.write(f"COLOR\t{field_colors[0] if field_colors else '#3182bd'}\n")
            f.write("FIELD_LABELS\t" + "\t".join(_q(x) for x in field_labels) + "\n")
            f.write("FIELD_COLORS\t" + "\t".join(field_colors) + "\n")
            f.write(f"LEGEND_TITLE\t{_q(dataset_label)}\n")
            f.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(field_labels)) + "\n")
            f.write("LEGEND_COLORS\t" + "\t".join(field_colors) + "\n")
            f.write("LEGEND_LABELS\t" + "\t".join(_q(x) for x in field_labels) + "\n")
            f.write("DATA\n")
            for nid, (pos, rad, vals) in node_to_radius_vals.items():
                f.write(f"{_q(nid)}\t{pos}\t{rad:.2f}\t" + "\t".join(f"{v:.4g}" for v in vals) + "\n")
        return p

    def add_connections(self, dataset_label, connections, legend_map=None, curve_angle=0, center_curves=1):
        """DATASET_CONNECTION: donor -> recipient Bezier chord links inside circular/normal tree (Fig S1A).
        connections: list of (source_id, target_id, line_width, hex_color, style_str, label_str)
          style_str: 'normal' | 'dashed'
        """
        p = self._next_path(f"CONNECTION_{dataset_label.replace(' ', '_')}")
        with open(p, "w", encoding="utf-8") as f:
            f.write("DATASET_CONNECTION\nSEPARATOR TAB\n")
            f.write(f"DATASET_LABEL\t{_q(dataset_label)}\n")
            f.write("COLOR\t#3182bd\n")
            f.write("DRAW_ARROWS\t1\n")
            f.write("ARROW_SIZE\t14\n")
            f.write("LOOP_SIZE\t60\n")
            f.write("MAXIMUM_LINE_WIDTH\t12\n")
            f.write(f"CURVE_ANGLE\t{curve_angle}\n")
            f.write(f"CENTER_CURVES\t{center_curves}\n")
            f.write("ALIGN_TO_LABELS\t0\n")
            if legend_map:
                f.write(f"LEGEND_TITLE\t{_q(dataset_label)}\n")
                f.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(legend_map)) + "\n")
                f.write("LEGEND_COLORS\t" + "\t".join(legend_map.values()) + "\n")
                f.write("LEGEND_LABELS\t" + "\t".join(_q(k) for k in legend_map.keys()) + "\n")
            f.write("DATA\n")
            for src, dst, lw, col, st, lbl in connections:
                f.write(f"{_q(src)}\t{_q(dst)}\t{lw:.2f}\t{col}\t{st}\t{_q(lbl)}\n")
        return p

    def finalize(self):
        """Create <bundle_name>_itol_bundle.zip and push_to_itol.py helper."""
        zip_name = f"{self.bundle_name}_itol_bundle.zip"
        zip_path = os.path.join(self.outdir, zip_name)
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for fp in self.files:
                if os.path.isfile(fp):
                    zf.write(fp, arcname=os.path.basename(fp))
        push_py = os.path.join(self.outdir, "push_to_itol.py")
        script = PUSH_SCRIPT_TEMPLATE.replace("__BUNDLE_ZIP__", zip_name).replace("__BUNDLE_NAME__", self.bundle_name)
        with open(push_py, "w", encoding="utf-8") as f:
            f.write(script)
        os.chmod(push_py, 0o755)
        return zip_path, push_py
