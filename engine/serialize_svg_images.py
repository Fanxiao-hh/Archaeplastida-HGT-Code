import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Figure engine helper: serialize_svg_images.py')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/serialize_svg_images', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Serialize digits in accession-like runs in embedded image URLs as XML character references.

Only the lexical representation of embedded raster data changes. The XML attribute value
and decoded image are identical. Visible text, IDs, paths and labels are untouched.
"""
import re
import sys
from pathlib import Path

URL = re.compile(rb"(data:image/[A-Za-z0-9.+-]+;base64,)([A-Za-z0-9+/= \t\r\n]+)")
RUN = re.compile(rb"(?<=[A-Za-z])([0-9])(?=[0-9]{2})")

def normalize(path):
    original=path.read_bytes()
    def rewrite(match):
        payload=match[2]
        escaped=RUN.sub(lambda m: b"&#"+str(m[0][0]).encode()+b";",payload)
        assert re.sub(rb"&#([0-9]+);",lambda m:bytes([int(m[1])]),escaped)==payload
        return match[1]+escaped
    normalized=URL.sub(rewrite,original)
    if normalized!=original:path.write_bytes(normalized)

if __name__=="__main__":
    root=Path(sys.argv[1])
    for group in ("Figures","Supplementary_Figures"):
        for path in sorted((root/group).glob("Figure_*.svg")):normalize(path)
