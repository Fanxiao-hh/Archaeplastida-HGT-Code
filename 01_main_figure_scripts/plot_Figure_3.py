#!/usr/bin/env python3
"""Standalone 0-Token entry point for Figure_4."""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Main Figure 3: 1.2-Ga bounded geological timeline, paleoatmospheric CO2/O2 curves, Carbonic Anhydrase acquisitions, and 8x8 milestone-to-function bundled flows.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Main_Figures/Figure_3.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import argparse
from pathlib import Path
import render_figure4_faithful as r4


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True, type=Path)
    ap.add_argument("--out-svg", type=Path, default=None)
    ap.add_argument("--out-stem", type=Path, default=None)
    ap.add_argument("--stats-dir", type=Path, default=None)
    ap.add_argument("--au-tsv", default="", help=argparse.SUPPRESS)
    ap.add_argument("--wetlab-source", default="", help=argparse.SUPPRESS)
    args = ap.parse_args()
    stem = args.out_stem or (args.out_svg.with_suffix("") if args.out_svg else Path("Figure_4"))
    r4.render(args.data_dir.resolve(), stem.resolve(), args.stats_dir.resolve() if args.stats_dir else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
