#!/usr/bin/env python3
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Plot Main Figure 2 (Panels A-D): Nodal metabolic pathway dissemination across 124 KEGG pathways and compartmentalized riboflavin biosynthesis (map00740).')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/Main_Figures/Figure_2.svg', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)
"""Figure 3 entry point shared by the offline replay and direct SVG export."""
from render_figure3_faithful import main

if __name__ == "__main__":
    main()
