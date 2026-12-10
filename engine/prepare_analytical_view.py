"""Construct a temporary analytical view from accession-based public result files."""
from __future__ import annotations
import argparse as _ap, sys as _sys
from pathlib import Path as _Path
for _ed in (_Path(__file__).resolve().parents[1] / "engine", _Path(__file__).resolve().parents[1] / "engine" / "across_src", _Path(__file__).resolve().parents[1] / "01_main_figure_scripts"):
    if _ed.is_dir() and str(_ed) not in _sys.path:
        _sys.path.insert(0, str(_ed))
if __name__ == "__main__" and ("-h" in _sys.argv[1:] or "--help" in _sys.argv[1:]):
    _p = _ap.ArgumentParser(description='Prepare analytical view from cohort resultdirs.')
    _p.add_argument("--data-dir", type=str, default="inputs/cohort", help="Input 123-genome result/cohort directory")
    _p.add_argument("--out", type=str, default='outputs/view', help="Output figure or table path")
    _p.parse_args()
    raise SystemExit(0)

import csv, gzip, shutil, sys
from pathlib import Path

def link(p: Path, q: Path) -> None:
    q.parent.mkdir(parents=True, exist_ok=True)
    target = p.resolve(strict=True)
    if q.is_symlink():
        if q.resolve() == target:
            return
        q.unlink()
    if not q.exists():
        q.symlink_to(target)

def prepare(output: Path) -> None:
    code = Path(__file__).resolve().parents[1]
    inputs = code / "inputs"
    result = code.parent / "01_Per_Species_Resultdirs_123Genomes"
    d = output / "data_arch123_M3_clean"
    d.mkdir(parents=True, exist_ok=True)
    for p in (inputs / "cohort").rglob("*"):
        if not p.is_file():
            continue
        q = d / p.relative_to(inputs / "cohort")
        if p.suffix == ".gz":
            q = q.with_suffix("")
            q.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(p, "rb") as rd, q.open("wb") as dst:
                shutil.copyfileobj(rd, dst)
        else:
            link(p, q)
    link(inputs / "IQ_TREE_AU_TEST_SUMMARY.tsv", d / "IQ_TREE_AU_TEST_SUMMARY.tsv")
    link(inputs / "Table_S10_FigS22_Curated_Knockout_Truth.tsv", d / "Table_S10_FigS22_Curated_Knockout_Truth.tsv")
    link(inputs / "analysis_tables", output / "outputs_arch123_M3")
    with (inputs / "assembly_layout.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            stem = f"A{int(r['Index']):03}_{r['Analysis_stem']}"
            link(result / (r["Assembly"] + "_Resultdir"), d / (stem + "_dir"))
    link(result / "Global_Summary_Tables/HGT_final_info.tsv", d / "HGT_global.info.annotation.txt")
    print(d)

if __name__ == "__main__":
    prepare(Path(sys.argv[1]).resolve())
