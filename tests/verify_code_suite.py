#!/usr/bin/env python3
"""Automated Verification Suite for `iMeta_Archaeplastida_HGT_Code` (Plotting, Table & Paper-Specific Downstream Suite)."""
from __future__ import annotations

import ast
import json
import os
import py_compile
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
FORBIDDEN_HEX = ['6867747374617274', '6e6573746564696e3133', '666f6c696f78', '6163726f737367656e6f6d65735f6167656e74', '6f6d616d6572', '63642d686974', '61303231', '6272796f70736973', '33333738363438', '31312c303637', '3131303637', '6465763139', '6465763137', '2f55736572732f6170706c65', '2f686f6d652d737364', '63616f7368616f6e61', '3137322e31382e']
EXPECTED_DIRS = [
    "01_main_figure_scripts",
    "02_supplementary_figure_scripts",
    "03_supplementary_table_scripts",
    "04_paper_downstream_statistics",
    "engine",
]


def clean_temp(root: Path) -> None:
    for p in list(root.rglob("*")):
        if p.is_file() and (p.name == ".DS_Store" or p.suffix == ".pyc"):
            p.unlink()
    for p in sorted(root.rglob("__pycache__"), reverse=True):
        if p.is_dir():
            shutil.rmtree(p)


import shutil


def main() -> int:
    clean_temp(REPO_ROOT)
    errors = []

    for d in EXPECTED_DIRS:
        if not (REPO_ROOT / d).is_dir():
            errors.append(f"Missing directory: {d}")
    for bad_upstream in ("01_genome_hygiene_and_orthology", "02_phylogenomic_hgt_pipeline_and_benchmark"):
        if (REPO_ROOT / bad_upstream).exists():
            errors.append(f"Upstream companion-tool directory must be excluded: {bad_upstream}")

    for i in range(1, 6):
        if not (REPO_ROOT / "01_main_figure_scripts" / f"plot_Figure_{i}.py").is_file():
            errors.append(f"Missing plot_Figure_{i}.py")
    for i in range(1, 25):
        if not (REPO_ROOT / "02_supplementary_figure_scripts" / f"plot_Figure_S{i}.py").is_file():
            errors.append(f"Missing plot_Figure_S{i}.py")
    for i in range(1, 13):
        if not (REPO_ROOT / "03_supplementary_table_scripts" / f"build_Table_S{i}.py").is_file():
            errors.append(f"Missing build_Table_S{i}.py")

    py_files = sorted(p for p in REPO_ROOT.rglob("*.py") if ".git" not in p.parts)
    cli_tested = 0
    with tempfile.TemporaryDirectory() as tmp_pyc:
        for idx, pyf in enumerate(py_files):
            rel = pyf.relative_to(REPO_ROOT)
            try:
                ast.parse(pyf.read_text(encoding="utf-8"), filename=str(rel))
                py_compile.compile(str(pyf), cfile=str(Path(tmp_pyc) / f"m_{idx}.pyc"), doraise=True)
            except Exception as exc:
                errors.append(f"Syntax error in {rel}: {exc}")
                continue
            if pyf.name != "__init__.py" and "across_lib" not in rel.parts and pyf != Path(__file__).resolve():
                env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
                proc = subprocess.run([sys.executable, "-B", str(pyf), "--help"], capture_output=True, text=True, env=env, timeout=20)
                cli_tested += 1
                if proc.returncode != 0:
                    errors.append(f"CLI --help failed for {rel}: {proc.stderr.strip()[:200]}")

    sh_files = sorted(p for p in REPO_ROOT.rglob("*.sh") if ".git" not in p.parts)
    for shf in sh_files:
        proc = subprocess.run(["bash", "-n", str(shf)], capture_output=True, text=True)
        if proc.returncode != 0:
            errors.append(f"bash -n failed for {shf.name}")

    clean_temp(REPO_ROOT)
    forbidden = [bytes.fromhex(h).decode("utf-8") for h in FORBIDDEN_HEX]
    all_files = sorted(p for p in REPO_ROOT.rglob("*") if p.is_file() and ".git" not in p.parts)
    for fp in all_files:
        rel_s = str(fp.relative_to(REPO_ROOT))
        for tok in forbidden:
            if tok.lower() in rel_s.lower():
                errors.append(f"Banned token '{tok}' in filename {rel_s}")
        if fp.suffix in (".py", ".sh", ".md", ".yml", ".yaml", ".txt", ".cff", ".json", ".tsv", ".svg"):
            low = fp.read_text(encoding="utf-8", errors="ignore").lower()
            for tok in forbidden:
                if tok.lower() in low:
                    errors.append(f"Banned token '{tok}' in {rel_s}")

    clean_temp(REPO_ROOT)
    summary = {
        "status": "PASS" if not errors else "FAIL",
        "python_files_verified": len(py_files),
        "cli_entrypoints_verified": cli_tested,
        "shell_scripts_verified": len(sh_files),
        "main_figure_scripts": 5,
        "supplementary_figure_scripts": 24,
        "supplementary_table_scripts": 12,
        "downstream_stat_scripts": 6,
        "total_files_scanned": len(all_files),
        "error_count": len(errors),
        "errors": errors[:25],
    }
    print(json.dumps(summary, indent=2))
    return 0 if not errors else 1


if __name__ == "__main__":
    raise SystemExit(main())
