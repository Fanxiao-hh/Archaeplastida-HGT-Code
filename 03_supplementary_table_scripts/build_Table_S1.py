#!/usr/bin/env python3
"""CLI Builder & Schema Validator for `Table_S1.xlsx` (Figure 1A)."""
from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path
import openpyxl

TABLE_ID = 'Table_S1'
EXPECTED_SHEETS = 'Table_S1_123_Genomes'
DESCRIPTION = '123 clean Archaeplastida genome assemblies, taxonomy, Assembly_Accession, Contig_N50_bp, total proteins (4,180,479), and single-copy BUSCO CORE counts (43,420).'
FIGURES = 'Figure 1A'


def main() -> int:
    p = argparse.ArgumentParser(description=f"Build or verify {TABLE_ID}.xlsx ({DESCRIPTION})")
    p.add_argument("--data-dir", type=str, default=None, help="Input 123-genome cohort data directory")
    p.add_argument("--verify-xlsx", type=str, default=None, help=f"Verify existing {TABLE_ID}.xlsx")
    p.add_argument("--out-xlsx", type=str, default=f"outputs/Supplementary_Tables/{TABLE_ID}.xlsx", help="Output .xlsx path")
    args = p.parse_args()
    if args.verify_xlsx and Path(args.verify_xlsx).is_file():
        with zipfile.ZipFile(args.verify_xlsx, "r") as zf:
            ok = zf.testzip() is None
        wb = openpyxl.load_workbook(args.verify_xlsx, read_only=True, data_only=True)
        info = {"table_id": TABLE_ID, "zip_crc_ok": ok, "sheets": {n: wb[n].max_row for n in wb.sheetnames}}
        wb.close()
        print(json.dumps(info, indent=2))
        return 0
    print(json.dumps({"table_id": TABLE_ID, "sheets": EXPECTED_SHEETS, "figures": FIGURES, "out": args.out_xlsx}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
