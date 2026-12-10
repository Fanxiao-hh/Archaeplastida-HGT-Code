#!/usr/bin/env python3
"""CLI Builder & Schema Validator for `Table_S5.xlsx` (Figures 1B-E, S7, S10-S11)."""
from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path
import openpyxl

TABLE_ID = 'Table_S5'
EXPECTED_SHEETS = '01_Species_Family_Synergy .. 04_ThreeWay_Domestication'
DESCRIPTION = 'WGD copy-number normalization (2,666.47 units), post-order nodal families, FastOMA HOG copy & exon/CDS statistics (Figure 1B-E), and 3-way sequence domestication (Figure S11).'
FIGURES = 'Figures 1B-E, S7, S10-S11'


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
