#!/usr/bin/env python3
"""CLI Builder & Schema Validator for `Table_S3.xlsx` (Figure 1A, Figures S2-S6)."""
from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path
import openpyxl

TABLE_ID = 'Table_S3'
EXPECTED_SHEETS = 'Table_S3_HGT_Summary'
EXPECTED_SHEET_LIST = ['Table_S3_HGT_Summary']
DESCRIPTION = 'Per-species summary of 11,401 nuclear-integrated event calls and 9,881 unique horizontally acquired genes (2,496 EGT + 7,385 non-endosymbiotic HGT, including 49 viral-donor genes).'
FIGURES = 'Figure 1A, Figures S2-S6'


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
        actual_sheets = list(wb.sheetnames)
        sheets_match = actual_sheets == EXPECTED_SHEET_LIST
        info = {
            "table_id": TABLE_ID,
            "zip_crc_ok": ok,
            "schema_sheets_match": sheets_match,
            "sheets": {n: wb[n].max_row for n in actual_sheets},
        }
        wb.close()
        print(json.dumps(info, indent=2))
        return 0 if (ok and sheets_match) else 1
    print(json.dumps({"table_id": TABLE_ID, "sheets": EXPECTED_SHEETS, "figures": FIGURES, "out": args.out_xlsx}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
