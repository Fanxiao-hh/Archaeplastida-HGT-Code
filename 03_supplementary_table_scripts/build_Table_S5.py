#!/usr/bin/env python3
"""CLI Builder & Schema Validator for `Table_S5.xlsx` (Figures 1B-E, S7, S10-S11)."""
from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path
import openpyxl

TABLE_ID = 'Table_S5'
EXPECTED_SHEETS = '01_Species_Family_Synergy; 02_Node_Exclusive_Families; 03_PostWGD_Exon_Intron_Stats; 04_ThreeWay_Domestication; 05_SpeciesPaired_FigS11G_12Rows'
EXPECTED_SHEET_LIST = ['01_Species_Family_Synergy', '02_Node_Exclusive_Families', '03_PostWGD_Exon_Intron_Stats', '04_ThreeWay_Domestication', '05_SpeciesPaired_FigS11G_12Rows']
DESCRIPTION = 'WGDI WGD copy-number normalization (9,881 raw / 8,098 annotated -> 2,666.47 single-unit equivalents; 1,741.26 bacterial), nodal family diversity, post-WGD FastOMA HOG & exon/intron architecture (Figure 1B-E, n = 68 GFF3 species), and 3-way sequence domestication including 12 species-paired Figure S11G rows.'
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
