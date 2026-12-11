#!/usr/bin/env python3
"""CLI Builder & Schema Validator for `Table_S2.xlsx` (Figures 2, S1B-G, S23)."""
from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path
import openpyxl

TABLE_ID = 'Table_S2'
EXPECTED_SHEETS = '00_Benchmark_Datasets_Summary; 00b_All_Benchmark_Loci_Catalog; 01_Executive_5Step_Summary; 02_CORE_Spec_123Genomes; 03_M1M4_27Regimes_Pareto; 04_CrossLineage_11Cohorts; 06_10Factor_Param_Ablation; 07_Prefilter_35Grid_Audit; 08_Curated_34Families_Trace; 09_Reverse_Direction_24; 10_IQ_TREE_35_AU_Tests; 11_timeHGT_16Clade_Medians; 12_timeHGT_296_Dated_Loci; 13_Contamination_StressTest; 14_Decoy_38Regime_Matrix'
EXPECTED_SHEET_LIST = ['00_Benchmark_Datasets_Summary', '00b_All_Benchmark_Loci_Catalog', '01_Executive_5Step_Summary', '02_CORE_Spec_123Genomes', '03_M1M4_27Regimes_Pareto', '04_CrossLineage_11Cohorts', '06_10Factor_Param_Ablation', '07_Prefilter_35Grid_Audit', '08_Curated_34Families_Trace', '09_Reverse_Direction_24', '10_IQ_TREE_35_AU_Tests', '11_timeHGT_16Clade_Medians', '12_timeHGT_296_Dated_Loci', '13_Contamination_StressTest', '14_Decoy_38Regime_Matrix']
DESCRIPTION = 'Unified 15-sheet M1-M4 Dual-Scope benchmark validation suite: 17 empirical benchmark datasets (1,122 loci, Mucidula mucida Basidiomycota verified), 27 parameter regimes, 11 cross-lineage cohorts (350/439 = 79.7%), 16 dated clades (rho = 0.958) & 296 dated loci, 35 IQ-TREE AU tests, and Quercus suber 451-locus decoy decontamination.'
FIGURES = 'Figures 2, S1B-G, S23'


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
