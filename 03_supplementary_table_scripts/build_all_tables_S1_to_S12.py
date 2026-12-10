#!/usr/bin/env python3
"""Master Builder for All 12 Sequentially Numbered Supplementary Tables (`Table_S1.xlsx` – `Table_S12.xlsx`)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ENGINE_DIR = Path(__file__).resolve().parents[1] / "engine"
if str(ENGINE_DIR) not in sys.path:
    sys.path.insert(0, str(ENGINE_DIR))

TABLE_REGISTRY = [('Table_S1', 'Table_S1_123_Genomes', '123 clean Archaeplastida genome assemblies, taxonomy, Assembly_Accession, Contig_N50_bp, total proteins (4,180,479), and single-copy BUSCO CORE counts (43,420).', 'Figure 1A'), ('Table_S2', '00_Benchmark_Datasets_Summary; 00b_All_Benchmark_Loci_Catalog; 01..16', '17 empirical benchmark datasets and consolidated 1,122-locus validation catalog.', 'Figure S1B-G'), ('Table_S3', 'Table_S3_HGT_Summary', 'Per-species summary of 11,401 nuclear-integrated candidates and 9,881 horizontally acquired genes (2,496 EGT + 7,385 non-endosymbiotic HGT).', 'Figure 1A, Figures S2-S6'), ('Table_S4', 'Table_S4_Node_Donor_Origins', 'Evolutionary clade donor taxonomic breakdown and GO diversity across recipient nodes.', 'Figures 2, 3, S2C, S4-S5'), ('Table_S5', '01_Species_Family_Synergy .. 04_ThreeWay_Domestication', 'WGD copy-number normalization (2,666.47 units), post-order nodal families, FastOMA HOG copy & exon/CDS statistics (Figure 1B-E), and 3-way sequence domestication (Figure S11).', 'Figures 1B-E, S7, S10-S11'), ('Table_S6', 'Table_S6_Node_GO_Enrichment', 'Benjamini-Hochberg FDR-corrected hypergeometric GO enrichment across Archaeplastida evolutionary nodes.', 'Figures 3, S8'), ('Table_S7', 'Table_S7_Node_Functional_GO', '8 evolutionary milestones x 8 adaptive functional modules GO and acquired gene convergence matrix.', 'Figure 3'), ('Table_S8', 'Table_S8_CA_HGT_Genes', 'Catalog of 499 horizontally acquired Carbonic Anhydrase (alpha-, beta-, gamma-CA) loci across 123 genomes.', 'Figures 3, S9'), ('Table_S9', 'Table_S9_CA_Class_Summary', 'Distribution of alpha-, beta-, and gamma-CA classes across major recipient clades.', 'Figure 3'), ('Table_S10', 'Table_S10_Transcriptomes', 'Catalog of 4,872 quality-filtered public SRA RNA-seq runs across Archaeplastida (4,677 RSEM runs across 73 clean cohort species).', 'Figures 5A, S10C, S12'), ('Table_S11', 'Table_S11_Mutant_Primers', 'Genotyping and RT-qPCR primers for Chlamydomonas reinhardtii and Arabidopsis thaliana knockout lines.', 'Figures 4, 5, S14-S24'), ('Table_S12', '01_Curated_Knockout_Loci; 02_IQTREE_AU_Topology_Tests', 'Curated functional validation knockout loci with Bounded_Transfer_Interval_Ma and 35 constrained 10,000-replicate RELL AU topology tests.', 'Figures 4, 5, S9, S14-S24')]


def main() -> int:
    p = argparse.ArgumentParser(description="Build all 12 sequentially numbered Supplementary Tables (Table_S1.xlsx - Table_S12.xlsx).")
    p.add_argument("--data-dir", type=str, default=None, help="Prepared 123-genome cohort directory")
    p.add_argument("--out-dir", type=str, default="outputs/Supplementary_Tables", help="Output directory")
    p.add_argument("--list-tables", action="store_true", help="List all 12 table schemas as JSON")
    args = p.parse_args()
    if args.list_tables or not args.data_dir:
        print(json.dumps([{"table": t, "sheets": s, "description": d, "figures": f} for t, s, d, f in TABLE_REGISTRY], indent=2))
        return 0
    import build_tables_S1_to_S11_and_fact_dict as engine_tbl
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    engine_tbl.build_all_tables(Path(args.data_dir).resolve(), out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
