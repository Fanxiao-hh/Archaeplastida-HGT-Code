#!/usr/bin/env python3
"""Master Builder for All 12 Sequentially Numbered Supplementary Tables (`Table_S1.xlsx` - `Table_S12.xlsx`)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ENGINE_DIR = Path(__file__).resolve().parents[1] / "engine"
if str(ENGINE_DIR) not in sys.path:
    sys.path.insert(0, str(ENGINE_DIR))

TABLE_REGISTRY = [('Table_S1', 'Table_S1_123_Genomes', '123 clean Archaeplastida genome assemblies with complete INSDC/portal accessions, repository URLs, phylum-specific odb10 BUSCO baselines, Contig_N50_bp, total proteins (4,180,479), and 1:1 single-copy CORE counts (43,420).', 'Figure 1A, Figure S1A'), ('Table_S2', '00_Benchmark_Datasets_Summary; 00b_All_Benchmark_Loci_Catalog; 01_Executive_5Step_Summary; 02_CORE_Spec_123Genomes; 03_M1M4_27Regimes_Pareto; 04_CrossLineage_11Cohorts; 06_10Factor_Param_Ablation; 07_Prefilter_35Grid_Audit; 08_Curated_34Families_Trace; 09_Reverse_Direction_24; 10_IQ_TREE_35_AU_Tests; 11_timeHGT_16Clade_Medians; 12_timeHGT_296_Dated_Loci; 13_Contamination_StressTest; 14_Decoy_38Regime_Matrix', 'Unified 15-sheet M1-M4 Dual-Scope benchmark validation suite: 17 empirical benchmark datasets (1,122 loci, Mucidula mucida Basidiomycota verified), 27 parameter regimes, 11 cross-lineage cohorts (350/439 = 79.7%), 16 dated clades (rho = 0.958) & 296 dated loci, 35 IQ-TREE AU tests, and Quercus suber 451-locus decoy decontamination.', 'Figures 2, S1B-G, S23'), ('Table_S3', 'Table_S3_HGT_Summary', 'Per-species summary of 11,401 nuclear-integrated event calls and 9,881 unique horizontally acquired genes (2,496 EGT + 7,385 non-endosymbiotic HGT, including 49 viral-donor genes).', 'Figure 1A, Figures S2-S6'), ('Table_S4', 'Table_S4_Node_Donor_Origins; 02_Major_Clade_Reconciliation', 'Dual-metric evolutionary node donor taxonomy and GO diversity reconciling Polarized_Inward_Ancestral_Events (sum = 9,881; Viridiplantae = 749) with Total_Clade_LCA_Assigned_HGT_Genes (Viridiplantae = 3,001).', 'Figures 2, 3, S2C, S4-S5, S8A'), ('Table_S5', '01_Species_Family_Synergy; 02_Node_Exclusive_Families; 03_PostWGD_Exon_Intron_Stats; 04_ThreeWay_Domestication; 05_SpeciesPaired_FigS11G_12Rows', 'WGDI WGD copy-number normalization (9,881 raw / 8,098 annotated -> 2,666.47 single-unit equivalents; 1,741.26 bacterial), nodal family diversity, post-WGD FastOMA HOG & exon/intron architecture (Figure 1B-E, n = 68 GFF3 species), and 3-way sequence domestication including 12 species-paired Figure S11G rows.', 'Figures 1B-E, S7, S10-S11'), ('Table_S6', 'Table_S6_Node_GO_Enrichment', 'Benjamini-Hochberg FDR-corrected hypergeometric GO enrichment across Archaeplastida evolutionary nodes.', 'Figures 3, S8'), ('Table_S7', 'Table_S7_Node_Functional_GO', '8 evolutionary milestones x 8 adaptive functional modules GO and acquired gene convergence matrix.', 'Figure 3'), ('Table_S8', 'Table_S8_CA_HGT_Genes', 'Complete catalog of 499 horizontally acquired Carbonic Anhydrase (56 alpha-, 252 beta-, 147 gamma-, 44 other-CA) loci across 123 genomes with Focal_Species_Scope1 (357) and Cohort_Clade_Scope2 (142) Dual-Scope M3 qualification metrics.', 'Figures 3, S9'), ('Table_S9', 'Table_S9_CA_Class_Summary', 'Complete 44-node + Total distribution of all 499 horizontally acquired alpha- (56), beta- (252), gamma- (147), and other-CA (44) loci across recipient clades (100.0%).', 'Figure 3'), ('Table_S10', 'Table_S10_Transcriptomes; 02_Excluded_NonCohort_SRA', 'Deduplicated catalog of 4,636 species-verified public SRA RNA-seq runs across the 73-species cohort (0 cross-species duplicate SRR IDs) plus 196 non-cohort runs archived separately (4,832 unique SRA runs total).', 'Figures 5A, S10C, S12'), ('Table_S11', 'Table_S11_Mutant_Primers', 'Verified genotyping and T-DNA left-border primers (LBb1.3 / LBa1) for Chlamydomonas reinhardtii CrAIH1 and Arabidopsis thaliana SALK/NASC knockout lines (33 primer records, TAIR10 coordinate-verified).', 'Figures 4, 5, S14-S24'), ('Table_S12', '01_Curated_Knockout_Loci; 02_IQTREE_AU_Topology_Tests', '14 functionally assayed Chlamydomonas and Arabidopsis knockout loci with verified TAIR10/NASC allele assignments and Bounded_Transfer_Interval_Ma, plus 35 constrained 10,000-replicate RELL IQ-TREE AU topology tests.', 'Figures 4, 5, S9, S14-S24')]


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
