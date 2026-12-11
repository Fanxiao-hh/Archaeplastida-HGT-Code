# Horizontal Gene Transfer Drives Evolutionary Innovation in Algae and Plants - Figure Plotting, Table Generation & Downstream Statistical Scripts (`v1.0.0`)

This repository provides the publication figure plotting scripts (`Figure 1`–`Figure 5` and `Figure S1`–`Figure S24`), supplementary table generation scripts (`Table S1`–`Table S12`), and study-specific downstream statistical/omics helpers accompanying our *iMeta* study:

> **Horizontal Gene Transfer Drives Evolutionary Innovation in Algae and Plants** (*iMeta*, 2026)

---

## 1. Repository Layout

```text
Archaeplastida-HGT-Code/
├── README.md                                   # Repository guide & 1-to-1 Figure/Table Crosswalk
├── LICENSE                                     # MIT License
├── CITATION.cff                                # Citation metadata
├── environment.yml                             # Conda environment (Python 3.12 + Inkscape + plotting/stats libs)
├── requirements.txt                            # Python dependencies
├── reproduce_all_figures_and_tables.sh         # Turnkey figure & table CLI driver
├── run_all_verification.sh                     # Automated syntax, --help CLI & hygiene test runner
├── 01_main_figure_scripts/                     # All 5 Main Figures (Figures 1–5)
│   ├── plot_Figure_1.py                        # Figure 1A–E (123-genome landscape, WGD zeta..alpha, FastOMA HOG copy & exon stats)
│   ├── plot_Figure_2.py                        # Figure 2A–D (128 protein-mapped / 124 catalytic-EC KEGG pathways & map00740 riboflavin biosynthesis)
│   ├── plot_Figure_3.py                        # Figure 3 (1.2-Ga timeline, paleo-CO2/O2, CA & 8x8 milestone-to-function flow)
│   ├── plot_Figure_4.py                        # Figure 4A–L (AIH 177/29-tip ML phylogeny, HGT evidence, polyamine pathway & 7-regime abiotic stress)
│   └── plot_Figure_5.py                        # Figure 5A–I (Evolutionary-node expression boxplot R^2=0.153, knockouts & DIA proteomics)
├── 02_supplementary_figure_scripts/            # All 24 sequentially numbered Supplementary Figures (Figures S1–S24)
│   └── plot_Figure_S1.py .. plot_Figure_S24.py
├── 03_supplementary_table_scripts/             # All 12 sequentially numbered Supplementary Tables (Tables S1–S12)
│   ├── build_all_tables_S1_to_S12.py
│   └── build_Table_S1.py .. build_Table_S12.py
├── 04_paper_downstream_statistics/             # Study-specific downstream statistical & omics helpers
│   ├── s01_wgdi_wgd_discounting_and_exon_stats.py
│   ├── s02_kegg_riboflavin_and_goatools_flow.py
│   ├── s03_rnaseq_4872_rsem_and_go_specificity.py
│   ├── s04_kaks_yn_and_node_boxplot_regression.py
│   ├── s05_flanking_100kb_te_and_viral_regressions.py
│   └── s06_cv_stress_anova_and_diann_proteomics.py
├── engine/                                     # Vector SVG/PDF/PNG/TIF composition & phylogenomic plotting library (Arial Narrow)
└── tests/
    └── verify_code_suite.py                    # Automated AST/bytecode, CLI --help & repository hygiene test suite
```

---

## 2. Quickstart

```bash
conda env create -f environment.yml
conda activate archaeplastida-hgt-figures

# Verify all figure, table, and statistical scripts
bash run_all_verification.sh
bash reproduce_all_figures_and_tables.sh --verify-cli
```

---

## 3. 1-to-1 Figure & Table Script Crosswalk

| Script(s) | Manuscript Target | Core Content |
|---|---|---|
| `01_main_figure_scripts/plot_Figure_1.py` + `04_.../s01_wgdi_wgd_discounting_and_exon_stats.py` | **Figure 1A–E** | 123-genome HGT/OG matrix (`9,881` genes, `2,055` OGs, Contig N50), WGD discounting (`2,666.47` units; `ζ, ε, τ, γ, β, α`), FastOMA HOG copy classes (`C`), intron prevalence (`D`), and coding exons per gene (`E`) |
| `01_main_figure_scripts/plot_Figure_2.py` + `04_.../s02_kegg_riboflavin_and_goatools_flow.py` | **Figure 2A–D** | `124` HGT-positive KEGG pathways and compartmentalized riboflavin biosynthesis (`map00740`, `7/17` catalytic ECs) |
| `01_main_figure_scripts/plot_Figure_3.py` + `04_.../s02_kegg_riboflavin_and_goatools_flow.py` | **Figure 3** | `1.2-Ga` timeline, paleoatmospheric $\mathrm{CO_2/O_2}$, `499` Carbonic Anhydrase loci, and `8 × 8` milestone-to-function bundled flows |
| `01_main_figure_scripts/plot_Figure_4.py` + `04_.../s06_cv_stress_anova_and_diann_proteomics.py` | **Figure 4A–L** | Multi-kingdom *AIH* (`PF04371`) ML phylogeny (`177`-tip overview + `29`-tip rooted phylogram + multi-pillar HGT evidence), intact `7/30/60 d` phenotypes, biogenic polyamines, enlarged `14`-gene `FPKM` grid, and `14 d`/`60 d` 7-regime abiotic stress validation |
| `01_main_figure_scripts/plot_Figure_5.py` + `04_.../s04_kaks_yn_and_node_boxplot_regression.py` + `s06_...` | **Figure 5A–I** | Evolutionary-node transcript abundance boxplot regression (`33` time nodes, `R² = 0.153, P = 0.025`), `37–68 Ma` knockouts, and 6-pathway DIA proteomics |
| `02_supplementary_figure_scripts/plot_Figure_S1.py` .. `plot_Figure_S24.py` | **Figures S1–S24** | Complete 1-to-1 vector plotting scripts for all 24 sequentially numbered Supplementary Figures |
| `03_supplementary_table_scripts/build_Table_S1.py` .. `build_Table_S12.py` | **Tables S1–S12** | Complete 1-to-1 `.xlsx` builders for all 12 sequentially numbered Supplementary Tables |
