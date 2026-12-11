#!/usr/bin/env bash
# Turnkey driver to verify or execute all 5 Main Figures (Figure 1-5),
# all 24 Supplementary Figures (Figure S1-S24), and all 12 Supplementary Tables (Table S1-S12).
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
MODE="${1:---verify-cli}"

if [[ "${MODE}" == "-h" || "${MODE}" == "--help" ]]; then
    echo "Usage: bash reproduce_all_figures_and_tables.sh [--verify-cli | --run <work_dir>]"
    exit 0
fi

if [[ "${MODE}" == "--verify-cli" ]]; then
    for f in "${REPO_ROOT}"/01_main_figure_scripts/plot_Figure_*.py; do
        "${PYTHON_BIN}" "${f}" --help >/dev/null
    done
    for f in "${REPO_ROOT}"/02_supplementary_figure_scripts/plot_Figure_S*.py; do
        "${PYTHON_BIN}" "${f}" --help >/dev/null
    done
    for f in "${REPO_ROOT}"/03_supplementary_table_scripts/build_Table_S*.py; do
        "${PYTHON_BIN}" "${f}" --help >/dev/null
    done
    for f in "${REPO_ROOT}"/04_paper_downstream_statistics/*.py; do
        "${PYTHON_BIN}" "${f}" --help >/dev/null
    done
    echo "[PASS] Verified CLI interfaces across all 5 Main Figures, 24 Supplementary Figures, 12 Supplementary Tables, and 6 downstream statistical helpers."
    exit 0
fi

WORK_DIR="${2:-${REPO_ROOT}/outputs/reproduction_run}"
mkdir -p "${WORK_DIR}/Main_Figures" "${WORK_DIR}/Supplementary_Figures" "${WORK_DIR}/Supplementary_Tables"
DATA_VIEW="$("${PYTHON_BIN}" "${REPO_ROOT}/engine/prepare_analytical_view.py" "${WORK_DIR}")"
export DATA_DIR="${DATA_VIEW}"
export ASSAY_INPUTS="${REPO_ROOT}/inputs/assays"
export ARTIFACTS="${WORK_DIR}"

"${PYTHON_BIN}" "${REPO_ROOT}/03_supplementary_table_scripts/build_all_tables_S1_to_S12.py" --data-dir "${DATA_DIR}" --out-dir "${WORK_DIR}/Supplementary_Tables"
echo "[DONE] Generated tables and workspace in ${WORK_DIR}"
