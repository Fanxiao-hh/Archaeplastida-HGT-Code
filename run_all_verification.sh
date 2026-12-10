#!/usr/bin/env bash
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"

echo "[1/3] Checking Bash syntax (bash -n) across all .sh scripts..."
while IFS= read -r -d '' sh_file; do
    bash -n "${sh_file}"
done < <(find "${REPO_ROOT}" -type f -name "*.sh" -print0)
echo "      PASS: All .sh scripts passed bash -n."

echo "[2/3] Running automated AST, py_compile, --help CLI, Crosswalk & Hygiene test suite..."
"${PYTHON_BIN}" "${REPO_ROOT}/tests/verify_code_suite.py"

echo "[3/3] All verification checks passed (100%)."
