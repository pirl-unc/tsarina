#!/usr/bin/env bash

set -euo pipefail

if [ -z "${PYTHON:-}" ]; then
    if command -v python >/dev/null 2>&1; then
        PYTHON="python"
    else
        PYTHON="python3"
    fi
fi
PYTHON_EXE="$("${PYTHON}" -c 'import sys; print(sys.executable)')"
BIN_DIR="$(dirname "${PYTHON_EXE}")"
RUFF="${BIN_DIR}/ruff"
if [ ! -x "${RUFF}" ]; then
    RUFF="ruff"
fi
TY="${BIN_DIR}/ty"
if [ ! -x "${TY}" ]; then
    TY="ty"
fi

SOURCES="tsarina tests scripts/develop.py scripts/analyze_vaccine_tradeoffs.py scripts/fetch_docs_data.py scripts/regenerate_gene_ms_safety_evidence.py examples/cta_vaccine_demo.py"

echo "Running ruff check..."
"${RUFF}" check $SOURCES

echo "Running ruff format check..."
"${RUFF}" format --check $SOURCES

echo "Running ty check..."
"${TY}" check --error-on-warning --python "${PYTHON_EXE}" tsarina

echo "All checks passed!"
