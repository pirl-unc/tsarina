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
TY_EXTRA_ARGS=()
while IFS= read -r editable_root; do
    if [ -n "${editable_root}" ]; then
        TY_EXTRA_ARGS+=(--extra-search-path "${editable_root}")
    fi
done < <("${PYTHON_EXE}" - <<'PY'
import importlib.metadata as m
import json
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import url2pathname

cwd = Path.cwd().resolve()
seen = set()
for dist in m.distributions():
    raw = dist.read_text("direct_url.json")
    if not raw:
        continue
    try:
        info = json.loads(raw)
    except ValueError:
        continue
    if not (info.get("dir_info") or {}).get("editable"):
        continue
    url = info.get("url", "")
    if not url.startswith("file://"):
        continue
    root = Path(url2pathname(urlparse(url).path)).resolve()
    if root == cwd or not root.is_dir():
        continue
    candidates = [root / "src", root] if (root / "src").is_dir() else [root]
    for path in candidates:
        key = str(path)
        if key not in seen:
            seen.add(key)
            print(key)
PY
)
"${TY}" check --error-on-warning --python "${PYTHON_EXE}" ${TY_EXTRA_ARGS[@]+"${TY_EXTRA_ARGS[@]}"} tsarina

echo "All checks passed!"
