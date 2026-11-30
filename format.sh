#!/usr/bin/env bash

set -e

SOURCES="tsarina tests scripts/develop.py scripts/analyze_vaccine_tradeoffs.py scripts/fetch_docs_data.py scripts/regenerate_gene_ms_safety_evidence.py examples/cta_vaccine_demo.py"

echo "Running ruff format..."
ruff format $SOURCES

echo "Formatting complete!"
