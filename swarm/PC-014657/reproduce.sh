#!/usr/bin/env bash
# Reproduce all quantitative tables, analytical verifications, Monte Carlo bounds,
# and figures for PC-014657 from the curated CSV tables in submission/PC-014657/data/.
#
# To also re-stream all raw CMIP6 monthly gridded fields from Google Cloud Storage
# (gs://cmip6) and rebuild the intermediate CSVs (~36 min, network I/O bound):
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#   <path> submission/PC-014657/extract_cmip6_gcs.py full
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
PY="${PYTHON_BIN:-<path>}"
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "[1/4] Running Pillar 1 Berkson analytical + nonlinear EBM Monte Carlo verification..."
"$PY" "$DIR/berkson_analysis.py"

echo "[2/4] Running Pillar 3 condensate-budget analytical/1D-ODE/MC model..."
"$PY" "$DIR/condensate_budget_theory.py"

echo "[3/4] Running Master Pillar 1 & 2 multi-model statistical, genealogy & mediation analysis..."
"$PY" "$DIR/analyze_coupling.py"

echo "[4/4] Generating publication figures..."
"$PY" "$DIR/make_figures.py"

echo "ALL PC-014657 ANALYSES AND FIGURES REPRODUCED SUCCESSFULLY."
