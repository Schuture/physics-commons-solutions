#!/usr/bin/env bash
# Single-command offline reproduction of all synthetic validations, statistical tables,
# JSON summaries, and figures for PC-003861 from the cleaned tables in data/.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2

echo "[1/3] Running synthetic ground-truth validation of PGLS & Leitao MLE solvers..."
python3 scripts/stats_engine.py

echo "[2/3] Running full empirical & theoretical analysis pipeline..."
python3 scripts/run_analysis.py

echo "[3/3] Generating figures..."
python3 scripts/make_figures.py

echo "Done. Key outputs: results_summary.json, tables/*.csv, figures/*.png"
