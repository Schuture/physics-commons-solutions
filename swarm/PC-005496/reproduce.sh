#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
python3 -u "$DIR/rheology_analysis.py"
python3 -u "$DIR/lubrication_solver.py"
python3 -u "$DIR/stokes_2d_viscoelastic.py"
python3 -u "$DIR/run_smooth_experiments.py"
python3 -u "$DIR/run_abrupt_experiments.py"
python3 -u "$DIR/run_unified_criterion.py"
python3 -u "$DIR/rescore_clean.py"
python3 -u "$DIR/run_revision_diagnostics.py"
python3 -u "$DIR/make_figures.py"
