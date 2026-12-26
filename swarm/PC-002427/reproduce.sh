#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
python3 "$DIR/code/explore_and_audit.py"
python3 "$DIR/code/run_full_analysis.py"
python3 "$DIR/code/deep_followup.py"
python3 "$DIR/code/final_checks.py"
python3 "$DIR/code/planted_truth_and_figs.py"
python3 "$DIR/code/check_facility_offset_and_q.py"
