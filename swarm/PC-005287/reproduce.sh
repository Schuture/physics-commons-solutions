#!/usr/bin/env bash
# Reproduce all quantitative tables, JSON summary, and figures for PC-005287.
# Default mode (<20s, 1 core): compiles epm_tissue.c, runs exact unit/conservation tests,
# runs independent pure-NumPy cross-check on L=16, verifies analytical theory checks,
# runs final_analysis.py on included data/, and regenerates all 5 PNG figures.
# Pass --all to also re-run a quick spot-check suite from scratch (into ./.tmp/repro_5287_raw/).
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

echo "[1/5] Compiling epm_tissue.c"
gcc -O3 -std=c11 -Wall -Wextra -Wno-unused-result epm_tissue.c -o epm_tissue -lm

echo "[2/5] Running exact discrete projector & energy-conservation self-tests (--test)"
./epm_tissue --test

echo "[3/5] Running independent pure-NumPy cross-check (L=16, zero shared C code)"
python3 verify_independent.py ./epm_tissue

echo "[4/5] Running zero-parameter theory checks & full data analysis"
python3 theory_checks.py
python3 final_analysis.py "$HERE/data/data_summary.json" > "$HERE/data/analysis_report.txt"
tail -n 25 "$HERE/data/analysis_report.txt"

echo "[5/5] Regenerating figures"
python3 make_figures.py "$HERE/data" "$HERE/figs"

if [[ "${1:-}" == "--all" ]]; then
  echo "[bonus] Running live spot-check simulations (L=64, k=1e-2, gd=1e-2)"
  for mod in bal_dipole bal_ext ind_gauss_fb; do
    ./epm_tissue --model "$mod" --L 64 --gammadot 1e-2 --k 1e-2 --dt 0.1 --t_eq 300 --t_meas 600 --seed 1
  done
  ./epm_tissue --scalar --model mf_levy --L 64 --gammadot 1e-2 --k 1e-2 --dt 0.1 --t_eq 300 --t_meas 600 --seed 1
  ./epm_tissue --model bal_ext --L 64 --gammadot 1e-2 --k 1e-2 --dt 0.1 --t_eq 300 --t_meas 1000 --seed 1 --lag_out /dev/null
fi

echo "=== PC-005287 REPRODUCTION COMPLETE ==="
