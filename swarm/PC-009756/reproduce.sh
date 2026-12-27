#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

mkdir -p results figs

# Regenerate sample-0 unloaded gap fields (gap0.bin) for Beta/Weibull if absent
need_gap=0
for d in B W; do
  for l0 in 0.040 0.060 0.080 0.100; do
    if [ ! -f "epm_data/epm_N128_${d}_l${l0}_gap0.bin" ]; then
      need_gap=1
    fi
  done
done
if [ "$need_gap" -eq 1 ]; then
  echo "[0/5] Regenerating Beta/Weibull sample-0 unloaded gap fields via epm2d.c..."
  TMPBIN="${TMPDIR:-$ROOT/.tmp_repro}/epm2d_gap_$$"
  mkdir -p "$(dirname "$TMPBIN")"
  gcc -O3 -Wall epm2d.c -lm -o "$TMPBIN"
  for l0 in 0.040 0.060 0.080 0.100; do
    if [ ! -f "epm_data/epm_N128_B_l${l0}_gap0.bin" ]; then
      "$TMPBIN" 128 1 "$l0" 4000 1 1 "$(dirname "$TMPBIN")/tmp_B_${l0}" 0 >/dev/null
      mv "$(dirname "$TMPBIN")/tmp_B_${l0}_gap0.bin" "epm_data/epm_N128_B_l${l0}_gap0.bin"
      rm -f "$(dirname "$TMPBIN")/tmp_B_${l0}_summary.csv"
    fi
    if [ ! -f "epm_data/epm_N128_W_l${l0}_gap0.bin" ]; then
      "$TMPBIN" 128 2 "$l0" 5000 1 1 "$(dirname "$TMPBIN")/tmp_W_${l0}" 0 >/dev/null
      mv "$(dirname "$TMPBIN")/tmp_W_${l0}_gap0.bin" "epm_data/epm_N128_W_l${l0}_gap0.bin"
      rm -f "$(dirname "$TMPBIN")/tmp_W_${l0}_summary.csv"
    fi
  done
  rm -f "$TMPBIN"
  rmdir "$ROOT/.tmp_repro" 2>/dev/null || true
fi

echo "[1/5] Analyzing 2D lattice EPM forecasting & distribution theories..."
python3 analyze_epm_deep.py epm_data results
python3 pf_corr_theory.py epm_data results

echo "[2/5] Analyzing independent post-yield EPM replay forecasts..."
python3 analyze_epm_replay.py epm_data results

echo "[3/5] Analyzing 2D swap-equilibrated soft-disk glass..."
python3 analyze_glass.py glass_data results

echo "[4/5] Running EPM & glass sanity / convergence checks..."
python3 verify_checks.py epm_data glass_data results

echo "[5/5] Generating figures..."
python3 make_figures.py epm_data results glass_data results figs

echo "DONE: all results and figures reproduced in $ROOT/results and $ROOT/figs"
