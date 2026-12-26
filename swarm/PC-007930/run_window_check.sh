#!/usr/bin/env bash
# Extend only those runs with a shorter recorded strain in each comparison.
# Arguments are the epm2d executable and the output text file.
set -euo pipefail
if [[ $# != 2 ]]; then
  echo "usage: bash run_window_check.sh /path/to/epm2d OUTPUT.txt" >&2
  exit 2
fi
BIN="$1"
OUT="$2"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

extend_grid_point() {
  local L="$1" T="$2" rate="$3" end="$4" seed=301 n
  case "$L" in
    64) n=40 ;;
    128) n=24 ;;
    256) n=12 ;;
    512) n=6; seed=302 ;;
    *) return 1 ;;
  esac
  printf '# gmax=%s seed=%s\n' "$end" "$seed"
  "$BIN" mode=dyn L="$L" R=0.08 T="$T" gdot="$rate" alpha=1.5 dt=0.1 nruns="$n" seed="$seed" gmax="$end" nbins=600
}

{
  # At 0.03 take all L=64..512 to 1.25 at both temperatures.
  extend_grid_point 512 0 3e-2 1.25
  for L in 128 256 512; do extend_grid_point "$L" 1e-2 3e-2 1.25; done
  # At 0.003 take the T=0 points to 1.20 like L=512.
  # T=0.01 already has gmax=0.98 for all four sizes at this rate.
  for L in 64 128 256; do extend_grid_point "$L" 0 3e-3 1.20; done
  # At 0.001 compare L=64 at both temperatures through 1.15.
  extend_grid_point 64 1e-2 1e-3 1.15
  # The 25-run temperature sweep uses 1.0 through T=0.03. Match its
  # three higher temperatures to that end strain with the same seeds.
  for T in 5e-2 8e-2 1e-1; do
    echo "# gmax=1.0 seed=401"
    "$BIN" mode=dyn L=64 R=0.08 T="$T" gdot=1e-3 alpha=1.5 dt=0.1 nruns=25 seed=401 gmax=1.0 nbins=500
  done
} | tee "$OUT"
