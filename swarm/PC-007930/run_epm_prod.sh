#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="${PC007930_TMP:-$HERE/.tmp/reproduce}"
BIN="$BUILD/epm2d"
OUT="$BUILD/raw/epm_data"
mkdir -p "$OUT"
gcc -O3 -march=native "$HERE/epm2d.c" -lm -o "$BIN"

echo "[1/6] Kernel & dt convergence + AQS limit"
{
  "$BIN" mode=kernel_test L=64
  "$BIN" mode=kernel_test L=128
  for dt in 0.4 0.2 0.1 0.05 0.025; do
    "$BIN" mode=dyn L=64 R=0.08 T=3e-3 gdot=1e-3 alpha=1.5 dt=$dt nruns=30 seed=101 gmax=1.0 nbins=600
  done
  for dt in 0.2 0.1 0.05 0.025; do
    "$BIN" mode=dyn L=64 R=0.08 T=0 gdot=1e-2 alpha=1.5 dt=$dt nruns=30 seed=102 gmax=1.1 nbins=600
  done
  for dt in 0.2 0.1 0.05 0.025; do
    "$BIN" mode=tau_sb L=64 R=0.08 T=0 dt=$dt nruns=40 seed=103 gmax=1.1
  done
  "$BIN" mode=aqs L=64 R=0.08 nruns=40 seed=104 gmax=1.1 nbins=600
  for gd in 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4 3e-5 1e-5; do
    "$BIN" mode=dyn L=64 R=0.08 T=0 gdot=$gd dt=0.1 nruns=40 seed=104 gmax=1.1 nbins=600
  done
} | tee "$OUT/01_convergence.txt"

echo "[2/6] Zero-drive replay from each sample's AQS trigger"
python3 "$HERE/replay_check.py" --binary "$BIN" --samples "$OUT/replay_samples.csv" \
  --summaries "$OUT/02_tau_sb.txt"

echo "[3/6] Main (L, gdot, T) startup crossover matrix (R=0.08, alpha=1.5)"
{
  for T in 0 3e-4 1e-3 3e-3 1e-2; do
    for L in 16 32 64 128 256; do
      nr=$([ $L -eq 256 ] && echo 12 || ([ $L -eq 128 ] && echo 24 || ([ $L -eq 64 ] && echo 40 || echo 60)))
      for gd in 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4; do
        # The remaining T=0.01 states are in 03b (different strain windows).
        if [[ "$T" == "1e-2" ]]; then
          if (( L >= 128 )); then continue; fi
          if (( L == 64 )) && [[ "$gd" == "1e-3" || "$gd" == "3e-4" || "$gd" == "1e-4" ]]; then continue; fi
        fi
        if (( L == 256 )) && [[ "$T" != "0" && "$gd" == "1e-4" ]]; then continue; fi
        gmax=1.15
        [ "$T" = "1e-2" ] && gmax=0.98
        [ "$gd" = "3e-2" ] && gmax=1.25
        "$BIN" mode=dyn L=$L R=0.08 T=$T gdot=$gd alpha=1.5 dt=0.1 nruns=$nr seed=301 gmax=$gmax nbins=600
      done
    done
  done
} | tee "$OUT/03_main_grid.txt"
echo "Run finish_epm_prod.sh for 03b, 04, 05 and the curves and snapshots."
