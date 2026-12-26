#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="${PC007930_TMP:-$HERE/.tmp/reproduce}"
BIN="$BUILD/epm2d"
OUT="$BUILD/raw/epm_data"
mkdir -p "$OUT"

echo "[3b/6] Tail of main grid (T=1e-2 L>=64, L=512, AQS)"
{
  for gd in 1e-3 3e-4 1e-4; do
    "$BIN" mode=dyn L=64 R=0.08 T=1e-2 gdot=$gd alpha=1.5 dt=0.1 nruns=40 seed=301 gmax=0.98 nbins=600
  done
  for gd in 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4; do
    nr=24; [ "$gd" = "1e-4" ] && nr=16
    "$BIN" mode=dyn L=128 R=0.08 T=1e-2 gdot=$gd alpha=1.5 dt=0.1 nruns=$nr seed=301 gmax=0.98 nbins=600
  done
  for gd in 3e-2 1e-2 3e-3 1e-3; do
    "$BIN" mode=dyn L=256 R=0.08 T=1e-2 gdot=$gd alpha=1.5 dt=0.1 nruns=12 seed=301 gmax=0.98 nbins=600
  done
  # One size beyond 256: L=512 at T=0 and T=1e-2
  for T in 0 1e-2; do
    for gd in 3e-2 1e-2 3e-3; do
      gmax=$([ "$T" = "1e-2" ] && echo 0.98 || echo 1.20)
      "$BIN" mode=dyn L=512 R=0.08 T=$T gdot=$gd alpha=1.5 dt=0.1 nruns=6 seed=302 gmax=$gmax nbins=600
    done
  done
  # AQS reference up to L=256
  for L in 16 32 64 128 256; do
    nr=$([ $L -eq 256 ] && echo 12 || ([ $L -eq 128 ] && echo 30 || echo 60))
    "$BIN" mode=aqs L=$L R=0.08 nruns=$nr seed=301 gmax=1.1 nbins=600
  done
} | tee "$OUT/03b_main_tail.txt"

echo "[4/6] Temperature sweep and steady-state flow curves"
{
  for T in 0 1e-4 3e-4 1e-3 3e-3 1e-2 2e-2 3e-2 5e-2 8e-2 1e-1; do
    gmax=1.0
    [ "$T" = "5e-2" ] && gmax=0.75
    [ "$T" = "8e-2" ] && gmax=0.60
    [ "$T" = "1e-1" ] && gmax=0.55
    "$BIN" mode=dyn L=64 R=0.08 T=$T gdot=1e-3 alpha=1.5 dt=0.1 nruns=25 seed=401 gmax=$gmax nbins=500
  done
  # Fixed T=3e-2, vary gdot over 3 decades
  for gd in 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4 3e-5; do
    gmax=1.0
    [ "$gd" = "3e-2" ] && gmax=1.20
    [ "$gd" = "3e-5" ] && gmax=0.60
    [ "$gd" = "1e-4" ] && gmax=0.70
    nr=20; [ "$gd" = "3e-5" ] && nr=12
    "$BIN" mode=dyn L=32 R=0.08 T=3e-2 gdot=$gd alpha=1.5 dt=0.1 nruns=$nr seed=402 gmax=$gmax nbins=500
  done
  # Steady-state flow curves at L=32 (gmax=3.0, steady window [1.2, 3.0])
  for T in 0 1e-3 3e-3 1e-2 3e-2; do
    for gd in 3e-2 1e-2 3e-3 1e-3; do
      "$BIN" mode=steady L=32 R=0.08 T=$T gdot=$gd alpha=1.5 dt=0.1 nruns=10 seed=403 gmax=3.0 nbins=300
    done
  done
} | tee "$OUT/04_highT_steady.txt"

echo "[5/6] Robustness: barrier exponent alpha=1.0,2.0; annealing R=0.05,0.25; det=1 delay"
{
  for al in 1.0 1.5 2.0; do
    for T in 0 3e-4 1e-3 3e-3 1e-2; do
      "$BIN" mode=dyn L=64 R=0.08 T=$T gdot=1e-3 alpha=$al dt=0.1 nruns=25 seed=501 gmax=1.0 nbins=500
    done
  done
  for R in 0.05 0.25; do
    for T in 0 1e-3 1e-2; do
      "$BIN" mode=dyn L=64 R=$R T=$T gdot=1e-3 alpha=1.5 dt=0.1 nruns=25 seed=502 gmax=1.1 nbins=500
    done
  done
  for gd in 3e-2 1e-2 3e-3; do
    for L in 64 128; do
      "$BIN" mode=dyn L=$L R=0.08 T=0 gdot=$gd dt=0.1 det=1 nruns=20 seed=503 gmax=1.2 nbins=600
    done
  done
} | tee "$OUT/05_robustness.txt"

echo "[6/6] Representative curves and L=128 snapshots"
"$BIN" mode=dyn L=128 R=0.08 T=0 gdot=1e-3 dt=0.1 nruns=20 seed=601 gmax=1.05 nbins=525 out="$OUT/curve_L128_T0_gd1e-3.txt" dump_snap=1 snap="$OUT/snap_L128_T0_gd1e-3.txt"
"$BIN" mode=dyn L=128 R=0.08 T=0 gdot=3e-2 dt=0.1 nruns=20 seed=601 gmax=1.20 nbins=600 out="$OUT/curve_L128_T0_gd3e-2.txt" dump_snap=1 snap="$OUT/snap_L128_T0_gd3e-2.txt"
"$BIN" mode=dyn L=128 R=0.08 T=1e-2 gdot=1e-3 dt=0.1 nruns=20 seed=601 gmax=0.95 nbins=475 out="$OUT/curve_L128_T1e-2_gd1e-3.txt" dump_snap=1 snap="$OUT/snap_L128_T1e-2_gd1e-3.txt"
"$BIN" mode=dyn L=128 R=0.08 T=3e-2 gdot=1e-3 dt=0.1 nruns=8 seed=601 gmax=0.75 nbins=375 out="$OUT/curve_L128_T3e-2_gd1e-3.txt" dump_snap=1 snap="$OUT/snap_L128_T3e-2_gd1e-3.txt"
echo "ALL EPM TAIL DONE"
