#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
BIN=./.tmp/epm2d
OUT=work/PC-007930/epm_data
mkdir -p "$OUT"
gcc -O3 -march=native work/PC-007930/epm2d.c -lm -o "$BIN"

echo "[1/6] Kernel & dt convergence + AQS limit"
{
  $BIN mode=kernel_test L=64
  $BIN mode=kernel_test L=128
  for dt in 0.4 0.2 0.1 0.05 0.025; do
    $BIN mode=dyn L=64 R=0.08 T=3e-3 gdot=1e-3 alpha=1.5 dt=$dt nruns=30 seed=101 gmax=1.0 nbins=600
  done
  for dt in 0.2 0.1 0.05 0.025; do
    $BIN mode=dyn L=64 R=0.08 T=0 gdot=1e-2 alpha=1.5 dt=$dt nruns=30 seed=102 gmax=1.1 nbins=600
  done
  for dt in 0.2 0.1 0.05 0.025; do
    $BIN mode=tau_sb L=64 R=0.08 T=0 dt=$dt nruns=40 seed=103 gmax=1.1
  done
  $BIN mode=aqs L=64 R=0.08 nruns=40 seed=104 gmax=1.1 nbins=600
  for gd in 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4 3e-5 1e-5; do
    $BIN mode=dyn L=64 R=0.08 T=0 gdot=$gd dt=0.1 nruns=40 seed=104 gmax=1.1 nbins=600
  done
} | tee "$OUT/01_convergence.txt"

echo "[2/6] Intrinsic tau_SB(L, T)"
{
  for L in 16 24 32 48 64 96 128 192 256; do
    nr=$([ $L -ge 256 ] && echo 16 || ([ $L -ge 128 ] && echo 30 || echo 60))
    $BIN mode=tau_sb L=$L R=0.08 T=0 dt=0.05 nruns=$nr seed=201 gmax=1.1
  done
  # One size beyond 256 (L=384)
  $BIN mode=tau_sb L=384 R=0.08 T=0 dt=0.05 nruns=6 seed=201 gmax=1.1
  for T in 0 1e-4 3e-4 1e-3 3e-3 1e-2 2e-2; do
    $BIN mode=tau_sb L=64 R=0.08 T=$T dt=0.05 nruns=40 seed=202 gmax=1.1
  done
} | tee "$OUT/02_tau_sb.txt"

echo "[3/6] Main (L, gdot, T) startup crossover matrix (R=0.08, alpha=1.5)"
{
  for T in 0 3e-4 1e-3 3e-3 1e-2; do
    for L in 16 32 64 128 256; do
      nr=$([ $L -eq 256 ] && echo 12 || ([ $L -eq 128 ] && echo 24 || ([ $L -eq 64 ] && echo 40 || echo 60)))
      for gd in 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4; do
        # Keep runtime tight on largest L and highest T
        if [ $L -eq 256 ] && [ "$T" = "1e-2" ] && [ "$gd" = "1e-4" ]; then continue; fi
        if [ $L -eq 256 ] && [ "$T" = "1e-2" ] && [ "$gd" = "3e-4" ]; then continue; fi
        if [ $L -eq 256 ] && [ "$T" = "3e-3" ] && [ "$gd" = "1e-4" ]; then continue; fi
        if [ $L -eq 256 ] && [ "$T" = "1e-3" ] && [ "$gd" = "1e-4" ]; then continue; fi
        if [ $L -eq 256 ] && [ "$T" = "3e-4" ] && [ "$gd" = "1e-4" ]; then continue; fi
        gmax=1.15
        [ "$T" = "1e-2" ] && gmax=0.98
        [ "$gd" = "3e-2" ] && gmax=1.25
        $BIN mode=dyn L=$L R=0.08 T=$T gdot=$gd alpha=1.5 dt=0.1 nruns=$nr seed=301 gmax=$gmax nbins=600
      done
    done
  done
  # One size beyond 256: L=512 at T=0 and T=1e-2
  for T in 0 1e-2; do
    for gd in 3e-2 1e-2 3e-3; do
      gmax=$([ "$T" = "1e-2" ] && echo 0.98 || echo 1.20)
      $BIN mode=dyn L=512 R=0.08 T=$T gdot=$gd alpha=1.5 dt=0.1 nruns=6 seed=302 gmax=$gmax nbins=600
    done
  done
  # Save AQS reference curve up to L=256
  for L in 16 32 64 128 256; do
    nr=$([ $L -eq 256 ] && echo 12 || ([ $L -eq 128 ] && echo 30 || echo 60))
    $BIN mode=aqs L=$L R=0.08 nruns=$nr seed=301 gmax=1.1 nbins=600
  done
} | tee "$OUT/03_main_grid.txt"

echo "[4/6] High-T fluidization & non-monotonic gdot turnover + steady-state flow curves"
{
  # Full T sweep at L=64, gdot=1e-3 (captures Regime I -> II -> III!)
  for T in 0 1e-4 3e-4 1e-3 3e-3 1e-2 2e-2 3e-2 5e-2 8e-2 1e-1; do
    gmax=1.0
    [ "$T" = "5e-2" ] && gmax=0.75
    [ "$T" = "8e-2" ] && gmax=0.60
    [ "$T" = "1e-1" ] && gmax=0.55
    $BIN mode=dyn L=64 R=0.08 T=$T gdot=1e-3 alpha=1.5 dt=0.1 nruns=30 seed=401 gmax=$gmax nbins=500
  done
  # Fixed T=3e-2, vary gdot over 4 decades (non-monotonic brittle peak -> fluidization!)
  for gd in 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4 3e-5; do
    gmax=1.0
    [ "$gd" = "3e-2" ] && gmax=1.20
    [ "$gd" = "3e-5" ] && gmax=0.65
    [ "$gd" = "1e-4" ] && gmax=0.75
    $BIN mode=dyn L=32 R=0.08 T=3e-2 gdot=$gd alpha=1.5 dt=0.1 nruns=25 seed=402 gmax=$gmax nbins=500
  done
  # Steady-state flow curves at L=32 (long strain gmax=4.0, steady window [1.6, 4.0])
  for T in 0 1e-3 3e-3 1e-2 3e-2; do
    for gd in 3e-2 1e-2 3e-3 1e-3 3e-4; do
      $BIN mode=steady L=32 R=0.08 T=$T gdot=$gd alpha=1.5 dt=0.1 nruns=10 seed=403 gmax=3.5 nbins=350
    done
  done
} | tee "$OUT/04_highT_steady.txt"

echo "[5/6] Robustness: barrier exponent alpha=1.0,2.0; annealing R=0.05,0.25; det=1 delay"
{
  for al in 1.0 1.5 2.0; do
    for T in 0 3e-4 1e-3 3e-3 1e-2; do
      $BIN mode=dyn L=64 R=0.08 T=$T gdot=1e-3 alpha=$al dt=0.1 nruns=25 seed=501 gmax=1.0 nbins=500
    done
  done
  for R in 0.05 0.25; do
    for T in 0 1e-3 1e-2; do
      $BIN mode=dyn L=64 R=$R T=$T gdot=1e-3 alpha=1.5 dt=0.1 nruns=25 seed=502 gmax=1.1 nbins=500
    done
  done
  # Deterministic delay tau_pl=1 vs Poisson delay
  for gd in 3e-2 1e-2 3e-3; do
    for L in 64 128; do
      $BIN mode=dyn L=$L R=0.08 T=0 gdot=$gd dt=0.1 det=1 nruns=20 seed=503 gmax=1.2 nbins=600
    done
  done
} | tee "$OUT/05_robustness.txt"

echo "[6/6] Save representative curves and L=128 snapshots"
$BIN mode=dyn L=128 R=0.08 T=0 gdot=1e-3 dt=0.1 nruns=20 seed=601 gmax=1.05 nbins=525 out="$OUT/curve_L128_T0_gd1e-3.txt" dump_snap=1 snap="$OUT/snap_L128_T0_gd1e-3.txt"
$BIN mode=dyn L=128 R=0.08 T=0 gdot=3e-2 dt=0.1 nruns=20 seed=601 gmax=1.20 nbins=600 out="$OUT/curve_L128_T0_gd3e-2.txt" dump_snap=1 snap="$OUT/snap_L128_T0_gd3e-2.txt"
$BIN mode=dyn L=128 R=0.08 T=1e-2 gdot=1e-3 dt=0.1 nruns=20 seed=601 gmax=0.95 nbins=475 out="$OUT/curve_L128_T1e-2_gd1e-3.txt" dump_snap=1 snap="$OUT/snap_L128_T1e-2_gd1e-3.txt"
$BIN mode=dyn L=128 R=0.08 T=3e-2 gdot=1e-3 dt=0.1 nruns=10 seed=601 gmax=0.75 nbins=375 out="$OUT/curve_L128_T3e-2_gd1e-3.txt" dump_snap=1 snap="$OUT/snap_L128_T3e-2_gd1e-3.txt"
echo "ALL EPM PROD DONE"
