#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="${PC007930_TMP:-$HERE/.tmp/reproduce}"
BIN="$BUILD/glass2d"
OUT="$BUILD/raw/glass_data"
mkdir -p "$OUT"
mkdir -p "$OUT/cfgs" "$OUT/curves" "$OUT/snaps"
gcc -O3 -march=native "$HERE/glass2d.c" -lm -o "$BIN"

echo "[1/4] Prepare fixed Tp=0.045 parent glasses (paired across all T, gdot)"
{
  # N=1024: 6 samples (reuse seed=1..6), sweeps=8000
  for sd in 1 2 3 4 5 6; do
    "$BIN" mode=prep N=1024 Tp=0.045 sweeps=8000 seed=$sd out="$OUT/cfgs/N1024_s${sd}.bin"
  done
  # N=2048: 4 samples, sweeps=8000
  for sd in 1 2 3 4; do
    "$BIN" mode=prep N=2048 Tp=0.045 sweeps=8000 seed=$((100+sd)) out="$OUT/cfgs/N2048_s${sd}.bin"
  done
  # N=4096: 3 samples, sweeps=8000
  for sd in 1 2 3; do
    "$BIN" mode=prep N=4096 Tp=0.045 sweeps=8000 seed=$((200+sd)) out="$OUT/cfgs/N4096_s${sd}.bin"
  done
  # N=8192 (one size beyond 4096): 1 sample, sweeps=6000
  "$BIN" mode=prep N=8192 Tp=0.045 sweeps=6000 seed=301 out="$OUT/cfgs/N8192_s1.bin"
} | tee "$OUT/01_prep.txt"

echo "[2/4] AQS reference at Tp=0.045 (N=1024, 2048)"
{
  for sd in 1 2 3 4 5 6; do
    "$BIN" mode=aqs in="$OUT/cfgs/N1024_s${sd}.bin" dgam=5e-4 gmax=0.18 curve="$OUT/curves/aqs_N1024_s${sd}.txt"
  done
  for sd in 1 2 3; do
    "$BIN" mode=aqs in="$OUT/cfgs/N2048_s${sd}.bin" dgam=5e-4 gmax=0.18 curve="$OUT/curves/aqs_N2048_s${sd}.txt"
  done
} | tee "$OUT/02_aqs.txt"

echo "[3/4] T=0 finite-rate FSS: N=1024, 2048, 4096, 8192"
{
  for sd in 1 2 3 4 5 6; do
    for gd in 1e-2 3e-3 1e-3 3e-4; do
      gmax=0.24; gdump=0.16
      [ "$gd" = "1e-2" ] && gmax=0.26 && gdump=0.19
      [ "$gd" = "3e-4" ] && gmax=0.20 && gdump=0.14
      "$BIN" mode=dyn in="$OUT/cfgs/N1024_s${sd}.bin" T=0 gdot=$gd dt=0.004 gmax=$gmax g_dump=$gdump seed=$sd curve="$OUT/curves/N1024_T0_gd${gd}_s${sd}.txt"
    done
  done
  for sd in 1 2 3 4; do
    for gd in 1e-2 3e-3 1e-3; do
      gmax=0.24; gdump=0.16
      [ "$gd" = "1e-2" ] && gmax=0.26 && gdump=0.19
      "$BIN" mode=dyn in="$OUT/cfgs/N2048_s${sd}.bin" T=0 gdot=$gd dt=0.004 gmax=$gmax g_dump=$gdump seed=$sd curve="$OUT/curves/N2048_T0_gd${gd}_s${sd}.txt"
    done
  done
  for sd in 1 2 3; do
    for gd in 1e-2 3e-3 1e-3; do
      gmax=0.24; gdump=0.16
      [ "$gd" = "1e-2" ] && gmax=0.26 && gdump=0.19
      snap_arg=()
      [ $sd -eq 1 ] && snap_arg=("snap=$OUT/snaps/N4096_T0_gd${gd}.txt")
      "$BIN" mode=dyn in="$OUT/cfgs/N4096_s${sd}.bin" T=0 gdot=$gd dt=0.004 gmax=$gmax g_dump=$gdump seed=$sd curve="$OUT/curves/N4096_T0_gd${gd}_s${sd}.txt" "${snap_arg[@]}"
    done
  done
  for gd in 1e-2 3e-3; do
    gmax=0.24; gdump=0.16
    [ "$gd" = "1e-2" ] && gmax=0.26 && gdump=0.19
    "$BIN" mode=dyn in="$OUT/cfgs/N8192_s1.bin" T=0 gdot=$gd dt=0.004 gmax=$gmax g_dump=$gdump seed=1 curve="$OUT/curves/N8192_T0_gd${gd}_s1.txt" snap="$OUT/snaps/N8192_T0_gd${gd}.txt"
  done
} | tee "$OUT/03_T0_fss.txt"

echo "[4/4] Finite-T paired startup at N=1024 (6 samples), gdot=3e-3 (converged dt)"
{
  for T_dt in "3e-3:0.002" "1e-2:0.001" "2e-2:0.0005" "3e-2:0.0005"; do
    T=${T_dt%%:*}; dt=${T_dt##*:}
    for sd in 1 2 3 4 5 6; do
      "$BIN" mode=dyn in="$OUT/cfgs/N1024_s${sd}.bin" T=$T gdot=3e-3 dt=$dt gmax=0.24 g_dump=0.16 seed=$((500+sd)) curve="$OUT/curves/N1024_T${T}_gd3e-3_s${sd}.txt"
    done
  done
} | tee "$OUT/04_N1024_Tsweep.txt"
echo "ALL GLASS2D PART1 DONE"
