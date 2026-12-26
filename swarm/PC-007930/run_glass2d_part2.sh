#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD="${PC007930_TMP:-$HERE/.tmp/reproduce}"
BIN="$BUILD/glass2d"
OUT="$BUILD/raw/glass_data"
mkdir -p "$OUT"
mkdir -p "$OUT/cfgs" "$OUT/curves" "$OUT/snaps"

echo "[Part2 1/2] Finite-T at slow rate gdot=3e-4, N=1024 (s1..s4, fixed Tp=0.045)"
{
  # T=5e-3 (dt=0.002), T=1.5e-2 (dt=0.001), T=3e-2 (dt=0.001 check vs 0.0005 on s1)
  for T_dt in "5e-3:0.002" "1.5e-2:0.001" "3e-2:0.001"; do
    T=${T_dt%%:*}; dt=${T_dt##*:}
    for sd in 1 2 3 4; do
      "$BIN" mode=dyn in="$OUT/cfgs/N1024_s${sd}.bin" T=$T gdot=3e-4 dt=$dt gmax=0.17 g_dump=0.14 seed=$((700+sd)) curve="$OUT/curves/N1024_T${T}_gd3e-4_s${sd}.txt"
    done
  done
  # dt=0.0005 verification on s1 at T=3e-2, gdot=3e-4
  "$BIN" mode=dyn in="$OUT/cfgs/N1024_s1.bin" T=3e-2 gdot=3e-4 dt=0.0005 gmax=0.17 g_dump=0.14 seed=701 curve="$OUT/curves/N1024_T3e-2_gd3e-4_dt5e-4_s1.txt"
} | tee "$OUT/05_N1024_gd3e-4_Tsweep.txt"

echo "[Part2 2/2] Finite-T at larger size N=2048 & N=4096, gdot=3e-3"
{
  for sd in 1 2 3 4; do
    "$BIN" mode=dyn in="$OUT/cfgs/N2048_s${sd}.bin" T=2e-2 gdot=3e-3 dt=0.001 gmax=0.24 g_dump=0.16 seed=$((800+sd)) curve="$OUT/curves/N2048_T2e-2_gd3e-3_s${sd}.txt"
  done
  for sd in 1 2; do
    snap_arg=()
    [ $sd -eq 1 ] && snap_arg=("snap=$OUT/snaps/N4096_T2e-2_gd3e-3.txt")
    "$BIN" mode=dyn in="$OUT/cfgs/N4096_s${sd}.bin" T=2e-2 gdot=3e-3 dt=0.001 gmax=0.24 g_dump=0.16 seed=$((900+sd)) curve="$OUT/curves/N4096_T2e-2_gd3e-3_s${sd}.txt" "${snap_arg[@]}"
  done
} | tee "$OUT/06_N2048_4096_T2e-2.txt"
echo "ALL GLASS2D PART2 DONE"
