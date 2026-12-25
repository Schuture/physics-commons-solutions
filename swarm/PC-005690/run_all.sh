#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

SRC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${OUT_DIR:-$SRC_DIR/repro_out}"
MODE="${1:---smoke}"
mkdir -p "$OUT_DIR/runs"

g++ -O3 -std=c++17 "$SRC_DIR/dmfe_fast.cpp" -o "$OUT_DIR/dmfe_fast"
g++ -O3 -std=c++17 "$SRC_DIR/dmfe_uniform.cpp" -o "$OUT_DIR/dmfe_uniform"

python3 "$SRC_DIR/theory_exact.py" "$OUT_DIR/theory_table.json"

if [[ "$MODE" == "--smoke" ]]; then
  echo "=== Smoke: dmfe_uniform vs dmfe_fast on (2+5, 0.5, T=0.96, t=20) ==="
  "$OUT_DIR/dmfe_uniform" 2 5 0.5 0.96 0.025 20 > "$OUT_DIR/runs/unif_p25_096_t20.dat"
  "$OUT_DIR/dmfe_fast"    2 5 0.5 0.96 20 128 0.04 > "$OUT_DIR/runs/fast_p25_096_t20.dat" 2> /dev/null
  echo "=== Smoke: pure p=2 T=inf (t=100) and (2+3,0.5,T=1.06,t=1e3) ==="
  "$OUT_DIR/dmfe_fast" 2 3 1.0 -1   100 96 0.06 > "$OUT_DIR/runs/smoke_p2_inf.dat" 2> /dev/null
  "$OUT_DIR/dmfe_fast" 2 3 0.5 1.06 1e3 96 0.06 "$OUT_DIR/runs/smoke_p23_106" > "$OUT_DIR/runs/smoke_p23_106.dat" 2> /dev/null
  tail -n1 "$OUT_DIR/runs/unif_p25_096_t20.dat"
  tail -n1 "$OUT_DIR/runs/fast_p25_096_t20.dat"
  tail -n1 "$OUT_DIR/runs/smoke_p2_inf.dat"
  tail -n1 "$OUT_DIR/runs/smoke_p23_106.dat"
  echo "SMOKE_OK"
  exit 0
fi

# Full reproduction of key production runs (1 CPU thread, sequential)
run1() {
  local tag=$1; shift
  "$OUT_DIR/dmfe_fast" "$@" > "$OUT_DIR/runs/${tag}.dat" 2> "$OUT_DIR/runs/${tag}.err"
  echo "OK $tag: $(tail -n1 "$OUT_DIR/runs/${tag}.dat")"
}

"$OUT_DIR/dmfe_uniform" 2 5 0.5 0.96 0.0125 20 > "$OUT_DIR/runs/unif_p25_096_dt0125_t20.dat"
run1 bench_p2_inf 2 3 1.0 -1 1e4 128 0.05
run1 bench_p2_Tc  2 3 1.0 1.4142135623730951 1e4 128 0.05
run1 bench_p3_inf 3 4 1.0 -1 1e4 128 0.05
run1 bench_p25_inf 2 5 0.5 -1 1e4 128 0.05
run1 bench_p34_inf 3 4 0.5 -1 1e4 128 0.05

for N in 128 160 192 256; do
  run1 "p23_106_N${N}_du04" 2 3 0.5 1.06 1e4 "$N" 0.04
done
for du in 0.07 0.035 0.02; do
  run1 "p23_106_N160_du${du}" 2 3 0.5 1.06 1e4 160 "$du"
done
run1 p23_106_1e6_N160 2 3 0.5 1.06 1e6 160 0.07 "$OUT_DIR/runs/p23_106_1e6"

for N in 128 192 256; do
  run1 "p25_096_N${N}_du04" 2 5 0.5 0.96 1e4 "$N" 0.04
done
for du in 0.08 0.02; do
  run1 "p25_096_N128_du${du}" 2 5 0.5 0.96 1e4 128 "$du"
done
run1 p25_0923_1e4 2 5 0.5 0.923 1e4 128 0.04
for T in 0.96 0.98 1.00 1.02; do
  run1 "p25_${T}_1e5" 2 5 0.5 "$T" 1e5 128 0.06 "$OUT_DIR/runs/p25_${T}_1e5"
done

for N in 128 192; do
  run1 "p34_806_N${N}_du04" 3 4 0.5 0.805971 1e4 "$N" 0.04
done
for T in 0.820 0.835521 0.845 0.860; do
  run1 "p34_${T}_1e5" 3 4 0.5 "$T" 1e5 128 0.06 "$OUT_DIR/runs/p34_${T}_1e5"
done

for T in 1.06 1.10 1.15 1.20; do
  run1 "p23_${T}_1e5" 2 3 0.5 "$T" 1e5 128 0.06 "$OUT_DIR/runs/p23_${T}_1e5"
done
run1 p25l02_088_N128 2 5 0.2 0.88 1e4 128 0.04
run1 p25l02_088_N192 2 5 0.2 0.88 1e4 192 0.04
run1 p25l02_092_1e5  2 5 0.2 0.92 1e5 128 0.06
run1 p25l70_115_1e4  2 5 0.70 1.15 1e4 128 0.05
run1 p25l70_125_1e4  2 5 0.70 1.25 1e4 128 0.05
run1 p25l95_132_1e4  2 5 0.95 1.32 1e4 128 0.05
run1 p25l95_145_1e4  2 5 0.95 1.45 1e4 128 0.05
echo "FULL_DONE"
