#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
BIN="${BIN:-$DIR/wuyang5d}"
OUT="${OUT:-$DIR/data}"
mkdir -p "$OUT"
if [ ! -x "$BIN" ]; then
  gcc -O3 -fopenmp "$DIR/wuyang5d.c" -o "$BIN" -lm
fi

run() {
  local name="$1"; shift
  echo "[$(date -u +%H:%M:%S)] START $name"
  "$BIN" reconnect4d "$@" > "$OUT/rec_${name}.csv"
  echo "[$(date -u +%H:%M:%S)] DONE  $name : $(tail -n 1 "$OUT/rec_${name}.csv" | cut -d, -f1-6,22-30)"
}

# 1. Single-string boosted validation & control subtraction
run s1_single_b1_l4_v06     s1_single  1.0 40 36  8 0.5 0.6 90 0.0 6.0 0.2 120
run orb_single_b1_l4_v06    orb_single 1.0 40 36  8 0.5 0.6 90 0.0 6.0 0.2 120

# 2. b5=0 orientation, velocity, and beta scan on S^1 (m_W L = 4.0)
run s1_l4_th0_v06_b0        s1 1.0 40 36  8 0.5 0.6   0 0.0 6.0 0.2 120
run s1_l4_th180_v06_b0      s1 1.0 40 36  8 0.5 0.6 180 0.0 6.0 0.2 120
run s1_l4_th45_v06_b0       s1 1.0 40 36  8 0.5 0.6  45 0.0 6.0 0.2 120
run s1_l4_th135_v06_b0      s1 1.0 40 36  8 0.5 0.6 135 0.0 6.0 0.2 120
run s1_l4_th90_v03_b0       s1 1.0 40 36  8 0.5 0.3  90 0.0 6.0 0.2 220
run s1_l4_th90_v05_b0       s1 1.0 40 36  8 0.5 0.5  90 0.0 6.0 0.2 140
run s1_l4_th90_v06_b0       s1 1.0 40 36  8 0.5 0.6  90 0.0 6.0 0.2 120 "$OUT/slice_s1_l4_th90_v06_b0.dat"
run s1_l4_th90_v07_b0       s1 1.0 40 36  8 0.5 0.7  90 0.0 6.0 0.2 100
run s1_l4_beta0_th90_v06_b0 s1 0.0 40 36  8 0.5 0.6  90 0.0 6.0 0.2 120
run s1_l4_beta2_th90_v06_b0 s1 2.0 40 36  8 0.5 0.6  90 0.0 6.0 0.2 120

# 3. Critical 5D impact parameter b5_crit scan on S^1 (m_W L = 4, 6, 8)
for b5 in 0.125 0.25 0.375 0.50; do
  run "s1_l4_th90_v06_b${b5}" s1 1.0 40 36  8 0.5 0.6 90 "$b5" 6.0 0.2 120 "$OUT/slice_s1_l4_b${b5}.dat"
done
for b5 in 0.0 0.167 0.25 0.333 0.417 0.50; do
  run "s1_l6_th90_v06_b${b5}" s1 1.0 40 36 12 0.5 0.6 90 "$b5" 6.0 0.2 120 "$OUT/slice_s1_l6_b${b5}.dat"
done
for b5 in 0.0 0.1875 0.25 0.375 0.50; do
  run "s1_l8_th90_v06_b${b5}" s1 1.0 40 36 16 0.5 0.6 90 "$b5" 6.0 0.2 120 "$OUT/slice_s1_l8_b${b5}.dat"
done

# 4. Velocity & Coulomb deflection check (attractive th=135 v=0.3 vs repulsive th=45 v=0.6 vs th=90 v=0.3)
for b5 in 0.25 0.375 0.50; do
  run "s1_l4_th90_v03_b${b5}"  s1 1.0 40 36  8 0.5 0.3  90 "$b5" 6.0 0.2 220 "$OUT/slice_s1_l4_th90_v03_b${b5}.dat"
  run "s1_l6_th135_v03_b${b5}" s1 1.0 40 36 12 0.5 0.3 135 "$b5" 6.0 0.2 220 "$OUT/slice_s1_l6_th135_v03_b${b5}.dat"
done
for b5 in 0.167 0.25 0.375; do
  run "s1_l6_th45_v06_b${b5}"  s1 1.0 40 36 12 0.5 0.6  45 "$b5" 6.0 0.2 120
done

# 5. Orbifold S^1/Z_2 same-plane vs opposite-plane (bridge test)
run orb_same_l4_th90_v06  orb_same 1.0 40 36  8 0.5 0.6  90 0.0 6.0 0.2 120 "$OUT/slice_orb_same_l4.dat"
run orb_opp_l4_th90_v06   orb_opp  1.0 40 36  8 0.5 0.6  90 0.0 6.0 0.2 120 "$OUT/slice_orb_opp_l4.dat"
run orb_same_l4_th90_v03  orb_same 1.0 40 36  8 0.5 0.3  90 0.0 6.0 0.2 220
run orb_opp_l4_th135_v03  orb_opp  1.0 40 36  8 0.5 0.3 135 0.0 6.0 0.2 220
run orb_opp_l6_th90_v06   orb_opp  1.0 40 36 12 0.5 0.6  90 0.0 6.0 0.2 120 "$OUT/slice_orb_opp_l6.dat"

echo "TIER2 PART1 COMPLETE"
