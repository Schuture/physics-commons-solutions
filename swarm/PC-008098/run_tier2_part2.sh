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

# A. Additional S^1 impact-parameter points & late-time t=20 / t=26 delayed-reconnection runs
run s1_l8_th90_v06_b0.0625   s1 1.0 40 36 16 0.5 0.6 90 0.0625 6.0 0.2 120 "$OUT/slice_s1_l8_b0.0625.dat"
run s1_l8_th90_v06_b0.125    s1 1.0 40 36 16 0.5 0.6 90 0.125  6.0 0.2 120 "$OUT/slice_s1_l8_b0.125.dat"
run s1_l4_th90_v06_b0.3125   s1 1.0 40 36  8 0.5 0.6 90 0.3125 6.0 0.2 120 "$OUT/slice_s1_l4_b0.3125.dat"
run s1_l6_th90_v06_b0.2083   s1 1.0 40 36 12 0.5 0.6 90 0.2083 6.0 0.2 120 "$OUT/slice_s1_l6_b0.2083.dat"
run s1_l4_b0.375_t20         s1 1.0 40 36  8 0.5 0.6 90 0.375  6.0 0.2 200 "$OUT/slice_s1_l4_b0.375_t20.dat"
run s1_l6_b0.2083_t20        s1 1.0 40 36 12 0.5 0.6 90 0.2083 6.0 0.2 200 "$OUT/slice_s1_l6_b0.2083_t20.dat"
run s1_l6_b0.25_t20          s1 1.0 40 36 12 0.5 0.6 90 0.25   6.0 0.2 200 "$OUT/slice_s1_l6_b0.25_t20.dat"
run s1_l6_b0.333_t20         s1 1.0 40 36 12 0.5 0.6 90 0.333  6.0 0.2 200 "$OUT/slice_s1_l6_b0.333_t20.dat"
run s1_l8_b0.0625_t20        s1 1.0 40 36 16 0.5 0.6 90 0.0625 6.0 0.2 200 "$OUT/slice_s1_l8_b0.0625_t20.dat"
run s1_l8_b0.125_t20         s1 1.0 40 36 16 0.5 0.6 90 0.125  6.0 0.2 200 "$OUT/slice_s1_l8_b0.125_t20.dat"
run s1_l8_b0.1875_t20        s1 1.0 40 36 16 0.5 0.6 90 0.1875 6.0 0.2 200 "$OUT/slice_s1_l8_b0.1875_t20.dat"
run s1_l8_b0.1875_t26        s1 1.0 40 36 16 0.5 0.6 90 0.1875 6.0 0.2 260 "$OUT/slice_s1_l8_b0.1875_t26.dat"

# B. 4+1D Convergence suite anchored at s1, beta=1.0, L=4.0, theta=90, v=0.6, b5=0.0, z_sep=6.0
run conv_s1_l4_dt01           s1      1.0 40 36  8 0.5      0.6 90 0.0  6.0 0.1 240 "$OUT/slice_conv_dt01.dat"
run conv_s1_l4_box52          s1      1.0 52 44  8 0.5      0.6 90 0.0  6.0 0.2 120 "$OUT/slice_conv_box52.dat"
run conv_s1_l4_a033           s1      1.0 54 48 12 0.333333 0.6 90 0.0  6.0 0.2 180 "$OUT/slice_conv_a033.dat"
run conv_s1_l4_a025           s1      1.0 64 56 16 0.25     0.6 90 0.0  6.0 0.2 240 "$OUT/slice_conv_a025.dat"

# C. Borderline b5 & orbifold spacing checks at a=0.333 (shrunken box 16x16x14.67 vs matched box 20x20x18)
run conv_s1_l6_b025_a033             s1      1.0 48 44 18 0.333333 0.6 90 0.25  6.0 0.2 180 "$OUT/slice_conv_l6_b025_a033.dat"
run conv_s1_l6_b0167_a033            s1      1.0 48 44 18 0.333333 0.6 90 0.167 6.0 0.2 180 "$OUT/slice_conv_l6_b0167_a033.dat"
run conv_s1_l6_b0167_a033_t22        s1      1.0 48 44 18 0.333333 0.6 90 0.167 6.0 0.2 330 "$OUT/slice_conv_l6_b0167_a033_t22.dat"
run conv_s1_l6_b025_a033_t22         s1      1.0 48 44 18 0.333333 0.6 90 0.25  6.0 0.2 330 "$OUT/slice_conv_l6_b025_a033_t22.dat"
run conv_s1_l6_b0167_box16_a05_t20   s1      1.0 32 30 12 0.5      0.6 90 0.167 6.0 0.2 200 "$OUT/slice_conv_l6_b0167_box16_a05_t20.dat"
run conv_s1_l6_b025_box16_a05_t20    s1      1.0 32 30 12 0.5      0.6 90 0.25  6.0 0.2 200 "$OUT/slice_conv_l6_b025_box16_a05_t20.dat"
run conv_s1_l6_b0167_box20_a033_t18  s1      1.0 60 54 18 0.333333 0.6 90 0.167 6.0 0.2 270 "$OUT/slice_conv_l6_b0167_box20_a033_t18.dat"
run conv_s1_l6_b025_box20_a033_t20   s1      1.0 60 54 18 0.333333 0.6 90 0.25  6.0 0.2 300 "$OUT/slice_conv_l6_b025_box20_a033_t20.dat"
run conv_s1_l4_b0375_box20_a033_t14  s1      1.0 60 54 12 0.333333 0.6 90 0.375 6.0 0.2 210 "$OUT/slice_conv_l4_b0375_box20_a033_t14.dat"
run conv_orb_same_l4_a033            orb_same 1.0 48 44 12 0.333333 0.6 90 0.0  6.0 0.2 180 "$OUT/slice_conv_orb_same_a033.dat"
run conv_orb_opp_l4_a033             orb_opp  1.0 48 44 12 0.333333 0.6 90 0.0  6.0 0.2 180 "$OUT/slice_conv_orb_opp_a033.dat"

echo "TIER2 PART2 COMPLETE"
