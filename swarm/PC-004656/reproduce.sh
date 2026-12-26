#!/usr/bin/env bash
# reproduce.sh — Reproduces the PC-004656 simulations, analysis, convergence suite, and summary figures.
# Usage:
#   bash submission/PC-004656/reproduce.sh --quick   # ~5 min fast verification (unit test + WCA T=0.31 + LJ21 T=0.62 + analysis)
#   bash submission/PC-004656/reproduce.sh --full    # Full multi-model + convergence campaign (~65 min on 1 core, ~35 min on 2 cores)
set -euo pipefail

MODE="${1:---quick}"
DIR="submission/PC-004656"
WORK=".tmp/PC-004656/repro"
mkdir -p "$WORK"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

g++ -O3 -march=native -ffast-math -funroll-loops -std=c++17 "$DIR/sim_glass.cpp" -o "$WORK/sim_glass" -lm
g++ -O3 -march=native -fno-math-errno -fno-trapping-math -std=c++17 "$DIR/analyze_glass.cpp" -o "$WORK/analyze_glass" -lm

echo "=== 1. Synthetic TCC 11A Unit Test ==="
"$WORK/analyze_glass" --unit_test

if [[ "$MODE" == "--quick" ]]; then
    echo "=== 2. Quick bit-for-bit verification runs (WCA-KA 80:20 T=0.36->0.31 & LJ-KA 2:1 T=0.62) ==="
    "$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.36 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed 101 --save_ckpt "$WORK/wca_T036.ckpt" --out "$WORK/wca_N1000_T036"
    "$WORK/analyze_glass" --traj "$WORK/wca_N1000_T036.bin" --t_a 15 --t_pers 30 --out "$WORK/wca_N1000_T036.json"
    "$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.31 --t_eq 1200 --t_prod 2000 --dt_samp 2.0 --fire_steps 80 --seed 102 --init "$WORK/wca_T036.ckpt" --out "$WORK/wca_N1000_T031"
    "$WORK/analyze_glass" --traj "$WORK/wca_N1000_T031.bin" --t_a 30 --t_pers 60 --out "$WORK/wca_N1000_T031.json"
    "$WORK/sim_glass" --model lj_ka21 --N 1002 --T 0.62 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed 301 --out "$WORK/lj21_N1002_T062"
    "$WORK/analyze_glass" --traj "$WORK/lj21_N1002_T062.bin" --t_a 15 --t_pers 30 --out "$WORK/lj21_N1002_T062.json"
    echo "=== 3. Verify saved summary data & identity closure ==="
    python3 "$DIR/summarize.py"
    exit 0
fi

echo "=== Full Campaign: WCA-KA 80:20 (T=0.36, 0.31, 0.285, 0.265) ==="
"$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.36  --t_eq 300  --t_prod 800  --dt_samp 1.0 --fire_steps 80 --seed 101 --save_ckpt "$WORK/wca_T036.ckpt"  --out "$WORK/wca_N1000_T036"
"$WORK/analyze_glass" --traj "$WORK/wca_N1000_T036.bin"  --t_a 15 --t_pers 30  --out "$WORK/wca_N1000_T036.json"
"$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.31  --t_eq 1200 --t_prod 2000 --dt_samp 2.0 --fire_steps 80 --seed 102 --init "$WORK/wca_T036.ckpt"  --save_ckpt "$WORK/wca_T031.ckpt"  --out "$WORK/wca_N1000_T031"
"$WORK/analyze_glass" --traj "$WORK/wca_N1000_T031.bin"  --t_a 30 --t_pers 60  --out "$WORK/wca_N1000_T031.json"
"$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.285 --t_eq 3000 --t_prod 4000 --dt_samp 2.0 --fire_steps 80 --seed 103 --init "$WORK/wca_T031.ckpt"  --save_ckpt "$WORK/wca_T0285.ckpt" --out "$WORK/wca_N1000_T0285"
"$WORK/analyze_glass" --traj "$WORK/wca_N1000_T0285.bin" --t_a 50 --t_pers 100 --out "$WORK/wca_N1000_T0285.json"
"$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.265 --t_eq 6000 --t_prod 6000 --dt_samp 4.0 --fire_steps 80 --seed 104 --init "$WORK/wca_T0285.ckpt" --save_ckpt "$WORK/wca_T0265.ckpt" --out "$WORK/wca_N1000_T0265"
"$WORK/analyze_glass" --traj "$WORK/wca_N1000_T0265.bin" --t_a 80 --t_pers 160 --out "$WORK/wca_N1000_T0265.json"

echo "=== Full Campaign: LJ-KA 80:20 (T=1.50, 0.52, 0.455, 0.43) ==="
"$WORK/sim_glass" --model lj_ka8020 --N 1000 --T 1.50  --t_eq 50   --t_prod 200  --dt_samp 1.0 --fire_steps 80 --seed 601 --out "$WORK/lj80_N1000_T150"
"$WORK/analyze_glass" --traj "$WORK/lj80_N1000_T150.bin"  --t_a 10 --t_pers 20  --out "$WORK/lj80_N1000_T150.json"
"$WORK/sim_glass" --model lj_ka8020 --N 1000 --T 0.52  --t_eq 300  --t_prod 800  --dt_samp 1.0 --fire_steps 80 --seed 201 --save_ckpt "$WORK/lj80_T052.ckpt"  --out "$WORK/lj80_N1000_T052"
"$WORK/analyze_glass" --traj "$WORK/lj80_N1000_T052.bin"  --t_a 15 --t_pers 30  --out "$WORK/lj80_N1000_T052.json"
"$WORK/sim_glass" --model lj_ka8020 --N 1000 --T 0.455 --t_eq 1000 --t_prod 1800 --dt_samp 2.0 --fire_steps 80 --seed 202 --init "$WORK/lj80_T052.ckpt"  --save_ckpt "$WORK/lj80_T0455.ckpt" --out "$WORK/lj80_N1000_T0455"
"$WORK/analyze_glass" --traj "$WORK/lj80_N1000_T0455.bin" --t_a 30 --t_pers 60  --out "$WORK/lj80_N1000_T0455.json"
"$WORK/sim_glass" --model lj_ka8020 --N 1000 --T 0.43  --t_eq 2000 --t_prod 3000 --dt_samp 2.0 --fire_steps 80 --seed 203 --init "$WORK/lj80_T0455.ckpt" --save_ckpt "$WORK/lj80_T043.ckpt"  --out "$WORK/lj80_N1000_T043"
"$WORK/analyze_glass" --traj "$WORK/lj80_N1000_T043.bin"  --t_a 50 --t_pers 100 --out "$WORK/lj80_N1000_T043.json"

echo "=== Full Campaign: LJ-KA 2:1 (T=0.62, 0.55, 0.525) ==="
"$WORK/sim_glass" --model lj_ka21 --N 1002 --T 0.62  --t_eq 300  --t_prod 800  --dt_samp 1.0 --fire_steps 80 --seed 301 --save_ckpt "$WORK/lj21_T062.ckpt"  --out "$WORK/lj21_N1002_T062"
"$WORK/analyze_glass" --traj "$WORK/lj21_N1002_T062.bin"  --t_a 15 --t_pers 30  --out "$WORK/lj21_N1002_T062.json"
"$WORK/sim_glass" --model lj_ka21 --N 1002 --T 0.55  --t_eq 1000 --t_prod 1800 --dt_samp 2.0 --fire_steps 80 --seed 302 --init "$WORK/lj21_T062.ckpt"  --save_ckpt "$WORK/lj21_T055.ckpt"  --out "$WORK/lj21_N1002_T055"
"$WORK/analyze_glass" --traj "$WORK/lj21_N1002_T055.bin"  --t_a 30 --t_pers 60  --out "$WORK/lj21_N1002_T055.json"
"$WORK/sim_glass" --model lj_ka21 --N 1002 --T 0.525 --t_eq 2000 --t_prod 3000 --dt_samp 4.0 --fire_steps 80 --seed 303 --init "$WORK/lj21_T055.ckpt"  --save_ckpt "$WORK/lj21_T0525.ckpt" --out "$WORK/lj21_N1002_T0525"
"$WORK/analyze_glass" --traj "$WORK/lj21_N1002_T0525.bin" --t_a 50 --t_pers 100 --out "$WORK/lj21_N1002_T0525.json"

echo "=== Convergence Suite (N=2000, 4000; dt=0.0025; FIRE 400 vs 80) ==="
"$WORK/sim_glass" --model wca_ka8020 --N 2000 --T 0.31 --t_eq 1200 --t_prod 2000 --dt_samp 2.0 --fire_steps 80 --seed 401 --out "$WORK/wca_N2000_T031"
"$WORK/analyze_glass" --traj "$WORK/wca_N2000_T031.bin" --t_a 30 --t_pers 60 --tau_crr 150 --out "$WORK/wca_N2000_T031_tau150.json"
"$WORK/sim_glass" --model wca_ka8020 --N 4000 --T 0.31 --t_eq 1200 --t_prod 1800 --dt_samp 2.0 --fire_steps 80 --seed 402 --out "$WORK/wca_N4000_T031"
"$WORK/analyze_glass" --traj "$WORK/wca_N4000_T031.bin" --t_a 30 --t_pers 60 --tau_crr 150 --out "$WORK/wca_N4000_T031_tau150.json"
"$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.31 --dt 0.0025 --t_eq 1200 --t_prod 2000 --dt_samp 2.0 --fire_steps 80 --seed 501 --init "$WORK/wca_T031.ckpt" --out "$WORK/wca_N1000_T031_dt0025"
"$WORK/analyze_glass" --traj "$WORK/wca_N1000_T031_dt0025.bin" --t_a 30 --t_pers 60 --out "$WORK/wca_N1000_T031_dt0025.json"
"$WORK/sim_glass" --model lj_ka8020 --N 2000 --T 0.52 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed 502 --out "$WORK/lj80_N2000_T052"
"$WORK/analyze_glass" --traj "$WORK/lj80_N2000_T052.bin" --t_a 15 --t_pers 30 --out "$WORK/lj80_N2000_T052.json"
"$WORK/sim_glass" --model lj_ka21 --N 2001 --T 0.62 --t_eq 250 --t_prod 600 --dt_samp 1.0 --fire_steps 80 --seed 602 --out "$WORK/lj21_N2001_T062"
"$WORK/analyze_glass" --traj "$WORK/lj21_N2001_T062.bin" --t_a 15 --t_pers 30 --out "$WORK/lj21_N2001_T062.json"
python3 "$DIR/summarize.py"
