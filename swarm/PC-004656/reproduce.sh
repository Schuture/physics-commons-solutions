#!/usr/bin/env bash
# reproduce.sh — Reproduces the PC-004656 simulations, extended analysis (including
# identically weighted equal-window & pooled prior-excitation nulls, species-stratified
# mobility nulls, pre-window motif persistence, and non-LFS zone controls), multi-seed
# ensembles, convergence checks, identity closures, and summary figures.
#
# Note on reproducibility: Because NVT molecular dynamics is chaotic, trajectories are
# statistically reproducible (ensemble means reproduce within independent-run standard errors)
# rather than bit-for-bit identical across different CPUs, compilers, or floating-point flags
# (especially -march=native / -ffast-math). Compile with SIM_IEEE=1 to disable -ffast-math.
#
# Usage:
#   bash reproduce.sh --quick   # ~5 min statistical verification (unit test + WCA T=0.36 + LJ21 T=0.62 + summarize.py)
#   bash reproduce.sh --full    # Full multi-seed ensemble campaign + convergence suite (~60 min on 2 cores)
set -euo pipefail

MODE="${1:---quick}"
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="${TMPDIR:-.tmp}/PC-004656/repro"
mkdir -p "$WORK"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [[ "${SIM_IEEE:-0}" == "1" ]]; then
    SIM_FLAGS="-O3 -march=native -fno-math-errno -fno-trapping-math -std=c++17"
else
    SIM_FLAGS="-O3 -march=native -ffast-math -funroll-loops -std=c++17"
fi

g++ $SIM_FLAGS "$DIR/sim_glass.cpp" -o "$WORK/sim_glass" -lm
g++ -O3 -march=native -fno-math-errno -fno-trapping-math -std=c++17 "$DIR/analyze_glass.cpp" -o "$WORK/analyze_glass" -lm

echo "=== 1. Synthetic TCC 11A Unit Test ==="
"$WORK/analyze_glass" --unit_test

if [[ "$MODE" == "--quick" ]]; then
    echo "=== 2. Quick statistical verification runs (WCA-KA 80:20 T=0.36 & LJ-KA 2:1 T=0.62) ==="
    "$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.36 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed 101 --out "$WORK/wca_T036_quick"
    "$WORK/analyze_glass" --traj "$WORK/wca_T036_quick.bin" --t_a 15 --t_pers 30 --tau_crr 30 --out "$WORK/wca_T036_quick.json"
    "$WORK/sim_glass" --model lj_ka21 --N 1002 --T 0.62 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed 301 --out "$WORK/lj21_T062_quick"
    "$WORK/analyze_glass" --traj "$WORK/lj21_T062_quick.bin" --t_a 15 --t_pers 30 --out "$WORK/lj21_T062_quick.json"
    echo "=== 3. Verify saved datasets, identity closures, ensemble statistics & figures ==="
    python3 "$DIR/summarize.py"
    exit 0
fi

echo "=== Full Multi-Seed Ensemble Campaign ==="
# Pair A: WCA-KA 80:20 T=0.36 (M=5) vs LJ-KA 80:20 T=0.52 (M=5)
idx=0
for seed in 101 111 121 131 141; do
    idx=$((idx + 1))
    "$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.36 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed "$seed" --save_ckpt "$WORK/wca_T036_s${idx}.ckpt" --out "$WORK/wca_T036_s${idx}"
    "$WORK/analyze_glass" --traj "$WORK/wca_T036_s${idx}.bin" --t_a 15 --t_pers 30 --tau_crr 30 --out "$WORK/wca_T036_s${idx}.json"
    rm -f "$WORK/wca_T036_s${idx}.bin"
done

idx=0
for seed in 201 211 221 231 241; do
    idx=$((idx + 1))
    "$WORK/sim_glass" --model lj_ka8020 --N 1000 --T 0.52 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed "$seed" --save_ckpt "$WORK/lj80_T052_s${idx}.ckpt" --out "$WORK/lj80_T052_s${idx}"
    "$WORK/analyze_glass" --traj "$WORK/lj80_T052_s${idx}.bin" --t_a 15 --t_pers 30 --tau_crr 30 --out "$WORK/lj80_T052_s${idx}.json"
    rm -f "$WORK/lj80_T052_s${idx}.bin"
done

# LJ-KA 2:1 T=0.62 (M=5)
idx=0
for seed in 301 311 321 331 341; do
    idx=$((idx + 1))
    "$WORK/sim_glass" --model lj_ka21 --N 1002 --T 0.62 --t_eq 300 --t_prod 800 --dt_samp 1.0 --fire_steps 80 --seed "$seed" --save_ckpt "$WORK/lj21_T062_s${idx}.ckpt" --out "$WORK/lj21_T062_s${idx}"
    "$WORK/analyze_glass" --traj "$WORK/lj21_T062_s${idx}.bin" --t_a 15 --t_pers 30 --out "$WORK/lj21_T062_s${idx}.json"
    "$WORK/analyze_glass" --traj "$WORK/lj21_T062_s${idx}.bin" --t_a 15 --t_pers 30 --tau_crr 37 --out "$WORK/lj21_T062_tau37_s${idx}.json"
    rm -f "$WORK/lj21_T062_s${idx}.bin"
done

# High-T normal liquid control: LJ-KA 80:20 T=1.50 (M=3)
idx=0
for seed in 601 611 621; do
    idx=$((idx + 1))
    "$WORK/sim_glass" --model lj_ka8020 --N 1000 --T 1.50 --t_eq 50 --t_prod 200 --dt_samp 1.0 --fire_steps 80 --seed "$seed" --out "$WORK/lj80_T150_s${idx}"
    "$WORK/analyze_glass" --traj "$WORK/lj80_T150_s${idx}.bin" --t_a 10 --t_pers 20 --out "$WORK/lj80_T150_s${idx}.json"
    rm -f "$WORK/lj80_T150_s${idx}.bin"
done

# Pair B: WCA-KA 80:20 T=0.31 (M=4) vs LJ-KA 80:20 T=0.455 (M=3)
idx=0
for seed in 102 112 122 132; do
    idx=$((idx + 1))
    "$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.31 --t_eq 1200 --t_prod 2000 --dt_samp 2.0 --fire_steps 80 --seed "$seed" --init "$WORK/wca_T036_s${idx}.ckpt" --save_ckpt "$WORK/wca_T031_s${idx}.ckpt" --out "$WORK/wca_T031_s${idx}"
    "$WORK/analyze_glass" --traj "$WORK/wca_T031_s${idx}.bin" --t_a 30 --t_pers 60 --out "$WORK/wca_T031_s${idx}.json"
    "$WORK/analyze_glass" --traj "$WORK/wca_T031_s${idx}.bin" --t_a 30 --t_pers 60 --tau_crr 100 --out "$WORK/wca_T031_tau100_s${idx}.json"
    rm -f "$WORK/wca_T031_s${idx}.bin"
done

idx=0
for seed in 202 212 222; do
    idx=$((idx + 1))
    "$WORK/sim_glass" --model lj_ka8020 --N 1000 --T 0.455 --t_eq 1000 --t_prod 1800 --dt_samp 2.0 --fire_steps 80 --seed "$seed" --init "$WORK/lj80_T052_s${idx}.ckpt" --out "$WORK/lj80_T0455_s${idx}"
    "$WORK/analyze_glass" --traj "$WORK/lj80_T0455_s${idx}.bin" --t_a 30 --t_pers 60 --out "$WORK/lj80_T0455_s${idx}.json"
    "$WORK/analyze_glass" --traj "$WORK/lj80_T0455_s${idx}.bin" --t_a 30 --t_pers 60 --tau_crr 100 --out "$WORK/lj80_T0455_tau100_s${idx}.json"
    rm -f "$WORK/lj80_T0455_s${idx}.bin"
done

# Deep T_MCT checks: WCA-KA 80:20 T=0.285 & LJ-KA 2:1 T=0.55
"$WORK/sim_glass" --model wca_ka8020 --N 1000 --T 0.285 --t_eq 3000 --t_prod 4000 --dt_samp 2.0 --fire_steps 80 --seed 103 --init "$WORK/wca_T031_s1.ckpt" --out "$WORK/wca_T0285_s1"
"$WORK/analyze_glass" --traj "$WORK/wca_T0285_s1.bin" --t_a 50 --t_pers 100 --out "$WORK/wca_T0285_s1.json"
"$WORK/analyze_glass" --traj "$WORK/wca_T0285_s1.bin" --t_a 50 --t_pers 100 --tau_crr 300 --out "$WORK/wca_T0285_tau300_s1.json"
rm -f "$WORK/wca_T0285_s1.bin"

"$WORK/sim_glass" --model lj_ka21 --N 1002 --T 0.55 --t_eq 1000 --t_prod 1800 --dt_samp 2.0 --fire_steps 80 --seed 302 --init "$WORK/lj21_T062_s1.ckpt" --out "$WORK/lj21_T055_s1"
"$WORK/analyze_glass" --traj "$WORK/lj21_T055_s1.bin" --t_a 30 --t_pers 60 --out "$WORK/lj21_T055_s1.json"
"$WORK/analyze_glass" --traj "$WORK/lj21_T055_s1.bin" --t_a 50 --t_pers 100 --tau_crr 300 --out "$WORK/lj21_T055_tau300_s1.json"
rm -f "$WORK/lj21_T055_s1.bin"

python3 "$DIR/summarize.py"
