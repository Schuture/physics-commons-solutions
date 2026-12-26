#!/usr/bin/env bash
# Reproduction script for PC-001346:
# "Reconciling finite-dimensional RFOT and random-field Ising mappings with a
#  zero-temperature 2D Kauzmann critical point"
#
# Usage:
#   bash submission/PC-001346/code/reproduce.sh quick   (~2 min, verifies all key numbers & unit tests)
#   bash submission/PC-001346/code/reproduce.sh full    (~35 min on 1 core, regenerates all datasets)

set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

MODE="${1:-quick}"
CODE_DIR="submission/PC-001346/code"
BUILD_DIR=".tmp/PC-001346/repro_build"
OUT_DIR=".tmp/PC-001346/repro_out"
mkdir -p "$BUILD_DIR" "$OUT_DIR"

echo "[1/4] Compiling C++17 -O3 codes..."
g++ -O3 -march=native -std=c++17 "$CODE_DIR/ka2d_sim.cpp"     -o "$BUILD_DIR/ka2d_sim"
g++ -O3 -march=native -std=c++17 "$CODE_DIR/ka2d_large.cpp"   -o "$BUILD_DIR/ka2d_large"
g++ -O3 -march=native -std=c++17 "$CODE_DIR/ka2d_probes.cpp"  -o "$BUILD_DIR/ka2d_probes"
g++ -O3 -march=native -std=c++17 "$CODE_DIR/stevenson_2d.cpp" -o "$BUILD_DIR/stevenson_2d"
g++ -O3 -march=native -std=c++17 "$CODE_DIR/rfim2d.cpp"       -o "$BUILD_DIR/rfim2d"

echo "[2/4] Running KA2D energy/force/Hessian finite-difference unit tests..."
"$BUILD_DIR/ka2d_sim" test

echo "[3/4] Checking exact 2D RFIM Imry-Ma ground-state solver (Dinic max-flow)..."
"$BUILD_DIR/rfim2d" maxflow 32 sq 1.0 0.0 100 42
"$BUILD_DIR/rfim2d" maxflow 64 tri 1.85 0.0 100 4364
"$BUILD_DIR/rfim2d" maxflow 64 tri 1.85 0.25 100 4364

echo "[4/4] Checking ergodic finite-T effective 2D RFIM+RBIM+BCTT18 MC (0D benchmark + L=14 coexistence H=0)..."
"$BUILD_DIR/rfim2d" mc 6  tri 1.5323 0.3831 0.0 0.3449 0.00 0.00 100 400 1000 7706
"$BUILD_DIR/rfim2d" mc 14 tri 1.24   0.31   0.0 0.30   0.00 0.00 20  400 1000 9214
"$BUILD_DIR/rfim2d" mc 14 tri 1.24   0.31   0.0 0.30   0.05 0.15 20  400 1000 9214
"$BUILD_DIR/rfim2d" mc 14 tri 1.24   0.00   0.0 2.728  0.00 0.00 20  400 1000 9214

if [ "$MODE" = "quick" ]; then
    echo "[quick] Verifying exact KA2D high-T TI + short PT + bulk-matched slab + S_ee(k) + Stevenson 2D + master_analysis..."
    "$BUILD_DIR/ka2d_sim" highT 33 7001 1000 3000 "$OUT_DIR/highT_N33.dat"
    "$BUILD_DIR/ka2d_large" pt 176 3101 2000 6000 100 "$OUT_DIR/pt_N176" 0.35,0.23,0.148,0.120
    "$BUILD_DIR/ka2d_large" shh 176 0.148 "$OUT_DIR/pt_N176_T0.1480.bin" 20
    "$BUILD_DIR/ka2d_large" slab 176 "$OUT_DIR/pt_N176_T0.1200.bin" 5 0.120 2.6 42
    "$BUILD_DIR/stevenson_2d" 176 0.148 "$OUT_DIR/pt_N176_T0.1480.bin" -13.70 10 stev
    python3 "$CODE_DIR/master_analysis.py" > "$OUT_DIR/master_analysis.log"
    echo "QUICK REPRODUCTION COMPLETE."
    exit 0
fi

echo "[full] Running full production sweep (all sizes & disorder realizations)..."
TLAD="0.256,0.229,0.205,0.183,0.164,0.148,0.134,0.122,0.111"
for N in 33 44 55; do
    "$BUILD_DIR/ka2d_sim" highT $N 7101 2000 8000 "$OUT_DIR/highT_N${N}.dat"
    for run in A B; do
        if [ "$run" = "A" ]; then seed=$((3101 + N*10)); else seed=$((4202 + N*10)); fi
        "$BUILD_DIR/ka2d_sim" pt $N $seed 25000 75000 50 "$OUT_DIR/pt_N${N}_${run}" "$TLAD"
        "$BUILD_DIR/ka2d_sim" pa $N $((seed+500)) "$OUT_DIR/pt_N${N}_${run}_T0.1110.bin" 0.111 20 "$OUT_DIR/pa_N${N}_${run}"
    done
done
for N in 176 352 704; do
    "$BUILD_DIR/ka2d_large" pt $N $((3000+N)) 6000 18000 100 "$OUT_DIR/pt_N${N}" 0.35,0.23,0.168,0.148,0.132,0.120
    "$BUILD_DIR/ka2d_large" shh $N 0.120 "$OUT_DIR/pt_N${N}_T0.1200.bin" 30
    "$BUILD_DIR/ka2d_large" slab $N "$OUT_DIR/pt_N${N}_T0.1200.bin" 15 0.120 2.6 42
done
echo "FULL REPRODUCTION COMPLETE."
