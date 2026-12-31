#!/usr/bin/env bash
# End-to-end reproduction script for PC-000545
# Run from anywhere: bash code/reproduce.sh
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"
CODE="$SCRIPT_DIR"
DATA="$BASE_DIR/data"
BUILD_DIR="${TMPDIR:-/tmp}/pc000545_build"
BIN="$BUILD_DIR/mc_rpm_ewald"
mkdir -p "$DATA" "$BUILD_DIR"

echo "[1/5] Exact Bulk MSA & OZ+HNC pole census + Cauchy Argument-Principle certification..."
python3 "$CODE/part1_bulk_oz_poles.py"

echo "[2/5] Compiling and running 3D Ewald Bulk MC (N=512, 1024, 2048)..."
g++ -O3 -march=native -std=c++17 "$CODE/mc_rpm_ewald.cpp" -o "$BIN" -lm
"$BIN" bulk 512  0.243705 4.0 1500 1500  5 101 "$DATA/mc_bulk_N512_low"
"$BIN" bulk 512  0.243705 4.0 2000 10000 5 102 "$DATA/mc_bulk_N512_high"
"$BIN" bulk 1024 0.243705 4.0 2000 6000  5 103 "$DATA/mc_bulk_N1024"
"$BIN" bulk 2048 0.243705 4.0 1000 2500  5 104 "$DATA/mc_bulk_N2048"

echo "[3/5] Running Baker et al. Prony-BIC vs SVD Matrix Pencil forensic audit..."
python3 "$CODE/part1_prony_audit.py"

echo "[4/5] Running Part 2 equilibrium slit cDFT, canonical trapping, eps_perp(D), and 3D EW3DC Slit MC..."
python3 "$CODE/part2_slit_confinement.py"
"$BIN" slit gc    80  50  10.0        5.0  4.0 -5.458 2000 8000 301 "$DATA/mc_slit_gc_L10_D5"
"$BIN" slit gc    116 86  10.0        8.0  4.0 -5.458 2000 8000 302 "$DATA/mc_slit_gc_L10_D8"
"$BIN" slit gc    188 158 10.0        14.0 4.0 -5.458 2000 8000 303 "$DATA/mc_slit_gc_L10_D14"
# Canonical trapped-salt runs (N/A = 2.240 at D=8 [21.7% vs GC MC], N/A = 1.620 at D=5 [20.4% vs GC MC], relative to D0=14a)
"$BIN" slit canon 127 97  10.0        8.0  4.0  0.0   2000 8000 304 "$DATA/mc_slit_trap15_L10_D8"
"$BIN" slit canon 96  66  10.0        5.0  4.0  0.0   2000 8000 305 "$DATA/mc_slit_trap15_L10_D5"
"$BIN" slit gc    160 100 14.14213562 5.0  4.0 -5.458 1500 5000 306 "$DATA/mc_slit_gc_L14_D5"
"$BIN" slit gc    320 200 20.0        5.0  4.0 -5.458 1200 3000 307 "$DATA/mc_slit_gc_L20_D5"

echo "[5/5] Running Part 3 non-equilibrium SFA/dSFA/CP-AFM relaxation dynamics..."
python3 "$CODE/part3_noneq_sfa_afm.py"

echo "ALL PC-000545 COMPUTATIONS COMPLETE."
