#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$DIR/data"

echo "[1/5] Compiling C Langevin simulators..."
gcc -O3 -march=native "$DIR/sim1d_langevin.c" -lm -o "$DIR/sim1d_langevin"
gcc -O3 -march=native "$DIR/sim_nd_langevin.c" -lm -o "$DIR/sim_nd_langevin"

echo "[2/5] Exact symbolic Wick & M=1 Bessel checks..."
python3 "$DIR/wick_check.py" > "$DIR/data/wick_check.txt"

echo "[3/5] Exact analytic tables & M=1 non-perturbative quadrature..."
python3 "$DIR/analytic_tables.py" > "$DIR/data/analytic_tables.txt"

echo "[4/5] Control-variate Hubbard-Stratonovich checks (1D, 2D, 3D)..."
python3 "$DIR/hs_verify_1d.py" > "$DIR/data/hs_verify_1d.txt"
python3 "$DIR/hs_verify_nd.py" > "$DIR/data/hs_verify_nd.txt"

echo "[5/5] Independent particle-space canonical Langevin checks (1D convergence + pot-indep + 2D + 3D)..."
# 1D non-perturbative M=1, N=10 (dt convergence)
"$DIR/sim1d_langevin" 10 1 1e-4 0 200 2000 30 0.015 0.05 111 5 > "$DIR/data/lang_1d_N10_M1.dat"
# 1D chi ~ 0.10 convergence: potential shape (pot=0,1,2), eps_t (4e-3,1e-3,2.5e-4), dt halved, N=20,40,80
"$DIR/sim1d_langevin" 40 4 4e-3 1 200 500 25 0.008 0.05 301 14 > "$DIR/data/lang_1d_N40_M4_e4e-3.dat"
"$DIR/sim1d_langevin" 40 4 1e-3 1 200 1000 25 0.008 0.05 302 14 > "$DIR/data/lang_1d_N40_M4_pot1.dat"
"$DIR/sim1d_langevin" 40 4 1e-3 1 200 1000 50 0.004 0.05 303 14 > "$DIR/data/lang_1d_N40_M4_dt2.dat"
"$DIR/sim1d_langevin" 40 4 1e-3 0 200 1000 25 0.008 0.05 304 14 > "$DIR/data/lang_1d_N40_M4_pot0.dat"
"$DIR/sim1d_langevin" 40 4 1e-3 2 200 1000 25 0.008 0.05 305 14 > "$DIR/data/lang_1d_N40_M4_pot2.dat"
"$DIR/sim1d_langevin" 40 4 2.5e-4 1 200 1000 40 0.008 0.05 306 14 > "$DIR/data/lang_1d_N40_M4_e2.5e-4.dat"
"$DIR/sim1d_langevin" 20 2 5e-4 1 200 1000 30 0.015 0.05 307 8 > "$DIR/data/lang_1d_N20_M2.dat"
"$DIR/sim1d_langevin" 80 8 1e-3 1 150 500 20 0.003 0.05 308 26 > "$DIR/data/lang_1d_N80_M8.dat"
# 2D and 3D particle-space canonical Langevin checks
"$DIR/sim_nd_langevin" 2 20 2 18 5e-4 1 200 500 20 0.015 0.05 1001 > "$DIR/data/lang_2d_N20_M4.dat"
"$DIR/sim_nd_langevin" 2 90 10 50 1e-3 1 80 150 15 0.004 0.05 1002 > "$DIR/data/lang_2d_N90_M18.dat"
"$DIR/sim_nd_langevin" 3 45 3 18 1e-3 1 80 200 15 0.008 0.05 1003 > "$DIR/data/lang_3d_N45_M13.dat"
python3 "$DIR/summarize_langevin.py" > "$DIR/data/langevin_summary.txt"

echo "Done! All outputs in $DIR/data/"
