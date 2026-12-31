#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR"

# 1. Compile 2D and 3D AQS simulators and run exact analytical vs finite-difference self-tests
gcc -O3 -march=native -DDIM=2 aqs_x1.c -lm -o aqs_x1_2d
gcc -O3 -march=native -DDIM=3 aqs_x1.c -lm -o aqs_x1_3d
./aqs_x1_2d --self-test --pot 0 --rho 1.0 --Tp 0.5
./aqs_x1_2d --self-test --pot 3 --rho 1.25 --Tp 0.05
./aqs_x1_3d --self-test --pot 0 --rho 1.0 --Tp 0.5

# 2. Reproduce full statistical analysis, tables, and figures from packaged data/
python3 master_report.py .

# 3. Optional quick spot-check (exact deterministic RNG seed matches packaged data)
if [[ "${1:-}" == "--spot" ]]; then
  echo "=== Deterministic spot-check: equilibrated 2D IPL Tp=0.50 N=64 first 5 samples ==="
  ./aqs_x1_2d --N 64 --pot 0 --rho 1.0 --Tp 0.50 --mc-sweeps 3000 --mc-fast 1 --pre-eq 1 --swap 1 \
    --samples 5 --seed 5001 --ftol 1e-8 --btol-rel 1e-2 --h0 1.033829e-03 --xmax 0.258500 --check-every 6 \
    | awk '!/^#/{if(++c<=6) print}'
  echo "--- Packaged reference ---"
  awk '!/^#/{print; if(++c==6) exit}' data/2d_ipl_Tp050_N64_p1.dat
fi
