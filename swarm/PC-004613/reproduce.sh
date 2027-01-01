#!/usr/bin/env bash
set -euo pipefail
# Reproduce PC-004613 analysis, synthetic SDE controls, and validation checks.
# Usage:
#   bash reproduce.sh --offline   # fast (<25 s, 1 core): runs SymPy RG check, compiles C solvers & runs analytical benchmarks,
#                                 # runs synthetic white-vs-colored SDE controls, and reproduces results_summary.json strictly from data/
#   bash reproduce.sh             # same as --offline (full PDE/RFT regeneration commands are documented in solution.md §6)

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR"

echo "[1/4] Running exact SymPy MSRJD/RG derivation..."
python3 sympy_rg_check.py > /dev/null

echo "[2/4] Compiling C solvers (gcc -O3 -march=native -Wall -Wextra) and running analytical validation benchmarks..."
BUILD_DIR="${TMPDIR:-/tmp}/pc004613_repro_$$"
mkdir -p "$BUILD_DIR"
trap 'rm -rf "$BUILD_DIR"' EXIT
FFTW_LIB="-lfftw3"
if ! ldconfig -p 2>/dev/null | grep -q 'libfftw3\.so ' && [ -f /lib/x86_64-linux-gnu/libfftw3.so.3 ]; then
  FFTW_LIB="/lib/x86_64-linux-gnu/libfftw3.so.3"
elif [ -f /usr/lib/x86_64-linux-gnu/libfftw3.so.3 ] && ! [ -f /usr/lib/x86_64-linux-gnu/libfftw3.so ]; then
  FFTW_LIB="/usr/lib/x86_64-linux-gnu/libfftw3.so.3"
fi
gcc -O3 -march=native -Wall -Wextra waleffe4_sim.c $FFTW_LIB -lm -o "$BUILD_DIR/waleffe4_sim"
gcc -O3 -march=native -Wall -Wextra rft_dp.c       $FFTW_LIB -lm -o "$BUILD_DIR/rft_dp"

"$BUILD_DIR/waleffe4_sim" --test inviscid --Nx 32 --Nz 32 --Lx 16 --Lz 16 --dt 0.005  --t_total 2.0
"$BUILD_DIR/waleffe4_sim" --test inviscid --Nx 32 --Nz 32 --Lx 16 --Lz 16 --dt 0.0025 --t_total 2.0
"$BUILD_DIR/waleffe4_sim" --test laminar  --Nx 32 --Nz 32 --Lx 16 --Lz 16 --Re 70  --alpha 0.01 --dt 0.02 --t_total 100.0
"$BUILD_DIR/waleffe4_sim" --test laminar  --Nx 32 --Nz 32 --Lx 16 --Lz 16 --Re 130 --alpha 0.01 --dt 0.02 --t_total 100.0
"$BUILD_DIR/rft_dp" --test_det --L 32 --dx 1.0 --dt 0.02 --T 5.0 --r 0.25 --u 1.5 --q0 0.4
"$BUILD_DIR/rft_dp" --test_det --L 32 --dx 1.0 --dt 0.01 --T 5.0 --r 0.25 --u 1.5 --q0 0.4

echo "[3/4] Running live synthetic white-vs-colored SDE noise-separation controls..."
python3 analyze_noise_lags.py --synthetic_only --out data/synthetic_sde_controls.json

echo "[4/4] Running offline analysis compile_results.py --offline..."
python3 compile_results.py --offline
echo "PC-004613 OFFLINE REPRODUCTION COMPLETE."
