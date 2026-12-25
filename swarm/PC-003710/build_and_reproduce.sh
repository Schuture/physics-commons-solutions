#!/usr/bin/env bash
set -euo pipefail
# Build and reproduce key PC-003710 checks (1 core per process).
# Full multi-seed dataset generation takes ~60 core-minutes; pass --full to also rerun 4^4 benchmarks.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="${SCRIPT_DIR}/../../.tmp/PC-003710_repro"
mkdir -p "${BUILD_DIR}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "=== 1. Exact SymPy algebraic verification (6/6 checks) ==="
python3 "${SCRIPT_DIR}/verify_kernel_algebra.py"

echo "=== 2. Compile su3_kcl.cpp ==="
g++ -O3 -march=native -std=c++17 -fopenmp "${SCRIPT_DIR}/su3_kcl.cpp" -o "${BUILD_DIR}/su3_kcl" -lopenblas

echo "=== 3. C++ self-test suite (37/37 PASS checks) ==="
"${BUILD_DIR}/su3_kcl" --mode selftest

echo "=== 4. Analyze archived run data in submission/PC-003710/data ==="
python3 "${SCRIPT_DIR}/analyze_runs.py" "${SCRIPT_DIR}/data"

if [[ "${1:-}" == "--full" ]]; then
  echo "=== 5. Sample 4^4 confined HMC + CL reproduction (beta=4.8, mq=0.1, mu=0.30) ==="
  "${BUILD_DIR}/su3_kcl" --mode hmc --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0.0 --hot \
    --therm 60 --steps 120 --hmc-md 6 --hmc-dt 0.045 --hmc-meas 2 --seed 101 \
    --save-cfg "${BUILD_DIR}/cfg_4x4_b48_mu0.bin" --out "${BUILD_DIR}/hmc_4x4_b48_mu0.csv"
  "${BUILD_DIR}/su3_kcl" --mode cl --kernel scalar --c1 0,0.20 --c2 0,-0.20 --c3 0.15,0 --c4 0.15,0 \
    --stepper rk2 --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0.30 \
    --load-cfg "${BUILD_DIR}/cfg_4x4_b48_mu0.bin" --therm 200 --therm-eps 2e-3 \
    --steps 1200 --eps 2e-3 --meas 10 --cool 10 --max-U 50 --seed 503 \
    --out "${BUILD_DIR}/w1_mu030_sc_poly.csv"
fi
