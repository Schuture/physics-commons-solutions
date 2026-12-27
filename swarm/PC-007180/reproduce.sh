#!/usr/bin/env bash
# Reproduce all verification tests and benchmark data for PC-007180
# Strictly 1 CPU core, <=3 GB RAM.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
mkdir -p "${SCRIPT_DIR}/data"

cd "${SCRIPT_DIR}"
echo "=== [1/6] Fock-space algebraic & constraint verification suite ==="
python3 -u tests_verify.py

echo "=== [2/6] Model 2 (deformed pairing-plus-octupole, P^N P^pi) benchmarks (~18 min) ==="
python3 -u run_exp_m2.py

echo "=== [3/6] Model 1 (3D spherical-basis, full P^N P^J_{KK} P^pi) benchmarks (~11 min) ==="
python3 -u run_exp_m1.py

echo "=== [4/6] Independent direct collapse-theorem check (H_Z in Fock basis) ==="
python3 -u check_collapse_direct.py

echo "=== [5/6] Model 2 odd-A fixed-M_z Schiff & nonzero-Q3 collapse checks ==="
python3 -u verify_m2_odd_and_schiff.py

echo "=== [6/6] Model 1 odd-A <Q10>=0 & (Q10, q3) dependence + W<=3 kernel check ==="
python3 -u run_m1_odd_strong.py

echo "All PC-007180 checks and benchmarks complete."
