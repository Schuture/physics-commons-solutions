#!/usr/bin/env bash
# Reproduce all verification tests and benchmark data for PC-007180
# Strictly 1 CPU core, <=3 GB RAM, all temp files inside .tmp/PC-007180.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export TMPDIR="${ROOT}/.tmp/PC-007180"
mkdir -p "${TMPDIR}" "${ROOT}/submission/PC-007180/data"

cd "${ROOT}"
echo "=== [1/6] Fock-space algebraic verification suite ==="
python3 -u submission/PC-007180/tests_verify.py

echo "=== [2/6] Model 2 (deformed pairing-plus-octupole, P^N P^pi) benchmarks (~18 min) ==="
python3 -u submission/PC-007180/run_exp_m2.py

echo "=== [3/6] Model 1 (3D spherical-basis, full P^N P^J_{KK} P^pi) benchmarks (~8 min) ==="
python3 -u submission/PC-007180/run_exp_m1.py

echo "=== [4/6] Independent direct collapse-theorem check (H_Z in Fock basis) ==="
python3 -u submission/PC-007180/check_collapse_direct.py

echo "=== [5/6] Model 2 odd-A fixed-M_z Schiff & nonzero-Q3 collapse checks ==="
python3 -u submission/PC-007180/verify_m2_odd_and_schiff.py

echo "=== [6/6] Model 1 balanced odd-A doublet & W<=3 kernel truncation check ==="
python3 -u submission/PC-007180/run_m1_odd_strong.py

echo "All PC-007180 checks and benchmarks complete."
