#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"

echo "[1/7] baikov_intersection.py self-tests"
python3 -u submission/PC-007747/baikov_intersection.py

echo "[2/7] 01_baikov_derivation.py"
python3 -u submission/PC-007747/01_baikov_derivation.py

echo "[3/7] 02_four_point_double_box.py"
python3 -u submission/PC-007747/02_four_point_double_box.py

echo "[4/7] 03_five_point_pentabox.py"
python3 -u submission/PC-007747/03_five_point_pentabox.py

echo "[5/7] 04_subsectors_and_4d_limit.py"
python3 -u submission/PC-007747/04_subsectors_and_4d_limit.py

echo "[6/7] 05_symbolic_proofs_and_4d.py"
python3 -u submission/PC-007747/05_symbolic_proofs_and_4d.py

echo "[7/7] 06_1m_dbox_56_57_58.py + 07_independent_checks.py"
python3 -u submission/PC-007747/06_1m_dbox_56_57_58.py
python3 -u submission/PC-007747/07_independent_checks.py

echo "ALL PC-007747 SCRIPTS PASSED!"
