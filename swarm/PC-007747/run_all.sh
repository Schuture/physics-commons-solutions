#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE

scripts=(
  baikov_intersection.py
  01_baikov_derivation.py
  02_four_point_double_box.py
  03_five_point_pentabox.py
  04_subsectors_and_4d_limit.py
  05_symbolic_proofs_and_4d.py
  06_1m_dbox_56_57_58.py
  07_independent_checks.py
  08_pentabox_match.py
  09_closed_paths.py
)
for script in "${scripts[@]}"; do
  echo "Running $script"
  python3 -u "$script"
done
echo "PC-007747 checks passed."
