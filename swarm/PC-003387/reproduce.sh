#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
echo "Reproducing PC-003387 from ${SCRIPT_DIR} (single-threaded, offline data in data/)"

# 1. Systematic common-input scan (347 prescriptions x 3 orders = 1,041 evaluations)
python3 "${SCRIPT_DIR}/run_scan.py"

# 2. LEP/SLD thrust alpha_s(m_Z) (and Omega_1) fits across passing & contrasting failing prescriptions
#    Note: full Direct + Laplace + SCET fit run takes ~25-30 min single-threaded.
python3 "${SCRIPT_DIR}/run_fits.py"

# 3. Convergence tables (Hankel, mpmath 40-digit LL, FD step, smooth vs raw f_3, Theorem 1, unitarity) & Figs. 1-3
python3 "${SCRIPT_DIR}/run_diagnostics.py"

echo "Done. Outputs written to ${SCRIPT_DIR}/data/ and ${SCRIPT_DIR}/figs/."
