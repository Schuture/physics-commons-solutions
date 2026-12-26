#!/usr/bin/env bash
# Reproduction script for PC-005117 (oxide exsolution & early geodynamo)
# Runs strictly on 1 CPU core (<4 GB RAM).
#
# Usage:
#   bash submission/PC-005117/reproduce.sh
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
echo "Running unified PC-005117 suite (benchmarks, archetypes, 3D phase grid, sensitivities, transport PDE, 2D onset-aware MC, convergence, fig1-fig4)..."
python3 "$SCRIPT_DIR/run_all.py"
