#!/usr/bin/env bash
# Reproduction script for PC-005117 (oxide exsolution & early geodynamo)
# Runs within <= 2 CPU cores (<4 GB RAM). Set PC5117_WORKERS=1 for 1 core.
#
# Usage:
#   bash submission/reproduce.sh
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export PC5117_WORKERS="${PC5117_WORKERS:-2}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
echo "Running unified PC-005117 suite (benchmarks, archetypes, mass-consistent rates, 3D phase grid, sensitivities, transport PDE, direct coupled-ODE MC N=1000, convergence, fig1-fig4)..."
python3 "$SCRIPT_DIR/run_all.py"
echo "Running independent audit & extended coupled-ODE MC suite (verify_suite.py)..."
python3 "$SCRIPT_DIR/verify_suite.py"
