#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 "$DIR/crust_params.py"
python3 "$DIR/run_benchmarks_and_convergence.py"
python3 "$DIR/run_phase_diagram.py"
python3 "$DIR/run_inner_crust_and_relaxation.py"
python3 "$DIR/patch_extra.py"
python3 "$DIR/run_schur_audit.py"
