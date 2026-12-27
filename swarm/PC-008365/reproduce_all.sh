#!/usr/bin/env bash
# Run from any working directory. One numerical process, one BLAS thread.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="${TMPDIR:-$PWD/.tmp}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$TMPDIR/pc008365-mpl}" MPLBACKEND=Agg
mkdir -p "$TMPDIR" "$MPLCONFIGDIR"

echo "[1/7] Benchmarks and discretization checks"
python3 -u run_benchmarks_and_convergence.py
echo "[2/7] Pressure, Shapley decomposition, strain, doping and Hund baseline"
python3 -u run_trajectories.py
echo "[3/7] Supplementary strain, lanthanide and doping calculations"
python3 -u run_supplement.py
echo "[4/7] Bulk peak refinement"
python3 -u run_peak_checks.py
echo "[5/7] Hund grid comparison for strain and the reference film"
python3 -u run_hund_check.py
echo "[6/7] Figures"
python3 -u make_figures.py
echo "[7/7] Numerical consistency checks"
python3 -u verify_revision.py --write
