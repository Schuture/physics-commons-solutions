#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SUBDIR="submission/PC-004967"
TMPDIR=".tmp/PC-004967"
OUTDIR="${1:-${SUBDIR}/data}"
mkdir -p "${TMPDIR}" "${OUTDIR}"

echo "[1/5] Compiling tep_sim.cpp (C++17, -O3, single-threaded)..."
g++ -O3 -std=c++17 -march=native "${SUBDIR}/tep_sim.cpp" -o "${TMPDIR}/tep_sim_v2"

echo "[2/5] Running analytical trap reference & Eshelby kernel diagnostics..."
python3 "${SUBDIR}/theory_and_validate.py" > "${OUTDIR}/theory_kernel_diagnostics.txt"

echo "[3/5] Running independent Python MC vs C++ Gillespie cross-check (L=16)..."
python3 "${SUBDIR}/mc_cross_check.py"

echo "[4/5] Running production simulation batches (L=64 main + L=16,32,64,128 FSS + long/aging audits)..."
for B in 1 2 3; do
    python3 "${SUBDIR}/run_prod.py" --bin "${TMPDIR}/tep_sim_v2" --outdir "${OUTDIR}" --batch "${B}"
done

echo "[5/5] Building summary JSON and figures..."
python3 "${SUBDIR}/build_summary.py"
python3 "${SUBDIR}/make_figures.py"
echo "Done! Outputs in ${OUTDIR} and ${SUBDIR}/figures/"
