#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUTDIR="${1:-${SCRIPT_DIR}/data}"
WORKERS="${WORKERS:-1}"
BIN="${SCRIPT_DIR}/tep_sim_v3"
mkdir -p "${OUTDIR}"

echo "[1/5] Compiling tep_sim.cpp (C++17, -O3, single-threaded)..."
g++ -O3 -std=c++17 -march=native "${SCRIPT_DIR}/tep_sim.cpp" -o "${BIN}"

echo "[2/5] Running analytical trap reference & Eshelby kernel diagnostics..."
python3 "${SCRIPT_DIR}/theory_and_validate.py" > "${OUTDIR}/theory_kernel_diagnostics.txt"

echo "[3/5] Running independent Python MC vs C++ Gillespie cross-check (L=16, ob_avg)..."
python3 "${SCRIPT_DIR}/mc_cross_check.py" --bin "${BIN}" --out "${OUTDIR}/mc_vs_kmc.json"

echo "[4/5] Running equilibrated L=64 ob_avg production & burn-in doubling checks..."
python3 "${SCRIPT_DIR}/run_equilibrated.py" --bin "${BIN}" --outdir "${OUTDIR}" --group all --workers "${WORKERS}"

echo "[5/5] Building summary JSON, tables, and figures..."
python3 "${SCRIPT_DIR}/build_summary.py"
python3 "${SCRIPT_DIR}/make_figures.py"
echo "Done! Outputs in ${OUTDIR} and ${SCRIPT_DIR}/figures/"
