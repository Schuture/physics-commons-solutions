#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUTDIR="${1:-${SCRIPT_DIR}/data}"
BIN="${SCRIPT_DIR}/tep_sim_v2"
mkdir -p "${OUTDIR}"

echo "[1/5] Compiling tep_sim.cpp (C++17, -O3, single-threaded)..."
g++ -O3 -std=c++17 -march=native "${SCRIPT_DIR}/tep_sim.cpp" -o "${BIN}"

echo "[2/5] Running analytical trap reference & Eshelby kernel diagnostics..."
python3 "${SCRIPT_DIR}/theory_and_validate.py" > "${OUTDIR}/theory_kernel_diagnostics.txt"

echo "[3/5] Running independent Python MC vs C++ Gillespie cross-check (L=16)..."
python3 "${SCRIPT_DIR}/mc_cross_check.py" --bin "${BIN}" --out "${OUTDIR}/mc_vs_kmc.json"

echo "[4/5] Running equilibrated L=64 production & burn-in doubling checks..."
for G in S2_esh S4_esh S2_mf S4_mf; do
    python3 "${SCRIPT_DIR}/run_equilibrated.py" --bin "${BIN}" --outdir "${OUTDIR}" --group "${G}"
done

if [[ "${RUN_LEGACY_BATCHES:-0}" == "1" ]]; then
    echo "[4b/5] Running legacy baseline, FSS, long-L32, and aging batches..."
    for B in 1 2 3; do
        python3 "${SCRIPT_DIR}/run_prod.py" --bin "${BIN}" --outdir "${OUTDIR}" --batch "${B}"
    done
fi

echo "[5/5] Building summary JSON, tables, and figures..."
python3 "${SCRIPT_DIR}/build_summary.py"
python3 "${SCRIPT_DIR}/make_figures.py"
echo "Done! Outputs in ${OUTDIR} and ${SCRIPT_DIR}/figures/"
