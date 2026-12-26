#!/usr/bin/env bash
set -euo pipefail

# Single-core reproducible pipeline for PC-012976
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
OUT_DIR="${ROOT_DIR}/.tmp/cirrus"
mkdir -p "${OUT_DIR}" "${SCRIPT_DIR}/figures" "${SCRIPT_DIR}/data"

echo "[1/5] Compiling cirrus_parcel.c -> libcirrus.so"
gcc -O3 -shared -fPIC -Wall -Wextra -Wno-unused-function \
    -o "${SCRIPT_DIR}/libcirrus.so" "${SCRIPT_DIR}/cirrus_parcel.c" -lm

echo "[2/5] Running radiative transfer self-test"
python3 -u "${SCRIPT_DIR}/radiative_forcing.py"

echo "[3/5] Running validation suite (KL02, Karcher 2026 TTL, wave stats, Beer 2024 const-w)"
python3 -u "${SCRIPT_DIR}/validate_model.py"

echo "[4/6] Running full global 11-regime cirrus study"
python3 -u "${SCRIPT_DIR}/run_global_study.py" --mode full --n_a 200 --n_b 250 --n_occ 200 --nr 160 --out "${OUT_DIR}/study_results.json"

echo "[5/6] Running Beer 2024 broad-INP reconciliation and matched-tau_int ablation"
python3 -u "${SCRIPT_DIR}/beer_reconcile.py" --out "${OUT_DIR}/beer_reconcile.json" --n_samp 150
python3 -u "${SCRIPT_DIR}/matched_tau_ablation.py" --out "${OUT_DIR}/matched_tau.json" --n_ens 250

echo "[6/6] Running convergence suites, RT sensitivity, and generating figures"
python3 -u "${SCRIPT_DIR}/run_active_conv.py" --out "${OUT_DIR}/convergence_hom.json"
python3 -u "${SCRIPT_DIR}/convergence_and_plots.py" --task all \
    --lib "${SCRIPT_DIR}/libcirrus.so" \
    --val "${OUT_DIR}/validation.json" \
    --study "${OUT_DIR}/study_results.json" \
    --conv "${OUT_DIR}/convergence.json" \
    --rt "${OUT_DIR}/rt_sensitivity.json" \
    --figs "${SCRIPT_DIR}/figures"

echo "Done. Results in ${OUT_DIR} and figures in ${SCRIPT_DIR}/figures."
