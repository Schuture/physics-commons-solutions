#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export PYTHONUSERBASE="${PYTHONUSERBASE:-$ROOT_DIR/.local}"
cd "$ROOT_DIR"

echo "[1/3] Running validation & published-benchmark calibration (arXiv:2308.00022, 2609.03434, 2609.02280)..."
python3 submission/PC-013799/validate_and_calibrate.py

echo "[2/3] Running systematic EIC / HERA / LHeC / FCC-eh kinematic-window scan..."
python3 submission/PC-013799/scan_eic_windows.py

echo "[3/3] Running exclusive Pythia 8.319 + FastJet 3.5.2 (anti-k_T) hadron/jet/fiducial-recoil study..."
python3 submission/PC-013799/pythia_fastjet_study.py

echo "All PC-013799 computations complete."
