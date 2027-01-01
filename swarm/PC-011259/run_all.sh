#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

OUT_BIN_DIR="${UF23_BIN_DIR:-${SCRIPT_DIR}/.uf23_cache}"
export UF23_BIN_DIR="$OUT_BIN_DIR"
mkdir -p "$OUT_BIN_DIR" "${SCRIPT_DIR}/outputs" "${SCRIPT_DIR}/figures"

echo "[1/4] Validating UHECR mixed-nuclear propagator (CZS92 BH, GZK, GDR, conservation, grid conv)..."
python3 "${SCRIPT_DIR}/uhecr_prop.py"

echo "[2/4] Compiling & unit-testing UF23 C++ RK4 Liouville backtracker..."
g++ -O3 -std=c++17 "${SCRIPT_DIR}/uf23_backtrack.cc" "${SCRIPT_DIR}/uf23_src/UF23Field.cc" \
    -o "${OUT_BIN_DIR}/uf23_backtrack" -I"${SCRIPT_DIR}/uf23_src"
"${OUT_BIN_DIR}/uf23_backtrack" --test

echo "[3/4] Generating UF23 deflection maps (all 8 models, N_pix=3072, ds=0.1 kpc, R_GAL=30 kpc)..."
RGRID="1.5 2.0 3.0 5.0 7.0 10.0 15.0 20.0 30.0 50.0 100.0"
for M in base twistX expX spur neCL cre10 synCG nebCor; do
    if [ ! -s "${OUT_BIN_DIR}/uf23_${M}_3072.bin" ]; then
        "${OUT_BIN_DIR}/uf23_backtrack" "$M" 3072 0.1 "${OUT_BIN_DIR}/uf23_${M}_3072.bin" $RGRID
    else
        echo "  (cached) ${OUT_BIN_DIR}/uf23_${M}_3072.bin"
    fi
done
# Angular-resolution convergence maps for UF23::base
for NP in 768 12288; do
    if [ ! -s "${OUT_BIN_DIR}/uf23_base_${NP}.bin" ]; then
        "${OUT_BIN_DIR}/uf23_backtrack" base "$NP" 0.1 "${OUT_BIN_DIR}/uf23_base_${NP}.bin" $RGRID
    else
        echo "  (cached) ${OUT_BIN_DIR}/uf23_base_${NP}.bin"
    fi
done

echo "[4/4] Running joint spectrum + Xmax + 19-yr 3D dipole analysis..."
python3 "${SCRIPT_DIR}/analyze_pc011259.py"
echo "PC-011259 REPRODUCTION COMPLETE."
