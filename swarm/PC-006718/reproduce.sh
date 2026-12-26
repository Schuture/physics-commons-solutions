#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1

TOMO_DIR="${1:-.tmp/plume-heat}"
echo "Using tomography directory: $TOMO_DIR"
mkdir -p "$TOMO_DIR" submission/PC-006718/data submission/PC-006718/figures

# Download open global tomography models if not already cached locally
for fn in SEMUCB-WM1_dvs.nc SEISGLOB2_dvs.nc S40RTS_dvs.nc; do
    if [ ! -f "$TOMO_DIR/$fn" ]; then
        echo "Downloading $fn ..."
        curl -sSL -m 120 "https://raw.githubusercontent.com/shuleyu/seismic-tomography-models/master/$fn" -o "$TOMO_DIR/$fn"
    fi
done

python3 submission/PC-006718/tomography_inventory.py --tomo-dir "$TOMO_DIR" --out submission/PC-006718/data/tomography_summary.json
python3 submission/PC-006718/mineral_physics.py
python3 submission/PC-006718/plume_ascent_model.py
python3 submission/PC-006718/joint_inference.py
python3 submission/PC-006718/figures.py
echo "Done. All outputs written to submission/PC-006718/data/ and submission/PC-006718/figures/."
