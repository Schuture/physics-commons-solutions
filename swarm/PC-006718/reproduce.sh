#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TOMO_DIR="${1:-.tmp/plume-heat}"
echo "Using script directory: $SCRIPT_DIR"
echo "Using tomography directory: $TOMO_DIR"
mkdir -p "$TOMO_DIR" "$SCRIPT_DIR/data" "$SCRIPT_DIR/figures"

# Download open global tomography models if not already cached locally
for fn in SEMUCB-WM1_dvs.nc SEISGLOB2_dvs.nc S40RTS_dvs.nc; do
    if [ ! -f "$TOMO_DIR/$fn" ]; then
        echo "Downloading $fn ..."
        curl -sSL -m 120 "https://raw.githubusercontent.com/shuleyu/seismic-tomography-models/master/$fn" -o "$TOMO_DIR/$fn"
    fi
done

python3 "$SCRIPT_DIR/tomography_inventory.py" --tomo-dir "$TOMO_DIR" --out "$SCRIPT_DIR/data/tomography_summary.json"
python3 "$SCRIPT_DIR/mineral_physics.py"
python3 "$SCRIPT_DIR/plume_ascent_model.py"
python3 "$SCRIPT_DIR/joint_inference.py"
python3 "$SCRIPT_DIR/figures.py"
echo "Done. All outputs written to $SCRIPT_DIR/data/ and $SCRIPT_DIR/figures/."
