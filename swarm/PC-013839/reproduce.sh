#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA="$HERE/data"

if [[ "${1:-}" == "--fetch-data" ]]; then
    bash "$HERE/scripts/provenance/build_all_data.sh"
fi

REQ_FILES=(
    "obs_cloud_kernels4.nc"
    "reanalysis_sst_5deg.npz"
    "isccp_hgm_5deg.npz"
    "modis_nd_5deg.npz"
    "avhrr_aot_5deg.npz"
)
MISSING=0
for f in "${REQ_FILES[@]}"; do
    if [[ ! -f "$DATA/$f" ]]; then
        echo "ERROR: missing required data file: $DATA/$f" >&2
        MISSING=1
    fi
done
if [[ "$MISSING" -ne 0 ]]; then
    echo "Run 'bash $HERE/scripts/provenance/build_all_data.sh' (or 'bash $0 --fetch-data') to rebuild missing files from public archives." >&2
    exit 1
fi

python3 "$HERE/scripts/analyze_pc013839.py"
python3 "$HERE/scripts/pc013839_boot.py"
python3 "$HERE/scripts/make_figs_pc013839.py"
echo "PC-013839 offline reproduction complete."
