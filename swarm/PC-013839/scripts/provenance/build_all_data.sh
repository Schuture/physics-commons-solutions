#!/usr/bin/env bash
# Rebuild any missing input files in data/ from public archives (login-free).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SUB="$(cd "$HERE/../.." && pwd)"
DATA="$SUB/data"
mkdir -p "$DATA"

[ -f "$DATA/obs_cloud_kernels4.nc" ]  || python3 "$HERE/fetch_obs_cloud_kernels.py"
[ -f "$DATA/reanalysis_sst_5deg.npz" ] || python3 "$HERE/build_sst_reanalysis.py"
[ -f "$DATA/isccp_hgm_5deg.npz" ]      || python3 "$HERE/build_isccp.py"
[ -f "$DATA/modis_nd_5deg.npz" ]       || python3 "$HERE/build_modis_nd.py"
[ -f "$DATA/avhrr_aot_5deg.npz" ]      || python3 "$HERE/build_avhrr_aot.py"
echo "All 5 required data files are present in $DATA."
