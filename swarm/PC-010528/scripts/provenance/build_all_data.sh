#!/usr/bin/env bash
set -euo pipefail
# Rebuild all data files in data/ from public primary sources.
# Note: all pre-built files needed for offline reproduction are already included in data/.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 "$HERE/fetch_kernels.py" "$@"
python3 "$HERE/build_sst_reanalysis.py"
python3 "$HERE/build_20crv2c.py"
python3 "$HERE/build_isccp.py"
python3 "$HERE/build_avhrr_aot.py"
python3 "$HERE/build_modis_nd.py"
python3 "$HERE/build_esacci_avhrr.py"
python3 "$HERE/build_esacci_avhrr_am.py"
python3 "$HERE/build_esacci_atsr.py"
python3 "$HERE/build_icoads_cld.py"
echo "All data files built into $(dirname "$(dirname "$HERE")")/data/."
