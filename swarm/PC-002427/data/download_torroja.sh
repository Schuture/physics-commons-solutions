#!/usr/bin/env bash
# Download public DNS channel (Lozano-Duran & Jimenez 2014) and ZPG TBL (Sillero et al. 2013)
# files from UPM Torroja server if not already present locally.
set -euo pipefail
DATA_DIR="$(cd "$(dirname "$0")" && pwd)"
FORCE="${1:-}"

fetch() {
  local url="$1"
  local dest="$2"
  if [[ "$FORCE" != "--force" && -s "$dest" ]]; then
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  echo "Downloading $(basename "$dest") ..."
  curl -sfL -o "$dest" "$url"
}

for r in 180 550 950 2000 4200; do
  fetch "https://torroja.dmt.upm.es/channels/data/statistics/Re${r}/profiles/Re${r}.prof" \
        "$DATA_DIR/torroja_chan/Re${r}.prof"
done

for rt in 4000 5000 6000 6500; do
  fetch "https://torroja.dmt.upm.es/turbdata/blayers/high_re/profiles/Re_theta.${rt}.prof" \
        "$DATA_DIR/torroja_tbl/Re_theta.${rt}.prof"
done

for rt in 4000 5000 6500; do
  fetch "https://torroja.dmt.upm.es/turbdata/blayers/high_re/PDFs/binary_hdf5/pdf_u/pdf_u_${rt}.h5" \
        "$DATA_DIR/torroja_tbl/pdf_u_${rt}.h5"
done

echo "All Torroja channel and TBL files are present in $DATA_DIR."
