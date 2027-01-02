#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2

# If large (>5 MB) data bundles are absent (e.g., in a git checkout where they are
# published separately via data-files/), fetch and SHA-256-verify them automatically.
MISSING=0
for f in \
  "data/cmip6_monthly_bundle.npz" \
  "data/cmip6_picontrol_bundle.npz" \
  "data/maps_5deg_trends_bundle.npz"; do
  if [ ! -f "${SCRIPT_DIR}/${f}" ]; then
    MISSING=1
  fi
done
if [ "${MISSING}" -eq 1 ]; then
  if [ -f "${SCRIPT_DIR}/data-files/fetch_data.sh" ]; then
    echo "Large data bundles missing in data/; fetching verified bundles via data-files/fetch_data.sh..."
    (cd "${SCRIPT_DIR}" && sh data-files/fetch_data.sh)
  else
    echo "ERROR: Missing large data bundles in data/ and data-files/fetch_data.sh not found." >&2
    echo "Run 'bash rebuild_from_public.sh' to rebuild all bundles from public archives." >&2
    exit 1
  fi
fi

python3 "${SCRIPT_DIR}/code/05_analyze_eei_gap.py"
python3 "${SCRIPT_DIR}/code/06_make_figures.py"
echo "PC-014658 reproduction complete."
