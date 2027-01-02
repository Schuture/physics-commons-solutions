#!/usr/bin/env bash
# Complete end-to-end rebuild of all PC-014658 datasets and bundles in data/
# (including cmip6_monthly_bundle.npz, cmip6_picontrol_bundle.npz,
# cmip6_clisccp_crk_bundle.npz, and maps_5deg_trends_bundle.npz) directly
# from public upstream archives, followed by analysis and figure generation.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2

export EEI_TMP="${EEI_TMP:-${SCRIPT_DIR}/.tmp/eei}"
export EEI_STAGE="${EEI_STAGE:-${EEI_TMP}/stage}"
export EEI_OUT_FINAL="${EEI_OUT_FINAL:-${SCRIPT_DIR}/data}"
mkdir -p "${EEI_TMP}" "${EEI_STAGE}" "${EEI_OUT_FINAL}"

echo "=== Step 0: Stage all public observational, kernel, ERF, and CMIP6 catalog inputs ==="
python3 "${SCRIPT_DIR}/code/00_stage_public_inputs.py"

echo "=== Step 1: Process CERES-EBAF Ed4.2.1/Ed4.2, ERSSTv5, GISTEMP, IGCC ERF, CICERO kernel ==="
EEI_OUT="${EEI_OUT_FINAL}" EEI_STAGE="${EEI_STAGE}" python3 "${SCRIPT_DIR}/code/01_process_obs.py"

echo "=== Step 2: Harvest Google Cloud Public CMIP6 Zarr archive (coupled, SSP3-7.0, AMIP, GFDL RFMIP, piControl) ==="
EEI_OUT="${EEI_STAGE}" python3 "${SCRIPT_DIR}/code/02_harvest_gcs_cmip6.py"

echo "=== Step 3: Harvest ESGF CMIP6 core (RFMIP piClim-hist*, CFMIP amip-piForcing, extra coupled/AMIP) ==="
EEI_TMP="${EEI_TMP}/esgf_raw" EEI_OUT="${EEI_STAGE}" python3 "${SCRIPT_DIR}/code/03_harvest_esgf_core.py"

echo "=== Step 3b: Rescue any missing ESGF runs with extended timeouts ==="
EEI_TMP="${EEI_TMP}/esgf_raw" EEI_OUT="${EEI_STAGE}" python3 "${SCRIPT_DIR}/code/03b_rescue_missing.py"

echo "=== Step 4: Harvest ESGF clisccp histograms and run Zelinka v2.0 CRK decomposition ==="
EEI_OUT="${EEI_OUT_FINAL}" python3 "${SCRIPT_DIR}/code/04_clisccp_crk_decomp.py"

echo "=== Step 4b: Compact staged datasets into final float32 .npz bundles in data/ ==="
EEI_STAGE="${EEI_STAGE}" EEI_OUT="${EEI_OUT_FINAL}" python3 "${SCRIPT_DIR}/code/04b_compact_datasets.py"

echo "=== Step 5 & 6: Run attribution analysis and regenerate all figures ==="
if [ "${EEI_OUT_FINAL}" = "${SCRIPT_DIR}/data" ]; then
  bash "${SCRIPT_DIR}/reproduce.sh"
fi
echo "PC-014658 full public-input rebuild complete."
