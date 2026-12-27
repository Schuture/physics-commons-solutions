#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
if [ -n "${PDF_DIR:-}" ] && [ -f "${PDF_DIR}/2611.16263.pdf" ]; then
    python3 "${SCRIPT_DIR}/extract_data.py"
    python3 "${SCRIPT_DIR}/extract_mukund_details.py"
else
    echo "Using bundled extracted dataset: ${SCRIPT_DIR}/data/extracted_data_clean.json (set PDF_DIR to re-extract from source PDFs)"
fi
python3 "${SCRIPT_DIR}/analysis_aging_vs_delayed.py"
python3 "${SCRIPT_DIR}/analysis_mle_discriminability.py"
