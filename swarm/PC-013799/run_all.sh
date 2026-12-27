#!/usr/bin/env bash
# Paths are relative to this file, including when called from another directory.
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

case "${1:-}" in
  ""|--analytic-only|--mc-only) ;;
  *) echo "Usage: bash run_all.sh [--analytic-only|--mc-only]" >&2; exit 2 ;;
esac
# Fail early on missing inputs or packages. No network access is required.
python3 - "${1:-}" <<'PY'
import sys
from cgc_core import CiBKDipole
CiBKDipole()
if sys.argv[1] != '--analytic-only':
    import fastjet, pythia8mc
print('Loaded the bundled ciBK checkpoint and required libraries.')
PY

if [[ "${1:-}" != --mc-only ]]; then
  echo 'Validation and literature comparisons'
  python3 -u validate_and_calibrate.py
  echo 'Finite parton pT cuts at fixed vector |P|'
  python3 -u integrate_imbalance.py
  python3 -u cartesian_check.py
  echo 'Equal-parton-pT slices and separate fixed-asymmetry check'
  python3 -u scan_eic_windows.py
fi
if [[ "${1:-}" != --analytic-only ]]; then
  echo 'WW recoil, Pythia final states and FastJet'
  python3 -u pythia_fastjet_study.py
fi
if [[ -z "${1:-}" ]]; then
  echo 'Verify the results and refresh the machine-readable summary'
  python3 verify_results.py --write
fi
