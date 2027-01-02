#!/bin/bash
# Offline deterministic checks of the shorter scripts, using the saved tables for comparison.
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
mkdir -p .tmp/replay
compare_table() {
  local dest="$1"
  shift
  "$@" > ".tmp/replay/$dest"
  cmp ".tmp/replay/$dest" "submission/code/$dest"
  echo "Verified $dest"
}
compare_table small.txt ./files/python submission/code/check_optics.py small exact
compare_table high.txt ./files/python submission/code/check_optics.py high
compare_table covariance.txt ./files/python submission/code/check_covariance.py
compare_table split.txt ./files/python submission/code/check_split.py
compare_table phase_diagram.txt ./files/python submission/code/phase_diagram.py --out .tmp/replay
compare_table span.txt ./files/python submission/code/span.py --max-k 15
compare_table diagram.json ./files/python submission/code/make_diagram.py
compare_table diagram.txt ./files/python submission/code/check_diagram.py
compare_table reuse.txt ./files/python submission/code/reuse.py
compare_table tracked_split.txt ./files/python submission/code/tracked_split.py
compare_table pilots.txt bash submission/code/pilot_checks.sh
