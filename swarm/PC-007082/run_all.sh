#!/usr/bin/env bash
set -euo pipefail

# PC-007082 reproducible pipeline (uses <=2 CPU cores, no GPU).
# Note: work/PC-007082/data/tops_tables.npz is already cached from the public
# LANL TOPS/OPLIB web service (https://aphysics2.lanl.gov/apps/) so offline
# re-runs work immediately. Pass --refetch-tops to re-query LANL live.

export OMP_NUM_THREADS=2
export NUMBA_NUM_THREADS=2

if [[ "${1:-}" == "--refetch-tops" ]]; then
  python3 -u work/PC-007082/src/fetch_lanl_tops.py
fi

python3 -u work/PC-007082/src/part1_dust_global_escape.py
python3 -u work/PC-007082/src/extra_part1_checks.py
python3 -u work/PC-007082/src/part2_febump_escape.py
python3 -u work/PC-007082/src/make_figures.py
