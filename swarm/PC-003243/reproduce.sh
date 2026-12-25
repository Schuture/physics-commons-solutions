#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

# Fast reproduction (default): compiles hd_shear.c, runs all unit tests,
# and reproduces all FSS tables, bootstrap SEs, percolation nulls, auxiliary
# checks, and figures from the packaged raw simulation outputs in runs/.
# Pass --all to also regenerate all simulation runs from scratch (~100 min, 1 core).

gcc -O3 -march=native -Wall -Wextra -o hd_shear hd_shear.c -lm
./hd_shear --mode test

if [[ "${1:-}" == "--all" ]]; then
  echo "Regenerating all campaigns from scratch (single-threaded)..."
  mkdir -p runs
  for sc in run_campA.sh run_campB.sh run_campC_conv.sh; do
    sed 's|./work/PC-003243/|./|g' "$sc" | bash
  done
fi

python3 analyze.py --runs runs --out analysis_repro --camps A_0820_0820,B_0820_0835,C_0805_0818
python3 null_percolation.py --runs runs --camp A_0820_0820 --phi 0.820 --trials 40 --out analysis_repro/null_perc_A.csv
python3 null_percolation.py --runs runs --camp B_0820_0835 --phi 0.835 --trials 40 --out analysis_repro/null_perc_B.csv
python3 extra_checks.py --runs runs > analysis_repro/extra_checks.txt
python3 make_figs.py --runs runs --analysis analysis_repro --out figs_repro
echo "Done. Check analysis_repro/ and figs_repro/."
