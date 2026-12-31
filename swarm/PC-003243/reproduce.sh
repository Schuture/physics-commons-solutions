#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

# Fast reproduction (default): compiles hd_shear.c (strict IEEE-754, no FMA
# contraction for cross-CPU determinism), runs all unit tests, and reproduces
# all FSS tables, bootstrap SEs, percolation nulls, auxiliary checks, and
# figures from the packaged raw simulation outputs in runs/.
# Pass --all to also regenerate all simulation runs from scratch into
# runs_repro/ (~175 min on 1 core, ~88 min on 2 cores) and analyze those.

gcc -O3 -ffp-contract=off -Wall -Wextra -o hd_shear hd_shear.c -lm
./hd_shear --mode test

RUNS_DIR=runs
if [[ "${1:-}" == "--all" ]]; then
  echo "Regenerating all campaigns from scratch into runs_repro/ (single-threaded)..."
  RUNS_DIR=runs_repro
  rm -rf "$RUNS_DIR"
  mkdir -p "$RUNS_DIR"
  for sc in run_campA.sh run_campB.sh run_campC_conv.sh; do
    BIN=./hd_shear OUT="./${RUNS_DIR}" bash "$sc"
  done
fi

python3 analyze.py --runs "$RUNS_DIR" --out analysis_repro --camps A_0820_0820,B_0820_0835,C_0805_0818
python3 null_percolation.py --runs "$RUNS_DIR" --camp A_0820_0820 --phi 0.820 --trials 40 --out analysis_repro/null_perc_A.csv
python3 null_percolation.py --runs "$RUNS_DIR" --camp B_0820_0835 --phi 0.835 --trials 40 --out analysis_repro/null_perc_B.csv
python3 extra_checks.py --runs "$RUNS_DIR" > analysis_repro/extra_checks.txt
python3 make_figs.py --runs "$RUNS_DIR" --analysis analysis_repro --out figs_repro
echo "Done. Check analysis_repro/ and figs_repro/."
