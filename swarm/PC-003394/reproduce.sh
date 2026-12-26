#!/bin/sh
# Regenerate all results used for the revision, in dependency order.
# Only data/posted_inputs.json is read as external input.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
mkdir -p data
for program in bounce_check run_revision posted_grid refit_inputs threshold_resolution \
               loop_response minimal_reference crosschecks radial_bound branch_checks review_tables verify
do
    printf '\nRunning %s.py\n' "$program"
    python3 -u "$program.py"
done
# The optional figure uses Matplotlib and is separate from the numerical tests.
if [ "${1-}" = "--plot" ]; then
    python3 plot_revision.py
fi

