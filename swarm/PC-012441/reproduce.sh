#!/usr/bin/env bash
# Rebuild all calculated tables and figures with a single numerical thread.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
work=$(mktemp -d "$PWD/.runtime.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export MPLCONFIGDIR="$work/mpl" XDG_CACHE_HOME="$work/cache" TMPDIR="$work"
for step in review_checks adler_certificate massless_certificate su3_chpt_iam \
            chiral_limit_exact analyze_chiral_poles dchpt_comparison nnlo_su2_check \
            trajectories_and_paths pole_residues rigor_checks_and_plots verify_submission
do
    printf '\nRunning %s.py\n' "$step"
    python3 -u "$step.py"
done
