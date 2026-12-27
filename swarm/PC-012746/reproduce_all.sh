#!/usr/bin/env bash
# Run from the project root or from this directory. Numerical reruns are
# staged so a failed integration cannot replace the supplied evidence.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mode="${1:-all}"
case "$mode" in
  all|review|check) ;;
  *) echo "usage: bash reproduce_all.sh [all|review|check]" >&2; exit 2 ;;
esac
export TMPDIR="$PWD/.tmp"
mkdir -p "$TMPDIR"
export MPLCONFIGDIR="$TMPDIR/pc012746-mpl"
if [[ "$mode" == check ]]; then
    python3 "$DIR/verify_results.py"
    python3 "$DIR/make_figures.py"
    exit 0
fi
work="$(mktemp -d "$TMPDIR/pc012746.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/data" "$work/figs"
cp "$DIR"/*.py "$DIR/result.json" "$work/"
if [[ "$mode" == all ]]; then
    echo "Original sweep through 600 mA/cm2 and limit tests"
    python3 -u "$work/run_validation.py"
    echo "Current, humidity and diurnal protocols"
    python3 -u "$work/run_transients.py"
    echo "Diagnostic scan, sensitivity and 200 mA/cm2 numerical checks"
    python3 -u "$work/run_onset_conv.py"
else
    for name in validation_steady transients_protocols onset_and_sensitivity convergence; do
        cp "$DIR/data/$name.json" "$work/data/"
    done
    echo "Check the archived 1 ms budget and current sweep through 130 mA/cm2"
    python3 -u "$work/rerun_baselines.py"
fi
echo "Startup, preconditioned step and layer balances"
python3 -u "$work/step_budget.py"
echo "Longer holds and 1000 mA/cm2 refinement"
python3 -u "$work/run_refinement.py"
python3 "$work/verify_results.py"
python3 "$work/make_figures.py"
mkdir -p "$DIR/data" "$DIR/figs"
cp "$work"/data/*.json "$DIR/data/"
cp "$work"/figs/*.png "$DIR/figs/"
echo "Updated the numerical evidence and figures."
