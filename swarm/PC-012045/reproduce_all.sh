#!/usr/bin/env bash
# Use --check for the supplied data, --review for the revised runs, and
# --all to also rebuild the historical data. All commands run sequentially.
set -euo pipefail
cd -- "$(dirname -- "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
scratch=$(mktemp -d "$PWD/.reproduce.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
export TMPDIR="$scratch" MPLCONFIGDIR="$scratch/matplotlib"
mode=${1:---check}
case "$mode" in
    --check|--review|--all) ;;
    *) echo "Usage: bash reproduce_all.sh [--check|--review|--all]" >&2; exit 2 ;;
esac

python3 fock.py
if [[ "$mode" == --all ]]; then
    python3 models.py
    python3 verify_limits.py
    python3 run_risb_study.py
    python3 run_ed_study.py
    python3 run_ed_final.py
    python3 save_fig2_sigma.py
fi
if [[ "$mode" != --check ]]; then
    python3 fix_risb_pd.py
    python3 run_ablation.py --original
    python3 run_comparison.py
    python3 verify_seeds.py
    python3 run_ablation.py
    python3 run_paths.py
    python3 run_interbilayer.py
    python3 lowdin_dp.py
    for layout in 2121 1111 1212; do
        python3 run_bath_check.py "$layout" --force
    done
    python3 ground_check.py --layout 2121 --sector 3 3 0 0 --steps 22
    python3 ground_check.py --steps 22
    python3 ground_check.py --source bath_1212.json --steps 22
    python3 verify_thermal.py 2121
    python3 verify_thermal.py 1212
    python3 verify_ground.py
    python3 verify_eight.py
    python3 verify_eight.py --from-1212
    python3 verify_review.py --write
else
    python3 verify_review.py
fi
python3 make_plots.py
