#!/usr/bin/env bash
# Data-based audit by default. Simulation modes replace the selected outputs.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
work="$(cd .. && pwd)/.tmp/PC-002132"
mkdir -p "$work" data figures
export MPLCONFIGDIR="$work/matplotlib" TMPDIR="$work"
mode=${1:---audit}
case "$mode" in
  --audit) ;;
  --simulate|--everything)
    if [[ "$mode" == "--everything" ]]; then
      python3 burst_theory.py
      python3 run_experiments.py --stage theory
      python3 run_experiments.py --stage map
      python3 run_experiments.py --stage fss --fresh
      python3 run_deep_dive.py
    fi
    python3 review_runs.py map --fresh
    python3 control_runs.py higher --fresh
    python3 control_runs.py silence --fresh
    ;;
  *) echo "usage: bash run_all.sh [--audit|--simulate|--everything]" >&2; exit 2 ;;
esac
python3 loop_gains.py
python3 window_audit.py
python3 size_audit.py
python3 control_audit.py
python3 make_figures.py
python3 summarize_all.py
python3 verify.py
