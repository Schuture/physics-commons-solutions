#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
ROOT="$(cd "$(dirname "$0")" && pwd)"
WORK="$(cd "$ROOT/../.." && pwd)"
export TMPDIR="$WORK/.tmp/PC-011973"
mkdir -p "$TMPDIR"

# 1. Compile 1+1 hyperboloidal-compactified RWZ time-domain solver
gcc -O3 -Wall -Wextra -o "$TMPDIR/rwz_hyp" "$ROOT/rwz_hyp.c" -lm

# 2. Generate all Schwarzschild eccentric, capture, quasi-circular, radial-infall,
#    higher-mode (3,3)/(4,4), finite-radius check, and full convergence waveforms
python3 "$ROOT/generate_waveforms.py"

# 3. Run artifact-free (cap_fac=1e12, uncapped in-band PSD) measurability,
#    convergence, distinguishability, Fisher, and spectroscopy-bias analysis
python3 "$ROOT/analyze_measurability.py"

# 4. Run exact analytically amplitude-marginalized Bayesian evidence & posterior check
python3 "$ROOT/exact_bayes.py"
