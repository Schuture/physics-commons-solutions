#!/usr/bin/env bash
# Run from any directory. The working files stay under the project's .tmp.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$(cd .. && pwd)/.tmp"
export PC5953_BIN="${PC5953_BIN:-$TMPDIR/pc5953}"
export MPLCONFIGDIR="$TMPDIR/pc5953-mpl" XDG_CACHE_HOME="$TMPDIR/pc5953-cache"
mkdir -p "$PC5953_BIN" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" data

build_solvers() {
    "${CC:-gcc}" -O3 -march=native mgo_sbe.c -o "$PC5953_BIN/mgo_sbe" -lm
    "${CC:-gcc}" -O3 -march=native -fPIC -shared -fno-math-errno line_sbe.c -o "$PC5953_BIN/line_sbe.so" -lm
}

analyse_spectra() {
    python3 analysis_revision.py
    python3 make_figures.py
    python3 verify_revision.py
}

case "${1:-analysis}" in
    analysis)
        analyse_spectra
        ;;
    examples)
        build_solvers
        python3 validate_solver.py --simulate
        ;;
    revision)
        build_solvers
        python3 run_low_field.py
        python3 run_revision.py review
        python3 run_revision.py fine
        python3 validate_solver.py --simulate
        python3 convergence.py
        analyse_spectra
        ;;
    original)
        build_solvers
        python3 run_suite12.py
        python3 refine_suite12.py
        python3 deep_analysis.py
        ;;
    supplements)
        build_solvers
        "${CC:-gcc}" -O3 -march=native kp_tdse.c -o "$PC5953_BIN/kp_tdse" -lm
        python3 run_suite345.py
        python3 run_final_supplements.py
        python3 vampa_sc.py
        ;;
    build)
        build_solvers
        ;;
    *)
        printf 'Usage: bash reproduce.sh [analysis|examples|revision|original|supplements|build]\n' >&2
        exit 2
        ;;
esac
