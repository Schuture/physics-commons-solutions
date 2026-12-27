#!/usr/bin/env bash
# Run from any directory. The working files stay under the project's .tmp.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [ -z "${TMPDIR:-}" ]; then
    parent_dir="$(cd .. && pwd)"
    if [ -w "$parent_dir" ]; then
        export TMPDIR="$parent_dir/.tmp"
    else
        export TMPDIR="<path> -u)"
    fi
fi
export PC5953_BIN="${PC5953_BIN:-$TMPDIR/pc5953}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$TMPDIR/pc5953-mpl}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$TMPDIR/pc5953-cache}"
mkdir -p "$PC5953_BIN" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" data

build_solvers() {
    "${CC:-gcc}" -O3 -march=native mgo_sbe.c -o "$PC5953_BIN/mgo_sbe" -lm
    "${CC:-gcc}" -O3 -march=native -fPIC -shared -fno-math-errno line_sbe.c -o "$PC5953_BIN/line_sbe.so" -lm
}

ensure_phase_libraries() {
    local need_review=0 need_fine=0
    [ -f data/phases_review.npz ] || need_review=1
    [ -f data/phases_fine.npz ] || need_fine=1
    if [ "$need_review" -eq 1 ] || [ "$need_fine" -eq 1 ]; then
        build_solvers
    fi
    if [ "$need_review" -eq 1 ]; then
        python3 run_revision.py review
    fi
    if [ "$need_fine" -eq 1 ]; then
        python3 run_revision.py fine
    fi
}

analyse_spectra() {
    ensure_phase_libraries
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
