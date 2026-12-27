#!/usr/bin/env bash
# Optional independent search. --save-new retains missing portable-edition data.
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD/../../.tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
save=0
if [[ $# -gt 0 && "$1" = --save-new ]]; then save=1; shift; fi
mkdir -p "$TMPDIR"
work=$(mktemp -d "$TMPDIR/generate.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
flags=(-std=c++17 -O3 -march=native -UNDEBUG)
g++ "${flags[@]}" dft.cpp -o "$work/dft"
g++ "${flags[@]}" -fopenmp proof.cpp -o "$work/proof"
g++ "${flags[@]}" -DSEARCH ../zone.cpp -llapack -lblas -o "$work/search"
for prog in mag field; do
    g++ "${flags[@]}" -ffast-math -fopenmp "$prog.cpp" -l:libfftw3.so.3 -o "$work/$prog"
done
if [ "$#" -eq 0 ]; then set -- b189 b2 b188; fi
for caseid in "$@"; do
    case "$caseid" in b189|b2|b188) ;; *) echo "Unknown example" >&2; exit 2 ;; esac
    if [[ $save = 1 ]]; then
        for f in mag.z trial.z tree.bin; do
            [[ ! -e "$caseid/$f" ]] || { echo "File $caseid/$f exists." >&2; exit 2; }
        done
    fi
    mkdir -p "$work/$caseid"
    cp "$caseid/case.json" "$work/$caseid/"
    python3 -B generate.py "$work/$caseid" "$work"
    for f in mag.z trial.z tree.bin; do
        if [[ $save = 1 ]]; then
            mv -nT "$work/$caseid/$f" "$caseid/$f"
            [[ ! -e "$work/$caseid/$f" ]]
        elif cmp -s "$caseid/$f" "$work/$caseid/$f"; then echo "matched $caseid/$f"
        else echo "alternative checked witness for $caseid/$f"; fi
    done
done
