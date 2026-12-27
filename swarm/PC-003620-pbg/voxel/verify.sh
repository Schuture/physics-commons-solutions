#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD/../../.tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$TMPDIR"
work=$(mktemp -d "$TMPDIR/replay.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
flags=(-std=c++17 -O3 -march=native -UNDEBUG)
g++ "${flags[@]}" dft.cpp -o "$work/dft"
g++ "${flags[@]}" -fopenmp proof.cpp -o "$work/proof"
g++ "${flags[@]}" ../zone.cpp -o "$work/zone"
if [ "$#" -eq 0 ]; then set -- b189 b2 b188; fi
for caseid in "$@"; do
    python3 -B verify.py "$caseid" "$work"
done
