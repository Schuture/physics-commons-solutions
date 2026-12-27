#!/usr/bin/env bash
# Run serially. The default regenerates all configurations and analyses.
# Use --from-minima to start with the archived minima, --seed 80000 for one.
# states.tsv sets --omega_max 3.2 for KALJ and 2.4 for all IPL runs.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
build="$(mktemp -d "$PWD/.glass-build.XXXXXXXX")"
trap 'rm -rf "$build"' EXIT
export TMPDIR="$build"
flags=(-std=c++17 -O3 -ffp-contract=off)
if [[ "$(uname -m)" == x86_64 ]]; then flags+=(-msse4.2); fi
"${CXX:-g++}" "${flags[@]}" "$here/sim_glass2d.cpp" -o "$build/sim" -llapack -lopenblas -lm
python3 "$here/build_tables.py" --binary "$build/sim" "$@"
