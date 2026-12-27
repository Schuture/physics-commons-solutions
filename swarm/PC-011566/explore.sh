#!/usr/bin/env bash
# Replay the seven submitted simulations using one CPU thread.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
root="$(cd "$(dirname "$0")" && pwd)"
dest="${1:?Usage: bash explore.sh NEW_OUTPUT_DIRECTORY}"
mkdir -p "$dest"
export TMPDIR="$(cd "$dest" && pwd)"
flags=(-O3 -std=c++17 -fopenmp -ffp-contract=off)
if [[ -r /proc/cpuinfo ]] && grep -qw avx2 /proc/cpuinfo; then
    flags+=(-mavx2)
fi
g++ "${flags[@]}" "$root/tls_explorer.cpp" -o "$dest/tls_explorer"
"$dest/tls_explorer" --test
while read -r label model tp ncfg eq temp steps seed; do
    mkdir "$dest/$label"
    "$dest/tls_explorer" "$model" 500 "$tp" "$ncfg" "$eq" "$temp" "$steps" 250 "$dest/$label" "$seed" 13 0.58 3
done <<'CASES'
ipl6_Tp0.09  1 0.09 4 2600 0.15 4500 203
ipl6_Tp0.35  1 0.35 4 1000 0.13 4500 201
ipl12_Tp0.70 0 0.70 6 1000 0.25 6000 101
ipl12_Tp0.35 0 0.35 4 1600 0.26 4500 102
ipl12_Tp0.18 0 0.18 4 2600 0.28 4500 103
tlj_Tp0.70   2 0.70 4 1000 0.45 4500 301
tlj_Tp0.18   2 0.18 4 2600 0.52 4500 303
CASES
