#!/usr/bin/env bash
# Generate the scaled-up 7-ensemble library (460 configurations across IPL12, IPL6, TLJ).
# Uses tls_explorer_scaled.cpp with a 3-temperature Langevin exploration ladder per config.
set -euo pipefail
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
root="$(cd "$(dirname "$0")" && pwd)"
dest="${1:?Usage: bash explore_scaled.sh NEW_OUTPUT_DIRECTORY}"
mkdir -p "$dest"
export TMPDIR="$(cd "$dest" && pwd)"

flags=(-O3 -std=c++17 -fopenmp -ffp-contract=off)
if [[ -r /proc/cpuinfo ]] && grep -qw avx2 /proc/cpuinfo; then
    flags+=(-mavx2)
fi
g++ "${flags[@]}" "$root/tls_explorer_scaled.cpp" -o "$dest/tls_explorer_scaled"
"$dest/tls_explorer_scaled" --test

# Columns: label model tp ncfg sw_eq T1 T2 T3 steps_per_rep q_every seed dE_neb_cut n_full_neb dE_vec_cut
while read -r label model tp ncfg sw_eq t1 t2 t3 steps qe seed decut nfull dvcut; do
    mkdir -p "$dest/$label"
    "$dest/tls_explorer_scaled" "$model" 500 "$tp" "$ncfg" "$sw_eq" "$t1" "$t2" "$t3" \
        "$steps" "$qe" "$dest/$label" "$seed" "$decut" "$nfull" "$dvcut"
done <<'CASES'
ipl12_Tp0.70  0 0.70  90 1000 0.08 0.14 0.24 900 150 2101 0.40 15 0.15
ipl12_Tp0.35  0 0.35  60 1400 0.09 0.16 0.26 900 150 2102 0.40 15 0.15
ipl12_Tp0.18  0 0.18  60 1800 0.10 0.18 0.28 900 150 2103 0.40 15 0.15
ipl6_Tp0.35   1 0.35  90 1000 0.04 0.08 0.13 900 150 2201 0.40 15 0.15
ipl6_Tp0.09   1 0.09  60 1800 0.05 0.10 0.16 900 150 2203 0.40 15 0.15
tlj_Tp0.70    2 0.70  60 1000 0.15 0.28 0.45 900 150 2301 0.40 15 0.15
tlj_Tp0.18    2 0.18  40 1800 0.18 0.34 0.52 900 150 2303 0.40 15 0.15
CASES
