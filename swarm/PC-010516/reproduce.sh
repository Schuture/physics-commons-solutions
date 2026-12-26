#!/usr/bin/env bash
set -euo pipefail
# Self-contained reproduction script for PC-010516.
# Usage (from submission/PC-010516/):
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh
#
# Reproduces:
#   1. All SymPy symbolic checks, multifractal exponents, B&S20 spectral integrals,
#      NDR tail sensitivity, exact C_drop(r_perp; ell_g) scaling & half-widths -> data/theory_results.json
#   2. Compilation & unit tests of hit_dns.c (TGV B-spline, inviscid energy, viscous dissipation, isotropic L_c)
#      and clean compilation of settling_rdf.c (binaries removed afterwards to keep folder lean)
#   3. DNS/RDF summary CSVs, power-law fits, block-bootstrap SEs, and 4-panel summary figure
#      -> data/dns_summary.csv, data/dns_fits.json, data/rdf_summary.csv, figs/pc010516_summary.png

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "=== [1/3] Analytical, symbolic, B&S20 spectrum, and C_drop quadrature ==="
python3 "$HERE/code/analyze_theory.py"

echo "=== [2/3] Compile DNS solvers & run hit_dns unit tests ==="
gcc -O3 -fopenmp -march=native "$HERE/code/hit_dns.c" -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o "$HERE/code/_hit_dns_test"
gcc -O3 -Wall -Wextra -fopenmp -march=native "$HERE/code/settling_rdf.c" -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o "$HERE/code/_settling_rdf_test"
"$HERE/code/_hit_dns_test" --test
rm -f "$HERE/code/_hit_dns_test" "$HERE/code/_settling_rdf_test"

echo "=== [3/3] Post-process HIT DNS + settling RDF data & regenerate figure ==="
python3 "$HERE/code/analyze_dns.py"
echo "=== PC-010516 REPRODUCTION COMPLETE ==="
