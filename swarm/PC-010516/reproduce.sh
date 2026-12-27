#!/usr/bin/env bash
set -euo pipefail
# Self-contained reproduction script for PC-010516.
# Usage (from submission/PC-010516/):
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh
#
# Reproduces:
#   1. All SymPy symbolic checks, multifractal exponents, B&S20 spectral integrals,
#      NDR tail sensitivity, Pope local slopes, exact C_drop(r_perp; ell_g) scaling &
#      4-scale hierarchy (Taylor, half-max, 1/e, integral) -> data/theory_results.json
#   2. Compilation & unit tests of hit_dns.c and drop_grad_dns.c (TGV B-spline, inviscid energy,
#      viscous dissipation, isotropic L_c) and warning-free compilation of settling_rdf.c
#      (binaries removed afterwards to keep folder lean)
#   3. DNS/RDF/drop_grad summary CSVs, spherical-harmonic comparison with Ireland, Bragg & Collins (2016)
#      Figs. 19a & 25, direct 3D DNS vs. FLL22 Eq. (real) validation, power-law fits, block-bootstrap SEs,
#      and figures -> data/dns_summary.csv, data/dns_fits.json, data/rdf_summary.csv,
#      data/ibc2016_comparison.json, data/drop_grad_summary.json/.csv,
#      figs/pc010516_summary.png, figs/drop_grad_validation.png

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "=== [1/3] Analytical, symbolic, B&S20 spectrum, and C_drop quadrature ==="
python3 "$HERE/code/analyze_theory.py"

echo "=== [2/3] Compile DNS solvers & run unit tests ==="
gcc -O3 -fopenmp -march=native "$HERE/code/hit_dns.c" -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o "$HERE/code/_hit_dns_test"
gcc -O3 -Wall -Wextra -fopenmp -march=native "$HERE/code/settling_rdf.c" -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o "$HERE/code/_settling_rdf_test"
gcc -O3 -Wall -Wextra -fopenmp -march=native "$HERE/code/drop_grad_dns.c" -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o "$HERE/code/_drop_grad_test"
"$HERE/code/_hit_dns_test" --test
"$HERE/code/_drop_grad_test" --test
rm -f "$HERE/code/_hit_dns_test" "$HERE/code/_settling_rdf_test" "$HERE/code/_drop_grad_test"

echo "=== [3/3] Post-process HIT DNS + settling RDF data & regenerate figure ==="
python3 "$HERE/code/analyze_dns.py"
echo "=== PC-010516 REPRODUCTION COMPLETE ==="
