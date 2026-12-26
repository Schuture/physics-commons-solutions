#!/usr/bin/env bash
# Regenerate every reported data file, or check the archived kernels quickly.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
work="$(mktemp -d .reproduction.XXXXXXXX)"
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$PWD/$work" MPLCONFIGDIR="$PWD/$work/matplotlib"
cxx="${CXX:-g++}"
flags=(-O3 -march=native -std=c++17 -fno-math-errno -ffp-contract=off -Wall -Wextra -Wno-unused-function)

case "${1:---full}" in
  --quick)
    python3 verify_signs_and_limits.py
    python3 point_check.py --quick > "$work/point_check.dat"
    python3 analyze.py --out "$work"
    python3 validate.py --compare "$work"
    ;;
  --full)
    python3 verify_signs_and_limits.py
    "$cxx" "${flags[@]}" revised.cpp -o "$work/revised"
    "$cxx" "${flags[@]}" probe.cpp -o "$work/probe"
    "$cxx" "${flags[@]}" plasmon_vc_v3.cpp -o "$work/legacy"
    python3 legacy_test.py --exe "$work/legacy"
    python3 one_loop.py
    python3 point_check.py > point_check.dat
    "$work/probe" --legacy > legacy_slices.dat
    "$work/probe" > probe.dat
    "$work/probe" --stress > stress.dat
    # All eight densities run together. V1 uses 24 ordinary cosine nodes.
    # nt=12 except the final triangle-only check.
    "$work/revised" outer "$work/outer12.bin" 12 0
    for n in 12 24 48; do
      "$work/revised" cross "$work/cross${n}_4.bin" "$n" 4
    done
    "$work/revised" cross "$work/cross24_6.bin" 24 6
    "$work/revised" outer "$work/outer12_fine.bin" 12 0 0.01 1 0 1
    for n in 24 48; do
      "$work/revised" cross "$work/cross${n}_4_fine.bin" "$n" 4 0.01 1 0 1
    done
    "$work/revised" outer "$work/outer12_wide.bin" 12 0 0.01 0 0 0
    "$work/revised" cross "$work/cross24_4_wide.bin" 24 4 0.01 0 0 0
    "$work/revised" outer "$work/outer12_warm.bin" 12 0 0.02 1 0 0
    "$work/revised" cross "$work/cross24_4_warm.bin" 24 4 0.02 1 0 0
    "$work/revised" outer "$work/outer24.bin" 24 0
    "$work/revised" outer-tail "$work/outer12_tail.bin" 12 0
    "$work/revised" cross-tail "$work/cross24_4_tail.bin" 24 4
    python3 analyze.py --assemble "$work"
    python3 validate.py
    python3 make_plots.py
    ;;
  *)
    echo "Usage: bash run_suite.sh [--quick|--full]" >&2
    exit 2
    ;;
esac
