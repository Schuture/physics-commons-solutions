#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
if (( $# == 0 )); then set -- test_limits global_csp free_energy; fi
for program in "$@"; do
    "${CXX:-g++}" -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=off \
        -Wall -Wextra "$program.cpp" -o "build/$program"
done
