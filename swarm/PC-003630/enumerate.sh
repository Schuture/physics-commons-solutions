#!/usr/bin/env bash
# Regenerate enum_results.txt on stdout, one graph at a time.
# The optional first argument is a compiled copy of dimer_enum.cpp.
set -eu
enumerator=${1:-./dimer_enum}
run_dimer_case() {
    printf '>>> ./dimer_enum %s\n' "$*"
    "$enumerator" "$@"
    printf '\n'
}
run_dimer_case square 4 4 --ells 4,6,8
run_dimer_case square 4 6 --ells 4,6,8
run_dimer_case square 6 6 --ells 4,6,8
run_dimer_case honeycomb 3 3 --ells 6,10
run_dimer_case honeycomb 4 4 --ells 6,10,14
run_dimer_case honeycomb 5 5 --ells 6,10,14
run_dimer_case honeycomb 6 6 --ells 6,10
run_dimer_case triangular 4 4 --ells 4,6,8
run_dimer_case triangular 4 6 --ells 4,6,8
run_dimer_case cubic 3 3 2 --ells 4,6,8
run_dimer_case triangular 4 8 --ells 4,6,8
run_dimer_case triangular 6 6 --ells 4,6,8
