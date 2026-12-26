#!/usr/bin/env bash
# Re-run supporting numerical checks without overwriting the supplied data.
# From workspace root use bash submission/run_checks.sh [mode] [worker count].
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p ../.tmp
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR="$PWD/../.tmp"
unset ORBIT_KERNEL VERIFY_FAST
logs="$TMPDIR/recheck"
mkdir -p "$logs"
mode=${1:-numerical}
workers=${2:-2}
case "$workers" in 1|2|3|4|5|6|7|8) ;; *) echo 'Use a worker count from one to eight.' >&2; exit 1;; esac

run_test() {
    local script=$1 log
    log="$logs/$(basename "$script" .py).out"
    printf 'Testing %s\n' "$script"
    python3 -u "$script" >"$log"
}

case "$mode" in
numerical)
    for file in scripts/*.py; do
        case "$file" in
          scripts/adaptive.py|scripts/fast_orbit.py|scripts/neighbor_orbit.py|scripts/neighbor_search.py|scripts/wide_search.py) continue;;
        esac
        run_test "$file"
    done
    run_test example/test_verify.py
    run_test example/combine.py
    ;;
exploratory)
    cd scripts/exploration
    for file in *.py; do run_test "$file"; done
    ;;
compiled)
    g++ -O3 -ffast-math -march=native -fPIC -shared scripts/orbit_kernel.cpp -o "$logs/orbit_kernel.so"
    g++ -O3 -ffast-math -march=native -fPIC -shared scripts/neighbor.cpp -o "$logs/neighbor.so"
    export ORBIT_KERNEL="$logs/orbit_kernel.so" ORBIT_WORKERS="$workers"
    run_test scripts/fast_orbit.py
    run_test scripts/neighbor_orbit.py
    run_test example/generate_wide.py
    ;;
certificates|accelerated)
    if [[ "$mode" = accelerated ]]; then
        g++ -std=c++17 -O3 -march=native -fPIC -shared example/transfer.cpp -o "$logs/transfer.so"
        cp "$logs/transfer.so" "$TMPDIR/transfer.new.so"
        mv -f "$TMPDIR/transfer.new.so" "$TMPDIR/transfer.so"
        export VERIFY_FAST=1
        run_test example/accelerate.py
    else
        export VERIFY_FAST=0
    fi
    for item in example/layers*.json; do
        row=${item#example/layers}
        row=${row%.json}
        printf 'Verifying %s\n' "$item"
        python3 -u example/verify.py "$item" "$workers" >"$logs/verify$row.out"
        diff -u "example/verify$row.out" "$logs/verify$row.out"
    done
    run_test example/combine.py
    ;;
*)
    printf 'Choose numerical, exploratory, compiled, certificates or accelerated.\n' >&2
    exit 1
    ;;
esac
echo "PASS ($mode)"
