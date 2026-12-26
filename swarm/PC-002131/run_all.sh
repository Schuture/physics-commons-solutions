#!/usr/bin/env bash
# Run from any working directory. All stages are serial.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here"
mode="${1:---all}"
case "$mode" in
    --all|--review|--replay|--analysis) ;;
    --audit) exec python3 audit.py ;;
    *) printf 'Usage: bash run_all.sh [--all|--review|--replay|--analysis|--audit]\n' >&2; exit 2 ;;
esac
mkdir -p ../.tmp data/pmf figures
build="$(mktemp -d "$here/../.tmp/PC-002131.XXXXXXXX")"
trap 'rm -rf -- "$build"' EXIT
export TMPDIR="$build" MPLCONFIGDIR="$build/mpl" XDG_CACHE_HOME="$build/cache"
mkdir -p "$build/mpl" "$build/cache" "$build/base"
compile_simulator() {
    "${CXX:-g++}" -O3 -std=c++17 -Wall -Wextra "$1.cpp" -o "$build/$1"
}
if [[ "$mode" == --replay ]]; then
    compile_simulator replay
    "$build/replay" "$build"
    cmp data/replay.csv "$build/replay.csv"
    printf 'The 120 replay rows agree with the supplied data.\n'
    exit 0
fi
if [[ "$mode" != --analysis ]]; then
    compile_simulator sim_avalanche
    if [[ "$mode" == --all ]]; then
        "$build/sim_avalanche" "$build/base"
        cp "$build/base/summary.csv" data/
        cp "$build"/base/pmf/*.csv data/pmf/
    else
        "$build/sim_avalanche" "$build/base" --controls
        # These rows remain in the old format for direct comparison.
        grep -E '^(group|true_lineage|raw_spike_bin),' data/summary.csv > "$build/reference.csv"
        cmp "$build/reference.csv" "$build/base/control_replay.csv"
    fi
    gzip -n -c "$build/base/control_hist.csv" > data/control_hist.csv.gz
    compile_simulator replay
    "$build/replay" "$build"
    cp "$build/replay.csv" data/
    compile_simulator scan
    "$build/scan" "$build/scan"
    cp "$build/scan.csv" data/
    gzip -n -c "$build/scan_hist.csv" > data/scan_hist.csv.gz
    compile_simulator length
    "$build/length" "$build/length.csv"
    cp "$build/length.csv" data/
    compile_simulator confirm
    "$build/confirm" "$build/validation"
    cp "$build/validation.csv" data/
    gzip -n -c "$build/validation_hist.csv" > data/validation_hist.csv.gz
fi
python3 analyze.py
python3 calibrate.py
python3 revision.py
python3 plot_scan.py
python3 audit.py
