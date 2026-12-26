#!/usr/bin/env bash
# Recreate the new XY histogram or ramp data serially, leaving the archive intact.
# Use "bash replay_xy.sh hist", "bash replay_xy.sh ramps", or omit the argument
# for both. The optional second argument is a fresh output directory.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mode=${1:-all}
case "$mode" in
    hist|ramps|all) ;;
    *) echo 'Expected hist, ramps or all' >&2; exit 2 ;;
esac
out=${2:-"$here/replay"}
mkdir "$out"
out=$(cd "$out" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$out"
if [[ "$mode" != ramps ]]; then
    g++ -std=c++17 -O3 "$here/mc_umbrella.cpp" -o "$out/mc_umbrella"
    # p L T mu_ref rmin rmax W warmup measurements sweeps_per_measurement seed prefix
    "$out/mc_umbrella" 0 16 0.410 -1.195 0    1 14  6000 20000 2 4101601 "$out/xy410_16a"
    "$out/mc_umbrella" 0 16 0.410 -1.195 0    1 14  6000 20000 2 4101602 "$out/xy410_16b"
    "$out/mc_umbrella" 0 16 0.420 -1.180 0    1 14  6000 20000 2 4201601 "$out/xy420_16a"
    "$out/mc_umbrella" 0 16 0.420 -1.180 0    1 14  6000 20000 2 4201602 "$out/xy420_16b"
    "$out/mc_umbrella" 0 24 0.420 -1.176 0.04 1 18  8000 24000 2 4202401 "$out/xy420_24a"
    "$out/mc_umbrella" 0 24 0.420 -1.176 0.04 1 18  8000 24000 2 4202402 "$out/xy420_24b"
    "$out/mc_umbrella" 0 32 0.420 -1.175 0.05 1 22 10000 24000 2 4203201 "$out/xy420_32a"
    "$out/mc_umbrella" 0 32 0.420 -1.175 0.05 1 22 10000 24000 2 4203202 "$out/xy420_32b"
    python3 "$here/xy_barriers.py" --data "$out"
fi
if [[ "$mode" != hist ]]; then
    g++ -std=c++17 -O3 "$here/xy_ramp.cpp" -o "$out/xy_ramp"
    "$out/xy_ramp" 8 > "$out/xy_ramps.csv"
    python3 "$here/analyze_ramps.py" "$out/xy_ramps.csv"
    cmp "$out/xy_ramps.csv" "$here/xy_data/xy_ramps.csv"
fi

