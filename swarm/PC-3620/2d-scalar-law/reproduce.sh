#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p output/exploratory ../.tmp
export TMPDIR="$(cd ../.tmp && pwd)"
work=$(mktemp -d "$TMPDIR/replay.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
echo 'Checking the exact angular bounds'
python3 scripts/primary.py >output/primary.txt
echo 'Compiling and running the integer chord verifier'
g++ -std=c++17 -O3 scripts/chords.cpp -o "$work/chords"
"$work/chords" >output/chords.txt
tail -1 output/chords.txt
for test in sector_upper sharp density complexity warp disks multiple pair_bounds refinement power third parity bounded_product triple_count polygon_algebra polygon_geometry projection range90 range76 range56 annulus range17 constants riccati finite_torus closure comb_old comb sep_upper winding shell_norm exploratory/nearest_chain exploratory/step_chain exploratory/local_graph
do
    echo "Running numerical check $test"
    python3 "scripts/$test.py" > "output/$test.txt"
done
