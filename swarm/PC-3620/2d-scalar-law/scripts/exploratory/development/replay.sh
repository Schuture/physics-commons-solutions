#!/usr/bin/env bash
# Optional replay of the parameter-search experiments. No proof depends on these.
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$(cd ../../../../.tmp && pwd)"
work=$(mktemp -d "$TMPDIR/experiment.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
out=../../../output/exploratory/development
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for test in energy_try est a b ex comp bval points major ex2 tailprobe pair model mtest vprop matrix pos
do
    echo "Running $test"
    python3 "$test.py" >"$out/$test.txt"
done
python3 opt.py 511 >"$out/opt.txt"
for src in core tail tail2; do
    g++ -std=c++17 -O3 "$src.cpp" -o "$work/$src"
done
{
    "$work/core" .5 0 100 .003 .015 1 .1799 .36 80
    "$work/core" 0 .0001 100 .003 .004 -1 .0419 .8 40
    "$work/core" .4998 .000201 1024 .0008 .0083 1 .1813 .36 32 1 .3 .259
    "$work/core" .4998 .000201 2048 .001 .0063 1 .1803 .36 32 1 .3 .258
} >"$out/core.txt"
{
    "$work/tail"
    "$work/tail" .0005 .00051 512 1048576 .65 -1 .0419 .8
    "$work/tail" .4995 .00051 2048 1048576 1.10
} >"$out/tail.txt"
for mode in 0 1 2;do
    "$work/tail2" .4995 .000501 2048 4194304 1.2 1 .1812 .36 "$mode" .3 .259
done >"$out/tail2.txt"
