#!/usr/bin/env bash
# Run under lake env in QS, with directories for stock imports and temporary artifacts.
set -euxo pipefail
cdroot=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$2"
work=$(realpath "$2")
export LEAN_PATH="$work:$(realpath "$1"):$LEAN_PATH" LEAN_NUM_THREADS=1
lean --version
ulimit -s 65536
lean -j1 --root="$cdroot" -o "$work/ClockTest.olean" "$cdroot/ClockTest.lean"
for kind in Fast Linear; do
  date -Is
  /usr/bin/time -v lean -j1 -s32768 "$cdroot/Test$kind.lean"
done
date -Is
