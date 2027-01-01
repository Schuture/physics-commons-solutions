#!/usr/bin/env bash
# Run under lake env in QS, with directories for stock imports and temporary artifacts.
set -euxo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$2"
work=$(realpath "$2")
export LEAN_PATH="$work:$(realpath "$1"):$LEAN_PATH" LEAN_NUM_THREADS=1
lean --version
ulimit -s 65536
for layer in StarPoly StarJet StarTest; do
  date -Is
  lean -j1 -s65536 --root="$here" -o "$work/$layer.olean" "$here/$layer.lean"
done
date -Is
/usr/bin/time -v lean -j1 -s65536 "$here/TestStar.lean"
date -Is
