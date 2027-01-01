#!/usr/bin/env bash
# Run after check-clock.sh with the same two arguments.
set -euxo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=$(realpath "$2")
export LEAN_PATH="$work:$(realpath "$1"):$LEAN_PATH" LEAN_NUM_THREADS=1
lean --version
ulimit -s 65536
date -Is
lean -j1 -s65536 --root="$here" -o "$work/CachedTest.olean" "$here/CachedTest.lean"
date -Is
/usr/bin/time -v lean -j1 -s65536 "$here/TestCached.lean"
date -Is
