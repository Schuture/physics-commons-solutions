#!/usr/bin/env bash
# Release-tool validation of the specific 12-field final branch in NOTES.md.
# Run from the task root after the indicated clean build, optionally with
# the build work directory as the first argument.
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
work=$(realpath "${1:-"$PWD/.tmp/reproduce"}")
export TMPDIR="$work" ELAN_HOME="$work/elan" XDG_CACHE_HOME="$work/xdg" MATHLIB_CACHE_DIR="$work/cache"
export PATH="$work/elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH"
export LEAN_NUM_THREADS=1
unset LEAN_PATH LEAN_SRC_PATH LEAN_SYSROOT ELAN_TOOLCHAIN
cd "$work/qs"
test "$(git rev-parse HEAD)" = 0cf8fd578b51f12e71214f2035cbcd991de359fc
test "$(lean -g)" = 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9
out="$work/sumFinal${RUN_TAG:-}"
for name in ClockJoin FiniteConclusion Boundary; do
  cmp "$out/$name.lean" "$here/verified/best/$name.lean"
done
for src in "$here"/verified/slow/SlowCheck_*.lean; do
  cmp "$src" "$work/slowsplit/${src##*/}"
done
list="$here/logs/modules-best.txt"
while read -r name; do
  rel="${name//.//}.olean"
  test -s "$out/$rel" || test -s "$work/slowsplit/$rel"
done <"$list"
export LEAN_PATH="$out:$work/slowsplit:$(lake env printenv LEAN_PATH)"
date -Is
lean --version
leanchecker -v Boundary
lean -j1 --run "$here/diagnostic/Inspect.lean" "$list"
date -Is
