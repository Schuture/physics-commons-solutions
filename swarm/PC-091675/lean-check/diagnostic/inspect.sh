#!/usr/bin/env bash
# Under lake env from the QS checkout. First argument is the build directory.
# Second is a file in which to retain the precise list of modules inspected.
# Supply explicit module names after the file, or omit for all completion markers.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=$(realpath "$1")
list=$(realpath "$2")
shift 2
if (( $# ));then
  printf '%s\n' "$@" |LC_ALL=C sort -u >"$list"
else
  find "$out" -maxdepth 1 -name '*.ok' -printf '%f\n' |sed 's/\.ok$//' |LC_ALL=C sort -u >"$list"
fi
while read -r name;do test -s "$out/${name//.//}.olean";done <"$list"
export LEAN_PATH="$out:$LEAN_PATH" LEAN_NUM_THREADS=1
date -Is
lean --version
sha256sum "$list"
set -x
/usr/bin/time -v lean -j1 --run "$here/Inspect.lean" "$list"
date -Is
