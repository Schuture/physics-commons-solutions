#!/usr/bin/env bash
# Run from the pinned checkout under lake env after check-{star,shell,clock}.sh.
# Arguments are BASE, STAR, SHELL, CLOCK. Use separate dirs when building concurrently.
set -euxo pipefail
here=$(cd "$(dirname "$0")" && pwd)
star=$(realpath "$2")
cmp "$star/StarPoly.olean" "$3/StarPoly.olean"
export LEAN_PATH="$star:$(realpath "$3"):$(realpath "$4"):$(realpath "$1"):$LEAN_PATH" LEAN_NUM_THREADS=1
lean --version
date -Is
lean -j1 --root="$here" -o "$star/Calculations.olean" "$here/Calculations.lean"
date -Is
