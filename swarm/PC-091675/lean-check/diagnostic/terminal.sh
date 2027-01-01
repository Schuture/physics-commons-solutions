#!/usr/bin/env bash
# After a successful build.sh final. Run via lake env from QS with the
# combined directory as the first argument. These are ordinary kernel
# replays of named files with imports already loaded.
set -euxo pipefail
export LEAN_PATH="$(realpath "$1"):$LEAN_PATH" LEAN_NUM_THREADS=1
shift
lean --version
for name in "$@"; do
  date -Is
  /usr/bin/time -v leanchecker -v "$name"
  echo "REPLAYED $name"
  date -Is
done
