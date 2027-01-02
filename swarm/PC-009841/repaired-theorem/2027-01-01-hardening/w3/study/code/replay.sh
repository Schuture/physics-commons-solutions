#!/usr/bin/env bash
# Recheck the claimed upper endpoints of already tiled boxes without a search.
set -eu -o pipefail
src=$(cd "$(dirname "$0")" && pwd)
dest=$1
exe=$2
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} OMP_DYNAMIC=false
python3 "$src/audit.py" "$dest"
for group in 0 1 2 3; do
    "$exe" "$group" "$dest/group$group.tsv"
done
