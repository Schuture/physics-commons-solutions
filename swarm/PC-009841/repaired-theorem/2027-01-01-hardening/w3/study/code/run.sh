#!/usr/bin/env bash
# Run from the workspace root. This does not modify archived results.
set -eu -o pipefail
src=$(cd "$(dirname "$0")" && pwd)
work="$PWD/.tmp/w3"
dest=${1:-"$work/check"}
exe=${W3_EXE:-"$work/verify"}
mkdir -p "$dest"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
export OMP_DYNAMIC=false
for group in 0 1 2 3; do
    "$exe" "$group" "$dest/group$group.tsv" > "$dest/group$group.txt" 2>"$dest/group$group.log" || {
        tail -n 10 "$dest/group$group.log" >&2
        exit 1
    }
    cat "$dest/group$group.txt"
    tail -n 1 "$dest/group$group.log"
done
python3 "$src/audit.py" "$dest" | tee "$dest/audit.txt"
(cd "$dest" && sha256sum group?.tsv group?.txt audit.txt > signs.sha256)
