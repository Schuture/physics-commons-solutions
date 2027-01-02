#!/usr/bin/env bash
set -euo pipefail
dest=$(mktemp -d "$PWD/.tmp/standalone-XXXXXXXX")
trap 'rm -rf -- "$dest"' EXIT
export PYTHON="$PWD/files/python"
cp -R submission/numerical/code submission/numerical/data "$dest/"
wrapper="$dest/code/run.sh"
bash "$wrapper" bindings.py
bash "$wrapper" audit.py >"$dest/audit.txt"
cmp "$dest/audit.txt" submission/verification/numerical_audit.txt
echo 'Archive audit matches the saved output.'
bash "$wrapper" top_audit.py --saved --jobs 2 >"$dest/top.txt"
cmp <(sort "$dest/top.txt") <(sort submission/verification/numerical_replay.txt)
tail -1 "$dest/top.txt"
bash "$wrapper" figures.py all >"$dest/figs.log"
bash "$wrapper" tables.py >"$dest/tables.log"
diff -r submission/paper/tables "$dest/tables"
count=0
for fig in "$dest"/figures/*.pdf; do
    cmp "$fig" "submission/paper/figs/$(basename "$fig")"
    count=$((count+1))
done
test "$count" = 5
echo 'The six tables and all five plots from a clean numerical build match the manuscript byte for byte.'
