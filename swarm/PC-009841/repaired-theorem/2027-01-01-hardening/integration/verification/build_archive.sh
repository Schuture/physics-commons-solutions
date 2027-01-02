#!/usr/bin/env bash
# Reproduce the dated PDF from the source-only ZIP with the supplied offline cache.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=$(cd "$here/.." && pwd)
mkdir -p "$PWD/.tmp"
work=$(mktemp -d "$PWD/.tmp/rebuild-XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
# The timestamp of the original typesetting, 2027-01-01 10:02:28 UTC.
export SOURCE_DATE_EPOCH=1798797748
python3 -m zipfile -e "$out/paper-source.zip" "$work"
(cd "$work" && tectonic --only-cached --keep-logs --keep-intermediates main.tex >build.log 2>&1) || { cat "$work/build.log"; exit 1; }
cmp "$work/main.blg" "$here/bibliography.blg"
pdftotext -layout "$work/main.pdf" "$work/rebuilt.txt"
pdftotext -layout "$out/main.pdf" "$work/delivered.txt"
cmp "$work/rebuilt.txt" "$work/delivered.txt"
python3 "$here/check_rebuild.py" "$work"
cmp "$work/main.pdf" "$out/main.pdf"
(cd "$work" && sha256sum main.pdf)
echo 'Clean extracted archive matches the full PDF byte for byte.'
