#!/usr/bin/env bash
# From the run directory: bash submission/code/replay.sh [--search]
# Same-machine byte comparison. Exact certificate tests are internal to Python.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
if [[ $# -gt 1 || (${1:-} != '' && ${1:-} != --search) ]]; then
    echo 'usage: bash submission/code/replay.sh [--search]' >&2
    exit 1
fi
mkdir -p .tmp
src="$PWD/submission/code"
dest="$(mktemp -d "$PWD/.tmp/w6-replay-XXXXXX")"
mkdir -p "$dest/data"
echo "$dest"
cp "$src"/*.py "$src/clicks.cpp" "$dest/"
export W6_LIB="$dest/clicks.so"
g++ -shared -fPIC -O3 -Wall -Wextra -std=c++17 "$dest/clicks.cpp" -o "$W6_LIB"
py="$PWD/files/python"
failed=0
compare_output() {
    if cmp "$src/data/$1" "$dest/data/$1"; then
        echo "byte match $1"
    else
        echo "different bytes $1. Check platform-dependent floating-point data."
        failed=1
    fi
}
if [[ ${1:-} == --search ]]; then
    "$py" "$dest/review_scan.py" --workers 3 > "$dest/data/scan.txt"
    "$py" "$dest/review_scan.py" --extra --workers 3 >> "$dest/data/scan.txt"
    compare_output scan.txt
    "$py" "$dest/haar_batch.py" --workers 3 > "$dest/haar.log"
    compare_output haar.json
    "$py" "$dest/optimize.py" --workers 3 --starts 64 > "$dest/primary.log"
    compare_output optim.json
    compare_output optimized_qr.json
    "$py" "$dest/optimize.py" --extended --workers 3 --starts 24 > "$dest/extended.log"
    compare_output optim_extended.json
    "$py" "$dest/weak_cert.py" generate
    compare_output weak_input.json
else
    cp "$src/data/"{haar,optimized_qr}.json "$dest/data/"
fi
"$py" "$dest/sector_exact.py" > "$dest/data/sectors.txt"
compare_output sectors.txt
"$py" "$dest/polynomial.py" > "$dest/polynomial.log"
compare_output polynomial.json
"$py" "$dest/certify.py" --generate --optimized > "$dest/certificates.log"
compare_output qr_inputs.json
compare_output certified.json
"$py" "$dest/sweep.py" > "$dest/sweep.log"
compare_output sweep.csv
"$py" "$dest/levels.py" > "$dest/levels.log"
compare_output levels.csv
"$py" "$dest/forms.py" > "$dest/forms.log"
compare_output forms.json
"$py" "$dest/rankone.py" > "$dest/rankone.log"
compare_output rankone.json
exit "$failed"
