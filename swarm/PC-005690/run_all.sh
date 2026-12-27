#!/usr/bin/env bash
# Recompute the documented quantities or run the integrators, serially.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
src="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${OUT_DIR:-$src/repro_out}"
mode="${1:---smoke}"
case "$mode" in
    --audit|--smoke|--short|--key|--full|--archive) ;;
    --case) test -n "${2:-}" || { echo 'Specify a tag in cases.tsv' >&2; exit 2; } ;;
    *) echo "Usage: bash run_all.sh [--audit|--smoke|--short|--key|--full|--archive|--case TAG]" >&2
       exit 2 ;;
esac
mkdir -p "$out"
out="$(cd "$out" && pwd)"
if [[ "$out" == "$src/data" ]]; then
    echo 'Use a separate output directory to preserve the archive.' >&2
    exit 2
fi
mkdir -p "$out/runs" "$out/profiles" "$out/logs" "$out/short"

run_algebra() {
    python3 "$src/theory_exact.py" "$out/theory_table.json"
    python3 "$src/step_certificate.py" "$out/step_bounds.json"
    python3 "$src/moment_tests.py" "$out/moment_tests.json"
}

if [[ "$mode" == --audit ]]; then
    run_algebra
    python3 "$src/analyze_pc005690.py" "$src/data" --require full --out "$out/summary.json"
    python3 "$src/tables.py" --data "$out" --check
    python3 "$src/verify_revision.py" "$out" --archive
    exit 0
fi

g++ -std=c++17 -O3 "$src/dmfe_fast.cpp" -o "$out/dmfe_fast"
if [[ "$mode" == --smoke || "$mode" == --short || "$mode" == --full || "$mode" == --archive ]]; then
    g++ -std=c++17 -O3 "$src/dmfe_uniform.cpp" -o "$out/dmfe_uniform"
    "$out/dmfe_uniform" 2 5 0.5 0.96 0.025 20 > "$out/short/unif_dt025.dat"
    "$out/dmfe_fast" 2 5 0.5 0.96 20 128 0.04 > "$out/short/fast_t20.dat"
    "$out/dmfe_fast" 2 3 1.0 -1 100 96 0.06 > "$out/short/smoke_p2_inf.dat"
    "$out/dmfe_fast" 2 3 0.5 1.06 1e3 96 0.06 > "$out/short/smoke_p23_106.dat"
    if [[ "$mode" == --smoke ]]; then
        python3 "$src/verify_revision.py" "$out" --smoke
        exit 0
    fi
    "$out/dmfe_uniform" 2 5 0.5 0.96 0.05 20 > "$out/short/unif_dt05.dat"
    "$out/dmfe_uniform" 2 5 0.5 0.96 0.0125 20 > "$out/short/unif_dt0125.dat"
    python3 "$src/verify_revision.py" "$out" --short
    if [[ "$mode" == --short ]]; then exit 0; fi
fi

if [[ "$mode" != --case ]]; then run_algebra; fi
found=0
while IFS=$'\t' read -r group tag p s lam temp target grid du scale profile; do
    if [[ "$group" == group ]]; then continue; fi
    if [[ "$mode" == --case && "$tag" != "$2" ]]; then continue; fi
    if [[ "$mode" == --key && "$group" != key ]]; then continue; fi
    if [[ "$mode" == --full && "$group" != key && "$group" != grid ]]; then continue; fi
    found=1
    dump=''
    if [[ "$profile" != - ]]; then dump="$out/profiles/$profile"; fi
    echo "Running $tag"
    "$out/dmfe_fast" "$p" "$s" "$lam" "$temp" "$target" "$grid" "$du" "$dump" 2.0 "$scale" \
        > "$out/runs/$tag.dat" 2> "$out/logs/$tag.log"
    tail -n1 "$out/runs/$tag.dat"
done < "$src/cases.tsv"
if [[ "$found" == 0 ]]; then echo "Unknown tag in cases.tsv" >&2; exit 2; fi
if [[ "$mode" == --case ]]; then
    python3 "$src/analyze_pc005690.py" "$out"
else
    required=full
    if [[ "$mode" == --key ]]; then required=key; fi
    python3 "$src/analyze_pc005690.py" "$out" --require "$required"
    python3 "$src/verify_revision.py" "$out" "--$required"
fi
