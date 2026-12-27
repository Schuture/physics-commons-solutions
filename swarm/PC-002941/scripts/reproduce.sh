#!/usr/bin/env bash
# Run from anywhere. Examples from the submission directory
#   ./scripts/reproduce.sh checks
#   ./scripts/reproduce.sh samples ./new-data
#   JOBS=3 ./scripts/reproduce.sh billion ./new-data
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
base=$(cd "$(dirname "$0")"/.. && pwd)
mode=${1:-checks}
out=${2:-"$base/reproduced"}
mkdir -p "$out"
out=$(cd "$out" && pwd)
cd "$base"
export TMPDIR="$out/.tmp" MPLCONFIGDIR="$out/.tmp/mpl" NUMBA_CACHE_DIR="$out/.tmp/numba"
export XDG_CONFIG_HOME="$out/.tmp/config" XDG_CACHE_HOME="$out/.tmp/cache"
mkdir -p "$TMPDIR"

run() {
    local log="$1"
    local script="$2"
    shift 2
    printf 'Running %s %s\n' "$script" "$*"
    python3 -u "scripts/$script.py" "$@" > "$out/$log.txt"
}
checks() {
    local script
    for script in scripts/check_*.py scripts/{bounds,dilute,oblique,refine_static,scan_stack}.py
    do
        script=$(basename "$script" .py)
        run "$script" "$script"
    done
}
samples() {
    local d
    run line_samples line_samples --save "$out/line"
    run stack_samples stack_samples --save "$out/stack"
    for d in 2 3
    do
        run bulk_samples_$d bulk_samples --d "$d" --save "$out/bulk_samples_$d"
        run very_long_$d very_long --d "$d" --save "$out/very_long_$d"
    done
    run ewald ewald --data "$out"
    run kinetic kinetic --data "$out"
    for d in 2 3
    do
        run recombine_$d recombine --d "$d" --data "$out"
    done
}
billion() {
    run long_line long_line --jobs "${JOBS:-3}" --save "$out/long_line"
    run kinetic_line kinetic_line --data "$out"
}
smoke() {
    local d
    run check_1d check_1d
    run check_stack check_stack
    run check_bulk check_bulk
    run line_samples line_samples --seeds 2 --pow2 15 --save "$out/line"
    run stack_samples stack_samples --seeds 2 --pow2 15 --test --save "$out/stack"
    for d in 2 3
    do
        run bulk_samples_$d bulk_samples --d "$d" --small --save "$out/bulk_samples_$d"
        run very_long_$d very_long --d "$d" --small --save "$out/very_long_$d"
    done
    run long_line long_line --jobs 1 --pow2 21 --seeds 2 --save "$out/long_line"
}
figures() {
    run figures figures --data "$out" --figures "$out/figures"
}
case "$mode" in
    checks) checks ;;
    samples) samples ;;
    billion) billion ;;
    smoke) smoke ;;
    figures) figures ;;
    all) checks; samples; billion; figures ;;
    *) echo "Usage: $0 {checks|samples|billion|smoke|figures|all} [output directory]" >&2; exit 2 ;;
esac
printf 'Finished %s in %s\n' "$mode" "$out"
