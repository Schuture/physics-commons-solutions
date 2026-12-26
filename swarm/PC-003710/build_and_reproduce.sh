#!/usr/bin/env bash
# Default mode checks saved data and code. --full also regenerates the new runs.
# --data-only performs all tabular checks with the Python standard library.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if (( $# > 1 )) || [[ -n "${1:-}" && "${1:-}" != "--full" && "${1:-}" != "--data-only" ]]; then
    echo "Usage: bash build_and_reproduce.sh [--data-only | --full]" >&2
    exit 2
fi
# Build in a private temporary directory without changing the data archive.
base="${TMPDIR:-$PWD}"
mkdir -p "$base"
work="$(mktemp -d "$base/pc003710.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
echo "=== Regenerating the numerical tables in memory ==="
python3 review_mu030.py --check
python3 review_extended.py --check
python3 archive_controls.py --check
python3 analyze_runs.py data > "$work/analysis.txt"
if [[ "${1:-}" == "--data-only" ]]; then
    exit 0
fi
echo "=== Exact symbolic checks ==="
python3 verify_kernel_algebra.py
echo "=== C++17 checks ==="
g++ -O3 -march=native -std=c++17 -fopenmp -DKCL_LARGE_WORK su3_kcl.cpp -o "$work/su3_kcl" -lopenblas
"$work/su3_kcl" --mode selftest
if [[ "${1:-}" == "--full" ]]; then
    echo "=== Rerunning the added 4^4 calculations (single threaded) ==="
    replay_dir="${KCL_OUTPUT_DIR:-$PWD/replay}"
    bash rerun_review.sh "$work/su3_kcl" "$replay_dir"
    KCL_REPLAY_DIR="$replay_dir" python3 review_extended.py > "$replay_dir/audit_extended.md"
    echo "Replay and analysis saved in $replay_dir"
fi
