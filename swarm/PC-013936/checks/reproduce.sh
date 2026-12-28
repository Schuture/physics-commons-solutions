#!/usr/bin/env bash
# Sequential, single BLAS thread. Writes to an isolated directory.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ -z "${TMPDIR:-}" ]]; then
  mkdir -p .tmp
  export TMPDIR="$PWD/.tmp"
fi
output=$(mktemp -d "$TMPDIR/ll-counts.XXXXXXXX")
echo "Output directory $output"
cd "$(dirname "$0")"
for gamma in 1/4 1/2 1 2 3 4 5 10
do
  python3 certify.py "$gamma" 170 31
done | tee "$output/certified.txt"
{
  python3 finite.py 3 2 170 31
  python3 finite.py 3 3 170 31
  python3 finite.py 4 3 170 31
  python3 finite.py 6 3 170 31
} | tee "$output/finite.txt"
python3 absolute.py 260 41 | tee "$output/absolute.txt"
python3 variance.py 185 31 | tee "$output/variance.txt"
python3 readback.py "$output"
