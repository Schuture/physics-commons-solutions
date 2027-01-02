#!/usr/bin/env bash
# Run in the workspace root. The default action is verification of the saved
# evidence. --full builds and runs both independent arithmetic backends.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
w="$PWD/.tmp/w3"
a="$src/outputs"
b="$a/mpfr"
mkdir -p "$w/home" "$w/cache"
export HOME="$w/home" TMPDIR="$w" XDG_CACHE_HOME="$w/cache"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} OPENBLAS_NUM_THREADS=1
case "${1:-}" in "" | --full) ;; *) echo "usage: bash $0 [--full]" >&2; exit 2;; esac
(cd "$src" && sha256sum -c SHA256SUMS)
for base in "$a" "$b"; do
    (cd "$base" && sha256sum -c signs.sha256)
    python3 "$src/audit.py" "$base" | diff -u "$base/audit.txt" -
done
for program in test_audit budgets compare; do
    python3 "$src/$program.py" | diff -u "$a/$program.txt" -
done
for program in algebra approach; do
    ./files/python "$src/$program.py" | diff -u "$a/$program.txt" -
done
echo "PASS supplied data and algebra"
if [ "${1:-}" = --full ]; then
    bash "$src/build.sh"
    W3_EXE="$w/verify" bash "$src/run.sh" "$w/arb-new"
    (cd "$w/arb-new" && sha256sum -c "$a/signs.sha256")
    bash "$src/build_mpfr.sh"
    W3_EXE="$w/verify_mpfr" bash "$src/run.sh" "$w/mpfr-new"
    (cd "$w/mpfr-new" && sha256sum -c "$b/signs.sha256")
    echo "PASS both complete searches with all output hashes"
fi
