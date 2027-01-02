#!/usr/bin/env bash
# Build a matched native FLINT and headers in a separate project and
# run a complete certificate there. Requires local GMP and MPFR headers.
set -eu -o pipefail
src=$(cd "$(dirname "$0")" && pwd)
work="$PWD/.tmp/w3"
mkdir -p "$work" "$work/home" "$work/cache"
export HOME="$work/home" XDG_CACHE_HOME="$work/cache" TMPDIR="$work"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
dep="${DEPS_PREFIX:-${CONDA_PREFIX:-$(python3 -c 'import sys; print(sys.prefix)')}}"
jobs=${JOBS:-8}
case "$jobs" in [1-8]) ;; *) echo 'JOBS must be between 1 and 8' >&2; exit 1;; esac
if [ ! -f "$work/flint.tar.gz" ]; then
    curl -fLsS -o "$work/flint.tar.gz" \
        https://github.com/flintlib/flint/releases/download/v3.6.0/flint-3.6.0.tar.gz
fi
echo "b95e2c7792f5eea4a1c8d2d42c4098434756832e57a094b295eb5dfdc9b4c36b  $work/flint.tar.gz" | sha256sum -c -
dest="$work/native-proof"
mkdir -p "$dest"
prefix="$dest/install"
fl="$dest/flint-3.6.0"
if [ ! -f "$prefix/lib/libflint.so" ]; then
    if [ ! -f "$fl/Makefile" ]; then
        tar -C "$dest" -xf "$work/flint.tar.gz"
        (cd "$fl" && ./configure --disable-debug --with-gmp="$dep" --with-mpfr="$dep" \
            --prefix="$prefix" >"$dest/configure.log" 2>&1)
    fi
    (cd "$fl" && make -j"$jobs" install > "$dest/make.log" 2>&1) || {
        tail -40 "$dest/make.log" >&2
        exit 1
    }
fi
date
cd "$dest"
FLINT_PREFIX="$prefix" DEPS_PREFIX="$dep" bash "$src/build.sh"
ldd .tmp/w3/verify | grep -E 'lib(flint|mpfr|gmp)'
OMP_NUM_THREADS="$jobs" bash "$src/run.sh" output
(cd output && sha256sum -c "$src/outputs/signs.sha256")
date
