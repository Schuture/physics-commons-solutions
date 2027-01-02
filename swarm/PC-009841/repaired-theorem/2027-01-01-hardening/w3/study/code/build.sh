#!/usr/bin/env bash
# Run from the workspace root. All downloads are public library packages.
set -eu -o pipefail
src=$(cd "$(dirname "$0")" && pwd)
work="$PWD/.tmp/w3"
mkdir -p "$work" "$work/home" "$work/cache"
export HOME="$work/home" XDG_CACHE_HOME="$work/cache" TMPDIR="$work"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
compiler=${CXX:-g++}
args=(-O3 -std=c++17 -Wall -Wextra -fopenmp -fno-fast-math -ffp-contract=off -fno-strict-aliasing -I"$src")
if [ -n "${FLINT_PREFIX:-}" ]; then
    dep="${DEPS_PREFIX:-${CONDA_PREFIX:-$(python3 -c 'import sys; print(sys.prefix)')}}"
    prefix="$FLINT_PREFIX"
    includes=(-I"$prefix/include/flint" -I"$prefix/include" -I"$dep/include")
    links=(-Wl,-rpath,"$prefix/lib" -L"$prefix/lib" -Wl,-rpath,"$dep/lib" -L"$dep/lib" -lflint -lmpfr -lgmp)
else
    # Tested with the supplied Anaconda Python and its C headers.
    python=${PYTHON:-./files/python}
    dep="${DEPS_PREFIX:-${CONDA_PREFIX:-$(python3 -c 'import sys; print(sys.prefix)')}}"
    if [ ! -x "$work/env/bin/python" ]; then
        "$python" -m venv "$work/env"
    fi
    if ! "$work/env/bin/python" -c 'import flint, sys; sys.exit(flint.__version__ != "0.9.0" or flint.__FLINT_VERSION__ != "3.6.0")' 2>/dev/null; then
        echo 'python-flint==0.9.0 --hash=sha256:376b88cacd30612479e839ffdba887599d3f9c8c0e214852bf80bb2b194e4d76' > "$work/wheel.txt"
        "$work/env/bin/python" -m pip install --disable-pip-version-check --no-cache-dir \
            --require-hashes --no-deps --only-binary=:all: -r "$work/wheel.txt"
    fi
    libs=$("$work/env/bin/python" -c 'import flint, pathlib; print(pathlib.Path(flint.__file__).parents[1]/"python_flint.libs")')
    fl="$work/flint-3.6.0"
    if [ ! -f "$fl/src/flint-config.h" ]; then
        if [ ! -f "$work/flint.tar.gz" ]; then
            curl -fLsS -o "$work/flint.tar.gz" \
                https://github.com/flintlib/flint/releases/download/v3.6.0/flint-3.6.0.tar.gz
        fi
        echo "b95e2c7792f5eea4a1c8d2d42c4098434756832e57a094b295eb5dfdc9b4c36b  $work/flint.tar.gz" | sha256sum -c -
        tar -C "$work" -xf "$work/flint.tar.gz"
        (cd "$fl" && ./configure --with-gmp="$dep" --with-mpfr="$dep" --prefix="$work/native" > "$work/configure.log")
    fi
    includes=(-I"$fl/src" -I"$dep/include")
    links=(-Wl,--disable-new-dtags,-rpath,"$libs" "$libs"/libflint-*.so* "$libs"/libmpfr-*.so* "$libs"/libgmp-*.so*)
fi
if [ "${W3_REPLAY_ONLY:-0}" != 1 ]; then
    "$compiler" "${args[@]}" "${includes[@]}" "$src/verify.cpp" -o "$work/verify" "${links[@]}"
    echo "Built $work/verify"
fi
if [ "${W3_SANITIZE:-0}" = 1 ]; then
    args+=(-fsanitize=undefined -fno-sanitize-recover=undefined -D_GLIBCXX_ASSERTIONS)
fi
"$compiler" "${args[@]}" "${includes[@]}" "$src/replay.cpp" -o "$work/replay" "${links[@]}"
echo "Built $work/replay"
