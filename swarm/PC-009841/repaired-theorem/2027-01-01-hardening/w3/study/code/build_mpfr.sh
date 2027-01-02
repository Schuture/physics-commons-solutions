#!/usr/bin/env bash
set -eu -o pipefail
src=$(cd "$(dirname "$0")" && pwd)
work="$PWD/.tmp/w3"
mkdir -p "$work"
export TMPDIR="$work"
dep="${DEPS_PREFIX:-${CONDA_PREFIX:-$(python3 -c 'import sys; print(sys.prefix)')}}"
for target in verify replay; do
    if [ "$target" = verify ] && [ "${W3_REPLAY_ONLY:-0}" = 1 ]; then
        continue
    fi
    args=()
    if [ "$target" = replay ] && [ "${W3_SANITIZE:-0}" = 1 ]; then
        args+=(-fsanitize=undefined -fno-sanitize-recover=undefined -D_GLIBCXX_ASSERTIONS)
    fi
    "${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra -fopenmp -fno-fast-math -ffp-contract=off \
        -fno-strict-aliasing -DW3_MPFR -I"$src" -I"$dep/include" "${args[@]}" "$src/$target.cpp" \
        -o "$work/${target}_mpfr" -Wl,-rpath,"$dep/lib" -L"$dep/lib" -lmpfr -lgmp
    echo "Built $work/${target}_mpfr"
done
