#!/usr/bin/env bash
# Reproducible clone + build script for PC-003809 SEVN population driver
# Pins exact SEVN v2.17.5 commit a0c4cab7b1685171673c5fcc10cfca44217e68e5
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -n "${PC003809_TMP:-}" ]; then
    TMP="${PC003809_TMP}"
elif [ -d "${HERE}/../.tmp" ]; then
    TMP="$(cd "${HERE}/.." && pwd)/.tmp/PC-003809"
else
    TMP="$(cd "${HERE}/../.." && pwd)/.tmp/PC-003809"
fi
SEVN_COMMIT="a0c4cab7b1685171673c5fcc10cfca44217e68e5"
NJOBS="${NJOBS:-2}"

mkdir -p "${TMP}"
if [ ! -d "${TMP}/sevn/.git" ]; then
    git clone https://gitlab.com/sevncodes/sevn.git "${TMP}/sevn"
    git -C "${TMP}/sevn" checkout "${SEVN_COMMIT}"
fi

mkdir -p "${TMP}/sevn/build"
cd "${TMP}/sevn/build"
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j"${NJOBS}"
cmake --install . --prefix "${TMP}/sevn_install"

mkdir -p "${TMP}/driver_build"
cd "${TMP}/driver_build"
cmake "${HERE}" -DCMAKE_BUILD_TYPE=Release -DSEVN_DIR="${TMP}/sevn_install/lib/cmake/sevn"
make -j"${NJOBS}"
echo "[OK] Built ${TMP}/driver_build/sevn_pop_driver"
