#!/usr/bin/env bash
# Build cGENIE (derpycode/cgenie.muffin) for the physics-only worbe2 (36x36x8) configuration
# used in PC-016009.
#
# Usage:
#   ./build_cgenie.sh [CGENIE_ROOT] [NETCDF_DIR]
#
# Example (using a conda-forge env containing gfortran, gcc, make, libnetcdf, netcdf-fortran):
#   ./build_cgenie.sh /path/to/cgenie.muffin /path/to/cgenie-env
set -euo pipefail

CGENIE_COMMIT="41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de"
CGENIE_ROOT="${1:-${CGENIE_ROOT:-$(pwd)/cgenie.muffin}}"
NETCDF_DIR="${2:-${NETCDF_DIR:-$(dirname "$(dirname "$(command -v nf-config || echo /usr/local/bin/nf-config)")")}}"

if [ ! -d "$CGENIE_ROOT/.git" ]; then
    mkdir -p "$(dirname "$CGENIE_ROOT")"
    git clone https://github.com/derpycode/cgenie.muffin.git "$CGENIE_ROOT"
fi

git -C "$CGENIE_ROOT" checkout "$CGENIE_COMMIT"

# Python 3 compatibility patch for dependency helper finc.py (no model Fortran source modified)
sed -i 's/print return_string/print(return_string)/' "$CGENIE_ROOT/genie-main/finc.py"

cd "$CGENIE_ROOT/genie-main"
make genie.exe \
    GENIE_ROOT="$CGENIE_ROOT" \
    NETCDF_DIR="$NETCDF_DIR" \
    F77=gfortran \
    CC=gcc \
    CXX=g++ \
    BUILD=SHIP \
    MACHINE=LINUX \
    GENIE_FFLAGS="-fallow-argument-mismatch" \
    GENIE_LDFLAGS="-Wl,-rpath,$NETCDF_DIR/lib -Wl,--allow-shlib-undefined" \
    GENIE_FPPFLAGS="-DGENIENX=36 -DGENIENY=36 -DGENIENL=1 -DGOLDSTEINNLONS=36 -DGOLDSTEINNLATS=36 -DGOLDSTEINNLEVS=8 -DGOLDSTEINNTRACS=2"

echo "Built: $CGENIE_ROOT/genie-main/genie.exe (commit $CGENIE_COMMIT)"
