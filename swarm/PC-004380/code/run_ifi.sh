#!/usr/bin/env bash
# Single-thread regeneration. All output paths are relative to the package.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .build data/ifi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/.build"
compiler="${CXX:-g++}"
if [[ $# -gt 1 || ($# -eq 1 && "$1" != "--smoke") ]]; then
    echo "Usage: bash code/run_ifi.sh [--smoke]" >&2
    exit 2
fi
"$compiler" -O3 -std=c++17 -fno-math-errno -fcx-limited-range code/ifi_batches.cpp -o .build/ifi
"$compiler" -O3 -std=c++17 code/replay_conv.cpp -o .build/replay

# Test focused weights on the same event streams as the full observable loop.
.build/ifi selftest
.build/ifi compare .build/mu_control.json mu 1e-4 1 999 20000 50000 30000
.build/ifi compare .build/b_control.json b 1e-4 1 1000 2000 5000 3000
.build/ifi compare .build/c_control.json c 1e-4 1 1001 2000 5000 3000

if [[ "${1:-}" == "--smoke" ]]; then
    .build/ifi net .build/small.json mu 1e-4 2 550001 256 1024 4096
    exit 0
fi

# Use a staging directory so a failed generation cannot truncate packaged data.
.build/replay .build/replay.json
.build/ifi net .build/check_mu_small.json mu 1e-4 8 190001 4096 65536 262144
.build/ifi net .build/check_mu_eps3.json mu 1e-3 8 191001 4096 65536 262144
.build/ifi net .build/check_mu_eps5.json mu 1e-5 8 192001 4096 65536 262144
.build/ifi net .build/check_mu_eps6.json mu 1e-6 8 193001 4096 65536 262144
.build/ifi net .build/check_b_eps3.json b 1e-3 8 194001 4096 131072 262144
.build/ifi net .build/check_c_eps3.json c 1e-3 8 195001 4096 131072 262144
.build/ifi net .build/check_b_m_mu.json b 1e-4 8 196001 4096 131072 262144 0.1056583755
.build/ifi net .build/check_c_m_mu.json c 1e-4 8 197001 4096 131072 262144 0.1056583755
.build/ifi net .build/mu.json mu 1e-4 16 210001 16384 262144 2097152
.build/ifi net .build/c.json c 1e-4 16 220001 16384 262144 1048576
.build/ifi net .build/b.json b 1e-4 16 230001 16384 131072 524288
for f in replay check_mu_small check_mu_eps3 check_mu_eps5 check_mu_eps6 check_b_eps3 check_c_eps3 check_b_m_mu check_c_m_mu mu c b; do mv ".build/$f.json" "data/ifi/$f.json"; done
