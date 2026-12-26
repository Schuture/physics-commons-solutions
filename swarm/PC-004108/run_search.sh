#!/usr/bin/env bash
# Do not overwrite the archived candidate identities used in the review.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=${OUT:-build/search}
mkdir -p "$out"
if [[ ! -x build/global_csp || global_csp.cpp -nt build/global_csp || ch4_pimc.hpp -nt build/global_csp ]]; then bash build.sh global_csp; fi
build/global_csp "$out/fresh_q.json" 0.060 50 0 4 48 2026 quantum | tee "$out/global_q.log"
build/global_csp "$out/fresh_st.json" 0.060 50 0 1 48 2026 static | tee "$out/global_st.log"
python3 -B analyze_csp.py "$out/fresh_q.json" "$out/fresh_st.json" | tee "$out/screen.txt"
