#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "=== 1. Compile cloud_dns.c (FFTW3 + OpenMP) ==="
gcc -O3 -march=native -fopenmp -Wall -Wno-unused-result code/cloud_dns.c \
  -L/lib/x86_64-linux-gnu -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm \
  -o code/cloud_dns

echo "=== 2. Quick numerical validation: Taylor-Green vortex 2nd-order convergence (IF-RK2 and IF-AB2) ==="
mkdir -p .tmp_repro
for dt_n in "0.04 25" "0.02 50" "0.01 100" "0.0025 400"; do
  set -- $dt_n
  ./code/cloud_dns --N 32 --mode 6 --Np 0 --nu 0.05 --dt "$1" --nsteps "$2" \
    --diag_every "$(( $2 / 5 ))" --spec_every 0 --nthreads 1 --out ".tmp_repro/tgv_rk2_${1}" > /dev/null
  ./code/cloud_dns --N 32 --mode 6 --Np 0 --nu 0.05 --dt "$1" --nsteps "$2" --ab2 1 \
    --diag_every "$(( $2 / 5 ))" --spec_every 0 --nthreads 1 --out ".tmp_repro/tgv_ab2_${1}" > /dev/null
done
python3 - << 'PY'
import pandas as pd, numpy as np
for sch in ("rk2", "ab2"):
    d = {k: pd.read_csv(f".tmp_repro/tgv_{sch}_{k}_ts.csv") for k in ["0.04","0.02","0.01","0.0025"]}
    ref = d["0.0025"]["E"].iloc[-1]
    e0 = d["0.0025"]["E"].iloc[0]; eps0 = d["0.0025"]["eps"].iloc[0]
    assert abs(e0 - 0.125) < 1e-12 and abs(eps0 - 0.0375) < 1e-12, (sch, e0, eps0)
    errs = [abs(d[k]["E"].iloc[-1] - ref) for k in ["0.04","0.02","0.01"]]
    ord1, ord2 = np.log2(errs[0]/errs[1]), np.log2(errs[1]/errs[2])
    print(f"TGV {sch.upper()} exact t=0: E={e0:.6f}, eps={eps0:.6f}; orders: {ord1:.2f}, {ord2:.2f}")
    assert ord1 > 1.9 and ord2 > 1.9
PY
rm -rf .tmp_repro

echo "=== 3. Verify all summary CSVs and figures from bundled data/ ==="
python3 code/analyze_submission.py
echo "=== DONE ==="
