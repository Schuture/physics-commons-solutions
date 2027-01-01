#!/usr/bin/env bash
# Reproducible 3D Incompressible Nonhelical MHD DNS Campaign for PC-004597
# Enforces strict 2-core swarm cap (OMP_NUM_THREADS=2).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${DNS_TMP_DIR:-.tmp/PC-004597}"
BIN="$OUT/mhd_dns"
mkdir -p "$OUT"

gcc -O3 -march=native -fopenmp -Wall -Wextra "$SCRIPT_DIR/mhd_dns.c" \
    /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
    /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o "$BIN"

export OMP_NUM_THREADS=2

# 1. Built-in exact verification suite
"$BIN" --mode validate --threads 2 --out "$SCRIPT_DIR/dns_validation.json"

# 2. Matched-parameter Pm scan at 64^3 (Pm in {1, 2, 4, 8}, identical forcing eps_in=1.0, k_f=2.0)
"$BIN" --mode run --N 64  --nu 0.006 --eta 0.006 --eps 1.0 --dt 0.004  --t_hydro 3.0 --t_end 21.0 --diag_dt 0.5 --em_seed 1e-3 --threads 2 --out "$OUT/dns_64_pm1"
"$BIN" --mode run --N 64  --nu 0.010 --eta 0.005 --eps 1.0 --dt 0.004  --t_hydro 3.0 --t_end 21.0 --diag_dt 0.5 --em_seed 1e-3 --threads 2 --out "$OUT/dns_64_pm2"
"$BIN" --mode run --N 64  --nu 0.016 --eta 0.004 --eps 1.0 --dt 0.004  --t_hydro 3.0 --t_end 21.0 --diag_dt 0.5 --em_seed 1e-3 --threads 2 --out "$OUT/dns_64_pm4"
"$BIN" --mode run --N 64  --nu 0.024 --eta 0.003 --eps 1.0 --dt 0.004  --t_hydro 3.0 --t_end 19.0 --diag_dt 0.5 --em_seed 1e-3 --threads 2 --out "$OUT/dns_64_pm8"

# 3. Temporal (dt -> dt/2) and spatial (64^3 -> 96^3 full saturation; 128^3 matched early-growth) convergence at Pm = 4
"$BIN" --mode run --N 64  --nu 0.016 --eta 0.004 --eps 1.0 --dt 0.002  --t_hydro 3.0 --t_end 21.0 --diag_dt 0.5 --em_seed 1e-3 --threads 2 --out "$OUT/dns_64_pm4_dt2"
"$BIN" --mode run --N 96  --nu 0.016 --eta 0.004 --eps 1.0 --dt 0.0035 --t_hydro 3.0 --t_end 19.0 --diag_dt 0.5 --em_seed 1e-3 --threads 2 --out "$OUT/dns_96_pm4"
"$BIN" --mode run --N 128 --nu 0.016 --eta 0.004 --eps 1.0 --dt 0.0028 --t_hydro 3.0 --t_end 5.01 --diag_dt 0.5 --em_seed 1e-3 --threads 2 --out "$OUT/dns_128_pm4"
