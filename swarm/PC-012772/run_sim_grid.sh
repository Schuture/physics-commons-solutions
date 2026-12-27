#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
TMP="${1:-$ROOT/.tmp_sim}"
BIN="$ROOT/pbh_3body"
S1="$TMP/raw_s1"
S2="$TMP/raw_s2"
CONV="$TMP/conv"
mkdir -p "$S1" "$S2" "$CONV" "$ROOT/data"

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"

# Build if missing or older than source
if [[ ! -x "$BIN" || "$ROOT/src/pbh_3body.cpp" -nt "$BIN" ]]; then
  g++ -O3 -march=native -fopenmp "$ROOT/src/pbh_3body.cpp" -o "$BIN"
fi

echo "=== [1/4] Self-tests ==="
OMP_NUM_THREADS=1 "$BIN" test | tee "$ROOT/data/selftest.log"

echo "=== [2/4] Suite 1: Early cosmological RD triplets (yt in [1.0, 4.0]) ==="
# q=1 (note mu3=0.5 is exact equal-mass m1=m2=m3)
for mu in 0.001 0.003 0.01 0.03 0.1 0.3 0.5 1.0 3.0 10.0 30.0 100.0; do
  "$BIN" suite1 1.0 "$mu" 1.0 4.0 2000 1e-9 10.0 1001 "$S1/s1_q1.0_mu${mu}.csv" 1 1e4 200 100000 1e-6
done
for mu in 0.01 0.1 0.3 0.5 1.0 3.0 10.0 100.0; do
  "$BIN" suite1 3.0 "$mu" 1.0 4.0 1500 1e-9 10.0 2001 "$S1/s1_q3.0_mu${mu}.csv" 1 1e4 200 100000 1e-6
done
for mu in 0.01 0.1 0.5 1.0 10.0 100.0; do
  "$BIN" suite1 10.0 "$mu" 1.0 4.0 1500 1e-9 10.0 3001 "$S1/s1_q10.0_mu${mu}.csv" 1 1e4 200 100000 1e-6
done
for mu in 0.01 0.1 0.5 1.0 10.0 100.0; do
  "$BIN" suite1 100.0 "$mu" 1.0 4.0 1500 1e-9 10.0 4001 "$S1/s1_q100.0_mu${mu}.csv" 1 1e4 200 100000 1e-6
done

echo "=== [3/4] Suite 2: Early-halo binary-single scattering ==="
# Helper to compute rp_max = max(5.0, 2.5 * 0.5 * mu^(2/3)*(1+mu)^(-1/3)/j0^(2/3))
rp_max_for() {
  python3 -c "mu=$1; j0=$2; r=0.5*(mu**(2/3))*((1+mu)**(-1/3))/(j0**(2/3)); print(f'{max(5.0, 2.5*r):.3f}')"
}

# Primary curve: q=1, j0=0.01, v=0.1 across 6 decades in mu3
for mu in 0.0001 0.0003 0.001 0.003 0.01 0.03 0.1 0.3 0.5 1.0 3.0 10.0 30.0 100.0; do
  rmax=$(rp_max_for "$mu" 0.01)
  "$BIN" suite2 1.0 "$mu" 0.01 0.1 0.02 "$rmax" 0 1500 1e-9 5001 "$S2/s2_q1.0_mu${mu}_j0.01_v0.1_rp0.02_${rmax}_m0.csv" 500 80000 1e-6
done
# Unequal binary mass ratio q=10, q=100 at j0=0.01, v=0.1
for q in 10.0 100.0; do
  for mu in 0.001 0.01 0.1 0.5 1.0 10.0 100.0; do
    rmax=$(rp_max_for "$mu" 0.01)
    "$BIN" suite2 "$q" "$mu" 0.01 0.1 0.02 "$rmax" 0 1000 1e-9 6001 "$S2/s2_q${q}_mu${mu}_j0.01_v0.1_rp0.02_${rmax}_m0.csv" 500 80000 1e-6
  done
done
# Sweep j0 and v_inf at q=1
for j0 in 0.001 0.1; do
  for mu in 0.001 0.01 0.1 0.5 10.0; do
    rmax=$(rp_max_for "$mu" "$j0")
    "$BIN" suite2 1.0 "$mu" "$j0" 0.1 0.02 "$rmax" 0 1000 1e-9 7001 "$S2/s2_q1.0_mu${mu}_j${j0}_v0.1_rp0.02_${rmax}_m0.csv" 500 80000 1e-6
  done
done
for v in 0.03 0.3 1.0; do
  for mu in 0.001 0.01 0.1 0.5 10.0; do
    rmax=$(rp_max_for "$mu" 0.01)
    "$BIN" suite2 1.0 "$mu" 0.01 "$v" 0.02 "$rmax" 0 1000 1e-9 8001 "$S2/s2_q1.0_mu${mu}_j0.01_v${v}_rp0.02_${rmax}_m0.csv" 500 80000 1e-6
  done
done

echo "=== [4/4] Convergence & Systematic Tests ==="
# Suite 1 rtol, s_off_mult, eps_hop, N, RD+MD
for rt in 1e-8 1e-9 1e-10; do
  "$BIN" suite1 1.0 0.5 1.5 4.0 2000 "$rt" 10.0 9001 "$CONV/s1_rt_${rt}.csv" 1 1e4 200 100000 1e-6
done
for soff in 5.0 10.0 20.0; do
  "$BIN" suite1 1.0 0.5 1.5 4.0 1500 1e-9 "$soff" 9002 "$CONV/s1_soff_${soff}.csv" 1 1e4 200 100000 1e-6
done
for eh in 0.0 1e-5 1e-6 1e-7; do
  "$BIN" suite1 1.0 0.5 1.5 4.0 1000 1e-9 10.0 9003 "$CONV/s1_ehop_${eh}.csv" 1 1e4 200 120000 "$eh"
done
for ns in 500 1000 2000 4000; do
  "$BIN" suite1 1.0 0.5 1.5 4.0 "$ns" 1e-9 10.0 9004 "$CONV/s1_N_${ns}.csv" 1 1e4 200 100000 1e-6
done
for d12 in 10 100 1000 10000; do
  "$BIN" suite1 1.0 0.5 1.5 4.0 1500 1e-9 10.0 9005 "$CONV/s1_rdmd_d${d12}.csv" 2 "$d12" 200 100000 1e-6
done
for mt in 200 1000; do
  "$BIN" suite1 1.0 100.0 1.5 4.0 1000 1e-9 10.0 9006 "$CONV/s1_mu100_mt${mt}.csv" 1 1e4 "$mt" 120000 1e-6
done

# Suite 2 rtol, eps_hop, max_t_mult, rp_mode, N
for rt in 1e-8 1e-9 1e-10; do
  "$BIN" suite2 1.0 0.5 0.01 0.1 0.02 15.0 0 1500 "$rt" 9101 "$CONV/s2_rt_${rt}.csv" 500 80000 1e-6
done
for eh in 0.0 1e-5 1e-6 1e-7; do
  "$BIN" suite2 1.0 0.5 0.01 0.1 0.02 15.0 0 1000 1e-9 9102 "$CONV/s2_ehop_${eh}.csv" 500 80000 "$eh"
done
for mt in 200 500 1500; do
  "$BIN" suite2 1.0 0.5 0.01 0.1 0.02 15.0 0 1500 1e-9 9103 "$CONV/s2_mt_${mt}.csv" "$mt" 120000 1e-6
done
"$BIN" suite2 1.0 0.5 0.01 0.1 0.02 15.0 1 2000 1e-9 9104 "$CONV/s2_rpmode1.csv" 500 80000 1e-6
for ns in 500 1000 2000 4000; do
  "$BIN" suite2 1.0 0.5 0.01 0.1 0.02 15.0 0 "$ns" 1e-9 9105 "$CONV/s2_N_${ns}.csv" 500 80000 1e-6
done

echo "=== Analyzing kernels ==="
python3 "$ROOT/src/analyze_kernels.py" --s1-dir "$S1" --s2-dir "$S2" --out-dir "$ROOT/data"
echo "=== DONE ==="
