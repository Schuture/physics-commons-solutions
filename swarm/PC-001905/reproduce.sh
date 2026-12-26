#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
TMP="${1:-.tmp/PC-001905}"
export TMPDIR="$TMP"
mkdir -p "$TMP" submission/PC-001905/data

echo "[1/4] Compiling sim_glass.cpp and epm.cpp..."
g++ -O3 -std=c++17 -Wall -Wextra -o "$TMP/sim_glass" submission/PC-001905/sim_glass.cpp -lm
g++ -O3 -std=c++17 -Wall -Wextra -o "$TMP/epm" submission/PC-001905/epm.cpp -lm

echo "[2/4] Running unit selftests..."
"$TMP/sim_glass" selftest
"$TMP/epm" selftest

echo "[3/4] Note: Full ensemble regeneration (9 POLY N=1600 + 2 POLY N=3600 + 3 BLJ N=1600 AQS + FM/SM/TM probes + kernels)"
echo "      takes ~25 min on 3 cores (~75 CPU-min). If cached outputs already exist in $TMP, skipping directly to EPM suite."
if [ ! -f "$TMP/pr_poly_0065_s3_fm564_s.dat" ]; then
  for TP_TAG_SW in "0.25 025 1500" "0.12 012 3000" "0.065 0065 6000"; do
    set -- $TP_TAG_SW; TP=$1; TAG=$2; SW=$3
    for S in 1 2 3; do
      "$TMP/sim_glass" prepare --model poly --N 1600 --Tp "$TP" --sweeps "$SW" --pswap 0.2 --seed "$S" --out "$TMP/poly_${TAG}_s${S}.cfg"
      "$TMP/sim_glass" aqs --in "$TMP/poly_${TAG}_s${S}.cfg" --gmax 0.35 --dg 0.0005 --M 8 --out "$TMP/aqs_poly_${TAG}_s${S}.dat" --drops "$TMP/dr_poly_${TAG}_s${S}.dat" --out_ss "$TMP/poly_${TAG}_s${S}_ss.cfg" --stride 10
      "$TMP/sim_glass" probe --in "$TMP/poly_${TAG}_s${S}.cfg" --M 4 --Rin 5.6419 --Rbuf 5.6419 --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 --out_sites "$TMP/pr_poly_${TAG}_s${S}_fm564_s.dat" --out_seq "$TMP/pr_poly_${TAG}_s${S}_fm564_q.dat"
    done
    for S in 2 3; do
      "$TMP/sim_glass" probe --in "$TMP/poly_${TAG}_s${S}_ss.cfg" --M 4 --Rin 5.6419 --Rbuf 5.6419 --matrix fm --nphi 12 --nevents 1 --dg 0.001 --gcap 0.25 --out_sites "$TMP/or_poly_${TAG}_s${S}_fm564_s.dat" --out_seq "$TMP/or_poly_${TAG}_s${S}_fm564_q.dat"
    done
  done
  "$TMP/sim_glass" prepare --model blj --N 1600 --Tp 0.70 --mdtime 50 --seed 1 --out "$TMP/blj_070_s1.cfg"
  "$TMP/sim_glass" aqs --in "$TMP/blj_070_s1.cfg" --gmax 0.35 --dg 0.0005 --M 8 --out "$TMP/aqs_blj_070_s1.dat" --drops "$TMP/dr_blj_070_s1.dat" --stride 10
  "$TMP/sim_glass" probe --in "$TMP/blj_070_s1.cfg" --M 4 --Rin 5.586 --Rbuf 5.586 --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 --out_sites "$TMP/pr_blj_070_s1_fm559_s.dat" --out_seq "$TMP/pr_blj_070_s1_fm559_q.dat"
  "$TMP/sim_glass" prepare --model blj --N 1600 --Tp 0.37 --mdtime 150 --Tstart 0.70 --seed 1 --out "$TMP/blj_037_s1.cfg"
  "$TMP/sim_glass" aqs --in "$TMP/blj_037_s1.cfg" --gmax 0.35 --dg 0.0005 --M 8 --out "$TMP/aqs_blj_037_s1.dat" --drops "$TMP/dr_blj_037_s1.dat" --stride 10
  "$TMP/sim_glass" probe --in "$TMP/blj_037_s1.cfg" --M 4 --Rin 5.586 --Rbuf 5.586 --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 --out_sites "$TMP/pr_blj_037_s1_fm559_s.dat" --out_seq "$TMP/pr_blj_037_s1_fm559_q.dat"
fi

echo "[4/4] Running complete zero-fit EPM suite, ablations, convergence & summary.json..."
python3 submission/PC-001905/run_epm_suite.py
