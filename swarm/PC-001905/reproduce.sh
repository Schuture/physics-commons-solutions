#!/usr/bin/env bash
# End-to-end single-threaded reproducibility script for PC-001905.
# Usage:
#   bash reproduce.sh                  # Compile, selftest, and regenerate data/summary.json & CSVs from data/raw/
#   bash reproduce.sh --from-scratch   # Also regenerate all atomistic configs, AQS, FM/SM/TM probes, kernels, w/L/dg checks from scratch
#   bash reproduce.sh --from-scratch /path/to/raw_dir /path/to/tmp_dir
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FROM_SCRATCH=0
if [ "${1:-}" = "--from-scratch" ]; then
  FROM_SCRATCH=1
  shift
fi

RAW="${1:-$SCRIPT_DIR/data/raw}"
TMP="${2:-$SCRIPT_DIR/.tmp_build}"
OUT="$SCRIPT_DIR/data"
export TMPDIR="$TMP"
mkdir -p "$RAW" "$TMP" "$OUT"

echo "[1/4] Compiling sim_glass.cpp and epm.cpp..."
g++ -O3 -std=c++17 -Wall -Wextra -o "$TMP/sim_glass" "$SCRIPT_DIR/sim_glass.cpp" -lm
g++ -O3 -std=c++17 -Wall -Wextra -o "$TMP/epm" "$SCRIPT_DIR/epm.cpp" -lm

echo "[2/4] Running unit selftests..."
"$TMP/sim_glass" selftest
"$TMP/epm" selftest

# Helper: extract G0 from header of an AQS or probe file
extract_G0() {
  awk 'NR==1{for(i=1;i<=NF;i++) if($i~/^G0=/){sub(/^G0=/,"",$i); print $i; exit}}' "$1"
}

NEED_GEN=$FROM_SCRATCH
if [ ! -f "$RAW/pr_poly_0065_s3_fm564_s.dat" ] || \
   [ ! -f "$RAW/pr_poly_0065_s1_sm_s.dat" ] || \
   [ ! -f "$RAW/pr_poly_0065_s1_tm_s.dat" ] || \
   [ ! -f "$RAW/pr_blj_037_s2_fm559_s.dat" ] || \
   [ ! -f "$RAW/or_poly_025_s1_fm564_s.dat" ] || \
   [ ! -f "$RAW/or_blj_070_s1_fm559_s.dat" ] || \
   [ ! -f "$RAW/or_blj_037_s1_fm559_s.dat" ]; then
  NEED_GEN=1
fi

if [ "$NEED_GEN" -eq 1 ]; then
  echo "[3/4] Generating full atomistic ensemble, FM/SM/TM probes, oracles, kernels, and convergence checks in $RAW..."

  # --- 2D-POLY N=1600 (Tp = 0.25, 0.12, 0.065; seeds 1, 2, 3) ---
  for TP_TAG_SW in "0.25 025 1500" "0.12 012 3000" "0.065 0065 6000"; do
    set -- $TP_TAG_SW; TP=$1; TAG=$2; SW=$3
    for S in 1 2 3; do
      "$TMP/sim_glass" prepare --model poly --N 1600 --Tp "$TP" --sweeps "$SW" --pswap 0.2 --seed "$S" \
        --out "$RAW/poly_${TAG}_s${S}.cfg"
      "$TMP/sim_glass" aqs --in "$RAW/poly_${TAG}_s${S}.cfg" --gmax 0.35 --dg 0.0005 --M 8 \
        --out "$RAW/aqs_poly_${TAG}_s${S}.dat" --drops "$RAW/dr_poly_${TAG}_s${S}.dat" \
        --out_ss "$RAW/poly_${TAG}_s${S}_ss.cfg" --stride 10
      "$TMP/sim_glass" probe --in "$RAW/poly_${TAG}_s${S}.cfg" --M 4 --Rin 5.6419 --Rbuf 5.6419 \
        --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
        --out_sites "$RAW/pr_poly_${TAG}_s${S}_fm564_s.dat" --out_seq "$RAW/pr_poly_${TAG}_s${S}_fm564_q.dat"
    done
    for S in 1 2 3; do
      "$TMP/sim_glass" probe --in "$RAW/poly_${TAG}_s${S}_ss.cfg" --M 4 --Rin 5.6419 --Rbuf 5.6419 \
        --matrix fm --nphi 12 --nevents 1 --dg 0.001 --gcap 0.25 \
        --out_sites "$RAW/or_poly_${TAG}_s${S}_fm564_s.dat" --out_seq "$RAW/or_poly_${TAG}_s${S}_fm564_q.dat"
    done

    # Buffered soft-matrix (k_soft = 0.10 * G0) and thawed-matrix (h_thaw = 0.01 * G0) probes on seed 1
    G0="$(extract_G0 "$RAW/aqs_poly_${TAG}_s1.dat")"
    KSOFT="$(python3 -c "print(f'{0.10*float(\"$G0\"):.6f}')")"
    HTHAW="$(python3 -c "print(f'{0.01*float(\"$G0\"):.6f}')")"
    echo "  poly_${TAG}_s1: G0=$G0 -> k_soft(0.10*G0)=$KSOFT, h_thaw(0.01*G0)=$HTHAW"
    "$TMP/sim_glass" probe --in "$RAW/poly_${TAG}_s1.cfg" --M 4 --Rin 5.6419 --Rbuf 9.5 \
      --matrix sm --ksoft "$KSOFT" --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/pr_poly_${TAG}_s1_sm_s.dat" --out_seq "$RAW/pr_poly_${TAG}_s1_sm_q.dat"
    "$TMP/sim_glass" probe --in "$RAW/poly_${TAG}_s1.cfg" --M 4 --Rin 5.6419 --Rbuf 9.5 \
      --matrix tm --hthaw "$HTHAW" --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/pr_poly_${TAG}_s1_tm_s.dat" --out_seq "$RAW/pr_poly_${TAG}_s1_tm_q.dat"

    # Coarse-graining w-convergence probes on seed 1 (M=8 Rin=2.8209, M=2 Rin=11.2838)
    "$TMP/sim_glass" probe --in "$RAW/poly_${TAG}_s1.cfg" --M 8 --Rin 2.8209 --Rbuf 2.8209 \
      --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/pr_poly_${TAG}_s1_fm282_s.dat" --out_seq "$RAW/pr_poly_${TAG}_s1_fm282_q.dat"
    "$TMP/sim_glass" probe --in "$RAW/poly_${TAG}_s1.cfg" --M 2 --Rin 11.2838 --Rbuf 11.2838 \
      --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/pr_poly_${TAG}_s1_fm1128_s.dat" --out_seq "$RAW/pr_poly_${TAG}_s1_fm1128_q.dat"
  done

  # Stiffness-sensitivity TM check (h_thaw = 0.04 * G0) on poly_012_s1
  G0_012="$(extract_G0 "$RAW/aqs_poly_012_s1.dat")"
  HTHAW04="$(python3 -c "print(f'{0.04*float(\"$G0_012\"):.6f}')")"
  echo "  poly_012_s1: h_thaw(0.04*G0)=$HTHAW04"
  "$TMP/sim_glass" probe --in "$RAW/poly_012_s1.cfg" --M 4 --Rin 5.6419 --Rbuf 9.5 \
    --matrix tm --hthaw "$HTHAW04" --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
    --out_sites "$RAW/pr_poly_012_s1_tm004_s.dat" --out_seq "$RAW/pr_poly_012_s1_tm004_q.dat"

  # Single-event kernels & dg=0.001 check on 2D-POLY
  "$TMP/sim_glass" kernel --in "$RAW/poly_012_s1.cfg" --M 8 --gmax 0.15 --dg 0.0005 --out "$RAW/kern_poly_012.dat"
  "$TMP/sim_glass" kernel --in "$RAW/poly_0065_s1.cfg" --M 8 --gmax 0.15 --dg 0.0005 --out "$RAW/kern_poly_0065.dat"
  "$TMP/sim_glass" aqs --in "$RAW/poly_0065_s1.cfg" --gmax 0.20 --dg 0.001 --M 8 \
    --out "$RAW/aqs_poly_0065_s1_dg001.dat" --drops "$RAW/dr_poly_0065_s1_dg001.dat" --stride 5

  # --- 2D-BLJ N=1600 (Tp = 0.70 seed 1; Tp = 0.37 seeds 1, 2) ---
  "$TMP/sim_glass" prepare --model blj --N 1600 --Tp 0.70 --mdtime 50 --seed 1 --out "$RAW/blj_070_s1.cfg"
  "$TMP/sim_glass" aqs --in "$RAW/blj_070_s1.cfg" --gmax 0.35 --dg 0.0005 --M 8 \
    --out "$RAW/aqs_blj_070_s1.dat" --drops "$RAW/dr_blj_070_s1.dat" \
    --out_ss "$RAW/blj_070_s1_ss.cfg" --stride 10
  "$TMP/sim_glass" probe --in "$RAW/blj_070_s1.cfg" --M 4 --Rin 5.586 --Rbuf 5.586 \
    --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
    --out_sites "$RAW/pr_blj_070_s1_fm559_s.dat" --out_seq "$RAW/pr_blj_070_s1_fm559_q.dat"
  "$TMP/sim_glass" probe --in "$RAW/blj_070_s1_ss.cfg" --M 4 --Rin 5.586 --Rbuf 5.586 \
    --matrix fm --nphi 12 --nevents 1 --dg 0.001 --gcap 0.25 \
    --out_sites "$RAW/or_blj_070_s1_fm559_s.dat" --out_seq "$RAW/or_blj_070_s1_fm559_q.dat"
  "$TMP/sim_glass" probe --in "$RAW/blj_070_s1.cfg" --M 8 --Rin 2.793 --Rbuf 2.793 \
    --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
    --out_sites "$RAW/pr_blj_070_s1_fm279_s.dat" --out_seq "$RAW/pr_blj_070_s1_fm279_q.dat"
  "$TMP/sim_glass" probe --in "$RAW/blj_070_s1.cfg" --M 2 --Rin 11.17 --Rbuf 11.17 \
    --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
    --out_sites "$RAW/pr_blj_070_s1_fm1117_s.dat" --out_seq "$RAW/pr_blj_070_s1_fm1117_q.dat"

  for S in 1 2; do
    "$TMP/sim_glass" prepare --model blj --N 1600 --Tp 0.37 --mdtime 150 --Tstart 0.70 --seed "$S" \
      --out "$RAW/blj_037_s${S}.cfg"
    "$TMP/sim_glass" aqs --in "$RAW/blj_037_s${S}.cfg" --gmax 0.35 --dg 0.0005 --M 8 \
      --out "$RAW/aqs_blj_037_s${S}.dat" --drops "$RAW/dr_blj_037_s${S}.dat" \
      --out_ss "$RAW/blj_037_s${S}_ss.cfg" --stride 10
    "$TMP/sim_glass" probe --in "$RAW/blj_037_s${S}.cfg" --M 4 --Rin 5.586 --Rbuf 5.586 \
      --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/pr_blj_037_s${S}_fm559_s.dat" --out_seq "$RAW/pr_blj_037_s${S}_fm559_q.dat"
  done
  for S in 1 2; do
    "$TMP/sim_glass" probe --in "$RAW/blj_037_s${S}_ss.cfg" --M 4 --Rin 5.586 --Rbuf 5.586 \
      --matrix fm --nphi 12 --nevents 1 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/or_blj_037_s${S}_fm559_s.dat" --out_seq "$RAW/or_blj_037_s${S}_fm559_q.dat"
  done
  "$TMP/sim_glass" probe --in "$RAW/blj_037_s1.cfg" --M 8 --Rin 2.793 --Rbuf 2.793 \
    --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
    --out_sites "$RAW/pr_blj_037_s1_fm279_s.dat" --out_seq "$RAW/pr_blj_037_s1_fm279_q.dat"
  "$TMP/sim_glass" probe --in "$RAW/blj_037_s1.cfg" --M 2 --Rin 11.17 --Rbuf 11.17 \
    --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
    --out_sites "$RAW/pr_blj_037_s1_fm1117_s.dat" --out_seq "$RAW/pr_blj_037_s1_fm1117_q.dat"
  "$TMP/sim_glass" kernel --in "$RAW/blj_037_s1.cfg" --M 8 --gmax 0.15 --dg 0.0005 --out "$RAW/kern_blj_037.dat"

  # --- Atomistic L=60 (N=3600, M=6) size-convergence checks ---
  for TP_TAG_SW in "0.12 012 3000" "0.065 0065 6000"; do
    set -- $TP_TAG_SW; TP=$1; TAG=$2; SW=$3
    "$TMP/sim_glass" prepare --model poly --N 3600 --Tp "$TP" --sweeps "$SW" --pswap 0.2 --seed 1 \
      --out "$RAW/poly3600_${TAG}_s1.cfg"
    "$TMP/sim_glass" aqs --in "$RAW/poly3600_${TAG}_s1.cfg" --gmax 0.30 --dg 0.001 --M 6 \
      --out "$RAW/aqs_poly3600_${TAG}_s1.dat" --drops "$RAW/dr_poly3600_${TAG}_s1.dat" \
      --out_ss "$RAW/poly3600_${TAG}_s1_ss.cfg" --stride 5
    "$TMP/sim_glass" probe --in "$RAW/poly3600_${TAG}_s1.cfg" --M 6 --Rin 5.6419 --Rbuf 5.6419 \
      --matrix fm --nphi 12 --nevents 6 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/pr_poly3600_${TAG}_s1_fm564_s.dat" --out_seq "$RAW/pr_poly3600_${TAG}_s1_fm564_q.dat"
    "$TMP/sim_glass" probe --in "$RAW/poly3600_${TAG}_s1_ss.cfg" --M 6 --Rin 5.6419 --Rbuf 5.6419 \
      --matrix fm --nphi 12 --nevents 1 --dg 0.001 --gcap 0.25 \
      --out_sites "$RAW/or_poly3600_${TAG}_s1_fm564_s.dat" --out_seq "$RAW/or_poly3600_${TAG}_s1_fm564_q.dat"
  done
else
  echo "[3/4] Using bundled raw configurations and probe files in $RAW (pass --from-scratch to regenerate via sim_glass)."
fi

echo "[4/4] Running complete zero-fit EPM suite, baselines, ablations, error separation & summary.json..."
python3 "$SCRIPT_DIR/run_epm_suite.py" --raw-dir "$RAW" --out-dir "$OUT" --tmp-dir "$TMP" --epm-bin "$TMP/epm"
