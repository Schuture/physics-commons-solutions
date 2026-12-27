#!/usr/bin/env bash
# regenerate_data.sh — Exact spin-up (initial checkpoint) and production commands
# to regenerate all bundled data/* files (including per-collision *_events.txt.gz)
# from scratch using code/cloud_dns.c.
#
# Usage:
#   bash code/regenerate_data.sh                  # regenerate all groups
#   bash code/regenerate_data.sh --missing-only   # only runs lacking *_events.txt.gz
#   bash code/regenerate_data.sh p128_3seed       # subset: val96|extra96|p128_3seed|p128_s1|p160|all
#
# Environment variables:
#   NTHREADS=1     OpenMP threads per cloud_dns invocation (default 1 for determinism)
#   IC_DIR=.ic     Directory for generated initial-condition checkpoints (kept if KEEP_IC=1)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SUB_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$SUB_DIR"

NTHREADS="${NTHREADS:-1}"
IC_DIR="${IC_DIR:-.ic}"
KEEP_IC="${KEEP_IC:-0}"
MISSING_ONLY=0
GROUP="all"

for arg in "$@"; do
  case "$arg" in
    --missing-only) MISSING_ONLY=1 ;;
    val96|extra96|p128_3seed|p128_s1|p160|all) GROUP="$arg" ;;
    *) echo "Unknown argument: $arg" >&2; exit 1 ;;
  esac
done

export OMP_NUM_THREADS="$NTHREADS" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [[ ! -x code/cloud_dns ]]; then
  echo "=== Compiling code/cloud_dns ==="
  gcc -O3 -march=native -fopenmp -Wall -Wno-unused-result code/cloud_dns.c \
    -L/lib/x86_64-linux-gnu -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm \
    -o code/cloud_dns
fi

mkdir -p "$IC_DIR" data/val96 data/extra96 data/p128_s1 data/p128_s2 data/p128_s3 data/p160
trap 'if [[ "$KEEP_IC" != "1" ]]; then rm -rf "$IC_DIR"; fi' EXIT

run_prod() {
  local out="$1"; shift
  if [[ "$MISSING_ONLY" == "1" && -f "${out}_events.txt.gz" ]]; then
    echo "[skip existing] ${out}_events.txt.gz"
    return 0
  fi
  echo "=== Running $out ==="
  ./code/cloud_dns "$@" --nthreads "$NTHREADS" --save_coll 1 --ab2 1 --out "$out"
  gzip -f "${out}_events.txt"
}

ensure_ic_val96() {
  if [[ ! -f "$IC_DIR/ic_val96.bin" ]]; then
    echo "=== Generating checkpoint $IC_DIR/ic_val96.bin (96^3, seed=101, t=25 tau_eta0) ==="
    ./code/cloud_dns --N 96 --mode 5 --Np 80000 --nu 0.0165 --use_force 1 --eps_force 0.5 \
      --St0 0.6 --dt_tau 0.025 --t_end_tau 25.0 --diag_every 40 --spec_every 500 \
      --skip_coll 1 --seed 101 --ab2 1 --nthreads "$NTHREADS" \
      --save_ic "$IC_DIR/ic_val96.bin" --out data/val96/spin_st06
  fi
}

ensure_ic_p128_s1() {
  if [[ ! -f "$IC_DIR/ic_p128_s1.bin" ]]; then
    echo "=== Generating checkpoint $IC_DIR/ic_p128_s1.bin (128^3, seed=201, t=28 tau_eta0) ==="
    ./code/cloud_dns --N 128 --mode 5 --Np 100000 --nu 0.0110 --use_force 1 --eps_force 0.5 \
      --St0 0.6 --dt_tau 0.02 --t_end_tau 28.0 --diag_every 100 --spec_every 0 \
      --skip_coll 1 --seed 201 --ab2 1 --nthreads "$NTHREADS" \
      --save_ic "$IC_DIR/ic_p128_s1.bin" --out "$IC_DIR/spin_p128_s1"
  fi
}

ensure_ic_p128_s2() {
  ensure_ic_p128_s1
  if [[ ! -f "$IC_DIR/ic_p128_s2.bin" ]]; then
    echo "=== Generating checkpoint $IC_DIR/ic_p128_s2.bin (s1 + 20 tau_eta) ==="
    ./code/cloud_dns --N 128 --mode 5 --Np 100000 --nu 0.0110 --ic "$IC_DIR/ic_p128_s1.bin" \
      --use_force 1 --eps_force 0.5 --St0 0.6 --dt_tau 0.02 --t_end_tau 20.0 \
      --diag_every 100 --spec_every 0 --skip_coll 1 --ab2 1 --nthreads "$NTHREADS" \
      --save_ic "$IC_DIR/ic_p128_s2.bin" --out "$IC_DIR/spin_p128_s2"
  fi
}

ensure_ic_p128_s3() {
  ensure_ic_p128_s2
  if [[ ! -f "$IC_DIR/ic_p128_s3.bin" ]]; then
    echo "=== Generating checkpoint $IC_DIR/ic_p128_s3.bin (s2 + 20 tau_eta) ==="
    ./code/cloud_dns --N 128 --mode 5 --Np 100000 --nu 0.0110 --ic "$IC_DIR/ic_p128_s2.bin" \
      --use_force 1 --eps_force 0.5 --St0 0.6 --dt_tau 0.02 --t_end_tau 20.0 \
      --diag_every 100 --spec_every 0 --skip_coll 1 --ab2 1 --nthreads "$NTHREADS" \
      --save_ic "$IC_DIR/ic_p128_s3.bin" --out "$IC_DIR/spin_p128_s3"
  fi
}

ensure_ic_p160() {
  if [[ ! -f "$IC_DIR/ic_p160.bin" ]]; then
    echo "=== Generating checkpoint $IC_DIR/ic_p160.bin (160^3, seed=201, t=15 tau_eta0) ==="
    ./code/cloud_dns --N 160 --mode 5 --Np 100000 --nu 0.0110 --use_force 1 --eps_force 0.5 \
      --St0 0.6 --dt_tau 0.015 --t_end_tau 15.0 --diag_every 100 --spec_every 0 \
      --skip_coll 1 --seed 201 --ab2 1 --nthreads "$NTHREADS" \
      --save_ic "$IC_DIR/ic_p160.bin" --out data/p160/spin
  fi
}

if [[ "$GROUP" == "all" || "$GROUP" == "val96" ]]; then
  if [[ "$MISSING_ONLY" == "0" ]]; then
    ensure_ic_val96
    ./code/cloud_dns --N 96 --mode 5 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_val96.bin" \
      --use_force 1 --eps_force 0.5 --St0 0.6 --a_frac 0.15 --dt_tau 0.025 --t_end_tau 30.0 \
      --diag_every 50 --spec_every 0 --ab2 1 --nthreads "$NTHREADS" --out data/val96/dry_st06
    ./code/cloud_dns --N 96 --mode 5 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_val96.bin" \
      --init_uniform 1 --seed 102 --use_force 1 --eps_force 0.5 --St0 0.0 --a_frac 0.15 \
      --dt_tau 0.025 --t_end_tau 30.0 --diag_every 50 --spec_every 0 --ab2 1 \
      --nthreads "$NTHREADS" --out data/val96/dry_st0
    ./code/cloud_dns --N 96 --mode 1 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_val96.bin" \
      --St0 0.6 --a_frac 0.15 --Ri_eta0 1.0 --Da0 0.2 --Gamma_r 0.02 --dt_tau 0.025 \
      --t_end_tau 25.0 --diag_every 40 --spec_every 0 --ab2 1 --nthreads "$NTHREADS" \
      --out data/val96/pilot_OFF
    ./code/cloud_dns --N 96 --mode 0 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_val96.bin" \
      --St0 0.6 --a_frac 0.15 --Ri_eta0 1.0 --Da0 0.2 --Gamma_r 0.02 --dt_tau 0.025 \
      --t_end_tau 25.0 --diag_every 40 --spec_every 0 --ab2 1 --nthreads "$NTHREADS" \
      --out data/val96/pilot_ON
  fi
fi

if [[ "$GROUP" == "all" || "$GROUP" == "p128_3seed" ]]; then
  for sn in p128_s1 p128_s2 p128_s3; do
    if [[ "$MISSING_ONLY" == "0" || ! -f "data/$sn/OFF_air_events.txt.gz" || ! -f "data/$sn/ON_Ri3_events.txt.gz" ]]; then
      "ensure_ic_$sn"
      ic="$IC_DIR/ic_${sn}.bin"
      run_prod "data/$sn/OFF_air" --N 128 --mode 1 --Np 100000 --nu 0.0110 --ic "$ic" \
        --St0 0.6 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 \
        --dt_tau 0.025 --t_end_tau 20.0 --diag_every 20 --spec_every 200
      run_prod "data/$sn/ON_Ri3" --N 128 --mode 0 --Np 100000 --nu 0.0110 --ic "$ic" \
        --St0 0.6 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 \
        --dt_tau 0.025 --t_end_tau 20.0 --diag_every 20 --spec_every 200
    fi
  done
fi

if [[ "$GROUP" == "all" || "$GROUP" == "p128_s1" ]]; then
  need_s1=0
  for nm in FIXED_R OFF_air OFF_noLH ON_Ri0p04 ON_Ri0p3 ON_Ri1 ON_Ri3 ON_Ri6 ON_fixed_r_Ri3 ON_moist_Ri3; do
    if [[ "$MISSING_ONLY" == "0" || ! -f "data/p128_s1/${nm}_events.txt.gz" ]]; then need_s1=1; fi
  done
  if [[ "$need_s1" == "1" ]]; then
    ensure_ic_p128_s1
    ic="$IC_DIR/ic_p128_s1.bin"
    common=(--N 128 --Np 100000 --nu 0.0110 --ic "$ic" --St0 0.6 --a_frac 0.15 --Da0 0.2 --Gamma_r 0.02 --dt_tau 0.025 --t_end_tau 20.0 --diag_every 20 --spec_every 200)
    run_prod data/p128_s1/FIXED_R        "${common[@]}" --mode 3 --Ri_eta0 0.0
    run_prod data/p128_s1/OFF_air        "${common[@]}" --mode 1 --Ri_eta0 3.0
    run_prod data/p128_s1/OFF_noLH       "${common[@]}" --mode 2 --Ri_eta0 0.0
    run_prod data/p128_s1/ON_Ri0p04      "${common[@]}" --mode 0 --Ri_eta0 0.04
    run_prod data/p128_s1/ON_Ri0p3       "${common[@]}" --mode 0 --Ri_eta0 0.3
    run_prod data/p128_s1/ON_Ri1         "${common[@]}" --mode 0 --Ri_eta0 1.0
    run_prod data/p128_s1/ON_Ri3         "${common[@]}" --mode 0 --Ri_eta0 3.0
    run_prod data/p128_s1/ON_fixed_r_Ri3 "${common[@]}" --mode 4 --Ri_eta0 3.0
    run_prod data/p128_s1/ON_moist_Ri3   "${common[@]}" --mode 0 --Ri_eta0 3.0 --moist_buoy 1
    run_prod data/p128_s1/ON_Ri6 --N 128 --mode 0 --Np 100000 --nu 0.0110 --ic "$ic" \
      --St0 0.6 --a_frac 0.15 --Ri_eta0 6.0 --Da0 0.2 --Gamma_r 0.02 \
      --dt_tau 0.008 --t_end_tau 12.0 --diag_every 50 --spec_every 500
  fi
fi

if [[ "$GROUP" == "all" || "$GROUP" == "extra96" ]]; then
  need_e96=0
  for nm in base_OFF base_ON_Ri3 dt2_OFF dt2_ON_Ri3 a010_OFF a010_ON_Ri3 cub_OFF cub_ON_Ri3 sig075_ON_Ri3 sv05_OFF sv05_ON_Ri3 st025_OFF st025_ON_Ri3 st10_OFF st10_ON_Ri3; do
    if [[ "$MISSING_ONLY" == "0" || ! -f "data/extra96/${nm}_events.txt.gz" ]]; then need_e96=1; fi
  done
  if [[ "$need_e96" == "1" ]]; then
    ensure_ic_val96
    c96=(--N 96 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_val96.bin" --St0 0.6 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 --t_end_tau 15.0 --diag_every 40 --spec_every 0)
    run_prod data/extra96/base_OFF      "${c96[@]}" --mode 1 --a_frac 0.15 --dt_tau 0.025
    run_prod data/extra96/base_ON_Ri3   "${c96[@]}" --mode 0 --a_frac 0.15 --dt_tau 0.025
    run_prod data/extra96/dt2_OFF       "${c96[@]}" --mode 1 --a_frac 0.15 --dt_tau 0.0125
    run_prod data/extra96/dt2_ON_Ri3    "${c96[@]}" --mode 0 --a_frac 0.15 --dt_tau 0.0125
    run_prod data/extra96/a010_OFF      "${c96[@]}" --mode 1 --a_frac 0.10 --dt_tau 0.025
    run_prod data/extra96/a010_ON_Ri3   "${c96[@]}" --mode 0 --a_frac 0.10 --dt_tau 0.025
    run_prod data/extra96/cub_OFF       "${c96[@]}" --mode 1 --a_frac 0.15 --dt_tau 0.025 --interp cubic
    run_prod data/extra96/cub_ON_Ri3    "${c96[@]}" --mode 0 --a_frac 0.15 --dt_tau 0.025 --interp cubic
    run_prod data/extra96/sig075_ON_Ri3 "${c96[@]}" --mode 0 --a_frac 0.15 --dt_tau 0.025 --sigma_f_eta 0.75
    run_prod data/extra96/sv05_OFF      "${c96[@]}" --mode 1 --a_frac 0.15 --dt_tau 0.025 --Sv 0.5
    run_prod data/extra96/sv05_ON_Ri3   "${c96[@]}" --mode 0 --a_frac 0.15 --dt_tau 0.025 --Sv 0.5

    if [[ "$MISSING_ONLY" == "0" || ! -f data/extra96/st025_OFF_events.txt.gz || ! -f data/extra96/st025_ON_Ri3_events.txt.gz ]]; then
      ./code/cloud_dns --N 96 --mode 5 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_val96.bin" \
        --init_uniform 1 --seed 301 --use_force 1 --eps_force 0.5 --St0 0.25 \
        --dt_tau 0.025 --t_end_tau 12.0 --diag_every 100 --spec_every 0 --skip_coll 1 \
        --ab2 1 --nthreads "$NTHREADS" --save_ic "$IC_DIR/ic_st025.bin" --out data/extra96/spin_st025
      run_prod data/extra96/st025_OFF    --N 96 --mode 1 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_st025.bin" --St0 0.25 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 --dt_tau 0.025 --t_end_tau 15.0 --diag_every 50 --spec_every 0
      run_prod data/extra96/st025_ON_Ri3 --N 96 --mode 0 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_st025.bin" --St0 0.25 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 --dt_tau 0.025 --t_end_tau 15.0 --diag_every 50 --spec_every 0
    fi
    if [[ "$MISSING_ONLY" == "0" || ! -f data/extra96/st10_OFF_events.txt.gz || ! -f data/extra96/st10_ON_Ri3_events.txt.gz ]]; then
      ./code/cloud_dns --N 96 --mode 5 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_val96.bin" \
        --init_uniform 1 --seed 302 --use_force 1 --eps_force 0.5 --St0 1.0 \
        --dt_tau 0.025 --t_end_tau 12.0 --diag_every 100 --spec_every 0 --skip_coll 1 \
        --ab2 1 --nthreads "$NTHREADS" --save_ic "$IC_DIR/ic_st10.bin" --out data/extra96/spin_st10
      run_prod data/extra96/st10_OFF    --N 96 --mode 1 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_st10.bin" --St0 1.0 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 --dt_tau 0.025 --t_end_tau 15.0 --diag_every 50 --spec_every 0
      run_prod data/extra96/st10_ON_Ri3 --N 96 --mode 0 --Np 80000 --nu 0.0165 --ic "$IC_DIR/ic_st10.bin" --St0 1.0 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 --dt_tau 0.025 --t_end_tau 15.0 --diag_every 50 --spec_every 0
    fi
  fi
fi

if [[ "$GROUP" == "all" || "$GROUP" == "p160" ]]; then
  if [[ "$MISSING_ONLY" == "0" || ! -f data/p160/OFF_air_events.txt.gz || ! -f data/p160/ON_Ri3_events.txt.gz ]]; then
    ensure_ic_p160
    run_prod data/p160/OFF_air --N 160 --mode 1 --Np 100000 --nu 0.0110 --ic "$IC_DIR/ic_p160.bin" \
      --St0 0.6 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 \
      --dt_tau 0.015 --t_end_tau 12.0 --diag_every 50 --spec_every 400
    run_prod data/p160/ON_Ri3  --N 160 --mode 0 --Np 100000 --nu 0.0110 --ic "$IC_DIR/ic_p160.bin" \
      --St0 0.6 --a_frac 0.15 --Ri_eta0 3.0 --Da0 0.2 --Gamma_r 0.02 \
      --dt_tau 0.015 --t_end_tau 12.0 --diag_every 50 --spec_every 400
  fi
fi

echo "=== regenerate_data.sh ($GROUP) complete ==="
