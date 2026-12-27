#!/usr/bin/env bash
# reproduce_all.sh — Reproduces all analytical bounds, synthetic Bragg calibrations,
# EDMD hard-sphere crystal growth simulations, and deconvolved Bragg analysis for PC-001343.
#
# Usage:
#   bash code/reproduce_all.sh          # Fast check: analytical bounds + synthetic calibrations + analysis on saved data (~35-40 s)
#   bash code/reproduce_all.sh --full   # Full regeneration of all 25 crystal-growth/nucleation (+2 fluid) EDMD trajectories up to N=131,072 (~75 core-min)
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

CODE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="${TMPDIR:-./.tmp}/pc001343_repro"
mkdir -p "$WORK"

echo "=== 1. Compile C++ engines ==="
g++ -O3 -march=native -std=c++17 -o "$WORK/edmd_hs" "$CODE/edmd_hs.cpp" -lm
g++ -O3 -march=native -std=c++17 -o "$WORK/analyze_bragg" "$CODE/analyze_bragg.cpp" -lm
g++ -O3 -march=native -std=c++17 -o "$WORK/fullbox_bg_check" "$CODE/fullbox_bg_check.cpp" -lm

echo "=== 2. Synthetic ground-truth & Scherrer calibration + dq/dr/N_dir convergence ==="
for k in fcc hcp rhcp twin111 deca5 poly4 poly8 poly16; do
    echo -n "$k: "
    "$WORK/analyze_bragg" --synthetic "$k" --syn_N 4000 --syn_rho 1.08 --dq 0.005 --dr 0.002
done
for nd in 200 800 3200 12800; do
    "$WORK/analyze_bragg" --synthetic poly8 --syn_N 4000 --syn_rho 1.08 --dq 0.005 --fib "$nd" | grep FIB_CHECK
done

echo "=== 3. Exact JMAK / Harland-van Megen bias, Stokes sedimentation & cell-size bounds, and joint (delta_phi, B) gap budget ==="
python3 "$CODE/jmak_bragg_bounds.py"

if [[ "${1:-}" == "--full" ]]; then
    echo "=== 4. Full EDMD production suite (all 25 crystal + 2 fluid trajectories up to N=131,072) ==="
    mkdir -p "$WORK/runs"
    RES="$WORK/runs/repro_analysis.txt"
    : > "$RES"
    run_case() {
        local tag="$1"; shift
        echo "=== START $tag ===" >> "$RES"
        "$WORK/edmd_hs" "$@" --out "$WORK/runs/$tag" >> "$RES"
        for f in "$WORK/runs/${tag}"_t*.bin; do
            echo -n "SNAP $tag $(basename "$f") " >> "$RES"
            "$WORK/analyze_bragg" --snap "$f" --dq 0.005 --dr 0.002 >> "$RES"
        done
    }
    run_case "m16k_e515_fcc_s1"  --N 16384  --eta 0.515 --seed_type fcc   --N_seed 900 --t_max 120 --dt_snap 20 --dt_log 10 --rng 1001
    run_case "m16k_e515_fcc_s2"  --N 16384  --eta 0.515 --seed_type fcc   --N_seed 900 --t_max 120 --dt_snap 20 --dt_log 10 --rng 1101
    run_case "m16k_e515_fcc_s3"  --N 16384  --eta 0.515 --seed_type fcc   --N_seed 900 --t_max 120 --dt_snap 20 --dt_log 10 --rng 1201
    run_case "m16k_e520_fcc_s1"  --N 16384  --eta 0.520 --seed_type fcc   --N_seed 600 --t_max 120 --dt_snap 20 --dt_log 10 --rng 1002
    run_case "m16k_e520_fcc_s2"  --N 16384  --eta 0.520 --seed_type fcc   --N_seed 600 --t_max 100 --dt_snap 20 --dt_log 10 --rng 1102
    run_case "m16k_e525_fcc_s1"  --N 16384  --eta 0.525 --seed_type fcc   --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 1003
    run_case "m16k_e530_fcc_s1"  --N 16384  --eta 0.530 --seed_type fcc   --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 1004
    run_case "m16k_e530_fcc_s2"  --N 16384  --eta 0.530 --seed_type fcc   --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 1104
    run_case "m16k_e535_fcc_s1"  --N 16384  --eta 0.535 --seed_type fcc   --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 1005
    run_case "m16k_e535_fcc_s2"  --N 16384  --eta 0.535 --seed_type fcc   --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 1105
    run_case "m16k_e535_n900_s1" --N 16384  --eta 0.535 --seed_type fcc   --N_seed 900 --t_max 80  --dt_snap 20 --dt_log 10 --rng 1305
    run_case "m16k_e535_n900_s2" --N 16384  --eta 0.535 --seed_type fcc   --N_seed 900 --t_max 80  --dt_snap 20 --dt_log 10 --rng 1405
    run_case "m16k_e540_fcc_s1"  --N 16384  --eta 0.540 --seed_type fcc   --N_seed 400 --t_max 80  --dt_snap 20 --dt_log 10 --rng 1006
    run_case "m16k_e535_rhcp_s1" --N 16384  --eta 0.535 --seed_type rhcp  --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 4001
    run_case "m16k_e535_deca5_s1" --N 16384 --eta 0.535 --seed_type deca5 --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 4002
    run_case "m16k_e545_spon_s1" --N 16384  --eta 0.545 --seed_type none  --N_seed 0   --t_max 100 --dt_snap 20 --dt_log 10 --rng 2001
    run_case "m16k_e545_spon_s2" --N 16384  --eta 0.545 --seed_type none  --N_seed 0   --t_max 100 --dt_snap 20 --dt_log 10 --rng 2002
    run_case "m16k_e552_spon_s1" --N 16384  --eta 0.552 --seed_type none  --N_seed 0   --t_max 60  --dt_snap 15 --dt_log 10 --rng 6001
    run_case "m16k_e552_spon_s2" --N 16384  --eta 0.552 --seed_type none  --N_seed 0   --t_max 60  --dt_snap 15 --dt_log 10 --rng 6002
    run_case "p5_16k_e555_fcc_s1" --N 16384 --eta 0.555 --poly 0.05 --seed_type fcc --N_seed 400 --t_max 80 --dt_snap 20 --dt_log 10 --rng 3001
    run_case "m32k_e515_fcc_s1"  --N 32768  --eta 0.515 --seed_type fcc   --N_seed 900 --t_max 120 --dt_snap 20 --dt_log 10 --rng 5005
    run_case "m32k_e520_fcc_s1"  --N 32768  --eta 0.520 --seed_type fcc   --N_seed 600 --t_max 120 --dt_snap 20 --dt_log 10 --rng 5004
    run_case "m32k_e535_fcc_s1"  --N 32768  --eta 0.535 --seed_type fcc   --N_seed 400 --t_max 100 --dt_snap 20 --dt_log 10 --rng 5001
    run_case "m65k_e535_fcc_s1"  --N 65536  --eta 0.535 --seed_type fcc   --N_seed 400 --t_max 40  --dt_snap 20 --dt_log 10 --rng 5002
    run_case "m131k_e535_fcc_s1" --N 131072 --eta 0.535 --seed_type fcc   --N_seed 400 --t_max 40  --dt_snap 20 --dt_log 10 --rng 5003
    run_case "m16k_liq520"       --N 16384  --eta 0.520 --seed_type none  --N_seed 0   --t_max 10  --dt_snap 10 --dt_log 5  --rng 7001
    run_case "m16k_liq530"       --N 16384  --eta 0.530 --seed_type none  --N_seed 0   --t_max 10  --dt_snap 10 --dt_log 5  --rng 7002
    python3 "$CODE/master_analysis.py" --runs_dir "$WORK/runs" --ana_bin "$WORK/analyze_bragg" --fb_bin "$WORK/fullbox_bg_check"
else
    echo "=== 4. Post-processing & matched-size / bias summary from saved EDMD data ==="
    python3 "$CODE/master_analysis.py" --from_saved
fi
echo "=== DONE ==="
