#!/usr/bin/env bash
# Complete production simulation script for PC-004134 (all 15 equilibrium paths + IPL12 scaled-rc control).
# Documents every temperature ladder, equilibration/production length, dt, ftol, and RNG seed.
# Each path runs TWO independent initializations in its supercooled window (init_mode=hot and
# init_mode=anneal with distinct seeds) plus a fast normal-liquid high-T TI leg up to T_ref,
# merged via merge_runs.py with honest combined block + independent-start standard errors.
# Runs strictly within 2 CPU cores (OMP_NUM_THREADS=1, max 2 concurrent jobs).
#
# Usage:
#   bash run_production.sh            # run all production simulations from scratch
#   bash run_production.sh --resume   # skip runs whose output CSV already exists with full row count
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
RESUME=0
if [[ "${1:-}" == "--resume" ]]; then RESUME=1; fi

mkdir -p data data/indep_runs
g++ -O3 -march=native -std=c++17 glass_engine.cpp -llapack -lblas -lm -o glass_engine_bin

# Helper: run command unless --resume and output summary CSV already has >= expected lines
run_if_needed() {
    local out_pref="$1"
    local min_lines="$2"
    shift 2
    if [[ "$RESUME" -eq 1 && -f "${out_pref}_summary.csv" ]]; then
        local nl
        nl=$(wc -l < "${out_pref}_summary.csv")
        if [[ "$nl" -ge "$min_lines" ]]; then
            echo "[SKIP existing] ${out_pref} ($nl lines)"
            return 0
        fi
    fi
    echo "[RUN] ${out_pref}"
    "$@"
}

# ==============================================================================
# Stage 0: Isothermal TI reference anchors (rho=0..rho_max at T_ref) & P=0 liquid anchors
# (Already precomputed in data/ti_*.csv and data/*_P0_anchor_liq_N256_summary.csv)
# ==============================================================================
run_ti_if_needed() {
    local out_csv="$1"
    shift
    if [[ "$RESUME" -eq 1 && -f "$out_csv" && $(wc -l < "$out_csv") -ge 20 ]]; then
        echo "[SKIP existing TI] $out_csv"
        return 0
    fi
    "$@"
}
run_ti_if_needed data/ti_KA_LJ_N256.csv  ./glass_engine_bin ti_isotherm model=KA_LJ  N=256 T_ref=4.0  rho=1.40 n_pts=24 dt=0.004 n_equil=4000 n_prod=12000 seed=11 out=data/ti_KA_LJ_N256.csv
run_ti_if_needed data/ti_KA_WCA_N256.csv ./glass_engine_bin ti_isotherm model=KA_WCA N=256 T_ref=4.0  rho=1.40 n_pts=24 dt=0.004 n_equil=4000 n_prod=12000 seed=12 out=data/ti_KA_WCA_N256.csv
run_ti_if_needed data/ti_WAHN_N256.csv   ./glass_engine_bin ti_isotherm model=WAHN   N=256 T_ref=4.0  rho=0.95 n_pts=24 dt=0.004 n_equil=4000 n_prod=12000 seed=13 out=data/ti_WAHN_N256.csv
run_ti_if_needed data/ti_IPL6_N256.csv   ./glass_engine_bin ti_isotherm model=IPL6   N=256 T_ref=4.0  rho=1.25 n_pts=22 dt=0.004 n_equil=4000 n_prod=12000 seed=14 out=data/ti_IPL6_N256.csv
run_ti_if_needed data/ti_IPL12_N256.csv  ./glass_engine_bin ti_isotherm model=IPL12  N=256 T_ref=6.0  rho=1.40 n_pts=22 dt=0.003 n_equil=4000 n_prod=12000 seed=15 out=data/ti_IPL12_N256.csv
run_ti_if_needed data/ti_IPL18_N256.csv  ./glass_engine_bin ti_isotherm model=IPL18  N=256 T_ref=12.0 rho=1.40 n_pts=22 dt=0.002 n_equil=4000 n_prod=12000 seed=16 out=data/ti_IPL18_N256.csv

run_if_needed data/KA_LJ_P0_anchor_liq_N256 7 ./glass_engine_bin pt_nvt model=KA_LJ N=256 rho=0.802718 dt=0.004 n_equil=100 n_prod=250 sps=100 n_quenches=4 n_warm=0 nve_steps=4000 nve_runs=1 seed=21 Ts=0.77,1.05,1.50,2.40,4.00 out=data/KA_LJ_P0_anchor_liq_N256
run_if_needed data/WAHN_P0_anchor_liq_N256  7 ./glass_engine_bin pt_nvt model=WAHN  N=256 rho=0.407206 dt=0.004 n_equil=100 n_prod=250 sps=100 n_quenches=4 n_warm=0 nve_steps=4000 nve_runs=1 seed=22 Ts=0.78,1.05,1.50,2.40,4.00 out=data/WAHN_P0_anchor_liq_N256

# ==============================================================================
# Stage 1: All 15 production paths (2 concurrent workers -> strictly <= 2 cores)
# ==============================================================================

# --- Group 1: IPL12 NPT P=42 & P=84 scaling control (+ scaled-cutoff diagnostic) ---
TS42_WIN="0.78,0.84,0.91,0.99,1.08,1.18,1.30"
TS42_ALL="0.78,0.84,0.91,0.99,1.08,1.18,1.30,1.65,2.25,3.20,4.50,6.00"
TS84_WIN="1.358059,1.462525,1.584402,1.723690,1.880389,2.054499,2.263431"
TS84_ALL="1.358059,1.462525,1.584402,1.723690,1.880389,2.054499,2.263431,2.872817,3.917478,5.571524,7.834955,10.446607"
TS84_TI="2.872817,3.917478,5.571524,7.834955,10.446607"

worker_group_1() {
    # IPL12 P=42 (full hot + window anneal)
    run_if_needed data/indep_runs/IPL12_NPT_P42_hot 14 \
        ./glass_engine_bin pt_npt model=IPL12 N=256 rho=1.20 P=42.0 dt=0.003 n_equil=1000 n_prod=1600 sps=100 n_quenches=25 n_warm=0 nve_steps=15000 tau_max_steps=80000 nve_runs=3 T_win_max=1.35 ftol=1e-11 seed=112 init_mode=hot Ts=$TS42_ALL out=data/indep_runs/IPL12_NPT_P42_hot
    run_if_needed data/indep_runs/IPL12_NPT_P42_anneal 9 \
        ./glass_engine_bin pt_npt model=IPL12 N=256 rho=1.20 P=42.0 dt=0.003 n_equil=600 n_prod=1000 sps=100 n_quenches=25 n_warm=0 nve_steps=15000 tau_max_steps=80000 nve_runs=3 ftol=1e-11 seed=212 init_mode=anneal Ts=$TS42_WIN out=data/indep_runs/IPL12_NPT_P42_anneal
    # IPL12 P=84 scaled-cutoff diagnostic (rc = 2.0 * 2^(-1/15) = 1.909683)
    run_if_needed data/indep_runs/IPL12_NPT_P84_rcscaled_win 9 \
        ./glass_engine_bin pt_npt model=IPL12 N=256 rho=1.38 P=84.0 rc=1.909683 dt=0.002171 n_equil=500 n_prod=800 sps=100 n_quenches=20 n_warm=0 nve_steps=12000 tau_max_steps=60000 nve_runs=2 ftol=1e-11 seed=313 init_mode=hot Ts=$TS84_WIN out=data/indep_runs/IPL12_NPT_P84_rcscaled_win
    run_if_needed data/indep_runs/IPL12_NPT_P84_rcscaled_ti 7 \
        ./glass_engine_bin pt_npt model=IPL12 N=256 rho=1.35 P=84.0 rc=1.909683 dt=0.002171 n_equil=80 n_prod=200 sps=100 n_quenches=4 n_warm=0 nve_steps=4000 nve_runs=1 ftol=1e-11 seed=413 init_mode=hot Ts=$TS84_TI out=data/indep_runs/IPL12_NPT_P84_rcscaled_ti

    # KA_LJ NVT (r=1.20)
    run_if_needed data/indep_runs/KA_LJ_NVT_hot 9 \
        ./glass_engine_bin pt_nvt model=KA_LJ N=256 rho=1.20 dt=0.004 n_equil=300 n_prod=500 sps=100 n_quenches=20 n_warm=3 nve_steps=12000 tau_max_steps=60000 nve_runs=2 ftol=1e-11 seed=101 init_mode=hot Ts=0.52,0.56,0.61,0.66,0.72,0.80,0.90 out=data/indep_runs/KA_LJ_NVT_hot
    run_if_needed data/indep_runs/KA_LJ_NVT_anneal 9 \
        ./glass_engine_bin pt_nvt model=KA_LJ N=256 rho=1.20 dt=0.004 n_equil=300 n_prod=500 sps=100 n_quenches=20 n_warm=3 nve_steps=12000 tau_max_steps=60000 nve_runs=2 ftol=1e-11 seed=201 init_mode=anneal Ts=0.52,0.56,0.61,0.66,0.72,0.80,0.90 out=data/indep_runs/KA_LJ_NVT_anneal
    run_if_needed data/indep_runs/KA_LJ_NVT_ti 6 \
        ./glass_engine_bin pt_nvt model=KA_LJ N=256 rho=1.20 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=301 init_mode=hot Ts=1.15,1.60,2.50,4.00 out=data/indep_runs/KA_LJ_NVT_ti

    # KA_LJ NPT (P=0)
    run_if_needed data/indep_runs/KA_LJ_NPT_P0_hot 9 \
        ./glass_engine_bin pt_npt model=KA_LJ N=256 rho=1.08 P=0.0 dt=0.004 n_equil=120 n_prod=240 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=103 init_mode=hot Ts=0.36,0.385,0.41,0.44,0.47,0.505,0.54 out=data/indep_runs/KA_LJ_NPT_P0_hot
    run_if_needed data/indep_runs/KA_LJ_NPT_P0_anneal 9 \
        ./glass_engine_bin pt_npt model=KA_LJ N=256 rho=1.08 P=0.0 dt=0.004 n_equil=120 n_prod=240 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=203 init_mode=anneal Ts=0.36,0.385,0.41,0.44,0.47,0.505,0.54 out=data/indep_runs/KA_LJ_NPT_P0_anneal
    run_if_needed data/indep_runs/KA_LJ_NPT_P0_ti 5 \
        ./glass_engine_bin pt_npt model=KA_LJ N=256 rho=0.92 P=0.0 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=303 init_mode=hot Ts=0.60,0.68,0.77 out=data/indep_runs/KA_LJ_NPT_P0_ti

    # WAHN NVT (r=0.75)
    run_if_needed data/indep_runs/WAHN_NVT_hot 9 \
        ./glass_engine_bin pt_nvt model=WAHN N=256 rho=0.75 dt=0.004 n_equil=140 n_prod=260 sps=100 n_quenches=16 n_warm=2 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=106 init_mode=hot Ts=0.62,0.67,0.73,0.80,0.88,0.97,1.08 out=data/indep_runs/WAHN_NVT_hot
    run_if_needed data/indep_runs/WAHN_NVT_anneal 9 \
        ./glass_engine_bin pt_nvt model=WAHN N=256 rho=0.75 dt=0.004 n_equil=140 n_prod=260 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=206 init_mode=anneal Ts=0.62,0.67,0.73,0.80,0.88,0.97,1.08 out=data/indep_runs/WAHN_NVT_anneal
    run_if_needed data/indep_runs/WAHN_NVT_ti 6 \
        ./glass_engine_bin pt_nvt model=WAHN N=256 rho=0.75 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=306 init_mode=hot Ts=1.35,1.85,2.70,4.00 out=data/indep_runs/WAHN_NVT_ti

    # IPL6 NVT (r=1.00)
    run_if_needed data/indep_runs/IPL6_NVT_hot 9 \
        ./glass_engine_bin pt_nvt model=IPL6 N=256 rho=1.00 dt=0.004 n_equil=130 n_prod=240 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=109 init_mode=hot Ts=0.21,0.23,0.255,0.285,0.32,0.36,0.40 out=data/indep_runs/IPL6_NVT_hot
    run_if_needed data/indep_runs/IPL6_NVT_anneal 9 \
        ./glass_engine_bin pt_nvt model=IPL6 N=256 rho=1.00 dt=0.004 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=209 init_mode=anneal Ts=0.21,0.23,0.255,0.285,0.32,0.36,0.40 out=data/indep_runs/IPL6_NVT_anneal
    run_if_needed data/indep_runs/IPL6_NVT_ti 6 \
        ./glass_engine_bin pt_nvt model=IPL6 N=256 rho=1.00 dt=0.004 n_equil=50 n_prod=120 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=309 init_mode=hot Ts=0.58,0.95,1.90,4.00 out=data/indep_runs/IPL6_NVT_ti

    # IPL12 NVT (r=1.20)
    run_if_needed data/indep_runs/IPL12_NVT_hot 9 \
        ./glass_engine_bin pt_nvt model=IPL12 N=256 rho=1.20 dt=0.003 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=111 init_mode=hot Ts=$TS42_WIN out=data/indep_runs/IPL12_NVT_hot
    run_if_needed data/indep_runs/IPL12_NVT_anneal 9 \
        ./glass_engine_bin pt_nvt model=IPL12 N=256 rho=1.20 dt=0.003 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=211 init_mode=anneal Ts=$TS42_WIN out=data/indep_runs/IPL12_NVT_anneal
    run_if_needed data/indep_runs/IPL12_NVT_ti 7 \
        ./glass_engine_bin pt_nvt model=IPL12 N=256 rho=1.20 dt=0.003 n_equil=50 n_prod=120 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=311 init_mode=hot Ts=1.65,2.25,3.20,4.50,6.00 out=data/indep_runs/IPL12_NVT_ti

    # IPL18 NVT (r=1.20)
    run_if_needed data/indep_runs/IPL18_NVT_hot 9 \
        ./glass_engine_bin pt_nvt model=IPL18 N=256 rho=1.20 dt=0.002 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=114 init_mode=hot Ts=1.25,1.35,1.46,1.58,1.72,1.88,2.05 out=data/indep_runs/IPL18_NVT_hot
    run_if_needed data/indep_runs/IPL18_NVT_anneal 9 \
        ./glass_engine_bin pt_nvt model=IPL18 N=256 rho=1.20 dt=0.002 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=214 init_mode=anneal Ts=1.25,1.35,1.46,1.58,1.72,1.88,2.05 out=data/indep_runs/IPL18_NVT_anneal
    run_if_needed data/indep_runs/IPL18_NVT_ti 7 \
        ./glass_engine_bin pt_nvt model=IPL18 N=256 rho=1.20 dt=0.002 n_equil=50 n_prod=120 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=314 init_mode=hot Ts=2.60,3.50,5.00,8.00,12.00 out=data/indep_runs/IPL18_NVT_ti
}

worker_group_2() {
    # IPL12 P=84 (full hot + window anneal)
    run_if_needed data/indep_runs/IPL12_NPT_P84_hot 14 \
        ./glass_engine_bin pt_npt model=IPL12 N=256 rho=1.38 P=84.0 dt=0.002171 n_equil=1000 n_prod=1600 sps=100 n_quenches=25 n_warm=0 nve_steps=15000 tau_max_steps=80000 nve_runs=3 T_win_max=2.35 ftol=1e-11 seed=113 init_mode=hot Ts=$TS84_ALL out=data/indep_runs/IPL12_NPT_P84_hot
    run_if_needed data/indep_runs/IPL12_NPT_P84_anneal 9 \
        ./glass_engine_bin pt_npt model=IPL12 N=256 rho=1.38 P=84.0 dt=0.002171 n_equil=600 n_prod=1000 sps=100 n_quenches=25 n_warm=0 nve_steps=15000 tau_max_steps=80000 nve_runs=3 ftol=1e-11 seed=213 init_mode=anneal Ts=$TS84_WIN out=data/indep_runs/IPL12_NPT_P84_anneal

    # KA_LJ NPT (P=10)
    run_if_needed data/indep_runs/KA_LJ_NPT_P10_hot 9 \
        ./glass_engine_bin pt_npt model=KA_LJ N=256 rho=1.22 P=10.0 dt=0.004 n_equil=300 n_prod=500 sps=100 n_quenches=20 n_warm=3 nve_steps=12000 tau_max_steps=60000 nve_runs=2 ftol=1e-11 seed=102 init_mode=hot Ts=0.62,0.665,0.715,0.77,0.83,0.90,0.98 out=data/indep_runs/KA_LJ_NPT_P10_hot
    run_if_needed data/indep_runs/KA_LJ_NPT_P10_anneal 9 \
        ./glass_engine_bin pt_npt model=KA_LJ N=256 rho=1.22 P=10.0 dt=0.004 n_equil=300 n_prod=500 sps=100 n_quenches=20 n_warm=3 nve_steps=12000 tau_max_steps=60000 nve_runs=2 ftol=1e-11 seed=202 init_mode=anneal Ts=0.62,0.665,0.715,0.77,0.83,0.90,0.98 out=data/indep_runs/KA_LJ_NPT_P10_anneal
    run_if_needed data/indep_runs/KA_LJ_NPT_P10_ti 6 \
        ./glass_engine_bin pt_npt model=KA_LJ N=256 rho=1.05 P=10.0 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=302 init_mode=hot Ts=1.25,1.70,2.60,4.00 out=data/indep_runs/KA_LJ_NPT_P10_ti

    # KA_WCA NVT (r=1.20)
    run_if_needed data/indep_runs/KA_WCA_NVT_hot 9 \
        ./glass_engine_bin pt_nvt model=KA_WCA N=256 rho=1.20 dt=0.004 n_equil=450 n_prod=750 sps=100 n_quenches=20 n_warm=3 nve_steps=12000 tau_max_steps=60000 nve_runs=3 ftol=1e-11 seed=104 init_mode=hot Ts=0.37,0.41,0.45,0.50,0.56,0.63,0.72 out=data/indep_runs/KA_WCA_NVT_hot
    run_if_needed data/indep_runs/KA_WCA_NVT_anneal 9 \
        ./glass_engine_bin pt_nvt model=KA_WCA N=256 rho=1.20 dt=0.004 n_equil=300 n_prod=500 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=204 init_mode=anneal Ts=0.37,0.41,0.45,0.50,0.56,0.63,0.72 out=data/indep_runs/KA_WCA_NVT_anneal
    run_if_needed data/indep_runs/KA_WCA_NVT_ti 6 \
        ./glass_engine_bin pt_nvt model=KA_WCA N=256 rho=1.20 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=304 init_mode=hot Ts=0.95,1.40,2.30,4.00 out=data/indep_runs/KA_WCA_NVT_ti

    # KA_WCA NPT (P=10)
    run_if_needed data/indep_runs/KA_WCA_NPT_P10_hot 9 \
        ./glass_engine_bin pt_npt model=KA_WCA N=256 rho=1.18 P=10.0 dt=0.004 n_equil=300 n_prod=500 sps=100 n_quenches=16 n_warm=2 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=105 init_mode=hot Ts=0.34,0.365,0.39,0.42,0.45,0.49,0.53 out=data/indep_runs/KA_WCA_NPT_P10_hot
    run_if_needed data/indep_runs/KA_WCA_NPT_P10_anneal 9 \
        ./glass_engine_bin pt_npt model=KA_WCA N=256 rho=1.18 P=10.0 dt=0.004 n_equil=300 n_prod=500 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=205 init_mode=anneal Ts=0.34,0.365,0.39,0.42,0.45,0.49,0.53 out=data/indep_runs/KA_WCA_NPT_P10_anneal
    run_if_needed data/indep_runs/KA_WCA_NPT_P10_ti 7 \
        ./glass_engine_bin pt_npt model=KA_WCA N=256 rho=1.00 P=10.0 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=305 init_mode=hot Ts=0.65,0.85,1.25,2.20,4.00 out=data/indep_runs/KA_WCA_NPT_P10_ti

    # WAHN NPT (P=5)
    run_if_needed data/indep_runs/WAHN_NPT_P5_hot 9 \
        ./glass_engine_bin pt_npt model=WAHN N=256 rho=0.75 P=5.0 dt=0.004 n_equil=140 n_prod=260 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=107 init_mode=hot Ts=0.59,0.63,0.67,0.715,0.765,0.82,0.88 out=data/indep_runs/WAHN_NPT_P5_hot
    run_if_needed data/indep_runs/WAHN_NPT_P5_anneal 9 \
        ./glass_engine_bin pt_npt model=WAHN N=256 rho=0.75 P=5.0 dt=0.004 n_equil=140 n_prod=260 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=207 init_mode=anneal Ts=0.59,0.63,0.67,0.715,0.765,0.82,0.88 out=data/indep_runs/WAHN_NPT_P5_anneal
    run_if_needed data/indep_runs/WAHN_NPT_P5_ti 7 \
        ./glass_engine_bin pt_npt model=WAHN N=256 rho=0.62 P=5.0 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=307 init_mode=hot Ts=1.05,1.35,1.85,2.70,4.00 out=data/indep_runs/WAHN_NPT_P5_ti

    # WAHN NPT (P=0)
    run_if_needed data/indep_runs/WAHN_NPT_P0_hot 9 \
        ./glass_engine_bin pt_npt model=WAHN N=256 rho=0.68 P=0.0 dt=0.004 n_equil=120 n_prod=240 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=108 init_mode=hot Ts=0.40,0.425,0.45,0.48,0.51,0.545,0.58 out=data/indep_runs/WAHN_NPT_P0_hot
    run_if_needed data/indep_runs/WAHN_NPT_P0_anneal 9 \
        ./glass_engine_bin pt_npt model=WAHN N=256 rho=0.68 P=0.0 dt=0.004 n_equil=120 n_prod=240 sps=100 n_quenches=16 n_warm=0 nve_steps=10000 tau_max_steps=50000 nve_runs=2 ftol=1e-11 seed=208 init_mode=anneal Ts=0.40,0.425,0.45,0.48,0.51,0.545,0.58 out=data/indep_runs/WAHN_NPT_P0_anneal
    run_if_needed data/indep_runs/WAHN_NPT_P0_ti 5 \
        ./glass_engine_bin pt_npt model=WAHN N=256 rho=0.55 P=0.0 dt=0.004 n_equil=60 n_prod=150 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=308 init_mode=hot Ts=0.64,0.71,0.78 out=data/indep_runs/WAHN_NPT_P0_ti

    # IPL6 NPT (P=21)
    run_if_needed data/indep_runs/IPL6_NPT_P21_hot 9 \
        ./glass_engine_bin pt_npt model=IPL6 N=256 rho=1.00 P=21.0 dt=0.004 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=110 init_mode=hot Ts=0.22,0.24,0.262,0.288,0.318,0.355,0.40 out=data/indep_runs/IPL6_NPT_P21_hot
    run_if_needed data/indep_runs/IPL6_NPT_P21_anneal 9 \
        ./glass_engine_bin pt_npt model=IPL6 N=256 rho=1.00 P=21.0 dt=0.004 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=210 init_mode=anneal Ts=0.22,0.24,0.262,0.288,0.318,0.355,0.40 out=data/indep_runs/IPL6_NPT_P21_anneal
    run_if_needed data/indep_runs/IPL6_NPT_P21_ti 6 \
        ./glass_engine_bin pt_npt model=IPL6 N=256 rho=0.95 P=21.0 dt=0.004 n_equil=50 n_prod=120 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=310 init_mode=hot Ts=0.60,1.00,1.95,4.00 out=data/indep_runs/IPL6_NPT_P21_ti

    # IPL18 NPT (P=50)
    run_if_needed data/indep_runs/IPL18_NPT_P50_hot 9 \
        ./glass_engine_bin pt_npt model=IPL18 N=256 rho=1.20 P=50.0 dt=0.002 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=115 init_mode=hot Ts=1.30,1.39,1.48,1.58,1.69,1.81,1.95 out=data/indep_runs/IPL18_NPT_P50_hot
    run_if_needed data/indep_runs/IPL18_NPT_P50_anneal 9 \
        ./glass_engine_bin pt_npt model=IPL18 N=256 rho=1.20 P=50.0 dt=0.002 n_equil=100 n_prod=200 sps=100 n_quenches=14 n_warm=0 nve_steps=10000 tau_max_steps=45000 nve_runs=2 ftol=1e-11 seed=215 init_mode=anneal Ts=1.30,1.39,1.48,1.58,1.69,1.81,1.95 out=data/indep_runs/IPL18_NPT_P50_anneal
    run_if_needed data/indep_runs/IPL18_NPT_P50_ti 7 \
        ./glass_engine_bin pt_npt model=IPL18 N=256 rho=1.12 P=50.0 dt=0.002 n_equil=50 n_prod=120 sps=100 n_quenches=2 n_warm=0 nve_steps=3000 nve_runs=1 ftol=1e-11 seed=315 init_mode=hot Ts=2.45,3.40,5.00,8.00,12.00 out=data/indep_runs/IPL18_NPT_P50_ti
}

worker_group_1 &
PID1=$!
worker_group_2 &
PID2=$!
wait $PID1 $PID2

# ==============================================================================
# Stage 2: Merge hot + anneal (+ high-T TI leg) into final data/*_summary.csv
# ==============================================================================
# For IPL12 P42 and P84, the full hot CSV contains both window (first 7 Ts) and TI leg (last 5 Ts)
python3 - <<'EOF'
import pandas as pd, subprocess

def split_and_merge_full_hot(full_hot_pref, ann_win_pref, out_pref, T_cut):
    with open(full_hot_pref + "_summary.csv") as f:
        hdr = f.readline()
    df = pd.read_csv(full_hot_pref + "_summary.csv", comment="#").sort_values("T")
    sp = pd.read_csv(full_hot_pref + "_spectra.csv")
    wpref = full_hot_pref + "_win"
    tpref = full_hot_pref + "_ti"
    with open(wpref + "_summary.csv", "w") as f:
        f.write(hdr); df[df["T"] <= T_cut + 1e-4].to_csv(f, index=False, float_format="%.9g")
    with open(tpref + "_summary.csv", "w") as f:
        f.write(hdr); df[df["T"] > T_cut + 1e-4].to_csv(f, index=False, float_format="%.9g")
    sp[sp["T"] <= T_cut + 1e-4].to_csv(wpref + "_spectra.csv", index=False, float_format="%.9g")
    sp[sp["T"] > T_cut + 1e-4].to_csv(tpref + "_spectra.csv", index=False, float_format="%.9g")
    subprocess.run(["python3", "merge_runs.py", wpref, ann_win_pref, out_pref, tpref], check=True)

split_and_merge_full_hot("data/indep_runs/IPL12_NPT_P42_hot", "data/indep_runs/IPL12_NPT_P42_anneal", "data/IPL12_NPT_P42_N256", 1.35)
split_and_merge_full_hot("data/indep_runs/IPL12_NPT_P84_hot", "data/indep_runs/IPL12_NPT_P84_anneal", "data/IPL12_NPT_P84_N256", 2.35)
# Combine scaled-cutoff single diagnostic run cleanly (no duplicate-run SE shrinkage)
with open("data/indep_runs/IPL12_NPT_P84_rcscaled_win_summary.csv") as f:
    hdr_rc = f.readline()
d_w = pd.read_csv("data/indep_runs/IPL12_NPT_P84_rcscaled_win_summary.csv", comment="#")
d_t = pd.read_csv("data/indep_runs/IPL12_NPT_P84_rcscaled_ti_summary.csv", comment="#")
d_rc = pd.concat([d_w, d_t[d_t["T"] > d_w["T"].max() + 1e-5]], ignore_index=True).sort_values("T")
with open("data/IPL12_NPT_P84_rcscaled_N256_summary.csv", "w") as f:
    f.write(hdr_rc); d_rc.to_csv(f, index=False, float_format="%.9g")
EOF

python3 merge_runs.py data/indep_runs/KA_LJ_NVT_hot      data/indep_runs/KA_LJ_NVT_anneal      data/KA_LJ_NVT_r120_N256  data/indep_runs/KA_LJ_NVT_ti
python3 merge_runs.py data/indep_runs/KA_LJ_NPT_P10_hot  data/indep_runs/KA_LJ_NPT_P10_anneal  data/KA_LJ_NPT_P10_N256   data/indep_runs/KA_LJ_NPT_P10_ti
python3 merge_runs.py data/indep_runs/KA_LJ_NPT_P0_hot   data/indep_runs/KA_LJ_NPT_P0_anneal   data/KA_LJ_NPT_P0_N256    data/indep_runs/KA_LJ_NPT_P0_ti
python3 merge_runs.py data/indep_runs/KA_WCA_NVT_hot     data/indep_runs/KA_WCA_NVT_anneal     data/KA_WCA_NVT_r120_N256 data/indep_runs/KA_WCA_NVT_ti
python3 merge_runs.py data/indep_runs/KA_WCA_NPT_P10_hot data/indep_runs/KA_WCA_NPT_P10_anneal data/KA_WCA_NPT_P10_N256  data/indep_runs/KA_WCA_NPT_P10_ti
python3 merge_runs.py data/indep_runs/WAHN_NVT_hot       data/indep_runs/WAHN_NVT_anneal       data/WAHN_NVT_r075_N256   data/indep_runs/WAHN_NVT_ti
python3 merge_runs.py data/indep_runs/WAHN_NPT_P5_hot    data/indep_runs/WAHN_NPT_P5_anneal    data/WAHN_NPT_P5_N256     data/indep_runs/WAHN_NPT_P5_ti
python3 merge_runs.py data/indep_runs/WAHN_NPT_P0_hot    data/indep_runs/WAHN_NPT_P0_anneal    data/WAHN_NPT_P0_N256     data/indep_runs/WAHN_NPT_P0_ti
python3 merge_runs.py data/indep_runs/IPL6_NVT_hot       data/indep_runs/IPL6_NVT_anneal       data/IPL6_NVT_r100_N256   data/indep_runs/IPL6_NVT_ti
python3 merge_runs.py data/indep_runs/IPL6_NPT_P21_hot   data/indep_runs/IPL6_NPT_P21_anneal   data/IPL6_NPT_P21_N256    data/indep_runs/IPL6_NPT_P21_ti
python3 merge_runs.py data/indep_runs/IPL12_NVT_hot      data/indep_runs/IPL12_NVT_anneal      data/IPL12_NVT_r120_N256  data/indep_runs/IPL12_NVT_ti
python3 merge_runs.py data/indep_runs/IPL18_NVT_hot      data/indep_runs/IPL18_NVT_anneal      data/IPL18_NVT_r120_N256  data/indep_runs/IPL18_NVT_ti
python3 merge_runs.py data/indep_runs/IPL18_NPT_P50_hot  data/indep_runs/IPL18_NPT_P50_anneal  data/IPL18_NPT_P50_N256   data/indep_runs/IPL18_NPT_P50_ti

rm -f glass_engine_bin
echo "=== ALL 15 PRODUCTION PATHS + INDEPENDENT STARTS COMPLETE ==="
