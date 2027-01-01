#!/usr/bin/env bash
# Reproduce all revised PC-009763 simulations, uniformity checks, summary tables, and figures.
# Strictly single-threaded per process (set OMP/OPENBLAS/MKL/NUMEXPR=1).
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
TMP="${REV_TMP:-$PWD/.tmp/rev}"
export REV_TMP="$TMP"
export TMPDIR="$TMP"
mkdir -p "$TMP"/{pin_cmp,nbc,diag}

g++ -O3 -march=native -std=c++17 -Wall -Wextra "$SCRIPT_DIR/sim_harmonic.cpp" -o "$TMP/sim_harmonic"
g++ -O3 -march=native -std=c++17 -Wall -Wextra "$SCRIPT_DIR/sim_nbc.cpp" -o "$TMP/sim_nbc"

H="$TMP/sim_harmonic"
N="$TMP/sim_nbc"

# 0. Benchmark / NVE energy conservation & unpinned bulk tau_alpha(c=0) verification
"$H" bench N=1000 T=6.0 dt=0.05 nve=1 steps=50000
"$H" bulk N=256 T=7.0 c=0.0 t_eq0=20000 t_run=25000 dt=0.05 gamma=0.05 phase=eq n_out=12 seed=11 out="$TMP/diag/tau_T70_cm.dat"
"$H" bulk N=256 T=6.0 c=0.0 t_eq0=50000 t_run=100000 dt=0.05 gamma=0.05 phase=eq n_out=12 seed=12 out="$TMP/diag/tau_T60_cm.dat"

# 1. Equilibrate 3 independent N=1000 bulk reference configurations at T=6.0 (t_eq0 = 150,000 > 2 tau_alpha)
"$H" bulk N=1000 T=6.0 c=0.0 t_eq0=150000 t_run=10 dt=0.05 gamma=0.05 phase=eq n_out=1 seed=6001 save_c0="$TMP/c0_bulk_T60_r1.dat" out="$TMP/eqcheck_T60_r1.dat"
"$H" bulk N=1000 T=6.0 c=0.0 t_eq0=150000 t_run=10 dt=0.05 gamma=0.05 phase=eq n_out=1 seed=6002 save_c0="$TMP/c0_bulk_T60_r2.dat" out="$TMP/eqcheck_T60_r2.dat"
"$H" bulk N=1000 T=6.0 c=0.0 t_eq0=150000 t_run=10 dt=0.05 gamma=0.05 phase=eq n_out=1 seed=6003 save_c0="$TMP/c0_bulk_T60_r3.dat" out="$TMP/eqcheck_T60_r3.dat"

# 2. Pinning-protocol uniformity comparison (KB rescaled template vs legacy dilute_template vs i.i.d. random)
python3 "$SCRIPT_DIR/check_pinning_uniformity.py"

# 3. Primary T=6.0, c=0.22 (glass side, > c_K ~ 0.165) under Kob & Berthier rescaled-template pinning (3 realizations)
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r1.dat" repin=1 T=6.0 c=0.22 pin_mode=template pin_seed=7101 save_c0="$TMP/c0_T60_c22_r1.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8101 out="$TMP/slab_T60_c22_r1.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r2.dat" repin=1 T=6.0 c=0.22 pin_mode=template pin_seed=7102 save_c0="$TMP/c0_T60_c22_r2.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8102 out="$TMP/slab_T60_c22_r2.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r3.dat" repin=1 T=6.0 c=0.22 pin_mode=template pin_seed=7103 save_c0="$TMP/c0_T60_c22_r3.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8103 out="$TMP/slab_T60_c22_r3.dat"
"$H" spont load_c0="$TMP/c0_T60_c22_r1.dat" T=6.0 c=0.22 pin_mode=template t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8501 out="$TMP/spont_T60_c22_r1.dat"
"$H" spont load_c0="$TMP/c0_T60_c22_r2.dat" T=6.0 c=0.22 pin_mode=template t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8502 out="$TMP/spont_T60_c22_r2.dat"
"$H" spont load_c0="$TMP/c0_T60_c22_r3.dat" T=6.0 c=0.22 pin_mode=template t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8503 out="$TMP/spont_T60_c22_r3.dat"
"$H" seed geom=slab load_c0="$TMP/c0_T60_c22_r1.dat" T=6.0 c=0.22 pin_mode=template Rs=2.5 dr=0.5 t_run=60000 dt=0.05 gamma=0.05 n_out=12 seed=8601 mismatch=swap_types out="$TMP/mis_T60_c22_r1.dat"

# 4. Liquid-side sensitivity c-scan control at T=6.0 under identical KB rescaled-template pinning (c < c_K ~ 0.165)
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r1.dat" repin=1 T=6.0 c=0.03 pin_mode=template pin_seed=7501 save_c0="$TMP/c0_T60_c03_r1.dat" Rs=2.5 dr=0.5 t_run=40000 dt=0.05 gamma=0.05 n_out=16 seed=8551 out="$TMP/slab_T60_c03_r1.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r1.dat" repin=1 T=6.0 c=0.06 pin_mode=template pin_seed=7401 save_c0="$TMP/c0_T60_c06_r1.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8401 out="$TMP/slab_T60_c06_r1.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r2.dat" repin=1 T=6.0 c=0.06 pin_mode=template pin_seed=7402 save_c0="$TMP/c0_T60_c06_r2.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8402 out="$TMP/slab_T60_c06_r2.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r1.dat" repin=1 T=6.0 c=0.10 pin_mode=template pin_seed=7301 save_c0="$TMP/c0_T60_c10_r1.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8301 out="$TMP/slab_T60_c10_r1.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r2.dat" repin=1 T=6.0 c=0.10 pin_mode=template pin_seed=7302 save_c0="$TMP/c0_T60_c10_r2.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8302 out="$TMP/slab_T60_c10_r2.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r1.dat" repin=1 T=6.0 c=0.13 pin_mode=template pin_seed=7201 save_c0="$TMP/c0_T60_c13_r1.dat" Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=8201 out="$TMP/slab_T60_c13_r1.dat"

# 4b. Direct A/B pinning-bug isolation (dilute_template vs template on identical r1) & T=7.0 N=512 cross-T control
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T60_r1.dat" repin=1 T=6.0 c=0.10 pin_mode=dilute_template pin_seed=7301 Rs=2.5 dr=0.5 t_run=60000 dt=0.05 gamma=0.05 n_out=12 seed=8301 out="$TMP/slab_T60_c10_dilute_r1.dat"
"$H" bulk N=512 T=7.0 c=0.0 t_eq0=40000 t_run=10 dt=0.05 gamma=0.05 phase=eq n_out=1 seed=7001 save_c0="$TMP/c0_bulk_T70_N512.dat" out="$TMP/eqcheck_T70_N512.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T70_N512.dat" repin=1 T=7.0 c=0.10 pin_mode=template pin_seed=7701 Rs=2.0 dr=0.5 t_run=35000 dt=0.05 gamma=0.05 n_out=14 seed=8701 out="$TMP/slab_T70_c10_N512.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T70_N512.dat" repin=1 T=7.0 c=0.15 pin_mode=template pin_seed=7702 Rs=2.0 dr=0.5 t_run=35000 dt=0.05 gamma=0.05 n_out=14 seed=8702 out="$TMP/slab_T70_c15_N512.dat"
"$H" seed geom=slab load_c0="$TMP/c0_bulk_T70_N512.dat" repin=1 T=7.0 c=0.22 pin_mode=template pin_seed=7703 Rs=2.0 dr=0.5 t_run=35000 dt=0.05 gamma=0.05 n_out=14 seed=8703 out="$TMP/slab_T70_c22_N512.dat"

# 5. Secondary model: NBC-2017 swap-equilibrated soft spheres under rescaled dense-liquid template pinning
"$N" seed geom=slab N=1000 eps=0.1 T=0.14 c=0.20 pin_mode=template Rs=2.5 t_eq0=40 t_run=250 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=5 seed=9101 save_c0="$TMP/nbc/c0_T14_c20_tmpl.dat" out="$TMP/nbc/slab_T14_c20_sw_tmpl.dat"
"$N" seed geom=slab N=1000 eps=0.1 T=0.14 c=0.30 pin_mode=template Rs=2.5 t_eq0=40 t_run=400 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=8 seed=9102 save_c0="$TMP/nbc/c0_T14_c30_tmpl.dat" out="$TMP/nbc/slab_T14_c30_sw_tmpl.dat"
"$N" bulk N=1000 eps=0.1 T=0.14 c=0.30 load_c0="$TMP/nbc/c0_T14_c30_tmpl.dat" t_run=400 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=8 seed=9103 out="$TMP/nbc/spont_T14_c30_sw_tmpl.dat"
"$N" seed geom=slab N=1000 eps=0.1 T=0.14 c=0.30 load_c0="$TMP/nbc/c0_T14_c30_tmpl.dat" Rs=2.5 t_run=600 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=0 n_out=6 seed=9104 out="$TMP/nbc/slab_T14_c30_loc_tmpl.dat"

# 6. Build all CSV summary tables and figures
python3 "$SCRIPT_DIR/make_summary.py"
