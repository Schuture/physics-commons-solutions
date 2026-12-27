#!/usr/bin/env bash
# Reproduce all PC-009763 simulations and summary tables/figures.
# Strictly single-threaded per process (set OMP/OPENBLAS/MKL/NUMEXPR=1).
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
TMP=.tmp/PC-009763
export TMPDIR="$PWD/$TMP"
mkdir -p "$TMP"/{pilot,diag,long1,long2,long3,below_tc,n2k_sph,conv,final_ctrl,nbc_pilot,nbc_scan,nbc_seed,nbc_prod}

g++ -O3 -march=native -std=c++17 -Wall -Wextra submission/PC-009763/sim_harmonic.cpp -o "$TMP/sim_harmonic"
g++ -O3 -march=native -std=c++17 -Wall -Wextra submission/PC-009763/sim_nbc.cpp -o "$TMP/sim_nbc"

H="$TMP/sim_harmonic"
N="$TMP/sim_nbc"

# 0. Benchmark & NVE energy conservation check
"$H" bench N=2000 T=8.0 dt=0.05 nve=1 steps=50000
"$H" bulk N=1000 T=10.0 c=0.0 t_eq0=1000 t_run=2000 dt=0.05 gamma=0.2 phase=eq n_out=15 seed=1

# 1. Harmonic sphere base configurations & bulk checks
"$H" bulk N=1000 T=8.0 c=0.10 t_eq0=8000 t_run=5000 dt=0.05 gamma=0.2 pin_mode=template seed=101 save_c0="$TMP/pilot/c0_T8_c10.dat" out="$TMP/pilot/bulk_T8_c10.dat"
"$H" bulk N=1000 T=8.0 c=0.25 t_eq0=8000 t_run=5000 dt=0.05 gamma=0.2 pin_mode=template seed=102 save_c0="$TMP/pilot/c0_T8_c25.dat" out="$TMP/pilot/bulk_T8_c25.dat"
"$H" bulk N=1000 T=6.0 c=0.22 t_eq0=25000 t_run=5000 dt=0.05 gamma=0.2 pin_mode=template seed=103 save_c0="$TMP/pilot/c0_T6_c22.dat" out="$TMP/pilot/bulk_T6_c22.dat"
"$H" bulk N=1000 T=8.0 c=0.25 t_eq0=8000 t_run=15000 dt=0.05 gamma=0.05 pin_mode=random seed=403 save_c0="$TMP/diag/c0_T8_c25_rand.dat" out="$TMP/diag/b_T8_c25_rand.dat"

# 2. T=8.0 c=0.25 (3 template realizations + t=300k + i.i.d. random + c=0.10/0.18/0.30 + mismatch)
"$H" seed geom=slab load_c0="$TMP/pilot/c0_T8_c25.dat" T=8.0 c=0.25 Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=501 out="$TMP/long1/slab_T8_c25.dat"
"$H" spont load_c0="$TMP/pilot/c0_T8_c25.dat" T=8.0 c=0.25 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=502 out="$TMP/long1/spont_T8_c25.dat"
"$H" seed geom=slab N=1000 T=8.0 c=0.25 Rs=2.5 dr=0.5 t_eq0=10000 t_run=100000 dt=0.05 gamma=0.05 pin_mode=template n_out=20 seed=602 save_c0="$TMP/long2/c0_T8_c25_r2.dat" out="$TMP/long2/slab_T8_c25_r2.dat"
"$H" spont load_c0="$TMP/long2/c0_T8_c25_r2.dat" T=8.0 c=0.25 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=612 out="$TMP/long2/spont_T8_c25_r2.dat"
"$H" seed geom=slab load_c0="$TMP/long2/c0_T8_c25_r2.dat" T=8.0 c=0.25 Rs=2.5 dr=0.5 t_run=50000 dt=0.05 gamma=0.05 n_out=10 seed=622 mismatch=swap_types out="$TMP/long2/mis_T8_c25_r2.dat"
"$H" seed geom=slab N=1000 T=8.0 c=0.25 Rs=2.5 dr=0.5 t_eq0=10000 t_run=100000 dt=0.05 gamma=0.05 pin_mode=template n_out=20 seed=603 save_c0="$TMP/long2/c0_T8_c25_r3.dat" out="$TMP/long2/slab_T8_c25_r3.dat"
"$H" spont load_c0="$TMP/long2/c0_T8_c25_r3.dat" T=8.0 c=0.25 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=613 out="$TMP/long2/spont_T8_c25_r3.dat"
"$H" seed geom=slab load_c0="$TMP/pilot/c0_T8_c10.dat" T=8.0 c=0.10 Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=633 out="$TMP/long2/slab_T8_c10_long.dat"
"$H" seed geom=slab load_c0="$TMP/pilot/c0_T8_c25.dat" T=8.0 c=0.25 Rs=2.5 dr=0.5 t_run=300000 dt=0.05 gamma=0.05 n_out=30 seed=701 out="$TMP/long3/slab_T8_c25_t300k.dat"
"$H" seed geom=slab load_c0="$TMP/diag/c0_T8_c25_rand.dat" T=8.0 c=0.25 Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=702 out="$TMP/long3/slab_T8_c25_rand.dat"
"$H" seed geom=slab N=1000 T=8.0 c=0.30 Rs=2.5 dr=0.5 t_eq0=10000 t_run=100000 dt=0.05 gamma=0.05 pin_mode=template n_out=20 seed=710 save_c0="$TMP/long3/c0_T8_c30.dat" out="$TMP/long3/slab_T8_c30.dat"
"$H" spont load_c0="$TMP/long3/c0_T8_c30.dat" T=8.0 c=0.30 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=711 out="$TMP/long3/spont_T8_c30.dat"
"$H" seed geom=slab N=1000 T=8.0 c=0.18 Rs=2.5 dr=0.5 t_eq0=10000 t_run=100000 dt=0.05 gamma=0.05 pin_mode=template n_out=20 seed=712 save_c0="$TMP/long3/c0_T8_c18.dat" out="$TMP/long3/slab_T8_c18.dat"

# 3. Near/below T_c (T=6.0 c=0.22 and T=5.5 c=0.20)
"$H" seed geom=slab load_c0="$TMP/pilot/c0_T6_c22.dat" T=6.0 c=0.22 Rs=2.5 dr=0.5 t_run=150000 dt=0.05 gamma=0.05 n_out=25 seed=810 out="$TMP/below_tc/slab_T6_c22_t150k.dat"
"$H" spont load_c0="$TMP/pilot/c0_T6_c22.dat" T=6.0 c=0.22 t_run=150000 dt=0.05 gamma=0.05 n_out=25 seed=811 out="$TMP/below_tc/spont_T6_c22_t150k.dat"
"$H" seed geom=slab N=1000 T=5.5 c=0.20 Rs=2.5 dr=0.5 t_eq0=50000 t_run=150000 dt=0.05 gamma=0.05 pin_mode=template n_out=25 seed=820 save_c0="$TMP/below_tc/c0_T55_c20.dat" out="$TMP/below_tc/slab_T55_c20_t150k.dat"
"$H" spont load_c0="$TMP/below_tc/c0_T55_c20.dat" T=5.5 c=0.20 t_run=150000 dt=0.05 gamma=0.05 n_out=25 seed=821 out="$TMP/below_tc/spont_T55_c20_t150k.dat"

# 4. N=2000 finite-size & spherical seeds Rs=2.0, 3.5, 4.5
"$H" seed geom=slab N=2000 T=8.0 c=0.25 Rs=2.5 dr=0.5 t_eq0=10000 t_run=80000 dt=0.05 gamma=0.05 pin_mode=template n_out=16 seed=950 save_c0="$TMP/n2k_sph/c0_N2k_T8_c25.dat" out="$TMP/n2k_sph/slab_N2k_T8_c25.dat"
"$H" seed geom=sphere load_c0="$TMP/n2k_sph/c0_N2k_T8_c25.dat" T=8.0 c=0.25 Rs=2.0 dr=0.5 t_run=80000 dt=0.05 gamma=0.05 n_out=16 seed=951 out="$TMP/n2k_sph/sph_N2k_T8_c25_Rs2.0.dat"
"$H" seed geom=sphere load_c0="$TMP/n2k_sph/c0_N2k_T8_c25.dat" T=8.0 c=0.25 Rs=3.5 dr=0.5 t_run=80000 dt=0.05 gamma=0.05 n_out=16 seed=952 out="$TMP/n2k_sph/sph_N2k_T8_c25_Rs3.5.dat"
"$H" seed geom=sphere load_c0="$TMP/n2k_sph/c0_N2k_T8_c25.dat" T=8.0 c=0.25 Rs=4.5 dr=0.5 t_run=60000 dt=0.05 gamma=0.05 n_out=12 seed=953 out="$TMP/n2k_sph/sph_N2k_T8_c25_Rs4.5.dat"

# 5. Numerical & physical controls (dt=0.02, Andersen, T=6/5.5 mismatch & liquid controls)
"$H" seed geom=slab load_c0="$TMP/pilot/c0_T8_c25.dat" T=8.0 c=0.25 Rs=2.5 dr=0.5 t_run=50000 dt=0.02 gamma=0.05 n_out=10 seed=501 out="$TMP/conv/slab_T8_c25_dt02.dat"
"$H" seed geom=slab load_c0="$TMP/pilot/c0_T8_c25.dat" T=8.0 c=0.25 Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 thermo=andersen n_out=20 seed=501 out="$TMP/conv/slab_T8_c25_andersen.dat"
"$H" seed geom=slab load_c0="$TMP/pilot/c0_T6_c22.dat" T=6.0 c=0.22 Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=812 mismatch=swap_types out="$TMP/conv/mis_T6_c22.dat"
"$H" seed geom=slab N=1000 T=6.0 c=0.10 Rs=2.5 dr=0.5 t_eq0=25000 t_run=100000 dt=0.05 gamma=0.05 pin_mode=template n_out=20 seed=813 out="$TMP/conv/slab_T6_c10.dat"
"$H" seed geom=slab load_c0="$TMP/below_tc/c0_T55_c20.dat" T=5.5 c=0.20 Rs=2.5 dr=0.5 t_run=100000 dt=0.05 gamma=0.05 n_out=20 seed=970 mismatch=swap_types out="$TMP/final_ctrl/mis_T55_c20.dat"
"$H" seed geom=slab N=1000 T=5.5 c=0.10 Rs=2.5 dr=0.5 t_eq0=25000 t_run=100000 dt=0.05 gamma=0.05 pin_mode=template n_out=20 seed=971 out="$TMP/final_ctrl/slab_T55_c10.dat"
"$H" seed geom=sphere load_c0="$TMP/pilot/c0_T8_c10.dat" T=8.0 c=0.10 Rs=3.5 dr=0.5 t_run=80000 dt=0.05 gamma=0.05 n_out=16 seed=972 out="$TMP/final_ctrl/sph_T8_c10_Rs3.5.dat"

# 6. NBC-2017 swap-equilibrated polydisperse soft spheres (eps=0.1, T_MCT=0.176)
"$N" seed N=1000 eps=0.1 T=0.18 c=0.20 Rs=2.5 t_eq0=40 t_run=200 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=0 n_out=10 seed=701 save_c0="$TMP/nbc_pilot/c0_T18_c20.dat" out="$TMP/nbc_pilot/slab_T18_c20_local.dat"
"$N" seed N=1000 eps=0.1 T=0.18 c=0.20 Rs=2.5 load_c0="$TMP/nbc_pilot/c0_T18_c20.dat" t_run=200 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=10 seed=701 out="$TMP/nbc_pilot/slab_T18_c20_swapdiag.dat"
for cfg in "0.18 0.25" "0.18 0.30" "0.18 0.35" "0.18 0.40" "0.14 0.15" "0.14 0.20" "0.14 0.25" "0.14 0.30" "0.10 0.10" "0.10 0.15" "0.10 0.20"; do
  set -- $cfg; T=$1; c=$2
  "$N" bulk N=1000 eps=0.1 T="$T" c="$c" t_eq0=40 t_run=250 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=5 seed=801 save_c0="$TMP/nbc_scan/c0_T${T}_c${c}.dat" out="$TMP/nbc_scan/sw_T${T}_c${c}.dat"
done
"$N" seed N=1000 eps=0.1 T=0.14 c=0.20 Rs=2.5 load_c0="$TMP/nbc_scan/c0_T0.14_c0.20.dat" t_run=250 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=5 seed=901 out="$TMP/nbc_seed/slab_T14_c20_sw.dat"
"$N" seed N=1000 eps=0.1 T=0.14 c=0.30 Rs=2.5 load_c0="$TMP/nbc_scan/c0_T0.14_c0.30.dat" t_run=400 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=8 seed=902 out="$TMP/nbc_seed/slab_T14_c30_sw.dat"
"$N" bulk N=1000 eps=0.1 T=0.14 c=0.30 load_c0="$TMP/nbc_scan/c0_T0.14_c0.30.dat" t_run=400 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=8 seed=903 out="$TMP/nbc_seed/spont_T14_c30_sw.dat"
"$N" seed N=1000 eps=0.1 T=0.14 c=0.30 Rs=2.5 load_c0="$TMP/nbc_scan/c0_T0.14_c0.30.dat" t_run=1000 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=0 n_out=10 seed=904 out="$TMP/nbc_seed/slab_T14_c30_loc.dat"
"$N" seed N=1000 eps=0.1 T=0.18 c=0.35 Rs=2.5 load_c0="$TMP/nbc_scan/c0_T0.18_c0.35.dat" t_run=400 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=8 seed=905 out="$TMP/nbc_seed/slab_T18_c35_sw.dat"
"$N" seed N=1000 eps=0.1 T=0.18 c=0.35 Rs=2.5 load_c0="$TMP/nbc_scan/c0_T0.18_c0.35.dat" t_run=1000 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=0 n_out=10 seed=906 out="$TMP/nbc_seed/slab_T18_c35_loc.dat"
"$N" seed geom=slab N=2000 eps=0.1 T=0.14 c=0.30 Rs=2.5 dr=0.5 t_eq0=50 t_run=800 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=8 seed=1001 save_c0="$TMP/nbc_prod/c0_N2k_T14_c30.dat" out="$TMP/nbc_prod/slab_N2k_T14_c30_sw.dat"
"$N" bulk N=2000 eps=0.1 T=0.14 c=0.30 load_c0="$TMP/nbc_prod/c0_N2k_T14_c30.dat" t_run=800 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=8 seed=1002 out="$TMP/nbc_prod/spont_N2k_T14_c30_sw.dat"
for Rs in 1.5 2.5 3.5; do
  "$N" seed geom=sphere N=1000 eps=0.1 T=0.14 c=0.30 Rs="$Rs" dr=0.5 load_c0="$TMP/nbc_scan/c0_T0.14_c0.30.dat" t_run=600 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=6 seed=1010 out="$TMP/nbc_prod/sph_T14_c30_Rs${Rs}_sw.dat"
done
"$N" seed geom=slab N=1000 eps=0.1 T=0.18 c=0.35 Rs=2.5 dr=0.5 load_c0="$TMP/nbc_scan/c0_T0.18_c0.35.dat" t_run=2500 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=0 n_out=10 seed=1020 out="$TMP/nbc_prod/slab_T18_c35_loc2500.dat"
"$N" bulk N=1000 eps=0.1 T=0.10 c=0.25 t_eq0=50 t_run=300 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=6 seed=907 save_c0="$TMP/nbc_seed/c0_T10_c25.dat" out="$TMP/nbc_seed/spont_T10_c25_sw.dat"
"$N" bulk N=1000 eps=0.1 T=0.10 c=0.30 t_eq0=50 t_run=300 dt=0.005 gamma=1.0 swap_eq=1 swap_every=10 swap_run=500 n_out=6 seed=908 save_c0="$TMP/nbc_seed/c0_T10_c30.dat" out="$TMP/nbc_seed/spont_T10_c30_sw.dat"

python3 submission/PC-009763/make_summary.py
