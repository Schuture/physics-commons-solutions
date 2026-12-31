#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
WORK="${TMPDIR:-${ROOT}/.repro_tmp}/pond_repro"
mkdir -p "${WORK}"

echo "=== 1. Compile axisym_pond.c ==="
gcc -O3 -Wall "${ROOT}/code/axisym_pond.c" -o "${WORK}/axisym_pond" -llapack -lopenblas -lm

echo "=== 2. Analytical verification benchmarks (RT, HR sphere, 660/410/garnet phase & latent heat) ==="
"${WORK}/axisym_pond" bench_mode=2 nr=64  nz=64  rmax_km=1000 zmax_km=1000 bench_h1_km=500 bench_amp_km=1 eta_um=1e20 bench_eta_d=1e20 bench_drho=-30
"${WORK}/axisym_pond" bench_mode=2 nr=128 nz=128 rmax_km=1000 zmax_km=1000 bench_h1_km=500 bench_amp_km=1 eta_um=1e20 bench_eta_d=1e20 bench_drho=-30
"${WORK}/axisym_pond" bench_mode=2 nr=128 nz=128 rmax_km=1000 zmax_km=1000 bench_h1_km=500 bench_amp_km=1 eta_um=1e20 bench_eta_d=1e19 bench_drho=-30
"${WORK}/axisym_pond" bench_mode=1 nr=128 nz=128 rmax_km=4000 zmax_km=4000 bench_R_km=200 eta_um=1e20 bench_eta_d=1e20 bench_drho=-30
"${WORK}/axisym_pond" bench_mode=3 nr=40  nz=40
"${WORK}/axisym_pond" bench_mode=3 nr=40  nz=40 drho_gt=129 gamma_gt=1.5e6 d_gt_km=700 dw_gt_km=35

echo "=== 3. Analytical phase-barrier, solidus vs. d_LAB, HR scaling & exact RT check ==="
python3 "${ROOT}/code/analytical_theory.py"

echo "=== 4. Spot-check canonical dynamical runs (null, 120 km ref, 160 km dT=400/500, trapped B=0.30 & drho660=389) ==="
"${WORK}/axisym_pond" nr=72 nz=48 dT_pond=0 dRho_c=0 t_end_myr=1.0 print_every=100 out="${WORK}/null_check"
"${WORK}/axisym_pond" nr=72 nz=48 rmax_km=2400 zmax_km=1320 pond_shape=1 rp_km=1030 hp_km=300 edge_w_km=30 \
    seed_amp=0.0 dT_pond=400 B=0.0 eta_um=1e20 eta_lm=3e21 d_visc_km=660 w_visc_km=25 \
    Ea=300e3 zeta_c=1.0 eta_min_fac=0.01 eta_max_fac=1000.0 Tp0=1600 d_lab_km=120 \
    alpha0=3e-5 alpha_scale_km=1800 kappa=1e-6 gamma660=-2.5e6 drho660=260 gamma410=3.0e6 drho410=180 \
    dw_phase_km=15 cfl=0.40 dt_max_myr=0.08 t_end_myr=5.5 print_every=400 out="${WORK}/canon_72x48"
"${WORK}/axisym_pond" nr=72 nz=48 rmax_km=2400 zmax_km=1320 pond_shape=1 rp_km=1030 hp_km=300 edge_w_km=30 \
    seed_amp=0.0 dT_pond=400 B=0.0 eta_um=1e20 eta_lm=3e21 d_visc_km=660 w_visc_km=25 \
    Ea=300e3 zeta_c=1.0 eta_min_fac=0.01 eta_max_fac=1000.0 Tp0=1600 d_lab_km=160 \
    alpha0=3e-5 alpha_scale_km=1800 kappa=1e-6 gamma660=-2.5e6 drho660=260 gamma410=3.0e6 drho410=180 \
    dw_phase_km=15 cfl=0.40 dt_max_myr=0.08 t_end_myr=5.5 print_every=400 out="${WORK}/lab160_dT400_72x48"
"${WORK}/axisym_pond" nr=72 nz=48 rmax_km=2400 zmax_km=1320 pond_shape=1 rp_km=1030 hp_km=300 edge_w_km=30 \
    seed_amp=0.0 dT_pond=500 B=0.0 eta_um=1e20 eta_lm=3e21 d_visc_km=660 w_visc_km=25 \
    Ea=300e3 zeta_c=1.0 eta_min_fac=0.01 eta_max_fac=1000.0 Tp0=1600 d_lab_km=160 \
    alpha0=3e-5 alpha_scale_km=1800 kappa=1e-6 gamma660=-2.5e6 drho660=260 gamma410=3.0e6 drho410=180 \
    dw_phase_km=15 cfl=0.40 dt_max_myr=0.08 t_end_myr=3.5 print_every=400 out="${WORK}/lab160_dT500_72x48"
"${WORK}/axisym_pond" nr=72 nz=48 rmax_km=2400 zmax_km=1320 pond_shape=1 rp_km=1030 hp_km=300 edge_w_km=30 \
    seed_amp=0.0 dT_pond=400 B=0.30 eta_um=1e20 eta_lm=3e21 d_visc_km=660 w_visc_km=25 \
    Ea=300e3 zeta_c=1.0 eta_min_fac=0.01 eta_max_fac=1000.0 Tp0=1600 d_lab_km=120 \
    alpha0=3e-5 alpha_scale_km=1800 kappa=1e-6 gamma660=-2.5e6 drho660=260 gamma410=3.0e6 drho410=180 \
    dw_phase_km=15 cfl=0.40 dt_max_myr=0.12 t_end_myr=12.0 print_every=400 out="${WORK}/trapped_B030"
"${WORK}/axisym_pond" nr=72 nz=48 rmax_km=2400 zmax_km=1320 pond_shape=1 rp_km=1030 hp_km=300 edge_w_km=30 \
    seed_amp=0.0 dT_pond=400 B=0.0 eta_um=1e20 eta_lm=3e21 d_visc_km=660 w_visc_km=25 \
    Ea=300e3 zeta_c=1.0 eta_min_fac=0.01 eta_max_fac=1000.0 Tp0=1600 d_lab_km=120 \
    alpha0=3e-5 alpha_scale_km=1800 kappa=1e-6 gamma660=-2.5e6 drho660=389 gamma410=3.0e6 drho410=180 \
    dw_phase_km=15 cfl=0.40 dt_max_myr=0.15 t_end_myr=12.0 print_every=400 out="${WORK}/trapped_dr389"

echo "=== Full suites (optional, longer runtime): ==="
echo "  python3 code/run_lab160_checks.py (21 cratonic 160 km LAB grid, dT & physics checks, ~65 min on 2 cores)"
echo "  python3 code/run_drho660_checks.py (18 targeted drho660/gamma660 & fine-grid checks, ~20 min on 2 cores)"
echo "  python3 code/run_660_physics_checks.py (16 dynamic two-phase pyrolite, rho_ref & resolved-width checks, ~30 min on 2 cores)"
echo "  python3 code/run_suite1.py (triggering threshold, ~15 min)"
echo "  python3 code/run_suite2.py (53-run parameter sweep, ~54 min)"
echo "  python3 code/run_suite3b.py (convergence + fine-grid checks, ~25-30 min)"
echo "Repro spot-check complete in ${WORK}"
