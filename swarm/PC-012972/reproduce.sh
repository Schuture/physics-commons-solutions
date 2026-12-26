#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$ROOT/../.." && pwd)"
cd "$REPO"

echo "=== 1. Analytical theory (SymPy symbolic checks + quadrature) ==="
python3 "$ROOT/code/analytical_theory.py"

echo "=== 2. 2D Stokes solver benchmarks (plug flow, Blankenbach 1a, 1D conduction) ==="
python3 "$ROOT/code/stokes2d.py" --benchmark

echo "=== 3. 3D lubrication solver benchmarks (Huppert 1982 ODE/FV, Robin decay) ==="
python3 "$ROOT/code/lubrication3d.py" --benchmark

echo "=== 4. Global swell catalog (Hoggard 2020 Table 2 + King & Adam 2014 Table 3) ==="
python3 "$ROOT/code/build_catalog.py"

if [[ "${1:-}" == "--full" ]]; then
  echo "=== FULL MODE: re-running 2D Stokes patch suite + convergence & zero-exit 3D lubrication ==="
  python3 -u "$ROOT/code/stokes_patch2d.py" --mode all --outdir "$ROOT/data"
  python3 -u -c "
import sys, csv
sys.path.insert(0, '$ROOT/code')
import lubrication3d as l3
long_cfgs = [
    dict(name='hawaii_3d_noSSC_1e20', mode='intraplate', Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=1e20, U_cmyr=8.6, age_myr=85, QB_mgs=2.9, dT_p=160, ssc_on=False, Bi_bg=1.5, c_ssc=0.22, t_end_myr=120, dt_max_myr=0.6, xp_km=1200),
    dict(name='hawaii_3d_SSC_3e19',   mode='intraplate', Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, ssc_on=True,  Bi_bg=1.5, c_ssc=0.22, t_end_myr=120, dt_max_myr=0.6, xp_km=1200),
    dict(name='hawaii_3d_SSC_1e19',   mode='intraplate', Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=1e19, U_cmyr=8.6, age_myr=85, QB_mgs=4.0, dT_p=160, ssc_on=True,  Bi_bg=1.5, c_ssc=0.22, t_end_myr=110, dt_max_myr=0.6, xp_km=1200),
    dict(name='hawaii_3d_fc25',       mode='intraplate', Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, fc=0.25, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, t_end_myr=120, dt_max_myr=0.6, xp_km=1200),
    dict(name='hawaii_3d_grow2p5x',   mode='intraplate', Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, growth_mode='grow_2p5x', t_end_myr=70, dt_max_myr=0.6, xp_km=1200),
    dict(name='iceland_3d_dT120_3e19', mode='ridge',     Lx_km=6400, Ly_km=3000, nx=72, ny=24, nz=20, eta_a=3e19, U_cmyr=0.825, xr_km=3200, xp_km=3200, QB_mgs=4.0, dT_p=120, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, t_end_myr=130, dt_max_myr=0.6),
    dict(name='louisville_3d_3e19',   mode='intraplate', Lx_km=7500, Ly_km=2000, nx=72, ny=20, nz=20, eta_a=3e19, U_cmyr=7.0, age_myr=75, QB_mgs=0.8, dT_p=140, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, t_end_myr=120, dt_max_myr=0.6, xp_km=1200),
    dict(name='capeverde_3d_3e19',    mode='intraplate', Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=1.5, age_myr=125, QB_mgs=2.0, dT_p=160, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, t_end_myr=150, dt_max_myr=0.6, xp_km=1800),
    dict(name='young_ocean_3d',       mode='intraplate', Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=7.5, age_myr=10, QB_mgs=2.0, dT_p=150, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, t_end_myr=120, dt_max_myr=0.6, xp_km=1200),
    dict(name='cont_150km_3d',        mode='intraplate', Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=2.0, cont_hL_km=150, rho_i=0.0, QB_mgs=1.5, dT_p=160, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, t_end_myr=160, dt_max_myr=0.6, xp_km=1500),
    dict(name='craton_220km_3d',      mode='intraplate', Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=2.0, cont_hL_km=220, rho_i=0.0, QB_mgs=1.5, dT_p=160, ssc_on=True, Bi_bg=1.5, c_ssc=0.22, t_end_myr=160, dt_max_myr=0.6, xp_km=1500),
]
rows = [l3.run_lubrication_case(c, verbose=True)[0] for c in long_cfgs]
with open('$ROOT/data/lubrication3d_long.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
crows = [l3.run_lubrication_case(dict(name=nm, mode='intraplate', Lx_km=7500, Ly_km=2200, nx=nx, ny=ny, nz=nz,
    eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, ssc_on=True, Bi_bg=1.5, c_ssc=0.22,
    t_end_myr=120, dt_max_myr=dt, xp_km=1200), verbose=True)[0]
    for nm, nx, ny, nz, dt in [('conv3d_long_54x16x16',54,16,16,0.9),('conv3d_long_72x22x20',72,22,20,0.6),('conv3d_long_96x28x26',96,28,26,0.4),('conv3d_long_120x36x32',120,36,32,0.28)]]
with open('$ROOT/data/lubrication3d_conv.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(crows[0].keys())); w.writeheader(); w.writerows(crows)
"
fi

echo "=== 5. Unified predictive model, 3D validation, global 53-swell MC & figures ==="
python3 "$ROOT/code/synthesis_model.py" --datadir "$ROOT/data"
python3 "$ROOT/code/make_figures.py"
echo "Done. Outputs in $ROOT/data and $ROOT/figures."
