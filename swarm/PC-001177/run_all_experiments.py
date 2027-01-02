#!/usr/bin/env python3
"""
Master Reproducible Experiment & Verification Script for PC-001177:
  "Tidal histories consistent with the Moon's inclination, eccentricity and fossil figure"

Repro command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_all_experiments.py

Outputs:
  results/summary.json
  results/convergence.json
  figures/fig1_benchmarks_and_precambrian.png
  figures/fig2_viability_maps_4channels.png
  figures/fig3_eccentricity_and_rheology_closure.png
  figures/fig4_remelting_and_golden_histories.png
  figures/fig5_ch3_ch4_joint_closure_scans.png
"""
import os, sys, json, time
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lunar_tidal_model import (
    G, M_E, M_M, R_E, R_M, C_E, M_S, a_E, c_M, MYR, GYR,
    J2_FF_OBS, J2_FF_SIG, C22_FF_OBS, C22_FF_SIG,
    A_NOW_RE, I_NOW_DEG, E_NOW, LOD_NOW_HR, IE_NOW_DEG, PREC_PROXIES,
    solve_love_numbers, build_lunar_love_tables,
    integrate_trajectory_nb, avg_J2_C22_nb, solve_cassini_nb,
    universal_recession_integral, conductive_t_lmo_Myr, k_th_for_t_lmo,
    tau_crit_eccentricity, find_astar_self_consistent,
)

RES_DIR = os.path.join(HERE, "results")
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
EMPTY = np.zeros(0, dtype=np.float64)

T0_WALL = time.time()
print("=== [0/6] Building exact 4-layer propagator-matrix Love number tables ===")
LOVE_ARGS = build_lunar_love_tables(n_steps=20)
print(f"  Done in {time.time()-T0_WALL:.2f} s")

def run_traj(sched_mode, sp, a0=6.5, e0=1e-4, i0=0.1, P_E0=4.95, I_E0=13.8,
             a_star=11.65, k_th=1.884, h0=200.0, d0=1.0, h_shut=10.0,
             c_D=0.002, oc_mult=1.0, inc_oc=True, k2Q=6e-4,
             rheo_mode=1, beta_q=0.19, use_sin_i=False, inc_sol=True,
             lpt_a_ov=-1.0, lpt_i=0.0, lpt_e=0.0,
             pk_t=EMPTY, pk_i=EMPTY, pk_e=EMPTY, dt_tol=1.0, t_end=4.5, love_args=None):
    la = LOVE_ARGS if love_args is None else love_args
    return integrate_trajectory_nb(
        sched_mode, float(sp[0]), float(sp[1]), float(sp[2]), float(sp[3]), float(sp[4]),
        float(a0), float(e0), float(i0), float(P_E0), float(I_E0),
        float(a_star), float(k_th), float(h0), float(d0), float(h_shut),
        float(c_D), float(oc_mult), bool(inc_oc), float(k2Q),
        int(rheo_mode), float(beta_q), bool(use_sin_i), bool(inc_sol),
        float(lpt_a_ov), float(lpt_i), float(lpt_e),
        pk_t, pk_i, pk_e, float(dt_tol), float(t_end), *la
    )

# Warm up JIT
_ = run_traj(0, (0.1, 3.25, 180.0, 0.0, 0.0))

summary = {}

# ==============================================================================
# EXPERIMENT 0: BENCHMARKS (Matsuyama+2021 & Downey+2023 & Precambrian Calibration)
# ==============================================================================
print("\n=== [1/6] Experiment 0: Benchmarks vs Matsuyama+2021 & Downey+2023 ===")

# 0a. Homogeneous elastic sphere analytical check
R_t, rho_t, mu_t = 1737e3, 3344.0, 40e9
g_t = (4.0 / 3.0) * np.pi * G * rho_t * R_t
mu_hat = 19.0 * mu_t / (2.0 * rho_t * g_t * R_t)
lays_hom = [
    {'r_in': 0.0, 'r_out': 0.5*R_t, 'rho': rho_t, 'mu': mu_t},
    {'r_in': 0.5*R_t, 'r_out': R_t, 'rho': rho_t, 'mu': mu_t},
]
rh_t = solve_love_numbers(lays_hom, ell=2, forcing='tidal', n_steps=40)
rh_l = solve_love_numbers(lays_hom, ell=2, forcing='load', n_steps=40)
hom_bench = {
    'k2_T_num': float(rh_t['k'].real), 'k2_T_exact': float(1.5/(1.0+mu_hat)),
    'k2_T_err': float(abs(rh_t['k'].real - 1.5/(1.0+mu_hat))),
    'h2_T_err': float(abs(rh_t['h'].real - 2.5/(1.0+mu_hat))),
    'k2_L_err': float(abs(rh_l['k'].real - (-1.0/(1.0+mu_hat)))),
}

# 0b. Matsuyama, Trinh & Keane (2021, PSJ 2:232) Table 1, Table 2, Figs. 3, 5, 6
def m21_layers(Te_km):
    lays = [
        {'r_in': 0.0,   'r_out': 203e3,  'rho': 7700.0, 'mu': 0.0},
        {'r_in': 203e3, 'r_out': 381e3,  'rho': 5730.0, 'mu': 0.0},
        {'r_in': 381e3, 'r_out': 1697e3, 'rho': 3360.0, 'mu': 0.0},
    ]
    if Te_km <= 0.0:
        lays.append({'r_in': 1697e3, 'r_out': 1737e3, 'rho': 2740.0, 'mu': 0.0})
    else:
        lays.append({'r_in': 1697e3, 'r_out': (1737.0 - Te_km)*1e3, 'rho': 2740.0, 'mu': 0.0})
        lays.append({'r_in': (1737.0 - Te_km)*1e3, 'r_out': 1737e3, 'rho': 2740.0, 'mu': 40e9})
    return lays

m21_0 = solve_love_numbers(m21_layers(0.0), ell=2, forcing='tidal', n_steps=40)
m21_128_t = solve_love_numbers(m21_layers(12.8), ell=2, forcing='tidal', n_steps=40)
m21_128_l = solve_love_numbers(m21_layers(12.8), ell=2, forcing='load', n_steps=40)
k2s_m21 = float(m21_0['k'].real)
k2_m21 = float(m21_128_t['k'].real)
k2L_m21 = float(m21_128_l['k'].real)
a_star_m21_J2 = float(((k2s_m21 - k2_m21)*(5.0/6.0)*(M_E/M_M)/J2_FF_OBS)**(1.0/3.0) * (R_M/R_E))
a_star_m21_C22 = float(((k2s_m21 - k2_m21)*(1.0/4.0)*(M_E/M_M)/C22_FF_OBS)**(1.0/3.0) * (R_M/R_E))

wE_now = 2.0 * np.pi / 86164.0905
mu_r = M_E * M_M / (M_E + M_M)
L_EM_now = C_E * wE_now + mu_r * np.sqrt(G * (M_E + M_M) * A_NOW_RE * R_E)
def m21_cst_scan(with_ff):
    a_grid = np.linspace(10.0, 50.0, 401)
    j2s, c22s = avg_J2_C22_nb(13.1*R_E, 0.0, np.deg2rad(-0.16))
    k_arr = np.full(10, k2_m21 if with_ff else k2s_m21)
    br, a_cst, eps_13 = 1, np.nan, np.nan
    ths = np.zeros_like(a_grid)
    for idx, a_RE in enumerate(a_grid):
        w_E = (L_EM_now - mu_r * np.sqrt(G*(M_E+M_M)*a_RE*R_E)) / C_E
        th, br_n, _, _, _ = solve_cassini_nb(
            a_RE*R_E, 0.0, np.deg2rad(5.1), w_E, 12.8, with_ff, k2s_m21, j2s, c22s, br,
            0.0, 10.0, k_arr
        )
        if br == 1 and br_n == 2:
            br = 2
            a_cst = a_RE
        ths[idx] = np.rad2deg(th)
        if abs(a_RE - 13.1) < 0.06:
            eps_13 = np.rad2deg(th)
    return a_grid, ths, float(a_cst), float(eps_13)

a_m21_g, th_m21_hyd, a_cst_m21_hyd, eps13_m21 = m21_cst_scan(False)
_, th_m21_ff, a_cst_m21_ff, _ = m21_cst_scan(True)
m21_bench = {
    'k2_inf_fluid': k2s_m21, 'k2_inf_fluid_ref': 1.44,
    'k2_inf_12p8km': k2_m21, 'k2_inf_12p8km_ref': 1.23,
    'k2_L_12p8km': k2L_m21,  'k2_L_12p8km_ref': -0.83,
    'a_star_J2_RE': a_star_m21_J2, 'a_star_C22_RE': a_star_m21_C22, 'a_star_ref': 13.1,
    'eps_star_deg': eps13_m21, 'eps_star_ref': -0.16,
    'a_CST_hyd_RE': a_cst_m21_hyd, 'a_CST_hyd_ref': 27.0,
    'a_CST_ff_RE': a_cst_m21_ff, 'a_CST_ff_ref': 34.0,
}

# 0c. Downey, Nimmo & Matsuyama (2023) Figs. 2, 3, 4, 5, 6 benchmarks (small-angle rheo_mode=0)
r_d23_f5 = run_traj(
    0, (0.10, 3.25, 180.0, 0.0, 0.0), P_E0=5.6, I_E0=8.0, a_star=12.0,
    k_th=1.884, k2Q=7.5e-4, rheo_mode=0, lpt_i=30.0, lpt_e=0.05
)
a_star_d23 = find_astar_self_consistent(LOVE_ARGS, 0, (0.10, 3.25, 180.0, 0.0, 0.0), 1.884, P_E0_hr=5.6, I_E0_deg=8.0, k2Q_sol=7.5e-4)
r_d23_f5_sc = run_traj(
    0, (0.10, 3.25, 180.0, 0.0, 0.0), P_E0=5.6, I_E0=8.0, a_star=a_star_d23,
    k_th=1.884, k2Q=6.5e-4, rheo_mode=0, lpt_i=30.0, lpt_e=0.05
)

pk_d23_t = np.array([35.0, 70.0, 105.0, 140.0])
pk_d23_i = np.array([4.0, 4.0, 4.0, 4.0])
pk_d23_e = np.array([0.0, 0.0, 0.0, 0.0])
d23_sweep = []
for tau0 in [0.05, 0.10, 0.14, 0.30, 1.0, 10.0, 40.0, 80.0, 100.0]:
    ast = find_astar_self_consistent(LOVE_ARGS, 0, (tau0, 3.25, 180.0, 0.0, 0.0), 1.884, P_E0_hr=5.6, I_E0_deg=8.0, k2Q_sol=6e-4)
    ra = run_traj(0, (tau0, 3.25, 180.0, 0.0, 0.0), P_E0=5.6, I_E0=8.0, i0=12.0, a_star=ast, k_th=1.884, k2Q=6e-4, rheo_mode=0)
    rb = run_traj(0, (tau0, 3.25, 180.0, 0.0, 0.0), P_E0=5.6, I_E0=8.0, i0=0.1, a_star=ast, k_th=1.884, k2Q=6e-4, rheo_mode=0, lpt_i=30.0)
    rc = run_traj(0, (tau0, 3.25, 180.0, 0.0, 0.0), P_E0=5.6, I_E0=8.0, i0=0.1, a_star=ast, k_th=1.884, k2Q=6e-4, rheo_mode=0,
                  pk_t=pk_d23_t, pk_i=pk_d23_i, pk_e=pk_d23_e)
    d23_sweep.append({
        'tau0': float(tau0), 'a_star': round(float(ast), 2), 't_lmo': round(float(rb[11]), 1),
        't_lpt': round(float(rb[13]), 1), 't_cst': round(float(rb[15]), 1),
        'i_f_early': round(float(ra[2]), 2), 'i_f_lpt': round(float(rb[2]), 2), 'i_f_plan': round(float(rc[2]), 2),
    })

k2Q_fig3 = 10.0**brentq(
    lambda lq: run_traj(0, (0.10, 3.25, 180.0, 0.0, 0.0), P_E0=5.6, I_E0=8.0, i0=12.0,
                        a_star=a_star_d23, k_th=1.884, inc_oc=False, k2Q=10**lq, rheo_mode=0)[2] - I_NOW_DEG,
    -5.5, -3.0, xtol=1e-3
)

# 0d. Calibrate Precambrian-consistent 3-epoch schedule (with P_E0=5.12 hr to hit LOD ~ 24 hr AND IE ~ 23.4 deg!)
best_prec = None
for tau_mid in np.linspace(25.0, 34.0, 19):
    for t2 in np.linspace(3.75, 4.05, 13):
        r = run_traj(1, (0.10, 0.25, tau_mid, t2, 180.0), P_E0=5.10, I_E0=13.8, a_star=11.65,
                     k_th=1.884, k2Q=4.5e-4, rheo_mode=1, beta_q=0.19, lpt_i=30.0, lpt_e=0.001)
        chi2 = (((r[17] - 46.45)/1.50)**2 + ((r[18] - 50.24)/0.96)**2 +
                ((r[19] - 53.27)/0.41)**2 + ((r[0] - A_NOW_RE)/0.25)**2)
        if best_prec is None or chi2 < best_prec[0]:
            best_prec = (float(chi2), float(tau_mid), float(t2), r)

chi2_prec, TAU_MID_CAL, T2_CAL, r_prec_cal = best_prec
P_E0_CAL = 5.10
I_E0_CAL = 13.8
# Also check P_E0 adjustment for exact LOD = 24.0 hr at fixed (TAU_MID_CAL, T2_CAL)
print(f"  Matsuyama+21: k2*={k2s_m21:.4f} (1.44), k2(12.8km)={k2_m21:.4f} (1.23), k2L={k2L_m21:.4f} (-0.83), a_CST={a_cst_m21_hyd:.1f}/{a_cst_m21_ff:.1f} RE (27/34)")
print(f"  Downey+23 Fig 5: t_FF={r_d23_f5[9]:.1f} (~23), t_LMO={r_d23_f5[11]:.1f} (115), t_LPT={r_d23_f5[13]:.1f} (140), t_CST={r_d23_f5[15]/1e3:.2f} Gyr (3.3), e_f={r_d23_f5[1]:.2e}")
print(f"  Downey+23 Precambrian discrepancy: a(2.46Ga)={r_d23_f5[18]:.1f} vs 50.24 RE, a(1.40Ga)={r_d23_f5[19]:.1f} vs 53.27 RE")
print(f"  Downey+23 Fig 3 (no ocean tides, i0=12d): required k2/Q = {k2Q_fig3:.2e} (Downey: 1e-5 to 1e-4)")
print(f"  Precambrian-calibrated 3-epoch: tau_mid={TAU_MID_CAL:.2f}s, t2={T2_CAL:.3f}Gyr, chi2={chi2_prec:.2f}")
print(f"    a(3.2Ga)={r_prec_cal[17]:.2f} (46.45), a(2.46Ga)={r_prec_cal[18]:.2f} (50.24), a(1.40Ga)={r_prec_cal[19]:.2f} (53.27), a_f={r_prec_cal[0]:.2f} (60.27)")
print(f"    LOD={r_prec_cal[5]:.2f} hr (24.0), IE={r_prec_cal[4]:.2f} deg (23.4), i_f(k2Q=4.5e-4)={r_prec_cal[2]:.2f} deg, t_CST={r_prec_cal[15]:.1f} Myr at {r_prec_cal[16]:.2f} RE")

summary['benchmarks'] = {
    'homogeneous': hom_bench,
    'matsuyama2021': m21_bench,
    'downey2023_fig5': {
        't_ff_Myr': float(r_d23_f5[9]), 't_lmo_Myr': float(r_d23_f5[11]), 'a_lmo_RE': float(r_d23_f5[12]),
        't_lpt_Myr': float(r_d23_f5[13]), 'a_lpt_RE': float(r_d23_f5[14]),
        't_cst_Gyr': float(r_d23_f5[15]/1e3), 'a_cst_RE': float(r_d23_f5[16]),
        'a_f_RE': float(r_d23_f5[0]), 'i_f_deg': float(r_d23_f5[2]), 'e_f': float(r_d23_f5[1]),
        'J2_f': float(r_d23_f5[6]), 'C22_f': float(r_d23_f5[7]),
        'a_2p46Ga_RE': float(r_d23_f5[18]), 'a_1p40Ga_RE': float(r_d23_f5[19]),
        'a_star_sc_RE': float(a_star_d23), 'i_f_sc_deg': float(r_d23_f5_sc[2]),
    },
    'downey2023_fig2_fig4_sweep': d23_sweep,
    'downey2023_fig3_k2Q_req': float(k2Q_fig3),
    'precambrian_calibration': {
        'tau_mid_s': TAU_MID_CAL, 't2_Gyr': T2_CAL, 'P_E0_hr': P_E0_CAL, 'I_E0_deg': I_E0_CAL,
        'chi2_4pt': chi2_prec,
        'a_3p2Ga': float(r_prec_cal[17]), 'a_2p46Ga': float(r_prec_cal[18]),
        'a_1p40Ga': float(r_prec_cal[19]), 'a_f': float(r_prec_cal[0]),
        'LOD_f_hr': float(r_prec_cal[5]), 'IE_f_deg': float(r_prec_cal[4]),
        't_cst_Myr': float(r_prec_cal[15]), 'a_cst_RE': float(r_prec_cal[16]),
    },
}

# ==============================================================================
# EXPERIMENT 1: ANALYTICAL THEOREMS 1-5 VERIFICATION & CST NO-GO / ESCAPE SURFACE
# ==============================================================================
print("\n=== [2/6] Experiment 1: Verifying Analytical Theorems 1-5 & CST Survival Squeeze ===")

th1_table = []
for a_t in [12.0, 15.82, 16.50, 18.0, 20.0, 22.0, 32.5, 38.0, 41.0]:
    th1_table.append({
        'a_RE': float(a_t),
        'I_canon_5p6h': round(universal_recession_integral(a_t, P_E0_hr=5.6), 3),
        'I_canon_5p1h': round(universal_recession_integral(a_t, P_E0_hr=P_E0_CAL), 3),
        'I_highL_2p8h': round(universal_recession_integral(a_t, P_E0_hr=2.8), 3),
    })

# Theorem 3a: Rheological CST tidal-stalling bifurcation at Precambrian tau_mid = TAU_MID_CAL & modern k2/Q = 6e-4!
beta_grid = np.linspace(-1.0, 1.0, 33)
ilpt_grid = np.linspace(12.0, 68.0, 29)
if_rheo_map = np.zeros((len(beta_grid), len(ilpt_grid)))
stall_rheo_map = np.zeros((len(beta_grid), len(ilpt_grid)))
for ib, bq in enumerate(beta_grid):
    for ii, il in enumerate(ilpt_grid):
        r = run_traj(1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                     a_star=11.65, k_th=1.884, k2Q=6e-4, rheo_mode=1, beta_q=float(bq),
                     lpt_i=float(il), lpt_e=0.001, dt_tol=1.5)
        if_rheo_map[ib, ii] = r[2]
        stall_rheo_map[ib, ii] = r[23]

max_if_of_beta = np.max(if_rheo_map, axis=1)
beta_crit_5deg = float(np.interp(I_NOW_DEG, max_if_of_beta[::-1], beta_grid[::-1]))
beta_crit_ext = float(np.interp(0.5, max_if_of_beta[::-1], beta_grid[::-1]))
max_if_LLR_6e4 = float(np.max([run_traj(1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                        a_star=11.65, k_th=1.884, k2Q=6e-4, rheo_mode=1, beta_q=0.19,
                                        lpt_i=il, lpt_e=0.001)[2] for il in np.linspace(20, 60, 17)]))

# Theorem 3b: Exact CST Survival Escape Thresholds for LLR (beta=0.19), CPL (beta=0), CTL (beta=1.0)
# (i) Max lunar k2/Q at fixed Precambrian tau_mid = TAU_MID_CAL:
k2Q_max_by_rheo = {}
for rname, bq in [('Maxwell_-1', -1.0), ('CPL_0', 0.0), ('LLR_0.19', 0.19), ('CTL_1.0', 1.0)]:
    def f_kq(lq):
        return max(run_traj(1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=11.65, k_th=1.884, k2Q=10**lq, rheo_mode=1, beta_q=bq,
                            lpt_i=il, lpt_e=0.001, dt_tol=1.5)[2] for il in [28.0, 38.0, 48.0]) - I_NOW_DEG
    k2Q_max_by_rheo[rname] = float(10.0**brentq(f_kq, -4.5, -2.7, xtol=2e-3))

# (ii) Min tau_CST at fixed modern k2/Q = 6e-4 for LLR (beta=0.19) and CTL (beta=1.0):
tau_cst_min_by_rheo = {}
for rname, bq in [('CPL_0', 0.0), ('LLR_0.19', 0.19), ('CTL_1.0', 1.0)]:
    def f_tc(tv):
        return max(run_traj(1, (0.10, 0.25, tv, T2_CAL, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=11.65, k_th=1.884, k2Q=6e-4, rheo_mode=1, beta_q=bq,
                            lpt_i=il, lpt_e=0.001, dt_tol=1.5)[2] for il in [28.0, 38.0, 48.0]) - I_NOW_DEG
    tau_cst_min_by_rheo[rname] = float(brentq(f_tc, 18.0, 140.0, xtol=0.2))

print(f"  Theorem 3 CST Squeeze (tau_mid={TAU_MID_CAL:.1f}s, k2/Q=6e-4): max i_f(LLR beta=0.19) = {max_if_LLR_6e4:.2f} deg (<5.15 deg!)")
print(f"    beta_crit(i_f>=5.15d) = {beta_crit_5deg:.3f}, beta_ext(i_f<0.5d) = {beta_crit_ext:.3f}")
print(f"    Max k2/Q at tau_mid={TAU_MID_CAL:.1f}s: { {k: f'{v:.2e}' for k, v in k2Q_max_by_rheo.items()} }")
print(f"    Min tau_CST at k2/Q=6e-4: { {k: round(v, 1) for k, v in tau_cst_min_by_rheo.items()} }")

# Theorem 4: tau_crit,e(a) analytical vs numerical at k2/Q = 6e-4 and 4.5e-4
th4_check = []
L0_c = C_E * (2*np.pi/(P_E0_CAL*3600.0)) + mu_r * np.sqrt(G*(M_E+M_M)*6.5*R_E)
for a_chk in [16.5, 25.0, 35.0, 45.0, 55.0, 60.27]:
    tc_an = tau_crit_eccentricity(a_chk, k2Q_M=6e-4, P_E0_hr=P_E0_CAL, cos_psi=np.cos(np.deg2rad(15.0)))
    w_chk = (L0_c - mu_r * np.sqrt(G*(M_E+M_M)*a_chk*R_E)) / C_E
    P_chk_hr = 2.0 * np.pi / w_chk / 3600.0
    tc_num = brentq(
        lambda tv: run_traj(0, (tv, 10.0, tv, 0.0, 0.0), a0=a_chk, e0=0.02, i0=5.0,
                            P_E0=P_chk_hr, I_E0=15.0, a_star=6.0, k_th=1.884, h0=10.0, d0=39.0, h_shut=10.0,
                            k2Q=6e-4, rheo_mode=1, beta_q=0.19, t_end=0.002)[1] - 0.02,
        5.0, 120.0, xtol=0.05
    )
    th4_check.append({'a_RE': float(a_chk), 'tau_crit_an_s': round(float(tc_an), 2), 'tau_crit_num_s': round(float(tc_num), 2),
                      'rel_err_pct': round(float(100*abs(tc_an-tc_num)/tc_num), 2)})
print("  Theorem 4 tau_crit,e(a) [k2/Q=6e-4]:", [(x['a_RE'], x['tau_crit_an_s'], x['tau_crit_num_s']) for x in th4_check])

summary['theorems'] = {
    'theorem1_universal_integrals': th1_table,
    'theorem3_max_if_LLR_at_6e4': max_if_LLR_6e4,
    'theorem3_beta_crit_5deg': beta_crit_5deg,
    'theorem3_beta_crit_ext': beta_crit_ext,
    'theorem3_k2Q_max_by_rheo': k2Q_max_by_rheo,
    'theorem3_tau_cst_min_by_rheo': tau_cst_min_by_rheo,
    'theorem4_tau_crit_e': th4_check,
}

# ==============================================================================
# EXPERIMENT 2: CONVERGED MULTI-DIMENSIONAL VIABILITY MAPS FOR ALL 4 CHANNELS
# ==============================================================================
print("\n=== [3/6] Experiment 2: Converged Viability Phase Maps for ALL 4 Channels ===")
# Use Escape Hatch B (k2/Q = 4.5e-4, 25% below modern Moon, LLR beta = 0.19) with Precambrian tau_mid = TAU_MID_CAL
# as our CST-viable Precambrian baseline for Channels 2 & 4 (so all 4 channels are directly comparable under Precambrian a(t)!).
K2Q_PREC_VIABLE = 4.5e-4

# --- CHANNEL 1: Early / Two-Moon Excitation (Ward+00; Touma+98; Liu 2025/2026) ---
t_lmo_c1 = np.geomspace(0.05, 200.0, 27)
k2Q_c1 = np.geomspace(1e-5, 1e-3, 27)
if_c1_i12 = np.zeros((len(t_lmo_c1), len(k2Q_c1)))
if_c1_liu = np.zeros((len(t_lmo_c1), len(k2Q_c1)))
ef_c1_liu = np.zeros((len(t_lmo_c1), len(k2Q_c1)))
for it, tl in enumerate(t_lmo_c1):
    kth = k_th_for_t_lmo(tl)
    for iq, kq in enumerate(k2Q_c1):
        r1 = run_traj(1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), a0=6.5, e0=1e-3, i0=12.0,
                      P_E0=P_E0_CAL, I_E0=I_E0_CAL, a_star=11.65, k_th=kth, k2Q=float(kq), rheo_mode=1, beta_q=0.19, dt_tol=2.0)
        r2 = run_traj(1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), a0=10.0, e0=0.30, i0=15.0,
                      P_E0=P_E0_CAL, I_E0=I_E0_CAL, a_star=11.65, k_th=kth, k2Q=float(kq), rheo_mode=1, beta_q=0.19, dt_tol=2.0)
        if_c1_i12[it, iq] = r1[2]
        if_c1_liu[it, iq] = r2[2]
        ef_c1_liu[it, iq] = r2[1]

cD_c1 = np.geomspace(1e-7, 1e-2, 23)
if_c1_cD = np.zeros((len(cD_c1), len(k2Q_c1)))
for ic, cdv in enumerate(cD_c1):
    for iq, kq in enumerate(k2Q_c1):
        r = run_traj(1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), a0=10.0, e0=0.15, i0=15.0,
                     P_E0=P_E0_CAL, I_E0=I_E0_CAL, a_star=11.65, k_th=1.884, c_D=float(cdv), k2Q=float(kq),
                     rheo_mode=1, beta_q=0.19, dt_tol=2.0)
        if_c1_cD[ic, iq] = r[2]

c1_max_tlmo_i12 = float(np.max(t_lmo_c1[np.any(if_c1_i12 >= 4.5, axis=1)])) if np.any(if_c1_i12 >= 4.5) else 0.0
c1_max_tlmo_liu = float(np.max(t_lmo_c1[np.any(if_c1_liu >= 4.5, axis=1)])) if np.any(if_c1_liu >= 4.5) else 0.0
c1_max_k2Q_i12 = float(np.max(k2Q_c1[np.any(if_c1_i12 >= 4.5, axis=0)])) if np.any(if_c1_i12 >= 4.5) else 0.0
c1_max_k2Q_liu = float(np.max(k2Q_c1[np.any(if_c1_liu >= 4.5, axis=0)])) if np.any(if_c1_liu >= 4.5) else 0.0
c1_max_cD_104Myr = float(np.max(cD_c1[np.any(if_c1_cD >= 4.5, axis=1)])) if np.any(if_c1_cD >= 4.5) else 0.0
print(f"  Channel 1 (Early/Two-Moon, cD=0.002): i0=12d -> t_LMO<={c1_max_tlmo_i12:.2f}Myr, k2/Q<={c1_max_k2Q_i12:.2e};")
print(f"            Liu+25/26 (i0=15d,e0=0.3,a0=10RE) -> t_LMO<={c1_max_tlmo_liu:.2f}Myr, k2/Q<={c1_max_k2Q_liu:.2e}; cD_eff(104Myr)<={c1_max_cD_104Myr:.2e}")

# --- CHANNEL 2: LPT-Only (Canonical a_LPT~16.5 RE AND High-L_EM a_LPT=20, 22 RE) ---
N_GRID = 33
tau0_c2 = np.geomspace(0.01, 15.0, N_GRID)
tlmo_c2 = np.linspace(10.0, 250.0, N_GRID)

def compute_channel2_grid(tau_arr, tlmo_arr, a_lpt_ov=-1.0, P_E0=P_E0_CAL, lpt_i=32.0, k2Q=K2Q_PREC_VIABLE, dt_tol=2.0):
    nt, nl = len(tau_arr), len(tlmo_arr)
    if_map = np.zeros((nt, nl))
    I_lpt = universal_recession_integral(a_lpt_ov if a_lpt_ov > 0 else 16.50, P_E0_hr=P_E0)
    for it, t0v in enumerate(tau_arr):
        for il, tlv in enumerate(tlmo_arr):
            kth = k_th_for_t_lmo(tlv)
            # Turn on Precambrian ocean tides 20 Myr after predicted LPT crossing (capped at 1.5 Gyr)
            t_turn_G = min(1.5, max(0.08, (I_lpt / t0v + 20.0) / 1e3))
            ast = min(15.6, max(7.2, 11.65 + 1.15 * np.log10(t0v / 0.10) - 1.1 * np.log10(tlv / 104.0)))
            r = run_traj(1, (float(t0v), t_turn_G, TAU_MID_CAL, T2_CAL, 180.0),
                         P_E0=P_E0, I_E0=I_E0_CAL, a_star=ast, k_th=kth, k2Q=k2Q,
                         rheo_mode=1, beta_q=0.19, lpt_a_ov=a_lpt_ov, lpt_i=lpt_i, lpt_e=0.001, dt_tol=dt_tol)
            if_map[it, il] = r[2]
    return if_map

def extract_c2_upper_bound(tau_arr, tlmo_arr, if_map, thresh=4.5):
    bnds = np.full(len(tlmo_arr), np.nan)
    for il in range(len(tlmo_arr)):
        col = if_map[:, il]
        idx_ok = np.where(col >= thresh)[0]
        if len(idx_ok) > 0:
            i_last = idx_ok[-1]
            if i_last < len(tau_arr) - 1:
                f = (col[i_last] - thresh) / max(col[i_last] - col[i_last+1], 1e-9)
                bnds[il] = 10.0**(np.log10(tau_arr[i_last]) + f*(np.log10(tau_arr[i_last+1]) - np.log10(tau_arr[i_last])))
            else:
                bnds[il] = tau_arr[i_last]
    return bnds

if_c2_can = compute_channel2_grid(tau0_c2, tlmo_c2, a_lpt_ov=-1.0, P_E0=P_E0_CAL, lpt_i=32.0)
if_c2_hi20 = compute_channel2_grid(tau0_c2, tlmo_c2, a_lpt_ov=20.0, P_E0=3.2, lpt_i=32.0)
if_c2_hi22 = compute_channel2_grid(tau0_c2, tlmo_c2, a_lpt_ov=22.0, P_E0=2.8, lpt_i=32.0)

bnd_c2_can = extract_c2_upper_bound(tau0_c2, tlmo_c2, if_c2_can)
bnd_c2_hi20 = extract_c2_upper_bound(tau0_c2, tlmo_c2, if_c2_hi20)
bnd_c2_hi22 = extract_c2_upper_bound(tau0_c2, tlmo_c2, if_c2_hi22)
I_can_165 = universal_recession_integral(16.50, P_E0_hr=P_E0_CAL)
I_hi20 = universal_recession_integral(20.0, P_E0_hr=3.2)
I_hi22 = universal_recession_integral(22.0, P_E0_hr=2.8)
an_c2_can = I_can_165 / tlmo_c2
an_c2_hi20 = I_hi20 / tlmo_c2
an_c2_hi22 = I_hi22 / tlmo_c2

print("  Channel 2 LPT upper speed limit tau_{0,max} [s] (numerical vs Theorem 1 analytical):")
for t_ref in [30.0, 100.0, 150.0, 200.0]:
    idx = int(np.argmin(np.abs(tlmo_c2 - t_ref)))
    print(f"    t_LMO={tlmo_c2[idx]:5.1f}Myr | Can(16.5RE): num={bnd_c2_can[idx]:.3f} an={an_c2_can[idx]:.3f} | "
          f"Hi20(20RE): num={bnd_c2_hi20[idx]:.3f} an={an_c2_hi20[idx]:.3f} | Hi22(22RE): num={bnd_c2_hi22[idx]:.3f} an={an_c2_hi22[idx]:.3f}")

# --- CHANNEL 2 ECCENTRICITY FINE-TUNING MAP: (dt_turn = t_turn - t_LPT, e_LPT) ---
dt_turn_arr = np.linspace(-3.0, 27.0, 31)
e_lpt_arr = np.geomspace(0.005, 0.40, 31)
ef_c2_ft = np.zeros((len(dt_turn_arr), len(e_lpt_arr)))
runaway_c2_ft = np.zeros((len(dt_turn_arr), len(e_lpt_arr)))
t_lpt_ref = float(run_traj(1, (0.10, 0.30, TAU_MID_CAL, T2_CAL, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                           a_star=11.65, k_th=1.884, k2Q=K2Q_PREC_VIABLE, lpt_i=30.0)[13])
for idt, dtt in enumerate(dt_turn_arr):
    t_turn_G = (t_lpt_ref + dtt) / 1e3
    for ie, el in enumerate(e_lpt_arr):
        r = run_traj(1, (0.10, t_turn_G, TAU_MID_CAL, T2_CAL, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                     a_star=11.65, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                     lpt_i=30.0, lpt_e=float(el), dt_tol=2.0)
        ef_c2_ft[idt, ie] = r[1]
        runaway_c2_ft[idt, ie] = r[22]

ft_widths = {}
for e_probe in [0.05, 0.15, 0.30]:
    ie = int(np.argmin(np.abs(e_lpt_arr - e_probe)))
    col = ef_c2_ft[:, ie]
    log_col = np.log10(np.clip(col, 1e-12, 1.0))
    idx_desc = np.where((dt_turn_arr >= 0.0) & (runaway_c2_ft[:, ie] < 0.5))[0]
    t_hi = t_lo = np.nan
    for k in range(len(idx_desc)-1):
        i1, i2 = idx_desc[k], idx_desc[k+1]
        if (log_col[i1] >= np.log10(0.07)) and (log_col[i2] <= np.log10(0.07)):
            f = (log_col[i1] - np.log10(0.07)) / max(log_col[i1] - log_col[i2], 1e-9)
            t_hi = float(dt_turn_arr[i1] + f * (dt_turn_arr[i2] - dt_turn_arr[i1]))
        if (log_col[i1] >= np.log10(0.04)) and (log_col[i2] <= np.log10(0.04)):
            f = (log_col[i1] - np.log10(0.04)) / max(log_col[i1] - log_col[i2], 1e-9)
            t_lo = float(dt_turn_arr[i1] + f * (dt_turn_arr[i2] - dt_turn_arr[i1]))
    ft_widths[f"e_LPT={e_probe:.2f}"] = {
        'dt_turn_center_Myr': round(0.5*(t_hi+t_lo), 2) if np.isfinite(t_hi+t_lo) else None,
        'dt_turn_width_Myr': round(t_lo - t_hi, 2) if np.isfinite(t_hi+t_lo) else None,
    }
print(f"  Channel 2 LPT-only eccentricity fine-tuning strip (0.04<=e_f<=0.07, k2Q={K2Q_PREC_VIABLE:.1e}): {ft_widths}")

# --- CHANNEL 3: Planetesimal-Only (varying tau_0, t_LMO, and depletion epoch t_dep) ---
tau0_c3 = np.geomspace(5.0, 250.0, N_GRID)
tlmo_c3 = np.linspace(10.0, 250.0, N_GRID)

def compute_channel3_grid(tau_arr, tlmo_arr, t_dep_Myr=140.0, k2Q=K2Q_PREC_VIABLE, dt_tol=2.0):
    """Fixed-schedule Channel 3 map (inclination-only necessary conditions under baseline schedule)."""
    nt, nl = len(tau_arr), len(tlmo_arr)
    if_map = np.zeros((nt, nl))
    af_map = np.zeros((nt, nl))
    ef_map = np.zeros((nt, nl))
    tcst_map = np.zeros((nt, nl))
    pk_t = np.array([0.25, 0.50, 0.75, 1.00]) * t_dep_Myr
    pk_i = np.array([4.0, 4.0, 4.0, 4.0])
    pk_e = np.array([0.01, 0.01, 0.01, 0.025])
    for it, t0v in enumerate(tau_arr):
        for il, tlv in enumerate(tlmo_arr):
            kth = k_th_for_t_lmo(tlv)
            # Keep early Earth at tau0 through t_dep when tau0 >= tau_mid (fast early recession),
            # otherwise step to Precambrian tau_mid at t_turn = max(0.25 Gyr, t_dep) (no premature boost)
            t1_G = (t_dep_Myr / 1e3) if t0v >= TAU_MID_CAL else max(0.25, t_dep_Myr / 1e3)
            ast = min(15.6, max(12.5, 13.8 + 0.5 * np.log10(t0v / 10.0)))
            r = run_traj(1, (float(t0v), t1_G, TAU_MID_CAL, T2_CAL, 180.0),
                         P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1, a_star=ast, k_th=kth, k2Q=k2Q,
                         rheo_mode=1, beta_q=0.19, pk_t=pk_t, pk_i=pk_i, pk_e=pk_e, dt_tol=dt_tol)
            if_map[it, il] = r[2]
            af_map[it, il] = r[0]
            ef_map[it, il] = r[1]
            tcst_map[it, il] = r[15]
    return if_map, af_map, ef_map, tcst_map

def compute_channel3_retuned_grid(tau_arr, tlmo_arr, t_dep_Myr=140.0, k2Q=K2Q_PREC_VIABLE):
    """Full 5-observable retuned Channel 3 map: for each (tau_0, t_LMO) with fixed 4x4 deg kicks,
    retune post-t_dep (tau_mid, t2) for a_f=60.27 RE and minimal Precambrian chi^2, self-consistent
    a* for J2_FF, and de_4 for e_f=0.0549."""
    nt, nl = len(tau_arr), len(tlmo_arr)
    if_ret = np.zeros((nt, nl))
    af_ret = np.zeros((nt, nl))
    ef_ret = np.zeros((nt, nl))
    ff_ret = np.zeros((nt, nl), dtype=bool)
    chi2_ret = np.full((nt, nl), np.nan)
    tm_row = np.full(nt, np.nan)
    t2_row = np.full(nt, np.nan)
    pk_t = np.array([0.25, 0.50, 0.75, 1.00]) * t_dep_Myr
    pk_i = np.array([4.0, 4.0, 4.0, 4.0])
    for it, t0v in enumerate(tau_arr):
        if t0v < 20.0:
            continue
        t1_G = t_dep_Myr / 1e3
        kth_ref = k_th_for_t_lmo(30.0)
        ast_ref = min(15.6, max(12.5, 13.8 + 0.5 * np.log10(t0v / 10.0)))
        best = None
        for tm in [8.0, 12.0, 16.0, 18.0, 20.0, 22.0, 25.0]:
            def fa0(t2v):
                return run_traj(1, (float(t0v), t1_G, tm, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                i0=0.1, a_star=ast_ref, k_th=kth_ref, k2Q=k2Q, rheo_mode=1, beta_q=0.19,
                                pk_t=pk_t, pk_i=pk_i, pk_e=np.array([0.005, 0.005, 0.005, 0.016]), dt_tol=3.5)[0] - A_NOW_RE
            f1, f2 = fa0(3.1), fa0(4.48)
            if f1 * f2 <= 0.0:
                t2v = float(brentq(fa0, 3.1, 4.48, xtol=0.02))
                r0 = run_traj(1, (float(t0v), t1_G, tm, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                              i0=0.1, a_star=ast_ref, k_th=kth_ref, k2Q=k2Q, rheo_mode=1, beta_q=0.19,
                              pk_t=pk_t, pk_i=pk_i, pk_e=np.array([0.005, 0.005, 0.005, 0.016]), dt_tol=3.5)
                c2 = ((r0[17] - 46.45)/1.50)**2 + ((r0[18] - 50.24)/0.96)**2 + ((r0[19] - 53.27)/0.41)**2
                if best is None or c2 < best[0]:
                    best = (c2, tm, t2v)
        tm_opt, t2_opt = (best[1], best[2]) if best else (20.0, 3.95)
        tm_row[it], t2_row[it] = tm_opt, t2_opt
        for il, tlv in enumerate(tlmo_arr):
            if tlv > t_dep_Myr + 15.0:
                continue
            kth = k_th_for_t_lmo(tlv)
            r_pre = run_traj(1, (float(t0v), t1_G, tm_opt, t2_opt, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                             i0=0.1, a_star=ast_ref, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19,
                             pk_t=pk_t, pk_i=pk_i, pk_e=np.array([0.005, 0.005, 0.005, 0.016]), dt_tol=3.0)
            if r_pre[2] < 3.0:
                if_ret[it, il] = r_pre[2]
                continue
            ast = find_astar_self_consistent(LOVE_ARGS, 1, (float(t0v), t1_G, tm_opt, t2_opt, 180.0), kth,
                                             P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=k2Q)
            if not np.isfinite(ast):
                continue
            de4 = 0.016
            t2v = t2_opt
            def fe1(de):
                return run_traj(1, (float(t0v), t1_G, tm_opt, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                i0=0.1, a_star=ast, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19,
                                pk_t=pk_t, pk_i=pk_i, pk_e=np.array([0.005, 0.005, 0.005, de]), dt_tol=3.0)[1] - E_NOW
            if fe1(0.001) * fe1(0.18) <= 0.0:
                de4 = float(brentq(fe1, 0.001, 0.18, xtol=5e-4))
            def fa1(t2x):
                return run_traj(1, (float(t0v), t1_G, tm_opt, t2x, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                i0=0.1, a_star=ast, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19,
                                pk_t=pk_t, pk_i=pk_i, pk_e=np.array([0.005, 0.005, 0.005, de4]), dt_tol=3.0)[0] - A_NOW_RE
            if fa1(3.1) * fa1(4.49) <= 0.0:
                t2v = float(brentq(fa1, 3.1, 4.49, xtol=0.01))
            def fe2(de):
                return run_traj(1, (float(t0v), t1_G, tm_opt, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                i0=0.1, a_star=ast, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19,
                                pk_t=pk_t, pk_i=pk_i, pk_e=np.array([0.005, 0.005, 0.005, de]), dt_tol=3.0)[1] - E_NOW
            lo_e, hi_e = max(0.0005, de4 * 0.5), min(0.22, de4 * 2.0)
            if fe2(lo_e) * fe2(hi_e) <= 0.0:
                de4 = float(brentq(fe2, lo_e, hi_e, xtol=3e-4))
            r = run_traj(1, (float(t0v), t1_G, tm_opt, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                         i0=0.1, a_star=ast, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19,
                         pk_t=pk_t, pk_i=pk_i, pk_e=np.array([0.005, 0.005, 0.005, de4]), dt_tol=2.0)
            if_ret[it, il] = r[2]
            af_ret[it, il] = r[0]
            ef_ret[it, il] = r[1]
            ff_ret[it, il] = (abs(r[6] - J2_FF_OBS) <= J2_FF_SIG) and (abs(r[7] - C22_FF_OBS) <= C22_FF_SIG)
            chi2_ret[it, il] = ((r[17] - 46.45)/1.50)**2 + ((r[18] - 50.24)/0.96)**2 + ((r[19] - 53.27)/0.41)**2
    pass5 = (if_ret >= 4.5) & (np.abs(af_ret - A_NOW_RE) <= 0.5) & (np.abs(ef_ret - E_NOW) <= 0.005) & ff_ret
    pass5_prec = pass5 & (chi2_ret <= 9.0)
    return if_ret, af_ret, ef_ret, ff_ret, chi2_ret, pass5, pass5_prec, tm_row, t2_row

def _extract_joint_boundary(tau_arr, tlmo_arr, mask, chi2_map=None, tm_row=None, t2_row=None):
    rows = []
    for it, t0v in enumerate(tau_arr):
        ok = np.where(mask[it, :])[0]
        if len(ok) > 0:
            entry = {
                'tau0_s': round(float(t0v), 2),
                't_lmo_min_Myr': round(float(tlmo_arr[ok[0]]), 1),
                't_lmo_max_Myr': round(float(tlmo_arr[ok[-1]]), 1),
                'n_cols': int(len(ok)),
            }
            if chi2_map is not None:
                entry['chi2_prec_min'] = round(float(np.nanmin(chi2_map[it, ok])), 2)
                entry['chi2_prec_max'] = round(float(np.nanmax(chi2_map[it, ok])), 2)
            if tm_row is not None and np.isfinite(tm_row[it]):
                entry['tau_mid_opt_s'] = round(float(tm_row[it]), 1)
                entry['t2_opt_Gyr'] = round(float(t2_row[it]), 2)
            rows.append(entry)
    return rows

c3_results = {}
for t_dep in [80.0, 140.0, 200.0]:
    if3, af3, ef3, tcst3 = compute_channel3_grid(tau0_c3, tlmo_c3, t_dep_Myr=t_dep)
    viable_mask = (if3 >= 4.5)
    ok_rows = np.where(np.any(viable_mask, axis=1))[0]
    tau_min_num = float(tau0_c3[ok_rows[0]]) if len(ok_rows) > 0 else np.nan
    # Analytical Theorem 2 lower bound: t_CST(tau0) <= t_dep (using actual fossil-figure a_CST ~ 34.5 RE)
    tau_min_an = universal_recession_integral(34.5, P_E0_hr=P_E0_CAL) / t_dep
    max_tlmo_num = float(np.max(tlmo_c3[np.any(viable_mask, axis=0)])) if np.any(viable_mask) else np.nan
    jb_inc = _extract_joint_boundary(tau0_c3, tlmo_c3, viable_mask)

    # Full 5-observable retuned closure across the 33x33 grid (fixed 4x4 deg kicks)
    if3r, af3r, ef3r, ff3r, chi2_3r, pass5, pass5_prec, tm_r, t2_r = compute_channel3_retuned_grid(
        tau0_c3, tlmo_c3, t_dep_Myr=t_dep
    )
    ok_r5 = np.where(np.any(pass5, axis=1))[0]
    ok_r5p = np.where(np.any(pass5_prec, axis=1))[0]
    jb_5obs = _extract_joint_boundary(tau0_c3, tlmo_c3, pass5, chi2_3r, tm_r, t2_r)
    jb_5obs_prec = _extract_joint_boundary(tau0_c3, tlmo_c3, pass5_prec, chi2_3r, tm_r, t2_r)

    c3_entry = {
        'if_map': if3, 'af_map': af3, 'ef_map': ef3, 'tcst_map': tcst3,
        'pass5_map': pass5, 'pass5_prec_map': pass5_prec, 'chi2_ret_map': chi2_3r,
        # Fixed-schedule inclination-only necessary conditions:
        'tau0_min_num_s': round(tau_min_num, 1), 'tau0_min_an_s': round(tau_min_an, 1),
        't_lmo_max_num_Myr': round(max_tlmo_num, 1),
        'viable_frac_pct': round(100.0 * float(np.mean(viable_mask)), 2),
        'inc_only_passing_af_range_RE': [round(float(af3[viable_mask].min()), 2), round(float(af3[viable_mask].max()), 2)],
        'inc_only_passing_ef_range': [round(float(ef3[viable_mask].min()), 4), round(float(ef3[viable_mask].max()), 4)],
        'joint_boundary_inc_only': jb_inc,
        # Retuned 5-observable closed region (a_f=60.27+-0.5, e_f=0.0549+-0.005, i_f>=4.5, J2/C22 1-sigma):
        'retuned_5obs_viable_frac_pct': round(100.0 * float(np.mean(pass5)), 2),
        'retuned_5obs_tau0_min_s': round(float(tau0_c3[ok_r5[0]]), 1) if len(ok_r5) > 0 else None,
        'retuned_5obs_t_lmo_max_Myr': round(float(np.max(tlmo_c3[np.any(pass5, axis=0)])), 1) if np.any(pass5) else None,
        'joint_boundary_5obs': jb_5obs,
        # Retuned 5-observable + Precambrian proxy region (chi2_prec <= 9.0):
        'retuned_5obs_prec_viable_frac_pct': round(100.0 * float(np.mean(pass5_prec)), 2),
        'retuned_5obs_prec_tau0_range_s': [round(float(tau0_c3[ok_r5p[0]]), 1), round(float(tau0_c3[ok_r5p[-1]]), 1)] if len(ok_r5p) > 0 else None,
        'retuned_5obs_prec_t_lmo_max_Myr': round(float(np.max(tlmo_c3[np.any(pass5_prec, axis=0)])), 1) if np.any(pass5_prec) else None,
        'joint_boundary_5obs_prec': jb_5obs_prec,
    }
    if int(t_dep) == 80:
        it31 = int(np.argmin(np.abs(tau0_c3 - 31.3)))
        il62 = int(np.argmin(np.abs(tlmo_c3 - 62.5)))
        c3_entry['check_extreme_pair_31p3_62p5_if_deg'] = round(float(if3[it31, il62]), 3)
    c3_results[int(t_dep)] = c3_entry
    print(f"  Channel 3 (t_dep={t_dep:.0f} Myr): inc-only={c3_entry['viable_frac_pct']:.2f}% (a_f={c3_entry['inc_only_passing_af_range_RE']}, e_f={c3_entry['inc_only_passing_ef_range']}); "
          f"retuned 5-obs={c3_entry['retuned_5obs_viable_frac_pct']:.2f}% (tau0>={c3_entry['retuned_5obs_tau0_min_s']}s, t_LMO<={c3_entry['retuned_5obs_t_lmo_max_Myr']}Myr); "
          f"5-obs+Prec(chi2<=9)={c3_entry['retuned_5obs_prec_viable_frac_pct']:.2f}% (tau0 in {c3_entry['retuned_5obs_prec_tau0_range_s']}s)")

# Low-tau_0 edge checks: retuning final kick amplitude di_4 (as in Gold-C) recovers exact 5-obs closure down to inc-only floor
ch3_low_tau0_retuned_di4 = []
for t_dep_c, t0v_c, tlv_c in [(80.0, 31.29, 15.0), (80.0, 45.15, 15.0), (140.0, 31.29, 20.0), (200.0, 24.50, 10.0), (200.0, 31.29, 45.0)]:
    kth_c = k_th_for_t_lmo(tlv_c)
    t1_c = t_dep_c / 1e3
    pkt_c = np.array([0.25, 0.50, 0.75, 1.00]) * t_dep_c
    ast_c = find_astar_self_consistent(LOVE_ARGS, 1, (t0v_c, t1_c, 22.0, 3.95, 180.0), kth_c,
                                       P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=K2Q_PREC_VIABLE)
    t2_c, de4_c, di4_c = 3.95, 0.020, 6.0
    for _ in range(2):
        de4_c = float(brentq(lambda de: run_traj(1, (t0v_c, t1_c, 22.0, t2_c, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                                                 a_star=ast_c, k_th=kth_c, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                                                 pk_t=pkt_c, pk_i=np.array([4., 4., 4., di4_c]), pk_e=np.array([.005, .005, .005, de]))[1] - E_NOW,
                             0.0005, 0.15, xtol=2e-4))
        di4_c = float(brentq(lambda di: run_traj(1, (t0v_c, t1_c, 22.0, t2_c, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                                                 a_star=ast_c, k_th=kth_c, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                                                 pk_t=pkt_c, pk_i=np.array([4., 4., 4., di]), pk_e=np.array([.005, .005, .005, de4_c]))[2] - I_NOW_DEG,
                             1.0, 12.0, xtol=1e-2))
        t2_c = float(brentq(lambda t2x: run_traj(1, (t0v_c, t1_c, 22.0, t2x, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                                                 a_star=ast_c, k_th=kth_c, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                                                 pk_t=pkt_c, pk_i=np.array([4., 4., 4., di4_c]), pk_e=np.array([.005, .005, .005, de4_c]))[0] - A_NOW_RE,
                            3.0, 4.48, xtol=5e-3))
    rc = run_traj(1, (t0v_c, t1_c, 22.0, t2_c, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                  a_star=ast_c, k_th=kth_c, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                  pk_t=pkt_c, pk_i=np.array([4., 4., 4., di4_c]), pk_e=np.array([.005, .005, .005, de4_c]))
    c2c = ((rc[17] - 46.45)/1.50)**2 + ((rc[18] - 50.24)/0.96)**2 + ((rc[19] - 53.27)/0.41)**2
    ch3_low_tau0_retuned_di4.append({
        't_dep_Myr': t_dep_c, 'tau0_s': round(t0v_c, 2), 't_lmo_Myr': tlv_c,
        'di4_deg': round(di4_c, 2), 'de4': round(de4_c, 4), 't2_Gyr': round(t2_c, 3),
        'a_f_RE': round(float(rc[0]), 2), 'i_f_deg': round(float(rc[2]), 2), 'e_f': round(float(rc[1]), 4),
        'chi2_prec': round(float(c2c), 2),
    })

# ==============================================================================
# EXPERIMENT 2b: GOLDEN 5-OBSERVABLE JOINT-CLOSURE TRAJECTORIES & CHANNEL 4 MAP
# ==============================================================================
print("\n=== [4/6] Experiment 2b: Golden 5-Observable Solutions, Ch. 4 Closure & 4.35 Ga Remelting ===")

a_star_gA = find_astar_self_consistent(LOVE_ARGS, 1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), 1.884,
                                       P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=K2Q_PREC_VIABLE)

# Gold-A1 (Channel 4 Combined LPT + Planetesimal, Escape Hatch B: k2/Q = 4.5e-4, LLR beta = +0.19)
# Iteratively lock (de_pk, i_LPT, t2) so a_f=60.27 RE, i_f=5.145 deg, e_f=0.0549 simultaneously!
t2_gA = T2_CAL
ilpt_gA = 23.0
de_gA = 0.030
for _ in range(3):
    de_gA = float(brentq(
        lambda de: run_traj(1, (0.10, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                            lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([320.0]), pk_i=np.array([1.0]), pk_e=np.array([de]))[1] - E_NOW,
        0.005, 0.12, xtol=1e-4
    ))
    ilpt_gA = float(brentq(
        lambda il: run_traj(1, (0.10, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                            lpt_i=il, lpt_e=0.05, pk_t=np.array([320.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA]))[2] - I_NOW_DEG,
        14.0, 42.0, xtol=1e-3
    ))
    t2_gA = float(brentq(
        lambda t2v: run_traj(1, (0.10, 0.25, TAU_MID_CAL, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                             a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                             lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([320.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA]))[0] - A_NOW_RE,
        3.50, 4.30, xtol=1e-3
    ))
r_gold_A = run_traj(1, (0.10, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                    a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                    lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([320.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA]), dt_tol=0.5)

# --- CHANNEL 4: Combined LPT + Late Planetesimal Kick (5-Observable Joint Closure!) ---
t_pk_c4 = np.linspace(180.0, 680.0, N_GRID)
de_pk_c4 = np.linspace(0.005, 0.105, N_GRID)
ef_c4_map = np.zeros((len(t_pk_c4), len(de_pk_c4)))
if_c4_map = np.zeros((len(t_pk_c4), len(de_pk_c4)))
af_c4_map = np.zeros((len(t_pk_c4), len(de_pk_c4)))
j2_c4_map = np.zeros((len(t_pk_c4), len(de_pk_c4)))
c22_c4_map = np.zeros((len(t_pk_c4), len(de_pk_c4)))
for it, tpk in enumerate(t_pk_c4):
    for ie, dep in enumerate(de_pk_c4):
        r = run_traj(1, (0.10, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                     a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                     lpt_i=ilpt_gA, lpt_e=0.05,
                     pk_t=np.array([float(tpk)]), pk_i=np.array([1.0]), pk_e=np.array([float(dep)]), dt_tol=2.0)
        ef_c4_map[it, ie] = r[1]
        if_c4_map[it, ie] = r[2]
        af_c4_map[it, ie] = r[0]
        j2_c4_map[it, ie] = r[6]
        c22_c4_map[it, ie] = r[7]

c4_ff_ok = (
    (np.abs(j2_c4_map - J2_FF_OBS) <= J2_FF_SIG) &
    (np.abs(c22_c4_map - C22_FF_OBS) <= C22_FF_SIG)
)
c4_joint_ok = (
    (np.abs(ef_c4_map - E_NOW) <= 0.015) &
    (np.abs(if_c4_map - I_NOW_DEG) <= 1.0) &
    (np.abs(af_c4_map - A_NOW_RE) <= 2.0) &
    c4_ff_ok
)
c4_joint_ok_strict_c3 = (
    (np.abs(ef_c4_map - E_NOW) <= 0.005) &
    (if_c4_map >= 4.5) &
    (np.abs(af_c4_map - A_NOW_RE) <= 0.5) &
    c4_ff_ok
)
print(f"  Channel 4 (Combined LPT+Planetesimals, i_LPT={ilpt_gA:.2f}d): {100.0*np.mean(c4_joint_ok):.2f}% of (t_pk, de_pk) box "
      f"passes Ch.4 criterion (|da|<=2 RE, |de|<=0.015, |di|<=1 deg, 1-sigma J2/C22); "
      f"{100.0*np.mean(c4_joint_ok_strict_c3):.2f}% passes tighter Ch.3 criterion (|da|<=0.5 RE, |de|<=0.005, i>=4.5 deg, 1-sigma J2/C22)")

# Gold-A2 (Channel 4 Combined, Escape Hatch A: MODERN k2/Q = 6.0e-4, LLR beta = +0.19, with Farhat+22 higher CST tau=36s)
t2_gA2 = 3.92
ilpt_gA2 = 38.0
de_gA2 = 0.045
for _ in range(3):
    de_gA2 = float(brentq(
        lambda de: run_traj(1, (0.10, 0.55, 36.0, t2_gA2, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=a_star_gA, k_th=1.884, k2Q=6e-4, rheo_mode=1, beta_q=0.19,
                            lpt_i=ilpt_gA2, lpt_e=0.05, pk_t=np.array([620.0]), pk_i=np.array([1.0]), pk_e=np.array([de]))[1] - E_NOW,
        0.005, 0.14, xtol=1e-4
    ))
    ilpt_gA2 = float(brentq(
        lambda il: run_traj(1, (0.10, 0.55, 36.0, t2_gA2, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=a_star_gA, k_th=1.884, k2Q=6e-4, rheo_mode=1, beta_q=0.19,
                            lpt_i=il, lpt_e=0.05, pk_t=np.array([620.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA2]))[2] - I_NOW_DEG,
        20.0, 46.0, xtol=1e-3
    ))
    t2_gA2 = float(brentq(
        lambda t2v: run_traj(1, (0.10, 0.55, 36.0, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                             a_star=a_star_gA, k_th=1.884, k2Q=6e-4, rheo_mode=1, beta_q=0.19,
                             lpt_i=ilpt_gA2, lpt_e=0.05, pk_t=np.array([620.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA2]))[0] - A_NOW_RE,
        3.50, 4.35, xtol=1e-3
    ))
r_gold_A2 = run_traj(1, (0.10, 0.55, 36.0, t2_gA2, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                     a_star=a_star_gA, k_th=1.884, k2Q=6e-4, rheo_mode=1, beta_q=0.19,
                     lpt_i=ilpt_gA2, lpt_e=0.05, pk_t=np.array([620.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA2]), dt_tol=0.5)

# Gold-B (Channel 2 fine-tuned prompt ocean-tide turn-on after LPT, k2/Q = 4.5e-4)
t2_gB = t2_gA
ilpt_gB = 24.5
t_turn_gB = (t_lpt_ref + 8.0) / 1e3
for _ in range(3):
    t_turn_gB = float(brentq(
        lambda t1: run_traj(1, (0.10, t1, TAU_MID_CAL, t2_gB, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                            lpt_i=ilpt_gB, lpt_e=0.10)[1] - E_NOW,
        (t_lpt_ref + 0.5)/1e3, (t_lpt_ref + 25.0)/1e3, xtol=1e-5
    ))
    ilpt_gB = float(brentq(
        lambda il: run_traj(1, (0.10, t_turn_gB, TAU_MID_CAL, t2_gB, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                            lpt_i=il, lpt_e=0.10)[2] - I_NOW_DEG,
        14.0, 42.0, xtol=1e-3
    ))
    t2_gB = float(brentq(
        lambda t2v: run_traj(1, (0.10, t_turn_gB, TAU_MID_CAL, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                             a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                             lpt_i=ilpt_gB, lpt_e=0.10)[0] - A_NOW_RE,
        3.50, 4.30, xtol=1e-3
    ))
r_gold_B = run_traj(1, (0.10, t_turn_gB, TAU_MID_CAL, t2_gB, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                    a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                    lpt_i=ilpt_gB, lpt_e=0.10, dt_tol=0.5)

# Gold-C (Channel 3 Planetesimal-only, fast early tau0=60s -> Precambrian tau_mid=24s after 140 Myr)
a_star_gC = find_astar_self_consistent(LOVE_ARGS, 1, (60.0, 0.14, 24.0, 3.95, 180.0), 2.5,
                                       P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=K2Q_PREC_VIABLE)
t2_gC = 4.05
de4_gC = 0.020
di4_gC = 5.0
for _ in range(3):
    de4_gC = float(brentq(
        lambda de: run_traj(1, (60.0, 0.14, 24.0, t2_gC, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                            a_star=a_star_gC, k_th=2.5, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                            pk_t=np.array([35.0, 70.0, 105.0, 140.0]), pk_i=np.array([4.0, 4.0, 4.0, di4_gC]),
                            pk_e=np.array([0.005, 0.005, 0.005, de]))[1] - E_NOW,
        0.001, 0.08, xtol=1e-4
    ))
    di4_gC = float(brentq(
        lambda di: run_traj(1, (60.0, 0.14, 24.0, t2_gC, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                            a_star=a_star_gC, k_th=2.5, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                            pk_t=np.array([35.0, 70.0, 105.0, 140.0]), pk_i=np.array([4.0, 4.0, 4.0, di]),
                            pk_e=np.array([0.005, 0.005, 0.005, de4_gC]))[2] - I_NOW_DEG,
        1.0, 10.0, xtol=1e-3
    ))
    t2_gC = float(brentq(
        lambda t2v: run_traj(1, (60.0, 0.14, 24.0, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                             a_star=a_star_gC, k_th=2.5, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                             pk_t=np.array([35.0, 70.0, 105.0, 140.0]), pk_i=np.array([4.0, 4.0, 4.0, di4_gC]),
                             pk_e=np.array([0.005, 0.005, 0.005, de4_gC]))[0] - A_NOW_RE,
        3.50, 4.40, xtol=1e-3
    ))
r_gold_C = run_traj(1, (60.0, 0.14, 24.0, t2_gC, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL, i0=0.1,
                    a_star=a_star_gC, k_th=2.5, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                    pk_t=np.array([35.0, 70.0, 105.0, 140.0]), pk_i=np.array([4.0, 4.0, 4.0, di4_gC]),
                    pk_e=np.array([0.005, 0.005, 0.005, de4_gC]), dt_tol=0.5)

for name, r in [("Gold-A1 (Ch4 Comb, k2Q=4.5e-4)", r_gold_A),
                ("Gold-A2 (Ch4 Comb, k2Q=6.0e-4)", r_gold_A2),
                ("Gold-B  (Ch2 Fine-tuned LPT)",   r_gold_B),
                ("Gold-C  (Ch3 Planetesimal)",     r_gold_C)]:
    print(f"  {name:32s}: a={r[0]:5.2f} (3.2Ga:{r[17]:.1f}, 2.46Ga:{r[18]:.1f}, 1.4Ga:{r[19]:.1f}), "
          f"i={r[2]:4.2f}d, e={r[1]:.4f}, J2={r[6]:.2e}, C22={r[7]:.2e}, LOD={r[5]:.1f}h, IE={r[4]:.1f}d, E_LPT={r[20]:.2e}J")

# --- CHANNEL 4 EXTENDED MULTI-REGIME SCAN ACROSS (tau_0, t_LMO, e_LPT, t_turn) ---
print("\n=== [4b/6] Channel 4 Multi-Regime Scan Across (tau_0, t_LMO, e_LPT, t_turn) ===")
kth_100 = k_th_for_t_lmo(100.0)

# 4b.1 Regime II (t_turn < t_LPT): exact no-kick e_LPT thresholds for Escape Hatch B and Escape Hatch A
ch4_regime2_thresholds = {}
for lbl_r2, k2q_r2, tm_r2, tt_r2, t2_r2, il_r2 in [
    ('escape_hatch_B', K2Q_PREC_VIABLE, TAU_MID_CAL, 0.25, t2_gA, ilpt_gA),
    ('escape_hatch_A', 6.0e-4, 36.0, 0.55, t2_gA2, ilpt_gA2),
]:
    ast_r2 = find_astar_self_consistent(LOVE_ARGS, 1, (0.03, tt_r2, tm_r2, t2_r2, 180.0), kth_100,
                                        P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=k2q_r2)
    f_nokick_e = lambda el: run_traj(1, (0.03, tt_r2, tm_r2, t2_r2, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                     a_star=ast_r2, k_th=kth_100, k2Q=k2q_r2, rheo_mode=1, beta_q=0.19,
                                     lpt_i=il_r2, lpt_e=el, dt_tol=2.0)[1]
    e_amp_001 = f_nokick_e(0.001) / 0.001
    ch4_regime2_thresholds[lbl_r2] = {
        'linear_e_gain_Ge': round(float(e_amp_001), 2),
        'e_LPT_for_ef_0p040': round(float(brentq(lambda el: f_nokick_e(el) - 0.040, 1e-4, 0.06, xtol=1e-4)), 4),
        'e_LPT_for_ef_0p0549': round(float(brentq(lambda el: f_nokick_e(el) - E_NOW, 1e-4, 0.06, xtol=1e-4)), 4),
        'e_LPT_for_ef_0p070': round(float(brentq(lambda el: f_nokick_e(el) - 0.070, 1e-4, 0.06, xtol=1e-4)), 4),
    }

# 4b.2 Regime I (t_turn > t_LPT): exact damping delay dt_damp(e_LPT) for Escape Hatch B and Escape Hatch A
ch4_regime1_damping = {}
for lbl_r1, k2q_r1, tm_r1, t2_r1, il_r1 in [
    ('escape_hatch_B', K2Q_PREC_VIABLE, TAU_MID_CAL, t2_gA, ilpt_gA),
    ('escape_hatch_A', 6.0e-4, 36.0, t2_gA2, ilpt_gA2),
]:
    rows_r1 = []
    for el in [0.02, 0.05, 0.10, 0.15, 0.30]:
        f_dt = lambda dt: run_traj(1, (0.10, (t_lpt_ref + dt)/1e3, tm_r1, t2_r1, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                   a_star=a_star_gA, k_th=1.884, k2Q=k2q_r1, rheo_mode=1, beta_q=0.19,
                                   lpt_i=il_r1, lpt_e=el, dt_tol=2.0)[1]
        dt_070 = 0.0 if f_dt(0.0) <= 0.070 else float(brentq(lambda dt: f_dt(dt) - 0.070, 0.0, 40.0, xtol=0.05))
        dt_010 = 0.0 if f_dt(0.0) <= 0.010 else float(brentq(lambda dt: f_dt(dt) - 0.010, 0.0, 40.0, xtol=0.05))
        rows_r1.append({'e_LPT': el, 'dt_damp_ef0p070_Myr': round(dt_070, 2), 'dt_damp_ef0p010_Myr': round(dt_010, 2)})
    ch4_regime1_damping[lbl_r1] = rows_r1

# 4b.3 Fine transition check at fixed t_turn=250 Myr (tau_0 in [0.064..0.070], e_LPT=0.05) & vs e_LPT at tau_0=0.03s (231-pt grid)
tpk_21 = np.linspace(180.0, 680.0, 21)
dep_11 = np.linspace(0.005, 0.105, 11)
ch4_fixed250_tau0_edge = []
for tau0_e in [0.030, 0.050, 0.065, 0.066, 0.067, 0.068, 0.069, 0.070]:
    ast_e = find_astar_self_consistent(LOVE_ARGS, 1, (tau0_e, 0.25, TAU_MID_CAL, t2_gA, 180.0), kth_100,
                                       P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=K2Q_PREC_VIABLE)
    r0_e = run_traj(1, (tau0_e, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                    a_star=ast_e, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                    lpt_i=ilpt_gA, lpt_e=0.05, dt_tol=2.0)
    n_ok = 0
    if r0_e[1] <= 0.072 and r0_e[22] < 0.5:
        for tpk in tpk_21:
            for dep in dep_11:
                r = run_traj(1, (tau0_e, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                             a_star=ast_e, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                             lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([tpk]), pk_i=np.array([1.0]), pk_e=np.array([dep]), dt_tol=2.0)
                if (abs(r[1]-E_NOW)<=0.015 and abs(r[2]-I_NOW_DEG)<=1.0 and abs(r[0]-A_NOW_RE)<=2.0 and
                    abs(r[6]-J2_FF_OBS)<=J2_FF_SIG and abs(r[7]-C22_FF_OBS)<=C22_FF_SIG):
                    n_ok += 1
    ch4_fixed250_tau0_edge.append({
        'tau0_s': tau0_e, 't_lpt_Myr': round(float(r0_e[13]), 1), 'dt_turn_Myr': round(float(250.0 - r0_e[13]), 1),
        'nokick_ef': round(float(r0_e[1]), 4), 'pass_231_pct': round(100.0 * n_ok / 231.0, 2),
    })

ast_03_100 = find_astar_self_consistent(LOVE_ARGS, 1, (0.03, 0.25, TAU_MID_CAL, t2_gA, 180.0), kth_100,
                                        P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=K2Q_PREC_VIABLE)
ch4_regime2_elpt_sweep = []
for el_s in [0.001, 0.005, 0.008, 0.010, 0.012, 0.015, 0.020, 0.050]:
    r0_s = run_traj(1, (0.03, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                    a_star=ast_03_100, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                    lpt_i=ilpt_gA, lpt_e=el_s, dt_tol=2.0)
    n_tot = n_post = 0
    if r0_s[1] <= 0.075 and r0_s[22] < 0.5:
        for tpk in tpk_21:
            for dep in dep_11:
                r = run_traj(1, (0.03, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                             a_star=ast_03_100, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                             lpt_i=ilpt_gA, lpt_e=el_s, pk_t=np.array([tpk]), pk_i=np.array([1.0]), pk_e=np.array([dep]), dt_tol=2.0)
                if (abs(r[1]-E_NOW)<=0.015 and abs(r[2]-I_NOW_DEG)<=1.0 and abs(r[0]-A_NOW_RE)<=2.0 and
                    abs(r[6]-J2_FF_OBS)<=J2_FF_SIG and abs(r[7]-C22_FF_OBS)<=C22_FF_SIG):
                    n_tot += 1
                    if tpk >= 250.0:
                        n_post += 1
    ch4_regime2_elpt_sweep.append({
        'e_LPT': el_s, 'nokick_ef': round(float(r0_s[1]), 4),
        'pass_231_total_pct': round(100.0 * n_tot / 231.0, 2),
        'pass_231_post_turn_pct': round(100.0 * n_post / 231.0, 2),
    })

# 4b.4 Full 2D (tau_0, t_LMO) Channel 4 scans (13x7 grid, 11x15=165-pt kick box, full 5-obs check!)
tau0_c4_scan = np.array([0.015, 0.02, 0.03, 0.05, 0.065, 0.07, 0.08, 0.10, 0.14, 0.20, 0.35, 0.60, 1.00])
tlmo_c4_scan = np.array([10.0, 25.0, 50.0, 100.0, 150.0, 200.0, 250.0])

def eval_ch4_cell(tau0, t_lmo, e_lpt, t_turn_mode, ilpt=ilpt_gA, k2Q=K2Q_PREC_VIABLE,
                  tau_mid=TAU_MID_CAL, t2_init=t2_gA, retune_t2=False, shift_kick_box=False, n_tpk=11, n_de=15,
                  return_detail=False):
    kth = k_th_for_t_lmo(t_lmo)
    t_lpt_p = I_can_165 / tau0
    if t_turn_mode == 'fixed250':
        t_turn_G = 0.25
    elif t_turn_mode == 'fixed550':
        t_turn_G = 0.55
    elif t_turn_mode == 'delayed20':
        t_turn_G = max(0.25, (t_lpt_p + 20.0) / 1e3)
    else:
        t_turn_G = float(t_turn_mode)
    ast = find_astar_self_consistent(LOVE_ARGS, 1, (tau0, t_turn_G, tau_mid, t2_init, 180.0), kth,
                                     P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=k2Q)
    if not np.isfinite(ast):
        return (0.0, np.nan, 0.0, 0.0, np.nan) if return_detail else (0.0, np.nan)
    t2_use = t2_init
    if retune_t2:
        tpk_nom = t_turn_G * 1e3 + 70.0
        def fa(t2v):
            return run_traj(1, (tau0, t_turn_G, tau_mid, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=ast, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19, lpt_i=ilpt, lpt_e=e_lpt,
                            pk_t=np.array([tpk_nom]), pk_i=np.array([1.0]), pk_e=np.array([0.031]), dt_tol=2.0)[0] - A_NOW_RE
        if fa(2.8) * fa(4.48) <= 0.0:
            t2_use = float(brentq(fa, 2.8, 4.48, xtol=0.01))
    r0 = run_traj(1, (tau0, t_turn_G, tau_mid, t2_use, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                  a_star=ast, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19, lpt_i=ilpt, lpt_e=e_lpt, dt_tol=2.0)
    chi2_p = ((r0[17] - 46.45)/1.50)**2 + ((r0[18] - 50.24)/0.96)**2 + ((r0[19] - 53.27)/0.41)**2
    nokick_ef = round(float(r0[1]), 4)
    if r0[2] < 2.5 or r0[1] > 0.072 or r0[22] > 0.5:
        return (0.0, float(chi2_p), 0.0, 0.0, nokick_ef) if return_detail else (0.0, float(chi2_p))
    t_lo = max(180.0, t_turn_G * 1e3 - 70.0) if shift_kick_box else 180.0
    tpk_arr = np.linspace(t_lo, t_lo + 500.0, n_tpk)
    dep_arr = np.linspace(0.005, 0.105, n_de)
    n_pass = n_pass_post = n_pass_strict = 0
    for tpk in tpk_arr:
        for dep in dep_arr:
            r = run_traj(1, (tau0, t_turn_G, tau_mid, t2_use, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                         a_star=ast, k_th=kth, k2Q=k2Q, rheo_mode=1, beta_q=0.19, lpt_i=ilpt, lpt_e=e_lpt,
                         pk_t=np.array([float(tpk)]), pk_i=np.array([1.0]), pk_e=np.array([float(dep)]), dt_tol=2.0)
            ff_ok = (abs(r[6]-J2_FF_OBS)<=J2_FF_SIG and abs(r[7]-C22_FF_OBS)<=C22_FF_SIG)
            if abs(r[1]-E_NOW)<=0.015 and abs(r[2]-I_NOW_DEG)<=1.0 and abs(r[0]-A_NOW_RE)<=2.0 and ff_ok:
                n_pass += 1
                if tpk >= t_turn_G * 1e3:
                    n_pass_post += 1
            if abs(r[1]-E_NOW)<=0.005 and r[2]>=4.5 and abs(r[0]-A_NOW_RE)<=0.5 and ff_ok:
                n_pass_strict += 1
    tot = n_tpk * n_de
    f4 = round(100.0 * n_pass / tot, 2)
    if return_detail:
        return f4, float(chi2_p), round(100.0 * n_pass_post / tot, 2), round(100.0 * n_pass_strict / tot, 2), nokick_ef
    return f4, float(chi2_p)

ch4_scan_4A = np.zeros((len(tau0_c4_scan), len(tlmo_c4_scan)))
ch4_scan_4B = np.zeros((len(tau0_c4_scan), len(tlmo_c4_scan)))
ch4_scan_4C = np.zeros((len(tau0_c4_scan), len(tlmo_c4_scan)))
for it, t0v in enumerate(tau0_c4_scan):
    for il, tlv in enumerate(tlmo_c4_scan):
        ch4_scan_4A[it, il], _ = eval_ch4_cell(float(t0v), float(tlv), 0.05, 'fixed250', retune_t2=False, shift_kick_box=False)
        ch4_scan_4B[it, il], _ = eval_ch4_cell(float(t0v), float(tlv), 0.005, 'fixed250', retune_t2=False, shift_kick_box=False)
        ch4_scan_4C[it, il], _ = eval_ch4_cell(float(t0v), float(tlv), 0.05, 'delayed20', retune_t2=True, shift_kick_box=True)

# Precambrian chi2 vs tau_0 under delayed turn-on (t_LMO = 100 Myr, e_LPT = 0.05 and 0.15)
ch4_delayed_prec_vs_tau0 = []
for t0v in [0.015, 0.020, 0.025, 0.030, 0.040, 0.050, 0.065, 0.080, 0.100, 0.140]:
    t_lpt_p = I_can_165 / t0v
    t_turn_G = max(0.25, (t_lpt_p + 20.0) / 1e3)
    tpk_nom = t_turn_G * 1e3 + 70.0
    ast_d = find_astar_self_consistent(LOVE_ARGS, 1, (t0v, t_turn_G, TAU_MID_CAL, 3.95, 180.0), kth_100,
                                       P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=K2Q_PREC_VIABLE)
    def fa30(t2v):
        return run_traj(1, (t0v, t_turn_G, TAU_MID_CAL, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                        a_star=ast_d, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                        lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([tpk_nom]), pk_i=np.array([1.0]), pk_e=np.array([0.032]), dt_tol=2.0)[0] - A_NOW_RE
    t2_30 = float(brentq(fa30, 2.5, 4.45, xtol=0.01))
    r30 = run_traj(1, (t0v, t_turn_G, TAU_MID_CAL, t2_30, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                   a_star=ast_d, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                   lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([tpk_nom]), pk_i=np.array([1.0]), pk_e=np.array([0.032]), dt_tol=2.0)
    c2_30 = ((r30[17] - 46.45)/1.50)**2 + ((r30[18] - 50.24)/0.96)**2 + ((r30[19] - 53.27)/0.41)**2
    # Also check optimized tau_mid in [30.5, 36.0, 45.0]
    best_opt = (c2_30, TAU_MID_CAL, t2_30, float(r30[17]))
    for tm_try in [33.0, 36.0, 45.0]:
        def fat(t2v):
            return run_traj(1, (t0v, t_turn_G, tm_try, t2v, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                            a_star=ast_d, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                            lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([tpk_nom]), pk_i=np.array([1.0]), pk_e=np.array([0.032]), dt_tol=2.0)[0] - A_NOW_RE
        if fat(2.5) * fat(4.45) <= 0.0:
            t2t = float(brentq(fat, 2.5, 4.45, xtol=0.01))
            rt = run_traj(1, (t0v, t_turn_G, tm_try, t2t, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                          a_star=ast_d, k_th=kth_100, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                          lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([tpk_nom]), pk_i=np.array([1.0]), pk_e=np.array([0.032]), dt_tol=2.0)
            c2t = ((rt[17] - 46.45)/1.50)**2 + ((rt[18] - 50.24)/0.96)**2 + ((rt[19] - 53.27)/0.41)**2
            if c2t < best_opt[0]:
                best_opt = (c2t, tm_try, t2t, float(rt[17]))
    f_e15, _ = eval_ch4_cell(t0v, 100.0, 0.15, 'delayed20', retune_t2=True, shift_kick_box=True, n_tpk=11, n_de=21)
    ch4_delayed_prec_vs_tau0.append({
        'tau0_s': t0v, 't_lpt_Myr': round(float(t_lpt_p), 1), 't_turn_Myr': round(float(t_turn_G*1e3), 1),
        'a_3p2Ga_tm30p5': round(float(r30[17]), 2), 'chi2_prec_tm30p5': round(float(c2_30), 2),
        'best_tm_s': best_opt[1], 'chi2_prec_best_tm': round(float(best_opt[0]), 2),
        'pass_231_e015_pct': f_e15,
    })

# Escape Hatch A (k2/Q = 6e-4, tau_mid = 36s, t_turn = 550 Myr, t_LMO = 100 Myr) across tau_0 & e_LPT (tuned i_LPT)
ch4_escape_hatch_A_scan = []
for t0v in [0.02, 0.03, 0.05, 0.08, 0.10, 0.14]:
    ast_a = find_astar_self_consistent(LOVE_ARGS, 1, (t0v, 0.55, 36.0, t2_gA2, 180.0), kth_100,
                                       P_E0_hr=P_E0_CAL, I_E0_deg=I_E0_CAL, k2Q_sol=6.0e-4)
    for el_a in [0.005, 0.02, 0.05]:
        il_a = float(brentq(lambda il: run_traj(1, (t0v, 0.55, 36.0, t2_gA2, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                                                a_star=ast_a, k_th=kth_100, k2Q=6.0e-4, rheo_mode=1, beta_q=0.19,
                                                lpt_i=il, lpt_e=el_a, pk_t=np.array([620.0]), pk_i=np.array([1.0]), pk_e=np.array([0.025]), dt_tol=2.5)[2] - I_NOW_DEG,
                            15.0, 42.0, xtol=0.1))
        frac_a, c2_a, frac_post_a, frac_str_a, nokick_ef_a = eval_ch4_cell(
            t0v, 100.0, el_a, 'fixed550', ilpt=il_a, k2Q=6.0e-4, tau_mid=36.0, t2_init=t2_gA2,
            retune_t2=False, shift_kick_box=True, n_tpk=11, n_de=21, return_detail=True
        )
        ch4_escape_hatch_A_scan.append({
            'tau0_s': t0v, 'e_LPT': el_a, 'i_LPT_deg': round(il_a, 1),
            'nokick_ef': nokick_ef_a,
            'pass_231_pct': frac_a, 'pass_231_post_turn_pct': frac_post_a,
            'pass_231_strict_ch3_tol_pct': frac_str_a, 'chi2_prec': round(c2_a, 2),
        })

print(f"  Ch.4 Regime II thresholds: {ch4_regime2_thresholds}")
print(f"  Ch.4 Scan 4A (fixed 250 Myr, e=0.05): live cells={int(np.sum(ch4_scan_4A > 0))}/{ch4_scan_4A.size}, max={ch4_scan_4A.max():.1f}%")
print(f"  Ch.4 Scan 4B (fixed 250 Myr, e=0.005): live cells={int(np.sum(ch4_scan_4B > 0))}/{ch4_scan_4B.size}, max={ch4_scan_4B.max():.1f}%")
print(f"  Ch.4 Scan 4C (delayed turn-on, e=0.05): live cells={int(np.sum(ch4_scan_4C > 0))}/{ch4_scan_4C.size}, max={ch4_scan_4C.max():.1f}%")

# Theorem 5: 4.35 Ga Tidal Remelting vs Fossil-Figure Preservation (Nimmo+2024; Zhao+2025/2026)
d_lt_grid = np.linspace(0.5, 65.0, 130)
k2_1km = float(LOVE_ARGS[2][np.argmin(np.abs(d_lt_grid - 1.0))])
k2_39km = float(LOVE_ARGS[2][np.argmin(np.abs(d_lt_grid - 39.0))])
dk2_max = k2_1km - k2_39km
remelt_a_max = []
for e_st in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]:
    fac_e = 1.0/3.0 + 0.5*(1.0 - e_st**2)**(-1.5)
    a_nom = float(((dk2_max * fac_e * (M_E/M_M)) / J2_FF_OBS)**(1.0/3.0) * (R_M/R_E))
    a_1sig = float(((dk2_max * fac_e * (M_E/M_M)) / (J2_FF_OBS - J2_FF_SIG))**(1.0/3.0) * (R_M/R_E))
    fac_c22 = (576.0 - 1440.0*e_st**2 + 468.0*e_st**4 - 70.0*e_st**6 - 5.0*e_st**8) / 2304.0
    ratio_j2_c22 = float(fac_e / fac_c22) if fac_c22 > 0 else float('inf')
    # Also check exact a_max matching C22_FF_OBS - 1*sigma (since C22 shrinks with e*!)
    a_c22_1s = float(((dk2_max * fac_c22 * (M_E/M_M)) / (C22_FF_OBS - C22_FF_SIG))**(1.0/3.0) * (R_M/R_E)) if fac_c22 > 0 else 0.0
    remelt_a_max.append({
        'e_star': float(e_st), 'a_max_J2_nom_RE': round(a_nom, 2), 'a_max_J2_1sig_RE': round(a_1sig, 2),
        'a_max_C22_1sig_RE': round(a_c22_1s, 2), 'a_max_joint_1sig_RE': round(min(a_1sig, a_c22_1s), 2),
        'J2_over_C22': round(ratio_j2_c22, 2), 'C22_compat_2sig': bool(abs(ratio_j2_c22 - 3.56) <= 1.14),
    })
print("  Theorem 5 (4.35 Ga complete remelting refreeze ceiling a*_max vs e*):")
for x in remelt_a_max:
    print(f"    e*={x['e_star']:.1f}: a_max(J2 1s)={x['a_max_J2_1sig_RE']:5.2f} RE, a_max(C22 1s)={x['a_max_C22_1sig_RE']:5.2f} RE -> joint a_max={x['a_max_joint_1sig_RE']:5.2f} RE, J2/C22={x['J2_over_C22']:.2f}")

remelt_energy_grid = []
for t_lmo_v in [104.0, 150.0, 180.0]:
    for e_lpt_v in [0.05, 0.15, 0.30, 0.45]:
        r = run_traj(1, (0.10, 0.25, TAU_MID_CAL, T2_CAL, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                     a_star=a_star_gA, k_th=k_th_for_t_lmo(t_lmo_v), k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                     lpt_i=28.0, lpt_e=e_lpt_v)
        remelt_energy_grid.append({
            't_lmo_cond_Myr': float(t_lmo_v), 'e_lpt': float(e_lpt_v),
            't_lmo_actual_Myr': round(float(r[11]), 1), 't_lpt_Myr': round(float(r[13]), 1),
            'E_post_lpt_J': float(r[20]), 'd_ff_km': round(float(r[10]), 1),
            'min_d_post_ff_km': round(float(r[25]), 1), 'i_f_deg': round(float(r[2]), 2),
        })

summary['channels'] = {
    'baseline_k2Q_prec_viable': K2Q_PREC_VIABLE,
    'ch1_early_twomoon': {
        'max_t_lmo_Myr_i12': c1_max_tlmo_i12, 'max_k2Q_i12': c1_max_k2Q_i12,
        'max_t_lmo_Myr_liu': c1_max_tlmo_liu, 'max_k2Q_liu': c1_max_k2Q_liu,
        'max_cD_eff_at_104Myr': c1_max_cD_104Myr, 'max_ef_liu': float(np.max(ef_c1_liu)),
    },
    'ch2_lpt_only': {
        'tau0_max_table': [
            {
                't_LMO_Myr': round(float(tlmo_c2[idx]), 1),
                'canon_num_s': round(float(bnd_c2_can[idx]), 4) if np.isfinite(bnd_c2_can[idx]) else None,
                'canon_an_s': round(float(an_c2_can[idx]), 4),
                'hi20_num_s': round(float(bnd_c2_hi20[idx]), 4) if np.isfinite(bnd_c2_hi20[idx]) else None,
                'hi20_an_s': round(float(an_c2_hi20[idx]), 4),
                'hi22_num_s': round(float(bnd_c2_hi22[idx]), 4) if np.isfinite(bnd_c2_hi22[idx]) else None,
                'hi22_an_s': round(float(an_c2_hi22[idx]), 4),
            }
            for idx in [2, 6, 12, 18, 25, 32]
        ],
        'eccentricity_fine_tuning': ft_widths,
        't_lpt_ref_Myr': t_lpt_ref,
    },
    'ch3_planetesimal_only': {
        **{str(k): {kk: vv for kk, vv in v.items() if not isinstance(vv, np.ndarray)}
           for k, v in c3_results.items()},
        'low_tau0_retuned_di4_checks': ch3_low_tau0_retuned_di4,
    },
    'ch4_combined': {
        'pass_criterion': {
            'a_f_RE': '60.27 +/- 2.0',
            'e_f': '0.0549 +/- 0.015',
            'i_f_deg': '5.145 +/- 1.0',
            'J2_FF': '1.32 +/- 0.17e-4 (1-sigma)',
            'C22_FF': '3.71 +/- 0.35e-5 (1-sigma)',
        },
        'joint_closure_fraction_pct': round(100.0 * float(np.mean(c4_joint_ok)), 2),
        'joint_closure_fraction_strict_ch3_tol_pct': round(100.0 * float(np.mean(c4_joint_ok_strict_c3)), 2),
        'baseline_passing_ranges': {
            'a_f_RE': [round(float(af_c4_map[c4_joint_ok].min()), 2), round(float(af_c4_map[c4_joint_ok].max()), 2)],
            'e_f': [round(float(ef_c4_map[c4_joint_ok].min()), 4), round(float(ef_c4_map[c4_joint_ok].max()), 4)],
            'i_f_deg': [round(float(if_c4_map[c4_joint_ok].min()), 2), round(float(if_c4_map[c4_joint_ok].max()), 2)],
            'all_cells_ff_1sigma': bool(np.all(c4_ff_ok)),
        },
        'strict_ch3_tol_criterion': {
            'a_f_RE': '60.27 +/- 0.5',
            'e_f': '0.0549 +/- 0.005',
            'i_f_deg': '>= 4.5',
            'J2_FF': '1.32 +/- 0.17e-4 (1-sigma)',
            'C22_FF': '3.71 +/- 0.35e-5 (1-sigma)',
        },
        'closure_fraction_summary_pct': {
            'baseline_33x33_pct': round(100.0 * float(np.mean(c4_joint_ok)), 2),
            'baseline_33x33_strict_ch3_tol_pct': round(100.0 * float(np.mean(c4_joint_ok_strict_c3)), 2),
            'scans_4A_4B_4C_2D_live_range_pct': [
                round(float(min(ch4_scan_4A[ch4_scan_4A > 0].min(), ch4_scan_4B[ch4_scan_4B > 0].min(), ch4_scan_4C[ch4_scan_4C > 0].min())), 2),
                round(float(max(ch4_scan_4A.max(), ch4_scan_4B.max(), ch4_scan_4C.max())), 2),
            ],
            'fixed250_tau0_edge_live_range_pct': [
                round(float(min(x['pass_231_pct'] for x in ch4_fixed250_tau0_edge if x['pass_231_pct'] > 0)), 2),
                round(float(max(x['pass_231_pct'] for x in ch4_fixed250_tau0_edge)), 2),
            ],
            'regime2_elpt_sweep_total_live_range_pct': [
                round(float(min(x['pass_231_total_pct'] for x in ch4_regime2_elpt_sweep if x['pass_231_total_pct'] > 0)), 2),
                round(float(max(x['pass_231_total_pct'] for x in ch4_regime2_elpt_sweep)), 2),
            ],
            'regime2_elpt_sweep_post_turn_live_range_pct': [
                round(float(min(x['pass_231_post_turn_pct'] for x in ch4_regime2_elpt_sweep if x['pass_231_post_turn_pct'] > 0)), 2),
                round(float(max(x['pass_231_post_turn_pct'] for x in ch4_regime2_elpt_sweep)), 2),
            ],
            'delayed_e015_live_range_pct': [
                round(float(min(x['pass_231_e015_pct'] for x in ch4_delayed_prec_vs_tau0 if x['pass_231_e015_pct'] > 0)), 2),
                round(float(max(x['pass_231_e015_pct'] for x in ch4_delayed_prec_vs_tau0)), 2),
            ],
            'escape_hatch_A_regime1_live_range_pct': [
                round(float(min(x['pass_231_pct'] for x in ch4_escape_hatch_A_scan if x['tau0_s'] >= 0.05 and x['pass_231_pct'] > 0)), 2),
                round(float(max(x['pass_231_pct'] for x in ch4_escape_hatch_A_scan if x['tau0_s'] >= 0.05)), 2),
            ],
            'escape_hatch_A_regime2_live_range_pct': [
                round(float(min(x['pass_231_pct'] for x in ch4_escape_hatch_A_scan if x['tau0_s'] < 0.05 and x['pass_231_pct'] > 0)), 2),
                round(float(max(x['pass_231_pct'] for x in ch4_escape_hatch_A_scan if x['tau0_s'] < 0.05)), 2),
            ],
            'all_passing_scans_overall_range_pct': [
                round(float(min(
                    [float(x) for x in ch4_scan_4A[ch4_scan_4A > 0]] +
                    [float(x) for x in ch4_scan_4B[ch4_scan_4B > 0]] +
                    [float(x) for x in ch4_scan_4C[ch4_scan_4C > 0]] +
                    [x['pass_231_pct'] for x in ch4_fixed250_tau0_edge if x['pass_231_pct'] > 0] +
                    [x['pass_231_total_pct'] for x in ch4_regime2_elpt_sweep if x['pass_231_total_pct'] > 0] +
                    [x['pass_231_e015_pct'] for x in ch4_delayed_prec_vs_tau0 if x['pass_231_e015_pct'] > 0] +
                    [x['pass_231_pct'] for x in ch4_escape_hatch_A_scan if x['pass_231_pct'] > 0]
                )), 2),
                round(float(max(
                    [float(x) for x in ch4_scan_4A[ch4_scan_4A > 0]] +
                    [float(x) for x in ch4_scan_4B[ch4_scan_4B > 0]] +
                    [float(x) for x in ch4_scan_4C[ch4_scan_4C > 0]] +
                    [x['pass_231_pct'] for x in ch4_fixed250_tau0_edge if x['pass_231_pct'] > 0] +
                    [x['pass_231_total_pct'] for x in ch4_regime2_elpt_sweep if x['pass_231_total_pct'] > 0] +
                    [x['pass_231_e015_pct'] for x in ch4_delayed_prec_vs_tau0 if x['pass_231_e015_pct'] > 0] +
                    [x['pass_231_pct'] for x in ch4_escape_hatch_A_scan if x['pass_231_pct'] > 0]
                )), 2),
            ],
        },
        'baseline_params': {'tau0_s': 0.10, 't_lmo_Myr': 104.2, 'e_LPT': 0.05, 't_turn_Myr': 250.0, 'k2Q': K2Q_PREC_VIABLE, 'i_LPT_deg': round(ilpt_gA, 2)},
        'regime2_pre_LPT_turnon_thresholds': ch4_regime2_thresholds,
        'regime1_post_LPT_damping_buffers': ch4_regime1_damping,
        'fixed250_tau0_transition_231pt': ch4_fixed250_tau0_edge,
        'regime2_elpt_sweep_tau0_0p03_231pt': ch4_regime2_elpt_sweep,
        'scan_axes': {'tau0_s': [float(x) for x in tau0_c4_scan], 't_lmo_Myr': [float(x) for x in tlmo_c4_scan]},
        'scan_4A_fixed250_e005_pct': [[float(x) for x in row] for row in ch4_scan_4A],
        'scan_4B_fixed250_e0005_pct': [[float(x) for x in row] for row in ch4_scan_4B],
        'scan_4C_delayed_e005_pct': [[float(x) for x in row] for row in ch4_scan_4C],
        'delayed_precambrian_vs_tau0': ch4_delayed_prec_vs_tau0,
        'escape_hatch_A_scan_t_lmo_100Myr': ch4_escape_hatch_A_scan,
        'gold_A1': {'a_star': a_star_gA, 'lpt_i_deg': ilpt_gA, 't_pk_Myr': 320.0, 'de_pk': de_gA, 't2_Gyr': t2_gA, 'out': [float(x) for x in r_gold_A]},
        'gold_A2': {'a_star': a_star_gA, 'lpt_i_deg': ilpt_gA2, 't_pk_Myr': 620.0, 'de_pk': de_gA2, 't2_Gyr': t2_gA2, 'out': [float(x) for x in r_gold_A2]},
        'gold_B': {'a_star': a_star_gA, 'lpt_i_deg': ilpt_gB, 't_turn_Myr': t_turn_gB*1e3, 'dt_after_lpt_Myr': float(t_turn_gB*1e3 - r_gold_B[13]), 't2_Gyr': t2_gB, 'out': [float(x) for x in r_gold_B]},
        'gold_C': {'a_star': a_star_gC, 'di4_deg': di4_gC, 'de4': de4_gC, 't2_Gyr': t2_gC, 'out': [float(x) for x in r_gold_C]},
    },
    'theorem5_remelting': {
        'dk2_max': dk2_max,
        'refreeze_a_max_vs_e': remelt_a_max,
        'energy_table': remelt_energy_grid,
    },
}

# ==============================================================================
# EXPERIMENT 3: STRICT CONVERGENCE & PHYSICAL SENSITIVITY AUDIT
# ==============================================================================
print("\n=== [5/6] Experiment 3: Strict Convergence & Sensitivity Audit ===")
conv = {}

# 3a. Propagator-matrix radial steps refinement (n_steps = 8, 16, 32, 64)
lays_chk = [
    {'r_in': 0.0,     'r_out': 380e3,   'rho': 7094.0, 'mu': 0.0},
    {'r_in': 380e3,   'r_out': 1682e3,  'rho': 3360.0, 'mu': 70e9},
    {'r_in': 1682e3,  'r_out': 1692e3,  'rho': 3000.0, 'mu': 0.0},
    {'r_in': 1692e3,  'r_out': 1737e3,  'rho': 2740.0, 'mu': 30e9},
]
prop_conv = []
for ns in [8, 16, 32, 64]:
    rT = solve_love_numbers(lays_chk, ell=2, forcing='tidal', ocean_idx=2, n_steps=ns)
    rP = solve_love_numbers(lays_chk, ell=2, forcing='ocean_press', ocean_idx=2, n_steps=ns)
    prop_conv.append({
        'n_steps': ns, 'k2_T': float(rT['k'].real), 'h2_T': float(rT['h'].real),
        'beta2': float(1.0 / rP['dh'].real), 'ups2': float(rT['dh'].real / rP['dh'].real),
    })
conv['propagator_matrix'] = prop_conv

# 3b. ODE timestep tolerance refinement on Gold-A1 (dt_tol = 2.0, 1.0, 0.5, 0.25)
ode_conv = []
for dtf in [2.0, 1.0, 0.5, 0.25]:
    r = run_traj(1, (0.10, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                 a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, rheo_mode=1, beta_q=0.19,
                 lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([320.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA]),
                 dt_tol=dtf)
    ode_conv.append({
        'dt_tol_fac': dtf, 'n_steps': int(r[21]),
        'a_f_RE': float(r[0]), 'i_f_deg': float(r[2]), 'e_f': float(r[1]),
        'J2_f': float(r[6]), 'C22_f': float(r[7]),
        't_lmo_Myr': float(r[11]), 't_lpt_Myr': float(r[13]), 't_cst_Myr': float(r[15]),
    })
conv['ode_timestep'] = ode_conv

# 3c. Parameter-grid refinement ONE FULL LEVEL BEYOND reported 33x33: 17x17 vs 33x33 vs 65x65 on Channel 2!
grid_conv = []
for ng in [17, 33, 65]:
    t_g = np.geomspace(0.01, 15.0, ng)
    l_g = np.linspace(10.0, 250.0, ng)
    if_g = compute_channel2_grid(t_g, l_g, a_lpt_ov=-1.0, P_E0=P_E0_CAL, lpt_i=32.0, k2Q=K2Q_PREC_VIABLE, dt_tol=2.0)
    b_g = extract_c2_upper_bound(t_g, l_g, if_g)
    grid_conv.append({
        'grid_size': f"{ng}x{ng}",
        'viable_frac': round(float(np.mean(if_g >= 4.5)), 5),
        'tau0_max_at_50Myr': round(float(np.interp(50.0, l_g, b_g)), 4),
        'tau0_max_at_100Myr': round(float(np.interp(100.0, l_g, b_g)), 4),
        'tau0_max_at_150Myr': round(float(np.interp(150.0, l_g, b_g)), 4),
        'tau0_max_at_200Myr': round(float(np.interp(200.0, l_g, b_g)), 4),
    })
conv['grid_refinement_ch2'] = grid_conv

# 3c2. Grid convergence for new Channel 3 retuned 5-observable scan (17x17 vs 33x33 at t_dep=140 Myr)
t_g17 = np.geomspace(5.0, 250.0, 17)
l_g17 = np.linspace(10.0, 250.0, 17)
_, _, _, _, _, p5_17, p5p_17, _, _ = compute_channel3_retuned_grid(t_g17, l_g17, t_dep_Myr=140.0)
ok17 = np.where(np.any(p5_17, axis=1))[0]
conv['grid_refinement_ch3_retuned_140Myr'] = [
    {
        'grid_size': '17x17',
        'viable_5obs_pct': round(100.0 * float(np.mean(p5_17)), 2),
        'viable_5obs_prec_pct': round(100.0 * float(np.mean(p5p_17)), 2),
        'tau0_min_s': round(float(t_g17[ok17[0]]), 1) if len(ok17) > 0 else None,
        't_lmo_max_Myr': round(float(np.max(l_g17[np.any(p5_17, axis=0)])), 1) if np.any(p5_17) else None,
    },
    {
        'grid_size': '33x33',
        'viable_5obs_pct': c3_results[140]['retuned_5obs_viable_frac_pct'],
        'viable_5obs_prec_pct': c3_results[140]['retuned_5obs_prec_viable_frac_pct'],
        'tau0_min_s': c3_results[140]['retuned_5obs_tau0_min_s'],
        't_lmo_max_Myr': c3_results[140]['retuned_5obs_t_lmo_max_Myr'],
    },
]

# 3c3. Kick-box grid resolution convergence for Channel 4 baseline (11x15 vs 11x21 vs 33x33)
# Pass criterion: |a_f - 60.27| <= 2 R_E, |e_f - 0.0549| <= 0.015, |i_f - 5.145| <= 1 deg, 1-sigma J2/C22
c4_kb_conv = []
for nt_k, nd_k in [(11, 15), (11, 21)]:
    f_k, _, _, f_k_str, _ = eval_ch4_cell(0.10, 104.2, 0.05, 'fixed250', n_tpk=nt_k, n_de=nd_k, return_detail=True)
    c4_kb_conv.append({
        'grid_size': f"{nt_k}x{nd_k}", 'n_pts': nt_k * nd_k,
        'closure_pct': f_k, 'closure_strict_ch3_tol_pct': f_k_str,
    })
c4_kb_conv.append({
    'grid_size': '33x33', 'n_pts': 1089,
    'closure_pct': round(100.0 * float(np.mean(c4_joint_ok)), 2),
    'closure_strict_ch3_tol_pct': round(100.0 * float(np.mean(c4_joint_ok_strict_c3)), 2),
})
conv['grid_refinement_ch4_kickbox_pass_criterion'] = '|a_f-60.27|<=2 R_E, |e_f-0.0549|<=0.015, |i_f-5.145|<=1 deg, 1-sigma J2/C22 (strict Ch.3 tol: +-0.5 R_E, +-0.005, i>=4.5 deg)'
conv['grid_refinement_ch4_kickbox'] = c4_kb_conv

# 3d. Physical sensitivity audit on Gold-A1
sens = []
for label, kw in [
    ("Baseline Gold-A1 (cD=0.002, 1x, 1/tan i, 3-ep, LLR b=0.19)", dict(c_D=0.002, oc_mult=1.0, use_sin_i=False, sched=1, bq=0.19)),
    ("Low ocean drag (cD=0.001)",                                   dict(c_D=0.001, oc_mult=1.0, use_sin_i=False, sched=1, bq=0.19)),
    ("High ocean drag (cD=0.004)",                                  dict(c_D=0.004, oc_mult=1.0, use_sin_i=False, sched=1, bq=0.19)),
    ("Top+bottom ocean drag (2x cD)",                               dict(c_D=0.002, oc_mult=2.0, use_sin_i=False, sched=1, bq=0.19)),
    ("1/sin(i) damping (Chyba+89 approx)",                          dict(c_D=0.002, oc_mult=1.0, use_sin_i=True,  sched=1, bq=0.19)),
    ("Smooth tanh-log Precambrian schedule",                        dict(c_D=0.002, oc_mult=1.0, use_sin_i=False, sched=2, bq=0.19)),
    ("CPL constant-Q lunar rheology (beta=0.0)",                    dict(c_D=0.002, oc_mult=1.0, use_sin_i=False, sched=1, bq=0.0)),
    ("Maxwell lunar rheology (beta=-1.0)",                          dict(c_D=0.002, oc_mult=1.0, use_sin_i=False, sched=1, bq=-1.0)),
    ("CTL/Wisdom lunar rheology (beta=+1.0)",                       dict(c_D=0.002, oc_mult=1.0, use_sin_i=False, sched=1, bq=1.0)),
]:
    r = run_traj(kw['sched'], (0.10, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                 a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, c_D=kw['c_D'], oc_mult=kw['oc_mult'],
                 rheo_mode=1, beta_q=kw['bq'], use_sin_i=kw['use_sin_i'],
                 lpt_i=ilpt_gA, lpt_e=0.05, pk_t=np.array([320.0]), pk_i=np.array([1.0]), pk_e=np.array([de_gA]))
    sens.append({
        'variant': label, 'a_f_RE': round(float(r[0]), 2), 'i_f_deg': round(float(r[2]), 2),
        'e_f': round(float(r[1]), 4), 't_lmo_Myr': round(float(r[11]), 1), 't_cst_Myr': round(float(r[15]), 1),
    })
# Also contrast ocean drag sensitivity when LMO is still liquid at LPT (tau0=0.20s, t_LMO=104Myr > t_LPT=82Myr)
for cd_label, cd_v in [("Active-LMO LPT (tau0=0.20s, cD=0.002)", 0.002),
                       ("Active-LMO LPT (tau0=0.20s, cD=1e-5)", 1e-5)]:
    r = run_traj(1, (0.20, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0=P_E0_CAL, I_E0=I_E0_CAL,
                 a_star=a_star_gA, k_th=1.884, k2Q=K2Q_PREC_VIABLE, c_D=cd_v,
                 rheo_mode=1, beta_q=0.19, lpt_i=ilpt_gA, lpt_e=0.05)
    sens.append({
        'variant': cd_label, 'a_f_RE': round(float(r[0]), 2), 'i_f_deg': round(float(r[2]), 2),
        'e_f': round(float(r[1]), 4), 't_lmo_Myr': round(float(r[11]), 1), 't_cst_Myr': round(float(r[15]), 1),
    })
conv['physical_sensitivity'] = sens

print("  Propagator convergence (n_steps=8..64): max diff(16 vs 64) =", f"{abs(prop_conv[1]['k2_T'] - prop_conv[3]['k2_T']):.2e}")
print("  ODE convergence (dt_tol=2.0..0.25): i_f =", [round(x['i_f_deg'], 4) for x in ode_conv], "e_f =", [round(x['e_f'], 5) for x in ode_conv])
print("  Grid refinement (17x17, 33x33, 65x65): tau0_max(100Myr) =", [x['tau0_max_at_100Myr'] for x in grid_conv], "viable_frac =", [x['viable_frac'] for x in grid_conv])

with open(os.path.join(RES_DIR, "summary.json"), "w") as f:
    json.dump(summary, f, indent=2)
with open(os.path.join(RES_DIR, "convergence.json"), "w") as f:
    json.dump(conv, f, indent=2)

# ==============================================================================
# EXPERIMENT 4: PUBLICATION-QUALITY FIGURES
# ==============================================================================
print("\n=== [6/6] Generating 5 publication figures ===")
plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25})

def trace_history(sched_mode, sp, P_E0, I_E0, a_star, k_th, k2Q, rheo_mode, beta_q, lpt_i, lpt_e, pk_t=EMPTY, pk_i=EMPTY, pk_e=EMPTY):
    t_pts = np.concatenate([np.linspace(0.005, 0.35, 35), np.linspace(0.40, 4.50, 42)])
    a_t, i_t, e_t, th_t = [], [], [], []
    for te in t_pts:
        r = run_traj(sched_mode, sp, P_E0=P_E0, I_E0=I_E0, a_star=a_star, k_th=k_th, k2Q=k2Q,
                     rheo_mode=rheo_mode, beta_q=beta_q, lpt_i=lpt_i, lpt_e=lpt_e,
                     pk_t=pk_t, pk_i=pk_i, pk_e=pk_e, t_end=float(te), dt_tol=1.5)
        a_t.append(r[0]); i_t.append(r[2]); e_t.append(r[1]); th_t.append(r[3])
    return t_pts, np.array(a_t), np.array(i_t), np.array(e_t), np.array(th_t)

# --- FIGURE 1 ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))
ax1.plot(a_m21_g, th_m21_hyd, '--', color='tab:blue', lw=2, label=f'Hydrostatic (CST={a_cst_m21_hyd:.1f} $R_E$)')
ax1.plot(a_m21_g, th_m21_ff, '-', color='tab:orange', lw=2.2, label=f'Fossil Figure $a^*=13.1\\,R_E$ (CST={a_cst_m21_ff:.1f} $R_E$)')
ax1.axvline(13.1, color='gray', ls=':', lw=1.2, label='Freeze-in $a^*=13.1\\,R_E$')
ax1.set_xlabel('Semi-major axis $a$ ($R_E$)')
ax1.set_ylabel('Cassini-state obliquity $\\theta_0$ (deg)')
ax1.set_title('(a) Matsuyama+2021 Cassini-State Benchmark')
ax1.set_xlim(10, 50); ax1.set_ylim(-5, 85); ax1.legend(fontsize=8.5)

t_d, a_d, i_d, e_d, _ = trace_history(0, (0.10, 3.25, 180.0, 0.0, 0.0), 5.6, 8.0, 12.0, 1.884, 7.5e-4, 0, 0.0, 30.0, 0.05)
t_g, a_g, i_g, e_g, th_g = trace_history(1, (0.10, 0.25, TAU_MID_CAL, t2_gA, 180.0), P_E0_CAL, I_E0_CAL, a_star_gA, 1.884, K2Q_PREC_VIABLE, 1, 0.19,
                                         ilpt_gA, 0.05, np.array([320.0]), np.array([1.0]), np.array([de_gA]))
ax2.plot(4.5 - t_d, a_d, '--', color='tab:red', lw=2, label='Downey+2023 Fig. 5 (step at 1.25 Ga)')
ax2.plot(4.5 - t_g, a_g, '-', color='tab:green', lw=2.4, label='Gold-A1 (Precambrian-calibrated, Ch. 4)')
ax2.errorbar([0.0, 1.40, 2.46, 3.20], [A_NOW_RE, 53.27, 50.24, 46.45], yerr=[0.1, 0.41, 0.96, 1.50],
             fmt='ko', capsize=4, ms=6, zorder=5, label='LLR + Cyclostratigraphy/Tidalites (Farhat+22)')
ax2.invert_xaxis()
ax2.set_xlabel('Age before present (Ga)')
ax2.set_ylabel('Earth–Moon distance $a$ ($R_E$)')
ax2.set_title('(b) Earth–Moon Recession vs. Precambrian Proxies')
ax2.set_ylim(5, 65); ax2.legend(fontsize=8.5, loc='lower right')
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig1_benchmarks_and_precambrian.png"), dpi=180)
plt.close(fig)

# --- FIGURE 2: 4-Channel Master Viability Phase Maps ---
fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))

ax = axes[0, 0]
cf = ax.contourf(np.log10(k2Q_c1), np.log10(t_lmo_c1), if_c1_liu, levels=np.linspace(0, 14, 15), cmap='viridis')
ax.contour(np.log10(k2Q_c1), np.log10(t_lmo_c1), if_c1_liu, levels=[4.5, 5.15, 6.0], colors=['white', 'red', 'white'], linestyles=['--', '-', '--'], linewidths=[1.2, 2.0, 1.2])
ax.axvline(np.log10(6e-4), color='orange', ls='--', lw=1.6, label='Modern Moon $k_2/Q=6\\times10^{-4}$')
ax.axhspan(np.log10(100), np.log10(200), color='white', alpha=0.18, label='Chronology $t_{\\rm LMO}=100$–$200$ Myr')
ax.set_xlabel('$\\log_{10}(k_{2,M}/Q_M)$ (post-LMO solid Moon)')
ax.set_ylabel('$\\log_{10}(t_{\\rm LMO}/\\mathrm{Myr})$')
ax.set_title('(a) Ch. 1: Early / Two-Moon ($i_0=15^\\circ, e_0=0.30$, Liu 25/26)')
ax.legend(fontsize=8, loc='upper right')
plt.colorbar(cf, ax=ax, label='Final $i_f$ (deg)')

ax = axes[0, 1]
cf = ax.contourf(tlmo_c2, np.log10(tau0_c2), if_c2_can, levels=np.linspace(0, 12, 13), cmap='YlGnBu')
ax.plot(tlmo_c2, np.log10(bnd_c2_can), 'k-', lw=2.2, label='Can. LPT ($16.5\\,R_E$) num. bound')
ax.plot(tlmo_c2, np.log10(an_c2_can), 'r--', lw=1.6, label='Thm. 1: $\\mathcal{I}(16.5\\,R_E)/t_{\\rm LMO}$')
ax.plot(tlmo_c2, np.log10(bnd_c2_hi20), color='magenta', lw=2.0, label='High-$L_{\\rm EM}$ ($20\\,R_E$) num.')
ax.plot(tlmo_c2, np.log10(bnd_c2_hi22), color='darkorange', lw=2.0, label='High-$L_{\\rm EM}$ ($22\\,R_E$) num.')
ax.axhline(np.log10(0.2), color='cyan', ls=':', lw=1.8, label='Zahnle+15 Hadean $\\tau_0\\lesssim 0.2$ s')
ax.set_xlabel('LMO solidification time $t_{\\rm LMO}$ (Myr)')
ax.set_ylabel('$\\log_{10}((k_{2,E}\\Delta t)_0 / \\mathrm{s})$')
ax.set_ylim(-2.0, 1.15)
ax.set_title('(b) Ch. 2: LPT-Only ($i_{\\rm LPT}=32^\\circ$, $k_2/Q=4.5\\times10^{-4}$)')
ax.legend(fontsize=7.5, loc='upper right')
plt.colorbar(cf, ax=ax, label='Final $i_f$ (deg), Can. LPT')

ax = axes[1, 0]
if3_140 = c3_results[140]['if_map']
cf = ax.contourf(tlmo_c3, np.log10(tau0_c3), if3_140, levels=np.linspace(0, 10, 21), cmap='OrRd')
ax.contour(tlmo_c3, np.log10(tau0_c3), if3_140, levels=[4.5], colors='k', linestyles=':', linewidths=1.5)
ax.contour(tlmo_c3, np.log10(tau0_c3), c3_results[140]['pass5_map'].astype(float), levels=[0.5], colors='k', linewidths=2.2)
ax.contour(tlmo_c3, np.log10(tau0_c3), c3_results[80]['pass5_map'].astype(float), levels=[0.5], colors='blue', linestyles='--', linewidths=1.9)
ax.contour(tlmo_c3, np.log10(tau0_c3), c3_results[200]['pass5_map'].astype(float), levels=[0.5], colors='green', linestyles='-.', linewidths=1.9)
ax.axhline(np.log10(c3_results[140]['tau0_min_an_s']), color='gray', ls=':', lw=1.4, label=f'Thm. 2 CST floor ($140$ Myr): $\\tau_0 \\geq {c3_results[140]["tau0_min_an_s"]:.0f}$ s')
ax.plot([], [], 'k-', lw=2.2, label='$t_{\\rm dep}=140$ Myr (5-obs closed)')
ax.plot([], [], 'k:', lw=1.5, label='$t_{\\rm dep}=140$ Myr (inc-only)')
ax.plot([], [], 'b--', lw=1.9, label='$t_{\\rm dep}=80$ Myr (5-obs closed)')
ax.plot([], [], 'g-.', lw=1.9, label='$t_{\\rm dep}=200$ Myr (5-obs closed)')
ax.set_xlabel('LMO solidification time $t_{\\rm LMO}$ (Myr)')
ax.set_ylabel('$\\log_{10}((k_{2,E}\\Delta t)_0 / \\mathrm{s})$')
ax.set_title('(c) Ch. 3: Planetesimal-Only Joint Wedge ($4\\times 4^\\circ$ kicks)')
ax.legend(fontsize=7.3, loc='lower right')
plt.colorbar(cf, ax=ax, label='Fixed-sched. $i_f$ (deg), $140$ Myr')

ax = axes[1, 1]
cf = ax.contourf(t_pk_c4, de_pk_c4, ef_c4_map.T, levels=np.linspace(0.0, 0.14, 15), cmap='plasma', extend='max')
cs = ax.contour(t_pk_c4, de_pk_c4, ef_c4_map.T, levels=[0.040, E_NOW, 0.070], colors=['white', 'lime', 'white'], linestyles=['--', '-', '--'], linewidths=[1.4, 2.5, 1.4])
ax.clabel(cs, fmt={0.040: '0.040', E_NOW: '0.0549', 0.070: '0.070'}, inline=True, fontsize=7.8,
          manual=[(580.0, 0.029), (580.0, 0.040), (580.0, 0.051)])
ax.plot([], [], color='lime', ls='-', lw=2.5, label='$e_f=0.0549$ (target)')
ax.plot([], [], color='white', ls='--', lw=1.4, label='$e_f=0.040, 0.070$ ($\\pm 0.015$ pass)')
ax.axvline(250.0, color='cyan', ls=':', lw=1.8, label='Ocean-tide turn-on $t_{\\rm turn}=250$ Myr')
ax.plot(320.0, de_gA, 'w*', ms=13, mec='k', label='Gold-A1 ($i_f=5.15^\\circ, e_f=0.0549$)')
ax.text(0.98, 0.03,
        f'Ch. 4 pass ({100.0*np.mean(c4_joint_ok):.2f}%): $|a_f-60.27|\\leq 2\\,R_E$,\n'
        f'$|e_f-0.0549|\\leq 0.015$, $|i_f-5.145|\\leq 1^\\circ$, $1\\sigma$ $J_2,C_{{22}}$\n'
        f'(Ch. 3 tol. $\\pm 0.5\\,R_E, \\pm 0.005, i\\geq 4.5^\\circ$: {100.0*np.mean(c4_joint_ok_strict_c3):.2f}%)',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=7.1, color='white',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='#1a1a2e', alpha=0.82, edgecolor='white', lw=0.7))
ax.set_xlabel('Late planetesimal encounter epoch $t_{\\rm pk}$ (Myr)')
ax.set_ylabel('Eccentricity kick $\\Delta e_{\\rm pk}$')
ax.set_title('(d) Ch. 4 Baseline ($\\tau_0=0.10$ s, $t_{\\rm LMO}=104$ Myr, $e_{\\rm LPT}=0.05$)')
ax.legend(fontsize=7.2, loc='upper right', facecolor='#1a1a2e', framealpha=0.85, labelcolor='white')
plt.colorbar(cf, ax=ax, label='Final eccentricity $e_f$')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig2_viability_maps_4channels.png"), dpi=180)
plt.close(fig)

# --- FIGURE 3: Eccentricity Fine-Tuning Bifurcation & CST Rheology Stalling ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.0))

log_ef_plot = np.log10(np.clip(ef_c2_ft, 1e-6, 1.0))
cf1 = ax1.contourf(dt_turn_arr, np.log10(e_lpt_arr), log_ef_plot.T, levels=np.linspace(-6, 0, 25), cmap='coolwarm')
ax1.contour(dt_turn_arr, np.log10(e_lpt_arr), ef_c2_ft.T, levels=[0.04, E_NOW, 0.07], colors=['black', 'lime', 'black'], linestyles=['--', '-', '--'], linewidths=[1.2, 2.2, 1.2])
ax1.contour(dt_turn_arr, np.log10(e_lpt_arr), runaway_c2_ft.T, levels=[0.5], colors='yellow', linewidths=2.0)
ax1.text(-2.0, -0.6, 'Runaway\n($e\\to 0.85+$)', color='yellow', fontweight='bold', fontsize=9)
ax1.text(13.0, -1.5, 'Damping Abyss\n($e_f < 10^{-5}$)', color='white', fontweight='bold', fontsize=9)
ax1.set_xlabel('Ocean-tide turn-on delay $\\Delta t_{\\rm turn} = t_{\\rm turn} - t_{\\rm LPT}$ (Myr)')
ax1.set_ylabel('$\\log_{10}(e_{\\rm LPT})$')
ax1.set_title('(a) Ch. 2 LPT-Only Eccentricity Bifurcation (Knife-Edge Strip)')
plt.colorbar(cf1, ax=ax1, label='$\\log_{10}(e_f)$')

cf2 = ax2.contourf(ilpt_grid, beta_grid, if_rheo_map, levels=np.linspace(0, 18, 19), cmap='magma')
ax2.contour(ilpt_grid, beta_grid, if_rheo_map, levels=[I_NOW_DEG], colors='lime', linewidths=2.3)
ax2.contour(ilpt_grid, beta_grid, stall_rheo_map, levels=[0.5], colors='cyan', linestyles='--', linewidths=1.8)
ax2.axhline(0.19, color='white', ls=':', lw=1.6, label='LLR $\\beta=+0.19$ (Williams et al. 2001)')
ax2.axhline(0.03, color='gold', ls=':', lw=1.3, label='Revised LLR $\\beta=+0.03$ (Williams & Boggs 2015)')
ax2.axhline(0.0, color='silver', ls='-.', lw=1.1, label='CPL constant-$Q$ ($\\beta=0$)')
ax2.axhline(beta_crit_5deg, color='red', ls='--', lw=1.6, label=f'Survival ceiling $\\beta_{{\\rm crit}}={beta_crit_5deg:.2f}$ ($k_2/Q=6\\times10^{{-4}}$)')
ax2.set_xlabel('Post-LPT inclination $i_{\\rm LPT}$ (deg)')
ax2.set_ylabel('Lunar dissipation exponent $\\beta$ ($Q_M\\propto\\sigma^{-\\beta}$)')
ax2.set_title(f'(b) Thm. 3: CST Tidal Stalling ($\\tau_{{\\rm mid}}={TAU_MID_CAL:.0f}$ s, $k_2/Q=6\\times10^{{-4}}$)')
ax2.legend(fontsize=8, loc='lower left')
plt.colorbar(cf2, ax=ax2, label='Final inclination $i_f$ (deg)')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig3_eccentricity_and_rheology_closure.png"), dpi=180)
plt.close(fig)

# --- FIGURE 4: Theorem 5 Remelting Ceiling & Golden Joint-Closure Trajectory ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8))

es_p = np.linspace(0.0, 0.50, 100)
a_j2_1s = [((dk2_max * (1/3 + 0.5*(1-e**2)**(-1.5)) * (M_E/M_M)) / (J2_FF_OBS - J2_FF_SIG))**(1/3)*(R_M/R_E) for e in es_p]
a_c22_1s = [((dk2_max * max(1e-6, (576 - 1440*e**2 + 468*e**4 - 70*e**6 - 5*e**8)/2304.0) * (M_E/M_M)) / (C22_FF_OBS - C22_FF_SIG))**(1/3)*(R_M/R_E) for e in es_p]
a_joint = np.minimum(a_j2_1s, a_c22_1s)
ax1.plot(es_p, a_j2_1s, 'b--', lw=1.8, label='$J_2^{\\rm FF}$ $1\\sigma$ upper bound')
ax1.plot(es_p, a_c22_1s, 'r--', lw=1.8, label='$C_{22}^{\\rm FF}$ $1\\sigma$ upper bound')
ax1.plot(es_p, a_joint, 'k-', lw=2.5, label='Joint $(J_2, C_{22})$ ceiling $a^*_{\\max}(e^*)$')
ax1.fill_between(es_p, 10.0, a_joint, color='gray', alpha=0.14)
ax1.axhspan(16.0, 17.0, color='green', alpha=0.18, label='Canonical LPT ($16$–$17\\,R_E$)')
ax1.axhspan(19.5, 22.0, color='orange', alpha=0.22, label='High-$L_{\\rm EM}$ LPT ($20$–$22\\,R_E$, Ćuk+21)')
ax1.set_xlabel('Eccentricity at fossil-figure refreeze $e^*$')
ax1.set_ylabel('Maximum freeze-in radius $a^*_{\\max}$ ($R_E$)')
ax1.set_title('(a) Thm. 5: 4.35 Ga Complete-Remelting Refreeze Ceiling')
ax1.set_xlim(0, 0.5); ax1.set_ylim(10, 23); ax1.legend(fontsize=7.5, loc='upper right')

ax2b = ax2.twinx()
l1, = ax2.plot(t_g, i_g, 'b-', lw=2.2, label='Inclination $i$ (deg)')
l2, = ax2.plot(t_g, np.abs(th_g), 'c--', lw=1.5, label='$|\\theta_0|$ obliquity (deg)')
l3, = ax2b.plot(t_g, e_g, 'r-', lw=2.2, label='Eccentricity $e$')
ax2.axhline(I_NOW_DEG, color='b', ls=':', alpha=0.6)
ax2b.axhline(E_NOW, color='r', ls=':', alpha=0.6)
ax2.set_xscale('log')
ax2.set_xlabel('Time since Moon formation (Gyr)')
ax2.set_ylabel('Inclination $i$, Obliquity $|\\theta_0|$ (deg)', color='b')
ax2b.set_ylabel('Eccentricity $e$', color='r')
ax2.set_xlim(0.01, 4.5); ax2.set_ylim(0, 82); ax2b.set_ylim(0, 0.12)
ax2.set_title('(b) Gold-A1 Trajectory: All 5 Observables Jointly Closed')
ax2.legend(handles=[l1, l2, l3], fontsize=8.5, loc='upper right')

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig4_remelting_and_golden_histories.png"), dpi=180)
plt.close(fig)

# --- FIGURE 5: Dedicated Ch. 3 Joint 5-Observable/Precambrian Wedge & Ch. 4 Multi-Regime Scans ---
fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.9))

# Panel (a): Ch. 3 5-observable retuned closure & Precambrian proxy cutoff
ax = axes[0, 0]
c3_code = np.zeros_like(c3_results[140]['pass5_map'], dtype=float)
c3_code[c3_results[140]['if_map'] >= 4.5] = 1.0
c3_code[c3_results[140]['pass5_map']] = 2.0
c3_code[c3_results[140]['pass5_prec_map']] = 3.0
from matplotlib.colors import ListedColormap
cmap3 = ListedColormap(['#f7f7f7', '#fddbc7', '#f4a582', '#b2182b'])
ax.pcolormesh(tlmo_c3, np.log10(tau0_c3), c3_code, cmap=cmap3, vmin=-0.5, vmax=3.5, shading='nearest')
ax.contour(tlmo_c3, np.log10(tau0_c3), c3_results[80]['pass5_prec_map'].astype(float), levels=[0.5], colors='blue', linestyles='--', linewidths=2.0)
ax.contour(tlmo_c3, np.log10(tau0_c3), c3_results[200]['pass5_prec_map'].astype(float), levels=[0.5], colors='darkgreen', linestyles='-.', linewidths=2.0)
ax.plot([], [], 's', color='#b2182b', ms=7, label='140 Myr: 5-obs + Prec. ($\\chi^2\\leq 9$)')
ax.plot([], [], 's', color='#f4a582', ms=7, label='140 Myr: 5-obs only ($\\chi^2>9$)')
ax.plot([], [], 's', color='#fddbc7', ms=7, label='140 Myr: inc-only (fixed sched.)')
ax.plot([], [], 'b--', lw=2.0, label='80 Myr: 5-obs + Prec. ($\\chi^2\\leq 9$)')
ax.plot([], [], color='darkgreen', ls='-.', lw=2.0, label='200 Myr: 5-obs + Prec. ($\\chi^2\\leq 9$)')
ax.set_xlabel('LMO solidification time $t_{\\rm LMO}$ (Myr)')
ax.set_ylabel('$\\log_{10}((k_{2,E}\\Delta t)_0 / \\mathrm{s})$')
ax.set_title('(a) Ch. 3 Joint $(\\tau_0, t_{\\rm LMO})$ Regions: 5-Obs & Precambrian')
ax.legend(fontsize=7.3, loc='lower right')

# Helper for Ch. 4 2D (tau_0, t_LMO) heatmaps
t_lmo_curve = np.linspace(10.0, 250.0, 200)
tau_thm1_curve = I_can_165 / t_lmo_curve

def _plot_ch4_heatmap(ax, data_pct, title, hline_tau=None, hline_lbl=None):
    im = ax.pcolormesh(tlmo_c4_scan, np.log10(tau0_c4_scan), data_pct, cmap='YlGnBu', vmin=0.0, vmax=20.0, shading='nearest')
    ax.plot(t_lmo_curve, np.log10(tau_thm1_curve), 'r--', lw=2.0, label='Thm. 1: $\\mathcal{I}(16.5\\,R_E)/t_{\\rm LMO}$')
    if hline_tau is not None:
        ax.axhline(np.log10(hline_tau), color='darkorange', ls='-', lw=2.0, label=hline_lbl)
    for it_p in range(len(tau0_c4_scan)):
        for il_p in range(len(tlmo_c4_scan)):
            v = data_pct[it_p, il_p]
            if v > 0.0:
                y_pos = np.log10(tau0_c4_scan[it_p])
                fs = 6.8
                if it_p == 4:
                    y_pos -= 0.012
                    fs = 5.8
                elif it_p == 5:
                    y_pos += 0.012
                    fs = 5.8
                ax.text(tlmo_c4_scan[il_p], y_pos, f"{v:.0f}", ha='center', va='center',
                        fontsize=fs, color='white' if v >= 12 else 'black', fontweight='bold')
    ax.set_xlabel('LMO solidification time $t_{\\rm LMO}$ (Myr)')
    ax.set_ylabel('$\\log_{10}((k_{2,E}\\Delta t)_0 / \\mathrm{s})$')
    ax.set_ylim(np.log10(0.012), np.log10(1.25))
    ax.set_title(title)
    ax.legend(fontsize=7.6, loc='upper right')
    cb = plt.colorbar(im, ax=ax)
    cb.set_label('Ch. 4 pass (%) [$|\\Delta a|\\leq 2\\,R_E, |\\Delta e|\\leq 0.015, |\\Delta i|\\leq 1^\\circ, 1\\sigma$ FF]', fontsize=7.6)

_plot_ch4_heatmap(axes[0, 1], ch4_scan_4A, '(b) Ch. 4A: Fixed $t_{\\rm turn}=250$ Myr, $e_{\\rm LPT}=0.05$',
                  hline_tau=0.067, hline_lbl='Regime I floor $\\tau_0\\geq 0.067$ s')
_plot_ch4_heatmap(axes[1, 0], ch4_scan_4B, '(c) Ch. 4B: Fixed $t_{\\rm turn}=250$ Myr, small $e_{\\rm LPT}=0.005$',
                  hline_tau=0.067, hline_lbl='Pre/post-LPT split ($0.067$ s)')
_plot_ch4_heatmap(axes[1, 1], ch4_scan_4C, '(d) Ch. 4C: Delayed $t_{\\rm turn}=\\max(250, t_{\\rm LPT}+20)$, $e_{\\rm LPT}=0.05$',
                  hline_tau=0.025, hline_lbl='Precambrian $\\chi^2\\leq 9$ floor ($0.025$ s)')

fig.tight_layout(rect=[0.0, 0.072, 1.0, 1.0])
fig.text(
    0.5, 0.010,
    'Pass criteria — (a) Ch. 3 retuned 5-obs: $|a_f-60.27|\\leq 0.5\\,R_E$, $|e_f-0.0549|\\leq 0.005$, $i_f\\geq 4.5^\\circ$, $1\\sigma$ SPA-corr. $J_2, C_{22}$.\n'
    '(b–d) Ch. 4 un-retuned $11\\times 15$ kick-box: $|a_f-60.27|\\leq 2\\,R_E$, $|e_f-0.0549|\\leq 0.015$, $|i_f-5.145|\\leq 1^\\circ$, $1\\sigma$ SPA-corr. $J_2, C_{22}$.',
    ha='center', va='bottom', fontsize=8.8, linespacing=1.35,
    bbox=dict(boxstyle='round,pad=0.35', facecolor='#f4f4f4', edgecolor='#cccccc', lw=0.8),
)
fig.savefig(os.path.join(FIG_DIR, "fig5_ch3_ch4_joint_closure_scans.png"), dpi=180)
plt.close(fig)

print(f"\nALL EXPERIMENTS & FIGURES COMPLETE in {time.time()-T0_WALL:.2f} s!")
