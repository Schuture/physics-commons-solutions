#!/usr/bin/env python3
"""Reproducible production suite for PC-001787:
Dynamical selection of an observable expansion interval after the LQC bounce.

Covers all 7 modules (single CPU core, ~5-7 min):
  1. Self-consistent observable window W_obs across reheating & k_B/a_0.
  2. Literature benchmarks: 2404.10149 Table 2, 1301.1264 & 2009.13587 Table 1 & Fig 7,
     1405.1753 quadratic Bianchi-I shear threshold.
  3. Pre-bounce radiation (conserved Gamma=0 and dissipative Gamma>0) for Starobinsky (E, a=1),
     T-model (a=1, 5, 10), and quadratic benchmark, incl. Gamma post-bounce turnoff check.
  4. Exact Ashtekar-Wilson-Ewing Bianchi-I anisotropic shear vs isotropic proxy (S=-1,-0.5,0,0.5,1).
  5. Joint 2D radiation + shear maps (bounce surface, deep contracting, Gamma + shear).
  6. Analytic scaling verification, critical bounce fractions, & phase-prior (attractor) check.
  7. Convergence suite: alpha_0 (1e-15..1e-21), ODE rtol (1e-9..1e-13), MC size (1e3..4e4).

Run:
  OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u submission/PC-001787/run_all.py
"""
import csv, json, math, os, time
import numpy as np
from scipy.optimize import brentq
import lqc_core as lc

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

def write_csv(name, headers, rows):
    path = os.path.join(OUT_DIR, name)
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)
    return path

def prob_in(arr, W):
    return float(np.mean((arr >= W[0]) & (arr <= W[1])))

def trapz_compat(y, x):
    return float(np.trapezoid(y, x)) if hasattr(np, 'trapezoid') else float(np.trapz(y, x))

def integrate_over_prior(x_grid, p_grid, x_lo, x_hi, log_x=False):
    x = np.asarray(x_grid, dtype=float)
    p = np.asarray(p_grid, dtype=float)
    u = np.log10(x) if log_x else x
    u_lo = math.log10(x_lo) if log_x else x_lo
    u_hi = math.log10(x_hi) if log_x else x_hi
    order = np.argsort(u)
    return trapz_compat(p[order], u[order]) / (u_hi - u_lo)

def main():
    t_all = time.time()
    rng = np.random.default_rng(20261225)
    summary = {'units': 'reduced Planck units M_Pl=1, kappa=1, m_Pl=sqrt(8*pi)',
               'gamma_BI': lc.GAMMA_BI, 'lambda_LQC': lc.LAM, 'rho_c': lc.RHO_C,
               'A_s_target': lc.A_S_TARGET, 'k_star_Mpc_inv': lc.K_STAR_MPC}

    # Warm up Numba JIT
    cal_w = lc.calibrate_model(2, 1.0, 55.0)
    _ = lc.sample_iso_batch(np.array([0.5]), 1e-17 * lc.RHO_C, 0.0, 0.0, 2, 1.0, cal_w['V0'], cal_w['phi_end'], 0.0, 1e-10)
    d12_w, d13_w = lc.d_from_sigQ2(1e-22 * lc.RHO_C, 0.0)
    _ = lc.sample_BI_batch(np.array([0.5]), 1e-17 * lc.RHO_C, d12_w, d13_w, 0.0, 2, 1.0, cal_w['V0'], cal_w['phi_end'], 0.0, 1e-10)

    # ------------------------------------------------------------------
    # MODULE 1: Self-consistent observable windows W_obs
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[1/7] Computing self-consistent W_obs...", flush=True)
    specs = [
        ('staro', 2, 1.0, 'Starobinsky (E, alpha=1)'),
        ('T1',    1, 1.0, 'T-model (alpha=1)'),
        ('T5',    1, 5.0, 'T-model (alpha=5)'),
        ('T10',   1, 10.0, 'T-model (alpha=10)'),
        ('quad',  0, 1.0, 'Quadratic (benchmark)'),
    ]
    w_rows = []; w_dict = {}; model_cal = {}
    for key, mod, alp, label in specs:
        grid = []
        for w_reh in [-1.0/3.0, 0.0, 1.0/3.0, 1.0]:
            p_inst = lc.solve_reheating_point(mod, alp, w_reh, instant=True)
            grid.append(p_inst)
            for T in np.geomspace(0.01, p_inst['T_reh_GeV'] * 0.999, 50):
                grid.append(lc.solve_reheating_point(mod, alp, w_reh, T_reh_GeV=float(T)))
        p_ref = lc.solve_reheating_point(mod, alp, 1.0/3.0, instant=True)
        p_alt = lc.solve_reheating_point(mod, alp, 1.0/3.0, instant=True, kB_aB_mode='third')
        p_rad_lim = lc.solve_reheating_point(mod, alp, 1.0/3.0, instant=True, om_RB=0.9)
        p_fixg = lc.solve_reheating_point(mod, alp, 0.0, T_reh_GeV=0.01, fixed_g=106.75)
        p_smg  = lc.solve_reheating_point(mod, alp, 0.0, T_reh_GeV=0.01)

        W_inst = [p_ref['N_tot_lo'], p_ref['N_tot_hi']]
        W_inst_alt = [p_alt['N_tot_lo'], p_alt['N_tot_hi']]
        canon = [p for p in grid if 0.0 <= p['w_reh'] <= 1.0/3.0 + 1e-9]
        W_canon = [min(p['N_tot_lo'] for p in canon), max(p['N_tot_hi'] for p in canon)]
        viable = [p for p in grid if 0.9565 <= p['ns'] <= 0.9733 and p['r'] < 0.036]
        W_planck = [min(p['N_tot_lo'] for p in viable), max(p['N_tot_hi'] for p in viable)] if viable else None
        W_full = [min(p['N_tot_lo'] for p in grid), max(p['N_tot_hi'] for p in grid)]

        w_dict[key] = dict(label=label, model=mod, alpha=alp, ref=p_ref,
                           W_inst=W_inst, W_inst_alt=W_inst_alt, W_canon=W_canon,
                           W_planck=W_planck, W_full=W_full,
                           rad_shift_om09=p_rad_lim['N_tot_lo'] - p_ref['N_tot_lo'],
                           g_star_shift_10MeV_w0=p_smg['N_tot_lo'] - p_fixg['N_tot_lo'])
        model_cal[key] = (mod, alp, p_ref['V0'], p_ref['phi_end'], p_ref['m_eff'], p_ref['V_plat'])
        w_rows.append([key, label, mod, alp, f"{p_ref['V0']:.6e}", f"{p_ref['m_eff']:.6e}",
                       f"{p_ref['N_star']:.4f}", f"{p_ref['T_reh_GeV']:.4e}",
                       f"{p_ref['ns']:.5f}", f"{p_ref['r']:.5f}",
                       f"{W_inst[0]:.3f}", f"{W_inst[1]:.3f}",
                       f"{W_inst_alt[0]:.3f}", f"{W_inst_alt[1]:.3f}",
                       f"{W_canon[0]:.3f}", f"{W_canon[1]:.3f}",
                       f"{W_planck[0]:.3f}" if W_planck else "NA",
                       f"{W_planck[1]:.3f}" if W_planck else "NA",
                       f"{W_full[0]:.3f}", f"{W_full[1]:.3f}",
                       f"{p_rad_lim['N_tot_lo']-p_ref['N_tot_lo']:.4f}",
                       f"{p_smg['N_tot_lo']-p_fixg['N_tot_lo']:.4f}"])
        print(f"  {key:6s}: N*={p_ref['N_star']:.2f} ns={p_ref['ns']:.4f} r={p_ref['r']:.4f} W_inst=[{W_inst[0]:.2f},{W_inst[1]:.2f}] W_canon=[{W_canon[0]:.2f},{W_canon[1]:.2f}] W_P2s={None if not W_planck else [round(x,2) for x in W_planck]}", flush=True)
    write_csv('w_obs.csv',
              ['key','label','model_id','alpha','V0','m_eff','N_star_inst','T_max_GeV','ns_inst','r_inst',
               'W_inst_lo','W_inst_hi','W_inst_third_lo','W_inst_third_hi','W_canon_lo','W_canon_hi',
               'W_planck_lo','W_planck_hi','W_full_lo','W_full_hi','shift_omRB09','shift_gstar_10MeV_w0'],
              w_rows)
    summary['W_obs'] = w_dict
    print(f"  [1/7 done in {time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 2: Literature Benchmarks
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[2/7] Running literature benchmarks...", flush=True)
    bm_rows = []
    for name, mod, alp, phiB_m, target_phii, target_N in [
        ('2404.10149_T_a5',  1, 5.0,  2.69, 4.97, 1.84e4),
        ('2404.10149_E_a5',  2, 5.0,  2.62, 4.92, 3.36e4),
        ('2404.10149_n2_a30',3, 30.0, 2.62, 4.89, 8.87e3),
    ]:
        cal = lc.calibrate_model(mod, alp, 50.0)
        phiB = phiB_m * lc.m_PL
        dphiB = math.sqrt(2.0 * (lc.RHO_C - float(lc.pot_V(phiB, mod, alp, cal['V0']))))
        r = lc.integrate_iso(phiB, dphiB, 0.0, 0.0, True, mod, alp, cal['V0'], cal['phi_end'], 0.0, 1e-12)
        N_sr_phi_i = float(lc.sr_N_remaining(r[9], cal['phi_end'], mod, alp))
        bm_rows.append([name, f"{r[9]/lc.m_PL:.4f}", f"{target_phii:.2f}", f"{r[1]:.4f}",
                        f"{r[2]:.4e}", f"{N_sr_phi_i:.4e}", f"{target_N:.2e}", f"{r[8]:.2e}", "0.0"])
        print(f"  {name}: phi_i={r[9]/lc.m_PL:.3f}m_Pl ({target_phii:.2f}), N_inf={r[2]:.3e} [SR={N_sr_phi_i:.3e}] ({target_N:.2e}), maxC={r[8]:.1e}", flush=True)

    deltas_4k = rng.uniform(0.0, 2.0 * math.pi, 4000)
    rho0_17 = 1e-17 * lc.RHO_C
    for name, V0_bm, target_Np, target_Ni in [
        ('2009.13587_quad_V0_3.41e-11', 3.41e-11, '4.115+-0.010', '144+-8'),
        ('1301.1264_quad_m_1.21e-6mPl', (1.21e-6 * lc.m_PL)**2, '~4.1', '~145'),
    ]:
        Np, Ni, Nt, omR, omS, dpB, st, mC, pB = lc.sample_iso_batch(
            deltas_4k, rho0_17, 0.0, 0.0, 0, 1.0, V0_bm, math.sqrt(2.0), 0.0, 1e-10)
        assert np.all(st == 0)
        bm_rows.append([name, f"{np.median(np.abs(pB))/lc.m_PL:.4f}", "NA",
                        f"{np.median(Np):.4f}+-{np.std(Np):.4f}",
                        f"{np.median(Ni):.2f}+-{np.std(Ni):.2f}", "NA", target_Ni, f"{np.max(mC):.2e}", "0.0"])
        print(f"  {name}: N_pre={np.median(Np):.4f}+-{np.std(Np):.4f} ({target_Np}), N_inf={np.median(Ni):.2f}+-{np.std(Ni):.2f} ({target_Ni}), maxC={np.max(mC):.1e}", flush=True)

    q_rad_rows = []
    for one_minus in [1.0, 1e-1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 1e-6]:
        Np, Ni, Nt, omR, omS, dpB, st, mC, pB = lc.sample_iso_batch(
            deltas_4k[:300], rho0_17, 1.0 - one_minus, 0.0, 0, 1.0, 3.41e-11, math.sqrt(2.0), 0.0, 1e-10)
        q_rad_rows.append([f"{one_minus:.3e}", f"{np.median(omR):.5f}", f"{np.median(Np):.3f}",
                           f"{np.median(Ni):.2f}", f"{np.std(Ni):.2f}", f"{np.max(mC):.2e}"])
    write_csv('benchmark_quad_rad.csv', ['one_minus_omR0','med_omRB','med_Npre','med_Ninf','std_Ninf','maxC'], q_rad_rows)

    m_1405 = 1.21e-6 * lc.m_PL; V0_1405 = m_1405 ** 2; rho0_1405 = 3.0 * 1e-3 * V0_1405
    q_bi_rows = []
    for frac in [0.0, 1e-4, 5e-4, 1e-3, 2e-3, 5e-3, 8e-3, 1e-2]:
        sig0 = frac * (rho0_1405 / 3.0)
        d12, d13 = lc.d_from_sigQ2(sig0, 0.0)
        Np, Ni, Nt, omR, omS, dpB, st, mC, mCas, pB = lc.sample_BI_batch(
            deltas_4k[:400], rho0_1405, d12, d13, 0.0, 0, 1.0, V0_1405, math.sqrt(2.0), 0.0, 1e-10)
        p_ge60 = float(np.mean(Ni >= 60.0))
        q_bi_rows.append([f"{frac:.3e}", f"{np.median(omS):.5f}", f"{np.median(Ni):.2f}", f"{np.std(Ni):.2f}",
                          f"{p_ge60:.4f}", f"{np.max(mC):.2e}", f"{np.max(mCas):.2e}"])
    write_csv('benchmark_1405_quad_shear.csv', ['sig0_over_rho0_div3','med_omSB','med_Ninf','std_Ninf','P_ge60','maxC','maxCas'], q_bi_rows)
    write_csv('benchmarks.csv', ['name','phi_i_or_B_mPl','target_phi_i_mPl','N_pre','N_inf','N_sr_from_phi_i','target_N_inf','maxC_bounce','maxCas'], bm_rows)
    print(f"  [2/7 done in {time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 3a: Conserved Pre-Bounce Radiation (Gamma = 0, alpha0 = 1e-17)
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[3a/7] Conserved pre-bounce radiation (Gamma=0, alpha0=1e-17)...", flush=True)
    deltas_scan = rng.uniform(0.0, 2.0 * math.pi, 300)
    rad_cons_rows = []; rad_cons_summary = {}
    for key in ['staro', 'T1', 'T5', 'T10', 'quad']:
        mod, alp, V0, pe, m_eff, _ = model_cal[key]
        W_inst = w_dict[key]['W_inst']
        W_canon = w_dict[key]['W_canon']
        W_p2s = w_dict[key]['W_planck'] if w_dict[key]['W_planck'] else None
        W_full = w_dict[key]['W_full']
        if key == 'staro':
            om1_grid = np.unique(np.concatenate([np.geomspace(1e-7, 1e-5, 7), np.geomspace(1e-5, 3e-4, 21), np.geomspace(3e-4, 1.0, 10)]))
            d_use = deltas_scan[:300]
        elif key == 'quad':
            om1_grid = np.geomspace(1e-6, 1.0, 22)
            d_use = deltas_scan[:200]
        else:
            om1_grid = np.unique(np.concatenate([np.geomspace(1e-7, 1e-5, 5), np.geomspace(1e-5, 3e-4, 13), np.geomspace(3e-4, 1.0, 8)]))
            d_use = deltas_scan[:200]
        p_inst_arr, p_can_arr, p_p2s_arr, p_full_arr = [], [], [], []
        omRB_med_arr, fpos_arr = [], []
        for one_m in om1_grid:
            Np, Ni, Nt, omR, omS, dpB, st, mC, pB = lc.sample_iso_batch(
                d_use, rho0_17, 1.0 - float(one_m), 0.0, mod, alp, V0, pe, 0.0, 1e-10)
            pi_ = prob_in(Nt, W_inst); pc_ = prob_in(Nt, W_canon)
            pp_ = 0.0 if W_p2s is None else prob_in(Nt, W_p2s); pf_ = prob_in(Nt, W_full)
            fp_ = float(np.mean(dpB > 0))
            p_inst_arr.append(pi_); p_can_arr.append(pc_); p_p2s_arr.append(pp_); p_full_arr.append(pf_)
            omRB_med_arr.append(float(np.median(omR))); fpos_arr.append(fp_)
            rad_cons_rows.append([key, f"{one_m:.6e}", f"{np.median(omR):.6f}", f"{np.min(omR):.6f}", f"{np.max(omR):.6f}",
                                  f"{fp_:.4f}", f"{np.median(Np):.4f}", f"{np.median(Ni):.4e}", f"{np.median(Nt):.4e}",
                                  f"{pi_:.5f}", f"{pc_:.5f}", f"{pp_:.5f}", f"{pf_:.5f}", f"{np.max(mC):.2e}"])
        idx_max = int(np.argmax(p_inst_arr))
        one_m_pk = float(om1_grid[idx_max])
        lin_inst = integrate_over_prior(om1_grid, p_inst_arr, 0.0, 1.0, log_x=False)
        lin_p2s  = integrate_over_prior(om1_grid, p_p2s_arr,  0.0, 1.0, log_x=False)
        lin_full = integrate_over_prior(om1_grid, p_full_arr, 0.0, 1.0, log_x=False)
        log1m_inst = integrate_over_prior(om1_grid, p_inst_arr, 1e-10, 1.0, log_x=True)
        log1m_p2s  = integrate_over_prior(om1_grid, p_p2s_arr,  1e-10, 1.0, log_x=True)
        log1m_full = integrate_over_prior(om1_grid, p_full_arr, 1e-10, 1.0, log_x=True)
        omR0_g = 1.0 - om1_grid; mask_p = omR0_g > 1e-12
        logom_inst = integrate_over_prior(omR0_g[mask_p], np.array(p_inst_arr)[mask_p], 1e-10, 1.0, log_x=True) if np.sum(mask_p) > 2 else 0.0
        half = 0.5 * p_inst_arr[idx_max]
        above = np.log10(om1_grid[np.array(p_inst_arr) >= half]) if half > 0 else np.array([0.0])
        width_dex = float(above[-1] - above[0]) if len(above) > 1 else 0.0
        rad_cons_summary[key] = dict(
            one_minus_omR0_peak=one_m_pk, med_omRB_at_peak=omRB_med_arr[idx_max],
            frac_pos_at_peak=fpos_arr[idx_max],
            max_P_inst=p_inst_arr[idx_max], max_P_canon=max(p_can_arr),
            max_P_planck=max(p_p2s_arr), max_P_full=max(p_full_arr),
            fwhm_log10_1m_omR0=width_dex,
            prior_lin_omR0_inst=lin_inst, prior_lin_omR0_planck=lin_p2s, prior_lin_omR0_full=lin_full,
            prior_log1m_1e10_inst=log1m_inst, prior_log1m_1e10_planck=log1m_p2s, prior_log1m_1e10_full=log1m_full,
            prior_log_omR0_1e10_inst=logom_inst)
        print(f"  {key:6s}: peak 1-omR0={one_m_pk:.3e} (omRB={omRB_med_arr[idx_max]:.3f}) maxP_inst={p_inst_arr[idx_max]:.3f} maxP_P2s={max(p_p2s_arr):.3f} | FWHM={width_dex:.2f}dex | lin={lin_inst:.2e} log1m={log1m_inst:.3e}", flush=True)
    write_csv('rad_conserved_scan.csv',
              ['model','one_minus_omR0','med_omRB','min_omRB','max_omRB','frac_dphiB_pos',
               'med_Npre','med_Ninf','med_Ntot','P_inst','P_canon','P_planck','P_full','maxC'],
              rad_cons_rows)
    summary['rad_conserved'] = rad_cons_summary
    print(f"  [3a/7 done in {time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 3b: Dissipative Pre-Bounce Radiation (Gamma > 0, alpha0 = 1e-17)
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[3b/7] Dissipative pre-bounce radiation (Gamma>0, alpha0=1e-17)...", flush=True)
    rad_diss_rows = []; rad_diss_summary = {}
    for key in ['staro', 'T1', 'T5', 'T10', 'quad']:
        mod, alp, V0, pe, m_eff, _ = model_cal[key]
        W_inst = w_dict[key]['W_inst']
        W_canon = w_dict[key]['W_canon']
        W_p2s = w_dict[key]['W_planck'] if w_dict[key]['W_planck'] else None
        W_full = w_dict[key]['W_full']
        if key == 'staro':
            gm_grid = np.unique(np.concatenate([np.geomspace(1e-4, 0.025, 10), np.linspace(0.025, 0.070, 31), np.geomspace(0.070, 0.2, 6)]))
            d_use = deltas_scan[:250]
        elif key == 'quad':
            gm_grid = np.unique(np.concatenate([np.geomspace(1e-4, 1e-2, 6), np.linspace(0.01, 0.075, 14), np.array([0.1, 0.2])]))
            d_use = deltas_scan[:200]
        else:
            gm_grid = np.unique(np.concatenate([np.geomspace(1e-4, 0.04, 8), np.linspace(0.04, 0.13, 19), np.geomspace(0.13, 0.3, 5)]))
            d_use = deltas_scan[:200]
        p_inst_arr, p_can_arr, p_p2s_arr, p_full_arr = [], [], [], []
        omRB_med_arr, fpos_arr = [], []
        for gm in gm_grid:
            Np, Ni, Nt, omR, omS, dpB, st, mC, pB = lc.sample_iso_batch(
                d_use, rho0_17, 0.0, 0.0, mod, alp, V0, pe, float(gm) * m_eff, 1e-10)
            pi_ = prob_in(Nt, W_inst); pc_ = prob_in(Nt, W_canon)
            pp_ = 0.0 if W_p2s is None else prob_in(Nt, W_p2s); pf_ = prob_in(Nt, W_full)
            fp_ = float(np.mean(dpB > 0))
            p_inst_arr.append(pi_); p_can_arr.append(pc_); p_p2s_arr.append(pp_); p_full_arr.append(pf_)
            omRB_med_arr.append(float(np.median(omR))); fpos_arr.append(fp_)
            rad_diss_rows.append([key, f"{gm:.6e}", f"{np.median(omR):.6f}", f"{np.std(omR):.6f}",
                                  f"{fp_:.4f}", f"{np.median(Np):.4f}", f"{np.median(Ni):.4e}", f"{np.median(Nt):.4e}",
                                  f"{pi_:.5f}", f"{pc_:.5f}", f"{pp_:.5f}", f"{pf_:.5f}", f"{np.max(mC):.2e}"])
        idx_max = int(np.argmax(p_inst_arr))
        gm_pk = float(gm_grid[idx_max])
        lin_inst = integrate_over_prior(gm_grid, p_inst_arr, 0.0, 1.0, log_x=False)
        lin_p2s  = integrate_over_prior(gm_grid, p_p2s_arr,  0.0, 1.0, log_x=False)
        log_inst = integrate_over_prior(gm_grid, p_inst_arr, 1e-8, 1.0, log_x=True)
        log_p2s  = integrate_over_prior(gm_grid, p_p2s_arr,  1e-8, 1.0, log_x=True)
        half = 0.5 * p_inst_arr[idx_max]
        above = gm_grid[np.array(p_inst_arr) >= half] if half > 0 else np.array([gm_pk])
        width_lin = float(above[-1] - above[0]) if len(above) > 1 else 0.0
        width_dex = float(math.log10(above[-1]) - math.log10(above[0])) if len(above) > 1 else 0.0
        rad_diss_summary[key] = dict(
            gm_peak=gm_pk, med_omRB_at_peak=omRB_med_arr[idx_max],
            frac_pos_at_peak=fpos_arr[idx_max],
            max_P_inst=p_inst_arr[idx_max], max_P_canon=max(p_can_arr),
            max_P_planck=max(p_p2s_arr), max_P_full=max(p_full_arr),
            fwhm_gm=width_lin, fwhm_log10_gm=width_dex,
            prior_lin_0_1_inst=lin_inst, prior_lin_0_1_planck=lin_p2s,
            prior_log_1e8_1_inst=log_inst, prior_log_1e8_1_planck=log_p2s)
        print(f"  {key:6s}: peak Gamma/m={gm_pk:.4f} (omRB={omRB_med_arr[idx_max]:.3f}, pos={fpos_arr[idx_max]:.2f}) maxP_inst={p_inst_arr[idx_max]:.3f} maxP_P2s={max(p_p2s_arr):.3f} | FWHM={width_lin:.4f} ({width_dex:.3f}dex) | lin={lin_inst:.2e} log={log_inst:.2e}", flush=True)
    write_csv('rad_diss_scan.csv',
              ['model','Gamma_over_m','med_omRB','std_omRB','frac_dphiB_pos',
               'med_Npre','med_Ninf','med_Ntot','P_inst','P_canon','P_planck','P_full','maxC'],
              rad_diss_rows)
    summary['rad_diss'] = rad_diss_summary

    mod_S, alp_S, V0_S, pe_S, m_S, _ = model_cal['staro']
    gm_s_pk = rad_diss_summary['staro']['gm_peak']
    r_off = lc.sample_iso_batch(deltas_scan, rho0_17, 0.0, 0.0, mod_S, alp_S, V0_S, pe_S, gm_s_pk * m_S, 1e-10, True)
    r_on  = lc.sample_iso_batch(deltas_scan, rho0_17, 0.0, 0.0, mod_S, alp_S, V0_S, pe_S, gm_s_pk * m_S, 1e-10, False)
    summary['diss_turnoff_check'] = dict(
        gm=gm_s_pk,
        P_inst_off_at_bounce=prob_in(r_off[2], w_dict['staro']['W_inst']),
        P_inst_kept_on=prob_in(r_on[2], w_dict['staro']['W_inst']),
        med_Ntot_off=float(np.median(r_off[2])), med_Ntot_on=float(np.median(r_on[2])))
    print(f"  [3b/7 done in {time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 4: Exact Ashtekar-Wilson-Ewing Bianchi-I Shear vs Isotropic Proxy
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[4/7] Exact Bianchi-I LQC shear vs isotropic proxy...", flush=True)
    shear_rows = []; shear_summary = {}
    for key in ['staro', 'T1', 'T5', 'T10', 'quad']:
        mod, alp, V0, pe, m_eff, _ = model_cal[key]
        W_inst = w_dict[key]['W_inst']
        W_canon = w_dict[key]['W_canon']
        W_p2s = w_dict[key]['W_planck'] if w_dict[key]['W_planck'] else None
        W_full = w_dict[key]['W_full']
        if key == 'staro':
            s_grid = np.unique(np.concatenate([np.geomspace(1e-8, 1e-4, 6), np.geomspace(1e-4, 3e-2, 23), np.geomspace(3e-2, 0.8, 7)]))
            d_use = deltas_scan[:250]
        elif key == 'quad':
            s_grid = np.unique(np.concatenate([np.geomspace(1e-10, 1e-6, 5), np.geomspace(1e-6, 1e-3, 13), np.geomspace(1e-3, 0.5, 6)]))
            d_use = deltas_scan[:180]
        else:
            s_grid = np.unique(np.concatenate([np.geomspace(1e-8, 1e-4, 5), np.geomspace(1e-4, 3e-2, 15), np.geomspace(3e-2, 0.8, 5)]))
            d_use = deltas_scan[:180]
        p_inst_arr, p_can_arr, p_p2s_arr, p_full_arr = [], [], [], []
        omSB_arr = []
        for s_frac in s_grid:
            sig0 = (float(s_frac) / (1.0 - float(s_frac))) * (rho0_17 / 3.0)
            d12, d13 = lc.d_from_sigQ2(sig0, 0.0)
            Np, Ni, Nt, omR, omS, dpB, st, mC, mCas, pB = lc.sample_BI_batch(
                d_use, rho0_17, d12, d13, 0.0, mod, alp, V0, pe, 0.0, 1e-10)
            pi_ = prob_in(Nt, W_inst); pc_ = prob_in(Nt, W_canon)
            pp_ = 0.0 if W_p2s is None else prob_in(Nt, W_p2s); pf_ = prob_in(Nt, W_full)
            fp_ = float(np.mean(dpB > 0))
            p_inst_arr.append(pi_); p_can_arr.append(pc_); p_p2s_arr.append(pp_); p_full_arr.append(pf_)
            omSB_arr.append(float(np.median(omS)))
            shear_rows.append([key, f"{s_frac:.6e}", f"{np.median(omS):.6f}", f"{np.min(omS):.6f}", f"{np.max(omS):.6f}",
                               f"{fp_:.4f}", f"{np.median(Np):.4f}", f"{np.median(Ni):.4e}", f"{np.median(Nt):.4e}",
                               f"{pi_:.5f}", f"{pc_:.5f}", f"{pp_:.5f}", f"{pf_:.5f}", f"{np.max(mC):.2e}", f"{np.max(mCas):.2e}"])
        idx_max = int(np.argmax(p_inst_arr))
        s_pk = float(s_grid[idx_max])
        lin_inst = integrate_over_prior(s_grid, p_inst_arr, 0.0, 1.0, log_x=False)
        lin_p2s  = integrate_over_prior(s_grid, p_p2s_arr,  0.0, 1.0, log_x=False)
        log_inst = integrate_over_prior(s_grid, p_inst_arr, 1e-12, 1.0, log_x=True)
        log_p2s  = integrate_over_prior(s_grid, p_p2s_arr,  1e-12, 1.0, log_x=True)
        half = 0.5 * p_inst_arr[idx_max]
        above = np.log10(s_grid[np.array(p_inst_arr) >= half]) if half > 0 else np.array([0.0])
        width_dex = float(above[-1] - above[0]) if len(above) > 1 else 0.0
        shear_summary[key] = dict(
            om_sig0_peak=s_pk, med_omSB_at_peak=omSB_arr[idx_max],
            max_P_inst=p_inst_arr[idx_max], max_P_canon=max(p_can_arr),
            max_P_planck=max(p_p2s_arr), max_P_full=max(p_full_arr),
            fwhm_log10_om_sig0=width_dex,
            prior_lin_0_1_inst=lin_inst, prior_lin_0_1_planck=lin_p2s,
            prior_log_1e12_1_inst=log_inst, prior_log_1e12_1_planck=log_p2s)
        print(f"  {key:6s}: peak om_s0={s_pk:.3e} (om_sB={omSB_arr[idx_max]:.3f}) maxP_inst={p_inst_arr[idx_max]:.3f} maxP_P2s={max(p_p2s_arr):.3f} | FWHM={width_dex:.2f}dex | lin={lin_inst:.2e} log={log_inst:.2e}", flush=True)
    write_csv('shear_scan.csv',
              ['model','om_sig0','med_omSB','min_omSB','max_omSB','frac_dphiB_pos',
               'med_Npre','med_Ninf','med_Ntot','P_inst','P_canon','P_planck','P_full','maxC','maxCas'],
              shear_rows)
    summary['shear_BI'] = shear_summary

    # 4b. Exact Bianchi-I (S=-1,-0.5,0,0.5,1) vs Isotropic Proxy at bounce (Starobinsky)
    bi_cmp_rows = []
    for x_frac in np.linspace(0.0, 0.98, 25):
        x_B, y_B, _, _ = lc.bounce_xy_from_ratio(float(x_frac), 0.0)
        sigB = x_B / (lc.GL ** 2); rhoB = y_B * lc.RHO_C
        N_S = []
        for S_p in [-1.0, -0.5, 0.0, 0.5, 1.0]:
            d12, d13 = lc.d_from_sigQ2(sigB, S_p)
            rBI = lc.integrate_BI(d12, d13, 0.0, math.sqrt(2.0 * rhoB), 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-12, 200000, True, True)
            N_S.append(float(rBI[3]))
        rPX = lc.integrate_iso(0.0, math.sqrt(2.0 * (1.0 - float(x_frac)) * lc.RHO_C), 0.0, float(x_frac) * lc.RHO_C, True, 2, 1.0, V0_S, pe_S, 0.0, 1e-12)
        bi_cmp_rows.append([f"{x_frac:.4f}", f"{x_B:.6f}", f"{y_B:.6f}",
                            f"{N_S[0]:.3f}", f"{N_S[1]:.3f}", f"{N_S[2]:.3f}", f"{N_S[3]:.3f}", f"{N_S[4]:.3f}",
                            f"{float(rPX[3]):.3f}", f"{N_S[2]/max(float(rPX[3]),1e-6):.4f}"])
    write_csv('shear_S_vs_proxy.csv',
              ['om_sigB','x_B','y_B','Ntot_S_m1','Ntot_S_m05','Ntot_S_0','Ntot_S_p05','Ntot_S_p1','Ntot_proxy','ratio_BI0_to_proxy'],
              bi_cmp_rows)

    W_S = w_dict['staro']['W_inst']; WP_S = w_dict['staro']['W_planck']
    def crit_shear(N_target, mode, S_p=0.0):
        def f(xf):
            if mode == 'proxy':
                r = lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-xf)*lc.RHO_C), 0.0, xf*lc.RHO_C, True, 2, 1.0, V0_S, pe_S, 0.0, 1e-12)
            else:
                xB, yB, _, _ = lc.bounce_xy_from_ratio(xf, 0.0)
                d12, d13 = lc.d_from_sigQ2(xB / (lc.GL**2), S_p)
                r = lc.integrate_BI(d12, d13, 0.0, math.sqrt(2.0*yB*lc.RHO_C), 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-12, 200000, True, True)
            return float(r[3]) - N_target
        return float(brentq(f, 0.5, 0.995, xtol=1e-9))
    summary['bounce_crit_shear_staro'] = dict(
        BI_S0_lo=crit_shear(W_S[1], 'BI', 0.0), BI_S0_hi=crit_shear(W_S[0], 'BI', 0.0),
        BI_S1_lo=crit_shear(W_S[1], 'BI', 1.0), BI_S1_hi=crit_shear(W_S[0], 'BI', 1.0),
        proxy_lo=crit_shear(W_S[1], 'proxy'), proxy_hi=crit_shear(W_S[0], 'proxy'))
    print(f"  Bounce crit om_sigB: BI(S=0)=[{summary['bounce_crit_shear_staro']['BI_S0_lo']:.5f},{summary['bounce_crit_shear_staro']['BI_S0_hi']:.5f}], BI(S=+-1)=[{summary['bounce_crit_shear_staro']['BI_S1_lo']:.5f},{summary['bounce_crit_shear_staro']['BI_S1_hi']:.5f}], Proxy=[{summary['bounce_crit_shear_staro']['proxy_lo']:.5f},{summary['bounce_crit_shear_staro']['proxy_hi']:.5f}]", flush=True)
    print(f"  [4/7 done in {time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 5: Joint 2D Radiation + Shear Maps
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[5/7] Joint 2D maps (bounce surface, deep contracting, Gamma+shear)...", flush=True)
    j_b_rows = []
    xf_g = np.linspace(0.0, 0.96, 25)
    yr_g = np.concatenate([np.array([0.0]), np.geomspace(1e-3, 0.8, 24)])
    for key in ['staro', 'T1']:
        mod, alp, V0, pe, m_eff, _ = model_cal[key]
        W_inst = w_dict[key]['W_inst']; W_p2s = w_dict[key]['W_planck']
        ai = 0; ap = 0; nt_all = len(xf_g) * len(yr_g)
        for xf in xf_g:
            for yr in yr_g:
                xB, yB, yRB, ykB = lc.bounce_xy_from_ratio(float(xf), float(yr))
                d12, d13 = lc.d_from_sigQ2(xB / (lc.GL ** 2), 0.0)
                r = lc.integrate_BI(d12, d13, 0.0, math.sqrt(2.0 * ykB * lc.RHO_C), yRB * lc.RHO_C,
                                    mod, alp, V0, pe, 0.0, 1e-11, 200000, True, True)
                nt = float(r[3])
                in_i = 1 if (W_inst[0] <= nt <= W_inst[1]) else 0
                in_p = 1 if (W_p2s[0] <= nt <= W_p2s[1]) else 0
                ai += in_i; ap += in_p
                j_b_rows.append([key, f"{yRB/max(xB+yB,1e-300):.6f}", f"{xB/max(xB+yB,1e-300):.6f}", f"{yr:.6f}", f"{nt:.4e}", in_i, in_p])
        print(f"  Bounce 2D {key}: grid hit frac W_inst={ai/nt_all:.4f}, W_P2s={ap/nt_all:.4f}", flush=True)
    write_csv('joint_2d_bounce.csv', ['model','om_RB','om_SB','yR_over_y','N_tot','in_W_inst','in_W_planck'], j_b_rows)

    # 5b. Deep-contracting 2D map: (1 - omR0) vs om_sig0 (13x13 x 60 = 10,140 BI runs)
    j_c_rows = []
    om1_2d = np.geomspace(1e-6, 1.0, 13)
    s0_2d  = np.geomspace(1e-7, 1e-1, 13)
    deltas_2d = rng.uniform(0.0, 2.0 * math.pi, 60)
    P_inst_2d = np.zeros((len(om1_2d), len(s0_2d)))
    P_p2s_2d  = np.zeros((len(om1_2d), len(s0_2d)))
    for i, one_m in enumerate(om1_2d):
        for j, s_frac in enumerate(s0_2d):
            sig0 = (float(s_frac) / (1.0 - float(s_frac))) * (rho0_17 / 3.0)
            d12, d13 = lc.d_from_sigQ2(sig0, 0.0)
            Np, Ni, Nt, omR, omS, dpB, st, mC, mCas, pB = lc.sample_BI_batch(
                deltas_2d, rho0_17, d12, d13, 1.0 - float(one_m), 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
            pi_ = prob_in(Nt, W_S); pp_ = prob_in(Nt, WP_S)
            P_inst_2d[i, j] = pi_; P_p2s_2d[i, j] = pp_
            j_c_rows.append([f"{one_m:.5e}", f"{s_frac:.5e}", f"{np.median(omR):.5f}", f"{np.median(omS):.5f}",
                             f"{np.median(Nt):.4e}", f"{pi_:.4f}", f"{pp_:.4f}"])
    write_csv('joint_2d_contracting_staro.csv', ['one_minus_omR0','om_sig0','med_omRB','med_omSB','med_Ntot','P_inst','P_planck'], j_c_rows)
    u_r = np.log10(om1_2d); u_s = np.log10(s0_2d)
    p2d_log_log_i = trapz_compat([trapz_compat(P_inst_2d[i], u_s) for i in range(len(u_r))], u_r) / ((u_r[-1]-u_r[0])*(u_s[-1]-u_s[0]))
    p2d_log_log_p = trapz_compat([trapz_compat(P_p2s_2d[i],  u_s) for i in range(len(u_r))], u_r) / ((u_r[-1]-u_r[0])*(u_s[-1]-u_s[0]))
    p2d_lin_lin_i = trapz_compat([trapz_compat(P_inst_2d[i], s0_2d) for i in range(len(om1_2d))], om1_2d)
    p2d_lin_log_i = trapz_compat([trapz_compat(P_inst_2d[i], u_s) for i in range(len(om1_2d))], om1_2d) / (u_s[-1]-u_s[0])
    summary['joint_2d_staro'] = dict(
        max_P_inst=float(np.max(P_inst_2d)), max_P_planck=float(np.max(P_p2s_2d)),
        prior_log1mR_logS_inst=p2d_log_log_i, prior_log1mR_logS_planck=p2d_log_log_p,
        prior_linR_linS_inst=p2d_lin_lin_i, prior_linR_logS_inst=p2d_lin_log_i)
    print(f"  Contracting 2D Staro: maxP_inst={np.max(P_inst_2d):.3f}, log1m-logS={p2d_log_log_i:.4f}, lin-lin={p2d_lin_lin_i:.3e}, lin-log={p2d_lin_log_i:.3e}", flush=True)

    # 5c. Dissipative + shear 2D slice (11x11 x 50 = 6,050 BI runs)
    gs_rows = []
    gm_2d = np.linspace(0.0, 0.08, 11)
    s0_gs = np.concatenate([np.array([0.0]), np.geomspace(1e-6, 3e-2, 10)])
    P_gs_inst = np.zeros((len(gm_2d), len(s0_gs)))
    for i, gm in enumerate(gm_2d):
        for j, s_frac in enumerate(s0_gs):
            sig0 = (float(s_frac) / (1.0 - float(s_frac))) * (rho0_17 / 3.0) if s_frac > 0 else 0.0
            d12, d13 = lc.d_from_sigQ2(sig0, 0.0)
            Np, Ni, Nt, omR, omS, dpB, st, mC, mCas, pB = lc.sample_BI_batch(
                deltas_2d[:50], rho0_17, d12, d13, 0.0, 2, 1.0, V0_S, pe_S, float(gm) * m_S, 1e-10)
            pi_ = prob_in(Nt, W_S)
            P_gs_inst[i, j] = pi_
            gs_rows.append([f"{gm:.5f}", f"{s_frac:.5e}", f"{np.median(omR):.5f}", f"{np.median(omS):.5f}",
                            f"{np.median(Nt):.4e}", f"{pi_:.4f}", f"{prob_in(Nt, WP_S):.4f}"])
    write_csv('joint_2d_gamma_shear_staro.csv', ['Gamma_over_m','om_sig0','med_omRB','med_omSB','med_Ntot','P_inst','P_planck'], gs_rows)
    summary['joint_gamma_shear_staro'] = dict(max_P_inst=float(np.max(P_gs_inst)))
    print(f"  Gamma+Shear 2D Staro: maxP_inst={np.max(P_gs_inst):.3f}", flush=True)
    print(f"  [5/7 done in {time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 6: Analytic Scaling & Contracting-Phase Attractor Check
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[6/7] Analytic scaling & phase-prior (attractor) check...", flush=True)
    an_rows = []
    for key in ['staro', 'T1', 'T5', 'T10', 'quad']:
        mod, alp, V0, pe, m_eff, Vp = model_cal[key]
        V_use = Vp if mod != 0 else 0.5 * V0 * pe * pe
        for omR in [0.0, 1e-4, 1e-3, 1e-2, 0.03, 0.05, 0.1, 0.2, 0.4, 0.6]:
            dp_an = lc.analytic_dphi_post(omR, 0.0, V_use)
            r = lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-omR)*lc.RHO_C), omR*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)
            N_sr_an = float(lc.sr_N_remaining(dp_an, pe, mod, alp))
            an_rows.append([key, f"{omR:.4e}", f"{dp_an:.5f}", f"{r[9]:.5f}", f"{abs(dp_an-r[9]):.5f}",
                            f"{N_sr_an:.4e}", f"{r[2]:.4e}", f"{r[3]:.4e}"])
    write_csv('analytic_scaling.csv', ['model','om_RB','dphi_analytic','phi_i_ODE','abs_err_phi','N_inf_SR_analytic','N_inf_ODE','N_tot_ODE'], an_rows)

    crit_rows = []
    for key in ['staro', 'T1', 'T5', 'T10']:
        mod, alp, V0, pe, m_eff, _ = model_cal[key]
        W_inst = w_dict[key]['W_inst']
        def f_r(omR, target):
            r = lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-omR)*lc.RHO_C), omR*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)
            return float(r[3]) - target
        r_lo = float(brentq(lambda x: f_r(x, W_inst[1]), 1e-4, 0.9))
        r_hi = float(brentq(lambda x: f_r(x, W_inst[0]), 1e-4, 0.9))
        phi_lo = float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-r_hi)*lc.RHO_C), r_hi*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[9])
        phi_hi = float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-r_lo)*lc.RHO_C), r_lo*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[9])
        crit_rows.append([key, alp, f"{r_lo:.6f}", f"{r_hi:.6f}", f"{r_hi-r_lo:.6f}",
                          f"{math.log10(r_hi/r_lo):.5f}",
                          f"{math.log10((1-r_lo)/(1-r_hi)):.5f}",
                          f"{phi_lo:.5f}", f"{phi_hi:.5f}", f"{phi_hi-phi_lo:.5f}"])
        print(f"  Crit bounce om_RB {key:5s}: [{r_lo:.5f}, {r_hi:.5f}] ({math.log10(r_hi/r_lo):.3f} dex) | phi_i=[{phi_lo:.3f}, {phi_hi:.3f}] (dphi={phi_hi-phi_lo:.3f})", flush=True)
    write_csv('bounce_crit_rad.csv', ['model','alpha','om_RB_lo','om_RB_hi','width_lin','width_log10_omR','width_log10_1m_omR','phi_i_lo','phi_i_hi','dphi_i'], crit_rows)

    d_unif = rng.uniform(0.0, 2.0 * math.pi, 1000)
    d_sin2 = []
    while len(d_sin2) < 1000:
        cand = rng.uniform(0.0, 2.0 * math.pi, 3000)
        d_sin2.extend(cand[rng.uniform(0.0, 1.0, 3000) < np.sin(cand) ** 2].tolist())
    d_sin2 = np.array(d_sin2[:1000])
    d_gauss = np.mod(rng.normal(0.5 * math.pi, 0.3, 1000), 2.0 * math.pi)
    attr_out = {}
    for pname, darr in [('uniform', d_unif), ('sin2', d_sin2), ('gauss_pi2_s0.3', d_gauss)]:
        r_diss = lc.sample_iso_batch(darr, rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10)
        r_cons = lc.sample_iso_batch(darr, rho0_17, 1.0 - rad_cons_summary['staro']['one_minus_omR0_peak'], 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
        attr_out[pname] = dict(
            diss_P_inst=prob_in(r_diss[2], W_S), diss_med_omRB=float(np.median(r_diss[3])), diss_med_Ntot=float(np.median(r_diss[2])),
            cons_P_inst=prob_in(r_cons[2], W_S), cons_med_omRB=float(np.median(r_cons[3])), cons_med_Ntot=float(np.median(r_cons[2])))
    summary['attractor_delta_prior'] = attr_out
    print(f"  Phase-prior diss: unif={attr_out['uniform']['diss_P_inst']:.3f}, sin2={attr_out['sin2']['diss_P_inst']:.3f}, gauss={attr_out['gauss_pi2_s0.3']['diss_P_inst']:.3f}", flush=True)
    print(f"  Phase-prior cons: unif={attr_out['uniform']['cons_P_inst']:.3f}, sin2={attr_out['sin2']['cons_P_inst']:.3f}, gauss={attr_out['gauss_pi2_s0.3']['cons_P_inst']:.3f}", flush=True)
    print(f"  [6/7 done in {time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 7: Rigorous Convergence Suite
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[7/7] Convergence suite (alpha_0, rtol, MC size)...", flush=True)
    a0_rows = []
    for a0 in [1e-15, 1e-17, 1e-19, 1e-21]:
        rho_a = a0 * lc.RHO_C; H0_a = math.sqrt(rho_a / 3.0)
        M_a = 150 if a0 > 1e-20 else 60
        d_a = rng.uniform(0.0, 2.0 * math.pi, M_a)
        r0 = lc.sample_iso_batch(d_a, rho_a, 0.0, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
        pos0 = r0[5] > 0
        def f_c(log1m):
            return float(np.median(lc.sample_iso_batch(d_a[:30], rho_a, 1.0 - 10.0**log1m, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)[3])) - 0.5
        log1m_c = float(brentq(f_c, -9.0, -0.5, xtol=1e-2))
        def f_d(loggm):
            return float(np.median(lc.sample_iso_batch(d_a[:30], rho_a, 0.0, 0.0, 2, 1.0, V0_S, pe_S, (10.0**loggm)*m_S, 1e-10)[3])) - 0.5
        loggm_c = float(brentq(f_d, -4.5, 0.3, xtol=1e-2))
        gm_c = 10.0 ** loggm_c
        def f_s(logs0):
            sf = 10.0 ** logs0
            sig0 = (sf / (1.0 - sf)) * (rho_a / 3.0)
            d12, d13 = lc.d_from_sigQ2(sig0, 0.0)
            return float(np.median(lc.sample_BI_batch(d_a[:30], rho_a, d12, d13, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)[4])) - 0.88
        logs0_c = float(brentq(f_s, -9.0, -0.5, xtol=1e-2))
        s0_c = 10.0 ** logs0_c
        a0_rows.append([f"{a0:.0e}", f"{np.mean(pos0):.3f}", f"{np.median(r0[2][pos0]):.3e}",
                        f"{10**log1m_c:.4e}", f"{gm_c:.4e}", f"{gm_c*m_S/H0_a:.3f}",
                        f"{s0_c:.4e}", f"{s0_c/a0:.3e}"])
        print(f"  alpha0={a0:.0e}: f+={np.mean(pos0):.2f} 1-omR0={10**log1m_c:.3e} Gamma/m={gm_c:.3e} (G/H0={gm_c*m_S/H0_a:.2f}) om_s0={s0_c:.3e} (s0/a0={s0_c/a0:.2e})", flush=True)
    write_csv('conv_alpha0.csv', ['alpha0','frac_pos_zero_rad','med_Ntot_pos_zero_rad','one_minus_omR0_omRB05','Gamma_over_m_omRB05','Gamma_over_H0_omRB05','om_sig0_omSB088','om_sig0_over_alpha0'], a0_rows)

    tol_rows = []
    d_test = 0.73
    amp_p = lc.invert_V_exact(rho0_17 * math.sin(d_test)**2, 1.0, 2, 1.0, V0_S)
    amp_dp = math.sqrt(2.0 * rho0_17) * math.cos(d_test)
    p_c_t = lc.invert_V_exact(1e-4 * rho0_17 * math.sin(d_test)**2, 1.0, 2, 1.0, V0_S)
    dp_c_t = math.sqrt(2.0 * 1e-4 * rho0_17) * math.cos(d_test)
    sig_t = (2e-3 / (1.0 - 2e-3)) * (rho0_17 / 3.0)
    d12_t, d13_t = lc.d_from_sigQ2(sig_t, 0.0)
    ref_cons = lc.integrate_iso(p_c_t, dp_c_t, (1-1e-4)*rho0_17, 0.0, False, 2, 1.0, V0_S, pe_S, 0.0, 1e-13)
    ref_diss = lc.integrate_iso(amp_p, amp_dp, 0.0, 0.0, False, 2, 1.0, V0_S, pe_S, gm_s_pk*m_S, 1e-13)
    ref_bi   = lc.integrate_BI(d12_t, d13_t, amp_p, amp_dp, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-13)
    for rtol in [1e-9, 1e-10, 1e-11, 1e-12, 1e-13]:
        rc = lc.integrate_iso(p_c_t, dp_c_t, (1-1e-4)*rho0_17, 0.0, False, 2, 1.0, V0_S, pe_S, 0.0, rtol)
        rd = lc.integrate_iso(amp_p, amp_dp, 0.0, 0.0, False, 2, 1.0, V0_S, pe_S, gm_s_pk*m_S, rtol)
        rb = lc.integrate_BI(d12_t, d13_t, amp_p, amp_dp, 0.0, 2, 1.0, V0_S, pe_S, 0.0, rtol)
        tol_rows.append([f"{rtol:.0e}",
                         f"{abs(rc[3]-ref_cons[3]):.2e}", f"{rc[8]:.2e}",
                         f"{abs(rd[3]-ref_diss[3]):.2e}", f"{rd[8]:.2e}",
                         f"{abs(rb[3]-ref_bi[3]):.2e}", f"{rb[10]:.2e}", f"{rb[11]:.2e}"])
    write_csv('conv_rtol.csv', ['rtol','dN_cons','maxC_cons','dN_diss','maxC_diss','dN_BI','maxC_BI','maxCas_BI'], tol_rows)

    # MC convergence: 1k -> 10k -> 40k (Staro diss & cons peaks) and 1k -> 5k -> 10k (BI peak)
    d_40k = rng.uniform(0.0, 2.0 * math.pi, 40000)
    om1_pk_s = rad_cons_summary['staro']['one_minus_omR0_peak']
    s0_pk_s = shear_summary['staro']['om_sig0_peak']
    sig_pk_s = (s0_pk_s / (1.0 - s0_pk_s)) * (rho0_17 / 3.0)
    d12_pk, d13_pk = lc.d_from_sigQ2(sig_pk_s, 0.0)
    r_d40 = lc.sample_iso_batch(d_40k, rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10)
    r_c40 = lc.sample_iso_batch(d_40k, rho0_17, 1.0 - om1_pk_s, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
    r_s10 = lc.sample_BI_batch(d_40k[:10000], rho0_17, d12_pk, d13_pk, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
    mc_rows = []
    for M in [1000, 10000, 40000]:
        pd_i = prob_in(r_d40[2][:M], W_S); pd_p = prob_in(r_d40[2][:M], WP_S)
        pc_i = prob_in(r_c40[2][:M], W_S); pc_p = prob_in(r_c40[2][:M], WP_S)
        sd_i = math.sqrt(pd_i * (1 - pd_i) / M); sc_i = math.sqrt(pc_i * (1 - pc_i) / M)
        if M <= 10000:
            ps_i = prob_in(r_s10[2][:M], W_S); ps_p = prob_in(r_s10[2][:M], WP_S)
            ss_i = math.sqrt(ps_i * (1 - ps_i) / M)
            ps_str = f"{ps_i:.5f}+-{ss_i:.5f}"; psp_str = f"{ps_p:.5f}"
        else:
            ps_str = "NA(10k)"; psp_str = "NA(10k)"
        mc_rows.append([M, f"{pd_i:.5f}", f"{sd_i:.5f}", f"{pd_p:.5f}",
                        f"{pc_i:.5f}", f"{sc_i:.5f}", f"{pc_p:.5f}", ps_str, psp_str])
        print(f"  MC M={M:5d}: diss P_inst={pd_i:.4f}+-{sd_i:.4f}, cons P_inst={pc_i:.4f}+-{sc_i:.4f}, BI P_inst={ps_str}", flush=True)
    write_csv('conv_mc.csv', ['M','diss_P_inst','diss_se','diss_P_planck','cons_P_inst','cons_se','cons_P_planck','BI_P_inst_se','BI_P_planck'], mc_rows)
    summary['peak_40k_staro'] = dict(
        diss_gm=gm_s_pk, diss_P_inst_40k=prob_in(r_d40[2], W_S), diss_P_planck_40k=prob_in(r_d40[2], WP_S),
        diss_med_omRB=float(np.median(r_d40[3])), diss_std_omRB=float(np.std(r_d40[3])),
        cons_1m_omR0=om1_pk_s, cons_P_inst_40k=prob_in(r_c40[2], W_S), cons_P_planck_40k=prob_in(r_c40[2], WP_S),
        cons_med_omRB=float(np.median(r_c40[3])),
        BI_om_s0=s0_pk_s, BI_P_inst_10k=prob_in(r_s10[2], W_S), BI_P_planck_10k=prob_in(r_s10[2], WP_S),
        BI_med_omSB=float(np.median(r_s10[4])))
    print(f"  [7/7 done in {time.time()-t0:.1f}s]", flush=True)

    summary['runtime_sec'] = time.time() - t_all
    with open(os.path.join(OUT_DIR, 'results.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"\nALL DONE in {summary['runtime_sec']:.1f}s -> {OUT_DIR}/results.json", flush=True)

if __name__ == '__main__':
    main()
