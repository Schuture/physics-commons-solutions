#!/usr/bin/env python3
"""Part 2 continuation of PC-001787 (Modules 4b, 5, 6, 7 + zoomed Staro/T1 peak scans).
Reads the already-saved CSVs from Modules 1-4a (w_obs.csv, rad_conserved_scan.csv,
rad_diss_scan.csv, shear_scan.csv) and writes the remaining CSVs + results.json.
"""
import csv, json, math, os, time
import numpy as np
from scipy.optimize import brentq
import lqc_core as lc

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

def write_csv(name, headers, rows):
    with open(os.path.join(OUT_DIR, name), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(headers); w.writerows(rows)

def read_csv_dicts(name):
    with open(os.path.join(OUT_DIR, name)) as f:
        return list(csv.DictReader(f))

def prob_in(arr, W):
    return float(np.mean((arr >= W[0]) & (arr <= W[1])))

def trapz_compat(y, x):
    return float(np.trapezoid(y, x)) if hasattr(np, 'trapezoid') else float(np.trapz(y, x))

def integrate_over_prior(x_grid, p_grid, x_lo, x_hi, log_x=False):
    x = np.asarray(x_grid, dtype=float); p = np.asarray(p_grid, dtype=float)
    u = np.log10(x) if log_x else x
    u_lo = math.log10(x_lo) if log_x else x_lo
    u_hi = math.log10(x_hi) if log_x else x_hi
    order = np.argsort(u)
    return trapz_compat(p[order], u[order]) / (u_hi - u_lo)

def main():
    t_all = time.time()
    rng = np.random.default_rng(20261226)
    rho0_17 = 1e-17 * lc.RHO_C

    # Reconstruct w_dict and model_cal from w_obs.csv
    w_dict = {}; model_cal = {}
    for row in read_csv_dicts('w_obs.csv'):
        key = row['key']; mod = int(row['model_id']); alp = float(row['alpha'])
        V0 = float(row['V0']); m_eff = float(row['m_eff'])
        cal = lc.calibrate_model(mod, alp, float(row['N_star_inst']))
        model_cal[key] = (mod, alp, cal['V0'], cal['phi_end'], cal['m_eff'], cal['V_plat'])
        W_p = None if row['W_planck_lo'] == 'NA' else [float(row['W_planck_lo']), float(row['W_planck_hi'])]
        w_dict[key] = dict(
            label=row['label'], model=mod, alpha=alp, ref=cal,
            N_star_inst=float(row['N_star_inst']), T_max_GeV=float(row['T_max_GeV']),
            ns_inst=float(row['ns_inst']), r_inst=float(row['r_inst']),
            W_inst=[float(row['W_inst_lo']), float(row['W_inst_hi'])],
            W_inst_third=[float(row['W_inst_third_lo']), float(row['W_inst_third_hi'])],
            W_canon=[float(row['W_canon_lo']), float(row['W_canon_hi'])],
            W_planck=W_p,
            W_full=[float(row['W_full_lo']), float(row['W_full_hi'])],
            shift_omRB09=float(row['shift_omRB09']),
            shift_gstar_10MeV_w0=float(row['shift_gstar_10MeV_w0']))

    mod_S, alp_S, V0_S, pe_S, m_S, Vp_S = model_cal['staro']
    W_S = w_dict['staro']['W_inst']; WP_S = w_dict['staro']['W_planck']
    # Warmup JIT
    _ = lc.sample_iso_batch(np.array([0.5]), rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
    d12_w, d13_w = lc.d_from_sigQ2(1e-22 * lc.RHO_C, 0.0)
    _ = lc.sample_BI_batch(np.array([0.5]), rho0_17, d12_w, d13_w, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)

    # Summarize already-completed CSVs from Modules 3a, 3b, 4
    def summarize_scan(csv_name, x_col, p_lo, p_hi, log_range_lo, is_one_minus=False):
        rows = read_csv_dicts(csv_name)
        out = {}
        for key in ['staro', 'T1', 'T5', 'T10', 'quad']:
            sub = [r for r in rows if r['model'] == key]
            xg = np.array([float(r[x_col]) for r in sub])
            pi = np.array([float(r['P_inst']) for r in sub])
            pc = np.array([float(r['P_canon']) for r in sub])
            pp = np.array([float(r['P_planck']) for r in sub])
            pf = np.array([float(r['P_full']) for r in sub])
            idx = int(np.argmax(pi))
            half = 0.5 * pi[idx]
            above = xg[pi >= half] if half > 0 else np.array([xg[idx]])
            lin = integrate_over_prior(xg, pi, p_lo, p_hi, False)
            lin_p = integrate_over_prior(xg, pp, p_lo, p_hi, False)
            lg = integrate_over_prior(xg, pi, log_range_lo, p_hi, True)
            lg_p = integrate_over_prior(xg, pp, log_range_lo, p_hi, True)
            out[key] = dict(
                x_peak=float(xg[idx]), max_P_inst=float(pi[idx]), max_P_canon=float(pc.max()),
                max_P_planck=float(pp.max()), max_P_full=float(pf.max()),
                fwhm_lin=float(above[-1]-above[0]) if len(above)>1 else 0.0,
                fwhm_dex=float(math.log10(above[-1]/above[0])) if len(above)>1 else 0.0,
                prior_lin_inst=lin, prior_lin_planck=lin_p,
                prior_log_inst=lg, prior_log_planck=lg_p,
                frac_pos_at_peak=float(sub[idx]['frac_dphiB_pos']),
                med_bounce_frac_at_peak=float(sub[idx].get('med_omRB', sub[idx].get('med_omSB', 0.0))))
        return out

    summary = {
        'units': 'reduced Planck units M_Pl=1, kappa=1, m_Pl=sqrt(8*pi)',
        'gamma_BI': lc.GAMMA_BI, 'lambda_LQC': lc.LAM, 'rho_c': lc.RHO_C,
        'A_s_target': lc.A_S_TARGET, 'k_star_Mpc_inv': lc.K_STAR_MPC,
        'W_obs': w_dict,
        'rad_conserved': summarize_scan('rad_conserved_scan.csv', 'one_minus_omR0', 0.0, 1.0, 1e-10, True),
        'rad_diss': summarize_scan('rad_diss_scan.csv', 'Gamma_over_m', 0.0, 1.0, 1e-8),
        'shear_BI': summarize_scan('shear_scan.csv', 'om_sig0', 0.0, 1.0, 1e-12),
    }

    # ------------------------------------------------------------------
    # ZOOMED PEAK SCANS (resolve sharp caustic peaks for Staro & T1!)
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[Zoom] Fine peak scans for Starobinsky & T1 (diss + cons + shear)...", flush=True)
    d_zoom = rng.uniform(0.0, 2.0 * math.pi, 1000)
    zoom_rows = []
    # Staro diss in [0.0470, 0.0520] step 0.00025
    best_sd = (0.0, 0.0)
    for gm in np.linspace(0.0470, 0.0520, 21):
        r = lc.sample_iso_batch(d_zoom, rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, float(gm)*m_S, 1e-10)
        pi_ = prob_in(r[2], W_S); pp_ = prob_in(r[2], WP_S); pf_ = prob_in(r[2], w_dict['staro']['W_full'])
        if pi_ > best_sd[1]: best_sd = (float(gm), pi_)
        zoom_rows.append(['staro_diss', f"{gm:.6f}", f"{np.median(r[3]):.6f}", f"{np.std(r[3]):.6f}", f"{np.mean(r[5]>0):.4f}", f"{np.median(r[2]):.4e}", f"{pi_:.5f}", f"{pp_:.5f}", f"{pf_:.5f}"])
    # Staro cons in 1-omR0 in [1.7e-5, 3.0e-5] (21 pts)
    best_sc = (0.0, 0.0)
    for om1 in np.geomspace(1.7e-5, 3.0e-5, 21):
        r = lc.sample_iso_batch(d_zoom, rho0_17, 1.0 - float(om1), 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
        pi_ = prob_in(r[2], W_S); pp_ = prob_in(r[2], WP_S); pf_ = prob_in(r[2], w_dict['staro']['W_full'])
        if pi_ > best_sc[1]: best_sc = (float(om1), pi_)
        zoom_rows.append(['staro_cons', f"{om1:.6e}", f"{np.median(r[3]):.6f}", f"{np.std(r[3]):.6f}", f"{np.mean(r[5]>0):.4f}", f"{np.median(r[2]):.4e}", f"{pi_:.5f}", f"{pp_:.5f}", f"{pf_:.5f}"])
    # T1 diss in [0.096, 0.104] (17 pts)
    mod_T1, alp_T1, V0_T1, pe_T1, m_T1, _ = model_cal['T1']
    W_T1 = w_dict['T1']['W_inst']; WP_T1 = w_dict['T1']['W_planck']
    best_td = (0.0, 0.0)
    for gm in np.linspace(0.096, 0.104, 17):
        r = lc.sample_iso_batch(d_zoom[:600], rho0_17, 0.0, 0.0, mod_T1, alp_T1, V0_T1, pe_T1, float(gm)*m_T1, 1e-10)
        pi_ = prob_in(r[2], W_T1); pp_ = prob_in(r[2], WP_T1); pf_ = prob_in(r[2], w_dict['T1']['W_full'])
        if pi_ > best_td[1]: best_td = (float(gm), pi_)
        zoom_rows.append(['T1_diss', f"{gm:.6f}", f"{np.median(r[3]):.6f}", f"{np.std(r[3]):.6f}", f"{np.mean(r[5]>0):.4f}", f"{np.median(r[2]):.4e}", f"{pi_:.5f}", f"{pp_:.5f}", f"{pf_:.5f}"])
    write_csv('peak_zoom.csv', ['case','param','med_omRB','std_omRB','frac_pos','med_Ntot','P_inst','P_planck','P_full'], zoom_rows)
    gm_s_pk = best_sd[0]; om1_s_pk = best_sc[0]
    print(f"  Zoom peaks: staro_diss Gamma/m={gm_s_pk:.5f} (P_inst={best_sd[1]:.4f}), staro_cons 1-omR0={om1_s_pk:.3e} (P_inst={best_sc[1]:.4f}), T1_diss Gamma/m={best_td[0]:.5f} (P_inst={best_td[1]:.4f}) [{time.time()-t0:.1f}s]", flush=True)
    summary['zoom_peaks'] = dict(staro_diss_gm=gm_s_pk, staro_diss_P=best_sd[1],
                                 staro_cons_1m_omR0=om1_s_pk, staro_cons_P=best_sc[1],
                                 T1_diss_gm=best_td[0], T1_diss_P=best_td[1])

    # Gamma post-bounce turnoff check
    r_off = lc.sample_iso_batch(d_zoom[:500], rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10, True)
    r_on  = lc.sample_iso_batch(d_zoom[:500], rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10, False)
    summary['diss_turnoff_check'] = dict(
        gm=gm_s_pk, P_inst_off=prob_in(r_off[2], W_S), P_inst_on=prob_in(r_on[2], W_S),
        med_Ntot_off=float(np.median(r_off[2])), med_Ntot_on=float(np.median(r_on[2])))

    # ------------------------------------------------------------------
    # MODULE 4b: Exact bounce critical shear (BI S=0, S=+-1 vs Proxy)
    # ------------------------------------------------------------------
    print("\n[4b/7] Exact bounce critical shear (BI S=0, +-1 vs Proxy)...", flush=True)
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
        BI_Sm1_lo=crit_shear(W_S[1], 'BI', -1.0), BI_Sm1_hi=crit_shear(W_S[0], 'BI', -1.0),
        proxy_lo=crit_shear(W_S[1], 'proxy'), proxy_hi=crit_shear(W_S[0], 'proxy'))
    # Also verify x_B and y_B at BI S=0 critical edges
    bcs = summary['bounce_crit_shear_staro']
    print(f"  BI(S=0)=[{bcs['BI_S0_lo']:.5f}, {bcs['BI_S0_hi']:.5f}], BI(S=+1)=[{bcs['BI_S1_lo']:.5f}, {bcs['BI_S1_hi']:.5f}], Proxy=[{bcs['proxy_lo']:.5f}, {bcs['proxy_hi']:.5f}]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 5: Joint 2D Radiation + Shear Maps
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[5/7] Joint 2D maps...", flush=True)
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
        print(f"  Bounce 2D {key}: grid frac W_inst={ai/nt_all:.4f}, W_P2s={ap/nt_all:.4f}", flush=True)
    write_csv('joint_2d_bounce.csv', ['model','om_RB','om_SB','yR_over_y','N_tot','in_W_inst','in_W_planck'], j_b_rows)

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
    p2d_ll_i = trapz_compat([trapz_compat(P_inst_2d[i], u_s) for i in range(len(u_r))], u_r) / ((u_r[-1]-u_r[0])*(u_s[-1]-u_s[0]))
    p2d_ll_p = trapz_compat([trapz_compat(P_p2s_2d[i],  u_s) for i in range(len(u_r))], u_r) / ((u_r[-1]-u_r[0])*(u_s[-1]-u_s[0]))
    p2d_lin_lin = trapz_compat([trapz_compat(P_inst_2d[i], s0_2d) for i in range(len(om1_2d))], om1_2d)
    p2d_lin_log = trapz_compat([trapz_compat(P_inst_2d[i], u_s) for i in range(len(om1_2d))], om1_2d) / (u_s[-1]-u_s[0])
    summary['joint_2d_staro'] = dict(
        max_P_inst=float(np.max(P_inst_2d)), max_P_planck=float(np.max(P_p2s_2d)),
        prior_log1mR_logS_inst=p2d_ll_i, prior_log1mR_logS_planck=p2d_ll_p,
        prior_linR_linS_inst=p2d_lin_lin, prior_linR_logS_inst=p2d_lin_log)
    print(f"  Contracting 2D Staro: maxP_inst={np.max(P_inst_2d):.3f}, log1m-logS={p2d_ll_i:.4f}, lin-lin={p2d_lin_lin:.3e}, lin-log={p2d_lin_log:.3e}", flush=True)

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
            pi_ = prob_in(Nt, W_S); P_gs_inst[i, j] = pi_
            gs_rows.append([f"{gm:.5f}", f"{s_frac:.5e}", f"{np.median(omR):.5f}", f"{np.median(omS):.5f}",
                            f"{np.median(Nt):.4e}", f"{pi_:.4f}", f"{prob_in(Nt, WP_S):.4f}"])
    write_csv('joint_2d_gamma_shear_staro.csv', ['Gamma_over_m','om_sig0','med_omRB','med_omSB','med_Ntot','P_inst','P_planck'], gs_rows)
    summary['joint_gamma_shear_staro'] = dict(max_P_inst=float(np.max(P_gs_inst)))
    print(f"  Gamma+Shear 2D Staro: maxP_inst={np.max(P_gs_inst):.3f} [{time.time()-t0:.1f}s]", flush=True)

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
            return float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-omR)*lc.RHO_C), omR*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[3]) - target
        r_lo = float(brentq(lambda x: f_r(x, W_inst[1]), 1e-4, 0.9))
        r_hi = float(brentq(lambda x: f_r(x, W_inst[0]), 1e-4, 0.9))
        phi_lo = float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-r_hi)*lc.RHO_C), r_hi*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[9])
        phi_hi = float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-r_lo)*lc.RHO_C), r_lo*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[9])
        crit_rows.append([key, alp, f"{r_lo:.6f}", f"{r_hi:.6f}", f"{r_hi-r_lo:.6f}",
                          f"{math.log10(r_hi/r_lo):.5f}", f"{math.log10((1-r_lo)/(1-r_hi)):.5f}",
                          f"{phi_lo:.5f}", f"{phi_hi:.5f}", f"{phi_hi-phi_lo:.5f}"])
        print(f"  Crit bounce om_RB {key:5s}: [{r_lo:.5f}, {r_hi:.5f}] ({math.log10(r_hi/r_lo):.3f} dex) dphi_i={phi_hi-phi_lo:.4f}", flush=True)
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
        r_cons = lc.sample_iso_batch(darr, rho0_17, 1.0 - om1_s_pk, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
        attr_out[pname] = dict(
            diss_P_inst=prob_in(r_diss[2], W_S), diss_med_omRB=float(np.median(r_diss[3])), diss_med_Ntot=float(np.median(r_diss[2])),
            cons_P_inst=prob_in(r_cons[2], W_S), cons_med_omRB=float(np.median(r_cons[3])), cons_med_Ntot=float(np.median(r_cons[2])))
    summary['attractor_delta_prior'] = attr_out
    print(f"  Phase-prior diss: unif={attr_out['uniform']['diss_P_inst']:.3f}, sin2={attr_out['sin2']['diss_P_inst']:.3f}, gauss={attr_out['gauss_pi2_s0.3']['diss_P_inst']:.3f}", flush=True)
    print(f"  Phase-prior cons: unif={attr_out['uniform']['cons_P_inst']:.3f}, sin2={attr_out['sin2']['cons_P_inst']:.3f}, gauss={attr_out['gauss_pi2_s0.3']['cons_P_inst']:.3f} [{time.time()-t0:.1f}s]", flush=True)

    # ------------------------------------------------------------------
    # MODULE 7: Rigorous Convergence Suite
    # ------------------------------------------------------------------
    t0 = time.time()
    print("\n[7/7] Convergence suite (alpha_0, rtol, MC 1k->10k->40k)...", flush=True)
    a0_rows = []
    for a0 in [1e-15, 1e-17, 1e-19, 1e-21]:
        rho_a = a0 * lc.RHO_C; H0_a = math.sqrt(rho_a / 3.0)
        M_a = 120 if a0 > 1e-20 else 50
        d_a = rng.uniform(0.0, 2.0 * math.pi, M_a)
        r0 = lc.sample_iso_batch(d_a, rho_a, 0.0, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
        pos0 = r0[5] > 0
        def f_c(log1m):
            return float(np.median(lc.sample_iso_batch(d_a[:25], rho_a, 1.0 - 10.0**log1m, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)[3])) - 0.5
        log1m_c = float(brentq(f_c, -9.0, -0.5, xtol=1e-2))
        def f_d(loggm):
            return float(np.median(lc.sample_iso_batch(d_a[:25], rho_a, 0.0, 0.0, 2, 1.0, V0_S, pe_S, (10.0**loggm)*m_S, 1e-10)[3])) - 0.5
        loggm_c = float(brentq(f_d, -4.5, 0.3, xtol=1e-2))
        gm_c = 10.0 ** loggm_c
        def f_s(logs0):
            sf = 10.0 ** logs0
            sig0 = (sf / (1.0 - sf)) * (rho_a / 3.0)
            d12, d13 = lc.d_from_sigQ2(sig0, 0.0)
            return float(np.median(lc.sample_BI_batch(d_a[:25], rho_a, d12, d13, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)[4])) - 0.88
        logs0_c = float(brentq(f_s, -9.0, -0.5, xtol=1e-2))
        s0_c = 10.0 ** logs0_c
        a0_rows.append([f"{a0:.0e}", f"{np.mean(pos0):.3f}", f"{np.median(r0[2][pos0]):.3e}",
                        f"{10**log1m_c:.4e}", f"{gm_c:.4e}", f"{gm_c*m_S/H0_a:.3f}",
                        f"{s0_c:.4e}", f"{s0_c/a0:.3e}"])
        print(f"  alpha0={a0:.0e}: f+={np.mean(pos0):.2f} 1-omR0={10**log1m_c:.3e} Gamma/m={gm_c:.3e} (G/H0={gm_c*m_S/H0_a:.2f}) om_s0={s0_c:.3e} (s0/a0={s0_c/a0:.2e})", flush=True)
    write_csv('conv_alpha0.csv', ['alpha0','frac_pos_zero_rad','med_Ntot_pos_zero_rad','one_minus_omR0_omRB05','Gamma_over_m_omRB05','Gamma_over_H0_omRB05','om_sig0_omSB088','om_sig0_over_alpha0'], a0_rows)

    tol_rows = []
    d_test = 0.73
    amp_p = float(lc.invert_V_exact(rho0_17 * math.sin(d_test)**2, 1.0, 2, 1.0, V0_S))
    amp_dp = math.sqrt(2.0 * rho0_17) * math.cos(d_test)
    p_c_t = float(lc.invert_V_exact(1e-4 * rho0_17 * math.sin(d_test)**2, 1.0, 2, 1.0, V0_S))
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

    d_40k = rng.uniform(0.0, 2.0 * math.pi, 40000)
    s0_pk_s = summary['shear_BI']['staro']['x_peak']
    sig_pk_s = (s0_pk_s / (1.0 - s0_pk_s)) * (rho0_17 / 3.0)
    d12_pk, d13_pk = lc.d_from_sigQ2(sig_pk_s, 0.0)
    r_d40 = lc.sample_iso_batch(d_40k, rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10)
    r_c40 = lc.sample_iso_batch(d_40k[:20000], rho0_17, 1.0 - om1_s_pk, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
    r_s10 = lc.sample_BI_batch(d_40k[:10000], rho0_17, d12_pk, d13_pk, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
    mc_rows = []
    for M in [1000, 10000, 20000, 40000]:
        pd_i = prob_in(r_d40[2][:M], W_S); pd_p = prob_in(r_d40[2][:M], WP_S)
        sd_i = math.sqrt(pd_i * (1 - pd_i) / M)
        if M <= 20000:
            pc_i = prob_in(r_c40[2][:M], W_S); pc_p = prob_in(r_c40[2][:M], WP_S)
            sc_i = math.sqrt(pc_i * (1 - pc_i) / M)
            pc_s = f"{pc_i:.5f}"; sc_s = f"{sc_i:.5f}"; pcp_s = f"{pc_p:.5f}"
        else:
            pc_s = sc_s = pcp_s = "NA(20k)"
        if M <= 10000:
            ps_i = prob_in(r_s10[2][:M], W_S); ps_p = prob_in(r_s10[2][:M], WP_S)
            ss_i = math.sqrt(ps_i * (1 - ps_i) / M)
            ps_s = f"{ps_i:.5f}+-{ss_i:.5f}"; psp_s = f"{ps_p:.5f}"
        else:
            ps_s = psp_s = "NA(10k)"
        mc_rows.append([M, f"{pd_i:.5f}", f"{sd_i:.5f}", f"{pd_p:.5f}", pc_s, sc_s, pcp_s, ps_s, psp_s])
        print(f"  MC M={M:5d}: diss={pd_i:.4f}+-{sd_i:.4f} (P2s={pd_p:.4f}), cons={pc_s}+-{sc_s}, BI={ps_s}", flush=True)
    write_csv('conv_mc.csv', ['M','diss_P_inst','diss_se','diss_P_planck','cons_P_inst','cons_se','cons_P_planck','BI_P_inst_se','BI_P_planck'], mc_rows)
    summary['peak_conv_staro'] = dict(
        diss_gm=gm_s_pk, diss_P_inst_40k=prob_in(r_d40[2], W_S), diss_P_planck_40k=prob_in(r_d40[2], WP_S),
        diss_med_omRB=float(np.median(r_d40[3])), diss_std_omRB=float(np.std(r_d40[3])),
        cons_1m_omR0=om1_s_pk, cons_P_inst_20k=prob_in(r_c40[2], W_S), cons_P_planck_20k=prob_in(r_c40[2], WP_S),
        cons_med_omRB=float(np.median(r_c40[3])),
        BI_om_s0=s0_pk_s, BI_P_inst_10k=prob_in(r_s10[2], W_S), BI_P_planck_10k=prob_in(r_s10[2], WP_S),
        BI_med_omSB=float(np.median(r_s10[4])))
    print(f"  [7/7 done in {time.time()-t0:.1f}s]", flush=True)

    summary['runtime_part2_sec'] = time.time() - t_all
    with open(os.path.join(OUT_DIR, 'results.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"\nPART 2 DONE in {summary['runtime_part2_sec']:.1f}s -> {OUT_DIR}/results.json", flush=True)

if __name__ == '__main__':
    main()
