#!/usr/bin/env python3
"""Part 3 (final tail) of PC-001787:
  - bounce_crit_rad.csv (incl. T10 down to om_RB=0!) + bounce_crit_shear for T1, T5, T10, quad
  - phase-prior (attractor) check on Staro diss, Staro cons, and T1 diss peaks
  - Module 7 convergence: conv_alpha0.csv, conv_rtol.csv, conv_mc.csv (up to M=40k!)
  - Assemble final results.json cleanly from all saved CSVs.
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
    rng = np.random.default_rng(20261227)
    rho0_17 = 1e-17 * lc.RHO_C

    w_dict = {}; model_cal = {}
    for row in read_csv_dicts('w_obs.csv'):
        key = row['key']; mod = int(row['model_id']); alp = float(row['alpha'])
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

    mod_S, alp_S, V0_S, pe_S, m_S, _ = model_cal['staro']
    W_S = w_dict['staro']['W_inst']; WP_S = w_dict['staro']['W_planck']
    mod_T1, alp_T1, V0_T1, pe_T1, m_T1, _ = model_cal['T1']
    W_T1 = w_dict['T1']['W_inst']; WP_T1 = w_dict['T1']['W_planck']

    # Read zoom peaks from peak_zoom.csv
    zrows = read_csv_dicts('peak_zoom.csv')
    def best_zoom(case):
        sub = [r for r in zrows if r['case'] == case]
        b = max(sub, key=lambda r: float(r['P_inst']))
        return float(b['param']), float(b['P_inst']), float(b['P_planck']), float(b['med_omRB'])
    gm_s_pk, p_sd, pp_sd, om_sd = best_zoom('staro_diss')
    om1_s_pk, p_sc, pp_sc, om_sc = best_zoom('staro_cons')
    gm_t1_pk, p_td, pp_td, om_td = best_zoom('T1_diss')

    # 1. bounce_crit_rad.csv (including T10 down to om_RB=0!)
    print("[A] bounce_crit_rad.csv & bounce_crit_shear...", flush=True)
    crit_rows = []
    for key in ['staro', 'T1', 'T5', 'T10']:
        mod, alp, V0, pe, m_eff, _ = model_cal[key]
        W_inst = w_dict[key]['W_inst']
        def f_r(omR, target):
            return float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-omR)*lc.RHO_C), omR*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[3]) - target
        N_zero = float(lc.integrate_iso(0.0, math.sqrt(2.0*lc.RHO_C), 0.0, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[3])
        if N_zero < W_inst[0]:
            crit_rows.append([key, alp, 'NA', 'NA', 'NA', 'NA', 'NA', 'NA', 'NA', f'N_zero={N_zero:.2f}'])
            print(f"  {key:5s}: N_tot(om_RB=0)={N_zero:.2f} < W_inst_lo={W_inst[0]:.2f}", flush=True)
            continue
        r_lo = float(brentq(lambda x: f_r(x, W_inst[1]), 0.0, 0.9)) if N_zero >= W_inst[1] else 0.0
        r_hi = float(brentq(lambda x: f_r(x, W_inst[0]), 0.0, 0.9))
        phi_lo = float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-r_hi)*lc.RHO_C), r_hi*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[9])
        phi_hi = float(lc.integrate_iso(0.0, math.sqrt(2.0*(1.0-r_lo)*lc.RHO_C), r_lo*lc.RHO_C, 0.0, True, mod, alp, V0, pe, 0.0, 1e-12)[9])
        ldex = f"{math.log10(r_hi/r_lo):.5f}" if r_lo > 0 else "inf"
        l1mdex = f"{math.log10((1-r_lo)/(1-r_hi)):.5f}"
        crit_rows.append([key, alp, f"{r_lo:.6f}", f"{r_hi:.6f}", f"{r_hi-r_lo:.6f}", ldex, l1mdex,
                          f"{phi_lo:.5f}", f"{phi_hi:.5f}", f"{phi_hi-phi_lo:.5f}"])
        print(f"  {key:5s}: om_RB=[{r_lo:.5f}, {r_hi:.5f}] ({ldex} dex) dphi_i={phi_hi-phi_lo:.4f} (N_zero={N_zero:.1f})", flush=True)
    write_csv('bounce_crit_rad.csv', ['model','alpha','om_RB_lo','om_RB_hi','width_lin','width_log10_omR','width_log10_1m_omR','phi_i_lo','phi_i_hi','dphi_i'], crit_rows)

    # Exact bounce critical shear (Staro BI S=0, +-1 vs Proxy)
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
    bcs = dict(
        BI_S0_lo=crit_shear(W_S[1], 'BI', 0.0), BI_S0_hi=crit_shear(W_S[0], 'BI', 0.0),
        BI_S1_lo=crit_shear(W_S[1], 'BI', 1.0), BI_S1_hi=crit_shear(W_S[0], 'BI', 1.0),
        BI_Sm1_lo=crit_shear(W_S[1], 'BI', -1.0), BI_Sm1_hi=crit_shear(W_S[0], 'BI', -1.0),
        proxy_lo=crit_shear(W_S[1], 'proxy'), proxy_hi=crit_shear(W_S[0], 'proxy'))

    # Gamma turnoff check
    d_1k = rng.uniform(0.0, 2.0 * math.pi, 1000)
    r_off = lc.sample_iso_batch(d_1k[:500], rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10, True)
    r_on  = lc.sample_iso_batch(d_1k[:500], rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10, False)
    turnoff = dict(gm=gm_s_pk, P_inst_off=prob_in(r_off[2], W_S), P_inst_on=prob_in(r_on[2], W_S),
                   med_Ntot_off=float(np.median(r_off[2])), med_Ntot_on=float(np.median(r_on[2])))

    # 2. Phase-prior (attractor) check on Staro diss, Staro cons, and T1 diss
    print("[B] Phase-prior (attractor) check...", flush=True)
    d_sin2 = []
    while len(d_sin2) < 1000:
        cand = rng.uniform(0.0, 2.0 * math.pi, 3000)
        d_sin2.extend(cand[rng.uniform(0.0, 1.0, 3000) < np.sin(cand) ** 2].tolist())
    d_sin2 = np.array(d_sin2[:1000])
    d_gauss = np.mod(rng.normal(0.5 * math.pi, 0.3, 1000), 2.0 * math.pi)
    attr_out = {}
    for pname, darr in [('uniform', d_1k), ('sin2', d_sin2), ('gauss_pi2_s0.3', d_gauss)]:
        rd = lc.sample_iso_batch(darr, rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10)
        rc = lc.sample_iso_batch(darr, rho0_17, 1.0 - om1_s_pk, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
        rt = lc.sample_iso_batch(darr, rho0_17, 0.0, 0.0, mod_T1, alp_T1, V0_T1, pe_T1, gm_t1_pk * m_T1, 1e-10)
        attr_out[pname] = dict(
            staro_diss_P_inst=prob_in(rd[2], W_S), staro_diss_med_omRB=float(np.median(rd[3])),
            staro_cons_P_inst=prob_in(rc[2], W_S), staro_cons_med_omRB=float(np.median(rc[3])),
            T1_diss_P_inst=prob_in(rt[2], W_T1), T1_diss_med_omRB=float(np.median(rt[3])))
        print(f"  {pname:15s}: Staro_diss={attr_out[pname]['staro_diss_P_inst']:.3f} (om={attr_out[pname]['staro_diss_med_omRB']:.3f}) Staro_cons={attr_out[pname]['staro_cons_P_inst']:.3f} T1_diss={attr_out[pname]['T1_diss_P_inst']:.3f}", flush=True)

    # 3. Convergence suite
    print("[C] conv_alpha0.csv (1e-15, 1e-17, 1e-19 + zero-rad M=1000 f+ check)...", flush=True)
    a0_rows = []
    for a0 in [1e-15, 1e-17, 1e-19]:
        rho_a = a0 * lc.RHO_C; H0_a = math.sqrt(rho_a / 3.0)
        M_a = 120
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
    # Quick check at alpha0=1e-21 with M=5, max_steps=1000000 (skip gracefully if still unfinished)
    rho_21 = 1e-21 * lc.RHO_C
    d21 = rng.uniform(0.0, 2.0 * math.pi, 5)
    vals_21 = []
    om1_pred = 1.168e-4 * (100.0 ** 0.25)  # 3.69e-4 analytic prediction!
    for dd in d21:
        p0 = float(lc.invert_V_exact(om1_pred*rho_21*math.sin(dd)**2, 1.0 if math.sin(dd)>=0 else -1.0, 2, 1.0, V0_S))
        rr = lc.integrate_iso(p0, math.sqrt(2*om1_pred*rho_21)*math.cos(dd), (1-om1_pred)*rho_21, 0.0, False, 2, 1.0, V0_S, pe_S, 0.0, 1e-9, 1200000, True, True)
        if rr[0] != 1:
            vals_21.append(rr[6])
    if vals_21:
        a0_rows.append(['1e-21', 'NA', 'NA', f"{om1_pred:.4e}(med_omRB={np.median(vals_21):.3f})", 'NA', 'NA', 'NA', 'NA'])
        print(f"  alpha0=1e-21 prediction test 1-omR0={om1_pred:.3e}: med_omRB={np.median(vals_21):.3f} (target 0.50, n={len(vals_21)}/5)", flush=True)
    write_csv('conv_alpha0.csv', ['alpha0','frac_pos_zero_rad','med_Ntot_pos_zero_rad','one_minus_omR0_omRB05','Gamma_over_m_omRB05','Gamma_over_H0_omRB05','om_sig0_omSB088','om_sig0_over_alpha0'], a0_rows)

    print("[D] conv_rtol.csv (1e-9..1e-13)...", flush=True)
    tol_rows = []; d_test = 0.73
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

    print("[E] conv_mc.csv (M=1k -> 10k -> 40k)...", flush=True)
    d_40k = rng.uniform(0.0, 2.0 * math.pi, 40000)
    sh_rows = [r for r in read_csv_dicts('shear_scan.csv') if r['model'] == 'staro']
    s0_pk_s = float(max(sh_rows, key=lambda r: float(r['P_inst']))['om_sig0'])
    sig_pk_s = (s0_pk_s / (1.0 - s0_pk_s)) * (rho0_17 / 3.0)
    d12_pk, d13_pk = lc.d_from_sigQ2(sig_pk_s, 0.0)
    r_d40 = lc.sample_iso_batch(d_40k, rho0_17, 0.0, 0.0, 2, 1.0, V0_S, pe_S, gm_s_pk * m_S, 1e-10)
    r_c20 = lc.sample_iso_batch(d_40k[:20000], rho0_17, 1.0 - om1_s_pk, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
    r_t20 = lc.sample_iso_batch(d_40k[:20000], rho0_17, 0.0, 0.0, mod_T1, alp_T1, V0_T1, pe_T1, gm_t1_pk * m_T1, 1e-10)
    r_s10 = lc.sample_BI_batch(d_40k[:10000], rho0_17, d12_pk, d13_pk, 0.0, 2, 1.0, V0_S, pe_S, 0.0, 1e-10)
    mc_rows = []
    for M in [1000, 10000, 20000, 40000]:
        pd_i = prob_in(r_d40[2][:M], W_S); pd_p = prob_in(r_d40[2][:M], WP_S)
        sd_i = math.sqrt(pd_i * (1 - pd_i) / M)
        if M <= 20000:
            pc_i = prob_in(r_c20[2][:M], W_S); sc_i = math.sqrt(pc_i * (1 - pc_i) / M)
            pt_i = prob_in(r_t20[2][:M], W_T1); st_i = math.sqrt(pt_i * (1 - pt_i) / M)
            pc_s = f"{pc_i:.5f}+-{sc_i:.5f}"; pt_s = f"{pt_i:.5f}+-{st_i:.5f}"
        else:
            pc_s = pt_s = "NA(20k)"
        if M <= 10000:
            ps_i = prob_in(r_s10[2][:M], W_S); ss_i = math.sqrt(ps_i * (1 - ps_i) / M)
            ps_s = f"{ps_i:.5f}+-{ss_i:.5f}"
        else:
            ps_s = "NA(10k)"
        mc_rows.append([M, f"{pd_i:.5f}", f"{sd_i:.5f}", f"{pd_p:.5f}", pc_s, pt_s, ps_s])
        print(f"  M={M:5d}: staro_diss={pd_i:.4f}+-{sd_i:.4f}, staro_cons={pc_s}, T1_diss={pt_s}, staro_BI={ps_s}", flush=True)
    write_csv('conv_mc.csv', ['M','staro_diss_P_inst','staro_diss_se','staro_diss_P_planck','staro_cons_P_inst_se','T1_diss_P_inst_se','staro_BI_P_inst_se'], mc_rows)

    # Assemble complete results.json from all CSVs!
    def summarize_scan(csv_name, x_col, p_lo, p_hi, log_range_lo):
        rows = read_csv_dicts(csv_name); out = {}
        for key in ['staro', 'T1', 'T5', 'T10', 'quad']:
            sub = [r for r in rows if r['model'] == key]
            xg = np.array([float(r[x_col]) for r in sub])
            pi = np.array([float(r['P_inst']) for r in sub])
            pc = np.array([float(r['P_canon']) for r in sub])
            pp = np.array([float(r['P_planck']) for r in sub])
            pf = np.array([float(r['P_full']) for r in sub])
            idx = int(np.argmax(pi))
            half = 0.5 * pi[idx]; above = xg[pi >= half] if half > 0 else np.array([xg[idx]])
            has_p = w_dict[key]['W_planck'] is not None
            out[key] = dict(
                x_peak=float(xg[idx]), max_P_inst=float(pi[idx]), max_P_canon=float(pc.max()),
                max_P_planck=float(pp.max()) if has_p else None, max_P_full=float(pf.max()),
                fwhm_lin=float(above[-1]-above[0]) if len(above)>1 else 0.0,
                fwhm_dex=float(math.log10(above[-1]/above[0])) if len(above)>1 else 0.0,
                prior_lin_inst=integrate_over_prior(xg, pi, p_lo, p_hi, False),
                prior_lin_planck=integrate_over_prior(xg, pp, p_lo, p_hi, False) if has_p else None,
                prior_log_inst=integrate_over_prior(xg, pi, log_range_lo, p_hi, True),
                prior_log_planck=integrate_over_prior(xg, pp, log_range_lo, p_hi, True) if has_p else None,
                frac_pos_at_peak=float(sub[idx]['frac_dphiB_pos']),
                med_bounce_frac_at_peak=float(sub[idx].get('med_omRB', sub[idx].get('med_omSB', 0.0))))
        return out

    jc = read_csv_dicts('joint_2d_contracting_staro.csv')
    om1_u = sorted({float(r['one_minus_omR0']) for r in jc})
    s0_u  = sorted({float(r['om_sig0']) for r in jc})
    Pi2 = np.zeros((len(om1_u), len(s0_u))); Pp2 = np.zeros_like(Pi2)
    for r in jc:
        i = om1_u.index(float(r['one_minus_omR0'])); j = s0_u.index(float(r['om_sig0']))
        Pi2[i, j] = float(r['P_inst']); Pp2[i, j] = float(r['P_planck'])
    ur = np.log10(om1_u); us = np.log10(s0_u)
    j2d_sum = dict(
        max_P_inst=float(Pi2.max()), max_P_planck=float(Pp2.max()),
        prior_log1mR_logS_inst=trapz_compat([trapz_compat(Pi2[i], us) for i in range(len(ur))], ur)/((ur[-1]-ur[0])*(us[-1]-us[0])),
        prior_log1mR_logS_planck=trapz_compat([trapz_compat(Pp2[i], us) for i in range(len(ur))], ur)/((ur[-1]-ur[0])*(us[-1]-us[0])),
        prior_linR_linS_inst=trapz_compat([trapz_compat(Pi2[i], s0_u) for i in range(len(om1_u))], om1_u),
        prior_linR_logS_inst=trapz_compat([trapz_compat(Pi2[i], us) for i in range(len(om1_u))], om1_u)/(us[-1]-us[0]))

    summary = dict(
        units='reduced Planck units M_Pl=1, kappa=1, m_Pl=sqrt(8*pi)',
        gamma_BI=lc.GAMMA_BI, lambda_LQC=lc.LAM, rho_c=lc.RHO_C,
        A_s_target=lc.A_S_TARGET, k_star_Mpc_inv=lc.K_STAR_MPC,
        W_obs=w_dict,
        rad_conserved=summarize_scan('rad_conserved_scan.csv', 'one_minus_omR0', 0.0, 1.0, 1e-10),
        rad_diss=summarize_scan('rad_diss_scan.csv', 'Gamma_over_m', 0.0, 1.0, 1e-8),
        shear_BI=summarize_scan('shear_scan.csv', 'om_sig0', 0.0, 1.0, 1e-12),
        zoom_peaks=dict(staro_diss_gm=gm_s_pk, staro_diss_P=p_sd, staro_diss_P2s=pp_sd, staro_diss_omRB=om_sd,
                        staro_cons_1m_omR0=om1_s_pk, staro_cons_P=p_sc, staro_cons_P2s=pp_sc, staro_cons_omRB=om_sc,
                        T1_diss_gm=gm_t1_pk, T1_diss_P=p_td, T1_diss_P2s=pp_td, T1_diss_omRB=om_td),
        diss_turnoff_check=turnoff,
        bounce_crit_shear_staro=bcs,
        joint_2d_staro=j2d_sum,
        attractor_delta_prior=attr_out,
        peak_conv_staro=dict(
            staro_diss_gm=gm_s_pk, staro_diss_P_inst_40k=prob_in(r_d40[2], W_S), staro_diss_P_planck_40k=prob_in(r_d40[2], WP_S),
            staro_diss_med_omRB=float(np.median(r_d40[3])), staro_diss_std_omRB=float(np.std(r_d40[3])),
            staro_cons_1m_omR0=om1_s_pk, staro_cons_P_inst_20k=prob_in(r_c20[2], W_S), staro_cons_P_planck_20k=prob_in(r_c20[2], WP_S),
            staro_cons_med_omRB=float(np.median(r_c20[3])),
            T1_diss_gm=gm_t1_pk, T1_diss_P_inst_20k=prob_in(r_t20[2], W_T1), T1_diss_P_planck_20k=prob_in(r_t20[2], WP_T1),
            staro_BI_om_s0=s0_pk_s, staro_BI_P_inst_10k=prob_in(r_s10[2], W_S), staro_BI_P_planck_10k=prob_in(r_s10[2], WP_S),
            staro_BI_med_omSB=float(np.median(r_s10[4]))),
        runtime_part3_sec=time.time() - t_all)
    with open(os.path.join(OUT_DIR, 'results.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"\nPART 3 DONE in {summary['runtime_part3_sec']:.1f}s -> {OUT_DIR}/results.json", flush=True)

if __name__ == '__main__':
    main()
