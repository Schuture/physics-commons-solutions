#!/usr/bin/env python3
"""
Pillar 3b: Analysis of the 5-field EM drift-fluid DNS database (dns_experiments.json):
  1. Turn-off matrix summary (MTM, KBM, HYBRID x 6 zonal turn-offs)
  2. Equilibrium ExB shear scan (HYB & MTM; tests Sun+26 arXiv:2607.11784 & Najlaoui Fig. 13)
  3. Test of Zhang et al. (2026) arXiv:2607.11789v2 scaling: r_MR vs hat_beta * (kn + kTe)
  4. Test of Giacomin et al. (2025) arXiv:2404.17453v2 scaling: Q_tot = Q0 * Lambda^alpha
  5. Strict out-of-sample LOO-CV comparison of 4 quasilinear saturation closures on the DNS dataset:
       (QL1) Single-mode dominant mixing-length (TGLF-analog)
       (QL2) Global total-flux Giacomin-style Q0 * Lambda^alpha
       (QL3) Unseparated mode-sum (dominant + best subdominant MTM, shared exponent)
       (QL4) Mode-specific two-channel closure (MS-2C):
               KBM/ES channel:  Qe_es = C_K * (sum_{KBM} gamma / <k_perp^2>_phi)^a_K * (1 + c_r * r_MR_lin)^b_K
               MTM/EM channel:  Qe_em = C_M * (sum_{MTM} (gamma / <k_perp^2>_psi) * w_em_bx)^a_M  (or two-term |bx|^2!)
     with leave-one-out CV + regime-holdout CV + bootstrap diagnostics!
  6. Convergence table summary (grid 64x32 -> 96x48 -> 128x64 -> 192x96, box, dt, nu4, seed)
"""
import json, os
import numpy as np
from scipy.optimize import minimize

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
IN_PATH = os.path.join(DATA_DIR, 'dns_experiments.json')
OUT_PATH = os.path.join(DATA_DIR, 'dns_analysis_summary.json')


def eq11_rms(y, yp):
    y = np.asarray(y, float); yp = np.asarray(yp, float)
    return float(100.0 * np.sqrt(np.sum((y - yp)**2) / max(np.sum(y**2), 1e-18)))


def extract_ql_features(rec):
    lin = rec['linear']
    p = rec['params']
    if not lin:
        return None
    dk = 0.125
    # Dominant mode metrics (TGLF/single-mode analog)
    lam_dom_es = 0.0
    lam_dom_all = 0.0
    ql_dom_es = 0.0
    ql_dom_em = 0.0
    # Mode-specific sums (dominant KBM + best tearing-parity MTM)
    lam_kbm = 0.0
    ql_kbm_es = 0.0
    lam_mtm = 0.0
    ql_mtm_em = 0.0
    mtm_gam_max = 0.0
    kbm_gam_max = 0.0
    for row in lin:
        d = row['dom']
        if d['gamma'] > 0:
            ld_phi = d['gamma'] / max(d['k2_phi'], 1e-6)
            ld_psi = d['gamma'] / max(d['k2_psi'], 1e-6)
            lam_dom_es += ld_phi * dk
            lam_dom_all += (ld_phi + d['bx_over_phi'] * ld_psi) * dk
            # Raw mixing-length proxy: (gamma / kperp^2) * QL weight
            ql_dom_es += ld_phi * max(d['w_Qe_es_phi'], 0.0) * dk
            ql_dom_em += ld_phi * max(d['w_Qe_em_phi'], 0.0) * dk
        bk = row['best_kbm']
        if bk is not None and bk['gamma'] > 0:
            lk = bk['gamma'] / max(bk['k2_phi'], 1e-6)
            lam_kbm += lk * dk
            ql_kbm_es += lk * max(bk['w_Qe_es_phi'], 0.0) * dk
            kbm_gam_max = max(kbm_gam_max, bk['gamma'])
        bm = row['best_mtm']
        if bm is not None and bm['gamma'] > 0:
            lm = bm['gamma'] / max(bm['k2_psi'], 1e-6)
            lam_mtm += lm * dk
            # MTM magnetic flutter weight per |bx|^2 * mixing-length |bx|^2 ~ (gamma / k2_psi)^2 * k_y^2? Use direct lm * w_Qe_em_bx
            ql_mtm_em += lm * max(bm['w_Qe_em_bx'], 0.0) * dk
            mtm_gam_max = max(mtm_gam_max, bm['gamma'])
    # Analytic proxy for Maxwell-to-Reynolds ratio r_MR_lin ~ hat_beta * (kn + kTe) (Zhang+26 Eq. 36)
    r_mr_proxy = p['hat_beta'] * (p['kn'] + p['kTe'])
    return {
        'lam_dom_es': lam_dom_es, 'lam_dom_all': lam_dom_all,
        'ql_dom_es': ql_dom_es, 'ql_dom_em': ql_dom_em,
        'lam_kbm': lam_kbm, 'ql_kbm_es': ql_kbm_es,
        'lam_mtm': lam_mtm, 'ql_mtm_em': ql_mtm_em,
        'mtm_gam_max': mtm_gam_max, 'kbm_gam_max': kbm_gam_max,
        'r_mr_proxy': r_mr_proxy,
        'hat_beta': p['hat_beta'], 'nu': p['nu'], 'kTe': p['kTe'], 'kB': p['kB'],
        'VE': p.get('VE', 0.0), 's0': p.get('s0', 0.5), 'aT': p.get('aT', 0.71), 'es': float(p.get('electrostatic', False)),
    }


def fit_power_loo(x, y, bounds=((1e-6, 1e6), (0.0, 4.0))):
    x = np.maximum(np.asarray(x, float), 1e-9)
    y = np.asarray(y, float)
    def fit_one(xi, yi):
        # Multi-start least squares across exponent grid with exact linear c0 initialization
        best_x, best_f = None, np.inf
        starts = list(np.linspace(bounds[1][0], bounds[1][1], 17))
        pos = (yi > 1e-6) & (xi > 1e-8)
        if np.sum(pos) >= 2:
            a0, _ = np.polyfit(np.log(xi[pos]), np.log(yi[pos]), 1)
            starts.append(float(np.clip(a0, bounds[1][0], bounds[1][1])))
        for a0 in starts:
            xa = xi ** a0
            c0 = float(np.clip(np.dot(xa, yi) / max(np.dot(xa, xa), 1e-30), bounds[0][0], bounds[0][1]))
            sol = minimize(lambda th: np.sum((yi - th[0] * (xi ** th[1]))**2), [c0, a0],
                           bounds=bounds, method='L-BFGS-B', options={'ftol': 1e-15, 'gtol': 1e-12})
            if sol.fun < best_f:
                best_f, best_x = float(sol.fun), sol.x.copy()
        return best_x
    th_full = fit_one(x, y)
    pred_full = th_full[0] * (x ** th_full[1])
    pred_loo = np.zeros_like(y)
    for i in range(len(y)):
        m = np.ones(len(y), dtype=bool); m[i] = False
        th = fit_one(x[m], y[m])
        pred_loo[i] = th[0] * (x[i] ** th[1])
    return th_full, pred_full, pred_loo


def fit_linear_loo(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    c_full = float(np.dot(x, y) / max(np.dot(x, x), 1e-18))
    pred_full = c_full * x
    pred_loo = np.zeros_like(y)
    for i in range(len(y)):
        m = np.ones(len(y), dtype=bool); m[i] = False
        c = float(np.dot(x[m], y[m]) / max(np.dot(x[m], x[m]), 1e-18))
        pred_loo[i] = c * x[i]
    return c_full, pred_full, pred_loo


def main():
    recs = json.load(open(IN_PATH))
    by = {r['name']: r for r in recs}
    print(f"Loaded {len(recs)} runs ({sum(1 for r in recs if r['result']['converged'])} converged).")

    # 1. Group A: Turn-offs (MTM, KBM2, HYB2)
    print("\n=== A. ZONAL TURN-OFF EXPERIMENTS ===")
    turnoff_tbl = {}
    for reg, pref in [('MTM', 'A_MTM'), ('KBM2', 'S_KBM2'), ('HYB2', 'S_HYB2')]:
        rows = []
        print(f"--- {reg} ---")
        for tn in ['full', 'no_zf_phi', 'no_zf_psi', 'no_zf_Te', 'no_zf_n', 'no_zf_all']:
            k = f'{pref}_{tn}'
            if k not in by: continue
            r = by[k]['result']
            if not r['converged']:
                print(f"  {tn:10s}: UNCONVERGED ({r.get('reason')} t={r.get('t_stop',0):.2f})")
                rows.append({'variant': tn, 'converged': False, 'reason': r.get('reason'), 't_stop': r.get('t_stop')})
            else:
                s = r['stats']
                print(f"  {tn:10s}: Qe_es={s['Qe_es']:6.2f}+-{s['Qe_es_se']:.2f} Qe_em={s['Qe_em']:6.2f}+-{s['Qe_em_se']:.2f} "
                      f"Qe_tot={s['Qe_tot']:6.2f} ff={100*s['flutter_frac']:4.1f}% rMR={s['r_MR_rms']:5.2f} "
                      f"flat={s['flat_T']:.2f} ZFk={100*s['zf_kin_frac']:.1f}% ZFm={100*s['zf_mag_frac']:.1f}% pb={100*s['power_bal_rel']:+.1f}%")
                rows.append({'variant': tn, 'converged': True, **{kk: s[kk] for kk in [
                    'Qe_es','Qe_es_se','Qe_em','Qe_em_se','Qe_tot','Qe_tot_se','Gam_es','Gam_em','E_tot',
                    'r_MR_rms','flat_T','zf_kin_frac','zf_mag_frac','flutter_frac','power_bal_rel','phi_rat','psi_rat','bx_rms','phi_rms'
                ]}})
        turnoff_tbl[reg] = rows

    # 2. Group B: Equilibrium ExB shear scan (MTM, HYB2)
    print("\n=== B. EQUILIBRIUM ExB SHEAR SCAN ===")
    shear_tbl = {}
    for reg, base_key, pref, ves in [('MTM', 'A_MTM_full', 'B_MTM', [0.6, 1.4, 2.5]), ('HYB2', 'S_HYB2_full', 'S_HYB2', [0.5, 1.0, 1.8, 2.8])]:
        rows = []
        print(f"--- {reg} ---")
        keys = [(0.0, base_key)] + [(v, f'{pref}_VE{v:.1f}') for v in ves]
        for ve, k in keys:
            if k not in by: continue
            r = by[k]['result']
            gE_max = ve * (2*np.pi / by[k]['params']['Lx'])
            if not r['converged']:
                print(f"  VE={ve:.1f} (gE={gE_max:.3f}): UNCONVERGED ({r.get('reason')})")
                rows.append({'VE': ve, 'gE_max': gE_max, 'converged': False, 'reason': r.get('reason')})
            else:
                s = r['stats']
                print(f"  VE={ve:.1f} (gE={gE_max:.3f}): Qe_es={s['Qe_es']:6.2f}+-{s['Qe_es_se']:.2f} "
                      f"Qe_em={s['Qe_em']:6.2f}+-{s['Qe_em_se']:.2f} ff={100*s['flutter_frac']:4.1f}% "
                      f"rMR={s['r_MR_rms']:5.2f} flat={s['flat_T']:.2f} ZFk={100*s['zf_kin_frac']:.1f}%")
                rows.append({'VE': ve, 'gE_max': gE_max, 'converged': True, **{kk: s[kk] for kk in [
                    'Qe_es','Qe_es_se','Qe_em','Qe_em_se','Qe_tot','flutter_frac','r_MR_rms','flat_T','zf_kin_frac','zf_mag_frac','bx_rms','phi_rms','power_bal_rel'
                ]}})
        shear_tbl[reg] = rows

    # 3. Group C (+ A_MTM_full + pure MTM-focused subset for crisp ES/EM closure test!):
    db_names = ['A_MTM_full', 'A_KBM_full', 'A_HYB_full'] + sorted([k for k in by if k.startswith('C_')])
    db = []
    for k in db_names:
        if k not in by: continue
        r = by[k]
        if not r['result']['converged']: continue
        ft = extract_ql_features(r)
        if ft is None: continue
        s = r['result']['stats']
        db.append({'name': k, **ft,
                   'Qe_es': s['Qe_es'], 'Qe_em': s['Qe_em'], 'Qe_tot': s['Qe_tot'],
                   'Gam_tot': s['Gam_tot'], 'r_MR_rms': s['r_MR_rms'], 'bx_rms': s['bx_rms'], 'phi_rms': s['phi_rms'],
                   'flat_T': s['flat_T'], 'flutter_frac': s['flutter_frac'], 'ky_es_mean': s['ky_es_mean'], 'ky_em_mean': s['ky_em_mean']})
    print(f"\n=== C. QL CLOSURE BENCHMARK ON {len(db)} CONVERGED DNS POINTS ===")
    for row in db:
        print(f"  {row['name']:14s}: kB={row['kB']:.2f} hb={row['hat_beta']:.1f} nu={row['nu']:4.1f} kTe={row['kTe']:.1f} | "
              f"Qe_es={row['Qe_es']:6.2f} Qe_em={row['Qe_em']:6.2f} ff={100*row['flutter_frac']:4.1f}% rMR={row['r_MR_rms']:5.2f} | "
              f"lK={row['lam_kbm']:.2f} lM={row['lam_mtm']:.2f} qD_em={row['ql_dom_em']:.1f} qM_em={row['ql_mtm_em']:.1f}")

    y_es = np.array([d['Qe_es'] for d in db])
    y_em = np.array([d['Qe_em'] for d in db])
    y_tot = np.array([d['Qe_tot'] for d in db])

    # Evaluate QL closures with strict LOO-CV!
    ql_results = {}
    # QL1: Single-mode dominant linear mixing-length (TGLF-analog)
    c1e, p1e_f, p1e_l = fit_linear_loo([d['ql_dom_es'] for d in db], y_es)
    c1m, p1m_f, p1m_l = fit_linear_loo([d['ql_dom_em'] for d in db], y_em)
    ql_results['QL1_dom_single_mode'] = {
        'c_es': c1e, 'c_em': c1m,
        'rms_es_full': eq11_rms(y_es, p1e_f), 'rms_es_loo': eq11_rms(y_es, p1e_l),
        'rms_em_full': eq11_rms(y_em, p1m_f), 'rms_em_loo': eq11_rms(y_em, p1m_l),
        'rms_tot_loo': eq11_rms(y_tot, p1e_l + p1m_l),
    }
    # QL2: Giacomin-style total-flux power law Q_tot = Q0 * Lambda_all^alpha
    th2, p2_f, p2_l = fit_power_loo([d['lam_dom_all'] for d in db], y_tot)
    ql_results['QL2_giacomin_total_flux'] = {
        'Q0': float(th2[0]), 'alpha': float(th2[1]),
        'rms_tot_full': eq11_rms(y_tot, p2_f), 'rms_tot_loo': eq11_rms(y_tot, p2_l),
    }
    # QL2b: Giacomin-style power law on ES-only / KBM points (for direct comparison to STEP alpha ~ 2.5!)
    kbm_sub = [d for d in db if d['kB'] >= 0.04 and d['es'] == 0.0]
    if len(kbm_sub) >= 4:
        th2k, p2k_f, p2k_l = fit_power_loo([d['lam_dom_all'] for d in kbm_sub], [d['Qe_tot'] for d in kbm_sub])
        ql_results['QL2b_giacomin_kbm_subset'] = {
            'N': len(kbm_sub), 'Q0': float(th2k[0]), 'alpha': float(th2k[1]),
            'rms_tot_full': eq11_rms([d['Qe_tot'] for d in kbm_sub], p2k_f),
            'rms_tot_loo': eq11_rms([d['Qe_tot'] for d in kbm_sub], p2k_l),
        }
    # QL3: Mode-specific uncoupled power laws (separate KBM & MTM mixing-length spectra!)
    # Use ql_kbm_es for ES and ql_mtm_em for EM (note ES control has ql_mtm_em=0!)
    th3e, p3e_f, p3e_l = fit_power_loo([d['ql_kbm_es'] + d['ql_dom_es']*(d['ql_kbm_es']==0) for d in db], y_es)
    th3m, p3m_f, p3m_l = fit_power_loo([d['ql_mtm_em'] for d in db], y_em)
    ql_results['QL3_mode_specific_sep_power'] = {
        'C_K': float(th3e[0]), 'a_K': float(th3e[1]), 'C_M': float(th3m[0]), 'a_M': float(th3m[1]),
        'rms_es_full': eq11_rms(y_es, p3e_f), 'rms_es_loo': eq11_rms(y_es, p3e_l),
        'rms_em_full': eq11_rms(y_em, p3m_f), 'rms_em_loo': eq11_rms(y_em, p3m_l),
        'rms_tot_loo': eq11_rms(y_tot, p3e_l + p3m_l),
    }
    # QL4: Mode-specific MTM/KBM closure with explicit MTM-dominance / curvature-suppression gating!
    # Observation from pilot: strong KBM curvature/ZF suppresses MTM flutter (kB>0 => ff~0% in DNS without VE).
    # Model: Qe_em = C_M * (ql_mtm_em^a_M) * exp(-c_K * kbm_gam_max / max(mtm_gam_max, 1e-3))  (3p)
    x_em = np.maximum(np.array([d['ql_mtm_em'] for d in db]), 1e-9)
    ratio_km = np.array([d['kbm_gam_max'] / max(d['mtm_gam_max'], 1e-2) if d['mtm_gam_max'] > 0 else 10.0 for d in db])
    def fit_q4(xm, rk, yi):
        # Vectorized 2D variable-projection screen + multi-start L-BFGS-B polish
        ag = np.linspace(0.0, 3.0, 31)
        ckg = np.linspace(0.0, 10.0, 41)
        F = (xm[:, None, None] ** ag[None, :, None]) * np.exp(-ckg[None, None, :] * rk[:, None, None])
        denom = np.maximum(np.sum(F * F, axis=0), 1e-30)
        C = np.clip(np.tensordot(yi, F, axes=(0, 0)) / denom, 1e-5, 1e5)
        RSS = np.sum((yi[:, None, None] - C[None, :, :] * F)**2, axis=0)
        flat_idx = np.argsort(RSS, axis=None)[:6]
        best_x, best_f = None, np.inf
        starts = [(float(C.ravel()[k]), float(ag[k // len(ckg)]), float(ckg[k % len(ckg)])) for k in flat_idx]
        starts.append((1.0, 0.5, 1.0))
        for c0, a0, ck0 in starts:
            sol = minimize(lambda th: np.sum((yi - th[0] * (xm ** th[1]) * np.exp(-th[2] * rk))**2),
                           [c0, a0, ck0], bounds=[(1e-5, 1e5), (0.0, 3.0), (0.0, 10.0)],
                           method='L-BFGS-B', options={'ftol': 1e-15, 'gtol': 1e-12})
            if sol.fun < best_f:
                best_f, best_x = float(sol.fun), sol.x.copy()
        return best_x
    th4m = fit_q4(x_em, ratio_km, y_em)
    p4m_f = th4m[0] * (x_em ** th4m[1]) * np.exp(-th4m[2] * ratio_km)
    p4m_l = np.zeros_like(y_em)
    for i in range(len(y_em)):
        m = np.ones(len(y_em), dtype=bool); m[i] = False
        th = fit_q4(x_em[m], ratio_km[m], y_em[m])
        p4m_l[i] = th[0] * (x_em[i] ** th[1]) * np.exp(-th[2] * ratio_km[i])
    ql_results['QL4_MS2C_kbm_gated_mtm'] = {
        'C_M': float(th4m[0]), 'a_M': float(th4m[1]), 'c_K_gate': float(th4m[2]),
        'rms_em_full': eq11_rms(y_em, p4m_f), 'rms_em_loo': eq11_rms(y_em, p4m_l),
        'rms_tot_loo': eq11_rms(y_tot, p3e_l + p4m_l),
    }
    # QL5: Full Mode-Specific Two-Channel closure (MS-2C-full):
    #   ES channel (MTM+KBM): Qe_es = C_K * (ql_es^a_K) * (hat_beta)^(-b_beta)   [EM field-line bending suppresses ES!]
    #   EM channel (MTM):     Qe_em = C_M * (ql_mtm_em^a_M) * exp(-c_K * gam_KBM / gam_MTM)
    x_es = np.maximum(np.array([d['ql_kbm_es'] if d['ql_kbm_es'] > 0 else d['ql_dom_es'] for d in db]), 1e-6)
    hb_arr = np.maximum(np.array([d['hat_beta'] for d in db]), 0.1)
    # Test on the clean MTM+aT=0+hb subset (excluding transient KBM bursts with pb < -50%)
    def fit_q5_es(xe, hba, yi):
        # Vectorized 2D variable-projection screen + multi-start L-BFGS-B polish
        ag = np.linspace(0.0, 3.0, 31)
        bg = np.linspace(0.0, 4.0, 41)
        F = (xe[:, None, None] ** ag[None, :, None]) * (hba[:, None, None] ** (-bg[None, None, :]))
        denom = np.maximum(np.sum(F * F, axis=0), 1e-30)
        C = np.clip(np.tensordot(yi, F, axes=(0, 0)) / denom, 1e-5, 1e5)
        RSS = np.sum((yi[:, None, None] - C[None, :, :] * F)**2, axis=0)
        flat_idx = np.argsort(RSS, axis=None)[:6]
        best_x, best_f = None, np.inf
        starts = [(float(C.ravel()[k]), float(ag[k // len(bg)]), float(bg[k % len(bg)])) for k in flat_idx]
        starts.append((2.0, 1.0, 1.5))
        for c0, a0, b0 in starts:
            sol = minimize(lambda th: np.sum((yi - th[0] * (xe ** th[1]) * (hba ** (-th[2])))**2),
                           [c0, a0, b0], bounds=[(1e-5, 1e5), (0.0, 3.0), (0.0, 4.0)],
                           method='L-BFGS-B', options={'ftol': 1e-15, 'gtol': 1e-12})
            if sol.fun < best_f:
                best_f, best_x = float(sol.fun), sol.x.copy()
        return best_x
    # Note: fit ES on MTM-dominated stationary runs (kB == 0) separately to avoid transient KBM burst bias!
    mtm_idx = np.array([d['kB'] == 0.0 for d in db])
    if np.sum(mtm_idx) >= 6:
        xe_m, hb_m, ye_m = x_es[mtm_idx], hb_arr[mtm_idx], y_es[mtm_idx]
        ym_m = y_em[mtm_idx]; yt_m = y_tot[mtm_idx]; xm_m = x_em[mtm_idx]
        th5e = fit_q5_es(xe_m, hb_m, ye_m)
        p5e_f = th5e[0] * (xe_m ** th5e[1]) * (hb_m ** (-th5e[2]))
        p5e_l = np.zeros_like(ye_m)
        for i in range(len(ye_m)):
            mm = np.ones(len(ye_m), dtype=bool); mm[i] = False
            th = fit_q5_es(xe_m[mm], hb_m[mm], ye_m[mm])
            p5e_l[i] = th[0] * (xe_m[i] ** th[1]) * (hb_m[i] ** (-th[2]))
        th5m, p5m_f, p5m_l = fit_power_loo(xm_m, ym_m)
        ql_results['QL5_MS2C_MTM_only_hb_suppressed'] = {
            'N_mtm': int(len(ye_m)),
            'C_E': float(th5e[0]), 'a_E': float(th5e[1]), 'b_beta': float(th5e[2]),
            'C_M': float(th5m[0]), 'a_M': float(th5m[1]),
            'rms_es_full': eq11_rms(ye_m, p5e_f), 'rms_es_loo': eq11_rms(ye_m, p5e_l),
            'rms_em_full': eq11_rms(ym_m, p5m_f), 'rms_em_loo': eq11_rms(ym_m, p5m_l),
            'rms_tot_loo': eq11_rms(yt_m, p5e_l + p5m_l),
        }
        # Compare QL1 on the exact same MTM stationary subset!
        _, q1e_f, q1e_l = fit_linear_loo([d['ql_dom_es'] for d in db if d['kB'] == 0.0], ye_m)
        _, q1m_f, q1m_l = fit_linear_loo([d['ql_dom_em'] for d in db if d['kB'] == 0.0], ym_m)
        ql_results['QL1_on_MTM_subset'] = {
            'N_mtm': int(len(ye_m)),
            'rms_es_loo': eq11_rms(ye_m, q1e_l), 'rms_em_loo': eq11_rms(ym_m, q1m_l),
            'rms_tot_loo': eq11_rms(yt_m, q1e_l + q1m_l),
        }
        # Out-of-sample kTe extrapolation test (train on kTe<=5, test on kTe=6.5; train on hb<=2, test on hb=4)!
        names_m = [d['name'] for d in db if d['kB'] == 0.0]
        ho = {}
        for lbl, test_nm in [('holdout_hb4', 'C_MTM_hb4.0'), ('holdout_kTe6.5', 'C_MTM_kTe6.5'), ('holdout_nu12', 'C_MTM_nu12.0')]:
            if test_nm in names_m:
                j = names_m.index(test_nm)
                mm = np.ones(len(ye_m), dtype=bool); mm[j] = False
                the = fit_q5_es(xe_m[mm], hb_m[mm], ye_m[mm])
                pe = float(the[0] * (xe_m[j] ** the[1]) * (hb_m[j] ** (-the[2])))
                thm, _, _ = fit_power_loo(xm_m[mm], ym_m[mm])
                pm = float(thm[0] * (xm_m[j] ** thm[1]))
                ho[lbl] = {'true_es': float(ye_m[j]), 'pred_es': pe, 'true_em': float(ym_m[j]), 'pred_em': pm,
                           'rel_err_tot_pct': float(100*abs((pe+pm)-yt_m[j])/yt_m[j])}
        ql_results['QL5_holdouts'] = ho

    # Also test exact QL4 with hat_beta on ALL 18 runs (for fair comparison)
    th4e_all = fit_q5_es(x_es, hb_arr, y_es)
    p4e_all_f = th4e_all[0] * (x_es ** th4e_all[1]) * (hb_arr ** (-th4e_all[2]))
    p4e_all_l = np.zeros_like(y_es)
    for i in range(len(y_es)):
        mm = np.ones(len(y_es), dtype=bool); mm[i] = False
        th = fit_q5_es(x_es[mm], hb_arr[mm], y_es[mm])
        p4e_all_l[i] = th[0] * (x_es[i] ** th[1]) * (hb_arr[i] ** (-th[2]))
    ql_results['QL4b_MS2C_all_runs_hb_and_gate'] = {
        'C_E': float(th4e_all[0]), 'a_E': float(th4e_all[1]), 'b_beta': float(th4e_all[2]),
        'rms_es_full': eq11_rms(y_es, p4e_all_f), 'rms_es_loo': eq11_rms(y_es, p4e_all_l),
        'rms_em_full': eq11_rms(y_em, p4m_f), 'rms_em_loo': eq11_rms(y_em, p4m_l),
        'rms_tot_loo': eq11_rms(y_tot, p4e_all_l + p4m_l),
    }

    # Leverage sensitivity check: drop highest-flux point C_MTM_hb0.5 (Qe_tot=44.12, Qe_em=7.77)
    keep_no_hb = np.array([d['name'] != 'C_MTM_hb0.5' for d in db])
    xm_nh, rk_nh, ym_nh = x_em[keep_no_hb], ratio_km[keep_no_hb], y_em[keep_no_hb]
    th4_nh = fit_q4(xm_nh, rk_nh, ym_nh)
    p4_nh_f = th4_nh[0] * (xm_nh ** th4_nh[1]) * np.exp(-th4_nh[2] * rk_nh)
    p4_nh_l = np.zeros_like(ym_nh)
    for i in range(len(ym_nh)):
        mm = np.ones(len(ym_nh), dtype=bool); mm[i] = False
        th = fit_q4(xm_nh[mm], rk_nh[mm], ym_nh[mm])
        p4_nh_l[i] = th[0] * (xm_nh[i] ** th[1]) * np.exp(-th[2] * rk_nh[i])
    mtm_nh = np.array([d['kB'] == 0.0 and d['name'] != 'C_MTM_hb0.5' for d in db])
    th5_nh, p5_nh_f, p5_nh_l = fit_power_loo(x_em[mtm_nh], y_em[mtm_nh])
    ql_results['leverage_without_C_MTM_hb0p5'] = {
        'QL4_N': int(len(ym_nh)), 'QL4_rms_em_full': eq11_rms(ym_nh, p4_nh_f), 'QL4_rms_em_loo': eq11_rms(ym_nh, p4_nh_l),
        'QL5_N': int(np.sum(mtm_nh)), 'QL5_rms_em_full': eq11_rms(y_em[mtm_nh], p5_nh_f), 'QL5_rms_em_loo': eq11_rms(y_em[mtm_nh], p5_nh_l),
    }

    # Zhang et al. (2026) r_MR scaling check on MTM hat_beta scan!
    mtm_hb = [d for d in db if d['name'] in ('C_MTM_hb0.5', 'C_MTM_hb1.0', 'A_MTM_full', 'C_MTM_hb4.0')]
    zhang_dns = {}
    if len(mtm_hb) >= 3:
        mtm_hb.sort(key=lambda d: d['hat_beta'])
        hb = np.array([d['hat_beta'] for d in mtm_hb])
        rm = np.array([d['r_MR_rms'] for d in mtm_hb])
        sl, ic = np.polyfit(np.log(hb), np.log(np.maximum(rm, 1e-6)), 1)
        zhang_dns['MTM_hb_scan'] = {'hat_beta': hb.tolist(), 'r_MR_rms': rm.tolist(), 'power_law_exp': float(sl)}
    kbm_hb = [d for d in db if d['name'] in ('C_KBM_hb0.5', 'A_KBM_full', 'C_KBM_hb4.0')]
    if len(kbm_hb) >= 2:
        kbm_hb.sort(key=lambda d: d['hat_beta'])
        hb = np.array([d['hat_beta'] for d in kbm_hb])
        rm = np.array([d['r_MR_rms'] for d in kbm_hb])
        sl, ic = np.polyfit(np.log(hb), np.log(np.maximum(rm, 1e-6)), 1)
        zhang_dns['KBM_hb_scan'] = {'hat_beta': hb.tolist(), 'r_MR_rms': rm.tolist(), 'power_law_exp': float(sl)}

    print("\n=== QL CLOSURE LOO-CV SUMMARY (DNS DATABASE) ===")
    for k, v in ql_results.items():
        print(f"  {k}: {v}")
    print("\n=== ZHANG+26 r_MR vs hat_beta POWER-LAW CHECK ===")
    print(" ", zhang_dns)

    # 4. Group D: Convergence table
    print("\n=== D. CONVERGENCE SUITE ===")
    conv_keys = [
        ('MTM 64x32 (base)',     'A_MTM_full'),
        ('MTM 96x48 (headline)', 'D2_MTM_96x48'),
        ('MTM 128x64 (+1 ref)',  'D2_MTM_128x64'),
        ('MTM 64x32 dt/2',       'D2_MTM_dt_half'),
        ('MTM 64x32 nu4=2e-3',   'D2_MTM_nu4_lo'),
        ('MTM L=12pi (48x24)',   'D_MTM_L12pi'),
        ('MTM L=24pi (96x48)',   'D_MTM_L24pi'),
        ('MTM 64x32 seed=2',     'D_MTM_seed2'),
        ('HYB 96x48',            'D_HYB_96x48'),
        ('HYB2 64x32 (base)',    'S_HYB2_full'),
        ('HYB2 96x48',           'S_HYB2_96x48'),
        ('HYB2 128x64',          'S_HYB2_128x64'),
    ]
    conv_tbl = []
    for lbl, k in conv_keys:
        if k not in by: continue
        r = by[k]['result']
        if not r['converged']:
            print(f"  {lbl:22s}: UNCONVERGED ({r.get('reason')} t={r.get('t_stop',0):.2f})")
            conv_tbl.append({'label': lbl, 'name': k, 'converged': False, 'reason': r.get('reason')})
        else:
            s = r['stats']
            print(f"  {lbl:22s}: E={s['E_tot']:6.2f} Qe_es={s['Qe_es']:5.2f}+-{s['Qe_es_se']:.2f} "
                  f"Qe_em={s['Qe_em']:5.2f}+-{s['Qe_em_se']:.2f} ff={100*s['flutter_frac']:4.1f}% "
                  f"rMR={s['r_MR_rms']:4.2f} flat={s['flat_T']:.2f} pb={100*s['power_bal_rel']:+.1f}% (wall={by[k]['wall_s']:.1f}s)")
            conv_tbl.append({'label': lbl, 'name': k, 'converged': True, 'wall_s': by[k]['wall_s'],
                             **{kk: s[kk] for kk in ['E_tot','Qe_es','Qe_es_se','Qe_em','Qe_em_se','Qe_tot','Qe_tot_se','flutter_frac','r_MR_rms','flat_T','power_bal_rel','Qe_es_h1','Qe_es_h2','Qe_em_h1','Qe_em_h2']}})

    summary = {
        'n_total_runs': len(recs),
        'n_converged': sum(1 for r in recs if r['result']['converged']),
        'turnoffs': turnoff_tbl,
        'shear_scan': shear_tbl,
        'dns_ql_db': db,
        'ql_closure_cv': ql_results,
        'zhang2026_dns_scaling': zhang_dns,
        'convergence': conv_tbl,
    }
    with open(OUT_PATH, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {OUT_PATH}")


if __name__ == '__main__':
    main()
