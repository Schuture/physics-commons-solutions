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
from scipy.stats import pearsonr, spearmanr, wilcoxon

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
IN_PATH = os.path.join(DATA_DIR, 'dns_experiments.json')
AJAY_PATH = os.path.join(DATA_DIR, 'ajay_flattening_check.json')
NU15_PATH = os.path.join(DATA_DIR, 'nu15_saturation_check.json')
MTM_AUD_PATH = os.path.join(DATA_DIR, 'mtm_stationarity_audit.json')
OUT_PATH = os.path.join(DATA_DIR, 'dns_analysis_summary.json')


def eq11_rms(y, yp):
    y = np.asarray(y, float); yp = np.asarray(yp, float)
    return float(100.0 * np.sqrt(np.sum((y - yp)**2) / max(np.sum(y**2), 1e-18)))


def aicc_bic(y, yp, k_params):
    y = np.asarray(y, float); yp = np.asarray(yp, float)
    n = len(y)
    rss = max(float(np.sum((y - yp)**2)), 1e-18)
    aic = n * np.log(rss / n) + 2 * k_params
    aicc = aic + (2 * k_params * (k_params + 1)) / max(n - k_params - 1, 1)
    bic = n * np.log(rss / n) + k_params * np.log(n)
    return float(aicc), float(bic)


def eval_regime_switched_const(rk, y, threshold=1.2):
    """Predict training mean of active (rk < threshold) runs when rk < threshold, else 0."""
    rk = np.asarray(rk, float); y = np.asarray(y, float)
    act = rk < threshold
    mean_full = float(np.mean(y[act])) if np.any(act) else 0.0
    pred_full = np.where(act, mean_full, 0.0)
    pred_loo = np.zeros_like(y)
    for i in range(len(y)):
        if act[i]:
            m = np.ones(len(y), dtype=bool); m[i] = False
            pred_loo[i] = float(np.mean(y[m & act]))
        else:
            pred_loo[i] = 0.0
    return mean_full, pred_full, pred_loo


def fit_exp_const(rk, yi):
    """2-parameter exponential-gated constant: C * exp(-c_K * rk) (a_M = 0 fixed)."""
    rk = np.asarray(rk, float); yi = np.asarray(yi, float)
    ckg = np.linspace(0.0, 10.0, 201)
    F = np.exp(-ckg[None, :] * rk[:, None])
    C = np.clip((yi @ F) / np.maximum(np.sum(F * F, axis=0), 1e-30), 1e-5, 1e5)
    RSS = np.sum((yi[:, None] - C[None, :] * F)**2, axis=0)
    top = np.argsort(RSS)[:5]
    best_x, best_f = None, np.inf
    for idx in top:
        sol = minimize(lambda th: np.sum((yi - th[0] * np.exp(-th[1] * rk))**2),
                       [float(C[idx]), float(ckg[idx])], bounds=[(1e-5, 1e5), (0.0, 10.0)],
                       method='L-BFGS-B', options={'ftol': 1e-15, 'gtol': 1e-12})
        if sol.fun < best_f:
            best_f, best_x = float(sol.fun), sol.x.copy()
    return best_x


def eval_exp_const_loo(rk, y):
    th_f = fit_exp_const(rk, y)
    p_f = th_f[0] * np.exp(-th_f[1] * rk)
    p_l = np.zeros_like(y)
    for i in range(len(y)):
        m = np.ones(len(y), dtype=bool); m[i] = False
        th = fit_exp_const(rk[m], y[m])
        p_l[i] = th[0] * np.exp(-th[1] * rk[i])
    return th_f, p_f, p_l


def eval_step_gated_power_loo(xm, rk, y, threshold=1.2):
    """2-parameter step-gated power law: C_M * xm^a_M for rk < threshold, else 0."""
    xm = np.maximum(np.asarray(xm, float), 1e-9)
    rk = np.asarray(rk, float); y = np.asarray(y, float)
    act = rk < threshold
    th_f, p_act_f, p_act_l = fit_power_loo(xm[act], y[act])
    p_f = np.zeros_like(y); p_l = np.zeros_like(y)
    p_f[act] = p_act_f; p_l[act] = p_act_l
    return th_f, p_f, p_l


def paired_loo_comparison(y, pred_base, pred_model, act_mask, seed=42):
    """Paired bootstrap 95% CI on (RMS_base - RMS_model), sign-flip permutation p-value, Wilcoxon p, and win counts."""
    y = np.asarray(y, float); pred_base = np.asarray(pred_base, float); pred_model = np.asarray(pred_model, float)
    d_all = (y - pred_base)**2 - (y - pred_model)**2
    n = len(y)
    rng = np.random.default_rng(seed)
    idx_mat = rng.integers(0, n, size=(4000, n))
    boots = []
    for idx in idx_mat:
        if np.sum(y[idx]**2) < 1e-12:
            continue
        boots.append(eq11_rms(y[idx], pred_base[idx]) - eq11_rms(y[idx], pred_model[idx]))
    obs = abs(float(np.sum(d_all)))
    signs = rng.choice([-1.0, 1.0], size=(20000, n))
    perm_p = float(np.mean(np.abs(signs @ d_all) >= obs - 1e-15))
    d_act = d_all[act_mask]
    _, w_p = wilcoxon(d_act) if np.any(d_act != 0) else (0.0, 1.0)
    return {
        'boot_ci95_pp': [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
        'perm_p_2sided': perm_p,
        'wilcoxon_act12_p': float(w_p),
        'wins_act12': int(np.sum(np.abs(y[act_mask] - pred_model[act_mask]) < np.abs(y[act_mask] - pred_base[act_mask]))),
        'wins_all18': int(np.sum(np.abs(y - pred_model) < np.abs(y - pred_base))),
    }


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

    # Baselines for flutter channel Qe_em: zero-flux, regime-switched constant, exp-gated constant, step-gated power
    ql_results['QL0_zero_flux_baseline'] = {
        'rms_em_full': eq11_rms(y_em, np.zeros_like(y_em)),
        'rms_em_loo': eq11_rms(y_em, np.zeros_like(y_em)),
    }
    c0_mean, p0_f, p0_l = eval_regime_switched_const(ratio_km, y_em, threshold=1.2)
    aicc0, bic0 = aicc_bic(y_em, p0_f, 1)
    act_mask = ratio_km < 1.2
    ql_results['QL0_regime_switched_const'] = {
        'threshold_rk': 1.2,
        'equivalent_threshold_interval': [float(np.max(ratio_km[act_mask])), float(np.min(ratio_km[~act_mask]))],
        'n_active': int(np.sum(act_mask)),
        'mean_active_full': c0_mean,
        'rms_em_full': eq11_rms(y_em, p0_f),
        'rms_em_loo': eq11_rms(y_em, p0_l),
        'mae_em_loo': float(np.mean(np.abs(y_em - p0_l))),
        'medae_em_loo': float(np.median(np.abs(y_em - p0_l))),
        'AICc': aicc0, 'BIC': bic0,
    }
    th0b, p0b_f, p0b_l = eval_exp_const_loo(ratio_km, y_em)
    aicc0b, bic0b = aicc_bic(y_em, p0b_f, 2)
    ql_results['QL0b_exp_gated_const'] = {
        'C_0': float(th0b[0]), 'c_K_gate': float(th0b[1]),
        'rms_em_full': eq11_rms(y_em, p0b_f), 'rms_em_loo': eq11_rms(y_em, p0b_l),
        'AICc': aicc0b, 'BIC': bic0b,
    }
    th4s, p4s_f, p4s_l = eval_step_gated_power_loo(x_em, ratio_km, y_em, threshold=1.2)
    aicc4s, bic4s = aicc_bic(y_em, p4s_f, 2)
    ql_results['QL4s_step_gated_power'] = {
        'threshold_rk': 1.2, 'C_M': float(th4s[0]), 'a_M': float(th4s[1]),
        'rms_em_full': eq11_rms(y_em, p4s_f), 'rms_em_loo': eq11_rms(y_em, p4s_l),
        'AICc': aicc4s, 'BIC': bic4s,
    }

    th4m = fit_q4(x_em, ratio_km, y_em)
    p4m_f = th4m[0] * (x_em ** th4m[1]) * np.exp(-th4m[2] * ratio_km)
    p4m_l = np.zeros_like(y_em)
    for i in range(len(y_em)):
        m = np.ones(len(y_em), dtype=bool); m[i] = False
        th = fit_q4(x_em[m], ratio_km[m], y_em[m])
        p4m_l[i] = th[0] * (x_em[i] ** th[1]) * np.exp(-th[2] * ratio_km[i])
    aicc4, bic4 = aicc_bic(y_em, p4m_f, 3)
    ql_results['QL4_MS2C_kbm_gated_mtm'] = {
        'C_M': float(th4m[0]), 'a_M': float(th4m[1]), 'c_K_gate': float(th4m[2]),
        'rms_em_full': eq11_rms(y_em, p4m_f), 'rms_em_loo': eq11_rms(y_em, p4m_l),
        'mae_em_loo': float(np.mean(np.abs(y_em - p4m_l))),
        'medae_em_loo': float(np.median(np.abs(y_em - p4m_l))),
        'AICc': aicc4, 'BIC': bic4,
        'delta_vs_regime_const_loo_pp': float(ql_results['QL0_regime_switched_const']['rms_em_loo'] - eq11_rms(y_em, p4m_l)),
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
        rk_m = ratio_km[mtm_idx]
        _, _, p_m13_sw_l = eval_regime_switched_const(rk_m, ym_m, threshold=1.2)
        p_m13_unsw_l = np.array([float(np.mean(np.delete(ym_m, i))) for i in range(len(ym_m))])
        ql_results['QL5_MS2C_MTM_only_hb_suppressed'] = {
            'N_mtm': int(len(ye_m)),
            'C_E': float(th5e[0]), 'a_E': float(th5e[1]), 'b_beta': float(th5e[2]),
            'C_M': float(th5m[0]), 'a_M': float(th5m[1]),
            'rms_es_full': eq11_rms(ye_m, p5e_f), 'rms_es_loo': eq11_rms(ye_m, p5e_l),
            'rms_em_full': eq11_rms(ym_m, p5m_f), 'rms_em_loo': eq11_rms(ym_m, p5m_l),
            'const_switched_rms_em_loo': eq11_rms(ym_m, p_m13_sw_l),
            'const_unswitched_rms_em_loo': eq11_rms(ym_m, p_m13_unsw_l),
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
    _, p0_nh_f, p0_nh_l = eval_regime_switched_const(rk_nh, ym_nh, threshold=1.2)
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
        'regime_const_rms_em_full': eq11_rms(ym_nh, p0_nh_f), 'regime_const_rms_em_loo': eq11_rms(ym_nh, p0_nh_l),
        'delta_const_minus_QL4_loo_pp': float(eq11_rms(ym_nh, p0_nh_l) - eq11_rms(ym_nh, p4_nh_l)),
        'QL5_N': int(np.sum(mtm_nh)), 'QL5_rms_em_full': eq11_rms(y_em[mtm_nh], p5_nh_f), 'QL5_rms_em_loo': eq11_rms(y_em[mtm_nh], p5_nh_l),
    }

    # Sensitivity to replacing unsaturated C_MTM_nu1.5 (t=35..70, Qe_em=0.54) and uniform late-time saturation of all 12 active MTM runs
    idx_nu = [d['name'] for d in db].index('C_MTM_nu1.5')
    x_dom_em = np.array([d['ql_dom_em'] for d in db])
    nu15_variants = [
        ('orig_t35_70', y_em.copy(), y_es.copy(), 'dns_experiments.json C_MTM_nu1.5 (t=35..70, unsaturated)'),
    ]
    if os.path.exists(AJAY_PATH):
        aj_dat = json.load(open(AJAY_PATH))
        if 'NU15_t140_full' in aj_dat.get('runs', {}) and aj_dat['runs']['NU15_t140_full']['result'].get('converged'):
            st_aj = aj_dat['runs']['NU15_t140_full']['result']['stats']
            y1 = y_em.copy(); y1[idx_nu] = st_aj['Qe_em']
            ye1 = y_es.copy(); ye1[idx_nu] = st_aj['Qe_es']
            nu15_variants.append(('nu15_t70_140_ajay_check', y1, ye1,
                                  'ajay_flattening_check.json NU15_t140_full (t=70..140, seed=1, incl. initial overshoot)'))
    if os.path.exists(NU15_PATH):
        nu_dat = json.load(open(NU15_PATH))
        if nu_dat.get('runs', {}).get('seed1', {}).get('converged'):
            st_s1 = nu_dat['runs']['seed1']['windows']['t140_280']
            y2 = y_em.copy(); y2[idx_nu] = st_s1['Qe_em']
            ye2 = y_es.copy(); ye2[idx_nu] = st_s1['Qe_es']
            nu15_variants.append(('nu15_s1_t140_280_stationary', y2, ye2,
                                  'nu15_saturation_check.json seed=1 (t=140..280, stationary plateau, pb=-3.7%)'))
        if 't140_280' in nu_dat.get('pooled_2seed', {}):
            st_2s = nu_dat['pooled_2seed']['t140_280']
            y3 = y_em.copy(); y3[idx_nu] = st_2s['Qe_em']
            ye3 = y_es.copy(); ye3[idx_nu] = st_2s['Qe_es']
            nu15_variants.append(('nu15_2seed_t140_280_stationary', y3, ye3,
                                  'nu15_saturation_check.json 2-seed pooled (t=140..280, stationary plateau, pb=-3.7%/+2.4%)'))
        if nu_dat.get('runs', {}).get('grid_96x48', {}).get('converged'):
            st_96 = nu_dat['runs']['grid_96x48']['windows']['t140_240']
            y4 = y_em.copy(); y4[idx_nu] = st_96['Qe_em']
            ye4 = y_es.copy(); ye4[idx_nu] = st_96['Qe_es']
            nu15_variants.append(('nu15_96x48_t140_240_stationary', y4, ye4,
                                  'nu15_saturation_check.json 96x48 seed=1 (t=140..240, grid-converged plateau, pb=+7.9%)'))
    mtm_aud_runs = None
    if os.path.exists(MTM_AUD_PATH):
        aud_json = json.load(open(MTM_AUD_PATH))
        mtm_aud_runs = aud_json.get('runs', {})
        mtm_aud_supp = aud_json.get('supplementary_checks', {})
        # Prefer t=140..280 energy-balanced windows (|pb|<=2.6%) for A_MTM_full and C_MTM_nu12.0 when available
        supp_override = {'A_MTM_full': 'A_MTM_full_t280', 'C_MTM_nu12.0': 'C_MTM_nu12_t280'}
        if all(r['name'] in mtm_aud_runs and mtm_aud_runs[r['name']].get('converged') for i, r in enumerate(db) if act_mask[i]):
            ya = y_em.copy(); yea = y_es.copy()
            for i, r in enumerate(db):
                nm = r['name']
                if nm in supp_override and supp_override[nm] in mtm_aud_supp and mtm_aud_supp[supp_override[nm]].get('converged'):
                    st_use = mtm_aud_supp[supp_override[nm]]['windows']['late_stationary']
                    ya[i] = st_use['Qe_em']; yea[i] = st_use['Qe_es']
                elif nm in mtm_aud_runs:
                    st_use = mtm_aud_runs[nm]['windows']['late_stationary']
                    ya[i] = st_use['Qe_em']; yea[i] = st_use['Qe_es']
            nu15_variants.append(('all12_mtm_late_stationary', ya, yea,
                                  'mtm_stationarity_audit.json: all 12 active MTM runs at energy-balanced late-time stationarity (|pb|<=9.1%: t=80..180; hb0.5 t=100..220; A_MTM_full/nu12/nu1.5 t=140..280)'))

    nu15_sens = {}
    for vkey, yv, yve, src_desc in nu15_variants:
        _, _, p1v_l = fit_linear_loo(x_dom_em, yv)
        c0v, p0v_f, p0v_l = eval_regime_switched_const(ratio_km, yv, threshold=1.2)
        aicc0v, bic0v = aicc_bic(yv, p0v_f, 1)
        th0bv, p0bv_f, p0bv_l = eval_exp_const_loo(ratio_km, yv)
        th4sv, p4sv_f, p4sv_l = eval_step_gated_power_loo(x_em, ratio_km, yv, threshold=1.2)
        th4v = fit_q4(x_em, ratio_km, yv)
        p4v_f = th4v[0] * (x_em ** th4v[1]) * np.exp(-th4v[2] * ratio_km)
        p4v_l = np.zeros_like(yv)
        for i in range(len(yv)):
            mm = np.ones(len(yv), dtype=bool); mm[i] = False
            th = fit_q4(x_em[mm], ratio_km[mm], yv[mm])
            p4v_l[i] = th[0] * (x_em[i] ** th[1]) * np.exp(-th[2] * ratio_km[i])
        aicc4v, bic4v = aicc_bic(yv, p4v_f, 3)
        paired_q4 = paired_loo_comparison(yv, p0v_l, p4v_l, act_mask)
        paired_step = paired_loo_comparison(yv, p0v_l, p4sv_l, act_mask)
        # MTM-only QL5 (both Qe_em and Qe_es)
        ym_v = yv[mtm_idx]; ye_v = yve[mtm_idx]; xm_v = x_em[mtm_idx]; xe_v = x_es[mtm_idx]; hb_v = hb_arr[mtm_idx]
        th5mv, p5mv_f, p5mv_l = fit_power_loo(xm_v, ym_v)
        _, _, p_m13v_sw = eval_regime_switched_const(ratio_km[mtm_idx], ym_v, threshold=1.2)
        th5ev = fit_q5_es(xe_v, hb_v, ye_v)
        p5ev_f = th5ev[0] * (xe_v ** th5ev[1]) * (hb_v ** (-th5ev[2]))
        p5ev_l = np.zeros_like(ye_v)
        for i in range(len(ye_v)):
            mm = np.ones(len(ye_v), dtype=bool); mm[i] = False
            th = fit_q5_es(xe_v[mm], hb_v[mm], ye_v[mm])
            p5ev_l[i] = th[0] * (xe_v[i] ** th[1]) * (hb_v[i] ** (-th[2]))
        # N=17 without C_MTM_hb0.5
        yv_nh = yv[keep_no_hb]
        _, _, p0v_nh_l = eval_regime_switched_const(rk_nh, yv_nh, threshold=1.2)
        p4v_nh_l = np.zeros_like(yv_nh)
        for i in range(len(yv_nh)):
            mm = np.ones(len(yv_nh), dtype=bool); mm[i] = False
            th = fit_q4(xm_nh[mm], rk_nh[mm], yv_nh[mm])
            p4v_nh_l[i] = th[0] * (xm_nh[i] ** th[1]) * np.exp(-th[2] * rk_nh[i])
        # Active-12 feature correlations
        corrs = {}
        for fn in ['ql_mtm_em', 'lam_mtm', 'mtm_gam_max', 'kTe', 'hat_beta', 'nu', 's0']:
            fv = np.array([d[fn] for d in db])[act_mask]
            pr, pp = pearsonr(fv, yv[act_mask]); sr, sp = spearmanr(fv, yv[act_mask])
            corrs[fn] = {'pearson_r': float(pr), 'pearson_p': float(pp), 'spearman_rho': float(sr), 'spearman_p': float(sp)}
        nu15_sens[vkey] = {
            'source': src_desc,
            'Qe_em_nu15': float(yv[idx_nu]), 'Qe_es_nu15': float(yve[idx_nu]),
            'QL1_rms_em_loo': eq11_rms(yv, p1v_l),
            'regime_const_mean': float(c0v),
            'regime_const_rms_em_full': eq11_rms(yv, p0v_f),
            'regime_const_rms_em_loo': eq11_rms(yv, p0v_l),
            'regime_const_mae_em_loo': float(np.mean(np.abs(yv - p0v_l))),
            'regime_const_AICc': aicc0v, 'regime_const_BIC': bic0v,
            'exp_const_rms_em_full': eq11_rms(yv, p0bv_f),
            'exp_const_rms_em_loo': eq11_rms(yv, p0bv_l),
            'step_gated_power_rms_em_full': eq11_rms(yv, p4sv_f),
            'step_gated_power_rms_em_loo': eq11_rms(yv, p4sv_l),
            'step_gated_paired_vs_const': paired_step,
            'QL4_C_M': float(th4v[0]), 'QL4_a_M': float(th4v[1]), 'QL4_c_K_gate': float(th4v[2]),
            'QL4_rms_em_full': eq11_rms(yv, p4v_f),
            'QL4_rms_em_loo': eq11_rms(yv, p4v_l),
            'QL4_mae_em_loo': float(np.mean(np.abs(yv - p4v_l))),
            'QL4_AICc': aicc4v, 'QL4_BIC': bic4v,
            'delta_const_minus_QL4_loo_pp': float(eq11_rms(yv, p0v_l) - eq11_rms(yv, p4v_l)),
            'QL4_paired_vs_const': paired_q4,
            'QL5_mtm13_C_M': float(th5mv[0]), 'QL5_mtm13_a_M': float(th5mv[1]),
            'QL5_mtm13_rms_em_full': eq11_rms(ym_v, p5mv_f),
            'QL5_mtm13_rms_em_loo': eq11_rms(ym_v, p5mv_l),
            'QL5_mtm13_const_switched_loo': eq11_rms(ym_v, p_m13v_sw),
            'QL5_mtm13_delta_const_minus_QL5_pp': float(eq11_rms(ym_v, p_m13v_sw) - eq11_rms(ym_v, p5mv_l)),
            'QL5_mtm13_rms_es_full': eq11_rms(ye_v, p5ev_f),
            'QL5_mtm13_rms_es_loo': eq11_rms(ye_v, p5ev_l),
            'no_hb0p5_N17_QL4_loo': eq11_rms(yv_nh, p4v_nh_l),
            'no_hb0p5_N17_regime_const_loo': eq11_rms(yv_nh, p0v_nh_l),
            'no_hb0p5_N17_delta_const_minus_QL4_pp': float(eq11_rms(yv_nh, p0v_nh_l) - eq11_rms(yv_nh, p4v_nh_l)),
            'active12_feature_correlations': corrs,
        }
    ql_results['nu15_saturation_sensitivity'] = nu15_sens

    # Leave-one-parameter-scan-out (Group-CV) across hat_beta, kTe, nu, and s0 scans
    scan_groups = {
        'hat_beta_scan': ['C_MTM_hb0.5', 'C_MTM_hb1.0', 'C_MTM_hb4.0'],
        'kTe_scan':      ['C_MTM_kTe3.0', 'C_MTM_kTe4.0', 'C_MTM_kTe6.5'],
        'nu_scan':       ['C_MTM_nu1.5', 'C_MTM_nu3.0', 'C_MTM_nu12.0'],
        's0_scan':       ['C_MTM_s0.3', 'C_MTM_s0.8'],
    }
    db_names_list = [d['name'] for d in db]
    group_cv = {}
    for gkey, yv_g in [('orig_t35_70', y_em)] + ([('all12_mtm_late_stationary', nu15_variants[-1][1])] if nu15_variants[-1][0] == 'all12_mtm_late_stationary' else []):
        p4_all = np.zeros_like(yv_g); pc_all = np.zeros_like(yv_g); meval = np.zeros(len(yv_g), dtype=bool)
        per_scan = {}
        for gname, gnms in scan_groups.items():
            te = np.array([nm in gnms for nm in db_names_list]); tr = ~te
            th = fit_q4(x_em[tr], ratio_km[tr], yv_g[tr])
            p4 = th[0] * (x_em[te] ** th[1]) * np.exp(-th[2] * ratio_km[te])
            pc = np.full(int(np.sum(te)), float(np.mean(yv_g[tr & act_mask])))
            p4_all[te] = p4; pc_all[te] = pc; meval |= te
            per_scan[gname] = {
                'QL4_rms_pct': eq11_rms(yv_g[te], p4),
                'const_rms_pct': eq11_rms(yv_g[te], pc),
                'delta_const_minus_QL4_pp': float(eq11_rms(yv_g[te], pc) - eq11_rms(yv_g[te], p4)),
            }
        group_cv[gkey] = {
            'per_scan': per_scan,
            'pooled_11_QL4_rms_pct': eq11_rms(yv_g[meval], p4_all[meval]),
            'pooled_11_const_rms_pct': eq11_rms(yv_g[meval], pc_all[meval]),
            'pooled_11_delta_pp': float(eq11_rms(yv_g[meval], pc_all[meval]) - eq11_rms(yv_g[meval], p4_all[meval])),
        }
    ql_results['leave_one_scan_out_group_cv'] = group_cv

    # Zhang et al. (2026) r_MR scaling check on MTM hat_beta scan!
    mtm_hb = [d for d in db if d['name'] in ('C_MTM_hb0.5', 'C_MTM_hb1.0', 'A_MTM_full', 'C_MTM_hb4.0')]
    zhang_dns = {}
    if len(mtm_hb) >= 3:
        mtm_hb.sort(key=lambda d: d['hat_beta'])
        hb = np.array([d['hat_beta'] for d in mtm_hb])
        rm = np.array([d['r_MR_rms'] for d in mtm_hb])
        sl, ic = np.polyfit(np.log(hb), np.log(np.maximum(rm, 1e-6)), 1)
        zhang_dns['MTM_hb_scan'] = {'hat_beta': hb.tolist(), 'r_MR_rms': rm.tolist(), 'power_law_exp': float(sl)}
    if mtm_aud_runs and all(nm in mtm_aud_runs and mtm_aud_runs[nm].get('converged') for nm in ('C_MTM_hb0.5', 'C_MTM_hb1.0', 'A_MTM_full', 'C_MTM_hb4.0')):
        hbs = np.array([0.5, 1.0, 2.0, 4.0])
        nms = ['C_MTM_hb0.5', 'C_MTM_hb1.0', 'A_MTM_full', 'C_MTM_hb4.0']
        def _get_late(nm):
            if nm == 'A_MTM_full' and 'A_MTM_full_t280' in mtm_aud_supp and mtm_aud_supp['A_MTM_full_t280'].get('converged'):
                return mtm_aud_supp['A_MTM_full_t280']['windows']['late_stationary']
            return mtm_aud_runs[nm]['windows']['late_stationary']
        rm_late = np.array([_get_late(nm)['r_MR_rms'] for nm in nms])
        qes_late = np.array([_get_late(nm)['Qe_es'] for nm in nms])
        sl_l = float(np.polyfit(np.log(hbs), np.log(np.maximum(rm_late, 1e-6)), 1)[0])
        sl_lo = float(np.log(rm_late[1] / rm_late[0]) / np.log(hbs[1] / hbs[0]))
        zhang_dns['MTM_hb_scan_late_stationary'] = {
            'hat_beta': hbs.tolist(), 'r_MR_rms': rm_late.tolist(), 'Qe_es': qes_late.tolist(),
            'power_law_exp': sl_l, 'low_beta_slope_0p5_to_1p0': sl_lo,
        }
    kbm_hb = [d for d in db if d['name'] in ('C_KBM_hb0.5', 'A_KBM_full', 'C_KBM_hb4.0')]
    if len(kbm_hb) >= 2:
        kbm_hb.sort(key=lambda d: d['hat_beta'])
        hb = np.array([d['hat_beta'] for d in kbm_hb])
        rm = np.array([d['r_MR_rms'] for d in kbm_hb])
        sl, ic = np.polyfit(np.log(hb), np.log(np.maximum(rm, 1e-6)), 1)
        zhang_dns['KBM_hb_scan'] = {'hat_beta': hb.tolist(), 'r_MR_rms': rm.tolist(), 'power_law_exp': float(sl)}

    print("\n=== QL CLOSURE LOO-CV SUMMARY (DNS DATABASE) ===")
    for k, v in ql_results.items():
        if k == 'nu15_saturation_sensitivity':
            continue
        print(f"  {k}: {v}")
    print("\n=== C_MTM_nu1.5 SATURATION SENSITIVITY (N=18 DNS DATABASE) ===")
    print(f"  {'Variant':32s} {'nu15':>5s} {'QL1':>7s} {'Const':>7s} {'ExpC':>7s} {'QL4':>7s} {'d(C-4)':>7s} {'StepP':>7s} {'QL5':>7s} {'N17:4/C':>12s} {'AICc(C/4)':>13s}")
    for vk, vv in ql_results['nu15_saturation_sensitivity'].items():
        print(f"  {vk:32s} {vv['Qe_em_nu15']:5.2f} {vv['QL1_rms_em_loo']:7.2f} {vv['regime_const_rms_em_loo']:7.2f} "
              f"{vv['exp_const_rms_em_loo']:7.2f} {vv['QL4_rms_em_loo']:7.2f} {vv['delta_const_minus_QL4_loo_pp']:+7.2f} "
              f"{vv['step_gated_power_rms_em_loo']:7.2f} {vv['QL5_mtm13_rms_em_loo']:7.2f} "
              f"{vv['no_hb0p5_N17_QL4_loo']:5.2f}/{vv['no_hb0p5_N17_regime_const_loo']:5.2f} "
              f"{vv['regime_const_AICc']:6.2f}/{vv['QL4_AICc']:6.2f}")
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
