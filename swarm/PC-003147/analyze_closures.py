#!/usr/bin/env python3
"""
Pillar 3a: Out-of-sample evaluation of mode-specific two-channel quasilinear
saturation closures on the extracted Najlaoui et al. (2025) JET #75225 GKW
dataset (N=13 total; 7 unsheared + 6 sheared; 5 identified cases + Fig. 13 spectra),
plus quantitative comparison against Giacomin et al. (2025) and Zhang et al. (2026).
"""
import json
import numpy as np
from scipy.optimize import minimize

DATA = json.load(open('submission/PC-003147/data/najlaoui2025_extracted.json'))

def eq11_rms(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    return float(100.0 * np.sqrt(np.sum((y_true - y_pred)**2) / np.sum(y_true**2)))

def aicc_bic(y_true, y_pred, k_params):
    n = len(y_true)
    rss = max(float(np.sum((y_true - y_pred)**2)), 1e-18)
    aic = n * np.log(rss / n) + 2 * k_params
    aicc = aic + (2 * k_params * (k_params + 1)) / max(n - k_params - 1, 1)
    bic = n * np.log(rss / n) + k_params * np.log(n)
    return float(aicc), float(bic)

def build_arrays():
    eu = DATA['all_channels_p12']['Q_e_unsheared']
    es = DATA['all_channels_p12']['Q_e_sheared']
    iu = DATA['all_channels_p12']['Q_i_unsheared']
    is_ = DATA['all_channels_p12']['Q_i_sheared']
    e_rows = [(0.0, r) for r in eu] + [(1.0, r) for r in es]
    i_rows = [(0.0, r) for r in iu] + [(1.0, r) for r in is_]
    qe = {k: np.array([x[1][k] for x in e_rows]) for k in ['gkw_tot','tglf_tot','gkw_phi','tglf_phi','gkw_apar','tglf_apar']}
    qe['sh'] = np.array([x[0] for x in e_rows])
    qi = {k: np.array([x[1][k] for x in i_rows]) for k in ['gkw_tot','tglf_tot','gkw_phi','tglf_phi','gkw_apar','tglf_apar']}
    qi['sh'] = np.array([x[0] for x in i_rows])
    return qe, qi

def eval_model_cv(name, predict_fn, fit_fn, X, y_tot, y_apar, k_params, sh_mask, y_phi_pred):
    n = len(y_tot)
    theta_full = fit_fn(X, y_apar, sh_mask)
    apar_full = predict_fn(theta_full, X, sh_mask)
    tot_full = y_phi_pred + apar_full
    apar_loo = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, dtype=bool); tr[i] = False
        Xtr = {k: v[tr] for k, v in X.items()}
        Xte = {k: v[i:i+1] for k, v in X.items()}
        th = fit_fn(Xtr, y_apar[tr], sh_mask[tr])
        apar_loo[i] = predict_fn(th, Xte, sh_mask[i:i+1])[0]
    tot_loo = y_phi_pred + apar_loo
    aicc, bic = aicc_bic(y_tot, tot_full, k_params)
    cross = {}
    if k_params <= 1:
        for lbl, tr_val in [('train_uns->test_sh', 0.0), ('train_sh->test_uns', 1.0)]:
            tr = (sh_mask == tr_val); te = ~tr
            th = fit_fn({k: v[tr] for k, v in X.items()}, y_apar[tr], sh_mask[tr])
            ap = predict_fn(th, {k: v[te] for k, v in X.items()}, sh_mask[te])
            cross[lbl] = eq11_rms(y_tot[te], y_phi_pred[te] + ap)
    return {
        'model': name, 'k': k_params,
        'theta_full': [float(t) for t in np.atleast_1d(theta_full)],
        'rms_tot_full': eq11_rms(y_tot, tot_full),
        'rms_tot_loo': eq11_rms(y_tot, tot_loo),
        'rms_apar_full': eq11_rms(y_apar, apar_full),
        'rms_apar_loo': eq11_rms(y_apar, apar_loo),
        'AICc': aicc, 'BIC': bic,
        'cross_regime_rms_tot': cross,
        'loo_pred_tot': tot_loo.tolist(),
        'loo_pred_apar': apar_loo.tolist(),
    }

def main():
    qe, qi = build_arrays()
    y_tot, y_apar, y_phi_tglf, sh = qe['gkw_tot'], qe['gkw_apar'], qe['tglf_phi'], qe['sh']
    X = {'phi_tglf': y_phi_tglf, 'phi_gkw': qe['gkw_phi']}
    res = [
        {'model': 'Baseline TGLF (SAT2, Table IV)', 'k': 0, 'theta_full': [],
         'rms_tot_full': eq11_rms(y_tot, qe['tglf_tot']), 'rms_tot_loo': eq11_rms(y_tot, qe['tglf_tot']),
         'rms_apar_full': eq11_rms(y_apar, qe['tglf_apar']), 'rms_apar_loo': eq11_rms(y_apar, qe['tglf_apar']),
         'AICc': aicc_bic(y_tot, qe['tglf_tot'], 0)[0], 'BIC': aicc_bic(y_tot, qe['tglf_tot'], 0)[1], 'cross_regime_rms_tot': {}},
        {'model': 'TGLF phi only (Apar=0)', 'k': 0, 'theta_full': [],
         'rms_tot_full': eq11_rms(y_tot, y_phi_tglf), 'rms_tot_loo': eq11_rms(y_tot, y_phi_tglf),
         'rms_apar_full': eq11_rms(y_apar, np.zeros_like(y_apar)), 'rms_apar_loo': eq11_rms(y_apar, np.zeros_like(y_apar)),
         'AICc': aicc_bic(y_tot, y_phi_tglf, 0)[0], 'BIC': aicc_bic(y_tot, y_phi_tglf, 0)[1], 'cross_regime_rms_tot': {}},
    ]
    def fit_m1(Xd, y, shm):
        p = Xd['phi_tglf']
        return np.array([float(np.dot(p, y) / max(np.dot(p, p), 1e-18))])
    pred_m1 = lambda th, Xd, shm: th[0] * Xd['phi_tglf']
    res.append(eval_model_cv('M1: c0 * Qe_phi (1p)', pred_m1, fit_m1, X, y_tot, y_apar, 1, sh, y_phi_tglf))

    def fit_m2(Xd, y, shm):
        A = np.column_stack([Xd['phi_tglf'], shm * Xd['phi_tglf']])
        return np.linalg.lstsq(A, y, rcond=None)[0]
    pred_m2 = lambda th, Xd, shm: (th[0] + th[1] * shm) * Xd['phi_tglf']
    res.append(eval_model_cv('M2: (c0 + cE*I_sh) * Qe_phi (2p)', pred_m2, fit_m2, X, y_tot, y_apar, 2, sh, y_phi_tglf))

    def fit_m3(Xd, y, shm):
        p = np.maximum(Xd['phi_tglf'], 1e-6)
        sol = minimize(lambda th: np.sum((y - th[0] * (p ** th[1]))**2), [0.3, 1.5], bounds=[(0.0, 10.0), (0.2, 5.0)])
        return sol.x
    pred_m3 = lambda th, Xd, shm: th[0] * (np.maximum(Xd['phi_tglf'], 1e-6) ** th[1])
    res.append(eval_model_cv('M3: c0 * Qe_phi^alpha (2p)', pred_m3, fit_m3, X, y_tot, y_apar, 2, sh, y_phi_tglf))

    def fit_m4(Xd, y, shm):
        p = np.maximum(Xd['phi_tglf'], 1e-6)
        sol = minimize(lambda th: np.sum((y - (th[0] + th[1]*shm) * (p ** th[2]))**2), [0.1, 0.2, 1.5], bounds=[(0.0, 10.0), (-5.0, 10.0), (0.2, 5.0)])
        return sol.x
    pred_m4 = lambda th, Xd, shm: (th[0] + th[1] * shm) * (np.maximum(Xd['phi_tglf'], 1e-6) ** th[2])
    res.append(eval_model_cv('M4: (c0+cE*I_sh)*Qe_phi^alpha (3p)', pred_m4, fit_m4, X, y_tot, y_apar, 3, sh, y_phi_tglf))

    X_gkw = {'phi_tglf': qe['gkw_phi']}
    m1_g = eval_model_cv('M1-hybrid: c0 * Qe_phi_GKW (1p)', pred_m1, fit_m1, X_gkw, y_tot, y_apar, 1, sh, qe['gkw_phi'])
    m2_g = eval_model_cv('M2-hybrid: (c0+cE*I_sh) * Qe_phi_GKW (2p)', pred_m2, fit_m2, X_gkw, y_tot, y_apar, 2, sh, qe['gkw_phi'])
    m3_g = eval_model_cv('M3-hybrid: c0 * Qe_phi_GKW^alpha (2p)', pred_m3, fit_m3, X_gkw, y_tot, y_apar, 2, sh, qe['gkw_phi'])

    # Qi 1-parameter scale correction
    p_i, y_i = qi['tglf_tot'], qi['gkw_tot']
    ci_full = float(np.dot(p_i, y_i) / np.dot(p_i, p_i))
    qi_loo = np.array([float(np.dot(p_i[np.arange(len(y_i))!=k], y_i[np.arange(len(y_i))!=k]) / np.dot(p_i[np.arange(len(y_i))!=k], p_i[np.arange(len(y_i))!=k])) * p_i[k] for k in range(len(y_i))])
    qi_res = {'baseline_rms': eq11_rms(y_i, p_i), 'scaled_c': ci_full, 'scaled_rms_full': eq11_rms(y_i, ci_full * p_i), 'scaled_rms_loo': eq11_rms(y_i, qi_loo)}

    # Bootstrap 95% CI on M2
    rng = np.random.default_rng(42)
    th_m2_b = np.zeros((2000, 2))
    for b in range(2000):
        idx = rng.integers(0, len(y_tot), size=len(y_tot))
        if np.sum(sh[idx]==0)==0 or np.sum(sh[idx]==1)==0: idx = np.arange(len(y_tot))
        th_m2_b[b] = fit_m2({'phi_tglf': y_phi_tglf[idx]}, y_apar[idx], sh[idx])
    boot_m2 = {
        'c0_ci95': [float(np.percentile(th_m2_b[:,0], 2.5)), float(np.percentile(th_m2_b[:,0], 97.5))],
        'cE_ci95': [float(np.percentile(th_m2_b[:,1], 2.5)), float(np.percentile(th_m2_b[:,1], 97.5))],
    }

    # Identified 5 cases
    ic = DATA['identified_cases']
    ic_summary = [{'case': c['case'], 'R_LTi': c['R_LTi'], 'R_LTe': c['R_LTe'], 'gE': c['gamma_EN'],
                   'ratio_Apar_over_phi': round(c['Qe_apar_gkw']/c['Qe_phi_gkw'], 4),
                   'flutter_frac_pct': round(100*c['Qe_apar_gkw']/c['Qe_gkw'], 2)} for c in ic]
    u314 = [c for c in ic if c['case'] in (3, 1, 4)]
    x314 = np.array([c['R_LTe'] for c in u314]); y314 = np.array([c['Qe_apar_gkw']/c['Qe_phi_gkw'] for c in u314])
    sl314, ic314 = np.polyfit(x314, y314, 1)
    r2_314 = 1.0 - np.sum((y314 - (sl314*x314 + ic314))**2) / np.sum((y314 - y314.mean())**2)

    # Zhang et al. 2026 check
    pj = DATA['jet_75225_rho015_params']; q_jet = 1.1
    beta_e_est = 0.032 / (1.0 + pj['Ti_Te'] * (pj['ni_ne'] + pj['nc_ne']))
    zhang_cmp = {'q_jet_rho015': q_jet, 'beta_tot_pct': 3.2, 'beta_e_est_pct': round(100*beta_e_est, 3),
                 'q2_beta_tot': round(q_jet**2 * 0.032, 4), 'q2_beta_e_est': round(q_jet**2 * beta_e_est, 4),
                 'zhang2026_CBC_C_nl': 0.014, 'zhang2026_ST40_C_nl': 0.049,
                 'ratio_to_CBC_C_nl': round((q_jet**2 * beta_e_est)/0.014, 2)}

    # Fig. 13 spectra summary
    spec_summary = {}
    for cn, sp in DATA['fig13_Qe_spectra_clean'].items():
        row = {}
        for k in ['gkw_phi', 'gkw_apar', 'tglf_phi']:
            arr = np.array(sp[k]); m = arr[:, 0] >= 0.40
            slope = float(np.polyfit(np.log(arr[m, 0]), np.log(np.maximum(arr[m, 1], 1e-4)), 1)[0])
            dk = float(np.median(np.diff(arr[:, 0])))
            row[k] = {'integral': float(np.sum(arr[:, 1]) * dk), 'ky_peak': float(arr[np.argmax(arr[:, 1]), 0]), 'tail_slope_ky_ge_04': slope}
        spec_summary[cn] = row

    # GKW-QL (transposed axes fix)
    eu = DATA['all_channels_p12']['Q_e_unsheared']; iu = DATA['all_channels_p12']['Q_i_unsheared']
    ge_gkw = np.array([x['gkw_tot'] for x in eu if x['gkw_ql'] is not None])
    ge_ql  = np.array([x['gkw_ql']  for x in eu if x['gkw_ql'] is not None])
    ge_phi = np.array([x['gkw_phi'] for x in eu if x['gkw_ql'] is not None])
    gi_gkw = np.array([x['gkw_tot'] for x in iu if x['gkw_ql'] is not None])
    gi_ql  = np.array([x['gkw_ql']  for x in iu if x['gkw_ql'] is not None])
    gkwql_check = {'N': int(len(ge_gkw)), 'Qe_rms_pct': eq11_rms(ge_gkw, ge_ql), 'Qe_phi_rms_pct': eq11_rms(ge_phi, ge_ql), 'Qi_rms_pct': eq11_rms(gi_gkw, gi_ql),
                   'Qe_pairs_nl_vs_ql_vs_phi': [[round(float(a),3), round(float(b),3), round(float(c),3)] for a,b,c in zip(ge_gkw, ge_ql, ge_phi)]}

    print("=== NAJLAOUI 2025 (N=13) TWO-CHANNEL CLOSURE BENCHMARK (STRICT LOO-CV) ===")
    print(f"{'Model':40s} {'k':>2s} {'TotFull%':>9s} {'TotLOO%':>8s} {'AprFull%':>9s} {'AprLOO%':>8s} {'AICc':>7s} {'BIC':>7s}  Params")
    for r in res + [m1_g, m2_g, m3_g]:
        print(f"{r['model']:40s} {r['k']:2d} {r['rms_tot_full']:9.2f} {r['rms_tot_loo']:8.2f} {r['rms_apar_full']:9.2f} {r['rms_apar_loo']:8.2f} {r['AICc']:7.2f} {r['BIC']:7.2f}  {[round(t,3) for t in r['theta_full']]}")
    print("M1 cross-regime:", {k: round(v,2) for k,v in res[2]['cross_regime_rms_tot'].items()})
    print("M2 bootstrap 95% CI:", boot_m2)
    print("Qi 1-param scaling:", qi_res)
    print("Identified 5 cases:", ic_summary)
    print(f"Cases 3,1,4 Apar/phi vs R/LTe: slope={sl314:.3f}, intercept={ic314:.3f}, R2={r2_314:.4f}, R/LTe_crit={-ic314/sl314:.2f}")
    print("Zhang 2026 check:", zhang_cmp)
    print("GKW-QL transposed fix:", gkwql_check)

    with open('submission/PC-003147/data/najlaoui_closure_results.json', 'w') as f:
        json.dump({'models_tglf_phi_base': res, 'models_gkw_phi_hybrid': [m1_g, m2_g, m3_g], 'm2_bootstrap_ci95': boot_m2,
                   'qi_1param_scaling': qi_res, 'identified_cases_flutter': ic_summary,
                   'unsheared_314_linear_fit': {'slope': float(sl314), 'intercept': float(ic314), 'R2': float(r2_314), 'R_LTe_crit_est': float(-ic314/sl314)},
                   'zhang2026_threshold_check': zhang_cmp, 'fig13_spectral_summary': spec_summary,
                   'gkw_ql_transposed_fix_check': gkwql_check}, f, indent=2)

if __name__ == '__main__':
    main()
