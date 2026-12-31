#!/usr/bin/env python3
"""
Pillar 3a: Out-of-sample evaluation of mode-specific two-channel quasilinear
saturation closures on the extracted Najlaoui et al. (2025) JET #75225 GKW
dataset (N=13 total; 7 unsheared + 6 sheared; 5 identified cases + Fig. 13 spectra),
plus N=12 sensitivity (without high-leverage Case 12) and quantitative comparison
against Giacomin et al. (2025) and Zhang et al. (2026).

All nonlinear power-law fits (M3, M4, M3-hybrid) use multi-start L-BFGS-B
initialized from exact linear least squares across a grid of exponents alpha,
cross-checked against 1D variable projection to prevent premature termination.
"""
import json
import os
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import wilcoxon

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
DATA = json.load(open(os.path.join(DATA_DIR, 'najlaoui2025_extracted.json')))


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
    qe = {k: np.array([x[1][k] for x in e_rows]) for k in ['gkw_tot', 'tglf_tot', 'gkw_phi', 'tglf_phi', 'gkw_apar', 'tglf_apar']}
    qe['sh'] = np.array([x[0] for x in e_rows])
    qi = {k: np.array([x[1][k] for x in i_rows]) for k in ['gkw_tot', 'tglf_tot', 'gkw_phi', 'tglf_phi', 'gkw_apar', 'tglf_apar']}
    qi['sh'] = np.array([x[0] for x in i_rows])
    return qe, qi


def fit_m1(Xd, y, shm):
    p = Xd['phi_tglf']
    return np.array([float(np.dot(p, y) / max(np.dot(p, p), 1e-18))])


def pred_m1(th, Xd, shm):
    return th[0] * Xd['phi_tglf']


def fit_m2(Xd, y, shm):
    A = np.column_stack([Xd['phi_tglf'], shm * Xd['phi_tglf']])
    return np.linalg.lstsq(A, y, rcond=None)[0]


def pred_m2(th, Xd, shm):
    return (th[0] + th[1] * shm) * Xd['phi_tglf']


def _fit_m3_core(p, y, alpha_bounds=(0.2, 5.0), c_bounds=(0.0, 10.0), n_starts=12):
    """Multi-start L-BFGS-B + vectorized 1D variable-projection solver for y = c0 * p^alpha."""
    p = np.maximum(np.asarray(p, dtype=float), 1e-6)
    y = np.asarray(y, dtype=float)

    def vp_eval(alpha):
        pa = p ** alpha
        c = float(np.clip(np.dot(pa, y) / max(np.dot(pa, pa), 1e-30), c_bounds[0], c_bounds[1]))
        return float(np.sum((y - c * pa)**2)), c

    # Vectorized 1D variable-projection scan over alpha to find global basin(s)
    grid = np.linspace(alpha_bounds[0], alpha_bounds[1], 1001)
    PA = p[:, None] ** grid[None, :]
    denom = np.maximum(np.sum(PA * PA, axis=0), 1e-30)
    C_grid = np.clip((y @ PA) / denom, c_bounds[0], c_bounds[1])
    rss_grid = np.sum((y[:, None] - C_grid[None, :] * PA)**2, axis=0)
    idx = int(np.argmin(rss_grid))
    lo, hi = grid[max(0, idx - 2)], grid[min(len(grid) - 1, idx + 2)]
    opt = minimize_scalar(lambda a: vp_eval(a)[0], bounds=(lo, hi), method='bounded', options={'xatol': 1e-12})

    best_a = float(opt.x)
    best_rss, best_c = vp_eval(best_a)
    best_x = np.array([best_c, best_a], dtype=float)
    for a_end in alpha_bounds:
        r_e, c_e = vp_eval(a_end)
        if r_e < best_rss:
            best_rss, best_x = r_e, np.array([c_e, a_end], dtype=float)

    # Multi-start L-BFGS-B polish across exponent grid + VP optimum
    starts = list(np.linspace(alpha_bounds[0], alpha_bounds[1], n_starts)) + [float(best_x[1])]
    for a0 in starts:
        _, c0 = vp_eval(a0)
        sol = minimize(
            lambda th: np.sum((y - th[0] * (p ** th[1]))**2),
            [c0, a0],
            bounds=[c_bounds, alpha_bounds],
            method='L-BFGS-B',
            options={'ftol': 1e-15, 'gtol': 1e-12, 'maxiter': 2000},
        )
        if sol.fun < best_rss:
            best_rss, best_x = float(sol.fun), sol.x.copy()
    return best_x


def fit_m3(Xd, y, shm, alpha_bounds=(0.2, 5.0)):
    return _fit_m3_core(Xd['phi_tglf'], y, alpha_bounds=alpha_bounds)


def pred_m3(th, Xd, shm):
    return th[0] * (np.maximum(Xd['phi_tglf'], 1e-6) ** th[1])


def _fit_m4_core(p, y, shm, alpha_bounds=(0.2, 5.0), c0_bounds=(0.0, 10.0), cE_bounds=(-5.0, 10.0), n_starts=12):
    """Multi-start L-BFGS-B + vectorized 1D variable-projection solver for y = (c0 + cE*I_sh) * p^alpha."""
    p = np.maximum(np.asarray(p, dtype=float), 1e-6)
    y = np.asarray(y, dtype=float)
    shm = np.asarray(shm, dtype=float)
    m0 = (shm == 0.0)
    m1 = (shm == 1.0)

    def best_lin(alpha):
        pa = p ** alpha
        # Exact decoupled closed-form optimum on unsheared (c0) and sheared (c0+cE) subsets
        c0_u = float(np.dot(pa[m0], y[m0]) / max(np.dot(pa[m0], pa[m0]), 1e-30)) if np.any(m0) else 0.0
        c1_u = float(np.dot(pa[m1], y[m1]) / max(np.dot(pa[m1], pa[m1]), 1e-30)) if np.any(m1) else c0_u
        c0, cE = c0_u, c1_u - c0_u
        if not (c0_bounds[0] <= c0 <= c0_bounds[1] and cE_bounds[0] <= cE <= cE_bounds[1]):
            sol_c = minimize(
                lambda c: np.sum((y - (c[0] + c[1] * shm) * pa)**2),
                [np.clip(c0, *c0_bounds), np.clip(cE, *cE_bounds)],
                bounds=[c0_bounds, cE_bounds],
                method='L-BFGS-B',
                options={'ftol': 1e-15, 'gtol': 1e-12},
            )
            c0, cE = float(sol_c.x[0]), float(sol_c.x[1])
        return float(np.sum((y - (c0 + cE * shm) * pa)**2)), c0, cE

    # Vectorized 1D variable-projection scan over alpha
    grid = np.linspace(alpha_bounds[0], alpha_bounds[1], 1001)
    PA = p[:, None] ** grid[None, :]
    c0_g = (y[m0] @ PA[m0]) / np.maximum(np.sum(PA[m0]**2, axis=0), 1e-30) if np.any(m0) else np.zeros_like(grid)
    c1_g = (y[m1] @ PA[m1]) / np.maximum(np.sum(PA[m1]**2, axis=0), 1e-30) if np.any(m1) else c0_g
    c0_g = np.clip(c0_g, *c0_bounds)
    cE_g = np.clip(c1_g - c0_g, *cE_bounds)
    pred_g = (c0_g[None, :] + shm[:, None] * cE_g[None, :]) * PA
    rss_grid = np.sum((y[:, None] - pred_g)**2, axis=0)
    idx = int(np.argmin(rss_grid))
    lo, hi = grid[max(0, idx - 2)], grid[min(len(grid) - 1, idx + 2)]
    opt = minimize_scalar(lambda a: best_lin(a)[0], bounds=(lo, hi), method='bounded', options={'xatol': 1e-12})

    best_a = float(opt.x)
    best_rss, best_c0, best_cE = best_lin(best_a)
    best_x = np.array([best_c0, best_cE, best_a], dtype=float)
    for a_end in alpha_bounds:
        r_e, c0_e, cE_e = best_lin(a_end)
        if r_e < best_rss:
            best_rss, best_x = r_e, np.array([c0_e, cE_e, a_end], dtype=float)

    # Multi-start L-BFGS-B polish across exponent grid + VP optimum
    starts = list(np.linspace(alpha_bounds[0], alpha_bounds[1], n_starts)) + [float(best_x[2])]
    for a0 in starts:
        _, c0, cE = best_lin(a0)
        sol = minimize(
            lambda th: np.sum((y - (th[0] + th[1] * shm) * (p ** th[2]))**2),
            [c0, cE, a0],
            bounds=[c0_bounds, cE_bounds, alpha_bounds],
            method='L-BFGS-B',
            options={'ftol': 1e-15, 'gtol': 1e-12, 'maxiter': 2000},
        )
        if sol.fun < best_rss:
            best_rss, best_x = float(sol.fun), sol.x.copy()
    return best_x


def fit_m4(Xd, y, shm, alpha_bounds=(0.2, 5.0)):
    return _fit_m4_core(Xd['phi_tglf'], y, shm, alpha_bounds=alpha_bounds)


def pred_m4(th, Xd, shm):
    return (th[0] + th[1] * shm) * (np.maximum(Xd['phi_tglf'], 1e-6) ** th[2])


def eval_model_cv(name, predict_fn, fit_fn, X, y_tot, y_apar, k_params, sh_mask, y_phi_pred):
    n = len(y_tot)
    theta_full = fit_fn(X, y_apar, sh_mask)
    apar_full = predict_fn(theta_full, X, sh_mask)
    tot_full = y_phi_pred + apar_full
    apar_loo = np.zeros(n)
    fold_thetas = []
    for i in range(n):
        tr = np.ones(n, dtype=bool); tr[i] = False
        Xtr = {k: v[tr] for k, v in X.items()}
        Xte = {k: v[i:i+1] for k, v in X.items()}
        th = fit_fn(Xtr, y_apar[tr], sh_mask[tr])
        fold_thetas.append([float(t) for t in np.atleast_1d(th)])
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
        'fold_thetas': fold_thetas,
        'rms_tot_full': eq11_rms(y_tot, tot_full),
        'rms_tot_loo': eq11_rms(y_tot, tot_loo),
        'rms_apar_full': eq11_rms(y_apar, apar_full),
        'rms_apar_loo': eq11_rms(y_apar, apar_loo),
        'mae_tot_loo': float(np.mean(np.abs(y_tot - tot_loo))),
        'medae_tot_loo': float(np.median(np.abs(y_tot - tot_loo))),
        'mae_apar_loo': float(np.mean(np.abs(y_apar - apar_loo))),
        'AICc': aicc, 'BIC': bic,
        'cross_regime_rms_tot': cross,
        'loo_pred_tot': tot_loo.tolist(),
        'loo_pred_apar': apar_loo.tolist(),
    }


def run_benchmark_subset(qe_sub, alpha_bounds=(0.2, 5.0)):
    y_tot, y_apar, y_phi_tglf, sh = qe_sub['gkw_tot'], qe_sub['gkw_apar'], qe_sub['tglf_phi'], qe_sub['sh']
    X = {'phi_tglf': y_phi_tglf, 'phi_gkw': qe_sub['gkw_phi']}
    res = [
        {'model': 'Baseline TGLF (SAT2, Table IV)', 'k': 0, 'theta_full': [],
         'rms_tot_full': eq11_rms(y_tot, qe_sub['tglf_tot']), 'rms_tot_loo': eq11_rms(y_tot, qe_sub['tglf_tot']),
         'rms_apar_full': eq11_rms(y_apar, qe_sub['tglf_apar']), 'rms_apar_loo': eq11_rms(y_apar, qe_sub['tglf_apar']),
         'mae_tot_loo': float(np.mean(np.abs(y_tot - qe_sub['tglf_tot']))),
         'medae_tot_loo': float(np.median(np.abs(y_tot - qe_sub['tglf_tot']))),
         'mae_apar_loo': float(np.mean(np.abs(y_apar - qe_sub['tglf_apar']))),
         'AICc': aicc_bic(y_tot, qe_sub['tglf_tot'], 0)[0], 'BIC': aicc_bic(y_tot, qe_sub['tglf_tot'], 0)[1], 'cross_regime_rms_tot': {}},
        {'model': 'TGLF phi only (Apar=0)', 'k': 0, 'theta_full': [],
         'rms_tot_full': eq11_rms(y_tot, y_phi_tglf), 'rms_tot_loo': eq11_rms(y_tot, y_phi_tglf),
         'rms_apar_full': eq11_rms(y_apar, np.zeros_like(y_apar)), 'rms_apar_loo': eq11_rms(y_apar, np.zeros_like(y_apar)),
         'mae_tot_loo': float(np.mean(np.abs(y_tot - y_phi_tglf))),
         'medae_tot_loo': float(np.median(np.abs(y_tot - y_phi_tglf))),
         'mae_apar_loo': float(np.mean(np.abs(y_apar))),
         'AICc': aicc_bic(y_tot, y_phi_tglf, 0)[0], 'BIC': aicc_bic(y_tot, y_phi_tglf, 0)[1], 'cross_regime_rms_tot': {}},
    ]
    res.append(eval_model_cv('M1: c0 * Qe_phi (1p)', pred_m1, fit_m1, X, y_tot, y_apar, 1, sh, y_phi_tglf))
    res.append(eval_model_cv('M2: (c0 + cE*I_sh) * Qe_phi (2p)', pred_m2, fit_m2, X, y_tot, y_apar, 2, sh, y_phi_tglf))
    res.append(eval_model_cv('M3: c0 * Qe_phi^alpha (2p)', pred_m3, lambda Xd, y, shm: fit_m3(Xd, y, shm, alpha_bounds=alpha_bounds), X, y_tot, y_apar, 2, sh, y_phi_tglf))
    res.append(eval_model_cv('M4: (c0+cE*I_sh)*Qe_phi^alpha (3p)', pred_m4, lambda Xd, y, shm: fit_m4(Xd, y, shm, alpha_bounds=alpha_bounds), X, y_tot, y_apar, 3, sh, y_phi_tglf))

    X_gkw = {'phi_tglf': qe_sub['gkw_phi']}
    hyb = [
        eval_model_cv('M1-hybrid: c0 * Qe_phi_GKW (1p)', pred_m1, fit_m1, X_gkw, y_tot, y_apar, 1, sh, qe_sub['gkw_phi']),
        eval_model_cv('M2-hybrid: (c0+cE*I_sh) * Qe_phi_GKW (2p)', pred_m2, fit_m2, X_gkw, y_tot, y_apar, 2, sh, qe_sub['gkw_phi']),
        eval_model_cv('M3-hybrid: c0 * Qe_phi_GKW^alpha (2p)', pred_m3, lambda Xd, y, shm: fit_m3(Xd, y, shm, alpha_bounds=alpha_bounds), X_gkw, y_tot, y_apar, 2, sh, qe_sub['gkw_phi']),
    ]
    return res, hyb


def main():
    qe, qi = build_arrays()
    res, hyb = run_benchmark_subset(qe, alpha_bounds=(0.2, 5.0))
    m1_g, m2_g, m3_g = hyb

    # N=12 subset excluding high-leverage Case 12 (last sheared point, index 12, gkw_tot=28.577)
    qe12 = {k: v[:12] for k, v in qe.items()}
    res12, hyb12 = run_benchmark_subset(qe12, alpha_bounds=(0.2, 5.0))
    res12_wide, hyb12_wide = run_benchmark_subset(qe12, alpha_bounds=(0.2, 20.0))

    # Case 12 leverage diagnostics
    m4_13 = next(r for r in res if r['model'].startswith('M4:'))
    m3h_13 = m3_g
    case12_audit = {
        'case12_index': 12,
        'case12_gkw_tot': float(qe['gkw_tot'][12]),
        'case12_gkw_phi': float(qe['gkw_phi'][12]),
        'case12_gkw_apar': float(qe['gkw_apar'][12]),
        'case12_share_sum_Qe_tot_sq_pct': float(100.0 * qe['gkw_tot'][12]**2 / np.sum(qe['gkw_tot']**2)),
        'case12_share_sum_Qe_apar_sq_pct': float(100.0 * qe['gkw_apar'][12]**2 / np.sum(qe['gkw_apar']**2)),
        'M3h_fold12_theta': m3h_13['fold_thetas'][12],
        'M3h_fold12_pred_tot': float(m3h_13['loo_pred_tot'][12]),
        'M3h_fold12_pred_apar': float(m3h_13['loo_pred_apar'][12]),
        'M3h_fold12_rel_err_tot_pct': float(100.0 * (m3h_13['loo_pred_tot'][12] / qe['gkw_tot'][12] - 1.0)),
        'M4_fold12_theta': m4_13['fold_thetas'][12],
        'M4_fold12_pred_tot': float(m4_13['loo_pred_tot'][12]),
        'M4_fold12_pred_apar': float(m4_13['loo_pred_apar'][12]),
        'M4_fold12_rel_err_tot_pct': float(100.0 * (m4_13['loo_pred_tot'][12] / qe['gkw_tot'][12] - 1.0)),
        'N12_M4_wide_alpha_loo_tot_pct': float(next(r for r in res12_wide if r['model'].startswith('M4:'))['rms_tot_loo']),
        'N12_M4_wide_alpha_loo_apar_pct': float(next(r for r in res12_wide if r['model'].startswith('M4:'))['rms_apar_loo']),
        'N12_M3h_wide_alpha_loo_tot_pct': float(hyb12_wide[2]['rms_tot_loo']),
        'N12_M3h_wide_alpha_loo_apar_pct': float(hyb12_wide[2]['rms_apar_loo']),
    }

    # Qi 1-parameter scale correction
    p_i, y_i = qi['tglf_tot'], qi['gkw_tot']
    ci_full = float(np.dot(p_i, y_i) / np.dot(p_i, p_i))
    qi_loo = np.array([
        float(np.dot(p_i[np.arange(len(y_i)) != k], y_i[np.arange(len(y_i)) != k])
              / np.dot(p_i[np.arange(len(y_i)) != k], p_i[np.arange(len(y_i)) != k])) * p_i[k]
        for k in range(len(y_i))
    ])
    qi_res = {'baseline_rms': eq11_rms(y_i, p_i), 'scaled_c': ci_full,
              'scaled_rms_full': eq11_rms(y_i, ci_full * p_i), 'scaled_rms_loo': eq11_rms(y_i, qi_loo)}

    # Bootstrap 95% CI on M2 (N=13 and N=12)
    def boot_m2_ci(y_phi, y_ap, shm, seed=42):
        rng = np.random.default_rng(seed)
        n = len(y_ap)
        th_b = np.zeros((2000, 2))
        for b in range(2000):
            idx = rng.integers(0, n, size=n)
            if np.sum(shm[idx] == 0) == 0 or np.sum(shm[idx] == 1) == 0:
                idx = np.arange(n)
            th_b[b] = fit_m2({'phi_tglf': y_phi[idx]}, y_ap[idx], shm[idx])
        return {
            'c0_ci95': [float(np.percentile(th_b[:, 0], 2.5)), float(np.percentile(th_b[:, 0], 97.5))],
            'cE_ci95': [float(np.percentile(th_b[:, 1], 2.5)), float(np.percentile(th_b[:, 1], 97.5))],
        }
    boot_m2 = boot_m2_ci(qe['tglf_phi'], qe['gkw_apar'], qe['sh'])
    boot_m2_n12 = boot_m2_ci(qe12['tglf_phi'], qe12['gkw_apar'], qe12['sh'])

    # Paired bootstrap 95% CI & sign-flip permutation tests for M4 vs Baseline TGLF and M1 (N=13 & N=12)
    def paired_loo_test(y_true, p_base, p_mod, seed=42):
        y_true = np.asarray(y_true, float); p_base = np.asarray(p_base, float); p_mod = np.asarray(p_mod, float)
        d = (y_true - p_base)**2 - (y_true - p_mod)**2
        n = len(y_true)
        rng = np.random.default_rng(seed)
        idx_mat = rng.integers(0, n, size=(4000, n))
        boots = [eq11_rms(y_true[i], p_base[i]) - eq11_rms(y_true[i], p_mod[i]) for i in idx_mat if np.sum(y_true[i]**2) > 1e-12]
        signs = rng.choice([-1.0, 1.0], size=(20000, n))
        perm_p = float(np.mean(np.abs(signs @ d) >= abs(float(np.sum(d))) - 1e-15))
        _, w_p = wilcoxon(d) if np.any(d != 0) else (0.0, 1.0)
        return {
            'delta_pp': float(eq11_rms(y_true, p_base) - eq11_rms(y_true, p_mod)),
            'boot_ci95_pp': [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
            'perm_p_2sided': perm_p,
            'wilcoxon_p': float(w_p),
            'wins': int(np.sum(np.abs(y_true - p_mod) < np.abs(y_true - p_base))),
            'n': n,
        }
    m1_13 = next(r for r in res if r['model'].startswith('M1:'))
    m4_12 = next(r for r in res12 if r['model'].startswith('M4:'))
    m1_12 = next(r for r in res12 if r['model'].startswith('M1:'))
    paired_m4 = {
        'N13_M4_vs_TGLF': paired_loo_test(qe['gkw_tot'], qe['tglf_tot'], m4_13['loo_pred_tot']),
        'N13_M4_vs_M1':   paired_loo_test(qe['gkw_tot'], m1_13['loo_pred_tot'], m4_13['loo_pred_tot']),
        'N12_M4_vs_TGLF': paired_loo_test(qe12['gkw_tot'], qe12['tglf_tot'], m4_12['loo_pred_tot']),
        'N12_M4_vs_M1':   paired_loo_test(qe12['gkw_tot'], m1_12['loo_pred_tot'], m4_12['loo_pred_tot']),
    }

    # Identified 5 cases
    ic = DATA['identified_cases']
    ic_summary = [{'case': c['case'], 'R_LTi': c['R_LTi'], 'R_LTe': c['R_LTe'], 'gE': c['gamma_EN'],
                   'ratio_Apar_over_phi': round(c['Qe_apar_gkw'] / c['Qe_phi_gkw'], 4),
                   'flutter_frac_pct': round(100 * c['Qe_apar_gkw'] / c['Qe_gkw'], 2)} for c in ic]
    u314 = [c for c in ic if c['case'] in (3, 1, 4)]
    x314 = np.array([c['R_LTe'] for c in u314]); y314 = np.array([c['Qe_apar_gkw'] / c['Qe_phi_gkw'] for c in u314])
    sl314, ic314 = np.polyfit(x314, y314, 1)
    r2_314 = 1.0 - np.sum((y314 - (sl314 * x314 + ic314))**2) / np.sum((y314 - y314.mean())**2)

    # Zhang et al. 2026 check
    pj = DATA['jet_75225_rho015_params']; q_jet = 1.1
    beta_e_est = 0.032 / (1.0 + pj['Ti_Te'] * (pj['ni_ne'] + pj['nc_ne']))
    zhang_cmp = {'q_jet_rho015': q_jet, 'beta_tot_pct': 3.2, 'beta_e_est_pct': round(100 * beta_e_est, 3),
                 'q2_beta_tot': round(q_jet**2 * 0.032, 4), 'q2_beta_e_est': round(q_jet**2 * beta_e_est, 4),
                 'zhang2026_CBC_C_nl': 0.014, 'zhang2026_ST40_C_nl': 0.049,
                 'ratio_to_CBC_C_nl': round((q_jet**2 * beta_e_est) / 0.014, 2)}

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
                   'Qe_pairs_nl_vs_ql_vs_phi': [[round(float(a), 3), round(float(b), 3), round(float(c), 3)] for a, b, c in zip(ge_gkw, ge_ql, ge_phi)]}

    print("=== NAJLAOUI 2025 (N=13) TWO-CHANNEL CLOSURE BENCHMARK (MULTI-START LOO-CV) ===")
    print(f"{'Model':42s} {'k':>2s} {'TotFull%':>9s} {'TotLOO%':>8s} {'AprFull%':>9s} {'AprLOO%':>8s} {'AICc':>7s} {'BIC':>7s}  Params")
    for r in res + hyb:
        print(f"{r['model']:42s} {r['k']:2d} {r['rms_tot_full']:9.2f} {r['rms_tot_loo']:8.2f} {r['rms_apar_full']:9.2f} {r['rms_apar_loo']:8.2f} {r['AICc']:7.2f} {r['BIC']:7.2f}  {[round(t, 4) for t in r['theta_full']]}")

    print("\n=== NAJLAOUI 2025 (N=12, WITHOUT CASE 12) SENSITIVITY BENCHMARK ===")
    print(f"{'Model':42s} {'k':>2s} {'TotFull%':>9s} {'TotLOO%':>8s} {'AprFull%':>9s} {'AprLOO%':>8s} {'AICc':>7s} {'BIC':>7s}  Params")
    for r in res12 + hyb12:
        print(f"{r['model']:42s} {r['k']:2d} {r['rms_tot_full']:9.2f} {r['rms_tot_loo']:8.2f} {r['rms_apar_full']:9.2f} {r['rms_apar_loo']:8.2f} {r['AICc']:7.2f} {r['BIC']:7.2f}  {[round(t, 4) for t in r['theta_full']]}")

    print("\nCase-12 leverage audit:", json.dumps(case12_audit, indent=2))
    print("M1 cross-regime:", {k: round(v, 2) for k, v in res[2]['cross_regime_rms_tot'].items()})
    print("M2 bootstrap 95% CI (N=13):", boot_m2)
    print("M2 bootstrap 95% CI (N=12):", boot_m2_n12)
    print("Qi 1-param scaling:", qi_res)
    print("Identified 5 cases:", ic_summary)
    print(f"Cases 3,1,4 Apar/phi vs R/LTe: slope={sl314:.3f}, intercept={ic314:.3f}, R2={r2_314:.4f}, R/LTe_crit={-ic314/sl314:.2f}")
    print("Zhang 2026 check:", zhang_cmp)
    print("GKW-QL transposed fix:", gkwql_check)

    out_path = os.path.join(DATA_DIR, 'najlaoui_closure_results.json')
    with open(out_path, 'w') as f:
        json.dump({
            'models_tglf_phi_base': res,
            'models_gkw_phi_hybrid': hyb,
            'n12_without_case12': {
                'models_tglf_phi_base': res12,
                'models_gkw_phi_hybrid': hyb12,
                'm2_bootstrap_ci95': boot_m2_n12,
                'wide_alpha_bounds_note': {
                    'M4_loo_tot_pct': case12_audit['N12_M4_wide_alpha_loo_tot_pct'],
                    'M4_loo_apar_pct': case12_audit['N12_M4_wide_alpha_loo_apar_pct'],
                    'M3h_loo_tot_pct': case12_audit['N12_M3h_wide_alpha_loo_tot_pct'],
                    'M3h_loo_apar_pct': case12_audit['N12_M3h_wide_alpha_loo_apar_pct'],
                },
            },
            'case12_leverage_audit': case12_audit,
            'paired_m4_tests': paired_m4,
            'm2_bootstrap_ci95': boot_m2,
            'qi_1param_scaling': qi_res,
            'identified_cases_flutter': ic_summary,
            'unsheared_314_linear_fit': {'slope': float(sl314), 'intercept': float(ic314), 'R2': float(r2_314), 'R_LTe_crit_est': float(-ic314 / sl314)},
            'zhang2026_threshold_check': zhang_cmp,
            'fig13_spectral_summary': spec_summary,
            'gkw_ql_transposed_fix_check': gkwql_check,
        }, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == '__main__':
    main()
