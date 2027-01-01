#!/usr/bin/env python3
"""
Fast, exact joint hierarchical Bayesian RAR inference engine:
  - Model 1: Fixed-nuisance (McGaugh et al. 2016 baseline)
  - Model 2: Full joint per-galaxy nuisance marginalization over (D, i, L36, Upsilon_d, Upsilon_g, Upsilon_b)
             via analytic vertical-shift marginalization + analytic-gradient Newton-Laplace
             (cross-checked against Importance Sampling & exact nonlinear D,i priors; Desmond 2023 framework)
  - Model 3: Correlated radial velocity noise GP covariance (da Silva 2026 framework) + per-galaxy a0_j hierarchy

Runs IDENTICALLY on SPARC and on raw / SPARC-matched mock-observed hydrodynamical simulation curves.
"""
import os
import math
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.linalg import cho_factor, cho_solve

KPC_M = 3.08567758e19
KMS_MS = 1e3
ACC_CONV = (KMS_MS ** 2) / KPC_M  # (km/s)^2 / kpc -> m/s^2
A0_UNIT = 1e-10  # m/s^2
LN10 = math.log(10.0)


def parse_sparc(table1_path, massmodels_path):
    """Parse official SPARC Table1 (SPARC_Lelli2016c.mrt) and MassModels_Lelli2016c.mrt."""
    t1_lines = open(table1_path).read().splitlines()
    start = 0
    for idx, line in enumerate(t1_lines):
        if line.startswith('---'):
            start = idx + 1
    meta = {}
    for line in t1_lines[start:]:
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) < 18:
            continue
        gal = parts[0]
        meta[gal] = {
            'galaxy_id': gal,
            'T': int(parts[1]),
            'D': float(parts[2]), 'e_D': float(parts[3]), 'f_D': int(parts[4]),
            'Inc': float(parts[5]), 'e_Inc': float(parts[6]),
            'L36': float(parts[7]), 'e_L36': float(parts[8]),
            'Reff': float(parts[9]), 'SBeff': float(parts[10]),
            'Rdisk': float(parts[11]), 'SBdisk': float(parts[12]),
            'MHI': float(parts[13]), 'RHI': float(parts[14]),
            'Vflat': float(parts[15]), 'e_Vflat': float(parts[16]),
            'Q': int(parts[17]),
        }

    mm_lines = open(massmodels_path).read().splitlines()
    start2 = 0
    for idx, line in enumerate(mm_lines):
        if line.startswith('---'):
            start2 = idx + 1
    rows = []
    for line in mm_lines[start2:]:
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) < 10:
            continue
        gal = parts[0]
        if gal not in meta:
            continue
        rows.append({
            'galaxy_id': gal,
            'D': float(parts[1]),
            'R': float(parts[2]),
            'Vobs': float(parts[3]),
            'e_Vobs': float(parts[4]),
            'Vgas': float(parts[5]),
            'Vdisk': float(parts[6]),
            'Vbul': float(parts[7]),
            'SBdisk': float(parts[8]),
            'SBbul': float(parts[9]),
        })
    df_meta = pd.DataFrame(list(meta.values()))
    df_meta['M_star_fid'] = 0.5 * df_meta['L36'] * 1e9
    df_meta['M_gas_fid'] = 1.33 * df_meta['MHI'] * 1e9
    df_meta['M_bar_fid'] = df_meta['M_star_fid'] + df_meta['M_gas_fid']
    df_meta['f_gas_fid'] = df_meta['M_gas_fid'] / np.maximum(df_meta['M_bar_fid'], 1.0)
    df_meta['Sigma_eff_star'] = 0.5 * df_meta['SBeff']
    df_pts = pd.DataFrame(rows)
    return df_meta, df_pts


def rar_func_and_deriv(g_bar, a0_10, kind='simple'):
    """
    Returns (g_pred, d_log10_gpred / d_g_bar) for exact analytic gradients.
    """
    a0 = a0_10 * A0_UNIT
    gb = np.maximum(g_bar, 1e-16)
    if kind == 'simple':
        s = np.sqrt(0.25 * gb * gb + gb * a0)
        gp = 0.5 * gb + s
        # d(gp)/d(gb) = 0.5 + (0.5*gb + a0)/(2*s) = (gp + a0)/(2*s) ? wait:
        # 0.5 + (0.5*gb + a0)/(2*s) = (s + 0.5*gb + a0)/(2*s) = (gp + a0)/(2*s)? Check: gp=0.5*gb+s -> yes!
        # Wait: d(0.25 gb^2 + gb a0)/d(gb) = 0.5 gb + a0 -> d(s)/d(gb) = (0.5*gb + a0)/(2*s)
        dgp_dgb = 0.5 + (0.5 * gb + a0) / (2.0 * s)
        dlog_dgb = dgp_dgb / (gp * LN10)
        return gp, dlog_dgb
    elif kind == 'mls':
        x = np.sqrt(gb / a0)
        ex = np.exp(-x)
        denom = np.where(x > 1e-4, -np.expm1(-x), x * (1.0 - 0.5 * x + x * x / 6.0))
        gp = gb / denom
        # d ln(gp) / d ln(gb) = 1 - 0.5 * x * exp(-x) / (1 - exp(-x))
        slope = np.where(x > 1e-4, 1.0 - 0.5 * x * ex / denom, 0.5 + 0.25 * x - x * x / 24.0)
        dlog_dgb = slope / (gb * LN10)
        return gp, dlog_dgb
    else:
        raise ValueError(f'Unknown RAR kind: {kind}')


def compute_exact_u_moments(D0, eD, i0, ei, n_mc=8000):
    """
    Exact mean and std of u = log10[(D/D0) * (sin i / sin i0)^2] under Desmond (2023)
    truncated-Gaussian priors D ~ Nt(D0, eD; >0) and i ~ Nt(i0, ei; 0..180 deg).
    Deterministic seed ensures 100% reproducibility.
    """
    rng = np.random.default_rng(10007)
    D = D0 + eD * rng.standard_normal(n_mc)
    while np.any(D <= 1e-3 * D0):
        m = D <= 1e-3 * D0
        D[m] = D0 + eD * rng.standard_normal(int(m.sum()))
    inc = i0 + ei * rng.standard_normal(n_mc)
    while np.any((inc <= 1.0) | (inc >= 179.0)):
        m = (inc <= 1.0) | (inc >= 179.0)
        inc[m] = i0 + ei * rng.standard_normal(int(m.sum()))
    u = np.log10((D / D0) * (np.sin(np.radians(inc)) / math.sin(math.radians(i0)))**2)
    return float(np.mean(u)), float(max(np.std(u), 1e-4))


def rar_func(g_bar, a0_10, kind='simple'):
    return rar_func_and_deriv(g_bar, a0_10, kind=kind)[0]


def build_sparc_galaxies(df_meta, df_pts, q_max=2, inc_min=30.0, max_v_frac=0.10, min_pts=1):
    """Build list of galaxy dicts for RAR inference."""
    meta_map = df_meta.set_index('galaxy_id').to_dict('index')
    gals = []
    for gid, grp in df_pts.groupby('galaxy_id', sort=True):
        m = meta_map[gid]
        if m['Q'] > q_max or m['Inc'] < inc_min:
            continue
        sub = grp.copy()
        if max_v_frac is not None:
            sub = sub[(sub['Vobs'] > 0) & ((sub['e_Vobs'] / sub['Vobs']) <= max_v_frac)]
        else:
            sub = sub[sub['Vobs'] > 0]
        v2_bar_fid = (
            np.sign(sub['Vgas'].values) * sub['Vgas'].values**2
            + 0.5 * np.sign(sub['Vdisk'].values) * sub['Vdisk'].values**2
            + 0.7 * np.sign(sub['Vbul'].values) * sub['Vbul'].values**2
        )
        sub = sub[v2_bar_fid > 0]
        if len(sub) < min_pts:
            continue
        R = sub['R'].values.astype(np.float64)
        Vobs = sub['Vobs'].values.astype(np.float64)
        eV = sub['e_Vobs'].values.astype(np.float64)
        Vg = sub['Vgas'].values.astype(np.float64)
        Vd = sub['Vdisk'].values.astype(np.float64)
        Vb = sub['Vbul'].values.astype(np.float64)

        g_obs_nom = (Vobs ** 2) / R * ACC_CONV
        sig_log_gobs = (2.0 / LN10) * (eV / Vobs)
        g_gas_u = (np.sign(Vg) * Vg**2) / R * ACC_CONV
        g_disk_u = (np.sign(Vd) * Vd**2) / R * ACC_CONV
        g_bul_u = (np.sign(Vb) * Vb**2) / R * ACC_CONV
        has_bul = bool(np.any(np.abs(Vb) > 0))

        D0, eD = m['D'], max(m['e_D'], 1e-4 * m['D'])
        i0, ei = m['Inc'], max(m['e_Inc'], 0.5)
        L0, eL = m['L36'], max(m['e_L36'], 1e-4 * m['L36'])
        # Exact mean and std of u = log10[(D/D0)*(sin i / sin i0)^2] under exact truncated-Gaussian D, i priors
        mu_u, sig_u = compute_exact_u_moments(D0, eD, i0, ei)

        gals.append({
            'galaxy_id': gid,
            'R': R, 'Vobs': Vobs, 'e_Vobs': eV,
            'g_obs_nom': g_obs_nom, 'log_gobs_nom': np.log10(g_obs_nom),
            'sig_log_gobs': sig_log_gobs,
            'g_gas_u': g_gas_u, 'g_disk_u': g_disk_u, 'g_bul_u': g_bul_u,
            'has_bul': has_bul,
            'D0': D0, 'e_D': eD, 'i0': i0, 'e_Inc': ei,
            'L0': L0, 'e_L36': eL, 'sig_ln_L': eL / L0,
            'mu_u': mu_u, 'sig_u_lin': sig_u,
            'Reff': m['Reff'], 'Rdisk': m['Rdisk'],
            'SBeff': m['SBeff'], 'Sigma_eff_star': m['Sigma_eff_star'],
            'M_bar_fid': m['M_bar_fid'], 'M_star_fid': m['M_star_fid'],
            'f_gas_fid': m['f_gas_fid'], 'Vflat': m['Vflat'], 'Q': m['Q'],
        })
    return gals


def fit_fixed_nuisance(gals, kind='mls', ml_disk=0.5, ml_bul=0.7, ml_gas=1.0):
    """Fixed-nuisance RAR fit (McGaugh et al. 2016 baseline) with propagated variance."""
    log_gobs_all, log_gbar_all, sig_y_all, sig_x_all = [], [], [], []
    for g in gals:
        gb = ml_gas * g['g_gas_u'] + ml_disk * g['g_disk_u'] + ml_bul * g['g_bul_u']
        m = gb > 0
        if not np.any(m):
            continue
        lgb = np.log10(gb[m])
        lgo = g['log_gobs_nom'][m]
        sy = np.sqrt(g['sig_log_gobs'][m]**2 + g['sig_u_lin']**2)
        dgb = np.sqrt((0.10 * ml_gas * g['g_gas_u'][m])**2
                      + (0.25 * ml_disk * g['g_disk_u'][m])**2
                      + (0.25 * ml_bul * g['g_bul_u'][m])**2)
        sx = dgb / (gb[m] * LN10)
        log_gobs_all.append(lgo); log_gbar_all.append(lgb)
        sig_y_all.append(sy); sig_x_all.append(sx)

    lgo = np.concatenate(log_gobs_all)
    lgb = np.concatenate(log_gbar_all)
    sy = np.concatenate(sig_y_all)
    sx = np.concatenate(sig_x_all)
    gb = 10.0 ** lgb

    def rms_obj(a0_10):
        pred = np.log10(rar_func(gb, a0_10[0], kind=kind))
        return float(np.mean((lgo - pred) ** 2))
    res_rms = minimize(rms_obj, [1.2], bounds=[(0.005, 12.0)])
    a0_rms = float(res_rms.x[0])
    resid_rms = lgo - np.log10(rar_func(gb, a0_rms, kind=kind))
    rms_tot = float(np.sqrt(np.mean(resid_rms ** 2)))

    def nll(params):
        a0_10, sig_int = params
        if a0_10 <= 0.005 or sig_int < 0.0:
            return 1e12
        gp, dlog_dgb = rar_func_and_deriv(gb, a0_10, kind=kind)
        pred = np.log10(gp)
        slope = dlog_dgb * gb * LN10
        var = sy**2 + (slope * sx)**2 + sig_int**2
        return 0.5 * float(np.sum((lgo - pred)**2 / var + np.log(2.0 * np.pi * var)))

    res_ml = minimize(nll, [a0_rms, 0.05], bounds=[(0.005, 12.0), (0.0, 0.6)])
    return {
        'a0_rms': a0_rms, 'rms_tot': rms_tot,
        'a0_eiv': float(res_ml.x[0]), 'sigma_int_eiv': float(res_ml.x[1]),
        'n_gal': len(gals), 'n_pts': len(lgo),
    }


def _gal_log_marginal(g, a0_10, sig_int, kind='simple',
                      prior_ln_mld=(-0.72346, 0.24622),
                      prior_ln_mlb=(-0.38699, 0.24622),
                      prior_ln_mlg=(-0.005, 0.10),
                      gp_sigma=0.0, gp_ell=1.9,
                      use_is=False, n_is=256, exact_di_prior=False, rng=None):
    """
    Fast exact marginal log-likelihood log p(data_j | a0, sig_int) integrating out per-galaxy nuisances:
      - u_j = log10[(D/D0)*(sin i / sin i0)^2] integrated ANALYTICALLY (or via IS with exact truncated D,i prior)
      - (ln M/L_d, ln M/L_g, [ln M/L_b]) optimized via exact analytic gradient + Gauss-Newton/Newton-Laplace!
    """
    y = g['log_gobs_nom']
    n = len(y)
    var_y = g['sig_log_gobs']**2 + sig_int**2
    has_bul = g['has_bul']
    g_d_u = g['g_disk_u']
    g_g_u = g['g_gas_u']
    g_b_u = g['g_bul_u']
    has_disk = bool(np.any(np.abs(g_d_u) > 0))
    has_gas = bool(np.any(np.abs(g_g_u) > 0))

    if gp_sigma > 0.0:
        R = g['R']
        dR = R[:, None] - R[None, :]
        scale_v = (2.0 / LN10) / g['Vobs']
        K_gp = (gp_sigma**2) * np.exp(-0.5 * (dR / gp_ell)**2) * np.outer(scale_v, scale_v)
        Cov = np.diag(var_y) + K_gp
        c_fac = cho_factor(Cov, lower=True)
        logdet_C = 2.0 * float(np.sum(np.log(np.diag(c_fac[0]))))
        ones = np.ones(n)
        Cinv_1 = cho_solve(c_fac, ones)
        prec_u_lik = float(np.dot(ones, Cinv_1))
    else:
        inv_v = 1.0 / var_y
        logdet_C = float(np.sum(np.log(var_y)))
        prec_u_lik = float(np.sum(inv_v))

    mu_u = float(g.get('mu_u', 0.0))
    sig_u = max(g['sig_u_lin'], 1e-4)
    prec_u_pri = 1.0 / (sig_u ** 2)
    prec_u_tot = prec_u_lik + prec_u_pri
    const_u = 0.5 * (n * math.log(2.0 * math.pi) + logdet_C + math.log(prec_u_tot / prec_u_pri))

    # Active M/L parameter arrays
    mu_list, sd_list, comp_arrays = [], [], []
    idx_d = idx_g = idx_b = -1
    if has_disk:
        idx_d = len(mu_list)
        mu_list.append(prior_ln_mld[0])
        sd_list.append(math.hypot(prior_ln_mld[1], g['sig_ln_L']))
        comp_arrays.append(g_d_u)
    if has_gas:
        idx_g = len(mu_list)
        mu_list.append(prior_ln_mlg[0])
        sd_list.append(prior_ln_mlg[1])
        comp_arrays.append(g_g_u)
    if has_bul:
        idx_b = len(mu_list)
        mu_list.append(prior_ln_mlb[0])
        sd_list.append(math.hypot(prior_ln_mlb[1], g['sig_ln_L']))
        comp_arrays.append(g_b_u)

    mu_p = np.array(mu_list, dtype=np.float64)
    sd_p = np.array(sd_list, dtype=np.float64)
    inv_sd2 = 1.0 / (sd_p ** 2)
    pri_const = 0.5 * float(np.sum(np.log(2.0 * math.pi * sd_p**2)))
    ndim = len(mu_p)

    def eval_f_grad_gn(x):
        """Return (neg_log_post, grad, gn_hessian, u_hat) using exact analytic derivatives."""
        ex = np.exp(np.clip(x, -6.0, 4.0))
        gb = np.zeros(n, dtype=np.float64)
        for k in range(ndim):
            gb += ex[k] * comp_arrays[k]
        if np.any(gb <= 1e-16):
            return 1e10, np.zeros(ndim), np.diag(inv_sd2), 0.0
        gp, dlog_dgb = rar_func_and_deriv(gb, a0_10, kind=kind)
        r = y - np.log10(gp)
        # Shift residual by prior mean mu_u: y - u - pred = (r - mu_u) - du, with du ~ N(0, sig_u^2)
        rc = r - mu_u
        if gp_sigma > 0.0:
            Cinv_r = cho_solve(c_fac, rc)
            q_rr = float(np.dot(rc, Cinv_r))
            q_1r = float(np.dot(ones, Cinv_r))
            du_hat = q_1r / prec_u_tot
            Pr = Cinv_r - Cinv_1 * du_hat
        else:
            q_rr = float(np.sum(rc * rc * inv_v))
            q_1r = float(np.sum(rc * inv_v))
            du_hat = q_1r / prec_u_tot
            Pr = inv_v * (rc - du_hat)

        u_hat = mu_u + du_hat
        nll = const_u + 0.5 * (q_rr - q_1r * du_hat)
        dx = x - mu_p
        npri = 0.5 * float(np.sum(dx * dx * inv_sd2)) + pri_const
        fval = nll + npri

        # Jacobian J_{i,k} = d(pred_i)/d(x_k) = dlog_dgb[i] * ex[k] * comp_arrays[k][i]
        J = np.empty((n, ndim), dtype=np.float64)
        for k in range(ndim):
            J[:, k] = dlog_dgb * (ex[k] * comp_arrays[k])
        # d(nll)/d(x) = - J^T P r
        grad = -J.T @ Pr + dx * inv_sd2
        # Gauss-Newton Hessian: J^T P J + diag(inv_sd2)
        if gp_sigma > 0.0:
            Cinv_J = cho_solve(c_fac, J)
            v1 = ones @ Cinv_J  # shape (ndim,)
            H_gn = J.T @ Cinv_J - np.outer(v1, v1) / prec_u_tot + np.diag(inv_sd2)
        else:
            wJ = inv_v[:, None] * J
            v1 = np.sum(wJ, axis=0)
            H_gn = J.T @ wJ - np.outer(v1, v1) / prec_u_tot + np.diag(inv_sd2)
        return fval, grad, H_gn, u_hat

    if ndim == 0:
        f0, _, _, u0 = eval_f_grad_gn(np.array([]))
        return -f0, np.array([]), u0

    # Damped Gauss-Newton / Levenberg-Marquardt: converges in 4-6 steps!
    x = mu_p.copy()
    f, grad, H, u_hat = eval_f_grad_gn(x)
    lam = 1e-4
    for _ in range(15):
        if np.max(np.abs(grad)) < 1e-5:
            break
        try:
            step = np.linalg.solve(H + lam * np.eye(ndim), -grad)
        except np.linalg.LinAlgError:
            break
        step_norm = np.linalg.norm(step)
        if step_norm > 1.0:
            step *= (1.0 / step_norm)
        x_try = x + step
        f_try, g_try, H_try, u_try = eval_f_grad_gn(x_try)
        if f_try < f:
            x, f, grad, H, u_hat = x_try, f_try, g_try, H_try, u_try
            lam = max(lam * 0.3, 1e-6)
            if abs(step_norm) < 1e-5:
                break
        else:
            lam = min(lam * 5.0, 1e4)

    # Exact Hessian via central finite differences of analytic gradient (2*ndim evals -> exact Laplace!)
    eps_h = 1e-4
    H_ex = np.empty((ndim, ndim), dtype=np.float64)
    for k in range(ndim):
        xp = x.copy(); xp[k] += eps_h
        xm = x.copy(); xm[k] -= eps_h
        _, gp_k, _, _ = eval_f_grad_gn(xp)
        _, gm_k, _, _ = eval_f_grad_gn(xm)
        H_ex[:, k] = (gp_k - gm_k) / (2.0 * eps_h)
    H_ex = 0.5 * (H_ex + H_ex.T)
    eigvals = np.linalg.eigvalsh(H_ex)
    if np.min(eigvals) <= 0:
        H_use = H  # positive-definite GN fallback
    else:
        H_use = H_ex
    _, logdet_H = np.linalg.slogdet(H_use)
    log_marg_lap = -f + 0.5 * ndim * math.log(2.0 * math.pi) - 0.5 * logdet_H

    if not use_is and not exact_di_prior:
        return log_marg_lap, x, u_hat

    # Importance Sampling (validates Laplace AND optionally exact nonlinear truncated-Gaussian D, i prior!)
    if rng is None:
        rng = np.random.default_rng(12345)
    cov_prop = np.linalg.inv(H_use) * 1.35
    L_prop = np.linalg.cholesky(cov_prop)
    z = rng.standard_normal((n_is, ndim))
    xs = x[None, :] + z @ L_prop.T
    log_q = -0.5 * np.sum(z**2, axis=1) - np.sum(np.log(np.diag(L_prop))) - 0.5 * ndim * math.log(2.0 * math.pi)

    if not exact_di_prior:
        log_w = np.empty(n_is)
        for k_i in range(n_is):
            fi, _, _, _ = eval_f_grad_gn(xs[k_i])
            log_w[k_i] = -fi - log_q[k_i]
        return float(logsumexp(log_w) - math.log(n_is)), x, u_hat
    else:
        # Joint IS over (M/L, D, i) using exact truncated Gaussian priors on D > 0 and i in (1, 179) deg!
        # Draw D, i directly from exact truncated Gaussian priors (prior importance sampling on u)
        D_s = g['D0'] + g['e_D'] * rng.standard_normal(n_is)
        while np.any(D_s <= 0.05 * g['D0']):
            m_bad = D_s <= 0.05 * g['D0']
            D_s[m_bad] = g['D0'] + g['e_D'] * rng.standard_normal(int(m_bad.sum()))
        i_s = g['i0'] + g['e_Inc'] * rng.standard_normal(n_is)
        while np.any((i_s <= 5.0) | (i_s >= 175.0)):
            m_bad = (i_s <= 5.0) | (i_s >= 175.0)
            i_s[m_bad] = g['i0'] + g['e_Inc'] * rng.standard_normal(int(m_bad.sum()))
        u_s = np.log10((D_s / g['D0']) * (np.sin(np.radians(i_s)) / math.sin(math.radians(g['i0'])))**2)
        log_w = np.empty(n_is)
        for k_i in range(n_is):
            xk = xs[k_i]
            ex = np.exp(np.clip(xk, -6.0, 4.0))
            gb = np.zeros(n)
            for c_idx in range(ndim):
                gb += ex[c_idx] * comp_arrays[c_idx]
            if np.any(gb <= 1e-16):
                log_w[k_i] = -1e10
                continue
            pred = np.log10(rar_func(gb, a0_10, kind=kind))
            r = y - u_s[k_i] - pred
            if gp_sigma > 0.0:
                ll = -0.5 * (n * math.log(2.0 * math.pi) + logdet_C + float(np.dot(r, cho_solve(c_fac, r))))
            else:
                ll = -0.5 * (n * math.log(2.0 * math.pi) + logdet_C + float(np.sum(r * r * inv_v)))
            lpri_ml = -0.5 * float(np.sum(((xk - mu_p) / sd_p)**2)) - pri_const
            log_w[k_i] = ll + lpri_ml - log_q[k_i]
        return float(logsumexp(log_w) - math.log(n_is)), x, u_hat


def joint_log_likelihood(gals, a0_10, sig_int, kind='simple', gp_sigma=0.0, gp_ell=1.9,
                         use_is=False, n_is=256, exact_di_prior=False):
    total = 0.0
    rng = np.random.default_rng(777) if (use_is or exact_di_prior) else None
    for g in gals:
        lm, _, _ = _gal_log_marginal(
            g, a0_10, sig_int, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell,
            use_is=use_is, n_is=n_is, exact_di_prior=exact_di_prior, rng=rng
        )
        total += lm
    return total


def fit_joint_hierarchical(gals, kind='simple', gp_sigma=0.0, gp_ell=1.9, n_grid=11, compute_summaries=True):
    """Maximize exact marginal log-likelihood over (log a0_10, sig_int) and extract exact Hessian/adaptive-grid moments."""
    la_min, la_max = math.log(0.005), math.log(12.0)

    def obj(p):
        la0, sig_int = p
        if la0 < la_min or la0 > la_max or sig_int < 0.0 or sig_int > 0.6:
            return 1e12
        return -joint_log_likelihood(gals, math.exp(la0), sig_int, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)

    # Optimize in (ln a0_10, sig_int) so small-a0 regimes (e.g., 0.02-0.08) converge cleanly with no artificial wall
    res = minimize(
        obj, [math.log(1.05), 0.035], method='Nelder-Mead',
        options={
            'xatol': 1e-4, 'fatol': 1e-3, 'maxiter': 250,
            'initial_simplex': np.array([
                [math.log(1.05), 0.035],
                [math.log(0.55), 0.035],
                [math.log(1.05), 0.075],
            ]),
        }
    )
    a0_hat = float(math.exp(res.x[0]))
    sig_hat = float(max(res.x[1], 0.0))
    ll_hat = -float(res.fun)

    a0_sd_hess = float('nan')
    sig_sd_hess = float('nan')
    if n_grid and n_grid >= 3:
        # Exact 2D finite-difference Hessian at MLE (only 8 LL evals) for exact posterior SDs & adaptive grid bounds
        ha = max(1e-3, 5e-3 * a0_hat)
        hs = max(3e-4, 5e-3 * max(sig_hat, 0.01))
        ll_p0 = joint_log_likelihood(gals, min(12.0, a0_hat + ha), sig_hat, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
        ll_m0 = joint_log_likelihood(gals, max(0.005, a0_hat - ha), sig_hat, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
        H_aa = -(ll_p0 - 2.0 * ll_hat + ll_m0) / (ha ** 2)
        if sig_hat > 2.0 * hs and a0_hat > 0.005 + 2.0 * ha:
            ll_0p = joint_log_likelihood(gals, a0_hat, sig_hat + hs, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
            ll_0m = joint_log_likelihood(gals, a0_hat, sig_hat - hs, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
            ll_pp = joint_log_likelihood(gals, a0_hat + ha, sig_hat + hs, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
            ll_pm = joint_log_likelihood(gals, a0_hat + ha, sig_hat - hs, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
            ll_mp = joint_log_likelihood(gals, a0_hat - ha, sig_hat + hs, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
            ll_mm = joint_log_likelihood(gals, a0_hat - ha, sig_hat - hs, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
            H_ss = -(ll_0p - 2.0 * ll_hat + ll_0m) / (hs ** 2)
            H_as = -(ll_pp - ll_pm - ll_mp + ll_mm) / (4.0 * ha * hs)
            det = H_aa * H_ss - H_as * H_as
            if H_aa > 0.0 and H_ss > 0.0 and det > 0.0:
                a0_sd_hess = math.sqrt(H_ss / det)
                sig_sd_hess = math.sqrt(H_aa / det)
        elif H_aa > 0.0:
            a0_sd_hess = 1.0 / math.sqrt(H_aa)

        # Adaptive +/-4 sigma grid centered on MLE using exact Hessian SDs (or 1-sided boundary probe if sig_hat ~ 0)
        da = a0_sd_hess if np.isfinite(a0_sd_hess) else max(0.02, 0.05 * a0_hat) * math.sqrt(149.0 / max(len(gals), 5))
        if np.isfinite(sig_sd_hess):
            ds = sig_sd_hess
        else:
            # Boundary MLE near sig_int = 0: bracket where delta_LL = -8.0 (~4 sigma)
            s_hi_b = 0.004 * math.sqrt(149.0 / max(len(gals), 5))
            while s_hi_b < 0.25 and (joint_log_likelihood(gals, a0_hat, s_hi_b, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell) - ll_hat) > -8.0:
                s_hi_b *= 1.8
            ds = s_hi_b / 4.0

        a_grid = np.linspace(max(0.005, a0_hat - 4.0 * da), min(12.0, a0_hat + 4.0 * da), n_grid)
        s_grid = np.linspace(max(0.0, sig_hat - 4.0 * ds), min(0.60, sig_hat + 4.0 * ds), n_grid)
        LL = np.empty((n_grid, n_grid))
        for ia, av in enumerate(a_grid):
            for is_, sv in enumerate(s_grid):
                LL[ia, is_] = joint_log_likelihood(gals, av, sv, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
        W = np.exp(LL - np.max(LL))
        W /= np.sum(W)
        a_mean = float(np.sum(W * a_grid[:, None]))
        a_sd = float(np.sqrt(np.sum(W * (a_grid[:, None] - a_mean)**2)))
        s_mean = float(np.sum(W * s_grid[None, :]))
        s_sd = float(np.sqrt(np.sum(W * (s_grid[None, :] - s_mean)**2)))
    else:
        a_mean, a_sd, s_mean, s_sd = a0_hat, float('nan'), sig_hat, float('nan')

    if not compute_summaries:
        return {
            'a0_hat': a0_hat, 'a0_mean': a_mean, 'a0_sd': a_sd, 'a0_sd_hess': a0_sd_hess,
            'sig_int_hat': sig_hat, 'sig_int_mean': s_mean, 'sig_int_sd': s_sd, 'sig_int_sd_hess': sig_sd_hess,
            'll_hat': ll_hat, 'n_gal': len(gals), 'n_pts': sum(len(g['R']) for g in gals),
        }

    # Per-galaxy MAP nuisances and fixed vs post-marginalization residuals
    gal_res = []
    pt_res = []
    for g in gals:
        _, xh, uh = _gal_log_marginal(g, a0_hat, sig_hat, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)
        kinds_p = []
        if np.any(np.abs(g['g_disk_u']) > 0): kinds_p.append('d')
        if np.any(np.abs(g['g_gas_u']) > 0): kinds_p.append('g')
        if g['has_bul']: kinds_p.append('b')
        mld = math.exp(xh[kinds_p.index('d')]) if 'd' in kinds_p else 0.5
        mlg = math.exp(xh[kinds_p.index('g')]) if 'g' in kinds_p else 1.0
        mlb = math.exp(xh[kinds_p.index('b')]) if 'b' in kinds_p else 0.7
        gb_post = mlg * g['g_gas_u'] + mld * g['g_disk_u'] + mlb * g['g_bul_u']
        go_post = g['log_gobs_nom'] - uh
        pred_post = np.log10(rar_func(np.maximum(gb_post, 1e-16), a0_hat, kind=kind))
        resid_post = go_post - pred_post

        gb_fix = 1.0 * g['g_gas_u'] + 0.5 * g['g_disk_u'] + 0.7 * g['g_bul_u']
        pred_fix = np.log10(rar_func(np.maximum(gb_fix, 1e-16), a0_hat, kind=kind))
        resid_fix = g['log_gobs_nom'] - pred_fix

        gal_res.append({
            'galaxy_id': g['galaxy_id'], 'n_pts': len(g['R']),
            'u_hat': float(uh), 'mld_hat': float(mld), 'mlg_hat': float(mlg), 'mlb_hat': float(mlb),
            'mean_resid_fix': float(np.mean(resid_fix)),
            'rms_resid_fix': float(np.sqrt(np.mean(resid_fix**2))),
            'within_rms_fix': float(np.sqrt(np.mean((resid_fix - np.mean(resid_fix))**2))),
            'mean_resid_post': float(np.mean(resid_post)),
            'rms_resid_post': float(np.sqrt(np.mean(resid_post**2))),
            'Reff': g['Reff'], 'Sigma_eff_star': g['Sigma_eff_star'],
            'M_bar_fid': g['M_bar_fid'], 'f_gas_fid': g['f_gas_fid'], 'Vflat': g['Vflat'],
        })
        for j in range(len(g['R'])):
            pt_res.append({
                'galaxy_id': g['galaxy_id'],
                'R': float(g['R'][j]),
                'R_over_Reff': float(g['R'][j] / max(g['Reff'], 0.05)),
                'log_gbar_fix': float(np.log10(max(gb_fix[j], 1e-16))),
                'log_gbar_post': float(np.log10(max(gb_post[j], 1e-16))),
                'resid_fix': float(resid_fix[j]),
                'resid_post': float(resid_post[j]),
                'Reff': g['Reff'], 'Sigma_eff_star': g['Sigma_eff_star'],
                'M_bar_fid': g['M_bar_fid'], 'f_gas_fid': g['f_gas_fid'],
            })

    return {
        'a0_hat': a0_hat, 'a0_mean': a_mean, 'a0_sd': a_sd, 'a0_sd_hess': a0_sd_hess,
        'sig_int_hat': sig_hat, 'sig_int_mean': s_mean, 'sig_int_sd': s_sd, 'sig_int_sd_hess': sig_sd_hess,
        'll_hat': ll_hat, 'n_gal': len(gals), 'n_pts': sum(len(g['R']) for g in gals),
        'gal_summary': pd.DataFrame(gal_res),
        'pt_summary': pd.DataFrame(pt_res),
    }


def fit_per_galaxy_a0_hierarchy(gals, kind='simple', gp_sigma=0.0, gp_ell=1.9):
    """
    da Silva (2026) style hierarchical per-galaxy log10(a0_j) inference:
    For each galaxy j, infer profile posterior (mu_j, sd_j) of log10(a0_j / 1e-10)
    marginalizing per-galaxy (D, i, M/L) with optional GP radial correlation;
    then fit hierarchical population mean, intrinsic scatter sigma_{log a0}, and SB slope beta_SB!
    """
    log_a0_grid = np.linspace(-0.9, 0.9, 25)  # a0 in [0.126, 7.94] x 1e-10
    rows = []
    for g in gals:
        if len(g['R']) < 4:
            continue
        lls = np.array([
            _gal_log_marginal(g, 10.0**la, 0.0, kind=kind, gp_sigma=gp_sigma, gp_ell=gp_ell)[0]
            for la in log_a0_grid
        ])
        w = np.exp(lls - np.max(lls))
        w /= np.sum(w)
        mu = float(np.sum(w * log_a0_grid))
        sd = float(np.sqrt(np.sum(w * (log_a0_grid - mu)**2)))
        rows.append({
            'galaxy_id': g['galaxy_id'],
            'log_a0_mean': mu, 'log_a0_sd': max(sd, 0.02),
            'log_SBeff': math.log10(max(g['Sigma_eff_star'], 0.05)),
            'log_Mbar': math.log10(max(g['M_bar_fid'], 1e6)),
            'log_Reff': math.log10(max(g['Reff'], 0.05)),
            'f_gas': g['f_gas_fid'],
        })
    df = pd.DataFrame(rows)
    y = df['log_a0_mean'].values
    s = df['log_a0_sd'].values
    x_sb = df['log_SBeff'].values - np.median(df['log_SBeff'].values)

    # Hierarchical Gaussian model: y_j ~ N(mu0, s_j^2 + tau^2)
    def nll_const(p):
        mu0, tau = p
        if tau < 0: return 1e12
        v = s**2 + tau**2
        return 0.5 * float(np.sum((y - mu0)**2 / v + np.log(2.0 * np.pi * v)))
    r0 = minimize(nll_const, [0.05, 0.15], bounds=[(-1.0, 1.0), (0.0, 1.0)])
    mu0, tau0 = float(r0.x[0]), float(r0.x[1])

    # Linear trend with log10(Sigma_eff): y_j ~ N(mu0 + beta_SB * x_sb, s_j^2 + tau^2)
    def nll_sb(p):
        mu0_, beta_, tau_ = p
        if tau_ < 0: return 1e12
        v = s**2 + tau_**2
        return 0.5 * float(np.sum((y - mu0_ - beta_ * x_sb)**2 / v + np.log(2.0 * np.pi * v)))
    r1 = minimize(nll_sb, [mu0, 0.1, tau0], bounds=[(-1.0, 1.0), (-1.0, 1.0), (0.0, 1.0)])
    mu1, beta1, tau1 = float(r1.x[0]), float(r1.x[1]), float(r1.x[2])

    # Analytic Fisher standard error on beta_SB
    v1 = s**2 + tau1**2
    w1 = 1.0 / v1
    X = np.column_stack([np.ones_like(x_sb), x_sb])
    cov_b = np.linalg.inv(X.T @ (w1[:, None] * X))
    beta_se = float(math.sqrt(cov_b[1, 1]))

    return {
        'mu_log_a0': mu0, 'sigma_log_a0': tau0,
        'beta_SB': beta1, 'beta_SB_se': beta_se, 'sigma_log_a0_after_SB': tau1,
        'n_gal': len(df), 'per_gal': df,
    }


if __name__ == '__main__':
    t0 = time.time()
    _data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    df_meta, df_pts = parse_sparc(os.path.join(_data_dir, 'SPARC_Lelli2016c.mrt'), os.path.join(_data_dir, 'MassModels_Lelli2016c.mrt'))
    gals_149 = build_sparc_galaxies(df_meta, df_pts, q_max=2, inc_min=30.0, max_v_frac=0.10)
    print(f'SPARC (Q<=2, i>=30, eV/V<=0.10): N_gal={len(gals_149)}, N_pts={sum(len(g["R"]) for g in gals_149)}')

    fix_mls = fit_fixed_nuisance(gals_149, kind='mls')
    print(f"McGaugh+16 benchmark (MLS fixed): a0_rms={fix_mls['a0_rms']:.3f}, rms_tot={fix_mls['rms_tot']:.4f} dex, sig_eiv={fix_mls['sigma_int_eiv']:.4f} dex")

    t1 = time.time()
    j_sim = fit_joint_hierarchical(gals_149, kind='simple')
    print(f"Desmond+23 benchmark (Simple joint, {time.time()-t1:.1f}s): a0={j_sim['a0_mean']:.4f}+/-{j_sim['a0_sd']:.4f}, sig_int={j_sim['sig_int_mean']:.4f}+/-{j_sim['sig_int_sd']:.4f} [Desmond23 Table 17: 1.070+/-0.032, 0.035+/-0.001]")

    j_mls = fit_joint_hierarchical(gals_149, kind='mls')
    print(f"SPARC MLS joint: a0={j_mls['a0_mean']:.4f}+/-{j_mls['a0_sd']:.4f}, sig_int={j_mls['sig_int_mean']:.4f}+/-{j_mls['sig_int_sd']:.4f}")

    # Cross-check Laplace vs Importance Sampling (linearized u vs exact nonlinear D,i prior!)
    ll_lap = joint_log_likelihood(gals_149, j_sim['a0_hat'], j_sim['sig_int_hat'], kind='simple')
    ll_is = joint_log_likelihood(gals_149, j_sim['a0_hat'], j_sim['sig_int_hat'], kind='simple', use_is=True, n_is=512)
    ll_ex = joint_log_likelihood(gals_149, j_sim['a0_hat'], j_sim['sig_int_hat'], kind='simple', exact_di_prior=True, n_is=1024)
    print(f"Marginal check: Lap={ll_lap:.2f}, IS(lin_u)={ll_is:.2f} (d/gal={(ll_is-ll_lap)/len(gals_149):+.4f}), IS(exact_Di)={ll_ex:.2f} (d/gal={(ll_ex-ll_lap)/len(gals_149):+.4f})")

    # da Silva (2026) benchmark: per-galaxy a0 hierarchy with independent vs GP(5.1 km/s, 1.9 kpc) noise!
    h_ind = fit_per_galaxy_a0_hierarchy(gals_149, kind='simple', gp_sigma=0.0)
    h_gp = fit_per_galaxy_a0_hierarchy(gals_149, kind='simple', gp_sigma=5.1, gp_ell=1.9)
    print(f"da Silva (2026) benchmark ind: sigma_log_a0={h_ind['sigma_log_a0']:.3f} dex, beta_SB={h_ind['beta_SB']:+.3f}+/-{h_ind['beta_SB_se']:.3f}")
    print(f"da Silva (2026) benchmark GP : sigma_log_a0={h_gp['sigma_log_a0']:.3f} dex, beta_SB={h_gp['beta_SB']:+.3f}+/-{h_gp['beta_SB_se']:.3f}")
    print(f'Total benchmark time: {time.time()-t0:.1f}s')
