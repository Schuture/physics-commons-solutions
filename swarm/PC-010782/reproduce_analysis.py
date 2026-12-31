#!/usr/bin/env python3
"""
Self-contained reproduction and verification script for PC-010782.
Reads ONLY compact CSVs committed in data/ (zero external downloads or temp
paths required) and verifies every headline metric in data/summary_metrics.json,
data/threshold_sensitivity.csv, data/variance_attribution_sensitivity.csv,
data/sensitivity_matrix.csv, and solution.md.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_analysis.py
    python3 reproduce_analysis.py --write     # regenerate derived CSVs and summary_metrics.json
    python3 reproduce_analysis.py --figures   # regenerate fig1, fig2, fig3, and fig5 PNGs from committed CSVs
"""
import argparse
import itertools
import json
import os
import numpy as np
import pandas as pd
from scipy import linalg, optimize, stats

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, 'data')
FIG_DIR = os.path.join(BASE_DIR, 'figures')
SEC_PER_KYR = 1000.0 * 365.25 * 86400.0
M_SLE_PER_SV_KYR = (1e6 * SEC_PER_KYR) / 3.62e14
RHO_ICE_OVER_WATER = 0.917

SIM_META = {
    'HadCM3_uniform':       ('HadCM3B',    'uniform',    'ICE-6G_C', 'AICC2012'),
    'MPI_global_ice6gc':    ('MPI-ESM-CR', 'uniform',    'ICE-6G_C', 'AICC2012'),
    'iLOVE_uniform_ice6gc': ('iLOVECLIM',  'uniform',    'ICE-6G_C', 'AICC2012'),
    'iLOVE_uniform_glac':   ('iLOVECLIM',  'uniform',    'GLAC-1D',  'AICC2012'),
    'HadCM3_routed':        ('HadCM3B',    'routed',     'ICE-6G_C', 'AICC2012'),
    'MPI_routed_ice6gc':    ('MPI-ESM-CR', 'routed',     'ICE-6G_C', 'AICC2012'),
    'MPI_routed_glac':      ('MPI-ESM-CR', 'routed',     'GLAC-1D',  'AICC2012'),
    'iLOVE_routed_ice6gc':  ('iLOVECLIM',  'routed',     'ICE-6G_C', 'AICC2012'),
    'iLOVE_routed_glac':    ('iLOVECLIM',  'routed',     'GLAC-1D',  'AICC2012'),
    'HadCM3_TraCE':         ('HadCM3B',    'trace_like', 'ICE-6G_C', 'AICC2012'),
    'TraCE-21ka':           ('CCSM3',      'trace_like', 'ICE-5G',   'Joos2008'),
    'iTraCE':               ('iCESM1.3',   'trace_like', 'ICE-6G_C', 'AICC2012'),
    'LOVECLIM':             ('LOVECLIM',   'trace_like', 'ICE-5G',   'AICC2012'),
    'FAMOUS':               ('FAMOUS',     'bespoke',    'ICE-5G',   'PMIP2'),
    'MIROC':                ('MIROC',      'bespoke',    'ICE-6G_C', 'AICC2012'),
    'UVic_shorthosing':     ('UVic',       'bespoke',    'ICE-6G_C', 'dynamic'),
    'UVic_longhosing':      ('UVic',       'bespoke',    'ICE-6G_C', 'dynamic'),
}

MULTI_RUN_MODELS = ['HadCM3B', 'MPI-ESM-CR', 'iLOVECLIM', 'UVic']


def ols_r2(X, y):
    Xb = np.column_stack([np.ones(len(y)), X])
    b, _, _, _ = np.linalg.lstsq(Xb, y, rcond=None)
    sst = float(np.sum((y - y.mean()) ** 2))
    sse = float(np.sum((y - Xb @ b) ** 2))
    r2 = 1.0 - sse / sst
    n, p = Xb.shape
    adj = 1.0 - (1.0 - r2) * (n - 1) / max(1, n - p)
    return float(r2), float(adj), b


def shapley_decomp(sub, xcol, ycol):
    Xf = sub[[xcol]].values
    Xm = pd.get_dummies(sub['model'], drop_first=True, dtype=float).values
    df1 = Xm.shape[1]
    df2 = len(sub) - df1 - 2
    y = sub[ycol].values
    rf, af, bf = ols_r2(Xf, y)
    rm, am, _ = ols_r2(Xm, y)
    rfm, afm, _ = ols_r2(np.column_stack([Xf, Xm]), y)
    shF = 0.5 * (rf + rfm - rm)
    shM = 0.5 * (rm + rfm - rf)
    uniqF = rfm - rm
    uniqM = rfm - rf
    shared = rf + rm - rfm
    resid = 1.0 - rfm
    Ff = ((rfm - rm) / 1.0) / ((1.0 - rfm) / df2) if df2 > 0 else np.nan
    Fm = ((rfm - rf) / df1) / ((1.0 - rfm) / df2) if (df1 > 0 and df2 > 0) else np.nan
    pf = float(1.0 - stats.f.cdf(Ff, 1, df2)) if np.isfinite(Ff) else np.nan
    pm = float(1.0 - stats.f.cdf(Fm, df1, df2)) if np.isfinite(Fm) else np.nan
    return dict(
        n=int(len(sub)), n_models=int(sub['model'].nunique()),
        predictor=xcol, target=ycol,
        R2_F=rf, adjR2_F=af, slope=float(bf[1]),
        R2_M=rm, adjR2_M=am, R2_FM=rfm, adjR2_FM=afm,
        Shapley_F=float(shF), Shapley_M=float(shM), Resid=float(resid),
        uniq_F=float(uniqF), uniq_M=float(uniqM), shared_FM=float(shared),
        F_fw=float(Ff), df_fw_num=1, df_den=int(df2), p_fw=pf,
        F_M=float(Fm), df_M_num=int(df1), p_M=pm,
    )


def fast_shapley_bootstrap(sub, xcol='f_hs1', ycol='d_amoc_pct', n_boot=5000, seed=2026):
    """Fast numpy pair bootstrap for 95% CI on (Shapley_F - Shapley_M)."""
    x = sub[xcol].values.astype(float)
    y = sub[ycol].values.astype(float)
    _, m_codes = np.unique(sub['model'].values, return_inverse=True)
    n = len(y)
    rng = np.random.default_rng(seed)
    diffs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        xb, yb, mb = x[idx], y[idx], m_codes[idx]
        if np.std(xb) < 1e-10 or np.std(yb) < 1e-10:
            continue
        uniq_m = np.unique(mb)
        if len(uniq_m) < 2:
            continue
        sst = float(np.sum((yb - yb.mean()) ** 2))
        # R2(F)
        xc = xb - xb.mean(); yc = yb - yb.mean()
        rf = float((np.dot(xc, yc) ** 2) / (np.dot(xc, xc) * sst))
        # R2(M) via group means
        Xm = (mb[:, None] == uniq_m[None, :]).astype(float)
        counts = Xm.sum(axis=0)
        gmeans = (Xm.T @ yb) / counts
        rm = float(1.0 - np.sum((yb - Xm @ gmeans) ** 2) / sst)
        # R2(F + M) via Frisch-Waugh within-group residualization
        xf_means = (Xm.T @ xb) / counts
        x_res = xb - Xm @ xf_means
        y_res = yb - Xm @ gmeans
        denom = float(np.dot(x_res, x_res))
        if denom < 1e-12:
            rfm = rm
        else:
            b_f = float(np.dot(x_res, y_res) / denom)
            sse_fm = float(np.sum((y_res - b_f * x_res) ** 2))
            rfm = float(1.0 - sse_fm / sst)
        shF = 0.5 * (rf + rfm - rm)
        shM = 0.5 * (rm + rfm - rf)
        diffs.append(shF - shM)
    diffs = np.asarray(diffs)
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    return dict(n_valid=int(len(diffs)), ci95=[float(lo), float(hi)], p_shF_gt_shM=float(np.mean(diffs > 0)))


def exact_within_model_permutation(sub, xcol='f_hs1', ycol='d_amoc_pct'):
    """Exact enumeration of all within-model permutations of forcing."""
    f = sub[xcol].values.astype(float)
    y = sub[ycol].values.astype(float)
    models = sub['model'].values
    uniq_m = np.unique(models)
    Xm = (models[:, None] == uniq_m[None, :]).astype(float)
    counts = Xm.sum(axis=0)
    y_res = y - Xm @ ((Xm.T @ y) / counts)
    sse_m = float(np.sum(y_res ** 2))
    df2 = len(y) - len(uniq_m) - 1

    def F_stat(fp):
        x_res = fp - Xm @ ((Xm.T @ fp) / counts)
        denom = float(np.dot(x_res, x_res))
        if denom < 1e-14:
            return 0.0
        b = float(np.dot(x_res, y_res) / denom)
        sse_fm = float(np.sum((y_res - b * x_res) ** 2))
        return ((sse_m - sse_fm) / 1.0) / (sse_fm / df2)

    F0 = F_stat(f)
    groups = [np.where(models == m)[0] for m in uniq_m]
    group_perms = [list(itertools.permutations(g)) for g in groups]
    n_tot = 0
    n_ge = 0
    perm_idx = np.empty(len(y), dtype=int)
    for combo in itertools.product(*group_perms):
        for orig_g, perm_g in zip(groups, combo):
            perm_idx[orig_g] = perm_g
        n_tot += 1
        if F_stat(f[perm_idx]) >= F0 - 1e-12:
            n_ge += 1
    return dict(n_perms=int(n_tot), F_obs=float(F0), p_param=float(1.0 - stats.f.cdf(F0, 1, df2)), p_exact=float(n_ge / n_tot))


def fit_lmm_reml(sub, xcol='f_hs1', ycol='d_amoc_pct'):
    """REML linear mixed-effects model y = b0 + b1*x + u_model + eps with Nakagawa R2_m / R2_c."""
    y = sub[ycol].values.astype(float)
    x = sub[xcol].values.astype(float)
    n = len(y)
    X = np.column_stack([np.ones(n), x])
    models = sub['model'].unique()
    Z = np.zeros((n, len(models)))
    for j, m in enumerate(models):
        Z[sub['model'].values == m, j] = 1.0
    ZZt = Z @ Z.T

    def neg_reml(log_ratio):
        lam = np.exp(log_ratio)
        V = np.eye(n) + lam * ZZt
        L = linalg.cholesky(V, lower=True)
        Vinv_X = linalg.cho_solve((L, True), X)
        Vinv_y = linalg.cho_solve((L, True), y)
        XtVinvX = X.T @ Vinv_X
        beta = np.linalg.solve(XtVinvX, X.T @ Vinv_y)
        r = y - X @ beta
        Vinv_r = linalg.cho_solve((L, True), r)
        sigma2 = float(r @ Vinv_r) / (n - 2)
        logdetV = 2.0 * np.sum(np.log(np.diag(L)))
        _, logdetXtVinvX = np.linalg.slogdet(XtVinvX)
        return 0.5 * (logdetV + logdetXtVinvX + (n - 2) * np.log(sigma2))

    res = optimize.minimize_scalar(neg_reml, bounds=(-20, 10), method='bounded')
    val0 = neg_reml(-30.0)
    lam = 0.0 if val0 <= res.fun else float(np.exp(res.x))
    V = np.eye(n) + lam * ZZt
    Vinv = np.linalg.inv(V)
    XtVinvX = X.T @ Vinv @ X
    beta = np.linalg.solve(XtVinvX, X.T @ Vinv @ y)
    r = y - X @ beta
    sigma2 = float(r @ Vinv @ r) / (n - 2)
    tau2 = lam * sigma2
    se_beta = np.sqrt(np.diag(sigma2 * np.linalg.inv(XtVinvX)))
    var_f = float(np.var(X @ beta, ddof=0))
    R2_m = var_f / (var_f + tau2 + sigma2)
    R2_c = (var_f + tau2) / (var_f + tau2 + sigma2)
    return dict(
        n=int(n), beta0=float(beta[0]), slope=float(beta[1]), se_slope=float(se_beta[1]),
        tau=float(np.sqrt(tau2)), sigma=float(np.sqrt(sigma2)),
        ICC=float(tau2 / (tau2 + sigma2)),
        R2_m_forcing=float(R2_m), R2_rand_model=float(R2_c - R2_m), R2_c_total=float(R2_c),
        F_req_35_50_65=[float((-t - beta[0]) / beta[1]) for t in (35.0, 50.0, 65.0)],
    )


def lambeck_farfield_mc(ff_df, bw=0.55, n_mc=2500, seed=42):
    """Joint age + depth + case-bootstrap Monte Carlo on Lambeck (2014) far-field ESL observations."""
    age_obs = ff_df['age_ka'].values.astype(float)
    esl_obs = ff_df['esl_m'].values.astype(float)
    sig_age = ff_df['two_sigma_age_ka'].values.astype(float) / 2.0
    sig_esl = ff_df['two_sigma_esl_m'].values.astype(float) / 2.0
    eval_t = np.array([15.0, 16.0, 17.0, 17.5, 18.0, 19.0])
    n = len(age_obs)
    rng = np.random.default_rng(seed)

    # Vectorized batch local-linear solver across all n_mc draws
    idx = rng.integers(0, n, size=(n_mc, n))
    ta = age_obs[idx] + rng.normal(0.0, sig_age[idx])
    ya = esl_obs[idx] + rng.normal(0.0, sig_esl[idx])
    inv_v = 1.0 / (sig_esl[idx] ** 2)

    C = np.empty((n_mc, len(eval_t)))
    for j, t0 in enumerate(eval_t):
        dt = ta - t0
        w = np.exp(-0.5 * (dt / bw) ** 2) * inv_v
        s0 = w.sum(axis=1)
        s1 = (w * dt).sum(axis=1)
        s2 = (w * dt * dt).sum(axis=1)
        sy0 = (w * ya).sum(axis=1)
        sy1 = (w * dt * ya).sum(axis=1)
        det = s0 * s2 - s1 * s1 + 1e-12
        C[:, j] = (s2 * sy0 - s1 * sy1) / det

    ci_idx = {t: i for i, t in enumerate(eval_t)}
    out = {}
    for key, (a, b) in [('19_17', (19.0, 17.0)), ('17_16', (17.0, 16.0)), ('16_15', (16.0, 15.0)),
                        ('17p5_16', (17.5, 16.0)), ('17p5_15', (17.5, 15.0)), ('17_15', (17.0, 15.0)), ('19_15', (19.0, 15.0))]:
        dm = C[:, ci_idx[b]] - C[:, ci_idx[a]]
        sv = dm * 3.62e14 / ((a - b) * SEC_PER_KYR * 1e6)
        pm = np.percentile(dm, [2.5, 50.0, 97.5])
        ps = np.percentile(sv, [2.5, 50.0, 97.5])
        rec = dict(dESL_median_m=float(pm[1]), dESL_CI95_m=[float(pm[0]), float(pm[2])],
                   rate_median_Sv=float(ps[1]), rate_CI95_Sv=[float(ps[0]), float(ps[2])])
        if key == '17_16':
            rec['prob_ge_14p78m'] = float(np.mean(dm >= 14.78204))
        out[key] = rec
    return out


def fieller_intervals(x, y, targets):
    n = len(x)
    _, _, bp = ols_r2(x[:, None], y)
    sse = float(np.sum((y - (bp[0] + bp[1] * x)) ** 2))
    s2 = sse / (n - 2)
    tcrit = float(stats.t.ppf(0.975, n - 2))
    xm = float(x.mean())
    Sxx = float(np.sum((x - xm) ** 2))
    out = {}
    for tgt in targets:
        f_req = float((tgt - bp[0]) / bp[1])
        A = bp[1] ** 2 - tcrit ** 2 * s2 / Sxx
        B = 2 * bp[1] * (bp[0] - tgt) + 2 * tcrit ** 2 * s2 * xm / Sxx
        C_ci = (bp[0] - tgt) ** 2 - tcrit ** 2 * s2 * (1.0 / n + xm ** 2 / Sxx)
        C_pi = (bp[0] - tgt) ** 2 - tcrit ** 2 * s2 * (1.0 + 1.0 / n + xm ** 2 / Sxx)
        ci = sorted([float((-B - np.sqrt(B ** 2 - 4 * A * C_ci)) / (2 * A)),
                     float((-B + np.sqrt(B ** 2 - 4 * A * C_ci)) / (2 * A))])
        pi = sorted([float((-B - np.sqrt(B ** 2 - 4 * A * C_pi)) / (2 * A)),
                     float((-B + np.sqrt(B ** 2 - 4 * A * C_pi)) / (2 * A))])
        out[tgt] = dict(F_req_Sv=f_req, fieller_mean_CI95=ci, fieller_single_PI95=pi)
    return out, bp


def lambeck_interval_budget(lam_df, lam_unc_df, a_ka, b_ka):
    """Global ESL rise (m), mean rate (Sv), and propagated 95% uncertainty from a_ka -> b_ka (a_ka > b_ka)."""
    esl_a = float(np.interp(a_ka, lam_df['age_ka'].values, lam_df['sea_level_m'].values))
    esl_b = float(np.interp(b_ka, lam_df['age_ka'].values, lam_df['sea_level_m'].values))
    dm = esl_b - esl_a
    dur_kyr = a_ka - b_ka
    sv = dm * 3.62e14 / (dur_kyr * SEC_PER_KYR * 1e6)
    e_a = float(np.interp(a_ka, lam_unc_df['age_ka'].values, lam_unc_df['err95_halfwidth_m'].values))
    e_b = float(np.interp(b_ka, lam_unc_df['age_ka'].values, lam_unc_df['err95_halfwidth_m'].values))
    e_quad = float(np.hypot(e_a, e_b))
    e_lin = float(e_a + e_b)
    sv_quad = e_quad * 3.62e14 / (dur_kyr * SEC_PER_KYR * 1e6)
    sv_lin = e_lin * 3.62e14 / (dur_kyr * SEC_PER_KYR * 1e6)
    return dict(
        window=f'{a_ka:g}-{b_ka:g} ka', duration_kyr=float(dur_kyr),
        esl_start_m=esl_a, esl_end_m=esl_b, dESL_m=float(dm),
        rate_Sv=float(sv),
        err95_quad_m=e_quad, upper95_quad_m=float(dm + e_quad),
        rate_err95_quad_Sv=float(sv_quad),
        rate_95_quad_Sv=[float(sv - sv_quad), float(sv + sv_quad)],
        err95_lin_m=e_lin, upper95_lin_m=float(dm + e_lin),
        rate_err95_lin_Sv=float(sv_lin),
        rate_95_lin_Sv=[float(sv - sv_lin), float(sv + sv_lin)],
    )


def compute_all():
    fwf = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_fwf_50yr.csv'))
    sat = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_grn_sat_50yr.csv'))
    amoc = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_amoc_50yr.csv'))
    kin = pd.read_csv(os.path.join(DATA_DIR, 'proxy_kindler2014_ngrip.csv'))
    bz = pd.read_csv(os.path.join(DATA_DIR, 'proxy_buizert2018_cores.csv'))
    mc = pd.read_csv(os.path.join(DATA_DIR, 'proxy_mcmanus2004_ggc5.csv'))
    ng = pd.read_csv(os.path.join(DATA_DIR, 'proxy_ng2018_composite.csv'))
    jn = pd.read_csv(os.path.join(DATA_DIR, 'proxy_jena2026_geob16206.csv'))
    lam = pd.read_csv(os.path.join(DATA_DIR, 'proxy_lambeck2014_esl.csv'))
    lam_unc = pd.read_csv(os.path.join(DATA_DIR, 'lambeck2014_uncertainty.csv'))
    lam_ff = pd.read_csv(os.path.join(DATA_DIR, 'lambeck2014_farfield_12_23ka.csv'))
    spratt = pd.read_csv(os.path.join(DATA_DIR, 'proxy_spratt2016_sl.csv'))
    tr_grn = pd.read_csv(os.path.join(DATA_DIR, 'trace21k2_greenland_box_vs_sites.csv'))
    age = fwf['age_ka'].values

    # 1. Recompute 17-simulation scorecard purely from raw 50-yr CSVs
    rows = []
    for sim, (mdl, cls, ice, ghg) in SIM_META.items():
        a_s, t_s, f_raw = amoc[sim].values, sat[sim].values, fwf[sim].values
        f_na = np.zeros_like(f_raw) if cls == 'uniform' else np.where(np.isfinite(f_raw), f_raw, 0.0)
        lm = (age >= 19.5) & (age <= 20.0) & np.isfinite(a_s)
        hm = (age >= 15.0) & (age <= 17.5) & np.isfinite(a_s)
        lm_t = (age >= 19.5) & (age <= 20.0) & np.isfinite(t_s)
        hm_t = (age >= 15.0) & (age <= 17.5) & np.isfinite(t_s)
        psi_lgm, psi_hs1 = float(a_s[lm].mean()), float(a_s[hm].mean())
        d_amoc = psi_hs1 - psi_lgm
        d_amoc_pct = 100.0 * d_amoc / psi_lgm
        d_sat = float(t_s[hm_t].mean() - t_s[lm_t].mean())
        f_lgm = float(np.nanmean(f_na[(age >= 19.5) & (age <= 20.0)]))
        f_hs1 = float(np.nanmean(f_na[(age >= 15.0) & (age <= 17.5)]))
        df_hs1 = f_hs1 - f_lgm
        s_amoc_win = float(-d_amoc / df_hs1) if df_hs1 >= 0.02 else np.nan
        s_amoc_pct_win = float(100.0 * s_amoc_win / psi_lgm) if df_hs1 >= 0.02 else np.nan
        f_175_16 = float(np.nanmean(f_na[(age >= 16.0) & (age <= 17.5)]))
        f_19_15 = float(np.nanmean(f_na[(age >= 15.0) & (age <= 19.0)]))
        hm_early = (age >= 16.0) & (age <= 17.5) & np.isfinite(a_s)
        d_amoc_pct_early = float(100.0 * (a_s[hm_early].mean() - psi_lgm) / psi_lgm)

        def vol(a, b):
            m = (age >= b) & (age <= a)
            return float(np.trapezoid(np.maximum(0.0, f_na[m][::-1]), age[m][::-1]) * M_SLE_PER_SV_KYR)

        v1917, v1716, v1615 = vol(19.0, 17.0), vol(17.0, 16.0), vol(16.0, 15.0)
        v1715, v1915 = vol(17.0, 15.0), vol(19.0, 15.0)
        dm = (age <= 19.8) & (age >= 15.0) & np.isfinite(a_s) & (a_s <= psi_lgm - max(3.0, 0.15 * psi_lgm))
        t_on = float(age[dm][0]) if dm.any() else np.nan

        pass_amoc = d_amoc_pct <= -35.0
        pass_grn = (-4.5 <= d_sat <= 0.5)
        pass_on = (np.isfinite(t_on) and 16.8 <= t_on <= 18.5)
        pass_mw_base = (v1917 <= 8.0 and v1716 <= 12.0 and v1915 <= 32.0)
        pass_mw_15 = (v1917 <= 8.0 and v1716 <= 15.0 and v1915 <= 32.0)
        rows.append(dict(
            sim=sim, model=mdl, cls=cls, ice=ice, ghg=ghg, psi_lgm=psi_lgm, psi_hs1=psi_hs1,
            d_amoc=d_amoc, d_amoc_pct=d_amoc_pct, d_amoc_pct_early=d_amoc_pct_early,
            d_sat=d_sat, f_lgm=f_lgm, f_hs1=f_hs1, df_hs1=df_hs1,
            s_amoc_win=s_amoc_win, s_amoc_pct_win=s_amoc_pct_win,
            f_175_16=f_175_16, f_19_15=f_19_15,
            v1917=v1917, v1716=v1716, v1615=v1615, v1715=v1715, v1915=v1915,
            t_on=t_on, pass_amoc=pass_amoc, pass_grn=pass_grn, pass_on=pass_on,
            pass_loose=bool(pass_amoc and pass_grn and pass_on and pass_mw_base),
            pass_v1716_15=bool(pass_amoc and pass_grn and pass_on and pass_mw_15),
        ))
    df = pd.DataFrame(rows)

    # Recompute factorial_within_model.csv directly from df
    df_i0 = df.set_index('sim')
    fac_specs = [
        ('HadCM3B: routed vs uniform',           'HadCM3_routed',       'HadCM3_uniform'),
        ('HadCM3B: TraCE vs routed',             'HadCM3_TraCE',        'HadCM3_routed'),
        ('HadCM3B: TraCE vs uniform',            'HadCM3_TraCE',        'HadCM3_uniform'),
        ('MPI-ESM: routed ICE6G vs global',      'MPI_routed_ice6gc',   'MPI_global_ice6gc'),
        ('MPI-ESM: routed GLAC1D vs ICE6G',      'MPI_routed_glac',     'MPI_routed_ice6gc'),
        ('iLOVECLIM: routed ICE6G vs uniform',   'iLOVE_routed_ice6gc', 'iLOVE_uniform_ice6gc'),
        ('iLOVECLIM: routed GLAC1D vs uniform',  'iLOVE_routed_glac',   'iLOVE_uniform_glac'),
        ('iLOVECLIM: routed GLAC1D vs ICE6G',    'iLOVE_routed_glac',   'iLOVE_routed_ice6gc'),
        ('UVic: long vs short 0.178 Sv hosing',  'UVic_longhosing',     'UVic_shorthosing'),
    ]
    fac_rows = []
    for plbl, s1, s2 in fac_specs:
        dF_p = float(df_i0.loc[s1, 'f_hs1'] - df_i0.loc[s2, 'f_hs1'])
        da_p = float(df_i0.loc[s1, 'd_amoc'] - df_i0.loc[s2, 'd_amoc'])
        dp_p = float(df_i0.loc[s1, 'd_amoc_pct'] - df_i0.loc[s2, 'd_amoc_pct'])
        dt_p = float(df_i0.loc[s1, 'd_sat'] - df_i0.loc[s2, 'd_sat'])
        loc_p = float(-da_p / dF_p) if abs(dF_p) >= 0.02 else np.nan
        fac_rows.append(dict(pair=plbl, dF_hs1=dF_p, ddAMOC_Sv=da_p, ddAMOC_pct=dp_p, ddSAT_C=dt_p, local_dAMOC_dF=loc_p))
    fac_df = pd.DataFrame(fac_rows)

    # 2. Lambeck 2014 budget (Fig. 4C 95% half-widths + independent raw-data joint age/depth/bootstrap MC + Spratt 2016)
    lam_windows = {}
    for key, (a, b) in [
        ('19_17', (19.0, 17.0)), ('18_17', (18.0, 17.0)), ('17_16', (17.0, 16.0)),
        ('16_15', (16.0, 15.0)), ('17p5_15', (17.5, 15.0)), ('17_15', (17.0, 15.0)),
        ('17p5_16', (17.5, 16.0)), ('18_15', (18.0, 15.0)), ('19_15', (19.0, 15.0)),
    ]:
        lam_windows[key] = lambeck_interval_budget(lam, lam_unc, a, b)

    lam_ff_mc = dict(
        bw_0p55_ka=lambeck_farfield_mc(lam_ff, bw=0.55, n_mc=2500, seed=42),
        bw_0p45_ka=lambeck_farfield_mc(lam_ff, bw=0.45, n_mc=2500, seed=42),
    )

    spratt_windows = {}
    for key, (a, b) in [('19_17', (19.0, 17.0)), ('17_16', (17.0, 16.0)), ('16_15', (16.0, 15.0)),
                        ('17p5_15', (17.5, 15.0)), ('17_15', (17.0, 15.0)), ('19_15', (19.0, 15.0))]:
        sa = float(np.interp(a, spratt['age_ka'].values, spratt['SeaLev_shortPC1'].values))
        sb = float(np.interp(b, spratt['age_ka'].values, spratt['SeaLev_shortPC1'].values))
        dm = sb - sa
        spratt_windows[key] = dict(dSL_m=float(dm), rate_Sv=float(dm * 3.62e14 / ((a - b) * SEC_PER_KYR * 1e6)))

    ice_rates = {}
    for col, label, rho_fac in [
        ('ICE-6G_C_vol', 'ICE-6G_C', 1.0),
        ('ICE-6G_C_vol', 'ICE-6G_C_ice_x0p917', RHO_ICE_OVER_WATER),
        ('GLAC-1D_vol',  'GLAC-1D',  RHO_ICE_OVER_WATER),
    ]:
        v = fwf[col].values
        ice_rates[label] = {}
        for key, (a, b) in [('19_17', (19.0, 17.0)), ('17_16', (17.0, 16.0)), ('16_15', (16.0, 15.0)),
                            ('17p5_15', (17.5, 15.0)), ('17_15', (17.0, 15.0)), ('19_15', (19.0, 15.0))]:
            va = float(np.interp(a, age[::-1], v[::-1]))
            vb = float(np.interp(b, age[::-1], v[::-1]))
            dm = (va - vb) * 1e15 * rho_fac / 3.62e14
            sv = dm * 3.62e14 / ((a - b) * SEC_PER_KYR * 1e6)
            ice_rates[label][key] = dict(dESL_m=float(dm), rate_Sv=float(sv))

    # 3. Threshold-sensitivity sweep (Reviewer Point 1)
    q1917, q1716, q1915 = lam_windows['19_17']['upper95_quad_m'], lam_windows['17_16']['upper95_quad_m'], lam_windows['19_15']['upper95_quad_m']
    l1917, l1716, l1915, l1715 = lam_windows['19_17']['upper95_lin_m'], lam_windows['17_16']['upper95_lin_m'], lam_windows['19_15']['upper95_lin_m'], lam_windows['17_15']['upper95_lin_m']

    thr_specs = [
        ('Lambeck central global (3 / 7 / 26 m)',                 -35.0, -4.5, 0.5, 16.8, 18.5, 3.0,   7.0,   26.0,  999.0),
        ('Lambeck 95% quad global (5.7 / 11.4 / 29.3 m)',         -35.0, -4.5, 0.5, 16.8, 18.5, q1917, q1716, q1915, 999.0),
        ('Lambeck 95% linear global (6.6 / 13.1 / 30.3 m)',       -35.0, -4.5, 0.5, 16.8, 18.5, l1917, l1716, l1915, 999.0),
        ('Baseline (8 / 12 / 32 m)',                              -35.0, -4.5, 0.5, 16.8, 18.5, 8.0,   12.0,  32.0,  999.0),
        ('Baseline + V17-16 <= 14.5 m',                           -35.0, -4.5, 0.5, 16.8, 18.5, 8.0,   14.5,  32.0,  999.0),
        ('Baseline + V17-16 <= 15.0 m (LOVECLIM boundary)',       -35.0, -4.5, 0.5, 16.8, 18.5, 8.0,   15.0,  32.0,  999.0),
        ('Total V19-15 <= 32 m only (no sub-interval bounds)',    -35.0, -4.5, 0.5, 16.8, 18.5, 999.0, 999.0, 32.0,  999.0),
        ('Total V19-15 <= 29.3 m only (Lambeck 95% quad total)',  -35.0, -4.5, 0.5, 16.8, 18.5, 999.0, 999.0, q1915, 999.0),
        ('Baseline + V17-16 <= 15 m + V17-15 <= 28.5 m (95% lin)',-35.0, -4.5, 0.5, 16.8, 18.5, 8.0,   15.0,  32.0,  l1715),
        ('Baseline + V17-16 <= 15 m + onset 17.2-18.5 ka',        -35.0, -4.5, 0.5, 17.2, 18.5, 8.0,   15.0,  32.0,  999.0),
        ('Relaxed MW (15 / 15 / 45 m)',                           -35.0, -4.5, 0.5, 16.8, 18.5, 15.0,  15.0,  45.0,  999.0),
        ('No MW bound (keep AMOC <= -35%, T in [-4.5,+0.5])',     -35.0, -4.5, 0.5, 16.8, 18.5, 999.0, 999.0, 999.0, 999.0),
        ('No MW bound + T in [-9.0, +0.5] C',                     -35.0, -9.0, 0.5, 16.8, 18.5, 999.0, 999.0, 999.0, 999.0),
        ('Relax AMOC <= -25% (baseline MW/T/onset)',              -25.0, -4.5, 0.5, 16.8, 18.5, 8.0,   12.0,  32.0,  999.0),
        ('Relax AMOC <= -30% & onset 16.8-19.0 (baseline MW)',    -30.0, -4.5, 0.5, 16.8, 19.0, 8.0,   12.0,  32.0,  999.0),
        ('Relax AMOC <= -15% & T_hi <= +2.0 C (baseline MW)',     -15.0, -4.5, 2.0, 16.8, 18.5, 8.0,   12.0,  32.0,  999.0),
        ('Drop Greenland T & onset (AMOC <= -35% + baseline MW)', -35.0, -99.0, 99.0, 0.0, 99.0, 8.0,  12.0,  32.0,  999.0),
        ('Drop Greenland T & onset (AMOC <= -35% + V17-16<=15m)', -35.0, -99.0, 99.0, 0.0, 99.0, 8.0,  15.0,  32.0,  999.0),
    ]
    thr_rows = []
    for label, a_thr, t_lo, t_hi, on_lo, on_hi, v1, v2, v3, v1715_max in thr_specs:
        on_ok = True if on_lo <= 0.0 else ((df['t_on'].notna()) & (df['t_on'] >= on_lo) & (df['t_on'] <= on_hi))
        m = (
            (df['d_amoc_pct'] <= a_thr) &
            (df['d_sat'] >= t_lo) & (df['d_sat'] <= t_hi) &
            on_ok &
            (df['v1917'] <= v1) & (df['v1716'] <= v2) &
            (df['v1915'] <= v3) & (df['v1715'] <= v1715_max)
        )
        passed = list(df.loc[m, 'sim'])
        thr_rows.append(dict(
            case=label, amoc_max_pct=a_thr,
            sat_min_C=t_lo if t_lo > -90 else np.nan,
            sat_max_C=t_hi if t_hi < 90 else np.nan,
            onset_min_ka=on_lo if on_lo > 0 else np.nan,
            onset_max_ka=on_hi if on_hi < 90 else np.nan,
            v19_17_max_m=round(v1, 2) if v1 < 900 else np.nan,
            v17_16_max_m=round(v2, 2) if v2 < 900 else np.nan,
            v19_15_max_m=round(v3, 2) if v3 < 900 else np.nan,
            v17_15_max_m=round(v1715_max, 2) if v1715_max < 900 else np.nan,
            n_pass=int(m.sum()), passing_sims=';'.join(passed),
        ))
    thr_df = pd.DataFrame(thr_rows)

    # 4. Window/lag sensitivity matrix (at BOTH V17-16 <= 12 m and V17-16 <= 15 m)
    win_cases = [
        ("Default (20-19.5 vs 17.5-15, lag 0)", 20.0, 19.5, 17.5, 15.0, 0.0),
        ("Wide LGM (21-19.5 vs 17.5-15)",       21.0, 19.5, 17.5, 15.0, 0.0),
        ("Peak HS1 (20-19.5 vs 16.5-15)",       20.0, 19.5, 16.5, 15.0, 0.0),
        ("Full HS1 (20-19.5 vs 18.0-15)",       20.0, 19.5, 18.0, 15.0, 0.0),
        ("Lag 200 yr (F leading AMOC)",         20.0, 19.5, 17.5, 15.0, 0.2),
        ("Lag 400 yr (F leading AMOC)",         20.0, 19.5, 17.5, 15.0, 0.4),
        ("Lag 500 yr (F leading AMOC)",         20.0, 19.5, 17.5, 15.0, 0.5),
    ]
    Xm_all = pd.get_dummies(df['model'], drop_first=True, dtype=float).values
    sens_rows = []
    for name, l1, l2, h1, h2, lag in win_cases:
        fs, da, dap, ds = [], [], [], []
        p_strict = p_loose = p_15 = 0
        for _, r in df.iterrows():
            sim = r['sim']
            a_s, t_s, f_raw = amoc[sim].values, sat[sim].values, fwf[sim].values
            f_na = np.zeros_like(f_raw) if r['cls'] == 'uniform' else np.where(np.isfinite(f_raw), f_raw, 0.0)
            lm = (age >= l2) & (age <= l1) & np.isfinite(a_s)
            hm = (age >= h2) & (age <= h1) & np.isfinite(a_s)
            lmt = (age >= l2) & (age <= l1) & np.isfinite(t_s)
            hmt = (age >= h2) & (age <= h1) & np.isfinite(t_s)
            psi_l = a_s[lm].mean(); psi_h = a_s[hm].mean()
            d_a = psi_h - psi_l; d_p = 100.0 * d_a / psi_l
            d_t = t_s[hmt].mean() - t_s[lmt].mean()
            fs.append(float(np.nanmean(f_na[(age >= h2 + lag) & (age <= h1 + lag)])))
            da.append(d_a); dap.append(d_p); ds.append(d_t)
            dm = (age <= 19.8) & (age >= 15.0) & np.isfinite(a_s) & (a_s <= psi_l - max(3.0, 0.15 * psi_l))
            t_on = float(age[dm][0]) if dm.any() else np.nan
            base_ok = (d_p <= -35.0) and (-4.5 <= d_t <= 0.5) and (np.isfinite(t_on) and 16.8 <= t_on <= 18.5)
            strict_ok = (d_p <= -50.0) and (-3.0 <= d_t <= 0.0) and (np.isfinite(t_on) and 16.8 <= t_on <= 18.5)
            if strict_ok and r['v1917'] <= 8.0 and r['v1716'] <= 12.0 and r['v1915'] <= 32.0:
                p_strict += 1
            if base_ok and r['v1917'] <= 8.0 and r['v1716'] <= 12.0 and r['v1915'] <= 32.0:
                p_loose += 1
            if base_ok and r['v1917'] <= 8.0 and r['v1716'] <= 15.0 and r['v1915'] <= 32.0:
                p_15 += 1
        Xf = np.array(fs)[:, None]
        r2_a, _, _ = ols_r2(Xf, np.array(da))
        r2_p, _, _ = ols_r2(Xf, np.array(dap))
        r2_s, _, _ = ols_r2(Xf, np.array(ds))
        rm, _, _ = ols_r2(Xm_all, np.array(dap))
        rfm, _, _ = ols_r2(np.column_stack([Xf, Xm_all]), np.array(dap))
        sens_rows.append(dict(
            case=name, R2_F_dAMOC=r2_a, R2_F_dAMOCpct=r2_p, R2_F_dSAT=r2_s,
            Shapley_F=0.5 * (r2_p + rfm - rm), Shapley_M=0.5 * (rm + rfm - r2_p),
            Resid=1.0 - rfm, n_pass_strict=p_strict, n_pass_loose=p_loose,
            n_pass_v1716_15=p_15,
        ))
    sens_df = pd.DataFrame(sens_rows)

    # 5. Variance attribution & multi-method confounding audit (Reviewer Point 3)
    m12 = df[df['model'].isin(MULTI_RUN_MODELS)].copy().reset_index(drop=True)
    m11 = m12[m12['sim'] != 'HadCM3_TraCE'].copy().reset_index(drop=True)
    var_rows = []
    for label, sub, xc, yc in [
        ('All n=17 (F_HS1 -> dAMOC_Sv)',           df,  'f_hs1',   'd_amoc'),
        ('All n=17 (F_HS1 -> dAMOC_pct)',          df,  'f_hs1',   'd_amoc_pct'),
        ('All n=17 (F_HS1 -> dSAT_Grn)',           df,  'f_hs1',   'd_sat'),
        ('All n=17 (F_19_15 -> dAMOC_pct)',        df,  'f_19_15', 'd_amoc_pct'),
        ('All n=16 drop HadCM3_TraCE (dAMOC_pct)', df[df['sim'] != 'HadCM3_TraCE'], 'f_hs1', 'd_amoc_pct'),
        ('Multi-run n=12 (F_HS1 -> dAMOC_Sv)',     m12, 'f_hs1',   'd_amoc'),
        ('Multi-run n=12 (F_HS1 -> dAMOC_pct)',    m12, 'f_hs1',   'd_amoc_pct'),
        ('Multi-run n=12 (F_HS1 -> dSAT_Grn)',     m12, 'f_hs1',   'd_sat'),
        ('Multi-run n=12 (F_19_15 -> dAMOC_pct)',  m12, 'f_19_15', 'd_amoc_pct'),
        ('Multi-run n=11 drop HadCM3_TraCE (dAMOC_pct)', m11, 'f_hs1', 'd_amoc_pct'),
        ('Multi-run n=11 drop HadCM3_TraCE (dAMOC_Sv)',  m11, 'f_hs1', 'd_amoc'),
        ('Multi-run n=11 drop HadCM3_TraCE (dSAT_Grn)',  m11, 'f_hs1', 'd_sat'),
        ('Multi-run n=9 drop HadCM3B (dAMOC_pct)',       m12[m12['model'] != 'HadCM3B'], 'f_hs1', 'd_amoc_pct'),
        ('Multi-run n=10 drop UVic (dAMOC_pct)',         m12[m12['model'] != 'UVic'],    'f_hs1', 'd_amoc_pct'),
        ('Uniform+Routed n=9 (F_HS1 -> dAMOC_pct)',      df[df['cls'].isin(['uniform', 'routed'])], 'f_hs1', 'd_amoc_pct'),
    ]:
        row = shapley_decomp(sub, xc, yc)
        row['case'] = label
        var_rows.append(row)

    loro_m12 = {sim: shapley_decomp(m12[m12['sim'] != sim], 'f_hs1', 'd_amoc_pct') for sim in m12['sim']}

    # Leverage & Cook's D for m12
    X12 = np.column_stack([np.ones(len(m12)), m12['f_hs1'].values,
                           pd.get_dummies(m12['model'], drop_first=True, dtype=float).values])
    y12 = m12['d_amoc_pct'].values
    H12 = X12 @ np.linalg.pinv(X12.T @ X12) @ X12.T
    h12 = np.diag(H12)
    b12 = np.linalg.lstsq(X12, y12, rcond=None)[0]
    res12 = y12 - X12 @ b12
    p12 = X12.shape[1]
    mse12 = float(np.sum(res12 ** 2) / (len(y12) - p12))
    cooks12 = (res12 ** 2 / (p12 * mse12)) * (h12 / (1.0 - h12) ** 2)
    Xm12 = np.column_stack([np.ones(len(m12)), pd.get_dummies(m12['model'], drop_first=True, dtype=float).values])
    fw_within = m12['f_hs1'].values - Xm12 @ np.linalg.lstsq(Xm12, m12['f_hs1'].values, rcond=None)[0]
    fw_ss_share = (fw_within ** 2) / np.sum(fw_within ** 2)
    m12_diag = {
        m12.loc[i, 'sim']: dict(leverage=float(h12[i]), cooks_d=float(cooks12[i]), within_F_SS_share=float(fw_ss_share[i]))
        for i in range(len(m12))
    }

    # Additional multi-method attribution diagnostics (bootstrap CI on ShF-ShM, exact permutation, REML LMM)
    shapley_boot = dict(
        all_n17=fast_shapley_bootstrap(df, 'f_hs1', 'd_amoc_pct'),
        multi_n12=fast_shapley_bootstrap(m12, 'f_hs1', 'd_amoc_pct'),
        multi_n11_drop_HadCM3_TraCE=fast_shapley_bootstrap(m11, 'f_hs1', 'd_amoc_pct'),
    )
    perm_tests = dict(
        multi_n12=exact_within_model_permutation(m12, 'f_hs1', 'd_amoc_pct'),
        multi_n11_drop_HadCM3_TraCE=exact_within_model_permutation(m11, 'f_hs1', 'd_amoc_pct'),
    )
    lmm_checks = dict(
        all_n17_F_HS1=fit_lmm_reml(df, 'f_hs1', 'd_amoc_pct'),
        all_n17_F_19_15=fit_lmm_reml(df, 'f_19_15', 'd_amoc_pct'),
        all_n16_drop_HadCM3_TraCE=fit_lmm_reml(df[df['sim'] != 'HadCM3_TraCE'], 'f_hs1', 'd_amoc_pct'),
        multi_n12_F_HS1=fit_lmm_reml(m12, 'f_hs1', 'd_amoc_pct'),
        multi_n11_drop_HadCM3_TraCE=fit_lmm_reml(m11, 'f_hs1', 'd_amoc_pct'),
    )

    var_df = pd.DataFrame(var_rows)
    cols_order = ['case', 'n', 'n_models', 'predictor', 'target', 'R2_F', 'R2_M', 'R2_FM', 'adjR2_FM',
                  'Shapley_F', 'Shapley_M', 'Resid', 'uniq_F', 'uniq_M', 'shared_FM',
                  'F_fw', 'p_fw', 'F_M', 'p_M', 'slope']
    var_df = var_df[cols_order]

    # 6. Counterfactuals (linear OLS + nonlinear hinge/quadratic + early-HS1 cross-check)
    targets = [-35.0, -50.0, -65.0, -75.0]
    cf_main, bp_main = fieller_intervals(df['f_hs1'].values, df['d_amoc_pct'].values, targets)
    cf_early, bp_early = fieller_intervals(df['f_175_16'].values, df['d_amoc_pct_early'].values, [-35.0, -50.0, -65.0])
    _, _, bt = ols_r2(df[['d_amoc_pct']].values, df['d_sat'].values)

    # Nonlinear piecewise-linear hinge & quadratic checks on F_req (17.5-15.0 ka)
    x_all, y_all = df['f_hs1'].values, df['d_amoc_pct'].values
    best_h = None
    for k in np.linspace(0.04, 0.14, 101):
        Xh = np.column_stack([np.ones(len(x_all)), x_all, np.maximum(0.0, x_all - k)])
        bh = np.linalg.lstsq(Xh, y_all, rcond=None)[0]
        sse_h = float(np.sum((y_all - Xh @ bh) ** 2))
        if best_h is None or sse_h < best_h[0]:
            best_h = (sse_h, float(k), bh)
    sse_h, k_best, bh = best_h
    r2_h = float(1.0 - sse_h / np.sum((y_all - y_all.mean()) ** 2))
    adj_h = float(1.0 - (1.0 - r2_h) * (len(x_all) - 1) / (len(x_all) - 3))
    xg_nl = np.linspace(0.0, 0.30, 3001)
    yg_h = bh[0] + bh[1] * xg_nl + bh[2] * np.maximum(0.0, xg_nl - k_best)
    Xq = np.column_stack([np.ones(len(x_all)), x_all, x_all ** 2])
    bq = np.linalg.lstsq(Xq, y_all, rcond=None)[0]
    r2_q = float(1.0 - np.sum((y_all - Xq @ bq) ** 2) / np.sum((y_all - y_all.mean()) ** 2))
    adj_q = float(1.0 - (1.0 - r2_q) * (len(x_all) - 1) / (len(x_all) - 3))
    yg_q = bq[0] + bq[1] * xg_nl + bq[2] * (xg_nl ** 2)
    nonlinear_freq = dict(
        hinge=dict(knot_Sv=k_best, slopes_pct_per_Sv=[float(bh[1]), float(bh[1] + bh[2])],
                   R2=r2_h, adjR2=adj_h,
                   F_req_35_50_65=[float(xg_nl[np.where(yg_h <= t)[0][0]]) for t in (-35.0, -50.0, -65.0)]),
        quadratic=dict(R2=r2_q, adjR2=adj_q,
                       F_req_35_50_65=[float(xg_nl[np.where(yg_q <= t)[0][0]]) for t in (-35.0, -50.0, -65.0)]),
    )

    # LORO (17 drops), LOMO (9 drops), and equal-model-weighted WLS stability of F_req
    def _freq_ols(sub):
        _, _, b_s = ols_r2(sub[['f_hs1']].values, sub['d_amoc_pct'].values)
        return [float((t - b_s[0]) / b_s[1]) for t in (-35.0, -50.0, -65.0)]

    loro_fq = np.array([_freq_ols(df[df['sim'] != s]) for s in df['sim']])
    lomo_fq = np.array([_freq_ols(df[df['model'] != m]) for m in df['model'].unique()])
    w_mod = 1.0 / df.groupby('model')['sim'].transform('count').values
    bw_mod = np.polyfit(df['f_hs1'].values, df['d_amoc_pct'].values, 1, w=np.sqrt(w_mod))
    wls_fq = [float((t - bw_mod[1]) / bw_mod[0]) for t in (-35.0, -50.0, -65.0)]
    freq_stability = dict(
        loro_F35_range=[float(loro_fq[:, 0].min()), float(loro_fq[:, 0].max())],
        loro_F50_range=[float(loro_fq[:, 1].min()), float(loro_fq[:, 1].max())],
        loro_F65_range=[float(loro_fq[:, 2].min()), float(loro_fq[:, 2].max())],
        lomo_F35_range=[float(lomo_fq[:, 0].min()), float(lomo_fq[:, 0].max())],
        lomo_F50_range=[float(lomo_fq[:, 1].min()), float(lomo_fq[:, 1].max())],
        lomo_F65_range=[float(lomo_fq[:, 2].min()), float(lomo_fq[:, 2].max())],
        model_equal_wls_F35_50_65=wls_fq,
        lambeck_17_16_age_shift_m={
            f'{dt:+.1f}ka': float(np.interp(16.0 + dt, lam['age_ka'].values, lam['sea_level_m'].values) -
                                  np.interp(17.0 + dt, lam['age_ka'].values, lam['sea_level_m'].values))
            for dt in (-0.5, -0.3, -0.2, 0.0, 0.2, 0.3)
        },
    )

    lam_175_15 = lam_windows['17p5_15']['rate_Sv']
    lam_17_15 = lam_windows['17_15']['rate_Sv']
    lam_175_16 = lam_windows['17p5_16']['rate_Sv']
    routed_f = df.loc[df['cls'] == 'routed', 'f_hs1']
    routed_min, routed_max = float(routed_f.min()), float(routed_f.max())

    for tgt in targets:
        fq = cf_main[tgt]['F_req_Sv']
        cf_main[tgt]['implied_dSAT_C'] = float(bt[0] + bt[1] * tgt)
        cf_main[tgt]['ratio_vs_Lambeck_17p5_15_global'] = float(fq / lam_175_15)
        cf_main[tgt]['ratio_vs_Lambeck_17_15_global'] = float(fq / lam_17_15)
        cf_main[tgt]['ratio_vs_routed_total_range'] = [float(fq / routed_max), float(fq / routed_min)]
        cf_main[tgt]['S_req_0p04_Sv'] = float(-tgt / 0.04)
        cf_main[tgt]['S_req_0p07_Sv'] = float(-tgt / 0.07)
        cf_main[tgt]['S_req_Lambeck_0p103_Sv'] = float(-tgt / lam_175_15)
    for tgt in [-35.0, -50.0, -65.0]:
        cf_early[tgt]['ratio_vs_Lambeck_17p5_16_global'] = float(cf_early[tgt]['F_req_Sv'] / lam_175_16)

    # Joint pivotal uncertainty propagation: F_req vs alpha_NA * Lambeck (17.5-15.0 ka)
    n_p = len(x_all)
    sse_p = float(np.sum((y_all - (bp_main[0] + bp_main[1] * x_all)) ** 2))
    xm_p, Sxx_p = float(x_all.mean()), float(np.sum((x_all - x_all.mean()) ** 2))
    rng_p = np.random.default_rng(12345)
    N_p = 50000
    sig_d = np.sqrt(sse_p / rng_p.chisquare(n_p - 2, size=N_p))
    b1_d = bp_main[1] + rng_p.normal(size=N_p) * sig_d / np.sqrt(Sxx_p)
    b0_d = (y_all.mean() + rng_p.normal(size=N_p) * sig_d / np.sqrt(n_p)) - b1_d * xm_p
    ok_p = b1_d < -10.0
    b0_d, b1_d, sig_d = b0_d[ok_p], b1_d[ok_p], sig_d[ok_p]
    lam_d = rng_p.normal(lam_175_15, lam_windows['17p5_15']['rate_err95_quad_Sv'] / 1.96, size=len(b0_d))
    eps_d = rng_p.normal(size=len(b0_d)) * sig_d
    joint_budget_prob = {}
    for tgt in (-35.0, -50.0, -65.0):
        fm_d = (tgt - b0_d) / b1_d
        fs_d = (tgt - b0_d - eps_d) / b1_d
        rec = {}
        for alpha, tag in [(1.0, 'global_100pct'), (0.7, 'na_70pct'), (0.5, 'na_50pct')]:
            rat = np.percentile(fm_d / (alpha * lam_d), [2.5, 50.0, 97.5])
            rec[tag] = dict(
                prob_mean_gt_budget=float(np.mean(fm_d > alpha * lam_d)),
                prob_single_gt_budget=float(np.mean(fs_d > alpha * lam_d)),
                mean_ratio_median=float(rat[1]),
                mean_ratio_CI95=[float(rat[0]), float(rat[2])],
            )
        joint_budget_prob[f'drop_{int(abs(tgt))}pct'] = rec

    # 6b. Window-matched F_req vs window-matched Lambeck (global) & total routed across 6 HS1 windows
    wm_rows = []
    for wlabel, h1, h2 in [
        ('17.5-16.0 ka (Early HS1)',   17.5, 16.0),
        ('19.0-15.0 ka (Full deglac)', 19.0, 15.0),
        ('18.0-15.0 ka (Full HS1)',    18.0, 15.0),
        ('17.5-15.0 ka (Default)',     17.5, 15.0),
        ('17.0-15.0 ka (Main melt)',   17.0, 15.0),
        ('16.5-15.0 ka (Peak HS1)',    16.5, 15.0),
    ]:
        xs_w, ys_w, rx_w = [], [], []
        for _, r in df.iterrows():
            sim = r['sim']
            a_s = amoc[sim].values; f_raw = fwf[sim].values
            f_na = np.zeros_like(f_raw) if r['cls'] == 'uniform' else np.where(np.isfinite(f_raw), f_raw, 0.0)
            lm_w = (age >= 19.5) & (age <= 20.0) & np.isfinite(a_s)
            hm_w = (age >= h2) & (age <= h1) & np.isfinite(a_s)
            fm_w = float(np.nanmean(f_na[(age >= h2) & (age <= h1)]))
            xs_w.append(fm_w)
            ys_w.append(100.0 * (a_s[hm_w].mean() - a_s[lm_w].mean()) / a_s[lm_w].mean())
            if r['cls'] == 'routed':
                rx_w.append(fm_w)
        xs_w, ys_w = np.array(xs_w), np.array(ys_w)
        r2_w, _, bw_ols = ols_r2(xs_w[:, None], ys_w)
        f35_w, f50_w, f65_w = [float((t - bw_ols[0]) / bw_ols[1]) for t in (-35.0, -50.0, -65.0)]
        esl_a = float(np.interp(h1, lam['age_ka'].values, lam['sea_level_m'].values))
        esl_b = float(np.interp(h2, lam['age_ka'].values, lam['sea_level_m'].values))
        lam_w_sv = (esl_b - esl_a) * 3.62e14 / ((h1 - h2) * SEC_PER_KYR * 1e6)
        wm_rows.append(dict(
            window=wlabel, R2=r2_w, slope_pct_per_Sv=float(bw_ols[1]),
            F_req_35_Sv=f35_w, F_req_50_Sv=f50_w, F_req_65_Sv=f65_w,
            lambeck_global_Sv=float(lam_w_sv),
            ratio_35_vs_lambeck=float(f35_w / lam_w_sv),
            ratio_50_vs_lambeck=float(f50_w / lam_w_sv),
            ratio_65_vs_lambeck=float(f65_w / lam_w_sv),
            routed_total_min_Sv=float(min(rx_w)), routed_total_max_Sv=float(max(rx_w)),
        ))
    wm_df = pd.DataFrame(wm_rows)

    # 6c. Collinearity R2(F ~ model) & VIF + onset-definition sensitivity
    def vif_stats(sub, xc='f_hs1'):
        Xm = pd.get_dummies(sub['model'], drop_first=True, dtype=float).values
        r2_fm, _, _ = ols_r2(Xm, sub[xc].values)
        return dict(R2_F_given_M=float(r2_fm), VIF=float(1.0 / (1.0 - r2_fm)))

    collinearity = dict(
        all_n17_F_HS1=vif_stats(df, 'f_hs1'),
        all_n17_F_19_15=vif_stats(df, 'f_19_15'),
        all_n16_drop_HadCM3_TraCE=vif_stats(df[df['sim'] != 'HadCM3_TraCE'], 'f_hs1'),
        multi_n12_F_HS1=vif_stats(m12, 'f_hs1'),
        multi_n11_drop_HadCM3_TraCE=vif_stats(m11, 'f_hs1'),
        uniform_routed_n9=vif_stats(df[df['cls'].isin(['uniform', 'routed'])], 'f_hs1'),
    )

    onset_sens = {}
    for defn, fn in [
        ('baseline_max_3Sv_15pct', lambda p: max(3.0, 0.15 * p)),
        ('pct_10',                 lambda p: 0.10 * p),
        ('pct_20',                 lambda p: 0.20 * p),
        ('pct_25',                 lambda p: 0.25 * p),
        ('fixed_2p5Sv',            lambda p: 2.5),
    ]:
        p12 = p15 = 0
        for _, r in df.iterrows():
            a_s = amoc[r['sim']].values
            psi_l = float(a_s[(age >= 19.5) & (age <= 20.0) & np.isfinite(a_s)].mean())
            dm = (age <= 19.8) & (age >= 15.0) & np.isfinite(a_s) & (a_s <= psi_l - fn(psi_l))
            ton = float(age[dm][0]) if dm.any() else np.nan
            ok = (r['d_amoc_pct'] <= -35.0) and (-4.5 <= r['d_sat'] <= 0.5) and (np.isfinite(ton) and 16.8 <= ton <= 18.5)
            if ok and r['v1917'] <= 8.0 and r['v1716'] <= 12.0 and r['v1915'] <= 32.0:
                p12 += 1
            if ok and r['v1917'] <= 8.0 and r['v1716'] <= 15.0 and r['v1915'] <= 32.0:
                p15 += 1
        onset_sens[defn] = dict(n_pass_base=p12, n_pass_v1716_15=p15)

    # 6d. Intra-window AMOC rebounds in TraCE-like & UVic_longhosing (16.5-15.8 & 15.6-15.1 ka)
    rebounds = {}
    for sim in ['HadCM3_TraCE', 'TraCE-21ka', 'iTraCE', 'LOVECLIM', 'UVic_longhosing']:
        a_s = amoc[sim].values
        rec = {}
        for wn, a, b in [('16p5_15p8', 16.5, 15.8), ('15p6_15p1', 15.6, 15.1)]:
            vals = a_s[(age <= a) & (age >= b)]
            rec[f'max_rebound_{wn}_Sv'] = float(np.max(vals - np.minimum.accumulate(vals)))
        rec['mean_shift_15p6_15p1_minus_16p5_15p8_Sv'] = float(
            a_s[(age <= 15.6) & (age >= 15.1)].mean() - a_s[(age <= 16.5) & (age >= 15.8)].mean()
        )
        rebounds[sim] = rec

    # 7. Proxy checks (including Section 4 table & coherent age-shift MC)
    kin_lgm = float(kin[(kin.age_ka >= 19.5) & (kin.age_ka <= 20.0)]['temp'].mean())
    kin_hs1 = float(kin[(kin.age_ka >= 15.0) & (kin.age_ka <= 17.5)]['temp'].mean())
    bz_lgm_ng = float(bz[(bz.age_ka >= 19.5) & (bz.age_ka <= 20.0)]['NGRIP'].mean())
    bz_hs1_ng = float(bz[(bz.age_ka >= 15.0) & (bz.age_ka <= 17.5)]['NGRIP'].mean())
    bz_lgm_4 = float(bz[(bz.age_ka >= 19.5) & (bz.age_ka <= 20.0)]['mean4'].mean())
    bz_hs1_4 = float(bz[(bz.age_ka >= 15.0) & (bz.age_ka <= 17.5)]['mean4'].mean())
    proxies = dict(
        kindler_lgm=kin_lgm,
        kindler_hs1=kin_hs1,
        kindler_dT=float(kin_hs1 - kin_lgm),
        kindler_peak_dT=float(kin[(kin.age_ka >= 14.8) & (kin.age_ka <= 16.5)]['temp'].mean() - kin_lgm),
        kindler_min_dT=float(kin[(kin.age_ka >= 15.0) & (kin.age_ka <= 17.5)]['temp'].min() - kin_lgm),
        kindler_ba_jump=float(kin[(kin.age_ka >= 13.5) & (kin.age_ka <= 14.5)]['temp'].mean() - kin_hs1),
        buizert_ngrip_dT=float(bz_hs1_ng - bz_lgm_ng),
        buizert_4core_dT=float(bz_hs1_4 - bz_lgm_4),
        buizert_4core_ba_jump=float(bz[(bz.age_ka >= 13.5) & (bz.age_ka <= 14.5)]['mean4'].mean() - bz_hs1_4),
        ng_hol=float(ng[(ng.age_ka >= 0) & (ng.age_ka <= 8)]['path'].mean()),
        ng_lgm=float(ng[(ng.age_ka >= 19.5) & (ng.age_ka <= 21.0)]['path'].mean()),
        ng_hs1=float(ng[(ng.age_ka >= 15.0) & (ng.age_ka <= 17.5)]['path'].mean()),
        ng_peak=float(ng[(ng.age_ka >= 15.0) & (ng.age_ka <= 16.5)]['path'].mean()),
        mc_lgm=float(mc[(mc.age_ka >= 18.5) & (mc.age_ka <= 21.0)]['pa/th232'].mean()),
        mc_hs1=float(mc[(mc.age_ka >= 15.0) & (mc.age_ka <= 17.5)]['pa/th232'].mean()),
        mc_peak=float(mc[(mc.age_ka >= 15.0) & (mc.age_ka <= 16.5)]['pa/th232'].mean()),
        jena_hol=float(jn[(jn.age_ka >= 0.0) & (jn.age_ka <= 10.0)].bp_kyr.mean()),
        jena_lgm=float(jn[(jn.age_ka >= 18.5) & (jn.age_ka <= 22.5)].bp_kyr.mean()),
        jena_early=float(jn[(jn.age_ka >= 16.5) & (jn.age_ka <= 17.8)].bp_kyr.mean()),
        jena_reint1=float(jn[(jn.age_ka >= 15.8) & (jn.age_ka <= 16.5)].bp_kyr.mean()),
        jena_pulse2=float(jn[(jn.age_ka >= 15.2) & (jn.age_ka <= 15.6)].bp_kyr.mean()),
        jena_ba=float(jn[(jn.age_ka >= 13.5) & (jn.age_ka <= 14.8)].bp_kyr.mean()),
    )
    proxies['ng_linear_drop_pct'] = float(100.0 * (1.0 - (0.093 - proxies['ng_hs1']) / (0.093 - proxies['ng_lgm'])))
    proxies['mc_linear_drop_pct'] = float(100.0 * (1.0 - (0.093 - proxies['mc_hs1']) / (0.093 - proxies['mc_lgm'])))
    rng_amc = np.random.default_rng(42)
    ng_a0, ng_p0 = ng['age_ka'].values, ng['path'].values
    sh_ng = rng_amc.normal(0.0, 0.25, size=2000)
    ng_mc_drops = np.array([
        100.0 * (ng_p0[(ng_a0 + s >= 15.0) & (ng_a0 + s <= 17.5)].mean() -
                 ng_p0[(ng_a0 + s >= 19.5) & (ng_a0 + s <= 21.0)].mean()) /
        (0.093 - ng_p0[(ng_a0 + s >= 19.5) & (ng_a0 + s <= 21.0)].mean())
        for s in sh_ng
    ])
    kin_a0, kin_t0 = kin['age_ka'].values, kin['temp'].values
    sh_kn = rng_amc.normal(0.0, 0.15, size=2000)
    kin_mc_dts = np.array([
        kin_t0[(kin_a0 + s >= 15.0) & (kin_a0 + s <= 17.5)].mean() -
        kin_t0[(kin_a0 + s >= 19.5) & (kin_a0 + s <= 20.0)].mean()
        for s in sh_kn
    ])
    proxies['age_mc_check'] = dict(
        ng2018_linear_drop_pct=[float(ng_mc_drops.mean()), float(np.percentile(ng_mc_drops, 2.5)), float(np.percentile(ng_mc_drops, 97.5))],
        kindler_dT_C=[float(kin_mc_dts.mean()), float(np.percentile(kin_mc_dts, 2.5)), float(np.percentile(kin_mc_dts, 97.5))],
    )
    ng_res_ratio = (0.093 / proxies['ng_hs1'] - 1.0) / (0.093 / proxies['ng_lgm'] - 1.0)
    mc_res_ratio = (0.093 / proxies['mc_hs1'] - 1.0) / (0.093 / proxies['mc_lgm'] - 1.0)
    proxies['path_scavenging_sensitivity'] = dict(
        ng_drop_pct_at_k2x=float((2.0 * ng_res_ratio - 1.0) * 100.0),
        mc_drop_pct_at_k2x=float((2.0 * mc_res_ratio - 1.0) * 100.0),
        ng_k_factor_for_minus35pct=float(0.65 / ng_res_ratio),
        mc_k_factor_for_minus35pct=float(0.65 / mc_res_ratio),
    )
    # Pre-17.0 ka early-HS1 overturning audit (Ng 2018 & McManus 2004 vs LOVECLIM & TraCE-21ka)
    ng_175_170 = float(ng[(ng.age_ka >= 17.0) & (ng.age_ka <= 17.5)]['path'].mean())
    mc_176_170 = float(mc[(mc.age_ka >= 17.0) & (mc.age_ka <= 17.6)]['pa/th232'].mean())
    ng_early_lin = float(100.0 * (1.0 - (0.093 - ng_175_170) / (0.093 - proxies['ng_lgm'])))
    mc_early_lin = float(100.0 * (1.0 - (0.093 - mc_176_170) / (0.093 - proxies['mc_lgm'])))
    early_pre17 = dict(
        ng_17p5_17p0_lin_drop_pct=ng_early_lin,
        ng_frac_completed_by_17ka=float(ng_early_lin / proxies['ng_linear_drop_pct']),
        mc_17p6_17p0_lin_drop_pct=mc_early_lin,
        mc_frac_completed_by_17ka=float(mc_early_lin / proxies['mc_linear_drop_pct']),
    )
    for s_e in ('LOVECLIM', 'TraCE-21ka', 'HadCM3_TraCE', 'iTraCE'):
        a_e = amoc[s_e].values
        pl_e = float(a_e[(age >= 19.5) & (age <= 20.0)].mean())
        pe_e = float(a_e[(age >= 17.0) & (age <= 17.5)].mean())
        early_pre17[f'{s_e}_dAMOC_17p5_17p0_pct'] = float(100.0 * (pe_e - pl_e) / pl_e)
    # Continuous 19-15 ka fractional-AMOC trajectory RMSE vs Ng 2018 linear proxy
    m1915_ng = (age >= 15.0) & (age <= 19.0)
    ng_s = ng.sort_values('age_ka')
    ng_frac = (0.093 - np.interp(age[m1915_ng], ng_s['age_ka'].values, ng_s['path'].values)) / (0.093 - proxies['ng_lgm'])
    traj_rmse = {}
    for _, r_tr in df.iterrows():
        a_tr = amoc[r_tr['sim']].values[m1915_ng]
        ok_tr = np.isfinite(a_tr)
        traj_rmse[r_tr['sim']] = float(np.sqrt(np.mean((a_tr[ok_tr] / r_tr['psi_lgm'] - ng_frac[ok_tr]) ** 2)) * 100.0)
    early_pre17['traj_19_15_rmse_vs_ng2018_pct'] = traj_rmse
    proxies['early_pre17ka_overturning'] = early_pre17

    a_uv, f_uv = amoc['UVic_shorthosing'].values, fwf['UVic_shorthosing'].values
    lgm_u = float(a_uv[(age >= 19.5) & (age <= 20.0)].mean())
    h_uv = float(a_uv[(age >= 17.0) & (age <= 18.9)].mean())
    uvic_active = dict(d_amoc_Sv=h_uv - lgm_u, d_amoc_pct=100.0 * (h_uv - lgm_u) / lgm_u,
                       f_mean_Sv=float(f_uv[(age >= 17.0) & (age <= 18.9)].mean()))

    # 8. TraCE-21K-II Greenland box-vs-site representation & exact Fig. 2c box QA
    tr_s = tr_grn.sort_values('age_ka').reset_index(drop=True)
    tr_box100 = tr_s['box_65_82N_30_55W'].rolling(10, center=True, min_periods=5).mean().values
    sat_sub = sat[(sat['age_ka'] >= 15.0) & (sat['age_ka'] <= 20.8)].dropna(subset=['TraCE-21ka'])
    raw_i = np.interp(sat_sub['age_ka'].values, tr_s['age_ka'].values, tr_box100)
    raw_ref = float(tr_s[(tr_s['age_ka'] >= 19.5) & (tr_s['age_ka'] <= 20.0)]['box_65_82N_30_55W'].mean())
    dig_ref = float(sat_sub[(sat_sub['age_ka'] >= 19.5) & (sat_sub['age_ka'] <= 20.0)]['TraCE-21ka'].mean())
    qa_diff = (sat_sub['TraCE-21ka'].values - dig_ref) - (raw_i - raw_ref)
    qa_diff_dm = qa_diff - qa_diff.mean()
    tr_dT = {}
    for col in ['box_65_82N_30_55W', 'interior_70_79N_35_50W', 'NGRIP', 'NEEM', 'GISP2', 'Dye3', 'box_DJF', 'box_JJA']:
        ref_v = float(tr_s[(tr_s['age_ka'] >= 19.5) & (tr_s['age_ka'] <= 20.0)][col].mean())
        hs1_v = float(tr_s[(tr_s['age_ka'] >= 15.0) & (tr_s['age_ka'] <= 17.5)][col].mean())
        tr_dT[col] = hs1_v - ref_v
    tr_mean4 = float(np.mean([tr_dT[c] for c in ('NEEM', 'NGRIP', 'GISP2', 'Dye3')]))
    box_over_ngrip = float(tr_dT['box_65_82N_30_55W'] / tr_dT['NGRIP'])
    df_by_sim = df.set_index('sim')
    grn_repr = dict(
        qa_fig2c_box_100yr=dict(
            rms_ref20_19p5_C=float(np.sqrt(np.mean(qa_diff ** 2))),
            rms_demeaned_C=float(np.sqrt(np.mean(qa_diff_dm ** 2))),
            bias_C=float(qa_diff.mean()),
            pearson_r=float(np.corrcoef(sat_sub['TraCE-21ka'].values, raw_i)[0, 1]),
            n=int(len(sat_sub)),
        ),
        dT_17p5_15_minus_20_19p5_C=dict(**tr_dT, mean4_cores=tr_mean4),
        ratios=dict(
            box_over_interior=float(tr_dT['box_65_82N_30_55W'] / tr_dT['interior_70_79N_35_50W']),
            box_over_NGRIP=box_over_ngrip,
            box_over_mean4=float(tr_dT['box_65_82N_30_55W'] / tr_mean4),
        ),
        ngrip_scaled_HadCM3_TraCE_C=float(df_by_sim.loc['HadCM3_TraCE', 'd_sat'] / box_over_ngrip),
        ngrip_scaled_iTraCE_C=float(df_by_sim.loc['iTraCE', 'd_sat'] / box_over_ngrip),
    )

    # 9. Digitization-noise Monte Carlo stress test (2,000 draws calibrated to QA RMS)
    rng_dig = np.random.default_rng(2026)
    sims_ord = list(df['sim'])
    cls_ord = list(df['cls'])
    mdl_ord = list(df['model'])
    A0 = np.column_stack([amoc[s].values for s in sims_ord])
    T0 = np.column_stack([sat[s].values for s in sims_ord])
    F0 = np.column_stack([
        np.zeros(len(age)) if c == 'uniform' else np.where(np.isfinite(fwf[s].values), fwf[s].values, 0.0)
        for s, c in zip(sims_ord, cls_ord)
    ])
    nonunif = np.array([c != 'uniform' for c in cls_ord])
    lm_m = (age >= 19.5) & (age <= 20.0)
    hm_m = (age >= 15.0) & (age <= 17.5)
    m1917 = (age <= 19.0) & (age >= 17.0)
    m1716 = (age <= 17.0) & (age >= 16.0)
    m1915 = (age <= 19.0) & (age >= 15.0)
    win_on = (age <= 19.8) & (age >= 15.0)
    ar1917, ar1716, ar1915 = age[m1917][::-1], age[m1716][::-1], age[m1915][::-1]
    m12_i = np.array([i for i, m in enumerate(mdl_ord) if m in MULTI_RUN_MODELS])
    m11_i = np.array([i for i in m12_i if sims_ord[i] != 'HadCM3_TraCE'])
    Xm12_d = pd.get_dummies([mdl_ord[i] for i in m12_i], drop_first=True, dtype=float).values
    Xm11_d = pd.get_dummies([mdl_ord[i] for i in m11_i], drop_first=True, dtype=float).values
    N_DIG = 2000
    pb_d = np.zeros(N_DIG, dtype=int)
    pl_d = np.zeros(N_DIG, dtype=int)
    p15_d = np.zeros(N_DIG, dtype=int)
    f50_d = np.zeros(N_DIG)
    s12_d = np.zeros(N_DIG)
    s11_d = np.zeros(N_DIG)
    for k in range(N_DIG):
        Ak = A0 + rng_dig.normal(0.0, 0.09, A0.shape)
        Tk = T0 + rng_dig.normal(0.0, 0.08, T0.shape)
        Fk = F0.copy()
        Fk[:, nonunif] = np.maximum(0.0, F0[:, nonunif] + rng_dig.normal(0.0, 0.002, (len(age), int(nonunif.sum()))))
        pl_k = np.nanmean(Ak[lm_m], axis=0)
        dp_k = 100.0 * (np.nanmean(Ak[hm_m], axis=0) - pl_k) / pl_k
        dt_k = np.nanmean(Tk[hm_m], axis=0) - np.nanmean(Tk[lm_m], axis=0)
        fh_k = np.mean(Fk[hm_m], axis=0)
        v1_k = np.trapezoid(Fk[m1917][::-1], ar1917, axis=0) * M_SLE_PER_SV_KYR
        v2_k = np.trapezoid(Fk[m1716][::-1], ar1716, axis=0) * M_SLE_PER_SV_KYR
        v3_k = np.trapezoid(Fk[m1915][::-1], ar1915, axis=0) * M_SLE_PER_SV_KYR
        on_k = np.zeros(len(sims_ord), dtype=bool)
        for j in range(len(sims_ord)):
            dm_j = win_on & np.isfinite(Ak[:, j]) & (Ak[:, j] <= pl_k[j] - max(3.0, 0.15 * pl_k[j]))
            if dm_j.any():
                on_k[j] = (16.8 <= age[dm_j][0] <= 18.5)
        core_k = (dp_k <= -35.0) & (dt_k >= -4.5) & (dt_k <= 0.5) & on_k
        pb_d[k] = int(np.sum(core_k & (v1_k <= 8.0) & (v2_k <= 12.0) & (v3_k <= 32.0)))
        pl_d[k] = int(np.sum(core_k & (v1_k <= l1917) & (v2_k <= l1716) & (v3_k <= l1915)))
        p15_d[k] = int(np.sum(core_k & (v1_k <= 8.0) & (v2_k <= 15.0) & (v3_k <= 32.0)))
        _, _, bk = ols_r2(fh_k[:, None], dp_k)
        f50_d[k] = (-50.0 - bk[0]) / bk[1]
        for out_a, idx_a, Xm_a in ((s12_d, m12_i, Xm12_d), (s11_d, m11_i, Xm11_d)):
            xf_a = fh_k[idx_a][:, None]; yy_a = dp_k[idx_a]
            rf_a, _, _ = ols_r2(xf_a, yy_a)
            rm_a, _, _ = ols_r2(Xm_a, yy_a)
            rfm_a, _, _ = ols_r2(np.column_stack([xf_a, Xm_a]), yy_a)
            out_a[k] = 0.5 * (rf_a + rfm_a - rm_a) - 0.5 * (rm_a + rfm_a - rf_a)
    dig_mc = dict(
        n_draws=N_DIG, sigma_amoc_Sv=0.09, sigma_sat_C=0.08, sigma_fwf_Sv=0.002,
        prob_pass_base_eq_0=float(np.mean(pb_d == 0)),
        prob_pass_lam95lin_eq_0=float(np.mean(pl_d == 0)),
        prob_pass_v1716_15_eq_1=float(np.mean(p15_d == 1)),
        F_req_50_mean_Sv=float(f50_d.mean()), F_req_50_sd_Sv=float(f50_d.std()),
        prob_n12_shF_gt_shM=float(np.mean(s12_d > 0.0)),
        prob_n11_shF_lt_shM=float(np.mean(s11_d < 0.0)),
    )

    # 10. Coupled-GCM Greenland thermal-overturning scaling (dT_Grn vs dAMOC Sv) & LOVECLIM offset test
    gcm_models = {'CCSM3', 'FAMOUS', 'HadCM3B', 'iCESM1.3', 'MIROC', 'MPI-ESM-CR'}
    df['is_gcm'] = df['model'].isin(gcm_models)

    def _fit_dT_dAMOC(sub):
        x_t, y_t = sub['d_amoc'].values, sub['d_sat'].values
        r2_t, _, b_t = ols_r2(x_t[:, None], y_t)
        n_t = len(x_t)
        s_t = float(np.sqrt(np.sum((y_t - (b_t[0] + b_t[1] * x_t)) ** 2) / (n_t - 2)))
        xl = float(df_by_sim.loc['LOVECLIM', 'd_amoc'])
        yl = float(df_by_sim.loc['LOVECLIM', 'd_sat'])
        yp = float(b_t[0] + b_t[1] * xl)
        se_p = s_t * np.sqrt(1.0 + 1.0 / n_t + (xl - x_t.mean()) ** 2 / np.sum((x_t - x_t.mean()) ** 2))
        t_out = float((yl - yp) / se_p)
        p_out = float(2.0 * (1.0 - stats.t.cdf(abs(t_out), n_t - 2)))
        r2_pct = float(np.corrcoef(sub['d_amoc_pct'].values, y_t)[0, 1] ** 2)
        da_45 = float((-4.5 - b_t[0]) / b_t[1])
        return dict(
            n=n_t, intercept_C=float(b_t[0]), slope_C_per_Sv=float(b_t[1]),
            R2_dAMOC_Sv=r2_t, R2_dAMOC_pct=r2_pct, resid_sd_C=s_t,
            dAMOC_at_minus4p5C_Sv=da_45, max_psi_lgm_at_65pct_Sv=float(-da_45 / 0.65),
            pred_LOVECLIM_C=yp, resid_LOVECLIM_C=float(yl - yp),
            t_outlier_LOVECLIM=t_out, p_outlier_LOVECLIM=p_out,
        )

    gcms_df = df[df['is_gcm']]
    loro_gcm = [_fit_dT_dAMOC(gcms_df[gcms_df['sim'] != s]) for s in gcms_df['sim']]
    thermal_coupling = dict(
        all_n16_drop_LOVECLIM=_fit_dT_dAMOC(df[df['sim'] != 'LOVECLIM']),
        coupled_gcms_n10=_fit_dT_dAMOC(gcms_df),
        gcm_loro_R2_range=[min(d['R2_dAMOC_Sv'] for d in loro_gcm), max(d['R2_dAMOC_Sv'] for d in loro_gcm)],
        gcm_loro_slope_range=[min(d['slope_C_per_Sv'] for d in loro_gcm), max(d['slope_C_per_Sv'] for d in loro_gcm)],
        gcm_loro_dAMOC45_range=[min(d['dAMOC_at_minus4p5C_Sv'] for d in loro_gcm), max(d['dAMOC_at_minus4p5C_Sv'] for d in loro_gcm)],
        uniform_n4_mean_dT_C=float(df.loc[df['cls'] == 'uniform', 'd_sat'].mean()),
    )

    # 11. Harmonized boundary-condition audit (AICC2012 GHG n=13 & AICC2012+ICE-6G_C n=9)
    df_bc = df.copy()
    harmonized_bc = {}
    for key_bc, mask_bc in [
        ('AICC2012_n13', df_bc['ghg'] == 'AICC2012'),
        ('AICC2012_drop_HadCM3_TraCE_n12', (df_bc['ghg'] == 'AICC2012') & (df_bc['sim'] != 'HadCM3_TraCE')),
        ('AICC2012_ICE6GC_n9', (df_bc['ghg'] == 'AICC2012') & (df_bc['ice'] == 'ICE-6G_C')),
        ('AICC2012_ICE6GC_drop_HadCM3_TraCE_n8', (df_bc['ghg'] == 'AICC2012') & (df_bc['ice'] == 'ICE-6G_C') & (df_bc['sim'] != 'HadCM3_TraCE')),
    ]:
        sub_bc = df_bc[mask_bc].copy().reset_index(drop=True)
        sh_bc = shapley_decomp(sub_bc, 'f_hs1', 'd_amoc_pct')
        _, _, b_bc = ols_r2(sub_bc[['f_hs1']].values, sub_bc['d_amoc_pct'].values)
        r2_tb, _, bt_bc = ols_r2(sub_bc[['d_amoc']].values, sub_bc['d_sat'].values)
        harmonized_bc[key_bc] = dict(
            n=len(sub_bc), R2_F=sh_bc['R2_F'], Shapley_F=sh_bc['Shapley_F'],
            Shapley_M=sh_bc['Shapley_M'], shared_FM=sh_bc['shared_FM'],
            F_req_35_50_65=[float((t - b_bc[0]) / b_bc[1]) for t in (-35.0, -50.0, -65.0)],
            dT_vs_dAMOC_Sv=dict(intercept_C=float(bt_bc[0]), slope_C_per_Sv=float(bt_bc[1]), R2=r2_tb),
        )

    # 12. DF-penalized attribution (adj-R2 Shapley, partial omega^2, BIC) & sustained-vs-peak forcing test
    def _df_penalized(sub):
        y_d = sub['d_amoc_pct'].values
        n_d = len(y_d)
        Xf_d = sub[['f_hs1']].values
        Xm_d = pd.get_dummies(sub['model'], drop_first=True, dtype=float).values
        Xfm_d = np.column_stack([Xf_d, Xm_d])

        def _fit_d(X_in):
            X1 = np.column_stack([np.ones(n_d), X_in])
            kp = X_in.shape[1]
            b_in = np.linalg.lstsq(X1, y_d, rcond=None)[0]
            sse_in = float(np.sum((y_d - X1 @ b_in) ** 2))
            r2_in = 1.0 - sse_in / float(np.sum((y_d - y_d.mean()) ** 2))
            adj_in = 1.0 - (1.0 - r2_in) * (n_d - 1) / max(1, n_d - kp - 1)
            kt = kp + 2
            ll_in = -0.5 * n_d * (np.log(2.0 * np.pi * sse_in / n_d) + 1.0)
            return dict(df=kp, sse=sse_in, adj_r2=adj_in, bic=float(kt * np.log(n_d) - 2.0 * ll_in))

        sf, sm_, sfm = _fit_d(Xf_d), _fit_d(Xm_d), _fit_d(Xfm_d)
        mse = sfm['sse'] / (n_d - sfm['df'] - 1)
        ssf_c, ssm_c = sm_['sse'] - sfm['sse'], sf['sse'] - sfm['sse']
        om2_f = float(max(0.0, (ssf_c - mse) / (ssf_c + (n_d - 1) * mse)))
        om2_m = float(max(0.0, (ssm_c - sm_['df'] * mse) / (ssm_c + (n_d - sm_['df']) * mse)))
        return dict(
            adj_shapley_F=float(0.5 * (sf['adj_r2'] + sfm['adj_r2'] - sm_['adj_r2'])),
            adj_shapley_M=float(0.5 * (sm_['adj_r2'] + sfm['adj_r2'] - sf['adj_r2'])),
            partial_omega2_F=om2_f, partial_omega2_M=om2_m,
            BIC_F=sf['bic'], BIC_M=sm_['bic'], BIC_FM=sfm['bic'],
        )

    df_penalized_attr = dict(
        all_n17=_df_penalized(df),
        all_n16_drop_HadCM3_TraCE=_df_penalized(df[df['sim'] != 'HadCM3_TraCE']),
        multi_n12=_df_penalized(m12),
        multi_n11_drop_HadCM3_TraCE=_df_penalized(m11),
    )

    hm_s = (age >= 15.0) & (age <= 17.5)
    dur_010, fpk_hs1 = [], []
    for _, r_s in df.iterrows():
        f_r = fwf[r_s['sim']].values
        f_n = np.zeros_like(f_r) if r_s['cls'] == 'uniform' else np.where(np.isfinite(f_r), f_r, 0.0)
        dur_010.append(float(np.sum(f_n[hm_s] >= 0.10) * 0.05))
        fpk_hs1.append(float(np.max(f_n[hm_s])))
    y_17 = df['d_amoc_pct'].values
    sustained_vs_peak = {}
    for pname, xvec in [
        ('F_HS1_mean', df['f_hs1'].values),
        ('F_peak_17p5_15', np.array(fpk_hs1)),
        ('dur_ge_0p10Sv_kyr', np.array(dur_010)),
        ('V_19_15_sle', df['v1915'].values),
    ]:
        r2_p, _, _ = ols_r2(xvec[:, None], y_17)
        sse_p = (1.0 - r2_p) * float(np.sum((y_17 - y_17.mean()) ** 2))
        ll_p = -0.5 * 17 * (np.log(2.0 * np.pi * sse_p / 17.0) + 1.0)
        aicc_p = float(6.0 - 2.0 * ll_p + (2.0 * 3 * 4) / (17 - 3 - 1))
        sustained_vs_peak[pname] = dict(R2=r2_p, AICc=aicc_p)

    # 13. 9-model & 6-GCM cluster-bootstrap (5,000 draws) + non-parametric Theil-Sen / Spearman & Jena Welch test
    rng_cb = np.random.default_rng(202609)
    n_cb = 5000
    all_models = sorted(df['model'].unique())
    f_arr_cb, y_arr_cb = df['f_hs1'].values, df['d_amoc_pct'].values
    m_idx = [np.where(df['model'].values == m)[0] for m in all_models]
    lam_cb = rng_cb.normal(lam_175_15, lam_windows['17p5_15']['rate_err95_quad_Sv'] / 1.96, size=n_cb)
    cb_r35, cb_r50, cb_r65 = [], [], []
    for k in range(n_cb):
        ch = rng_cb.integers(0, len(all_models), size=len(all_models))
        ix = np.concatenate([m_idx[i] for i in ch])
        xc, yc = f_arr_cb[ix], y_arr_cb[ix]
        xm_c = xc.mean(); dx_c = xc - xm_c; sxx_c = float(np.dot(dx_c, dx_c))
        if sxx_c < 1e-10:
            continue
        b1_c = float(np.dot(dx_c, yc - yc.mean()) / sxx_c)
        if b1_c >= -20.0:
            continue
        b0_c = float(yc.mean() - b1_c * xm_c)
        cb_r35.append(((-35.0 - b0_c) / b1_c) / lam_cb[k])
        cb_r50.append(((-50.0 - b0_c) / b1_c) / lam_cb[k])
        cb_r65.append(((-65.0 - b0_c) / b1_c) / lam_cb[k])
    gcm_m_list = sorted(gcms_df['model'].unique())
    gx_arr, gy_arr = gcms_df['d_amoc'].values, gcms_df['d_sat'].values
    g_idx = [np.where(gcms_df['model'].values == m)[0] for m in gcm_m_list]
    cb_gsl, cb_g45 = [], []
    for _ in range(n_cb):
        ch = rng_cb.integers(0, len(gcm_m_list), size=len(gcm_m_list))
        ix = np.concatenate([g_idx[i] for i in ch])
        xg_c, yg_c = gx_arr[ix], gy_arr[ix]
        xm_g = xg_c.mean(); dx_g = xg_c - xm_g; sxx_g = float(np.dot(dx_g, dx_g))
        if sxx_g < 1.0:
            continue
        b1_g = float(np.dot(dx_g, yg_c - yg_c.mean()) / sxx_g)
        if b1_g <= 0.1:
            continue
        b0_g = float(yg_c.mean() - b1_g * xm_g)
        cb_gsl.append(b1_g)
        cb_g45.append(float((-4.5 - b0_g) / b1_g))
    ts_f = stats.theilslopes(df['d_amoc_pct'].values, df['f_hs1'].values)
    ts_g = stats.theilslopes(gcms_df['d_sat'].values, gcms_df['d_amoc'].values)
    e1_j = jn[(jn.age_ka >= 16.5) & (jn.age_ka <= 17.8)]['bp_kyr'].values
    r1_j = jn[(jn.age_ka >= 15.8) & (jn.age_ka <= 16.5)]['bp_kyr'].values
    t_j, p_j = stats.ttest_ind(e1_j, r1_j, equal_var=False)
    cluster_nonparam = dict(
        spearman_F_HS1_dAMOC_pct=dict(rho=float(stats.spearmanr(df['f_hs1'], df['d_amoc_pct']).statistic),
                                      p=float(stats.spearmanr(df['f_hs1'], df['d_amoc_pct']).pvalue)),
        theil_sen_F_HS1_slope=float(ts_f.slope),
        cluster_boot_9models_ratio_vs_lambeck=dict(
            drop_35pct=dict(CI95=[float(np.percentile(cb_r35, 2.5)), float(np.percentile(cb_r35, 97.5))],
                            P_gt_1=float(np.mean(np.array(cb_r35) > 1.0))),
            drop_50pct=dict(CI95=[float(np.percentile(cb_r50, 2.5)), float(np.percentile(cb_r50, 97.5))],
                            P_gt_1=float(np.mean(np.array(cb_r50) > 1.0))),
            drop_65pct=dict(CI95=[float(np.percentile(cb_r65, 2.5)), float(np.percentile(cb_r65, 97.5))],
                            P_gt_1=float(np.mean(np.array(cb_r65) > 1.0))),
        ),
        theil_sen_gcm_dT_dAMOC_slope=float(ts_g.slope),
        cluster_boot_6gcms=dict(
            slope_CI95=[float(np.percentile(cb_gsl, 2.5)), float(np.percentile(cb_gsl, 97.5))],
            dAMOC_at_minus4p5C_CI95=[float(np.percentile(cb_g45, 2.5)), float(np.percentile(cb_g45, 97.5))],
        ),
        jena2026_early_vs_reint1_welch=dict(diff_kyr=float(e1_j.mean() - r1_j.mean()), t=float(t_j), p=float(p_j)),
    )

    # 14. Absolute-Sv F_req cross-check (dAMOC Sv ~ F_HS1) for -7, -10, -13 Sv (35/50/65% of 20 Sv LGM)
    abs_sv_freq = {}
    for k_sv, sub_sv in [('all_n17', df), ('coupled_gcms_n10', gcms_df), ('all_n16_drop_LOVECLIM', df[df['sim'] != 'LOVECLIM'])]:
        cf_sv, b_sv = fieller_intervals(sub_sv['f_hs1'].values, sub_sv['d_amoc'].values, [-7.0, -9.8, -10.0, -13.0])
        r2_sv, _, _ = ols_r2(sub_sv[['f_hs1']].values, sub_sv['d_amoc'].values)
        abs_sv_freq[k_sv] = dict(
            R2=r2_sv, slope_Sv_per_Sv=float(b_sv[1]),
            F_req_7_10_13_Sv=[float(cf_sv[t]['F_req_Sv']) for t in (-7.0, -10.0, -13.0)],
            ratio_vs_lambeck_7_10_13=[float(cf_sv[t]['F_req_Sv'] / lam_175_15) for t in (-7.0, -10.0, -13.0)],
            F_req_9p8Sv_Sv=float(cf_sv[-9.8]['F_req_Sv']),
        )

    # 15. Forcing-class confounding, design-matrix rank & flux-coverage gap audit (Review Round 2 Point 1)
    def _group_audit(sub_g):
        f_min, f_max = float(sub_g['f_hs1'].min()), float(sub_g['f_hs1'].max())
        ices = sorted(sub_g['ice'].unique().tolist())
        ghgs = sorted(sub_g['ghg'].unique().tolist())
        return dict(
            sims=sub_g['sim'].tolist(),
            n=int(len(sub_g)),
            f_hs1_range_Sv=[f_min, f_max],
            v19_15_range_m=[float(sub_g['v1915'].min()), float(sub_g['v1915'].max())],
            psi_lgm_range_Sv=[float(sub_g['psi_lgm'].min()), float(sub_g['psi_lgm'].max())],
            dAMOC_Sv_range=[float(sub_g['d_amoc'].min()), float(sub_g['d_amoc'].max())],
            dAMOC_pct_range=[float(sub_g['d_amoc_pct'].min()), float(sub_g['d_amoc_pct'].max())],
            dSAT_C_range=[float(sub_g['d_sat'].min()), float(sub_g['d_sat'].max())],
            ice_sheets=ices,
            ghg_protocols=ghgs,
            harmonized_ice_and_ghg=bool(len(ices) == 1 and len(ghgs) == 1),
            matched_mean_flux_within_0p015Sv=bool((f_max - f_min) <= 0.015),
        )

    Xm_rk = pd.get_dummies(df_bc['model'], drop_first=True, dtype=float).values
    Xi_rk = pd.get_dummies(df_bc['ice'], drop_first=True, dtype=float).values
    Xg_rk = pd.get_dummies(df_bc['ghg'], drop_first=True, dtype=float).values
    ones17 = np.ones((len(df_bc), 1))
    design_rank = dict(
        model_only_rank=int(np.linalg.matrix_rank(np.hstack([ones17, Xm_rk]))),
        model_plus_ghg_rank=int(np.linalg.matrix_rank(np.hstack([ones17, Xm_rk, Xg_rk]))),
        model_plus_ice_rank=int(np.linalg.matrix_rank(np.hstack([ones17, Xm_rk, Xi_rk]))),
        model_plus_ice_ghg_rank=int(np.linalg.matrix_rank(np.hstack([ones17, Xm_rk, Xi_rk, Xg_rk]))),
        model_plus_ice_ghg_F_rank=int(np.linalg.matrix_rank(np.hstack([ones17, Xm_rk, Xi_rk, Xg_rk, df_bc[['f_hs1']].values]))),
        ghg_collinear_with_model=bool(np.linalg.matrix_rank(np.hstack([ones17, Xm_rk, Xg_rk])) == np.linalg.matrix_rank(np.hstack([ones17, Xm_rk]))),
    )

    sf_sub = df_bc[df_bc['f_hs1'] >= 0.10]
    sf_sens = sf_sub['s_amoc_pct_win'].values.astype(float)
    strongly_forced_sens = dict(
        sims=sf_sub['sim'].tolist(),
        s_amoc_pct_per_Sv_range=[float(sf_sens.min()), float(sf_sens.max())],
        s_amoc_pct_per_Sv_median=float(np.median(sf_sens)),
        s_req_50_to_65_at_0p04_0p07_Sv=[float(50.0 / 0.07), float(65.0 / 0.04)],
        ratio_s_req_vs_strongly_forced=[float((50.0 / 0.07) / sf_sens.max()), float((65.0 / 0.04) / sf_sens.min())],
    )

    low_f = df_bc[df_bc['f_hs1'] <= lam_175_15]
    high_f = df_bc[df_bc['f_hs1'] > lam_175_15]
    confounding_audit = dict(
        design_matrix_rank=design_rank,
        strongly_forced_sensitivity_check=strongly_forced_sens,
        forcing_classes=dict(
            Uniform_ICE6GC=_group_audit(df_bc[(df_bc['cls'] == 'uniform') & (df_bc['ice'] == 'ICE-6G_C')]),
            Routed_ICE6GC=_group_audit(df_bc[(df_bc['cls'] == 'routed') & (df_bc['ice'] == 'ICE-6G_C')]),
            Routed_GLAC1D=_group_audit(df_bc[(df_bc['cls'] == 'routed') & (df_bc['ice'] == 'GLAC-1D')]),
            TraCE_like=_group_audit(df_bc[df_bc['cls'] == 'trace_like']),
            UVic_longhosing_vs_LOVECLIM=_group_audit(df_bc[df_bc['sim'].isin(['UVic_longhosing', 'LOVECLIM'])]),
        ),
        trace_like_subpairs=dict(
            HadCM3_TraCE_vs_TraCE21ka=_group_audit(df_bc[df_bc['sim'].isin(['HadCM3_TraCE', 'TraCE-21ka'])]),
            HadCM3_TraCE_vs_iTraCE=_group_audit(df_bc[df_bc['sim'].isin(['HadCM3_TraCE', 'iTraCE'])]),
        ),
        flux_coverage_gap=dict(
            n_le_lambeck_17p5_15=int(len(low_f)),
            max_F_in_low_group_Sv=float(low_f['f_hs1'].max()),
            n_gt_lambeck_17p5_15=int(len(high_f)),
            min_F_in_high_group_Sv=float(high_f['f_hs1'].min()),
            n_in_intermediate_0p072_to_0p135_Sv=int(((df_bc['f_hs1'] > 0.072) & (df_bc['f_hs1'] < 0.135)).sum()),
            low_group_dAMOC_pct_range=[float(low_f['d_amoc_pct'].min()), float(low_f['d_amoc_pct'].max())],
            low_group_dSAT_C_range=[float(low_f['d_sat'].min()), float(low_f['d_sat'].max())],
            n_greenland_overshoot_le_lambeck=int((low_f['d_sat'] < -4.5).sum()),
        ),
    )

    # 16. Greenland cooling overshoot & feasibility audit (Review Round 2 Points 1 & 2)
    def _grn_feasibility_grid(sub_f):
        x_f, y_f = sub_f['d_amoc'].values, sub_f['d_sat'].values
        _, _, b_f = ols_r2(x_f[:, None], y_f)
        n_f = len(x_f)
        s_f = float(np.sqrt(np.sum((y_f - (b_f[0] + b_f[1] * x_f)) ** 2) / (n_f - 2)))
        xm_f = float(x_f.mean()); sxx_f = float(np.sum((x_f - xm_f) ** 2))
        tc_f = float(stats.t.ppf(0.975, n_f - 2))
        da_45 = float((-4.5 - b_f[0]) / b_f[1])
        grid = {}
        for drop in (0.35, 0.50, 0.65):
            dkey = f'drop_{int(round(drop * 100))}pct'
            pts_g = {}
            for psi in (15.0, 20.0, 24.0, 26.0):
                da = -drop * psi
                pred = float(b_f[0] + b_f[1] * da)
                se_m = s_f * np.sqrt(1.0 / n_f + (da - xm_f) ** 2 / sxx_f)
                se_p = s_f * np.sqrt(1.0 + 1.0 / n_f + (da - xm_f) ** 2 / sxx_f)
                pts_g[f'psi_{int(psi)}Sv'] = dict(
                    dAMOC_Sv=float(da), pred_dT_C=pred,
                    mean_CI95_C=[float(pred - tc_f * se_m), float(pred + tc_f * se_m)],
                    pred_PI95_C=[float(pred - tc_f * se_p), float(pred + tc_f * se_p)],
                    within_accepted_band=bool(-4.5 <= pred <= 0.5),
                )
            grid[dkey] = dict(max_psi_lgm_for_minus4p5C_Sv=float(-da_45 / drop), by_psi_lgm=pts_g)
        return dict(dAMOC_at_minus4p5C_Sv=da_45, grid=grid)

    overshoot_sims = {}
    for s_ov in df_bc.loc[df_bc['d_sat'] < -4.5, 'sim']:
        r_ov = df_bc.set_index('sim').loc[s_ov]
        overshoot_sims[s_ov] = dict(
            f_hs1_Sv=float(r_ov['f_hs1']),
            ratio_vs_lambeck_17p5_15=float(r_ov['f_hs1'] / lam_175_15),
            ratio_vs_routed_range=[float(r_ov['f_hs1'] / routed_max), float(r_ov['f_hs1'] / routed_min)],
            v19_15_sle_m=float(r_ov['v1915']),
            psi_lgm_Sv=float(r_ov['psi_lgm']),
            dAMOC_Sv=float(r_ov['d_amoc']),
            dAMOC_pct=float(r_ov['d_amoc_pct']),
            dSAT_C=float(r_ov['d_sat']),
        )
    non_mw_pass = df_bc[df_bc['pass_amoc'] & df_bc['pass_grn'] & df_bc['pass_on']]['sim'].tolist()
    harm_n9 = df_bc[(df_bc['ghg'] == 'AICC2012') & (df_bc['ice'] == 'ICE-6G_C')]
    _, _, bt_gcm_pct = ols_r2(gcms_df[['d_amoc_pct']].values, gcms_df['d_sat'].values)
    h3_sub = df_bc[df_bc['model'] == 'HadCM3B']
    r2_h3, _, b_h3 = ols_r2(h3_sub[['d_amoc']].values, h3_sub['d_sat'].values)
    da45_h3 = float((-4.5 - b_h3[0]) / b_h3[1])
    hadcm3b_grn = dict(
        n=int(len(h3_sub)), intercept_C=float(b_h3[0]), slope_C_per_Sv=float(b_h3[1]), R2=r2_h3,
        dAMOC_at_minus4p5C_Sv=da45_h3, max_psi_lgm_at_35pct_Sv=float(-da45_h3 / 0.35),
        pred_35pct_of_24p4Sv_C=float(b_h3[0] + b_h3[1] * (-0.35 * 24.43056)),
        pred_35pct_of_26Sv_C=float(b_h3[0] + b_h3[1] * (-0.35 * 26.0)),
    )
    def _grn_estimators_26Sv(sub_e):
        xe, ye = sub_e['d_amoc'].values, sub_e['d_sat'].values
        _, _, bo = ols_r2(xe[:, None], ye)
        we = 1.0 / sub_e.groupby('model')['sim'].transform('count').values
        b1w, b0w = np.polyfit(xe, ye, 1, w=np.sqrt(we))
        lm_e = fit_lmm_reml(sub_e, 'd_amoc', 'd_sat')
        ts_e = stats.theilslopes(ye, xe)
        out_e = {}
        for k_e, b0e, b1e in [
            ('ols', float(bo[0]), float(bo[1])),
            ('equal_model_wls', float(b0w), float(b1w)),
            ('reml_lmm', float(lm_e['beta0']), float(lm_e['slope'])),
            ('theil_sen', float(ts_e.intercept), float(ts_e.slope)),
        ]:
            t26 = float(b0e + b1e * (-0.35 * 26.0))
            out_e[k_e] = dict(
                intercept_C=b0e, slope_C_per_Sv=b1e,
                pred_35pct_of_26Sv_C=t26,
                max_psi_lgm_at_35pct_Sv=float(-((-4.5 - b0e) / b1e) / 0.35),
                within_accepted_band_at_26Sv=bool(-4.5 <= t26 <= 0.5),
            )
        return out_e

    greenland_feasibility = dict(
        sims_passing_amoc_grn_onset_failing_only_mw=non_mw_pass,
        sims_with_greenland_overshoot=overshoot_sims,
        coupled_gcms_n10=_grn_feasibility_grid(gcms_df),
        all_n16_drop_LOVECLIM=_grn_feasibility_grid(df[df['sim'] != 'LOVECLIM']),
        harmonized_AICC2012_ICE6GC_n9=_grn_feasibility_grid(harm_n9),
        hadcm3b_single_model_n3=hadcm3b_grn,
        estimator_robustness_35pct_26Sv=dict(
            coupled_gcms_n10=_grn_estimators_26Sv(gcms_df),
            all_n16_drop_LOVECLIM=_grn_estimators_26Sv(df[df['sim'] != 'LOVECLIM']),
        ),
        coupled_gcms_n10_fractional_pct=dict(
            intercept_C=float(bt_gcm_pct[0]), slope_C_per_pct=float(bt_gcm_pct[1]),
            pred_dT_at_35_50_65_C=[float(bt_gcm_pct[0] + bt_gcm_pct[1] * t) for t in (-35.0, -50.0, -65.0)],
        ),
    )

    return dict(
        df=df, fac_df=fac_df, thr_df=thr_df, sens_df=sens_df, var_df=var_df, wm_df=wm_df,
        lam_windows=lam_windows, lam_ff_mc=lam_ff_mc, spratt_windows=spratt_windows,
        ice_rates=ice_rates, cf_main=cf_main, cf_early=cf_early,
        nonlinear_freq=nonlinear_freq, joint_budget_prob=joint_budget_prob,
        collinearity=collinearity, onset_sens=onset_sens, rebounds=rebounds,
        loro_m12=loro_m12, m12_diag=m12_diag,
        shapley_boot=shapley_boot, perm_tests=perm_tests, lmm_checks=lmm_checks,
        routed_range=[routed_min, routed_max], proxies=proxies, uvic_active=uvic_active,
        grn_repr=grn_repr, dig_mc=dig_mc, freq_stability=freq_stability,
        thermal_coupling=thermal_coupling, harmonized_bc=harmonized_bc,
        df_penalized_attr=df_penalized_attr, sustained_vs_peak=sustained_vs_peak,
        cluster_nonparam=cluster_nonparam, abs_sv_freq=abs_sv_freq,
        confounding_audit=confounding_audit, greenland_feasibility=greenland_feasibility,
    )


def write_derived(res):
    sc_path = os.path.join(DATA_DIR, 'pmip4_hs1_scorecard.csv')
    df = res['df'].set_index('sim')
    if os.path.isfile(sc_path):
        sc = pd.read_csv(sc_path)
        sc['v_16_15_sle'] = [df.loc[s, 'v1615'] for s in sc['sim']]
        sc['v_17_15_sle'] = [df.loc[s, 'v1715'] for s in sc['sim']]
        sc['pass_all_v1716_15'] = [bool(df.loc[s, 'pass_v1716_15']) for s in sc['sim']]
        sc.to_csv(sc_path, index=False)

    res['fac_df'].to_csv(os.path.join(DATA_DIR, 'factorial_within_model.csv'), index=False)
    res['sens_df'].to_csv(os.path.join(DATA_DIR, 'sensitivity_matrix.csv'), index=False)
    res['thr_df'].to_csv(os.path.join(DATA_DIR, 'threshold_sensitivity.csv'), index=False)
    res['var_df'].to_csv(os.path.join(DATA_DIR, 'variance_attribution_sensitivity.csv'), index=False)
    res['wm_df'].to_csv(os.path.join(DATA_DIR, 'window_matched_budget.csv'), index=False)

    sm_path = os.path.join(DATA_DIR, 'summary_metrics.json')
    if os.path.isfile(sm_path):
        with open(sm_path) as f:
            sm = json.load(f)
    else:
        sm = {}
    sm['n_sims'] = int(len(res['df']))
    sm['n_models'] = int(res['df']['model'].nunique())
    sm['n_pass_all_loose'] = int(res['df']['pass_loose'].sum())
    if 'balanced_multi_run_n12' in sm:
        sm.pop('balanced_multi_run_n12')
    vd_i = res['var_df'].set_index('case')
    sm['multi_run_n12'] = {
        k_m: dict(
            R2_F=float(vd_i.loc[c_m, 'R2_F']),
            slope=float(vd_i.loc[c_m, 'slope']),
            R2_M=float(vd_i.loc[c_m, 'R2_M']),
            R2_FM=float(vd_i.loc[c_m, 'R2_FM']),
            adjR2_FM=float(vd_i.loc[c_m, 'adjR2_FM']),
            ShF=float(vd_i.loc[c_m, 'Shapley_F']),
            ShM=float(vd_i.loc[c_m, 'Shapley_M']),
            F_fw_given_M=float(vd_i.loc[c_m, 'F_fw']),
            p_fw=float(vd_i.loc[c_m, 'p_fw']),
            F_M_given_fw=float(vd_i.loc[c_m, 'F_M']),
            p_M=float(vd_i.loc[c_m, 'p_M']),
        )
        for k_m, c_m in [
            ('d_amoc', 'Multi-run n=12 (F_HS1 -> dAMOC_Sv)'),
            ('d_amoc_pct', 'Multi-run n=12 (F_HS1 -> dAMOC_pct)'),
            ('d_sat', 'Multi-run n=12 (F_HS1 -> dSAT_Grn)'),
        ]
    }
    fc_a = res['confounding_audit']['forcing_classes']
    sm['within_forcing_spread'] = {
        'Routed ICE-6G_C': fc_a['Routed_ICE6GC'],
        'Routed GLAC-1D': fc_a['Routed_GLAC1D'],
        'Uniform ICE-6G_C': fc_a['Uniform_ICE6GC'],
        'TraCE-like (confounded: F_HS1 0.14-0.21 Sv)': fc_a['TraCE_like'],
    }
    if 'proxies' in sm and 'Lambeck2014_ESL' in sm['proxies']:
        sm['proxies']['Lambeck2014_ESL']['dESL_17p5_15_m'] = float(res['lam_windows']['17p5_15']['dESL_m'])
        sm['proxies']['Lambeck2014_ESL']['dESL_17_15_m'] = float(res['lam_windows']['17_15']['dESL_m'])
    else:
        pr_w = res['proxies']
        sm['proxies'] = dict(
            Kindler2014_NGRIP=dict(
                LGM_20_19p5_C=pr_w['kindler_lgm'], HS1_17p5_15_C=pr_w['kindler_hs1'],
                dT_17p5_15_vs_20_19p5=pr_w['kindler_dT'], dT_16p5_14p8_vs_20_19p5=pr_w['kindler_peak_dT'],
                dT_min_vs_20_19p5=pr_w['kindler_min_dT'], dT_BA_minus_HS1=pr_w['kindler_ba_jump'],
            ),
            Buizert2018_NGRIP=dict(dT_17p5_15_vs_20_19p5=pr_w['buizert_ngrip_dT']),
            Buizert2018_4core=dict(dT_17p5_15_vs_20_19p5=pr_w['buizert_4core_dT'], dT_BA_minus_HS1=pr_w['buizert_4core_ba_jump']),
            Ng2018_PaTh=dict(
                Hol=pr_w['ng_hol'], LGM_21_19p5=pr_w['ng_lgm'], HS1_17p5_15=pr_w['ng_hs1'],
                Peak_16p5_15=pr_w['ng_peak'], linear_drop_HS1_pct=pr_w['ng_linear_drop_pct'],
                res_drop_HS1_pct=float(100.0 * (1.0 - (0.093 / pr_w['ng_hs1'] - 1.0) / (0.093 / pr_w['ng_lgm'] - 1.0))),
            ),
            McManus2004_PaTh=dict(
                LGM_21_18p5=pr_w['mc_lgm'], HS1_17p5_15=pr_w['mc_hs1'], Peak_16p5_15=pr_w['mc_peak'],
                linear_drop_HS1_pct=pr_w['mc_linear_drop_pct'],
                res_drop_HS1_pct=float(100.0 * (1.0 - (0.093 / pr_w['mc_hs1'] - 1.0) / (0.093 / pr_w['mc_lgm'] - 1.0))),
            ),
            Jena2026_GeoB16206_BP=dict(
                Hol_0_10_kyr=pr_w['jena_hol'], LGM_22p5_18p5_kyr=pr_w['jena_lgm'],
                Early_HS1_17p8_16p5_kyr=pr_w['jena_early'], Reintens1_16p5_15p8_kyr=pr_w['jena_reint1'],
                Pulse2_15p6_15p2_kyr=pr_w['jena_pulse2'], BA_14p8_13p5_kyr=pr_w['jena_ba'],
            ),
            Lambeck2014_ESL=dict(
                dESL_19_15_m=float(res['lam_windows']['19_15']['dESL_m']),
                dESL_19_17_m=float(res['lam_windows']['19_17']['dESL_m']),
                dESL_17_16_m=float(res['lam_windows']['17_16']['dESL_m']),
                dESL_16_15_m=float(res['lam_windows']['16_15']['dESL_m']),
                dESL_17p5_15_m=float(res['lam_windows']['17p5_15']['dESL_m']),
                dESL_17_15_m=float(res['lam_windows']['17_15']['dESL_m']),
            ),
        )
    if 'age_mc' not in sm:
        sm['age_mc'] = res['proxies']['age_mc_check']
    if 'counterfactuals' not in sm:
        sm['counterfactuals'] = {
            f'drop_{int(abs(k))}pct': dict(
                F_req_Sv=v['F_req_Sv'], implied_dSAT_C=v['implied_dSAT_C'],
                S_req_at_0p04Sv=float(abs(k) / 0.04), S_req_at_0p07Sv=float(abs(k) / 0.07),
            )
            for k, v in res['cf_main'].items()
        }
    if 'variance_decomposition' not in sm:
        sm['variance_decomposition'] = {
            k_v: dict(
                R2_f_hs1=float(vd_i.loc[c_v, 'R2_F']),
                R2_model_id=float(vd_i.loc[c_v, 'R2_M']),
                R2_f_hs1_plus_model=float(vd_i.loc[c_v, 'R2_FM']),
                shapley_f_vs_model=[float(vd_i.loc[c_v, 'Shapley_F']), float(vd_i.loc[c_v, 'Shapley_M']), float(vd_i.loc[c_v, 'Resid'])],
            )
            for k_v, c_v in [
                ('d_amoc', 'All n=17 (F_HS1 -> dAMOC_Sv)'),
                ('d_amoc_pct', 'All n=17 (F_HS1 -> dAMOC_pct)'),
                ('d_sat', 'All n=17 (F_HS1 -> dSAT_Grn)'),
            ]
        }
    sm['n_pass_all_v1716_15'] = int(res['df']['pass_v1716_15'].sum())
    sm['lambeck2014_budget_and_uncertainty'] = res['lam_windows']
    sm['lambeck2014_farfield_joint_mc'] = res['lam_ff_mc']
    sm['spratt2016_sl_crosscheck'] = res['spratt_windows']
    sm['ice_sheet_global_rates_extended'] = res['ice_rates']
    sm['ice_vol_implied_rates'] = {
        k_i: {
            '19_17_m_Sv': [res['ice_rates'][k_i]['19_17']['dESL_m'], res['ice_rates'][k_i]['19_17']['rate_Sv']],
            '17_15_m_Sv': [res['ice_rates'][k_i]['17_15']['dESL_m'], res['ice_rates'][k_i]['17_15']['rate_Sv']],
            '17p5_15_m_Sv': [res['ice_rates'][k_i]['17p5_15']['dESL_m'], res['ice_rates'][k_i]['17p5_15']['rate_Sv']],
            '19_15_m_Sv': [res['ice_rates'][k_i]['19_15']['dESL_m'], res['ice_rates'][k_i]['19_15']['rate_Sv']],
        }
        for k_i in ('ICE-6G_C', 'ICE-6G_C_ice_x0p917', 'GLAC-1D')
    }
    sm['routed_total_F_HS1_range_Sv'] = res['routed_range']
    sm['counterfactuals_abs_Sv_crosscheck'] = res['abs_sv_freq']
    sm['counterfactuals_whole_window_ratios'] = {f'drop_{int(abs(k))}pct': v for k, v in res['cf_main'].items()}
    sm['early_hs1_17p5_16_counterfactuals'] = {f'drop_{int(abs(k))}pct': v for k, v in res['cf_early'].items()}
    sm['nonlinear_F_req_checks'] = res['nonlinear_freq']
    sm['F_req_loro_lomo_wls_stability'] = res['freq_stability']
    sm['joint_budget_exceedance_17p5_15'] = res['joint_budget_prob']
    sm['window_matched_budget'] = res['wm_df'].to_dict(orient='records')
    sm['design_collinearity_vif'] = res['collinearity']
    sm['onset_definition_sensitivity'] = res['onset_sens']
    sm['centennial_rebounds'] = res['rebounds']
    sm['trace21k2_greenland_representation'] = res['grn_repr']
    sm['digitization_noise_mc'] = res['dig_mc']
    sm['greenland_thermal_coupling_law'] = res['thermal_coupling']
    sm['harmonized_boundary_condition_audit'] = res['harmonized_bc']
    sm['df_penalized_attribution'] = res['df_penalized_attr']
    sm['sustained_vs_peak_forcing_predictors'] = res['sustained_vs_peak']
    sm['cluster_bootstrap_and_nonparametric'] = res['cluster_nonparam']
    sm['path_scavenging_sensitivity'] = res['proxies']['path_scavenging_sensitivity']
    sm['early_pre17ka_overturning'] = res['proxies']['early_pre17ka_overturning']
    sm['forcing_class_confounding_audit'] = res['confounding_audit']
    sm['greenland_overshoot_and_feasibility_audit'] = res['greenland_feasibility']
    sm['threshold_sensitivity'] = res['thr_df'].to_dict(orient='records')
    sm['multi_run_n12_sensitivity'] = dict(
        drop_HadCM3_TraCE_d_amoc_pct=res['loro_m12']['HadCM3_TraCE'],
        drop_HadCM3_TraCE_d_amoc=res['var_df'].loc[res['var_df']['case'] == 'Multi-run n=11 drop HadCM3_TraCE (dAMOC_Sv)'].iloc[0].to_dict(),
        drop_HadCM3_TraCE_d_sat=res['var_df'].loc[res['var_df']['case'] == 'Multi-run n=11 drop HadCM3_TraCE (dSAT_Grn)'].iloc[0].to_dict(),
        drop_HadCM3B_d_amoc_pct=res['var_df'].loc[res['var_df']['case'] == 'Multi-run n=9 drop HadCM3B (dAMOC_pct)'].iloc[0].to_dict(),
        uniform_plus_routed_n9_d_amoc_pct=res['var_df'].loc[res['var_df']['case'] == 'Uniform+Routed n=9 (F_HS1 -> dAMOC_pct)'].iloc[0].to_dict(),
        leverage_and_cooks_d=res['m12_diag'],
        shapley_diff_bootstrap_ci95=res['shapley_boot'],
        exact_within_model_permutation=res['perm_tests'],
        reml_mixed_effects_lmm=res['lmm_checks'],
    )
    def _sanitize_json(obj):
        if isinstance(obj, dict):
            return {k: _sanitize_json(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_sanitize_json(v) for v in obj]
        if isinstance(obj, (float, np.floating)) and not np.isfinite(obj):
            return None
        return obj

    with open(sm_path, 'w') as f:
        json.dump(_sanitize_json(sm), f, indent=2, allow_nan=False)
        f.write('\n')
    print('Wrote updated CSVs and strict-JSON summary_metrics.json.')


def generate_figures(res):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    df = res['df']
    lam_w = res['lam_windows']
    var_df = res['var_df'].set_index('case')

    cls_style = {
        'uniform':    dict(color='#d677a3', marker='s', s=75, label='Uniform (n=4)'),
        'routed':     dict(color='#2c7bb6', marker='o', s=75, label='Routed ICE-6G_C/GLAC-1D (n=5)'),
        'trace_like': dict(color='#008b8b', marker='^', s=85, label='TraCE-like (n=4)'),
        'bespoke':    dict(color='#d95f02', marker='D', s=70, label='Bespoke (n=4)'),
    }

    # --- Figure 1: 17 PMIP4 LDv1 time series vs. open proxy & sea-level records ---
    fwf = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_fwf_50yr.csv'))
    amoc = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_amoc_50yr.csv'))
    sat = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_grn_sat_50yr.csv'))
    lam = pd.read_csv(os.path.join(DATA_DIR, 'proxy_lambeck2014_esl.csv'))
    ng = pd.read_csv(os.path.join(DATA_DIR, 'proxy_ng2018_composite.csv'))
    mc = pd.read_csv(os.path.join(DATA_DIR, 'proxy_mcmanus2004_ggc5.csv'))
    kin = pd.read_csv(os.path.join(DATA_DIR, 'proxy_kindler2014_ngrip.csv'))
    bz = pd.read_csv(os.path.join(DATA_DIR, 'proxy_buizert2018_cores.csv'))
    age = fwf['age_ka'].values

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.4, 11.2), dpi=220, sharex=True)
    cls_col1 = {'uniform': '#c76fa0', 'routed': '#2c6fb8', 'trace_like': '#008080', 'bespoke': '#c95b1e'}
    for ax in (ax1, ax2, ax3):
        ax.axvspan(18.5, 14.7, color='#e5e7eb', alpha=0.55, zorder=0)
        ax.grid(True, alpha=0.28)
        ax.set_xlim(21.0, 15.0)

    # Panel (a): Freshwater forcing vs. Lambeck 1-kyr global ESL rate
    for _, r in df.iterrows():
        if r['cls'] == 'uniform':
            continue
        f_v = fwf[r['sim']].values
        lw = 1.5 if r['cls'] == 'trace_like' else 1.15
        al = 0.92 if r['cls'] == 'trace_like' else 0.72
        ax1.plot(age, f_v, color=cls_col1[r['cls']], lw=lw, alpha=al, zorder=3)
    for a1, a2 in [(21, 20), (20, 19), (19, 18), (18, 17), (17, 16), (16, 15)]:
        dm_l = float(np.interp(a2, lam['age_ka'], lam['sea_level_m']) - np.interp(a1, lam['age_ka'], lam['sea_level_m']))
        rate_l = dm_l * 3.62e14 / (1.0 * SEC_PER_KYR * 1e6)
        ax1.plot([a1, a2], [rate_l, rate_l], color='black', ls='--', lw=2.3, zorder=5,
                 label='Lambeck (2014) global ESL (1-kyr)' if a1 == 21 else None)
    for idx_e, te in enumerate([17.84, 16.44, 16.07, 15.27]):
        ax1.axvline(te, color='#6a51a3', ls=':', lw=1.1, zorder=2,
                    label='Endres (2026) Glas freshening' if idx_e == 0 else None)
    ax1.text(17.84, 0.238, '17.84\n(Glas)', ha='center', va='center', fontsize=7.6, color='#54278f',
             bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='#b2abd2', alpha=0.92), zorder=6)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    h1 = [
        Patch(color=cls_col1['routed'], label='Total routed (n=5)'),
        Patch(color=cls_col1['trace_like'], label='TraCE-like (n=4)'),
        Patch(color=cls_col1['bespoke'], label='Bespoke (n=4)'),
        Line2D([0], [0], color='black', ls='--', lw=2.2, label='Lambeck (2014) global ESL (1-kyr)'),
        Line2D([0], [0], color='#6a51a3', ls=':', lw=1.2, label='Endres (2026) Glas freshening'),
    ]
    ax1.legend(handles=h1, loc='upper left', ncol=2, fontsize=8.0, framealpha=0.94)
    ax1.set_ylim(-0.04, 0.295)
    ax1.set_ylabel('Freshwater flux (Sv)', fontsize=10)
    ax1.set_title('(a) Imposed / total routed freshwater forcing vs. Lambeck (2014) global ESL rate', fontsize=10.8)

    # Panel (b): AMOC vs. western Atlantic Pa/Th & Jena (2026) re-intensification windows
    for _, r in df.iterrows():
        a_v = amoc[r['sim']].values
        lw = 1.55 if r['cls'] == 'trace_like' else 1.1
        al = 0.92 if r['cls'] == 'trace_like' else 0.68
        ax2.plot(age, a_v, color=cls_col1[r['cls']], lw=lw, alpha=al, zorder=2)
    ax2.axvspan(16.5, 15.8, color='#a1d99b', alpha=0.32, zorder=1)
    ax2.axvspan(15.6, 15.1, color='#a1d99b', alpha=0.32, zorder=1)
    ax2.set_ylim(0, 30.5)
    ax2.set_ylabel('Max NH AMOC (Sv)', fontsize=10)
    ax2r = ax2.twinx()
    ng_m = (ng['age_ka'] >= 15.0) & (ng['age_ka'] <= 21.0)
    ng_y = ng.loc[ng_m, 'comp9'].fillna(ng.loc[ng_m, 'path'])
    ax2r.plot(ng.loc[ng_m, 'age_ka'], ng_y, color='black', lw=2.1, zorder=5)
    mc_m = (mc['age_ka'] >= 15.0) & (mc['age_ka'] <= 21.0)
    ax2r.errorbar(mc.loc[mc_m, 'age_ka'], mc.loc[mc_m, 'pa/th232'], yerr=mc.loc[mc_m, 'pa/th232.err'],
                  fmt='s', color='#444444', ms=4.0, elinewidth=0.9, zorder=4)
    ax2r.set_ylim(0.102, 0.052)
    ax2r.set_ylabel('²³¹Pa/²³⁰Th (inverted)', fontsize=10)
    h2 = [
        Patch(color=cls_col1['uniform'], label='Uniform (n=4)'),
        Patch(color=cls_col1['routed'], label='Routed (n=5)'),
        Patch(color=cls_col1['trace_like'], label='TraCE-like (n=4)'),
        Patch(color=cls_col1['bespoke'], label='Bespoke (n=4)'),
        Line2D([0], [0], color='black', lw=2.1, label='Ng (2018) Pa/Th comp.'),
        Line2D([0], [0], marker='s', color='#444444', ls='none', ms=4.5, label='McManus (2004) GGC5'),
        Patch(color='#a1d99b', alpha=0.45, label='Jena (2026) B–P re-intens.'),
    ]
    ax2.legend(handles=h2, loc='lower left', bbox_to_anchor=(0.01, 0.14), ncol=3, fontsize=7.8, framealpha=0.94)
    ax2.set_title('(b) Simulated NH AMOC vs. western Atlantic ²³¹Pa/²³⁰Th & Jena (2026) GeoB16206-1 windows', fontsize=10.8)

    # Panel (c): Greenland SAT anomaly vs. Kindler (2014) & Buizert (2018)
    for _, r in df.iterrows():
        t_v = sat[r['sim']].values
        ref_t = float(np.nanmean(t_v[(age >= 19.5) & (age <= 20.0)]))
        lw = 1.55 if r['cls'] == 'trace_like' else 1.1
        al = 0.92 if r['cls'] == 'trace_like' else 0.65
        ax3.plot(age, t_v - ref_t, color=cls_col1[r['cls']], lw=lw, alpha=al, zorder=2)
    kin_m = (kin['age_ka'] >= 15.0) & (kin['age_ka'] <= 21.0)
    kin_ref = float(kin[(kin['age_ka'] >= 19.5) & (kin['age_ka'] <= 20.0)]['temp'].mean())
    kin_dt = kin.loc[kin_m, 'temp'].values - kin_ref
    ax3.fill_between(kin.loc[kin_m, 'age_ka'].values, kin_dt - 3.0, kin_dt + 3.0,
                     color='#bdbdbd', alpha=0.42, zorder=1, label='Kindler (2014) NGRIP ±3 °C')
    ax3.plot(kin.loc[kin_m, 'age_ka'].values, kin_dt, color='black', lw=1.9, zorder=5,
             label='Kindler (2014) NGRIP δ¹⁵N')
    bz_m = (bz['age_ka'] >= 15.0) & (bz['age_ka'] <= 21.0)
    bz_ref = float(bz[(bz['age_ka'] >= 19.5) & (bz['age_ka'] <= 20.0)]['mean4'].mean())
    ax3.plot(bz.loc[bz_m, 'age_ka'].values, bz.loc[bz_m, 'mean4'].values - bz_ref,
             color='#d98a1e', ls='--', lw=1.9, zorder=4, label='Buizert (2018) 4-core mean')
    ax3.axvline(17.03, color='#6a51a3', ls=':', lw=1.2, zorder=2)
    ax3.text(17.03, 6.8, '17.03\n(Glas T)', ha='center', va='center', fontsize=7.6, color='#54278f',
             bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='#b2abd2', alpha=0.92), zorder=6)
    ax3.set_ylim(-10.5, 8.6)
    ax3.set_ylabel('Greenland SAT anom. (°C)', fontsize=10)
    ax3.set_xlabel('Age (ka BP)', fontsize=10)
    ax3.set_title('(c) Simulated Greenland SAT anomaly (65–82°N, 30–55°W) vs. Kindler (2014) & Buizert (2018)', fontsize=10.8)
    ax3.legend(loc='lower left', ncol=2, fontsize=8.0, framealpha=0.94)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig1_timeseries_vs_proxies.png'), dpi=220)
    plt.close(fig)

    # --- Figure 2 ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(17.2, 5.5), dpi=220,
                                        gridspec_kw={'width_ratios': [1.12, 1.05, 1.05]})

    x = df['f_hs1'].values
    y = df['d_amoc_pct'].values
    _, _, bp = ols_r2(x[:, None], y)
    r2_xy = float(np.corrcoef(x, y)[0, 1] ** 2)
    xg = np.linspace(0.0, 0.235, 200)
    yg = bp[0] + bp[1] * xg
    n = len(x)
    s2 = float(np.sum((y - (bp[0] + bp[1] * x)) ** 2) / (n - 2))
    tc = float(stats.t.ppf(0.975, n - 2))
    xm = float(x.mean()); Sxx = float(np.sum((x - xm) ** 2))
    se_mean = np.sqrt(s2 * (1.0 / n + (xg - xm) ** 2 / Sxx))
    se_pred = np.sqrt(s2 * (1.0 + 1.0 / n + (xg - xm) ** 2 / Sxx))

    ax1.axhspan(-76, -64, color='#a6bddb', alpha=0.35, zorder=0, label='Pa/Th drop (linear/res-time: −64% to −76%)')
    ax1.axhline(-35, color='#2b8cbe', ls='--', lw=1.2, zorder=1, label='Conservative AMOC floor (−35%)')
    rmin, rmax = res['routed_range']
    ax1.axvspan(rmin, rmax, color='#74c476', alpha=0.28, zorder=0, label=f'Total routed ICE-6G_C/GLAC-1D ({rmin:.2f}–{rmax:.2f} Sv)')
    l175 = lam_w['17p5_15']['rate_Sv']
    l175_lo, l175_hi = lam_w['17p5_15']['rate_95_quad_Sv']
    l17 = lam_w['17_15']['rate_Sv']
    ax1.axvspan(l175_lo, l175_hi, color='#fdae61', alpha=0.22, zorder=0)
    ax1.axvline(l175, color='#e66101', ls='-', lw=1.6, zorder=1,
                label=f'Lambeck 17.5–15 ka global ({l175:.3f} ± {lam_w["17p5_15"]["rate_err95_quad_Sv"]:.3f} Sv)')
    ax1.axvline(l17, color='#b35806', ls='-.', lw=1.3, zorder=1,
                label=f'Lambeck 17–15 ka global ({l17:.3f} Sv)')

    ax1.fill_between(xg, yg - tc * se_pred, yg + tc * se_pred, color='#cccccc', alpha=0.28, zorder=1)
    ax1.fill_between(xg, yg - tc * se_mean, yg + tc * se_mean, color='#999999', alpha=0.38, zorder=2)
    ax1.plot(xg, yg, color='black', lw=1.8, zorder=3, label=f'OLS (R²={r2_xy:.2f}, {bp[1]:.0f} %/Sv; mean CI & PI)')

    h_pts = df.set_index('sim').loc[['HadCM3_uniform', 'HadCM3_routed', 'HadCM3_TraCE']]
    for i in range(2):
        ax1.annotate('', xy=(h_pts.iloc[i + 1]['f_hs1'], h_pts.iloc[i + 1]['d_amoc_pct']),
                     xytext=(h_pts.iloc[i]['f_hs1'], h_pts.iloc[i]['d_amoc_pct']),
                     arrowprops=dict(arrowstyle='->', color='#6a3d9a', lw=1.6, ls='--', shrinkA=6, shrinkB=6), zorder=4)

    for cls, st in cls_style.items():
        sub = df[df['cls'] == cls]
        ax1.scatter(sub['f_hs1'], sub['d_amoc_pct'], c=st['color'], marker=st['marker'], s=st['s'],
                    edgecolors='black', linewidths=0.7, zorder=5)

    lbl_offsets_a = {
        'MPI_routed_glac': (6, -2), 'FAMOUS': (7, 4), 'MIROC': (-34, -12),
        'iLOVE_routed_glac': (-44, -15), 'UVic_longhosing': (-32, 9),
        'HadCM3_TraCE': (-52, -13), 'TraCE-21ka': (6, -11), 'LOVECLIM': (6, -12), 'iTraCE': (-10, 9),
    }
    for _, r in df.iterrows():
        if r['sim'] in lbl_offsets_a:
            dx, dy = lbl_offsets_a[r['sim']]
            ax1.annotate(r['sim'], (r['f_hs1'], r['d_amoc_pct']), xytext=(dx, dy),
                         textcoords='offset points', fontsize=8.2, zorder=6)

    ax1.set_xlim(-0.012, 0.238)
    ax1.set_ylim(-85, 22)
    ax1.set_xlabel('Effective imposed meltwater F_HS1 (17.5–15.0 ka, Sv)', fontsize=9.6)
    ax1.set_ylabel('HS1 AMOC change ΔAMOC / Ψ_LGM (%)', fontsize=9.6)
    ax1.set_title('(a) AMOC (%) vs. freshwater (matched 17.5–15 ka)', fontsize=10.2)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc='lower left', fontsize=7.0, framealpha=0.92)

    x2 = df['d_amoc_pct'].values
    y2 = df['d_sat'].values
    _, _, bt = ols_r2(x2[:, None], y2)
    xg2 = np.linspace(-80, 18, 200)
    yg2 = bt[0] + bt[1] * xg2
    s2t = float(np.sum((y2 - (bt[0] + bt[1] * x2)) ** 2) / (n - 2))
    x2m = float(x2.mean()); Sxx2 = float(np.sum((x2 - x2m) ** 2))
    se2 = np.sqrt(s2t * (1.0 / n + (xg2 - x2m) ** 2 / Sxx2))

    ax2.axvspan(-76, -64, color='#a6bddb', alpha=0.28, zorder=0)
    ax2.axhspan(-2.12, -0.53, color='#fed9a6', alpha=0.45, zorder=0, label='Buizert/Kindler central (−0.5 to −2.1 °C)')
    rect = Rectangle((-80, -4.5), 45, 5.0, facecolor='#ccece6', edgecolor='#66c2a4', ls='--', lw=1.1, alpha=0.42, zorder=1,
                     label='Scorecard AMOC (≤−35%) × Grn ([−4.5,+0.5])')
    ax2.add_patch(rect)
    ax2.fill_between(xg2, yg2 - tc * se2, yg2 + tc * se2, color='#bbbbbb', alpha=0.35, zorder=2)
    ax2.plot(xg2, yg2, color='black', lw=1.8, zorder=3, label=f'All n=17 OLS ({bt[1]:.3f} °C/%)')

    for cls, st in cls_style.items():
        sub = df[df['cls'] == cls]
        ax2.scatter(sub['d_amoc_pct'], sub['d_sat'], c=st['color'], marker=st['marker'], s=st['s'],
                    edgecolors='black', linewidths=0.7, zorder=5, label=st['label'])

    lbl_offsets_b = {
        'LOVECLIM': (-6, 9), 'TraCE-21ka': (6, -11), 'HadCM3_TraCE': (7, 2), 'iTraCE': (7, -9),
        'UVic_longhosing': (-10, -14), 'iLOVE_routed_glac': (-72, -10), 'MPI_routed_glac': (-82, -5),
    }
    for _, r in df.iterrows():
        if r['sim'] in lbl_offsets_b:
            dx, dy = lbl_offsets_b[r['sim']]
            txt = 'LOVECLIM\n(V₁₇₋₁₆=14.8 m)' if r['sim'] == 'LOVECLIM' else r['sim']
            ax2.annotate(txt, (r['d_amoc_pct'], r['d_sat']), xytext=(dx, dy),
                         textcoords='offset points', fontsize=7.8, zorder=6)

    ax2.set_xlim(-82, 20)
    ax2.set_ylim(-10.2, 6.2)
    ax2.set_xlabel('HS1 AMOC change ΔAMOC / Ψ_LGM (%)', fontsize=9.6)
    ax2.set_ylabel('Greenland SAT anomaly (°C)', fontsize=9.6)
    ax2.set_title('(b) Greenland ΔT vs. fractional ΔAMOC (%)', fontsize=10.2)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc='upper left', fontsize=6.9, framealpha=0.92)

    # Panel (c): Coupled-GCM thermal-coupling scaling in absolute ΔAMOC (Sv) & LOVECLIM offset
    gcms = df[df['is_gcm']]
    emics = df[~df['is_gcm']]
    xg3 = np.linspace(-20.0, 3.5, 200)
    tc_g = res['thermal_coupling']['coupled_gcms_n10']
    yg3 = tc_g['intercept_C'] + tc_g['slope_C_per_Sv'] * xg3
    ng_g = len(gcms)
    tc_t = float(stats.t.ppf(0.975, ng_g - 2))
    xm3 = float(gcms['d_amoc'].mean())
    sxx3 = float(np.sum((gcms['d_amoc'].values - xm3) ** 2))
    se3 = tc_g['resid_sd_C'] * np.sqrt(1.0 / ng_g + (xg3 - xm3) ** 2 / sxx3)

    ax3.axhspan(-4.5, 0.5, color='#ccece6', alpha=0.32, zorder=0, label='Greenland bound [−4.5, +0.5] °C')
    ax3.axvline(tc_g['dAMOC_at_minus4p5C_Sv'], color='#006d2c', ls='--', lw=1.2, zorder=1,
                label=f'GCM |ΔAMOC| ≤ {abs(tc_g["dAMOC_at_minus4p5C_Sv"]):.1f} Sv (−35% ok ≤27.9 Sv)')
    ax3.fill_between(xg3, yg3 - tc_t * se3, yg3 + tc_t * se3, color='#9ecae1', alpha=0.40, zorder=2)
    ax3.plot(xg3, yg3, color='#08519c', lw=2.0, zorder=3,
             label=f'Coupled GCMs (n=10): R²={tc_g["R2_dAMOC_Sv"]:.3f} ({tc_g["slope_C_per_Sv"]:.2f} °C/Sv)')
    ax3.scatter(gcms['d_amoc'], gcms['d_sat'], c='#2171b5', marker='o', s=68,
                edgecolors='black', linewidths=0.7, zorder=5, label='Coupled GCMs (n=10)')
    ax3.scatter(emics['d_amoc'], emics['d_sat'], c='#d95f02', marker='D', s=68,
                edgecolors='black', linewidths=0.7, zorder=5, label='EMICs (n=7)')
    p26 = res['greenland_feasibility']['coupled_gcms_n10']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']
    ax3.scatter([p26['dAMOC_Sv']], [p26['pred_dT_C']], c='#006d2c', marker='*', s=130,
                edgecolors='black', linewidths=0.6, zorder=6,
                label=f'−35% of 26 Sv: −{abs(p26["pred_dT_C"]):.2f} °C (in band)')

    lov_r = df[df['sim'] == 'LOVECLIM'].iloc[0]
    ax3.annotate('', xy=(lov_r['d_amoc'], lov_r['d_sat'] - 0.35),
                 xytext=(lov_r['d_amoc'], tc_g['pred_LOVECLIM_C'] + 0.35),
                 arrowprops=dict(arrowstyle='<->', color='#b30000', lw=1.6), zorder=4)
    ax3.text(lov_r['d_amoc'] + 0.45, -6.1, '+8.5 °C outlier\n(t=+6.63 vs GCMs)',
             fontsize=7.6, color='#b30000', fontweight='bold', zorder=6)

    for sim_k, (dx, dy), lbl_k in [
        ('LOVECLIM', (5, 7), 'LOVECLIM'),
        ('TraCE-21ka', (-62, -2), 'TraCE-21ka'),
        ('HadCM3_TraCE', (7, -2), 'HadCM3_TraCE\n(0.16 Sv)'),
        ('iTraCE', (7, -22), 'iTraCE\n(0.21 Sv)'),
        ('UVic_longhosing', (7, -14), 'UVic_longhosing'),
        ('MPI_routed_glac', (-78, -4), 'MPI_routed_glac'),
    ]:
        rr = df[df['sim'] == sim_k].iloc[0]
        ax3.annotate(lbl_k, (rr['d_amoc'], rr['d_sat']), xytext=(dx, dy),
                     textcoords='offset points', fontsize=7.4, zorder=6)

    ax3.set_xlim(-20.8, 3.8)
    ax3.set_ylim(-11.2, 6.2)
    ax3.set_xlabel('Absolute HS1 AMOC change ΔAMOC (Sv)', fontsize=9.6)
    ax3.set_ylabel('Greenland SAT anomaly (°C)', fontsize=9.6)
    ax3.set_title('(c) Coupled-GCM scaling (R²=0.954) & LOVECLIM outlier', fontsize=10.2)
    ax3.grid(True, alpha=0.25)
    ax3.legend(loc='upper left', fontsize=6.9, framealpha=0.92)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig2_sensitivity_and_greenland_paradox.png'), dpi=220)
    plt.close(fig)

    # --- Figure 3 ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.2, 5.7), dpi=220,
                                        gridspec_kw={'width_ratios': [1.35, 1.0, 1.05]})

    bar_cases = [
        ('All n=17 (F_HS1 -> dAMOC_pct)',                'All n=17\nF_HS1\n(shared 55%)'),
        ('All n=17 (F_19_15 -> dAMOC_pct)',              'All n=17\nF_19–15'),
        ('All n=17 (F_HS1 -> dSAT_Grn)',                 'All n=17\nΔT_Grn'),
        ('Multi-run n=12 (F_HS1 -> dAMOC_pct)',          'Multi n=12\nF_HS1'),
        ('Multi-run n=11 drop HadCM3_TraCE (dAMOC_pct)', 'Multi n=11\n−HadCM3\n_TraCE*'),
        ('Uniform+Routed n=9 (F_HS1 -> dAMOC_pct)',      'Unif+Rout\nn=9'),
    ]
    shF = [100 * var_df.loc[k, 'Shapley_F'] for k, _ in bar_cases]
    shM = [100 * var_df.loc[k, 'Shapley_M'] for k, _ in bar_cases]
    resv = [100 * var_df.loc[k, 'Resid'] for k, _ in bar_cases]
    xpos = np.arange(len(bar_cases))
    b1 = ax1.bar(xpos, shF, color='#008080', width=0.62, label='Meltwater forcing (Shapley F)')
    b2 = ax1.bar(xpos, shM, bottom=shF, color='#c04a1b', width=0.62, label='Model identity (Shapley M)')
    b3 = ax1.bar(xpos, resv, bottom=np.array(shF) + np.array(shM), color='#cbd5e1', width=0.62, label='Residual / interaction')
    for bar in (b1[4], b2[4], b3[4]):
        bar.set_edgecolor('black'); bar.set_linewidth(1.4)
    for i in range(len(bar_cases)):
        if shF[i] >= 8:
            ax1.text(xpos[i], shF[i] / 2, f'{shF[i]:.0f}%', ha='center', va='center', color='white', fontweight='bold', fontsize=8.8)
        else:
            ax1.text(xpos[i], shF[i] + 2, f'{shF[i]:.0f}%', ha='center', va='bottom', color='#005555', fontweight='bold', fontsize=8.0)
        ax1.text(xpos[i], shF[i] + shM[i] / 2, f'{shM[i]:.0f}%', ha='center', va='center', color='white', fontweight='bold', fontsize=8.8)
    ax1.set_xticks(xpos)
    ax1.set_xticklabels([lbl for _, lbl in bar_cases], fontsize=8.0)
    ax1.set_ylim(0, 122)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel('Share of total variance (%)', fontsize=10)
    ax1.set_title('(a) Shapley–Owen R² & single-run reversal (*)', fontsize=10.5)
    ax1.grid(axis='y', alpha=0.25)
    ax1.legend(loc='upper center', ncol=2, fontsize=7.5, framealpha=0.95)

    sub_nu = df[df['cls'] != 'uniform'].sort_values('v1915', ascending=True).reset_index(drop=True)
    ypos = np.arange(len(sub_nu))
    c_map = {'routed': '#3b73b9', 'trace_like': '#008b8b', 'bespoke': '#d96b27'}
    bar_cols = [c_map[c] for c in sub_nu['cls']]

    ax2.barh(ypos, sub_nu['v1716'], color=bar_cols, height=0.62, alpha=0.92)
    ax2.axvline(lam_w['17_16']['dESL_m'], color='black', ls='-', lw=1.4, label='Lambeck central (+7.0 m)')
    ax2.axvline(lam_w['17_16']['upper95_quad_m'], color='#41ab5d', ls=':', lw=1.6,
                label=f'Lambeck 95% quad ({lam_w["17_16"]["upper95_quad_m"]:.1f} m)')
    ax2.axvline(12.0, color='#005a32', ls='--', lw=1.5, label='Baseline bound (12.0 m)')
    ax2.axvline(lam_w['17_16']['upper95_lin_m'], color='#cc4c02', ls=':', lw=1.6,
                label=f'Lambeck 95% lin-sum ({lam_w["17_16"]["upper95_lin_m"]:.1f} m)')
    ax2.axvline(15.0, color='#6a3d9a', ls='-.', lw=1.3, label='Relaxed 15.0 m (1/17: LOVECLIM)')
    for i, r in sub_nu.iterrows():
        if r['sim'] == 'LOVECLIM':
            ax2.text(r['v1716'] + 0.35, i, f'{r["v1716"]:.1f} m', va='center', fontsize=8.2, fontweight='bold', color='#005555')
    ax2.set_yticks(ypos)
    ax2.set_yticklabels(sub_nu['sim'], fontsize=8.4)
    ax2.set_xlim(0, 22.5)
    ax2.set_xlabel('Imposed / total routed meltwater V(17–16 ka) (m SLE)', fontsize=9.2)
    ax2.set_title('(b) 17–16 ka volume vs. Lambeck bounds', fontsize=10.5)
    ax2.grid(axis='x', alpha=0.25)
    ax2.legend(loc='lower right', fontsize=7.3, framealpha=0.92)

    ax3.barh(ypos - 0.16, sub_nu['v1915'], color=bar_cols, height=0.34, label='19–15 ka meltwater (m SLE)')
    ax3.barh(ypos + 0.18, sub_nu['v1917'], color=bar_cols, height=0.34, alpha=0.45, hatch='///',
             edgecolor='#333333', lw=0.4, label='19–17 ka meltwater (m SLE)')
    ax3.axvline(lam_w['19_15']['dESL_m'], color='black', ls='-', lw=1.4, label='Lambeck 19–15 (+26 m)')
    ax3.axvline(lam_w['19_15']['upper95_quad_m'], color='#238b45', ls='--', lw=1.4,
                label=f'19–15 95% quad ({lam_w["19_15"]["upper95_quad_m"]:.1f} m)')
    ax3.axvline(32.0, color='#6a3d9a', ls='-.', lw=1.3, label='Baseline 19–15 bound (32 m)')
    ax3.axvline(8.0, color='#006d2c', ls=':', lw=1.5, label='Baseline 19–17 bound (8 m)')
    ax3.set_yticks(ypos)
    ax3.set_yticklabels(['' for _ in ypos])
    ax3.set_xlim(0, 67)
    ax3.set_xlabel('Imposed / total routed meltwater (m SLE)', fontsize=9.4)
    ax3.set_title('(c) 19–15 ka & 19–17 ka vs. Lambeck bounds', fontsize=10.5)
    ax3.grid(axis='x', alpha=0.25)
    ax3.legend(loc='lower right', fontsize=7.3, framealpha=0.92)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig3_variance_and_budget.png'), dpi=220)
    plt.close(fig)

    # --- Figure 5: 3-panel Review Diagnostics (2D threshold map, 6-window budget ratios, attribution CIs) ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.4, 5.4), dpi=220,
                                        gridspec_kw={'width_ratios': [1.05, 1.15, 1.05]})

    # Panel (a): 2D meltwater-bound threshold map (V_17-16 x V_19-15, with V_19-17 <= 8 m)
    v1716_grid = np.linspace(6.0, 20.0, 281)
    v1915_grid = np.linspace(24.0, 48.0, 241)
    X2d, Y2d = np.meshgrid(v1716_grid, v1915_grid)
    Z2d = ((X2d >= 14.78204) & (Y2d >= 29.94110)).astype(float)
    ax1.contourf(X2d, Y2d, Z2d, levels=[-0.5, 0.5, 1.5], colors=['#f1f5f9', '#b2dfdb'], alpha=0.85)
    ax1.contour(X2d, Y2d, Z2d, levels=[0.5], colors=['#00695c'], linewidths=1.8)
    ax1.axhline(43.20, color='#7570b3', ls=':', lw=1.2)
    ax1.text(6.4, 43.8, 'TraCE-21ka V₁₉₋₁₅=43.2 m (needs V₁₉₋₁₇≥14.4 m)', fontsize=7.4, color='#54278f')
    ax1.text(8.2, 36.0, '0 / 17 pass', fontsize=10.5, fontweight='bold', color='#475569')
    ax1.text(15.4, 36.0, '1 / 17 pass\n(LOVECLIM)', fontsize=9.6, fontweight='bold', color='#004d40')

    pts = [
        (7.0,  26.0, '*', '#111111', 120, 'Lambeck central (7.0, 26.0)', (6, -12)),
        (11.36, 29.33, 'o', '#238b45', 65, '95% quad (11.4, 29.3)', (-55, -14)),
        (13.05, 30.31, 'D', '#d95f02', 58, '95% lin-sum (13.1, 30.3)', (-88, 6)),
        (12.0, 32.0, 's', '#2c7bb6', 65, 'Baseline (12, 32)', (-62, 10)),
        (15.0, 32.0, '^', '#6a3d9a', 80, 'Relaxed (15, 32)\n1/17 (LOVECLIM)', (6, -8)),
    ]
    for px, py, mk, col, sz, lbl, (dx, dy) in pts:
        ax1.scatter([px], [py], marker=mk, c=col, s=sz, edgecolors='black', linewidths=0.7, zorder=5)
        ax1.annotate(lbl, (px, py), xytext=(dx, dy), textcoords='offset points', fontsize=7.6, color=col, fontweight='bold', zorder=6)
    ax1.set_xlim(6.0, 20.0); ax1.set_ylim(24.0, 48.0)
    ax1.set_xlabel('V(17–16 ka) upper bound (m SLE)', fontsize=9.8)
    ax1.set_ylabel('V(19–15 ka) upper bound (m SLE)', fontsize=9.8)
    ax1.set_title('(a) 2D meltwater-bound map (V₁₉₋₁₇ ≤ 8 m)', fontsize=10.4)
    ax1.grid(True, alpha=0.25)

    # Panel (b): 6-window matched F_req / Lambeck & total routed ratios
    wm = res['wm_df']
    wx = np.arange(len(wm))
    wlabels = ['17.5–16\n(Early)', '19–15\n(Deglac)', '18–15\n(Full HS1)', '17.5–15\n(Default)', '17–15\n(Main)', '16.5–15\n(Peak)']
    ax2.axhline(1.0, color='black', ls='--', lw=1.2, zorder=1, label='1.0× budget parity')
    ax2.axvspan(2.65, 3.35, color='#fde68a', alpha=0.35, zorder=0)
    ax2.fill_between(wx, wm['F_req_50_Sv'] / wm['routed_total_max_Sv'], wm['F_req_50_Sv'] / wm['routed_total_min_Sv'],
                     color='#74c476', alpha=0.32, zorder=1, label='F_req(−50%) / total routed range')
    ax2.plot(wx, wm['ratio_65_vs_lambeck'], 'o-', color='#b30000', lw=1.9, ms=6, label='F_req(−65%) / Lambeck global')
    ax2.plot(wx, wm['ratio_50_vs_lambeck'], 's-', color='#e34a33', lw=1.9, ms=6, label='F_req(−50%) / Lambeck global')
    ax2.plot(wx, wm['ratio_35_vs_lambeck'], '^-', color='#fd8d3c', lw=1.7, ms=6, label='F_req(−35%) / Lambeck global')
    for idx_d, col_d, dy_d in [(3, 'ratio_65_vs_lambeck', 6), (3, 'ratio_50_vs_lambeck', 6), (3, 'ratio_35_vs_lambeck', 5)]:
        v = wm.loc[idx_d, col_d]
        ax2.annotate(f'{v:.2f}×', (idx_d, v), xytext=(5, dy_d), textcoords='offset points', fontsize=8.0, fontweight='bold')
    ax2.set_xticks(wx); ax2.set_xticklabels(wlabels, fontsize=8.2)
    ax2.set_ylim(0.4, 4.9)
    ax2.set_ylabel('Ratio F_req / matched-window budget', fontsize=9.8)
    ax2.set_title('(b) Window-matched F_req vs. Lambeck & routed', fontsize=10.4)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc='upper right', fontsize=7.5, framealpha=0.94)

    # Panel (c): Attribution instability (Shapley_F - Shapley_M bootstrap 95% CIs + REML LMM R2_m - R2_rand)
    sb = res['shapley_boot']
    lm = res['lmm_checks']
    vd = res['var_df'].set_index('case')
    entries = [
        ('Shapley: All n=17 (F_HS1)',       vd.loc['All n=17 (F_HS1 -> dAMOC_pct)', 'Shapley_F'] - vd.loc['All n=17 (F_HS1 -> dAMOC_pct)', 'Shapley_M'], sb['all_n17']['ci95'], '#008080'),
        ('Shapley: Multi n=12 (F_HS1)',     vd.loc['Multi-run n=12 (F_HS1 -> dAMOC_pct)', 'Shapley_F'] - vd.loc['Multi-run n=12 (F_HS1 -> dAMOC_pct)', 'Shapley_M'], sb['multi_n12']['ci95'], '#008080'),
        ('Shapley: Multi n=11 (−HadCM3_T)', vd.loc['Multi-run n=11 drop HadCM3_TraCE (dAMOC_pct)', 'Shapley_F'] - vd.loc['Multi-run n=11 drop HadCM3_TraCE (dAMOC_pct)', 'Shapley_M'], sb['multi_n11_drop_HadCM3_TraCE']['ci95'], '#c04a1b'),
        ('REML LMM: All n=17 (F_HS1)',      lm['all_n17_F_HS1']['R2_m_forcing'] - lm['all_n17_F_HS1']['R2_rand_model'], None, '#2c7bb6'),
        ('REML LMM: All n=17 (F_19–15)',    lm['all_n17_F_19_15']['R2_m_forcing'] - lm['all_n17_F_19_15']['R2_rand_model'], None, '#2c7bb6'),
        ('REML LMM: n=16 (−HadCM3_T)',      lm['all_n16_drop_HadCM3_TraCE']['R2_m_forcing'] - lm['all_n16_drop_HadCM3_TraCE']['R2_rand_model'], None, '#c04a1b'),
    ]
    yp = np.arange(len(entries))[::-1]
    ax3.axvline(0.0, color='black', ls='--', lw=1.3)
    ax3.axvspan(-0.85, 0.0, color='#fee0d2', alpha=0.25, zorder=0)
    ax3.axvspan(0.0, 0.85, color='#e0f3f8', alpha=0.25, zorder=0)
    for y_i, (lbl, val, ci, col) in zip(yp, entries):
        if ci is not None:
            ax3.plot([ci[0], ci[1]], [y_i, y_i], color=col, lw=2.2, zorder=3)
            ax3.plot([ci[0], ci[1]], [y_i, y_i], '|', color=col, ms=9, mew=2.0, zorder=3)
        ax3.scatter([val], [y_i], color=col, s=68, edgecolors='black', linewidths=0.7, zorder=4)
        ax3.text(val + (0.04 if val >= 0 else -0.04), y_i + 0.18, f'{val:+.2f}',
                 ha='left' if val >= 0 else 'right', fontsize=7.8, fontweight='bold', color=col)
    ax3.set_yticks(yp); ax3.set_yticklabels([e[0] for e in entries], fontsize=8.0)
    ax3.set_xlim(-0.85, 0.85)
    ax3.set_xlabel('Forcing share minus Model share (ΔR²)', fontsize=9.6)
    ax3.set_title('(c) Attribution instability & 95% CIs', fontsize=10.4)
    ax3.text(-0.80, -0.45, '← Model larger', fontsize=7.8, color='#993404', fontweight='bold')
    ax3.text(0.80, -0.45, 'Forcing larger →', fontsize=7.8, color='#005a5a', fontweight='bold', ha='right')
    ax3.set_ylim(-0.7, len(entries) - 0.3)
    ax3.grid(axis='x', alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig5_threshold_window_attribution.png'), dpi=220)
    plt.close(fig)
    print('Regenerated fig1, fig2, fig3, and fig5 PNGs.')


def main():
    parser = argparse.ArgumentParser(description='Reproduce and verify PC-010782 analysis.')
    parser.add_argument('--write', action='store_true', help='Regenerate derived CSVs and summary_metrics.json')
    parser.add_argument('--figures', action='store_true', help='Regenerate fig1, fig2, fig3, and fig5 PNGs')
    args = parser.parse_args()

    res = compute_all()
    if args.write:
        write_derived(res)
    if args.figures:
        generate_figures(res)

    df = res['df']
    print(f'Sims: {len(df)}, Models: {df.model.nunique()}, '
          f'Joint pass baseline (V17-16<=12m): {int(df.pass_loose.sum())}/{len(df)}, '
          f'Relaxed (V17-16<=15m): {int(df.pass_v1716_15.sum())}/{len(df)} '
          f'{list(df.loc[df.pass_v1716_15, "sim"])}')

    print('\n--- 1. Threshold Sensitivity (Meltwater & Proxy Bounds) ---')
    for _, r in res['thr_df'].iterrows():
        print(f'  {int(r.n_pass):2d}/17  {r.case:56s}  [{r.passing_sims}]')

    print('\n--- 2. Lambeck (2014) Global ESL Budget, Joint Age/Depth MC & Spratt (2016) ---')
    for key in ['19_17', '18_17', '17_16', '16_15', '17p5_16', '17p5_15', '17_15', '19_15']:
        w = res['lam_windows'][key]
        print(f'  {w["window"]:10s}: dESL={w["dESL_m"]:+5.1f} m (95% quad={w["upper95_quad_m"]:4.1f} m, '
              f'lin={w["upper95_lin_m"]:4.1f} m) | rate={w["rate_Sv"]:+.3f} +/- {w["rate_err95_quad_Sv"]:.3f} Sv')
    mc55 = res['lam_ff_mc']['bw_0p55_ka']
    mc45 = res['lam_ff_mc']['bw_0p45_ka']
    print(f'  Raw far-field joint MC (17-16 ka): bw=0.55 med={mc55["17_16"]["dESL_median_m"]:+.1f} m '
          f'95%{[round(v,1) for v in mc55["17_16"]["dESL_CI95_m"]]} P(>=14.8m)={mc55["17_16"]["prob_ge_14p78m"]:.3f} | '
          f'bw=0.45 95%{[round(v,1) for v in mc45["17_16"]["dESL_CI95_m"]]} P(>=14.8m)={mc45["17_16"]["prob_ge_14p78m"]:.3f}')
    print(f'  Raw far-field joint MC (17.5-15 ka): bw=0.55 rate={mc55["17p5_15"]["rate_median_Sv"]:+.3f} Sv '
          f'95%{[round(v,3) for v in mc55["17p5_15"]["rate_CI95_Sv"]]}')
    sp = res['spratt_windows']
    print(f'  Spratt & Lisiecki (2016) shortPC1: 17-16={sp["17_16"]["dSL_m"]:+.1f} m, '
          f'17.5-15={sp["17p5_15"]["dSL_m"]:+.1f} m ({sp["17p5_15"]["rate_Sv"]:+.3f} Sv), '
          f'17-15={sp["17_15"]["dSL_m"]:+.1f} m ({sp["17_15"]["rate_Sv"]:+.3f} Sv)')

    print('\n--- 3. Counterfactual F_req (OLS, REML LMM, Hinge & Quadratic) ---')
    for tgt, c in res['cf_main'].items():
        rlo, rhi = c['ratio_vs_routed_total_range']
        ci, pi = c['fieller_mean_CI95'], c['fieller_single_PI95']
        print(f'  Target {tgt:5.0f}%: F_req={c["F_req_Sv"]:.3f} Sv (Fieller CI [{ci[0]:.3f},{ci[1]:.3f}], '
              f'PI [{pi[0]:.3f},{pi[1]:.3f}]) | vs Lambeck 17.5-15={c["ratio_vs_Lambeck_17p5_15_global"]:.2f}x, '
              f'17-15={c["ratio_vs_Lambeck_17_15_global"]:.2f}x, total routed={rlo:.2f}-{rhi:.2f}x | '
              f'dSAT={c["implied_dSAT_C"]:+.2f} C')
    nl = res['nonlinear_freq']
    lmm17 = res['lmm_checks']['all_n17_F_HS1']
    print(f'  Functional-form F_req(-35/-50/-65%): REML LMM={[round(v,3) for v in lmm17["F_req_35_50_65"]]}, '
          f'Hinge(k={nl["hinge"]["knot_Sv"]:.3f}, R2={nl["hinge"]["R2"]:.3f})={[round(v,3) for v in nl["hinge"]["F_req_35_50_65"]]}, '
          f'Quad(R2={nl["quadratic"]["R2"]:.3f})={[round(v,3) for v in nl["quadratic"]["F_req_35_50_65"]]}')
    fs = res['freq_stability']
    print(f'  LORO/LOMO/WLS F_req(-50%): LORO {[round(v,3) for v in fs["loro_F50_range"]]}, '
          f'LOMO {[round(v,3) for v in fs["lomo_F50_range"]]}, model-WLS={[round(v,3) for v in fs["model_equal_wls_F35_50_65"]]}')
    for k_jb, d_jb in res['joint_budget_prob'].items():
        g = d_jb['global_100pct']; s7 = d_jb['na_70pct']
        print(f'  Joint prob {k_jb}: vs 100% global P_mean={g["prob_mean_gt_budget"]:.3f} P_single={g["prob_single_gt_budget"]:.3f} '
              f'ratio={g["mean_ratio_median"]:.2f}x[{g["mean_ratio_CI95"][0]:.2f},{g["mean_ratio_CI95"][1]:.2f}] | '
              f'vs 70% NA P_mean={s7["prob_mean_gt_budget"]:.3f} P_single={s7["prob_single_gt_budget"]:.3f}')

    print('\n--- 4. Multi-Method Variance Attribution & Confounding Audit ---')
    for _, r in res['var_df'].iterrows():
        print(f'  {r.case:46s}: ShF={r.Shapley_F:.3f}, ShM={r.Shapley_M:.3f}, '
              f'uniqF={r.uniq_F:.3f}, uniqM={r.uniq_M:.3f}, shared={r.shared_FM:.3f} | '
              f'F_fw={r.F_fw:5.2f} (p={r.p_fw:.4f}) F_M={r.F_M:4.2f} (p={r.p_M:.4f})')
    ht = res['m12_diag']['HadCM3_TraCE']
    print(f'  HadCM3_TraCE in n=12: leverage={ht["leverage"]:.3f}, CookD={ht["cooks_d"]:.3f}, within-F SS={100*ht["within_F_SS_share"]:.1f}%')
    for k, b in res['shapley_boot'].items():
        print(f'  Bootstrap 95% CI on (ShF-ShM) [{k:27s}]: [{b["ci95"][0]:+.3f}, {b["ci95"][1]:+.3f}] P(ShF>ShM)={b["p_shF_gt_shM"]:.3f}')
    for k, p in res['perm_tests'].items():
        print(f'  Exact within-model perm [{k:27s}]: perms={p["n_perms"]}, F={p["F_obs"]:.2f}, param p={p["p_param"]:.4f}, EXACT p={p["p_exact"]:.4f}')
    for k, lm in res['lmm_checks'].items():
        print(f'  REML LMM (1|model) [{k:27s}]: slope={lm["slope"]:+.1f}+/-{lm["se_slope"]:.1f}, ICC={lm["ICC"]:.2f}, '
              f'R2_m(F)={lm["R2_m_forcing"]:.3f}, R2_rand(M)={lm["R2_rand_model"]:.3f}')

    print('\n--- 3b. Window-Matched F_req vs Lambeck (6 Windows) & Design VIF ---')
    for _, r in res['wm_df'].iterrows():
        print(f'  {r.window:26s}: F_req={r.F_req_35_Sv:.3f}/{r.F_req_50_Sv:.3f}/{r.F_req_65_Sv:.3f} vs '
              f'Lambeck={r.lambeck_global_Sv:.3f} ({r.ratio_35_vs_lambeck:.2f}x/{r.ratio_50_vs_lambeck:.2f}x/{r.ratio_65_vs_lambeck:.2f}x)')
    c17 = res['collinearity']['all_n17_F_HS1']
    c16 = res['collinearity']['all_n16_drop_HadCM3_TraCE']
    c11 = res['collinearity']['multi_n11_drop_HadCM3_TraCE']
    print(f'  Design collinearity R2(F~M) / VIF: n=17 {c17["R2_F_given_M"]:.3f} (VIF={c17["VIF"]:.2f}), '
          f'n=16(-HadCM3_TraCE) {c16["R2_F_given_M"]:.3f} (VIF={c16["VIF"]:.2f}), '
          f'n=11(-HadCM3_TraCE) {c11["R2_F_given_M"]:.3f} (VIF={c11["VIF"]:.2f})')

    gr = res['grn_repr']
    qa_g = gr['qa_fig2c_box_100yr']; dT_g = gr['dT_17p5_15_minus_20_19p5_C']; rt_g = gr['ratios']
    print('\n--- 5. TraCE-21K-II Greenland Box-vs-Site Representation & Fig. 2c QA ---')
    print(f'  Fig. 2c box QA (100-yr roll, n={qa_g["n"]}): RMS={qa_g["rms_ref20_19p5_C"]:.3f} C (demeaned {qa_g["rms_demeaned_C"]:.3f} C), '
          f'bias={qa_g["bias_C"]:+.3f} C, r={qa_g["pearson_r"]:.4f}')
    print(f'  dT(17.5-15 vs 20-19.5): box={dT_g["box_65_82N_30_55W"]:+.2f} C, interior={dT_g["interior_70_79N_35_50W"]:+.2f} C '
          f'({rt_g["box_over_interior"]:.2f}x), NGRIP={dT_g["NGRIP"]:+.2f} C ({rt_g["box_over_NGRIP"]:.2f}x), '
          f'4-core={dT_g["mean4_cores"]:+.2f} C ({rt_g["box_over_mean4"]:.2f}x), DJF={dT_g["box_DJF"]:+.2f} C, JJA={dT_g["box_JJA"]:+.2f} C')
    print(f'  NGRIP-scaled (div {rt_g["box_over_NGRIP"]:.2f}): HadCM3_TraCE={gr["ngrip_scaled_HadCM3_TraCE_C"]:+.2f} C, '
          f'iTraCE={gr["ngrip_scaled_iTraCE_C"]:+.2f} C (both still < -4.5 C)')
    dmc = res['dig_mc']
    print(f'  Digitization-noise MC ({dmc["n_draws"]} draws): P(base=0)={dmc["prob_pass_base_eq_0"]:.4f}, '
          f'P(95lin=0)={dmc["prob_pass_lam95lin_eq_0"]:.4f}, P(V17-16<=15=1)={dmc["prob_pass_v1716_15_eq_1"]:.4f}, '
          f'SD(F_req50)={dmc["F_req_50_sd_Sv"]:.5f} Sv, P(n12>0)={dmc["prob_n12_shF_gt_shM"]:.4f}, P(n11<0)={dmc["prob_n11_shF_lt_shM"]:.4f}')
    tc_n16 = res['thermal_coupling']['all_n16_drop_LOVECLIM']
    tc_gcm = res['thermal_coupling']['coupled_gcms_n10']
    print(f'  Thermal coupling dT~dAMOC(Sv): n=16(-LOVECLIM) {tc_n16["intercept_C"]:+.2f}+{tc_n16["slope_C_per_Sv"]:.3f}*dAMOC '
          f'(R2={tc_n16["R2_dAMOC_Sv"]:.3f}, LOVECLIM resid={tc_n16["resid_LOVECLIM_C"]:+.2f} C, t={tc_n16["t_outlier_LOVECLIM"]:+.2f}, p={tc_n16["p_outlier_LOVECLIM"]:.2e}) | '
          f'GCMs n=10: {tc_gcm["intercept_C"]:+.2f}+{tc_gcm["slope_C_per_Sv"]:.3f}*dAMOC (R2={tc_gcm["R2_dAMOC_Sv"]:.3f}, |dAMOC|(-4.5C)={abs(tc_gcm["dAMOC_at_minus4p5C_Sv"]):.1f} Sv)')
    ca = res['confounding_audit']; gf = res['greenland_feasibility']
    tl_a = ca['forcing_classes']['TraCE_like']; gap_a = ca['flux_coverage_gap']
    g35_26 = gf['coupled_gcms_n10']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']
    print('\n--- 6. Confounding & Greenland-Feasibility Audit (Review Round 2) ---')
    print(f'  TraCE-like (n={tl_a["n"]}, harmonized={tl_a["harmonized_ice_and_ghg"]}): F_HS1=[{tl_a["f_hs1_range_Sv"][0]:.3f}, {tl_a["f_hs1_range_Sv"][1]:.3f}] Sv, '
          f'V19-15=[{tl_a["v19_15_range_m"][0]:.1f}, {tl_a["v19_15_range_m"][1]:.1f}] m, Psi_LGM=[{tl_a["psi_lgm_range_Sv"][0]:.1f}, {tl_a["psi_lgm_range_Sv"][1]:.1f}] Sv, '
          f'ice={tl_a["ice_sheets"]}, ghg={tl_a["ghg_protocols"]}')
    print(f'  Flux-coverage gap: {gap_a["n_in_intermediate_0p072_to_0p135_Sv"]} runs in (0.072, 0.135) Sv; '
          f'{gap_a["n_greenland_overshoot_le_lambeck"]}/{gap_a["n_le_lambeck_17p5_15"]} runs <=0.103 Sv overshoot Greenland cooling')
    print(f'  Passing AMOC+Grn+onset (failing only MW): {gf["sims_passing_amoc_grn_onset_failing_only_mw"]} | '
          f'Coupled-GCM -35% of 26 Sv: dT={g35_26["pred_dT_C"]:+.2f} C (CI [{g35_26["mean_CI95_C"][0]:+.2f}, {g35_26["mean_CI95_C"][1]:+.2f}], '
          f'max Psi_LGM={gf["coupled_gcms_n10"]["grid"]["drop_35pct"]["max_psi_lgm_for_minus4p5C_Sv"]:.2f} Sv)')

    # Consistency assertions against committed derived files
    with open(os.path.join(DATA_DIR, 'summary_metrics.json')) as f:
        sm = json.load(f)
    assert int(df.pass_loose.sum()) == sm['n_pass_all_loose'], 'Mismatch in baseline pass count!'
    assert int(df.pass_v1716_15.sum()) == sm['n_pass_all_v1716_15'], 'Mismatch in V17-16<=15 pass count!'
    thr_saved = pd.read_csv(os.path.join(DATA_DIR, 'threshold_sensitivity.csv'))
    assert list(thr_saved['n_pass']) == list(res['thr_df']['n_pass']), 'Mismatch in threshold_sensitivity.csv!'
    var_saved = pd.read_csv(os.path.join(DATA_DIR, 'variance_attribution_sensitivity.csv'))
    assert np.allclose(var_saved['Shapley_F'].values, res['var_df']['Shapley_F'].values, atol=1e-12), 'Mismatch in variance_attribution_sensitivity.csv!'
    sens_saved = pd.read_csv(os.path.join(DATA_DIR, 'sensitivity_matrix.csv'))
    assert np.allclose(sens_saved['R2_F_dAMOCpct'].values, res['sens_df']['R2_F_dAMOCpct'].values, atol=1e-12), 'Mismatch in sensitivity_matrix.csv!'
    assert list(sens_saved['n_pass_v1716_15']) == list(res['sens_df']['n_pass_v1716_15']), 'Mismatch in sensitivity_matrix pass counts!'
    assert abs(res['perm_tests']['multi_n12']['p_exact'] - sm['multi_run_n12_sensitivity']['exact_within_model_permutation']['multi_n12']['p_exact']) < 1e-12
    assert abs(res['lmm_checks']['all_n16_drop_HadCM3_TraCE']['R2_rand_model'] - sm['multi_run_n12_sensitivity']['reml_mixed_effects_lmm']['all_n16_drop_HadCM3_TraCE']['R2_rand_model']) < 1e-10
    assert abs(res['lam_ff_mc']['bw_0p55_ka']['17_16']['prob_ge_14p78m'] - sm['lambeck2014_farfield_joint_mc']['bw_0p55_ka']['17_16']['prob_ge_14p78m']) < 1e-12
    wm_saved = pd.read_csv(os.path.join(DATA_DIR, 'window_matched_budget.csv'))
    assert np.allclose(wm_saved['ratio_50_vs_lambeck'].values, res['wm_df']['ratio_50_vs_lambeck'].values, atol=1e-12)
    assert all(v['n_pass_base'] == 0 and v['n_pass_v1716_15'] == 1 for v in res['onset_sens'].values())
    # Verify ALL audited columns & flags of pmip4_hs1_scorecard.csv and factorial_within_model.csv directly from raw CSVs
    sc_path = os.path.join(DATA_DIR, 'pmip4_hs1_scorecard.csv')
    if os.path.isfile(sc_path):
        sc_saved = pd.read_csv(sc_path).set_index('sim')
        df_chk = df.set_index('sim')
        for c_sc, c_df in [
            ('psi_lgm', 'psi_lgm'), ('psi_hs1', 'psi_hs1'), ('d_amoc', 'd_amoc'),
            ('d_amoc_pct', 'd_amoc_pct'), ('d_sat', 'd_sat'), ('f_hs1', 'f_hs1'),
            ('df_hs1', 'df_hs1'), ('v_19_17_sle', 'v1917'), ('v_17_16_sle', 'v1716'),
            ('v_16_15_sle', 'v1615'), ('v_17_15_sle', 'v1715'), ('v_19_15_sle', 'v1915'),
        ]:
            assert np.allclose(sc_saved.loc[df_chk.index, c_sc].values, df_chk[c_df].values, atol=1e-10), f'Scorecard mismatch: {c_sc}'
        for c_fl, c_df in [
            ('pass_amoc_35', 'pass_amoc'), ('pass_grn_loose', 'pass_grn'),
            ('pass_timing', 'pass_on'), ('pass_all_loose', 'pass_loose'),
            ('pass_all_v1716_15', 'pass_v1716_15'),
        ]:
            assert list(sc_saved.loc[df_chk.index, c_fl].astype(bool)) == list(df_chk[c_df].astype(bool)), f'Scorecard flag mismatch: {c_fl}'
        amoc_raw = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_amoc_50yr.csv'))
        sat_raw = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_grn_sat_50yr.csv'))
        age_raw = amoc_raw['age_ka'].values
        m_min185 = (age_raw >= 15.0) & (age_raw <= 18.5)
        m_20_15 = (age_raw >= 15.0) & (age_raw <= 20.0)
        ng_e = amoc_raw['Ng2018_panel_e'].values
        bz_a = sat_raw['Buizert2018_panel_a'].values
        for s_k in df_chk.index:
            assert sc_saved.loc[s_k, 'ice'] == df_chk.loc[s_k, 'ice'] and sc_saved.loc[s_k, 'ghg'] == df_chk.loc[s_k, 'ghg']
            if np.isfinite(df_chk.loc[s_k, 's_amoc_pct_win']):
                assert abs(sc_saved.loc[s_k, 's_amoc_pct_win'] - df_chk.loc[s_k, 's_amoc_pct_win']) < 1e-10
            av_k, tv_k = amoc_raw[s_k].values, sat_raw[s_k].values
            assert abs(float(np.nanmin(av_k[m_min185])) - sc_saved.loc[s_k, 'psi_min']) < 1e-10
            t_lgm_k = float(np.nanmean(tv_k[(age_raw >= 19.5) & (age_raw <= 20.0)]))
            assert abs(float(np.nanmin(tv_k[m_min185]) - t_lgm_k) - sc_saved.loc[s_k, 'd_sat_min']) < 1e-10
            ok_a = m_20_15 & np.isfinite(av_k)
            ok_t = m_20_15 & np.isfinite(tv_k)
            assert abs(float(np.corrcoef(av_k[ok_a], ng_e[ok_a])[0, 1]) - sc_saved.loc[s_k, 'r_ng2018']) < 1e-10
            assert abs(float(np.corrcoef(tv_k[ok_t], bz_a[ok_t])[0, 1]) - sc_saved.loc[s_k, 'r_buizert']) < 1e-10
            assert abs(float(np.sqrt(np.mean((tv_k[ok_t] - bz_a[ok_t]) ** 2))) - sc_saved.loc[s_k, 'rmse_buizert']) < 1e-10
            ok_at = ok_a & ok_t
            assert abs(float(np.polyfit(av_k[ok_at], tv_k[ok_at], 1)[0]) - sc_saved.loc[s_k, 's_t_amoc']) < 1e-10
            assert abs(float(np.corrcoef(av_k[ok_at], tv_k[ok_at])[0, 1]) - sc_saved.loc[s_k, 'r_t_amoc']) < 1e-10
    fac_saved = pd.read_csv(os.path.join(DATA_DIR, 'factorial_within_model.csv'))
    for c_f in ('dF_hs1', 'ddAMOC_Sv', 'ddAMOC_pct', 'ddSAT_C'):
        assert np.allclose(fac_saved[c_f].values, res['fac_df'][c_f].values, atol=1e-10), f'Factorial mismatch: {c_f}'
    loc_m = np.isfinite(res['fac_df']['local_dAMOC_dF'].values)
    assert np.allclose(fac_saved.loc[loc_m, 'local_dAMOC_dF'].values, res['fac_df'].loc[loc_m, 'local_dAMOC_dF'].values, atol=1e-10)
    pr = res['proxies']
    ng_res_drop = 100.0 * (1.0 - (0.093 / pr['ng_hs1'] - 1.0) / (0.093 / pr['ng_lgm'] - 1.0))
    mc_res_drop = 100.0 * (1.0 - (0.093 / pr['mc_hs1'] - 1.0) / (0.093 / pr['mc_lgm'] - 1.0))
    if 'proxies' in sm and 'Kindler2014_NGRIP' in sm['proxies'] and 'dT_17.5_15_vs_20_19.5' in sm['proxies']['Kindler2014_NGRIP']:
        assert abs(pr['kindler_dT'] - sm['proxies']['Kindler2014_NGRIP']['dT_17.5_15_vs_20_19.5']) < 1e-10
        assert abs(pr['buizert_ngrip_dT'] - sm['proxies']['Buizert2018_NGRIP']['dT_17.5_15_vs_20_19.5']) < 1e-10
        assert abs(pr['buizert_4core_dT'] - sm['proxies']['Buizert2018_4core']['dT_17.5_15_vs_20_19.5']) < 1e-10
        assert abs(pr['ng_linear_drop_pct'] - sm['proxies']['Ng2018_PaTh']['linear_drop_HS1_pct']) < 1e-10
        assert abs(ng_res_drop - sm['proxies']['Ng2018_PaTh']['res_drop_HS1_pct']) < 1e-9
        assert abs(pr['mc_linear_drop_pct'] - sm['proxies']['McManus2004_PaTh']['linear_drop_HS1_pct']) < 1e-10
        assert abs(mc_res_drop - sm['proxies']['McManus2004_PaTh']['res_drop_HS1_pct']) < 1e-9
        assert abs(pr['jena_early'] - sm['proxies']['Jena2026_GeoB16206_BP']['Early_HS1_17.8_16.5_kyr']) < 1e-10
        assert abs(pr['jena_reint1'] - sm['proxies']['Jena2026_GeoB16206_BP']['Reintens1_16.5_15.8_kyr']) < 1e-10
    if 'age_mc' in sm:
        assert abs(pr['age_mc_check']['ng2018_linear_drop_pct'][0] - sm['age_mc']['ng2018_linear_drop_pct'][0]) < 0.3
        assert abs(pr['age_mc_check']['kindler_dT_C'][0] - sm['age_mc']['kindler_dT_C'][0]) < 0.05
    if 'counterfactuals' in sm:
        for tgt_c in (-35.0, -50.0, -65.0, -75.0):
            kc = f'drop_{int(abs(tgt_c))}pct'
            assert abs(res['cf_main'][tgt_c]['F_req_Sv'] - sm['counterfactuals'][kc]['F_req_Sv']) < 1e-10
            assert abs(res['cf_main'][tgt_c]['implied_dSAT_C'] - sm['counterfactuals'][kc]['implied_dSAT_C']) < 1e-10
            assert abs(abs(tgt_c) / 0.04 - sm['counterfactuals'][kc]['S_req_at_0p04Sv']) < 1e-10
            assert abs(abs(tgt_c) / 0.07 - sm['counterfactuals'][kc]['S_req_at_0p07Sv']) < 1e-10
    if 'variance_decomposition' in sm:
        vd_chk = res['var_df'].set_index('case')
        for kv, cv in [
            ('d_amoc', 'All n=17 (F_HS1 -> dAMOC_Sv)'),
            ('d_amoc_pct', 'All n=17 (F_HS1 -> dAMOC_pct)'),
            ('d_sat', 'All n=17 (F_HS1 -> dSAT_Grn)'),
        ]:
            assert abs(vd_chk.loc[cv, 'R2_F'] - sm['variance_decomposition'][kv]['R2_f_hs1']) < 1e-10
            assert abs(vd_chk.loc[cv, 'R2_M'] - sm['variance_decomposition'][kv]['R2_model_id']) < 1e-10
            assert abs(vd_chk.loc[cv, 'R2_FM'] - sm['variance_decomposition'][kv]['R2_f_hs1_plus_model']) < 1e-10
            assert abs(vd_chk.loc[cv, 'Shapley_F'] - sm['variance_decomposition'][kv]['shapley_f_vs_model'][0]) < 1e-10
    assert abs(qa_g['pearson_r'] - sm['trace21k2_greenland_representation']['qa_fig2c_box_100yr']['pearson_r']) < 1e-12
    assert dmc['prob_pass_base_eq_0'] == 1.0 and dmc['prob_pass_v1716_15_eq_1'] == 1.0
    assert abs(fs['model_equal_wls_F35_50_65'][1] - sm['F_req_loro_lomo_wls_stability']['model_equal_wls_F35_50_65'][1]) < 1e-12
    assert abs(tc_gcm['R2_dAMOC_Sv'] - sm['greenland_thermal_coupling_law']['coupled_gcms_n10']['R2_dAMOC_Sv']) < 1e-12
    assert abs(pr['path_scavenging_sensitivity']['ng_drop_pct_at_k2x'] - sm['path_scavenging_sensitivity']['ng_drop_pct_at_k2x']) < 1e-12
    assert abs(pr['early_pre17ka_overturning']['LOVECLIM_dAMOC_17p5_17p0_pct'] - sm['early_pre17ka_overturning']['LOVECLIM_dAMOC_17p5_17p0_pct']) < 1e-12
    assert abs(res['harmonized_bc']['AICC2012_ICE6GC_n9']['R2_F'] - sm['harmonized_boundary_condition_audit']['AICC2012_ICE6GC_n9']['R2_F']) < 1e-12
    assert abs(pr['early_pre17ka_overturning']['traj_19_15_rmse_vs_ng2018_pct']['LOVECLIM'] - sm['early_pre17ka_overturning']['traj_19_15_rmse_vs_ng2018_pct']['LOVECLIM']) < 1e-12
    assert abs(res['sustained_vs_peak']['dur_ge_0p10Sv_kyr']['R2'] - sm['sustained_vs_peak_forcing_predictors']['dur_ge_0p10Sv_kyr']['R2']) < 1e-12
    assert abs(res['df_penalized_attr']['multi_n11_drop_HadCM3_TraCE']['partial_omega2_M'] - sm['df_penalized_attribution']['multi_n11_drop_HadCM3_TraCE']['partial_omega2_M']) < 1e-12
    assert abs(res['cluster_nonparam']['jena2026_early_vs_reint1_welch']['p'] - sm['cluster_bootstrap_and_nonparametric']['jena2026_early_vs_reint1_welch']['p']) < 1e-12
    assert abs(res['abs_sv_freq']['coupled_gcms_n10']['F_req_9p8Sv_Sv'] - sm['counterfactuals_abs_Sv_crosscheck']['coupled_gcms_n10']['F_req_9p8Sv_Sv']) < 1e-12
    assert res['confounding_audit']['flux_coverage_gap']['n_in_intermediate_0p072_to_0p135_Sv'] == 0
    assert res['confounding_audit']['flux_coverage_gap']['n_greenland_overshoot_le_lambeck'] == 0
    assert res['greenland_feasibility']['sims_passing_amoc_grn_onset_failing_only_mw'] == ['TraCE-21ka', 'LOVECLIM']
    assert res['greenland_feasibility']['coupled_gcms_n10']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']['within_accepted_band'] is True
    assert abs(res['greenland_feasibility']['coupled_gcms_n10']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']['pred_dT_C'] -
               sm['greenland_overshoot_and_feasibility_audit']['coupled_gcms_n10']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']['pred_dT_C']) < 1e-12
    assert res['greenland_feasibility']['harmonized_AICC2012_ICE6GC_n9']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']['within_accepted_band'] is True
    assert abs(res['greenland_feasibility']['harmonized_AICC2012_ICE6GC_n9']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']['pred_dT_C'] -
               sm['greenland_overshoot_and_feasibility_audit']['harmonized_AICC2012_ICE6GC_n9']['grid']['drop_35pct']['by_psi_lgm']['psi_26Sv']['pred_dT_C']) < 1e-12
    assert res['confounding_audit']['design_matrix_rank']['ghg_collinear_with_model'] is True
    assert abs(res['confounding_audit']['strongly_forced_sensitivity_check']['s_amoc_pct_per_Sv_median'] -
               sm['forcing_class_confounding_audit']['strongly_forced_sensitivity_check']['s_amoc_pct_per_Sv_median']) < 1e-12
    assert abs(res['ice_rates']['ICE-6G_C']['17p5_15']['rate_Sv'] - sm['ice_sheet_global_rates_extended']['ICE-6G_C']['17p5_15']['rate_Sv']) < 1e-12
    assert abs(res['greenland_feasibility']['hadcm3b_single_model_n3']['pred_35pct_of_26Sv_C'] -
               sm['greenland_overshoot_and_feasibility_audit']['hadcm3b_single_model_n3']['pred_35pct_of_26Sv_C']) < 1e-12
    est_g = res['greenland_feasibility']['estimator_robustness_35pct_26Sv']['coupled_gcms_n10']
    assert est_g['equal_model_wls']['within_accepted_band_at_26Sv'] is True
    assert est_g['reml_lmm']['within_accepted_band_at_26Sv'] is True
    assert abs(est_g['equal_model_wls']['pred_35pct_of_26Sv_C'] -
               sm['greenland_overshoot_and_feasibility_audit']['estimator_robustness_35pct_26Sv']['coupled_gcms_n10']['equal_model_wls']['pred_35pct_of_26Sv_C']) < 1e-12
    print('\nALL ASSERTIONS PASSED.')


if __name__ == '__main__':
    main()
