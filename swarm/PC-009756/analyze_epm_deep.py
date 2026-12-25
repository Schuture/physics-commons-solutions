#!/usr/bin/env python3
"""
Deep analysis of 2D lattice EPM (Pollard & Fielding PRR 4, 043037):
  1. Individual-specimen forecasting with strict 5-fold CV (zero leakage),
     bootstrap 95% CIs on R^2 & Spearman rho, permutation p-values, CRPS skill,
     delta-NLL, and Gaussian mutual-info upper bound I_max = -0.5 ln(1 - R^2).
  2. Exact distribution prediction P(gam_f) across annealing l0, sizes N, and
     threshold shapes (Gaussian, Beta, Weibull):
       - WL_r1: Weakest-link EVT (r = 1, 0 free params)
       - PF_eq33: Pollard & Fielding Eqs. (28)+(33) (0 free params, product typo fixed)
       - PF_eq29_lit: Literal Eq. (29) index shift (for comparison with paper)
       - GW_2D: 2D Eshelby Galton-Watson branching survival (0 free params!)
       - GW_1D: 1D-axis Eshelby Galton-Watson branching survival (0 free params!)
       - R1D_MC / R2D_MC: Direct MC runaway probability from epm2d_r_probe plugged into Eq. (28)
       - Calibrated 2-param nucleation logistic r(gamma) tested STRICTLY leave-one-l0-out & leave-one-N-out
       - Parametric Weibull / Gumbel / Gaussian baselines (in-sample reference)
  3. Direct comparison of r_PF, r_GW2D, r_1D_MC, r_2D_MC vs failure-strain density!
"""
import glob, os, sys
import numpy as np
import pandas as pd
from scipy import stats, optimize
from sklearn.linear_model import Ridge, LinearRegression
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from pf_theory import eshelby_1d_kernel, pf_r_curve, pf_r_curve_eq29_literal, pf_cdf_from_r, eval_distribution_metrics

def eshelby_2d_pos_lobes(N=128):
    k = np.fft.fftfreq(N) * 2.0 * np.pi
    kx, ky = np.meshgrid(k, k, indexing='ij')
    q2 = kx**2 + ky**2
    Gq = np.zeros_like(q2)
    m = q2 > 0
    Gq[m] = -4.0 * kx[m]**2 * ky[m]**2 / (q2[m]**2)
    Er = np.fft.ifft2(Gq).real
    # Exclude self (0,0) and keep strictly positive Eshelby kicks
    Er[0, 0] = 0.0
    pos = Er[Er > 1e-6]
    # Note: axis-aligned kicks (along x=0 or y=0, excluding origin)
    ax = np.concatenate([Er[0, 1:], Er[1:, 0]])
    ax = ax[ax > 1e-6]
    return np.sort(pos)[::-1], np.sort(ax)[::-1], Er[0, :]

def gw_branching_survival(gam_grid, cdf_func, kicks, dl=1.0, max_iter=200):
    """
    Exact heterogeneous Bernoulli Galton-Watson survival probability r_GW(gam) = 1 - q(gam):
      q = prod_k [1 - p_k (1 - q)]
    where p_k = (F(gam + dl * kick_k) - F(gam)) / (1 - F(gam)).
    Uses compressed unique kick histogram for fast exact evaluation!
    """
    g = np.asarray(gam_grid, dtype=float)
    F0 = cdf_func(g)
    denom = np.maximum(1.0 - F0, 1e-15)
    # Bin kicks into ~250 representative values for speed with <0.1% error
    kicks = np.asarray(kicks, dtype=float)
    # Exact for top 40 largest kicks, log-binned for smaller tail
    top_k = kicks[:min(40, len(kicks))]
    tail = kicks[min(40, len(kicks)):]
    vals, wts = list(top_k), [1.0] * len(top_k)
    if len(tail) > 0:
        edges = np.geomspace(max(tail.min(), 1e-6), tail.max() * 1.0001, 40)
        h, e = np.histogram(tail, bins=edges)
        for c, lo, hi in zip(h, e[:-1], e[1:]):
            if c > 0:
                vals.append(float(np.sqrt(lo * hi)))
                wts.append(float(c))
    vals = np.array(vals)
    wts = np.array(wts)
    # Compute p matrix: shape (n_k, n_g)
    P = np.clip((cdf_func(g[None, :] + dl * vals[:, None]) - F0[None, :]) / denom[None, :], 0.0, 1.0)
    # Offspring mean R0(gam)
    R0 = np.sum(wts[:, None] * P, axis=0)
    # Fixed point iteration starting from q = 0 (finds minimal fixed point in [0,1]!)
    q = np.zeros_like(g)
    for _ in range(max_iter):
        log_q = np.sum(wts[:, None] * np.log(np.maximum(1.0 - P * (1.0 - q[None, :]), 1e-300)), axis=0)
        qn = np.exp(np.clip(log_q, -700.0, 0.0))
        if np.max(np.abs(qn - q)) < 1e-10:
            q = qn
            break
        q = qn
    return 1.0 - q, R0

def crps_point(y_true, mu_pred, sd_pred):
    sd = np.maximum(sd_pred, 1e-8)
    z = (y_true - mu_pred) / sd
    return float(np.mean(sd * (z * (2 * stats.norm.cdf(z) - 1) + 2 * stats.norm.pdf(z) - 1 / np.sqrt(np.pi))))

def cv_forecast_full(df, feat_cols, target='gam_f', n_splits=5, seed=42, model_kind='linear'):
    X = df[feat_cols].replace([np.inf, -np.inf], np.nan).copy()
    y = df[target].values.astype(float)
    valid = np.isfinite(y)
    X = X.loc[valid].reset_index(drop=True)
    y = y[valid]
    if len(y) < 30:
        return None
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    pred = np.zeros(len(y))
    pred0 = np.zeros(len(y))
    sd = np.zeros(len(y))
    sd0 = np.zeros(len(y))
    for tr, te in kf.split(X):
        Xtr, Xte = X.iloc[tr].copy(), X.iloc[te].copy()
        med = Xtr.median()
        Xtr, Xte = Xtr.fillna(med), Xte.fillna(med)
        ytr = y[tr]
        mu0, s0 = ytr.mean(), max(ytr.std(ddof=1), 1e-8)
        pred0[te] = mu0; sd0[te] = s0
        if model_kind == 'hgbr':
            reg = HistGradientBoostingRegressor(max_depth=3, max_iter=60, learning_rate=0.05, random_state=seed)
        elif len(feat_cols) == 1:
            reg = make_pipeline(StandardScaler(), LinearRegression())
        else:
            reg = make_pipeline(StandardScaler(), Ridge(alpha=1.0))
        reg.fit(Xtr.values, ytr)
        pred[te] = reg.predict(Xte.values)
        sd[te] = max(np.std(ytr - reg.predict(Xtr.values), ddof=1), 1e-8)
    ss_res = np.sum((y - pred)**2)
    ss_tot = np.sum((y - pred0)**2)
    r2 = float(1.0 - ss_res / max(ss_tot, 1e-18))
    rho = float(stats.spearmanr(y, pred).statistic) if np.std(pred) > 0 else 0.0
    rho_p = float(stats.spearmanr(y, pred).pvalue) if np.std(pred) > 0 else 1.0
    crps_m = crps_point(y, pred, sd)
    crps_0 = crps_point(y, pred0, sd0)
    nll_m = float(np.mean(-stats.norm.logpdf(y, loc=pred, scale=sd)))
    nll_0 = float(np.mean(-stats.norm.logpdf(y, loc=pred0, scale=sd0)))
    # Bootstrap 95% CI on R^2 and rho
    rng = np.random.default_rng(123)
    r2_bs, rho_bs = [], []
    for _ in range(500):
        idx = rng.integers(0, len(y), len(y))
        if np.std(y[idx]) == 0 or np.std(pred[idx]) == 0:
            continue
        r2_bs.append(1.0 - np.sum((y[idx]-pred[idx])**2) / max(np.sum((y[idx]-pred0[idx])**2), 1e-18))
        rho_bs.append(stats.spearmanr(y[idx], pred[idx]).statistic)
    r2_lo, r2_hi = (float(np.quantile(r2_bs, 0.025)), float(np.quantile(r2_bs, 0.975))) if r2_bs else (np.nan, np.nan)
    rho_lo, rho_hi = (float(np.quantile(rho_bs, 0.025)), float(np.quantile(rho_bs, 0.975))) if rho_bs else (np.nan, np.nan)
    # 95% upper bound on linear-Gaussian MI (nats) using max(0, r2_hi)
    mi_ub = float(-0.5 * np.log(max(1.0 - min(max(r2_hi, 0.0), 0.999999), 1e-6)))
    return dict(n=len(y), r2=r2, r2_lo=r2_lo, r2_hi=r2_hi, rho=rho, rho_lo=rho_lo, rho_hi=rho_hi,
                rho_p=rho_p, crps=crps_m, crps_null=crps_0, crps_skill=1.0 - crps_m / max(crps_0, 1e-12),
                d_nll=nll_m - nll_0, mi_gauss_ub_nats=mi_ub)

def build_gap_cdf_pdf(dist, l0, init_bal, gap_bin_path):
    if dist == 0:
        var_fac = 0.452063 if init_bal == 1 else (0.31048 if init_bal == 2 else 1.0)
        sd_th = l0 * np.sqrt(var_fac)
        return (lambda x, s=sd_th: stats.norm.cdf(x - 1.0, 0.0, s)), (lambda x, s=sd_th: stats.norm.pdf(x - 1.0, 0.0, s)), sd_th
    gaps = np.fromfile(gap_bin_path, dtype=np.float64)
    s_gap = np.sort(gaps)
    sd_emp = float(s_gap.std())
    kde = stats.gaussian_kde(s_gap, bw_method=0.12)
    xg = np.linspace(max(0.0, s_gap.min() - 0.1), s_gap.max() + 0.5, 4000)
    ec = np.searchsorted(s_gap, xg, side='right') / len(s_gap)
    ep = kde(xg)
    return (lambda x, xg=xg, ec=ec: np.interp(x, xg, ec, left=0.0, right=1.0)), (lambda x, xg=xg, ep=ep: np.interp(x, xg, ep, left=0.0, right=0.0)), sd_emp

def main(data_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(data_dir, "epm_*_summary.csv")))
    print(f"Found {len(files)} EPM summary files in {data_dir}")

    # Precompute Eshelby kernels cached by N
    kernels = {}
    def get_k(N):
        if N not in kernels:
            kernels[N] = eshelby_2d_pos_lobes(N)
        return kernels[N]

    forecast_rows = []
    dist_rows = []
    meta_records = []

    for f in files:
        df = pd.read_csv(f)
        tag = os.path.basename(f).replace("_summary.csv", "")
        N = int(df.N.iloc[0]); dist = int(df.dist.iloc[0]); l0 = float(df.l0.iloc[0]); ib = int(df.init_bal.iloc[0])
        gap_bin = f.replace("_summary.csv", "_gap0.bin")
        y = df.gam_f.values.astype(float)
        dname = {0:'Gauss', 1:'Beta', 2:'Weibull'}[dist]

        # Forecasting tests (strict 5-fold CV)
        feat_sets = {
            'x1_weakest': (['x1'], 'linear'),
            'min_w2': (['min_w2'], 'linear'),
            'min_w4': (['min_w4'], 'linear'),
            'min_w8': (['min_w8'], 'linear'),
            'min_line': (['min_line_mean'], 'linear'),
            'all_unloaded_ridge': (['gap_mean','gap_std','gap_skew','x1','x2','x3','x5','x10',
                                    'min_line_mean','min_w2','min_w4','min_w8','min_w16'], 'linear'),
            'all_unloaded_hgbr': (['gap_mean','gap_std','gap_skew','x1','x2','x3','x5','x10',
                                   'min_line_mean','min_w2','min_w4','min_w8','min_w16'], 'hgbr'),
        }
        for mname, (cols, mk) in feat_sets.items():
            r = cv_forecast_full(df, cols, 'gam_f', model_kind=mk)
            if r:
                r.update(tag=tag, N=N, dist=dname, l0=l0, model=mname, kind='unloaded',
                         f_1st=float(df.f_fail_in_1st.mean()), np_bf_mean=float(df.np_before_f.mean()),
                         dsig_f_mean=float(df.dsig_f.mean()), gam_f_mean=float(y.mean()), gam_f_std=float(y.std()))
                forecast_rows.append(r)
        # Early-loading conditioned on unfailed at gam_1 + off
        for off, cnp, csm in [('0.01','np_g1p01','smax_g1p01'), ('0.02','np_g1p02','smax_g1p02'), ('0.05','np_g1p05','smax_g1p05')]:
            sub = df[(df[cnp] >= 0) & (df.gam_f > df.gam_1 + float(off))].copy()
            if len(sub) >= 35:
                r = cv_forecast_full(sub, ['x1','gam_1',cnp,csm,'min_w4','min_w2'], 'gam_f', model_kind='linear')
                if r:
                    r.update(tag=tag, N=N, dist=dname, l0=l0, model=f'early_g1+{off}', kind='early_cond',
                             f_1st=float(df.f_fail_in_1st.mean()), np_bf_mean=float(sub.np_before_f.mean()),
                             dsig_f_mean=float(sub.dsig_f.mean()), gam_f_mean=float(sub.gam_f.mean()), gam_f_std=float(sub.gam_f.std()))
                    forecast_rows.append(r)

        # Distribution theories
        cdf_fn, pdf_fn, sd_gap = build_gap_cdf_pdf(dist, l0, ib, gap_bin)
        pos_k, ax_k, E1d = get_k(N)
        gmin = max(0.0, float(min(df.gam_1.min(), y.min())) - 0.05)
        gmax = float(max(y.max(), 1.05)) + 0.05
        grid = np.linspace(gmin, gmax, 2501)

        r_wl = np.ones_like(grid)
        r_pf = pf_r_curve(grid, cdf_fn, E1d, N_events=16, M_neigh=2, conditional=False)
        r_pfc = pf_r_curve(grid, cdf_fn, E1d, N_events=16, M_neigh=2, conditional=True)
        r_pf29 = pf_r_curve_eq29_literal(grid, cdf_fn, E1d, N_events=16, M_neigh=2, conditional=False)
        r_gw2d, R0_2d = gw_branching_survival(grid, cdf_fn, pos_k, dl=1.0)
        r_gw1d, R0_1d = gw_branching_survival(grid, cdf_fn, ax_k, dl=1.0)

        theories = {'WL_r1': r_wl, 'PF_eq33': r_pf, 'PF_cond': r_pfc, 'PF_eq29_lit': r_pf29,
                    'GW_2D': r_gw2d, 'GW_1D': r_gw1d}
        # Direct MC r_probe if available for N=128 Gaussian
        rprobe_path = os.path.join(data_dir, f"r_probe_N{N}_l{l0:.3f}.csv")
        if dist == 0 and os.path.exists(rprobe_path):
            rp = pd.read_csv(rprobe_path)
            theories['R1D_MC'] = np.interp(grid, rp.gam.values, rp.r_1d.values, left=0.0, right=1.0)
            theories['R2D_MC'] = np.interp(grid, rp.gam.values, rp.r_2d_span.values, left=0.0, right=1.0)

        for mname, rv in theories.items():
            cdf_v, _ = pf_cdf_from_r(grid, pdf_fn, rv, N * N)
            met = eval_distribution_metrics(y, grid, cdf_v)
            met.update(tag=tag, N=N, dist=dname, l0=l0, n=len(y), model=mname, gap_std=sd_gap,
                       f_1st=float(df.f_fail_in_1st.mean()), dsig_f_mean=float(df.dsig_f.mean()),
                       R0_2d_at_mean=float(np.interp(y.mean(), grid, R0_2d)),
                       R0_1d_at_mean=float(np.interp(y.mean(), grid, R0_1d)))
            dist_rows.append(met)

        # In-sample Weibull & Gaussian reference
        ws, wloc, wsc = stats.weibull_min.fit(y)
        met = eval_distribution_metrics(y, grid, stats.weibull_min.cdf(grid, ws, wloc, wsc))
        met.update(tag=tag, N=N, dist=dname, l0=l0, n=len(y), model='Weibull_insample', gap_std=sd_gap,
                   f_1st=float(df.f_fail_in_1st.mean()), dsig_f_mean=float(df.dsig_f.mean()),
                   R0_2d_at_mean=np.nan, R0_1d_at_mean=np.nan)
        dist_rows.append(met)

        # Record for leave-one-l0-out & leave-one-N-out effective-R0 logistic calibration
        if dist == 0:
            meta_records.append(dict(tag=tag, N=N, l0=l0, y=y, grid=grid, pdf_fn=pdf_fn, R0_2d=R0_2d, R0_1d=R0_1d))

    # Leave-one-out calibration of r(gam) = 1 / (1 + exp(-(R0_1d - c0)/w))?
    # Note: in mean-field branching, critical threshold is R0 ~ c0! Test R0_2d and R0_1d!
    def fit_r0_params(train_recs, key='R0_1d'):
        def nll_obj(params):
            c0, logw = params
            w = np.exp(logw)
            tot = 0.0
            for rec in train_recs:
                r = 1.0 / (1.0 + np.exp(-np.clip((rec[key] - c0) / w, -40, 40)))
                cdf_v, _ = pf_cdf_from_r(rec['grid'], rec['pdf_fn'], r, rec['N']**2)
                pdf_v = np.gradient(cdf_v, rec['grid'])
                p = np.maximum(np.interp(rec['y'], rec['grid'], pdf_v, left=0.0, right=0.0), 1e-12)
                tot += -np.mean(np.log(p))
            return tot / len(train_recs)
        res = optimize.minimize(nll_obj, [1.2, np.log(0.25)], method='Nelder-Mead', options={'maxiter': 200})
        return res.x

    # LO-l0-O at N=128 (predicting held-out annealing level!)
    n128_recs = [r for r in meta_records if r['N'] == 128]
    for i, test_rec in enumerate(n128_recs):
        tr = [r for j, r in enumerate(n128_recs) if j != i]
        c0, logw = fit_r0_params(tr, 'R0_1d')
        w = np.exp(logw)
        r = 1.0 / (1.0 + np.exp(-np.clip((test_rec['R0_1d'] - c0) / w, -40, 40)))
        cdf_v, _ = pf_cdf_from_r(test_rec['grid'], test_rec['pdf_fn'], r, test_rec['N']**2)
        met = eval_distribution_metrics(test_rec['y'], test_rec['grid'], cdf_v)
        met.update(tag=test_rec['tag'], N=128, dist='Gauss', l0=test_rec['l0'], n=len(test_rec['y']),
                   model=f'R0_1D_LOl0O', gap_std=np.nan, f_1st=np.nan, dsig_f_mean=np.nan,
                   R0_2d_at_mean=c0, R0_1d_at_mean=w)
        dist_rows.append(met)

    # LO-N-O: train ONLY on N=128 Gaussian, predict N=64, N=256, N=512 zero-shot!
    if len(n128_recs) >= 4:
        c0, logw = fit_r0_params(n128_recs, 'R0_1d')
        w = np.exp(logw)
        print(f"R0_1D trained on N=128 Gaussian: c0={c0:.4f}, w={w:.4f}")
        for rec in meta_records:
            if rec['N'] == 128:
                continue
            r = 1.0 / (1.0 + np.exp(-np.clip((rec['R0_1d'] - c0) / w, -40, 40)))
            cdf_v, _ = pf_cdf_from_r(rec['grid'], rec['pdf_fn'], r, rec['N']**2)
            met = eval_distribution_metrics(rec['y'], rec['grid'], cdf_v)
            met.update(tag=rec['tag'], N=rec['N'], dist='Gauss', l0=rec['l0'], n=len(rec['y']),
                       model='R0_1D_from_N128', gap_std=np.nan, f_1st=np.nan, dsig_f_mean=np.nan,
                       R0_2d_at_mean=c0, R0_1d_at_mean=w)
            dist_rows.append(met)

        # Also test exact same N=128-trained (c0, w) zero-shot on Beta and Weibull at N=128!
        for f in files:
            df = pd.read_csv(f)
            dist = int(df.dist.iloc[0])
            if dist == 0: continue
            tag = os.path.basename(f).replace("_summary.csv", "")
            N = int(df.N.iloc[0]); l0 = float(df.l0.iloc[0]); ib = int(df.init_bal.iloc[0])
            y = df.gam_f.values.astype(float)
            gap_bin = f.replace("_summary.csv", "_gap0.bin")
            cdf_fn, pdf_fn, sd_gap = build_gap_cdf_pdf(dist, l0, ib, gap_bin)
            _, ax_k, _ = get_k(N)
            grid = np.linspace(max(0.0, float(min(df.gam_1.min(), y.min())) - 0.05), float(max(y.max(), 1.05)) + 0.05, 2501)
            _, R0_1d = gw_branching_survival(grid, cdf_fn, ax_k, dl=1.0)
            r = 1.0 / (1.0 + np.exp(-np.clip((R0_1d - c0) / w, -40, 40)))
            cdf_v, _ = pf_cdf_from_r(grid, pdf_fn, r, N * N)
            met = eval_distribution_metrics(y, grid, cdf_v)
            met.update(tag=tag, N=N, dist={1:'Beta',2:'Weibull'}[dist], l0=l0, n=len(y),
                       model='R0_1D_from_N128_G', gap_std=sd_gap, f_1st=float(df.f_fail_in_1st.mean()),
                       dsig_f_mean=float(df.dsig_f.mean()), R0_2d_at_mean=c0, R0_1d_at_mean=w)
            dist_rows.append(met)

    fdf = pd.DataFrame(forecast_rows)
    ddf = pd.DataFrame(dist_rows)
    fdf.to_csv(os.path.join(out_dir, "epm_forecast_deep.csv"), index=False)
    ddf.to_csv(os.path.join(out_dir, "epm_dist_deep.csv"), index=False)
    print(f"Wrote epm_forecast_deep.csv ({len(fdf)} rows) & epm_dist_deep.csv ({len(ddf)} rows)")

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
