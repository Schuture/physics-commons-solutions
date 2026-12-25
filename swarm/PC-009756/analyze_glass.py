#!/usr/bin/env python3
"""
Comprehensive analysis of 2D Ozawa-Berthier-Biroli-Tarjus swap-equilibrated glass:
  (a) Individual-specimen forecasting of brittle failure strain gam_f (and sensitivity
      to gam_peak, gam_drop05, gam_dg01) using strict 5-fold CV (zero leakage):
        - unloaded bulk (e0, P0, sig0, GB0, G0)
        - exact Hessian soft modes & cubic fold thresholds (analyze_glass_modes.py)
        - coarse-grained structural/stress/modulus heterogeneity & strip extrema
        - Patinet frozen-matrix local yield strain map (pat_min, pat_mean, pat_std, pat_q10)
        - early-loading observables strictly conditioned on unfailed specimens at gam_obs
        - Makinen et al. (arXiv:2507.04271) plastic-strain growth fit gam_p = A gam^alpha exp(gam/gam0)
        - Fu et al. (arXiv:2606.08540) screening parameter kappa_e^2 at first event vs band
  (b) Distributional prediction P(gam_f | Tini, L) across annealing levels and sizes L
      using Patinet local yield strain distribution -> WL EVT & PF Eqs. (28)+(33),
      cubic-fold EVT, and leave-one-Tini-out Weibull/Gaussian bulk-property regression.
"""
import glob, os, sys
import numpy as np
import pandas as pd
from scipy import stats, optimize
from sklearn.linear_model import Ridge, LinearRegression
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from pf_theory import eshelby_1d_kernel, pf_r_curve, pf_cdf_from_r, eval_distribution_metrics
from analyze_epm_deep import cv_forecast_full, crps_point

def extract_early_features(traj_df, summary_df, gam_obs_list=(0.02, 0.03, 0.04, 0.05)):
    """Extract strictly causal early-loading features up to gam_obs for each sample."""
    rows = []
    # Map G0 and sig0
    g0_map = dict(zip(summary_df['sample'], summary_df['G0']))
    s0_map = dict(zip(summary_df['sample'], summary_df['sig0']))
    for sid, grp in traj_df.groupby('sample'):
        g = grp['gam'].values
        sig = grp['sig'].values
        ds = grp['dsig_drop'].values
        d2m = grp['d2max'].values
        npl = grp['nplast'].values
        G0 = g0_map.get(sid, np.nan)
        sig0 = s0_map.get(sid, 0.0)
        # Plastic strain: gam_p = gam - (sig - sig0) / G0
        gp = np.maximum(g - (sig - sig0) / max(G0, 1e-6), 0.0)
        rec = {'sample': int(sid)}
        for go in gam_obs_list:
            m = g <= go + 1e-9
            if m.sum() < 5:
                continue
            gg, sg, gpg, dsg, d2g, nplg = g[m], sig[m], gp[m], ds[m], d2m[m], npl[m]
            pref = f'e{int(round(go*100)):02d}'
            rec[f'{pref}_gp'] = float(gpg[-1])
            rec[f'{pref}_sig'] = float(sg[-1])
            # Tangent modulus over last 0.005 strain
            tail = gg >= go - 0.006
            if tail.sum() >= 3:
                slope = np.polyfit(gg[tail], sg[tail], 1)[0]
                rec[f'{pref}_Gtan_ratio'] = float(slope / max(G0, 1e-6))
            else:
                rec[f'{pref}_Gtan_ratio'] = np.nan
            rec[f'{pref}_n_ev1e4'] = int(np.sum(dsg > 1e-4))
            rec[f'{pref}_n_ev1e3'] = int(np.sum(dsg > 1e-3))
            rec[f'{pref}_sum_drop'] = float(np.sum(np.maximum(dsg, 0.0)))
            rec[f'{pref}_max_drop'] = float(np.max(dsg))
            rec[f'{pref}_max_d2'] = float(np.max(d2g))
            rec[f'{pref}_sum_npl'] = int(np.sum(nplg))
            # Makinen et al. (arXiv:2507.04271) MAP fit: gp = A * g^alpha * exp(g / g0) -> predict peak where dgp/dg = 1
            pos = (gg > 0.003) & (gpg > 1e-5)
            gam_y_hat = np.nan
            alpha_hat = np.nan
            g0_hat = np.nan
            if pos.sum() >= 8:
                lg = np.log(gg[pos])
                lgp = np.log(gpg[pos])
                gpos = gg[pos]
                def loss(p):
                    logA, alpha, inv_g0 = p
                    pred = logA + alpha * lg + inv_g0 * gpos
                    # Weak prior matching Makinen: alpha in [1,2], inv_g0 >= 0
                    pen = 0.05 * ((alpha - 1.3)**2) + 1e-4 * (inv_g0**2)
                    return float(np.mean((lgp - pred)**2) + pen)
                bnds = [(-15, 5), (1.0, 2.0), (0.0, 120.0)]
                res = optimize.minimize(loss, [-3.0, 1.2, 20.0], bounds=bnds, method='L-BFGS-B')
                logA, alpha, inv_g0 = res.x
                alpha_hat = float(alpha)
                g0_hat = float(1.0 / inv_g0) if inv_g0 > 1e-3 else np.inf
                # Solve dgp/dg = A * g^(alpha-1) * exp(inv_g0*g) * (alpha + inv_g0*g) = 1
                A = np.exp(logA)
                def dgp(x): return A * (x**(alpha - 1.0)) * np.exp(np.clip(inv_g0 * x, 0, 50)) * (alpha + inv_g0 * x) - 1.0
                try:
                    if dgp(1e-4) < 0 and dgp(0.5) > 0:
                        gam_y_hat = float(optimize.brentq(dgp, 1e-4, 0.5))
                except Exception:
                    gam_y_hat = np.nan
            rec[f'{pref}_mak_gy'] = gam_y_hat
            rec[f'{pref}_mak_alpha'] = alpha_hat
            rec[f'{pref}_mak_g0'] = g0_hat
        rows.append(rec)
    return pd.DataFrame(rows)

def load_glass_dataset(prefix):
    s = pd.read_csv(f"{prefix}_summary.csv")
    t = pd.read_csv(f"{prefix}_traj.csv")
    # Clean missing sentinels
    for col in ['gam_f', 'gam_first_ev', 'gam_drop03', 'gam_drop05', 'gam_dg01', 'pat_min']:
        if col in s.columns:
            s[col] = s[col].replace(-1.0, np.nan)
    early = extract_early_features(t, s)
    df = s.merge(early, on='sample', how='left')
    mpath = f"{prefix}_modes.csv"
    if os.path.exists(mpath):
        mdf = pd.read_csv(mpath)
        df = df.merge(mdf, on='sample', how='left')
    pat = None
    ppath = f"{prefix}_patinet.csv"
    if os.path.exists(ppath) and os.path.getsize(ppath) > 0:
        pat = pd.read_csv(ppath)
    return df, pat, t

def main(data_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    sum_files = sorted(glob.glob(os.path.join(data_dir, "glass_*_summary.csv")))
    print(f"Found {len(sum_files)} glass datasets in {data_dir}")
    if not sum_files:
        return

    E1d = eshelby_1d_kernel(512)
    datasets = []
    f_rows = []
    d_rows = []
    summary_stats = []

    for sf in sum_files:
        prefix = sf.replace("_summary.csv", "")
        tag = os.path.basename(prefix)
        df, pat, traj = load_glass_dataset(prefix)
        N = int(df.N.iloc[0]); Tini = float(df.Tini.iloc[0]); L = np.sqrt(N)
        # Filter invalid? Report counts!
        valid_f = df['gam_f'].notna()
        brittle_frac = float((df['dsig_f'] >= 0.03).mean())
        summary_stats.append(dict(
            tag=tag, N=N, L=L, Tini=Tini, n=len(df), n_valid_f=int(valid_f.sum()),
            e0_mean=float(df.e0.mean()), e0_std=float(df.e0.std()),
            G0_mean=float(df.G0.mean()), G0_std=float(df.G0.std()),
            gam_f_mean=float(df.gam_f.mean()), gam_f_std=float(df.gam_f.std()),
            gam_pk_mean=float(df.gam_peak.mean()), gam_pk_std=float(df.gam_peak.std()),
            dsig_f_mean=float(df.dsig_f.mean()), dsig_f_std=float(df.dsig_f.std()),
            vary_f_mean=float(df.vary_f.mean()), varx_f_mean=float(df.varx_f.mean()),
            sfrac_f_mean=float(df.sfrac_f.mean()), pr_f_mean=float(df.pr_f.mean()),
            gam_first_mean=float(df.gam_first_ev.mean()),
            brittle_frac=brittle_frac,
            pat_mean=float(pat.gam_y.mean()) if pat is not None else np.nan,
            pat_std=float(pat.gam_y.std()) if pat is not None else np.nan,
            kap2_drop_med=float(df.kap2_drop_core.median()) if 'kap2_drop_core' in df else np.nan,
            kap2_first_med=float(df.kap2_first_core.median()) if 'kap2_first_core' in df else np.nan,
        ))
        # Save merged per-sample table
        df.to_csv(os.path.join(out_dir, f"{tag}_merged.csv"), index=False)

        if len(df) >= 25 and valid_f.sum() >= 25:
            datasets.append(dict(tag=tag, N=N, L=L, Tini=Tini, df=df, pat=pat))
            # Feature sets for individual-specimen forecasting
            bulk_cols = ['e0', 'P0', 'sig0', 'GB0', 'G0']
            mode_cols = [c for c in ['lam_1','lam_2','pr_1','pr_min','n_qlm','qlm_lam_min',
                                     'qlm_dU_min','dU_min','gam_fold_min','gam_lin_min','dlam_dg_min','xi_1','k3_1'] if c in df.columns]
            cg_cols = [c for c in df.columns if c.startswith('cg_') or c in ['z_mean','z_std','psi6_mean','psi6_std','asym_mean','asym_std']]
            pat_cols = [c for c in ['pat_min','pat_mean','pat_std','pat_q10'] if c in df.columns and df[c].notna().sum() >= 20]

            sets = [('bulk_unloaded', bulk_cols)]
            if mode_cols:
                sets.append(('soft_modes_only', mode_cols))
                sets.append(('lam_1_only', ['lam_1']))
                sets.append(('gam_fold_min_only', ['gam_fold_min']))
            if cg_cols:
                sets.append(('local_fields_only', cg_cols))
            if pat_cols:
                sets.append(('patinet_only', pat_cols))
                sets.append(('patinet_min_only', ['pat_min']))
            if mode_cols and cg_cols:
                sets.append(('all_unloaded', bulk_cols + mode_cols + cg_cols + pat_cols))

            for target in ['gam_f', 'gam_peak']:
                for mname, cols in sets:
                    r = cv_forecast_full(df, cols, target=target, model_kind='linear')
                    if r:
                        r.update(tag=tag, N=N, Tini=Tini, target=target, model=mname, kind='unloaded')
                        f_rows.append(r)
                # Nonlinear check on all_unloaded
                if mode_cols and cg_cols:
                    r = cv_forecast_full(df, bulk_cols + mode_cols + cg_cols + pat_cols, target=target, model_kind='hgbr')
                    if r:
                        r.update(tag=tag, N=N, Tini=Tini, target=target, model='all_unloaded_hgbr', kind='unloaded')
                        f_rows.append(r)

            # Causal early-loading forecasts strictly conditioned on unfailed specimens (gam_f > gam_obs)
            for go in (0.02, 0.03, 0.04, 0.05):
                pref = f'e{int(round(go*100)):02d}'
                sub = df[(df.gam_f > go) & df[f'{pref}_gp'].notna()].copy()
                if len(sub) < 25:
                    continue
                ecols = [f'{pref}_gp', f'{pref}_sig', f'{pref}_Gtan_ratio', f'{pref}_n_ev1e4',
                         f'{pref}_sum_drop', f'{pref}_max_drop', f'{pref}_max_d2', f'{pref}_sum_npl']
                for mname, cols in [(f'early_{pref}', ecols),
                                    (f'early_{pref}+bulk', bulk_cols + ecols),
                                    (f'makinen_{pref}', [f'{pref}_mak_gy'])]:
                    r = cv_forecast_full(sub, cols, target='gam_f', model_kind='linear')
                    if r:
                        r.update(tag=tag, N=N, Tini=Tini, target='gam_f', model=mname, kind='early_cond')
                        f_rows.append(r)
                # Also direct raw Spearman of mak_gy vs gam_f
                if f'{pref}_mak_gy' in sub.columns:
                    mk = sub[f'{pref}_mak_gy'].notna() & sub['gam_f'].notna()
                    if mk.sum() >= 20:
                        rho_m = stats.spearmanr(sub.loc[mk, f'{pref}_mak_gy'], sub.loc[mk, 'gam_f'])
                        f_rows.append(dict(tag=tag, N=N, Tini=Tini, target='gam_f',
                                           model=f'makinen_{pref}_raw_corr', kind='early_raw',
                                           n=int(mk.sum()), r2=np.nan, rho=float(rho_m.statistic),
                                           rho_p=float(rho_m.pvalue), crps_skill=np.nan, d_nll=np.nan))

            # Screening kappa_e^2 at first microplastic event vs gam_f
            if 'kap2_first_core' in df.columns and df['kap2_first_core'].notna().sum() >= 25:
                r = cv_forecast_full(df[df['kap2_first_core'].notna()], ['kap2_first_core', 'gam_first_ev', 'dsig_first_ev'],
                                     target='gam_f', model_kind='linear')
                if r:
                    r.update(tag=tag, N=N, Tini=Tini, target='gam_f', model='first_event+kappa', kind='early_raw')
                    f_rows.append(r)

            # In-sample distribution references + Patinet WL / PF theories
            y = df['gam_f'].dropna().values.astype(float)
            grid = np.linspace(0.0, max(0.16, y.max() + 0.04), 2001)
            for fname, dist_obj in [('Weibull_insample', stats.weibull_min), ('Gauss_insample', stats.norm),
                                    ('GumbelMin_insample', stats.gumbel_l)]:
                params = dist_obj.fit(y)
                met = eval_distribution_metrics(y, grid, dist_obj.cdf(grid, *params))
                met.update(tag=tag, N=N, Tini=Tini, model=fname, n=len(y))
                d_rows.append(met)

            if pat is not None and len(pat) >= 50:
                gy_p = pat.gam_y.values
                gy_p_unc = gy_p[gy_p < 0.249]
                if len(gy_p_unc) >= 30:
                    # Fit Weibull to unloaded local yield strain distribution (standard Patinet/Barbot form!)
                    # Use censored MLE or uncensored Weibull on full distribution? Use uncensored fit on gy_p
                    # (note censored frac at 0.25) -> fit Weibull on gy_p_unc or KDE!
                    wsh, _, wsc = stats.weibull_min.fit(gy_p, floc=0.0)
                    cdf_p = lambda x, sh=wsh, sc=wsc: stats.weibull_min.cdf(x, sh, loc=0.0, scale=sc)
                    pdf_p = lambda x, sh=wsh, sc=wsc: stats.weibull_min.pdf(x, sh, loc=0.0, scale=sc)
                    M_eff = N / (np.pi * 4.0**2)  # V / (pi R_p^2), zero free params!
                    cdf_wl, _ = pf_cdf_from_r(grid, pdf_p, np.ones_like(grid), M_eff)
                    met = eval_distribution_metrics(y, grid, cdf_wl)
                    met.update(tag=tag, N=N, Tini=Tini, model='Patinet_WL_0param', n=len(y))
                    d_rows.append(met)
                    r_pf = pf_r_curve(grid, cdf_p, E1d, N_events=16, M_neigh=2, conditional=True)
                    cdf_pf, _ = pf_cdf_from_r(grid, pdf_p, r_pf, M_eff)
                    met = eval_distribution_metrics(y, grid, cdf_pf)
                    met.update(tag=tag, N=N, Tini=Tini, model='Patinet_PF_0param', n=len(y))
                    d_rows.append(met)

    # Leave-one-Tini-out distribution forecasting at controlled N=1024!
    n1024 = sorted([d for d in datasets if d['N'] == 1024], key=lambda d: d['Tini'])
    if len(n1024) >= 3:
        for i, test_d in enumerate(n1024):
            tr = [d for j, d in enumerate(n1024) if j != i]
            # Train Gaussian (mu, log_sd) = linear function of mean unloaded e0
            e0_tr = np.array([d['df'].e0.mean() for d in tr])
            mu_tr = np.array([d['df'].gam_f.dropna().mean() for d in tr])
            sd_tr = np.array([d['df'].gam_f.dropna().std(ddof=1) for d in tr])
            p_mu = np.polyfit(e0_tr, mu_tr, 1)
            p_sd = np.polyfit(e0_tr, np.log(np.maximum(sd_tr, 1e-5)), 1)
            e0_te = test_d['df'].e0.mean()
            mu_p = float(np.polyval(p_mu, e0_te))
            sd_p = float(np.exp(np.polyval(p_sd, e0_te)))
            y_te = test_d['df'].gam_f.dropna().values
            grid = np.linspace(0.0, max(0.16, y_te.max() + 0.04), 2001)
            met = eval_distribution_metrics(y_te, grid, stats.norm.cdf(grid, mu_p, sd_p))
            met.update(tag=test_d['tag'], N=1024, Tini=test_d['Tini'], model='Gauss_from_e0_LOTO', n=len(y_te))
            d_rows.append(met)

            # Pooled training null (ignoring annealing!)
            y_pool = np.concatenate([d['df'].gam_f.dropna().values for d in tr])
            met = eval_distribution_metrics(y_te, grid, stats.norm.cdf(grid, y_pool.mean(), y_pool.std(ddof=1)))
            met.update(tag=test_d['tag'], N=1024, Tini=test_d['Tini'], model='Null_pooled_LOTO', n=len(y_te))
            d_rows.append(met)

            # Also LO-Tini-O scaled Patinet WL: fit single geometric factor c_geo on training Tini, predict test Tini!
            if all(d['pat'] is not None for d in tr) and test_d['pat'] is not None:
                def pat_nll(params):
                    c_geo, logM = params
                    M = np.exp(logM)
                    tot = 0.0
                    for d in tr:
                        wsh, _, wsc = stats.weibull_min.fit(d['pat'].gam_y.values, floc=0.0)
                        sc_e = c_geo * wsc
                        g = np.linspace(0.0, 0.20, 1001)
                        pdf_p = stats.weibull_min.pdf(g, wsh, loc=0.0, scale=sc_e)
                        cdf_wl, _ = pf_cdf_from_r(g, lambda x, g=g, p=pdf_p: np.interp(x, g, p, left=0, right=0), np.ones_like(g), M)
                        pv = np.maximum(np.interp(d['df'].gam_f.dropna().values, g, np.gradient(cdf_wl, g), left=0, right=0), 1e-12)
                        tot += -np.mean(np.log(pv))
                    return tot / len(tr)
                res = optimize.minimize(pat_nll, [0.45, np.log(20.0)], method='Nelder-Mead', options={'maxiter': 150})
                c_geo, logM = res.x
                wsh, _, wsc = stats.weibull_min.fit(test_d['pat'].gam_y.values, floc=0.0)
                pdf_p = stats.weibull_min.pdf(grid, wsh, loc=0.0, scale=c_geo * wsc)
                cdf_wl, _ = pf_cdf_from_r(grid, lambda x, g=grid, p=pdf_p: np.interp(x, g, p, left=0, right=0), np.ones_like(grid), np.exp(logM))
                met = eval_distribution_metrics(y_te, grid, cdf_wl)
                met.update(tag=test_d['tag'], N=1024, Tini=test_d['Tini'], model='Patinet_WL_scaled_LOTO', n=len(y_te))
                d_rows.append(met)

    pd.DataFrame(summary_stats).to_csv(os.path.join(out_dir, "glass_summary_stats.csv"), index=False)
    pd.DataFrame(f_rows).to_csv(os.path.join(out_dir, "glass_forecast_metrics.csv"), index=False)
    pd.DataFrame(d_rows).to_csv(os.path.join(out_dir, "glass_dist_metrics.csv"), index=False)
    print(f"Wrote glass_summary_stats.csv, glass_forecast_metrics.csv ({len(f_rows)}), glass_dist_metrics.csv ({len(d_rows)})")

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
