#!/usr/bin/env python3
"""
Part I of PC-004785 (Complete, Converged Errors-in-Variables, Split-Catalog IV,
Hierarchical Latent-Variable MLE, HSP Radio-vs-Gamma Doppler Decoupling Energetics,
Beaming-Free Anchors, Redshift-Imputation Sensitivity, & Synthetic Recovery Benchmark).

Runs strictly single-threaded (<15 s). Uses only local CSVs in submission/PC-004785/data/.
"""
import json, os, sys, time
import numpy as np
import pandas as pd
from scipy import stats, optimize

ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

def ols_stats(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    n = len(x)
    if n < 5:
        return dict(n=int(n), slope=None, se=None, r=None, p=None)
    res = stats.linregress(x, y)
    return dict(n=int(n), slope=float(res.slope), se=float(res.stderr),
                r=float(res.rvalue), p=float(res.pvalue))

def iv_debeam(x_obs, y_obs, d1, d2, p_y, p_x=1.0, sig_phys=0.0, n_boot=4000, seed=42):
    """
    Split-catalog Instrumental-Variables (IV) cross-de-beaming estimator.
    Model:
      x_obs = x' + p_x * d,   y_obs = y' + p_y * d
      d1 = d + eta1,          d2 = d + eta2,   Cov(eta1, eta2) = sig_phys^2
    Exact unbiased moment identities:
      Cov(x', y') = 0.5 * [Cov(x - p_x d1, y - p_y d2) + Cov(x - p_x d2, y - p_y d1)] - p_x p_y sig_phys^2
      Var(x')     = Cov(x - p_x d1, x - p_x d2) - p_x^2 sig_phys^2
      Var(y')     = Cov(y - p_y d1, y - p_y d2) - p_y^2 sig_phys^2
      Var(d)      = Cov(d1, d2) - sig_phys^2
    """
    m = np.isfinite(x_obs) & np.isfinite(y_obs) & np.isfinite(d1) & np.isfinite(d2)
    x, y, d1, d2 = x_obs[m], y_obs[m], d1[m], d2[m]
    n = len(x)

    def eval_once(xa, ya, d1a, d2a):
        x1, x2 = xa - p_x * d1a, xa - p_x * d2a
        y1, y2 = ya - p_y * d1a, ya - p_y * d2a
        c_obs = np.cov(xa, ya, ddof=1)[0, 1]
        vx_o, vy_o = np.var(xa, ddof=1), np.var(ya, ddof=1)
        c_n1 = np.cov(x1, y1, ddof=1)[0, 1]
        vx_n1, vy_n1 = np.var(x1, ddof=1), np.var(y1, ddof=1)
        c_n2 = np.cov(x2, y2, ddof=1)[0, 1]
        vx_n2, vy_n2 = np.var(x2, ddof=1), np.var(y2, ddof=1)

        c12 = np.cov(x1, y2, ddof=1)[0, 1] - p_x * p_y * sig_phys**2
        c21 = np.cov(x2, y1, ddof=1)[0, 1] - p_x * p_y * sig_phys**2
        c_iv = 0.5 * (c12 + c21)
        vx_iv = np.cov(x1, x2, ddof=1)[0, 1] - (p_x**2) * sig_phys**2
        vy_iv = np.cov(y1, y2, ddof=1)[0, 1] - (p_y**2) * sig_phys**2

        c_d12 = np.cov(d1a, d2a, ddof=1)[0, 1]
        sd_sq = c_d12 - sig_phys**2
        se1_sq = np.var(d1a, ddof=1) - c_d12 + sig_phys**2
        se2_sq = np.var(d2a, ddof=1) - c_d12 + sig_phys**2

        b_yx_iv = c_iv / vx_iv if vx_iv > 0.02 else np.nan
        b_xy_iv = c_iv / vy_iv if vy_iv > 0.02 else np.nan
        r_iv = c_iv / np.sqrt(vx_iv * vy_iv) if (vx_iv > 0.02 and vy_iv > 0.02) else np.nan
        b12 = c12 / vx_iv if vx_iv > 0.02 else np.nan
        b21 = c21 / vx_iv if vx_iv > 0.02 else np.nan
        return np.array([
            c_obs / vx_o, c_obs / np.sqrt(vx_o * vy_o),
            c_n1 / vx_n1, c_n1 / np.sqrt(vx_n1 * vy_n1),
            c_n2 / vx_n2, c_n2 / np.sqrt(vx_n2 * vy_n2),
            b12, b21, b_yx_iv, b_xy_iv, r_iv, c_iv, vx_iv, vy_iv, sd_sq, se1_sq, se2_sq
        ])

    pt = eval_once(x, y, d1, d2)
    rng = np.random.default_rng(seed)
    boots = np.empty((n_boot, len(pt)))
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boots[b] = eval_once(x[idx], y[idx], d1[idx], d2[idx])

    keys = [
        'b_obs', 'r_obs', 'b_n1', 'r_n1', 'b_n2', 'r_n2',
        'b_12', 'b_21', 'b_yx_iv', 'b_xy_iv', 'r_iv',
        'cov_iv', 'vx_iv', 'vy_iv', 'sd_sq', 'se1_sq', 'se2_sq'
    ]
    out = dict(n=int(n), p_x=float(p_x), p_y=float(p_y), sig_phys=float(sig_phys), n_boot=int(n_boot))
    for k, val, col in zip(keys, pt, boots.T):
        fin = col[np.isfinite(col)]
        out[k] = float(val) if np.isfinite(val) else None
        out[k + '_se'] = float(np.std(fin, ddof=1)) if len(fin) > 20 else None
        out[k + '_p16'] = float(np.percentile(fin, 16)) if len(fin) > 20 else None
        out[k + '_p84'] = float(np.percentile(fin, 84)) if len(fin) > 20 else None
        out[k + '_p025'] = float(np.percentile(fin, 2.5)) if len(fin) > 20 else None
        out[k + '_p975'] = float(np.percentile(fin, 97.5)) if len(fin) > 20 else None
    return out

def hierarchical_mle_latent(x_obs, y_obs, d1, d2, p_y, p_x=1.0, sig_phys=0.0, n_boot=400, seed=77):
    """
    Multivariate Normal Latent-Variable MLE enforcing strict PSD covariance Sigma_z of (x', y', d)
    with bootstrap 68% and 95% confidence intervals (immune to boundary Hessian singularities!).
    """
    m = np.isfinite(x_obs) & np.isfinite(y_obs) & np.isfinite(d1) & np.isfinite(d2)
    W = np.column_stack([x_obs[m], y_obs[m], d1[m], d2[m]])
    n = len(W)
    A = np.array([[1.0, 0.0, p_x], [0.0, 1.0, p_y], [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]])
    E_phys = np.zeros((4, 4)); E_phys[2:, 2:] = sig_phys**2

    def fit_S(S_emp, th_init=None):
        def unpack(th):
            l00, l11, l22 = np.exp(np.clip(th[0], -5, 3)), np.exp(np.clip(th[1], -5, 3)), np.exp(np.clip(th[2], -5, 3))
            L = np.array([[l00, 0.0, 0.0], [th[3], l11, 0.0], [th[4], th[5], l22]])
            Sz = L @ L.T
            se1 = np.exp(np.clip(th[6], -5, 2))
            se2 = np.exp(np.clip(th[7], -5, 2))
            Sw = A @ Sz @ A.T + np.diag([0.0, 0.0, se1**2, se2**2]) + E_phys
            return Sz, Sw, se1, se2

        def nll(th):
            _, Sw, _, _ = unpack(th)
            sign, ld = np.linalg.slogdet(Sw)
            if sign <= 0 or not np.isfinite(ld): return 1e12
            try:
                tr = np.trace(np.linalg.solve(Sw, S_emp))
            except np.linalg.LinAlgError:
                return 1e12
            return 0.5 * n * (ld + tr + 4.0 * np.log(2.0 * np.pi))

        if th_init is None:
            th_init = np.array([np.log(0.6), np.log(0.8), np.log(0.25), 0.0, 0.0, 0.0, np.log(0.35), np.log(0.35)])
            res = optimize.minimize(nll, th_init, method='BFGS', options={'gtol': 1e-6, 'maxiter': 150})
        else:
            res = optimize.minimize(nll, th_init, method='BFGS', options={'gtol': 1e-4, 'maxiter': 35})
        Sz, Sw, se1, se2 = unpack(res.x)
        _, ld_emp = np.linalg.slogdet(S_emp)
        nll_sat = 0.5 * n * (ld_emp + 4.0 + 4.0 * np.log(2.0 * np.pi))
        chi2 = max(2.0 * (res.fun - nll_sat), 0.0)
        b_yx = Sz[0, 1] / Sz[0, 0]
        b_xy = Sz[0, 1] / Sz[1, 1]
        r_int = Sz[0, 1] / np.sqrt(Sz[0, 0] * Sz[1, 1])
        return res.x, np.array([b_yx, b_xy, r_int, np.sqrt(Sz[2,2]), np.sqrt(se1**2+sig_phys**2), np.sqrt(se2**2+sig_phys**2), chi2])

    Wc = W - W.mean(axis=0)
    S0 = (Wc.T @ Wc) / n
    best_th, best_v = None, None
    for init_r in [-0.3, 0.0, +0.3]:
        th_try = np.array([np.log(0.6), np.log(0.8), np.log(0.25), init_r, 0.0, 0.0, np.log(0.35), np.log(0.35)])
        th, v = fit_S(S0, th_try)
        if best_v is None or v[6] < best_v[6]:
            best_th, best_v = th, v

    rng = np.random.default_rng(seed)
    bv = np.empty((n_boot, 7))
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        Wb = W[idx]
        Wbc = Wb - Wb.mean(axis=0)
        Sb = (Wbc.T @ Wbc) / n
        _, bv[b] = fit_S(Sb, best_th)

    keys = ['b_yx', 'b_xy', 'r_int', 'sig_d', 'sig_e1', 'sig_e2', 'chi2_gof']
    out = dict(n=int(n), p_x=float(p_x), p_y=float(p_y), sig_phys=float(sig_phys),
               p_gof=float(1.0 - stats.chi2.cdf(best_v[6], df=2)))
    for k, val, col in zip(keys, best_v, bv.T):
        out[k] = float(val)
        out[k + '_se'] = float(np.std(col, ddof=1))
        out[k + '_p16'] = float(np.percentile(col, 16))
        out[k + '_p84'] = float(np.percentile(col, 84))
        out[k + '_p025'] = float(np.percentile(col, 2.5))
        out[k + '_p975'] = float(np.percentile(col, 97.5))
    return out

def main():
    t0 = time.time()
    df = pd.read_csv(os.path.join(ROOT, 'data', '4lac_dr3_master.csv'))
    f17 = pd.read_csv(os.path.join(ROOT, 'data', 'fan17_benchmark.csv'))
    blz = df[df['cls'].isin(['fsrq', 'bll'])].copy()
    blz['log_d1'] = np.log10(blz['delta_mojave'])
    blz['log_d2'] = np.log10(blz['delta_ovro'])
    blz['log_G1'] = np.log10(blz['gamma_mojave'])
    trip = blz[blz['has_mojave'] & blz['has_ovro']].copy()

    out_all = {}

    # 1. Fan+2017 Benchmark Reproduction
    for c in ['z','lognu','logLp','logLG','delta','lognu(i)','logdelta']:
        f17[c] = pd.to_numeric(f17[c], errors='coerce')
    nu_i = f17['lognu'] - f17['logdelta']
    out_all['fan17_benchmark'] = {
        'obs_Lp_nu': ols_stats(f17['lognu'], f17['logLp']),
        'obs_LG_nu': ols_stats(f17['lognu'], f17['logLG']),
        'naive3_Lp_nu': ols_stats(nu_i, f17['logLp'] - 3.0*f17['logdelta']),
        'naive4_Lp_nu': ols_stats(nu_i, f17['logLp'] - 4.0*f17['logdelta']),
        'naive3_LG_nu': ols_stats(nu_i, f17['logLG'] - 3.0*f17['logdelta']),
        'naive4_LG_nu': ols_stats(nu_i, f17['logLG'] - 4.0*f17['logdelta']),
    }

    # 2. Full 4LAC-DR3 Observed + Redshift Imputation Sensitivity for Missing-z BL Lacs (N=383)
    bll = blz[blz['cls'] == 'bll'].copy()
    z_imp_results = {}
    z_imp_results['z_known_only'] = {
        'Lsyn_vs_nu': ols_stats(bll['log_nu_syn_rest'], bll['log_Lsyn_peak']),
        'Lgam_vs_nu': ols_stats(bll['log_nu_syn_rest'], bll['log_Lgamma']),
    }
    # Flat LCDM dL lookup for imputation
    from build_dataset import lum_dist_cm
    for z_fill in [0.3, 0.5, 0.8, 1.2]:
        z_arr = np.where(np.isfinite(bll['Redshift']), bll['Redshift'], z_fill)
        dL = lum_dist_cm(z_arr)
        f4p = 4.0 * np.pi * dL**2
        nu_r = bll['log_nu_syn_obs'] + np.log10(1.0 + z_arr)
        Ls = np.log10(f4p * bll['nuFnu_syn'])
        Lg = np.log10(f4p * bll['Energy_Flux100'] * (1.0 + z_arr)**(bll['PL_Index'] - 2.0))
        z_imp_results[f'z_imp_{z_fill:.1f}'] = {
            'Lsyn_vs_nu': ols_stats(nu_r, Ls),
            'Lgam_vs_nu': ols_stats(nu_r, Lg),
        }
    out_all['bll_z_imputation'] = z_imp_results
    print("=== BL Lac Redshift-Imputation Sensitivity (all 1,125 BL Lacs vs 693 z-known) ===")
    for k, v in z_imp_results.items():
        print(f"  {k:14s}: Lsyn~nu b={v['Lsyn_vs_nu']['slope']:+.3f}±{v['Lsyn_vs_nu']['se']:.3f} (r={v['Lsyn_vs_nu']['r']:+.3f}, N={v['Lsyn_vs_nu']['n']}) | Lgam~nu b={v['Lgam_vs_nu']['slope']:+.3f}±{v['Lgam_vs_nu']['se']:.3f} (r={v['Lgam_vs_nu']['r']:+.3f})")

    # 3. Empirical Doppler Error Decomposition + Uncensored + Cross-Match Radius Sensitivity
    err_decomp = {}
    for label, sub in [
        ('all_15arcsec', trip),
        ('all_uncensored', trip[trip['mojave_l_delta'] != '>']),
        ('all_5arcsec', trip[(trip['mojave_sep_arcsec'] <= 5.0) & (trip['ovro_sep_arcsec'] <= 5.0)]),
        ('fsrq_all', trip[trip['cls']=='fsrq']),
        ('fsrq_uncensored', trip[(trip['cls']=='fsrq') & (trip['mojave_l_delta'] != '>')]),
        ('bll_all', trip[trip['cls']=='bll']),
        ('bll_uncensored', trip[(trip['cls']=='bll') & (trip['mojave_l_delta'] != '>')]),
    ]:
        d1, d2 = sub['log_d1'].values, sub['log_d2'].values
        v1, v2, c12 = np.var(d1, ddof=1), np.var(d2, ddof=1), np.cov(d1, d2, ddof=1)[0, 1]
        err_decomp[label] = dict(
            n=int(len(sub)), r12=float(c12/np.sqrt(v1*v2)),
            std_diff=float(np.std(d1-d2, ddof=1)),
            sig_d=float(np.sqrt(max(c12, 0.0))),
            sig_e1=float(np.sqrt(max(v1-c12, 0.0))),
            sig_e2=float(np.sqrt(max(v2-c12, 0.0))),
            noise_frac_d1=float(max(v1-c12,0.0)/v1),
            noise_frac_d2=float(max(v2-c12,0.0)/v2),
        )
    out_all['doppler_error_decomp'] = err_decomp

    # 4. Main Split-Catalog IV + Hierarchical Latent-Variable MLE (with sigma_phys sensitivity & rho_eta12 sweep)
    main_iv_mle = {}
    specs = [
        ('Lsyn_vs_nu_blob4',     'log_Lsyn_peak', 'log_nu_syn_rest', 4.0, 4.0, 4.0, 1.0),
        ('Lsyn_vs_nu_cont3',     'log_Lsyn_peak', 'log_nu_syn_rest', 3.0, 3.0, 3.0, 1.0),
        ('Lgam_vs_nu_blob4',     'log_Lgamma',    'log_nu_syn_rest', 4.0, 4.0, 4.0, 1.0),
        ('Lgam_vs_nu_EC6_SSC4',  'log_Lgamma',    'log_nu_syn_rest', 5.5, 6.0, 4.0, 1.0),
        ('Lic_vs_nu_EC6_SSC4',   'log_Lic_peak',  'log_nu_syn_rest', 5.5, 6.0, 4.0, 1.0),
        ('CD_vs_nu_EC2_SSC0',    'log_CD_obs',    'log_nu_syn_rest', 1.0, 2.0, 0.0, 1.0),
        ('CD_vs_nu_invar0',      'log_CD_obs',    'log_nu_syn_rest', 0.0, 0.0, 0.0, 1.0),
    ]
    for sname, ycol, xcol, p_a, p_f, p_b, px in specs:
        main_iv_mle[sname] = {}
        for cname, sub, py in [('ALL', trip, p_a), ('FSRQ', trip[trip['cls']=='fsrq'], p_f), ('BLL', trip[trip['cls']=='bll'], p_b)]:
            iv0 = iv_debeam(sub[xcol].values, sub[ycol].values, sub['log_d1'].values, sub['log_d2'].values, p_y=py, p_x=px, sig_phys=0.0, n_boot=4000)
            mle0 = hierarchical_mle_latent(sub[xcol].values, sub[ycol].values, sub['log_d1'].values, sub['log_d2'].values, p_y=py, p_x=px, sig_phys=0.0, n_boot=150)
            mle15 = hierarchical_mle_latent(sub[xcol].values, sub[ycol].values, sub['log_d1'].values, sub['log_d2'].values, p_y=py, p_x=px, sig_phys=0.15, n_boot=100)
            main_iv_mle[sname][cname] = dict(iv_s0=iv0, mle_s0=mle0, mle_s15=mle15)
        print(f"  done {sname} ({time.time()-t0:.1f}s)", flush=True)
    out_all['main_iv_mle'] = main_iv_mle

    # Sensitivity of FSRQ & BLL Lsyn_vs_nu_blob4 to:
    # (a) uncensored MOJAVE, (b) 5" match, (c) sigma_phys / rho_12 sweep, (d) N_boot convergence (500->2000->4000->16000)
    sens = {}
    for cl in ['fsrq', 'bll']:
        sub_all = trip[trip['cls']==cl]
        sub_unc = sub_all[sub_all['mojave_l_delta'] != '>']
        sub_5as = sub_all[(sub_all['mojave_sep_arcsec'] <= 5.0) & (sub_all['ovro_sep_arcsec'] <= 5.0)]
        sens[cl] = {
            'uncensored': iv_debeam(sub_unc['log_nu_syn_rest'].values, sub_unc['log_Lsyn_peak'].values, sub_unc['log_d1'].values, sub_unc['log_d2'].values, p_y=4.0, n_boot=4000),
            'match_5arcsec': iv_debeam(sub_5as['log_nu_syn_rest'].values, sub_5as['log_Lsyn_peak'].values, sub_5as['log_d1'].values, sub_5as['log_d2'].values, p_y=4.0, n_boot=4000),
            'rho_sweep': {},
            'boot_conv': {}
        }
        # Sweep residual MOJAVE-OVRO error correlation rho in {0, 0.1, 0.2, 0.3} (i.e. sig_phys^2 = rho * se1 * se2)
        se1_0 = err_decomp[f'{cl}_all']['sig_e1']
        se2_0 = err_decomp[f'{cl}_all']['sig_e2']
        for rho in [0.0, 0.1, 0.2, 0.3]:
            sph = np.sqrt(rho * se1_0 * se2_0)
            sens[cl]['rho_sweep'][f'rho_{rho:.1f}'] = iv_debeam(
                sub_all['log_nu_syn_rest'].values, sub_all['log_Lsyn_peak'].values,
                sub_all['log_d1'].values, sub_all['log_d2'].values, p_y=4.0, sig_phys=sph, n_boot=2000
            )
        for nb in [500, 2000, 4000, 16000]:
            r_b = iv_debeam(sub_all['log_nu_syn_rest'].values, sub_all['log_Lsyn_peak'].values,
                            sub_all['log_d1'].values, sub_all['log_d2'].values, p_y=4.0, n_boot=nb, seed=42+nb)
            sens[cl]['boot_conv'][str(nb)] = dict(b_yx=r_b['b_yx_iv'], se=r_b['b_yx_iv_se'], p16=r_b['b_yx_iv_p16'], p84=r_b['b_yx_iv_p84'])
    out_all['sensitivity'] = sens

    print("\n=== Bootstrap Convergence & Uncensored / 5-arcsec / rho Sensitivity (Lsyn vs nu_syn, blob p=4) ===")
    for cl in ['fsrq', 'bll']:
        print(f"  [{cl.upper()}]")
        for nb, r in sens[cl]['boot_conv'].items():
            print(f"    N_boot={int(nb):5d}: b_IV={r['b_yx']:+.4f}, SE={r['se']:.4f}, 68%=[{r['p16']:+.4f}, {r['p84']:+.4f}]")
        u = sens[cl]['uncensored']; m5 = sens[cl]['match_5arcsec']
        print(f"    Uncensored (N={u['n']}): b_IV={u['b_yx_iv']:+.3f} [{u['b_yx_iv_p16']:+.3f}, {u['b_yx_iv_p84']:+.3f}] | 5\" match (N={m5['n']}): b_IV={m5['b_yx_iv']:+.3f} [{m5['b_yx_iv_p16']:+.3f}, {m5['b_yx_iv_p84']:+.3f}]")
        for rk, rv in sens[cl]['rho_sweep'].items():
            print(f"    {rk} (sig_phys={rv['sig_phys']:.3f} dex): b_IV={rv['b_yx_iv']:+.3f} [{rv['b_yx_iv_p16']:+.3f}, {rv['b_yx_iv_p84']:+.3f}]")

    # 5. HSP BL Lac Radio-vs-Gamma Doppler Decoupling & Energetics Violation Test
    bll['log_Pkin'] = 0.64 * (bll['logLext_k21'] - 40.0) + 43.54
    bll['log_Lsyn_int4_d1'] = bll['log_Lsyn_peak'] - 4.0 * bll['log_d1']
    bll['log_Lsyn_int4_d2'] = bll['log_Lsyn_peak'] - 4.0 * bll['log_d2']
    bll['log_eff_d1'] = bll['log_Lsyn_int4_d1'] - bll['logLext_k21']
    bll['log_eff_d2'] = bll['log_Lsyn_int4_d2'] - bll['logLext_k21']
    # Total radiated synchrotron power (AGN frame):
    # (a) Approximate L_rad ~ L_iso / delta^2 (exact when theta ~ 1/Gamma => delta = Gamma)
    bll['log_Lrad_Pkin_d1'] = (bll['log_Lsyn_peak'] - 2.0 * bll['log_d1']) - bll['log_Pkin']
    bll['log_Lrad_Pkin_d2'] = (bll['log_Lsyn_peak'] - 2.0 * bll['log_d2']) - bll['log_Pkin']
    bll['log_LradTot_Pkin_d1'] = np.log10(10**bll['log_Lsyn_peak'] + 10**bll['log_Lic_peak']) - 2.0 * bll['log_d1'] - bll['log_Pkin']
    # (b) Exact one-sided AGN-frame radiative power P_rad = (4/3) * (Gamma^2 / delta^4) * L_iso (integrating delta^4 dOmega/(4pi) = Gamma^2(1+beta^2/3) ~ 4/3 Gamma^2)
    bll['log_PradSyn_exact_Pkin'] = np.log10(4.0 / 3.0) + 2.0 * bll['log_G1'] - 4.0 * bll['log_d1'] + bll['log_Lsyn_peak'] - bll['log_Pkin']
    bll['log_PradTot_exact_Pkin'] = np.log10(4.0 / 3.0) + 2.0 * bll['log_G1'] - 4.0 * bll['log_d1'] + np.log10(10**bll['log_Lsyn_peak'] + 10**bll['log_Lic_peak']) - bll['log_Pkin']

    hsp_diag = {'classes': {}, 'regressions': {}}
    for sc in ['LSP', 'ISP', 'HSP']:
        s = bll[bll['SED_class'] == sc]
        hsp_diag['classes'][sc] = {}
        for col in ['log_nu_syn_rest', 'logLext_k21', 'log_Pkin', 'log_Lsyn_peak', 'log_CD_obs',
                    'delta_mojave', 'delta_ovro', 'gamma_mojave', 'theta_mojave',
                    'log_Lsyn_int4_d1', 'log_eff_d1', 'log_eff_d2',
                    'log_Lrad_Pkin_d1', 'log_LradTot_Pkin_d1',
                    'log_PradSyn_exact_Pkin', 'log_PradTot_exact_Pkin']:
            v = s[col].dropna().values
            if len(v) > 0:
                hsp_diag['classes'][sc][col] = dict(n=int(len(v)), med=float(np.median(v)),
                                                    p25=float(np.percentile(v,25)), p75=float(np.percentile(v,75)))
    for col in ['log_d1', 'log_d2', 'log_G1', 'logLext_k21', 'log_eff_d1', 'log_eff_d2',
                'log_Lrad_Pkin_d1', 'log_Lrad_Pkin_d2', 'log_LradTot_Pkin_d1',
                'log_PradSyn_exact_Pkin', 'log_PradTot_exact_Pkin']:
        hsp_diag['regressions'][col] = ols_stats(bll['log_nu_syn_rest'], bll[col])

    # Compute exact required delta_syn / delta_radio ratio (HSP vs LSP) to preserve radiative efficiency
    d_eta_d1 = hsp_diag['classes']['HSP']['log_Lrad_Pkin_d1']['med'] - hsp_diag['classes']['LSP']['log_Lrad_Pkin_d1']['med']
    d_eta_tot = hsp_diag['classes']['HSP']['log_LradTot_Pkin_d1']['med'] - hsp_diag['classes']['LSP']['log_LradTot_Pkin_d1']['med']
    hsp_diag['implied_delta_ratio_HSP_over_LSP_syn'] = float(10.0**(0.5 * d_eta_d1))
    hsp_diag['implied_delta_ratio_HSP_over_LSP_tot'] = float(10.0**(0.5 * d_eta_tot))
    out_all['hsp_doppler_crisis'] = hsp_diag

    # Also record exact FSRQ correlations of log_d1 (MOJAVE) and log_d2 (OVRO) with L_syn and L_gamma (explains b_12/b_21 split & GOF)
    f_tr = blz[(blz['cls']=='fsrq') & np.isfinite(blz['log_d1']) & np.isfinite(blz['log_d2']) & np.isfinite(blz['log_nu_syn_rest']) & np.isfinite(blz['log_Lsyn_peak'])]
    out_all['fsrq_estimator_corr'] = {
        'n': int(len(f_tr)),
        'd1_vs_Lsyn': ols_stats(f_tr['log_d1'], f_tr['log_Lsyn_peak']),
        'd2_vs_Lsyn': ols_stats(f_tr['log_d2'], f_tr['log_Lsyn_peak']),
        'd1_vs_Lgam': ols_stats(f_tr['log_d1'], f_tr['log_Lgamma']),
        'd2_vs_Lgam': ols_stats(f_tr['log_d2'], f_tr['log_Lgamma']),
    }

    print("\n=== HSP BL Lac Doppler-Decoupling Energetics Violation ===")
    for sc in ['LSP', 'ISP', 'HSP']:
        c = hsp_diag['classes'][sc]
        print(f"  {sc}: med Lext={c['logLext_k21']['med']:.2f}, Pkin={c['log_Pkin']['med']:.2f}, d_MOJ={c['delta_mojave']['med']:.2f}, d_OVR={c['delta_ovro']['med']:.2f}, theta={c['theta_mojave']['med']:.1f}deg | log(L'syn/Lext)={c['log_eff_d1']['med']:+.2f}, Lrad_tot/Pkin(d^-2)={c['log_LradTot_Pkin_d1']['med']:+.2f} (N={c['log_LradTot_Pkin_d1']['n']}), exact 4/3 G^2/d^4={c['log_PradTot_exact_Pkin']['med']:+.2f} (N={c['log_PradTot_exact_Pkin']['n']})")
    print(f"  Required delta_syn/delta_R_15GHz boost in HSP vs LSP: {hsp_diag['implied_delta_ratio_HSP_over_LSP_syn']:.2f}x (syn), {hsp_diag['implied_delta_ratio_HSP_over_LSP_tot']:.2f}x (syn+IC)")

    # 6. Beaming-Free Anchors (L_ext, L_disk) + FSRQ Comoving CD_com = CD_obs*(Gamma/delta)^2
    fsrq = blz[blz['cls'] == 'fsrq'].copy()
    fsrq['log_CD_com'] = fsrq['log_CD_obs'] + 2.0 * np.log10(fsrq['gamma_mojave'] / fsrq['delta_mojave'])
    fsrq['log_CD_agn'] = fsrq['log_CD_obs'] - 2.0 * np.log10(fsrq['delta_mojave'])
    anchors = {}
    for cname, sub in [('ALL', blz), ('FSRQ', fsrq), ('BLL', bll)]:
        anchors[cname] = {
            'nu_rest_vs_Lext': ols_stats(sub['logLext_k21'], sub['log_nu_syn_rest']),
            'nu_int_MOJ_vs_Lext': ols_stats(sub['logLext_k21'], sub['log_nu_syn_rest'] - sub['log_d1']),
            'nu_int_OVR_vs_Lext': ols_stats(sub['logLext_k21'], sub['log_nu_syn_rest'] - sub['log_d2']),
            'CD_obs_vs_Lext': ols_stats(sub['logLext_k21'], sub['log_CD_obs']),
            'nu_rest_vs_Ldisk': ols_stats(sub['logLd_p21'].where(sub['logLd_p21']>35), sub['log_nu_syn_rest']),
            'CD_obs_vs_Ldisk': ols_stats(sub['logLd_p21'].where(sub['logLd_p21']>35), sub['log_CD_obs']),
        }
        if cname == 'FSRQ':
            anchors[cname]['Gamma_vs_Lext'] = ols_stats(sub['logLext_k21'], sub['log_G1'])
            anchors[cname]['Gamma_vs_Ldisk'] = ols_stats(sub['logLd_p21'].where(sub['logLd_p21']>35), sub['log_G1'])
            anchors[cname]['CD_com_vs_Lext'] = ols_stats(sub['logLext_k21'], sub['log_CD_com'])
            anchors[cname]['CD_agn_vs_Lext'] = ols_stats(sub['logLext_k21'], sub['log_CD_agn'])
            anchors[cname]['CD_com_vs_Ldisk'] = ols_stats(sub['logLd_p21'].where(sub['logLd_p21']>35), sub['log_CD_com'])
            anchors[cname]['CD_agn_vs_Ldisk'] = ols_stats(sub['logLd_p21'].where(sub['logLd_p21']>35), sub['log_CD_agn'])
    out_all['beaming_free_anchors'] = anchors

    # 7. Synthetic Ground-Truth Recovery Test (400 trials each; fast exact check!)
    mock_rec = {}
    for b_true in [-0.30, 0.00, +0.20]:
        rng = np.random.default_rng(500 + int(round((b_true+1)*100)))
        nb_l, iv_l, mle_l = [], [], []
        sig_x, sig_e1, sig_e2 = 0.85, 0.37, 0.35
        for tr in range(400):
            N_m = 250
            xp = rng.normal(13.0, sig_x, N_m)
            yp = 41.0 + b_true * (xp - 13.0) + rng.normal(0.0, 0.75, N_m)
            d_tr = rng.normal(1.0, 0.28, N_m)
            x_o, y_o = xp + d_tr, yp + 4.0 * d_tr
            d1_m = d_tr + rng.normal(0.0, sig_e1, N_m)
            d2_m = d_tr + rng.normal(0.0, sig_e2, N_m)
            nb_l.append(np.cov(x_o - d1_m, y_o - 4.0*d1_m, ddof=1)[0,1] / np.var(x_o - d1_m, ddof=1))
            x1, x2, y1, y2 = x_o - d1_m, x_o - d2_m, y_o - 4.0*d1_m, y_o - 4.0*d2_m
            iv_l.append(0.5*(np.cov(x1,y2,ddof=1)[0,1] + np.cov(x2,y1,ddof=1)[0,1]) / np.cov(x1,x2,ddof=1)[0,1])
            if tr < 50:
                mle_l.append(hierarchical_mle_latent(x_o, y_o, d1_m, d2_m, p_y=4.0, n_boot=2)['b_yx'])
        lam = sig_e1**2 / (sig_x**2 + sig_e1**2)
        b_pred = (1.0 - lam) * b_true + lam * 4.0
        mock_rec[f'b_true_{b_true:+.2f}'] = dict(
            b_true=b_true, analytic_naive=float(b_pred),
            sim_naive_mean=float(np.mean(nb_l)), sim_naive_sd=float(np.std(nb_l)),
            iv_mean=float(np.mean(iv_l)), iv_sd=float(np.std(iv_l)),
            mle_mean=float(np.mean(mle_l)), mle_sd=float(np.std(mle_l)),
        )
    out_all['mock_recovery'] = mock_rec
    print("\n=== Synthetic Mock Ground-Truth Recovery (sigma_e1=0.37, sigma_e2=0.35 dex, p=4) ===")
    for k, v in mock_rec.items():
        print(f"  {k}: analytic_naive={v['analytic_naive']:+.3f} | sim_naive={v['sim_naive_mean']:+.3f}±{v['sim_naive_sd']:.3f} | IV={v['iv_mean']:+.3f}±{v['iv_sd']:.3f} | MLE={v['mle_mean']:+.3f}±{v['mle_sd']:.3f}")

    out_all['runtime_sec'] = time.time() - t0
    out_path = os.path.join(ROOT, 'part1_results.json')
    with open(out_path, 'w') as fh:
        json.dump(out_all, fh, indent=2)
    print(f"\nPart I complete in {out_all['runtime_sec']:.1f} s. Saved {out_path}.")

if __name__ == '__main__':
    main()
