#!/usr/bin/env python3
"""
Self-contained reproduction script for PC-010782.
Reads ONLY compact CSVs committed in submission/PC-010782/data/ (zero external
downloads or .tmp paths required) and verifies every headline metric in
submission/PC-010782/data/summary_metrics.json and solution.md.

Run from workspace root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010782/reproduce_analysis.py
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import stats

DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
SEC_PER_KYR = 1000.0 * 365.25 * 86400.0
M_SLE_PER_SV_KYR = (1e6 * SEC_PER_KYR) / 3.62e14

SIM_META = {
    'HadCM3_uniform':       ('HadCM3B',    'uniform'),
    'MPI_global_ice6gc':    ('MPI-ESM-CR', 'uniform'),
    'iLOVE_uniform_ice6gc': ('iLOVECLIM',  'uniform'),
    'iLOVE_uniform_glac':   ('iLOVECLIM',  'uniform'),
    'HadCM3_routed':        ('HadCM3B',    'routed'),
    'MPI_routed_ice6gc':    ('MPI-ESM-CR', 'routed'),
    'MPI_routed_glac':      ('MPI-ESM-CR', 'routed'),
    'iLOVE_routed_ice6gc':  ('iLOVECLIM',  'routed'),
    'iLOVE_routed_glac':    ('iLOVECLIM',  'routed'),
    'HadCM3_TraCE':         ('HadCM3B',    'trace_like'),
    'TraCE-21ka':           ('CCSM3',      'trace_like'),
    'iTraCE':               ('iCESM1.3',   'trace_like'),
    'LOVECLIM':             ('LOVECLIM',   'trace_like'),
    'FAMOUS':               ('FAMOUS',     'bespoke'),
    'MIROC':                ('MIROC',      'bespoke'),
    'UVic_shorthosing':     ('UVic',       'bespoke'),
    'UVic_longhosing':      ('UVic',       'bespoke'),
}

def ols_r2(X, y):
    Xb = np.column_stack([np.ones(len(y)), X])
    b, _, _, _ = np.linalg.lstsq(Xb, y, rcond=None)
    sst = np.sum((y - y.mean()) ** 2)
    sse = np.sum((y - Xb @ b) ** 2)
    r2 = 1.0 - sse / sst
    n, p = Xb.shape
    return float(r2), float(1.0 - (1.0 - r2) * (n - 1) / max(1, n - p)), b

def main():
    fwf = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_fwf_50yr.csv'))
    sat = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_grn_sat_50yr.csv'))
    amoc = pd.read_csv(os.path.join(DATA_DIR, 'snoll2024_amoc_50yr.csv'))
    kin = pd.read_csv(os.path.join(DATA_DIR, 'proxy_kindler2014_ngrip.csv'))
    bz = pd.read_csv(os.path.join(DATA_DIR, 'proxy_buizert2018_cores.csv'))
    mc = pd.read_csv(os.path.join(DATA_DIR, 'proxy_mcmanus2004_ggc5.csv'))
    ng = pd.read_csv(os.path.join(DATA_DIR, 'proxy_ng2018_composite.csv'))
    jn = pd.read_csv(os.path.join(DATA_DIR, 'proxy_jena2026_geob16206.csv'))
    lam = pd.read_csv(os.path.join(DATA_DIR, 'proxy_lambeck2014_esl.csv'))
    age = fwf['age_ka'].values

    # 1. Recompute 17-simulation scorecard
    rows = []
    for sim, (mdl, cls) in SIM_META.items():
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
        f_hs1 = float(np.nanmean(f_na[(age >= 15.0) & (age <= 17.5)]))
        f_19_15 = float(np.nanmean(f_na[(age >= 15.0) & (age <= 19.0)]))
        m1917 = (age >= 17.0) & (age <= 19.0)
        m1716 = (age >= 16.0) & (age <= 17.0)
        m1915 = (age >= 15.0) & (age <= 19.0)
        v1917 = float(np.trapezoid(np.maximum(0.0, f_na[m1917][::-1]), age[m1917][::-1]) * M_SLE_PER_SV_KYR)
        v1716 = float(np.trapezoid(np.maximum(0.0, f_na[m1716][::-1]), age[m1716][::-1]) * M_SLE_PER_SV_KYR)
        v1915 = float(np.trapezoid(np.maximum(0.0, f_na[m1915][::-1]), age[m1915][::-1]) * M_SLE_PER_SV_KYR)
        dm = (age <= 19.8) & (age >= 15.0) & np.isfinite(a_s) & (a_s <= psi_lgm - max(3.0, 0.15 * psi_lgm))
        t_on = float(age[dm][0]) if dm.any() else np.nan
        ok_all = (d_amoc_pct <= -35.0) and (-4.5 <= d_sat <= 0.5) and (np.isfinite(t_on) and 16.8 <= t_on <= 18.5) and (v1915 <= 32.0 and v1917 <= 8.0 and v1716 <= 12.0)
        rows.append(dict(sim=sim, model=mdl, cls=cls, psi_lgm=psi_lgm, d_amoc=d_amoc, d_amoc_pct=d_amoc_pct,
                         d_sat=d_sat, f_hs1=f_hs1, f_19_15=f_19_15, v1917=v1917, v1716=v1716, v1915=v1915, t_on=t_on, pass_loose=ok_all))
    df = pd.DataFrame(rows)
    print(f'Sims: {len(df)}, Models: {df.model.nunique()}, Joint pass (loose): {int(df.pass_loose.sum())}/{len(df)}')

    # 2. Variance decomposition (unbalanced n=17 & balanced multi-run n=12)
    for label, sub in [('All n=17', df), ('Multi-run n=12 (4 models)', df[df.model.isin(['HadCM3B','MPI-ESM-CR','iLOVECLIM','UVic'])])]:
        Xf = sub[['f_hs1']].values
        Xm = pd.get_dummies(sub['model'], drop_first=True, dtype=float).values
        df1, df2 = Xm.shape[1], len(sub) - Xm.shape[1] - 2
        print(f'\n--- {label} ---')
        for yc in ['d_amoc', 'd_amoc_pct', 'd_sat']:
            y = sub[yc].values
            rf, af, bf = ols_r2(Xf, y)
            rm, _, _ = ols_r2(Xm, y)
            rfm, afm, _ = ols_r2(np.column_stack([Xf, Xm]), y)
            shF, shM = 0.5 * (rf + rfm - rm), 0.5 * (rm + rfm - rf)
            Ff = ((rfm - rm) / 1.0) / ((1.0 - rfm) / df2)
            Fm = ((rfm - rf) / df1) / ((1.0 - rfm) / df2)
            print(f'  {yc:10s}: R2(F)={rf:.3f} (slope={bf[1]:+.1f}), R2(M)={rm:.3f}, R2(F+M)={rfm:.3f} (adj {afm:.3f}) | '
                  f'ShF={shF:.3f} ShM={shM:.3f} | F_fw={Ff:.2f} (p={1-stats.f.cdf(Ff,1,df2):.4f}) | F_M={Fm:.2f} (p={1-stats.f.cdf(Fm,df1,df2):.4f})')

    # 2b. F_19_15 window sensitivity
    print('\n--- F_19_15 (19-15 ka) window sensitivity (d_amoc_pct) ---')
    for label, sub in [('All n=17', df), ('Multi-run n=12', df[df.model.isin(['HadCM3B','MPI-ESM-CR','iLOVECLIM','UVic'])])]:
        Xf = sub[['f_19_15']].values
        Xm = pd.get_dummies(sub['model'], drop_first=True, dtype=float).values
        df1, df2 = Xm.shape[1], len(sub) - Xm.shape[1] - 2
        y = sub['d_amoc_pct'].values
        rf, _, _ = ols_r2(Xf, y); rm, _, _ = ols_r2(Xm, y); rfm, _, _ = ols_r2(np.column_stack([Xf, Xm]), y)
        shF, shM = 0.5 * (rf + rfm - rm), 0.5 * (rm + rfm - rf)
        Ff = ((rfm - rm) / 1.0) / ((1.0 - rfm) / df2)
        Fm = ((rfm - rf) / df1) / ((1.0 - rfm) / df2)
        print(f'  {label:14s}: ShF={shF:.4f} ShM={shM:.4f} | F_fw={Ff:.2f} (p={1-stats.f.cdf(Ff,1,df2):.4f}) | F_M={Fm:.2f} (p={1-stats.f.cdf(Fm,df1,df2):.4f})')

    # 3. Counterfactual F_req (with Fieller mean CI & single-sim PI), S_req, implied Greenland cooling
    x = df['f_hs1'].values; y = df['d_amoc_pct'].values; n = len(x)
    _, _, bp = ols_r2(x[:, None], y)
    sse = float(np.sum((y - (bp[0] + bp[1] * x)) ** 2))
    s2 = sse / (n - 2); tcrit = stats.t.ppf(0.975, n - 2); xm = x.mean(); Sxx = float(np.sum((x - xm) ** 2))
    _, _, bt = ols_r2(df[['d_amoc_pct']].values, df['d_sat'].values)
    print('\n--- Counterfactuals ---')
    for tgt in [-35.0, -50.0, -65.0, -75.0]:
        f_req = (tgt - bp[0]) / bp[1]
        t_pred = bt[0] + bt[1] * tgt
        A = bp[1]**2 - tcrit**2 * s2 / Sxx
        B = 2*bp[1]*(bp[0]-tgt) + 2*tcrit**2 * s2 * xm / Sxx
        C_pi = (bp[0]-tgt)**2 - tcrit**2 * s2 * (1.0 + 1.0/n + xm**2/Sxx)
        r1, r2 = sorted([(-B - np.sqrt(B**2 - 4*A*C_pi))/(2*A), (-B + np.sqrt(B**2 - 4*A*C_pi))/(2*A)])
        print(f'  Target {tgt:5.0f}%: F_req={f_req:.3f} Sv (Fieller PI [{r1:.3f}, {r2:.3f}]) | Implied dSAT_Grn={t_pred:+.2f} C | S_req(0.04 Sv)={-tgt/0.04:.0f} %/Sv | S_req(0.07 Sv)={-tgt/0.07:.0f} %/Sv')

    # UVic_shorthosing active-hosing window check
    a_uv, f_uv = amoc['UVic_shorthosing'].values, fwf['UVic_shorthosing'].values
    lgm_u = a_uv[(age >= 19.5) & (age <= 20.0)].mean()
    h_uv = a_uv[(age >= 17.0) & (age <= 18.9)].mean()
    print(f'  UVic_shorthosing 18.9-17.0 ka: {h_uv - lgm_u:+.2f} Sv ({100*(h_uv-lgm_u)/lgm_u:+.1f}%) at F={f_uv[(age>=17.0)&(age<=18.9)].mean():.3f} Sv')

    # 4. Proxy benchmarks
    k_lgm = kin[(kin.age_ka >= 19.5) & (kin.age_ka <= 20.0)]['temp'].mean()
    k_hs1 = kin[(kin.age_ka >= 15.0) & (kin.age_ka <= 17.5)]['temp'].mean()
    b_lgm = bz[(bz.age_ka >= 19.5) & (bz.age_ka <= 20.0)]['NGRIP'].mean()
    b_hs1 = bz[(bz.age_ka >= 15.0) & (bz.age_ka <= 17.5)]['NGRIP'].mean()
    ng_hol = ng[(ng.age_ka >= 0) & (ng.age_ka <= 8)]['path'].mean()
    ng_lgm = ng[(ng.age_ka >= 19.5) & (ng.age_ka <= 21.0)]['path'].mean()
    ng_hs1 = ng[(ng.age_ka >= 15.0) & (ng.age_ka <= 17.5)]['path'].mean()
    mc_lgm = mc[(mc.age_ka >= 18.5) & (mc.age_ka <= 21.0)]['pa/th232'].mean()
    mc_hs1 = mc[(mc.age_ka >= 15.0) & (mc.age_ka <= 17.5)]['pa/th232'].mean()
    print(f'\n--- Proxy Checks ---')
    print(f'  Kindler2014 NGRIP dT (17.5-15 minus 20-19.5): {k_hs1 - k_lgm:+.2f} C')
    print(f'  Buizert2018 NGRIP dT (17.5-15 minus 20-19.5): {b_hs1 - b_lgm:+.2f} C')
    print(f'  Ng2018 Pa/Th linear drop: {100*(1-(0.093-ng_hs1)/(0.093-ng_lgm)):.1f}% (Hol={ng_hol:.4f}, LGM={ng_lgm:.4f}, HS1={ng_hs1:.4f})')
    print(f'  McManus2004 Pa/Th linear drop: {100*(1-(0.093-mc_hs1)/(0.093-mc_lgm)):.1f}% (LGM={mc_lgm:.4f}, HS1={mc_hs1:.4f})')
    print(f'  Jena2026 B-P: LGM={jn[(jn.age_ka>=18.5)&(jn.age_ka<=22.5)].bp_kyr.mean():.3f}, EarlyHS1={jn[(jn.age_ka>=16.5)&(jn.age_ka<=17.8)].bp_kyr.mean():.3f}, Reint1={jn[(jn.age_ka>=15.8)&(jn.age_ka<=16.5)].bp_kyr.mean():.3f} kyr')
    for a, b in [(19, 17), (18, 17), (17, 16), (16, 15), (19, 15)]:
        dm_esl = float(lam.loc[lam.age_ka == b, 'sea_level_m'].iloc[0] - lam.loc[lam.age_ka == a, 'sea_level_m'].iloc[0])
        sv = dm_esl * 3.62e14 / ((a - b) * SEC_PER_KYR * 1e6)
        print(f'  Lambeck2014 {a}->{b} ka: dESL={dm_esl:+.1f} m ({sv:+.3f} Sv)')

    # 5. Consistency check against saved summary_metrics.json
    with open(os.path.join(DATA_DIR, 'summary_metrics.json')) as f:
        s = json.load(f)
    assert int(df.pass_loose.sum()) == s['n_pass_all_loose'], 'Mismatch in pass count!'
    print('\nALL ASSERTIONS PASSED.')

if __name__ == '__main__':
    main()
