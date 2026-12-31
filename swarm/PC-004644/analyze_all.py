#!/usr/bin/env python3
"""Master analysis, statistical audit, summary-data export, and figure generator for PC-004644.
Reads raw outputs from PROD (or saved summary tables in ./data/), recomputes thermal-velocity-
normalized reheating fits, snapshot-bootstrap expanded IPL12 statistics, and predicted-vs-measured
Delta E_a comparisons, exports reproducible CSV tables to ./data/, and generates 4 figures."""
import os, sys, glob, json, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SUB  = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(SUB, 'data')
PROD = os.environ.get('PC004644_PROD_DIR', os.path.join(os.environ.get('TMPDIR', '.tmp'), 'PC-004644', 'prod'))
os.makedirs(DATA, exist_ok=True)

QSTARS = {
    'ipl12_m2': 7.0, 'ipl12_minf': 7.0,
    'ka_12_6': 7.25, 'wahn_12_6': 6.30, 'ka_8_5': 7.25,
    'ss3_dense': 7.20, 'ss3_midJ': 7.20, 'ss3_nearJ': 7.20,
}
ORIG_TAU0 = {
    'ka_12_6': 0.122, 'wahn_12_6': 0.372, 'ka_8_5': 0.201,
    'ipl12_m2': 0.207, 'ipl12_minf': 0.266,
}

def bootstrap_stat(vals, stat_fn=np.median, n_boot=1000, seed=42):
    arr = np.asarray(vals, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    pt = float(stat_fn(arr))
    if len(arr) < 3:
        return pt, pt, pt
    bs = np.array([stat_fn(rng.choice(arr, size=len(arr), replace=True)) for _ in range(n_boot)])
    return pt, float(np.percentile(bs, 16)), float(np.percentile(bs, 84))

def fast_snap_bootstrap(df, Tp, n_boot=2000, seed=42, n_snaps_total=None):
    """Snapshot-cluster bootstrap (sampling n_snaps with replacement) for all barrier-spectrum metrics."""
    if n_snaps_total is not None:
        snaps = list(range(int(n_snaps_total)))
    else:
        snaps = sorted(df['snap'].unique())
    ns = len(snaps)
    E_by_sn = [df[df['snap'] == s]['E_fwd'].values.astype(float) for s in snaps]
    dS_by_sn = [df[df['snap'] == s]['dS_dimless'].values.astype(float) for s in snaps]

    def metrics_from_arrays(E_arr, dS_arr, n_sn):
        Es = np.sort(E_arr)
        n = len(Es)
        if n == 0:
            return {k: np.nan for k in ['med_E','q75_E','q90_E','f_lt_Tp','med_E_ge_Tp','E_at_3ps','E_at_4ps','E_at_6ps','med_dS','med_F_harm']}
        E_hi = Es[Es >= Tp]
        def rate_val(r):
            idx = int(np.floor(r * n_sn)) - 1
            return float(Es[idx]) if 0 <= idx < n else np.nan
        return {
            'med_E': float(np.median(Es)),
            'q75_E': float(np.quantile(Es, 0.75)),
            'q90_E': float(np.quantile(Es, 0.90)),
            'f_lt_Tp': float(np.mean(Es < Tp)),
            'med_E_ge_Tp': float(np.median(E_hi)) if len(E_hi) > 0 else np.nan,
            'E_at_3ps': rate_val(3.0),
            'E_at_4ps': rate_val(4.0),
            'E_at_6ps': rate_val(6.0),
            'med_dS': float(np.median(dS_arr)),
            'med_F_harm': float(np.median(E_arr - Tp * dS_arr)),
        }

    E_all = np.concatenate(E_by_sn)
    dS_all = np.concatenate(dS_by_sn)
    pt = metrics_from_arrays(E_all, dS_all, ns)
    rng = np.random.default_rng(seed)
    boot_keys = list(pt.keys())
    samples = {k: np.empty(n_boot, dtype=float) for k in boot_keys}
    for b in range(n_boot):
        picks = rng.integers(0, ns, size=ns)
        Eb = np.concatenate([E_by_sn[p] for p in picks])
        dSb = np.concatenate([dS_by_sn[p] for p in picks])
        mb = metrics_from_arrays(Eb, dSb, ns)
        for k in boot_keys:
            samples[k][b] = mb[k]

    res = {'n_snaps': ns, 'n_sads': len(E_all), 'rate_per_snap': len(E_all) / max(1, ns)}
    for k in boot_keys:
        res[k] = pt[k]
        v = samples[k][np.isfinite(samples[k])]
        if len(v) >= 10:
            res[f'{k}_lo'] = float(np.percentile(v, 16))
            res[f'{k}_hi'] = float(np.percentile(v, 84))
        else:
            res[f'{k}_lo'] = np.nan
            res[f'{k}_hi'] = np.nan
    return res, samples

def enrich_dynamics(df_dyn):
    """Add thermal-velocity-normalized tau_alpha*sqrt(T) and equilibrium Ea_md_kin."""
    df = df_dyn.copy()
    tau_sqT, Ea_kin, Ea_fix = [], [], []
    for _, r in df.iterrows():
        lbl = r['label']
        T = float(r['T'])
        tau = float(r['tau_alpha'])
        if np.isfinite(tau) and tau > 0:
            ts = tau * np.sqrt(T)
            tau_sqT.append(ts)
            t0k = np.sqrt(2.0) / QSTARS.get(lbl, 7.0)
            Ea_kin.append(T * np.log(ts / t0k))
            Ea_fix.append(T * np.log(tau / ORIG_TAU0[lbl]) if lbl in ORIG_TAU0 else np.nan)
        else:
            tau_sqT.append(np.nan)
            Ea_kin.append(np.nan)
            Ea_fix.append(np.nan)
    df['tau_alpha_sqT'] = tau_sqT
    df['Ea_md_kin'] = Ea_kin
    df['Ea_md_fix'] = Ea_fix
    return df

def fit_reheating(df_reh):
    """Fit both thermal-velocity-normalized ln(tau_reh*sqrt(T')) [primary] and raw ln(tau_reh) [reference]."""
    if not len(df_reh):
        return pd.DataFrame()
    df = df_reh.copy()
    if 'dataset' not in df.columns:
        df['dataset'] = 'orig'
    reh_fits = []
    for (lbl, N, Tp), grp in df.groupby(['label', 'N', 'Tp']):
        g = grp[grp['tau_reh'] > 0].sort_values('Tprime')
        if len(g) < 3:
            continue
        ds = 'orig' if (g['dataset'] == 'orig').any() else str(g['dataset'].iloc[0])
        x = 1.0 / g['Tprime'].values.astype(float)
        tau = g['tau_reh'].values.astype(float)
        Tp_arr = g['Tprime'].values.astype(float)

        # Primary: thermal-velocity-normalized ln(tau_reh * sqrt(T')) = ln(tau0_kin) + Ea_kin / T'
        yk = np.log(tau * np.sqrt(Tp_arr))
        (Ea_k, lnt0_k), cov_k = np.polyfit(x, yk, 1, cov=True)
        yk_hat = Ea_k * x + lnt0_k
        r2_k = 1.0 - np.sum((yk - yk_hat)**2) / max(np.sum((yk - np.mean(yk))**2), 1e-15)
        se_Ea_k = float(np.sqrt(cov_k[0, 0]))
        se_lnt0_k = float(np.sqrt(cov_k[1, 1]))
        tau_sqT_ex = float(np.exp(lnt0_k + Ea_k / Tp))
        tau_ex_k = float(tau_sqT_ex / np.sqrt(Tp))

        # Reference: un-normalized ln(tau_reh) = ln(tau0_raw) + Ea_raw / T'
        yr = np.log(tau)
        (Ea_r, lnt0_r), cov_r = np.polyfit(x, yr, 1, cov=True)
        yr_hat = Ea_r * x + lnt0_r
        r2_r = 1.0 - np.sum((yr - yr_hat)**2) / max(np.sum((yr - np.mean(yr))**2), 1e-15)
        se_Ea_r = float(np.sqrt(cov_r[0, 0]))
        se_lnt0_r = float(np.sqrt(cov_r[1, 1]))
        tau_ex_r = float(np.exp(lnt0_r + Ea_r / Tp))

        reh_fits.append({
            'label': lbl, 'dataset': ds, 'N': int(N), 'Tp': float(Tp), 'n_pts': len(g),
            'Ea_reh_kin': float(Ea_k), 'se_Ea_kin': se_Ea_k,
            'ln_tau0_kin': float(lnt0_k), 'se_lnt0_kin': se_lnt0_k, 'tau0_kin': float(np.exp(lnt0_k)),
            'R2_kin': float(r2_k), 'tau_sqT_extrap_Tp': tau_sqT_ex, 'tau_extrap_Tp_kin': tau_ex_k,
            'Ea_reh_raw': float(Ea_r), 'se_Ea_raw': se_Ea_r,
            'ln_tau0_raw': float(lnt0_r), 'se_lnt0_raw': se_lnt0_r, 'tau0_raw': float(np.exp(lnt0_r)),
            'R2_raw': float(r2_r), 'tau_extrap_Tp_raw': tau_ex_r,
        })
    out = pd.DataFrame(reh_fits)
    if len(out):
        out = out.sort_values(['label', 'Tp'], ascending=[True, False])
    return out

def summarize_ipl12_deep(df_deep_raw):
    """Compute exact snapshot-bootstrap summary from an individual-saddle catalog CSV."""
    if not len(df_deep_raw):
        return pd.DataFrame()
    rows = []
    for (lbl, Tp), grp in df_deep_raw.groupby(['label', 'Tp']):
        ns_tot = int(grp['n_snaps_attempted'].iloc[0]) if 'n_snaps_attempted' in grp.columns else None
        res, _ = fast_snap_bootstrap(grp, float(Tp), n_boot=2000, seed=42, n_snaps_total=ns_tot)
        res['label'] = lbl
        res['N'] = int(grp['N'].iloc[0]) if 'N' in grp.columns else 200
        res['T'] = float(Tp)
        rows.append(res)
    cols_first = ['label', 'N', 'T', 'n_snaps', 'n_sads', 'rate_per_snap', 'f_lt_Tp', 'f_lt_Tp_lo', 'f_lt_Tp_hi',
                  'med_E', 'med_E_lo', 'med_E_hi', 'med_E_ge_Tp', 'med_E_ge_Tp_lo', 'med_E_ge_Tp_hi',
                  'q75_E', 'q75_E_lo', 'q75_E_hi', 'q90_E', 'q90_E_lo', 'q90_E_hi',
                  'E_at_3ps', 'E_at_3ps_lo', 'E_at_3ps_hi', 'E_at_4ps', 'E_at_4ps_lo', 'E_at_4ps_hi',
                  'E_at_6ps', 'E_at_6ps_lo', 'E_at_6ps_hi',
                  'med_dS', 'med_dS_lo', 'med_dS_hi', 'med_F_harm', 'med_F_harm_lo', 'med_F_harm_hi']
    df_out = pd.DataFrame(rows).sort_values(['label', 'T'], ascending=[True, False])
    cols = [c for c in cols_first if c in df_out.columns] + [c for c in df_out.columns if c not in cols_first]
    return df_out[cols]

def build_bootstrap_ratio_cis(df_reh_fit, raw_catalogs):
    """Joint independent-seed snapshot-bootstrap + reheating-SE 16-84% CIs on shifts & predicted/measured ratios."""
    specs = [
        ('ipl12_m2',   'deep_10x100', 0.140,  0.100),
        ('ipl12_minf', 'deep_10x100', 0.140,  0.100),
        ('ka_12_6',    'deep_8x50',   0.580,  0.500),
        ('wahn_12_6',  'deep_8x60',   0.850,  0.580),
        ('ka_8_5',     'deep_6x45',   0.380,  0.230),
        ('ss3_dense',  'deep_20x100', 0.0010, 0.0007),
    ]
    rows = []
    rng = np.random.default_rng(2026)
    for lbl, cat, Th, Tl in specs:
        raw = raw_catalogs.get(cat)
        if raw is None or not len(raw):
            continue
        gh = raw[(raw['label'] == lbl) & np.isclose(raw['Tp'], Th, rtol=1e-3)]
        gl = raw[(raw['label'] == lbl) & np.isclose(raw['Tp'], Tl, rtol=1e-3)]
        if not len(gh) or not len(gl):
            continue
        ns_h = int(gh['n_snaps_attempted'].iloc[0]) if 'n_snaps_attempted' in gh.columns else None
        ns_l = int(gl['n_snaps_attempted'].iloc[0]) if 'n_snaps_attempted' in gl.columns else None
        rh_s, sh = fast_snap_bootstrap(gh, Th, n_boot=4000, seed=101, n_snaps_total=ns_h)
        rl_s, sl = fast_snap_bootstrap(gl, Tl, n_boot=4000, seed=202, n_snaps_total=ns_l)
        rh = df_reh_fit[(df_reh_fit['label'] == lbl) & np.isclose(df_reh_fit['Tp'], Th, rtol=1e-3)]
        rl = df_reh_fit[(df_reh_fit['label'] == lbl) & np.isclose(df_reh_fit['Tp'], Tl, rtol=1e-3)]
        if not len(rh) or not len(rl):
            continue
        dEa = float(rl.iloc[0]['Ea_reh_kin'] - rh.iloc[0]['Ea_reh_kin'])
        se_dEa = float(np.hypot(rl.iloc[0]['se_Ea_kin'], rh.iloc[0]['se_Ea_kin']))
        dEa_draws = rng.normal(dEa, se_dEa, size=4000)
        for est in ['med_E', 'med_E_ge_Tp', 'q75_E', 'E_at_3ps', 'E_at_4ps', 'med_F_harm']:
            pt = float(rl_s[est] - rh_s[est]) if (pd.notna(rl_s[est]) and pd.notna(rh_s[est])) else np.nan
            diff = sl[est] - sh[est]
            mask = np.isfinite(diff) & (dEa_draws > 0.05 * dEa)
            if mask.sum() >= 20:
                d_lo, d_hi = float(np.percentile(diff[mask], 16)), float(np.percentile(diff[mask], 84))
                rats = diff[mask] / dEa_draws[mask]
                r_lo, r_hi = float(np.percentile(rats, 16)), float(np.percentile(rats, 84))
                p_lt1 = float(np.mean(rats < 1.0))
                p_neg = float(np.mean(rats < 0.0))
            else:
                d_lo = d_hi = r_lo = r_hi = p_lt1 = p_neg = np.nan
            rows.append({
                'label': lbl, 'catalog': cat, 'T_high': Th, 'T_low': Tl, 'estimator': est,
                'dEa_reh_kin': dEa, 'se_dEa_reh_kin': se_dEa,
                'dB': pt, 'dB_lo': d_lo, 'dB_hi': d_hi,
                'ratio': float(pt / dEa) if pd.notna(pt) else np.nan,
                'ratio_lo': r_lo, 'ratio_hi': r_hi,
                'P_ratio_lt_1': p_lt1, 'P_ratio_lt_0': p_neg,
            })
    return pd.DataFrame(rows)

def build_predicted_vs_measured(df_dyn, df_reh_fit, df_as, df_deep, deep_extra=None):
    """Direct quantitative comparison of quenched-spectrum shifts vs measured liquid Delta E_a."""
    deep_extra = deep_extra or {}
    specs = [
        ('ipl12_m2',   'orig_6x55',    0.140, 0.100),
        ('ipl12_m2',   'deep_10x100',  0.140, 0.100),
        ('ipl12_m2',   'deep_10x100',  0.140, 0.115),
        ('ipl12_m2',   'deep_10x100',  0.115, 0.100),
        ('ipl12_minf', 'orig_6x55',    0.140, 0.100),
        ('ipl12_minf', 'deep_10x100',  0.140, 0.100),
        ('ipl12_minf', 'deep_10x100',  0.140, 0.115),
        ('ipl12_minf', 'deep_10x100',  0.115, 0.100),
        ('ka_12_6',    'orig_6x55',    0.950, 0.500),
        ('ka_12_6',    'orig_6x55',    0.950, 0.580),
        ('ka_12_6',    'orig_6x55',    0.580, 0.500),
        ('ka_12_6',    'deep_8x50',    0.580, 0.500),
        ('wahn_12_6',  'orig_5x40',    0.850, 0.580),
        ('wahn_12_6',  'deep_8x60',    0.850, 0.580),
        ('wahn_12_6',  'orig_5x40',    1.100, 0.580),
        ('ka_8_5',     'orig_4x40',    0.600, 0.230),
        ('ka_8_5',     'orig_4x40',    0.380, 0.230),
        ('ka_8_5',     'deep_6x45',    0.380, 0.230),
        ('ss3_dense',  'orig_6x55',    0.009, 0.0017),
        ('ss3_dense',  'ext_6x55',     0.0010, 0.0007),
        ('ss3_dense',  'deep_20x100',  0.0010, 0.0007),
        ('ss3_dense',  'orig+ext',     0.009, 0.0007),
        ('ss3_midJ',   'orig_5x45',    0.002, 0.00085),
        ('ss3_midJ',   'ext_6x55',     0.00045, 0.00025),
        ('ss3_midJ',   'orig+ext',     0.002, 0.00025),
    ]
    rows = []
    for lbl, cat, Th, Tl in specs:
        if cat == 'deep_10x100':
            src = df_deep
        elif cat in deep_extra:
            src = deep_extra[cat]
        else:
            src = df_as
        if not len(src):
            continue
        ah = src[(src['label'] == lbl) & (src['N'] == 200) & np.isclose(src['T'], Th, rtol=1e-3)]
        al = src[(src['label'] == lbl) & (src['N'] == 200) & np.isclose(src['T'], Tl, rtol=1e-3)]
        if not len(ah) or not len(al):
            continue
        ah, al = ah.iloc[0], al.iloc[0]

        rh = df_reh_fit[(df_reh_fit['label'] == lbl) & np.isclose(df_reh_fit['Tp'], Th, rtol=1e-3)] if len(df_reh_fit) else pd.DataFrame()
        rl = df_reh_fit[(df_reh_fit['label'] == lbl) & np.isclose(df_reh_fit['Tp'], Tl, rtol=1e-3)] if len(df_reh_fit) else pd.DataFrame()
        dEa_reh_kin = float(rl.iloc[0]['Ea_reh_kin'] - rh.iloc[0]['Ea_reh_kin']) if (len(rh) and len(rl)) else np.nan
        se_dEa_reh = float(np.hypot(rl.iloc[0]['se_Ea_kin'], rh.iloc[0]['se_Ea_kin'])) if (len(rh) and len(rl)) else np.nan
        dEa_reh_raw = float(rl.iloc[0]['Ea_reh_raw'] - rh.iloc[0]['Ea_reh_raw']) if (len(rh) and len(rl)) else np.nan

        dh = df_dyn[(df_dyn['label'] == lbl) & (df_dyn['N'] == 200) & np.isclose(df_dyn['T'], Th, rtol=1e-3) & (df_dyn['tau_alpha'] > 0)]
        dl = df_dyn[(df_dyn['label'] == lbl) & (df_dyn['N'] == 200) & np.isclose(df_dyn['T'], Tl, rtol=1e-3) & (df_dyn['tau_alpha'] > 0)]
        dEa_md_kin = float(dl.iloc[0]['Ea_md_kin'] - dh.iloc[0]['Ea_md_kin']) if (len(dh) and len(dl)) else np.nan
        dEa_md_fix = float(dl.iloc[0]['Ea_md_fix'] - dh.iloc[0]['Ea_md_fix']) if (len(dh) and len(dl)) else np.nan

        def diff_col(col):
            if col in ah.index and col in al.index and pd.notna(ah[col]) and pd.notna(al[col]):
                return float(al[col] - ah[col])
            return np.nan

        dE_med = diff_col('med_E')
        dE_med_ge_Tp = diff_col('med_E_ge_Tp')
        dE_q75 = diff_col('q75_E')
        dE_r3 = diff_col('E_at_3ps')
        dE_r4 = diff_col('E_at_4ps')
        dF_harm = diff_col('med_F_harm')
        meas = dEa_reh_kin if pd.notna(dEa_reh_kin) else dEa_md_kin
        meas_src = 'reh_kin' if pd.notna(dEa_reh_kin) else ('md_kin' if pd.notna(dEa_md_kin) else '')
        def ratio(val):
            return float(val / meas) if (pd.notna(val) and pd.notna(meas) and abs(meas) > 1e-15) else np.nan

        rows.append({
            'label': lbl, 'catalog': cat, 'T_high': Th, 'T_low': Tl,
            'dEa_reh_kin': dEa_reh_kin, 'se_dEa_reh_kin': se_dEa_reh, 'dEa_reh_raw': dEa_reh_raw,
            'dEa_md_kin': dEa_md_kin, 'dEa_md_fix': dEa_md_fix,
            'dE_med': dE_med,
            'dE_med_ge_Tp': dE_med_ge_Tp,
            'dE_q75': dE_q75,
            'dE_r3': dE_r3,
            'dE_r4': dE_r4,
            'dF_harm_med': dF_harm,
            'rate_Th': float(ah['rate_per_snap']),
            'rate_Tl': float(al['rate_per_snap']),
            'meas_dEa': float(meas) if pd.notna(meas) else np.nan,
            'meas_src': meas_src,
            'ratio_dE_med': ratio(dE_med),
            'ratio_dE_med_ge_Tp': ratio(dE_med_ge_Tp),
            'ratio_dE_q75': ratio(dE_q75),
            'ratio_dE_r3': ratio(dE_r3),
            'ratio_dE_r4': ratio(dE_r4),
            'ratio_dF_harm_med': ratio(dF_harm),
        })
    return pd.DataFrame(rows)

def parse_logs():
    """Parse EQUIL_MD, REHEAT, UMBRELLA lines from worker logs."""
    eq_rows, reh_rows, umb_rows = [], [], []
    lines = []
    for jf in sorted(glob.glob(f"{PROD}/worker*_log.json")):
        for entry in json.load(open(jf)):
            lines.append(entry.get('out', ''))
    extra_glob = os.environ.get('PC004644_EXTRA_LOGS', '')
    if extra_glob:
        for tf in sorted(glob.glob(extra_glob)):
            try:
                for ln in open(tf, errors='ignore'):
                    lines.append(ln.strip())
            except Exception:
                pass

    seen_eq = set()
    for ln in lines:
        if 'EQUIL_MD ' in ln:
            if any(x in ln for x in ['CONV_NVE', 'CONV_DT', '_q', 'repro']):
                continue
            m = re.search(r'EQUIL_MD model=(\S+) N=(\d+) rho=([\d\.eE+-]+) T=([\d\.eE+-]+) tau_alpha=([\d\.eE+-]+) e_pot=([\d\.eE+-]+) e_IS=([\d\.eE+-]+)', ln)
            if m:
                key = (m.group(1), int(m.group(2)), round(float(m.group(3)), 4), round(float(m.group(4)), 6))
                if key not in seen_eq:
                    seen_eq.add(key)
                    eq_rows.append((key, {
                        'model': m.group(1), 'N': int(m.group(2)), 'rho': float(m.group(3)),
                        'T': float(m.group(4)), 'tau_alpha': float(m.group(5)),
                        'e_pot': float(m.group(6)), 'e_IS': float(m.group(7)), 'line': ln
                    }))
        if 'REHEAT ' in ln:
            m = re.search(r'REHEAT model=(\S+) N=(\d+) Tp=([\d\.eE+-]+) Tprime=([\d\.eE+-]+) tau_reh=([\d\.eE+-]+) fs_end=([\d\.eE+-]+)', ln)
            if m:
                tag_rho = None
                if 'ss3_nearJ' in ln: tag_rho = 1.48
                elif 'ss3_midJ' in ln: tag_rho = 1.68
                elif 'ss3_dense' in ln: tag_rho = 2.20
                if tag_rho is None and m.group(1) == 'poly_ss3':
                    continue
                key = (m.group(1), tag_rho, int(m.group(2)), round(float(m.group(3)), 6), round(float(m.group(4)), 6))
                reh_rows.append((key, {
                    'model': m.group(1), 'rho_tag': tag_rho, 'N': int(m.group(2)),
                    'Tp': float(m.group(3)), 'Tprime': float(m.group(4)),
                    'tau_reh': float(m.group(5)), 'fs_end': float(m.group(6))
                }))
        if 'UMBRELLA ' in ln:
            m = re.search(r'UMBRELLA model=(\S+) sad=(\S+) T=([\d\.eE+-]+) E_bare=([\d\.eE+-]+) dF_exact=([\d\.eE+-]+) dU_eff=([\d\.eE+-]+) TdS_exact=([\d\.eE+-]+) dS_dimless=([\d\.eE+-]+) dF_harm=([\d\.eE+-]+) xi_max=([\d\.eE+-]+)', ln)
            if m:
                key = m.group(2)
                umb_rows.append((key, {
                    'model': m.group(1), 'sad': os.path.basename(m.group(2)), 'T': float(m.group(3)),
                    'E_bare': float(m.group(4)), 'dF_exact': float(m.group(5)),
                    'dU_eff': float(m.group(6)), 'TdS_exact': float(m.group(7)),
                    'dS_dimless': float(m.group(8)), 'dF_harm': float(m.group(9)),
                    'xi_max': float(m.group(10))
                }))

    eq_map = {k: v for k, v in eq_rows}
    reh_map = {k: v for k, v in reh_rows}
    umb_map = {k: v for k, v in umb_rows}
    return pd.DataFrame(list(eq_map.values())), pd.DataFrame(list(reh_map.values())), pd.DataFrame(list(umb_map.values()))

def extract_tau_from_fs(csv_path):
    df = pd.read_csv(csv_path)
    df = df[df['cnt'] > 0].sort_values('t')
    t, f = df['t'].values, df['Fs'].values
    target = np.exp(-1.0)
    tau = np.nan
    for i in range(len(t)):
        if f[i] <= target:
            if i == 0:
                tau = t[0] * np.log(1.0 / target) / max(1e-12, np.log(1.0 / max(f[0], 1e-12)))
            else:
                frac = (f[i-1] - target) / max(1e-12, f[i-1] - f[i])
                tau = np.exp(np.log(t[i-1]) + frac * (np.log(t[i]) - np.log(t[i-1])))
            break
    beta_kww = np.nan
    if np.isfinite(tau) and tau > 0:
        mask = (t >= 0.2 * tau) & (f > 0.05) & (f < 0.85)
        if mask.sum() >= 4:
            x = np.log(t[mask] / tau)
            y = np.log(-np.log(f[mask]))
            slope, _ = np.polyfit(x, y, 1)
            beta_kww = float(slope)
    return float(tau) if np.isfinite(tau) else -1.0, beta_kww, float(f[-1]) if len(f) else np.nan

def label_from_fname(fn):
    bn = os.path.basename(fn)
    if bn.startswith('deep_'):
        return None, None, None
    for pref in ['ipl12_m2', 'ipl12_minf', 'ka_12_6', 'wahn_12_6', 'ka_8_5', 'ss3_nearJ', 'ss3_midJ', 'ss3_dense']:
        if bn.startswith(pref + '_N'):
            rest = bn[len(pref) + 2:]
            N = int(rest.split('_T')[0])
            T = float(rest.split('_T')[1].split('_')[0])
            return pref, N, T
    return None, None, None

def main():
    if '--from-saved' in sys.argv:
        df_dyn = enrich_dynamics(pd.read_csv(f"{DATA}/dynamics_summary.csv"))
        df_dyn.to_csv(f"{DATA}/dynamics_summary.csv", index=False)

        df_reh_raw = pd.read_csv(f"{DATA}/reheat_raw.csv")
        df_reh_fit = fit_reheating(df_reh_raw)
        df_reh_fit.to_csv(f"{DATA}/reheat_fits.csv", index=False)

        df_as = pd.read_csv(f"{DATA}/aseer_summary.csv")
        df_vd = pd.read_csv(f"{DATA}/vdos_dipole_summary.csv")
        df_bo = pd.read_csv(f"{DATA}/blinder_oaxaca_lfs.csv") if os.path.exists(f"{DATA}/blinder_oaxaca_lfs.csv") else pd.DataFrame()
        df_umb = pd.read_csv(f"{DATA}/umbrella_summary.csv") if os.path.exists(f"{DATA}/umbrella_summary.csv") else pd.DataFrame()

        deep_path = f"{DATA}/ipl12_deep_saddles.csv"
        raw_catalogs = {}
        if os.path.exists(deep_path):
            df_ipl_raw = pd.read_csv(deep_path)
            raw_catalogs['deep_10x100'] = df_ipl_raw
            df_deep = summarize_ipl12_deep(df_ipl_raw)
            df_deep.to_csv(f"{DATA}/ipl12_deep_aseer_summary.csv", index=False)
        else:
            df_deep = pd.read_csv(f"{DATA}/ipl12_deep_aseer_summary.csv") if os.path.exists(f"{DATA}/ipl12_deep_aseer_summary.csv") else pd.DataFrame()

        deep_extra = {}
        for cat_key, raw_fn, sum_fn in [
            ('deep_20x100', f"{DATA}/ss3_dense_deep_saddles.csv", f"{DATA}/ss3_dense_deep_aseer_summary.csv"),
            ('deep_8x60',   f"{DATA}/wahn_12_6_deep_saddles.csv", f"{DATA}/wahn_12_6_deep_aseer_summary.csv"),
            ('deep_8x50',   f"{DATA}/ka_12_6_deep_saddles.csv",   f"{DATA}/ka_12_6_deep_aseer_summary.csv"),
            ('deep_6x45',   f"{DATA}/ka_8_5_deep_saddles.csv",    f"{DATA}/ka_8_5_deep_aseer_summary.csv"),
        ]:
            if os.path.exists(raw_fn):
                d_raw = pd.read_csv(raw_fn)
                raw_catalogs[cat_key] = d_raw
                d_sum = summarize_ipl12_deep(d_raw)
                d_sum.to_csv(sum_fn, index=False)
                deep_extra[cat_key] = d_sum
            elif os.path.exists(sum_fn):
                deep_extra[cat_key] = pd.read_csv(sum_fn)

        df_pvm = build_predicted_vs_measured(df_dyn, df_reh_fit, df_as, df_deep, deep_extra=deep_extra)
        df_pvm.to_csv(f"{DATA}/predicted_vs_measured_Ea.csv", index=False)

        df_bci = build_bootstrap_ratio_cis(df_reh_fit, raw_catalogs)
        if len(df_bci):
            df_bci.to_csv(f"{DATA}/predicted_vs_measured_bootstrap_ci.csv", index=False)

        make_figures(df_dyn, df_reh_fit, df_as, df_vd, df_bo, df_umb, df_deep, df_pvm)
        print("Recomputed reheat_fits.csv, deep ASEER summaries, predicted_vs_measured_Ea.csv, bootstrap CIs, and regenerated all 4 figures from data/.")
        return

    df_eq_log, df_reh, df_umb = parse_logs()

    # 1. Dynamics summary
    dyn_rows = []
    for f in sorted(glob.glob(f"{PROD}/*_fs.csv")):
        lbl, N, T = label_from_fname(f)
        if lbl is None: continue
        tau_a, beta_kww, fs_end = extract_tau_from_fs(f)
        m_map = {'ss3_nearJ': ('poly_ss3', 1.48), 'ss3_midJ': ('poly_ss3', 1.68), 'ss3_dense': ('poly_ss3', 2.20)}
        mname, rho_exp = m_map.get(lbl, (lbl, None))
        e_pot, e_IS = np.nan, np.nan
        if len(df_eq_log):
            sub = df_eq_log[(df_eq_log['model'] == mname) & (df_eq_log['N'] == N) & (np.isclose(df_eq_log['T'], T, rtol=1e-3))]
            if rho_exp is not None:
                sub = sub[np.isclose(sub['rho'], rho_exp, atol=0.02)]
            if len(sub):
                e_pot = float(sub.iloc[-1]['e_pot'])
                e_IS  = float(sub.iloc[-1]['e_IS'])
        dyn_rows.append({
            'label': lbl, 'N': N, 'T': T, 'tau_alpha': tau_a, 'beta_kww': beta_kww,
            'fs_end': fs_end, 'e_pot': e_pot, 'e_IS': e_IS
        })
    df_dyn = enrich_dynamics(pd.DataFrame(dyn_rows).sort_values(['label', 'N', 'T'], ascending=[True, True, False]))
    df_dyn.to_csv(f"{DATA}/dynamics_summary.csv", index=False)

    # 2. Reheating fits (both thermal-velocity-normalized and raw)
    if len(df_reh):
        def reh_label(r):
            if r.model == 'poly_ss3':
                if r.rho_tag is not None:
                    return {1.48: 'ss3_nearJ', 1.68: 'ss3_midJ', 2.20: 'ss3_dense'}.get(r.rho_tag, 'poly_ss3')
                if r.Tp < 0.0010 and r.Tprime < 0.0025: return 'ss3_nearJ'
                if r.Tp <= 0.0035 and r.Tp >= 0.0008: return 'ss3_midJ'
                return 'ss3_dense'
            return r.model
        df_reh['label'] = df_reh.apply(reh_label, axis=1)
        df_reh['dataset'] = 'orig'
        df_reh.to_csv(f"{DATA}/reheat_raw.csv", index=False)
    df_reh_fit = fit_reheating(df_reh)
    if len(df_reh_fit):
        df_reh_fit.to_csv(f"{DATA}/reheat_fits.csv", index=False)

    # 3. ASEER certified index-1 saddle analysis
    as_rows, all_sads = [], []
    for f in sorted(glob.glob(f"{PROD}/*_aseer.csv")):
        lbl, N, T = label_from_fname(f)
        if lbl is None: continue
        d = pd.read_csv(f)
        if len(d) < 3: continue
        d['label'] = lbl; d['N'] = N; d['T_lbl'] = T
        all_sads.append(d)
        nsn = int(d['snap'].nunique())
        d_gen = d[d['N_core'] > 2.0]
        if len(d_gen) < 3: d_gen = d
        medE, loE, hiE = bootstrap_stat(d['E_fwd'], np.median)
        meanE, _, _ = bootstrap_stat(d['E_fwd'], np.mean)
        q25E = float(d['E_fwd'].quantile(0.25))
        q75E = float(d['E_fwd'].quantile(0.75))
        medE_gen, loEg, hiEg = bootstrap_stat(d_gen['E_fwd'], np.median)
        F_harm = d['E_fwd'].values - T * d['dS_dimless'].values
        medF, loF, hiF = bootstrap_stat(F_harm, np.median)
        med_dS, lo_dS, hi_dS = bootstrap_stat(d['dS_dimless'], np.median)
        E_sorted = np.sort(d['E_fwd'].values)
        def E_at_rate(rate_per_snap):
            idx = int(np.floor(rate_per_snap * nsn)) - 1
            if idx < 0: return float(E_sorted[0])
            if idx >= len(E_sorted): return np.nan
            return float(E_sorted[idx])
        f5_thr = float(d['sys_mean_f5'].mean())
        hi_f5 = d[d['w_f5'] >= f5_thr]; lo_f5 = d[d['w_f5'] < f5_thr]
        kasp_d = d[d['core_kasper'] == 1]; nonk_d = d[d['core_kasper'] == 0]
        as_rows.append({
            'label': lbl, 'N': N, 'T': T, 'n_snaps': nsn, 'n_sads': len(d), 'rate_per_snap': len(d)/max(1, nsn),
            'med_E': medE, 'med_E_lo': loE, 'med_E_hi': hiE, 'mean_E': meanE, 'q25_E': q25E, 'q75_E': q75E,
            'iqr_over_med': (q75E - q25E)/max(medE, 1e-12),
            'std_lnE': float(np.std(np.log(np.maximum(d['E_fwd'].values, 1e-12)))),
            'med_E_gen': medE_gen, 'med_E_gen_lo': loEg, 'med_E_gen_hi': hiEg,
            'E_at_2ps': E_at_rate(2.0), 'E_at_3ps': E_at_rate(3.0), 'E_at_4ps': E_at_rate(4.0),
            'med_dS': med_dS, 'med_dS_lo': lo_dS, 'med_dS_hi': hi_dS, 'mean_dS': float(d['dS_dimless'].mean()),
            'med_TdS': float(-T * med_dS), 'entropic_ratio': float(abs(T * med_dS) / max(medE, 1e-12)),
            'med_F_harm': medF, 'med_F_lo': loF, 'med_F_hi': hiF,
            'med_ln_nu': float(d['ln_nu_eff'].median()), 'omega_bar': float(d['omega_bar_min'].median()),
            'med_Ncore': float(d['N_core'].median()), 'med_disp': float(d['disp_norm'].median()),
            'med_asym_ratio': float((d['E_asym'] / np.maximum(d['E_fwd'], 1e-12)).median()),
            'sys_bsa': float(d['sys_f_bsa'].mean()), 'core_bsa': float(d['core_bsa'].mean()), 'w_bsa': float(d['w_bsa'].mean()),
            'sys_ico': float(d['sys_f_ico'].mean()), 'core_ico': float(d['core_ico'].mean()), 'w_ico': float(d['w_ico'].mean()),
            'sys_kasper': float(d['sys_f_kasper'].mean()), 'core_kasper': float(d['core_kasper'].mean()), 'w_kasper': float(d['w_kasper'].mean()),
            'sys_f5': f5_thr, 'core_f5': float(d['core_f5'].mean()), 'w_f5': float(d['w_f5'].mean()),
            'E_hi_f5': float(hi_f5['E_fwd'].median()) if len(hi_f5) >= 3 else np.nan,
            'E_lo_f5': float(lo_f5['E_fwd'].median()) if len(lo_f5) >= 3 else np.nan,
            'E_mean_hi_f5': float(hi_f5['E_fwd'].mean()) if len(hi_f5) >= 3 else np.nan,
            'E_mean_lo_f5': float(lo_f5['E_fwd'].mean()) if len(lo_f5) >= 3 else np.nan,
            'frac_sads_hi_f5': float(len(hi_f5)/len(d)),
            'E_kasp': float(kasp_d['E_fwd'].median()) if len(kasp_d) >= 3 else np.nan,
            'E_nonk': float(nonk_d['E_fwd'].median()) if len(nonk_d) >= 3 else np.nan,
            'corr_E_wf5': float(np.corrcoef(np.log(np.maximum(d['E_fwd'], 1e-12)), d['w_f5'])[0, 1]) if len(d) >= 5 else np.nan,
        })
    df_as = pd.DataFrame(as_rows).sort_values(['label', 'N', 'T'], ascending=[True, True, False])
    df_as.to_csv(f"{DATA}/aseer_summary.csv", index=False)

    # Expanded IPL12, ss3_dense (20x100), and wahn_12_6 (8x60) deep ASEER catalogs if present in PROD
    deep_frames = []
    raw_catalogs = {}
    deep_extra = {}
    for f in sorted(glob.glob(f"{PROD}/deep_*_aseer.csv")):
        bn = os.path.basename(f)[5:]
        m = re.match(r'(ipl12_m2|ipl12_minf)_N(\d+)_T([\d\.]+)_aseer\.csv', bn)
        if not m: continue
        d = pd.read_csv(f)
        d['label'] = m.group(1); d['N'] = int(m.group(2))
        deep_frames.append(d)
    if deep_frames:
        df_deep_raw = pd.concat(deep_frames, ignore_index=True)
        df_deep_raw.to_csv(f"{DATA}/ipl12_deep_saddles.csv", index=False)
        raw_catalogs['deep_10x100'] = df_deep_raw
        df_deep = summarize_ipl12_deep(df_deep_raw)
        df_deep.to_csv(f"{DATA}/ipl12_deep_aseer_summary.csv", index=False)
    else:
        df_deep = pd.DataFrame()

    ss3_deep_frames = []
    for Tp, f0, f1 in [
        (0.0010, f"{PROD}/deep_ss3_dense_N200_T0.00100_aseer.csv", f"{PROD}/deep2_ss3_dense_N200_T0.00100_aseer.csv"),
        (0.0007, f"{PROD}/deep_ss3_dense_N200_T0.00070_aseer.csv", f"{PROD}/deep2_ss3_dense_N200_T0.00070_aseer.csv"),
    ]:
        if os.path.exists(f0) and os.path.exists(f1):
            d0 = pd.read_csv(f0); d0['chain'] = 0
            d1 = pd.read_csv(f1); d1['chain'] = 1; d1['snap'] = d1['snap'] + 10
            dc = pd.concat([d0, d1], ignore_index=True)
            dc['label'] = 'ss3_dense'; dc['N'] = 200; dc['n_snaps_attempted'] = 20
            ss3_deep_frames.append(dc)
    if ss3_deep_frames:
        df_ss3_raw = pd.concat(ss3_deep_frames, ignore_index=True)
        df_ss3_raw.to_csv(f"{DATA}/ss3_dense_deep_saddles.csv", index=False)
        raw_catalogs['deep_20x100'] = df_ss3_raw
        deep_extra['deep_20x100'] = summarize_ipl12_deep(df_ss3_raw)
        deep_extra['deep_20x100'].to_csv(f"{DATA}/ss3_dense_deep_aseer_summary.csv", index=False)

    wahn_deep_frames = []
    for Tp in [0.85, 0.58]:
        fw = f"{PROD}/deep_wahn_12_6_N200_T{Tp:.3f}_aseer.csv"
        if os.path.exists(fw):
            dw = pd.read_csv(fw)
            dw['label'] = 'wahn_12_6'; dw['N'] = 200; dw['n_snaps_attempted'] = 8
            wahn_deep_frames.append(dw)
    if wahn_deep_frames:
        df_wahn_raw = pd.concat(wahn_deep_frames, ignore_index=True)
        df_wahn_raw.to_csv(f"{DATA}/wahn_12_6_deep_saddles.csv", index=False)
        raw_catalogs['deep_8x60'] = df_wahn_raw
        deep_extra['deep_8x60'] = summarize_ipl12_deep(df_wahn_raw)
        deep_extra['deep_8x60'].to_csv(f"{DATA}/wahn_12_6_deep_aseer_summary.csv", index=False)

    ka_deep_frames = []
    for Tp in [0.58, 0.50]:
        fk = f"{PROD}/deep_ka_12_6_N200_T{Tp:.3f}_aseer.csv"
        if os.path.exists(fk):
            dk = pd.read_csv(fk)
            dk['label'] = 'ka_12_6'; dk['N'] = 200; dk['n_snaps_attempted'] = 8
            ka_deep_frames.append(dk)
    if ka_deep_frames:
        df_ka_raw = pd.concat(ka_deep_frames, ignore_index=True)
        df_ka_raw.to_csv(f"{DATA}/ka_12_6_deep_saddles.csv", index=False)
        raw_catalogs['deep_8x50'] = df_ka_raw
        deep_extra['deep_8x50'] = summarize_ipl12_deep(df_ka_raw)
        deep_extra['deep_8x50'].to_csv(f"{DATA}/ka_12_6_deep_aseer_summary.csv", index=False)

    ka85_deep_frames = []
    for Tp in [0.38, 0.23]:
        fk = f"{PROD}/deep_ka_8_5_N200_T{Tp:.3f}_aseer.csv"
        if os.path.exists(fk):
            dk = pd.read_csv(fk)
            dk['label'] = 'ka_8_5'; dk['N'] = 200; dk['n_snaps_attempted'] = 6
            ka85_deep_frames.append(dk)
    if ka85_deep_frames:
        df_ka85_raw = pd.concat(ka85_deep_frames, ignore_index=True)
        df_ka85_raw.to_csv(f"{DATA}/ka_8_5_deep_saddles.csv", index=False)
        raw_catalogs['deep_6x45'] = df_ka85_raw
        deep_extra['deep_6x45'] = summarize_ipl12_deep(df_ka85_raw)
        deep_extra['deep_6x45'].to_csv(f"{DATA}/ka_8_5_deep_aseer_summary.csv", index=False)

    # 4. VDoS & local force-dipole summary
    vd_rows = []
    for f in sorted(glob.glob(f"{PROD}/*_vdos_modes.csv")):
        lbl, N, T = label_from_fname(f)
        if lbl is None: continue
        dm = pd.read_csv(f)
        if len(dm) < 10: continue
        nsn = int(dm['snap'].nunique())
        df_dip_path = f.replace('_modes.csv', '_dipoles.csv')
        med_kdip, q25_kdip = np.nan, np.nan
        if os.path.exists(df_dip_path) and os.path.getsize(df_dip_path) > 30:
            dd = pd.read_csv(df_dip_path)
            if len(dd):
                med_kdip = float(dd['kappa_dip'].median())
                q25_kdip = float(dd['kappa_dip'].quantile(0.25))
        om_ref = np.sqrt(med_kdip) if np.isfinite(med_kdip) else float(dm['omega'].median())
        ul_mask = dm['PR'] <= (2.0 / N)
        snaps = sorted(dm['snap'].unique())
        ul_per_sn = [int(((dm.snap == s) & ul_mask).sum()) for s in snaps]
        qlm15_per_sn = [int(((dm.snap == s) & (~ul_mask) & (dm.omega < 0.15 * om_ref)).sum()) for s in snaps]
        qlm10_per_sn = [int(((dm.snap == s) & (~ul_mask) & (dm.omega < 0.10 * om_ref)).sum()) for s in snaps]
        qlm_fix_per_sn = [int(((dm.snap == s) & (~ul_mask) & (dm.omega < 1.0)).sum()) for s in snaps]
        u_m, u_lo, u_hi = bootstrap_stat(ul_per_sn, np.mean)
        q15_m, q15_lo, q15_hi = bootstrap_stat(qlm15_per_sn, np.mean)
        q10_m, q10_lo, q10_hi = bootstrap_stat(qlm10_per_sn, np.mean)
        qf_m, _, _ = bootstrap_stat(qlm_fix_per_sn, np.mean)
        n_modes_per_sn = 3 * N - 3
        vd_rows.append({
            'label': lbl, 'N': N, 'T': T, 'n_snaps': nsn,
            'med_kdip': med_kdip, 'q25_kdip': q25_kdip, 'om_ref': om_ref,
            'ul_per_snap': u_m, 'ul_lo': u_lo, 'ul_hi': u_hi, 'F_ul': u_m / n_modes_per_sn,
            'qlm15_per_snap': q15_m, 'qlm15_lo': q15_lo, 'qlm15_hi': q15_hi, 'F_qlm15': q15_m / n_modes_per_sn,
            'qlm10_per_snap': q10_m, 'qlm10_lo': q10_lo, 'qlm10_hi': q10_hi, 'F_qlm10': q10_m / n_modes_per_sn,
            'qlm1_per_snap': qf_m, 'F_qlm1': qf_m / n_modes_per_sn,
            'min_omega_med': float(dm.groupby('snap')['omega'].min().median()),
        })
    df_vd = pd.DataFrame(vd_rows).sort_values(['label', 'N', 'T'], ascending=[True, True, False])
    df_vd.to_csv(f"{DATA}/vdos_dipole_summary.csv", index=False)

    if len(df_umb):
        df_umb.to_csv(f"{DATA}/umbrella_summary.csv", index=False)

    # 5. Blinder-Oaxaca decomposition
    bo_rows = []
    if all_sads:
        big = pd.concat(all_sads, ignore_index=True)
        for lbl, grp in big[big['N'] == 200].groupby('label'):
            Ts = sorted(grp['T_lbl'].unique())
            if len(Ts) < 2: continue
            Th, Tl = Ts[-1], Ts[0]
            dh = grp[grp['T_lbl'] == Th]; dl = grp[grp['T_lbl'] == Tl]
            if len(dh) < 15 and len(Ts) >= 3:
                Th = Ts[-2]; dh = grp[grp['T_lbl'] == Th]
            if len(dh) < 6 or len(dl) < 6: continue
            f5_cut = 0.5 * (dh['sys_mean_f5'].mean() + dl['sys_mean_f5'].mean())
            for mname, col, thr in [('high_f5_core', 'w_f5', f5_cut), ('kasper_LFS', 'core_kasper', 0.5), ('ico_LFS', 'core_ico', 0.5)]:
                for metric, fn in [('mean_E', lambda x: x), ('mean_lnE', lambda x: np.log(np.maximum(x, 1e-12)))]:
                    yh = fn(dh['E_fwd'].values); yl = fn(dl['E_fwd'].values)
                    mh = (dh[col].values >= thr); ml = (dl[col].values >= thr)
                    if mh.sum() < 2 or (~mh).sum() < 2 or ml.sum() < 2 or (~ml).sum() < 2: continue
                    fh, fl = float(mh.mean()), float(ml.mean())
                    E1h, E0h = float(yh[mh].mean()), float(yh[~mh].mean())
                    E1l, E0l = float(yl[ml].mean()), float(yl[~ml].mean())
                    dTot = float(yl.mean() - yh.mean())
                    d_pop = (fl - fh) * 0.5 * ((E1l - E0l) + (E1h - E0h))
                    d_mat = 0.5 * (fl + fh) * (E1l - E1h) + (1.0 - 0.5 * (fl + fh)) * (E0l - E0h)
                    bo_rows.append({
                        'label': lbl, 'T_high': Th, 'T_low': Tl, 'motif': mname, 'metric': metric,
                        'f_core_Th': fh, 'f_core_Tl': fl, 'E_motif_Th': E1h, 'E_non_Th': E0h,
                        'E_motif_Tl': E1l, 'E_non_Tl': E0l, 'dTot': dTot, 'd_pop': d_pop, 'd_mat': d_mat,
                        'frac_pop': d_pop / dTot if abs(dTot) > 1e-9 else np.nan,
                        'frac_mat': d_mat / dTot if abs(dTot) > 1e-9 else np.nan,
                        'check_err': abs(dTot - (d_pop + d_mat))
                    })
    df_bo = pd.DataFrame(bo_rows)
    if len(df_bo):
        df_bo.to_csv(f"{DATA}/blinder_oaxaca_lfs.csv", index=False)

    df_pvm = build_predicted_vs_measured(df_dyn, df_reh_fit, df_as, df_deep, deep_extra=deep_extra)
    df_pvm.to_csv(f"{DATA}/predicted_vs_measured_Ea.csv", index=False)
    df_bci = build_bootstrap_ratio_cis(df_reh_fit, raw_catalogs)
    if len(df_bci):
        df_bci.to_csv(f"{DATA}/predicted_vs_measured_bootstrap_ci.csv", index=False)
    make_figures(df_dyn, df_reh_fit, df_as, df_vd, df_bo, df_umb, df_deep, df_pvm)

def make_figures(df_dyn, df_reh_fit, df_as, df_vd, df_bo, df_umb, df_deep, df_pvm):
    plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25})

    # Fig 1: Pillar 1 Mocanu IPL12 Twins (m=2 vs m=inf)
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))
    colors = {'ipl12_m2': '#1f77b4', 'ipl12_minf': '#d62728'}
    names  = {'ipl12_m2': r'IPL12 $m=2$ (poly)', 'ipl12_minf': r'IPL12 $m=\infty$ (exp)'}

    ax = axes[0]
    for m in ['ipl12_m2', 'ipl12_minf']:
        sub = df_dyn[(df_dyn['label'] == m) & (df_dyn['N'] == 200) & (df_dyn['tau_alpha'] > 0)].sort_values('T')
        if len(sub):
            ax.semilogy(1.0 / sub['T'], sub['tau_alpha_sqT'], 'o-', color=colors[m], lw=2, label=names[m] + ' (MD)')
        if len(df_reh_fit):
            sr = df_reh_fit[df_reh_fit['label'] == m].sort_values('Tp')
            if len(sr):
                ax.semilogy(1.0 / sr['Tp'], sr['tau_sqT_extrap_Tp'], 's--', color=colors[m], mfc='white', label=names[m] + ' (reh)')
    ax.set_xlabel(r'$1/T_p$'); ax.set_ylabel(r'$\tau_\alpha(T_p)\sqrt{T_p}$')
    ax.set_title('(a) Matched Supercooled Dynamics')
    ax.legend(fontsize=7.8)

    ax = axes[1]
    for m in ['ipl12_m2', 'ipl12_minf']:
        sv = df_vd[(df_vd['label'] == m) & (df_vd['N'] == 200)].sort_values('T')
        if len(sv):
            ax.errorbar(sv['T'], sv['qlm15_per_snap'],
                        yerr=[sv['qlm15_per_snap'] - sv['qlm15_lo'], sv['qlm15_hi'] - sv['qlm15_per_snap']],
                        fmt='o-', color=colors[m], lw=2, capsize=3, label=names[m] + r' QLM ($\omega<0.15\omega_\kappa$)')
            ax.plot(sv['T'], sv['ul_per_snap'], '^:', color=colors[m], lw=1.5, label=names[m] + ' ultralocal')
    ax.set_xlabel(r'Parent temperature $T_p$'); ax.set_ylabel('Modes per snapshot ($N=200$)')
    ax.set_title('(b) Harmonic Non-Phononic Decoupling')
    ax.legend(fontsize=7.3)

    ax = axes[2]
    src_p1 = df_deep if len(df_deep) else df_as
    for m in ['ipl12_m2', 'ipl12_minf']:
        sa = src_p1[(src_p1['label'] == m) & (src_p1['N'] == 200)].sort_values('T')
        if len(sa):
            ax.errorbar(sa['T'], sa['med_E'],
                        yerr=[np.maximum(0, sa['med_E'] - sa['med_E_lo']), np.maximum(0, sa['med_E_hi'] - sa['med_E'])],
                        fmt='o-', color=colors[m], lw=2, capsize=3, label=names[m] + r' med $\Delta E^\ddagger$')
            if 'med_E_ge_Tp' in sa.columns:
                ax.plot(sa['T'], sa['med_E_ge_Tp'], 's--', color=colors[m], mfc='white', lw=1.6,
                        label=names[m] + r' med ($\Delta E^\ddagger \geq T_p$)')
        if len(df_reh_fit):
            sr = df_reh_fit[df_reh_fit['label'] == m].sort_values('Tp')
            if len(sr):
                ax.errorbar(sr['Tp'], sr['Ea_reh_kin'], yerr=sr['se_Ea_kin'],
                            fmt='D:', color=colors[m], ms=5.5, capsize=2, label=names[m] + r' $\tilde{E}_a^{\rm reh}$')
    ax.set_xlabel(r'Parent temperature $T_p$'); ax.set_ylabel('Barrier / Activation Energy')
    ax.set_ylim(0.0, 1.45)
    ax.set_title(r'(c) Expanded ASEER ($10\times 100$) vs $\tilde{E}_a^{\rm reh}$')
    ax.legend(fontsize=6.3, loc='upper center', ncol=2)
    plt.tight_layout()
    plt.savefig(f"{SUB}/fig1_mocanu_twins.png", dpi=160)
    plt.close()

    # Fig 2: Pillar 2 Multi-Fragility & LFS Motif Decomposition
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))
    mcols = {'ka_12_6': '#1f77b4', 'wahn_12_6': '#2ca02c', 'ka_8_5': '#ff7f0e', 'ipl12_m2': '#9467bd'}
    mlabs = {'ka_12_6': 'KA(12,6)', 'wahn_12_6': 'WAHN(12,6)', 'ka_8_5': 'KA(8,5)', 'ipl12_m2': 'IPL12(m=2)'}
    ax = axes[0]
    for m in ['ka_12_6', 'wahn_12_6', 'ka_8_5', 'ipl12_m2']:
        sub = df_dyn[(df_dyn['label'] == m) & (df_dyn['N'] == 200) & (df_dyn['tau_alpha'] > 0)].sort_values('T')
        if m == 'ka_12_6':
            sub = sub[sub['T'] >= 0.50]
        if len(sub) >= 2:
            lt = np.log(sub['tau_alpha_sqT'].values); invT = 1.0 / sub['T'].values
            order = np.argsort(lt)
            if lt[order[0]] <= np.log(15.0) <= lt[order[-1]]:
                T_ref = 1.0 / np.interp(np.log(15.0), lt[order], invT[order])
            else:
                T_ref = sub['T'].min()
            ax.semilogy(T_ref / sub['T'], sub['tau_alpha_sqT'], 'o-', color=mcols[m], lw=2, label=mlabs[m])
    ax.set_xlabel(r'$T_{\rm ref}/T$ ($\tau_\alpha\sqrt{T}=15$)'); ax.set_ylabel(r'$\tau_\alpha(T)\sqrt{T}$')
    ax.set_title('(a) Angell Fragility Comparison'); ax.legend(fontsize=8)

    ax = axes[1]
    for m in ['ka_12_6', 'wahn_12_6', 'ka_8_5', 'ipl12_m2']:
        sa = df_as[(df_as['label'] == m) & (df_as['N'] == 200)].sort_values('T')
        if len(sa):
            ax.plot(sa['sys_f5'], sa['core_f5'], 'o-', color=mcols[m], lw=2, label=mlabs[m])
    ax.plot([0.32, 0.56], [0.32, 0.56], 'k--', alpha=0.5, label=r'$\langle f_5\rangle_{\rm core}=\langle f_5\rangle_{\rm sys}$')
    ax.set_xlabel(r'System mean fivefold fraction $\langle f_5 \rangle_{\rm sys}$')
    ax.set_ylabel(r'Saddle-core $\langle f_5 \rangle_{\rm core}$')
    ax.set_title('(b) Quenched Saddle–LFS Anti-Correlation'); ax.legend(fontsize=8)

    ax = axes[2]
    if len(df_bo):
        sub_bo = df_bo[(df_bo['motif'] == 'high_f5_core') & (df_bo['metric'] == 'mean_lnE')]
        if len(sub_bo):
            x = np.arange(len(sub_bo))
            ax.bar(x - 0.18, sub_bo['d_pop'], width=0.35, label='Motif population shift', color='#d62728')
            ax.bar(x + 0.18, sub_bo['d_mat'], width=0.35, label='Intra-motif / matrix stiffening', color='#1f77b4')
            ax.set_xticks(x); ax.set_xticklabels(sub_bo['label'], rotation=20, fontsize=8)
            ax.axhline(0, color='k', lw=0.8)
            ax.set_ylabel(r'$\Delta \langle \ln E^\ddagger \rangle$ contribution')
            ax.set_title('(c) Blinder–Oaxaca Decomposition')
            ax.legend(fontsize=7.5)
    plt.tight_layout()
    plt.savefig(f"{SUB}/fig2_fragility_lfs.png", dpi=160)
    plt.close()

    # Fig 3: Pillar 3 Saddle Entropy, Corrected Thermal-Velocity Reheating, & Predicted-vs-Measured Delta E_a
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.2))

    # Panel (a): Saddle entropy constriction on cooling
    ax = axes[0]
    for m, col in [('ka_12_6','#1f77b4'), ('wahn_12_6','#2ca02c'), ('ka_8_5','#ff7f0e'),
                   ('ipl12_m2','#9467bd'), ('ipl12_minf','#d62728'), ('ss3_dense','#8c564b'), ('ss3_midJ','#e377c2')]:
        sa = df_as[(df_as['label'] == m) & (df_as['N'] == 200)].sort_values('T')
        if len(sa):
            ax.plot(sa['T'] / sa['T'].max(), sa['med_dS'], 'o-', color=col, lw=1.7, ms=4.5, label=m)
    ax.axhline(0, color='k', ls='--', lw=0.8)
    ax.set_xlabel(r'$T_p / T_{p,\max}$'); ax.set_ylabel(r'Median Vineyard $\Delta S_{\rm harm}^\ddagger / k_B$')
    ax.set_title('(a) Saddle Entropy Constriction on Cooling'); ax.legend(fontsize=6.8, ncol=2)

    # Panel (b): Corrected thermal-velocity-normalized reheating map ln(tau_reh * sqrt(T'))
    ax = axes[1]
    if len(df_reh_fit):
        for m, col in [('ipl12_m2','#9467bd'), ('ipl12_minf','#d62728'), ('ka_12_6','#1f77b4'),
                       ('wahn_12_6','#2ca02c'), ('ka_8_5','#ff7f0e'),
                       ('ss3_dense','#8c564b'), ('ss3_midJ','#e377c2'), ('ss3_nearJ','#17becf')]:
            sr = df_reh_fit[df_reh_fit['label'] == m].sort_values('Tp', ascending=False)
            if len(sr) >= 2:
                xvals = sr['Ea_reh_kin'].values / sr['Ea_reh_kin'].iloc[0]
                yvals = sr['ln_tau0_kin'].values - sr['ln_tau0_kin'].iloc[0]
                ax.plot(xvals, yvals, 'o-', color=col, lw=1.8, ms=4.5, label=m)
                ax.plot(xvals[-1], yvals[-1], 's', color=col, ms=7, mfc='white', mew=1.8)
    ax.axhline(0, color='k', ls=':', lw=0.8); ax.axvline(1.0, color='k', ls=':', lw=0.8)
    ax.set_xlabel(r'$\tilde{E}_a^{\rm reh}(T_p) / \tilde{E}_a^{\rm reh}(T_{p,\max})$ [$\ln(\tau\sqrt{T^\prime})$ fit]')
    ax.set_ylabel(r'$\Delta \ln \tilde{\tau}_0^{\rm reh}(T_p)$')
    ax.set_title('(b) Corrected Reheating: Energetic vs Prefactor Shift')
    ax.legend(fontsize=6.8, ncol=2, loc='lower left')

    # Panel (c): Direct Predicted / Measured Ratio across all 6 estimators (original & deeper catalogs)
    ax = axes[2]
    if len(df_pvm):
        sel = [
            ('ipl12_m2',   'deep_10x100', 0.140,   0.100,   'IPL12 m=2\n(10x100)'),
            ('ipl12_minf', 'deep_10x100', 0.140,   0.100,   'IPL12 m=inf\n(10x100)'),
            ('ka_12_6',    'orig_6x55',   0.950,   0.500,   'KA(12,6)\n(6x55)'),
            ('ka_12_6',    'deep_8x50',   0.580,   0.500,   'KA(12,6)\n(8x50)'),
            ('wahn_12_6',  'orig_5x40',   0.850,   0.580,   'WAHN(12,6)\n(5x40)'),
            ('wahn_12_6',  'deep_8x60',   0.850,   0.580,   'WAHN(12,6)\n(8x60)'),
            ('ka_8_5',     'orig_4x40',   0.380,   0.230,   'KA(8,5)\n(4x40)'),
            ('ka_8_5',     'deep_6x45',   0.380,   0.230,   'KA(8,5)\n(6x45)'),
            ('ss3_dense',  'ext_6x55',    0.0010,  0.0007,  'ss3_dense\n(6x55)'),
            ('ss3_dense',  'deep_20x100', 0.0010,  0.0007,  'ss3_dense\n(20x100)'),
            ('ss3_midJ',   'ext_6x55',    0.00045, 0.00025, 'ss3_midJ\n(6x55)'),
        ]
        est_styles = [
            ('dE_med',       'o', '#1f77b4', 6.0, r'$\Delta E_{\rm med}^\ddagger$', 0.15),
            ('dE_med_ge_Tp', 'P', '#9467bd', 6.5, r'$\Delta{\rm med}(E^\ddagger\geq T_p)$', 0.05),
            ('dE_q75',       'D', '#ff7f0e', 5.3, r'$\Delta q_{75}$', -0.05),
            ('dE_r3',        'v', '#d62728', 5.8, r'$\Delta E_{\rho^*=3}$', -0.15),
            ('dE_r4',        '^', '#2ca02c', 5.8, r'$\Delta E_{\rho^*=4}$', -0.23),
            ('dF_harm_med',  's', '#111111', 5.3, r'$\Delta F_{\rm harm}^{\rm med}$', 0.24),
        ]
        ax.axvspan(0.78, 1.22, color='#2ca02c', alpha=0.12, zorder=0, label=r'$1.0 \pm 22\%$')
        ax.axvline(1.0, color='k', ls='--', lw=1.1, zorder=1)
        ax.axvline(0.0, color='gray', ls=':', lw=0.9, zorder=1)
        yticks, ylabels = [], []
        seen_labels = set()
        for idx, (lbl, cat, Th, Tl, tag) in enumerate(sel):
            y0 = len(sel) - 1 - idx
            yticks.append(y0); ylabels.append(tag)
            ax.axhline(y0, color='#dddddd', lw=0.6, zorder=0)
            row = df_pvm[(df_pvm['label'] == lbl) & (df_pvm['catalog'] == cat) &
                         np.isclose(df_pvm['T_high'], Th) & np.isclose(df_pvm['T_low'], Tl)]
            if not len(row): continue
            r = row.iloc[0]
            meas = r['dEa_reh_kin'] if pd.notna(r['dEa_reh_kin']) else r['dEa_md_kin']
            if not pd.notna(meas) or abs(meas) < 1e-15: continue
            for col, mk, c, ms, elab, dy in est_styles:
                val = r[col]
                if pd.notna(val):
                    rat = float(val / meas)
                    kw = dict(marker=mk, color=c, ms=ms, ls='none', zorder=3)
                    if col == 'dF_harm_med':
                        kw.update(mfc='white', mew=1.4)
                    if elab not in seen_labels:
                        kw['label'] = elab
                        seen_labels.add(elab)
                    ax.plot(rat, y0 + dy, **kw)
        ax.set_yticks(yticks); ax.set_yticklabels(ylabels, fontsize=7.0)
        ax.set_xlim(-4.2, 4.75)
        ax.set_ylim(-0.60, len(sel) - 0.35)
        ax.set_xlabel(r'Predicted / Measured Ratio $\Delta B / \Delta \tilde{E}_a$')
        ax.set_title(r'(c) Predicted / Measured $\Delta E_a$ (All 6 Estimators)')
        ax.legend(fontsize=5.8, loc='upper left', ncol=1, framealpha=0.94,
                  handletextpad=0.25, borderpad=0.35)
    plt.tight_layout()
    plt.savefig(f"{SUB}/fig3_entropy_free_energy.png", dpi=160)
    plt.close()

    # Fig 4: Convergence Audit (N=200..2000)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0))
    ax = axes[0]
    for m, col in [('ipl12_m2','#1f77b4'), ('ipl12_minf','#d62728')]:
        sv = df_vd[(df_vd['label'] == m) & (np.isclose(df_vd['T'], 0.115))].sort_values('N')
        if len(sv):
            ax.semilogx(sv['N'], sv['F_qlm15']*1e3, 'o-', color=col, lw=2, label=m + r' $10^3 \mathcal{F}_>$')
    ax.set_xlabel('System size $N$'); ax.set_ylabel(r'$10^3 \mathcal{F}_>(\omega < 0.15\omega_\kappa)$')
    ax.set_title(r'(a) Mocanu Decoupling vs $N$ ($T_p=0.115$)'); ax.legend(fontsize=8)

    ax = axes[1]
    for lbl, Tt, col in [('ka_12_6', 0.58, '#1f77b4'), ('ss3_nearJ', 0.0006, '#17becf')]:
        sd = df_dyn[(df_dyn['label'] == lbl) & (np.isclose(df_dyn['T'], Tt)) & (df_dyn['tau_alpha'] > 0)].sort_values('N')
        if len(sd):
            ax.semilogx(sd['N'], sd['tau_alpha'] / sd['tau_alpha'].iloc[0], 'o-', color=col, lw=2, label=f'{lbl} $\\tau_\\alpha(N)/\\tau_\\alpha(200)$')
    ax.axhline(1.0, color='k', ls='--', lw=0.8)
    ax.set_xlabel('System size $N$'); ax.set_ylabel(r'Normalized $\tau_\alpha(N) / \tau_\alpha(200)$')
    ax.set_title('(b) Relaxation-Time Size Convergence'); ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(f"{SUB}/fig4_convergence.png", dpi=160)
    plt.close()

if __name__ == '__main__':
    main()
