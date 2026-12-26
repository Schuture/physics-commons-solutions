#!/usr/bin/env python3
"""Master analysis, statistical audit, summary-data export, and figure generator for PC-004644.
Reads raw outputs from .tmp/PC-004644/prod/ (or saved summary tables in submission/PC-004644/data/),
exports compact reproducible JSON/CSV tables to submission/PC-004644/data/, and plots 4 figures."""
import os, sys, glob, json, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PROD = '.tmp/PC-004644/prod'
SUB  = 'submission/PC-004644'
DATA = os.path.join(SUB, 'data')
os.makedirs(DATA, exist_ok=True)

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

def parse_logs():
    """Parse EQUIL_MD, REHEAT, UMBRELLA, ASEER lines from worker logs and task logs."""
    eq_rows, reh_rows, umb_rows, as_meta = [], [], [], []
    # Read both worker*_log.json and live task logs so nothing is missed!
    lines = []
    for jf in sorted(glob.glob(f"{PROD}/worker*_log.json")):
        for entry in json.load(open(jf)):
            lines.append(entry.get('out', ''))
    # Optional extra log glob via env var (not needed for --from-saved or worker*_log.json runs)
    extra_glob = os.environ.get('PC004644_EXTRA_LOGS', '')
    if extra_glob:
        for tf in sorted(glob.glob(extra_glob)):
            try:
                for ln in open(tf, errors='ignore'):
                    lines.append(ln.strip())
            except Exception:
                pass

    seen_eq, seen_reh, seen_umb = set(), set(), set()
    for ln in lines:
        if 'EQUIL_MD ' in ln:
            if any(x in ln for x in ['CONV_NVE', 'CONV_DT', '_q', 'repro']):
                continue
            m = re.search(r'EQUIL_MD model=(\S+) N=(\d+) rho=([\d\.eE+-]+) T=([\d\.eE+-]+) tau_alpha=([\d\.eE+-]+) e_pot=([\d\.eE+-]+) e_IS=([\d\.eE+-]+)', ln)
            if m:
                key = (m.group(1), int(m.group(2)), round(float(m.group(3)),4), round(float(m.group(4)),6))
                # keep FIRST primary occurrence (avoids later NVE/quick spot-checks overwriting primary NVT e_IS!)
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
                    continue # skip unlabeled duplicate task-log lines without rho_tag
                key = (m.group(1), tag_rho, int(m.group(2)), round(float(m.group(3)),6), round(float(m.group(4)),6))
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

    # Deduplicate keeping latest
    eq_map = {}
    for k, v in eq_rows: eq_map[k] = v
    reh_map = {}
    for k, v in reh_rows: reh_map[k] = v
    umb_map = {}
    for k, v in umb_rows: umb_map[k] = v
    return pd.DataFrame(list(eq_map.values())), pd.DataFrame(list(reh_map.values())), pd.DataFrame(list(umb_map.values()))

def extract_tau_from_fs(csv_path):
    """Independently recompute tau_alpha (Fs=1/e) and tau_vib (short-time ballistic/cage scale) from Fs(t) CSV."""
    df = pd.read_csv(csv_path)
    df = df[df['cnt'] > 0].sort_values('t')
    t, f = df['t'].values, df['Fs'].values
    target = np.exp(-1.0)
    tau = np.nan
    for i in range(len(t)):
        if f[i] <= target:
            if i == 0:
                tau = t[0] * np.log(1.0/target) / max(1e-12, np.log(1.0/max(f[0],1e-12)))
            else:
                frac = (f[i-1] - target) / max(1e-12, f[i-1] - f[i])
                tau = np.exp(np.log(t[i-1]) + frac * (np.log(t[i]) - np.log(t[i-1])))
            break
    # Also stretched exponential beta_KWW fit for t > 0.3*tau if tau finite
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
    for pref in ['ipl12_m2', 'ipl12_minf', 'ka_12_6', 'wahn_12_6', 'ka_8_5', 'ss3_nearJ', 'ss3_midJ', 'ss3_dense']:
        if bn.startswith(pref + '_N'):
            rest = bn[len(pref)+2:]
            N = int(rest.split('_T')[0])
            T = float(rest.split('_T')[1].split('_')[0])
            return pref, N, T
    return None, None, None

def main():
    if '--from-saved' in sys.argv:
        df_dyn = pd.read_csv(f"{DATA}/dynamics_summary.csv")
        df_reh_fit = pd.read_csv(f"{DATA}/reheat_fits.csv") if os.path.exists(f"{DATA}/reheat_fits.csv") else pd.DataFrame()
        df_as = pd.read_csv(f"{DATA}/aseer_summary.csv")
        df_vd = pd.read_csv(f"{DATA}/vdos_dipole_summary.csv")
        df_bo = pd.read_csv(f"{DATA}/blinder_oaxaca_lfs.csv") if os.path.exists(f"{DATA}/blinder_oaxaca_lfs.csv") else pd.DataFrame()
        df_umb = pd.read_csv(f"{DATA}/umbrella_summary.csv") if os.path.exists(f"{DATA}/umbrella_summary.csv") else pd.DataFrame()
        make_figures(df_dyn, df_reh_fit, df_as, df_vd, df_bo, df_umb)
        print("Regenerated all 4 figures from saved submission/PC-004644/data/ CSVs.")
        return

    df_eq_log, df_reh, df_umb = parse_logs()

    # 1. Build complete dynamics table directly from ALL *_fs.csv files (100% reproducible from disk!)
    dyn_rows = []
    for f in sorted(glob.glob(f"{PROD}/*_fs.csv")):
        lbl, N, T = label_from_fname(f)
        if lbl is None:
            continue
        tau_a, beta_kww, fs_end = extract_tau_from_fs(f)
        # Match e_pot and e_IS from log
        m_map = {'ss3_nearJ': ('poly_ss3', 1.48), 'ss3_midJ': ('poly_ss3', 1.68), 'ss3_dense': ('poly_ss3', 2.20)}
        mname, rho_exp = m_map.get(lbl, (lbl, None))
        e_pot, e_IS = np.nan, np.nan
        if len(df_eq_log):
            sub = df_eq_log[(df_eq_log['model'] == mname) & (df_eq_log['N'] == N) & (np.isclose(df_eq_log['T'], T, rtol=1e-3))]
            if rho_exp is not None:
                sub = sub[np.isclose(sub.rho, rho_exp, atol=0.02)]
            if len(sub):
                e_pot = float(sub.iloc[-1].e_pot)
                e_IS  = float(sub.iloc[-1].e_IS)
        dyn_rows.append({
            'label': lbl, 'N': N, 'T': T, 'tau_alpha': tau_a, 'beta_kww': beta_kww,
            'fs_end': fs_end, 'e_pot': e_pot, 'e_IS': e_IS
        })
    df_dyn = pd.DataFrame(dyn_rows).sort_values(['label', 'N', 'T'], ascending=[True, True, False])
    df_dyn.to_csv(f"{DATA}/dynamics_summary.csv", index=False)

    # 2. Reheating Arrhenius fits: ln(tau_reh) = ln(tau0_reh) + Ea_reh / Tprime
    reh_fits = []
    if len(df_reh):
        # Assign label to reheat rows
        def reh_label(r):
            if r.model == 'poly_ss3':
                if r.rho_tag is not None:
                    return {1.48: 'ss3_nearJ', 1.68: 'ss3_midJ', 2.20: 'ss3_dense'}.get(r.rho_tag, 'poly_ss3')
                if r.Tp < 0.0010 and r.Tprime < 0.0025: return 'ss3_nearJ'
                if r.Tp <= 0.0035 and r.Tp >= 0.0008: return 'ss3_midJ'
                return 'ss3_dense'
            return r.model
        df_reh['label'] = df_reh.apply(reh_label, axis=1)
        df_reh.to_csv(f"{DATA}/reheat_raw.csv", index=False)
        for (lbl, N, Tp), grp in df_reh.groupby(['label', 'N', 'Tp']):
            g = grp[grp.tau_reh > 0].sort_values('Tprime')
            if len(g) < 3: continue
            x = 1.0 / g['Tprime'].values
            y = np.log(g['tau_reh'].values)
            (Ea, ln_t0), cov = np.polyfit(x, y, 1, cov=True)
            yhat = Ea * x + ln_t0
            ss_res = np.sum((y - yhat)**2)
            ss_tot = np.sum((y - np.mean(y))**2)
            r2 = 1.0 - ss_res / max(ss_tot, 1e-15)
            se_Ea = float(np.sqrt(cov[0,0])) if cov.shape == (2,2) else np.nan
            se_lnt0 = float(np.sqrt(cov[1,1])) if cov.shape == (2,2) else np.nan
            # Predict tau_alpha(Tp) from reheating Arrhenius line (exact for deep swap states where MD tau > t_max!)
            tau_extrap = float(np.exp(ln_t0 + Ea / Tp))
            reh_fits.append({
                'label': lbl, 'N': int(N), 'Tp': float(Tp), 'n_pts': len(g),
                'Ea_reh': float(Ea), 'se_Ea': se_Ea,
                'ln_tau0_reh': float(ln_t0), 'se_lnt0': se_lnt0, 'tau0_reh': float(np.exp(ln_t0)),
                'R2': float(r2), 'tau_extrap_Tp': tau_extrap
            })
    df_reh_fit = pd.DataFrame(reh_fits)
    if len(df_reh_fit):
        df_reh_fit = df_reh_fit.sort_values(['label', 'Tp'], ascending=[True, False])
        df_reh_fit.to_csv(f"{DATA}/reheat_fits.csv", index=False)

    # 3. ASEER certified index-1 saddle analysis + Blinder-Oaxaca LFS decomposition + Vineyard entropy
    as_rows = []
    all_sads = []
    for f in sorted(glob.glob(f"{PROD}/*_aseer.csv")):
        lbl, N, T = label_from_fname(f)
        if lbl is None: continue
        d = pd.read_csv(f)
        if len(d) < 3: continue
        d['label'] = lbl; d['N'] = N; d['T_lbl'] = T
        all_sads.append(d)

        nsn = int(d['snap'].nunique())
        # Filter non-ultralocal / genuine excitations (N_core > 2.0) and symmetric/less-biased subset
        d_gen = d[d['N_core'] > 2.0]
        if len(d_gen) < 3: d_gen = d

        medE, loE, hiE = bootstrap_stat(d['E_fwd'], np.median)
        meanE, loME, hiME = bootstrap_stat(d['E_fwd'], np.mean)
        q25E = float(d['E_fwd'].quantile(0.25))
        q75E = float(d['E_fwd'].quantile(0.75))
        medE_gen, loEg, hiEg = bootstrap_stat(d_gen['E_fwd'], np.median)

        # Vineyard harmonic free-energy barrier F_harm = E_fwd - T * dS_dimless
        F_harm = d['E_fwd'].values - T * d['dS_dimless'].values
        medF, loF, hiF = bootstrap_stat(F_harm, np.median)
        med_dS, lo_dS, hi_dS = bootstrap_stat(d['dS_dimless'], np.median)
        mean_dS = float(d['dS_dimless'].mean())
        med_ln_nu = float(d['ln_nu_eff'].median())
        om_bar = float(d['omega_bar_min'].median())

        # Cumulative excitation density per snapshot F(E) = count(E_i <= E) / n_snaps
        # Fixed-density barrier scale E_rho* at rho* = 2.0, 4.0 saddles/snap (normalized per 6 snaps or per snap)
        E_sorted = np.sort(d['E_fwd'].values)
        def E_at_rate(rate_per_snap):
            idx = int(np.floor(rate_per_snap * nsn)) - 1
            if idx < 0: return float(E_sorted[0])
            if idx >= len(E_sorted): return np.nan
            return float(E_sorted[idx])

        # Conditional barrier split by LFS / high-f5 vs low-f5 at core
        # Universal motif metric: w_f5 >= median_sys_f5 (or core_f5 >= 0.45) and exact Kasper/BSA/Ico
        f5_thr = float(d['sys_mean_f5'].mean())
        hi_f5 = d[d['w_f5'] >= f5_thr]
        lo_f5 = d[d['w_f5'] <  f5_thr]
        kasp_d = d[d['core_kasper'] == 1]
        nonk_d = d[d['core_kasper'] == 0]

        as_rows.append({
            'label': lbl, 'N': N, 'T': T, 'n_snaps': nsn, 'n_sads': len(d), 'rate_per_snap': len(d)/max(1,nsn),
            'med_E': medE, 'med_E_lo': loE, 'med_E_hi': hiE,
            'mean_E': meanE, 'q25_E': q25E, 'q75_E': q75E, 'iqr_over_med': (q75E - q25E)/max(medE, 1e-12),
            'std_lnE': float(np.std(np.log(np.maximum(d['E_fwd'].values, 1e-12)))),
            'med_E_gen': medE_gen, 'med_E_gen_lo': loEg, 'med_E_gen_hi': hiEg,
            'E_at_2ps': E_at_rate(2.0), 'E_at_3ps': E_at_rate(3.0), 'E_at_4ps': E_at_rate(4.0),
            'med_dS': med_dS, 'med_dS_lo': lo_dS, 'med_dS_hi': hi_dS, 'mean_dS': mean_dS,
            'med_TdS': float(-T * med_dS), 'entropic_ratio': float(abs(T * med_dS) / max(medE, 1e-12)),
            'med_F_harm': medF, 'med_F_lo': loF, 'med_F_hi': hiF,
            'med_ln_nu': med_ln_nu, 'omega_bar': om_bar,
            'med_Ncore': float(d['N_core'].median()), 'med_disp': float(d['disp_norm'].median()),
            'med_asym_ratio': float((d['E_asym'] / np.maximum(d['E_fwd'], 1e-12)).median()),
            'sys_bsa': float(d['sys_f_bsa'].mean()), 'core_bsa': float(d['core_bsa'].mean()), 'w_bsa': float(d['w_bsa'].mean()),
            'sys_ico': float(d['sys_f_ico'].mean()), 'core_ico': float(d['core_ico'].mean()), 'w_ico': float(d['w_ico'].mean()),
            'sys_kasper': float(d['sys_f_kasper'].mean()), 'core_kasper': float(d['core_kasper'].mean()), 'w_kasper': float(d['w_kasper'].mean()),
            'sys_f5': f5_thr, 'core_f5': float(d['core_f5'].mean()), 'w_f5': float(d['w_f5'].mean()),
            'E_hi_f5': float(hi_f5['E_fwd'].median()) if len(hi_f5)>=3 else np.nan,
            'E_lo_f5': float(lo_f5['E_fwd'].median()) if len(lo_f5)>=3 else np.nan,
            'E_mean_hi_f5': float(hi_f5['E_fwd'].mean()) if len(hi_f5)>=3 else np.nan,
            'E_mean_lo_f5': float(lo_f5['E_fwd'].mean()) if len(lo_f5)>=3 else np.nan,
            'frac_sads_hi_f5': float(len(hi_f5)/len(d)),
            'E_kasp': float(kasp_d['E_fwd'].median()) if len(kasp_d)>=3 else np.nan,
            'E_nonk': float(nonk_d['E_fwd'].median()) if len(nonk_d)>=3 else np.nan,
            'corr_E_wf5': float(np.corrcoef(np.log(np.maximum(d['E_fwd'],1e-12)), d['w_f5'])[0,1]) if len(d)>=5 else np.nan,
        })
    df_as = pd.DataFrame(as_rows).sort_values(['label', 'N', 'T'], ascending=[True, True, False])
    df_as.to_csv(f"{DATA}/aseer_summary.csv", index=False)

    # 4. VDoS & local force-dipole summary (including Mocanu m=2 vs m=inf across N=200..2000!)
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
        # Per-snapshot bootstrap for cumulative density F_<(all) and F_>(omega < 0.15*om_ref)
        snaps = sorted(dm['snap'].unique())
        ul_per_sn = [int(((dm.snap == s) & ul_mask).sum()) for s in snaps]
        qlm15_per_sn = [int(((dm.snap == s) & (~ul_mask) & (dm.omega < 0.15 * om_ref)).sum()) for s in snaps]
        qlm10_per_sn = [int(((dm.snap == s) & (~ul_mask) & (dm.omega < 0.10 * om_ref)).sum()) for s in snaps]
        qlm_fix_per_sn = [int(((dm.snap == s) & (~ul_mask) & (dm.omega < 1.0)).sum()) for s in snaps]
        u_m, u_lo, u_hi = bootstrap_stat(ul_per_sn, np.mean)
        q15_m, q15_lo, q15_hi = bootstrap_stat(qlm15_per_sn, np.mean)
        q10_m, q10_lo, q10_hi = bootstrap_stat(qlm10_per_sn, np.mean)
        qf_m, qf_lo, qf_hi = bootstrap_stat(qlm_fix_per_sn, np.mean)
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

    # 5. Umbrella sampling summary
    if len(df_umb):
        df_umb.to_csv(f"{DATA}/umbrella_summary.csv", index=False)

    # 6. ASEER algorithmic convergence table (k_spr, dr, n_img, ftol, dt, NVE)
    conv_as_rows = []
    for cname in ['k50', 'k200', 'dr004', 'img15', 'tol11']:
        p = f"{PROD}/conv_aseer_{cname}.csv"
        if os.path.exists(p) and os.path.getsize(p) > 50:
            d = pd.read_csv(p)
            if len(d):
                mE, lE, hE = bootstrap_stat(d['E_fwd'], np.median)
                mdS, ldS, hdS = bootstrap_stat(d['dS_dimless'], np.median)
                conv_as_rows.append({'test': cname, 'n_sads': len(d), 'med_E': mE, 'lo_E': lE, 'hi_E': hE,
                                     'q25_E': float(d.E_fwd.quantile(0.25)), 'q75_E': float(d.E_fwd.quantile(0.75)),
                                     'med_dS': mdS, 'core_f5': float(d.core_f5.mean())})
    # Also reference baseline (snap 0 of ka_12_6_N200_T0.580 for exact apples-to-apples param convergence)
    ref_p = f"{PROD}/ka_12_6_N200_T0.580_aseer.csv"
    if os.path.exists(ref_p):
        d = pd.read_csv(ref_p)
        d2 = d[d['snap'] == 0]
        if len(d2):
            mE, lE, hE = bootstrap_stat(d2['E_fwd'], np.median)
            mdS, ldS, hdS = bootstrap_stat(d2['dS_dimless'], np.median)
            conv_as_rows.insert(0, {'test': 'ref(k100,dr0.08,img9,tol1e-9)', 'n_sads': len(d2), 'med_E': mE, 'lo_E': lE, 'hi_E': hE,
                                    'q25_E': float(d2.E_fwd.quantile(0.25)), 'q75_E': float(d2.E_fwd.quantile(0.75)),
                                    'med_dS': mdS, 'core_f5': float(d2.core_f5.mean())})
    df_conv_as = pd.DataFrame(conv_as_rows)
    if len(df_conv_as):
        df_conv_as.to_csv(f"{DATA}/conv_aseer_params.csv", index=False)

    # Also dt & NVE convergence
    dt_rows = []
    for tag, fn in [('ref_CSVR_dt0.005', f"{PROD}/ka_12_6_N200_T0.580_fs.csv"),
                    ('CSVR_dt0.0025',    f"{PROD}/conv_ka_dt0025_fs.csv"),
                    ('NVE_dt0.005',      f"{PROD}/conv_ka_nve_fs.csv")]:
        if os.path.exists(fn):
            tau, bk, fe = extract_tau_from_fs(fn)
            dt_rows.append({'protocol': tag, 'tau_alpha': tau, 'beta_kww': bk, 'fs_end': fe})
    df_conv_dt = pd.DataFrame(dt_rows)
    if len(df_conv_dt):
        df_conv_dt.to_csv(f"{DATA}/conv_md_protocol.csv", index=False)

    # 7. Exact Blinder-Oaxaca LFS decomposition across models (comparing highest T vs lowest T at N=200)
    bo_rows = []
    if all_sads:
        big = pd.concat(all_sads, ignore_index=True)
        for lbl, grp in big[big['N'] == 200].groupby('label'):
            Ts = sorted(grp['T_lbl'].unique())
            if len(Ts) < 2: continue
            Th, Tl = Ts[-1], Ts[0]
            dh = grp[grp['T_lbl'] == Th]
            dl = grp[grp['T_lbl'] == Tl]
            if len(dh) < 15 and len(Ts) >= 3:
                Th = Ts[-2]
                dh = grp[grp['T_lbl'] == Th]
            if len(dh) < 6 or len(dl) < 6: continue
            # Fixed motif threshold: global midpoint of sys_mean_f5 between Th and Tl (so motif definition is T-independent!)
            f5_cut = 0.5 * (dh['sys_mean_f5'].mean() + dl['sys_mean_f5'].mean())
            # Also Kasper binary split (is_kasper == 1 vs 0) and exact Ico for WAHN
            for mname, col, thr in [('high_f5_core', 'w_f5', f5_cut), ('kasper_LFS', 'core_kasper', 0.5), ('ico_LFS', 'core_ico', 0.5)]:
                # Exact Blinder-Oaxaca decomposition of E[ln E_fwd] (geometric-mean barrier) AND E[E_fwd]
                for metric, fn in [('mean_E', lambda x: x), ('mean_lnE', lambda x: np.log(np.maximum(x, 1e-12)))]:
                    yh = fn(dh['E_fwd'].values); yl = fn(dl['E_fwd'].values)
                    mh = (dh[col].values >= thr); ml = (dl[col].values >= thr)
                    if mh.sum() < 2 or (~mh).sum() < 2 or ml.sum() < 2 or (~ml).sum() < 2:
                        continue
                    fh = float(mh.mean()); fl = float(ml.mean())
                    E1h, E0h = float(yh[mh].mean()), float(yh[~mh].mean())
                    E1l, E0l = float(yl[ml].mean()), float(yl[~ml].mean())
                    dTot = float(yl.mean() - yh.mean())
                    # Exact symmetric Blinder-Oaxaca:
                    # dTot = (fl - fh) * 0.5*((E1l - E0l) + (E1h - E0h))   [composition / motif-population shift]
                    #      + 0.5*(fl + fh)*(E1l - E1h) + (1 - 0.5*(fl + fh))*(E0l - E0h) [intra-motif / matrix stiffening]
                    d_pop = (fl - fh) * 0.5 * ((E1l - E0l) + (E1h - E0h))
                    d_mat = 0.5 * (fl + fh) * (E1l - E1h) + (1.0 - 0.5 * (fl + fh)) * (E0l - E0h)
                    # Also counterfactual using SYSTEM-WIDE LFS fraction (for high-f5 or Kasper)
                    bo_rows.append({
                        'label': lbl, 'T_high': Th, 'T_low': Tl, 'motif': mname, 'metric': metric,
                        'f_core_Th': fh, 'f_core_Tl': fl, 'E_motif_Th': E1h, 'E_non_Th': E0h,
                        'E_motif_Tl': E1l, 'E_non_Tl': E0l,
                        'dTot': dTot, 'd_pop': d_pop, 'd_mat': d_mat,
                        'frac_pop': d_pop / dTot if abs(dTot) > 1e-9 else np.nan,
                        'frac_mat': d_mat / dTot if abs(dTot) > 1e-9 else np.nan,
                        'check_err': abs(dTot - (d_pop + d_mat))
                    })
    df_bo = pd.DataFrame(bo_rows)
    if len(df_bo):
        df_bo.to_csv(f"{DATA}/blinder_oaxaca_lfs.csv", index=False)

    # Print clean executive tables to stdout
    print("=== DYNAMICS SUMMARY (N=200) ===")
    print(df_dyn[df_dyn.N == 200].to_string(index=False))
    print("\n=== REHEATING FITS ===")
    if len(df_reh_fit): print(df_reh_fit.to_string(index=False))
    print("\n=== ASEER SUMMARY (N=200) ===")
    cols = ['label','T','n_sads','med_E','q25_E','q75_E','med_dS','entropic_ratio','med_F_harm','med_Ncore','sys_f5','core_f5','sys_bsa','core_bsa','sys_ico','core_ico']
    print(df_as[df_as.N == 200][cols].to_string(index=False))
    print("\n=== VDOS & DIPOLE SUMMARY ===")
    vcols = ['label','N','T','n_snaps','med_kdip','ul_per_snap','qlm15_per_snap','qlm10_per_snap','F_ul','F_qlm15']
    print(df_vd[vcols].to_string(index=False))
    print("\n=== BLINDER-OAXACA DECOMPOSITION ===")
    if len(df_bo): print(df_bo[['label','T_high','T_low','motif','metric','f_core_Th','f_core_Tl','dTot','d_pop','d_mat','frac_pop','frac_mat']].to_string(index=False))
    print("\n=== CONVERGENCE: SYSTEM SIZE N ===")
    print(df_dyn[df_dyn.N > 200].to_string(index=False))
    if len(df_as[df_as.N > 200]):
        print(df_as[df_as.N > 200][['label','N','T','n_sads','med_E','med_dS','sys_f5','core_f5']].to_string(index=False))
    print("\n=== CONVERGENCE: MD & ASEER PARAMS ===")
    if len(df_conv_dt): print(df_conv_dt.to_string(index=False))
    if len(df_conv_as): print(df_conv_as.to_string(index=False))
    print("\n=== UMBRELLA SUMMARY ===")
    if len(df_umb): print(df_umb.to_string(index=False))

    # Generate 4 crisp figures
    make_figures(df_dyn, df_reh_fit, df_as, df_vd, df_bo, df_umb)

def make_figures(df_dyn, df_reh_fit, df_as, df_vd, df_bo, df_umb):
    plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25})

    # Fig 1: Pillar 1 Mocanu IPL12 Twins (m=2 vs m=inf)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    colors = {'ipl12_m2': '#1f77b4', 'ipl12_minf': '#d62728'}
    names  = {'ipl12_m2': r'IPL12 $m=2$ (poly)', 'ipl12_minf': r'IPL12 $m=\infty$ (exp)'}
    # Panel A: Angell plot tau_alpha (MD + reheating-extrapolated)
    ax = axes[0]
    for m in ['ipl12_m2', 'ipl12_minf']:
        sub = df_dyn[(df_dyn.label == m) & (df_dyn.N == 200) & (df_dyn.tau_alpha > 0)].sort_values('T')
        if len(sub):
            ax.semilogy(1.0/sub['T'], sub['tau_alpha'], 'o-', color=colors[m], lw=2, label=names[m] + ' (MD)')
        if len(df_reh_fit):
            sr = df_reh_fit[(df_reh_fit.label == m)].sort_values('Tp')
            if len(sr):
                ax.semilogy(1.0/sr['Tp'], sr['tau_extrap_Tp'], 's--', color=colors[m], mfc='white', label=names[m] + ' (reh)')
    ax.set_xlabel(r'$1/T_p$'); ax.set_ylabel(r'$\tau_\alpha(T_p)$')
    ax.set_title('(a) Matched Supercooled Dynamics')
    ax.legend(fontsize=8)

    # Panel B: Harmonic VDoS decoupling (QLM & ultralocal)
    ax = axes[1]
    for m in ['ipl12_m2', 'ipl12_minf']:
        sv = df_vd[(df_vd.label == m) & (df_vd.N == 200)].sort_values('T')
        if len(sv):
            ax.errorbar(sv['T'], sv['qlm15_per_snap'],
                        yerr=[sv['qlm15_per_snap']-sv['qlm15_lo'], sv['qlm15_hi']-sv['qlm15_per_snap']],
                        fmt='o-', color=colors[m], lw=2, capsize=3, label=names[m] + r' QLM ($\omega<0.15\omega_\kappa$)')
            ax.plot(sv['T'], sv['ul_per_snap'], '^:', color=colors[m], lw=1.5, label=names[m] + ' ultralocal')
    ax.set_xlabel(r'Parent temperature $T_p$'); ax.set_ylabel('Modes per snapshot ($N=200$)')
    ax.set_title('(b) Harmonic Non-Phononic Decoupling')
    ax.legend(fontsize=7.5)

    # Panel C: Nonlinear ASEER bare median E_fwd & Vineyard F_harm vs Ea_reh
    ax = axes[2]
    for m in ['ipl12_m2', 'ipl12_minf']:
        sa = df_as[(df_as.label == m) & (df_as.N == 200)].sort_values('T')
        if len(sa):
            ax.errorbar(sa['T'], sa['med_E'], yerr=[sa['med_E']-sa['med_E_lo'], sa['med_E_hi']-sa['med_E']],
                        fmt='o-', color=colors[m], lw=2, capsize=3, label=names[m] + r' med $\Delta E^\ddagger$')
            ax.plot(sa['T'], sa['med_F_harm'], 's--', color=colors[m], mfc='white', lw=1.5, label=names[m] + r' med $\Delta F_{\rm harm}^\ddagger$')
        if len(df_reh_fit):
            sr = df_reh_fit[df_reh_fit.label == m].sort_values('Tp')
            if len(sr):
                ax.plot(sr['Tp'], sr['Ea_reh'], 'D:', color=colors[m], ms=6, label=names[m] + r' $E_a^{\rm reh}$')
    ax.set_xlabel(r'Parent temperature $T_p$'); ax.set_ylabel('Barrier / Activation Energy')
    ax.set_title(r'(c) Nonlinear ASEER Barriers vs $E_a^{\rm reh}$')
    ax.legend(fontsize=7)
    plt.tight_layout()
    plt.savefig(f"{SUB}/fig1_mocanu_twins.png", dpi=160)
    plt.close()

    # Fig 2: Pillar 2 Multi-Fragility & LFS Motif Decomposition
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    mcols = {'ka_12_6': '#1f77b4', 'wahn_12_6': '#2ca02c', 'ka_8_5': '#ff7f0e', 'ipl12_m2': '#9467bd'}
    mlabs = {'ka_12_6': 'KA(12,6)', 'wahn_12_6': 'WAHN(12,6)', 'ka_8_5': 'KA(8,5)', 'ipl12_m2': 'IPL12(m=2)'}
    ax = axes[0]
    for m in ['ka_12_6', 'wahn_12_6', 'ka_8_5', 'ipl12_m2']:
        sub = df_dyn[(df_dyn.label == m) & (df_dyn.N == 200) & (df_dyn.tau_alpha > 0)].sort_values('T')
        if len(sub) >= 2:
            # Normalize T by T_ref where tau_alpha = 20 (log interpolation)
            lt = np.log(sub['tau_alpha'].values); invT = 1.0 / sub['T'].values
            order = np.argsort(lt)
            if lt[order[0]] <= np.log(20) <= lt[order[-1]]:
                invT_ref = np.interp(np.log(20), lt[order], invT[order])
                T_ref = 1.0 / invT_ref
            else:
                T_ref = sub['T'].min()
            ax.semilogy(T_ref / sub['T'], sub['tau_alpha'], 'o-', color=mcols[m], lw=2, label=mlabs[m])
    ax.set_xlabel(r'$T_{\rm ref}/T$ ($\tau_\alpha(T_{\rm ref})=20$)'); ax.set_ylabel(r'$\tau_\alpha(T)$')
    ax.set_title('(a) Angell Fragility Comparison'); ax.legend(fontsize=8)

    ax = axes[1]
    for m in ['ka_12_6', 'wahn_12_6', 'ka_8_5', 'ipl12_m2']:
        sa = df_as[(df_as.label == m) & (df_as.N == 200)].sort_values('T')
        if len(sa):
            ax.plot(sa['sys_f5'], sa['core_f5'], 'o-', color=mcols[m], lw=2, label=mlabs[m])
    ax.plot([0.32, 0.55], [0.32, 0.55], 'k--', alpha=0.5, label=r'$\langle f_5\rangle_{\rm core}=\langle f_5\rangle_{\rm sys}$')
    ax.set_xlabel(r'System mean fivefold fraction $\langle f_5 \rangle_{\rm sys}$')
    ax.set_ylabel(r'Saddle-core $\langle f_5 \rangle_{\rm core}$')
    ax.set_title('(b) Quenched Saddle–LFS Anti-Correlation'); ax.legend(fontsize=8)

    ax = axes[2]
    if len(df_bo):
        sub_bo = df_bo[(df_bo.motif == 'high_f5_core') & (df_bo.metric == 'mean_lnE')]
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

    # Fig 3: Pillar 3 Finite-T Entropic / Free-Energy Barriers & Breakdown Map
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    for m, col in [('ka_12_6','#1f77b4'), ('wahn_12_6','#2ca02c'), ('ka_8_5','#ff7f0e'),
                   ('ipl12_m2','#9467bd'), ('ipl12_minf','#d62728'), ('ss3_dense','#8c564b'), ('ss3_midJ','#e377c2')]:
        sa = df_as[(df_as.label == m) & (df_as.N == 200)].sort_values('T')
        if len(sa):
            ax.plot(sa['T'] / sa['T'].max(), sa['med_dS'], 'o-', color=col, lw=1.8, label=m)
    ax.axhline(0, color='k', ls='--', lw=0.8)
    ax.set_xlabel(r'$T_p / T_{p,\max}$'); ax.set_ylabel(r'Median Vineyard $\Delta S_{\rm harm}^\ddagger / k_B$')
    ax.set_title('(a) Saddle Entropy Constriction on Cooling'); ax.legend(fontsize=7, ncol=2)

    ax = axes[1]
    for m, col in [('ka_12_6','#1f77b4'), ('wahn_12_6','#2ca02c'), ('ka_8_5','#ff7f0e'),
                   ('ipl12_m2','#9467bd'), ('ipl12_minf','#d62728'), ('ss3_dense','#8c564b'), ('ss3_midJ','#e377c2')]:
        sa = df_as[(df_as.label == m) & (df_as.N == 200)].sort_values('T')
        if len(sa):
            ax.semilogy(sa['T'] / sa['T'].max(), sa['entropic_ratio'], 'o-', color=col, lw=1.8, label=m)
    ax.axhline(1.0, color='k', ls='--', lw=1.0, label=r'$|T\Delta S^\ddagger|/\Delta E^\ddagger = 1$')
    ax.set_xlabel(r'$T_p / T_{p,\max}$'); ax.set_ylabel(r'Entropic ratio $|T_p\Delta S_{\rm harm}^\ddagger| / \Delta E^\ddagger$')
    ax.set_title('(b) Entropic-to-Energetic Breakdown Criterion'); ax.legend(fontsize=7, ncol=2)

    ax = axes[2]
    if len(df_reh_fit):
        for m, col in [('ipl12_m2','#9467bd'), ('ipl12_minf','#d62728'), ('ka_12_6','#1f77b4'),
                       ('wahn_12_6','#2ca02c'), ('ka_8_5','#ff7f0e'), ('ss3_nearJ','#17becf'),
                       ('ss3_midJ','#e377c2'), ('ss3_dense','#8c564b')]:
            sr = df_reh_fit[df_reh_fit.label == m].sort_values('Tp')
            if len(sr) >= 2:
                # Normalize Ea_reh and ln(tau0_reh) relative to highest Tp
                ax.plot(sr['Ea_reh'] / sr['Ea_reh'].iloc[-1],
                        sr['ln_tau0_reh'] - sr['ln_tau0_reh'].iloc[-1],
                        'o-', color=col, lw=1.8, label=m)
    ax.axhline(0, color='k', ls=':', lw=0.8); ax.axvline(1.0, color='k', ls=':', lw=0.8)
    ax.set_xlabel(r'$E_a^{\rm reh}(T_p) / E_a^{\rm reh}(T_{p,\max})$ (energetic growth)')
    ax.set_ylabel(r'$\Delta \ln \tau_0^{\rm reh}(T_p)$ (entropic prefactor drift)')
    ax.set_title('(c) Energetic vs Entropic Slowdown Map'); ax.legend(fontsize=7, ncol=2)
    plt.tight_layout()
    plt.savefig(f"{SUB}/fig3_entropy_free_energy.png", dpi=160)
    plt.close()

    # Fig 4: Convergence Audit (N=200..2000 + ASEER params)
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
