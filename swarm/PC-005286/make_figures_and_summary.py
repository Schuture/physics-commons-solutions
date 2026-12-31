#!/usr/bin/env python3
"""Master analysis & figure generator for PC-005286 (revised after review):
Finite-size scaling of strain stiffening in the 2D Voronoi model at zero area stiffness
compared with 2D diluted triangular central-force fiber networks under matched criteria.
"""
import json, os, sys
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import fss_collapse as fc

def boot_ci(arr, fn=np.mean, nboot=4000, seed=42):
    arr = np.asarray(arr, float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return np.nan, np.nan, np.nan, np.nan
    val = float(fn(arr))
    if len(arr) < 2:
        return val, np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(nboot, len(arr)))
    vals = np.array([fn(arr[i]) for i in idx])
    return val, float(np.std(vals, ddof=1)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

def load_vor(fn):
    sams, cur = {}, defaultdict(list)
    n_ar, n_nf, n_tr = 0, 0, 0
    if not os.path.exists(fn):
        return sams, cur, (0, 0, 0)
    with open(fn) as f:
        for l in f:
            if l.startswith('#') or not l.strip(): continue
            p = l.strip().split(',')
            if p[0] == 'SAMPLE':
                if p[-1] == 'ALREADY_RIGID': n_ar += 1; continue
                if p[-1] == 'NOT_FOUND': n_nf += 1; continue
                sams[int(p[5])] = {
                    'N': int(p[1]), 'p0': float(p[2]), 'gc': float(p[6]),
                    'Kc_raw': float(p[7]), 'sig_c': float(p[9]), 'E_c': float(p[10]),
                    'dG_c': float(p[11]), 'E0N': float(p[12]), 'q0': float(p[13]),
                    'flips_pre': int(p[14]), 'bok': int(p[15]), 'pcv': int(p[16]),
                    'psi_c': float(p[18]) if len(p) > 18 else np.nan,
                }
            elif p[0] == 'CURVE':
                cur[int(p[5])].append({
                    'dg': float(p[6]), 'gamma': float(p[7]), 'sig': float(p[8]),
                    'K': float(p[9]), 'dG': float(p[10]), 'E': float(p[11]),
                    'q': float(p[12]), 'min_l': float(p[13]),
                    'fl_s': int(p[14]), 'fl_p': int(p[15]),
                    'ok': bool(int(p[16])) and bool(int(p[17])),
                    'psi': float(p[18]) if len(p) > 18 else np.nan,
                })
    drop = []
    for s in list(sams.keys()):
        rows = sorted(cur[s], key=lambda r: r['dg'])
        if not rows or max(r['K'] for r in rows[:5]) < 1e-4:
            drop.append(s)
    for s in drop:
        n_tr += 1
        del sams[s]
    return sams, cur, (n_ar, n_nf, n_tr)

def load_fib(fn):
    sams, cur = {}, defaultdict(list)
    if not os.path.exists(fn): return sams, cur
    with open(fn) as f:
        for l in f:
            if l.startswith('#') or not l.strip(): continue
            p = l.strip().split(',')
            if p[0] == 'SAMPLE':
                W = int(p[1]); s = int(p[3]); rho = float(p[7])
                sams[s] = {'W': W, 'N': W*W, 'gc': float(p[4]), 'Kc_raw': float(p[5])/rho,
                           'dG_c': float(p[6]), 'rho': rho}
            elif p[0] == 'CURVE':
                s = int(p[3])
                scv = bool(int(p[8])) if len(p) > 8 else True
                pcv = bool(int(p[9])) if len(p) > 9 else True
                cur[s].append({'dg': float(p[4]), 'sig': float(p[5]), 'K': float(p[6]),
                               'dG': float(p[7]), 'ok': scv and pcv})
    return sams, cur

def summarize_vor_file(fn, label=""):
    sams, cur, (n_ar, n_nf, n_tr) = load_vor(fn)
    if not sams: return None
    N = next(iter(sams.values()))['N']
    W = np.sqrt(N)
    gcs = np.array([v['gc'] for v in sams.values()])
    Kcs_fit, f_dK, f_3p, dG8, psi0, ffl = [], [], [], [], [], []
    quad_rmse, f079_rmse, pow_rmse, quad_c1, quad_c2 = [], [], [], [], []
    by_dm = defaultdict(list)
    by_dg_dG = defaultdict(list)
    by_dg_Kc_sub = defaultdict(list)

    for s, info in sams.items():
        rows = sorted(cur[s], key=lambda r: r['dg'])
        fl = next((r['dg'] for r in rows if r['fl_s'] > 0 or r['fl_p'] > 0), np.inf)
        ffl.append(fl)
        if rows: psi0.append(rows[0]['psi'])
        for r in rows:
            if r['ok']:
                by_dg_dG[r['dg']].append(r['dG'])
                if abs(r['dg'] - 8e-4) < 1e-4:
                    dG8.append(r['dG'])
        sub = [(r['dg'], r['K']) for r in rows if r['ok'] and 1e-4 <= r['dg'] <= min(0.025, 0.9*fl) and r['K'] > 0.01]
        if len(sub) >= 5:
            dgs = np.array([a[0] for a in sub])
            Ks = np.array([a[1] for a in sub])
            dK = np.diff(Ks) / np.diff(dgs)
            dm = np.sqrt(dgs[:-1] * dgs[1:])
            m = (dK > 0) & (dm >= 2e-4) & (dm <= 0.015)
            if m.sum() >= 3:
                f_dK.append(1.0 + np.polyfit(np.log(dm[m]), np.log(dK[m]), 1)[0])
            try:
                p, _ = curve_fit(lambda x, Kc, A, f: Kc + A * x**f, dgs, Ks,
                                 p0=[Ks[0], (Ks[-1]-Ks[0])/dgs[-1], 1.0],
                                 bounds=([0, 0, 0.1], [np.inf, np.inf, 2.5]), maxfev=10000)
                Kc_s, A_s, f_s = p
                f_3p.append(f_s)
                Kcs_fit.append(Kc_s)
                pow_rmse.append(np.sqrt(np.mean((Ks - (Kc_s + A_s * dgs**f_s))**2)))
                for r in rows:
                    if r['ok'] and r['dg'] < 0.9 * fl and r['K'] > 0.01:
                        by_dg_Kc_sub[r['dg']].append(r['K'] - Kc_s)
                X_q = np.column_stack([np.ones_like(dgs), dgs, dgs**2])
                cq, *_ = np.linalg.lstsq(X_q, Ks, rcond=None)
                quad_rmse.append(np.sqrt(np.mean((Ks - X_q @ cq)**2)))
                quad_c1.append(cq[1]); quad_c2.append(cq[2])
                X_f = np.column_stack([np.ones_like(dgs), dgs**0.79])
                cf, *_ = np.linalg.lstsq(X_f, Ks, rcond=None)
                f079_rmse.append(np.sqrt(np.mean((Ks - X_f @ cf)**2)))
            except Exception:
                pass
        for i in range(len(rows) - 1):
            r1, r2 = rows[i], rows[i+1]
            if r1['ok'] and r2['ok'] and r2['fl_s'] == 0 and r2['fl_p'] == 0 and r2['K'] > r1['K'] and r1['K'] > 0.01:
                by_dm[np.sqrt(r1['dg'] * r2['dg'])].append((r2['K'] - r1['K']) / (r2['dg'] - r1['dg']))

    dms = np.array(sorted(by_dm.keys()))
    meddK = np.array([np.median(by_dm[d]) for d in dms])
    mk = (dms >= 2e-4) & (dms <= 0.015)
    f_mdK = float(1.0 + np.polyfit(np.log(dms[mk]), np.log(meddK[mk]), 1)[0]) if mk.sum() >= 4 else np.nan

    gm, gse, _, _ = boot_ci(gcs, np.mean)
    gs, gsse, gs_lo, gs_hi = boot_ci(gcs, lambda x: np.std(x, ddof=1))
    km, kse, k_lo, k_hi = boot_ci(Kcs_fit, np.mean)
    rv, rvse, _, _ = boot_ci(Kcs_fit, lambda x: np.var(x, ddof=1)/(np.mean(x)**2))
    fd, fdse, fd_lo, fd_hi = boot_ci(f_dK, np.median)
    f3, f3se, f3_lo, f3_hi = boot_ci(f_3p, np.median)
    dgm, dgse, _, _ = boot_ci(dG8, np.median)
    c1m, c1se, _, _ = boot_ci(quad_c1, np.mean)

    return {
        'label': label, 'N': int(N), 'W': float(W), 'n': len(sams),
        'n_already_rigid': n_ar, 'n_not_found': n_nf, 'n_transient': n_tr,
        'gc_mean': gm, 'gc_se': gse, 'gc_std': gs, 'gc_std_se': gsse,
        'Kc_mean': km, 'Kc_se': kse, 'RV_Kc': rv, 'RV_Kc_se': rvse,
        'psi_1e4': float(np.mean(psi0)) if psi0 else np.nan,
        'dG_8e4_med': dgm, 'dG_8e4_se': dgse,
        'f_dK_med': fd, 'f_dK_se': fdse, 'f_dK_ci95': [fd_lo, fd_hi], 'n_f_dK': len(f_dK),
        'f_3p_med': f3, 'f_3p_se': f3se, 'f_3p_ci95': [f3_lo, f3_hi],
        'f_med_dK': f_mdK,
        'quad_rmse_med': float(np.median(quad_rmse)) if quad_rmse else np.nan,
        'f079_rmse_med': float(np.median(f079_rmse)) if f079_rmse else np.nan,
        'quad_vs_f079_ratio': float(np.median(np.array(f079_rmse)/np.array(quad_rmse))) if quad_rmse else np.nan,
        'quad_c1_mean': c1m, 'quad_c1_se': c1se,
        'quad_c1_med': float(np.median(quad_c1)) if quad_c1 else np.nan,
        'quad_c2_med': float(np.median(quad_c2)) if quad_c2 else np.nan,
        'frac_flip_016': float(np.mean([np.isfinite(x) for x in ffl])),
        'first_flip_med': float(np.median(ffl)),
        'by_dg_dG': {float(k): float(np.median(v)) for k, v in sorted(by_dg_dG.items())},
        'by_dg_dK': {float(k): float(np.median(v)) for k, v in sorted(by_dg_Kc_sub.items()) if len(v) >= 2},
        'by_dm_dKddg': {float(k): float(np.median(v)) for k, v in sorted(by_dm.items()) if len(v) >= 2},
        '_raw_gcs': gcs.tolist(), '_raw_Kcs': [float(x) for x in Kcs_fit], '_raw_dG8': [float(x) for x in dG8],
    }

def summarize_fib_file(fn):
    sams, cur = load_fib(fn)
    if not sams: return None
    W = next(iter(sams.values()))['W']
    N = W * W
    gcs = np.array([v['gc'] for v in sams.values()])
    Kcs, f_3p, dG8, f_dK, f_dK_vorwin = [], [], [], [], []
    by_dg_dG, by_dm, by_dg_dK = defaultdict(list), defaultdict(list), defaultdict(list)
    for s, info in sams.items():
        rho = info['rho']
        rows = [r for r in sorted(cur[s], key=lambda r: r['dg']) if r['ok']]
        for r in rows:
            by_dg_dG[r['dg']].append(r['dG'])
            if abs(r['dg'] - 8e-4) < 1e-4: dG8.append(r['dG'])
        # Matched Voronoi small-strain derivative window [2e-4, 1.5e-2]
        sub_v = [(r['dg'], r['K']/rho) for r in rows if 1e-4 <= r['dg'] <= 0.025 and r['K']/rho > 1e-4]
        if len(sub_v) >= 5:
            dv = np.array([a[0] for a in sub_v]); kv = np.array([a[1] for a in sub_v])
            dKv = np.diff(kv)/np.diff(dv); dmv = np.sqrt(dv[:-1]*dv[1:])
            mv = (dKv > 0) & (dmv >= 2e-4) & (dmv <= 0.015)
            if mv.sum() >= 3: f_dK_vorwin.append(1.0 + np.polyfit(np.log(dmv[mv]), np.log(dKv[mv]), 1)[0])
        sub = [(r['dg'], r['K']/rho) for r in rows if 5e-3 <= r['dg'] <= 0.16]
        if len(sub) >= 5:
            dgs = np.array([a[0] for a in sub]); Ks = np.array([a[1] for a in sub])
            try:
                p, _ = curve_fit(lambda x, Kc, A, f: Kc + A * x**f, dgs, Ks,
                                 p0=[max(0.0, Ks[0]-0.002), (Ks[-1]-Ks[0])/(dgs[-1]**0.8), 0.8],
                                 bounds=([0, 0, 0.1], [np.inf, np.inf, 2.5]), maxfev=10000)
                Kcs.append(p[0]); f_3p.append(p[2])
                for r in rows:
                    if r['K']/rho - p[0] > 0:
                        by_dg_dK[r['dg']].append(r['K']/rho - p[0])
            except Exception: pass
            dK = np.diff(Ks) / np.diff(dgs); dm = np.sqrt(dgs[:-1] * dgs[1:])
            m = (dK > 0) & (dm >= 6e-3) & (dm <= 0.16)
            if m.sum() >= 3: f_dK.append(1.0 + np.polyfit(np.log(dm[m]), np.log(dK[m]), 1)[0])
        for i in range(len(rows) - 1):
            r1, r2 = rows[i], rows[i+1]
            if r2['K'] > r1['K']:
                by_dm[np.sqrt(r1['dg']*r2['dg'])].append((r2['K']-r1['K'])/(rho*(r2['dg']-r1['dg'])))
    dms = np.array(sorted(by_dm.keys()))
    meddK = np.array([np.median(by_dm[d]) for d in dms])
    mk = (dms >= 6e-3) & (dms <= 0.16)
    f_mdK = float(1.0 + np.polyfit(np.log(dms[mk]), np.log(meddK[mk]), 1)[0]) if mk.sum() >= 3 else np.nan
    gm, gse, _, _ = boot_ci(gcs, np.mean)
    gs, gsse, _, _ = boot_ci(gcs, lambda x: np.std(x, ddof=1))
    km, kse, _, _ = boot_ci(Kcs, np.mean)
    rv, rvse, _, _ = boot_ci(Kcs, lambda x: np.var(x, ddof=1)/(np.mean(x)**2))
    fd, fdse, _, _ = boot_ci(f_dK, np.median)
    fdv, fdvse, _, _ = boot_ci(f_dK_vorwin, np.median)
    f3, f3se, _, _ = boot_ci(f_3p, np.median)
    dgm, dgse, _, _ = boot_ci(dG8, np.median)
    return {
        'W': W, 'N': N, 'n': len(sams),
        'gc_mean': gm, 'gc_se': gse, 'gc_std': gs, 'gc_std_se': gsse,
        'Kc_mean': km, 'Kc_se': kse, 'RV_Kc': rv,
        'dG_8e4_med': dgm, 'dG_8e4_se': dgse,
        'f_dK_vorwin_med': fdv, 'f_dK_vorwin_se': fdvse,
        'f_dK_med': fd, 'f_dK_se': fdse,
        'f_3p_med': f3, 'f_3p_se': f3se, 'f_med_dK': f_mdK,
        'by_dg_dG': {float(k): float(np.median(v)) for k, v in sorted(by_dg_dG.items())},
        'by_dg_dK': {float(k): float(np.median(v)) for k, v in sorted(by_dg_dK.items()) if len(v) >= 2},
        'by_dm_dKddg': {float(k): float(np.median(v)) for k, v in sorted(by_dm.items()) if len(v) >= 2},
    }

def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else 'data'
    out_dir = sys.argv[2] if len(sys.argv) > 2 else 'results'
    os.makedirs(out_dir, exist_ok=True)

    # 1. Main Voronoi FSS (p0=3.84, kappa_A=0, poisson)
    main_sizes = [64, 144, 256, 400, 625, 1024, 1600]
    vor_main = []
    for N in main_sizes:
        res = summarize_vor_file(os.path.join(data_dir, f'vor_p384_N{N}.csv'), f'p384_N{N}')
        if res: vor_main.append(res)

    Ws = np.array([r['W'] for r in vor_main])
    lW = np.log(Ws)
    gcs_s = np.array([r['gc_std'] for r in vor_main]); gcs_se = np.array([r['gc_std_se'] for r in vor_main])
    Kcs = np.array([r['Kc_mean'] for r in vor_main]); Kcs_se = np.array([r['Kc_se'] for r in vor_main])
    c1s = np.array([r['quad_c1_mean'] for r in vor_main]); c1s_se = np.array([r['quad_c1_se'] for r in vor_main])
    RVs = np.array([r['RV_Kc'] for r in vor_main])
    dGs = np.array([r['dG_8e4_med'] for r in vor_main])

    p_gc, c_gc = np.polyfit(lW, np.log(gcs_s), 1, w=gcs_s/gcs_se, cov=True)
    p_kc, c_kc = np.polyfit(lW, np.log(Kcs), 1, w=Kcs/Kcs_se, cov=True)
    pl_kc, cl_kc = np.polyfit(1/Ws, Kcs, 1, w=1/Kcs_se, cov=True)
    p_c1, c_c1 = np.polyfit(lW, np.log(c1s), 1, w=c1s/c1s_se, cov=True)
    p_rv, c_rv = np.polyfit(lW, np.log(RVs), 1, cov=True)
    p_dg, c_dg = np.polyfit(lW[1:], np.log(dGs[1:]), 1, cov=True)
    fl_pts = [(r['N'], r['first_flip_med']) for r in vor_main if np.isfinite(r['first_flip_med']) and r['N'] >= 144]
    p_fl, c_fl = np.polyfit(np.log([a[0] for a in fl_pts]), np.log([a[1] for a in fl_pts]), 1, cov=True) if len(fl_pts) >= 3 else ([np.nan,np.nan],[[np.nan]])

    # 2. Other p0, hyper, conv
    extras = {}
    for key in ['vor_p382_N144', 'vor_p382_N400', 'vor_p390_N144', 'vor_p390_N400',
                'vor_p384_hyper_N144', 'vor_p384_hyper_N400', 'vor_conv_N400']:
        res = summarize_vor_file(os.path.join(data_dir, f'{key}.csv'), key)
        if res: extras[key] = res

    # 3. Legacy Fiber2D FSS
    fib = []
    for W in [14, 20, 28]:
        r = summarize_fib_file(os.path.join(data_dir, f'fib_z33_W{W}.csv'))
        if r: fib.append(r)

    # 4. Matched-criterion extended-strain Voronoi & Arzash-faithful Fiber2D FSS
    vor_ext_files = [os.path.join(data_dir, f'vor_ext_p384_N{N}.csv') for N in [144, 256, 400, 625, 1024, 1600]]
    fib_arz_files = [os.path.join(data_dir, f'fib_arz_z33_W{W}.csv') for W in [14, 20, 28, 40]]
    vor_ext_sum, vor_ext_W = fc.analyze_vor_set(vor_ext_files, 'vor_ext')
    fib_arz_sum, fib_arz_W = fc.analyze_fib_set(fib_arz_files, 'fib_arzash')
    vor_main_sum_fc, vor_main_W_fc = fc.analyze_vor_set([os.path.join(data_dir, f'vor_p384_N{N}.csv') for N in main_sizes], 'vor_main')

    collapses = {}
    for key, curves, xlo in [
        ('vor_main_rig_full', {W: v['rig'] for W, v in vor_main_W_fc.items()}, 0.0),
        ('vor_ext_rig_full', {W: v['rig'] for W, v in vor_ext_W.items()}, 0.0),
        ('vor_ext_rig_x03', {W: v['rig'] for W, v in vor_ext_W.items()}, 0.3),
        ('fib_arz_full', {W: v['rig'] for W, v in fib_arz_W.items()}, 0.0),
        ('fib_arz_x03', {W: v['rig'] for W, v in fib_arz_W.items()}, 0.3),
    ]:
        if len(curves) >= 2:
            collapses[key] = fc.run_collapse_suite(curves, key, x_lo=xlo)

    # 5. S(k), C_na(r), twostep
    sk_data = defaultdict(lambda: defaultdict(list))
    cna_data = defaultdict(lambda: defaultdict(list))
    ts_data = defaultdict(lambda: defaultdict(list))
    back_data = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for fn in ['ext_sk_N400.csv', 'ext_sk_N1024.csv', 'ext_twostep_N144.csv']:
        path = os.path.join(data_dir, fn)
        if not os.path.exists(path): continue
        with open(path) as f:
            for l in f:
                if l.startswith('#') or not l.strip(): continue
                p = l.strip().split(',')
                if p[0] == 'SK':
                    sk_data[(p[1], int(p[2]))][round(float(p[4]), 2)].append((float(p[4]), float(p[5])))
                elif p[0] == 'CNA':
                    cna_data[(p[1], int(p[2]))][float(p[4])].append(float(p[5]))
                elif p[0] == 'TWOSTEP':
                    ts_data[int(p[1])][float(p[4])].append({
                        'u': float(p[5]), 'Est': float(p[7]), 'Esf': float(p[8]),
                        'sig': float(p[9]), 'Krat': float(p[12]), 'dG': float(p[11]),
                        'conv': int(p[13]), 'pcv': int(p[14])})
                elif p[0] == 'BACK' and int(p[9]):
                    back_data[int(p[1])][float(p[4])][float(p[5])].append((float(p[7]), float(p[8])))

    def clean(d): return {k: v for k, v in d.items() if not k.startswith('_')}
    summary = {
        'voronoi_main': [clean(r) for r in vor_main],
        'voronoi_fss_fits': {
            'std_gc_exp': float(p_gc[0]), 'std_gc_exp_se': float(np.sqrt(c_gc[0,0])),
            'Kc_pow_exp': float(p_kc[0]), 'Kc_pow_exp_se': float(np.sqrt(c_kc[0,0])),
            'Kc_inf_linear_1overW': float(pl_kc[1]), 'Kc_inf_se': float(np.sqrt(cl_kc[1,1])),
            'c1_pow_exp': float(p_c1[0]), 'c1_pow_exp_se': float(np.sqrt(c_c1[0,0])),
            'RV_Kc_exp': float(p_rv[0]), 'RV_Kc_exp_se': float(np.sqrt(c_rv[0,0])),
            'dG_Wge12_exp': float(p_dg[0]), 'dG_Wge12_exp_se': float(np.sqrt(c_dg[0,0])),
            'first_flip_N_exp': float(p_fl[0]), 'first_flip_N_exp_se': float(np.sqrt(c_fl[0,0])),
        },
        'voronoi_extras': {k: clean(v) for k, v in extras.items()},
        'fiber2d_fss_legacy': fib,
        'voronoi_ext_fss': vor_ext_sum,
        'fiber2d_arzash_fss': fib_arz_sum,
        'fss_collapses': collapses,
    }
    with open(os.path.join(out_dir, 'summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)

    # ===== FIGURES =====
    plt.rcParams.update({'font.size': 10, 'axes.labelsize': 10.5, 'legend.fontsize': 8.2})
    wf = np.geomspace(7, 45, 50)

    # Fig 1: Voronoi FSS of Kc, std(gc), RV(Kc), first-flip strain
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.6))
    ax[0,0].errorbar(1/Ws, Kcs, yerr=Kcs_se, fmt='o-', capsize=4, lw=2, color='#1f77b4', label='2D Voronoi ($K_A=0, p_0=3.84$)')
    xs = np.linspace(0, 0.14, 50)
    ax[0,0].plot(xs, pl_kc[0]*xs + pl_kc[1], '--', color='#1f77b4', alpha=0.7, label=f'Linear $1/W$: $K_c^\\infty={pl_kc[1]:.3f}\\pm{np.sqrt(cl_kc[1,1]):.3f}$')
    if fib_arz_sum:
        fW = np.array([r['W'] for r in fib_arz_sum]); fK = np.array([r['Kc_rho_mean'] for r in fib_arz_sum]); fKe = np.array([r['Kc_rho_se'] for r in fib_arz_sum])
        ax[0,0].errorbar(1/fW, fK, yerr=fKe, fmt='s-', capsize=4, lw=2, color='#d62728', label='2D Fiber Arzash ($z=3.3$, $K_c/\\rho$)')
    ax[0,0].set_xlabel('$1/W = N^{-1/2}$'); ax[0,0].set_ylabel('Modulus jump $K_c$')
    ax[0,0].set_title('(a) Discontinuous modulus jump $K_c(W)$'); ax[0,0].set_ylim(bottom=0); ax[0,0].legend(); ax[0,0].grid(alpha=0.3)

    ax[0,1].errorbar(Ws, gcs_s, yerr=gcs_se, fmt='o', capsize=4, ms=7, color='#1f77b4', label='2D Voronoi data')
    ax[0,1].plot(wf, np.exp(p_gc[1])*wf**p_gc[0], '-', color='#1f77b4', label=f'Fit: $W^{{{p_gc[0]:.2f}\\pm{np.sqrt(c_gc[0,0]):.2f}}}$')
    ax[0,1].plot(wf, 0.9*wf**(-1.0), 'k--', alpha=0.6, label='CLT / Aharony-Harris: $W^{-1}$')
    ax[0,1].plot(wf, 0.55*wf**(-1/1.4), ':', color='#d62728', lw=2, label='$W^{-1/1.4}=W^{-0.71}$')
    ax[0,1].set_xscale('log'); ax[0,1].set_yscale('log')
    ax[0,1].set_xlabel('$W = N^{1/2}$'); ax[0,1].set_ylabel('$\\mathrm{std}(\\gamma_c)$')
    ax[0,1].set_title('(b) Fluctuations of $\\gamma_c$ ($\\nu$ undetermined)'); ax[0,1].legend(); ax[0,1].grid(alpha=0.3, which='both')

    ax[1,0].loglog(Ws, RVs, 'o-', ms=7, lw=2, color='#1f77b4', label=f'Voronoi RV($K_c$) $\\sim W^{{{p_rv[0]:.2f}\\pm{np.sqrt(c_rv[0,0]):.2f}}}$')
    ax[1,0].loglog(wf, 12*wf**(-2.0), 'k--', alpha=0.6, label='Strong SA: $W^{-2}$')
    ax[1,0].loglog(wf, 0.7*wf**(-0.79/1.4), ':', color='#d62728', lw=2, label='2D Fiber weak SA: $W^{-0.57}$')
    ax[1,0].set_xlabel('$W = N^{1/2}$'); ax[1,0].set_ylabel('$\\mathrm{RV}(K_c) = \\mathrm{Var}(K_c)/\\langle K_c\\rangle^2$')
    ax[1,0].set_title('(c) Self-averaging of $K_c$'); ax[1,0].legend(); ax[1,0].grid(alpha=0.3, which='both')

    if fl_pts:
        ns_fl = np.array([a[0] for a in fl_pts]); v_fl = np.array([a[1] for a in fl_pts])
        ax[1,1].loglog(ns_fl, v_fl, 'o-', ms=7, lw=2, color='#2ca02c', label=f'Median $\\Delta\\gamma_{{1\\mathrm{{st\\,flip}}}} \\sim N^{{{p_fl[0]:.2f}\\pm{np.sqrt(c_fl[0,0]):.2f}}}$')
        nf = np.geomspace(120, 2000, 50)
        ax[1,1].loglog(nf, np.exp(p_fl[1])*nf**p_fl[0], '--', color='#2ca02c', alpha=0.6)
        ax[1,1].loglog(nf, nf**(-0.5/1.4), 'r:', lw=1.8, label='Arzash onset $W^{-1/1.4}=N^{-0.36}$')
    ax[1,1].set_xlabel('Cell number $N$'); ax[1,1].set_ylabel('Strain increment $\\Delta\\gamma$')
    ax[1,1].set_title('(d) First Delaunay flip vs. $W^{-1/1.4}$ onset'); ax[1,1].legend(); ax[1,1].grid(alpha=0.3, which='both')
    plt.tight_layout(); plt.savefig(os.path.join(out_dir, 'fig1_voronoi_fss.png'), dpi=160); plt.close()

    # Fig 2: Matched-criterion comparison of f, Arzash (K-Kc) scaling plots, and non-affinity dGamma
    fig, ax = plt.subplots(2, 2, figsize=(11.0, 8.0))
    # (a) Small-strain [2e-4, 1.5e-2] vs Arzash regime dg*W^(1/1.4) > 1
    ax[0,0].errorbar(Ws, [r['f_dK_med'] for r in vor_main], yerr=[r['f_dK_se'] for r in vor_main],
                     fmt='o-', capsize=3, lw=1.8, color='#1f77b4', label='Voronoi pre-flip $[2\\times 10^{-4}, 1.5\\times 10^{-2}]$')
    if vor_ext_sum:
        ax[0,0].errorbar([r['W'] for r in vor_ext_sum], [r['f_rig_x14_ind_med'] for r in vor_ext_sum],
                         yerr=[r['f_rig_x14_ind_se'] for r in vor_ext_sum], fmt='D--', capsize=3, lw=1.8, color='#17becf',
                         label='Voronoi post-flip rigid ($\\Delta\\gamma W^{1/1.4}>1$)')
    if fib_arz_sum:
        ax[0,0].errorbar([r['W'] for r in fib_arz_sum], [r['f_small_dK_med'] for r in fib_arz_sum],
                         yerr=[r['f_small_dK_se'] for r in fib_arz_sum], fmt='s:', capsize=3, lw=1.6, color='#ff7f0e',
                         label='Fiber Arzash $[2\\times 10^{-4}, 1.5\\times 10^{-2}]$')
        ax[0,0].errorbar([r['W'] for r in fib_arz_sum], [r['f_x14_ind_med'] for r in fib_arz_sum],
                         yerr=[r['f_x14_ind_se'] for r in fib_arz_sum], fmt='s-', capsize=3, lw=2.0, color='#d62728',
                         label='Fiber Arzash ($\\Delta\\gamma W^{1/1.4}>1$)')
    ax[0,0].axhline(1.0, color='k', ls='--', alpha=0.55)
    ax[0,0].axhspan(0.79, 0.85, color='#d62728', alpha=0.12, label='Arzash lit. $0.79$–$0.85$')
    ax[0,0].set_xlabel('$W = N^{1/2}$'); ax[0,0].set_ylabel('Effective exponent $f$')
    ax[0,0].set_title('(a) Small-strain analytic vs. $\\Delta\\gamma W^{1/1.4}>1$ regime')
    ax[0,0].set_ylim(0.55, 1.45); ax[0,0].legend(fontsize=7.3); ax[0,0].grid(alpha=0.3)

    # (b) Arzash FSS scaling plot for Fiber2D Arzash-faithful (f=0.79, nu=1.40)
    f_ref, nu_ref = 0.79, 1.40
    if fib_arz_W:
        cmap_f = plt.cm.plasma(np.linspace(0.1, 0.85, len(fib_arz_W)))
        for col, W in zip(cmap_f, sorted(fib_arz_W.keys())):
            dg, dk = fib_arz_W[W]['rig']
            x = dg * (W ** (1.0 / nu_ref))
            y = dk * (W ** (f_ref / nu_ref))
            ax[0,1].loglog(x, y, 's-', ms=4, color=col, label=f'Fiber W={int(W)}')
        ax[0,1].axvspan(1e-4, 1.0, color='gray', alpha=0.12, label='$x<1$ (FS regime)')
        x1 = np.geomspace(1e-2, 1.0, 20); x2 = np.geomspace(1.0, 6.0, 20)
        ax[0,1].loglog(x1, 0.08 * x1**1.0, 'k--', lw=1.3, label='slope 1.0')
        ax[0,1].loglog(x2, 0.09 * x2**0.79, 'r:', lw=2.0, label='slope 0.79')
    ax[0,1].set_xlabel('$\\Delta\\gamma \\, W^{1/\\nu}$ ($\\nu=1.40$)')
    ax[0,1].set_ylabel('$(K - K_c)/\\rho \\times W^{f/\\nu}$ ($f=0.79$)')
    ax[0,1].set_title('(b) 2D Fiber Arzash scaling plot ($f=0.79, \\nu=1.40$ ref.)')
    ax[0,1].legend(fontsize=7.5, ncol=2); ax[0,1].grid(alpha=0.3, which='both')

    # (c) Arzash-style scaling plot for Voronoi extended-strain (f=1.0 vs f=0.79, nu=1.40)
    src_W = vor_ext_W if vor_ext_W else vor_main_W_fc
    if src_W:
        cmap_v = plt.cm.viridis(np.linspace(0.05, 0.9, len(src_W)))
        for col, W in zip(cmap_v, sorted(src_W.keys())):
            dg, dk = src_W[W]['rig']
            if len(dg) == 0: continue
            ax[1,0].loglog(dg, dk / dg, 'o-', ms=3.5, color=col, label=f'Vor W={int(W)}')
            # Mark median first flip if available
            match = [r for r in vor_ext_sum if int(r['W']) == int(W)]
            if match and np.isfinite(match[0]['first_flip_med']):
                fl = match[0]['first_flip_med']
                idx = np.argmin(np.abs(dg - fl))
                ax[1,0].plot(dg[idx], dk[idx]/dg[idx], 'x', ms=8, mew=2, color='k')
        dg_r = np.geomspace(1e-4, 0.4, 30)
        ax[1,0].loglog(dg_r, 2.15 * dg_r**0.0, 'k--', lw=1.3, label='Linear $f=1$ (const)')
        ax[1,0].loglog(dg_r, 0.95 * dg_r**(-0.21), 'r:', lw=1.8, label='$f=0.79$ (slope $-0.21$)')
        ax[1,0].plot([], [], 'kx', ms=7, mew=1.8, label='Median 1st T1 flip')
    ax[1,0].set_xlabel('$\\Delta\\gamma = \\gamma - \\gamma_c$'); ax[1,0].set_ylabel('Median $(K - K_c)/\\Delta\\gamma$ (rigid states)')
    ax[1,0].set_title('(c) Voronoi $(K-K_c)/\\Delta\\gamma$: pre-flip flat, post-flip T1 + $\\Delta\\gamma^2$')
    ax[1,0].legend(fontsize=7.3, ncol=2); ax[1,0].grid(alpha=0.3, which='both')

    # (d) Non-affinity dGamma(dg, W) across full [1e-4, 0.41] range: Voronoi vs Fiber Arzash
    if src_W:
        cmap_v = plt.cm.viridis(np.linspace(0.05, 0.9, len(src_W)))
        for col, W in zip(cmap_v, sorted(src_W.keys())):
            dg, dG = src_W[W]['dG_rig']
            ax[1,1].loglog(dg, dG, 'o-', ms=3.2, color=col, label=f'Vor W={int(W)}')
    if fib_arz_W:
        cmap_f = plt.cm.autumn(np.linspace(0.0, 0.75, len(fib_arz_W)))
        for col, W in zip(cmap_f, sorted(fib_arz_W.keys())):
            dg, dG = fib_arz_W[W]['dG_rig']
            m = dg >= 4e-4
            ax[1,1].loglog(dg[m], dG[m], 's--', ms=3.5, lw=1.5, color=col, label=f'Fib W={int(W)}')
    ax[1,1].set_xlabel('$\\Delta\\gamma = \\gamma - \\gamma_c$'); ax[1,1].set_ylabel('Median $\\delta\\Gamma$ (rigid states)')
    ax[1,1].set_title('(d) Non-affinity $\\delta\\Gamma(\\Delta\\gamma, W)$: Voronoi vs. 2D Fiber')
    ax[1,1].legend(fontsize=7.2, ncol=2); ax[1,1].grid(alpha=0.3, which='both')
    plt.tight_layout(); plt.savefig(os.path.join(out_dir, 'fig2_exponent_f_and_nonaffinity.png'), dpi=160); plt.close()

    # Fig 3: S(k) low-k suppression (narrowed title!) and C_na(r)
    if sk_data or cna_data:
        fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
        for (tag, N), col, mk in [(('g0', 400), '#1f77b4', 'o'), (('g0', 1024), '#17becf', 's'),
                                   (('gc', 400), '#d62728', '^'), (('gc', 1024), '#ff7f0e', 'D')]:
            if (tag, N) not in sk_data: continue
            kbs = sorted(sk_data[(tag, N)].keys())
            ks = [np.mean([a[0] for a in sk_data[(tag, N)][b]]) for b in kbs]
            sks = [np.mean([a[1] for a in sk_data[(tag, N)][b]]) for b in kbs]
            ax[0].loglog(ks, sks, mk, ms=4, alpha=0.75, color=col, label=f'{tag}, N={N}')
        ax[0].axhline(1.0, color='k', ls='--', alpha=0.6, label='Poisson ($S(k)=1$)')
        ax[0].set_xlabel('Wavevector $k$'); ax[0].set_ylabel('Static structure factor $S(k)$')
        ax[0].set_title('(a) Low-$k$ density suppression in $S(k)$ (flat/upturned as $k\\to 0$)')
        ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3, which='both')

        for (tag, N), col, ls in [(('rig', 400), '#1f77b4', '-'), (('rig', 1024), '#d62728', '--'),
                                   (('flop_ka1e-6', 400), '#2ca02c', ':')]:
            if (tag, N) not in cna_data: continue
            rs = sorted(cna_data[(tag, N)].keys())
            cs = [np.mean(cna_data[(tag, N)][r]) for r in rs]
            ax[1].plot(np.array(rs)/np.sqrt(N), cs, ls, lw=2, color=col, label=f'{tag}, N={N}')
        ax[1].axhline(0, color='k', lw=0.8, alpha=0.5)
        ax[1].set_xlabel('Normalized distance $r/L$'); ax[1].set_ylabel('$C_{\\mathrm{na}}(r)$')
        ax[1].set_title('(b) Extended non-affine correlations ($r/L$ scaling)')
        ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3)
        plt.tight_layout(); plt.savefig(os.path.join(out_dir, 'fig3_hyperuniformity_and_cna.png'), dpi=160); plt.close()

    # Fig 4: Two-step kappa_A > 0 scaling and back-straining lambda (accurate attribution!)
    if ts_data:
        fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2))
        N = sorted(ts_data.keys())[0]
        kas = sorted(ts_data[N].keys())
        um = [np.median([d['u'] for d in ts_data[N][k]]) for k in kas]
        est = [np.median([d['Est'] for d in ts_data[N][k]]) for k in kas]
        esf = [np.median([d['Esf'] for d in ts_data[N][k]]) for k in kas]
        sg = [np.median([d['sig'] for d in ts_data[N][k]]) for k in kas]
        ax[0].loglog(kas, um, 'o-', label='$u^*_{\\mathrm{med}}$ (ZBL/MF: $1/3$)')
        ax[0].loglog(kas, sg, 's-', label='$\\sigma_c$ (ZBL/MF: $2/3$)')
        ax[0].loglog(kas, esf, '^-', label='$E_{\\mathrm{soft}}$ (ZBL/MF: $1$)')
        ax[0].loglog(kas, est, 'v-', label='$E_{\\mathrm{stiff}}$ (ZBL/MF: $4/3$)')
        ka_r = np.geomspace(min(kas), max(kas), 20)
        ax[0].loglog(ka_r, 0.08*ka_r**(1/3), 'k--', alpha=0.4)
        ax[0].loglog(ka_r, 0.08*ka_r**(2/3), 'k--', alpha=0.4)
        ax[0].loglog(ka_r, 0.005*ka_r**(1.0), 'k--', alpha=0.4)
        ax[0].set_xlabel('$\\kappa_A$'); ax[0].set_ylabel('Critical observable at $\\gamma_c$')
        ax[0].set_title(f'(a) Two-step $\\kappa_A \\to 0^+$ scaling ($N={N}$, shared with ZBL 2025)')
        ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3, which='both')

        if N in back_data:
            for ka in sorted(back_data[N].keys()):
                bds = sorted(back_data[N][ka].keys())
                Ks = [np.median([x[0] for x in back_data[N][ka][b]]) for b in bds]
                ax[1].loglog(bds, Ks, 'o-', label=f'$\\kappa_A={ka:.0e}$')
            bdr = np.geomspace(3e-3, 0.14, 20)
            ax[1].loglog(bdr, 1e-7*bdr**(-1.5), 'k--', lw=1.8, label='ZBL/Pandit/MF $\\lambda=3/2$')
            ax[1].loglog(bdr, 1e-7*bdr**(-1.85), 'r:', lw=1.8, label='Arzash 2020 $\\lambda=1.85$')
        ax[1].set_xlabel('$\\gamma_c - \\gamma$'); ax[1].set_ylabel('Subcritical modulus $K$')
        ax[1].set_title(f'(b) Subcritical stiffening $K \\sim \\kappa_A (\\gamma_c - \\gamma)^{{-\\lambda}}$ ($N={N}$)')
        ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3, which='both')
        plt.tight_layout(); plt.savefig(os.path.join(out_dir, 'fig4_twostep_and_lambda.png'), dpi=160); plt.close()

    print(f"Saved summary.json and figures to {out_dir}")
    print(json.dumps(summary['voronoi_fss_fits'], indent=2))

if __name__ == '__main__':
    main()
