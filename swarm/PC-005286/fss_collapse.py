#!/usr/bin/env python3
"""Matched-criterion finite-size scaling (FSS) comparison and (K - Kc) collapse
for 2D Voronoi tissue (K_A = 0, p0 = 3.84) vs. 2D diluted triangular fiber networks (z = 3.3).

Directly addresses:
  1. Same small-strain estimator [2e-4, 1.5e-2] applied to both Voronoi and Fiber2D
     (demonstrating single-branch finite-size analyticity f ~ 1 near onset in both).
  2. Matched Arzash et al. (arXiv:2004.09582) FSS criterion |dg| * W^(1/nu) > 1
     (at reference nu = 1.40 and sensitivity across nu in {1.0, 1.2, 1.4, 1.6})
     and fixed large-strain windows [0.05, 0.41] / [0.072, 0.41].
  3. Explicit edge-flip handling in Voronoi:
       - Policy A: pre-flip elastic branch only (dg < dg_1st_flip)
       - Policy B: post-flip rigid states (strict small steps dgpost=2e-3, K > 0.01)
       - Policy C: all realizations unfiltered (including plastically yielded K <= 0.01)
  4. Direct FSS collapse of (K - Kc) * W^(f/nu) vs dg * W^(1/nu) (Arzash Eq. 10)
     and identifiability profile for correlation-length exponent nu.
"""
import json, os, sys
from collections import defaultdict
import numpy as np
from scipy.optimize import curve_fit

def boot_se(arr, fn=np.median, nboot=2000, seed=42):
    arr = np.asarray(arr, float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return np.nan, np.nan
    val = float(fn(arr))
    if len(arr) < 2:
        return val, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(nboot, len(arr)))
    vals = np.array([fn(arr[i]) for i in idx])
    return val, float(np.std(vals, ddof=1))

def load_vor(fn):
    sams, cur = {}, defaultdict(list)
    if not os.path.exists(fn):
        return sams, cur
    with open(fn) as f:
        for l in f:
            if l.startswith('#') or not l.strip():
                continue
            p = l.strip().split(',')
            if p[0] == 'SAMPLE':
                if p[-1] in ('ALREADY_RIGID', 'NOT_FOUND'):
                    continue
                sams[int(p[5])] = {
                    'N': int(p[1]), 'W': float(np.sqrt(int(p[1]))),
                    'p0': float(p[2]), 'gc': float(p[6]),
                    'Kc_raw': float(p[7]), 'sig_c': float(p[9]),
                }
            elif p[0] == 'CURVE':
                cur[int(p[5])].append({
                    'dg': float(p[6]), 'gamma': float(p[7]),
                    'sig': float(p[8]), 'K': float(p[9]), 'dG': float(p[10]),
                    'fl_s': int(p[14]), 'fl_p': int(p[15]),
                    'ok': bool(int(p[16])) and bool(int(p[17])),
                    'psi': float(p[18]) if len(p) > 18 else np.nan,
                })
    # Drop spurious transient-floppy triggers where K never exceeds 1e-4 in first 5 points
    for s in list(sams.keys()):
        rows = sorted(cur[s], key=lambda r: r['dg'])
        if not rows or max(r['K'] for r in rows[:5]) < 1e-4:
            del sams[s]
    return sams, cur

def load_fib(fn):
    sams, cur = {}, defaultdict(list)
    if not os.path.exists(fn):
        return sams, cur
    with open(fn) as f:
        for l in f:
            if l.startswith('#') or not l.strip():
                continue
            p = l.strip().split(',')
            if p[0] == 'SAMPLE':
                W = int(p[1]); s = int(p[3]); rho = float(p[7])
                sams[s] = {
                    'W': float(W), 'N': W * W, 'gc': float(p[4]),
                    'Kc_raw': float(p[5]) / rho, 'dG_c': float(p[6]), 'rho': rho,
                    'z_eff': float(p[8]) if len(p) > 8 else np.nan,
                }
            elif p[0] == 'CURVE':
                s = int(p[3])
                scv = bool(int(p[8])) if len(p) > 8 else True
                pcv = bool(int(p[9])) if len(p) > 9 else True
                cur[s].append({
                    'dg': float(p[4]), 'sig': float(p[5]), 'K': float(p[6]),
                    'dG': float(p[7]), 'ok': scv and pcv,
                })
    return sams, cur

def fit_Kc_and_small_vor(rows):
    """Estimate sample Kc, linear slope c1, and small-strain f_dK on clean pre-flip branch."""
    rows = sorted(rows, key=lambda r: r['dg'])
    fl = next((r['dg'] for r in rows if r['fl_s'] > 0 or r['fl_p'] > 0), np.inf)
    sub = [(r['dg'], r['K']) for r in rows if r['ok'] and 1e-4 <= r['dg'] <= min(0.015, 0.9 * fl) and r['K'] > 0.01]
    if len(sub) < 5:
        return np.nan, np.nan, np.nan, fl
    d = np.array([a[0] for a in sub]); k = np.array([a[1] for a in sub])
    X = np.column_stack([np.ones_like(d), d, d * d])
    c, *_ = np.linalg.lstsq(X, k, rcond=None)
    Kc, c1 = float(c[0]), float(c[1])
    dK = np.diff(k) / np.diff(d); dm = np.sqrt(d[:-1] * d[1:])
    m = (dK > 0) & (dm >= 2e-4) & (dm <= 0.015)
    f_dK = float(1.0 + np.polyfit(np.log(dm[m]), np.log(dK[m]), 1)[0]) if m.sum() >= 3 else np.nan
    return Kc, c1, f_dK, fl

def fit_Kc_and_small_fib(rows, rho):
    """Estimate sample Kc/rho, linear slope c1, and small-strain f_dK on [2e-4, 1.5e-2] (same Voronoi estimator).
    Strictly uses only converged points (r['ok'] == True)."""
    rows = [r for r in sorted(rows, key=lambda r: r['dg']) if r['ok']]
    if len(rows) < 6:
        return np.nan, np.nan, np.nan
    dgs = np.array([r['dg'] for r in rows])
    Ks = np.array([r['K'] / rho for r in rows])
    # Filter clearly rigid points (K/rho > 2e-3) to avoid cusp-delay points right at bisection boundary
    m_rig = Ks > 2e-3
    if m_rig.sum() < 6:
        m_rig = Ks > 1e-4
    if m_rig.sum() < 6:
        return np.nan, np.nan, np.nan
    dgs_r, Ks_r = dgs[m_rig], Ks[m_rig]
    # Linear extrapolation of Kc from converged points in [2e-4, 2.3e-3] (fallback: first 5 rigid points)
    m0 = (dgs_r >= 2e-4) & (dgs_r <= 2.3e-3)
    if m0.sum() >= 3:
        p = np.polyfit(dgs_r[m0], Ks_r[m0], 1)
        Kc, c1 = float(max(0.0, p[1])), float(p[0])
    else:
        p = np.polyfit(dgs_r[:5], Ks_r[:5], 1)
        Kc, c1 = float(max(0.0, p[1])), float(p[0])
    # Exact same Voronoi derivative estimator on [2e-4, 1.5e-2]
    m_sub = (dgs_r >= 1e-4) & (dgs_r <= 0.025)
    f_dK = np.nan
    if m_sub.sum() >= 5:
        ds, ks = dgs_r[m_sub], Ks_r[m_sub]
        dK = np.diff(ks) / np.diff(ds); dm = np.sqrt(ds[:-1] * ds[1:])
        m = (dK > 0) & (dm >= 2e-4) & (dm <= 0.015)
        if m.sum() >= 3:
            f_dK = float(1.0 + np.polyfit(np.log(dm[m]), np.log(dK[m]), 1)[0])
    return Kc, c1, f_dK

def collapse_residual(curves_by_W, f, nu, x_lo=0.0, x_hi=1e9, min_pts=3):
    """Interpolated log-space variance of Y = (K-Kc)*W^(f/nu) vs X = dg*W^(1/nu) across system sizes W."""
    Ws = sorted(curves_by_W.keys())
    if len(Ws) < 2:
        return 1e9
    scaled = {}
    xmins, xmaxs = [], []
    for W in Ws:
        dgs, ys = curves_by_W[W]
        x = dgs * (W ** (1.0 / nu))
        y = ys * (W ** (f / nu))
        m = (x >= x_lo) & (x <= x_hi) & np.isfinite(y) & (y > 0)
        if m.sum() < min_pts:
            return 1e9
        lx, ly = np.log(x[m]), np.log(y[m])
        scaled[W] = (lx, ly)
        xmins.append(lx[0]); xmaxs.append(lx[-1])
    lo, hi = max(xmins), min(xmaxs)
    if hi <= lo + 0.25:
        return 1e9
    grid = np.linspace(lo, hi, 40)
    mat = np.array([np.interp(grid, scaled[W][0], scaled[W][1]) for W in Ws])
    return float(np.mean(np.var(mat, axis=0)))

def analyze_vor_set(files, tag):
    by_W = {}
    summary = []
    for fn in files:
        sams, cur = load_vor(fn)
        if not sams:
            continue
        N = next(iter(sams.values()))['N']
        W = float(np.sqrt(N))
        Kcs, c1s, f_small, fl_list = [], [], [], []
        by_dg_pre, by_dg_rig, by_dg_all, by_dg_dG_rig = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
        f_x1_rig, f_05_rig, f_07_rig = {nu: [] for nu in [1.0, 1.2, 1.4, 1.6]}, [], []
        flips_by_dg = defaultdict(list)
        n_yielded_015, n_yielded_max = 0, 0
        n_surv_pre_x1 = 0
        dg_cut14 = 1.0 / (W ** (1.0 / 1.4))

        for s in sorted(sams.keys()):
            rows = sorted(cur[s], key=lambda r: r['dg'])
            Kc, c1, fd, fl = fit_Kc_and_small_vor(rows)
            if not np.isfinite(Kc):
                continue
            Kcs.append(Kc); c1s.append(c1); fl_list.append(fl)
            if np.isfinite(fd): f_small.append(fd)
            if fl > dg_cut14: n_surv_pre_x1 += 1
            if any(r['K'] <= 0.01 for r in rows if r['dg'] >= 0.01 and r['dg'] <= 0.15): n_yielded_015 += 1
            if any(r['K'] <= 0.01 for r in rows if r['dg'] >= 0.01): n_yielded_max += 1
            cum_fl = 0
            for r in rows:
                cum_fl += r['fl_s'] + r['fl_p']
                flips_by_dg[r['dg']].append(cum_fl)
                if not r['ok']:
                    continue
                dk = r['K'] - Kc
                by_dg_all[r['dg']].append(dk)
                if r['K'] > 0.01:
                    by_dg_rig[r['dg']].append(dk)
                    by_dg_dG_rig[r['dg']].append(r['dG'])
                    if r['dg'] < fl * 0.99:
                        by_dg_pre[r['dg']].append(dk)
            # Per-sample power-law fits on Policy B (rigid states K > 0.01)
            for nu in [1.0, 1.2, 1.4, 1.6]:
                cut = 1.0 / (W ** (1.0 / nu))
                pts = [(r['dg'], r['K'] - Kc) for r in rows if r['ok'] and r['dg'] >= cut and r['K'] > 0.01 and r['K'] - Kc > 0]
                if len(pts) >= 3:
                    f_x1_rig[nu].append(float(np.polyfit(np.log([a[0] for a in pts]), np.log([a[1] for a in pts]), 1)[0]))
            for lst, lo in [(f_05_rig, 0.05), (f_07_rig, 0.072)]:
                pts = [(r['dg'], r['K'] - Kc) for r in rows if r['ok'] and r['dg'] >= lo and r['K'] > 0.01 and r['K'] - Kc > 0]
                if len(pts) >= 3:
                    lst.append(float(np.polyfit(np.log([a[0] for a in pts]), np.log([a[1] for a in pts]), 1)[0]))

        min_n = 2 if len(Kcs) >= 2 else 1
        dgs_r = np.array([d for d in sorted(by_dg_rig.keys()) if len(by_dg_rig[d]) >= min_n])
        ys_r = np.array([np.median(by_dg_rig[d]) for d in dgs_r])
        dgs_p = np.array([d for d in sorted(by_dg_pre.keys()) if len(by_dg_pre[d]) >= min_n])
        ys_p = np.array([np.median(by_dg_pre[d]) for d in dgs_p])
        dgs_a = np.array([d for d in sorted(by_dg_all.keys()) if len(by_dg_all[d]) >= min_n])
        ys_a = np.array([np.median(by_dg_all[d]) for d in dgs_a])

        def ens_slope(dgs, ys, lo, hi=1.0):
            m = (dgs >= lo) & (dgs <= hi) & np.isfinite(ys) & (ys > 0)
            if m.sum() < 3: return np.nan, np.nan, int(m.sum())
            p, cov = np.polyfit(np.log(dgs[m]), np.log(ys[m]), 1, cov=True)
            return float(p[0]), float(np.sqrt(cov[0, 0])), int(m.sum())

        f_ens_x14, f_ens_x14_se, m_x14 = ens_slope(dgs_r, ys_r, dg_cut14)
        f_ens_05, f_ens_05_se, m_05 = ens_slope(dgs_r, ys_r, 0.05)
        f_ens_all_x14, _, _ = ens_slope(dgs_a, ys_a, dg_cut14)
        f_ind14_med, f_ind14_se = boot_se(f_x1_rig[1.4], np.median)
        f_ind05_med, f_ind05_se = boot_se(f_05_rig, np.median)
        f_sm_med, f_sm_se = boot_se(f_small, np.median)
        c1_m, c1_se = boot_se(c1s, np.mean)
        kc_m, kc_se = boot_se(Kcs, np.mean)
        fl_med = float(np.median(fl_list)) if fl_list else np.nan
        max_dg = float(dgs_r[-1]) if len(dgs_r) else np.nan
        cum_fl_max = float(np.median(flips_by_dg[max_dg])) if max_dg in flips_by_dg else np.nan

        by_W[W] = {
            'rig': (dgs_r, ys_r), 'pre': (dgs_p, ys_p), 'all': (dgs_a, ys_a),
            'dG_rig': (dgs_r, np.array([np.median(by_dg_dG_rig[d]) for d in dgs_r])),
        }
        summary.append({
            'tag': tag, 'N': int(N), 'W': W, 'n': len(Kcs),
            'Kc_mean': kc_m, 'Kc_se': kc_se, 'c1_mean': c1_m, 'c1_se': c1_se,
            'f_small_dK_med': f_sm_med, 'f_small_dK_se': f_sm_se,
            'first_flip_med': fl_med, 'first_flip_x14': float(fl_med * W**(1/1.4)) if np.isfinite(fl_med) else np.nan,
            'frac_pre_surv_x14': float(n_surv_pre_x1 / max(1, len(Kcs))),
            'frac_yielded_015': float(n_yielded_015 / max(1, len(Kcs))),
            'frac_yielded_max': float(n_yielded_max / max(1, len(Kcs))),
            'cum_flips_med_at_maxdg': cum_fl_max,
            'dg_cut_nu14': dg_cut14, 'max_dg': max_dg, 'max_x14': float(max_dg * W**(1/1.4)),
            'f_rig_x14_ind_med': f_ind14_med, 'f_rig_x14_ind_se': f_ind14_se,
            'f_rig_x14_ind_iqr': [float(x) for x in np.percentile(f_x1_rig[1.4], [25, 75])] if len(f_x1_rig[1.4]) >= 2 else [np.nan, np.nan],
            'n_rig_x14_ind': len(f_x1_rig[1.4]),
            'f_rig_x14_ens': f_ens_x14, 'f_rig_x14_ens_se': f_ens_x14_se, 'm_pts_x14': m_x14,
            'f_rig_05_ind_med': f_ind05_med, 'f_rig_05_ind_se': f_ind05_se,
            'f_rig_05_ens': f_ens_05, 'f_rig_05_ens_se': f_ens_05_se,
            'f_all_x14_ens': f_ens_all_x14,
            'f_rig_by_nu_ind_med': {str(nu): (float(np.median(v)) if v else np.nan) for nu, v in f_x1_rig.items()},
        })
    return summary, by_W

def analyze_fib_set(files, tag):
    by_W = {}
    summary = []
    for fn in files:
        sams, cur = load_fib(fn)
        if not sams:
            continue
        W = next(iter(sams.values()))['W']
        Kcs, c1s, f_small, dG8 = [], [], [], []
        by_dg, by_dg_dG = defaultdict(list), defaultdict(list)
        f_x1 = {nu: [] for nu in [1.0, 1.2, 1.4, 1.6]}
        f_05, f_07 = [], []
        dg_cut14 = 1.0 / (W ** (1.0 / 1.4))
        n_pts_tot, n_pts_unconv = 0, 0
        n_kc_tot, n_kc_unconv = 0, 0

        for s in sorted(sams.keys()):
            rho = sams[s]['rho']
            rows = sorted(cur[s], key=lambda r: r['dg'])
            for r in rows:
                n_pts_tot += 1
                if not r['ok']:
                    n_pts_unconv += 1
                if 2e-4 <= r['dg'] <= 2.3e-3:
                    n_kc_tot += 1
                    if not r['ok']:
                        n_kc_unconv += 1
            Kc, c1, fd = fit_Kc_and_small_fib(rows, rho)
            if not np.isfinite(Kc):
                continue
            Kcs.append(Kc); c1s.append(c1)
            if np.isfinite(fd): f_small.append(fd)
            for r in rows:
                if not r['ok']:
                    continue
                if abs(r['dg'] - 8e-4) < 1e-4:
                    dG8.append(r['dG'])
                by_dg_dG[r['dg']].append(r['dG'])
                if r['K'] / rho - Kc > 0:
                    by_dg[r['dg']].append(r['K'] / rho - Kc)
            for nu in [1.0, 1.2, 1.4, 1.6]:
                cut = 1.0 / (W ** (1.0 / nu))
                pts = [(r['dg'], r['K'] / rho - Kc) for r in rows if r['ok'] and r['dg'] >= cut and r['K'] / rho - Kc > 0]
                if len(pts) >= 3:
                    f_x1[nu].append(float(np.polyfit(np.log([a[0] for a in pts]), np.log([a[1] for a in pts]), 1)[0]))
            for lst, lo in [(f_05, 0.05), (f_07, 0.072)]:
                pts = [(r['dg'], r['K'] / rho - Kc) for r in rows if r['ok'] and r['dg'] >= lo and r['K'] / rho - Kc > 0]
                if len(pts) >= 3:
                    lst.append(float(np.polyfit(np.log([a[0] for a in pts]), np.log([a[1] for a in pts]), 1)[0]))

        dgs = np.array([d for d in sorted(by_dg.keys()) if len(by_dg[d]) >= 2])
        ys = np.array([np.median(by_dg[d]) for d in dgs])
        def ens_slope(lo, hi=1.0):
            m = (dgs >= lo) & (dgs <= hi) & (ys > 0)
            if m.sum() < 3: return np.nan, np.nan, int(m.sum())
            p, cov = np.polyfit(np.log(dgs[m]), np.log(ys[m]), 1, cov=True)
            return float(p[0]), float(np.sqrt(cov[0, 0])), int(m.sum())

        f_ens_x14, f_ens_x14_se, m_x14 = ens_slope(dg_cut14)
        f_ens_05, f_ens_05_se, _ = ens_slope(0.05)
        f_ind14_med, f_ind14_se = boot_se(f_x1[1.4], np.median)
        f_ind05_med, f_ind05_se = boot_se(f_05, np.median)
        f_sm_med, f_sm_se = boot_se(f_small, np.median)
        kc_m, kc_se = boot_se(Kcs, np.mean)
        c1_m, c1_se = boot_se(c1s, np.mean)
        dG8_m, dG8_se = boot_se(dG8, np.median)
        max_dg = float(dgs[-1]) if len(dgs) else np.nan

        by_W[W] = {
            'rig': (dgs, ys),
            'dG_rig': (dgs, np.array([np.median(by_dg_dG[d]) for d in dgs])),
        }
        summary.append({
            'tag': tag, 'W': W, 'N': int(W * W), 'n': len(Kcs),
            'n_pts_total': n_pts_tot, 'n_pts_unconv': n_pts_unconv,
            'n_kc_win_total': n_kc_tot, 'n_kc_win_unconv': n_kc_unconv,
            'Kc_rho_mean': kc_m, 'Kc_rho_se': kc_se, 'c1_mean': c1_m, 'c1_se': c1_se,
            'dG_8e4_med': dG8_m, 'dG_8e4_se': dG8_se,
            'f_small_dK_med': f_sm_med, 'f_small_dK_se': f_sm_se,
            'dg_cut_nu14': dg_cut14, 'max_dg': max_dg, 'max_x14': float(max_dg * W**(1/1.4)),
            'f_x14_ind_med': f_ind14_med, 'f_x14_ind_se': f_ind14_se,
            'f_x14_ind_iqr': [float(x) for x in np.percentile(f_x1[1.4], [25, 75])] if len(f_x1[1.4]) >= 2 else [np.nan, np.nan],
            'n_x14_ind': len(f_x1[1.4]),
            'f_x14_ens': f_ens_x14, 'f_x14_ens_se': f_ens_x14_se, 'm_pts_x14': m_x14,
            'f_05_ind_med': f_ind05_med, 'f_05_ind_se': f_ind05_se,
            'f_05_ens': f_ens_05, 'f_05_ens_se': f_ens_05_se,
            'f_by_nu_ind_med': {str(nu): (float(np.median(v)) if v else np.nan) for nu, v in f_x1.items()},
        })
    return summary, by_W

def run_collapse_suite(curves_by_W, label, x_lo=0.0):
    res = {'label': label, 'Ws': sorted(curves_by_W.keys()), 'x_lo': x_lo, 'benchmarks': {}}
    for f_t, nu_t, name in [
        (1.00, 0.50, 'MF_f1_nu0.5'),
        (1.00, 1.00, 'Analytic_f1_nu1.0'),
        (1.00, 1.40, 'Analytic_f1_nu1.4'),
        (0.79, 1.40, 'FiberTL_f0.79_nu1.40'),
        (0.85, 1.425, 'FiberPD_f0.85_nu1.425'),
        (0.43, 1.215, 'FT2D_f0.43_nu1.215'),
    ]:
        res['benchmarks'][name] = collapse_residual(curves_by_W, f_t, nu_t, x_lo=x_lo)
    # Hyperscaling f = 2*nu - 2
    bh = (1e9, np.nan, np.nan)
    for nu in np.linspace(1.05, 1.75, 141):
        f = 2.0 * nu - 2.0
        r = collapse_residual(curves_by_W, f, nu, x_lo=x_lo)
        if r < bh[0]: bh = (r, float(f), float(nu))
    res['best_hyperscaling'] = {'f': bh[1], 'nu': bh[2], 'residual': bh[0]}
    # Free 2D scan and nu-identifiability profile over expanded range f in [0.20, 1.30], nu in [0.5, 2.0]
    bf = (1e9, np.nan, np.nan)
    nu_profile = {}
    for nu in [0.5, 0.75, 1.0, 1.2, 1.4, 1.6, 2.0]:
        best_at_nu = (1e9, np.nan)
        for f in np.linspace(0.20, 1.30, 221):
            r = collapse_residual(curves_by_W, f, nu, x_lo=x_lo)
            if r < best_at_nu[0]: best_at_nu = (r, float(f))
            if r < bf[0]: bf = (r, float(f), float(nu))
        nu_profile[str(nu)] = {'best_f': best_at_nu[1], 'residual': best_at_nu[0]}
    res['best_free'] = {'f': bf[1], 'nu': bf[2], 'residual': bf[0], 'scan_f': [0.20, 1.30], 'scan_nu': [0.5, 2.0]}
    res['nu_profile'] = nu_profile
    return res

def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else 'data'
    out_json = sys.argv[2] if len(sys.argv) > 2 else None

    vor_main_files = [os.path.join(data_dir, f'vor_p384_N{N}.csv') for N in [64, 144, 256, 400, 625, 1024, 1600]]
    vor_ext_files = [os.path.join(data_dir, f'vor_ext_p384_N{N}.csv') for N in [144, 256, 400, 625, 1024, 1600]]
    fib_leg_files = [os.path.join(data_dir, f'fib_z33_W{W}.csv') for W in [14, 20, 28]]
    fib_arz_files = [os.path.join(data_dir, f'fib_arz_z33_W{W}.csv') for W in [14, 20, 28, 40]]

    vor_main_sum, vor_main_W = analyze_vor_set(vor_main_files, 'vor_main')
    vor_ext_sum, vor_ext_W = analyze_vor_set(vor_ext_files, 'vor_ext')
    fib_leg_sum, fib_leg_W = analyze_fib_set(fib_leg_files, 'fib_legacy')
    fib_arz_sum, fib_arz_W = analyze_fib_set(fib_arz_files, 'fib_arzash')

    print("=== 1. SAME SMALL-STRAIN WINDOW [2e-4, 1.5e-2] (DERIVATIVE ESTIMATOR f_dK) ===")
    for lbl, rows in [('Voronoi main (pre-flip)', vor_main_sum), ('Voronoi ext (pre-flip)', vor_ext_sum),
                      ('Fiber legacy', fib_leg_sum), ('Fiber Arzash', fib_arz_sum)]:
        if not rows: continue
        print(f"  {lbl}:")
        for r in rows:
            print(f"    W={r['W']:4.0f} (n={r['n']:2d}): f_dK[2e-4,1.5e-2]={r['f_small_dK_med']:.4f}±{r['f_small_dK_se']:.4f} | c1_mean={r['c1_mean']:.4f}±{r['c1_se']:.4f}")

    print("\n=== 2. MATCHED ARZASH FSS REGIME |dg|*W^(1/1.4) > 1 (AND [0.05, 0.41]) ===")
    print("  [Voronoi extended-strain, strict dgpost=2e-3, Policy B = rigid states K>0.01]:")
    for r in vor_ext_sum:
        print(f"    W={r['W']:2.0f} (N={r['N']:4d}, n={r['n']:2d}, cut={r['dg_cut_nu14']:.3f}, max_x={r['max_x14']:.2f}): "
              f"pre_surv(x>1)={r['frac_pre_surv_x14']:.2f}, yld={r['frac_yielded_max']:.2f}, fl_max={r['cum_flips_med_at_maxdg']:.0f} | "
              f"x>1: f_ind={r['f_rig_x14_ind_med']:.3f}±{r['f_rig_x14_ind_se']:.3f} (IQR={np.round(r['f_rig_x14_ind_iqr'],3)}), f_ens={r['f_rig_x14_ens']:.3f}±{r['f_rig_x14_ens_se']:.3f} | "
              f"[.05,.41] f_ind={r['f_rig_05_ind_med']:.3f}±{r['f_rig_05_ind_se']:.3f}, f_ens={r['f_rig_05_ens']:.3f}")

    print("  [Fiber2D Arzash-faithful, z=3.3 (strictly converged points only)]:")
    for r in fib_arz_sum:
        print(f"    W={r['W']:2.0f} (n={r['n']:2d}, unconv={r['n_pts_unconv']}/{r['n_pts_total']}, kc_unconv={r['n_kc_win_unconv']}/{r['n_kc_win_total']}, cut={r['dg_cut_nu14']:.3f}, max_x={r['max_x14']:.2f}): "
              f"Kc/rho={r['Kc_rho_mean']:.4f}±{r['Kc_rho_se']:.4f}, dG8={r['dG_8e4_med']:.1f} | "
              f"x>1: f_ind={r['f_x14_ind_med']:.3f}±{r['f_x14_ind_se']:.3f} (IQR={np.round(r['f_x14_ind_iqr'],3)}), f_ens={r['f_x14_ens']:.3f}±{r['f_x14_ens_se']:.3f} | "
              f"[.05,.41] f_ind={r['f_05_ind_med']:.3f}±{r['f_05_ind_se']:.3f}, f_ens={r['f_05_ens']:.3f}")

    collapses = {}
    print("\n=== 3. DIRECT FSS COLLAPSE OF (K - Kc)*W^(f/nu) vs dg*W^(1/nu) ===")
    for key, curves, xlo in [
        ('vor_ext_rig_full', {W: v['rig'] for W, v in vor_ext_W.items()}, 0.0),
        ('vor_ext_rig_x03', {W: v['rig'] for W, v in vor_ext_W.items()}, 0.3),
        ('vor_main_rig_full', {W: v['rig'] for W, v in vor_main_W.items()}, 0.0),
        ('fib_arz_full', {W: v['rig'] for W, v in fib_arz_W.items()}, 0.0),
        ('fib_arz_x03', {W: v['rig'] for W, v in fib_arz_W.items()}, 0.3),
    ]:
        if len(curves) < 2: continue
        c = run_collapse_suite(curves, key, x_lo=xlo)
        collapses[key] = c
        print(f"\n  [{key}] Ws={c['Ws']} (x >= {xlo}):")
        for bname, bval in c['benchmarks'].items():
            print(f"    {bname:24s}: res = {bval:.5e}")
        print(f"    Best hyperscaling       : f={c['best_hyperscaling']['f']:.3f}, nu={c['best_hyperscaling']['nu']:.3f}, res={c['best_hyperscaling']['residual']:.5e}")
        print(f"    Best free               : f={c['best_free']['f']:.3f}, nu={c['best_free']['nu']:.3f}, res={c['best_free']['residual']:.5e}")
        prof_str = "  ".join(f"nu={k}:f={v['best_f']:.2f}({v['residual']:.2e})" for k, v in c['nu_profile'].items())
        print(f"    nu-profile              : {prof_str}")

    if out_json:
        payload = {
            'vor_main': vor_main_sum, 'vor_ext': vor_ext_sum,
            'fib_legacy': fib_leg_sum, 'fib_arzash': fib_arz_sum,
            'collapses': collapses,
        }
        with open(out_json, 'w') as f:
            json.dump(payload, f, indent=2)
        print(f"\nSaved FSS comparison JSON to {out_json}")

if __name__ == '__main__':
    main()
