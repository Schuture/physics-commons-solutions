#!/usr/bin/env python3
"""Analysis utilities for PC-014571: Rényi entropy scaling, TEE fits, and momentum-resolved ES."""
import glob
import json
import math
import os
import sys
import numpy as np


def linear_fit_gamma(x, y):
    """Fit S = c * x - gamma via OLS; return c, gamma, std_err_gamma, residuals, R2."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if len(x) < 2:
        return None
    A = np.vstack([x, np.ones_like(x)]).T
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    c, intercept = coef
    gamma = -intercept
    yhat = c * x + intercept
    resid = y - yhat
    rss = float(np.sum(resid ** 2))
    tss = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - rss / tss if tss > 0 else 1.0
    if len(x) > 2:
        s2 = rss / (len(x) - 2)
        cov = s2 * np.linalg.inv(A.T @ A)
        se_c = float(np.sqrt(cov[0, 0]))
        se_g = float(np.sqrt(cov[1, 1]))
    else:
        se_c, se_g = float('nan'), float('nan')
    return {
        'c': float(c), 'se_c': se_c,
        'gamma': float(gamma), 'se_gamma': se_g,
        'r2': float(r2),
        'rmse': float(np.sqrt(rss / len(x))),
        'n': int(len(x)),
        'x': x.tolist(), 'y': y.tolist(), 'resid': resid.tolist(),
    }


def summarize_json_dir(data_dir):
    rows = []
    for path in sorted(glob.glob(os.path.join(data_dir, '*.json'))):
        if path.endswith('_es.json'):
            continue
        with open(path) as f:
            d = json.load(f)
        if 'chi_scan' not in d:
            continue
        p = d['params']
        last = d['chi_scan'][-1]
        rows.append((path, p, last, d['chi_scan']))
    return rows


def analyze_es_momentum(es_path, n_bins=None, top_eps=8.0):
    """Print momentum-resolved ES grouped by charge sector Q_L and quantized k_y."""
    with open(es_path) as f:
        d = json.load(f)
    p = d['params']
    Ly = p['Ly']
    mom = d.get('momentum')
    if not mom:
        print(f"No momentum ES in {es_path}")
        return None
    print(f"=== Momentum ES: {os.path.basename(es_path)} (Ly={Ly}, U={p['U']}, nu={p['nu']:.2f}, nu*={p['nu_star']:.2f}, |ov|={mom['ov_abs']:.5f}, te={mom['trunc_err_eps']:.2e}) ===")
    levels = [lv for lv in mom['levels'] if lv['eps'] <= top_eps]
    # Snap k_y to nearest 2*pi*m/Ly (so k_over_pi to 2*m/Ly)
    qs = sorted(set(lv['Q'] for lv in levels))
    # Shift Q by median/minimum eps Q so Q_rel = 0 is the lowest-eps sector
    q_min_eps = min(levels, key=lambda lv: lv['eps'])['Q']
    summary = {}
    for q in qs:
        sub = [lv for lv in levels if lv['Q'] == q]
        if len(sub) < 1:
            continue
        buckets = {}
        for lv in sub:
            m = int(round(lv['k_over_pi'] * Ly / 2.0)) % Ly
            # Map to (-Ly/2, Ly/2]
            if m > Ly // 2:
                m -= Ly
            buckets.setdefault(m, []).append((lv['eps'], lv['k_over_pi'] * Ly / 2.0))
        summary[q - q_min_eps] = buckets
        line = f"  Q_rel={q - q_min_eps:+d} (Q={q}, n={len(sub)}): "
        parts = []
        for m in sorted(buckets.keys()):
            eps_list = sorted(x[0] for x in buckets[m])
            parts.append(f"m={m:+d}:[{', '.join(f'{e:.2f}' for e in eps_list[:5])}]")
        print(line + " ".join(parts))
    return summary


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: analyze_pc014571.py <es_json_or_dir>")
        sys.exit(0)
    target = sys.argv[1]
    if os.path.isfile(target):
        analyze_es_momentum(target)
    else:
        for path, p, last, _ in summarize_json_dir(target):
            sc = last['S_col_mean']
            xi_val = last.get('xi_phys', last.get('xi', float('nan')))
            print(f"{os.path.basename(path):35s} q={p['q']} Ly={p['Ly']:2d} U={p['U']:4.0f} nb={p['n_b']:.4f} "
                  f"chi={last['chi']:4d} E={last['E']:.8f} xi={xi_val:.3f} "
                  f"S=[{sc['S_vn']:.4f},{sc['S_2']:.4f},{sc['S_5']:.4f},{sc['S_inf']:.4f}] tr={last['max_trunc_err']:.1e}")
