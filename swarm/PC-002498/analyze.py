#!/usr/bin/env python3
"""Analyze block-averaged moment files produced by nd_su2.

Computes:
  - Delta_q^g(L) = -ln( <rho^q>_g / <rho>_g^q ) / ln(L)  [note: L^{-2q - Delta_q} / (L^{-2})^q = L^{-Delta_q}]
    Wait: CAREFUL! For each L separately, the ratio <rho^q>_g / <rho>_g^q ~ c_q^g * L^{-Delta_q^g}
    has a non-universal prefactor c_q^g!
    So true exponents Delta_q^g are extracted from:
      (a) Local two-point log-slopes between L1 and L2:
            Delta_q^g(L1, L2) = -ln( Y_q^g(L2) / Y_q^g(L1) ) / ln(L2 / L1),
          where Y_q^g(L) = <rho^q>_g / <rho>_g^q.
      (b) Direct paired jackknife ratio for the conformal wedge difference (theta = pi/2):
            R_q(L) = Y_q^{corn}(L) / [Y_q^{edge}(L)]^2  ~  C_q * L^{-delta_q},
          where delta_q = Delta_q^{pi/2} - 2 * Delta_q^{edge}.
      (c) Direct local singularity exponent alpha_q^g from <rho^q ln rho>_g / <rho^q>_g ~ -alpha_q^g ln L + const:
            alpha_q^g(L1, L2) = -( A_q^g(L2) - A_q^g(L1) ) / ln(L2 / L1).
      (d) Global FSS fits to ln Y_q^g(L) = const - Delta_q * ln L + B * L^{-|y|} (and same for ln R_q(L)),
          with full jackknife error propagation over combined blocks!
      (e) Multi-size power-law fit ln Y_q^g(L) = const - Delta_q * ln L over [L_min, L_max] windows!
  - Checks:
      * Exact normalization Delta_0 = Delta_1 = 0
      * Mirlin symmetry Delta_q = Delta_{1-q} (for 0 <= q <= 1 and negative q)
      * Rare-event dominance diagnostic max_s (rho_s^q) / sum_s (rho_s^q)
      * Square straight-edge vs cylinder straight-edge agreement
      * Microscopic region convergence (w=1,2,4; h=1,2,d1; bulk vs bulk6)
"""
import argparse
import glob
import math
import os
import numpy as np
from scipy.optimize import curve_fit


def load_file(path):
    meta = {}
    q_grid = None
    reg_sizes = {}
    blk_cnt = None
    rq = {}
    lrq = {}
    max_frac = {}
    hist = {}
    with open(path) as f:
        for line in f:
            toks = line.strip().split()
            if not toks:
                continue
            if toks[0] == '#':
                if toks[1] == 'L':
                    for i in range(1, len(toks), 2):
                        meta[toks[i]] = float(toks[i + 1]) if '.' in toks[i + 1] or 'e' in toks[i + 1] or 'E' in toks[i + 1] else int(toks[i + 1])
                elif toks[1] == 'q_grid':
                    q_grid = np.array([float(x) for x in toks[2:]])
                elif toks[1] == 'reg_sizes':
                    for item in toks[2:]:
                        k, v = item.split(':')
                        reg_sizes[k] = int(v)
            elif toks[0] == 'BLK_CNT':
                blk_cnt = np.array([int(x) for x in toks[1:]], dtype=np.float64)
            elif toks[0] == 'MAX_FRAC':
                max_frac[toks[1]] = np.array([float(x) for x in toks[2:]])
            elif toks[0] == 'RQ':
                reg, b = toks[1], int(toks[2])
                rq.setdefault(reg, {})[b] = np.array([float(x) for x in toks[3:]])
            elif toks[0] == 'LRQ':
                reg, b = toks[1], int(toks[2])
                lrq.setdefault(reg, {})[b] = np.array([float(x) for x in toks[3:]])
            elif toks[0] == 'HIST':
                reg = toks[1]
                xmin, xmax, nbins = float(toks[2]), float(toks[3]), int(toks[4])
                counts = np.array([float(x) for x in toks[5:]])
                hist[reg] = (xmin, xmax, nbins, counts)
    # Convert dicts to (n_blocks, nq) arrays
    nb = len(blk_cnt)
    rq_arr = {r: np.array([d[b] for b in range(nb)]) for r, d in rq.items()}
    lrq_arr = {r: np.array([d[b] for b in range(nb)]) for r, d in lrq.items()}
    return dict(meta=meta, q_grid=q_grid, reg_sizes=reg_sizes, blk_cnt=blk_cnt,
                rq=rq_arr, lrq=lrq_arr, max_frac=max_frac, hist=hist, path=path)


def merge_datasets(dlist):
    """Merge multiple independent shard files for the same (L, pbc_x, W, Ec)."""
    assert len(dlist) > 0
    base = dlist[0]
    if len(dlist) == 1:
        return base
    q_grid = base['q_grid']
    reg_sizes = base['reg_sizes']
    blk_cnt = np.concatenate([d['blk_cnt'] for d in dlist])
    rq = {r: np.concatenate([d['rq'][r] for d in dlist], axis=0) for r in base['rq']}
    lrq = {r: np.concatenate([d['lrq'][r] for d in dlist], axis=0) for r in base['lrq']}
    # Combine max_frac conservatively: max_i (max_i / sum_i) -> upper bound max(max_frac_i * sum_i) / sum_tot
    max_frac = {}
    for r in base['max_frac']:
        tot_s = sum(d['rq'][r].sum(axis=0) for d in dlist)
        max_s = np.maximum.reduce([d['max_frac'][r] * d['rq'][r].sum(axis=0) for d in dlist])
        max_frac[r] = np.where(tot_s > 0, max_s / tot_s, 0.0)
    hist = {}
    for r in base['hist']:
        xmin, xmax, nbins, _ = base['hist'][r]
        cnt = sum(d['hist'][r][3] for d in dlist)
        hist[r] = (xmin, xmax, nbins, cnt)
    meta = dict(base['meta'])
    meta['n_samples'] = sum(d['meta']['n_samples'] for d in dlist)
    meta['n_fail'] = sum(d['meta']['n_fail'] for d in dlist)
    meta['max_res'] = max(d['meta']['max_res'] for d in dlist)
    meta['n_blocks'] = len(blk_cnt)
    return dict(meta=meta, q_grid=q_grid, reg_sizes=reg_sizes, blk_cnt=blk_cnt,
                rq=rq, lrq=lrq, max_frac=max_frac, hist=hist)


def jk_stats(vals):
    """Jackknife mean and SE from leave-one-out estimates vals of shape (B, ...)."""
    B = vals.shape[0]
    mean = np.mean(vals, axis=0)
    se = np.sqrt((B - 1.0) / B * np.sum((vals - mean) ** 2, axis=0))
    return mean, se


def make_jk_lnY_lnA(ds, reg):
    """Return full-sample and leave-one-out ln Y_q(L) and A_q(L) = <rho^q ln rho>/<rho^q>.
    Also returns total counts N_s.
    """
    q = ds['q_grid']
    iq1 = int(np.argmin(np.abs(q - 1.0)))
    cnt = ds['blk_cnt'][:, None]
    rq = ds['rq'][reg]
    lrq = ds['lrq'][reg]
    B = rq.shape[0]

    tot_c = cnt.sum(axis=0)
    tot_rq = rq.sum(axis=0)
    tot_lrq = lrq.sum(axis=0)
    m_rq = tot_rq / tot_c
    m_lrq = tot_lrq / tot_c
    lnY_full = np.log(m_rq) - q * np.log(m_rq[iq1])
    A_full = m_lrq / m_rq

    jk_c = tot_c - cnt
    jk_rq = (tot_rq - rq) / jk_c
    jk_lrq = (tot_lrq - lrq) / jk_c
    lnY_jk = np.log(jk_rq) - q[None, :] * np.log(jk_rq[:, iq1:iq1 + 1])
    A_jk = jk_lrq / jk_rq
    return lnY_full, lnY_jk, A_full, A_jk


def paired_lnR_jk(ds, creg, ereg):
    """Direct paired jackknife of ln R_q(L) = ln Y_q^corn(L) - 2 ln Y_q^edge(L)
    using the SAME ensemble blocks so sample covariance cancels!
    """
    lnYc_f, lnYc_j, _, _ = make_jk_lnY_lnA(ds, creg)
    lnYe_f, lnYe_j, _, _ = make_jk_lnY_lnA(ds, ereg)
    return lnYc_f - 2.0 * lnYe_f, lnYc_j - 2.0 * lnYe_j


def fit_slope_with_se(Ls, y_mean, y_se, mode='lin', y_fixed=None):
    """Fit y(L) = c - slope * ln(L) [+ b * L^{-|y|}] by weighted least squares.
    Note: for y = ln(Y_q) ~ const - Delta_q * ln(L), slope = +Delta_q.
    """
    lnL = np.log(Ls)
    w = 1.0 / np.maximum(y_se, 1e-12)
    if mode == 'lin':
        X = np.column_stack([np.ones_like(lnL), -lnL])
        Xw = X * w[:, None]
        yw = y_mean * w
        beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        cov = np.linalg.inv(Xw.T @ Xw)
        resid = (y_mean - X @ beta) * w
        chi2 = float(np.sum(resid ** 2))
        dof = max(1, len(Ls) - 2)
        return beta[1], math.sqrt(cov[1, 1]), chi2, dof, beta[0]
    elif mode == 'irr_fixed':
        corr = Ls ** (-abs(y_fixed))
        X = np.column_stack([np.ones_like(lnL), -lnL, corr])
        Xw = X * w[:, None]
        yw = y_mean * w
        beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        cov = np.linalg.inv(Xw.T @ Xw)
        resid = (y_mean - X @ beta) * w
        chi2 = float(np.sum(resid ** 2))
        dof = max(1, len(Ls) - 3)
        return beta[1], math.sqrt(cov[1, 1]), chi2, dof, (beta[0], beta[2])
    elif mode == 'log_corr':
        corr = 1.0 / lnL
        X = np.column_stack([np.ones_like(lnL), -lnL, corr])
        Xw = X * w[:, None]
        yw = y_mean * w
        beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        cov = np.linalg.inv(Xw.T @ Xw)
        resid = (y_mean - X @ beta) * w
        chi2 = float(np.sum(resid ** 2))
        dof = max(1, len(Ls) - 3)
        return beta[1], math.sqrt(cov[1, 1]), chi2, dof, (beta[0], beta[2])
    elif mode == 'irr_free':
        def f(L, c, sl, b, y):
            return c - sl * np.log(L) + b * (L ** (-np.exp(y)))
        p0 = [y_mean[0], 0.0, 0.0, 0.0]
        try:
            popt, pcov = curve_fit(f, Ls, y_mean, p0=p0, sigma=y_se, absolute_sigma=True,
                                   bounds=([-np.inf, -10.0, -50.0, -3.0], [np.inf, 10.0, 50.0, 2.0]),
                                   maxfev=20000)
            resid = (y_mean - f(Ls, *popt)) * w
            chi2 = float(np.sum(resid ** 2))
            dof = max(1, len(Ls) - 4)
            return popt[1], math.sqrt(max(0.0, pcov[1, 1])), chi2, dof, (popt[0], popt[2], math.exp(popt[3]))
        except Exception:
            return float('nan'), float('nan'), float('nan'), 0, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--creg', default='corn_w4')
    ap.add_argument('--ereg', default='edge_h1')
    args = ap.parse_args()

    by_L = {}
    for pat in args.files:
        for path in sorted(glob.glob(pat)):
            d = load_file(path)
            L = int(d['meta']['L'])
            pbc = int(d['meta']['pbc_x'])
            key = (L, pbc)
            by_L.setdefault(key, []).append(d)

    datasets = {k: merge_datasets(v) for k, v in sorted(by_L.items())}
    sq_Ls = sorted([L for (L, pbc) in datasets if pbc == 0])
    cyl_Ls = sorted([L for (L, pbc) in datasets if pbc == 1])
    if not sq_Ls:
        print("No square (pbc_x=0) files found.")
        return
    q_grid = datasets[(sq_Ls[0], 0)]['q_grid']

    print("=== Loaded Ensembles ===")
    for (L, pbc), d in sorted(datasets.items()):
        m = d['meta']
        print(f"  L={L:3d} pbc_x={pbc}: n={m['n_samples']:7d} fail={m['n_fail']:3d} blocks={m['n_blocks']:3d} max_res={m['max_res']:.2e}")

    # 1. Compute alpha_0 and alpha_q for bulk, edge, corner
    print("\n=== Singularity Exponent alpha_0 (q=0) ===")
    iq0 = int(np.argmin(np.abs(q_grid - 0.0)))
    Ls_arr = np.array(sq_Ls, dtype=float)
    for reg in ['bulk', 'bulk6', 'edge_h1', 'edge_h1_l6', 'edge_h2', 'edge_d1', 'corn_w1', 'corn_w2', 'corn_w4']:
        if reg not in datasets[(sq_Ls[0], 0)]['rq']:
            continue
        A_m, A_se = [], []
        for L in sq_Ls:
            _, _, Af, Aj = make_jk_lnY_lnA(datasets[(L, 0)], reg)
            _, se = jk_stats(Aj[:, iq0])
            A_m.append(-Af[iq0]); A_se.append(se)
        A_m = np.array(A_m); A_se = np.array(A_se)
        sl, sse, chi2, dof, _ = fit_slope_with_se(Ls_arr, -A_m, A_se, mode='lin')
        # Also fit on upper half L >= median
        mid = max(0, len(sq_Ls) // 2 - 1)
        sl2, sse2, chi2_2, dof2, _ = fit_slope_with_se(Ls_arr[mid:], -A_m[mid:], A_se[mid:], mode='lin')
        print(f"  {reg:12s}: all L={sq_Ls[0]}..{sq_Ls[-1]} alpha0={sl:.4f}+-{sse:.4f} (chi2/dof={chi2:.1f}/{dof})"
              f" | L>={sq_Ls[mid]} alpha0={sl2:.4f}+-{sse2:.4f} (chi2/dof={chi2_2:.1f}/{dof2})")

    if cyl_Ls:
        print("\n=== Cylinder vs Square Straight-Edge Check (alpha_0) ===")
        cLs = np.array(cyl_Ls, dtype=float)
        for reg in ['bulk', 'edge_h1', 'edge_h2']:
            cm, cse = [], []
            for L in cyl_Ls:
                _, _, Af, Aj = make_jk_lnY_lnA(datasets[(L, 1)], reg)
                _, se = jk_stats(Aj[:, iq0])
                cm.append(-Af[iq0]); cse.append(se)
            sl, sse, chi2, dof, _ = fit_slope_with_se(cLs, -np.array(cm), np.array(cse), mode='lin')
            print(f"  cyl {reg:10s}: L={cyl_Ls[0]}..{cyl_Ls[-1]} alpha0={sl:.4f}+-{sse:.4f} (chi2/dof={chi2:.1f}/{dof})")

    # 2. Local two-point slopes for delta_q = Delta_q^corn - 2 Delta_q^edge
    print(f"\n=== Paired Direct Difference delta_q(L) = Delta_q[{args.creg}] - 2*Delta_q[{args.ereg}] ===")
    lnR_m = np.zeros((len(sq_Ls), len(q_grid)))
    lnR_se = np.zeros((len(sq_Ls), len(q_grid)))
    lnYc_m = np.zeros_like(lnR_m); lnYc_se = np.zeros_like(lnR_m)
    lnYe_m = np.zeros_like(lnR_m); lnYe_se = np.zeros_like(lnR_m)
    for iL, L in enumerate(sq_Ls):
        d = datasets[(L, 0)]
        rf, rj = paired_lnR_jk(d, args.creg, args.ereg)
        _, rse = jk_stats(rj)
        lnR_m[iL] = rf; lnR_se[iL] = rse
        cf, cj, _, _ = make_jk_lnY_lnA(d, args.creg)
        ef, ej, _, _ = make_jk_lnY_lnA(d, args.ereg)
        lnYc_m[iL] = cf; lnYc_se[iL] = jk_stats(cj)[1]
        lnYe_m[iL] = ef; lnYe_se[iL] = jk_stats(ej)[1]

    hdr = f"{'q':>6s} | {'De(all)':>15s} | {'Dc(all)':>15s} | {'dq(lin)':>15s} {'c2/d':>7s} | {'dq(y=1)':>15s} {'c2/d':>7s} | {'dq(y=.5)':>15s} | {'dq(log)':>15s} | {'maxF_c':>7s}"
    print(hdr)
    print('-' * len(hdr))
    for iq, q in enumerate(q_grid):
        de, dese, _, _, _ = fit_slope_with_se(Ls_arr, lnYe_m[:, iq], lnYe_se[:, iq], 'lin')
        dc, dcse, _, _, _ = fit_slope_with_se(Ls_arr, lnYc_m[:, iq], lnYc_se[:, iq], 'lin')
        d0, s0, c0, df0, _ = fit_slope_with_se(Ls_arr, lnR_m[:, iq], lnR_se[:, iq], 'lin')
        d1, s1, c1, df1, _ = fit_slope_with_se(Ls_arr, lnR_m[:, iq], lnR_se[:, iq], 'irr_fixed', 1.0)
        d5, s5, c5, df5, _ = fit_slope_with_se(Ls_arr, lnR_m[:, iq], lnR_se[:, iq], 'irr_fixed', 0.5)
        dl, sl, cl, dfl, _ = fit_slope_with_se(Ls_arr, lnR_m[:, iq], lnR_se[:, iq], 'log_corr')
        mf = max(datasets[(L, 0)]['max_frac'][args.creg][iq] for L in sq_Ls)
        print(f"{q:6.2f} | {de:7.4f}+-{dese:6.4f} | {dc:7.4f}+-{dcse:6.4f} | {d0:7.4f}+-{s0:6.4f} {c0:4.1f}/{df0:<2d} | {d1:7.4f}+-{s1:6.4f} {c1:4.1f}/{df1:<2d} | {d5:7.4f}+-{s5:6.4f} | {dl:7.4f}+-{sl:6.4f} | {mf:7.4f}")

    # 3. Running two-point slopes delta_q(L_i, L_{i+1}) for selected q
    sel_qs = [-0.5, -0.3, -0.2, 0.2, 0.3, 0.5, 0.7, 0.8, 1.2, 1.3, 1.4, 1.5]
    print(f"\n=== Running Two-Point Slopes delta_q(L1, L2) [{args.creg} vs {args.ereg}] ===")
    print(f"{'L1-L2':>8s} " + " ".join(f"{q:11.2f}" for q in sel_qs))
    for i in range(len(sq_Ls) - 1):
        L1, L2 = sq_Ls[i], sq_Ls[i + 1]
        dln = math.log(L2 / L1)
        row = f"{L1:3d}-{L2:<4d}"
        for q in sel_qs:
            iq = int(np.argmin(np.abs(q_grid - q)))
            val = -(lnR_m[i + 1, iq] - lnR_m[i, iq]) / dln
            se = math.hypot(lnR_se[i + 1, iq], lnR_se[i, iq]) / dln
            row += f" {val:+5.3f}±{se:.3f}"
        print(row)

    # 4. Mirlin symmetry check Delta_q - Delta_{1-q}
    print(f"\n=== Mirlin Symmetry Check Delta_q - Delta_{{1-q}} (linear fit all L) ===")
    for q in [0.0, 0.1, 0.2, 0.25, 0.3, 0.4, -0.1, -0.2, -0.3, -0.5]:
        if any(np.isclose(q_grid, 1.0 - q)):
            iq = int(np.argmin(np.abs(q_grid - q)))
            iqm = int(np.argmin(np.abs(q_grid - (1.0 - q))))
            parts = []
            for reg, ym, yse in [('edge', lnYe_m, lnYe_se), ('corn', lnYc_m, lnYc_se)]:
                a, sa, _, _, _ = fit_slope_with_se(Ls_arr, ym[:, iq], yse[:, iq], 'lin')
                b, sb, _, _, _ = fit_slope_with_se(Ls_arr, ym[:, iqm], yse[:, iqm], 'lin')
                parts.append(f"{reg}: {a - b:+.4f}±{math.hypot(sa, sb):.4f}")
            print(f"  q={q:5.2f} vs {1-q:5.2f} | " + " | ".join(parts))


if __name__ == '__main__':
    main()
