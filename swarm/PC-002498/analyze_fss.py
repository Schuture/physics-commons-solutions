#!/usr/bin/env python3
"""Exploratory mean-divided (Y-only) fits for PC-002498.

For the revised paired analysis of Z and Y run analyze_final.py.
The Y slopes include the size dependence of the empirical first moments.

Reads nd_su2 shard files, merges independent seeds per (L, pbc_x), and computes:
  - alpha_0^g and full alpha_q^g(L) (identifying normalization cutoff alpha_q^{pi/2} = 0)
  - Delta_q^g (bulk, edge, corner) across w=1,2,4, h=1,2,d1, l6, shells (0,1)/(1,1)
  - Paired jackknife delta_q(L) = Delta_q^{pi/2}(L) - 2 Delta_q^{edge}(L)
  - Multiple extrapolation models (lin, L^{-|y|} for |y|=0.5,0.75,1.0,1.5,2.0, 1/ln L, free y)
    across L_min windows (24, 32, 48, 64)
  - Exploratory q vs 1-q contrasts (errors here omit cross-q covariance)
  - Rare-event max_frac diagnostics and PDF summary moments from HIST
  - Saves machine-readable JSON if --json is given.
"""
import argparse
import glob
import json
import math
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_dist

from analyze import load_file, merge_datasets, jk_stats, make_jk_lnY_lnA, paired_lnR_jk, fit_slope_with_se


def p_value(chi2_val, dof):
    if dof <= 0 or not math.isfinite(chi2_val):
        return float('nan')
    return float(chi2_dist.sf(chi2_val, dof))


def hist_moments(hist_tuple):
    xmin, xmax, nbins, counts = hist_tuple
    tot = counts.sum()
    if tot == 0:
        return {}
    edges = np.linspace(xmin, xmax, nbins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    p = counts / tot
    mean = float(np.sum(p * centers))
    var = float(np.sum(p * (centers - mean) ** 2))
    skew = float(np.sum(p * ((centers - mean) / math.sqrt(max(var, 1e-30))) ** 3))
    return dict(total=int(tot), mean=mean, std=math.sqrt(max(var, 0.0)), skew=skew)


def analyze_pair(datasets, sq_Ls, q_grid, creg, ereg, lmins=(24, 32, 48, 64)):
    Ls_arr = np.array(sq_Ls, dtype=float)
    nL, nq = len(sq_Ls), len(q_grid)
    lnR_m = np.zeros((nL, nq))
    lnR_se = np.zeros((nL, nq))
    lnYc_m = np.zeros((nL, nq)); lnYc_se = np.zeros((nL, nq))
    lnYe_m = np.zeros((nL, nq)); lnYe_se = np.zeros((nL, nq))
    Ac_m = np.zeros((nL, nq)); Ac_se = np.zeros((nL, nq))
    Ae_m = np.zeros((nL, nq)); Ae_se = np.zeros((nL, nq))

    for iL, L in enumerate(sq_Ls):
        d = datasets[(L, 0)]
        rf, rj = paired_lnR_jk(d, creg, ereg)
        _, rse = jk_stats(rj)
        lnR_m[iL] = rf; lnR_se[iL] = rse
        cf, cj, acf, acj = make_jk_lnY_lnA(d, creg)
        ef, ej, aef, aej = make_jk_lnY_lnA(d, ereg)
        lnYc_m[iL] = cf; lnYc_se[iL] = jk_stats(cj)[1]
        lnYe_m[iL] = ef; lnYe_se[iL] = jk_stats(ej)[1]
        Ac_m[iL] = acf; Ac_se[iL] = jk_stats(acj)[1]
        Ae_m[iL] = aef; Ae_se[iL] = jk_stats(aej)[1]

    out = {}
    for iq, q in enumerate(q_grid):
        qkey = f"{q:.2f}"
        entry = {}
        # Running two-point slopes
        twopt = []
        for i in range(nL - 1):
            dln = math.log(Ls_arr[i + 1] / Ls_arr[i])
            val = -(lnR_m[i + 1, iq] - lnR_m[i, iq]) / dln
            se = math.hypot(lnR_se[i + 1, iq], lnR_se[i, iq]) / dln
            twopt.append(dict(L1=int(sq_Ls[i]), L2=int(sq_Ls[i + 1]), val=float(val), se=float(se)))
        entry['twopt'] = twopt

        # Fits over L_min windows
        fits = {}
        for lmin in lmins:
            mask = Ls_arr >= lmin
            if mask.sum() < 3:
                continue
            Ls_sub = Ls_arr[mask]
            rm, rs = lnR_m[mask, iq], lnR_se[mask, iq]
            ym_c, ys_c = lnYc_m[mask, iq], lnYc_se[mask, iq]
            ym_e, ys_e = lnYe_m[mask, iq], lnYe_se[mask, iq]
            am_c, as_c = Ac_m[mask, iq], Ac_se[mask, iq]
            am_e, as_e = Ae_m[mask, iq], Ae_se[mask, iq]

            sub = {}
            d0, s0, c0, df0, _ = fit_slope_with_se(Ls_sub, rm, rs, 'lin')
            de0, dese0, ce0, dfe0, _ = fit_slope_with_se(Ls_sub, ym_e, ys_e, 'lin')
            dc0, dcse0, cc0, dfc0, _ = fit_slope_with_se(Ls_sub, ym_c, ys_c, 'lin')
            ac0, acse0, _, _, _ = fit_slope_with_se(Ls_sub, am_c, as_c, 'lin')
            ae0, aese0, _, _, _ = fit_slope_with_se(Ls_sub, am_e, as_e, 'lin')
            sub['lin'] = dict(delta=float(d0), se=float(s0), chi2=float(c0), dof=int(df0), p=p_value(c0, df0))
            sub['edge_lin'] = dict(val=float(de0), se=float(dese0), chi2=float(ce0), dof=int(dfe0), p=p_value(ce0, dfe0))
            sub['corn_lin'] = dict(val=float(dc0), se=float(dcse0), chi2=float(cc0), dof=int(dfc0), p=p_value(cc0, dfc0))
            sub['alpha_edge'] = dict(val=float(ae0), se=float(aese0))
            sub['alpha_corn'] = dict(val=float(ac0), se=float(acse0))
            sub['alpha_c_pred'] = dict(val=float(2.0 + 2.0 * (ae0 - 2.0)), se=float(2.0 * aese0))
            if len(Ls_sub) >= 4:
                for yv in [0.5, 0.75, 1.0, 1.5, 2.0]:
                    dy, sy, cy, dfy, extra = fit_slope_with_se(Ls_sub, rm, rs, 'irr_fixed', yv)
                    sub[f'y={yv}'] = dict(delta=float(dy), se=float(sy), chi2=float(cy), dof=int(dfy),
                                          p=p_value(cy, dfy), b=float(extra[1]))
                dl, sl, cl, dfl, extra = fit_slope_with_se(Ls_sub, rm, rs, 'log_corr')
                sub['log'] = dict(delta=float(dl), se=float(sl), chi2=float(cl), dof=int(dfl),
                                  p=p_value(cl, dfl), b=float(extra[1]))
            if len(Ls_sub) >= 5:
                df_, sf_, cf_, dff_, extra = fit_slope_with_se(Ls_sub, rm, rs, 'irr_free')
                if extra is not None:
                    sub['free'] = dict(delta=float(df_), se=float(sf_), chi2=float(cf_), dof=int(dff_),
                                       p=p_value(cf_, dff_), b=float(extra[1]), y=float(extra[2]))
            fits[f'L>={lmin}'] = sub
        entry['fits'] = fits
        entry['max_frac_corn'] = {str(L): float(datasets[(L, 0)]['max_frac'][creg][iq]) for L in sq_Ls}
        entry['max_frac_edge'] = {str(L): float(datasets[(L, 0)]['max_frac'][ereg][iq]) for L in sq_Ls}
        out[qkey] = entry
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--json', default='')
    args = ap.parse_args()

    by_L = {}
    for pat in args.files:
        for path in sorted(glob.glob(pat)):
            d = load_file(path)
            key = (int(d['meta']['L']), int(d['meta']['pbc_x']))
            by_L.setdefault(key, []).append(d)

    datasets = {k: merge_datasets(v) for k, v in sorted(by_L.items())}
    sq_Ls = sorted([L for (L, pbc) in datasets if pbc == 0])
    cyl_Ls = sorted([L for (L, pbc) in datasets if pbc == 1])
    q_grid = datasets[(sq_Ls[0], 0)]['q_grid']
    Ls_arr = np.array(sq_Ls, dtype=float)

    print("=== Merged Ensembles ===")
    meta_out = {}
    for (L, pbc), d in sorted(datasets.items()):
        m = d['meta']
        print(f"  L={L:3d} pbc_x={pbc}: n={m['n_samples']:7d} fail={m['n_fail']:3d} blocks={m['n_blocks']:3d} max_res={m['max_res']:.2e}")
        meta_out[f"L{L}_pbc{pbc}"] = dict(L=L, pbc_x=pbc, n_samples=int(m['n_samples']),
                                          n_fail=int(m['n_fail']), n_blocks=int(m['n_blocks']),
                                          max_res=float(m['max_res']))

    # alpha_0 across regions and L_min windows
    print("\n=== alpha_0(q=0) Stability Across Regions & L_min ===")
    iq0 = int(np.argmin(np.abs(q_grid - 0.0)))
    alpha0_out = {}
    for reg in ['bulk', 'bulk6', 'edge_h1', 'edge_h1_l6', 'edge_h2', 'edge_d1', 'corn_w1', 'corn_w2', 'corn_w4', 'corn_sh01', 'corn_sh11']:
        if reg not in datasets[(sq_Ls[0], 0)]['rq']:
            continue
        Am, Ase = [], []
        for L in sq_Ls:
            _, _, Af, Aj = make_jk_lnY_lnA(datasets[(L, 0)], reg)
            Am.append(Af[iq0]); Ase.append(jk_stats(Aj[:, iq0])[1])
        Am, Ase = np.array(Am), np.array(Ase)
        alpha0_out[reg] = {}
        line = f"  {reg:10s}"
        for lmin in [24, 32, 48, 64]:
            mask = Ls_arr >= lmin
            if mask.sum() < 3:
                continue
            sl, sse, c2, dof, _ = fit_slope_with_se(Ls_arr[mask], Am[mask], Ase[mask], 'lin')
            alpha0_out[reg][f'L>={lmin}'] = dict(val=float(sl), se=float(sse), chi2=float(c2), dof=int(dof), p=p_value(c2, dof))
            line += f" | L>={lmin:2d}: {sl:.4f}±{sse:.4f} ({c2:.1f}/{dof})"
        print(line)

    # Pairs analysis
    pairs = [('corn_w4', 'edge_h1'), ('corn_w2', 'edge_h1'), ('corn_w1', 'edge_h1'),
             ('corn_w4', 'edge_h2'), ('corn_w4', 'edge_d1'), ('corn_w4', 'edge_h1_l6')]
    pairs_out = {}
    for creg, ereg in pairs:
        if creg in datasets[(sq_Ls[0], 0)]['rq'] and ereg in datasets[(sq_Ls[0], 0)]['rq']:
            pairs_out[f"{creg}_vs_{ereg}"] = analyze_pair(datasets, sq_Ls, q_grid, creg, ereg)

    # Print detailed main table: corn_w4 vs edge_h1
    main_res = pairs_out['corn_w4_vs_edge_h1']
    print("\n=== Mean-divided Y: corn_w4 vs edge_h1 (L >= 24 and L >= 48) ===")
    hdr = f"{'q':>5s} | {'a_c':>6s} {'a_pred':>6s} | {'dq(lin,24)':>13s} {'p':>5s} | {'dq(y=1,24)':>13s} {'p':>5s} | {'dq(y=.5,24)':>13s} | {'dq(log,24)':>13s} | {'dq(lin,48)':>13s} {'p':>5s} | {'maxFc':>6s}"
    print(hdr)
    print('-' * len(hdr))
    for q in q_grid:
        qk = f"{q:.2f}"
        f24 = main_res[qk]['fits'].get('L>=24', {})
        f48 = main_res[qk]['fits'].get('L>=48', {})
        mf_max = max(main_res[qk]['max_frac_corn'].values())
        def fmt(d, k='delta'):
            if not d: return "     ---     "
            return f"{d[k]:+6.4f}±{d['se']:.4f}"
        def fmtp(d):
            if not d or not math.isfinite(d.get('p', float('nan'))): return "  -  "
            return f"{d['p']:5.2f}"
        ac = f24.get('alpha_corn', {}).get('val', float('nan'))
        ap_ = f24.get('alpha_c_pred', {}).get('val', float('nan'))
        print(f"{q:5.2f} | {ac:6.3f} {ap_:6.3f} | {fmt(f24.get('lin'))} {fmtp(f24.get('lin'))} | "
              f"{fmt(f24.get('y=1.0'))} {fmtp(f24.get('y=1.0'))} | {fmt(f24.get('y=0.5'))} | "
              f"{fmt(f24.get('log'))} | {fmt(f48.get('lin'))} {fmtp(f48.get('lin'))} | {mf_max:6.4f}")

    # Running two-point slopes for key q
    sel_qs = [-0.5, -0.3, -0.2, 0.2, 0.3, 0.5, 0.7, 0.8, 1.2, 1.3, 1.4, 1.5]
    print("\n=== Running Two-Point Slopes delta_q(L1, L2) [corn_w4 vs edge_h1] ===")
    print(f"{'L1-L2':>8s} " + " ".join(f"{q:12.2f}" for q in sel_qs))
    for i in range(len(sq_Ls) - 1):
        row = f"{sq_Ls[i]:3d}-{sq_Ls[i+1]:<4d}"
        for q in sel_qs:
            tp = main_res[f"{q:.2f}"]['twopt'][i]
            row += f" {tp['val']:+6.3f}±{tp['se']:.3f}"
        print(row)

    # Region sensitivity at q = -0.3, 0.25, 0.5, 0.75, 1.25, 1.5 (L >= 24 lin & L >= 48 lin)
    print("\n=== Microscopic Region Sensitivity (delta_q, linear fit) ===")
    for pkey, pres in pairs_out.items():
        line24 = f"  {pkey:22s} L>=24:"
        line48 = f"  {'':22s} L>=48:"
        for q in [-0.3, 0.25, 0.5, 0.75, 1.25, 1.5]:
            qk = f"{q:.2f}"
            d24 = pres[qk]['fits'].get('L>=24', {}).get('lin')
            d48 = pres[qk]['fits'].get('L>=48', {}).get('lin')
            line24 += f" q={q:+.2f}:{d24['delta']:+.4f}±{d24['se']:.4f}" if d24 else ""
            line48 += f" q={q:+.2f}:{d48['delta']:+.4f}±{d48['se']:.4f}" if d48 else ""
        print(line24)
        if 'L>=48' in pres['0.50']['fits']:
            print(line48)

    # Mirlin symmetry on main_res (L>=24 and L>=48)
    print("\n=== Y symmetry diagnostic (marginal errors combined without covariance) ===")
    mirlin_out = {}
    for q in [0.1, 0.2, 0.25, 0.3, 0.4, -0.1, -0.2, -0.3, -0.5]:
        qm = 1.0 - q
        if not any(np.isclose(q_grid, qm)):
            continue
        f_q = main_res[f"{q:.2f}"]['fits']['L>=24']
        f_qm = main_res[f"{qm:.2f}"]['fits']['L>=24']
        de = f_q['edge_lin']['val'] - f_qm['edge_lin']['val']
        see = math.hypot(f_q['edge_lin']['se'], f_qm['edge_lin']['se'])
        dc = f_q['corn_lin']['val'] - f_qm['corn_lin']['val']
        sec = math.hypot(f_q['corn_lin']['se'], f_qm['corn_lin']['se'])
        print(f"  q={q:5.2f} vs {qm:5.2f} | edge: {de:+.4f}±{see:.4f} ({de/max(see,1e-12):+.1f}σ) | corn: {dc:+.4f}±{sec:.4f} ({dc/max(sec,1e-12):+.1f}σ)")
        mirlin_out[f"{q:.2f}"] = dict(edge_diff=de, edge_se=see, corn_diff=dc, corn_se=sec)

    # Bulk alpha_0 & Delta_q reference
    print("\n=== Bulk Check (Delta_q^{bulk}, L>=24) ===")
    bulk_out = {}
    for q in [-0.5, -0.3, 0.25, 0.5, 0.75, 1.25, 1.5]:
        iq = int(np.argmin(np.abs(q_grid - q)))
        bm, bse = [], []
        for L in sq_Ls:
            bf, bj, _, _ = make_jk_lnY_lnA(datasets[(L, 0)], 'bulk')
            bm.append(bf[iq]); bse.append(jk_stats(bj[:, iq])[1])
        sl, sse, c2, dof, _ = fit_slope_with_se(Ls_arr, np.array(bm), np.array(bse), 'lin')
        print(f"  q={q:5.2f}: Delta_b = {sl:+.4f} ± {sse:.4f} (chi2/dof={c2:.1f}/{dof})")
        bulk_out[f"{q:.2f}"] = dict(val=float(sl), se=float(sse), chi2=float(c2), dof=int(dof))

    # Hist moments at largest L
    Lmax = sq_Ls[-1]
    print(f"\n=== PDF Moments of ln(|psi|^2 L^2) at L={Lmax} ===")
    hist_out = {}
    for reg, ht in datasets[(Lmax, 0)]['hist'].items():
        hm = hist_moments(ht)
        hist_out[reg] = hm
        print(f"  {reg:10s}: count={hm['total']} mean={hm['mean']:+.3f} std={hm['std']:.3f} skew={hm['skew']:+.3f}")

    if args.json:
        payload = dict(meta=meta_out, sq_Ls=sq_Ls, cyl_Ls=cyl_Ls, q_grid=[float(x) for x in q_grid],
                       alpha0=alpha0_out, pairs=pairs_out, mirlin=mirlin_out, bulk=bulk_out, hist_Lmax=hist_out)
        with open(args.json, 'w') as f:
            json.dump(payload, f, indent=2)
        print(f"\nSaved JSON summary -> {args.json}")


if __name__ == '__main__':
    main()
