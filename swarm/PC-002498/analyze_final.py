#!/usr/bin/env python3
"""Final publication-grade analysis for PC-002498 (2D symplectic SU(2) Anderson model).

Key methodological point discovered during pilot validation:
  On a 0D corner (theta = pi/2), the q=1 moment <rho>_c is ALREADY heavy-tailed
  (alpha_1^c ~ 1.35, f_c(alpha_1^c) ~ -0.65), causing relative variance ~ L^{|Delta_2^c|}/N
  and finite-N rare-event fluctuations in <rho>_c at large L (e.g. L=128,192).
  Dividing <rho^q>_c by <rho>_c^q injects a spurious drift ~ -q * d ln(<rho>_c L^2)/d ln L
  across ALL q (producing a fake ~4-sigma shift at q=0.5 and fake Mirlin asymmetry at q=0.1 vs 0.9!).

  Therefore, the PRIMARY unbiased estimator is the exact Obuse et al. (2007) Eq. (1) scaling:
      Z_q^g(L) = L^{2q} <rho^q>_g  ~  C_q^g * L^{-Delta_q^g},
      R_q(L)   = Z_q^{corn}(L) / [Z_q^{edge}(L)]^2  ~  C_q * L^{-delta_q},
  where delta_q = Delta_q^{pi/2} - 2 Delta_q^{edge} is computed by paired jackknife on the SAME
  ensemble blocks. We explicitly compare Z_q (primary, unbiased) vs Y_q = <rho^q>/<rho>^q (biased
  at large L by <rho>_c), and compute the exact saddle-point dimension f_c(alpha_q^c) and
  required sampling threshold N_min(L) ~ L^{-f_c(alpha_q^c)} together with max_frac(L, q)!
"""
import argparse
import glob
import json
import math
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_dist

from analyze import load_file, merge_datasets, jk_stats


def p_value(c2, dof):
    return float(chi2_dist.sf(c2, dof)) if (dof > 0 and math.isfinite(c2)) else float('nan')


def lnZ_jk(ds, reg):
    """Unbiased Z_q^g(L) = L^{2q} <rho^q>_g and A_q^g(L) = <rho^q ln rho>/<rho^q> + 2 ln L."""
    q = ds['q_grid']
    L = ds['meta']['L']
    cnt = ds['blk_cnt'][:, None]
    rq = ds['rq'][reg]
    lrq = ds['lrq'][reg]
    tot_c = cnt.sum(axis=0)
    tot_rq = rq.sum(axis=0)
    tot_lrq = lrq.sum(axis=0)
    m_rq = tot_rq / tot_c
    m_lrq = tot_lrq / tot_c
    shift = 2.0 * q * math.log(L)
    lnZ_f = np.log(m_rq) + shift
    A_f = m_lrq / m_rq  # ~ -alpha_q ln L + const

    jk_c = tot_c - cnt
    jk_rq = (tot_rq - rq) / jk_c
    jk_lrq = (tot_lrq - lrq) / jk_c
    lnZ_j = np.log(jk_rq) + shift[None, :]
    A_j = jk_lrq / jk_rq
    return lnZ_f, lnZ_j, A_f, A_j


def lnY_jk(ds, reg):
    """Normalized Y_q^g(L) = <rho^q>_g / <rho>_g^q (shown strictly for estimator comparison!)."""
    q = ds['q_grid']
    iq1 = int(np.argmin(np.abs(q - 1.0)))
    cnt = ds['blk_cnt'][:, None]
    rq = ds['rq'][reg]
    tot_c = cnt.sum(axis=0)
    tot_rq = rq.sum(axis=0)
    m_rq = tot_rq / tot_c
    jk_c = tot_c - cnt
    jk_rq = (tot_rq - rq) / jk_c
    lnY_f = np.log(m_rq) - q * np.log(m_rq[iq1])
    lnY_j = np.log(jk_rq) - q[None, :] * np.log(jk_rq[:, iq1:iq1 + 1])
    return lnY_f, lnY_j


def wls_fit(Ls, ym, ys, mode='lin', y_fixed=None):
    lnL = np.log(Ls)
    w = 1.0 / np.maximum(ys, 1e-12)
    if mode == 'lin':
        X = np.column_stack([np.ones_like(lnL), -lnL])
    elif mode == 'irr':
        X = np.column_stack([np.ones_like(lnL), -lnL, Ls ** (-abs(y_fixed))])
    elif mode == 'log':
        X = np.column_stack([np.ones_like(lnL), -lnL, 1.0 / lnL])
    elif mode == 'free':
        def fn(L, c, sl, b, ly):
            return c - sl * np.log(L) + b * (L ** (-np.exp(ly)))
        try:
            popt, pcov = curve_fit(fn, Ls, ym, p0=[ym[0], 0.0, 0.0, 0.0],
                                   sigma=ys, absolute_sigma=True,
                                   bounds=([-np.inf, -10.0, -50.0, -3.0], [np.inf, 10.0, 50.0, 2.0]),
                                   maxfev=25000)
            c2 = float(np.sum(((ym - fn(Ls, *popt)) * w) ** 2))
            dof = max(1, len(Ls) - 4)
            return dict(slope=float(popt[1]), se=float(math.sqrt(max(0.0, pcov[1, 1]))),
                        chi2=c2, dof=dof, p=p_value(c2, dof), b=float(popt[2]), y=float(math.exp(popt[3])))
        except Exception:
            return None
    Xw = X * w[:, None]
    beta, _, _, _ = np.linalg.lstsq(Xw, ym * w, rcond=None)
    cov = np.linalg.inv(Xw.T @ Xw)
    c2 = float(np.sum(((ym - X @ beta) * w) ** 2))
    dof = max(1, len(Ls) - X.shape[1])
    res = dict(slope=float(beta[1]), se=float(math.sqrt(cov[1, 1])), chi2=c2, dof=dof, p=p_value(c2, dof), c=float(beta[0]))
    if len(beta) == 3:
        res['b'] = float(beta[2])
    return res


def hist_moments(ht):
    xmin, xmax, nbins, counts = ht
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--cyl', nargs='*', default=[])
    ap.add_argument('--json', default='')
    args = ap.parse_args()

    by_L = {}
    for pat in args.files:
        for path in sorted(glob.glob(pat)):
            d = load_file(path)
            if int(d['meta']['pbc_x']) != 0:
                continue
            by_L.setdefault(int(d['meta']['L']), []).append(d)
    ds = {L: merge_datasets(v) for L, v in sorted(by_L.items())}
    Ls = sorted(ds.keys())
    La = np.array(Ls, float)
    q_grid = ds[Ls[0]]['q_grid']
    iq0 = int(np.argmin(np.abs(q_grid - 0.0)))
    iq1 = int(np.argmin(np.abs(q_grid - 1.0)))

    cyl_by_L = {}
    for pat in args.cyl:
        for path in sorted(glob.glob(pat)):
            d = load_file(path)
            if int(d['meta']['pbc_x']) == 1:
                cyl_by_L.setdefault(int(d['meta']['L']), []).append(d)
    cds = {L: merge_datasets(v) for L, v in sorted(cyl_by_L.items())}

    print("=== Merged Square Ensembles (W_c=5.952, E_c=1.0) ===")
    tot_samp = 0
    meta_out = {}
    for L in Ls:
        m = ds[L]['meta']
        tot_samp += int(m['n_samples'])
        mf = ds[L]['max_frac']['corn_w4']
        r1 = ds[L]['rq']['corn_w4'][:, iq1]
        c = ds[L]['blk_cnt']
        rho1 = r1.sum() / c.sum() * L * L
        rho1_se = jk_stats((r1.sum() - r1) / (c.sum() - c) * L * L)[1]
        print(f"  L={L:3d}: n={int(m['n_samples']):6d} fail={int(m['n_fail']):2d} blk={int(m['n_blocks']):3d} "
              f"max_res={m['max_res']:.2e} | <rho>_c L^2={rho1:.4f}±{rho1_se:.4f} | "
              f"maxFc(q=0.5,1,1.5)={mf[12]:.4f},{mf[18]:.4f},{mf[24]:.4f}")
        meta_out[str(L)] = dict(n=int(m['n_samples']), fail=int(m['n_fail']), blocks=int(m['n_blocks']),
                                max_res=float(m['max_res']), rho1_c_L2=float(rho1), rho1_c_L2_se=float(rho1_se),
                                maxFc_05=float(mf[12]), maxFc_10=float(mf[18]), maxFc_15=float(mf[24]))
    print(f"  TOTAL realizations = {tot_samp:,}")

    # 1. alpha_0 stability
    print("\n=== Singularity Maximum alpha_0 (q=0) ===")
    alpha0_out = {}
    for reg in ['bulk', 'bulk6', 'edge_h1', 'edge_h1_l6', 'edge_h2', 'edge_d1', 'corn_w1', 'corn_w2', 'corn_w4', 'corn_sh01', 'corn_sh11']:
        Am, As = [], []
        for L in Ls:
            _, _, Af, Aj = lnZ_jk(ds[L], reg)
            Am.append(Af[iq0]); As.append(jk_stats(Aj[:, iq0])[1])
        Am, As = np.array(Am), np.array(As)
        alpha0_out[reg] = {}
        line = f"  {reg:10s}"
        for lmin in [24, 32, 48, 64]:
            mk = La >= lmin
            if mk.sum() < 3:
                continue
            r = wls_fit(La[mk], Am[mk], As[mk], 'lin')
            alpha0_out[reg][f'L>={lmin}'] = r
            line += f" | L>={lmin:2d}: {r['slope']:.4f}±{r['se']:.4f} ({r['chi2']:.1f}/{r['dof']})"
        print(line)

    # 2. Primary unbiased estimator: Z_q = L^{2q} <rho^q>
    def compute_pair(creg, ereg):
        nL, nq = len(Ls), len(q_grid)
        Rm, Rs = np.zeros((nL, nq)), np.zeros((nL, nq))
        Ym, Ys = np.zeros((nL, nq)), np.zeros((nL, nq))
        Cm, Cs = np.zeros((nL, nq)), np.zeros((nL, nq))
        Em, Es = np.zeros((nL, nq)), np.zeros((nL, nq))
        Acm, Acs = np.zeros((nL, nq)), np.zeros((nL, nq))
        Aem, Aes = np.zeros((nL, nq)), np.zeros((nL, nq))
        for iL, L in enumerate(Ls):
            cf, cj, acf, acj = lnZ_jk(ds[L], creg)
            ef, ej, aef, aej = lnZ_jk(ds[L], ereg)
            Cm[iL] = cf; Cs[iL] = jk_stats(cj)[1]
            Em[iL] = ef; Es[iL] = jk_stats(ej)[1]
            Rm[iL] = cf - 2.0 * ef; Rs[iL] = jk_stats(cj - 2.0 * ej)[1]
            Acm[iL] = acf; Acs[iL] = jk_stats(acj)[1]
            Aem[iL] = aef; Aes[iL] = jk_stats(aej)[1]
            ycf, ycj = lnY_jk(ds[L], creg)
            yef, yej = lnY_jk(ds[L], ereg)
            Ym[iL] = ycf - 2.0 * yef; Ys[iL] = jk_stats(ycj - 2.0 * yej)[1]

        res = {}
        for iq, q in enumerate(q_grid):
            qk = f"{q:.2f}"
            ent = dict(fits_Z={}, fits_Y={}, twopt_Z=[])
            for i in range(nL - 1):
                dln = math.log(La[i + 1] / La[i])
                ent['twopt_Z'].append(dict(L1=Ls[i], L2=Ls[i + 1],
                                           val=float(-(Rm[i + 1, iq] - Rm[i, iq]) / dln),
                                           se=float(math.hypot(Rs[i + 1, iq], Rs[i, iq]) / dln)))
            for lmin in [24, 32, 48, 64, 96]:
                mk = La >= lmin
                if mk.sum() < 3:
                    continue
                Ls_s = La[mk]
                f = dict(
                    lin=wls_fit(Ls_s, Rm[mk, iq], Rs[mk, iq], 'lin'),
                    edge=wls_fit(Ls_s, Em[mk, iq], Es[mk, iq], 'lin'),
                    corn=wls_fit(Ls_s, Cm[mk, iq], Cs[mk, iq], 'lin'),
                    alpha_e=wls_fit(Ls_s, Aem[mk, iq], Aes[mk, iq], 'lin'),
                    alpha_c=wls_fit(Ls_s, Acm[mk, iq], Acs[mk, iq], 'lin'),
                )
                if mk.sum() >= 4:
                    for yv in [0.5, 1.0, 1.5, 2.0]:
                        f[f'y={yv}'] = wls_fit(Ls_s, Rm[mk, iq], Rs[mk, iq], 'irr', yv)
                    f['log'] = wls_fit(Ls_s, Rm[mk, iq], Rs[mk, iq], 'log')
                if mk.sum() >= 5:
                    fr = wls_fit(Ls_s, Rm[mk, iq], Rs[mk, iq], 'free')
                    if fr is not None:
                        f['free'] = fr
                ent['fits_Z'][f'L>={lmin}'] = f
                ent['fits_Y'][f'L>={lmin}'] = dict(lin=wls_fit(Ls_s, Ym[mk, iq], Ys[mk, iq], 'lin'))
            # Saddle-point exponent f_c(alpha_q^c) = q*alpha_q^c - 2*q - Delta_q^c (d_c=0)
            f24 = ent['fits_Z']['L>=24']
            ac = f24['alpha_c']['slope']; dc = f24['corn']['slope']
            fc = q * ac - 2.0 * q - dc
            ent['f_c'] = float(fc)
            ent['N_min_Lmax'] = float(Ls[-1] ** max(0.0, -fc))
            ent['max_frac_corn'] = {str(L): float(ds[L]['max_frac'][creg][iq]) for L in Ls}
            ent['max_frac_edge'] = {str(L): float(ds[L]['max_frac'][ereg][iq]) for L in Ls}
            res[qk] = ent
        return res

    pairs = [('corn_w4', 'edge_h1'), ('corn_w2', 'edge_h1'), ('corn_w1', 'edge_h1'),
             ('corn_w4', 'edge_h2'), ('corn_w4', 'edge_d1'), ('corn_w4', 'edge_h1_l6')]
    pairs_out = {f"{c}_vs_{e}": compute_pair(c, e) for c, e in pairs}
    mr = pairs_out['corn_w4_vs_edge_h1']

    print(f"\n=== PRIMARY UNBIASED TABLE (Z_q = L^{{2q}}<rho^q>): corn_w4 vs edge_h1 (L={Ls[0]}..{Ls[-1]}) ===")
    hdr = (f"{'q':>5s} | {'De(24)':>13s} | {'Dc(24)':>13s} | {'f_c':>5s} {'Nmin':>6s} | "
           f"{'dqZ(lin,24)':>13s} {'p':>5s} | {'dqZ(y=1,24)':>13s} {'p':>5s} | {'dqZ(lin,48)':>13s} | {'dqY(lin,24)':>13s}")
    print(hdr)
    print('-' * len(hdr))
    for q in q_grid:
        qk = f"{q:.2f}"
        f24 = mr[qk]['fits_Z']['L>=24']
        f48 = mr[qk]['fits_Z'].get('L>=48', {}).get('lin')
        fy = mr[qk]['fits_Y']['L>=24']['lin']
        def fm(d):
            return f"{d['slope']:+6.4f}±{d['se']:.4f}" if d else "     ---     "
        print(f"{q:5.2f} | {fm(f24['edge'])} | {fm(f24['corn'])} | {mr[qk]['f_c']:+5.2f} {mr[qk]['N_min_Lmax']:6.0f} | "
              f"{fm(f24['lin'])} {f24['lin']['p']:5.2f} | {fm(f24.get('y=1.0'))} {f24.get('y=1.0',{}).get('p',float('nan')):5.2f} | "
              f"{fm(f48)} | {fm(fy)}")

    # Also test restricted well-sampled window L <= 96 for q >= 0.75 (where f_c <= -0.4 -> Nmin << n_96!)
    print("\n=== Unbiased Check on L <= 96 Only (high stats: n=6.5k..34k, maxFc<=0.028 at q=1.5) ===")
    mk96 = La <= 96
    Ls96 = La[mk96]
    sub96_out = {}
    for qq in [-0.5, -0.3, 0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5]:
        iq = int(np.argmin(np.abs(q_grid - qq)))
        rm, rs, cm, cs, em, es = [], [], [], [], [], []
        for L in Ls:
            if L > 96:
                continue
            cf, cj, _, _ = lnZ_jk(ds[L], 'corn_w4')
            ef, ej, _, _ = lnZ_jk(ds[L], 'edge_h1')
            rm.append(cf[iq] - 2.0 * ef[iq]); rs.append(jk_stats(cj[:, iq] - 2.0 * ej[:, iq])[1])
            cm.append(cf[iq]); cs.append(jk_stats(cj[:, iq])[1])
            em.append(ef[iq]); es.append(jk_stats(ej[:, iq])[1])
        r = wls_fit(Ls96, np.array(rm), np.array(rs), 'lin')
        r1 = wls_fit(Ls96, np.array(rm), np.array(rs), 'irr', 1.0)
        rc = wls_fit(Ls96, np.array(cm), np.array(cs), 'lin')
        re = wls_fit(Ls96, np.array(em), np.array(es), 'lin')
        sub96_out[f"{qq:.2f}"] = dict(dq_lin=r, dq_y1=r1, corn=rc, edge=re)
        print(f"  q={qq:+5.2f}: De={re['slope']:+.4f}±{re['se']:.4f} Dc={rc['slope']:+.4f}±{rc['se']:.4f} | "
              f"dqZ(lin)={r['slope']:+.4f}±{r['se']:.4f} ({r['chi2']:.1f}/{r['dof']}, p={r['p']:.2f}) | "
              f"dqZ(y=1)={r1['slope']:+.4f}±{r1['se']:.4f}")

    # Running 2-point slopes (unbiased Z_q)
    sel_qs = [-0.5, -0.3, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5]
    print("\n=== Running 2-Point Slopes delta_q^Z(L1, L2) [corn_w4 vs edge_h1] ===")
    print(f"{'L1-L2':>8s} " + " ".join(f"{q:12.2f}" for q in sel_qs))
    for i in range(len(Ls) - 1):
        row = f"{Ls[i]:3d}-{Ls[i+1]:<4d}"
        for q in sel_qs:
            tp = mr[f"{q:.2f}"]['twopt_Z'][i]
            row += f" {tp['val']:+6.3f}±{tp['se']:.3f}"
        print(row)

    # Region sensitivity (unbiased Z_q, L>=24)
    print("\n=== Region Sensitivity (unbiased dqZ, L>=24 lin) ===")
    for pkey, pres in pairs_out.items():
        vals = " ".join(f"q={qq:+.2f}:{pres[f'{qq:.2f}']['fits_Z']['L>=24']['lin']['slope']:+.4f}±{pres[f'{qq:.2f}']['fits_Z']['L>=24']['lin']['se']:.4f}"
                        for qq in [-0.5, -0.3, 0.25, 0.5, 0.75, 1.0, 1.25])
        print(f"  {pkey:22s}: {vals}")

    # Mirlin symmetry (unbiased Z_q, L>=24 and L<=96)
    print("\n=== Mirlin Symmetry (unbiased Z_q): Delta_q - Delta_{1-q} (all L and L<=96) ===")
    mirlin_out = {}
    for qq in [0.1, 0.2, 0.25, 0.3, 0.4, -0.1, -0.2, -0.3, -0.5]:
        qm = 1.0 - qq
        if not any(np.isclose(q_grid, qm)):
            continue
        fq = mr[f"{qq:.2f}"]['fits_Z']['L>=24']; fqm = mr[f"{qm:.2f}"]['fits_Z']['L>=24']
        iq = int(np.argmin(np.abs(q_grid - qq))); iqm = int(np.argmin(np.abs(q_grid - qm)))
        # Paired jackknife difference across all L and L<=96
        for tag, mask in [('all', np.ones(len(Ls), bool)), ('L<=96', La <= 96)]:
            dm_c, ds_c, dm_e, ds_e = [], [], [], []
            for iL, L in enumerate(Ls):
                if not mask[iL]:
                    continue
                cf, cj, _, _ = lnZ_jk(ds[L], 'corn_w4')
                ef, ej, _, _ = lnZ_jk(ds[L], 'edge_h1')
                dm_c.append(cf[iq] - cf[iqm]); ds_c.append(jk_stats(cj[:, iq] - cj[:, iqm])[1])
                dm_e.append(ef[iq] - ef[iqm]); ds_e.append(jk_stats(ej[:, iq] - ej[:, iqm])[1])
            rc = wls_fit(La[mask], np.array(dm_c), np.array(ds_c), 'lin')
            re = wls_fit(La[mask], np.array(dm_e), np.array(ds_e), 'lin')
            if tag == 'all':
                mirlin_out[f"{qq:.2f}"] = dict(corn_all=rc, edge_all=re)
            else:
                mirlin_out[f"{qq:.2f}"]['corn_le96'] = rc
                mirlin_out[f"{qq:.2f}"]['edge_le96'] = re
        mc_a = mirlin_out[f"{qq:.2f}"]['corn_all']; me_a = mirlin_out[f"{qq:.2f}"]['edge_all']
        mc_9 = mirlin_out[f"{qq:.2f}"]['corn_le96']; me_9 = mirlin_out[f"{qq:.2f}"]['edge_le96']
        print(f"  q={qq:+5.2f}v{qm:+5.2f} | ALL: edge={me_a['slope']:+.4f}±{me_a['se']:.4f} corn={mc_a['slope']:+.4f}±{mc_a['se']:.4f} | "
              f"L<=96: edge={me_9['slope']:+.4f}±{me_9['se']:.4f} corn={mc_9['slope']:+.4f}±{mc_9['se']:.4f}")

    # Bulk check
    print("\n=== Bulk Check (unbiased Z_q, L>=24) ===")
    bulk_out = {}
    for qq in [-0.5, -0.3, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5]:
        iq = int(np.argmin(np.abs(q_grid - qq)))
        bm, bs = [], []
        for L in Ls:
            bf, bj, _, _ = lnZ_jk(ds[L], 'bulk')
            bm.append(bf[iq]); bs.append(jk_stats(bj[:, iq])[1])
        r = wls_fit(La, np.array(bm), np.array(bs), 'lin')
        bulk_out[f"{qq:.2f}"] = r
        print(f"  q={qq:+5.2f}: Delta_b={r['slope']:+.4f}±{r['se']:.4f} ({r['chi2']:.1f}/{r['dof']})")

    # Cylinder check
    cyl_out = {}
    if cds:
        cLs = sorted(cds.keys()); cLa = np.array(cLs, float)
        print(f"\n=== Cylinder Straight-Edge Check (L={cLs}) ===")
        for reg in ['bulk', 'edge_h1']:
            cyl_out[reg] = {}
            for qq in [-0.5, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5]:
                iq = int(np.argmin(np.abs(q_grid - qq)))
                ym, ys = [], []
                for L in cLs:
                    zf, zj, af, aj = lnZ_jk(cds[L], reg)
                    if qq == 0.0:
                        ym.append(af[iq]); ys.append(jk_stats(aj[:, iq])[1])
                    else:
                        ym.append(zf[iq]); ys.append(jk_stats(zj[:, iq])[1])
                r = wls_fit(cLa, np.array(ym), np.array(ys), 'lin')
                cyl_out[reg][f"{qq:.2f}"] = r
            print(f"  cyl {reg:8s}: alpha0={cyl_out[reg]['0.00']['slope']:.4f}±{cyl_out[reg]['0.00']['se']:.4f} "
                  f"D(0.5)={cyl_out[reg]['0.50']['slope']:+.4f}±{cyl_out[reg]['0.50']['se']:.4f} "
                  f"D(1.0)={cyl_out[reg]['1.00']['slope']:+.4f}±{cyl_out[reg]['1.00']['se']:.4f}")

    # Direct alpha_0 paired difference (unbiased)
    print("\n=== Paired alpha_0^{corn_w4} - 2*alpha_0^{edge_h1} + 2 ===")
    d0m, d0s = [], []
    for L in Ls:
        _, _, acf, acj = lnZ_jk(ds[L], 'corn_w4')
        _, _, aef, aej = lnZ_jk(ds[L], 'edge_h1')
        d0m.append(acf[iq0] - 2.0 * aef[iq0])
        d0s.append(jk_stats(acj[:, iq0] - 2.0 * aej[:, iq0])[1])
    d0_res = {}
    for lmin in [24, 32, 48, 64]:
        mk = La >= lmin
        if mk.sum() < 3:
            continue
        r = wls_fit(La[mk], np.array(d0m)[mk], np.array(d0s)[mk], 'lin')
        d0_res[f'L>={lmin}'] = dict(diff=r['slope'] + 2.0, se=r['se'], chi2=r['chi2'], dof=r['dof'], p=r['p'])
        print(f"  L>={lmin:2d}: {r['slope'] + 2.0:+.4f}±{r['se']:.4f} ({r['chi2']:.1f}/{r['dof']}, p={r['p']:.2f})")

    # Relative deviation delta_q / (2 Delta_q^edge) in clean pre-cutoff window
    print("\n=== Relative Deviation delta_q / (2 Delta_q^edge) (L>=24, unbiased Z_q) ===")
    for qq in [-0.5, -0.3, -0.25, -0.2, -0.1, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75]:
        f = mr[f"{qq:.2f}"]['fits_Z']['L>=24']
        denom = 2.0 * f['edge']['slope']
        print(f"  q={qq:+5.2f}: dq={f['lin']['slope']:+.4f}±{f['lin']['se']:.4f} | 2*De={denom:+.4f} | rel={f['lin']['slope']/denom*100:+.2f}%±{f['lin']['se']/abs(denom)*100:.2f}% | z={f['lin']['slope']/f['lin']['se']:+.2f}σ")

    hist_out = {reg: hist_moments(ht) for reg, ht in ds[Ls[-1]]['hist'].items()}
    print(f"\n=== PDF Moments at L={Ls[-1]} ===")
    for reg, hm in hist_out.items():
        print(f"  {reg:10s}: count={hm['total']} mean={hm['mean']:+.3f} std={hm['std']:.3f} skew={hm['skew']:+.3f}")

    if args.json:
        payload = dict(meta=meta_out, Ls=Ls, total_samples=tot_samp, q_grid=[float(x) for x in q_grid],
                       alpha0=alpha0_out, d_alpha0=d0_res, pairs=pairs_out, sub96=sub96_out,
                       mirlin=mirlin_out, bulk=bulk_out, cyl=cyl_out, hist_Lmax=hist_out)
        with open(args.json, 'w') as f:
            json.dump(payload, f, indent=2)
        print(f"\nSaved -> {args.json}")


if __name__ == '__main__':
    main()
