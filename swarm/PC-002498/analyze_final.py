#!/usr/bin/env python3
"""Paired analysis of the archived SU(2) squares for PC-002498.

Z_q = L^(2q) <rho^q> follows the question. Y_q = Z_q / Z_1^q uses the
empirical mean in each region. Compare both using the same block deletions.
The primary extrapolation allows a 1/L term in the log observable.
"""
import argparse
import glob
import json
import math

import numpy as np

from analyze import load_file, merge_datasets, jk_stats, make_jk_lnY_lnA
from paired_fits import wls_fit, jk_cov, maximum_size_scan, export_comparison

PAIRS = [('corn_w4', 'edge_h1'), ('corn_w2', 'edge_h1'), ('corn_w1', 'edge_h1'),
         ('corn_w4', 'edge_h2'), ('corn_w4', 'edge_d1'), ('corn_w4', 'edge_h1_l6')]
REGIONS = ['bulk', 'bulk6', 'edge_h1', 'edge_h1_l6', 'edge_h2', 'edge_d1',
           'corn_w1', 'corn_w2', 'corn_w4', 'corn_sh01', 'corn_sh11']
LOWER_CUTS = [24, 32, 48, 64, 96]
MODELS = {'lin': ('lin',), 'y=1.0': ('irr', 1.0), 'y=0.5': ('irr', 0.5),
          'y=1.5': ('irr', 1.5), 'y=2.0': ('irr', 2.0), 'log': ('log',)}


def read_ensemble(patterns, pbc_x):
    """Pool disjoint shards with matching geometry, parameters and q grid."""
    by_L, seen = {}, set()
    parameters = None
    for pat in patterns:
        paths = sorted(glob.glob(pat))
        if not paths:
            raise FileNotFoundError(f'No files matched {pat}')
        for path in paths:
            d = load_file(path)
            m, c, qs = d['meta'], d['blk_cnt'], d['q_grid']
            if m['pbc_x'] != pbc_x:
                raise ValueError(f'Wrong boundary conditions in {path}')
            if parameters is None:
                parameters = m['W'], m['Ec'], list(qs)
            if parameters != (m['W'], m['Ec'], list(qs)):
                raise ValueError(f'Incompatible parameters or moments in {path}')
            if m['seed'] in seen:
                raise ValueError(f'Repeated seed in {path}')
            seen.add(m['seed'])
            if len(c) != m['n_blocks'] or min(c) <= 0 or c.sum() != m['n_samples'] - m['n_fail']:
                raise ValueError(f'Block counts disagree with header in {path}')
            for reg, arr in d['rq'].items():
                if (arr.shape != (len(c), len(qs)) or np.any(arr <= 0)
                        or not np.allclose(arr[:, list(qs).index(0.)], c, rtol=0., atol=1e-10)):
                    raise ValueError(f'Invalid RQ data for {reg} in {path}')
            by_L.setdefault(int(m['L']), []).append(d)
    if patterns and len(by_L) < 3:
        raise ValueError('At least three sizes required')
    return {L: merge_datasets(parts) for L, parts in sorted(by_L.items())}


def lnZ_jk(ds, reg):
    """Return log Z_q and A_q = <rho^q log rho>/<rho^q>, full and delete-block."""
    q, L = ds['q_grid'], ds['meta']['L']
    c = ds['blk_cnt'][:, None]
    rq, lrq = ds['rq'][reg], ds['lrq'][reg]
    total = rq.sum(axis=0)
    shift = 2.0 * q * math.log(L)
    full = np.log(total / c.sum()) + shift
    replicas = np.log((total - rq) / (c.sum() - c)) + shift
    return full, replicas, lrq.sum(axis=0) / total, (lrq.sum(axis=0) - lrq) / (total - rq)


def lnY_jk(ds, reg):
    """Compute log Y directly from raw regional moments, before differencing."""
    return make_jk_lnY_lnA(ds, reg)[:2]


class Series:
    """A log observable with one full vector and one replicate matrix per size."""

    def __init__(self, data):
        full, jk = zip(*data)
        self.v = np.array(full)
        self.jk = list(jk)
        self.se = np.array([jk_stats(j)[1] for j in jk])

    def minus(self, other, scale=1.0):
        return Series([(a - scale * b, ja - scale * jb)
                       for a, b, ja, jb in zip(self.v, other.v, self.jk, other.jk)])

    def column(self, i):
        return Series([(v[[i]], m[:, [i]]) for v, m in zip(self.v, self.jk)])

    def q_difference(self, i, j):
        return Series([(v[[i]] - v[[j]], m[:, [i]] - m[:, [j]]) for v, m in zip(self.v, self.jk)])

    def fit(self, L, iq, mask, model='lin'):
        return wls_fit(L[mask], self.v[mask, iq], self.se[mask, iq], *MODELS[model])


def observables(ds, reg):
    """Regional log moments Z, Y and log-density averages A on shared blocks."""
    raw = [lnZ_jk(d, reg) for d in ds.values()]
    Z = Series([(f, j) for f, j, _, _ in raw])
    A = Series([(a, b) for _, _, a, b in raw])
    Y = Series([lnY_jk(d, reg) for d in ds.values()])
    return Z, Y, A


def check_normalization(Z, Y, qs):
    """Test the exact pointwise log-ratio identity, including each deletion."""
    i = list(qs).index(1.)
    errs = [np.max(np.abs(y - (z - qs * z[:, [i]])))
            for z, y in zip([Z.v] + Z.jk, [Y.v] + Y.jk)]
    if max(errs) > 1e-12:
        raise ArithmeticError('Mean-normalization identity failed')
    return float(max(errs))


def ensemble_table(ds, qs):
    out = {}
    i1 = list(qs).index(1.)
    for L, d in ds.items():
        m, n = d['meta'], d['blk_cnt']
        row = dict(n=int(m['n_samples']), fail=int(m['n_fail']), accepted=int(n.sum()),
                   blocks=len(n), min_block=int(n.min()), max_block=int(n.max()),
                   max_res=float(m['max_res']))
        for g, r in [('c', 'corn_w4'), ('e', 'edge_h1')]:
            u = d['rq'][r][:, i1] * L**2
            row[f'rho1_{g}_L2'] = float(u.sum() / n.sum())
            row[f'rho1_{g}_L2_se'] = float(jk_stats((u.sum() - u) / (n.sum() - n))[1])
        for q in [0.5, 0.6, 1.0, 1.5]:
            row[f'maxFc_{round(q*10):02}'] = float(d['max_frac']['corn_w4'][list(qs).index(q)])
        out[str(L)] = row
    return out


def analyze_pair(ds, L, qs, regions, corner, edge):
    C, CY, Ac = regions[corner]
    E, EY, Ae = regions[edge]
    Z, Y = C.minus(E, 2), CY.minus(EY, 2)
    discrepancy = check_normalization(Z, Y, qs)
    out = {}
    for i, q in enumerate(qs):
        fZ, fY = {}, {}
        for low in LOWER_CUTS:
            mask = L >= low
            if mask.sum() < 3:
                continue
            models = MODELS if mask.sum() >= 4 else ('lin',)
            z = {k: Z.fit(L, i, mask, k) for k in models}
            y = {k: Y.fit(L, i, mask, k) for k in models}
            for key, series in [('edge', E), ('corn', C), ('alpha_e', Ae), ('alpha_c', Ac)]:
                z[key] = series.fit(L, i, mask)
                if mask.sum() >= 4:
                    z[key + '_invL'] = series.fit(L, i, mask, 'y=1.0')
            fZ[f'L>={low}'], fY[f'L>={low}'] = z, y
        # Only a finite-size diagnostic, with a linear fit of the log-density average.
        ref = fZ['L>=24']
        fc = float(q * (ref['alpha_c']['slope'] - 2.0) - ref['corn']['slope'])
        two_point = []
        for j in range(len(L) - 1):
            dx = math.log(L[j+1] / L[j])
            two_point.append(dict(L1=int(L[j]), L2=int(L[j+1]),
                                  val=float((Z.v[j, i] - Z.v[j+1, i]) / dx),
                                  se=math.hypot(Z.se[j, i], Z.se[j+1, i]) / dx))
        out[f'{q:.2f}'] = dict(fits_Z=fZ, fits_Y=fY, twopt_Z=two_point, f_c=fc,
            max_frac_corn={str(l): float(d['max_frac'][corner][i]) for l, d in ds.items()},
            max_frac_edge={str(l): float(d['max_frac'][edge][i]) for l, d in ds.items()})
    return out, Z, Y, discrepancy


def controls(ds):
    """The cylinder and metallic squares are separate ensembles with three sizes."""
    if not ds:
        return {}
    L = np.array(list(ds), float)
    mask = L > 0
    qs = list(next(iter(ds.values()))['q_grid'])
    out = {}
    for reg in ['bulk', 'edge_h1']:
        Z, _, A = observables(ds, reg)
        out[reg] = {f'{q:.2f}': (A if q == 0 else Z).fit(L, qs.index(q), mask)
                    for q in (-0.5, 0., 0.25, 0.5, 0.75, 1., 1.5)}
    return out


def analyze(ds, cyl, met):
    sizes = list(ds)
    L = np.array(sizes, float)
    qs = ds[sizes[0]]['q_grid']
    iq0, iq1 = list(qs).index(0.), list(qs).index(1.)
    regions = {r: observables(ds, r) for r in REGIONS}
    meta = ensemble_table(ds, qs)
    result = dict(meta=meta, Ls=sizes, W=ds[sizes[0]]['meta']['W'], Ec=ds[sizes[0]]['meta']['Ec'],
                  total_samples=sum(v['n'] for v in meta.values()),
                  total_accepted=sum(v['accepted'] for v in meta.values()),
                  q_grid=qs.tolist(), pairs={}, lmax_scan={}, max_identity_residual=0.)
    for c, e in PAIRS:
        fits, Z, Y, err = analyze_pair(ds, L, qs, regions, c, e)
        result['pairs'][f'{c}_vs_{e}'] = fits
        result['max_identity_residual'] = max(result['max_identity_residual'], err)
        if (c, e) == PAIRS[0]:
            C, _, Ac = regions[c]
            E, _, Ae = regions[e]
            cov = np.array([jk_cov(z, y) for z, y in zip(Z.jk, Y.jk)])
            result['lmax_scan'] = maximum_size_scan(
                L, qs, (Z.v, Z.se), (Y.v, Y.se), cov, (C.v, C.se), (E.v, E.se))
            result['log_ratios'] = {str(l): dict(
                Z=Z.v[i].tolist(), Z_se=Z.se[i].tolist(), Y=Y.v[i].tolist(),
                Y_se=Y.se[i].tolist(), cov_ZY=cov[i].tolist())
                for i, l in enumerate(sizes)}
            result['sub96'] = {}
            mask = L <= 96
            if mask.sum() >= 4:
                for i, q in enumerate(qs):
                    result['sub96'][f'{q:.2f}'] = dict(
                        dq_lin=Z.fit(L, i, mask), dq_y1=Z.fit(L, i, mask, 'y=1.0'),
                        corn=C.fit(L, i, mask), edge=E.fit(L, i, mask))

    result['alpha0'] = {}
    for r in REGIONS:
        result['alpha0'][r] = {f'L>={low}': regions[r][2].fit(L, iq0, L >= low)
                               for low in LOWER_CUTS if (L >= low).sum() >= 3}
    # At q=0, differentiate log ratios before fitting. The deterministic
    # -2 log L term in both derivatives adds 2 to the fitted coefficient.
    direct = Ac.minus(Ae, 2).column(iq0)
    normalized = direct.minus(C.minus(E, 2).column(iq1))
    for key, series in [('d_alpha0', direct), ('d_alpha0_Y', normalized)]:
        result[key] = {}
        for low in LOWER_CUTS:
            if (L >= low).sum() >= 3:
                f = series.fit(L, 0, L >= low)
                f['diff'] = f.pop('slope') + 2.
                result[key][f'L>={low}'] = f
        if len(L) >= 4:
            f = series.fit(L, 0, L > 0, 'y=1.0')
            f['diff'] = f.pop('slope') + 2.
            result[key]['invL'] = f

    result['mirlin'] = {}
    for i, q in enumerate(qs):
        partner = np.flatnonzero(np.isclose(qs, 1-q))
        if not len(partner) or q >= 0.5:
            continue
        row = {}
        for kind, reg in [('corn', C), ('edge', E)]:
            diff = reg.q_difference(i, int(partner[0]))
            row[kind + '_all'] = diff.fit(L, 0, L > 0)
            if (L <= 96).sum() >= 3:
                row[kind + '_le96'] = diff.fit(L, 0, L <= 96)
        result['mirlin'][f'{q:.2f}'] = row
    result['bulk'] = {f'{q:.2f}': regions['bulk'][0].fit(L, i, L > 0)
                      for i, q in enumerate(qs)}
    result['cyl'], result['met'] = controls(cyl), controls(met)
    return result


def resolution(result):
    """Derived checks of the full-range error scale in Sections 5 and 6."""
    L = np.array(result['Ls'], float)
    logs = list(result['log_ratios'].values())
    iq = result['q_grid'].index(.5)
    moments = result['lmax_scan'][str(int(L[-1]))]
    print("\nAll-size resolution checks. Intervals use pointwise normal errors, estimate ± 1.96 SE.")
    for name in ('Z', 'Y'):
        lin = moments['lin']['moments']['0.50'][name]
        corr = moments['invL']['moments']['0.50'][name]
        s, b = corr['se'], corr['slope']
        print(f"  q=.50 {name} slope / SE, linear {lin['slope']/lin['se']:+.3f}, "
              f"corrected {b/s:+.3f}, corrected interval [{b-1.96*s:+.5f}, {b+1.96*s:+.5f}]")
        # The two slopes use the same weights within one observable.
        w = 1/np.array([v[name + '_se'][iq] for v in logs])**2
        x, y = -np.log(L), 1/L
        x -= np.average(x, weights=w)
        y -= np.average(y, weights=w)
        r = (w*x) @ y / math.sqrt(((w*x) @ x)*((w*y) @ y))
        ratio = s/lin['se']
        if not math.isclose(ratio, 1/math.sqrt(1-r*r), rel_tol=1e-10):
            raise ArithmeticError('Variance inflation check failed')
        print(f"  q=.50 {name} weighted corr(-ln L, 1/L)={r:.5f}, SE ratio={ratio:.5f}")
        maximum, q_at = max((abs(m[name]['slope']/m[name]['se']), q) for q, m in
                            moments['invL']['moments'].items() if -.5 <= float(q) <= .6 and float(q))
        print(f'  max |slope|/SE, corrected {name} on test grid = {maximum:.5f} at q={q_at}')


def report(result):
    def fmt(f, key='slope'):
        if f is None:
            return '   unavailable    '
        if f.get('exact'):
            return '   0 (identity)   '
        return f"{f[key]:+.5f} ± {f['se']:.5f}"

    print("Right-angle square ensembles. Errors are pointwise, one standard error.")
    print(f"W={result['W']}, E={result['Ec']}, attempted={result['total_samples']}, "
          f"accepted={result['total_accepted']}")
    print(" L   n_ok   blocks  L² mean corner     L² mean edge      max corner shares at q=.5,.6,1,1.5")
    for l, m in result['meta'].items():
        print(f"{l:>3} {m['accepted']:6} {m['blocks']:6}    "
              f"{m['rho1_c_L2']:.4f} ± {m['rho1_c_L2_se']:.4f}    "
              f"{m['rho1_e_L2']:.4f} ± {m['rho1_e_L2_se']:.4f}    "
              + ' '.join(f"{m['maxFc_'+k]:.5f}" for k in ('05', '06', '10', '15')))
    print(f"Max |log R_Y(q) - log R_Z(q) + q log R_Z(1)|, incl. deletions "
          f"= {result['max_identity_residual']:.2e}")
    print("\nMain 1/L fits and linear sensitivity fits. Z = L^(2q) <rho^q>, Y = Z / Z_1^q.")
    print("corn_w4 vs edge_h1, all sizes. q=0 Z,Y and q=1 Y are identities.")
    print("The primary test covers the nonzero grid from -.50 to .60. Higher q are diagnostics.")
    print("    q    delta Z +1/L       delta Y +1/L       delta Z linear     delta Y linear      edge Z +1/L")
    main = result['pairs']['corn_w4_vs_edge_h1']
    for q, f in main.items():
        z, y = f['fits_Z']['L>=24'], f['fits_Y']['L>=24']
        print(f"{q:>5}    {fmt(z.get('y=1.0'))}   {fmt(y.get('y=1.0'))}   "
              f"{fmt(z['lin'])}   {fmt(y['lin'])}   {fmt(z.get('edge_invL'))}")

    scan = result['lmax_scan']
    if scan:
        print("\nFirst moments. The ratio uses a direct paired fit of log Z_1^c - 2 log Z_1^e.")
        print(" Lmax model    Delta_1 corner      Delta_1 edge        delta_1 ratio")
        for l, entry in scan.items():
            for key in ('lin', 'invL'):
                v = entry[key]['first_moment']
                print(f"{l:>5} {key:>5}    {fmt(v['corner'])}   {fmt(v['edge'])}   {fmt(v['ratio'])}")
        print("\nUpper cutoffs, fixed Lmin. Differences of fits propagate the paired covariance.")
        print("A fit of the log difference has its own weights proportional to those of the q=1 log ratio.")
        print("    q Lmax model   delta Z            delta Y            Y fit - Z fit      fit of difference")
        for q in main:
            for l, entry in scan.items():
                for k in ('lin', 'invL'):
                    f = entry[k]['moments'][q]
                    print(f"{q:>5} {l:>4} {k:>5}   {fmt(f['Z'])}   {fmt(f['Y'])}   "
                          f"{fmt(f['Y_minus_Z'])}   {fmt(f['fit_of_difference'])}")
        z = main['0.50']['fits_Z']['L>=24']
        scale = abs(2 * z['edge_invL']['slope'])
        print("\nAt q=.5 the ratio of the Z standard error to |2 Delta_edge| (both 1/L fits) is "
              f"{z['y=1.0']['se']:.6f} / {scale:.6f} = {100*z['y=1.0']['se']/scale:.3f}%.")
        print("This is a reference scale for one standard error.")
        resolution(result)
        print("\nSlopes of the q derivatives of log ratios at q=0, all sizes")
        for model in ('L>=24', 'invL'):
            tag = 'linear' if model == 'L>=24' else '1/L'
            print(f"  {tag:8} Z {fmt(result['d_alpha0'][model], 'diff')}   "
                  f"Y {fmt(result['d_alpha0_Y'][model], 'diff')}")
        print("\nq=.5 region sensitivity, 1/L fits on all sizes")
        for name, f in result['pairs'].items():
            print(f"{name:23} Z {fmt(f['0.50']['fits_Z']['L>=24']['y=1.0'])}  "
                  f"Y {fmt(f['0.50']['fits_Y']['L>=24']['y=1.0'])}")
        print("\nq=.5 correction sensitivity, all sizes")
        for name in MODELS:
            print(f"{name:8} Z {fmt(z[name])}  Y {fmt(main['0.50']['fits_Y']['L>=24'][name])}")
    for group in ['cyl', 'met']:
        for reg, f in result[group].items():
            print(f"{group} {reg} (linear), alpha_0 {fmt(f['0.00'])}, Delta_.5 {fmt(f['0.50'])}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('files', nargs='+', help='critical open squares, including pilot and production')
    ap.add_argument('--cyl', nargs='*', default=[], help='cylinder control files')
    ap.add_argument('--met', nargs='*', default=[], help='metallic square control files')
    ap.add_argument('--json', help='write the detailed results')
    ap.add_argument('--csv', help='write the complete upper-cutoff comparison')
    args = ap.parse_args()
    ds = read_ensemble(args.files, 0)
    res = analyze(ds, read_ensemble(args.cyl, 1), read_ensemble(args.met, 0))
    report(res)
    if args.json:
        with open(args.json, 'w', encoding='utf-8') as fp:
            json.dump(res, fp, indent=2, allow_nan=False)
            fp.write('\n')
    if args.csv:
        export_comparison(args.csv, np.array(res['Ls']), res['q_grid'], res['lmax_scan'])


if __name__ == '__main__':
    main()
