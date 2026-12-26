#!/usr/bin/env python3
"""Independent checks of both estimator tables, starting from archived RQ/LRQ.

No imports from the analysis scripts. The regression below partials out the
nuisance columns, and the error of the difference uses explicit paired
deletions of blocks within each size, keeping the fit weights fixed.
"""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import gammaincc

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
C, E = 'corn_w4', 'edge_h1'


def close(a, b, label):
    if not np.allclose(a, b, atol=2e-10, rtol=1e-9):
        raise AssertionError(f'{label}: recomputed {a}, recorded {b}')


def read_blocks():
    grouped, seeds, attempts, failures, grid = {}, set(), 0, 0, None
    paths = sorted(DATA.glob('*/sq_L*.dat'))
    if len(paths) != 17:
        raise AssertionError('Expected 17 independent square shards')
    for path in paths:
        with path.open() as fh:
            tokens = fh.readline().split()[1:]
            h = dict(zip(tokens[::2], tokens[1::2]))
            L, N, B = (int(h[k]) for k in ('L', 'n_samples', 'n_blocks'))
            close([float(h[k]) for k in ('pbc_x', 'W', 'Ec', 'tau')], [0, 5.952, 1, 0.02], path)
            # Generator seeds in run_production for the disorder in each attempt.
            shard = {int(h['seed']) + 1000003 * i for i in range(N)}
            if seeds & shard:
                raise AssertionError(f'Repeated disorder seed for {path}')
            seeds.update(shard)
            attempts += N
            failures += int(h['n_fail'])
            q = np.array([float(v) for v in fh.readline().split()[2:]])
            if grid is None:
                grid = q
            close(q, grid, 'q grid')
            sizes = dict(s.split(':') for s in fh.readline().split()[2:])
            close([int(sizes[C]), int(sizes[E])], [64, 2*L], 'region sizes')
            count = np.array([float(v) for v in fh.readline().split()[1:]])
            close([len(count), count.sum()], [B, N - int(h['n_fail'])], 'block counts')
            arrays = {key: np.full((B, len(q)), np.nan)
                      for key in (('RQ', C), ('RQ', E), ('LRQ', E), ('LRQ', C))}
            for line in fh:
                head = line.split(maxsplit=3)
                key = tuple(head[:2])
                if key in arrays:
                    arrays[key][int(head[2])] = np.fromstring(head[3], sep=' ')
            if not all(np.isfinite(a).all() for a in arrays.values()):
                raise AssertionError(f'Incomplete data in {path}')
            grouped.setdefault(L, []).append((count, *arrays.values()))
    close([attempts, failures], [118600, 5], 'square ensemble totals')
    close(sorted(grouped), [24, 32, 48, 64, 96, 128, 192, 256], 'sizes')
    return grid, {L: tuple(np.concatenate(v) for v in zip(*grouped[L])) for L in sorted(grouped)}


def per_size(L, arrays, q):
    # Row zero is the full data, rows 1 through B are block deletions.
    def totals(a):
        return np.concatenate([a.sum(axis=0, keepdims=True), a.sum(axis=0) - a])
    n, c, e, le, lc = (totals(arr) for arr in arrays)
    c, e, le, lc = (arr / n[:, None] for arr in (c, e, le, lc))
    j0, j1 = list(q).index(0.), list(q).index(1.)
    sc, se = c * L**2, e * L**2
    z = np.log((c / e**2) * L**(-2*q))
    y = np.log((c / c[:, [j1]]**q) / (e / e[:, [j1]]**q)**2)
    close(y, z - q * z[:, [j1]], f'normalization L={L}')
    z[:, q == 0] = 0.
    y[:, (q == 0) | (q == 1)] = 0.
    return dict(Z=z, Y=y, D=y-z, c=np.log(sc[:, j1]), e=np.log(se[:, j1]),
                alpha=le/e, edge=np.log(e*L**(2*q)),
                d_alpha0=lc[:, j0] - 2*le[:, j0] - 2*math.log(L),
                d_alpha0_Y=(lc[:, j0] - np.log(c[:, j1])) -
                           2*(le[:, j0] - np.log(e[:, j1])))


def jk_var(v):
    # np.var uses denominator B, hence the factor B - 1.
    return (len(v)-1) * np.var(v)


def fit(L, data, corrected):
    """Residualize -log L against a constant and, if required, 1/L."""
    v = np.array([d[0] for d in data])
    var = np.array([jk_var(d[1:]) for d in data])
    if (var == 0).all() and (v == 0).all():
        return dict(slope=0., se=0.), np.zeros(len(v))
    w = 1/var
    def residual(x):
        x = x - np.average(x, weights=w)
        if corrected:
            t = 1/L - np.average(1/L, weights=w)
            x = x - t * ((t*w) @ x) / ((t*w) @ t)
        return x
    x = residual(-np.log(L))
    information = (x*w) @ x
    row = x*w / information
    slope = row @ v
    chi = w @ (residual(v) - x*slope)**2
    dof = len(L) - 2 - int(corrected)
    return dict(slope=slope, se=1/math.sqrt(information), chi2=chi, dof=dof,
                p=gammaincc(dof/2, chi/2)), row


def compare_fit(computed, recorded, label):
    for key, value in computed.items():
        close(value, recorded[key], f'{label}/{key}')


def verify():
    q, grouped = read_blocks()
    j1, jh = list(q).index(1.), list(q).index(0.5)
    sizes = np.array(list(grouped), dtype=float)
    values = [per_size(L, a, q) for L, a in grouped.items()]
    summary = json.loads((DATA/'summary_final.json').read_text())
    main = summary['pairs']['corn_w4_vs_edge_h1']
    result = json.loads((ROOT/'result.json').read_text())
    close(result['tested']['L'], sizes, 'result sizes')
    close(result['tested']['accepted'], [a[0].sum() for a in grouped.values()], 'accepted counts')
    close(result['tested']['q'], q[(q >= -.5) & (q <= .6) & (q != 0)], 'tested grid')
    close(summary['q_grid'], q, 'archived q grid')
    close(summary['Ls'], sizes, 'archived sizes')
    for L, ob in zip(grouped, values):
        recorded = summary['log_ratios'][str(L)]
        z, y = ob['Z'][1:], ob['Y'][1:]
        for key in ('Z', 'Y'):
            close(ob[key][0], recorded[key], f'{L}/{key}')
            se = math.sqrt(len(z)-1) * ob[key][1:].std(axis=0)
            close(se, recorded[key+'_se'], f'{L}/{key}_se')
        cov = (len(z)-1)*((z-z.mean(axis=0))*(y-y.mean(axis=0))).mean(axis=0)
        close(cov, recorded['cov_ZY'], f'{L}/cov_ZY')
    # A site reaching the 1e-300 floor would contribute 1e150 to
    # the sum of inverse square roots before averaging over sites.
    jm = list(q).index(-.5)
    largest = max(max(64*c[:, jm].max(), 2*L*e[:, jm].max())
                  for L, (_, c, e, _, _) in grouped.items())
    if not 0 < largest < 1e149:
        raise AssertionError('Cannot exclude clipping in the two principal regions')
    print(f'Maximum site sum at q=-.5 across main-region blocks = {largest:.6g} (floor test)')
    for name in ['d_alpha0', 'd_alpha0_Y']:
        for kind in ['L>=24', 'invL']:
            slope, _ = fit(sizes, [ob[name] for ob in values], kind == 'invL')
            slope['diff'] = slope.pop('slope')
            compare_fit(slope, summary[name][kind], name+'/'+kind)
    rows = {}
    with (DATA/'estimator_comparison.csv').open() as fh:
        for row in csv.DictReader(fh):
            key = (row['q'], row['Lmax'])
            if key in rows:
                raise AssertionError(f'Duplicate comparison {key}')
            rows[key] = row
    for end in range(4, len(sizes)+1):
        L = sizes[:end]
        cutoff = str(int(L[-1]))
        snapshot = summary['lmax_scan'][cutoff]
        for i, qq in enumerate(q):
            qs = f'{qq:.2f}'
            row = rows.pop((qs, cutoff))
            close([int(row['Lmin']), int(row['n_sizes'])], [24, end], 'window')
            panel = {k: [obs[k][:, i] for obs in values[:end]] for k in ('Z', 'Y', 'D')}
            for name in ['lin', 'invL']:
                corrected = name == 'invL'
                fits = snapshot[name]['moments'][qs]
                label = f'q={qs}/max={cutoff}/{name}'
                slopes, coeff = {}, {}
                for key, obs in [('Z', 'Z'), ('Y', 'Y'), ('fit_of_difference', 'D')]:
                    f, coeff[obs] = fit(L, panel[obs], corrected)
                    slopes[obs] = f['slope']
                    if obs != 'D' and f['se'] == 0:
                        for stat in ('chi2', 'dof', 'p'):
                            if row[f'{name}_{key}_{stat}'] != '' or fits[key][stat] is not None:
                                raise AssertionError(f'{label}/{key} has a fit test for an identity')
                    for stat in f:
                        if obs == 'D' and stat not in ['slope', 'se']:
                            continue
                        field = f'{name}_{key}' + ('' if stat == 'slope' else '_'+stat)
                        close(f[stat], float(row[field]), label+'/'+field)
                        close(f[stat], fits[key][stat], label+'/JSON/'+key+'/'+stat)
                    if obs != 'D' and end == len(sizes):
                        z = main[qs]['fits_'+obs]['L>=24']['y=1.0' if corrected else 'lin']
                        compare_fit(f, z, label+'/all/'+obs)
                # Estimate the variance of the literal difference directly,
                # rather than subtracting a covariance from two variances.
                variance = 0.
                for a in range(end):
                    delta = (coeff['Y'][a]*panel['Y'][a][1:] -
                             coeff['Z'][a]*panel['Z'][a][1:])
                    variance += jk_var(delta)
                gap = slopes['Y'] - slopes['Z']
                close(gap, float(row[name+'_Y_minus_Z']), label+'/gap')
                close(math.sqrt(variance), float(row[name+'_Y_minus_Z_se']), label+'/gap_se')
                compare_fit(dict(slope=gap, se=math.sqrt(variance)), fits['Y_minus_Z'], label+'/gap')
                covariance = (fits['Z']['se']**2 + fits['Y']['se']**2 - variance)/2
                close(covariance, float(row[name+'_cov_ZY']), label+'/covariance')
                close(covariance, fits['covariance'], label+'/JSON/covariance')
                if i == j1:
                    m = snapshot[name]['first_moment']
                    for field, obs in [('corner', 'c'), ('edge', 'e')]:
                        f, _ = fit(L, [item[obs] for item in values[:end]], corrected)
                        compare_fit(f, m[field], label+'/'+field)
                    compare_fit(fits['Z'], m['ratio'], label+'/first ratio')
        print(f'24 through {cutoff}: {len(q)} moments, both fits and paired contrasts verified')
    if rows:
        raise AssertionError('Unexpected CSV rows')
    for model, recorded in result['comparison']['q_half_all_sizes'].items():
        f = summary['lmax_scan']['256'][model]['moments']['0.50']
        for name, fields in recorded.items():
            for field in ['slope', 'se']:
                close(round(f[name][field], 5), fields[field], 'rounded result/'+name)
    for i, qq in enumerate(q):
        if -0.5 <= qq <= 0.6 and qq != 0:
            f = main[f'{qq:.2f}']['fits_Z']['L>=24']
            for k in ['edge', 'alpha']:
                observed = [obs[k][:, i] for obs in values]
                fit_result, _ = fit(sizes, observed, True)
                compare_fit(fit_result, f['edge_invL' if k == 'edge' else 'alpha_e_invL'], k)
    z, _ = fit(sizes, [obs['Z'][:, jh] for obs in values], True)
    e, _ = fit(sizes, [obs['edge'][:, jh] for obs in values], True)
    print(f"q=.50 corrected Z = {z['slope']:+.5f} ± {z['se']:.5f}, "
          f"SE / abs(2*Delta_e) = {100*z['se']/abs(2*e['slope']):.3f}%")
    print('PASS')


if __name__ == '__main__':
    verify()
