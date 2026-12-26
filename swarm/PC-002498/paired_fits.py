"""Fitting and maximum-size scans for the right-angle comparison.

All slopes use the coefficient of -log L. Z and Y have separate variance
weights. Their contrast uses the within-size paired jackknife covariance.
"""
import csv
import math

import numpy as np
from scipy.stats import chi2 as chi2_dist


def design(L, mode, y_fixed=None):
    L = np.asarray(L, dtype=float)
    cols = [np.ones(len(L)), -np.log(L)]
    if mode == 'irr':
        cols.append(L ** (-abs(y_fixed)))
    elif mode == 'log':
        cols.append(1.0 / np.log(L))
    elif mode != 'lin':
        raise ValueError(f'Unknown correction: {mode}')
    return np.column_stack(cols)


def fit_with_row(L, values, errors, mode='lin', y_fixed=None):
    """Absolute-error WLS. Also return the row mapping observations to slope."""
    X = design(L, mode, y_fixed)
    d = len(L) - X.shape[1]
    if d <= 0:
        raise ValueError('Too few sizes for a fit with positive residual degrees of freedom')
    values, errors = np.asarray(values), np.asarray(errors)
    if np.all(errors == 0) and np.all(values == 0):
        # Z_0 = Y_0 = Y_1 = 1. No fit or goodness-of-fit test in these cases.
        return dict(slope=0., se=0., chi2=None, dof=None, p=None, exact=True), np.zeros(len(L))
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(errors) & (errors > 0)):
        raise ValueError('Invalid data or error for weighted fit')
    Q, R = np.linalg.qr(X / errors[:, None], mode='reduced')
    left = np.linalg.solve(R, Q.T)
    beta = left @ (values / errors)
    chi2 = float(np.sum(((values - X @ beta) / errors) ** 2))
    # Treat the jackknife errors as fixed, without a chi2/d rescaling.
    out = dict(slope=float(beta[1]), se=float(np.linalg.norm(left[1])),
               chi2=chi2, dof=d, p=float(chi2_dist.sf(chi2, d)), c=float(beta[0]))
    if len(beta) == 3:
        out['b'] = float(beta[2])
    return out, left[1] / errors


def wls_fit(Ls, ym, ys, mode='lin', y_fixed=None):
    return fit_with_row(Ls, ym, ys, mode, y_fixed)[0]


def jk_cov(x, y):
    """Covariance for corresponding columns of two arrays of delete-block values."""
    B = len(x)
    return ((B - 1) / B) * np.sum((x - x.mean(axis=0)) * (y - y.mean(axis=0)), axis=0)


def maximum_size_scan(Ls, q_grid, Z, Y, cov_ZY, corner, edge):
    """Fit consecutive prefixes starting at the smallest L, with at least 4 sizes.

    Z and Y are (values, standard errors) of the respective log ratios, each
    shaped (sizes, moments). corner and edge are the same for regional log Z.
    The difference of fitted slopes and the fit of the difference have
    different weights. Report both.
    """
    out = {}
    iq1 = list(q_grid).index(1.0)
    for end in range(4, len(Ls) + 1):
        L = Ls[:end]
        entry = {}
        for key, model in [('lin', ('lin',)), ('invL', ('irr', 1.0))]:
            def fit(series, iq):
                v, s = series
                return fit_with_row(L, v[:end, iq], s[:end, iq], *model)

            first, _ = fit(Z, iq1)
            fits = {}
            for i, q in enumerate(q_grid):
                z, rz = fit(Z, i)
                y, ry = fit(Y, i)
                cov = float(np.dot(rz * ry, cov_ZY[:end, i]))
                gap_var = y['se']**2 + z['se']**2 - 2 * cov
                if gap_var < -1e-14:
                    raise ValueError('Negative paired variance')
                # The log difference is -q times the first-moment log ratio,
                # so its own inverse-variance fit has the q=1 Z weights.
                fits[f'{q:.2f}'] = dict(
                    Z=z, Y=y, covariance=cov,
                    Y_minus_Z=dict(slope=y['slope'] - z['slope'], se=math.sqrt(max(0., gap_var))),
                    fit_of_difference=dict(slope=float(-q * first['slope']),
                                           se=float(abs(q) * first['se'])))
            entry[key] = dict(first_moment=dict(corner=fit(corner, iq1)[0],
                                                 edge=fit(edge, iq1)[0], ratio=first),
                              moments=fits)
        out[str(int(L[-1]))] = entry
    return out


def export_comparison(filename, Ls, q_grid, scan):
    """One row per (q, Lmax) including both models and the paired contrasts."""
    rows = []
    for q in q_grid:
        for size, entry in scan.items():
            row = dict(q=f'{q:.2f}', Lmin=int(Ls[0]), Lmax=int(size),
                       n_sizes=int(np.sum(Ls <= int(size))))
            for m in ('lin', 'invL'):
                f = entry[m]['moments'][row['q']]
                for k in ('Z', 'Y'):
                    row[f'{m}_{k}'] = f[k]['slope']
                    row[f'{m}_{k}_se'] = f[k]['se']
            for m in ('lin', 'invL'):
                f = entry[m]['moments'][row['q']]
                for k in ('Y_minus_Z', 'fit_of_difference'):
                    row[f'{m}_{k}'] = f[k]['slope']
                    row[f'{m}_{k}_se'] = f[k]['se']
                row[f'{m}_cov_ZY'] = f['covariance']
                for k in ('Z', 'Y'):
                    for statistic in ('chi2', 'dof', 'p'):
                        row[f'{m}_{k}_{statistic}'] = f[k][statistic]
            rows.append(row)
    if not rows:
        raise ValueError('The comparison needs at least four sizes')
    with open(filename, 'w', newline='', encoding='utf-8') as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
