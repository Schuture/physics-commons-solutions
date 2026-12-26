#!/usr/bin/env python3
"""Small sensitivity checks for q=.50 and the regional first moments.

1. Refit with count-aware, linearized variances and with production blocks alone.
2. Test constant vs a+b/L descriptions of the log scaled first moments.
3. Compare the fixed-weight errors with a paired within-shard block bootstrap.
4. Propagate the overlap when adding L>64 to the first four sizes.
5. Separate the normalization change at common weights from reweighting.
"""
from pathlib import Path
import math

import numpy as np
from scipy.stats import chi2

from analyze import load_file
from paired_fits import fit_with_row

DATA = Path(__file__).resolve().parent / 'data'
NAMES = ('Z', 'Y', 'C1', 'E1', 'R1')
DRAWS, SEED = 10000, 2498


def load_shards():
    """One row per block, with count and raw totals for C_.5, E_.5, C_1, E_1."""
    groups = {}
    for f in sorted(DATA.glob('*/sq_L*.dat')):
        d = load_file(f)
        q = list(d['q_grid'])
        cq, eq = (d['rq'][r][:, [q.index(.5), q.index(1.)]] for r in ('corn_w4', 'edge_h1'))
        block = np.column_stack([d['blk_cnt'], cq[:, 0], eq[:, 0], cq[:, 1], eq[:, 1]])
        groups.setdefault(d['meta']['L'], []).append((f.parent.name, block))
    return {L: groups[L] for L in sorted(groups)}


def contrasts(u):
    """Applies to both log values and their linearized variations."""
    z = u[..., 0] - 2*u[..., 1]
    z1 = u[..., 2] - 2*u[..., 3]
    return np.stack([z, z - .5*z1, u[..., 2], u[..., 3], z1], axis=-1)


def values(L, totals):
    means = totals[..., 1:] / totals[..., :1]
    return contrasts(np.log(means * np.array([L, L, L*L, L*L])))


def estimates(L, blocks):
    total = blocks.sum(axis=0)
    full = values(L, total)
    v = values(L, total - blocks)
    u = v - v.mean(axis=0)
    jk = (len(blocks)-1)/len(blocks) * (u.T @ u)
    # With iid accepted draws, E sum_b(t_b - n_b*m)(...)^T equals
    # (N - sum n_b^2/N) times the single-realization covariance.
    counts, N = blocks[:, 0], total[0]
    m = total[1:] / N
    derivatives = contrasts(blocks[:, 1:] / m - counts[:, None])
    linearized = (derivatives.T @ derivatives) / (N*N - counts@counts)
    return full, jk, linearized


def fit_pair(L, obs, cov, model):
    """Slopes and fixed-weight errors for Z, Y and their paired gap."""
    residual_rows, slopes, sds = [], [], []
    for i in (0, 1):
        f, row = fit_with_row(L, obs[:, i], np.sqrt(cov[:, i, i]), *model)
        slopes.append(f['slope'])
        sds.append(f['se'])
        residual_rows.append(row)
    cross = (residual_rows[0]*residual_rows[1]) @ cov[:, 0, 1]
    return (slopes + [slopes[1]-slopes[0]],
            sds + [math.sqrt(sds[0]**2+sds[1]**2-2*cross)], np.array(residual_rows))


def fixed_limit(L, v, se, correction):
    """No log L term, corresponding to zero limiting exponent."""
    X = np.ones((len(L), 1))
    if correction:
        X = np.column_stack([X, 1/L])
    beta = np.linalg.lstsq(X/se[:, None], v/se, rcond=None)[0]
    loss = np.sum(((v - X@beta)/se)**2)
    dof = len(L) - len(beta)
    return f'{loss:.3f}/{dof} (p={chi2.sf(loss, dof):.5f})'


def bootstrap_size(L, shards, rng):
    """Paired block counts per draw preserve the number of blocks in each shard."""
    all_blocks = np.concatenate(shards)
    B = len(all_blocks)
    full, variances = [], []
    for start in range(0, DRAWS, 250):
        batch = min(250, DRAWS-start)
        copies = np.column_stack([rng.multinomial(len(a), np.ones(len(a))/len(a), size=batch)
                                  for a in shards])
        totals = copies @ all_blocks
        full.append(values(L, totals)[:, :2])
        deletions = values(L, totals[:, None, :] - all_blocks[None, :, :])[:, :, :2]
        mean = np.sum(copies[:, :, None] * deletions, axis=1) / B
        v = np.sum(copies[:, :, None] * (deletions - mean[:, None, :])**2, axis=1)
        variances.append(v * ((B-1)/B))
    return np.concatenate(full), np.concatenate(variances)


def bootstrap_errors(L, simulated, var, rows, corrected):
    # simulated and var are (draw, size, estimator).
    y = simulated[:, :len(L), :]
    w = 1/var[:, :len(L), :]
    fixed = np.sum(y * rows.T[None, :, :], axis=1)
    def center(x):
        return x - np.sum(x*w, axis=1, keepdims=True) / w.sum(axis=1, keepdims=True)
    x = center(-np.log(L)[None, :, None])
    if corrected:
        u = center(1/L[None, :, None])
        x -= u * (np.sum(w*x*u, axis=1, keepdims=True)/np.sum(w*u*u, axis=1, keepdims=True))
    refit = np.sum(w*x*y, axis=1)/np.sum(w*x*x, axis=1)
    for name, v in [('fixed', fixed), ('reweighted', refit)]:
        sd = np.std(np.column_stack([v, v[:, 1]-v[:, 0]]), axis=0, ddof=1)
        print(f'    bootstrap {name:10} SD' + ''.join(f' {a:17.5f}' for a in sd))


def window_changes(L, obs, cov, simulations):
    """Full slope minus the slope from the L<=64 subset of the same samples."""
    small = L <= 64
    print("\nAdding sizes above 64. Each change is the full fit minus the fit through 64.")
    print("The row-difference errors and bootstrap SDs below hold weights fixed.")
    print("model                             Z                 Y               Y-Z")
    for label, model in [('linear', ('lin',)), ('1/L', ('irr', 1.))]:
        full, _, rows = fit_pair(L, obs, cov, model)
        part, _, subrows = fit_pair(L[small], obs[small], cov[small], model)
        # In the overlap we must subtract the fit rows before squaring.
        rows[:, small] -= subrows
        d = np.array(full) - np.array(part)
        variances = (rows**2 * np.diagonal(cov[:, :2, :2], axis1=1, axis2=2).T).sum(axis=1)
        cross = (rows[0]*rows[1]) @ cov[:, 0, 1]
        se = np.sqrt(np.append(variances, variances.sum()-2*cross))
        draws = np.sum(simulations * rows.T[None, :, :], axis=1)
        bs = np.std(np.column_stack([draws, draws[:, 1]-draws[:, 0]]), axis=0, ddof=1)
        print(f'{label:26}' + ' '.join(f'{b:+.5f} ± {s:.5f}' for b, s in zip(d, se)))
        print(f'    bootstrap SD           ' + ''.join(f' {a:17.5f}' for a in bs))


def normalization_changes(L, obs, cov):
    """Split the Y-Z slope gap in either order, retaining the cross-covariance.

    hY y - hZ z = hZ (y-z) + (hY-hZ) y = hY (y-z) + (hY-hZ) z.
    Here y-z = -.5 R1. The order changes the individual terms, not their sum.
    """
    print("\nDifference of separately weighted fits at q=.50, in either order.")
    print("Normalize at common weights (Z or Y). Reweight the other observable from Z to Y weights.")
    print("The last column includes the covariance of the two changes.")
    print("Lmax model  weights     normalization       reweighting       paired sum (Y-Z)")
    for end in (64, 256):
        mask = L <= end
        v, s = obs[mask], cov[mask]
        for label, model in [('linear', ('lin',)), ('1/L', ('irr', 1.))]:
            slopes, errors, rows = fit_pair(L[mask], v, s, model)
            change = rows[1] - rows[0]
            for i, h in enumerate(rows):
                a = -.5 * (h @ v[:, 4])
                b = change @ v[:, 1-i]
                va = .25 * ((h*h) @ s[:, 4, 4])
                vb = (change*change) @ s[:, 1-i, 1-i]
                ab = -.5 * ((h*change) @ s[:, 4, 1-i])
                gap, se = a+b, math.sqrt(va+vb+2*ab)
                if not np.allclose([gap, se], [slopes[2], errors[2]], rtol=1e-10, atol=1e-12):
                    raise ArithmeticError('Common-weight decomposition failed')
                print(f'{end:4} {label:6} {NAMES[i]:>4}      '
                      f'{a:+.5f} ± {math.sqrt(va):.5f}  {b:+.5f} ± {math.sqrt(vb):.5f}  '
                      f'{gap:+.5f} ± {se:.5f}')


def main():
    ds = load_shards()
    L = np.array(list(ds), float)
    rng = np.random.default_rng(SEED)
    records, production, sims, variances = [], [], [], []
    for l, groups in ds.items():
        blocks = [b for _, b in groups]
        records.append(estimates(l, np.concatenate(blocks)))
        production.append(estimates(l, np.concatenate([b for name, b in groups if name == 'prod'])))
        simulated, var = bootstrap_size(l, blocks, rng)
        sims.append(simulated)
        variances.append(var)
    obs, jk, count = (np.array(s) for s in zip(*records))
    pr, jk_pr, _ = (np.array(s) for s in zip(*production))
    simulations, variances = np.stack(sims, axis=1), np.stack(variances, axis=1)
    print('q=.50 paired sensitivity checks, corn_w4 and edge_h1.')
    print(f'Within-shard block bootstrap, {DRAWS} draws, seed {SEED} (NumPy default_rng).')
    print('SEs hold fitted weights fixed. Bootstrap SDs also shown after re-estimating weights.')
    for high in [64, 256]:
        mask = L <= high
        print(f'\n24 through {high}, first moments under a finite nonzero limiting scaled mean')
        print('log observable       constant chi2/dof (p)    a + b/L chi2/dof (p)')
        for i in (2, 3, 4):
            se = np.sqrt(jk[mask, i, i])
            s = [fixed_limit(L[mask], obs[mask, i], se, corrected) for corrected in [False, True]]
            print(f'{NAMES[i]:15} {s[0]:>25}  {s[1]:>24}')
        for key, model in [('linear', ('lin',)), ('1/L', ('irr', 1.))]:
            print(f'{key:25}               Z                 Y               Y-Z')
            for label, v, cov in [('archive jackknife', obs, jk),
                                  ('count-aware delta method', obs, count),
                                  ('production jackknife', pr, jk_pr)]:
                slopes, errors, rows = fit_pair(L[mask], v[mask], cov[mask], model)
                print(f'{label:26}' + ' '.join(f'{b:+.5f} ± {s:.5f}' for b, s in zip(slopes, errors)))
                if label == 'archive jackknife':
                    bootstrap_errors(L[mask], simulations, variances, rows, key == '1/L')

    window_changes(L, obs, jk, simulations)
    normalization_changes(L, obs, jk)


if __name__ == '__main__':
    main()
