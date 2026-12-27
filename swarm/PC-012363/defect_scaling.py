#!/usr/bin/env python3
"""Finite-cell scaling of classical point defects at small gate separation.

Distances are in units of the bulk triangular spacing a, energies in
e^2/(4*pi*epsilon*a). The screened pair energy is evaluated directly,
without subtracting two large background energies. See solution.md 4.2.
"""
import argparse
import json
import math
from pathlib import Path
from functools import lru_cache

import numpy as np
from scipy import optimize, special, sparse
from scipy.sparse.linalg import LinearOperator, cg

BASIS = np.array([[1., 0.], [.5, math.sqrt(.75)]])
TRI = BASIS.sum(axis=0) / 3
BRIDGE = .5 * BASIS[0] + [.001, .002]


def potential(r, t, extra, curvature=False):
    """V and dV/dr. Stop Bessel terms at argument pi/(2t) + extra."""
    k = math.pi / (2 * t)
    z = k * r
    v = special.k0(z)
    f = -k * special.k1(z)
    if curvature:
        lap = (k*k) * v
    for m in range(3, int((k + extra) / z.min()) + 1, 2):
        keep = (m * z <= k + extra)
        zm = m * z[keep]
        vm = special.k0(zm)
        v[keep] += vm
        if curvature:
            lap[keep] += (m*k)**2 * vm
        f[keep] -= m * k * special.k1(zm)
    if curvature:
        # K0 satisfies the radial modified Bessel equation.
        return (2 / t) * f, (2 / t) * (lap - f/r)
    return (2 / t) * v, (2 / t) * f


def shells(radius, centre=None):
    """Offsets to a triangular lattice. Use one of each +/- pair for bulk."""
    h = math.ceil(radius / math.sqrt(.75)) + 2
    ij = np.indices((2*h + 1, 2*h + 1)).reshape(2, -1).T - h
    if centre is None:
        i, j = ij.T
        ij = ij[(i > 0) | ((i == 0) & (j > 0))]
        centre = np.zeros(2)
    dr = ij @ BASIS - centre
    r = np.linalg.norm(dr, axis=1)
    keep = r <= radius
    return ij[keep], dr[keep], r[keep]


@lru_cache(None)
def bulk(t, b=1., extra=46.):
    """Pair energy per site and density derivative of energy per area."""
    k = math.pi / (2 * t)
    _, _, shell = shells((1 + extra/k) / b)
    r = shell * b
    v, f = potential(r, t, extra)
    u = float(v.sum())
    return u, u - .5 * float(f @ r)


def bonds(M, charge, b, radius, centre):
    """Each periodic bond once. The vacancy site is a dummy variable.

    Loop over lattice offsets before reducing the endpoints modulo M:
    distinct periodic images are included, even beyond the minimum image.
    The radius is imposed on reference bonds, fixed during relaxation.
    """
    S = M*M
    if radius >= M*b:
        raise ValueError("choose M larger than the reference cutoff in lattice units")
    ij, dr, r = shells(radius / b)
    i, j = np.indices((M, M)).reshape(2, -1)
    c = np.tile(np.arange(S), len(r))
    p = ((i + ij[:, 0, None]) % M) * M + (j + ij[:, 1, None]) % M
    p = p.ravel()
    dv = np.repeat(b * dr, S, axis=0)
    if charge < 0:
        keep = (c != 0) & (p != 0)
        return c[keep], p[keep], dv[keep]
    offsets, vec, _ = shells(radius / b, centre)
    i, j = offsets.T % M
    return (np.r_[c, np.full(len(i), S)], np.r_[p, i*M+j],
            np.vstack((dv, b * vec)))


class Cell:
    def __init__(self, M, t, charge, matched, extra=30., start_kind="triangle"):
        self.M, self.t, self.charge = M, t, charge
        self.S = S = M*M
        self.matched = matched
        self.b = b = math.sqrt(1 + charge/S) if matched else 1.
        self.extra = extra
        k = math.pi / (2*t)
        self.radius = 1 + extra/k
        self.start_kind = start_kind
        centre = {'triangle': TRI, 'perturbed': BRIDGE, 'bridge': BASIS[0]/2,
                  'split': np.zeros(2)}[start_kind]
        self.centre = centre
        self.c, self.p, dr = bonds(M, charge, b, self.radius, centre)
        self.dx, self.dy = dr.T.copy()
        self.size = S + int(charge > 0)
        # Subtract unstrained bond energies before summing. On a vacancy
        # cell two bonds per offset are removed, with no self images.
        ref = np.hypot(self.dx, self.dy)
        if charge > 0:
            # The extra particle has no reference bonds. In the split
            # parametrization it shares the origin before displacements.
            ref[self.c == S] = 1.
        self.vref = potential(ref, t, extra)[0]
        if charge > 0:
            self.vref[self.c == S] = 0.
        u, mu = bulk(t)
        ub = bulk(t, b)[0]
        self.offset = ((S + charge - 1) * (ub-u) - u if matched
                       else (charge - 1) * u - charge * mu)
        self.unit = float(potential(np.array([1.]), t, 46.)[0][0])

    def energy(self, disp):
        """Physical formation energy and its gradient, divided by V(a)."""
        x, y = disp.T
        c, p = self.c, self.p
        dx = self.dx + (x[p] - x[c])
        dy = self.dy + (y[p] - y[c])
        r = np.sqrt(dx*dx + dy*dy)
        v, f = potential(r, self.t, self.extra)
        E = self.offset + float((v - self.vref).sum())
        grad = np.empty_like(disp)
        for a, delta in enumerate((dx, dy)):
            g = (f / r) * delta
            grad[:, a] = (np.bincount(p, g, self.size)
                          - np.bincount(c, g, self.size))
        return E / self.unit, grad / self.unit

    def hessian(self, disp):
        """Cartesian Hessian of U/V(a), including the radial prestress term."""
        x, y = disp.T
        c, p = self.c, self.p
        dx = self.dx + (x[p] - x[c])
        dy = self.dy + (y[p] - y[c])
        r = np.sqrt(dx*dx + dy*dy)
        vp, vpp = potential(r, self.t, self.extra, curvature=True)
        f = vp/r
        w = (vpp - f)/(r*r)
        def laplacian(k):
            k = k/self.unit
            g = sparse.csr_matrix((-k, (p,c)), shape=(self.size, self.size))
            g = g + g.T
            return g - sparse.diags(np.asarray(g.sum(axis=1)).ravel())
        xx = laplacian(f+w*dx*dx)
        yy = laplacian(f+w*dy*dy)
        xy = laplacian(w*dx*dy)
        def product(v):
            x, y = v.reshape(self.size, 2).T
            return np.column_stack((xx@x + xy@y, xy@x + yy@y)).ravel()
        return LinearOperator((disp.size, disp.size), matvec=product, dtype=float)

    def relax(self, start=None):
        """All physical displacements free. Fourier conditioning is invertible."""
        M, S = self.M, self.S
        i, j = np.indices((M, M)) * (2*np.pi/M)
        lam = 6 - 2*(np.cos(i) + np.cos(j) + np.cos(i-j))
        lam[0, 0] = 6.
        filt = np.sqrt(6 / lam)
        def mix(w):
            # Treat the two particles of a split start equivalently.
            # This orthogonal change of basis imposes no symmetry constraint.
            if self.start_kind == 'split':
                w[[0,S]] = np.array([w[0]+w[S], w[0]-w[S]]) / math.sqrt(2.)
        def transform(z, multiplier=filt):
            # Self-adjoint inverse square root of the triangular Laplacian,
            # retaining translations and leaving the interstitial unchanged.
            w = z.reshape(self.size, 2).copy()
            mix(w)
            lattice = w[:S].reshape(M, M, 2)
            modes = np.fft.fft2(lattice, axes=(0, 1))
            lattice[:] = np.fft.ifft2(modes * multiplier[:, :, None], axes=(0, 1)).real
            mix(w)
            return w
        if start is None:
            start = np.zeros((self.size, 2))
            if self.start_kind == 'split':
                start[0,0], start[S,0] = -.4*self.b, .4*self.b
        def objective(z):
            e, g = self.energy(start + transform(z))
            return e, transform(g).ravel()
        res = optimize.minimize(objective, np.zeros(start.size), jac=True,
                                method='L-BFGS-B',
                                options=dict(ftol=1e-12, gtol=1e-6,
                                             maxiter=1000, maxls=50))
        pos = start + transform(res.x)
        e, g = self.energy(pos)
        # Finish by solving for the forces, which remain resolvable even
        # when differences in total energy are at roundoff.
        initial = e
        pre = LinearOperator((pos.size, pos.size),
                             matvec=lambda v: transform(v, filt**2).ravel(),
                             dtype=float)
        nit = 0
        while np.max(np.abs(g)) > 2e-9 and nit < 3:
            step, flag = cg(self.hessian(pos), -g.ravel(), M=pre,
                            atol=2e-11, rtol=1e-7, maxiter=500)
            if flag != 0 or np.max(np.abs(step)) > 1e-3:
                raise RuntimeError(f"unresolved Newton correction ({flag})")
            pos += step.reshape(pos.shape)
            e, g = self.energy(pos)
            nit += 1
        grad_inf = float(np.abs(g).max())
        if grad_inf > 2e-9 or not res.success:
            raise RuntimeError(f"{res.message}, residual {grad_inf}")
        return pos, dict(E=e * self.unit, iterations=res.nit, calls=res.nfev,
                         newton_steps=nit, correction=(e-initial)*self.unit,
                         grad_over_Va=grad_inf, ok=bool(res.success),
                         max_displacement=float(np.linalg.norm(pos, axis=1).max()))


def pair(M, t, matched, extra=30., start_kind="triangle"):
    """Relax a vacancy and an interstitial separately in their own cells."""
    v = Cell(M, t, -1, matched, extra).relax()[1]
    i = Cell(M, t, +1, matched, extra, start_kind).relax()[1]
    return dict(t=t, vacancy=v, interstitial=i,
                delta=v['E']-i['E'], ratio=v['E']/i['E'])


def interpolate(left, right):
    """Linear zero of E_vac - E_int, using a sign-changing bracket."""
    a, b = left['t'], right['t']
    fa, fb = left['delta'], right['delta']
    if not (a < b and fa < 0 < fb):
        raise ValueError((a, fa, b, fb))
    return a - (b-a) * fa / (fb-fa)


def crossing(M, matched):
    """Bracket first on a 0.005 mesh, then at +/-0.00025 about its zero."""
    evaluations = {}
    def evaluate(t):
        t = round(t, 12)
        if t not in evaluations:
            evaluations[t] = pair(M, t, matched)
        return evaluations[t]
    a = b = evaluate(.225)
    for _ in range(8):
        if b['delta'] < 0:
            a, b = b, evaluate(b['t'] + .005)
        elif a['delta'] > 0:
            a, b = evaluate(a['t'] - .005), a
        else:
            break
    coarse = interpolate(a, b)
    left = evaluate(coarse - .00025)
    right = evaluate(coarse + .00025)
    fine = interpolate(left, right)
    print(f"{'matched' if matched else 'fixed':7s} M={M:2d} "
          f"coarse {coarse:.8f}  fine {fine:.8f}", flush=True)
    return dict(M=M, coarse_interval=[a['t'], b['t']], coarse=coarse,
                fine_interval=[left['t'], right['t']], fine=fine,
                samples=[evaluations[t] for t in sorted(evaluations)])


def fit(rows, sizes, key="fine", order=1):
    """Unweighted least squares. Coefficients in increasing powers of 1/M^2."""
    by_M = {r['M']: r[key] for r in rows}
    y = np.array([by_M[m] for m in sizes])
    x = 1 / np.square(np.array(sizes, float))
    X = np.vander(x, order+1, increasing=True)
    coeff = np.linalg.lstsq(X, y, rcond=None)[0]
    return dict(M=sizes, intercept=float(coeff[0]), coefficients=coeff.tolist(),
                max_abs_residual=float(np.max(np.abs(X@coeff-y))))


def fits(rows):
    sizes = [16, 24, 32, 48]
    return dict(linear=fit(rows, sizes), drop16=fit(rows, sizes[1:]),
                quadratic=fit(rows, sizes, order=2),
                coarse=fit(rows, sizes, key='coarse'))


def summarize(rows):
    """Use the largest size as a prediction check, outside the main fit."""
    out = {}
    for key in ('fixed', 'matched'):
        seq = sorted(rows[key], key=lambda r: r['M'])
        regression = fits(seq)
        a, c = regression['linear']['coefficients']
        check = next(row['fine'] for row in seq if row['M'] == 64)
        pred = a + c / 64**2
        out[key] = dict(crossings=seq, fits=regression,
                        prediction_M64=pred, error_M64=check-pred)
    return out


def generate_scaling():
    raw = {'fixed': [], 'matched': []}
    for M in [8, 10, 16, 24, 32, 48, 64]:
        for key in raw:
            raw[key].append(crossing(M, matched=(key == 'matched')))
    return summarize(raw)


def save(name, results):
    path = Path(__file__).resolve().parent / 'data' / (name + '.json')
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(results, indent=2, allow_nan=False) + '\n')
    print(f"Wrote {path.name}", flush=True)


def longer_range(M, t, matched):
    """Compare two reference radii, relaxing independently with each."""
    base = pair(M, t, matched)
    larger = pair(M, t, matched, extra=41.)
    return dict(M=M, t=t, matched=matched, standard=base, extended=larger,
                change_in_delta=larger['delta']-base['delta'],
                change_in_ratio=larger['ratio']-base['ratio'])


def compare_starts(M, t, matched):
    """Off-axis displacements allow loss of the point symmetry."""
    seed = 410
    v = Cell(M, t, -1, matched)
    kick = np.random.default_rng(seed).uniform(-.005, .005, (v.size,2))
    v0 = v.relax()[1]
    v1 = v.relax(kick)[1]
    i = Cell(M, t, 1, matched)
    i0 = i.relax()[1]
    i1 = Cell(M, t, 1, matched, start_kind='perturbed').relax()[1]
    return dict(M=M, t=t, matched=matched, seed=seed, vacancy=v0,
                perturbed_vacancy=v1, triangle=i0, perturbed_bridge=i1,
                difference_vacancy=v1['E']-v0['E'],
                difference_interstitial=i1['E']-i0['E'])


def derivative_test():
    """Compare force and Hessian action with centered finite differences."""
    M, t = 10, .24
    cell = Cell(M,t,1,True)
    rng = np.random.default_rng(72)
    x = rng.uniform(-.025, .025, (cell.size,2))
    d = rng.standard_normal(x.shape)
    d /= np.linalg.norm(d)
    g = cell.energy(x)[1]
    g_dir = float((g*d).sum())
    hd = cell.hessian(x) @ d.ravel()
    diffs = []
    for eps in [1e-4, 1e-5, 1e-6]:
        ep, gp = cell.energy(x+eps*d)
        em, gm = cell.energy(x-eps*d)
        fd = (ep-em)/(2*eps)
        hfd = ((gp-gm)/(2*eps)).ravel()
        diffs.append(dict(step=eps, derivative=fd,
                          gradient_relative_error=abs(fd/g_dir - 1),
                          hessian_relative_error=float(np.linalg.norm(hfd-hd)/
                                                       np.linalg.norm(hd))))
    return dict(M=M,t=t,gradient_dot_direction=g_dir,differences=diffs)


def dense_check(M=10, t=.24):
    """Cross-check bond counting and bulk reference with a dense image sum.

    This implementation uses direct positions, 3 by 3 cells and a 5-point
    density derivative. For this M,t the discarded cells are beyond the
    significant range. The energy is not differenced bond by bond.
    """
    import itertools
    S = M*M
    sites = np.indices((M,M)).reshape(2,-1).T @ BASIS

    def direct_u(x, b):
        diff = x[:,None,:] - x[None,:,:]
        total = 0.
        for shift in itertools.product(range(-1,2), repeat=2):
            r = np.linalg.norm(diff + (M*b)*(shift @ BASIS), axis=2)
            z = (np.pi/(2*t))*r[r > 1e-10]
            for m in range(1,18,2):
                total += float(special.k0(m*z).sum())/t
        return total   # the factor 2 in V cancels the bond double count

    def density_f(x):
        b = 1/math.sqrt(x)
        return x*direct_u(sites*b,b)/S

    u = density_f(1.)
    h = .001
    mu = (density_f(1-2*h) - 8*density_f(1-h) +
          8*density_f(1+h) - density_f(1+2*h))/(12*h)
    records = []
    for matched in (False, True):
        for q in (-1,1):
            cell = Cell(M,t,q,matched)
            disp, run = cell.relax()
            x = ((sites[1:]*cell.b + disp[1:]) if q == -1 else
                 (np.vstack((sites,TRI))*cell.b + disp))
            direct = direct_u(x,cell.b) - ((S+q)*u if matched else S*u+q*mu)
            records.append(dict(charge=q, matched=matched, dense=direct,
                                bond=run['E'], difference=run['E']-direct))
    return dict(M=M,t=t,bulk_direct=u,mu_finite_difference=mu,
                bulk_shells=bulk(t)[0],mu_shells=bulk(t)[1],cases=records)


def ratio_row(M, t, extra=30.):
    """Compare three interstitial seeds at the bulk density."""
    vacancy = Cell(M, t, -1, True, extra).relax()[1]
    candidates = {}
    for label in ("triangle", "bridge", "split"):
        cell = Cell(M, t, 1, True, extra, label)
        disp, result = cell.relax()
        dx, dy = (disp[cell.p] - disp[cell.c]).T
        result['min_distance'] = float(np.min(np.hypot(cell.dx+dx, cell.dy+dy)))
        if M == 16:
            # Translations supply zero modes. A significantly negative
            # eigenvalue detects a saddle despite a small residual force.
            from scipy.sparse.linalg import eigsh
            v0 = np.random.default_rng(5).normal(size=disp.size)
            eig = eigsh(cell.hessian(disp), k=4, which='SA', tol=1e-7,
                        v0=v0, return_eigenvectors=False)
            result['low_eigenvalues_over_Va'] = np.sort(eig).tolist()
        candidates[label] = result
    best = min(candidates, key=lambda label: candidates[label]['E'])
    ratio = vacancy['E'] / candidates[best]['E']
    print(f"t={t:g} M={M}  ratio={ratio:.8f}  start={best}", flush=True)
    return dict(M=M, t=t, vacancy=vacancy, interstitial_starts=candidates,
                lowest_start=best, ratio=ratio,
                frozen_pocket_estimate=math.exp(-.3*math.pi/(2*t)))


def generate_ratios():
    return [ratio_row(M, t) for M in (16, 24, 32, 48)
            for t in (.15, .10, .07, .05)]


def generate_checks():
    return {
        'derivatives': derivative_test(),
        'dense': dense_check(),
        'cutoff': [longer_range(16, t, matched) for t in (.225, .230)
                   for matched in (False, True)],
        'starts': [compare_starts(16, .227, matched)
                   for matched in (False, True)],
        'small_t_extended': ratio_row(16, .05, extra=41.),
        'fixed_10_t015': pair(10, .15, False)
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=['all', 'scaling', 'ratios', 'checks'],
                        default='all', help="regenerate only the indicated data file")
    args = parser.parse_args()
    for part, generate in [('scaling', generate_scaling),
                           ('ratios', generate_ratios),
                           ('checks', generate_checks)]:
        if args.part in ('all', part):
            save('defect_' + part, generate())


if __name__ == '__main__':
    main()
