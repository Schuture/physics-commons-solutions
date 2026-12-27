#!/usr/bin/env python3
"""Cosine-trap Liouville evolution by quadrature on exact pendulum orbits.

All Fourier amplitudes here are signed and normalized to unit mass. The initial
cloud is even in lambda and uniform in y=x/ell. Integrate the *final* phase u,
evaluate the initial Gaussian by shifting u back, and project at fixed time.
This avoids interpolating a finely sheared two-dimensional mesh. See solution.md.
"""
import argparse
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.special import ellipj, ellipk, ndtr, roots_legendre

HERE = Path(__file__).resolve().parent
PATH = HERE / "data" / "review" / "collisionless.npz"
STRENGTHS = (0.1, 0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 1.0)
TIMES = (0., 1., 2., 5., 10.)
B, SIG = 1., 0.1
L = 2.8
KGRID = np.arange(1 + int(200*L/np.pi))*np.pi/L


@lru_cache(None)
def rule(n):
    return roots_legendre(n)


def gaussian(lam, sigma=SIG):
    z = np.exp(-0.5*((lam-B)/sigma)**2) + np.exp(-0.5*((lam+B)/sigma)**2)
    return z / (2*sigma*np.sqrt(2*np.pi))


def trapped(V, sigma=SIG):
    """Probability of E < V by independent uniform-position quadrature."""
    a = np.sqrt(2*V)
    if sigma == 0:
        return 0. if a <= B else 2*np.arccos(B/a)/np.pi
    r, w = rule(192)
    cutoff = a*np.sin((r+1)*(np.pi/4))   # symmetry gives 0 <= y <= 1/2
    return float(0.5 * w @ (ndtr((cutoff-B)/sigma) - ndtr((-cutoff-B)/sigma)))


def energy_blocks(a, side, scale, sigma):
    """p^2=E+V, side=-1 librations, +1 rotations. Log distance to p=a."""
    extent = a if side < 0 else np.hypot(a, B+10*sigma)-a
    q_edges = list(range(13)) + list(range(14, 31, 2))
    for lo, hi in zip(q_edges[:-1], q_edges[1:]):
        n = int(np.ceil(scale*(hi-lo)*(12 + 390*np.exp(-0.50*lo) + 75*np.exp(-0.20*lo))))
        x, w = rule(n)
        q = 0.5*((hi-lo)*x + hi+lo)
        gap = extent * np.exp(-q)
        p = (a + side*gap)[:, None]
        dp = (0.5*(hi-lo)*w*gap)[:, None]
        b = np.maximum(p, a)
        m = (np.minimum(p, a)/b)**2
        K = ellipk(m)
        yield p, dp, b, m, K


def shifted_pair(p, b, m, K, side, tau, jacobi):
    """Return the two initial rapidities at final phases +/-u, up to sign.

    Use the Jacobi addition formula with v=pi*b*tau/B reduced modulo 2K.
    Writing the denominator as dn(u)^2 + m sn(u)^2 cn(v)^2 avoids
    subtracting nearly equal numbers near the separatrix.
    """
    su, cu, du = jacobi
    v = (np.pi*b*tau/B + K) % (2*K) - K
    sv, cv, dv, _ = ellipj(v, m)
    den = du**2 + m*(su*cv)**2
    if side == -1:
        f, g = cu*cv, su*du*(sv*dv)
    else:
        f, g = du*dv, su*cu*(m*sv*cv)
    return p*(f+g)/den, p*(f-g)/den


def turned_by_one(p, dp, a, m, K, sigma, n):
    """Librating mass whose first turning point is reached by tau=1.

    On the positive initial half-cycle -K <= u < K the first turn is at K.
    The other half contributes identically by inversion.
    """
    z, w = rule(n)
    width = np.minimum(2*K, np.pi*a/B)
    ui = K - 0.5*width*(1-z)
    dens = gaussian(p*ellipj(ui, m)[1], sigma)
    return float(np.sum((p*dp*width/(np.pi*a)) * (dens @ w)[:, None]))


class CosineSum:
    """Sum w cos(k lambda) for k=j*pi/L with a Taylor-corrected FFT.

    Expand the phase around the nearest periodic grid point. At M=16384
    and k<=200, |k*offset|<=0.0342, so the degree-7 Taylor remainder per
    unit mass is below 5e-17. Direct cosine sums provide an independent check.
    """
    def __init__(self, nt, M=16384):
        self.M = M
        self.bins = np.zeros((nt, 8, M))
        self.test = np.array([0, 19, 73, 121, len(KGRID)-1])
        self.direct = np.zeros((nt, len(self.test)))

    def add(self, lam, weights):
        x = lam.ravel()
        step = 2*L/self.M
        ig = np.rint(x/step).astype(int)
        rem = x - ig*step
        idx = ig % self.M
        check = np.cos(x[:, None]*KGRID[self.test])
        for j, w in enumerate(weights):
            z = w.ravel()
            self.direct[j] += z @ check
            for r in range(self.bins.shape[1]):
                if r:
                    z = z * rem / r
                self.bins[j, r] += np.bincount(idx, weights=z, minlength=self.M)

    def result(self):
        terms = np.fft.rfft(self.bins, axis=-1)[..., :len(KGRID)]
        powers = (-1j*KGRID[None, :])**np.arange(terms.shape[1])[:, None]
        out = np.sum(terms*powers, axis=1).real
        err = np.max(np.abs(out[:, self.test] - self.direct))
        if err > 5e-12:
            raise ArithmeticError(f"cosine projection mismatch {err}")
        return out, float(err)


def evolve(V, scale=1., times=TIMES, sigma=SIG):
    """Return signed spectra by orbit class, first-turn mass and FFT check."""
    if times[0] != 0:
        raise ValueError("include initial time")
    a = np.sqrt(2*V)
    components = []
    direct_error = first_turn = 0.
    for side in (-1, 1):
        acc = CosineSum(len(times) + 1)
        for p, dp, b, m, K in energy_blocks(a, side, scale, sigma):
            if side == -1:
                first_turn += turned_by_one(p, dp, a, m, K, sigma, int(160*scale))
            # Periodic midpoint rule over one half-cycle (even cloud and cosine).
            nu = int(16*np.ceil(scale*(2*np.max(K)/np.pi) *
                                (KGRID[-1]*np.max(p) + 120) / 16))
            # Pair +/-u for the even cosine projection.
            u = K*((2*np.arange(nu//2)+1)/nu)
            sn, cn, dn, _ = ellipj(u, m)
            lam = p*(cn if side == -1 else dn)
            weight = (2*p*dp/(np.pi*b)) * (2*K/nu)
            def weights():
                initial = 2*weight*gaussian(lam, sigma)
                yield initial
                for tau in times[1:]:
                    x1, x2 = shifted_pair(p, b, m, K, side, tau, (sn, cn, dn))
                    yield weight*(gaussian(x1, sigma)+gaussian(x2, sigma))
                # Orbit average, kept separately from the finite-time results.
                yield np.broadcast_to(initial.mean(axis=1, keepdims=True), initial.shape)
            acc.add(lam, weights())
        F, err = acc.result()
        components.append(F)
        direct_error = max(direct_error, err)
    return np.array(components), first_turn, direct_error


def run(strengths=STRENGTHS, levels=(1.0, 1.35)):
    out = dict(V=np.array(strengths), tau=np.array(TIMES), k=KGRID,
               sigma=SIG, B=B, levels=np.array(levels), L=L,
               cold=np.array([trapped(v, 0) for v in strengths]),
               fraction=np.array([trapped(v) for v in strengths]))
    all_c, all_t, all_e = [], [], []
    init = np.cos(B*KGRID)*np.exp(-0.5*(SIG*KGRID)**2)
    for i, v in enumerate(strengths):
        cs, ts, es = zip(*(evolve(v, scale=s) for s in levels))
        all_c.append(cs)
        all_t.append(ts)
        all_e.append(es)
        f = cs[-1].sum(axis=0)
        err = np.max(np.abs(f - cs[0].sum(axis=0)))
        err0 = np.max(np.abs(f[0] - init))
        err_frac = np.max(np.abs(cs[-1][0, :, 0]-out["fraction"][i]))
        print(f"V={v:.2f} cold={out['cold'][i]:.6f} trapped={out['fraction'][i]:.6f} "
              f"turned={ts[-1]:.6f} diff={err:.3g} initial={err0:.2g} "
              f"mass={np.max(np.abs(f[:, 0]-1)):.2g} trapped_error={err_frac:.2g}", flush=True)
    out.update(F=np.asarray(all_c)[..., :-1, :], mixed=np.asarray(all_c)[..., -1, :],
               turn=np.asarray(all_t), projection_error=np.asarray(all_e))
    if np.max(np.abs(out["F"].sum(axis=2)[..., 0] - 1)) > 5e-10:
        raise ArithmeticError("mass conservation failed")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, default=PATH)
    args = ap.parse_args()
    data = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **data)
