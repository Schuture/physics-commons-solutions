"""Finite data-only joint weight table with W9 cutoffs, clipping and floor."""
from math import ceil, log
import numpy as np
from common import pair, indices, reference_counts, choose
from chain import Local, conditional, step, draw_total
from field import parameters, fit
from rect import frames, harmonics


def logdegree(m):
    """Even logarithmic cutoff in the demonstrated range, saturates at 4."""
    return min(4, 2*ceil(log(m, 4)))


def floor(m):
    return 2.**(-m*m)


def clip(raw):
    """N's joint clip, applied separately to each last-axis vector."""
    w = np.clip(raw, 0., 1.)
    return w/np.maximum(w.sum(axis=-1, keepdims=True), 1.)


def c1_start(m, k, nu, N):
    probs = reference_counts(m, k, nu, N).sum(axis=1)
    p = probs[np.bitwise_count(np.arange(1 << m))]
    p[0] += 1.-p.sum()
    return p


def warm_law(weights, m, k, nu, steps=None):
    """Local-chain experiment. Exact output law given the computed weights."""
    N = weights.shape[1]-1
    steps = m*m if steps is None else steps
    w = np.maximum(weights.sum(axis=1), floor(m))
    start = c1_start(m, k, nu, N)
    p = Local(w).power(start, steps)
    q = conditional(p, weights)
    return q, w/w.sum()


class Weights:
    """Reusable table for one circuit. Evaluation of a row is deterministic."""
    def __init__(self, R, alpha, nu, N=8, degree=None, extended=False,
                 direction="fit", depth=3, backend="subset", fit_rule="trials"):
        self.m, self.k = R.shape
        self.R = R
        self.D = pair(R)
        self.nu, self.N, self.extended = nu, N, extended
        self.degree = logdegree(self.m) if degree is None else degree
        if backend == "corrected" and degree is None:
            self.degree = 2*ceil(log(self.m, 4))
        self.param = parameters(alpha, nu, depth)
        self.direction = direction
        if fit_rule not in ("trials", "mesh", "aligned"):
            raise ValueError("select trials, mesh or aligned for fit_rule")
        self.fit_rule = fit_rule
        self.scale = (1+nu)**(-self.k/2)*(nu/(1+nu))**np.arange(N+1)
        if not 0 < self.m <= 32 or N < 1:
            raise ValueError("demonstration requires 1 <= m <= 32 and at least one pair")
        if backend not in ("subset", "sites", "gates", "corrected"):
            raise ValueError("select subset, sites, corrected or gates")
        if backend == "gates" and N > 2:
            raise ValueError("the Fock implementation of W2 is limited to two pairs")
        if self.degree < 0 or self.degree%2 or (self.degree > 4 and backend in ("subset", "gates")):
            raise ValueError("use an even degree, at most four for subset or gates")
        self.backend = backend
        self.cache = {}

    def raw(self, mask, last_only=False):
        """One joint vector per cutoff, before nonnegativity or floor."""
        fill = np.zeros((1+self.degree//2, self.N+1))
        diag = {}
        if mask == 0:
            fill[:, 0] = self.scale[0]
            return fill, diag
        ix = indices(mask)
        if len(ix) > 2*self.N:
            return fill, diag
        if len(ix) == 1:
            j = ix[0]
            q = abs(self.D[j, j])**2
            g = 1.
            for l in range(1, self.N+1):
                g *= q*(1-.5/l)
                fill[:, l] = self.scale[l]*g
            return fill, diag
        if self.k <= 2:
            # All active inputs already belong to the matched space.
            a, b = None, None
        elif self.direction == "fit":
            a, b, diag = fit(self.R, self.D, ix, self.param, mesh=self.fit_rule != "trials")
            if self.fit_rule == "aligned" and (
                    not diag["fitted"] or diag["mismatch"] > 1/self.m):
                return fill, diag
        elif self.direction == "fixed":
            # Use the same support and number of matched axes as a fit.
            # The uniform direction on the clicks is independent of U.
            a = self.R[ix].conj().sum(axis=0) / np.sqrt(len(ix))
            b = -(self.R @ a)
            b[ix] += 1 / np.sqrt(len(ix))
        else:
            raise ValueError("direction must be fit or fixed")
        if self.backend in ("corrected", "sites"):
            details = frames(self.R, ix, a, b, with_axes=True)
            parts = details[0]
            if self.backend == "sites":
                from site_product import harmonics_sites
                sums = harmonics_sites(ix, details, self.N, self.degree)
            else:
                from corrected import harmonics_corrected
                sums = harmonics_corrected(ix, details, self.N, self.degree)
        else:
            parts = frames(self.R, ix, a, b)
            if self.backend == "gates":
                from gates import gated, regular
                if regular(a, b, parts, diag):
                    diag.update(gated=True, B=parts[2].shape[1])
                    for j in range((len(ix)+1)//2, self.N+1):
                        for i in ([len(fill)-1] if last_only else range(len(fill))):
                            y = gated(ix, self.R, a, b, self.param, parts, 2*j, degree=2*i)
                            fill[i, j] = self.scale[j]*y[-1]
                    return fill, diag
            sums = harmonics(ix, parts, self.N, self.degree, self.extended)
        diag["B"] = parts[2].shape[1]
        return sums*self.scale, diag

    def row(self, mask):
        if mask not in self.cache:
            self.cache[mask] = clip(self.raw(mask, last_only=True)[0][-1])
        return self.cache[mask]

    def weight(self, mask):
        return max(floor(self.m), float(self.row(mask).sum()))

    def table(self):
        return np.stack([self.row(i) for i in range(1 << self.m)])

    def all_degrees(self):
        w = np.zeros((self.degree//2+1, 1 << self.m, self.N+1))
        info = []
        for mask in range(1 << self.m):
            w[:, mask], diag = self.raw(mask)
            info.append(diag)
        return w, info

    def warm_draw(self, rng, steps=None):
        """Sample the same C1 start without enumerating the masks."""
        from math import comb
        m, N = self.m, self.N
        ref = reference_counts(m, self.k, self.nu, N).sum(axis=1)
        w = [ref[h]*comb(m, h) for h in range(m+1)]
        w[0] += 1.-sum(w)
        h = choose(w, rng)
        s = sum(1 << int(i) for i in rng.choice(m, h, replace=False))
        for _ in range(m*m if steps is None else steps):
            s = step(m, s, self.weight, rng)
        return draw_total(s, self.row(s), rng), s

