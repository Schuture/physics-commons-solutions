"""Finite C10 online rejection, exhaustive output law, and a short S4 path."""
from functools import lru_cache
from math import ceil, log, comb
import numpy as np

from common import group, indices, sector, pair, choose, numbers, reference_counts
from spin import marker_coefficients
from native import moment_series
from chain import Local, conditional, step, draw_total


@lru_cache(1024)
def coefficients(m, k, h, N, degree):
    """Coefficients of g, F2, F3 after division by the common G_N."""
    v = np.zeros((3, N+1))
    if h == 0:
        v[0, 0] = 1
    else:
        G = sector(m, k, h, N)[1]
        for j in range((h+1)//2, N+1):
            v[:, j] = np.asarray(marker_coefficients(2*j, h, degree), float)/G[j]
    return v


def score_row(D, k, mask, N, degree):
    i = indices(mask)
    if not len(i):
        return coefficients(len(D), k, 0, N, degree)[0].copy()
    v = moment_series(D[np.ix_(i, i)][None], N, degree)[0]
    return np.sum(v*coefficients(len(D), k, len(i), N, degree), axis=0)


def all_scores(R, N, degrees=(0, 2, 3), batch=2048):
    """For diagnostics only. All scores are independent of the squeezing."""
    m, k = R.shape
    D = pair(R)
    scores = {d: np.zeros((1 << m, N+1)) for d in degrees}
    for s in scores.values():
        s[0, 0] = 1.
    for h, (masks, rows) in enumerate(group(m)):
        if h == 0:
            continue
        for first in range(0, len(rows), batch):
            select = slice(first, first+batch)
            i = rows[select]
            g = moment_series(D[i[:, :, None], i[:, None, :]], N, max(degrees))
            for d in degrees:
                scores[d][masks[select]] = np.einsum("bin,in->bn", g, coefficients(m, k, h, N, d))
    return scores


def caps(m):
    """Design choice. Timeout surrogate exp(-tries/(2M)) <= 1e-6."""
    return m, ceil(2*m*log(1.e6))


def law(scores, m, k, nu, M=None, tries=None):
    """Exact finite-attempt law for the implemented weights, vacuum timeout."""
    if M is None:
        M = caps(m)[0]
    if tries is None:
        tries = caps(m)[1]
    N = scores.shape[1]-1
    b = reference_counts(m, k, nu, N)[np.bitwise_count(np.arange(1 << m))]
    p = np.clip(scores, 0, M)*b
    Z = float(p.sum())
    assert 0 < Z <= M*(1+1.e-12)
    q = Z/M
    timeout = float(max(0., 1-q)**tries)
    diag = dict(Z=Z, timeout=timeout, trials=(1-timeout)/q,
                negative=float((np.maximum(-scores, 0)*b).sum()),
                clipped=float((np.maximum(scores-M, 0)*b).sum()))
    p *= (1-timeout)/Z
    p[0, 0] += timeout
    return p, diag


class Reject:
    """C1 proposal / C10 accept-reject, no enumeration of masks."""
    def __init__(self, R, nu, N, degree=0, M=None, tries=None):
        self.m, self.k = m, k = R.shape
        self.nu, self.degree, self.N = nu, degree, N
        self.D = pair(R)
        self.M = caps(m)[0] if M is None else M
        self.tries = caps(m)[1] if tries is None else tries
        self.b = np.array(numbers(k, nu, N), float)
        hs = np.array([comb(m, h) for h in range(m+1)], float)
        self.h = np.array([sector(m, k, h, N)[0] for h in range(m+1)]).T*hs
        self.cumul = np.cumsum(self.b)
        self.trials = 0
        self.timeouts = 0

    def draw(self, rng):
        m, k, d = self.m, self.k, self.degree
        for _ in range(self.tries):
            self.trials += 1
            j = int(self.cumul.searchsorted(rng.random(), side="right"))
            if j > self.N:  # rejected tail atom
                continue
            if j == 0:
                mask, f = 0, 1.
            else:
                h = choose(self.h[j], rng)
                mask = sum(1 << int(i) for i in rng.choice(m, h, replace=False))
                f = score_row(self.D, k, mask, j, d)[j]
            if self.M*rng.random() < max(0., min(self.M, f)):
                return 2*j, mask
        self.timeouts += 1
        return 0, 0


def means(m, k, nu, stages):
    return np.linspace(nu+3*(m/k)**2, nu, stages+1)


def path_law(scores, m, k, nu, stages=None, steps=None):
    """S4 analogue. Exact propagation from finite capped rejection."""
    stages = m*m if stages is None else stages
    steps = m*m if steps is None else steps
    N = scores.shape[1]-1
    v = means(m, k, nu, stages)
    a, info = law(scores, m, k, v[0])
    p = a.sum(axis=1)
    sizes = np.bitwise_count(np.arange(1 << m))
    for u in v[1:]:
        w = reference_counts(m, k, u, N)[sizes]*np.maximum(scores, 0)
        p = Local(w.sum(axis=1)).power(p, steps)
    return conditional(p, w), info


def path_draw(R, nu, N, degree, rng, stages=None, steps=None):
    m, k = R.shape
    stages = m*m if stages is None else stages
    steps = m*m if steps is None else steps
    v = means(m, k, nu, stages)
    init = Reject(R, v[0], N, degree)
    _, mask = init.draw(rng)
    @lru_cache(None)
    def positive(s):
        return np.maximum(score_row(init.D, k, s, N, degree), 0)
    for u in v[1:]:
        b = reference_counts(m, k, u, N)
        def w(s):
            return float(positive(s) @ b[s.bit_count()])
        for _ in range(steps):
            mask = step(m, mask, w, rng)
    return draw_total(mask, positive(mask)*b[mask.bit_count()], rng), mask

