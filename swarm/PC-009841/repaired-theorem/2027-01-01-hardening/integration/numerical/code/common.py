"""Shared conventions. Bit i is output row i, numbers in arrays count pairs."""
from functools import lru_cache
from math import comb
import numpy as np

LD = np.longdouble


def haar(m, rng):
    """Mezzadri QR with positive real pivots."""
    q, r = np.linalg.qr(rng.standard_normal((m, m)) + 1j*rng.standard_normal((m, m)))
    return q * (r.diagonal()/np.abs(r.diagonal()))


def pair(R):
    """R is m by k. A transpose, not an adjoint, is intended."""
    D = R @ R.T
    return (D + D.T)*0.5


def indices(mask):
    return np.fromiter((i for i in range(int(mask).bit_length()) if mask >> i & 1), int)


def mobius(table):
    """In-place inversion. Each pass fixes one additional bit of the support."""
    m = (len(table)-1).bit_length()
    assert 1 << m == len(table)
    for i in range(m):
        x = table.reshape(-1, 2, 1 << i, table.shape[1])
        x[:, 1] -= x[:, 0]


@lru_cache(24)
def group(m):
    """Masks by increasing popcount. Also give their occupied row numbers."""
    masks = np.arange(1 << m)
    size = np.bitwise_count(masks)
    bits = np.arange(m)
    ans = []
    for h in range(m+1):
        g = masks[size == h]
        ans.append((g, np.nonzero((g[:, None] >> bits) & 1)[1].reshape(len(g), h)))
    return ans


def numbers(k, nu, N):
    """Negative binomial probabilities through N pairs."""
    nu = LD(nu)
    b = np.ones(N+1, dtype=LD)
    b[0] = (1+nu)**(-(LD(k)/2))
    t = np.arange(1, N+1, dtype=LD)
    b[1:] = (k/2+t-1)*nu/((1+nu)*t)
    return b.cumprod()


def cutoff(k, nu, tol=1.e-11):
    """Geometric upper bound using ratios of successive terms."""
    term = (1+nu)**(-k/2)
    u = nu/(1+nu)
    for N in range(100_000):
        ratio = u*(k/2+N)/(N+1)
        term *= ratio
        if max(u, ratio) < 1 and term/(1-max(u, ratio)) < tol:
            return N
    raise ArithmeticError("increase the cap on pairs")


@lru_cache(256)
def sector(m, k, h, N):
    """C1 per-mask probabilities conditional on n and C7 containment means G."""
    ref = np.zeros(N+1)
    G = np.ones(N+1)
    ref[0] = (h == 0)
    a = 1.
    for l in range(1, N+1):
        n = 2*l
        a *= (k/2+l-1)/l
        D = comb(n+m-1, n)
        G[l] = a*(comb(n+h-1, n)/D)
        if 1 <= h <= n:
            ref[l] = comb(n-1, h-1)/D
    return ref, G


def reference_counts(m, k, nu, N):
    b = np.asarray(numbers(k, nu, N), float)
    return b * np.stack([sector(m, k, h, N)[0] for h in range(m+1)])


def choose(weights, rng):
    """One finite categorical, with fallback at last nonzero for upper ties."""
    cumul = np.cumsum(weights, dtype=float)
    if not (0 < cumul[-1] < np.inf):
        raise ArithmeticError("zero or invalid categorical")
    val = rng.random() * cumul[-1]
    j = cumul.searchsorted(val, side="right")
    if j == len(cumul):
        j = cumul.searchsorted(cumul[-1])
    return int(j)


def tv(P, Q):
    return float(np.sum(np.abs(P-Q), dtype=LD)*LD(.5))


def evaluate(Q, P, marginal):
    """Q has no support above N. The omitted P mass gives a *known* term."""
    joint = tv(P, Q) + .5*float(1-P.sum(dtype=LD))
    return dict(joint=joint, click=tv(marginal, Q.sum(axis=1)))

