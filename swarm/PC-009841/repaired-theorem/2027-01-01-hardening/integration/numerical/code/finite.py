"""An exact integer, fixed-bit small-size alternative to occupation fallback.

Input is an m by k dyadic frame (A+iB)/2**bits with Python integer entries,
and a positive rational mean. No matrix orthogonalization is used by the
sampler. The input promise is needed only for the error bound. The routine
is exponential in m. The cap on pairs is a deterministic parameter.
"""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import accumulate
from math import isqrt
import numpy as np


def ceiling_root(x):
    y = isqrt(x)
    return y if y*y == x else y+1


def tail_squared(k, nu, N):
    """Upper bound for Pr(pairs>N)^2, exactly rational even for odd k."""
    u = nu/(1+nu)
    a = F(1)
    for j in range(N+1):
        a *= u*F(k+2*j, 2*(j+1))
    ratio = u*max(1, F(k+2*(N+1), 2*(N+2)))
    if ratio >= 1:
        return F(1)
    return min(F(1), (a/(1-ratio))**2 / (1+nu)**k)


def finite_cutoff(k, nu, power=24):
    """Least N passing the tail test in a bounded search."""
    assert isinstance(nu, F)
    for n in range(1025):
        if tail_squared(k, nu, n) <= F(1, 1 << (2*power)):
            return n
    raise ValueError("pair cutoff outside the demonstration range")


def precision(m, k, nu, bits, mean_bits, N, coin_bits, tail_power=24):
    if tail_squared(k, nu, N) > F(1, 1 << (2*tail_power)):
        raise ValueError("tail test failed")
    # d bounds the norm error of every retained tensor power.
    d = (1+F(2*m, 1 << bits))**(2*N)-1
    return {"mean": F(ceiling_root(k), 1 << (mean_bits//2)),
            "frame": d*(2+d), "tail": F(1, 1 << tail_power),
            "draw": F((1 << m)*(N+1), 1 << coin_bits)}


def integral_reading(U, bits=40, helper=48):
    """Build a reading and certify an ideal preimage via the finer polar.

    The finer object is NOT an input to the sampler. This routine only
    creates test instances. Verify the Gram defect with integers.
    """
    assert helper > bits and U.shape[0] == U.shape[1]
    A = np.rint(U.real*(1 << helper)).astype(np.int64).astype(object)
    B = np.rint(U.imag*(1 << helper)).astype(np.int64).astype(object)
    V = A.T@A+B.T@B-(1 << (2*helper))*np.eye(len(U), dtype=object)
    W = A.T@B-B.T@A
    gram2 = int((V*V+W*W).sum())
    if gram2 > 1 << (4*helper-2*bits-2):
        raise ValueError("fine reading does not certify the polar witness")
    unit = 1 << (helper-bits)
    return (A+unit//2)//unit, (B+unit//2)//unit, gram2


def numerator_coeffs(X, Y, N):
    """4^j [z^j] det(1-z D^*D)^(-1/2), D=X+iY integral."""
    r = len(X)
    re = X.T@X+Y.T@Y
    im = X.T@Y-Y.T@X
    vr, vi = np.eye(r, dtype=object), np.zeros((r, r), dtype=object)
    trace, det = [0], [1]
    for j in range(1, min(N, r)+1):
        vr, vi = vr@re-vi@im, vi@re+vr@im
        trace.append(int(vr.trace()))
        a = -sum(det[j-i]*trace[i] for i in range(1, j+1))
        p, residue = divmod(a, j)
        assert residue == 0 and vi.trace() == 0
        det.append(p)
    scaled = [p << (2*i) for i, p in enumerate(det)]
    H = [1]
    for j in range(1, N+1):
        a = -sum((2*j-i)*scaled[i]*H[j-i] for i in range(1, min(j, r)+1))
        p, residue = divmod(a, 2*j)
        assert residue == 0 and p >= 0
        H.append(p)
    return H


class IntegerFallback:
    def __init__(self, A, B, bits, nu, N, coin_bits=64):
        from common import mobius
        m, k = A.shape
        assert A.shape == B.shape and isinstance(nu, F) and nu > 0
        assert all(type(x) is int for x in (*A.flat, *B.flat))
        assert A.dtype == B.dtype == object
        self.m, self.k, self.N, self.coins = m, k, N, coin_bits
        X, Y = A@A.T-B@B.T, A@B.T+B@A.T
        weights = np.empty((1 << m, N+1), dtype=object)
        weights[0] = [1]+[0]*N
        for s in range(1, 1 << m):
            rows = [i for i in range(m) if s >> i & 1]
            idx = np.ix_(rows, rows)
            weights[s] = numerator_coeffs(X[idx], Y[idx], N)
        mobius(weights)
        assert np.all(weights >= 0)
        u = nu/((1+nu)*(1 << (4*bits+2)))
        scales = [u.numerator**j*u.denominator**(N-j) for j in range(N+1)]
        self.weights = weights*np.array(scales, dtype=object)
        self.cumulative = list(accumulate(self.weights.flat))
        self.total = self.cumulative[-1]
        assert self.total > 0

    def draw(self, word):
        """The caller supplies one uniform random word of exactly coins bits."""
        if not 0 <= word < (1 << self.coins):
            raise ValueError("out of range finite word")
        index = bisect_right(self.cumulative, (int(word)*self.total) >> self.coins)
        mask, j = divmod(index, self.N+1)
        return 2*j, mask

    def word_masses(self):
        """Exact counts of words assigned to each outcome."""
        C = 1 << self.coins
        cdf = [(x*C+self.total-1)//self.total for x in self.cumulative]
        counts = [a-b for a, b in zip(cdf, [0]+cdf[:-1])]
        assert sum(counts) == C and min(counts) >= 0
        return np.array(counts, dtype=object).reshape(self.weights.shape)

