"""Square-free Taylor polynomials for directional derivatives.

Coefficient r is indexed by the subset encoded in the bits of r. A product
whose two indices intersect vanishes. No finite-difference step is involved.
All arithmetic in this numerical test uses NumPy double precision.
"""
from functools import lru_cache
import numpy as np


@lru_cache(None)
def rules(n, strict=False):
    """Ordered pairs of subsets partitioning a given mask."""
    left, right, first = [], [], []
    for u in range(n):
        first.append(len(left))
        s = u
        while True:
            if not strict or s != 0:
                left.append(s)
                right.append(u ^ s)
            if s == 0:
                break
            s = (s - 1) & u
    return tuple(np.array(a, dtype=int) for a in (left, right, first + [len(left)]))


class Jet:
    __array_priority__ = 5000

    def __init__(self, a):
        self.a = np.asarray(a)
        self.n = len(a)
        assert self.n.bit_count() == 1

    def map(self, func):
        return Jet(func(self.a))

    def __getitem__(self, key):
        key = key if isinstance(key, tuple) else (key,)
        return Jet(self.a[(slice(None),) + key])

    @property
    def T(self):
        return self.map(lambda x: x.swapaxes(-1, -2))

    @property
    def H(self):
        return self.T.map(np.conj)

    @property
    def re(self):
        return self.map(np.real)

    @property
    def im(self):
        return self.map(np.imag)

    def __neg__(self):
        return Jet(-self.a)

    def __add__(self, other):
        if isinstance(other, Jet):
            assert self.n == other.n and self.a.ndim == other.a.ndim
            return Jet(self.a + other.a)
        return self + const(other, self.n, self.a.ndim - 1)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def product(self, other, op):
        if not isinstance(other, Jet):
            return Jet(op(self.a, other))
        assert self.n == other.n and self.a.ndim == other.a.ndim
        if self.n == 1:
            return Jet(op(self.a, other.a))
        left, right, starts = rules(self.n)
        # Bound temporaries even when directions have m^2 columns.
        step = max(1, 2**19 // (self.a[0].size + other.a[0].size))
        parts = []
        i = 0
        while i < self.n:
            j = max(i+1, np.searchsorted(starts, starts[i] + step, side="right") - 1)
            sl = slice(starts[i], starts[j])
            terms = op(self.a[left[sl]], other.a[right[sl]])
            parts.append(np.add.reduceat(terms, starts[i:j]-starts[i], axis=0))
            i = j
        return Jet(np.concatenate(parts, axis=0))

    def __mul__(self, other):
        return self.product(other, np.multiply)

    __rmul__ = __mul__

    def __matmul__(self, other):
        return self.product(other, np.matmul)

    def __rmatmul__(self, other):
        return Jet(other @ self.a)

    def __truediv__(self, other):
        return self * (other.power(-1) if isinstance(other, Jet) else (1/other))

    def power(self, q):
        value = self.a[0]
        x = self * (1/value) - 1
        x.a[0] = 0
        term = out = const(value**q, self.n)
        for l in range(1, self.n.bit_length()):
            term = term * x * ((q-l+1)/l)
            out = out + term
        return out

    def exp(self):
        value = self.a[0]
        x = self - value
        term = out = const(np.exp(value), self.n)
        for l in range(1, self.n.bit_length()):
            term = term*x/l
            out = out + term
        return out

    def extend(self, new_part):
        """Add a final variable, with the given first-order coefficient."""
        return Jet(np.concatenate([self.a, new_part.a], axis=0))


def const(a, n, ndim=2):
    x = np.array(a, ndmin=ndim)
    b = np.zeros((n, *x.shape), dtype=np.result_type(x, float))
    b[0] = x
    return Jet(b)


def cat(values, axis):
    return Jet(np.concatenate([v.a for v in values], axis=axis+1))


def realify(a):
    if isinstance(a, Jet):
        return cat([cat([a.re, -a.im], 1), cat([a.im, a.re], 1)], 0)
    return np.block([[a.real, -a.imag], [a.imag, a.real]])


def vec(a):
    if isinstance(a, Jet):
        return cat([a.re, a.im], 0)
    return np.vstack([a.real, a.imag])


def cvec(a):
    d = (a.a.shape[1] if isinstance(a, Jet) else a.shape[0])//2
    return a[:d] + 1j*a[d:]


def solve(a, b):
    """Solve A X = B in the algebra by increasing subset cardinality."""
    inv = np.linalg.inv(a.a[0])
    x = np.empty_like(b.a)
    l, r, offsets = rules(a.n, True)
    for u in range(a.n):
        sl = slice(offsets[u], offsets[u+1])
        x[u] = inv @ (b.a[u] - (a.a[l[sl]] @ x[r[sl]]).sum(axis=0))
    return Jet(x)
