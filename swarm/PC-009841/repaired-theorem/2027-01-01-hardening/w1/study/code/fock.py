"""Finite normalized occupation basis, independent state recursions."""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial
import numpy as np


@lru_cache(None)
def words(m, n):
    return tuple(combinations_with_replacement(range(m), n))


@lru_cache(None)
def ladders(m, n):
    lookup = {w: i for i, w in enumerate(words(m, n))}
    indices = np.empty((m, len(words(m, n-1))), int)
    weights = np.empty_like(indices, float)
    for col, w in enumerate(words(m, n-1)):
        for h in range(m):
            indices[h, col] = lookup[tuple(sorted((*w, h)))]
            weights[h, col] = np.sqrt(w.count(h)+1)
    return indices, weights


def create(u, m, n):
    """u[i,:] has n-1 photons. Sum over i after creating photon i."""
    ix, amp = ladders(m, n)
    out = np.zeros(len(words(m, n)), complex)
    np.add.at(out, ix, amp*u)
    return out


def dg(E, x, m, n):
    if n == 0:
        return np.zeros_like(x)
    ix, amp = ladders(m, n)
    return create(E @ (x[ix]*amp), m, n)


def state(U, ref, n):
    """Repeated pair creation, on the full sector."""
    m = ref.m
    R = U[:, :ref.k]
    K = ref.lam * R @ R.T
    ket = np.array([(1+ref.nu)**(-ref.k/4)], complex)
    assert n % 2 == 0
    for j in range(2, n+1, 2):
        ix, amp = ladders(m, j-1)
        temp = np.zeros((m, len(words(m,j-1))), complex)
        for i in range(m):
            temp[i, ix[i]] = amp[i] * ket
        ket = create(K @ temp, m, j)/j
    return ket


def selected(ref, n):
    return np.array([set(w)==set(np.flatnonzero(ref.click))
                     for w in words(ref.m, n)])


def amplitudes(U, ref, n):
    """Compute directly on clicked strings, by all pairings in a monomial.

    U is a matrix of square-free Taylor series.
    """
    R = U[:, :ref.k]
    K = ref.lam * R @ R.T

    @lru_cache(None)
    def recur(w):
        if len(w) == 0:
            return (1+ref.nu)**(-ref.k/4)
        i, *tail = w
        return sum(K[i:i+1, j:j+1] * recur(tuple(tail[:p]+tail[p+1:]))
                   for p, j in enumerate(tail))

    for w, good in zip(words(ref.m, n), selected(ref, n)):
        if good:
            yield recur(w) * (1/np.sqrt(np.prod([factorial(w.count(i)) for i in set(w)])))
