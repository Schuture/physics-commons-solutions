"""Independent tiny check on the rectangular harmonic projection.

Direct Fock basis, dense Hilbert-Schmidt projection by QR. No determinant,
partial trace formula, angular integration or subset transform is used.
"""
from functools import lru_cache
from math import sqrt
import numpy as np


@lru_cache(None)
def compositions(n, b):
    if b == 0:
        return ((),) if n == 0 else ()
    return tuple((x,)+y for x in range(n+1) for y in compositions(n-x, b-1))


@lru_cache(None)
def creation(n, b):
    """One matrix per mode taking total n to n+1."""
    basis = compositions(n, b)
    lookup = {v: j for j, v in enumerate(compositions(n+1, b))}
    C = np.zeros((b, len(lookup), len(basis)))
    for j, v in enumerate(basis):
        for i in range(b):
            w = list(v)
            w[i] += 1
            C[i, lookup[tuple(w)], j] = sqrt(w[i])
    return C


def powers(D, n):
    """Sector kets from exp(a^dagger D a^dagger / 2)."""
    b = len(D)
    v = [np.ones(1)]
    for r in range(2, n+1, 2):
        out = np.zeros(len(compositions(r, b)), complex)
        for i, Ai in enumerate(creation(r-1, b)):
            for j, Aj in enumerate(creation(r-2, b)):
                out += D[i, j]*(Ai @ (Aj @ v[-1]))/r
        v.append(out)
    return v


def maps(ix, E, M, n):
    """Column for each residual occupation. Restrict outputs to all clicks."""
    h, b = len(ix), E.shape[1]
    positive = [min(v) > 0 for v in compositions(n, h)]
    base = powers(M, n)
    out = []
    for r in range(0, n+1, 2):
        columns = []
        for gamma in compositions(r, b):
            v = base[(n-r)//2].copy()
            t = n-r
            for i, c in enumerate(gamma):
                for j in range(1, c+1):
                    A = np.tensordot(E[ix, i], creation(t, h), axes=1)
                    v = (A @ v)/sqrt(j)
                    t += 1
            columns.append(v[positive])
        out.append(np.stack(columns, axis=1))
    return out


@lru_cache(128)
def image(b, s, r, length):
    """Orthonormal basis for the range of the specified power of the lift."""
    out = None
    for p in reversed(range(1, length+1)):
        C, D = creation(s-p, b), creation(r-p, b)
        P = sum(np.kron(x, y) for x, y in zip(C, D))
        out = P if out is None else P @ out
    return np.linalg.qr(out)[0]


def projection(X, b, s, r, d):
    length = (s+r-d+1)//2
    if length <= 0:
        return X
    if length > min(r, s):
        return 0*X
    Q = image(b, s, r, length)
    return (Q @ (Q.T @ X.ravel())).reshape(X.shape)


def dense(ix, parts, n, degrees=(0, 2, 4)):
    _, M, E, residual = parts
    b = E.shape[1]
    assert 0 < b <= 4 and n <= 8 and n % 2 == 0
    ket = powers(residual @ residual.T, n)
    Y = maps(ix, E, M, n)
    out = np.zeros(len(degrees), complex)
    for i, A in enumerate(Y):
        for j, B in enumerate(Y):
            X = A.conj().T @ B
            for q, d in enumerate(degrees):
                z = projection(X, b, 2*i, 2*j, d)
                out[q] += np.vdot(ket[i], z @ ket[j])
    assert np.max(np.abs(out.imag)) < 1.e-12
    return out.real

