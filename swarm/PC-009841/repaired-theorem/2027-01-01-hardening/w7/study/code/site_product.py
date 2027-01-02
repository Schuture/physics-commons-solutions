"""Independent, subset-free contraction at fixed rectangular degree.

An optional small-size backend. More expensive than rect.cpp in our range.
Use the same physical harmonics, but contract a site product over at most
six matched coordinates and a truncated list of residual powers. No tensor
of order n over the ambient modes is materialized.
"""
from collections import defaultdict
from math import comb, prod
import numpy as np

from rect import operator


def double_fact(p):
    """Wick moment (2p-1)!!."""
    return prod(range(1, 2*p, 2))


def multiply(Q, F, limit, stride, d, cutoff):
    """Multiply by a quadratic. Add packed exponent vectors without carries."""
    H = [defaultdict(float) for _ in range(limit+1)]
    for n, v in enumerate(F[:limit]):
        for key, x in v.items():
            for delta, c in Q:
                j = key+delta
                if j >> stride <= d and j & cutoff == 0:
                    H[n+1][j] += x*c
    return H


def sites(V, U, nmax, degree):
    """Product of the h nonconstant site factors. Graded by total photons.

    Keys, low to high: w, matched powers, residual powers, total residual
    degree. A bin index holds one w or two source powers. Each site must
    contribute at least one photon. At the final site drop odd monomials.
    """
    h, b, p = len(V)//2, V.shape[1], U.shape[1]
    columns = np.column_stack([V, U])
    width = (2*nmax+2).bit_length()
    stride = width*(1+b+p)
    labels = [1 << (width*(j+1)) for j in range(b+p)]
    for j in range(b, b+p):
        labels[j] += 1 << stride
    parity = sum(1 << (width*(j+1)) for j in range(b+p))
    table = [{0: 1.}]
    for i in range(h):
        limit = nmax-(h-1-i)
        v = columns[[i, i+h]]
        B = v.T @ v
        Q = [(labels[j]+labels[k], B[j, k]*(.5 if k == j else 1.))
             for j in range(len(labels)) for k in range(j+1) if B[j, k]]
        # The degree-r quadratic power has factor 1/(r! (1-w)^(r+1)).
        # The subtracted vacuum removes only r=j=0.
        out = [defaultdict(float) for _ in range(limit+1)]
        F = table
        factorial = 1.
        for r in range(limit-i+1):
            if r:
                factorial *= r
                prune = parity if (i+1 == h and r == limit-i) else 0
                F = multiply(Q, F, limit, stride, degree, prune)
            for n, row in enumerate(F):
                for j in range(int(r == 0), limit-n+1):
                    x = comb(r+j, j)/factorial
                    for key, value in row.items():
                        if i+1 < h or key & parity == 0:
                            out[n+j][key+j] += value*x
        table = out
    return table, width


def recover(C, B):
    """Triangular inversion independently of the C++ implementation."""
    N, k = C.shape[1]-1, C.shape[0]
    ans = np.zeros((k, N+1))
    for n in range(0, N+1, 2):
        for b in range(n+1 if B else 1):
            H = []
            for j in range(min(k, b+1)):
                l = b-j
                x = C[j, n, l]
                for i, a in enumerate(H):
                    x -= a*comb(b-i, l)*comb(B+b+i-1, l)
                y = x/comb(B+b+j-1, l) if l else x
                H.append(y)
                ans[j:, n] += y
    return ans[:, ::2]


def harmonics_sites(ix, details, N, degree):
    """Same return convention as harmonics(). Requires frames(..., with_axes=True)."""
    parts, basis, active = details
    C, M, E, residual = parts
    B = E.shape[1]
    nmax = 2*N
    if len(ix) > nmax:
        return np.zeros((degree//2+1, N+1))
    b = basis.shape[1]
    D = [1]*active+[0]*(b-active)+[-1]*active+[0]*(b-active)
    V = operator(basis)
    assert np.max(abs(operator(C)-np.eye(2*len(ix))+V@V.T)) < 1.e-7
    assert np.max(abs(operator(M, True)-(V*D) @ V.T)) < 1.e-7
    eigen, U = np.linalg.eigh(operator(residual @ residual.T, True))
    eigen = (eigen-eigen[::-1])*.5
    keep = abs(eigen) > 1.e-12
    eigen, U = eigen[keep], operator(E[ix]) @ U[:, keep]
    p = len(eigen)
    terms, width = sites(V, U, nmax, degree)
    # Q(z)=det(I-z Z_res)^(-1/2) via Newton's trace identity.
    Q = np.zeros(nmax+1)
    Q[0] = 1
    for i in range(2, nmax+1, 2):
        Q[i] = sum(Q[i-j]*(eigen**j).sum() for j in range(2, i+1, 2))/(2*i)
    mask = (1 << width)-1
    C = np.zeros((degree//2+1, nmax+1, nmax+1))
    for n in range(2, nmax+1, 2):
        for key, weight in terms[n].items():
            # All surviving exponents of Gaussian coordinates are even.
            w = key & mask
            exps = [((key >> (width*(j+1))) & mask)//2 for j in range(2*b+p)]
            a = sum(exps[2*b:])
            assert n == w+sum(exps)
            scalar = weight*prod(double_fact(i) for i in exps)
            # Factor out t, tracking w power in the matched Wick factors.
            base = np.ones(1)
            for i, sign in zip(exps, D):
                for _ in range(i):
                    base = np.convolve(base, [sign, -1.])
            # Residual Wick terms supply one eigen/(1-z*eigen) per pair.
            res = Q.copy()
            for i, value in zip(exps[2*b:], eigen):
                for _ in range(i):
                    res = np.convolve(res, value**np.arange(1, n+2))[:n+1]
            for l, c in enumerate(base, w):
                C[a, n, l] += scalar*c*res[l]
    return recover(C, B)

