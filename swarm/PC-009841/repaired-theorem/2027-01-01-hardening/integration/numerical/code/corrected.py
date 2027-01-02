"""Finite corrected-site expansion of the unwindowed W9 contraction.

This is an optional backend. Integrate a common quadratic in all residual
coordinates, then mark at most k0 sites with a positive residual degree.
At degree d <= k0 the expansion is exact. For d > k0 this is a distinct
approximation. The central quadratic is from the uncentered determinant
identity, not the W11 packet. No tail bound is claimed for the omitted
terms. Scalar arithmetic cost is polynomial for fixed k0 even as d grows.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb, factorial

import numpy as np
from rect import operator
from site_product import recover, double_fact


def environment(residual, isometry, n, limit):
    """Compute Q_R det(I-qK)^(-1/2) and K/(I-qK) in q and z."""
    eigen, axes = np.linalg.eigh(operator(residual @ residual.T, True))
    eigen = (eigen-eigen[::-1])*.5
    keep = np.abs(eigen) > 1.e-12
    eigen = eigen[keep]
    W = operator(isometry) @ axes[:, keep]
    h2 = W.shape[0]
    # power[i,l] = [z^l] K^(i+1).
    power = np.zeros((limit+1, n+1, h2, h2))
    for l in range(n+1):
        power[0, l] = (W * eigen**(l+1)) @ W.T
    for i in range(1, limit+1):
        for l in range(n+1):
            for j in range(l+1):
                power[i, l] += power[0, j] @ power[i-1, l-j]
    F = np.zeros((limit+1, n+1))
    F[0, 0] = 1.
    for l in range(2, n+1, 2):
        F[0, l] = sum((eigen**j).sum()*F[0, l-j] for j in range(2, l+1, 2))/(2*l)
    for i in range(1, limit+1):
        for j in range(1, i+1):
            tr = np.trace(power[j-1], axis1=1, axis2=2)
            F[i] += np.convolve(tr, F[i-j])[:n+1]/(2*i)

    @lru_cache(None)
    def wick(legs):
        # Moments with F already included. Repeated indices denote powers.
        # Pair the first leg. The remaining length is always even.
        if not legs:
            return F
        result = np.zeros_like(F)
        for j in range(1, len(legs)):
            rest = wick(legs[1:j]+legs[j+1:])
            cov = power[:, :, legs[0], legs[j]]
            for a in range(limit+1):
                for b in range(a+1):
                    result[a] += np.convolve(cov[b], rest[a-b])[:n+1]
        return result
    return wick


def monomials(V, n, d, k0):
    """Multiply the site factors after removing the common quadratic.

    Digits of the packed nonnegative integer key, in increasing order:
    w, powers of the matched variables, powers of the two real variables
    per clicked site, total residual degree, number of corrected sites.
    Only matched variables require even powers before the residual Wick
    calculation. Lower bounds on remaining degree permit parity pruning.
    """
    h, b = len(V)//2, V.shape[1]
    width = (2*n+2).bit_length()
    unit = (1 << width)-1
    labels = [1 << (width*(j+1)) for j in range(b+2*h)]
    rshift = width*(1+b+2*h)
    cshift = rshift+width
    yparity = sum(labels[:b])
    rlabels = [l+(1 << rshift) for l in labels[b:]]
    product = [{0: 1.}]
    for i in range(h):
        last = n-h+i+1
        # A+B is |v|^2/2+v.r. E is -|r|^2/2 on the pair of quadratures.
        rows = V[[i, i+h]]
        T = rows.T @ rows
        cross = [(labels[j]+labels[l], T[j, l]*(.5 if j == l else 1.))
                 for j in range(b) for l in range(j+1) if T[j, l]]
        minus = []
        for u, index in enumerate((i, i+h)):
            cross.extend((labels[j]+rlabels[index], val)
                         for j, val in enumerate(rows[u]) if val)
            minus.append((2*rlabels[index], -.5))

        # Nonconstant terms of exp((A+B)/(1-w))/(1-w) - exp(E/(1-w)).
        factor = [defaultdict(float) for _ in range(n-h+2)]
        for g in range(1, len(factor)):
            factor[g][g] = 1.
        for first, Q in ((True, cross), (False, minus)):
            previous = {0: 1.}
            for l in range(1, n-h+2):
                poly = defaultdict(float)
                for key, x in previous.items():
                    for delta, value in Q:
                        j = key+delta
                        if j >> rshift <= d:
                            poly[j] += x*value
                for j in range(n-h+2-l):
                    mult = (comb(l+j, j) if first else -comb(l+j-1, j))/factorial(l)
                    for key, x in poly.items():
                        flag = 1 << cshift if key >> rshift else 0
                        factor[l+j][key+flag+j] += x*mult
                previous = poly

        output = [defaultdict(float) for _ in range(last+1)]
        for g, row in enumerate(product):
            for t in range(1, last+1-g):
                dest = output[g+t]
                for start, val in row.items():
                    for delta, coefficient in factor[t].items():
                        j = start+delta
                        if j >> cshift > k0 or (j >> rshift) & unit > d:
                            continue
                        # The last site must finish all unmatched y powers.
                        if (j & yparity).bit_count() > (0 if i+1 == h else 2*(n-g-t)):
                            continue
                        dest[j] += val*coefficient
        product = output
    return product, width


def harmonics_corrected(ix, details, N, degree, k0=4):
    """Cumulative projections with at most k0 corrected sites."""
    assert degree >= 0 and degree % 2 == 0 and k0 >= 0
    n, limit, h = 2*N, degree//2, len(ix)
    if h > n:
        return np.zeros((limit+1, N+1))
    parts, basis, active = details
    C, M, E, residual = parts
    b = basis.shape[1]
    signs = [1]*active+[0]*(b-active)+[-1]*active+[0]*(b-active)
    V = operator(basis)
    assert np.max(abs(operator(C)-np.eye(2*h)+V@V.T)) < 1.e-7
    assert np.max(abs(operator(M, True)-(V*signs) @ V.T)) < 1.e-7
    wick = environment(residual, E[ix], n, limit)
    result = np.zeros((limit+1, n+1, n+1))
    terms, width = monomials(V, n, degree, k0)
    mask = (1 << width)-1

    @lru_cache(None)
    def moments(powers):
        P = np.ones(1)
        for j, sign in zip(powers, signs):
            P *= double_fact(j)
            for _ in range(j):
                P = np.convolve(P, [sign, -1.])
        return P

    for g, row in enumerate(terms):
        for key, coeff in row.items():
            w = key & mask
            digits = [(key >> (width*(i+1))) & mask for i in range(2*b+2*h)]
            assert 2*g == 2*w + sum(digits)
            assert all(x % 2 == 0 for x in digits[:2*b])
            P = moments(tuple(x//2 for x in digits[:2*b]))
            legs = tuple(i for i, x in enumerate(digits[2*b:]) for _ in range(x))
            p = len(legs)//2
            F = wick(legs)
            # q = t x^2/(1-w). Each residual pair also supplies t x^2.
            for s in range(min(limit-p, n-g)+1):
                for extra in range(n-g-s+1 if s else 1):
                    total = g+s+extra
                    if total % 2:
                        continue
                    scalar = coeff*(comb(s+extra-1, extra) if s else 1)
                    for j, value in enumerate(P):
                        l = w+extra+j
                        result[p+s, total, l] += scalar*value*F[s, l]
    wick.cache_clear()
    return recover(result, E.shape[1])
