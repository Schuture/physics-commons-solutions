"""Certificate arithmetic for the isolated light fields."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, gcd
import numpy as np
from radial import zeros, require
from weights import ROOT, ROOT_DEN, compact, affine
from domains import UNIT, halves, midrad
from accelerate import gmp


@lru_cache(None)
def exp_enclosure():
    # For |d|<=2. c=log(1/(4*rho_*)).
    c = Q(376452812919195431630754407043, 10**30)
    hi = c + Q(1, 10**30)

    def t(x, m):
        return sum(x**i / factorial(i) for i in range(m + 1))

    # exp(x) < 3 when 0<=x<=1. Taylor's theorem
    require(t(c, 30) + Q(3, factorial(31)) < Q(3 * ROOT_DEN + 2 * ROOT, 4 * ROOT_DEN))
    require(t(hi, 30) > Q(3 * ROOT_DEN + 2 * ROOT + 2, 4 * ROOT_DEN))
    n = 20
    scale = 10**30
    err = 10**11
    a = [int(scale * c**k / factorial(k)) for k in range(n + 1)]
    require(
        2 * hi <= 1
        and 6 * (hi - c) + 3 * (2 * hi) ** (n + 1) / factorial(n + 1) + Q(2 ** (n + 1), scale)
        < Q(err, scale)
    )
    return a, scale, err


def mul_last(P, z):  # polynomial array times a univariate polynomial in e
    T = zeros(*P.shape[:-1], P.shape[-1] + len(z) - 1)
    for k, c in enumerate(z):
        if c:
            T[..., k : k + P.shape[-1]] += P * c
    return T


def delta_times(P):
    # multiply by e-s
    T = zeros(*P.shape[:-2], P.shape[-2] + 1, P.shape[-1] + 1)
    T[..., :-1, 1:] = P
    T[..., 1:, :-1] -= P
    return T


def add(P, T):
    n, m = T.shape[-2:]
    require(n <= P.shape[-2] and m <= P.shape[-1])
    P[..., :n, :m] += T


def conv_even(X):
    # projected even, axes sqrt part, (A,B,R), e, leg
    if X.ndim == 3:
        return X.swapaxes(-1, -2)
    n = X.shape[-1] - 1
    m = X.shape[-2]
    R = zeros(2, 3, n + 1, n + m)
    R[:, 0, :, :m] = X[:, 0].swapaxes(-1, -2) * 2**n
    for k in range(n + 1):
        R[:, 1, 0, k : k + m] += X[:, 1, :, k] * 2**n
        for j in range(k + 1):
            R[:, 2, j, k - j : k - j + m] += X[:, 2, :, k] * (2 ** (n - k) * comb(k, j))
    return R


def conv_odd(X):
    # projected odd, axes sqrt part, x=(e-s)^2, s, leg=(s+e)/2
    n = X.shape[-1] - 1
    m = X.shape[-2]
    Z = zeros(2, X.shape[1], m + n, n + 1)
    for k in range(n + 1):
        for j in range(k + 1):
            Z[:, :, k - j : k - j + m, j] += X[:, :, :, k] * (2 ** (n - k) * comb(k, j))
    R = Z[:, -1].copy()
    for j in reversed(range(X.shape[1] - 1)):
        R = delta_times(delta_times(R))
        add(R, Z[:, j])
    return R


def id_poly(F):
    # [part,s,e], a polynomial in s and e. Identity uses E=J=0
    n = F[0].shape[-1] - 1
    Y = zeros(2, n + 1, n + 1)
    Y[0, :, 0] = F[0][0] * 2**n
    if len(F) > 1:
        A, B, q, R, C = F
        Y[0, 0, :] += B[0] * 2**n
        for k, r in enumerate(R[0]):
            for i in range(k + 1):
                Y[0, i, k - i] += r * (2 ** (n - k) * comb(k, i))
    return Y


def matrix(E, ze, O, zs):
    """Multiply the light matrix by 2^N * scale * Q_e(e) * Q_s(s).
    E and O already include 2^N. Entries are (a_lo,a_hi,b,twice the off-diagonal).
    """
    c, scale, err = exp_enclosure()
    Qe = mul_last(O, ze)
    M = mul_last(E.swapaxes(-2, -1), zs).swapaxes(-2, -1) * scale
    Y = Qe * c[-1]
    for b in reversed(c[:-1]):
        Y = delta_times(Y)
        add(Y, Qe * b)
    add(Y, M[:, 0])
    W = zeros(2, 4, *Y.shape[-2:])
    W[:, 0] = Y
    add(W[:, 0], Qe * (-err))
    W[:, 1] = Y
    add(W[:, 1], Qe * err)
    add(W[:, 2:], M[:, 1:])
    return W


@lru_cache(128)
def model(n, a, b, k):
    """Univariate Taylor map. Return scaled coefficient rows and absolute tail.
    x=(a+b+(b-a)t)/(2 UNIT). Integer matrix includes (2 UNIT/g)^n.
    """
    p = a + b
    r = b - a
    d = 2 * UNIT
    g = gcd(p, r, d)
    p //= g
    r //= g
    d //= g
    rows = np.array(
        [
            [comb(i, j) * p ** (i - j) * r**j * d ** (n - i) if i >= j else 0 for i in range(n + 1)]
            for j in range(min(k, n) + 1)
        ],
        dtype=object,
    )
    full = np.array([(p + r) ** i * d ** (n - i) for i in range(n + 1)], object)
    return rows, full, full - rows.sum(axis=0)


def sandwich(S, M, E, backend=gmp):
    """Compute S M E^t for each array slice of M."""
    if backend is None or M.size < 2500:
        return (S @ M) @ E.T
    A = np.ascontiguousarray(M.reshape(-1, M.shape[-1]))
    cap = backend.prepare(A, 0, 0, 1)
    y = backend.product(cap, np.ascontiguousarray(E.T))
    T = np.array(y, object).reshape(*M.shape[:-1], len(E))
    if len(S) <= 8:
        return S @ T
    A = np.ascontiguousarray(T.swapaxes(-1, -2).reshape(-1, len(S[0])))
    y = backend.product(backend.prepare(A, 0, 0, 1), np.ascontiguousarray(S.T))
    return np.array(y, object).reshape(*M.shape[:-2], len(E), len(S)).swapaxes(-1, -2)


def external(P, box, k):
    """A centered, bivariate Taylor enclosure, in homogeneous positive variables."""
    s, t, e, f = box
    S, Smax, Serr = model(P.shape[-2] - 1, s, t, k)
    E, Emax, Eerr = model(P.shape[-1] - 1, e, f, k)
    M, R = midrad(P)
    loss = (R @ Emax) @ Smax + (abs(M) @ Emax) @ Serr + (abs(M) @ Eerr) @ (Smax - Serr)
    F = sandwich(S, M, E)

    # t=(x-1)/(x+1) in both variables
    def convert(V):
        return compact(affine(V, -1, 2, 1))

    Y = convert(convert(F).swapaxes(-1, -2)).swapaxes(-1, -2)

    def binomial(n):
        return np.array([comb(n - 1, j) for j in range(n)], object)

    return Y, np.asarray(loss, dtype=object)[..., None, None] * np.outer(
        binomial(Y.shape[-2]), binomial(Y.shape[-1])
    )


def pos(H):
    if H.ndim == 2:
        return bool((H >= 0).all())
    if H.shape[0] == 1:
        return bool((H[0] >= 0).all())
    a, b, c, d = H
    return (a >= 0).all() and (b >= 0).all() and (4 * a * b >= np.maximum(abs(c), abs(d)) ** 2).all()


def split_test(H, dep=16):
    if pos(H):
        return True
    if not dep or not pos(H[..., [0, -1], :][..., [0, -1]]):
        return False
    Y, Z = halves(H)
    return split_test(Y.swapaxes(-2, -1), dep - 1) and split_test(Z.swapaxes(-2, -1), dep - 1)


def test(P, box, k, depth=16):
    y, r = external(P, box, k)
    if y.ndim == 2:
        return split_test(y - r - 1, dep=depth)
    a0, a1, b, p = y - r
    H = np.stack([np.minimum(a0, a1), b, p, y[3] + r[3]])
    return split_test(H)


def joint_matrix(Y, I, ze, zs):
    """Append the two bounds on exp(c e) I times the light denominators.
    Y already includes the sector offset. All entries have the same
    derivative and power-of-two scales.
    """
    coeff, scale, err = exp_enclosure()
    X = mul_last(mul_last(I, ze).swapaxes(-2, -1), zs).swapaxes(-2, -1)
    Z = mul_last(X, coeff)
    U = zeros(2, 6, max(Y.shape[2], Z.shape[1]), max(Y.shape[3], Z.shape[2]))
    add(U[:, :4], Y)
    for j, sign in [(4, -1), (5, 1)]:
        add(U[:, j], Z)
        add(U[:, j], X * (sign * err))
    return U


def joint_test(P, box, k, low, high):
    """For both L^2 endpoints combine the identity into the (1,1) entry.
    Strictness in the (1,1) entry uses L != 0. See NOTES.md.
    """
    y, r = external(P, box, k)
    a0, a1, b, off, i0, i1 = y - r
    top = np.minimum(a0, a1)
    identity = np.minimum(i0, i1) * 10**12
    for z in (low, high):
        q = z * z
        H = np.stack([q * top + identity - 1, q * b, q * off, q * (y[3] + r[3])])
        if not split_test(H):
            return False
    return True
