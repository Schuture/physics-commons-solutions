"""Exact coefficient engine for the independently checkable part.
All array arithmetic here uses Python integers, no FFT or numerical interpolation.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, lcm
import numpy as np


def require(test, msg="verification failed"):
    if not test:
        raise ArithmeticError(msg)


def zeros(*shape):
    return np.zeros(shape, dtype=object)


def indices(N):
    return [(r - 2 * b, b) for r in range(N + 1) for b in range(r // 2 + 1)]


# Bivariate polynomials, indexed by r and eta.
def times(*polys):
    a = {(0, 0): 1}
    for b in polys:
        c = {}
        for (i, j), v in a.items():
            for (k, m), w in b.items():
                c[i + k, j + m] = c.get((i + k, j + m), 0) + v * w
        a = {ij: v for ij, v in c.items() if v}
    return a


def shifts():
    # Multiply 2(Casimir-c2) by (1-r^2) A^2 B
    A = {(0, 0): 1, (1, 1): -2, (2, 0): 1}
    B = {(0, 0): 1, (1, 1): 2, (2, 0): 1}
    R = {(0, 0): 1, (2, 0): -1}
    H = times(R, A, A, B)
    U = times({(2, 0): 4, (2, 2): -8, (4, 0): 4}, A, R)
    for k, c in times({(2, 0): -2}, A, A, B).items():
        U[k] = U.get(k, 0) + c
    V = times({(2, 1): 8}, A, R)
    X = times({(1, 1): -4, (3, 1): -4, (2, 0): 8}, R, B)
    return H, U, V, X


def eta(v):
    z = {}
    for j, c in v.items():
        if j:
            z[j - 1] = z.get(j - 1, 0) + c * Q(j, 2 * j + 1)
        z[j + 1] = z.get(j + 1, 0) + c * Q(j + 1, 2 * j + 1)
    return z


@lru_cache(None)
def angular(j):
    """For source spin j, collect matrix elements in the normalized Legendre basis."""
    elm = {}
    for h, F in enumerate(shifts()):
        v = {j: Q(1)}
        if h == 2:
            w = Q(j * (j + 1), 2 * j + 1)
            v = {j - 1: w, j + 1: -w} if j else {}
        for i in range(1 + max(i for q, i in F)):
            for (q, t), a in F.items():
                if t != i or not a:
                    continue
                for k, b in v.items():
                    elm.setdefault((q, k), [0] * 4)[h] += a * b
            v = eta(v)
    require(elm.pop((0, j)) == [1, 0, 0, 0])
    for (q, k), v in elm.items():
        if any(v):
            require(q > 0 and abs(k - j) <= q and (k - j - q) % 2 == 0)
    return {qk: v for qk, v in elm.items() if any(v)}


def mul_one(a, b, c):  # b+c D
    z = zeros(a.shape[0], a.shape[1] + 1)
    if b:
        z[:, :-1] = a * b
    if c:
        z[:, 1:] += a * c
    return z


def div_one(a, b, c):
    # Primitive linear polynomial; every remainder is checked.
    u = zeros(a.shape[0], a.shape[1] - 1)
    for j in reversed(range(a.shape[1] - 1)):
        f = a[:, j + 1]
        if c != 1:
            v = f // c
            require((v * c == f).all(), "nonintegral coefficient")
        else:
            v = f
        u[:, j] = v
        if b:
            a[:, j] -= v * b
    require((a[:, 0] == 0).all(), "nonzero polynomial remainder")
    return u


def factors(l, n, mixed):
    # Factor list for Q_n / Q_(n-1). This is only a denominator guess.
    if not mixed and n % 2:
        return []
    z = [(l + n - 1, 1)]
    if n <= l:
        z.append((n - 2 - l, 1))
    if n % 2 == 0:
        z.append((n - 3, 2))
    return z


def denpoly(l, K, mixed):
    a = np.array([[1]], dtype=object)
    for n in range(1, K + 1):
        for f in factors(l, n, mixed):
            a = mul_one(a, *f)
    return a[0]


def spins(l, n):
    return range(max((n + l) % 2, l - n), l + n + 1, 2)


def coefficients(l, K, mixed):
    """T[n][j] = (M,c), with B_nj = M(x,D)/(c Q_n(D)) and x=(e-s)^2.
    Every Casimir equation including zero contributions is imposed in the recurrence.
    """
    T = [{l: (np.array([[1]], dtype=object), 1)}]
    degree = 0
    active = {}
    for n in range(1, K + 1):
        degree += len(factors(l, n, mixed))
        if n % 2 and not mixed:
            # Identical legs. Odd radial levels vanish by symmetry.
            T.append({})
            continue
        jobs = {k: [] for k in spins(l, n)}
        lifted_now = {}
        for m in range(max(0, n - 8), n):
            for j, (F, c) in T[m].items():
                # Keep the last eight source levels at the current denominator.
                a = active.get((m, j), F)
                for f in factors(l, n, mixed):
                    a = mul_one(a, *f)
                lifted_now[m, j] = a
                for (q, k), (h, u, v, z) in angular(j).items():
                    if n - m != q:
                        continue
                    p = h * (m * (m - 3) + j * (j + 1) - l * (l + 1)) + u * m + v
                    w = h * (2 * m) + u
                    if not mixed:
                        z = 0
                    b = lcm(p.denominator, w.denominator, z.denominator)
                    if p or w or z:
                        jobs[k].append((a, int(p * b), int(w * b), int(z * b), b * c))
        active = lifted_now
        row = {}
        for k, tasks in jobs.items():
            Y = zeros(n + 1 if mixed else 1, degree + 2)
            den = lcm(*(c for a, p, w, z, c in tasks))
            for a, p, w, z, c in tasks:
                d = -(den // c)
                m = len(a)
                if p:
                    Y[:m, :-1] += a * (d * p)
                if w:
                    Y[:m, 1:] += a * (d * w)
                if z:
                    Y[1 : m + 1, :-1] += a * (d * z)
            b = n * (n - 3) + k * (k + 1) - l * (l + 1)
            c = 2 * n
            u = gcd(b, c)
            Z = div_one(Y, b // u, c // u)
            den *= u
            g = gcd(den, *Z.flat)
            row[k] = (Z // g, den // g)
        T.append(row)
    return T


class LiftedLevels:
    """Reuse cleared numerators at the same spin with increasing cutoff K."""

    def __init__(self, l, K, mixed):
        self.l = l
        self.mixed = mixed
        self.raw = coefficients(l, K, mixed)
        self.rows = []
        self.denom = 1

    def advance(self, l, K, mixed):
        old = len(self.rows) - 1
        require((l, mixed) == (self.l, self.mixed) and old <= K < len(self.raw))
        new = self.raw[old + 1 : K + 1]
        denom = lcm(self.denom, *(c for row in new for A, c in row.values()))
        self.rows.extend({} for row in new)
        for n, row in enumerate(self.rows):
            for j, (A, c) in self.raw[n].items():
                if n <= old:
                    A, c = row[j], self.denom
                require(denom % c == 0)
                a = A if denom == c else A * (denom // c)
                for i in range(max(n, old) + 1, K + 1):
                    for f in factors(l, i, mixed):
                        a = mul_one(a, *f)
                row[j] = a
        self.denom = denom
        return self.rows, denpoly(l, K, mixed) * denom


def lifted(l, K, mixed, table=None):
    """Common positive denominator c Q_K(D) throughout."""
    if isinstance(table, LiftedLevels):
        return table.advance(l, K, mixed)
    T = coefficients(l, K, mixed) if table is None else table[: K + 1]
    require(len(T) == K + 1)
    denom = lcm(*(c for row in T for A, c in row.values()))
    s = []
    for n, row in enumerate(T):
        item = {}
        for j, (A, c) in row.items():
            a = A * (denom // c)
            for i in range(n + 1, K + 1):
                for f in factors(l, i, mixed):
                    a = mul_one(a, *f)
            item[j] = a
        s.append(item)
    return s, denpoly(l, K, mixed) * denom


def moments(l, K, N, mixed):
    """Exact numerator U for sum r*^n B_nj (D+n)^a [j(j+1)]^b,
    split by j parity when mixed. Axes sqrt2-component, parity, a/b, x-degree, D-degree.
    """
    S, den = lifted(l, K, mixed)
    d = len(den)
    U = zeros(2, 2 if mixed else 1, len(indices(N)), K + 1 if mixed else 1, d + N)
    ixs = {v: i for i, v in enumerate(indices(N))}
    A, B = 1, 0
    for n, row in enumerate(S):
        if row:
            P = (l + n) % 2 if mixed else 0
            t = [(j * (j + 1), m) for j, m in row.items()]
            for b in range(N // 2 + 1):
                Z = sum(m * (j**b) for j, m in t)
                for a in range(N - 2 * b + 1):
                    k = ixs[a, b]
                    U[0, P, k, : len(Z), : d + a] += A * Z
                    U[1, P, k, : len(Z), : d + a] += B * Z
                    if a < N - 2 * b:
                        Z = mul_one(Z, n, 1)
        A, B = 3 * A - 4 * B, 3 * B - 2 * A
    return U, den


def split_null(U, den):
    """Isolate the mixed scalar pole. For K>=2 exactly verify
    U/den = W/q + (1-4*x)^2 V / ((2D-1) q).
    Last two axes are x,D.
    """
    m = U.shape[-1] - 1
    require(2 <= m and len(den) <= m + 1)
    d = den * (1 << m)
    q = zeros(len(d) - 1)
    for i in reversed(range(len(q))):
        q[i] = d[i + 1] // 2
        require(2 * q[i] == d[i + 1])
        d[i] += q[i]
    require(d[0] == 0, "missing scalar pole")
    Z = U * (1 << m)
    W = zeros(*U.shape[:-1], m)
    for i in reversed(range(m)):
        w = Z[..., i + 1] // 2
        require((w * 2 == Z[..., i + 1]).all())
        W[..., i] = w
        Z[..., i] += w
    V = Z[..., :1].copy()
    for k in range(2):
        for j in range(1, V.shape[-2]):
            V[..., j, :] += 4 * V[..., j - 1, :]
        require((V[..., -1, :] == 0).all(), "null residue division")
        V = V[..., :-1, :]
    return W, q, V
