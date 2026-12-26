"""Ball-arithmetic checks for the stated 2D dipole-power family only.

The dual check rebuilds the reduced field problem, eliminates a sparse
Hermitian matrix and returns an outward upper endpoint. The lower check
uses a separate full-grid Green solve and polarization moments. No solver
residual, binary design or computed optimum is trusted by either check.
"""

import math

import numpy as np
from flint import acb, acb_mat, arb, ctx

BITS = 192


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def endpoint(x, upper):
    """Return a binary64 outside a real ball, checking the conversion."""
    f = math.nextafter(
        float(x.upper() if upper else x.lower()), math.inf if upper else -math.inf
    )
    require(math.isfinite(f) and (arb(f) >= x if upper else arb(f) <= x), "endpoint conversion")
    return f


def set_context():
    ctx.prec = BITS
    ctx.threads = 1


def field_order(N):
    """Two-layer recursive separators, with the entire rim last."""

    def cut(x, y):
        if not x or not y:
            return []
        if len(x) < len(y):
            return [(j, i) for i, j in cut(y, x)]
        if len(x) <= 4:
            return [(i, j) for i in x for j in y]
        a = (len(x) - 2) // 2
        return cut(x[:a], y) + cut(x[a + 2 :], y) + [(i, j) for i in x[a : a + 2] for j in y]

    interior = range(1, N - 1)
    rim = [i for i in range(N * N) if i // N in (0, N - 1) or i % N in (0, N - 1)]
    return [i * N + j for i, j in cut(interior, interior)] + rim


class FieldData:
    """Build verified shell Schur data and the normalization in O(N^2) space."""

    def __init__(self, N):
        set_context()
        require(isinstance(N, int) and N >= 2, "unsupported side")
        self.N = N
        m, L = N * N, N + 6
        k2 = (arb.pi() / 5) ** 2
        self.s = k2 * acb(4, arb(1) / 5)

        def diag(x, y):
            a = max(0, 2 - x, 2 - y, x - (L - 3), y - (L - 3))
            return acb(4 - k2, -k2 * a * a / 2)

        # Complex symmetric elimination on the augmented background
        # matrix [L_bg, -xi; -xi^T, 0]. Shell first, source scalar last.
        D = [(3 + i // N, 3 + i % N) for i in range(m)]
        design = set(D)
        Q = [divmod(i, L) for i in field_order(L) if divmod(i, L) not in design]
        order = field_order(N)
        index = {p: i for i, p in enumerate(Q + [D[j] for j in order])}
        n, q = L * L, len(Q)
        W = [dict() for _ in range(n + 1)]
        for (x, y), i in index.items():
            W[i][i] = diag(x, y)
            for w in ((x - 1, y), (x, y - 1)):
                if w in index:
                    j = index[w]
                    W[min(i, j)][max(i, j)] = acb(-1)
        W[index[2, L // 2]][n] = acb(-1)
        W[n][n] = acb(0)

        def eliminate(k):
            row = W[k]
            pivot = row.pop(k)
            require(abs(pivot) > 0, f"background pivot {k}")
            entries = sorted(row.items())
            for position, (i, z) in enumerate(entries):
                x = z / pivot
                u = W[i]
                for j, w in entries[position:]:
                    u[j] = u.get(j, 0) - x * w
            row.clear()

        for k in range(q):
            eliminate(k)
        # Reduced block [A, -b; -b^T, -a]. Restore natural design indexing.
        a = -W[n][n]
        self.rows = [dict() for _ in range(m)]
        for k in range(q, n):
            i = order[k - q]
            for j, z in W[k].items():
                if j == n:
                    self.rows[i][m] = z
                else:
                    t = order[j - q]
                    self.rows[i][t] = self.rows[t][i] = z
        for k in range(q, n):
            eliminate(k)
        self.P = -W[n][n].imag
        require(self.P > 0, "vacuum power")
        self.f0 = a.imag / self.P
        self.c = {
            i: -acb(0, 1) * row[m].conjugate() / self.P
            for i, row in enumerate(self.rows)
            if m in row
        }

    def bound(self, y):
        """Check H(y)>0 and round up the negative final Schur pivot at U=0."""
        y = np.asarray(y, dtype=float)
        N = self.N
        m = N * N
        require(y.shape == (2 * m,) and np.all(np.isfinite(y)), "dual witness")
        order = field_order(N) + [m]
        require(sorted(order) == list(range(m + 1)), "permutation")
        inv = {j: i for i, j in enumerate(order)}
        # Upper-triangle dictionaries in elimination order.
        M = [dict() for _ in order]
        M[m][m] = acb(-self.f0)
        for j, c in self.c.items():
            M[inv[j]][m] = -c / 2
        for i, row in enumerate(self.rows):
            d = acb(float(y[i]), -float(y[m + i]))
            r = sorted((inv[j], z) for j, z in row.items())
            # Herm(d a^H (a - s e_i)) = Re(d) a^H a - Herm(d s a^H e_i).
            for t, (a, za) in enumerate(r):
                v = d.real * za.conjugate()
                R = M[a]
                for b, zb in r[t:]:
                    R[b] = R.get(b, 0) + v * zb
                w = d * self.s * za.conjugate() / 2
                p = inv[i]
                if a <= p:
                    R[p] = R[p] - (2 * w.real if a == p else w)
                else:
                    M[p][a] = M[p][a] - w.conjugate()
        minp = math.inf
        nz = 0
        for k in range(m):
            R = M[k]
            pivot = R.pop(k)
            require(pivot.imag.contains(0) and pivot.real > 0, f"dual pivot {k}")
            minp = min(minp, endpoint(pivot.real, False))
            col = sorted(R.items())
            nz += 1 + len(col)
            for i, (a, z) in enumerate(col):
                h = z.conjugate() / pivot.real
                S = M[a]
                for b, w in col[i:]:
                    S[b] = S.get(b, 0) - h * w
            R.clear()
        last = M[m][m]
        require(last.imag.contains(0), "non-real pivot")
        upper = endpoint(-last.real, True)
        require(last.real + arb(upper) > 0, "final slack")
        return dict(
            upper=upper,
            min_pivot=minp,
            augmented_nnz=nz + 1,
            P_vac_lower=endpoint(self.P, False),
            bits=ctx.prec,
        )


def as_ball(a):
    a = np.asarray(a)
    return acb_mat(a.shape[0], a.shape[1], [acb(complex(z)) for z in a.flat])


def positive_by_congruence(H):
    """Certify H>0 by a ball check of strict diagonal dominance after whitening."""
    import scipy.linalg as la

    n = H.nrows()
    approx = np.array([[complex(H[i, j]) for j in range(n)] for i in range(n)])
    C = la.cholesky((approx + approx.conj().T) / 2, lower=True)
    W = as_ball(la.solve_triangular(C, np.eye(n), lower=True))
    M = W * H * W.conjugate().transpose()
    margins = []
    for i in range(n):
        v = M[i, i].real - sum(abs(M[i, j]) for j in range(n) if i != j)
        require(M[i, i].imag.contains(0) and v > 0, f"primal congruence row {i}")
        margins.append(endpoint(v, False))
    return min(margins)


def lower_bound(N, T):
    """Check a Hermitian polarization second moment T with exact recovered mean."""
    set_context()
    T = np.asarray(T)
    m, L = N * N, N + 6
    n = L * L
    require(
        T.shape == (m, m) and np.all(np.isfinite(T)) and np.array_equal(T, T.conj().T),
        "moment must be finite Hermitian",
    )
    k2 = (arb.pi() * 2 / 10) ** 2
    s = k2 * acb(4, arb(1) / 5)
    # Full-grid Green solve, independent of the complex symmetric shell solve.
    B = acb_mat(n, n)
    for i in range(n):
        u, v = divmod(i, L)
        d = max(0, 2 - min(u, v, L - 1 - u, L - 1 - v))
        B[i, i] = 4 - k2 * (1 + acb(0, 2) * (arb(d) / 2) ** 2)
        if u:
            B[i, i - L] = B[i - L, i] = -1
        if v:
            B[i, i - 1] = B[i - 1, i] = -1
    design = [(3 + i // N) * L + 3 + i % N for i in range(m)]
    src = 2 * L + L // 2
    rhs = acb_mat(n, m + 1)
    for i, k in enumerate(design + [src]):
        rhs[k, i] = 1
    G = B.solve(rhs)
    P = G[src, m].imag
    require(P > 0, "vacuum normalization")
    # diag((I-s G_DD)T)_i = s E_vac,i conj(mean_i), exactly.
    T = as_ball(T)
    mean = acb_mat(m, 1)
    for i, k in enumerate(design):
        h = s * G[k, m]
        require(abs(h) > 0, f"zero design excitation {i}")
        a = T[i, i] - s * sum(G[k, j] * T[j, i] for j in range(m))
        mean[i, 0] = (a / h).conjugate()
    margin = positive_by_congruence(T - mean * mean.conjugate().transpose())
    obj = 1 + sum(G[src, j] * mean[j, 0] for j in range(m)).imag / P
    lo = endpoint(obj, False)
    return dict(lower=max(1.0, lo), moment_lower=lo, congruence_margin=margin, bits=ctx.prec)
