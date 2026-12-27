"""Numerical local test of the dimension and weight perturbation argument.
Uses finite radial polynomials and arbitrary positive starting weights.
Only the analytic proof in section 8 applies to the full infinite problem.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from radial import lifted
import mpmath as m

m.mp.dps = 60


def example(K):
    s = m.mpf("0.52")
    sp = 2 * s + 2
    dims = [sp + 4, sp + 6]
    weights = [m.mpf(1), m.mpf(".5")]
    terms, Z = lifted(2, K, False)
    X = [(j, sum(v[0] for v in t.values())) for j, t in enumerate(terms) if t]
    pts = [m.mpc(".24", ".18"), m.mpc("-.24", ".42")]

    def F(D):
        Y = [(j, m.polyval(p[::-1].tolist(), D)) for j, p in X]
        den = m.polyval(Z[::-1].tolist(), D)

        def leg(z):
            r = z / (1 + m.sqrt(1 - z)) ** 2
            return ((2 - 2 * z) ** (2 * s) * r**D / den) * sum(v * r**j for j, v in Y)

        out = []
        for z in pts:
            val = leg(z) - leg(1 - z)
            out.extend([val.real, val.imag])
        return m.matrix(out)

    u = [F(d) for d in dims]
    stress = F(3)

    def psi(x):
        return sum(
            (weights[j] * ((1 + x[j]) * F(d + x[j + 2]) - u[j]) for j, d in enumerate(dims)),
            m.matrix(4, 1),
        )

    h = m.mpf("1.e-20")
    J = m.matrix(4)
    for j in range(4):
        v = m.eye(4)[:, j] * h
        J[:, j] = (psi(v) - psi(-v)) / (2 * h)
    assert abs(m.det(J)) > m.mpf("1.e-28")
    t = m.mpf("1.e-16")
    x = m.matrix(4, 1)
    errs = []
    for i in range(8):
        err = t * stress + psi(x)
        errs.append(m.norm(err))
        x -= m.lu_solve(J, err)
    assert errs[-1] < m.mpf("1.e-49") and m.norm(x) < m.mpf(".001")
    print(
        "levels",
        K,
        "det",
        m.nstr(m.det(J), 6),
        "max change",
        m.nstr(max(map(abs, x)), 5),
        "residuals",
        *[m.nstr(e, 2) for e in errs[:4]],
        "last",
        m.nstr(errs[-1], 3),
    )


def wick():
    import math
    from itertools import product

    for k, l in product(range(1, 12), repeat=2):
        d = [p for p in range(min(k, l) + 1) if k + l - 2 * p == 2]
        if not d:
            assert abs(k - l) not in (0, 2)
            continue
        (p,) = d
        if k == l:
            assert math.comb(k, p) ** 2 * math.factorial(p) == k * math.factorial(k)
        else:
            assert sorted([k - p, l - p]) == [0, 2]
    print("two-particle Wick coefficients checked for k,l from 1 through 11")


if __name__ == "__main__":
    wick()
    for K in (10, 20, 40, 60):
        example(K)
