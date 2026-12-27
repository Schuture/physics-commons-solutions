#!/usr/bin/env python3
"""Exact arithmetic for Theorem 2 of PC-011173.

Check the APPT sum of squares for Tran's Proposition 4.3 family and the
purity comparisons against the known inner-polytope maximum, including
both multiplicity parities, the dimension counts and the stated limits.
"""

from fractions import Fraction

import sympy as sp

if not __debug__:
    raise RuntimeError("verification requires assertions enabled (run without -O)")


def levels(m, t):
    """Three unnormalized eigenvalues in decreasing order for t > 1."""
    C = t + Fraction(1, 2) * (m - 3)
    B = C + 1
    A = 3 * C - (m - 2) / t
    return A, B, C


def moments(m, n, h, t):
    """First and second unnormalized power sums, for Fraction or SymPy inputs."""
    d = m * n
    A, B, C = levels(m, t)
    S = A + (h - 1) * B + (d - h) * C
    W = A**2 + (h - 1) * B**2 + (d - h) * C**2
    return S, W


def prop43_F(m, n, h, t):
    """Exact rational purity, enforcing the hypotheses for an actual spectrum."""
    assert type(m) is int and type(n) is int and type(h) is int
    assert n >= m >= 3 and m * (m - 1) // 2 <= h <= m * n - m * (m + 1) // 2
    assert isinstance(t, (int, Fraction)) and t > 1
    S, W = moments(m, n, h, Fraction(t))
    assert S > 0 and type(W) is Fraction
    return W / S**2


def inner_max_exact(m, n):
    d = m * n
    one = Fraction(d + 8, (d + 2) ** 2)
    i = ((m - 1) * n + 1) // 2
    cen = Fraction((m - 1) ** 2 * d + 4 * m * i, ((m - 1) * d + 2 * i) ** 2)
    N = (m * m - 1) * n
    correction = Fraction(((m - 1) * n) % 2, (N + 1) ** 2)
    assert cen == Fraction(m, N) * (1 - correction)
    return (one, "one") if one >= cen else (cen, "cen")


def positive_coefficients(expr, x, x0):
    """Return coefficients, largest degree first, after x = x0 + v."""
    v = sp.Symbol("v")
    p = sp.Poly(expr.subs(x, x0 + v), v, domain=sp.QQ)
    coeffs = p.all_coeffs()
    assert all(c > 0 for c in coeffs), (expr, coeffs)
    return coeffs


def check_membership():
    """Check the squared terms in the minimum over unitary conjugations."""
    m, t, u, v, z, R = sp.symbols("m t u v z R")
    k = m - 2
    A, B, C = levels(m, t)
    assert sp.cancel(A - B - (t - 1) * (2 + k / t)) == 0
    assert sp.expand(B - C) == 1
    assert sp.cancel(A + k * B - (m + 1) * C - k * (t - 1) / t) == 0
    # R = sum of squared deviations from the mean z of the last k x_i.
    norm_sq = (u + v) ** 2 + (u - v) ** 2 + k * z**2 + R
    pair_sum = ((2 * u + k * z) ** 2 - norm_sq) / 2
    minimum = C * norm_sq - pair_sum - (A - B) * (u + v) * (u - v)
    squares = k * (u - t * z) ** 2 / t + (A + C) * v**2 + (C + sp.Rational(1, 2)) * R
    assert sp.cancel(minimum - squares) == 0
    print("APPT sum of squares and inner-polytope violation identities checked.")


def check_squares():
    m, u = sp.symbols("m u")
    d, h = m**2, m * (m - 1) / 2
    assert sp.expand(d - m * (m + 1) / 2 - h) == 0
    one = (d + 8) / (d + 2) ** 2
    assert sp.cancel(one - 1 / (d - 1) - 3 * (d - 4) / ((d - 1) * (d + 2) ** 2)) == 0

    # The sign of P_one - F at t = 1+u is the sign of R_m(u).
    t = 1 + u
    S, W = moments(m, m, h, t)
    a = 24 * (m**2 + 2)
    b = -(m**4) + 27 * m**3 + 18 * m**2 + 48 * m + 16
    c = 6 * m**2 * (m + 1) * (m + 2)
    e = 3 * m**2 * (m - 1) * (m + 2)
    R = a * u**3 + b * u**2 + c * u + e
    assert sp.cancel(4 * t**2 * ((d + 8) * S**2 - (d + 2) ** 2 * W) - (m - 2) * (m + 1) * R) == 0

    # For each m, e + u*(a*u^2+b*u+c) is strictly positive for every u >= 0.
    # No floating root classification and no sampling of t.
    for k in range(3, 53):
        A, B, C, E = (int(f.subs(m, k)) for f in (a, b, c, e))
        assert min(A, C, E) > 0 and (B >= 0 or B * B < 4 * A * C), k
    assert 576 * (1 + Fraction(3, 52)) - (25 - Fraction(18, 52)) ** 2 == Fraction(959, 676)
    print("Squares m=3..52: R_m(u)>0 for all u>=0 in all 50 dimensions.")
    deficit = inner_max_exact(52, 52)[0] - prop43_F(52, 52, 1326, 28)
    assert deficit > 0
    print(f"m=n=52, h=1326, t=28: P_one - F = {deficit}")

    for t0 in ((m + 3) / 2, m / 2):
        coeffs = positive_coefficients(-4 * R.subs(u, t0 - 1), m, 53)
        print(f"Square t={t0}, coefficients of -4 R_(53+v)(t-1): {coeffs}")


def check_band():
    m, n, eps = sp.symbols("m n eps")
    d = m * n
    h = d / 2 - eps
    S, W = moments(m, n, h, sp.Integer(2))
    N = (m**2 - 1) * n
    Q = (
        -m * (4 * m + 5) * n**2
        + (m + 2) * (m**3 + 4 * m**2 - 3 * m - 8 + 4 * eps) * n
        - m * (m + 2 - 2 * eps) ** 2
    )
    assert sp.expand(2 * S - ((m + 2) * (m * n + 1) - 2 * eps)) == 0
    assert sp.expand(4 * (N * W - m * S**2) - Q) == 0
    assert sp.Poly(Q, n).degree() == 2
    assert sp.expand(Q.coeff(n, 2) + m * (4 * m + 5)) == 0

    Q0 = Q.subs(eps, 0)
    assert sp.expand(Q - Q0 - 4 * eps * ((m + 2) * n + m * (m + 2 - eps))) == 0
    for endpoint in (4 * m, m**2 / 4):
        coeffs = positive_coefficients(16 * Q0.subs(n, endpoint), m, 16)
        print(f"n={endpoint}, coefficients of 16 Q_(16+v,0): {coeffs}")
        positive_coefficients(16 * Q.subs({eps: sp.Rational(1, 2), n: endpoint}), m, 16)

    # Compare the two inner-polytope candidates even when (m-1)*n is odd.
    q = m * n**2 - 4 * (m**2 - 2) * n + 4 * m
    assert sp.expand(m * (d + 2) ** 2 - N * (d + 8) - q) == 0
    assert sp.expand(q.subs(n, 4 * m)) == 36 * m
    assert sp.expand(sp.diff(q, n).subs(n, 4 * m)) == 4 * m**2 + 8
    print("Concavity and endpoint signs checked for both parities, m>=16.")

    # Leading term in the numerator Q when n = c m^2.
    c = sp.Symbol("c")
    coeff = sp.Poly(Q.subs(n, c * m**2), m).coeff_monomial(m**6)
    assert sp.expand(coeff - c * (1 - 4 * c)) == 0
    assert sp.Poly(Q.subs(n, c * m**2), m).degree() == 6
    print(f"Coefficient of m^6 in Q at n=c*m^2: {sp.factor(coeff)}")


def check_overlap():
    """Count the published dimension ranges, then check our own witnesses."""
    # H. C. Jung, Zenodo 24733683, 2 December 2026, public abstract.
    jung = {(m, n) for m in range(14, 36) for n in range(4 * m - 2, (m * m + 2 * m) // 4 + 1)}
    band35 = {(m, n) for m in range(16, 36) for n in range(4 * m, m * m // 4 + 1)}
    assert len(jung) == 1694 and len(band35) == 1395
    assert band35 <= jung
    tran = {(m, n) for m in range(14, 36) for n in (4 * m - 2, 4 * m)}
    assert len(jung & tran) == 44 and len(band35 & tran) == 20
    print(f"Jung window: {len(jung)} pairs. Band through m=35: {len(band35)} pairs.")
    print(
        f"Intersection: {len(jung & band35)}. Band pairs outside this window through m=35: {len(band35 - jung)}."
    )
    print(f"Tran's Theorem B covers {len(tran & jung)} window pairs, {len(tran & band35)} in the band.")
    for m, n in sorted(band35):
        F = prop43_F(m, n, m * n // 2, 2)
        best, branch = inner_max_exact(m, n)
        assert branch == "cen" and F > Fraction(m, (m * m - 1) * n) >= best, (m, n)
    print(f"Verified t=2, h=floor(mn/2) on all {len(band35)} shared pairs.")


def check_linear_limit():
    # For an admissible sequence with n=alpha*m, d even and alpha>1.
    m, alpha, gamma = sp.symbols("m alpha gamma", positive=True)
    d = alpha * m**2
    S, W = moments(m, alpha * m, d / 2, gamma * m)
    limit = sp.limit(sp.cancel(m**2 * (d * W - S**2) / S**2), m, sp.oo)
    expected = 4 / alpha + 1 / (1 + 2 * gamma) ** 2
    assert sp.cancel(limit - expected) == 0
    assert sp.cancel(sp.limit(limit, gamma, 0, "+") - 1 - 4 / alpha) == 0
    print("Linear scaling: 4/alpha + 1/(1+2*gamma)^2, then 1 + 4/alpha.")


def check_exact_witnesses():
    for m, n, h, t in [
        (10, 38, 147, Fraction(7, 2)),
        (10, 39, 155, Fraction(7, 2)),
        (10, 40, 160, Fraction(7, 2)),
        (11, 40, 144, Fraction(13, 2)),
        (36, 145, 2610, 2),
        (53, 53, 1378, 28),
        (53, 53, 1378, Fraction(53, 2)),
        (80, 80, 3160, 40),
        (80, 1600, 64000, 2),
        (100, 100, 4950, 50),
        (100, 2000, 100000, 2),
        (100, 2400, 120000, 2),
        (100, 2500, 125000, 2),
    ]:
        F = prop43_F(m, n, h, t)
        best, branch = inner_max_exact(m, n)
        assert F > best, (m, n, h, t)
        print(f"({m},{n}), h={h}, t={t}, F - P_{branch} = {F - best}")


if __name__ == "__main__":
    check_membership()
    check_squares()
    check_band()
    check_overlap()
    check_linear_limit()
    check_exact_witnesses()
    print("All Theorem 2 checks passed.")
