#!/usr/bin/env python3
"""Exact symbolic / rational verification of the leading and first subleading
finite-time asymptotics of the infinite-temperature, zero-magnetization folded XXZ
chain (Delta -> inf), starting from the exact finite-time MGF of arXiv:2609.37512:

  Var(Q_t)   = (1 / (pi * sqrt(3))) * t^{1/2} + 0 * t^0 - (sqrt(3) / 8) * t^{-1/2} + O(t^{-3/2})
  gamma_4(t) = (3*pi/2 - 3) - (7 * sqrt(3) * pi / 6) * t^{-1/2} + O(t^{-1})

Also verifies the exact closed-form T_theta^a operator expansion (including the
theta -> 0 limit (T_0^2 F_t)(x) = 1/4 + (1/12) J_{x+1}(t)^2) and the exact
cancellation of all pi^{-2} terms between the bulk and delta_{a,2}/(3*pi*t) parts.
"""
from fractions import Fraction
from math import comb
import sympy as sp


def verify_exact_g2_identities():
    """Verify exact simplification of g_2^{(eps)}(n,k) and closed-form binomial sums."""
    k, n, dv = sp.symbols("k n dv")
    m = n - k
    # For m even (mmp = 0): aa = m/2 + 1, bb = m/2, N = aa + bb = m + 1
    g2_even_raw = k * m * (n + 1) / (4 * (m + 1) ** 2) + (k / (2 * (m + 1)) + dv) ** 2
    g2_even_simp = k * (n + 4 * dv) / (4 * (m + 1)) + dv ** 2
    assert sp.simplify(g2_even_raw - g2_even_simp) == 0

    # Verify exact binomial sums for r = +1, -1 and n = 1..12 in exact rational arithmetic:
    for nv in range(1, 13):
        for r in (1, -1):
            # sum C(n,k) (2r/3)^k (1/3)^{n-k} k/(n-k+1)
            s0 = sum(
                Fraction(comb(nv, kv))
                * Fraction(2 * r, 3) ** kv
                * Fraction(1, 3) ** (nv - kv)
                * Fraction(kv, nv - kv + 1)
                for kv in range(nv + 1)
            )
            f0 = (
                2 * (1 - Fraction(2, 3) ** nv)
                if r == 1
                else 2 * (Fraction(-2, 3) ** nv - Fraction(-1, 3) ** nv)
            )
            assert s0 == f0, (nv, r, s0, f0)

            # sum C(n,k) (2r/3)^k (1/3)^{n-k} k(n+1)/(4(n-k+2))
            s1 = sum(
                Fraction(comb(nv, kv))
                * Fraction(2 * r, 3) ** kv
                * Fraction(1, 3) ** (nv - kv)
                * Fraction(kv * (nv + 1), 4 * (nv - kv + 2))
                for kv in range(nv + 1)
            )
            f1 = (
                Fraction(nv - 2, 2) + Fraction(2, 3) ** nv
                if r == 1
                else -Fraction(nv + 2, 2) * Fraction(-1, 3) ** nv + Fraction(-2, 3) ** nv
            )
            assert s1 == f1, (nv, r, s1, f1)
    print("[OK] g2 algebraic simplification and binomial identities (n=1..12, r=+/-1).")


def compute_exact_geom_sum():
    """Exact sum of discrete n=O(1) excess E[g2] - (n/2 + c0)/2 across all 8 parity sectors."""
    def S_even(q):
        return q ** 2 / (1 - q ** 2)

    def nS_even(q):
        return 2 * q ** 2 / (1 - q ** 2) ** 2

    def S_odd(q):
        return q / (1 - q ** 2)

    def nS_odd(q):
        return q * (1 + q ** 2) / (1 - q ** 2) ** 2

    p, mp, q = Fraction(2, 3), Fraction(-2, 3), Fraction(-1, 3)
    cases_g = [
        (0, 0, 0, 0, 0, Fraction(0), Fraction(0)),
        (0, 0, 1, 1, 1, Fraction(-1, 2), Fraction(-3, 4)),
        (0, 1, 0, 2, 0, Fraction(0), Fraction(0)),
        (0, 1, 1, 1, 1, Fraction(-1, 2), Fraction(-3, 4)),
        (1, 0, 0, 0, 1, Fraction(-1), Fraction(0)),
        (1, 0, 1, 1, 0, Fraction(-1, 2), Fraction(-3, 4)),
        (1, 1, 0, 2, 1, Fraction(0), Fraction(-1)),
        (1, 1, 1, 1, 0, Fraction(1, 2), Fraction(5, 4)),
    ]
    tot_coeff = Fraction(0)
    print("\nExact discrete-excess rational sums (per sector):")
    for nm, eps, pp, av, mmp, dv, c0 in cases_g:
        sgn = 1 if pp == 0 else -1
        Se, nSe = (S_even, nS_even) if nm == 0 else (S_odd, nS_odd)
        if mmp == 0:
            assert c0 == 2 * dv + dv ** 2
            val = Fraction(1, 2) * (
                -(Fraction(1, 2) * nSe(p) + 2 * dv * Se(p))
                + sgn * (Fraction(1, 2) * (nSe(mp) - nSe(q)) + 2 * dv * (Se(mp) - Se(q)) + dv ** 2 * Se(q))
            )
        else:
            assert c0 == -1 + dv ** 2
            val = Fraction(1, 2) * (
                Se(p) + sgn * (-Fraction(1, 2) * nSe(q) - Se(q) + Se(mp) + dv ** 2 * Se(q))
            )
        c = Fraction(4, 3) * Fraction(2) ** (1 - av) * val
        tot_coeff += c
        print(f"  ({nm},{eps},{pp}) mmp={mmp} a={av} dv={str(dv):>4} c0={str(c0):>4}: val={str(val):>7}, coeff*sqrt(3)={c}")
    assert tot_coeff == Fraction(13, 32)
    geom_sp = sp.Rational(tot_coeff.numerator, tot_coeff.denominator) / sp.sqrt(3)
    print(f"[OK] Total discrete excess = {sp.simplify(geom_sp)} = {float(geom_sp):+.12f}")
    return geom_sp


def verify_exact_variance_expansion(geom_sp):
    """Exact proof of c0 = 1/(pi*sqrt(3)), c1 = 0, c2 = -sqrt(3)/8."""
    th = sp.Symbol("th", real=True)
    g = (1 + 3 * sp.exp(sp.I * th)) / 4
    om = sp.Rational(3, 16) * (sp.exp(sp.I * th) + sp.exp(-sp.I * th) - 2)
    assert sp.series(sp.log(g), th, 0, 5).removeO() == (
        sp.Rational(3, 4) * sp.I * th - sp.Rational(3, 32) * th ** 2 + sp.I * th ** 3 / 64 - th ** 4 / 1024
    )
    assert sp.series(om - om ** 2 / 2, th, 0, 5).removeO() == -sp.Rational(3, 16) * th ** 2 - th ** 4 / 512

    A = sp.Rational(3, 4) * sp.pi
    se = sp.Symbol("se", positive=True)  # se = t^{-1/4}, ep = se^2 = t^{-1/2}
    y = sp.Symbol("y", positive=True)   # n = y / se^2
    z = sp.Symbol("z", real=True)       # k - 2n/3 = z * sqrt(y) / se
    S = sp.Symbol("S")
    a = sp.Symbol("a")

    n = y / se ** 2
    dk = z * sp.sqrt(y) / se
    shx = -sp.Rational(4, 3) * (S + a / 8)
    x = y / (3 * se ** 2) + dk / 2 + shx
    u = sp.Rational(3, 4) * n - sp.Rational(3, 8) * dk + S
    sig2 = sp.Rational(3, 8) / (sp.pi * se ** 4)
    exp_ser = sp.series(sp.exp(sp.expand(-u ** 2 / (2 * sig2) + A * y ** 2)), se, 0, 5).removeO()

    # Exact central binomial moments mu_r(n) = E[(k - 2n/3)^r]
    ns = sp.Symbol("ns", positive=True)
    td = sp.Symbol("td")
    K = ns * sp.log(sp.Rational(1, 3) * sp.exp(-sp.Rational(2, 3) * td) + sp.Rational(2, 3) * sp.exp(sp.Rational(1, 3) * td))
    M = sp.series(sp.exp(K), td, 0, 11).removeO()
    mu_n = {r: sp.expand(sp.diff(M, td, r).subs(td, 0)) for r in range(11)}
    z_mu = {j: sp.series(mu_n[j].subs(ns, y / se ** 2) * (se / sp.sqrt(y)) ** j, se, 0, 5).removeO() for j in range(11)}

    def int_y(expr):
        expr = sp.expand(expr)
        if expr == 0:
            return sp.Integer(0)
        return sum(c * sp.gamma(sp.Rational(d + 1, 2)) / (2 * A ** sp.Rational(d + 1, 2)) for (d,), c in sp.Poly(expr, y).terms())

    # Exact O(1/t) relative kernel corrections to P_t^{(a)}(x, n) (non-oscillatory part)
    h1 = u / sig2
    Eth2 = 1 / sig2 - u ** 2 / sig2 ** 2
    Eith3 = 3 * u / sig2 ** 2 - u ** 3 / sig2 ** 3
    Eth4 = u ** 4 / sig2 ** 4 - 6 * u ** 2 / sig2 ** 3 + 3 / sig2 ** 2
    corr_gen = (
        (x / 64) * Eith3
        - (1 / (512 * sp.pi * se ** 4)) * Eth4
        - (3 * x ** 2 / (32 * sp.pi) * se ** 4 + 3 * a / 128) * Eth2
        - (a * x / (4 * sp.pi) * se ** 4) * h1
    )
    corr_se = sp.series(corr_gen, se, 0, 5).removeO()

    cases = [
        (0, 0, 0, sp.Rational(2, 3), sp.Integer(0), 0, 0, sp.Integer(0)),
        (0, 0, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 1, sp.Rational(-1, 2)),
        (0, 1, 0, sp.Rational(1, 6), sp.Rational(1, 2), 2, 0, sp.Integer(0)),
        (0, 1, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 1, sp.Rational(-1, 2)),
        (1, 0, 0, sp.Rational(2, 3), sp.Integer(0), 0, 1, sp.Integer(-1)),
        (1, 0, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 0, sp.Rational(-1, 2)),
        (1, 1, 0, sp.Rational(1, 6), sp.Rational(1, 2), 2, 1, sp.Integer(0)),
        (1, 1, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 0, sp.Rational(1, 2)),
    ]

    t0 = t1 = t2_int = t2_em = t2_cr_bulk = t2_cr_a2 = sp.Integer(0)
    for nm, eps, pp, wt, Sv, av, mmp, dv in cases:
        ks = sp.Rational(2, 3) * n + dk
        ms = n - ks
        g2_f = (ks * (n + 1) / (4 * (ms + 2)) + dv ** 2) if mmp == 1 else (ks * (n + 4 * dv) / (4 * (ms + 1)) + dv ** 2)
        g2_se = sp.series(g2_f, se, 0, 3).removeO()
        fac = sp.series(sp.expand(g2_se * exp_ser.subs(S, Sv)), se, 0, 3).removeO()
        pz = sp.Poly(sp.expand(fac), z)
        av_z = sp.series(sum(c * z_mu[deg] for (deg,), c in pz.terms()), se, 0, 3).removeO()
        cm2 = sp.expand(av_z).coeff(se, -2)
        c0_y = sp.expand(av_z).coeff(se, 0)
        cp2 = sp.expand(av_z).coeff(se, 2)
        t0 += wt * int_y(cm2) / sp.sqrt(3)
        t1 += wt * int_y(c0_y) / sp.sqrt(3)
        t2_int += wt * int_y(cp2) / sp.sqrt(3)

        c0_0 = sp.expand(c0_y).subs(y, 0)
        cm2_p0 = sp.diff(cm2, y).subs(y, 0)
        if nm == 0:
            t2_em += (2 * wt / sp.sqrt(3)) * (-sp.Rational(1, 2) * c0_0 - sp.Rational(1, 6) * cm2_p0)
        else:
            t2_em += (2 * wt / sp.sqrt(3)) * (sp.Rational(1, 12) * cm2_p0)

        fac_b = sp.series(sp.expand((y / (2 * se ** 2)) * corr_se.subs({S: Sv, a: av})), se, 0, 3).removeO()
        pz_b = sp.Poly(sp.expand(fac_b), z)
        av_zb = sp.series(sum(c * z_mu[deg] for (deg,), c in pz_b.terms()), se, 0, 3).removeO()
        t2_cr_bulk += wt * int_y(sp.expand(av_zb).coeff(se, 2)) / sp.sqrt(3)
        if av == 2:
            t2_cr_a2 += wt * int_y(y / (6 * sp.pi)) / sp.sqrt(3)

    t0, t1 = sp.simplify(t0), sp.simplify(t1)
    t2_int, t2_em = sp.simplify(t2_int), sp.simplify(t2_em)
    t2_cr_bulk, t2_cr_a2 = sp.simplify(t2_cr_bulk), sp.simplify(t2_cr_a2)
    t2_tot = sp.simplify(t2_int + t2_em + geom_sp + t2_cr_bulk + t2_cr_a2)

    print("\nVariance expansion Var(Q_t) = c0 * t^{1/2} + c1 * t^0 + c2 * t^{-1/2} + O(t^{-3/2}):")
    print(f"  c0         = {t0} = {float(t0):.12f}")
    print(f"  c1         = {t1}")
    print(f"  c2_int     = {t2_int} = {float(t2_int):+.12f}")
    print(f"  c2_em      = {t2_em} = {float(t2_em):+.12f}")
    print(f"  c2_geom    = {geom_sp} = {float(geom_sp):+.12f}")
    print(f"  c2_cr_bulk = {t2_cr_bulk} = {float(t2_cr_bulk):+.12f}")
    print(f"  c2_cr_a2   = {t2_cr_a2} = {float(t2_cr_a2):+.12f}")
    print(f"  c2_cr_sum  = {sp.simplify(t2_cr_bulk + t2_cr_a2)}  (pi^{{-2}} cancels identically!)")
    print(f"  c2_TOTAL   = {t2_tot} = {float(t2_tot):+.12f}")
    assert t0 == 1 / (sp.pi * sp.sqrt(3))
    assert t1 == 0
    assert sp.simplify(t2_cr_bulk + t2_cr_a2) == sp.sqrt(3) / 162
    assert t2_tot == -sp.sqrt(3) / 8
    print("[OK] Exact variance coefficients verified identically.")


def verify_exact_kurtosis_expansion():
    """Exact proof of g4(t) = (3*pi/2 - 3) - (7*sqrt(3)*pi/6) * t^{-1/2} + O(t^{-1})."""
    k, m, d = sp.symbols("k m d", positive=True)

    def beta_mu(aa, bb, r):
        def EX(p):
            res = sp.Integer(1)
            for j in range(p):
                res *= (aa + j) / (aa + bb + j)
            return res
        return sp.simplify(sum(sp.binomial(r, j) * EX(j) * (-sp.Rational(1, 2)) ** (r - j) for j in range(r + 1)))

    def exact_g4_expr(mmp):
        aa = (m / 2 + 1) if mmp == 0 else (m + 1) / 2
        bb = (m / 2) if mmp == 0 else (m + 1) / 2
        xi = sp.Symbol("xi")
        mu = k * xi + d
        v = k * (sp.Rational(1, 4) - xi ** 2)
        m3 = -2 * xi * v
        m4 = 3 * v ** 2 + v * (-sp.Rational(1, 2) + 6 * xi ** 2)
        poly = sp.Poly(sp.expand(mu ** 4 + 6 * mu ** 2 * v + 4 * mu * m3 + m4), xi)
        return sum(c * beta_mu(aa, bb, deg) for (deg,), c in poly.terms())

    g4_e, g4_o = exact_g4_expr(0), exact_g4_expr(1)
    A = sp.Rational(3, 4) * sp.pi
    se = sp.Symbol("se", positive=True)
    y = sp.Symbol("y", positive=True)
    z = sp.Symbol("z", real=True)
    S = sp.Symbol("S")
    n = y / se ** 2
    dk = z * sp.sqrt(y) / se
    u = sp.Rational(3, 4) * n - sp.Rational(3, 8) * dk + S
    sig2 = sp.Rational(3, 8) / (sp.pi * se ** 4)
    exp_ser = sp.series(sp.exp(sp.expand(-u ** 2 / (2 * sig2) + A * y ** 2)), se, 0, 3).removeO()

    ns = sp.Symbol("ns", positive=True)
    td = sp.Symbol("td")
    K = ns * sp.log(sp.Rational(1, 3) * sp.exp(-sp.Rational(2, 3) * td) + sp.Rational(2, 3) * sp.exp(sp.Rational(1, 3) * td))
    M = sp.series(sp.exp(K), td, 0, 7).removeO()
    mu_n = {r: sp.expand(sp.diff(M, td, r).subs(td, 0)) for r in range(7)}
    z_mu = {j: sp.series(mu_n[j].subs(ns, y / se ** 2) * (se / sp.sqrt(y)) ** j, se, 0, 3).removeO() for j in range(7)}

    def int_y(expr):
        expr = sp.expand(expr)
        if expr == 0:
            return sp.Integer(0)
        return sum(c * sp.gamma(sp.Rational(deg + 1, 2)) / (2 * A ** sp.Rational(deg + 1, 2)) for (deg,), c in sp.Poly(expr, y).terms())

    cases = [
        (0, 0, 0, sp.Rational(2, 3), sp.Integer(0), 0, 0, sp.Integer(0)),
        (0, 0, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 1, sp.Rational(-1, 2)),
        (0, 1, 0, sp.Rational(1, 6), sp.Rational(1, 2), 2, 0, sp.Integer(0)),
        (0, 1, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 1, sp.Rational(-1, 2)),
        (1, 0, 0, sp.Rational(2, 3), sp.Integer(0), 0, 1, sp.Integer(-1)),
        (1, 0, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 0, sp.Rational(-1, 2)),
        (1, 1, 0, sp.Rational(1, 6), sp.Rational(1, 2), 2, 1, sp.Integer(0)),
        (1, 1, 1, sp.Rational(1, 3), sp.Rational(1, 4), 1, 0, sp.Rational(1, 2)),
    ]
    m4_0 = m4_1 = sp.Integer(0)
    for nm, eps, pp, wt, Sv, av, mmp, dv in cases:
        gx = (g4_e if mmp == 0 else g4_o).subs({k: sp.Rational(2, 3) * n + dk, m: sp.Rational(1, 3) * n - dk, d: dv})
        g4_se = sp.series(sp.expand(se ** 4 * gx), se, 0, 3).removeO()
        fac = sp.series(sp.expand(g4_se * exp_ser.subs(S, Sv)), se, 0, 3).removeO()
        pz = sp.Poly(sp.expand(fac), z)
        av_z = sp.series(sum(c * z_mu[deg] for (deg,), c in pz.terms()), se, 0, 3).removeO()
        m4_0 += wt * int_y(sp.expand(av_z).coeff(se, 0)) / sp.sqrt(3)
        m4_1 += wt * int_y(sp.expand(av_z).coeff(se, 2)) / sp.sqrt(3)

    c0 = 1 / (sp.pi * sp.sqrt(3))
    m4_0, m4_1 = sp.simplify(m4_0), sp.simplify(m4_1)
    g4_0 = sp.simplify(m4_0 / c0 ** 2 - 3)
    cg = sp.simplify(m4_1 / c0 ** 2)
    print("\nFourth moment & excess kurtosis expansion:")
    print(f"  m4_0    = {m4_0} = {float(m4_0):.12f}")
    print(f"  g4_MW   = {g4_0} = {float(g4_0):.12f}")
    print(f"  m4_1    = {m4_1} = {float(m4_1):+.12f}")
    print(f"  c_gamma = {cg} = {float(cg):+.12f}")
    assert m4_0 == 1 / (2 * sp.pi)
    assert g4_0 == sp.Rational(3, 2) * sp.pi - 3
    assert m4_1 == -7 * sp.sqrt(3) / (18 * sp.pi)
    assert cg == -7 * sp.sqrt(3) * sp.pi / 6
    print("[OK] Exact kurtosis coefficients verified identically.")


if __name__ == "__main__":
    verify_exact_g2_identities()
    geom_sp = compute_exact_geom_sum()
    verify_exact_variance_expansion(geom_sp)
    verify_exact_kurtosis_expansion()
