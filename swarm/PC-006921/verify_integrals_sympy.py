#!/usr/bin/env python3
"""Exact algebra checks and a direct quadrature test for Sec. 3.

The symbol L stands for log(w / Lambda) with 0 < w < Lambda.
This script does not require any greybody data.
"""

import math

import sympy as sp
from scipy.integrate import quad

x, w, lam, c, v = sp.symbols("x w Lambda c v", positive=True)
y, L = sp.symbols("y L", real=True)


def zero(expr):
    remainder = sp.simplify(expr)
    if remainder != 0:
        raise AssertionError(remainder)


def branch_pv(p, positive):
    """Integrate p(y,w)/(y-w) on one side via polynomial division.

    The real primitive of the pole is log|y-w|. A symmetric hole around
    w cancels the two log(hole radius) terms on the positive interval.
    """
    q, r = sp.div(sp.expand(p), y - w, y)
    zero(q * (y - w) + r - p)
    if r.has(y):
        raise AssertionError("Remainder depends on y")
    if positive:
        return sp.integrate(q, (y, 0, lam)) + r * (sp.log(1 - w / lam) - L)
    return sp.integrate(q, (y, -lam, 0)) + r * (L - sp.log(1 + w / lam))


def pv(p_plus, p_minus):
    return sp.expand(branch_pv(p_plus, True) + branch_pv(p_minus, False))


def coeffs(expr):
    log_part = sp.expand(expr).coeff(L)
    return tuple(log_part.coeff(w, k) for k in range(3))


def test_fixed_and_external_jumps():
    # Reflection exchanges the sides and reverses the slope in W_u(-y).
    eta = sp.symbols("eta")
    sp0, sn0, up0, un0 = sp.symbols("S_p S_n U_p U_n")
    sp1, sn1, up1, un1 = sp.symbols("Sp_p Sp_n Up_p Up_n")
    right = sp0 + sp1 * y - eta * (un0 - un1 * y)
    left = sn0 + sn1 * y - eta * (up0 - up1 * y)
    first, second, _ = coeffs(pv(right, left))
    zero(first + (sp0 - sn0) + eta * (up0 - un0))
    zero(second + (sp1 - sn1) - eta * (up1 - un1))

    ap, am, bp, bm, dp, dm = sp.symbols("A_p A_m B_p B_m D_p D_m")
    cp, cm, ep, em, gp, gm = sp.symbols("C_p C_m E_p E_m G_p G_m")
    p = ap + bp * y + dp * y**2
    n = am + bm * y + dm * y**2
    fixed = pv(p, n)
    expected = (am - ap, bm - bp, dm - dp)
    for got, want in zip(coeffs(fixed), expected):
        zero(got - want)
    print("fixed f, coefficients of L, w L, w^2 L:", coeffs(fixed))

    # The external w and spectral coordinate y must first be independent.
    p += cp * w + ep * w * y + gp * w**2
    n += cm * w + em * w * y + gm * w**2
    external = pv(p, n)
    zero(external.coeff(L) + (p - n).subs(y, w))
    a0, a1, a2 = coeffs(external)
    zero(a0 - (am - ap))
    zero(a1 - (bm - bp + cm - cp))
    zero(a2 - (dm - dp + em - ep + gm - gp))
    print("analytic f(y,w), coefficients of L, w L:", (a0, a1))

    # For a positive-axis integer-spin model f_-(y) = -W_u(-y).
    examples = [
        ("fixed equal constants", c, -c, (-2 * c, 0, 0)),
        ("direct linear only", c * y, 0, (0, -c, 0)),
        ("equal linear", c * y, c * y, (0, 0, 0)),
        ("equal frozen c*w", c * w, -c * w, (0, -2 * c, 0)),
        (
            "equal quadratic correction",
            c * y + dp * y**2,
            c * y - dp * y**2,
            (0, 0, -2 * dp),
        ),
        ("external and slope jumps cancel", c * (y - w), 0, (0, 0, 0)),
    ]
    for name, p, n, expected in examples:
        got = coeffs(pv(p, n))
        for a, b in zip(got, expected):
            zero(a - b)
        print(f"{name}: {got}")
    zero(pv(c * w, -c * w) - w * pv(c, -c))
    zero(pv(c * y, c * y) - c * (2 * lam + w * (sp.log(1 - w / lam) - sp.log(1 + w / lam))))
    zero(pv(c * y, 0) - c * (lam + w * (sp.log(1 - w / lam) - L)))


def test_direct_channels():
    """Numerically test the four PVs in Sec. 3.1 in the mass variable.

    Only the direct integral needs the Cauchy principal value rule.
    The crossed denominator is positive throughout the test interval.
    """
    errors = [0.0] * 4
    tol = dict(epsabs=1e-12, epsrel=1e-12)
    for norm, cutoff in [(0.7, 3.75), (1.0, 10.0)]:
        for ratio in (1e-4, 1 / 7, 0.5, 0.8):
            freq = cutoff * ratio
            log_w = math.log(ratio)
            base = norm * (math.log1p(-(ratio**2)) - 2 * log_w)
            direct = norm * (cutoff + freq * (math.log1p(-ratio) - log_w))
            pair = norm * (2 * cutoff + freq * (math.log1p(-ratio) - math.log1p(ratio)))
            cases = [
                (lambda t: norm, lambda t: norm, base),
                (lambda t: norm * t, lambda t: 0.0, direct),
                (lambda t: norm * t, lambda t: norm * t, pair),
                (lambda t: norm * freq, lambda t: norm * freq, freq * base),
            ]
            for j, (s_weight, u_weight, target) in enumerate(cases):
                value = quad(s_weight, 0, cutoff, weight="cauchy", wvar=freq, **tol)[0]
                value += quad(lambda t: u_weight(t) / (t + freq), 0, cutoff, **tol)[0]
                error = abs(value - target)
                if not error < 5e-11:
                    raise AssertionError((j, norm, cutoff, freq, value, target))
                errors[j] = max(errors[j], error)
    print("Direct mass-channel PVs, max absolute errors:", *(f"{e:.3g}" for e in errors))


def test_static_pair():
    # Pairing at imaginary argument before taking the static limit.
    spx, upx, snx, unx = sp.symbols("S_pos U_pos S_neg U_neg", real=True)
    F = spx + upx - snx - unx
    Q = spx / (x - sp.I * v) + upx / (x + sp.I * v) + snx / (-x - sp.I * v) + unx / (-x + sp.I * v)
    zero(sp.re(Q) - x * F / (x**2 + v**2))
    zero(sp.re(Q).subs(v, 0) - F / x)
    zero((spx - unx) - (snx - upx) - F)
    print("pairing kernel: x*(S_pos+U_pos-S_neg-U_neg)/(x^2+v^2)")


def test_examples():
    a1, a2, beta = sp.symbols("a1 a2 beta", real=True)
    t = sp.symbols("t", positive=True)
    moments = [sp.integrate(t**i * sp.exp(-(t**2)), (t, 0, sp.oo)) for i in range(3)]
    g = sp.exp(-(x**2) / lam**2)
    zero(c * (1 - 2 * x**2 / lam**2) * g - sp.diff(c * x * g, x))
    zero(sp.limit(x * g, x, sp.oo))
    static = 2 * c * lam * (moments[0] + a1 * lam * moments[1] - a2 * lam**2 * moments[2])
    sol = sp.solve(static, a2)[0]
    zero(sol - 2 / lam**2 - 2 * a1 / (sp.sqrt(sp.pi) * lam))
    zero(static.subs(a2, sol))
    print("signed Gaussian, zero moment for a2 =", sol)

    # Half-integer finite part after t=x/Lambda. Integrate by parts.
    boundary = (1 - sp.exp(-(t**2))) / t
    zero(sp.limit(boundary, t, 0, dir="+"))
    zero(sp.limit(boundary, t, sp.oo))
    integrand = ((1 + beta * t**2) * sp.exp(-(t**2)) - 1) / t**2
    zero(integrand - sp.diff(boundary, t) - (beta - 2) * sp.exp(-(t**2)))
    coefficient = 2 * c / lam * (beta - 2) * moments[0]
    zero(coefficient.subs(beta, 2))
    print("half-integer real coefficient =", coefficient, "(zero for beta=2)")

    # Derivative model. Evaluate the integral on z=i v by partial fractions.
    z = sp.symbols("z")
    zero(2 * x * z**2 / (x**2 - z**2) - 2 * x**3 / (x**2 - z**2) + 2 * x)
    rho = c / (x * (1 + x**2 / lam**2))
    contact = sp.integrate(2 * x * rho, (x, 0, sp.oo))
    zero(contact - sp.pi * c * lam)
    pref = -2 * c * v**2 * lam**2 / (lam**2 - v**2)
    zero(-2 * x * v**2 * rho / (x**2 + v**2) - pref * (1 / (x**2 + v**2) - 1 / (x**2 + lam**2)))
    eucl = pref * (sp.pi / (2 * v) - sp.pi / (2 * lam))
    closed = -sp.pi * c * lam * z / (z + sp.I * lam)
    zero(eucl - closed.subs(z, sp.I * v))
    zero(sp.limit(eucl, v, lam) + sp.pi * c * lam / 2)
    zero(sp.re(closed.subs(z, -v)) + sp.pi * c * lam * v**2 / (lam**2 + v**2))
    print("derivative model, constant removed =", contact)

    # Power-law continuation vs. cutoff on the imaginary-frequency axis.
    alpha = sp.symbols("alpha")
    beta_integral = sp.pi * c * v ** (1 + alpha) / sp.sin(sp.pi * (3 + alpha) / 2)
    cutoff = sp.integrate(2 * c * x**2 / (x**2 + v**2), (x, 0, lam))
    zero(cutoff - 2 * c * (lam - v * sp.atan(lam / v)))
    zero(sp.limit(cutoff - 2 * c * lam, lam, sp.oo) - beta_integral.subs(alpha, 0))
    print("power-law value at alpha=0 equals cutoff result minus 2*c*Lambda in the limit")


if __name__ == "__main__":
    test_fixed_and_external_jumps()
    test_direct_channels()
    test_static_pair()
    test_examples()
    print("All spectral identities passed.")
