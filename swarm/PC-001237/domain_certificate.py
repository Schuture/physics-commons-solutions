#!/usr/bin/env python3
"""Exact algebra for the conditional exclusions in PC-001237.

Run separately with Python 3 and SymPy. This file uses neither the numerical
verification module nor its data. Symbols c, wp, gamma, vT, vL are strictly
positive. Static limits mean frequency first, then k -> 0 at fixed gamma.

Physical premises, justified in solution.md, sections 1, 2 and 3.4:
  (i) The comparison kinetic equation uses the indicated conserving moments.
 (ii) A compressible 3D metal has lim k^2 Delta_eps_L(0,k) > 0.
(iii) A bounded inverse permeability requires R(k)/k^2 bounded.
These are assumptions about the systems being tested, not conclusions of
a computer algebra calculation. A nonzero term proportional to k in R
contradicts (iii) on any 0 < k < k0. The vanishing limit in (ii)'s test
contradicts (ii) on the same interval. No use of large k is needed.

For the extrapolation we also check the positive-frequency loss, pole
decomposition and the first Routh column. With positive coefficients and
nonzero Routh entries the sign changes count roots with Re s > 0.
"""

import sympy as sp

c, wp, gamma, vT, vL, vF, k, w, xi = sp.symbols("c wp gamma vT vL vF k w xi", positive=True)
imag_unit = sp.I


def same(lhs, rhs):
    """Require a zero numerator after exact common-denominator reduction."""
    delta = sp.cancel(lhs - rhs)
    if delta != 0:
        raise AssertionError(f"Nonzero difference: {delta}")


def at_zero(expr, var):
    """Evaluate the finite rational limit after removing common factors."""
    num, den = sp.fraction(sp.cancel(expr))
    if den.subs(var, 0) == 0:
        raise AssertionError(f"Unremoved singularity: {expr}")
    return sp.cancel(num.subs(var, 0) / den.subs(var, 0))


def drude(freq):
    return -(wp**2) / (freq * (freq + imag_unit * gamma))


def tr(freq):
    return drude(freq) * (1 + imag_unit * vT * k / freq)


def longitudinal(freq):
    return drude(freq) / (1 + imag_unit * vL * k / freq)


def inside():
    # O1 and O2. h = vF k / (w + i gamma). The moments are finite and
    # 1/(1-ht) has a uniformly convergent series on -1 <= t <= 1 if |h|<1.
    t = sp.symbols("t", real=True)
    h = sp.symbols("h")
    series = sum((t * h) ** j for j in range(5))
    fT = sp.integrate(3 * (1 - t**2) * series / 4, (t, -1, 1))
    fL = -sp.integrate(h * t * series / 2, (t, -1, 1))
    same(fT, 1 + h**2 / 5 + 3 * h**4 / 35)
    same(fL, -(h**2) / 3 - h**4 / 5)
    norm_L = sp.cancel(-3 * fL / (h**2 * (1 + imag_unit * gamma * fL / w)))
    same(at_zero((norm_L - 1) / h**2, h), sp.Rational(3, 5) + imag_unit * gamma / (3 * w))
    for factor in (fT, norm_L):
        same(at_zero(sp.diff(factor, h), h), 0)
    same(at_zero(sp.diff(tr(w) / drude(w), k), k), imag_unit * vT / w)
    same(at_zero(sp.diff(longitudinal(w) / drude(w), k), k), -imag_unit * vL / w)

    # A strictly off-shell path w = lam vF k, 0 < lam << 1. The discarded
    # O(h^6) terms vanish even after division by k^2 or by w ~ k.
    lam = sp.symbols("lam", positive=True)
    ray = lam * vF * k
    # In terms of h = vF k/(w + i gamma), w = i gamma lam h/(1-lam h).
    w_ray = imag_unit * gamma * lam * h / (1 - lam * h)
    same(w_ray / (w_ray + imag_unit * gamma), lam * h)
    for factor in (fT, norm_L):
        same(at_zero(factor.subs(w, w_ray), h), 1)
    same(tr(ray) / drude(ray), 1 + imag_unit * vT / (lam * vF))
    same(longitudinal(ray) / drude(ray), 1 / (1 + imag_unit * vL / (lam * vF)))

    # The equilibrium Lindhard functions at z = k/(2 kF), 0 < z < 1.
    z = sp.symbols("z", positive=True)
    logarithm = sp.log((1 + z) / (1 - z))
    orbital = 3 * (1 + z**2) / 8 - 3 * (1 - z**2) ** 2 * logarithm / (16 * z)
    screening = sp.Rational(1, 2) + (1 - z**2) * logarithm / (4 * z)
    same(orbital.series(z, 0, 6).removeO(), z**2 - z**4 / 5)
    same(screening.series(z, 0, 4).removeO(), 1 - z**2 / 3)

    # O6. Test below the cutoff by taking k = gamma x / vT, x -> 0+.
    x = sp.symbols("x", positive=True)
    R = at_zero(xi**2 * tr(imag_unit * xi), xi)
    S = at_zero(k**2 * longitudinal(imag_unit * xi), xi)
    same(R, wp**2 * vT * k / gamma)
    same(S, wp**2 * k / (gamma * vL))
    same(at_zero(S.subs(k, gamma * x / vT), x), 0)
    inv_mu = 1 + R / (c**2 * k**2)
    coefficient = at_zero((x * inv_mu).subs(k, gamma * x / vT), x)
    same(coefficient, wp**2 * vT**2 / (gamma**2 * c**2))
    if coefficient.is_positive is not True:
        raise AssertionError("inverse permeability must have a positive 1/x term")
    print("O1, O2, O6: zero kinetic slopes, nonzero KM slopes, S -> 0, inverse permeability ~ const/x.")


def static_dirac():
    """Check both static angular integrals of (15) before taking k -> 0.

    For fixed p positive and a = k/(2p) between 0 and 1, the real static
    integral is the principal value. The two signs cancel the imaginary
    boundary terms. The proof in Sec. 2.2 treats small p separately.
    """
    p, E, m, a = sp.symbols("p E m a", positive=True)
    t = sp.symbols("t", real=True)
    q = 2 * p * a
    logarithm = sp.log((1 + a) / (1 - a))
    K00 = K11 = 0
    for sign in (-1, 1):
        den = -(q**2) - 2 * sign * p * q * t

        def pv(numerator):
            poly, rem = sp.div(numerator, den, t, domain="EX")
            # log|den(1)/den(-1)| = sign * logarithm for 0 < a < 1.
            return sp.integrate(poly, (t, -1, 1)) + rem * sign * logarithm / sp.diff(den, t)

        K00 += pv(2 * E**2 + sign * p * q * t)
        K11 += pv(p**2 * (1 - t**2) - sign * p * q * t)

    same(K00, -2 - (2 * E**2 - q**2 / 2) * logarithm / (p * q))
    same(K11, 1 - (1 + a**2) * logarithm / (2 * a))
    same(K00.series(a, 0, 2).removeO(), -2 * (1 + E**2 / p**2))
    same(K11.series(a, 0, 4).removeO(), -(q**2) / (3 * p**2))
    energy = sp.sqrt(m**2 + p**2)
    same(sp.diff(p * energy, p), p**2 / energy + energy)
    print("O1, O6: one-loop static angular integrals, screening and magnetic coefficients.")


def threshold():
    # O3 and O4. The frequency integral uses
    # integral_0^inf gamma dw / (w^2 + gamma^2) = pi/2.
    x, delta = sp.symbols("x delta", positive=True)
    R = at_zero(xi**2 * tr(imag_unit * xi), xi)
    same(tr(w), -R / w**2 + (1 - R / wp**2) * drude(w))
    same(w * sp.im(tr(w)), (wp**2 - R) * gamma / (w**2 + gamma**2))
    same(sp.diff(sp.atan(w / gamma), w), gamma / (w**2 + gamma**2))
    weight = (wp**2 - R).subs(k, gamma * x / vT)
    same(weight, wp**2 * (1 - x))

    # O5. This test uses eps_c = 1. Compute the cubic from the rational
    # Maxwell equation before extracting the Routh column.
    s = sp.symbols("s")
    dispersion = -((imag_unit * s) ** 2) * (1 + tr(imag_unit * s)) + c**2 * k**2
    polynomial = sp.Poly(sp.cancel((s + gamma) * dispersion), s)
    a3, a2, a1, a0 = polynomial.all_coeffs()
    same(a3, 1)
    same(a2, gamma)
    same(a1, wp**2 + c**2 * k**2)
    same(a0, gamma * c**2 * k**2 + wp**2 * vT * k)
    third = (a2 * a1 - a3 * a0) / a2
    same(third, wp**2 - R)
    column = [a3, a2, third, a0]
    for xx, expected in [(1 / (1 + delta), [1, 1, 1, 1]), (1 + delta, [1, 1, -1, 1])]:
        signs = [sp.sign(sp.factor(entry.subs(k, gamma * xx / vT))) for entry in column]
        if signs != expected:
            raise AssertionError(signs)
    kc = gamma / vT
    same(dispersion.subs(k, kc), s**2 + wp**2 + c**2 * kc**2)

    # The growing conjugate pair has real part y in units of wp.
    # Vieta gives the third root -g-2y. Verify the stationarity equation
    # and that its left side increases for x > 1.
    g, scale, y = sp.symbols("g scale y", positive=True)
    reduced = polynomial.as_expr().subs(k, gamma * x / vT)
    reduced = reduced.subs({s: wp * (-g - 2 * y), gamma: wp * g, c**2: scale * vT**2 / g**2})
    F = sp.cancel(-reduced / wp**3)
    same(F, 2 * y * ((g + 2 * y) ** 2 + 1 + scale * x**2) - g * (x - 1))
    stationary_y = g / (4 * scale * x)
    same(sp.diff(F, x).subs(y, stationary_y), 0)
    lhs = scale * x * (x - 2) - 1 - g**2 * (1 + 1 / (2 * scale * x)) ** 2
    same(-2 * scale * x * F.subs(y, stationary_y) / g, lhs)
    if sp.diff(lhs, x).subs(x, 1 + delta).expand().is_positive is not True:
        raise AssertionError("stationarity left side must be increasing on x > 1")

    # Adding the illustrative positive Lorentz oscillator gives the sum
    # of positive-real terms used to exclude Re s > 0 when 0 <= x <= 1.
    w1, gamma1 = sp.symbols("w1 gamma1", positive=True)
    bare_div_s = s + (c**2 * k**2 + R) / s + (wp**2 - R) / (s + gamma)
    same(dispersion / s, bare_div_s)
    same(4 * w1**2 * s / (s**2 + gamma1 * s + w1**2), 4 * w1**2 / (s + gamma1 + w1**2 / s))
    a = sp.symbols("a", positive=True)
    b = sp.symbols("b", real=True)
    same(sp.re(1 / (a + imag_unit * b)), a / (a**2 + b**2))
    print("O3-O5: common 1-x sign, 0 or 2 growing roots, cancelled factor at x = 1.")


def specular():
    # K=k_perp and B>K for the tabulated static integrals. Put u=tan(theta/2).
    # As u grows from 0 to 1, k_z spans [0,infinity) and k grows from K
    # to infinity. Parameterize B/K by rho=sqrt((B-K)/(B+K)), 0<rho<1.
    K, B, u, rho, gap = sp.symbols("K B u rho gap", positive=True)
    kz = 2 * K * u / (1 - u**2)
    bulk_k = K * (1 + u**2) / (1 - u**2)
    same(bulk_k**2, K**2 + kz**2)
    measure = 2 * K * sp.diff(kz, u) / (sp.pi * (bulk_k**2 + B * bulk_k))
    same(measure, (4 * K / sp.pi) / (K + B + (K - B) * u**2))
    B_rho = K * (1 + rho**2) / (1 - rho**2)
    primitive = 2 * (1 - rho**2) * sp.atanh(rho * u) / (sp.pi * rho)
    same(measure.subs(B, B_rho), sp.diff(primitive, u))

    # Define kcrit = K + gap to check the two endpoints of the inner segment.
    crit = K + gap
    cut = sp.sqrt(gap / (2 * K + gap))
    same(bulk_k.subs(u, cut), crit)
    same(kz.subs(u, cut) ** 2, crit**2 - K**2)
    print("Specular integral: exact normal-wave-number split and TE primitive for B > K.")


if __name__ == "__main__":
    inside()
    static_dirac()
    threshold()
    specular()
