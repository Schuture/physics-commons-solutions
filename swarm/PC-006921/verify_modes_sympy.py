#!/usr/bin/env python3
"""Symbolic checks for the crossing discussion and the numerical recurrences.

References: 2411.03382v2 (22)-(23) and 2612.29257v1 (170).
The Kerr beta coefficients enter Gamma through 1-eta^2. They are not
assumed to give the exact retarded response for every frequency.
"""

import sympy as sp


def zero(expr):
    remainder = sp.simplify(sp.expand(expr))
    if remainder != 0:
        raise AssertionError(remainder)


def kerr():
    q, k, eps = sp.symbols("chi kappa epsilon", positive=True)
    m = sp.symbols("m", real=True)
    a, ab, b, bb, y = sp.symbols("a_m a_minus b_m b_minus y", real=True)
    # f_m(-x)=-f_{-m}(x) for x>0, hence f_{m,-}(y)=-a_{-m}+b_{-m}y.
    plus, minus = a + b * y, -(ab + bb * (-y))
    zero((plus - minus).subs(y, 0) - (a + ab))
    zero(sp.diff(plus - minus, y) - (b - bb))
    print("Kerr jumps: a_m+a_{-m} and b_m-b_{-m}")

    # k = sqrt(1-chi^2), u = m*chi. For R_S=1 we have
    # Omega_H=chi/(1+k), kappa_H=k/(1+k).
    u = m * q
    omega_h, kappa_h = q / (1 + k), k / (1 + k)
    shifted = (eps - m * omega_h) / kappa_h
    zero(shifted - ((1 + k) * eps - u) / k)
    at_zero = shifted.subs(eps, 0)
    factor = (1 + (m**2 - 1) * q**2) * (1 + (m**2 / 4 - 1) * q**2)
    form = k**4 * (1 + at_zero**2) * (4 + at_zero**2) / 4
    zero(form.subs(k, sp.sqrt(1 - q**2)) - factor)
    b5 = u * ((m**2 - 4) * q**2 + 4) * ((m**2 - 1) * q**2 + 1) / 900
    zero(b5 - u * factor / 225)
    zero(b5 + b5.subs(m, -m))

    # Leading shifted polynomial agrees at eps^5 and in the axial eps^6
    # limit. No equivalence is claimed for the full eps^6 coefficient.
    pred = k**5 * shifted * (shifted**2 + 1) * (shifted**2 + 4) / 450
    zero(pred.subs(eps, 0).subs(k, sp.sqrt(1 - q**2)) + 2 * b5)
    zero(sp.diff(pred.subs(m, 0), eps).subs(eps, 0) - 2 * k**4 * (1 + k) / 225)

    b6 = (
        45 * sp.pi * k**2 * u**3
        + 36 * k**4 * (sp.pi * u - 1)
        - 9 * sp.pi * u * (4 * k**4 + u**4 + 5 * k**2 * u**2) * sp.coth(sp.pi * u / k)
        + (q**2 * (9 * sp.pi * m**3 * q - 20 * m**2 + 5 * (m**4 - 5 * m**2 + 4) * q**2 + 95) - 115)
        * u**2
    ) / 8100
    zero(sp.limit(b6, m, 0) + k**4 * (1 + k) / 225)
    odd = sp.expand((b6 - b6.subs(m, -m)) / 2)
    zero(odd.subs(k, sp.sqrt(1 - q**2)) - sp.pi * b5)
    print("Eq. (22): odd part of beta5 = beta5, odd part of beta6 = pi*beta5")
    print(
        "Leading factors at chi=0.95, m=1,2:",
        [sp.N(factor.subs({q: sp.Rational(19, 20), m: j}), 8) for j in (1, 2)],
    )


def rw_recurrence():
    # R_S=1. Apply the radial operator to an arbitrary power after
    # taking out the outgoing factor exp(i w r_*).
    n = sp.symbols("n", integer=True, nonnegative=True)
    r, w = sp.symbols("r w", positive=True)
    L, alpha = sp.symbols("L alpha", real=True)
    f, h = 1 - 1 / r, r ** (-n)
    applied = (
        f * sp.diff(h, r, 2)
        + (sp.diff(f, r) + 2 * sp.I * w) * sp.diff(h, r)
        - (L / r**2 + alpha / r**3) * h
    )
    expected = (
        -2 * sp.I * w * n * r ** (-n - 1)
        + (n * (n + 1) - L) * r ** (-n - 2)
        - (n * (n + 2) + alpha) * r ** (-n - 3)
    )
    zero((applied - expected) * r ** (n + 3))
    # At r^{-k-1}, n=k-2 gives n(n+2)=(k-2)k.
    # Check the independent horizon series after removing exp(-i w r_*).
    y = sp.symbols("y", positive=True)
    g = y**n
    incoming = (
        y * (1 + y) ** 2 * sp.diff(g, y, 2)
        + (1 + y - 2 * sp.I * w * (1 + y) ** 3) * sp.diff(g, y)
        - (L * (1 + y) + alpha) * g
    )
    terms = (
        n * (n - 2 * sp.I * w) * y ** (n - 1)
        + (2 * n * (n - 1) + (1 - 6 * sp.I * w) * n - (L + alpha)) * y**n
        + (n * (n - 1) - 6 * sp.I * w * n - L) * y ** (n + 1)
        - 2 * sp.I * w * n * y ** (n + 2)
    )
    zero((incoming - terms) * y ** (1 - n))
    print("RW horizon and outgoing recurrences passed.")


def teukolsky_transform():
    """Verify the equations used by the separate Kerr ODE integration."""
    r, a, w, m, s, lam = sp.symbols("r a w m s lambda", real=True)
    delta = r**2 - 2 * r + a**2
    K = (r**2 + a**2) * w - a * m
    dd = sp.diff(delta, r)
    V = (K**2 - sp.I * s * dd * K) / delta + 4 * sp.I * s * w * r - lam
    A_in = (-s * dd - sp.I * K) / delta
    A_up = sp.I * K / delta
    for sign, A in [(-1, A_in), (1, A_up)]:
        # The logarithmic derivative A of the prefactor changes the
        # coefficients of R' and R in Eq. (95) to B and C.
        B = (1 + s) * dd + 2 * delta * A
        C = V + (1 + s) * dd * A + delta * (sp.diff(A, r) + A**2)
        zero(sp.cancel(B - (1 + sign * s) * dd - sign * 2 * sp.I * K))
        zero(sp.cancel(C - (2 * sp.I * w * (2 * s + sign) * r + (sign - 1) * s - lam)))
        if sign == 1:
            p = -2 * s - 1
            # Remove the leading r^p from h_up.
            adjusted = C + p * B / r + p * (p - 1) * delta / r**2
            target = (
                -lam + p * (-2 * (p + s) + 2 * sp.I * K.subs(r, 0)) / r + p * (p - 1) * a**2 / r**2
            )
            zero(sp.cancel(adjusted - target))
    zero(sp.cancel(delta * (A_up - A_in) - s * dd - 2 * sp.I * K))
    print("Kerr radial prefactors and Wronskian passed.")


if __name__ == "__main__":
    kerr()
    rw_recurrence()
    teukolsky_transform()
    print("All mode identities passed.")
