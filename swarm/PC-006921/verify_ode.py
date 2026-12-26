#!/usr/bin/env python3
"""Direct Teukolsky integration for the checks in Secs. 4.2 and 4.3.
Equations (91) and (95) of gr-qc/0306120. G=M=1.

No MST coefficients or MST routines enter the ODE calculation. The flux
normalization and angular and radial equations are shared physical inputs.
"""

import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import eval_jacobi, roots_jacobi, roots_legendre


def angular(s, l, m, c, n=20):
    """Project on Jacobi polynomials after extracting endpoint factors."""
    a, b = abs(m + s), abs(m - s)
    # Multiplication by a polynomial of degree 2 requires at most
    # degree 2*n after including the two basis functions.
    u, weights = roots_jacobi(n + 2, a, b)
    J = np.array([eval_jacobi(j, a, b, u) for j in range(n)]) * np.sqrt(weights)
    J /= np.linalg.norm(J, axis=1)[:, None]
    j0 = max(abs(m), abs(s))
    j = np.arange(j0, j0 + n)
    V = c**2 * (1 - u * u) + 2 * c * (s * u - m)
    H = np.diag(j * (j + 1) - s * (s + 1)) + (J * V) @ J.T
    return np.linalg.eigvalsh(H)[l - j0]


def transmission(s, l, m, a, eps, order=24, far=25, rtol=2e-12, nang=20):
    """Match independent horizon-ingoing and infinity-outgoing solutions."""
    w = eps / 2
    kappa = math.sqrt(1 - a * a)
    rp = 1 + kappa
    d = 2 * kappa
    lam = angular(s, l, m, a * w, nang)

    def Delta(r):
        return (r - rp) * (r - rp + d)

    def K(r):
        return w * (r * r + a * a) - a * m

    # Factor R_in = Delta^(-s) exp(-i Phi) h_in, R_up = exp(i Phi) h_up,
    # Phi' = K/Delta. For h_in use the expansion about the outer horizon.
    a_h = np.zeros(order + 1, dtype=complex)
    a_h[0] = 1
    b0 = (1 - s) * d - 2j * K(rp)
    b1 = 2 * (1 - s) - 4j * w * rp
    b2 = -2j * w
    c1 = 2j * w * (2 * s - 1)
    c0 = c1 * rp - 2 * s - lam
    for n in range(order):
        rest = (n * (n - 1) + b1 * n + c0) * a_h[n]
        if n:
            rest += (b2 * (n - 1) + c1) * a_h[n - 1]
        a_h[n + 1] = -rest / ((n + 1) * (b0 + d * n))
    y = 0.06 * d
    powers = np.arange(order + 1)
    h = np.sum(a_h * y**powers)
    hp = np.sum(a_h * powers * y**powers) / y

    # At infinity h_up ~ r^p sum b_n r^(-n). For propagation use
    # u = h_up / r^p to avoid integrating a growing power of r.
    p = -2 * s - 1
    a_u = np.zeros(order + 1, dtype=complex)
    a_u[0] = 1
    b0 = -2 * (1 + s) + 2j * K(0)
    for n in range(1, order + 1):
        j = p - n + 1
        rest = (j * (j - 1) + 2 * (1 + s) * j - lam) * a_u[n - 1]
        if n >= 2:
            rest += (j + 1) * (b0 - 2 * j) * a_u[n - 2]
        if n >= 3:
            rest += a * a * (j + 2) * (j + 1) * a_u[n - 3]
        a_u[n] = rest / (2j * w * n)
    r_end = float(far / w)
    u = np.sum(a_u * r_end ** (-powers))
    up = np.sum(-a_u * powers * r_end ** (-powers)) / r_end

    def ode(r, Y, sign):
        # h_in satisfies Delta h'' + B h' + C h = 0 with sign = -1.
        # For the outgoing branch differentiate h_up = r^p u first.
        h, hp = Y
        B = (1 + sign * s) * 2 * (r - 1) + sign * 2j * K(r)
        C = 2j * w * (2 * s + sign) * r + (sign - 1) * s - lam
        if sign == 1:
            B += 2 * p * Delta(r) / r
            C = -lam + p * (-2 * (p + s) + 2j * K(0)) / r + p * (p - 1) * a * a / r**2
        return hp, -(B * hp + C * h) / Delta(r)

    # Use a common match point with both radii outside the horizon.
    rm = rp + 3 / w

    def propagate(r0, h0, h1, sign):
        sol = solve_ivp(
            ode, (r0, rm), [h0, h1], args=(sign,), method="DOP853", rtol=rtol, atol=1e-17
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[:, -1]

    h, hp = propagate(rp + y, h, hp, -1)
    u, up = propagate(r_end, u, up, 1)
    u, up = rm**p * u, rm**p * (up + p * u / rm)
    # Conserved Delta^(s+1) W[R_in,R_up]. The phase factors cancel.
    # The horizon amplitude has unit modulus. At infinity the outgoing
    # solution has unit amplitude and the Wronskian isolates the incident
    # wave (up to an irrelevant phase), so |W| = 2*w*|Binc|.
    W = Delta(rm) * (h * up - u * hp) + (s * 2 * (rm - 1) + 2j * K(rm)) * h * u
    Binc = abs(W) / (2 * w)
    kH = w - m * a / (2 * rp)
    T = kH * (2 * rp / w) ** (2 * abs(s) + 1) / Binc**2
    for j in range(1, abs(s) + 1):
        T *= kH * kH + (j * kappa / (2 * rp)) ** 2
    return T


def compare(grid, settings):
    """Compare at the same frequencies, with no fitted constants."""
    rows = []
    for g in grid:
        s, l, m, a = g["s"], g["l"], g["m"], float(g["chi"])
        ec = m * a / (1 + math.sqrt(1 - a * a))
        for ref in g["rows"]:
            eps = float(ref["frac"]) * ec
            Tp = transmission(s, l, m, a, eps, **settings)
            Tm = transmission(s, l, -m, a, eps, **settings)
            member_error = max(abs(Tp / float(ref["T_p"]) - 1), abs(Tm / float(ref["T_m"]) - 1))
            sum_error = abs(Tp + Tm - float(ref["T_sum"]))
            if not (member_error < 1e-8 and sum_error < 1e-8):
                raise ArithmeticError(f"Recheck {(s, l, m, a, eps)}")
            rows.append(
                dict(
                    s=s,
                    l=l,
                    m=m,
                    chi=g["chi"],
                    frac=ref["frac"],
                    T_p=Tp,
                    T_m=Tm,
                    rel_error_max=member_error,
                    abs_error_sum=sum_error,
                )
            )
    if len(rows) != 36:
        raise ValueError("Expected 36 pairs in results_part4_5.json")
    print(
        f"{settings}\n  {len(rows)} pairs. Largest relative T difference "
        f"{max(r['rel_error_max'] for r in rows):.5g}, "
        f"largest absolute sum difference {max(r['abs_error_sum'] for r in rows):.5g}",
        flush=True,
    )
    return dict(settings=settings, rows=rows)


def schwarzschild_integrals(s, ell, c_lo, settings):
    """Second method for the low-frequency integral I(2).

    Put epsilon=t^2. Evaluate Gamma from the spin-zero-background limit
    of the direct Teukolsky calculation at the Gauss-Legendre nodes.
    Neither the Simpson nodes nor the RW integrations are reused.
    """
    edges = [0, 0.25, 0.5, 0.75, 1, 1.5, 2]
    t_edges = np.sqrt(edges)
    runs = []
    for n in (10, 16):
        u, weights = roots_legendre(n)
        panels = []
        for left, right in zip(t_edges, t_edges[1:]):
            t = left + (right - left) * (u + 1) / 2
            integrand = []
            for ti in t:
                eps = float(ti * ti)
                T = transmission(s, ell, 0, 0, eps, **settings)
                if not 0 < T <= 1 + 1e-7:
                    raise ArithmeticError(f"Check direct flux for {(s, ell, eps)}")
                integrand.append(4 * ti * T / (c_lo * eps ** (2 * ell + 2)))
            panels.append((right - left) * sum(weights * integrand) / 2)
        runs.append(dict(n=n, panels=panels, I_2=sum(panels)))
    print(
        f"Direct I(2), s={s}, l={ell}: {runs[0]['I_2']:.11f} and {runs[1]['I_2']:.11f}", flush=True
    )
    return dict(s=s, l=ell, eps_edges=edges, c_lo=c_lo, runs=runs)


def main():
    base = Path(__file__).resolve().parent
    reference = json.loads((base / "results_part4_5.json").read_text(encoding="utf-8"))
    grid = reference["kerr"]["symmetric_positivity_checks"]
    configurations = [
        dict(order=24, far=25, rtol=2e-12, nang=20),
        dict(order=32, far=28, rtol=1e-13, nang=28),
    ]
    data = dict(
        kerr=[compare(grid, params) for params in configurations],
        schwarzschild=[
            schwarzschild_integrals(s, ell, c, configurations[-1])
            for s, ell, c in ((0, 0, 4), (0, 1, 1 / 9), (-1, 1, 4 / 9), (-2, 2, 4 / 225))
        ],
    )
    out = base / "results_ode.json"
    out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Saved {out.name}")


if __name__ == "__main__":
    main()
