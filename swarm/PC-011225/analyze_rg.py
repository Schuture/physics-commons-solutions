#!/usr/bin/env python3
"""
Reproducible quantitative and symbolic analysis for PC-011225:
"Reality and infrared stability of the three-dimensional turbulence fixed point".

Covers:
  Part 1: Exact verification of published multi-loop RG series (2-loop general d
          from arXiv:nlin/0207007; 3-loop d->inf from arXiv:0809.1289; 4-loop
          d->inf BPHZ and theta-cutoff schemes from arXiv:2405.14533; 5-loop
          d->inf omega from arXiv:2610.01507), exact 2-loop 1/d expansion of
          lambda(d) through O(1/d^3), exact 4-loop BPHZ->MS transformation, and
          exact 5-loop MS reconstruction of gamma_nu(U), U*(eps), and Z_nu(u,eps).
  Part 2: Exact MS-scheme and monodromy anatomy of the conjectured omega_[1/2](eps)
          in arXiv:2610.01507, plus the Dlog-Pade near-doublet artifact test.
  Part 3: Comprehensive 5-loop resummation / analytic-continuation suite
          (truncated, Pade of omega/f/U*/gamma_nu/int(gamma_nu'), Dlog-Pade,
          quadratic Hermite-Pade/Shafer, Pade-Borel-Leroy, 2F1, self-similar
          factor approximants), constructive 5-loop non-decidability family
          (Cases I, II, III, IV), and synthetic ground-truth control benchmarks.
  Part 4: Finite-d / d=3 analysis (exact 2-loop lambda(d), d->2+ residue,
          1/d Pade, and quantitative node-to-focus / Hopf stability audit
          of the 2-loop (eps, Delta) trace/determinant Eqs. (86)-(87) of
          arXiv:nlin/0407067).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_rg.py
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps = 50
OUT_PATH = Path(__file__).resolve().parent / "analysis_data.json"


# ---------------------------------------------------------------------------
# Generic high-precision series / Pade / Hermite-Pade utilities (mpmath)
# ---------------------------------------------------------------------------

def poly_eval(coeffs, z):
    s = mp.mpf(0)
    for c in reversed(coeffs):
        s = s * z + c
    return s


def poly_deriv(coeffs):
    return [coeffs[k] * k for k in range(1, len(coeffs))]


def poly_roots(coeffs):
    desc = list(reversed(coeffs))
    while len(desc) > 1 and abs(desc[0]) < mp.mpf("1e-40"):
        desc.pop(0)
    if len(desc) <= 1:
        return []
    return mp.polyroots(desc, maxsteps=250, extraprec=50)


def series_div(a, b, n):
    res = [mp.mpf(0)] * n
    for k in range(n):
        s = a[k] if k < len(a) else mp.mpf(0)
        for j in range(1, k + 1):
            s -= (b[j] if j < len(b) else mp.mpf(0)) * res[k - j]
        res[k] = s / b[0]
    return res


def pade_coeffs(c, L, M):
    assert len(c) >= L + M + 1
    if M == 0:
        return [mp.mpf(c[k]) for k in range(L + 1)], [mp.mpf(1)]
    A = mp.matrix(M, M)
    b = mp.matrix(M, 1)
    for i in range(M):
        row = L + 1 + i
        b[i] = -c[row]
        for j in range(M):
            idx = row - (j + 1)
            A[i, j] = c[idx] if idx >= 0 else mp.mpf(0)
    q_tail = mp.lu_solve(A, b)
    q = [mp.mpf(1)] + [q_tail[j] for j in range(M)]
    p = [sum(q[j] * c[k - j] for j in range(min(k, M) + 1)) for k in range(L + 1)]
    return p, q


def invert_omega_to_gamma(om_coeffs, N):
    """Given omega(eps) = sum_{k=0}^{N-1} om_coeffs[k] eps^{k+1}, return MS gamma_nu(U) coeffs of U^{k+1}."""
    inv_om = series_div([mp.mpf(2)], om_coeffs, N)
    ln_rem = [inv_om[k] / k for k in range(1, N)]
    ex = [mp.mpf(1)] + [mp.mpf(0)] * (N - 1)
    for n in range(1, N):
        ex[n] = sum(k * ln_rem[k - 1] * ex[n - k] for k in range(1, n + 1)) / n
    ustar = [mp.mpf(2) / 3 * ex[k] for k in range(N)]
    powers = [[mp.mpf(0)] * N for _ in range(N)]
    powers[0] = ustar[:]
    for m in range(1, N):
        for j in range(N):
            powers[m][j] = sum(powers[m - 1][i] * ustar[j - i] for i in range(j + 1))
    e = [mp.mpf(0)] * N
    e[0] = mp.mpf(1) / ustar[0]
    for n in range(1, N):
        e[n] = -sum(e[m] * powers[m][n - m] for m in range(n)) / (ustar[0] ** (n + 1))
    return [mp.mpf(2) / 3 * x for x in e], ustar


def gamma_to_omega(gam_over_U, N):
    """Given gamma_nu(U) = U sum_{k=0}^{N-1} gam_over_U[k] U^k, return omega(eps) coeffs of eps^{k+1}."""
    e_s = [mp.mpf("1.5") * gam_over_U[k] for k in range(N)]
    pows = [[mp.mpf(0)] * N for _ in range(N)]
    pows[0] = e_s[:]
    for m in range(1, N):
        for j in range(N):
            pows[m][j] = sum(pows[m - 1][i] * e_s[j - i] for i in range(j + 1))
    u = [mp.mpf(0)] * N
    u[0] = 1 / e_s[0]
    for n in range(1, N):
        u[n] = -sum(u[m] * pows[m][n - m] for m in range(n)) / (e_s[0] ** (n + 1))
    up = [u[k] * (k + 1) for k in range(N)]
    om = [mp.mpf(0)] * N
    for k in range(N):
        om[k] = (2 * u[k] - sum(up[j] * om[k - j] for j in range(1, k + 1))) / up[0]
    return om


def shafer_fit(c, degP, degQ, degR):
    """Quadratic Hermite-Pade: P(z) + Q(z) F(z) + R(z) F(z)^2 = O(z^N), R[0] = 1."""
    N = degP + degQ + degR + 2
    assert len(c) >= N
    c2 = [sum(c[j] * c[k - j] for j in range(k + 1)) for k in range(N)]
    A = mp.matrix(N, N)
    b = mp.matrix(N, 1)
    for k in range(N):
        b[k] = -c2[k]
        col = 0
        for i in range(degP + 1):
            A[k, col] = mp.mpf(1) if i == k else mp.mpf(0)
            col += 1
        for i in range(degQ + 1):
            A[k, col] = c[k - i] if k >= i else mp.mpf(0)
            col += 1
        for i in range(1, degR + 1):
            A[k, col] = c2[k - i] if k >= i else mp.mpf(0)
            col += 1
    try:
        sol = mp.lu_solve(A, b)
    except (ZeroDivisionError, TypeError):
        return None
    if any(x is None for x in sol):
        return None
    P = [sol[i] for i in range(degP + 1)]
    Q = [sol[degP + 1 + i] for i in range(degQ + 1)]
    R = [mp.mpf(1)] + [sol[degP + degQ + 2 + i] for i in range(degR)]
    maxd = max(2 * degQ, degP + degR)
    D = [mp.mpf(0)] * (maxd + 1)
    for i, a in enumerate(Q):
        for j, bb in enumerate(Q):
            D[i + j] += a * bb
    for i, a in enumerate(P):
        for j, bb in enumerate(R):
            D[i + j] -= 4 * a * bb
    return P, Q, R, D


def fmt_c(z):
    if abs(z.imag) < 1e-7:
        return f"{z.real:.5f}"
    return f"{z.real:.4f}{z.imag:+.4f}i"


# ---------------------------------------------------------------------------
# Part 1: Verification of 2-loop (general d), 3-loop, 4-loop, and 5-loop RG
# ---------------------------------------------------------------------------

def make_psis_2loop(d):
    """Exact 2-loop integrands psi_0..psi_4 from arXiv:nlin/0207007 Appendix
    (with the printed typo x^12+x^6 in psi_0 corrected to x^12+x^8)."""
    def psi0(z, x):
        num = (
            (x**20 + 1) * ((-3*d**3 + 8*d**2 - 7*d - 16) + (-14*d**2 + 100*d + 40)*z**2 - 120*d*z**4)
            + (x**18 + x**2) * ((-30*d**3 + 76*d**2 - 78*d - 64) + (12*d**3 + 24*d**2 + 552*d - 144)*z**2 + (-184*d**2 - 76*d + 184)*z**4 - 440*d*z**6)
            + (x**16 + x**4) * ((-135*d**3 + 328*d**2 - 395*d + 48) + (96*d**3 + 522*d**2 + 1080*d - 1272)*z**2 + (63*d**3 - 1796*d**2 + 1495*d + 1728)*z**4 + (1054*d**2 - 2984*d - 576)*z**6 + 816*d*z**8)
            + (x**14 + x**6) * ((-360*d**3 + 848*d**2 - 1160*d + 768) + (336*d**3 + 1952*d**2 - 88*d - 2752)*z**2 + (378*d**3 - 7348*d**2 + 5918*d + 3136)*z**4 + (-312*d**3 + 6124*d**2 - 5320*d - 1232)*z**6 + (-1432*d**2 - 208*d + 224)*z**8 + 1248*d*z**10)
            + (x**12 + x**8) * ((-630*d**3 + 1456*d**2 - 2158*d + 2016) + (672*d**3 + 3844*d**2 - 3740*d - 2864)*z**2 + (945*d**3 - 16172*d**2 + 10945*d - 64)*z**4 + (-1248*d**3 + 15362*d**2 - 2296*d + 1408)*z**6 + (240*d**3 - 5376*d**2 - 4224*d - 768)*z**8 + (832*d**2 + 1792*d + 128)*z**10 - 640*d*z**12)
            + 2*x**10 * ((-378*d**3 + 868*d**2 - 1322*d + 1344) + (420*d**3 + 2376*d**2 - 3024*d - 1200)*z**2 + (630*d**3 - 10436*d**2 + 6478*d - 1656)*z**4 + (-936*d**3 + 10292*d**2 + 416*d + 2064)*z**6 + (240*d**3 - 3912*d**2 - 3360*d - 480)*z**8 + (832*d**2 + 544*d)*z**10 + (-128*d**2 + 256*d)*z**12)
        )
        den = ((x**2 + 2*x*z + 1)*(x**2 + x*z + 1)*(x**2 - 2*x*z + 1)*(x**2 - x*z + 1))**3
        return num / den

    def psi1(z, x):
        num = 2 * (
            x**7*z*(-2*d**2 + 2*d)
            + x**6*((d**3 - 4*d**2 + d + 6) + (-6*d**2 + 6*d - 12)*z**2)
            + x**5*z*((5*d**3 - 20*d**2 + 7*d - 4) + (-4*d**2 + 4*d - 16)*z**2)
            + x**4*((3*d**3 - 10*d**2 + 3*d) + (8*d**3 - 26*d**2 + 10*d - 28)*z**2)
            + x**3*z*((10*d**3 - 28*d**2 + 10*d - 20) + (4*d**3 - 8*d**2 + 4*d)*z**2)
            + x**2*((3*d**3 - 8*d**2 + 3*d - 6) + (8*d**3 - 16*d**2 + 8*d)*z**2)
            + x*z*(5*d**3 - 10*d**2 + 5*d) + d**3 - 2*d**2 + d
        )
        den = ((x**2 + 2*x*z + 1)*(x**2 + x*z + 1))**2
        return num / den

    def psi2(z, x):
        num = 2 * (
            x**4*(2*d**2 - 2*d + 2) + x**3*z*(-4*d**2 + 4*d - 4)
            + x**2*((5*d**2 - 5*d + 6) + (2*d**2 - 2*d + 2)*z**2)
            + x*z*(-5*d**2 + 5*d - 6) + 3*d**2 - 3*d + 6
        ) * (2*x**3*z + x**2*(d - 3) + x*z*(-2*d + 2) + d - 1)
        den = (x**2 - 2*x*z + 1)*(x**2 - x*z + 1)**3
        return num / den

    def psi3(z, x):
        num = 2*d*(d - 1)*(2*x**3*z + x**2*(d - 3) + x*z*(-2*d + 2) + d - 1)
        den = (x**2 - 2*x*z + 1)*(x**2 - x*z + 1)
        return num / den

    def psi4(z, x):
        num = (
            (x**4 + 1)*(3*d**2 - 3*d + 2) + (x**3 + x)*z*(-7*d**2 + 7*d - 8)
            + 2*x**2*((3*d**2 - 3*d + 2) + (2*d**2 - 2*d + 4)*z**2)
        ) * ((x**4 + 1)*(-d + 1) + (x**3 + x)*z*(2*d - 4) + 2*x**2*(-d + 3))
        den = ((x**2 - 2*x*z + 1)*(x**2 - x*z + 1))**3
        return num / den

    return [psi0, psi1, psi2, psi3, psi4]


def _get_bl_exact_funcs():
    """Expand all boundary-layer singular numerators (N0, N4a, N4b, N1(-z,x),
    x^7*N1(-z,1/x), and the shared (x, 1/x) factor of N2/N3) symbolically in
    (d, r, v) once so all vanishing low-order monomials at r = v = 0 cancel
    identically (avoiding float64 cancellation residuals at small r, v)."""
    if "funcs" not in _BL_CACHE:
        r_s, v_s, d_s = sp.symbols("r v d")
        x_s, z_s = 1 + r_s, 1 - v_s
        N0_sym = sp.expand(
            (x_s**20 + 1)*((-3*d_s**3 + 8*d_s**2 - 7*d_s - 16) + (-14*d_s**2 + 100*d_s + 40)*z_s**2 - 120*d_s*z_s**4)
            + (x_s**18 + x_s**2)*((-30*d_s**3 + 76*d_s**2 - 78*d_s - 64) + (12*d_s**3 + 24*d_s**2 + 552*d_s - 144)*z_s**2 + (-184*d_s**2 - 76*d_s + 184)*z_s**4 - 440*d_s*z_s**6)
            + (x_s**16 + x_s**4)*((-135*d_s**3 + 328*d_s**2 - 395*d_s + 48) + (96*d_s**3 + 522*d_s**2 + 1080*d_s - 1272)*z_s**2 + (63*d_s**3 - 1796*d_s**2 + 1495*d_s + 1728)*z_s**4 + (1054*d_s**2 - 2984*d_s - 576)*z_s**6 + 816*d_s*z_s**8)
            + (x_s**14 + x_s**6)*((-360*d_s**3 + 848*d_s**2 - 1160*d_s + 768) + (336*d_s**3 + 1952*d_s**2 - 88*d_s - 2752)*z_s**2 + (378*d_s**3 - 7348*d_s**2 + 5918*d_s + 3136)*z_s**4 + (-312*d_s**3 + 6124*d_s**2 - 5320*d_s - 1232)*z_s**6 + (-1432*d_s**2 - 208*d_s + 224)*z_s**8 + 1248*d_s*z_s**10)
            + (x_s**12 + x_s**8)*((-630*d_s**3 + 1456*d_s**2 - 2158*d_s + 2016) + (672*d_s**3 + 3844*d_s**2 - 3740*d_s - 2864)*z_s**2 + (945*d_s**3 - 16172*d_s**2 + 10945*d_s - 64)*z_s**4 + (-1248*d_s**3 + 15362*d_s**2 - 2296*d_s + 1408)*z_s**6 + (240*d_s**3 - 5376*d_s**2 - 4224*d_s - 768)*z_s**8 + (832*d_s**2 + 1792*d_s + 128)*z_s**10 - 640*d_s*z_s**12)
            + 2*x_s**10*((-378*d_s**3 + 868*d_s**2 - 1322*d_s + 1344) + (420*d_s**3 + 2376*d_s**2 - 3024*d_s - 1200)*z_s**2 + (630*d_s**3 - 10436*d_s**2 + 6478*d_s - 1656)*z_s**4 + (-936*d_s**3 + 10292*d_s**2 + 416*d_s + 2064)*z_s**6 + (240*d_s**3 - 3912*d_s**2 - 3360*d_s - 480)*z_s**8 + (832*d_s**2 + 544*d_s)*z_s**10 + (-128*d_s**2 + 256*d_s)*z_s**12)
        )
        N4a_sym = sp.expand((x_s**4+1)*(3*d_s**2-3*d_s+2)+(x_s**3+x_s)*z_s*(-7*d_s**2+7*d_s-8)+2*x_s**2*((3*d_s**2-3*d_s+2)+(2*d_s**2-2*d_s+4)*z_s**2))
        N4b_sym = sp.expand((x_s**4+1)*(-d_s+1)+(x_s**3+x_s)*z_s*(2*d_s-4)+2*x_s**2*(-d_s+3))
        def n1_sym(zz, xx):
            return 2*(xx**7*zz*(-2*d_s**2+2*d_s)+xx**6*((d_s**3-4*d_s**2+d_s+6)+(-6*d_s**2+6*d_s-12)*zz**2)+xx**5*zz*((5*d_s**3-20*d_s**2+7*d_s-4)+(-4*d_s**2+4*d_s-16)*zz**2)+xx**4*((3*d_s**3-10*d_s**2+3*d_s)+(8*d_s**3-26*d_s**2+10*d_s-28)*zz**2)+xx**3*zz*((10*d_s**3-28*d_s**2+10*d_s-20)+(4*d_s**3-8*d_s**2+4*d_s)*zz**2)+xx**2*((3*d_s**3-8*d_s**2+3*d_s-6)+(8*d_s**3-16*d_s**2+8*d_s)*zz**2)+xx*zz*(5*d_s**3-10*d_s**2+5*d_s)+d_s**3-2*d_s**2+d_s)
        N1mx_sym = sp.expand(n1_sym(-z_s, x_s))
        N1my_sym = sp.expand(sp.cancel(x_s**7 * n1_sym(-z_s, 1 / x_s)))
        F23x_sym = sp.expand(2*x_s**3*z_s + x_s**2*(d_s - 3) + x_s*z_s*(-2*d_s + 2) + d_s - 1)
        F23y_sym = sp.expand(2*z_s + x_s*(d_s - 3) + x_s**2*z_s*(-2*d_s + 2) + x_s**3*(d_s - 1))
        _BL_CACHE["funcs"] = tuple(
            sp.lambdify((r_s, v_s, d_s), sp.collect(expr, [r_s, v_s]), "numpy")
            for expr in (N0_sym, N4a_sym, N4b_sym, N1mx_sym, N1my_sym, F23x_sym, F23y_sym)
        )
    return _BL_CACHE["funcs"]


def compute_2loop_ab_bl(d_val, n_gl=48, s_max=90.0):
    """Cancellation-free boundary-layer Gauss-Legendre quadrature for b_0..b_4(d)
    (arXiv:nlin/0207007 Appendix, with psi_0 typo x^12+x^6 -> x^12+x^8 fixed).
    Substitutes x = 1 + r (r >= 0), z = 1 - v (v in [0, 1]) so the d->2+ singular
    factor x^2 - 2xz + 1 = r^2 + 2(1+r)v is strictly positive with zero cancellation,
    and maps v ~ t^4 near v = 0 to remove the fractional endpoint singularity of
    (v*(2-v))^((d-1)/2) for non-odd-integer d.
    """
    d = float(d_val)
    pref = float(mp.gamma(mp.mpf(d) / 2) / (mp.sqrt(mp.pi) * mp.gamma(mp.mpf(d - 1) / 2))) / (64 * (d - 1) * d * (d + 2))
    N0_fn, N4a_fn, N4b_fn, N1mx_fn, N1my_fn, F23x_fn, F23y_fn = _get_bl_exact_funcs()
    psis = make_psis_2loop(d)

    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    def gl_ab(a, b):
        return 0.5 * (b - a) * gx + 0.5 * (b + a), 0.5 * (b - a) * gw

    def eval_vec(r, v):
        """Return array shape (5, len(v)) of integrand values (incl. measure factor (1-z^2)^((d-1)/2)*pref)."""
        x = 1.0 + r
        y = 1.0 / x
        z = 1.0 - v
        d2m = r * r + 2.0 * x * v
        d1m = 1.0 + r + r * r + x * v
        d2p = (2.0 + r) ** 2 - 2.0 * x * v
        d1p = 3.0 + 3.0 * r + r * r - x * v
        zw = ((v * (2.0 - v)) ** ((d - 1.0) / 2.0)) * pref
        # psi0 is even in z and symmetric under x <-> 1/x: f0(x)+f0(1/x) = 2*f0(x), psi0(z)+psi0(-z) = 2*psi0(z)
        p0_pos = (((N0_fn(r, v, d) / d2m) / d2m) / d2m) / (d1m * d2p * d1p) ** 3
        ig0 = 4.0 * x * p0_pos * zw
        # psi4 (exact x <-> 1/x symmetry: f4(x)+f4(1/x) = 2*f4(x); psi4(-z,x) uses d2p, d1p > 0)
        p4_pos = ((((N4a_fn(r, v, d) * N4b_fn(r, v, d)) / d2m) / d2m) / d2m) / (d1m ** 3)
        p4_neg = psis[4](-z, x)
        ig4 = 2.0 * x * (p4_pos + p4_neg) * zw
        # psi1, psi2, psi3 (use cancellation-free (r, v) numerators on all d2m singular pieces!)
        def n1_of(zz, xx):
            return 2 * (xx**7*zz*(-2*d**2+2*d)+xx**6*((d**3-4*d**2+d+6)+(-6*d**2+6*d-12)*zz**2)+xx**5*zz*((5*d**3-20*d**2+7*d-4)+(-4*d**2+4*d-16)*zz**2)+xx**4*((3*d**3-10*d**2+3*d)+(8*d**3-26*d**2+10*d-28)*zz**2)+xx**3*zz*((10*d**3-28*d**2+10*d-20)+(4*d**3-8*d**2+4*d)*zz**2)+xx**2*((3*d**3-8*d**2+3*d-6)+(8*d**3-16*d**2+8*d)*zz**2)+xx*zz*(5*d**3-10*d**2+5*d)+d**3-2*d**2+d)
        def n2a_of(zz, xx):
            return 2 * (xx**4*(2*d**2-2*d+2)+xx**3*zz*(-4*d**2+4*d-4)+xx**2*((5*d**2-5*d+6)+(2*d**2-2*d+2)*zz**2)+xx*zz*(-5*d**2+5*d-6)+3*d**2-3*d+6)
        def f23_of(zz, xx):
            return 2*xx**3*zz + xx**2*(d - 3) + xx*zz*(-2*d + 2) + d - 1
        d2m_y = d2m / (x * x)
        d1m_y = d1m / (x * x)
        d2p_y = d2p / (x * x)
        d1p_y = d1p / (x * x)
        p1_pos = n1_of(z, x) / (d2p * d1p) ** 2
        p1_neg = ((N1mx_fn(r, v, d) / d2m) / d2m) / (d1m ** 2)
        p1_neg_y = (((N1my_fn(r, v, d) * (y ** 7)) / d2m_y) / d2m_y) / (d1m_y ** 2)
        p2_pos = n2a_of(z, x) * (F23x_fn(r, v, d) / d2m) / (d1m ** 3)
        p2_neg = n2a_of(-z, x) * f23_of(-z, x) / (d2p * d1p ** 3)
        p2_pos_y = n2a_of(z, y) * ((F23y_fn(r, v, d) * (y ** 3)) / d2m_y) / (d1m_y ** 3)
        p2_neg_y = n2a_of(-z, y) * f23_of(-z, y) / (d2p_y * d1p_y ** 3)
        p3_pos = 2 * d * (d - 1) * (F23x_fn(r, v, d) / d2m) / d1m
        p3_neg = 2 * d * (d - 1) * f23_of(-z, x) / (d2p * d1p)
        p3_pos_y = 2 * d * (d - 1) * ((F23y_fn(r, v, d) * (y ** 3)) / d2m_y) / d1m_y
        p3_neg_y = 2 * d * (d - 1) * f23_of(-z, y) / (d2p_y * d1p_y)
        f1 = x**2 * (p1_pos + p1_neg) + y**2 * (n1_of(z, y) / (d2p_y * d1p_y)**2 + p1_neg_y) - 4*(d-2)*(d+1)*(d+6*z**2-3)
        f2 = x**2 * (p2_pos + p2_neg) + y**2 * (p2_pos_y + p2_neg_y) - 8*(d**2-d+1)*(d+6*z**2-3)
        f3 = x**2 * (p3_pos + p3_neg) + y**2 * (p3_pos_y + p3_neg_y) - 4*d*(d-1)*(d+6*z**2-3)
        return np.vstack([ig0, f1 * y * zw, f2 * y * zw, f3 * y * zw, ig4])

    # Region I: r = exp(-s), s in [0, s_max] with piecewise panels respecting s_max
    s_panels = [p for p in [0.0, 0.5, 2.0, 6.0, 14.0, 30.0, 60.0] if p < s_max] + [float(s_max)]
    tt, wtt = gl_ab(0.0, 1.0)
    xi = tt**4
    wxi = 4.0 * (tt**3) * wtt
    rho, wrho = gl_ab(0.0, 1.0)
    tot = np.zeros(5)
    for a, b in zip(s_panels[:-1], s_panels[1:]):
        ss, wss = gl_ab(a, b)
        for s_val, ws_val in zip(ss, wss):
            r = math.exp(-s_val)
            vA = (r * r) * xi
            wA = (r * r) * wxi
            valA = eval_vec(r, vA) @ wA
            vB = np.exp(-2.0 * s_val * (1.0 - rho))
            wB = 2.0 * s_val * vB * wrho
            valB = eval_vec(r, vB) @ wB
            tot += ws_val * r * (valA + valB)
    # Region II: r in [1, inf) via u = 1/r in (0, 1], r = 1/u, dr = du/u^2; t^4 panel resolves v=0
    u_panels = [0.0, 0.05, 0.25, 1.0]
    vv_list = [1e-4 * xi]
    wvv_list = [1e-4 * wxi]
    for va, vb in [(1e-4, 1e-2), (1e-2, 0.1), (0.1, 1.0)]:
        vp, wvp = gl_ab(va, vb)
        vv_list.append(vp)
        wvv_list.append(wvp)
    vv = np.concatenate(vv_list)
    wvv = np.concatenate(wvv_list)
    for ua, ub in zip(u_panels[:-1], u_panels[1:]):
        uu, wuu = gl_ab(ua, ub)
        for u_val, wu_val in zip(uu, wuu):
            r = 1.0 / u_val
            tot += wu_val * (1.0 / (u_val * u_val)) * (eval_vec(r, vv) @ wvv)
    bs = 0.25 * tot
    bsum = float(np.sum(bs))
    # Compute exact a_sum via z = 1 - t^4 quadrature (machine precision for all d > 2)
    a_exact = (d - 1)**2 / (64 * (d + 2)**2)
    v_z = xi
    z_pts = 1.0 - v_z
    wz = wxi * ((v_z * (2.0 - v_z)) ** ((d - 1.0) / 2.0)) * pref
    a_vals = [
        0.0,
        float(0.125 * np.dot(4*(d-2)*(d+1)*(d+6*z_pts**2-3), wz)),
        float(0.125 * np.dot(8*(d**2-d+1)*(d+6*z_pts**2-3), wz)),
        float(0.125 * np.dot(4*d*(d-1)*(d+6*z_pts**2-3), wz)),
        0.0,
    ]
    lam = (2.0 / 3.0) * bsum * (8 * (d + 2) / (d - 1))**2
    return a_vals, sum(a_vals), a_exact, [float(v) for v in bs], bsum, float(lam)


_BL_CACHE = {}


def compute_2loop_ab(d_val, n_y=200, n_z=200):
    d = float(d_val)
    if d < 4.5:
        return compute_2loop_ab_bl(d_val, n_gl=48, s_max=90.0)
    psis = make_psis_2loop(d)
    pref = float(mp.gamma(mp.mpf(d) / 2) / (mp.sqrt(mp.pi) * mp.gamma(mp.mpf(d - 1) / 2))) / (64 * (d - 1) * d * (d + 2))
    pts, wts = np.polynomial.legendre.leggauss(n_z)
    if d > 25.0:
        zmax = min(1.0, 12.0 / np.sqrt(d))
        z = 0.5 * zmax * (pts + 1.0)
        dz = 0.5 * zmax * wts
        one_m_z2 = 1.0 - z**2
    else:
        u = 0.5 * (pts + 1.0)
        z = 1.0 - u**2
        dz = wts * u
        one_m_z2 = u**2 * (2.0 - u**2)
    wt_z = dz * (one_m_z2 ** ((d - 1.0) / 2.0)) * pref
    ptsy, wtsy = np.polynomial.legendre.leggauss(n_y)
    s = 0.5 * (ptsy + 1.0)
    y = 1.0 - s**2
    wt_y = wtsy * s / y

    Z, Y = np.meshgrid(z, y)
    X = 1.0 / Y
    bs = []
    a_vals = []
    for i, psi in enumerate(psis):
        fx = X**2 * (psi(Z, X) + psi(-Z, X))
        fy = Y**2 * (psi(Z, Y) + psi(-Z, Y))
        if i in (1, 2, 3):
            fac = 4 * (d - 2) * (d + 1) if i == 1 else (8 * (d**2 - d + 1) if i == 2 else 4 * d * (d - 1))
            finf = fac * (d + 6 * Z**2 - 3)
            ig = fx - finf + fy
            a_vals.append(float(0.125 * np.dot(finf[0, :], wt_z)))
        else:
            ig = fx + fy
            a_vals.append(0.0)
        bs.append(float(0.25 * np.dot(wt_y, np.dot(ig, wt_z))))
    bsum = sum(bs)
    asum = sum(a_vals)
    a_exact = (d - 1)**2 / (64 * (d + 2)**2)
    lam = (2.0 / 3.0) * bsum * (8 * (d + 2) / (d - 1))**2
    return a_vals, asum, a_exact, bs, bsum, lam


def run_part1():
    print("=" * 78)
    print("PART 1: Multi-loop verification, 2-loop d-dependence & 1/d expansion, 5-loop MS")
    print("=" * 78)
    data = {}

    # 1a. Exact 2-loop d-dependence table (d >= 2.30 resolved to ~1e-8+ in float64;
    #     d -> 2+ pole Res(b_4, d=2) = -1/1024, Res(lambda, d=2) = -2/3 proved analytically below)
    d_grid = [2.3, 2.5, 3.0, 4.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0]
    rows_2l = []
    print("\n[1a] Exact 2-loop b_i(d), b(d), lambda(d) (boundary-layer n_gl=48, s_max=90 for d<4.5; n_y=n_z=240 for d>=4.5):")
    for dv in d_grid:
        ny = 320 if dv < 2.4 else 240
        _, asum, aex, bs, bsum, lam = compute_2loop_ab(dv, ny, ny)
        row = {
            "d": dv, "a_err": asum - aex,
            "b_1e3": [1e3 * v for v in bs],
            "b_sum_1e3": 1e3 * bsum,
            "lambda": lam,
            "dm2_lambda": (dv - 2.0) * lam,
            "eps_p_2loop": -1.0 / lam if lam < 0 else None,
        }
        rows_2l.append(row)
        ep_s = f"{row['eps_p_2loop']:.4f}" if row["eps_p_2loop"] is not None else "none"
        print(f"  d={dv:6.2f}: a_err={asum-aex:+.1e} | 10^3*b={1e3*bsum:+.7f} | lam={lam:+.8f} | (d-2)*lam={row['dm2_lambda']:+.6f} | -1/lam={ep_s}")
    data["two_loop_d_table"] = rows_2l

    # Analytic d -> 2+ residue check for psi_4
    uu, ww, dd = sp.symbols("uu ww dd", positive=True)
    xx, zz = 1 + uu, 1 - ww * uu**2
    n4 = (((xx**4+1)*(3*dd**2-3*dd+2)+(xx**3+xx)*zz*(-7*dd**2+7*dd-8)+2*xx**2*((3*dd**2-3*dd+2)+(2*dd**2-2*dd+4)*zz**2))
          * ((xx**4+1)*(-dd+1)+(xx**3+xx)*zz*(2*dd-4)+2*xx**2*(-dd+3)))
    c2_d2 = sp.expand(sp.series(n4.subs(dd, 2), uu, 0, 4).removeO()).coeff(uu, 2)
    val_w = sp.simplify(sp.integrate(sp.sqrt(2 * ww) * c2_d2 / (1 + 2 * ww)**3, (ww, 0, sp.oo)))
    res_b4 = sp.simplify(sp.Rational(1, 2) * val_w / (512 * sp.pi))
    res_lam = sp.simplify(sp.Rational(2, 3) * 1024 * res_b4)
    assert res_b4 == sp.Rational(-1, 1024) and res_lam == sp.Rational(-2, 3)
    print(f"  Analytic d->2+ residue: Res(b_4, d=2) = {res_b4}, Res(lambda, d=2) = {res_lam}")
    data["two_loop_d2_residue"] = {"Res_b4": str(res_b4), "Res_lambda": str(res_lam)}

    # Convergence check at d=3.0, d=2.5, and d=2.3 (boundary-layer; s_max<=100 avoids r^6 float64 underflow)
    conv_d3 = []
    print("\n[1b] Quadrature convergence at d=3.0, d=2.5, and d=2.3 (boundary-layer):")
    for n_gl, sm in [(24, 50.0), (36, 70.0), (48, 90.0), (64, 100.0)]:
        _, asum, aex, bs, bsum, lam = compute_2loop_ab_bl(3.0, n_gl, sm)
        conv_d3.append({"n_gl": n_gl, "s_max": sm, "a_err": asum - aex, "b_sum_1e3": 1e3 * bsum, "b4_1e3": 1e3 * bs[4], "lambda": lam})
        print(f"  d=3.00, n={n_gl:2d}, smax={sm:5.1f}: 10^3*b={1e3*bsum:+.10f}, 10^3*b4={1e3*bs[4]:+.10f}, lam={lam:+.10f}")
    conv_d25 = []
    for n_gl, sm in [(24, 50.0), (36, 70.0), (48, 90.0), (64, 100.0)]:
        _, asum, aex, bs, bsum, lam = compute_2loop_ab_bl(2.5, n_gl, sm)
        conv_d25.append({"n_gl": n_gl, "s_max": sm, "b_sum_1e3": 1e3 * bsum, "b4_1e3": 1e3 * bs[4], "lambda": lam})
        print(f"  d=2.50, n={n_gl:2d}, smax={sm:5.1f}: 10^3*b={1e3*bsum:+.10f}, 10^3*b4={1e3*bs[4]:+.10f}, lam={lam:+.10f}")
    conv_d23 = []
    for n_gl, sm in [(24, 50.0), (36, 70.0), (48, 90.0), (64, 100.0)]:
        _, asum, aex, bs, bsum, lam = compute_2loop_ab_bl(2.3, n_gl, sm)
        conv_d23.append({"n_gl": n_gl, "s_max": sm, "b_sum_1e3": 1e3 * bsum, "b4_1e3": 1e3 * bs[4], "lambda": lam, "dm2_lambda": 0.3 * lam})
        print(f"  d=2.30, n={n_gl:2d}, smax={sm:5.1f}: 10^3*b={1e3*bsum:+.10f}, 10^3*b4={1e3*bs[4]:+.10f}, lam={lam:+.10f}, (d-2)*lam={0.3*lam:+.8f}")
    data["two_loop_conv_d3"] = conv_d3
    data["two_loop_conv_d25"] = conv_d25
    data["two_loop_conv_d23"] = conv_d23

    # Compare 1/d expansion lambda(d) = -1/3 + 1/(9d) - 293/(45 d^2) + 1207/(315 d^3) (verified symbolically)
    ws = sp.Symbol("w")
    lam_ser = -sp.Rational(1, 3) + sp.Rational(1, 9) * ws - sp.Rational(293, 45) * ws**2 + sp.Rational(1207, 315) * ws**3
    p0, p1, q1, q2 = sp.symbols("p0 p1 q1 q2")
    eq_r = sp.expand(sp.series(lam_ser * (1 + q1 * ws + q2 * ws**2) - (p0 + p1 * ws), ws, 0, 4).removeO())
    sol_r = sp.solve([eq_r.coeff(ws, k) for k in range(4)], [p0, p1, q1, q2])
    pade12_raw = (sol_r[p0] + sol_r[p1] * ws) / (1 + sol_r[q1] * ws + sol_r[q2] * ws**2)
    gser = sp.series(lam_ser + 2 * ws / (3 * (1 - 2 * ws)), ws, 0, 4).removeO()
    eq_s = sp.expand(sp.series(gser * (1 + q1 * ws + q2 * ws**2) - (p0 + p1 * ws), ws, 0, 4).removeO())
    sol_s = sp.solve([eq_s.coeff(ws, k) for k in range(4)], [p0, p1, q1, q2])
    pade12_sub = (sol_s[p0] + sol_s[p1] * ws) / (1 + sol_s[q1] * ws + sol_s[q2] * ws**2)
    print("\n[1c] Exact 1/d series lambda(d) = -1/3 + 1/(9d) - 293/(45 d^2) + 1207/(315 d^3) vs exact:")
    invd_comp = []
    for dv in [3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0]:
        ex = next(r["lambda"] for r in rows_2l if r["d"] == dv)
        t3 = float(lam_ser.subs(ws, 1.0 / dv))
        pr = float(pade12_raw.subs(ws, 1.0 / dv))
        ps = float(pade12_sub.subs(ws, 1.0 / dv)) - 2.0 / (3.0 * (dv - 2.0))
        invd_comp.append({"d": dv, "exact": ex, "taylor_3": t3, "pade12_raw": pr, "pade12_polesub": ps})
        print(f"  d={dv:6.1f}: exact={ex:+.10f} | O(d^-3)={t3:+.10f} (err={t3-ex:+.2e}) | Pade[1/2]={pr:+.6f} | pole-sub={ps:+.6f}")
    data["lambda_invd_coeffs"] = ["-1/3", "1/9", "-293/45", "1207/315"]
    data["lambda_invd_comparison"] = invd_comp

    # 1d. Check 4-loop BPHZ & Kirienko schemes from arXiv:2405.14533
    eps, H = sp.symbols("eps H")
    pi, z3 = sp.pi, sp.zeta(3)
    gn_bphz = (
        H * (1 + pi**2 * eps**2 / 6)
        + H**2 * (sp.Rational(1, 2) - (pi**2 + 9) * eps / 6 + (pi**2 + 8 * z3) * eps**2 / 4)
        + H**3 * (2 + pi**2 / 8 - (43 + 4 * pi**2 + 32 * z3) * eps / 8)
        + H**4 * (sp.Rational(15, 2) + 7 * pi**2 / 16 + 5 * z3 / 2)
    )
    cs = list(sp.symbols("c1 c2 c3 c4"))
    Hs = sum(cs[k] * eps**(k + 1) for k in range(4))
    eq_b = sp.expand(sp.series(gn_bphz.subs(H, Hs) - sp.Rational(2, 3) * eps, eps, 0, 5).removeO())
    sol_b = sp.solve([eq_b.coeff(eps, k) for k in range(1, 5)], cs, dict=True)[0]
    Hs_sol = sum(sol_b[cs[k]] * eps**(k + 1) for k in range(4))
    om_bphz = sp.expand(sp.series((3 * H * sp.diff(gn_bphz, H)).subs(H, Hs_sol), eps, 0, 5).removeO())
    ln2, ln3, dil14 = sp.log(2), sp.log(3), sp.polylog(2, sp.Rational(1, 4))
    a4_kir = sp.Rational(9, 8) * (1 + 5 * ln3 - sp.Rational(8, 3) * ln2 + 2 * ln2**2 + dil14)
    gn_kir = (
        H
        + H**2 / 2 * (1 - 2 * ln2 * eps + pi**2 * eps**2 / 6)
        + H**3 / 8 * (7 + 6 * ln2 + eps * (8 - pi**2 / 2 - 45 * ln3 + 24 * ln2 - 18 * ln2**2 - 9 * dil14))
        + a4_kir * H**4
    )
    eq_k = sp.expand(sp.series(gn_kir.subs(H, Hs) - sp.Rational(2, 3) * eps, eps, 0, 5).removeO())
    sol_k = sp.solve([eq_k.coeff(eps, k) for k in range(1, 5)], cs, dict=True)[0]
    Us_sol = sum(sol_k[cs[k]] * eps**(k + 1) for k in range(4))
    om_kir = sp.expand(sp.series((3 * H * sp.diff(gn_kir, H)).subs(H, Us_sol), eps, 0, 5).removeO())
    print("\n[1d] 4-loop scheme verification (arXiv:2405.14533):")
    print(f"  BPHZ omega(eps)     = {om_bphz}")
    print(f"  Kirienko omega(eps) = {sp.simplify(om_kir)}")
    print(f"  Kirienko a4 (Maple dilog(3/4)=Li_2(1/4)) = {float(a4_kir.evalf()):.12f} (vs numerical 6.607378)")

    # Exact 4-loop finite renormalization U_MS(H, eps) satisfying beta_MS(U_MS) = (dU_MS/dH) beta_BPHZ(H, eps)
    # with p01=p02=p03=0 (fixed 1-loop normalization H = 2^(eps-2) h = U_MS + O(H^2)).
    p10, p11, p12, p20, p21, p30 = sp.symbols("p10 p11 p12 p20 p21 p30")
    U_ms = H * (1 + H * (p10 + p11 * eps + p12 * eps**2) + H**2 * (p20 + p21 * eps) + H**3 * p30)
    g_ms_r = [sp.Rational(1), sp.Rational(1, 2), sp.Rational(7, 8), sp.Rational(17, 8)]
    gam_ms_expr = sum(g_ms_r[k] * U_ms**(k + 1) for k in range(4))
    beta_bphz = -H * (2 * eps - 3 * gn_bphz)
    beta_ms = -U_ms * (2 * eps - 3 * gam_ms_expr)
    bd_subs = sp.series(beta_ms - sp.diff(U_ms, H) * beta_bphz, H, 0, 6).removeO()
    u_ms_star = sp.Rational(2, 3) * eps - sp.Rational(2, 9) * eps**2 - sp.Rational(1, 9) * eps**3 - sp.Rational(1, 9) * eps**4
    sol_b2 = {}
    bd_h = [sp.expand(sp.series(bd_subs.coeff(H, h), eps, 0, 6 - h).removeO()) for h in range(6)]
    for h in range(2, 6):
        for e in range(0, 6 - h):
            ce = sp.simplify(bd_h[h].coeff(eps, e).subs(sol_b2))
            if ce != 0:
                free = [v for v in (p10, p11, p12, p20, p21, p30) if v in ce.free_symbols]
                if len(free) == 1:
                    sol_b2[free[0]] = sp.simplify(sp.solve(ce, free[0])[0])
    rem_b = []
    for h in range(1, 6):
        for e in range(0, 6 - h):
            ce = sp.simplify(bd_h[h].coeff(eps, e).subs(sol_b2))
            if ce != 0:
                rem_b.append((h, e, str(ce)))
    print("  Exact BPHZ -> MS finite renormalization U_MS(H, eps) (beta_MS = (dU_MS/dH)*beta_BPHZ):")
    assert not rem_b, f"Nonzero beta-transform residuals: {rem_b}"
    u_chk = sp.simplify(sp.series(U_ms.subs(sol_b2).subs(H, Hs_sol) - u_ms_star, eps, 0, 5).removeO())
    assert u_chk == 0, f"Fixed-point mismatch: {u_chk}"
    bphz_ms_dict = {}
    for k in (p10, p11, p12, p20, p21, p30):
        print(f"    {k} = {sol_b2[k]}")
        bphz_ms_dict[str(k)] = str(sol_b2[k])
    print("  VERIFIED: ALL beta-transform residuals (h+e<=5) == 0 AND U_MS(H*(eps),eps) == U_MS*(eps) through O(eps^4)!")
    data["bphz_to_ms_4loop"] = bphz_ms_dict
    data["kirienko_a4_exact"] = float(a4_kir.evalf())

    # 1e. Exact 5-loop MS reconstruction from arXiv:2610.01507 Eq. (2)
    om_s = 2*eps + sp.Rational(2, 3)*eps**2 + sp.Rational(10, 9)*eps**3 + sp.Rational(56, 27)*eps**4 + sp.Rational(340, 81)*eps**5
    ln_rem = sp.integrate(sp.series(2 / om_s - 1 / eps, eps, 0, 4).removeO(), eps)
    u_star_s = sp.expand(sp.series(sp.Rational(8, 3) * eps * sp.exp(ln_rem), eps, 0, 6).removeO())
    u, U = sp.symbols("u U")
    gs = list(sp.symbols("g1 g2 g3 g4 g5"))
    gam_s = sum(gs[k] * u**(k + 1) for k in range(5))
    eq_g = sp.expand(sp.series(gam_s.subs(u, u_star_s) - sp.Rational(2, 3) * eps, eps, 0, 6).removeO())
    sol_g = sp.solve([eq_g.coeff(eps, k) for k in range(1, 6)], gs, dict=True)[0]
    gam_u = sum(sol_g[g] * u**(k + 1) for k, g in enumerate(gs))
    gam_U = sp.expand(gam_u.subs(u, 4 * U))
    # Full 5-loop MS Z_nu(u, eps) via d_u ln Z_nu = -gamma_nu(u) / (u (2 eps - 3 gamma_nu(u)))
    lnZ = sp.integrate(sp.series(-gam_u / (u * (2 * eps - 3 * gam_u)), u, 0, 5).removeO(), u)
    Z_nu = sp.series(sp.exp(lnZ), u, 0, 6).removeO()
    print("\n[1e] Exact 5-loop MS reconstruction (d->inf):")
    print(f"  u*(eps)    = {u_star_s}")
    print(f"  U*(eps)    = {sp.expand(u_star_s / 4)}")
    print(f"  gamma(u)   = {gam_u}")
    print(f"  gamma(U)   = {gam_U}   (U = u/4 = h_MS/4)")
    z_terms = {}
    for n in range(1, 6):
        tn = sp.factor(sp.expand(Z_nu).coeff(u, n))
        z_terms[f"u^{n}"] = str(tn)
        print(f"  Z_nu[u^{n}]  = {tn}")
    data["ms_5loop"] = {
        "u_star": str(u_star_s),
        "gamma_u": str(gam_u),
        "gamma_U": str(gam_U),
        "gamma_U_coeffs": [str(gam_U.coeff(U, k)) for k in range(1, 6)],
        "Z_nu_terms": z_terms,
    }
    return data


# ---------------------------------------------------------------------------
# Part 2: Exact MS-scheme and monodromy anatomy of arXiv:2610.01507 omega_[1/2]
# ---------------------------------------------------------------------------

def run_part2():
    print("\n" + "=" * 78)
    print("PART 2: Exact MS-scheme & monodromy anatomy of 2610.01507 omega_[1/2](eps)")
    print("=" * 78)
    p_m = (mp.mpf(3) / 22) * (5 - mp.sqrt(3))
    p_p = (mp.mpf(3) / 22) * (5 + mp.sqrt(3))
    z_m = (mp.mpf(3) / 34) * (9 - mp.sqrt(13))
    z_p = (mp.mpf(3) / 34) * (9 + mp.sqrt(13))
    a_m = mp.mpf(5) / 34 - mp.mpf(11) / (34 * mp.sqrt(13))
    a_p = mp.mpf(5) / 34 + mp.mpf(11) / (34 * mp.sqrt(13))

    om12 = lambda e: 2 * e * (17 * e**2 - 27 * e + 9) / (22 * e**2 - 30 * e + 9)
    Ustar = lambda e: (mp.mpf(2) / 3) * e * (1 - e / z_m)**a_m * (1 - e / z_p)**a_p

    # Verify ODE d(ln U*)/deps = 2/omega_[1/2](eps)
    e0 = mp.mpf("0.2")
    dln = (mp.log(Ustar(e0 + mp.mpf("1e-15"))) - mp.log(Ustar(e0 - mp.mpf("1e-15")))) / mp.mpf("2e-15")
    ode_err = abs(dln - 2 / om12(e0))
    assert ode_err < mp.mpf("1e-20")

    R_p = 2 * p_m * (17 * p_m**2 - 27 * p_m + 9) / (44 * p_m - 30)
    U_p = Ustar(p_m)
    gam_p = mp.mpf(2) / 3 * p_m
    C_p = mp.mpf(2) / 3 * mp.sqrt(-R_p / U_p)
    U_pp = Ustar(p_p)
    U2_branch2 = (mp.mpf(2) / 3) * 2 * (2 / z_m - 1)**a_m * (2 / z_p - 1)**a_p
    om2_branch2 = om12(mp.mpf(2))

    # Verify fold expansion numerically
    de = mp.mpf("1e-14")
    fold_ratio = (mp.mpf(2) / 3 * de) / (C_p * mp.sqrt(U_p - Ustar(p_m - de)))
    assert abs(fold_ratio - 1) < mp.mpf("1e-10")

    # Verify monodromy theorem: check |phase / pi| mod 2 for winding numbers m, n in [-20, 20]
    min_pos_dist = min(
        abs(((2 * m + 1) * a_m + (2 * n + 1) * a_p) - 2 * round(float(((2 * m + 1) * a_m + (2 * n + 1) * a_p) / 2)))
        for m in range(-20, 21) for n in range(-20, 21)
    )
    # Check m=n=8 gives negative real branch (phase = 5*pi)
    neg_phase = (2 * 8 + 1) * a_m + (2 * 8 + 1) * a_p
    assert abs(neg_phase - 5) < mp.mpf("1e-40")

    # Build 12-term series of omega_[1/2] and its MS gamma_nu(U)
    f12 = [mp.mpf(1), mp.mpf(5)]
    for _ in range(10):
        f12.append(10 * f12[-1] - 22 * f12[-2])
    om12_c = [mp.mpf(2)] + [mp.mpf(2) / 3 * f12[k] / mp.mpf(3)**k for k in range(11)]
    gam12, _ = invert_omega_to_gamma(om12_c, 10)

    # Dlog-Pade near-doublet artifact table for g_12(eps) = omega_[1/2]/(2eps)
    g12 = [c / 2 for c in om12_c]
    artifact = []
    print(f"  p_- = {mp.nstr(p_m, 12)}, z_- = {mp.nstr(z_m, 12)}, p_+ = {mp.nstr(p_p, 12)}, z_+ = {mp.nstr(z_p, 12)}")
    print(f"  alpha_- = {mp.nstr(a_m, 12)} (1/a_- = {mp.nstr(1/a_m, 8)}), alpha_+ = {mp.nstr(a_p, 12)} (1/a_+ = {mp.nstr(1/a_p, 8)})")
    print(f"  Res(omega, p_-) = {mp.nstr(R_p, 12)}, U_p = {mp.nstr(U_p, 12)}, gamma_p = {mp.nstr(gam_p, 12)}, C_p = {mp.nstr(C_p, 12)}")
    print(f"  U*(p_+) = {complex(U_pp):.6f} (complex!), Branch II U*(2) = {mp.nstr(U2_branch2, 10)}, omega(2) = {mp.nstr(om2_branch2, 10)}")
    print(f"  ODE check error = {float(ode_err):.2e}, fold ratio error = {float(abs(fold_ratio-1)):.2e}")
    print(f"  Monodromy check: min dist to positive real branch (|m|,|n|<=20) = {float(min_pos_dist):.6f}; m=n=8 gives phase 5*pi (U* < 0)!")
    print("\n[2b] Dlog-Pade near-doublet artifact on omega_[1/2]/(2eps):")
    for N in [5, 6, 7, 8, 9]:
        c = g12[:N]
        cp = [c[k] * k for k in range(1, N)]
        dl = series_div(cp, c, N - 1)
        M = (N - 1) // 2
        L = (N - 2) - M
        p, q = pade_coeffs(dl, L, M)
        qr = sorted([complex(r) for r in poly_roots(q)], key=lambda z: (abs(z.imag) > 1e-6, z.real))
        poles = []
        for r in qr:
            qd = sum(q[k] * k * r**(k - 1) for k in range(1, len(q)))
            eta = -poly_eval(p, r) / qd
            poles.append((r, complex(eta)))
        s = ", ".join(f"({fmt_c(r)}, eta={e.real:+.3f})" for r, e in poles)
        print(f"  N={N} [{L}/{M}]: {s}")
        artifact.append({"N": N, "pade": f"[{L}/{M}]", "poles": [{"z": fmt_c(r), "eta": float(e.real)} for r, e in poles]})

    return {
        "p_minus": float(p_m), "z_minus": float(z_m),
        "p_plus": float(p_p), "z_plus": float(z_p),
        "alpha_minus": float(a_m), "inv_alpha_minus": float(1 / a_m),
        "alpha_plus": float(a_p), "inv_alpha_plus": float(1 / a_p),
        "residue_p_minus": float(R_p),
        "U_p": float(U_p), "gamma_p": float(gam_p), "C_p": float(C_p),
        "U_p_plus": [float(U_pp.real), float(U_pp.imag)],
        "branch2_U2": float(U2_branch2), "branch2_omega2": float(om2_branch2),
        "gamma12_coeffs_1_to_10": [str(mp.nstr(x, 12)) for x in gam12],
        "dlog_artifact": artifact,
        "monodromy_min_dist_to_positive_real": float(min_pos_dist),
    }


# ---------------------------------------------------------------------------
# Part 3: Full 5-loop continuation suite, non-decidability family & controls
# ---------------------------------------------------------------------------

def run_part3():
    print("\n" + "=" * 78)
    print("PART 3: 5-loop continuation suite, non-decidability proof & control table")
    print("=" * 78)
    g_c = [mp.mpf(1), mp.mpf(1) / 3, mp.mpf(5) / 9, mp.mpf(28) / 27, mp.mpf(170) / 81]
    gam_c = [mp.mpf(1), mp.mpf(1) / 2, mp.mpf(7) / 8, mp.mpf(17) / 8, mp.mpf(781) / 128]
    gp_c = [gam_c[k] * (k + 1) for k in range(5)]
    ust_c = [mp.mpf(1), -mp.mpf(1) / 3, -mp.mpf(1) / 6, -mp.mpf(1) / 6, -mp.mpf(49) / 216]
    f_c = [mp.mpf(1), mp.mpf(5), mp.mpf(28), mp.mpf(170)]
    data = {}

    # 3a. Plain truncated MS gamma_nu(U)
    trunc_rows = []
    print("\n[3a] Plain truncated MS gamma_nu(U) at eps = 2 (orders 1..5):")
    for L in range(1, 6):
        pU = [mp.mpf(0)] + gam_c[:L]
        u2 = mp.findroot(lambda u: poly_eval(pU, u) - mp.mpf(4) / 3, mp.mpf("0.3"))
        om2 = 3 * u2 * sum((k + 1) * gam_c[k] * u2**k for k in range(L))
        trunc_rows.append({"order": L, "U_star_2": float(u2), "omega_2": float(om2)})
        print(f"  L={L}: U*(2) = {float(u2):.6f}, omega(2) = {float(om2):.6f} (smooth, real, omega>0 for all eps>0)")
    data["truncated_ms_gamma"] = trunc_rows

    # 3b. Pade of MS gamma_nu(U)/U (all L+M <= 4)
    gam_pade_rows = []
    print("\n[3b] Pade U*[L/M](U) of MS gamma_nu(U) (all L+M <= 4):")
    for tot in range(1, 5):
        for M in range(0, tot + 1):
            L = tot - M
            p, q = pade_coeffs(gam_c, L, M)
            pU = [mp.mpf(0)] + p
            pU_d, q_d = poly_deriv(pU), poly_deriv(q)
            deg = max(len(pU_d) + len(q), len(pU) + len(q_d)) - 1
            num_d = [mp.mpf(0)] * deg
            for i, a in enumerate(pU_d):
                for j, b in enumerate(q): num_d[i + j] += a * b
            for i, a in enumerate(pU):
                for j, b in enumerate(q_d): num_d[i + j] -= a * b
            qr = [complex(r) for r in poly_roots(q)]
            pos_poles = sorted([r.real for r in qr if abs(r.imag) < 1e-8 and r.real > 0])
            u_lim = pos_poles[0] if pos_poles else None
            crit_real = sorted([complex(r).real for r in poly_roots(num_d) if abs(complex(r).imag) < 1e-8 and 0 < complex(r).real < (u_lim or 1e6)])
            assert not crit_real
            hi = mp.mpf(u_lim) * (1 - mp.mpf("1e-12")) if u_lim else mp.mpf(5)
            u2 = mp.findroot(lambda u: poly_eval(pU, u) / poly_eval(q, u) - mp.mpf(4) / 3, (mp.mpf("0.01"), hi), solver="anderson")
            om2 = 3 * u2 * poly_eval(num_d, u2) / (poly_eval(q, u2) ** 2)
            bps = sorted([complex(mp.mpf("1.5") * poly_eval(pU, r) / poly_eval(q, r)) for r in poly_roots(num_d)], key=lambda z: abs(z))
            bp = bps[0] if bps else None
            row = {
                "order": tot + 1, "pade": f"[{L}/{M}]",
                "U_pole": u_lim, "U_star_2": float(u2), "omega_2": float(om2),
                "nearest_bp": [bp.real, bp.imag] if bp else None,
            }
            gam_pade_rows.append(row)
            bp_s = fmt_c(bp) if bp else "inf"
            up_s = f"{u_lim:.5f}" if u_lim else "none"
            print(f"  ord={tot+1} [{L}/{M}]: U_pole={up_s:>7s} | U*(2)={float(u2):.5f} | om(2)={float(om2):8.4f} | nearest BP={bp_s}")
    data["pade_ms_gamma"] = gam_pade_rows

    # 3c. Pade of g(eps)=omega/(2eps) (all L+M <= 4, M>=1)
    g_pade_rows = []
    print("\n[3c] Pade [L/M] of g(eps) = omega(eps)/(2 eps):")
    for tot in range(1, 5):
        for M in range(1, tot + 1):
            L = tot - M
            p, q = pade_coeffs(g_c, L, M)
            qr = sorted([complex(r) for r in poly_roots(q)], key=lambda z: (abs(z.imag) > 1e-8, z.real))
            pos_poles = [r.real for r in qr if abs(r.imag) < 1e-8 and r.real > 0]
            g_pade_rows.append({"order": tot + 1, "pade": f"[{L}/{M}]", "poles": [fmt_c(r) for r in qr], "first_pos_pole": pos_poles[0] if pos_poles else None})
            print(f"  ord={tot+1} [{L}/{M}]: poles={[fmt_c(r) for r in qr]}")
    data["pade_omega_over_2eps"] = g_pade_rows

    # 3d. Dlog-Pade of g(eps), U*(eps)/(2eps/3), gamma_nu'(U)
    dlog_data = {}
    for name, cc in [("g(eps)", g_c), ("U*(eps)/(2eps/3)", ust_c), ("gamma_nu'(U)", gp_c)]:
        cp = [cc[k] * k for k in range(1, 5)]
        dl = series_div(cp, cc, 4)
        rows = []
        print(f"\n[3d] Dlog-Pade of {name} (eta in (1 - z/z_c)^(-eta)):")
        for tot in range(1, 4):
            for M in range(1, tot + 1):
                L = tot - M
                p, q = pade_coeffs(dl, L, M)
                qr = sorted([complex(r) for r in poly_roots(q)], key=lambda z: (abs(z.imag) > 1e-7, z.real))
                info = []
                for r in qr:
                    qd = sum(q[k] * k * r**(k - 1) for k in range(1, len(q)))
                    eta = -poly_eval(p, r) / qd
                    info.append({"z_c": fmt_c(r), "eta_re": float(eta.real), "eta_im": float(eta.imag)})
                rows.append({"pade": f"[{L}/{M}]", "poles": info})
                print(f"  [{L}/{M}]: " + ", ".join(f"({x['z_c']}, eta={x['eta_re']:+.4f})" for x in info))
        dlog_data[name] = rows
    data["dlog_pade"] = dlog_data

    # 3e. Shafer quadratic Hermite-Pade of gamma_nu(U)/U + 6/7-loop predictions
    shafer_rows = []
    print("\n[3e] Shafer quadratic Hermite-Pade of MS gamma_nu(U)/U (5-loop):")
    for trip in [(1, 1, 1), (0, 2, 1), (2, 0, 1), (1, 0, 2), (0, 1, 2)]:
        P, Q, R, D = shafer_fit(gam_c, *trip)
        dr = [complex(r) for r in poly_roots(D)]
        pos_d = sorted([z.real for z in dr if abs(z.imag) < 1e-7 and z.real > 0])
        uc = pos_d[0]
        fc = float(-poly_eval(Q, uc) / (2 * poly_eval(R, uc)))
        ec = 1.5 * uc * fc
        # Extend Taylor coeffs to order 8 (a_6, a_7, a_8)
        fseq = list(gam_c)
        for k in range(5, 8):
            s = P[k] if k < len(P) else mp.mpf(0)
            for i in range(1, min(k, len(Q) - 1) + 1): s += Q[i] * fseq[k - i]
            for i in range(1, k): s += R[0] * fseq[i] * fseq[k - i]
            for i in range(1, min(k, len(R) - 1) + 1):
                for j in range(k - i + 1): s += R[i] * fseq[j] * fseq[k - i - j]
            fseq.append(-s / (Q[0] + 2 * R[0] * fseq[0]))
        om_s = gamma_to_omega(fseq, 8)
        f4 = float(om_s[5] * mp.mpf("1.5") * mp.mpf(3)**4)
        f5 = float(om_s[6] * mp.mpf("1.5") * mp.mpf(3)**5)
        row = {"deg": list(trip), "U_c": uc, "eps_c": ec, "a_6": float(fseq[5]), "f_4": f4, "f_5": f5}
        shafer_rows.append(row)
        print(f"  {str(trip):9s}: U_c={uc:.5f}, eps_c={ec:.5f} | a_6={float(fseq[5]):.4f}, f_4={f4:.2f}, f_5={f5:.2f}")
    data["shafer_ms_gamma"] = shafer_rows

    # 3f. Pade-Borel-Leroy pole table for g(eps), gamma_nu(U)/U, U*(eps)/(2eps/3)
    borel_rows = []
    print("\n[3f] Pade-Borel-Leroy poles (positive real pole = direct Laplace obstruction / PV ambiguity):")
    for name, cc in [("g(eps)", g_c), ("gamma_nu(U)/U", gam_c), ("U*(eps)/(2eps/3)", ust_c)]:
        for bv in [0.0, 0.5, 1.0, 2.0, 3.0]:
            b = mp.mpf(bv)
            bc = [cc[k] / mp.gamma(k + b + 1) for k in range(5)]
            p31 = [fmt_c(complex(r)) for r in poly_roots(pade_coeffs(bc, 3, 1)[1])]
            p22 = sorted([fmt_c(complex(r)) for r in poly_roots(pade_coeffs(bc, 2, 2)[1])])
            p13 = sorted([fmt_c(complex(r)) for r in poly_roots(pade_coeffs(bc, 1, 3)[1])])
            borel_rows.append({"series": name, "b": bv, "[3/1]": p31, "[2/2]": p22, "[1/3]": p13})
            print(f"  {name:16s} b={bv}: [3/1]={p31}, [2/2]={p22}, [1/3]={p13}")
    data["borel_leroy_poles"] = borel_rows

    # 3g. Exact 2F1 matches to f(x) = 1 + 5x + 28x^2 + 170x^3
    # Recall coeff of x^n in 2F1(a, b; c; z x) is (a)_n (b)_n / ((c)_n n!) * z^n,
    # so ratio f[n]/f[n-1] = z * (a+n-1)*(b+n-1) / ((c+n-1)*n).
    a_s, b_s, c_s, z_s = sp.symbols("a b c z")
    sol_f1 = sp.solve([z_s * a_s / c_s - 5, z_s * (a_s + 1) / (c_s + 1) - sp.Rational(28, 5), z_s * (a_s + 2) / (c_s + 2) - sp.Rational(170, 28)], [a_s, c_s, z_s])[0]
    sol_f2 = sp.solve([z_s * a_s * b_s - 5, z_s * (a_s + 1) * (b_s + 1) / 4 - sp.Rational(28, 5), z_s * (a_s + 2) * (b_s + 2) / 9 - sp.Rational(170, 28)], [a_s, b_s, z_s])[0]
    f2_a, f2_b, f2_z = complex(sol_f2[0].evalf()), complex(sol_f2[1].evalf()), float(sol_f2[2].evalf())
    f2_ec = 3.0 / f2_z
    # Verify Taylor series of both 2F1 solutions explicitly!
    x_chk = sp.Symbol("x")
    chk1 = [1] + [sp.simplify(sol_f1[2]**n * sp.rf(sol_f1[0], n) / sp.rf(sol_f1[1], n)) for n in range(1, 4)]
    chk2 = [1] + [sp.simplify(sol_f2[2]**n * sp.rf(sol_f2[0], n) * sp.rf(sol_f2[1], n) / sp.factorial(n)**2) for n in range(1, 4)]
    assert chk1 == [1, 5, 28, 170] and chk2 == [1, 5, 28, 170], f"2F1 check failed: {chk1}, {chk2}"
    # Check several integer c values for 2F1(a, b; c; z x):
    hyp_c_scan = []
    for cv in [1, 2, 3, 4, 10]:
        sc = sp.solve([z_s * a_s * b_s / cv - 5, z_s * (a_s+1)*(b_s+1)/(2*(cv+1)) - sp.Rational(28,5), z_s * (a_s+2)*(b_s+2)/(3*(cv+2)) - sp.Rational(170,28)], [a_s, b_s, z_s])[0]
        zc = float(sc[2].evalf())
        hyp_c_scan.append({"c": cv, "z": zc, "eps_c": 3.0 / zc, "a": [float(complex(sc[0].evalf()).real), float(complex(sc[0].evalf()).imag)]})
    print(f"\n[3g] Exact 2F1 matches to f(x)=1+5x+28x^2+170x^3 (Taylor-verified!):")
    print(f"  2F1(11/3, 1; 22/3; 10x): sing at eps_c = 3/10 = 0.30000, c-a-1 = +8/3 (finite cusp)")
    print(f"  2F1({f2_a.real:.5f}{f2_a.imag:+.5f}i, {f2_b.real:.5f}{f2_b.imag:+.5f}i; 1; (1039/140)x): eps_c = 420/1039 = {f2_ec:.5f} (singular below 0.41!)")
    for row in hyp_c_scan:
        print(f"    c={row['c']:2d}: z={row['z']:.5f}, eps_c={row['eps_c']:.5f}")
    data["hyp2f1_f"] = {
        "a1_c_z": [str(sol_f1[0]), str(sol_f1[1]), str(sol_f1[2])],
        "eps_c_1": 0.3,
        "ab1_a": [f2_a.real, f2_a.imag], "ab1_b": [f2_b.real, f2_b.imag],
        "ab1_z_exact": str(sol_f2[2]), "ab1_z": f2_z,
        "eps_c_2": f2_ec,
        "c_scan": hyp_c_scan,
    }

    # 3h. Constructive 5-loop non-decidability family:
    #     gamma(U) = A * (1 - (1 - U/U_c)^theta) + B*U + D*U^2 + E*U^3
    #     With correct binomial signs: coeff of U^k in A*(1-(1-U/U_c)^theta) is -A * binom(theta, k) * (-1/U_c)^k
    r45 = mp.mpf(781) / 272
    fam_rows = []
    print("\n[3h] Exact 5-loop non-decidability family A*(1-(1-U/U_c)^theta) + B*U + D*U^2 + E*U^3:")
    for th in [-1.0, -0.5, -0.25, -0.1, 0.0, 0.2, 0.5, 0.75, 0.9, 1.5]:
        if th == 0.0:
            Uc = mp.mpf(4) / (5 * r45)
            A = gam_c[3] * 4 * Uc**4
            B = 1 - A / Uc
            D = gam_c[1] - A / (2 * Uc**2)
            E = gam_c[2] - A / (3 * Uc**3)
            gfn = lambda u, A=A, Uc=Uc, B=B, D=D, E=E: -A * mp.log(1 - u / Uc) + B * u + D * u**2 + E * u**3
            gpfn = lambda u, A=A, Uc=Uc, B=B, D=D, E=E: A / (Uc - u) + B + 2 * D * u + 3 * E * u**2
            chk = [B + A / Uc, D + A / (2 * Uc**2), E + A / (3 * Uc**3), A / (4 * Uc**4), A / (5 * Uc**5)]
        else:
            theta = mp.mpf(th)
            Uc = (4 - theta) / (5 * r45)
            c4_unit = -mp.binomial(theta, 4) * (-1 / Uc)**4
            A = gam_c[3] / c4_unit
            c1_u = -mp.binomial(theta, 1) * (-1 / Uc)**1
            c2_u = -mp.binomial(theta, 2) * (-1 / Uc)**2
            c3_u = -mp.binomial(theta, 3) * (-1 / Uc)**3
            c5_u = -mp.binomial(theta, 5) * (-1 / Uc)**5
            B = 1 - A * c1_u
            D = gam_c[1] - A * c2_u
            E = gam_c[2] - A * c3_u
            gfn = lambda u, A=A, Uc=Uc, th=theta, B=B, D=D, E=E: A * (1 - (1 - u / Uc)**th) + B * u + D * u**2 + E * u**3
            gpfn = lambda u, A=A, Uc=Uc, th=theta, B=B, D=D, E=E: A * th / Uc * (1 - u / Uc)**(th - 1) + B + 2 * D * u + 3 * E * u**2
            chk = [B + A * c1_u, D + A * c2_u, E + A * c3_u, A * c4_unit, A * c5_u]
        err = max(abs(chk[i] - gam_c[i]) for i in range(5))
        assert err < mp.mpf("1e-45"), f"Match failed at th={th}: err={err}"
        us = [Uc * mp.mpf(j) / 400 for j in range(1, 400)]
        min_gp = min(gpfn(u) for u in us)
        if min_gp < 0:
            idx = [gpfn(u) < 0 for u in us].index(True)
            um = mp.findroot(gpfn, (us[max(0, idx - 1)], us[idx]), solver="anderson")
            ec = float(1.5 * gfn(um))
            cls = "Case IV (turning pt)"
            om2 = None
        elif th <= 0:
            u2 = mp.findroot(lambda u: gfn(u) - mp.mpf(4) / 3, (mp.mpf("0.01"), Uc * (1 - mp.mpf("1e-18"))), solver="anderson")
            ec = None
            om2 = float(3 * u2 * gpfn(u2))
            cls = f"Case {'II (log)' if th == 0 else 'I (smooth)'} om(2)={om2:.2f}"
        else:
            ec = float(1.5 * (A + B * Uc + D * Uc**2 + E * Uc**3))
            om2 = None
            cls = f"Case III (fold) eps_c={ec:.4f}"
        fam_rows.append({"theta": th, "U_c": float(Uc), "A": float(A), "B": float(B), "D": float(D), "E": float(E), "eps_c": ec, "omega_2": om2, "min_gp": float(min_gp), "max_coeff_err": float(err), "regime": cls})
        print(f"  theta={th:+5.2f}: U_c={float(Uc):.5f}, min_g'={float(min_gp):+.3f}, err={float(err):.0e} | {cls}")

    # Explicit Case IV polynomial: gamma = sum_{k=1}^5 a_k U^k - C U^6 (e.g. C = 250)
    C_sn = mp.mpf(250)
    gp_sn = lambda u: sum((k + 1) * gam_c[k] * u**k for k in range(5)) - 6 * C_sn * u**5
    g_sn = lambda u: sum(gam_c[k] * u**(k + 1) for k in range(5)) - C_sn * u**6
    um_sn = mp.findroot(gp_sn, (mp.mpf("0.1"), mp.mpf("0.3")), solver="anderson")
    ec_sn = float(1.5 * g_sn(um_sn))
    print(f"  Case IV polynomial (-250 U^6): exact 5-loop match, saddle-node at U_m={float(um_sn):.5f}, eps_SN={ec_sn:.5f} (omega->0+, complex for eps>eps_SN!)")
    data["nondecidability_family"] = fam_rows
    data["case_IV_poly"] = {"C": 250.0, "U_m": float(um_sn), "eps_SN": ec_sn}

    # 3i. Synthetic ground-truth control benchmarks (N=5 Dlog-Pade [2/1] of gamma_nu', Shafer [1,1,1] & [0,2,1], and N=3..5 diag Pade BP)
    controls = [
        ("ACTUAL d->inf 5-loop MS", gam_c),
        ("Case I: U*(1-4U)^(-1/2) [SMOOTH]", [mp.binomial(-mp.mpf("0.5"), k) * (-4)**k for k in range(5)]),
        ("Case Ia: U*(1-4.5U)^(-0.1) [SMOOTH]", [mp.binomial(-mp.mpf("0.1"), k) * (-mp.mpf("4.5"))**k for k in range(5)]),
        ("Case Ib: U*(1-5U)^(-0.05) [SMOOTH]", [mp.binomial(-mp.mpf("0.05"), k) * (-5)**k for k in range(5)]),
        ("Case II: -ln(1-4U)/4 [SMOOTH]", [mp.mpf(4)**k / (k + 1) for k in range(5)]),
        ("Case III: (1-sqrt(1-4U))/2 [ec=0.75]", [-mp.mpf("0.5") * mp.binomial(mp.mpf("0.5"), k + 1) * (-4)**(k + 1) for k in range(5)]),
        ("Case IIIb: 0.28(1-(1-4.5U)^0.8)[.42]", [-mp.mpf("0.28") * mp.binomial(mp.mpf("0.8"), k + 1) * (-mp.mpf("4.5"))**(k + 1) for k in range(5)]),
    ]
    ctrl_rows = []
    print("\n[3i] Synthetic ground-truth control benchmarks (all at N=5 loops):")
    for label, gc in controls:
        gp = [gc[k] * (k + 1) for k in range(5)]
        dl = series_div([gp[k] * k for k in range(1, 5)], gp, 4)
        p, q = pade_coeffs(dl, 2, 1)
        rc = -q[0] / q[1]
        eta = -poly_eval(p, rc) / q[1]
        sh_out = {}
        for trip_s, trip in [("111", (1, 1, 1)), ("021", (0, 2, 1))]:
            res = shafer_fit(gc, *trip)
            if res is None:
                sh_out[trip_s] = "singular"
            else:
                P, Q, R, D = res
                dr = [complex(r) for r in poly_roots(D)]
                rr = [complex(r) for r in poly_roots(R)]
                pd = sorted([z.real for z in dr if abs(z.imag) < 1e-7 and z.real > 0])
                pr = sorted([z.real for z in rr if abs(z.imag) < 1e-7 and z.real > 0])
                if pr and (not pd or pr[0] < pd[0]):
                    sh_out[trip_s] = f"P:{pr[0]:.4f}"
                elif pd:
                    rv = poly_eval(R, pd[0])
                    if abs(rv) < mp.mpf("1e-25"):
                        sh_out[trip_s] = f"BP/P:{pd[0]:.4f}"
                    else:
                        ec = 1.5 * pd[0] * float(-poly_eval(Q, pd[0]) / (2 * rv))
                        sh_out[trip_s] = f"BP:{pd[0]:.4f}(e={ec:.4f})"
                else:
                    sh_out[trip_s] = "none"
        ctrl_rows.append({"model": label, "dlog21_Uc": float(rc), "dlog21_eta": float(eta), "shafer_111": sh_out["111"], "shafer_021": sh_out["021"]})
        print(f"  {label:38s}: dlog[2/1]=({float(rc):.4f}, eta={float(eta):.3f}) | Sh[111]={sh_out['111']:>16s} | Sh[021]={sh_out['021']:>16s}")
    data["control_benchmarks_N5"] = ctrl_rows
    return data


# ---------------------------------------------------------------------------
# Part 4: Finite-d / d=3 two-loop (eps, Delta) stability analysis (0407067)
# ---------------------------------------------------------------------------

def run_part4():
    print("\n" + "=" * 78)
    print("PART 4: Two-loop (eps, Delta) stability audit (arXiv:nlin/0407067 Eqs. 86-87)")
    print("=" * 78)
    # Exact symbolic derivation of gamma_nu, gamma_{D_2}, Tr(omega), and Det(omega)
    # directly from Z_nu and Z_{D_2} (Eqs. (63)-(64) / (Znu), (ZD) of arXiv:nlin/0407067),
    # verifying Eqs. (86)-(87) ((tr), (det)) of arXiv:nlin/0407067.
    u1, u2, eps, zeta, Rs, s = sp.symbols("u1 u2 eps zeta R s")
    Znu = (1 - u1/eps + u2/(zeta*eps)
           - sp.Rational(1, 2)*((4*zeta + 3)/((2 + zeta)*eps) + (2*zeta + 1)/(zeta*eps**2))*u1**2
           - ((5*zeta + 3)/(eps*(1 - zeta)) + 2/((1 - zeta)*eps**2))*u1*u2
           - sp.Rational(1, 2)*(1/(zeta*eps) + 1/(zeta**2*eps**2))*u2**2
           + (1/eps)*(u1**2 + 4*u1*u2/(1 - zeta) - u2**2/zeta)*Rs)
    ZD = (1 - u1**2/(eps*u2*(2 + zeta)) - 2*u1/eps + u2/(zeta*eps)
          + (zeta*(13 + 19*zeta)/(2*(3 + zeta)*(2 + zeta)*eps) + (2*zeta + 1)/((3 + zeta)*(2 + zeta)*eps**2))*u1**3/u2
          - sp.Rational(1, 2)*((34*zeta + 19 + 6*zeta**2)/((2 + zeta)*eps) + (zeta + 4)*(2*zeta + 1)/(zeta*(2 + zeta)*eps**2))*u1**2
          - sp.Rational(1, 2)*((13 + 31*zeta)/(eps*(1 - zeta)) + 2*(4*zeta + 1)/((1 - zeta)*zeta*eps**2))*u1*u2
          - sp.Rational(1, 2)*(3/(zeta*eps) + 1/(zeta**2*eps**2))*u2**2
          + (1/eps)*(2*u1**3/(u2*(3 + zeta)) + 3*u1**2 + 6*u1*u2/(1 - zeta) - u2**2/zeta)*(Rs - 1))

    def split_lnZ(Z):
        Zs = sp.expand(Z.subs({u1: u1 * s, u2: u2 * s}))
        z1 = sp.expand(Zs.coeff(s, 1))
        z2 = sp.expand(Zs.coeff(s, 2))
        return z1, sp.expand(z2 - z1**2 / 2)

    ln1_nu, ln2_nu = split_lnZ(Znu)
    ln1_D, ln2_D = split_lnZ(ZD)
    D1 = lambda f: sp.simplify(-2*eps*u1*sp.diff(f, u1) + 2*zeta*eps*u2*sp.diff(f, u2))
    gnu_1, gD2_1 = D1(ln1_nu), D1(ln1_D)
    D2 = lambda f: sp.simplify(3*gnu_1*u1*sp.diff(f, u1) + (3*gnu_1 - gD2_1)*u2*sp.diff(f, u2))
    gnu_2, gD2_2 = sp.simplify(D1(ln2_nu) + D2(ln1_nu)), sp.simplify(D1(ln2_D) + D2(ln1_D))
    assert eps not in gnu_2.free_symbols and eps not in gD2_2.free_symbols
    gnu_ex, gD2_ex = gnu_1 + gnu_2, gD2_1 + gD2_2
    # Compare with printed Eqs. (82)-(83) ((gnu2), (gD)) of arXiv:nlin/0407067 (flags minor printed typos!)
    gnu_pr = 2*(u1 + u2) + 2*(4*zeta + 3)*u1**2/(2 + zeta) + 2*(5*zeta + 3)*u1*u2 - 4*Rs*(u1 + u2)**2
    gD2_pr = (2*(u1 + u2)**2/u2 - zeta*(13 + 19*zeta)*u1**3/((2 + zeta)*u2)
              + 2*(34*zeta + 19 + 6*zeta**2)*u1**2/(2 + zeta) - 6*u1**2
              + (13 + 31*zeta)*u1*u2 + 4*(1 - Rs)*(u1 + u2)**3/u2)
    diff_gnu = sp.factor(gnu_ex - gnu_pr)
    diff_gD2 = sp.factor(gD2_ex - gD2_pr)
    # Fast exact symbolic perturbation theory for fixed point & stability matrix:
    # beta = b^(1)(u) + b^(2)(u), u* = u0 + du => du = -J1(u0)^{-1} b^(2)(u0)
    b1_1 = u1 * (-2*eps + 3*gnu_1)
    b2_1 = u2 * (2*zeta*eps - gD2_1 + 3*gnu_1)
    b1_2 = 3 * u1 * gnu_2
    b2_2 = u2 * (3*gnu_2 - gD2_2)
    u1_0 = eps / 3 - eps / (9 * (1 + zeta))
    u2_0 = eps / (9 * (1 + zeta))
    sub0 = {u1: u1_0, u2: u2_0}
    J1_sym = sp.Matrix([[sp.diff(b1_1, u1), sp.diff(b1_1, u2)], [sp.diff(b2_1, u1), sp.diff(b2_1, u2)]])
    J1_0 = J1_sym.subs(sub0).applyfunc(sp.simplify)
    b2_0 = sp.Matrix([b1_2.subs(sub0), b2_2.subs(sub0)]).applyfunc(sp.simplify)
    du = (-J1_0.inv() * b2_0).applyfunc(sp.simplify)
    # J(u*) = J1(u0) + J2(u0) + (du . grad) J1(u0) + O(eps^3)
    J2_0 = sp.Matrix([[sp.diff(b1_2, u1), sp.diff(b1_2, u2)], [sp.diff(b2_2, u1), sp.diff(b2_2, u2)]]).subs(sub0).applyfunc(sp.simplify)
    dJ1 = sp.Matrix([[du[0]*sp.diff(J1_sym[i, j], u1) + du[1]*sp.diff(J1_sym[i, j], u2) for j in range(2)] for i in range(2)]).subs(sub0).applyfunc(sp.simplify)
    J_tot = (J1_0 + J2_0 + dJ1).applyfunc(sp.simplify)
    tr_ex = sp.simplify(J_tot.trace())
    det_ex = sp.simplify(sp.series(J_tot.det(), eps, 0, 4).removeO())
    tr_p = sp.Rational(2, 3)*(3*zeta + 4)*eps - sp.Rational(4, 9)*(3*zeta + 3 + 2*Rs)*eps**2
    det_p = sp.Rational(4, 3)*(3*zeta + 2)*eps**2 - sp.Rational(4, 9)*(2*Rs + 1)*(3*zeta + 2)*eps**3
    assert sp.simplify(tr_ex - tr_p) == 0 and sp.simplify(det_ex - det_p) == 0
    print(f"  EXACT symbolic verification from Eqs. (63)-(64) ((Znu), (ZD)): Tr_diff = 0, Det_diff = 0, eps-free = True!")
    print(f"  Printed-equation typos caught in arXiv:nlin/0407067: exact-printed Eq. (82) = {diff_gnu}, Eq. (83) = {diff_gD2}")
    # Also verify printed NP-scheme Eqs. (88)-(89) ((gnu1)-(gD1)) typo (-4*(2R+1) vs exact -2*(2R+1))
    cc_s = sp.Symbol("c")
    Dd = zeta * eps
    gnu_np = (2 + 3*Dd - cc_s*eps)*u1 + (2 + cc_s*Dd + 3*Dd)*u2 - 2*(u1 + u2)**2*(2*Rs + 1)
    gD_np = (u1**2/u2*(2 + (7 - cc_s)*Dd + (4 - 2*cc_s)*eps) + 2*(2 + 5*Dd + (2 - cc_s)*eps)*u1
             + (2 + (3 + cc_s)*Dd)*u2 - 2*(u1 + u2)**3*(2*Rs + 1)/u2)
    b1_n1, b2_n1 = u1*(-2*eps + 3*2*(u1 + u2)), u2*(2*Dd - 2*(u1 + u2)**2/u2 + 3*2*(u1 + u2))
    b1_n2, b2_n2 = 3*u1*(gnu_np - 2*(u1 + u2)), u2*(3*(gnu_np - 2*(u1 + u2)) - (gD_np - 2*(u1 + u2)**2/u2))
    J1n = sp.Matrix([[sp.diff(b1_n1, u1), sp.diff(b1_n1, u2)], [sp.diff(b2_n1, u1), sp.diff(b2_n1, u2)]])
    J1n0 = J1n.subs(sub0).applyfunc(sp.simplify)
    b2n0 = sp.Matrix([b1_n2.subs(sub0), b2_n2.subs(sub0)]).applyfunc(sp.simplify)
    dun = (-J1n0.inv() * b2n0).applyfunc(sp.simplify)
    J2n0 = sp.Matrix([[sp.diff(b1_n2, u1), sp.diff(b1_n2, u2)], [sp.diff(b2_n2, u1), sp.diff(b2_n2, u2)]]).subs(sub0).applyfunc(sp.simplify)
    dJ1n = sp.Matrix([[dun[0]*sp.diff(J1n[i, j], u1) + dun[1]*sp.diff(J1n[i, j], u2) for j in range(2)] for i in range(2)]).subs(sub0).applyfunc(sp.simplify)
    Jnp = (J1n0 + J2n0 + dJ1n).applyfunc(sp.simplify)
    assert sp.simplify(Jnp.trace() - tr_p) == 0 and sp.simplify(sp.series(Jnp.det() - det_p, eps, 0, 4).removeO()) == 0
    print("  NP-scheme Eqs. (88)-(89) ((gnu1)-(gD1)) verified with -2*(2R+1) (printed -4*(2R+1)): Tr_diff = 0, Det_diff = 0 (c-independent)!")

    # Small-eps asymptotic of eigenvalues at fixed Delta > 0 (confirming real positive node for small eps
    # and matching exact d -> 2+ pole Res(lambda, d=2) = -2/3 from Part 1)
    Delta_p = sp.Symbol("Delta", positive=True)
    eps_p = sp.Symbol("eps_p", positive=True)
    Tr_D = sp.Rational(2, 3)*(3*Delta_p + 4*eps_p) - sp.Rational(4, 9)*(3*Delta_p*eps_p + (3 + 2*Rs)*eps_p**2)
    Det_D = (3*Delta_p + 2*eps_p)*(sp.Rational(4, 3)*eps_p - sp.Rational(4, 9)*(2*Rs + 1)*eps_p**2)
    Disc_D = sp.expand(Tr_D**2 - 4*Det_D)
    w_minus_ser = sp.simplify(sp.series((Tr_D - sp.sqrt(Disc_D))/2, eps_p, 0, 3).removeO())
    w_plus_ser = sp.simplify(sp.series((Tr_D + sp.sqrt(Disc_D))/2, eps_p, 0, 3).removeO())
    assert sp.simplify(w_minus_ser - (2*eps_p + (sp.Rational(2, 3)/Delta_p + sp.Rational(2, 3)*(1 - 2*Rs))*eps_p**2)) == 0
    assert sp.simplify(w_plus_ser.coeff(eps_p, 0) - 2*Delta_p) == 0

    # Exact critical thresholds where Tr(eps=2) = 0
    R_exact = sp.Rational(-168, 1000)
    d_crit_eps2 = float(2 + 2 * sp.solve(Tr_D.subs({eps_p: 2, Rs: R_exact}), Delta_p)[0])
    R_crit_d3_eps2 = float(sp.solve(Tr_D.subs({eps_p: 2, Delta_p: sp.Rational(1, 2)}), Rs)[0])
    assert abs(d_crit_eps2 - 3.792) < 1e-12 and abs(R_crit_d3_eps2 - (-0.09375)) < 1e-12

    # Compare Eq. (85) (O(eps^2)-expanded eigenvalues) with quadratic roots of Eqs. (86)-(87) at d=3, eps=2, R=-0.168
    rad_85 = 9*zeta**2 - 12*zeta - 8
    om_85_p = ((zeta + sp.Rational(4, 3) + sp.sqrt(rad_85)/3)*eps
               + sp.Rational(2, 9)*(-3 - 2*Rs - 3*zeta + (4*(1 + 3*zeta)*Rs - 6 - 12*zeta - 9*zeta**2)/sp.sqrt(rad_85))*eps**2)
    om_85_d3_eps2 = complex(om_85_p.subs({zeta: sp.Rational(1, 4), eps: 2, Rs: R_exact}).evalf())

    ver = {
        "tr_diff_symbolic": "0",
        "det_diff_symbolic": "0",
        "exact_minus_printed_eq82_gnu2": str(diff_gnu),
        "exact_minus_printed_eq83_gD": str(diff_gD2),
        "np_scheme_typo_eqs88_89": "printed -4*(2R+1) in Eqs. (88)-(89) ((gnu1)-(gD1)) vs exact -2*(2R+1)",
        "fixed_Delta_small_eps_omega_minus": str(w_minus_ser),
        "fixed_Delta_small_eps_omega_plus": str(w_plus_ser),
        "d_crit_Tr0_at_eps2_R_m0168": d_crit_eps2,
        "R_crit_Tr0_at_d3_eps2": R_crit_d3_eps2,
        "eq85_expanded_at_d3_eps2": [om_85_d3_eps2.real, abs(om_85_d3_eps2.imag)],
    }

    def disc_pos_roots(Delta_val, R_val):
        """Return sorted positive real roots of Disc(eps) = Tr(eps)^2 - 4*Det(eps) = 0 at fixed Delta, R."""
        D_mp, R_mp = mp.mpf(str(Delta_val)), mp.mpf(str(R_val))
        # Tr = c0 + c1*e + c2*e^2; Det = d1*e + d2*e^2 + d3*e^3
        c0 = 2 * D_mp
        c1 = mp.mpf(8) / 3 - mp.mpf(4) / 3 * D_mp
        c2 = -mp.mpf(4) / 9 * (3 + 2 * R_mp)
        d1 = 4 * D_mp
        d2 = mp.mpf(8) / 3 - mp.mpf(4) / 3 * D_mp * (2 * R_mp + 1)
        d3 = -mp.mpf(8) / 9 * (2 * R_mp + 1)
        # Disc = c0^2 + (2*c0*c1 - 4*d1)*e + (c1^2 + 2*c0*c2 - 4*d2)*e^2 + (2*c1*c2 - 4*d3)*e^3 + c2^2*e^4
        coeffs_desc = [
            c2**2,
            2 * c1 * c2 - 4 * d3,
            c1**2 + 2 * c0 * c2 - 4 * d2,
            2 * c0 * c1 - 4 * d1,
            c0**2,
        ]
        rts = mp.polyroots(coeffs_desc, maxsteps=250, extraprec=50)
        pos = sorted([r.real for r in rts if abs(r.imag) < mp.mpf("1e-30") and r.real > 0])
        return pos

    # Stability crossings & node-to-focus transition vs d (fixed Delta = (d-2)/2) at R = -0.168
    R = -0.168
    rows_d = []
    print("\n[4a] Node-to-focus (Disc=0), Hopf (Tr=0), and saddle-node (Det=0) crossings for fixed Delta=(d-2)/2, R=-0.168:")
    for dv in [2.001, 2.2, 2.5, 2.8, 3.0, 3.5, 4.0]:
        D = (dv - 2.0) / 2.0
        a = -4.0 / 9.0 * (3.0 + 2.0 * R)
        b = 8.0 / 3.0 - 4.0 / 3.0 * D
        c = 2.0 * D
        e_hopf = (-b - math.sqrt(b**2 - 4 * a * c)) / (2 * a)
        det_hopf = (3 * D + 2 * e_hopf) * (4.0 / 3.0 * e_hopf - 4.0 / 9.0 * (2 * R + 1) * e_hopf**2)
        om_hopf_im = math.sqrt(det_hopf)
        e_sn = 3.0 / (2.0 * R + 1.0)
        pos_disc = disc_pos_roots(round(D, 10), R)
        e_nf = float(pos_disc[0])
        e_fn = float(pos_disc[1]) if len(pos_disc) > 1 else None
        e_nf_1l = 0.75 * (math.sqrt(3.0) - 1.0) * D
        w_deg = 0.5 * (a * e_nf**2 + b * e_nf + c)
        tr2 = a * 4 + b * 2 + c
        det2 = (3 * D + 4) * (8.0 / 3.0 - 4.0 / 9.0 * (2 * R + 1) * 4.0)
        disc2 = tr2**2 - 4 * det2
        om_re = tr2 / 2
        om_im = math.sqrt(-disc2) / 2 if disc2 < 0 else 0.0
        rows_d.append({
            "d": dv, "Delta": D,
            "eps_nf_1loop": e_nf_1l, "eps_nf": e_nf, "omega_deg": w_deg,
            "eps_Hopf": e_hopf, "omega_Hopf_im": om_hopf_im,
            "eps_fn": e_fn, "eps_SN": e_sn,
            "Tr_2": tr2, "Det_2": det2, "omega_2_re": om_re, "omega_2_im": om_im,
        })
        print(
            f"  d={dv:5.3f}: eps_nf={e_nf:.6f} (1L:{e_nf_1l:.6f}, w_deg={w_deg:.4f}), "
            f"eps_Hopf={e_hopf:.4f}, eps_fn={e_fn:.4f}, eps_SN={e_sn:.4f} | "
            f"at eps=2: Tr={tr2:+.4f}, Det={det2:+.4f}, omega_pm={om_re:+.4f}+/-{om_im:.4f}i"
        )

    # Sample eigenvalue profile across eps in (0, 2] at fixed d=3 (Delta=1/2), R=-0.168
    d3_row = next(r for r in rows_d if r["d"] == 3.0)
    sample_eps = [0.05, 0.10, 0.15, 0.18, d3_row["eps_nf"], 0.20, 0.50, 1.00, 2.00]
    d3_profile = []
    print("\n[4a-bis] Fixed d=3 (Delta=1/2, R=-0.168) eigenvalue profile across eps in (0, 2]:")
    for ev in sample_eps:
        trv = 1.0 + 2.0 * ev - (148.0 / 125.0) * ev**2
        detv = 2.0 * ev + (278.0 / 125.0) * ev**2 - (664.0 / 1125.0) * ev**3
        dv_val = trv**2 - 4.0 * detv
        if abs(dv_val) < 1e-12:
            regime = "degenerate IR-attractive node"
            w_info = {"omega_minus": trv / 2, "omega_plus": trv / 2, "omega_im": 0.0}
            print(f"  eps={ev:.6f}: Tr={trv:+.6f}, Det={detv:+.6f}, Disc={dv_val:+.2e} | {regime}: w={trv/2:.6f}")
        elif dv_val > 0:
            regime = "IR-attractive node (real)"
            wm, wp = 0.5 * (trv - math.sqrt(dv_val)), 0.5 * (trv + math.sqrt(dv_val))
            assert wm > 0 and wp > 0
            w_info = {"omega_minus": wm, "omega_plus": wp, "omega_im": 0.0}
            print(f"  eps={ev:.6f}: Tr={trv:+.6f}, Det={detv:+.6f}, Disc={dv_val:+.6f} | {regime}: w-={wm:.6f}, w+={wp:.6f}")
        else:
            regime = "IR-attractive focus (complex)"
            re_w, im_w = 0.5 * trv, 0.5 * math.sqrt(-dv_val)
            assert re_w > 0
            w_info = {"omega_re": re_w, "omega_im": im_w}
            print(f"  eps={ev:.6f}: Tr={trv:+.6f}, Det={detv:+.6f}, Disc={dv_val:+.6f} | {regime}: {re_w:+.6f} +/- {im_w:.6f}i")
        d3_profile.append({"eps": ev, "Tr": trv, "Det": detv, "Disc": dv_val, "regime": regime, **w_info})

    # Sensitivity to R at d=3 (Delta=0.5)
    rows_R = []
    print("\n[4b] Sensitivity of eps_nf and eps_Hopf at d=3 (Delta=1/2) to R:")
    D = 0.5
    for Rv in [-0.5, -0.3, -0.168, -0.1, 0.0, 0.2, 0.5]:
        a = -4.0 / 9.0 * (3.0 + 2.0 * Rv)
        b = 8.0 / 3.0 - 4.0 / 3.0 * D
        c = 2.0 * D
        e_hopf = (-b - math.sqrt(b**2 - 4 * a * c)) / (2 * a)
        e_sn = 3.0 / (2.0 * Rv + 1.0) if abs(2.0 * Rv + 1.0) > 1e-12 else None
        pos_disc = disc_pos_roots(D, Rv)
        e_nf = float(pos_disc[0])
        w_deg = 0.5 * (a * e_nf**2 + b * e_nf + c)
        rows_R.append({"R": Rv, "eps_nf": e_nf, "omega_deg": w_deg, "eps_Hopf": e_hopf, "eps_SN": e_sn})
        es_s = f"{e_sn:.4f}" if e_sn is not None else "inf"
        print(f"  R={Rv:+.3f}: eps_nf(d=3)={e_nf:.6f} (w_deg={w_deg:.4f}), eps_Hopf(d=3)={e_hopf:.4f}, eps_SN={es_s}")

    # Fixed ray zeta = 1/4 (Delta = eps/4, ending at d=3, eps=2): verify focus throughout (0, 2]
    e_hopf_zeta = 1.5 * (3 * 0.25 + 4) / (3 * 0.25 + 3 + 2 * R)
    # Disc(eps; zeta=1/4) = eps^2 * (1295044*eps^2 - 3579500*eps - 2609375) / 562500
    disc_z_roots = mp.polyroots([mp.mpf(1295044), mp.mpf(-3579500), mp.mpf(-2609375)])
    e_fn_zeta = float(max(r.real for r in disc_z_roots if r.real > 0))
    assert e_fn_zeta > e_hopf_zeta > 2.0
    print(f"\n[4c] Fixed ray zeta=1/4 (Delta=eps/4, d=3 at eps=2, R=-0.168):")
    print(f"  Disc(eps) < 0 on all of (0, {e_fn_zeta:.4f}) -> IR-attractive focus throughout (0, 2]!")
    print(f"  eps_Hopf = 2375/1138 = {e_hopf_zeta:.6f}, eps_SN = 375/83 = {375/83:.6f}")
    print(f"  At eps=2: 1-loop Tr = +{19/3:.6f}, 2-loop Tr = {-569*4/375:.6f}, net Tr = +{19/3 - 569*4/375:.6f}")
    print(f"  Eq. (85) expanded at d=3, eps=2: omega_pm = {om_85_d3_eps2.real:+.6f} +/- {abs(om_85_d3_eps2.imag):.6f}i (same Re, O(eps^3) diff in Im)")
    return {
        "verification": ver,
        "crossings_vs_d": rows_d,
        "d3_eigenvalue_profile": d3_profile,
        "sensitivity_R_d3": rows_R,
        "fixed_ray_zeta_025": {
            "eps_Hopf": e_hopf_zeta,
            "eps_fn": e_fn_zeta,
            "eps_SN": 375.0 / 83.0,
            "focus_on_0_to_2": True,
            "Tr_1loop_at_2": 19.0 / 3.0,
            "Tr_2loop_at_2": -569.0 * 4.0 / 375.0,
            "Tr_net_at_2": 19.0 / 3.0 - 569.0 * 4.0 / 375.0,
        },
        "eps_Hopf_fixed_zeta_025": e_hopf_zeta,
    }


def main():
    results = {
        "part1": run_part1(),
        "part2": run_part2(),
        "part3": run_part3(),
        "part4": run_part4(),
    }
    OUT_PATH.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nSaved complete JSON data to {OUT_PATH}")


if __name__ == "__main__":
    main()
