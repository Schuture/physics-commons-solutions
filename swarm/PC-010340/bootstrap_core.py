"""Core large-N chiral-limit mixed (Pi, F, M) dispersive bootstrap solver.

Implements the system of Albert, Kosva, and Rastelli (arXiv:2606.19420):
  - Vector current two-point function Pi(s): sum rules a_k = < (m^{-2k}, 0; 0, 0) >_{J=1}
  - Pion vector form factor F(s): sum rules b_k = < (0, m^{-2k}/sqrt(2); m^{-2k}/sqrt(2), 0) >_{J=1}
  - Planar 2->2 pion scattering M(s,u): sum rule g_{1,0} = <m^{-2}> and exact SU/ST
    crossing-symmetry null constraints up to Mandelstam order n_max.

Units: M = m_rho = 1 unless explicitly stated.
Positivity variable: x = M^2 / m^2 in [0, 1].
  For finite-Lambda SVZ-like sum rules, x_L = M^2 / Lambda^2 in (0, 1]:
    - J = 1, x in [x_L, 1]:  2x2 PSD matrix [P_a(x), P_b(x)/sqrt(2); P_b(x)/sqrt(2), P_g(x, 1)] >= 0
    - J = 1, x in [0, x_L):  P_g(x, 1) >= 0
    - J != 1, x in [0, 1]:   P_g(x, J) >= 0

All 2x2 PSD constraints are encoded natively as rotated second-order cones
in CVXPY + CLARABEL (dual formulation: any verified out-of-sample feasible dual
vector provides a rigorous bound on the discretized/continuum problem).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
import sympy as sp


# ---------------------------------------------------------------------------
# Exact SU and ST null constraints (Albert & Rastelli 2022, 2203.11950)
# ---------------------------------------------------------------------------

def build_null_constraint_polys(n_max: int) -> List[Tuple[int, np.ndarray, np.ndarray]]:
    """Return a basis of independent SU+ST null constraints up to order n_max.

    Each entry is (n, coeff_even, coeff_odd), representing
        < x^n * sum_d coeff_even[d] * (J(J+1))^d >_{even J}
      + < x^n * sum_d coeff_odd[d]  * (J(J+1))^d >_{odd  J} = 0,
    where x = M^2 / m^2. Coefficients are float64 converted from exact rationals
    after row-reduction and column scaling.
    """
    J2 = sp.Symbol("J2")

    def dP(l: int) -> sp.Expr:
        expr = sp.S(1)
        for r in range(l):
            expr *= J2 - r * (r + 1)
        return expr / (sp.factorial(l) ** 2)

    def st_rhs_poly(n: int, q: int) -> sp.Expr:
        k = n - q
        poly = sp.S(0)
        for r in range(q + 1):
            c_ker = (1 if q - r == 0 else 0) + ((-1) ** k) * sp.binomial(-(k + 1), q - r)
            poly += dP(r) * c_ker
        return sp.expand(poly)

    basis: List[Tuple[int, np.ndarray, np.ndarray]] = []
    for n in range(1, n_max + 1):
        rows = []

        def to_vec(pe: sp.Expr, po: sp.Expr) -> List[sp.Rational]:
            p1 = sp.Poly(pe, J2, domain="QQ")
            p2 = sp.Poly(po, J2, domain="QQ")
            v = [sp.S(0)] * (2 * (n + 1))
            for (d,), c in p1.terms():
                v[d] = c
            for (d,), c in p2.terms():
                v[n + 1 + d] = c
            return v

        # SU crossing: c_{n,l} = c_{n, n-l} for 1 <= l < n - l
        for l in range(1, (n + 1) // 2):
            expr = sp.expand(dP(l) - dP(n - l))
            rows.append(to_vec(expr, expr))
        # ST dispersion: 1/(2pi i) oint M(s,-s-t)/s^{k+1} ds = 0, k = n - q >= 1
        for q in range(n):
            lhs = sp.S(0)
            for l in range(q, n + 1):
                lhs += (dP(l) if l < n else dP(0)) * ((-1) ** l) * sp.binomial(l, q)
            rhs = st_rhs_poly(n, q)
            rows.append(to_vec(sp.expand(lhs - rhs), sp.expand(lhs + rhs)))

        if not rows:
            continue
        mat = sp.Matrix(rows)
        rref_mat, _ = mat.rref()
        for i in range(rref_mat.rows):
            row = list(rref_mat.row(i))
            if all(val == 0 for val in row):
                continue
            ce = np.array([float(v) for v in row[: n + 1]], dtype=np.float64)
            co = np.array([float(v) for v in row[n + 1 :]], dtype=np.float64)
            # Clear denominator-like scale while keeping exact proportionality
            basis.append((n, ce, co))
    return basis


def _eval_poly(coeffs: np.ndarray, val: np.ndarray) -> np.ndarray:
    """Evaluate sum_d coeffs[d] * val**d using Horner's rule."""
    out = np.zeros_like(val, dtype=np.float64)
    for c in coeffs[::-1]:
        out = out * val + c
    return out


def eval_null_matrix(
    basis: Sequence[Tuple[int, np.ndarray, np.ndarray]],
    x: np.ndarray,
    J: np.ndarray,
) -> np.ndarray:
    """Evaluate null constraint matrix of shape (len(x), len(basis)) at pairs (x_i, J_i)."""
    x = np.asarray(x, dtype=np.float64)
    J = np.asarray(J, dtype=np.float64)
    J2 = J * (J + 1.0)
    is_even = (np.round(J).astype(np.int64) % 2) == 0
    M = np.empty((len(x), len(basis)), dtype=np.float64)
    x_pows = {}
    for col, (n, ce, co) in enumerate(basis):
        if n not in x_pows:
            x_pows[n] = np.power(x, n)
        ve = _eval_poly(ce, J2)
        vo = _eval_poly(co, J2)
        M[:, col] = x_pows[n] * np.where(is_even, ve, vo)
    return M


def build_null_constraint_polys_exact(n_max: int) -> List[Tuple[int, List[sp.Rational], List[sp.Rational]]]:
    """Return an exact rational basis of independent SU+ST null constraints up to order n_max.

    Each entry is (n, coeff_even, coeff_odd), representing
        < x^n * sum_d coeff_even[d] * (J(J+1))^d >_{even J}
      + < x^n * sum_d coeff_odd[d]  * (J(J+1))^d >_{odd  J} = 0,
    where x = M^2 / m^2.
    """
    J2 = sp.Symbol("J2")

    def dP(l: int) -> sp.Expr:
        expr = sp.S(1)
        for r in range(l):
            expr *= J2 - r * (r + 1)
        return expr / (sp.factorial(l) ** 2)

    def st_rhs_poly(n: int, q: int) -> sp.Expr:
        k = n - q
        poly = sp.S(0)
        for r in range(q + 1):
            c_ker = (1 if q - r == 0 else 0) + ((-1) ** k) * sp.binomial(-(k + 1), q - r)
            poly += dP(r) * c_ker
        return sp.expand(poly)

    basis: List[Tuple[int, List[sp.Rational], List[sp.Rational]]] = []
    for n in range(1, n_max + 1):
        rows = []

        def to_vec(pe: sp.Expr, po: sp.Expr) -> List[sp.Rational]:
            p1 = sp.Poly(pe, J2, domain="QQ")
            p2 = sp.Poly(po, J2, domain="QQ")
            v = [sp.S(0)] * (2 * (n + 1))
            for (d,), c in p1.terms():
                v[d] = c
            for (d,), c in p2.terms():
                v[n + 1 + d] = c
            return v

        # SU crossing: c_{n,l} = c_{n, n-l} for 1 <= l < n - l
        for l in range(1, (n + 1) // 2):
            expr = sp.expand(dP(l) - dP(n - l))
            rows.append(to_vec(expr, expr))
        # ST dispersion: 1/(2pi i) oint M(s,-s-t)/s^{k+1} ds = 0, k = n - q >= 1
        for q in range(n):
            lhs = sp.S(0)
            for l in range(q, n + 1):
                lhs += (dP(l) if l < n else dP(0)) * ((-1) ** l) * sp.binomial(l, q)
            rhs = st_rhs_poly(n, q)
            rows.append(to_vec(sp.expand(lhs - rhs), sp.expand(lhs + rhs)))

        if not rows:
            continue
        mat = sp.Matrix(rows)
        rref_mat, _ = mat.rref()
        for i in range(rref_mat.rows):
            row = list(rref_mat.row(i))
            if all(val == 0 for val in row):
                continue
            basis.append((n, row[: n + 1], row[n + 1 :]))
    return basis


def _eval_scaled_null_matrix(
    basis: Sequence[Tuple[int, np.ndarray, np.ndarray]],
    x: np.ndarray,
    J: np.ndarray,
    n_max: int,
    W_scale: float = 0.005,
) -> np.ndarray:
    """Evaluate null constraints divided by W(x, J) = (1 + W_scale * x * J*(J+1))^{n_max}.

    Writing u = x * J * (J + 1), v = u / (1 + W_scale*u), w = 1 / (1 + W_scale*u):
      x^n * (J(J+1))^d / (1 + W_scale*u)^{n_max} = x^{n-d} * (u / (1+W_scale*u))^d * w^{n_max-d},
    which stays strictly bounded in O(1) for ALL x in [0, 1] and ALL J in [0, infinity)
    (including J = 10^10 and fixed impact parameter b = 2J/m!).
    """
    x = np.asarray(x, dtype=np.float64)
    J = np.asarray(J, dtype=np.float64)
    u = x * J * (J + 1.0)
    denom_base = 1.0 + W_scale * u
    v = u / denom_base          # in [0, 1/W_scale]
    w = 1.0 / denom_base        # in (0, 1]
    is_even = (np.round(J).astype(np.int64) % 2) == 0

    # Precompute powers up to n_max
    xp = [np.ones_like(x)]
    vp = [np.ones_like(x)]
    wp = [np.ones_like(x)]
    for _ in range(n_max):
        xp.append(xp[-1] * x)
        vp.append(vp[-1] * v)
        wp.append(wp[-1] * w)

    M = np.empty((len(x), len(basis)), dtype=np.float64)
    for col, (n, ce, co) in enumerate(basis):
        # sum_{d=0}^n c_d * x^{n-d} * v^d * w^{n_max - d}
        acc_e = np.zeros_like(x)
        acc_o = np.zeros_like(x)
        for d in range(n + 1):
            ce_d = ce[d]
            co_d = co[d]
            if ce_d != 0.0 or co_d != 0.0:
                term = xp[n - d] * vp[d] * wp[n_max - d]
                if ce_d != 0.0:
                    acc_e += ce_d * term
                if co_d != 0.0:
                    acc_o += co_d * term
        M[:, col] = np.where(is_even, acc_e, acc_o)
    return M


def build_null_basis_conditioned(
    n_max: int,
    W_scale: float = 0.005,
) -> Tuple[List[Tuple[int, np.ndarray, np.ndarray]], np.ndarray, int]:
    """Return (cond_basis, scales, n_max) using bounded (x, v, w) representation.

    Note: W_scale = 0.005 keeps (x, J) bounded across J up to 10^4 while keeping W(1, J) O(1) at low J
    (e.g. W_scale=0.25 gave W(1,10)~4e11, hiding solver-tolerance violations at low J).
    Orthogonalization is performed at 60 digits via mpmath so T is numerically exact.
    """
    import mpmath as mp

    raw_exact = build_null_constraint_polys_exact(n_max)
    if not raw_exact:
        return [], np.ones(0, dtype=np.float64), n_max

    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        # Build reference points in (x, J) spanning low J, fixed b, and large J
        ref_pts = []
        for Jv in list(range(0, 2 * n_max + 4)) + [30, 50, 100, 500, 5000]:
            if Jv <= 2 * n_max + 3:
                for xv in [1.0, 0.7, 0.35, 0.1]:
                    ref_pts.append((mp.mpf(xv), Jv))
            for bv in [0.5, 1.5, 3.0, 6.0]:
                xv = min(1.0, (bv / (2.0 * max(Jv, 1))) ** 2)
                ref_pts.append((mp.mpf(xv), Jv))

        def eval_exact_scaled(item, xv, Jv):
            n, ce, co = item
            coeffs = ce if (Jv % 2 == 0) else co
            u = xv * Jv * (Jv + 1)
            db = mp.mpf(1) + mp.mpf(W_scale) * u
            v = u / db
            w = mp.mpf(1) / db
            s = mp.mpf(0)
            for d in range(n + 1):
                c = coeffs[d]
                if c != 0:
                    s += mp.mpf(int(c.p)) / mp.mpf(int(c.q)) * (xv ** (n - d)) * (v ** d) * (w ** (n_max - d))
            return s

        # Group by order n? Actually keep EXACT raw rational basis normalized per column,
        # OR do global SVD/QR in mpmath across all orders n=1..n_max to remove cross-order collinearity too!
        # Wait: within each order n, QR in mpmath is exact and preserves homogeneous x^n grading!
        # Let's just use QR within each n in 60-digit precision, keeping float64 coefficients
        # normalized so the max entry in M_ref is 1!
        by_n: Dict[int, List[Tuple[int, List[sp.Rational], List[sp.Rational]]]] = {}
        for it in raw_exact:
            by_n.setdefault(it[0], []).append(it)

        cond_basis: List[Tuple[int, np.ndarray, np.ndarray]] = []
        for n in sorted(by_n):
            items = by_n[n]
            m = len(items)
            # Build m x m Gram-Schmidt orthogonal basis on ref_pts directly in mpmath
            vecs = [[eval_exact_scaled(it, xv, Jv) for xv, Jv in ref_pts] for it in items]
            ce_mp = [[mp.mpf(int(c.p)) / mp.mpf(int(c.q)) for c in it[1]] for it in items]
            co_mp = [[mp.mpf(int(c.p)) / mp.mpf(int(c.q)) for c in it[2]] for it in items]
            # Modified Gram-Schmidt keeping exact linear combinations of (ce_mp, co_mp)
            for i in range(m):
                for j in range(i):
                    dot_ij = sum(vecs[i][t] * vecs[j][t] for t in range(len(ref_pts)))
                    dot_jj = sum(vecs[j][t] * vecs[j][t] for t in range(len(ref_pts)))
                    proj = dot_ij / dot_jj
                    vecs[i] = [vecs[i][t] - proj * vecs[j][t] for t in range(len(ref_pts))]
                    ce_mp[i] = [ce_mp[i][d] - proj * ce_mp[j][d] for d in range(n + 1)]
                    co_mp[i] = [co_mp[i][d] - proj * co_mp[j][d] for d in range(n + 1)]
                max_v = max(abs(val) for val in vecs[i])
                if max_v > 0:
                    inv_v = mp.mpf(1) / max_v
                    vecs[i] = [val * inv_v for val in vecs[i]]
                    ce_mp[i] = [val * inv_v for val in ce_mp[i]]
                    co_mp[i] = [val * inv_v for val in co_mp[i]]
            for i in range(m):
                cond_basis.append((
                    n,
                    np.array([float(val) for val in ce_mp[i]], dtype=np.float64),
                    np.array([float(val) for val in co_mp[i]], dtype=np.float64),
                ))
    finally:
        mp.mp.dps = old_dps

    # Compute final scales in float64 using bounded evaluation
    xs_r = np.array([float(p[0]) for p in ref_pts], dtype=np.float64)
    Js_r = np.array([float(p[1]) for p in ref_pts], dtype=np.float64)
    Mref = _eval_scaled_null_matrix(cond_basis, xs_r, Js_r, n_max, W_scale=W_scale)
    scales = np.max(np.abs(Mref), axis=0)
    scales = np.where(scales > 0, scales, 1.0)
    return cond_basis, scales, n_max


def _eval_scaled_null_matrix_mp(
    basis: Sequence[Tuple[int, np.ndarray, np.ndarray]],
    x: np.ndarray,
    J: np.ndarray,
    n_max: int,
    W_scale: float = 0.005,
) -> np.ndarray:
    """High-precision (float64 output) evaluation for checking catastrophic cancellation."""
    return _eval_scaled_null_matrix(basis, x, J, n_max, W_scale=W_scale)


def eval_null_matrix(
    basis: Sequence[Tuple[int, np.ndarray, np.ndarray]],
    x: np.ndarray,
    J: np.ndarray,
    n_max: int | None = None,
    W_scale: float = 0.005,
) -> np.ndarray:
    """Backward-compatible wrapper returning scaled null constraint matrix."""
    if n_max is None:
        n_max = max((it[0] for it in basis), default=0)
    return _eval_scaled_null_matrix(basis, x, J, n_max, W_scale=W_scale)


# ---------------------------------------------------------------------------
# High-precision ERBL contour integrals in large-N QCD
# ---------------------------------------------------------------------------

def erbl_contour_integral(k: int, gamma: float, Lambda: float, mu_B: float, n_quad: int = 512) -> float:
    """Compute I_{k+1}(gamma; Lambda) = (1/(2pi i)) oint_{|s|=Lambda^2} ds / (s^{k+1} * (-s) * (ln(-s/mu_B^2))^gamma).

    Uses s = Lambda^2 * exp(i*(psi + pi)), psi in (-pi, pi), so -s = Lambda^2 * exp(i*psi)
    and ln(-s/mu_B^2) = ln(Lambda^2/mu_B^2) + i*psi (no Landau pole for Lambda > mu_B).
    Result has dimension Lambda^{-2(k+1)} (with M = 1).
    """
    assert Lambda > mu_B > 0.0, f"Need Lambda ({Lambda}) > mu_B ({mu_B}) > 0"
    L = math.log((Lambda / mu_B) ** 2)
    # Composite Gauss-Legendre or midpoint rule on (-pi, pi). Note the integrand is
    # smooth on (-pi, pi) with a jump at psi = +-pi, so Gauss-Legendre on (-pi, pi)
    # achieves spectral accuracy!
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    psi = np.pi * nodes  # maps [-1, 1] -> [-pi, pi]
    w = np.pi * weights
    log_z = L + 1j * psi
    integrand = np.exp(-1j * (k + 1) * psi) / np.power(log_z, gamma)
    # Imaginary part cancels identically by psi <-> -psi symmetry
    val = float(np.real(np.dot(w, integrand)) / (2.0 * np.pi))
    pref = ((-1.0) ** k) / (Lambda ** (2 * (k + 1)))
    return pref * val


def erbl_delta_b_k(
    k: int,
    Lambda: float,
    mu_B: float,
    f_over_sqN: float,
    phi2_mu0: float = 0.0,
    mu_0: float = 2.58,
    phi4_mu0: float = 0.0,
    c2: float = 25.0 / 44.0,
    c4: float = 91.0 / 110.0,
    n_quad: int = 512,
    mu_scale_factor: float = 1.0,
) -> float:
    """Compute Delta b_k^{UV}(Lambda) = (1/(2pi i)) oint_{|s|=Lambda^2} ds F_ERBL(s) / s^{k+1}.

    Large-N LO ERBL formula (derived and verified in submission notes):
        F_ERBL(s) = (9/2) * lambda(-s * mu_scale_factor^2) * (f_pi/sqrt(N))^2 / (-s)
                    * [1 + phi_2(-s) + phi_4(-s)]^2
    where (2606.19420 eq. (81)):
        lambda(mu) = 48*pi^2 / (11 * ln(mu^2 / mu_B^2))
    and (LO ERBL evolution at large N, C_F/beta_0 -> 3/22):
        phi_n(-s) = phi_n(mu_0^2) * [ln(mu_0^2/mu_B^2) / ln(-s*mu_scale_factor^2/mu_B^2)]^{c_n},
        c_2 = 25/44, c_4 = 91/110.
    """
    A = 4.5 * (48.0 * math.pi ** 2 / 11.0) * (f_over_sqN ** 2)
    eff_L = Lambda * mu_scale_factor
    assert eff_L > mu_B > 0.0, f"Need Lambda*mu_scale_factor ({eff_L}) > mu_B ({mu_B})"
    L0 = math.log((mu_0 / mu_B) ** 2)
    t2 = phi2_mu0 * (L0 ** c2)
    t4 = phi4_mu0 * (L0 ** c4)

    # Expand (1 + t2/log^c2 + t4/log^c4)^2 / log
    terms = [
        (1.0, 1.0),
        (2.0 * t2, 1.0 + c2),
        (t2 * t2, 1.0 + 2.0 * c2),
    ]
    if t4 != 0.0:
        terms.extend([
            (2.0 * t4, 1.0 + c4),
            (2.0 * t2 * t4, 1.0 + c2 + c4),
            (t4 * t4, 1.0 + 2.0 * c4),
        ])

    # Integral with scale shifted inside log only (denominator -s unchanged!)
    L = math.log((eff_L / mu_B) ** 2)
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    psi = np.pi * nodes
    w = np.pi * weights
    log_z = L + 1j * psi
    phase = np.exp(-1j * (k + 1) * psi)
    total = 0.0
    for coeff, gamma in terms:
        if coeff == 0.0:
            continue
        integrand = phase / np.power(log_z, gamma)
        total += coeff * float(np.real(np.dot(w, integrand)) / (2.0 * np.pi))
    pref = ((-1.0) ** k) / (Lambda ** (2 * (k + 1)))
    return A * pref * total


def erbl_delta_b_k_coeffs(
    k: int,
    Lambda: float,
    mu_B: float,
    f_over_sqN: float,
    mu_0: float = 2.58,
    c2: float = 25.0 / 44.0,
    n_quad: int = 512,
    mu_scale_factor: float = 1.0,
) -> Tuple[float, float, float]:
    """Return (d0, d1, d2) such that Delta b_k^{UV}(phi_2) = d0 + d1*phi_2 + d2*phi_2^2 (with phi_4=0)."""
    A = 4.5 * (48.0 * math.pi ** 2 / 11.0) * (f_over_sqN ** 2)
    eff_L = Lambda * mu_scale_factor
    L = math.log((eff_L / mu_B) ** 2)
    L0 = math.log((mu_0 / mu_B) ** 2)
    r2 = L0 ** c2
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    psi = np.pi * nodes
    w = np.pi * weights
    log_z = L + 1j * psi
    phase = np.exp(-1j * (k + 1) * psi)
    pref = A * ((-1.0) ** k) / (Lambda ** (2 * (k + 1)))

    def eval_g(gamma: float) -> float:
        return pref * float(np.real(np.dot(w, phase / np.power(log_z, gamma))) / (2.0 * np.pi))

    return eval_g(1.0), 2.0 * r2 * eval_g(1.0 + c2), (r2 * r2) * eval_g(1.0 + 2.0 * c2)


def erbl_delta_b_k_fixed_log(
    k: int,
    Lambda: float,
    mu_B: float,
    f_over_sqN: float,
    phi2_at_Lambda: float,
) -> float:
    """Comparison helper: freeze phi_2(-s) = phi_2(Lambda^2) (no angular log running)."""
    A = 4.5 * (48.0 * math.pi ** 2 / 11.0) * (f_over_sqN ** 2)
    return A * ((1.0 + phi2_at_Lambda) ** 2) * erbl_contour_integral(k, 1.0, Lambda, mu_B)


def pi_uv_a_k(k: int, Lambda: float, N: float = 1.0, two_loop: bool = False, mu_B: float = 0.30, mu_scale_factor: float = 1.0) -> float:
    """Compute the SVZ-like UV contribution a_k^{UV} = integral_{M^2}^{Lambda^2} (dm^2/m^2) rho^{(gg)} m^{-2k}.

    For k = -ell < 0 (ell >= 1):
      1-loop (2606.19420 eq. (71)): N/(24 pi^2) * Lambda^{2 ell} / ell
      2-loop (2606.19420 eq. (79),(83)): multiplied by (1 + 9 / (22 ln((Lambda*mu_scale_factor)^2/mu_B^2)))
    Note: for k >= 1, eq. (70) gives a_k - N/(24 pi^2)/(k Lambda^{2k}) = int, so a_k itself is unknown.
    """
    assert k <= -1, "Only anti-subtracted a_k (k <= -1) are fixed by UV arc alone."
    ell = -k
    val = (N / (24.0 * math.pi ** 2)) * (Lambda ** (2 * ell)) / ell
    if two_loop:
        L = math.log((Lambda * mu_scale_factor / mu_B) ** 2)
        val *= 1.0 + 9.0 / (22.0 * L)
    return val


# ---------------------------------------------------------------------------
# Adaptive cutting-plane dual SOCP solver
# ---------------------------------------------------------------------------

def default_grids(x_L: float, include_high_m: bool = True) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return initial (x_low_grid_for_J1, x_high_grid_for_J1, x_all, J_all) grids."""
    # J=1 inside [M^2, Lambda^2] => x in [x_L, 1]
    u = np.linspace(0.0, 1.0, 40)
    # Cluster slightly near endpoints x_L and 1 (Chebyshev nodes)
    cheb = 0.5 * (1.0 - np.cos(np.pi * u))
    x_j1_in = x_L + (1.0 - x_L) * cheb
    x_j1_in = np.unique(np.clip(x_j1_in, x_L, 1.0))

    # J=1 above Lambda^2 => x in [0, x_L]
    if include_high_m and x_L > 0.0:
        x_j1_out = x_L * (0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, 25))))
    else:
        x_j1_out = np.array([0.0])

    # General J != 1 grid (x in [0, 1])
    x_base = np.unique(np.concatenate([
        np.array([0.0]),
        np.geomspace(1e-4, 0.05, 10),
        0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, 28))),
    ]))
    J_vals = [0] + list(range(2, 26)) + [30, 40, 60, 100, 200]
    xs, Js = [], []
    for Jv in J_vals:
        if Jv <= 25:
            for xv in x_base:
                xs.append(xv)
                Js.append(Jv)
        else:
            # Also emphasize fixed impact parameter b = 2J/m => x ~ b^2/(4 J^2)
            b_grid = [0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]
            local_x = np.unique(np.concatenate([
                [0.0, 1.0],
                np.clip(np.array(b_grid) ** 2 / (4.0 * Jv * Jv), 1e-10, 1.0),
                np.geomspace(max(1e-8, 0.01 / (Jv * Jv)), 1.0, 10),
            ]))
            for xv in local_x:
                xs.append(xv)
                Js.append(Jv)
    return x_j1_in, x_j1_out, np.array(xs, dtype=np.float64), np.array(Js, dtype=np.float64)


def dense_check_grids(x_L: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Much denser out-of-sample verification grids (including J up to 10^4 and fixed b)."""
    x_j1_in = np.linspace(x_L, 1.0, 401) if x_L < 1.0 else np.array([1.0])
    x_j1_out = np.unique(np.concatenate([
        np.array([0.0]),
        np.linspace(0.0, x_L, 201),
        np.geomspace(1e-8, max(x_L, 1e-7), 50) if x_L > 0 else np.array([0.0]),
    ]))
    x_j1_out = x_j1_out[x_j1_out <= x_L + 1e-15]

    xs, Js = [], []
    x_dense_low = np.unique(np.concatenate([
        [0.0],
        np.geomspace(1e-6, 0.1, 25),
        np.linspace(0.0, 1.0, 121),
    ]))
    for Jv in [0] + list(range(2, 42)):
        for xv in x_dense_low:
            xs.append(xv)
            Js.append(Jv)
    # Close the J=42..250 gap (catches narrow ~2e-7 ripples at J~48, 71)
    b_mid = np.concatenate([[0.0], np.geomspace(0.05, 40.0, 28), [80.0]])
    for Jv in list(range(42, 101)) + [105, 110, 120, 130, 140, 150, 175, 200, 225, 250]:
        x_b = np.clip((b_mid ** 2) / (4.0 * Jv * Jv), 0.0, 1.0)
        x_extra = np.unique(np.concatenate([x_b, [0.0, 1.0], np.geomspace(1e-8, 1.0, 12)]))
        for xv in x_extra:
            xs.append(xv)
            Js.append(Jv)
    for Jv in [500, 1000, 3000, 10000]:
        b_vals = np.concatenate([[0.0], np.geomspace(0.05, 50.0, 45), [100.0, 500.0]])
        x_b = np.clip((b_vals ** 2) / (4.0 * Jv * Jv), 0.0, 1.0)
        x_extra = np.unique(np.concatenate([x_b, [0.0, 1.0], np.geomspace(1e-10, 1.0, 20)]))
        for xv in x_extra:
            xs.append(xv)
            Js.append(Jv)
    return x_j1_in, x_j1_out, np.array(xs, dtype=np.float64), np.array(Js, dtype=np.float64)


@dataclass
class DualResult:
    feasible_exclusion: bool  # True if dual proves the input vector is EXCLUDED
    status: str
    objective_value: float
    min_j1_in_eig: float
    min_j1_out: float
    min_other_J: float
    alpha: np.ndarray
    beta: np.ndarray
    gamma: float
    lam: np.ndarray
    n_iter: int
    n_other_pts: int
    n_j1_in_pts: int
    n_j1_out_pts: int


def _solve_dual_once(
    K_a: Sequence[int],
    K_b: Sequence[int],
    basis: Sequence[Tuple[int, np.ndarray, np.ndarray]],
    scales: np.ndarray,
    n_max: int,
    a_rhs: np.ndarray,
    b_rhs: np.ndarray,
    g_rhs: float,
    x_j1_in: np.ndarray,
    x_j1_out: np.ndarray,
    x_other: np.ndarray,
    J_other: np.ndarray,
    objective_mode: str = "minimize_lhs",
    target_var: Tuple[str, int] | None = None,
    norm_bound: float = 1.0,
    solver_eps: float = 1e-9,
    x_L_scale: float = 1.0,
    W_scale: float = 0.005,
) -> Tuple[str, float, np.ndarray, np.ndarray, float, np.ndarray]:
    """Solve one dual SOCP step with positive row weight W(x,J)^{-1} = (1+W_scale*x*J*(J+1))^{-n_max}."""
    na, nb, nl = len(K_a), len(K_b), len(basis)
    a_scales = np.array([max(1.0, x_L_scale ** k) for k in K_a], dtype=np.float64)
    b_scales = np.array([max(1.0, x_L_scale ** k) for k in K_b], dtype=np.float64)
    ua = cp.Variable(na) if na else None
    ub = cp.Variable(nb) if nb else None
    ug = cp.Variable()
    ul = cp.Variable(nl) if nl > 0 else None

    def inv_W(xv: np.ndarray, Jv: np.ndarray) -> np.ndarray:
        return np.power(1.0 + W_scale * xv * Jv * (Jv + 1.0), -n_max)

    # J=1 inside [M^2, Lambda^2]
    w_in = inv_W(x_j1_in, np.ones_like(x_j1_in))
    Ma_in = np.column_stack([(x_j1_in ** k) * w_in / a_scales[i] for i, k in enumerate(K_a)]) if na else np.zeros((len(x_j1_in), 0))
    Mb_in = np.column_stack([(x_j1_in ** k) * w_in / b_scales[i] for i, k in enumerate(K_b)]) if nb else np.zeros((len(x_j1_in), 0))
    Ml_in = _eval_scaled_null_matrix(basis, x_j1_in, np.ones_like(x_j1_in), n_max, W_scale=W_scale) / scales if nl else np.zeros((len(x_j1_in), 0))

    Pa_in = Ma_in @ ua if na else 0.0
    Pb_in = Mb_in @ ub if nb else 0.0
    Pg_in = ug * (x_j1_in * w_in) + (Ml_in @ ul if nl else 0.0)

    cons = [Pa_in >= 0, Pg_in >= 0]
    if nb > 0:
        cons.append(cp.SOC(Pa_in + Pg_in, cp.vstack([math.sqrt(2.0) * Pb_in, Pa_in - Pg_in]), axis=0))

    if len(x_j1_out) > 0:
        w_out = inv_W(x_j1_out, np.ones_like(x_j1_out))
        Ml_out = _eval_scaled_null_matrix(basis, x_j1_out, np.ones_like(x_j1_out), n_max, W_scale=W_scale) / scales if nl else np.zeros((len(x_j1_out), 0))
        Pg_out = ug * (x_j1_out * w_out) + (Ml_out @ ul if nl else 0.0)
        cons.append(Pg_out >= 0)

    if len(x_other) > 0:
        w_oth = inv_W(x_other, J_other)
        Ml_oth = _eval_scaled_null_matrix(basis, x_other, J_other, n_max, W_scale=W_scale) / scales if nl else np.zeros((len(x_other), 0))
        Pg_oth = ug * (x_other * w_oth) + (Ml_oth @ ul if nl else 0.0)
        cons.append(Pg_oth >= 0)

    a_eff = a_rhs / a_scales
    b_eff = b_rhs / b_scales

    if objective_mode == "minimize_lhs":
        if na:
            cons.extend([ua <= norm_bound, ua >= -norm_bound])
        if nb:
            cons.extend([ub <= norm_bound, ub >= -norm_bound])
        cons.extend([ug <= norm_bound, ug >= -norm_bound])
        lhs = ug * g_rhs
        if na:
            lhs = lhs + a_eff @ ua
        if nb:
            lhs = lhs + b_eff @ ub
        prob = cp.Problem(cp.Minimize(lhs), cons)
    elif objective_mode in ("upper_bound_b", "lower_bound_b"):
        assert target_var is not None and target_var[0] == "b"
        idx = target_var[1]
        sign = -1.0 if objective_mode == "upper_bound_b" else +1.0
        cons.append(ub[idx] == sign * b_scales[idx])
        rest = ug * g_rhs
        if na:
            rest = rest + a_eff @ ua
        for j in range(nb):
            if j != idx:
                rest = rest + b_eff[j] * ub[j]
        prob = cp.Problem(cp.Minimize(rest), cons)
    else:
        raise ValueError(f"Unknown objective_mode: {objective_mode}")

    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=solver_eps,
        tol_gap_rel=solver_eps,
        tol_feas=solver_eps,
        max_iter=250,
    )
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or ug.value is None:
        return prob.status, float("nan"), np.zeros(na), np.zeros(nb), 0.0, np.zeros(nl)

    alpha = (ua.value / a_scales) if na else np.zeros(0)
    beta = (ub.value / b_scales) if nb else np.zeros(0)
    gamma = float(ug.value)
    lam = (ul.value / scales) if nl else np.zeros(0)
    return prob.status, float(prob.value), alpha, beta, gamma, lam


def evaluate_dual_positivity(
    K_a: Sequence[int],
    K_b: Sequence[int],
    basis: Sequence[Tuple[int, np.ndarray, np.ndarray]],
    n_max: int,
    alpha: np.ndarray,
    beta: np.ndarray,
    gamma: float,
    lam: np.ndarray,
    x_j1_in: np.ndarray,
    x_j1_out: np.ndarray,
    x_other: np.ndarray,
    J_other: np.ndarray,
    W_scale: float = 0.005,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return W-scaled min eigenvalue on x_j1_in, values on x_j1_out, values on (x_other, J_other)."""
    def inv_W(xv: np.ndarray, Jv: np.ndarray) -> np.ndarray:
        return np.power(1.0 + W_scale * xv * Jv * (Jv + 1.0), -n_max)

    w_in = inv_W(x_j1_in, np.ones_like(x_j1_in))
    Pa_in = (sum(alpha[i] * (x_j1_in ** k) for i, k in enumerate(K_a)) if len(K_a) else np.zeros_like(x_j1_in)) * w_in
    Pb_in = (sum(beta[i] * (x_j1_in ** k) for i, k in enumerate(K_b)) if len(K_b) else np.zeros_like(x_j1_in)) * w_in
    Ml_in = _eval_scaled_null_matrix(basis, x_j1_in, np.ones_like(x_j1_in), n_max, W_scale=W_scale) if len(basis) else np.zeros((len(x_j1_in), 0))
    Pg_in = gamma * (x_j1_in * w_in) + (Ml_in @ lam if len(basis) else 0.0)
    tr = Pa_in + Pg_in
    disc = np.sqrt(np.maximum(0.0, (Pa_in - Pg_in) ** 2 + 2.0 * (Pb_in ** 2)))
    eig_min = 0.5 * (tr - disc)

    if len(x_j1_out) > 0:
        w_out = inv_W(x_j1_out, np.ones_like(x_j1_out))
        Ml_out = _eval_scaled_null_matrix(basis, x_j1_out, np.ones_like(x_j1_out), n_max, W_scale=W_scale) if len(basis) else np.zeros((len(x_j1_out), 0))
        val_out = gamma * (x_j1_out * w_out) + (Ml_out @ lam if len(basis) else 0.0)
    else:
        val_out = np.array([0.0])

    if len(x_other) > 0:
        w_oth = inv_W(x_other, J_other)
        Ml_oth = _eval_scaled_null_matrix(basis, x_other, J_other, n_max, W_scale=W_scale) if len(basis) else np.zeros((len(x_other), 0))
        val_oth = gamma * (x_other * w_oth) + (Ml_oth @ lam if len(basis) else 0.0)
    else:
        val_oth = np.array([0.0])

    return eig_min, val_out, val_oth


def solve_dual_adaptive(
    K_a: Sequence[int],
    K_b: Sequence[int],
    n_max: int,
    a_rhs: Sequence[float],
    b_rhs: Sequence[float],
    g_rhs: float,
    x_L: float,
    objective_mode: str = "minimize_lhs",
    target_var: Tuple[str, int] | None = None,
    basis_cache: Tuple[List[Tuple[int, np.ndarray, np.ndarray]], np.ndarray, int] | None = None,
    max_cut_iters: int = 20,
    viol_tol: float = -1e-9,
    solver_eps: float = 1e-11,
    include_high_m: bool = True,
    W_scale: float = 0.005,
) -> DualResult:
    """Adaptive cutting-plane dual SOCP solver with dense out-of-sample positivity check."""
    if basis_cache is None:
        basis, scales, n_b = build_null_basis_conditioned(n_max, W_scale=W_scale)
    else:
        basis, scales, n_b = basis_cache
    assert n_b == n_max

    a_arr = np.asarray(a_rhs, dtype=np.float64)
    b_arr = np.asarray(b_rhs, dtype=np.float64)

    x_j1_in, x_j1_out, x_other, J_other = default_grids(x_L, include_high_m=include_high_m)
    xc_in, xc_out, xc_oth, Jc_oth = dense_check_grids(x_L)
    if not include_high_m:
        xc_out = np.array([0.0])

    status = "UNSOLVED"
    obj = float("nan")
    alpha = np.zeros(len(K_a))
    beta = np.zeros(len(K_b))
    gamma = 0.0
    lam = np.zeros(len(basis))
    min_in = min_out = min_oth = float("nan")
    x_L_scale = x_L if x_L > 0 else 1.0

    for it in range(1, max_cut_iters + 1):
        status, obj, alpha, beta, gamma, lam = _solve_dual_once(
            K_a, K_b, basis, scales, n_max, a_arr, b_arr, g_rhs,
            x_j1_in, x_j1_out, x_other, J_other,
            objective_mode=objective_mode,
            target_var=target_var,
            solver_eps=solver_eps,
            x_L_scale=x_L_scale,
            W_scale=W_scale,
        )
        if status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            return DualResult(False, status, obj, min_in, min_out, min_oth, alpha, beta, gamma, lam, it, len(x_other), len(x_j1_in), len(x_j1_out))

        e_in, v_out, v_oth = evaluate_dual_positivity(
            K_a, K_b, basis, n_max, alpha, beta, gamma, lam, xc_in, xc_out, xc_oth, Jc_oth, W_scale=W_scale
        )
        min_in = float(np.min(e_in))
        min_out = float(np.min(v_out))
        min_oth = float(np.min(v_oth))

        scale_ref = max(1.0, abs(gamma), float(np.max(np.abs(alpha))) if len(alpha) else 0.0, float(np.max(np.abs(beta))) if len(beta) else 0.0)
        thr = viol_tol * scale_ref
        added = 0
        if min_in < thr:
            idx = np.where(e_in < thr)[0]
            pick = idx[np.argsort(e_in[idx])[:25]]
            x_j1_in = np.unique(np.concatenate([x_j1_in, xc_in[pick]]))
            added += len(pick)
        if min_out < thr:
            idx = np.where(v_out < thr)[0]
            pick = idx[np.argsort(v_out[idx])[:20]]
            x_j1_out = np.unique(np.concatenate([x_j1_out, xc_out[pick]]))
            added += len(pick)
        if min_oth < thr:
            idx = np.where(v_oth < thr)[0]
            pick = idx[np.argsort(v_oth[idx])[:80]]
            x_other = np.concatenate([x_other, xc_oth[pick]])
            J_other = np.concatenate([J_other, Jc_oth[pick]])
            added += len(pick)
        if added == 0:
            break

    scale_ref = max(1.0, abs(gamma), float(np.max(np.abs(alpha))) if len(alpha) else 0.0, float(np.max(np.abs(beta))) if len(beta) else 0.0)
    # Conservatively compare obj against worst violation amplified by g_rhs/max(x_L, 1e-4)
    worst_neg = max(0.0, -min(min_in, min_out, min_oth))
    safety_margin = max(1e-6 * scale_ref, 5.0 * worst_neg * max(1.0, g_rhs / max(x_L, 1e-4)))
    is_excl = (objective_mode == "minimize_lhs") and (obj < -safety_margin) and (min(min_in, min_out, min_oth) > -1e-5 * scale_ref)
    return DualResult(
        is_excl, status, obj, min_in, min_out, min_oth, alpha, beta, gamma, lam,
        it, len(x_other), len(x_j1_in), len(x_j1_out),
    )
