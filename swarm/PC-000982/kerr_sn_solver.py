"""First-principles Kerr spin-weighted spheroidal harmonics and Sasaki-Nakamura
frequency-domain radial ODE solver (s = -2, M = 1) for circular equatorial
orbits (k = 0) and O(e^2) eccentric equatorial sidebands (k = -1, 0, +1).

Self-contained Python/NumPy/SciPy implementation following:
  - Sasaki & Nakamura (1982), Prog. Theor. Phys. 67, 1788
  - Hughes (2000), Phys. Rev. D 61, 084004
  - Sasaki & Tagoshi (2003), Living Rev. Relativ. 6, 6

All conventions: G = c = M = 1, s = -2, harmonic dependence exp(-i omega t + i m phi).
The angular basis, mode sums, asymptotic series and integration intervals
are finite. See generate_sn_grid.py for the numerical convergence tests.
"""

from __future__ import annotations
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from math import sqrt, lgamma, exp
from functools import lru_cache

BASE = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Spin-weighted spheroidal harmonics _{s}S_{l m}(theta; c) for s = -2
# ---------------------------------------------------------------------------

def _wigner3j_cos(s: int, l1: int, l2: int, m: int) -> float:
    """Exact matrix element <s, l1, m | cos(theta) | s, l2, m> for spin-weighted
    spherical harmonics _{s}Y_{l m}(theta, phi), nonzero only for |l1 - l2| <= 1.

    Uses standard formula (Press & Teukolsky 1973; Hughes 2000 Eq. A6-A7):
      <l,m|cos|l,m>   = -m s / (l (l + 1))
      <l+1,m|cos|l,m> = sqrt( ((l+1)^2 - m^2) ((l+1)^2 - s^2) / ((l+1)^2 (2l+1)(2l+3)) )
    """
    if l1 == l2:
        if l1 == 0:
            return 0.0
        return -float(m * s) / float(l1 * (l1 + 1))
    if abs(l1 - l2) == 1:
        l = min(l1, l2)
        lp1 = l + 1
        num = (lp1 * lp1 - m * m) * (lp1 * lp1 - s * s)
        den = (lp1 * lp1) * (2 * l + 1) * (2 * l + 3)
        if num <= 0:
            return 0.0
        return sqrt(num / den)
    return 0.0


@lru_cache(maxsize=600)
def _spin_weighted_Y_equator(s: int, l: int, m: int) -> tuple[float, float]:
    """Return (_{s}Y_{l m}(pi/2, 0), d/dtheta _{s}Y_{l m}(pi/2, 0)) using the exact
    Goldberg et al. (1967) sum formula in log-gamma arithmetic for numerical stability.
    """
    if l < max(abs(m), abs(s)):
        return 0.0, 0.0
    # Goldberg (1967) Eq. (3.1):
    # _{s}Y_{lm}(theta, 0) = (-1)^m sqrt((2l+1)/(4pi) * (l+m)!(l-m)!/((l+s)!(l-s)!))
    #   * sin^{2l}(theta/2) * sum_r C(l-s, r) C(l+s, r+s-m) (-1)^{l-r-s} cot^{2r+s-m}(theta/2)
    # At theta = pi/2: sin(theta/2) = 1/sqrt(2), cot(theta/2) = 1,
    # and d/dtheta [sin^{2l}(th/2) cot^{k}(th/2)]|_{pi/2} = (l - k) * 2^{-l}.
    log_pref = 0.5 * (
        np.log((2 * l + 1) / (4.0 * np.pi))
        + lgamma(l + m + 1) + lgamma(l - m + 1)
        - lgamma(l + s + 1) - lgamma(l - s + 1)
    ) - l * np.log(2.0)
    pref = ((-1.0) ** m) * exp(log_pref)
    r_min = max(0, m - s)
    r_max = min(l - s, l + m)
    val = 0.0
    dval = 0.0
    for r in range(r_min, r_max + 1):
        k = 2 * r + s - m
        log_bin = (
            lgamma(l - s + 1) - lgamma(r + 1) - lgamma(l - s - r + 1)
            + lgamma(l + s + 1) - lgamma(r + s - m + 1) - lgamma(l + m - r + 1)
        )
        term = ((-1.0) ** (l - r - s)) * exp(log_bin)
        val += term
        dval += term * (l - k)
    # Check sign of d/dtheta cot(theta/2) = -1/(2 sin^2(theta/2)) = -1 at pi/2;
    # d/dtheta sin(theta/2) = (1/2) cos(theta/2) = 1/(2 sqrt(2)) = (1/2) sin(theta/2) at pi/2.
    # So d/dtheta [sin^{2l}(th/2) cot^k(th/2)] = 2l * (1/2) - k * (1) = (l - k) * 2^{-l}. Exact.
    # Also note: Goldberg uses (-1)^m vs Hughes (2000) (-1)^s convention; overall sign cancels in fluxes.
    return pref * val, pref * dval


def spheroidal_harmonic_s2(l: int, m: int, c: float, n_extra: int = 16) -> dict[str, float]:
    """Compute finite-basis s = -2 spin-weighted spheroidal harmonic eigenvalue lambda_{l m}(c),
    A_{l m}(c), and values at the equator theta = pi/2:
      S0 = S(pi/2), S1 = dS/dtheta(pi/2), S2 = d^2S/dtheta^2(pi/2).

    Normalized as int_0^pi |S(theta)|^2 sin(theta) dtheta = 1 / (2pi)
    (so int dOmega |S e^{i m phi}|^2 = 1).
    """
    s = -2
    l_min = max(abs(m), abs(s))
    if l < l_min:
        raise ValueError(f"Invalid (l,m)=({l},{m}) for s={s}")
    n_dim = max(l - l_min + 1 + n_extra, 12 + abs(int(np.ceil(2.0 * abs(c)))))
    ls = np.arange(l_min, l_min + n_dim, dtype=int)

    # Tridiagonal cos(theta) matrix C
    C = np.zeros((n_dim, n_dim), dtype=float)
    for i in range(n_dim):
        C[i, i] = _wigner3j_cos(s, int(ls[i]), int(ls[i]), m)
        if i + 1 < n_dim:
            v = _wigner3j_cos(s, int(ls[i]), int(ls[i + 1]), m)
            C[i, i + 1] = v
            C[i + 1, i] = v

    # Eigenvalue equation:
    # ( -L0 + 2 s c cos(theta) - c^2 cos^2(theta) ) S = (A + s) S
    # where -L0 Y_l = (l(l+1) - s^2) Y_l.
    diag0 = ls * (ls + 1.0) - s * s
    H = np.diag(diag0) + 2.0 * s * c * C - (c * c) * (C @ C)

    evals, evecs = eigh(H)
    idx = l - l_min
    # For real c, eigenvalues stay strictly ordered with l (unless huge |c|).
    # Track smoothly for small-to-moderate |c|; standard ordering holds for |c| < ~10.
    eig = float(evals[idx])
    vec = evecs[:, idx]
    if vec[idx] < 0:
        vec = -vec
    A_lm = eig - s  # = E_lm - s(s+1) = E_lm - 2
    lam_lm = A_lm - 2.0 * m * c + c * c

    # Evaluate S(pi/2) and S'(pi/2) in the _{-2}Y_{l' m} basis
    S0 = 0.0
    S1 = 0.0
    for j, lj in enumerate(ls):
        if abs(vec[j]) < 1e-16:
            continue
        y0, y1 = _spin_weighted_Y_equator(s, int(lj), m)
        S0 += vec[j] * y0
        S1 += vec[j] * y1
    # S''(pi/2) directly from the exact angular ODE at theta = pi/2 (cos=0, sin=1):
    # S''(pi/2) + (-(m)^2 + s + A_lm) S(pi/2) = 0
    S2 = (m * m - s - A_lm) * S0
    return dict(
        lam=lam_lm, A=A_lm, E=A_lm + 2.0,
        S0=S0, S1=S1, S2=S2,
        tail=float(abs(vec[-1])),
        n_dim=n_dim,
    )


# ---------------------------------------------------------------------------
# Exact Sasaki-Nakamura coefficients and potentials (s = -2, M = 1)
# ---------------------------------------------------------------------------

@lru_cache(maxsize=32, typed=True)
def _sn_eta_coeffs(a: float, w: float, m: int, lam: float) -> tuple[complex, ...]:
    """Exact coefficients c0..c4 of eta(r) = sum_{k=0}^4 c_k / r^k (Hughes 2000 Eq. 2.21)."""
    awm = a * w - m
    c0 = -12.0j * w + lam * (lam + 2.0) - 12.0 * a * w * awm
    c1 = 8.0j * a * (3.0 * a * w - lam * awm)
    c2 = -24.0j * a * awm + 12.0 * a * a * (1.0 - 2.0 * awm * awm)
    c3 = 24.0j * a * a * a * awm - 24.0 * a * a
    c4 = 12.0 * a ** 4
    return c0, c1, c2, c3, c4


def _sn_funcs(r: float | complex, a: float, w: float, m: int, lam: float):
    """Return (F, U, G, eta, alpha, bprime_over_D, aprime, beta/D, V, D, Dp, K)."""
    r2 = r * r
    a2 = a * a
    r2pa2 = r2 + a2
    D = r2 - 2.0 * r + a2
    Dp = 2.0 * r - 2.0
    Dpp = 2.0
    K = r2pa2 * w - a * m
    Kp = 2.0 * r * w
    Kpp = 2.0 * w

    # Teukolsky potential V(r) (s = -2):
    # Delta^2 (Delta^{-1} R')' - V R = 0 => V = -(K^2 + 4 i (r-1) K)/Delta + 8 i w r + lam
    V = -(K * K + 4.0j * (r - 1.0) * K) / D + 8.0j * w * r + lam

    # Exact beta and alpha (Hughes 2000 Eqs. 2.18-2.19):
    # beta = 2 Delta (-i K + r - 1 - 2 Delta / r)
    # Write q = beta / Delta = 2 (-i K + r - 1 - 2 Delta / r) = -2 i K + 2 r - 2 - 4 r + 8 - 4 a^2 / r
    #       = -2 i K - 2 r + 6 - 4 a^2 / r
    q = -2.0j * K - 2.0 * r + 6.0 - 4.0 * a2 / r
    qp = -2.0j * Kp - 2.0 + 4.0 * a2 / r2
    qpp = -2.0j * Kpp - 8.0 * a2 / (r2 * r)
    # beta' / Delta = (D' q + D q') / D = q' + (D'/D) q
    bp_over_D = qp + (Dp / D) * q
    # d/dr (beta' / Delta) = q'' + (D'' D - D'^2)/D^2 q + (D'/D) q'
    dbp_over_D = qpp + ((Dpp * D - Dp * Dp) / (D * D)) * q + (Dp / D) * qp

    # alpha = -i K beta / Delta^2 + 3 i K' + lam + 6 Delta / r^2
    #       = -i (K / D) q + 3 i Kp + lam + 6 (1 - 2/r + a^2/r^2)
    alpha = -1.0j * (K / D) * q + 3.0j * Kp + lam + 6.0 * D / r2
    alpha_p = (
        -1.0j * ((Kp * D - K * Dp) / (D * D)) * q
        - 1.0j * (K / D) * qp
        + 3.0j * Kpp
        + 6.0 * (2.0 / r2 - 2.0 * a2 / (r2 * r))
    )

    # eta(r) from exact polynomial (faster & avoids catastrophic cancellation near horizon!)
    c0, c1, c2, c3, c4 = _sn_eta_coeffs(a, w, m, lam)
    ir = 1.0 / r
    eta = c0 + ir * (c1 + ir * (c2 + ir * (c3 + ir * c4)))
    eta_p = -ir * ir * (c1 + ir * (2.0 * c2 + ir * (3.0 * c3 + ir * 4.0 * c4)))

    # F(r) = (eta' / eta) * (Delta / (r^2 + a^2))
    F = (eta_p / eta) * (D / r2pa2)

    # U1(r) = V + (Delta^2 / beta) * [(2 alpha + beta'/Delta)' - (eta'/eta)*(alpha + beta'/Delta)]
    # Notice Delta^2 / beta = Delta / q.
    # Also note: alpha_p' = ... we need 2 alpha' + (beta'/Delta)'.
    U1 = V + (D / q) * ((2.0 * alpha_p + dbp_over_D) - (eta_p / eta) * (alpha + bp_over_D))

    # G(r) = -Delta'/(r^2+a^2) + r Delta/(r^2+a^2)^2 = -2(r-1)/(r^2+a^2) + r Delta/(r^2+a^2)^2
    # With chi = Delta X / sqrt(r^2+a^2), G is minus the tortoise
    # derivative of log(Delta / sqrt(r^2+a^2)).
    G = -Dp / r2pa2 + r * D / (r2pa2 * r2pa2)
    # G'(r):
    Gp = (
        (-2.0 * r2pa2 + 2.0 * r * Dp) / (r2pa2 * r2pa2)
        + ((D + r * Dp) * r2pa2 - 4.0 * r * r * D) / (r2pa2 ** 3)
    )
    U = D * U1 / (r2pa2 * r2pa2) + G * G + (D / r2pa2) * Gp - F * G
    return F, U, G, eta, alpha, bp_over_D, alpha_p, q, V, D, Dp, K


def _check_sn_identities(a: float = 0.7, w: float = 0.25, m: int = 2, l: int = 2):
    """Check the eta determinant and the derivative used to calculate F."""
    sph = spheroidal_harmonic_s2(l, m, a * w)
    lam = sph["lam"]
    r = 4.3
    F, U, G, eta, alpha, bp_over_D, alpha_p, q, V, D, Dp, K = _sn_funcs(r, a, w, m, lam)
    det_eta = alpha * (alpha + bp_over_D) - q * (alpha_p + (q / D) * V)
    rel_eta = abs(det_eta - eta) / abs(eta)
    eps = 1e-6
    r2pa2 = r * r + a * a
    # Check F by finite difference of eta
    eta_p = _sn_funcs(r + eps, a, w, m, lam)[3]
    eta_m = _sn_funcs(r - eps, a, w, m, lam)[3]
    F_fd = ((eta_p - eta_m) / (2.0 * eps)) / eta * (D / r2pa2)
    rel_F = abs(F - F_fd) / max(1e-12, abs(F))
    return rel_eta, rel_F


# ---------------------------------------------------------------------------
# Tortoise coordinate r*(r) and truncated asymptotic boundary series
# ---------------------------------------------------------------------------

def r_star_from_d(d: float, a: float) -> float:
    """Exact tortoise coordinate r* as a function of d = r - r_+, avoiding float64 cancellation."""
    rp = 1.0 + sqrt(1.0 - a * a)
    rm = 1.0 - sqrt(1.0 - a * a)
    r = rp + d
    if abs(a) < 1e-14:
        return r + 2.0 * np.log(d)
    return r + (2.0 * rp / (rp - rm)) * np.log(d / 2.0) - (2.0 * rm / (rp - rm)) * np.log((r - rm) / 2.0)


def r_star(r: float, a: float) -> float:
    rp = 1.0 + sqrt(1.0 - a * a)
    return r_star_from_d(r - rp, a)


def d_from_r_star(rs: float, a: float) -> float:
    """Invert r*(r_+ + d) = rs for d = r - r_+ > 0 to machine precision."""
    rp = 1.0 + sqrt(1.0 - a * a)
    rm = 1.0 - sqrt(1.0 - a * a)
    if rs < 2.0:
        # Near horizon: r* ~ rp + (2 rp / (rp - rm)) * log(d/2) - (2 rm / (rp - rm)) * log((rp - rm)/2)
        if abs(a) < 1e-14:
            d = np.exp(0.5 * (rs - 2.0))
        else:
            C = rp - (2.0 * rm / (rp - rm)) * np.log((rp - rm) / 2.0)
            d = 2.0 * np.exp((rp - rm) / (2.0 * rp) * (rs - C))
        d = max(d, 1e-13)
    else:
        d = max(0.2, rs - rp)
    for _ in range(50):
        r = rp + d
        err = r_star_from_d(d, a) - rs
        D = d * (d + (rp - rm))
        dd = -err * D / (r * r + a * a)
        if d + dd <= 0.0:
            dd = -0.5 * d
        d += dd
        if abs(dd) <= 1e-14 * max(1e-13, d):
            break
    return d


def r_from_r_star(rs: float, a: float) -> float:
    rp = 1.0 + sqrt(1.0 - a * a)
    return rp + d_from_r_star(rs, a)

@lru_cache(maxsize=24)
def _log_offset_spline(a: float, rs_lo: float, rs_hi: float):
    """Interpolate log(r - r_+) in r* to maintain a positive offset."""
    from scipy.interpolate import CubicSpline
    n_pts = max(400, int(1.5 * (rs_hi - rs_lo)))
    rs_grid = np.linspace(rs_lo, rs_hi, n_pts)
    logd_grid = np.array([np.log(d_from_r_star(float(rs), a)) for rs in rs_grid])
    sp = CubicSpline(rs_grid, logd_grid)
    return sp


def _sn_horizon_series(a: float, w: float, m: int, lam: float, d_h: float, n_terms: int = 4) -> tuple[complex, complex]:
    """Compute X^in(r_+ + d_h) and dX^in/dr* using truncated asymptotic series
    X^in = exp(-i k_H r*) * sum_{n=0}^{n_terms} a_n (r - r_+)^n, a_0 = 1.

    Computed automatically by expanding F(r) and U(r) around r = r_+ in numerical
    Taylor series using Cauchy contour integral on a small circle around r_+!
    """
    rp = 1.0 + sqrt(1.0 - a * a)
    OmH = a / (2.0 * rp)
    kH = w - m * OmH
    if n_terms == 0:
        phase = np.exp(-1.0j * kH * r_star(rp + d_h, a))
        return phase, -1.0j * kH * phase

    # Substitute X=exp(-i k_H r*) S(d), with d=r-r_+.
    # With d/dr* = d h(d) d/dd, the factors are analytic at d=0.
    M_fft = 64
    rad = min(0.08, 0.25 * (rp - (1.0 - sqrt(1.0 - a * a))))
    if abs(a) < 1e-12:
        rad = 0.08
    # Also ensure circle avoids zeros of eta:
    c0, c1, c2, c3, c4 = _sn_eta_coeffs(a, w, m, lam)
    th = np.linspace(0.0, 2.0 * np.pi, M_fft, endpoint=False)
    for _ in range(5):
        ds = rad * np.exp(1.0j * th)
        vals_F = np.empty(M_fft, dtype=complex)
        vals_W = np.empty(M_fft, dtype=complex)
        vals_h = np.empty(M_fft, dtype=complex)
        ok = True
        for idx_t, dz in enumerate(ds):
            rz = rp + dz
            Fz, Uz, _, etaz, *_ = _sn_funcs(rz, a, w, m, lam)
            if abs(etaz) < 1e-3 * abs(c0):
                ok = False
                break
            vals_F[idx_t] = Fz
            vals_W[idx_t] = Uz + kH * kH - 1.0j * kH * Fz
            vals_h[idx_t] = (rz * rz - 2.0 * rz + a * a) / (dz * (rz * rz + a * a))
        if ok:
            break
        rad *= 0.5
    else:
        raise ArithmeticError("Could not choose a regular Cauchy contour.")
    # Taylor coefficients: f_k = fft(f)[k] / (M_fft * rad^k)
    scales = rad ** np.arange(n_terms + 2)
    h_c = np.fft.fft(vals_h)[: n_terms + 2] / (M_fft * scales)
    F_c = np.fft.fft(vals_F)[: n_terms + 2] / (M_fft * scales)
    W_c = np.fft.fft(vals_W)[: n_terms + 2] / (M_fft * scales)
    # Solve recursively for S(d) = sum_{n=0}^{n_terms} s_n d^n with s_0 = 1:
    # Let T(d) = D_r S = d * h(d) * S'(d) = sum_{n=1}^{n_terms} t_n d^n,
    #   t_n = sum_{j=1}^n j * s_j * h_{n-j}.
    # And (D_r T)_n = sum_{j=1}^n j * t_j * h_{n-j}.
    # Coefficient of d^n (n >= 1) in D_r T - (2 i kH + F) T - W S = 0:
    #   n h_0 t_n + (other terms with j < n) - 2 i kH t_n - sum_{j=1}^{n-1} F_{n-j} t_j - sum_{j=0}^{n-1} W_{n-j} s_j = 0
    # And t_n = n h_0 s_n + sum_{j=1}^{n-1} j s_j h_{n-j}.
    # So coefficient of s_n is: n h_0 (n h_0 - 2 i kH).
    s_c = np.zeros(n_terms + 1, dtype=complex)
    t_c = np.zeros(n_terms + 1, dtype=complex)
    s_c[0] = 1.0
    h0 = h_c[0]
    for n in range(1, n_terms + 1):
        # Known part of t_n (without s_n)
        t_known = sum(j * s_c[j] * h_c[n - j] for j in range(1, n))
        # Known part of (D_r T)_n (without t_n)
        dt_known = sum(j * t_c[j] * h_c[n - j] for j in range(1, n))
        f_known = sum(F_c[n - j] * t_c[j] for j in range(1, n))
        w_known = sum(W_c[n - j] * s_c[j] for j in range(0, n))
        # Equation: (n h0 - 2 i kH) t_n + dt_known - f_known - w_known = 0
        # F_0 = W_0 = 0 at the horizon.
        coeff_tn = n * h0 - 2.0j * kH
        t_n = (f_known + w_known - dt_known) / coeff_tn
        s_c[n] = (t_n - t_known) / (n * h0)
        t_c[n] = t_n

    # Evaluate S(d_h) and D_r S(d_h) = T(d_h)
    pw = d_h ** np.arange(n_terms + 1)
    S_val = np.dot(s_c, pw)
    T_val = np.dot(t_c, pw)
    # Use log-free phase? Just standard exp(-i kH r*)
    phase = np.exp(-1.0j * kH * r_star(rp + d_h, a))
    X_val = phase * S_val
    Xp_val = phase * (T_val - 1.0j * kH * S_val)
    return X_val, Xp_val


def _sn_infinity_series(a: float, w: float, m: int, lam: float, r_out: float, n_terms: int = 5) -> tuple[complex, complex]:
    """Compute X^up(r_out) and dX^up/dr* using truncated asymptotic series in u = 1/r:
    X^up = exp(+i w r*) * sum_{n=0}^{n_terms} b_n u^n, b_0 = 1.

    Uses Cauchy contour FFT in u around u = 0 to extract Taylor coefficients of
    h(u), F(u), W(u) = U(u) + w^2 + i w F(u) automatically!
    """
    if n_terms == 0:
        phase = np.exp(1.0j * w * r_star(r_out, a))
        return phase, 1.0j * w * phase

    # d/dr* = (Delta/(r^2+a^2)) d/dr = -u^2 * (1 - 2u + a^2 u^2)/(1 + a^2 u^2) d/du = -u^2 * p(u) d/du
    # Substitute X = e^{+i w r*} S(u):
    #   S'' + (2 i w - F) S' - (U + w^2 + i w F) S = 0, primes = d/dr* = -u^2 p(u) d/du.
    # Let D_r = -u^2 p(u) d/du. Note F(u) = O(u^2), U + w^2 = O(u^2).
    M_fft = 64
    rad = min(0.03, 0.25 / max(1.0, abs(w) * 10.0))
    # Avoid zeros of eta(u) = c0 + c1 u + ...
    c0, c1, c2, c3, c4 = _sn_eta_coeffs(a, w, m, lam)
    th = np.linspace(0.0, 2.0 * np.pi, M_fft, endpoint=False)
    for _ in range(5):
        us = rad * np.exp(1.0j * th)
        vals_F = np.empty(M_fft, dtype=complex)
        vals_W = np.empty(M_fft, dtype=complex)
        vals_p = np.empty(M_fft, dtype=complex)
        ok = True
        for idx_t, uz in enumerate(us):
            rz = 1.0 / uz
            Fz, Uz, _, etaz, *_ = _sn_funcs(rz, a, w, m, lam)
            if abs(etaz) < 1e-3 * abs(c0):
                ok = False
                break
            vals_F[idx_t] = Fz
            vals_W[idx_t] = Uz + w * w + 1.0j * w * Fz
            vals_p[idx_t] = (1.0 - 2.0 * uz + a * a * uz * uz) / (1.0 + a * a * uz * uz)
        if ok:
            break
        rad *= 0.5
    else:
        raise ArithmeticError("Could not choose a regular Cauchy contour.")

    scales = rad ** np.arange(n_terms + 3)
    p_c = np.fft.fft(vals_p)[: n_terms + 3] / (M_fft * scales)
    F_c = np.fft.fft(vals_F)[: n_terms + 3] / (M_fft * scales)
    W_c = np.fft.fft(vals_W)[: n_terms + 3] / (M_fft * scales)

    # S(u) = sum_{n=0}^{n_terms} s_n u^n, s_0 = 1.
    # T(u) = D_r S = -u^2 p(u) S'(u) = sum_{k=2}^{n_terms+1} t_k u^k,
    #   where t_{n+1} = - sum_{j=1}^n j s_j p_{n-j}.
    # In D_r T + (2 i w - F) T - W S = 0, take coefficient of u^{n+1} (n >= 1):
    #   D_r T starts at u^3! Specifically (D_r T)_{n+1} = - sum_{j=2}^{n} j t_j p_{n-j}.
    #   2 i w t_{n+1} = 2 i w (- n s_n p_0 - sum_{j=1}^{n-1} j s_j p_{n-j})
    #   (F T)_{n+1} = sum_{j=2}^{n-1} F_{n+1-j} t_j  (since F_0 = F_1 = 0)
    #   (W S)_{n+1} = sum_{j=0}^{n-1} W_{n+1-j} s_j  (since W_0 = W_1 = 0)
    s_c = np.zeros(n_terms + 2, dtype=complex)
    t_c = np.zeros(n_terms + 3, dtype=complex)
    s_c[0] = 1.0
    p0 = p_c[0]  # == 1
    for n in range(1, n_terms + 1):
        # Equation at power u^{n+1}:
        dt_np1 = -sum(j * t_c[j] * p_c[n - j] for j in range(2, n + 1))
        ft_np1 = sum(F_c[n + 1 - j] * t_c[j] for j in range(2, n))
        ws_np1 = sum(W_c[n + 1 - j] * s_c[j] for j in range(0, n))
        t_known = -sum(j * s_c[j] * p_c[n - j] for j in range(1, n))
        # dt_np1 + 2 i w t_{n+1} - ft_np1 - ws_np1 = 0
        t_np1 = (ft_np1 + ws_np1 - dt_np1) / (2.0j * w)
        s_c[n] = (t_np1 - t_known) / (-n * p0)
        t_c[n + 1] = t_np1

    u_out = 1.0 / r_out
    pw_s = u_out ** np.arange(n_terms + 1)
    pw_t = u_out ** np.arange(n_terms + 2)
    S_val = np.dot(s_c[: n_terms + 1], pw_s)
    T_val = np.dot(t_c[: n_terms + 2], pw_t)
    phase = np.exp(1.0j * w * r_star(r_out, a))
    X_val = phase * S_val
    Xp_val = phase * (T_val + 1.0j * w * S_val)
    return X_val, Xp_val


# ---------------------------------------------------------------------------
# Homogeneous SN radial solver & reconstruction of Teukolsky R^in, R^up
# ---------------------------------------------------------------------------

def solve_sn_homogeneous(
    a: float, w: float, m: int, l: int, r0: float,
    rs_in: float | None = None, rs_out: float | None = None,
    n_asym: int = 5, rtol: float = 1e-10, atol: float = 1e-12,
) -> dict:
    """Solve homogeneous SN equation for X^in and X^up at r = r0, reconstruct
    Teukolsky (R^in, R^in', R^in'', R^up, R^up') at r0, and compute asymptotic
    normalizations B^trans, B^inc, C^trans, and Wronskian W_R = (R^in R^up' - R^up R^in')/Delta.

    Convention:
      X^in(r* -> -inf) -> e^{-i k_H r*},
      X^up(r* -> +inf) -> e^{+i w r*}.
    """
    rp = 1.0 + sqrt(1.0 - a * a)
    kH = w - m * a / (2.0 * rp)
    sph = spheroidal_harmonic_s2(l, m, a * w)
    lam = sph["lam"]
    c0, c1, c2, c3, c4 = _sn_eta_coeffs(a, w, m, lam)

    # Finite boundaries for the two asymptotic expansions. Limit the
    # horizon offset by the horizon separation at large absolute spin.
    if rs_in is None:
        rs_in = r_star_from_d(min(1e-3, 1e-2 * (rp - (1.0 - sqrt(1.0 - a * a)))), a)
        rs_in = max(rs_in, -45.0)
    if rs_out is None:
        rs_out = max(100.0, 35.0 / max(0.03, abs(w)))
        rs_out = min(rs_out, 500.0)

    d_h = d_from_r_star(rs_in, a)
    r_out = r_from_r_star(rs_out, a)
    rs0 = r_star(r0, a)
    if rs_in >= rs0 - 5.0:
        rs_in = rs0 - 20.0
        d_h = d_from_r_star(rs_in, a)
    if rs_out <= rs0 + 20.0:
        rs_out = rs0 + 60.0
        r_out = r_from_r_star(rs_out, a)

    X_in0, Xp_in0 = _sn_horizon_series(a, w, m, lam, d_h, n_terms=n_asym)
    X_up0, Xp_up0 = _sn_infinity_series(a, w, m, lam, r_out, n_terms=n_asym)

    # Integrate d/dr* [X, X'] = [X', F X' + U X] with real-packed state vector
    # Interpolate the inverse tortoise coordinate for the ODE stages.
    _rf = _log_offset_spline(a, rs_in - 0.5, rs_out + 0.5)
    def rhs_rs(rs, y):
        rr = rp + float(np.exp(_rf(rs)))
        F, U = _sn_funcs(rr, a, w, m, lam)[:2]
        X = y[0] + 1.0j * y[1]
        Xp = y[2] + 1.0j * y[3]
        Xpp = F * Xp + U * X
        return [Xp.real, Xp.imag, Xpp.real, Xpp.imag]

    sol_in = solve_ivp(
        rhs_rs, (rs_in, rs0),
        [X_in0.real, X_in0.imag, Xp_in0.real, Xp_in0.imag],
        method="DOP853", rtol=rtol, atol=atol,
    )
    sol_up = solve_ivp(
        rhs_rs, (rs_out, rs0),
        [X_up0.real, X_up0.imag, Xp_up0.real, Xp_up0.imag],
        method="DOP853", rtol=rtol, atol=atol,
    )
    if not (sol_in.success and sol_up.success):
        raise RuntimeError(f"SN ODE failed for (a={a}, l={l}, m={m}, w={w}): {sol_in.message} | {sol_up.message}")

    Xin = sol_in.y[0, -1] + 1.0j * sol_in.y[1, -1]
    Xinp = sol_in.y[2, -1] + 1.0j * sol_in.y[3, -1]
    Xup = sol_up.y[0, -1] + 1.0j * sol_up.y[1, -1]
    Xupp = sol_up.y[2, -1] + 1.0j * sol_up.y[3, -1]

    # Exact map from (X, dX/dr*) -> Teukolsky (R, dR/dr, d^2R/dr^2) at r0:
    def X_to_R(X, Xp, r):
        _, _, G, eta, alpha, bp_over_D, alpha_p, q, V, D, Dp, _ = _sn_funcs(r, a, w, m, lam)
        r2pa2 = r * r + a * a
        f = D / sqrt(r2pa2)
        chi = f * X
        # dchi/dr* = f * (Xp - G * X)
        # dchi/dr = (r2pa2 / D) * dchi/dr* = sqrt(r2pa2) * (Xp - G * X)
        chip = sqrt(r2pa2) * (Xp - G * X)
        R = ((alpha + bp_over_D) * chi - q * chip) / eta
        Rp = (-(alpha_p + (q / D) * V) * chi + alpha * chip) / eta
        # Exact Teukolsky radial ODE: D R'' - D' R' - V R = 0
        Rpp = (Dp * Rp + V * R) / D
        # Also R''' for O(e^2) eccentric source: differentiate D R'' - D' R' - V R = 0
        return R, Rp, Rpp

    Rin, Rinp, Rinpp = X_to_R(Xin, Xinp, r0)
    Rup, Rupp, Ruppp = X_to_R(Xup, Xupp, r0)

    # Wronskian of Teukolsky eq Delta^2 (Delta^{-1} R')' - V R = 0:
    # W_R = (R^in R^up' - R^up R^in') / Delta  (STRICTLY CONSTANT in r!)
    D0 = r0 * r0 - 2.0 * r0 + a * a
    W_R = (Rin * Rupp - Rup * Rinp) / D0

    # For unit ingoing SN amplitude, the Teukolsky amplitude is 1/d_H.
    # d_H = 2 sqrt(2 r_+) (Delta'-2iK)(Delta'-iK) at r_+.
    eps_H = sqrt(1.0 - a * a) / (4.0 * rp)
    d_H = -4.0 * ((2.0 * rp) ** 2.5) * (kH + 2.0j * eps_H) * (kH + 4.0j * eps_H)
    B_trans = 1.0 / d_H
    # Asymptotic infinity factor for R^up -> C^trans r^3 e^{+i w r*}:
    C_trans = -4.0 * w * w / c0

    return dict(
        lam=lam, sph=sph, c0=c0,
        Rin=Rin, Rinp=Rinp, Rinpp=Rinpp,
        Rup=Rup, Rupp=Rupp, Ruppp=Ruppp,
        W_R=W_R, B_trans=B_trans, C_trans=C_trans,
        kH=kH, eps_H=eps_H, rp=rp,
        rs_in=rs_in, rs_out=rs_out,
    )


# ---------------------------------------------------------------------------
# Circular equatorial Kerr sources and flux sums (infinity and horizon)
# ---------------------------------------------------------------------------

def _teukolsky_ang_ops_eq(sph: dict, a: float, w: float, m: int):
    """Return exact equatorial (theta = pi/2) values of L_2^dag S, L_1^dag L_2^dag S
    where L_n^dag = d/dtheta - m/sin(theta) + a w sin(theta) + n cot(theta).
    At theta = pi/2: sin=1, cot=0, d/dtheta(cot)=-1, d/dtheta(sin)=0, d/dtheta(1/sin)=0.
    So with Q = -m + a w:
      L_2^dag S     = S' + Q S
      L_1^dag L_2^dag S = (d/dtheta + Q)(S' + Q S) - 2 S   [since d/dtheta(2 cot theta) = -2!]
                        = S'' + 2 Q S' + (Q^2 - 2) S.
    """
    Q = -m + a * w
    S0, S1, S2 = sph["S0"], sph["S1"], sph["S2"]
    L2S = S1 + Q * S0
    L1L2S = S2 + 2.0 * Q * S1 + (Q * Q - 2.0) * S0
    return S0, L2S, L1L2S


def _alpha_teuk_hor(a: float, w: float, m: int, lam: float, rp: float, eps_H: float, kH: float) -> float:
    """Exact Teukolsky-Press (1974) / Hughes (2000) Eq. (3.25) horizon flux factor alpha_{lmw}:
      dE^H/dt = sum_{lm} alpha_{lmw} |Z^H_{lmw}|^2 / (4 pi w^2),
      alpha_{lmw} = 256 (2 r_+)^5 k_H (k_H^2 + 4 eps_H^2)(k_H^2 + 16 eps_H^2) w^3 / |C|^2,
    where |C|^2 is the exact Starobinsky constant (Teukolsky & Press 1974 Eq. 2.13).
    """
    a2 = a * a
    C2 = (
        ((lam + 2.0) ** 2 + 4.0 * a * m * w - 4.0 * a2 * w * w)
        * (lam * lam + 36.0 * a * m * w - 36.0 * a2 * w * w)
        + (2.0 * lam + 3.0) * (96.0 * a2 * w * w - 48.0 * a * m * w)
        + 144.0 * w * w * (1.0 - a2)
    )
    num = 256.0 * ((2.0 * rp) ** 5) * kH * (kH * kH + 4.0 * eps_H * eps_H) * (kH * kH + 16.0 * eps_H * eps_H) * (w ** 3)
    return num / C2


def teukolsky_eq_source_eval(
    r: float, E: float, Lz: float, a: float, w: float, m: int, sph: dict,
    R: complex, Rp: complex, Rpp: complex, ur: float = 0.0
) -> complex:
    """Sasaki & Tagoshi (2003) equatorial Kerr
    Teukolsky source integrand evaluated on (R, R', R''), divided by Sigma = r^2
    with 1/u^t from the proper-time to coordinate-time conversion.

    For circular orbits (ur = 0): returns I_circ so that
      Z^inf = 2*pi * (C_trans / W_R) * I_circ(R^in),
      Z^H   = 2*pi * (B_trans / W_R) * I_circ(R^up).
    For eccentric equatorial orbits (ur != 0): includes the exact radial velocity
    contribution in u.n = -(P + r^2 u^r) / (2 r^2).
    """
    r2 = r * r
    a2 = a * a
    D = r2 - 2.0 * r + a2
    Dp = 2.0 * r - 2.0
    P = E * (r2 + a2) - a * Lz
    x = Lz - a * E
    ut = ((r2 + a2) * P / D + a * x) / r2
    # Kinnersley tetrad contractions (exact for arbitrary equatorial u^r):
    # n^mu = (r^2+a^2, -Delta, 0, a)/(2 r^2), u_r = (r^2/Delta) u^r
    # => u.n = (-P - r^2 u^r) / (2 r^2),  u.mbar = -i x / (sqrt(2) r).
    u_n = -(P + r2 * ur) / (2.0 * r2)
    u_mb = -1.0j * x / (sqrt(2.0) * r)
    C_nn = (u_n * u_n) / ut
    C_nmb = (u_n * u_mb) / ut
    C_mbmb = (u_mb * u_mb) / ut

    S0, L2S, L1L2S = _teukolsky_ang_ops_eq(sph, a, w, m)
    K = (r2 + a2) * w - a * m
    iKD = 1.0j * K / D
    d_iKD = (2.0j * r * w * D - 1.0j * K * Dp) / (D * D)

    Inn = (-2.0 * r2 / (D * D)) * C_nn * (L1L2S - (2.0j * a / r) * L2S) * R
    Inmb = (-2.0 * sqrt(2.0) * r / D) * C_nmb * L2S * (Rp + (-iKD - 2.0 / r) * R)
    Imb = -C_mbmb * S0 * (
        Rpp + (-2.0 * iKD - 2.0 / r) * Rp
        + (iKD * iKD - d_iKD + 2.0 * iKD / r) * R
    )
    return Inn + Inmb + Imb


def kerr_circular_flux_modes(
    a: float, r0: float, l_max: int = 10,
    n_asym: int = 6, rtol: float = 1e-10, atol: float = 1e-12,
    rs_in: float | None = None, rs_out: float | None = None,
) -> dict:
    """Compute numerical circular equatorial Kerr 0PA energy & angular momentum fluxes
    at infinity and at the horizon by solving the Sasaki-Nakamura equation mode by mode.
    """
    Om = 1.0 / (r0 ** 1.5 + a)
    sq = sqrt(r0)
    den = sqrt(r0 * r0 - 3.0 * r0 + 2.0 * a * sq)
    E = (r0 - 2.0 + a / sq) / den
    Lz = sq * (r0 - 2.0 * a / sq + a * a / r0) / den

    dE_inf = 0.0
    dE_hor = 0.0
    by_l = {}

    for l in range(2, l_max + 1):
        l_inf = 0.0
        l_hor = 0.0
        for m in range(1, l + 1):
            w = m * Om
            sn = solve_sn_homogeneous(a, w, m, l, r0, rs_in=rs_in, rs_out=rs_out, n_asym=n_asym, rtol=rtol, atol=atol)
            I_in = teukolsky_eq_source_eval(r0, E, Lz, a, w, m, sn["sph"], sn["Rin"], sn["Rinp"], sn["Rinpp"], ur=0.0)
            I_up = teukolsky_eq_source_eval(r0, E, Lz, a, w, m, sn["sph"], sn["Rup"], sn["Rupp"], sn["Ruppp"], ur=0.0)
            Z_inf = (2.0 * np.pi) * (sn["C_trans"] / sn["W_R"]) * I_in
            Z_hor = (2.0 * np.pi) * (sn["B_trans"] / sn["W_R"]) * I_up
            e_inf = 2.0 * (abs(Z_inf) ** 2) / (4.0 * np.pi * w * w)
            alp_H = _alpha_teuk_hor(a, w, m, sn["lam"], sn["rp"], sn["eps_H"], sn["kH"])
            e_hor = 2.0 * alp_H * (abs(Z_hor) ** 2) / (4.0 * np.pi * w * w)
            l_inf += e_inf
            l_hor += e_hor
        by_l[l] = (l_inf, l_hor)
        dE_inf += l_inf
        dE_hor += l_hor
    return dict(
        dE_inf=dE_inf, dE_hor=dE_hor, dE_tot=dE_inf + dE_hor,
        dL_inf=dE_inf / Om, dL_hor=dE_hor / Om, dL_tot=(dE_inf + dE_hor) / Om,
        Omega_phi=Om, by_l=by_l,
    )


def kerr_eccentric_flux_o_e2(
    a: float, p: float, l_max: int = 8,
    e_probe: float = 0.02, n_chi: int = 32,
    n_asym: int = 6, rtol: float = 1e-10, atol: float = 1e-12,
    rs_in: float | None = None, rs_out: float | None = None,
    *, circular_by_l=None,
) -> dict:
    """Estimate strong-field Kerr 0PA energy and angular momentum fluxes
    through O(y = e^2) for slightly eccentric equatorial Kerr orbits:
      F_E(p, y; a) = F_E0(p; a) + F_E2(p; a) * y + O(y^2),
      F_L(p, y; a) = F_L0(p; a) + F_L2(p; a) * y + O(y^2),
    for BOTH infinity and horizon channels!

    Method (no PN expansion):
    For each mode (l, m) and radial harmonic k in {-1, 0, +1}:
      omega_{mk} = m * Omega_phi(p, e) + k * Omega_r(p, e).
    On the eccentric equatorial orbit r(chi) = p / (1 + e cos chi), the exact
    Fourier amplitude is:
      Z^{inf,H}_{lmk} = (2 pi * C/B / W_R) * (1 / T_r) * int_0^{2pi} (dt/dchi)
                        * exp(i * (omega_{mk} t(chi) - m phi(chi))) * I(r(chi), u^r(chi)) dchi.
    We integrate the homogeneous SN equation ONCE per (l, m, k) using dense output
    (sol_in, sol_up) over the narrow radial range [r_p, r_a], evaluate the integrand
    by trapezoidal quadrature in chi, and estimate F_2 from a single
    difference in e^2. At fixed mode cutoff this has a residual O(e_probe^2)
    in addition to the amplified numerical errors in the fluxes.
    """
    from kerr_geodesics import kerr_frequencies_finite_e

    # The circular harmonics do not depend on e_probe. An existing
    # per-l table can be reused when the spin, radius and settings match.
    if circular_by_l is None:
        circ = kerr_circular_flux_modes(a, p, l_max=l_max, n_asym=n_asym, rtol=rtol,
                                       atol=atol, rs_in=rs_in, rs_out=rs_out)
    else:
        if len(circular_by_l) < l_max-1 or rs_in is not None or rs_out is not None:
            raise ValueError("Circular modes require a sufficient cutoff and default boundaries.")
        ie = sum(q[0] for q in circular_by_l[:l_max-1])
        he = sum(q[1] for q in circular_by_l[:l_max-1])
        om = 1/(p**1.5+a)
        circ = dict(dE_inf=ie, dE_hor=he, dE_tot=ie+he,
                    dL_inf=ie/om, dL_hor=he/om, dL_tot=(ie+he)/om)

    def flux_at_e(e_val: float) -> tuple[float, float, float, float]:
        y_val = e_val * e_val
        geo = kerr_frequencies_finite_e(p, e_val, a, n_chi=n_chi)
        E, Lz, x = geo["E"], geo["Lz"], geo["x"]
        Om_p, Om_r = geo["Omega_phi"], geo["Omega_r"]
        X = x * x
        chi = np.linspace(0.0, 2.0 * np.pi, n_chi, endpoint=False)
        cosc = np.cos(chi)
        sinc = np.sin(chi)
        r_arr = p / (1.0 + e_val * cosc)
        D_arr = r_arr * r_arr - 2.0 * r_arr + a * a
        K_arr = E * (r_arr * r_arr + a * a) - a * Lz
        V_phi = a * K_arr / D_arr + x
        V_t = (r_arr * r_arr + a * a) * K_arr / D_arr + a * x
        arg = (p * p - (3.0 - y_val) * X - 2.0 * e_val * X * cosc) / p
        dchi_dlam = np.sqrt(arg)
        dt_dchi = V_t / dchi_dlam
        dphi_dchi = V_phi / dchi_dlam
        # Exact spectral antiderivative of periodic + secular parts for t(chi) and phi(chi):
        def periodic_int(f_arr):
            mean_f = np.mean(f_arr)
            fk = np.fft.rfft(f_arr - mean_f) / len(f_arr)
            k_idx = np.arange(len(fk))
            ik = np.zeros_like(fk)
            ik[1:] = fk[1:] / (1.0j * k_idx[1:])
            if len(f_arr) % 2 == 0:
                ik[-1] = 0.0
            # Real periodic part with zero mean:
            p_part = np.fft.irfft(ik * len(f_arr), n=len(f_arr))
            # Shift so p_part(chi=0) = 0
            p_part -= p_part[0]
            return mean_f, p_part

        mean_dt, dt_per = periodic_int(dt_dchi)
        mean_dphi, dphi_per = periodic_int(dphi_dchi)
        T_r = 2.0 * np.pi * mean_dt
        # Exact radial velocity u^r = dr/dtau = (dr/dlambda) / r^2 = (dr/dchi) * (dchi/dlambda) / r^2
        # where dr/dchi = p * e * sin(chi) / (1 + e cos chi)^2 = r^2 * e * sin(chi) / p.
        ur_arr = (e_val * sinc / p) * dchi_dlam
        # The outward half orbit has u^r > 0.
        # Secular phases cancel identically in omega_{mk} t(chi) - m phi(chi) = k chi + omega_{mk} dt_per - m dphi_per.
        r_min, r_max = p / (1.0 + e_val), p / (1.0 - e_val)

        e_inf = 0.0
        e_hor = 0.0
        l_inf = 0.0
        l_hor = 0.0
        for l in range(2, l_max + 1):
            for m in range(-l, l + 1):
                for k in (-1, 0, 1):
                    w = m * Om_p + k * Om_r
                    if w == 0.0:
                        continue
                    # Only compute w > 0 and multiply by 2 using (l, -m, -k) symmetry.
                    if w < 0.0:
                        continue
                    # Solve homogeneous SN equation ONCE with dense_output covering [r_min, r_max]
                    sn = solve_sn_homogeneous_interval(
                        a, w, m, l, r_min, r_max,
                        rs_in=rs_in, rs_out=rs_out, n_asym=n_asym, rtol=rtol, atol=atol,
                    )
                    phase_arr = np.exp(1.0j * (k * chi + w * dt_per - m * dphi_per))
                    wt_arr = (dt_dchi / T_r) * phase_arr
                    I_in = 0.0j
                    I_up = 0.0j
                    for idx_c in range(n_chi):
                        rc = float(r_arr[idx_c])
                        urc = float(ur_arr[idx_c])
                        Rin, Rinp, Rinpp, Rup, Rupp, Ruppp = sn["eval_R"](rc)
                        I_in += wt_arr[idx_c] * teukolsky_eq_source_eval(rc, E, Lz, a, w, m, sn["sph"], Rin, Rinp, Rinpp, ur=urc)
                        I_up += wt_arr[idx_c] * teukolsky_eq_source_eval(rc, E, Lz, a, w, m, sn["sph"], Rup, Rupp, Ruppp, ur=urc)
                    I_in *= (2.0 * np.pi) / n_chi
                    I_up *= (2.0 * np.pi) / n_chi
                    Z_inf = (2.0 * np.pi) * (sn["C_trans"] / sn["W_R"]) * I_in
                    Z_hor = (2.0 * np.pi) * (sn["B_trans"] / sn["W_R"]) * I_up
                    ei_m = 2.0 * (abs(Z_inf) ** 2) / (4.0 * np.pi * w * w)
                    alp_H = _alpha_teuk_hor(a, w, m, sn["lam"], sn["rp"], sn["eps_H"], sn["kH"])
                    eh_m = 2.0 * alp_H * (abs(Z_hor) ** 2) / (4.0 * np.pi * w * w)
                    e_inf += ei_m
                    e_hor += eh_m
                    l_inf += (m / w) * ei_m
                    l_hor += (m / w) * eh_m
        return e_inf, e_hor, l_inf, l_hor

    ei_e, eh_e, li_e, lh_e = flux_at_e(e_probe)
    y_p = e_probe * e_probe
    # Note: for k=0 modes, sideband error is O(y^2); for k=+/-1, |Z|^2 ~ y + O(y^2),
    # and k=+/-2 modes start at O(y^2)! So (F(e_probe) - F(0)) / e_probe^2 gives F_2 + O(e_probe^2).
    return dict(
        a=a, p=p, e_probe=e_probe, l_max=l_max, n_chi=n_chi,
        dE_inf0=circ["dE_inf"], dE_hor0=circ["dE_hor"],
        dL_inf0=circ["dL_inf"], dL_hor0=circ["dL_hor"],
        dE_inf2=(ei_e - circ["dE_inf"]) / y_p,
        dE_hor2=(eh_e - circ["dE_hor"]) / y_p,
        dL_inf2=(li_e - circ["dL_inf"]) / y_p,
        dL_hor2=(lh_e - circ["dL_hor"]) / y_p,
        dE_tot0=circ["dE_tot"],
        dE_tot2=((ei_e + eh_e) - circ["dE_tot"]) / y_p,
        dL_tot0=circ["dL_tot"],
        dL_tot2=((li_e + lh_e) - circ["dL_tot"]) / y_p,
    )


def solve_sn_homogeneous_interval(
    a: float, w: float, m: int, l: int, r_min: float, r_max: float,
    rs_in: float | None = None, rs_out: float | None = None,
    n_asym: int = 6, rtol: float = 1e-10, atol: float = 1e-12,
) -> dict:
    """Solve homogeneous SN ODE once with dense_output over [r_min, r_max]."""
    rp = 1.0 + sqrt(1.0 - a * a)
    kH = w - m * a / (2.0 * rp)
    sph = spheroidal_harmonic_s2(l, m, a * w)
    lam = sph["lam"]
    c0 = _sn_eta_coeffs(a, w, m, lam)[0]

    if rs_in is None:
        rs_in = r_star_from_d(min(1e-3, 1e-2 * (rp - (1.0 - sqrt(1.0 - a * a)))), a)
        rs_in = max(rs_in, -45.0)
    if rs_out is None:
        rs_out = max(100.0, 35.0 / max(0.03, abs(w)))
        rs_out = min(rs_out, 500.0)

    rs_min = r_star(r_min, a)
    rs_max = r_star(r_max, a)
    if rs_in >= rs_min - 5.0:
        rs_in = rs_min - 20.0
    if rs_out <= rs_max + 20.0:
        rs_out = rs_max + 60.0
    d_h = d_from_r_star(rs_in, a)
    r_out = r_from_r_star(rs_out, a)

    X_in0, Xp_in0 = _sn_horizon_series(a, w, m, lam, d_h, n_terms=n_asym)
    X_up0, Xp_up0 = _sn_infinity_series(a, w, m, lam, r_out, n_terms=n_asym)

    # Interpolate the inverse tortoise coordinate for the ODE stages.
    _rf = _log_offset_spline(a, rs_in - 0.5, rs_out + 0.5)
    # The sampled mesh is uniform. Specialize its cubic polynomial
    # to scalar evaluation for the many eccentric radial ODE calls.
    knots = _rf.x.tolist()
    coeffs = _rf.c.T.tolist()
    inv_step = (len(knots) - 1) / (knots[-1] - knots[0])
    ww, ll = float(w), float(lam)
    def rhs_rs(rs, y):
        x = float(rs)
        pos = min(len(coeffs)-1, max(0, int((x-knots[0])*inv_step)))
        du = x-knots[pos]
        c3, c2, c1, c0 = coeffs[pos]
        rr = rp + exp(((c3*du + c2)*du + c1)*du + c0)
        F, U = _sn_funcs(rr, a, ww, m, ll)[:2]
        X = complex(y[0], y[1])
        Xp = complex(y[2], y[3])
        Xpp = F * Xp + U * X
        return [Xp.real, Xp.imag, Xpp.real, Xpp.imag]

    sol_in = solve_ivp(
        rhs_rs, (rs_in, rs_max),
        [X_in0.real, X_in0.imag, Xp_in0.real, Xp_in0.imag],
        method="DOP853", rtol=rtol, atol=atol, dense_output=True,
    )
    sol_up = solve_ivp(
        rhs_rs, (rs_out, rs_min),
        [X_up0.real, X_up0.imag, Xp_up0.real, Xp_up0.imag],
        method="DOP853", rtol=rtol, atol=atol, dense_output=True,
    )
    if not (sol_in.success and sol_up.success):
        raise RuntimeError(f"SN interval ODE failed for (a={a}, l={l}, m={m}, w={w})")

    def X_to_R(X, Xp, r):
        _, _, G, eta, alpha, bp_over_D, alpha_p, q, V, D, Dp, _ = _sn_funcs(r, a, w, m, lam)
        r2pa2 = r * r + a * a
        chi = (D / sqrt(r2pa2)) * X
        chip = sqrt(r2pa2) * (Xp - G * X)
        R = ((alpha + bp_over_D) * chi - q * chip) / eta
        Rp = (-(alpha_p + (q / D) * V) * chi + alpha * chip) / eta
        Rpp = (Dp * Rp + V * R) / D
        return R, Rp, Rpp

    def eval_R(r):
        rs = r_star(r, a)
        yi = sol_in.sol(rs)
        yu = sol_up.sol(rs)
        Rin, Rinp, Rinpp = X_to_R(yi[0] + 1.0j * yi[1], yi[2] + 1.0j * yi[3], r)
        Rup, Rupp, Ruppp = X_to_R(yu[0] + 1.0j * yu[1], yu[2] + 1.0j * yu[3], r)
        return Rin, Rinp, Rinpp, Rup, Rupp, Ruppp

    r_mid = 0.5 * (r_min + r_max)
    Rin, Rinp, _, Rup, Rupp, _ = eval_R(r_mid)
    D_mid = r_mid * r_mid - 2.0 * r_mid + a * a
    W_R = (Rin * Rupp - Rup * Rinp) / D_mid
    eps_H = sqrt(1.0 - a * a) / (4.0 * rp)
    d_H = -4.0 * ((2.0 * rp) ** 2.5) * (kH + 2.0j * eps_H) * (kH + 4.0j * eps_H)
    return dict(
        lam=lam, sph=sph, c0=c0, W_R=W_R,
        B_trans=1.0 / d_H, C_trans=-4.0 * w * w / c0,
        kH=kH, eps_H=eps_H, rp=rp, eval_R=eval_R,
    )


if __name__ == "__main__":
    import json
    d = json.loads((BASE / "ref_data/wasabi_schw_benchmarks.json").read_text())["data"]
    f1_inf = dict((round(x, 6), y) for x, y in d["schw_1sf_inf"])
    f1_hor = dict((round(x, 6), y) for x, y in d["schw_1sf_hor"])
    print("=== Schwarzschild circular (l_max=10) vs WaSABI ===")
    for r0 in [6.0, 10.0, 20.0]:
        res = kerr_circular_flux_modes(0.0, r0, l_max=10, n_asym=6, rtol=1e-11, atol=1e-13)
        ri = abs(res["dE_inf"] - f1_inf[r0]) / f1_inf[r0]
        rh = abs(res["dE_hor"] - f1_hor[r0]) / f1_hor[r0]
        print(f"  r0={r0:4.1f}: inf={res['dE_inf']:.12e} (rel={ri:.2e}), hor={res['dE_hor']:.12e} (rel={rh:.2e})")
