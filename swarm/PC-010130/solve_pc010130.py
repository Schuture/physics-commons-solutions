#!/usr/bin/env python3
"""
Standalone reproducible solver for PC-010130:
Location-prior independence of conditional predictions in quantum eternal inflation.

Covers four self-contained parts:
  1. Exact information-theoretic DPI trade-off theorems (TV and mutual information)
     for arbitrary patch weights w in (0, 1) and M >= 2 patches, verified against
     analytical extremal distributions and random joint laws.
  2. Explicit non-symmetric semiclassical two-parent-vacuum Coleman-de Luccia (CDL)
     open-bubble model (H_1 > H_2 > H_I) with spectator modulus chi and portal-coupled
     later field psi:
       - Model 2A: continuous later quantum mode Y = psi_{k2} with exact Bunch-Davies
         de Sitter Hankel variance v(chi_0), conditioned on record D (|chi_0| <= chi_max),
         measured with noiseless Z = chi_0 and finite-noise Gaussian POVM Z = chi_0 + eta_Z
         (including natural interior-inflation fluctuation noise sigma_Z,int).
       - Model 2B: discrete local kinematic-threshold decay outcome Y in {0, 1} with
         coarse 1-bit observable Z_bin = 1[|chi_0| > tau] (exact epsilon = 0) and
         with readout bit-flip error p_flip.
       - Full non-triviality audits: Delta_Y, Delta_Z, eps_sup, eps_avg, likelihood-ratio
         bound Lambda, I(i; Z|D), I(i; Y|D), Bayes patch-identification error,
         H(Y|D,i), H(Y|D,Z,i), I(Y; Z|D,i), Cov(Y,Z|D,i), and analytical LSI bound
         epsilon(sigma_Z) <= L_Y * M * sigma_Z^2.
  3. Unscreened single-field open-bubble (STY/GMST) Gaussian characterization & no-go:
       - Exact Schur-complement theorem check on random and structured covariances.
       - Exact symmetric two-direction CMB no-go verification.
       - Explicit open-bubble continuum mode spectrum (GMST astro-ph/9811257 Eq. 123)
         for two distinct thin-wall reflection amplitudes |varrho_{+,i}(p)|, testing
         disjoint multipoles, two-direction sky correlations (truncated l<=l_max), and
         a flagged trivial shared-mode linear combination (a_2, alpha*a_2 + beta*a_10).
  4. Quadrature convergence (n_gl = 64, 128, 256, 512), limiting-case checks
     (sigma_Z -> 0, sigma_Z -> inf, H_1 -> H_2, varying prior w), and Monte Carlo
     cross-check of Born probabilities and d_TV.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-010130/solve_pc010130.py
"""

import csv
import json
import math
import os
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import optimize, special, stats

mp.mp.dps = 40
OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Helpers: entropies, Gauss-Legendre, TV distances, normal truncations
# ---------------------------------------------------------------------------

def h2_bits(p):
    """Binary entropy in bits."""
    p = np.clip(np.asarray(p, dtype=float), 0.0, 1.0)
    out = np.zeros_like(p)
    m = (p > 0.0) & (p < 1.0)
    out[m] = -p[m] * np.log2(p[m]) - (1.0 - p[m]) * np.log2(1.0 - p[m])
    return out


def gl_interval(a, b, n):
    """Gauss-Legendre nodes and weights on [a, b]."""
    x, w = leggauss(n)
    nodes = 0.5 * (b - a) * x + 0.5 * (a + b)
    weights = 0.5 * (b - a) * w
    return nodes, weights


def tv_discrete(p, q):
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    return 0.5 * float(np.sum(np.abs(p - q)))


def tv_two_centered_gaussians(v1, v2):
    """Exact d_TV(N(0, v1), N(0, v2)) using crossing point y_*."""
    if np.isclose(v1, v2, rtol=1e-15, atol=1e-30):
        return 0.0
    if v1 > v2:
        v1, v2 = v2, v1
    s1, s2 = math.sqrt(v1), math.sqrt(v2)
    y_star = math.sqrt((v1 * v2 / (v2 - v1)) * math.log(v2 / v1))
    # Inside (-y_*, y_*), p1 > p2
    return float((special.erf(y_star / (math.sqrt(2.0) * s1))
                  - special.erf(y_star / (math.sqrt(2.0) * s2))))


def tv_two_gaussians_1d(mu1, v1, mu2, v2, n_gl=256):
    """High-precision d_TV(N(mu1, v1), N(mu2, v2)) via analytic crossing roots."""
    if np.isclose(mu1, mu2, atol=1e-15) and np.isclose(v1, v2, rtol=1e-15):
        return 0.0
    s1, s2 = math.sqrt(v1), math.sqrt(v2)
    # Solve log p1(y) = log p2(y) (quadratic)
    a = 0.5 * (1.0 / v2 - 1.0 / v1)
    b = mu1 / v1 - mu2 / v2
    c = 0.5 * (mu2**2 / v2 - mu1**2 / v1) + 0.5 * math.log(v2 / v1)
    if abs(a) < 1e-14 * max(1.0 / v1, 1.0 / v2):
        # Equal variances
        d = abs(mu1 - mu2) / s1
        return float(special.erf(d / (2.0 * math.sqrt(2.0))))
    disc = max(b * b - 4.0 * a * c, 0.0)
    r1 = (-b - math.sqrt(disc)) / (2.0 * a)
    r2 = (-b + math.sqrt(disc)) / (2.0 * a)
    if r1 > r2:
        r1, r2 = r2, r1
    # Integrate p1 - p2 on each of (-inf, r1), (r1, r2), (r2, inf)
    def cdf_diff(x):
        return 0.5 * (special.erf((x - mu1) / (math.sqrt(2.0) * s1))
                      - special.erf((x - mu2) / (math.sqrt(2.0) * s2)))
    seg1 = abs(cdf_diff(r1))
    seg2 = abs(cdf_diff(r2) - cdf_diff(r1))
    seg3 = abs(-cdf_diff(r2))
    return 0.5 * float(seg1 + seg2 + seg3)


def trunc_norm_pdf(x, sigma, x_max):
    """Normalized density of N(0, sigma^2) truncated to [-x_max, x_max]."""
    z = special.erf(x_max / (math.sqrt(2.0) * sigma))
    return np.exp(-0.5 * (x / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma * z)


def trunc_norm_tv(s1, s2, x_max):
    """Exact d_TV between N(0, s1^2) and N(0, s2^2) both truncated to [-x_max, x_max]."""
    if np.isclose(s1, s2, rtol=1e-15):
        return 0.0
    if s1 > s2:
        s1, s2 = s2, s1
    z1 = special.erf(x_max / (math.sqrt(2.0) * s1))
    z2 = special.erf(x_max / (math.sqrt(2.0) * s2))
    arg = (2.0 * s1**2 * s2**2 / (s2**2 - s1**2)) * math.log((s2 * z2) / (s1 * z1))
    if arg <= 0.0:
        return 0.0
    x_star = min(math.sqrt(arg), x_max)
    c1 = special.erf(x_star / (math.sqrt(2.0) * s1)) / z1
    c2 = special.erf(x_star / (math.sqrt(2.0) * s2)) / z2
    return float(abs(c1 - c2))


def trunc_norm_lik_ratio_bound(s1, s2, x_max):
    """Exact sup_{|x|<=x_max} max(p1/p2, p2/p1) for truncated centered Gaussians."""
    if s1 > s2:
        s1, s2 = s2, s1
    z1 = special.erf(x_max / (math.sqrt(2.0) * s1))
    z2 = special.erf(x_max / (math.sqrt(2.0) * s2))
    r0 = (s2 * z2) / (s1 * z1)  # p1(0)/p2(0) >= 1
    rend = (s1 * z1) / (s2 * z2) * math.exp(0.5 * x_max**2 * (1.0 / s1**2 - 1.0 / s2**2))  # p2(x_max)/p1(x_max)
    return float(max(r0, rend)), float(r0), float(rend)


def trunc_norm_mi_bits(s1, s2, x_max, w=0.5, n_gl=256):
    """Exact I(i; X | D) in bits for two truncated Gaussians with prior (w, 1-w)."""
    xs, ws = gl_interval(0.0, x_max, n_gl)
    p1 = trunc_norm_pdf(xs, s1, x_max)
    p2 = trunc_norm_pdf(xs, s2, x_max)
    pw = w * p1 + (1.0 - w) * p2
    # factor 2 by evenness
    kl1 = 2.0 * float(np.sum(ws * p1 * np.log2(np.maximum(p1, 1e-300) / np.maximum(pw, 1e-300))))
    kl2 = 2.0 * float(np.sum(ws * p2 * np.log2(np.maximum(p2, 1e-300) / np.maximum(pw, 1e-300))))
    return w * kl1 + (1.0 - w) * kl2


# ---------------------------------------------------------------------------
# PART 1: Exact DPI trade-off theorems verification & sharpness checks
# ---------------------------------------------------------------------------

def run_part1_dpi_checks():
    rng = np.random.default_rng(20261225)
    n_trials = 5000
    max_viol_tv = 0.0
    max_viol_tv_min = 0.0
    max_viol_tv_avg = 0.0
    max_viol_mi_sup = 0.0
    max_viol_mi_avg = 0.0
    max_viol_js = 0.0
    max_viol_perr = 0.0
    max_viol_m_patch = 0.0

    for _ in range(n_trials):
        kZ = int(rng.integers(2, 6))
        kY = int(rng.integers(2, 6))
        w = float(rng.uniform(0.05, 0.95))
        pz1 = rng.dirichlet(np.ones(kZ) * 0.8)
        pz2 = rng.dirichlet(np.ones(kZ) * 0.8)
        py_z1 = rng.dirichlet(np.ones(kY) * 0.7, size=kZ)
        py_z2 = rng.dirichlet(np.ones(kY) * 0.7, size=kZ)
        py1 = pz1 @ py_z1
        py2 = pz2 @ py_z2

        dZ = tv_discrete(pz1, pz2)
        dY = tv_discrete(py1, py2)
        dz_vec = np.array([tv_discrete(py_z1[z], py_z2[z]) for z in range(kZ)])
        shared = (pz1 > 0) & (pz2 > 0)
        eps_sup = float(np.max(dz_vec[shared]))
        q = np.minimum(pz1, pz2)
        eps_min = float(np.sum(q * dz_vec) / (1.0 - dZ)) if dZ < 1.0 - 1e-15 else 0.0
        pzw = w * pz1 + (1.0 - w) * pz2
        pyw = w * py1 + (1.0 - w) * py2
        eps_avg = float(np.sum(pzw * dz_vec))

        max_viol_tv = max(max_viol_tv, dY - (dZ + (1.0 - dZ) * eps_sup))
        max_viol_tv_min = max(max_viol_tv_min, dY - (dZ + (1.0 - dZ) * eps_min))
        max_viol_tv_avg = max(max_viol_tv_avg, dY - (dZ + eps_avg))

        # JS bound
        hw = float(h2_bits(w))
        I_iY = float(w * np.sum(py1 * np.log2(py1 / pyw)) + (1.0 - w) * np.sum(py2 * np.log2(py2 / pyw)))
        I_iZ = float(w * np.sum(pz1 * np.log2(pz1 / pzw)) + (1.0 - w) * np.sum(pz2 * np.log2(pz2 / pzw)))
        pw_z = w * pz1 / pzw
        h_z = h2_bits(pw_z)
        I_iY_gZ = 0.0
        for z in range(kZ):
            p_y_gz = pw_z[z] * py_z1[z] + (1.0 - pw_z[z]) * py_z2[z]
            js_z = float(pw_z[z] * np.sum(py_z1[z] * np.log2(py_z1[z] / p_y_gz))
                         + (1.0 - pw_z[z]) * np.sum(py_z2[z] * np.log2(py_z2[z] / p_y_gz)))
            max_viol_js = max(max_viol_js, js_z - h_z[z] * dz_vec[z])
            I_iY_gZ += pzw[z] * js_z

        if eps_sup < 1.0 - 1e-12:
            lb_sup = (I_iY - eps_sup * hw) / (1.0 - eps_sup)
            max_viol_mi_sup = max(max_viol_mi_sup, lb_sup - I_iZ)
        max_viol_mi_avg = max(max_viol_mi_avg, (I_iY - eps_avg) - I_iZ)

        p_err = float(np.sum(np.minimum(w * pz1, (1.0 - w) * pz2)))
        max_viol_perr = max(max_viol_perr, min(w, 1.0 - w) * (1.0 - dZ) - p_err)

    # M-patch (M = 3, 4) mutual-information check
    for _ in range(1000):
        M = int(rng.integers(3, 5))
        kZ, kY = 3, 3
        w = rng.dirichlet(np.ones(M))
        pz = rng.dirichlet(np.ones(kZ), size=M)
        py_z = rng.dirichlet(np.ones(kY) * 0.4, size=(M, kZ))
        py = np.einsum("mz,mzy->my", pz, py_z)
        pzw = w @ pz
        pyw = w @ py
        H_i = float(-np.sum(w * np.log2(w)))
        I_iZ = float(np.sum(w[:, None] * pz * np.log2(pz / pzw[None, :])))
        I_iY = float(np.sum(w[:, None] * py * np.log2(py / pyw[None, :])))
        eps_max = 0.0
        for z in range(kZ):
            for i in range(M):
                for j in range(i + 1, M):
                    eps_max = max(eps_max, tv_discrete(py_z[i, z], py_z[j, z]))
        c = min(1.0, (M - 1) * eps_max)
        if c < 1.0 - 1e-12:
            lb_M = (I_iY - c * H_i) / (1.0 - c)
            max_viol_m_patch = max(max_viol_m_patch, lb_M - I_iZ)

    # Sharpness check: exact equality Delta_Y = Delta_Z + (1 - Delta_Z) * eps (4 outcomes for Y)
    eps_t = 0.25
    pz1_s = np.array([0.4, 0.6, 0.0])
    pz2_s = np.array([0.4, 0.0, 0.6])  # dZ = 0.6
    pyz1_s = np.array([[1.0, 0.0, 0.0, 0.0],
                       [0.0, 0.0, 1.0, 0.0],
                       [0.0, 0.0, 0.0, 1.0]])
    pyz2_s = np.array([[1.0 - eps_t, eps_t, 0.0, 0.0],
                       [0.0, 0.0, 1.0, 0.0],
                       [0.0, 0.0, 0.0, 1.0]])
    dZ_s = tv_discrete(pz1_s, pz2_s)
    dY_s = tv_discrete(pz1_s @ pyz1_s, pz2_s @ pyz2_s)
    rhs_s = dZ_s + (1.0 - dZ_s) * eps_t

    return {
        "n_trials_2patch": n_trials,
        "n_trials_Mpatch": 1000,
        "max_violation_tv_sup": max_viol_tv,
        "max_violation_tv_min": max_viol_tv_min,
        "max_violation_tv_avg": max_viol_tv_avg,
        "max_violation_js_bound": max_viol_js,
        "max_violation_mi_sup_bits": max_viol_mi_sup,
        "max_violation_mi_avg_bits": max_viol_mi_avg,
        "max_violation_bayes_err": max_viol_perr,
        "max_violation_Mpatch_mi_bits": max_viol_m_patch,
        "tightness_example": {
            "dZ": dZ_s, "eps": eps_t, "dY": dY_s,
            "rhs_dZ_plus_1mdZ_eps": rhs_s, "gap": abs(rhs_s - dY_s),
        },
        "tightness_eps0_binary": {
            "description": "Z in {0,1}, P1=(0.7,0.3), P2=(0.3,0.7), Y=Bern(p(Z)) with p(0)=0.15, p(1)=0.85",
            "dZ": 0.4, "dY": 0.28, "eps": 0.0, "H_Y_given_DZ_bits": float(h2_bits(0.15)),
        },
    }


# ---------------------------------------------------------------------------
# PART 2: Two-parent-vacuum CDL open-bubble model (H_1 > H_2 > H_I)
# ---------------------------------------------------------------------------

def solve_cdl_thin_wall(H_plus, H_minus, S1_over_Mpl3):
    """
    Exact thin-wall dS -> dS Coleman-de Luccia bubble radius and Euclidean action B
    in reduced Planck units (M_Pl = 1): V = 3 H^2.
    Solves sqrt(1 - H_-^2 R^2) - sqrt(1 - H_+^2 R^2) = (S1/2) R.
    """
    alpha = 0.5 * S1_over_Mpl3
    dV = 3.0 * (H_plus**2 - H_minus**2)
    rho0 = 3.0 * S1_over_Mpl3 / dV
    R_exact = rho0 / math.sqrt((1.0 - 0.5 * alpha * rho0)**2 + (rho0 * H_plus)**2)
    # Verify Israel junction residual directly
    res_junc = (math.sqrt(1.0 - H_minus**2 * R_exact**2)
                - math.sqrt(1.0 - H_plus**2 * R_exact**2)
                - alpha * R_exact)
    # Action B(R) = 2 pi^2 R^3 S1 + 4 pi^2/H_-^2 [(1-H_-^2 R^2)^{3/2}-1] - 4 pi^2/H_+^2 [(1-H_+^2 R^2)^{3/2}-1]
    def B_of_R(R):
        t_wall = 2.0 * math.pi**2 * R**3 * S1_over_Mpl3
        t_in = (4.0 * math.pi**2 / H_minus**2) * ((1.0 - H_minus**2 * R**2)**1.5 - 1.0)
        t_out = -(4.0 * math.pi**2 / H_plus**2) * ((1.0 - H_plus**2 * R**2)**1.5 - 1.0)
        return t_wall + t_in + t_out
    B_exact = B_of_R(R_exact)
    # Verify stationarity numerically
    opt = optimize.minimize_scalar(lambda r: -B_of_R(r), bounds=(0.1 * R_exact, min(0.999 / H_plus, 2.0 * R_exact)), method="bounded")
    dB_dR = (6.0 * math.pi**2 * R_exact**2 * S1_over_Mpl3
             - 12.0 * math.pi**2 * R_exact * math.sqrt(1.0 - H_minus**2 * R_exact**2)
             + 12.0 * math.pi**2 * R_exact * math.sqrt(1.0 - H_plus**2 * R_exact**2))
    # Flat-space limit comparison
    B_flat = 27.0 * math.pi**2 * S1_over_Mpl3**4 / (2.0 * dV**3)
    return {
        "H_plus": H_plus, "H_minus": H_minus, "Delta_V": dV,
        "R_B": R_exact, "H_plus_R_B": H_plus * R_exact, "H_minus_R_B": H_minus * R_exact,
        "rho_0": rho0, "junction_residual": res_junc, "dB_dR_at_RB": dB_dR,
        "B_CDL": B_exact, "B_flat": B_flat, "R_B_num_max": float(opt.x),
    }


def ds_mode_variance_normalized(m_over_H, x2):
    """
    Exact Bunch-Davies dimensionless variance v(m/H, x2) for real Fourier quadrature
    Y = (sqrt(2 k^3)/H_I) * (sqrt(2) Re psi_k) in quasi-de Sitter space at x2 = -k eta = k/(a H_I):
      v = (pi * x2^3 / 2) * |H_nu^{(1)}(x2)|^2,  nu = sqrt(9/4 - m^2/H^2).
    Equals 1 + x2^2 -> 1 as m -> 0, x2 -> 0.
    """
    nu2 = 2.25 - m_over_H**2
    nu = mp.sqrt(nu2) if nu2 >= 0 else 1j * mp.sqrt(-nu2)
    hval = mp.hankel1(nu, mp.mpf(x2))
    val = (mp.pi * mp.mpf(x2)**3 / 2) * (abs(hval)**2)
    return float(mp.re(val))


def model2a_metrics(H1, H2, H_I, m_chi_over_HI, m0_over_HI, g_portal, x2, chi_max,
                    sigma_Z, w=0.5, n_gl=256, n_z_eval=401):
    """
    Model 2A: continuous later quantum mode Y | chi_0 ~ N(0, v(chi_0))
    where m_psi^2(chi_0)/H_I^2 = m0^2/H_I^2 + g^2 (chi_0/H_I)^2.
    All field quantities expressed in units of H_I = 1 (with H_I = 1e-5 M_Pl for backreaction checks).
    """
    s1 = math.sqrt(3.0 / (8.0 * math.pi**2)) * (H1 / H_I)**2 / m_chi_over_HI
    s2 = math.sqrt(3.0 / (8.0 * math.pi**2)) * (H2 / H_I)**2 / m_chi_over_HI
    # chi_max in units of H_I
    dZ_chi = trunc_norm_tv(s1, s2, chi_max)
    Lam_chi, r0_chi, rend_chi = trunc_norm_lik_ratio_bound(s1, s2, chi_max)
    I_i_chi = trunc_norm_mi_bits(s1, s2, chi_max, w=w, n_gl=n_gl)

    # Precompute v(chi) on GL nodes in [0, chi_max] (even in chi), plus exact endpoint extrema
    xs, ws = gl_interval(0.0, chi_max, n_gl)
    vs = np.array([ds_mode_variance_normalized(math.sqrt(m0_over_HI**2 + (g_portal * x)**2), x2) for x in xs])

    # Marginal Y densities (even in y)
    p1_x = trunc_norm_pdf(xs, s1, chi_max)
    p2_x = trunc_norm_pdf(xs, s2, chi_max)
    # Exact endpoint values (v(x) is strictly decreasing on [0, chi_max])
    v_at_0 = ds_mode_variance_normalized(m0_over_HI, x2)
    v_at_max = ds_mode_variance_normalized(math.sqrt(m0_over_HI**2 + (g_portal * chi_max)**2), x2)
    vmin, vmax = min(v_at_0, v_at_max), max(v_at_0, v_at_max)
    y_breaks = [0.0, 0.2 * math.sqrt(vmin), math.sqrt(vmin), 3.0 * math.sqrt(vmin),
                math.sqrt(vmax), 3.0 * math.sqrt(vmax), 10.0 * math.sqrt(vmax)]
    y_breaks = sorted(set(y_breaks))
    ys_list, wy_list = [], []
    for a, b in zip(y_breaks[:-1], y_breaks[1:]):
        yn, yw = gl_interval(a, b, max(32, n_gl // 4))
        ys_list.append(yn)
        wy_list.append(yw)
    ys = np.concatenate(ys_list)
    wys = np.concatenate(wy_list)

    # Kernel K(y | x) = N(y; 0, v(x))
    K_yx = np.exp(-0.5 * (ys[:, None]**2) / vs[None, :]) / np.sqrt(2.0 * math.pi * vs[None, :])
    py1 = 2.0 * (K_yx @ (ws * p1_x))
    py2 = 2.0 * (K_yx @ (ws * p2_x))
    # Norm checks
    norm_y1 = 2.0 * float(np.sum(wys * py1))
    norm_y2 = 2.0 * float(np.sum(wys * py2))
    dY = float(np.sum(wys * np.abs(py1 - py2)))  # 0.5 * 2 * int_0^inf |py1 - py2| dy

    # Mutual info I(i; Y | D) in bits
    pyw = w * py1 + (1.0 - w) * py2
    I_iY = 2.0 * float(np.sum(wys * (
        w * py1 * np.log2(np.maximum(py1, 1e-300) / np.maximum(pyw, 1e-300))
        + (1.0 - w) * py2 * np.log2(np.maximum(py2, 1e-300) / np.maximum(pyw, 1e-300))
    )))

    # Differential entropies (in bits) to test "Z does not record Y"
    hY_1 = -2.0 * float(np.sum(wys * py1 * np.log2(np.maximum(py1, 1e-300))))
    hY_2 = -2.0 * float(np.sum(wys * py2 * np.log2(np.maximum(py2, 1e-300))))
    hY_gchi = 0.5 * np.log2(2.0 * math.pi * math.e * vs)
    hY_gchi_1 = 2.0 * float(np.sum(ws * p1_x * hY_gchi))
    hY_gchi_2 = 2.0 * float(np.sum(ws * p2_x * hY_gchi))
    I_Y_chi_1 = hY_1 - hY_gchi_1
    I_Y_chi_2 = hY_2 - hY_gchi_2
    # Variance ratios: E[Var(Y|chi)] / Var(Y)
    vbar1 = 2.0 * float(np.sum(ws * p1_x * vs))
    vbar2 = 2.0 * float(np.sum(ws * p2_x * vs))
    # Median/min/max conditional std
    # Linear correlation Cov(Y, chi) = 0 identically by parity

    # Exact Lipschitz constant L_Y = (1/sqrt(2 pi e)) * max_{x in [0, chi_max]} |d ln v / dx| via mpmath.diff
    def lnv_mp(x_val):
        m_ov_H = mp.sqrt(mp.mpf(m0_over_HI)**2 + (mp.mpf(g_portal) * x_val)**2)
        nu2 = mp.mpf("2.25") - m_ov_H**2
        nu = mp.sqrt(nu2) if nu2 >= 0 else 1j * mp.sqrt(-nu2)
        hv = mp.hankel1(nu, mp.mpf(x2))
        return mp.log((mp.pi * mp.mpf(x2)**3 / 2) * mp.re(hv * mp.conj(hv)))

    x_chk = np.linspace(0.0, chi_max, 41)
    dlnv_max = max(abs(float(mp.diff(lnv_mp, mp.mpf(float(x))))) for x in x_chk)
    L_Y = dlnv_max / math.sqrt(2.0 * math.pi * math.e)
    M_lip = chi_max * abs(1.0 / s1**2 - 1.0 / s2**2)

    # Noiseless vs noisy Z = chi_0 + eta_Z
    out = {
        "params": {
            "H1_over_HI": H1 / H_I, "H2_over_HI": H2 / H_I, "H_I_over_Mpl": H_I,
            "m_chi_over_HI": m_chi_over_HI, "m0_over_HI": m0_over_HI,
            "g_portal": g_portal, "x2": x2, "chi_max_over_HI": chi_max,
            "sigma_Z_over_HI": sigma_Z, "w": w,
        },
        "sigma1_over_HI": s1, "sigma2_over_HI": s2,
        "v_min": vmin, "v_max": vmax, "v_ratio_max_min": vmax / vmin,
        "norm_y1": norm_y1, "norm_y2": norm_y2,
        "Delta_Y": dY,
        "I_i_Y_bits": I_iY,
        "Delta_Z_noiseless": dZ_chi,
        "Lambda_noiseless": Lam_chi,
        "lik_ratio_at_0": r0_chi, "lik_ratio_at_chimax": rend_chi,
        "I_i_Z_noiseless_bits": I_i_chi,
        "P_err_Bayes_noiseless_w05": 0.5 * (1.0 - dZ_chi),
        "hY_1_bits": hY_1, "hY_2_bits": hY_2,
        "hY_given_DZ_1_bits": hY_gchi_1, "hY_given_DZ_2_bits": hY_gchi_2,
        "I_Y_Z_given_Di_1_bits": I_Y_chi_1, "I_Y_Z_given_Di_2_bits": I_Y_chi_2,
        "E_Var_given_DZ_over_Var_1": 1.0,  # because E[Y|chi]=0 => Var(Y) = E[Var(Y|chi)]!
        "E_Var_given_DZ_over_Var_2": 1.0,
        "Var_Y_1": vbar1, "Var_Y_2": vbar2,
        "Cov_Y_Z_given_Di": 0.0,
        "L_Y": L_Y, "M_loglik_lip": M_lip,
    }

    if sigma_Z > 0.0:
        # Full interval [-chi_max, chi_max] for noisy posterior
        xf, wf = gl_interval(-chi_max, chi_max, n_gl)
        vf = np.array([ds_mode_variance_normalized(math.sqrt(m0_over_HI**2 + (g_portal * abs(x))**2), x2) for x in xf])
        lp1_0 = -0.5 * (xf / s1)**2
        lp2_0 = -0.5 * (xf / s2)**2
        log_z1_norm = math.log(math.sqrt(2.0 * math.pi) * s1 * special.erf(chi_max / (math.sqrt(2.0) * s1)))
        log_z2_norm = math.log(math.sqrt(2.0 * math.pi) * s2 * special.erf(chi_max / (math.sqrt(2.0) * s2)))
        p1_0 = np.exp(lp1_0 - log_z1_norm)
        p2_0 = np.exp(lp2_0 - log_z2_norm)
        K_yf = np.exp(-0.5 * (ys[:, None]**2) / vf[None, :]) / np.sqrt(2.0 * math.pi * vf[None, :])

        # Helper for conditional TV at any z >= 0
        def tv_at_z(z_val):
            lk = -0.5 * ((z_val - xf) / sigma_Z)**2
            a1 = lp1_0 + lk
            a2 = lp2_0 + lk
            a1 -= np.max(a1)
            a2 -= np.max(a2)
            post1 = wf * np.exp(a1)
            post1 /= np.sum(post1)
            post2 = wf * np.exp(a2)
            post2 /= np.sum(post2)
            return float(np.sum(wys * np.abs((K_yf @ post1) - (K_yf @ post2))))

        # Integrate marginal Z over [0, chi_max + 5*sigma_Z], and search peak over extended domain
        z_max = chi_max + 5.0 * sigma_Z
        zs = np.linspace(0.0, z_max, n_z_eval)
        tv_z_vals = np.zeros_like(zs)
        pz1_vals = np.zeros_like(zs)
        pz2_vals = np.zeros_like(zs)
        lik_ratios = np.zeros_like(zs)
        for idx, z in enumerate(zs):
            lk = -0.5 * ((z - xf) / sigma_Z)**2
            w1 = wf * p1_0 * np.exp(lk) / (math.sqrt(2.0 * math.pi) * sigma_Z)
            w2 = wf * p2_0 * np.exp(lk) / (math.sqrt(2.0 * math.pi) * sigma_Z)
            pz1_z = float(np.sum(w1))
            pz2_z = float(np.sum(w2))
            pz1_vals[idx] = pz1_z
            pz2_vals[idx] = pz2_z
            if pz1_z > 0 and pz2_z > 0:
                lik_ratios[idx] = pz1_z / pz2_z
            tv_z_vals[idx] = tv_at_z(z)

        # Refine supremum across extended z range (handles large sigma_Z peak beyond chi_max + 5*sigma_Z)
        z_sup_hi = max(z_max, chi_max + 0.6 * sigma_Z**2)
        if z_sup_hi > z_max:
            zs_ext = np.linspace(0.0, z_sup_hi, 301)
            tv_ext = np.array([tv_at_z(zv) for zv in zs_ext])
            j_pk = int(np.argmax(tv_ext))
            lo_b = float(zs_ext[max(0, j_pk - 1)])
            hi_b = float(zs_ext[min(len(zs_ext) - 1, j_pk + 1)])
        else:
            j_pk = int(np.argmax(tv_z_vals))
            lo_b = float(zs[max(0, j_pk - 1)])
            hi_b = float(zs[min(len(zs) - 1, j_pk + 1)])
        opt_sup = optimize.minimize_scalar(lambda zv: -tv_at_z(zv), bounds=(lo_b, hi_b), method="bounded")
        eps_sup = float(-opt_sup.fun)
        z_at_sup = float(opt_sup.x)
        # Integrate with trapezoid on [0, z_max], factor 2 by evenness
        dZ_noisy = float(np.trapezoid(np.abs(pz1_vals - pz2_vals), zs))
        pzw_z = w * pz1_vals + (1.0 - w) * pz2_vals
        eps_avg = 2.0 * float(np.trapezoid(pzw_z * tv_z_vals, zs))
        # LSI analytical upper bound using strongest log-concavity rho = 1/sigma_Z^2 + 1/max(s1,s2)^2
        rho_lc = 1.0 / sigma_Z**2 + 1.0 / max(s1, s2)**2
        lsi_bound = L_Y * M_lip / rho_lc
        lsi_bound_simple = L_Y * M_lip * sigma_Z**2
        mask = (pz1_vals > 1e-300) & (pz2_vals > 1e-300)
        I_iZ_noisy = 2.0 * float(np.trapezoid(
            w * pz1_vals[mask] * np.log2(pz1_vals[mask] / pzw_z[mask])
            + (1.0 - w) * pz2_vals[mask] * np.log2(pz2_vals[mask] / pzw_z[mask]),
            zs[mask],
        ))
        out["noisy"] = {
            "Delta_Z": dZ_noisy,
            "I_i_Z_bits": I_iZ_noisy,
            "eps_sup": eps_sup,
            "z_at_eps_sup": z_at_sup,
            "eps_avg_w": eps_avg,
            "eps_tv_at_z0": float(tv_z_vals[0]),
            "eps_tv_at_zmax": float(tv_z_vals[-1]),
            "eps_tv_at_2zsuphi": float(tv_at_z(2.0 * z_sup_hi)) if z_sup_hi > z_max else float(tv_at_z(2.0 * z_max)),
            "Lambda_noisy_grid_max": float(np.max(np.maximum(lik_ratios, 1.0 / np.maximum(lik_ratios, 1e-300)))),
            "Lambda_global_bound": Lam_chi,
            "lsi_bound_tight": lsi_bound,
            "lsi_bound_simple": lsi_bound_simple,
            "lsi_ratio_actual_to_bound": eps_sup / lsi_bound if lsi_bound > 0 else 0.0,
            "norm_z1": 2.0 * float(np.trapezoid(pz1_vals, zs)),
            "norm_z2": 2.0 * float(np.trapezoid(pz2_vals, zs)),
            "P_err_Bayes_w05": 0.5 * (1.0 - dZ_noisy),
        }
    return out


def model2b_binary_threshold(H1, H2, H_I, m_chi_over_HI, chi_max, p_lo=0.15, p_hi=0.85,
                             p_flip=0.0, w=0.5, n_gl=256):
    """
    Model 2B: Kinematic two-body decay threshold observable Y in {0, 1} with
    P(Y=1 | chi_0, D) = p_hi if |chi_0| < tau else p_lo,
    and coarse 1-bit observable Z_bin = 1[|chi_0| > tau] (flipped with prob p_flip).
    tau is placed at the exact density crossing x_* where p_1(x_*) = p_2(x_*).
    """
    s1 = math.sqrt(3.0 / (8.0 * math.pi**2)) * (H1 / H_I)**2 / m_chi_over_HI
    s2 = math.sqrt(3.0 / (8.0 * math.pi**2)) * (H2 / H_I)**2 / m_chi_over_HI
    if s1 < s2:
        s1, s2 = s2, s1  # s1 > s2
    z1 = special.erf(chi_max / (math.sqrt(2.0) * s1))
    z2 = special.erf(chi_max / (math.sqrt(2.0) * s2))
    tau = math.sqrt((2.0 * s1**2 * s2**2 / (s1**2 - s2**2)) * math.log((s1 * z1) / (s2 * z2)))
    q1 = float(special.erf(tau / (math.sqrt(2.0) * s1)) / z1)  # P1(|chi| < tau | D)
    q2 = float(special.erf(tau / (math.sqrt(2.0) * s2)) / z2)  # P2(|chi| < tau | D), q2 > q1
    # Z_bin = 0 means |chi| < tau (noiseless); with readout flip prob p_flip:
    # P(Z=0 | i) = q_i (1-p_flip) + (1-q_i) p_flip
    pz1 = np.array([q1 * (1.0 - p_flip) + (1.0 - q1) * p_flip,
                    (1.0 - q1) * (1.0 - p_flip) + q1 * p_flip])
    pz2 = np.array([q2 * (1.0 - p_flip) + (1.0 - q2) * p_flip,
                    (1.0 - q2) * (1.0 - p_flip) + q2 * p_flip])
    # Joint P_i(Z, Y)
    p_y1_true = np.array([p_hi, p_lo])  # for true region 0 (|chi|<tau) and 1 (|chi|>=tau)
    def joint(q_i):
        pt = np.array([q_i, 1.0 - q_i])
        J = np.zeros((2, 2))  # (z, y)
        for t in (0, 1):
            for z in (0, 1):
                kz = (1.0 - p_flip) if z == t else p_flip
                J[z, 1] += pt[t] * kz * p_y1_true[t]
                J[z, 0] += pt[t] * kz * (1.0 - p_y1_true[t])
        return J
    J1, J2 = joint(q1), joint(q2)
    py1 = J1.sum(axis=0)
    py2 = J2.sum(axis=0)
    pyz1 = J1 / pz1[:, None]
    pyz2 = J2 / pz2[:, None]
    dY = tv_discrete(py1, py2)
    dZ = tv_discrete(pz1, pz2)
    eps_0 = tv_discrete(pyz1[0], pyz2[0])
    eps_1 = tv_discrete(pyz1[1], pyz2[1])
    eps_sup = max(eps_0, eps_1)
    pzw = w * pz1 + (1.0 - w) * pz2
    pyw = w * py1 + (1.0 - w) * py2
    I_iZ = float(w * np.sum(pz1 * np.log2(pz1 / pzw)) + (1.0 - w) * np.sum(pz2 * np.log2(pz2 / pzw)))
    I_iY = float(w * np.sum(py1 * np.log2(py1 / pyw)) + (1.0 - w) * np.sum(py2 * np.log2(py2 / pyw)))
    # Conditional entropies H(Y|D,Z,i) and I(Y;Z|D,i)
    HY1 = float(h2_bits(py1[1]))
    HY2 = float(h2_bits(py2[1]))
    HY_gZ1 = float(np.sum(pz1 * h2_bits(pyz1[:, 1])))
    HY_gZ2 = float(np.sum(pz2 * h2_bits(pyz2[:, 1])))
    Lam = float(max(np.max(pz1 / pz2), np.max(pz2 / pz1)))
    return {
        "tau_over_HI": tau, "p_lo": p_lo, "p_hi": p_hi, "p_flip": p_flip,
        "q1_below_tau": q1, "q2_below_tau": q2,
        "Delta_Y": dY, "Delta_Z": dZ, "dY_over_dZ": dY / dZ if dZ > 0 else 0.0,
        "eps_z0": eps_0, "eps_z1": eps_1, "eps_sup": eps_sup,
        "Lambda": Lam, "P_err_Bayes_w05": 0.5 * (1.0 - dZ),
        "I_i_Z_bits": I_iZ, "I_i_Y_bits": I_iY,
        "H_Y_given_D1_bits": HY1, "H_Y_given_D2_bits": HY2,
        "H_Y_given_DZ1_bits": HY_gZ1, "H_Y_given_DZ2_bits": HY_gZ2,
        "I_Y_Z_given_D1_bits": HY1 - HY_gZ1, "I_Y_Z_given_D2_bits": HY2 - HY_gZ2,
    }


# ---------------------------------------------------------------------------
# PART 3: Unscreened open-bubble (STY/GMST) Gaussian Schur-complement analysis
# ---------------------------------------------------------------------------

def gmst_mode_spectrum(p, nu_prime, rho_abs, delta_p):
    """
    GMST (astro-ph/9811257) Eq. (123)/(145) dimensionless open-bubble continuum factor
    F_i(p) = [2 (cosh(pi p) + |varrho_+| cos(delta_p)) / sinh^2(pi p)] * |Gamma(nu'+1/2)/Gamma(nu'+ip+1)|^2
    normalized relative to the flat-dS limit (rho=0, p>>1).
    """
    val_mp = (2 * (mp.cosh(mp.pi * p) + rho_abs * mp.cos(delta_p)) / (mp.sinh(mp.pi * p)**2)
              * abs(mp.gamma(nu_prime + mp.mpf("0.5")) / mp.gamma(nu_prime + 1j * p + 1))**2)
    # Wait: for p >> 1, |Gamma(nu'+ip+1)|^2 ~ 2 pi p^{2 nu' + 1} e^{-pi p}, and 2 cosh/sinh^2 ~ 4 e^{-pi p}.
    # Multiply by p^{2 nu' + 1} to get flat-limit normalized shape!
    # Check nu'=1 (massless): |Gamma(3/2)|^2 = pi/4, |Gamma(2+ip)|^2 = (1+p^2) pi p / sinh(pi p)
    # => F(p) = 2 (cosh + rho cos)/(sinh pi p) * (pi/4) / ((1+p^2) pi p) = (cosh + rho cos) / (2 p (1+p^2) sinh pi p)
    # Compare to flat p^3 -> 1/(2 p^3) as p -> inf! So 2 p^3 * F(p) -> 1!
    return float(val_mp)


def run_part3_open_bubble_gaussian():
    # Two distinct parent vacua -> distinct thin-wall reflection amplitudes on the same target pocket (H_I, slow-roll nu'=0.98)
    nu_p = 0.98
    # Illustrative thin-wall reflection amplitudes reflecting distinct parent curvatures H_1 > H_2 > H_I:
    # For a thin wall with effective potential step height U_i ~ (H_i/H_I)^2 - 1, R_i(p) = U_i / (U_i + 2 p^2 + 2i p sqrt(U_i))
    # Here we use the exact 1D Dirac-delta barrier reflection amplitude varrho_+(p) = -i lambda_i / (p + i lambda_i),
    # with lambda_i = (H_i^2 - H_I^2)/(2 H_I^2) > 0, satisfying |varrho_+|^2 <= 1 exactly!
    # Patch 1: strong barrier lam1 = 4.0 (H1 = 3.0 H_I); Patch 2: moderate barrier lam2 = 0.2 (H2 = sqrt(1.4) H_I)
    # (Also note lam2 = 1.5 gives very close thin-wall spectra |F1/F2 - 1| <= 0.013.)
    H_I = 1.0
    lam1 = 4.0
    lam2 = 0.2
    lam2_mild = 1.5

    def refl(p, lam):
        return -1j * lam / (p + 1j * lam)

    def gmst_delta(p, r):
        # Exact combination of GMST (astro-ph/9811257) Eqs. (123) and (144):
        # Re(rho_+ * conj(T_S^p) / T_S^p) = |rho_+| * cos(delta_p), with
        # T_S^p proportional to (2 + i p) Gamma(1 + i p) / Gamma(nu' + i p + 1).
        # Fixes both (a) not squaring r/|r| and (b) GMST Eq. (146)'s sign typo swapping
        # Gamma(nu' +- ip + 1) (and restores |rho_+| omitted in Eq. (145)).
        T_fac = (2 + 1j * p) * mp.gamma(1 + 1j * p) / mp.gamma(nu_p + 1j * p + 1)
        return float(mp.arg(r * mp.conj(T_fac) / T_fac))

    # Low-p continuum spectrum ratio F1(p) / F2(p)
    p_grid = np.array([0.2, 0.5, 1.0, 2.0, 5.0, 10.0])
    spec_rows = []
    for p in p_grid:
        r1 = refl(p, lam1)
        r2 = refl(p, lam2)
        f1 = gmst_mode_spectrum(p, nu_p, abs(r1), gmst_delta(p, r1))
        f2 = gmst_mode_spectrum(p, nu_p, abs(r2), gmst_delta(p, r2))
        spec_rows.append({"p": float(p), "abs_rho1": abs(r1), "abs_rho2": abs(r2),
                          "F1_over_F2": f1 / f2, "TV_single_mode": tv_two_centered_gaussians(f1, f2)})

    def open_sw_Cl(l_max, zeta, lam, n_p=120, p_max=80.0):
        # Integrate p in [0.05, p_max] on GL subintervals; normalize flat-dS limit Pi(p -> inf) -> 1
        p_edges = [0.05, 1.0, 3.0, 8.0, 18.0, 40.0, p_max]
        p_edges = [e for e in p_edges if e <= p_max + 1e-12]
        if p_edges[-1] < p_max:
            p_edges.append(p_max)
        n_sub = max(12, n_p // (len(p_edges) - 1))
        ps, wps = [], []
        for a, b in zip(p_edges[:-1], p_edges[1:]):
            pn, pw = gl_interval(a, b, n_sub)
            ps.append(pn)
            wps.append(pw)
        ps = np.concatenate(ps)
        wps = np.concatenate(wps)
        uv_norm = float(mp.pi / (2 * abs(mp.gamma(nu_p + mp.mpf("0.5")))**2))
        Pi = np.zeros_like(ps)
        for j, p in enumerate(ps):
            r = refl(p, lam)
            dp = gmst_delta(p, r)
            Pi[j] = uv_norm * (p**(2 * nu_p + 1)) * gmst_mode_spectrum(p, nu_p, abs(r), dp)
        Cl = np.zeros(l_max + 1)
        for j, p in enumerate(ps):
            cz = mp.cosh(zeta)
            sz = mp.sinh(zeta)
            norm2 = mp.mpf(1)
            for l in range(1, l_max + 1):
                norm2 *= (p * p + l * l)
                if l < 2:
                    continue
                plm = mp.legenp(1j * p - mp.mpf("0.5"), -l - mp.mpf("0.5"), cz, type=3)
                phi2 = float(mp.re(norm2 * (mp.pi / (2 * sz)) * (abs(plm)**2)))
                Cl[l] += wps[j] * (Pi[j] / p) * phi2
        return Cl, float(Pi[-1])

    # Verify flat limit of our H^3 radial function formula once at zeta=1e-3, p=1e3 (x = 1.0)
    z_test, p_test = 1e-3, 1e3
    radial_checks = {}
    for l in range(0, 4):
        plm = mp.legenp(1j * p_test - mp.mpf("0.5"), -l - mp.mpf("0.5"), mp.cosh(z_test), type=3)
        norm2 = mp.fprod(p_test**2 + m**2 for m in range(1, l + 1)) if l >= 1 else mp.mpf(1)
        phi2_h3 = float(mp.re(norm2 * (mp.pi / (2 * mp.sinh(z_test))) * abs(plm)**2))
        jl2_flat = float(special.spherical_jn(l, p_test * z_test)**2)
        radial_checks[f"l={l}"] = {"phi2_H3": phi2_h3, "jl2_flat": jl2_flat,
                                   "rel_err": abs(phi2_h3 - jl2_flat) / jl2_flat}

    # Compute C_{l,1}, C_{l,2} for l = 2..12 at zeta = 0.8 (large curvature) and zeta = 0.4
    l_max = 12
    sky_results = {}
    for zeta in (0.8, 0.4):
        Cl1, pi1_uv = open_sw_Cl(l_max, zeta, lam1, n_p=120, p_max=80.0)
        Cl2, pi2_uv = open_sw_Cl(l_max, zeta, lam2, n_p=120, p_max=80.0)
        # Disjoint multipoles: Z = a_{2,0}, Y = a_{3,0}
        dY_disjoint = tv_two_centered_gaussians(Cl1[3], Cl2[3])
        eps_disjoint = dY_disjoint  # independent!
        # Two-direction sky temperatures Z = Delta T(n1), Y = Delta T(n2) truncated to 2 <= l <= l_max
        ls = np.arange(2, l_max + 1)
        w_l = (2 * ls + 1) / (4.0 * math.pi)
        sig1_sq = float(np.sum(w_l * Cl1[2:]))
        sig2_sq = float(np.sum(w_l * Cl2[2:]))
        dY_spot = tv_two_centered_gaussians(sig1_sq, sig2_sq)
        thetas_deg = [30.0, 60.0, 90.0, 120.0, 180.0]
        spot_rows = []
        for th_deg in thetas_deg:
            ct = math.cos(math.radians(th_deg))
            P_l = np.array([float(special.eval_legendre(l, ct)) for l in ls])
            c1 = float(np.sum(w_l * Cl1[2:] * P_l))
            c2 = float(np.sum(w_l * Cl2[2:] * P_l))
            B1 = c1 / sig1_sq
            B2 = c2 / sig2_sq
            S1 = sig1_sq - B1 * c1
            S2 = sig2_sq - B2 * c2
            # Average E_{Z ~ P_w}[d_TV(P1(Y|z), P2(Y|z))] for w=0.5
            s_max = max(math.sqrt(sig1_sq), math.sqrt(sig2_sq))
            zn, zw = gl_interval(-7.0 * s_max, 7.0 * s_max, 128)
            pz1 = np.exp(-0.5 * zn**2 / sig1_sq) / math.sqrt(2.0 * math.pi * sig1_sq)
            pz2 = np.exp(-0.5 * zn**2 / sig2_sq) / math.sqrt(2.0 * math.pi * sig2_sq)
            pzw = 0.5 * (pz1 + pz2)
            tv_z = np.array([tv_two_gaussians_1d(B1 * z, S1, B2 * z, S2) for z in zn])
            eps_avg = float(np.sum(zw * pzw * tv_z))
            eps_z0 = tv_two_centered_gaussians(S1, S2)
            # sup_z d_TV = 1 whenever B1 != B2; else dY_spot
            eps_sup = 1.0 if abs(B1 - B2) > 1e-12 else dY_spot
            spot_rows.append({
                "theta_deg": th_deg, "B1": B1, "B2": B2, "B1_minus_B2": B1 - B2,
                "S1": S1, "S2": S2, "S1_over_S2": S1 / S2,
                "eps_at_z0": eps_z0, "eps_avg_w05": eps_avg, "eps_sup": eps_sup,
                "ratio_eps_avg_over_dY": eps_avg / dY_spot if dY_spot > 0 else 0.0,
            })
        # Also verify the symmetric equal-variance minimum over ANY (B1, B2) when B1 = B2 = r:
        sky_results[f"zeta={zeta}"] = {
            "Pi1_uv_at_p18": pi1_uv, "Pi2_uv_at_p18": pi2_uv,
            "Cl1_l2_to_12": Cl1[2:].tolist(),
            "Cl2_l2_to_12": Cl2[2:].tolist(),
            "disjoint_a2_a3": {
                "C2_1": float(Cl1[2]), "C2_2": float(Cl2[2]),
                "C3_1": float(Cl1[3]), "C3_2": float(Cl2[3]),
                "Delta_Z": tv_two_centered_gaussians(Cl1[2], Cl2[2]),
                "Delta_Y": dY_disjoint, "eps_sup": eps_disjoint,
            },
            "two_spot_sky": {
                "sig1_sq": sig1_sq, "sig2_sq": sig2_sq,
                "Delta_Y": dY_spot, "Delta_Z": dY_spot,
                "angles": spot_rows,
            },
        }

    # Check convergence of open_sw_Cl across n_p and p_max (all l = 2..12) at zeta=0.8
    cl_p40 = open_sw_Cl(12, 0.8, lam1, n_p=100, p_max=40.0)[0][2:]
    cl_p80_120 = open_sw_Cl(12, 0.8, lam1, n_p=120, p_max=80.0)[0][2:]
    cl_p80_240 = open_sw_Cl(12, 0.8, lam1, n_p=240, p_max=80.0)[0][2:]
    cl_conv = {
        "max_rel_diff_pmax40_to_80_l2_12": float(np.max(np.abs(cl_p40 - cl_p80_120) / cl_p80_120)),
        "max_rel_diff_pmax40_to_80_l2_6": float(np.max(np.abs(cl_p40[:5] - cl_p80_120[:5]) / cl_p80_120[:5])),
        "max_rel_diff_np120_to_240_l2_12": float(np.max(np.abs(cl_p80_120 - cl_p80_240) / cl_p80_240)),
    }

    # Check trivial shared-mode linear combination (Z = a_2, Y = a_2 + a_10 with C10,1 = C10,2)
    C2_1, C2_2 = sky_results["zeta=0.8"]["Cl1_l2_to_12"][0], sky_results["zeta=0.8"]["Cl2_l2_to_12"][0]
    C10_common = 0.5 * (sky_results["zeta=0.8"]["Cl1_l2_to_12"][8] + sky_results["zeta=0.8"]["Cl2_l2_to_12"][8])
    shared_mode_demo = {
        "Delta_Y": tv_two_centered_gaussians(C2_1 + C10_common, C2_2 + C10_common),
        "Delta_Z": tv_two_centered_gaussians(C2_1, C2_2),
        "eps_sup": 0.0,
        "B1_minus_B2": 0.0, "S1_minus_S2": 0.0,
        "note": "Algebraically satisfies Schur-complement theorem, but Z=a_2 is literally an additive summand of Y=a_2+a_10.",
    }

    # Random Gaussian Schur-complement equivalence test (2D Z, 2D Y)
    rng = np.random.default_rng(12345)
    A = rng.normal(size=(2, 2))
    S_common = A @ A.T + 0.5 * np.eye(2)
    B_common = rng.normal(size=(2, 2))
    L1 = rng.normal(size=(2, 2))
    L2 = rng.normal(size=(2, 2))
    SZZ1 = L1 @ L1.T + 0.5 * np.eye(2)
    SZZ2 = L2 @ L2.T + 0.5 * np.eye(2)
    Sig1 = np.block([[SZZ1, SZZ1 @ B_common.T], [B_common @ SZZ1, B_common @ SZZ1 @ B_common.T + S_common]])
    Sig2 = np.block([[SZZ2, SZZ2 @ B_common.T], [B_common @ SZZ2, B_common @ SZZ2 @ B_common.T + S_common]])
    B1_chk = Sig1[2:, :2] @ np.linalg.inv(Sig1[:2, :2])
    B2_chk = Sig2[2:, :2] @ np.linalg.inv(Sig2[:2, :2])
    S1_chk = Sig1[2:, 2:] - B1_chk @ Sig1[:2, 2:]
    S2_chk = Sig2[2:, 2:] - B2_chk @ Sig2[:2, 2:]

    return {
        "lam1": lam1, "lam2": lam2, "lam2_mild_note": lam2_mild, "nu_prime": nu_p,
        "continuum_mode_ratios": spec_rows,
        "H3_radial_flat_limit_check": radial_checks,
        "open_sw_quadrature_convergence": cl_conv,
        "sky_results": sky_results,
        "shared_mode_demo": shared_mode_demo,
        "schur_complement_2d_check": {
            "max_abs_B_diff": float(np.max(np.abs(B1_chk - B2_chk))),
            "max_abs_S_diff": float(np.max(np.abs(S1_chk - S2_chk))),
        },
    }


# ---------------------------------------------------------------------------
# PART 4: Convergence, limits, and Monte Carlo cross-check
# ---------------------------------------------------------------------------

def run_mc_crosscheck_2a(res2a, n_mc=200000, seed=42):
    """Independent Monte Carlo sampling of the Born probabilities for Model 2A (noiseless & noisy)."""
    rng = np.random.default_rng(seed)
    p = res2a["params"]
    s1, s2 = res2a["sigma1_over_HI"], res2a["sigma2_over_HI"]
    chi_max = p["chi_max_over_HI"]
    m0 = p["m0_over_HI"]
    g = p["g_portal"]
    x2 = p["x2"]
    sigma_Z = p["sigma_Z_over_HI"]

    def sample_trunc(s, n):
        a, b = -chi_max / s, chi_max / s
        return stats.truncnorm.rvs(a, b, loc=0.0, scale=s, size=n, random_state=rng)

    chi1 = sample_trunc(s1, n_mc)
    chi2 = sample_trunc(s2, n_mc)
    # Build fast spline/interp for v(chi) on [0, chi_max]
    xg = np.linspace(0.0, chi_max, 200)
    vg = np.array([ds_mode_variance_normalized(math.sqrt(m0**2 + (g * x)**2), x2) for x in xg])
    v1 = np.interp(np.abs(chi1), xg, vg)
    v2 = np.interp(np.abs(chi2), xg, vg)
    y1 = rng.normal(0.0, np.sqrt(v1))
    y2 = rng.normal(0.0, np.sqrt(v2))
    # Empirical histogram TV (with fixed bins) and compare to exact binned GL integral
    bins = np.quantile(np.concatenate([y1, y2]), np.linspace(0.0, 1.0, 41))
    h1, _ = np.histogram(y1, bins=bins, density=False)
    h2, _ = np.histogram(y2, bins=bins, density=False)
    dY_mc_binned = tv_discrete(h1 / n_mc, h2 / n_mc)
    # Exact continuous TV is always >= binned TV; also compute exact TV on those 40 bins via GL
    # Actually compare using mean(|y|), Var(Y), and binned TV error vs direct quadrature on same bins
    var1_mc, var2_mc = float(np.var(y1)), float(np.var(y2))
    # Conditional slice check: |Z - z0| < delta around z0 = 0.3 * chi_max
    z1 = chi1 + rng.normal(0.0, sigma_Z, size=n_mc)
    z2 = chi2 + rng.normal(0.0, sigma_Z, size=n_mc)
    z0 = 0.3 * chi_max
    hw = 0.05 * chi_max
    m1 = np.abs(z1 - z0) < hw
    m2 = np.abs(z2 - z0) < hw
    y1s, y2s = y1[m1], y2[m2]
    sbins = np.linspace(-3.0 * np.std(y1s), 3.0 * np.std(y1s), 13)
    sbins = np.concatenate([[-np.inf], sbins, [np.inf]])
    hs1, _ = np.histogram(y1s, bins=sbins)
    hs2, _ = np.histogram(y2s, bins=sbins)
    dY_cond_mc = tv_discrete(hs1 / len(y1s), hs2 / len(y2s))
    # Check noiseless dZ
    hchi1, _ = np.histogram(chi1, bins=np.linspace(-chi_max, chi_max, 41))
    hchi2, _ = np.histogram(chi2, bins=np.linspace(-chi_max, chi_max, 41))
    dZ_mc_binned = tv_discrete(hchi1 / n_mc, hchi2 / n_mc)
    # Verify exact variance of Y in MC vs GL
    return {
        "n_mc_per_patch": n_mc,
        "Var_Y_1_mc": var1_mc, "Var_Y_1_gl": res2a["Var_Y_1"],
        "Var_Y_1_rel_err": abs(var1_mc - res2a["Var_Y_1"]) / res2a["Var_Y_1"],
        "Var_Y_2_mc": var2_mc, "Var_Y_2_gl": res2a["Var_Y_2"],
        "Var_Y_2_rel_err": abs(var2_mc - res2a["Var_Y_2"]) / res2a["Var_Y_2"],
        "Delta_Y_mc_40bins": dY_mc_binned,
        "Delta_Y_gl_continuous": res2a["Delta_Y"],
        "Delta_Z_mc_40bins": dZ_mc_binned,
        "Delta_Z_exact_continuous": res2a["Delta_Z_noiseless"],
        "Delta_Y_cond_mc_slice_z0": dY_cond_mc,
        "n_cond_patch1": int(len(y1s)), "n_cond_patch2": int(len(y2s)),
        "Cov_Y_Z_1_mc": float(np.cov(y1, z1)[0, 1]),
        "Cov_Y_Z_2_mc": float(np.cov(y2, z2)[0, 1]),
    }


def main():
    print("Running Part 1: DPI trade-off theorems...")
    part1 = run_part1_dpi_checks()
    print(f"  max violations: TV_sup={part1['max_violation_tv_sup']:.2e}, "
          f"TV_min={part1['max_violation_tv_min']:.2e}, TV_avg={part1['max_violation_tv_avg']:.2e}, "
          f"MI_sup={part1['max_violation_mi_sup_bits']:.2e}, Mpatch={part1['max_violation_Mpatch_mi_bits']:.2e}")

    print("Running Part 2: CDL thin-wall two-parent-vacuum open-bubble background...")
    # Reduced Planck units (M_Pl = 1): H_I = 1e-5, H_2 = 1.5e-5, H_1 = 3.5e-5, S1 = 1e-6
    # Gives genuine semiclassical CDL bounces (B_i >> 1, H_i R_{B,i} < 1, no symmetry!)
    H_I = 1.0e-5
    H_2 = 1.5e-5
    H_1 = 3.5e-5
    S1 = 1.0e-6
    cdl1 = solve_cdl_thin_wall(H_1, H_I, S1)
    cdl2 = solve_cdl_thin_wall(H_2, H_I, S1)
    print(f"  Patch 1: R_B={cdl1['R_B']:.4e}, H1*R_B={cdl1['H_plus_R_B']:.4f}, B1={cdl1['B_CDL']:.4e}, res={cdl1['junction_residual']:.2e}")
    print(f"  Patch 2: R_B={cdl2['R_B']:.4e}, H2*R_B={cdl2['H_plus_R_B']:.4f}, B2={cdl2['B_CDL']:.4e}, res={cdl2['junction_residual']:.2e}")

    # Natural spectator parameters in units of H_I:
    # m_chi / H_I = 0.05  =>  sigma_1 = 47.76 H_I, sigma_2 = 8.77 H_I (ratio sigma_1/sigma_2 = 5.44)
    # In Planck units: chi_max = 18 H_I = 1.8e-4 M_Pl << M_Pl!
    m_chi = 0.05
    m0 = 0.06
    g_portal = 0.075  # m_psi(chi_max) = sqrt(0.06^2 + 1.35^2) = 1.351 H_I (< 1.5 H_I => real nu, squeezed!)
    x2 = math.exp(-3.5)  # ~0.0302, solidly super-horizon (3.5 e-folds after horizon crossing)
    chi_max = 18.0  # in H_I units (= 1.8e-4 M_Pl << M_Pl)
    # Natural interior-inflation quantum fluctuation accumulated over Delta N_1 = 1 e-fold between nucleation and Z:
    sigma_Z_nat = 1.0 / (2.0 * math.pi)  # ~0.159 H_I

    # Check backreaction explicitly in reduced Planck units (M_Pl = 1, V_i = 3 M_Pl^2 H_i^2)
    # Parent vacua include -(1/2) lambda_{sigma,psi} (sigma - sigma_0)^2 psi^2 giving M_{psi,i} = 10 H_1 >> H_i
    # (same M_psi in both parent vacua via (sigma_{+,1}-sigma_0)^2 = (sigma_{+,2}-sigma_0)^2 = v_sigma^2),
    # eliminating IR Hartree backreaction in the parents while leaving m_psi^2(chi_0) = m_0^2 + g^2 chi_0^2 inside the pocket.
    sig1_in_HI = math.sqrt(3.0 / (8.0 * math.pi**2)) * (H_1 / H_I)**2 / m_chi
    sig2_in_HI = math.sqrt(3.0 / (8.0 * math.pi**2)) * (H_2 / H_I)**2 / m_chi
    M_psi_parent = 10.0 * H_1
    psi_var_1ef = 1.0 / (4.0 * math.pi**2)
    psi_var_60ef = 60.0 / (4.0 * math.pi**2)
    psi_var_sy = 3.0 / (8.0 * math.pi**2 * m0**2)
    backreaction = {
        "patch1_parent_frac": 0.5 * (m_chi * H_I)**2 * (sig1_in_HI * H_I)**2 / (3.0 * H_1**2),
        "patch2_parent_frac": 0.5 * (m_chi * H_I)**2 * (sig2_in_HI * H_I)**2 / (3.0 * H_2**2),
        "pocket_at_chimax_frac": 0.5 * (m_chi * H_I)**2 * (chi_max * H_I)**2 / (3.0 * H_I**2),
        "psi_fluct_at_0_frac_1efold": 0.5 * (m0 * H_I)**2 * (psi_var_1ef * H_I**2) / (3.0 * H_I**2),
        "psi_fluct_at_0_frac_60efold": 0.5 * (m0 * H_I)**2 * (psi_var_60ef * H_I**2) / (3.0 * H_I**2),
        "psi_fluct_at_0_frac_SY_eq": 0.5 * (m0 * H_I)**2 * (psi_var_sy * H_I**2) / (3.0 * H_I**2),
        "parent_psi_portal_M_over_H1": M_psi_parent / H_1,
        "parent_psi_thermal_suppression_exp": math.exp(-2.0 * math.pi * M_psi_parent / H_1),
        "parent_diff_loop_shift_over_mchi2": (g_portal**2 * (H_1**4 - H_2**4) / (16.0 * math.pi**2 * M_psi_parent**2)) / (m_chi * H_I)**2,
        "pocket_1efold_hartree_over_mchi2": (g_portal**2 * psi_var_1ef) / m_chi**2,
        "pocket_CW_dmchi2_over_mchi2_at_chimax": (g_portal**4 * chi_max**2 / (16.0 * math.pi**2)) / m_chi**2,
        "chi_max_in_Mpl": chi_max * H_I,
        "m_psi_at_0_over_HI": m0,
        "m_psi_at_chimax_over_HI": math.sqrt(m0**2 + (g_portal * chi_max)**2),
        "interior_chi_fluct_over_sigma2": (math.sqrt(60.0) / (2.0 * math.pi)) / sig2_in_HI,
        "sigma_Z_nat_over_HI": sigma_Z_nat,
        "note": "With sigma-portal -(1/2)lambda_{sig,psi}(sigma-sigma_0)^2 psi^2 (M_psi=10 H_1 in both parents, 0 in pocket), all parent/interior backreaction ratios are << 1 for Delta N_1 ~ O(1) e-folds; chi_max=1.8e-4 M_Pl << M_Pl.",
    }
    print(f"  m_psi range: [{backreaction['m_psi_at_0_over_HI']:.3f}, {backreaction['m_psi_at_chimax_over_HI']:.3f}] H_I")
    print(f"  backreaction: parent1={backreaction['patch1_parent_frac']:.2e}, parent2={backreaction['patch2_parent_frac']:.2e}, pocket={backreaction['pocket_at_chimax_frac']:.2e}")

    print("Running Model 2A (headline + noise scan + Pareto frontier + limits)...")
    headline_2a = model2a_metrics(H_1, H_2, H_I, m_chi, m0, g_portal, x2, chi_max,
                                  sigma_Z=sigma_Z_nat, w=0.5, n_gl=256, n_z_eval=401)
    print(f"  2A headline: dY={headline_2a['Delta_Y']:.4f}, dZ0={headline_2a['Delta_Z_noiseless']:.4f}, "
          f"Lam0={headline_2a['Lambda_noiseless']:.3f}, eps_sup(nat)={headline_2a['noisy']['eps_sup']:.3e}, "
          f"LSI_bd={headline_2a['noisy']['lsi_bound_tight']:.3e}")
    print(f"  2A non-rec: hY1={headline_2a['hY_1_bits']:.3f}, h(Y|DZ1)={headline_2a['hY_given_DZ_1_bits']:.3f}, "
          f"I(Y;Z|D1)={headline_2a['I_Y_Z_given_Di_1_bits']:.3f} bits, v_ratio={headline_2a['v_ratio_max_min']:.2f}")

    # Noise scan sigma_Z / H_I
    noise_scan = []
    for sZ in (0.05, 0.15915494309189535, 0.5, 1.0, 2.0, 5.0, 15.0, 50.0):
        r = model2a_metrics(H_1, H_2, H_I, m_chi, m0, g_portal, x2, chi_max,
                            sigma_Z=sZ, w=0.5, n_gl=256, n_z_eval=401)
        noise_scan.append({"sigma_Z_over_HI": sZ, **r["noisy"]})

    # Pareto frontier over chi_max in [12, 100] (incl. near-untruncated limit chi_max=150)
    pareto_2a = []
    for cm in (12.0, 15.0, 18.0, 22.0, 28.0, 40.0, 150.0):
        g_use = min(g_portal, 1.35 / cm)
        r = model2a_metrics(H_1, H_2, H_I, m_chi, m0, g_use, x2, cm,
                            sigma_Z=sigma_Z_nat, w=0.5, n_gl=256, n_z_eval=301)
        pareto_2a.append({
            "chi_max": cm, "g_portal": g_use, "Delta_Y": r["Delta_Y"],
            "Delta_Z_noiseless": r["Delta_Z_noiseless"], "Lambda_noiseless": r["Lambda_noiseless"],
            "I_i_Z_bits": r["I_i_Z_noiseless_bits"], "I_i_Y_bits": r["I_i_Y_bits"],
            "P_err_Bayes_w05": r["P_err_Bayes_noiseless_w05"],
            "eps_sup_nat": r["noisy"]["eps_sup"], "eps_avg_nat": r["noisy"]["eps_avg_w"],
            "I_Y_Z_1_bits": r["I_Y_Z_given_Di_1_bits"],
        })

    # Limiting cases: H_1 -> H_2 and varying prior w
    limit_H = []
    for h1_ratio in (1.5, 1.55, 1.7, 2.0, 2.5, 3.5, 4.0):
        r = model2a_metrics(h1_ratio * H_I, H_2, H_I, m_chi, m0, g_portal, x2, chi_max,
                            sigma_Z=sigma_Z_nat, w=0.5, n_gl=256, n_z_eval=301)
        limit_H.append({
            "H1_over_H2": h1_ratio / 1.5, "Delta_Y": r["Delta_Y"],
            "Delta_Z0": r["Delta_Z_noiseless"], "Lambda0": r["Lambda_noiseless"],
            "eps_sup_nat": r["noisy"]["eps_sup"],
        })

    limit_w = []
    for w_val in (0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99):
        r = model2a_metrics(H_1, H_2, H_I, m_chi, m0, g_portal, x2, chi_max,
                            sigma_Z=sigma_Z_nat, w=w_val, n_gl=256, n_z_eval=301)
        limit_w.append({
            "w": w_val, "I_i_Y_bits": r["I_i_Y_bits"],
            "I_i_Z_noisy_bits": r["noisy"]["I_i_Z_bits"],
            "eps_sup_nat": r["noisy"]["eps_sup"], "eps_avg_w": r["noisy"]["eps_avg_w"],
        })

    # Model 2B (discrete kinematic threshold + readout flip scan, incl. near-untruncated & exact untruncated inf)
    print("Running Model 2B (binary kinematic threshold)...")
    model2b_scan = []
    for cm in (14.0, 18.0, 22.0, 30.0, 150.0):
        for pf in (0.0, 0.01, 0.05):
            if cm != 18.0 and pf != 0.0:
                continue
            r = model2b_binary_threshold(H_1, H_2, H_I, m_chi, cm, p_lo=0.15, p_hi=0.85, p_flip=pf)
            r["chi_max"] = cm
            model2b_scan.append(r)
    # Also compute exact untruncated chi_max = inf for Model 2B
    r_inf = model2b_binary_threshold(H_1, H_2, H_I, m_chi, 1.0e6, p_lo=0.15, p_hi=0.85, p_flip=0.0)
    r_inf["chi_max"] = "inf"
    model2b_scan.append(r_inf)
    # Also add sigma_Z(60 e-folds) = sqrt(60)/(2*pi) to noise_scan for explicit reference
    r_60 = model2a_metrics(H_1, H_2, H_I, m_chi, m0, g_portal, x2, chi_max,
                           sigma_Z=math.sqrt(60.0) / (2.0 * math.pi), w=0.5, n_gl=256, n_z_eval=401)
    noise_scan.append({"sigma_Z_over_HI": math.sqrt(60.0) / (2.0 * math.pi), **r_60["noisy"]})
    noise_scan.sort(key=lambda row: row["sigma_Z_over_HI"])
    m2b_head = model2b_scan[1] if len(model2b_scan) > 1 else model2b_scan[0]
    m2b_head = [x for x in model2b_scan if x["chi_max"] == 18.0 and x["p_flip"] == 0.0][0]
    print(f"  2B headline (chi_max=18, p_flip=0): dY={m2b_head['Delta_Y']:.4f}, dZ={m2b_head['Delta_Z']:.4f}, "
          f"eps={m2b_head['eps_sup']:.4e}, Lam={m2b_head['Lambda']:.3f}, I(i;Z)={m2b_head['I_i_Z_bits']:.4f} bits, "
          f"H(Y|DZ1)={m2b_head['H_Y_given_DZ1_bits']:.4f} bits")

    # Convergence table for Model 2A headline (n_gl = 64, 128, 256, 512)
    print("Running Model 2A quadrature convergence (n_gl = 64, 128, 256, 512)...")
    conv_2a = []
    for ngl in (64, 128, 256, 512):
        r = model2a_metrics(H_1, H_2, H_I, m_chi, m0, g_portal, x2, chi_max,
                            sigma_Z=sigma_Z_nat, w=0.5, n_gl=ngl, n_z_eval=401)
        conv_2a.append({
            "n_gl": ngl, "Delta_Y": r["Delta_Y"], "Delta_Z0": r["Delta_Z_noiseless"],
            "eps_sup_nat": r["noisy"]["eps_sup"], "eps_avg_nat": r["noisy"]["eps_avg_w"],
            "norm_y1_err": abs(r["norm_y1"] - 1.0), "norm_y2_err": abs(r["norm_y2"] - 1.0),
            "norm_z1_err": abs(r["noisy"]["norm_z1"] - 1.0),
            "I_i_Y_bits": r["I_i_Y_bits"], "I_i_Z_noisy_bits": r["noisy"]["I_i_Z_bits"],
        })
    print(f"  2A conv |dY(256)-dY(512)| = {abs(conv_2a[2]['Delta_Y']-conv_2a[3]['Delta_Y']):.2e}, "
          f"|eps(256)-eps(512)| = {abs(conv_2a[2]['eps_sup_nat']-conv_2a[3]['eps_sup_nat']):.2e}")

    # Monte Carlo cross-check
    print("Running Monte Carlo cross-check (2e5 samples/patch)...")
    mc_check = run_mc_crosscheck_2a(headline_2a, n_mc=200000, seed=42)
    print(f"  MC Var1 rel err={mc_check['Var_Y_1_rel_err']:.2e}, Var2 rel err={mc_check['Var_Y_2_rel_err']:.2e}, "
          f"dY_mc(40bins)={mc_check['Delta_Y_mc_40bins']:.4f} vs exact={mc_check['Delta_Y_gl_continuous']:.4f}")

    # Part 3: Unscreened open-bubble Gaussian analysis
    print("Running Part 3: Unscreened STY/GMST open-bubble Gaussian analysis...")
    part3 = run_part3_open_bubble_gaussian()
    print(f"  H3 flat-limit max rel err: {max(v['rel_err'] for v in part3['H3_radial_flat_limit_check'].values()):.2e}")
    print(f"  Open SW quad conv pmax 40->80 (l=2..12): {part3['open_sw_quadrature_convergence']['max_rel_diff_pmax40_to_80_l2_12']:.2e}, "
          f"n_p 120->240: {part3['open_sw_quadrature_convergence']['max_rel_diff_np120_to_240_l2_12']:.2e}")
    z08 = part3["sky_results"]["zeta=0.8"]
    print(f"  zeta=0.8 disjoint (a2,a3): dZ={z08['disjoint_a2_a3']['Delta_Z']:.4f}, dY={z08['disjoint_a2_a3']['Delta_Y']:.4f}, eps={z08['disjoint_a2_a3']['eps_sup']:.4f}")
    print(f"  zeta=0.8 two-spot dY={z08['two_spot_sky']['Delta_Y']:.4f}, theta=60: eps_avg={z08['two_spot_sky']['angles'][1]['eps_avg_w05']:.4f}, eps_sup={z08['two_spot_sky']['angles'][1]['eps_sup']:.4f}")

    all_results = {
        "part1_dpi_theorems": part1,
        "part2_cdl_background": {"patch1": cdl1, "patch2": cdl2, "backreaction": backreaction},
        "part2a_headline": headline_2a,
        "part2a_noise_scan": noise_scan,
        "part2a_pareto": pareto_2a,
        "part2a_limit_H": limit_H,
        "part2a_limit_w": limit_w,
        "part2a_convergence": conv_2a,
        "part2a_mc_crosscheck": mc_check,
        "part2b_binary_threshold": model2b_scan,
        "part3_open_bubble_gaussian": part3,
    }
    with open(OUT_DIR / "results.json", "w") as f:
        json.dump(all_results, f, indent=2)

    # Save concise CSV summaries
    with open(OUT_DIR / "model2a_noise_scan.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(noise_scan[0].keys()))
        writer.writeheader()
        writer.writerows(noise_scan)

    with open(OUT_DIR / "model2a_pareto.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(pareto_2a[0].keys()))
        writer.writeheader()
        writer.writerows(pareto_2a)

    with open(OUT_DIR / "model2a_convergence.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(conv_2a[0].keys()))
        writer.writeheader()
        writer.writerows(conv_2a)

    with open(OUT_DIR / "model2b_threshold.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(model2b_scan[0].keys()))
        writer.writeheader()
        writer.writerows(model2b_scan)

    print(f"Saved results to {OUT_DIR / 'results.json'} and CSV tables.")


if __name__ == "__main__":
    main()
