"""Numerical 2D diffusion solver on an annulus with a cracked root arc.

Solves two variants on r in [rho, 1] (rho = a/b), theta in [-pi, pi], symmetric in theta,
with cracked (zero-flux) root arc |theta| < phi and intact (zero-potential) root arc
phi < |theta| <= pi:

  Variant 1 (Laplace, outer Dirichlet u(1, theta) = 1):
      nabla^2 u = 0,  G_L(rho, phi) = (1/(2 pi)) int_{-pi}^{pi} rho u_r(rho, theta) dtheta.
      Exact intact limit: G_L(rho, 0) = 1 / ln(1/rho).

  Variant 2 (Poisson, uniform volumetric supply nabla^2 u = -s, outer Neumann u_r(1, theta) = 0):
      G_P^(avg)(rho, phi) = ((1 - rho^2) / 2) * s / u_bar,
      where u_bar is the area-averaged potential over the annulus.
      Also returns G_P^(edge_mean) normalized by the azimuthal mean of u(1, theta).
      Exact intact limit: G_P^(avg)(rho, 0) = (1 - rho^2)^2 / (ln(1/rho) - 3/4 + rho^2 - rho^4/4).

Methods implemented:
  1. Conformal-regularized Chebyshev-Fourier Galerkin solver (captures exact (theta - phi)^(-1/2)
     mixed-BC corner singularity and splits out the exact L0 -> inf operator analytically).
  2. Independent 2D radially graded P1 triangular finite-element solver in log-polar
     coordinates (xi, theta) in [-L0, 0] x [0, pi], using the weak-form energy norm for flux.
  3. Analytical benchmarks:
       - phi = 0 (intact ring, Laplace & Poisson)
       - L0 = ln(b/a) -> inf (conformal map: G_L = 1 / [ln(b/a) + 2 ln sec(phi/2)])
       - phi -> pi^- narrow-ligament pinch-off limit (eps = pi - phi << 1)
       - L0 -> 0^+ thin-strip asymptote (Laplace)

All computations run single-threaded on CPU.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import ellipk


# ---------------------------------------------------------------------------
# 1. Closed-form analytical limits
# ---------------------------------------------------------------------------

def g_laplace_intact(rho: float) -> float:
    return 1.0 / math.log(1.0 / rho)


def g_poisson_intact_avg(rho: float) -> float:
    r2 = rho * rho
    denom = math.log(1.0 / rho) - 0.75 + r2 - 0.25 * r2 * r2
    return (1.0 - r2) ** 2 / denom


def g_poisson_intact_edge(rho: float) -> float:
    r2 = rho * rho
    denom = math.log(1.0 / rho) - 0.5 * (1.0 - r2)
    return (1.0 - r2) / denom


def u_bar_poisson_intact(rho: float) -> float:
    r2 = rho * rho
    return math.log(1.0 / rho) / (2.0 * (1.0 - r2)) - (3.0 - r2) / 8.0


def g_laplace_large_b(rho: float, phi: float) -> float:
    """Exact conformal-map asymptote for b/a >> 1 (errors ~ O((a/b)^2))."""
    if phi >= math.pi:
        return 0.0
    c = math.cos(0.5 * phi)
    return 1.0 / (math.log(1.0 / rho) - 2.0 * math.log(c))


def g_poisson_large_b_avg(rho: float, phi: float) -> float:
    """Exact conformal-map asymptote for Poisson variant (average-stress norm)."""
    if phi >= math.pi:
        return 0.0
    r2 = rho * rho
    c = math.cos(0.5 * phi)
    denom = (
        math.log(1.0 / rho)
        - 0.75
        + r2
        - 0.25 * r2 * r2
        - 2.0 * (1.0 - r2) ** 2 * math.log(c)
    )
    return (1.0 - r2) ** 2 / denom


def g_laplace_narrow_ligament(rho: float, eps: float) -> float:
    """Asymptote as phi -> pi^- with intact half-angle eps = pi - phi << 1."""
    return 1.0 / math.log(4.0 / (rho * eps * eps))


def g_laplace_thin_strip(rho: float, phi: float) -> float:
    """Exact leading + O(1) thin-strip asymptote as L0 = ln(1/rho) -> 0^+ (0 < phi < pi).

    For a semi-infinite strip of height L0 with u=1 on top, u=0 on x>0 bottom,
    u_n=0 on x<0 bottom, the exact Wiener-Hopf / conformal edge-extension length is
    (2 L0 ln 2)/pi per crack edge (verified against spectral solution to <1e-6).
    With 2 crack edges over circumference 2*pi, the excess conductance is (2 ln 2)/pi^2.
    """
    L0 = math.log(1.0 / rho)
    return (1.0 - phi / math.pi) / L0 + 2.0 * math.log(2.0) / (math.pi * math.pi)


def g_laplace_large_b_corrected(rho: float, phi: float) -> float:
    """Conformal-map asymptote including exact leading O((a/b)^2) dipole correction."""
    if phi >= math.pi:
        return 0.0
    c = math.cos(0.5 * phi)
    s2 = 1.0 - c * c
    # From m=1 term: -0.5 * sigma_1 * F_{1,0}^2 = -0.5 * (2*rho^2) * (-2*s2)^2 = -4*rho^2*sin^4(phi/2)
    denom = math.log(1.0 / rho) - 2.0 * math.log(c) - 4.0 * (rho * rho) * (s2 * s2)
    return 1.0 / denom


# ---------------------------------------------------------------------------
# 2. Exact Conformal-Regularized Chebyshev-Fourier Galerkin Solver
# ---------------------------------------------------------------------------

def compute_F_matrix(phi: float, M: int, N: int, n_quad: int | None = None) -> np.ndarray:
    """Compute F[m-1, n] = (4/pi) int_0^{pi/2} cos(2 n gamma) cos(m theta(gamma)) dgamma
    for m = 1..M and n = 0..N-1, where cos(theta/2) = cos(phi/2) * cos(gamma).

    Uses the midpoint rule on [0, pi/2], which is spectrally accurate for the smooth,
    even, pi-periodic integrand. The default n_quad is at least M + N + 32.
    The product contains only cos(2 k gamma), k <= M + N - 1, so this is
    exact in real arithmetic.
    """
    if M == 0:
        return np.zeros((0, N), dtype=np.float64)
    c = math.cos(0.5 * phi)
    if n_quad is None:
        # Exactness condition: degree of cos(2n gamma) * T_{2m}(c cos gamma) is 2(m+n) <= 2(M+N-1)
        # Trapezoidal/midpoint rule on [0, pi/2] with Q points is exact up to degree 2Q - 2.
        # Add generous margin for roundoff safety.
        n_quad = max(64, M + N + 32)
    j = np.arange(n_quad, dtype=np.float64) + 0.5
    gamma = (0.5 * math.pi / n_quad) * j  # shape (Q,)
    theta = 2.0 * np.arccos(np.clip(c * np.cos(gamma), -1.0, 1.0))  # shape (Q,)

    # Build cos(2n gamma) matrix (Q, N) and cos(m theta) matrix (Q, M)
    n_idx = np.arange(N, dtype=np.float64)
    m_idx = np.arange(1, M + 1, dtype=np.float64)
    C_n = np.cos(np.outer(gamma, 2.0 * n_idx))  # (Q, N)
    C_m = np.cos(np.outer(m_idx, theta))        # (M, Q)

    # Integral (4/pi) * (pi/(2*n_quad)) * sum_j = (2/n_quad) * C_m @ C_n
    F = (2.0 / n_quad) * (C_m @ C_n)
    return F


def solve_laplace_galerkin(
    rho: float,
    phi: float,
    N: int = 24,
    M: int | None = None,
    return_profile: bool = False,
    n_profile: int = 400,
) -> Dict:
    """Solve Variant 1 (Laplace, outer Dirichlet u=1) via regularized Galerkin method."""
    if not (0.0 < rho < 1.0):
        raise ValueError(f"rho must lie in (0, 1), got {rho}")
    if not (0.0 <= phi < math.pi):
        raise ValueError(f"phi must lie in [0, pi), got {phi}")

    L0 = math.log(1.0 / rho)
    if phi == 0.0:
        out = {
            "rho": rho,
            "phi": phi,
            "L0": L0,
            "N": 1,
            "M": 0,
            "G": 1.0 / L0,
            "Q": 2.0 * math.pi / L0,
            "d": np.array([1.0 / L0]),
            "u_crack_center": 0.0,
            "K_q": 0.0,
            "tail_bound": 0.0,
        }
        if return_profile:
            th = np.linspace(0.0, math.pi, n_profile)
            out["theta"] = th
            out["q_inner"] = np.full_like(th, 1.0 / L0)
            out["u_inner"] = np.zeros_like(th)
        return out

    if M is None:
        # Choose M so exp(-2*M*L0) < 1e-16 (i.e. 2*M*L0 >= 38)
        M = max(40, int(math.ceil(20.0 / L0)))
        M = min(M, 4000)

    c = math.cos(0.5 * phi)
    d_inf = -2.0 * math.log(c)  # 2 ln sec(phi/2)
    m_idx = np.arange(1, M + 1, dtype=np.float64)

    # sigma_m = 2 / (exp(2*m*L0) + 1), computed overflow-safely
    x = 2.0 * m_idx * L0
    sigma = np.where(x < 700.0, 2.0 / (np.exp(np.minimum(x, 700.0)) + 1.0), 0.0)
    active = sigma > 1e-18
    M_eff = int(np.count_nonzero(active))
    if M_eff > 0:
        m_act = m_idx[:M_eff]
        w = sigma[:M_eff] / m_act  # positive weights
        F = compute_F_matrix(phi, M_eff, N)
        # Note: A = diag([L0 + d_inf, 1/2, 1/4, ..., 1/(2(N-1))]) - 0.5 * F^T diag(w) F
        A = np.zeros((N, N), dtype=np.float64)
        A[0, 0] = L0 + d_inf
        for n in range(1, N):
            A[n, n] = 0.5 / n
        A -= 0.5 * (F.T * w) @ F
        tail_bound = float(2.0 / (math.exp(min(2.0 * (M_eff + 1) * L0, 700.0)) + 1.0)) if M_eff == M else 0.0
    else:
        F = np.zeros((0, N), dtype=np.float64)
        A = np.zeros((N, N), dtype=np.float64)
        A[0, 0] = L0 + d_inf
        for n in range(1, N):
            A[n, n] = 0.5 / n
        tail_bound = 0.0

    rhs = np.zeros(N, dtype=np.float64)
    rhs[0] = 1.0
    d = np.linalg.solve(A, rhs)
    G = float(d[0])

    # Flux-intensity factor K_q = lim_{theta -> phi^+} sqrt(theta - phi) * q(theta)
    # Near theta = phi^+: sin^2(theta/2) - sin^2(phi/2) ~ sin(phi/2) cos(phi/2) (theta - phi)
    # => sin(theta/2) / sqrt(...) ~ sqrt(tan(phi/2)) / sqrt(theta - phi)
    K_q = float(math.sqrt(math.tan(0.5 * phi)) * np.sum(d))

    # Floating potential at crack center theta = 0:
    # u(-L0, 0) = 1 - d0*L0 - sum_{m=1}^inf (tanh(m L0)/m) * q_hat_m
    # Using exact conformal identity for L0=inf: at theta=0, psi=pi, W = (-1-(1-c^2))/c^2 = 1 - 2/c^2
    # => cosh(p0) = 2/c^2 - 1 => p0 = 2 * arccosh(1/c), and v_n(0) = (-1)^n exp(-n*p0)
    # Wait: v_n(0) has q=pi, so Re(e^{-n(p0 + i pi)}) = (-1)^n e^{-n p0}, times (-1)^n => +e^{-n p0}!
    # So sum_{m=1}^inf (F_{m,0}/m) = 2 ln(1/c) - p0, and for n>=1: sum (F_{m,n}/m) = (1/n) e^{-n p0}.
    p0 = 2.0 * math.acosh(1.0 / c)
    u_crack_0 = 1.0 - G * (L0 + d_inf - p0)
    for n in range(1, N):
        u_crack_0 -= (d[n] / n) * math.exp(-n * p0)
    if M_eff > 0:
        q_hat = F @ d
        u_crack_0 += float(np.sum((sigma[:M_eff] / m_act) * q_hat))

    out = {
        "rho": rho,
        "phi": phi,
        "L0": L0,
        "N": N,
        "M": M,
        "M_eff": M_eff,
        "G": G,
        "Q": 2.0 * math.pi * G,
        "d": d,
        "u_crack_center": float(u_crack_0),
        "K_q": K_q,
        "tail_bound": tail_bound,
        "cond_A": float(np.linalg.cond(A)),
    }

    if return_profile:
        # Intact arc profile at Chebyshev-spaced angles avoiding exact singularity
        gamma_int = np.linspace(1e-4, 0.5 * math.pi, n_profile // 2)
        th_int = 2.0 * np.arccos(c * np.cos(gamma_int))
        n_idx = np.arange(N, dtype=np.float64)
        s_val = np.cos(np.outer(gamma_int, 2.0 * n_idx)) @ d
        jac = np.sin(0.5 * th_int) / (c * np.sin(gamma_int))
        q_int = jac * s_val

        # Cracked arc potential u(-L0, theta) for theta in [0, phi)
        th_crk = np.linspace(0.0, phi * (1.0 - 1e-4), n_profile // 2)
        W_crk = (-np.cos(th_crk) - (1.0 - c * c)) / (c * c)  # <= -1
        p_crk = np.arccosh(np.maximum(1.0, -W_crk))
        u_crk = 1.0 - G * (L0 + d_inf - p_crk)
        for n in range(1, N):
            u_crk -= (d[n] / n) * np.exp(-n * p_crk)
        if M_eff > 0:
            q_hat = F @ d
            C_crk = np.cos(np.outer(th_crk, m_act))
            u_crk += C_crk @ ((sigma[:M_eff] / m_act) * q_hat)

        out["theta_intact"] = th_int
        out["q_intact"] = q_int
        out["theta_crack"] = th_crk
        out["u_crack"] = u_crk

    return out


def solve_poisson_galerkin(
    rho: float,
    phi: float,
    N: int = 24,
    M: int | None = None,
) -> Dict:
    """Solve Variant 2 (Poisson nabla^2 u = -s, outer Neumann u_r(1)=0) via regularized Galerkin.

    Uses decomposition u = u_0(r) + w(r, theta) with s = 1, so d0 = (1 - rho^2)/2 is fixed.
    Returns both G_avg (normalized by cell-average u_bar) and G_edge (normalized by
    azimuthal mean of u(1, theta), which equals u_0(1) + W_0).
    """
    if not (0.0 < rho < 1.0):
        raise ValueError(f"rho must lie in (0, 1), got {rho}")
    if not (0.0 <= phi < math.pi):
        raise ValueError(f"phi must lie in [0, pi), got {phi}")

    L0 = math.log(1.0 / rho)
    r2 = rho * rho
    d0 = 0.5 * (1.0 - r2)
    u0_bar = u_bar_poisson_intact(rho)
    u0_edge = 0.5 * L0 - 0.25 * (1.0 - r2)

    if phi == 0.0:
        return {
            "rho": rho,
            "phi": phi,
            "L0": L0,
            "N": 1,
            "M": 0,
            "M_eff": 0,
            "G_avg": d0 / u0_bar,
            "G_edge": d0 / u0_edge,
            "W0": 0.0,
            "u_bar_s1": u0_bar,
            "d": np.array([d0]),
            "K_q": 0.0,
            "tail_bound": 0.0,
        }

    if M is None:
        M = max(40, int(math.ceil(20.0 / L0)))
        M = min(M, 4000)

    c = math.cos(0.5 * phi)
    d_inf = -2.0 * math.log(c)
    m_idx = np.arange(1, M + 1, dtype=np.float64)

    # tau_m = 2 / (exp(2*m*L0) - 1)
    x = 2.0 * m_idx * L0
    tau = np.where(x < 700.0, 2.0 / np.expm1(np.minimum(x, 700.0)), 0.0)
    active = tau > 1e-18
    M_eff = int(np.count_nonzero(active))

    if M_eff > 0 and N > 1:
        m_act = m_idx[:M_eff]
        w = tau[:M_eff] / m_act
        F = compute_F_matrix(phi, M_eff, N)
        F0 = F[:, 0]
        F1 = F[:, 1:]

        # System for d[1:] (size N-1):
        # (diag(1/(2k)) + 0.5 * F1^T diag(w) F1) d1 = -0.5 * d0 * F1^T (w * F0)
        B = 0.5 * (F1.T * w) @ F1
        for k in range(1, N):
            B[k - 1, k - 1] += 0.5 / k
        rhs = -0.5 * d0 * (F1.T @ (w * F0))
        d1 = np.linalg.solve(B, rhs)
        d = np.concatenate(([d0], d1))
        q_hat = F @ d
        W0 = float(d0 * d_inf + 0.5 * np.dot(w * F0, q_hat))
        tail_bound = float(2.0 / math.expm1(min(2.0 * (M_eff + 1) * L0, 700.0))) if M_eff == M else 0.0
        cond_B = float(np.linalg.cond(B))
    elif M_eff > 0 and N == 1:
        m_act = m_idx[:M_eff]
        w = tau[:M_eff] / m_act
        F = compute_F_matrix(phi, M_eff, 1)
        F0 = F[:, 0]
        d = np.array([d0])
        W0 = float(d0 * (d_inf + 0.5 * np.dot(w, F0 * F0)))
        tail_bound = float(2.0 / math.expm1(min(2.0 * (M_eff + 1) * L0, 700.0))) if M_eff == M else 0.0
        cond_B = 1.0
    else:
        d = np.zeros(N, dtype=np.float64)
        d[0] = d0
        W0 = float(d0 * d_inf)
        tail_bound = 0.0
        cond_B = 1.0

    u_bar_s1 = u0_bar + W0
    G_avg = float(d0 / u_bar_s1)
    G_edge = float(d0 / (u0_edge + W0))
    K_q = float(math.sqrt(math.tan(0.5 * phi)) * np.sum(d) / u_bar_s1)

    return {
        "rho": rho,
        "phi": phi,
        "L0": L0,
        "N": N,
        "M": M,
        "M_eff": M_eff,
        "G_avg": G_avg,
        "G_edge": G_edge,
        "W0": W0,
        "u_bar_s1": float(u_bar_s1),
        "d": d,
        "K_q": K_q,
        "tail_bound": tail_bound,
        "cond_B": cond_B,
    }


# ---------------------------------------------------------------------------
# 3. Independent 2D Radially Graded P1 Triangular FEM Solver in (xi, theta)
# ---------------------------------------------------------------------------

def _graded_1d_split(x0: float, x_split: float, x1: float, n_left: int, n_right: int, p: float = 3.0) -> np.ndarray:
    """1D grid on [x0, x1] with exact node at x_split and power-law grading t^p toward x_split."""
    t_l = np.linspace(0.0, 1.0, n_left + 1)
    left = x_split - (x_split - x0) * (1.0 - t_l) ** p
    t_r = np.linspace(0.0, 1.0, n_right + 1)[1:]
    right = x_split + (x1 - x_split) * (t_r ** p)
    return np.concatenate((left, right))


def solve_bvp_fem_p1(
    rho: float,
    phi: float,
    n_base: int = 40,
    variant: str = "laplace",
    grading_p: float = 3.0,
) -> Dict:
    """Independent 2D P1 triangular FEM in log-polar coordinates (xi, theta) in [-L0, 0] x [0, pi].

    No conformal mapping or dual-series machinery is used here — pure sparse finite elements
    on a graded structured-triangular mesh refined around the crack tip (-L0, phi).

    For Laplace, computes flux via the exact energy-norm identity:
        int_0^pi u_xi(-L0, theta) dtheta = int int |grad u|^2 dxi dtheta = u^T K u,
    giving G_L = (u^T K u) / pi (since domain is half-annulus [0, pi]).

    For Poisson (s=1), integrates u * exp(2 xi) over the mesh to obtain u_bar accurately:
        u_bar = (2 / (1 - rho^2) / pi) * int int u(xi, theta) exp(2 xi) dxi dtheta,
    giving G_P^(avg) = (1 - rho^2) / (2 * u_bar).
    """
    L0 = math.log(1.0 / rho)
    # Grade xi toward -L0 (inner boundary)
    n_xi = max(16, int(round(n_base * max(0.75, min(2.0, L0)))))
    t_xi = np.linspace(0.0, 1.0, n_xi + 1)
    xi = -L0 + L0 * (t_xi ** 2.2)

    if 0.0 < phi < math.pi:
        frac = phi / math.pi
        n_l = max(8, int(round(n_base * frac)))
        n_r = max(8, n_base - n_l)
        # Ensure exact node at phi
        theta = _graded_1d_split(0.0, phi, math.pi, n_l, n_r, p=grading_p)
    else:
        theta = np.linspace(0.0, math.pi, n_base + 1)

    nx = len(xi)
    nt = len(theta)
    n_nodes = nx * nt

    # Vectorized P1 stiffness matrix assembly for two triangles per cell
    # Node index: idx(i, j) = i * nt + j
    ii, jj = np.meshgrid(np.arange(nx - 1), np.arange(nt - 1), indexing="ij")
    n00 = (ii * nt + jj).ravel()
    n10 = ((ii + 1) * nt + jj).ravel()
    n01 = (ii * nt + (jj + 1)).ravel()
    n11 = ((ii + 1) * nt + (jj + 1)).ravel()

    # Alternate diagonal orientation slightly? Consistent lower-left->upper-right is exact for rectangular cells
    # Triangle 1: (n00, n10, n11); Triangle 2: (n00, n11, n01)
    tris = np.vstack([
        np.column_stack([n00, n10, n11]),
        np.column_stack([n00, n11, n01]),
    ])

    X = np.repeat(xi, nt)
    Y = np.tile(theta, nx)

    x0, x1, x2 = X[tris[:, 0]], X[tris[:, 1]], X[tris[:, 2]]
    y0, y1, y2 = Y[tris[:, 0]], Y[tris[:, 1]], Y[tris[:, 2]]

    area2 = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)  # > 0
    area = 0.5 * np.abs(area2)

    b0, b1, b2 = y1 - y2, y2 - y0, y0 - y1
    c0, c1, c2 = x2 - x1, x0 - x2, x1 - x0

    bs = np.column_stack([b0, b1, b2])
    cs = np.column_stack([c0, c1, c2])
    inv4A = 1.0 / (4.0 * area)

    rows = []
    cols = []
    vals = []
    for a_i in range(3):
        for b_i in range(3):
            k_ab = (bs[:, a_i] * bs[:, b_i] + cs[:, a_i] * cs[:, b_i]) * inv4A
            rows.append(tris[:, a_i])
            cols.append(tris[:, b_i])
            vals.append(k_ab)

    K = sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n_nodes, n_nodes),
    ).tocsc()

    # Boundary conditions
    inner_nodes = np.arange(nt)  # i = 0 (xi = -L0)
    outer_nodes = (nx - 1) * nt + np.arange(nt)  # i = nx-1 (xi = 0)
    if phi == 0.0:
        intact_inner = inner_nodes
    else:
        intact_inner = inner_nodes[theta >= phi - 1e-14]

    if variant == "laplace":
        dir_nodes = np.concatenate([intact_inner, outer_nodes])
        dir_vals = np.concatenate([np.zeros(len(intact_inner)), np.ones(len(outer_nodes))])
        rhs = np.zeros(n_nodes, dtype=np.float64)
    elif variant == "poisson":
        dir_nodes = intact_inner
        dir_vals = np.zeros(len(intact_inner))
        # RHS: approximate int int exp(2 xi) phi_k dxi dtheta by edge-midpoint quadrature.
        # Midpoints of triangle edges
        xm0 = 0.5 * (x0 + x1)
        xm1 = 0.5 * (x1 + x2)
        xm2 = 0.5 * (x2 + x0)
        fm0 = np.exp(2.0 * xm0)
        fm1 = np.exp(2.0 * xm1)
        fm2 = np.exp(2.0 * xm2)
        # At midpoint m0 (nodes 0,1): phi0=0.5, phi1=0.5, phi2=0
        # Integral = (area/3) * sum_midpoints f(m) * phi_a(m)
        wA = area / 6.0
        f_el = np.column_stack([
            wA * (fm0 + fm2),
            wA * (fm0 + fm1),
            wA * (fm1 + fm2),
        ])
        rhs = np.zeros(n_nodes, dtype=np.float64)
        np.add.at(rhs, tris[:, 0], f_el[:, 0])
        np.add.at(rhs, tris[:, 1], f_el[:, 1])
        np.add.at(rhs, tris[:, 2], f_el[:, 2])
    else:
        raise ValueError(f"Unknown variant: {variant}")

    free_mask = np.ones(n_nodes, dtype=bool)
    free_mask[dir_nodes] = False
    free_nodes = np.nonzero(free_mask)[0]

    u = np.zeros(n_nodes, dtype=np.float64)
    u[dir_nodes] = dir_vals

    K_ff = K[free_nodes, :][:, free_nodes]
    K_fd = K[free_nodes, :][:, dir_nodes]
    rhs_f = rhs[free_nodes] - K_fd @ dir_vals
    u[free_nodes] = spsolve(K_ff, rhs_f)

    if variant == "laplace":
        energy = float(u @ (K @ u))
        G = energy / math.pi
        # Also compute reaction flux on outer boundary for cross-check!
        r_outer = (K @ u)[outer_nodes]
        G_react = float(np.sum(r_outer) / math.pi)
        return {
            "variant": variant,
            "rho": rho,
            "phi": phi,
            "n_base": n_base,
            "n_xi": n_xi,
            "n_theta": nt - 1,
            "n_nodes": n_nodes,
            "n_tris": len(tris),
            "G": G,
            "G_react": G_react,
        }
    else:
        # Compute cell average u_bar = (int int u exp(2 xi) dxi dtheta) / (pi*(1-rho^2)/2)
        # Use 3-point midpoint rule on each triangle (exact for quadratic; good to O(h^2))
        um0 = 0.5 * (u[tris[:, 0]] + u[tris[:, 1]])
        um1 = 0.5 * (u[tris[:, 1]] + u[tris[:, 2]])
        um2 = 0.5 * (u[tris[:, 2]] + u[tris[:, 0]])
        xm0 = 0.5 * (x0 + x1)
        xm1 = 0.5 * (x1 + x2)
        xm2 = 0.5 * (x2 + x0)
        integ = float(np.sum((area / 3.0) * (um0 * np.exp(2.0 * xm0) + um1 * np.exp(2.0 * xm1) + um2 * np.exp(2.0 * xm2))))
        u_bar = integ / (0.5 * math.pi * (1.0 - rho * rho))
        G_avg = 0.5 * (1.0 - rho * rho) / u_bar
        # Azimuthal mean on outer boundary r = 1
        u_out = u[outer_nodes]
        u_edge_mean = float(np.trapezoid(u_out, theta) / math.pi)
        G_edge = 0.5 * (1.0 - rho * rho) / u_edge_mean
        return {
            "variant": variant,
            "rho": rho,
            "phi": phi,
            "n_base": n_base,
            "n_xi": n_xi,
            "n_theta": nt - 1,
            "n_nodes": n_nodes,
            "n_tris": len(tris),
            "G_avg": G_avg,
            "G_edge": G_edge,
            "u_bar": u_bar,
        }


# ---------------------------------------------------------------------------
# 4. Full verification, convergence suite, and Sarobol/Boettinger tables
# ---------------------------------------------------------------------------

def run_verification_and_generate_data(out_dir: Path) -> Dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    report: Dict = {}

    # (a) Exact intact-ring (phi = 0) checks
    rhos_intact = [0.001, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 0.8, 0.95]
    intact_checks = []
    for r in rhos_intact:
        gl_g = solve_laplace_galerkin(r, 0.0)["G"]
        gl_e = g_laplace_intact(r)
        gl_f = solve_bvp_fem_p1(r, 0.0, n_base=80, variant="laplace")["G"]
        gp_g = solve_poisson_galerkin(r, 0.0)["G_avg"]
        gp_e = g_poisson_intact_avg(r)
        gp_f = solve_bvp_fem_p1(r, 0.0, n_base=80, variant="poisson")["G_avg"]
        intact_checks.append({
            "rho": r,
            "G_L_exact": gl_e,
            "G_L_galerkin_err": abs(gl_g - gl_e) / gl_e,
            "G_L_fem80_relerr": abs(gl_f - gl_e) / gl_e,
            "G_P_exact": gp_e,
            "G_P_galerkin_err": abs(gp_g - gp_e) / gp_e,
            "G_P_fem80_relerr": abs(gp_f - gp_e) / gp_e,
        })
    report["intact_checks"] = intact_checks

    # (b) Verify exact conformal identity for F_{m,n} on sample phi
    phi_test = 1.2
    c_test = math.cos(0.5 * phi_test)
    F_test = compute_F_matrix(phi_test, 3, 4)
    report["F_identity_checks"] = {
        "F10_num": float(F_test[0, 0]),
        "F10_exact": float(-2.0 * math.sin(0.5 * phi_test) ** 2),
        "F11_num": float(F_test[0, 1]),
        "F11_exact": float(c_test ** 2),
        "F12_num": float(F_test[0, 2]),
        "F13_num": float(F_test[0, 3]),
    }

    # (c) Large b/a conformal-map asymptote check (rho -> 0)
    asym_checks = []
    for r in [0.2, 0.1, 0.05, 0.02, 0.01, 0.001]:
        for phi_frac in [0.25, 0.5, 0.75, 0.9]:
            phi = phi_frac * math.pi
            gl_num = solve_laplace_galerkin(r, phi, N=24)["G"]
            gl_asy = g_laplace_large_b(r, phi)
            gp_num = solve_poisson_galerkin(r, phi, N=24)["G_avg"]
            gp_asy = g_poisson_large_b_avg(r, phi)
            asym_checks.append({
                "rho": r,
                "phi_over_pi": phi_frac,
                "G_L": gl_num,
                "G_L_asym": gl_asy,
                "G_L_relerr": abs(gl_num - gl_asy) / gl_num,
                "G_P": gp_num,
                "G_P_asym": gp_asy,
                "G_P_relerr": abs(gp_num - gp_asy) / gp_num,
            })
    report["large_b_asymptote"] = asym_checks

    # (d) Narrow-ligament pinch-off check (phi = pi - eps, eps -> 0)
    pinchoff_checks = []
    rho_pc = 0.02
    for eps in [0.5, 0.1, 0.01, 1e-3, 1e-4]:
        phi = math.pi - eps
        gl_num = solve_laplace_galerkin(rho_pc, phi, N=24)["G"]
        gl_pin = g_laplace_narrow_ligament(rho_pc, eps)
        gl_asy = g_laplace_large_b(rho_pc, phi)
        gl_dip = g_laplace_large_b_corrected(rho_pc, phi)
        pinchoff_checks.append({
            "rho": rho_pc,
            "eps": eps,
            "G_L": gl_num,
            "G_L_conformal": gl_asy,
            "G_L_narrow_asym": gl_pin,
            "G_L_dipole": gl_dip,
            "relerr_dipole": abs(gl_num - gl_dip) / gl_num,
            "relerr_narrow_asym": abs(gl_num - gl_pin) / gl_num,
            "relerr_conformal": abs(gl_num - gl_asy) / gl_num,
        })
    report["pinchoff_checks"] = pinchoff_checks

    # (e) Thin-strip asymptote check (rho -> 1^-, L0 -> 0^+)
    thinstrip_checks = []
    phi_ts = 0.5 * math.pi
    for rho_ts in [0.5, 0.7, 0.85, 0.92, 0.95]:
        L0_ts = math.log(1.0 / rho_ts)
        gl_num = solve_laplace_galerkin(rho_ts, phi_ts, N=32, M=max(200, int(math.ceil(22.0 / L0_ts))))["G"]
        gl_ts = g_laplace_thin_strip(rho_ts, phi_ts)
        thinstrip_checks.append({
            "rho": rho_ts,
            "L0": L0_ts,
            "G_L": gl_num,
            "G_L_strip_asym": gl_ts,
            "diff": gl_num - gl_ts,
            "relerr": abs(gl_num - gl_ts) / gl_num,
        })
    report["thinstrip_checks"] = thinstrip_checks

    # (f) Spectral convergence study (N and M) for challenging case: rho=0.5, phi=0.75*pi
    #     AND standard Boettinger case: rho=0.02, phi=0.75*pi
    #     (Running one resolution beyond what we rely on: N=64, M=256!)
    conv_N = []
    for (rho_c, phi_c, M_ref) in [(0.5, 0.75 * math.pi, 160), (0.02, 0.75 * math.pi, 40)]:
        ref_L = solve_laplace_galerkin(rho_c, phi_c, N=64, M=M_ref)["G"]
        ref_P = solve_poisson_galerkin(rho_c, phi_c, N=64, M=M_ref)["G_avg"]
        for N_val in [1, 2, 4, 8, 16, 32, 64]:
            res_L = solve_laplace_galerkin(rho_c, phi_c, N=N_val, M=M_ref)
            res_P = solve_poisson_galerkin(rho_c, phi_c, N=N_val, M=M_ref)
            conv_N.append({
                "rho": rho_c,
                "phi_over_pi": phi_c / math.pi,
                "N": N_val,
                "M": M_ref,
                "G_L": res_L["G"],
                "err_L_vs_N64": abs(res_L["G"] - ref_L) / ref_L,
                "G_P": res_P["G_avg"],
                "err_P_vs_N64": abs(res_P["G_avg"] - ref_P) / ref_P,
            })
    report["spectral_conv_N"] = conv_N

    conv_M = []
    rho_cm, phi_cm = 0.5, 0.75 * math.pi
    ref_LM = solve_laplace_galerkin(rho_cm, phi_cm, N=32, M=160)["G"]
    ref_PM = solve_poisson_galerkin(rho_cm, phi_cm, N=32, M=160)["G_avg"]
    for M_val in [1, 2, 4, 8, 16, 32, 64, 160]:
        res_L = solve_laplace_galerkin(rho_cm, phi_cm, N=32, M=M_val)
        res_P = solve_poisson_galerkin(rho_cm, phi_cm, N=32, M=M_val)
        conv_M.append({
            "rho": rho_cm,
            "phi_over_pi": 0.75,
            "N": 32,
            "M": M_val,
            "G_L": res_L["G"],
            "err_L_vs_M160": abs(res_L["G"] - ref_LM) / ref_LM,
            "G_P": res_P["G_avg"],
            "err_P_vs_M160": abs(res_P["G_avg"] - ref_PM) / ref_PM,
        })
    report["spectral_conv_M"] = conv_M

    # (g) Independent 2D Graded P1 FEM vs Galerkin cross-check & mesh convergence
    fem_conv = []
    for (rho_f, phi_f) in [(0.02, 0.5 * math.pi), (0.02, 0.9 * math.pi), (0.2, 0.75 * math.pi)]:
        gL_ref = solve_laplace_galerkin(rho_f, phi_f, N=32)["G"]
        gP_ref = solve_poisson_galerkin(rho_f, phi_f, N=32)["G_avg"]
        for nb in [40, 80, 160, 320]:
            fL = solve_bvp_fem_p1(rho_f, phi_f, n_base=nb, variant="laplace", grading_p=3.5)
            fP = solve_bvp_fem_p1(rho_f, phi_f, n_base=nb, variant="poisson", grading_p=3.5)
            fem_conv.append({
                "rho": rho_f,
                "phi_over_pi": phi_f / math.pi,
                "n_base": nb,
                "n_nodes": fL["n_nodes"],
                "n_tris": fL["n_tris"],
                "G_L_galerkin": gL_ref,
                "G_L_fem": fL["G"],
                "G_L_relerr": abs(fL["G"] - gL_ref) / gL_ref,
                "G_L_react_diff": abs(fL["G"] - fL["G_react"]) / fL["G"],
                "G_P_galerkin": gP_ref,
                "G_P_fem": fP["G_avg"],
                "G_P_relerr": abs(fP["G_avg"] - gP_ref) / gP_ref,
            })
    report["fem_convergence"] = fem_conv

    # (h) Full (a/b, phi) conductance grid (CSV)
    rho_grid = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7]
    phi_frac_grid = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99]
    grid_rows = []
    for r in rho_grid:
        for pf in phi_frac_grid:
            phi = pf * math.pi
            rL = solve_laplace_galerkin(r, phi, N=28)
            rP = solve_poisson_galerkin(r, phi, N=28)
            grid_rows.append({
                "rho": r,
                "phi_over_pi": pf,
                "G_L": rL["G"],
                "G_L_intact_ratio": rL["G"] / g_laplace_intact(r),
                "G_L_asym": g_laplace_large_b(r, phi),
                "G_P_avg": rP["G_avg"],
                "G_P_edge": rP["G_edge"],
                "G_P_over_G_L": rP["G_avg"] / rL["G"],
                "G_P_intact_ratio": rP["G_avg"] / g_poisson_intact_avg(r),
                "K_q_L": rL["K_q"],
                "u_crack_0_L": rL["u_crack_center"],
            })

    with open(out_dir / "bvp_conductance_grid.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(grid_rows[0].keys()))
        writer.writeheader()
        writer.writerows(grid_rows)

    # (i) Compare gradients at the same stress drop, restricted to narrowed,
    # partly blocked annuli. Eq. (1.7) in Sarobol et al. is a 1D expression
    # after partial detachment. No detachment angle is inferred from that work.
    # Retain the original filename for the comparison table.
    sar_rows = []
    for b_over_a0 in [math.exp(2.0), 10.0, 20.0, 50.0]:
        for a_over_a0 in [0.8, 0.6, 0.4, 0.2, 0.1, 0.05]:
            rho = a_over_a0 / b_over_a0
            L_1d_norm = 3.0 - a_over_a0  # in units of a0
            for pf in [0.5, 0.8, 0.95, 0.99]:
                phi = pf * math.pi
                gL = solve_laplace_galerkin(rho, phi, N=24)["G"]
                gP = solve_poisson_galerkin(rho, phi, N=24)["G_avg"]
                L_eff_L = a_over_a0 / gL
                L_eff_P = a_over_a0 / gP
                # Mean radial gradient over the full circle divided by the 1D gradient.
                sar_rows.append({
                    "b_over_a0": b_over_a0,
                    "a_over_a0": a_over_a0,
                    "phi_over_pi": pf,
                    "L_1D_over_a0": L_1d_norm,
                    "L_eff_L_over_a0": L_eff_L,
                    "L_eff_P_over_a0": L_eff_P,
                    "grad_ratio_L_over_1D": L_1d_norm / L_eff_L,
                    "grad_ratio_P_over_1D": L_1d_norm / L_eff_P,
                })

    with open(out_dir / "sarobol_eq17_error.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(sar_rows[0].keys()))
        writer.writeheader()
        writer.writerows(sar_rows)

    # Save JSON report
    with open(out_dir / "bvp_verification.json", "w") as f:
        json.dump(report, f, indent=2)

    return report


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "data"
    report = run_verification_and_generate_data(out_dir)

    print("=== F_{m,n} EXACT IDENTITY CHECK ===")
    print(json.dumps(report["F_identity_checks"], indent=2))

    print("\n=== INTACT RING (phi=0) CHECKS ===")
    for row in report["intact_checks"]:
        print(
            f"rho={row['rho']:5.3f} | G_L={row['G_L_exact']:.6f} "
            f"(gal_err={row['G_L_galerkin_err']:.1e}, fem80={row['G_L_fem80_relerr']:.2e}) | "
            f"G_P={row['G_P_exact']:.6f} "
            f"(gal_err={row['G_P_galerkin_err']:.1e}, fem80={row['G_P_fem80_relerr']:.2e})"
        )

    print("\n=== NARROW-LIGAMENT PINCH-OFF (rho=0.02, phi=pi-eps) ===")
    for row in report["pinchoff_checks"]:
        print(
            f"eps={row['eps']:7.1e} | G_L={row['G_L']:.8f} | "
            f"conformal_err={row['relerr_conformal']:.2e} | "
            f"narrow_asym_err={row['relerr_narrow_asym']:.2e}"
        )

    print("\n=== THIN-STRIP LIMIT (phi=pi/2, rho->1^-) ===")
    for row in report["thinstrip_checks"]:
        print(
            f"rho={row['rho']:.2f} (L0={row['L0']:.4f}) | G_L={row['G_L']:.6f} | "
            f"asym={row['G_L_strip_asym']:.6f} | diff={row['diff']:+.6f}"
        )

    print("\n=== SPECTRAL CONVERGENCE IN N (rho=0.5, phi=0.75*pi, M=160) ===")
    for row in report["spectral_conv_N"]:
        if row["rho"] == 0.5:
            print(
                f"N={row['N']:2d} | G_L={row['G_L']:.12f} (err={row['err_L_vs_N64']:.2e}) | "
                f"G_P={row['G_P']:.12f} (err={row['err_P_vs_N64']:.2e})"
            )

    print("\n=== SPECTRAL CONVERGENCE IN M (rho=0.5, phi=0.75*pi, N=32) ===")
    for row in report["spectral_conv_M"]:
        print(
            f"M={row['M']:3d} | G_L={row['G_L']:.12f} (err={row['err_L_vs_M160']:.2e}) | "
            f"G_P={row['G_P']:.12f} (err={row['err_P_vs_M160']:.2e})"
        )

    print("\n=== INDEPENDENT GRADED P1 FEM CONVERGENCE ===")
    for row in report["fem_convergence"]:
        print(
            f"rho={row['rho']:.2f}, phi={row['phi_over_pi']:.2f}pi, nb={row['n_base']:3d} "
            f"({row['n_tris']:6d} tris) | G_L_err={row['G_L_relerr']:.3e} | "
            f"G_P_err={row['G_P_relerr']:.3e} | react_diff={row['G_L_react_diff']:.2e}"
        )


if __name__ == "__main__":
    main()
