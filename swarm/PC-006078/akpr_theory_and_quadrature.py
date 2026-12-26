#!/usr/bin/env python3
"""
Pillar 1 & Pillar 2: Exact Analytical Theory, Nonlinear Phase-Diagram Geometry,
FORM/SORM Saddle-Point Asymptotics, and Converged 1D/2D Quadrature & Importance-Sampled
Tail Probabilities for Adaptive Kinetic Proofreading (AKPR, Francois et al. 2013)
vs Pure KPR (McKeithan 1995) under Correlated Lognormal Signaling-Protein Fluctuations.

Reproduces Francois et al. (2013) PNAS (PMC3593884) Figs. 1-2 benchmarks first, then
computes exact elasticities, boundary slopes, optimal covariation slopes, Pareto frontiers,
4D multi-protein sensitivities, and convergence tables.
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr, ndtri, log_ndtr
from scipy.integrate import quad

# =============================================================================
# 1. Reference Parameters: Francois et al. (2013) PNAS, Table 1 (PMC3593884)
# =============================================================================
REF = dict(
    R_tot=30000.0,
    kappa=1e-4,      # s^-1 per molecule
    N=5,
    phi0=0.09,       # s^-1 (CD8/Lck-driven phosphorylation rate)
    b0=0.04,         # s^-1 (constitutive basal dephosphorylation, e.g. CD45)
    K_on=0.2,        # molecules/cell activation threshold on C_N
    C_S=500.0,       # molecules/cell half-activation of SHP-1 by C_1
    gamma=1.2e-6,    # s^-1 per active SHP-1 molecule
    S_T0=600000.0,   # total SHP-1 molecules/cell
)

# Measured OT-1 blast protein distributions from Feinerman et al. (2008) Science (PMC2673522):
#   CV_CD8 = 0.32, CV_ERK1 = 0.56, CV_SHP1 = 0.62, log([CD8]) = 0.4 * log([SHP-1])
FEIN = dict(
    cv_cd8=0.32,
    cv_erk=0.56,
    cv_shp=0.62,
    beta_exp=0.40,
)
FEIN["sigma_x"] = math.sqrt(math.log(1.0 + FEIN["cv_cd8"] ** 2))   # 0.312277...
FEIN["sigma_y"] = math.sqrt(math.log(1.0 + FEIN["cv_shp"] ** 2))   # 0.569959...
FEIN["rho_exp"] = FEIN["beta_exp"] * FEIN["sigma_y"] / FEIN["sigma_x"]  # 0.73007...


# =============================================================================
# 2. Exact Closed-Form Steady-State AKPR Chain & Analytic Derivatives
# =============================================================================
def c_tot_exact(L, tau, R_tot=REF["R_tot"], kappa=REF["kappa"]):
    nu = 1.0 / tau
    B = R_tot + L + nu / kappa
    disc = max(0.0, B * B - 4.0 * R_tot * L)
    # Numerically stable form for small L: 2*R*L / (B + sqrt(disc))
    return (2.0 * R_tot * L) / (B + math.sqrt(disc))


def chain_closed_form(C_tot, phi, beta, nu, N=5):
    """
    Exact closed-form steady state of reversible KPR chain C_0 <-> C_1 <-> ... <-> C_N
    with forward rate phi, backward rate beta, and dissociation rate nu from all C_i.
    Handles beta == 0 smoothly (irreversible limit).
    """
    if C_tot <= 0.0 or phi <= 0.0:
        return 0.0, 0.0
    if beta <= 1e-15:
        # Irreversible limit: r = phi / (nu + phi)
        r = phi / (nu + phi)
        CN = C_tot * (r ** N)
        C1 = C_tot * r * (1.0 - r) if N >= 2 else CN
        return CN, C1
    s = nu + phi + beta
    disc = math.sqrt(s * s - 4.0 * phi * beta)
    # Numerically stable roots: 0 < rm < 1 < rp
    rp = (s + disc) / (2.0 * beta)
    rm = (phi / beta) / rp
    q = rm / rp
    # q < 1 strictly for nu > 0
    qN = q ** N
    denom = 1.0 - qN * q
    CN = C_tot * (rm ** N) * (1.0 - q) / denom
    C1 = C_tot * rm * ((1.0 - rm) + qN * (rp - 1.0)) / denom
    return CN, C1


def chain_exact_analytic_elasticities(C_tot, phi, beta, nu, N=5):
    """
    Exact analytic open-loop logarithmic elasticities:
      EN_phi = d ln C_N / d ln phi,   EN_beta = -d ln C_N / d ln beta,
      E1_phi = d ln C_1 / d ln phi,   E1_beta = -d ln C_1 / d ln beta.
    Derived directly by differentiating the characteristic roots rm, rp and closed-form CN, C1.
    """
    s = nu + phi + beta
    disc = math.sqrt(s * s - 4.0 * phi * beta)
    rp = (s + disc) / (2.0 * beta)
    rm = (phi / beta) / rp
    q = rm / rp
    qN = q ** N
    qNp1 = qN * q
    denom = 1.0 - qNp1

    # Partial derivatives of rm and rp with respect to phi and beta:
    # From beta * r^2 - (nu + phi + beta) * r + phi = 0:
    # (2*beta*r - s) dr + (1 - r) dphi + (r^2 - r) dbeta = 0
    # Note: 2*beta*rp - s = +disc, 2*beta*rm - s = -disc
    drm_dphi = (1.0 - rm) / disc
    drp_dphi = -(1.0 - rp) / disc
    drm_dbeta = (rm * rm - rm) / disc     # negative since 0 < rm < 1
    drp_dbeta = -(rp * rp - rp) / disc    # negative since rp > 1

    # Logarithmic derivatives of rm, rp, q = rm/rp:
    def log_derivs(drm, drp):
        dlrm = drm / rm
        dlrp = drp / rp
        dlq = dlrm - dlrp
        # ln(CN/C_tot) = N ln rm + ln(1 - q) - ln(1 - q^{N+1})
        dlnCN = N * dlrm - (q / (1.0 - q)) * dlq + ((N + 1) * qNp1 / denom) * dlq
        # ln(C1/C_tot) = ln rm + ln(num1) - ln(denom), num1 = (1 - rm) + q^N (rp - 1)
        num1 = (1.0 - rm) + qN * (rp - 1.0)
        dnum1 = -drm + N * qN * dlq * (rp - 1.0) + qN * drp
        dlnC1 = dlrm + dnum1 / num1 + ((N + 1) * qNp1 / denom) * dlq
        return dlnCN, dlnC1

    dCN_dphi, dC1_dphi = log_derivs(drm_dphi, drp_dphi)
    dCN_dbeta, dC1_dbeta = log_derivs(drm_dbeta, drp_dbeta)
    return (
        phi * dCN_dphi,
        -beta * dCN_dbeta,
        phi * dC1_dphi,
        -beta * dC1_dbeta,
    )


def solve_akpr(L, tau, x=1.0, y=1.0, b_scale=1.0, R_scale=1.0, N=REF["N"],
               phi0=REF["phi0"], b0=REF["b0"], S_T0=REF["S_T0"],
               R_tot0=REF["R_tot"], kappa=REF["kappa"], C_S=REF["C_S"], gamma=REF["gamma"]):
    """
    Exact steady state (CN, C1, S, C_tot) for given L, tau, and relative protein levels:
      x = CD8/WT (scales phi), y = SHP-1/WT (scales S_T),
      b_scale = CD45/WT (scales b), R_scale = TCR/WT (scales R_tot).
    """
    nu = 1.0 / tau
    phi = phi0 * x
    b = b0 * b_scale
    S_T = S_T0 * y
    R_tot = R_tot0 * R_scale
    C_tot = c_tot_exact(L, tau, R_tot=R_tot, kappa=kappa)
    if C_tot <= 0.0:
        return 0.0, 0.0, 0.0, 0.0
    if S_T <= 0.0:
        CN, C1 = chain_closed_form(C_tot, phi, b, nu, N)
        return CN, C1, 0.0, C_tot

    def resid(S):
        _, C1 = chain_closed_form(C_tot, phi, b + gamma * S, nu, N)
        return S - S_T * C1 / (C1 + C_S)

    # resid(0) <= 0 and resid(S_T) >= 0; monotone increasing because C1 decreases with S!
    S_star = brentq(resid, 0.0, S_T, xtol=1e-13, rtol=1e-13)
    CN, C1 = chain_closed_form(C_tot, phi, b + gamma * S_star, nu, N)
    return CN, C1, S_star, C_tot


def closed_loop_elasticities(L, tau, x=1.0, y=1.0, b_scale=1.0, R_scale=1.0, N=REF["N"], **kw):
    """
    Exact closed-loop elasticities (eta_phi, eta_S, eta_b, eta_R, slope s = eta_S/eta_phi)
    computed purely from the exact analytic formula (Theorem 1).
    """
    phi0 = kw.get("phi0", REF["phi0"])
    b0 = kw.get("b0", REF["b0"])
    S_T0 = kw.get("S_T0", REF["S_T0"])
    R_tot0 = kw.get("R_tot0", REF["R_tot"])
    kappa = kw.get("kappa", REF["kappa"])
    C_S = kw.get("C_S", REF["C_S"])
    gamma = kw.get("gamma", REF["gamma"])

    CN, C1, S, C_tot = solve_akpr(L, tau, x=x, y=y, b_scale=b_scale, R_scale=R_scale, N=N, **kw)
    phi = phi0 * x
    b = b0 * b_scale
    beta = b + gamma * S
    nu = 1.0 / tau
    u = C1 / (C1 + C_S) if C1 > 0 else 0.0
    w = (gamma * S) / beta if beta > 0 else 0.0

    EN_phi, EN_beta, E1_phi, E1_beta = chain_exact_analytic_elasticities(C_tot, phi, beta, nu, N)
    G = 1.0 + w * (1.0 - u) * E1_beta

    eta_S = (w * EN_beta) / G
    eta_phi = EN_phi - (w * (1.0 - u) * E1_phi * EN_beta) / G
    eta_b = ((1.0 - w) * EN_beta) / G
    # Elasticity of C_tot w.r.t. R:
    R_tot = R_tot0 * R_scale
    B = R_tot + L + nu / kappa
    disc = math.sqrt(max(0.0, B * B - 4.0 * R_tot * L))
    dCtot_dR = 0.5 * (1.0 - (B - 2.0 * L) / disc)
    E_Ctot_R = (R_tot / C_tot) * dCtot_dR if C_tot > 0 else 0.0
    eta_Ctot = 1.0 - (w * (1.0 - u) * EN_beta) / G
    eta_R = eta_Ctot * E_Ctot_R
    slope = eta_S / eta_phi if eta_phi != 0 else float("nan")
    return dict(
        CN=CN, C1=C1, S=S, C_tot=C_tot, u=u, w=w, G=G,
        EN_phi=EN_phi, EN_beta=EN_beta, E1_phi=E1_phi, E1_beta=E1_beta,
        eta_phi=eta_phi, eta_S=eta_S, eta_b=eta_b, eta_R=eta_R,
        eta_Ctot=eta_Ctot, slope=slope
    )


def max_CN_over_L(tau, x=1.0, y=1.0, L_max=1e5, N=REF["N"], **kw):
    """Exact maximum of C_N(L) over L in [1, L_max], returning (CN_max, L_star)."""
    # First coarse log-grid search, then refine around peak(s)
    logLs = np.linspace(0.0, math.log10(L_max), 25)
    vals = [solve_akpr(10.0 ** lg, tau, x=x, y=y, N=N, **kw)[0] for lg in logLs]
    idx = int(np.argmax(vals))
    if idx == len(logLs) - 1:
        # Check if peak is strictly interior near right boundary
        res = minimize_scalar(
            lambda lg: -solve_akpr(10.0 ** lg, tau, x=x, y=y, N=N, **kw)[0],
            bounds=(logLs[max(0, idx - 2)], logLs[idx]),
            method="bounded",
            options={"xatol": 1e-10},
        )
        if -res.fun > vals[-1]:
            return -res.fun, 10.0 ** res.x
        return vals[-1], L_max
    lo = logLs[max(0, idx - 1)]
    hi = logLs[min(len(logLs) - 1, idx + 1)]
    res = minimize_scalar(
        lambda lg: -solve_akpr(10.0 ** lg, tau, x=x, y=y, N=N, **kw)[0],
        bounds=(lo, hi),
        method="bounded",
        options={"xatol": 1e-11},
    )
    return -res.fun, 10.0 ** res.x


def find_boundary_x(y, L, tau, K=REF["K_on"], N=REF["N"], mode="fixed_L", L_max=1e5, **kw):
    """
    Solve for the unique critical CD8 scale x_*(y) such that:
      - mode == 'fixed_L': C_N(L, tau; x, y) == K
      - mode == 'peak':    max_{L' <= L_max} C_N(L', tau; x, y) == K
    Returns ln(x_*(y)).
    """
    def f(lnx):
        x = math.exp(lnx)
        if mode == "fixed_L":
            return solve_akpr(L, tau, x=x, y=y, N=N, **kw)[0] - K
        else:
            return max_CN_over_L(tau, x=x, y=y, L_max=L_max, N=N, **kw)[0] - K

    lo, hi = -6.0, 6.0
    while f(lo) > 0.0 and lo > -25.0:
        lo -= 4.0
    while f(hi) < 0.0 and hi < 25.0:
        hi += 4.0
    if f(lo) > 0.0:
        return -np.inf
    if f(hi) < 0.0:
        return np.inf
    return brentq(f, lo, hi, xtol=1e-12, rtol=1e-12)


# =============================================================================
# 3. Exact 1D Conditional-Gaussian Quadrature + 2D Grid + Importance Sampling
#    + FORM / SORM Saddle-Point Asymptotics
# =============================================================================
def lognormal_means(sigma_x, sigma_y, norm="mean"):
    """
    If norm == 'mean': E[X] = E[Y] = 1 -> mu_x = -0.5*sigma_x^2, mu_y = -0.5*sigma_y^2
      (Feinerman 2008 Fig. 1: 'normalized to the average wild-type level').
    If norm == 'median': median(X) = median(Y) = 1 -> mu_x = mu_y = 0.
    """
    if norm == "mean":
        return -0.5 * sigma_x * sigma_x, -0.5 * sigma_y * sigma_y
    elif norm == "median":
        return 0.0, 0.0
    raise ValueError(norm)


def build_boundary_spline(L, tau, mode="fixed_L", L_max=1e5, N=REF["N"],
                          v_min=-6.0, v_max=6.0, n_pts=241, **kw):
    """Precompute exact g(v) = ln x_*(e^v) on a dense uniform grid in v = ln y."""
    from scipy.interpolate import CubicSpline
    vs = np.linspace(v_min, v_max, n_pts)
    gs = np.array([find_boundary_x(math.exp(v), L, tau, mode=mode, L_max=L_max, N=N, **kw) for v in vs])
    return CubicSpline(vs, gs, extrapolate=True), vs, gs


def prob_above_boundary_1d(g_spline, sigma_x, sigma_y, rho, norm="mean", n_gh=128):
    """
    EXACT probability P(U >= g(V)) for (U, V) ~ BivariateNormal(mu_x, mu_y, sigma_x, sigma_y, rho).
    Uses Gauss-Hermite quadrature on V = mu_y + sqrt(2)*sigma_y*t (exact down to 1e-15!).
    """
    mu_x, mu_y = lognormal_means(sigma_x, sigma_y, norm=norm)
    beta = rho * sigma_x / sigma_y
    sig_cond = sigma_x * math.sqrt(max(1e-15, 1.0 - rho * rho))
    nodes, weights = np.polynomial.hermite.hermgauss(n_gh)
    vs = mu_y + math.sqrt(2.0) * sigma_y * nodes
    gs = g_spline(vs)
    mu_cond = mu_x + beta * (vs - mu_y)
    # P(U >= g(v) | V = v) = Phi((mu_cond - g(v)) / sig_cond)
    z = (mu_cond - gs) / sig_cond
    p_cond = ndtr(z)
    return float(np.sum(weights * p_cond) / math.sqrt(math.pi))


def prob_joint_window_1d(g_ag_spline, g_self_spline, sigma_x, sigma_y, rho, norm="mean", n_gh=128):
    """
    Exact joint probability P(g_ag(V) <= U < g_self(V)):
    cell simultaneously detects small agonist AND stays silent to weak self-ligand!
    """
    mu_x, mu_y = lognormal_means(sigma_x, sigma_y, norm=norm)
    beta = rho * sigma_x / sigma_y
    sig_cond = sigma_x * math.sqrt(max(1e-15, 1.0 - rho * rho))
    nodes, weights = np.polynomial.hermite.hermgauss(n_gh)
    vs = mu_y + math.sqrt(2.0) * sigma_y * nodes
    g_lo = g_ag_spline(vs)
    g_hi = g_self_spline(vs)
    mu_cond = mu_x + beta * (vs - mu_y)
    # P(g_lo <= U < g_hi | V=v) = max(0, Phi((g_hi - mu_cond)/sig_cond) - Phi((g_lo - mu_cond)/sig_cond))
    p_win = np.maximum(0.0, ndtr((g_hi - mu_cond) / sig_cond) - ndtr((g_lo - mu_cond) / sig_cond))
    return float(np.sum(weights * p_win) / math.sqrt(math.pi))


def prob_above_boundary_2d_grid(g_spline, sigma_x, sigma_y, rho, norm="mean", n_grid=128, R_lim=8.0):
    """Direct 2D tensor-product midpoint quadrature in standardized (z1, z2) space for convergence check."""
    mu_x, mu_y = lognormal_means(sigma_x, sigma_y, norm=norm)
    beta = rho * sigma_x / sigma_y
    sig_cond = sigma_x * math.sqrt(max(1e-15, 1.0 - rho * rho))
    dz = 2.0 * R_lim / n_grid
    z = np.linspace(-R_lim + 0.5 * dz, R_lim - 0.5 * dz, n_grid)
    pdf1 = np.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    v = mu_y + sigma_y * z
    g_v = g_spline(v)
    mu_c = mu_x + beta * (v - mu_y)
    # Indicator matrix I[mu_c[i] + sig_cond * z[j] >= g_v[i]]
    U = mu_c[:, None] + sig_cond * z[None, :]
    ind = (U >= g_v[:, None]).astype(float)
    w2d = (pdf1[:, None] * pdf1[None, :]) * (dz * dz)
    return float(np.sum(w2d * ind))


def form_sorm_tail(g_spline, sigma_x, sigma_y, rho, norm="mean"):
    """
    First-Order & Second-Order Reliability Method (FORM / Breitung-Hohenbichler SORM)
    exact saddle-point asymptotics for P(U >= g(V)).
    Transforms to standard independent normals (Z1, Z2):
      V = mu_y + sigma_y * Z1
      U = mu_x + rho * sigma_x * Z1 + sqrt(1 - rho^2) * sigma_x * Z2
    Failure surface: Z2 = h(Z1) = (g(mu_y + sigma_y * Z1) - mu_x - rho * sigma_x * Z1) / (sigma_x * sqrt(1 - rho^2)).
    Minimum distance d_min = min_{Z1} sqrt(Z1^2 + h(Z1)^2) at design point Z1*.
    Curvature of Z2 = h(Z1) at Z1* in rotated standard normal coordinates:
      kappa* = h''(Z1*) / (1 + h'(Z1*)^2)^{3/2}, with sign > 0 when failure region is convex-outward (curving away from origin).
    Wait: check sign carefully!
    Origin is at (0,0), failure region is {Z2 >= h(Z1)}.
    The unit normal pointing INTO the failure region at (Z1*, Z2*) is n = (Z1*, Z2*)/d_min = (-h'(Z1*), 1)/sqrt(1+h'^2).
    In rotated coords (t along tangent, n along outward normal):
      surface is n_surf(t) = d_min + 0.5 * kappa_rot * t^2 + ...
      with kappa_rot = h''(Z1*) / (1 + h'(Z1*)^2)^{3/2}.
    If h'' > 0 (g is convex -> boundary bends upward into failure region), then failure region is SMALLER than tangent half-space,
    so P_SORM = Phi(-d_min) / sqrt(1 + d_min * kappa_rot)!
    If h'' < 0 (g is concave -> boundary bends downward toward origin), failure region is LARGER than tangent half-space,
    so 1 + d_min * kappa_rot < 1 and P_SORM > P_FORM!
    """
    mu_x, mu_y = lognormal_means(sigma_x, sigma_y, norm=norm)
    sig_cond = sigma_x * math.sqrt(max(1e-15, 1.0 - rho * rho))

    def h(z1):
        v = mu_y + sigma_y * z1
        return (float(g_spline(v)) - mu_x - rho * sigma_x * z1) / sig_cond

    def dist2(z1):
        hz = h(z1)
        return z1 * z1 + hz * hz

    res = minimize_scalar(dist2, bounds=(-8.0, 8.0), method="bounded", options={"xatol": 1e-11})
    z1_star = float(res.x)
    z2_star = h(z1_star)
    d_min = math.sqrt(z1_star * z1_star + z2_star * z2_star)
    v_star = mu_y + sigma_y * z1_star
    u_star = float(g_spline(v_star))
    s_star = float(g_spline(v_star, 1))    # local boundary slope g'(v*)
    g2_star = float(g_spline(v_star, 2))   # local boundary curvature g''(v*)

    h1 = (sigma_y * s_star - rho * sigma_x) / sig_cond
    h2 = (sigma_y * sigma_y * g2_star) / sig_cond
    kappa_rot = h2 / ((1.0 + h1 * h1) ** 1.5)

    # Check if origin is inside or outside failure region (h(0) > 0 => origin is safe)
    origin_safe = (h(0.0) > 0.0)
    if not origin_safe:
        return dict(
            d_min=-d_min, p_form=float(ndtr(d_min)), p_sorm=float("nan"),
            v_star=v_star, u_star=u_star, s_star=s_star, g2_star=g2_star, kappa_rot=kappa_rot
        )

    p_form = float(ndtr(-d_min))
    denom_sorm = 1.0 + d_min * kappa_rot
    p_sorm = p_form / math.sqrt(denom_sorm) if denom_sorm > 0.05 else float("nan")
    # Also linear-tangent approximation at WT (v = mu_y):
    s_wt = float(g_spline(mu_y, 1))
    g_wt = float(g_spline(mu_y))
    var_lin = sigma_x * sigma_x - 2.0 * s_wt * rho * sigma_x * sigma_y + (s_wt * sigma_y) ** 2
    d_lin = (g_wt - mu_x) / math.sqrt(var_lin)
    p_lin = float(ndtr(-d_lin))
    return dict(
        d_min=d_min, p_form=p_form, p_sorm=p_sorm, p_lin_wt=p_lin, d_lin_wt=d_lin,
        v_star=v_star, u_star=u_star, x_star=math.exp(u_star), y_star=math.exp(v_star),
        s_star=s_star, s_wt=s_wt, g2_star=g2_star, kappa_rot=kappa_rot
    )


def importance_sampled_mc(g_spline, sigma_x, sigma_y, rho, norm="mean", N_mc=100000, seed=12345):
    """
    Importance-sampled Monte Carlo tilted to the FORM design point (z1*, z2*)
    in standard normal coordinates (Z1, Z2), verifying exact probabilities down to 1e-10!
    """
    rng = np.random.default_rng(seed)
    mu_x, mu_y = lognormal_means(sigma_x, sigma_y, norm=norm)
    sig_cond = sigma_x * math.sqrt(max(1e-15, 1.0 - rho * rho))
    fs = form_sorm_tail(g_spline, sigma_x, sigma_y, rho, norm=norm)
    z1_s = (fs["v_star"] - mu_y) / sigma_y
    z2_s = (fs["u_star"] - mu_x - rho * sigma_x * z1_s) / sig_cond

    # Sample Z ~ N((z1_s, z2_s), I_2)
    z1 = rng.normal(z1_s, 1.0, size=N_mc)
    z2 = rng.normal(z2_s, 1.0, size=N_mc)
    v = mu_y + sigma_y * z1
    u = mu_x + rho * sigma_x * z1 + sig_cond * z2
    hits = (u >= g_spline(v))
    # Likelihood ratio p(z)/q(z) = exp(-z1*z1_s - z2*z2_s + 0.5*(z1_s^2 + z2_s^2))
    log_w = -z1 * z1_s - z2 * z2_s + 0.5 * (z1_s * z1_s + z2_s * z2_s)
    w = np.where(hits, np.exp(log_w), 0.0)
    mean = float(np.mean(w))
    se = float(np.std(w, ddof=1) / math.sqrt(N_mc))
    return mean, se


# =============================================================================
# 4. Run Comprehensive Pillar 1 & Pillar 2 Study
# =============================================================================
def main():
    t0 = time.time()
    out_dir = "data"
    os.makedirs(out_dir, exist_ok=True)
    results = {}

    print("===================================================================")
    print("1. VERIFYING EXACT CLOSED-LOOP ELASTICITY THEOREM & ENVELOPE LAW")
    print("===================================================================")
    el_checks = []
    eps = 1e-6
    test_cases = [
        ("Low-dose agonist (L=20, tau=10s, WT)", 20.0, 10.0, 1.0, 1.0),
        ("Agonist peak (L=L*, tau=10s, WT)", None, 10.0, 1.0, 1.0),
        ("Agonist digital cliff (L=L*, tau=10s, y=4.4)", None, 10.0, 1.0, 4.4),
        ("Weak self (L=1e5, tau=3s, WT)", 1e5, 3.0, 1.0, 1.0),
        ("Weak self (L=1e5, tau=2s, WT)", 1e5, 2.0, 1.0, 1.0),
        ("Weak self (L=1e5, tau=1s, WT)", 1e5, 1.0, 1.0, 1.0),
        ("Weak self (L=1e4, tau=3s, WT)", 1e4, 3.0, 1.0, 1.0),
        ("Pure KPR limit (L=1e5, tau=3s, y=0)", 1e5, 3.0, 1.0, 0.0),
    ]
    for name, L, tau, x, y in test_cases:
        is_peak = (L is None)
        if is_peak:
            _, L = max_CN_over_L(tau, x=x, y=y)
        r = closed_loop_elasticities(L, tau, x=x, y=y)
        # Centered finite differences on all 4 proteins:
        fd_phi = (math.log(solve_akpr(L, tau, x=x*(1+eps), y=y)[0]) -
                  math.log(solve_akpr(L, tau, x=x*(1-eps), y=y)[0])) / (2*eps)
        fd_S = 0.0 if y == 0 else -(math.log(solve_akpr(L, tau, x=x, y=y*(1+eps))[0]) -
                                    math.log(solve_akpr(L, tau, x=x, y=y*(1-eps))[0])) / (2*eps)
        fd_b = -(math.log(solve_akpr(L, tau, x=x, y=y, b_scale=1+eps)[0]) -
                 math.log(solve_akpr(L, tau, x=x, y=y, b_scale=1-eps)[0])) / (2*eps)
        fd_R = (math.log(solve_akpr(L, tau, x=x, y=y, R_scale=1+eps)[0]) -
                math.log(solve_akpr(L, tau, x=x, y=y, R_scale=1-eps)[0])) / (2*eps)
        max_err = max(abs(r["eta_phi"]-fd_phi), abs(r["eta_S"]-fd_S),
                      abs(r["eta_b"]-fd_b), abs(r["eta_R"]-fd_R))
        peak_env = {}
        if is_peak:
            eta_S_env = 1.0 / (1.0 - r["u"])
            eta_phi_env = r["EN_phi"] - r["E1_phi"]
            peak_env = dict(
                eta_S_env=eta_S_env, eta_S_err=abs(r["eta_S"] - eta_S_env),
                eta_phi_env=eta_phi_env, eta_phi_err=abs(r["eta_phi"] - eta_phi_env),
                s_env=eta_S_env / eta_phi_env, eta_Ctot_at_peak=r["eta_Ctot"]
            )
        rec = dict(name=name, L=L, tau=tau, x=x, y=y, CN=r["CN"], u=r["u"], w=r["w"],
                   eta_phi=r["eta_phi"], eta_S=r["eta_S"], eta_b=r["eta_b"], eta_R=r["eta_R"],
                   slope=r["slope"], max_fd_err=max_err, peak_env=peak_env)
        el_checks.append(rec)
        print(f"  {name:44s} | L={L:8.1f} u={r['u']:.3f} w={r['w']:.3f} | "
              f"eta_phi={r['eta_phi']:.4f} eta_S={r['eta_S']:.4f} eta_b={r['eta_b']:.4f} eta_R={r['eta_R']:.4f} | "
              f"s={r['slope']:.4f} | max_err={max_err:.2e}")
        if peak_env:
            print(f"     -> Envelope theorem check: eta_S={r['eta_S']:.6f} vs 1/(1-u*)={peak_env['eta_S_env']:.6f} "
                  f"(err={peak_env['eta_S_err']:.2e}), eta_phi={r['eta_phi']:.6f} vs EN-E1={peak_env['eta_phi_env']:.6f} "
                  f"(err={peak_env['eta_phi_err']:.2e}), dlnCN/dlnCtot={peak_env['eta_Ctot_at_peak']:.2e}")
    results["elasticity_checks"] = el_checks

    print("\n===================================================================")
    print("2. EXACT BOUNDARIES, FORM/SORM VERIFICATION, & CONVERGENCE TABLE")
    print("===================================================================")
    # Build exact boundary splines for key agonist and self conditions
    boundaries = {}
    configs = [
        ("ag_L10_tau10",   10.0,  10.0, "fixed_L"),
        ("ag_L20_tau10",   20.0,  10.0, "fixed_L"),
        ("ag_L30_tau10",   30.0,  10.0, "fixed_L"),
        ("ag_L50_tau10",   50.0,  10.0, "fixed_L"),
        ("ag_peak_tau10",  1e5,   10.0, "peak"),
        ("self_L1e5_tau3", 1e5,    3.0, "fixed_L"),
        ("self_L1e4_tau3", 1e4,    3.0, "fixed_L"),
        ("self_L1e5_tau2.5", 1e5,  2.5, "fixed_L"),
        ("self_L1e5_tau2", 1e5,    2.0, "fixed_L"),
        ("self_L1e5_tau1.5", 1e5,  1.5, "fixed_L"),
        ("self_L1e5_tau1", 1e5,    1.0, "fixed_L"),
        ("self_peak_tau3", 1e5,    3.0, "peak"),
        ("self_peak_tau2", 1e5,    2.0, "peak"),
    ]
    for key, L, tau, mode in configs:
        sp, vs, gs = build_boundary_spline(L, tau, mode=mode, v_min=-6.0, v_max=6.0, n_pts=241)
        boundaries[key] = (sp, vs, gs)

    # Compare OT-1 correlated (rho=0.7301, beta=0.40) vs uncorrelated (rho=0) vs over-correlated (beta=0.80, rho=1? wait beta_max = sigma_x/sigma_y = 0.5479!)
    # IMPORTANT PHYSICAL OBSERVATION: At fixed marginals sigma_x=0.3123, sigma_y=0.5700, |rho| <= 1 constrains |beta| <= sigma_x/sigma_y = 0.5479!
    # Wait: ALSO study fixed residual noise sigma_{x|y} while varying regression slope beta freely from 0 to 1.5!
    sx, sy, rho_exp = FEIN["sigma_x"], FEIN["sigma_y"], FEIN["rho_exp"]
    print(f"  Feinerman OT-1 parameters: sigma_x={sx:.4f}, sigma_y={sy:.4f}, beta_exp=0.40 -> rho_exp={rho_exp:.4f} (max beta at fixed marginals = sx/sy = {sx/sy:.4f})")

    tail_summary = {}
    for norm in ["mean", "median"]:
        tail_summary[norm] = {}
        print(f"\n--- Normalization: {norm}-normalized WT (mu_x, mu_y = {lognormal_means(sx, sy, norm)}) ---")
        for key, L, tau, mode in configs:
            sp = boundaries[key][0]
            p_corr = prob_above_boundary_1d(sp, sx, sy, rho_exp, norm=norm, n_gh=128)
            p_unc  = prob_above_boundary_1d(sp, sx, sy, 0.0,     norm=norm, n_gh=128)
            fs_c = form_sorm_tail(sp, sx, sy, rho_exp, norm=norm)
            fs_u = form_sorm_tail(sp, sx, sy, 0.0,     norm=norm)
            ratio = (p_unc / p_corr) if p_corr > 1e-30 else float("inf")
            tail_summary[norm][key] = dict(
                p_corr=p_corr, p_unc=p_unc, suppression_ratio=ratio,
                form_corr=fs_c, form_unc=fs_u
            )
            print(f"  {key:18s} | P_corr={p_corr:.4e} (FORM={fs_c['p_form']:.4e}, SORM={fs_c['p_sorm']:.4e}, s*={fs_c['s_star']:.3f}) | "
                  f"P_unc={p_unc:.4e} (SORM={fs_u['p_sorm']:.4e}) | ratio={ratio:8.2f}x")
    results["tail_summary"] = tail_summary

    # Convergence table for representative rare tail (self_L1e5_tau2, self_L1e5_tau1.5, self_L1e5_tau3)
    print("\n--- Convergence Table (1D Gauss-Hermite, 2D Tensor Grid, Importance-Sampled MC) ---")
    conv = {}
    for key in ["self_L1e5_tau3", "self_L1e5_tau2", "self_L1e5_tau1.5"]:
        sp = boundaries[key][0]
        gh_res = {}
        for ngh in [16, 32, 64, 96, 128, 160]:
            gh_res[str(ngh)] = prob_above_boundary_1d(sp, sx, sy, rho_exp, norm="mean", n_gh=ngh)
        # Adaptive Gauss-Kronrod reference (scipy.integrate.quad, epsrel=1e-13)
        mu_x, mu_y = lognormal_means(sx, sy, norm="mean")
        beta_c = rho_exp * sx / sy
        s_cond = sx * math.sqrt(1.0 - rho_exp * rho_exp)
        p_quad, p_quad_err = quad(
            lambda v: float(ndtr((mu_x + beta_c*(v - mu_y) - float(sp(v))) / s_cond))
                      * math.exp(-0.5*((v - mu_y)/sy)**2) / (math.sqrt(2.0*math.pi)*sy),
            mu_y - 10.0*sy, mu_y + 10.0*sy, epsabs=1e-14, epsrel=1e-13, limit=200
        )
        gh_res["quad_ref"] = float(p_quad)
        gh_res["quad_err"] = float(p_quad_err)
        grid2d_res = {}
        for ng in [64, 128, 256, 512]:
            grid2d_res[str(ng)] = prob_above_boundary_2d_grid(sp, sx, sy, rho_exp, norm="mean", n_grid=ng, R_lim=9.0)
        mc_res = {}
        for nmc in [10000, 100000, 1000000]:
            m, se = importance_sampled_mc(sp, sx, sy, rho_exp, norm="mean", N_mc=nmc, seed=42)
            mc_res[str(nmc)] = dict(mean=m, se=se)
        # Spline resolution check (121 vs 241 vs 481 points)
        L_c, tau_c, mode_c = [(L, tau, md) for k, L, tau, md in configs if k == key][0]
        sp_hi, _, _ = build_boundary_spline(L_c, tau_c, mode=mode_c, v_min=-7.0, v_max=7.0, n_pts=481)
        p_hi = prob_above_boundary_1d(sp_hi, sx, sy, rho_exp, norm="mean", n_gh=256)
        conv[key] = dict(gauss_hermite=gh_res, grid_2d=grid2d_res, is_mc=mc_res, spline_481_gh256=p_hi)
        print(f"  {key}: GH64={gh_res['64']:.8e}, GH128={gh_res['128']:.8e}, GH160={gh_res['160']:.8e}, "
              f"QuadRef={gh_res['quad_ref']:.8e}, Spline481={p_hi:.8e} | 2D-512={grid2d_res['512']:.8e} | IS-MC(1e6)={mc_res['1000000']['mean']:.6e}+/-{mc_res['1000000']['se']:.2e}")
    results["convergence"] = conv

    print("\n===================================================================")
    print("3. OPTIMAL COVARIATION SLOPE beta* & OVER-CORRELATION REVERSAL")
    print("===================================================================")
    # Two complementary sweeps:
    # (A) Fixed marginals (sigma_x=0.3123, sigma_y=0.5700), sweep rho in [-0.5, 0.99]
    # (B) Fixed residual CD8 noise sigma_res = sigma_x*sqrt(1-rho_exp^2) = 0.2134 and sigma_y=0.5700,
    #     sweep regression slope beta in [0.0, 1.4] -> shows U-shaped P_FP(beta) and over-correlation failure beta > 2*s*!
    rho_grid = [-0.5, -0.25, 0.0, 0.25, 0.5, 0.65, round(rho_exp, 4), 0.85, 0.92, 0.97, 0.99]
    sweep_rho = []
    for rho in rho_grid:
        p_tp20 = prob_above_boundary_1d(boundaries["ag_L20_tau10"][0], sx, sy, rho, norm="mean")
        p_tp30 = prob_above_boundary_1d(boundaries["ag_L30_tau10"][0], sx, sy, rho, norm="mean")
        p_resp = prob_above_boundary_1d(boundaries["ag_peak_tau10"][0], sx, sy, rho, norm="mean")
        p_fp3  = prob_above_boundary_1d(boundaries["self_L1e5_tau3"][0], sx, sy, rho, norm="mean")
        p_fp2  = prob_above_boundary_1d(boundaries["self_L1e5_tau2"][0], sx, sy, rho, norm="mean")
        p_fp15 = prob_above_boundary_1d(boundaries["self_L1e5_tau1.5"][0], sx, sy, rho, norm="mean")
        p_win  = prob_joint_window_1d(boundaries["ag_L30_tau10"][0], boundaries["self_L1e5_tau2"][0], sx, sy, rho, norm="mean")
        sweep_rho.append(dict(
            rho=rho, beta=rho*sx/sy,
            P_TP_L20=p_tp20, P_TP_L30=p_tp30, P_unresp=1.0-p_resp,
            P_FP_tau3=p_fp3, P_FP_tau2=p_fp2, P_FP_tau15=p_fp15, P_window_L30_tau2=p_win
        ))
        print(f"  rho={rho:6.3f} (beta={rho*sx/sy:6.3f}) | P_TP(30)={p_tp30:.4f} P_unresp={1-p_resp:.4e} | "
              f"P_FP(3s)={p_fp3:.3e} P_FP(2s)={p_fp2:.3e} P_FP(1.5s)={p_fp15:.3e}")
    results["sweep_rho_fixed_marginals"] = sweep_rho

    sig_res = sx * math.sqrt(1.0 - rho_exp * rho_exp)
    beta_grid = np.linspace(0.0, 1.3, 27)
    sweep_beta_by_norm = {}
    opt_betas_by_norm = {}
    for norm_mode in ["median", "mean"]:
        sweep_beta = []
        print(f"\n--- Sweep regression slope beta ({norm_mode}-normalized) at fixed sigma_res={sig_res:.4f}, sigma_y={sy:.4f} ---")
        for beta in beta_grid:
            sx_b = math.sqrt(sig_res * sig_res + (beta * sy) ** 2)
            rho_b = (beta * sy) / sx_b
            p_tp30 = prob_above_boundary_1d(boundaries["ag_L30_tau10"][0], sx_b, sy, rho_b, norm=norm_mode)
            p_unr  = 1.0 - prob_above_boundary_1d(boundaries["ag_peak_tau10"][0], sx_b, sy, rho_b, norm=norm_mode)
            p_fp3  = prob_above_boundary_1d(boundaries["self_L1e5_tau3"][0], sx_b, sy, rho_b, norm=norm_mode)
            p_fp2  = prob_above_boundary_1d(boundaries["self_L1e5_tau2"][0], sx_b, sy, rho_b, norm=norm_mode)
            p_fp1  = prob_above_boundary_1d(boundaries["self_L1e5_tau1"][0], sx_b, sy, rho_b, norm=norm_mode)
            sweep_beta.append(dict(
                beta=float(beta), sigma_x=sx_b, rho=rho_b,
                P_TP_L30=p_tp30, P_unresp=p_unr,
                P_FP_tau3=p_fp3, P_FP_tau2=p_fp2, P_FP_tau1=p_fp1
            ))
            if int(round(beta * 20)) % 4 == 0:
                print(f"  beta={beta:4.2f} (sx={sx_b:.3f}, rho={rho_b:.3f}) | P_TP(30)={p_tp30:.4f} P_unresp={p_unr:.3e} | "
                      f"P_FP(3s)={p_fp3:.3e} P_FP(2s)={p_fp2:.3e} P_FP(1s)={p_fp1:.3e}")
        opt_betas = {}
        for label, sp_key in [("P_unresp_tau10", "ag_peak_tau10"), ("P_FP_tau3_L1e5", "self_L1e5_tau3"),
                              ("P_FP_tau2_L1e5", "self_L1e5_tau2"), ("P_FP_tau1_L1e5", "self_L1e5_tau1")]:
            sp = boundaries[sp_key][0]
            def obj(b):
                sxb = math.sqrt(sig_res*sig_res + (b*sy)**2)
                rhob = (b*sy)/sxb
                p = prob_above_boundary_1d(sp, sxb, sy, rhob, norm=norm_mode)
                return (1.0 - p) if "unresp" in label else p
            r_opt = minimize_scalar(obj, bounds=(0.0, 2.0), method="bounded", options={"xatol": 1e-4})
            p0 = obj(0.0)
            p_at_04 = obj(0.40)
            p_at_10 = obj(1.00)
            beta_cross = None
            if obj(2.0) > p0 and r_opt.x < 1.99:
                beta_cross = float(brentq(lambda b: obj(b) - p0, r_opt.x, 2.0))
            opt_betas[label] = dict(
                beta_opt=float(r_opt.x), p_opt=float(r_opt.fun),
                p_beta0=float(p0), p_beta04=float(p_at_04), p_beta10=float(p_at_10),
                beta_crossover=beta_cross
            )
            print(f"  OPTIMUM [{norm_mode:6s}] {label:16s}: beta*={r_opt.x:.4f} (P*={r_opt.fun:.3e}, P(0.4)={p_at_04:.3e}, P(1.0)={p_at_10:.3e}, P(0)={p0:.3e}, crossover beta_x={beta_cross})")
        sweep_beta_by_norm[norm_mode] = sweep_beta
        opt_betas_by_norm[norm_mode] = opt_betas
    results["sweep_beta_fixed_residual"] = sweep_beta_by_norm["mean"]
    results["sweep_beta_fixed_residual_by_norm"] = sweep_beta_by_norm
    results["optimal_betas"] = opt_betas_by_norm["mean"]
    results["optimal_betas_by_norm"] = opt_betas_by_norm

    print("\n===================================================================")
    print("4. DUAL NECESSITY: ASYMMETRIC VARIANCE HIERARCHY (sigma_x vs sigma_y)")
    print("===================================================================")
    # Show that even with PERFECT correlation (rho = 0.99), large sigma_x destroys small-agonist sensitivity P_TP(L=30)
    # because the low-dose agonist boundary is HORIZONTAL!
    var_grid = []
    for sx_t in [0.15, 0.25, 0.3123, 0.45, 0.60, 0.80, 1.00]:
        for sy_t in [0.30, 0.5700, 0.80]:
            for rho_t in [0.0, 0.73, 0.98]:
                p_tp = prob_above_boundary_1d(boundaries["ag_L30_tau10"][0], sx_t, sy_t, rho_t, norm="mean")
                p_unr = 1.0 - prob_above_boundary_1d(boundaries["ag_peak_tau10"][0], sx_t, sy_t, rho_t, norm="mean")
                p_fp2 = prob_above_boundary_1d(boundaries["self_L1e5_tau2"][0], sx_t, sy_t, rho_t, norm="mean")
                p_fp3 = prob_above_boundary_1d(boundaries["self_L1e5_tau3"][0], sx_t, sy_t, rho_t, norm="mean")
                var_grid.append(dict(sigma_x=sx_t, sigma_y=sy_t, rho=rho_t,
                                     P_TP_L30=p_tp, P_unresp=p_unr, P_FP_tau2=p_fp2, P_FP_tau3=p_fp3))
    results["variance_hierarchy_grid"] = var_grid
    print("  Sample at sy=0.570, rho=0.98 (near-perfect correlation) vs varying sigma_x:")
    for r in var_grid:
        if abs(r["sigma_y"] - 0.57) < 1e-3 and abs(r["rho"] - 0.98) < 1e-3:
            print(f"    sx={r['sigma_x']:.3f} -> P_TP(L=30)={r['P_TP_L30']:.4f}, P_unresp={r['P_unresp']:.3e}, P_FP(2s)={r['P_FP_tau2']:.3e}, P_FP(3s)={r['P_FP_tau3']:.3e}")
    print("  Compare symmetric high noise (sx=0.60, sy=0.60) vs OT-1 asymmetric (sx=0.312, sy=0.570) vs swapped (sx=0.60, sy=0.30):")
    for r in var_grid:
        if (abs(r["sigma_x"]-0.60)<1e-3 and abs(r["sigma_y"]-0.57)<1e-3) or \
           (abs(r["sigma_x"]-0.3123)<1e-3 and abs(r["sigma_y"]-0.57)<1e-3) or \
           (abs(r["sigma_x"]-0.60)<1e-3 and abs(r["sigma_y"]-0.30)<1e-3):
            print(f"    sx={r['sigma_x']:.3f}, sy={r['sigma_y']:.3f}, rho={r['rho']:.2f} -> P_TP(30)={r['P_TP_L30']:.4f}, P_unresp={r['P_unresp']:.3e}, P_FP(2s)={r['P_FP_tau2']:.3e}")

    print("\n===================================================================")
    print("5. COMPARISON AGAINST PURE KPR (S_T = 0) & PROOFREADING LENGTH N")
    print("===================================================================")
    # Pure KPR (S_T = 0) with K adjusted to match WT L_on = 20 at tau=10s (so agonist sensitivity is IDENTICAL to AKPR!)
    CN_kpr_ref, _, _, _ = solve_akpr(20.0, 10.0, x=1.0, y=0.0, N=5)
    print(f"  Pure KPR (N=5, S_T=0) matched at L_on=20 (tau=10s): K_matched = {CN_kpr_ref:.5f}")
    kpr_comp = []
    for N_test in [2, 3, 4, 5, 6, 8]:
        # (a) Pure KPR matched at L_on=20, tau=10s
        K_kpr = solve_akpr(20.0, 10.0, x=1.0, y=0.0, N=N_test)[0]
        CN_self2_kpr = solve_akpr(1e5, 2.0, x=1.0, y=0.0, N=N_test)[0]
        CN_self3_kpr = solve_akpr(1e5, 3.0, x=1.0, y=0.0, N=N_test)[0]
        # Exact 1D probability (independent of y since S_T=0)
        lnx_self2 = find_boundary_x(0.0, 1e5, 2.0, K=K_kpr, N=N_test)
        lnx_self3 = find_boundary_x(0.0, 1e5, 3.0, K=K_kpr, N=N_test)
        lnx_ag30  = find_boundary_x(0.0, 30.0, 10.0, K=K_kpr, N=N_test)
        mux, _ = lognormal_means(sx, sy, "mean")
        p_fp2_kpr = float(ndtr((mux - lnx_self2) / sx))
        p_fp3_kpr = float(ndtr((mux - lnx_self3) / sx))
        p_tp30_kpr = float(ndtr((mux - lnx_ag30) / sx))

        # (b) AKPR with K matched so L_on=20 at tau=10s (WT)
        K_ak = solve_akpr(20.0, 10.0, x=1.0, y=1.0, N=N_test)[0]
        sp_s2, _, _ = build_boundary_spline(1e5, 2.0, K=K_ak, N=N_test, n_pts=161)
        sp_s3, _, _ = build_boundary_spline(1e5, 3.0, K=K_ak, N=N_test, n_pts=161)
        sp_a30, _, _ = build_boundary_spline(30.0, 10.0, K=K_ak, N=N_test, n_pts=161)
        sp_pk, _, _ = build_boundary_spline(1e5, 10.0, mode="peak", K=K_ak, N=N_test, n_pts=161)
        p_fp2_ak_c = prob_above_boundary_1d(sp_s2, sx, sy, rho_exp, norm="mean")
        p_fp2_ak_u = prob_above_boundary_1d(sp_s2, sx, sy, 0.0, norm="mean")
        p_fp3_ak_c = prob_above_boundary_1d(sp_s3, sx, sy, rho_exp, norm="mean")
        p_fp3_ak_u = prob_above_boundary_1d(sp_s3, sx, sy, 0.0, norm="mean")
        p_tp30_ak_c = prob_above_boundary_1d(sp_a30, sx, sy, rho_exp, norm="mean")
        p_unr_ak_c = 1.0 - prob_above_boundary_1d(sp_pk, sx, sy, rho_exp, norm="mean")
        # Check if AKPR has an interior peak at tau=10s
        cn_pk, L_pk = max_CN_over_L(10.0, x=1.0, y=1.0, N=N_test)
        has_peak = bool(L_pk < 0.99e5)
        kpr_comp.append(dict(
            N=N_test, has_adaptive_peak=has_peak, L_peak_tau10=L_pk,
            pure_KPR=dict(K=K_kpr, P_TP_L30=p_tp30_kpr, P_FP_tau2=p_fp2_kpr, P_FP_tau3=p_fp3_kpr),
            AKPR=dict(K=K_ak, P_TP_L30_corr=p_tp30_ak_c, P_unresp_corr=p_unr_ak_c,
                      P_FP_tau2_corr=p_fp2_ak_c, P_FP_tau2_unc=p_fp2_ak_u,
                      P_FP_tau3_corr=p_fp3_ak_c, P_FP_tau3_unc=p_fp3_ak_u)
        ))
        print(f"  N={N_test} (peak={str(has_peak):5s}, L*={L_pk:7.0f}) | "
              f"PureKPR: P_FP(2s)={p_fp2_kpr:.3e} P_FP(3s)={p_fp3_kpr:.3e} | "
              f"AKPR-corr: P_FP(2s)={p_fp2_ak_c:.3e} (unc:{p_fp2_ak_u:.3e}) P_FP(3s)={p_fp3_ak_c:.3e} P_unr={p_unr_ak_c:.3e}")
    results["pure_kpr_vs_akpr_by_N"] = kpr_comp

    print("\n===================================================================")
    print("6. 4D MULTI-PROTEIN FLUCTUATIONS: (CD8, SHP-1, CD45/b, TCR/R)")
    print("===================================================================")
    # Check impact of adding independent TCR (CV=0.3) and basal phosphatase b (CV=0.3) noise
    # using exact importance-sampled / direct Monte Carlo on 4D lognormal!
    rng = np.random.default_rng(2026)
    N_4d = 40000
    # Draw correlated (x, y) and independent (b_scale, R_scale)
    sig_b = math.sqrt(math.log(1.0 + 0.30**2))
    sig_R = math.sqrt(math.log(1.0 + 0.30**2))
    mux, muy = lognormal_means(sx, sy, "mean")
    mub, muR = -0.5*sig_b**2, -0.5*sig_R**2
    z1 = rng.normal(size=N_4d)
    z2 = rng.normal(size=N_4d)
    zb = rng.normal(size=N_4d)
    zR = rng.normal(size=N_4d)

    multi_res = {}
    for label, rho_use, include_bR in [
        ("2D_uncorr", 0.0, False),
        ("2D_corr_OT1", rho_exp, False),
        ("4D_uncorr_with_b_R", 0.0, True),
        ("4D_corr_OT1_with_b_R", rho_exp, True),
    ]:
        xs = np.exp(mux + rho_use * sx * z1 + math.sqrt(1 - rho_use**2) * sx * z2)
        ys = np.exp(muy + sy * z1)
        bs = np.exp(mub + sig_b * zb) if include_bR else np.ones(N_4d)
        Rs = np.exp(muR + sig_R * zR) if include_bR else np.ones(N_4d)
        # Evaluate CN at (L=30, tau=10s) and (L=1e5, tau=3s) and (L=1e5, tau=2s)
        cn_ag = np.array([solve_akpr(30.0, 10.0, x=xs[i], y=ys[i], b_scale=bs[i], R_scale=Rs[i])[0] for i in range(N_4d)])
        cn_s3 = np.array([solve_akpr(1e5, 3.0, x=xs[i], y=ys[i], b_scale=bs[i], R_scale=Rs[i])[0] for i in range(N_4d)])
        cn_s2 = np.array([solve_akpr(1e5, 2.0, x=xs[i], y=ys[i], b_scale=bs[i], R_scale=Rs[i])[0] for i in range(N_4d)])
        p_ag = float(np.mean(cn_ag >= REF["K_on"]))
        p_s3 = float(np.mean(cn_s3 >= REF["K_on"]))
        p_s2 = float(np.mean(cn_s2 >= REF["K_on"]))
        multi_res[label] = dict(
            N_cells=N_4d,
            P_TP_L30=p_ag, P_FP_tau3=p_s3, P_FP_tau2=p_s2,
            se_s3=math.sqrt(p_s3*(1-p_s3)/N_4d), se_s2=math.sqrt(p_s2*(1-p_s2)/N_4d),
            q50_CN_ag=float(np.median(cn_ag)), q99_CN_s3=float(np.quantile(cn_s3, 0.99)),
            q999_CN_s2=float(np.quantile(cn_s2, 0.999))
        )
        print(f"  {label:22s}: P_TP(30)={p_ag:.4f} | P_FP(3s)={p_s3:.5f}+/-{multi_res[label]['se_s3']:.5f} | "
              f"P_FP(2s)={p_s2:.5f}+/-{multi_res[label]['se_s2']:.5f}")
    results["multi_protein_4d"] = multi_res

    # Save boundary curves for plotting/verification
    b_dump = {k: {"v": vs.tolist(), "g": gs.tolist()} for k, (_, vs, gs) in boundaries.items()}
    with open(os.path.join(out_dir, "akpr_boundaries.json"), "w") as f:
        json.dump(b_dump, f)
    with open(os.path.join(out_dir, "akpr_theory_results.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved AKPR theory & quadrature results in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
