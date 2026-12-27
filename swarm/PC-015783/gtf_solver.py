#!/usr/bin/env python3
"""
1D Lagrangian Gravothermal Fluid (GTF) solver for spherical SIDM halos.

Implements Equations (14)-(22) and (27) of van den Bosch & Tokayer (2026,
arXiv:2610.28890), extending the standard Balberg et al. (2002) harmonic
conductivity scheme (alpha=1.0, beta=0.75) to the generalized conductivity
interpolation

    kappa = [kappa_SMFP^(-alpha) + kappa_LMFP^(-alpha)]^(-1/alpha)

with (alpha, beta) = (0.5, 0.90), plus:
  - arbitrary tidal truncation (smooth taper (1 + r/r_t)^(-5) or hard/energy
    truncation at M_tot / M_vir), and
  - an optional static Hernquist baryonic potential Phi_b(r) = -G M_b / (r + r_H)
    for comparison with BaryonicPSIDM (Yang et al. 2026, arXiv:2611.27249).

Code units: G = 1, r_s = 1, rho_s = 1, so:
    M_s = 4 pi,  v_s = sqrt(4 pi),  sigma_s = 1/(rho_s r_s) = 1,
    t_core = r_s / v_s = 1/sqrt(4 pi),
    a = 4 / sqrt(pi),  b = 25 sqrt(pi) / 32,
    t_0 = 1 / (a * sigma_tilde * sqrt(4 pi)) = 1 / (8 * sigma_tilde).
"""

from __future__ import annotations

import math
import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import cumulative_trapezoid, quad

# Hard-sphere scattering constants (Balberg+2002; Reif 1965; 2610.28890 Eq. 3, 18)
A_COEFF = 4.0 / math.sqrt(math.pi)
B_COEFF = 25.0 * math.sqrt(math.pi) / 32.0
FOUR_PI = 4.0 * math.pi
V_S = math.sqrt(FOUR_PI)
T_CORE = 1.0 / V_S


def nfw_mass(r: np.ndarray | float) -> np.ndarray | float:
    return FOUR_PI * (np.log1p(r) - r / (1.0 + r))


def nfw_rho(r: np.ndarray) -> np.ndarray:
    return 1.0 / (r * (1.0 + r) ** 2)


def tnfw_rho(r: np.ndarray, rt: float | None, p: float = 5.0) -> np.ndarray:
    """NFW profile optionally tapered by (1 + r/rt)^(-p) as in 2610.31881."""
    base = nfw_rho(r)
    if rt is None or not np.isfinite(rt):
        return base
    return base * (1.0 + r / rt) ** (-p)


def hernquist_mass(r: np.ndarray, Mb: float, rH: float) -> np.ndarray:
    if Mb <= 0.0:
        return np.zeros_like(r)
    return Mb * (r / (r + rH)) ** 2


def hernquist_phi(r: np.ndarray, Mb: float, rH: float) -> np.ndarray:
    if Mb <= 0.0:
        return np.zeros_like(r)
    return -Mb / (r + rH)


def solve_initial_jeans(
    r_edges: np.ndarray,
    rt: float | None = None,
    taper_power: float = 5.0,
    Mb: float = 0.0,
    rH: float = 0.1,
    rho_override: callable | None = None,
    rmax_jeans: float = 5000.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Build initial Lagrangian shell edges, enclosed DM masses, densities, and
    isotropic 1D velocity dispersions v_i (from exact spherical Jeans integral).

    Returns (r_edges, M_edges, rho_c, v_c).
    """
    r_c = 0.5 * (r_edges[:-1] + r_edges[1:])
    # Compute exact shell masses by high-order log-spaced quadrature once
    r_min_pos = r_edges[1] if r_edges[0] <= 0.0 else r_edges[0]
    r_fine = np.geomspace(min(r_min_pos * 0.01, 1e-7), max(rmax_jeans, r_edges[-1] * 25.0), 40000)
    if rho_override is None:
        rho_fine = tnfw_rho(r_fine, rt, taper_power)
    else:
        rho_fine = rho_override(r_fine)
    M_fine = np.concatenate([[0.0], cumulative_trapezoid(FOUR_PI * r_fine**2 * rho_fine, r_fine)])
    # Add inner analytic cusp mass M(<r_fine[0]) ~ 2 pi r^2 (rho ~ 1/r for NFW)
    M_inner0 = FOUR_PI * (0.5 * r_fine[0] ** 2) if rho_override is None else (FOUR_PI / 3.0) * rho_fine[0] * r_fine[0] ** 3
    M_fine = M_fine + M_inner0

    M_edges = np.interp(r_edges, r_fine, M_fine)
    if r_edges[0] == 0.0:
        M_edges[0] = 0.0
    M_dm_fine = M_fine
    M_tot_fine = M_dm_fine + hernquist_mass(r_fine, Mb, rH)

    # Exact isotropic Jeans pressure: P(r) = int_r^infty G M_tot(r') rho_DM(r') / r'^2 dr'
    integrand = M_tot_fine * rho_fine / (r_fine**2)
    # Integrate backward from infinity (approximate tail analytically)
    # For large r, rho ~ r^-3 (or r^-(3+p)), M_tot ~ const
    P_rev = np.concatenate([[0.0], cumulative_trapezoid(integrand[::-1], -r_fine[::-1])])
    P_fine = P_rev[::-1]
    # Add tail beyond r_fine[-1]
    if rt is None or not np.isfinite(rt):
        tail_exp = 4.0  # int r^-5 dr
    else:
        tail_exp = 4.0 + taper_power
    P_fine = P_fine + integrand[-1] * r_fine[-1] / tail_exp

    vol = (FOUR_PI / 3.0) * (r_edges[1:] ** 3 - r_edges[:-1] ** 3)
    dM = np.diff(M_edges)
    rho_c = dM / vol
    # Cell-center pressure interpolated in log space
    P_c = np.exp(np.interp(np.log(r_c), np.log(r_fine), np.log(np.maximum(P_fine, 1e-300))))
    v_c = np.sqrt(P_c / rho_c)
    return r_edges.copy(), M_edges.copy(), rho_c, v_c


def make_radius_edges(n_shells: int, r_min: float = 1e-3, r_max: float = 200.0) -> np.ndarray:
    """Logarithmic radial edges; prepend a tiny inner boundary at r_min."""
    return np.geomspace(r_min, r_max, n_shells + 1)


def conductivity_and_derivs(
    rho_f: np.ndarray,
    v2_f: np.ndarray,
    sigma_tilde: float,
    alpha: float,
    beta: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute kappa and d(kappa)/d(v2_f) at cell interfaces (faces).

    In code units (G=1, r_s=1, rho_s=1, sigma_s=1):
      kappa_SMFP = 1.5 * b * sqrt(v2) / sigma_tilde
      kappa_LMFP = 1.5 * (beta / pi^1.5) * rho * v2^(3/2) * sigma_tilde
      kappa      = (kappa_SMFP^(-alpha) + kappa_LMFP^(-alpha))^(-1/alpha)
    """
    v = np.sqrt(np.maximum(v2_f, 1e-300))
    k_smfp = 1.5 * B_COEFF * v / sigma_tilde
    k_lmfp = 1.5 * (beta / (math.pi ** 1.5)) * rho_f * v2_f * v * sigma_tilde
    if alpha == 1.0:
        inv_k = 1.0 / k_smfp + 1.0 / k_lmfp
        k = 1.0 / inv_k
        w_s = k / k_smfp
        w_l = k / k_lmfp
    else:
        # Stable log-sum evaluation for general alpha > 0
        # k^(-alpha) = k_s^(-alpha) + k_l^(-alpha)
        ratio = np.minimum(k_smfp, k_lmfp) / np.maximum(k_smfp, k_lmfp)
        k_min = np.minimum(k_smfp, k_lmfp)
        k = k_min * (1.0 + ratio ** alpha) ** (-1.0 / alpha)
        w_s = (k / k_smfp) ** alpha
        w_l = (k / k_lmfp) ** alpha
    # d ln k / d ln v2 = 0.5 * w_s + 1.5 * w_l
    dk_dv2 = k * (0.5 * w_s + 1.5 * w_l) / np.maximum(v2_f, 1e-300)
    return k, dk_dv2, w_l  # w_l ~ 1 in LMFP, ~ 0 in SMFP


def compute_luminosity(
    r_edges: np.ndarray,
    r_c: np.ndarray,
    rho_c: np.ndarray,
    v2_c: np.ndarray,
    sigma_tilde: float,
    alpha: float,
    beta: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute heat luminosity L at all interior faces j = 1..N-1 (size N+1 with
    L[0] = L[N] = 0 zero-flux boundary conditions).

    Returns (L, dL_dv2_left, dL_dv2_right, w_lmfp_faces).
    """
    N = len(rho_c)
    L = np.zeros(N + 1)
    dL_dL = np.zeros(N + 1)  # dL[j]/dv2[j-1]
    dL_dR = np.zeros(N + 1)  # dL[j]/dv2[j]
    w_lmfp = np.zeros(N + 1)

    r_f = r_edges[1:-1]
    dr = r_c[1:] - r_c[:-1]
    # Use geometric-harmonic / linear spacing weights for face rho and v2
    wl = (r_c[1:] - r_f) / dr
    wr = 1.0 - wl
    rho_f = wl * rho_c[:-1] + wr * rho_c[1:]
    v2_f = wl * v2_c[:-1] + wr * v2_c[1:]

    k_f, dk_dv2_f, w_l_f = conductivity_and_derivs(rho_f, v2_f, sigma_tilde, alpha, beta)
    dv2 = v2_c[1:] - v2_c[:-1]
    fac = FOUR_PI * (r_f ** 2) / dr
    L[1:-1] = -fac * k_f * dv2
    dL_dL[1:-1] = fac * (k_f - dk_dv2_f * wl * dv2)
    dL_dR[1:-1] = -fac * (k_f + dk_dv2_f * wr * dv2)
    w_lmfp[1:-1] = w_l_f
    return L, dL_dL, dL_dR, w_lmfp


def total_energy(
    r_edges: np.ndarray,
    dM: np.ndarray,
    M_edges: np.ndarray,
    v2_c: np.ndarray,
    Mb: float = 0.0,
    rH: float = 0.1,
) -> float:
    """Compute total energy E = K + W_self + W_ext of the shell system."""
    r_c = 0.5 * (r_edges[:-1] + r_edges[1:])
    M_mid = 0.5 * (M_edges[:-1] + M_edges[1:])
    K = float(np.sum(1.5 * dM * v2_c))
    # Gravitational self-potential energy W_self = - sum (G M_mid dM / r_c)
    W_self = -float(np.sum(M_mid * dM / r_c))
    W_ext = float(np.sum(dM * hernquist_phi(r_c, Mb, rH))) if Mb > 0.0 else 0.0
    return K + W_self + W_ext


def hydrostatic_residual(
    r_edges: np.ndarray,
    dM: np.ndarray,
    M_edges: np.ndarray,
    s_c: np.ndarray,
    Mb: float = 0.0,
    rH: float = 0.1,
) -> np.ndarray:
    """
    Discrete hydrostatic equilibrium residual at interior faces j = 1..N-1.

    Uses cell-centered pressure P_i = rho_i^(5/3) * exp(2 s_i / 3) where
    s_i = ln(v_i^3 / rho_i) is held fixed during revirialization (adiabatic!).
    """
    vol = (FOUR_PI / 3.0) * (r_edges[1:] ** 3 - r_edges[:-1] ** 3)
    rho = dM / vol
    P = (rho ** (5.0 / 3.0)) * np.exp((2.0 / 3.0) * s_c)
    r_f = r_edges[1:-1]
    r_c = 0.5 * (r_edges[:-1] + r_edges[1:])
    dr_c = r_c[1:] - r_c[:-1]
    M_tot_f = M_edges[1:-1] + hernquist_mass(r_f, Mb, rH)
    rho_f = 0.5 * (rho[:-1] + rho[1:])
    # (P_i - P_{i-1}) / (r_{c,i} - r_{c,i-1}) + G M_tot(r_f) rho_f / r_f^2 = 0
    return (P[1:] - P[:-1]) + (M_tot_f * rho_f / (r_f ** 2)) * dr_c


def revirialize(
    r_edges: np.ndarray,
    dM: np.ndarray,
    M_edges: np.ndarray,
    s_c: np.ndarray,
    Mb: float = 0.0,
    rH: float = 0.1,
    tol: float = 1e-11,
    max_iter: int = 25,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Restore exact discrete hydrostatic equilibrium via damped Newton-Raphson
    on the interior shell edge radii r_edges[1:-1] with fixed specific entropy
    s_i = ln(v_i^3 / rho_i). Outer boundary r_edges[-1] is fixed (or free;
    here fixed large r_max = 200 r_s) and inner edge r_edges[0] is updated by
    the same fractional shift as r_edges[1] so shell 0 keeps constant shape
    without crossing zero. Wait: keeping r_edges[0] = 0 works best in mass
    coordinates, or keeping r_edges[0] fixed small. Let's check: with
    r_edges[0] fixed small (e.g. 5e-4 r_s), rho_0 increases smoothly up to
    10^10 rho_s as r_1 -> r_0! Better: let r_edges[0] = f_0 * r_edges[1]
    with fixed tiny ratio f_0 (e.g. 0.05) OR r_edges[0] = 0 (exact ball!).
    Setting r_edges[0] = 0 makes shell 0 a solid central sphere of mass dM[0],
    with NO artificial inner wall! Let's support r_edges[0] = 0 cleanly.
    """
    N = len(dM)
    r = r_edges.copy()
    is_ball = (r[0] == 0.0)
    # Work in log(r_edges[1:-1]) for positivity!
    x = np.log(r[1:-1])

    def eval_res_and_P(xv: np.ndarray):
        rr = r.copy()
        rr[1:-1] = np.exp(xv)
        vol = (FOUR_PI / 3.0) * (rr[1:] ** 3 - rr[:-1] ** 3)
        rho = dM / vol
        P = (rho ** (5.0 / 3.0)) * np.exp((2.0 / 3.0) * s_c)
        r_f = rr[1:-1]
        r_c = 0.5 * (rr[:-1] + rr[1:])
        dr_c = r_c[1:] - r_c[:-1]
        M_tot_f = M_edges[1:-1] + hernquist_mass(r_f, Mb, rH)
        rho_f = 0.5 * (rho[:-1] + rho[1:])
        # Alternative mass-conservative Lynden-Bell & Eggleton form:
        # dP / dM = - G M_tot / (4 pi r^4) -> P_i - P_{i-1} = - (M_tot_f / (4 pi r_f^4)) * 0.5*(dM_{i-1} + dM_i)
        dM_f = 0.5 * (dM[:-1] + dM[1:])
        grav = (M_tot_f * dM_f) / (FOUR_PI * (r_f ** 4))
        res = (P[1:] - P[:-1]) + grav
        scale = np.maximum(np.maximum(P[:-1], P[1:]), grav)
        return res, scale, rho, P, rr

    # Actually let's use exact analytic Jacobian for the Lagrangian form
    # res_j = P[j+1] - P[j] + M_tot_f[j]*dM_f[j] / (4 pi r[j+1]^4), j = 0..N-2
    # where P[i] = C_i * vol[i]^(-5/3), vol[i] = (4pi/3)*(r[i+1]^3 - r[i]^3).
    # Notice P[j+1] depends on r[j+1], r[j+2]; P[j] depends on r[j], r[j+1]!
    # That is strictly TRIDIAGONAL! Fast O(N) exact Newton!
    C = np.exp((2.0 / 3.0) * s_c)
    dM_f = 0.5 * (dM[:-1] + dM[1:])
    M_f_dm = M_edges[1:-1]
    ab = np.zeros((3, N - 1))

    for it in range(max_iter):
        rr = r.copy()
        rr[1:-1] = np.exp(x)
        r3 = rr ** 3
        vol = (FOUR_PI / 3.0) * (r3[1:] - r3[:-1])
        rho = dM / vol
        P = C * (rho ** (5.0 / 3.0))
        r_f = rr[1:-1]
        M_tot_f = M_f_dm + hernquist_mass(r_f, Mb, rH)
        grav = (M_tot_f * dM_f) / (FOUR_PI * (r_f ** 4))
        res = (P[1:] - P[:-1]) + grav
        scale = np.maximum(np.maximum(P[:-1], P[1:]), grav)
        max_rel = float(np.max(np.abs(res) / scale))
        if max_rel < tol:
            v2 = P / rho
            return rr, rho, v2

        # Derivatives wrt x_k = ln(r_{k+1}), so d(r_m^3)/dx_k = 3 r_m^3 if m = k+1
        # dP_i / d(vol_i) = -(5/3) P_i / vol_i
        # d(vol_i)/d(r_{i+1}) * r_{i+1} = 4 pi r_{i+1}^3
        # d(vol_i)/d(r_i) * r_i = -4 pi r_i^3
        dP_dvol = -(5.0 / 3.0) * P / vol
        dP_dx_hi = dP_dvol * (FOUR_PI * r3[1:])   # dP[i] / d ln(r[i+1])
        dP_dx_lo = -dP_dvol * (FOUR_PI * r3[:-1])  # dP[i] / d ln(r[i])

        # d(grav[j]) / d ln(r_f[j])
        if Mb > 0.0:
            dMb_dlnr = Mb * (2.0 * r_f**2 * rH) / ((r_f + rH) ** 3)
            dgrav_dx = -4.0 * grav + (dMb_dlnr * dM_f) / (FOUR_PI * (r_f ** 4))
        else:
            dgrav_dx = -4.0 * grav

        # Jacobian J[j, k] for j = 0..N-2 (corresponding to face j+1):
        # k = j-1 (r[j]):   -dP[j]/d ln(r[j])     = -dP_dx_lo[j]
        # k = j   (r[j+1]): dP[j+1]/d ln(r[j+1]) - dP[j]/d ln(r[j+1]) + dgrav_dx[j]
        #                 = dP_dx_lo[j+1] - dP_dx_hi[j] + dgrav_dx[j]
        # k = j+1 (r[j+2]): dP[j+1]/d ln(r[j+2])  = dP_dx_hi[j+1]
        diag = dP_dx_lo[1:] - dP_dx_hi[:-1] + dgrav_dx
        upper = dP_dx_hi[1:-1]  # J[j, j+1] for j=0..N-3
        lower = -dP_dx_lo[1:-1]  # J[j, j-1] for j=1..N-2

        ab[0, 0] = 0.0
        ab[0, 1:] = upper
        ab[1, :] = diag
        ab[2, :-1] = lower
        ab[2, -1] = 0.0

        dx = solve_banded((1, 1), ab, -res)
        # Backtracking line search to guarantee monotonicity r[k] < r[k+1] and residual drop
        step = 1.0
        dx_max = float(np.max(np.abs(dx)))
        if dx_max > 0.3:
            step = 0.3 / dx_max
        while step > 1e-4:
            x_try = x + step * dx
            if np.all(np.diff(x_try) > 1e-10) and x_try[-1] < np.log(r[-1]) - 1e-10:
                if (not is_ball) and x_try[0] <= np.log(r[0]) + 1e-10:
                    step *= 0.5
                    continue
                rr_t = r.copy()
                rr_t[1:-1] = np.exp(x_try)
                vol_t = (FOUR_PI / 3.0) * (rr_t[1:] ** 3 - rr_t[:-1] ** 3)
                rho_t = dM / vol_t
                P_t = C * (rho_t ** (5.0 / 3.0))
                rf_t = rr_t[1:-1]
                Mt_t = M_f_dm + hernquist_mass(rf_t, Mb, rH)
                gr_t = (Mt_t * dM_f) / (FOUR_PI * (rf_t ** 4))
                res_t = (P_t[1:] - P_t[:-1]) + gr_t
                sc_t = np.maximum(np.maximum(P_t[:-1], P_t[1:]), gr_t)
                if float(np.max(np.abs(res_t) / sc_t)) < max_rel * 1.05:
                    x = x_try
                    break
            step *= 0.5
        else:
            x = x + step * dx

    rr = r.copy()
    rr[1:-1] = np.exp(x)
    vol = (FOUR_PI / 3.0) * (rr[1:] ** 3 - rr[:-1] ** 3)
    rho = dM / vol
    P = C * (rho ** (5.0 / 3.0))
    return rr, rho, P / rho


def mean_density_within_mass(
    r_edges: np.ndarray,
    M_edges: np.ndarray,
    M_target: float,
) -> float:
    """
    Mean density inside the sphere enclosing DM mass M_target, matching the
    SphDSMC central-density estimator (n_inner * m_p) / (4/3 pi r(M_target)^3).
    Uses exact shell-volume interpolation inside the shell containing M_target.
    """
    k = int(np.searchsorted(M_edges, M_target, side="right")) - 1
    k = max(0, min(k, len(M_edges) - 2))
    dM_k = M_edges[k + 1] - M_edges[k]
    frac = (M_target - M_edges[k]) / dM_k if dM_k > 0.0 else 0.0
    frac = max(0.0, min(1.0, float(frac)))
    r3 = (r_edges[k] ** 3) + frac * ((r_edges[k + 1] ** 3) - (r_edges[k] ** 3))
    return float(M_target / max((FOUR_PI / 3.0) * r3, 1e-300))


def run_gtf(
    sigma_tilde: float,
    alpha: float = 0.5,
    beta: float = 0.90,
    n_shells: int = 300,
    r_min: float = 5e-4,
    r_max: float = 200.0,
    rt: float | None = None,
    taper_power: float = 5.0,
    Mb: float = 0.0,
    rH: float = 0.1,
    eps_u: float = 1e-3,
    target_rhoc: float = 1e6,
    max_t0: float = 2000.0,
    max_steps: int = 500000,
    save_rhoc_targets: list[float] | None = None,
    save_tau_targets: list[float] | None = None,
    tau_t0_norm: float | None = None,
    use_ball_origin: bool = True,
    rho_override: callable | None = None,
    rho_mass_targets: dict[str, float] | None = None,
) -> dict:
    """
    Integrate the 1D GTF equations until central density rho_c >= target_rhoc
    or t/t_0 >= max_t0.
    """
    t0 = 1.0 / (A_COEFF * sigma_tilde * V_S)
    r_edges = make_radius_edges(n_shells, r_min, r_max)
    if use_ball_origin:
        r_edges[0] = 0.0
    r_edges, M_edges, rho_c, v_c = solve_initial_jeans(
        r_edges, rt=rt, taper_power=taper_power, Mb=Mb, rH=rH, rho_override=rho_override
    )
    dM = np.diff(M_edges)
    # Initial exact revirialization onto the discrete Lagrangian hydrostatic eq.
    s_c = np.log((v_c ** 3) / rho_c)
    r_edges, rho_c, v2_c = revirialize(r_edges, dM, M_edges, s_c, Mb=Mb, rH=rH)
    r_c = 0.5 * (r_edges[:-1] + r_edges[1:])
    E0 = total_energy(r_edges, dM, M_edges, v2_c, Mb=Mb, rH=rH)

    # Track milestones t_n when rho_c = 10^n
    n_targets = list(range(1, 19))
    tn_t0 = {}
    rho_c_min = float(rho_c[0])
    t_min_core = 0.0
    t_max_core = 0.0

    # Snapshots
    if save_rhoc_targets is None:
        save_rhoc_targets = [1e1, 1e2, 3e2, 1e3, 1e4, 1e6]
    save_rhoc_targets = sorted(save_rhoc_targets)
    saved_rhoc = {}

    if save_tau_targets is None:
        save_tau_targets = []
    save_tau_targets = sorted(save_tau_targets)
    saved_tau = {}
    tau_norm = tau_t0_norm if tau_t0_norm is not None else (380.648 if alpha == 0.5 else 451.35)

    # Save initial snapshot
    def make_snap(t_val, extra=None):
        rc_val = _core_radius(r_c, rho_c)
        d = {
            "t_t0": t_val / t0,
            "t_code": t_val,
            "rho0": float(rho_c[0]),
            "r_core": float(rc_val),
            "v_core": float(np.sqrt(v2_c[0])),
            "r_edges": r_edges.copy(),
            "r_c": r_c.copy(),
            "M_edges": M_edges.copy(),
            "rho": rho_c.copy(),
            "v": np.sqrt(v2_c).copy(),
        }
        if extra:
            d.update(extra)
        return d

    snap_init = make_snap(0.0)
    snap_min_core = make_snap(0.0)

    # Optional enclosed-mass mean-density tracking (matches SphDSMC innermost-n_inner mean)
    rho_mass_targets = rho_mass_targets or {}
    rho_mass_min = {k: mean_density_within_mass(r_edges, M_edges, M_tgt) for k, M_tgt in rho_mass_targets.items()}
    t_mass_min = {k: 0.0 for k in rho_mass_targets}
    rho_mass_prev = dict(rho_mass_min)
    tn_mass_t0 = {k: {} for k in rho_mass_targets}
    saved_rhoc_mass = {k: {} for k in rho_mass_targets}

    # History (subsampled)
    hist_t0 = [0.0]
    hist_rho0 = [float(rho_c[0])]
    hist_rc = [float(_core_radius(r_c, rho_c))]
    hist_vc = [float(np.sqrt(v2_c[0]))]
    hist_dE = [0.0]
    hist_wlmfp = []

    t = 0.0
    dt = 1e-4 * t0
    ab = np.zeros((3, n_shells))
    next_rhoc_idx = 0
    next_tau_idx = 0
    max_abs_dE = 0.0
    reached_collapse = False

    for step in range(1, max_steps + 1):
        # Compute L and Jacobian at current state
        r_c = 0.5 * (r_edges[:-1] + r_edges[1:])
        L, dL_dL, dL_dR, w_l_faces = compute_luminosity(r_edges, r_c, rho_c, v2_c, sigma_tilde, alpha, beta)
        # First law at fixed rho: du_i/dt = 1.5 * dv2_i/dt = -(L_{i+1} - L_i) / dM_i
        # Implicit backward Euler for v2:
        # (1.5 * dM_i / dt) dv2_i + (L_{i+1} - L_i) + (dL_{i+1}/dv2_i - dL_i/dv2_i) dv2_i
        #   + (dL_{i+1}/dv2_{i+1}) dv2_{i+1} - (dL_i/dv2_{i-1}) dv2_{i-1} = 0
        # Wait: rhs = -(L_{i+1} - L_i). Check sign!
        # L[j] = -fac * k * (v2[j] - v2[j-1]).
        # So dL[j]/dv2[j-1] = +fac*k > 0, dL[j]/dv2[j] = -fac*k < 0.
        # In (1.5 dM_i / dt) dv2_i + (dL[i+1] - dL[i]) = -(L[i+1] - L[i]):
        # diagonal: 1.5 dM_i / dt + dL_dL[i+1] - dL_dR[i]   (> 0!)
        # upper (i, i+1): +dL_dR[i+1]                        (< 0!)
        # lower (i, i-1): -dL_dL[i]                          (< 0!)
        # Solve with adaptive dt so max(|dv2| / v2) <= eps_u (Eq. 22 of 2610.28890)
        rhs = -(L[1:] - L[:-1])
        # Initial dt guess from explicit rate if very first step
        if step == 1:
            rate = np.abs(rhs) / (1.5 * dM * np.maximum(v2_c, 1e-300))
            rmax = float(np.max(rate))
            if rmax > 0:
                dt = 0.5 * eps_u / rmax

        accepted = False
        dv2 = None
        max_du = 0.0
        for _ in range(12):
            diag = 1.5 * dM / dt + dL_dL[1:] - dL_dR[:-1]
            upper = dL_dR[1:-1]
            lower = -dL_dL[1:-1]
            ab[0, 0] = 0.0
            ab[0, 1:] = upper
            ab[1, :] = diag
            ab[2, :-1] = lower
            ab[2, -1] = 0.0
            dv2 = solve_banded((1, 1), ab, rhs)
            max_du = float(np.max(np.abs(dv2) / v2_c))
            if max_du <= 1.25 * eps_u and np.all(v2_c + dv2 > 0.0):
                accepted = True
                break
            dt *= min(0.5, 0.8 * eps_u / max(max_du, 1e-30))

        if not accepted:
            dt = max(dt, 1e-18 * t0)

        t_prev = t
        rho0_prev = float(rho_c[0])
        v2_new = v2_c + dv2
        # Update entropy s_i = ln(v^3 / rho) at fixed rho during conduction step
        s_c = np.log((v2_new ** 1.5) / rho_c)
        # Revirialize at constant s_c
        r_edges, rho_c, v2_c = revirialize(r_edges, dM, M_edges, s_c, Mb=Mb, rH=rH)
        t = t_prev + dt
        r_c = 0.5 * (r_edges[:-1] + r_edges[1:])
        rho0_now = float(rho_c[0])
        t_t0_now = t / t0

        # Track minimal central density (maximal core)
        if rho0_now < rho_c_min:
            rho_c_min = rho0_now
            t_min_core = t_t0_now
            snap_min_core = make_snap(t)

        # Record milestones t_n when rho_c crosses 10^n (only during collapse, rho0 growing)
        for n in n_targets:
            thr = 10.0 ** n
            if n not in tn_t0 and rho0_prev < thr <= rho0_now and t_t0_now > t_min_core:
                frac = (math.log10(thr) - math.log10(rho0_prev)) / max(math.log10(rho0_now) - math.log10(rho0_prev), 1e-30)
                tn_t0[n] = (t_prev + frac * dt) / t0

        # Save rho_c snapshots (only after reaching minimum core density!).
        # Check each target independently so runs with rho0_min > min(targets)
        # still capture all higher milestones (e.g. 100, 300, 1000, 10000).
        for thr in save_rhoc_targets:
            if thr not in saved_rhoc and rho0_prev < thr <= rho0_now and t_t0_now > t_min_core:
                saved_rhoc[thr] = make_snap(t, {"target_rhoc": thr})

        # Track enclosed-mass mean-density milestones and snapshots (if requested)
        for mk, M_tgt in rho_mass_targets.items():
            rm_now = mean_density_within_mass(r_edges, M_edges, M_tgt)
            if rm_now < rho_mass_min[mk]:
                rho_mass_min[mk] = rm_now
                t_mass_min[mk] = t_t0_now
            for n in n_targets:
                thr = 10.0 ** n
                if n not in tn_mass_t0[mk] and rho_mass_prev[mk] < thr <= rm_now and t_t0_now > t_mass_min[mk]:
                    frac = (math.log10(thr) - math.log10(rho_mass_prev[mk])) / max(
                        math.log10(rm_now) - math.log10(rho_mass_prev[mk]), 1e-30
                    )
                    tn_mass_t0[mk][n] = (t_prev + frac * dt) / t0
            for thr in save_rhoc_targets:
                if thr not in saved_rhoc_mass[mk] and rho_mass_prev[mk] < thr <= rm_now and t_t0_now > t_mass_min[mk]:
                    saved_rhoc_mass[mk][thr] = make_snap(
                        t, {"target_rhoc": thr, "rho_bar_M": rm_now, "M_core": M_tgt}
                    )
            rho_mass_prev[mk] = rm_now

        # Save tau snapshots
        tau_now = t_t0_now / tau_norm
        while next_tau_idx < len(save_tau_targets):
            ttgt = save_tau_targets[next_tau_idx]
            if tau_now >= ttgt:
                saved_tau[ttgt] = make_snap(t, {"tau": tau_now, "target_tau": ttgt})
                next_tau_idx += 1
            else:
                break

        # History & energy check every 20 steps or at end
        if step % 20 == 0 or rho0_now >= target_rhoc or t_t0_now >= max_t0:
            E = total_energy(r_edges, dM, M_edges, v2_c, Mb=Mb, rH=rH)
            dE = (E - E0) / abs(E0)
            if abs(dE) > max_abs_dE:
                max_abs_dE = abs(dE)
            hist_t0.append(t_t0_now)
            hist_rho0.append(rho0_now)
            hist_rc.append(float(_core_radius(r_c, rho_c)))
            hist_vc.append(float(np.sqrt(v2_c[0])))
            hist_dE.append(dE)
            hist_wlmfp.append(float(w_l_faces[1]))

        # Adaptive dt growth
        if max_du > 0:
            dt = dt * min(1.5, max(0.5, 0.9 * eps_u / max_du))

        mass_done = all(
            (3 in tn_mass_t0[mk]) for mk in rho_mass_targets
        ) if (rho_mass_targets and target_rhoc >= 1e3) else True
        if rho0_now >= target_rhoc and t_t0_now > t_min_core and mass_done:
            reached_collapse = True
            break
        if t_t0_now >= max_t0:
            break

    snap_final = make_snap(t)
    return {
        "sigma_tilde": sigma_tilde,
        "alpha": alpha,
        "beta": beta,
        "n_shells": n_shells,
        "r_min": r_min,
        "r_max": r_max,
        "rt": rt if (rt is not None and np.isfinite(rt)) else None,
        "Mb": Mb,
        "rH": rH,
        "eps_u": eps_u,
        "t0_code": t0,
        "steps": step,
        "reached_collapse": reached_collapse,
        "t_end_t0": t / t0,
        "rho0_min": rho_c_min,
        "t_max_core_t0": t_min_core,
        "tn_t0": tn_t0,
        "rho_mass_min": rho_mass_min,
        "t_mass_min_t0": t_mass_min,
        "tn_mass_t0": tn_mass_t0,
        "max_abs_dE_E0": max_abs_dE,
        "snap_init": snap_init,
        "snap_min_core": snap_min_core,
        "snap_final": snap_final,
        "saved_rhoc": saved_rhoc,
        "saved_rhoc_mass": saved_rhoc_mass,
        "saved_tau": saved_tau,
        "hist_t0": np.array(hist_t0),
        "hist_rho0": np.array(hist_rho0),
        "hist_rc": np.array(hist_rc),
        "hist_vc": np.array(hist_vc),
        "hist_dE": np.array(hist_dE),
        "hist_wlmfp": np.array(hist_wlmfp),
    }


def _core_radius(r_c: np.ndarray, rho_c: np.ndarray) -> float:
    half = 0.5 * rho_c[0]
    idx = np.searchsorted(-rho_c, -half)
    if idx <= 0:
        return float(r_c[0])
    if idx >= len(r_c):
        return float(r_c[-1])
    # log-linear interpolation
    lr0, lr1 = math.log(r_c[idx - 1]), math.log(r_c[idx])
    ld0, ld1 = math.log(rho_c[idx - 1]), math.log(rho_c[idx])
    lh = math.log(half)
    frac = (lh - ld0) / (ld1 - ld0) if ld1 != ld0 else 0.5
    return math.exp(lr0 + frac * (lr1 - lr0))


def vdbt26_tn_t0(sigma_tilde: float, n: float = 3.0) -> float:
    """
    Fitting function of van den Bosch & Tokayer (2026, arXiv:2610.28890),
    Eq. (28)-(29) and Table 2. Valid for n >= 3 and M_tot/M_vir >= 2.
    """
    a0 = 380.648
    params = [
        (-1.07694, 0.00595, 0.00111, 1.07645),
        (-3.93730, 1.67739, 0.08505, 2.03409),
        (-4.06945, 0.24146, 1.11046, 2.00711),
    ]
    u = math.log(n / 3.0)
    s = 0.0
    for ak, bk, ck, pk in params:
        Ak = math.exp(ak + bk * u + ck * u * u)
        s += Ak * (sigma_tilde ** pk)
    return a0 * (1.0 + s)


if __name__ == "__main__":
    import time
    for name, alpha, beta in [("Harmonic (1.0, 0.75)", 1.0, 0.75), ("Harmonic (1.0, 0.90)", 1.0, 0.90), ("vdbT26 (0.5, 0.90)", 0.5, 0.90)]:
        print(f"\n=== {name} ===")
        for st in [0.01, 0.1, 1.0, 5.0]:
            t_start = time.time()
            res = run_gtf(st, alpha=alpha, beta=beta, n_shells=250, r_min=5e-4, r_max=200.0, eps_u=1e-3, target_rhoc=1e4, max_t0=1500.0)
            dt_s = time.time() - t_start
            t3 = res["tn_t0"].get(3, float("nan"))
            t4 = res["tn_t0"].get(4, float("nan"))
            fit3 = vdbt26_tn_t0(st, 3.0)
            print(f"  sigma~={st:5.2f}  t3/t0={t3:7.2f} (fit={fit3:7.2f})  t4/t0={t4:7.2f}  rho0_min={res['rho0_min']:.3f}  t_mc/t0={res['t_max_core_t0']:6.2f}  |dE/E|={res['max_abs_dE_E0']:.2e}  steps={res['steps']}  {dt_s:.2f}s")
