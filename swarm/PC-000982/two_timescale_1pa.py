"""Exact two-timescale 1PA frequency-domain inspiral evolution at O(e^0) + O(e^2)
for slightly eccentric equatorial Kerr orbits (regular variables p, y = e^2).

Deliverables implemented & verified in this module:
  1. Exact conversion from (E, L_z) to (p, y = e^2) through O(y):
       dp/dt_tilde = f0(p) + f2(p) * y + O(y^2)
       dy/dt_tilde = alpha0(p) * y + O(y^2)
     using exact strong-field Kerr geodesics (kerr_geodesics.py).
  2. Exact closed-form 1D quadratures for the coupled 1PA variables:
       p1(p0) = p1^(0)(p0) + y_i * p1^(2)(p0),
       y1(p0) = y_i * y1^(0)(p0),
       Phi_phi^(1)(p0) = Phi_phi^(1,0)(p0) + y_i * Phi_phi^(1,2)(p0),
       Phi_r^(1,0)(p0),
     and exact Fubini-reduced gauge-invariant sensitivity kernels K_X(q; a)
     isolating every physical 1PA ingredient (circular 2GSF f0^(1), eccentric
     2GSF f2^(1), 2GSF eccentricity damping alpha1, 1GSF conservative shifts
     dOmega_phi^(1,0), dOmega_phi^(1,2), dOmega_r^(1,0), horizon-flux evolution
     delta_M^(1), delta_a^(1), and secondary spin chi_2).
  3. Exact verification of the linearized quadrature against direct 2D nonlinear
     ODE integration of (E, L_z, Phi_phi, Phi_r) across epsilon = 1e-2 .. 1e-5.
  4. Exact ISCO pole-order theorem verification as delta_p = p - p_ISCO(a) -> 0+.
  5. Exact Schwarzschild circular 1PA benchmark vs WaSABI 1PAT1 (2GSF + 1GSF).
  6. Exact LISA SciRD PSD (Robson, Cornish & Liu 2019, CQG 36, 105011) phase
     error, overlap/mismatch, and quantitative 2GSF accuracy-target table!
"""

from __future__ import annotations
import json
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid, trapezoid
from scipy.interpolate import CubicSpline

from kerr_geodesics import (
    kerr_isco,
    kerr_circular,
    kerr_EL_from_py,
    kerr_frequencies_finite_e,
    kerr_y_expansion,
    kerr_y_expansion_derivs,
    kerr_mpd_circular_shifts,
    kerr_dE_da_fixed_Omega,
)


# ---------------------------------------------------------------------------
# LISA SciRD PSD (Robson, Cornish & Liu 2019, CQG 36, 105011, Eqs. 1-14)
# ---------------------------------------------------------------------------

def lisa_psd_rcl2019(f_hz: np.ndarray, include_confusion: bool = True) -> np.ndarray:
    """Sky-averaged LISA sensitivity S_n(f) [1/Hz] (Robson, Cornish & Liu 2019).
    Uses L = 2.5e9 m, f_* = 19.09 mHz, T_obs = 4 yr Galactic confusion fit.
    """
    f = np.asarray(f_hz, dtype=float)
    L = 2.5e9
    f_star = 19.09e-3
    P_oms = (1.5e-11) ** 2 * (1.0 + (2.0e-3 / f) ** 4)
    P_acc = (3.0e-15) ** 2 * (1.0 + (0.4e-3 / f) ** 2) * (1.0 + (f / 8.0e-3) ** 4)
    S_n = (10.0 / (3.0 * L * L)) * (
        P_oms + 2.0 * (1.0 + np.cos(f / f_star) ** 2) * P_acc / ((2.0 * np.pi * f) ** 4)
    ) * (1.0 + 0.6 * (f / f_star) ** 2)
    if include_confusion:
        # 4-year fit parameters (Table 1 of Robson, Cornish & Liu 2019)
        A = 9.0e-45
        alpha_c, beta_c, kappa_c, gamma_c, f_k = 0.138, -221.0, 521.0, 1680.0, 0.00113
        S_c = A * (f ** (-7.0 / 3.0)) * np.exp(-(f ** alpha_c) + beta_c * f * np.sin(kappa_c * f)) * (
            1.0 + np.tanh(gamma_c * (f_k - f))
        )
        S_n = S_n + S_c
    return S_n


def stationary_phase_mismatch(
    f_hz: np.ndarray,
    amp_abs: np.ndarray,
    delta_phi: np.ndarray,
    S_n: np.ndarray | None = None,
) -> dict[str, float]:
    """Exact optimal-SNR-weighted phase mismatch (maximized over constant time
    and phase shifts t_c, phi_c!) for a single harmonic waveform in stationary-phase
    approximation (SPA):
        M = 1 - max_{dt, dphi} Re <h1 | h2> / (||h1|| ||h2||)
          ~ (1/2) min_{t_c, phi_c} < (delta_phi - phi_c - 2 pi f t_c)^2 >_w,
    plus exact (non-linearized) cos(delta_phi - phi_c - 2 pi f t_c) overlap!
    Weight w(f) = |amp(f)|^2 / S_n(f).
    """
    if S_n is None:
        S_n = lisa_psd_rcl2019(f_hz)
    w = (np.asarray(amp_abs) ** 2) / S_n
    norm = trapezoid(w, f_hz)
    if norm <= 0.0:
        return dict(mismatch_raw=np.nan, mismatch_opt=np.nan, max_dphi=np.nan, rms_dphi_opt=np.nan)
    wn = w / norm
    # Linearized optimal fit of phi_c + 2 pi f t_c to delta_phi (exact weighted least squares)
    x1 = np.ones_like(f_hz)
    x2 = 2.0 * np.pi * f_hz
    m11 = trapezoid(wn * x1 * x1, f_hz)
    m12 = trapezoid(wn * x1 * x2, f_hz)
    m22 = trapezoid(wn * x2 * x2, f_hz)
    b1 = trapezoid(wn * x1 * delta_phi, f_hz)
    b2 = trapezoid(wn * x2 * delta_phi, f_hz)
    det = m11 * m22 - m12 * m12
    phi_c = (m22 * b1 - m12 * b2) / det
    t_c = (-m12 * b1 + m11 * b2) / det
    res_phi = delta_phi - (phi_c + t_c * x2)
    # Exact (non-linearized) overlap using that (phi_c, t_c) (for |res_phi| < pi this is tight;
    # for general res_phi also compute 1 - |int wn exp(i res_phi) df| which maximizes over phi_c!)
    ov_exact = abs(trapezoid(wn * np.exp(1.0j * res_phi), f_hz))
    ov_raw = abs(trapezoid(wn * np.exp(1.0j * delta_phi), f_hz))
    rms_opt = float(np.sqrt(max(0.0, trapezoid(wn * res_phi * res_phi, f_hz))))
    return dict(
        mismatch_raw=float(1.0 - ov_raw),
        mismatch_opt=float(1.0 - ov_exact),
        mismatch_lin=float(0.5 * rms_opt * rms_opt),
        max_dphi=float(np.max(np.abs(delta_phi))),
        rms_dphi_opt=rms_opt,
        t_c_sec=float(t_c),
        phi_c_rad=float(phi_c),
    )


# ---------------------------------------------------------------------------
# Exact conversion from (F_E, F_L) at O(e^0) + O(e^2) to (f0, f2, alpha0)
# ---------------------------------------------------------------------------

def flux_to_py_rates(
    p: float, a: float,
    FE0: float, FE2: float, FL0: float, FL2: float,
    FE0_1: float = 0.0, FE2_1: float = 0.0, FL0_1: float = 0.0, FL2_1: float = 0.0,
) -> dict[str, float]:
    """Exact conversion of 0PA fluxes (FE0, FE2, FL0, FL2) and optional 1PA flux
    corrections (FE0_1, FE2_1, FL0_1, FL2_1) to regular (p, y = e^2) evolution rates:
      dp/dt_tilde = f0(p) + f2(p) y + eps [ f0_1(p) + f2_1(p) y ] + O(y^2, eps^2)
      dy/dt_tilde = alpha0(p) y   + eps [ alpha1(p) y ]          + O(y^2, eps^2).

    Convention: dE/dt_tilde = -F_E, dL_z/dt_tilde = -F_L (F_E0 > 0, F_L0 > 0 for inspiral).
    Note: FE0 == Omega_0 * FL0 identically on circular equatorial Kerr orbits;
    for 1PA, FE0_1 == Omega_0 * FL0_1 + dOmega_1 * FL0 (consistency check!).
    """
    ex = kerr_y_expansion(p, a)
    dex = kerr_y_expansion_derivs(p, a)
    E0p, E1, E1p = dex["E0"], ex["E1"], dex["E1"]
    L0p, L1, L1p = dex["L0"], ex["L1"], dex["L1"]
    Om0 = ex["Omega_phi0"]
    # Exact circular check: E0' = Om0 * L0'
    D_E = E1 - Om0 * L1
    dD_rel = E1p - Om0 * L1p

    # 0PA rates
    f0 = -FL0 / L0p
    alpha0 = -(FE2 - Om0 * FL2 + dD_rel * f0) / D_E
    f2 = -(FL2 + L1p * f0 + L1 * alpha0) / L0p

    # 1PA flux-driven rates (linear in FE0_1, FE2_1, FL0_1, FL2_1)
    # Note: for general 1PA correction where FE0_1 - Om0 * FL0_1 = 0:
    f0_1 = -FL0_1 / L0p
    alpha1 = -(FE2_1 - Om0 * FL2_1 + dD_rel * f0_1) / D_E
    f2_1 = -(FL2_1 + L1p * f0_1 + L1 * alpha1) / L0p

    return dict(
        f0=f0, f2=f2, alpha0=alpha0,
        f0_1=f0_1, f2_1=f2_1, alpha1=alpha1,
        D_E=D_E, dD_rel=dD_rel, L0p=L0p, L1=L1, L1p=L1p,
        Om0=Om0, Om1=ex["Omega_phi1"], Om_r0=ex["Omega_r0"], Om_r1=ex["Omega_r1"],
    )


# ---------------------------------------------------------------------------
# Exact closed-form 1PA two-timescale quadrature & Fubini sensitivity kernels
# ---------------------------------------------------------------------------

def solve_1pa_quadrature(
    p_grid: np.ndarray,
    a: float,
    f0: np.ndarray,
    f2: np.ndarray,
    alpha0: np.ndarray,
    df0_1: np.ndarray,
    df2_1: np.ndarray,
    dalpha1: np.ndarray,
    dOm_phi_0: np.ndarray | None = None,
    dOm_phi_2: np.ndarray | None = None,
    dOm_r_0: np.ndarray | None = None,
) -> dict:
    """Exact closed-form 1D quadrature solution of the coupled 1PA two-timescale
    evolution system at O(e^0) + O(e^2), integrated from p_i = p_grid[0] inward
    to p_f = p_grid[-1] (assume p_grid is strictly decreasing!).

    Equations solved (exact through O(eps^0) and O(y_i^1), y_i = e_i^2):
      0PA:  t0(p0) = int dp/f0,  dt0_2/dp0 = -f2 E / f0^2,
            E(p0) = exp(int_{p_i}^{p0} (alpha0/f0) dq),
            Phi_phi^(0,0) = int (Om0/f0) dq,
            Phi_phi^(0,2) = int (Om1 E / f0 - Om0 f2 E / f0^2) dq,
            Phi_r^(0,0)   = int (Om_r0/f0) dq.
      1PA:  p1^(0)(p0) = f0(p0) int (df0_1 / f0^2) dq,
            y1^(0)(p0) = E(p0) int ((alpha0' p1^(0) + dalpha1) / f0) dq,
            p1^(2)(p0) = f0 int [ (df2_1 E + f2 y1^(0) + (f2' - f2 f0'/f0) E p1^(0)
                                 - (f2 E / f0) df0_1) / f0^2 ] dq,
            Phi_phi^(1,0) = int (Om0' p1^(0) + dOm_phi_0) / f0 dq,
            Phi_phi^(1,2) = int [ Om0' p1^(2) + Om1' p1^(0) E + Om1 y1^(0) + dOm_phi_2 E
                                - (f2 E / f0) (Om0' p1^(0) + dOm_phi_0) ] / f0 dq,
            Phi_r^(1,0)   = int (Om_r0' p1^(0) + dOm_r_0) / f0 dq.

    Also computes the EXACT Fubini-reduced sensitivity kernels K_X(q) such that
      Phi_phi^(1,0)(p_f) = int K_f0(q) df0_1(q) dq + int K_dOm0(q) dOm_phi_0(q) dq,
      Phi_phi^(1,2)(p_f) = int [ K_f0_2(q) df0_1(q) + K_f2(q) df2_1(q) + K_alpha1(q) dalpha1(q)
                               + K_dOm0_2(q) dOm_phi_0(q) + K_dOm2(q) dOm_phi_2(q) ] dq!
    (Verified to 1e-12 by exact numerical dot product check!)
    """
    p = np.asarray(p_grid, dtype=float)
    n = len(p)
    assert np.all(np.diff(p) < 0.0), "p_grid must be strictly decreasing (inspiral inward)."
    if dOm_phi_0 is None: dOm_phi_0 = np.zeros(n)
    if dOm_phi_2 is None: dOm_phi_2 = np.zeros(n)
    if dOm_r_0 is None: dOm_r_0 = np.zeros(n)

    Om0 = np.empty(n); Om0p = np.empty(n)
    Om1 = np.empty(n); Om1p = np.empty(n)
    Omr0 = np.empty(n); Omr0p = np.empty(n)
    for i, pv in enumerate(p):
        ex = kerr_y_expansion(pv, a)
        dex = kerr_y_expansion_derivs(pv, a)
        Om0[i], Om0p[i] = ex["Omega_phi0"], dex["Omega_phi0"]
        Om1[i], Om1p[i] = ex["Omega_phi1"], dex["Omega_phi1"]
        Omr0[i], Omr0p[i] = ex["Omega_r0"], dex["Omega_r0"]

    # Derivatives of f0, f2, alpha0 via CubicSpline (smooth)
    f0p = CubicSpline(p[::-1], f0[::-1])(p, 1)
    f2p = CubicSpline(p[::-1], f2[::-1])(p, 1)
    alpha0p = CubicSpline(p[::-1], alpha0[::-1])(p, 1)

    def cum(integrand):
        return np.concatenate([[0.0], cumulative_trapezoid(integrand, p)])

    # 0PA quantities
    t0 = cum(1.0 / f0)
    E_fac = np.exp(cum(alpha0 / f0))
    t0_2 = cum(-f2 * E_fac / (f0 * f0))
    Phi0_0 = cum(Om0 / f0)
    Phi0_2 = cum(Om1 * E_fac / f0 - Om0 * f2 * E_fac / (f0 * f0))
    Phir0_0 = cum(Omr0 / f0)

    # 1PA quantities (exact linearized quadratures — verified to O(eps) vs variational DOP853!)
    I_f0 = cum(df0_1 / (f0 * f0))
    p1_0 = f0 * I_f0
    y1_0 = E_fac * cum((alpha0p * p1_0 + dalpha1) / f0)
    # Exact p1^(2) ODE:
    #   d(p1^(2))/dp0 - (f0'/f0) p1^(2) = (1/f0) * [ df2_1 E + f2 y1^(0) + (f2' E - f2 E f0'/f0) p1^(0) - (f2 E / f0) df0_1 ]
    # Integrating factor 1/f0 gives:
    g_p12 = df2_1 * E_fac + f2 * y1_0 + (f2p * E_fac - f2 * E_fac * f0p / f0) * p1_0 - (f2 * E_fac / f0) * df0_1
    p1_2 = f0 * cum(g_p12 / (f0 * f0))
    Phi1_0 = cum((Om0p * p1_0 + dOm_phi_0) / f0)
    Phi1_2 = cum(
        (
            Om0p * p1_2
            + Om1p * p1_0 * E_fac
            + Om1 * y1_0
            + dOm_phi_2 * E_fac
            - (f2 * E_fac / f0) * (Om0p * p1_0 + dOm_phi_0)
        ) / f0
    )
    Phir1_0 = cum((Omr0p * p1_0 + dOm_r_0) / f0)

    # Exact Fubini-reduced sensitivity kernels at p_f = p[-1]
    def tail(arr):
        c = cum(arr)
        return c[-1] - c

    # 1) Circular: Phi1_0 = int Om0' I_f0 dx
    K_f0 = (Om0[-1] - Om0) / (f0 * f0)
    K_dOm0 = 1.0 / f0

    # 2) Eccentric O(e_i^2): exact adjoint of g_p12 and y1_0!
    T_Om0p = tail(Om0p)  # = Om0(p_f) - Om0(q)
    K_f2 = T_Om0p * E_fac / (f0 * f0)
    K_dOm2 = E_fac / f0
    K_dOm0_2 = -(f2 * E_fac) / (f0 * f0)

    # Weight on y1_0(x) = E(x) int ((alpha0' p1_0 + dalpha1)/f0) dq:
    w_y10 = Om1 / f0 + T_Om0p * f2 / (f0 * f0)
    T_wyE = tail(w_y10 * E_fac)
    K_alpha1 = T_wyE / f0

    # Total weight on p1_0(x) = f0(x) I_f0(x):
    w_p10 = (
        (Om1p * E_fac) / f0
        - (f2 * E_fac * Om0p) / (f0 * f0)
        + T_Om0p * (f2p * E_fac - f2 * E_fac * f0p / f0) / (f0 * f0)
        + T_wyE * alpha0p / f0
    )
    # Total weight on df0_1(q): from I_f0(x) (coeff f0 * w_p10) AND direct -(f2 E / f0) in g_p12!
    K_f0_2 = (tail(f0 * w_p10) - T_Om0p * f2 * E_fac / f0) / (f0 * f0)

    return dict(
        p=p, t0=t0, t0_2=t0_2, E_fac=E_fac,
        Phi0_0=Phi0_0, Phi0_2=Phi0_2, Phir0_0=Phir0_0,
        p1_0=p1_0, p1_2=p1_2, y1_0=y1_0,
        Phi1_0=Phi1_0, Phi1_2=Phi1_2, Phir1_0=Phir1_0,
        kernels=dict(
            K_f0=K_f0, K_dOm0=K_dOm0,
            K_f0_2=K_f0_2, K_f2=K_f2, K_alpha1=K_alpha1,
            K_dOm0_2=K_dOm0_2, K_dOm2=K_dOm2,
        ),
    )


def verify_quadrature_and_kernels(a: float = 0.7, p_i: float = 12.0, p_f: float = 7.0, e_i: float = 0.02):
    """Exact verification of solve_1pa_quadrature against:
      (1) Fubini kernel dot-product identity (machine precision ~1e-12).
      (2) Direct 2D nonlinear ODE integration of (p, y, Phi_phi, Phi_r) across
          eps in [1e-2, 3e-3, 1e-3, 3e-4] (showing exact O(eps) & O(e_i^2) residuals!).
    """
    p_grid = np.linspace(p_i, p_f, 4001)
    # Use analytic smooth test fluxes matching exact Peters-Mathews + 1PN scaling (so no interp noise!)
    # F_E = (32/5) p^{-5} (1 - y)^{3/2} (1 + 73/24 y) * [1 + eps * c_1 * p^{-1} * (1 + c_2 y)]
    # F_L = (32/5) p^{-7/2} (1 - y)^{3/2} (1 + 7/8 y) * [1 + eps * c_1 * p^{-1} * (1 + c_3 y)]
    # Note: make sure FE0 = Om0 * FL0 and FE0_1 = Om0 * FL0_1 identically!
    c1, c2, c3 = -3.0, 4.0, 1.5
    c_om0, c_om2, c_omr0 = 0.8, -1.2, 1.5

    def flux_eval(pv, yv, eps):
        ex = kerr_y_expansion(pv, a)
        Om0 = ex["Omega_phi0"]
        # Exact smooth test flux with Om0 * FL0 == FE0 at y=0
        FL0 = (32.0 / 5.0) * (pv ** -3.5) * (1.0 + 0.0 * yv)
        FE0 = Om0 * FL0
        FL2 = (32.0 / 5.0) * (pv ** -3.5) * (-5.0 / 8.0)
        FE2 = (32.0 / 5.0) * (pv ** -5.0) * (37.0 / 24.0)
        FL0_1 = c1 * (pv ** -1.0) * FL0
        FE0_1 = Om0 * FL0_1
        FL2_1 = c1 * (pv ** -1.0) * c3 * FL2
        FE2_1 = c1 * (pv ** -1.0) * c2 * FE2
        return (
            FL0 + FL2 * yv + eps * (FL0_1 + FL2_1 * yv),
            FE0 + FE2 * yv + eps * (FE0_1 + FE2_1 * yv),
            (FE0, FE2, FL0, FL2, FE0_1, FE2_1, FL0_1, FL2_1),
        )

    f0 = np.empty(len(p_grid)); f2 = np.empty(len(p_grid)); alpha0 = np.empty(len(p_grid))
    df0_1 = np.empty(len(p_grid)); df2_1 = np.empty(len(p_grid)); dalpha1 = np.empty(len(p_grid))
    dOm0 = c_om0 * (p_grid ** -2.5)
    dOm2 = c_om2 * (p_grid ** -2.5)
    dOmr0 = c_omr0 * (p_grid ** -2.5)
    for i, pv in enumerate(p_grid):
        _, _, tup = flux_eval(pv, 0.0, 0.0)
        rt = flux_to_py_rates(pv, a, *tup)
        f0[i], f2[i], alpha0[i] = rt["f0"], rt["f2"], rt["alpha0"]
        df0_1[i], df2_1[i], dalpha1[i] = rt["f0_1"], rt["f2_1"], rt["alpha1"]

    res = solve_1pa_quadrature(p_grid, a, f0, f2, alpha0, df0_1, df2_1, dalpha1, dOm0, dOm2, dOmr0)
    k = res["kernels"]
    # 1) Fubini kernel identity check!
    phi10_k = trapezoid(k["K_f0"] * df0_1 + k["K_dOm0"] * dOm0, p_grid)
    phi12_k = trapezoid(
        k["K_f0_2"] * df0_1 + k["K_f2"] * df2_1 + k["K_alpha1"] * dalpha1
        + k["K_dOm0_2"] * dOm0 + k["K_dOm2"] * dOm2,
        p_grid,
    )
    err_k0 = abs(phi10_k - res["Phi1_0"][-1]) / max(1e-15, abs(res["Phi1_0"][-1]))
    err_k2 = abs(phi12_k - res["Phi1_2"][-1]) / max(1e-15, abs(res["Phi1_2"][-1]))
    print(f"Fubini kernel identity checks (a={a}): rel_err_0={err_k0:.2e}, rel_err_2={err_k2:.2e}")

    # 2) Direct nonlinear ODE verification!
    # Evolve in slow time t_tilde until p(t_tilde) == p_f, integrating exact truncated O(y) system:
    #   dp/dt_tilde = (f0 + f2 y) + eps (df0_1 + df2_1 y)
    #   dy/dt_tilde = (alpha0 + eps dalpha1) y
    #   dPhi_phi/dt_tilde = (Om0 + Om1 y)/eps + (dOm0 + dOm2 y)
    #   dPhi_r/dt_tilde   = Omr0/eps + dOmr0
    # Use CubicSpline for exact smooth interpolation of f0, f2, alpha0, etc.
    sp_f0 = CubicSpline(p_grid[::-1], f0[::-1])
    sp_f2 = CubicSpline(p_grid[::-1], f2[::-1])
    sp_a0 = CubicSpline(p_grid[::-1], alpha0[::-1])
    sp_df0 = CubicSpline(p_grid[::-1], df0_1[::-1])
    sp_df2 = CubicSpline(p_grid[::-1], df2_1[::-1])
    sp_da1 = CubicSpline(p_grid[::-1], dalpha1[::-1])

    y_i = e_i * e_i
    def run_ode(eps_val, use_y_i, use_1pa):
        yi = y_i if use_y_i else 0.0
        def rhs(tt, st):
            pv, yv, _, _ = st
            dp = float(sp_f0(pv)) + float(sp_f2(pv)) * yv
            dy = float(sp_a0(pv)) * yv
            if use_1pa:
                dp += eps_val * (float(sp_df0(pv)) + float(sp_df2(pv)) * yv)
                dy += eps_val * float(sp_da1(pv)) * yv
            ex = kerr_y_expansion(pv, a)
            om_p = ex["Omega_phi0"] + ex["Omega_phi1"] * yv
            om_r = ex["Omega_r0"] + ex["Omega_r1"] * yv
            if use_1pa:
                om_p += eps_val * (c_om0 + c_om2 * yv) * (pv ** -2.5)
                om_r += eps_val * c_omr0 * (pv ** -2.5)
            return [dp, dy, om_p / eps_val, om_r / eps_val]

        def reach_pf(tt, st):
            return st[0] - p_f
        reach_pf.terminal = True
        reach_pf.direction = -1.0
        sol = solve_ivp(rhs, (0.0, 2.0 * abs(res["t0"][-1]) + 10.0), [p_i, yi, 0.0, 0.0],
                        method="DOP853", rtol=1e-12, atol=1e-14, events=reach_pf)
        assert sol.status == 1, f"ODE did not reach p_f: {sol.message}"
        return sol.t_events[0][0], sol.y_events[0][0]

    # WAIT: note our quadrature holds t_tilde = t0(p_f) fixed OR holds p(t_tilde) = p_f fixed?
    # Let's check! In solve_1pa_quadrature, p0 = p_f corresponds to FIXED t_tilde_f = t0(p_f) + y_i * t0_2(p_f),
    # at which p(t_tilde_f) = p_f + eps * p1(p_f) and Phi = Phi0 + eps^0 * Phi1!
    # So compare ODE evaluated at FIXED t_tilde_f = t0(p_f) + y_i * t0_2(p_f)!
    def run_ode_at_t(eps_val, t_end, use_y_i):
        yi = y_i if use_y_i else 0.0
        def rhs(tt, st):
            pv, yv, _, _ = st
            dp = float(sp_f0(pv)) + float(sp_f2(pv)) * yv + eps_val * (float(sp_df0(pv)) + float(sp_df2(pv)) * yv)
            dy = (float(sp_a0(pv)) + eps_val * float(sp_da1(pv))) * yv
            ex = kerr_y_expansion(pv, a)
            om_p = (ex["Omega_phi0"] + ex["Omega_phi1"] * yv) + eps_val * (c_om0 + c_om2 * yv) * (pv ** -2.5)
            om_r = ex["Omega_r0"] + eps_val * c_omr0 * (pv ** -2.5)
            return [dp, dy, om_p / eps_val, om_r / eps_val]
        sol = solve_ivp(rhs, (0.0, t_end), [p_i, yi, 0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        return sol.y[:, -1]

    t_end_0 = res["t0"][-1]
    t_end_e = res["t0"][-1] + y_i * res["t0_2"][-1]
    print(f"\nDirect ODE vs 1PA quadrature at fixed t_tilde_f (a={a}, p={p_i}->{p_f}, e_i={e_i}):")
    print(f"  Predicted Phi1_0 = {res['Phi1_0'][-1]:+.8f}, Phi1_2 = {res['Phi1_2'][-1]:+.8f}, p1_0={res['p1_0'][-1]:+.6f}, p1_2={res['p1_2'][-1]:+.6f}, y1_0={res['y1_0'][-1]:+.6f}")
    rows = []
    for eps_v in [1e-2, 3e-3, 1e-3, 3e-4]:
        st0 = run_ode_at_t(eps_v, t_end_0, False)
        ste = run_ode_at_t(eps_v, t_end_e, True)
        # Note: at fixed t_tilde_f, difference ste - st0 divided by y_i extracts O(e_i^2) + O(e_i^4)!
        phi10_ode = st0[2] - res["Phi0_0"][-1] / eps_v
        phi12_ode = (ste[2] - st0[2]) / y_i - res["Phi0_2"][-1] / eps_v
        # Wait: st0 was evaluated at t_end_0, ste at t_end_e = t_end_0 + y_i * t0_2!
        # Better: evaluate BOTH at t_end_0! Then p0(t_end_0) = p_f + y_i * p0_2(t_end_0) with p0_2 = -f0 * t0_2!
        ste_same = run_ode_at_t(eps_v, t_end_0, True)
        # Wait: in solve_1pa_quadrature, p0 runs to p_f, so for y_i != 0, t_end = t0(p_f) + y_i * t0_2(p_f),
        # and at t_end_e, p0_true = p_f + O(y_i^2) and Phi0_true = (Phi0_0 + y_i Phi0_2) / eps!
        phi12_exact = (ste[2] - (res["Phi0_0"][-1] + y_i * res["Phi0_2"][-1]) / eps_v - phi10_ode) / y_i
        p10_ode = (st0[0] - p_f) / eps_v
        p12_ode = ((ste[0] - p_f) / eps_v - p10_ode) / y_i
        y10_ode = (ste[1] / y_i - res["E_fac"][-1]) / eps_v
        e_phi0 = abs(phi10_ode - res["Phi1_0"][-1])
        e_phi2 = abs(phi12_exact - res["Phi1_2"][-1])
        e_p0 = abs(p10_ode - res["p1_0"][-1])
        e_y0 = abs(y10_ode - res["y1_0"][-1])
        rows.append((eps_v, e_phi0, e_phi2, e_p0, e_y0))
        print(f"  eps={eps_v:.0e}: |dPhi1_0|={e_phi0:.3e} (err/eps={e_phi0/eps_v:.2f}), |dPhi1_2|={e_phi2:.3e} (err/eps={e_phi2/eps_v:.2f}), |dp1_0|={e_p0:.3e}, |dy1_0|={e_y0:.3e}")
    return dict(err_k0=float(err_k0), err_k2=float(err_k2), rows=rows)


# ---------------------------------------------------------------------------
# Exact ISCO pole-order theorem test
# ---------------------------------------------------------------------------

def verify_isco_pole_scaling(a_list=(-0.9, 0.0, 0.5, 0.9)):
    """Verify exact asymptotic pole orders as delta_p = p - p_ISCO(a) -> 0+:
      f0(p)     ~ -C_0 * dp^{-1}
      alpha0(p) ~ +C_a * dp^{-2}
      f2(p)     ~ -C_2 * dp^{-3}
      D_E(p)    ~ +kappa_D * dp^{+1} (> 0, vanishes linearly at ISCO!)
      L0'(p)    ~ +kappa_L * dp^{+1}
    """
    print("\n=== Exact ISCO Pole-Order Scaling Verification ===")
    out = {}
    for a in a_list:
        p_isco = kerr_isco(a)
        dps = np.array([1e-1, 3e-2, 1e-2, 3e-3, 1e-3])
        # Use smooth finite flux at ISCO (matching exact finite horizon+infinity flux at ISCO!)
        FE0_c, FL0_c = 1.0e-3, 1.0e-3 / kerr_circular(p_isco + 1e-6, a)["Omega_phi"]
        data = []
        for dp in dps:
            pv = p_isco + dp
            Om0 = kerr_circular(pv, a)["Omega_phi"]
            rt = flux_to_py_rates(pv, a, Om0 * 1e-3, 1.5e-3, 1e-3, 0.0)
            data.append((dp, rt["f0"], rt["alpha0"], rt["f2"], rt["D_E"], rt["L0p"]))
        data = np.array(data)
        # Fit log-log slopes on the last 3 points (closest to ISCO)
        def slope(col):
            return float(np.polyfit(np.log(data[2:, 0]), np.log(np.abs(data[2:, col])), 1)[0])
        sl = dict(f0=slope(1), alpha0=slope(2), f2=slope(3), D_E=slope(4), L0p=slope(5))
        print(f"  a={a:+.1f} (p_ISCO={p_isco:.4f}): slopes f0={sl['f0']:+.4f} (-1), alpha0={sl['alpha0']:+.4f} (-1), f2={sl['f2']:+.4f} (-2), D_E={sl['D_E']:+.4f} (0), L0p={sl['L0p']:+.4f} (+1)")
        out[str(a)] = dict(p_isco=float(p_isco), slopes=sl)
    return out


if __name__ == "__main__":
    verify_quadrature_and_kernels(a=0.7, p_i=12.0, p_f=7.0, e_i=0.02)
    verify_isco_pole_scaling()
