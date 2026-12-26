"""Response of the equatorial p, y=e^2 balance model through order y.

All supplied 1PA rates and frequency shifts must use consistent orbital
variables. The linear system and its adjoint use numerical quadratures.
See solution.md for the endpoint conventions and limitations.
"""

from __future__ import annotations
from pathlib import Path
from math import isclose
import json
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid, trapezoid
from scipy.interpolate import CubicSpline

from kerr_geodesics import (
    kerr_circular,
    kerr_isco,
    kerr_y_expansion,
    kerr_y_expansion_derivs,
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
    """Single-harmonic diagnostic in the stationary-phase approximation.
    Fit a constant time and phase shift by linear least squares.
        M = 1 - max_{dt, dphi} Re <h1 | h2> / (||h1|| ||h2||)
          ~ (1/2) min_{t_c, phi_c} < (delta_phi - phi_c - 2 pi f t_c)^2 >_w,
    The nonlinear overlap is evaluated at the linear time-shift fit.
    Weight w(f) = |amp(f)|^2 / S_n(f).
    """
    if S_n is None:
        S_n = lisa_psd_rcl2019(f_hz)
    w = (np.asarray(amp_abs) ** 2) / S_n
    norm = trapezoid(w, f_hz)
    if norm <= 0.0:
        raise ValueError("The frequency integral of the weight must be positive.")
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
    # Evaluate the overlap after the linear time fit, maximizing over constant phase.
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
# Balance conversion from (F_E, F_L) at O(e^0) + O(e^2) to (f0, f2, alpha0)
# ---------------------------------------------------------------------------

def flux_to_py_rates(
    p: float, a: float,
    FE0: float, FE2: float, FL0: float, FL2: float,
    FE0_1: float = 0.0, FE2_1: float = 0.0, FL0_1: float = 0.0, FL2_1: float = 0.0,
) -> dict[str, float]:
    """Convert 0PA fluxes (FE0, FE2, FL0, FL2) and optional 1PA flux
    corrections (FE0_1, FE2_1, FL0_1, FL2_1) to regular (p, y = e^2) evolution rates:
      dp/dt_tilde = f0(p) + f2(p) y + eps [ f0_1(p) + f2_1(p) y ] + O(y^2, eps^2)
      dy/dt_tilde = alpha0(p) y   + eps [ alpha1(p) y ]          + O(y^2, eps^2).

    Convention: dE/dt_tilde = -F_E, dL_z/dt_tilde = -F_L (F_E0 > 0, F_L0 > 0 for inspiral).
    Note: FE0 == Omega_0 * FL0 identically on circular equatorial Kerr orbits;
    the flux-only correction used here requires FE0_1 == Omega_0 * FL0_1.
    """
    ex = kerr_y_expansion(p, a)
    dex = kerr_y_expansion_derivs(p, a)
    E1, E1p = ex["E1"], dex["E1"]
    L0p, L1, L1p = dex["L0"], ex["L1"], dex["L1"]
    Om0 = ex["Omega_phi0"]
    # The circular equation for f0 uses angular momentum only. An
    # independent circular energy error would violate this model's y=0
    # invariance, so check the energy identities before eliminating them.
    if not (isclose(FE0, Om0*FL0, rel_tol=1e-9) and
            isclose(FE0_1, Om0*FL0_1, rel_tol=1e-9)):
        raise ValueError("Circular energy and angular momentum fluxes must satisfy FE=Omega*FL.")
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
# Forward 1PA quadratures and Fubini sensitivity kernels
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
    """Numerical 1D quadrature solution of the coupled 1PA two-timescale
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

    Also computes the Fubini-reduced sensitivity kernels K_X(q) such that
      Phi_phi^(1,0)(p_f) = int K_f0(q) df0_1(q) dq + int K_dOm0(q) dOm_phi_0(q) dq,
      Phi_phi^(1,2)(p_f) = int [ K_f0_2(q) df0_1(q) + K_f2(q) df2_1(q) + K_alpha1(q) dalpha1(q)
                               + K_dOm0_2(q) dOm_phi_0(q) + K_dOm2(q) dOm_phi_2(q) ] dq!
    Discrete forward and adjoint integrals differ by quadrature errors.
    """
    p = np.asarray(p_grid, dtype=float)
    n = len(p)
    if n < 2 or not np.all(np.diff(p) < 0.0):
        raise ValueError("The inspiral grid must be strictly decreasing.")
    if dOm_phi_0 is None:
        dOm_phi_0 = np.zeros(n)
    if dOm_phi_2 is None:
        dOm_phi_2 = np.zeros(n)
    if dOm_r_0 is None:
        dOm_r_0 = np.zeros(n)

    Om0 = np.empty(n)
    Om0p = np.empty(n)
    Om1 = np.empty(n)
    Om1p = np.empty(n)
    Omr0 = np.empty(n)
    Omr0p = np.empty(n)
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

    # Linear 1PA response at the reference elapsed time.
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

    # Fubini-reduced sensitivity kernels at p_f = p[-1]
    def tail(arr):
        c = cum(arr)
        return c[-1] - c

    # 1) Circular: Phi1_0 = int Om0' I_f0 dx
    K_f0 = (Om0[-1] - Om0) / (f0 * f0)
    K_dOm0 = 1.0 / f0

    # Eccentric O(e_i^2) continuous adjoint of g_p12 and y1_0.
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
    # Total weight on df0_1(q): from I_f0(x) (coeff f0 * w_p10) AND direct -(f2 E / f0) in g_p12.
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


def verify_quadrature_and_kernels(a: float = 0.7, p_i: float = 12.0, p_f: float = 7.0,
                                  n_points: int = 4001):
    """Check the fixed-time quadrature by an independent fixed-p calculation.

    Integrate the first variations of elapsed time, accumulated phase and
    eccentricity at fixed radius and convert the endpoint to fixed time.
    This avoids differencing finite-eccentricity phases of order 1/eps.
    """
    p = np.linspace(p_i, p_f, n_points)
    # Smooth test coefficients. They are not intended as a physical GSF fit.
    FL0 = (32./5.) * p**-3.5
    FE0 = FL0 / (p**1.5 + a)
    FL2 = -(5./8.) * FL0
    FE2 = (32./5.) * p**-5 * (37./24.)
    fac = -3./p
    rates = [flux_to_py_rates(x, a, e0, e2, l0, l2, k*e0, 4*k*e2, k*l0, 1.5*k*l2)
             for x, e0, e2, l0, l2, k in zip(p, FE0, FE2, FL0, FL2, fac)]
    f, b, A, u, v, d, om, om2 = (np.array([r[key] for r in rates])
                                 for key in ("f0", "f2", "alpha0", "f0_1",
                                             "f2_1", "alpha1", "Om0", "Om1"))
    z, z2 = 0.8 * p**-2.5, -1.2 * p**-2.5
    res = solve_1pa_quadrature(p, a, f, b, A, u, v, d, z, z2)
    k = res["kernels"]
    adj0 = trapezoid(k["K_f0"] * u + k["K_dOm0"] * z, p)
    adj2 = trapezoid(k["K_f0_2"] * u + k["K_f2"] * v + k["K_alpha1"] * d
                     + k["K_dOm0_2"] * z + k["K_dOm2"] * z2, p)
    # Variations at fixed p. E multiplies initial y, U is its rate-parameter
    # derivative. T and H are derivatives of time and scaled orbital phase.
    quantities = np.column_stack((f, b, A, u, v, d, om, om2, z, z2))
    sp = CubicSpline(p[::-1], quantities[::-1])

    def rhs(x, state):
        E, U = state[:2]
        f0, f2, alpha, u0, u2, da, O0, O2, z0, z2x = sp(x)
        Ep = (alpha/f0) * E
        Up = (alpha/f0) * U + (da/f0 - alpha*u0/f0**2) * E
        T0p = -u0/f0**2
        T2p = -(u2*E + f2*U)/f0**2 + 2*f2*E*u0/f0**3
        H0p = z0/f0 + O0*T0p
        H2p = ((z2x*E + O2*U)/f0 - z0*f2*E/f0**2
               + O2*E*T0p + O0*T2p)
        return [Ep, Up, T0p, T2p, H0p, H2p]

    sol = solve_ivp(rhs, (p_i, p_f), [1., 0., 0., 0., 0., 0.],
                    method="DOP853", rtol=2e-12, atol=2e-14, max_step=0.075)
    if not sol.success:
        raise RuntimeError(sol.message)
    E, U, T0, T2, H0, H2 = sol.y[:, -1]
    ref = dict(p1_0=-f[-1]*T0, p1_2=-f[-1]*T2-b[-1]*E*T0,
               y1_0=U-A[-1]*E*T0, Phi1_0=H0-om[-1]*T0,
               Phi1_2=H2-om[-1]*T2-om2[-1]*E*T0)
    fwd = {name: float(res[name][-1]) for name in ref}
    rel = {key: float(abs(fwd[key]/val-1)) for key, val in ref.items()}
    err0 = float(abs(adj0/fwd["Phi1_0"]-1))
    err2 = float(abs(adj2/fwd["Phi1_2"]-1))
    print(f"n={n_points} relative kernel errors: {err0:.3g}, {err2:.3g}")
    print("  relative errors vs endpoint-corrected DOP853:",
          ", ".join(f"{k}={v:.3g}" for k, v in rel.items()))
    return dict(a=a, p_i=p_i, p_f=p_f, n=n_points, forward=fwd,
                fixed_p_converted=ref, rel=rel, err_k0=err0, err_k2=err2)


def verify_isco_pole_scaling(a_list=(-0.9, 0.0, 0.5, 0.9)):
    """Fit illustrative log slopes as delta_p = p - p_ISCO(a) -> 0+:
      f0(p)     ~ -C_0 * dp^{-1}
      alpha0(p) ~ +C_a * dp^{-2}
      f2(p)     ~ -C_2 * dp^{-3}
      D_E(p)    ~ +kappa_D * dp^{+1} (> 0, vanishes linearly at ISCO!)
      L0'(p)    ~ +kappa_L * dp^{+1}
    """
    print("\n=== ISCO scaling for illustrative regular flux inputs ===")
    out = {}
    for a in a_list:
        p_isco = kerr_isco(a)
        dps = np.array([1e-1, 3e-2, 1e-2, 3e-3, 1e-3])
        # Synthetic smooth fluxes, not a strong-field flux prediction.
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
        print(f"  a={a:+.1f} (p_ISCO={p_isco:.4f}): slopes f0={sl['f0']:+.4f} (-1), alpha0={sl['alpha0']:+.4f} (-2), f2={sl['f2']:+.4f} (-3), D_E={sl['D_E']:+.4f} (+1), L0p={sl['L0p']:+.4f} (+1)")
        out[str(a)] = dict(p_isco=float(p_isco), slopes=sl)
    return out


if __name__ == "__main__":
    rows = [verify_quadrature_and_kernels(n_points=n) for n in (1001, 2001, 4001)]
    dst = Path(__file__).resolve().parent / "data"
    dst.mkdir(exist_ok=True)
    (dst / "quadrature_checks.json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n")
    verify_isco_pole_scaling()
