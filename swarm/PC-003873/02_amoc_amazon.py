"""Module 2: Unidirectional AMOC -> Amazon overshoot (arXiv:2602.19696 Sec. 4.1).

Uses exact equations and parameters from Sinet et al. (2026) / CascAnalytics.jl:
  Cessi (1994) 2-box AMOC (slow time tau, 1 unit = 180 yr) ->
  van Nes et al. (2014) Amazon (fast time t, 1 unit = 1 yr).

Notice the AMOC strength Q(tau) relaxes to a collapsed state Q_off < Q_0 after
overshooting a temporary minimum Q_min < Q_off, so the asymptotic baselines
differ: nu_- = 0 < b and nu_+ = gamma*(Q_0 - Q_off) < b (for safe-overshoot
values of gamma). Theorem 1 handles unequal baselines nu_-, nu_+ < b verbatim
via the Sturm-Liouville operator L = -d^2/dt^2 + sigma0*(b - nu(t)), whose
essential spectrum is [min(k_-^2, k_+^2), inf) > 0:
    safe iff inf sigma(L) > 0,  unsafe iff inf sigma(L) < 0.

Decomposes the error of arXiv:2602.19696 Result 3.1 into:
  1. Non-parabolicity / asymmetry of the AMOC dip Delta Q(t)
     (Result 3.1 parabola vs Theorem 1 spectral on exact Delta Q(t)),
  2. Finite-amplitude nonlinearity of the Amazon forest-savanna curve
     (Theorem 1 local fold vs exact quasi-steady 1D T ODE),
  3. Precipitation relaxation lag r_P = 1 yr^-1
     (exact quasi-steady 1D T ODE vs full 2D (P, T) Amazon ODE).
Also checks variational triggering bounds and convergence in eps_tol / N.
"""

from __future__ import annotations

import json
import os
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, root

from spectral_overshoot import (
    analytic_bounds,
    fold_normal_form_from_curve,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)

# Cessi (1994) / Dijkstra (2013) / Sinet et al. (2026) Table 1
ALPHA_AMOC = 3.6e3
MU2_AMOC = 6.2
F0_AMOC = 1.1
T_DIFF_YR = 180.0

# van Nes et al. (2014) / Sinet et al. (2026) Table 1
R_P = 1.0
P_D = 3.9
B_F = 1.32
K_TREE = 90.0
H_P = 0.5
R_M = 0.3
M_A = 0.15
H_A = 10.0
M_F = 0.11
H_F = 64.0
BETA_FIRE = 7.0
T_VEG_YR = 1.0


def cessi_Q(x: float | np.ndarray, y: float | np.ndarray) -> float | np.ndarray:
    return 1.0 + MU2_AMOC * (x - y) ** 2


def cessi_eq_at_F(F: float, guess: tuple[float, float] = (0.999, 0.24)) -> tuple[float, float]:
    def res(s):
        x, y = s
        Q = cessi_Q(x, y)
        return [-ALPHA_AMOC * (x - 1.0) - x * Q, F - y * Q]
    sol = root(res, list(guess), tol=1e-13)
    if not sol.success:
        raise RuntimeError(f"Cessi equilibrium failed at F={F}: {sol.message}")
    return float(sol.x[0]), float(sol.x[1])


def amazon_T_rhs(T: float | np.ndarray, P: float | np.ndarray) -> float | np.ndarray:
    return (
        (P / (H_P + P)) * R_M * T * (1.0 - T / K_TREE)
        - M_A * T * (H_A / (T + H_A))
        - M_F * T * (H_F**BETA_FIRE / (H_F**BETA_FIRE + T**BETA_FIRE))
    )


def amazon_1d_rhs(T: float | np.ndarray, Pd_eff: float | np.ndarray) -> float | np.ndarray:
    """Quasi-steady P = Pd_eff + B_F * T / K_TREE substituted into dT/dt."""
    P = Pd_eff + B_F * T / K_TREE
    return amazon_T_rhs(T, P)


def amazon_2d_jac(P: float, T: float, eps_fd: float = 1e-7) -> np.ndarray:
    """2x2 Jacobian of (dP/dt, dT/dt) at fixed Pd_eff (dP/dT = R_P * B_F / K_TREE)."""
    J = np.zeros((2, 2))
    J[0, 0] = -R_P
    J[0, 1] = R_P * B_F / K_TREE
    J[1, 0] = (amazon_T_rhs(T, P + eps_fd) - amazon_T_rhs(T, P - eps_fd)) / (2 * eps_fd)
    J[1, 1] = (amazon_T_rhs(T + eps_fd, P) - amazon_T_rhs(T - eps_fd, P)) / (2 * eps_fd)
    return J


def find_amazon_forest_fold() -> dict:
    """Locate exact forest->savanna fold bifurcation Pd_c, T_c, P_c, and sigma0 = F^2/2."""
    # Along forest branch, amazon_1d_rhs(T, Pd_eff) = 0 defines Pd_eff(T).
    # Wait: P = Pd_eff + B_F * T / K_TREE. We can solve explicitly for P(T) from dT/dt = 0!
    def P_from_T(T: float) -> float:
        mort = M_A * H_A / (T + H_A) + M_F * H_F**BETA_FIRE / (H_F**BETA_FIRE + T**BETA_FIRE)
        g = R_M * (1.0 - T / K_TREE)
        # P/(hP + P) = mort / g => P = hP * mort / (g - mort)
        return H_P * mort / (g - mort)

    def Pd_from_T(T: float) -> float:
        return P_from_T(T) - B_F * T / K_TREE

    # Minimize Pd_from_T on valid forest branch T in [60, 77] (where g > mort)
    Ts = np.linspace(60.0, 77.0, 2000)
    Pds = np.array([Pd_from_T(t) for t in Ts])
    i_min = int(np.argmin(Pds))
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(Pd_from_T, bounds=(Ts[i_min - 2], Ts[i_min + 2]), method="bounded", options={"xatol": 1e-13})
    T_c = float(res.x)
    Pd_c = float(res.fun)
    P_c = float(P_from_T(T_c))

    # Reference equilibrium at Pd = P_D: find T_hi where Pd_from_T > P_D and g > mort
    Ts_ref = np.linspace(T_c, 89.0, 4000)
    T_hi = T_c
    for Tv in Ts_ref:
        mort = M_A * H_A / (Tv + H_A) + M_F * H_F**BETA_FIRE / (H_F**BETA_FIRE + Tv**BETA_FIRE)
        g = R_M * (1.0 - Tv / K_TREE)
        if g <= mort:
            break
        if Pd_from_T(Tv) > P_D:
            T_hi = float(Tv)
            break
    T_ref = float(brentq(lambda T: Pd_from_T(T) - P_D, T_c, T_hi, xtol=1e-13))
    P_ref = float(P_from_T(T_ref))

    # Compute F and sigma0 = F^2 / 2 both from 2D Jacobian eigenvalue limit (eq. 30 of 2602.19696)
    # and analytically from 1D center-manifold projection (w0, v0).
    dnu_arr = np.logspace(-7, -3, 12)
    lam_arr = np.empty_like(dnu_arr)
    for idx, dnu in enumerate(dnu_arr):
        Ti = float(brentq(lambda T: Pd_from_T(T) - (Pd_c + dnu), T_c, T_ref, xtol=1e-14))
        Pi = float(P_from_T(Ti))
        J = amazon_2d_jac(Pi, Ti)
        lam_arr[idx] = float(np.max(np.real(np.linalg.eigvals(J))))
    sigma0_2d = fold_normal_form_from_curve(Pd_c - dnu_arr, lam_arr, Pd_c)

    # Exact analytical 2D normal form at fold (using Assumption A1 of Sinet et al. 2026)
    J_c = amazon_2d_jac(P_c, T_c, eps_fd=1e-6)
    evals, evecs = np.linalg.eig(J_c)
    i0 = int(np.argmin(np.abs(evals)))
    v0 = np.real(evecs[:, i0])
    # Left eigenvector
    evalsL, evecsL = np.linalg.eig(J_c.T)
    i0L = int(np.argmin(np.abs(evalsL)))
    w0 = np.real(evecsL[:, i0L])
    w0 = w0 / float(np.dot(w0, v0))
    # d2/dnu: dg/d(Pd_eff) = (R_P, 0) (note: for decreasing Pd_eff, nu = Pd - Pd_eff, dg/dnu = (-R_P, 0))
    alpha0 = float(np.dot(w0, np.array([-R_P, 0.0])))
    if alpha0 < 0:
        v0 = -v0
        w0 = -w0
        alpha0 = -alpha0
    # Directional second derivative D^2 g(v0, v0) by central FD
    h = 1e-5
    def g_vec(P, T):
        return np.array([R_P * (Pd_c + B_F * T / K_TREE - P), amazon_T_rhs(T, P)])
    g0 = g_vec(P_c, T_c)
    gp = g_vec(P_c + h * v0[0], T_c + h * v0[1])
    gm = g_vec(P_c - h * v0[0], T_c - h * v0[1])
    d2g = (gp - 2.0 * g0 + gm) / (h * h)
    # Note Sinet kappa = (1/(2 alpha0)) w0^T d2g; our sigma0 = (1/2) alpha0 w0^T d2g = F^2 / 2
    sigma0_a1 = float(0.5 * alpha0 * np.dot(w0, d2g))
    # Also 1D quasi-steady sigma0_1d for comparison
    hT = 1e-5
    dPd_dT = (amazon_1d_rhs(T_c, Pd_c + hT) - amazon_1d_rhs(T_c, Pd_c - hT)) / (2 * hT)
    d2f_dT2 = (amazon_1d_rhs(T_c + hT, Pd_c) - 2 * amazon_1d_rhs(T_c, Pd_c) + amazon_1d_rhs(T_c - hT, Pd_c)) / (hT * hT)
    # At fold, f(T, Pd_c) <= 0 touches 0 from below => d2f_dT2 < 0, dPd_dT > 0.
    # For v = T_c - T > 0 and nu = P_D - Pd_eff: v' = dPd_dT*(nu - delta) + 0.5*(-d2f_dT2)*v^2.
    sigma0_1d = float(0.5 * abs(dPd_dT) * abs(d2f_dT2))

    return {
        "Pd_c": Pd_c,
        "delta": float(P_D - Pd_c),
        "P_c": P_c,
        "T_c": T_c,
        "P_ref": P_ref,
        "T_ref": T_ref,
        "sigma0_2d_limit": float(sigma0_2d),
        "F_2d_limit": float(np.sqrt(2.0 * sigma0_2d)),
        "sigma0_a1": float(sigma0_a1),
        "F_a1": float(np.sqrt(2.0 * sigma0_a1)),
        "sigma0_1d_qs": float(sigma0_1d),
        "F_1d_qs": float(np.sqrt(2.0 * sigma0_1d)),
        "alpha0": float(alpha0),
        "eig_fast_at_fold": float(np.min(np.real(evals))),
        "eig0_at_fold": float(np.max(np.real(evals))),
    }


def compute_amoc_dip_profile(r: float = 1e-4) -> dict:
    """Integrate Cessi 2-box AMOC in slow time tau with F(tau) = F0 + r*tau from tau=0 to (2.0-1.1)/r.

    Returns dense trajectory around the temporary minimum Q_min (where AMOC tips
    and dips below Q_off before recovering slightly).
    """
    x0, y0 = cessi_eq_at_F(F0_AMOC)
    Q0 = float(cessi_Q(x0, y0))
    tau_end = (2.0 - F0_AMOC) / r

    sol = solve_ivp(
        lambda tau, s: [
            -ALPHA_AMOC * (s[0] - 1.0) - s[0] * cessi_Q(s[0], s[1]),
            (F0_AMOC + r * tau) - s[1] * cessi_Q(s[0], s[1]),
        ],
        (0.0, tau_end),
        [x0, y0],
        method="Radau",
        rtol=1e-11,
        atol=1e-13,
        max_step=min(5.0, 0.01 / r),
    )
    tau = sol.t
    x, y = sol.y
    Q = cessi_Q(x, y)
    dQ = Q - Q0
    idmin = int(np.argmin(dQ))
    tau_min = float(tau[idmin])
    Q_min = float(Q[idmin])
    # Compute Q_off shortly after the dip (say tau_min + 20) and at F=2.0
    x_f, y_f = cessi_eq_at_F(F0_AMOC + r * min(tau_end, tau_min + 10.0), guess=(0.999, 1.5))
    Q_off_near = float(cessi_Q(x_f, y_f))
    # Compute S = d^2(Delta Q)/d tau^2 at tau_min via CascAnalytics formula (eq. 10)
    def S_cessi(xm, ym, taum):
        Q_m = cessi_Q(xm, ym)
        f1 = -ALPHA_AMOC * (xm - 1.0) - xm * Q_m
        f2 = (F0_AMOC + r * taum) - ym * Q_m
        f = np.array([f1, f2])
        dc = np.array([2.0 * (xm - ym) * MU2_AMOC, -2.0 * (xm - ym) * MU2_AMOC])
        d2c = np.array([[2.0 * MU2_AMOC, -2.0 * MU2_AMOC], [-2.0 * MU2_AMOC, 2.0 * MU2_AMOC]])
        df = np.array([
            [-ALPHA_AMOC - Q_m - 2.0 * xm * (xm - ym) * MU2_AMOC, 2.0 * xm * (xm - ym) * MU2_AMOC],
            [-2.0 * ym * (xm - ym) * MU2_AMOC, -Q_m + 2.0 * ym * (xm - ym) * MU2_AMOC],
        ])
        d2f = np.array([0.0, r])
        # Note: for minimization of dQ, S_dQ > 0; for p = -dQ (maximization), S_p = -S_dQ < 0
        return float(f @ d2c @ f + dc @ df @ f + dc @ d2f)

    S_min = S_cessi(float(x[idmin]), float(y[idmin]), tau_min)

    # Re-integrate tightly around tau_min on [tau_min - 8, tau_min + 25] to sample cleanly
    w_left = min(tau_min, 15.0)
    w_right = min(tau_end - tau_min, 40.0)
    # Get initial condition at tau_min - w_left by interpolating sol
    s_start = np.array([np.interp(tau_min - w_left, tau, x), np.interp(tau_min - w_left, tau, y)])
    # Actually integrate from 0 to tau_min + w_right with dense_output on the window!
    # Integrate cleanly to tau_min - w_left without tiny max_step, then densely on the window!
    sol_pre = solve_ivp(
        lambda tau, s: [
            -ALPHA_AMOC * (s[0] - 1.0) - s[0] * cessi_Q(s[0], s[1]),
            (F0_AMOC + r * tau) - s[1] * cessi_Q(s[0], s[1]),
        ],
        (0.0, tau_min - w_left),
        [x0, y0],
        method="Radau",
        rtol=1e-12,
        atol=1e-14,
    )
    sol_win = solve_ivp(
        lambda tau, s: [
            -ALPHA_AMOC * (s[0] - 1.0) - s[0] * cessi_Q(s[0], s[1]),
            (F0_AMOC + r * tau) - s[1] * cessi_Q(s[0], s[1]),
        ],
        (tau_min - w_left, tau_min + w_right),
        sol_pre.y[:, -1],
        method="Radau",
        rtol=1e-12,
        atol=1e-14,
        max_step=0.05,
        dense_output=True,
    )
    tau_fine = np.linspace(tau_min - w_left, tau_min + w_right, 8001)
    sw = sol_win.sol(tau_fine)
    Q_fine = cessi_Q(sw[0], sw[1])
    dQ_fine = Q_fine - Q0
    # Re-locate exact minimum
    idmin2 = int(np.argmin(dQ_fine))
    tau_min = float(tau_fine[idmin2])
    Q_min = float(Q_fine[idmin2])
    S_min = S_cessi(float(sw[0, idmin2]), float(sw[1, idmin2]), tau_min)

    # Also compute AMOC tipping duration (30% of max vector field norm, as in Appendix B)
    fx = -ALPHA_AMOC * (x - 1.0) - x * Q
    fy = (F0_AMOC + r * tau) - y * Q
    fn = np.sqrt(fx * fx + fy * fy)
    above = np.where(fn > 0.3 * np.max(fn))[0]
    tip_dur_yr = float((tau[above[-1]] - tau[above[0]]) * T_DIFF_YR) if len(above) > 1 else np.nan

    # Estimate local peak curvature numerically on fine grid for cross-check
    dtau = tau_fine[1] - tau_fine[0]
    d2Q_num = (dQ_fine[idmin2 + 1] - 2.0 * dQ_fine[idmin2] + dQ_fine[idmin2 - 1]) / (dtau * dtau)

    # Wait: compute Q_c (fold of Cessi) as well
    def dQ_dF_inv():
        Fs = np.linspace(1.25, 1.32, 200)
        ys = np.linspace(0.24, 1.0, 2000)
        # Steady state: x = (alpha + Q)/(alpha + Q) wait: x = alpha/(alpha + Q), y = F/Q
        # Since alpha=3600 >> Q, solve exact F(y) from x-y = d
        ds = np.linspace(0.1, 0.9, 5000)
        Qs = 1.0 + MU2_AMOC * ds * ds
        xs = ALPHA_AMOC / (ALPHA_AMOC + Qs)
        ys_eq = xs - ds
        Fs_eq = ys_eq * Qs
        i_fc = int(np.argmax(Fs_eq))
        return float(Fs_eq[i_fc]), float(Qs[i_fc])

    F_c, Q_c = dQ_dF_inv()

    return {
        "r": r,
        "x0": x0,
        "y0": y0,
        "Q0": Q0,
        "F_c": F_c,
        "Q_c": Q_c,
        "tau_min": tau_min,
        "Q_min": Q_min,
        "dQ_min": float(Q_min - Q0),
        "Q_off_near": Q_off_near,
        "S_min": S_min,
        "d2Q_num": float(d2Q_num),
        "tip_dur_yr_ref": tip_dur_yr,
        "tau_fine": tau_fine,
        "dQ_fine": dQ_fine,
        "sol_win": sol_win,
        "window": (float(tau_fine[0]), float(tau_fine[-1])),
    }


def schrodinger_unequal_baseline_min_eig(
    t: np.ndarray, b_minus_nu: np.ndarray, sigma0: float, order: int = 2
) -> float:
    """Return inf sigma(L) for L = -d^2/dt^2 + sigma0*(b - nu(t)) with Dirichlet BCs."""
    dt = float(t[1] - t[0])
    qi = sigma0 * b_minus_nu[1:-1]
    n = len(qi)
    if order == 2:
        diag = 2.0 / (dt * dt) + qi
        off = np.full(n - 1, -1.0 / (dt * dt), dtype=float)
        return float(eigh_tridiagonal(diag, off, select="i", select_range=(0, 0), eigvals_only=True)[0])
    from scipy.linalg import eigvals_banded
    c = 1.0 / (12.0 * dt * dt)
    ab = np.zeros((3, n), dtype=float)
    ab[0, 2:] = c
    ab[1, 1:] = -16.0 * c
    ab[2, :] = 30.0 * c + qi
    return float(eigvals_banded(ab, lower=False, select="i", select_range=(0, 0))[0])


def schrodinger_nonuniform_min_eig(t: np.ndarray, b_minus_nu: np.ndarray, sigma0: float) -> float:
    """Return inf sigma(L) for L = -d^2/dt^2 + sigma0*(b - nu(t)) on a possibly
    non-uniform grid t using mass-lumped P1 finite elements (symmetric tridiagonal,
    Dirichlet BCs at endpoints). Exact 2nd-order in local mesh size h_i."""
    h = np.diff(t)
    q = sigma0 * b_minus_nu[1:-1]
    m = 0.5 * (h[:-1] + h[1:])  # lumped mass diagonal
    inv_sqrt_m = 1.0 / np.sqrt(m)
    k_diag = 1.0 / h[:-1] + 1.0 / h[1:] + m * q
    k_off = -1.0 / h[1:-1]
    diag = k_diag * (inv_sqrt_m * inv_sqrt_m)
    off = k_off * (inv_sqrt_m[:-1] * inv_sqrt_m[1:])
    return float(eigh_tridiagonal(diag, off, select="i", select_range=(0, 0), eigvals_only=True)[0])


def main() -> None:
    fold = find_amazon_forest_fold()
    print("=== AMAZON FOREST FOLD ===")
    for k, v in fold.items():
        print(f"  {k}: {v:.6f}")

    # Reference AMOC trajectory at r = 1e-4 (exact Sinet et al. 2026 Fig. 4c, horizon 6e5 yr -> tau_end=3333.3)
    r = 1e-4
    amoc = compute_amoc_dip_profile(r=r)
    print("\n=== AMOC DIP (r=1e-4) ===")
    for k in ["Q0", "F_c", "Q_c", "tau_min", "Q_min", "dQ_min", "Q_off_near", "S_min", "d2Q_num", "tip_dur_yr_ref"]:
        print(f"  {k}: {amoc[k]:.6f}")

    # Build full trajectory up to tau_R_full = 6e5 / 180 = 3333.33 (matching Fig. 4c horizon of arXiv:2602.19696)
    tau_min = amoc["tau_min"]
    tau_L = tau_min - 10.0
    tau_R_full = 6.0e5 / T_DIFF_YR  # 3333.33
    sol_tail = solve_ivp(
        lambda tau, s: [
            -ALPHA_AMOC * (s[0] - 1.0) - s[0] * cessi_Q(s[0], s[1]),
            (F0_AMOC + r * tau) - s[1] * cessi_Q(s[0], s[1]),
        ],
        (amoc["window"][1], tau_R_full),
        amoc["sol_win"].sol(amoc["window"][1]),
        method="Radau", rtol=1e-12, atol=1e-14, max_step=5.0, dense_output=True,
    )
    tau_tail = np.linspace(amoc["window"][1], tau_R_full, 2001)
    st = sol_tail.sol(tau_tail)
    u_tail = amoc["Q0"] - cessi_Q(st[0], st[1])

    tau_fine = np.concatenate([amoc["tau_fine"], tau_tail[1:]])
    u_fine = np.concatenate([-amoc["dQ_fine"], u_tail[1:]])
    u_max = float(np.max(u_fine))
    u_off_end = float(u_fine[-1])
    delta = fold["delta"]
    sigma0 = fold["sigma0_a1"]
    F_sinet = fold["F_a1"]
    gamma_no_ov = delta / u_max
    gamma_asym_fold = delta / u_off_end

    print(f"  u_max = {u_max:.5f}, u_end(tau={tau_R_full:.1f}, 6e5 yr) = {u_off_end:.5f}")
    print(f"  gamma_no_overshoot = {gamma_no_ov:.6f}")
    print(f"  gamma_post_dip_crosses_fold (6e5 yr) = {gamma_asym_fold:.6f}")

    from scipy.interpolate import CubicSpline
    u_cs = CubicSpline(tau_fine, u_fine)
    def u_func_tau(tau_arr):
        return u_cs(tau_arr)

    # Non-uniform graded mesh: very fine around dip [-10, +40], smoothly graded out to tau_R_full
    def make_tau_mesh(N_core: int = 1201, N_tail: int = 400, tau_R: float = tau_R_full) -> np.ndarray:
        g_core = np.linspace(tau_L, tau_min + 40.0, N_core)
        g_tail = tau_min + 40.0 + (tau_R - (tau_min + 40.0)) * np.linspace(0.0, 1.0, N_tail + 1)[1:] ** 2
        return np.concatenate([g_core, g_tail])

    tau_R = tau_R_full
    eps_list = [0.001, 0.002, 1.0 / 180.0, 0.01, 0.015, 0.02, 0.03, 0.045]

    def gamma_sinet_res31(eps: float) -> float:
        def eq(g):
            return F_sinet * (g * u_max - delta) / np.sqrt(g * eps * eps * amoc["S_min"]) - 1.0
        return float(brentq(eq, gamma_no_ov + 1e-12, gamma_no_ov * 10.0, rtol=1e-12))

    def gamma_theorem1(eps: float, N: int = 1201, order: int = 4) -> float:
        tau_g = make_tau_mesh(N_core=N, N_tail=max(400, N // 3))
        t_fast = (tau_g - tau_min) / eps
        u_g = u_func_tau(tau_g)
        def eq(g):
            return schrodinger_nonuniform_min_eig(t_fast, delta - g * u_g, sigma0)
        hi = min(gamma_no_ov * 2.5, delta / float(u_g[-1]) - 1e-5)
        if eq(hi) > 0:
            return float("nan")
        return float(brentq(eq, gamma_no_ov, hi, rtol=1e-9))

    # Exact 1D quasi-steady nonlinear Amazon ODE (no quadratic truncation, no P-lag)
    def tips_1d_qs(eps: float, gamma: float, rtol: float = 1e-9) -> bool:
        t0 = (tau_L - tau_min) / eps
        t1 = (tau_R - tau_min) / eps
        def rhs(t, T):
            Pd_eff = P_D - gamma * float(u_cs(tau_min + eps * t))
            return [amazon_1d_rhs(T[0], Pd_eff)]
        def ev(t, T):
            return T[0] - 58.0
        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(rhs, (t0, t1), [fold["T_ref"]], method="Radau", rtol=rtol, atol=rtol * 1e-2, events=ev)
        return len(sol.t_events[0]) > 0 or sol.y[0, -1] < 58.0

    # Exact 2D Amazon (P, T) forced by exact AMOC trajectory u(tau) (includes P-lag rP=1)
    def tips_2d_amazon(eps: float, gamma: float, rtol: float = 1e-9) -> bool:
        t0 = (tau_L - tau_min) / eps
        t1 = (tau_R - tau_min) / eps
        P_init = P_D - gamma * float(u_cs(tau_L)) + B_F * fold["T_ref"] / K_TREE
        def rhs(t, s):
            P, T = s
            u_val = float(u_cs(tau_min + eps * t))
            dP = R_P * (P_D - gamma * u_val + B_F * T / K_TREE - P)
            dT = amazon_T_rhs(T, P)
            return [dP, dT]
        def ev(t, s):
            return s[1] - 58.0
        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(rhs, (t0, t1), [P_init, fold["T_ref"]], method="Radau", rtol=rtol, atol=rtol * 1e-2, events=ev)
        return len(sol.t_events[0]) > 0 or sol.y[1, -1] < 58.0

    # Full 4D coupled AMOC-Amazon ODE (sanity cross-check at selected eps)
    def tips_4d_full(eps: float, gamma: float, rtol: float = 1e-9) -> bool:
        s_init = amoc["sol_win"].sol(tau_L)
        u_init = amoc["Q0"] - float(cessi_Q(s_init[0], s_init[1]))
        P_init = P_D - gamma * u_init + B_F * fold["T_ref"] / K_TREE
        def rhs(tau, s):
            x, y, P, T = s
            Q = cessi_Q(x, y)
            dx = -ALPHA_AMOC * (x - 1.0) - x * Q
            dy = (F0_AMOC + r * tau) - y * Q
            dP = R_P * (P_D + gamma * (Q - amoc["Q0"]) + B_F * T / K_TREE - P) / eps
            dT = amazon_T_rhs(T, P) / eps
            return [dx, dy, dP, dT]
        def ev(tau, s):
            return s[3] - 58.0
        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(rhs, (tau_L, tau_R), [s_init[0], s_init[1], P_init, fold["T_ref"]],
                        method="Radau", rtol=rtol, atol=rtol * 1e-2, events=ev)
        return len(sol.t_events[0]) > 0 or sol.y[3, -1] < 58.0

    def bisect_gamma(pred, lo: float, hi: float, rtol: float = 1e-6) -> float:
        assert not pred(lo), f"lo={lo} already tips"
        assert pred(hi), f"hi={hi} does not tip"
        while (hi - lo) / (0.5 * (hi + lo)) > rtol:
            mid = 0.5 * (lo + hi)
            if pred(mid):
                hi = mid
            else:
                lo = mid
        return float(0.5 * (lo + hi))

    rows = []
    print("\n=== AMOC -> AMAZON SAFE/UNSAFE BOUNDARY gamma_c(eps) (r=1e-4) ===")
    print("  eps      dur_yr  g_4D     g_2D     g_1Dqs   g_Thm1   g_Res31  Thm1_err  Res31_err  parab/nonp  nl_gap")
    for eps in eps_list:
        g_res31 = gamma_sinet_res31(eps)
        g_thm1 = gamma_theorem1(eps, N=3001, order=4)
        hi_ode = min(gamma_no_ov * 1.6, (g_thm1 * 1.25 if np.isfinite(g_thm1) else gamma_no_ov * 1.6))
        g_1d = bisect_gamma(lambda g, eps=eps: tips_1d_qs(eps, g), gamma_no_ov, hi_ode, rtol=1e-5)
        g_2d = bisect_gamma(lambda g, eps=eps: tips_2d_amazon(eps, g), max(gamma_no_ov, g_1d - 0.02), min(hi_ode, g_1d + 0.04), rtol=1e-5)
        g_4d = bisect_gamma(lambda g, eps=eps: tips_4d_full(eps, g), max(gamma_no_ov, g_2d - 0.01), g_2d + 0.01, rtol=1e-5)

        # Also check exact bounds at g = g_2d (subtract asymptotic tail? Use excess above u_end)
        # Note: for Theorem 1 with unequal baselines, the safe-peak ratio is gamma*u_max/delta.
        # Compute Theorem 1 with sigma0_1d_qs too for isolating the 1D vs 2D local-curvature difference
        tau_g = make_tau_mesh(N_core=1201, N_tail=400)
        t_fast = (tau_g - tau_min) / eps
        u_g = u_func_tau(tau_g)
        g_thm1_1d = float(brentq(
            lambda g: schrodinger_nonuniform_min_eig(t_fast, delta - g * u_g, fold["sigma0_1d_qs"]),
            gamma_no_ov, min(gamma_no_ov * 2.0, delta / float(u_g[-1]) - 1e-5), rtol=1e-9,
        ))
        # Local excess above baseline u_off_end for analytic safe/trigger comparison
        d_eff = delta - g_2d * u_off_end
        if d_eff > 0:
            p_excess = g_2d * np.maximum(u_g - u_off_end, 0.0)
            # analytic_bounds requires uniform grid; resample on uniform core grid
            tau_u = np.linspace(tau_L, tau_R_full, 4001)
            t_fu = (tau_u - tau_min) / eps
            p_eu = g_2d * np.maximum(u_func_tau(tau_u) - u_off_end, 0.0)
            b_2d = analytic_bounds(t_fu, p_eu, d_eff, sigma0)
        else:
            b_2d = {"note": "post-dip baseline below fold at tau_R_full"}

        err_thm1 = (g_thm1 - g_4d) / g_4d
        err_res31 = (g_res31 - g_4d) / g_4d
        # Error decomposition (excess overshoot above gamma_no_ov!):
        #   Res31 - 4D = (Res31 - Thm1) [parabolic profile error]
        #              + (Thm1 - 1Dqs)  [global Amazon nonlinearity + P-elimination]
        #              + (1Dqs - 2D)    [P-lag]
        #              + (2D - 4D)      [interp error ~ 0]
        dur_yr = amoc["tip_dur_yr_ref"] * (1.0 / 180.0) / eps
        rows.append({
            "eps": float(eps),
            "amoc_tip_dur_yr": float(dur_yr),
            "gamma_4d_full": float(g_4d),
            "gamma_2d_amazon": float(g_2d),
            "gamma_1d_qs": float(g_1d),
            "gamma_thm1_2d": float(g_thm1),
            "gamma_thm1_1d_qs": float(g_thm1_1d),
            "gamma_res31_sinet": float(g_res31),
            "gamma_no_overshoot": float(gamma_no_ov),
            "rel_err_thm1": float(err_thm1),
            "rel_err_res31": float(err_res31),
            "excess_ratio_thm1_to_res31": float((g_thm1 - gamma_no_ov) / (g_res31 - gamma_no_ov)),
            "excess_ratio_4d_to_res31": float((g_4d - gamma_no_ov) / (g_res31 - gamma_no_ov)),
            "excess_ratio_4d_to_thm1": float((g_4d - gamma_no_ov) / (g_thm1 - gamma_no_ov)),
            "decomp_parabola": float(g_res31 - g_thm1),
            "decomp_nonlin_and_plag_local": float(g_thm1 - g_1d),
            "decomp_plag_full": float(g_1d - g_2d),
            "decomp_interp": float(g_2d - g_4d),
            "bounds_at_g2d": b_2d,
        })
        print(f"  {eps:7.4f}  {dur_yr:6.1f}  {g_4d:.5f}  {g_2d:.5f}  {g_1d:.5f}  {g_thm1:.5f}  {g_res31:.5f}  "
              f"{err_thm1:+8.2%}  {err_res31:+9.2%}  {g_res31-g_thm1:+10.5f}  {g_thm1-g_1d:+8.5f}")

    # Convergence check at eps = 0.045 (hardest case) for non-uniform FE mesh size
    eps_chk = 0.045
    conv_rows = []
    for N in [401, 801, 1601, 3201]:
        gc = gamma_theorem1(eps_chk, N=N)
        conv_rows.append({"N_core": N, "gamma_thm1_eps045": float(gc)})
    # Tolerance convergence for 4D ODE at eps = 0.045
    ode_conv = []
    for rtol in [1e-7, 1e-9, 1e-11]:
        g4 = bisect_gamma(lambda g: tips_4d_full(eps_chk, g, rtol=rtol), gamma_no_ov, gamma_no_ov * 1.4, rtol=1e-6)
        ode_conv.append({"rtol": rtol, "gamma_4d_eps045": float(g4)})

    # Also test faster forcing rate r = 1e-2 (Fig. D.1 of arXiv:2602.19696) at eps = 1/180, 0.02, 0.045
    amoc_r2 = compute_amoc_dip_profile(r=1e-2)
    tau_fine2 = amoc_r2["tau_fine"]
    u_fine2 = -amoc_r2["dQ_fine"]
    tau_min2 = amoc_r2["tau_min"]
    u_max2 = float(np.max(u_fine2))
    g_no2 = delta / u_max2
    r2_rows = []
    for eps in [1.0 / 180.0, 0.02, 0.045]:
        tau_g = np.linspace(tau_min2 - 10.0, tau_min2 + 35.0, 3001)
        t_fast = (tau_g - tau_min2) / eps
        u_g = np.interp(tau_g, tau_fine2, u_fine2)
        g_t1 = float(brentq(
            lambda g: schrodinger_unequal_baseline_min_eig(t_fast, delta - g * u_g, sigma0, order=4),
            g_no2, min(g_no2 * 3.0, delta / float(u_g[-1]) - 1e-5), rtol=1e-9,
        ))
        g_r31 = float(brentq(
            lambda g: F_sinet * (g * u_max2 - delta) / np.sqrt(g * eps * eps * amoc_r2["S_min"]) - 1.0,
            g_no2 + 1e-12, g_no2 * 10.0, rtol=1e-12,
        ))
        def tips_4d_r2(g, eps=eps):
            tL, tR = tau_min2 - 10.0, tau_min2 + 35.0
            s_i = amoc_r2["sol_win"].sol(tL)
            u_i = amoc_r2["Q0"] - float(cessi_Q(s_i[0], s_i[1]))
            P_i = P_D - g * u_i + B_F * fold["T_ref"] / K_TREE
            def rhs(tau, s):
                x, y, P, T = s
                Q = cessi_Q(x, y)
                return [
                    -ALPHA_AMOC * (x - 1.0) - x * Q,
                    (F0_AMOC + 1e-2 * tau) - y * Q,
                    R_P * (P_D + g * (Q - amoc_r2["Q0"]) + B_F * T / K_TREE - P) / eps,
                    amazon_T_rhs(T, P) / eps,
                ]
            ev = lambda tau, s: s[3] - 58.0
            ev.terminal = True
            ev.direction = -1
            sol = solve_ivp(rhs, (tL, tR), [s_i[0], s_i[1], P_i, fold["T_ref"]],
                            method="Radau", rtol=1e-10, atol=1e-12, max_step=0.05, events=ev)
            return len(sol.t_events[0]) > 0 or sol.y[3, -1] < 58.0
        g4 = bisect_gamma(tips_4d_r2, g_no2, g_no2 * 1.6, rtol=1e-5)
        r2_rows.append({
            "eps": float(eps),
            "gamma_4d": float(g4),
            "gamma_thm1": float(g_t1),
            "gamma_res31": float(g_r31),
            "rel_err_thm1": float((g_t1 - g4) / g4),
            "rel_err_res31": float((g_r31 - g4) / g4),
        })

    out = {
        "amazon_fold": fold,
        "amoc_dip_r1e4": {k: v for k, v in amoc.items() if k not in ("tau_fine", "dQ_fine", "sol_win")},
        "gamma_c_r1e4": rows,
        "convergence_thm1_eps045": conv_rows,
        "convergence_ode_eps045": ode_conv,
        "gamma_c_r1e2": r2_rows,
    }
    path = os.path.join(OUT_DIR, "02_amoc_amazon.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print("\n=== CONVERGENCE (eps=0.045) ===")
    print("  Thm1 N:", conv_rows)
    print("  ODE rtol:", ode_conv)
    print("\n=== FASTER FORCING r=1e-2 ===")
    for rr in r2_rows:
        print(f"  eps={rr['eps']:.4f}  4D={rr['gamma_4d']:.5f}  Thm1={rr['gamma_thm1']:.5f} ({rr['rel_err_thm1']:+.2%})  "
              f"Res31={rr['gamma_res31']:.5f} ({rr['rel_err_res31']:+.2%})")
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()
