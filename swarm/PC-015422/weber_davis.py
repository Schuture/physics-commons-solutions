"""Exact 1D axisymmetric polytropic Weber-Davis (1967) + Sakurai flux-tube (B_r ~ r^-s) wind solver.

Reduces the full trans-magnetosonic (slow, Alfven, fast) critical-point problem to a 2D root-find
in (log x0, log M0) with exact pointwise Bernoulli branch inversion (machine-precision conservation
of E, k, Omega_F, and L = Omega * r_A^2), plus independent ODE verification via solve_ivp.

Physical inputs:
  (gamma, s, f_rot, theta0, sigma0)
where:
  gamma  : polytropic index (gamma >= 1.0; gamma == 1.0 is isothermal)
  s      : flux-tube expansion exponent, B_r(r) = B_0 (r_0 / r)^s  (s=2 exact split-monopole)
  f_rot  : Omega * r_0 / v_K0,  with v_K0 = sqrt(G M / r_0)
  theta0 : a_0^2 / v_K0^2 = gamma * k_B T_0 / (mu * v_K0^2)  (base sound speed squared ratio)
  sigma0 : v_A0^2 / v_K0^2 = B_0^2 / (4 pi rho_0 v_K0^2)      (base Alfven speed squared ratio)

Dimensionless variables normalized to Alfven point (r_A, u_A, rho_A):
  x = r / r_A,  y = u / u_A,  M^2 = y * x^s = rho_A / rho
  g_A = G M / (r_A u_A^2),  omega_A = Omega r_A / u_A,  beta_A = a_A^2 / u_A^2
  x_0 = r_0 / r_A,  M_0^2 = y_0 * x_0^s = rho_A / rho_0
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq, root, least_squares


def _h_tilde(M2: float | np.ndarray, beta_A: float, gamma: float) -> float | np.ndarray:
    """Dimensionless enthalpy h / u_A^2 as a function of M^2 = rho_A / rho."""
    if abs(gamma - 1.0) < 1e-12:
        return -beta_A * np.log(M2)
    return beta_A / (gamma - 1.0) * M2 ** (1.0 - gamma)


def _a2_tilde(M2: float | np.ndarray, beta_A: float, gamma: float) -> float | np.ndarray:
    """Dimensionless adiabatic sound speed squared a^2 / u_A^2."""
    if abs(gamma - 1.0) < 1e-12:
        return beta_A if np.isscalar(M2) else np.full_like(M2, beta_A, dtype=float)
    return beta_A * M2 ** (1.0 - gamma)


def _phi_term(x: float | np.ndarray, M2: float | np.ndarray, omega_A: float) -> float | np.ndarray:
    """(1/2) * ((v_phi - Omega r) / u_A)^2 in H_eff (singular 0/0 at x=1, M2=1)."""
    num = M2 * (1.0 / x - x)
    den = M2 - 1.0
    return 0.5 * omega_A**2 * (num / den) ** 2


def H_eff(x: float, y: float, omega_A: float, beta_A: float, g_A: float, gamma: float, s: float) -> float:
    """Co-rotating-frame dimensionless Bernoulli potential H_eff = (E - Omega^2 r_A^2) / u_A^2."""
    M2 = y * x**s
    return float(
        0.5 * y**2
        + _phi_term(x, M2, omega_A)
        - 0.5 * omega_A**2 * x**2
        + _h_tilde(M2, beta_A, gamma)
        - g_A / x
    )


def dH_dy(x: float, y: float, omega_A: float, beta_A: float, g_A: float, gamma: float, s: float) -> float:
    """Exact partial derivative d H_eff / d y (vanishes at slow and fast magnetosonic points)."""
    M2 = y * x**s
    a2 = _a2_tilde(M2, beta_A, gamma)
    xm = 1.0 / x - x
    mag = omega_A**2 * M2**2 * xm**2 / (M2 - 1.0) ** 3
    return float((y**2 - a2 - mag) / y)


def dH_dx(x: float, y: float, omega_A: float, beta_A: float, g_A: float, gamma: float, s: float) -> float:
    """Exact partial derivative d H_eff / d x (vanishes together with dH_dy at critical points)."""
    M2 = y * x**s
    a2 = _a2_tilde(M2, beta_A, gamma)
    xm = 1.0 / x - x
    dxm = -1.0 / (x * x) - 1.0
    dM2_dx = s * M2 / x
    # d/dx [0.5 * omega_A^2 * (M2*xm / (M2-1))^2]
    q = M2 * xm / (M2 - 1.0)
    dq_dx = (M2 * dxm) / (M2 - 1.0) - xm * dM2_dx / (M2 - 1.0) ** 2
    dphi_dx = omega_A**2 * q * dq_dx
    # d/dx [h_tilde(M2)] = -a2 * d(ln M2)/dx = -a2 * s / x
    dh_dx = -a2 * s / x
    return float(dphi_dx - omega_A**2 * x + dh_dx + g_A / (x * x))


def H_eff_at_alfven(q_slope: float, omega_A: float, beta_A: float, g_A: float, gamma: float, s: float) -> float:
    """Exact L'Hopital limit of H_eff at (x=1, y=1) with slope q_slope = dy/dx|_1."""
    return float(0.5 + 2.0 * omega_A**2 / (q_slope + s) ** 2 - 0.5 * omega_A**2 + _h_tilde(1.0, beta_A, gamma) - g_A)


def find_critical_point(
    branch: str,
    omega_A: float,
    beta_A: float,
    g_A: float,
    gamma: float,
    s: float,
    init_guess: tuple[float, float] | None = None,
) -> tuple[float, float, float] | None:
    """Find slow (x < 1, M^2 < 1) or fast (x > 1, M^2 > 1) critical saddle point (x_c, y_c, H_c).

    Uses exact 1D reduction: for a given x, dH_dy(x, y) = 0 has a UNIQUE root in M^2 in (0, 1)
    for the slow branch and a UNIQUE root in M^2 in (1, inf) for the fast branch!
    Then dH_dx(x, y*(x)) = 0 is solved robustly by bracketing + brentq in log(x).
    """
    def y_of_x(x: float) -> float:
        # Solve f(M2) = y^2 - a2(M2) - omega_A^2 * M2^2 * (1/x-x)^2 / (M2-1)^3 = 0
        # where y = M2 * x^-s
        x_ms = x ** (-s)
        xm2 = (1.0 / x - x) ** 2

        def fm(M2: float) -> float:
            y = M2 * x_ms
            a2 = _a2_tilde(M2, beta_A, gamma)
            if branch == "slow":
                # (M2-1)^3 < 0 => -mag > 0
                mag = omega_A**2 * M2**2 * xm2 / (M2 - 1.0) ** 3
                return float(y * y - a2 - mag)
            else:
                mag = omega_A**2 * M2**2 * xm2 / (M2 - 1.0) ** 3
                return float(y * y - a2 - mag)

        if branch == "slow":
            # As M2 -> 0+, fm -> -a2(0) <= 0; as M2 -> 1-, fm -> +inf.
            def ft(t: float) -> float:
                if t > 30.0:
                    M2 = 1.0 - np.exp(-t)
                elif t < -30.0:
                    M2 = np.exp(t)
                else:
                    et = np.exp(t)
                    M2 = et / (1.0 + et)
                return fm(M2)

            # Fast bisection/secant bracket using adaptive bounds
            t_lo = -20.0
            f_lo = ft(t_lo)
            while f_lo >= 0.0 and t_lo > -160.0:
                t_lo -= 20.0
                f_lo = ft(t_lo)
            t_hi = 10.0
            f_hi = ft(t_hi)
            while f_hi <= 0.0 and t_hi < 33.0:
                t_hi += 5.0
                f_hi = ft(t_hi)
            if not (np.isfinite(f_lo) and np.isfinite(f_hi)) or f_lo * f_hi > 0.0:
                return np.nan
            t_sol = brentq(ft, t_lo, t_hi, xtol=1e-11, rtol=1e-11, maxiter=80)
            M2_sol = (1.0 - np.exp(-t_sol)) if t_sol > 30.0 else (np.exp(t_sol) / (1.0 + np.exp(t_sol)))
            return float(M2_sol * x_ms)
        else:
            # Fast branch: M2 in (1, inf). As M2 -> 1+, fm -> -inf; as M2 -> +inf, fm -> +inf.
            def ft(u: float) -> float:
                return fm(1.0 + np.exp(min(u, 80.0)))

            u_lo = -10.0
            f_lo = ft(u_lo)
            while f_lo >= 0.0 and u_lo > -32.0:
                u_lo -= 5.0
                f_lo = ft(u_lo)
            u_hi = 4.0
            f_hi = ft(u_hi)
            while f_hi <= 0.0 and u_hi < 60.0:
                u_hi += 6.0
                f_hi = ft(u_hi)
            if not (np.isfinite(f_lo) and np.isfinite(f_hi)) or f_lo * f_hi > 0.0:
                return np.nan
            u_sol = brentq(ft, u_lo, u_hi, xtol=1e-11, rtol=1e-11, maxiter=80)
            M2_sol = 1.0 + np.exp(u_sol)
            return float(M2_sol * x_ms)

    def gx(lx: float) -> float:
        x = np.exp(lx)
        y = y_of_x(x)
        if not np.isfinite(y):
            return np.nan
        return dH_dx(x, y, omega_A, beta_A, g_A, gamma, s)

    if branch == "slow":
        # Cover both far sub-Alfvenic (low-beta: sonic point) and very close to x=1^- (high-beta: slow -> Alfven)
        grid = np.concatenate([
            np.linspace(-9.0, -0.6, 16),
            np.linspace(-0.5, -0.02, 14),
            np.log(1.0 - np.geomspace(1.5e-2, 1e-8, 16)),
        ])
    else:
        grid = np.concatenate([
            np.log(1.0 + np.geomspace(1e-8, 1.5e-2, 14)),
            np.linspace(0.02, 0.5, 12),
            np.linspace(0.6, 12.0, 22),
        ])

    # Fast local check if init_guess supplied
    if init_guess is not None:
        lx0 = float(np.log(init_guess[0]))
        if (branch == "slow" and lx0 < -1e-7) or (branch == "fast" and lx0 > 1e-7):
            span = 0.12
            a = min(lx0 - span, -1e-7) if branch == "slow" else max(lx0 - span, 1e-7)
            b = min(lx0 + span, -1e-7) if branch == "slow" else max(lx0 + span, 1e-7)
            fa, fb = gx(a), gx(b)
            if np.isfinite(fa) and np.isfinite(fb) and fa * fb <= 0:
                lx_c = brentq(gx, a, b, xtol=1e-12, rtol=1e-12, maxiter=80)
                xc = float(np.exp(lx_c))
                yc = y_of_x(xc)
                return xc, yc, H_eff(xc, yc, omega_A, beta_A, g_A, gamma, s)

    def _best_bracket(pts):
        for lx1, lx2 in pts:
            v1, v2 = gx(lx1), gx(lx2)
            if np.isfinite(v1) and np.isfinite(v2) and v1 * v2 <= 0.0:
                lx_c = brentq(gx, lx1, lx2, xtol=1e-12, rtol=1e-12, maxiter=80)
                xc = float(np.exp(lx_c))
                yc = y_of_x(xc)
                return xc, yc, H_eff(xc, yc, omega_A, beta_A, g_A, gamma, s)
        return None

    if branch == "fast":
        return _best_bracket(list(zip(grid[:-1], grid[1:])))
    else:
        return _best_bracket(list(zip(grid[-2::-1], grid[-1:0:-1])))


def _derive_alfven_params(
    log_x0: float, log_M0: float, f_rot: float, theta0: float, sigma0: float, gamma: float, s: float
) -> tuple[float, float, float, float, float]:
    """From (log_x0, log_M0) and physical (f_rot, theta0, sigma0), return (x0, M0, g_A, omega_A, beta_A).

    Exact identities (verified symbolically):
      x0 = r_0 / r_A,  M0^2 = 4 pi rho_0 u_0^2 / B_0^2 = rho_A / rho_0 = y0 * x0^s
      sigma0 = v_A0^2 / v_K0^2 = y0 * x0^(-s) / (g_A / x0) = M0^2 * x0^(1 - 2s) / g_A
      => g_A = M0^2 * x0^(1 - 2s) / sigma0
      => omega_A = f_rot * sqrt(g_A) * x0^(-3/2)
      => beta_A = theta0 * (g_A / x0) * M0^(2*(gamma - 1))
    """
    x0 = float(np.exp(log_x0))
    M0 = float(np.exp(log_M0))
    g_A = M0**2 * x0 ** (1.0 - 2.0 * s) / sigma0
    omega_A = f_rot * np.sqrt(g_A) * x0 ** (-1.5)
    beta_A = theta0 * (g_A / x0) * M0 ** (2.0 * (gamma - 1.0))
    return x0, M0, g_A, omega_A, beta_A


def bead_on_wire_barrier(f_rot: float) -> float:
    """Exact dimensionless corotation potential barrier (Phi_eff(r_co) - Phi_eff(r_0)) / v_K0^2."""
    if f_rot <= 0.0:
        return 1.0
    if f_rot >= 1.0:
        return 0.0
    return float(1.0 + 0.5 * f_rot**2 - 1.5 * f_rot ** (2.0 / 3.0))


def solve_rigid_field_wind(gamma: float, s: float, f_rot: float, theta0: float) -> dict[str, float]:
    """Exact B -> infinity ('bead on a wire') rotating polytropic wind along A(r) ~ r^s.

    Useful both as the strong-B physical asymptote and as an ultra-accurate initial guess
    for solve_weber_davis!
    Momentum eq: u du/dr + (1/rho) dP/dr + GM/r^2 - Omega^2 r = 0,  rho u r^s = const.
    Critical point r_s: a_s^2 * s / r_s = 1/r_s^2 - f_rot^2 * r_s  (normalized to r_0=1, v_K0=1).
    """
    dphi = bead_on_wire_barrier(f_rot)
    if gamma > 1.0 and theta0 / (gamma - 1.0) <= dphi:
        return {"success": False, "reason": "bound_below_corotation_barrier", "barrier": dphi, "h0": theta0 / (gamma - 1.0)}

    r_co = f_rot ** (-2.0 / 3.0) if f_rot > 0 else np.inf
    def h(rr: float) -> float:
        return theta0 * np.log(rr) if abs(gamma - 1.0) < 1e-12 else theta0 / (gamma - 1.0) * rr ** (gamma - 1.0)
    def phi(r: float) -> float:
        return -1.0 / r - 0.5 * f_rot**2 * r**2

    def crit_res(lr: float) -> float:
        rs = np.exp(lr)
        as2 = (rs / s) * (1.0 / rs**2 - f_rot**2 * rs)
        if as2 <= 0.0:
            return 1e9
        us = np.sqrt(as2)
        if abs(gamma - 1.0) < 1e-12:
            return as2 - theta0
        rho_r = (as2 / theta0) ** (1.0 / (gamma - 1.0))
        u0 = us * rho_r * rs**s
        if u0 >= np.sqrt(theta0):
            return 1e9
        LHS = 0.5 * u0**2 + h(1.0) + phi(1.0)
        RHS = 0.5 * as2 + h(rho_r) + phi(rs)
        return LHS - RHS

    if abs(gamma - 1.0) < 1e-12:
        # Exact root of (1/r - f^2 r^2)/s = theta0 for r in [1, r_co]
        r_hi = min(r_co * 0.999999, 1e6)
        def fis(r: float) -> float:
            return (1.0 / r - f_rot**2 * r**2) / s - theta0
        if fis(1.0) < 0.0:
            rs = 1.0
        else:
            rs = float(brentq(fis, 1.0, r_hi, xtol=1e-13))
        us = np.sqrt(theta0)
        rhs = 0.5 * us**2 - theta0 * np.log(us * rs**s) + phi(rs) - phi(1.0)
        u0 = float(np.exp(brentq(lambda lu: 0.5 * np.exp(2 * lu) - theta0 * lu - rhs, -200.0, np.log(us) - 1e-9, xtol=1e-12)))
        return {"success": True, "rs_r0": rs, "u0_vK0": u0, "us_vK0": float(us)}

    r_hi = min(r_co * 0.999999, 1e4)
    grid = np.linspace(np.log(1.0001), np.log(r_hi), 180)
    vals = [crit_res(lr) for lr in grid]
    for k in range(len(grid) - 1):
        if np.isfinite(vals[k]) and np.isfinite(vals[k + 1]) and vals[k] < 1e8 and vals[k + 1] < 1e8 and vals[k] * vals[k + 1] <= 0:
            rs = float(np.exp(brentq(crit_res, grid[k], grid[k + 1], xtol=1e-12)))
            as2 = (rs / s) * (1.0 / rs**2 - f_rot**2 * rs)
            us = np.sqrt(as2)
            rho_r = (as2 / theta0) ** (1.0 / (gamma - 1.0))
            u0 = float(us * rho_r * rs**s)
            return {"success": True, "rs_r0": rs, "u0_vK0": u0, "us_vK0": float(us)}
    # Check if critical point fell below r_0 (already thermally/centrifugally unbound at base)
    return {"success": False, "reason": "no_rigid_critical_point", "barrier": dphi, "h0": theta0 / (gamma - 1.0)}


def solve_weber_davis(
    gamma: float,
    s: float,
    f_rot: float,
    theta0: float,
    sigma0: float,
    init: tuple[float, float] | None = None,
) -> dict[str, float]:
    """Solve exact 1D Weber-Davis / flux-tube wind for dimensionless base parameters.

    Returns dict with success flag, r_A/r_0, r_s/r_0, r_f/r_0, M0, u0/v_K0, u_A/v_K0, v_inf/v_K0,
    specific angular momentum L/(r_0 v_K0), dimensionless energies, and Alfven params.
    """
    # Exact rigid-field thermodynamic pre-check (if gamma>1 and enthalpy < corotation barrier,
    # even B -> inf cannot launch a steady wind unless super-Alfvenic/shocked!)
    dphi = bead_on_wire_barrier(f_rot)
    if gamma > 1.0 and theta0 / (gamma - 1.0) <= dphi * 0.999999:
        return {
            "success": False,
            "res_norm": np.inf,
            "reason": "bound_below_corotation_barrier",
            "barrier": dphi,
            "h0": float(theta0 / (gamma - 1.0)),
        }

    # Fast cached guesses for critical points across root iterations
    cache = {"s": None, "f": None}

    # Reject trivial underflow in root search
    def residuals(p: np.ndarray) -> np.ndarray:
        lx0, lM0 = float(p[0]), float(p[1])
        if lx0 >= -1e-6 or lx0 < -8.0 or lM0 >= -1e-6 or lM0 < -25.0:
            return np.array([1e6, 1e6])
        x0, M0, g_A, omega_A, beta_A = _derive_alfven_params(lx0, lM0, f_rot, theta0, sigma0, gamma, s)
        if g_A < 1e-12 or M0 < 1e-11:
            return np.array([1e6, 1e6])
        y0 = M0**2 * x0 ** (-s)
        H0 = H_eff(x0, y0, omega_A, beta_A, g_A, gamma, s)
        cs = find_critical_point("slow", omega_A, beta_A, g_A, gamma, s, init_guess=cache["s"])
        cf = find_critical_point("fast", omega_A, beta_A, g_A, gamma, s, init_guess=cache["f"])
        if cs is None or cf is None:
            return np.array([1e5, 1e5])
        cache["s"] = (cs[0], cs[1])
        cache["f"] = (cf[0], cf[1])
        xs, ys, Hs = cs
        xf, yf, Hf = cf
        if not (x0 < xs < 1.0 < xf):
            pen = max(0.0, x0 - xs) * 1e4 + max(0.0, xs - 1.0) * 1e4 + max(0.0, 1.0 - xf) * 1e4
            return np.array([Hs - H0 + pen, Hf - H0 + pen])
        esc = max(abs(H0), g_A, beta_A, 1.0)
        return np.array([(Hs - H0) / esc, (Hf - H0) / esc])

    guesses = []
    if init is not None:
        guesses.append(np.array([np.log(init[0]), np.log(init[1])]))
    # If rigorous rigid-field u0 > sqrt(sigma0), the base is already super-Alfvenic (hydro-dominated)!
    rig = solve_rigid_field_wind(gamma, s, f_rot, theta0)
    if rig.get("success"):
        u0_rig = rig["u0_vK0"]
        M0_rig = u0_rig / np.sqrt(max(sigma0, 1e-30))
        if M0_rig >= 1.0:
            return {
                "success": False,
                "res_norm": np.inf,
                "reason": "super_alfvenic_base_hydro_dominated",
                "u0_rigid": float(u0_rig),
                "M0_rigid": float(M0_rig),
            }
        if 1e-18 < M0_rig < 0.99:
            # Estimate r_A from Michel/rigid balance: u_A ~ max(u_s, (f_rot^2 * sigma0 / u0_rig)^(1/3))
            # and rho_0 u_0 r_0^s = rho_A u_A r_A^s => r_A^s = (sigma0 / (u0_rig * u_A))
            # Wait: exact relation is M0^2 * (uA/u0) * r_A^s = 1 => r_A^s = u0 / (M0^2 * u_A) = sigma0 / (u0 * u_A)
            uA_est = max(rig["us_vK0"], (f_rot**2 * sigma0 / max(u0_rig, 1e-30)) ** (1.0 / 3.0))
            rA_est = (sigma0 / max(u0_rig * uA_est, 1e-30)) ** (1.0 / (2.0 * s - 2.0/3.0 if s > 1 else s))
            # Actually r_A^s = sigma0 / (u0 * u_A) with u_A ~ f_rot * r_A (if super-fast) or (f_rot^2 r_A^2)^(1/3)
            rA_est = float(np.clip((sigma0 / max(u0_rig * uA_est, 1e-30)) ** (1.0 / s), max(rig["rs_r0"] * 1.05, 1.05), 5000.0))
            guesses.append(np.array([-np.log(rA_est), np.log(M0_rig)]))
            for mult in [0.6, 1.8]:
                rA_m = float(np.clip(rA_est * mult, max(rig["rs_r0"] * 1.02, 1.02), 5000.0))
                guesses.append(np.array([-np.log(rA_m), np.log(M0_rig)]))
    # Backup grid
    for rA_guess in [2.0, 6.0, 20.0]:
        for lM_g in [-1.5, -4.0, -8.0]:
            guesses.append(np.array([-np.log(rA_guess), lM_g]))

    best = None
    best_norm = np.inf
    tried = 0
    for g in guesses:
        if tried >= 1 and best_norm < 1e-9:
            break
        cache["s"] = None
        cache["f"] = None
        res = root(residuals, g, method="hybr", tol=1e-11, options={"maxfev": 60})
        nrm = float(np.linalg.norm(res.fun))
        tried += 1
        if nrm < best_norm:
            best_norm = nrm
            best = res
        if best_norm < 1e-9:
            break

    # Fallback least-squares polish if needed
    if best_norm > 1e-8 and best is not None:
        ls = least_squares(
            residuals,
            np.clip(best.x, [-14.0, -40.0], [-1e-4, -1e-4]),
            bounds=([-14.5, -44.0], [-1e-5, -1e-5]),
            xtol=1e-12,
            ftol=1e-12,
        )
        nrm = float(np.linalg.norm(ls.fun))
        if nrm < best_norm:
            best_norm = nrm
            best = ls

    if best is None or best_norm > 1e-6:
        return {"success": False, "res_norm": float(best_norm)}

    lx0, lM0 = float(best.x[0]), float(best.x[1])
    x0, M0, g_A, omega_A, beta_A = _derive_alfven_params(lx0, lM0, f_rot, theta0, sigma0, gamma, s)
    y0 = M0**2 * x0 ** (-s)
    H0 = H_eff(x0, y0, omega_A, beta_A, g_A, gamma, s)
    xs, ys, Hs = find_critical_point("slow", omega_A, beta_A, g_A, gamma, s)
    xf, yf, Hf = find_critical_point("fast", omega_A, beta_A, g_A, gamma, s)

    # Check smooth Alfven crossing slope q = dy/dx|_1
    H_base_A = 0.5 - 0.5 * omega_A**2 + _h_tilde(1.0, beta_A, gamma) - g_A
    diff_A = H0 - H_base_A
    if diff_A <= 0.0:
        return {"success": False, "res_norm": float(best_norm), "reason": "no_smooth_alfven_crossing"}
    q_slope = np.sqrt(2.0 * omega_A**2 / diff_A) - s
    if q_slope <= 0.0:
        return {"success": False, "res_norm": float(best_norm), "reason": "negative_alfven_slope"}

    # Check base lies strictly on sub-slow accelerating branch and no underflow trivial root
    if M0 < 1e-12 or g_A < 1e-12 or not np.isfinite(H0) or x0 < 1e-4:
        return {"success": False, "res_norm": float(best_norm), "reason": "underflow_or_unphysical_rA"}
    if dH_dy(x0, y0, omega_A, beta_A, g_A, gamma, s) >= 0.0:
        return {"success": False, "res_norm": float(best_norm), "reason": "base_not_subslow"}

    # Compute asymptotic terminal velocity v_inf (solving H_eff(x->inf, y) = H0)
    E_tot = H0 + omega_A**2  # inertial-frame energy / u_A^2
    # Check asymptotic energy > 0 (for gamma>1, h->0; for gamma=1, v_inf grows logarithmically)
    rA_r0 = 1.0 / x0
    uA_vK0 = np.sqrt(x0 / g_A)
    u0_vK0 = M0 * np.sqrt(sigma0)
    if gamma > 1.0 and E_tot > 0:
        x_inf = max(1e5, xf * 100.0)
        def finf(y: float) -> float:
            return H_eff(x_inf, y, omega_A, beta_A, g_A, gamma, s) - H0
        y_inf_est = np.sqrt(max(2.0 * E_tot, 1e-6))
        y_lo = max(yf, y_inf_est * 0.05)
        y_hi = max(y_inf_est * 2.0, yf * 10.0, 1.0)
        # Ensure bracket straddles root (at x_inf >> xf, finf(y) crosses 0 from - to + near y_inf)
        while finf(y_lo) > 0.0 and y_lo > yf * 1e-4:
            y_lo *= 0.5
        if finf(y_lo) > 0.0:
            y_lo = yf
        while finf(y_hi) < 0.0 and y_hi < 1e9:
            y_hi *= 2.0
        if finf(y_lo) * finf(y_hi) <= 0.0:
            y_inf = brentq(finf, y_lo, y_hi, xtol=1e-12)
            v_inf_vK0 = y_inf * uA_vK0
        else:
            v_inf_vK0 = y_inf_est * uA_vK0
    elif gamma > 1.0:
        v_inf_vK0 = np.nan
    else:
        v_inf_vK0 = np.nan  # isothermal wind keeps accelerating log(r)

    # Compute dimensionless angular momentum flux per unit mass: L = Omega * r_A^2
    # Relative to base Keplerian specific AM j_K0 = r_0 * v_K0:
    j_w_over_jK0 = f_rot * rA_r0**2
    # Relative to base co-rotating specific AM j_0 = Omega * r_0^2:
    lever_ratio = rA_r0**2
    # Michel velocity: v_M^3 = Omega^2 r_A^2 u_A (for s=2) -> v_M/u_A = omega_A^(2/3)
    v_M_vK0 = (omega_A ** (2.0 / 3.0)) * uA_vK0 if abs(s - 2.0) < 1e-6 else np.nan
    # Base Poynting vs thermal energy flux (per unit mass, normalized by v_K0^2)
    Bphi0_over_B0 = omega_A * (1.0 / x0 - x0) / (M0**2 - 1.0)
    poynt_0_vK02 = -f_rot * M0 * np.sqrt(sigma0) * 0.0  # compute directly from exact formula:
    # -Omega * r_0 * B_r0 * B_phi0 / (4 pi rho_0 u_0) = Omega * (L - r_0 v_phi0) = omega_A^2 * uA_vK0^2 * (x0^2 - 1)/(M0^2 - 1)
    poynt_0_vK02 = omega_A**2 * uA_vK0**2 * (x0**2 - 1.0) / (M0**2 - 1.0)
    E_tot_vK02 = E_tot * uA_vK0**2
    # Thermal+enthalpy+grav energy supplied at base (excluding Poynting/rotational power):
    E_nonmag_drive_vK02 = E_tot_vK02 - poynt_0_vK02

    return {
        "success": True,
        "res_norm": float(best_norm),
        "gamma": float(gamma),
        "s": float(s),
        "f_rot": float(f_rot),
        "theta0": float(theta0),
        "sigma0": float(sigma0),
        "x0": x0,
        "y0": y0,
        "M0": M0,
        "rA_r0": rA_r0,
        "rs_r0": xs / x0,
        "rf_r0": xf / x0,
        "xs": xs,
        "ys": ys,
        "xf": xf,
        "yf": yf,
        "g_A": g_A,
        "omega_A": omega_A,
        "beta_A": beta_A,
        "q_slope": float(q_slope),
        "u0_vK0": float(u0_vK0),
        "uA_vK0": float(uA_vK0),
        "us_vK0": float(ys * uA_vK0),
        "uf_vK0": float(yf * uA_vK0),
        "v_inf_vK0": float(v_inf_vK0),
        "v_M_vK0": float(v_M_vK0),
        "jw_over_jK0": float(j_w_over_jK0),
        "lever_ratio": float(lever_ratio),
        "Bphi0_over_B0": float(Bphi0_over_B0),
        "H0": float(H0),
        "E_tot_vK02": float(E_tot_vK02),
        "poynt_0_vK02": float(poynt_0_vK02),
        "E_nonmag_vK02": float(E_nonmag_drive_vK02),
    }


def trace_streamline(sol: dict[str, float], r_over_r0: np.ndarray) -> dict[str, np.ndarray]:
    """Invert exact Bernoulli algebraic equation H_eff(x, y) = H0 along r / r_0.

    Returns radial profiles of u/v_K0, rho/rho_0, T/T_0, B_r/B_0, B_phi/B_0, v_phi/v_K0,
    and exact invariant residuals (E, k, Omega_F, L).
    """
    x0 = sol["x0"]
    xs, xf = sol["xs"], sol["xf"]
    ys, yf = sol["ys"], sol["yf"]
    omega_A, beta_A, g_A = sol["omega_A"], sol["beta_A"], sol["g_A"]
    gamma, s, H0 = sol["gamma"], sol["s"], sol["H0"]
    uA_vK0 = sol["uA_vK0"]
    M0 = sol["M0"]
    q_slope = sol["q_slope"]

    x_arr = np.asarray(r_over_r0, dtype=float) * x0
    y_arr = np.empty_like(x_arr)
    for k, x in enumerate(x_arr):
        if abs(x - 1.0) < 1e-6:
            y_arr[k] = 1.0 + q_slope * (x - 1.0)
            continue
        if abs(x - xs) < 1e-9:
            y_arr[k] = ys
            continue
        if abs(x - xf) < 1e-9:
            y_arr[k] = yf
            continue

        # Find unique local minimum y_min(x) of H_eff in the right M^2 regime (dH_dy = 0)
        x_ms = x ** (-s)
        xm2 = (1.0 / x - x) ** 2

        def f_crit(M2: float) -> float:
            y = M2 * x_ms
            a2 = _a2_tilde(M2, beta_A, gamma)
            mag = omega_A**2 * M2**2 * xm2 / (M2 - 1.0) ** 3
            return float(y * y - a2 - mag)

        def fH(y: float) -> float:
            return H_eff(x, y, omega_A, beta_A, g_A, gamma, s) - H0

        if x < 1.0:
            # Find slow extremum y_s_loc where M2 in (0, 1)
            def ft(t: float) -> float:
                M2 = (1.0 - np.exp(-t)) if t > 30 else (np.exp(t) / (1.0 + np.exp(t)))
                return f_crit(M2)
            t_lo = -40.0
            while ft(t_lo) >= 0 and t_lo > -250.0:
                t_lo -= 20.0
            t_sol = brentq(ft, t_lo, 30.0, xtol=1e-13)
            M2_loc = (1.0 - np.exp(-t_sol)) if t_sol > 30 else (np.exp(t_sol) / (1.0 + np.exp(t_sol)))
            y_loc = M2_loc * x_ms
            y_max = (1.0 - 1e-12) * x_ms
            if x < xs:
                # Sub-slow: y in (0, y_loc)
                y_lo = y_loc * 0.5
                while fH(y_lo) <= 0 and y_lo > 1e-30:
                    y_lo *= 0.2
                y_arr[k] = brentq(fH, y_lo, y_loc, xtol=1e-13, rtol=1e-13)
            else:
                # Super-slow, sub-Alfven: y in (y_loc, y_max)
                y_arr[k] = brentq(fH, y_loc, y_max, xtol=1e-13, rtol=1e-13)
        else:
            # x > 1: M2 in (1, inf)
            def fu(u: float) -> float:
                return f_crit(1.0 + np.exp(u))
            u_lo, u_hi = -25.0, 2.0
            while fu(u_hi) <= 0 and u_hi < 60.0:
                u_hi += 4.0
            u_sol = brentq(fu, u_lo, u_hi, xtol=1e-13)
            y_loc = (1.0 + np.exp(u_sol)) * x_ms
            y_min = (1.0 + 1e-12) * x_ms
            if x < xf:
                # Super-Alfven, sub-fast: y in (y_min, y_loc)
                y_arr[k] = brentq(fH, y_min, y_loc, xtol=1e-13, rtol=1e-13)
            else:
                # Super-fast: y in (y_loc, inf)
                y_hi = max(y_loc * 2.0, yf * 2.0)
                while fH(y_hi) <= 0:
                    y_hi *= 2.0
                y_arr[k] = brentq(fH, y_loc, y_hi, xtol=1e-13, rtol=1e-13)

    M2 = y_arr * x_arr**s
    rho_ratio = M0**2 / M2
    T_ratio = rho_ratio ** (gamma - 1.0)
    Br_ratio = (x0 / x_arr) ** s
    # Smooth handle near Alfven point
    near_A = np.abs(x_arr - 1.0) < 1e-5
    vphi_uA = np.where(
        near_A,
        omega_A * (q_slope + s - 2.0) / (q_slope + s),
        omega_A * x_arr * (M2 / x_arr**2 - 1.0) / (M2 - 1.0),
    )
    Bphi_BA = np.where(
        near_A,
        omega_A * (-2.0) / (q_slope + s),
        omega_A * (1.0 / x_arr - x_arr) / (M2 - 1.0),
    )
    # Invariants along streamline:
    L_inv = x_arr * vphi_uA - x_arr * Bphi_BA  # should equal omega_A everywhere
    OmF_inv = (vphi_uA - y_arr * (x_arr**s) * Bphi_BA) / x_arr  # should equal omega_A everywhere
    k_inv = (1.0 / M2) * y_arr * (x_arr**s)  # should equal 1.0 everywhere
    H_inv = np.array([
        H_eff_at_alfven(q_slope, omega_A, beta_A, g_A, gamma, s) if near_A[i]
        else H_eff(float(x_arr[i]), float(y_arr[i]), omega_A, beta_A, g_A, gamma, s)
        for i in range(len(x_arr))
    ])

    return {
        "r_r0": np.asarray(r_over_r0, dtype=float),
        "x": x_arr,
        "y": y_arr,
        "M2": M2,
        "u_vK0": y_arr * uA_vK0,
        "rho_rho0": rho_ratio,
        "T_T0": T_ratio,
        "Br_B0": Br_ratio,
        "Bphi_B0": Bphi_BA * (x0**s),
        "vphi_vK0": vphi_uA * uA_vK0,
        "err_L": np.max(np.abs(L_inv - omega_A)) / max(omega_A, 1e-30),
        "err_OmF": np.max(np.abs(OmF_inv - omega_A)) / max(omega_A, 1e-30),
        "err_k": np.max(np.abs(k_inv - 1.0)),
        "err_H": np.max(np.abs(H_inv - H0)) / max(abs(H0), 1.0),
    }


def solve_parker_exact(gamma: float, theta0: float, j0_over_jK0: float = 0.0) -> dict[str, float]:
    """Exact unmagnetized Parker (1958) / rotating-disk (Pahlevan+2026 Eq. 5) wind.

    Momentum eq: u du/dr + (1/rho) dP/dr - j0^2/r^3 + GM/r^2 = 0, s=2 spherical expansion.
    j0_over_jK0 = 0 => pure Parker (1958); j0_over_jK0 = 1 => Pahlevan+2026 Eq. (5) centrifugal boost.
    """
    # Normalize r by r_0, u by v_K0, a0^2/v_K0^2 = theta0, j_hat = j0_over_jK0
    # At critical point r_c: u_c^2 = a_c^2 and 2 a_c^2 / r_c = 1/r_c^2 - j_hat^2 / r_c^3
    # => a_c^2 = (1/r_c - j_hat^2/r_c^2) / 2
    def h(rr: float) -> float:
        return theta0 * np.log(rr) if abs(gamma - 1.0) < 1e-12 else theta0 / (gamma - 1.0) * rr ** (gamma - 1.0)

    def crit_eq(lr: float) -> float:
        rc = np.exp(lr)
        ac2 = 0.5 * (1.0 / rc - j0_over_jK0**2 / rc**2)
        if ac2 <= 0:
            return 1e9
        uc = np.sqrt(ac2)
        # rho_c / rho_0 = (ac2 / theta0)^(1/(gamma-1)) for gamma>1
        if abs(gamma - 1.0) < 1e-12:
            if abs(ac2 - theta0) > 1e-10:
                return ac2 - theta0
            return 0.0
        rho_r = (ac2 / theta0) ** (1.0 / (gamma - 1.0))
        u0 = uc * rho_r * rc**2
        # Bernoulli: 0.5*u0^2 + h(1) - 1 + 0.5*j^2 = 0.5*uc^2 + h(rho_r) - 1/rc + 0.5*j^2/rc^2
        LHS = 0.5 * u0**2 + h(1.0) - 1.0 + 0.5 * j0_over_jK0**2
        RHS = 0.5 * ac2 + h(rho_r) - 1.0 / rc + 0.5 * j0_over_jK0**2 / rc**2
        return LHS - RHS

    if abs(gamma - 1.0) < 1e-12:
        # Exact quadratic for isothermal r_c: 2*theta0 = 1/rc - j^2/rc^2
        disc = 1.0 - 8.0 * theta0 * j0_over_jK0**2
        if disc < 0:
            return {"success": False}
        rc = (1.0 + np.sqrt(disc)) / (4.0 * theta0)
        uc = np.sqrt(theta0)
        # Exact Lambert-W / brentq: 0.5*u0^2 - theta0*ln(u0) = 0.5*uc^2 - theta0*ln(uc*rc^2) - 1/rc + 1 + 0.5*j^2*(1/rc^2 - 1)
        rhs = 0.5 * uc**2 - theta0 * np.log(uc * rc**2) - 1.0 / rc + 1.0 + 0.5 * j0_over_jK0**2 * (1.0 / rc**2 - 1.0)
        def fu0(lu: float) -> float:
            u0 = np.exp(lu)
            return 0.5 * u0**2 - theta0 * lu - rhs
        u0 = float(np.exp(brentq(fu0, -60.0, np.log(uc) - 1e-9, xtol=1e-13)))
        return {"success": True, "rc_r0": float(rc), "u0_vK0": u0, "uc_vK0": float(uc), "M0": float(u0 / uc)}

    # Polytropic gamma > 1: search rc > j_hat^2 (and rc > 1), keep physical subsonic u0 < sqrt(theta0)
    r_min = max(1.0001, j0_over_jK0**2 + 1e-4)
    grid = np.linspace(np.log(r_min), np.log(1e4), 400)
    vals = [crit_eq(lr) for lr in grid]
    candidates = []
    for k in range(len(grid) - 1):
        if np.isfinite(vals[k]) and np.isfinite(vals[k + 1]) and vals[k] * vals[k + 1] <= 0:
            rc_t = float(np.exp(brentq(crit_eq, grid[k], grid[k + 1], xtol=1e-13)))
            ac2_t = 0.5 * (1.0 / rc_t - j0_over_jK0**2 / rc_t**2)
            uc_t = np.sqrt(ac2_t)
            rho_r_t = (ac2_t / theta0) ** (1.0 / (gamma - 1.0))
            u0_t = float(uc_t * rho_r_t * rc_t**2)
            if u0_t < np.sqrt(theta0):
                candidates.append((rc_t, ac2_t, uc_t, rho_r_t, u0_t))
    if not candidates:
        return {"success": False}
    # Take the subsonic transonic root (smallest rc >= 1 with u0 < a0)
    rc, ac2, uc, rho_r, u0 = candidates[-1]
    E0 = 0.5 * u0**2 + h(1.0) - 1.0 + 0.5 * j0_over_jK0**2
    v_inf = float(np.sqrt(max(2.0 * E0, 0.0)))
    return {
        "success": True,
        "rc_r0": rc,
        "u0_vK0": u0,
        "uc_vK0": float(uc),
        "M0": float(u0 / np.sqrt(theta0)),
        "v_inf_vK0": v_inf,
    }


def verify_ode_cross_check(sol: dict[str, float]) -> float:
    """Independently integrate dy/dx = -dH_dx / dH_dy via solve_ivp RK45 and compare to exact trace."""
    from scipy.integrate import solve_ivp

    x0, xs, xf = sol["x0"], sol["xs"], sol["xf"]
    omega_A, beta_A, g_A = sol["omega_A"], sol["beta_A"], sol["g_A"]
    gamma, s = sol["gamma"], sol["s"]

    # Integrate from base (x0, y0) partway toward slow point (avoiding singularity)
    x_end = x0 + 0.5 * (xs - x0)
    def rhs(x: float, y: np.ndarray) -> np.ndarray:
        return np.array([-dH_dx(x, float(y[0]), omega_A, beta_A, g_A, gamma, s)
                         / dH_dy(x, float(y[0]), omega_A, beta_A, g_A, gamma, s)])

    ivp_sub = solve_ivp(rhs, (x0, x_end), [sol["y0"]], rtol=1e-11, atol=1e-13)
    # Also integrate beyond fast point: x_f*1.5 -> x_f*20
    tr_init = trace_streamline(sol, np.array([x_end / x0, 1.5 * xf / x0, 20.0 * xf / x0]))
    ivp_sup = solve_ivp(rhs, (1.5 * xf, 20.0 * xf), [tr_init["y"][1]], rtol=1e-11, atol=1e-13)

    err_sub = abs(ivp_sub.y[0, -1] - tr_init["y"][0]) / tr_init["y"][0]
    err_sup = abs(ivp_sup.y[0, -1] - tr_init["y"][2]) / tr_init["y"][2]
    return float(max(err_sub, err_sup))


if __name__ == "__main__":
    print("=== Benchmark 1: Pahlevan+2026 (arXiv:2603.05322) Table C2 rotating-disk Parker limit ===")
    # r0 = 3 R_E, l0 = 11.95 (Lambda_0 = GM mu / (kT r0) = 11.95 => a_iso^2/v_K0^2 = 1/11.95)
    # For polytrope P = K rho^G, adiabatic sound speed squared is a0^2 = G * a_iso^2
    a_iso = 1320.0  # m/s from Table C2
    for G_idx, rc_pub, v0_pub, M0_pub in [
        (1.192, 273.0, 0.67, 4e-5),
        (1.182, 136.0, 5.23, 4e-3),
        (1.172,  88.0, 15.8, 0.011),
    ]:
        theta0 = G_idx / 11.95
        pk = solve_parker_exact(G_idx, theta0, j0_over_jK0=1.0)
        v0_ms = pk["u0_vK0"] * (a_iso * np.sqrt(11.95))
        M0_iso = pk["u0_vK0"] * np.sqrt(11.95)
        print(f"  G={G_idx}: rc={pk['rc_r0']*3:.1f} R_E (pub {rc_pub:.0f}), "
              f"v0={v0_ms:.2f} m/s (pub {v0_pub}), M0_iso={M0_iso:.4f} (pub {M0_pub})")

    print("\n=== Benchmark 2: Weber & Davis (1967) Solar Wind (isothermal + polytropic) ===")
    G_N, M_sun, R_sun = 6.67430e-8, 1.989e33, 6.96e10
    v_K_sun = np.sqrt(G_N * M_sun / R_sun)
    f_sun = 2.7e-6 * R_sun / v_K_sun
    for label, gam_w, T_sun, B0_sun, rho0_sun in [
        ("Solar iso 1.5e6K B=2G", 1.0, 1.5e6, 2.0, 1.7e-16),
        ("Solar poly 1.12 1.5e6K B=1.43G", 1.12, 1.5e6, 1.43, 1.7e-16),
        ("Solar WD 1.22 2.0e6K B=2G", 1.22, 2.0e6, 2.0, 5.0e-17),
    ]:
        a_iso_s = np.sqrt(1.380649e-16 * T_sun / (0.6 * 1.67262192e-24))
        th_s = gam_w * (a_iso_s / v_K_sun) ** 2
        sig_s = (B0_sun**2 / (4.0 * np.pi * rho0_sun)) / v_K_sun**2
        wd = solve_weber_davis(gam_w, 2.0, f_sun, th_s, sig_s)
        print(f"  {label} (th={th_s:.3f}, sig={sig_s:.2f}): ok={wd['success']}", end="")
        if wd["success"]:
            tr = trace_streamline(wd, np.geomspace(1.0, 215.0, 150))
            ode_err = verify_ode_cross_check(wd)
            print(f" r_s={wd['rs_r0']:.2f} r_A={wd['rA_r0']:.2f} r_f={wd['rf_r0']:.2f} | "
                  f"u0={wd['u0_vK0']*v_K_sun/1e5:.2f} v_inf={wd['v_inf_vK0']*v_K_sun/1e5:.1f} km/s | "
                  f"dL={tr['err_L']:.1e} dH={tr['err_H']:.1e} ode={ode_err:.1e}")
        else:
            print(f" ({wd.get('reason','')}, res={wd['res_norm']:.2e})")

    # Test 3: Check Parker limit B -> 0 (sigma0 = 1e-4, 1e-6)
    print("\n=== Benchmark 3: Weber-Davis -> Parker limit (gamma=1.15, theta0=0.25, f_rot=1e-4) ===")
    pk_ref = solve_parker_exact(1.15, 0.25, j0_over_jK0=0.0)
    print(f"  Exact Parker: rc={pk_ref['rc_r0']:.4f}, u0={pk_ref['u0_vK0']:.6f}, v_inf={pk_ref['v_inf_vK0']:.5f}")
    for sig in [1e-1, 1e-2, 1e-3]:
        sol = solve_weber_davis(1.15, 2.0, 1e-4, 0.25, sig)
        if sol["success"]:
            print(f"  WD sigma0={sig:.0e}: rs={sol['rs_r0']:.4f}, rA={sol['rA_r0']:.2f}, "
                  f"u0={sol['u0_vK0']:.6f}, v_inf={sol['v_inf_vK0']:.5f} "
                  f"(du0/u0={abs(sol['u0_vK0']-pk_ref['u0_vK0'])/pk_ref['u0_vK0']:.2e})")
        else:
            print(f"  WD sigma0={sig:.0e}: failed ({sol})")

    # Test 4: Earth-protolunar boundary layer test (gamma=1.15, T=6000 K, mu=28, P_E=4.05 hr, B=1000 G, rho=1e-4)
    print("\n=== Benchmark 4: Protolunar boundary-layer wind sample (R_BL=1 R_E, T=6000 K, P=4.05 hr) ===")
    G_N, M_E, R_E = 6.67430e-8, 5.9722e27, 6.371e8
    vK = np.sqrt(G_N * M_E / R_E)
    f_bl = (2 * np.pi / (4.05 * 3600.0)) * R_E / vK
    a02 = 1.15 * 1.380649e-16 * 6000.0 / (28.0 * 1.67262192e-24)
    th_bl = a02 / vK**2
    for B_G in [10.0, 100.0, 1000.0, 8000.0]:
        sig_bl = (B_G**2 / (4 * np.pi * 1e-4)) / vK**2
        sol = solve_weber_davis(1.15, 2.0, f_bl, th_bl, sig_bl)
        if sol["success"]:
            ode_e = verify_ode_cross_check(sol)
            print(f"  B={B_G:6.0f} G (sig={sig_bl:.2e}): rA={sol['rA_r0']:.2f} R_E, "
                  f"u0={sol['u0_vK0']*vK/1e5:.3e} km/s, v_inf={sol['v_inf_vK0']*vK/1e5:.2f} km/s, "
                  f"jw/jK0={sol['jw_over_jK0']:.2f}, ode_err={ode_e:.1e}")
        else:
            print(f"  B={B_G:6.0f} G (sig={sig_bl:.2e}): FAILED ({sol})")
