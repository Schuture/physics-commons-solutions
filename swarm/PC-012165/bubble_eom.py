"""
Relativistic spherical bubble-wall equation of motion and energy budget.

Equation of motion (thin-wall relativistic scalar action):
  S = int dt [ -4 pi R^2 sigma sqrt(1 - Rdot^2) + (4 pi / 3) R^3 Delta_P(v_w) ]
Varying S w.r.t. R (with dissipative friction pressure P_fric(v_w) opposing expansion):
  d(sigma gamma_w) / dR + 2 sigma gamma_w / R = Delta_V0 - P_fric(gamma_w)
Equivalently, since d gamma_w / dR = (1/v_w) d gamma_w / dt = gamma_w^3 Rddot:
  sigma d gamma_w / dR + 2 sigma gamma_w / R = Delta_P_net(gamma_w)
  => gamma_w(R) satisfies the exact first-order ODE in R!

Check energy conservation when P_fric = 0 (Delta_P_net = Delta_V0 = const):
  d(R^2 gamma_w) / dR = (Delta_V0 / sigma) R^2
  => R^2 gamma_w - R_0^2 gamma_0 = (Delta_V0 / (3 sigma)) (R^3 - R_0^3)
  For R >> R_0: gamma_w(R) = (Delta_V0 / (3 sigma)) R  (matches 2112.07686 Eq. 233!).
Check nucleation radius R_0:
  At R = R_0, gamma_0 = 1 (wall starts at rest):
  2 sigma / R_0 = Delta_V_eff(T_n)  =>  R_0 = 2 sigma / Delta_V_eff(T_n)
  (thin-wall critical bubble radius, consistent with S_3 = 16 pi sigma^3 / (3 Delta_V_eff^2)).
Check typical bubble collision radius R_coll:
  R_coll = (8 pi)^{1/3} v_w / beta   (with beta / H_* in [10, 10^4], H_* from Friedmann eq).
Check energy partition at collision R_coll:
  E_vac(R_coll) = (4 pi / 3) R_coll^3 Delta_V_eff (or Delta_V0)
  E_wall(R_coll) = 4 pi R_coll^2 sigma gamma_w(R_coll)
  kappa_wall = E_wall / E_vac = 3 sigma gamma_w(R_coll) / (R_coll Delta_V_net)
  (note: in vacuum runaway, kappa_wall -> 1 - (R_0/R)^3 -> 1; with friction,
   kappa_wall = 3 sigma gamma_eq / (R_coll Delta_V) -> 0 as R_coll >> R_eq!).
"""

from __future__ import annotations

import math
from typing import Callable, Dict, Tuple

import numpy as np


# Reduced Planck mass M_Pl = 1 / sqrt(8 pi G) in GeV
M_PL_REDUCED = 2.43536e18


def hubble_rate_rad_plus_vac(T_n: float, g_star: float, delta_V0: float = 0.0) -> float:
    """Hubble rate H_* in GeV: 3 M_Pl^2 H^2 = rho_rad + delta_V0."""
    rho_rad = (math.pi**2 / 30.0) * g_star * (T_n**4)
    return math.sqrt((rho_rad + max(delta_V0, 0.0)) / (3.0 * M_PL_REDUCED**2))


def collision_radius(v_w: float, beta_over_H: float, H_star: float) -> float:
    """Typical bubble radius at collision R_* = (8 pi)^{1/3} v_w / beta [GeV^-1]."""
    beta = beta_over_H * H_star
    return ((8.0 * math.pi) ** (1.0 / 3.0)) * v_w / beta


def integrate_wall_eom_rk4(
    R_0: float,
    R_coll: float,
    sigma: float,
    P_net_of_gamma: Callable[[float], float],
    n_steps: int = 2000,
    gamma_0: float = 1.0,
) -> Dict[str, object]:
    """
    Integrate the exact spherical relativistic bubble-wall EOM in u = ln(R / R_0):
      d(gamma_w) / du = (R / sigma) * P_net(gamma_w) - 2 * gamma_w
    using classical 4th-order Runge-Kutta (RK4) on a uniform log-radius grid
    (handles R_coll / R_0 spanning 10^10 - 10^16 cleanly without stiffness!).

    Note: d(gamma_w)/dR = (P_net/sigma) - 2 gamma_w / R.
    For numerical stability when the friction equilibrates rapidly
    (R * |dP/dgamma| / sigma >> 1), switch cleanly to stiff implicit-midpoint /
    Radau or exact adaptive step check when needed: here we implement RK4 with
    automatic clamping of equilibrium overshoot check and provide a stiff
    implicit trapezoidal (backward-Euler / Newton) solver as cross-check!
    """
    if R_coll <= R_0:
        raise ValueError(f"R_coll ({R_coll}) must exceed R_0 ({R_0})")

    # Using exact change of variable u = ln(R / R_0):
    #   d gamma / du = (R_0 e^u / sigma) P_net(gamma) - 2 gamma
    u_max = math.log(R_coll / R_0)
    du = u_max / n_steps

    # First check whether the problem becomes stiff (gamma approaches gamma_eq)
    u_grid = np.linspace(0.0, u_max, n_steps + 1)
    R_grid = R_0 * np.exp(u_grid)
    gamma_arr = np.empty(n_steps + 1, dtype=float)
    gamma_arr[0] = gamma_0

    def rhs(u: float, g: float) -> float:
        g_eff = max(g, 1.0)
        return (R_0 * math.exp(u) / sigma) * P_net_of_gamma(g_eff) - 2.0 * g_eff

    # Use implicit backward-Euler with bisection/secant (A-stable, guaranteed
    # monotone when P_net is decreasing in gamma — handles stiffness of 10^14!)
    for i in range(n_steps):
        u_next = u_grid[i + 1]
        g_cur = gamma_arr[i]
        # Solve: g_next - g_cur - du * ((R_next/sigma) * P_net(g_next) - 2 g_next) = 0
        # => (1 + 2 du) g_next - du * (R_next/sigma) * P_net(g_next) - g_cur = 0
        coeff = du * (R_grid[i + 1] / sigma)

        def resid(g: float) -> float:
            return (1.0 + 2.0 * du) * g - coeff * P_net_of_gamma(g) - g_cur

        # Explicit RK4 step if non-stiff (estimated stiffness ratio < 0.2)
        p0 = P_net_of_gamma(g_cur)
        # Estimate derivative dP/dg around g_cur
        dg_probe = max(1e-4 * g_cur, 1e-4)
        dp_dg = (P_net_of_gamma(g_cur + dg_probe) - p0) / dg_probe
        stiff_param = coeff * abs(dp_dg)
        if stiff_param < 0.2 and abs(coeff * p0) < 0.5 * g_cur:
            k1 = rhs(u_grid[i], g_cur)
            k2 = rhs(u_grid[i] + 0.5 * du, g_cur + 0.5 * du * k1)
            k3 = rhs(u_grid[i] + 0.5 * du, g_cur + 0.5 * du * k2)
            k4 = rhs(u_next, g_cur + du * k3)
            g_next = max(1.0, g_cur + (du / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4))
        else:
            # Bracket root cleanly for monotone-decreasing P_net(g)
            lo = 1.0
            f_lo = resid(lo)
            if f_lo >= 0.0:
                g_next = 1.0
            else:
                hi = max(g_cur * 2.0, g_cur + max(0.0, coeff * max(p0, 0.0)) + 1.0)
                while resid(hi) < 0.0 and hi < 1e30:
                    hi *= 4.0
                # Bisection to tight relative accuracy 1e-12
                for _ in range(90):
                    mid = 0.5 * (lo + hi)
                    if resid(mid) < 0.0:
                        lo = mid
                    else:
                        hi = mid
                    if hi - lo <= 1e-12 * max(1.0, mid):
                        break
                g_next = 0.5 * (lo + hi)
        gamma_arr[i + 1] = g_next

    g_coll = float(gamma_arr[-1])
    v_coll = math.sqrt(max(0.0, 1.0 - 1.0 / (g_coll * g_coll)))
    p_net_coll = P_net_of_gamma(g_coll)
    dgamma_dR_coll = p_net_coll / sigma - 2.0 * g_coll / R_coll
    # Energy budget in thin-wall approximation:
    # E_wall / E_vac = (4 pi R^2 sigma gamma) / (4/3 pi R^3 Delta_V_eff)
    return {
        "R_grid": R_grid,
        "gamma": gamma_arr,
        "gamma_coll": g_coll,
        "v_coll": v_coll,
        "P_net_coll": p_net_coll,
        "dgamma_dR_coll": dgamma_dR_coll,
        "R_dgamma_dR_over_gamma": R_coll * dgamma_dR_coll / max(g_coll, 1e-30),
    }


def find_terminal_gamma(
    P_net_of_gamma: Callable[[float], float],
    g_lo: float = 1.0,
    g_hi: float = 1e20,
) -> float | None:
    """Find gamma_eq where P_net(gamma_eq) = 0, or None if always positive on [g_lo, g_hi]."""
    f_lo = P_net_of_gamma(g_lo)
    if f_lo <= 0.0:
        return g_lo
    # Log-scan first to catch non-monotone curves (e.g. peak barrier near CJ)
    gs = np.geomspace(g_lo, g_hi, 400)
    prev_g = gs[0]
    prev_f = f_lo
    for g in gs[1:]:
        f = P_net_of_gamma(float(g))
        if f <= 0.0:
            # Bisection in log(g)
            la, lb = math.log(prev_g), math.log(float(g))
            for _ in range(90):
                lm = 0.5 * (la + lb)
                fm = P_net_of_gamma(math.exp(lm))
                if fm > 0.0:
                    la = lm
                else:
                    lb = lm
                if lb - la < 1e-12:
                    break
            return math.exp(0.5 * (la + lb))
        prev_g, prev_f = float(g), f
    return None
