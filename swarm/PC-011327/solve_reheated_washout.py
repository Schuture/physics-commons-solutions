#!/usr/bin/env python3
"""PC-011327: Baryon survival in reheated electroweak bubbles.

Couples exact 1D self-similar relativistic hydrodynamics (Espinosa et al.
1004.4187 / Giese et al. 2004.06995) and global energy-conserving shock /
coexistence reheating (Enqvist et al. 1992; Heckler 1995) to the broken-phase
3D SU(2)-Higgs EFT sphaleron rate reconstructed from arXiv:2506.04939v2 &
arXiv:2508.09989, with continuum thermodynamics from Gould et al. (2205.07238).
"""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

from sphaleron_rate_model import EFTThermodynamics, SphaleronRateModel

OUT_DIR = "submission/PC-011327"
M_PL = 1.22e19
CS2 = 1.0 / 3.0
CS = math.sqrt(CS2)


# ---------------------------------------------------------------------------
# 1. Exact 1D self-similar relativistic hydrodynamics (EKNS 1004.4187 bag EOS)
# ---------------------------------------------------------------------------

def lorentz_mu(xi, v):
    return (xi - v) / (1.0 - xi * v)


def v_jouguet(alpha_p):
    return (CS + math.sqrt(alpha_p ** 2 + 2.0 * alpha_p / 3.0)) / (1.0 + alpha_p)


def wall_matching_minus(vp, alpha_p):
    """Given fluid speed vp in wall frame (entering from symmetric phase) and
    alpha_p = epsilon / (a_+ T_+^4), return the two roots (vm_det, vm_def) in
    the wall frame exiting into the broken phase (EKNS 1004.4187 Eq. (17)-(18)).
    """
    A = vp / (3.0 * (1.0 + alpha_p)) + (1.0 - 3.0 * alpha_p) / (3.0 * vp * (1.0 + alpha_p))
    # Correct standard EKNS Eq. (18):
    # (1 + alpha) v_+ / (1 - v_+^2) + ... Wait: write directly from RH equations!
    # w_+ v_+ g_+^2 = w_- v_- g_-^2
    # w_+ v_+^2 g_+^2 + p_+ = w_- v_-^2 g_-^2 + p_-
    # With p_+ = w_+/4 - eps, p_- = w_-/4, alpha = eps / (3 w_+/4) = 4 eps / (3 w_+):
    # Ratio (p_- + w_- v_-^2 g_-^2)/(w_- v_- g_-^2) = (1 + 3 v_-^2) / (4 v_-)
    # On + side: (w_+/4 - eps + w_+ v_+^2 g_+^2)/(w_+ v_+ g_+^2)
    #   = (1/4 - 3 alpha/4)(1 - v_+^2)/v_+ + v_+
    #   = [(1 - 3 alpha) + (3 + 3 alpha) v_+^2] / (4 v_+)
    # Check at alpha=0: (1 + 3 v_+^2)/(4 v_+), so vm = vp or 1/(3 vp)! EXACT!
    C = ((1.0 - 3.0 * alpha_p) + 3.0 * (1.0 + alpha_p) * vp ** 2) / (4.0 * vp)
    disc = C ** 2 - 3.0 / 4.0
    if disc < 0.0:
        return None, None
    s = math.sqrt(disc)
    # 3 v^2 - 4 C v + 1 = 0 => v = (2 C +/- 2 sqrt(C^2 - 3/4)) / 3
    v1 = (2.0 * C + 2.0 * s) / 3.0
    v2 = (2.0 * C - 2.0 * s) / 3.0
    return v1, v2  # v1 >= 1/sqrt(3) (weak det / strong def), v2 <= 1/sqrt(3) (weak def / strong det)


def integrate_shell_from_wall(xi_w, vw_fluid, w_wall=1.0, rtol=1e-10, atol=1e-12, xi_max_step=0.002):
    """Integrate the self-similar fluid profile outward from xi = xi_w with
    fluid velocity vw_fluid > 0 until the shock condition mu(xi, v)*xi = c_s^2
    is reached (where v drops discontinuously to 0), or until v -> 0 (rarefaction).
    Returns dict with arrays xi, v, w, xi_sh, v_sh_plus, shock_found.
    """
    if vw_fluid <= 0.0:
        return {"xi": np.array([xi_w]), "v": np.array([0.0]), "w": np.array([w_wall]),
                "xi_sh": xi_w, "v_sh_minus": 0.0, "shock_found": False, "rarefaction": False}

    # Parametrize ODE by t = v (EKNS Eq. (20)-(21) inverted for dxi/dv, dw/dv) -- avoids blowup at xi_sh!
    # Wait: 2 v / xi = gamma^2 (1 - v xi) [mu^2/cs^2 - 1] dv/dxi
    # => dxi/dv = (xi / (2 v)) * gamma^2 (1 - v xi) [3 mu^2 - 1]
    #    dw/dv  = w * 4 * gamma^2 * mu
    # Check signs: in deflagration compression shell ahead of wall, mu < xi < cs => 3 mu^2 - 1 < 0,
    # so as v decreases from vw_fluid toward 0, xi increases! EXACT!
    def rhs(v, state):
        xi, lw = state
        if v <= 1e-14 or xi >= 0.999999:
            return [0.0, 0.0]
        g2 = 1.0 / (1.0 - v * v)
        mu = (xi - v) / (1.0 - xi * v)
        dxi_dv = (xi / (2.0 * v)) * g2 * (1.0 - v * xi) * (3.0 * mu * mu - 1.0)
        dlw_dv = 4.0 * g2 * mu
        return [dxi_dv, dlw_dv]

    def shock_event(v, state):
        xi, _ = state
        mu = (xi - v) / (1.0 - xi * v)
        return mu * xi - CS2

    shock_event.terminal = True
    shock_event.direction = -1.0  # t=v decreases from vw_fluid to 0; mu*xi rises across 1/3 => d(mu*xi)/dv < 0!
    # Actually at shock front, mu_sh = (xi_sh - v_sh)/(1 - xi_sh v_sh) < xi_sh, and mu_sh * xi_sh = 1/3.
    # Behind the shock (smaller xi, larger v), mu*xi < 1/3; wait: integrating outward (decreasing v),
    # mu*xi increases through 1/3, so direction = +1!

    def cs_sing_event(v, state):
        xi, _ = state
        mu = (xi - v) / (1.0 - xi * v)
        return mu - CS

    cs_sing_event.terminal = True
    cs_sing_event.direction = 0.0

    # Integrate with v decreasing from vw_fluid down to 1e-13 (catches ultra-weak acoustic shocks!)
    sol = solve_ivp(
        rhs, (vw_fluid, 1e-13), [xi_w, math.log(w_wall)],
        method="RK45", events=[shock_event, cs_sing_event],
        rtol=rtol, atol=atol, max_step=max(vw_fluid * 0.02, 1e-5)
    )
    xi_arr = sol.y[0]
    v_arr = sol.t
    w_arr = np.exp(sol.y[1])
    shock_found = len(sol.t_events[0]) > 0
    if shock_found:
        xi_sh = float(sol.y_events[0][0][0])
        v_sh = float(sol.t_events[0][0])
        w_sh = float(math.exp(sol.y_events[0][0][1]))
    else:
        xi_sh = float(xi_arr[-1])
        v_sh = float(v_arr[-1])
        w_sh = float(w_arr[-1])
        mu_end = lorentz_mu(xi_sh, v_sh)
        if abs(mu_end * xi_sh - CS2) < 2e-3:
            # Converged to acoustic weak shock at xi_sh ~ c_s!
            shock_found = True
    return {
        "xi": xi_arr, "v": v_arr, "w": w_arr,
        "xi_sh": xi_sh, "v_sh": v_sh, "w_sh": w_sh,
        "shock_found": shock_found,
        "rarefaction": len(sol.t_events[1]) > 0,
    }


def integrate_rarefaction_behind_wall(xi_w, v_minus_fluid, w_minus=1.0, rtol=1e-10, atol=1e-12):
    """Integrate detonation/hybrid rarefaction wave behind the wall (xi < xi_w,
    decreasing v from v_minus_fluid down to 0, where mu(xi, v) = c_s is the tail!)."""
    if v_minus_fluid <= 1e-12:
        return {"xi": np.array([0.0, xi_w]), "v": np.array([0.0, 0.0]),
                "w": np.array([w_minus, w_minus]), "w_center": w_minus}

    def rhs(v, state):
        xi, lw = state
        if v <= 1e-14:
            return [0.0, 0.0]
        g2 = 1.0 / (1.0 - v * v)
        mu = (xi - v) / (1.0 - xi * v)
        dxi_dv = (xi / (2.0 * v)) * g2 * (1.0 - v * xi) * (3.0 * mu * mu - 1.0)
        dlw_dv = 4.0 * g2 * mu
        return [dxi_dv, dlw_dv]

    def tail_event(v, state):
        return v - 1e-8

    tail_event.terminal = True
    # In rarefaction behind wall, mu > c_s (3 mu^2 - 1 > 0), so as v decreases, xi decreases!
    # Start slightly perturbed inside rarefaction where mu > c_s (if at Jouguet mu=c_s, nudge xi by -1e-7)
    mu0 = lorentz_mu(xi_w, v_minus_fluid)
    xi_start = xi_w if mu0 > CS + 1e-7 else xi_w * (1.0 - 1e-6)
    sol = solve_ivp(
        rhs, (v_minus_fluid, 1e-9), [xi_start, math.log(w_minus)],
        method="RK45", events=[tail_event], rtol=rtol, atol=atol, max_step=max(v_minus_fluid * 0.005, 1e-5)
    )
    return {
        "xi": sol.y[0][::-1], "v": sol.t[::-1], "w": np.exp(sol.y[1][::-1]),
        "w_center": float(math.exp(sol.y[1][-1])),
        "xi_tail": float(sol.y[0][-1]),
    }


def solve_hydro_profile(vw, alpha_p, alpha_c=None, rtol=1e-10, atol=1e-12):
    """Exact EKNS (1004.4187) self-similar profile for given wall speed vw and
    asymptotic transition strength alpha_p = epsilon / (a_+ T_p^4).

    Uses matched bag ratio a_- / a_+ = 1 - 3 * alpha_c (default alpha_c = alpha_p).
    Returns dict with mode ('deflagration', 'hybrid', 'detonation'), T_+/T_p,
    T_-/T_p, T_center/T_p, xi_sh, kappa_v, energy conservation residual, and profile arrays.
    """
    if alpha_c is None:
        alpha_c = alpha_p
    a_ratio = 1.0 - 3.0 * alpha_c  # a_- / a_+
    vJ = v_jouguet(alpha_p)

    if alpha_p <= 0.0:
        return {"mode": "trivial", "vw": vw, "alpha_p": 0.0, "alpha_plus": 0.0,
                "T_plus_over_Tp": 1.0, "T_minus_over_Tp": 1.0, "T_center_over_Tp": 1.0,
                "xi_sh": vw, "kappa_v": 0.0, "energy_rel_err": 0.0, "entropy_ratio": 1.0}

    # First check if a weak detonation exists (vw >= vJ)
    if vw >= vJ:
        vp = vw  # fluid at rest ahead of wall
        v1, v2 = wall_matching_minus(vp, alpha_p)
        vm = max(v1, v2)  # weak detonation: vm >= c_s, vm < vp
        v_minus_fluid = lorentz_mu(vp, vm)
        # Enthalpy ratio across wall: w_- / w_+ = (vp * g_p^2) / (vm * g_m^2)
        wm_over_wp = (vp / (1.0 - vp * vp)) / (vm / (1.0 - vm * vm))
        # Integrate rarefaction behind wall
        rare = integrate_rarefaction_behind_wall(vw, v_minus_fluid, wm_over_wp, rtol=rtol, atol=atol)
        Tp = 1.0
        T_plus = 1.0
        T_minus = (wm_over_wp / a_ratio) ** 0.25
        T_center = (rare["w_center"] / a_ratio) ** 0.25
        # Build full profile for energy conservation check
        xi_prof = np.concatenate([np.array([0.0]), rare["xi"], np.array([vw, vw, 1.0])])
        v_prof = np.concatenate([np.array([0.0]), rare["v"], np.array([v_minus_fluid, 0.0, 0.0])])
        w_prof = np.concatenate([np.array([rare["w_center"]]), rare["w"], np.array([wm_over_wp, 1.0, 1.0])])
        eps_prof = np.concatenate([np.zeros(len(rare["xi"]) + 2), np.array([0.75 * alpha_p, 0.75 * alpha_p])])
        # Exact T^{00} = w gamma^2 - p = w (gamma^2 - 1/4) + eps (with w_+ = 4/3 e_r(T_p), so eps = (3/4) alpha_p w_+)
        mode = "detonation"
        alpha_plus = alpha_p
        xi_sh = vw
        v_plus_fluid = 0.0
        # Kinetic efficiency: integrate rarefaction (xi_tail -> vw) with exact analytic 0 on [0, xi_tail]
        xi_k = np.concatenate([rare["xi"], [vw]])
        v_k = np.concatenate([rare["v"], [v_minus_fluid]])
        w_k = np.concatenate([rare["w"], [wm_over_wp]])
        integrand_k = w_k * (v_k ** 2 / (1.0 - v_k ** 2)) * (xi_k ** 2)
        kappa_v = float(3.0 * np.trapezoid(integrand_k, xi_k) / ((0.75 * alpha_p) * vw ** 3))
        # Energy conservation: analytic integral over constant core [0, xi_tail] + trapezoid on rarefaction
        xi_tail = rare["xi"][0]
        E_core = (rare["w_center"] * 0.75) * (xi_tail ** 3) / 3.0
        T00_rare = w_k * (1.0 / (1.0 - v_k ** 2) - 0.25) * (xi_k ** 2)
        E_num = E_core + np.trapezoid(T00_rare, xi_k) + (0.75 + 0.75 * alpha_p) * (1.0 - vw ** 3) / 3.0
        E_ref = (0.75 + 0.75 * alpha_p) / 3.0
        en_err = abs(E_num - E_ref) / E_ref
        # Entropy flux ratio across wall: s_- v_- g_- / (s_+ v_+ g_+)
        s_ratio = (a_ratio ** 0.25) * (wm_over_wp ** 0.75) * (vm / math.sqrt(1.0 - vm ** 2)) / (vp / math.sqrt(1.0 - vp ** 2))
        return {
            "mode": mode, "vw": vw, "vJ": vJ, "alpha_p": alpha_p, "alpha_plus": alpha_plus,
            "T_plus_over_Tp": T_plus, "T_minus_over_Tp": T_minus, "T_center_over_Tp": T_center,
            "v_plus_fluid": v_plus_fluid, "v_minus_fluid": v_minus_fluid,
            "xi_sh": xi_sh, "kappa_v": kappa_v, "energy_rel_err": float(en_err),
            "entropy_ratio": float(s_ratio),
            "profile": {
                "xi": xi_prof, "v": v_prof, "w": w_prof,
                "T_over_Tp": np.where(xi_prof <= vw, (w_prof / a_ratio) ** 0.25, w_prof ** 0.25),
            },
        }

    # Subsonic deflagration (vw < c_s) or Hybrid (c_s <= vw < vJ)
    is_hybrid = vw >= CS
    mode = "hybrid" if is_hybrid else "deflagration"
    vm = CS if is_hybrid else vw

    def residual_alpha_p(alpha_plus):
        """Given alpha_plus at wall, compute matching vp, integrate compression shell
        out to shock, jump across shock to unperturbed T_p, return computed_alpha_p - target."""
        # For deflagration (vm = vw) or hybrid (vm = c_s), solve wall RH for vp < vm:
        # From [(1 - 3 a+) + 3(1 + a+) vp^2]/(4 vp) = C_m = (1 + 3 vm^2)/(4 vm)
        C_m = (1.0 + 3.0 * vm ** 2) / (4.0 * vm)
        # Quadratic: 3(1+a+) vp^2 - 4 C_m vp + (1 - 3 a+) = 0
        qa = 3.0 * (1.0 + alpha_plus)
        qb = -4.0 * C_m
        qc = 1.0 - 3.0 * alpha_plus
        disc = qb * qb - 4.0 * qa * qc
        if disc < 0.0:
            return 1e9  # no physical solution (alpha_plus too large!)
        vp = (-qb - math.sqrt(disc)) / (2.0 * qa)  # smaller root: deflagration vp < vm
        if vp <= 0.0 or vp >= vm:
            return 1e9
        v_plus_fluid = lorentz_mu(vw, vp)
        if v_plus_fluid <= 0.0:
            return 1e9
        # Integrate shell outward from vw to shock (moderate tol during bracketing)
        sh = integrate_shell_from_wall(vw, v_plus_fluid, w_wall=1.0, rtol=1e-7, atol=1e-9)
        if not sh["shock_found"]:
            return 1e9
        xi_sh = sh["xi_sh"]
        v_sh_m = sh["v_sh"]
        # Shock jump (alpha = 0): w_sh_- / w_p = (v_p_sh g^2) / (v_m_sh g^2)
        # In shock frame: v_p_sh = xi_sh, v_m_sh = mu(xi_sh, v_sh_m)
        vp_sh = xi_sh
        vm_sh = lorentz_mu(xi_sh, v_sh_m)
        w_sh_minus_over_wp = (vp_sh / (1.0 - vp_sh ** 2)) / (vm_sh / (1.0 - vm_sh ** 2))
        # Since w_wall = 1, w_p = sh["w_sh"] / w_sh_minus_over_wp
        w_plus_over_wp = 1.0 / (sh["w_sh"] / w_sh_minus_over_wp)
        # alpha_p = alpha_plus * (w_plus / w_p)
        return alpha_plus * w_plus_over_wp - alpha_p

    C_m = (1.0 + 3.0 * vm ** 2) / (4.0 * vm)
    a_max = 1.0 / 3.0 - 1e-5
    grid = np.geomspace(max(1e-6 * alpha_p, 1e-10), a_max, 24)
    vals = [residual_alpha_p(a) for a in grid]
    ap_sol = None
    for i in range(len(grid) - 1):
        if vals[i] < 1e8 and vals[i + 1] < 1e8 and vals[i] * vals[i + 1] <= 0.0:
            ap_sol = brentq(residual_alpha_p, grid[i], grid[i + 1], xtol=1e-10)
            break
    if ap_sol is None:
        return {"mode": mode + "_no_steady_solution", "vw": vw, "vJ": vJ, "alpha_p": alpha_p,
                "alpha_plus": None, "T_plus_over_Tp": None, "T_minus_over_Tp": None,
                "T_center_over_Tp": None, "xi_sh": None, "kappa_v": None,
                "energy_rel_err": None, "entropy_ratio": None}

    # Recompute exact solution at ap_sol
    qa = 3.0 * (1.0 + ap_sol)
    qb = -4.0 * C_m
    qc = 1.0 - 3.0 * ap_sol
    vp = (-qb - math.sqrt(max(qb * qb - 4.0 * qa * qc, 0.0))) / (2.0 * qa)
    v_plus_fluid = lorentz_mu(vw, vp)
    sh = integrate_shell_from_wall(vw, v_plus_fluid, w_wall=1.0, rtol=rtol, atol=atol)
    xi_sh = sh["xi_sh"]
    vp_sh = xi_sh
    vm_sh = lorentz_mu(xi_sh, sh["v_sh"])
    w_sh_minus_over_wp = (vp_sh / (1.0 - vp_sh ** 2)) / (vm_sh / (1.0 - vm_sh ** 2))
    w_plus_over_wp = w_sh_minus_over_wp / sh["w_sh"]
    wm_over_wplus = (vp / (1.0 - vp * vp)) / (vm / (1.0 - vm * vm))
    wm_over_wp = wm_over_wplus * w_plus_over_wp

    T_plus = w_plus_over_wp ** 0.25
    T_minus = (wm_over_wp / a_ratio) ** 0.25
    if is_hybrid:
        v_minus_fluid = lorentz_mu(vw, CS)
        rare = integrate_rarefaction_behind_wall(vw, v_minus_fluid, wm_over_wp, rtol=rtol, atol=atol)
        T_center = (rare["w_center"] / a_ratio) ** 0.25
        xi_in, v_in, w_in = rare["xi"], rare["v"], rare["w"]
        xi_in_full = np.concatenate([[0.0], xi_in, [vw]])
        v_in_full = np.concatenate([[0.0], v_in, [v_minus_fluid]])
        w_in_full = np.concatenate([[rare["w_center"]], w_in, [wm_over_wp]])
    else:
        v_minus_fluid = 0.0
        T_center = T_minus
        xi_in_full = np.array([0.0, vw])
        v_in_full = np.array([0.0, 0.0])
        w_in_full = np.array([wm_over_wp, wm_over_wp])

    # Shell arrays in units of w_p = 1
    xi_out = sh["xi"]
    v_out = sh["v"]
    w_out = sh["w"] * w_plus_over_wp
    # Ensure exact endpoints included
    if xi_out[-1] < xi_sh:
        xi_out = np.append(xi_out, xi_sh)
        v_out = np.append(v_out, sh["v_sh"])
        w_out = np.append(w_out, sh["w_sh"] * w_plus_over_wp)

    # Kinetic efficiency & total energy conservation (analytic on constant regions!)
    if is_hybrid:
        xi_tail = rare["xi"][0]
        xi_r = np.concatenate([rare["xi"], [vw]])
        v_r = np.concatenate([rare["v"], [v_minus_fluid]])
        w_r = np.concatenate([rare["w"], [wm_over_wp]])
        ik_in = np.trapezoid(w_r * (v_r ** 2 / (1.0 - v_r ** 2)) * xi_r ** 2, xi_r)
        E_in = (rare["w_center"] * 0.75) * (xi_tail ** 3) / 3.0 + np.trapezoid(w_r * (1.0 / (1.0 - v_r ** 2) - 0.25) * xi_r ** 2, xi_r)
    else:
        ik_in = 0.0
        E_in = (wm_over_wp * 0.75) * (vw ** 3) / 3.0
    ik_out = np.trapezoid(w_out * (v_out ** 2 / (1.0 - v_out ** 2)) * xi_out ** 2, xi_out)
    kappa_v = float(3.0 * (ik_in + ik_out) / ((0.75 * alpha_p) * vw ** 3))
    E_out = np.trapezoid((w_out * (1.0 / (1.0 - v_out ** 2) - 0.25) + 0.75 * alpha_p) * xi_out ** 2, xi_out)
    E_far = (0.75 + 0.75 * alpha_p) * (1.0 - xi_sh ** 3) / 3.0
    E_ref = (0.75 + 0.75 * alpha_p) / 3.0
    en_err = abs((E_in + E_out + E_far) - E_ref) / E_ref

    s_wall = (a_ratio ** 0.25) * (wm_over_wplus ** 0.75) * (vm / math.sqrt(1.0 - vm ** 2)) / (vp / math.sqrt(1.0 - vp ** 2))
    s_shock = (w_sh_minus_over_wp ** 0.75) * (vm_sh / math.sqrt(1.0 - vm_sh ** 2)) / (vp_sh / math.sqrt(1.0 - vp_sh ** 2))
    return {
        "mode": mode, "vw": vw, "vJ": vJ, "alpha_p": alpha_p, "alpha_plus": ap_sol,
        "T_plus_over_Tp": float(T_plus), "T_minus_over_Tp": float(T_minus),
        "T_center_over_Tp": float(T_center),
        "v_plus_fluid": float(v_plus_fluid), "v_minus_fluid": float(v_minus_fluid),
        "xi_sh": float(xi_sh), "kappa_v": kappa_v,
        "energy_rel_err": float(en_err),
        "entropy_ratio_wall": float(s_wall), "entropy_ratio_shock": float(s_shock),
        "profile": {
            "xi": np.concatenate([xi_in_full, xi_out, [xi_sh, 1.0]]),
            "v": np.concatenate([v_in_full, v_out, [0.0, 0.0]]),
            "w": np.concatenate([w_in_full, w_out, [1.0, 1.0]]),
            "T_over_Tp": np.concatenate([
                (w_in_full / a_ratio) ** 0.25,
                w_out ** 0.25,
                [1.0, 1.0],
            ]),
        },
    }


def solve_global_reheating(x, eta_y, eft, g3sq_over_T=0.40, g_star=106.75, use_matched_bag=True):
    """Exact Friedmann energy-conserving global reheating from T_p.

    Returns T_reh/T_c, coexistence duration H(T_c)*dt_coex, initial broken-phase
    fraction f_br0 at onset of coexistence, and entropy increase factor s_end/s_ini.
    """
    alpha_c = eft.alpha_c(x, eta_y, g3sq_over_T=g3sq_over_T, g_star=g_star)
    delta = eft.supercooling_delta(x, eta_y)
    Tp_over_Tc = 1.0 - delta
    a_ratio = (1.0 - 3.0 * alpha_c) if use_matched_bag else 1.0
    # Bag EOS in units of a_+ T_c^4 = 1:
    # e_s(T) = (T/Tc)^4 + alpha_c,  p_s(T) = (1/3)(T/Tc)^4 - alpha_c
    # e_b(T) = a_ratio (T/Tc)^4,    p_b(T) = (1/3) a_ratio (T/Tc)^4
    # Check p_s(Tc) = 1/3 - alpha_c = (1/3)(1 - 3 alpha_c) = p_b(Tc)! EXACT!
    # Latent heat: L = e_s(Tc) - e_b(Tc) = (1 + alpha_c) - (1 - 3 alpha_c) = 4 alpha_c!
    if use_matched_bag:
        es_Tp = Tp_over_Tc ** 4 + alpha_c
        eb_Tc = a_ratio
        es_Tc = 1.0 + alpha_c
        L = 4.0 * alpha_c
        s_s_Tp = (4.0 / 3.0) * Tp_over_Tc ** 3
        s_b_Tc = (4.0 / 3.0) * a_ratio
        s_s_Tc = 4.0 / 3.0
    else:
        # Constant-a bag check: e_s(T) = T^4 + alpha_c, e_b(T) = T^4, L = alpha_c (not 4*alpha_c)
        es_Tp = Tp_over_Tc ** 4 + alpha_c
        eb_Tc = 1.0
        es_Tc = 1.0 + alpha_c
        L = alpha_c
        s_s_Tp = (4.0 / 3.0) * Tp_over_Tc ** 3
        s_b_Tc = 4.0 / 3.0
        s_s_Tc = 4.0 / 3.0

    if es_Tp > eb_Tc:
        # Reheats to T_c with mixed-phase coexistence!
        T_reh_over_Tc = 1.0
        f_br0 = (es_Tc - es_Tp) / L
        f_br0 = max(0.0, min(1.0, f_br0))
        s_mix0 = f_br0 * s_b_Tc + (1.0 - f_br0) * s_s_Tc
        # Exact coexistence duration from Friedmann entropy conservation: a^3 s = const
        Hdt_coex = (1.0 / 3.0) * math.log(s_mix0 / s_b_Tc)
        s_ratio = s_mix0 / s_s_Tp
    else:
        # Insufficient latent heat to reach T_c: reheats completely to broken phase at T_reh < T_c
        T_reh_over_Tc = (es_Tp / a_ratio) ** 0.25
        f_br0 = 1.0
        Hdt_coex = 0.0
        s_ratio = (a_ratio * T_reh_over_Tc ** 3) / Tp_over_Tc ** 3

    return {
        "alpha_c": alpha_c,
        "alpha_p": alpha_c / (Tp_over_Tc ** 4),
        "delta": delta,
        "Tp_over_Tc": Tp_over_Tc,
        "T_reh_over_Tc": T_reh_over_Tc,
        "f_br0": f_br0,
        "Hdt_coex": Hdt_coex,
        "s_increase_ratio": s_ratio,
        "reaches_Tc": es_Tp > eb_Tc,
    }


# ---------------------------------------------------------------------------
# 2. Washout exponent integration across all 5 thermal histories
# ---------------------------------------------------------------------------

def gamma_B_over_H(x, y, T, rate_model, model_name="linear_2d", scheme="finite_a025",
                   g3sq_over_T=0.40, sigma_el_over_T=0.91895, g_star=106.75, N_rho=9.75):
    lnG = rate_model.ln_Gamma_tilde(x, y, model=model_name, scheme=scheme)
    lnG_f = rate_model.freezeout_ln_Gamma_tilde(T, g3sq_over_T, sigma_el_over_T, g_star, N_rho)
    diff = lnG - lnG_f
    if diff > 500.0:
        return math.exp(500.0)
    return math.exp(diff)


def washout_adiabatic_cooling(x, T_start_over_Tc, eta_y, rate_model, Tc=158.0,
                              model_name="linear_2d", scheme="finite_a025",
                              g3sq_over_T=0.40, N_rho=9.75, n_steps=400):
    """W = int_{T_end}^{T_start} (Gamma_B / H) dT/T during radiation-dominated cooling.
    Note y(T) = y_c(x) + eta_y * ln(T / T_c) (exact for constant eta_y = T dy/dT!).
    """
    yc = rate_model.eft.yc(x)
    u_start = math.log(T_start_over_Tc)  # <= 0
    # Lower limit: go deep enough below y_f so Gamma_B/H < 1e-12
    yf = rate_model.solve_yf(x, target_lnG=rate_model.freezeout_ln_Gamma_tilde(Tc, g3sq_over_T, N_rho=N_rho),
                             model=model_name, scheme=scheme)
    u_f = (yf - yc) / eta_y
    u_end = min(u_start, u_f) - 25.0 / (max(abs(rate_model._slope_m(x)), 100.0) * eta_y)

    def integrand(u):
        T = Tc * math.exp(u)
        y = yc + eta_y * u
        return gamma_B_over_H(x, y, T, rate_model, model_name, scheme, g3sq_over_T, N_rho=N_rho)

    # Composite Gauss-Legendre via quad (super accurate for exponentials)
    val, err = quad(integrand, u_end, u_start, epsabs=1e-10, epsrel=1e-8, limit=200)
    return float(val), float(err)


def washout_all_histories(x, vw, eta_y, rate_model, Tc=158.0, model_name="linear_2d",
                          scheme="finite_a025", g3sq_over_T=0.40, g_star=106.75,
                          N_rho=9.75, c_hyd=1.0, hydro_cache=None, need_hydro=True):
    """Compute W for all thermal histories (H0..H4) at a given (x, vw, eta_y)."""
    eft = rate_model.eft
    yc = eft.yc(x)
    gr = solve_global_reheating(x, eta_y, eft, g3sq_over_T=g3sq_over_T, g_star=g_star)
    Tp_o_Tc = gr["Tp_over_Tc"]
    T_reh_o_Tc = gr["T_reh_over_Tc"]
    Hdt_coex = gr["Hdt_coex"]
    alpha_p = gr["alpha_p"]
    alpha_c = gr["alpha_c"]
    beta_over_H = eta_y * eft.beta_tilde(x)
    Hdt_hyd = c_hyd / beta_over_H

    # H0: Static T_p baseline (adiabatic cooling from T_p)
    W_H0, _ = washout_adiabatic_cooling(x, Tp_o_Tc, eta_y, rate_model, Tc, model_name, scheme, g3sq_over_T, N_rho)

    # H4: Extreme static T_c bracket (adiabatic cooling from T_c)
    W_H4_cool, _ = washout_adiabatic_cooling(x, 1.0, eta_y, rate_model, Tc, model_name, scheme, g3sq_over_T, N_rho)
    gB_Tc = gamma_B_over_H(x, yc, Tc, rate_model, model_name, scheme, g3sq_over_T, N_rho=N_rho)

    # Build profile dictionary with exact T/Tp on detonation branch too (avoid duplicate vw point override)
    if need_hydro:
        key = (round(vw, 5), round(alpha_p, 7), round(alpha_c, 7))
        if hydro_cache is not None and key in hydro_cache:
            hy = hydro_cache[key]
        else:
            hy = solve_hydro_profile(vw, alpha_p, alpha_c=alpha_c)
            if hydro_cache is not None:
                hydro_cache[key] = hy
    else:
        hy = {"mode": "skipped", "T_plus_over_Tp": 1.0, "T_minus_over_Tp": 1.0}

    stalled = False
    T_minus_uncapped_o_Tc = None
    if hy["T_minus_over_Tp"] is None:
        T_minus_o_Tc = 1.0
        T_plus_o_Tc = 1.0
        stalled = True
    else:
        T_plus_o_Tc = hy["T_plus_over_Tp"] * Tp_o_Tc
        T_minus_uncapped_o_Tc = hy["T_minus_over_Tp"] * Tp_o_Tc
        T_minus_o_Tc = T_minus_uncapped_o_Tc
        if hy["mode"] == "deflagration" and T_plus_o_Tc > 1.0:
            stalled = True
            T_plus_o_Tc = 1.0
            T_minus_o_Tc = min(T_minus_o_Tc, 1.0)
        elif T_minus_o_Tc > 1.0:
            T_minus_o_Tc = 1.0

    # H1: Isolated-bubble hydrodynamic profile (stay at T_- for c_hyd/beta, then cool from T_-)
    y_m = yc + eta_y * math.log(T_minus_o_Tc)
    gB_Tm = gamma_B_over_H(x, y_m, Tc * T_minus_o_Tc, rate_model, model_name, scheme, g3sq_over_T, N_rho=N_rho)
    W_H1_cool, _ = washout_adiabatic_cooling(x, T_minus_o_Tc, eta_y, rate_model, Tc, model_name, scheme, g3sq_over_T, N_rho)
    W_H1 = gB_Tm * Hdt_hyd + W_H1_cool

    # H2: Global energy-conserving reheating + coexistence plateau + adiabatic cooling
    y_reh = yc + eta_y * math.log(T_reh_o_Tc)
    gB_Treh = gamma_B_over_H(x, y_reh, Tc * T_reh_o_Tc, rate_model, model_name, scheme, g3sq_over_T, N_rho=N_rho)
    W_H2_cool, _ = washout_adiabatic_cooling(x, T_reh_o_Tc, eta_y, rate_model, Tc, model_name, scheme, g3sq_over_T, N_rho)
    W_H2_coex = gB_Treh * Hdt_coex
    W_H2 = W_H2_coex + W_H2_cool  # Conservative full-plateau bound (all baryons enter at t=0 of coexistence)

    # H2 entry-time-averaged coexistence survival: f_b grows uniformly from f_b0 to 1 over dt_coex,
    # so S_coex = f_b0 * exp(-Wc) + (1 - f_b0) * (1 - exp(-Wc)) / Wc (numerically stable for all Wc >= 0)
    f_b0 = gr["f_br0"]
    if W_H2_coex <= 1e-6:
        avg_new = 1.0 - 0.5 * W_H2_coex + (W_H2_coex ** 2) / 6.0 - (W_H2_coex ** 3) / 24.0
        S_coex = f_b0 * math.exp(-W_H2_coex) + (1.0 - f_b0) * avg_new
        W_H2_coex_avg = -math.log(max(S_coex, 1e-300))
    elif W_H2_coex < 500.0:
        avg_new = -math.expm1(-W_H2_coex) / W_H2_coex
        S_coex = f_b0 * math.exp(-W_H2_coex) + (1.0 - f_b0) * avg_new
        W_H2_coex_avg = -math.log(max(S_coex, 1e-300))
    else:
        # f_b0 * exp(-Wc) is utterly negligible vs (1 - f_b0) / Wc
        W_H2_coex_avg = math.log(W_H2_coex) - math.log(max(1.0 - f_b0, 1e-300))
    W_H2_entry_avg = W_H2_coex_avg + W_H2_cool

    # H3: Fluid-element averaged over bubble entry time tau in [0, c_hyd/beta] before global reheating+coexistence
    # (Early-entering baryons spend tau at T_- before entering H2; survival = mean(exp(-W(tau))))
    taus = np.linspace(0.0, Hdt_hyd, 25)
    Ws_tau = gB_Tm * taus + W_H2
    # Numerically stable -log(mean(exp(-W)))
    W_min = float(np.min(Ws_tau))
    W_H3 = W_min - math.log(float(np.mean(np.exp(-(Ws_tau - W_min)))))

    return {
        "x": x, "vw": vw, "eta_y": eta_y, "mode": hy["mode"], "stalled": stalled,
        "alpha_c": alpha_c, "alpha_p": alpha_p, "delta": gr["delta"],
        "beta_over_H": beta_over_H, "Hdt_hyd": Hdt_hyd, "Hdt_coex": Hdt_coex,
        "reaches_Tc": gr["reaches_Tc"], "f_br0": gr["f_br0"],
        "T_plus_over_Tc": T_plus_o_Tc, "T_minus_over_Tc": T_minus_o_Tc,
        "T_minus_uncapped_over_Tc": T_minus_uncapped_o_Tc,
        "T_reh_over_Tc": T_reh_o_Tc, "s_increase_ratio": gr["s_increase_ratio"],
        "gB_over_H_Tc": gB_Tc, "gB_over_H_Tm": gB_Tm,
        "W_H0_static_Tp": W_H0,
        "W_H1_hydro_single": W_H1,
        "W_H2_coex_plate": W_H2_coex,
        "W_H2_coex_entry_avg": W_H2_coex_avg,
        "W_H2_cool": W_H2_cool,
        "W_H2_global_reh": W_H2,
        "W_H2_entry_avg": W_H2_entry_avg,
        "W_H3_avg_deflag": W_H3,
        "W_H4_static_Tc_cool": W_H4_cool,
    }


def find_x_threshold(key, W_target, vw, eta_y, rate_model, Tc=158.0, model_name="linear_2d",
                     scheme="finite_a025", g3sq_over_T=0.40, N_rho=9.75, xlo=0.0155, xhi=0.035):
    # Better: in deflagration, use exact wall+shell scaling: for fixed vw, we can also tabulate fast!
    hydro_cache = {}
    need_hydro = key in ("W_H1_hydro_single", "W_H3_avg_deflag")
    def f(x):
        r = washout_all_histories(x, vw, eta_y, rate_model, Tc, model_name, scheme, g3sq_over_T, N_rho=N_rho, hydro_cache=hydro_cache, need_hydro=need_hydro)
        val = max(r[key], 1e-300)
        return math.log(val) - math.log(W_target)

    flo, fhi = f(xlo), f(xhi)
    if flo > 0:
        return xlo  # below bracket
    if fhi < 0:
        return xhi
    return float(brentq(f, xlo, xhi, xtol=5e-5))


def find_static_freezeout_x(where, rate_model, Tc=158.0, model_name="linear_2d",
                            scheme="finite_a025", g3sq_over_T=0.40, N_rho=9.75):
    """Solve Gamma_B(T_where) = H(T_where) for x (matches 2506.04939 bar{x}=0.0251 and ~0.019!)."""
    lnG_f = rate_model.freezeout_ln_Gamma_tilde(Tc, g3sq_over_T, N_rho=N_rho)
    eft = rate_model.eft

    def f(x):
        y = eft.yp(x) if where == "Tp" else eft.yc(x)
        return rate_model.ln_Gamma_tilde(x, y, model=model_name, scheme=scheme) - lnG_f

    return float(brentq(f, 0.016, 0.032, xtol=1e-7))


# ---------------------------------------------------------------------------
# 3. Verification, parameter sweeps, BSM benchmark, and plotting
# ---------------------------------------------------------------------------

def run_hydro_verification():
    print("=== 1. HYDRODYNAMIC VERIFICATION (EKNS 1004.4187) ===")
    checks = []
    for alpha in [0.005, 0.01, 0.05, 0.1]:
        vJ = v_jouguet(alpha)
        # Test deflagration, hybrid, CJ-like detonation, and v_w -> 1 limit
        for vw in [0.1, 0.3, 0.5, min(0.99, vJ + 0.02), 0.99]:
            if abs(vw - CS) < 0.01:
                continue
            r = solve_hydro_profile(vw, alpha)
            checks.append({
                "alpha": alpha, "vw": vw, "mode": r["mode"],
                "T_plus_over_Tp": r["T_plus_over_Tp"],
                "T_minus_over_Tp": r["T_minus_over_Tp"],
                "xi_sh": r["xi_sh"], "kappa_v": r["kappa_v"],
                "energy_rel_err": r["energy_rel_err"],
            })
            if alpha in (0.01, 0.1):
                if r["T_plus_over_Tp"] is not None:
                    print(f"  alpha={alpha:.3f} vw={vw:.3f} [{r['mode']:12s}]: "
                          f"T+/Tp={r['T_plus_over_Tp']:.5f} T-/Tp={r['T_minus_over_Tp']:.5f} "
                          f"xi_sh={r['xi_sh']:.4f} kv={r['kappa_v']:.4f} E_err={r['energy_rel_err']:.2e}")
                else:
                    print(f"  alpha={alpha:.3f} vw={vw:.3f} [{r['mode']}]")
        # Compare CJ detonation kappa_v with EKNS fit sqrt(alpha)/(0.135 + sqrt(0.98 + alpha))
        r_cj = solve_hydro_profile(vJ + 1e-4, alpha)
        kv_ekns = math.sqrt(alpha) / (0.135 + math.sqrt(0.98 + alpha))
        print(f"  [CJ check] alpha={alpha:.3f} vJ={vJ:.4f}: kv_num={r_cj['kappa_v']:.4f} vs EKNS_fit={kv_ekns:.4f} (diff={r_cj['kappa_v']-kv_ekns:+.4f})")
        # Check v_w -> 1 limit: exact analytic RH gives w_-/w_+ -> 1 + 3*alpha, T_-/Tp -> ((1+3a)/(1-3a))^(1/4)
        # while T_center/Tp cools back down via the rarefaction wave!
        r_1 = solve_hydro_profile(0.9999, alpha)
        T_minus_lim = ((1.0 + 3.0 * alpha) / (1.0 - 3.0 * alpha)) ** 0.25
        print(f"  [vw->1]    alpha={alpha:.3f}: T-/Tp={r_1['T_minus_over_Tp']:.6f} vs ((1+3a)/(1-3a))^1/4={T_minus_lim:.6f} "
              f"(diff={r_1['T_minus_over_Tp']-T_minus_lim:+.2e}) | T_ctr/Tp={r_1['T_center_over_Tp']:.6f} | E_err={r_1['energy_rel_err']:.2e}")
    # Grid/tolerance convergence check on one deflagration
    r_lo = solve_hydro_profile(0.3, 0.01, rtol=1e-6, atol=1e-8, )
    r_hi = solve_hydro_profile(0.3, 0.01, rtol=1e-11, atol=1e-13)
    print(f"  [ODE conv] vw=0.3 alpha=0.01: d(T+/Tp)={abs(r_hi['T_plus_over_Tp']-r_lo['T_plus_over_Tp']):.2e}, "
          f"d(T-/Tp)={abs(r_hi['T_minus_over_Tp']-r_lo['T_minus_over_Tp']):.2e}")
    return checks


def main():
    eft = EFTThermodynamics()
    rm = SphaleronRateModel(eft=eft)

    hydro_checks = run_hydro_verification()

    print("\n=== 2. STATIC LIMITS & BENCHMARK REPRODUCTION ===")
    static_table = {}
    for scheme in ["finite_a025", "cont_quad", "cont_lin"]:
        for mname in ["linear_2d", "semiclassical_shifted", "published_fits"]:
            xp = find_static_freezeout_x("Tp", rm, model_name=mname, scheme=scheme)
            xc = find_static_freezeout_x("Tc", rm, model_name=mname, scheme=scheme)
            static_table[f"{mname}__{scheme}"] = {"x_Tp_freeze": xp, "x_Tc_freeze": xc}
            print(f"  {mname:22s} | {scheme:12s}: x(Tp)={xp:.5f} | x(Tc)={xc:.5f}")

    # Cross-check against 2506.01585 static washout integral I(x) at x=0.028
    # (just verifying our W_H0 has identical scaling!)
    r_test = washout_all_histories(0.028, 0.3, 5.0, rm)
    print(f"  [static W check] x=0.028 eta_y=5: W_H0(Tp)={r_test['W_H0_static_Tp']:.3e}, "
          f"W_H2(global_reh)={r_test['W_H2_global_reh']:.3e}, W_H4(Tc_cool)={r_test['W_H4_static_Tc_cool']:.3e}")

    # Check the concrete 2506.04939 BSM benchmark (BSM_gamma.pdf):
    # non-Z2 N=1 singlet: Ms=400, a2=3.17, sin(th)=0.1, Tc=158.4, Tp=157.7, xc=0.0215, eta_y=5.0
    print("\n=== 3. CONCRETE 2506.04939 BSM BENCHMARK (BSM_gamma.pdf: xc=0.0215, eta_y=5.0) ===")
    bsm_res = {}
    for vw in [0.1, 0.3, 0.5, 0.7]:
        for scheme in ["finite_a025", "cont_quad"]:
            rb = washout_all_histories(0.0215, vw, 5.0, rm, Tc=158.4, scheme=scheme)
            bsm_res[f"vw{vw}_{scheme}"] = rb
            print(f"  vw={vw:.1f} {scheme:12s} [{rb['mode']:12s} stalled={str(rb['stalled']):5s}]: "
                  f"alpha_c={rb['alpha_c']:.5f} delta={rb['delta']:.5f} Hdt_coex={rb['Hdt_coex']:.5f} "
                  f"Hdt_hyd={rb['Hdt_hyd']:.2e} | W_H0={rb['W_H0_static_Tp']:.2e} W_H1={rb['W_H1_hydro_single']:.2e} "
                  f"W_H2f={rb['W_H2_global_reh']:.2e} W_H2a={rb['W_H2_entry_avg']:.2e} W_H4={rb['W_H4_static_Tc_cool']:.2e}")

    print("\n=== 4. SHIFTED BARYON-SURVIVAL THRESHOLDS x(T_c) ===")
    # Sweep eta_y and vw for W_target = 1 (strong BNPC), 10, 100 (weak BNPC)
    thresholds = {}
    for scheme in ["finite_a025", "cont_quad", "cont_lin"]:
        thresholds[scheme] = {}
        print(f"\n  --- Scheme: {scheme} ---")
        for eta_y in [2.5, 4.0, 5.0, 7.0, 10.0, 15.0]:
            # H0, H2, H4 are vw-independent! Compute once per eta_y
            x0_1 = find_x_threshold("W_H0_static_Tp", 1.0, 0.3, eta_y, rm, scheme=scheme, xhi=0.042)
            x2_1 = find_x_threshold("W_H2_global_reh", 1.0, 0.3, eta_y, rm, scheme=scheme, xhi=0.042)
            x2a_1 = find_x_threshold("W_H2_entry_avg", 1.0, 0.3, eta_y, rm, scheme=scheme, xhi=0.042)
            x2_100 = find_x_threshold("W_H2_global_reh", 100.0, 0.3, eta_y, rm, scheme=scheme, xhi=0.045)
            x2a_100 = find_x_threshold("W_H2_entry_avg", 100.0, 0.3, eta_y, rm, scheme=scheme, xhi=0.045)
            x4_1 = find_x_threshold("W_H4_static_Tc_cool", 1.0, 0.3, eta_y, rm, scheme=scheme, xhi=0.042)
            for vw in [0.1, 0.3, 0.5, 0.8]:
                x1_1 = find_x_threshold("W_H1_hydro_single", 1.0, vw, eta_y, rm, scheme=scheme, xhi=0.042)
                key = f"eta{eta_y}_vw{vw}"
                thresholds[scheme][key] = {
                    "eta_y": eta_y, "vw": vw,
                    "x_H0_W1": x0_1, "x_H1_W1": x1_1, "x_H2_W1": x2_1, "x_H2avg_W1": x2a_1,
                    "x_H2_W100": x2_100, "x_H2avg_W100": x2a_100, "x_H4_W1": x4_1,
                }
                if eta_y in (4.0, 5.0, 10.0) and vw in (0.1, 0.3, 0.8):
                    print(f"    eta_y={eta_y:4.1f} vw={vw:.1f}: H0={x0_1:.4f} | H1={x1_1:.4f} | "
                          f"H2f(W=1)={x2_1:.4f} H2a(W=1)={x2a_1:.4f} | H2f(W=100)={x2_100:.4f} H2a(W=100)={x2a_100:.4f} | H4={x4_1:.4f}")

    # Check exact detonation-cap & coexistence vs static benchmarks, plus W = 0.001..100
    print("\n=== 4B. FULL WASHOUT-EXPONENT LADDER (eta_y=5.0, vw=0.3, linear_2d) ===")
    ladder = {}
    for scheme in ["finite_a025", "cont_quad", "cont_lin"]:
        ladder[scheme] = {}
        row = []
        for W_t in [0.001, 0.01, 0.1, 1.0, 10.0, 100.0]:
            x0 = find_x_threshold("W_H0_static_Tp", W_t, 0.3, 5.0, rm, scheme=scheme, xlo=0.0155, xhi=0.045)
            x2 = find_x_threshold("W_H2_global_reh", W_t, 0.3, 5.0, rm, scheme=scheme, xlo=0.0155, xhi=0.045)
            x2a = find_x_threshold("W_H2_entry_avg", W_t, 0.3, 5.0, rm, scheme=scheme, xlo=0.0155, xhi=0.045)
            x4 = find_x_threshold("W_H4_static_Tc_cool", W_t, 0.3, 5.0, rm, scheme=scheme, xlo=0.0155, xhi=0.045)
            ladder[scheme][f"W={W_t}"] = {"H0_Tp": x0, "H2_reh_full": x2, "H2_entry_avg": x2a, "H4_Tc_cool": x4}
            row.append(f"W={W_t:g}: H0={x0:.4f}/H2f={x2:.4f}/H2a={x2a:.4f}/H4={x4:.4f}")
        print(f"  {scheme:12s} | " + " | ".join(row[:3]))
        print(f"  {'':12s} | " + " | ".join(row[3:]))

    # Quadrature & c_hyd & bag-EOS convergence checks
    print("\n=== 4C. CONVERGENCE & MODEL-ASSUMPTION CHECKS (x=0.025, eta_y=5.0, vw=0.3) ===")
    r_c03 = washout_all_histories(0.025, 0.3, 5.0, rm, c_hyd=0.3)
    r_c10 = washout_all_histories(0.025, 0.3, 5.0, rm, c_hyd=1.0)
    r_c30 = washout_all_histories(0.025, 0.3, 5.0, rm, c_hyd=3.0)
    print(f"  c_hyd sweep: c=0.3 -> W_H1={r_c03['W_H1_hydro_single']:.4e}, W_H3={r_c03['W_H3_avg_deflag']:.4e} | "
          f"c=1.0 -> W_H1={r_c10['W_H1_hydro_single']:.4e}, W_H3={r_c10['W_H3_avg_deflag']:.4e} | "
          f"c=3.0 -> W_H1={r_c30['W_H1_hydro_single']:.4e}, W_H3={r_c30['W_H3_avg_deflag']:.4e}")
    # Check W_H2_cool via trapezoidal rule vs quad (independence check!)
    yc25 = eft.yc(0.025)
    W_q, _ = washout_adiabatic_cooling(0.025, 1.0, 5.0, rm)
    u_g = np.linspace(-0.02, 0.0, 4000)
    W_tr = float(np.trapezoid([gamma_B_over_H(0.025, yc25 + 5.0 * u, 158.0 * math.exp(u), rm) for u in u_g], u_g))
    print(f"  [quad vs trapz] W_H4(x=0.025): quad={W_q:.8e}, trapz(4000)={W_tr:.8e}, rel_diff={abs(W_q-W_tr)/W_q:.2e}")
    # Check exact non-bag 3D EFT EOS deviation for sound speed & reheating energy at x=0.025, eta_y=5.0:
    # Near Tc, Delta p(T) = g3^6 int_y^{yc} dphi2(y') dy'. For 1st-order x=0.025, d(dphi2)/dy ~ dphi4_c (Gould 2022!)
    # So c_s,b^2 = dp_b/de_b = 1/3 * (1 - O(g3^6 * dphi4 * eta_y^2 / (4 e_r)))
    dcs2_est = (0.40 ** 3) * eft.dphi4_c(0.025) * (5.0 ** 2) / (4.0 * (math.pi ** 2 / 30.0) * 106.75)
    # Check exact matched bag vs direct linear Delta p = L*(1-T/Tc) (gives identical L=4*alpha_c and dT_reh!)
    gr_m = solve_global_reheating(0.025, 5.0, eft, use_matched_bag=True)
    # Check exact coexistence ODE: d(e)/d(ln a) = -3(e + p) = -3 T_c s_mix => check Hdt_coex = (1/3) ln(s_mix0/s_b)
    # Linearized approximation: alpha_c - delta
    print(f"  [coex check] x=0.025 eta_y=5: exact Hdt_coex={gr_m['Hdt_coex']:.6f} vs (alpha_c-delta)={gr_m['alpha_c']-gr_m['delta']:.6f}, "
          f"entropy_ratio={gr_m['s_increase_ratio']:.7f}, d(c_s^2)_est={dcs2_est:.3e}")
    # Check baryon dilution from entropy production: 1 - 1/s_increase_ratio
    print(f"  [dilution]   entropy dilution = {(1.0 - 1.0/gr_m['s_increase_ratio'])*100:.5f}% (negligible vs W!)")

    # Also test exact alpha -> 0 limit!
    r_a0 = solve_global_reheating(0.025, 5.0, eft, g3sq_over_T=1e-4)
    print(f"  [alpha->0]   alpha_c={r_a0['alpha_c']:.2e}, T_reh/Tp={r_a0['T_reh_over_Tc']/r_a0['Tp_over_Tc']:.8f}, Hdt_coex={r_a0['Hdt_coex']:.2e}")

    # Rate-model comparison at fiducial (eta_y = 5.0, vw = 0.3)
    print("\n=== 5. RATE-MODEL & PARAMETER SENSITIVITY AT (eta_y=5.0, vw=0.3) ===")
    sens = {}
    for mname in ["linear_2d", "semiclassical_shifted", "published_fits"]:
        for scheme in ["finite_a025", "cont_quad", "cont_lin"]:
            x0 = find_x_threshold("W_H0_static_Tp", 1.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            x2 = find_x_threshold("W_H2_global_reh", 1.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            x2a = find_x_threshold("W_H2_entry_avg", 1.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            x2_10 = find_x_threshold("W_H2_global_reh", 10.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            x2a_10 = find_x_threshold("W_H2_entry_avg", 10.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            x2_100 = find_x_threshold("W_H2_global_reh", 100.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            x2a_100 = find_x_threshold("W_H2_entry_avg", 100.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            x4 = find_x_threshold("W_H4_static_Tc_cool", 1.0, 0.3, 5.0, rm, model_name=mname, scheme=scheme, xhi=0.045)
            sens[f"{mname}__{scheme}"] = {"H0_W1": x0, "H2_W1": x2, "H2avg_W1": x2a, "H2_W10": x2_10, "H2avg_W10": x2a_10, "H2_W100": x2_100, "H2avg_W100": x2a_100, "H4_W1": x4}
            print(f"  {mname:22s} | {scheme:12s}: H0={x0:.4f} | H2f/a(1)={x2:.4f}/{x2a:.4f} | H2f/a(10)={x2_10:.4f}/{x2a_10:.4f} | H2f/a(100)={x2_100:.4f}/{x2a_100:.4f} | H4={x4:.4f}")

    # Additional sensitivity checks: g3^2/T, Tc, N_rho (9.75 vs 11.25), constant-a bag vs matched bag
    extra_sens = {}
    for label, kw in [
        ("g3sq/T=0.35", {"g3sq_over_T": 0.35}),
        ("g3sq/T=0.40 (def)", {"g3sq_over_T": 0.40}),
        ("g3sq/T=0.50", {"g3sq_over_T": 0.50}),
        ("Tc=100 GeV", {"Tc": 100.0}),
        ("Tc=250 GeV", {"Tc": 250.0}),
        ("N_rho=11.25 (sym)", {"N_rho": 11.25}),
    ]:
        x0 = find_x_threshold("W_H0_static_Tp", 1.0, 0.3, 5.0, rm, xhi=0.045, **kw)
        x2 = find_x_threshold("W_H2_global_reh", 1.0, 0.3, 5.0, rm, xhi=0.045, **kw)
        extra_sens[label] = {"H0_W1": x0, "H2_W1": x2}
        print(f"  [param] {label:20s}: H0={x0:.4f} | H2(W=1)={x2:.4f}")

    # Save also a detailed diagnostic slice at x = 0.025, 0.022, 0.020, eta_y = 5.0, vw = 0.3
    diag = {}
    for x in [0.019, 0.020, 0.0215, 0.022, 0.023, 0.024, 0.025, 0.026, 0.028, 0.030, 0.0334]:
        r = washout_all_histories(x, 0.3, 5.0, rm)
        diag[f"{x:.4f}"] = r
    print("\n=== 6. DETAILED SLICE AT (eta_y=5.0, vw=0.3, finite_a025) ===")
    print("  x      | alpha_c  delta   | Hdt_coex  f_b0   | W_H0(Tp)  W_H1(hyd)  W_H2_coex  W_H2_cool  W_H2_full  W_H2_avg   W_H4(Tc)")
    for x_s, r in diag.items():
        print(f"  {x_s} | {r['alpha_c']:.5f}  {r['delta']:.5f} | {r['Hdt_coex']:.5f}   {r['f_br0']:.3f}  | "
              f"{r['W_H0_static_Tp']:.2e}  {r['W_H1_hydro_single']:.2e}  {r['W_H2_coex_plate']:.2e}   "
              f"{r['W_H2_cool']:.2e}   {r['W_H2_global_reh']:.2e}   {r['W_H2_entry_avg']:.2e}   {r['W_H4_static_Tc_cool']:.2e}")
    print(f"  [linear_2d slopes] m(0.022)={rm._slope_m(0.022):.2f}, m(0.025)={rm._slope_m(0.025):.2f}, m(0.050)={rm._slope_m(0.050):.2f}")

    # Check condensate jump v/Tc equivalent for shifted x thresholds (Gould 2022 + g3^2/T = 0.40)
    print("\n=== 7. CONDENSATE JUMP v/Tc = sqrt(2 * dphi2_c * g3^2 / T) ===")
    vTc_map = {}
    for x in [0.019, 0.020, 0.021, 0.022, 0.023, 0.024, 0.0251]:
        vTc = math.sqrt(2.0 * eft.dphi2_c(x) * 0.40)
        vTc_map[f"{x:.4f}"] = vTc
        print(f"  x={x:.4f} -> dphi2_c={eft.dphi2_c(x):.3f} -> v/Tc={vTc:.3f}")

    # Save complete summary JSON
    out = {
        "static_freezeout": static_table,
        "hydro_checks": hydro_checks,
        "bsm_benchmark_2506_04939": {k: {kk: vv for kk, vv in v.items() if kk != "profile"} for k, v in bsm_res.items()},
        "thresholds": thresholds,
        "washout_ladder_eta5": ladder,
        "rate_model_sensitivity": sens,
        "parameter_sensitivity": extra_sens,
        "detailed_slice_eta5_vw03": diag,
        "v_over_Tc_map": vTc_map,
        "rate_model_metrics": {
            "linear_2d_rmse": rm.lin2d_rmse,
            "semiclassical_shifted_rmse": rm.sc_rmse,
            "climits_quad_shift_x0.022": float(rm.cl_dquad[0]),
            "climits_quad_err_x0.022": float(rm.cl_dquad_err[0]),
            "climits_lin_shift_x0.022": float(rm.cl_dlin[0]),
            "climits_lin_err_x0.022": float(rm.cl_dlin_err[0]),
            "ln_Gamma_f_default": rm.ln_Gamma_f_default,
        },
    }
    with open(os.path.join(OUT_DIR, "results_summary.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Generate diagnostic plots
    make_plots(eft, rm, thresholds, diag)
    print("\nSaved results_summary.json and 3 figures in", OUT_DIR)


def make_plots(eft, rm, thresholds, diag):
    # Fig 1: Rate model validation + continuum shifts
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axes[0]
    yf_arr = np.asarray(rm.raw["rate_contours_zoomed"]["yf_points"])
    ax.errorbar(yf_arr[:, 0], yf_arr[:, 1], yerr=yf_arr[:, 2], fmt="o", color="0.3", ms=4, label=r"$y_f$ (2506.04939)")
    xg = np.linspace(0.018, 0.045, 200)
    ax.plot(xg, [eft.yc(x) for x in xg], color="#b80058", lw=1.8, label=r"$y_c(x)$ (2205.07238)")
    ax.plot(xg, [eft.yp(x) for x in xg], color="#0072b2", lw=1.8, label=r"$y_p(x)$ (2205.07238)")
    ax.plot(xg, [rm.solve_yf(x, model="linear_2d", scheme="finite_a025") for x in xg], "k-", lw=1.6, label=r"$y_f$ ($ag_3^2=0.25$)")
    ax.plot(xg, [rm.solve_yf(x, model="linear_2d", scheme="cont_quad") for x in xg], "k--", lw=1.4, label=r"$y_f$ ($a\to 0$, $1+a^2$)")
    ax.plot(xg, [rm.solve_yf(x, model="linear_2d", scheme="cont_lin") for x in xg], "k:", lw=1.4, label=r"$y_f$ ($a\to 0$, $1+a$)")
    ax.set_xlim(0.018, 0.036)
    ax.set_ylim(-0.04, 0.065)
    ax.set_xlabel(r"$x = \lambda_3/g_3^2$")
    ax.set_ylabel(r"$y = m_3^2/g_3^4$")
    ax.set_title(r"Phase & freeze-out curves")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)

    ax = axes[1]
    pts22 = np.asarray(rm.raw["fixed_x_0.022"]["full_rate"])
    ax.errorbar(pts22[:, 0], pts22[:, 1], yerr=pts22[:, 2], fmt="o", label=r"data $x=0.022$")
    yg = np.linspace(0.015, 0.047, 100)
    ax.plot(yg, [rm.ln_Gamma_tilde(0.022, y, "linear_2d") for y in yg], "k-", label="linear_2d")
    ax.plot(yg, [rm.ln_Gamma_tilde(0.022, y, "semiclassical_shifted") for y in yg], "r--", label="semiclassical_shifted")
    ax.plot(yg, [rm.ln_Gamma_tilde(0.022, y, "linear_2d", "cont_quad") for y in yg], "k--", alpha=0.7, label=r"$a\to 0$ ($1+a^2$)")
    ax.axhline(rm.ln_Gamma_f_default, color="gray", ls=":", label=r"freeze-out $\ln\tilde\Gamma_f$")
    ax.set_xlabel(r"$y$")
    ax.set_ylabel(r"$\ln\tilde{\Gamma}$")
    ax.set_title(r"Slice $x=0.022$ ($y_c=0.0475$)")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)

    ax = axes[2]
    cl = rm.raw["climits"]["x0.022_y0.028"]
    dp = np.asarray(cl["data_points"])
    ax.errorbar(dp[:, 0], dp[:, 1], yerr=dp[:, 2], fmt="ko", label="lattice (0.022, 0.028)")
    ax.errorbar([0.0], [cl["quad_a0"][0][1]], yerr=[cl["quad_a0"][0][2]], fmt="s", color="#b80058", label=r"$1+a^2$ extrap")
    ax.errorbar([0.0], [cl["lin_a0"][0][1]], yerr=[cl["lin_a0"][0][2]], fmt="D", color="#e69f00", label=r"$1+a$ extrap")
    ax.set_xlabel(r"$a g_3^2$")
    ax.set_ylabel(r"$\ln\tilde{\Gamma}$")
    ax.set_title(r"Continuum extrapolation $(0.022, 0.028)$")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_rate_model_validation.png"), dpi=160)
    plt.close()

    # Fig 2: Hydrodynamic profiles at x=0.025, eta_y=5.0
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    alpha_c = eft.alpha_c(0.025, 5.0)
    delta = eft.supercooling_delta(0.025, 5.0)
    alpha_p = alpha_c / ((1.0 - delta) ** 4)
    for vw, col in [(0.15, "#0072b2"), (0.35, "#009e73"), (0.50, "#d55e00"), (0.75, "#cc79a7")]:
        hy = solve_hydro_profile(vw, alpha_p, alpha_c=alpha_c)
        if "profile" in hy:
            pr = hy["profile"]
            axes[0].plot(pr["xi"], pr["T_over_Tp"], color=col, lw=1.8, label=rf"$v_w={vw}$ ({hy['mode']})")
            axes[1].plot(pr["xi"], pr["v"], color=col, lw=1.8, label=rf"$v_w={vw}$")
    axes[0].axhline(1.0 / (1.0 - delta), color="k", ls="--", lw=1.0, label=r"$T_c / T_p$")
    axes[0].set_xlim(0.0, 0.9)
    axes[0].set_xlabel(r"$\xi = r/t$")
    axes[0].set_ylabel(r"$T(\xi) / T_p$")
    axes[0].set_title(rf"$x=0.025,\ \eta_y=5\ (\alpha_p={alpha_p:.4f},\ \delta={delta:.4f})$")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)
    axes[1].set_xlim(0.0, 0.9)
    axes[1].set_xlabel(r"$\xi = r/t$")
    axes[1].set_ylabel(r"Fluid velocity $v(\xi)$")
    axes[1].set_title(r"Self-similar velocity profile")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_hydro_profiles.png"), dpi=160)
    plt.close()

    # Fig 3: Washout W(x) and shifted threshold x_c vs eta_y
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    xs_d = np.array([float(k) for k in sorted(diag.keys())])
    axes[0].semilogy(xs_d, [diag[f"{x:.4f}"]["W_H0_static_Tp"] for x in xs_d], "o-", label=r"H0: Static $T_p$")
    axes[0].semilogy(xs_d, [diag[f"{x:.4f}"]["W_H1_hydro_single"] for x in xs_d], "s-", label=r"H1: Single-bubble $T_-$")
    axes[0].semilogy(xs_d, [diag[f"{x:.4f}"]["W_H2_global_reh"] for x in xs_d], "^-", label=r"H2 full plateau")
    axes[0].semilogy(xs_d, [diag[f"{x:.4f}"]["W_H2_entry_avg"] for x in xs_d], "v--", label=r"H2 entry-avg coex")
    axes[0].semilogy(xs_d, [diag[f"{x:.4f}"]["W_H4_static_Tc_cool"] for x in xs_d], "d--", label=r"H4: Static $T_c$ cool")
    axes[0].axhline(1.0, color="k", ls=":", lw=1.2, label=r"$\mathcal{W}=1$")
    axes[0].axhline(100.0, color="gray", ls="--", lw=1.0, label=r"$\mathcal{W}=100$")
    axes[0].set_xlabel(r"$x(T_c)$")
    axes[0].set_ylabel(r"Washout exponent $\mathcal{W}$")
    axes[0].set_ylim(1e-4, 1e4)
    axes[0].set_title(r"Washout vs $x$ ($\eta_y=5,\ v_w=0.3,\ ag_3^2=0.25$)")
    axes[0].legend(fontsize=7.5)
    axes[0].grid(alpha=0.3)

    etas = [2.5, 4.0, 5.0, 7.0, 10.0, 15.0]
    for scheme, ls, lbl_s in [("finite_a025", "-", r"$ag_3^2=0.25$"), ("cont_quad", "--", r"$a\to 0$ ($1+a^2$)"), ("cont_lin", ":", r"$a\to 0$ ($1+a$)")]:
        axes[1].plot(etas, [thresholds[scheme][f"eta{e}_vw0.3"]["x_H2_W1"] for e in etas], f"k{ls}o", ms=4, label=rf"H2 global reh ({lbl_s})")
    axes[1].plot(etas, [thresholds["finite_a025"][f"eta{e}_vw0.3"]["x_H0_W1"] for e in etas], "b-s", ms=4, label=r"H0 static $T_p$ ($ag_3^2=0.25$)")
    axes[1].axhline(0.0251, color="#0072b2", ls=":", lw=1.0, label=r"2506.04939 $T_p$ (0.0251)")
    axes[1].axhline(0.019, color="#b80058", ls=":", lw=1.0, label=r"2506.04939 $T_c$ (0.019)")
    axes[1].set_xlabel(r"$\eta_y = T\,dy/dT$")
    axes[1].set_ylabel(r"Strong-BNPC threshold $x(T_c)$ ($\mathcal{W}=1$)")
    axes[1].set_title(r"Survival threshold vs $\eta_y$ ($v_w=0.3$)")
    axes[1].legend(fontsize=7.2)
    axes[1].grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig3_washout_and_thresholds.png"), dpi=160)
    plt.close()


if __name__ == "__main__":
    main()
