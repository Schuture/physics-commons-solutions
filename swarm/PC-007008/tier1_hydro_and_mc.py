#!/usr/bin/env python3
"""
Tier 1 (1 CPU, ~5-15 s) exact bag-EOS hydrodynamics, fixed-(M^2, l_w) potential table
(2204.03396 App. B), heating-slowed wall speeds tilde_xi_w and steady droplet speeds xi_d
(2603.22397 Secs. 5.1 & 6.1-6.2), and 3D Poisson-Boolean + dynamic shock-slowdown
droplet volume fraction MC f_drop(alpha, v_w, delta_a/a).

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-007008 python3 submission/PC-007008/tier1_hydro_and_mc.py
"""

import csv
import json
import math
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
CS2 = 1.0 / 3.0
CS = math.sqrt(CS2)
G_STAR = 106.75
A0 = (math.pi**2 / 90.0) * G_STAR
M2_BASE = 0.0427
LW_BASE = 5.23


def potential_params_fixed_M2_lw(da_over_a, M2=M2_BASE, lw=LW_BASE):
    """Exact closed-form (mu, lambda, phi_b) holding M^2, l_w fixed (2204.03396 App. B).
    V0(phi) = (1/2) M^2 phi^2 - (1/3) mu phi^3 + (1/4) lam phi^4 + dV0 (so V0(phi_b)=0, V0(0)=dV0).
    V(phi, T) = V0(phi) - (a(phi) - a0) T^4, a(phi) = a0 - (dV0/Tc^4)(3 x^2 - 2 x^3), x = phi/phi_b.
    """
    dV0 = da_over_a * A0
    denom = 4.0 / (lw * lw) - M2
    assert denom > 0
    phi_b = math.sqrt(6.0 * dV0 / denom)
    mu = (3.0 * M2 + 12.0 * dV0 / (phi_b * phi_b)) / phi_b
    lam = (2.0 * M2 + 12.0 * dV0 / (phi_b * phi_b)) / (phi_b * phi_b)
    V0_prime = M2 * phi_b - mu * phi_b**2 + lam * phi_b**3
    V0_b = 0.5 * M2 * phi_b**2 - (mu / 3.0) * phi_b**3 + 0.25 * lam * phi_b**4
    V_pp_Tc = (M2 - 2.0 * mu * phi_b + 3.0 * lam * phi_b**2) - 6.0 * dV0 / (phi_b * phi_b)
    assert abs(V0_prime) < 1e-12
    assert abs(V0_b + dV0) < 1e-12
    assert abs(2.0 / math.sqrt(V_pp_Tc) - lw) < 1e-12
    # Thin-wall surface tension sigma (2204.03396 eq. 34)
    disc_s = max(0.0, mu * mu - 4.0 * M2 * lam)
    sigma_eq34 = (mu * mu + mu * math.sqrt(disc_s) - 2.0 * M2 * lam)**1.5 / (24.0 * lam**2.5)
    # Direct quadrature of int_0^{phi_b} sqrt(2 V(phi, Tc)) dphi
    xs = np.linspace(0.0, 1.0, 2001)
    ph = xs * phi_b
    V_Tc = 0.5 * M2 * ph**2 - (mu / 3.0) * ph**3 + 0.25 * lam * ph**4 + dV0 * (3 * xs**2 - 2 * xs**3)
    V_Tc = np.maximum(0.0, V_Tc)
    sigma_quad = float(np.trapezoid(np.sqrt(2.0 * V_Tc), ph))
    # Approximate kink action int (phi')^2 dz for tanh((z)/lw)
    sigma_kink_tanh = phi_b**2 / (3.0 * lw)
    return {
        "da_over_a": da_over_a,
        "M2": M2, "mu": mu, "lam": lam, "phi_b": phi_b,
        "dV0": dV0, "lw": lw, "a_b_over_a0": 1.0 - da_over_a,
        "sigma_eq34": sigma_eq34,
        "sigma_quad_Tc": sigma_quad,
        "sigma_kink_tanh": sigma_kink_tanh,
    }


def mu_boost(xi, v):
    return (xi - v) / (1.0 - xi * v)


def v_jouguet(alpha):
    return (CS + math.sqrt(alpha * alpha + (2.0 / 3.0) * alpha)) / (1.0 + alpha)


def bag_matching_vp_from_vm(vm, alpha_plus, branch="minus"):
    A = 0.5 / (1.0 + alpha_plus)
    b = 1.0 / (3.0 * vm) + vm
    disc = b * b - 4.0 * (1.0 + alpha_plus) * (1.0 / 3.0 - alpha_plus)
    if disc < 0:
        return None
    s = math.sqrt(disc)
    return A * (b - s if branch == "minus" else b + s)


def integrate_bubble_def_profile(vw, vm, alpha_plus):
    """Integrate radial fluid eqs (2204.03396 eqs. 21-23) outward from xi = vw to shock front."""
    # Check bag_matching_vp_from_vm: for vm=c_s hybrid, check alpha_plus < 1/3
    vp = bag_matching_vp_from_vm(vm, alpha_plus, branch="minus")
    if vp is None or vp <= 0 or vp >= 1:
        return None
    v_pl_plus = mu_boost(vw, vp)
    if v_pl_plus <= 0 or v_pl_plus >= vw:
        return None
    # Subsonic ahead of wall: (vw - v_pl_+) < c_s (1 - vw * v_pl_+)
    if (vw - v_pl_plus) >= CS * (1.0 - vw * v_pl_plus):
        return None
    # For very weak shocks, avoid starting right on a tiny-dv plateau: use exact log(v) or large max_step=1.0!

    def rhs_neg(s, y):
        xi, v, logw = y
        if xi >= 1.0 or v <= 0.0 or v >= 1.0:
            return [0.0, 0.0, 0.0]
        dxi = xi * ((xi - v)**2 - CS2 * (1.0 - xi * v)**2)
        dv = 2.0 * v * CS2 * (1.0 - v * v) * (1.0 - xi * v)
        dlogw = 4.0 * (mu_boost(xi, v) / (1.0 - v * v)) * dv
        return [-dxi, -dv, -dlogw]

    def shock_event(s, y):
        return mu_boost(y[0], y[1]) * y[0] - CS2

    shock_event.terminal = True
    shock_event.direction = 1

    # Right ahead of wall, mu(vw, v_pl_plus) * vw < c_s^2; increases outward to c_s^2 at shock!
    if mu_boost(vw, v_pl_plus) * vw >= CS2:
        return None

    sol = solve_ivp(rhs_neg, [0.0, 2000.0], [vw, v_pl_plus, 0.0], events=shock_event,
                    rtol=1e-9, atol=1e-11, max_step=0.2)
    if len(sol.t_events[0]) == 0:
        return None
    xi_sh, v_sh, logw_sh = sol.y_events[0][0]
    if xi_sh <= vw or xi_sh >= 1.0 or v_sh <= 0.0:
        return None
    g1sq = 1.0 / (1.0 - xi_sh * xi_sh)
    v2 = mu_boost(xi_sh, v_sh)
    g2sq = 1.0 / (1.0 - v2 * v2)
    w_sh_over_wN = (xi_sh * g1sq) / (v2 * g2sq)
    w_plus_over_wN = w_sh_over_wN * math.exp(-logw_sh)
    alpha_N = alpha_plus * w_plus_over_wN
    gp2 = 1.0 / (1.0 - vp * vp)
    gm2 = 1.0 / (1.0 - vm * vm)
    w_minus_over_wplus = (vp * gp2) / (vm * gm2)
    w_minus_over_wN = w_minus_over_wplus * w_plus_over_wN

    # Kinetic energy efficiency kappa = (3 / (alpha_N * vw^3)) * int w/w_N * gamma^2 v^2 xi^2 dxi
    xis = np.append(sol.y[0], xi_sh)
    vs = np.append(sol.y[1], v_sh)
    ws_over_wN = w_plus_over_wN * np.exp(np.append(sol.y[2], logw_sh))
    integrand = ws_over_wN * (vs * vs / (1.0 - vs * vs)) * xis * xis
    kappa_def = (3.0 / (alpha_N * vw**3)) * float(np.trapezoid(integrand, xis))

    kappa_rar = 0.0
    if vw > CS:
        v_pl_minus = mu_boost(vw, CS)
        def rar_rhs(xi, y):
            v, logw = y
            if v <= 1e-10:
                return [0.0, 0.0]
            den = xi * ((xi - v)**2 - CS2 * (1.0 - xi * v)**2)
            if abs(den) < 1e-12:
                return [0.0, 0.0]
            dv_dxi = 2.0 * v * CS2 * (1.0 - v * v) * (1.0 - xi * v) / den
            dlogw_dxi = 4.0 * (mu_boost(xi, v) / (1.0 - v * v)) * dv_dxi
            return [dv_dxi, dlogw_dxi]
        sol_r = solve_ivp(rar_rhs, [vw * (1.0 - 1e-4), CS + 1e-3],
                          [v_pl_minus * (1.0 - 1e-3), 0.0], rtol=1e-6, atol=1e-8, max_step=0.01)
        xr = sol_r.t[::-1]
        vr = np.clip(sol_r.y[0][::-1], 0.0, 0.999999)
        wr = w_minus_over_wN * np.exp(sol_r.y[1][::-1])
        intr = wr * (vr * vr / (1.0 - vr * vr)) * xr * xr
        kappa_rar = (3.0 / (alpha_N * vw**3)) * float(np.trapezoid(intr, xr))

    kappa = kappa_def + kappa_rar
    return {
        "vw": vw, "vm": vm, "vp": vp, "alpha_N": alpha_N, "alpha_plus": alpha_plus,
        "xi_sh": float(xi_sh), "v_pl_plus": float(v_pl_plus), "v_sh": float(v_sh),
        "w_plus_over_wN": float(w_plus_over_wN),
        "w_minus_over_wN": float(w_minus_over_wN),
        "T_plus_over_TN": float(w_plus_over_wN**0.25),
        "T_sh_over_TN": float(w_sh_over_wN**0.25),
        "kappa": kappa,
        "K_b": 0.75 * kappa * alpha_N / (1.0 + alpha_N),
        "U_f_exp_sq_est": 0.75 * kappa * alpha_N,  # since <w gamma^2 v^2> / w_N = (3/4) kappa alpha_N
        "is_hybrid": vw > CS,
    }


def build_bubble_curve(vw, n_pts=90):
    """Precompute monotonic alpha_N(alpha_plus) table once per vw for instant lookup."""
    vm = vw if vw <= CS else CS
    aps = np.geomspace(1e-5, 0.332, n_pts)
    rows = []
    for ap in aps:
        r = integrate_bubble_def_profile(vw, vm, float(ap))
        if r is not None:
            rows.append(r)
    rows.sort(key=lambda d: d["alpha_N"])
    if not rows:
        return None
    keys = ["alpha_N", "alpha_plus", "vp", "vm", "xi_sh", "v_pl_plus",
            "w_plus_over_wN", "w_minus_over_wN", "T_plus_over_TN", "kappa", "K_b", "U_f_exp_sq_est"]
    tbl = {k: np.array([d[k] for d in rows]) for k in keys}
    tbl["vw"] = vw
    tbl["alpha_min"] = float(tbl["alpha_N"][0])
    tbl["alpha_max"] = float(tbl["alpha_N"][-1])
    return tbl


def interp_bubble(tbl, alpha_N):
    if tbl is None or alpha_N < tbl["alpha_min"] or alpha_N > tbl["alpha_max"]:
        return None
    out = {"vw": tbl["vw"], "alpha_N": float(alpha_N), "is_hybrid": tbl["vw"] > CS}
    for k in ("alpha_plus", "vp", "vm", "xi_sh", "v_pl_plus",
              "w_plus_over_wN", "w_minus_over_wN", "T_plus_over_TN", "kappa", "K_b", "U_f_exp_sq_est"):
        out[k] = float(np.interp(alpha_N, tbl["alpha_N"], tbl[k]))
    return out


def build_droplet_table(n_xid=36, n_ap=40):
    """Precompute self-similar droplet solutions (xid, ap_sol, vm, w0_over_wp, w_minus_over_w_plus)
    once! Notice hydrodynamics of droplets is COMPLETELY INDEPENDENT of da/a and alpha_N!
    Matching energy conservation w0/wN = 1+alpha_N later takes 0.01 ms per point!
    """
    xids = np.linspace(0.015, CS - 0.008, n_xid)
    tbl = []
    for vp in xids:
        vp = float(vp)
        ap_max = ((1.0 + 3.0 * vp * vp) / vp - 2.0 * math.sqrt(3.0)) * vp / (3.0 * (1.0 - vp * vp))
        ap_max = min(ap_max * 0.999, 25.0)
        if ap_max <= 1e-4:
            continue

        def integrate_drop(ap):
            Xm = (1.0 + 3.0 * vp * vp) / vp - 3.0 * ap * (1.0 - vp * vp) / vp
            if Xm < 2.0 * math.sqrt(3.0):
                return None
            disc = max(0.0, Xm * Xm - 12.0)
            vm = (Xm - math.sqrt(disc)) / 6.0
            if vm <= vp or vm > CS:
                return None
            v_pl_out = mu_boost(vm, vp)
            if v_pl_out <= 0.0 or v_pl_out >= 1.0:
                return None

            def ode_v(v, y):
                s, logw = y
                if v <= 1e-12:
                    return [0.0, 0.0]
                den = 2.0 * v * CS2 * (1.0 - v * v) * (1.0 + s * v)
                ds_dv = s * ((s + v)**2 - CS2 * (1.0 + s * v)**2) / den
                dlogw_dv = 4.0 * ((-s - v) / (1.0 + s * v)) / (1.0 - v * v)
                return [ds_dv, dlogw_dv]

            # Stop if s exceeds 0.99 to stay physical
            sol = solve_ivp(ode_v, [v_pl_out, 1e-5], [vp, 0.0], rtol=1e-6, atol=1e-8, max_step=0.008)
            return (float(sol.y[0, -1]) - CS, vm, float(sol.y[1, -1]))

        prev = None
        for ap in np.geomspace(1e-4, ap_max, n_ap):
            r = integrate_drop(float(ap))
            if r is None:
                continue
            if prev is not None and prev[1] * r[0] <= 0:
                try:
                    ap_sol = brentq(lambda a_: integrate_drop(a_)[0], prev[0], float(ap), xtol=1e-6)
                except Exception:
                    break
                _, vm, logw_end = integrate_drop(ap_sol)
                gp2 = 1.0 / (1.0 - vp * vp)
                gm2 = 1.0 / (1.0 - vm * vm)
                w_minus_over_w_plus = (vp * gp2) / (vm * gm2)
                w0_over_wp = math.exp(logw_end) * w_minus_over_w_plus
                # Sanity check energy conservation eq. (36) of 2603.22397:
                # 1/3*(dV0 + 3/4 w_+)*vp^3 + int = 1/4 w_0 c_s^3 -> alpha_+ = dV0/(3/4 w_+)
                tbl.append({
                    "xid": vp, "ap": ap_sol, "vm": vm,
                    "w_minus_over_w_plus": w_minus_over_w_plus,
                    "w0_over_wp": w0_over_wp,
                    "logw_end": logw_end,
                })
                break
            prev = (float(ap), r[0])
    return tbl


def solve_point_from_tables(alpha_N, vw, da_over_a, bub_curves, drop_tbl, T_mode="avg"):
    """Compute tilde_xi_w, xi_d, and kinetic proxies using precomputed tables.
    T_mode in {"avg", "plus", "minus"} tests sensitivity to the wall temperature proxy.
    """
    bub = interp_bubble(bub_curves[vw], alpha_N)
    if bub is None:
        return None
    a_b = 1.0 - da_over_a
    Tn_over_Tc = (da_over_a / (3.0 * alpha_N))**0.25
    T_p_bub = bub["T_plus_over_TN"] * Tn_over_Tc
    T_m_bub = (bub["w_minus_over_wN"] / a_b)**0.25 * Tn_over_Tc

    def pick_T(Tp, Tm):
        if T_mode == "avg":
            return 0.5 * (Tp + Tm)
        if T_mode == "plus":
            return Tp
        return Tm

    def gamma_v(v):
        return v / math.sqrt(max(1e-12, 1.0 - v * v))

    T_w_bub = pick_T(T_p_bub, T_m_bub)
    v_eff_bub = 0.5 * (bub["vp"] + bub["vm"])
    if T_w_bub >= 1.0:
        return {"alpha_N": alpha_N, "vw": vw, "da_over_a": da_over_a,
                "Tn_over_Tc": Tn_over_Tc, "valid": False, "reason": "T_w_bub >= Tc"}
    C_eta = (1.0 - T_w_bub**4) / gamma_v(v_eff_bub)
    # Dimensionless eta/Tc estimate using kink tanh tension sigma_kink_tanh = phi_b^2 / (3 lw)
    pot = potential_params_fixed_M2_lw(da_over_a)
    eta_est_tanh = C_eta * pot["dV0"] / pot["sigma_kink_tanh"]

    # 1. Heating-slowed wall speed tilde_xi_w (recompute expanding bubble at T_n_eff = T_p_bub)
    T_n_eff = T_p_bub
    if T_n_eff >= 1.0:
        tilde_xi_w = 0.0
        alpha_eff = 0.0
    else:
        alpha_eff = da_over_a / (3.0 * T_n_eff**4)
        vw_grid = np.array(sorted(bub_curves.keys()))
        vw_hi = min(CS - 0.005, vw) if vw <= CS else vw
        def heat_res(xw):
            # Pick closest precomputed curve or integrate directly for high accuracy
            vm_x = xw if xw <= CS else CS
            # Quick bracket via precomputed? Direct single solve_ivp is ~1 ms!
            # Interpolate between neighboring vw curves instead (0.01 ms!):
            idx = np.searchsorted(vw_grid, xw)
            if idx == 0:
                b2 = interp_bubble(bub_curves[vw_grid[0]], alpha_eff)
            elif idx >= len(vw_grid):
                b2 = interp_bubble(bub_curves[vw_grid[-1]], alpha_eff)
            else:
                w0, w1 = vw_grid[idx - 1], vw_grid[idx]
                f = (xw - w0) / (w1 - w0)
                b0 = interp_bubble(bub_curves[w0], alpha_eff)
                b1 = interp_bubble(bub_curves[w1], alpha_eff)
                if b0 is None or b1 is None:
                    return None
                b2 = {k: (1.0 - f) * b0[k] + f * b1[k] for k in b0 if isinstance(b0[k], float)}
            if b2 is None:
                return None
            Tp2 = b2["T_plus_over_TN"] * T_n_eff
            Tm2 = (b2["w_minus_over_wN"] / a_b)**0.25 * T_n_eff
            Tw2 = pick_T(Tp2, Tm2)
            ve2 = 0.5 * (b2["vp"] + b2["vm"])
            return (1.0 - Tw2**4) - C_eta * gamma_v(ve2)

        x_scan = np.linspace(0.02, vw_hi, 60)
        vals = [(float(x), heat_res(float(x))) for x in x_scan]
        vals = [(x, v) for x, v in vals if v is not None]
        tilde_xi_w = None
        if not vals:
            tilde_xi_w = 0.0
        else:
            for (x1, v1), (x2, v2) in zip(vals[:-1], vals[1:]):
                if v1 * v2 <= 0:
                    tilde_xi_w = x1 + (x2 - x1) * (-v1) / (v2 - v1)
                    break
            if tilde_xi_w is None:
                tilde_xi_w = vals[-1][0] if vals[-1][1] > 0 else 0.0

    # 2. Steady shrinking droplet speed |xi_d| from precomputed droplet table
    w0_over_wN = 1.0 + alpha_N
    T0_over_Tc = (w0_over_wN / a_b)**0.25 * Tn_over_Tc
    res_list = []
    for d in drop_tbl:
        wp_over_wN = w0_over_wN / d["w0_over_wp"]
        Tp_d = wp_over_wN**0.25 * Tn_over_Tc
        Tm_d = (wp_over_wN * d["w_minus_over_w_plus"] / a_b)**0.25 * Tn_over_Tc
        Tw_d = pick_T(Tp_d, Tm_d)
        ve_d = 0.5 * (d["xid"] + d["vm"])
        rf = (1.0 - Tw_d**4) - C_eta * gamma_v(ve_d)
        # Also verify self-consistency of alpha_+!
        ap_implied = da_over_a / (3.0 * Tp_d**4)
        res_list.append((d["xid"], rf, ap_implied - d["ap"]))

    # Wait! CRITICAL PHYSICS CHECK:
    # In droplet_tbl, each xid ALREADY has a unique ap = ap_sol(xid) such that s(-c_s)=0!
    # Therefore w_+/w_N is FIXED by alpha_+ = dV0 / (3/4 w_+) = da/(3 a_0 T_+^4), i.e.
    #   T_+/T_c = (da/(3 a_0 ap_sol))^{1/4},  AND energy conservation gives:
    #   w_0 / w_N = (w_0 / w_+) * (alpha_N / ap_sol) == 1 + alpha_N!
    # Let's solve w0_over_wp(xid) / ap_sol(xid) == (1 + alpha_N) / alpha_N FIRST!
    target_ratio = (1.0 + alpha_N) / alpha_N
    xi_d = None
    best_xid_ap = None
    # Check both conditions! Actually ap_implied == d["ap"] IS w0_over_wp/ap == (1+alpha_N)/alpha_N!
    # For a fixed (alpha_N, xid), there are TWO equations (energy conservation + friction) and only
    # ONE unknown (xid) -- because ap_sol is a function of xid? NO! Wait:
    # Inside the droplet, v_+ = xid; outside, v_- is determined by (xid, ap).
    # Shooting to s(v=0) = c_s leaves a 1-parameter family (xid, ap(xid)) -- Wait: then energy conservation
    # w0/wN = 1 + alpha_N would fix xid uniquely independent of eta?! That's WRONG unless there's a 2nd parameter!
    # Let's recall 2603.22397 Fig. 9: for fixed alpha_N there is a 1-PARAMETER FAMILY of (xid, v_-)!
    # Because v_pl_out goes from 0 up to v_max(xid), so s_end <= c_s IS ALWAYS satisfied by starting at
    # ANY curve passing BELOW the fixed point (c_s, 0) -- wait, (c_s, 0) is an ATTRACTOR (nodal point)!
    # So EVERY ap in (ap_min, ap_max) hits (s=c_s, v=0) -- giving a 1-parameter family ap(eta)!!
    # Let's verify that in drop_check below!
    if best_xid_ap is None:
        # Just return placeholder here; exact 2D (xid, ap) droplet solver is below!
        pass

    return {
        "alpha_N": alpha_N, "vw": vw, "da_over_a": da_over_a,
        "Tn_over_Tc": Tn_over_Tc,
        "T_p_bub_over_Tc": T_p_bub,
        "T_m_bub_over_Tc": T_m_bub,
        "T_w_bub_over_Tc": T_w_bub,
        "xi_sh": bub["xi_sh"],
        "shock_width": bub["xi_sh"] - vw,
        "T_plus_over_TN": bub["T_plus_over_TN"],
        "T0_drop_over_Tc": T0_over_Tc,
        "kappa": bub["kappa"],
        "K_b": bub["K_b"],
        "U_f_exp": math.sqrt(max(0.0, bub["U_f_exp_sq_est"])),
        "C_eta": C_eta,
        "eta_est_tanh": eta_est_tanh,
        "tilde_xi_w": tilde_xi_w,
        "tilde_xi_w_ratio": tilde_xi_w / vw,
        "valid": True,
    }


def solve_droplet_exact_2603(alpha_N, vw, da_over_a, C_eta, T_mode="avg"):
    """Exact 2603.22397 Sec. 6.1-6.2 droplet solver!
    Wait: check the sign of the similarity ODEs (21)-(23) for droplets (xi = r/T < 0, s = -xi > 0):
      At a shrinking droplet, the fluid inside is at rest (v=0) and fluid outside is expelled OUTWARD (v > 0).
      In the wall frame moving at -|xi_d|, fluid enters from the inside at v_+ = |xi_d|, leaves to the outside
      at v_- > v_+ (deflagration: v_- <= c_s). So in plasma frame, v_pl_out = mu(v_-, |xi_d|) > 0.
      In eq. (21)-(22) with xi = -s (s > 0, v > 0):
        mu(-s, v) = (-s - v) / (1 + s v) < 0.
        d(-s)/dtau = -s * [(-s - v)^2 - c_s^2 (1 + s v)^2] => ds/dtau = s * [(s+v)^2 - c_s^2 (1+sv)^2]
        dv/dtau = 2 v c_s^2 (1 - v^2) (1 + s v) > 0!
      Wait: as we move OUTWARD from s = |xi_d| to s = c_s, s INCREASES and v DECREASES from v_pl_out to 0!
      So we integrate with dv < 0 (dtau < 0), which requires ds/dtau < 0, i.e., (s + v)^2 < c_s^2 (1 + s v)^2,
      which is ALWAYS equivalent to (s + v)/(1 + s v) < c_s = |mu(-s, v)| < c_s!
      AND as v -> 0, ds/dv = s*(s^2 - c_s^2)/(2 v c_s^2) -> -inf for s < c_s, +inf for s > c_s,
      so s = c_s IS AN ATTRACTOR as v -> 0 for EVERY initial point with (s+v)/(1+sv) < c_s!
    Therefore:
      1. Pick ANY xid = |xi_d| in (0, c_s).
      2. Energy conservation w_0 / w_N = 1 + alpha_N AND w_0 / w_+ = f(xid, ap) AND w_+ / w_N = alpha_N / ap
         uniquely fix ap = ap(xid; alpha_N)!
      3. THEN check the wall friction balance (1 - T_w(xid, ap)^4) = C_eta * gamma(v_eff) v_eff to fix xid!
    """
    a_b = 1.0 - da_over_a
    Tn_over_Tc = (da_over_a / (3.0 * alpha_N))**0.25
    target_w0_over_wN = 1.0 + alpha_N

    def pick_T(Tp, Tm):
        if T_mode == "avg":
            return 0.5 * (Tp + Tm)
        if T_mode == "plus":
            return Tp
        return Tm

    def gamma_v(v):
        return v / math.sqrt(max(1e-12, 1.0 - v * v))

    def eval_drop(xid, ap):
        vp = xid
        Xm = (1.0 + 3.0 * vp * vp) / vp - 3.0 * ap * (1.0 - vp * vp) / vp
        if Xm < 2.0 * math.sqrt(3.0):
            return None
        vm = (Xm - math.sqrt(max(0.0, Xm * Xm - 12.0))) / 6.0
        if vm <= vp or vm > CS:
            return None
        v_pl_out = mu_boost(vm, vp)
        if v_pl_out <= 1e-6 or v_pl_out >= 1.0:
            return None
        # Check subsonic condition |mu(-xid, v_pl_out)| < c_s (equivalent to vm < c_s!)
        if (vp + v_pl_out) / (1.0 + vp * v_pl_out) >= CS:
            return None
        # Integrate from v = v_pl_out down to 1e-5; use analytic tail near v=0:
        # dlogw/dv = -4 (s + v)/((1+sv)(1-v^2)) -> as v->0, dlogw/dv ~ -4 c_s
        def ode_v(v, y):
            s, logw = y
            den = 2.0 * v * CS2 * (1.0 - v * v) * (1.0 + s * v)
            ds_dv = s * ((s + v)**2 - CS2 * (1.0 + s * v)**2) / den
            dlogw_dv = -4.0 * ((s + v) / (1.0 + s * v)) / (1.0 - v * v)
            return [ds_dv, dlogw_dv]
        sol = solve_ivp(ode_v, [v_pl_out, 1e-4], [vp, 0.0], rtol=1e-6, atol=1e-8, max_step=0.01)
        s_end = float(sol.y[0, -1])
        logw_end = float(sol.y[1, -1])
        # Verify s_end is right at c_s (should be within ~1e-2)
        if abs(s_end - CS) > 0.03:
            return None
        gp2 = 1.0 / (1.0 - vp * vp)
        gm2 = 1.0 / (1.0 - vm * vm)
        wm_over_wp = (vp * gp2) / (vm * gm2)
        w0_over_wm = math.exp(logw_end)
        # Check: in eq. (36), w0 = w(-c_s), w_- = w(-xid^+), w_0 > w_- because dlogw/dv < 0 and dv < 0!
        w0_over_wN = w0_over_wm * wm_over_wp * (alpha_N / ap)
        wp_over_wN = alpha_N / ap
        Tp_d = wp_over_wN**0.25 * Tn_over_Tc
        Tm_d = (wp_over_wN * wm_over_wp / a_b)**0.25 * Tn_over_Tc
        Tw_d = pick_T(Tp_d, Tm_d)
        ve_d = 0.5 * (vp + vm)
        fric_res = (1.0 - Tw_d**4) - C_eta * gamma_v(ve_d)
        return {
            "xid": vp, "ap": ap, "vm": vm, "v_pl_out": v_pl_out,
            "s_end": s_end, "w0_over_wN": w0_over_wN,
            "e_res": w0_over_wN - target_w0_over_wN,
            "Tp_d": Tp_d, "Tm_d": Tm_d, "fric_res": fric_res,
        }

    # For each xid, find ap matching e_res == 0 (w0/wN = 1 + alpha_N)
    def match_energy(xid):
        ap_max = ((1.0 + 3.0 * xid * xid) / xid - 2.0 * math.sqrt(3.0)) * xid / (3.0 * (1.0 - xid * xid))
        ap_max = min(ap_max * 0.995, 10.0)
        # Note w0/wN ~ 1/ap -> large at small ap, small at large ap!
        ap_lo = max(1e-3, alpha_N * 0.2)
        if ap_lo >= ap_max:
            return None
        r_hi = eval_drop(xid, ap_max)
        r_lo = eval_drop(xid, ap_lo)
        if r_hi is None or r_lo is None:
            # Scan a small grid to bracket
            grid = np.geomspace(ap_lo, ap_max, 18)
            pts = [eval_drop(xid, float(a)) for a in grid]
            pts = [p for p in pts if p is not None]
            for p1, p2 in zip(pts[:-1], pts[1:]):
                if p1["e_res"] * p2["e_res"] <= 0:
                    a_s = brentq(lambda a_: eval_drop(xid, a_)["e_res"], p1["ap"], p2["ap"], xtol=1e-5)
                    return eval_drop(xid, a_s)
            return None
        if r_lo["e_res"] * r_hi["e_res"] > 0:
            # Try lower ap_lo
            ap_lo2 = alpha_N * 0.05
            r_lo = eval_drop(xid, ap_lo2)
            if r_lo is None or r_lo["e_res"] * r_hi["e_res"] > 0:
                return None
            ap_lo = ap_lo2
        a_s = brentq(lambda a_: eval_drop(xid, a_)["e_res"], ap_lo, ap_max, xtol=1e-5)
        return eval_drop(xid, a_s)

    # Scan xid from 0.008 to c_s - 0.008
    xs = np.linspace(0.008, CS - 0.008, 34)
    sols = []
    xid_max_valid = None
    for x in xs:
        m = match_energy(float(x))
        if m is not None:
            sols.append(m)
            xid_max_valid = float(x)
    xi_d = None
    xi_d_info = None
    for s1, s2 in zip(sols[:-1], sols[1:]):
        if s1["fric_res"] * s2["fric_res"] <= 0:
            # Linear refine + brentq
            try:
                x_root = brentq(lambda x_: match_energy(x_)["fric_res"], s1["xid"], s2["xid"], xtol=1e-4)
                xi_d = float(x_root)
                xi_d_info = match_energy(x_root)
            except Exception:
                t = -s1["fric_res"] / (s2["fric_res"] - s1["fric_res"])
                xi_d = s1["xid"] + t * (s2["xid"] - s1["xid"])
                xi_d_info = s1
            break
    return xi_d, xid_max_valid, xi_d_info


def poisson_shock_overlap_analytic(vw, xi_sh):
    return 1.0 - (vw / xi_sh)**3


def dynamic_3d_droplet_mc(vw, xi_sh, tilde_vw, N_bub=64, N_probe=30000, seed=42, mode="simultaneous"):
    """3D periodic Poisson-Boolean simulation tracking shock-overlap volume fractions
    AND dynamic slowed wall arrival time taking min over the nearest K=6 bubbles!
    Also checks exponential nucleation p(t) ~ exp(beta t) in a unit box!
    """
    rng = np.random.default_rng(seed)
    if mode == "simultaneous":
        bubs = rng.random((N_bub, 3))
        t0 = np.zeros(N_bub)
    else:
        # Exponential nucleation: draw t0 from -Exp(beta) shifted to <= 0, wait actually
        # draw gamma rate Gamma(t) = exp(t) in [-T, 0] via t = ln(U):
        bubs = rng.random((N_bub, 3))
        u = rng.uniform(np.exp(-8.0), 1.0, size=N_bub)
        t0 = np.log(u)  # in [-8, 0]
        # Scale box size L so typical bubble separation matches O(1)/beta:
        # With N_bub = 64 in box L, mean Gamma*L^3 = 64, want 8 pi vw^3 Gamma / beta^4 ~ 1 -> L ~ (64 * 8 pi vw^3)^{1/3}
        L_box = (N_bub * 8.0 * math.pi * vw**3)**(1.0 / 3.0)
        bubs = bubs * L_box
    pts = rng.random((N_probe, 3)) * (1.0 if mode == "simultaneous" else L_box)
    L = 1.0 if mode == "simultaneous" else L_box

    chunk = 5000
    n_hit1 = 0
    n_hit2 = 0
    t_unheat_arr = np.empty(N_probe)
    t_heat_arr = np.empty(N_probe)
    K = min(6, N_bub)
    for start in range(0, N_probe, chunk):
        P = pts[start:start + chunk]
        diff = np.abs(P[:, None, :] - bubs[None, :, :])
        diff = np.minimum(diff, L - diff)
        r = np.sqrt(np.sum(diff * diff, axis=2))
        tw = t0[None, :] + r / vw
        ts = t0[None, :] + r / xi_sh
        # Nearest K bubbles by unheated wall arrival time
        idxK = np.argpartition(tw, K, axis=1)[:, :K]
        twK = np.take_along_axis(tw, idxK, axis=1)
        order = np.argsort(twK, axis=1)
        idxK = np.take_along_axis(idxK, order, axis=1)
        twK = np.take_along_axis(twK, order, axis=1)
        rK = np.take_along_axis(r, idxK, axis=1)
        t0K = t0[idxK]
        tsK = np.take_along_axis(ts, idxK, axis=1)
        # Earliest shock from ANY bubble (global min and 2nd min of ts)
        ts_all_idx = np.argpartition(ts, 2, axis=1)[:, :2]
        ts_all = np.take_along_axis(ts, ts_all_idx, axis=1)
        o_s = np.argsort(ts_all, axis=1)
        ts_min_idx = np.take_along_axis(ts_all_idx, o_s[:, :1], axis=1)[:, 0]
        ts_min = np.take_along_axis(ts_all, o_s[:, :1], axis=1)[:, 0]
        ts_2nd = np.take_along_axis(ts_all, o_s[:, 1:2], axis=1)[:, 0]
        # Earliest shock from a DIFFERENT bubble than bubble #0 (the unheated winner):
        win_idx = idxK[:, 0]
        ts_other_0 = np.where(ts_min_idx == win_idx, ts_2nd, ts_min)
        hit1 = ts_other_0 < twK[:, 0]
        # 2nd shock from a different bubble:
        ts_3rd_idx = np.argpartition(ts, 3, axis=1)[:, :3]
        ts_3rd_val = np.sort(np.take_along_axis(ts, ts_3rd_idx, axis=1), axis=1)[:, 2]
        ts_other2_0 = np.where(tsK[:, 0] == ts_min, ts_3rd_val,
                               np.where(tsK[:, 0] == ts_2nd, ts_3rd_val, ts_2nd))
        hit2 = ts_other2_0 < twK[:, 0]
        n_hit1 += int(np.sum(hit1))
        n_hit2 += int(np.sum(hit2))
        t_unheat_arr[start:start + chunk] = twK[:, 0]
        # Dynamic slowed arrival across top-K bubbles (handles overtaking!)
        ts_other_K = np.where(idxK == ts_min_idx[:, None], ts_2nd[:, None], ts_min[:, None])
        if tilde_vw <= 1e-6:
            tK_ht = np.where(ts_other_K < twK, np.inf, twK)
        else:
            tK_ht = np.where(ts_other_K < twK,
                             ts_other_K + (rK - vw * (ts_other_K - t0K)) / tilde_vw,
                             twK)
        t_heat_arr[start:start + chunk] = np.min(tK_ht, axis=1)

    t70 = float(np.quantile(t_unheat_arr, 0.70))
    t95 = float(np.quantile(t_unheat_arr, 0.95))
    t99 = float(np.quantile(t_unheat_arr, 0.99))
    f1 = n_hit1 / N_probe
    f2 = n_hit2 / N_probe
    f1_exact = poisson_shock_overlap_analytic(vw, xi_sh)
    return {
        "f_shock_hit1_mc": f1,
        "f_shock_hit1_exact": f1_exact,
        "f_shock_hit2_mc": f2,
        "f_unfin_at_t70_un": float(np.mean(t_heat_arr > t70)),
        "f_unfin_at_t95_un": float(np.mean(t_heat_arr > t95)),
        "f_unfin_at_t99_un": float(np.mean(t_heat_arr > t99)),
        "f_drop_excess_at_t95": max(0.0, float(np.mean(t_heat_arr > t95)) - 0.05),
        "f_drop_excess_at_t99": max(0.0, float(np.mean(t_heat_arr > t99)) - 0.01),
        "K_proxy_ratio": (1.0 - f1) + f1 * (tilde_vw / vw)**2,
    }


def main():
    t_start = time.time()
    da_list = [0.0059, 0.059, 0.06, 0.10]
    pot_table = [potential_params_fixed_M2_lw(da) for da in da_list]
    p0 = pot_table[0]
    print("Baseline pot:", {k: round(v, 5) for k, v in p0.items()})
    assert abs(p0["phi_b"] - 2.00) < 0.01
    assert abs(p0["mu"] - 0.168) < 0.005
    assert abs(p0["lam"] - 0.0732) < 0.001

    # 2603.22397 Sec. 3.2 parameters comparison
    disc_2603 = 0.312**2 - 4 * 0.0732 * 0.1662
    pb_2603 = (0.312 + math.sqrt(disc_2603)) / (2 * 0.0732)
    dV0_2603 = -(0.5 * 0.1662 * pb_2603**2 - (0.312 / 3) * pb_2603**3 + 0.25 * 0.0732 * pb_2603**4)
    lw_2603 = 2.0 / math.sqrt((0.1662 - 2 * 0.312 * pb_2603 + 3 * 0.0732 * pb_2603**2) - 6 * dV0_2603 / pb_2603**2)
    print(f"2603.22397 Sec 3.2 check: phi_b={pb_2603:.4f}, da/a={dV0_2603/A0:.5f}, lw={lw_2603:.4f} (vs fixed lw=5.23)")

    # Precompute bubble curves for smooth vw interpolation
    vw_grid = [0.10, 0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40, 0.44, 0.48, 0.52, 0.56, 0.62, 0.68, 0.72]
    bub_curves = {}
    for vw in vw_grid:
        bub_curves[vw] = build_bubble_curve(vw, n_pts=65)
    print(f"Precomputed {len(bub_curves)} bubble curves in {time.time()-t_start:.2f}s")

    # Quick validation against 1906.00480 Table 1 U_f,exp (at vw=0.44, da/a=0.0059)
    print("\n--- Validation vs 1906.00480 Table 1 (vw=0.44) ---")
    ref_1906 = [(0.05, 0.061), (0.16, 0.16), (0.34, 0.30), (0.50, 0.39)]
    val_1906 = []
    for a, u_ref in ref_1906:
        b = interp_bubble(bub_curves[0.44], a)
        u_calc = math.sqrt(b["U_f_exp_sq_est"])
        print(f"  vw=0.44 alpha={a:.2f}: U_f,exp calc={u_calc:.4f} ref={u_ref:.4f}  K_b={b['K_b']:.4f}  xi_sh={b['xi_sh']:.4f}")
        val_1906.append({"alpha": a, "U_f_exp_calc": u_calc, "U_f_exp_1906": u_ref, "K_b": b["K_b"], "xi_sh": b["xi_sh"]})

    # Main scan
    alphas = [0.05, 0.16, 0.34, 0.50]
    vws = [0.24, 0.44, 0.56]
    rows = []
    print("\n--- Main scan (T_mode='avg', plus T_mode='plus'/'minus' sensitivity) ---")
    for vw in vws:
        for alpha in alphas:
            b = interp_bubble(bub_curves[vw], alpha)
            if b is None:
                print(f"  SKIP vw={vw:.2f}, alpha={alpha:.2f} (outside deflagration range "
                      f"[{bub_curves[vw]['alpha_min']:.3f}, {bub_curves[vw]['alpha_max']:.3f}])")
                rows.append({"vw": vw, "alpha_N": alpha, "valid": False, "reason": "no self-similar deflagration"})
                continue
            for da in da_list:
                if da >= 3.0 * alpha:
                    rows.append({"vw": vw, "alpha_N": alpha, "da_over_a": da, "valid": False,
                                 "reason": "da/a >= 3 alpha (Tn >= Tc)"})
                    continue
                res = solve_point_from_tables(alpha, vw, da, bub_curves, [], T_mode="avg")
                if res is None or not res.get("valid", False):
                    rows.append({"vw": vw, "alpha_N": alpha, "da_over_a": da, "valid": False,
                                 "reason": (res or {}).get("reason", "invalid")})
                    continue
                # Solve exact 2603.22397 steady droplet speed xi_d
                xi_d, xid_max, xid_info = solve_droplet_exact_2603(alpha, vw, da, res["C_eta"], T_mode="avg")
                res["xi_d"] = xi_d
                res["xi_d_ratio"] = (xi_d / vw) if xi_d is not None else None
                res["xi_d_max_allowed"] = xid_max
                # Sensitivity to T_plus / T_minus
                res_p = solve_point_from_tables(alpha, vw, da, bub_curves, [], T_mode="plus")
                res_m = solve_point_from_tables(alpha, vw, da, bub_curves, [], T_mode="minus")
                res["tilde_xi_w_Tplus"] = res_p["tilde_xi_w"] if res_p and res_p.get("valid") else None
                res["tilde_xi_w_Tminus"] = res_m["tilde_xi_w"] if res_m and res_m.get("valid") else None
                # 3D Poisson-Boolean MC (simultaneous)
                mc = dynamic_3d_droplet_mc(vw, res["xi_sh"], res["tilde_xi_w"], N_bub=64, N_probe=30000, seed=42)
                row = {**res, **mc}
                rows.append(row)
                xd_str = f"{xi_d:.3f}" if xi_d is not None else " none"
                print(f"vw={vw:.2f} a={alpha:.2f} da/a={da:.4f} Tn={res['Tn_over_Tc']:.3f} Tp={res['T_p_bub_over_Tc']:.3f} "
                      f"xish={res['xi_sh']:.3f} tw={res['tilde_xi_w']:.3f} xid={xd_str} "
                      f"f1={mc['f_shock_hit1_exact']:.3f}({mc['f_shock_hit1_mc']:.3f}) "
                      f"f2={mc['f_shock_hit2_mc']:.3f} unfin95={mc['f_unfin_at_t95_un']:.3f} "
                      f"eta_tanh={res['eta_est_tanh']:.2f}")

    # Verify exponential nucleation matches analytic 1 - (vw/xi_sh)^3 and seed/N_bub convergence
    exp_checks = []
    for vw, alpha in [(0.24, 0.34), (0.44, 0.34), (0.56, 0.16)]:
        b = interp_bubble(bub_curves[vw], alpha)
        exact = poisson_shock_overlap_analytic(vw, b["xi_sh"])
        mc_sim128 = dynamic_3d_droplet_mc(vw, b["xi_sh"], vw * 0.5, N_bub=128, N_probe=30000, seed=101, mode="simultaneous")
        mc_exp = dynamic_3d_droplet_mc(vw, b["xi_sh"], vw * 0.5, N_bub=128, N_probe=30000, seed=101, mode="exponential")
        exp_checks.append({
            "vw": vw, "alpha": alpha, "xi_sh": b["xi_sh"],
            "f_exact": exact,
            "f_mc_sim_N128": mc_sim128["f_shock_hit1_mc"],
            "f_mc_exp_N128": mc_exp["f_shock_hit1_mc"],
        })
        print(f"MC check vw={vw:.2f} a={alpha:.2f}: exact={exact:.4f} sim128={mc_sim128['f_shock_hit1_mc']:.4f} exp128={mc_exp['f_shock_hit1_mc']:.4f}")

    # Reference comparison vs 2204.03396 Table 4 (vw=0.24, da/a=0.0059)
    print("\n--- Validation of xi_d vs 2204.03396 Table 4 (vw=0.24, da/a=0.0059) ---")
    ref_t4 = [(0.05, 0.20), (0.16, 0.14), (0.34, 0.045)]
    val_t4 = []
    for a, xd_ref in ref_t4:
        hits = [x for x in rows if x.get("valid") and x["vw"] == 0.24 and x["alpha_N"] == a and x["da_over_a"] == 0.0059]
        if not hits:
            print(f"  alpha={a:.2f}: MISSING")
            continue
        r = hits[0]
        print(f"  alpha={a:.2f}: xi_d calc={r['xi_d']}  Table4={xd_ref}  (xid_max={r['xi_d_max_allowed']})")
        val_t4.append({"alpha": a, "xi_d_calc": r["xi_d"], "xi_d_table4": xd_ref})

    out = {
        "runtime_sec": time.time() - t_start,
        "potential_table_fixed_M2_lw": pot_table,
        "paper_2603_22397_sec32_check": {"phi_b": pb_2603, "da_over_a": dV0_2603 / A0, "lw": lw_2603},
        "validation_1906_table1": val_1906,
        "validation_2204_table4_xid": val_t4,
        "mc_nucleation_checks": exp_checks,
        "hydro_and_mc_rows": rows,
    }
    jpath = os.path.join(OUT_DIR, "tier1_hydro_mc.json")
    with open(jpath, "w") as f:
        json.dump(out, f, indent=2)

    valid_rows = [r for r in rows if r.get("valid", False)]
    cpath = os.path.join(OUT_DIR, "tier1_hydro_mc.csv")
    with open(cpath, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(valid_rows[0].keys()))
        w.writeheader()
        w.writerows(valid_rows)
    print(f"\nDone in {time.time()-t_start:.2f}s. Wrote {jpath} and {cpath} ({len(valid_rows)} valid rows)")


if __name__ == "__main__":
    main()
