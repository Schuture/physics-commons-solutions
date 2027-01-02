#!/usr/bin/env python3
"""
PC-004848 Part 2: Momentum-Thermal-Energy Balance Identity, Conditional Anomalous-Drag
Estimates (with Eq. (14) Out-of-Plane Current-Sheet Drifts, Exact 1D & d-Dimensional
Kinetic Oblique-Cone Phase Speeds, and Sensitivity Envelopes), Threshold-Integrated
Saturation-Drift Scaling (Theorem 2.2), and Self-Consistent High-beta_e Windows (Theorem 2.3).

Computes exact dimensionless mappings and conditional regime estimates connecting macroscopic
reconnection parameters to kinetic Vlasov-Poisson IAI parameters:
  1. Dimensionless reconnection electric drive (all quantities at consistent density n_ref):
         E_tilde_rec = E_rec / sqrt(4*pi*n_ref*T_e0) = R * sqrt(2/beta_e) * (v_Ai / c)
                     = R * sqrt(2/beta_e) * (1/sqrt(mu)) * (Omega_ce / omega_pe)
  2. Effective layer replenishment rate (inverse transit time in omega_pi units):
         nu_repl / omega_pi = (v_tr / v_Ai) * (v_Ai / c) * (d_i / L_dr)
  3. Exact Vlasov-Poisson Momentum-Thermal-Energy Identity & Conditional Drag Estimate (Thm 2.1):
         E_anom_bar / E_rec = C_geom * [Delta T_i / (Z T_e0)] / [v_{ph,eff} / c_s0]
                              + Delta P_{w,x} / (e n_e tau_tr E_rec),
     where the exact geometry prefactor is
         C_geom = (d / (2*R)) * sqrt(beta_e / 2) * (v_tr / v_Ai) * (d_i / L_dr).
     For all out-of-plane current-sheet cases, the drift is set directly from Ampère's law
     Eq. (14):
         U_{d,z} / v_te = sqrt(2 / beta_e) * (d_e / delta) = sqrt(2 / beta_e) / (sqrt(mu) * delta / d_i).
     For in-plane outflow cases (where Eq. (14) does not apply), explicitly labeled reference
     drifts u_{d,ref} are used and their drift sensitivity is audited separately.
  4. Threshold-Integrated Saturation-Drift & Overshoot Scaling (Theorem 2.2):
         int_{u_{d,crit}/v_te}^{U_{d,sat}/v_te} [gamma_max(u) / omega_pi] du
             = N_0 * sqrt(mu) * E_tilde_rec = N_0 * R * sqrt(2 / beta_e) * (v_Ae / c),
     with subthermal linear-above-threshold closed form
         U_{d,sat} / v_te ~ u_{d,crit}/v_te + sqrt(2 * N_0 * sqrt(mu) * E_tilde_rec / alpha_gamma)
     restricted strictly to u_{d,crit}/v_te < U_{d,sat}/v_te <= 1 where gamma_max(u)/omega_pi
     ~ alpha_gamma * (u - u_{d,crit}/v_te) applies.
  5. Self-Consistent Conditional High-beta_e Window for Out-of-Plane Anomalous Drag (Theorem 2.3):
         beta_{e,min}^{anom} <= beta_e <= beta_{e,max}^{stab},
     solving beta_{e,min}^{anom} self-consistently with v_{ph,eff}(U_{d,z}(beta_e)) evaluated
     at the Eq. (14) current-sheet drift U_{d,z}(beta_e)/v_te = sqrt(2/beta_e) * (d_e / delta).
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize_scalar, root

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import part1_dispersion as p1


def solve_growth_rate_at_k_mb(e_dist, ion_chi_fn, mu, u_d, k_ld, z_guess=None, twopop=None):
    """
    Multi-branch exact Vlasov-Poisson dispersion solver:
        k_ld^2 + chi_e_unscaled(z - u_d) + ion_chi_unscaled(z) = 0.
    For single-species plasmas (unique unstable branch), short-circuits once a valid
    continuation root from z_guess converges to <1e-9. For two-component cold+hot ions,
    explicitly seeds both cold-ion and hot-ion branches and selects the fastest-growing root.
    """
    cs0 = 1.0 / math.sqrt(mu)
    chi_e = e_dist["chi_unscaled"]
    k2 = k_ld * k_ld

    def res(xy):
        xr, xi = xy
        if xi < 0.0:
            return np.array([1e6, 1e6])
        z = xr + 1j * xi
        val = k2 + chi_e(z - u_d) + ion_chi_fn(z)
        return np.array([val.real, val.imag])

    def try_guess(g0):
        sol = root(res, np.array(g0), method="hybr", tol=1e-11)
        if sol.success and sol.x[1] > 1e-11 * cs0:
            r = res(sol.x)
            if np.hypot(r[0], r[1]) < 1e-9:
                return sol.x[0] + 1j * sol.x[1]
        return None

    best_root = None
    if z_guess is not None:
        z_sol = try_guess((z_guess.real, max(z_guess.imag, 1e-6 * cs0)))
        if z_sol is not None:
            best_root = z_sol
            if twopop is None:
                om_wpi = k_ld * math.sqrt(mu) * best_root
                return om_wpi.real, om_wpi.imag, best_root

    v_ia = cs0 / math.sqrt(e_dist["debye_factor"] + k2)
    guesses = [
        (min(v_ia, 0.9 * u_d), 0.05 * v_ia),
        (0.5 * min(v_ia, u_d), 0.02 * v_ia),
        (0.5 * u_d, 0.1 * cs0),
    ]
    if u_d > 1.8:
        z_bun_r = (2.0 ** (-4.0 / 3.0)) * (mu ** (-1.0 / 3.0)) / max(k_ld, 1e-3)
        guesses.insert(0, (min(z_bun_r, 0.8 * u_d), min(1.7 * z_bun_r, 0.8 * u_d)))
    if twopop is not None:
        fc, tc, th = twopop
        v_cold = cs0 * math.sqrt(fc / (1.0 + (1.0 - fc) / th + k2))
        guesses.extend([
            (v_cold, 0.05 * v_cold),
            (1.3 * v_cold, 0.03 * v_cold),
            (1.2 * cs0, 0.05 * cs0),
        ])

    for g0 in guesses:
        z_sol = try_guess(g0)
        if z_sol is not None:
            if best_root is None or z_sol.imag > best_root.imag:
                best_root = z_sol
            if twopop is None:
                break

    if best_root is None:
        return np.nan, 0.0, np.nan
    om_wpi = k_ld * math.sqrt(mu) * best_root
    return om_wpi.real, om_wpi.imag, best_root


def find_max_growth_rate_mb(e_dist, ion_chi_fn, mu, u_d, twopop=None):
    """Multi-branch peak growth rate solver extending cleanly into both cold-ion and Buneman regimes."""
    if u_d <= 1.8:
        k_grid = np.concatenate([
            np.geomspace(0.02, 0.2, 10),
            np.linspace(0.24, 1.5, 22),
            np.geomspace(1.65, 5.0, 8),
        ])
    else:
        k_lo = max(1e-3, 0.15 / u_d)
        k_hi = min(4.0, 2.5 / u_d)
        k_grid = np.unique(np.concatenate([
            np.geomspace(k_lo, max(k_hi, 0.25), 22),
            np.linspace(0.28, 1.4, 12),
        ]))
    best_g, best_k, best_wr, z_best = 0.0, np.nan, np.nan, None
    z_prev = None
    for k in k_grid:
        wr, g, z = solve_growth_rate_at_k_mb(e_dist, ion_chi_fn, mu, u_d, float(k), z_guess=z_prev, twopop=twopop)
        if g > 1e-9:
            z_prev = z
            if g > best_g:
                best_g, best_k, best_wr, z_best = g, float(k), wr, z
    if best_g == 0.0:
        return 0.0, np.nan, np.nan, np.nan

    k_a = max(1e-4, best_k * 0.75)
    k_b = best_k * 1.33
    z_ref = [z_best]

    def neg_gamma(k):
        wr, g, z = solve_growth_rate_at_k_mb(e_dist, ion_chi_fn, mu, u_d, float(k), z_guess=z_ref[0], twopop=twopop)
        if g > 0:
            z_ref[0] = z
        return -g

    opt = minimize_scalar(neg_gamma, bounds=(k_a, k_b), method="bounded", options={"xatol": 2e-4})
    wr_opt, g_opt, z_opt = solve_growth_rate_at_k_mb(e_dist, ion_chi_fn, mu, u_d, float(opt.x), z_guess=z_ref[0], twopop=twopop)
    if g_opt > best_g:
        best_g, best_k, best_wr, z_best = g_opt, float(opt.x), wr_opt, z_opt
    return best_g, best_k, best_wr, z_best


def build_dispersion_curve(e_dist, mu, theta=None, twopop=None, umax=16.0):
    """
    Precomputes exact (u/v_te, gamma_max/omega_pi, k_max*lambda_De, vph_1d/c_s0, vph_grow_1d/c_s0)
    from marginal drift u_{d,crit}/v_te up to umax, plus cumulative growth integral
    I(u) = int_{u_{d,crit}/v_te}^u [gamma_max(u')/omega_pi] du' for Theorem 2.2.
    """
    cs0 = 1.0 / math.sqrt(mu)
    if twopop is None:
        fp = lambda v: p1.ion_Fprime_single(v, mu, theta)
        ch = lambda v: p1.ion_chi_unscaled_single(v, mu, theta)
    else:
        fc, tc, th = twopop
        fp = lambda v: p1.ion_Fprime_two_pop(v, mu, fc, tc, th)
        ch = lambda v: p1.ion_chi_unscaled_two_pop(v, mu, fc, tc, th)

    ud_c, vc, kc = p1.find_marginal_drift(e_dist, fp, ch, mu)
    pts = [
        np.array([ud_c]),
        ud_c * (1.0 + np.geomspace(1e-3, 0.5, 16)),
        np.geomspace(min(ud_c * 1.5, umax), min(1.8, umax), 38),
    ]
    if twopop is not None and umax > 1.2:
        # Resolve the hot-to-cold branch transition near u ~ 1.45-1.52 cleanly
        pts.append(np.linspace(1.30, min(1.62, umax), 24))
    if umax > 1.8:
        pts.append(np.geomspace(1.8, umax, 22))
    us = np.unique(np.concatenate(pts))
    us = us[(us >= ud_c) & (us <= umax + 1e-12)]

    def eval_pt(u_val):
        g, km, wr, z0 = find_max_growth_rate_mb(e_dist, ch, mu, float(u_val), twopop=twopop)
        if g > 1e-9 and not math.isnan(km):
            chi_i0 = ch(z0) / (km * km)
            vgr = float((z0 * chi_i0).imag / (chi_i0.imag * cs0))
            return float(g), float(km), float(wr / km), vgr
        return 0.0, float(kc), float(vc / cs0), float(vc / cs0)

    gs = np.zeros_like(us)
    kms = np.full_like(us, kc)
    vphs = np.full_like(us, vc / cs0)
    vph_grows = np.full_like(us, vc / cs0)

    for i, u in enumerate(us):
        if i == 0:
            continue
        gs[i], kms[i], vphs[i], vph_grows[i] = eval_pt(u)

    # For two-component cold+hot ions, bisect any cold-to-hot fastest-growing branch jump
    # so oblique-cone quadrature integrates piecewise-smoothly without smearing across u_jump.
    u_jump = None
    if twopop is not None:
        jump_idx = None
        for i in range(1, len(us) - 1):
            if vphs[i] < 0.70 and vphs[i + 1] > 0.90:
                jump_idx = i
                break
        if jump_idx is not None:
            ulo, uhi = float(us[jump_idx]), float(us[jump_idx + 1])
            for _ in range(22):
                umid = 0.5 * (ulo + uhi)
                _, _, vm, _ = eval_pt(umid)
                if vm > 0.80:
                    uhi = umid
                else:
                    ulo = umid
                if uhi - ulo < 2e-6:
                    break
            u_jump = 0.5 * (ulo + uhi)
            eps_j = 2e-5
            u_extra = np.array([u_jump - eps_j, u_jump + eps_j])
            us_new = np.sort(np.concatenate([us, u_extra]))
            # Remove any grid points sitting strictly inside (u_jump - eps_j, u_jump + eps_j)
            keep = (us_new <= u_jump - eps_j + 1e-12) | (us_new >= u_jump + eps_j - 1e-12)
            us_new = np.unique(us_new[keep])
            # Re-assemble arrays reusing already-computed points
            pt_map = {float(u): (float(gs[i]), float(kms[i]), float(vphs[i]), float(vph_grows[i]))
                      for i, u in enumerate(us)}
            for ue in u_extra:
                pt_map[float(ue)] = eval_pt(float(ue))
            us = us_new
            gs = np.array([pt_map[float(u)][0] for u in us])
            kms = np.array([pt_map[float(u)][1] for u in us])
            vphs = np.array([pt_map[float(u)][2] for u in us])
            vph_grows = np.array([pt_map[float(u)][3] for u in us])

    I_cum = np.zeros_like(us)
    I_cum[1:] = np.cumsum(0.5 * (gs[:-1] + gs[1:]) * np.diff(us))

    u_hi_sl = min(0.8, 0.5 * (ud_c + 1.0)) if ud_c < 0.8 else min(1.0, ud_c + 0.1)
    mask = (us > ud_c + 0.015) & (us <= u_hi_sl) & (gs > 1e-7)
    alpha_g = float(np.median(gs[mask] / (us[mask] - ud_c))) if np.any(mask) else float("nan")
    I_to_1 = float(np.interp(1.0, us, I_cum)) if ud_c < 1.0 else 0.0

    return {
        "mu": float(mu), "theta": theta, "twopop": twopop,
        "cs0": float(cs0),
        "ud_crit_vte": float(ud_c),
        "ud_crit_cs0": float(ud_c / cs0),
        "vph_crit_cs0": float(vc / cs0),
        "k_crit_lde": float(kc),
        "u_jump_vte": None if u_jump is None else float(u_jump),
        "us": us, "gs": gs, "kms": kms, "vphs": vphs, "vph_grows": vph_grows,
        "I_cum": I_cum,
        "alpha_gamma_subthermal": alpha_g,
        "I_subthermal_to_1": I_to_1,
        "ch": ch,
    }


def eval_oblique_from_curve(curve, ud_use, dim=3, Nth=128, e_dist=None, exact_1d=False):
    """
    Evaluates exact 1D parallel and d-dimensional oblique-cone kinetic phase speeds
    at drift ud_use (in v_te units) from a precomputed dispersion curve.
    If exact_1d=True, evaluates the parallel mode (theta=0) directly via find_max_growth_rate_mb.
    """
    ud_c = curve["ud_crit_vte"]
    vc_cs0 = curve["vph_crit_cs0"]
    u_jump = curve.get("u_jump_vte")
    if ud_use <= ud_c * 1.0002:
        return {
            "dim_oblique": dim, "unstable": False,
            "ud_crit_vte": float(ud_c), "ud_crit_cs0": float(curve["ud_crit_cs0"]),
            "vph_crit_cs0": float(vc_cs0), "k_crit_lde": float(curve["k_crit_lde"]),
            "ud_eval_vte": float(ud_use),
            "vph_1d_kmax_cs0": float(vc_cs0), "vph_obl_lin_cs0": float(vc_cs0),
            "vph_grow_1d_cs0": float(vc_cs0), "vph_grow_obl_cs0": float(vc_cs0),
            "gamma_max_wpi": 0.0, "k_max_lde": float(curve["k_crit_lde"]),
            "theta_cut_deg": 0.0, "theta_jump_deg": None, "cos_obl_lin": 1.0,
        }

    us, gs, vphs, kms, vgs = curve["us"], curve["gs"], curve["vphs"], curve["kms"], curve["vph_grows"]
    if exact_1d and e_dist is not None:
        g0, km0, wr0, z0 = find_max_growth_rate_mb(e_dist, curve["ch"], curve["mu"], ud_use, twopop=curve["twopop"])
        vph_1d = float(wr0 / km0)
        chi_i0 = curve["ch"](z0) / (km0 * km0)
        vgrow = float((z0 * chi_i0).imag / (chi_i0.imag * curve["cs0"]))
    else:
        vph_1d = float(np.interp(ud_use, us, vphs))
        g0 = float(np.interp(ud_use, us, gs))
        km0 = float(np.interp(ud_use, us, kms))
        vgrow = float(np.interp(ud_use, us, vgs))

    th_cut = math.acos(min(1.0, ud_c / ud_use))
    if th_cut < 1e-5:
        return {
            "dim_oblique": dim, "unstable": True,
            "ud_crit_vte": float(ud_c), "ud_crit_cs0": float(curve["ud_crit_cs0"]),
            "vph_crit_cs0": float(vc_cs0), "k_crit_lde": float(curve["k_crit_lde"]),
            "ud_eval_vte": float(ud_use),
            "vph_1d_kmax_cs0": vph_1d, "vph_obl_lin_cs0": vph_1d,
            "vph_grow_1d_cs0": vgrow, "vph_grow_obl_cs0": vgrow,
            "gamma_max_wpi": float(g0), "k_max_lde": float(km0),
            "theta_cut_deg": 0.0, "theta_jump_deg": None, "cos_obl_lin": 1.0,
        }

    def integrate_segment(th_a, th_b, n_pts, us_s, gs_s, vphs_s, vgs_s):
        ths = np.linspace(th_a, th_b, n_pts)
        dth = float(ths[1] - ths[0])
        cts = np.cos(ths)
        sts = np.sin(ths)
        ues = ud_use * cts
        g_arr = np.interp(ues, us_s, gs_s)
        v_arr = np.interp(ues, us_s, vphs_s)
        vg_arr = np.interp(ues, us_s, vgs_s)
        wt = np.ones(n_pts)
        wt[0] = 0.5
        wt[-1] = 0.5
        geom = (sts if dim == 3 else np.ones(n_pts)) * wt * dth
        w = g_arr * geom
        return (
            float(np.sum(w)),
            float(np.sum(w * (cts / v_arr))),
            float(np.sum(w * (cts / vg_arr))),
            float(np.sum(w * cts)),
        )

    th_jump_deg = None
    if u_jump is not None and ud_c < u_jump < ud_use:
        th_jump = math.acos(u_jump / ud_use)
        th_jump_deg = float(math.degrees(th_jump))
        m_hi = us >= u_jump
        m_lo = us <= u_jump
        n_hi = max(32, Nth // 2)
        n_lo = max(64, Nth)
        wq1, wv1, wg1, wc1 = integrate_segment(0.0, th_jump, n_hi, us[m_hi], gs[m_hi], vphs[m_hi], vgs[m_hi])
        wq2, wv2, wg2, wc2 = integrate_segment(th_jump, th_cut, n_lo, us[m_lo], gs[m_lo], vphs[m_lo], vgs[m_lo])
        wq, wv, wvg, wc = wq1 + wq2, wv1 + wv2, wg1 + wg2, wc1 + wc2
    else:
        wq, wv, wvg, wc = integrate_segment(0.0, th_cut, Nth, us, gs, vphs, vgs)

    if wq <= 1e-18:
        vph_obl, vph_grow_obl, cos_obl = vph_1d, vgrow, 1.0
    else:
        vph_obl = float(wq / wv)
        vph_grow_obl = float(wq / wvg)
        cos_obl = float(wc / wq)

    return {
        "dim_oblique": dim, "unstable": True,
        "ud_crit_vte": float(ud_c), "ud_crit_cs0": float(curve["ud_crit_cs0"]),
        "vph_crit_cs0": float(vc_cs0), "k_crit_lde": float(curve["k_crit_lde"]),
        "ud_eval_vte": float(ud_use),
        "vph_1d_kmax_cs0": vph_1d,
        "vph_obl_lin_cs0": vph_obl,
        "vph_grow_1d_cs0": vgrow,
        "vph_grow_obl_cs0": vph_grow_obl,
        "gamma_max_wpi": float(g0),
        "k_max_lde": float(km0),
        "theta_cut_deg": float(math.degrees(th_cut)),
        "theta_jump_deg": th_jump_deg,
        "cos_obl_lin": cos_obl,
    }


def solve_ud_sat_exact(curve, sqrt_mu_E_tilde, N0=10.0):
    """
    Solves exact Theorem 2.2 threshold-integrated growth equation:
        int_{u_{d,crit}/v_te}^{U_{d,sat}/v_te} [gamma_max(u) / omega_pi] du = N0 * sqrt(mu) * E_tilde_rec,
    and compares with the subthermal linear-above-threshold closed form (Eq. 13b) and the
    unshifted zero-threshold estimate.
    """
    rhs = N0 * sqrt_mu_E_tilde
    ud_c = curve["ud_crit_vte"]
    us, I_cum = curve["us"], curve["I_cum"]
    alpha_g = curve["alpha_gamma_subthermal"]
    I_to_1 = curve["I_subthermal_to_1"]

    if rhs <= I_cum[-1]:
        ud_exact = float(np.interp(rhs, I_cum, us))
    else:
        g_top = float(curve["gs"][-1])
        ud_exact = float(us[-1] + (rhs - I_cum[-1]) / max(g_top, 1e-6))

    ud_shifted_lin = float(ud_c + math.sqrt(2.0 * rhs / alpha_g)) if (not math.isnan(alpha_g) and alpha_g > 0) else None
    ud_unshifted_020 = float(math.sqrt(2.0 * rhs / 0.20))
    return {
        "N0": float(N0),
        "rhs_N0_sqrt_mu_E": float(rhs),
        "ud_crit_vte": float(ud_c),
        "alpha_gamma_subthermal": None if math.isnan(alpha_g) else float(alpha_g),
        "I_subthermal_to_1": float(I_to_1),
        "Ud_sat_vte_exact_int": ud_exact,
        "Ud_sat_vte_shifted_lin": ud_shifted_lin,
        "Ud_sat_vte_unshifted_020": ud_unshifted_020,
        "subthermal_iai_valid": bool(ud_c < ud_exact <= 1.0),
    }


def solve_beta_min_eq14(curve, delta_de, L_eff, alpha, mode="3d", f_app=0.2, d_ion=3.0):
    """
    Solves the self-consistent Theorem 2.3 lower boundary beta_{e,min}^{anom} using the
    exact Eq. (14) current-sheet drift U_{d,z}(beta_e)/v_te = sqrt(2/beta_e) / delta_de:
        (d_ion / 2) * (alpha / vph(U_{d,z}(beta_e))) * sqrt(beta_e / 2) / L_eff = f_app.
    Modes:
      - "3d": exact 3D oblique-cone linear integral vph_3d(U_{d,z}(beta_e))
      - "1d": exact 1D parallel fastest-growing vph_1d(U_{d,z}(beta_e))
      - "min_1d_crit": min(vph_crit, vph_1d(U_{d,z}(beta_e))) (lower-sensitivity phase speed)
    Returns (beta_min or None if window closed, beta_max_stab, diagnostics dict).
    """
    ud_c = curve["ud_crit_vte"]
    vc_cs0 = curve["vph_crit_cs0"]
    be_max = 2.0 / ((delta_de * ud_c) ** 2)
    u_max = float(curve["us"][-1])
    be_floor = max(1e-6, 2.0 / ((delta_de * u_max) ** 2))

    def eval_at(be):
        ud = math.sqrt(2.0 / be) / delta_de
        ev = eval_oblique_from_curve(curve, ud, dim=3, Nth=128)
        if mode == "3d":
            vph = ev["vph_obl_lin_cs0"]
        elif mode == "1d":
            vph = ev["vph_1d_kmax_cs0"]
        elif mode == "min_1d_crit":
            vph = min(vc_cs0, ev["vph_1d_kmax_cs0"])
        else:
            raise ValueError(mode)
        est = (d_ion / 2.0) * (alpha / vph) * math.sqrt(be / 2.0) / L_eff
        return est - f_app, ud, vph, ev

    if be_floor >= be_max:
        return None, float(be_max), {"closed": True, "reason": "be_floor >= be_max"}

    r_max, ud_m, vph_m, ev_m = eval_at(be_max * (1.0 - 1e-6))
    if r_max < 0.0:
        return None, float(be_max), {
            "closed": True,
            "max_est_at_beta_max": float(r_max + f_app),
            "vph_at_beta_max": float(vph_m),
        }

    bes = np.geomspace(be_floor * 1.001, be_max * (1.0 - 1e-6), 120)
    vals = [eval_at(float(b))[0] for b in bes]
    if vals[0] >= 0.0:
        r0, ud0, vph0, ev0 = eval_at(float(bes[0]))
        return float(bes[0]), float(be_max), {
            "closed": False, "capped_at_umax": True,
            "ud_vte": float(ud0), "vph_cs0": float(vph0),
            "theta_cut_deg": ev0["theta_cut_deg"], "cos_obl_3d": ev0["cos_obl_lin"],
        }

    idx = None
    n_crossings = 0
    for i in range(len(bes) - 1):
        if (vals[i] < 0.0 <= vals[i + 1]) or (vals[i] >= 0.0 > vals[i + 1]):
            n_crossings += 1
            if vals[i] < 0.0 <= vals[i + 1] and idx is None:
                idx = i
    assert n_crossings == 1 and idx is not None, (
        f"Expected unique beta_e crossing in Theorem 2.3, found {n_crossings}"
    )
    lo, hi = float(bes[idx]), float(bes[idx + 1])
    for _ in range(44):
        mid = math.sqrt(lo * hi)
        if eval_at(mid)[0] >= 0.0:
            hi = mid
        else:
            lo = mid
        if (hi - lo) / hi < 1e-8:
            break
    _, udr, vphr, evr = eval_at(hi)
    return float(hi), float(be_max), {
        "closed": False, "capped_at_umax": False,
        "ud_vte": float(udr), "vph_cs0": float(vphr),
        "vph_1d_cs0": evr["vph_1d_kmax_cs0"],
        "vph_3d_cs0": evr["vph_obl_lin_cs0"],
        "theta_cut_deg": evr["theta_cut_deg"],
        "cos_obl_3d": evr["cos_obl_lin"],
    }


def classify_conditional_verdict(est_obl, est_1d, sens_hi):
    if sens_hi < 0.05:
        return "Robustly heating-dominated across sensitivity envelope"
    if est_obl < 0.1 and est_1d < 0.1 and sens_hi < 0.2:
        return "Heating-dominated at nominal closures (borderline at upper sensitivity)"
    if max(est_obl, est_1d) < 0.15 and sens_hi >= 0.2:
        return "Small-to-borderline (sensitive to alpha_sat, v_ph,eff, and local density)"
    if est_obl < 0.5 and est_1d < 0.5:
        return "Borderline / marginal (strongly sensitive to nonlinear saturation)"
    return "Conservation-allowed appreciable drag (subject to runaway & stability)"


def compute_regime_map():
    t0 = time.time()
    e_max = p1.make_electron_dist("maxwellian")
    out = {}

    s5 = math.sqrt(5.0)
    mu_p = 1836.15
    mu_ar = (40.0 / 18.0) * 1836.15
    # Strongest single-species kinetic ratio eta_kin = (Delta T_i/(Z T_e0)) / (v_ph,eff/c_s0)
    # observed in 1D1V Scan A (at E_ext=5e-3: 0.4451 / 1.3834 = 0.3218):
    ETA_KIN_1D_STRONG = 0.4451066651 / 1.3833872582

    # 0. Growing-wave unquenched sloshing audit (explaining Scan A weak-drive 0.42-0.82 c_s0)
    ch_scA = lambda v: p1.ion_chi_unscaled_single(v, 100.0, 0.02)
    slosh_rows = []
    for ud in [0.10, 0.15, 0.25, 0.44, 0.50]:
        g, km, wr, z = find_max_growth_rate_mb(e_max, ch_scA, 100.0, ud)
        chi_i = ch_scA(z) / (km * km)
        vph = wr / km
        vph_gr = (z * chi_i).imag / (chi_i.imag * 0.1)
        slosh_rows.append({
            "ud_vte": ud, "k_max_lde": float(km), "gamma_wpi": float(g),
            "vph_cs0": float(vph), "half_vph_cs0": float(0.5 * vph),
            "exact_linear_Qi_over_Ea_cs0": float(vph_gr),
        })
    wr_m5, g_m5, z_m5 = p1.solve_growth_rate_at_k(e_max, ch_scA, 100.0, 0.50, 0.50)
    chi_m5 = ch_scA(z_m5) / (0.50 ** 2)
    vph_gr_m5 = (z_m5 * chi_m5).imag / (chi_m5.imag * 0.1)
    k_eff_e4 = 1.0 / math.sqrt(3.6068 - 1.0)
    wr_e4, g_e4, z_e4 = p1.solve_growth_rate_at_k(e_max, ch_scA, 100.0, 0.44, k_eff_e4)
    chi_e4 = ch_scA(z_e4) / (k_eff_e4 ** 2)
    vph_gr_e4 = (z_e4 * chi_e4).imag / (chi_e4.imag * 0.1)
    out["growing_wave_sloshing_audit"] = {
        "m5_k050_ud050_vph_cs0": float(wr_m5 / 0.50),
        "m5_k050_ud050_exact_Qi_over_Ea_cs0": float(vph_gr_m5),
        "scanA_e1e4_keff_from_dUi_over_Ew3p61": float(k_eff_e4),
        "scanA_e1e4_vph_cs0": float(wr_e4 / k_eff_e4),
        "scanA_e1e4_half_vph_cs0": float(0.5 * wr_e4 / k_eff_e4),
        "scanA_e1e4_exact_Qi_over_Ea_cs0": float(vph_gr_e4),
        "scanA_ramp_rows": slosh_rows,
        "explanation": (
            "During unquenched wave growth (Delta P_{w,x} > 0), exact linear Vlasov ion sloshing "
            "equipartition lowers Q_i/(e n_e E_anom) from v_ph to ~0.5*v_ph (0.418-0.483 c_s0 along "
            "the Scan A mu=100, theta=0.02 ramp-up). At Scan A E_ext=1e-4 (t_peak=649, tmax=650), "
            "dUi_final/peak_E_wave=3.61 = 1+k_eff^{-2} gives k_eff*lambda_De=0.619, v_ph=0.896 c_s0, "
            "and 0.5*v_ph=0.448 c_s0 (exact Eq. 12b 0.495 c_s0 at ud=0.44, 0.418-0.483 c_s0 along "
            "the ramp-up), quantitatively explaining the measured 0.421 (and 0.635 at 2.5e-4, 0.817 "
            "at 5e-4 as waves partially decay)."
        ),
    }

    # 0b. Exact linear steady-state verification of Eq. (10) (with 2*nu_repl*E_E) and Eq. (11b)
    #     for common replenishment toward homogeneous drifting targets at gamma_kin = nu_repl.
    eq10_rows = []
    for ud_c10, k_c10 in [(0.30, 0.60), (0.50, 0.50), (0.50, 1.20), (0.80, 0.70)]:
        wr_c10, gm_c10, z_c10 = p1.solve_growth_rate_at_k(e_max, ch_scA, 100.0, ud_c10, k_c10)
        nu_c10 = gm_c10
        chi_e_c10 = e_max["chi_unscaled"](z_c10 - ud_c10) / (k_c10 * k_c10)
        chi_i_c10 = ch_scA(z_c10) / (k_c10 * k_c10)
        # Normalize to |E_hat|^2 / (8*pi) = 1 (so E_E = 0.5, 2*nu*E_E = nu)
        om_tilde = wr_c10 + 1j * nu_c10
        k_ud_wpi = k_c10 * ud_c10 * 10.0  # sqrt(mu) = 10
        Qi_l = float((om_tilde * chi_i_c10).imag)
        Qe_l = float(((om_tilde - k_ud_wpi) * chi_e_c10).imag)
        JE_l = float(-k_ud_wpi * chi_e_c10.imag)
        loss_2nuE = float(nu_c10)
        eq10_res_with = abs((Qe_l + Qi_l + loss_2nuE) - JE_l) / abs(JE_l)
        eq10_res_without = abs((Qe_l + Qi_l) - JE_l) / abs(JE_l)
        vph_tot_cs0 = float((z_c10 * chi_i_c10).imag / (chi_i_c10.imag * 0.1))
        frac_actual = Qi_l / (Qe_l + Qi_l)
        frac_eq11b = (vph_tot_cs0 / (ud_c10 * 10.0)) / (1.0 - loss_2nuE / JE_l)
        frac_closed_vph = (wr_c10 / k_c10) / (ud_c10 * 10.0)
        assert eq10_res_with < 1e-10 and abs(frac_actual - frac_eq11b) < 1e-10
        eq10_rows.append({
            "mu": 100.0, "theta": 0.02, "ud_vte": ud_c10, "k_lde": k_c10,
            "nu_repl_eq_gamma_wpi": float(nu_c10),
            "field_loss_frac_2nuE_over_JE": float(loss_2nuE / JE_l),
            "vph_cs0": float(wr_c10 / k_c10),
            "vph_eff_tot_cs0": vph_tot_cs0,
            "eq10_rel_err_with_2nuE": float(eq10_res_with),
            "eq10_rel_err_without_2nuE": float(eq10_res_without),
            "Qi_over_Qe_plus_Qi_actual": float(frac_actual),
            "Qi_over_Qe_plus_Qi_eq11b": float(frac_eq11b),
            "eq11b_abs_err": float(abs(frac_actual - frac_eq11b)),
            "closed_vph_over_Ud": float(frac_closed_vph),
        })
    out["common_replenishment_eq10_eq11b_audit"] = {
        "rows": eq10_rows,
        "max_eq10_rel_err_with_2nuE": float(max(r["eq10_rel_err_with_2nuE"] for r in eq10_rows)),
        "max_eq11b_abs_err": float(max(r["eq11b_abs_err"] for r in eq10_rows)),
        "field_loss_frac_range": [
            float(min(r["field_loss_frac_2nuE_over_JE"] for r in eq10_rows)),
            float(max(r["field_loss_frac_2nuE_over_JE"] for r in eq10_rows)),
        ],
    }

    # Shared dispersion-curve cache (single-species up to u=16.0 for Theorem 2.3 convective roots;
    # two-component up to u=6.0 for Theorem 2.2 overshoot & Eq. (14) drifts).
    curve_cache = {}

    def get_curve(mu, theta=None, twopop=None):
        umax = 6.0 if twopop is not None else 16.0
        key = (round(mu, 4), None if theta is None else round(theta, 6), twopop)
        if key not in curve_cache:
            curve_cache[key] = build_dispersion_curve(e_max, mu, theta=theta, twopop=twopop, umax=umax)
        return curve_cache[key]

    # 1. Li et al. (2025/2026) Consistent-Density Re-analysis
    c_li02 = get_curve(100.0, theta=0.02)
    li_lin = eval_oblique_from_curve(c_li02, 0.50, dim=2, Nth=128, e_dist=e_max, exact_1d=True)
    li_vph_1d = li_lin["vph_1d_kmax_cs0"]
    li_vph_2d = li_lin["vph_obl_lin_cs0"]
    li_vph_grow = li_lin["vph_grow_1d_cs0"]
    li_audit = {}
    for key, label, be_exact, be_approx, c_vai, L_di, R_eff in [
        ("at_n0", "All quantities at Harris peak density n_0", 1.0 / 1.02, 1.0, 20.0, 8.0, 0.2),
        ("at_nb", "All quantities at background density n_b = 0.2 n_0 (fixed E_ref=0.2 v_Ai0 B_0/c, L=8 d_i0)",
         0.2 / 1.02, 0.2, 20.0 / s5, 8.0 / s5, 0.2 / s5),
    ]:
        C_d2 = (2.0 / (2.0 * R_eff)) * math.sqrt(be_exact / 2.0) * (1.0 / L_di)
        C_d2_approx = (2.0 / (2.0 * R_eff)) * math.sqrt(be_approx / 2.0) * (1.0 / L_di)
        C_d1 = 0.5 * C_d2
        li_audit[key] = {
            "description": label,
            "beta_e_exact_harris": float(be_exact),
            "beta_e_approx": float(be_approx),
            "c_over_vAi": float(c_vai),
            "L_dr_over_di": float(L_di),
            "R_eff": float(R_eff),
            "E_tilde_rec": float(R_eff * math.sqrt(2.0 / be_exact) / c_vai),
            "nu_repl_wpi": float((1.0 / c_vai) / L_di),
            "C_geom_d2": float(C_d2),
            "C_geom_d1": float(C_d1),
            "est_d2_alpha010_vph1p2_exact_harris": float(C_d2 * 0.10 / 1.2),
            "est_d2_alpha010_vph1p2_approx_beta": float(C_d2_approx * 0.10 / 1.2),
            "est_d2_alpha010_vph2d_obl_lin": float(C_d2 * 0.10 / li_vph_2d),
            "est_d2_alpha010_vph1d_matched": float(C_d2 * 0.10 / li_vph_1d),
            "est_d1_alpha010_vph2d_obl_lin": float(C_d1 * 0.10 / li_vph_2d),
            "est_d1_alpha010_vph1d_matched": float(C_d1 * 0.10 / li_vph_1d),
            "est_d2_sens_low_a008_vph2d_obl": float(C_d2 * 0.08 / li_vph_2d),
            "est_d2_sens_high_a025_vphcrit": float(C_d2 * 0.25 / min(li_lin["vph_crit_cs0"], li_vph_1d)),
            "est_d2_unquenched_a010_vphgrow": float(C_d2 * 0.10 / li_vph_grow),
            "est_d2_1d_strong_drive_eta": float(C_d2 * ETA_KIN_1D_STRONG),
        }
    c_li10 = get_curve(100.0, theta=0.10)
    li_lin_01 = eval_oblique_from_curve(c_li10, 0.50, dim=2, Nth=128, e_dist=e_max, exact_1d=True)
    li_audit_01 = {}
    for key, be_ex, L_di, R_eff in [
        ("at_n0_ti01", 1.0 / 1.1, 8.0, 0.2),
        ("at_nb_ti01", 0.2 / 1.1, 8.0 / s5, 0.2 / s5),
    ]:
        C_d2 = (2.0 / (2.0 * R_eff)) * math.sqrt(be_ex / 2.0) * (1.0 / L_di)
        li_audit_01[key] = {
            "beta_e_exact_harris": float(be_ex),
            "C_geom_d2": float(C_d2),
            "est_d2_alpha010_vph1p2": float(C_d2 * 0.10 / 1.2),
            "est_d2_alpha010_vph2d_obl_lin": float(C_d2 * 0.10 / li_lin_01["vph_obl_lin_cs0"]),
            "est_d2_alpha010_vph1d_matched": float(C_d2 * 0.10 / li_lin_01["vph_1d_kmax_cs0"]),
        }
    out["li2025_consistent_density_audit"] = {
        "linear_phase_speed_info": li_lin,
        "evaluations": li_audit,
        "linear_phase_speed_info_ti01": li_lin_01,
        "evaluations_ti01": li_audit_01,
        "note": (
            "All quantities must be evaluated at one density (mixing beta_e=0.2 at n_b=0.2 n_0 "
            "with n_0-based c/v_Ai0=20, L_dr=8 d_i0, and v_tr=v_Ai0 underestimates the n_0 value "
            "by sqrt(5)). Consistent evaluations give 0.0365-0.0504 at n_0 (0.0419 at exact 2D "
            "oblique-cone 1.045 c_s0) and 0.0815-0.1128 at n_b (0.0937 at 2D oblique-cone) for "
            "d=2, alpha_sat=0.10 (halving to 0.0209-0.0564 for d=1 T_i,xx heating); Li et al. "
            "Table 2's Ti0/Te0=0.10 run gives slightly smaller values (0.0338/0.0392 at n_0, "
            "0.0756/0.0877 at n_b), confirming Ti0/Te0=0.02 as the conservative case."
        ),
    }

    # 2. Full Regime Table:
    #    - Out-of-plane cases use exact Ampère current-sheet drift from Eq. (14):
    #          U_{d,z}/v_te = sqrt(2 / beta_e) / (delta / d_e)
    #    - In-plane outflow cases use explicitly labeled reference drifts u_{d,ref}.
    regimes = [
        {
            "name": "Li+2025 2D PIC at n_0 (Ti0/Te0=0.02, beta_e0=0.980, L=8 d_i0)",
            "Z": 1, "A": 1, "mu": 100.0, "theta": 0.02, "twopop": None,
            "drift_source": "reference_in_plane", "ud_ref": 0.50, "delta_de": None,
            "beta_e": 1.0 / 1.02, "R": 0.2, "c_vAi": 20.0, "L_dr_di": 8.0, "v_tr_vAi": 1.0,
            "d_ion": 2, "alpha_nom": 0.10, "alpha_lo": 0.08, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Li+2025 2D PIC at n_b=0.2 n_0 (Ti0/Te0=0.02, beta_eb=0.196, L=3.58 d_ib)",
            "Z": 1, "A": 1, "mu": 100.0, "theta": 0.02, "twopop": None,
            "drift_source": "reference_in_plane", "ud_ref": 0.50, "delta_de": None,
            "beta_e": 0.2 / 1.02, "R": 0.2 / s5, "c_vAi": 20.0 / s5, "L_dr_di": 8.0 / s5,
            "v_tr_vAi": 1.0, "d_ion": 2, "alpha_nom": 0.10, "alpha_lo": 0.08, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Realistic scale-sep in-plane outflow (theta=0.02, beta_e=0.2, L=10 d_i, c/vAi=1000)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": 0.02, "twopop": None,
            "drift_source": "reference_in_plane", "ud_ref": 0.50, "delta_de": None,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 1000.0, "L_dr_di": 10.0, "v_tr_vAi": 1.0,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Macroscopic solar-corona sheet (in-plane, theta=0.10, beta_e=0.05, L=1000 d_i)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": 0.10, "twopop": None,
            "drift_source": "reference_in_plane", "ud_ref": 1.00, "delta_de": None,
            "beta_e": 0.05, "R": 0.1, "c_vAi": 300.0, "L_dr_di": 1000.0, "v_tr_vAi": 1.0,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Solar-wind sub-ion CS (in-plane, theta=0.10, beta_e=1.0, L=5 d_i, c/vAi=5000)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": 0.10, "twopop": None,
            "drift_source": "reference_in_plane", "ud_ref": 0.35, "delta_de": None,
            "beta_e": 1.0, "R": 0.1, "c_vAi": 5000.0, "L_dr_di": 5.0, "v_tr_vAi": 1.0,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Magnetotail X-point stagnation (cold fc=0.1, Tc=0.01 Te, Th=Te, beta_e=0.2, delta=2 d_e)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": None, "twopop": (0.1, 0.01, 1.0),
            "drift_source": "eq14_current_sheet", "ud_ref": None, "delta_de": 2.0,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 300.0,
            "L_dr_di": math.log(math.sqrt(mu_p) / 2.0), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.10, "alpha_lo": 0.01, "alpha_hi": 0.25,
            "geometry": "out_of_plane_stagnation",
        },
        {
            "name": "Magnetotail X-point stagnation (very cold fc=0.05, Tc=0.001 Te, Th=Te, beta_e=0.2, delta=2 d_e)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": None, "twopop": (0.05, 0.001, 1.0),
            "drift_source": "eq14_current_sheet", "ud_ref": None, "delta_de": 2.0,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 300.0,
            "L_dr_di": math.log(math.sqrt(mu_p) / 2.0), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.10, "alpha_lo": 0.01, "alpha_hi": 0.25,
            "geometry": "out_of_plane_stagnation",
        },
        {
            "name": "Magnetotail X-point stagnation (thicker sheet fc=0.1, Tc=0.01 Te, beta_e=0.2, delta=0.10 d_i)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": None, "twopop": (0.1, 0.01, 1.0),
            "drift_source": "eq14_current_sheet", "ud_ref": None, "delta_de": 0.10 * math.sqrt(mu_p),
            "beta_e": 0.2, "R": 0.1, "c_vAi": 300.0,
            "L_dr_di": math.log(10.0), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.10, "alpha_lo": 0.01, "alpha_hi": 0.25,
            "geometry": "out_of_plane_stagnation",
        },
        {
            "name": "Magnetotail convective EDR (cold fc=0.1, Tc=0.01 Te, Th=Te, beta_e=0.2, delta=2 d_e)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": None, "twopop": (0.1, 0.01, 1.0),
            "drift_source": "eq14_current_sheet", "ud_ref": None, "delta_de": 2.0,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 300.0,
            "L_dr_di": 2.0 / math.sqrt(mu_p), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.10, "alpha_lo": 0.01, "alpha_hi": 0.25,
            "geometry": "out_of_plane_convective",
        },
        {
            "name": "High-beta_e laser reconnection (Ar18+, Ti/Te=0.2, beta_e=4, delta=0.1 d_i)",
            "Z": 18, "A": 40, "mu": mu_ar, "theta": 0.2 / 18.0, "twopop": None,
            "drift_source": "eq14_current_sheet", "ud_ref": None, "delta_de": 0.1 * math.sqrt(mu_ar),
            "beta_e": 4.0, "R": 0.1, "c_vAi": 1500.0, "L_dr_di": 0.1, "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.20, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "out_of_plane_convective",
        },
        {
            "name": "High-beta_e astrophysical/solar-wind CS (theta=0.02, beta_e=10, delta=2 d_e stagnation)",
            "Z": 1, "A": 1, "mu": mu_p, "theta": 0.02, "twopop": None,
            "drift_source": "eq14_current_sheet", "ud_ref": None, "delta_de": 2.0,
            "beta_e": 10.0, "R": 0.1, "c_vAi": 5000.0,
            "L_dr_di": math.log(math.sqrt(mu_p) / 2.0), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "out_of_plane_stagnation",
        },
    ]

    evals = []
    print("=== Regime Conditional Drag Estimates (Out-of-Plane at Eq. 14 U_{d,z}; In-Plane at Reference u_d) ===", flush=True)
    for r in regimes:
        mu = r["mu"]
        be = r["beta_e"]
        R = r["R"]
        c_vAi = r["c_vAi"]
        E_tilde = R * math.sqrt(2.0 / be) / c_vAi
        nu_repl_wpi = (r["v_tr_vAi"] / c_vAi) / r["L_dr_di"]

        if r["drift_source"] == "eq14_current_sheet":
            ud_use = math.sqrt(2.0 / be) / r["delta_de"]
        else:
            ud_use = r["ud_ref"]

        curve = get_curve(mu, theta=r["theta"], twopop=r["twopop"])
        lin = eval_oblique_from_curve(curve, ud_use, dim=r["d_ion"], Nth=128, e_dist=e_max, exact_1d=True)
        vph_1d = lin["vph_1d_kmax_cs0"]
        vph_obl = lin["vph_obl_lin_cs0"]
        vph_grow_1d = lin["vph_grow_1d_cs0"]
        vph_grow_obl = lin["vph_grow_obl_cs0"]
        vph_grow_min = min(vph_grow_1d, vph_grow_obl)
        vph_lo_q = min(lin["vph_crit_cs0"], vph_1d, vph_obl)
        vph_hi_q = max(vph_1d, vph_obl)

        C_geom = (r["d_ion"] / (2.0 * R)) * math.sqrt(be / 2.0) * r["v_tr_vAi"] / r["L_dr_di"]
        C_geom_check = (0.5 * r["d_ion"] * nu_repl_wpi) / E_tilde
        assert abs(C_geom - C_geom_check) / max(C_geom, 1e-15) < 1e-12

        est_obl = C_geom * r["alpha_nom"] / vph_obl
        est_1d = C_geom * r["alpha_nom"] / vph_1d
        sens_lo = C_geom * r["alpha_lo"] / vph_hi_q
        sens_hi = C_geom * r["alpha_hi"] / vph_lo_q
        est_unquenched = C_geom * r["alpha_nom"] / vph_grow_min
        est_alpha045_vph1d = C_geom * 0.45 / vph_1d
        est_alpha045_vphmin = C_geom * 0.45 / min(vph_1d, vph_obl)
        est_1d_strong_eta = C_geom * ETA_KIN_1D_STRONG

        thm22 = solve_ud_sat_exact(curve, math.sqrt(mu) * E_tilde, N0=10.0)
        c_vAe = c_vAi / math.sqrt(mu)
        c_vAe_min_sub = (10.0 * R * math.sqrt(2.0 / be) / curve["I_subthermal_to_1"]) if curve["I_subthermal_to_1"] > 0 else float("inf")

        verdict = classify_conditional_verdict(est_obl, est_1d, sens_hi)
        evals.append({
            "name": r["name"],
            "geometry": r["geometry"],
            "drift_source": r["drift_source"],
            "delta_de": None if r["delta_de"] is None else float(r["delta_de"]),
            "ud_eval_vte": float(ud_use),
            "ud_crit_vte": lin["ud_crit_vte"],
            "u_jump_vte": curve.get("u_jump_vte"),
            "mu": float(mu), "beta_e": float(be), "R": float(R),
            "c_vAi": float(c_vAi), "c_vAe": float(c_vAe),
            "L_dr_di": float(r["L_dr_di"]), "d_ion": r["d_ion"],
            "alpha_nom": r["alpha_nom"], "alpha_range": [r["alpha_lo"], r["alpha_hi"]],
            "E_tilde_rec": float(E_tilde),
            "sqrt_mu_E_tilde": float(math.sqrt(mu) * E_tilde),
            "nu_repl_wpi": float(nu_repl_wpi),
            "Ud_sat_vte_exact_int": thm22["Ud_sat_vte_exact_int"],
            "Ud_sat_vte_shifted_lin": thm22["Ud_sat_vte_shifted_lin"],
            "Ud_sat_vte_unshifted_020": thm22["Ud_sat_vte_unshifted_020"],
            "alpha_gamma_subthermal": thm22["alpha_gamma_subthermal"],
            "I_subthermal_to_1": thm22["I_subthermal_to_1"],
            "c_vAe_min_for_subthermal_iai": float(c_vAe_min_sub),
            "subthermal_iai_valid": thm22["subthermal_iai_valid"],
            "C_geom": float(C_geom),
            "theta_cut_deg": lin["theta_cut_deg"],
            "theta_jump_deg": lin["theta_jump_deg"],
            "cos_obl_lin": lin["cos_obl_lin"],
            "vph_grow_1d_cs0": float(vph_grow_1d),
            "vph_grow_obl_cs0": float(vph_grow_obl),
            "vph_crit_cs0": lin["vph_crit_cs0"],
            "vph_1d_kmax_cs0": float(vph_1d),
            "vph_obl_lin_cs0": float(vph_obl),
            "k_max_lde": lin["k_max_lde"],
            "gamma_max_wpi": lin["gamma_max_wpi"],
            "cond_est_obl_matched": float(est_obl),
            "cond_est_1d_matched": float(est_1d),
            "cond_est_sens_low": float(sens_lo),
            "cond_est_sens_high_mod": float(sens_hi),
            "cond_est_unquenched_grow": float(est_unquenched),
            "cond_est_1d_strong_eta0322": float(est_1d_strong_eta),
            "cond_est_alpha045_vph1d": float(est_alpha045_vph1d),
            "cond_est_alpha045_vphmin": float(est_alpha045_vphmin),
            "verdict": verdict,
        })
        src_tag = "Eq14" if r["drift_source"] == "eq14_current_sheet" else "ref "
        print(f"  {r['name'][:48]:48s} | {src_tag} ud={ud_use:.3f} | cut={lin['theta_cut_deg']:4.1f} | "
              f"v1={vph_1d:.3f} v{r['d_ion']}={vph_obl:.3f} | est={est_obl:.4f}/{est_1d:.4f} | "
              f"sens=[{sens_lo:.4f},{sens_hi:.4f}] | Udsat={thm22['Ud_sat_vte_exact_int']:.3f}", flush=True)
    out["regime_evaluations"] = evals

    # 2a. Dedicated Theorem 2.2 Overshoot & Scan A Validation Audit
    c_scanA = get_curve(100.0, theta=0.02)
    scanA_vlasov = [
        (5.0e-3, 2.248),
        (2.5e-3, 1.666),
        (1.0e-3, 1.260),
        (5.0e-4, 1.027),
        (2.5e-4, 0.928),
        (1.0e-4, 0.442),
    ]
    scanA_cmp = []
    for E_ext, ud_vl in scanA_vlasov:
        res10 = solve_ud_sat_exact(c_scanA, 10.0 * E_ext, N0=10.0)
        res12 = solve_ud_sat_exact(c_scanA, 10.0 * E_ext, N0=12.0)
        scanA_cmp.append({
            "E_ext": E_ext,
            "sqrt_mu_E_tilde": 10.0 * E_ext,
            "Ud_sat_vlasov_1d1v": ud_vl,
            "Ud_sat_exact_N0_10": res10["Ud_sat_vte_exact_int"],
            "Ud_sat_shifted_lin_N0_10": res10["Ud_sat_vte_shifted_lin"],
            "Ud_sat_unshifted_020_N0_10": res10["Ud_sat_vte_unshifted_020"],
            "Ud_sat_exact_N0_12": res12["Ud_sat_vte_exact_int"],
            "subthermal_iai_N0_10": res10["subthermal_iai_valid"],
        })
    # Fixed-wavenumber WKB check: max_k int gamma(k, u) du = N0 * sqrt(mu) * E_tilde vs Eq. (13a) envelope
    def solve_ud_sat_fixed_k(curve, sqrt_mu_E_tilde, ud_env, N0=10.0):
        rhs = N0 * sqrt_mu_E_tilde
        ud_c = curve["ud_crit_vte"]
        u_hi = min(float(curve["us"][-1]), max(ud_env * 1.35, ud_c * 1.5 + 0.1))
        if u_hi > 1.5 and ud_c < 1.3:
            u_grid = np.unique(np.concatenate([
                np.geomspace(ud_c, min(1.5, u_hi), 28),
                np.linspace(1.5, u_hi, 20),
            ]))
        else:
            u_grid = np.geomspace(ud_c, u_hi, 36)
        k_env = float(np.interp(ud_env, curve["us"], curve["kms"]))
        k_lo = max(0.05, min(0.15, 0.4 * k_env))
        k_hi = min(3.0, max(1.8, 1.8 * k_env))
        k_cand = np.unique(np.concatenate([np.geomspace(k_lo, k_hi, 18), [k_env]]))
        I_best = np.zeros_like(u_grid)
        best_k_at_root = float(k_env)
        I_per_k = []
        for kv in k_cand:
            gk = np.zeros_like(u_grid)
            z_prev = None
            for idx_u in range(len(u_grid) - 1, 0, -1):
                _, g_val, z_val = solve_growth_rate_at_k_mb(
                    e_max, curve["ch"], curve["mu"], float(u_grid[idx_u]), float(kv),
                    z_guess=z_prev, twopop=curve["twopop"],
                )
                if g_val > 1e-9:
                    gk[idx_u] = g_val
                    z_prev = z_val
                else:
                    z_prev = None
            Ik = np.zeros_like(u_grid)
            Ik[1:] = np.cumsum(0.5 * (gk[:-1] + gk[1:]) * np.diff(u_grid))
            I_per_k.append((float(kv), Ik))
            I_best = np.maximum(I_best, Ik)
        if rhs <= I_best[-1]:
            ud_fk = float(np.interp(rhs, I_best, u_grid))
            best_I_at = -1.0
            for kv, Ik in I_per_k:
                val = float(np.interp(ud_fk, u_grid, Ik))
                if val > best_I_at:
                    best_I_at = val
                    best_k_at_root = kv
        else:
            ud_fk = float("nan")
        return ud_fk, best_k_at_root

    fixed_k_rows = []
    for idx_r in [0, 1, 2, 3, 4, 5, 9, 10]:
        er = evals[idx_r]
        r_spec = regimes[idx_r]
        cv_r = get_curve(r_spec["mu"], theta=r_spec["theta"], twopop=r_spec["twopop"])
        ud_fk, k_opt_fk = solve_ud_sat_fixed_k(cv_r, er["sqrt_mu_E_tilde"], er["Ud_sat_vte_exact_int"], N0=10.0)
        rel_diff = (ud_fk - er["Ud_sat_vte_exact_int"]) / er["Ud_sat_vte_exact_int"] if not math.isnan(ud_fk) else float("nan")
        fixed_k_rows.append({
            "name": er["name"],
            "Ud_sat_envelope_eq13a": er["Ud_sat_vte_exact_int"],
            "Ud_sat_fixed_k": ud_fk,
            "k_opt_fixed_k_lde": k_opt_fk,
            "rel_diff_fixed_k_vs_env": rel_diff,
        })

    out["theorem22_overshoot_audit"] = {
        "scanA_mu100_theta002": {
            "ud_crit_vte": c_scanA["ud_crit_vte"],
            "alpha_gamma_subthermal": c_scanA["alpha_gamma_subthermal"],
            "I_subthermal_to_1": c_scanA["I_subthermal_to_1"],
            "rows": scanA_cmp,
        },
        "fixed_k_vs_envelope_audit": fixed_k_rows,
        "summary": (
            "Integrating exact kinetic growth gamma_max(u) above the finite threshold u_{d,crit} "
            "(Eq. 13a) shows that subthermal onset (u_{d,crit}/v_te < U_{d,sat}/v_te <= 1) holds only "
            "when N_0 * R * sqrt(2/beta_e) * (v_Ae/c) <= I_sub(1) = int_{u_c/v_te}^1 (gamma_max/omega_pi) du. "
            "Fixed-wavenumber integration max_k int gamma(k,u) du agrees with the Eq. (13a) envelope "
            "to <=1.2% across all subthermal and moderate-overshoot regimes (and slightly raises deep "
            "Buneman overshoot). Thus realistic c/v_Ai eliminates Buneman overshoot in high-c/v_Ae or "
            "high-beta_e cold-ion regimes (solar wind: 0.467, laser Ar18+: 0.516, high-beta astro CS: 0.203), "
            "whereas low-beta_e, moderate-c/v_Ae regimes (solar corona c/v_Ae=7.0, beta_e=0.05 -> 2.59; "
            "magnetotail cold-ion c/v_Ae=7.0, beta_e=0.2 -> 2.66; realistic in-plane c/v_Ae=23.3, "
            "beta_e=0.2 -> 1.08) still reach or overshoot v_te under uninhibited free electric acceleration "
            "from U_d=0."
        ),
    }

    # 2b. Oblique-cone weighting & drift sensitivity audit (including Eq. 14 drifts for magnetotail!)
    obl_sens = []
    ud14_mag = math.sqrt(2.0 / 0.2) / 2.0
    ud14_mag_thick = math.sqrt(2.0 / 0.2) / (0.10 * math.sqrt(mu_p))
    for label, mu_s, th_s, tp_s, dim_s, uds_s in [
        ("Li+2025 (d=2, mu=100, th=0.02)", 100.0, 0.02, None, 2, [0.25, 0.50, 1.00]),
        ("Realistic in-plane (d=3, mu=1836, th=0.02)", mu_p, 0.02, None, 3, [0.25, 0.50, 1.00]),
        ("Magnetotail cold-ion (d=3, fc=0.1, tc=0.01)", mu_p, None, (0.1, 0.01, 1.0), 3,
         [ud14_mag_thick, 0.80, 1.20, ud14_mag]),
        ("Magnetotail very-cold (d=3, fc=0.05, tc=0.001)", mu_p, None, (0.05, 0.001, 1.0), 3,
         [0.50, 0.80, ud14_mag]),
    ]:
        curve_s = get_curve(mu_s, theta=th_s, twopop=tp_s)
        ch_s = curve_s["ch"]
        rows_s = []
        for ud_s in uds_s:
            res_s = eval_oblique_from_curve(curve_s, ud_s, dim=dim_s, Nth=128, e_dist=e_max, exact_1d=True)
            th_cut = math.acos(min(1.0, res_s["ud_crit_vte"] / res_s["ud_eval_vte"]))
            ths = np.linspace(0.0, 0.98 * th_cut, 16)
            dth = float(ths[1] - ths[0])
            ks = np.linspace(0.10, max(2.2, 2.2 * res_s["k_max_lde"]), 16)
            dk = float(ks[1] - ks[0])
            w1, w1i, w2, w2i = 0.0, 0.0, 0.0, 0.0
            for idx, ang in enumerate(ths):
                ct, st = math.cos(float(ang)), math.sin(float(ang))
                ue = res_s["ud_eval_vte"] * ct
                if ue <= res_s["ud_crit_vte"] * 1.005:
                    continue
                wt = 0.5 if (idx == 0 or idx == len(ths) - 1) else 1.0
                gth = (st if dim_s == 3 else 1.0) * wt * dth
                z_prev = None
                for kv in ks:
                    wr, gm, z_sol = solve_growth_rate_at_k_mb(e_max, ch_s, mu_s, ue, float(kv), z_guess=z_prev, twopop=tp_s)
                    if gm is None or np.isnan(gm) or gm <= 1e-7:
                        continue
                    z_prev = z_sol
                    vph = wr / float(kv)
                    vol = (float(kv) ** (dim_s - 1)) * dk * gth
                    w1 += gm * vol
                    w1i += gm * vol * (ct / vph)
                    w2 += (gm * gm) * vol
                    w2i += (gm * gm) * vol * (ct / vph)
            rows_s.append({
                "ud_vte": float(res_s["ud_eval_vte"]),
                "theta_cut_deg": res_s["theta_cut_deg"],
                "vph_1d_kmax_cs0": res_s["vph_1d_kmax_cs0"],
                "vph_ridge_obl_cs0": res_s["vph_obl_lin_cs0"],
                "vph_full_area_gamma_cs0": float(w1 / w1i) if w1i > 0 else float("nan"),
                "vph_full_area_gamma2_cs0": float(w2 / w2i) if w2i > 0 else float("nan"),
            })
        obl_sens.append({"regime": label, "dim": dim_s, "drift_rows": rows_s})
    out["oblique_weighting_sensitivity_audit"] = obl_sens

    # 3. Self-Consistent Conditional High-beta_e Window (Theorem 2.3) using exact Eq. (14) drift U_{d,z}(beta_e)
    print("\n=== Self-Consistent High-beta_e Windows (Theorem 2.3, Eq. 14 U_{d,z}(beta_e)) ===", flush=True)
    windows = []
    for sp_label, mu in [("H+ (mu=1836)", mu_p), ("Ar18+ (mu=4080)", mu_ar), ("PIC (mu=100)", 100.0)]:
        for theta in [0.02, 0.05, 0.10]:
            curve = get_curve(mu, theta=theta)
            for delta_de in [1.0, 2.0, 5.0]:
                L_stag = max(1.0, math.log(math.sqrt(mu) / delta_de))
                L_conv = delta_de / math.sqrt(mu)

                b3, bmax, info3 = solve_beta_min_eq14(curve, delta_de, L_stag, 0.15, mode="3d")
                b1, _, info1 = solve_beta_min_eq14(curve, delta_de, L_stag, 0.15, mode="1d")
                blo, _, infolo = solve_beta_min_eq14(curve, delta_de, L_stag, 0.25, mode="min_1d_crit")
                bhi, _, infohi = solve_beta_min_eq14(curve, delta_de, L_stag, 0.10, mode="3d")

                bc3, _, infoc3 = solve_beta_min_eq14(curve, delta_de, L_conv, 0.15, mode="3d")
                bc1, _, infoc1 = solve_beta_min_eq14(curve, delta_de, L_conv, 0.15, mode="1d")

                windows.append({
                    "species": sp_label, "mu": float(mu), "theta": theta,
                    "delta_de": delta_de,
                    "ud_crit_cs0": curve["ud_crit_cs0"],
                    "ud_crit_vte": curve["ud_crit_vte"],
                    "vph_crit_cs0": curve["vph_crit_cs0"],
                    "beta_e_max_stab": float(bmax),
                    "beta_e_min_stag_3d_nom": b3,
                    "ud_at_bmin_stag_3d_vte": info3.get("ud_vte"),
                    "theta_cut_at_bmin_stag_3d_deg": info3.get("theta_cut_deg"),
                    "cos_obl_at_bmin_stag_3d": info3.get("cos_obl_3d"),
                    "vph_3d_at_bmin_stag_cs0": info3.get("vph_cs0"),
                    "beta_e_min_stag_1d_nom": b1,
                    "ud_at_bmin_stag_1d_vte": info1.get("ud_vte"),
                    "vph_1d_at_bmin_stag_cs0": info1.get("vph_cs0"),
                    "beta_e_min_stag_sens_range": [blo, bhi],
                    "ud_at_bmin_stag_sens_hi_vte": infohi.get("ud_vte"),
                    "vph_3d_at_bmin_stag_sens_hi_cs0": infohi.get("vph_cs0"),
                    "window_open_stagnation_3d": bool(b3 is not None and bmax > b3),
                    "window_open_stagnation_1d": bool(b1 is not None and bmax > b1),
                    "window_open_stagnation_sens_hi": bool(bhi is not None and bmax > bhi),
                    "beta_e_min_conv_3d_nom": bc3,
                    "ud_at_bmin_conv_3d_vte": infoc3.get("ud_vte"),
                    "vph_3d_at_bmin_conv_cs0": infoc3.get("vph_cs0"),
                    "beta_e_min_conv_1d_nom": bc1,
                    "ud_at_bmin_conv_1d_vte": infoc1.get("ud_vte"),
                    "vph_1d_at_bmin_conv_cs0": infoc1.get("vph_cs0"),
                    "window_open_convective": bool(bc3 is not None and bmax > bc3),
                })
                if delta_de == 2.0 or bhi is None:
                    bhi_s = f"{bhi:5.1f}" if bhi is not None else "CLOSED"
                    print(f"  {sp_label:15s} th={theta:.2f} d={delta_de:.0f}de | bmax={bmax:7.1f} | "
                          f"3D={b3:5.1f} (ud={info3['ud_vte']:.3f}, cut={info3['theta_cut_deg']:4.1f}, v3={info3['vph_cs0']:.3f}) | "
                          f"1D={b1:5.1f} (ud={info1['ud_vte']:.3f}, v1={info1['vph_cs0']:.3f}) | "
                          f"sens=[{blo:4.1f}, {bhi_s}] | conv3D={bc3:.4f} (ud={infoc3['ud_vte']:.2f})", flush=True)
    out["high_beta_windows"] = windows

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "part2_regime_map.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    compute_regime_map()
