#!/usr/bin/env python3
"""
Extended MTT-Kaye-Linden-Cenedese analytical model for two merging
volumetrically heated turbulent plumes (PC-009257, Phase 1).

Uses TRUE integral fluxes (including pi):
  Q = int w dA,  M = int w^2 dA,  F = int w b dA,  C_f = int w c dA = const.
Characteristic scales:
  r_m = Q / sqrt(pi * M),  w_m = M / Q,  b_m = F / (theta_m * Q),  c_m = C_f / (theta_c * Q).

Exact limits verified:
  1. G_h -> 0: reproduces dry pure plume (r_m = 6/5 alpha z), Kaye-Linden merger
     scaling, and far-field dilution ratio Q_pair / (2 Q_iso) -> 2^(-2/3) ~ 0.62996.
  2. s -> inf: reproduces 2x isolated heated plume exactly (D_Q = 1).
  3. s -> 0: reproduces single plume with doubled (Q_0, M_0, F_0, C_f0);
     in an infinite HIZ with constant alpha and q = G_h c, yields the EXACT
     power law Q ~ z^2, M ~ z^2, F ~ z^1, w_m = const, r_m = alpha z,
     Ri_vh / Ri_p = 5/4, and D_Q -> 2^(-3/4) ~ 0.59460 (< 2^(-2/3)).
  4. Fixed-per-plume heating (dF/dz = g_0(z)): D_Q -> 2^(-2/3) identically.

Also explores diabatic entrainment closures alpha(Gamma, H) motivated by
van Reeuwijk & Craske (2015) / van Reeuwijk et al. (2016, arXiv:1603.09078)
and Narasimha et al. (2011) Fig. 8 (reproduced in arXiv:2102.10401):
  - 'const': constant alpha = alpha_p (pure buoyancy/residence-time effect).
  - 'pb': Priestley-Ball alpha = alpha_j + (alpha_p - alpha_j) * Gamma (capped/clipped).
  - 'H_suppress': alpha = alpha_pb * exp(-kappa_H * H), H = (r_m/F) dF/dz (non-dim heating rate).
  - 'c_suppress': alpha = alpha_pb * exp(-kappa_c * G_h * c_m / (w_m^3 / r_m^2)? -> G_h*c_m*r_m^2/w_m^3 or raw c_m).
  - 'bn_nonmono': initial Gamma-boost then exponential shutdown at large local heating number.

Note: diabatic alpha closures are phenomenological hypotheses to be tested and
calibrated directly against the 3D Boussinesq LES (Phase 2).
"""
import json
import math
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def chi_hiz(z, z1, z2, delta=0.5):
    """Smooth top-hat Heat Injection Zone indicator matching the 3D LES."""
    if z2 <= z1:
        return 0.0
    if z2 > 1e6:  # infinite HIZ above z1
        return 0.5 * (1.0 + math.tanh((z - z1) / delta))
    return 0.5 * (math.tanh((z - z1) / delta) - math.tanh((z - z2) / delta))


def perimeter_shielding(xc, A):
    """
    Exact ratio P_out / P_2(A) for union of two equal circles of area A
    with center separation 2*xc.
    Returns (S_P, R_circle, psi = xc / R_circle).
      - Separate (xc >= sqrt(A / (2*pi))): S_P = 1.0
      - Coincident (xc = 0):               S_P = 1 / sqrt(2)
    """
    if A <= 0.0:
        return 1.0, 0.0, 1.0
    r_sep = math.sqrt(A / (2.0 * math.pi))
    if xc >= r_sep:
        return 1.0, r_sep, xc / r_sep
    if xc <= 1e-12 * r_sep:
        r_mrg = math.sqrt(A / math.pi)
        return 1.0 / math.sqrt(2.0), r_mrg, 0.0

    # Solve 2 * R^2 * (pi - arccos(xc/R) + (xc/R)*sqrt(1 - (xc/R)^2)) = A
    # Put psi = xc / R in (0, 1), so R = xc / psi, equation becomes:
    # f(psi) = 2 * xc^2 * (pi - arccos(psi) + psi*sqrt(1-psi^2)) / psi^2 - A = 0
    def residual(psi):
        return 2.0 * (xc * xc) * (
            math.pi - math.acos(psi) + psi * math.sqrt(max(0.0, 1.0 - psi * psi))
        ) / (psi * psi) - A

    # At R = sqrt(A/pi), psi_lo = xc/R >= 0 gives A_union >= A (since area of union >= area of 1 circle).
    # At R = xc (psi = 1), A_union = 2*pi*xc^2 < A (since xc < r_sep).
    psi_lo = xc / math.sqrt(A / math.pi)
    if psi_lo <= 1e-12:
        r_mrg = math.sqrt(A / math.pi)
        return 1.0 / math.sqrt(2.0), r_mrg, 0.0
    if abs(residual(psi_lo)) <= 1e-15 * A:
        psi = psi_lo
    else:
        psi = brentq(residual, psi_lo, 1.0, xtol=1e-13, rtol=1e-13)
    R = xc / psi
    S_P = (1.0 - math.acos(psi) / math.pi) * (R / r_sep)
    return S_P, R, psi


def alpha_model(mode, alpha_p, alpha_j, Ri, H_loc, q_ratio, G_h, chi, c_m, w_m, r_m,
                theta_m=1.0, beta_g=1.0, kappa_H=1.0, kappa_c=0.5, gamma_H=1.0):
    """Entrainment coefficient closure alpha(z)."""
    Ri_p = (8.0 / 5.0) * math.sqrt(math.pi) * alpha_p * beta_g / theta_m
    Gamma = max(0.0, Ri / Ri_p) if Ri_p > 0 else 1.0

    if mode == "const":
        return alpha_p
    if mode == "pb":
        # Priestley-Ball (van Reeuwijk et al. 2016 Eq. 12), capped so alpha stays physical
        return max(0.0, min(2.0 * alpha_p, alpha_j + (alpha_p - alpha_j) * Gamma))
    if mode == "H_suppress":
        # Non-monotone boost via Priestley-Ball Gamma, suppressed by H_loc = (r_m/F)*dF/dz
        a_pb = max(alpha_j, min(1.5 * alpha_p, alpha_j + (alpha_p - alpha_j) * min(Gamma, 2.0)))
        return a_pb * math.exp(-kappa_H * H_loc)
    if mode == "H_const_suppress":
        # Isolate pure H_loc suppression without PB boost
        return alpha_p * math.exp(-kappa_H * H_loc)
    if mode == "q_raw_suppress":
        # Suppression tied directly to dimensional/source-scaled heating intensity G_h*chi*c_m
        # (tests hypothesis where higher c_m in merged plume enhances alpha shutdown)
        return alpha_p * math.exp(-kappa_c * G_h * chi * c_m)
    if mode == "bn_nonmono":
        # Phenomenological Bhat-Narasimha / Narasimha et al. (2011) Fig. 8 shape:
        # alpha rises for small H_loc (lazy buoyancy boost), then decays toward zero
        boost = 1.0 + 0.35 * H_loc * math.exp(-0.5 * H_loc)
        return alpha_p * boost * math.exp(-kappa_H * (H_loc ** gamma_H))
    raise ValueError(f"Unknown alpha mode: {mode}")


def solve_plume_ode(
    n_plumes=2,
    s=3.0,
    D=1.0,
    w0=1.0,
    b0=1.0,
    c0=1.0,
    G_h=0.0,
    z1=2.0,
    z2=10.0,
    delta_h=0.5,
    z_max=40.0,
    n_out=801,
    alpha_p=0.105,
    alpha_j=0.067,
    alpha_mode="const",
    deflection="lagally",
    heating_law="scalar",
    fixed_g0_per_plume=0.0,
    theta_m=1.0,
    theta_c=1.0,
    beta_g=1.0,
    kappa_H=1.0,
    kappa_c=0.5,
    gamma_H=1.5,
):
    """
    Integrate unified single- or twin-plume MTT-KL-CL ODE from z=0 to z_max.
    State vector: [Q, M, F, xc, P_x] where P_x = M * dx_c/dz (for Lagally deflection).
    """
    r0 = 0.5 * D
    A0_1 = math.pi * r0 * r0
    Q0 = n_plumes * A0_1 * w0
    M0 = n_plumes * A0_1 * w0 * w0
    F0 = n_plumes * A0_1 * w0 * b0
    Cf0 = n_plumes * A0_1 * w0 * c0
    xc0 = 0.0 if n_plumes == 1 else 0.5 * s

    def rhs(z, y):
        Q, M, F, xc, Px = y
        Q = max(Q, 1e-12)
        M = max(M, 1e-12)
        F = max(F, 1e-12)
        xc_pos = max(0.0, xc)

        A = Q * Q / M
        r_eff = math.sqrt(A / math.pi)
        w_m = M / Q
        b_m = F / (theta_m * Q)
        c_m = Cf0 / (theta_c * Q)
        Ri = F * Q * Q / (theta_m * (M ** 2.5))

        chi = chi_hiz(z, z1, z2, delta_h)
        if heating_law == "scalar":
            dFdz = G_h * chi * Cf0 * Q / (theta_c * M)
        elif heating_law == "fixed":
            dFdz = n_plumes * fixed_g0_per_plume * chi
        elif heating_law == "power":
            # General q = G_h * chi * c^gamma_p; stored via fixed_g0_per_plume if needed
            gamma_p = fixed_g0_per_plume
            dFdz = G_h * chi * A * (c_m ** gamma_p)
        else:
            raise ValueError(f"Unknown heating_law: {heating_law}")

        if n_plumes == 1 or xc_pos <= 0.0:
            S_P = 1.0 / math.sqrt(2.0)
            R_c = r_eff
            psi = 0.0
            r_1 = r_eff
        else:
            S_P, R_c, psi = perimeter_shielding(xc_pos, A)
            r_1 = math.sqrt(0.5 * A / math.pi) if S_P >= 1.0 - 1e-12 else R_c

        # Intensive single-plume-equivalent Richardson number:
        # separate (S_P=1): Ri_1 = Ri_tot / sqrt(2); merged (S_P=1/sqrt(2)): Ri_tot.
        Ri_eff = Ri / (math.sqrt(2.0) * S_P) if n_plumes == 2 else Ri

        # Intensive dimensionless heating parameter H = (r_1 / F) * dF/dz
        # Invariant under n_plumes=1 vs 2 at s->inf because F and dF/dz both double.
        H_loc = (r_1 / F) * dFdz

        alpha = alpha_model(
            alpha_mode, alpha_p, alpha_j, Ri_eff, H_loc, dFdz, G_h, chi, c_m, w_m, r_1,
            theta_m=theta_m, beta_g=beta_g, kappa_H=kappa_H, kappa_c=kappa_c, gamma_H=gamma_H,
        )

        # Total volume flux equation:
        # For n_plumes == 1: dQ/dz = 2*sqrt(pi)*alpha*M^(1/2)
        # For n_plumes == 2: dQ/dz = 2*sqrt(2*pi)*S_P*alpha*M^(1/2)
        # Note S_P(xc=0) = 1/sqrt(2), so n_plumes=2 at xc=0 equals n_plumes=1 identically!
        if n_plumes == 1:
            dQdz = 2.0 * math.sqrt(math.pi) * alpha * math.sqrt(M)
        else:
            dQdz = 2.0 * math.sqrt(2.0 * math.pi) * S_P * alpha * math.sqrt(M)

        dMdz = F * Q / (theta_m * beta_g * M)

        if n_plumes == 1 or xc_pos <= 0.0:
            dxcdz = 0.0
            dPxdz = 0.0
        else:
            E1 = 0.5 * dQdz
            # Gaussian-convolved finite-core mutual attraction:
            # exact limit -> -E1^2 / (4*pi*xc) for xc >> r_1, smooth -> 0 as xc -> 0
            r_core = max(r_1, 1e-6)
            core_fac = 1.0 - math.exp(-4.0 * xc_pos * xc_pos / (r_core * r_core))
            if deflection == "lagally":
                dxcdz = Px / M
                # M1 = M/2, so d(M1 * dx_c/dz)/dz = -E1^2/(4*pi*xc) * core_fac
                # Multiply by 2 for total M: d(M * dx_c/dz)/dz = -E1^2/(2*pi*xc) * core_fac
                dPxdz = -(E1 * E1) / (2.0 * math.pi * xc_pos) * core_fac
            elif deflection == "kinematic":
                # KL04 kinematic centerline slope: dx_c/dz = u_amb / w_m
                dxcdz = -E1 / (4.0 * math.pi * xc_pos * w_m) * core_fac
                dPxdz = 0.0
            elif deflection == "none":
                dxcdz = 0.0
                dPxdz = 0.0
            else:
                raise ValueError(f"Unknown deflection: {deflection}")

            if xc <= 0.0 and dxcdz < 0.0:
                dxcdz = 0.0
                dPxdz = 0.0

        return [dQdz, dMdz, dFdz, dxcdz, dPxdz]

    z_eval = np.linspace(0.0, z_max, n_out)
    max_h = 0.05 if z_max <= 100.0 else 0.5
    sol = solve_ivp(
        rhs, (0.0, z_max), [Q0, M0, F0, xc0, 0.0],
        method="RK45", t_eval=z_eval, rtol=1e-9, atol=1e-11, max_step=max_h
    )
    if not sol.success:
        raise RuntimeError(f"ODE failed: {sol.message}")

    Q, M, F, xc, Px = sol.y
    xc = np.maximum(0.0, xc)
    A = Q * Q / M
    w_m = M / Q
    b_m = F / (theta_m * Q)
    c_m = Cf0 / (theta_c * Q)
    r_eff = np.sqrt(A / math.pi)
    Ri = F * Q * Q / (theta_m * (M ** 2.5))

    S_P = np.zeros_like(z_eval)
    R_c = np.zeros_like(z_eval)
    psi = np.zeros_like(z_eval)
    alpha_arr = np.zeros_like(z_eval)
    dQdz_arr = np.zeros_like(z_eval)
    dFdz_arr = np.zeros_like(z_eval)
    H_arr = np.zeros_like(z_eval)

    for i, z in enumerate(z_eval):
        chi = chi_hiz(z, z1, z2, delta_h)
        if heating_law == "scalar":
            dFdz = G_h * chi * Cf0 * Q[i] / (theta_c * M[i])
        elif heating_law == "fixed":
            dFdz = n_plumes * fixed_g0_per_plume * chi
        else:
            dFdz = G_h * chi * A[i] * (c_m[i] ** fixed_g0_per_plume)
        if n_plumes == 1 or xc[i] <= 0.0:
            sp, rc, ps = 1.0 / math.sqrt(2.0), r_eff[i], 0.0
            r1 = r_eff[i]
        else:
            sp, rc, ps = perimeter_shielding(xc[i], A[i])
            r1 = math.sqrt(0.5 * A[i] / math.pi) if sp >= 1.0 - 1e-12 else rc
        hl = (r1 / F[i]) * dFdz
        ri_eff = Ri[i] / (math.sqrt(2.0) * sp) if n_plumes == 2 else Ri[i]
        al = alpha_model(
            alpha_mode, alpha_p, alpha_j, ri_eff, hl, dFdz, G_h, chi, c_m[i], w_m[i], r1,
            theta_m=theta_m, beta_g=beta_g, kappa_H=kappa_H, kappa_c=kappa_c, gamma_H=gamma_H,
        )
        S_P[i], R_c[i], psi[i], alpha_arr[i], H_arr[i], dFdz_arr[i] = sp, rc, ps, al, hl, dFdz
        if n_plumes == 1:
            dQdz_arr[i] = 2.0 * math.sqrt(math.pi) * al * math.sqrt(M[i])
        else:
            dQdz_arr[i] = 2.0 * math.sqrt(2.0 * math.pi) * sp * al * math.sqrt(M[i])

    # Determine touching height z_t (psi = 1) and merger height z_m (single peak: xc = R_c / 2)
    z_t = None
    z_m = None
    if n_plumes == 2:
        for i in range(1, len(z_eval)):
            if z_t is None and psi[i] <= 1.0 and psi[i - 1] > 1.0:
                frac = (psi[i - 1] - 1.0) / (psi[i - 1] - psi[i])
                z_t = float(z_eval[i - 1] + frac * (z_eval[i] - z_eval[i - 1]))
            if z_m is None and psi[i] <= 0.5 and psi[i - 1] > 0.5:
                frac = (psi[i - 1] - 0.5) / (psi[i - 1] - psi[i])
                z_m = float(z_eval[i - 1] + frac * (z_eval[i] - z_eval[i - 1]))

    alpha_Q = dQdz_arr / (2.0 * math.sqrt(math.pi) * np.sqrt(M))
    alpha_eff = alpha_Q / math.sqrt(2.0)

    # Peak centerline scalar for two superposed Gaussians of width r1
    # c(x, 0) = (Cf0 / (2*theta_c*Q)) * 2 * (exp(-2(x-xc)^2/r1^2) + exp(-2(x+xc)^2/r1^2))
    # For single isolated plume: c_max_iso = 2 * Cf_iso / (theta_c * Q_iso)
    # Wait: normalize properly so at s->inf c_max_pair == c_max_iso, at s=0 c_max_pair == 2^(2/3)*c_max_iso (dry)!
    r_g = np.where(psi > 0.0, R_c, r_eff)
    # Two equal Gaussians centered at +-xc sharing total scalar flux Cf0:
    # peak occurs at x=0 if xc <= r_g/2, else solve for off-axis peak numerically
    c_peak = np.zeros_like(z_eval)
    for i in range(len(z_eval)):
        if n_plumes == 1 or xc[i] <= 1e-12:
            c_peak[i] = 2.0 * c_m[i]
        else:
            amp = 2.0 * Cf0 / (theta_c * math.pi * r_g[i] ** 2 * w_m[i]) * 0.5
            # Evaluate at 0 and xc (exact peak for well-separated; very close at intermediate)
            xs = np.linspace(0.0, max(xc[i], 1e-6), 41)
            val = amp * (
                np.exp(-2.0 * (xs - xc[i]) ** 2 / r_g[i] ** 2)
                + np.exp(-2.0 * (xs + xc[i]) ** 2 / r_g[i] ** 2)
            )
            c_peak[i] = float(np.max(val))

    return {
        "z": z_eval,
        "Q": Q,
        "M": M,
        "F": F,
        "xc": xc,
        "w_m": w_m,
        "b_m": b_m,
        "c_m": c_m,
        "c_peak": c_peak,
        "r_eff": r_eff,
        "R_c": R_c,
        "psi": psi,
        "S_P": S_P,
        "Ri": Ri,
        "H": H_arr,
        "alpha": alpha_arr,
        "alpha_Q": alpha_Q,
        "alpha_eff": alpha_eff,
        "dQdz": dQdz_arr,
        "dFdz": dFdz_arr,
        "z_t": z_t,
        "z_m": z_m,
        "Cf0": Cf0,
    }


def run_verification():
    print("=== 1. EXACT LIMITING CASES VERIFICATION ===")
    # Pure plume source conditions (Gamma_0 = 1 -> zero virtual origin adjustment)
    alpha_p = 0.105
    D = 1.0
    r0 = 0.5 * D
    w0 = 1.0
    # Pure plume Ri_p = 8/5 * sqrt(pi) * alpha_p; F0*Q0^2/M0^(5/2) = b0*r0*sqrt(pi)/w0^2 = Ri_p
    Ri_p = 1.6 * math.sqrt(math.pi) * alpha_p
    b0_pure = Ri_p * (w0 * w0) / (math.sqrt(math.pi) * r0)

    # Limit 1: G_h -> 0, dry pure plume slope r_m = 6/5 alpha z
    iso_dry = solve_plume_ode(n_plumes=1, b0=b0_pure, G_h=0.0, z_max=200.0, n_out=2001, alpha_p=alpha_p)
    z = iso_dry["z"]
    sl_r = (iso_dry["r_eff"][-1] - iso_dry["r_eff"][-200]) / (z[-1] - z[-200])
    print(f"[Limit 1a] Dry iso dr_m/dz = {sl_r:.6f} vs exact 6/5*alpha = {1.2*alpha_p:.6f}")

    # Limit 1b: Dry merger scaling vs Kaye & Linden (2004)
    for defl in ["lagally", "kinematic"]:
        zms = []
        for s in [2.0, 3.0, 4.0, 6.0]:
            p = solve_plume_ode(n_plumes=2, s=s, b0=b0_pure, G_h=0.0, z_max=100.0, n_out=2001,
                                alpha_p=alpha_p, deflection=defl)
            zms.append((s, p["z_m"], p["z_m"] / s, alpha_p * p["z_m"] / s))
        print(f"[Limit 1b] Dry KL04 ({defl}): " + ", ".join([f"s={s}: zm/s={r:.3f} (xi={xi:.3f})" for s, _, r, xi in zms]))

    # Limit 1c: Dry far-field dilution ratio -> 2^(-2/3)
    p_dry = solve_plume_ode(n_plumes=2, s=3.0, b0=b0_pure, G_h=0.0, z_max=2000.0, n_out=2001, alpha_p=alpha_p)
    i_dry = solve_plume_ode(n_plumes=1, b0=b0_pure, G_h=0.0, z_max=2000.0, n_out=2001, alpha_p=alpha_p)
    DQ_dry = p_dry["Q"][-1] / (2.0 * i_dry["Q"][-1])
    cp_dry = p_dry["c_peak"][-1] / i_dry["c_peak"][-1]
    print(f"[Limit 1c] Dry s=3 at z=2000: D_Q = {DQ_dry:.6f} vs 2^(-2/3) = {2**(-2/3):.6f}; "
          f"c_peak_ratio = {cp_dry:.5f} vs 2^(2/3) = {2**(2/3):.5f}")

    # Limit 2: s -> inf reproduces 2x isolated heated plume identically
    i_ht = solve_plume_ode(n_plumes=1, b0=b0_pure, G_h=2.0, z1=2.0, z2=10.0, z_max=60.0, n_out=1201,
                           alpha_p=alpha_p, alpha_mode="H_suppress")
    p_far = solve_plume_ode(n_plumes=2, s=1e6, b0=b0_pure, G_h=2.0, z1=2.0, z2=10.0, z_max=60.0, n_out=1201,
                            alpha_p=alpha_p, alpha_mode="H_suppress")
    err_far = np.max(np.abs(p_far["Q"] / (2.0 * i_ht["Q"]) - 1.0))
    err_F_far = np.max(np.abs(p_far["F"] / (2.0 * i_ht["F"]) - 1.0))
    print(f"[Limit 2]  s=1e6 heated: max |D_Q - 1| = {err_far:.3e}, max |F/(2F_iso) - 1| = {err_F_far:.3e}")

    # Limit 3: s -> 0 reproduces single plume of doubled buoyancy flux (F0, Cf0, Q0, M0)
    p_zero = solve_plume_ode(n_plumes=2, s=0.0, b0=b0_pure, G_h=2.0, z1=2.0, z2=10.0, z_max=60.0, n_out=1201,
                             alpha_p=alpha_p, alpha_mode="H_suppress")
    i_dbl = solve_plume_ode(n_plumes=1, D=math.sqrt(2.0) * D, b0=b0_pure, G_h=2.0, z1=2.0, z2=10.0,
                            z_max=60.0, n_out=1201, alpha_p=alpha_p, alpha_mode="H_suppress")
    err_zero = np.max(np.abs(p_zero["Q"] / i_dbl["Q"] - 1.0))
    print(f"[Limit 3a] s=0 pair vs single sqrt(2)*D plume: max |Q_pair/Q_dbl - 1| = {err_zero:.3e}")

    # Limit 3b: Infinite HIZ with constant alpha and q = G_h * c -> exact power law & 2^(-3/4)!
    G_inf = 1.5
    i_inf = solve_plume_ode(n_plumes=1, b0=b0_pure, G_h=G_inf, z1=0.1, z2=1e9, delta_h=0.05,
                            z_max=500.0, n_out=2001, alpha_p=alpha_p, alpha_mode="const")
    p_inf = solve_plume_ode(n_plumes=2, s=3.0, b0=b0_pure, G_h=G_inf, z1=0.1, z2=1e9, delta_h=0.05,
                            z_max=500.0, n_out=2001, alpha_p=alpha_p, alpha_mode="const")
    Cf0_1 = i_inf["Cf0"]
    cQ_exact = (2.0 ** -0.25) * (math.pi ** 0.75) * (alpha_p ** 1.5) * ((G_inf * Cf0_1) ** 0.25)
    cM_exact = alpha_p * math.sqrt(math.pi * G_inf * Cf0_1 / 2.0)
    cF_exact = (2.0 ** 0.25) * (math.pi ** 0.25) * (alpha_p ** 0.5) * ((G_inf * Cf0_1) ** 0.75)
    idx1, idx2 = 1600, 2000
    zz = i_inf["z"]
    p_Q = math.log(i_inf["Q"][idx2] / i_inf["Q"][idx1]) / math.log(zz[idx2] / zz[idx1])
    p_M = math.log(i_inf["M"][idx2] / i_inf["M"][idx1]) / math.log(zz[idx2] / zz[idx1])
    p_F = math.log(i_inf["F"][idx2] / i_inf["F"][idx1]) / math.log(zz[idx2] / zz[idx1])
    DQ_inf = p_inf["Q"][-1] / (2.0 * i_inf["Q"][-1])
    DF_inf = p_inf["F"][-1] / (2.0 * i_inf["F"][-1])
    Ri_vh_ratio = i_inf["Ri"][-1] / (1.6 * math.sqrt(math.pi) * alpha_p)
    print(f"[Limit 3b] Infinite HIZ (q=G_h*c, const alpha):")
    print(f"           exponents: p_Q={p_Q:.5f} (2.0), p_M={p_M:.5f} (2.0), p_F={p_F:.5f} (1.0)")
    print(f"           prefactors at z=500: Q/z^2={i_inf['Q'][-1]/zz[-1]**2:.5f} ({cQ_exact:.5f}), "
          f"M/z^2={i_inf['M'][-1]/zz[-1]**2:.5f} ({cM_exact:.5f}), "
          f"F/z={i_inf['F'][-1]/zz[-1]:.5f} ({cF_exact:.5f})")
    print(f"           Ri_vh/Ri_p = {Ri_vh_ratio:.5f} (exact 5/4 = 1.25000)")
    print(f"           s=3 at z=500: D_Q = {DQ_inf:.6f} vs 2^(-3/4) = {2**(-0.75):.6f}; "
          f"F/(2F_iso) = {DF_inf:.6f} vs 2^(-1/4) = {2**(-0.25):.6f}")

    # Limit 3c: Infinite HIZ with FIXED per-plume heating -> D_Q -> 2^(-2/3)!
    i_fix = solve_plume_ode(n_plumes=1, b0=b0_pure, heating_law="fixed", fixed_g0_per_plume=0.5,
                            z1=0.1, z2=1e9, delta_h=0.05, z_max=500.0, n_out=2001, alpha_p=alpha_p)
    p_fix = solve_plume_ode(n_plumes=2, s=3.0, b0=b0_pure, heating_law="fixed", fixed_g0_per_plume=0.5,
                            z1=0.1, z2=1e9, delta_h=0.05, z_max=500.0, n_out=2001, alpha_p=alpha_p)
    print(f"[Limit 3c] Infinite HIZ (fixed-per-plume): D_Q = {p_fix['Q'][-1]/(2*i_fix['Q'][-1]):.6f} "
          f"vs 2^(-2/3) = {2**(-2/3):.6f}; F/(2F_iso) = {p_fix['F'][-1]/(2*i_fix['F'][-1]):.6f} (1.0)")

    # Limit 3d: Infinite HIZ merger height scaling xi_vh = alpha * z_m / s
    for defl in ["lagally", "kinematic"]:
        p_vh_m = solve_plume_ode(n_plumes=2, s=10.0, b0=b0_pure, G_h=G_inf, z1=0.05, z2=1e9, delta_h=0.02,
                                 z_max=200.0, n_out=4001, alpha_p=alpha_p, deflection=defl)
        p_dr_m = solve_plume_ode(n_plumes=2, s=10.0, b0=b0_pure, G_h=0.0,
                                 z_max=200.0, n_out=4001, alpha_p=alpha_p, deflection=defl)
        print(f"[Limit 3d] Merger delay ({defl}, const alpha, s=10): "
              f"xi_dry={alpha_p*p_dr_m['z_m']/10:.4f}, xi_vh={alpha_p*p_vh_m['z_m']/10:.4f}, "
              f"ratio={p_vh_m['z_m']/p_dr_m['z_m']:.4f}")
    return b0_pure, alpha_p


def run_sweeps(b0_pure, alpha_p):
    print("\n=== 2. THREE-REGIME SWEEP (s=3, Ri_0=0.5, z_dry_m ~ 16.5) ===")
    # Use LES-matched inlet: Ri_0 = b0*D/w0^2 = 0.5 -> b0 = 0.5
    b0 = 0.5
    s_ref = 3.0
    regimes = [
        ("Dry (G_h=0)", 0.0, 2.0, 10.0),
        ("Below-merger (z1=2,z2=10)", 1.5, 2.0, 10.0),
        ("Below-merger strong (G_h=3)", 3.0, 2.0, 10.0),
        ("During-contact (z1=10,z2=18)", 1.5, 10.0, 18.0),
        ("Above-merger (z1=20,z2=28)", 1.5, 20.0, 28.0),
        ("Sustained HIZ (z1=2,z2=inf)", 1.5, 2.0, 1e9),
    ]
    results = {"verification_note": "ODE sweep for PC-009257 Phase 1", "regimes": {}}

    for mode in ["const", "H_const_suppress", "bn_nonmono", "q_raw_suppress"]:
        print(f"\n--- Alpha closure: {mode} ---")
        print(f"{'Regime':30s} | {'F2/F0':>6s} | {'z_t':>6s} | {'z_m':>6s} | {'zm/dry':>6s} | "
              f"{'DQ(16)':>7s} | {'DQ(32)':>7s} | {'DQ(80)':>7s} | {'F/(2Fi)':>7s} | {'cp/cpi':>7s}")
        dry_zm = None
        results["regimes"][mode] = []
        for name, Gh, z1, z2 in regimes:
            iso = solve_plume_ode(n_plumes=1, b0=b0, G_h=Gh, z1=z1, z2=z2, z_max=80.0, n_out=1601,
                                  alpha_p=alpha_p, alpha_mode=mode, kappa_H=0.8, kappa_c=1.0, gamma_H=1.5)
            pair = solve_plume_ode(n_plumes=2, s=s_ref, b0=b0, G_h=Gh, z1=z1, z2=z2, z_max=80.0, n_out=1601,
                                   alpha_p=alpha_p, alpha_mode=mode, kappa_H=0.8, kappa_c=1.0, gamma_H=1.5)
            if Gh == 0.0:
                dry_zm = pair["z_m"]
            z = iso["z"]
            i16 = int(np.argmin(np.abs(z - 16.0)))
            i32 = int(np.argmin(np.abs(z - 32.0)))
            i80 = len(z) - 1
            iz2 = int(np.argmin(np.abs(z - min(z2, 18.0))))
            F2_F0 = iso["F"][iz2] / iso["F"][0]
            DQ16 = pair["Q"][i16] / (2.0 * iso["Q"][i16])
            DQ32 = pair["Q"][i32] / (2.0 * iso["Q"][i32])
            DQ80 = pair["Q"][i80] / (2.0 * iso["Q"][i80])
            Frat = pair["F"][i80] / (2.0 * iso["F"][i80])
            cprat = pair["c_peak"][i80] / iso["c_peak"][i80]
            zm_str = f"{pair['z_m']:6.2f}" if pair["z_m"] is not None else "   >80"
            zt_str = f"{pair['z_t']:6.2f}" if pair["z_t"] is not None else "   >80"
            zm_rel = f"{pair['z_m']/dry_zm:6.3f}" if (pair["z_m"] is not None and dry_zm) else "   n/a"
            print(f"{name:30s} | {F2_F0:6.2f} | {zt_str} | {zm_str} | {zm_rel} | "
                  f"{DQ16:7.4f} | {DQ32:7.4f} | {DQ80:7.4f} | {Frat:7.4f} | {cprat:7.4f}")
            results["regimes"][mode].append({
                "name": name, "G_h": Gh, "z1": z1, "z2": min(z2, 1e9),
                "F2_over_F0": float(F2_F0), "z_t": pair["z_t"], "z_m": pair["z_m"],
                "zm_over_dry": float(pair["z_m"] / dry_zm) if (pair["z_m"] and dry_zm) else None,
                "DQ_16": float(DQ16), "DQ_32": float(DQ32), "DQ_80": float(DQ80),
                "F_pair_over_2F_iso_80": float(Frat), "c_peak_ratio_80": float(cprat),
            })

    # Fixed-per-plume control matched to F(z2)/F0 of scalar-proportional G_h=1.5 case (const alpha)
    print("\n=== 3. SCALAR-PROPORTIONAL vs FIXED-PER-PLUME CONTROL (LES HIZ z1=2..10, z_max=18 & 80) ===")
    iso_sc = solve_plume_ode(n_plumes=1, b0=b0, G_h=1.5, z1=2.0, z2=10.0, z_max=80.0, n_out=1601,
                             alpha_p=alpha_p, alpha_mode="const")
    dF_target = iso_sc["F"][int(np.argmin(np.abs(iso_sc["z"] - 12.0)))] - iso_sc["F"][0]
    g0_match = dF_target / (10.0 - 2.0)  # integral of chi_hiz over [0, 12] ~ z2 - z1 = 8
    iso_fx = solve_plume_ode(n_plumes=1, b0=b0, heating_law="fixed", fixed_g0_per_plume=g0_match,
                             z1=2.0, z2=10.0, z_max=80.0, n_out=1601, alpha_p=alpha_p, alpha_mode="const")
    for s in [2.0, 3.0, 4.0]:
        p_dry = solve_plume_ode(n_plumes=2, s=s, b0=b0, G_h=0.0, z_max=80.0, n_out=1601, alpha_p=alpha_p)
        i_dry = solve_plume_ode(n_plumes=1, b0=b0, G_h=0.0, z_max=80.0, n_out=1601, alpha_p=alpha_p)
        p_sc = solve_plume_ode(n_plumes=2, s=s, b0=b0, G_h=1.5, z1=2.0, z2=10.0, z_max=80.0, n_out=1601, alpha_p=alpha_p)
        p_fx = solve_plume_ode(n_plumes=2, s=s, b0=b0, heating_law="fixed", fixed_g0_per_plume=g0_match,
                               z1=2.0, z2=10.0, z_max=80.0, n_out=1601, alpha_p=alpha_p)
        i16 = int(np.argmin(np.abs(iso_sc["z"] - 16.0)))
        print(f"s={s:.1f}: dry z_m={p_dry['z_m']:.2f} DQ(16)={p_dry['Q'][i16]/(2*i_dry['Q'][i16]):.4f} DQ(80)={p_dry['Q'][-1]/(2*i_dry['Q'][-1]):.4f} | "
              f"scalar z_m={p_sc['z_m']:.2f} DQ(16)={p_sc['Q'][i16]/(2*iso_sc['Q'][i16]):.4f} DQ(80)={p_sc['Q'][-1]/(2*iso_sc['Q'][-1]):.4f} F/(2Fi)={p_sc['F'][-1]/(2*iso_sc['F'][-1]):.4f} | "
              f"fixed z_m={p_fx['z_m']:.2f} DQ(16)={p_fx['Q'][i16]/(2*iso_fx['Q'][i16]):.4f} DQ(80)={p_fx['Q'][-1]/(2*iso_fx['Q'][-1]):.4f}")

    out_json = os.path.join("outputs", "phase1_analytical_results.json") if os.path.isdir("outputs") else os.path.join(os.path.dirname(os.path.abspath(__file__)), "phase1_analytical_results.json")
    os.makedirs(os.path.dirname(out_json), exist_ok=True)
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_json}")


if __name__ == "__main__":
    b0_p, ap = run_verification()
    run_sweeps(b0_p, ap)
