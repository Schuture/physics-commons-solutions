#!/usr/bin/env python3
"""
Part 2 (Test ii): Zero-free-polymer-parameter DR(Re, c, Mw) magnitude comparison.

Compares mechanistic wall-bounded closures from onset through intermediate DR
to Virk's MDR using ONLY independently measured GPC + rheometer polymer parameters
(zero per-concentration or per-Mw fitting of tau_p or c):

  1. Model E-Flory / E-FENE (Zero-free-parameter wall-adapted Tabor-de Gennes /
     Sreenivasan-White elastic-energy balance): E_el^+(y^+) = k^+(y^+) sets y_el^+.
  2. Model E-Flory-Opt (Diagnostic: elastic-energy balance with ONE globally optimized
     energy prefactor C_el across all PEO data — tests whether structural c-scaling
     error persists even when the order-of-magnitude prefactor is tuned!).
  3. Model LPB-Uniaxial & Lumley-Uniaxial (Zero-free-parameter steady uniaxial FENE-P).
  4. Model LPB-Turb (Finite-residence-time turbulent FENE-P effective-viscosity closure
     from Part 3 with the single Dallas-2010 DNS eddy-coupling constant C_Y_TURB,
     ZERO ViEDRA polymer tuning!).

Evaluated on all GPC-matched PEO (25, 50, 100, 200 wppm) and PAAm (50, 100 wppm)
steady-state pipe-flow points (N = 500), with limiting-case verification and
quadrature convergence checks (n_quad = 200 -> 400 -> 800).
"""
import json
import os
import numpy as np
from part3_wall_normal_balance import solve_fenep_turb_vec, C_Y_TURB, A_Y_SAT

DATA_DIR = "submission/PC-007482/data"

# Fixed universal Newtonian & Virk wall-law constants (calibrated to Newtonian Prandtl-Karman only)
KAPPA_K = 0.400
A_VD = 29.5              # Matches exact Newtonian Prandtl-Karman f_F at Re=1e5 to <0.3%
KAPPA_V = 1.0 / 11.7     # Virk MDR slope (1/kappa_V = 11.7)
Y_N = 11.6               # Viscous sublayer / log-law intersection
DELTA_LPB = 5.85         # Procaccia-Lvov-Benzi RMP 2008 viscous scale (2*delta^+ = 11.7)
ZIMM_PREF = 0.422        # Good-solvent Zimm prefactor 1/zeta(3*nu)


def f_fanning_pk(Re):
    Re = np.asarray(Re, dtype=float)
    f = 0.0791 * np.maximum(Re, 3000.0) ** (-0.25)
    for _ in range(18):
        f = 1.0 / (4.0 * np.log10(np.maximum(Re * np.sqrt(f), 10.0)) - 0.4) ** 2
    return f


def f_fanning_mdr(Re):
    Re = np.asarray(Re, dtype=float)
    f = 0.58 * np.maximum(Re, 3000.0) ** (-0.58)
    for _ in range(30):
        rhs = np.maximum(19.0 * np.log10(np.maximum(Re * np.sqrt(f), 10.0)) - 32.4, 2.0)
        f = 1.0 / rhs**2
    return f


def fenep_uniaxial_stretch_vec(Wi_ext, L_max):
    """Vectorized exact steady-state FENE-P conformation in uniaxial extension (coil-stretch at Wi=1/2)."""
    wi = np.asarray(Wi_ext, dtype=float)
    scalar = (wi.ndim == 0)
    wi = np.atleast_1d(wi)
    L2 = max(float(L_max) ** 2, 10.0)
    c_kk = np.full_like(wi, 3.0)
    c_xx = np.ones_like(wi)
    c_rr = np.ones_like(wi)
    f_val = np.ones_like(wi)

    mask = wi > 1e-12
    if np.any(mask):
        w = wi[mask]
        lo = 2.0 * w + 1e-12
        hi = np.maximum(2.0 * w + 2.0, 1.0 + 2.0 * w + 3.0 / L2)
        for _ in range(30):
            ck = 1.0 / (hi - 2.0 * w) + 2.0 / (hi + w)
            need = hi * (L2 - ck) - (L2 - 3.0) <= 0.0
            if not np.any(need):
                break
            hi = np.where(need, hi * 2.0, hi)
        for _ in range(48):
            mid = 0.5 * (lo + hi)
            ck = 1.0 / (mid - 2.0 * w) + 2.0 / (mid + w)
            pos = mid * (L2 - ck) - (L2 - 3.0) > 0.0
            hi = np.where(pos, mid, hi)
            lo = np.where(pos, lo, mid)
        fs = 0.5 * (lo + hi)
        cx = 1.0 / (fs - 2.0 * w)
        cr = 1.0 / (fs + w)
        c_xx[mask], c_rr[mask], c_kk[mask], f_val[mask] = cx, cr, cx + 2.0 * cr, fs

    if scalar:
        return float(c_kk[0]), float(c_xx[0]), float(c_rr[0]), float(f_val[0])
    return c_kk, c_xx, c_rr, f_val


def tke_profile_plus(y_plus):
    y = np.asarray(y_plus, dtype=float)
    return 3.3 * (1.0 - np.exp(-y / 11.0)) ** 2 + 2.4 * (y / 14.0) ** 2 * np.exp(1.0 - (y / 14.0) ** 1.3)


def integrate_pipe_profile(Re_tau, dU_dy_func, n_quad=400):
    s = np.linspace(0.0, 1.0, n_quad)
    y_p = Re_tau * (0.04 * s + 0.96 * s**3)
    dU = dU_dy_func(y_p)
    dy = np.diff(y_p)
    U_p = np.zeros_like(y_p)
    U_p[1:] = np.cumsum(0.5 * (dU[:-1] + dU[1:]) * dy)
    integrand = U_p * (Re_tau - y_p)
    U_b = (2.0 / Re_tau**2) * np.sum(0.5 * (integrand[:-1] + integrand[1:]) * dy)
    f_F = 2.0 / max(U_b**2, 1e-12)
    Re = 2.0 * Re_tau * U_b
    return float(Re), float(f_F), float(U_b)


def newtonian_dU_dy(y_p, Re_tau):
    y = np.maximum(y_p, 1e-6)
    tau_tot = np.maximum(1.0 - y / Re_tau, 0.0)
    l_m = KAPPA_K * y * (1.0 - np.exp(-y / A_VD))
    disc = 1.0 + 4.0 * (l_m**2) * tau_tot
    return np.where(l_m > 1e-8, (-1.0 + np.sqrt(disc)) / (2.0 * np.maximum(l_m**2, 1e-16)), tau_tot)


def solve_pipe_at_Re(Re_target, model_dU_builder, n_quad=400):
    f_pk = float(f_fanning_pk(Re_target))
    rt_pk = 0.5 * Re_target * np.sqrt(f_pk / 2.0)
    lo, hi = max(40.0, 0.25 * rt_pk), 1.25 * rt_pk
    Re_lo, _, _ = integrate_pipe_profile(lo, model_dU_builder(lo), n_quad=n_quad)
    while Re_lo > Re_target and lo > 25.0:
        lo *= 0.6
        Re_lo, _, _ = integrate_pipe_profile(lo, model_dU_builder(lo), n_quad=n_quad)
    Re_hi, _, _ = integrate_pipe_profile(hi, model_dU_builder(hi), n_quad=n_quad)
    while Re_hi < Re_target:
        hi *= 1.5
        Re_hi, _, _ = integrate_pipe_profile(hi, model_dU_builder(hi), n_quad=n_quad)
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        Re_m, f_m, Ub_m = integrate_pipe_profile(mid, model_dU_builder(mid), n_quad=n_quad)
        if abs(Re_m - Re_target) / Re_target < 3e-4:
            return mid, f_m, Ub_m
        if Re_m < Re_target:
            lo = mid
        else:
            hi = mid
    mid = 0.5 * (lo + hi)
    _, f_m, Ub_m = integrate_pipe_profile(mid, model_dU_builder(mid), n_quad=n_quad)
    return mid, f_m, Ub_m


def predict_models_at_point(Re_target, tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe=0.026, n_quad=400, c_el_scale=1.0):
    def wi_w_of(rt):
        u_tau = 2.0 * rt * nu_s / D_pipe
        return tau_Z_s * (u_tau**2) / nu_s

    rt_N, f_N, _ = solve_pipe_at_Re(Re_target, lambda rt: (lambda y: newtonian_dU_dy(y, rt)), n_quad=n_quad)
    alpha_m = 1.0 / (2.0 * DELTA_LPB)

    # 1. Elastic-energy balance under BOTH local strain-rate definitions:
    #    (a) Mean-shear scaling: wi_loc(y^+) = wi_w / (1 + kappa_K * y^+)  (~ 1/y^+)
    #    (b) Kolmogorov eddy scaling (Sreenivasan-White 2000 & Part 1): wi_eta(y^+) = wi_w / sqrt(1 + kappa_K * y^+)
    def make_dU_elastic(mode="flory", strain_def="shear", c_scale=1.0):
        def builder(rt):
            wi_w = wi_w_of(rt)
            y_grid = np.geomspace(Y_N, max(rt, Y_N * 1.01), 120)
            if strain_def == "kolm":
                wi_loc = wi_w / np.sqrt(1.0 + KAPPA_K * y_grid)
            else:
                wi_loc = wi_w / (1.0 + KAPPA_K * y_grid)
            k_p = tke_profile_plus(y_grid)
            if wi_w <= 1e-9 or c_over_cstar <= 0.0:
                y_el = Y_N
            else:
                pref = c_scale * ZIMM_PREF * c_over_cstar / wi_w
                if mode == "flory":
                    lam = np.minimum(np.maximum(1.0, wi_loc / 0.5), L_max)
                    E_el = pref * (lam**2.5 - 1.0)
                else:
                    L2 = max(L_max**2, 10.0)
                    # For Kolmogorov scaling, wi_loc IS already the local Kolmogorov Wi_eta;
                    # for mean-shear scaling, buffer Kolmogorov factor is 0.41 * wi_loc.
                    wi_ext_in = wi_loc if strain_def == "kolm" else (0.41 * wi_loc)
                    ckk, _, _, _ = fenep_uniaxial_stretch_vec(wi_ext_in, L_max)
                    frac = np.minimum((ckk - 3.0) / (L2 - 3.0), 1.0 - 1e-12)
                    E_el = -0.5 * pref * (L2 - 3.0) * np.log(1.0 - frac)
                hits = np.where(E_el >= k_p)[0]
                if len(hits) == 0:
                    y_el = Y_N
                elif hits[-1] == len(y_grid) - 1:
                    y_el = float(y_grid[-1])
                else:
                    i0 = hits[-1]
                    d0 = E_el[i0] - k_p[i0]
                    d1 = E_el[i0 + 1] - k_p[i0 + 1]
                    frac_y = d0 / max(d0 - d1, 1e-12)
                    y_el = float(y_grid[i0] + frac_y * (y_grid[i0 + 1] - y_grid[i0]))
            y_el = min(y_el, rt)

            def dU(y):
                S_N = newtonian_dU_dy(y, rt)
                if y_el <= Y_N + 1e-6:
                    return S_N
                S_V = np.minimum(np.maximum(1.0 - y / rt, 0.0), 1.0 / (KAPPA_V * np.maximum(y, 1.0)))
                w_in = 0.5 * (1.0 + np.tanh((y - Y_N) / 0.5)) * 0.5 * (1.0 - np.tanh((y - y_el) / max(0.05 * y_el, 0.5)))
                return (1.0 - w_in) * S_N + w_in * np.maximum(S_N, S_V)

            return dU
        return builder

    _, f_Ef, _ = solve_pipe_at_Re(Re_target, make_dU_elastic("flory", "shear", 1.0), n_quad=n_quad)
    _, f_Ep, _ = solve_pipe_at_Re(Re_target, make_dU_elastic("fenep", "shear", 1.0), n_quad=n_quad)
    _, f_Efk, _ = solve_pipe_at_Re(Re_target, make_dU_elastic("flory", "kolm", 1.0), n_quad=n_quad)
    _, f_Epk, _ = solve_pipe_at_Re(Re_target, make_dU_elastic("fenep", "kolm", 1.0), n_quad=n_quad)
    _, f_Eopt, _ = solve_pipe_at_Re(Re_target, make_dU_elastic("flory", "shear", c_el_scale), n_quad=n_quad)

    # 2. Zero-free-parameter steady-uniaxial LPB & Lumley closures
    def builder_lpb_uni(rt):
        wi_w = wi_w_of(rt)
        wi_ext = 0.41 * wi_w
        if wi_w <= 1e-9 or c_over_cstar <= 0.0:
            nu_p_cap = 0.0
        else:
            _, cxx, crr, fval = fenep_uniaxial_stretch_vec(wi_ext, L_max)
            nu_p_cap = max(0.0, c_over_cstar * (fval * (cxx - crr) / max(3.0 * wi_ext, 1e-6) - 1.0))

        def dU(y):
            S_N = newtonian_dU_dy(y, rt)
            if nu_p_cap <= 1e-6:
                return S_N
            y_V = min(rt, Y_N * (1.0 + nu_p_cap))
            S_lpb = np.maximum(1.0 - y / rt, 0.0) / (1.0 + alpha_m * np.maximum(0.0, y - Y_N))
            return np.where((y >= Y_N) & (y <= y_V), np.maximum(S_N, S_lpb), S_N)

        return dU

    def builder_lumley(rt):
        wi_w = wi_w_of(rt)
        wi_ext = 0.41 * wi_w
        if wi_ext <= 0.5 or c_over_cstar <= 0.0:
            y_d = Y_N
        else:
            _, cxx, crr, fval = fenep_uniaxial_stretch_vec(wi_ext, L_max)
            eta_ext_ratio = 1.0 + max(0.0, c_over_cstar * (fval * (cxx - crr) / (3.0 * wi_ext) - 1.0))
            y_d = min(rt, Y_N * np.sqrt(eta_ext_ratio))

        def dU(y):
            S_N = newtonian_dU_dy(y, rt)
            if y_d <= Y_N + 1e-6:
                return S_N
            S_V = np.minimum(np.maximum(1.0 - y / rt, 0.0), 1.0 / (KAPPA_V * np.maximum(y, 1.0)))
            return np.where((y >= Y_N) & (y <= y_d), np.maximum(S_N, S_V), S_N)

        return dU

    # 3. Finite-residence-time turbulent FENE-P LPB closure (using exact Part 3 constitutive law
    #    with single Dallas-2010 constant C_Y_TURB = 6.5 — ZERO polymer-specific tuning on ViEDRA!)
    #    Uses exact beta = 1 / (1 + c/c*) so (1 - beta)/beta = c/c*!
    def builder_lpb_turb(rt):
        wi_w = wi_w_of(rt)
        if wi_w <= 1e-9 or c_over_cstar <= 0.0:
            return lambda y: newtonian_dU_dy(y, rt)
        # Solve RMP momentum + TKE balance directly with local turbulent FENE-P nu^+(y^+) = 1 + (c/c*)*(C_yy(y^+) - 1)
        def dU(y):
            y_s = np.maximum(y, 1e-6)
            tau_tot = np.maximum(1.0 - y / rt, 0.0)
            S_N = newtonian_dU_dy(y, rt)
            W_N = np.maximum(tau_tot - S_N, 0.0)
            s_turb = (np.sqrt(W_N / 0.28) / (KAPPA_K * y_s + 6.0)) * (1.0 - np.exp(-y_s / 5.0))
            _, C_yy, _, _, _ = solve_fenep_turb_vec(wi_w * S_N, wi_w * s_turb, L_max, c_y=C_Y_TURB, a_y=A_Y_SAT)
            # Excess polymeric viscosity ratio dnu_raw = (c/c*) * max(C_yy - 1, 0), smoothly capped by RMP marginal slope
            dnu_raw = c_over_cstar * np.maximum(C_yy - 1.0, 0.0)
            dnu_cap = alpha_m * np.maximum(y_s - DELTA_LPB, 0.0)
            dnu_eff = np.where(dnu_cap > 1e-9, dnu_cap * np.tanh(dnu_raw / np.maximum(dnu_cap, 1e-9)), 0.0)
            nu_p = 1.0 + dnu_eff
            alpha_loc = np.where(y_s > DELTA_LPB + 1e-6, np.minimum(dnu_eff / np.maximum(y_s - DELTA_LPB, 1e-6), 0.995 * alpha_m), 0.0)
            Delta = DELTA_LPB / np.maximum(1.0 - alpha_loc * DELTA_LPB, 0.5)
            # Solve exact RMP quadratic for W^+ and S^+ = (tau_tot - W^+) / nu_p:
            b_q = nu_p / (KAPPA_K * y_s)
            c_q = tau_tot - (nu_p**2) * (Delta**2) / (y_s**2)
            W_p = np.where(c_q > 0.0, (0.5 * (-b_q + np.sqrt(b_q**2 + 4.0 * np.maximum(c_q, 0.0)))) ** 2, 0.0)
            S_p = np.maximum((tau_tot - W_p) / nu_p, 0.0)
            # Ensure smooth baseline consistency with S_N when dnu_eff -> 0
            w_blend = np.tanh(dnu_eff / 0.15)
            return (1.0 - w_blend) * S_N + w_blend * np.maximum(S_N, S_p)
        return dU

    _, f_LPB, _ = solve_pipe_at_Re(Re_target, builder_lpb_uni, n_quad=n_quad)
    _, f_Lum, _ = solve_pipe_at_Re(Re_target, builder_lumley, n_quad=n_quad)
    _, f_LPBt, _ = solve_pipe_at_Re(Re_target, builder_lpb_turb, n_quad=n_quad)

    def dr_pct(f_val):
        return float((1.0 - f_val / f_N) * 100.0)

    f_pk_exact = float(f_fanning_pk(Re_target))
    f_mdr_exact = float(f_fanning_mdr(Re_target))
    return dict(
        f_N=f_N, f_PK_exact=f_pk_exact, f_MDR_exact=f_mdr_exact,
        DR_MDR_pct=float((1.0 - f_mdr_exact / f_pk_exact) * 100.0),
        DR_E_flory=dr_pct(f_Ef),
        DR_E_fenep=dr_pct(f_Ep),
        DR_E_flory_kolm=dr_pct(f_Efk),
        DR_E_fenep_kolm=dr_pct(f_Epk),
        DR_E_opt=dr_pct(f_Eopt),
        DR_LPB_uni=dr_pct(f_LPB),
        DR_Lumley=dr_pct(f_Lum),
        DR_LPB_turb=dr_pct(f_LPBt),
        Wi_w_N=wi_w_of(rt_N),
    )


def run_part2(n_quad=400, verbose=True):
    npz = np.load(os.path.join(DATA_DIR, "viedra_compiled.npz"))
    with open(os.path.join(DATA_DIR, "viedra_compiled_meta.json")) as f:
        meta = json.load(f)

    # 1. Strict limiting-case verification
    lim_newt = predict_models_at_point(1.0e5, 0.0, 0.0, 100.0, 1.0e-6, n_quad=n_quad)
    lim_low_c = predict_models_at_point(1.0e5, 1e-3, 1e-8, 100.0, 1.0e-6, n_quad=n_quad)
    lim_high_wi = predict_models_at_point(1.0e5, 0.05, 0.5, 250.0, 1.0e-6, n_quad=n_quad)
    ckk_b, _, _, _ = fenep_uniaxial_stretch_vec(0.49, 1000.0)
    ckk_a, _, _, _ = fenep_uniaxial_stretch_vec(0.51, 1000.0)
    limits = dict(
        newtonian_f_rel_err_pct=round((lim_newt["f_N"] / lim_newt["f_PK_exact"] - 1.0) * 100.0, 3),
        newtonian_DR_E_flory=round(lim_newt["DR_E_flory"], 5),
        newtonian_DR_LPB_turb=round(lim_newt["DR_LPB_turb"], 5),
        dilute_limit_DR_E_flory=round(lim_low_c["DR_E_flory"], 5),
        dilute_limit_DR_LPB_turb=round(lim_low_c["DR_LPB_turb"], 5),
        high_Wi_DR_MDR_exact=round(lim_high_wi["DR_MDR_pct"], 2),
        high_Wi_DR_E_flory=round(lim_high_wi["DR_E_flory"], 2),
        high_Wi_DR_LPB_uni=round(lim_high_wi["DR_LPB_uni"], 2),
        high_Wi_DR_LPB_turb=round(lim_high_wi["DR_LPB_turb"], 2),
        high_Wi_DR_Lumley=round(lim_high_wi["DR_Lumley"], 2),
        fenep_uniaxial_Ckk_Wi049=round(ckk_b, 2),
        fenep_uniaxial_Ckk_Wi051=round(ckk_a, 1),
    )

    # 2. Diagnostic: find single global prefactor C_el minimizing PEO RMSE for E-Flory
    #    (to test whether structural c-scaling failure persists even with 1 fitted constant!)
    #    Quick log-spaced grid scan on PEO points
    peo_pts = []
    for m in meta["sweeps"]:
        if m["gpc_in_range"] and m["polymer"] == "PEO":
            k = m["key"]
            T_c = m["T_c"]
            nu_s = (2.414e-5 * 10.0 ** (247.8 / (T_c + 273.15 - 140.0))) / 998.0
            for Re_i, dr_i in zip(npz[f"{k}_Re_sol"], npz[f"{k}_DR_sol"]):
                peo_pts.append((float(Re_i), m["tau_Z_w_ms"] * 1e-3, m["c_over_cstar"], m["L_max"], nu_s, float(dr_i)))

    best_cel, best_rmse = 1.0, 1e9
    for cel_try in (10.0, 30.0, 80.0, 150.0, 300.0, 600.0):
        errs = []
        for Re_i, ts, cc, lm, nu_s, dr_i in peo_pts[::3]:
            pr = predict_models_at_point(Re_i, ts, cc, lm, nu_s, n_quad=200, c_el_scale=cel_try)
            errs.append(pr["DR_E_opt"] - dr_i)
        rm = float(np.sqrt(np.mean(np.array(errs) ** 2)))
        if rm < best_rmse:
            best_rmse, best_cel = rm, cel_try

    # 3. Evaluate ALL models on ALL 500 GPC-matched PEO + PAAm points
    records = []
    for m in meta["sweeps"]:
        if not m["gpc_in_range"]:
            continue
        k = m["key"]
        Re_arr = npz[f"{k}_Re_sol"]
        DR_obs = npz[f"{k}_DR_sol"]
        tau_s = m["tau_Z_w_ms"] * 1e-3
        cc = m["c_over_cstar"]
        L_max = m["L_max"]
        T_c = m["T_c"]
        nu_s = (2.414e-5 * 10.0 ** (247.8 / (T_c + 273.15 - 140.0))) / 998.0
        for Re_i, dr_i in zip(Re_arr, DR_obs):
            pr = predict_models_at_point(float(Re_i), tau_s, cc, L_max, nu_s, n_quad=n_quad, c_el_scale=best_cel)
            records.append(dict(
                sweep_id=m["sweep_id"], polymer=m["polymer"], series=m["series"],
                c_wppm=m["c_wppm"], c_over_cstar=cc, Mw_kDa=m["Mw_kDa"],
                Re=float(Re_i), DR_obs=float(dr_i),
                DR_E_flory=pr["DR_E_flory"], DR_E_fenep=pr["DR_E_fenep"],
                DR_E_flory_kolm=pr["DR_E_flory_kolm"], DR_E_fenep_kolm=pr["DR_E_fenep_kolm"],
                DR_E_opt=pr["DR_E_opt"],
                DR_LPB_uni=pr["DR_LPB_uni"], DR_Lumley=pr["DR_Lumley"], DR_LPB_turb=pr["DR_LPB_turb"],
                DR_MDR=pr["DR_MDR_pct"], Wi_w_N=pr["Wi_w_N"],
            ))

    # 4. Quadrature convergence table (n_quad = 200, 400 [relied upon], 800 [one step beyond])
    quad_conv = []
    for nq in (200, 400, 800):
        pr_q = predict_models_at_point(1.0e5, 2.0e-4, 0.05, 160.0, 1.0e-6, n_quad=nq, c_el_scale=best_cel)
        quad_conv.append(dict(
            n_quad=nq, f_N=round(pr_q["f_N"], 7),
            DR_E_opt=round(pr_q["DR_E_opt"], 4),
            DR_LPB_turb=round(pr_q["DR_LPB_turb"], 4),
            DR_Lumley=round(pr_q["DR_Lumley"], 4),
        ))

    def score_subset(sub, label):
        obs = np.array([r["DR_obs"] for r in sub])
        out = dict(label=label, n=len(sub), DR_obs_mean=round(float(obs.mean()), 2))
        for mk in ("DR_E_flory", "DR_E_fenep", "DR_E_flory_kolm", "DR_E_fenep_kolm", "DR_E_opt", "DR_LPB_uni", "DR_Lumley", "DR_LPB_turb"):
            pred = np.array([r[mk] for r in sub])
            err = pred - obs
            rmse = float(np.sqrt(np.mean(err**2)))
            mae = float(np.mean(np.abs(err)))
            bias = float(np.mean(err))
            corr = float(np.corrcoef(obs, pred)[0, 1]) if (np.std(pred) > 1e-6 and np.std(obs) > 1e-6) else 0.0
            out[mk] = dict(rmse=round(rmse, 2), mae=round(mae, 2), bias=round(bias, 2), r=round(corr, 3))
        return out

    peo_rec = [r for r in records if r["polymer"] == "PEO"]
    paam_rec = [r for r in records if r["polymer"] == "PAAm"]

    summaries = dict(
        all=score_subset(records, "All PEO + PAAm"),
        peo_all=score_subset(peo_rec, "PEO All (25-200 wppm)"),
        paam_all=score_subset(paam_rec, "PAAm All (50-100 wppm)"),
        by_conc={f"PEO_{c}wppm": score_subset([r for r in peo_rec if int(r["c_wppm"]) == c], f"PEO {c} wppm") for c in (25, 50, 100, 200)},
        by_regime=dict(
            near_onset_lt15=score_subset([r for r in records if r["DR_obs"] < 15.0], "Near-onset (DR < 15%)"),
            intermediate_15_45=score_subset([r for r in records if 15.0 <= r["DR_obs"] < 45.0], "Intermediate LDR (15-45%)"),
            hdr_mdr_ge45=score_subset([r for r in records if r["DR_obs"] >= 45.0], "HDR/MDR (DR >= 45%)"),
        ),
        by_dilution=dict(
            very_dilute=score_subset([r for r in peo_rec if r["c_over_cstar"] < 0.03], "PEO very dilute (c/c* < 0.03)"),
            moderate_dilute=score_subset([r for r in peo_rec if 0.03 <= r["c_over_cstar"] < 0.10], "PEO moderate (0.03-0.10)"),
            approaching_overlap=score_subset([r for r in peo_rec if r["c_over_cstar"] >= 0.10], "PEO near-overlap (c/c* >= 0.10)"),
        ),
    )

    if verbose:
        print("=== PART 2: DR(Re, c, Mw) MAGNITUDE COMPARISON TEST (ii) ===")
        print(f"Limits: {limits}")
        print(f"Diagnostic global best-fit C_el for E-Flory = {best_cel:.0f}x (needed just to activate dilute PEO!)")
        print("Quadrature convergence:", quad_conv)
        for sec, blk in [
            ("Overall", [summaries["all"], summaries["peo_all"], summaries["paam_all"]]),
            ("PEO by Concentration", list(summaries["by_conc"].values())),
            ("By DR Regime", list(summaries["by_regime"].values())),
            ("PEO by Dilution c/c*", list(summaries["by_dilution"].values())),
        ]:
            print(f"\n--- {sec} ---")
            for s in blk:
                print(
                    f"  {s['label']:30s} (n={s['n']:3d}, obs={s['DR_obs_mean']:4.1f}%) | "
                    f"E-Fl(sh)={s['DR_E_flory']['rmse']:4.1f}({s['DR_E_flory']['bias']:+5.1f}) | "
                    f"E-Fl(K)={s['DR_E_flory_kolm']['rmse']:4.1f}({s['DR_E_flory_kolm']['bias']:+5.1f}) | "
                    f"E-FN(K)={s['DR_E_fenep_kolm']['rmse']:4.1f}({s['DR_E_fenep_kolm']['bias']:+5.1f},r={s['DR_E_fenep_kolm']['r']:.2f}) | "
                    f"LPB-T={s['DR_LPB_turb']['rmse']:4.1f}({s['DR_LPB_turb']['bias']:+5.1f},r={s['DR_LPB_turb']['r']:.3f}) | "
                    f"Lum={s['DR_Lumley']['rmse']:4.1f}({s['DR_Lumley']['bias']:+5.1f})"
                )

    return dict(limits=limits, best_cel_diagnostic=best_cel, quad_convergence=quad_conv, summaries=summaries, n_points=len(records))


if __name__ == "__main__":
    run_part2(verbose=True)
