#!/usr/bin/env python3
"""
Part 2 (Test ii): Zero-free-polymer-parameter & one-constant DR(Re, c, Mw) magnitude comparison.

Compares mechanistic wall-bounded closures from onset through intermediate DR
to Virk's MDR using independently measured GPC + rheometer polymer parameters:

  1. Parameter-free elastic-energy closures (C_el = 1):
     - E-Flory (shear) & E-Flory (Kolmogorov)
     - E-FENE (shear) & E-FENE (Kolmogorov)
  2. One-constant rescaled elastic-energy closures (prefactor C_el scanned from 1 to infinity):
     - E-Opt (C_el = 600, previous scan ceiling on PEO; PAAm out-of-sample)
     - E-Opt (C_el = 1500, best sampled all-500 prefactor on the E-Flory shear grid)
     - E-Flory (C_el -> inf, exact limiting cutoff = concentration-independent
       local mean-shear coil-stretch cutoff y_cs^+ = (2*Wi_w - 1)/kappa)
     - Cross-check prefactor scans for E-Flory (Kolm), E-FENE (shear), E-FENE (Kolm)
  3. Parameter-free steady-uniaxial viscous / extensional-viscosity closures:
     - Lumley (steady uniaxial extensional viscosity)
     - LPB-Uni (steady uniaxial FENE-P effective viscosity)
  4. Calibrated turbulent FENE-P effective-viscosity wall closure:
     - LPB-Turb (explicit one-pass pipe closure using the Part 3 turbulent FENE-P
       conformation solver evaluated on Newtonian (S_N^+, W_N^+) with smooth marginal-
       stability cap and eddy-coupling constants c_y = 6.5, a_y = 0.04 calibrated in this
       study to Dallas et al. 2010 Table 1 DNS data — zero ViEDRA tuning; distinct from
       Lumley's criterion).

Evaluated on all GPC-matched PEO (25, 50, 100, 200 wppm) and PAAm (50, 100 wppm)
steady-state pipe-flow points (N = 500), with limiting-case verification and
quadrature convergence checks (n_quad = 200 -> 400 -> 800).
"""
import json
import os
import numpy as np
from part3_wall_normal_balance import solve_fenep_turb_vec, C_Y_TURB, A_Y_SAT

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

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


def find_y_el_flory_exact(rt, wi_w, c_over_cstar, L_max, c_scale=1.0, strain_def="shear", target_ref="tke", p_exp=1.0):
    """Exact continuous root of C_el * E_el^+(y^+) = target(y^+) on [Y_N, min(rt, y_cs)].

    target_ref="tke" matches against local TKE k^+(y^+); target_ref="WN" matches against
    local Newtonian Reynolds shear stress W_N^+(y^+) = (1 - y^+/Re_tau) - S_N^+(y^+).
    p_exp sets the stretch exponent lam = (Wi_loc / 0.5)**p_exp (p_exp=0.9 for n=3/5 Flory
    cascade, p_exp=1.0 for affine Flory, p_exp=1.5 for n=1 upper cascade bound).
    Because lam(y^+) is clamped at 1 outside y_cs^+, E_el^+(y^+) = 0 for y^+ >= y_cs^+,
    where y_cs^+ = (2*Wi_w - 1)/kappa (mean shear) or (4*Wi_w^2 - 1)/kappa (Kolmogorov).
    As c_scale -> infinity, y_el^+ converges monotonically to min(max(Y_N, y_cs^+), rt),
    removing polymer concentration and elastic energy completely.
    """
    if wi_w <= 1e-9 or c_over_cstar <= 0.0:
        return Y_N
    y_cs = (2.0 * wi_w - 1.0) / KAPPA_K if strain_def == "shear" else (4.0 * wi_w**2 - 1.0) / KAPPA_K
    if y_cs <= Y_N:
        return Y_N
    y_hi_max = min(float(rt), float(y_cs))
    if np.isinf(c_scale):
        return y_hi_max

    pref = float(c_scale) * ZIMM_PREF * c_over_cstar / wi_w

    def diff_fn(y):
        wi_loc = wi_w / (np.sqrt(1.0 + KAPPA_K * y) if strain_def == "kolm" else (1.0 + KAPPA_K * y))
        lam = np.minimum(np.maximum(1.0, wi_loc / 0.5) ** p_exp, L_max)
        if target_ref == "WN":
            tau_tot = np.maximum(1.0 - y / rt, 0.0)
            ref_val = np.maximum(tau_tot - newtonian_dU_dy(y, rt), 1e-6)
        else:
            ref_val = tke_profile_plus(y)
        return pref * (lam**2.5 - 1.0) - ref_val

    yg = np.geomspace(Y_N, max(y_hi_max, Y_N * 1.0001), 200)
    d = diff_fn(yg)
    hits = np.where(d >= 0.0)[0]
    if len(hits) == 0:
        return Y_N
    if hits[-1] == len(yg) - 1:
        return y_hi_max
    lo, hi = float(yg[hits[-1]]), float(yg[hits[-1] + 1])
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if diff_fn(mid) >= 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe=0.026, mode="flory", strain_def="shear", c_scale=1.0, tracker=None, target_ref="tke", p_exp=1.0):
    def builder(rt):
        u_tau = 2.0 * rt * nu_s / D_pipe
        wi_w = tau_Z_s * (u_tau**2) / nu_s
        if mode == "flory":
            y_el = find_y_el_flory_exact(rt, wi_w, c_over_cstar, L_max, c_scale=c_scale, strain_def=strain_def, target_ref=target_ref, p_exp=p_exp)
        else:
            y_grid = np.geomspace(Y_N, max(rt, Y_N * 1.01), 120)
            wi_loc = wi_w / (np.sqrt(1.0 + KAPPA_K * y_grid) if strain_def == "kolm" else (1.0 + KAPPA_K * y_grid))
            k_p = tke_profile_plus(y_grid)
            if wi_w <= 1e-9 or c_over_cstar <= 0.0:
                y_el = Y_N
            else:
                pref = c_scale * ZIMM_PREF * c_over_cstar / wi_w
                L2 = max(L_max**2, 10.0)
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

        if tracker is not None:
            y_cs = min(max(Y_N, (2.0 * wi_w - 1.0) / KAPPA_K), rt)
            tracker[0], tracker[1] = y_el, y_cs

        def dU(y):
            S_N = newtonian_dU_dy(y, rt)
            if y_el <= Y_N + 1e-6:
                return S_N
            S_V = np.minimum(np.maximum(1.0 - y / rt, 0.0), 1.0 / (KAPPA_V * np.maximum(y, 1.0)))
            w_in = 0.5 * (1.0 + np.tanh((y - Y_N) / 0.5)) * 0.5 * (1.0 - np.tanh((y - y_el) / max(0.05 * y_el, 0.5)))
            return (1.0 - w_in) * S_N + w_in * np.maximum(S_N, S_V)

        return dU

    return builder


def predict_models_at_point(
    Re_target, tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe=0.026, n_quad=400,
    c_el_scale=600.0, c_el_all500=1500.0,
):
    def wi_w_of(rt):
        u_tau = 2.0 * rt * nu_s / D_pipe
        return tau_Z_s * (u_tau**2) / nu_s

    rt_N, f_N, _ = solve_pipe_at_Re(Re_target, lambda rt: (lambda y: newtonian_dU_dy(y, rt)), n_quad=n_quad)
    alpha_m = 1.0 / (2.0 * DELTA_LPB)

    # 1. Elastic-energy balance models (zero-free-parameter, one-constant rescaled, and C_el -> inf asymptote)
    _, f_Ef, _ = solve_pipe_at_Re(Re_target, make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe, "flory", "shear", 1.0), n_quad=n_quad)
    _, f_Ep, _ = solve_pipe_at_Re(Re_target, make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe, "fenep", "shear", 1.0), n_quad=n_quad)
    _, f_Efk, _ = solve_pipe_at_Re(Re_target, make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe, "flory", "kolm", 1.0), n_quad=n_quad)
    _, f_Epk, _ = solve_pipe_at_Re(Re_target, make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe, "fenep", "kolm", 1.0), n_quad=n_quad)
    _, f_Eopt, _ = solve_pipe_at_Re(Re_target, make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe, "flory", "shear", c_el_scale), n_quad=n_quad)
    _, f_Eopt_all, _ = solve_pipe_at_Re(Re_target, make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe, "flory", "shear", c_el_all500), n_quad=n_quad)
    _, f_Efl_inf, _ = solve_pipe_at_Re(Re_target, make_dU_elastic(tau_Z_s, c_over_cstar, L_max, nu_s, D_pipe, "flory", "shear", np.inf), n_quad=n_quad)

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

    # 3. Finite-residence-time turbulent FENE-P effective-viscosity closure (LPB-Turb)
    #    using eddy-coupling constants c_y = 6.5, a_y = 0.04 calibrated in this study to
    #    Dallas et al. (2010) Table 1 DNS data (zero ViEDRA tuning; distinct from Lumley).
    def builder_lpb_turb(rt):
        wi_w = wi_w_of(rt)
        if wi_w <= 1e-9 or c_over_cstar <= 0.0:
            return lambda y: newtonian_dU_dy(y, rt)

        def dU(y):
            y_s = np.maximum(y, 1e-6)
            tau_tot = np.maximum(1.0 - y / rt, 0.0)
            S_N = newtonian_dU_dy(y, rt)
            W_N = np.maximum(tau_tot - S_N, 0.0)
            s_turb = (np.sqrt(W_N / 0.28) / (KAPPA_K * y_s + 6.0)) * (1.0 - np.exp(-y_s / 5.0))
            _, C_yy, _, _, _ = solve_fenep_turb_vec(wi_w * S_N, wi_w * s_turb, L_max, c_y=C_Y_TURB, a_y=A_Y_SAT)
            dnu_raw = c_over_cstar * np.maximum(C_yy - 1.0, 0.0)
            dnu_cap = alpha_m * np.maximum(y_s - DELTA_LPB, 0.0)
            dnu_eff = np.where(dnu_cap > 1e-9, dnu_cap * np.tanh(dnu_raw / np.maximum(dnu_cap, 1e-9)), 0.0)
            nu_p = 1.0 + dnu_eff
            alpha_loc = np.where(y_s > DELTA_LPB + 1e-6, np.minimum(dnu_eff / np.maximum(y_s - DELTA_LPB, 1e-6), 0.995 * alpha_m), 0.0)
            Delta = DELTA_LPB / np.maximum(1.0 - alpha_loc * DELTA_LPB, 0.5)
            b_q = nu_p / (KAPPA_K * y_s)
            c_q = tau_tot - (nu_p**2) * (Delta**2) / (y_s**2)
            W_p = np.where(c_q > 0.0, (0.5 * (-b_q + np.sqrt(b_q**2 + 4.0 * np.maximum(c_q, 0.0)))) ** 2, 0.0)
            S_p = np.maximum((tau_tot - W_p) / nu_p, 0.0)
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
        DR_E_opt_all500=dr_pct(f_Eopt_all),
        DR_E_flory_inf=dr_pct(f_Efl_inf),
        DR_LPB_uni=dr_pct(f_LPB),
        DR_Lumley=dr_pct(f_Lum),
        DR_LPB_turb=dr_pct(f_LPBt),
        Wi_w_N=wi_w_of(rt_N),
    )


def _score_arrays(obs, pred):
    err = pred - obs
    rmse = float(np.sqrt(np.mean(err**2)))
    bias = float(np.mean(err))
    corr = float(np.corrcoef(obs, pred)[0, 1]) if (np.std(pred) > 1e-6 and np.std(obs) > 1e-6) else 0.0
    return round(rmse, 2), round(bias, 2), round(corr, 3)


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
        dilute_limit_DR_E_opt_600=round(lim_low_c["DR_E_opt"], 5),
        dilute_limit_DR_E_flory_inf=round(lim_low_c["DR_E_flory_inf"], 2),
        dilute_limit_DR_LPB_turb=round(lim_low_c["DR_LPB_turb"], 5),
        high_Wi_DR_MDR_exact=round(lim_high_wi["DR_MDR_pct"], 2),
        high_Wi_DR_E_flory=round(lim_high_wi["DR_E_flory"], 2),
        high_Wi_DR_LPB_uni=round(lim_high_wi["DR_LPB_uni"], 2),
        high_Wi_DR_LPB_turb=round(lim_high_wi["DR_LPB_turb"], 2),
        high_Wi_DR_Lumley=round(lim_high_wi["DR_Lumley"], 2),
        fenep_uniaxial_Ckk_Wi049=round(ckk_b, 2),
        fenep_uniaxial_Ckk_Wi051=round(ckk_a, 1),
    )

    # Load all 500 GPC-matched points with precomputed Newtonian f_N
    all_pts = []
    for m in meta["sweeps"]:
        if not m["gpc_in_range"]:
            continue
        k = m["key"]
        T_c = m["T_c"]
        nu_s = (2.414e-5 * 10.0 ** (247.8 / (T_c + 273.15 - 140.0))) / 998.0
        for Re_i, dr_i in zip(npz[f"{k}_Re_sol"], npz[f"{k}_DR_sol"]):
            Re_f = float(Re_i)
            _, fN_400, _ = solve_pipe_at_Re(Re_f, lambda rt: (lambda y: newtonian_dU_dy(y, rt)), n_quad=n_quad)
            _, fN_200, _ = solve_pipe_at_Re(Re_f, lambda rt: (lambda y: newtonian_dU_dy(y, rt)), n_quad=200)
            all_pts.append(dict(
                sweep_id=m["sweep_id"], polymer=m["polymer"], series=m["series"],
                c_wppm=m["c_wppm"], c_over_cstar=m["c_over_cstar"], Mw_kDa=m["Mw_kDa"],
                Re=Re_f, tau_s=m["tau_Z_w_ms"] * 1e-3, L_max=m["L_max"], nu_s=nu_s,
                DR_obs=float(dr_i), fN_400=fN_400, fN_200=fN_200,
            ))

    peo_idx = np.array([i for i, p in enumerate(all_pts) if p["polymer"] == "PEO"])
    paam_idx = np.array([i for i, p in enumerate(all_pts) if p["polymer"] == "PAAm"])
    peo_sub3_idx = peo_idx[::3]
    obs_all = np.array([p["DR_obs"] for p in all_pts])

    def eval_elastic_on_pts(idxs, mode, strain_def, c_scale, nq=400, track_y_ratio=False, target_ref="tke", p_exp=1.0):
        preds = np.empty(len(idxs))
        ratios = []
        fN_key = "fN_200" if nq == 200 else "fN_400"
        for j, idx in enumerate(idxs):
            p = all_pts[idx]
            tr = [Y_N, Y_N] if track_y_ratio else None
            b = make_dU_elastic(p["tau_s"], p["c_over_cstar"], p["L_max"], p["nu_s"], 0.026, mode, strain_def, c_scale, tracker=tr, target_ref=target_ref, p_exp=p_exp)
            _, f_m, _ = solve_pipe_at_Re(p["Re"], b, n_quad=nq)
            preds[j] = (1.0 - f_m / p[fN_key]) * 100.0
            if track_y_ratio and tr[1] > Y_N + 1.0:
                ratios.append(tr[0] / tr[1])
        if track_y_ratio:
            return preds, float(np.median(ratios)) if ratios else 0.0
        return preds

    # 2. Extended prefactor scan for E-Flory (shear) from C_el = 1 to infinity
    #    Directly checks original fitting subset PEO[::3] (n_quad=200), full PEO (n=215),
    #    out-of-sample PAAm (n=285), and all 500 points (n_quad=400).
    all_idx = np.arange(len(all_pts))
    scan_eflory_shear = []
    for c_val in (1, 10, 30, 80, 150, 300, 600, 800, 1000, 1500, 1600, 2000, 3000, 5000, 10000, 100000, 1000000, np.inf):
        pr_sub3 = eval_elastic_on_pts(peo_sub3_idx, "flory", "shear", c_val, nq=200)
        pr_all, med_rat = eval_elastic_on_pts(all_idx, "flory", "shear", c_val, nq=n_quad, track_y_ratio=True)
        r_s3, b_s3, _ = _score_arrays(obs_all[peo_sub3_idx], pr_sub3)
        r_p, b_p, c_p = _score_arrays(obs_all[peo_idx], pr_all[peo_idx])
        r_a, b_a, c_a = _score_arrays(obs_all[paam_idx], pr_all[paam_idx])
        r_t, b_t, c_t = _score_arrays(obs_all, pr_all)
        scan_eflory_shear.append(dict(
            C_el="inf" if np.isinf(c_val) else int(c_val),
            E_el_over_k_at_cutoff=0.0 if np.isinf(c_val) else float(f"{1.0 / c_val:.2e}"),
            peo_sub3_rmse=r_s3, peo_sub3_bias=b_s3,
            peo_rmse=r_p, peo_bias=b_p, peo_r=c_p,
            paam_rmse=r_a, paam_bias=b_a, paam_r=c_a,
            all_rmse=r_t, all_bias=b_t, all_r=c_t,
            median_yel_over_ycs=round(med_rat, 3),
        ))

    # Cross-check prefactor scans for the other three elastic closures
    scan_other = {}
    for name, mode, sdef, grid, nq in [
        ("E_Flory_Kolm", "flory", "kolm", (1, 10, 30, 40, 60, 100, 150, 200, 300, 1000), n_quad),
        ("E_FENE_Shear", "fenep", "shear", (1, 10, 100, 600, 1500, 3000, 4000, 10000, 20000, 40000), 200),
        ("E_FENE_Kolm", "fenep", "kolm", (0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 10.0), 200),
    ]:
        rows = []
        for c_val in grid:
            pr_all = eval_elastic_on_pts(all_idx, mode, sdef, c_val, nq=nq)
            r_p, b_p, c_p = _score_arrays(obs_all[peo_idx], pr_all[peo_idx])
            r_a, b_a, c_a = _score_arrays(obs_all[paam_idx], pr_all[paam_idx])
            r_t, b_t, c_t = _score_arrays(obs_all, pr_all)
            rows.append(dict(
                C_el=c_val, peo_rmse=r_p, peo_bias=b_p, peo_r=c_p,
                paam_rmse=r_a, paam_bias=b_a, paam_r=c_a,
                all_rmse=r_t, all_bias=b_t, all_r=c_t,
            ))
        scan_other[name] = rows

    # Cross-check against local Reynolds shear stress W_N^+(y^+) instead of total TKE k^+(y^+)
    scan_vs_WN = {}
    for name, sdef, grid in [
        ("E_Flory_Shear_WN", "shear", (1, 10, 30, 100, 150, 300, 500, 1000, 10000, np.inf)),
        ("E_Flory_Kolm_WN", "kolm", (1, 3, 10, 20, 30, 50, 100)),
    ]:
        rows = []
        for c_val in grid:
            pr_all = eval_elastic_on_pts(all_idx, "flory", sdef, c_val, nq=n_quad, target_ref="WN")
            r_p, b_p, c_p = _score_arrays(obs_all[peo_idx], pr_all[peo_idx])
            r_a, b_a, c_a = _score_arrays(obs_all[paam_idx], pr_all[paam_idx])
            r_t, b_t, c_t = _score_arrays(obs_all, pr_all)
            rows.append(dict(
                C_el="inf" if np.isinf(c_val) else int(c_val),
                peo_rmse=r_p, peo_bias=b_p, peo_r=c_p,
                paam_rmse=r_a, paam_bias=b_a, paam_r=c_a,
                all_rmse=r_t, all_bias=b_t, all_r=c_t,
            ))
        scan_vs_WN[name] = rows

    # Cascade stretch-exponent sensitivity at C_el = 1 (n=3/5 Flory cascade p=0.9, p=1 affine, n=1 upper bound p=1.5)
    peo25_idx = np.array([i for i in peo_idx if int(all_pts[i]["c_wppm"]) == 25])
    peo_hi_idx = np.array([i for i in peo_idx if all_pts[i]["c_over_cstar"] >= 0.10])
    cascade_exp_sens = []
    for label_e, p_val in [("n=3/5 (p=0.9, pq=2.25)", 0.9), ("p=1 affine (pq=2.50)", 1.0), ("n=1 bound (p=1.5, pq=3.75)", 1.5)]:
        for sdef in ("shear", "kolm"):
            for tref in ("tke", "WN"):
                pr_all = eval_elastic_on_pts(all_idx, "flory", sdef, 1.0, nq=n_quad, target_ref=tref, p_exp=p_val)
                r_p, b_p, c_p = _score_arrays(obs_all[peo_idx], pr_all[peo_idx])
                r_a, b_a, c_a = _score_arrays(obs_all[paam_idx], pr_all[paam_idx])
                r_t, b_t, c_t = _score_arrays(obs_all, pr_all)
                crmse_t = round(float(np.sqrt(max(r_t**2 - b_t**2, 0.0))), 2)
                r_25, b_25, _ = _score_arrays(obs_all[peo25_idx], pr_all[peo25_idx])
                r_hi, b_hi, _ = _score_arrays(obs_all[peo_hi_idx], pr_all[peo_hi_idx])
                cascade_exp_sens.append(dict(
                    exponent=label_e, p_exp=p_val, strain_def=sdef, target_ref=tref,
                    all_rmse=r_t, all_bias=b_t, all_crmse=crmse_t, all_r=c_t,
                    peo_rmse=r_p, peo_bias=b_p, paam_rmse=r_a, paam_bias=b_a,
                    peo25_rmse=r_25, peo25_bias=b_25, peo_near_overlap_rmse=r_hi, peo_near_overlap_bias=b_hi,
                ))

    # Fair 1-parameter ViEDRA diagnostic scans for LPB-Turb (c_y) and Lumley (C_Lum)
    alpha_m = 1.0 / (2.0 * DELTA_LPB)
    lpbt_scan = []
    for cy_v in (6.5, 15.0, 25.0, 50.0, 120.0, 180.0, 250.0):
        preds = np.empty(len(all_pts))
        for j, p in enumerate(all_pts):
            def _b_lpbt(rt, p=p, cy_val=cy_v):
                u_tau = 2.0 * rt * p["nu_s"] / 0.026
                wi_w = p["tau_s"] * (u_tau**2) / p["nu_s"]
                if wi_w <= 1e-9 or p["c_over_cstar"] <= 0.0:
                    return lambda y: newtonian_dU_dy(y, rt)
                def dU(y):
                    y_s = np.maximum(y, 1e-6)
                    tau_tot = np.maximum(1.0 - y / rt, 0.0)
                    S_N = newtonian_dU_dy(y, rt)
                    W_N = np.maximum(tau_tot - S_N, 0.0)
                    s_turb = (np.sqrt(W_N / 0.28) / (KAPPA_K * y_s + 6.0)) * (1.0 - np.exp(-y_s / 5.0))
                    _, C_yy, _, _, _ = solve_fenep_turb_vec(wi_w * S_N, wi_w * s_turb, p["L_max"], c_y=cy_val, a_y=A_Y_SAT)
                    dnu_raw = p["c_over_cstar"] * np.maximum(C_yy - 1.0, 0.0)
                    dnu_cap = alpha_m * np.maximum(y_s - DELTA_LPB, 0.0)
                    dnu_eff = np.where(dnu_cap > 1e-9, dnu_cap * np.tanh(dnu_raw / np.maximum(dnu_cap, 1e-9)), 0.0)
                    nu_p = 1.0 + dnu_eff
                    alpha_loc = np.where(y_s > DELTA_LPB + 1e-6, np.minimum(dnu_eff / np.maximum(y_s - DELTA_LPB, 1e-6), 0.995 * alpha_m), 0.0)
                    Delta = DELTA_LPB / np.maximum(1.0 - alpha_loc * DELTA_LPB, 0.5)
                    b_q = nu_p / (KAPPA_K * y_s)
                    c_q = tau_tot - (nu_p**2) * (Delta**2) / (y_s**2)
                    W_p = np.where(c_q > 0.0, (0.5 * (-b_q + np.sqrt(b_q**2 + 4.0 * np.maximum(c_q, 0.0)))) ** 2, 0.0)
                    S_p = np.maximum((tau_tot - W_p) / nu_p, 0.0)
                    w_blend = np.tanh(dnu_eff / 0.15)
                    return (1.0 - w_blend) * S_N + w_blend * np.maximum(S_N, S_p)
                return dU
            _, fm, _ = solve_pipe_at_Re(p["Re"], _b_lpbt, n_quad=200)
            preds[j] = (1.0 - fm / p["fN_200"]) * 100.0
        r_p, b_p, c_p = _score_arrays(obs_all[peo_idx], preds[peo_idx])
        r_a, b_a, c_a = _score_arrays(obs_all[paam_idx], preds[paam_idx])
        r_t, b_t, c_t = _score_arrays(obs_all, preds)
        lpbt_scan.append(dict(c_y=cy_v, peo_rmse=r_p, peo_bias=b_p, peo_r=c_p, paam_rmse=r_a, paam_bias=b_a, paam_r=c_a, all_rmse=r_t, all_bias=b_t, all_r=c_t))

    lum_scan = []
    for cl_v in (1.0, 0.1, 0.03, 0.01, 0.003):
        preds = np.empty(len(all_pts))
        for j, p in enumerate(all_pts):
            def _b_lum(rt, p=p, cl=cl_v):
                u_tau = 2.0 * rt * p["nu_s"] / 0.026
                wi_ext = 0.41 * p["tau_s"] * (u_tau**2) / p["nu_s"]
                if wi_ext <= 0.5 or p["c_over_cstar"] <= 0.0:
                    y_d = Y_N
                else:
                    _, cxx, crr, fval = fenep_uniaxial_stretch_vec(wi_ext, p["L_max"])
                    eta_ext_ratio = 1.0 + cl * max(0.0, p["c_over_cstar"] * (fval * (cxx - crr) / (3.0 * wi_ext) - 1.0))
                    y_d = min(rt, Y_N * np.sqrt(eta_ext_ratio))
                def dU(y):
                    S_N = newtonian_dU_dy(y, rt)
                    if y_d <= Y_N + 1e-6:
                        return S_N
                    S_V = np.minimum(np.maximum(1.0 - y / rt, 0.0), 1.0 / (KAPPA_V * np.maximum(y, 1.0)))
                    return np.where((y >= Y_N) & (y <= y_d), np.maximum(S_N, S_V), S_N)
                return dU
            _, fm, _ = solve_pipe_at_Re(p["Re"], _b_lum, n_quad=200)
            preds[j] = (1.0 - fm / p["fN_200"]) * 100.0
        r_p, b_p, c_p = _score_arrays(obs_all[peo_idx], preds[peo_idx])
        r_a, b_a, c_a = _score_arrays(obs_all[paam_idx], preds[paam_idx])
        r_t, b_t, c_t = _score_arrays(obs_all, preds)
        lum_scan.append(dict(C_Lum=cl_v, peo_rmse=r_p, peo_bias=b_p, peo_r=c_p, paam_rmse=r_a, paam_bias=b_a, paam_r=c_a, all_rmse=r_t, all_bias=b_t, all_r=c_t))

    diag_1param = dict(LPB_Turb_cy_scan=lpbt_scan, Lumley_CLum_scan=lum_scan)

    # Identify best sampled all-500 prefactor for E-Flory (shear) and preserve C_el = 600 reference
    finite_rows = [r for r in scan_eflory_shear if r["C_el"] != "inf"]
    best_all500_row = min(finite_rows, key=lambda r: r["all_rmse"])
    c_el_ref_600 = 600.0
    c_el_all500 = float(best_all500_row["C_el"])

    # 3. Evaluate ALL models on ALL 500 GPC-matched PEO + PAAm points at full n_quad=400
    records = []
    for p in all_pts:
        pr = predict_models_at_point(
            p["Re"], p["tau_s"], p["c_over_cstar"], p["L_max"], p["nu_s"],
            n_quad=n_quad, c_el_scale=c_el_ref_600, c_el_all500=c_el_all500,
        )
        records.append(dict(
            sweep_id=p["sweep_id"], polymer=p["polymer"], series=p["series"],
            c_wppm=p["c_wppm"], c_over_cstar=p["c_over_cstar"], Mw_kDa=p["Mw_kDa"],
            Re=p["Re"], DR_obs=p["DR_obs"],
            DR_E_flory=pr["DR_E_flory"], DR_E_fenep=pr["DR_E_fenep"],
            DR_E_flory_kolm=pr["DR_E_flory_kolm"], DR_E_fenep_kolm=pr["DR_E_fenep_kolm"],
            DR_E_opt=pr["DR_E_opt"],
            DR_E_opt_all500=pr["DR_E_opt_all500"],
            DR_E_flory_inf=pr["DR_E_flory_inf"],
            DR_LPB_uni=pr["DR_LPB_uni"], DR_Lumley=pr["DR_Lumley"], DR_LPB_turb=pr["DR_LPB_turb"],
            DR_MDR=pr["DR_MDR_pct"], Wi_w_N=pr["Wi_w_N"],
        ))

    # 4. Quadrature convergence table (n_quad = 200, 400 [relied upon], 800 [one step beyond])
    quad_conv = []
    for nq in (200, 400, 800):
        pr_q = predict_models_at_point(
            1.0e5, 2.0e-4, 0.05, 160.0, 1.0e-6,
            n_quad=nq, c_el_scale=c_el_ref_600, c_el_all500=c_el_all500,
        )
        quad_conv.append(dict(
            n_quad=nq, f_N=round(pr_q["f_N"], 7),
            DR_E_opt=round(pr_q["DR_E_opt"], 4),
            DR_E_flory_inf=round(pr_q["DR_E_flory_inf"], 4),
            DR_LPB_turb=round(pr_q["DR_LPB_turb"], 4),
            DR_Lumley=round(pr_q["DR_Lumley"], 4),
        ))

    model_keys = (
        "DR_E_flory", "DR_E_fenep", "DR_E_flory_kolm", "DR_E_fenep_kolm",
        "DR_E_opt", "DR_E_opt_all500", "DR_E_flory_inf",
        "DR_LPB_uni", "DR_Lumley", "DR_LPB_turb",
    )

    def score_subset(sub, label):
        obs = np.array([r["DR_obs"] for r in sub])
        out = dict(label=label, n=len(sub), DR_obs_mean=round(float(obs.mean()), 2))
        for mk in model_keys:
            pred = np.array([r[mk] for r in sub])
            err = pred - obs
            rmse = float(np.sqrt(np.mean(err**2)))
            mae = float(np.mean(np.abs(err)))
            bias = float(np.mean(err))
            crmse = float(np.sqrt(max(rmse**2 - bias**2, 0.0)))
            corr = float(np.corrcoef(obs, pred)[0, 1]) if (np.std(pred) > 1e-6 and np.std(obs) > 1e-6) else 0.0
            out[mk] = dict(rmse=round(rmse, 2), mae=round(mae, 2), bias=round(bias, 2), crmse=round(crmse, 2), r=round(corr, 3))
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
        print("\n--- Extended Prefactor Scan: E-Flory (shear), C_el = 1 .. inf ---")
        for r in scan_eflory_shear:
            print(
                f"  C_el={str(r['C_el']):>7s} | PEO[::3]={r['peo_sub3_rmse']:5.2f}({r['peo_sub3_bias']:+6.2f}) | "
                f"PEO={r['peo_rmse']:5.2f}({r['peo_bias']:+6.2f},r={r['peo_r']:.3f}) | "
                f"PAAm={r['paam_rmse']:5.2f}({r['paam_bias']:+6.2f},r={r['paam_r']:.3f}) | "
                f"ALL={r['all_rmse']:5.2f}({r['all_bias']:+6.2f},r={r['all_r']:.3f}) | med(y_el/y_cs)={r['median_yel_over_ycs']:.3f}"
            )
        print("\n--- Cross-Check Prefactor Scans (Other Elastic Closures) ---")
        for nm, rows in scan_other.items():
            best_p = min(rows, key=lambda x: x["peo_rmse"])
            best_a = min(rows, key=lambda x: x["all_rmse"])
            print(f"  {nm:14s}: PEO best sampled C_el={best_p['C_el']} -> PEO={best_p['peo_rmse']}%, PAAm={best_p['paam_rmse']}%, ALL={best_p['all_rmse']}% | ALL best sampled C_el={best_a['C_el']} -> ALL={best_a['all_rmse']}%")
        print("\nQuadrature convergence:", quad_conv)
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
                    f"E-Fl(sh)={s['DR_E_flory']['rmse']:4.1f} | E-Fl(K)={s['DR_E_flory_kolm']['rmse']:4.1f} | "
                    f"E-Opt(600)={s['DR_E_opt']['rmse']:4.1f}({s['DR_E_opt']['bias']:+5.1f}) | "
                    f"E-Opt(1500)={s['DR_E_opt_all500']['rmse']:4.1f} | "
                    f"E-Inf={s['DR_E_flory_inf']['rmse']:4.1f}({s['DR_E_flory_inf']['bias']:+5.1f}) | "
                    f"LPB-T={s['DR_LPB_turb']['rmse']:4.1f}({s['DR_LPB_turb']['bias']:+5.1f},c={s['DR_LPB_turb']['crmse']:4.1f}) | "
                    f"Lum={s['DR_Lumley']['rmse']:4.1f}"
                )

    peo_grid_mono = all(
        scan_eflory_shear[k + 1]["peo_rmse"] <= scan_eflory_shear[k]["peo_rmse"]
        for k in range(len(scan_eflory_shear) - 1)
    )
    return dict(
        limits=limits,
        best_cel_diagnostic=c_el_ref_600,
        best_cel_all500_sampled=c_el_all500,
        peo_sampled_grid_monotonic_to_inf=peo_grid_mono,
        prefactor_scan_eflory_shear=scan_eflory_shear,
        prefactor_scan_other_elastic=scan_other,
        prefactor_scan_vs_WN=scan_vs_WN,
        cascade_exponent_sensitivity=cascade_exp_sens,
        diagnostic_1param_comparison=diag_1param,
        quad_convergence=quad_conv,
        summaries=summaries,
        n_points=len(records),
    )


if __name__ == "__main__":
    run_part2(verbose=True)
