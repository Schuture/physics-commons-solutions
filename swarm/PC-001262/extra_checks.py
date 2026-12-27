#!/usr/bin/env python3
"""
Extra checks for PC-001262:
1. Primordial HPE enrichment sweep E_HPE,0 in {1, 2, 3, 4, 5} (M1_tbl, M2a_pc, and M3_strat PDE).
2. Matched-calibration lower-viscosity solid control suite (eta_m0=1.5e14, f_nu_lm=3).
3. M3_strat time-dependent conduction PDE sensitivity sweeps:
   - melt thermal conductivity k_b in {2, 4, 8, 12, 16, 32, 64} W/m/K
   - partial basal stratification h_strat_frac in {0.02, 0.1, 0.2, 0.5, 0.8, 1.0}
   - initial thermal profile (adiabat, steady_cond, isothermal)
   - N=4000 ensemble variants: fixed k_b=8 full-depth, and partial h_strat_frac in [0.2, 1.0]
   - implicit Laneuville et al. (2018, Eq. 7) MLT (F_conv) & Ledoux stability sweep over dxi_strat
   - vertical HPE distribution inside conductive BMO (zero, top_enriched, uniform, bottom_enriched)
   - 2D (k_b, h_b_0) conductive-vs-radiogenic phase map
   - evolving radial T(r, t) profile snapshots + static adiabatic-flux diagnostic reference
4. Exact vec-vs-scalar audit across M1_tbl, M2a_pc, and M3_strat PDE.
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bmo_core_model as bm
import run_ensembles_fast as ref


def _run_m3_extended_pde(
    p: bm.Params, es: bm.EarthStructure, dxi_strat: float = float("inf"),
    hpe_profile: str = "uniform", dt_myr: float = 2.5, n_cells: int = 32,
    theta: float = 0.5, snapshot_gyr=None, f_top_enhance: float = 1.0,
):
    """
    Extended 1D spherical moving-boundary PDE implementing Laneuville et al. (2018, Eq. 7):
      rho*cp*dT/dt = (1/r^2)*d/dr(r^2*[k_b*dT/dr - F_conv]) + q_Rb(r, t)
    Supports:
      - implicit Mixing-Length Theory convective flux F_conv with compositional barrier dxi_strat
        (pass theta=1.0 for L-stable Backward Euler when F_conv is active; theta=0.5 matches
        bmo_core_model._run_m3_pde_simulation exactly for purely conductive dxi_strat=inf),
      - vertical HPE distribution hpe_profile in {'uniform', 'zero', 'top_enriched', 'bottom_enriched'},
      - exact radial T(r, t) profile snapshot recording at snapshot_gyr.
    """
    dt_out = dt_myr * 1.0e6 * bm.SEC_PER_YR
    n_steps = int(round(bm.T_TOTAL_GYR * bm.SEC_PER_GYR / dt_out))
    zeta_f = np.linspace(0.0, 1.0, n_cells + 1)
    zeta_c = 0.5 * (zeta_f[:-1] + zeta_f[1:])

    T_cmb = float(p.T_cmb_0)
    T_m = float(p.T_m_0)
    h_b = float(p.h_b_0)
    xi_b = float(p.xi_b_0)
    M_b0, _, _ = es.bmo_mass_and_psi(bm.R_C + h_b, p.rho_b, p.g_b)
    f_hpe_b = 0.0 if hpe_profile == "zero" else min(0.90, p.E_hpe_0 * M_b0 / es.M_mantle_total)

    ag_cp = p.alpha_b * p.g_b / p.c_p_b
    T_L0 = p.T_cmb_0 * math.exp(-ag_cp * p.h_b_0)
    rho_cp = p.rho_b * p.c_p_b

    def T_liq(hb_v, xib_v):
        return T_L0 - p.m_p * p.rho_b * p.g_b * (hb_v - p.h_b_0) + p.m_xi * (xib_v - p.xi_b_0)

    def hpe_w(V_c):
        if hpe_profile in ("uniform", "zero"):
            w = V_c.copy()
        elif hpe_profile == "bottom_enriched":
            w = V_c * (1.0 - zeta_c) ** 2
        elif hpe_profile == "top_enriched":
            w = V_c * (zeta_c ** 2)
        else:
            raise ValueError(f"Unknown hpe_profile: {hpe_profile}")
        return w / float(np.sum(w))

    T_prof = p.T_cmb_0 * np.exp(-ag_cp * (zeta_c * h_b))
    out_Qcmb = np.empty(n_steps + 1)
    out_Tc = np.empty(n_steps + 1)
    out_Tm = np.empty(n_steps + 1)
    out_al = np.empty(n_steps + 1)
    out_t = np.linspace(0.0, bm.T_TOTAL_GYR, n_steps + 1)

    alive = True
    out_Tc[0], out_Tm[0], out_al[0] = T_cmb, T_m, 1.0
    rf0_i = bm.R_C + zeta_f * h_b
    rc0_i = 0.5 * (rf0_i[:-1] + rf0_i[1:])
    out_Qcmb[0] = (4.0 * math.pi * p.k_b * bm.R_C * rc0_i[0] / (rc0_i[0] - bm.R_C)) * (T_cmb - T_prof[0])

    snap_steps = {}
    if snapshot_gyr is not None:
        for tg in snapshot_gyr:
            snap_steps[int(round(tg / (dt_myr * 1e-3)))] = float(tg)
    snapshots = []
    if 0 in snap_steps:
        r_km = np.concatenate(([0.0], (rc0_i - bm.R_C) / 1e3, [h_b / 1e3]))
        T_vec = np.concatenate(([T_cmb], T_prof, [T_liq(h_b, xi_b)]))
        snapshots.append({
            "t_gyr": 0.0, "h_b_km": round(h_b / 1e3, 2), "T_cmb_K": round(T_cmb, 2),
            "T_liq_K": round(float(T_vec[-1]), 2), "Q_cmb_TW": round(float(out_Qcmb[0] / 1e12), 3),
            "max_T_minus_Tcmb_K": round(float(np.max(T_prof) - T_cmb), 2),
            "z_km": [round(float(x), 2) for x in r_km],
            "T_K": [round(float(x), 2) for x in T_vec],
        })

    p_dead = bm.Params(**{**bm.asdict(p), "has_bmo": False, "h_b_0": 0.0, "bmo_regime": "M1_tbl"})
    E_in_cum = 0.0
    E_rel_cum = 0.0
    max_dT_sup = 0.0
    max_loc_dxi = 0.0
    conv_steps = 0
    ke_warm = [np.zeros(n_cells - 1), 0.0, 0.0]

    for step in range(n_steps):
        t0 = step * dt_out
        t_mid = t0 + 0.5 * dt_out
        if not alive:
            y = np.array([T_cmb, T_m, 0.0, xi_b, 0.0])
            dt_sub = dt_out / 4.0
            for s in range(4):
                ts = t0 + s * dt_sub
                _, ds0 = bm.compute_bmo_state_rhs(ts, y, es, p_dead, 0.0)
                y = bm._rk4_step(ts, y, dt_sub, es, p_dead, 0.0)
                _, ds1 = bm.compute_bmo_state_rhs(ts + dt_sub, y, es, p_dead, 0.0)
                E_in_cum += 0.5 * dt_sub * ((ds0["Q_P"] - ds0["Q_R_m"] - ds0["Q_R_c"]) + (ds1["Q_P"] - ds1["Q_R_m"] - ds1["Q_R_c"]))
                E_rel_cum += 0.5 * dt_sub * ((ds0["Q_S_m"] + ds0["Q_S_c"] + ds0["Q_L_c"] + ds0["Q_G_c"]) + (ds1["Q_S_m"] + ds1["Q_S_c"] + ds1["Q_L_c"] + ds1["Q_G_c"]))
            T_cmb, T_m = float(y[0]), float(y[1])
            Q_top, _ = bm.lower_tbl_flux(T_cmb, T_m, bm.R_C, es, p_dead, 1.0)
            out_Tc[step + 1], out_Tm[step + 1], out_al[step + 1], out_Qcmb[step + 1] = T_cmb, T_m, 0.0, Q_top
            continue

        rf0 = bm.R_C + zeta_f * h_b
        rc0 = 0.5 * (rf0[:-1] + rf0[1:])
        V0 = (4.0 / 3.0) * math.pi * (rf0[1:] ** 3 - rf0[:-1] ** 3)
        Tb0 = T_liq(h_b, xi_b)
        G_bot0 = 4.0 * math.pi * p.k_b * bm.R_C * rc0[0] / (rc0[0] - bm.R_C)
        G_top0 = 4.0 * math.pi * p.k_b * rc0[-1] * rf0[-1] / (rf0[-1] - rc0[-1])
        G_int0 = 4.0 * math.pi * p.k_b * rc0[:-1] * rc0[1:] / (rc0[1:] - rc0[:-1])

        Q_R_c_mid = bm.specific_h_core(t_mid, p.c_k_core_ppm) * es.M_core
        Q_R_tot_mid = bm.specific_h_mantle(t_mid, p.f_h) * es.M_mantle_total

        def solve_for_h1(h1_try, Tm_est, Tc_est, Tp_est, ke_init):
            h1_c = max(h1_try, 0.5 * p.h_b_min)
            h_mid = 0.5 * (h_b + h1_c)
            r_b_mid = bm.R_C + h_mid
            M_b_mid, dpsi_mid, _ = es.bmo_mass_and_psi(r_b_mid, p.rho_b, p.g_b)
            area_mid = 4.0 * math.pi * r_b_mid ** 2
            dM = area_mid * p.rho_b * (h1_c - h_b)
            dfeo = 1.0 if xi_b >= p.xi_eut else p.D_FeO
            if dM < 0.0:
                xi1_t = min(max(xi_b + (-area_mid * p.rho_b * xi_b * (1.0 - dfeo) / max(M_b_mid, 1e15)) * (h1_c - h_b), 0.0), p.xi_eut)
                xi_m_t = 0.5 * (xi_b + xi1_t)
                dfeo_m = 1.0 if xi_m_t >= p.xi_eut else p.D_FeO
                xi1_c = min(max(xi_b + (-area_mid * p.rho_b * xi_m_t * (1.0 - dfeo_m) / max(M_b_mid, 1e15)) * (h1_c - h_b), 0.0), p.xi_eut)
                fh1_c = 0.0 if hpe_profile == "zero" else min(max(f_hpe_b * math.exp(p.D_rad * (dM / max(M_b_mid, 1e15))), 0.0), 1.0)
            else:
                xi1_c = xi_b
                fh1_c = 0.0 if hpe_profile == "zero" else f_hpe_b
            xi_mid = 0.5 * (xi_b + xi1_c)
            fh_mid = 0.5 * (f_hpe_b + fh1_c)
            Tb_mid = T_liq(h_mid, xi_mid)
            Tb1 = T_liq(h1_c, xi1_c)

            M_s_mid, _, _, _ = es.mantle_shell_props(r_b_mid)
            C_m_mid = M_s_mid * p.cp_1
            Q_R_b_mid = fh_mid * Q_R_tot_mid
            Q_R_m_mid = (1.0 - fh_mid) * Q_R_tot_mid
            Tm_m = 0.5 * (T_m + Tm_est)
            Q_P_mid, _, _ = bm.upper_tbl_flux(Tm_m, r_b_mid, es, p, bmo_alive=True)
            Q_top_mid, _ = bm.lower_tbl_flux(Tb_mid, Tm_m, r_b_mid, es, p, f_top_enhance)
            Tm1_c = T_m + dt_out * (Q_R_m_mid + Q_top_mid - Q_P_mid) / C_m_mid

            r_ic_m = es.solve_r_ic(0.5 * (T_cmb + Tc_est))
            C_c_eff, _, _, _, _, _ = es.core_effective_terms(r_ic_m, 0.5 * (T_cmb + Tc_est))

            rf1 = bm.R_C + zeta_f * h1_c
            rc1 = 0.5 * (rf1[:-1] + rf1[1:])
            V1 = (4.0 / 3.0) * math.pi * (rf1[1:] ** 3 - rf1[:-1] ** 3)
            dV = (4.0 / 3.0) * math.pi * (rf1 ** 3 - rf0 ** 3)
            dr_i = rc1[1:] - rc1[:-1]
            dr_b = rc1[0] - bm.R_C
            dr_t = rf1[-1] - rc1[-1]
            r_if = rf1[1:-1]
            l_i = np.minimum(r_if - bm.R_C, rf1[-1] - r_if)
            Q_R_cells = Q_R_b_mid * hpe_w(0.5 * (V0 + V1))
            adv = rho_cp * dV[1:-1] / dt_out

            Tc_k = Tc_est
            Tp_k = Tp_est.copy()
            ke_i = ke_init[0].copy()
            ke_b = float(ke_init[1])
            ke_t = float(ke_init[2])
            mlt_on = math.isfinite(dxi_strat)
            th = 1.0 if mlt_on else theta
            om = 1.0 - th
            n_inner = 14 if mlt_on else 1

            for _ in range(n_inner):
                if mlt_on:
                    comp_g = (p.beta_FeO / p.alpha_b) * (dxi_strat / max(h1_c, 1.0e3))
                    ad_i = ag_cp * 0.5 * (Tp_k[:-1] + Tp_k[1:])
                    ex_i = np.maximum(0.0, (Tp_k[:-1] - Tp_k[1:]) / dr_i - (ad_i + comp_g))
                    ke_i_n = np.minimum(2.0e5, rho_cp * (l_i ** 2) * np.sqrt(p.alpha_b * p.g_b * ex_i))
                    ad_b = ag_cp * 0.5 * (Tc_k + Tp_k[0])
                    ex_b = max(0.0, (Tc_k - Tp_k[0]) / dr_b - (ad_b + comp_g))
                    ke_b_n = min(2.0e5, rho_cp * (0.5 * dr_b) ** 2 * math.sqrt(p.alpha_b * p.g_b * ex_b))
                    ad_t = ag_cp * 0.5 * (Tp_k[-1] + Tb1)
                    ex_t = max(0.0, (Tp_k[-1] - Tb1) / dr_t - (ad_t + comp_g))
                    ke_t_n = min(2.0e5, rho_cp * (0.5 * dr_t) ** 2 * math.sqrt(p.alpha_b * p.g_b * ex_t))
                    ke_i = 0.5 * ke_i + 0.5 * ke_i_n
                    ke_b = 0.5 * ke_b + 0.5 * ke_b_n
                    ke_t = 0.5 * ke_t + 0.5 * ke_t_n
                else:
                    comp_g = 0.0
                    ad_i = np.zeros(n_cells - 1)
                    ad_b = 0.0
                    ad_t = 0.0

                Gb_e = 4.0 * math.pi * ke_b * bm.R_C * rc1[0] / dr_b
                G_bot1 = 4.0 * math.pi * p.k_b * bm.R_C * rc1[0] / dr_b + Gb_e
                Q_th_b = Gb_e * (ad_b + comp_g) * dr_b

                Gt_e = 4.0 * math.pi * ke_t * rc1[-1] * rf1[-1] / dr_t
                G_top1 = 4.0 * math.pi * p.k_b * rc1[-1] * rf1[-1] / dr_t + Gt_e
                Q_th_t = Gt_e * (ad_t + comp_g) * dr_t

                Gi_e = 4.0 * math.pi * ke_i * rc1[:-1] * rc1[1:] / dr_i
                G_int1 = 4.0 * math.pi * p.k_b * rc1[:-1] * rc1[1:] / dr_i + Gi_e
                Q_th_i = Gi_e * (ad_i + comp_g) * dr_i

                Msys = n_cells + 1
                a = np.zeros(Msys)
                b = np.zeros(Msys)
                c = np.zeros(Msys)
                d = np.zeros(Msys)
                b[0] = C_c_eff / dt_out + th * G_bot1
                c[0] = -th * G_bot1
                d[0] = (C_c_eff / dt_out) * T_cmb + Q_R_c_mid + th * Q_th_b - om * G_bot0 * (T_cmb - T_prof[0])

                b[1:] = rho_cp * V1 / dt_out
                d[1:] = rho_cp * V0 * T_prof / dt_out + Q_R_cells
                a[1] -= th * G_bot1
                b[1] += th * G_bot1
                d[1] += om * G_bot0 * (T_cmb - T_prof[0]) - th * Q_th_b

                b[1:-1] += th * G_int1 - 0.5 * th * adv
                c[1:-1] -= th * G_int1 + 0.5 * th * adv
                d[1:-1] += th * Q_th_i - om * G_int0 * (T_prof[:-1] - T_prof[1:]) + 0.5 * om * adv * (T_prof[:-1] + T_prof[1:])

                a[2:] -= th * G_int1 - 0.5 * th * adv
                b[2:] += th * G_int1 + 0.5 * th * adv
                d[2:] -= th * Q_th_i - om * G_int0 * (T_prof[:-1] - T_prof[1:]) + 0.5 * om * adv * (T_prof[:-1] + T_prof[1:])

                b[-1] += th * G_top1
                d[-1] += (th * G_top1 * Tb1 + th * Q_th_t - om * G_top0 * (T_prof[-1] - Tb0)
                          + (rho_cp * dV[-1] / dt_out) * (th * Tb1 + om * Tb0))

                X = bm._solve_tridiag(a, b, c, d)
                Tc_n, Tp_n = float(X[0]), X[1:]
                if max(abs(Tc_n - Tc_k), float(np.max(np.abs(Tp_n - Tp_k)))) < 1.0e-7:
                    Tc_k, Tp_k = Tc_n, Tp_n
                    break
                Tc_k, Tp_k = Tc_n, Tp_n

            Q_cmb_s = th * (G_bot1 * (Tc_k - Tp_k[0]) - Q_th_b) + om * G_bot0 * (T_cmb - T_prof[0])
            Q_ctop_s = th * (G_top1 * (Tp_k[-1] - Tb1) - Q_th_t) + om * G_top0 * (T_prof[-1] - Tb0)
            drho_xi = p.rho_b * p.beta_FeO * xi_mid * (1.0 - (1.0 if xi_mid >= p.xi_eut else p.D_FeO))
            denom_LG = area_mid * (p.rho_b * Tb_mid * p.delta_S_m + drho_xi * dpsi_mid)
            Q_LG = denom_LG * (-(h1_c - h_b) / dt_out)
            F_res = Q_LG + Q_ctop_s - Q_top_mid
            has_conv = bool(np.any(ke_i > 1e-6) or ke_b > 1e-6 or ke_t > 1e-6)
            return F_res, (h1_c, xi1_c, fh1_c, Tm1_c, Tc_k, Tp_k, Tb1, Q_P_mid, Q_top_mid, Q_cmb_s,
                           Q_R_m_mid, Q_R_b_mid, Q_LG, C_m_mid, C_c_eff, V1, dV, rc1, rf1, has_conv, [ke_i, ke_b, ke_t], th, om)

        h_a = h_b
        Fa, pk = solve_for_h1(h_a, T_m, T_cmb, T_prof, ke_warm)
        h_c = max(h_b - 500.0, 0.5 * p.h_b_min)
        Fb, pk = solve_for_h1(h_c, pk[3], pk[4], pk[5], pk[20])
        for _ in range(12):
            if abs(Fb) < 1.0e3:
                break
            ds = Fb - Fa
            if abs(ds) < 1e-30:
                break
            h_n = max(min(h_c - Fb * (h_c - h_a) / ds, h_b + 50.0e3), 0.5 * p.h_b_min)
            h_a, Fa = h_c, Fb
            h_c = h_n
            Fb, pk = solve_for_h1(h_c, pk[3], pk[4], pk[5], pk[20])

        (h1, xi1, fh1, Tm1, Tc1, Tp1, Tb1, Q_P_mid, Q_top_mid, Q_cmb_s, Q_R_m_mid, Q_R_b_mid,
         Q_LG, C_m_mid, C_c_eff, V1, dV, rc1, rf1, has_conv, ke_warm, th_used, om_used) = pk
        if has_conv:
            conv_steps += 1

        dT_sup = max(0.0, (Tc1 - Tb1) - Tc1 * (1.0 - math.exp(-ag_cp * h1)))
        max_dT_sup = max(max_dT_sup, dT_sup)
        grads = np.concatenate(([(Tc1 - Tp1[0]) / (rc1[0] - bm.R_C)],
                                (Tp1[:-1] - Tp1[1:]) / (rc1[1:] - rc1[:-1]),
                                [(Tp1[-1] - Tb1) / (rf1[-1] - rc1[-1])]))
        Tf_all = np.concatenate(([0.5 * (Tc1 + Tp1[0])], 0.5 * (Tp1[:-1] + Tp1[1:]), [0.5 * (Tp1[-1] + Tb1)]))
        max_loc_dxi = max(max_loc_dxi, (p.alpha_b / p.beta_FeO) * float(np.max(np.maximum(0.0, grads - ag_cp * Tf_all))) * h1)

        dE_b = rho_cp * (float(np.sum(V1 * Tp1)) - float(np.sum(V0 * T_prof))) - rho_cp * dV[-1] * (th_used * Tb1 + om_used * Tb0)
        Q_Sb = -dE_b / dt_out
        Q_Sm = C_m_mid * (-(Tm1 - T_m) / dt_out)
        Q_Sc = C_c_eff * (-(Tc1 - T_cmb) / dt_out)
        E_in_cum += dt_out * (Q_P_mid - Q_R_m_mid - Q_R_b_mid - Q_R_c_mid)
        E_rel_cum += dt_out * (Q_Sm + Q_Sb + Q_LG + Q_Sc)

        T_cmb, T_m, h_b, xi_b, f_hpe_b, T_prof = Tc1, Tm1, h1, xi1, fh1, Tp1
        if h_b <= p.h_b_min:
            alive = False
            h_b = 0.0
            f_hpe_b = 0.0
        out_Tc[step + 1], out_Tm[step + 1], out_al[step + 1], out_Qcmb[step + 1] = T_cmb, T_m, 1.0 if alive else 0.0, Q_cmb_s

        if (step + 1) in snap_steps and alive:
            r_km = np.concatenate(([0.0], (rc1 - bm.R_C) / 1e3, [h_b / 1e3]))
            T_vec = np.concatenate(([T_cmb], T_prof, [Tb1]))
            snapshots.append({
                "t_gyr": snap_steps[step + 1], "h_b_km": round(h_b / 1e3, 2),
                "T_cmb_K": round(T_cmb, 2), "T_liq_K": round(float(Tb1), 2),
                "Q_cmb_TW": round(float(Q_cmb_s / 1e12), 3),
                "max_T_minus_Tcmb_K": round(float(np.max(T_prof) - T_cmb), 2),
                "z_km": [round(float(x), 2) for x in r_km],
                "T_K": [round(float(x), 2) for x in T_vec],
            })

    return {
        "t": out_t, "Q_cmb": out_Qcmb, "T_cmb": out_Tc, "T_m": out_Tm, "alive": out_al,
        "energy_err": abs(E_in_cum - E_rel_cum) / max(abs(E_in_cum), 1.0),
        "max_dT_superad_K": max_dT_sup,
        "max_bulk_buoyancy_frac": p.alpha_b * max_dT_sup,
        "min_bulk_dxi_to_stabilize": (p.alpha_b / p.beta_FeO) * max_dT_sup,
        "max_local_dxi_needed": max_loc_dxi,
        "conv_active_steps": conv_steps,
        "snapshots": snapshots,
    }


def _run_static_adiabatic_cap_ref(p: bm.Params, es: bm.EarthStructure, dt_myr: float = 2.5):
    """Diagnostic-only reproduction of the un-evolved static adiabatic-flux cap for comparison in Fig 4."""
    dt_out = dt_myr * 1.0e6 * bm.SEC_PER_YR
    n_steps = int(round(bm.T_TOTAL_GYR * bm.SEC_PER_GYR / dt_out))
    ag_cp = p.alpha_b * p.g_b / p.c_p_b
    T_cmb, T_m, h_b, xi_b = float(p.T_cmb_0), float(p.T_m_0), float(p.h_b_0), float(p.xi_b_0)
    M_b0, _, _ = es.bmo_mass_and_psi(bm.R_C + h_b, p.rho_b, p.g_b)
    f_hpe_b = min(0.90, p.E_hpe_0 * M_b0 / es.M_mantle_total)
    p_dead = bm.Params(**{**bm.asdict(p), "has_bmo": False, "h_b_0": 0.0, "bmo_regime": "M1_tbl"})

    out_t = np.linspace(0.0, bm.T_TOTAL_GYR, n_steps + 1)
    out_Q = np.empty(n_steps + 1)
    out_Tc = np.empty(n_steps + 1)
    out_Tm = np.empty(n_steps + 1)
    out_al = np.empty(n_steps + 1)

    def rhs(t_s, y):
        Tc, Tm, hb, xib, fhb = y
        if hb <= p.h_b_min:
            dy, ds = bm.compute_bmo_state_rhs(t_s, np.array([Tc, Tm, 0.0, xib, 0.0]), es, p_dead, 0.0)
            return dy, ds["Q_cmb"]
        rb = bm.R_C + hb
        eta_b = math.exp(-ag_cp * hb)
        Tb = Tc * eta_b
        M_b, dpsi, _ = es.bmo_mass_and_psi(rb, p.rho_b, p.g_b)
        M_s, _, _, _ = es.mantle_shell_props(rb)
        C_m = M_s * p.cp_1
        Q_R_tot = bm.specific_h_mantle(t_s, p.f_h) * es.M_mantle_total
        Q_R_b = fhb * Q_R_tot
        Q_R_m = (1.0 - fhb) * Q_R_tot
        Q_R_c = bm.specific_h_core(t_s, p.c_k_core_ppm) * es.M_core
        Q_P, _, _ = bm.upper_tbl_flux(Tm, rb, es, p, bmo_alive=True)
        Q_top, _ = bm.lower_tbl_flux(Tb, Tm, rb, es, p, 1.0)
        r_ic = es.solve_r_ic(Tc)
        C_c, _, _, _, _, _ = es.core_effective_terms(r_ic, Tc)
        Q_cond_cap = 4.0 * math.pi * bm.R_C * rb * p.k_b * max(Tc - Tb, 0.0) / max(hb, 1.0e3)
        Q_cmb = min(Q_cond_cap, Q_top - Q_R_b)
        dTc = (Q_R_c - Q_cmb) / C_c
        dfeo = 1.0 if xib >= p.xi_eut else p.D_FeO
        area = 4.0 * math.pi * rb ** 2
        drho_xi = p.rho_b * p.beta_FeO * xib * (1.0 - dfeo)
        C_S_b = M_b * p.c_p_b * 0.5 * (1.0 + eta_b)
        denom = area * (p.rho_b * Tb * p.delta_S_m + drho_xi * dpsi)
        dh = -(Q_top - Q_cmb - Q_R_b + C_S_b * dTc) / max(denom, 1.0e20)
        dxi = (-area * p.rho_b * xib * (1.0 - dfeo) / max(M_b, 1e15)) * dh if dh < 0.0 else 0.0
        dfh = (p.D_rad * fhb * area * p.rho_b / max(M_b, 1e15)) * dh if dh < 0.0 else 0.0
        dTm = (Q_R_m + Q_top - Q_P) / C_m
        return np.array([dTc, dTm, dh, dxi, dfh]), Q_cmb

    y = np.array([T_cmb, T_m, h_b, xi_b, f_hpe_b])
    _, q0 = rhs(0.0, y)
    out_Tc[0], out_Tm[0], out_al[0], out_Q[0] = y[0], y[1], 1.0, q0
    for step in range(n_steps):
        t0 = step * dt_out
        k1, _ = rhs(t0, y)
        k2, _ = rhs(t0 + 0.5 * dt_out, y + 0.5 * dt_out * k1)
        k3, _ = rhs(t0 + 0.5 * dt_out, y + 0.5 * dt_out * k2)
        k4, _ = rhs(t0 + dt_out, y + dt_out * k3)
        y = y + (dt_out / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if y[2] <= p.h_b_min:
            y[2] = 0.0
            y[4] = 0.0
        _, q1 = rhs(t0 + dt_out, y)
        out_Tc[step + 1], out_Tm[step + 1], out_al[step + 1], out_Q[step + 1] = y[0], y[1], 1.0 if y[2] > 0.0 else 0.0, q1
    return out_t, out_Q, out_Tc, out_Tm, out_al


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    es = bm.EarthStructure(n_core=400, n_mantle=400)

    base_kw = dict(T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600.0e3, D_FeO=0.50, delta_S_m=652.0, m_p=4.0e-9)
    p_sol = bm.Params(**{**base_kw, "has_bmo": False, "h_b_0": 0.0})
    r_sol = bm.run_simulation(p_sol, dt_myr=2.5, es=es)

    # 1. Primordial HPE enrichment sweep (using unified bm.run_simulation with E_hpe_0!)
    hpe_rows = []
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 3.0), ("M2a_pc", 4.0), ("M3_strat", 1.0)]:
        for E_hpe in [1.0, 2.0, 3.0, 4.0, 5.0]:
            p = bm.Params(**base_kw, bmo_regime=reg, f_pc_total=f_pc, D_rad=0.05, E_hpe_0=E_hpe)
            r = bm.run_simulation(p, dt_myr=2.5, es=es)
            t_a = r["t_gyr"]
            Qc = r["Q_cmb"]
            am = r["bmo_alive"] > 0.5
            tf = float(t_a[np.where(am)[0][-1]]) if np.any(am) else 0.0
            fh0 = float(r["f_hpe_b"][0])
            Q_Rb_0 = float(r["Q_R_b"][0] / 1e12)
            min_Q = float(np.min(Qc[am]) / 1e12) if np.any(am) else float("nan")
            mean_b = float(np.trapezoid(Qc[am], t_a[am]) / (t_a[am][-1] - t_a[am][0])) if np.sum(am) >= 2 else float("nan")
            mean_s = float(np.trapezoid(r_sol["Q_cmb"][am], t_a[am]) / (t_a[am][-1] - t_a[am][0])) if np.sum(am) >= 2 else float("nan")
            hpe_rows.append({
                "regime": reg, "f_pc": f_pc, "E_HPE_0": E_hpe, "f_hpe_b0": round(fh0, 4),
                "Q_Rb_0_TW": round(Q_Rb_0, 2), "Q_cmb_0_TW": round(float(Qc[0] / 1e12), 2),
                "min_Qcmb_TW": round(min_Q, 2), "reversal": bool(min_Q < 0.0),
                "R_life": round(mean_b / max(mean_s, 1e9), 4),
                "t_freeze_gyr": round(tf, 3), "T_cmb_now": round(float(r["T_cmb"][-1]), 1),
            })

    # 2. Earth-calibrated lower-viscosity solid control check
    cal_kw = dict(T_cmb_0=5400.0, T_m_0=2250.0, h_b_0=600.0e3, D_FeO=0.50, delta_S_m=652.0, m_p=4.0e-9,
                  eta_m0=1.5e14, f_mu_um=20.0, f_nu_lm=3.0)
    cal_sol = bm.run_simulation(bm.Params(**{**cal_kw, "has_bmo": False, "h_b_0": 0.0}), dt_myr=2.5, es=es)
    cal_summary = {
        "solid_ctrl_Q_P_now_TW": float(cal_sol["Q_P"][-1] / 1e12),
        "solid_ctrl_Q_cmb_now_TW": float(cal_sol["Q_cmb"][-1] / 1e12),
        "solid_ctrl_T_cmb_now_K": float(cal_sol["T_cmb"][-1]),
        "solid_ctrl_T_m_now_K": float(cal_sol["T_m"][-1]),
        "solid_ctrl_r_ic_now_km": float(cal_sol["r_ic"][-1] / 1e3),
        "solid_ctrl_E_Phi_now_MWK": float(cal_sol["E_Phi"][-1] / 1e6),
        "cases": [],
    }
    for reg, f_pc in [("M1_tbl", 1.0), ("M2a_pc", 2.0), ("M2a_pc", 3.0), ("M2a_pc", 4.0), ("M2a_pc", 7.0), ("M3_strat", 1.0)]:
        s = bm.summarize_pair(bm.Params(**cal_kw, bmo_regime=reg, f_pc_total=f_pc, D_rad=1.0), dt_myr=2.5, es=es)
        cal_summary["cases"].append({
            "reg": reg, "f_pc": f_pc, "R_0": round(s["R_0"], 3), "R_life": round(s["R_life_mean"], 3),
            "R_same": round(s["R_same_mean"], 3), "R_same_max": round(s["R_same_max"], 3),
            "t_freeze": round(s["t_freeze_gyr"], 3), "t_cross": s["t_cross_gyr"],
            "dT45_diff": round(s["dT_core_45_bmo_K"] - s["dT_core_45_sol_K"], 1),
            "r_ic_bmo": round(s["r_ic_now_bmo_km"], 1), "class": s["class"],
        })

    # 3. M3_strat PDE physical sensitivity checks
    m3_kb_sweep = []
    for kb in [2.0, 4.0, 8.0, 12.0, 16.0, 32.0, 64.0]:
        s = bm.summarize_pair(bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=kb), dt_myr=2.5, es=es)
        m3_kb_sweep.append({
            "k_b": kb, "R_0": round(s["R_0"], 4), "R_life": round(s["R_life_mean"], 4),
            "R_same": round(s["R_same_mean"], 4), "R_same_max": round(s["R_same_max"], 4),
            "min_Qcmb_TW": round(s["min_Qcmb_life_TW"], 3), "t_freeze_gyr": round(s["t_freeze_gyr"], 3),
            "t_cross_gyr": s["t_cross_gyr"], "T_cmb_now": round(s["T_cmb_now_bmo"], 1),
            "energy_err": s["energy_err_bmo"], "class": s["class"],
        })

    m3_hstrat_sweep = []
    for f_st in [0.02, 0.1, 0.2, 0.5, 0.8, 1.0]:
        s = bm.summarize_pair(bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=8.0, h_strat_frac=f_st), dt_myr=2.5, es=es)
        m3_hstrat_sweep.append({
            "h_strat_frac": f_st, "R_0": round(s["R_0"], 4), "R_life": round(s["R_life_mean"], 4),
            "R_same": round(s["R_same_mean"], 4), "R_same_max": round(s["R_same_max"], 4),
            "min_Qcmb_TW": round(s["min_Qcmb_life_TW"], 3), "t_freeze_gyr": round(s["t_freeze_gyr"], 3),
            "t_cross_gyr": s["t_cross_gyr"], "T_cmb_now": round(s["T_cmb_now_bmo"], 1),
            "energy_err": s["energy_err_bmo"], "class": s["class"],
        })

    m3_init_sweep = []
    for mode in ["adiabat", "steady_cond", "isothermal"]:
        s = bm.summarize_pair(bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=8.0, m3_init_mode=mode), dt_myr=2.5, es=es)
        m3_init_sweep.append({
            "init_mode": mode, "R_0": round(s["R_0"], 4), "R_life": round(s["R_life_mean"], 4),
            "R_same": round(s["R_same_mean"], 4), "R_same_max": round(s["R_same_max"], 4),
            "min_Qcmb_TW": round(s["min_Qcmb_life_TW"], 3), "t_freeze_gyr": round(s["t_freeze_gyr"], 3),
            "T_cmb_now": round(s["T_cmb_now_bmo"], 1), "energy_err": s["energy_err_bmo"],
        })

    # 3b. M3_strat N=4000 ensemble sensitivity variants (fixed k_b=8, and partial h_strat_frac in [0.2, 1.0])
    rng_m3 = np.random.default_rng(20261227)
    N = 4000
    T_cmb_0 = rng_m3.uniform(4800.0, 5900.0, N)
    T_m_0 = rng_m3.uniform(1950.0, 2550.0, N)
    h_b_0 = rng_m3.uniform(200.0, 1000.0, N) * 1e3
    D_FeO = rng_m3.uniform(0.15, 0.85, N)
    D_rad = 10.0 ** rng_m3.uniform(-2.0, 0.0, N)
    delta_S_m = rng_m3.uniform(300.0, 700.0, N)
    m_p = rng_m3.uniform(3.0, 8.0, N) * 1e-9
    m_xi = rng_m3.uniform(-1000.0, -300.0, N)
    alpha_b = rng_m3.uniform(0.8, 1.8, N) * 1e-5
    m_ad_0 = alpha_b * (T_cmb_0 - 300.0) / (5500.0 * 1000.0)
    m_p = np.where(m_ad_0 < m_p + 1.0e-9, np.maximum(2.0e-9, m_ad_0 - 1.5e-9), m_p)
    f_nu_lm = 10.0 ** rng_m3.uniform(0.0, 2.0, N)
    k_2 = rng_m3.uniform(4.0, 15.0, N)
    k_b_var = rng_m3.uniform(4.0, 16.0, N)
    h_st_var = rng_m3.uniform(0.2, 1.0, N)
    c_k = rng_m3.uniform(0.0, 40.0, N)
    beta_m = rng_m3.choice([0.1, 0.2, 1.0 / 3.0], N)
    par_base = {
        "T_cmb_0": T_cmb_0, "T_m_0": T_m_0, "h_b_0": h_b_0, "xi_b_0": np.full(N, 0.08),
        "D_FeO": D_FeO, "D_rad": D_rad, "delta_S_m": delta_S_m, "m_p": m_p,
        "m_xi": m_xi, "alpha_b": alpha_b, "f_nu_lm": f_nu_lm, "k_2": k_2,
        "f_pc_total": np.ones(N), "c_k_core_ppm": c_k, "beta_m": beta_m,
    }
    rs_m3 = ref.vec_run(es, par_base, False, "M1_tbl", dt_myr=10.0)
    QS_m3 = np.array([x[0] for x in rs_m3["Q_hist"]])
    m3_ens_variants = {}
    for vname, kb_arr, fst_arr in [
        ("full_kb8_fixed", np.full(N, 8.0), np.ones(N)),
        ("partial_hstrat_0p2_1p0_kb4_16", k_b_var, h_st_var),
    ]:
        rb_v = ref.vec_run_m3_pde(es, {**par_base, "k_b": kb_arr, "h_strat_frac": fst_arr}, dt_myr=10.0, n_cells=24)
        QB_v = np.array([x[0] for x in rb_v["Q_hist"]])
        AL_v = np.array([x[1] for x in rb_v["Q_hist"]])
        QSA_v = np.array([x[2] for x in rb_v["Q_hist"]])
        cnt_v = np.sum(AL_v, axis=0)
        w_v = np.where(AL_v, 1.0, 0.0)
        w_v[0] = np.where(cnt_v >= 2, 0.5, w_v[0])
        last_v = np.maximum(cnt_v - 1, 0)
        w_v[last_v, np.arange(N)] = np.where(cnt_v >= 2, 0.5, w_v[last_v, np.arange(N)])
        Rl_v = np.where(cnt_v >= 2, np.sum(w_v * QB_v, axis=0) / np.maximum(np.sum(w_v * QS_m3, axis=0), 1e9), np.nan)
        Rs_v = np.where(cnt_v >= 2, np.sum(w_v * QB_v, axis=0) / np.maximum(np.sum(w_v * QSA_v, axis=0), 1e9), np.nan)
        ev_v = np.any(AL_v & (QB_v > QSA_v), axis=0)
        m3_ens_variants[vname] = {
            "N": N,
            "frac_Rlife_lt_1": float(np.mean(Rl_v < 1.0)),
            "Rlife_q16_q50_q84": [float(x) for x in np.nanpercentile(Rl_v, [16, 50, 84])],
            "frac_Rsame_mean_lt_1": float(np.mean(Rs_v < 1.0)),
            "Rsame_mean_q16_q50_q84": [float(x) for x in np.nanpercentile(Rs_v, [16, 50, 84])],
            "frac_ever_Rsame_gt_1": float(np.mean(ev_v)),
            "frac_reversal": float(np.mean(rb_v["min_Qcmb"] < 0.0)),
            "t_freeze_q16_q50_q84": [float(x) for x in np.nanpercentile(rb_v["t_freeze"], [16, 50, 84])],
        }

    # 3c. Implicit Laneuville et al. (2018, Eq. 7) MLT (F_conv) & Ledoux stability sweep
    p_m3_base = bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=8.0)

    def summarize_ext(res_ext):
        al = res_ext["alive"] > 0.5
        t_al = res_ext["t"][al]
        qb = float(np.trapezoid(res_ext["Q_cmb"][al], t_al) / (t_al[-1] - t_al[0]))
        qs = float(np.trapezoid(r_sol["Q_cmb"][al], t_al) / (t_al[-1] - t_al[0]))
        qsa = np.array([bm.lower_tbl_flux(float(res_ext["T_cmb"][i]), float(res_ext["T_m"][i]), bm.R_C, es, p_sol, 1.0)[0] for i in np.where(al)[0]])
        qsa_m = float(np.trapezoid(qsa, t_al) / (t_al[-1] - t_al[0]))
        return {
            "R_life": round(qb / qs, 4),
            "R_same": round(qb / qsa_m, 4),
            "R_same_max": round(float(np.max(res_ext["Q_cmb"][al] / qsa)), 4),
            "min_Qcmb_TW": round(float(np.min(res_ext["Q_cmb"][al]) / 1e12), 3),
            "t_freeze_gyr": round(float(t_al[-1]), 3),
            "T_cmb_now": round(float(res_ext["T_cmb"][-1]), 1),
            "conv_active_steps": int(res_ext["conv_active_steps"]),
            "max_dT_superad_K": round(float(res_ext["max_dT_superad_K"]), 2),
            "max_bulk_buoyancy_frac": round(float(res_ext["max_bulk_buoyancy_frac"]), 5),
            "min_bulk_dxi_to_stabilize": round(float(res_ext["min_bulk_dxi_to_stabilize"]), 5),
            "max_local_dxi_needed": round(float(res_ext["max_local_dxi_needed"]), 5),
            "energy_err": float(res_ext["energy_err"]),
        }

    m3_mlt_sweep = []
    for dxi in [float("inf"), 0.05, 0.02, 0.015, 0.01, 0.005, 0.002, 0.0]:
        re = _run_m3_extended_pde(p_m3_base, es, dxi_strat=dxi, dt_myr=2.5, n_cells=32, theta=1.0)
        row = summarize_ext(re)
        row["dxi_strat"] = "inf" if not math.isfinite(dxi) else float(dxi)
        m3_mlt_sweep.append(row)

    # 3d. Vertical HPE profile sensitivity inside purely conductive M3_strat (Crank-Nicolson, theta=0.5)
    m3_hpe_profile_sweep = []
    m3_temp_snapshots = []
    snap_times = [0.0, 0.4, 0.8, 1.5, 2.2, 2.8, 3.2]
    for hprof in ["zero", "top_enriched", "uniform", "bottom_enriched"]:
        sn = snap_times if hprof == "uniform" else None
        re = _run_m3_extended_pde(p_m3_base, es, dxi_strat=float("inf"), hpe_profile=hprof,
                                  dt_myr=2.5, n_cells=32, theta=0.5, snapshot_gyr=sn)
        row = summarize_ext(re)
        row["hpe_profile"] = hprof
        m3_hpe_profile_sweep.append(row)
        if hprof == "uniform":
            m3_temp_snapshots = re["snapshots"]

    # 3e. 2D (k_b, h_b_0) conductive-vs-radiogenic phase map (dt=5 Myr, D_rad=1.0)
    m3_kb_hb0_map = []
    for h_km in [100, 200, 300, 450, 600, 800, 1000]:
        for kb in [2.0, 4.0, 8.0, 12.0, 16.0, 24.0]:
            pm = bm.Params(**{**base_kw, "h_b_0": h_km * 1e3}, bmo_regime="M3_strat", D_rad=1.0, k_b=kb)
            sm = bm.summarize_pair(pm, dt_myr=5.0, es=es)
            m3_kb_hb0_map.append({
                "h_b_0_km": int(h_km), "k_b": float(kb),
                "R_life": round(sm["R_life_mean"], 4), "R_same": round(sm["R_same_mean"], 4),
                "R_same_max": round(sm["R_same_max"], 4),
                "min_Qcmb_TW": round(sm["min_Qcmb_life_TW"], 3),
                "t_freeze_gyr": round(sm["t_freeze_gyr"], 3),
                "T_cmb_now": round(sm["T_cmb_now_bmo"], 1),
                "class": sm["class"],
            })

    # 3f. Diagnostic static adiabatic-flux cap reference curve (for Fig 4 visual comparison only)
    st_t, st_Q, st_Tc, st_Tm, st_al = _run_static_adiabatic_cap_ref(p_m3_base, es, dt_myr=2.5)
    st_mask = st_al > 0.5
    st_qsa = np.array([bm.lower_tbl_flux(float(st_Tc[i]), float(st_Tm[i]), bm.R_C, es, p_sol, 1.0)[0] for i in np.where(st_mask)[0]])
    st_qb = float(np.trapezoid(st_Q[st_mask], st_t[st_mask]) / (st_t[st_mask][-1] - st_t[st_mask][0]))
    st_qs = float(np.trapezoid(r_sol["Q_cmb"][st_mask], st_t[st_mask]) / (st_t[st_mask][-1] - st_t[st_mask][0]))
    st_qsam = float(np.trapezoid(st_qsa, st_t[st_mask]) / (st_t[st_mask][-1] - st_t[st_mask][0]))
    m3_static_cap_ref = {
        "note": "Diagnostic-only reproduction of the un-evolved static adiabatic-flux cap for Fig 4 contrast",
        "R_life": round(st_qb / st_qs, 4),
        "R_same": round(st_qb / st_qsam, 4),
        "t_freeze_gyr": round(float(st_t[st_mask][-1]), 3),
        "t_gyr": [round(float(x), 4) for x in st_t[::4]],
        "Q_cmb_TW": [round(float(x / 1e12), 4) for x in st_Q[::4]],
    }

    # 3g. Conductive/stratified BMO beneath a permeable phase-change solid mantle (f_pc = 1..7)
    m3_permeable_fpc_sweep = []
    for kb in [8.0, 16.0]:
        pkb = bm.Params(**base_kw, bmo_regime="M3_strat", D_rad=1.0, k_b=kb)
        for fpc in [1.0, 2.0, 3.0, 4.0, 7.0]:
            re = _run_m3_extended_pde(pkb, es, dxi_strat=float("inf"), dt_myr=2.5, n_cells=32, theta=0.5, f_top_enhance=fpc)
            row = summarize_ext(re)
            row["k_b"] = float(kb)
            row["f_top_enhance"] = float(fpc)
            row["dT45_diff_K"] = round(float(r_sol["T_cmb"][-1] - re["T_cmb"][-1]), 1)
            m3_permeable_fpc_sweep.append(row)

    # 4. Exact vec vs scalar audit across M1_tbl, M2a_pc, and M3_strat PDE
    rng = np.random.default_rng(20261225)
    errs = {}
    for reg in ["M1_tbl", "M2a_pc", "M3_strat"]:
        T_cmb_0 = rng.uniform(4800.0, 5900.0, N)
        T_m_0 = rng.uniform(1950.0, 2550.0, N)
        h_b_0 = rng.uniform(200.0, 1000.0, N) * 1e3
        D_FeO = rng.uniform(0.15, 0.85, N)
        D_rad = 10.0 ** rng.uniform(-2.0, 0.0, N)
        delta_S_m = rng.uniform(300.0, 700.0, N)
        m_p = rng.uniform(3.0, 8.0, N) * 1e-9
        m_xi = rng.uniform(-1000.0, -300.0, N)
        alpha_b = rng.uniform(0.8, 1.8, N) * 1e-5
        m_ad_0 = alpha_b * (T_cmb_0 - 300.0) / (5500.0 * 1000.0)
        m_p = np.where(m_ad_0 < m_p + 1.0e-9, np.maximum(2.0e-9, m_ad_0 - 1.5e-9), m_p)
        f_nu_lm = 10.0 ** rng.uniform(0.0, 2.0, N)
        k_2 = rng.uniform(4.0, 15.0, N)
        f_pc_total = rng.uniform(1.5, 5.0, N) if reg == "M2a_pc" else np.ones(N)
        c_k = rng.uniform(0.0, 40.0, N)
        beta_m = rng.choice([0.1, 0.2, 1.0 / 3.0], N)
        k_b = rng.uniform(4.0, 16.0, N) if reg == "M3_strat" else np.full(N, 8.0)
        par_sub = {k: v[[0, 500]] for k, v in dict(
            T_cmb_0=T_cmb_0, T_m_0=T_m_0, h_b_0=h_b_0, xi_b_0=np.full(N, 0.08),
            D_FeO=D_FeO, D_rad=D_rad, delta_S_m=delta_S_m, m_p=m_p,
            m_xi=m_xi, alpha_b=alpha_b, f_nu_lm=f_nu_lm, k_2=k_2, k_b=k_b,
            f_pc_total=f_pc_total, c_k_core_ppm=c_k, beta_m=beta_m,
            h_strat_frac=np.ones(N),
        ).items()}
        if reg == "M3_strat":
            rb = ref.vec_run_m3_pde(es, par_sub, dt_myr=10.0, n_cells=24)
        else:
            rb = ref.vec_run(es, par_sub, True, reg, dt_myr=10.0)
        for idx_l, j in enumerate([0, 500]):
            pj = bm.Params(
                T_cmb_0=float(T_cmb_0[j]), T_m_0=float(T_m_0[j]), h_b_0=float(h_b_0[j]),
                has_bmo=True, D_FeO=float(D_FeO[j]), D_rad=float(D_rad[j]),
                delta_S_m=float(delta_S_m[j]), m_p=float(m_p[j]), m_xi=float(m_xi[j]),
                alpha_b=float(alpha_b[j]), f_nu_lm=float(f_nu_lm[j]), k_2=float(k_2[j]),
                k_b=float(k_b[j]), m3_n_cells=24,
                bmo_regime=reg, f_pc_total=float(f_pc_total[j]),
                c_k_core_ppm=float(c_k[j]), beta_m=float(beta_m[j]),
            )
            rj_10 = bm.run_simulation(pj, dt_myr=10.0, es=es, adaptive_substeps=False)
            pj_fine = bm.Params(**{**bm.asdict(pj), "m3_n_cells": 32})
            rj_2p5 = bm.run_simulation(pj_fine, dt_myr=2.5, es=es, adaptive_substeps=True)
            errs[f"{reg}_j{j}"] = {
                "vec10_vs_scalar10_dTcmb": float(abs(rb["T_cmb_now"][idx_l] - rj_10["T_cmb"][-1])),
                "vec10_vs_scalar2p5_dTcmb": float(abs(rb["T_cmb_now"][idx_l] - rj_2p5["T_cmb"][-1])),
                "vec10_vs_scalar10_Q0": float(abs(rb["Q_cmb_0"][idx_l] - rj_10["Q_cmb"][0])),
            }

    out = {
        "primordial_HPE_sweep": hpe_rows,
        "earth_calibrated_suite": cal_summary,
        "m3_strat_sensitivity": {
            "kb_sweep": m3_kb_sweep,
            "h_strat_frac_sweep": m3_hstrat_sweep,
            "init_profile_sweep": m3_init_sweep,
            "ensemble_variants": m3_ens_variants,
            "mlt_ledoux_sweep": m3_mlt_sweep,
            "hpe_vertical_profile_sweep": m3_hpe_profile_sweep,
            "kb_hb0_phase_map": m3_kb_hb0_map,
            "temp_profile_snapshots": m3_temp_snapshots,
            "static_adiabatic_cap_ref": m3_static_cap_ref,
            "permeable_mantle_fpc_sweep": m3_permeable_fpc_sweep,
        },
        "vec_vs_scalar_audit": errs,
    }
    with open(os.path.join(out_dir, "extra_checks.json"), "w") as f:
        json.dump(out, f, indent=2)

    print("=== Primordial HPE Enrichment Sweep (D_rad=0.05) ===")
    for r in hpe_rows:
        print(f"  {r['regime']:8s} f={r['f_pc']} E_HPE={r['E_HPE_0']} fh0={r['f_hpe_b0']:.3f} QRb0={r['Q_Rb_0_TW']:5.1f}TW | Q0={r['Q_cmb_0_TW']:+6.2f} minQ={r['min_Qcmb_TW']:+6.2f} rev={str(r['reversal']):5s} | Rlife={r['R_life']:+6.3f} tf={r['t_freeze_gyr']:.2f}G")
    print("\n=== M3_strat k_b Sweep ===")
    for r in m3_kb_sweep:
        print(f"  k_b={r['k_b']:4.1f} | R_life={r['R_life']:+.4f} R_same={r['R_same']:+.4f} maxRs={r['R_same_max']:.3f} | minQ={r['min_Qcmb_TW']:+.2f} tf={r['t_freeze_gyr']:.3f}G")
    print("\n=== M3_strat h_strat_frac Sweep ===")
    for r in m3_hstrat_sweep:
        print(f"  f_st={r['h_strat_frac']:.2f} | R_life={r['R_life']:+.4f} R_same={r['R_same']:+.4f} maxRs={r['R_same_max']:.3f} | minQ={r['min_Qcmb_TW']:+.2f} tf={r['t_freeze_gyr']:.3f}G")
    print("\n=== M3_strat MLT (Laneuville Eq. 7) & Ledoux Sweep ===")
    for r in m3_mlt_sweep:
        print(f"  dxi={str(r['dxi_strat']):>5s} | R_life={r['R_life']:+.4f} R_same={r['R_same']:+.4f} maxRs={r['R_same_max']:.3f} | minQ={r['min_Qcmb_TW']:+.2f} tf={r['t_freeze_gyr']:.3f}G | conv={r['conv_active_steps']:4d} | eerr={r['energy_err']:.1e}")
    print("\n=== M3_strat Vertical HPE Profile Sweep ===")
    for r in m3_hpe_profile_sweep:
        print(f"  {r['hpe_profile']:16s} | R_life={r['R_life']:+.4f} R_same={r['R_same']:+.4f} maxRs={r['R_same_max']:.3f} | minQ={r['min_Qcmb_TW']:+.2f} tf={r['t_freeze_gyr']:.3f}G | eerr={r['energy_err']:.1e}")
    print("\n=== M3_strat T(r,t) Snapshots (k_b=8, h_b0=600km) ===")
    for s in m3_temp_snapshots:
        print(f"  t={s['t_gyr']:.1f}G | h={s['h_b_km']:6.1f}km | T_cmb={s['T_cmb_K']:.1f}K T_L={s['T_liq_K']:.1f}K | max(T-Tcmb)={s['max_T_minus_Tcmb_K']:+.2f}K | Q_cmb={s['Q_cmb_TW']:+.2f}TW")
    print(f"\n=== Static Adiabatic-Flux Cap Ref: R_same={m3_static_cap_ref['R_same']}, R_life={m3_static_cap_ref['R_life']}, tf={m3_static_cap_ref['t_freeze_gyr']}G ===")
    print("\n=== M3_strat Beneath Permeable Phase-Change Mantle (f_pc = 1..7) ===")
    for r in m3_permeable_fpc_sweep:
        print(f"  k_b={r['k_b']:4.1f} f_pc={r['f_top_enhance']:.1f} | tf={r['t_freeze_gyr']:.3f}G | R_life={r['R_life']:+.4f} R_same={r['R_same']:+.4f} maxRs={r['R_same_max']:.3f} | minQ={r['min_Qcmb_TW']:+.2f} dT45diff={r['dT45_diff_K']:+.1f}K | eerr={r['energy_err']:.1e}")
    print("\n=== M3_strat Ensemble Variants ===")
    print(json.dumps(m3_ens_variants, indent=2))
    print("\n=== Vec vs Scalar Audit ===")
    print(json.dumps(errs, indent=2))


if __name__ == "__main__":
    main()
