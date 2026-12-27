#!/usr/bin/env python3
"""Fast independent verification suite for PC-013830 (~1 min on 1 CPU core).

Verifies:
  1. Theorem 2: Exact closed-form chain-rule partial derivatives (s_h, s_P, m_hf, m_hc,
     eps_Pf, eps_Pc) vs jm_lwp_analytic_elasticities and direct FD of equilibrium L_inf.
  2. Theorem 3: Exact reduced Eq. (10) supermodularity identity vs direct FD.
  3. Physical 12-h moisture-budget decomposition (F_q, entrainment drying, P_s, P_cb, dqt, h)
     at dry RH+ = 10% for a2 = 16 vs a2 = 32 in the coupled spectral-bin MBL model.
  4. JM-LWP sensitivity to exact Beard (1976) fall speed vs algebraic vt_drop(r).
  5. Spectral-bin hydrodynamic small-drop cutoff (r50 +- 2 um) sensitivity at RH+ = 10% and 50%.
  6. JM-LWP prognostic GCM-timestep stability & uniqueness (dt = 300, 900, 1800 s, semi-implicit
     vs explicit Euler, from L(0) = 10 and 300 g m^-2).
  7. Discrete flux-form total-water & enthalpy conservation of process_model.py MBL budget,
     plus Hall-like and Long (1974) bimodal SCE mass conservation.
  8. 4D global steady-state uniqueness & stability-denominator audit of JM-LWP Eq. (1) across
     840 (RH+, hc0, N_f, N_c) points.

Run with:
  export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 -B verify_theorems_and_budgets.py
"""
import json
import math
import os
import numpy as np
from numba import njit

import model_theory as MT
import process_model as PM

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(OUT_DIR, "data")


@njit
def _build_kernel_r50_shift(r_m, T, p, dr50_um):
    """Hall-like kernel with small-drop deflection cutoff r50 shifted by dr50_um."""
    n = len(r_m)
    K = np.zeros((n, n))
    vt = np.zeros(n)
    for i in range(n):
        vt[i] = PM.beard_terminal_velocity(r_m[i], T, p)
    mu = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
    rho_a = p / (PM.RD * T)
    for i in range(n):
        for j in range(i, n):
            if r_m[i] >= r_m[j]:
                R, r, dv = r_m[i], r_m[j], abs(vt[i] - vt[j])
            else:
                R, r, dv = r_m[j], r_m[i], abs(vt[j] - vt[i])
            R_um = R * 1e6
            r_um = r * 1e6
            if dv <= 0.0 or r_um < 1.5 or R_um < 8.0:
                E = 0.0
            else:
                p_rat = r / R
                Re_R = 2.0 * R * rho_a * max(vt[i], vt[j]) / mu
                St = 2.0 * PM.RHO_W * r * r * dv / (9.0 * mu * R)
                E_pot = (St / (St + 0.5)) ** 2 if St > 0.0 else 0.0
                w_pot = Re_R / (Re_R + 40.0)
                E_in = E_pot * (w_pot + (1.0 - w_pot) * (1.0 - math.exp(-(St / 0.55) ** 2)))
                r50 = (9.5 + dr50_um) - 3.5 * min(1.0, max(0.0, (R_um - 25.0) / 75.0))
                f_r = 1.0 / (1.0 + math.exp(-(r_um - r50) / 1.4))
                f_R = 1.0 / (1.0 + math.exp(-(R_um - 20.0) / 3.0))
                E_self = 0.025 * (p_rat ** 2) / (1.0 + math.exp(-(R_um - 17.0) / 2.5))
                if R_um < 50.0 and p_rat > 0.92:
                    E_self *= 0.8
                E = min(max(max(E_in * f_r * f_R, E_self), 0.0), 0.95)
            val = math.pi * (r_m[i] + r_m[j]) ** 2 * E * abs(vt[j] - vt[i])
            K[i, j] = val
            K[j, i] = val
    return K, vt


def exact_symbolic_theorem2(Nf_cm3, Nc_cm3, RH_plus, hc0=340.0):
    """Exact closed-form chain-rule partial derivatives of jm_lwp_terms for Theorem 2."""
    p = MT.DEFAULT_PARAMS
    env = MT.build_environment(RH_plus, hc0=hc0, params=p)
    sol = MT.jm_lwp_steady_state(Nf_cm3, Nc_cm3, RH_plus, hc0=hc0, params=p)
    L = sol["L"]
    r_P = sol["r_P"]

    x_sat = (Nf_cm3 / p["N_sat"]) ** p["p_act"]
    dlnNd_dlnNf = 1.0 - p["p_act"] * x_sat / (1.0 + x_sat)
    lam_eff = p["lambda_c"] * Nc_cm3 / (1.0 + Nf_cm3 / p["N_comp"])
    dlnNd_dlnNf += (lam_eff / (1.0 + lam_eff)) * (Nf_cm3 / p["N_comp"]) / (1.0 + Nf_cm3 / p["N_comp"])
    dlnNd_dlnNc = -lam_eff / (1.0 + lam_eff)

    dlnre_dlnL = 1.0 / 6.0
    dlnre_dlnNf = (-1.0 / 3.0) * dlnNd_dlnNf
    dlnre_dlnNc = (-1.0 / 3.0) * dlnNd_dlnNc

    E_col = sol["E_col"]
    dlnEcol_dlnre = p["n_col"] * (1.0 - E_col)

    dr_col = sol["r_g_exit"] - p["rg0_c"]
    r_g_mid = sol["r_g_mid"]
    r_g_exit = sol["r_g_exit"]
    dlndr_dlnL = 1.0 + dlnEcol_dlnre * dlnre_dlnL
    dlndr_dlnNf = dlnEcol_dlnre * dlnre_dlnNf
    dlndr_dlnNc = dlnEcol_dlnre * dlnre_dlnNc

    dlnrgmid_dlnL = (0.5 * dr_col / r_g_mid) * dlndr_dlnL
    dlnrgmid_dlnNf = (0.5 * dr_col / r_g_mid) * dlndr_dlnNf
    dlnrgmid_dlnNc = (0.5 * dr_col / r_g_mid) * dlndr_dlnNc

    def dlnvt_dlnr(r):
        a = r / 48e-6
        b = (r / 220e-6) ** 1.5
        return 2.0 - (a + 1.5 * b) / (1.0 + a + b)

    vt_f = MT.vt_drop(sol["r_e_f"])
    vt_c = MT.vt_drop(r_g_mid)
    dvtf_dlnr = dlnvt_dlnr(sol["r_e_f"])
    dvtc_dlnr = dlnvt_dlnr(r_g_mid)

    lwc_top = 2.0 * L / sol["hc_eff"]
    lwc_c = (Nc_cm3 * 1e6) * (4.0 / 3.0) * math.pi * MT.RHO_W * (r_g_mid ** 3)
    assert lwc_top - lwc_c > 0.05 * lwc_top
    frac_c = lwc_c / lwc_top
    vt_eff = sol["vt_eff"]
    dlnfc_dlnL = 3.0 * dlnrgmid_dlnL - 0.5
    dlnfc_dlnNf = 3.0 * dlnrgmid_dlnNf
    dlnfc_dlnNc = 1.0 + 3.0 * dlnrgmid_dlnNc

    def dlnvteff(dlnre, dlnrgm, dlnfc):
        dvtf = vt_f * dvtf_dlnr * dlnre
        dvtc = vt_c * dvtc_dlnr * dlnrgm
        dfc = frac_c * dlnfc
        return ((1.0 - frac_c) * dvtf + frac_c * dvtc + dfc * (vt_c - vt_f)) / vt_eff

    dlnvt_L = dlnvteff(dlnre_dlnL, dlnrgmid_dlnL, dlnfc_dlnL)
    dlnvt_Nf = dlnvteff(dlnre_dlnNf, dlnrgmid_dlnNf, dlnfc_dlnNf)
    dlnvt_Nc = dlnvteff(dlnre_dlnNc, dlnrgmid_dlnNc, dlnfc_dlnNc)

    phi_sed = sol["phi_sed"]
    dphi_dlnvt = -phi_sed * (1.0 - phi_sed)
    dL_dhc_b = MT.RHO_0 * p["f_ad"] * MT.GAMMA_QL * env["hc_base"]
    C_ent = dL_dhc_b * env["eta_ent"] * env["tau_t"] / max(env["L_base"], 1e-4)
    dwe_dphi = p["A0"] * p["a2"] * env["E_tot"] * env["B_tot0"] / env["dtv_base"]
    k_ent = 0.0 if sol["ent_clip_active"] else (-C_ent * dwe_dphi * dphi_dlnvt)
    s_h = k_ent * dlnvt_L
    m_hf = k_ent * dlnvt_Nf
    m_hc = k_ent * dlnvt_Nc

    P_f, P_c, P_tot = sol["P_f"], sol["P_c"], sol["P_tot"]
    f_f, f_c = P_f / P_tot, P_c / P_tot
    dlnfR_dlnre = p["n_aut"] * (1.0 - sol["f_R"])
    dlnPf_dlnL = 1.5 + dlnfR_dlnre * dlnre_dlnL
    dlnPf_dlnNf = -dlnNd_dlnNf + dlnfR_dlnre * dlnre_dlnNf
    dlnPf_dlnNc = -dlnNd_dlnNc + dlnfR_dlnre * dlnre_dlnNc

    dlnvf_dlnrgm = dvtc_dlnr if vt_c < p["w_mix"] else 0.0
    dlnvol_dlndr = 3.0 * (r_g_exit ** 2) * dr_col / (r_g_exit ** 3 - p["rg0_c"] ** 3)
    dlnPc_dlnL = dlnvf_dlnrgm * dlnrgmid_dlnL + dlnvol_dlndr * dlndr_dlnL
    dlnPc_dlnNf = dlnvf_dlnrgm * dlnrgmid_dlnNf + dlnvol_dlndr * dlndr_dlnNf
    dlnPc_dlnNc = 1.0 + dlnvf_dlnrgm * dlnrgmid_dlnNc + dlnvol_dlndr * dlndr_dlnNc

    s_P = f_f * dlnPf_dlnL + f_c * dlnPc_dlnL
    eps_Pf = f_f * dlnPf_dlnNf + f_c * dlnPc_dlnNf
    eps_Pc = f_f * dlnPf_dlnNc + f_c * dlnPc_dlnNc

    denom = 1.0 + r_P * s_P - (1.0 + r_P) * s_h
    m_f = ((1.0 + r_P) * m_hf - r_P * eps_Pf) / denom
    m_c = ((1.0 + r_P) * m_hc - r_P * eps_Pc) / denom
    return {"m_f": m_f, "m_c": m_c, "s_h": s_h, "s_P": s_P,
            "m_hf": m_hf, "m_hc": m_hc, "eps_Pf": eps_Pf, "eps_Pc": eps_Pc}


def run_dry_moisture_budget(Nf_cm3, Nc_cm3, RH_plus=0.10, a2=32.0):
    """Integrate exact 12-h moisture budget fluxes (mm = kg m^-2) for process_model.py."""
    h0 = 800.0; hc0_target = 360.0; theta_l0 = 288.5; dtheta_l_init = 8.5
    D_div = 3.75e-6; F0 = 70.0; kappa_r = 85.0; SST = 291.5; U10 = 7.0; f_ad = 0.75
    A0 = 0.20; v0_sed = 0.014; t_end_h = 12.0; dt_mbl = 60.0; dt_sce = 5.0; n_bins = 48
    zb0 = max(50.0, h0 - hc0_target)
    Tm_b = theta_l0 - 0.5 * (PM.G / PM.CP) * zb0
    p_b = PM.P0 * math.exp(-PM.G * zb0 / (PM.RD * Tm_b))
    qt0 = PM.qsat(theta_l0 * PM.exner(p_b), p_b)
    r_edges = np.geomspace(1.0e-6, 1.0e-3, n_bins + 1)
    m_edges = (4.0 / 3.0) * math.pi * PM.RHO_W * r_edges ** 3
    m_cent = np.sqrt(m_edges[:-1] * m_edges[1:])
    r_cent = (3.0 * m_cent / (4.0 * math.pi * PM.RHO_W)) ** (1.0 / 3.0)
    dlnm = math.log(m_cent[1] / m_cent[0])
    K, vt = PM.build_kernel(r_cent, 283.0, 92000.0, 0)
    Nd_f, _, rwc, ncb, _, _ = PM.activate_bimodal_parcel(Nf_cm3, Nc_cm3, T0=284.5, p0=95000.0, w=0.5, rg_c=2.4e-6)
    sc_n = PM._project_coarse_to_bins(rwc, ncb, r_cent, m_cent)
    _, _, _, ql_top0, _, p_top0 = PM.cloud_base_and_lwp(theta_l0, qt0, h0, f_ad=f_ad)
    theta_lp_inv = theta_l0 + dtheta_l_init
    p_p50 = p_top0 - 5000.0
    qtp = RH_plus * PM.qsat((theta_lp_inv + 0.004 * 450.0) * PM.exner(p_p50), p_p50)
    h, qt, tl = h0, qt0, theta_l0; rho_0 = 1.15
    lwc_eff0 = 0.65 * rho_0 * ql_top0
    rf0 = (3.0 * (lwc_eff0 / max(Nd_f, 1e5)) / (4.0 * math.pi * PM.RHO_W)) ** (1.0 / 3.0)
    x = r_cent / max(rf0 / 1.0757, 1e-6)
    M = np.where(x < 4.0, (x ** 16) * np.exp(-13.0 * np.minimum(x, 4.0)) * dlnm, 0.0)
    M[r_cent >= 22e-6] = 0.0
    M *= max(lwc_eff0 - np.sum(sc_n * m_cent), 0.2 * lwc_eff0) / max(np.sum(M), 1e-30)
    M += sc_n * m_cent
    n_steps = int(round(t_end_h * 3600.0 / dt_mbl))
    n_sub = int(round(dt_mbl / dt_sce))
    dt_s = dt_mbl / n_sub
    qs_sst = PM.qsat(SST, PM.P0)
    int_Fq = int_ent_dry = int_Ps = int_Pcb = 0.0
    for _ in range(n_steps):
        zb, hc, lwp, ql_top, _, p_top = PM.cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
        if hc > 20.0 and lwp > 1e-4:
            lwc_top = rho_0 * ql_top; lwc_eff = 0.65 * lwc_top; tau_rep = max(hc / 0.45, 600.0)
            p_acc = 0.0
            for _ in range(n_sub):
                p_sub, vt_eff, _, M = PM.sce_cloud_step(
                    M, K, vt, m_cent, r_cent, dlnm, hc, lwc_top, lwc_eff, Nd_f, sc_n, dt_s, tau_rep
                )
                p_acc += p_sub
            P_cb = p_acc / n_sub
        else:
            P_cb = vt_eff = 0.0
        f_evap = min(0.65, 0.25 * (zb / 400.0) / (1.0 + (P_cb * 86400.0 / 0.5) ** 0.5)) if P_cb > 0 else 0.0
        P_s = P_cb * (1.0 - f_evap); P_evap = P_cb * f_evap
        dFR = F0 * (1.0 - math.exp(-kappa_r * max(lwp, 0.0)))
        F_th = 1.2e-3 * U10 * (SST - tl); F_q = 1.2e-3 * U10 * (qs_sst - qt)
        tl_p = theta_lp_inv + 0.004 * (h - h0)
        dtv, E_rev, E_evap = PM.buoyancy_reversal(tl, qt, tl_p, qtp, p_top)
        phi_sed = 1.0 / (1.0 + vt_eff / v0_sed) if hc > 20.0 else 1.0
        A_eff = A0 * (1.0 + a2 * phi_sed * (E_rev + 0.6 * E_evap))
        B_rad = 1.15 * dFR / (rho_0 * PM.CP); B_sfc = 0.5 * (F_th + 0.608 * tl * F_q)
        B_stab = 0.8 * (zb / max(h, 100.0)) * (PM.LV * P_evap / (rho_0 * PM.CP))
        w_e = min(0.03, A_eff * max(0.0, B_rad + B_sfc - B_stab) / max(dtv, 0.5))
        int_Fq += rho_0 * F_q * dt_mbl
        int_ent_dry += rho_0 * w_e * (qt - qtp) * dt_mbl
        int_Ps += P_s * dt_mbl
        int_Pcb += P_cb * dt_mbl
        h = max(200.0, h + (w_e - D_div * h) * dt_mbl)
        qt += ((F_q + w_e * (qtp - qt) - P_s / rho_0) / h) * dt_mbl
        tl += ((F_th + w_e * (tl_p - tl) - dFR / (rho_0 * PM.CP) + (PM.LV / PM.CP) * (P_s / rho_0)) / h) * dt_mbl
    _, hc, lwp, _, _, _ = PM.cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
    return {
        "L_gm2": lwp * 1e3, "hc_m": hc, "h_m": h, "dqt_gkg": (qt - qt0) * 1e3,
        "int_Fq_mm": int_Fq, "int_ent_dry_mm": int_ent_dry,
        "int_Ps_mm": int_Ps, "int_Pcb_mm": int_Pcb,
    }


def main():
    out = {}

    # 1. Theorem 2 exact symbolic chain-rule partials vs IFT and direct FD
    t2_rows = []
    max_ef = max_ec = 0.0
    for rh in [0.10, 0.25, 0.40, 0.50, 0.60, 0.75, 0.90]:
        ex = exact_symbolic_theorem2(200.0, 0.15, rh)
        el = MT.jm_lwp_analytic_elasticities(200.0, 0.15, rh)
        ef = abs(ex["m_f"] - el["m_f_IFT"])
        ec = abs(ex["m_c"] - el["m_c_IFT"])
        max_ef = max(max_ef, ef)
        max_ec = max(max_ec, ec)
        t2_rows.append({"RH_plus": rh, "m_f_exact": ex["m_f"], "m_c_exact": ex["m_c"],
                        "diff_mf_vs_IFT": ef, "diff_mc_vs_IFT": ec,
                        "diff_mf_vs_FD": abs(ex["m_f"] - el["m_f_FD"]),
                        "diff_mc_vs_FD": abs(ex["m_c"] - el["m_c_FD"])})
    assert max_ef < 1e-9 and max_ec < 1e-9
    out["theorem2_symbolic_check"] = {"max_diff_mf": max_ef, "max_diff_mc": max_ec, "rows": t2_rows}
    print(f"[Theorem 2 symbolic] PASS: max|exact - IFT| = ({max_ef:.2e}, {max_ec:.2e})")

    # 2. Theorem 3 Eq. (10) exact reduced supermodularity identity
    def solve_eq10(Nf, Nc, L_base=0.20, tau=43200.0, C=1e-4, gamma=0.8, s_P=2.5):
        lo, hi = math.log(1e-8), math.log(L_base)
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            L = math.exp(mid)
            if (L_base - L) - tau * C * Nc * (Nf ** (-gamma)) * (L ** s_P) > 0.0:
                lo = mid
            else:
                hi = mid
        return math.exp(0.5 * (lo + hi))

    L0 = solve_eq10(200.0, 0.5)
    rP0 = (0.20 - L0) / L0
    eq10_ana = 0.8 * rP0 * (1.0 + rP0) / ((1.0 + rP0 * 2.5) ** 3)
    hm = 1e-3
    eq10_fd = math.log(
        solve_eq10(200.0 * math.exp(hm), 0.5 * math.exp(hm))
        * solve_eq10(200.0 * math.exp(-hm), 0.5 * math.exp(-hm))
        / (solve_eq10(200.0 * math.exp(hm), 0.5 * math.exp(-hm))
           * solve_eq10(200.0 * math.exp(-hm), 0.5 * math.exp(hm)))
    ) / (4.0 * hm * hm)
    assert abs(eq10_ana - eq10_fd) < 1e-8
    out["theorem3_eq10_check"] = {"analytic": eq10_ana, "fd": eq10_fd, "abs_diff": abs(eq10_ana - eq10_fd)}
    print(f"[Theorem 3 Eq. (10)] PASS: analytic={eq10_ana:+.8f}, FD={eq10_fd:+.8f}, diff={abs(eq10_ana - eq10_fd):.2e}")

    # 3. Exact 12-h moisture-budget decomposition at RH+ = 10% for a2 = 16 vs a2 = 32
    budgets = {}
    for a2 in [16.0, 32.0]:
        bset = {}
        for label, nf, nc in [("loFA_loCSA", 180, 0.005), ("hiFA_loCSA", 600, 0.005),
                              ("loFA_hiCSA", 180, 0.50), ("hiFA_hiCSA", 600, 0.50)]:
            bset[label] = run_dry_moisture_budget(nf, nc, RH_plus=0.10, a2=a2)
        budgets[f"a2_{int(a2)}"] = bset
        print(f"[Budget a2={int(a2)}] loFA_loCSA L={bset['loFA_loCSA']['L_gm2']:.1f} (Ent=-{bset['loFA_loCSA']['int_ent_dry_mm']:.3f}mm, Ps=-{bset['loFA_loCSA']['int_Ps_mm']:.3f}mm) | "
              f"loFA_hiCSA L={bset['loFA_hiCSA']['L_gm2']:.1f} (Ent=-{bset['loFA_hiCSA']['int_ent_dry_mm']:.3f}mm, Ps=-{bset['loFA_hiCSA']['int_Ps_mm']:.3f}mm)")
    out["dry_moisture_budget_a2_16_vs_32"] = budgets

    # 4. JM-LWP sensitivity to exact Beard (1976) terminal velocity vs algebraic vt_drop
    orig_vt = MT.vt_drop
    MT.vt_drop = lambda r_m, rho_a=MT.RHO_0, mu_a=MT.MU_A: float(PM.beard_terminal_velocity(r_m, 283.0, 92000.0))
    beard_jm_rows = []
    for rh in [0.10, 0.20, 0.50, 0.90]:
        s00 = MT.jm_lwp_steady_state(100, 0.01, rh, hc0=340)
        s10 = MT.jm_lwp_steady_state(400, 0.01, rh, hc0=340)
        s01 = MT.jm_lwp_steady_state(100, 0.40, rh, hc0=340)
        s11 = MT.jm_lwp_steady_state(400, 0.40, rh, hc0=340)
        beard_jm_rows.append({
            "RH_plus": rh, "L00": s00["L_gm2"],
            "dFA_loC": (s10["L"] / s00["L"] - 1.0) * 100.0,
            "dFA_hiC": (s11["L"] / s01["L"] - 1.0) * 100.0,
            "dCSA_loF": (s01["L"] / s00["L"] - 1.0) * 100.0,
            "dCSA_hiF": (s11["L"] / s10["L"] - 1.0) * 100.0,
            "cross": math.log(s11["L"] * s00["L"] / (s10["L"] * s01["L"])),
        })
    MT.vt_drop = orig_vt
    out["jm_lwp_beard_vt_check"] = beard_jm_rows
    print(f"[JM-LWP Beard vt] RH=90%: FA={beard_jm_rows[-1]['dFA_loC']:+.1f}%/{beard_jm_rows[-1]['dFA_hiC']:+.1f}%, "
          f"CSA={beard_jm_rows[-1]['dCSA_loF']:+.1f}%/{beard_jm_rows[-1]['dCSA_hiF']:+.1f}%, x={beard_jm_rows[-1]['cross']:+.3f}")

    # 5. Hydrodynamic collision-efficiency small-drop cutoff (r50 +- 2 um) sensitivity
    orig_bk = PM.build_kernel
    r50_rows = []
    for dr50 in [-2.0, 0.0, 2.0]:
        PM.build_kernel = lambda r_m, T, p, km=0, d=dr50: _build_kernel_r50_shift(r_m, T, p, d)
        for label, rh, a2 in [("RH10_a2_16", 0.10, 16.0), ("RH10_a2_32", 0.10, 32.0), ("RH50_a2_32", 0.50, 32.0)]:
            r00 = PM.run_coupled_mbl(180, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, a2=a2)["L_gm2"]
            r10 = PM.run_coupled_mbl(600, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, a2=a2)["L_gm2"]
            r01 = PM.run_coupled_mbl(180, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, a2=a2)["L_gm2"]
            r11 = PM.run_coupled_mbl(600, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, a2=a2)["L_gm2"]
            r50_rows.append({
                "dr50_um": dr50, "case": label, "RH_plus": rh, "a2": a2, "L00": r00,
                "dFA_loC": (r10 / r00 - 1.0) * 100.0, "dFA_hiC": (r11 / r01 - 1.0) * 100.0,
                "dCSA_loF": (r01 / r00 - 1.0) * 100.0, "dCSA_hiF": (r11 / r10 - 1.0) * 100.0,
                "cross": math.log(r11 * r00 / (r10 * r01)),
            })
    PM.build_kernel = orig_bk
    out["sce_r50_cutoff_sensitivity"] = r50_rows
    print("[r50 cutoff check] RH50 cross (-2/0/+2 um):",
          [round(x["cross"], 3) for x in r50_rows if x["case"] == "RH50_a2_32"])

    # 6. JM-LWP prognostic GCM-timestep stability & global convergence (semi-implicit vs explicit)
    gcm_cases = [(400, 0.01, 0.10), (100, 0.40, 0.10), (100, 0.40, 0.50), (100, 0.40, 0.90), (400, 0.01, 0.90)]
    gcm_stab = []
    for scheme in ["explicit", "semi_implicit"]:
        for dt in [300.0, 900.0, 1800.0]:
            all_ok = True
            max_rel = 0.0
            for nf, nc, rh in gcm_cases:
                env = MT.build_environment(rh, hc0=340.0)
                L_ss = MT.jm_lwp_steady_state(nf, nc, rh, hc0=340.0)["L"]
                for L0_gm2 in [10.0, 300.0]:
                    L = L0_gm2 * 1e-3
                    for _ in range(int(round(96.0 * 3600.0 / dt))):
                        if scheme == "explicit":
                            t = MT.jm_lwp_terms(L, nf, nc, env)
                            L = L + dt * ((t["L_inf_h"] - L) / env["tau_eff"] - t["P_tot"])
                            if L <= 0.0 or not math.isfinite(L):
                                all_ok = False
                                break
                        else:
                            L, _ = MT.jm_lwp_step(L, dt, nf, nc, env)
                    if all_ok:
                        max_rel = max(max_rel, abs(L - L_ss) / L_ss)
            gcm_stab.append({"scheme": scheme, "dt_s": dt, "all_positive_stable": all_ok, "max_rel_err_96h": max_rel})
            if scheme == "semi_implicit":
                assert all_ok and max_rel < 1e-6
    out["jm_lwp_gcm_timestep_stability"] = gcm_stab
    print("[JM-LWP GCM step] semi_implicit PASS at dt=300..1800s, max rel err:",
          f"{max(x['max_rel_err_96h'] for x in gcm_stab if x['scheme']=='semi_implicit'):.2e}")

    # 7. Exact discrete flux-form MBL total-water conservation check at dt_mbl = 60 s
    b_cons = run_dry_moisture_budget(180.0, 0.50, RH_plus=0.50, a2=32.0)
    # Recompute exact discrete storage vs flux closure
    h0 = 800.0; hc0 = 360.0; tl0 = 288.5; dtl = 8.5; D = 3.75e-6; F0 = 70.0; kr = 85.0
    SST = 291.5; U10 = 7.0; rho_0 = 1.15; dt_mbl = 60.0
    zb0 = h0 - hc0; p_b = PM.P0 * math.exp(-PM.G * zb0 / (PM.RD * (tl0 - 0.5 * (PM.G / PM.CP) * zb0)))
    qt0 = PM.qsat(tl0 * PM.exner(p_b), p_b)
    _, _, _, ql0, _, pt0 = PM.cloud_base_and_lwp(tl0, qt0, h0, f_ad=0.75)
    qtp = 0.50 * PM.qsat((tl0 + dtl + 0.004 * 450.0) * PM.exner(pt0 - 5000.0), pt0 - 5000.0)
    r_ed = np.geomspace(1e-6, 1e-3, 49); m_ed = (4.0 / 3.0) * math.pi * PM.RHO_W * r_ed ** 3
    m_c = np.sqrt(m_ed[:-1] * m_ed[1:]); r_c = (3.0 * m_c / (4.0 * math.pi * PM.RHO_W)) ** (1.0 / 3.0)
    dlnm = math.log(m_c[1] / m_c[0]); K, vt = PM.build_kernel(r_c, 283.0, 92000.0, 0)
    Ndf, _, rwc, ncb, _, _ = PM.activate_bimodal_parcel(180.0, 0.50, T0=284.5, p0=95000.0, w=0.5, rg_c=2.4e-6)
    scn = PM._project_coarse_to_bins(rwc, ncb, r_c, m_c)
    lwc0 = 0.65 * rho_0 * ql0; rf0 = (3.0 * (lwc0 / max(Ndf, 1e5)) / (4.0 * math.pi * PM.RHO_W)) ** (1.0 / 3.0)
    x0 = r_c / max(rf0 / 1.0757, 1e-6)
    M = np.where(x0 < 4.0, (x0 ** 16) * np.exp(-13.0 * np.minimum(x0, 4.0)) * dlnm, 0.0)
    M[r_c >= 22e-6] = 0.0; M *= max(lwc0 - np.sum(scn * m_c), 0.2 * lwc0) / max(np.sum(M), 1e-30); M += scn * m_c
    h, qt, tl = h0, qt0, tl0; qs_sst = PM.qsat(SST, PM.P0)
    W0 = rho_0 * h0 * qt0; H0 = rho_0 * PM.CP * h0 * tl0
    fsum = 0.0; hsum = 0.0
    for _ in range(720):
        zb, hc, lwp, qlt, _, ptop = PM.cloud_base_and_lwp(tl, qt, h, f_ad=0.75)
        p_acc = 0.0
        for _ in range(12):
            psub, vte, _, M = PM.sce_cloud_step(M, K, vt, m_c, r_c, dlnm, hc, rho_0 * qlt, 0.65 * rho_0 * qlt, Ndf, scn, 5.0, max(hc / 0.45, 600.0))
            p_acc += psub
        Pcb = p_acc / 12.0
        fe = min(0.65, 0.25 * (zb / 400.0) / (1.0 + (Pcb * 86400.0 / 0.5) ** 0.5)) if Pcb > 0 else 0.0
        Ps = Pcb * (1.0 - fe); Pev = Pcb * fe
        dFR = F0 * (1.0 - math.exp(-kr * max(lwp, 0.0)))
        Fth = 1.2e-3 * U10 * (SST - tl); Fq = 1.2e-3 * U10 * (qs_sst - qt)
        tlp = tl0 + dtl + 0.004 * (h - h0)
        dtv, Er, Ee = PM.buoyancy_reversal(tl, qt, tlp, qtp, ptop)
        we = min(0.03, 0.20 * (1.0 + 32.0 * (1.0 / (1.0 + vte / 0.014)) * (Er + 0.6 * Ee)) *
                 max(0.0, 1.15 * dFR / (rho_0 * PM.CP) + 0.5 * (Fth + 0.608 * tl * Fq) - 0.8 * (zb / h) * PM.LV * Pev / (rho_0 * PM.CP)) / max(dtv, 0.5))
        fsum += (rho_0 * (Fq + we * qtp - D * h * qt) - Ps) * dt_mbl
        hsum += (rho_0 * PM.CP * (Fth + we * tlp - D * h * tl) - dFR + PM.LV * Ps) * dt_mbl
        h = max(200.0, h + (we - D * h) * dt_mbl)
        qt += ((Fq + we * (qtp - qt) - Ps / rho_0) / h) * dt_mbl
        tl += ((Fth + we * (tlp - tl) - dFR / (rho_0 * PM.CP) + (PM.LV / PM.CP) * (Ps / rho_0)) / h) * dt_mbl
    W_end = rho_0 * h * qt
    H_end = rho_0 * PM.CP * h * tl
    rel_w = abs((W_end - W0) - fsum) / W0
    rel_h = abs((H_end - H0) - hsum) / H0
    assert rel_w < 1e-13 and rel_h < 1e-13

    # Bimodal SCE mass conservation on Hall-like and Long (1974) kernels (360 x 5 s = 30 min)
    sce_cons = {}
    for km, kname in [(0, "hall_like"), (1, "long_1974")]:
        Kk, _ = PM.build_kernel(r_c, 283.0, 92000.0, km)
        Mb = np.zeros(48)
        Mb[np.argmin(np.abs(r_c - 10e-6))] = 4.0e-4
        Mb[np.argmin(np.abs(r_c - 25e-6))] = 0.5e-4
        M0b = float(np.sum(Mb))
        for _ in range(360):
            Mb = PM.kovetz_olund_step(Mb, m_c, Kk, 5.0, dlnm)
        rel_m = abs(float(np.sum(Mb)) - M0b) / M0b
        assert rel_m < 1e-13
        sce_cons[kname] = rel_m
    out["mbl_discrete_water_conservation"] = {
        "W0_kgm2": W0, "W_end_kgm2": W_end, "flux_residual_kgm2": (W_end - W0) - fsum,
        "rel_err": rel_w, "enthalpy_rel_err": rel_h, "sce_bimodal_mass_rel_err": sce_cons,
    }
    print(f"[MBL & SCE conservation] PASS: water={rel_w:.2e}, enthalpy={rel_h:.2e}, "
          f"SCE Hall={sce_cons['hall_like']:.2e}, Long={sce_cons['long_1974']:.2e}")

    # 8. 4D global steady-state uniqueness & stability-denominator audit (840 points)
    L_grid = np.geomspace(1e-4, 2.0, 250)
    n_chk = 0
    non_unique = 0
    min_denom = 1e9
    max_sh = -1e9
    for rh in [0.05, 0.10, 0.20, 0.35, 0.50, 0.70, 0.90]:
        for hc_u in [160.0, 280.0, 340.0, 480.0]:
            env_u = MT.build_environment(rh, hc0=hc_u, h0=440.0 + hc_u)
            for nf in [15.0, 50.0, 100.0, 200.0, 400.0, 1000.0]:
                for nc in [0.005, 0.01, 0.10, 0.40, 1.0]:
                    n_chk += 1
                    vals = np.array([(MT.jm_lwp_terms(float(Lv), nf, nc, env_u)["L_inf_h"] - float(Lv))
                                     - env_u["tau_eff"] * MT.jm_lwp_terms(float(Lv), nf, nc, env_u)["P_tot"]
                                     for Lv in L_grid])
                    if int(np.sum(vals[:-1] * vals[1:] <= 0.0)) != 1:
                        non_unique += 1
                    el = MT.jm_lwp_analytic_elasticities(nf, nc, rh, hc0=hc_u, env_kwargs={"h0": 440.0 + hc_u})
                    denom = 1.0 + el["r_P"] * el["s_P"] - (1.0 + el["r_P"]) * el["s_h"]
                    if denom < min_denom:
                        min_denom = denom
                    if el["s_h"] > max_sh:
                        max_sh = el["s_h"]
    assert non_unique == 0 and min_denom > 0.0
    out["jm_lwp_4d_uniqueness_audit"] = {
        "n_points": n_chk, "non_unique_count": non_unique,
        "min_stability_denom": min_denom, "max_s_h": max_sh,
    }
    print(f"[4D uniqueness audit] PASS: {n_chk} points, non_unique={non_unique}, "
          f"min_denom={min_denom:.4f}, max_s_h={max_sh:.4f}")

    out_path = os.path.join(DATA_DIR, "verification_theorems_budgets.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
