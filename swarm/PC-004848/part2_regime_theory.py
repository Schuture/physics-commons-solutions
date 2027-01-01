#!/usr/bin/env python3
"""
PC-004848 Part 2: Momentum-Thermal-Energy Balance Identity, Conditional Anomalous-Drag
Estimates (with Regime-Matched 1D and d-Dimensional Kinetic Oblique-Cone Phase Speeds
and Sensitivity Envelopes), and Scale-Separation Regime Map for IAI in Reconnection.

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
     Turning this identity into a numerical ceiling is CONDITIONAL on unproved nonlinear
     closures: Delta P_{w,x} = 0 (quenched waves), a cap alpha_sat on Delta T_i / (Z T_e0),
     and a lower scale on v_{ph,eff} / c_s0. Here every regime's phase speeds are computed
     directly from Part 1 exact kinetic Vlasov-Poisson dispersion with zero ad hoc angular
     factors:
       - vph_1d_kmax_cs0: fastest-growing parallel mode v_ph(k_max) / c_s0;
       - vph_obl_lin_cs0: d-dimensional oblique-cone linear kinetic integral over
         theta in [0, arccos(u_{d,crit}/u_d)) weighted by gamma(theta) * (1 in 2D, sin(theta) in 3D);
       - vph_grow_1d_cs0: exact unquenched growing-wave sloshing ratio
         Im(z * chi_i) / (Im(chi_i) * c_s0) ~ 0.5 * v_ph for cold ions (explaining weak-drive
         1D1V Scan A values 0.42-0.82 c_s0 when Delta P_{w,x} > 0 at t_max).
  4. Saturation-Drift / Buneman-Overshoot Scaling (Theorem 2.2):
         U_{d,sat} / v_te ~ sqrt(2 * N_0 * sqrt(mu) * E_tilde_rec / alpha_gamma)
  5. Conditional High-beta_e Window for Out-of-Plane Anomalous Drag (Theorem 2.3):
         beta_{e,min}^{anom} <= beta_e <= beta_{e,max}^{stab},
     evaluated with exact 3D oblique-cone and 1D parallel phase speeds and sensitivity ranges.
"""

import json
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import part1_dispersion as p1


def matched_kinetic_phase_speeds(e_dist, mu, theta=None, twopop=None, ud_ref=0.5, dim=3):
    """
    Computes exact Part 1 kinetic phase speeds for a regime without ad hoc angular constants:
      - ud_crit_vte, vph_crit_cs0, k_crit_lde (exact marginal mode),
      - vph_1d_kmax_cs0, k_max_lde, gamma_max_wpi (exact parallel fastest-growing mode),
      - vph_grow_1d_cs0 = Im(z * chi_i) / (Im(chi_i) * c_s0) (exact unquenched linear
        growing-wave Q_i / (e n_e E_anom c_s0) ratio including ion sloshing equipartition),
      - vph_obl_lin_cs0, cos_obl_lin, theta_cut_deg: exact d-dimensional oblique-cone
        linear kinetic integral of Eq. (11) over theta in [0, arccos(u_{d,crit}/u_d))
        weighted by gamma(k_max(theta), theta) * (1 for dim=2, sin(theta) for dim=3).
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
    ud_use = max(ud_ref, 1.35 * ud_c)
    g0, km0, wr0, _, _ = p1.find_max_growth_rate(e_dist, ch, mu, ud_use)
    vph_1d = wr0 / km0
    z0 = (wr0 + 1j * g0) / (km0 * math.sqrt(mu))
    chi_i0 = ch(z0) / (km0 * km0)
    vph_grow = (z0 * chi_i0).imag / (chi_i0.imag * cs0)

    th_cut = math.acos(min(1.0, ud_c / ud_use))
    ths = np.linspace(0.0, 0.98 * th_cut, 16)
    dth = float(ths[1] - ths[0])
    wq, wqcos, wqinv = 0.0, 0.0, 0.0
    for idx, ang in enumerate(ths):
        ct = math.cos(float(ang))
        st = math.sin(float(ang))
        u_eff = ud_use * ct
        if u_eff <= ud_c * 1.001:
            continue
        g, km, wr, _, _ = p1.find_max_growth_rate(e_dist, ch, mu, u_eff)
        if g <= 1e-8 or math.isnan(km):
            continue
        vph = wr / km
        geom = (st if dim == 3 else (0.5 if idx == 0 else 1.0)) * dth
        w = g * geom
        wq += w
        wqcos += w * ct
        wqinv += w * (ct / vph)

    return {
        "dim_oblique": dim,
        "ud_crit_vte": float(ud_c),
        "ud_crit_cs0": float(ud_c / cs0),
        "vph_crit_cs0": float(vc / cs0),
        "k_crit_lde": float(kc),
        "ud_eval_vte": float(ud_use),
        "gamma_max_wpi": float(g0),
        "k_max_lde": float(km0),
        "vph_1d_kmax_cs0": float(vph_1d),
        "vph_grow_1d_cs0": float(vph_grow),
        "theta_cut_deg": float(math.degrees(th_cut)),
        "cos_obl_lin": float(wqcos / wq),
        "vph_obl_lin_cs0": float(wq / wqinv),
    }


def classify_conditional_verdict(est_obl, est_1d, sens_hi):
    if sens_hi < 0.05:
        return "Robustly heating-dominated across sensitivity envelope"
    if est_obl < 0.1 and est_1d < 0.1 and sens_hi < 0.2:
        return "Heating-dominated at nominal closures (borderline at upper sensitivity)"
    if est_obl < 0.15 and sens_hi >= 0.2:
        return "Small-to-borderline (sensitive to alpha_sat, v_ph,eff, and local density)"
    if est_obl < 0.5:
        return "Borderline / marginal (strongly sensitive to nonlinear saturation)"
    return "Conservation-allowed appreciable drag (subject to runaway & stability)"


def compute_regime_map():
    e_max = p1.make_electron_dist("maxwellian")
    out = {}

    s5 = math.sqrt(5.0)
    # Strongest single-species kinetic ratio eta_kin = (Delta T_i/(Z T_e0)) / (v_ph,eff/c_s0)
    # observed in 1D1V Scan A (at E_ext=5e-3: 0.4451 / 1.3834 = 0.3218):
    ETA_KIN_1D_STRONG = 0.4451066651 / 1.3833872582

    # 0. Growing-wave unquenched sloshing audit (explaining Scan A weak-drive 0.42-0.82 c_s0)
    # For a single growing acoustic wave (omega = wr + i*g), exact linear Vlasov theory gives:
    #   Q_i / (e n_e E_anom) = Im(omega * chi_i) / (k * Im(chi_i)) ~ 0.5 * v_ph (for cold ions),
    # because 50% of wave energy sits in reversible ion sloshing kinetic energy (entering Delta U_i)
    # while 100% of wave momentum P_w = E_wave / v_ph enters int E_anom dt.
    ch_scA = lambda v: p1.ion_chi_unscaled_single(v, 100.0, 0.02)
    slosh_rows = []
    for ud in [0.10, 0.15, 0.25, 0.44, 0.50]:
        g, km, wr, _, _ = p1.find_max_growth_rate(e_max, ch_scA, 100.0, ud)
        z = (wr + 1j * g) / (km * 10.0)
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
    # Direct sloshing-equipartition verification at Scan A E_ext=1e-4 (t_peak=649/650):
    # Measured dUi_final / peak_E_wave = 1.0600e-4 / 2.9389e-5 = 3.6068 = 1 + 1/(k_eff*lambda_De)^2
    # => k_eff*lambda_De = 0.6193 (matching k_max at ud=0.44 v_te).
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

    # 1. Li et al. (2025/2026) Consistent-Density Re-analysis
    # Harris sheet equilibrium (Sec. 3, Tables 1-2):
    #   n(y) = n_0 sech^2(y/lambda_B) + n_b,  n_b = 0.2 n_0,
    #   8*pi*n_0*(T_i0 + T_e0)/B_0^2 = 1,  m_i/m_e = 100,  omega_pe0/Omega_ce = 2 => c/v_Ai0 = 20.
    li_lin = matched_kinetic_phase_speeds(e_max, 100.0, theta=0.02, ud_ref=0.50, dim=2)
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
    # Also verify Li et al. Table 2 second run (Ti0/Te0 = 0.10): beta_e0 = 1/1.1, beta_eb = 0.2/1.1
    li_lin_01 = matched_kinetic_phase_speeds(e_max, 100.0, theta=0.10, ud_ref=0.50, dim=2)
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
            "oblique-cone 1.045 c_s0) and 0.0815-0.1128 at n_b (0.0936 at 2D oblique-cone) for "
            "d=2, alpha_sat=0.10 (halving to 0.0209-0.0564 for d=1 T_i,xx heating); Li et al. "
            "Table 2's Ti0/Te0=0.10 run gives slightly smaller values (0.0338/0.0392 at n_0, "
            "0.0756/0.0877 at n_b), confirming Ti0/Te0=0.02 as the conservative case."
        ),
    }

    # 2. Full Regime Table with Exact 1D & d-Dimensional Kinetic Oblique-Cone Phase Speeds
    regimes = [
        {
            "name": "Li+2025 2D PIC at n_0 (Ti0/Te0=0.02, beta_e0=0.980, L=8 d_i0)",
            "Z": 1, "A": 1, "mu": 100.0, "theta": 0.02, "twopop": None, "ud_ref": 0.50,
            "beta_e": 1.0 / 1.02, "R": 0.2, "c_vAi": 20.0, "L_dr_di": 8.0, "v_tr_vAi": 1.0,
            "d_ion": 2, "alpha_nom": 0.10, "alpha_lo": 0.08, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Li+2025 2D PIC at n_b=0.2 n_0 (Ti0/Te0=0.02, beta_eb=0.196, L=3.58 d_ib)",
            "Z": 1, "A": 1, "mu": 100.0, "theta": 0.02, "twopop": None, "ud_ref": 0.50,
            "beta_e": 0.2 / 1.02, "R": 0.2 / s5, "c_vAi": 20.0 / s5, "L_dr_di": 8.0 / s5,
            "v_tr_vAi": 1.0, "d_ion": 2, "alpha_nom": 0.10, "alpha_lo": 0.08, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Realistic scale-sep in-plane outflow (theta=0.02, beta_e=0.2, L=10 d_i, c/vAi=1000)",
            "Z": 1, "A": 1, "mu": 1836.15, "theta": 0.02, "twopop": None, "ud_ref": 0.50,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 1000.0, "L_dr_di": 10.0, "v_tr_vAi": 1.0,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Macroscopic solar-corona sheet (in-plane, theta=0.10, beta_e=0.05, L=1000 d_i)",
            "Z": 1, "A": 1, "mu": 1836.15, "theta": 0.10, "twopop": None, "ud_ref": 1.00,
            "beta_e": 0.05, "R": 0.1, "c_vAi": 300.0, "L_dr_di": 1000.0, "v_tr_vAi": 1.0,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Solar-wind sub-ion CS (in-plane, theta=0.10, beta_e=1.0, L=5 d_i, c/vAi=5000)",
            "Z": 1, "A": 1, "mu": 1836.15, "theta": 0.10, "twopop": None, "ud_ref": 0.35,
            "beta_e": 1.0, "R": 0.1, "c_vAi": 5000.0, "L_dr_di": 5.0, "v_tr_vAi": 1.0,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "in_plane_outflow",
        },
        {
            "name": "Magnetotail X-point stagnation (cold fc=0.1, Tc=0.01 Te, Th=Te, beta_e=0.2, delta=2 d_e)",
            "Z": 1, "A": 1, "mu": 1836.15, "theta": None, "twopop": (0.1, 0.01, 1.0), "ud_ref": 0.80,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 300.0,
            "L_dr_di": math.log(math.sqrt(1836.15) / 2.0), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.10, "alpha_lo": 0.01, "alpha_hi": 0.25,
            "geometry": "out_of_plane_stagnation",
        },
        {
            "name": "Magnetotail X-point stagnation (very cold fc=0.05, Tc=0.001 Te, Th=Te, beta_e=0.2, delta=2 d_e)",
            "Z": 1, "A": 1, "mu": 1836.15, "theta": None, "twopop": (0.05, 0.001, 1.0), "ud_ref": 0.50,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 300.0,
            "L_dr_di": math.log(math.sqrt(1836.15) / 2.0), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.10, "alpha_lo": 0.01, "alpha_hi": 0.25,
            "geometry": "out_of_plane_stagnation",
        },
        {
            "name": "Magnetotail convective EDR (cold fc=0.1, Tc=0.01 Te, Th=Te, beta_e=0.2, delta=2 d_e)",
            "Z": 1, "A": 1, "mu": 1836.15, "theta": None, "twopop": (0.1, 0.01, 1.0), "ud_ref": 0.80,
            "beta_e": 0.2, "R": 0.1, "c_vAi": 300.0,
            "L_dr_di": 2.0 / math.sqrt(1836.15), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.10, "alpha_lo": 0.01, "alpha_hi": 0.25,
            "geometry": "out_of_plane_convective",
        },
        {
            "name": "High-beta_e laser reconnection (Ar18+, Ti/Te=0.2, beta_e=4, delta=0.1 d_i)",
            "Z": 18, "A": 40, "mu": (40.0 / 18.0) * 1836.15, "theta": 0.2 / 18.0, "twopop": None, "ud_ref": 0.22,
            "beta_e": 4.0, "R": 0.1, "c_vAi": 1500.0, "L_dr_di": 0.1, "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.20, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "out_of_plane_convective",
        },
        {
            "name": "High-beta_e astrophysical/solar-wind CS (theta=0.02, beta_e=10, delta=2 d_e stagnation)",
            "Z": 1, "A": 1, "mu": 1836.15, "theta": 0.02, "twopop": None, "ud_ref": 0.20,
            "beta_e": 10.0, "R": 0.1, "c_vAi": 5000.0,
            "L_dr_di": math.log(math.sqrt(1836.15) / 2.0), "v_tr_vAi": 0.1,
            "d_ion": 3, "alpha_nom": 0.15, "alpha_lo": 0.10, "alpha_hi": 0.25,
            "geometry": "out_of_plane_stagnation",
        },
    ]

    evals = []
    print("=== Regime-Matched Conditional Anomalous-Drag Estimates (Exact 1D & dD Oblique Cone) ===")
    for r in regimes:
        mu = r["mu"]
        be = r["beta_e"]
        R = r["R"]
        c_vAi = r["c_vAi"]
        E_tilde = R * math.sqrt(2.0 / be) / c_vAi
        nu_repl_wpi = (r["v_tr_vAi"] / c_vAi) / r["L_dr_di"]

        lin = matched_kinetic_phase_speeds(e_max, mu, r["theta"], r["twopop"], r["ud_ref"], dim=r["d_ion"])
        vph_1d = lin["vph_1d_kmax_cs0"]
        vph_obl = lin["vph_obl_lin_cs0"]
        vph_grow = lin["vph_grow_1d_cs0"]
        vph_lo_q = min(lin["vph_crit_cs0"], vph_1d)

        C_geom = (r["d_ion"] / (2.0 * R)) * math.sqrt(be / 2.0) * r["v_tr_vAi"] / r["L_dr_di"]
        C_geom_check = (0.5 * r["d_ion"] * nu_repl_wpi) / E_tilde
        assert abs(C_geom - C_geom_check) / max(C_geom, 1e-15) < 1e-12

        est_obl = C_geom * r["alpha_nom"] / vph_obl
        est_1d = C_geom * r["alpha_nom"] / vph_1d
        sens_lo = C_geom * r["alpha_lo"] / vph_obl
        sens_hi = C_geom * r["alpha_hi"] / vph_lo_q
        est_unquenched = C_geom * r["alpha_nom"] / vph_grow
        est_alpha045_vph1d = C_geom * 0.45 / vph_1d
        est_1d_strong_eta = C_geom * ETA_KIN_1D_STRONG

        Ud_sat_vte = math.sqrt(2.0 * 10.0 * math.sqrt(mu) * E_tilde / 0.20)
        verdict = classify_conditional_verdict(est_obl, est_1d, sens_hi)
        evals.append({
            "name": r["name"],
            "geometry": r["geometry"],
            "mu": float(mu), "beta_e": float(be), "R": float(R),
            "c_vAi": float(c_vAi), "L_dr_di": float(r["L_dr_di"]), "d_ion": r["d_ion"],
            "alpha_nom": r["alpha_nom"], "alpha_range": [r["alpha_lo"], r["alpha_hi"]],
            "E_tilde_rec": float(E_tilde),
            "sqrt_mu_E_tilde": float(math.sqrt(mu) * E_tilde),
            "nu_repl_wpi": float(nu_repl_wpi),
            "Ud_sat_vte_est": float(Ud_sat_vte),
            "C_geom": float(C_geom),
            "theta_cut_deg": lin["theta_cut_deg"],
            "cos_obl_lin": lin["cos_obl_lin"],
            "vph_grow_1d_cs0": float(vph_grow),
            "vph_crit_cs0": lin["vph_crit_cs0"],
            "vph_1d_kmax_cs0": float(vph_1d),
            "vph_obl_lin_cs0": float(vph_obl),
            "k_max_lde": lin["k_max_lde"],
            "cond_est_obl_matched": float(est_obl),
            "cond_est_1d_matched": float(est_1d),
            "cond_est_sens_low": float(sens_lo),
            "cond_est_sens_high_mod": float(sens_hi),
            "cond_est_unquenched_grow": float(est_unquenched),
            "cond_est_1d_strong_eta0322": float(est_1d_strong_eta),
            "cond_est_alpha045_vph1d": float(est_alpha045_vph1d),
            "verdict": verdict,
        })
        print(f"  {r['name'][:52]:52s} | cut={lin['theta_cut_deg']:4.1f} <c>={lin['cos_obl_lin']:.2f} | "
              f"vph1D={vph_1d:.3f} {r['d_ion']}D={vph_obl:.3f} | "
              f"est{r['d_ion']}D={est_obl:.4f} 1D={est_1d:.4f} | sens=[{sens_lo:.4f}, {sens_hi:.4f}]")
    out["regime_evaluations"] = evals

    # 2b. Oblique-cone weighting & drift sensitivity audit: compare k_max(theta) ridge
    # against full (k, theta) volume integrals (gamma*k^(d-1) and gamma^2*k^(d-1)) and u_d range.
    obl_sens = []
    for label, mu_s, th_s, tp_s, dim_s, uds_s in [
        ("Li+2025 (d=2, mu=100, th=0.02)", 100.0, 0.02, None, 2, [0.25, 0.50, 1.00]),
        ("Realistic in-plane (d=3, mu=1836, th=0.02)", 1836.15, 0.02, None, 3, [0.25, 0.50, 1.00]),
        ("Magnetotail cold-ion (d=3, fc=0.1, tc=0.01)", 1836.15, None, (0.1, 0.01, 1.0), 3, [0.75, 0.80, 1.00, 1.20]),
        ("Magnetotail very-cold (d=3, fc=0.05, tc=0.001)", 1836.15, None, (0.05, 0.001, 1.0), 3, [0.35, 0.50, 0.80]),
    ]:
        if tp_s is None:
            ch_s = lambda v, mu_s=mu_s, th_s=th_s: p1.ion_chi_unscaled_single(v, mu_s, th_s)
        else:
            fc_s, tc_s, thh_s = tp_s
            ch_s = lambda v, mu_s=mu_s, fc_s=fc_s, tc_s=tc_s, thh_s=thh_s: p1.ion_chi_unscaled_two_pop(v, mu_s, fc_s, tc_s, thh_s)
        rows_s = []
        for ud_s in uds_s:
            res_s = matched_kinetic_phase_speeds(e_max, mu_s, theta=th_s, twopop=tp_s, ud_ref=ud_s, dim=dim_s)
            th_cut = math.acos(min(1.0, res_s["ud_crit_vte"] / res_s["ud_eval_vte"]))
            ths = np.linspace(0.0, 0.96 * th_cut, 10)
            dth = float(ths[1] - ths[0])
            ks = np.linspace(0.10, max(2.2, 2.2 * res_s["k_max_lde"]), 16)
            dk = float(ks[1] - ks[0])
            w1, w1i, w2, w2i = 0.0, 0.0, 0.0, 0.0
            for idx, ang in enumerate(ths):
                ct, st = math.cos(float(ang)), math.sin(float(ang))
                ue = res_s["ud_eval_vte"] * ct
                if ue <= res_s["ud_crit_vte"] * 1.005:
                    continue
                gth = (st if dim_s == 3 else (0.5 if idx == 0 else 1.0)) * dth
                for kv in ks:
                    wr, gm, _ = p1.solve_growth_rate_at_k(e_max, ch_s, mu_s, ue, float(kv))
                    if gm is None or np.isnan(gm) or gm <= 1e-7:
                        continue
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

    # 3. Conditional High-beta_e Window (Theorem 2.3) with Exact 3D Oblique-Cone & 1D Phase Speeds
    windows = []
    for sp_label, mu in [("H+ (mu=1836)", 1836.15), ("Ar18+ (mu=4080)", (40.0 / 18.0) * 1836.15), ("PIC (mu=100)", 100.0)]:
        for theta in [0.02, 0.05, 0.10]:
            lin = matched_kinetic_phase_speeds(e_max, mu, theta=theta, ud_ref=0.35, dim=3)
            ud_c_cs0 = lin["ud_crit_cs0"]
            vph_1d = lin["vph_1d_kmax_cs0"]
            vph_3d = lin["vph_obl_lin_cs0"]
            vph_lo = min(lin["vph_crit_cs0"], vph_1d)
            for delta_de in [1.0, 2.0, 5.0]:
                be_max_stab = 2.0 * mu / ((delta_de * ud_c_cs0) ** 2)
                L_stag = max(1.0, math.log(math.sqrt(mu) / delta_de))
                L_conv = delta_de / math.sqrt(mu)

                def be_min(L_eff, alpha, vph, f_app=0.2, d_ion=3.0):
                    return 2.0 * ((2.0 * f_app * vph * L_eff) / (d_ion * alpha)) ** 2

                be_min_stag_3d = be_min(L_stag, 0.15, vph_3d)
                be_min_stag_1d = be_min(L_stag, 0.15, vph_1d)
                # Quenched sensitivity over alpha in [0.10, 0.25] and vph in [vph_lo, vph_3d]:
                be_min_stag_lo = be_min(L_stag, 0.25, vph_lo)
                be_min_stag_hi = be_min(L_stag, 0.10, vph_3d)
                be_min_conv_3d = be_min(L_conv, 0.15, vph_3d)
                be_min_conv_1d = be_min(L_conv, 0.15, vph_1d)

                windows.append({
                    "species": sp_label, "mu": float(mu), "theta": theta,
                    "delta_de": delta_de, "ud_crit_cs0": float(ud_c_cs0),
                    "theta_cut_deg": lin["theta_cut_deg"],
                    "cos_obl_3d": lin["cos_obl_lin"],
                    "vph_1d_kmax_cs0": float(vph_1d),
                    "vph_3d_obl_cs0": float(vph_3d),
                    "beta_e_max_stab": float(be_max_stab),
                    "beta_e_min_stag_3d_nom": float(be_min_stag_3d),
                    "beta_e_min_stag_1d_nom": float(be_min_stag_1d),
                    "beta_e_min_stag_sens_range": [float(be_min_stag_lo), float(be_min_stag_hi)],
                    "window_open_stagnation_3d": bool(be_max_stab > be_min_stag_3d),
                    "window_open_stagnation_sens_hi": bool(be_max_stab > be_min_stag_hi),
                    "beta_e_min_conv_3d_nom": float(be_min_conv_3d),
                    "beta_e_min_conv_1d_nom": float(be_min_conv_1d),
                    "window_open_convective": bool(be_max_stab > be_min_conv_3d),
                })
    out["high_beta_windows"] = windows
    print("\n=== Conditional High-beta_e Window (f_app=0.2, delta=2 d_e, exact 3D oblique cone) ===")
    for w in windows:
        if w["delta_de"] == 2.0:
            lo, hi = w["beta_e_min_stag_sens_range"]
            print(f"  {w['species']:16s} th={w['theta']:.2f} (vph1D={w['vph_1d_kmax_cs0']:.2f}, 3D={w['vph_3d_obl_cs0']:.2f}): "
                  f"beta_max={w['beta_e_max_stab']:7.1f} | stag beta_min 3D={w['beta_e_min_stag_3d_nom']:5.1f}, "
                  f"1D={w['beta_e_min_stag_1d_nom']:5.1f}, sens=[{lo:4.1f}, {hi:5.1f}]")

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "part2_regime_map.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    compute_regime_map()
