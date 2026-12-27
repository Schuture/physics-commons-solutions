#!/usr/bin/env python3
"""
Unified Thermodynamic, Convention, and Linear-Response Audit of Elastic-Modulus
Anomalies vs Static Tc Strain Derivatives in Tetragonal Sr2RuO4 (PC-005628).

Reproduces all tables, exact matrix identities, Kramers-Kronig checks,
A1g in-band dispersion minimax LP bounds, Rayleigh-Ritz RUS mode weights,
c66 conditional two-frequency Pareto bounds, Lupien (2001) single- and
two-frequency attenuation audits, B1g plot-read slope-window sensitivity,
and 2D tight-binding van Hove pre-strain convergence tables reported in
solution.md.

Run with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 analyze_sro_ehrenfest.py
"""

import csv
from fractions import Fraction
import json
import math
import os
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares, linear_sum_assignment, linprog, minimize
from scipy.special import erfc

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def save_csv(filename, fieldnames, rows):
    path = os.path.join(OUT_DIR, filename)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    return path


def load_csv_rows(filename):
    path = os.path.join(OUT_DIR, filename)
    with open(path, "r", newline="") as f:
        return list(csv.DictReader(f))


# =============================================================================
# 1. CANONICAL PUBLISHED EXPERIMENTAL PARAMETERS
# =============================================================================
# Elastic moduli at 4 K from Ghosh et al., Nat. Phys. 17, 199 (2021) [arXiv:2002.06130]
C_A1g1 = 190.8e9   # (c11 + c12)/2 [Pa]
C_33   = 257.2e9   # c33 [Pa]
C_13   = 85.0e9    # c13 [Pa]
C_B1g  = 53.1e9    # (c11 - c12)/2 [Pa]
C_66_G = 65.5e9    # c66 (Ghosh 2021) [Pa]
C_44   = 69.5e9    # c44 [Pa]
C_11   = C_A1g1 + C_B1g  # 243.9 GPa
C_12   = C_A1g1 - C_B1g  # 137.7 GPa

# Pulse-echo 4 K moduli from Benhabib et al., Nat. Phys. 17, 194 (2021) [arXiv:2002.05916]
C_66_B = 64.3e9    # c66 (Benhabib 2021) [Pa]
RHO    = 5956.2    # kg/m^3 (a=3.862 A, c=12.722 A, M=340.31 g/mol; Benhabib: 5950, Kurihara: 5960)

# Molar volume and specific heat (Ghosh 2021 Fig. 4a: C_N/T = 40, C_S/T = 65, Delta C/T = 25 mJ/(mol K^2))
N_A    = 6.02214076e23
V_MOL  = N_A * (3.862e-10) ** 2 * (12.722e-10) / 2.0  # 5.713e-5 m^3/mol
CN_T   = 40e-3 / V_MOL          # 700.1 J/(m^3 K^2)
CS_T   = 65e-3 / V_MOL          # 1137.7 J/(m^3 K^2)
DC_T_G = 25e-3 / V_MOL          # 437.6 J/(m^3 K^2) (Ghosh exact; rounded 450 in Ghosh SI)
DC_T_M = 570.0 / 1.50           # 380.0 J/(m^3 K^2) (Mattoni 2509.10215: Delta C = 570 J/(m^3 K), Tc = 1.5 K)
TC_G   = 1.43                   # K (Ghosh 2021 RUS crystal)
TC_M   = 1.50                   # K (Mattoni 2025/2026)

# Ghosh 2021 Table 2 fractional jumps Delta c / c (x 10^-5) and total uncertainties (x 10^-5)
GHOSH_JUMPS = {
    "A1g1": (5.35e-5, 0.25e-5, C_A1g1),
    "A1g2": (3.79e-5, 0.39e-5, C_33),
    "A1g3": (10.74e-5, 0.72e-5, C_13),
    "B1g":  (-0.07e-5, 0.64e-5, C_B1g),
    "Eg":   (0.22e-5, 0.46e-5, C_44),
    "B2g":  (1.75e-5, 0.25e-5, C_66_G),
}

# Benhabib 2021 (169 MHz): Delta v_s / v_s = 0.2 ppm => Delta c_66 / c_66 = 2 * 0.2 ppm = 0.4 ppm
DC66_G = C_66_G * 1.75e-5          # 1.14625 MPa
DC66_B = C_66_B * (2.0 * 0.2e-6)   # 0.02572 MPa (true modulus jump; Mattoni used 0.2 ppm directly)
DC66_B_201 = 0.15e6                # 0.15 MPa (Benhabib 201 MHz second spectrometer, with mode contamination)

F_RUS    = 2.5e6
W_RUS    = 2.0 * math.pi * F_RUS
F_RUS_LO21, F_RUS_HI21 = 1.679e6, 2.817e6   # Ghosh 2021 Fig. 5 (18 resonances)
F_RUS_LO22, F_RUS_HI22 = 1.736e6, 3.134e6   # Ghosh 2022 Fig. 4 (18 resonances)
F_PE_103 = 103.4e6
W_PE_103 = 2.0 * math.pi * F_PE_103
F_PE_66  = 169.0e6
W_PE_66  = 2.0 * math.pi * F_PE_66
F_PE_11  = 83.0e6
W_PE_11  = 2.0 * math.pi * F_PE_11


# =============================================================================
# MODULE 1: ELASTIC TENSOR, 2x2 A1g EHRENFEST, ADIABATIC vs ISOTHERMAL, AUDIT
# =============================================================================
def module1_thermodynamic_audit():
    C6 = np.array([
        [C_11, C_12, C_13, 0,    0,    0     ],
        [C_12, C_11, C_13, 0,    0,    0     ],
        [C_13, C_13, C_33, 0,    0,    0     ],
        [0,    0,    0,    C_44, 0,    0     ],
        [0,    0,    0,    0,    C_44, 0     ],
        [0,    0,    0,    0,    0,    C_66_G],
    ], dtype=float)
    S6 = np.linalg.inv(C6)
    inv_err = float(np.max(np.abs(C6 @ S6 - np.eye(6))))

    nu_xy = -S6[1, 0] / S6[0, 0]
    nu_xz = -S6[2, 0] / S6[0, 0]
    nu_zx = -S6[0, 2] / S6[2, 2]
    B_mod = (C_A1g1 * C_33 - C_13 ** 2) / (C_A1g1 + C_33 - 2.0 * C_13)

    # Verify Jerzembeck 2024 Eq. (24)
    j24_check = {
        "deps_d_ds110": (S6[0, 0] + S6[0, 1]) * 1e9,
        "deps_3_ds110": S6[2, 0] * 1e9,
        "deps_d_ds001": 2.0 * S6[0, 2] * 1e9,
        "deps_3_ds001": S6[2, 2] * 1e9,
        "deps_d_dshyd": 2.0 * (S6[0, 0] + S6[0, 1] + S6[0, 2]) * 1e9,
        "deps_3_dshyd": (2.0 * S6[2, 0] + S6[2, 2]) * 1e9,
    }

    # Exact 2x2 A1g stiffness block in basis (eps_A1g1 = eps_xx+eps_yy, eps_A1g2 = eps_zz)
    C_A = np.array([[C_A1g1, C_13], [C_13, C_33]], dtype=float)

    static_sets = {
        "Forsythe(-216)+Jerzembeck22(+76)": np.array([0.216 - 0.076, 0.076]) * 1e-9,
        "Forsythe(-216)+Mattoni(+79)":      np.array([0.216 - 0.079, 0.079]) * 1e-9,
        "Jerzembeck24(+64)+Jerzembeck22(+76)": np.array([2.0 * 0.064, 0.076]) * 1e-9,
    }
    a1g_static = {}
    for label, grad_sigma in static_sets.items():
        grad_eps = C_A @ grad_sigma
        dc_T = -DC_T_G * np.outer(grad_eps, grad_eps)
        d_beta = -DC_T_G * grad_eps
        dc_S_r0 = (CN_T / CS_T) * dc_T
        beta_N_aniso = np.array([-0.184 * d_beta[0], -0.12 * d_beta[1]])
        v_eff = CN_T * d_beta - DC_T_G * beta_N_aniso
        dc_S_aniso = -(1.0 / (CN_T * CS_T * DC_T_G)) * np.outer(v_eff, v_eff)
        beta_S = beta_N_aniso + d_beta
        dc_S_direct = dc_T + (np.outer(beta_S, beta_S) / CS_T - np.outer(beta_N_aniso, beta_N_aniso) / CN_T)
        matrix_id_err = float(np.max(np.abs(dc_S_aniso - dc_S_direct)))
        rank1_det_err = float(abs(np.linalg.det(dc_S_aniso)) / (abs(dc_S_aniso[0, 0] * dc_S_aniso[1, 1]) + 1e-30))

        r_grun = -0.184
        ratio_ad_grun = ((CN_T - r_grun * DC_T_G) ** 2) / (CN_T * CS_T)
        dc_S_grun = ratio_ad_grun * dc_T

        a1g_static[label] = {
            "dTc_deps_A1g1_mK_pct": float(grad_eps[0] * 10.0),
            "dTc_deps_zz_mK_pct": float(grad_eps[1] * 10.0),
            "dc_iso_MPa": [float(-dc_T[0, 0] / 1e6), float(-dc_T[1, 1] / 1e6), float(-dc_T[0, 1] / 1e6)],
            "dc_ad_r0_MPa": [float(-dc_S_r0[0, 0] / 1e6), float(-dc_S_r0[1, 1] / 1e6), float(-dc_S_r0[0, 1] / 1e6)],
            "dc_ad_grun_MPa": [float(-dc_S_grun[0, 0] / 1e6), float(-dc_S_grun[1, 1] / 1e6), float(-dc_S_grun[0, 1] / 1e6)],
            "matrix_identity_max_err_Pa": matrix_id_err,
            "adiabatic_rank1_det_rel_err": rank1_det_err,
        }

    r_grun_canonical = -0.184
    ratio_ad_grun = ((CN_T - r_grun_canonical * DC_T_G) ** 2) / (CN_T * CS_T)

    # Thermal diffusion adiabaticity omega / omega_th across frequencies
    alpha_th_S = 8.61e-3   # m^2/s (Ghosh 2021 SI)
    alpha_th_c = 5.0e-5    # m^2/s (Ghosh 2021 SI, c-axis)
    L_sample = 1.5e-3      # m (Ghosh 2021 RUS sample)
    v_L = math.sqrt(C_11 / RHO)
    adiabaticity = {}
    for f_hz in [1.0, 1e3, 1e4, 2.5e6, 20e6, 83e6, 169e6, 760e6]:
        w = 2.0 * math.pi * f_hz
        q_eff = max(math.pi / L_sample, w / v_L)
        w_th = alpha_th_S * q_eff * q_eff
        w_th_c = alpha_th_c * q_eff * q_eff
        adiabaticity[f"{f_hz:.3g}_Hz"] = {
            "omega_s-1": w, "q_eff_m-1": q_eff,
            "omega_th_ab_s-1": w_th, "omega_over_omega_th_ab": w / w_th,
            "omega_over_omega_th_c": w / w_th_c,
        }

    # Grube 2024 thermal expansion cross-check across Delta C/T values
    da_a, da_c = -0.42e-7, -0.52e-7
    th_exp = {}
    for lbl, dC_T in [("Mattoni_380", 380.0), ("Ghosh_exact_437.6", DC_T_G), ("Clean_optimal_500", 500.0)]:
        dT_dszz = -da_c / dC_T * 1e9
        dT_dsA1 = -2.0 * da_a / dC_T * 1e9
        dT_dphyd = -(dT_dsA1 + dT_dszz)
        d_beta = C_A @ np.array([2.0 * da_a, da_c])
        grad_e = -d_beta / dC_T
        th_exp[lbl] = {
            "dTc_dszz_mK_GPa": dT_dszz * 1e3,
            "dTc_dphyd_mK_GPa": dT_dphyd * 1e3,
            "dTc_deps_A1g1_mK_pct": float(grad_e[0] * 10.0),
            "dTc_deps_zz_mK_pct": float(grad_e[1] * 10.0),
            "ratio_to_Forsythe_216": abs(dT_dphyd) / 0.216,
            "ratio_to_J22_76": abs(dT_dszz) / 0.076,
        }

    # Ghosh RUS bulk modulus jump
    dcA1_G = C_A1g1 * 5.35e-5
    dc33_G = C_33 * 3.79e-5
    dc13_G = C_13 * 10.74e-5
    B_below = ((C_A1g1 - dcA1_G) * (C_33 - dc33_G) - (C_13 - dc13_G) ** 2) / (
        (C_A1g1 - dcA1_G) + (C_33 - dc33_G) - 2.0 * (C_13 - dc13_G)
    )
    dB_G = B_mod - B_below
    dT_dP_RUS_G = math.sqrt(dB_G / (B_mod ** 2 * DC_T_G)) * 1e9
    dT_dP_RUS_ad = dT_dP_RUS_G / math.sqrt(ratio_ad_grun)

    primary_static = a1g_static["Forsythe(-216)+Jerzembeck22(+76)"]
    alpha_W = np.array([
        7.50, 6.09, 6.36, 6.63, 6.73, 6.45, 6.05, 5.86, 5.89,
        7.35, 6.31, 6.69, 6.76, 6.76, 6.46, 6.51, 6.12, 5.99
    ])
    Tpp_B1g_W = 2.0 * alpha_W / ((1.0 + nu_xy) ** 2) * 1000.0
    Tpp_B1g_W_mean = float(Tpp_B1g_W.mean())
    Tpp_B1g_W_std = float(Tpp_B1g_W.std(ddof=1))
    # Nominal plot-read Ghosh B1g slope break: Delta(dc_B1g/dT) = +27.0 +/- 2.5 MPa/K
    Tpp_B1g_G = (27.0e6 / DC_T_G) / 10.0

    rows = [
        {
            "channel": "A1g,1", "modulus": "(c11+c12)/2", "strain_def": "eps_xx+eps_yy", "order": "1st (jump)",
            "static_value": f"{primary_static['dTc_deps_A1g1_mK_pct']:.0f} mK/%",
            "ultrasound_Mattoni_Table1": "1600 mK/%",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(dcA1_G/DC_T_G)*10:.0f} mK/% (iso) / {math.sqrt(dcA1_G/(ratio_ad_grun*DC_T_G))*10:.0f} mK/% (ad)",
            "ratio_RUS_over_static_slope": f"{(math.sqrt(dcA1_G/DC_T_G)*10)/primary_static['dTc_deps_A1g1_mK_pct']:.2f}x (iso), {(math.sqrt(dcA1_G/(ratio_ad_grun*DC_T_G))*10)/primary_static['dTc_deps_A1g1_mK_pct']:.2f}x (ad)",
            "ratio_RUS_over_static_dc": f"{(dcA1_G/1e6)/primary_static['dc_iso_MPa'][0]:.1f}x (iso), {(dcA1_G/1e6)/primary_static['dc_ad_grun_MPa'][0]:.1f}x (ad)",
            "audit_status": "Open / unresolved fit: adiabaticity widens excess to 27.7x; 2.5 MHz loss (18.1 MPa) is O(10 MPa) but single-tau fit (117 ns) requires >=2.07x in-band RUS dispersion"
        },
        {
            "channel": "A1g,2", "modulus": "c33", "strain_def": "eps_zz", "order": "1st (jump)",
            "static_value": f"{primary_static['dTc_deps_zz_mK_pct']:.0f} mK/%",
            "ultrasound_Mattoni_Table1": "1600 mK/%",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(dc33_G/DC_T_G)*10:.0f} mK/% (iso) / {math.sqrt(dc33_G/(ratio_ad_grun*DC_T_G))*10:.0f} mK/% (ad)",
            "ratio_RUS_over_static_slope": f"{(math.sqrt(dc33_G/DC_T_G)*10)/primary_static['dTc_deps_zz_mK_pct']:.2f}x (iso), {(math.sqrt(dc33_G/(ratio_ad_grun*DC_T_G))*10)/primary_static['dTc_deps_zz_mK_pct']:.2f}x (ad)",
            "ratio_RUS_over_static_dc": f"{(dc33_G/1e6)/primary_static['dc_iso_MPa'][1]:.1f}x (iso), {(dc33_G/1e6)/primary_static['dc_ad_grun_MPa'][1]:.1f}x (ad)",
            "audit_status": "Open / unresolved fit: adiabaticity widens excess to 29.4x; 2.5 MHz loss (10.2 MPa) implies discrepant tau=69 ns vs 117 ns in A1g,1 and >=1.63x in-band dispersion"
        },
        {
            "channel": "A1g,3 / Bulk B", "modulus": "c13 / B", "strain_def": "p_hyd", "order": "1st (jump)",
            "static_value": "216 mK/GPa (Forsythe) / 204 (J24)",
            "ultrasound_Mattoni_Table1": "900 mK/GPa (Ghosh)",
            "ultrasound_corrected_Ghosh_dC": f"{dT_dP_RUS_G*1e3:.0f} mK/GPa (iso) / {dT_dP_RUS_ad*1e3:.0f} mK/GPa (ad)",
            "ratio_RUS_over_static_slope": f"{(dT_dP_RUS_G/0.216):.2f}x (iso), {(dT_dP_RUS_ad/0.216):.2f}x (ad)",
            "ratio_RUS_over_static_dc": f"{(dc13_G/1e6)/primary_static['dc_iso_MPa'][2]:.1f}x (c13 iso), {(dc13_G/1e6)/primary_static['dc_ad_grun_MPa'][2]:.1f}x (ad)",
            "audit_status": "Open / unresolved fit: approximate rank-1 ratios in Re (1.20) and Im (0.85), but tau=107 ns requires >=2.00x in-band dispersion"
        },
        {
            "channel": "B1g", "modulus": "(c11-c12)/2", "strain_def": "eps_xx-eps_yy", "order": "2nd (slope break)",
            "static_value": f"+{Tpp_B1g_W_mean:.0f} +/- {Tpp_B1g_W_std:.0f} mK/%^2 (Watson); <90 quoted (Mattoni Fig 2f)",
            "ultrasound_Mattoni_Table1": "-7300 mK/%^2 (sign error)",
            "ultrasound_corrected_Ghosh_dC": f"+{Tpp_B1g_G:.0f} +/- 570 mK/%^2 (plot-read; window span +4898 to +6760)",
            "ratio_RUS_over_static_slope": f"{Tpp_B1g_G/Tpp_B1g_W_mean:.2f}x vs Watson static",
            "ratio_RUS_over_static_dc": "1.08x vs Watson (plot-read); Mattoni conflict open",
            "audit_status": "Sign/dC fix reconciles plot-read Ghosh slope break with Watson static [100] within ~8%; static-vs-static conflict with Mattoni Fig 2f remains open (2 K transfer unmeasured)"
        },
        {
            "channel": "B2g (Ghosh 2.5 MHz)", "modulus": "c66", "strain_def": "eps_xy = eps_6/2", "order": "1st (jump)",
            "static_value": "<6 mK/% (Mattoni), <26 mK/% (J24)",
            "ultrasound_Mattoni_Table1": "750 mK/% (chiral isotropic)",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(2*DC66_G/DC_T_G)*10:.0f} mK/% (chiral) / {2*math.sqrt(DC66_G/DC_T_G)*10:.0f} mK/% (nematic)",
            "ratio_RUS_over_static_slope": f">{(2*math.sqrt(DC66_G/DC_T_G)*10)/6.0:.0f}x (nematic) vs Mattoni",
            "ratio_RUS_over_static_dc": f">{DC66_G/(DC_T_G*0.30**2):.0f}x (nematic)",
            "audit_status": "Open: exceeds homogeneous GL limits; conditional two-frequency passive-overdamped bound clashes with Lupien 103.4/169 MHz collapse if both crystals share one linear response"
        },
        {
            "channel": "B2g (Benhabib 169 MHz)", "modulus": "c66", "strain_def": "eps_xy = eps_6/2", "order": "1st (jump)",
            "static_value": "<6 mK/% (Mattoni), <26 mK/% (J24)",
            "ultrasound_Mattoni_Table1": "70 mK/% (used dv/v as dc/c)",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(2*DC66_B/DC_T_G)*10:.0f} mK/% (chiral) / {2*math.sqrt(DC66_B/DC_T_G)*10:.0f} mK/% (nematic)",
            "ratio_RUS_over_static_slope": f">{(2*math.sqrt(DC66_B/DC_T_G)*10)/6.0:.0f}x (nematic) vs Mattoni",
            "ratio_RUS_over_static_dc": f">{DC66_B/(DC_T_G*0.30**2):.0f}x (nematic)",
            "audit_status": "Open: dv/v->dc/c factor-of-2 fix widens gap by sqrt(2); sample-dependence vs nonlinear amplitude-dependent response remains open"
        },
        {
            "channel": "B2g (2nd order)", "modulus": "c66", "strain_def": "eps_xy = eps_6/2", "order": "2nd (slope break)",
            "static_value": "<60 mK/%^2 (raw) / <380 mK/%^2 (Taylor 1/2 + range 0.056%)",
            "ultrasound_Mattoni_Table1": "+280 mK/%^2 (sign & 4x error)",
            "ultrasound_corrected_Ghosh_dC": "-1000 mK/%^2 in eps_xy (-250 in eps_6; low SNR)",
            "ratio_RUS_over_static_slope": "Sign & Voigt factor 4 corrected",
            "ratio_RUS_over_static_dc": "Low SNR in Ghosh Fig 3c",
            "audit_status": "Convention fix: Mattoni Table 1 dropped Voigt factor 4 (d^2 f_el/d eps_xy^2 = 4 c66) and flipped sign"
        },
        {
            "channel": "Eg", "modulus": "c44", "strain_def": "eps_zx = eps_5/2", "order": "1st (jump)",
            "static_value": "<6 mK/% (Mattoni)",
            "ultrasound_Mattoni_Table1": "no coupling",
            "ultrasound_corrected_Ghosh_dC": "0 (measured 2.2 +/- 4.6 ppm, null)",
            "ratio_RUS_over_static_slope": "Consistent null",
            "ratio_RUS_over_static_dc": "Consistent null",
            "audit_status": "Consistent null (symmetry-forbidden bilinear coupling)"
        },
    ]
    save_csv("channel_audit.csv", list(rows[0].keys()), rows)

    return {
        "elastic_inv_err": inv_err,
        "nu_xy": float(nu_xy), "nu_xz": float(nu_xz), "nu_zx": float(nu_zx),
        "B_mod_GPa": float(B_mod / 1e9), "dB_over_B_RUS": float(dB_G / B_mod),
        "jerzembeck24_strain_derivs": j24_check,
        "dC_T_Ghosh_exact": float(DC_T_G), "CN_over_CS": float(CN_T / CS_T),
        "ratio_ad_grun": float(ratio_ad_grun),
        "r_crit_ad_eq_iso": float(-(CN_T / DC_T_G) * (math.sqrt(CS_T / CN_T) - 1.0)),
        "a1g_static": a1g_static,
        "thermal_expansion": th_exp,
        "adiabaticity_omega_over_omega_th": adiabaticity,
        "B1g_Watson_mean_mK_pct2": Tpp_B1g_W_mean,
        "B1g_Watson_std_mK_pct2": Tpp_B1g_W_std,
        "B1g_Ghosh_nominal_mK_pct2": float(Tpp_B1g_G),
    }


# =============================================================================
# MODULE 2: 4TH-RANK ELASTIC TENSOR ROTATION (ALIGNMENT LEAKAGE CHECK)
# =============================================================================
def module2_alignment_leakage():
    dC_voigt = np.array([
        [10.208, 10.208, 9.129, 0, 0, 0],
        [10.208, 10.208, 9.129, 0, 0, 0],
        [9.129,  9.129,  9.748, 0, 0, 0],
        [0,      0,      0,     0, 0, 0],
        [0,      0,      0,     0, 0, 0],
        [0,      0,      0,     0, 0, 0],
    ])
    vmap = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    dC4 = np.zeros((3, 3, 3, 3))
    for a, (i, j) in enumerate(vmap):
        for b, (k, l) in enumerate(vmap):
            for ii, jj in [(i, j), (j, i)]:
                for kk, ll in [(k, l), (l, k)]:
                    dC4[ii, jj, kk, ll] = dC_voigt[a, b]

    def rot_z(rad):
        c, s = math.cos(rad), math.sin(rad)
        return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])

    def rot_x(rad):
        c, s = math.cos(rad), math.sin(rad)
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])

    results = []
    for phi_z, theta_x in [(2.0, 0.0), (0.0, 2.0), (2.0, 2.0), (5.0, 5.0), (45.0, 2.0)]:
        R = rot_z(math.radians(phi_z)) @ rot_x(math.radians(theta_x))
        dC4_p = np.einsum("im,jn,ko,lp,mnop->ijkl", R, R, R, R, dC4)
        results.append({
            "phi_z_deg": phi_z, "theta_x_deg": theta_x,
            "leaked_dc66_MPa": float(dC4_p[0, 1, 0, 1]),
            "leaked_dcB1g_MPa": float(0.5 * (dC4_p[0, 0, 0, 0] - dC4_p[0, 0, 1, 1])),
            "leaked_dc44_MPa": float(dC4_p[1, 2, 1, 2]),
        })
    return results


# =============================================================================
# EXACT RATIONAL STURM-THEOREM CONTINUOUS [0, inf] DUAL PROOF CERTIFICATES
# =============================================================================
def _poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def _poly_add(a, b):
    res = [Fraction(0)] * max(len(a), len(b))
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] += v
    return _poly_trim(res)


def _poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va == 0:
            continue
        for j, vb in enumerate(b):
            if vb != 0:
                res[i + j] += va * vb
    return _poly_trim(res)


def _poly_scale(a, s):
    return _poly_trim([v * s for v in a])


def _poly_deriv(a):
    return [Fraction(0)] if len(a) <= 1 else _poly_trim([a[i] * i for i in range(1, len(a))])


def _poly_rem(a, b):
    a, b = _poly_trim(a), _poly_trim(b)
    db, lb = len(b) - 1, b[-1]
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        shift = (len(a) - 1) - db
        coef = a[-1] / lb
        for i in range(db + 1):
            a[shift + i] -= coef * b[i]
        a = _poly_trim(a)
    return a


def _poly_gcd(a, b):
    a, b = _poly_trim(a), _poly_trim(b)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, _poly_rem(a, b)
    if a[-1] != 0:
        a = _poly_scale(a, Fraction(1) / a[-1])
    return a


def _poly_div_exact(a, b):
    a, b = _poly_trim(a), _poly_trim(b)
    db, lb = len(b) - 1, b[-1]
    q = [Fraction(0)] * max(1, len(a) - db)
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        shift = (len(a) - 1) - db
        coef = a[-1] / lb
        q[shift] = coef
        for i in range(db + 1):
            a[shift + i] -= coef * b[i]
        a = _poly_trim(a)
    return _poly_trim(q)


def sturm_count_positive_roots(p):
    """Exact count of distinct real roots of rational polynomial p(x) in (0, +inf)."""
    p = _poly_trim(p)
    while len(p) > 1 and p[0] == 0:
        p = p[1:]
    if len(p) <= 1:
        return 0
    g = _poly_gcd(p, _poly_deriv(p))
    if len(g) > 1:
        p = _poly_div_exact(p, g)

    def _norm(q):
        q = _poly_trim(q)
        if len(q) == 1 and q[0] == 0:
            return q
        sc = abs(q[-1])
        return [c / sc for c in q]

    chain = [_norm(p), _norm(_poly_deriv(p))]
    while len(chain[-1]) > 1:
        rem = _poly_rem(chain[-2], chain[-1])
        if len(rem) == 1 and rem[0] == 0:
            break
        chain.append(_norm([-c for c in rem]))

    def _changes(vals):
        nz = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    return _changes([q[0] for q in chain]) - _changes([q[-1] for q in chain])


def _to_frac(val, max_den=10**8):
    return Fraction(float(val)).limit_denominator(max_den)


def certify_a1g_minimax_sturm(target_wtau, r_lo_re, r_hi_re, r_lo_et, r_hi_et, M_cert, n_x=4000):
    """
    Construct a Farkas/LP dual infeasibility certificate (y1, y2, u1>=0, u2>=0) for M = M_cert
    and verify via exact rational Sturm's theorem that D(x)*g(x) > 0 for ALL x in [0, inf),
    proving NO passive overdamped measure dmu(tau)>=0 on [0, inf] can achieve ratio <= M_cert.
    """
    x_all = np.unique(np.concatenate(([0.0, float(target_wtau)], np.logspace(-6, 6, n_x))))
    f_rl = (1.0 + x_all ** 2) / (1.0 + (r_lo_re * x_all) ** 2)
    f_rh = (1.0 + x_all ** 2) / (1.0 + (r_hi_re * x_all) ** 2)
    f_el = x_all * (1.0 + x_all ** 2) / (1.0 + (r_lo_et * x_all) ** 2)
    f_eh = x_all * (1.0 + x_all ** 2) / (1.0 + (r_hi_et * x_all) ** 2)
    a1 = f_rl - M_cert * f_rh
    a2 = f_el - M_cert * f_eh
    A_ub = np.vstack([
        np.column_stack([-np.ones_like(x_all), -x_all, -a1, -a2, 1.0 + x_all]),
        np.array([0.0, -1.0, 0.0, -(1.0 / (r_lo_et ** 2) - M_cert / (r_hi_et ** 2)), 1.0]),
    ])
    res = linprog(
        c=np.array([0.0, 0.0, 0.0, 0.0, -1.0]),
        A_ub=A_ub, b_ub=np.zeros(len(x_all) + 1),
        A_eq=np.array([[1.0, target_wtau, 0.0, 0.0, 0.0]]), b_eq=np.array([-1.0]),
        bounds=[(None, None), (None, None), (0.0, None), (0.0, None), (None, 1.0)],
        method="highs",
    )
    if not res.success or res.x[4] <= 0:
        return {"certified": False, "M_cert": float(M_cert)}
    y1_f, y2_f, u1_f, u2_f, _ = res.x
    rl1 = Fraction(round(r_lo_re * 2500), 2500)
    rh1 = Fraction(round(r_hi_re * 2500), 2500)
    rl2 = Fraction(round(r_lo_et * 2500), 2500)
    rh2 = Fraction(round(r_hi_et * 2500), 2500)
    Mc = _to_frac(M_cert, 10**6)
    wt = _to_frac(target_wtau, 10**9)
    y1, y2, u1, u2 = _to_frac(y1_f, 10**7), _to_frac(y2_f, 10**7), _to_frac(u1_f, 10**7), _to_frac(u2_f, 10**7)

    D1 = [Fraction(1), Fraction(0), rl1 * rl1]
    D2 = [Fraction(1), Fraction(0), rh1 * rh1]
    D3 = [Fraction(1), Fraction(0), rl2 * rl2]
    D4 = [Fraction(1), Fraction(0), rh2 * rh2]
    D_re, D_et = _poly_mul(D1, D2), _poly_mul(D3, D4)
    D_all = _poly_mul(D_re, D_et)
    X2p1 = [Fraction(1), Fraction(0), Fraction(1)]
    X_X2p1 = [Fraction(0), Fraction(1), Fraction(0), Fraction(1)]
    P = _poly_mul([y1, y2], D_all)
    P = _poly_add(P, _poly_scale(_poly_mul(_poly_mul(X2p1, _poly_add(D2, _poly_scale(D1, -Mc))), D_et), u1))
    P = _poly_add(P, _poly_scale(_poly_mul(_poly_mul(X_X2p1, _poly_add(D4, _poly_scale(D3, -Mc))), D_re), u2))

    obj_val = y1 + wt * y2
    inf_val = y2 + u2 * (Fraction(1) / (rl2 * rl2) - Mc / (rh2 * rh2))
    n_roots = sturm_count_positive_roots(P)
    ok = (obj_val < 0) and (u1 >= 0) and (u2 >= 0) and (inf_val >= 0) and (P[0] > 0) and (P[-1] > 0) and (n_roots == 0)
    return {
        "certified": ok,
        "M_cert": float(Mc),
        "M_cert_frac": f"{Mc.numerator}/{Mc.denominator}",
        "wtau_frac": f"{wt.numerator}/{wt.denominator}",
        "band_ratios_frac": [f"{q.numerator}/{q.denominator}" for q in (rl1, rh1, rl2, rh2)],
        "dual_y1_y2_u1_u2_frac": [f"{q.numerator}/{q.denominator}" for q in (y1, y2, u1, u2)],
        "dual_obj_lt_0": float(obj_val),
        "inf_limit_ge_0": float(inf_val),
        "polynomial_degree": len(P) - 1,
        "P0_gt_0": float(P[0]),
        "Plead_gt_0": float(P[-1]),
        "sturm_positive_real_roots": n_roots,
    }


def certify_c66_bound_sturm(objective_kind, eta1_max_Pas=None, eps_back=5e-5, n_x=8000):
    """
    Construct an exact rational LP dual certificate (nu1, nu2, lam>=0) for the conditional c66
    lower bound (objective_kind in {'eta2_169', 'diff_103_169'}) and verify via exact rational
    Sturm's theorem (with conservative rational pi_hi = 3.141592654 > pi) that the dual slack
    polynomial P(x) > 0 for ALL x = w1*tau in [0, inf).
    """
    r2_f = Fraction(1690, 25)   # 67.6 exact
    r3_f = Fraction(1034, 25)   # 41.36 exact
    r2, r3 = float(r2_f), float(r3_f)
    DC1_mpa, DC2_mpa = DC66_G / 1e6, DC66_B / 1e6
    S = 1e10 / W_RUS
    x_grid = np.append(0.0, np.logspace(-6, 6, n_x))
    k1 = 1.0 / (1.0 + x_grid ** 2)
    k2 = 1.0 / (1.0 + (r2 * x_grid) ** 2)
    ke1 = x_grid / (1.0 + x_grid ** 2)
    if objective_kind == "eta2_169":
        c_obj = S * x_grid / (1.0 + (r2 * x_grid) ** 2)
    else:
        c_obj = S * (x_grid / (1.0 + (r3 * x_grid) ** 2) - x_grid / (1.0 + (r2 * x_grid) ** 2))

    if eta1_max_Pas is None:
        res = linprog(c=np.array([-DC1_mpa, -DC2_mpa]), A_ub=np.column_stack([k1, k2]), b_ub=c_obj,
                      bounds=[(None, None), (None, None)], method="highs")
        nu1_f, nu2_f, lam_f = res.x[0], res.x[1], 0.0
    else:
        rhs_e1 = W_RUS * eta1_max_Pas / 1e6
        res = linprog(c=np.array([-DC1_mpa, -DC2_mpa, rhs_e1]), A_ub=np.column_stack([k1, k2, -ke1]), b_ub=c_obj,
                      bounds=[(None, None), (None, None), (0.0, None)], method="highs")
        nu1_f, nu2_f, lam_f = res.x

    nu1_c = _to_frac(nu1_f - eps_back / DC1_mpa, 10**8)
    nu2_c = _to_frac(nu2_f, 10**8)
    lam_c = _to_frac(max(lam_f, 0.0), 10**8)
    pi_hi = Fraction(3141592654, 10**9)   # strictly > pi -> S_lo < S_true and W1_hi > W1_true
    S_lo = Fraction(2000, 1) / pi_hi
    W1_hi = Fraction(5000000, 1) * pi_hi

    D1 = [Fraction(1), Fraction(0), Fraction(1)]
    D2 = [Fraction(1), Fraction(0), r2_f * r2_f]
    D3 = [Fraction(1), Fraction(0), r3_f * r3_f]
    X = [Fraction(0), Fraction(1)]
    if objective_kind == "eta2_169":
        P = _poly_scale(_poly_mul(X, D1), S_lo)
        P = _poly_add(P, _poly_scale(D2, -nu1_c))
        P = _poly_add(P, _poly_scale(D1, -nu2_c))
        P = _poly_add(P, _poly_scale(_poly_mul(X, D2), lam_c))
    else:
        D2D3, D1D3 = _poly_mul(D2, D3), _poly_mul(D1, D3)
        P = _poly_scale(_poly_mul(_poly_mul(X, D1), _poly_add(D2, _poly_scale(D3, -1))), S_lo)
        P = _poly_add(P, _poly_scale(D2D3, -nu1_c))
        P = _poly_add(P, _poly_scale(D1D3, -nu2_c))
        P = _poly_add(P, _poly_scale(_poly_mul(X, D2D3), lam_c))

    n_roots = sturm_count_positive_roots(P)
    DC1_f, DC2_f = Fraction(114625, 100000), Fraction(2572, 100000)
    if eta1_max_Pas is None:
        B_cert = nu1_c * DC1_f + nu2_c * DC2_f
    else:
        B_cert = nu1_c * DC1_f + nu2_c * DC2_f - lam_c * (W1_hi * _to_frac(eta1_max_Pas, 10**6) / Fraction(10**6))
    ok = (nu1_c + nu2_c <= 0) and (lam_c >= 0) and (P[0] > 0) and (P[-1] > 0) and (n_roots == 0)
    return {
        "certified": ok,
        "objective_kind": objective_kind,
        "eta1_max_Pa_s": eta1_max_Pas,
        "B_lp_mP": round(float(-res.fun), 6),
        "B_cert_mP": round(float(B_cert), 6),
        "pi_upper_bound_frac": f"{pi_hi.numerator}/{pi_hi.denominator}",
        "dual_nu1_nu2_lam_frac": [f"{q.numerator}/{q.denominator}" for q in (nu1_c, nu2_c, lam_c)],
        "tau0_cond_nu1_plus_nu2_le_0": float(nu1_c + nu2_c),
        "polynomial_degree": len(P) - 1,
        "P0_gt_0": float(P[0]),
        "Plead_gt_0": float(P[-1]),
        "sturm_positive_real_roots": n_roots,
    }


# =============================================================================
# MODULE 3: A1g ANELASTIC FIT AUDIT, IN-BAND DISPERSION LP, RUS MODE CHECK
# =============================================================================
def cole_cole_dc(w, dc0, tau, alpha):
    return -dc0 / (1.0 + ((-1j * w * tau) ** alpha))


def kk_principal_value_re(w0, dc0, tau, alpha, n_grid, w_min=1e-2, w_max=1e16):
    u = np.linspace(math.log(w_min), math.log(w_max), n_grid)
    w = np.exp(u)
    im_w = np.imag(cole_cole_dc(w, dc0, tau, alpha))
    im_0 = float(np.imag(cole_cole_dc(w0, dc0, tau, alpha)))
    denom = w * w - w0 * w0
    near = np.abs(w - w0) / w0 < 1e-7
    integrand = np.zeros_like(w)
    integrand[~near] = (2.0 / math.pi) * w[~near] * (w[~near] * im_w[~near] - w0 * im_0) / denom[~near]
    if np.any(near):
        eps = 1e-6 * w0
        dim_dw = (np.imag(cole_cole_dc(w0 + eps, dc0, tau, alpha)) * (w0 + eps)
                  - np.imag(cole_cole_dc(w0 - eps, dc0, tau, alpha)) * (w0 - eps)) / (2.0 * eps)
        integrand[near] = (2.0 / math.pi) * (0.5 * dim_dw)
    return float(np.trapezoid(integrand, u))


def a1g_minimax_inband_lp(target_wtau, r_lo_re, r_hi_re, r_lo_et, r_hi_et, n_x=4000):
    """
    Over ALL passive overdamped linear relaxation measures dmu(tau) >= 0 matching
    Im[dc(w0)] / |Re[dc(w0)]| = target_wtau at w0 = 2*pi*2.5 MHz, compute:
      1) minimax M = min max( Re(r_lo_re*w0)/Re(r_hi_re*w0), eta(r_lo_et*w0)/eta(r_hi_et*w0) )
      2) min eta(r_lo_et*w0)/eta(r_hi_et*w0) subject to Re(r_lo_re*w0)/Re(r_hi_re*w0) <= 1.10.
    Uses reparameterization w_i = dmu_i / (1 + x_i^2) with x_i = w0*tau_i so all constraints are O(1).
    """
    x_all = np.unique(np.concatenate(([0.0, float(target_wtau)], np.logspace(-6, 6, n_x))))
    # Include exact x -> infinity compactification point (p_inf = lim x*w) so the LP covers [0, inf]
    f_rl = np.append((1.0 + x_all ** 2) / (1.0 + (r_lo_re * x_all) ** 2), 0.0)
    f_rh = np.append((1.0 + x_all ** 2) / (1.0 + (r_hi_re * x_all) ** 2), 0.0)
    f_el = np.append(x_all * (1.0 + x_all ** 2) / (1.0 + (r_lo_et * x_all) ** 2), 1.0 / (r_lo_et ** 2))
    f_eh = np.append(x_all * (1.0 + x_all ** 2) / (1.0 + (r_hi_et * x_all) ** 2), 1.0 / (r_hi_et ** 2))
    A_eq = np.vstack([np.append(np.ones_like(x_all), 0.0), np.append(x_all, 1.0)])
    b_eq = [1.0, target_wtau]
    c_zero = np.zeros_like(f_rl)

    lo, hi = 1.0, 3.5
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        r = linprog(c=c_zero, A_ub=np.vstack([f_rl - mid * f_rh, f_el - mid * f_eh]),
                    b_ub=[0.0, 0.0], A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        if r.success:
            hi = mid
        else:
            lo = mid
    minimax_val = hi

    lo2, hi2 = 1.0, 3.8
    for _ in range(24):
        mid = 0.5 * (lo2 + hi2)
        r = linprog(c=c_zero, A_ub=np.vstack([f_rl - 1.10 * f_rh, f_el - mid * f_eh]),
                    b_ub=[0.0, 0.0], A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        if r.success:
            hi2 = mid
        else:
            lo2 = mid
    eta_if_flat_re = hi2
    return float(minimax_val), float(eta_if_flat_re)


def rus_a1g_band_coverage_and_forward_inverse(N_max=10):
    """
    Rayleigh-Ritz (Visscher XYZ) eigenmode solver for Ghosh's 1.50 x 1.60 x 1.44 mm^3
    [110]-cut crystal:
      1) Verifies A1g-rich resonances span the entire 1.67-3.14 MHz RUS band.
      2) Matches the 18 resonance frequencies of Ghosh 2021 [1.679-2.817 MHz] and
         Ghosh 2022 [1.736-3.134 MHz] and tests what happens when a true frequency-
         dependent single-tau A1g Debye mode (zero true shear jumps) is inverted via
         Ghosh's frequency-independent least-squares RUS decomposition.
    """
    hx, hy, hz = 0.75e-3, 0.80e-3, 0.72e-3
    inv_h = np.array([1.0 / hx, 1.0 / hy, 1.0 / hz])
    I1 = np.array([0.0 if p % 2 else 2.0 / (p + 1.0) for p in range(2 * N_max + 2)])
    powers = [(l, m, n) for l in range(N_max + 1)
              for m in range(N_max + 1 - l)
              for n in range(N_max + 1 - l - m)]

    def rot_C(cA1, c33, c13, cB1, c66, c44):
        V = np.array([
            [cA1 + c66, cA1 - c66, c13, 0,   0,   0  ],
            [cA1 - c66, cA1 + c66, c13, 0,   0,   0  ],
            [c13,       c13,       c33, 0,   0,   0  ],
            [0,         0,         0,   c44, 0,   0  ],
            [0,         0,         0,   0,   c44, 0  ],
            [0,         0,         0,   0,   0,   cB1],
        ], dtype=float)
        vmap = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
        C4 = np.zeros((3, 3, 3, 3))
        for a, (i, j) in enumerate(vmap):
            for b, (k, l) in enumerate(vmap):
                for ii, jj in [(i, j), (j, i)]:
                    for kk, ll in [(k, l), (l, k)]:
                        C4[ii, jj, kk, ll] = V[a, b]
        return C4

    mod_vals = np.array([C_A1g1, C_33, C_13, C_B1g, C_66_G, C_44])
    B4_list = [rot_C(*[1.0 if j == k else 0.0 for j in range(6)]) for k in range(6)]
    all_modes = []
    modes_a1g_rich = []
    for gx in (0, 1):
        for gy in (0, 1):
            for gz in (0, 1):
                par = [(gx ^ 1, gy, gz), (gx, gy ^ 1, gz), (gx, gy, gz ^ 1)]
                basis = [(comp, l, m, n) for comp in range(3) for (l, m, n) in powers
                         if (l % 2 == par[comp][0]) and (m % 2 == par[comp][1]) and (n % 2 == par[comp][2])]
                nb = len(basis)
                comp_arr = np.array([b[0] for b in basis])
                L = np.array([b[1] for b in basis])
                Mp = np.array([b[2] for b in basis])
                Np = np.array([b[3] for b in basis])
                same_c = (comp_arr[:, None] == comp_arr[None, :])
                Mass = RHO * same_c * I1[L[:, None] + L[None, :]] * I1[Mp[:, None] + Mp[None, :]] * I1[Np[:, None] + Np[None, :]]
                P = np.stack([L, Mp, Np], axis=0)
                S = np.zeros((3, 3, nb, nb))
                for j in range(3):
                    for k in range(3):
                        pa, pb = P.copy(), P.copy()
                        ca, cb = pa[j].astype(float) * inv_h[j], pb[k].astype(float) * inv_h[k]
                        pa[j] = np.maximum(pa[j] - 1, 0)
                        pb[k] = np.maximum(pb[k] - 1, 0)
                        S[j, k] = (ca[:, None] * cb[None, :]
                                   * I1[pa[0][:, None] + pb[0][None, :]]
                                   * I1[pa[1][:, None] + pb[1][None, :]]
                                   * I1[pa[2][:, None] + pb[2][None, :]])

                def asm(C4):
                    K = np.zeros((nb, nb))
                    for i in range(3):
                        ii = np.where(comp_arr == i)[0]
                        if not len(ii): continue
                        for lc in range(3):
                            ll = np.where(comp_arr == lc)[0]
                            if not len(ll): continue
                            sub = np.zeros((len(ii), len(ll)))
                            for j in range(3):
                                for k in range(3):
                                    cv = C4[i, j, lc, k]
                                    if cv != 0.0:
                                        sub += cv * S[j, k][np.ix_(ii, ll)]
                            K[np.ix_(ii, ll)] += sub
                    return K

                K_mods = [asm(B4_list[k]) for k in range(6)]
                K_tot = sum(mod_vals[k] * K_mods[k] for k in range(6))
                evals, evecs = eigh(K_tot, Mass)
                for idx in range(len(evals)):
                    if evals[idx] < 1e6: continue
                    f_kHz = math.sqrt(evals[idx]) / (2.0 * math.pi * 1e3)
                    if 1550.0 <= f_kHz <= 3250.0:
                        v = evecs[:, idx]
                        al = np.array([mod_vals[k] * float(v @ K_mods[k] @ v) / evals[idx] for k in range(6)])
                        all_modes.append((f_kHz, al))
                        sum_a1g = float(al[0] + al[1] + al[2])
                        if 1650.0 <= f_kHz <= 3150.0 and sum_a1g >= 0.30:
                            modes_a1g_rich.append((round(f_kHz / 1e3, 3), round(float(al[0]), 3),
                                                   round(float(al[1]), 3), round(float(al[2]), 3), round(sum_a1g, 3)))
    all_modes.sort(key=lambda m: m[0])
    modes_a1g_rich.sort()

    # Match 18 resonances of Ghosh 2021 Fig. 5 and Ghosh 2022 Fig. 4
    ghosh21_kHz = [1679, 1736, 1850, 1871, 2151, 2169, 2364, 2484, 2495, 2542, 2549, 2551, 2560, 2573, 2764, 2770, 2789, 2817]
    ghosh22_kHz = [1736, 1850, 1871, 2063, 2073, 2129, 2151, 2364, 2484, 2495, 2542, 2549, 2573, 2764, 2770, 2789, 2817, 3134]
    f_calc = np.array([m[0] for m in all_modes])

    def match_set(targets):
        r_i, c_i = linear_sum_assignment(np.abs(np.array(targets)[:, None] - f_calc[None, :]))
        A = np.array([all_modes[c][1] for c in c_i])
        f_hz = np.array([targets[r] * 1e3 for r in r_i])
        rms_kHz = float(np.sqrt(np.mean([(targets[r] - f_calc[c]) ** 2 for r, c in zip(r_i, c_i)])))
        return A, f_hz, rms_kHz

    A21, f21, rms21 = match_set(ghosh21_kHz)
    A22, f22, rms22 = match_set(ghosh22_kHz)

    fi_rows = []
    for lbl_src, tau_ns, dc0_a1g in [
        ("Single_Debye_95.7ns", 95.66, [35.12e6, 25.21e6, 29.76e6]),
        ("Single_Debye_116.9ns", 116.88, [43.00e6, 20.49e6, 33.61e6]),
        ("Single_Debye_69.0ns", 69.03, [20.49e6, 20.49e6, 20.49e6]),
    ]:
        tau = tau_ns * 1e-9
        dc0 = np.array([dc0_a1g[0], dc0_a1g[1], dc0_a1g[2], 0.0, 0.0, 0.0])
        w21, w22 = 2.0 * math.pi * f21, 2.0 * math.pi * f22
        df_syn = np.array([0.5 * np.sum(A21[n] * (dc0 / (1.0 + (w21[n] * tau) ** 2)) / mod_vals) for n in range(18)])
        dg_syn = np.array([0.5 * np.sum(A22[n] * (dc0 * tau / (1.0 + (w22[n] * tau) ** 2)) / mod_vals) for n in range(18)])
        xc, _, _, _ = np.linalg.lstsq(0.5 * A21, df_syn, rcond=None)
        xe, _, _, _ = np.linalg.lstsq(0.5 * A22, dg_syn, rcond=None)
        rel_df = float(np.linalg.norm(df_syn - 0.5 * A21 @ xc) / np.linalg.norm(df_syn))
        rel_dg = float(np.linalg.norm(dg_syn - 0.5 * A22 @ xe) / np.linalg.norm(dg_syn))
        dc_hat = xc * mod_vals
        eta_hat = xe * mod_vals
        tau_app = (eta_hat[:3] / dc_hat[:3]) * 1e9
        fi_rows.append({
            "model": lbl_src,
            "true_tau_ns": round(tau_ns, 2),
            "df_rel_RMS_pct": round(100.0 * rel_df, 1),
            "dGamma_rel_RMS_pct": round(100.0 * rel_dg, 1),
            "max_df_resid_ppm": round(float(np.max(np.abs(df_syn - 0.5 * A21 @ xc)) * 1e6), 2),
            "app_tau_A1g1_ns": round(float(tau_app[0]), 1),
            "app_tau_A1g2_ns": round(float(tau_app[1]), 1),
            "app_tau_A1g3_ns": round(float(tau_app[2]), 1),
            "app_tau_ratio_A1g1_over_A1g2": round(float(tau_app[0] / tau_app[1]), 3),
            "spurious_dc66_MPa": round(float(dc_hat[4] / 1e6), 3),
            "spurious_dc66_over_c_1e5": round(float(xc[4] * 1e5), 2),
        })

    # Also test the minimax-optimal multi-tau passive measure matching shared wtau = 1.5026
    x_mm = np.append(0.0, np.logspace(-6, 6, 4000))
    r_lo21_m, r_hi21_m = F_RUS_LO21 / F_RUS, F_RUS_HI21 / F_RUS
    r_lo22_m, r_hi22_m = F_RUS_LO22 / F_RUS, F_RUS_HI22 / F_RUS
    f_rl_m = np.append((1.0 + x_mm ** 2) / (1.0 + (r_lo21_m * x_mm) ** 2), 0.0)
    f_rh_m = np.append((1.0 + x_mm ** 2) / (1.0 + (r_hi21_m * x_mm) ** 2), 0.0)
    f_el_m = np.append(x_mm * (1.0 + x_mm ** 2) / (1.0 + (r_lo22_m * x_mm) ** 2), 1.0 / (r_lo22_m ** 2))
    f_eh_m = np.append(x_mm * (1.0 + x_mm ** 2) / (1.0 + (r_hi22_m * x_mm) ** 2), 1.0 / (r_hi22_m ** 2))
    A_eq_m = np.vstack([np.append(np.ones_like(x_mm), 0.0), np.append(x_mm, 1.0)])
    wt_mm = 1.5026446
    res_mm = linprog(c=np.zeros_like(f_rl_m), A_ub=np.vstack([f_rl_m - 2.1611 * f_rh_m, f_el_m - 2.1611 * f_eh_m]),
                     b_ub=[0.0, 0.0], A_eq=A_eq_m, b_eq=[1.0, wt_mm], bounds=(0, None), method="highs")
    w_mm = res_mm.x
    dc_ref_mm = np.array([10.78e6, 7.74e6, 9.13e6, 0.0, 0.0, 0.0])
    eta_ref_mm = (wt_mm / W_RUS) * dc_ref_mm
    df_mm = np.array([
        0.5 * np.sum(A21[n] * (dc_ref_mm * float(np.sum(w_mm[:-1] * (1.0 + x_mm ** 2) / (1.0 + ((f21[n] / F_RUS) * x_mm) ** 2)))) / mod_vals)
        for n in range(18)
    ])
    dg_mm = np.array([
        0.5 * np.sum(A22[n] * (eta_ref_mm * float((np.sum(w_mm[:-1] * x_mm * (1.0 + x_mm ** 2) / (1.0 + ((f22[n] / F_RUS) * x_mm) ** 2)) + w_mm[-1] / ((f22[n] / F_RUS) ** 2)) / wt_mm)) / mod_vals)
        for n in range(18)
    ])
    xc_m, _, _, _ = np.linalg.lstsq(0.5 * A21, df_mm, rcond=None)
    xe_m, _, _, _ = np.linalg.lstsq(0.5 * A22, dg_mm, rcond=None)
    tau_app_m = ((xe_m * mod_vals)[:3] / (xc_m * mod_vals)[:3]) * 1e9
    fi_rows.append({
        "model": "Minimax_multi_tau_wtau1.503",
        "true_tau_ns": 95.66,
        "df_rel_RMS_pct": round(100.0 * float(np.linalg.norm(df_mm - 0.5 * A21 @ xc_m) / np.linalg.norm(df_mm)), 1),
        "dGamma_rel_RMS_pct": round(100.0 * float(np.linalg.norm(dg_mm - 0.5 * A22 @ xe_m) / np.linalg.norm(dg_mm)), 1),
        "max_df_resid_ppm": round(float(np.max(np.abs(df_mm - 0.5 * A21 @ xc_m)) * 1e6), 2),
        "app_tau_A1g1_ns": round(float(tau_app_m[0]), 1),
        "app_tau_A1g2_ns": round(float(tau_app_m[1]), 1),
        "app_tau_A1g3_ns": round(float(tau_app_m[2]), 1),
        "app_tau_ratio_A1g1_over_A1g2": round(float(tau_app_m[0] / tau_app_m[1]), 3),
        "spurious_dc66_MPa": round(float(xc_m[4] * mod_vals[4] / 1e6), 3),
        "spurious_dc66_over_c_1e5": round(float(xc_m[4] * 1e5), 2),
    })
    save_csv("a1g_rus_forward_inverse.csv", list(fi_rows[0].keys()), fi_rows)

    return {
        "N_max": N_max,
        "count_A1g_rich_ge_0.30": len(modes_a1g_rich),
        "freq_min_MHz": modes_a1g_rich[0][0],
        "freq_max_MHz": modes_a1g_rich[-1][0],
        "match_RMS_G21_kHz": round(rms21, 2),
        "match_RMS_G22_kHz": round(rms22, 2),
        "cond_A21": round(float(np.linalg.cond(A21)), 2),
        "cond_A22": round(float(np.linalg.cond(A22)), 2),
        "forward_inverse_tests": fi_rows,
        "representative_modes_MHz_aA1g1_a33_a13_sum": modes_a1g_rich[:4] + modes_a1g_rich[-3:],
    }


def module3_a1g_anelastic_kk(dc_eq_ad_MPa):
    dc_tot = {"A1g1": C_A1g1 * 5.35e-5, "A1g2": C_33 * 3.79e-5, "A1g3": C_13 * 10.74e-5}
    dc_eq_ad = {
        "A1g1": dc_eq_ad_MPa[0] * 1e6,
        "A1g2": dc_eq_ad_MPa[1] * 1e6,
        "A1g3": dc_eq_ad_MPa[2] * 1e6,
    }
    d_eta_obs = {"A1g1": 1.15, "A1g2": 0.65, "A1g3": 0.94}  # Pa*s at T ~ 1.385 K (Ghosh 2022 Fig. 2a)

    re_exc = {k: dc_tot[k] - dc_eq_ad[k] for k in dc_tot}
    rank1_re = (re_exc["A1g1"] * re_exc["A1g2"]) / (re_exc["A1g3"] ** 2)
    rank1_im = (d_eta_obs["A1g1"] * d_eta_obs["A1g2"]) / (d_eta_obs["A1g3"] ** 2)

    r_lo21, r_hi21 = F_RUS_LO21 / F_RUS, F_RUS_HI21 / F_RUS
    r_lo22, r_hi22 = F_RUS_LO22 / F_RUS, F_RUS_HI22 / F_RUS

    # 3A. Per-channel single-Debye inversion + in-band dispersion audit (including general dmu>=0 LP minimax)
    channel_params = {}
    disp_rows = []
    for k in ["A1g1", "A1g2", "A1g3"]:
        im_dc = W_RUS * d_eta_obs[k]
        wtau = im_dc / re_exc[k]
        tau = wtau / W_RUS
        dc0 = re_exc[k] * (1.0 + wtau ** 2)
        supp_83 = (1.0 + (W_RUS * tau) ** 2) / (1.0 + (W_PE_11 * tau) ** 2)
        sd_ratio_21 = (1.0 + (r_hi21 * wtau) ** 2) / (1.0 + (r_lo21 * wtau) ** 2)
        sd_ratio_22 = (1.0 + (r_hi22 * wtau) ** 2) / (1.0 + (r_lo22 * wtau) ** 2)
        mm_21, eta21_if_flat = a1g_minimax_inband_lp(wtau, r_lo21, r_hi21, r_lo21, r_hi21, n_x=4000)
        mm_22, eta22_if_flat = a1g_minimax_inband_lp(wtau, r_lo21, r_hi21, r_lo22, r_hi22, n_x=4000)
        channel_params[k] = {
            "dc_tot_MPa": dc_tot[k] / 1e6,
            "dc_eq_ad_MPa": dc_eq_ad[k] / 1e6,
            "dc_exc_MPa": re_exc[k] / 1e6,
            "d_eta_Pa_s": d_eta_obs[k],
            "Im_dc_MPa": im_dc / 1e6,
            "omega_tau": wtau,
            "tau_ns": tau * 1e9,
            "dc0_anel_MPa": dc0 / 1e6,
            "single_debye_ratio_1.68_2.82MHz": sd_ratio_21,
            "single_debye_ratio_1.74_3.13MHz": sd_ratio_22,
            "all_dmu_minimax_1.68_2.82MHz": mm_21,
            "all_dmu_minimax_Re21_eta22": mm_22,
            "eta22_ratio_if_Re21_le_1.10x": eta22_if_flat,
            "freezeout_83MHz_factor": supp_83,
            "dc_anel_83MHz_MPa": (re_exc[k] * supp_83) / 1e6,
            "d_eta_83MHz_mP": d_eta_obs[k] * supp_83 * 1e4,
        }
        disp_rows.append({
            "channel": k, "wtau_2.5MHz": round(wtau, 4), "tau_ns": round(tau * 1e9, 2),
            "single_Debye_1.68_2.82MHz": round(sd_ratio_21, 3),
            "single_Debye_1.74_3.13MHz": round(sd_ratio_22, 3),
            "all_overdamped_minimax_1.68_2.82MHz": round(mm_21, 3),
            "all_overdamped_minimax_Re21_eta22": round(mm_22, 3),
            "eta_1.74_3.13_if_Re_le_1.10x": round(eta22_if_flat, 3),
        })

    # 3B. Constrained single-shared-tau rank-1 fit (strictly enforcing Eq. 10)
    re_vec = np.array([re_exc["A1g1"], re_exc["A1g2"], re_exc["A1g3"]]) / 1e6
    im_vec = np.array([W_RUS * d_eta_obs["A1g1"], W_RUS * d_eta_obs["A1g2"], W_RUS * d_eta_obs["A1g3"]]) / 1e6

    def loss_shared(x):
        l1, l2, wt = x
        c0 = np.array([l1 * l1, l2 * l2, l1 * l2])
        rp = c0 / (1.0 + wt * wt)
        ip = c0 * wt / (1.0 + wt * wt)
        return float(np.sum(((rp - re_vec) / re_vec) ** 2 + ((ip - im_vec) / im_vec) ** 2))

    res_sh = minimize(loss_shared, [5.5, 5.0, 1.5], method="Nelder-Mead",
                      options={"xatol": 1e-10, "fatol": 1e-12})
    l1_s, l2_s, wt_s = res_sh.x
    c0_s = np.array([l1_s ** 2, l2_s ** 2, l1_s * l2_s])
    re_pred_s = c0_s / (1.0 + wt_s ** 2)
    im_pred_s = c0_s * wt_s / (1.0 + wt_s ** 2)
    tau_s = wt_s / W_RUS
    sd_s_21 = (1.0 + (r_hi21 * wt_s) ** 2) / (1.0 + (r_lo21 * wt_s) ** 2)
    sd_s_22 = (1.0 + (r_hi22 * wt_s) ** 2) / (1.0 + (r_lo22 * wt_s) ** 2)
    mm_s_21, _ = a1g_minimax_inband_lp(wt_s, r_lo21, r_hi21, r_lo21, r_hi21, n_x=4000)
    mm_s_22, eta22_s_flat = a1g_minimax_inband_lp(wt_s, r_lo21, r_hi21, r_lo22, r_hi22, n_x=4000)
    disp_rows.append({
        "channel": "Shared_tau_rank1", "wtau_2.5MHz": round(float(wt_s), 4),
        "tau_ns": round(float(tau_s * 1e9), 2),
        "single_Debye_1.68_2.82MHz": round(float(sd_s_21), 3),
        "single_Debye_1.74_3.13MHz": round(float(sd_s_22), 3),
        "all_overdamped_minimax_1.68_2.82MHz": round(mm_s_21, 3),
        "all_overdamped_minimax_Re21_eta22": round(mm_s_22, 3),
        "eta_1.74_3.13_if_Re_le_1.10x": round(eta22_s_flat, 3),
    })
    save_csv("a1g_dispersion_audit.csv", list(disp_rows[0].keys()), disp_rows)

    shared_fit_summary = {
        "shared_omega_tau": float(wt_s),
        "shared_tau_ns": float(tau_s * 1e9),
        "dc0_MPa": [round(float(v), 2) for v in c0_s],
        "Re_pred_MPa": [round(float(v), 2) for v in re_pred_s],
        "Re_rel_err_pct": [round(float(100.0 * (re_pred_s[i] / re_vec[i] - 1.0)), 1) for i in range(3)],
        "Im_pred_MPa": [round(float(v), 2) for v in im_pred_s],
        "Im_rel_err_pct": [round(float(100.0 * (im_pred_s[i] / im_vec[i] - 1.0)), 1) for i in range(3)],
        "inband_ratio_1.68_2.82": float(sd_s_21),
        "inband_ratio_1.74_3.13": float(sd_s_22),
    }

    # Weighted shared-tau rank-1 chi^2 test propagating Ghosh 2021 Table II uncertainties + plot-read eta uncertainty
    re_sig = np.array([C_A1g1 * 0.25e-5, C_33 * 0.39e-5, C_13 * 0.72e-5]) / 1e6
    weighted_shared = {}
    for eta_rel in [0.05, 0.08, 0.10, 0.15]:
        im_sig = eta_rel * im_vec
        def _chi2_sh(x, im_sig=im_sig):
            l1, l2, wt = x
            c0 = np.array([l1 * l1, l2 * l2, l1 * l2])
            return float(np.sum(((c0 / (1.0 + wt * wt) - re_vec) / re_sig) ** 2
                                + ((c0 * wt / (1.0 + wt * wt) - im_vec) / im_sig) ** 2))
        rw = minimize(_chi2_sh, [5.8, 4.9, 1.5], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12})
        l1w, l2w, wtw = rw.x
        weighted_shared[f"sigma_eta_{int(eta_rel*100)}pct"] = {
            "chi2_dof3": round(float(rw.fun), 2),
            "chi2_per_dof": round(float(rw.fun / 3.0), 2),
            "omega_tau": round(float(wtw), 3),
            "tau_ns": round(float(wtw / W_RUS * 1e9), 1),
            "c33_Re_err_pct": round(float(100.0 * ((l2w ** 2 / (1.0 + wtw ** 2)) / re_vec[1] - 1.0)), 1),
            "c33_Im_err_pct": round(float(100.0 * ((l2w ** 2 * wtw / (1.0 + wtw ** 2)) / im_vec[1] - 1.0)), 1),
        }
    shared_fit_summary["weighted_chi2_with_Ghosh_TableII_errors"] = weighted_shared

    # Exact rational Sturm-theorem continuous [0, inf] dual certificates for all 8 A1g minimax bounds
    a1g_sturm_certs = {}
    for ch_key, wt_val, m21_val, m22_val in [
        ("A1g1", channel_params["A1g1"]["omega_tau"], channel_params["A1g1"]["all_dmu_minimax_1.68_2.82MHz"], channel_params["A1g1"]["all_dmu_minimax_Re21_eta22"]),
        ("A1g2", channel_params["A1g2"]["omega_tau"], channel_params["A1g2"]["all_dmu_minimax_1.68_2.82MHz"], channel_params["A1g2"]["all_dmu_minimax_Re21_eta22"]),
        ("A1g3", channel_params["A1g3"]["omega_tau"], channel_params["A1g3"]["all_dmu_minimax_1.68_2.82MHz"], channel_params["A1g3"]["all_dmu_minimax_Re21_eta22"]),
        ("Shared_tau_rank1", float(wt_s), mm_s_21, mm_s_22),
    ]:
        a1g_sturm_certs[f"{ch_key}_band21"] = certify_a1g_minimax_sturm(wt_val, r_lo21, r_hi21, r_lo21, r_hi21, round(m21_val - 5e-5, 5))
        a1g_sturm_certs[f"{ch_key}_Re21_eta22"] = certify_a1g_minimax_sturm(wt_val, r_lo21, r_hi21, r_lo22, r_hi22, round(m22_val - 5e-5, 5))
    assert all(c["certified"] for c in a1g_sturm_certs.values()), "A1g Sturm certification failed!"

    # Also check single-mode damped harmonic oscillators (DHO) with w0 > f_hi21 (no in-band sign flip)
    dho_min_var = {}
    u_scan = np.concatenate([np.linspace(r_hi21 ** 2 + 0.01, 2.5, 1200), np.logspace(0.4, 5.0, 1200)])
    r_grid21 = np.linspace(r_lo21, r_hi21, 40)
    r_grid22 = np.linspace(r_lo22, r_hi22, 40)
    for dho_lbl, wt_v in [
        ("A1g1", channel_params["A1g1"]["omega_tau"]),
        ("A1g2", channel_params["A1g2"]["omega_tau"]),
        ("A1g3", channel_params["A1g3"]["omega_tau"]),
        ("Shared_tau_rank1", float(wt_s)),
    ]:
        g_arr = wt_v * (u_scan - 1.0)
        denom21 = (u_scan[:, None] - r_grid21[None, :] ** 2) ** 2 + (r_grid21[None, :] * g_arr[:, None]) ** 2
        re_mat = (u_scan[:, None] - r_grid21[None, :] ** 2) / denom21
        denom22 = (u_scan[:, None] - r_grid22[None, :] ** 2) ** 2 + (r_grid22[None, :] * g_arr[:, None]) ** 2
        et_mat = g_arr[:, None] / denom22
        ratios = np.maximum(re_mat.max(axis=1) / re_mat.min(axis=1), et_mat.max(axis=1) / et_mat.min(axis=1))
        best_idx = int(np.argmin(ratios))
        dho_min_var[dho_lbl] = {
            "min_inband_var_no_sign_flip": round(float(ratios[best_idx]), 3),
            "opt_w0_over_wRUS": round(math.sqrt(float(u_scan[best_idx])), 2),
        }

    # LP grid convergence check for A1g1 minimax bound
    a1g_lp_conv = []
    for nx in [1000, 4000, 16000]:
        val_mm, _ = a1g_minimax_inband_lp(channel_params["A1g1"]["omega_tau"], r_lo21, r_hi21, r_lo22, r_hi22, n_x=nx)
        a1g_lp_conv.append({"N_x": nx, "A1g1_minimax_Re21_eta22": round(val_mm, 6)})

    # 3C. Exact numerical KK quadrature convergence test
    kk_conv = []
    for alpha in [1.0, 0.65]:
        tau_test = 100e-9
        dc0_test = 30.0e6
        exact_re = float(np.real(cole_cole_dc(W_RUS, dc0_test, tau_test, alpha)))
        for n_grid in [200, 800, 3200, 12800]:
            num_re = kk_principal_value_re(W_RUS, dc0_test, tau_test, alpha, n_grid)
            rel_err = abs(num_re - exact_re) / abs(exact_re)
            kk_conv.append({
                "alpha": alpha, "N_omega": n_grid,
                "exact_Re_dc_MPa": exact_re / 1e6, "KK_quad_Re_dc_MPa": num_re / 1e6,
                "rel_err": rel_err,
            })

    # 3D. Two-temperature KK inversion (1.385 K & 1.300 K) + out-of-sample test of Ghosh 2022 Eq. (4)
    dc_tot_1p300 = {"A1g1": 9.62e6, "A1g2": 9.18e6, "A1g3": 8.75e6}
    d_eta_1p300 = {"A1g1": 0.94, "A1g2": 0.65, "A1g3": 0.80}
    obs_two_T = []
    for ch in ["A1g1", "A1g2", "A1g3"]:
        obs_two_T.append((ch, 1.385, re_exc[ch] / 1e6, d_eta_obs[ch]))
        obs_two_T.append((ch, 1.300, (dc_tot_1p300[ch] - dc_eq_ad[ch]) / 1e6, d_eta_1p300[ch]))
    t_rows = []
    for ch, T_val, re_exc_mpa, d_eta in obs_two_T:
        im_mpa = (W_RUS * d_eta) / 1e6
        wtau = im_mpa / re_exc_mpa
        tau_ns = (wtau / W_RUS) * 1e9
        dc0_mpa = re_exc_mpa * (1.0 + wtau ** 2)
        supp_83 = (1.0 + (W_RUS * tau_ns * 1e-9) ** 2) / (1.0 + (W_PE_11 * tau_ns * 1e-9) ** 2)
        t_rows.append({
            "kind": f"KK_inversion_{ch}", "T_K": T_val,
            "neg_Re_dc_MPa": round(re_exc_mpa, 3), "Im_dc_MPa": round(im_mpa, 3),
            "d_eta_Pa_s": round(d_eta, 4), "loss_tangent_wtau": round(wtau, 3),
            "tau_ns": round(tau_ns, 1), "dc0_anel_MPa": round(dc0_mpa, 2),
            "freezeout_83MHz_Re_MPa": round(re_exc_mpa * supp_83, 4),
        })

    # Out-of-sample test of Ghosh 2022 Eq. (4) (peaking at T/Tc=0.96 -> w*tau = 1/sqrt(2) = 0.707, w1/(2pi)=442 MHz)
    # and bare (1-t)^1.5 anchored to A1g1 at 1.385 K
    im_ref_A1g1 = W_RUS * d_eta_obs["A1g1"]
    re_ref_A1g1 = re_exc["A1g1"]
    w_dw_ref = W_RUS / (im_ref_A1g1 / re_ref_A1g1)
    f1_dw = (w_dw_ref / ((1.0 - 1.385 / TC_G) ** 1.5)) / (2.0 * math.pi)
    dc0_bare = re_ref_A1g1 * (1.0 + (im_ref_A1g1 / re_ref_A1g1) ** 2)
    for T_val in [1.410, 1.385, 1.350, 1.300]:
        w_dw = (2.0 * math.pi * f1_dw) * ((1.0 - T_val / TC_G) ** 1.5)
        wtau = W_RUS / w_dw
        re_mpa = (dc0_bare / (1.0 + wtau ** 2)) / 1e6
        im_mpa = (dc0_bare * wtau / (1.0 + wtau ** 2)) / 1e6
        d_eta = (im_mpa * 1e6) / W_RUS
        supp_83 = (1.0 + wtau ** 2) / (1.0 + (W_PE_11 / w_dw) ** 2)
        t_rows.append({
            "kind": f"Bare_1mt1p5_f1_{f1_dw/1e6:.0f}MHz", "T_K": T_val,
            "neg_Re_dc_MPa": round(re_mpa, 3), "Im_dc_MPa": round(im_mpa, 3),
            "d_eta_Pa_s": round(d_eta, 4), "loss_tangent_wtau": round(wtau, 3),
            "tau_ns": round(1e9 / w_dw, 1), "dc0_anel_MPa": round(dc0_bare / 1e6, 2),
            "freezeout_83MHz_Re_MPa": round(re_mpa * supp_83, 4),
        })

    # Ghosh 2022 Eq. (4) peak at T/Tc = 0.96 => omega_DW = sqrt(2)*omega => w*tau = 1/sqrt(2)
    ghosh22_eq4_Re_at_peak_MPa = math.sqrt(2.0) * (im_ref_A1g1 / 1e6)

    save_csv("a1g_anelastic_kk.csv", list(t_rows[0].keys()), t_rows)

    rus_modes = rus_a1g_band_coverage_and_forward_inverse(N_max=10)

    # 3E. Exact PDF vector cross-check of Ghosh 2022 Fig. 2a & 2b (all 6 channels x 85 pts)
    g22_f2 = load_csv_rows("ghosh_2022_fig2_viscosities.csv")
    g22_vec_audit = {}
    for ch in ["A1g1", "A1g2", "A1g3", "B1g", "B2g", "Eg"]:
        arr_c = np.array([(float(r["T_K"]), float(r["eta_Pa_s"])) for r in g22_f2 if r["channel"] == ch])
        mN_c = (arr_c[:, 0] >= 1.45) & (arr_c[:, 0] <= 1.68)
        pN_c = np.polyfit(arr_c[mN_c, 0], arr_c[mN_c, 1], 1)
        rms_c = float((arr_c[mN_c, 1] - np.polyval(pN_c, arr_c[mN_c, 0])).std())
        j1385_c = float(np.interp(1.385, arr_c[:, 0], arr_c[:, 1]) - np.polyval(pN_c, 1.385))
        j1300_c = float(np.interp(1.300, arr_c[:, 0], arr_c[:, 1]) - np.polyval(pN_c, 1.300))
        entry_c = {
            "n_pts": int(len(arr_c)),
            "NS_1.45K_Pa_s": round(float(np.polyval(pN_c, 1.45)), 4),
            "NS_RMS_Pa_s": round(rms_c, 4),
            "jump_1.385K_Pa_s": round(j1385_c, 4),
            "jump_1.300K_Pa_s": round(j1300_c, 4),
        }
        if ch in re_exc:
            wt_c = (W_RUS * j1385_c) / re_exc[ch]
            entry_c["vector_omega_tau_1.385K"] = round(float(wt_c), 3)
            entry_c["vector_tau_1.385K_ns"] = round(float(wt_c / W_RUS * 1e9), 1)
        g22_vec_audit[ch] = entry_c

    return {
        "rank1_real_excess_ratio": float(rank1_re),
        "rank1_imag_viscosity_ratio": float(rank1_im),
        "ratio_eta_A1g1_over_A1g2": float(d_eta_obs["A1g1"] / d_eta_obs["A1g2"]),
        "ratio_Re_A1g1_over_A1g2": float(re_exc["A1g1"] / re_exc["A1g2"]),
        "channel_params": channel_params,
        "shared_tau_rank1_fit": shared_fit_summary,
        "a1g_minimax_lp_convergence": a1g_lp_conv,
        "a1g_sturm_dual_certificates": a1g_sturm_certs,
        "a1g_dho_min_inband_var_no_sign_flip": dho_min_var,
        "ghosh22_eq4_peak_Re_prediction_MPa": float(ghosh22_eq4_Re_at_peak_MPa),
        "ghosh22_fig2_vector_audit": g22_vec_audit,
        "rus_mode_a1g_band_coverage": rus_modes,
        "kk_quadrature_convergence": kk_conv,
    }


# =============================================================================
# MODULE 4: CONDITIONAL c66 PARETO BOUNDS & LUPIEN (2001) QUANTITATIVE AUDIT
# =============================================================================
def exact_c66_pareto(eta1_max, w1, w2, dc1, dc2):
    """
    Closed-form exact minimum of Delta eta(w2) over ALL non-negative Borel relaxation
    measures dmu(tau) >= 0 satisfying Re[dc(w1)]=dc1, Re[dc(w2)]=dc2, eta(w1)<=eta1_max.
    """
    D = dc1 - dc2
    tau_single = math.sqrt((dc1 / dc2 - 1.0) / (w2 ** 2 - (dc1 / dc2) * w1 ** 2))
    eta1_floor = D * (1.0 + w2 ** 2 * tau_single ** 2) / ((w2 ** 2 - w1 ** 2) * tau_single)
    eta1_uncon = D * (w1 ** 2 + w2 ** 2) / (w1 * (w2 ** 2 - w1 ** 2))
    eta2_global = D * 2.0 * w1 / (w2 ** 2 - w1 ** 2)

    if eta1_max < eta1_floor - 1e-12:
        return None, None, eta1_floor, eta1_uncon, eta2_global
    if eta1_max >= eta1_uncon:
        return 1.0 / w1, eta2_global, eta1_floor, eta1_uncon, eta2_global
    B_q = (w2 ** 2 - w1 ** 2) * (eta1_max / D)
    disc = max(B_q ** 2 - 4.0 * w2 ** 2, 0.0)
    tau_star = (B_q + math.sqrt(disc)) / (2.0 * w2 ** 2)
    eta2_min = D * (1.0 + w1 ** 2 * tau_star ** 2) / ((w2 ** 2 - w1 ** 2) * tau_star)
    return tau_star, eta2_min, eta1_floor, eta1_uncon, eta2_global


def exact_c66_diff_global_min(w1, w3, w2, dc1, dc2):
    """
    Exact analytical global minimum of Delta eta(w3) - Delta eta(w2) over all dmu(tau) >= 0
    matching Re[dc(w1)]=dc1, Re[dc(w2)]=dc2 (for w1 < w3 < w2).
    """
    D = dc1 - dc2
    a_q = (w1 ** 2) * (w3 ** 2)
    b_q = 3.0 * (w1 ** 2) - (w3 ** 2)
    c_q = 1.0
    u_opt = (-b_q + math.sqrt(b_q ** 2 - 4.0 * a_q * c_q)) / (2.0 * a_q)
    tau_opt = math.sqrt(u_opt)
    diff_min = D * ((w2 ** 2 - w3 ** 2) / (w2 ** 2 - w1 ** 2)) * tau_opt * (1.0 + w1 ** 2 * u_opt) / (1.0 + w3 ** 2 * u_opt)
    return tau_opt, diff_min


def pippard_transverse_ratio(x):
    if x < 1e-4:
        return 1.0 - (8.0 / 35.0) * x ** 2
    g = (1.5 / (x ** 3)) * ((1.0 + x ** 2) * math.atan(x) - x)
    return (5.0 / (x ** 2)) * (1.0 - g) / g


def module4_c66_kk_and_lupien():
    # 4A. LP convergence test against closed-form analytical Pareto theorem
    conv_rows = []
    eta1_test = 0.02
    tau_exact, eta2_exact, eta1_floor, eta1_uncon, eta2_global = exact_c66_pareto(
        eta1_test, W_RUS, W_PE_66, DC66_G, DC66_B
    )
    tau_diff_opt, diff_global_exact = exact_c66_diff_global_min(W_RUS, W_PE_103, W_PE_66, DC66_G, DC66_B)

    for N_tau in [500, 2000, 8000, 32000]:
        taus = np.logspace(-14, -2, N_tau)
        K_re1 = np.append(1.0, 1.0 / (1.0 + (W_RUS * taus) ** 2))
        K_re2 = np.append(1.0, 1.0 / (1.0 + (W_PE_66 * taus) ** 2))
        K_im1 = np.append(0.0, (W_RUS * taus) / (1.0 + (W_RUS * taus) ** 2))
        K_im2 = np.append(0.0, (W_PE_66 * taus) / (1.0 + (W_PE_66 * taus) ** 2))
        r_unc = linprog(c=K_im2, A_eq=np.vstack([K_re1, K_re2]), b_eq=[DC66_G, DC66_B],
                        bounds=(0, None), method="highs")
        r_con = linprog(c=K_im2, A_ub=[K_im1], b_ub=[W_RUS * eta1_test],
                        A_eq=np.vstack([K_re1, K_re2]), b_eq=[DC66_G, DC66_B],
                        bounds=(0, None), method="highs")
        conv_rows.append({
            "N_tau": N_tau,
            "LP_unconstrained_mP": float(r_unc.fun / W_PE_66 * 1e4),
            "exact_unconstrained_mP": float(eta2_global * 1e4),
            "rel_err_unconstrained": float(abs(r_unc.fun / W_PE_66 - eta2_global) / eta2_global),
            "LP_constrained_0.02Pas_mP": float(r_con.fun / W_PE_66 * 1e4),
            "exact_constrained_0.02Pas_mP": float(eta2_exact * 1e4),
            "rel_err_constrained": float(abs(r_con.fun / W_PE_66 - eta2_exact) / eta2_exact),
        })

    # 4B. Full Pareto frontier table (N_tau = 32000) including Delta eta(103.4) - Delta eta(169.0)
    taus = np.logspace(-14, -2, 32000)
    K_re1 = np.append(1.0, 1.0 / (1.0 + (W_RUS * taus) ** 2))
    K_re2 = np.append(1.0, 1.0 / (1.0 + (W_PE_66 * taus) ** 2))
    K_im1 = np.append(0.0, (W_RUS * taus) / (1.0 + (W_RUS * taus) ** 2))
    K_im2 = np.append(0.0, (W_PE_66 * taus) / (1.0 + (W_PE_66 * taus) ** 2))
    C_eta2_mP = np.append(0.0, 1e10 * taus / (1.0 + (W_PE_66 * taus) ** 2))
    C_eta3_mP = np.append(0.0, 1e10 * taus / (1.0 + (W_PE_103 * taus) ** 2))
    C_diff_mP = C_eta3_mP - C_eta2_mP
    w_30 = 2.0 * math.pi * 30.0e6
    K_im30 = np.append(0.0, (w_30 * taus) / (1.0 + (w_30 * taus) ** 2))

    # Exact LP lower bounds on delta_eta = eta(103.4) - eta(169.0)
    r_diff_unc = linprog(c=C_diff_mP, A_eq=np.vstack([K_re1, K_re2]), b_eq=[DC66_G / 1e6, DC66_B / 1e6],
                         bounds=(0, None), method="highs")
    r_diff_con = linprog(c=C_diff_mP, A_ub=[K_im1], b_ub=[W_RUS * eta1_test / 1e6],
                         A_eq=np.vstack([K_re1, K_re2]), b_eq=[DC66_G / 1e6, DC66_B / 1e6],
                         bounds=(0, None), method="highs")
    diff_unc_lp_mP = float(C_diff_mP @ r_diff_unc.x)
    diff_con_lp_mP = float(C_diff_mP @ r_diff_con.x)

    pareto_rows = []
    v66 = math.sqrt(C_66_B / RHO)
    Y0_lupien = 3.2359  # mP (verified from Fig 2 / Fig 1 below)
    y0_130 = 0.6149     # Fig 1 y_169 at T = 1.294 K
    for eta1_lim in [0.005, 0.00715, 0.007161, 0.01, 0.015, 0.02, 0.03, 0.05, 0.0714, 0.10]:
        tau_s, eta2_ex, _, _, _ = exact_c66_pareto(eta1_lim, W_RUS, W_PE_66, DC66_G, DC66_B)
        r = linprog(c=K_im2, A_ub=[K_im1], b_ub=[W_RUS * eta1_lim],
                    A_eq=np.vstack([K_re1, K_re2]), b_eq=[DC66_G, DC66_B],
                    bounds=(0, None), method="highs")
        if not r.success or eta2_ex is None:
            pareto_rows.append({
                "eta1_max_Pa_s": eta1_lim, "feasible": False,
                "tau_opt_ns": "", "eta2_exact_mP": "", "eta2_LP_mP": "",
                "rel_err": "", "min_diff_103_169_mP": "",
                "pred_dy130_lam1": "", "pred_dy130_lam0": "",
                "alpha_169MHz_dB_m": "", "eta_30MHz_mP": "",
            })
        else:
            eta2_lp = float(r.fun / W_PE_66)
            eta30_lp = float((K_im30 @ r.x) / w_30)
            rd = linprog(c=C_diff_mP, A_ub=[K_im1], b_ub=[W_RUS * eta1_lim / 1e6],
                         A_eq=np.vstack([K_re1, K_re2]), b_eq=[DC66_G / 1e6, DC66_B / 1e6],
                         bounds=(0, None), method="highs")
            diff_mP = float(C_diff_mP @ rd.x)
            dy_lam1 = diff_mP * y0_130 / (Y0_lupien - diff_mP) if diff_mP < Y0_lupien else float("inf")
            dy_lam0 = diff_mP / Y0_lupien
            alpha_169_dB = 8.68589 * (W_PE_66 ** 2 * eta2_ex) / (2.0 * RHO * v66 ** 3)
            pareto_rows.append({
                "eta1_max_Pa_s": eta1_lim, "feasible": True,
                "tau_opt_ns": round(tau_s * 1e9, 3),
                "eta2_exact_mP": round(eta2_ex * 1e4, 5),
                "eta2_LP_mP": round(eta2_lp * 1e4, 5),
                "rel_err": f"{abs(eta2_lp - eta2_ex)/eta2_ex:.2e}",
                "min_diff_103_169_mP": round(diff_mP, 4),
                "pred_dy130_lam1": round(dy_lam1, 3),
                "pred_dy130_lam0": round(dy_lam0, 3),
                "alpha_169MHz_dB_m": round(alpha_169_dB, 2),
                "eta_30MHz_mP": round(eta30_lp * 1e4, 2),
            })
    save_csv("c66_kk_pareto.csv", list(pareto_rows[0].keys()), pareto_rows)

    # 4C. Explicit Lupien (2001) single-frequency (Fig. 2) & two-frequency (Fig. 1) quantitative audit
    f2_rows = load_csv_rows("lupien_2001_fig2_t100_169MHz.csv")
    T2 = np.array([float(r["T_K"]) for r in f2_rows])
    eta2 = np.array([float(r["eta_mP"]) for r in f2_rows])

    m_ns2 = T2 >= 1.47
    p_ns2 = np.polyfit(T2[m_ns2], eta2[m_ns2], 1)
    ns2_rms = float((eta2[m_ns2] - np.polyval(p_ns2, T2[m_ns2])).std())

    gh_x, gh_w = np.polynomial.hermite.hermgauss(21)
    gh_w = gh_w / math.sqrt(math.pi)

    def fit_fig2_qp(delta_eta_fixed, lam_zero=1.0, sharp_width=None, decay_pow=0.0):
        def resid(params):
            a0, a1, Tc, sig_T, c1, p1, p2 = params
            sig_step = sig_T if sharp_width is None else sharp_width
            Tc_grid = Tc + math.sqrt(2.0) * sig_T * gh_x[:, None]
            t = np.clip(T2[None, :] / Tc_grid, 0.0, 1.0)
            S_grid = np.where(T2[None, :] >= Tc_grid, 1.0, c1 * (t ** p1) + (1.0 - c1) * (t ** p2))
            S_avg = np.sum(gh_w[:, None] * S_grid, axis=0)
            eta_qp = (a0 + a1 * T2) * S_avg
            if decay_pow > 0.0:
                # Decays to 0 at T->0 (lam_zero=0) while equaling delta_eta_fixed at T=1.30 K
                env = np.minimum((T2 / 1.30) ** decay_pow, (Tc / 1.30) ** decay_pow)
                step = delta_eta_fixed * env * 0.5 * erfc((T2 - Tc) / (math.sqrt(2.0) * sig_step))
                return (eta_qp + step) - eta2
            step = delta_eta_fixed * 0.5 * erfc((T2 - Tc) / (math.sqrt(2.0) * sig_step))
            return (eta_qp + step - lam_zero * delta_eta_fixed) - eta2

        res = least_squares(
            resid, [4.1, -0.59, 1.43, 0.02, 0.5, 1.4, 5.0],
            bounds=([2.0, -2.0, 1.35, 0.002, 0.0, 1.0, 1.5], [10.0, 0.0, 1.50, 0.06, 1.0, 2.5, 25.0])
        )
        rms_all = float(np.sqrt(np.mean(res.fun ** 2)))
        m_tc = (T2 >= 1.30) & (T2 <= 1.65)
        rms_tc = float(np.sqrt(np.mean(res.fun[m_tc] ** 2)))
        max_tc = float(np.max(np.abs(res.fun[m_tc])))
        return rms_all, rms_tc, max_tc, res.x

    lupien_audit_rows = []
    for name, de, lz, sw, dp in [
        ("Fig2_169MHz_null_dEta_0", 0.0, 0.0, None, 0.0),
        ("Fig2_169MHz_broad_0.312mP_lam1", float(eta2_global * 1e4), 1.0, None, 0.0),
        ("Fig2_169MHz_broad_0.602mP_lam1", float(eta2_exact * 1e4), 1.0, None, 0.0),
        ("Fig2_169MHz_broad_0.312mP_decayT2_lam0", float(eta2_global * 1e4), 0.0, None, 2.0),
        ("Fig2_169MHz_broad_0.602mP_decayT2_lam0", float(eta2_exact * 1e4), 0.0, None, 2.0),
        ("Fig2_169MHz_sharp5mK_0.312mP_lam1", float(eta2_global * 1e4), 1.0, 0.005, 0.0),
        ("Fig2_169MHz_sharp5mK_0.602mP_lam1", float(eta2_exact * 1e4), 1.0, 0.005, 0.0),
        ("Fig2_169MHz_sharp5mK_0.602mP_decayT2_lam0", float(eta2_exact * 1e4), 0.0, 0.005, 2.0),
    ]:
        ra, rt, mt, p = fit_fig2_qp(de, lz, sw, dp)
        lupien_audit_rows.append({
            "test": name, "delta_eta_169_mP": round(de, 4), "lam_0K_sub": lz,
            "sig_T_mK": round(float(p[3] * 1e3), 1),
            "RMS_all_mP": round(ra, 4), "RMS_Tc_1.30_1.65K_mP": round(rt, 4),
            "max_abs_resid_Tc_mP": round(mt, 4), "Tc_fit_K": round(float(p[2]), 4),
        })
    save_csv("c66_lupien_audit.csv", list(lupien_audit_rows[0].keys()), lupien_audit_rows)

    # Two-frequency Fig. 1 audit (103.4 MHz vs 169.0 MHz on same crystal) + B=1.5 T normal-state check
    f1_rows = load_csv_rows("lupien_2001_fig1_t100_103_169MHz.csv")
    sc169 = np.array([(float(r["T_K"]), float(r["alpha_over_alphaTc"]))
                      for r in f1_rows if float(r["freq_MHz"]) == 169.0 and float(r["field_T"]) == 0.0])
    ns169 = np.array([(float(r["T_K"]), float(r["alpha_over_alphaTc"]))
                      for r in f1_rows if float(r["freq_MHz"]) == 169.0 and float(r["field_T"]) == 1.5])
    tri103 = np.array([(float(r["T_K"]), float(r["alpha_over_alphaTc"]))
                       for r in f1_rows if float(r["freq_MHz"]) == 103.4 and float(r["field_T"]) == 0.0])

    # Verify Fig2 / Fig1 scale factor Y0
    eta_on_f1 = np.interp(sc169[:, 0], T2, eta2)
    m_mid = (sc169[:, 0] > 0.5) & (sc169[:, 0] < 1.95)
    Y0_mean = float((eta_on_f1[m_mid] / sc169[m_mid, 1]).mean())
    Y0_std = float((eta_on_f1[m_mid] / sc169[m_mid, 1]).std())

    # Single-frequency Fig. 2 check fixing eta_N(T) to measured B=1.5 T normal-state curve
    T_ns_all = np.concatenate([ns169[:, 0], sc169[sc169[:, 0] >= 1.46, 0]])
    y_ns_all = np.concatenate([ns169[:, 1], sc169[sc169[:, 0] >= 1.46, 1]])
    p_ns_b15 = np.polyfit(T_ns_all, y_ns_all * Y0_mean, 2)
    eta_N_b15_on_T2 = np.polyval(p_ns_b15, T2)
    for name, de, lz, dp in [
        ("Fig2_B1.5Tfixed_null_dEta_0", 0.0, 0.0, 0.0),
        ("Fig2_B1.5Tfixed_broad_0.312mP_lam1", float(eta2_global * 1e4), 1.0, 0.0),
        ("Fig2_B1.5Tfixed_broad_0.602mP_lam1", float(eta2_exact * 1e4), 1.0, 0.0),
        ("Fig2_B1.5Tfixed_broad_0.312mP_decayT2_lam0", float(eta2_global * 1e4), 0.0, 2.0),
        ("Fig2_B1.5Tfixed_broad_0.602mP_decayT2_lam0", float(eta2_exact * 1e4), 0.0, 2.0),
    ]:
        def _res_b15(params, de=de, lz=lz, dp=dp):
            Tc, sig_T, c1, p1, p2 = params
            Tc_grid = Tc + math.sqrt(2.0) * sig_T * gh_x[:, None]
            t = np.clip(T2[None, :] / Tc_grid, 0.0, 1.0)
            S_avg = np.sum(gh_w[:, None] * np.where(T2[None, :] >= Tc_grid, 1.0, c1 * (t ** p1) + (1.0 - c1) * (t ** p2)), axis=0)
            eta_qp = (eta_N_b15_on_T2 + lz * de) * S_avg
            if dp > 0.0:
                env = np.minimum((T2 / 1.30) ** dp, (Tc / 1.30) ** dp)
                return (eta_qp + de * env * 0.5 * erfc((T2 - Tc) / (math.sqrt(2.0) * sig_T))) - eta2
            return (eta_qp + de * 0.5 * erfc((T2 - Tc) / (math.sqrt(2.0) * sig_T)) - lz * de) - eta2
        rb = least_squares(_res_b15, [1.44, 0.015, 0.5, 1.4, 5.0],
                           bounds=([1.35, 0.002, 0.0, 1.0, 1.5], [1.50, 0.06, 1.0, 2.5, 25.0]))
        m_tc = (T2 >= 1.30) & (T2 <= 1.65)
        lupien_audit_rows.append({
            "test": name, "delta_eta_169_mP": round(de, 4), "lam_0K_sub": lz,
            "sig_T_mK": round(float(rb.x[1] * 1e3), 1),
            "RMS_all_mP": round(float(np.sqrt(np.mean(rb.fun ** 2))), 4),
            "RMS_Tc_1.30_1.65K_mP": round(float(np.sqrt(np.mean(rb.fun[m_tc] ** 2))), 4),
            "max_abs_resid_Tc_mP": round(float(np.max(np.abs(rb.fun[m_tc]))), 4),
            "Tc_fit_K": round(float(rb.x[0]), 4),
        })
    save_csv("c66_lupien_audit.csv", list(lupien_audit_rows[0].keys()), lupien_audit_rows)

    y169_on_103 = np.interp(tri103[:, 0], sc169[:, 0], sc169[:, 1])
    dy_103_169 = tri103[:, 1] - y169_on_103
    m_sc_band = (tri103[:, 0] >= 1.00) & (tri103[:, 0] <= 1.35)
    m_sc_prof = (tri103[:, 0] >= 1.15) & (tri103[:, 0] <= 1.35)
    m_lo_band = (tri103[:, 0] >= 0.10) & (tri103[:, 0] <= 1.00)
    m_ns_169 = sc169[:, 0] >= 1.46
    m_ns_103 = tri103[:, 0] >= 1.46

    # Profiled joint chi^2 over completely arbitrary eps_tot = delta(0) + eps_103 - eps_169 and +/-2% free Tc normalization
    sig_y_prof = 0.010
    profiled_joint = {}
    for lbl, d130 in [("null_0", 0.0), ("global_0.5216mP", diff_unc_lp_mP),
                      ("constrained_0.9988mP", diff_con_lp_mP), ("single_Debye_2.531mP", 2.5312)]:
        def _res_kn1(p, d130=d130):
            et = p[0]
            p_ns = (y169_on_103[m_ns_103] * Y0_mean - et) / (Y0_mean - et)
            p_sc = (y169_on_103[m_sc_prof] * Y0_mean + d130 - et) / (Y0_mean - et)
            return np.concatenate([(p_ns - tri103[m_ns_103, 1]) / sig_y_prof,
                                   (p_sc - tri103[m_sc_prof, 1]) / sig_y_prof])
        def _res_knf(p, d130=d130):
            et, kn = p
            p_ns = kn * (y169_on_103[m_ns_103] * Y0_mean - et) / (Y0_mean - et)
            p_sc = kn * (y169_on_103[m_sc_prof] * Y0_mean + d130 - et) / (Y0_mean - et)
            return np.concatenate([(p_ns - tri103[m_ns_103, 1]) / sig_y_prof,
                                   (p_sc - tri103[m_sc_prof, 1]) / sig_y_prof])
        rA = least_squares(_res_kn1, [0.0], bounds=([-500.0], [Y0_mean - 0.05]))
        rB = least_squares(_res_knf, [0.0, 1.0], bounds=([-500.0, 0.98], [Y0_mean - 0.05, 1.02]))
        profiled_joint[lbl] = {
            "n_pts_joint": int(m_ns_103.sum() + m_sc_prof.sum()),
            "sigma_y_assumed": sig_y_prof,
            "chi2_kn1": round(float(np.sum(rA.fun ** 2)), 1),
            "RMS_kn1": round(float(np.sqrt(np.mean((rA.fun * sig_y_prof) ** 2))), 4),
            "opt_eps_tot_kn1_mP": round(float(rA.x[0]), 3),
            "chi2_kn_free_2pct": round(float(np.sum(rB.fun ** 2)), 1),
            "RMS_kn_free_2pct": round(float(np.sqrt(np.mean((rB.fun * sig_y_prof) ** 2))), 4),
            "opt_eps_tot_kn_free_mP": round(float(rB.x[0]), 3),
            "opt_kn": round(float(rB.x[1]), 4),
        }

    # Experimental error propagation on c66 conditional bounds (Ghosh +/-1-2 sigma, Benhabib +/-25-50%)
    c66_err_prop = {}
    taus_ep = np.logspace(-13, -3, 8000)
    K1_ep = np.append(1.0, 1.0 / (1.0 + (W_RUS * taus_ep) ** 2))
    K2_ep = np.append(1.0, 1.0 / (1.0 + (W_PE_66 * taus_ep) ** 2))
    Ke1_ep = np.append(0.0, (W_RUS * taus_ep) / (1.0 + (W_RUS * taus_ep) ** 2))
    Cd_ep = np.append(0.0, 1e10 * (taus_ep / (1.0 + (W_PE_103 * taus_ep) ** 2) - taus_ep / (1.0 + (W_PE_66 * taus_ep) ** 2)))
    for ep_lbl, g_fac, b_ppm in [
        ("Nominal_G1.75e-5_B0.20ppm", 1.75e-5, 0.20),
        ("Conservative_G-1sig_B+25pct", 1.50e-5, 0.25),
        ("Extreme_G-2sig_B+50pct", 1.25e-5, 0.30),
        ("Upper_G+1sig_B-25pct", 2.00e-5, 0.15),
    ]:
        dc1_e, dc2_e = C_66_G * g_fac, C_66_B * (2.0 * b_ppm * 1e-6)
        _, e2c_e, _, _, e2g_e = exact_c66_pareto(eta1_test, W_RUS, W_PE_66, dc1_e, dc2_e)
        _, dg_e = exact_c66_diff_global_min(W_RUS, W_PE_103, W_PE_66, dc1_e, dc2_e)
        rc_e = linprog(c=Cd_ep, A_ub=[Ke1_ep], b_ub=[W_RUS * eta1_test / 1e6],
                       A_eq=np.vstack([K1_ep, K2_ep]), b_eq=[dc1_e / 1e6, dc2_e / 1e6], bounds=(0, None), method="highs")
        c66_err_prop[ep_lbl] = {
            "eta2_global_mP": round(float(e2g_e * 1e4), 4),
            "eta2_con0.02_mP": round(float(e2c_e * 1e4), 4),
            "diff_103_169_global_mP": round(float(dg_e * 1e4), 4),
            "diff_103_169_con0.02_mP": round(float(Cd_ep @ rc_e.x), 4),
        }

    # Exact rational Sturm-theorem continuous [0, inf] dual proof certificates for all 4 c66 conditional bounds
    c66_sturm_certs = {
        "eta2_169_global": certify_c66_bound_sturm("eta2_169", None, eps_back=5e-5),
        "eta2_169_con0.02": certify_c66_bound_sturm("eta2_169", eta1_test, eps_back=5e-5),
        "diff_103_169_global": certify_c66_bound_sturm("diff_103_169", None, eps_back=5e-5),
        "diff_103_169_con0.02": certify_c66_bound_sturm("diff_103_169", eta1_test, eps_back=5e-5),
    }
    assert all(c["certified"] for c in c66_sturm_certs.values()), "c66 Sturm certification failed!"
    p169 = np.polyfit(sc169[m_ns_169, 0], sc169[m_ns_169, 1], 1)
    p103 = np.polyfit(tri103[m_ns_103, 0], tri103[m_ns_103, 1], 1)
    r169 = sc169[m_ns_169, 1] - np.polyval(p169, sc169[m_ns_169, 0])
    r103 = tri103[m_ns_103, 1] - np.polyval(p103, tri103[m_ns_103, 0])
    se169 = float(np.sqrt(np.sum(r169 ** 2) / (m_ns_169.sum() - 2)) / np.sqrt(np.sum((sc169[m_ns_169, 0] - sc169[m_ns_169, 0].mean()) ** 2)))
    se103 = float(np.sqrt(np.sum(r103 ** 2) / (m_ns_103.sum() - 2)) / np.sqrt(np.sum((tri103[m_ns_103, 0] - tri103[m_ns_103, 0].mean()) ** 2)))
    slope_ratio = float(p103[0] / p169[0])
    slope_ratio_se = float(abs(slope_ratio) * math.sqrt((se103 / p103[0]) ** 2 + (se169 / p169[0]) ** 2))
    # From slope_ratio = Y0 / (Y0 - delta(0)) => delta(0) = Y0 * (1 - 1/slope_ratio)
    delta0_est = Y0_mean * (1.0 - 1.0 / slope_ratio)
    delta0_se = Y0_mean * slope_ratio_se / (slope_ratio ** 2)
    delta0_95_upper = delta0_est + 1.645 * delta0_se

    # Pippard finite-ql check (l = 1.0 um, v_T100 = 3300 m/s)
    v_T100 = 3300.0
    x103 = W_PE_103 * 1.0e-6 / v_T100
    x169 = W_PE_66 * 1.0e-6 / v_T100
    pippard_drift_1p14 = ((pippard_transverse_ratio(1.14 * x103) / pippard_transverse_ratio(x103))
                          / (pippard_transverse_ratio(1.14 * x169) / pippard_transverse_ratio(x169)) - 1.0)
    pippard_drift_1p50 = ((pippard_transverse_ratio(1.50 * x103) / pippard_transverse_ratio(x103))
                          / (pippard_transverse_ratio(1.50 * x169) / pippard_transverse_ratio(x169)) - 1.0)

    # Full Lupien Fig. 1 profiled joint chi^2 robustness suite (windows, T-dependent delta(T), outlier, Pippard, error prop)
    ns_outlier_T = float(tri103[m_ns_103, 0][int(np.argmax(np.abs(r103)))])
    def _run_prof_var(d130, sc_lo, sc_hi, shape="const", drop_outlier=False, add_pippard=0.0):
        m_sc_v = (tri103[:, 0] >= sc_lo) & (tri103[:, 0] <= sc_hi)
        m_n_v = m_ns_103 & ((np.abs(tri103[:, 0] - ns_outlier_T) > 1e-3) if drop_outlier else True)
        T_sc_v = tri103[m_sc_v, 0]
        if shape == "const":
            d_sc_v = np.full_like(T_sc_v, d130)
        elif shape == "T2_decay":
            d_sc_v = d130 * (T_sc_v / 1.30) ** 2
        else:
            d_sc_v = d130 * np.maximum(1.44 - T_sc_v, 0.0) / (1.44 - 1.30)
        def _rf(p):
            et, kn = p
            p_ns = kn * (y169_on_103[m_n_v] * Y0_mean - et) / (Y0_mean - et)
            p_sc = kn * (y169_on_103[m_sc_v] * Y0_mean + d_sc_v - et) / (Y0_mean - et) + add_pippard * y169_on_103[m_sc_v]
            return np.concatenate([(p_ns - tri103[m_n_v, 1]) / sig_y_prof, (p_sc - tri103[m_sc_v, 1]) / sig_y_prof])
        best_c2, best_et = None, 0.0
        for et0 in [-20.0, 0.0, 1.5]:
            rr = least_squares(_rf, [et0, 1.0], bounds=([-500.0, 0.98], [Y0_mean - 0.05, 1.02]))
            c2 = float(np.sum(rr.fun ** 2))
            if best_c2 is None or c2 < best_c2:
                best_c2, best_et = c2, float(rr.x[0])
        return round(best_c2, 1), round(best_et, 2), int(m_n_v.sum() + m_sc_v.sum())

    d_cons_g = c66_err_prop["Conservative_G-1sig_B+25pct"]["diff_103_169_global_mP"]
    d_cons_c = c66_err_prop["Conservative_G-1sig_B+25pct"]["diff_103_169_con0.02_mP"]
    d_extr_g = c66_err_prop["Extreme_G-2sig_B+50pct"]["diff_103_169_global_mP"]
    d_extr_c = c66_err_prop["Extreme_G-2sig_B+50pct"]["diff_103_169_con0.02_mP"]
    profiled_robustness = {}
    for v_lbl, dg_v, dc_v, kw_v in [
        ("Narrow_1.24_1.34K_const", diff_unc_lp_mP, diff_con_lp_mP, dict(sc_lo=1.24, sc_hi=1.34, shape="const")),
        ("Wide_1.00_1.35K_const", diff_unc_lp_mP, diff_con_lp_mP, dict(sc_lo=1.00, sc_hi=1.35, shape="const")),
        ("Decaying_T2_1.15_1.35K", diff_unc_lp_mP, diff_con_lp_mP, dict(sc_lo=1.15, sc_hi=1.35, shape="T2_decay")),
        ("Growing_Tc_minus_T_1.15_1.35K", diff_unc_lp_mP, diff_con_lp_mP, dict(sc_lo=1.15, sc_hi=1.35, shape="1mt_grow")),
        ("Drop_1.63K_outlier_1.15_1.35K", diff_unc_lp_mP, diff_con_lp_mP, dict(sc_lo=1.15, sc_hi=1.35, shape="const", drop_outlier=True)),
        ("Plus_Pippard_l1.5x_1.15_1.35K", diff_unc_lp_mP, diff_con_lp_mP, dict(sc_lo=1.15, sc_hi=1.35, shape="const", add_pippard=pippard_drift_1p50)),
        ("Conservative_G-1sig_B+25pct", d_cons_g, d_cons_c, dict(sc_lo=1.15, sc_hi=1.35, shape="const")),
        ("Extreme_G-2sig_B+50pct", d_extr_g, d_extr_c, dict(sc_lo=1.15, sc_hi=1.35, shape="const")),
    ]:
        c0_v, _, n_v = _run_prof_var(0.0, **kw_v)
        cg_v, etg_v, _ = _run_prof_var(dg_v, **kw_v)
        cc_v, etc_v, _ = _run_prof_var(dc_v, **kw_v)
        profiled_robustness[v_lbl] = {
            "n_pts": n_v, "null_chi2": c0_v,
            "global_chi2": cg_v, "global_opt_eps_mP": etg_v,
            "constrained_chi2": cc_v, "constrained_opt_eps_mP": etc_v,
        }
    y_comb_prof = np.concatenate([tri103[m_ns_103, 1], tri103[m_sc_prof, 1]])
    profiled_robustness["Analytical_eps_to_minus_inf_flat_limit"] = {
        "chi2_kn_0.98": round(float(np.sum(((0.98 - y_comb_prof) / sig_y_prof) ** 2)), 1),
        "chi2_unbounded_kn": round(float(np.sum(((y_comb_prof.mean() - y_comb_prof) / sig_y_prof) ** 2)), 1),
    }

    # Thermometer-offset check (1.15-1.99 K including Tc transition, free eps_tot, kn in [0.98,1.02], dT in [-15,+15] mK)
    m_all_dt = (tri103[:, 0] >= 1.15) & (tri103[:, 0] <= 1.99)
    T_all_dt, y_all_dt = tri103[m_all_dt, 0], tri103[m_all_dt, 1]
    dt_check = {}
    for lbl_dt, d130_dt in [("null_0", 0.0), ("global_0.5216mP", diff_unc_lp_mP), ("constrained_0.9988mP", diff_con_lp_mP)]:
        def _res_dt(p, d130_dt=d130_dt):
            et, kn, dT = p
            y169_sh = np.interp(T_all_dt + dT, sc169[:, 0], sc169[:, 1])
            d_T = d130_dt * 0.5 * erfc((T_all_dt - 1.43) / (math.sqrt(2.0) * 0.015))
            return (kn * (y169_sh * Y0_mean + d_T - et) / (Y0_mean - et) - y_all_dt) / sig_y_prof
        rdt = least_squares(_res_dt, [0.0, 1.0, 0.0], bounds=([-500.0, 0.98, -0.015], [Y0_mean - 0.05, 1.02, 0.015]))
        dt_check[lbl_dt] = {
            "n_pts": int(m_all_dt.sum()),
            "chi2": round(float(np.sum(rdt.fun ** 2)), 1),
            "opt_eps_tot_mP": round(float(rdt.x[0]), 2),
            "opt_kn": round(float(rdt.x[1]), 4),
            "opt_dT_mK": round(float(rdt.x[2] * 1e3), 1),
        }
    profiled_robustness["Thermometer_shift_pm15mK_1.15_1.99K_incl_Tc"] = dt_check

    # 4D. Critical Landau-Khalatnikov tau(T) = tau0 / (1 - T/Tc) vs Benhabib flat plateau
    tau_single = math.sqrt((DC66_G / DC66_B - 1.0) / (W_PE_66 ** 2 - (DC66_G / DC66_B) * W_RUS ** 2))
    dc66_0_single = DC66_G * (1.0 + (W_RUS * tau_single) ** 2)
    tau0_crit = tau_single * (1.0 - 1.30 / TC_G)
    lk_rows = []
    for T_val in [1.42, 1.40, 1.38, 1.35, 1.30, 1.20, 1.00, 0.70, 0.50, 0.20, 0.04]:
        t = T_val / TC_G
        tau_T = tau0_crit / (1.0 - t)
        dc_25 = dc66_0_single / (1.0 + (W_RUS * tau_T) ** 2)
        dc_169 = dc66_0_single / (1.0 + (W_PE_66 * tau_T) ** 2)
        dv_169_ppm = 0.5 * (dc_169 / C_66_B) * 1e6
        eta_169_mP = (dc66_0_single * tau_T / (1.0 + (W_PE_66 * tau_T) ** 2)) * 1e4
        lk_rows.append({
            "T_K": T_val, "1_minus_t": round(1.0 - t, 4),
            "tau_ns": round(tau_T * 1e9, 3),
            "dc_2.5MHz_MPa": round(dc_25 / 1e6, 4),
            "dc_169MHz_MPa": round(dc_169 / 1e6, 4),
            "dv_over_v_169MHz_ppm": round(dv_169_ppm, 3),
            "d_eta_169MHz_mP": round(eta_169_mP, 3),
        })
    save_csv("c66_critical_lk.csv", list(lk_rows[0].keys()), lk_rows)

    # Exact PDF vector audit of Benhabib 2021 Fig. 2b (c66 at 169 MHz, 129 pts, 0.035-1.981 K)
    ben2b = load_csv_rows("benhabib_2021_fig2b_c66_169MHz.csv")
    T_2b = np.array([float(r["T_K"]) for r in ben2b])
    dv_2b = np.array([float(r["dv_SC_minus_N_over_v_ppm"]) for r in ben2b])
    m_ns2b = T_2b >= 1.48
    m_sc2b = T_2b <= 1.35
    m_lo2b = T_2b <= 0.50
    m_hi2b = (T_2b >= 1.00) & (T_2b <= 1.35)
    p_sc2b, cov_sc2b = np.polyfit(T_2b[m_sc2b], dv_2b[m_sc2b], 1, cov=True)
    ben2b_audit = {
        "n_pts": int(len(T_2b)),
        "NS_1.48_2.00K_mean_ppm": round(float(dv_2b[m_ns2b].mean()), 4),
        "NS_1.48_2.00K_std_ppm": round(float(dv_2b[m_ns2b].std()), 4),
        "SC_0.04_1.35K_mean_ppm": round(float(dv_2b[m_sc2b].mean()), 4),
        "SC_0.04_1.35K_std_ppm": round(float(dv_2b[m_sc2b].std()), 4),
        "step_NS_minus_SC_ppm": round(float(dv_2b[m_ns2b].mean() - dv_2b[m_sc2b].mean()), 4),
        "step_SE_ppm": round(float(math.hypot(dv_2b[m_sc2b].std() / math.sqrt(m_sc2b.sum()),
                                              dv_2b[m_ns2b].std() / math.sqrt(m_ns2b.sum()))), 4),
        "SC_low_0.04_0.50K_mean_ppm": round(float(dv_2b[m_lo2b].mean()), 4),
        "SC_low_0.04_0.50K_std_ppm": round(float(dv_2b[m_lo2b].std()), 4),
        "SC_high_1.00_1.35K_mean_ppm": round(float(dv_2b[m_hi2b].mean()), 4),
        "SC_high_1.00_1.35K_std_ppm": round(float(dv_2b[m_hi2b].std()), 4),
        "SC_slope_0.04_1.35K_ppm_per_K": round(float(p_sc2b[0]), 4),
        "SC_slope_SE_ppm_per_K": round(float(math.sqrt(cov_sc2b[0, 0])), 4),
    }

    # 4E. Kurihara (2026) [2607.01720] A2g/B1g multipole mode check
    f_K_150 = 150.0e6
    w_K_150 = 2.0 * math.pi * f_K_150
    tau_K = 0.14e-9
    v_inf_K = math.sqrt(3.75e10 / 5960.0)
    alpha_Np_150 = 16000.0 / 8.68589
    dC_K_150 = alpha_Np_150 * 2.0 * 5960.0 * (v_inf_K ** 3) * (1.0 + (w_K_150 * tau_K) ** 2) / (w_K_150 ** 2 * tau_K)
    kurihara_shift_2p5 = dC_K_150 * (W_RUS * tau_K) ** 2 / (1.0 + (W_RUS * tau_K) ** 2)
    kurihara_shift_150 = dC_K_150 * (w_K_150 * tau_K) ** 2 / (1.0 + (w_K_150 * tau_K) ** 2)

    f_K_121 = 121.0e6
    w_K_121 = 2.0 * math.pi * f_K_121
    alpha_Np_121 = 9000.0 / 8.68589
    dC_K_121 = alpha_Np_121 * 2.0 * 5960.0 * (v_inf_K ** 3) * (1.0 + (w_K_121 * tau_K) ** 2) / (w_K_121 ** 2 * tau_K)
    kurihara_shift_2p5_121 = dC_K_121 * (W_RUS * tau_K) ** 2 / (1.0 + (W_RUS * tau_K) ** 2)
    kurihara_shift_121 = dC_K_121 * (w_K_121 * tau_K) ** 2 / (1.0 + (w_K_121 * tau_K) ** 2)

    return {
        "ratio_Ghosh_over_Benhabib": float(DC66_G / DC66_B),
        "tau_single_Debye_ns": float(tau_single * 1e9),
        "dc66_0_single_MPa": float(dc66_0_single / 1e6),
        "eta1_infeasibility_floor_Pa_s": float(eta1_floor),
        "eta1_at_global_opt_Pa_s": float(eta1_uncon),
        "eta2_global_min_mP": float(eta2_global * 1e4),
        "eta2_min_at_eta1_0.02_mP": float(eta2_exact * 1e4),
        "tau_opt_at_eta1_0.02_ns": float(tau_exact * 1e9),
        "diff_103_169_global_exact_mP": float(diff_global_exact * 1e4),
        "diff_103_169_global_LP_mP": diff_unc_lp_mP,
        "diff_103_169_global_rel_err": float(abs(diff_unc_lp_mP - diff_global_exact * 1e4) / (diff_global_exact * 1e4)),
        "diff_103_169_tau_opt_ns": float(tau_diff_opt * 1e9),
        "diff_103_169_constrained_0.02Pas_LP_mP": diff_con_lp_mP,
        "nonlinear_dc2_over_w2_mP": round(float((DC66_B / W_PE_66) * 1e4), 4),
        "nonlinear_rect_hyst_diff_103_169_mP": round(float((4.0 / math.pi) * (DC66_B / W_PE_103 - DC66_B / W_PE_66) * 1e4), 4),
        "lupien_fig2_T_min_K": float(T2[0]),
        "lupien_fig2_eta_at_Tmin_mP": float(eta2[0]),
        "lupien_fig2_peak_mP": float(eta2.max()),
        "lupien_fig2_normal_state_RMS_mP": ns2_rms,
        "lupien_fig2_single_freq_fits": lupien_audit_rows,
        "lupien_fig1_Y0_scale_mP": Y0_mean,
        "lupien_fig1_Y0_scale_std_mP": Y0_std,
        "lupien_fig1_dy_1.00_1.35K_mean": float(dy_103_169[m_sc_band].mean()),
        "lupien_fig1_dy_1.00_1.35K_std": float(dy_103_169[m_sc_band].std()),
        "lupien_fig1_dy_0.10_1.00K_mean": float(dy_103_169[m_lo_band].mean()),
        "lupien_fig1_dy_0.10_1.00K_std": float(dy_103_169[m_lo_band].std()),
        "lupien_fig1_NS_slope_ratio_103_over_169": slope_ratio,
        "lupien_fig1_NS_slope_ratio_se": slope_ratio_se,
        "lupien_fig1_delta0_est_mP": float(delta0_est),
        "lupien_fig1_delta0_se_mP": float(delta0_se),
        "lupien_fig1_delta0_95pct_upper_mP": float(delta0_95_upper),
        "lupien_fig1_profiled_joint_chi2": profiled_joint,
        "lupien_fig1_profiled_robustness": profiled_robustness,
        "c66_error_propagation": c66_err_prop,
        "c66_sturm_dual_certificates": c66_sturm_certs,
        "lupien_fig1_pred_dy130_global_lam1_to_lam0": [
            round(diff_unc_lp_mP * y0_130 / (Y0_mean - diff_unc_lp_mP), 4),
            round(diff_unc_lp_mP / Y0_mean, 4),
        ],
        "lupien_fig1_pred_dy130_con0.02_lam1_to_lam0": [
            round(diff_con_lp_mP * y0_130 / (Y0_mean - diff_con_lp_mP), 4),
            round(diff_con_lp_mP / Y0_mean, 4),
        ],
        "lupien_pippard_ql_103_169": [round(x103, 3), round(x169, 3)],
        "lupien_pippard_dy130_at_l_1.14x_and_1.50x": [
            round(y0_130 * pippard_drift_1p14, 4),
            round(y0_130 * pippard_drift_1p50, 4),
        ],
        "tau0_critical_LK_ns": float(tau0_crit * 1e9),
        "critical_LK_dv_at_0.04K_ppm": lk_rows[-1]["dv_over_v_169MHz_ppm"],
        "benhabib_fig2b_c66_vector_audit": ben2b_audit,
        "lp_convergence": conv_rows,
        "kurihara_150MHz_dC_K_GPa": float(dC_K_150 / 1e9),
        "kurihara_150MHz_dispersion_2.5MHz_MPa": float(kurihara_shift_2p5 / 1e6),
        "kurihara_150MHz_dispersion_150MHz_MPa": float(kurihara_shift_150 / 1e6),
        "kurihara_121MHz_dC_K_GPa": float(dC_K_121 / 1e9),
        "kurihara_121MHz_dispersion_2.5MHz_MPa": float(kurihara_shift_2p5_121 / 1e6),
        "kurihara_121MHz_dispersion_121MHz_MPa": float(kurihara_shift_121 / 1e6),
    }


# =============================================================================
# MODULE 5: TIGHTENED 2-COMPONENT GL EHRENFEST BOUNDS IN B2g
# =============================================================================
def module5_gl_b2g_bounds():
    bounds = {}
    for b_lbl, T1p_max in [("Mattoni_raw_0.30K", 0.30),
                           ("Mattoni_cal_f2.15_0.645K", 0.645),
                           ("Jerzembeck24_1.30K", 1.30)]:
        entry = {}
        for u_lbl, dc66 in [("Benhabib_169MHz_0.0257MPa", DC66_B),
                            ("Benhabib_201MHz_0.15MPa", DC66_B_201),
                            ("Ghosh_2.5MHz_1.146MPa", DC66_G)]:
            T_nem = math.sqrt(dc66 / DC_T_G)
            prod = dc66 / DC_T_G
            T2p_min = prod / T1p_max
            dC2_dC1_max = T1p_max / T2p_min
            entry[u_lbl] = {
                "B2g_nematic_req_T1p_K": round(T_nem, 2),
                "B2g_nematic_exclusion_factor": round(T_nem / T1p_max, 1),
                "chiral_or_dig_min_T2p_K_in_eps6": round(T2p_min, 1),
                "chiral_or_dig_min_T2p_K_per_pct_eps6": round(T2p_min / 100.0, 2),
                "max_dC2_over_dC1": float(f"{dC2_dC1_max:.3e}"),
            }
        bounds[b_lbl] = entry
    return bounds


# =============================================================================
# MODULE 6: B1g PLOT-READ WINDOW AUDIT, VAN HOVE TB & MATTONI CALIBRATION
# =============================================================================
def gamma_band_curv(Nk, e_A1g1, eta_t=5.0, eta_tp=5.0, t=100.0, tp=37.5, E_vHs0=14.0, T_smear=2.0):
    mu0 = 4.0 * tp - E_vHs0
    k = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    cx, cy = np.cos(kx), np.cos(ky)
    w_d = 0.25 * (cx - cy) ** 2

    E0 = -2.0 * t * (cx + cy) - 4.0 * tp * (cx * cy) - mu0
    n0 = float(np.mean(1.0 / (1.0 + np.exp(np.clip(E0 / T_smear, -60, 60)))))

    def eval_dos(e_B1g):
        exx = 0.5 * (e_A1g1 + e_B1g)
        eyy = 0.5 * (e_A1g1 - e_B1g)
        tx = t * (1.0 - eta_t * exx)
        ty = t * (1.0 - eta_t * eyy)
        tpp = tp * (1.0 - eta_tp * 0.5 * e_A1g1)
        Ek = -2.0 * tx * cx - 2.0 * ty * cy - 4.0 * tpp * cx * cy
        mu = mu0 * (1.0 - eta_t * 0.5 * e_A1g1)
        for _ in range(10):
            x = np.clip((Ek - mu) / T_smear, -60, 60)
            f = 1.0 / (1.0 + np.exp(x))
            df = f * (1.0 - f) / T_smear
            step = (float(np.mean(f)) - n0) / float(np.mean(df))
            mu -= step
            if abs(step) < 1e-12:
                break
        x = np.clip((Ek - mu) / T_smear, -60, 60)
        f = 1.0 / (1.0 + np.exp(x))
        df = f * (1.0 - f) / T_smear
        return float(np.mean(df)), float(np.mean(w_d * df)), float(2.0 * (tx - ty) + 4.0 * tpp - mu)

    de = 5e-4
    _, dd0, ev0 = eval_dos(0.0)
    _, ddp, _ = eval_dos(+de)
    _, ddm, _ = eval_dos(-de)
    curv_ln = (math.log(ddp) - 2.0 * math.log(dd0) + math.log(ddm)) / (de ** 2)
    return curv_ln, ev0


def module6_b1g_vhs_and_mattoni_audit():
    # 6A. Multi-window sensitivity of plot-read Ghosh 2021 Fig. 3c (2.5 MHz) & vector Benhabib 2021 Fig. 1d (21.5 MHz)
    b1g_data = load_csv_rows("ghosh_2021_fig3c_b1g.csv")
    Tb = np.array([float(r["T_K"]) for r in b1g_data])
    dcb = np.array([float(r["dc_over_c_1e4"]) for r in b1g_data])
    mN = (Tb >= 1.43) & (Tb <= 1.70)
    pN_b, covN_b = np.polyfit(Tb[mN], dcb[mN], 1, cov=True)
    sN_MPa_K = float(pN_b[0] * 1e-4 * (C_B1g / 1e6))
    seN_MPa_K = float(math.sqrt(covN_b[0, 0]) * 1e-4 * (C_B1g / 1e6))
    win_rows = []
    for lo, hi in [(1.28, 1.38), (1.28, 1.39), (1.29, 1.39), (1.30, 1.38), (1.30, 1.39), (1.31, 1.39), (1.33, 1.39)]:
        mS = (Tb >= lo) & (Tb <= hi)
        pS_b, covS_b = np.polyfit(Tb[mS], dcb[mS], 1, cov=True)
        sS_MPa_K = float(pS_b[0] * 1e-4 * (C_B1g / 1e6))
        seS_MPa_K = float(math.sqrt(covS_b[0, 0]) * 1e-4 * (C_B1g / 1e6))
        ds = sS_MPa_K - sN_MPa_K
        se_ds = math.hypot(seS_MPa_K, seN_MPa_K)
        Tpp_G = (ds * 1e6 / DC_T_G) / 10.0
        Tpp_M = (ds * 1e6 / DC_T_M) / 10.0
        win_rows.append({
            "dataset": "Ghosh21_Fig3c_2.5MHz", "SC_window_K": f"[{lo:.2f}, {hi:.2f}]", "n_pts": int(mS.sum()),
            "slope_N_MPa_K": round(sN_MPa_K, 2), "slope_S_MPa_K": round(sS_MPa_K, 2),
            "Delta_slope_MPa_K": round(ds, 2), "Delta_slope_SE_MPa_K": round(se_ds, 2),
            "d2Tc_deB1g2_Ghosh_dC_mK_pct2": round(Tpp_G, 0),
            "d2Tc_deB1g2_clean500_mK_pct2": round((ds * 1e6 / 500.0) / 10.0, 0),
            "d2Tc_deB1g2_Mattoni_dC_mK_pct2": round(Tpp_M, 0),
            "ratio_to_Watson_5693": round(Tpp_G / 5693.46, 3),
        })
    # Also include Benhabib 2021 Fig. 1d (21.5 MHz, c_B1g = 51 GPa, normal state already subtracted)
    ben_data = load_csv_rows("benhabib_2021_fig1d_b1g_21p5MHz.csv")
    Tben = np.array([float(r["T_K"]) for r in ben_data])
    dvben = np.array([float(r["dv_over_v_ppm"]) for r in ben_data])
    for lo, hi in [(1.10, 1.38), (1.15, 1.38), (1.20, 1.38), (1.25, 1.38), (1.28, 1.39)]:
        mS = (Tben >= lo) & (Tben <= hi)
        p_dv, cov_dv = np.polyfit(Tben[mS], dvben[mS], 1, cov=True)
        ds = float(2.0 * p_dv[0] * 1e-6 * 51.0e3)  # MPa/K using Benhabib Table II c_B1g = 51 GPa
        se_ds = float(2.0 * math.sqrt(cov_dv[0, 0]) * 1e-6 * 51.0e3)
        Tpp_G = (ds * 1e6 / DC_T_G) / 10.0
        Tpp_500 = (ds * 1e6 / 500.0) / 10.0
        Tpp_M = (ds * 1e6 / DC_T_M) / 10.0
        win_rows.append({
            "dataset": "Benhabib21_Fig1d_21.5MHz", "SC_window_K": f"[{lo:.2f}, {hi:.2f}]", "n_pts": int(mS.sum()),
            "slope_N_MPa_K": 0.0, "slope_S_MPa_K": round(ds, 2),
            "Delta_slope_MPa_K": round(ds, 2), "Delta_slope_SE_MPa_K": round(se_ds, 2),
            "d2Tc_deB1g2_Ghosh_dC_mK_pct2": round(Tpp_G, 0),
            "d2Tc_deB1g2_clean500_mK_pct2": round(Tpp_500, 0),
            "d2Tc_deB1g2_Mattoni_dC_mK_pct2": round(Tpp_M, 0),
            "ratio_to_Watson_5693": round(Tpp_G / 5693.46, 3),
        })
    save_csv("b1g_slope_windows.csv", list(win_rows[0].keys()), win_rows)

    # 6B. 2D gamma-band van Hove tight-binding convergence
    rows = []
    ref_curv = {}
    for Nk in [200, 400, 800, 1600]:
        c0, ev0 = gamma_band_curv(Nk, 0.0, eta_t=5.0, eta_tp=5.0)
        c3, ev3 = gamma_band_curv(Nk, 0.003, eta_t=5.0, eta_tp=5.0)
        ref_curv[Nk] = (c0, c3)
        rows.append({
            "sweep": "k_mesh_convergence", "Nk": Nk, "eta_tp_over_eta_t": 1.0,
            "e_A1g1_pct": 0.30, "curv_at_0": round(c0, 3), "curv_at_prestrain": round(c3, 3),
            "ratio_prestrain_over_0": round(c3 / c0, 5),
            "E_vHs_0_meV": round(ev0, 3), "E_vHs_prestrain_meV": round(ev3, 3),
        })

    for ratio_eta in [0.5, 0.8, 1.0, 1.2, 1.5]:
        c0, ev0 = gamma_band_curv(800, 0.0, eta_t=5.0, eta_tp=5.0 * ratio_eta)
        c3, ev3 = gamma_band_curv(800, 0.003, eta_t=5.0, eta_tp=5.0 * ratio_eta)
        rows.append({
            "sweep": "anisotropic_hopping", "Nk": 800, "eta_tp_over_eta_t": ratio_eta,
            "e_A1g1_pct": 0.30, "curv_at_0": round(c0, 3), "curv_at_prestrain": round(c3, 3),
            "ratio_prestrain_over_0": round(c3 / c0, 5),
            "E_vHs_0_meV": round(ev0, 3), "E_vHs_prestrain_meV": round(ev3, 3),
        })

    c0_43, ev0_43 = gamma_band_curv(1600, 0.0, eta_t=5.0, eta_tp=5.0)
    c43_iso, ev43_iso = gamma_band_curv(1600, 0.0043, eta_t=5.0, eta_tp=5.0)
    for ratio_eta in [0.5, 1.0, 1.5]:
        nk_use = 1600 if ratio_eta == 1.0 else 800
        c0, ev0 = gamma_band_curv(nk_use, 0.0, eta_t=5.0, eta_tp=5.0 * ratio_eta)
        c43, ev43 = gamma_band_curv(nk_use, 0.0043, eta_t=5.0, eta_tp=5.0 * ratio_eta)
        rows.append({
            "sweep": "max_FigS4b_0.43pct", "Nk": nk_use, "eta_tp_over_eta_t": ratio_eta,
            "e_A1g1_pct": 0.43, "curv_at_0": round(c0, 3), "curv_at_prestrain": round(c43, 3),
            "ratio_prestrain_over_0": round(c43 / c0, 5),
            "E_vHs_0_meV": round(ev0, 3), "E_vHs_prestrain_meV": round(ev43, 3),
        })
    save_csv("b1g_vhs_convergence.csv", list(rows[0].keys()), rows)

    # 6C. Mattoni Fig. 3 and Fig. 2f calibration diagnostics
    a_V = 0.0025e-6
    k_eps = 4.5e-5
    alpha_M = a_V / (k_eps ** 2)
    alpha_W = 6.473
    nu_xy = 0.5079
    cal_checks = {}
    for nu_pzt in [0.35, 0.40, 0.44]:
        alpha_clamped = alpha_W * ((1.0 + nu_pzt) / (1.0 + nu_xy)) ** 2
        f_cal = math.sqrt(alpha_clamped / alpha_M)
        cal_checks[f"nu_PZT_{nu_pzt:.2f}"] = {
            "expected_clamped_alpha_K_pct2": round(alpha_clamped, 3),
            "suppression_factor": round(alpha_clamped / alpha_M, 2),
            "implied_2K_strain_factor_f": round(f_cal, 3),
        }

    dT_fig2f = 0.9
    eps_fig2f = 0.056
    bound_case1_raw = 2.0 * dT_fig2f / ((2.0 * eps_fig2f) ** 2)
    bound_case2_raw = 2.0 * dT_fig2f / (eps_fig2f ** 2)

    # Exact vector OLS quadratic fit to all 95 points of Mattoni Fig. 2f (x-axis = eps_x'y'^110 = -eps_B1g/2)
    m2f = load_csv_rows("mattoni_2025_fig2f_b1g.csv")
    e2f = np.array([float(r["eps_xpyp_110_pct"]) for r in m2f])
    t2f = np.array([float(r["dTc_mK"]) for r in m2f])
    X2f = np.column_stack([np.ones_like(e2f), e2f, 0.5 * (e2f ** 2)])
    b2f, _, _, _ = np.linalg.lstsq(X2f, t2f, rcond=None)
    res2f = t2f - X2f @ b2f
    cov2f = (float(np.sum(res2f ** 2)) / (len(e2f) - 3)) * np.linalg.pinv(X2f.T @ X2f)
    c2_110, se_110 = float(b2f[2]), math.sqrt(float(cov2f[2, 2]))
    c2_b1g, se_b1g = 0.25 * c2_110, 0.25 * se_110
    upper95_b1g = abs(c2_b1g) + 1.96 * se_b1g
    mattoni_fig2f_ols = {
        "n_pts": int(len(e2f)),
        "max_abs_eps_xpyp_110_pct": round(float(np.max(np.abs(e2f))), 4),
        "d2Tc_deps110_2_mK_pct2": round(c2_110, 1),
        "d2Tc_deps110_2_SE_mK_pct2": round(se_110, 1),
        "d2Tc_depsB1g_2_mK_pct2": round(c2_b1g, 1),
        "d2Tc_depsB1g_2_SE_mK_pct2": round(se_b1g, 1),
        "upper95_abs_d2Tc_depsB1g_2_mK_pct2": round(upper95_b1g, 1),
        "RMS_mK": round(float(res2f.std()), 3),
        "f_needed_vs_OLS95_to_hide_Watson": round(math.sqrt(5693.0 / upper95_b1g), 2),
    }

    return {
        "b1g_plot_read_windows": win_rows,
        "k_mesh_rel_diff_800_vs_1600": abs(ref_curv[800][0] - ref_curv[1600][0]) / ref_curv[1600][0],
        "prestrain_ratio_iso_0.3pct": ref_curv[1600][1] / ref_curv[1600][0],
        "prestrain_ratio_iso_0.43pct": c43_iso / c0_43,
        "Mattoni_Fig3_alpha_K_pct2": round(alpha_M, 3),
        "Mattoni_Fig3_calibration_checks": cal_checks,
        "Mattoni_Fig2f_CaseI_raw_bound_mK_pct2": round(bound_case1_raw, 1),
        "Mattoni_Fig2f_CaseI_with_f2.13_mK_pct2": round(bound_case1_raw * 2.13 ** 2, 1),
        "Mattoni_Fig2f_CaseII_raw_bound_mK_pct2": round(bound_case2_raw, 1),
        "Mattoni_Fig2f_CaseII_with_f2.13_mK_pct2": round(bound_case2_raw * 2.13 ** 2, 1),
        "f_needed_CaseI_to_hide_Watson": round(math.sqrt(5693.0 / bound_case1_raw), 2),
        "f_needed_CaseII_to_hide_Watson": round(math.sqrt(5693.0 / bound_case2_raw), 2),
        "Mattoni_Fig2f_vector_OLS": mattoni_fig2f_ols,
    }


def main():
    m1 = module1_thermodynamic_audit()
    dc_eq_ad_primary = m1["a1g_static"]["Forsythe(-216)+Jerzembeck22(+76)"]["dc_ad_grun_MPa"]
    summary = {
        "module1_thermodynamic_audit": m1,
        "module2_alignment_leakage": module2_alignment_leakage(),
        "module3_a1g_anelastic_kk": module3_a1g_anelastic_kk(dc_eq_ad_primary),
        "module4_c66_kk_and_lupien": module4_c66_kk_and_lupien(),
        "module5_gl_b2g_bounds": module5_gl_b2g_bounds(),
        "module6_b1g_vhs_and_mattoni_audit": module6_b1g_vhs_and_mattoni_audit(),
    }
    out_json = os.path.join(OUT_DIR, "summary_results.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)

    # Write standalone independently checkable exact rational Sturm dual proof certificates
    cert_bundle = {
        "description": (
            "Exact rational (fractions.Fraction) Sturm-theorem continuous [0, inf] dual proof "
            "certificates for all A1g minimax in-band dispersion bounds (degree-9 rational polynomials) "
            "and all c66 conditional two-frequency lower bounds (degree-3/degree-5 rational polynomials "
            "using conservative pi_hi = 3141592654/10^9 > pi). Zero positive real roots + P(0)>0 + P_lead>0 "
            "certifies strict non-negativity across all tau in [0, inf] with zero discretization error."
        ),
        "a1g_minimax_certificates": summary["module3_a1g_anelastic_kk"]["a1g_sturm_dual_certificates"],
        "c66_conditional_bound_certificates": summary["module4_c66_kk_and_lupien"]["c66_sturm_dual_certificates"],
    }
    with open(os.path.join(OUT_DIR, "lp_dual_certificates.json"), "w") as f:
        json.dump(cert_bundle, f, indent=2)

    m3 = summary["module3_a1g_anelastic_kk"]
    m4 = summary["module4_c66_kk_and_lupien"]
    b1g_wins = summary["module6_b1g_vhs_and_mattoni_audit"]["b1g_plot_read_windows"]
    g_wins = [r for r in b1g_wins if r["dataset"] == "Ghosh21_Fig3c_2.5MHz"]
    b_wins = [r for r in b1g_wins if r["dataset"] == "Benhabib21_Fig1d_21.5MHz"]
    print("Wrote all CSV/JSON outputs and Sturm proof certificates to", OUT_DIR)
    print(json.dumps({
        "B1g_Ghosh_nominal_vs_Watson": round(m1["B1g_Ghosh_nominal_mK_pct2"] / m1["B1g_Watson_mean_mK_pct2"], 3),
        "B1g_Ghosh_window_min_max_mK_pct2": [min(r["d2Tc_deB1g2_Ghosh_dC_mK_pct2"] for r in g_wins),
                                             max(r["d2Tc_deB1g2_Ghosh_dC_mK_pct2"] for r in g_wins)],
        "B1g_Benhabib21.5MHz_Delta_slope_MPa_K": [min(r["Delta_slope_MPa_K"] for r in b_wins),
                                                  max(r["Delta_slope_MPa_K"] for r in b_wins)],
        "A1g_shared_tau_ns": round(m3["shared_tau_rank1_fit"]["shared_tau_ns"], 2),
        "A1g_minimax_1.68_2.82MHz": {k: round(m3["channel_params"][k]["all_dmu_minimax_1.68_2.82MHz"], 3) for k in ["A1g1", "A1g2", "A1g3"]},
        "A1g_sturm_all_certified": all(c["certified"] for c in m3["a1g_sturm_dual_certificates"].values()),
        "A1g_RUS_fwd_inv_95.7ns": m3["rus_mode_a1g_band_coverage"]["forward_inverse_tests"][0],
        "A1g_RUS_fwd_inv_minimax": m3["rus_mode_a1g_band_coverage"]["forward_inverse_tests"][-1],
        "c66_eta2_global_and_con0.02_mP": [round(m4["eta2_global_min_mP"], 4), round(m4["eta2_min_at_eta1_0.02_mP"], 4)],
        "c66_diff103_169_global_and_con0.02_mP": [round(m4["diff_103_169_global_LP_mP"], 4), round(m4["diff_103_169_constrained_0.02Pas_LP_mP"], 4)],
        "c66_sturm_all_certified": all(c["certified"] for c in m4["c66_sturm_dual_certificates"].values()),
        "Lupien_Fig1_obs_dy_1.00_1.35K": [round(m4["lupien_fig1_dy_1.00_1.35K_mean"], 4), round(m4["lupien_fig1_dy_1.00_1.35K_std"], 4)],
        "Lupien_Fig1_profiled_chi2_kn_free": {k: v["chi2_kn_free_2pct"] for k, v in m4["lupien_fig1_profiled_joint_chi2"].items()},
    }, indent=2))


if __name__ == "__main__":
    main()
