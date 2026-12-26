#!/usr/bin/env python3
"""
Unified Thermodynamic, Convention, and Causal-Dynamics Audit of Elastic-Modulus
Anomalies vs Static Tc Strain Derivatives in Tetragonal Sr2RuO4 (PC-005628).

Reproduces all tables, analytical bounds, Kramers-Kronig checks, LP Pareto frontiers,
2D tight-binding van Hove pre-strain calculations, and numerical convergence tables
reported in submission/PC-005628/solution.md.

Run with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-005628/analyze_sro_ehrenfest.py
"""

import csv
import json
import math
import os
import numpy as np
from scipy.optimize import linprog

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def save_csv(filename, fieldnames, rows):
    path = os.path.join(OUT_DIR, filename)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    return path


# =============================================================================
# 1. CANONICAL PUBLISHED EXPERIMENTAL PARAMETERS (FROM OPENED PAPERS ONLY)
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
DC66_B_201 = 0.15e6                # 0.15 MPa (Benhabib 201 MHz second spectrometer, quoted in Jerzembeck 2024)

# Static stress derivatives (tensile stress sigma > 0; hydrostatic pressure p_hyd = -sigma_hyd > 0):
# Forsythe 2002 (cited in Mattoni App. A.2): dTc/dp_hyd = -216 +/- 6 mK/GPa
# Jerzembeck 2022 [2111.06228]: dTc/dsigma_zz = +76 +/- 5 mK/GPa (Mattoni App A.2 quotes 79.0 +/- 0.5)
# Jerzembeck 2024 [2406.04717]: dTc/dsigma_110 = +64 +/- 7 mK/GPa, |dTc/deps_6| < 1.3 K
# Mattoni 2025/2026 [2509.10215]: |dTc/deps_xy| < 6 mK/% (i.e. |dTc/deps_6| < 0.30 K)
# Watson 2018 [1807.07197] Table 1 (18 sweeps): alpha = 6.473 +/- 0.458 K/%^2 (uniaxial [100] strain eps_xx)
# Grube 2024 (cited in Mattoni Sec. III.2): Delta alpha_a = -0.42e-7 K^-1, Delta alpha_c = -0.52e-7 K^-1

F_RUS = 2.5e6
W_RUS = 2.0 * math.pi * F_RUS
F_PE_66 = 169.0e6
W_PE_66 = 2.0 * math.pi * F_PE_66
F_PE_11 = 83.0e6
W_PE_11 = 2.0 * math.pi * F_PE_11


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

    # Static A1g datasets -> strain derivatives [dTc/d(eps_A1g1), dTc/d(eps_zz)] in K per unit strain
    static_sets = {
        "Forsythe(-216)+Jerzembeck22(+76)": np.array([0.216 - 0.076, 0.076]) * 1e-9,
        "Forsythe(-216)+Mattoni(+79)":      np.array([0.216 - 0.079, 0.079]) * 1e-9,
        "Jerzembeck24(+64)+Jerzembeck22(+76)": np.array([2.0 * 0.064, 0.076]) * 1e-9,
    }
    a1g_static = {}
    for label, grad_sigma in static_sets.items():
        grad_eps = C_A @ grad_sigma  # K per unit strain (1 K = 10 mK/%)
        dc_T = -DC_T_G * np.outer(grad_eps, grad_eps)  # Pa (isothermal)
        # Adiabatic jump matrix with exact normal-state electronic Gruneisen estimate r = -0.184 and r = 0
        # Exact identity: Delta c_ab^S = -(Tc/(C_N C_S Delta C)) (C_N Delta beta_a - Delta C beta_a^N)(C_N Delta beta_b - Delta C beta_b^N)
        d_beta = -DC_T_G * grad_eps  # Pa/K
        dc_S_r0 = (CN_T / CS_T) * dc_T
        # Check exact matrix formula for general anisotropic beta^N (e.g. Gruneisen Gamma_el = 3.8 => alpha_V^N = 2.5e-8 K^-1 => r = -0.184)
        beta_N_aniso = np.array([-0.184 * d_beta[0], -0.12 * d_beta[1]])
        v_eff = CN_T * d_beta - DC_T_G * beta_N_aniso
        dc_S_aniso = -(1.0 / (CN_T * CS_T * DC_T_G)) * np.outer(v_eff, v_eff)
        # Direct verification against c^S - c^T = (T/C) beta beta^T:
        beta_S = beta_N_aniso + d_beta
        dc_S_direct = dc_T + (np.outer(beta_S, beta_S) / CS_T - np.outer(beta_N_aniso, beta_N_aniso) / CN_T)
        matrix_id_err = float(np.max(np.abs(dc_S_aniso - dc_S_direct)))
        rank1_det_err = float(abs(np.linalg.det(dc_S_aniso)) / (abs(dc_S_aniso[0, 0] * dc_S_aniso[1, 1]) + 1e-30))

        # Isotropic r = -0.184 (alpha_V^N / Delta alpha_V):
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
    # Ghosh 2021 SI: below Tc kappa_a = 13.05 W/(m K), C_S = 87 mJ/(mol K) -> alpha_a = 8.61e-3 m^2/s,
    # sample size L = 1.5 mm -> sample equilibration rate omega_th,sample = pi^2 * alpha_a / L^2 = 1/(14 us).
    # For general frequency f, effective thermal wavevector is q_eff = max(pi/L, omega/v_L).
    alpha_th_S = 8.61e-3   # m^2/s (Ghosh 2021 SI)
    alpha_th_c = 5.0e-5    # m^2/s (Ghosh 2021 SI, c-axis)
    L_sample = 1.5e-3      # m (Ghosh 2021 RUS sample)
    v_L = math.sqrt(C_11 / RHO)  # ~6400 m/s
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
    da_a, da_c = -0.42e-7, -0.52e-7  # K^-1
    th_exp = {}
    for lbl, dC_T in [("Mattoni_380", 380.0), ("Ghosh_exact_437.6", DC_T_G), ("Clean_optimal_500", 500.0)]:
        dT_dszz = -da_c / dC_T * 1e9     # K/GPa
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
    dT_dP_RUS_G = math.sqrt(dB_G / (B_mod ** 2 * DC_T_G)) * 1e9  # K/GPa
    dT_dP_RUS_ad = dT_dP_RUS_G / math.sqrt(ratio_ad_grun)

    # Build unified channel_audit.csv
    primary_static = a1g_static["Forsythe(-216)+Jerzembeck22(+76)"]
    # Watson 2018 B1g curvature
    alpha_W = np.array([
        7.50, 6.09, 6.36, 6.63, 6.73, 6.45, 6.05, 5.86, 5.89,
        7.35, 6.31, 6.69, 6.76, 6.76, 6.46, 6.51, 6.12, 5.99
    ])
    Tpp_B1g_W = 2.0 * alpha_W / ((1.0 + nu_xy) ** 2) * 1000.0  # mK/%^2
    Tpp_B1g_W_mean = float(Tpp_B1g_W.mean())
    Tpp_B1g_W_std = float(Tpp_B1g_W.std(ddof=1))
    # Ghosh B1g slope break: Delta(dc_B1g/dT) = +27.0 +/- 2.5 MPa/K
    Tpp_B1g_G = (27.0e6 / DC_T_G) / 10.0  # +6170 mK/%^2

    rows = [
        {
            "channel": "A1g,1", "modulus": "(c11+c12)/2", "strain_def": "eps_xx+eps_yy", "order": "1st (jump)",
            "static_value": f"{primary_static['dTc_deps_A1g1_mK_pct']:.0f} mK/%",
            "ultrasound_Mattoni_Table1": "1600 mK/%",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(dcA1_G/DC_T_G)*10:.0f} mK/% (iso) / {math.sqrt(dcA1_G/(ratio_ad_grun*DC_T_G))*10:.0f} mK/% (ad)",
            "ratio_RUS_over_static_slope": f"{(math.sqrt(dcA1_G/DC_T_G)*10)/primary_static['dTc_deps_A1g1_mK_pct']:.2f}x (iso), {(math.sqrt(dcA1_G/(ratio_ad_grun*DC_T_G))*10)/primary_static['dTc_deps_A1g1_mK_pct']:.2f}x (ad)",
            "ratio_RUS_over_static_dc": f"{(dcA1_G/1e6)/primary_static['dc_iso_MPa'][0]:.1f}x (iso), {(dcA1_G/1e6)/primary_static['dc_ad_grun_MPa'][0]:.1f}x (ad)",
            "resolution_status": "Explained by causal A1g anelastic/DW compliance at 2.5 MHz (Ghosh 2022 Im(dc)=18.1 MPa vs exc Re(dc)=9.8 MPa)"
        },
        {
            "channel": "A1g,2", "modulus": "c33", "strain_def": "eps_zz", "order": "1st (jump)",
            "static_value": f"{primary_static['dTc_deps_zz_mK_pct']:.0f} mK/%",
            "ultrasound_Mattoni_Table1": "1600 mK/%",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(dc33_G/DC_T_G)*10:.0f} mK/% (iso) / {math.sqrt(dc33_G/(ratio_ad_grun*DC_T_G))*10:.0f} mK/% (ad)",
            "ratio_RUS_over_static_slope": f"{(math.sqrt(dc33_G/DC_T_G)*10)/primary_static['dTc_deps_zz_mK_pct']:.2f}x (iso), {(math.sqrt(dc33_G/(ratio_ad_grun*DC_T_G))*10)/primary_static['dTc_deps_zz_mK_pct']:.2f}x (ad)",
            "ratio_RUS_over_static_dc": f"{(dc33_G/1e6)/primary_static['dc_iso_MPa'][1]:.1f}x (iso), {(dc33_G/1e6)/primary_static['dc_ad_grun_MPa'][1]:.1f}x (ad)",
            "resolution_status": "Explained by causal A1g anelastic/DW compliance at 2.5 MHz (Ghosh 2022 Im(dc)=10.2 MPa vs exc Re(dc)=9.4 MPa)"
        },
        {
            "channel": "A1g,3 / Bulk B", "modulus": "c13 / B", "strain_def": "p_hyd", "order": "1st (jump)",
            "static_value": "216 mK/GPa (Forsythe) / 204 (J24)",
            "ultrasound_Mattoni_Table1": "900 mK/GPa (Ghosh)",
            "ultrasound_corrected_Ghosh_dC": f"{dT_dP_RUS_G*1e3:.0f} mK/GPa (iso) / {dT_dP_RUS_ad*1e3:.0f} mK/GPa (ad)",
            "ratio_RUS_over_static_slope": f"{(dT_dP_RUS_G/0.216):.2f}x (iso), {(dT_dP_RUS_ad/0.216):.2f}x (ad)",
            "ratio_RUS_over_static_dc": f"{(dc13_G/1e6)/primary_static['dc_iso_MPa'][2]:.1f}x (c13 iso), {(dc13_G/1e6)/primary_static['dc_ad_grun_MPa'][2]:.1f}x (ad)",
            "resolution_status": "Same rank-1 A1g anelastic mode (Ghosh 2022 Im(dc13)=14.8 MPa; rank-1 det ratio 0.85 in eta, 1.19 in c)"
        },
        {
            "channel": "B1g", "modulus": "(c11-c12)/2", "strain_def": "eps_xx-eps_yy", "order": "2nd (slope break)",
            "static_value": f"+{Tpp_B1g_W_mean:.0f} +/- {Tpp_B1g_W_std:.0f} mK/%^2 (Watson); <90 quoted (Mattoni Fig 2f)",
            "ultrasound_Mattoni_Table1": "-7300 mK/%^2 (SIGN ERROR)",
            "ultrasound_corrected_Ghosh_dC": f"+{Tpp_B1g_G:.0f} +/- 570 mK/%^2",
            "ratio_RUS_over_static_slope": f"{Tpp_B1g_G/Tpp_B1g_W_mean:.2f}x vs Watson static",
            "ratio_RUS_over_static_dc": "1.08x (AGREES within 1 sigma!)",
            "resolution_status": "RESOLVED: Mattoni Table 1 sign flip + dC/T offset. Ghosh agrees with Watson static. Mattoni Fig 2f clash is static-vs-static (Taylor 1/2, range, eps_x'y'=-eps_B1g/2, 2K piezo calibration f~2.15 in Fig 3)"
        },
        {
            "channel": "B2g (Ghosh 2.5 MHz)", "modulus": "c66", "strain_def": "eps_xy = eps_6/2", "order": "1st (jump)",
            "static_value": "<6 mK/% (Mattoni), <26 mK/% (J24)",
            "ultrasound_Mattoni_Table1": "750 mK/% (chiral isotropic)",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(2*DC66_G/DC_T_G)*10:.0f} mK/% (chiral) / {2*math.sqrt(DC66_G/DC_T_G)*10:.0f} mK/% (nematic)",
            "ratio_RUS_over_static_slope": f">{(2*math.sqrt(DC66_G/DC_T_G)*10)/6.0:.0f}x (nematic) vs Mattoni",
            "ratio_RUS_over_static_dc": f">{DC66_G/(DC_T_G*0.30**2):.0f}x (nematic)",
            "resolution_status": "GENUINE VIOLATION of homogeneous equilibrium GL & passive linear relaxation (KK Pareto no-go)"
        },
        {
            "channel": "B2g (Benhabib 169 MHz)", "modulus": "c66", "strain_def": "eps_xy = eps_6/2", "order": "1st (jump)",
            "static_value": "<6 mK/% (Mattoni), <26 mK/% (J24)",
            "ultrasound_Mattoni_Table1": "70 mK/% (used dv/v as dc/c!)",
            "ultrasound_corrected_Ghosh_dC": f"{math.sqrt(2*DC66_B/DC_T_G)*10:.0f} mK/% (chiral) / {2*math.sqrt(DC66_B/DC_T_G)*10:.0f} mK/% (nematic)",
            "ratio_RUS_over_static_slope": f">{(2*math.sqrt(DC66_B/DC_T_G)*10)/6.0:.0f}x (nematic) vs Mattoni",
            "ratio_RUS_over_static_dc": f">{DC66_B/(DC_T_G*0.30**2):.0f}x (nematic)",
            "resolution_status": "GENUINE VIOLATION of homogeneous equilibrium GL & passive linear relaxation (factor-of-2 dv/v->dc/c fix worsens discrepancy)"
        },
        {
            "channel": "B2g (2nd order)", "modulus": "c66", "strain_def": "eps_xy = eps_6/2", "order": "2nd (slope break)",
            "static_value": "<60 mK/%^2 (raw) / <380 mK/%^2 (Taylor 1/2 + range 0.056%)",
            "ultrasound_Mattoni_Table1": "+280 mK/%^2 (SIGN & 4x ERROR)",
            "ultrasound_corrected_Ghosh_dC": "-1000 mK/%^2 in eps_xy (-250 in eps_6; noisy slope)",
            "ratio_RUS_over_static_slope": "Sign & Voigt factor 4 corrected",
            "ratio_RUS_over_static_dc": "Marginal SNR in Ghosh Fig 3c",
            "resolution_status": "Mattoni Table 1 dropped Voigt factor 4 (d^2 f_el/d eps_xy^2 = 4 c66) and flipped sign"
        },
        {
            "channel": "Eg", "modulus": "c44", "strain_def": "eps_zx = eps_5/2", "order": "1st (jump)",
            "static_value": "<6 mK/% (Mattoni)",
            "ultrasound_Mattoni_Table1": "no coupling",
            "ultrasound_corrected_Ghosh_dC": "0 (measured 2.2 +/- 4.6 ppm, null)",
            "ratio_RUS_over_static_slope": "Consistent null",
            "ratio_RUS_over_static_dc": "Consistent null",
            "resolution_status": "Consistent (symmetry-forbidden bilinear coupling)"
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
        "a1g_static": a1g_static,
        "thermal_expansion": th_exp,
        "adiabaticity_omega_over_omega_th": adiabaticity,
        "B1g_Watson_mean_mK_pct2": Tpp_B1g_W_mean,
        "B1g_Watson_std_mK_pct2": Tpp_B1g_W_std,
        "B1g_Ghosh_corrected_mK_pct2": float(Tpp_B1g_G),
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
    ])  # MPa (pure A1g jumps only)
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
# MODULE 3: A1g CAUSAL ANELASTIC / DOMAIN-WALL MODEL & KK QUADRATURE CONVERGENCE
# =============================================================================
def cole_cole_dc(w, dc0, tau, alpha):
    """Causal Cole-Cole anelastic compliance: dc(w) = -dc0 / (1 + (-i w tau)^alpha)."""
    return -dc0 / (1.0 + ((-1j * w * tau) ** alpha))


def kk_principal_value_re(w0, dc0, tau, alpha, n_grid, w_min=1e-2, w_max=1e16):
    """
    Numerically evaluate Re[dc(w0)] via exact subtracted Kramers-Kronig integral:
        Re[dc(w0)] = (2/pi) int_0^inf [w*Im(dc(w)) - w0*Im(dc(w0))] / (w^2 - w0^2) dw
    using log-spaced composite Simpson / trapezoidal rule (note: PV int_0^inf dw/(w^2-w0^2) = 0!).
    """
    u = np.linspace(math.log(w_min), math.log(w_max), n_grid)
    w = np.exp(u)
    im_w = np.imag(cole_cole_dc(w, dc0, tau, alpha))
    im_0 = float(np.imag(cole_cole_dc(w0, dc0, tau, alpha)))
    # Change variable dw = w du; integrand is (2/pi) * w * [w*im_w - w0*im_0] / (w^2 - w0^2)
    denom = w * w - w0 * w0
    # Smooth limit at w -> w0 via L'Hopital: d/dw [w*im_w] / (2*w0)
    near = np.abs(w - w0) / w0 < 1e-7
    integrand = np.zeros_like(w)
    integrand[~near] = (2.0 / math.pi) * w[~near] * (w[~near] * im_w[~near] - w0 * im_0) / denom[~near]
    if np.any(near):
        eps = 1e-6 * w0
        dim_dw = (np.imag(cole_cole_dc(w0 + eps, dc0, tau, alpha)) * (w0 + eps)
                  - np.imag(cole_cole_dc(w0 - eps, dc0, tau, alpha)) * (w0 - eps)) / (2.0 * eps)
        integrand[near] = (2.0 / math.pi) * (0.5 * dim_dw)
    return float(np.trapezoid(integrand, u))


def module3_a1g_anelastic_kk(dc_eq_ad_MPa):
    # Observed Ghosh 2021 real excess & Ghosh 2022 viscosity jumps (same crystal, f = 2.5 MHz)
    # Using exact adiabatic equilibrium Ehrenfest from module1 (r = -0.184 -> ratio_ad_grun = 0.765062 * isothermal)
    dc_tot = {"A1g1": C_A1g1 * 5.35e-5, "A1g2": C_33 * 3.79e-5, "A1g3": C_13 * 10.74e-5}
    dc_eq_ad = {
        "A1g1": dc_eq_ad_MPa[0] * 1e6,
        "A1g2": dc_eq_ad_MPa[1] * 1e6,
        "A1g3": dc_eq_ad_MPa[2] * 1e6,
    }
    d_eta_obs = {"A1g1": 1.15, "A1g2": 0.65, "A1g3": 0.94}  # Pa*s at T ~ 1.385 K (Ghosh 2022 Fig. 2a)

    # Rank-1 check in BOTH real excess and imaginary viscosity
    re_exc = {k: dc_tot[k] - dc_eq_ad[k] for k in dc_tot}
    rank1_re = (re_exc["A1g1"] * re_exc["A1g2"]) / (re_exc["A1g3"] ** 2)
    rank1_im = (d_eta_obs["A1g1"] * d_eta_obs["A1g2"]) / (d_eta_obs["A1g3"] ** 2)

    # Single-Debye effective parameters & 83 MHz freeze-out
    channel_params = {}
    for k in ["A1g1", "A1g2", "A1g3"]:
        im_dc = W_RUS * d_eta_obs[k]
        wtau = im_dc / re_exc[k]
        tau = wtau / W_RUS
        dc0 = re_exc[k] * (1.0 + wtau ** 2)
        supp_83 = (1.0 + (W_RUS * tau) ** 2) / (1.0 + (W_PE_11 * tau) ** 2)
        channel_params[k] = {
            "dc_tot_MPa": dc_tot[k] / 1e6,
            "dc_eq_ad_MPa": dc_eq_ad[k] / 1e6,
            "dc_exc_MPa": re_exc[k] / 1e6,
            "d_eta_Pa_s": d_eta_obs[k],
            "Im_dc_MPa": im_dc / 1e6,
            "omega_tau": wtau,
            "tau_ns": tau * 1e9,
            "dc0_anel_MPa": dc0 / 1e6,
            "freezeout_83MHz_factor": supp_83,
            "dc_anel_83MHz_MPa": (re_exc[k] * supp_83) / 1e6,
            "d_eta_83MHz_mP": d_eta_obs[k] * supp_83 * 1e4,
        }

    # Exact numerical KK quadrature convergence test (Debye alpha=1.0 AND Cole-Cole alpha=0.65)
    kk_conv = []
    for alpha in [1.0, 0.65]:
        tau_test = 100e-9
        dc0_test = 30.0e6
        exact_re = float(np.real(cole_cole_dc(W_RUS, dc0_test, tau_test, alpha)))
        # Note: Re[dc(w)] = -dc0 * ..., while KK of Im[dc] = +... gives +Re[-dc] = -Re[dc]! Check sign:
        # Since dc(w) is analytic in upper half-plane (pole at w = -i/tau) and vanishes as w->inf:
        # Re[dc(w0)] = +(2/pi) PV int_0^inf [w Im(dc(w)) / (w^2 - w0^2)] dw? Check:
        # For dc(w) = -dc0/(1 - i w tau) = -dc0*(1 + i w tau)/(1 + w^2 tau^2):
        # Im[dc(w)] = -dc0 * w tau / (1 + w^2 tau^2) < 0, and Re[dc(w)] < 0.
        # Standard KK for chi analytic in UHP: Re[chi(w0)] = +(2/pi) PV int w Im[chi(w)]/(w^2-w0^2) dw!
        for n_grid in [200, 800, 3200, 12800]:
            num_re = kk_principal_value_re(W_RUS, dc0_test, tau_test, alpha, n_grid)
            rel_err = abs(num_re - exact_re) / abs(exact_re)
            kk_conv.append({
                "alpha": alpha, "N_omega": n_grid,
                "exact_Re_dc_MPa": exact_re / 1e6, "KK_quad_Re_dc_MPa": num_re / 1e6,
                "rel_err": rel_err,
            })

    # Direct Kramers-Kronig inversion at T=1.385 K and T=1.300 K from Ghosh 2021 Fig 3b & Ghosh 2022 Fig 2a,
    # contrasted with bare (1-t)^1.5 scaling (which over-predicts low-T softening unless tau saturates!)
    # Total softening at T=1.385 K from Ghosh 2021 Table 2; at T=1.300 K from Fig 3b (9.62, 9.18, 8.75 MPa),
    # subtracting exact adiabatic equilibrium jump dc_eq_ad from module1.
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

    # Contrast with bare unsaturating (1-t)^1.5 model (shows why tau(T) MUST saturate below ~1.38 K!)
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

    save_csv("a1g_anelastic_kk.csv", list(t_rows[0].keys()), t_rows)
    return {
        "rank1_real_excess_ratio": float(rank1_re),
        "rank1_imag_viscosity_ratio": float(rank1_im),
        "channel_params": channel_params,
        "kk_quadrature_convergence": kk_conv,
    }


# =============================================================================
# MODULE 4: EXACT CAUSAL / KK NO-GO THEOREM & LP PARETO FRONTIER FOR c66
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


def module4_c66_kk_and_lk():
    # 4A. LP convergence test against closed-form analytical Pareto theorem
    conv_rows = []
    eta1_test = 0.02  # Ghosh 2022 Fig. 2b noise floor [Pa*s]
    tau_exact, eta2_exact, eta1_floor, eta1_uncon, eta2_global = exact_c66_pareto(
        eta1_test, W_RUS, W_PE_66, DC66_G, DC66_B
    )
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

    # 4B. Full Pareto frontier table (using N_tau = 32000)
    taus = np.logspace(-14, -2, 32000)
    K_re1 = np.append(1.0, 1.0 / (1.0 + (W_RUS * taus) ** 2))
    K_re2 = np.append(1.0, 1.0 / (1.0 + (W_PE_66 * taus) ** 2))
    K_im1 = np.append(0.0, (W_RUS * taus) / (1.0 + (W_RUS * taus) ** 2))
    K_im2 = np.append(0.0, (W_PE_66 * taus) / (1.0 + (W_PE_66 * taus) ** 2))
    w_30 = 2.0 * math.pi * 30.0e6
    K_im30 = np.append(0.0, (w_30 * taus) / (1.0 + (w_30 * taus) ** 2))

    pareto_rows = []
    v66 = math.sqrt(C_66_B / RHO)
    for eta1_lim in [0.005, 0.00715, 0.007161, 0.01, 0.015, 0.02, 0.03, 0.05, 0.0714, 0.10]:
        tau_s, eta2_ex, _, _, _ = exact_c66_pareto(eta1_lim, W_RUS, W_PE_66, DC66_G, DC66_B)
        r = linprog(c=K_im2, A_ub=[K_im1], b_ub=[W_RUS * eta1_lim],
                    A_eq=np.vstack([K_re1, K_re2]), b_eq=[DC66_G, DC66_B],
                    bounds=(0, None), method="highs")
        if not r.success or eta2_ex is None:
            pareto_rows.append({
                "eta1_max_Pa_s": eta1_lim, "feasible": False,
                "tau_opt_ns": "", "eta2_exact_mP": "", "eta2_LP_mP": "",
                "rel_err": "", "pct_of_Lupien_3.25mP": "",
                "alpha_169MHz_dB_m": "", "eta_30MHz_mP": "",
            })
        else:
            eta2_lp = float(r.fun / W_PE_66)
            eta30_lp = float((K_im30 @ r.x) / w_30)
            alpha_169_dB = 8.68589 * (W_PE_66 ** 2 * eta2_ex) / (2.0 * RHO * v66 ** 3)
            # Lupien et al. (2001) Fig. 2 bottom panel (T100, 169 MHz): peak ~3.25 mP at Tc onset (~1.45 K),
            # 2.91 mP at 2.0 K, dropping monotonically to 2.41 mP at 1.37 K.
            pareto_rows.append({
                "eta1_max_Pa_s": eta1_lim, "feasible": True,
                "tau_opt_ns": round(tau_s * 1e9, 3),
                "eta2_exact_mP": round(eta2_ex * 1e4, 5),
                "eta2_LP_mP": round(eta2_lp * 1e4, 5),
                "rel_err": f"{abs(eta2_lp - eta2_ex)/eta2_ex:.2e}",
                "pct_of_Lupien_3.25mP": round(100.0 * (eta2_ex * 1e4) / 3.25, 1),
                "alpha_169MHz_dB_m": round(alpha_169_dB, 2),
                "eta_30MHz_mP": round(eta30_lp * 1e4, 2),
            })
    save_csv("c66_kk_pareto.csv", list(pareto_rows[0].keys()), pareto_rows)

    # 4C. Critical Landau-Khalatnikov tau(T) = tau0 / (1 - T/Tc) vs Benhabib flat plateau
    tau_single = math.sqrt((DC66_G / DC66_B - 1.0) / (W_PE_66 ** 2 - (DC66_G / DC66_B) * W_RUS ** 2))
    dc66_0_single = DC66_G * (1.0 + (W_RUS * tau_single) ** 2)
    tau0_crit = tau_single * (1.0 - 1.30 / TC_G)  # calibrated to match 44.6x at T = 1.30 K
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

    # 4D. Kurihara (2026) [2607.01720] A2g/B1g multipole mode KK check
    # Fig. 1a/2a: alpha_T(Tc = 1.42 K) ~ 16,000 dB/m at f_K = 150 MHz; Fig. 3: tau(Tc) = 0.14 ns;
    # Fig. 2d inset: C_T^inf = 37.5 GPa (270 K), C_T^0 ~ 34.5 GPa (Tc) => C_T^inf - C_T^0 ~ 3.0 GPa.
    # Cross-check from Fig. 2c (0 T): alpha_T(Tc) ~ 9,000 dB/m at f_K = 121 MHz.
    f_K_150 = 150.0e6
    w_K_150 = 2.0 * math.pi * f_K_150
    tau_K = 0.14e-9
    v_inf_K = math.sqrt(3.75e10 / 5960.0)
    alpha_Np_150 = 16000.0 / 8.68589  # amplitude attenuation [Np/m] at 150 MHz
    dC_K_150 = alpha_Np_150 * 2.0 * 5960.0 * (v_inf_K ** 3) * (1.0 + (w_K_150 * tau_K) ** 2) / (w_K_150 ** 2 * tau_K)
    kurihara_shift_2p5 = dC_K_150 * (W_RUS * tau_K) ** 2 / (1.0 + (W_RUS * tau_K) ** 2)
    kurihara_shift_150 = dC_K_150 * (w_K_150 * tau_K) ** 2 / (1.0 + (w_K_150 * tau_K) ** 2)

    f_K_121 = 121.0e6
    w_K_121 = 2.0 * math.pi * f_K_121
    alpha_Np_121 = 9000.0 / 8.68589   # amplitude attenuation [Np/m] at 121 MHz (Fig. 2c, 0 T)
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
        "tau0_critical_LK_ns": float(tau0_crit * 1e9),
        "critical_LK_dv_at_0.04K_ppm": lk_rows[-1]["dv_over_v_169MHz_ppm"],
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
    # Static bounds on |dTc/d(eps_6)| [K per unit engineering strain eps_6 = 2*eps_xy]:
    #   Mattoni raw:       |dTc/d(eps_xy)| < 6 mK/% = 0.6 K => |dTc/d(eps_6)| < 0.30 K
    #   Mattoni cal (2.15x): |dTc/d(eps_xy)| < 12.9 mK/%     => |dTc/d(eps_6)| < 0.645 K
    #   Jerzembeck 2024:   |dTc/d(eps_6)| < 1.30 K (free-standing dumbbell, force-calibrated)
    bounds = {}
    for b_lbl, T1p_max in [("Mattoni_raw_0.30K", 0.30),
                           ("Mattoni_cal_f2.15_0.645K", 0.645),
                           ("Jerzembeck24_1.30K", 1.30)]:
        entry = {}
        for u_lbl, dc66 in [("Benhabib_169MHz_0.0257MPa", DC66_B),
                            ("Benhabib_201MHz_0.15MPa", DC66_B_201),
                            ("Ghosh_2.5MHz_1.146MPa", DC66_G)]:
            T_nem = math.sqrt(dc66 / DC_T_G)  # K in eps_6
            prod = dc66 / DC_T_G              # K^2 = |T1'| * |T2'| (upper bound <=1 for accidental d+ig!)
            T2p_min = prod / T1p_max          # K in eps_6
            dC2_dC1_max = T1p_max / T2p_min   # = T1p_max^2 / prod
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
# MODULE 6: B1g VAN HOVE TIGHT-BINDING CURVATURE & CONVERGENCE TABLE
# =============================================================================
def gamma_band_curv(Nk, e_A1g1, eta_t=5.0, eta_tp=5.0, t=100.0, tp=37.5, E_vHs0=14.0, T_smear=2.0):
    mu0 = 4.0 * tp - E_vHs0
    k = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    cx, cy = np.cos(kx), np.cos(ky)
    w_d = 0.25 * (cx - cy) ** 2

    # Reference filling at zero strain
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
    rows = []
    # k-mesh convergence at e_A1g1 = 0 and +0.30% (isotropic eta_tp = eta_t = 5.0)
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

    # Anisotropic hopping strain sensitivity eta_tp / eta_t in [0.5, 1.5] at converged Nk = 800
    for ratio_eta in [0.5, 0.8, 1.0, 1.2, 1.5]:
        c0, ev0 = gamma_band_curv(800, 0.0, eta_t=5.0, eta_tp=5.0 * ratio_eta)
        c3, ev3 = gamma_band_curv(800, 0.003, eta_t=5.0, eta_tp=5.0 * ratio_eta)
        rows.append({
            "sweep": "anisotropic_hopping", "Nk": 800, "eta_tp_over_eta_t": ratio_eta,
            "e_A1g1_pct": 0.30, "curv_at_0": round(c0, 3), "curv_at_prestrain": round(c3, 3),
            "ratio_prestrain_over_0": round(c3 / c0, 5),
            "E_vHs_0_meV": round(ev0, 3), "E_vHs_prestrain_meV": round(ev3, 3),
        })

    # Mattoni Fig. S4b 100%-transfer maximum biaxial sum: e_A1g1 = +0.31% + 0.12% = +0.43%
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

    # Mattoni Fig. 3 and Fig. 2f experimental calibration diagnostics
    a_V = 0.0025e-6  # K/V^2 (Mattoni Fig. S6c)
    k_eps = 4.5e-5   # %/V (Mattoni Fig. S5b)
    alpha_M = a_V / (k_eps ** 2)  # 1.235 K/%^2
    alpha_W = 6.473  # Watson 2018 mean K/%^2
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

    # Mattoni Fig. 2f raw vs corrected bounds (scatter +/- 0.9 mK, data span +/- 0.056%)
    dT_fig2f = 0.9  # mK
    eps_fig2f = 0.056  # %
    # Case I: x-axis is tensor shear eps_x'y'^110 = -eps_B1g / 2 => |eps_B1g| = 0.112%
    bound_case1_raw = 2.0 * dT_fig2f / ((2.0 * eps_fig2f) ** 2)  # 143.5 mK/%^2
    # Case II: x-axis already plotted as eps_B1g => |eps_B1g| = 0.056%
    bound_case2_raw = 2.0 * dT_fig2f / (eps_fig2f ** 2)          # 574.0 mK/%^2
    f_needed_case1 = math.sqrt(5693.0 / bound_case1_raw)
    f_needed_case2 = math.sqrt(5693.0 / bound_case2_raw)

    return {
        "k_mesh_rel_diff_800_vs_1600": abs(ref_curv[800][0] - ref_curv[1600][0]) / ref_curv[1600][0],
        "prestrain_ratio_iso_0.3pct": ref_curv[1600][1] / ref_curv[1600][0],
        "prestrain_ratio_iso_0.43pct": c43_iso / c0_43,
        "Mattoni_Fig3_alpha_K_pct2": round(alpha_M, 3),
        "Mattoni_Fig3_calibration_checks": cal_checks,
        "Mattoni_Fig2f_CaseI_raw_bound_mK_pct2": round(bound_case1_raw, 1),
        "Mattoni_Fig2f_CaseI_with_f2.13_mK_pct2": round(bound_case1_raw * 2.13 ** 2, 1),
        "Mattoni_Fig2f_CaseII_raw_bound_mK_pct2": round(bound_case2_raw, 1),
        "Mattoni_Fig2f_CaseII_with_f2.13_mK_pct2": round(bound_case2_raw * 2.13 ** 2, 1),
        "f_needed_CaseI_to_hide_Watson": round(f_needed_case1, 2),
        "f_needed_CaseII_to_hide_Watson": round(f_needed_case2, 2),
    }


def main():
    m1 = module1_thermodynamic_audit()
    dc_eq_ad_primary = m1["a1g_static"]["Forsythe(-216)+Jerzembeck22(+76)"]["dc_ad_grun_MPa"]
    summary = {
        "module1_thermodynamic_audit": m1,
        "module2_alignment_leakage": module2_alignment_leakage(),
        "module3_a1g_anelastic_kk": module3_a1g_anelastic_kk(dc_eq_ad_primary),
        "module4_c66_kk_and_lk": module4_c66_kk_and_lk(),
        "module5_gl_b2g_bounds": module5_gl_b2g_bounds(),
        "module6_b1g_vhs_and_mattoni_audit": module6_b1g_vhs_and_mattoni_audit(),
    }
    out_json = os.path.join(OUT_DIR, "summary_results.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)

    print("Wrote all CSV/JSON outputs to", OUT_DIR)
    print(json.dumps({
        "B1g_Ghosh_vs_Watson_ratio": round(
            summary["module1_thermodynamic_audit"]["B1g_Ghosh_corrected_mK_pct2"]
            / summary["module1_thermodynamic_audit"]["B1g_Watson_mean_mK_pct2"], 3),
        "A1g_rank1_real_vs_imag": (
            round(summary["module3_a1g_anelastic_kk"]["rank1_real_excess_ratio"], 3),
            round(summary["module3_a1g_anelastic_kk"]["rank1_imag_viscosity_ratio"], 3)),
        "A1g_KK_max_rel_err_N12800": max(
            r["rel_err"] for r in summary["module3_a1g_anelastic_kk"]["kk_quadrature_convergence"] if r["N_omega"] == 12800),
        "c66_KK_global_min_mP": round(summary["module4_c66_kk_and_lk"]["eta2_global_min_mP"], 4),
        "c66_KK_constrained_0.02Pas_mP": round(summary["module4_c66_kk_and_lk"]["eta2_min_at_eta1_0.02_mP"], 4),
        "c66_LP_err_N32000": summary["module4_c66_kk_and_lk"]["lp_convergence"][-1]["rel_err_constrained"],
        "B1g_vHs_kmesh_err_800_vs_1600": summary["module6_b1g_vhs_and_mattoni_audit"]["k_mesh_rel_diff_800_vs_1600"],
    }, indent=2))


if __name__ == "__main__":
    main()
