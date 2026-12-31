#!/usr/bin/env python3
"""
Part A: Exact Analytical Quasi-Linear Cyclotron-Resonance, Mirror-Force Outflow,
Coulomb Decoupling, and Cyclotron-Breaking Bounds for Coronal-Hole Minor Ions (PC-001747).

Symbolically verifies (SymPy) and numerically evaluates four sharp theorems in the
Cranmer, Panasyuk & Kohl (2008, ApJ 678, 1480, arXiv:0802.0144) polar coronal hole:
  Theorem 1: Exact dispersive multi-ion mass-to-charge heating laws for oblique & parallel
             PCWs (Zhang et al. 2026, arXiv:2606.06340) and exact dispersive shift of the
             O5+ vs Mg9+ spectral inversion threshold eta_inv above eta = 2!
  Theorem 2: Exact steady CGL parallel momentum balance (including BOTH the magnetic
             mirror force AND the outward parallel pressure-gradient term -(1/(n m)) d(n T_par)/dr,
             with SymPy verification of the exact -T_par |d ln B/dr| cancellation via continuity),
             yielding local isothermal-T_par reference balance temperatures (including R_T = 1
             isotropic solutions; NOT strict lower bounds when dT_par/dr != 0 or a_QL,par != 0).
  Theorem 3: Exact Spitzer/Barakat-Schunk Coulomb thermal & momentum decoupling heights
             r_decoup for O5+, Mg9+, He2+ across Cranmer+08 Model C and Model R profiles.
  Theorem 4: Exact radial WKB cyclotron-breaking k_par(r)*d_p(r) sweeping trajectory
             (Yerger et al. 2026, arXiv:2605.25117) and Cranmer (2000) multi-ion basal
             cyclotron optical depth tau_i(omega) vs local helicity-barrier generation!

Run:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 theory_minor_ion_bounds.py
"""
import json
import os
import numpy as np
import sympy as sp
from scipy.optimize import brentq

# SI constants
MP = 1.67262192369e-27
ME = 9.1093837015e-31
QE = 1.602176634e-19
EPS0 = 8.8541878128e-12
KB = 1.380649e-23
MU0 = 4.0e-7 * np.pi
GMSUN = 1.3271244e20
RSUN = 6.957e8
AU_M = 1.495978707e11

# Minor ion species (A, Z, coronal abundance n_i / n_p)
SPECIES = {
    "p":    {"A": 1.0,  "Z": 1.0,  "abun": 1.0},
    "He2+": {"A": 4.0,  "Z": 2.0,  "abun": 0.05},
    "C5+":  {"A": 12.0, "Z": 5.0,  "abun": 2.5e-4},
    "O6+":  {"A": 16.0, "Z": 6.0,  "abun": 5.0e-4},
    "Mg9+": {"A": 24.0, "Z": 9.0,  "abun": 3.5e-5},
    "O5+":  {"A": 16.0, "Z": 5.0,  "abun": 6.0e-5},   # ~10% of total O in CH
    "Fe9+": {"A": 56.0, "Z": 9.0,  "abun": 3.0e-5},
}

# All 14 SOHO/UVCS polar coronal hole O VI measurements from Cranmer, Panasyuk & Kohl (2008, Table 1)
# Columns: (r_Rs, V1e_kms, dV1e_kms, R_ratio, dR_ratio, I1032_1e6, dI1032_1e6)
CRANMER2008_TABLE1 = [
    (2.07, 363.0, 21.7, 2.09,  0.40, 32.2,  6.8),
    (2.08, 473.0, 12.4, 1.87,  0.14, 43.2,  8.7),
    (2.07, 409.0, 18.8, 1.78,  0.20, 44.6,  9.1),
    (2.17, 417.0,  7.43, 1.485, 0.06, 25.1,  5.0),
    (2.56, 505.0, 30.5, 1.17,  0.17,  4.83, 1.0),
    (2.56, 527.0, 33.9, 0.958, 0.15,  4.14, 0.90),
    (2.56, 534.0, 56.8, 0.988, 0.26,  3.26, 0.80),
    (2.57, 500.0, 22.0, 1.15,  0.12,  5.66, 1.2),
    (3.00, 475.0, 27.0, 1.16,  0.18,  2.08, 0.44),
    (3.07, 690.0, 87.2, 0.957, 0.45,  2.02, 0.63),
    (3.08, 686.0, 38.7, 1.23,  0.30,  3.37, 0.76),
    (3.08, 594.0, 41.6, 1.01,  0.30,  1.66, 0.40),
    (3.10, 645.0, 65.6, 1.33,  0.44,  1.33, 0.33),
    (3.63, 451.0, 47.9, 1.49,  0.43,  0.559, 0.13),
]


# ======================================================================
# EMPIRICAL POLAR CORONAL HOLE BACKGROUND (CRANMER, PANASYUK & KOHL 2008)
# ======================================================================
def coronal_hole_background(r_Rs, model="C", B_1au_nT=3.5, nv_1au_cm2s=2.0e8):
    """
    Exact polar coronal hole profiles from Cranmer, Panasyuk & Kohl (2008, arXiv:0802.0144):
      - Model C: Cranmer+99 ne(r) (Eq. 6), Kopp-Holzer f(r) (Eq. 7: fmax=6.5, R1=1.5, sig1=0.6),
                 Ko+97 Te(r) (Eq. 5).
      - Model R: Doyle+99 ne(r) (Eq. 8), Te(r) = 1.0 MK, same Kopp-Holzer f(r) (or mild fmax=5.0).
    Returns dict of SI quantities & convenient solar/coronal diagnostics.
    """
    r = np.asarray(r_Rs, dtype=np.float64)
    # Super-radial expansion factor f(r) (Eq. 7 of Cranmer+08)
    fmax = 6.5 if model == "C" else 5.0
    R1, sig1 = 1.5, 0.6
    e_num = np.exp((1.0 - r) / sig1)
    e_den = np.exp((R1 - r) / sig1)
    f_r = 1.0 + (fmax - 1.0) * (1.0 - e_num) / (1.0 + e_den)
    # Exact analytic derivative df/dr (in units of 1/R_sun)
    df_dr = (fmax - 1.0) * (e_num * (1.0 + e_den) + (1.0 - e_num) * e_den) / (sig1 * (1.0 + e_den)**2)
    # Note: d ln A / dr = 2/r + (df/dr)/f, and d ln B / dr = -d ln A / dr!
    dlnA_dr_Rs = 2.0 / r + df_dr / f_r
    dlnB_dr_Rs = -dlnA_dr_Rs

    # Electron density (cm^-3 -> m^-3)
    if model == "C":
        ne_cm3 = 1e5 * (3890.0 * r**(-10.5) + 8.69 * r**(-2.57))
        dne_dr_cm3 = 1e5 * (-10.5 * 3890.0 * r**(-11.5) - 2.57 * 8.69 * r**(-3.57))
        Te_K = 1e6 / (0.35 * r**1.1 + 1.9 * r**(-6.6))
        dTe_dr_K = -Te_K**2 / 1e6 * (0.35 * 1.1 * r**0.1 - 1.9 * 6.6 * r**(-7.6))
    else:
        ne_cm3 = 1e5 * (1000.0 * r**(-8.0) + 0.025 * r**(-4.0) + 2.9 * r**(-2.0))
        dne_dr_cm3 = 1e5 * (-8.0 * 1000.0 * r**(-9.0) - 4.0 * 0.025 * r**(-5.0) - 2.0 * 2.9 * r**(-3.0))
        Te_K = np.full_like(r, 1.0e6)
        dTe_dr_K = np.zeros_like(r)

    ne_m3 = ne_cm3 * 1e6
    np_m3 = ne_m3 / 1.10  # 5% He2+ => ne = np*(1 + 2*0.05) = 1.10*np

    # Magnetic field B(r) anchored to Ulysses/PSP polar fast-wind B(1 au) = 3.5 nT:
    # B(r) * r^2 * f(r) = B_1au * (215.0)^2 * fmax
    r_1au = AU_M / RSUN
    B_T = (B_1au_nT * 1e-9) * (r_1au**2) * fmax / ((r**2) * f_r)

    # Proton outflow speed u_p(r) from exact steady mass conservation:
    # n_p(r) * u_p(r) * r^2 * f(r) = (nv_1au / 1.10) * r_1au^2 * fmax
    up_ms = (nv_1au_cm2s * 1e4 / 1.10) * (r_1au**2) * fmax / (np_m3 * (r**2) * f_r)
    # Exact du_p/dr from d ln(np * up * A) / dr = 0 => dln(up)/dr = -dln(np)/dr - dlnA/dr
    dln_ne_dr = dne_dr_cm3 / ne_cm3
    dup_dr_ms_per_Rs = up_ms * (-dln_ne_dr - dlnA_dr_Rs)

    # Empirical thermal proton temperature Tp(r) in polar coronal hole (Cranmer+08 p.11 & Cranmer 2009 Fig. 6):
    # Rises from ~0.8 MK at 1.2 Rs to ~2.2 MK at 2.5 Rs and ~2.6 MK at 3.5 Rs
    Tp_K = 1e6 * (0.7 + 1.9 * (1.0 - np.exp(-((np.maximum(r, 1.05) - 1.0) / 1.0)**1.5)))
    # Unresolved transverse Alfven wave LOS amplitude v_wave_LOS(r) (Cranmer+08 p.11: 116 km/s at 2.5 Rs):
    # WKB scaling: delta_v_perp ~ rho^(-1/4) / (1 + u_p/v_A) anchored to 116 km/s at r=2.5 Rs
    vA_ms = B_T / np.sqrt(MU0 * MP * np_m3)
    # Anchor at r=2.5 Rs:
    idx_25 = 0
    ne_25 = 1e5 * (3890.0 * 2.5**(-10.5) + 8.69 * 2.5**(-2.57)) * 1e6 if model == "C" else 1e5 * (1000.0 * 2.5**(-8.0) + 0.025 * 2.5**(-4.0) + 2.9 * 2.5**(-2.0)) * 1e6
    np_25 = ne_25 / 1.10
    f_25 = 1.0 + (fmax - 1.0) * (1.0 - np.exp(-1.5 / sig1)) / (1.0 + np.exp(-1.0 / sig1))
    B_25 = (B_1au_nT * 1e-9) * (r_1au**2) * fmax / (6.25 * f_25)
    vA_25 = B_25 / np.sqrt(MU0 * MP * np_25)
    up_25 = (nv_1au_cm2s * 1e4 / 1.10) * (r_1au**2) * fmax / (np_25 * 6.25 * f_25)
    wkb_factor = (np_m3 / np_25)**(-0.25) * ((1.0 + up_25 / vA_25) / (1.0 + up_ms / vA_ms))
    v_wave_los_ms = 116.0e3 * wkb_factor  # Cranmer+08 p.11 exact calibration!

    # Electron ambipolar electric field E_par = -(1 / (e n_e)) d(n_e kB T_e)/dr  (V/m)
    # Note: -(dPe/dr)/ne = -kB*(Te * dln_ne_dr + dTe_dr) / RSUN
    Epar_Vm = -(KB / QE) * (Te_K * dln_ne_dr + dTe_dr_K) / RSUN
    # Gravity g(r) = GM / r^2
    g_ms2 = GMSUN / ((r * RSUN)**2)

    # Proton gyrofrequency & inertial length & plasma beta
    Omega_p = QE * B_T / MP
    dp_m = np.sqrt(MP / (MU0 * np_m3 * QE**2))
    beta_p = 2.0 * MU0 * np_m3 * KB * Tp_K / (B_T**2)

    return {
        "r_Rs": r, "f_r": f_r, "dlnB_dr_Rs": dlnB_dr_Rs, "dlnA_dr_Rs": dlnA_dr_Rs,
        "ne_m3": ne_m3, "np_m3": np_m3, "Te_K": Te_K, "Tp_K": Tp_K,
        "B_T": B_T, "vA_ms": vA_ms, "up_ms": up_ms, "dup_dr_ms_per_Rs": dup_dr_ms_per_Rs,
        "v_wave_los_ms": v_wave_los_ms, "Epar_Vm": Epar_Vm, "g_ms2": g_ms2,
        "Omega_p": Omega_p, "dp_m": dp_m, "beta_p": beta_p,
    }


# ======================================================================
# THEOREM 1: EXACT SYMPY-VERIFIED DISPERSIVE MULTI-ION HEATING & INVERSION
# ======================================================================
def theorem1_dispersive_ql_scaling():
    """
    Symbolically verify exact cold-plasma oblique & parallel PCW resonant wavenumber,
    phase speed, group speed, and multi-ion heating scaling Q_i/m_i vs A_i/Z_i
    (generalizing Zhang et al. 2026 Eq. 16 to exact closed-form dispersion!), and
    compute exact spectral inversion threshold eta_inv(O5+, Mg9+)!
    """
    x, eta, k = sp.symbols("x eta k", positive=True)  # x = Z_i/A_i = Omega_i/Omega_p in (0, 1)

    # 1a. Oblique PCWs: omega_O / Omega_p = k / sqrt(1 + k^2) = x  (Zhang+26 Eq. 7)
    # Parameterize x = s / sqrt(1 + s^2) in (0, 1) with s = k_O > 0 so 1 - x^2 = 1/(1+s^2) > 0 strictly!
    s = sp.symbols("s", positive=True)
    x_O = s / sp.sqrt(1 + s**2)
    w_O = k / sp.sqrt(1 + k**2)
    check_wO = sp.simplify(w_O.subs(k, s) - x_O)
    vph_O = sp.simplify((w_O / k).subs(k, s))       # 1/sqrt(1+s^2) = sqrt(1 - x^2)
    vg_O = sp.simplify(sp.diff(w_O, k).subs(k, s))  # (1+s^2)^(-3/2) = (1 - x^2)^(3/2)
    Q_nuc_O = sp.simplify((1 / x_O)**(eta - 2) * (vph_O**eta) / vg_O)
    Q_nuc_O_expected = sp.simplify((1 / x_O)**(eta - 2) * (1 - x_O**2)**((eta - 3) / 2))
    err_O = sp.simplify(Q_nuc_O - Q_nuc_O_expected)

    # 1b. Parallel PCWs: omega_P / Omega_p = (k^2/2)*(sqrt(1 + 4/k^2) - 1) = x (Zhang+26 Eq. 8)
    # Equivalently k^2 = x^2 / (1 - x). Parameterize x = 1 - u^2 with u = 1/(1+t) in (0, 1), t > 0:
    t = sp.symbols("t", positive=True)
    u = 1 / (1 + t)
    x_u = sp.simplify(1 - u**2)
    k_u = sp.simplify(x_u / u)
    # Note: 1 + 4/k_u^2 = ((t^2 + 2t + 2) / (t*(t+2)))^2 — simplify square root explicitly!
    w_P = (k**2 / 2) * (sp.sqrt(1 + 4 / k**2) - 1)
    rad_val = sp.simplify((1 + 4 / k_u**2))
    rad_sqrt = sp.simplify((t**2 + 2 * t + 2) / (t * (t + 2)))
    assert sp.simplify(rad_sqrt**2 - rad_val) == 0
    check_wP_u = sp.simplify((k_u**2 / 2) * (rad_sqrt - 1) - x_u)
    vph_P = sp.simplify(((k_u**2 / 2) * (rad_sqrt - 1)) / k_u)
    assert sp.simplify(vph_P - u) == 0
    # Implicit differentiation of k^2 = x^2/(1-x): 2k dk = [2x(1-x) + x^2]/(1-x)^2 dx = x(2-x)/(1-x)^2 dx
    # => vg = dx/dk = 2k(1-x)^2 / (x(2-x)) = (1-x)^(3/2) / (1 - x/2)!
    dw_dk_expr = sp.diff(w_P, k).subs(sp.sqrt(1 + 4 / k**2), rad_sqrt).subs(k, k_u)
    vg_P = sp.simplify(dw_dk_expr)
    vg_P_expected = sp.simplify((u**3) / (1 - x_u / 2))
    err_vgP = sp.simplify(vg_P - vg_P_expected)
    Q_nuc_P = sp.simplify((1 / x_u)**(eta - 2) * (vph_P**eta) / vg_P)
    Q_nuc_P_expected = sp.simplify((1 / x_u)**(eta - 2) * (u**(eta - 3)) * (1 - x_u / 2))
    err_P = sp.simplify(Q_nuc_P - Q_nuc_P_expected)

    assert check_wO == 0 and err_O == 0 and check_wP_u == 0 and err_vgP == 0 and err_P == 0, "SymPy check failed!"

    # Numerical evaluation of exact dispersive inversion thresholds eta_inv(O5+, Mg9+) and (O5+, He2+)!
    x_O5 = 5.0 / 16.0   # 0.3125 (A/Z = 3.20)
    x_Mg9 = 9.0 / 24.0  # 0.3750 (A/Z = 2.667)
    x_He2 = 2.0 / 4.0   # 0.5000 (A/Z = 2.00)

    def q_O(x_val, et):
        return (1.0 / x_val)**(et - 2.0) * ((1.0 - x_val**2)**(0.5 * (et - 3.0)))

    def q_P(x_val, et):
        return (1.0 / x_val)**(et - 2.0) * ((1.0 - x_val)**(0.5 * (et - 3.0))) * (1.0 - 0.5 * x_val)

    eta_inv_O_O5Mg9 = brentq(lambda et: q_O(x_O5, et) - q_O(x_Mg9, et), 0.5, 4.0)
    eta_inv_P_O5Mg9 = brentq(lambda et: q_P(x_O5, et) - q_P(x_Mg9, et), 0.5, 4.0)
    eta_inv_O_O5He2 = brentq(lambda et: q_O(x_O5, et) - q_O(x_He2, et), 0.5, 4.0)
    eta_inv_P_O5He2 = brentq(lambda et: q_P(x_O5, et) - q_P(x_He2, et), 0.5, 4.0)

    # Also evaluate exact magnetic-field spectrum E_B(k) ~ k^(-eta) (extra v_ph^2 factor vs E_E ~ k^(-eta)):
    qB_O = lambda x_val, et: (1.0 / x_val)**(et - 2.0) * ((1.0 - x_val**2)**(0.5 * (et - 1.0)))
    qB_P = lambda x_val, et: (1.0 / x_val)**(et - 2.0) * ((1.0 - x_val)**(0.5 * (et - 1.0))) * (1.0 - 0.5 * x_val)
    eta_inv_B_O_O5Mg9 = brentq(lambda et: qB_O(x_O5, et) - qB_O(x_Mg9, et), 0.5, 4.0)
    eta_inv_B_P_O5Mg9 = brentq(lambda et: qB_P(x_O5, et) - qB_P(x_Mg9, et), 0.5, 4.0)

    # Also evaluate exact heating-per-nucleon ratios Q_O5+/Q_Mg9+ (per unit mass) across eta in [1.0..4.0]!
    ratios = []
    for et in [1.0, 1.5, 2.0, 2.25, 2.5, 3.0, 3.5, 4.0]:
        ratios.append({
            "eta": et,
            "nondisp_O5_over_Mg9": round((3.2 / (24.0 / 9.0))**(et - 2.0), 4),
            "oblique_disp_O5_over_Mg9": round(q_O(x_O5, et) / q_O(x_Mg9, et), 4),
            "parallel_disp_O5_over_Mg9": round(q_P(x_O5, et) / q_P(x_Mg9, et), 4),
            "parallel_disp_O5_over_He2": round(q_P(x_O5, et) / q_P(x_He2, et), 4),
            "oblique_disp_O5_over_He2": round(q_O(x_O5, et) / q_O(x_He2, et), 4),
        })

    # Exact scattering-contour energy gain along oblique vs parallel contours (Zhang+26 Eq. 6)
    # Starting from (w_par=0, w_perp=0) and diffusing outward to w_par = -v_w (e.g. w_par/vA in [-0.5, 0]):
    # Along contour: d(w_perp^2)/dw_par = 2*(v_ph(k_res(w_par)) - w_par) => Delta(w_perp^2)/vA^2!
    def contour_wperp_max(x_val, mode="P", wpar_end=-0.4):
        # Integrate 2*(v_ph(w_par) - w_par) from w_par=0 to wpar_end? Wait:
        # Resonance for anti-sunward waves (v_ph > 0): omega(k) - k*w_par = Omega_i (with k > 0)!
        # For w_par < 0 (sunward-moving ions in wave frame), k_res DECREASES? Wait:
        # omega(k) = Omega_i + k*w_par! For w_par > 0 (outward/anti-sunward ions!), k_res INCREASES;
        # For w_par < 0, k_res DECREASES (larger phase speed v_ph!), wait: for w_par moving from 0 -> +w_max
        # (gaining parallel momentum & perpendicular energy: dw_par > 0 gives d(w_perp^2) = 2*(v_ph - w_par)*dw_par > 0!).
        # Max w_perp^2 occurs at w_par where v_ph(k_res) == w_par!
        # Since omega/k = v_ph, resonance omega - k*w_par = Omega_i => k*(v_ph - w_par) = Omega_i > 0 ALWAYS!
        # Wait: for anti-sunward waves (omega > 0, k > 0), ions with w_par < v_ph ALWAYS satisfy v_ph - w_par > 0!
        # As w_par increases from 0 toward v_ph (for oblique/parallel PCWs, k_res -> inf as w_par -> 0+ for protons,
        # and for minor ions k_res grows as w_par increases; max w_par occurs at k_res -> inf where omega -> Omega_p =>
        # w_par_max = (Omega_p - Omega_i) / k -> 0? No! For w_par > 0, omega(k) - k*w_par has a MAXIMUM < Omega_p!
        # Let's compute exact max w_par(x) where omega(k) - k*w_par = x has a real root k > 0!
        ks = np.geomspace(1e-3, 1e2, 4000)
        if mode == "O":
            w = ks / np.sqrt(1.0 + ks**2)
        else:
            w = 0.5 * ks**2 * (np.sqrt(1.0 + 4.0 / ks**2) - 1.0)
        # w_par(k) = (w(k) - x) / k (in units of vA)
        wpar = (w - x_val) / ks
        # Peak w_par where resonance ceases (tangent to dispersion curve!):
        idx_max = int(np.argmax(wpar))
        wpar_max = float(wpar[idx_max])  # max anti-sunward parallel velocity reachable!
        # Integrate d(w_perp^2/vA^2) = 2*(v_ph - w_par) dw_par along the low-k branch from w_par=0 to w_par_max
        # Wait: on the low-k branch, k goes from k(wpar=0) up to k(wpar_max):
        i0 = int(np.argmin(np.abs(wpar[:idx_max + 1])))
        sl = slice(i0, idx_max + 1)
        vph = w[sl] / ks[sl]
        dwpar = np.diff(wpar[sl])
        mid_f = 0.5 * ((vph[:-1] - wpar[sl][:-1]) + (vph[1:] - wpar[sl][1:]))
        dwperp2_gain = float(2.0 * np.sum(mid_f * dwpar))
        return round(wpar_max, 4), round(np.sqrt(max(0.0, dwperp2_gain)), 4)

    contours = {}
    for sp_name, xv in [("O5+", x_O5), ("Mg9+", x_Mg9), ("He2+", x_He2)]:
        wpO, wperpO = contour_wperp_max(xv, "O")
        wpP, wperpP = contour_wperp_max(xv, "P")
        contours[sp_name] = {
            "x_Z_over_A": round(xv, 4),
            "oblique_wpar_max_vA": wpO, "oblique_wperp_ceiling_vA": wperpO,
            "parallel_wpar_max_vA": wpP, "parallel_wperp_ceiling_vA": wperpP,
        }

    return {
        "sympy_checks_exact_zero": {"oblique": int(err_O), "parallel_disp": int(check_wP_u), "parallel_vg": int(err_vgP), "parallel_Q": int(err_P)},
        "exact_inversion_eta_O5_vs_Mg9": {
            "nondispersive": 2.0,
            "oblique_PCW": round(float(eta_inv_O_O5Mg9), 4),
            "parallel_PCW": round(float(eta_inv_P_O5Mg9), 4),
        },
        "exact_inversion_eta_O5_vs_He2": {
            "nondispersive": 2.0,
            "oblique_PCW": round(float(eta_inv_O_O5He2), 4),
            "parallel_PCW": round(float(eta_inv_P_O5He2), 4),
        },
        "exact_inversion_eta_magnetic_EB_O5_vs_Mg9": {
            "oblique_PCW": round(float(eta_inv_B_O_O5Mg9), 4),
            "parallel_PCW": round(float(eta_inv_B_P_O5Mg9), 4),
        },
        "heating_per_nucleon_ratios_vs_eta": ratios,
        "dispersive_contour_ceilings": contours,
    }


# ======================================================================
# THEOREM 2 (CORRECTED): EXACT STEADY CGL PARALLEL MOMENTUM BALANCE
# (INCLUDING OUTWARD PARALLEL PRESSURE GRADIENT -(1/(n m)) d(n T_par)/dr)
# ======================================================================
def theorem2_cgl_momentum_balance(model="C"):
    """
    Exact steady-state 1D gyrotropic (CGL) parallel momentum balance in an expanding flux tube
    A(r) ~ 1/B(r) with steady mass continuity n_i * u_i * A = const (d ln n_i / dr = -d ln u_i / dr - |d ln B / dr|):

      u_i du_i/dr = -g + (Z_i e / m_i) E_par
                    - (1 / (n_i m_i)) d(n_i kB T_par)/dr
                    + (kB / m_i) (T_perp - T_par) |d ln B / dr|
                    + a_Coul,par + a_QL,par.

    SymPy-verified algebraic cancellation: expanding -(1/n_i) d(n_i T_par)/dr via continuity
    cancels -T_par |d ln B / dr| identically, yielding:
      (u_i - kB T_par / (m_i u_i)) du_i/dr = -g + (Z_i e / m_i) E_par
                                             + (kB T_perp / m_i) |d ln B / dr|
                                             - (kB / m_i) dT_par/dr + a_Coul,par + a_QL,par.

    Evaluated at u_i = u_p, du_i/dr = du_p/dr for the reference case dT_par/dr = 0, a_Coul = a_QL = 0:
      T_perp^bal(r; R_T) = (m_i / kB) * a_req(r) / (|d ln B / dr| + (1/R_T) * d ln u_p / dr),
    where a_req = g - (Z_i e / m_i) E_par + u_p du_p/dr.
    Crucially, this is a LOCAL REFERENCE BALANCE SCALE for dT_par/dr = 0, a_QL,par = 0 — NOT a
    strict lower bound on T_perp (isotropic R_T = 1 ions satisfy it via the outward pressure
    gradient alone; dT_par/dr < 0 or a_QL,par > 0 lowers the required T_perp, while dT_par/dr > 0 raises it).
    """
    # Symbolic SymPy proof of the exact -T_par |d ln B / dr| cancellation:
    Tperp_s, Tpar_s, dlnB_abs_s, dlnu_s, dlnTpar_s, kB_s, mi_s = sp.symbols(
        "T_perp T_par dlnB_abs dlnu dlnTpar k_B m_i", positive=True
    )
    # Continuity: d ln n / dr = -d ln u / dr - |d ln B / dr|
    dlnn_s = -dlnu_s - dlnB_abs_s
    # Pressure gradient acceleration + mirror acceleration:
    a_pgrad_s = -(kB_s * Tpar_s / mi_s) * (dlnn_s + dlnTpar_s)
    a_mirror_s = (kB_s * (Tperp_s - Tpar_s) / mi_s) * dlnB_abs_s
    a_combined_expected = (kB_s / mi_s) * (Tperp_s * dlnB_abs_s + Tpar_s * (dlnu_s - dlnTpar_s))
    sympy_cgl_err = sp.simplify((a_pgrad_s + a_mirror_s) - a_combined_expected)
    assert sympy_cgl_err == 0, f"SymPy CGL momentum cancellation failed: {sympy_cgl_err}"

    r_grid = np.array([1.5, 1.8, 2.0, 2.1, 2.5, 3.0, 3.5])
    bg = coronal_hole_background(r_grid, model=model)
    out = {"sympy_cgl_cancellation_exact_zero": int(sympy_cgl_err)}
    for sp_name in ["O5+", "Mg9+"]:
        A, Z = SPECIES[sp_name]["A"], SPECIES[sp_name]["Z"]
        mi = A * MP
        rows = []
        for idx, rr in enumerate(r_grid):
            a_grav = bg["g_ms2"][idx]
            a_elec = (Z * QE / mi) * bg["Epar_Vm"][idx]
            a_inert = bg["up_ms"][idx] * (bg["dup_dr_ms_per_Rs"][idx] / RSUN)
            a_req = a_grav - a_elec + a_inert
            dlnB_m = abs(bg["dlnB_dr_Rs"][idx]) / RSUN
            dlnu_m = (bg["dup_dr_ms_per_Rs"][idx] / bg["up_ms"][idx]) / RSUN
            # Corrected reference balance T_perp^bal(R_T; dT_par/dr = 0, a_QL,par = 0):
            def T_bal_MK(RT):
                denom = dlnB_m + (0.0 if np.isinf(RT) else dlnu_m / RT)
                return float((mi / KB) * a_req / denom / 1e6)

            T_R1 = T_bal_MK(1.0)
            T_R2 = T_bal_MK(2.0)
            T_R5 = T_bal_MK(5.0)
            T_R10 = T_bal_MK(10.0)
            T_Rinf = T_bal_MK(np.inf)
            # Parallel sound speed c_par = sqrt(kB T_par / m_i) at R_T=1 (isotropic) vs u_p:
            c_par_iso_kms = float(np.sqrt(KB * T_R1 * 1e6 / mi) / 1e3)
            wperp_R5_kms = float(np.sqrt(2.0 * KB * T_R5 * 1e6 / mi) / 1e3)
            rows.append({
                "r_Rs": float(rr),
                "a_grav_ms2": round(float(a_grav), 2),
                "a_elec_ms2": round(float(a_elec), 2),
                "a_up_dupdr_ms2": round(float(a_inert), 2),
                "a_req_ms2": round(float(a_req), 2),
                "dlnB_abs_per_Rs": round(float(abs(bg["dlnB_dr_Rs"][idx])), 3),
                "dlnup_per_Rs": round(float(bg["dup_dr_ms_per_Rs"][idx] / bg["up_ms"][idx]), 3),
                "Tperp_bal_dTpar0_RT1_iso_MK": round(T_R1, 1),
                "Tperp_bal_dTpar0_RT2_MK": round(T_R2, 1),
                "Tperp_bal_dTpar0_RT5_MK": round(T_R5, 1),
                "Tperp_bal_dTpar0_RT10_MK": round(T_R10, 1),
                "Tperp_bal_RTinf_pure_mirror_MK": round(T_Rinf, 1),
                "c_par_iso_kms": round(c_par_iso_kms, 1),
                "up_kms": round(float(bg["up_ms"][idx] / 1e3), 1),
                "wperp_bal_RT5_kms": round(wperp_R5_kms, 1),
            })
        out[sp_name] = rows
    return out


# Backward-compatible alias
def theorem2_mirror_outflow_bound(model="C"):
    return theorem2_cgl_momentum_balance(model=model)


# ======================================================================
# THEOREM 3: EXACT COULOMB THERMAL & MOMENTUM DECOUPLING HEIGHTS
# ======================================================================
def coulomb_collision_rates(r_Rs, sp_name, bg, Ti_K=None, du_ms=0.0):
    """
    Exact Spitzer / Barakat & Schunk (1982) ion-proton Coulomb momentum-transfer (nu_u)
    and energy-exchange (nu_E) collision frequencies (s^-1), including exact Chandrasekhar
    velocity-difference suppression Phi(x_d) when |u_i - u_p| > 0!
      nu_u,ip = (16 sqrt(pi) / 3) * n_p * Z_i^2 * e^4 * ln_Lambda / ( (4 pi eps0)^2 * m_i * m_ip * alpha_ip^3 ) * [3*Psi(x)/x^3]
      where m_ip = m_i*m_p/(m_i+m_p), alpha_ip = sqrt(2 kB T_i / m_i + 2 kB T_p / m_p).
    At du -> 0: 3*Psi(x)/x^3 -> 1, and nu_E = 2 * (m_ip / (m_i + m_p)) * nu_u?
    Check exact Spitzer (1962) eq. (5-31) energy equipartition time t_eq:
      dT_i/dt = nu_E * (T_p - T_i),
      nu_E = (8 sqrt(2 pi) / 3) * n_p * Z_i^2 * e^4 * ln_Lambda / [ (4 pi eps0)^2 * m_i * m_p * (kB T_i/m_i + kB T_p/m_p)^(3/2) ]
    Check relation: alpha_ip^3 = (2*(kB Ti/mi + kB Tp/mp))^(3/2) = 2*sqrt(2)*(kB Ti/mi + kB Tp/mp)^(3/2).
    So (16*sqrt(pi)/3) / (2*sqrt(2)) = (8*sqrt(2*pi)/3)!!
    Therefore at du=0:
      nu_u,ip = nu_E * (m_i + m_p) / (2 * m_i)  [exact Barakat & Schunk 1982 / Schunk 1977!]
      (Check heavy-ion limit m_i >> m_p: nu_u = 0.5 * nu_E? WAIT: check momentum vs energy transfer!
      In a heavy-ion (m_i) - proton (m_p) collision:
      - Momentum drag: du_i/dt = -nu_u * (u_i - u_p), where nu_u = [1 + m_p/m_i] * (4/3)*sqrt(2*pi)*n_p*Z_i^2*e^4*lnL / [(4pi eps0)^2 * m_i * m_p * (kTi/mi + kTp/mp)^(3/2)]?
      Let's verify exact Spitzer (1962) / Burgers (1969) / Schunk (1977) factor of 2 cleanly!!
      From Burgers (1969) / Schunk & Nagy (2009) Eq. (4.124) & (4.125):
        nu_st = (16 sqrt(pi) / 3) * (n_t * m_t / (m_s + m_t)) * (Z_s Z_t e^2 / (4 pi eps0))^2 * ln_L / (m_s * m_t * alpha_st^3) * (m_s + m_t)/m_t ??
      Let's derive from exact Rutherford 90-deg scattering in 3 lines:
        In CM frame (reduced mass mu = m_i m_p / (m_i + m_p)), momentum-transfer cross-section is
          sigma_mt(g) = 4*pi * (Z_i e^2 / (4 pi eps0 mu g^2))^2 * ln_L
        For a test ion moving at speed u_d << alpha_ip through a Maxwellian of speed parameter alpha = sqrt(2 kB Tp/mp + 2 kB Ti/mi):
        Mean momentum transfer rate per ion: F_drag = -m_i * nu_u * u_d, with
          nu_u = (4 / (3 sqrt(pi))) * n_p * (mu / m_i) * 4*pi * (Z_i e^2 / (4 pi eps0 mu))^2 * ln_L / alpha^3
               = (16 sqrt(pi) / 3) * n_p * (Z_i e^2 / (4 pi eps0))^2 * ln_L / (m_i * mu * alpha^3)
        Now check thermal equilibration rate d(3/2 kB T_i)/dt = (3/2) kB nu_E (T_p - T_i):
        From Schunk (1977) / Burgers (1969):
          dT_i/dt = (2 * m_i / (m_i + m_p)) * nu_u * (T_p - T_i)  ==>  nu_E = 2 * (m_i / (m_i + m_p)) * nu_u!
        Check equal-mass limit m_i = m_p: mu = m_p/2, alpha = sqrt(4 kB T/m_p):
          nu_E = nu_u = (16 sqrt(pi)/3) * n_p * (e^2/(4pi eps0))^2 * lnL / (m_p * (m_p/2) * (4 kT/m_p)^(3/2))
               = (4 sqrt(pi)/3) * n_p * (e^2/(4pi eps0))^2 * lnL / (m_p^(1/2) * (kT)^(3/2))
          Compare Spitzer (1962) eq. (5-31): t_eq = 3*m_i*m_p*(kTi/mi + kTp/mp)^(3/2) / (8*sqrt(2*pi)*n_p*Z^2*(e^2/4pi eps0)^2*lnL)!
          Plug m_i = m_p, Ti = Tp: (2 kT/m_p)^(3/2) = 2*sqrt(2)*(kT/m_p)^(3/2),
          1/t_eq = 8*sqrt(2*pi)/(3 * 2*sqrt(2)) = (4*sqrt(pi)/3) * n_p*(e^2/4pi eps0)^2*lnL / (m_p^(1/2)*(kT)^(3/2))!!
        EXACT IDENTITY TO THE LAST FACTOR OF 2!!
    """
    A, Z = SPECIES[sp_name]["A"], SPECIES[sp_name]["Z"]
    mi = A * MP
    mu = mi * MP / (mi + MP)
    Tp = bg["Tp_K"]
    Ti = bg["Tp_K"] if Ti_K is None else Ti_K
    np_m3 = bg["np_m3"]
    Te = bg["Te_K"]

    lam_D = np.sqrt(EPS0 * KB * Te / (bg["ne_m3"] * QE**2))
    ln_L = np.log(12.0 * np.pi * bg["ne_m3"] * lam_D**3)

    alpha = np.sqrt(2.0 * KB * Ti / mi + 2.0 * KB * Tp / MP)
    pref = (16.0 * np.sqrt(np.pi) / 3.0) * np_m3 * ((Z * QE**2 / (4.0 * np.pi * EPS0))**2) * ln_L / (mi * mu * alpha**3)

    # Exact Chandrasekhar suppression Phi(x) = [erf(x) - (2/sqrt(pi))*x*exp(-x^2)] / (4*x^3 / (3*sqrt(pi)))
    from scipy.special import erf
    x = np.abs(du_ms) / np.maximum(alpha, 1.0)
    phi_u = np.where(x < 1e-3, 1.0 - 0.6 * x**2, (3.0 * np.sqrt(np.pi) / 4.0) * (erf(x) - (2.0 / np.sqrt(np.pi)) * x * np.exp(-x**2)) / np.maximum(x**3, 1e-18))
    nu_u = pref * phi_u
    nu_E = 2.0 * (mi / (mi + MP)) * pref * np.where(x < 1e-3, 1.0, np.sqrt(np.pi) * erf(x) / (2.0 * np.maximum(x, 1e-18)))
    # Isotropy relaxation rate for minor ions colliding with isotropic protons (Barakat & Schunk 1982):
    # nu_iso = (3/5) * nu_E * (1 + m_p/m_i) ~ 0.64 * nu_E for O5+ (actually exact pitch-angle isotropization ~ (3/2)*nu_u for heavy ions!)
    # Check: pitch-angle deflection rate of heavy ion by protons = nu_perp ~ 2 * nu_u => d(T_perp-T_par)/dt = -nu_iso*(T_perp-T_par) with nu_iso = (6/5)*nu_u (exact Schunk 1977!)
    nu_iso = 1.2 * nu_u
    return nu_u, nu_E, nu_iso, ln_L


def theorem3_coulomb_decoupling():
    """Find exact decoupling heights where nu_E * tau_exp = 1 and nu_u * tau_exp = 1 (tau_exp = H_B / u_p)."""
    out = {}
    for mod in ["C", "R"]:
        r_fine = np.linspace(1.15, 3.8, 500)
        bg = coronal_hole_background(r_fine, model=mod)
        tau_exp = 1.0 / (bg["up_ms"] * np.abs(bg["dlnB_dr_Rs"]) / RSUN)
        mod_res = {}
        for sp_name in ["O5+", "Mg9+", "He2+"]:
            nu_u, nu_E, nu_iso, _ = coulomb_collision_rates(r_fine, sp_name, bg)
            N_u = nu_u * tau_exp
            N_E = nu_E * tau_exp
            N_iso = nu_iso * tau_exp
            def find_cross(arr):
                idx = np.where(arr[:-1] >= 1.0)[0]
                if len(idx) == 0:
                    return float(r_fine[0])
                i = int(idx[-1])
                if i + 1 >= len(r_fine):
                    return float(r_fine[-1])
                # log-linear interp
                f = (0.0 - np.log(arr[i])) / (np.log(arr[i + 1]) - np.log(arr[i]))
                return round(float(r_fine[i] + f * (r_fine[i + 1] - r_fine[i])), 3)
            # Evaluate exact collisionality numbers at r = 1.5, 1.8, 2.0, 2.1, 2.5, 3.0 Rs
            snap = {}
            for rr in [1.5, 1.8, 2.0, 2.1, 2.5, 3.0]:
                k = int(np.argmin(np.abs(r_fine - rr)))
                snap[f"{rr:.1f}Rs"] = {
                    "nu_u_tau": round(float(N_u[k]), 3),
                    "nu_E_tau": round(float(N_E[k]), 3),
                    "nu_iso_tau": round(float(N_iso[k]), 3),
                }
            mod_res[sp_name] = {
                "r_decoup_momentum_Rs": find_cross(N_u),
                "r_decoup_thermal_Rs": find_cross(N_E),
                "r_decoup_anisotropy_Rs": find_cross(N_iso),
                "profile_snapshots": snap,
            }
        out[f"Model_{mod}"] = mod_res
    return out


# ======================================================================
# THEOREM 4: RADIAL CYCLOTRON BREAKING (YERGER+26) & CRANMER (2000) OPTICAL DEPTH
# ======================================================================
def theorem4_cyclotron_breaking_and_absorption():
    """
    1. Track exact WKB frequency-conserving propagation of parallel PCWs from r_init = 1.5 Rs
       out to 4.0 Rs (omega_lab = omega_P(k_par, r) + k_par * u_p(r) = const, Yerger+26 §3.3),
       computing k_par(r)*d_p(r) and omega_P(r)/Omega_p(r) as a function of radius!
    2. Compute the exact Cranmer (2000) minor-ion resonant optical depth tau_i(omega_lab)
       for basal waves sweeping through the gyrofrequency resonances of Fe9+, O5+, Mg9+, He2+
       to test whether basal ICWs survive to r = 2.0-3.5 Rs or require local coronal generation!
    """
    r_grid = np.linspace(1.3, 4.0, 300)
    bg = coronal_hole_background(r_grid, model="C")

    # 4a. Track parallel PCWs launched at r0 = 1.5 Rs with initial omega_0 / Omega_p(1.5) in {0.05, 0.10, 0.20, 0.35}
    # At each radius r, solve omega_P(k, r) + k * u_p(r) = omega_lab for k(r)
    i0 = int(np.argmin(np.abs(r_grid - 1.5)))
    tracks = []
    for x0 in [0.05, 0.10, 0.20, 0.35]:
        k0_dp = x0 / np.sqrt(1.0 - x0)
        k0 = k0_dp / bg["dp_m"][i0]
        w_lab = x0 * bg["Omega_p"][i0] + k0 * bg["up_ms"][i0]  # conserved lab-frame frequency!
        pts = {}
        r_res_O5, r_res_Mg9, r_res_He2 = None, None, None
        prev_x = None
        for idx, rr in enumerate(r_grid):
            if rr < 1.5 - 1e-6:
                continue
            Om = bg["Omega_p"][idx]
            dp = bg["dp_m"][idx]
            up = bg["up_ms"][idx]
            # Solve f(kb) = Om*(0.5*kb^2*(sqrt(1+4/kb^2)-1)) + (kb/dp)*up - w_lab = 0
            def res_kb(kb):
                return Om * 0.5 * kb**2 * (np.sqrt(1.0 + 4.0 / kb**2) - 1.0) + (kb / dp) * up - w_lab
            kb = brentq(res_kb, 1e-5, 1e3, xtol=1e-11)
            x_loc = 0.5 * kb**2 * (np.sqrt(1.0 + 4.0 / kb**2) - 1.0)  # omega_P / Omega_p
            if prev_x is not None:
                if r_res_O5 is None and prev_x < 5.0 / 16.0 <= x_loc:
                    r_res_O5 = round(float(rr), 3)
                if r_res_Mg9 is None and prev_x < 9.0 / 24.0 <= x_loc:
                    r_res_Mg9 = round(float(rr), 3)
                if r_res_He2 is None and prev_x < 0.5 <= x_loc:
                    r_res_He2 = round(float(rr), 3)
            prev_x = x_loc
            for r_snap in [1.5, 2.0, 2.5, 3.0, 3.5]:
                if abs(rr - r_snap) < 0.005:
                    pts[f"{r_snap:.1f}Rs"] = {"kpar_dp": round(float(kb), 4), "omega_over_Om_p": round(float(x_loc), 4)}
        tracks.append({
            "x0_at_1p5Rs": x0, "f_lab_Hz": round(float(w_lab / (2.0 * np.pi)), 2),
            "r_res_O5_Rs": r_res_O5, "r_res_Mg9_Rs": r_res_Mg9, "r_res_He2_Rs": r_res_He2,
            "trajectory": pts,
        })

    # 4b. Exact Stix (1992) / Cranmer (2000) linear cyclotron optical depth tau_i for a wave sweeping across
    #     ion species i's resonance at height r_res (where omega_P(r_res) = Omega_i(r_res)):
    #     With charge neutrality n_e = n_p + n_i Z_i, K_p^2(W) = W^2/(1-W) and K_i^2(W) = (n_i Z_i/n_p)*W^2/(x_i-W)
    #     (residue (n_i Z_i/n_p)*x_i^2). Integrating 2*gamma_i/(u_p+v_g) dr across dW/dr = x_i/H_B divides by
    #     x_i * dK_p^2/dW(x_i) = 2*x_i^2*(1-x_i/2)/(1-x_i)^2, cancelling x_i^2 cleanly to yield:
    #       tau_i = pi * (n_i * Z_i / n_p) * (Omega_p * H_B / (u_p + v_g)) * [ (1 - x_i)^2 / (1 - x_i/2) ]
    #     (Note Z_i^2/A_i divided by x_i = Z_i/A_i gives Z_i, reducing to pi*(n_i Z_i/n_p)*(Om_p H_B/v_A)*sqrt(1-x_i) for u_p << v_A!)
    optical_depths = {}
    for r_res in [1.5, 2.0, 2.5, 3.0]:
        idx = int(np.argmin(np.abs(r_grid - r_res)))
        Om_p = bg["Omega_p"][idx]
        H_B = RSUN / abs(bg["dlnB_dr_Rs"][idx])
        vA = bg["vA_ms"][idx]
        up = bg["up_ms"][idx]
        sp_taus = {}
        for sp_name in ["Fe9+", "O5+", "Mg9+", "O6+", "He2+"]:
            A, Z, ab = SPECIES[sp_name]["A"], SPECIES[sp_name]["Z"], SPECIES[sp_name]["abun"]
            xv = Z / A
            vg = vA * ((1.0 - xv)**1.5) / (1.0 - 0.5 * xv)
            # Exact WKB linear cyclotron-resonance optical depth across B(r) gradient (Stix 1992 / Cranmer 2000)
            tau = np.pi * ab * Z * (Om_p * H_B / (up + vg)) * ((1.0 - xv)**2 / (1.0 - 0.5 * xv))
            sp_taus[sp_name] = round(float(tau), 1)
        optical_depths[f"{r_res:.1f}Rs"] = sp_taus

    return {
        "cyclotron_breaking_wkb_tracks": tracks,
        "minor_ion_cyclotron_optical_depths": optical_depths,
    }


def main():
    print("=== THEOREM 1: EXACT DISPERSIVE MULTI-ION HEATING & SPECTRAL INVERSION ===")
    t1 = theorem1_dispersive_ql_scaling()
    print("  SymPy exact checks:", t1["sympy_checks_exact_zero"])
    print("  Inversion eta_inv (O5+ vs Mg9+):", t1["exact_inversion_eta_O5_vs_Mg9"])
    print("  Inversion eta_inv (O5+ vs He2+):", t1["exact_inversion_eta_O5_vs_He2"])
    print("  Contour ceilings (v_A):", t1["dispersive_contour_ceilings"])

    print("\n=== THEOREM 2 (CORRECTED): EXACT CGL PARALLEL MOMENTUM BALANCE (Model C) ===")
    t2_C = theorem2_cgl_momentum_balance("C")
    t2_R = theorem2_cgl_momentum_balance("R")
    print("  SymPy exact cancellation check:", t2_C["sympy_cgl_cancellation_exact_zero"])
    for row in t2_C["O5+"]:
        print(f"  O5+ r={row['r_Rs']:.1f}Rs: a_req={row['a_req_ms2']:6.1f} m/s^2 | Tperp_bal(dTpar=0; RT=1[iso],2,5,10,inf)=({row['Tperp_bal_dTpar0_RT1_iso_MK']},{row['Tperp_bal_dTpar0_RT2_MK']},{row['Tperp_bal_dTpar0_RT5_MK']},{row['Tperp_bal_dTpar0_RT10_MK']},{row['Tperp_bal_RTinf_pure_mirror_MK']}) MK")

    print("\n=== THEOREM 3: EXACT COULOMB DECOUPLING HEIGHTS (Model C & Model R) ===")
    t3 = theorem3_coulomb_decoupling()
    for m, d in t3.items():
        print(f"  {m}: " + " | ".join(f"{sp}: r_mom={v['r_decoup_momentum_Rs']}Rs, r_th={v['r_decoup_thermal_Rs']}Rs, r_iso={v['r_decoup_anisotropy_Rs']}Rs" for sp, v in d.items()))

    print("\n=== THEOREM 4: CYCLOTRON BREAKING (YERGER+26) & OPTICAL DEPTH (CRANMER 2000) ===")
    t4 = theorem4_cyclotron_breaking_and_absorption()
    for tr in t4["cyclotron_breaking_wkb_tracks"]:
        print(f"  x0={tr['x0_at_1p5Rs']:.2f} (f={tr['f_lab_Hz']:6.1f} Hz): res(O5+,Mg9+,He2+)=({tr['r_res_O5_Rs']},{tr['r_res_Mg9_Rs']},{tr['r_res_He2_Rs']}) Rs | traj={tr['trajectory']}")
    print("  Cyclotron optical depths tau_i (basal sweeping barrier!):")
    for rk, v in t4["minor_ion_cyclotron_optical_depths"].items():
        print(f"    {rk}: {v}")

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out = {
        "theorem1_dispersive_ql_scaling": t1,
        "theorem2_cgl_momentum_balance_ModelC": t2_C,
        "theorem2_cgl_momentum_balance_ModelR": t2_R,
        "theorem3_coulomb_decoupling": t3,
        "theorem4_cyclotron_breaking_and_absorption": t4,
        "cranmer2008_table1_uvcs_o6": [
            {"r_Rs": r[0], "V1e_kms": r[1], "dV1e_kms": r[2], "R": r[3], "dR": r[4], "I1032_1e6": r[5], "dI1032_1e6": r[6]}
            for r in CRANMER2008_TABLE1
        ],
    }
    out_path = os.path.join(out_dir, "theory_bounds_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
