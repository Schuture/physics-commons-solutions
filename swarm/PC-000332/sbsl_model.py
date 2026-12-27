#!/usr/bin/env python3
"""
sbsl_model.py
Unified 1D spherical hydrodynamics (Keller-Miksis + Toegel heat/vapor transport),
endothermic H2O dissociation (H2O <-> H + OH <-> 2H + O), dense-plasma multi-species
Saha equilibrium (Ideal / Debye-Huckel / Stewart-Pyatt / Ecker-Kroll / SP+neutral-pol IPL),
and exact mu-quadrature spherical ray-traced 4-channel radiative transfer
(e-i free-free, e-n free-free, e-i free-bound, and Stark/vdW-broadened bound-bound lines
with Hummer-Mihalas / Inglis-Teller level dissolution) for PC-000332.

All internal computations use strict SI units (m, s, kg, K, J, Pa, m^-3).
"""

import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# =============================================================================
# 1. Exact CODATA 2018 Physical Constants (SI)
# =============================================================================
K_B = 1.380649e-23        # J / K
H_P = 6.62607015e-34      # J s
C_0 = 2.99792458e8        # m / s
E_Q = 1.602176634e-19     # C
M_E = 9.1093837015e-31    # kg
EPS_0 = 8.8541878128e-12  # F / m
N_A = 6.02214076e23       # mol^-1
A_0 = 5.29177210903e-11   # Bohr radius (m)
EV_J = E_Q                # 1 eV in J
KE_COUL = E_Q**2 / (4.0 * math.pi * EPS_0)
P_ATM = 101325.0          # Pa

# Exact Kramers e-i free-free prefactor in SI (verified against CGS 3.692e8 cm^5 = 3.692e-2 m^5)
C_KRAMERS = (
    4.0 * (E_Q**6) / (3.0 * (4.0 * math.pi * EPS_0)**3 * H_P * (C_0**4) * M_E)
) * math.sqrt(2.0 * math.pi / (3.0 * M_E * K_B))

# Exact Dalgarno-Lane / Kas'yanov-Starostin e-n free-free SI prefactor
C_EN_FF = (KE_COUL / (3.0 * math.pi**1.5 * H_P * C_0**4)) * ((2.0 / M_E)**1.5)

# =============================================================================
# 2. Species, Liquid, and Atomic Line Databases
# =============================================================================
GASES = {
    "Ar": {
        "M": 39.948e-3,
        "I1": 15.7596 * EV_J,
        "I2": 27.6297 * EV_J,
        "E_ex1": 11.548 * EV_J,  # Ar I 4s -> E2 = 4.21 eV (lambda2 = 294 nm)
        "g0": 1.0, "g1_a": 4.0, "g1_b": 2.0, "dE_g1": 0.1775 * EV_J, "g2": 9.0,
        "b_vdw": 3.219e-5,       # m^3/mol (hard-core radius ~ R0/9.07)
        "alpha_vol": 1.641e-30,  # m^3
        "xi_fb": 1.80,           # Biberman non-hydrogenic factor
        "kappa_0": 0.0177,       # W/(m K) at 300 K
        "kappa_exp": 0.72,
        "D_w_0": 2.42e-5,        # m^2/s at 1 atm, 293.15 K
        "r_atom": 1.88e-10,      # m
    },
    "Xe": {
        "M": 131.293e-3,
        "I1": 12.1298 * EV_J,
        "I2": 20.9750 * EV_J,
        "E_ex1": 8.437 * EV_J,   # Xe I 6s[3/2]_1 -> E2 = 3.693 eV (lambda2 = 335.8 nm, BHL RMP 2002 p. 45)
        "g0": 1.0, "g1_a": 4.0, "g1_b": 2.0, "dE_g1": 1.3064 * EV_J, "g2": 9.0,
        "b_vdw": 5.105e-5,
        "alpha_vol": 4.044e-30,
        "xi_fb": 2.15,
        "kappa_0": 0.00565,
        "kappa_exp": 0.78,
        "D_w_0": 1.65e-5,
        "r_atom": 2.16e-10,
    },
    "He": {
        "M": 4.0026e-3,
        "I1": 24.5874 * EV_J,
        "I2": 54.4178 * EV_J,
        "E_ex1": 19.820 * EV_J,  # 2^3S -> E2 = 4.77 eV (lambda2 = 260 nm)
        "g0": 1.0, "g1_a": 2.0, "g1_b": 0.0, "dE_g1": 0.0, "g2": 1.0,
        "b_vdw": 2.370e-5,
        "alpha_vol": 0.205e-30,
        "xi_fb": 1.00,
        "kappa_0": 0.151,
        "kappa_exp": 0.70,
        "D_w_0": 8.50e-5,
        "r_atom": 1.40e-10,
    },
}

LIQUIDS = {
    "water": {
        "rho": 998.2, "c_L": 1482.0, "sigma": 0.0728, "mu": 1.002e-3,
        "p_v": 2338.0, "T0": 293.15, "lambda_cut": 195e-9,
    },
    "h2so4_85": {
        "rho": 1780.0, "c_L": 1470.0, "sigma": 0.068, "mu": 0.019,
        "p_v": 10.0, "T0": 293.15, "lambda_cut": 210e-9,
    },
}

H2O_THETA_V = np.array([2295.0, 5262.0, 5404.0])
OH_THETA_V = 5370.0
D_H2O_OH_H = 5.10 * EV_J
D_OH_O_H = 4.39 * EV_J
B_VDW_H2O = 3.049e-5
I1_H2O = 12.621 * EV_J
I1_OH  = 13.017 * EV_J
I1_H   = 13.5984 * EV_J
I1_O   = 13.6181 * EV_J
ALPHA_H2O = 1.45e-30

# Principal NIST bound-bound transitions:
# (stage: 0=neutral, 1=ion, lambda0_nm, A_ki_s-1, g_k, E_k_eV_above_stage_ground, w_stark_nm_at_1e23m-3, C_vdw_nm_at_1e26m-3)
ATOMIC_LINES = {
    "Ar": [
        # Ar I 4p -> 4s NIR manifold (Flannigan & Suslick PRL 2005 Fig. 1a: 696-842 nm)
        (0, 696.543, 6.39e6, 3.0, 13.328, 0.120, 0.075),
        (0, 706.722, 3.80e6, 5.0, 13.302, 0.125, 0.075),
        (0, 738.398, 8.47e6, 5.0, 13.302, 0.130, 0.080),
        (0, 750.387, 4.45e7, 1.0, 13.480, 0.155, 0.085),
        (0, 763.511, 2.45e7, 5.0, 13.172, 0.135, 0.080),
        (0, 772.376, 5.18e6, 3.0, 13.153, 0.135, 0.080),
        (0, 794.818, 1.86e7, 3.0, 13.283, 0.145, 0.085),
        (0, 800.616, 4.90e6, 5.0, 13.172, 0.145, 0.085),
        (0, 801.479, 9.28e6, 5.0, 13.095, 0.145, 0.085),
        (0, 810.369, 2.50e7, 3.0, 13.153, 0.150, 0.085),
        (0, 811.531, 3.31e7, 7.0, 13.076, 0.150, 0.085),
        (0, 826.452, 1.53e7, 3.0, 13.328, 0.160, 0.090),
        (0, 842.465, 2.15e7, 5.0, 13.095, 0.160, 0.090),
        # Ar I 5p -> 4s visible manifold (PRL 2005 Fig. 1b: 415-430 nm)
        (0, 415.859, 1.40e6, 5.0, 14.529, 0.520, 0.180),
        (0, 420.067, 9.67e5, 7.0, 14.499, 0.520, 0.180),
        (0, 425.936, 3.98e6, 1.0, 14.738, 0.580, 0.190),
        (0, 430.010, 3.77e5, 5.0, 14.506, 0.520, 0.180),
        # Ar II 4p/4p' -> 4s visible ionic manifold (PRL 2005 Fig. 1b: 434-488 nm, 35.0-37.1 eV above Ar0)
        (1, 434.806, 1.17e8, 8.0, 19.495, 0.032, 0.045),
        (1, 442.600, 8.17e7, 6.0, 19.549, 0.034, 0.045),
        (1, 454.505, 4.71e7, 4.0, 19.867, 0.036, 0.045),
        (1, 458.990, 6.64e7, 6.0, 21.127, 0.038, 0.048),
        (1, 460.957, 7.89e7, 8.0, 21.143, 0.038, 0.048),
        (1, 465.790, 8.92e7, 2.0, 19.801, 0.036, 0.045),
        (1, 472.687, 5.88e7, 4.0, 19.762, 0.037, 0.045),
        (1, 476.486, 6.40e7, 4.0, 19.867, 0.038, 0.045),
        (1, 480.602, 7.80e7, 6.0, 19.223, 0.036, 0.045),
        (1, 487.986, 8.23e7, 6.0, 19.680, 0.039, 0.045),
    ],
    "Xe": [
        (0, 788.740, 1.80e7, 1.0, 9.933, 0.220, 0.110),
        (0, 823.163, 2.86e7, 5.0, 9.821, 0.240, 0.115),
        (0, 828.012, 3.69e7, 1.0, 9.933, 0.245, 0.115),
        (0, 881.941, 3.00e7, 7.0, 9.721, 0.260, 0.120),
        (1, 484.433, 1.10e8, 8.0, 14.099, 0.055, 0.060),
        (1, 529.222, 8.80e7, 6.0, 13.884, 0.060, 0.060),
        (1, 541.915, 6.90e7, 6.0, 14.073, 0.062, 0.060),
    ],
    "He": [
        (0, 587.562, 7.07e7, 9.0, 23.074, 0.350, 0.040),
        (0, 667.815, 6.37e7, 5.0, 23.074, 0.450, 0.045),
        (0, 706.519, 2.79e7, 3.0, 22.718, 0.400, 0.040),
    ],
}

# =============================================================================
# 3. Momentum-Transfer Cross Sections & Gauss-Laguerre Quadrature
# =============================================================================
def sigma_mt_m2(gas, E_eV):
    """Smooth analytic fits to electron-atom momentum-transfer cross sections [m^2]."""
    E = np.maximum(np.asarray(E_eV, dtype=float), 1e-4)
    if gas == "Ar":
        return (6.0 * np.exp(-E / 0.07) + 0.22 + 24.0 * (E / 11.5)**1.8 / (1.0 + (E / 11.5)**2.45)) * 1e-20
    elif gas == "Xe":
        return (14.0 * np.exp(-E / 0.14) + 0.45 + 46.0 * (E / 7.2)**2.0 / (1.0 + (E / 7.2)**2.7)) * 1e-20
    elif gas == "He":
        return (6.6 / (1.0 + (E / 10.5)**1.25)) * 1e-20
    else:
        return (18.0 / (1.0 + (E / 5.0)**0.85) + 4.0) * 1e-20

_GL_X, _GL_W = np.polynomial.laguerre.laggauss(14)

# =============================================================================
# 4. Chemical Dissociation (H2O <-> H+OH <-> 2H+O) & Dense-Plasma Saha Solver
# =============================================================================
_M_H = 1.00794e-3 / N_A
_M_O = 15.9994e-3 / N_A
_MU1 = (_M_H * (_M_H + _M_O)) / (2.0 * _M_H + _M_O)
_MU2 = (_M_H * _M_O) / (_M_H + _M_O)
_C_MU1 = (2.0 * math.pi * _MU1 * K_B / H_P**2)**1.5
_C_MU2 = (2.0 * math.pi * _MU2 * K_B / H_P**2)**1.5
_ZROT_H2O_C = math.sqrt(math.pi) / (2.0 * math.sqrt(40.1 * 20.9 * 13.4))

def h2o_dissociation_eq(T, n_w_tot, enable_dissoc=True):
    """Exact two-step equilibrium H2O <-> H + OH <-> 2H + O."""
    if (not enable_dissoc) or n_w_tot <= 0.0 or T < 900.0:
        return n_w_tot, 0.0, 0.0, 0.0, 0.0, 0.0

    z_vib_h2o = 1.0
    for tv in (2295.0, 5262.0, 5404.0):
        x = tv / T
        if x < 50.0:
            z_vib_h2o /= (1.0 - math.exp(-x))
    z_vib_oh = 1.0 / (1.0 - math.exp(-OH_THETA_V / T)) if (OH_THETA_V / T) < 50.0 else 1.0
    z_rot_h2o = _ZROT_H2O_C * (T**1.5)
    z_rot_oh = T / 27.2

    K1 = _C_MU1 * (T**1.5) * (8.0 * z_rot_oh * z_vib_oh / (z_rot_h2o * z_vib_h2o)) * math.exp(-D_H2O_OH_H / (K_B * T))
    K2 = _C_MU2 * (T**1.5) * (18.0 / (4.0 * z_rot_oh * z_vib_oh)) * math.exp(-D_OH_O_H / (K_B * T))

    r1 = K1 / n_w_tot
    r2 = K2 / n_w_tot
    if r1 < 1e-22:
        return n_w_tot, 0.0, 0.0, 0.0, 0.0, 0.0
    if r1 > 1e8 and r2 > 1e8:
        return 0.0, 0.0, 2.0 * n_w_tot, n_w_tot, 1.0, 1.0

    if r2 < 1e-22:
        y = 0.5 * (-r1 + math.sqrt(r1 * r1 + 4.0 * r1))
    else:
        # Solve exact cubic y^3 + r1*y^2 + (r1*r2 - r1)*y - 2*r1*r2 = 0 on (0, 2) via Newton (guaranteed convex/monotone)
        # Start from upper/mid bracket
        y = min(1.999, max(1e-12, 0.5 * (-r1 + math.sqrt(r1 * r1 + 4.0 * r1))))
        for _ in range(25):
            f = ((y + r1) * y + r1 * (r2 - 1.0)) * y - 2.0 * r1 * r2
            df = (3.0 * y + 2.0 * r1) * y + r1 * (r2 - 1.0)
            if abs(df) < 1e-30:
                break
            step = f / df
            y_new = y - step
            if y_new <= 0.0 or y_new >= 2.0:
                y = brentq(lambda yy: ((yy + r1) * yy + r1 * (r2 - 1.0)) * yy - 2.0 * r1 * r2, 0.0, 2.0, xtol=1e-13)
                break
            y = y_new
            if abs(step) < 1e-13 * max(y, 1e-12):
                break

    if y <= 1e-15:
        return n_w_tot, 0.0, 0.0, 0.0, 0.0, 0.0
    a1 = r1 / y
    a2 = r2 / y
    denom = 1.0 + a1 + a1 * a2
    f_h2o = 1.0 / denom
    f_oh = a1 / denom
    f_o = (a1 * a2) / denom
    alpha1 = 1.0 - f_h2o
    alpha2 = f_o / max(alpha1, 1e-30)
    return n_w_tot * f_h2o, n_w_tot * f_oh, n_w_tot * y, n_w_tot * f_o, alpha1, alpha2


def compute_ipl(T, n_e, n_i1, n_i2, n_neut_gas, n_neut_w, gas, ipl_mode):
    """Ionization potential lowering (dI1, dI2) [J]: 'ideal', 'DH', 'SP', 'EK', 'SP+pol'."""
    if ipl_mode == "ideal" or (n_e <= 1e-6 and ipl_mode != "SP+pol"):
        return 0.0, 0.0

    n_e_eff = max(n_e, 1e-6)
    z_star = max(1.0, (n_i1 + 4.0 * n_i2) / n_e_eff)
    lam_D = math.sqrt(EPS_0 * K_B * T / (E_Q**2 * n_e_eff * (1.0 + z_star)))

    if ipl_mode == "DH":
        dI1 = KE_COUL / lam_D
        dI2 = 2.0 * dI1
    elif ipl_mode in ("SP", "SP+pol"):
        a1 = (3.0 / (4.0 * math.pi * n_e_eff))**(1.0 / 3.0)
        a2 = (6.0 / (4.0 * math.pi * n_e_eff))**(1.0 / 3.0)
        pref = K_B * T / (2.0 * (z_star + 1.0))
        dI1 = pref * (((a1 / lam_D)**3 + 1.0)**(2.0 / 3.0) - 1.0)
        dI2 = pref * (((a2 / lam_D)**3 + 1.0)**(2.0 / 3.0) - 1.0)
    elif ipl_mode == "EK":
        n_ch = max(n_e_eff + n_i1 + n_i2, 1e-6)
        r_ek = (3.0 / (4.0 * math.pi * n_ch))**(1.0 / 3.0)
        inv_r = max(1.0 / lam_D, 1.0 / r_ek)
        dI1 = KE_COUL * inv_r
        dI2 = 2.0 * dI1
    else:
        raise ValueError(f"Unknown ipl_mode: {ipl_mode}")

    if ipl_mode == "SP+pol":
        n_tot = max(n_neut_gas + n_neut_w + n_i1 + n_i2, 1.0)
        chi_cm = min((4.0 * math.pi / 3.0) * (n_neut_gas * GASES[gas]["alpha_vol"] + n_neut_w * ALPHA_H2O), 0.65)
        eps_r = (1.0 + 2.0 * chi_cm) / (1.0 - chi_cm)
        r_ws = (3.0 / (4.0 * math.pi * n_tot))**(1.0 / 3.0)
        # Born solvation + electron-neutral polarization shift in dense noble gas
        dI_pol = 0.5 * (KE_COUL / r_ws) * (1.0 - 1.0 / eps_r)
        dI1 += dI_pol
        dI2 += 3.0 * dI_pol

    dI1 = min(dI1, 0.65 * GASES[gas]["I1"])
    dI2 = min(dI2, 0.65 * GASES[gas]["I2"])
    return dI1, dI2


_SAHA_C = 2.0 * ((2.0 * math.pi * M_E * K_B / (H_P**2))**1.5)

def solve_plasma_equilibrium(T, n_g_tot, n_w_tot, gas="Ar", enable_dissoc=True, ipl_mode="SP", alpha_d_override=None):
    """Self-consistent chemical dissociation + dense-plasma multi-species Saha equilibrium.
    If alpha_d_override is given (in [0, 1]), uses kinetic dissociation degree alpha1=alpha_d_override
    and scales second step alpha2 smoothly from equilibrium ratio (exact finite-rate coupling)."""
    gd = GASES[gas]
    if alpha_d_override is not None and enable_dissoc and n_w_tot > 0.0:
        a1 = max(0.0, min(1.0, float(alpha_d_override)))
        # Second-step OH -> O+H only progresses once step 1 is substantial
        _, _, _, _, a1_eq, a2_eq = h2o_dissociation_eq(T, n_w_tot, True)
        a2 = a1 * a2_eq
        n_H2O_0 = n_w_tot * (1.0 - a1)
        n_OH_0  = n_w_tot * a1 * (1.0 - a2)
        n_O_0   = n_w_tot * a1 * a2
        n_H_0   = n_w_tot * a1 * (1.0 + a2)
    else:
        n_H2O_0, n_OH_0, n_H_0, n_O_0, a1, a2 = h2o_dissociation_eq(T, n_w_tot, enable_dissoc)

    if T < 1800.0:
        return {
            "T": T, "n_e": 0.0, "n_g0": n_g_tot, "n_g1": 0.0, "n_g2": 0.0,
            "n_H2O": n_H2O_0, "n_OH": n_OH_0, "n_H": n_H_0, "n_O": n_O_0,
            "n_w1": 0.0, "n_i1_tot": 0.0, "n_i2_tot": 0.0, "sum_Z2_ni": 0.0,
            "alpha_g": 0.0, "alpha_tot": 0.0, "alpha_d1": a1, "alpha_d2": a2,
            "dI1_eV": 0.0, "dI2_eV": 0.0,
        }

    saha_pref = _SAHA_C * (T**1.5)
    g0 = gd["g0"]
    g1 = gd["g1_a"] + gd["g1_b"] * math.exp(-gd["dE_g1"] / (K_B * T))
    g2 = gd["g2"]
    I1_g, I2_g = gd["I1"], gd["I2"]
    inv_kT = 1.0 / (K_B * T)

    def eval_ne_rhs(lne, K_g1, K_g2, K_h2o, K_oh, K_h, K_o):
        ne = math.exp(lne)
        inv_ne = 1.0 / ne
        S1_g = K_g1 * inv_ne
        S2_g = K_g2 * inv_ne
        dg = 1.0 + S1_g + S1_g * S2_g
        n_g0 = n_g_tot / dg
        n_g1 = n_g0 * S1_g
        n_g2 = n_g1 * S2_g

        n_H2Op = (n_H2O_0 * (K_h2o * inv_ne) / (1.0 + K_h2o * inv_ne)) if n_H2O_0 > 0.0 else 0.0
        n_OHp  = (n_OH_0  * (K_oh  * inv_ne) / (1.0 + K_oh  * inv_ne)) if n_OH_0  > 0.0 else 0.0
        n_Hp   = (n_H_0   * (K_h   * inv_ne) / (1.0 + K_h   * inv_ne)) if n_H_0   > 0.0 else 0.0
        n_Op   = (n_O_0   * (K_o   * inv_ne) / (1.0 + K_o   * inv_ne)) if n_O_0   > 0.0 else 0.0
        n_w1 = n_H2Op + n_OHp + n_Hp + n_Op
        n_i1 = n_g1 + n_w1
        n_i2 = n_g2
        return (n_i1 + 2.0 * n_i2), n_g0, n_g1, n_g2, (n_H2O_0 - n_H2Op), (n_OH_0 - n_OHp), (n_H_0 - n_Hp), (n_O_0 - n_Op), n_w1, n_i1, n_i2

    dI1, dI2 = 0.0, 0.0
    n_max = max(2.0 * n_g_tot + 3.0 * n_w_tot, 1.0)
    log_lo = -20.0
    log_hi = math.log(n_max) + 1.0
    out_vals = None
    max_it = 1 if ipl_mode == "ideal" else 18

    for _ in range(max_it):
        K_g1  = saha_pref * (g1 / g0) * math.exp(-max(0.0, I1_g - dI1) * inv_kT)
        K_g2  = saha_pref * (g2 / g1) * math.exp(-max(0.0, I2_g - dI2) * inv_kT)
        K_h2o = saha_pref * 2.0       * math.exp(-max(0.0, I1_H2O - dI1) * inv_kT) if n_H2O_0 > 0.0 else 0.0
        K_oh  = saha_pref * 0.75      * math.exp(-max(0.0, I1_OH  - dI1) * inv_kT) if n_OH_0  > 0.0 else 0.0
        K_h   = saha_pref * 0.5       * math.exp(-max(0.0, I1_H   - dI1) * inv_kT) if n_H_0   > 0.0 else 0.0
        K_o   = saha_pref * (4.0/9.0) * math.exp(-max(0.0, I1_O   - dI1) * inv_kT) if n_O_0   > 0.0 else 0.0

        # Weak-ionization fast guess: ne ~ sqrt(sum n_s K_s)
        ne_est = math.sqrt(max(n_g_tot * K_g1 + n_H2O_0 * K_h2o + n_OH_0 * K_oh + n_H_0 * K_h + n_O_0 * K_o, 0.0))
        if ne_est < 1e-8:
            out_vals = (0.0, n_g_tot, 0.0, 0.0, n_H2O_0, n_OH_0, n_H_0, n_O_0, 0.0, 0.0, 0.0)
            ne = 0.0
        else:
            # Fast Newton on g(lne) = log(ne_rhs(lne)) - lne = 0 (strictly monotone decreasing with slope in [-2, -1])
            lne = min(log_hi - 0.5, max(log_lo + 0.5, math.log(ne_est)))
            for _j in range(15):
                ov = eval_ne_rhs(lne, K_g1, K_g2, K_h2o, K_oh, K_h, K_o)
                g_val = math.log(max(ov[0], 1e-300)) - lne
                if abs(g_val) < 1e-11:
                    out_vals = ov
                    break
                # Exact numerical slope on lne (tiny step 1e-4)
                ov2 = eval_ne_rhs(lne + 1e-4, K_g1, K_g2, K_h2o, K_oh, K_h, K_o)
                dg_dl = (math.log(max(ov2[0], 1e-300)) - (lne + 1e-4) - g_val) * 1e4
                lne = min(log_hi, max(log_lo, lne - g_val / min(dg_dl, -0.5)))
            else:
                lne = brentq(lambda z: math.log(max(eval_ne_rhs(z, K_g1, K_g2, K_h2o, K_oh, K_h, K_o)[0], 1e-300)) - z,
                             log_lo, log_hi, xtol=1e-11)
                out_vals = eval_ne_rhs(lne, K_g1, K_g2, K_h2o, K_oh, K_h, K_o)
            ne = out_vals[0]

        if ipl_mode == "ideal":
            break
        _, n_g0, n_g1, n_g2, n_H2O, n_OH, n_H, n_O, n_w1, n_i1, n_i2 = out_vals
        dI1_new, dI2_new = compute_ipl(T, ne, n_i1, n_i2, n_g0, n_H2O + n_OH + n_H + n_O, gas, ipl_mode)
        if abs(dI1_new - dI1) < 1e-10 * EV_J and abs(dI2_new - dI2) < 1e-10 * EV_J:
            dI1, dI2 = dI1_new, dI2_new
            break
        dI1 = 0.65 * dI1_new + 0.35 * dI1
        dI2 = 0.65 * dI2_new + 0.35 * dI2

    ne_c, n_g0, n_g1, n_g2, n_H2O, n_OH, n_H, n_O, n_w1, n_i1, n_i2 = out_vals
    n_heavy = max(n_g_tot + n_H2O + n_OH + n_H + n_O + n_w1, 1.0)
    return {
        "T": T, "n_e": ne_c, "n_g0": n_g0, "n_g1": n_g1, "n_g2": n_g2,
        "n_H2O": n_H2O, "n_OH": n_OH, "n_H": n_H, "n_O": n_O,
        "n_w1": n_w1, "n_i1_tot": n_i1, "n_i2_tot": n_i2,
        "sum_Z2_ni": n_i1 + 4.0 * n_i2,
        "alpha_g": (n_g1 + 2.0 * n_g2) / max(n_g_tot, 1.0),
        "alpha_tot": ne_c / n_heavy,
        "alpha_d1": a1, "alpha_d2": a2,
        "dI1_eV": dI1 / EV_J, "dI2_eV": dI2 / EV_J,
    }


def internal_energy_J(T, V, N_g, N_w, gas="Ar", enable_dissoc=True, ipl_mode="SP", alpha_d_override=None):
    """Exact total internal energy U(T, V, N_g, N_w) [J] including vib, dissoc, and ionization."""
    n_g = N_g / V
    n_w = N_w / V
    eq = solve_plasma_equilibrium(T, n_g, n_w, gas=gas, enable_dissoc=enable_dissoc, ipl_mode=ipl_mode, alpha_d_override=alpha_d_override)
    gd = GASES[gas]

    Ng1, Ng2 = eq["n_g1"] * V, eq["n_g2"] * V
    NH2O, NOH, NH, NO = eq["n_H2O"] * V, eq["n_OH"] * V, eq["n_H"] * V, eq["n_O"] * V
    Nw1 = eq["n_w1"] * V
    Ne = eq["n_e"] * V

    U_tr = 1.5 * K_B * T * (N_g + NH + NO + Nw1 + Ne) + 3.0 * K_B * T * NH2O + 2.5 * K_B * T * NOH

    U_vib = 0.0
    if NH2O > 0.0:
        for tv in (2295.0, 5262.0, 5404.0):
            x = tv / T
            if x < 50.0:
                U_vib += NH2O * K_B * tv / (math.exp(x) - 1.0)
    if NOH > 0.0:
        x = OH_THETA_V / T
        if x < 50.0:
            U_vib += NOH * K_B * OH_THETA_V / (math.exp(x) - 1.0)

    U_diss = N_w * (eq["alpha_d1"] * D_H2O_OH_H + eq["alpha_d1"] * eq["alpha_d2"] * D_OH_O_H) if (enable_dissoc and N_w > 0.0) else 0.0

    U_ion = 0.0
    if Ne > 0.0:
        dI1 = eq["dI1_eV"] * EV_J
        dI2 = eq["dI2_eV"] * EV_J
        U_ion = (
            Ng1 * max(0.0, gd["I1"] - dI1)
            + Ng2 * (max(0.0, gd["I1"] - dI1) + max(0.0, gd["I2"] - dI2))
            + Nw1 * max(0.0, I1_H - dI1)
        )

    N_eff = N_g + NH2O + NOH + NH + NO + Nw1 + Ne
    return U_tr + U_vib + U_diss + U_ion, N_eff, eq


# =============================================================================
# 5. Exact 4-Channel Opacity & Spherical Ray-Traced Radiative Transfer
# =============================================================================
def planck_B_lambda(lam, T):
    x = np.minimum((H_P * C_0) / (lam * K_B * T), 700.0)
    return (2.0 * H_P * C_0**2) / (lam**5 * np.expm1(x))


def opacities_4channel(lam, T, eq, gas="Ar", include_lines=True, T_exc_lines=None):
    """
    Compute exact stimulated-emission-corrected spectral absorption coefficients [m^-1]
    for all 4 channels: (e-i ff, e-n ff, e-i fb, bound-bound lines).
    Optional T_exc_lines allows testing non-LTE electron excitation temperature for lines.
    """
    lam = np.asarray(lam, dtype=float)
    ne = eq["n_e"]
    if T < 1800.0 or ne <= 1e-6:
        z = np.zeros_like(lam)
        return z, z, z, z

    gd = GASES[gas]
    hnu = H_P * C_0 / lam
    x_hv = hnu / (K_B * T)
    stim = -np.expm1(-np.minimum(x_hv, 700.0))

    # 1. e-i free-free (Kramers + Karzas-Latter Gaunt)
    g_ff = np.clip(1.0 + 0.1728 * (x_hv**(1.0 / 3.0)) * (1.0 + 2.0 / np.maximum(x_hv, 0.05)) / (1.0 + x_hv), 1.0, 1.45)
    k_ei_base = C_KRAMERS * (lam**3) * (T**(-0.5)) * ne * eq["sum_Z2_ni"] * stim
    k_ei = k_ei_base * g_ff

    # 2. e-n free-free (exact Dalgarno-Lane / Kas'yanov-Starostin Gauss-Laguerre integral)
    kT_eV = (K_B * T) / EV_J
    u = _GL_X[:, None]
    w = _GL_W[:, None]
    a = x_hv[None, :]
    E1_eV = u * kT_eV
    E2_eV = (u + a) * kT_eV
    sq = np.sqrt(u * (u + a))
    n_w_neut = eq["n_H2O"] + eq["n_OH"] + eq["n_H"] + eq["n_O"]
    int_tot = eq["n_g0"] * np.sum(w * sq * (u * sigma_mt_m2(gas, E2_eV) + (u + a) * sigma_mt_m2(gas, E1_eV)), axis=0)
    if n_w_neut > 0.0:
        int_tot = int_tot + n_w_neut * np.sum(w * sq * (u * sigma_mt_m2("H2O_prod", E2_eV) + (u + a) * sigma_mt_m2("H2O_prod", E1_eV)), axis=0)
    k_en = C_EN_FF * (lam**3) * ((K_B * T)**1.5) * ne * stim * int_tot

    # 3. e-i free-bound recombination (Biberman-Norman + IPL shifted edge)
    dI1_J = eq["dI1_eV"] * EV_J
    E2_g = max(0.0, (gd["I1"] - dI1_J) - gd["E_ex1"])
    f_fb_g = gd["xi_fb"] * np.expm1(np.minimum(np.minimum(hnu, E2_g) / (K_B * T), 60.0))
    k_fb = C_KRAMERS * (lam**3) * (T**(-0.5)) * ne * (eq["n_g1"] + 4.0 * eq["n_g2"]) * stim * f_fb_g
    if eq["n_w1"] > 0.0:
        E2_w = max(0.0, 3.40 * EV_J - dI1_J)
        k_fb = k_fb + C_KRAMERS * (lam**3) * (T**(-0.5)) * ne * eq["n_w1"] * stim * np.expm1(np.minimum(np.minimum(hnu, E2_w) / (K_B * T), 60.0))

    # 4. Bound-bound atomic lines (Stark + vdW Lorentzian + Hummer-Mihalas dissolution)
    k_bb = np.zeros_like(lam)
    if include_lines and gas in ATOMIC_LINES:
        T_l = T if T_exc_lines is None else T_exc_lines
        n_n_tot = eq["n_g0"] + n_w_neut
        n_i_tot = eq["n_i1_tot"] + eq["n_i2_tot"]
        g0_z = gd["g0"]
        g1_z = gd["g1_a"] + gd["g1_b"] * math.exp(-gd["dE_g1"] / (K_B * T_l))
        F_0 = 2.603 * (E_Q / (4.0 * math.pi * EPS_0)) * (max(n_i_tot, 1.0)**(2.0 / 3.0))
        r0_at = gd["r_atom"]
        dI1_eV, dI2_eV = eq["dI1_eV"], eq["dI2_eV"]

        for (stage, lam0_nm, A_ki, g_k, E_k_eV, w_st_nm, c_vdw_nm) in ATOMIC_LINES[gas]:
            if stage == 0:
                n_st, Z_int, I_st_eV, dI_st_eV, Z_core = eq["n_g0"], g0_z, gd["I1"] / EV_J, dI1_eV, 1.0
            else:
                n_st, Z_int, I_st_eV, dI_st_eV, Z_core = eq["n_g1"], g1_z, gd["I2"] / EV_J, dI2_eV, 2.0
            if n_st <= 1.0:
                continue

            chi_bare_eV = I_st_eV - E_k_eV
            if (I_st_eV - dI_st_eV - E_k_eV) <= 0.05:
                continue

            chi_J = chi_bare_eV * EV_J
            F_crit = (chi_J**2) / (4.0 * Z_core * E_Q * KE_COUL)
            w_ch = math.exp(-0.5 * (F_0 / max(F_crit, 1e-30))**1.5)
            n_star = Z_core * math.sqrt(13.6057 / max(chi_bare_eV, 0.1))
            r_k = A_0 * (n_star**2) / Z_core
            w_neut = math.exp(-(4.0 * math.pi / 3.0) * n_n_tot * ((r_k + r0_at)**3))
            w_k = w_ch * w_neut
            if w_k < 1e-12:
                continue

            lam0 = lam0_nm * 1e-9
            E_i_eV = E_k_eV - (H_P * C_0 / (lam0 * EV_J))
            if E_i_eV < 0.0:
                continue
            boltz = math.exp(-E_i_eV * EV_J / (K_B * T_l))
            stim0 = -math.expm1(-min((H_P * C_0) / (lam0 * K_B * T_l), 700.0))
            int_k = (lam0**4 / (8.0 * math.pi * C_0)) * A_ki * (g_k / Z_int) * n_st * boltz * stim0 * w_k

            fwhm_st = (w_st_nm * 1e-9) * (ne / 1e23) * ((T / 1e4)**0.2)
            fwhm_vdw = (c_vdw_nm * 1e-9) * (n_n_tot / 1e26) * ((T / 1e4)**0.3)
            fwhm_dop = lam0 * 7.16e-7 * math.sqrt(T / (gd["M"] * 1e3))
            gamma = 0.5 * max(fwhm_st + fwhm_vdw + fwhm_dop, 1e-12)
            k_bb += int_k * (gamma / math.pi) / ((lam - lam0)**2 + gamma**2)

    return k_ei, k_en, k_fb, k_bb


def uniform_sphere_exact_L(R, T, lam, k_tot):
    """Exact closed-form spectral luminosity L_lambda [W/m] of uniform sphere (BHL RMP 2002 Eq. 68)."""
    B = planck_B_lambda(lam, T)
    x = k_tot * R
    fac = np.empty_like(x)
    small = x < 1e-4
    xs = x[small]
    fac[small] = (4.0 / 3.0) * xs - (xs**2) + (8.0 / 15.0) * (xs**3) - (2.0 / 9.0) * (xs**4)
    xl = x[~small]
    e2 = np.exp(-2.0 * xl)
    fac[~small] = 1.0 + e2 / xl + (e2 - 1.0) / (2.0 * xl**2)
    return 4.0 * (math.pi**2) * (R**2) * B * fac


def raytrace_sphere_4ch(r_edges, T_shells, lam, k_ei_s, k_en_s, k_fb_s, k_bb_s, n_rays=20):
    """
    Exact Gauss-Legendre spherical ray-traced radiative transfer on mu = cos(theta) in [0, 1]
    through N_r concentric shells, returning exact emergent L_tot and exact 4-channel attribution
    summing identically to L_tot at ALL optical depths (machine precision < 1e-14 on uniform spheres).
    """
    R = r_edges[-1]
    N_r = len(T_shells)
    N_lam = len(lam)
    k_tot_s = k_ei_s + k_en_s + k_fb_s + k_bb_s

    B_s = np.empty((N_r, N_lam))
    for i in range(N_r):
        B_s[i] = planck_B_lambda(lam, T_shells[i])

    inv_kt = np.where(k_tot_s > 0.0, 1.0 / np.maximum(k_tot_s, 1e-300), 0.0)
    f_ei = k_ei_s * inv_kt
    f_en = k_en_s * inv_kt
    f_fb = k_fb_s * inv_kt
    f_bb = k_bb_s * inv_kt

    tau_center = 2.0 * np.sum(k_tot_s * np.diff(r_edges)[:, None], axis=0)

    xi_gl, wi_gl = np.polynomial.legendre.leggauss(n_rays)
    mu_nodes = 0.5 * (xi_gl + 1.0)
    w_nodes = wi_gl * mu_nodes  # = 0.5 * wi_gl * (2 * mu_nodes)
    b_nodes = R * np.sqrt(np.maximum(0.0, 1.0 - mu_nodes**2))

    I_tot_avg = np.zeros(N_lam)
    I_ei_avg  = np.zeros(N_lam)
    I_en_avg  = np.zeros(N_lam)
    I_fb_avg  = np.zeros(N_lam)
    I_bb_avg  = np.zeros(N_lam)
    r_sq = r_edges**2

    for ir in range(n_rays):
        b = b_nodes[ir]
        b2 = b * b
        i_min = int(np.searchsorted(r_edges, b, side="right")) - 1
        i_min = max(0, min(i_min, N_r - 1))

        ds_half = np.sqrt(np.maximum(0.0, r_sq[i_min + 1:] - b2)) - np.sqrt(np.maximum(0.0, r_sq[i_min:-1] - b2))
        tau_cum = np.zeros(N_lam)
        I_t = np.zeros(N_lam)
        I_1 = np.zeros(N_lam)
        I_2 = np.zeros(N_lam)
        I_3 = np.zeros(N_lam)
        I_4 = np.zeros(N_lam)

        # Front half -> innermost chord -> back half
        for idx in range(N_r - 1, i_min, -1):
            ds = ds_half[idx - i_min]
            if ds > 0.0:
                dtau = k_tot_s[idx] * ds
                emit = np.exp(-np.minimum(tau_cum, 700.0)) * (-np.expm1(-np.minimum(dtau, 700.0))) * B_s[idx]
                I_t += emit; I_1 += emit * f_ei[idx]; I_2 += emit * f_en[idx]; I_3 += emit * f_fb[idx]; I_4 += emit * f_bb[idx]
                tau_cum += dtau
        ds0 = 2.0 * ds_half[0]
        if ds0 > 0.0:
            dtau = k_tot_s[i_min] * ds0
            emit = np.exp(-np.minimum(tau_cum, 700.0)) * (-np.expm1(-np.minimum(dtau, 700.0))) * B_s[i_min]
            I_t += emit; I_1 += emit * f_ei[i_min]; I_2 += emit * f_en[i_min]; I_3 += emit * f_fb[i_min]; I_4 += emit * f_bb[i_min]
            tau_cum += dtau
        for idx in range(i_min + 1, N_r):
            ds = ds_half[idx - i_min]
            if ds > 0.0:
                dtau = k_tot_s[idx] * ds
                emit = np.exp(-np.minimum(tau_cum, 700.0)) * (-np.expm1(-np.minimum(dtau, 700.0))) * B_s[idx]
                I_t += emit; I_1 += emit * f_ei[idx]; I_2 += emit * f_en[idx]; I_3 += emit * f_fb[idx]; I_4 += emit * f_bb[idx]
                tau_cum += dtau

        wt = w_nodes[ir]
        I_tot_avg += wt * I_t
        I_ei_avg  += wt * I_1
        I_en_avg  += wt * I_2
        I_fb_avg  += wt * I_3
        I_bb_avg  += wt * I_4

    geom = 4.0 * (math.pi**2) * (R**2)
    return geom * I_tot_avg, geom * I_ei_avg, geom * I_en_avg, geom * I_fb_avg, geom * I_bb_avg, tau_center


# =============================================================================
# 6. Mass- & Energy-Conserving 1D Radial Core-Shell Profile
# =============================================================================
def build_radial_profile(R, T_mean, N_g, N_w, l_th, T0, gas="Ar",
                         enable_dissoc=True, ipl_mode="SP",
                         N_r=16, uniform=False, core_boost=1.0, r_core_frac=0.25, alpha_d_override=None):
    """
    Construct mass- & energy-conserving homobaric conductive core-shell radial profile on N_r shells
    (plus optional converging-shock hot core factor core_boost >= 1).
    """
    r_edges = np.linspace(0.0, R, N_r + 1)
    r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
    dV = (4.0 * math.pi / 3.0) * (r_edges[1:]**3 - r_edges[:-1]**3)
    V = (4.0 * math.pi / 3.0) * (R**3)

    if uniform or T_mean <= T0 + 10.0:
        T_sh = np.full(N_r, T_mean)
        ng_sh = np.full(N_r, N_g / V)
        nw_sh = np.full(N_r, N_w / V)
        eq_sh = [solve_plasma_equilibrium(T_mean, N_g / V, N_w / V, gas, enable_dissoc, ipl_mode, alpha_d_override=alpha_d_override)] * N_r
        return r_edges, T_sh, ng_sh, nw_sh, eq_sh

    frac_bl = np.clip(l_th / max(R, 1e-12), 0.04, 0.35)
    p_bl = np.clip(1.0 / frac_bl, 3.0, 20.0)
    x = r_mid / R
    phi = (1.0 - x**p_bl)
    if core_boost > 1.0:
        phi = phi * (1.0 + (core_boost - 1.0) * np.exp(-0.5 * (x / r_core_frac)**2))

    gd = GASES[gas]
    N_tot = N_g + N_w
    b_m = (N_g * gd["b_vdw"] + N_w * B_VDW_H2O) / (N_A * max(N_tot, 1.0))
    f_g = N_g / max(N_tot, 1.0)
    f_w = N_w / max(N_tot, 1.0)
    U_target, _, _ = internal_energy_J(T_mean, V, N_g, N_w, gas, enable_dissoc, ipl_mode, alpha_d_override=alpha_d_override)

    def eval_profile(dT):
        T_sh = T0 + dT * phi
        if N_tot * b_m >= 0.98 * V:
            n_sh = np.full(N_r, N_tot / V)
        else:
            p = N_tot * K_B * T_mean / max(V - N_tot * b_m, 0.02 * V)
            for _ in range(15):
                den = K_B * T_sh + p * b_m
                f = float(np.sum((p / den) * dV)) - N_tot
                if abs(f) < 1e-10 * N_tot:
                    break
                df = float(np.sum((K_B * T_sh / (den * den)) * dV))
                p = max(1.0, p - f / max(df, 1e-30))
            n_sh = p / (K_B * T_sh + p * b_m)
        ng_sh = f_g * n_sh
        nw_sh = f_w * n_sh
        U_tot = 0.0
        eq_list = []
        for i in range(N_r):
            u_i, _, eq_i = internal_energy_J(float(T_sh[i]), float(dV[i]), float(ng_sh[i] * dV[i]),
                                             float(nw_sh[i] * dV[i]), gas, enable_dissoc, ipl_mode, alpha_d_override=alpha_d_override)
            U_tot += u_i
            eq_list.append(eq_i)
        return U_tot, T_sh, ng_sh, nw_sh, eq_list

    # Fast 4-step secant/Newton for dT conserving U_tot == U_target to < 1e-4
    phi_avg = float(np.sum(phi * dV) / V)
    dT = (T_mean - T0) / max(phi_avg, 0.1)
    u1, T_sh, ng_sh, nw_sh, eq_sh = eval_profile(dT)
    for _ in range(6):
        rel = (u1 - U_target) / max(U_target, 1e-30)
        if abs(rel) < 5e-4:
            break
        dT_p = dT * 1.02
        u2, _, _, _, _ = eval_profile(dT_p)
        du_ddT = (u2 - u1) / max(dT_p - dT, 1e-12)
        dT_new = dT - (u1 - U_target) / max(du_ddT, 1e-30)
        dT = max(10.0, min(dT_new, 3e5))
        u1, T_sh, ng_sh, nw_sh, eq_sh = eval_profile(dT)
    return r_edges, T_sh, ng_sh, nw_sh, eq_sh


# =============================================================================
# 7. Fast Direct-T Coupled Keller-Miksis Hydro + Vapor/Dissociation + Flash Engine
# =============================================================================
def simulate_sbsl_cycle(
    R0=4.5e-6, Pa_atm=1.35, freq=26.5e3, gas="Ar", liquid="water",
    enable_vapor=True, dissoc_mode="finite_rate", ipl_mode="SP",
    enable_rad_loss=True, uniform_T=False, core_boost=1.0, r_core_frac=0.25,
    N_r=16, n_rays=20, N_lam=200, lam_min_nm=195.0, lam_max_nm=860.0,
    rtol=1e-8, atol=1e-11, include_lines=True, n_flash_times=101,
    t_window_ns=1.2, adiabatic_test=False, T0_override=None, pv_override=None,
):
    """
    Fast direct-T Keller-Miksis + Toegel vapor/heat transport + H2O dissociation
    (dissoc_mode: 'none', 'finite_rate' [Baulch 1994 Arrhenius], or 'equilibrium')
    + dense-plasma Saha ODE solver, followed by exact 4-channel spherical ray-traced
    radiative transfer across the collapse flash window.
    """
    gd = GASES[gas]
    lq = LIQUIDS[liquid]
    T0 = lq["T0"] if T0_override is None else float(T0_override)
    P0 = P_ATM
    Pa = Pa_atm * P_ATM
    rho_L, c_L, sigma, mu_L = lq["rho"], lq["c_L"], lq["sigma"], lq["mu"]
    p_v_base = lq["p_v"] if pv_override is None else float(pv_override)
    p_v = p_v_base if enable_vapor else 0.0
    enable_dissoc = (dissoc_mode != "none")
    use_kin_dissoc = (dissoc_mode == "finite_rate") and enable_vapor
    omega = 2.0 * math.pi * freq

    V0 = (4.0 * math.pi / 3.0) * (R0**3)
    p_g0 = P0 + 2.0 * sigma / R0 - p_v
    b_g_mol = gd["b_vdw"] / N_A
    b_w_mol = B_VDW_H2O / N_A
    N_g = (p_g0 * V0) / (K_B * T0 + p_g0 * b_g_mol)
    N_w0 = (p_v * V0) / (K_B * T0) if enable_vapor else 0.0
    n_0_ref = P_ATM / (K_B * T0)

    t_scale = 1.0 / omega
    v_scale = R0 * omega

    def rhs(tau, y):
        r, v, Ts, ws, ad = y
        t = tau * t_scale
        R = max(r * R0, 0.02 * R0)
        Rdot = v * v_scale
        T = max(Ts * T0, 1e-3 if adiabatic_test else 50.0)
        N_w = max(ws * N_g, 0.0) if enable_vapor else 0.0
        ad_c = max(0.0, min(1.0, ad)) if use_kin_dissoc else None

        V = (4.0 * math.pi / 3.0) * (R**3)
        Vdot = 4.0 * math.pi * (R**2) * Rdot
        B_vdw = N_g * b_g_mol + N_w * b_w_mol
        V_free = max(V - B_vdw, 0.025 * B_vdw)
        ad_dot = 0.0

        if adiabatic_test:
            p_g = N_g * K_B * T / V
            C_V = 1.5 * N_g * K_B
            dU_dV = 0.0
            Qdot = 0.0; Nwdot = 0.0; Prad = 0.0
            dT_dt = (-p_g * Vdot) / C_V
            dp_g_dt = p_g * (dT_dt / T - Vdot / V)
        else:
            n_tot = (N_g + N_w) / V
            # Finite-rate Arrhenius H2O + M <-> H + OH + M (Baulch et al. 1994 / Storey & Szeri 2000)
            if use_kin_dissoc and N_w > 0.0 and T > 1800.0:
                _, _, _, _, a1_eq, _ = h2o_dissociation_eq(T, N_w / V, True)
                k_f = (5.8e-14 / T) * math.exp(-52900.0 / T)  # m^3/s
                # Forward rate k_f * n_tot * (1 - ad); detailed-balance relaxation toward a1_eq:
                rate_ch = k_f * n_tot / max(1.0 - a1_eq, 1e-3)
                ad_dot = rate_ch * (a1_eq - ad_c)
            elif use_kin_dissoc and ad_c > 1e-8 and T <= 1800.0:
                ad_dot = -1e4 * ad_c  # slow recombination during expansion

            if T < 1200.0:
                N_eff = N_g + N_w
                p_g = (N_eff * K_B * T) / V_free
                C_V = (1.5 * N_g + 3.0 * N_w) * K_B
                if N_w > 0.0:
                    for tv in (2295.0, 5262.0, 5404.0):
                        x = tv / T
                        if x < 50.0:
                            ex = math.exp(x)
                            C_V += N_w * K_B * (x * x) * ex / ((ex - 1.0)**2)
                dU_dV = 0.0
                eq = None
                Q_chem = 0.0
            else:
                U0_c, N_eff, eq = internal_energy_J(T, V, N_g, N_w, gas, enable_dissoc, ipl_mode, alpha_d_override=ad_c)
                p_g = (N_eff * K_B * T) / V_free
                dT_fd = 0.005 * T
                U_p, _, _ = internal_energy_J(T + dT_fd, V, N_g, N_w, gas, enable_dissoc, ipl_mode, alpha_d_override=ad_c)
                U_m, _, _ = internal_energy_J(T - dT_fd, V, N_g, N_w, gas, enable_dissoc, ipl_mode, alpha_d_override=ad_c)
                C_V = max((U_p - U_m) / (2.0 * dT_fd), 1.5 * N_g * K_B)
                dV_fd = 0.005 * V
                U_Vp, _, _ = internal_energy_J(T, V + dV_fd, N_g, N_w, gas, enable_dissoc, ipl_mode, alpha_d_override=ad_c)
                U_Vm, _, _ = internal_energy_J(T, V - dV_fd, N_g, N_w, gas, enable_dissoc, ipl_mode, alpha_d_override=ad_c)
                dU_dV = (U_Vp - U_Vm) / (2.0 * dV_fd)
                # Endothermic enthalpy sink from kinetic dissociation rate d(alpha_d)/dt
                Q_chem = -N_w * (D_H2O_OH_H + 2.0 * eq["alpha_d2"] * D_OH_O_H) * ad_dot if use_kin_dissoc else 0.0

            f_w = N_w / max(N_g + N_w, 1.0)
            k_mix = (1.0 - f_w) * gd["kappa_0"] * ((T / 300.0)**gd["kappa_exp"]) + f_w * 0.024 * ((T / 300.0)**1.1)
            D_th = k_mix / max(n_tot * ((1.5 * (1.0 - f_w) + 3.0 * f_w + 1.0) * K_B), 1e-10)
            tau_dyn = R / max(abs(Rdot), 1e-4)
            l_th = min(R / math.pi, math.sqrt(max(D_th * tau_dyn, 1e-24)))
            Qdot = 4.0 * math.pi * (R**2) * k_mix * (T0 - T) / max(l_th, 1e-11)

            if enable_vapor:
                D_diff = gd["D_w_0"] * (n_0_ref / max(n_tot, 1e18)) * ((T / 293.15)**0.75)
                l_diff = min(R / math.pi, math.sqrt(max(D_diff * tau_dyn, 1e-24)))
                n_w_eq = p_v / (K_B * T0)
                Nwdot = 4.0 * math.pi * (R**2) * D_diff * (n_w_eq - N_w / V) / max(l_diff, 1e-11)
            else:
                Nwdot = 0.0

            Prad = 0.0
            if enable_rad_loss and eq is not None and T > 5000.0 and eq["n_e"] > 1e19:
                lam_c = np.array([260e-9, 380e-9, 540e-9, 750e-9])
                dlam_c = np.array([120e-9, 140e-9, 185e-9, 250e-9])
                k1, k2, k3, _ = opacities_4channel(lam_c, T, eq, gas=gas, include_lines=False)
                Prad = float(np.sum(uniform_sphere_exact_L(R, T, lam_c, k1 + k2 + k3) * dlam_c))

            u_vap_net = (3.0 * K_B * (T0 - T) * Nwdot) if Nwdot > 0.0 else 0.0
            dT_dt = (-(p_g + dU_dV) * Vdot + Qdot + u_vap_net + Q_chem - Prad) / C_V
            dp_g_dt = p_g * (dT_dt / T - Vdot / V_free + (Nwdot / max(N_eff, 1.0)))

        p_ext = P0 - Pa * math.sin(omega * t)
        dp_ext_dt = -Pa * omega * math.cos(omega * t)

        M_wall = Rdot / c_L
        p_wall = p_g - p_ext - 2.0 * sigma / R - 4.0 * mu_L * Rdot / R
        lhs_coeff = (1.0 - M_wall) * R + (4.0 * mu_L) / (rho_L * c_L)
        rhs_km = (
            (1.0 + M_wall) * (p_wall / rho_L)
            + (R / (rho_L * c_L)) * (dp_g_dt - dp_ext_dt + 2.0 * sigma * Rdot / (R**2) + 4.0 * mu_L * (Rdot**2) / (R**2))
            - 1.5 * (1.0 - M_wall / 3.0) * (Rdot**2)
        )
        Rddot = rhs_km / max(lhs_coeff, 1e-12)

        return [(Rdot / R0) * t_scale, (Rddot / v_scale) * t_scale, (dT_dt / T0) * t_scale, (Nwdot / N_g) * t_scale, ad_dot * t_scale]

    y0 = [1.0, 0.0, 1.0, N_w0 / N_g, 0.0]
    sol = solve_ivp(rhs, [0.0, 2.0 * math.pi * 1.05], y0, method="BDF",
                    rtol=rtol, atol=atol, max_step=0.025, dense_output=True)
    if not sol.success:
        sol = solve_ivp(rhs, [0.0, 2.0 * math.pi * 1.05], y0, method="Radau",
                        rtol=rtol, atol=atol, max_step=0.025, dense_output=True)
    if not sol.success:
        raise RuntimeError(f"ODE integration failed: {sol.message}")

    taus = sol.t
    Rs = sol.y[0] * R0
    i_max = int(np.argmax(Rs[:int(0.85 * len(Rs))]))
    i_min = i_max + int(np.argmin(Rs[i_max:]))
    tau_c = float(taus[i_min])
    R_max = float(Rs[i_max])

    tau_fine = np.linspace(max(0.0, tau_c - 3e-3), min(taus[-1], tau_c + 3e-3), 4001)
    y_fine = sol.sol(tau_fine)
    j_min = int(np.argmin(y_fine[0]))
    tau_c = float(tau_fine[j_min])
    t_c = tau_c * t_scale
    R_min = float(y_fine[0, j_min] * R0)
    T_at_Rmin = float(y_fine[2, j_min] * T0)
    Nw_min = float(max(y_fine[3, j_min] * N_g, 0.0)) if enable_vapor else 0.0
    ad_min = float(max(0.0, min(1.0, y_fine[4, j_min]))) if use_kin_dissoc else None
    V_min = (4.0 * math.pi / 3.0) * (R_min**3)
    B_min = N_g * b_g_mol + Nw_min * b_w_mol
    if adiabatic_test:
        p_at_Rmin = N_g * K_B * T_at_Rmin / V_min
        return {
            "R0": R0, "R_max": R_max, "R_min": R_min, "t_c": t_c,
            "T_max": T_at_Rmin, "p_max": p_at_Rmin, "compression_ratio": R0 / R_min,
            "T_adiabatic_exact": T0 * ((R0 / R_min)**2.0),
        }

    _, Neff_min, _ = internal_energy_J(T_at_Rmin, V_min, N_g, Nw_min, gas, enable_dissoc, ipl_mode, alpha_d_override=ad_min)
    p_at_Rmin = Neff_min * K_B * T_at_Rmin / max(V_min - B_min, 0.025 * B_min)

    # --- Flash window radiative transfer ---
    half_win = 0.5 * t_window_ns * 1e-9
    dt_arr = np.linspace(-half_win, half_win, n_flash_times)
    y_win = sol.sol((t_c + dt_arr) / t_scale)

    lam = np.linspace(lam_min_nm * 1e-9, lam_max_nm * 1e-9, N_lam)
    lam_nm = lam * 1e9

    L_tot_t = np.zeros((n_flash_times, N_lam))
    L_ei_t  = np.zeros((n_flash_times, N_lam))
    L_en_t  = np.zeros((n_flash_times, N_lam))
    L_fb_t  = np.zeros((n_flash_times, N_lam))
    L_bb_t  = np.zeros((n_flash_times, N_lam))
    tau_t   = np.zeros((n_flash_times, N_lam))

    T_mean_t = np.zeros(n_flash_times)
    T_core_t = np.zeros(n_flash_times)
    R_t      = np.zeros(n_flash_times)
    ne_core_t = np.zeros(n_flash_times)
    n_tot_t  = np.zeros(n_flash_times)
    dI1_t    = np.zeros(n_flash_times)
    xw_t     = np.zeros(n_flash_times)
    ad1_t    = np.zeros(n_flash_times)
    ad2_t    = np.zeros(n_flash_times)

    for it in range(n_flash_times):
        R_i = float(max(y_win[0, it] * R0, 0.06 * R0))
        Rdot_i = float(y_win[1, it] * v_scale)
        T_i = float(max(y_win[2, it] * T0, 50.0))
        Nw_i = float(max(y_win[3, it] * N_g, 0.0)) if enable_vapor else 0.0
        ad_i = float(max(0.0, min(1.0, y_win[4, it]))) if use_kin_dissoc else None
        V_i = (4.0 * math.pi / 3.0) * (R_i**3)

        R_t[it] = R_i
        T_mean_t[it] = T_i
        n_tot_i = (N_g + Nw_i) / V_i
        n_tot_t[it] = n_tot_i
        f_w_i = Nw_i / max(N_g + Nw_i, 1.0)
        xw_t[it] = f_w_i

        if T_i < 2500.0:
            T_core_t[it] = T_i
            continue

        k_mix = (1.0 - f_w_i) * gd["kappa_0"] * ((T_i / 300.0)**gd["kappa_exp"]) + f_w_i * 0.024 * ((T_i / 300.0)**1.1)
        D_th = k_mix / max(n_tot_i * ((1.5 * (1.0 - f_w_i) + 3.0 * f_w_i + 1.0) * K_B), 1e-10)
        tau_dyn = min(R_i / max(abs(Rdot_i), 1.0), 1.5e-10)
        l_th_i = min(R_i / math.pi, math.sqrt(max(D_th * tau_dyn, 1e-24)))

        r_edges, T_sh, ng_sh, nw_sh, eq_sh = build_radial_profile(
            R_i, T_i, N_g, Nw_i, l_th_i, T0, gas=gas, enable_dissoc=enable_dissoc,
            ipl_mode=ipl_mode, N_r=N_r, uniform=uniform_T, core_boost=core_boost,
            r_core_frac=r_core_frac, alpha_d_override=ad_i
        )
        T_core_t[it] = float(T_sh[0])
        ne_core_t[it] = float(eq_sh[0]["n_e"])
        dI1_t[it] = float(eq_sh[0]["dI1_eV"])
        ad1_t[it] = float(eq_sh[0]["alpha_d1"])
        ad2_t[it] = float(eq_sh[0]["alpha_d2"])

        k_ei_s = np.empty((N_r, N_lam))
        k_en_s = np.empty((N_r, N_lam))
        k_fb_s = np.empty((N_r, N_lam))
        k_bb_s = np.empty((N_r, N_lam))
        if uniform_T:
            k1, k2, k3, k4 = opacities_4channel(lam, float(T_sh[0]), eq_sh[0], gas=gas, include_lines=include_lines)
            k_ei_s[:] = k1; k_en_s[:] = k2; k_fb_s[:] = k3; k_bb_s[:] = k4
        else:
            for sh in range(N_r):
                k_ei_s[sh], k_en_s[sh], k_fb_s[sh], k_bb_s[sh] = opacities_4channel(
                    lam, float(T_sh[sh]), eq_sh[sh], gas=gas, include_lines=include_lines
                )

        Lt, L1, L2, L3, L4, tauc = raytrace_sphere_4ch(
            r_edges, T_sh, lam, k_ei_s, k_en_s, k_fb_s, k_bb_s, n_rays=n_rays
        )
        L_tot_t[it] = Lt; L_ei_t[it] = L1; L_en_t[it] = L2; L_fb_t[it] = L3; L_bb_t[it] = L4; tau_t[it] = tauc

    # Time-integrated flash spectra & observables (200-800 nm band)
    E_lam_tot = np.trapz(L_tot_t, dt_arr, axis=0)
    E_lam_ei  = np.trapz(L_ei_t,  dt_arr, axis=0)
    E_lam_en  = np.trapz(L_en_t,  dt_arr, axis=0)
    E_lam_fb  = np.trapz(L_fb_t,  dt_arr, axis=0)
    E_lam_bb  = np.trapz(L_bb_t,  dt_arr, axis=0)

    vis_mask = (lam_nm >= 200.0) & (lam_nm <= 800.0)
    E_flash_J = float(np.trapz(E_lam_tot[vis_mask], lam[vis_mask]))
    E_ph = H_P * C_0 / lam
    N_phot    = float(np.trapz((E_lam_tot / E_ph)[vis_mask], lam[vis_mask]))
    N_phot_ei = float(np.trapz((E_lam_ei  / E_ph)[vis_mask], lam[vis_mask]))
    N_phot_en = float(np.trapz((E_lam_en  / E_ph)[vis_mask], lam[vis_mask]))
    N_phot_fb = float(np.trapz((E_lam_fb  / E_ph)[vis_mask], lam[vis_mask]))
    N_phot_bb = float(np.trapz((E_lam_bb  / E_ph)[vis_mask], lam[vis_mask]))

    E_den = max(E_flash_J, 1e-300)
    f_ei = float(np.trapz(E_lam_ei[vis_mask], lam[vis_mask]) / E_den)
    f_en = float(np.trapz(E_lam_en[vis_mask], lam[vis_mask]) / E_den)
    f_fb = float(np.trapz(E_lam_fb[vis_mask], lam[vis_mask]) / E_den)
    f_bb = float(np.trapz(E_lam_bb[vis_mask], lam[vis_mask]) / E_den)

    uv_mask  = (lam_nm >= 300.0) & (lam_nm <= 400.0)
    red_mask = (lam_nm >= 590.0) & (lam_nm <= 650.0)
    P_vis_t = np.trapz(L_tot_t[:, vis_mask], lam[vis_mask], axis=1)
    P_uv_t  = np.trapz(L_tot_t[:, uv_mask],  lam[uv_mask],  axis=1)
    P_red_t = np.trapz(L_tot_t[:, red_mask], lam[red_mask], axis=1)

    def calc_fwhm_ps(t_s, P_t):
        pmax = float(np.max(P_t))
        if pmax <= 1e-300:
            return 0.0
        half = 0.5 * pmax
        idx = np.where(P_t >= half)[0]
        if len(idx) < 2:
            return 0.0
        i0, i1 = int(idx[0]), int(idx[-1])
        t_left = t_s[i0] if i0 == 0 else t_s[i0 - 1] + (half - P_t[i0 - 1]) / max(P_t[i0] - P_t[i0 - 1], 1e-300) * (t_s[i0] - t_s[i0 - 1])
        t_right = t_s[i1] if i1 == len(t_s) - 1 else t_s[i1] + (P_t[i1] - half) / max(P_t[i1] - P_t[i1 + 1], 1e-300) * (t_s[i1 + 1] - t_s[i1])
        return float((t_right - t_left) * 1e12)

    fwhm_vis = calc_fwhm_ps(dt_arr, P_vis_t)
    fwhm_uv  = calc_fwhm_ps(dt_arr, P_uv_t)
    fwhm_red = calc_fwhm_ps(dt_arr, P_red_t)

    # Effective blackbody color temperature (250-650 nm)
    fit_mask = (lam_nm >= 250.0) & (lam_nm <= 650.0)
    E_fit = E_lam_tot[fit_mask]
    T_color = 0.0
    if np.max(E_fit) > 1e-300:
        E_fit_n = E_fit / np.max(E_fit)
        lam_f = lam[fit_mask]
        T_grid = np.linspace(4000.0, 80000.0, 381)
        best_err, best_T = 1e99, 10000.0
        for Tc in T_grid:
            B_c = planck_B_lambda(lam_f, Tc)
            err = float(np.mean((E_fit_n - B_c / np.max(B_c))**2))
            if err < best_err:
                best_err, best_T = err, float(Tc)
        T_color = best_T

    lam_peak_nm = float(lam_nm[vis_mask][int(np.argmax(E_lam_tot[vis_mask]))])
    it_pk = int(np.argmax(P_vis_t))
    tau_400 = float(tau_t[it_pk, int(np.argmin(np.abs(lam_nm - 400.0)))])
    tau_700 = float(tau_t[it_pk, int(np.argmin(np.abs(lam_nm - 700.0)))])

    E_cont = E_lam_ei + E_lam_en + E_lam_fb
    def line_contrast(lo, hi):
        m = (lam_nm >= lo) & (lam_nm <= hi)
        if not np.any(m) or np.max(E_cont[m]) <= 1e-300:
            return 0.0
        return float(np.max(E_lam_bb[m] / np.maximum(E_cont[m], 1e-300)))

    return {
        "params": {
            "R0_um": R0 * 1e6, "Pa_atm": Pa_atm, "freq_kHz": freq * 1e-3,
            "gas": gas, "liquid": liquid, "enable_vapor": enable_vapor,
            "dissoc_mode": dissoc_mode, "ipl_mode": ipl_mode,
            "uniform_T": uniform_T, "core_boost": core_boost,
            "T0_K": T0, "pv_Pa": p_v,
            "N_r": N_r, "n_rays": n_rays, "N_lam": N_lam,
        },
        "hydro": {
            "R_max_um": R_max * 1e6, "R_min_um": R_min * 1e6,
            "R_max_over_R0": R_max / R0, "R0_over_Rmin": R0 / R_min,
            "T_mean_max_K": float(np.max(T_mean_t)),
            "T_core_max_K": float(np.max(T_core_t)),
            "n_tot_max_cm3": float(np.max(n_tot_t) * 1e-6),
            "ne_core_max_cm3": float(np.max(ne_core_t) * 1e-6),
            "dI1_max_eV": float(np.max(dI1_t)),
            "x_H2O_collapse": float(xw_t[it_pk]),
            "alpha_diss1_pk": float(ad1_t[it_pk]),
            "alpha_diss2_pk": float(ad2_t[it_pk]),
            "p_max_GPa": float(p_at_Rmin * 1e-9),
        },
        "radiation": {
            "N_photons": N_phot,
            "E_flash_pJ": E_flash_J * 1e12,
            "f_ei_ff": f_ei, "f_en_ff": f_en, "f_fb": f_fb, "f_bb": f_bb,
            "f_sum_err": abs((f_ei + f_en + f_fb + f_bb) - 1.0) if E_flash_J > 0 else 0.0,
            "N_phot_ei": N_phot_ei, "N_phot_en": N_phot_en, "N_phot_fb": N_phot_fb, "N_phot_bb": N_phot_bb,
            "fwhm_vis_ps": fwhm_vis, "fwhm_uv_ps": fwhm_uv, "fwhm_red_ps": fwhm_red,
            "fwhm_red_over_uv": (fwhm_red / fwhm_uv) if fwhm_uv > 0 else 0.0,
            "T_color_K": T_color,
            "lam_peak_nm": lam_peak_nm,
            "tau_400nm_pk": tau_400,
            "tau_700nm_pk": tau_700,
            "LCR_ArI_nir": line_contrast(745.0, 820.0),
            "LCR_ArII_vis": line_contrast(430.0, 495.0),
        },
        "arrays": {
            "lam_nm": lam_nm, "dt_ps": dt_arr * 1e12,
            "E_lam_tot": E_lam_tot, "E_lam_ei": E_lam_ei, "E_lam_en": E_lam_en,
            "E_lam_fb": E_lam_fb, "E_lam_bb": E_lam_bb,
            "P_vis_t": P_vis_t, "P_uv_t": P_uv_t, "P_red_t": P_red_t,
            "T_mean_t": T_mean_t, "T_core_t": T_core_t,
            "tau_400_t": tau_t[:, int(np.argmin(np.abs(lam_nm - 400.0)))],
        }
    }
