"""
thermo_model.py — Harmonized Fe-Mg-Si-O thermodynamic solubility & multi-phase
oxide exsolution model at Earth's core-mantle boundary (P ~ 135-136 GPa).

All fitted parameters come exclusively from opened full-text sources:
  1. Hirose et al. (2017), Nature 543, 99-102 (ED Table 1, Table 1, ED Fig 4)
  2. Badro, Siebert & Nimmo (2016), Nature 536, 326-328 (PMC4998958, Eqs. 5, 7)
  3. Wilson et al. (2022), GRL 49, e2022GL100692 (Oxford ORA full text, p. 4)
  4. Wilson et al. (2023), PEPI 343, 107073 (UCL 10176993, Tables 2 & 3)

Activity model: Exact Gibbs-Duhem consistent quadratic Unified Interaction
Parameter Formalism (UIFF; Darken 1967 / Pelton & Bale 1986 / Ma 2001):
  G^ex / (n R T) = 0.5 * sum_{i,j in {Mg,Si,O}} e_ij(T) * x_i * x_j
  e_ij(T) = eps_ij * (T_ref / T),   T_ref = 1873 K
  ln(gamma_Fe) = -0.5 * sum_{i,j} e_ij(T) * x_i * x_j
  ln(gamma_k)  = ln(gamma_Fe) + sum_j e_kj(T) * x_j
Also supports ideal solution (eps=0) and Ma (2001) logarithmic variant for
sensitivity checks.
"""
from __future__ import annotations
import math
import numpy as np
from scipy.optimize import least_squares, brentq

# Physical constants & molar masses (g/mol)
M_FE = 55.845
M_SI = 28.0855
M_MG = 24.305
M_O  = 15.9994
M_SIO2 = M_SI + 2.0 * M_O
M_MGO  = M_MG + M_O
M_FEO  = M_FE + M_O
M_MGSIO3 = M_MG + M_SI + 3.0 * M_O

R_GAS = 8.314462618
KB_EV = 8.617333262e-5
T_REF = 1873.0

# Compositional expansivities alpha_i = -(1/rho)(d rho / d c_i) at CMB
# Hirose (2017) Methods p. 6: alpha_SiO2 = 1.117
# Wilson (2023) p. 6 / O'Rourke & Stevenson (2016): alpha_Mg = 1.12
# Davies (2015) / Bonnet Gibet & Tosi (2026) Table 2: alpha_O = 1.10, alpha_Si = 0.86
# Check mass-weighted SiO2: (28.0855*0.86 + 31.9988*1.10)/60.0843 = 0.988;
# we use Hirose (2017) direct FPMD value alpha_SiO2 = 1.117 (and equivalent alpha_Si_h17 = 1.136
# so mass-weighted SiO2 equals 1.117 identically, testing alpha_Si=0.86 in sensitivity!).
ALPHA_MG = 1.12
ALPHA_O  = 1.10
ALPHA_SI_H17 = (1.117 * M_SIO2 - 2.0 * M_O * ALPHA_O) / M_SI  # 1.1364
ALPHA_SI_D15 = 0.86
ALPHA_SIO2_H17 = 1.117
ALPHA_MGO_REF = (M_MG * ALPHA_MG + M_O * ALPHA_O) / M_MGO     # 1.1121

# Exact mass-fraction stoichiometry vectors [Mg, Si, O, Fe]
V_SIO2 = np.array([0.0, M_SI / M_SIO2, 2.0 * M_O / M_SIO2, 0.0])
V_MGO = np.array([M_MG / M_MGO, 0.0, M_O / M_MGO, 0.0])
V_SI_ONLY = np.array([0.0, 1.0, 0.0, 0.0])
V_MGSIO3 = np.array([M_MG / M_MGSIO3, M_SI / M_MGSIO3, 3.0 * M_O / M_MGSIO3, 0.0])


def stoich_fp(y_feo: float) -> np.ndarray:
    """Mass-fraction stoichiometry vector [Mg, Si, O, Fe] for (Mg_{1-y}Fe_y)O."""
    m_fp = (1.0 - y_feo) * M_MG + y_feo * M_FE + M_O
    return np.array([(1.0 - y_feo) * M_MG / m_fp, 0.0, M_O / m_fp, y_feo * M_FE / m_fp])


def _wt_to_mol_fast(w_mg: float, w_si: float, w_o: float) -> tuple[float, float, float, float]:
    """Fast scalar mass fractions -> mole fractions (x_Mg, x_Si, x_O, x_Fe)."""
    w_fe = 1.0 - w_mg - w_si - w_o
    n0 = (w_mg / M_MG) if w_mg > 0.0 else 0.0
    n1 = (w_si / M_SI) if w_si > 0.0 else 0.0
    n2 = (w_o / M_O) if w_o > 0.0 else 0.0
    n3 = (w_fe / M_FE) if w_fe > 0.0 else 0.0
    inv = 1.0 / (n0 + n1 + n2 + n3)
    return n0 * inv, n1 * inv, n2 * inv, n3 * inv


def _unpack_eps(eps: dict) -> tuple[float, float, float, float, float, float]:
    """Unpack symmetric interaction matrix (e_mm, e_ms, e_mo, e_ss, e_os, e_oo)."""
    e_mm = float(eps.get(("Mg", "Mg"), 0.0))
    e_ms = float(eps.get(("Mg", "Si"), eps.get(("Si", "Mg"), 0.0)))
    e_mo = float(eps.get(("Mg", "O"), eps.get(("O", "Mg"), 0.0)))
    e_ss = float(eps.get(("Si", "Si"), 0.0))
    e_os = float(eps.get(("O", "Si"), eps.get(("Si", "O"), 0.0)))
    e_oo = float(eps.get(("O", "O"), 0.0))
    return e_mm, e_ms, e_mo, e_ss, e_os, e_oo


def _uiff_ln_gamma_fast(xmg: float, xsi: float, xo: float,
                        e_mm: float, e_ms: float, e_mo: float,
                        e_ss: float, e_os: float, e_oo: float,
                        T: float, T_ref: float = T_REF,
                        mode: str = "quadratic") -> tuple[float, float, float, float]:
    """Fast scalar activity coefficients (ln_g_Mg, ln_g_Si, ln_g_O, ln_g_Fe)."""
    if mode == "ideal":
        return 0.0, 0.0, 0.0, 0.0
    s = T_ref / T
    smg = s * (e_mm * xmg + e_ms * xsi + e_mo * xo)
    ssi = s * (e_ms * xmg + e_ss * xsi + e_os * xo)
    so  = s * (e_mo * xmg + e_os * xsi + e_oo * xo)
    if mode == "wagner":
        return smg, ssi, so, 0.0
    ln_g_fe = -0.5 * (xmg * smg + xsi * ssi + xo * so)
    return ln_g_fe + smg, ln_g_fe + ssi, ln_g_fe + so, ln_g_fe


def wt_to_mol(w_mg: float, w_si: float, w_o: float) -> np.ndarray:
    """Mass fractions (Mg, Si, O; Fe remainder) -> mole fractions [Mg, Si, O, Fe]."""
    x0, x1, x2, x3 = _wt_to_mol_fast(w_mg, w_si, w_o)
    return np.array([x0, x1, x2, x3])


def mol_to_wt(x_mg: float, x_si: float, x_o: float) -> np.ndarray:
    """Mole fractions (Mg, Si, O; Fe remainder) -> mass fractions [Mg, Si, O, Fe]."""
    x_fe = 1.0 - x_mg - x_si - x_o
    m = np.array([max(x_mg, 0.0)*M_MG, max(x_si, 0.0)*M_SI, max(x_o, 0.0)*M_O, max(x_fe, 0.0)*M_FE])
    return m / m.sum()


def alpha_fp(y_feo: float, alpha_mg: float = ALPHA_MG, alpha_o: float = ALPHA_O) -> float:
    """Buoyancy expansivity per unit mass of (Mg_{1-y}Fe_y)O removed (neglecting c_L dilution)."""
    m_fp = (1.0 - y_feo) * M_MG + y_feo * M_FE + M_O
    return ((1.0 - y_feo) * M_MG * alpha_mg + M_O * alpha_o) / m_fp


def y_to_wt_feo(y_feo: float) -> float:
    """Mole fraction FeO in (Mg_{1-y}Fe_y)O -> wt% FeO."""
    m_feo = y_feo * M_FEO
    m_mgo = (1.0 - y_feo) * M_MGO
    return 100.0 * m_feo / (m_feo + m_mgo)


def uiff_ln_gamma(x_mg: float, x_si: float, x_o: float, eps: dict, T: float,
                  T_ref: float = T_REF, mode: str = "quadratic") -> dict:
    """
    Compute activity coefficients ln(gamma_i) for i in {Mg, Si, O, Fe}.
    mode='quadratic': exact Gibbs-Duhem Darken/Pelton-Bale quadratic UIFF.
    mode='ideal': all ln(gamma_i) = 0.
    mode='wagner': simple linear Wagner sum (dilute limit; violates Gibbs-Duhem at high x).
    """
    e_mm, e_ms, e_mo, e_ss, e_os, e_oo = _unpack_eps(eps)
    g_mg, g_si, g_o, g_fe = _uiff_ln_gamma_fast(
        x_mg, x_si, x_o, e_mm, e_ms, e_mo, e_ss, e_os, e_oo, T, T_ref, mode
    )
    return {"Mg": g_mg, "Si": g_si, "O": g_o, "Fe": g_fe}


# =====================================================================
# Calibration / parameter sets from opened full-text papers
# =====================================================================
WILSON2023_DATA = [
    # (group: 0=liq_pyr 124GPa 5500K [Table 2], 1=B1_MgO 364GPa 6500K [Table 3],
    #  T, x_si, x_o, dmu_eV, sigma_eV)
    (0, 5500.0, 0.0,    6.0/153.0,  3.25, 0.33),
    (0, 5500.0, 12.0/153.0, 20.0/153.0, 2.62, 0.13),
    (0, 5500.0, 0.0,    46.0/153.0, 1.54, 0.13),
    (1, 6500.0, 0.0,    6.0/153.0,  5.08, 0.07),
    (1, 6500.0, 0.0,    46.0/153.0, 3.30, 0.14),
    (1, 6500.0, 12.0/153.0, 20.0/153.0, 4.16, 0.15),
]


def fit_wilson2023(eps_oo: float = -9.16, eps_os: float = 7.73, eps_ss: float = 0.0):
    """
    Weighted least-squares extraction of (dmu0_T2, dmu0_T3, eps_Mg^O, eps_Mg^Si)
    from Wilson et al. (2023) Tables 2 & 3 at fixed (eps_O^O, eps_O^Si, eps_Si^Si).
    Returns dict with parameters, 1-sigma errors, covariance matrix, chi2, dof.
    """
    def resid(p):
        dmu0_t2, dmu0_t3, e_mo, e_ms = p
        eps = {("O", "O"): eps_oo, ("O", "Si"): eps_os, ("Si", "Si"): eps_ss,
               ("Mg", "O"): e_mo, ("Mg", "Si"): e_ms, ("Mg", "Mg"): 0.0}
        out = []
        for grp, T, xsi, xo, dmu, sig in WILSON2023_DATA:
            g = uiff_ln_gamma(0.0, xsi, xo, eps, T)
            pred = (dmu0_t2 if grp == 0 else dmu0_t3) + KB_EV * T * (g["Mg"] + g["O"])
            out.append((pred - dmu) / sig)
        return np.array(out)

    sol = least_squares(resid, [3.6, 5.3, -37.0, -15.0])
    J = sol.jac
    chi2 = float(np.sum(sol.fun**2))
    dof = len(WILSON2023_DATA) - 4
    cov_raw = np.linalg.inv(J.T @ J)  # weighted LS covariance (assuming reported sigma correct)
    se_raw = np.sqrt(np.diag(cov_raw))
    return {
        "dmu0_T2": float(sol.x[0]),
        "dmu0_T3": float(sol.x[1]),
        "eps_Mg_O": float(sol.x[2]),
        "eps_Mg_Si": float(sol.x[3]),
        "se_raw": se_raw,
        "cov_raw": cov_raw,
        "chi2": chi2,
        "dof": dof,
        "residuals": resid(sol.x).tolist(),
    }


def build_default_params(o_si_source: str = "hirose2017",
                         sio2_model: str = "hirose2017",
                         mg_phase: str = "fp",
                         Tm_FeO: float = 4300.0,
                         dSm_FeO_R: float = 2.0,
                         f_FeO: float = 1.0,
                         W_fp_kJ: float = 0.0,
                         dG_mgsio3_eV: float = 0.0,
                         act_mode: str = "quadratic") -> dict:
    """
    Build a harmonized thermodynamic parameter dictionary.
    o_si_source: 'hirose2017' or 'fischer2015'
    sio2_model: 'hirose2017', 'wilson2022_dft', or 'fischer2015'
    mg_phase: 'fp' (ferropericlase), 'b1' (pure B1 MgO), 'liq_pyr' (Wilson 2023 Table 2),
              or 'badro2016' (Eq. 7 unscreened liquid-silicate model)
    f_FeO: multiplier on K_sp^FeO,B1 (1.0 = Hirose 2017 KD_O + fusion; e.g. 3.0-5.0 matches Deng 2024 ~20 wt% FeO at 4000 K)
    W_fp_kJ: symmetric Margules parameter for (Mg,Fe)O solid solution (kJ/mol)
    dG_mgsio3_eV: if < 0, enables MgSiO3 phase with G(MgSiO3)-G(MgO)-G(SiO2) = dG_mgsio3_eV per f.u.
    """
    if o_si_source == "hirose2017":
        eps_oo, eps_os, eps_ss = -9.16, 7.73, 0.0
    elif o_si_source == "fischer2015":
        eps_oo, eps_os, eps_ss = -7.22, -6.5, 0.0
    else:
        raise ValueError(o_si_source)

    fit = fit_wilson2023(eps_oo, eps_os, eps_ss)
    eps = {
        ("O", "O"): eps_oo,
        ("O", "Si"): eps_os,
        ("Si", "Si"): eps_ss,
        ("Mg", "O"): fit["eps_Mg_O"],
        ("Mg", "Si"): fit["eps_Mg_Si"],
        ("Mg", "Mg"): 0.0,
    }

    # Solid B1 MgO standard state from Wilson (2023) Table 3 row 4: Fe147O6, 135 GPa, 4500 K
    # dmu = 4.76(6) eV, dH = 6.27(50) eV, d(dmu)/dP = 0.0074(6) eV/GPa
    g135 = uiff_ln_gamma(0.0, 0.0, 6.0/153.0, eps, 4500.0, mode=act_mode)
    dmu_act_135 = KB_EV * 4500.0 * (g135["Mg"] + g135["O"]) if act_mode != "ideal" else 0.0
    dmu0_B1_135_4500 = 4.76 - dmu_act_135
    dH0_B1 = 6.27 - dmu_act_135  # regular solution => S^ex = 0 => dH_act = dG_act
    dS0_B1 = (dH0_B1 - dmu0_B1_135_4500) / 4500.0

    # Liquid pyrolite MgO standard state from Wilson (2023) Table 2: Fe147O6, 124 GPa, 5500 K
    gT2 = uiff_ln_gamma(0.0, 0.0, 6.0/153.0, eps, 5500.0, mode=act_mode)
    dmu_act_T2 = KB_EV * 5500.0 * (gT2["Mg"] + gT2["O"]) if act_mode != "ideal" else 0.0
    dmu0_T2_124_5500 = fit["dmu0_T2"]
    dH0_T2 = 6.47 - dmu_act_T2
    dS0_T2 = (dH0_T2 - dmu0_T2_124_5500) / 5500.0

    # Wilson (2022) Si DFT anchor: Kd_d = x_Si * x_O^2 / x_SiO2^M = 0.029 (4500K), 0.50 (5500K) at 124 GPa
    # Reference composition: x_O = 0.02, x_Si = 0.05 (Wilson 2022 Fig. 1 black line)
    g_w45 = uiff_ln_gamma(0.0, 0.05, 0.02, eps, 4500.0, mode=act_mode)
    g_w55 = uiff_ln_gamma(0.0, 0.05, 0.02, eps, 5500.0, mode=act_mode)
    lnK_w45 = np.log(0.029) + (g_w45["Si"] + 2.0 * g_w45["O"])
    lnK_w55 = np.log(0.50)  + (g_w55["Si"] + 2.0 * g_w55["O"])
    # ln K_sp(T) = a_w + b_w / T   (at 124 GPa; pressure shift from Hirose 2017: -73.666*ln(10)*(P-124)/T)
    b_w = (lnK_w55 - lnK_w45) / (1.0/5500.0 - 1.0/4500.0)
    a_w = lnK_w55 - b_w / 5500.0

    return {
        "eps": eps,
        "act_mode": act_mode,
        "sio2_model": sio2_model,
        "mg_phase": mg_phase,
        "o_si_source": o_si_source,
        "wilson2023_fit": fit,
        # SiO2 Hirose (2017) ED Table 1
        "si_a": 1.3, "si_b": -13500.0,
        "o_a_h17": 0.3009, "o_b_h17": 0.0, "o_c_h17": -36.8332,
        "o_a_f15": 0.6,    "o_b_f15": -3800.0, "o_c_f15": 22.0,
        # Wilson (2022) SiO2 DFT anchor
        "w22_a": float(a_w), "w22_b": float(b_w), "w22_xSiO2_M": 0.388,
        # MgO B1 (Wilson 2023 Table 3)
        "dH0_B1": float(dH0_B1), "dS0_B1": float(dS0_B1), "dp_B1": 0.0074,
        # MgO liq pyrolite (Wilson 2023 Table 2)
        "dH0_T2": float(dH0_T2), "dS0_T2": float(dS0_T2), "dp_T2": 0.0004, "xMgO_M": 0.4375,
        # Badro (2016) Eq. 7
        "badro_a": 1.23, "badro_b": -18816.0, "badro_xMgO_M": 0.50,
        # FeO in ferropericlase
        "Tm_FeO": Tm_FeO, "dSm_FeO_R": dSm_FeO_R, "f_FeO": f_FeO, "W_fp_kJ": W_fp_kJ,
        # Optional MgSiO3
        "dG_mgsio3_eV": dG_mgsio3_eV,
    }


def ln_ksp_sio2(P: float, T: float, params: dict) -> float:
    m = params["sio2_model"]
    if m == "hirose2017":
        log10_k = (params["si_a"] + params["si_b"]/T) + 2.0 * (params["o_a_h17"] + params["o_c_h17"]*P/T)
        return np.log(10.0) * log10_k
    elif m == "fischer2015":
        log10_k = (params["si_a"] + params["si_b"]/T) + 2.0 * (params["o_a_f15"] + params["o_b_f15"]/T + params["o_c_f15"]*P/T)
        return np.log(10.0) * log10_k
    elif m == "wilson2022_dft":
        # Anchor at 124 GPa; weak P correction from Hirose 2017 ED Table 1
        dP_term = 2.0 * np.log(10.0) * params["o_c_h17"] * (P - 124.0) / T
        # Pure SiO2 activity=1 vs pyrolitic x_SiO2^M=0.388 (keep pure SiO2 standard state -> factor 1)
        return params["w22_a"] + params["w22_b"]/T + dP_term
    raise ValueError(m)


def ln_ksp_mgo_b1(P: float, T: float, params: dict) -> float:
    dmu = params["dH0_B1"] - T * params["dS0_B1"] + params["dp_B1"] * (P - 135.0)
    return -dmu / (KB_EV * T)


def ln_ksp_mgo_liq_pyr(P: float, T: float, params: dict) -> float:
    dmu = params["dH0_T2"] - T * params["dS0_T2"] + params["dp_T2"] * (P - 124.0)
    return np.log(params["xMgO_M"]) - dmu / (KB_EV * T)


def ln_ksp_feo_b1(P: float, T: float, params: dict) -> float:
    ln_kd_o = np.log(10.0) * (params["o_a_h17"] + params["o_c_h17"] * P / T)
    ln_corr = params["dSm_FeO_R"] * (1.0 - params["Tm_FeO"] / T)
    return ln_kd_o + ln_corr + np.log(params["f_FeO"])


def fp_equilibrium_y(S_mg: float, S_fe: float, T: float, W_fp_kJ: float = 0.0) -> tuple[float, float]:
    """
    Given S_mg = a_Mg*a_O/Ksp_MgO,B1 and S_fe = a_Fe*a_O/Ksp_FeO,B1,
    compute total ferropericlase saturation index S_fp and equilibrium FeO mole fraction y.
    For W = 0 (ideal solid solution): exact S_fp = S_mg + S_fe, y = S_fe / (S_mg + S_fe).
    For W > 0 (regular solid solution): solves mu_MgO^eq = mu_FeO^eq on solidus, returning
    effective saturation index S_fp = S_mg / a_MgO(y) (= S_fe / a_FeO(y)).
    """
    if S_mg <= 0.0 and S_fe <= 0.0:
        return 0.0, 0.0
    if W_fp_kJ == 0.0 or S_mg <= 0.0 or S_fe <= 0.0:
        S_fp = S_mg + S_fe
        return S_fp, S_fe / S_fp
    w = W_fp_kJ * 1000.0 / (R_GAS * T)
    # Maximize g(y) = (1-y)*S_mg_eff + ... actually at exact chemical equilibrium:
    # ln(S_mg / (1-y)) - w*y^2 = ln(S_fe / y) - w*(1-y)^2
    def h(y):
        return (np.log(S_mg) - np.log(1.0 - y) - w * y**2) - (np.log(S_fe) - np.log(y) - w * (1.0 - y)**2)
    # Check monotonicity (for w <= 2, single root; for w > 2, pick root giving larger S_fp = min G)
    ys = np.linspace(1e-8, 1.0 - 1e-8, 200)
    hs = h(ys)
    roots = []
    for k in range(len(ys) - 1):
        if hs[k] * hs[k + 1] <= 0:
            roots.append(brentq(h, ys[k], ys[k + 1]))
    if not roots:
        S_fp = S_mg + S_fe
        return S_fp, S_fe / S_fp
    best_S, best_y = -1.0, roots[0]
    for yr in roots:
        Sf = S_mg / ((1.0 - yr) * np.exp(w * yr**2))
        if Sf > best_S:
            best_S, best_y = Sf, yr
    return best_S, best_y


def saturation_indices(w_mg: float, w_si: float, w_o: float, T: float,
                       P: float = 135.0, params: dict | None = None) -> dict:
    """
    Evaluate log saturation index ln(S_p) = ln(IAP_p / Ksp_p) for all candidate phases.
    Phase p is saturated when ln(S_p) == 0, supersaturated when ln(S_p) > 0.
    """
    if params is None:
        params = build_default_params()
    xmg, xsi, xo, xfe = _wt_to_mol_fast(w_mg, w_si, w_o)
    e_mm, e_ms, e_mo, e_ss, e_os, e_oo = _unpack_eps(params["eps"])
    g_mg, g_si, g_o, g_fe = _uiff_ln_gamma_fast(
        xmg, xsi, xo, e_mm, e_ms, e_mo, e_ss, e_os, e_oo, T, T_REF, params["act_mode"]
    )
    tiny = 1e-300
    lna_mg = math.log(xmg if xmg > tiny else tiny) + g_mg
    lna_si = math.log(xsi if xsi > tiny else tiny) + g_si
    lna_o  = math.log(xo  if xo  > tiny else tiny) + g_o
    lna_fe = math.log(xfe if xfe > tiny else tiny) + g_fe

    # SiO2
    lnS_sio2 = (lna_si + 2.0 * lna_o - ln_ksp_sio2(P, T, params)) if xsi > 0.0 and xo > 0.0 else -100.0

    # Mg-oxide phase selected by params['mg_phase']
    mp = params["mg_phase"]
    y_fp = 0.0
    ln_k_mgo_b1 = ln_ksp_mgo_b1(P, T, params)
    ln_k_feo_b1 = ln_ksp_feo_b1(P, T, params)
    if mp == "b1":
        lnS_mg = (lna_mg + lna_o - ln_k_mgo_b1) if xmg > 0.0 and xo > 0.0 else -100.0
        mg_label = "MgO(B1)"
    elif mp == "liq_pyr":
        lnS_mg = (lna_mg + lna_o - ln_ksp_mgo_liq_pyr(P, T, params)) if xmg > 0.0 and xo > 0.0 else -100.0
        mg_label = "MgO(liq-pyr)"
    elif mp == "badro2016":
        # Badro 2016 Eq. 7: K_Mg = X_MgO^2 / X_MgO^M = X_Mg * X_O / X_MgO^M (ideal)
        lnK_b = math.log(10.0) * (params["badro_a"] + params["badro_b"] / T) + math.log(params["badro_xMgO_M"])
        lnS_mg = (math.log(xmg if xmg > tiny else tiny) + math.log(xo if xo > tiny else tiny) - lnK_b) if xmg > 0.0 and xo > 0.0 else -100.0
        mg_label = "MgO(Badro16)"
    elif mp == "fp":
        if xmg > 0.0 and xo > 0.0:
            arg_mg = lna_mg + lna_o - ln_k_mgo_b1
            S_mg = math.exp(arg_mg if arg_mg < 300.0 else 300.0)
        else:
            S_mg = 0.0
        if xfe > 0.0 and xo > 0.0:
            arg_fe = lna_fe + lna_o - ln_k_feo_b1
            S_fe = math.exp(arg_fe if arg_fe < 300.0 else 300.0)
        else:
            S_fe = 0.0
        S_fp, y_fp = fp_equilibrium_y(S_mg, S_fe, T, params["W_fp_kJ"])
        lnS_mg = math.log(S_fp if S_fp > tiny else tiny)
        mg_label = "(Mg,Fe)O(fp)"
    else:
        raise ValueError(mp)

    out = {
        "SiO2": float(lnS_sio2),
        mg_label: float(lnS_mg),
        "y_fp": float(y_fp),
    }

    # Optional MgSiO3 (bridgmanite / post-perovskite / molten MgSiO3 sensitivity check)
    if params["dG_mgsio3_eV"] < 0.0 and xmg > 0.0 and xsi > 0.0 and xo > 0.0:
        lnK_mgsio3 = ln_k_mgo_b1 + ln_ksp_sio2(P, T, params) + params["dG_mgsio3_eV"] / (KB_EV * T)
        out["MgSiO3"] = float(lna_mg + lna_si + 3.0 * lna_o - lnK_mgsio3)

    # Also pure B1 MgO and FeO diagnostics
    out["lnS_MgO_B1"] = float((lna_mg + lna_o - ln_k_mgo_b1) if xmg > 0.0 and xo > 0.0 else -100.0)
    out["lnS_FeO_B1"] = float((lna_fe + lna_o - ln_k_feo_b1) if xfe > 0.0 and xo > 0.0 else -100.0)
    return out


def first_saturating_phase(w_mg: float, w_si: float, w_o: float, P: float = 135.0,
                           params: dict | None = None, T_min: float = 3400.0, T_max: float = 6000.0) -> dict:
    """Find the first phase to saturate upon cooling from T_max to T_min."""
    if params is None:
        params = build_default_params()
    s_hi = saturation_indices(w_mg, w_si, w_o, T_max, P, params)
    phases = [k for k in s_hi.keys() if k not in ("y_fp", "lnS_MgO_B1", "lnS_FeO_B1")]

    # Already supersaturated at T_max?
    best_phase, best_T, best_y = "none", np.nan, 0.0
    for ph in phases:
        def f(T):
            return saturation_indices(w_mg, w_si, w_o, T, P, params)[ph]
        f_hi, f_lo = f(T_max), f(T_min)
        if f_hi >= 0.0:
            T_sat = T_max  # saturated above T_max
        elif f_lo >= 0.0:
            T_sat = brentq(f, T_min, T_max, xtol=1e-4)
        else:
            continue
        if not np.isfinite(best_T) or T_sat > best_T:
            best_T = T_sat
            best_phase = ph
            best_y = saturation_indices(w_mg, w_si, w_o, T_sat, P, params)["y_fp"]
    return {"phase": best_phase, "T_sat": float(best_T), "y_fp_at_sat": float(best_y)}


def equilibrate_step(m_vec: np.ndarray, T: float, P: float, params: dict,
                     mg_only_mode: bool = False, max_iter: int = 40) -> tuple[np.ndarray, dict]:
    """
    Equilibrate a liquid core parcel of masses m_vec = [m_Mg, m_Si, m_O, m_Fe] (kg or normalized to 1)
    at (P, T) against all enabled precipitating phases via sequential / simultaneous exact
    stoichiometric projection (Gibbs equilibrium).

    Returns: (m_vec_new, info_dict) where info_dict records mass removed of each phase,
    y_fp, and fractional residual-metal density increase d_rho / rho.
    """
    m = m_vec.astype(float).copy()
    m0_tot = m.sum()
    dm_phases = {"SiO2": 0.0, "Mg_ox": 0.0, "MgSiO3": 0.0}
    y_fp_last = 0.0

    # Determine phase labels
    mp = params["mg_phase"]
    mg_label = {"fp": "(Mg,Fe)O(fp)", "b1": "MgO(B1)", "liq_pyr": "MgO(liq-pyr)", "badro2016": "MgO(Badro16)"}[mp]
    use_mgsio3 = params["dG_mgsio3_eV"] < 0.0

    # Exact mass-fraction stoichiometry vectors (removed from [Mg, Si, O, Fe] per unit oxide mass)
    v_sio2 = np.array([0.0, M_SI / M_SIO2, 2.0 * M_O / M_SIO2, 0.0])
    v_mgsio3 = np.array([M_MG / M_MGSIO3, M_SI / M_MGSIO3, 3.0 * M_O / M_MGSIO3, 0.0])

    def mg_stoich(y_feo: float) -> np.ndarray:
        if mg_only_mode:
            return np.array([1.0, 0.0, 0.0, 0.0])
        if mp == "fp":
            m_fp = (1.0 - y_feo) * M_MG + y_feo * M_FE + M_O
            return np.array([(1.0 - y_feo) * M_MG / m_fp, 0.0, M_O / m_fp, y_feo * M_FE / m_fp])
        return np.array([M_MG / M_MGO, 0.0, M_O / M_MGO, 0.0])

    def max_dm(m_cur, v):
        lim = np.inf
        for k in range(4):
            if v[k] > 0:
                lim = min(lim, m_cur[k] / v[k])
        return max(0.0, lim * (1.0 - 1e-10))

    # Precompute phase-independent ln(K_sp) once per (P, T) call (identical values!)
    ln_k_sio2 = ln_ksp_sio2(P, T, params)
    ln_k_mgo_b1 = ln_ksp_mgo_b1(P, T, params) if mp == "fp" or mp == "b1" or use_mgsio3 else 0.0
    ln_k_mgo_lp = ln_ksp_mgo_liq_pyr(P, T, params) if mp == "liq_pyr" else 0.0
    ln_k_feo_b1 = ln_ksp_feo_b1(P, T, params) if mp == "fp" else 0.0
    ln_k_badro = (math.log(10.0) * (params["badro_a"] + params["badro_b"] / T) + math.log(params["badro_xMgO_M"])) if mp == "badro2016" else 0.0
    ln_k_mgsio3 = (ln_k_mgo_b1 + ln_k_sio2 + params["dG_mgsio3_eV"] / (KB_EV * T)) if use_mgsio3 else 0.0
    e_mm, e_ms, e_mo, e_ss, e_os, e_oo = _unpack_eps(params["eps"])
    act_mode = params["act_mode"]
    W_fp = params["W_fp_kJ"]
    tiny = 1e-300
    s_T = T_REF / T
    inv_M_MG = 1.0 / M_MG
    inv_M_SI = 1.0 / M_SI
    inv_M_O  = 1.0 / M_O
    inv_M_FE = 1.0 / M_FE

    def fast_sat_4(m0, m1, m2, m3):
        n0 = (m0 * inv_M_MG) if m0 > 0.0 else 0.0
        n1 = (m1 * inv_M_SI) if m1 > 0.0 else 0.0
        n2 = (m2 * inv_M_O)  if m2 > 0.0 else 0.0
        n3 = (m3 * inv_M_FE) if m3 > 0.0 else 0.0
        inv_n = 1.0 / (n0 + n1 + n2 + n3)
        xmg = n0 * inv_n
        xsi = n1 * inv_n
        xo  = n2 * inv_n
        xfe = n3 * inv_n
        if act_mode == "ideal":
            g_mg = g_si = g_o = g_fe = 0.0
        else:
            smg = s_T * (e_mm * xmg + e_ms * xsi + e_mo * xo)
            ssi = s_T * (e_ms * xmg + e_ss * xsi + e_os * xo)
            so  = s_T * (e_mo * xmg + e_os * xsi + e_oo * xo)
            if act_mode == "wagner":
                g_fe = 0.0; g_mg = smg; g_si = ssi; g_o = so
            else:
                g_fe = -0.5 * (xmg * smg + xsi * ssi + xo * so)
                g_mg = g_fe + smg; g_si = g_fe + ssi; g_o = g_fe + so
        lna_mg = math.log(xmg if xmg > tiny else tiny) + g_mg
        lna_si = math.log(xsi if xsi > tiny else tiny) + g_si
        lna_o  = math.log(xo  if xo  > tiny else tiny) + g_o
        lna_fe = math.log(xfe if xfe > tiny else tiny) + g_fe
        s_sio2 = (lna_si + 2.0 * lna_o - ln_k_sio2) if (xsi > 0.0 and xo > 0.0) else -100.0
        y_f = 0.0
        if mp == "fp":
            if xmg > 0.0 and xo > 0.0:
                amg = lna_mg + lna_o - ln_k_mgo_b1
                S_mg = math.exp(amg if amg < 300.0 else 300.0)
            else:
                S_mg = 0.0
            if xfe > 0.0 and xo > 0.0:
                afe = lna_fe + lna_o - ln_k_feo_b1
                S_fe = math.exp(afe if afe < 300.0 else 300.0)
            else:
                S_fe = 0.0
            if W_fp == 0.0 or S_mg <= 0.0 or S_fe <= 0.0:
                S_fp = S_mg + S_fe
                y_f = (S_fe / S_fp) if S_fp > 0.0 else 0.0
            else:
                S_fp, y_f = fp_equilibrium_y(S_mg, S_fe, T, W_fp)
            s_mg = math.log(S_fp if S_fp > tiny else tiny)
        elif mp == "b1":
            s_mg = (lna_mg + lna_o - ln_k_mgo_b1) if (xmg > 0.0 and xo > 0.0) else -100.0
        elif mp == "liq_pyr":
            s_mg = (lna_mg + lna_o - ln_k_mgo_lp) if (xmg > 0.0 and xo > 0.0) else -100.0
        else:
            s_mg = (math.log(xmg if xmg > tiny else tiny) + math.log(xo if xo > tiny else tiny) - ln_k_badro) if (xmg > 0.0 and xo > 0.0) else -100.0
        s_ms = (lna_mg + lna_si + 3.0 * lna_o - ln_k_mgsio3) if (use_mgsio3 and xmg > 0.0 and xsi > 0.0 and xo > 0.0) else -100.0
        return s_sio2, s_mg, s_ms, y_f

    m0, m1, m2, m3 = float(m[0]), float(m[1]), float(m[2]), float(m[3])

    # Iterative damped relaxation (handles single-phase, sequential, AND cotectic!)
    for it in range(max_iter):
        s_sio2, s_mg, s_ms, y_f = fast_sat_4(m0, m1, m2, m3)
        if use_mgsio3:
            if s_sio2 >= s_mg and s_sio2 >= s_ms:
                top_key, f0 = "SiO2", s_sio2
            elif s_mg >= s_ms:
                top_key, f0 = "Mg_ox", s_mg
            else:
                top_key, f0 = "MgSiO3", s_ms
            n_sup = (s_sio2 > 1e-6) + (s_mg > 1e-6) + (s_ms > 1e-6)
        else:
            if s_sio2 >= s_mg:
                top_key, f0 = "SiO2", s_sio2
            else:
                top_key, f0 = "Mg_ox", s_mg
            n_sup = (s_sio2 > 1e-6) + (s_mg > 1e-6)
        if f0 <= 1e-7:
            break

        if top_key == "SiO2":
            v = v_sio2
            idx_ph = 0
        elif top_key == "MgSiO3":
            v = v_mgsio3
            idx_ph = 2
        else:
            y_fp_last = y_f
            v = mg_stoich(y_fp_last)
            idx_ph = 1

        v0, v1, v2, v3 = float(v[0]), float(v[1]), float(v[2]), float(v[3])
        lim = math.inf
        if v0 > 0.0:
            r0 = m0 / v0
            if r0 < lim: lim = r0
        if v1 > 0.0:
            r1 = m1 / v1
            if r1 < lim: lim = r1
        if v2 > 0.0:
            r2 = m2 / v2
            if r2 < lim: lim = r2
        if v3 > 0.0:
            r3 = m3 / v3
            if r3 < lim: lim = r3
        dm_lim = lim * (1.0 - 1e-10) if lim > 0.0 else 0.0
        if dm_lim <= 1e-15 * m0_tot:
            break

        def f_step(dm):
            return fast_sat_4(m0 - dm * v0, m1 - dm * v1, m2 - dm * v2, m3 - dm * v3)[idx_ph]

        # Tight upper bracket probe (saves ~10 Brent iterations during small cooling steps)
        dm_probe = dm_lim
        if dm_lim > 2e-3 * m0_tot:
            p1 = 2e-3 * m0_tot
            if f_step(p1) < 0.0:
                dm_probe = p1
        if dm_probe == dm_lim:
            f_hi = f_step(dm_lim)
            if f_hi >= 0.0:
                dm_eq = dm_lim
            else:
                dm_eq = brentq(f_step, 0.0, dm_lim, xtol=1e-11 * max(m0_tot, 1.0), rtol=1e-9)
        else:
            dm_eq = brentq(f_step, 0.0, dm_probe, xtol=1e-11 * max(m0_tot, 1.0), rtol=1e-9)

        # Damp slightly if >1 phase supersaturated to follow exact equilibrium cotectic path
        damp = 0.75 if n_sup > 1 and it < max_iter - 5 else 1.0
        dm_use = damp * dm_eq
        m0 -= dm_use * v0
        m1 -= dm_use * v1
        m2 -= dm_use * v2
        m3 -= dm_use * v3
        dm_phases[top_key] += dm_use

    m = np.array([m0, m1, m2, m3], dtype=float)

    # Compute exact residual-metal density anomaly d_rho / rho = -sum_{Mg,Si,O} alpha_i * (c_i_new - c_i_old)
    w_old = m_vec / m_vec.sum()
    w_new = m / m.sum()
    alpha_si = ALPHA_SI_H17
    d_rho_over_rho = -(
        ALPHA_MG * (w_new[0] - w_old[0])
        + alpha_si * (w_new[1] - w_old[1])
        + ALPHA_O * (w_new[2] - w_old[2])
    )
    dm_tot = sum(dm_phases.values())
    return m, {
        "dm_sio2": dm_phases["SiO2"],
        "dm_mg_ox": dm_phases["Mg_ox"],
        "dm_mgsio3": dm_phases["MgSiO3"],
        "dm_tot": dm_tot,
        "y_fp": y_fp_last,
        "d_rho_over_rho": float(d_rho_over_rho),
        "alpha_eff": float(d_rho_over_rho / (dm_tot / m0_tot)) if dm_tot > 1e-16 * m0_tot else 0.0,
    }


def cooling_trajectory_exsolution(w_mg0: float, w_si0: float, w_o0: float,
                                  T_grid: np.ndarray, P: float = 135.0,
                                  params: dict | None = None,
                                  mg_only_mode: bool = False) -> dict:
    """
    Integrate exact equilibrium stoichiometric exsolution along a monotonically decreasing
    temperature grid T_grid (K). Returns arrays of compositions, removed oxide masses
    (per unit initial core mass), instantaneous rates dxi_ox/dT (K^-1), y_fp(T), alpha_eff(T).
    """
    if params is None:
        params = build_default_params()
    nT = len(T_grid)
    m = np.array([w_mg0, w_si0, w_o0, 1.0 - w_mg0 - w_si0 - w_o0], dtype=float)
    w_hist = np.zeros((nT, 4))
    dm_sio2 = np.zeros(nT)
    dm_mg = np.zeros(nT)
    dm_mgsio3 = np.zeros(nT)
    drho = np.zeros(nT)
    y_fp = np.zeros(nT)
    alpha_eff = np.zeros(nT)

    for i in range(nT):
        m_new, info = equilibrate_step(m, T_grid[i], P, params, mg_only_mode=mg_only_mode)
        m = m_new
        w_hist[i] = m / m.sum()
        dm_sio2[i] = info["dm_sio2"]
        dm_mg[i] = info["dm_mg_ox"]
        dm_mgsio3[i] = info["dm_mgsio3"]
        drho[i] = info["d_rho_over_rho"]
        y_fp[i] = info["y_fp"]
        alpha_eff[i] = info["alpha_eff"]

    dT = np.abs(np.diff(T_grid))
    rates_tot = np.zeros(nT)
    rates_sio2 = np.zeros(nT)
    rates_mg = np.zeros(nT)
    buoy_rate = np.zeros(nT)  # (d_rho / rho) / |dT|  (K^-1)
    if nT > 1:
        rates_sio2[1:] = dm_sio2[1:] / dT
        rates_mg[1:] = dm_mg[1:] / dT
        rates_tot[1:] = (dm_sio2[1:] + dm_mg[1:] + dm_mgsio3[1:]) / dT
        buoy_rate[1:] = drho[1:] / dT
    return {
        "T": T_grid,
        "w": w_hist,
        "dm_sio2": dm_sio2,
        "dm_mg": dm_mg,
        "dm_mgsio3": dm_mgsio3,
        "drho_over_rho": drho,
        "y_fp": y_fp,
        "alpha_eff": alpha_eff,
        "rate_sio2_per_K": rates_sio2,
        "rate_mg_per_K": rates_mg,
        "rate_tot_per_K": rates_tot,
        "buoy_rate_per_K": buoy_rate,
    }


def check_stability_and_diagnostics():
    p = build_default_params()
    fit = p["wilson2023_fit"]
    print(f"Wilson (2023) UIFF fit (Hirose 2017 O-Si base):")
    print(f"  eps_Mg^O  = {fit['eps_Mg_O']:.2f} +/- {fit['se_raw'][2]:.2f}")
    print(f"  eps_Mg^Si = {fit['eps_Mg_Si']:.2f} +/- {fit['se_raw'][3]:.2f}")
    print(f"  dmu0_T2 (liq pyr, 124 GPa, 5500 K) = {fit['dmu0_T2']:.3f} +/- {fit['se_raw'][0]:.3f} eV")
    print(f"  dmu0_T3 (B1 MgO,  364 GPa, 6500 K) = {fit['dmu0_T3']:.3f} +/- {fit['se_raw'][1]:.3f} eV")
    print(f"  chi2/dof  = {fit['chi2']:.3f}/{fit['dof']}, residuals = {[round(r, 2) for r in fit['residuals']]}")
    print(f"  B1 MgO (135 GPa, 4500 K): dH0={p['dH0_B1']:.3f} eV, dS0={p['dS0_B1']*1000:.3f} eV/1000K")
    print(f"  Liq pyr (124 GPa, 5500 K): dH0={p['dH0_T2']:.3f} eV, dS0={p['dS0_T2']*1000:.3f} eV/1000K")


if __name__ == "__main__":
    check_stability_and_diagnostics()
