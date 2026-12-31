"""Analytical theory and measured chemical parameters for PC-011196:
Amplification of an electroweak-scale chiral energy bias by prebiotic autocatalysis.

Every parameter quoted here comes directly from opened primary sources:
- Kondepudi & Nelson (1983), Phys. Rev. Lett. 50, 1023-1026; Nature 314, 438-441 (1985).
- Quack, Seyfang & Wichmann (2022), Chem. Sci. 13, 10598-10643 (PMC9491092), Table 2.
- Hochberg, Buhse, Micheau & Ribo (2023), PCCP 25, 31583-31595.
- Higgs & Blackmond (2025), PNAS 122(20), e2423683122 (PMC12107090).
- Yu, Daru, Deng & Blackmond (2024), PNAS 121(7), e2315447121 (PMC10873602), Tables 1-2.
- Deng, Yu & Blackmond (2024), Nature 626, 1019-1024 (preprint rs-3694563/v2 SI Table S1).
- Trapp (2020), Front. Chem. 8, 615800, Table 2 & Eyring analysis.
- Steen, Jorgensen & Lomstein (2013), PLoS One 8(8), e71648 (PMC3741123), Tables 2-3.
"""

from __future__ import annotations

import math
import numpy as np
from scipy.optimize import brentq, fsolve
from scipy.stats import norm
from scipy.integrate import solve_ivp

# ---------------------------------------------------------------------------
# Fundamental physical constants (CODATA 2018) and solvent properties (298.15 K)
# ---------------------------------------------------------------------------
N_A = 6.02214076e23         # mol^-1
K_B = 1.380649e-23          # J K^-1
R_GAS = 8.314462618         # J mol^-1 K^-1
EV_TO_J_MOL = 96485.33212   # J mol^-1 per eV (e * N_A)
T_REF = 298.15              # K
RT_REF = R_GAS * T_REF      # 2478.957 J mol^-1
YR_S = 365.25 * 86400.0     # s per Julian year

# Transport / thermodynamic properties
CV_WATER = 4.184e6          # J m^-3 K^-1 (4.184 kJ L^-1 K^-1)
ALPHA_TH_WATER = 1.43e-7    # m^2 s^-1 (thermal diffusivity of water at 298 K)
D_MOL_WATER = 1.0e-9        # m^2 s^-1 (small organic solute in water at 298 K)

CV_TOLUENE = 1.48e6         # J m^-3 K^-1 (approx liquid toluene at 298 K)
ALPHA_TH_TOLUENE = 9.0e-8   # m^2 s^-1 (thermal diffusivity of toluene at 298 K)
D_MOL_TOLUENE = 1.5e-9      # m^2 s^-1 (small solute in toluene at 298 K)

# Standard normal quantiles
Z_99 = float(norm.ppf(0.99))    # 2.326347874
Z_999 = float(norm.ppf(0.999))  # 3.090232306

# PVED energy scales (J mol^-1) and dimensionless g = dE / RT at 298.15 K
PVED_BENCHMARKS = {
    "lente_2007": 1.0e-13,                    # abstract of PCCP 2007 (b711546f)
    "alanine_quack2022": 6.2e-18 * EV_TO_J_MOL,  # 6.2 aeV = 5.982e-13 J/mol (Table 2)
    "pved_low": 1.0e-11,                      # problem statement lower end
    "pved_high": 1.0e-10,                     # problem statement upper end
    "dithiine_quack2022": 1364.0e-18 * EV_TO_J_MOL,  # 1364 aeV = 1.316e-10 J/mol (Table 2)
    "soai_quack2022": 1.0e-5,                 # ~10^-5 J/mol cited in Quack 2022 Sec. 5
}


def g_from_dE(dE_J_mol: float, T: float = T_REF) -> float:
    return dE_J_mol / (R_GAS * T)


# ---------------------------------------------------------------------------
# Measured kinetic parameters from opened primary sources
# ---------------------------------------------------------------------------

def hochberg_2023_params(table: int = 2) -> dict:
    """Exact parameters from Hochberg et al. (2023) PCCP 25, 31583, Sec. 5."""
    if table == 2:
        return dict(name="Hochberg2023_Table2_Keq1e5", kd=1e-4, kmd=1e-9, ka=1e2,
                    kma=1e-3, k1=1e2, km1=1e-4, Ain=1e-2, kf=1e-3,
                    A0=1e-2, L0=1e-3, D0=1e-3, P0=1e-6)
    elif table == 3:
        return dict(name="Hochberg2023_Table3_Keq1e3", kd=1e-6, kmd=1e-9, ka=1.0,
                    kma=1e-3, k1=1e2, km1=1e-4, Ain=1e-2, kf=1e-3,
                    A0=1e-2, L0=1e-3, D0=1e-3, P0=1e-6)
    else:
        raise ValueError(f"Unknown table={table}")


def yu_2024_transamination_params() -> dict:
    """Measured reverse transamination kinetic resolution rates from
    Yu, Daru, Deng & Blackmond (2024), PNAS 121:e2315447121, Table 2.
    Conditions: 100 mM rac-Ala, 100 mM PL, 100 mM catalyst, pH 8.5, ambient (~298 K).
    Pseudo-first-order background k_bg is measured at [PL]=0.1 M (entry 1: 16% in 24 h).
    Bimolecular k1b, k2b (M^-1 s^-1) absorb [PL]=0.1 M.
    """
    k_bg = -math.log(1.0 - 0.16) / (24.0 * 3600.0)
    entries = {
        "LL-Pro-Pro": (0.23, 0.15, 6.0),
        "LL-Pro-Val": (0.26, 0.11, 24.0),
        "LL-Pro-Lys": (0.29, 0.084, 24.0),
        "LL-Pro-Glu": (0.28, 0.079, 24.0),
    }
    catalysts = {}
    for name, (conv, ee, hours) in entries.items():
        t_s = hours * 3600.0
        xL = (1.0 - conv) * (1.0 + ee)
        xD = (1.0 - conv) * (1.0 - ee)
        kL_tot = -math.log(xL) / t_s
        kD_tot = -math.log(xD) / t_s
        k1b = (kL_tot - k_bg) / 0.1
        k2b = (kD_tot - k_bg) / 0.1
        catalysts[name] = dict(
            conv=conv, ee=ee, t_s=t_s,
            kL_tot=kL_tot, kD_tot=kD_tot,
            k1b=k1b, k2b=k2b,
            s_raw=kD_tot / kL_tot,
            s_cat=k2b / k1b,
        )
    # Measured ee erosion of L-Ala with 100 mM LL-PP at pH 8.5, ambient temperature
    # (100% -> 52% ee in 6 h, text p. 4 following Fig. 4; Fig. 7 circles also show ee
    # erosion in 100 mM L-Ala + 100 mM PL + 100 mM LL-PP without initially added pyr/PM)
    k_rac_cat = -math.log(0.52) / (2.0 * 6.0 * 3600.0)
    return dict(k_bg=k_bg, k_rac_cat=k_rac_cat, catalysts=catalysts)


def deng_2024_ligation_params() -> dict:
    """Measured thiol-catalyzed peptide ligation parameters from
    Deng, Yu & Blackmond (2024), Nature 626, 1019 (preprint rs-3694563/v2 SI Table S1).
    Conditions: 400 mM Ac-Leu-CN, 100 mM L-Val-OH, 400 mM Ac-Cysteamine in D2O.
    Pseudo-second-order k_homo, k_het (M^-1 s^-1) absorb [Ac-Cysteamine]=0.4 M.
    """
    rows = {
        "pD7.5_60C": dict(T_C=60.0, t_d=1.0, yield_f=0.91, s=1.11, dr="52:48"),
        "pD7.5_25C": dict(T_C=25.0, t_d=3.0, yield_f=0.94, s=1.27, dr="55:45"),
        "pD7.5_5C":  dict(T_C=5.0,  t_d=5.0, yield_f=0.90, s=1.44, dr="58:42"),
        "pD8.5_5C":  dict(T_C=5.0,  t_d=5.0, yield_f=0.99, s=1.72, dr="62:38"),
        "pD9.5_5C":  dict(T_C=5.0,  t_d=5.0, yield_f=0.94, s=2.13, dr="66:34"),
    }
    for k, r in rows.items():
        k_tot = -math.log(1.0 - r["yield_f"]) / (r["t_d"] * 86400.0) / 0.4
        r["k_tot"] = k_tot
        r["k_homo"] = k_tot / (1.0 + r["s"])
        r["k_het"] = r["s"] * r["k_homo"]
    # Also Arrhenius fit across pD 7.5 (5, 25, 60 C) for effective Ea
    Ts = np.array([278.15, 298.15, 333.15])
    ks = np.array([rows["pD7.5_5C"]["k_tot"], rows["pD7.5_25C"]["k_tot"], rows["pD7.5_60C"]["k_tot"]])
    slope, intercept = np.polyfit(1.0 / Ts, np.log(ks), 1)
    Ea_J_mol = -slope * R_GAS
    # Additional SI ratios (no single-timepoint yield needed for R)
    return dict(rows=rows, Ea_pD75_J_mol=float(Ea_J_mol),
                R_Ala_pD95_5C=56.0 / 44.0,
                R_ValVal_pD95_5C=75.0 / 25.0,
                R_max_maintext=4.0)


def steen_2013_racemization_params(T: float = T_REF) -> dict:
    """Racemization rates from Steen, Jorgensen & Lomstein (2013), PLoS One 8:e71648 (PMC3741123).
    Table 2 consensus sediment Arrhenius: ln(k / yr^-1) = lnA - B/T.
    Table 3 Bada & Schroeder free aqueous rates at 3 C, extrapolated using Table 2 Ea.
    """
    k_Ala_sed_yr = math.exp(30.0 - 11100.0 / T)
    k_Ser_sed_yr = math.exp(33.3 - 12100.0 / T)
    k_Glx_sed_yr = math.exp(34.4 - 12700.0 / T)
    # Free aqueous Bada & Schroeder at 3 C (276.15 K) extrapolated to T
    def extrap(k_3C_yr, Ea_kJ):
        return k_3C_yr * math.exp(-(Ea_kJ * 1e3 / R_GAS) * (1.0 / T - 1.0 / 276.15))
    k_Asx_aq_yr = extrap(1.5e-6, 110.0)
    k_Glx_aq_yr = extrap(4.6e-7, 106.0)
    return dict(
        k_Ala_sed_s=k_Ala_sed_yr / YR_S,
        k_Ser_sed_s=k_Ser_sed_yr / YR_S,
        k_Glx_sed_s=k_Glx_sed_yr / YR_S,
        k_Asx_aq_s=k_Asx_aq_yr / YR_S,
        k_Glx_aq_s=k_Glx_aq_yr / YR_S,
        k_Asx_aq_3C_s=1.5e-6 / YR_S,
        k_Glx_aq_3C_s=4.6e-7 / YR_S,
    )


def trapp_2020_soai_params() -> dict:
    """Measured Soai reaction parameters from Trapp (2020), Front. Chem. 8:615800, Table 2."""
    return dict(
        k1=150.0,            # M^-1 s^-1 (alcohol + iPr2Zn -> alkoxide)
        k2=700.0, km2=8.6,   # homodimerization: K2 = 81 M^-1
        k3=700.0, km3=4.3,   # heterodimerization: K3 = 162 M^-1
        k4=1.7e-3, km4=1.3e-2,  # hemiacetal: K4 = 0.136 M^-1
        k5=63.0,             # M^-2 s^-1
        k6=0.11,             # s^-1
        k7=13.2,             # M^-1 s^-1
        k8=0.23,             # s^-1
        dH_dag_4=26.3e3,     # J mol^-1
        dH_dag_m4=47.7e3,    # J mol^-1
        A0=0.025, Z0=0.040, C_add=0.002,
    )


# ---------------------------------------------------------------------------
# General Theorem 1 analytical formulas
# ---------------------------------------------------------------------------

def p_sel_step(h: float, sigma: float, lam: float) -> float:
    """Exact asymptotic selection probability for dz = (lam*z + h)dt + sigma dW, z(0)=0."""
    if lam <= 0.0 or sigma <= 0.0:
        return 1.0 if h != 0.0 else 0.5
    snr = abs(h) / sigma * math.sqrt(2.0 / lam)
    return float(norm.cdf(snr))


def p_sel_step_finite_t(h: float, sigma: float, lam: float, t: float) -> float:
    """Exact finite-time selection probability for biased OU process starting at z(0)=0."""
    if lam == 0.0:
        mu = h * t
        var = sigma * sigma * t
    else:
        mu = h / lam * math.expm1(lam * t)
        var = sigma * sigma / (2.0 * lam) * math.expm1(2.0 * lam * t)
    return float(norm.cdf(abs(mu) / math.sqrt(var)))


def p_sel_ramp(h: float, sigma: float, r_ramp: float) -> float:
    """Exact asymptotic selection probability for slow linear ramp lam(t) = r_ramp * t
    (Kondepudi & Nelson, Phys. Rev. Lett. 50, 1023, 1983)."""
    snr = abs(h) / sigma * (4.0 * math.pi / r_ramp) ** 0.25
    return float(norm.cdf(snr))


def var_colored_ou(sigma0: float, lam: float, tau_T: float, t: float) -> float:
    """Exact variance of z(t) for dz = lam*z*dt + eta(t)*dt, where eta is stationary OU
    with Var(eta)=sigma0^2 and correlation time tau_T."""
    if t <= 0.0:
        return 0.0
    gam = lam + 1.0 / tau_T
    term1 = math.expm1(2.0 * lam * t) / (2.0 * lam) if abs(lam * t) > 1e-12 else t
    diff = lam - 1.0 / tau_T
    if abs(diff * t) > 1e-9:
        term2 = math.expm1(diff * t) / diff
    else:
        term2 = t * (1.0 + 0.5 * diff * t)
    return 2.0 * sigma0 * sigma0 / gam * (term1 - term2)


def snr_colored_ou_asymp(h: float, sigma0: float, lam: float, tau_T: float) -> float:
    """Exact asymptotic SNR for stationary OU noise driving dz = (lam*z + h + eta)dt."""
    return abs(h) / sigma0 * math.sqrt(1.0 + 1.0 / (lam * tau_T))


def ll_thermal_xi(dH_dag: float, V_m3: float, T: float = T_REF,
                  cv: float = CV_WATER, alpha_th: float = ALPHA_TH_WATER) -> dict:
    """Landau-Lifshitz equilibrium temperature fluctuation parameters in a cube of volume V_m3.
    Returns dimensionless rms (sigma0_frac), thermal diffusion time tau_T, and
    white-noise-limit amplitude xi_phys = (dH/RT)*sqrt(2*kB*tau_T/CV) in s^(1/2).
    Note: C_V = cv * V_m3 and tau_T = L^2 / (pi^2 * alpha_th) with L = V_m3^(1/3).
    """
    L = V_m3 ** (1.0 / 3.0)
    C_V = cv * V_m3
    tau_T = L * L / (math.pi * math.pi * alpha_th)
    act = dH_dag / (R_GAS * T)
    sigma0_frac = act * math.sqrt(K_B / C_V)          # dimensionless (Hochberg eq. 4)
    xi_phys = act * math.sqrt(2.0 * K_B * tau_T / C_V)  # s^(1/2) (scales as V^(-1/6)!)
    return dict(L_m=L, C_V=C_V, tau_T_s=tau_T,
                sigma0_frac=sigma0_frac, xi_phys_s12=xi_phys)


def v_eff_periodic_box(lam: float, D_eff: float, t: float, L_m: float,
                       M_side: int, dim: int = 1) -> float:
    """Exact discrete-Fourier effective mixing volume V_eff(t) on a periodic d-torus
    of side L_m discretized into M_side^dim compartments, with nearest-neighbor exchange
    k_mix = D_eff / dx^2. Returns V_eff in m^dim (always in [V/M, V]).
    """
    dx = L_m / M_side
    k_mix = D_eff / (dx * dx)
    V = L_m ** dim
    q = np.arange(M_side)
    lam_1d = 2.0 * k_mix * (1.0 - np.cos(2.0 * np.pi * q / M_side))
    if dim == 1:
        mu = lam_1d
    elif dim == 2:
        mu = lam_1d[:, None] + lam_1d[None, :]
    elif dim == 3:
        mu = lam_1d[:, None, None] + lam_1d[None, :, None] + lam_1d[None, None, :]
    else:
        raise ValueError("dim must be 1, 2, or 3")
    mu = mu.ravel()
    # Ratio of mode variance to uniform-mode variance
    w0 = math.expm1(2.0 * lam * t) / (2.0 * lam)
    denom = lam - mu
    wi = np.where(
        np.abs(denom * t) > 1e-8,
        np.expm1(2.0 * denom * t) / (2.0 * denom),
        t * (1.0 + denom * t),
    )
    ratio_sum = float(np.sum(wi / w0))
    return V / ratio_sum


def v_eff_continuum(D_eff: float, t_sat: float, dim: int = 3) -> float:
    """Unbounded d-dimensional diffusive effective coherent volume (m^dim)."""
    return (8.0 * math.pi * D_eff * t_sat) ** (0.5 * dim)


def allen_cahn_wall_velocity(h: float, lam: float, u: float, D_eff: float) -> float:
    """Exact bias-driven flat domain-wall speed for alpha_t = D*alpha_xx + lam*alpha - u*alpha^3 + h.
    Valid for small |h| / (lam * alpha0) where alpha0 = sqrt(lam / u).
    """
    alpha0 = math.sqrt(lam / u)
    return (3.0 / math.sqrt(2.0)) * (abs(h) / (lam * alpha0)) * math.sqrt(D_eff * lam)


# ---------------------------------------------------------------------------
# Network A: Hochberg et al. (2023) reversible open-flow Frank model
# ---------------------------------------------------------------------------

def hochberg_linear_analysis(p: dict, g: float = 1.0, use_t0: bool = True) -> dict:
    """Exact racemic SS and linearized antisymmetric mode analysis of Hochberg (2023).
    Note: eqs (19)-(21) apply (1-g) to k_d_bar, k_a and (1-2g) to k_a_bar on L only.
    """
    kd, kmd, ka, kma, k1, km1, Ain, kf = (
        p["kd"], p["kmd"], p["ka"], p["kma"], p["k1"], p["km1"], p["Ain"], p["kf"]
    )
    def res(v):
        A, x, P = v
        return [
            -2 * ka * A * x + 2 * kma * x * x - 2 * kd * A + 2 * kmd * x + kf * (Ain - A),
            ka * A * x - kma * x * x + kd * A - kmd * x - k1 * x * x + km1 * P - kf * x,
            k1 * x * x - km1 * P - kf * P,
        ]
    A_ss, x_ss, P_ss = fsolve(res, [Ain * 0.5, Ain * 0.2, Ain * 0.1], xtol=1e-14)
    A_ss, x_ss, P_ss = float(A_ss), float(x_ss), float(P_ss)
    max_res = max(abs(r) for r in res([A_ss, x_ss, P_ss]))

    def eval_at(A, x, P):
        lam = ka * A - 2.0 * kma * x - kmd - kf
        h_per_g = 0.5 * (-ka * A * x + 2.0 * kma * x * x + kmd * x)
        # Independent thermal noise (Hochberg eqs 15-16): W1, Wm1 cancel in L-D!
        var_th = 0.5 * ((ka * A * x) ** 2 + (kma * x * x) ** 2 + (kd * A) ** 2 + (kmd * x) ** 2)
        sig_th_per_xi = math.sqrt(var_th)
        # Intrinsic CME shot noise: Gamma_tot = sum of rates changing L-D by +/-1
        gamma_tot = 2.0 * (ka * A * x + kma * x * x + kd * A + kmd * x + kf * x)
        sig_shot_unit = math.sqrt(gamma_tot / 4.0)  # multiply by 1/sqrt(N_A * V_L)
        snr_th_unit = abs(h_per_g) / sig_th_per_xi * math.sqrt(2.0 / lam) if lam > 0 else 0.0
        snr_shot_unit = abs(h_per_g) / sig_shot_unit * math.sqrt(2.0 / lam) if lam > 0 else 0.0
        return dict(A=A, x=x, P=P, lam=lam, h_per_g=h_per_g,
                    sig_th_per_xi=sig_th_per_xi, sig_shot_unit=sig_shot_unit,
                    snr_th_unit=snr_th_unit, snr_shot_unit=snr_shot_unit,
                    pD_xi_eq_01g=float(norm.cdf(10.0 * snr_th_unit)),
                    pD_xi_eq_g=float(norm.cdf(snr_th_unit)),
                    pD_xi_eq_10g=float(norm.cdf(0.1 * snr_th_unit)))

    ss = eval_at(A_ss, x_ss, P_ss)
    t0 = eval_at(p["A0"], p["L0"], p["P0"])
    # For real PVED g = 4.034e-14 (1e-10 J/mol)
    g_pved = g_from_dE(1e-10)
    Vmin_ss_L = (Z_99 / (g_pved * ss["snr_shot_unit"])) ** 2 / N_A
    Vmin_t0_L = (Z_99 / (g_pved * t0["snr_shot_unit"])) ** 2 / N_A
    t_sat_ss = 25.0 / ss["lam"]
    Vmax_mol_ss_L = 1e3 * v_eff_continuum(D_MOL_WATER, t_sat_ss, dim=3)
    return dict(name=p["name"], Keq=ka / kma, max_res=max_res, ss=ss, t0=t0,
                Vmin_ss_L_1e10=Vmin_ss_L, Vmin_t0_L_1e10=Vmin_t0_L,
                t_sat_ss_s=t_sat_ss, Vmax_mol_ss_L=Vmax_mol_ss_L,
                g_over_xi_min99_ss=Z_99 / ss["snr_th_unit"],
                g_over_xi_min99_t0=Z_99 / t0["snr_th_unit"])


# ---------------------------------------------------------------------------
# Network C: Higgs-Blackmond (2025) destructive feedback (1-comp & 2-comp)
# ---------------------------------------------------------------------------

def hb_cstr_analyze(C0: float, phi: float, k1b: float, k2b: float, khomo: float,
                    R: float, K: float, k_bg: float = 0.0, k_rac: float = 0.0,
                    bias_mode: str = "ground_state", g: float = 4.034e-14,
                    dH_dag: float = 75.0e3, D_eff: float = D_MOL_WATER) -> dict | None:
    """Analyze the racemic SS and linearized 2D antisymmetric block of the
    Higgs-Blackmond (2025) destructive CSTR with optional k_bg and k_rac.
    Returns None if no valid racemic SS or if lam <= 0 (symmetric state stable).
    bias_mode:
      - 'ground_state': L stabilized by -g*RT with unchanged TS -> k1b_L=(1-g)k1b, k2b_L=(1-g)k2b
      - 'ts_k2b': TS of selective breakdown lowered/raised by g*RT -> k2b_L=(1-g)k2b
      - 'ground_state_strict': exact detailed balance on L<->A (k1b_L=(1-g)k1b, k2b_L=(1-g)k2b,
        forward k1f,k2f unchanged) and racemization k_LD=(1-g/2)k_rac, k_DL=(1+g/2)k_rac.
    """
    k1f, k2f = K * k1b, K * k2b
    khet = R * khomo
    def res(v):
        A, x = v
        if A < 0.0 or x <= 0.0:
            return [1e6, 1e6]
        h = khomo * x * x / phi
        dA = 2.0 * h * ((k1b + k2b) * x - (k1f + k2f) * A) + 2.0 * k_bg * (x - K * A) - phi * A
        dx = -h * ((k1b + k2b) * x - (k1f + k2f) * A) - k_bg * (x - K * A) - 2.0 * (khomo + khet) * x * x + phi * (0.5 * C0 - x)
        return [dA, dx]

    sol = None
    for seed_f in [(0.45, 0.05), (0.3, 0.15), (0.49, 0.005), (0.1, 0.4)]:
        s, _, ier, _ = fsolve(res, [C0 * seed_f[0], C0 * seed_f[1]], xtol=1e-13, full_output=True)
        if ier == 1 and s[0] >= 0.0 and s[1] > 0.0 and max(abs(r) for r in res(s)) < 1e-11 * max(C0 * phi, 1e-30):
            sol = s
            break
    if sol is None:
        return None
    A, x = float(sol[0]), float(sol[1])
    h = khomo * x * x / phi
    # Check exact monomer mass balance: A + 2x + 4h + 4m == C0
    m = khet * x * x / phi
    cons_err = abs(A + 2.0 * x + 4.0 * h + 4.0 * m - C0) / C0

    # Antisymmetric Jacobian for y = (alpha, beta) = ((L-D)/2, (LL-DD)/2)
    J = np.array([
        [-(k1b + k2b) * h - k_bg - 2.0 * k_rac - 4.0 * khomo * x - phi, (k2b - k1b) * (x - K * A)],
        [2.0 * khomo * x, -phi],
    ])
    vals, vecs = np.linalg.eig(J)
    idx = int(np.argmax(vals.real))
    lam = float(vals[idx].real)
    if lam <= 0.0:
        return None

    lvals, lvecs = np.linalg.eig(J.T)
    lidx = int(np.argmin(np.abs(lvals - vals[idx])))
    rv = vecs[:, idx].real
    lv = lvecs[:, lidx].real
    if rv[0] < 0.0:
        rv = -rv
    lv = lv / float(np.dot(lv, rv))

    # Bias vector per unit g
    if bias_mode == "ground_state":
        b = np.array([0.5 * ((k1b + k2b) * h * x + k_bg * x), 0.0])
    elif bias_mode == "ground_state_strict":
        # Note: L stabilized by -g*RT -> k_LA = (1-g)*k_LA, k_LD = (1-g)*k_LD (or -g/2,+g/2)
        b = np.array([0.5 * ((k1b + k2b) * h * x + k_bg * x) + 0.5 * k_rac * x, 0.0])
    elif bias_mode == "ts_k2b":
        b = np.array([0.5 * k2b * h * x, 0.0])
    else:
        raise ValueError(bias_mode)
    h_proj = float(np.dot(lv, b))

    # Exact CME shot-noise covariance D_shot * (N_A * V_L)
    r_LA = (k1b + k2b) * h * x + k_bg * x
    r_AL = (k1f + k2f) * h * A + K * k_bg * A
    r_hom = khomo * x * x
    r_rac_tot = 2.0 * k_rac * x
    r_fin = 0.5 * phi * C0
    r_fout = phi * x
    r_hout = phi * h
    D_mat = np.array([
        [0.5 * (r_LA + r_AL + r_fin + r_fout) + 2.0 * r_hom + r_rac_tot, -r_hom],
        [-r_hom, 0.5 * r_hom + 0.5 * r_hout],
    ])
    sig_shot_unit = math.sqrt(float(lv @ D_mat @ lv))
    snr_shot_unit = abs(h_proj) / sig_shot_unit * math.sqrt(2.0 / lam)
    Vmin_L = (Z_99 / (g * snr_shot_unit)) ** 2 / N_A

    # Saturation time from rms shot noise at V = Vmin_L to alpha_eq ~ x
    alpha_rms_init = (sig_shot_unit / math.sqrt(N_A * Vmin_L)) / math.sqrt(2.0 * lam)
    Lambda_sat = max(5.0, math.log(max(x / max(alpha_rms_init, 1e-300), 10.0)))
    t_sat_s = Lambda_sat / lam
    Vmax_mix_L = 1e3 * v_eff_continuum(D_eff, t_sat_s, dim=3)

    # Independent thermal noise (Hochberg-style white-noise matrix T_mat)
    T11 = (0.5 * ((k1b * h * x) ** 2 + (k2b * h * x) ** 2 + (k_bg * x) ** 2
                  + (k1f * h * A) ** 2 + (k2f * h * A) ** 2 + (K * k_bg * A) ** 2)
           + 2.0 * (r_hom ** 2) + 2.0 * (k_rac * x) ** 2)
    T12 = -(r_hom ** 2)
    T22 = 0.5 * (r_hom ** 2)
    T_mat = np.array([[T11, T12], [T12, T22]])
    sig_th_unit = math.sqrt(float(lv @ T_mat @ lv))
    xi_max_99 = abs(h_proj) * g / sig_th_unit * math.sqrt(2.0 / lam) / Z_99

    # Also exact Landau-Lifshitz independent colored-OU thermal SNR at V = Vmin_L
    th = ll_thermal_xi(dH_dag, Vmin_L * 1e-3, T=T_REF, cv=CV_WATER, alpha_th=ALPHA_TH_WATER)
    snr_th_LL = abs(h_proj) * g / (sig_th_unit * th["sigma0_frac"]) * math.sqrt(1.0 + 1.0 / (lam * th["tau_T_s"]))

    return dict(C0=C0, phi=phi, A=A, x=x, h=h, m=m, cons_err=cons_err,
                lam=lam, h_proj=h_proj, sig_shot_unit=sig_shot_unit,
                snr_shot_unit=snr_shot_unit, Lambda_sat=Lambda_sat,
                Vmin_L=Vmin_L, t_sat_s=t_sat_s, Vmax_mix_L=Vmax_mix_L,
                xi_max_99=xi_max_99, snr_th_LL_at_Vmin=snr_th_LL,
                xi_LL_at_Vmin=th["xi_phys_s12"], tau_T_at_Vmin=th["tau_T_s"])


def hb_cstr_sc(R: float, K: float, k1b: float, khomo: float, C0: float,
               k_bg: float = 0.0, k_rac: float = 0.0) -> tuple[float, float | None]:
    """Find minimum critical catalytic ratio s_c = (k2b/k1b)_c across phi."""
    best_s = float("inf")
    best_phi = None
    for phi in np.geomspace(1e-6, 2.0, 220) * C0 * khomo:
        hi = 200.0
        if hb_cstr_analyze(C0, phi, k1b, hi * k1b, khomo, R, K, k_bg, k_rac) is None:
            continue
        lo = 1.001
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            if hb_cstr_analyze(C0, phi, k1b, mid * k1b, khomo, R, K, k_bg, k_rac) is not None:
                hi = mid
            else:
                lo = mid
        if hi < best_s:
            best_s, best_phi = hi, float(phi)
    return best_s, best_phi


def hb_2comp_exact_cycle(C_mon: float, C_dim: float, k1b: float, k2b: float,
                        k_bg: float, khomo: float, R: float, tau_eff: float,
                        k_rac: float = 0.0, g: float = 4.034e-14,
                        dH_dag: float = 75.0e3, D_eff: float = D_MOL_WATER,
                        chi: float = 1.0, k_rac_dim: float | None = None,
                        include_bleed_noise: bool = True,
                        mass_balanced: bool = True,
                        t2_override_s: float | None = None) -> dict:
    """Exact linearized discrete-cycle recursion for the mass-balanced, catalyst-retaining
    Higgs-Blackmond (2025) two-compartment cycling destructive system WITH measured k_bg,
    monomer racemization k_rac, optional retained-homodimer racemization k_rac_dim,
    ligation conversion chi in (0, 1], and exact catalyst-bleed shot noise.

    Mass- and volume-balanced protocol (constant Compartment 1 volume V, steady homodimer pool C_dim):
      1. Compartment 1 (volume V, duration t1 = tau_eff / gamma0):
         Retained homodimer catalyst (C_dim*V moles, ee = eps_n) + fresh racemic monomer
         (C_mon*V moles, Binomial initial shot noise) + PL (0.10 M).
         Total decay rate at eps_d=0: gamma0 = k_bg + 0.5*(k1b+k2b)*C_dim.
         Surviving monomer: C_surv = C_mon * exp(-tau_eff) (moles C_surv*V).
         With ground-state PVED stabilizing L by -g*RT (gamma_L = (1-g)*gamma0, gamma_D = gamma0):
           d(L-D)/dt = -(gamma0 + 2*k_rac)*(L-D) + 0.5*[(k2b-k1b)*C_dim*eps_n + g*gamma0]*T_m
         Dividing by T_m = L+D gives exact linearized monomer ee slope and PVED drift:
           F'(0)  = 0.5*(k2b-k1b)*C_dim * f_rac     [f_rac = (1 - exp(-2*k_rac*t1))/(2*k_rac)]
           beta_1 = 0.5*gamma0 * f_rac              [-> 0.5*tau_eff as k_rac -> 0]
      2. Separation & catalyst bleed:
         Surviving monomer (C_surv*V moles) is separated to Compartment 2 (concentrated to
         volume V_2 = f*V, monomer concentration 2*(1+R)*C_dim/chi). Fraction f of the old
         catalyst solution (volume f*V, moles f*C_dim*V) is purged/bled, retaining volume
         (1-f)*V containing (1-f)*C_dim*V moles of homodimer catalyst at concentration C_dim.
      3. Compartment 2 (volume f*V, duration t2, fractional monomer conversion chi):
         Ligation at selectivity R = k_het/k_hom produces C_hom_new*V = chi*C_surv*V/(2*(1+R))
         moles of new homodimer (so f = C_hom_new / C_dim <= 1) and R*C_hom_new*V moles of
         catalytically inactive heterodimer (removed/purged).
         Exact ODE slope: G_chi'(0) = ((1+R)/chi) * (1 - (1-chi)^(2/(1+R))) [-> R+1 as chi->1].
         Exact Z2 conservation fixes (n_L-n_D) + 2*(n_LL-n_DD) identically; at eps_m=0, the
         conditional ligation variance is closed-form:
           var_lig_cond_unit = ((1+R)^2/(chi^2*C_surv)) * (2/(3-R))*[(1-chi)-(1-chi)^(4/(1+R))]
         (with logarithmic limit -0.5*(1-chi)*ln(1-chi) at R=3; vanishes identically at chi=1).
      4. Recombination:
         Merging volume f*V of new homodimer (C_dim) with volume (1-f)*V of retained catalyst
         (C_dim) conserves both volume ((1-f)V + fV = V) and homodimer moles (C_dim*V) identically.
         Exact stochastic retention (Binomial aliquot or Hypergeometric) + dimer racemization
         over t_cyc adds variance [f*(1-f) + (1-f)^2*(1 - exp(-4*k_rac_dim*t_cyc))] / (C_dim*N_A*V_L).
      Linearized recursion:
         eps_{n+1} = rho * eps_n + beta_cyc * g + sig_cyc * xi_n,
         rho = (1-f)*exp(-2*k_rac_dim*t_cyc) + f*G_chi'(0)*F'(0),   beta_cyc = f*G_chi'(0)*beta_1.
    """
    if k_rac_dim is None:
        k_rac_dim = k_rac
    gamma0 = k_bg + 0.5 * (k1b + k2b) * C_dim
    t1 = tau_eff / gamma0
    p_surv = math.exp(-tau_eff)
    if k_rac * t1 > 1e-10:
        f_rac = -math.expm1(-2.0 * k_rac * t1) / (2.0 * k_rac)
    else:
        f_rac = t1 * (1.0 - k_rac * t1)
    F_prime = 0.5 * (k2b - k1b) * C_dim * f_rac
    beta_1 = 0.5 * gamma0 * f_rac  # exact per unit g for gamma_L=(1-g)*gamma0, gamma_D=gamma0

    # Exact variance of alpha(t1) per (1 / (N_A * V_L)), INCLUDING initial Binomial draw:
    # solving dV_a/dt = -2*(gamma0 + 2*k_rac)*V_a + (0.25*gamma0 + k_rac)*C_mon*exp(-gamma0*t)
    # from V_a(0) = 0.25*C_mon gives V_a(t1) = 0.25*C_mon*p_surv identically for all k_rac >= 0
    # (symmetric L <-> D flips preserve the racemic Bernoulli(1/2) survival distribution),
    # hence var_eps_m_unit = 4*V_a(t1)/(C_mon*p_surv)^2 = 1/(C_mon*p_surv) without exp overflow.
    var_eps_m_unit = 1.0 / (C_mon * p_surv)

    # Compartment 2 duration (Deng 2024: 94% in 3.0 d at 0.4 M Ac-Leu-CN unless overridden)
    t2 = (-math.log(1.0 - 0.94) / (khomo * (1.0 + R) * 0.4)) if t2_override_s is None else float(t2_override_s)
    t_cyc = t1 + t2

    # Newly produced homodimer concentration (referenced to volume V) and replacement fraction f
    C_surv = C_mon * p_surv
    C_hom_new = chi * C_surv / (2.0 * (1.0 + R))
    if mass_balanced:
        f = C_hom_new / C_dim
        if f > 1.0 + 1e-12:
            raise ValueError(f"Mass balance violated: f={f:.4f} > 1 (C_hom_new={C_hom_new:.4e} > C_dim={C_dim:.4e})")
        f = min(f, 1.0)
    else:
        f = 1.0

    # Exact Compartment 2 slope G_chi'(0) and conditional ligation variance at eps_m = 0
    s = 1.0 - chi
    if s > 0.0:
        G_prime = (1.0 + R) * (1.0 - s ** (2.0 / (1.0 + R))) / chi
        if abs(R - 3.0) < 1e-8:
            Vv_over_u0 = -0.5 * s * math.log(s)
        else:
            Vv_over_u0 = (2.0 / (3.0 - R)) * (s - s ** (4.0 / (1.0 + R)))
        var_eps_d_cond_unit = Vv_over_u0 * ((1.0 + R) ** 2) / (chi * chi * C_surv)
    else:
        G_prime = 1.0 + R
        var_eps_d_cond_unit = 0.0

    # Loop multiplier rho, per-cycle PVED bias, and exact total shot-noise variance
    dim_decay = math.exp(-2.0 * k_rac_dim * t_cyc)
    rho_raw = G_prime * F_prime
    rho = (1.0 - f) * dim_decay + f * rho_raw
    beta_cyc = f * G_prime * beta_1  # per unit g

    var_new_unit = (f * f) * ((G_prime ** 2) * var_eps_m_unit + var_eps_d_cond_unit)
    var_bleed_unit = (f * (1.0 - f) / C_dim) if (mass_balanced and include_bleed_noise) else 0.0
    var_dim_rac_unit = ((1.0 - f) ** 2) * (-math.expm1(-4.0 * k_rac_dim * t_cyc)) / C_dim if mass_balanced else 0.0
    sig_cyc_unit = math.sqrt(var_new_unit + var_bleed_unit + var_dim_rac_unit)

    if rho <= 1.0:
        return dict(rho=rho, rho_raw=rho_raw, f=f, C_hom_new=C_hom_new, chi=chi,
                    F_prime=F_prime, G_prime=G_prime, t1_s=t1, t2_s=t2,
                    t_cyc_s=t_cyc, amplifies=False)

    lam_eff = math.log(rho) / t_cyc
    snr_unit = abs(beta_cyc) / sig_cyc_unit * math.sqrt((rho + 1.0) / (rho - 1.0))
    Vmin_L = (Z_99 / (g * snr_unit)) ** 2 / N_A

    # Cycles to reach ee ~ 0.5 from initial rms at V = Vmin_L
    eps_rms = (sig_cyc_unit / math.sqrt(N_A * Vmin_L)) / math.sqrt(rho * rho - 1.0)
    n_sat = math.log(0.5 / max(eps_rms, 1e-300)) / math.log(rho)
    t_sat_s = n_sat * t_cyc
    Vmax_mix_L = 1e3 * v_eff_continuum(D_eff, t_sat_s, dim=3)
    D_req_m2_s = (Vmin_L * 1e-3) ** (2.0 / 3.0) / (8.0 * math.pi * t_sat_s)
    t_sweep_yr = 1.0 / (g * lam_eff * YR_S)

    # Independent thermal noise (Compartment 1 white-noise bound xi_max_99)
    s_th_coeff = 0.5 * (k_bg ** 2 + (0.5 * k1b * C_dim) ** 2 + (0.5 * k2b * C_dim) ** 2)
    if k_rac * t1 > 1e-10:
        f_th = -math.expm1(-4.0 * k_rac * t1) / (4.0 * k_rac)
    else:
        f_th = t1 * (1.0 - 2.0 * k_rac * t1)
    var_eps_m_th_unit = s_th_coeff * f_th  # per xi^2 (with xi in s^1/2)
    sig_cyc_th_unit = f * G_prime * math.sqrt(var_eps_m_th_unit)
    xi_max_99 = abs(beta_cyc) * g / sig_cyc_th_unit * math.sqrt((rho + 1.0) / (rho - 1.0)) / Z_99

    # Exact discrete-cycle colored-OU Landau-Lifshitz thermal SNR (independent-bath bound) at V = Vmin_L,
    # including Compartment 1 racemization damping exp(-2*k_rac*(t1 - s)) in X_n = int_0^{t1} exp(-a*(t1-s)) eta(n*t_cyc+s) ds
    th = ll_thermal_xi(dH_dag, Vmin_L * 1e-3, T=T_REF, cv=CV_WATER, alpha_th=ALPHA_TH_WATER)
    tau_T = th["tau_T_s"]
    sig0 = th["sigma0_frac"]
    a_ou = 2.0 * k_rac
    b_ou = 1.0 / tau_T
    x_a = a_ou * t1
    x_b = b_ou * t1
    x2 = t2 / tau_T
    def _phi1(z):
        if abs(z) > 1e-7:
            return -math.expm1(-z) / z
        return 1.0 - 0.5 * z + (z * z) / 6.0 - (z * z * z) / 24.0
    if x_a + x_b < 1e-4:
        # Exact 2nd-order Taylor expansion of int_0^1 int_0^1 exp(-x_a*(w1+w2) - x_b*|w1-w2|) dw1 dw2
        C0_norm = (t1 * t1) * (1.0 - x_a - x_b / 3.0 + (7.0 * x_a * x_a + 4.0 * x_a * x_b + x_b * x_b) / 12.0)
    else:
        term1 = t1 * _phi1(2.0 * x_a)
        m_min = min(2.0 * x_a, x_a + x_b)
        term2 = (math.exp(-m_min) if m_min < 700.0 else 0.0) * t1 * _phi1(abs(x_b - x_a))
        C0_norm = (2.0 / (a_ou + b_ou)) * (term1 - term2)
    IA = t1 * _phi1(x_a + x_b)
    m_ab = min(x_a, x_b)
    IB = (math.exp(-m_ab) if m_ab < 700.0 else 0.0) * t1 * _phi1(abs(x_b - x_a))
    r_c = math.exp(-(x_b + x2)) if (x_b + x2) < 700.0 else 0.0
    cross_num = IA * IB * (math.exp(-x2) if x2 < 700.0 else 0.0)
    var_S_norm = (C0_norm + 2.0 * cross_num / (rho - r_c)) / (rho * rho - 1.0)
    snr_th_LL = (abs(beta_1) * g / (rho - 1.0)) / (math.sqrt(s_th_coeff) * sig0 * math.sqrt(var_S_norm))

    # One-sided cooling-drift tolerance at fixed t1 (with assumed Ea = dH_dag, neglecting R(T))
    rho_raw_crit = (1.0 - (1.0 - f) * dim_decay) / f
    dT_cool_K = (1.0 - rho_raw_crit / rho_raw) * R_GAS * (T_REF ** 2) / dH_dag

    return dict(
        amplifies=True, mass_balanced=mass_balanced, include_bleed_noise=include_bleed_noise,
        chi=chi, f=f, C_hom_new=C_hom_new, C_mon_comp2_M=(C_surv / f) if f > 0 else None,
        rho_raw=rho_raw, rho=rho, F_prime=F_prime, G_prime=G_prime,
        beta_1=beta_1, beta_cyc=beta_cyc, sig_cyc_unit=sig_cyc_unit,
        var_new_unit=var_new_unit, var_bleed_unit=var_bleed_unit,
        var_lig_cond_unit=var_eps_d_cond_unit, var_dim_rac_unit=var_dim_rac_unit,
        snr_unit=snr_unit,
        t1_s=t1, t2_s=t2, t_cyc_s=t_cyc, lam_eff=lam_eff,
        n_sat=n_sat, t_sat_s=t_sat_s,
        Vmin_L=Vmin_L, Vmax_mix_L=Vmax_mix_L, D_req_m2_s=D_req_m2_s,
        t_sweep_yr=t_sweep_yr,
        xi_max_99=xi_max_99,
        xi_LL_at_Vmin=th["xi_phys_s12"],
        tau_T_at_Vmin=tau_T,
        snr_th_LL_at_Vmin=snr_th_LL,
        dT_cool_K=dT_cool_K,
        p_surv=p_surv,
    )


# ---------------------------------------------------------------------------
# Network B: Dimeric ML2-Soai model calibrated to Trapp (2020) Table 2
# ---------------------------------------------------------------------------

def soai_ml2_analyze(K_het_over_hom: float = 2.0, A_conc: float = 0.025,
                     Z_conc: float = 0.040, C_prod: float = 0.002,
                     k0_bg: float = 1.0e-6, g: float = 4.034e-14,
                     dH_dag: float = 47.7e3, D_eff: float = D_MOL_TOLUENE) -> dict:
    """Blackmond (2001) ML2 dimeric-catalyst Soai model calibrated to Trapp (2020) Table 2:
    K_hom = K2 = 81 M^-1, K_het = ratio * K_hom (Trapp Table 2 gives statistical 162/81 = 2;
    we also evaluate 4 and 10). Catalytic rate k_cat is calibrated so that 25 mM A + 40 mM Z
    + 2 mM product reaches ~82% conversion in 1200 s (matching Trapp Fig. 7 / our ODE check).
    """
    tp = trapp_2020_soai_params()
    K_hom = tp["k2"] / tp["km2"]          # 81.4 M^-1
    K_het = K_het_over_hom * K_hom

    # Solve monomeric [R]=[S]=m at racemic state: 2*m + 4*K_hom*m^2 + 2*K_het*m^2 = C_prod
    def mono_conc(C):
        a_q = 4.0 * K_hom + 2.0 * K_het
        b_q = 2.0
        return (-b_q + math.sqrt(b_q * b_q + 4.0 * a_q * C)) / (2.0 * a_q)

    # Calibrate effective turnover rate k_cat [s^-1] at t=0 (A0=0.025, Z0=0.040, C=0.002)
    # Match conversion rate r_rxn = (A_final_drop / 1200) ~ 1.7e-5 M/s (or exponential growth)
    # Using exact batch ODE of dimeric catalyst: dC/dt = k0*A*Z + k_cat*A*Z*2*K_hom*m(C)^2
    # Calibrate k_cat so A(1200 s) = 4.53e-3 M (matching Trapp 2020 Table 2 simulation)
    def batch_A_final(k_cat):
        def rhs(t, y):
            A = max(y[0], 0.0)
            C = C_prod + (A_conc - A)
            Z = max(Z_conc - (A_conc - A), 0.0)
            m = mono_conc(C)
            r = k0_bg * A * Z + k_cat * A * Z * (2.0 * K_hom * m * m)
            return [-r]
        sol = solve_ivp(rhs, (0.0, 1200.0), [A_conc], rtol=1e-9, atol=1e-12)
        return float(sol.y[0, -1]) - 4.528e-3

    k_cat = brentq(batch_A_final, 1.0, 1e5, xtol=1e-3)

    # Linearized ee growth rate in open-flow / batch at early amplification (C = C_prod, A=A_conc, Z=Z_conc):
    # Note: for R_tot = mR*(1 + 2*K_hom*mR + K_het*mS), d(R_tot - S_tot) = (1 + 4*K_hom*m)*(dmR - dmS)
    # while RR - SS = 2*K_hom*m*(dmR - dmS), and r_cat_R - r_cat_S = k_cat*A*Z*(RR - SS)
    # So exact d(ee)/dt = (lam_ee) * ee, with:
    #   lam_ee = k_cat*A*Z*2*K_hom*m^2 / (m*(1 + 4*K_hom*m)) - (r_bg + r_cat_tot) / C_prod
    # WAIT: check! For r_R = r_0/2 + r_cat*RR, r_tot = r_0 + r_cat*(RR+SS):
    #   d(ee)/dt = (r_R - r_S)/C - ee * r_tot / C
    #   At small ee, RR - SS = 2*K_hom*m^2 * (2*dm/m) and dm/m = ee * (1+2*K_hom*m+K_het*m)/(1+4*K_hom*m)
    #   Wait: let's check dR_tot/dmR at mR=mS=m: 1 + 4*K_hom*m + K_het*m, dR_tot/dmS = K_het*m!
    #   So d(R_tot - S_tot) = (1 + 4*K_hom*m)*(dmR - dmS) => dmR - dmS = C*ee / (1 + 4*K_hom*m)!
    #   Therefore (RR - SS) / (RR + SS) = [2*K_hom*m / (2*K_hom*m^2)] * [C*ee/(1+4*K_hom*m)]
    #     = [C / (m*(1 + 4*K_hom*m))] * ee
    #     = [(2 + 4*K_hom*m + 2*K_het*m) / (1 + 4*K_hom*m)] * ee!
    #   CHECK K_het = 2*K_hom: (2 + 8*K_hom*m)/(1 + 4*K_hom*m) = 2.0 EXACT (Horeau!)!
    m = mono_conc(C_prod)
    amp_factor = (2.0 + (4.0 * K_hom + 2.0 * K_het) * m) / (1.0 + 4.0 * K_hom * m)
    r_cat_tot = k_cat * A_conc * Z_conc * (2.0 * K_hom * m * m)
    r_bg = k0_bg * A_conc * Z_conc
    # Open-flow steady state at C = C_prod has kf = r_tot / C_prod, giving net growth rate:
    lam_ee = (amp_factor * r_cat_tot - (r_cat_tot + r_bg)) / C_prod
    # Biased drift in ee from TS PVED on k_cat (k_R=(1+g/2)k, k_S=(1-g/2)k -> k_R/k_S=1+g):
    # r_cat_R - r_cat_S = 0.5*g*r_cat_tot, so d(ee)/dt += 0.5 * g * r_cat_tot / C_prod
    h_ee_per_g = 0.5 * r_cat_tot / C_prod
    # Conservative production-only CME shot noise in ee = (R_tot - S_tot)/C_prod
    # (open-flow outflow would raise variance rate by an additional factor >= 2):
    # Variance rate = (r_cat_tot + r_bg) / (C_prod^2 * N_A * V_L)
    sig_ee_unit = math.sqrt((r_cat_tot + r_bg) / (C_prod * C_prod))
    snr_unit = h_ee_per_g / sig_ee_unit * math.sqrt(2.0 / lam_ee)
    Vmin_L = (Z_99 / (g * snr_unit)) ** 2 / N_A
    # Batch finite-time check: Trapp reaction ends in ~1200 s (and open-flow t_sat = 25/lam_ee)
    t_sat_s = 25.0 / lam_ee
    Vmax_mol_L = 1e3 * v_eff_continuum(D_eff, t_sat_s, dim=3)
    Vmax_mol_batch_L = 1e3 * v_eff_continuum(D_eff, 1200.0, dim=3)
    Vmax_stir_L = 1e3 * v_eff_continuum(1e-4, t_sat_s, dim=3)  # vigorous lab/pond stirring
    D_req_m2_s = (Vmin_L * 1e-3) ** (2.0 / 3.0) / (8.0 * math.pi * t_sat_s)
    # Minimum bias dE for 99% selection in a 10 mL (0.01 L) lab flask:
    g_min_10mL = Z_99 / (snr_unit * math.sqrt(N_A * 0.01))
    dE_min_10mL = g_min_10mL * RT_REF
    # Thermal noise (independent-bath upper bound)
    th_10mL = ll_thermal_xi(dH_dag, 1e-5, T=T_REF, cv=CV_TOLUENE, alpha_th=ALPHA_TH_TOLUENE)
    sig_th_unit = math.sqrt(0.5 * ((r_cat_tot / C_prod) ** 2 + (r_bg / C_prod) ** 2))
    xi_max_99 = h_ee_per_g * g / sig_th_unit * math.sqrt(2.0 / lam_ee) / Z_99
    return dict(
        K_hom=K_hom, K_het=K_het, K_het_over_hom=K_het_over_hom,
        k_cat=k_cat, m=m, amp_factor=amp_factor,
        r_cat_tot=r_cat_tot, r_bg=r_bg, lam_ee=lam_ee,
        t_sat_s=t_sat_s, Vmin_L=Vmin_L,
        Vmax_mol_L=Vmax_mol_L, Vmax_mol_batch_L=Vmax_mol_batch_L,
        Vmax_stir_L=Vmax_stir_L, D_req_m2_s=D_req_m2_s,
        dE_min_10mL_J_mol=dE_min_10mL,
        xi_max_99_PVED=xi_max_99,
        xi_LL_10mL=th_10mL["xi_phys_s12"],
    )
