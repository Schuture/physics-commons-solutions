"""Coupled RT IMC-driven aging and thermal-expansion-mismatch cycling models for beta-Sn whiskers.

Reuses the exact mixed-BVP conductance solver from mixed_bvp_solver.py and uses physical
parameters strictly from opened OA sources (Boettinger et al. 2005 Acta Mater. 53,
Chason et al. 2008 APL 92, Sarobol et al. 2016 Wiley Ch. 1), with unmeasured quantities
(Q_gb, oxide fracture product t_ox*tau_ox, friction stress, cracking trajectory (a_n, phi_n),
and standard handbook CTEs for Sn/Si/Cu/Alloy-42) explicitly swept and labeled as
parametric sensitivity inputs.

Single-threaded CPU execution.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import dawsn

from mixed_bvp_solver import (
    g_laplace_intact,
    g_poisson_intact_avg,
    solve_laplace_galerkin,
    solve_poisson_galerkin,
)

# ---------------------------------------------------------------------------
# Physical constants & opened-source parameters
# ---------------------------------------------------------------------------

R_GAS = 8.314462618  # J / (mol K)

# Boettinger et al. (2005), Acta Mater. 53, 5033-5050 (NIST OA PDF)
T_RT = 298.0                 # K (p. 4, p. 22)
LAMBDA_DGB_RT = 6.0e-22      # m^3/s (p. 22, citing Kaur & Gust 1989)
GRAIN_SIZE = 3.0e-6          # m (p. 22)
D_EFF_RT = 2.0 * LAMBDA_DGB_RT / GRAIN_SIZE  # 4.0e-16 m^2/s (p. 22: 2*lambda/g)
OMEGA_SN = 1.7e-5            # m^3/mol (p. 22)
A0_BOET = 2.0e-6             # m (p. 22)
B_BOET = 100.0e-6            # m (p. 22)

# Table 2 (p. 13)
E_F = 50.0e9
NU_F = 0.357
E_F_PRIME = 78.0e9           # Pa (printed value; 50/(1-0.357) = 77.76 GPa)
E_IMC = 86.0e9
NU_IMC = 0.30
E_IMC_PRIME = 122.0e9        # Pa (printed value; 86/0.7 = 122.86 GPa)
E_S = 134.0e9
NU_S = 0.386
E_S_PRIME = 216.0e9          # Pa (printed value; 134/0.614 = 218.24 GPa)
D_S = 152.0e-6               # m
L_BEAM = 20.0e-3             # m
DF_16 = 16.0e-6              # m
DF_7 = 7.0e-6                # m
DF_3 = 3.0e-6                # m

# Table 3 (p. 17) initial compressive stress (16 um deposits, t ~ 900 s)
SIGMA_0_SN = -15.5e6         # Pa
SIGMA_0_SNPB = -4.0e6        # Pa
SIGMA_0_SNCU = -36.5e6       # Pa

# IMC kinetics (p. 4)
B_ONISHI_298 = 4.7e-20       # m^2/s (4.7e-16 cm^2/s; Onishi & Fujibuchi 1975)
B_STAFFORD_298 = 1.76e-19    # m^2/s (1.76e-15 cm^2/s; QCM)
B_PRIME_TU = 4.0e-14         # m/s   (4.0e-12 cm/s; linear stage <= 300 nm)
S_IMC = 5.0 / 11.0           # Appendix Eq. [A2], p. 27

# Hillock volumetric strain (p. 12)
DV_OVER_V_HILLOCK = 8.0e-4   # at t = 7.86e6 s (16 um pure Sn)
T_HILLOCK = 7.86e6           # s
VOL_PER_AREA_HILLOCK = 0.012e-6  # m (0.012 um)

# Chason et al. (2008) APL 92, 171901
SIGMA_Y_CHASON = 12.0e6      # Pa (saturated compressive stress ~ -12 MPa; yield ~ 11 MPa)
SIGMA_Y_BOET_KNOOP = 44.0e6  # Pa (pure Sn Knoop ~44 MPa, p. 7)

# Standard textbook CTEs (explicitly flagged as handbook sensitivity values, not from Boettinger)
ALPHA_SN = 23.4e-6           # K^-1 (polycrystalline beta-Sn near RT)
CTE_SUBSTRATES = {
    "Si": 2.6e-6,            # Delta alpha = 20.8e-6 K^-1
    "Alloy42": 4.6e-6,       # Delta alpha = 18.8e-6 K^-1
    "Cu": 16.5e-6,           # Delta alpha =  6.9e-6 K^-1
}


# ---------------------------------------------------------------------------
# Fast cached wrapper around exact mixed-BVP conductances
# ---------------------------------------------------------------------------

_G_CACHE: Dict[Tuple[str, float, float], float] = {}


def get_G(rho: float, phi: float, model: str = "laplace") -> float:
    """Return dimensionless conductance G(a/b, phi) for model in {'laplace', 'poisson'}."""
    if phi >= math.pi - 1e-12:
        return 0.0
    if phi <= 0.0:
        return g_laplace_intact(rho) if model == "laplace" else g_poisson_intact_avg(rho)
    key = (model, round(rho, 10), round(phi, 10))
    if key not in _G_CACHE:
        if model == "laplace":
            _G_CACHE[key] = solve_laplace_galerkin(rho, phi, N=24)["G"]
        elif model == "poisson":
            _G_CACHE[key] = solve_poisson_galerkin(rho, phi, N=24)["G_avg"]
        else:
            raise ValueError(f"Unknown model: {model}")
    return _G_CACHE[key]


def d_eff_arrhenius(T: float, Q_gb: float = 40.0e3, scale: float = 1.0) -> float:
    """Effective diffusivity D_eff(T) = scale * D_EFF_RT * exp(-Q_gb/R * (1/T - 1/T_RT))."""
    return scale * D_EFF_RT * math.exp(-(Q_gb / R_GAS) * (1.0 / T - 1.0 / T_RT))


def whisker_velocity(
    sigma_f: float,
    a: float,
    b: float,
    ell: float,
    phi: float,
    T: float = T_RT,
    D_eff: float = D_EFF_RT,
    model: str = "laplace",
    sigma_crit: float = 0.0,
) -> float:
    """Exact whisker tip velocity v (m/s) for signed stress sigma_f (< 0 compressive).

    v = ell * [2 D_eff Omega / (R T a^2)] * G(a/b, phi) * max(0, -sigma_f - sigma_crit).
    Recovers Boettinger (2005) Eq. [7] identically when phi=0, model='laplace', sigma_crit=0.
    """
    drive = -sigma_f - sigma_crit
    if drive <= 0.0 or a <= 0.0 or phi >= math.pi:
        return 0.0
    G = get_G(a / b, phi, model=model)
    return ell * (2.0 * D_eff * OMEGA_SN / (R_GAS * T * a * a)) * G * drive


def relaxation_time(
    a: float,
    b: float,
    d_f: float,
    ell: float,
    phi: float,
    T: float = T_RT,
    D_eff: float = D_EFF_RT,
    model: str = "laplace",
    E_prime: float = E_F_PRIME,
) -> float:
    """Rigid-substrate stress relaxation time tau_R (s)."""
    G = get_G(a / b, phi, model=model)
    if G <= 0.0:
        return float("inf")
    return (d_f / ell) * (R_GAS * T * b * b) / (E_prime * OMEGA_SN * D_eff * G)


def sarobol_eq16_velocity(
    sigma_f: float,
    a: float,
    b: float,
    theta_rad: float,
    T: float = T_RT,
    D_eff: float = D_EFF_RT,
    sigma_fric: float = 0.0,
    t_ox_tau_ox: float = 0.0,
) -> float:
    """Sarobol et al. (2016) Eq. (1.6) verbatim (uses 1/a scaling instead of 2*ell/a^2)."""
    sigma_crit = sigma_fric / math.tan(theta_rad) + 2.0 * t_ox_tau_ox / a
    drive = -sigma_f - sigma_crit
    if drive <= 0.0:
        return 0.0
    return (OMEGA_SN * D_eff / (R_GAS * T * math.log(b / a))) * (1.0 / a) * drive


def sarobol_eq17_velocity(
    sigma_f: float,
    a: float,
    a0: float,
    T: float = T_RT,
    D_eff: float = D_EFF_RT,
    sigma_crit: float = 0.0,
) -> float:
    """Sarobol et al. (2016) Eq. (1.7) with A_accum = pi*a^2 and grad(sigma) = Delta_sigma / (3 a0 - a)."""
    drive = -sigma_f - sigma_crit
    if drive <= 0.0:
        return 0.0
    return (OMEGA_SN * D_eff / (R_GAS * T)) * (1.0 / (3.0 * a0 - a)) * drive


# ---------------------------------------------------------------------------
# Part A: Room-Temperature IMC-Driven Aging (Boettinger 2005 Benchmark)
# ---------------------------------------------------------------------------

def two_layer_stoney_state(
    eps_pl: float,
    d_imc: float,
    eps0_f: float,
    eps0_imc: float,
    d_f0: float = DF_16,
    d_s0: float = D_S,
) -> Tuple[float, float, float, float, float]:
    """Exact algebraic solution of Boettinger (2005) Appendix Eqs. [A2]-[A8].

    Returns (sigma_f, sigma_imc, eps_T, delta_beam, d_f).
    """
    d_f = max(1e-12, d_f0 - S_IMC * d_imc)
    d_s = max(1e-12, d_s0 - (1.0 - S_IMC) * d_imc)
    c_beam = 4.0 / (E_S_PRIME * d_s)
    num = c_beam * (d_imc * E_IMC_PRIME * eps0_imc + d_f * E_F_PRIME * (eps0_f + eps_pl))
    den = 1.0 + c_beam * (d_imc * E_IMC_PRIME + d_f * E_F_PRIME)
    eps_T = num / den
    sigma_f = E_F_PRIME * (eps_T - eps0_f - eps_pl)
    sigma_imc = E_IMC_PRIME * (eps_T - eps0_imc)
    delta = -(3.0 * L_BEAM * L_BEAM / (4.0 * d_s)) * eps_T
    return sigma_f, sigma_imc, eps_T, delta, d_f


def solve_rt_aging_two_layer(
    sigma_0: float,
    eps0_imc: float,
    B_imc: float = B_ONISHI_298,
    imc_mode: str = "parabolic",
    B_prime: float = B_PRIME_TU,
    d_f0: float = DF_16,
    a: float = A0_BOET,
    b: float = B_BOET,
    phi: float = 0.0,
    model: str = "laplace",
    t0: float = 900.0,
    t_end: float = 3.0e7,
    n_out: int = 300,
    d_eff_scale: float = 1.0,
    rtol: float = 1e-10,
    atol: float = 1e-14,
) -> Dict:
    """Integrate Boettinger (2005) two-layer Stoney ODE coupled to exact whisker creep."""
    G = get_G(a / b, phi, model=model)
    D_eff = D_EFF_RT * d_eff_scale
    pref = (OMEGA_SN * D_eff / (R_GAS * T_RT * b * b)) * G  # 1/(Pa s)

    # Determine eps0_f matching initial sigma_0 at t = 0 (neglecting IMC)
    alpha_c = 1.0 + 4.0 * E_F_PRIME * d_f0 / (E_S_PRIME * D_S)
    eps0_f = -alpha_c * sigma_0 / E_F_PRIME

    def d_imc_fn(t: float) -> float:
        if imc_mode == "none" or B_imc == 0.0 and imc_mode == "parabolic":
            return 0.0
        if imc_mode == "parabolic":
            return math.sqrt(B_imc * t)
        if imc_mode == "linear_then_parabolic":
            # Transition at d_imc = 300 nm so d_imc is continuous
            t_tr = 300.0e-9 / B_prime
            if t <= t_tr:
                return B_prime * t
            return math.sqrt((300.0e-9) ** 2 + B_imc * (t - t_tr))
        if imc_mode == "linear":
            return B_prime * t
        raise ValueError(f"Unknown imc_mode: {imc_mode}")

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        eps_pl, L = y[0], y[1]
        d_imc = d_imc_fn(t)
        sigma_f, _, _, _, d_f = two_layer_stoney_state(eps_pl, d_imc, eps0_f, eps0_imc, d_f0=d_f0)
        if d_f <= 1e-10 or sigma_f >= 0.0:
            return np.array([0.0, 0.0])
        # ell = d_f (Hutchinson / Boettinger Eq. [8])
        eps_pl_dot = pref * sigma_f  # < 0 when compressive
        v = -(2.0 * b * b * d_f / (a * a)) * eps_pl_dot
        return np.array([eps_pl_dot, v])

    t_eval = np.geomspace(t0, t_end, n_out)
    sol = solve_ivp(rhs, (t0, t_end), np.array([0.0, 0.0]), t_eval=t_eval, method="Radau", rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"RT aging ODE failed: {sol.message}")

    sig_f = np.empty_like(t_eval)
    sig_imc = np.empty_like(t_eval)
    delta = np.empty_like(t_eval)
    d_imc_arr = np.empty_like(t_eval)
    d_f_arr = np.empty_like(t_eval)
    v_arr = np.empty_like(t_eval)
    for i, t in enumerate(t_eval):
        di = d_imc_fn(float(t))
        sf, si, _, dl, df_i = two_layer_stoney_state(float(sol.y[0, i]), di, eps0_f, eps0_imc, d_f0=d_f0)
        sig_f[i] = sf
        sig_imc[i] = si
        delta[i] = dl
        d_imc_arr[i] = di
        d_f_arr[i] = df_i
        v_arr[i] = -(2.0 * b * b * df_i / (a * a)) * pref * sf if sf < 0.0 else 0.0

    # Closed-form Dawson benchmark for constant d_f = d_f0, constant d_s = D_S, parabolic IMC
    sigma_dawson = None
    if imc_mode == "parabolic" and B_imc > 0.0:
        tau_c = alpha_c * (R_GAS * T_RT * b * b) / (E_F_PRIME * OMEGA_SN * D_eff * G)
        kappa_eff = (4.0 * E_F_PRIME * E_IMC_PRIME * abs(eps0_imc)) / (E_S_PRIME * D_S * alpha_c)
        s0_exact, _, _, _, _ = two_layer_stoney_state(0.0, d_imc_fn(t0), eps0_f, eps0_imc, d_f0=d_f0)
        x = np.sqrt(t_eval / tau_c)
        x0 = math.sqrt(t0 / tau_c)
        decay = np.exp(-(t_eval - t0) / tau_c)
        sigma_dawson = s0_exact * decay - kappa_eff * math.sqrt(B_imc * tau_c) * (dawsn(x) - decay * float(dawsn(x0)))

    return {
        "t": t_eval,
        "eps_pl": sol.y[0],
        "L": sol.y[1],
        "v": v_arr,
        "sigma_f": sig_f,
        "sigma_imc": sig_imc,
        "delta": delta,
        "d_imc": d_imc_arr,
        "d_f": d_f_arr,
        "alpha_c": alpha_c,
        "eps0_f": eps0_f,
        "G": G,
        "sigma_dawson": sigma_dawson,
        "dv_over_v": (a * a * sol.y[1]) / (b * b * d_f0),
    }


def run_rt_aging_suite(out_dir: Path) -> Dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    summary: Dict = {}

    # 1. Verbatim check of Boettinger (2005) Eq. [7] and Eq. [8]
    ln_ba = math.log(B_BOET / A0_BOET)
    eps_dot_10MPa_eq8 = (OMEGA_SN * D_EFF_RT / (R_GAS * T_RT * B_BOET * B_BOET * ln_ba)) * 10.0e6
    v_10MPa_eq7 = DF_16 * (2.0 * D_EFF_RT * OMEGA_SN / (R_GAS * T_RT * A0_BOET * A0_BOET * ln_ba)) * 10.0e6
    v_15p5_eq7 = whisker_velocity(SIGMA_0_SN, A0_BOET, B_BOET, DF_16, 0.0, model="laplace")
    v_36p5_eq7 = whisker_velocity(SIGMA_0_SNCU, A0_BOET, B_BOET, DF_16, 0.0, model="laplace")
    v_15p5_P = whisker_velocity(SIGMA_0_SN, A0_BOET, B_BOET, DF_16, 0.0, model="poisson")
    tau_R_L = relaxation_time(A0_BOET, B_BOET, DF_16, DF_16, 0.0, model="laplace")
    tau_R_P = relaxation_time(A0_BOET, B_BOET, DF_16, DF_16, 0.0, model="poisson")
    L_inf_Sn = (2.0 * B_BOET * B_BOET * DF_16 / (A0_BOET * A0_BOET * E_F_PRIME)) * abs(SIGMA_0_SN)
    L_inf_SnCu = (2.0 * B_BOET * B_BOET * DF_16 / (A0_BOET * A0_BOET * E_F_PRIME)) * abs(SIGMA_0_SNCU)
    dv_Sn_rigid = 2.0 * abs(SIGMA_0_SN) / E_F_PRIME
    dv_SnCu_rigid = 2.0 * abs(SIGMA_0_SNCU) / E_F_PRIME

    # Compare with Chason (2008) 1.2 um Sn saturated stress -12 MPa
    v_chason_12MPa_b100 = whisker_velocity(-SIGMA_Y_CHASON, 1.0e-6, 100.0e-6, 1.2e-6, 0.0, model="laplace")
    v_chason_12MPa_b12 = whisker_velocity(-SIGMA_Y_CHASON, 1.0e-6, 12.0e-6, 1.2e-6, 0.0, model="laplace")

    # Hillock volumetric strain comparison (Boettinger p. 12: dV/V = 8e-4, Eq. [3] -> dsigma = 30 MPa)
    dsigma_hillock_eq3 = 0.5 * E_F_PRIME * DV_OVER_V_HILLOCK
    # Volumetric strain rate implied by 0.012 um over 7.86e6 s (about 1/3 within 1 h, 2/3 thereafter per p. 12)
    avg_dvdt_hillock = DV_OVER_V_HILLOCK / T_HILLOCK

    summary["boettinger_checks"] = {
        "D_eff_RT_m2_s": D_EFF_RT,
        "ln_b_over_a": ln_ba,
        "G_L_intact_0p02": get_G(0.02, 0.0, "laplace"),
        "G_P_intact_0p02": get_G(0.02, 0.0, "poisson"),
        "G_P_over_G_L_0p02": get_G(0.02, 0.0, "poisson") / get_G(0.02, 0.0, "laplace"),
        "eps_dot_10MPa_eq8_verbatim_s-1": eps_dot_10MPa_eq8,
        "eps_dot_10MPa_fig17_dashed_approx_s-1": 2.23e-10,
        "fig17_ratio_eq8_over_plotted": eps_dot_10MPa_eq8 / 2.23e-10,
        "v_10MPa_eq7_m_s": v_10MPa_eq7,
        "v_Sn_15p5MPa_L_m_s": v_15p5_eq7,
        "v_Sn_15p5MPa_P_m_s": v_15p5_P,
        "v_SnCu_36p5MPa_L_m_s": v_36p5_eq7,
        "v_SnCu_36p5MPa_mm_yr": v_36p5_eq7 * 3.1536e7 * 1e3,
        "v_Sn_15p5MPa_mm_yr": v_15p5_eq7 * 3.1536e7 * 1e3,
        "tau_R_laplace_s": tau_R_L,
        "tau_R_poisson_s": tau_R_P,
        "alpha_c_beam_compliance_16um": 1.0 + 4.0 * E_F_PRIME * DF_16 / (E_S_PRIME * D_S),
        "L_inf_pureSn_decay_m": L_inf_Sn,
        "L_inf_SnCu_decay_m": L_inf_SnCu,
        "dV_V_pureSn_rigid": dv_Sn_rigid,
        "dV_V_SnCu_rigid": dv_SnCu_rigid,
        "dV_V_hillock_measured": DV_OVER_V_HILLOCK,
        "dsigma_hillock_eq3_MPa": dsigma_hillock_eq3 / 1e6,
        "avg_dVdt_hillock_s-1": avg_dvdt_hillock,
        "v_chason_12MPa_a1_b100_df1p2_m_s": v_chason_12MPa_b100,
        "v_chason_12MPa_a1_b12_df1p2_m_s": v_chason_12MPa_b12,
    }

    # 2. Pure-decay exact closed-form check vs ODE (eps0_imc = 0, no IMC)
    res_decay = solve_rt_aging_two_layer(SIGMA_0_SN, 0.0, B_imc=0.0, imc_mode="none", model="laplace")
    tau_c = res_decay["alpha_c"] * tau_R_L
    t = res_decay["t"]
    s0_ex, _, _, _, _ = two_layer_stoney_state(0.0, 0.0, res_decay["eps0_f"], 0.0)
    sig_ex = s0_ex * np.exp(-(t - t[0]) / tau_c)
    L_ex = res_decay["alpha_c"] * (2.0 * B_BOET ** 2 * DF_16 / (A0_BOET ** 2 * E_F_PRIME)) * abs(s0_ex) * (1.0 - np.exp(-(t - t[0]) / tau_c))
    summary["decay_exact_check"] = {
        "max_rel_sigma_err": float(np.max(np.abs(res_decay["sigma_f"] - sig_ex)) / abs(s0_ex)),
        "max_rel_L_err": float(np.max(np.abs(res_decay["L"] - L_ex)) / L_ex[-1]),
    }

    # 3. Dawson closed-form check vs full thinning-film two-layer ODE (eps0_imc = -2e-3)
    res_imc_check = solve_rt_aging_two_layer(SIGMA_0_SN, -2.0e-3, B_imc=B_ONISHI_298, imc_mode="parabolic", model="laplace")
    daw_err = float(np.max(np.abs(res_imc_check["sigma_f"] - res_imc_check["sigma_dawson"])) / abs(SIGMA_0_SN))
    summary["dawson_thin_film_vs_full_ode_max_diff"] = daw_err

    # 4. Sweep over alloys, IMC models, eps0_imc, and Laplace vs Poisson vs cracked phi
    rt_cases = []
    configs = [
        ("Sn_const_stress", SIGMA_0_SN, 0.0, 0.0, "none", 0.0, "laplace"),
        ("Sn_decay_noIMC_L", SIGMA_0_SN, 0.0, 0.0, "none", 0.0, "laplace"),
        ("Sn_decay_noIMC_P", SIGMA_0_SN, 0.0, 0.0, "none", 0.0, "poisson"),
        ("Sn_IMC_dissol_min", SIGMA_0_SN, -1.0e-4, B_ONISHI_298, "parabolic", 0.0, "laplace"),
        ("Sn_IMC_dissol_max", SIGMA_0_SN, -5.1e-4, B_ONISHI_298, "parabolic", 0.0, "laplace"),
        ("Sn_IMC_eps-1e-3_Onishi", SIGMA_0_SN, -1.0e-3, B_ONISHI_298, "parabolic", 0.0, "laplace"),
        ("Sn_IMC_eps-2e-3_Onishi", SIGMA_0_SN, -2.0e-3, B_ONISHI_298, "parabolic", 0.0, "laplace"),
        ("Sn_IMC_eps-2e-3_Stafford", SIGMA_0_SN, -2.0e-3, B_STAFFORD_298, "parabolic", 0.0, "laplace"),
        ("Sn_IMC_eps-2e-3_LinPar", SIGMA_0_SN, -2.0e-3, B_STAFFORD_298, "linear_then_parabolic", 0.0, "laplace"),
        ("Sn_IMC_eps-2e-3_Poisson", SIGMA_0_SN, -2.0e-3, B_STAFFORD_298, "parabolic", 0.0, "poisson"),
        ("Sn_IMC_eps-2e-2_upper", SIGMA_0_SN, -2.0e-2, B_STAFFORD_298, "parabolic", 0.0, "laplace"),
        ("Sn_IMC_eps-2e-3_phi0p5pi", SIGMA_0_SN, -2.0e-3, B_STAFFORD_298, "parabolic", 0.5 * math.pi, "laplace"),
        ("Sn_IMC_eps-2e-3_phi0p95pi", SIGMA_0_SN, -2.0e-3, B_STAFFORD_298, "parabolic", 0.95 * math.pi, "laplace"),
        ("SnCu_decay_noIMC_L", SIGMA_0_SNCU, 0.0, 0.0, "none", 0.0, "laplace"),
        ("SnCu_IMC_eps-2e-3_Stafford", SIGMA_0_SNCU, -2.0e-3, B_STAFFORD_298, "parabolic", 0.0, "laplace"),
        ("SnPb_decay_noIMC_L", SIGMA_0_SNPB, 0.0, 0.0, "none", 0.0, "laplace"),
    ]
    time_series_for_plot = {}
    for name, s0, e0i, Bv, mode, phi, mdl in configs:
        if name == "Sn_const_stress":
            t_arr = np.geomspace(900.0, 3.0e7, 300)
            v0 = whisker_velocity(s0, A0_BOET, B_BOET, DF_16, phi, model=mdl)
            L_arr = v0 * (t_arr - t_arr[0])
            rt_cases.append({
                "case": name,
                "v_1e3s_nm_s": v0 * 1e9,
                "v_1e6s_nm_s": v0 * 1e9,
                "v_3e7s_nm_s": v0 * 1e9,
                "L_1e6s_um": float(np.interp(1e6, t_arr, L_arr) * 1e6),
                "L_7p86e6s_um": float(np.interp(7.86e6, t_arr, L_arr) * 1e6),
                "L_3e7s_um": float(L_arr[-1] * 1e6),
                "sigma_3e7s_MPa": s0 / 1e6,
                "d_imc_3e7s_um": 0.0,
                "delta_1e6s_um": float(-(3.0 * L_BEAM ** 2 / (4.0 * D_S)) * (-(4.0 * s0 * DF_16) / (E_S_PRIME * D_S)) * 1e6),
            })
            continue
        r = solve_rt_aging_two_layer(s0, e0i, B_imc=Bv, imc_mode=mode, phi=phi, model=mdl)
        t_arr = r["t"]
        rt_cases.append({
            "case": name,
            "v_1e3s_nm_s": float(np.interp(1e3, t_arr, r["v"]) * 1e9),
            "v_1e6s_nm_s": float(np.interp(1e6, t_arr, r["v"]) * 1e9),
            "v_3e7s_nm_s": float(r["v"][-1] * 1e9),
            "L_1e6s_um": float(np.interp(1e6, t_arr, r["L"]) * 1e6),
            "L_7p86e6s_um": float(np.interp(7.86e6, t_arr, r["L"]) * 1e6),
            "L_3e7s_um": float(r["L"][-1] * 1e6),
            "sigma_3e7s_MPa": float(r["sigma_f"][-1] / 1e6),
            "d_imc_3e7s_um": float(r["d_imc"][-1] * 1e6),
            "delta_1e6s_um": float(np.interp(1e6, t_arr, r["delta"]) * 1e6),
        })
        if name in {
            "Sn_decay_noIMC_L",
            "Sn_decay_noIMC_P",
            "Sn_IMC_dissol_max",
            "Sn_IMC_eps-2e-3_Stafford",
            "Sn_IMC_eps-2e-2_upper",
            "SnCu_IMC_eps-2e-3_Stafford",
            "SnPb_decay_noIMC_L",
        }:
            # Downsample slightly for compact JSON
            idx = np.linspace(0, len(t_arr) - 1, 80, dtype=int)
            time_series_for_plot[name] = {
                "t": t_arr[idx].tolist(),
                "L_um": (r["L"][idx] * 1e6).tolist(),
                "v_nm_s": (r["v"][idx] * 1e9).tolist(),
                "sigma_MPa": (r["sigma_f"][idx] / 1e6).tolist(),
                "delta_um": (r["delta"][idx] * 1e6).tolist(),
                "dV_V": r["dv_over_v"][idx].tolist(),
            }

    # 5. Direct volumetric-IMC-source rigid-substrate regime (Chason 2008 / Tu 1994 supply-limited check)
    #    Assuming isotropic IMC volume contraction/expansion fraction gamma_vol = 0.056 (Boettinger p. 16 upper bound)
    #    applied across film thickness d_f0 => d_eps_vol/dt = gamma_vol * d(d_imc)/dt / d_f0
    gamma_vol = 0.056
    t_arr = np.geomspace(900.0, 3.0e7, 200)
    d_imc_staff = np.sqrt(B_STAFFORD_298 * t_arr)
    d_imc_onishi = np.sqrt(B_ONISHI_298 * t_arr)
    dv_vol_staff = gamma_vol * d_imc_staff / DF_16
    dv_vol_onishi = gamma_vol * d_imc_onishi / DF_16
    # Supply-limited whisker length: L_sup(t) = (b^2 / a^2) * gamma_vol * (d_imc(t) - d_imc(t0))
    L_sup_staff_1yr = (B_BOET / A0_BOET) ** 2 * gamma_vol * (d_imc_staff[-1] - d_imc_staff[0])
    L_sup_onishi_1yr = (B_BOET / A0_BOET) ** 2 * gamma_vol * (d_imc_onishi[-1] - d_imc_onishi[0])
    summary["volumetric_imc_supply_limit"] = {
        "gamma_vol_boettinger_p16": gamma_vol,
        "d_imc_onishi_1yr_um": float(d_imc_onishi[-1] * 1e6),
        "d_imc_stafford_1yr_um": float(d_imc_staff[-1] * 1e6),
        "dV_V_onishi_7p86e6s": float(np.interp(T_HILLOCK, t_arr, dv_vol_onishi)),
        "dV_V_stafford_7p86e6s": float(np.interp(T_HILLOCK, t_arr, dv_vol_staff)),
        "L_supply_limit_onishi_1yr_um": float(L_sup_onishi_1yr * 1e6),
        "L_supply_limit_stafford_1yr_um": float(L_sup_staff_1yr * 1e6),
    }

    with open(out_dir / "rt_aging_summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rt_cases[0].keys()))
        writer.writeheader()
        writer.writerows(rt_cases)

    summary["rt_cases"] = rt_cases
    summary["time_series"] = time_series_for_plot
    with open(out_dir / "rt_aging_results.json", "w") as f:
        json.dump(summary, f, indent=2)
    return summary


# ---------------------------------------------------------------------------
# Part B: Thermal-Expansion Mismatch Cycling with Narrowing/Cracking Root
# ---------------------------------------------------------------------------

def make_cycle_profile(
    T_min: float = 233.15,   # -40 C
    T_max: float = 358.15,   # +85 C
    t_ramp_up: float = 900.0,
    t_dwell_hot: float = 900.0,
    t_ramp_dn: float = 900.0,
    t_dwell_cold: float = 900.0,
) -> Tuple[float, Callable[[float], Tuple[float, float]]]:
    """Return (t_cycle, T_and_Tdot(t_local)) for piecewise linear thermal cycle."""
    t1 = t_ramp_up
    t2 = t1 + t_dwell_hot
    t3 = t2 + t_ramp_dn
    t4 = t3 + t_dwell_cold
    rate_up = (T_max - T_min) / t_ramp_up if t_ramp_up > 0 else 0.0
    rate_dn = (T_min - T_max) / t_ramp_dn if t_ramp_dn > 0 else 0.0

    def profile(t_loc: float) -> Tuple[float, float]:
        if t_loc < t1:
            return T_min + rate_up * t_loc, rate_up
        if t_loc < t2:
            return T_max, 0.0
        if t_loc < t3:
            return T_max + rate_dn * (t_loc - t2), rate_dn
        return T_min, 0.0

    return t4, profile


def simulate_thermal_cycling(
    n_cycles: int,
    geometry_fn: Callable[[int], Tuple[float, float]],
    b: float = 12.0e-6,
    d_f: float = 2.0e-6,
    ell_mode: str = "fixed_df",
    conductance_model: str = "laplace",
    substrate: str = "Si",
    T_min: float = 233.15,
    T_max: float = 358.15,
    t_ramp: float = 900.0,
    t_dwell: float = 900.0,
    Q_gb: float = 40.0e3,
    d_eff_scale: float = 1.0,
    sigma_Y: float | None = SIGMA_Y_CHASON,
    sigma_fric: float = 1.0e6,
    theta_deg: float = 70.0,
    t_ox_tau_ox: float = 2.0,     # Pa*m (e.g. 2 nm oxide * 1 GPa fracture stress)
    oxide_on_full_perimeter: bool = True,
    friction_on_full_area: bool = False,
    n_sub_seg: int = 80,
) -> Dict:
    """Integrate coupled thermoelastic + Arrhenius GB-diffusion + plasticity + oxide-arrest ODE
    over n_cycles thermal cycles with per-cycle root geometry (a_n, phi_n).

    Uses exact piecewise exponential/RK4 stepping inside each smooth segment (ramp up,
    hot dwell, ramp down, cold dwell) so discontinuities in T_dot at segment corners are
    handled cleanly without solver chatter!

    ell_mode:
      - 'fixed_df':    ell = d_f  (Boettinger/Hutchinson a^-2 scaling)
      - 'cone':        ell = a / (2 tan theta)  (self-similar stepped cone, a^-1 scaling)
      - 'sarobol_16':  Sarobol Eq. (1.6) verbatim (1/a, intact only)
      - 'sarobol_17':  Sarobol Eq. (1.7) verbatim (1/(3 a0 - a))
    """
    a0, _ = geometry_fn(1)
    theta_rad = math.radians(theta_deg)
    d_alpha = ALPHA_SN - CTE_SUBSTRATES[substrate]
    t_cyc, profile = make_cycle_profile(T_min, T_max, t_ramp, t_dwell, t_ramp, t_dwell)
    seg_bounds = [0.0, t_ramp, t_ramp + t_dwell, 2.0 * t_ramp + t_dwell, t_cyc]

    sigma_f = 0.0  # start stress-free at T_min (first ramp up induces compression)
    L_tot = 0.0

    rows = []
    for n in range(1, n_cycles + 1):
        a_n, phi_n = geometry_fn(n)
        if a_n <= 0.05 * a0 or phi_n >= math.pi - 1e-6:
            rows.append({
                "n": n, "a_um": a_n * 1e6, "phi_over_pi": phi_n / math.pi,
                "G": 0.0, "sigma_crit_MPa": float("nan"), "sigma_min_MPa": sigma_f / 1e6,
                "sigma_max_MPa": sigma_f / 1e6, "dL_nm": 0.0, "L_um": L_tot * 1e6,
                "active_frac": 0.0,
            })
            continue

        # Compute ell_n and intact-arc sliding/accumulation ratio
        fric_intact = 1.0 if friction_on_full_area else (1.0 - phi_n / math.pi)
        if ell_mode == "fixed_df":
            ell_n = d_f
            G_n = get_G(a_n / b, phi_n, model=conductance_model)
            fric_area_ratio = (2.0 * fric_intact * ell_n) / a_n
        elif ell_mode == "cone":
            ell_n = a_n / (2.0 * math.tan(theta_rad))
            G_n = get_G(a_n / b, phi_n, model=conductance_model)
            fric_area_ratio = fric_intact / math.tan(theta_rad)
        elif ell_mode == "sarobol_16":
            ell_n = 0.5 * a_n
            G_n = g_laplace_intact(a_n / b)
            fric_area_ratio = 1.0 / math.tan(theta_rad)
        elif ell_mode == "sarobol_17":
            ell_n = 0.5 * a_n
            G_n = a_n / (3.0 * a0 - a_n)
            fric_area_ratio = 1.0 / math.tan(theta_rad)
        else:
            raise ValueError(f"Unknown ell_mode: {ell_mode}")

        ox_factor = 1.0 if oxide_on_full_perimeter else (1.0 - phi_n / math.pi)
        sigma_crit = sigma_fric * fric_area_ratio + ox_factor * (2.0 * t_ox_tau_ox / a_n)

        # Rate coefficient: dsigma/dt = -E_F_PRIME * d_alpha * Tdot + rate_k(T) * max(0, -sigma_f - sigma_crit)
        # where v = v_k(T) * max(0, -sigma_f - sigma_crit), rate_k = (E_F_PRIME * a_n^2 / (2 * b^2 * d_f)) * v_k
        geom_v = ell_n * (2.0 * OMEGA_SN / (a_n * a_n)) * G_n
        geom_rate = (E_F_PRIME * a_n * a_n / (2.0 * b * b * d_f)) * geom_v

        dL_n = 0.0
        t_active = 0.0
        sig_min = sigma_f
        sig_max = sigma_f

        for s_idx in range(4):
            ts0, ts1 = seg_bounds[s_idx], seg_bounds[s_idx + 1]
            dur = ts1 - ts0
            if dur <= 0.0:
                continue
            dt = dur / n_sub_seg
            for j in range(n_sub_seg):
                t_loc = ts0 + j * dt
                T_mid, Tdot = profile(t_loc + 0.5 * dt)
                D_mid = d_eff_arrhenius(T_mid, Q_gb=Q_gb, scale=d_eff_scale)
                v_k = geom_v * D_mid / (R_GAS * T_mid)
                r_k = geom_rate * D_mid / (R_GAS * T_mid)
                drive_load = -E_F_PRIME * d_alpha * Tdot

                # Exact piecewise linear-ODE step for active (sigma_f < -sigma_crit) / inactive regimes
                # Active branch satisfies dy/dt = drive_load - r_k * y, where y = sigma_f + sigma_crit <= 0.
                rem = dt
                # Phase 1: if inactive, advance elastically until crossing -sigma_crit (if loading into compression)
                if sigma_f > -sigma_crit or (sigma_f == -sigma_crit and drive_load >= 0.0):
                    if sigma_f > -sigma_crit and drive_load < 0.0:
                        t_cross = (-sigma_crit - sigma_f) / drive_load
                        if t_cross >= rem:
                            sigma_new = sigma_f + drive_load * rem
                            if sigma_Y is not None:
                                sigma_new = max(-sigma_Y, min(sigma_Y, sigma_new))
                            sigma_f = sigma_new
                            rem = 0.0
                        else:
                            sigma_f = -sigma_crit
                            rem -= t_cross
                    else:
                        sigma_new = sigma_f + drive_load * rem
                        if sigma_Y is not None:
                            sigma_new = max(-sigma_Y, min(sigma_Y, sigma_new))
                        sigma_f = sigma_new
                        rem = 0.0

                # Phase 2: active branch (sigma_f <= -sigma_crit, and if equal then drive_load < 0)
                if rem > 0.0:
                    y0 = sigma_f + sigma_crit  # <= 0
                    if sigma_Y is not None and y0 <= -(sigma_Y - sigma_crit) and drive_load <= r_k * y0:
                        # Stays clamped on the compressive yield surface -sigma_Y for the entire sub-step
                        sigma_f = -sigma_Y
                        if sigma_Y > sigma_crit:
                            dL_n += v_k * (sigma_Y - sigma_crit) * rem
                            t_active += rem
                    else:
                        if r_k * rem > 1e-10:
                            e_fac = math.exp(-r_k * rem)
                            y_ss = drive_load / r_k
                            y1 = y_ss + (y0 - y_ss) * e_fac
                        else:
                            y_ss = None
                            y_mid = y0 + 0.5 * (drive_load - r_k * y0) * rem
                            y1 = y0 + (drive_load - r_k * y_mid) * rem

                        # Check if unloading crosses back above y = 0 (sigma_f = -sigma_crit)
                        if y1 > 0.0:
                            if y_ss is not None and y_ss > 0.0 and y0 < 0.0:
                                # Exact crossing time for dy/dt = drive_load - r_k*y
                                t_exit = -math.log(y_ss / (y_ss - y0)) / r_k
                                t_exit = max(0.0, min(rem, t_exit))
                                e_ex = math.exp(-r_k * t_exit)
                                int_drive = max(0.0, -(y_ss * t_exit + (y0 - y_ss) * (1.0 - e_ex) / r_k))
                            elif y0 < 0.0:
                                t_exit = max(0.0, min(rem, rem * (-y0) / (y1 - y0)))
                                int_drive = max(0.0, -0.5 * y0 * t_exit)
                            else:
                                t_exit = 0.0
                                int_drive = 0.0
                            dL_n += v_k * int_drive
                            t_active += t_exit
                            # Remaining time (rem - t_exit) evolves elastically in inactive regime
                            sigma_new = -sigma_crit + drive_load * (rem - t_exit)
                            if sigma_Y is not None:
                                sigma_new = max(-sigma_Y, min(sigma_Y, sigma_new))
                            sigma_f = sigma_new
                        else:
                            # Stays active (y1 <= 0) unless clamped by compressive yield -sigma_Y
                            y_cap = -(sigma_Y - sigma_crit) if sigma_Y is not None else -float("inf")
                            if sigma_Y is not None and y1 < y_cap:
                                if y_ss is not None and y_ss < y_cap and y0 > y_cap:
                                    t_hit = -math.log((y_cap - y_ss) / (y0 - y_ss)) / r_k
                                    t_hit = max(0.0, min(rem, t_hit))
                                    e_h = math.exp(-r_k * t_hit)
                                    int_pre = max(0.0, -(y_ss * t_hit + (y0 - y_ss) * (1.0 - e_h) / r_k))
                                elif y0 > y_cap:
                                    t_hit = max(0.0, min(rem, rem * (y_cap - y0) / (y1 - y0)))
                                    int_pre = max(0.0, -0.5 * (y0 + y_cap) * t_hit)
                                else:
                                    t_hit = 0.0
                                    int_pre = 0.0
                                int_drive = int_pre + max(0.0, (sigma_Y - sigma_crit) * (rem - t_hit))
                                sigma_f = -sigma_Y
                            else:
                                if y_ss is not None:
                                    int_drive = max(0.0, -(y_ss * rem + (y0 - y_ss) * (1.0 - e_fac) / r_k))
                                else:
                                    int_drive = max(0.0, -y_mid * rem)
                                sigma_f = y1 - sigma_crit
                            dL_n += v_k * int_drive
                            t_active += rem

                if sigma_f < sig_min:
                    sig_min = sigma_f
                if sigma_f > sig_max:
                    sig_max = sigma_f

        L_tot += dL_n
        rows.append({
            "n": n,
            "a_um": a_n * 1e6,
            "phi_over_pi": phi_n / math.pi,
            "G": G_n,
            "sigma_crit_MPa": sigma_crit / 1e6,
            "sigma_min_MPa": sig_min / 1e6,
            "sigma_max_MPa": sig_max / 1e6,
            "dL_nm": dL_n * 1e9,
            "L_um": L_tot * 1e6,
            "active_frac": t_active / t_cyc,
        })

    return {
        "params": {
            "n_cycles": n_cycles, "b_um": b * 1e6, "d_f_um": d_f * 1e6,
            "ell_mode": ell_mode, "conductance_model": conductance_model,
            "substrate": substrate, "T_min_C": T_min - 273.15, "T_max_C": T_max - 273.15,
            "t_ramp_s": t_ramp, "t_dwell_s": t_dwell, "Q_gb_kJ_mol": Q_gb / 1e3,
            "d_eff_scale": d_eff_scale, "sigma_Y_MPa": None if sigma_Y is None else sigma_Y / 1e6,
            "sigma_fric_MPa": sigma_fric / 1e6, "theta_deg": theta_deg,
            "t_ox_tau_ox_Pa_m": t_ox_tau_ox,
        },
        "rows": rows,
    }


def verify_cycling_limits() -> Dict:
    """Verify exact fast-diffusion (volume-limited) and slow-diffusion (stress-limited) limits,
    plus time-step refinement convergence."""
    a0, b, d_f = 2.0e-6, 100.0e-6, 2.0e-6
    const_geom = lambda n: (a0, 0.0)
    sigma_Y = 12.0e6
    sigma_crit = 2.0e6

    # 1. Slow-diffusion limit (d_eff_scale = 1e-4, pure hot dwell with constant sigma_f = -12 MPa)
    sim_slow = simulate_thermal_cycling(
        n_cycles=3, geometry_fn=const_geom, b=b, d_f=d_f, ell_mode="fixed_df",
        conductance_model="laplace", substrate="Si", t_ramp=900.0, t_dwell=900.0,
        Q_gb=40e3, d_eff_scale=1e-4, sigma_Y=sigma_Y, sigma_fric=0.0, t_ox_tau_ox=sigma_crit * a0 / 2.0,
        n_sub_seg=800,
    )
    # Analytic integral over ramp_up + hot_dwell + ramp_dn while capped at -sigma_Y (with tiny elastic ramp)
    d_alpha = ALPHA_SN - CTE_SUBSTRATES["Si"]
    dT_yield = (sigma_Y - sigma_crit) / (E_F_PRIME * d_alpha)
    # Hot dwell contribution alone:
    T_max = 358.15
    dL_hot_exact = whisker_velocity(
        -sigma_Y, a0, b, d_f, 0.0, T=T_max,
        D_eff=d_eff_arrhenius(T_max, 40e3, 1e-4), model="laplace", sigma_crit=sigma_crit,
    ) * 900.0
    # Add exact numerical integral over ramp-up and ramp-down when stress stays clamped at -sigma_Y
    T_min = 233.15
    t_r = 900.0
    s_grid = np.linspace(0.0, t_r, 4000)
    T_up = T_min + (T_max - T_min) * (s_grid / t_r)
    # During ramp-up, stress reaches -sigma_Y at t = sigma_Y / (E'*d_alpha*Tdot); after 0 -> -sigma_Y, stays at -sigma_Y
    sig_up = np.maximum(-sigma_Y, -E_F_PRIME * d_alpha * (T_up - T_min))
    v_up = np.array([
        whisker_velocity(sf, a0, b, d_f, 0.0, T=Ti, D_eff=d_eff_arrhenius(Ti, 40e3, 1e-4), sigma_crit=sigma_crit)
        for sf, Ti in zip(sig_up, T_up)
    ])
    # During ramp-down from -sigma_Y: stress rises linearly until +sigma_Y
    T_dn = T_max - (T_max - T_min) * (s_grid / t_r)
    sig_dn = np.minimum(sigma_Y, -sigma_Y + E_F_PRIME * d_alpha * (T_max - T_dn))
    v_dn = np.array([
        whisker_velocity(sf, a0, b, d_f, 0.0, T=Ti, D_eff=d_eff_arrhenius(Ti, 40e3, 1e-4), sigma_crit=sigma_crit)
        for sf, Ti in zip(sig_dn, T_dn)
    ])
    # For cycle 2 (starts at -sigma_Y after cold dwell? Wait: cold dwell ends at +sigma_Y, so ramp-up goes +sigma_Y -> -sigma_Y!)
    sig_up_cyc2 = np.maximum(-sigma_Y, sigma_Y - E_F_PRIME * d_alpha * (T_up - T_min))
    v_up_cyc2 = np.array([
        whisker_velocity(sf, a0, b, d_f, 0.0, T=Ti, D_eff=d_eff_arrhenius(Ti, 40e3, 1e-4), sigma_crit=sigma_crit)
        for sf, Ti in zip(sig_up_cyc2, T_up)
    ])
    dL_cyc2_exact = dL_hot_exact + float(np.trapezoid(v_up_cyc2, s_grid) + np.trapezoid(v_dn, s_grid))
    dL_cyc2_num = sim_slow["rows"][1]["dL_nm"] * 1e-9

    # 2. Fast-diffusion (full-relaxation) limit: unyielding elastic swing (sigma_Y=None)
    #    In periodic limit cycle with zero tensile relaxation and sigma_crit=0,
    #    full relaxation at T_max puts stress at 0; cooling creates +Delta_sigma tension;
    #    reheating returns to 0 (NO further compression!) => shakedown!
    #    Whereas with symmetric plastic yield at +-sigma_Y and zero relaxation on cooling,
    #    stress reaches -sigma_Y at start of hot dwell and relaxes to -sigma_crit =>
    #    dL_fast = (2 b^2 d_f / (a0^2 E_F_PRIME)) * (sigma_Y - sigma_crit) * (elastic factor)
    #    Wait: with ramp_up elastic load + rapid dwell relaxation (tau_R << t_dwell), total extruded
    #    volume equals full compressive swing: (2*sigma_Y - sigma_crit) / E_F_PRIME!
    sim_fast = simulate_thermal_cycling(
        n_cycles=5, geometry_fn=const_geom, b=12.0e-6, d_f=d_f, ell_mode="fixed_df",
        conductance_model="laplace", substrate="Si", t_ramp=900.0, t_dwell=900.0,
        Q_gb=40e3, d_eff_scale=100.0, sigma_Y=None, sigma_fric=0.0, t_ox_tau_ox=0.0,
        n_sub_seg=120,
    )
    # On cycle 1 only (before shakedown), full compressive load E'*d_alpha*(T_max - T_min) relaxes completely:
    dL_cyc1_fast_exact = (2.0 * (12.0e-6) ** 2 * d_f / (a0 * a0)) * d_alpha * (358.15 - 233.15)
    dL_cyc1_fast_num = sim_fast["rows"][0]["dL_nm"] * 1e-9

    # 3. Time-step convergence check on nominal narrowing/cracking case
    a_end = 0.25 * a0
    geom_nom = lambda n: (a0 - (a0 - a_end) * (n - 1) / 249.0, 0.9 * math.pi * (n - 1) / 249.0)
    conv_rows = []
    ref = simulate_thermal_cycling(250, geom_nom, b=12.0e-6, d_f=2.0e-6, n_sub_seg=320)
    L_ref = ref["rows"][-1]["L_um"]
    dL_max_ref = max(r["dL_nm"] for r in ref["rows"])
    for nsub in [20, 40, 80, 160, 320]:
        s = simulate_thermal_cycling(250, geom_nom, b=12.0e-6, d_f=2.0e-6, n_sub_seg=nsub)
        L_end = s["rows"][-1]["L_um"]
        dL_max = max(r["dL_nm"] for r in s["rows"])
        conv_rows.append({
            "n_sub_seg": nsub,
            "L_250_um": L_end,
            "rel_err_L250": abs(L_end - L_ref) / L_ref,
            "dL_max_nm": dL_max,
            "rel_err_dLmax": abs(dL_max - dL_max_ref) / dL_max_ref,
        })

    # 4. Non-monotonic peak-radius theorem check:
    #    f(a) = a^(-p) * (1 - a_arr/a) peaks at a* = ((p+1)/p) * a_arr
    #    Test exact numerically with constant G approximation vs exact G(a/b, 0)
    sigma_m = 12.0e6
    t_ox_tau_ox = 2.0
    a_arr = 2.0 * t_ox_tau_ox / sigma_m  # 0.3333 um
    a_grid = np.linspace(a_arr * 1.001, 2.0e-6, 2000)
    v_p2 = np.array([whisker_velocity(-sigma_m, ai, 100e-6, 2e-6, 0.0, model="laplace", sigma_crit=2.0 * t_ox_tau_ox / ai) for ai in a_grid])
    v_p1 = np.array([whisker_velocity(-sigma_m, ai, 100e-6, ai / (2.0 * math.tan(math.radians(70.0))), 0.0, model="laplace", sigma_crit=2.0 * t_ox_tau_ox / ai) for ai in a_grid])
    a_star_p2_num = float(a_grid[int(np.argmax(v_p2))])
    a_star_p1_num = float(a_grid[int(np.argmax(v_p1))])

    return {
        "slow_limit_cyc2_num_nm": dL_cyc2_num * 1e9,
        "slow_limit_cyc2_exact_nm": dL_cyc2_exact * 1e9,
        "slow_limit_rel_err": abs(dL_cyc2_num - dL_cyc2_exact) / dL_cyc2_exact,
        "fast_limit_cyc1_num_nm": dL_cyc1_fast_num * 1e9,
        "fast_limit_cyc1_exact_nm": dL_cyc1_fast_exact * 1e9,
        "fast_limit_rel_err": abs(dL_cyc1_fast_num - dL_cyc1_fast_exact) / dL_cyc1_fast_exact,
        "fast_limit_cyc5_shakedown_nm": sim_fast["rows"][4]["dL_nm"],
        "timestep_convergence": conv_rows,
        "peak_radius_theorem": {
            "a_arr_um": a_arr * 1e6,
            "a_star_p2_analytic_no_log_um": 1.5 * a_arr * 1e6,
            "a_star_p2_exact_G_um": a_star_p2_num * 1e6,
            "a_star_p1_analytic_no_log_um": 2.0 * a_arr * 1e6,
            "a_star_p1_exact_G_um": a_star_p1_num * 1e6,
        },
    }


def run_thermal_cycling_suite(out_dir: Path) -> Dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    a0 = 2.0e-6
    N_CYC = 250

    # Parametric family of cracking/narrowing trajectories (a_n, phi_n)
    def traj_const(n: int) -> Tuple[float, float]:
        return a0, 0.0

    def traj_sym_narrow(n: int) -> Tuple[float, float]:
        frac = (n - 1) / (N_CYC - 1)
        return a0 * (1.0 - 0.88 * frac), 0.0

    def traj_asym_crack_only(n: int) -> Tuple[float, float]:
        frac = (n - 1) / (N_CYC - 1)
        return a0, 0.995 * math.pi * frac

    def traj_coupled_linear(n: int) -> Tuple[float, float]:
        frac = (n - 1) / (N_CYC - 1)
        return a0 * (1.0 - 0.85 * frac), 0.98 * math.pi * frac

    def traj_coupled_accel(n: int) -> Tuple[float, float]:
        # Accelerating fatigue-like cracking (slow early, rapid late)
        frac = ((n - 1) / (N_CYC - 1)) ** 2
        return a0 * (1.0 - 0.85 * frac), 0.98 * math.pi * frac

    def traj_coupled_decel(n: int) -> Tuple[float, float]:
        # Rapid early cracking, slow late
        frac = math.sqrt((n - 1) / (N_CYC - 1))
        return a0 * (1.0 - 0.85 * frac), 0.98 * math.pi * frac

    # 1. Sparse whisker regime (b = 100 um, diffusion-limited) & Dense whisker regime (b = 12 um, ~2210/mm^2, Sarobol Fig. 1.9!)
    scenarios = {}
    for label, b_val, geom, ell_m, mdl, Q_val, dscale, sy, tox, sfric, sub, cf in [
        # --- Sparse (b = 100 um, diffusion-limited) comparing models ---
        ("sparse_const_L", 100e-6, traj_const, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_sym_fixedDf_L", 100e-6, traj_sym_narrow, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_sym_fixedDf_P", 100e-6, traj_sym_narrow, "fixed_df", "poisson", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_sym_cone_L", 100e-6, traj_sym_narrow, "cone", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_sym_sarobol16", 100e-6, traj_sym_narrow, "sarobol_16", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_sym_sarobol17", 100e-6, traj_sym_narrow, "sarobol_17", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_crackonly_L", 100e-6, traj_asym_crack_only, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_crackonly_L_cf", 100e-6, traj_asym_crack_only, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", True),
        ("sparse_coupled_lin_L", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_L_cf", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", True),
        ("sparse_coupled_lin_P", 100e-6, traj_coupled_linear, "fixed_df", "poisson", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_cone", 100e-6, traj_coupled_linear, "cone", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_acc_L", 100e-6, traj_coupled_accel, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_dec_L", 100e-6, traj_coupled_decel, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        # --- Sparse sensitivity sweeps (Q_gb, D_eff, oxide, substrate, yield) ---
        ("sparse_coupled_lin_Q35", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 35e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_Q45", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 45e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_Q55", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 55e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_D0p1", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 0.1, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_D10", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 10.0, 12e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_ox0", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 0.0, 1e6, "Si", False),
        ("sparse_coupled_lin_ox5", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 5.0, 1e6, "Si", False),
        ("sparse_coupled_lin_ox10", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 10.0, 1e6, "Si", False),
        ("sparse_coupled_lin_sy44", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 44e6, 2.0, 1e6, "Si", False),
        ("sparse_coupled_lin_Cu", 100e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Cu", False),
        # --- Dense (b = 12 um, ~2210/mm^2 matching Sarobol Fig. 1.9!) ---
        ("dense_const_L", 12e-6, traj_const, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("dense_coupled_lin_L", 12e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("dense_coupled_lin_L_cf", 12e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", True),
        ("dense_coupled_lin_P", 12e-6, traj_coupled_linear, "fixed_df", "poisson", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("dense_coupled_lin_cone", 12e-6, traj_coupled_linear, "cone", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("dense_coupled_acc_L", 12e-6, traj_coupled_accel, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("dense_coupled_dec_L", 12e-6, traj_coupled_decel, "fixed_df", "laplace", 40e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("dense_coupled_lin_Q55", 12e-6, traj_coupled_linear, "fixed_df", "laplace", 55e3, 1.0, 12e6, 2.0, 1e6, "Si", False),
        ("dense_coupled_lin_D0p1", 12e-6, traj_coupled_linear, "fixed_df", "laplace", 40e3, 0.1, 12e6, 2.0, 1e6, "Si", False),
    ]:
        res = simulate_thermal_cycling(
            N_CYC, geom, b=b_val, d_f=2.0e-6, ell_mode=ell_m, conductance_model=mdl,
            substrate=sub, Q_gb=Q_val, d_eff_scale=dscale, sigma_Y=sy,
            t_ox_tau_ox=tox, sigma_fric=sfric, friction_on_full_area=cf, n_sub_seg=80,
        )
        scenarios[label] = res

    # Compact summary table (CSV)
    table_rows = []
    for name, res in scenarios.items():
        rlist = res["rows"]
        dls = [r["dL_nm"] for r in rlist]
        idx_pk = int(np.argmax(dls))
        arrest_n = next((r["n"] for r in rlist if r["dL_nm"] == 0.0 and r["n"] > 1), None)
        table_rows.append({
            "scenario": name,
            "b_um": res["params"]["b_um"],
            "ell_mode": res["params"]["ell_mode"],
            "model": res["params"]["conductance_model"],
            "dL_1_nm": round(dls[0], 3),
            "dL_peak_nm": round(dls[idx_pk], 3),
            "n_peak": rlist[idx_pk]["n"],
            "a_peak_um": round(rlist[idx_pk]["a_um"], 3),
            "dL_100_nm": round(dls[99], 3),
            "dL_250_nm": round(dls[-1], 3),
            "L_250_um": round(rlist[-1]["L_um"], 3),
            "n_arrest": arrest_n if arrest_n is not None else ">250",
        })

    with open(out_dir / "thermal_cycling_summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(table_rows[0].keys()))
        writer.writeheader()
        writer.writerows(table_rows)

    # Verification checks
    checks = verify_cycling_limits()

    # Save compact trajectories for plotting
    plot_keys = [
        "sparse_const_L", "sparse_sym_fixedDf_L", "sparse_sym_fixedDf_P",
        "sparse_sym_cone_L", "sparse_sym_sarobol16", "sparse_sym_sarobol17",
        "sparse_crackonly_L", "sparse_crackonly_L_cf", "sparse_coupled_lin_L", "sparse_coupled_lin_L_cf",
        "sparse_coupled_lin_P",
        "sparse_coupled_lin_cone", "sparse_coupled_acc_L", "sparse_coupled_dec_L",
        "sparse_coupled_lin_Q35", "sparse_coupled_lin_Q55",
        "sparse_coupled_lin_D0p1", "sparse_coupled_lin_D10",
        "sparse_coupled_lin_ox0", "sparse_coupled_lin_ox5",
        "dense_const_L", "dense_coupled_lin_L", "dense_coupled_lin_L_cf", "dense_coupled_lin_P",
        "dense_coupled_lin_cone", "dense_coupled_acc_L", "dense_coupled_dec_L",
    ]
    out_json = {
        "verification": checks,
        "summary_table": table_rows,
        "trajectories": {
            k: {
                "n": [r["n"] for r in scenarios[k]["rows"]],
                "dL_nm": [r["dL_nm"] for r in scenarios[k]["rows"]],
                "L_um": [r["L_um"] for r in scenarios[k]["rows"]],
                "a_um": [r["a_um"] for r in scenarios[k]["rows"]],
                "phi_over_pi": [r["phi_over_pi"] for r in scenarios[k]["rows"]],
                "G": [r["G"] for r in scenarios[k]["rows"]],
            }
            for k in plot_keys
        },
    }
    with open(out_dir / "thermal_cycling_results.json", "w") as f:
        json.dump(out_json, f, indent=2)
    return out_json


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "data"
    rt = run_rt_aging_suite(out_dir)
    print("=== RT AGING: BOETTINGER (2005) VERIFICATION ===")
    print(json.dumps(rt["boettinger_checks"], indent=2))
    print("\n=== EXACT DECAY & DAWSON CHECKS ===")
    print(json.dumps(rt["decay_exact_check"], indent=2))
    print("Dawson thin-film vs full thinning ODE max rel diff:", rt["dawson_thin_film_vs_full_ode_max_diff"])
    print("\n=== RT AGING CASES ===")
    for r in rt["rt_cases"]:
        print(
            f"{r['case']:28s} | v(1e3)={r['v_1e3s_nm_s']:6.4f} nm/s | "
            f"L(1e6)={r['L_1e6s_um']:7.2f} um | L(3e7)={r['L_3e7s_um']:8.2f} um | "
            f"sig(3e7)={r['sigma_3e7s_MPa']:7.2f} MPa"
        )

    cyc = run_thermal_cycling_suite(out_dir)
    print("\n=== THERMAL CYCLING VERIFICATION ===")
    print(json.dumps(cyc["verification"], indent=2))
    print("\n=== THERMAL CYCLING SUMMARY (n=1..250, -40 to +85 C) ===")
    for r in cyc["summary_table"]:
        print(
            f"{r['scenario']:26s} | b={r['b_um']:5.1f} | dL1={r['dL_1_nm']:6.1f} | "
            f"pk={r['dL_peak_nm']:6.1f}@{r['n_peak']:3d} | dL250={r['dL_250_nm']:6.1f} | "
            f"L250={r['L_250_um']:6.2f} um | arr={r['n_arrest']}"
        )


if __name__ == "__main__":
    main()
