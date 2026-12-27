"""Shared initial-film screen and reduced operating map (solution section 5.3).

All lengths passed to the circuit are in m. A suffix _nm marks an exception.
The coarse charge grid and the fine display grid use the same labels here.
Pinhole currents do not enter the separate one-dimensional aging runs.
"""
import math

import numpy as np
from scipy.optimize import brentq

from params import HR, NM, Params, default_params
from model1d_electronic import oer_overpotential
from model1d_transient import vacancy_mobility_lambda
from model2d_pinhole import solve_pinhole_voc

T_STAR = 1000.0 * HR
VOC_THRESHOLD = 0.75
REGIME_KEY = {0: "stable_window", 1: "ohmic_limited", 2: "self_passivation",
              3: "dissolution", 4: "pinhole_shunt"}


def map_params() -> Params:
    """Illustrative Si scenario. 1e9 m^-2 = 1e5 cm^-2 is a prefactor."""
    return default_params(V_app=0.30, buried_junction=True, v_diss0=0.05 * NM / HR,
                          sigma_e0=3e-4, sigma_p_ratio=1e-2, k_pass=1e-26,
                          rho_pin0=1e9, L_pin_char=25 * NM, a_pin0=50 * NM)


def intact_voc(p):
    return p.n_id_buried * p.v_th * math.log1p(p.J_L / p.J_0_buried)


def pinhole_inputs(L, p):
    """Inputs for both open-circuit and loaded curves, evaluated at initial L.

    L_pin_char = inf selects the constant-density control. The intact
    branch has area resistance L/sigma_e0. A single ohmic pore has the
    series approximation pore + access resistance (no 2D fit).
    """
    a = p.a_pin0
    density = p.rho_pin0 * math.exp(-L / p.L_pin_char)
    resistance = (L / (math.pi * a * a) + 1.0 / (4.0 * a)) / p.kappa_el
    return a, L, density, L / p.sigma_e0, resistance, p, "ohmic_metal"


def voc_fraction(L_nm, p):
    return solve_pinhole_voc(*pinhole_inputs(L_nm * NM, p)) / intact_voc(p)


def pinhole_crossing_nm(p, threshold=VOC_THRESHOLD):
    """Brent crossing on [1,2500] nm for the decaying cases of this study.

    A returned None is not an absence test for arbitrary inputs. For the
    constant control use the independent maximum in review_checks.py.
    """
    def excess(x):
        return voc_fraction(x, p) - threshold
    if excess(1.0) * excess(2500.0) > 0.0:
        return None
    return brentq(excess, 1.0, 2500.0, xtol=1e-10)


def map_metadata(p, threshold=VOC_THRESHOLD):
    return {
        "t_star_h": T_STAR / HR,
        "E_RHE_V": 1.23 + p.V_app,
        "J_L_A_m2": p.J_L, "J_0_buried_A_m2": p.J_0_buried,
        "n_id_buried": p.n_id_buried, "temperature_K": p.T,
        "sigma_e0_S_m": p.sigma_e0, "sigma_p_ratio": p.sigma_p_ratio,
        "v_diss_nm_h": p.v_diss0 * HR / NM, "kappa_el_S_m": p.kappa_el,
        "rho_pin0_m2": p.rho_pin0, "rho_pin0_cm2": p.rho_pin0 / 1e4,
        "rho_pin_law": "rho_pin0 * exp(-L0/L_pin_char), initial film only",
        "L_pin_char_nm": p.L_pin_char / NM,
        "pinhole_status": "assumed prefactor, radius, exponential decay length and cutoff",
        "a_pin_nm": p.a_pin0 / NM,
        "pinhole_mode": "ohmic_metal, R_pin = (L0/(pi*a^2)+1/(4*a))/kappa_el",
        "R_ox_intact": "L0/sigma_e0", "V_oc_intact_V": intact_voc(p),
        "V_oc_threshold_fraction": threshold,
        "V_oc_threshold_V": threshold * intact_voc(p),
        "shunt_rule": "V_oc / V_oc_intact < V_oc_threshold_fraction",
        "L_pin_crossing_nm": pinhole_crossing_nm(p, threshold),
        "front_mobility": "b/b0 = 1 - c/c_max (assumed)",
        "nu": p.N_d0 / p.c_max,
    }


def coupled_t_p50(K, lp_50, v_diss):
    """Time to a fixed target in dl_p/dt=K/l_p-v_diss, starting at zero."""
    if lp_50 <= 0.0:
        return 0.0
    if K <= 0.0:
        return math.inf
    if v_diss <= 0.0:
        return lp_50 * lp_50 / (2.0 * K)
    x = v_diss * lp_50 / K
    if x >= 1.0:
        return math.inf
    return (lp_50 / v_diss) * (-1.0 - math.log1p(-x) / x)


def coupled_K_crit(lp_50, v_diss, time_limit):
    """Invert coupled_t_p50 in x = v_diss*lp_50/K in [0,1)."""
    if lp_50 <= 0.0:
        return 0.0
    if v_diss <= 0.0:
        return lp_50 * lp_50 / (2.0 * time_limit)
    rhs = v_diss * time_limit / lp_50

    def residual(x):
        return -1.0 - math.log1p(-x) / x - rhs if x else -rhs

    if residual(1.0 - 1e-13) <= 0.0:
        return v_diss * lp_50  # critical K within ~1e-13 of v*lp_50
    x = brentq(residual, 0.0, 1.0 - 1e-13, xtol=1e-14)
    return v_diss * lp_50 / x


def front_parameters(p):
    """Map voltage budget uses the 0.5*J_L catalyst overpotential."""
    dv = intact_voc(p) + p.V_app - oer_overpotential(0.5 * p.J_L, p)
    lam = vacancy_mobility_lambda(p.N_d0 / p.c_max)
    return {
        "dV_av_V": dv, "Pe_av": dv / p.v_th, "lambda_nu": lam,
        "K_per_D": lam * (1.0 + dv / p.v_th),
        "L_diss_nm": p.v_diss0 * T_STAR / NM,
        "L_ohm_nm": p.sigma_e0 * dv / (0.5 * p.J_L) / NM,
    }


def target_depth(L, p, front):
    inv_diff = 1.0 / (p.sigma_e0 * p.sigma_p_ratio) - 1.0 / p.sigma_e0
    return (front["dV_av_V"] / (0.5 * p.J_L) - L / p.sigma_e0) / inv_diff


def critical_D(L_nm, p, front, v_diss, time_limit=T_STAR):
    """Diffusivity for the model's fixed initial-thickness current target."""
    L = L_nm * NM
    lp = target_depth(L, p, front)
    if lp <= 0.0 or lp > L:
        return math.nan  # already ohmic or target deeper than initial film
    return coupled_K_crit(lp, v_diss, time_limit) / front["K_per_D"]


def reduced_map(L_nm, D_ion, p, threshold=VOC_THRESHOLD):
    """Apply the same ordered tests on either grid. Ignore pinholes in Q."""
    front = front_parameters(p)
    ratios = np.array([voc_fraction(x, p) for x in L_nm])
    reg = np.zeros((len(D_ion), len(L_nm)), dtype=int)
    for j, x in enumerate(L_nm):
        if x >= front["L_ohm_nm"]:
            reg[:, j] = 1
        elif ratios[j] < threshold:
            reg[:, j] = 4
        else:
            L = x * NM
            t_diss = L / p.v_diss0 if p.v_diss0 > 0 else math.inf
            lp = target_depth(L, p, front)
            for i, D in enumerate(D_ion):
                t_p = (coupled_t_p50(front["K_per_D"] * D, lp, p.v_diss0)
                       if lp <= L else math.inf)
                if t_p <= min(T_STAR, t_diss):
                    reg[i, j] = 2
                elif t_diss <= T_STAR:
                    reg[i, j] = 3
    counts = {k: int(np.count_nonzero(reg == k)) for k in REGIME_KEY}
    return reg, counts, ratios
