"""Shared 4-regime intact-film operating map (solution section 5.3).

All lengths passed to physical formulas are in m. A suffix _nm marks an exception.
The coarse charge grid and the fine display grid use the same intact-film rules.

The earlier pinhole-shunt regime for the buried n-p+ junction was withdrawn:
a pore through the oxide alone terminates on the p+ emitter and sits in parallel
with the oxide/catalyst rather than the buried n-p+ junction, so it does not
lower V_oc as previously modeled. Localized pitting and undercutting at pores
are outside this 1D intact-film classifier.
"""
import math

import numpy as np
from scipy.optimize import brentq

from params import HR, NM, Params, default_params
from model1d_electronic import oer_overpotential
from model1d_transient import constant_mobility_lambda, vacancy_mobility_lambda

T_STAR = 1000.0 * HR
REGIME_KEY = {
    0: "stable_window",
    1: "ohmic_limited",
    2: "self_passivation",
    3: "dissolution",
}


def map_params() -> Params:
    """Illustrative intact-film buried n-p+-Si operating scenario."""
    return default_params(
        V_app=0.30,
        buried_junction=True,
        v_diss0=0.05 * NM / HR,
        sigma_e0=3e-4,
        sigma_p_ratio=1e-2,
        k_pass=1e-26,
    )


def intact_voc(p: Params) -> float:
    return p.n_id_buried * p.v_th * math.log1p(p.J_L / p.J_0_buried)


def front_parameters(p: Params, mobility: str = "vacancy") -> dict:
    """Map voltage budget uses the 0.5*J_L catalyst overpotential."""
    dv = intact_voc(p) + p.V_app - oer_overpotential(0.5 * p.J_L, p)
    nu = p.N_d0 / p.c_max
    if mobility == "vacancy":
        lam = vacancy_mobility_lambda(nu)
    elif mobility == "constant":
        lam = constant_mobility_lambda(nu)
    else:
        raise ValueError(f"Unknown mobility model: {mobility}")
    sigma_p = p.sigma_e0 * p.sigma_p_ratio
    return {
        "mobility_model": mobility,
        "dV_av_V": dv,
        "Pe_av": dv / p.v_th,
        "lambda_nu": lam,
        "K_per_D": lam * (1.0 + dv / p.v_th),
        "L_pass_min_nm": sigma_p * dv / (0.5 * p.J_L) / NM,
        "L_diss_nm": p.v_diss0 * T_STAR / NM,
        "L_ohm_nm": p.sigma_e0 * dv / (0.5 * p.J_L) / NM,
    }


def map_metadata(p: Params) -> dict:
    front = front_parameters(p, mobility="vacancy")
    return {
        "t_star_h": T_STAR / HR,
        "E_RHE_V": 1.23 + p.V_app,
        "J_L_A_m2": p.J_L,
        "J_0_buried_A_m2": p.J_0_buried,
        "n_id_buried": p.n_id_buried,
        "temperature_K": p.T,
        "sigma_e0_S_m": p.sigma_e0,
        "sigma_p_ratio": p.sigma_p_ratio,
        "v_diss_nm_h": p.v_diss0 * HR / NM,
        "V_oc_intact_V": intact_voc(p),
        "L_pass_min_nm": front["L_pass_min_nm"],
        "L_diss_nm": front["L_diss_nm"],
        "L_ohm_nm": front["L_ohm_nm"],
        "front_mobility": "b/b0 = 1 - c/c_max (assumed)",
        "nu": p.N_d0 / p.c_max,
        "pinhole_shunt_status": (
            "Withdrawn for buried n-p+ junction: an oxide-only pore reaches the "
            "p+ emitter in parallel with the oxide rather than the junction and "
            "does not lower V_oc as previously modeled."
        ),
        "scope": "Intact-film (1D) reduced operating map; excludes 2D pinhole pitting and undercutting.",
    }


def coupled_t_p50(K: float, lp_50: float, v_diss: float) -> float:
    """Time to a fixed target in dl_p/dt = K/l_p - v_diss, starting at zero."""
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


def coupled_K_crit(lp_50: float, v_diss: float, time_limit: float) -> float:
    """Invert coupled_t_p50 in x = v_diss*lp_50/K in [0, 1)."""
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


def target_depth(L: float, p: Params, front: dict) -> float:
    inv_diff = 1.0 / (p.sigma_e0 * p.sigma_p_ratio) - 1.0 / p.sigma_e0
    return (front["dV_av_V"] / (0.5 * p.J_L) - L / p.sigma_e0) / inv_diff


def critical_D(L_nm: float, p: Params, front: dict,
               v_diss: float, time_limit: float = T_STAR) -> float:
    """Diffusivity for the model's fixed initial-thickness current target."""
    L = L_nm * NM
    lp = target_depth(L, p, front)
    if lp <= 0.0 or lp > L:
        return math.nan  # already ohmic or target deeper than initial film
    return coupled_K_crit(lp, v_diss, time_limit) / front["K_per_D"]


def critical_D_moving_target(L_nm: float, p: Params, front: dict,
                             v_diss: float, time_limit: float = T_STAR) -> float:
    """Error-separation comparator tracking shrinking L(t) = L_0 - v_diss * t.

    Requires l_p(t) to reach l_p,50(t) = l_p,50(0) + alpha_s * v_diss * t before
    min(time_limit, (L_0 - L_pass_min) / v_diss), where alpha_s = sigma_p / (sigma_e0 - sigma_p).
    Quantifies the fixed-target approximation error near L_pass_min and at thick films.
    """
    L0 = L_nm * NM
    L_pmin = front["L_pass_min_nm"] * NM
    L_ohm = front["L_ohm_nm"] * NM
    if L0 <= L_pmin or L0 >= L_ohm:
        return math.nan
    if v_diss <= 0.0:
        return critical_D(L_nm, p, front, 0.0, time_limit)
    alpha_s = p.sigma_p_ratio / (1.0 - p.sigma_p_ratio)
    t_max = min(time_limit, (L0 - L_pmin) / v_diss)
    lp0 = target_depth(L0, p, front)
    lp_end = lp0 + alpha_s * v_diss * t_max

    def max_excess(K: float) -> float:
        l_tan = K / ((1.0 + alpha_s) * v_diss)
        t_tan = coupled_t_p50(K, l_tan, v_diss)
        if t_tan <= t_max:
            return l_tan - (lp0 + alpha_s * v_diss * t_tan)
        l_end = brentq(
            lambda l: coupled_t_p50(K, l, v_diss) - t_max,
            1e-18, l_tan, xtol=1e-18, rtol=1e-13,
        )
        return l_end - lp_end

    lo = 1e-4 * v_diss * lp0
    hi = 100.0 * v_diss * lp0
    while max_excess(lo) > 0.0:
        lo *= 0.2
    while max_excess(hi) < 0.0:
        hi *= 5.0
    K_crit = brentq(max_excess, lo, hi, xtol=1e-35, rtol=1e-13)
    return K_crit / front["K_per_D"]


def reduced_map(L_nm, D_ion, p: Params, mobility: str = "vacancy"):
    """Apply the ordered intact-film tests on either grid (no pinhole shunt)."""
    front = front_parameters(p, mobility=mobility)
    reg = np.zeros((len(D_ion), len(L_nm)), dtype=int)
    for j, x in enumerate(L_nm):
        if x >= front["L_ohm_nm"]:
            reg[:, j] = 1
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
    return reg, counts
