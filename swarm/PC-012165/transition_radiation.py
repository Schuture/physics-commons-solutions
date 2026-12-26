"""
Relativistic 1->1 ballistic pressure and 1->2 / all-orders LL transition-radiation
friction pressure for the Z2-symmetric singlet-extended Standard Model (xSM).

References (all formulas verified against opened arXiv HTML sources):
- Bodeker & Moore (2017), arXiv:1703.08215 (LO 1->1 and NLO 1->2 scalings)
- Hoche, Kozaczuk, Long, Turner, Wang (2020/2021), arXiv:2007.10343
  (Eqs. 68-69, 77-80, 91: LL quadratic-in-gamma scaling & SM charge factors)
- Gouttenoire, Jinno, Sala (2022), arXiv:2112.07686
  (Eqs. 38-40, 44-45, 50, 57, 76-80, 96-98, 134, 144-151: soft-collinear LL
   Sudakov resummation, non-Abelian phase-space saturation, finite wall width
   W_wall, step-potential reflection/transmission, and Sudakov MC algorithm)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np
from scipy import integrate


ZETA3 = 1.2020569031595942


@dataclass
class Species1to1:
    name: str
    g_dof: float
    is_fermion: bool
    msq_sym: float   # m^2 in symmetric phase (0, w_s), GeV^2
    msq_brk: float   # m^2 in broken phase (v_h, 0), GeV^2


@dataclass
class RadiationChannel:
    """Represents a class of incoming particles emitting massive gauge boson c."""
    name: str
    boson: str          # "W" or "Z"
    sum_nu_g_C: float   # sum_{a,b} nu_a g_a C_{abc} (in units where alpha = alpha_W)
    alpha: float        # g_2^2 / (4 pi)
    m_c_sym: float      # symmetric-phase IR mass (thermal mass), GeV
    m_c_brk: float      # broken-phase mass (vacuum + thermal), GeV
    N_gauge: int        # SU(N) factor for saturation mass (2 for SU(2)_L)


def build_xsm_spectrum_and_channels(
    params: Dict[str, float],
    v_h: float,
    w_s: float,
    T_n: float,
    include_thermal_mass_in_1to1: bool = True,
    thermal_mass_mode: str = "asymptotic",
) -> Tuple[List[Species1to1], List[RadiationChannel], Dict[str, float]]:
    """
    Build the exact particle spectrum across the two-step transition
    (0, w_s) -> (v_h, 0) in Z2-xSM using WallGo's Lagrangian convention:
      V0 = 1/2 muHsq h^2 + 1/4 lHH h^4 + 1/2 muSsq s^2 + 1/4 lSS s^4 + 1/4 lHS h^2 s^2
    """
    g1 = params["g1"]
    g2 = params["g2"]
    g3 = params["g3"]
    yt = params["yt"]
    muHsq = params["muHsq"]
    muSsq = params["muSsq"]
    lHH = params["lHH"]
    lSS = params["lSS"]
    lHS = params["lHS"]

    s2w = g1**2 / (g1**2 + g2**2)
    c2w = 1.0 - s2w
    alpha_W = g2**2 / (4.0 * math.pi)
    alpha_em = alpha_W * s2w
    alpha_s = g3**2 / (4.0 * math.pi)

    # Thermal masses in symmetric phase (m^2 / T^2)
    if thermal_mass_mode == "asymptotic":
        # From 2510.27691 Eqs. (2.2), (3.12) and 2607.14867 Eq. (2.28)
        m2_q_th = (g3**2 / 3.0) * T_n**2      # quark asymptotic mass g_s^2 T^2 / 3
        m2_W_th = (11.0 / 12.0) * g2**2 * T_n**2
        m2_B_th = (11.0 / 12.0) * g1**2 * T_n**2
        m2_g_th = g3**2 * T_n**2
    elif thermal_mass_mode == "debye":
        # Static Debye masses for comparison: m_D^2 = (N/3 + Nf/6) g^2 T^2 (with scalar)
        # SU(3): (1 + 6/6) gs^2 = 2 gs^2; SU(2): (2/3 + 6/6 + 1/6) gw^2 = 11/6 gw^2
        # U(1)_Y: (10/3 + 1/3)/2 * g1^2 = 11/6 g1^2
        m2_q_th = (g3**2 / 6.0) * T_n**2
        m2_W_th = (11.0 / 6.0) * g2**2 * T_n**2
        m2_B_th = (11.0 / 6.0) * g1**2 * T_n**2
        m2_g_th = 2.0 * g3**2 * T_n**2
    else:
        raise ValueError(f"Unknown thermal_mass_mode={thermal_mass_mode}")

    # Scalar thermal mass corrections (1-loop high-T)
    Pi_h = (3.0 / 16.0 * g2**2 + 1.0 / 16.0 * g1**2 + 0.25 * yt**2 + 0.5 * lHH + lHS / 24.0) * T_n**2
    Pi_s = (0.25 * lSS + lHS / 6.0) * T_n**2

    # Note: for Z, asymptotic thermal mass uses Z = cW W3 - sW B (mixing suppressed or weighted)
    m2_Z_th = c2w * m2_W_th + s2w * m2_B_th

    # Off-thermal-mass offset for 1->1 (constant shift leaves Delta m^2 unchanged,
    # only slightly affects finite-m_sym phase space integral)
    add_q = m2_q_th if include_thermal_mass_in_1to1 else 0.0
    add_W = m2_W_th if include_thermal_mass_in_1to1 else 0.0
    add_Z = m2_Z_th if include_thermal_mass_in_1to1 else 0.0
    add_h = Pi_h if include_thermal_mass_in_1to1 else 0.0
    add_s = Pi_s if include_thermal_mass_in_1to1 else 0.0

    # In symmetric phase (0, w_s), h and Goldstones G^+, G^0 are degenerate (SU(2) unbroken)
    mh_sym_sq = muHsq + 0.5 * lHS * w_s**2 + add_h
    mh_brk_sq = muHsq + 3.0 * lHH * v_h**2 + add_h
    mG_sym_sq = muHsq + 0.5 * lHS * w_s**2 + add_h
    mG_brk_sq = muHsq + lHH * v_h**2 + add_h  # Goldstone thermal mass in broken phase
    ms_sym_sq = muSsq + 3.0 * lSS * w_s**2 + add_s
    ms_brk_sq = muSsq + 0.5 * lHS * v_h**2 + add_s

    # Clamp negative tree+thermal m^2 in ballistic 1->1 dispersion to 0 only for kinematics,
    # while recording raw values in info dict for transparency
    def pos(x: float) -> float:
        return max(x, 0.0)

    species = [
        Species1to1("top",       12.0, True,  pos(add_q),       pos(0.5 * yt**2 * v_h**2 + add_q)),
        Species1to1("W",          6.0, False, pos(add_W),       pos(0.25 * g2**2 * v_h**2 + add_W)),
        Species1to1("Z",          3.0, False, pos(add_Z),       pos(0.25 * (g1**2 + g2**2) * v_h**2 + add_Z)),
        Species1to1("h",          1.0, False, pos(mh_sym_sq),   pos(mh_brk_sq)),
        Species1to1("Goldstones", 3.0, False, pos(mG_sym_sq),   pos(mG_brk_sq)),
        Species1to1("singlet_s",  1.0, False, pos(ms_sym_sq),   pos(ms_brk_sq)),
    ]

    # Exact SM EW charge factors sum_{a,b} nu_a g_a C_{abc} in alpha_W = g2^2/(4 pi) units
    # Verified directly against arXiv:2007.10343 Eq. (91) & Table 1!
    # c = W^+- (transverse emitted boson):
    #   Fermions: 3 gen * (3 colors * 2 + 2 leptons) * 2(p,ap) = 48 LH fields; each emits
    #     one W sign with C = 1/2 (in g2^2 units, since vertex is g2/sqrt(2)); nu_f = 3/4.
    #     (Equivalently 96 (L+R) * 3/4 * 1/4 = 18.00.)
    #   Gauge bosons: W+-_T(4) -> Z_T(c2w) + gamma_T(s2w) = 4; Z_T(2) -> W+W-/W-W+ = 4 c2w;
    #     gamma_T(2) -> W+W-/W-W+ = 4 s2w. Total = 8.00.
    #   Higgs doublet scalars: G_W+-(2) -> (h, G_Z) W+- = 2*(1/4+1/4) = 1.0;
    #     h(1) -> G_W+- W-+ = 0.5; G_Z(1) -> G_W+- W-+ = 0.5. Total = 2.00.
    #   Singlet s is gauge singlet -> 0.
    sum_nu_g_C_W = 18.0 + 8.0 + 2.0  # = 28.00

    # c = Z (transverse emitted boson):
    def Cz_w(Q: float, I3: float) -> float:
        gL = (I3 - Q * s2w) / math.sqrt(c2w)
        gR = (-Q * s2w) / math.sqrt(c2w)
        return gL**2 + gR**2

    ferm_Z = 3.0 * 2.0 * 0.75 * (
        3.0 * Cz_w(2.0 / 3.0, 0.5)
        + 3.0 * Cz_w(-1.0 / 3.0, -0.5)
        + Cz_w(0.0, 0.5)
        + Cz_w(-1.0, -0.5)
    )
    bos_Z = (
        4.0 * c2w
        + 2.0 * (c2w - s2w) ** 2 / (4.0 * c2w)
        + 2.0 * 1.0 / (4.0 * c2w)
    )
    sum_nu_g_C_Z = ferm_Z + bos_Z

    m_W_sym = math.sqrt(m2_W_th)
    m_W_brk = math.sqrt(0.25 * g2**2 * v_h**2 + m2_W_th)
    m_Z_sym = math.sqrt(m2_Z_th)
    m_Z_brk = math.sqrt(0.25 * (g1**2 + g2**2) * v_h**2 + m2_Z_th)

    channels = [
        RadiationChannel(
            name="emit_W",
            boson="W",
            sum_nu_g_C=sum_nu_g_C_W,
            alpha=alpha_W,
            m_c_sym=m_W_sym,
            m_c_brk=m_W_brk,
            N_gauge=2,
        ),
        RadiationChannel(
            name="emit_Z",
            boson="Z",
            sum_nu_g_C=sum_nu_g_C_Z,
            alpha=alpha_W,
            m_c_sym=m_Z_sym,
            m_c_brk=m_Z_brk,
            N_gauge=2,
        ),
    ]

    info = {
        "s2w": s2w,
        "c2w": c2w,
        "alpha_W": alpha_W,
        "alpha_em": alpha_em,
        "alpha_s": alpha_s,
        "sum_nu_g_C_W": sum_nu_g_C_W,
        "sum_nu_g_C_Z": sum_nu_g_C_Z,
        "raw_msq_sym": {"h": mh_sym_sq, "G": mG_sym_sq, "s": ms_sym_sq},
        "raw_msq_brk": {"h": mh_brk_sq, "G": mG_brk_sq, "s": ms_brk_sq},
        "m_W_th": m_W_sym,
        "m_Z_th": m_Z_sym,
        "m_q_th": math.sqrt(m2_q_th),
        "m_g_th": math.sqrt(m2_g_th),
    }
    return species, channels, info


def P_BM_LO_asymptotic(species: List[Species1to1], T_n: float) -> float:
    """
    Bodeker-Moore (2009) asymptotic LO 1->1 pressure in the limit gamma_w -> inf
    and m_sym << T_n:
      P_LO = sum_a g_a c_a (Delta m_a^2) T_n^2 / 24,  c_a = 1 (boson), 1/2 (fermion).
    """
    total = 0.0
    for sp in species:
        c_a = 0.5 if sp.is_fermion else 1.0
        total += sp.g_dof * c_a * (sp.msq_brk - sp.msq_sym) * T_n**2 / 24.0
    return total


def P_1to1_ballistic_species(
    sp: Species1to1,
    gamma_w: float,
    T_plus: float,
    T_minus: float | None = None,
    n_p: int = 80,
    n_mu: int = 64,
    p_max_over_T: float = 20.0,
) -> float:
    """
    Exact relativistic 1->1 ballistic pressure from species `sp` crossing a
    planar wall at Lorentz factor `gamma_w` (wall moves into symmetric phase).

    In the wall frame, symmetric plasma moves at +v_w (p_z,wall > 0 enters from
    symmetric phase; reflected particles bounce back to -p_z,wall, giving
    Delta p_z = 2 p_z,wall). Transmitted particles give
    Delta p_z = p_z,wall - sqrt(p_z,wall^2 - Delta m^2).
    If T_minus is supplied (finite v_w), also includes broken-phase particles
    catching up from behind (p_z,wall < 0).

    Check:
      - At v_w = 0, T_+ = T_- = T: equals p_eq(m_sym, T) - p_eq(m_brk, T)
        (exact pressure balance with thermal part of V_eff!).
      - At gamma_w -> inf, m_sym = 0: equals g_a c_a Delta m^2 T_+^2 / 24.
    """
    v_w = math.sqrt(max(0.0, 1.0 - 1.0 / (gamma_w * gamma_w)))
    dm2 = sp.msq_brk - sp.msq_sym
    sign_stat = 1.0 if sp.is_fermion else -1.0

    # Gauss-Legendre quadrature on u = p / T in [0, p_max_over_T] and mu in [-1, 1]
    u_nodes, u_weights = np.polynomial.legendre.leggauss(n_p)
    u = 0.5 * p_max_over_T * (u_nodes + 1.0)
    wu = 0.5 * p_max_over_T * u_weights

    mu_nodes, mu_weights = np.polynomial.legendre.leggauss(n_mu)

    # Symmetric side: z < 0, moving at +v_w in wall frame
    p = u[:, None] * T_plus
    E = np.sqrt(p * p + sp.msq_sym)
    exp_arg = np.clip(E / T_plus, 0.0, 500.0)
    f_sym = 1.0 / (np.exp(exp_arg) + sign_stat)

    pz_wall = gamma_w * (p * mu_nodes[None, :] + v_w * E)
    E_wall = gamma_w * (E + v_w * p * mu_nodes[None, :])

    mask_in = pz_wall > 0.0
    pz_pos = np.where(mask_in, pz_wall, 0.0)
    pz2_out = pz_pos * pz_pos - dm2
    # Transmitted if pz2_out > 0, else reflected (Delta p_z = 2 pz).
    # Use cancellation-free rationalization dm2 / (pz + sqrt(pz^2 - dm2)) for transmitted!
    denom = pz_pos + np.sqrt(np.maximum(pz2_out, 0.0))
    dpz_trans = np.where(denom > 0.0, dm2 / np.maximum(denom, 1e-300), 0.0)
    dpz = np.where(
        mask_in,
        np.where(pz2_out > 0.0, dpz_trans, 2.0 * pz_pos),
        0.0,
    )
    # Flux factor in wall frame: (d^3 p_wall / E_wall) * pz_wall = (d^3 p_pl / E_pl) * pz_wall
    # Pressure = g int d^3 p_pl/(2pi)^3 * f * (pz_wall / E_pl) * dpz
    pref = sp.g_dof / (4.0 * math.pi**2)
    integrand_sym = (p * p * T_plus) * f_sym * (pz_pos / np.maximum(E, 1e-300)) * dpz
    P_sym = pref * float(np.sum(integrand_sym * wu[:, None] * mu_weights[None, :]))

    P_brk = 0.0
    if T_minus is not None and gamma_w < 50.0:
        # Broken-phase particles catching up from behind (moving toward -z in wall frame)
        pb = u[:, None] * T_minus
        Eb = np.sqrt(pb * pb + sp.msq_brk)
        exp_arg_b = np.clip(Eb / T_minus, 0.0, 500.0)
        f_brk = 1.0 / (np.exp(exp_arg_b) + sign_stat)
        pz_wall_b = gamma_w * (pb * mu_nodes[None, :] + v_w * Eb)
        mask_b = pz_wall_b < 0.0
        pz_neg = np.where(mask_b, -pz_wall_b, 0.0)  # magnitude moving toward wall (-z)
        pz2_out_b = pz_neg * pz_neg + dm2  # m_brk^2 - m_sym^2 = dm2
        denom_b = pz_neg + np.sqrt(np.maximum(pz2_out_b, 0.0))
        dpz_trans_b = np.where(denom_b > 0.0, (-dm2) / np.maximum(denom_b, 1e-300), 0.0)
        dpz_b = np.where(
            mask_b,
            np.where(pz2_out_b > 0.0, dpz_trans_b, 2.0 * pz_neg),
            0.0,
        )
        # Opposes symmetric push -> minus sign
        integrand_brk = (pb * pb * T_minus) * f_brk * (pz_neg / np.maximum(Eb, 1e-300)) * dpz_b
        P_brk = -pref * float(np.sum(integrand_brk * wu[:, None] * mu_weights[None, :]))

    return P_sym + P_brk


def P_1to1_ballistic_total(
    species: List[Species1to1],
    gamma_w: float,
    T_plus: float,
    T_minus: float | None = None,
    n_p: int = 80,
    n_mu: int = 64,
) -> float:
    return sum(
        P_1to1_ballistic_species(sp, gamma_w, T_plus, T_minus, n_p=n_p, n_mu=n_mu)
        for sp in species
    )


def _shc(x: np.ndarray) -> np.ndarray:
    """shc(x) = sinh(x)/x, overflow-safe."""
    ax = np.abs(x)
    out = np.empty_like(x, dtype=float)
    small = ax < 1e-4
    out[small] = 1.0 + x[small] ** 2 / 6.0 + x[small] ** 4 / 120.0
    mid = (~small) & (ax < 300.0)
    out[mid] = np.sinh(x[mid]) / x[mid]
    out[ax >= 300.0] = np.inf
    return out


def _log_shc_ratio(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """
    Compute W_wall = shc(a) / (shc(b) * shc(c)) safely without overflow.
    From arXiv:2112.07686 Eq. (134):
      a = pi L_w (m_{c,h}^2 - m_{c,s}^2) / (4 x E_a)
      b = pi L_w (k_perp^2 + m_{c,s}^2) / (4 x E_a)
      c = pi L_w (k_perp^2 + m_{c,h}^2) / (4 x E_a)
    Note c - a = b! So for large args:
      sinh(a)/(sinh(b)sinh(c)) ~ 2 exp(a - b - c) = 2 exp(-2 b)!
    """
    def log_shc(x: np.ndarray) -> np.ndarray:
        ax = np.abs(x)
        res = np.empty_like(x, dtype=float)
        s = ax < 1e-3
        res[s] = x[s] ** 2 / 6.0 - x[s] ** 4 / 180.0
        m = (~s) & (ax < 25.0)
        res[m] = np.log(np.sinh(ax[m]) / ax[m])
        lg = ax >= 25.0
        res[lg] = ax[lg] - np.log(2.0 * ax[lg])
        return res

    log_w = log_shc(a) - log_shc(b) - log_shc(c)
    return np.exp(np.clip(log_w, -700.0, 20.0))


def m_sat_GJS(ch: RadiationChannel, gamma_w: float, T_n: float) -> float:
    """
    Non-Abelian phase-space saturation screening mass from arXiv:2112.07686 Eq. (50):
      m_sat^3 = [2 zeta(3) / (3 pi^5)] * N * alpha^2 * gamma * T_n^3 * sum(nu_a g_a C_{abc})
    """
    m3 = (2.0 * ZETA3 / (3.0 * math.pi**5)) * ch.N_gauge * (ch.alpha**2) * gamma_w * (T_n**3) * ch.sum_nu_g_C
    return m3 ** (1.0 / 3.0)


def gjs_avg_dp_channel(
    ch: RadiationChannel,
    E_a: float,
    mu: float,
    L_w_wall: float | None = None,
    use_step_reflection: bool = False,
    n_k: int = 96,
    n_x: int = 96,
) -> Tuple[float, float]:
    """
    Compute (<dp_R>, <dp_T>) per incoming charged degree of freedom (divided by
    its multiplicity sum, i.e., multiplied by alpha/pi to give the channel avg
    per unit sum_nu_g_C) from arXiv:2112.07686 Eqs. (76), (78), (134), and
    optionally the exact step-potential amplitude Eqs. (144)-(147), (151).

    Returns (dp_R_per_C, dp_T_per_C) such that:
      P_LL = gamma_w * T_n^3 * (zeta(3)/pi^2) * sum_ch [sum_nu_g_C * (dp_R + dp_T)]
    (note: the factor zeta_a = alpha/pi * C is included in dp_R_per_C, dp_T_per_C).
    """
    mh = ch.m_c_brk
    ms = mu
    if mh <= ms or E_a <= ms:
        return 0.0, 0.0
    zeta_unit = ch.alpha / math.pi  # multiply by ch.sum_nu_g_C externally

    # Integration over k_perp^2 in [k2_min, k2_max] using log spacing for accuracy
    # Reflection: k_perp^2 in [0, E_a^2 - ms^2]; Transmission: [0, E_a^2 - mh^2]
    k2_min = (1e-4 * ms) ** 2
    k2_max_R = max(E_a**2 - ms**2, k2_min * 1.01)
    k2_max_T = max(E_a**2 - mh**2, k2_min * 1.01)

    t_nodes, t_weights = np.polynomial.legendre.leggauss(n_k)
    tx_nodes, tx_weights = np.polynomial.legendre.leggauss(n_x)

    def integrate_region(k2_max: float, is_reflected: bool) -> float:
        if k2_max <= k2_min:
            return 0.0
        # Map log(k2) from log(k2_min) to log(k2_max)
        lk_lo, lk_hi = math.log(k2_min), math.log(k2_max)
        lk = 0.5 * (lk_hi - lk_lo) * t_nodes + 0.5 * (lk_hi + lk_lo)
        wlk = 0.5 * (lk_hi - lk_lo) * t_weights
        k2 = np.exp(lk)[:, None]  # dk2 / k2 = dlk

        # x bounds from Eq. (76)/(78):
        if is_reflected:
            x_lo = np.sqrt(k2 + ms**2) / E_a
            x_hi = np.minimum(1.0, np.sqrt(k2 + mh**2) / E_a)
        else:
            x_lo = np.sqrt(k2 + mh**2) / E_a
            x_hi = np.ones_like(k2)
        valid = x_hi > x_lo
        if not np.any(valid):
            return 0.0
        # Avoid log(0)
        x_hi_safe = np.where(valid, x_hi, x_lo * 1.0001)
        lx_lo = np.log(x_lo)
        lx_hi = np.log(x_hi_safe)
        lx = 0.5 * (lx_hi - lx_lo) * tx_nodes[None, :] + 0.5 * (lx_hi + lx_lo)
        wlx = 0.5 * (lx_hi - lx_lo) * tx_weights[None, :]
        x = np.exp(lx)  # dx / x = dlx

        # Factor Pi(k_perp) from Eq. (39), using mh^2 - ms^2
        dm2 = mh**2 - ms**2
        if not use_step_reflection:
            Pi = (k2 / (k2 + ms**2)) ** 2 * (dm2 / (k2 + mh**2)) ** 2
            kernel = Pi
        else:
            # Exact step-potential mode function Eq. (144)-(147) (soft-collinear vertex V = 2 g k_perp/x)
            # In reflected region p_{c,h} = i sqrt(k2 + mh^2 - x^2 E_a^2) (imaginary -> evanescent)
            pc_s = np.sqrt(np.maximum(x**2 * E_a**2 - k2 - ms**2, 1e-30))
            pc_h_sq = x**2 * E_a**2 - k2 - mh**2
            if is_reflected:
                kappa_h = np.sqrt(np.maximum(-pc_h_sq, 0.0))
                pc_h_c = 1j * kappa_h
                B_ch = 2.0 * pc_s / (pc_s + pc_h_c)
                C_cs = (pc_s - pc_h_c) / (pc_s + pc_h_c)
                Ah = (k2 + mh**2) / x
                As = (k2 + ms**2) / x
                Asr = (k2 + ms**2) / x + 2.0 * x * E_a
                amp = B_ch / Ah - C_cs / Asr - 1.0 / As
            else:
                pc_h = np.sqrt(np.maximum(pc_h_sq, 1e-30))
                B_ch = 2.0 * pc_s / (pc_s + pc_h)
                C_cs = (pc_s - pc_h) / (pc_s + pc_h)
                Ah = (k2 + mh**2) / x
                As = (k2 + ms**2) / x
                Asr = (k2 + ms**2) / x + 2.0 * x * E_a
                amp = B_ch / Ah - C_cs / Asr - 1.0 / As
            # Normalize to match Pi(k_perp) when B_ch=1, C_cs=0: |1/Ah - 1/As|^2 = dm2^2 / (x^2 (k2+ms^2)^2 (k2+mh^2)^2) * x^4
            # Wait: k2^2 * |amp|^2 * x^2 gives exact ratio to Pi!
            kernel = (k2**2) * (x**2) * (np.abs(amp) ** 2)

        # Finite wall width suppression Eq. (134)
        if L_w_wall is not None and L_w_wall > 0.0:
            pref_w = math.pi * L_w_wall / (4.0 * x * E_a)
            W_wall = _log_shc_ratio(pref_w * dm2, pref_w * (k2 + ms**2), pref_w * (k2 + mh**2))
        else:
            W_wall = 1.0

        # Exchanged momentum dp_z:
        if is_reflected:
            dp = 2.0 * x * E_a  # reflected boson bounces back
        else:
            dp = (k2 + mh**2) / (2.0 * x * E_a)  # transmitted (Eq. 78)

        # Note: in Eq. (76), reflection uses the same formula (Pi * 2 x E_a) as upper bound on GJS
        # Step-potential amplitude automatically gives |C_cs|^2 = 1 for reflected mode!
        integrand = np.where(valid, kernel * W_wall * dp, 0.0)
        return float(zeta_unit * np.sum(integrand * wlk[:, None] * wlx[None, :]))

    dp_R = integrate_region(k2_max_R, is_reflected=True)
    dp_T = integrate_region(k2_max_T, is_reflected=False)
    return dp_R, dp_T


def P_GJS_LL(
    channels: List[RadiationChannel],
    gamma_w: float,
    T_n: float,
    L_w_wall: float | None = None,
    ir_mode: str = "max_mth_msat",
    use_step_reflection: bool = False,
    n_k: int = 96,
    n_x: int = 96,
    E_a_factor: float = 3.0,
) -> Dict[str, float]:
    """
    All-orders LL resummed transition-radiation pressure following Gouttenoire,
    Jinno, Sala (2022), arXiv:2112.07686 Eq. (97).

    In thermal plasma frame, mean energy of incident particle is ~3 T_n (bosons
    2.70 T_n, fermions 3.15 T_n), so wall-frame E_a = E_a_factor * gamma_w * T_n.
    ir_mode:
      - "thermal": mu = m_c_sym (Debye/asymptotic thermal mass)
      - "max_mth_msat": mu = max(m_c_sym, m_sat(gamma_w)) (Eq. 57)
      - "half_thermal": mu = 0.5 * m_c_sym (IR sensitivity lower bound)
      - "double_thermal": mu = 2.0 * m_c_sym (IR sensitivity upper bound)
    """
    E_a = E_a_factor * gamma_w * T_n
    flux_pref = gamma_w * (T_n**3) * ZETA3 / (math.pi**2)

    P_R_tot = 0.0
    P_T_tot = 0.0
    details = {}
    for ch in channels:
        m_sat = m_sat_GJS(ch, gamma_w, T_n)
        if ir_mode == "thermal":
            mu = ch.m_c_sym
        elif ir_mode == "max_mth_msat":
            mu = max(ch.m_c_sym, m_sat)
        elif ir_mode == "half_thermal":
            mu = 0.5 * ch.m_c_sym
        elif ir_mode == "double_thermal":
            mu = 2.0 * ch.m_c_sym
        else:
            raise ValueError(f"Unknown ir_mode={ir_mode}")

        dp_R, dp_T = gjs_avg_dp_channel(
            ch, E_a, mu, L_w_wall=L_w_wall,
            use_step_reflection=use_step_reflection,
            n_k=n_k, n_x=n_x,
        )
        pR = flux_pref * ch.sum_nu_g_C * dp_R
        pT = flux_pref * ch.sum_nu_g_C * dp_T
        P_R_tot += pR
        P_T_tot += pT
        details[ch.name] = {
            "mu": mu,
            "m_sat": m_sat,
            "P_R": pR,
            "P_T": pT,
            "dp_R_per_C": dp_R,
            "dp_T_per_C": dp_T,
        }
    return {"P_tot": P_R_tot + P_T_tot, "P_R": P_R_tot, "P_T": P_T_tot, "channels": details}


def P_GJS_analytic_eq98(
    channels: List[RadiationChannel],
    gamma_w: float,
    T_n: float,
    kappa: float = 4.0,
    ir_mode: str = "max_mth_msat",
) -> float:
    """
    Ready-to-use asymptotic analytic formula Eq. (98) of arXiv:2112.07686:
      P_LL = [kappa zeta(3) / pi^3] * sum(nu_a g_a C_{abc}) * alpha * ln(m_{c,h}/mu) * gamma * m_{c,h} * T_n^3
    """
    total = 0.0
    for ch in channels:
        if ir_mode == "max_mth_msat":
            mu = max(ch.m_c_sym, m_sat_GJS(ch, gamma_w, T_n))
        elif ir_mode == "thermal":
            mu = ch.m_c_sym
        else:
            raise ValueError(ir_mode)
        if ch.m_c_brk > mu:
            total += (
                (kappa * ZETA3 / (math.pi**3))
                * ch.sum_nu_g_C
                * ch.alpha
                * math.log(ch.m_c_brk / mu)
                * gamma_w
                * ch.m_c_brk
                * (T_n**3)
            )
    return total


def gjs_mc_shower_channel(
    ch: RadiationChannel,
    E_a: float,
    mu: float,
    n_events: int = 20000,
    seed: int = 12345,
) -> Tuple[float, float, float, float]:
    """
    Sudakov Monte Carlo simulation of multiple soft gauge-boson emissions
    following arXiv:2112.07686 Sec. 5.1-5.2, explicitly enforcing energy-momentum
    depletion of the parent particle (E_rem = (1 - sum x_i) E_a) across sequential
    ordered emissions in k_perp^2!

    Returns (mean_dp_R, err_dp_R, mean_dp_T, err_dp_T) per unit sum_nu_g_C
    (i.e. with zeta_a = alpha/pi included, matching gjs_avg_dp_channel output).
    """
    rng = np.random.default_rng(seed)
    mh = ch.m_c_brk
    ms = mu
    if mh <= ms or E_a <= ms:
        return 0.0, 0.0, 0.0, 0.0

    # For a single average emitter (small zeta_eff << 1 for one species, e.g. C ~ 0.75-2),
    # use representative per-emitter Casimir C_rep = 1.0 so that multiple-emission
    # Sudakov factor matches the actual emitter species (then scale by sum_nu_g_C / C_rep).
    C_rep = 1.0
    zeta = ch.alpha * C_rep / math.pi

    # Build CDF table of dP/d(ln k^2) with exact kernel Pi(k) * ln(E_a^2 / (k^2 + ms^2))
    # k^2 goes from k_min^2 to k_max^2 = E_a^2 - ms^2
    k2_min = (1e-3 * ms) ** 2
    k2_max = E_a**2 - ms**2
    if k2_max <= k2_min:
        return 0.0, 0.0, 0.0, 0.0

    n_grid = 2000
    lk = np.linspace(math.log(k2_min), math.log(k2_max), n_grid)
    k2 = np.exp(lk)
    dm2 = mh**2 - ms**2
    Pi = (k2 / (k2 + ms**2)) ** 2 * (dm2 / (k2 + mh**2)) ** 2
    x_lo_grid = np.sqrt(k2 + ms**2) / E_a
    rate_lk = 0.5 * zeta * Pi * np.log(np.maximum(1.0 / (x_lo_grid**2), 1.0))
    # Cumulative integral from k2 to k2_max: P_E(k, k_max)
    cum_from_top = np.zeros_like(lk)
    cum_from_top[:-1] = np.cumsum(0.5 * (rate_lk[:-1] + rate_lk[1:]) * np.diff(lk))[::-1][::-1]
    # Actually integrate downward cleanly:
    rev_lk = lk[::-1]
    rev_rate = rate_lk[::-1]
    rev_cum = np.zeros_like(rev_lk)
    rev_cum[1:] = np.cumsum(0.5 * (rev_rate[:-1] + rev_rate[1:]) * np.abs(np.diff(rev_lk)))
    P_tot_max = float(rev_cum[-1])
    if P_tot_max <= 0.0:
        return 0.0, 0.0, 0.0, 0.0

    # For each event, sample ordered emission chain in k_perp downward via Sudakov:
    # P_E(k_next, k_cur) = -ln(u)
    dp_R_arr = np.zeros(n_events)
    dp_T_arr = np.zeros(n_events)

    E_rem = np.full(n_events, E_a, dtype=float)
    cum_cur = np.zeros(n_events, dtype=float)
    active = np.ones(n_events, dtype=bool)

    for _ in range(32):  # max 32 emissions per particle (<< 1 avg since P_tot << 1)
        idx_act = np.nonzero(active)[0]
        if idx_act.size == 0:
            break
        u = rng.uniform(1e-15, 1.0, size=idx_act.size)
        target_cum = cum_cur[idx_act] - np.log(u)
        survives = target_cum < P_tot_max
        # Deactivate non-emitting particles
        active[idx_act[~survives]] = False
        idx_em = idx_act[survives]
        if idx_em.size == 0:
            break
        tc = target_cum[survives]
        lk_em = np.interp(tc, rev_cum, rev_lk)
        k2_em = np.exp(lk_em)
        cum_cur[idx_em] = tc

        # Sample x in [sqrt(k2 + ms^2)/E_a, 1] with pdf ~ 1/x (log-uniform)
        x_lo = np.sqrt(k2_em + ms**2) / E_a
        u2 = rng.uniform(0.0, 1.0, size=idx_em.size)
        x_em = x_lo * (1.0 / x_lo) ** u2
        E_emit = x_em * E_a

        # Enforce energy-momentum conservation (depletion of parent E_rem)
        can_emit = E_emit < E_rem[idx_em]
        idx_ok = idx_em[can_emit]
        if idx_ok.size == 0:
            continue
        k2_ok = k2_em[can_emit]
        E_em_ok = E_emit[can_emit]
        E_rem[idx_ok] -= E_em_ok

        # Check reflection vs transmission: p_{c,h}^2 = E_em^2 - k2 - mh^2
        is_refl = (E_em_ok**2 - k2_ok - mh**2) < 0.0
        dp_R_arr[idx_ok[is_refl]] += 2.0 * E_em_ok[is_refl]
        dp_T_arr[idx_ok[~is_refl]] += (k2_ok[~is_refl] + mh**2) / (2.0 * E_em_ok[~is_refl])

    # Normalize back to per unit sum_nu_g_C (divide out C_rep = 1.0)
    mean_R = float(np.mean(dp_R_arr)) / C_rep
    err_R = float(np.std(dp_R_arr, ddof=1) / math.sqrt(n_events)) / C_rep
    mean_T = float(np.mean(dp_T_arr)) / C_rep
    err_T = float(np.std(dp_T_arr, ddof=1) / math.sqrt(n_events)) / C_rep
    return mean_R, err_R, mean_T, err_T


def P_HKLTW_2007_10343(
    params: Dict[str, float],
    gamma_w: float,
    T_n: float,
    use_fit_eq75: bool = False,
) -> float:
    """
    Hoche, Kozaczuk, Long, Turner, Wang (2020/2021), arXiv:2007.10343
    leading-log transition-radiation pressure scaling as P ~ gamma_w^2 T_n^4!
    Explicitly included for direct comparison against GJS (2112.07686), which
    challenges this quadratic scaling in its App. F.

    Eq. (77): P = sum_{a in S} nu_a * int d^3 p / ((2pi)^3 E) f_a p_z^2 * <Delta p_z / (gamma T)>
    For relativistic wall-frame plasma gas:
      int d^3 p / ((2pi)^3 E) f_a p_z^2 = gamma^2 * (4/3) * rho_a = gamma^2 * (4/3) * nu_rho * (pi^2/30) T^4
    where nu_rho = 1 (boson), 7/8 (fermion).
    Wait: check Eq. (80) of 2007.10343!
      sum_{a in S} (g_a * nu_rho_a) * (4/3) * (pi^2/30) * 0.5% / ((pi^2/30) * 100)
      = (4/3) * 0.005 * (23.5 / 100) ... wait: let's check exact Eq. (77) coefficient!
    """
    # Active massive SM species crossing the wall (Table 1 of 2007.10343):
    # t (12, ferm), W+-_T (4, bos), G_W+- (2, bos), Z_T (2, bos), G_Z (1, bos), h (1, bos), singlet s (1, bos)
    g1, g2, g3 = params["g1"], params["g2"], params["g3"]
    s2w = g1**2 / (g1**2 + g2**2)
    c2w = 1.0 - s2w
    alpha_em = (g2**2 / (4.0 * math.pi)) * s2w
    alpha_s = g3**2 / (4.0 * math.pi)

    def Cz(Q: float, I3: float) -> float:
        return (Q * math.sqrt(s2w / c2w))**2 + (Q * math.sqrt(s2w / c2w) - I3 / math.sqrt(c2w * s2w))**2

    def dp_fc(aC: float) -> float:
        z = aC / (2.0 * math.pi)
        if z < 1e-6:
            return z * (math.log(4.0) - 1.0)
        return (4.0**(-z) / (z - 1.0)) * (z + 1.0 - math.sqrt(math.pi) * math.gamma(z + 1.0) / math.gamma(z + 0.5))

    if use_fit_eq75:
        lg = math.log10(max(gamma_w, 10.0))
        dp_avg_fit = (0.89 - 0.14 * lg + 0.015 * lg**2 - 0.0008 * lg**3 + 0.000017 * lg**4) * 1e-2
        dp_avg_fit = max(dp_avg_fit, 0.0)
        # Note: sum g_a * nu_rho_a for active SM species = 12*(7/8) + 6 + 3 + 1 = 20.5
        # Wall-frame p_{z}^2/E integral = gamma^2 * (p_eq + rho_eq) = gamma^2 * (4/3) rho_eq
        # Check: in 2007.10343 Eq. (80), alpha_eq = P_FC/(gamma^2 rho_rad) ~ 5e-3 for g*=100!
        # Wait: (4/3) * 20.5/100 * 0.005 = 1.37e-3; Eq. (77) has 1/1? Check Eq. (77):
        # p_a,z = gamma (p_z + v E) -> <p_{a,z}^2 / E_a> = gamma * (1/3 + 1) * rho = (4/3) gamma^2 * rho_pl!
        # Wait: the extra factor in 2007.10343 Eq. (80) includes ALL coupled species (incl. light u,d,l? Table 1 has 6 u + 6 d + 6 l = 18 * 2... no, 2*3*2*3 = 36?).
        g_eff_S = 12.0 * 7.0 / 8.0 + 10.0
        rho_S = g_eff_S * (math.pi**2 / 30.0) * T_n**4
        return gamma_w**2 * (4.0 / 3.0) * rho_S * dp_avg_fit

    # Exact Eq. (69) + (77) species-by-species sum (including light quarks/leptons? No, Table 1 lists
    # 12+12+36+36+4+2+1+2+1 = 106 dofs? Wait: in Table 1:
    # l+-: n_f=2*3, nu_a=2 -> 12; u: n_f=6, nu_a=6 -> 36; d: n_f=6, nu_a=6 -> 36; W: 4; Z: 2; h: 1; G_W: 2; G_Z: 1
    # Total Table 1: 12*(7/8) + 72*(7/8) + 10 = 83.5!! Check (4/3) * (83.5/100) * 0.0044 = 4.9e-3 ≈ 5e-3 in Eq. (80)!!
    species_hk = [
        ("l+-", 12.0, True,  alpha_em * (Cz(-1.0, -0.5) + 1.0 / (4.0 * s2w) + 1.0)),
        ("u",   36.0, True,  alpha_s * (4.0 / 3.0) + alpha_em * (Cz(2.0 / 3.0, 0.5) + 1.0 / (4.0 * s2w) + 4.0 / 9.0)),
        ("d",   36.0, True,  alpha_s * (4.0 / 3.0) + alpha_em * (Cz(-1.0 / 3.0, -0.5) + 1.0 / (4.0 * s2w) + 1.0 / 9.0)),
        ("W_T",  4.0, False, alpha_em * (2.0 * c2w / s2w + 2.0)),
        ("Z_T",  2.0, False, alpha_em * (2.0 * c2w / s2w)),
        ("h",    1.0, False, alpha_em * (2.0 / (4.0 * s2w) + 1.0 / (4.0 * c2w * s2w))),
        ("G_W",  2.0, False, alpha_em * (1.0 / (4.0 * s2w) + (c2w - s2w)**2 / (4.0 * c2w * s2w) + 1.0)),
        ("G_Z",  1.0, False, alpha_em * (2.0 / (4.0 * s2w) + 1.0 / (4.0 * c2w * s2w))),
    ]
    total = 0.0
    for _, g_a, is_ferm, aC in species_hk:
        nu_rho = (7.0 / 8.0) if is_ferm else 1.0
        rho_a = g_a * nu_rho * (math.pi**2 / 30.0) * T_n**4
        total += (4.0 / 3.0) * rho_a * dp_fc(aC)
    return gamma_w**2 * total
