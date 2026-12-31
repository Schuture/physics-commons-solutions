#!/usr/bin/env python3
"""
Exact extended Skyrme energy density functional (EDF) and finite-temperature
Hartree-Fock (HF) equation of state for asymmetric nuclear matter.

Supports:
  - Standard Skyrme forces: SLy4, SLy5 (Chabanat et al. 1998, as tabulated in arXiv:2305.09499)
  - Extended BSk forces: BSk19, BSk20, BSk21 (Goriely et al. 2010, as tabulated in arXiv:2305.09499)
  - Microscopically constrained extended Skyrme forces: Sky3, Sky4 (Duan & Urban 2024, arXiv:2401.15916)
  - Spin-adjusted extended Skyrme forces: Sky3s, Sky4s (Duan & Urban 2025, arXiv:2501.03411)
  - Non-interacting Fermi gas limit: Ideal

Also supports controlled deformations of:
  - spin-channel couplings C_0^s, C_1^s (varying Landau parameters G_0, G_0')
  - spin-gradient / zero-range tensor couplings C_0^{grad s}, C_1^{grad s}, C_0^{sT}, C_1^{sT}, C_0^F, C_1^F
  - spin-orbit coupling W_0

Units: MeV and fm (hbar = c = k_B = 1 internally, converting with HBARC = 197.3269804 MeV fm).
"""

from __future__ import annotations
from dataclasses import dataclass, field
import math
import numpy as np
from scipy import optimize

HBARC = 197.3269804  # MeV fm
M_N_MEV = 939.56542  # MeV (neutron rest mass, PDG)
M_P_MEV = 938.27209  # MeV (proton rest mass, PDG)
DELTA_M_NP = M_N_MEV - M_P_MEV  # 1.29333 MeV (m_n - m_p)
M_N_AVG = 938.91875  # MeV (average nucleon mass used in nonrelativistic Skyrme EDF)
M_U_GRAM = 1.66053906660e-24  # g
RHO_CONV_GCM3 = M_U_GRAM * 1e39  # g cm^-3 per fm^-3 (standard EOS mass density)
HBAR2_2M = HBARC * HBARC / (2.0 * M_N_AVG)  # 20.73553 MeV fm^2

# Weak coupling constants (matching arXiv:2305.09499, 2605.04814, 2611.29499)
G_F_MEVFM3 = 1.1663787e-11 * (HBARC ** 3)  # 8.9619e-5 MeV fm^3 (cf. 8.975e-5 in Duan&Urban)
COS_THETA_C = 0.974
G_CC_MEVFM3 = G_F_MEVFM3 * COS_THETA_C
G_V = 1.0
G_A = 1.23
G_M = 3.706
G_M_TILDE = G_V + G_M  # 4.706
C_V = {"n": -1.0, "p": 0.08}
C_A = {"n": -1.23, "p": 1.23}
C_M = {"n": -1.926, "p": 2.038}
C_M_TILDE = {k: C_V[k] + C_M[k] for k in ("n", "p")}
M_E = 0.51099895  # MeV
M_MU = 105.6583755  # MeV


@dataclass
class SkyrmeParams:
    name: str
    t0: float = 0.0
    t1: float = 0.0
    t2: float = 0.0
    t3_list: tuple[tuple[float, float, float], ...] = ()  # (t3i, y3i, alpha_i)
    t4: float = 0.0
    t5: float = 0.0
    y0: float = 0.0
    y1: float = 0.0
    y2: float = 0.0
    y4: float = 0.0
    y5: float = 0.0
    W0: float = 0.0
    beta: float = 0.0
    gamma: float = 0.0
    eta_J: float = 0.0
    # Independent spin EDF overrides (used by Sky3s, Sky4s; Duan & Urban 2025, arXiv:2501.03411)
    # C^s_tau(rho) = sum_i Cs_tau[i] * rho^(i/3)
    # C^{sT}_tau(rho) = sum_i CsT_tau[i] * rho^(i/3)
    independent_spin: bool = False
    Cs0_poly: tuple[float, ...] = ()
    Cs1_poly: tuple[float, ...] = ()
    CsT0_poly: tuple[float, ...] = ()
    CsT1_poly: tuple[float, ...] = ()
    # Optional additive shifts for UQ / sensitivity studies
    dCs0: float = 0.0       # MeV fm^3 added to C_0^s
    dCs1: float = 0.0       # MeV fm^3 added to C_1^s
    dC_grad_s0: float = 0.0 # MeV fm^5 added to C_0^{\nabla s} (splits M=0 vs M=+/-1)
    dC_grad_s1: float = 0.0 # MeV fm^5 added to C_1^{\nabla s} (splits M=0 vs M=+/-1)
    dC_lap_s0: float = 0.0  # MeV fm^5 added to C_0^{\Delta s}
    dC_lap_s1: float = 0.0  # MeV fm^5 added to C_1^{\Delta s}
    dC_gros_s0: float = 0.0 # MeV fm^5 added to C_0^{\nabla\otimes s}
    dC_gros_s1: float = 0.0 # MeV fm^5 added to C_1^{\nabla\otimes s}
    dC_sT0: float = 0.0     # MeV fm^5 added to C_0^{sT}
    dC_sT1: float = 0.0     # MeV fm^5 added to C_1^{sT}
    dW0_scale: float = 1.0  # multiplicative factor on W_0
    # Zero-range tensor couplings (Lesinski et al. 2007 / Pastore et al. 2012, PRC 86, 044308):
    # Delta E_tensor = int [ C_0^F (s.F - ...) + C_1^F ((s_n-s_p).(F_n-F_p) - ...) ]
    # In uniform matter, adds C_tau^F to both momentum-dependent spin-tensor vertex and q^2 term
    # (exact decomposition verified in skyrme_rpa.py).
    C_F0: float = 0.0       # MeV fm^5
    C_F1: float = 0.0       # MeV fm^5
    is_ideal: bool = False
    meta: dict = field(default_factory=dict)


def _std_skyrme(name, t0, t1, t2, t3, x0, x1, x2, x3, W0, alpha,
                t4=0.0, t5=0.0, x4=0.0, x5=0.0, t2x2=None,
                beta=0.0, gamma=0.0, eta_J=0.0, meta=None) -> SkyrmeParams:
    y2 = t2 * x2 if t2x2 is None else t2x2
    return SkyrmeParams(
        name=name,
        t0=t0, t1=t1, t2=t2,
        t3_list=((t3, t3 * x3, alpha),),
        t4=t4, t5=t5,
        y0=t0 * x0, y1=t1 * x1, y2=y2,
        y4=t4 * x4, y5=t5 * x5,
        W0=W0, beta=beta, gamma=gamma, eta_J=eta_J,
        meta=meta or {},
    )


def get_skyrme(name: str) -> SkyrmeParams:
    """Return a copy of the requested Skyrme parametrization."""
    if name == "Ideal":
        return SkyrmeParams(name="Ideal", is_ideal=True,
                            meta={"ref": "Non-interacting Fermi gas"})
    if name == "SLy4":
        # Chabanat et al. (1998); Table in Duan & Urban arXiv:2305.09499
        return _std_skyrme(
            "SLy4", t0=-2488.91, t1=486.82, t2=-546.39, t3=13777.0,
            x0=0.834, x1=-0.344, x2=-1.000, x3=1.354,
            W0=123.0, alpha=1.0 / 6.0, eta_J=0.0,
            meta={"ref": "Chabanat et al. 1998 / arXiv:2305.09499"},
        )
    if name == "SLy5":
        return _std_skyrme(
            "SLy5", t0=-2484.88, t1=483.13, t2=-549.40, t3=13763.0,
            x0=0.778, x1=-0.328, x2=-1.000, x3=1.267,
            W0=126.0, alpha=1.0 / 6.0, eta_J=1.0,
            meta={"ref": "Chabanat et al. 1998 / arXiv:2305.09499"},
        )
    if name == "BSk19":
        return _std_skyrme(
            "BSk19", t0=-4115.21, t1=403.072, t2=0.0, t3=23670.4,
            x0=0.398848, x1=-0.137960, x2=0.0, x3=0.375201,
            t4=-60.0, t5=-90.0, x4=-6.0, x5=-13.0, t2x2=-1055.55,
            W0=110.802, alpha=1.0 / 12.0, beta=1.0 / 3.0, gamma=1.0 / 12.0, eta_J=0.0,
            meta={"ref": "Goriely et al. 2010 / arXiv:2305.09499"},
        )
    if name == "BSk20":
        return _std_skyrme(
            "BSk20", t0=-4056.04, t1=438.219, t2=0.0, t3=23256.6,
            x0=0.569613, x1=-0.392047, x2=0.0, x3=0.614276,
            t4=-100.0, t5=-120.0, x4=-3.0, x5=-11.0, t2x2=-1147.64,
            W0=110.228, alpha=1.0 / 12.0, beta=1.0 / 6.0, gamma=1.0 / 12.0, eta_J=0.0,
            meta={"ref": "Goriely et al. 2010 / arXiv:2305.09499"},
        )
    if name == "BSk21":
        return _std_skyrme(
            "BSk21", t0=-3961.39, t1=396.131, t2=0.0, t3=22588.2,
            x0=0.885231, x1=0.0648452, x2=0.0, x3=1.03928,
            t4=-100.0, t5=-150.0, x4=2.0, x5=-11.0, t2x2=-1390.38,
            W0=109.622, alpha=1.0 / 12.0, beta=1.0 / 2.0, gamma=1.0 / 12.0, eta_J=0.0,
            meta={"ref": "Goriely et al. 2010 / arXiv:2305.09499"},
        )
    if name in ("Sky3", "Sky3s"):
        # Table II of Duan & Urban (2024), arXiv:2401.15916
        p = SkyrmeParams(
            name=name,
            t0=-1800.864, t1=870.243, t2=-36.893,
            t3_list=(
                (13643.719, -36495.639, 1.0 / 3.0),
                (-7467.193,  92479.691, 2.0 / 3.0),
                ( 7889.505, -68222.326, 1.0),
            ),
            t4=-984.081, t5=491.159,
            y0=454.367, y1=-556.601, y2=-348.877,
            y4=366.631, y5=-120.170,
            W0=111.486, beta=1.0 / 3.0, gamma=1.0 / 3.0, eta_J=0.0,
            meta={"ref": "Duan & Urban 2024, arXiv:2401.15916"},
        )
        if name == "Sky3s":
            # Table I of Duan & Urban (2025), arXiv:2501.03411
            p.independent_spin = True
            p.CsT0_poly = (-43.6, 42.2)
            p.CsT1_poly = (-15.0, 33.0)
            p.Cs0_poly = (338.7, -1059.4, 1414.6, -406.7)
            p.Cs1_poly = (225.1, -385.3, 336.7, -32.7)
            p.W0 = 117.4
            p.meta["ref"] = "Duan & Urban 2024+2025, arXiv:2401.15916,2501.03411"
        return p
    if name in ("Sky4", "Sky4s"):
        p = SkyrmeParams(
            name=name,
            t0=-1943.326, t1=1106.541, t2=-1650.985,
            t3_list=(
                (15851.013, -26410.588, 1.0 / 3.0),
                (-7123.773,  59567.033, 2.0 / 3.0),
                ( 5107.425, -37339.367, 1.0),
            ),
            t4=-1441.224, t5=3081.635,
            y0=285.466, y1=358.595, y2=1491.514,
            y4=-1004.797, y5=-3015.408,
            W0=108.219, beta=1.0 / 3.0, gamma=1.0 / 3.0, eta_J=0.0,
            meta={"ref": "Duan & Urban 2024, arXiv:2401.15916"},
        )
        if name == "Sky4s":
            p.independent_spin = True
            p.CsT0_poly = (-43.6, 42.2)
            p.CsT1_poly = (-15.0, 33.0)
            p.Cs0_poly = (314.3, -945.7, 1239.9, -318.0)
            p.Cs1_poly = (242.9, -468.3, 464.2, -97.4)
            p.W0 = 114.1
            p.meta["ref"] = "Duan & Urban 2024+2025, arXiv:2401.03411"
        return p
    raise ValueError(f"Unknown Skyrme parametrization: {name}")


def _dpoly(coeffs: tuple[float, ...], rho: float, deriv: int = 0) -> float:
    """Evaluate sum_i c_i * rho^(i/3) or its deriv-th derivative w.r.t. rho."""
    val = 0.0
    for i, c in enumerate(coeffs):
        a = i / 3.0
        if deriv == 0:
            val += c * (rho ** a if a != 0.0 else 1.0)
        elif deriv == 1:
            if a != 0.0:
                val += c * a * (rho ** (a - 1.0))
        elif deriv == 2:
            if a != 0.0:
                val += c * a * (a - 1.0) * (rho ** (a - 2.0))
    return val


def _dpow(rho: float, alpha: float, deriv: int = 0) -> float:
    if alpha == 0.0:
        return 1.0 if deriv == 0 else 0.0
    if deriv == 0:
        return rho ** alpha
    if deriv == 1:
        return alpha * (rho ** (alpha - 1.0))
    if deriv == 2:
        return alpha * (alpha - 1.0) * (rho ** (alpha - 2.0))
    raise ValueError(deriv)


def skyrme_C(p: SkyrmeParams, rho: float) -> dict[str, float]:
    """
    Return all Skyrme EDF coupling coefficients C_t^X(rho) and required density derivatives
    at total baryon density rho [fm^-3].

    Follows arXiv:2305.09499 (Appendix) / arXiv:2401.15916 Eq. (3) / arXiv:2501.03411 Eq. (2).
    Note: C_0^{Delta rho} and C_0^{grad rho} are kept in un-integrated form so that
    (C_0^{Delta rho} * rho)' - C_0^{grad rho} = -C_{0,eff}^{grad rho} matches identically
    for both standard and extended Skyrme forces (including nonzero beta).
    """
    if p.is_ideal:
        keys = [
            "C0_rho", "C1_rho", "C0_rho_d1", "C1_rho_d1", "C0_rho_d2", "C1_rho_d2",
            "C0_rho2_d2", "C0_tau", "C1_tau", "C0_tau_d1", "C1_tau_d1",
            "C0_tau_rho_d1", "C0_tau_rho_d2", "C1_tau_d2",
            "C0_lap_rho_rho_d1", "C0_grad_rho", "C1_lap_rho", "C1_lap_rho_d1", "C1_grad_rho",
            "C0_s", "C1_s", "C0_sT", "C1_sT",
            "C0_lap_s", "C1_lap_s", "C0_gros_s", "C1_gros_s",
            "C0_grad_s", "C1_grad_s", "C0_gradJ", "C1_gradJ", "C0_F", "C1_F",
        ]
        return {k: 0.0 for k in keys}

    rb = _dpow(rho, p.beta, 0)
    rb1 = _dpow(rho, p.beta, 1)
    rb2 = _dpow(rho, p.beta, 2)
    rg = _dpow(rho, p.gamma, 0)
    rg1 = _dpow(rho, p.gamma, 1)
    rg2 = _dpow(rho, p.gamma, 2)

    # C_0^rho, C_1^rho and derivatives
    C0_rho = (3.0 / 8.0) * p.t0
    C1_rho = -(1.0 / 8.0) * (p.t0 + 2.0 * p.y0)
    C0_rho_d1 = C1_rho_d1 = C0_rho_d2 = C1_rho_d2 = 0.0
    for t3i, y3i, ai in p.t3_list:
        ra0, ra1, ra2 = _dpow(rho, ai, 0), _dpow(rho, ai, 1), _dpow(rho, ai, 2)
        c0 = (1.0 / 16.0) * t3i
        c1 = -(1.0 / 48.0) * (t3i + 2.0 * y3i)
        C0_rho += c0 * ra0
        C1_rho += c1 * ra0
        C0_rho_d1 += c0 * ra1
        C1_rho_d1 += c1 * ra1
        C0_rho_d2 += c0 * ra2
        C1_rho_d2 += c1 * ra2
    C0_rho2_d2 = 2.0 * C0_rho + 4.0 * rho * C0_rho_d1 + (rho ** 2) * C0_rho_d2

    # C_0^tau, C_1^tau and derivatives
    a_t0 = (1.0 / 16.0) * (3.0 * p.t1 + 5.0 * p.t2 + 4.0 * p.y2)
    a_t4 = (3.0 / 16.0) * p.t4
    a_t5 = (1.0 / 16.0) * (5.0 * p.t5 + 4.0 * p.y5)
    C0_tau = a_t0 + a_t4 * rb + a_t5 * rg
    C0_tau_d1 = a_t4 * rb1 + a_t5 * rg1
    C0_tau_d2 = a_t4 * rb2 + a_t5 * rg2
    C0_tau_rho_d1 = C0_tau + rho * C0_tau_d1
    C0_tau_rho_d2 = 2.0 * C0_tau_d1 + rho * C0_tau_d2

    b_t0 = (1.0 / 16.0) * (-(p.t1 + 2.0 * p.y1) + (p.t2 + 2.0 * p.y2))
    b_t4 = -(1.0 / 16.0) * (p.t4 + 2.0 * p.y4)
    b_t5 = (1.0 / 16.0) * (p.t5 + 2.0 * p.y5)
    C1_tau = b_t0 + b_t4 * rb + b_t5 * rg
    C1_tau_d1 = b_t4 * rb1 + b_t5 * rg1
    C1_tau_d2 = b_t4 * rb2 + b_t5 * rg2

    # Gradient / Laplacian density terms (un-integrated form of arXiv:2305.09499)
    C0_lap_rho = -(3.0 / 32.0) * (p.t1 + p.t4 * rb)
    C0_lap_rho_d1 = -(3.0 / 32.0) * p.t4 * rb1
    C0_lap_rho_rho_d1 = C0_lap_rho + rho * C0_lap_rho_d1
    C0_grad_rho = (1.0 / 64.0) * (
        3.0 * p.t1 - (5.0 * p.t2 + 4.0 * p.y2)
        + 3.0 * p.t4 * rb - (5.0 * p.t5 + 4.0 * p.y5) * rg
    )
    C1_lap_rho = (1.0 / 32.0) * (p.t1 + 2.0 * p.y1 + (p.t4 + 2.0 * p.y4) * rb)
    C1_lap_rho_d1 = (1.0 / 32.0) * (p.t4 + 2.0 * p.y4) * rb1
    C1_grad_rho = -(1.0 / 64.0) * (
        (p.t1 + 2.0 * p.y1) + (p.t2 + 2.0 * p.y2)
        + (p.t4 + 2.0 * p.y4) * rb + (p.t5 + 2.0 * p.y5) * rg
    )

    # Spin terms
    if p.independent_spin:
        C0_s = _dpoly(p.Cs0_poly, rho, 0) + p.dCs0
        C1_s = _dpoly(p.Cs1_poly, rho, 0) + p.dCs1
        C0_sT = _dpoly(p.CsT0_poly, rho, 0) + p.dC_sT0
        C1_sT = _dpoly(p.CsT1_poly, rho, 0) + p.dC_sT1
        # Duan & Urban (2025) set spin-dependent gradient terms to zero in Sky3s/Sky4s
        C0_lap_s = p.dC_lap_s0
        C1_lap_s = p.dC_lap_s1
        C0_gros_s = p.dC_gros_s0
        C1_gros_s = p.dC_gros_s1
    else:
        C0_s = -(1.0 / 8.0) * (p.t0 - 2.0 * p.y0)
        C1_s = -(1.0 / 8.0) * p.t0
        for t3i, y3i, ai in p.t3_list:
            ra0 = _dpow(rho, ai, 0)
            C0_s += -(1.0 / 48.0) * (t3i - 2.0 * y3i) * ra0
            C1_s += -(1.0 / 48.0) * t3i * ra0
        C0_s += p.dCs0
        C1_s += p.dCs1
        C0_sT = (p.eta_J / 16.0) * (
            -(p.t1 - 2.0 * p.y1) + (p.t2 + 2.0 * p.y2)
            - (p.t4 - 2.0 * p.y4) * rb + (p.t5 + 2.0 * p.y5) * rg
        ) + p.dC_sT0
        C1_sT = (p.eta_J / 16.0) * (-p.t1 + p.t2 - p.t4 * rb + p.t5 * rg) + p.dC_sT1
        C0_lap_s = (1.0 / 32.0) * ((p.t1 - 2.0 * p.y1) + (p.t4 - 2.0 * p.y4) * rb) + p.dC_lap_s0
        C1_lap_s = (1.0 / 32.0) * (p.t1 + p.t4 * rb) + p.dC_lap_s1
        C0_gros_s = -(1.0 / 64.0) * (
            (p.t1 - 2.0 * p.y1) + (p.t2 + 2.0 * p.y2)
            + (p.t4 - 2.0 * p.y4) * rb + (p.t5 + 2.0 * p.y5) * rg
        ) + p.dC_gros_s0
        C1_gros_s = -(1.0 / 64.0) * (p.t1 + p.t2 + p.t4 * rb + p.t5 * rg) + p.dC_gros_s1

    W0_eff = p.W0 * p.dW0_scale
    return {
        "C0_rho": C0_rho, "C1_rho": C1_rho,
        "C0_rho_d1": C0_rho_d1, "C1_rho_d1": C1_rho_d1,
        "C0_rho_d2": C0_rho_d2, "C1_rho_d2": C1_rho_d2,
        "C0_rho2_d2": C0_rho2_d2,
        "C0_tau": C0_tau, "C1_tau": C1_tau,
        "C0_tau_d1": C0_tau_d1, "C1_tau_d1": C1_tau_d1,
        "C0_tau_rho_d1": C0_tau_rho_d1, "C0_tau_rho_d2": C0_tau_rho_d2,
        "C1_tau_d2": C1_tau_d2,
        "C0_lap_rho_rho_d1": C0_lap_rho_rho_d1, "C0_grad_rho": C0_grad_rho,
        "C1_lap_rho": C1_lap_rho, "C1_lap_rho_d1": C1_lap_rho_d1, "C1_grad_rho": C1_grad_rho,
        "C0_s": C0_s, "C1_s": C1_s, "C0_sT": C0_sT, "C1_sT": C1_sT,
        "C0_lap_s": C0_lap_s, "C1_lap_s": C1_lap_s,
        "C0_gros_s": C0_gros_s, "C1_gros_s": C1_gros_s,
        "C0_grad_s": p.dC_grad_s0, "C1_grad_s": p.dC_grad_s1,
        "C0_gradJ": -0.75 * W0_eff, "C1_gradJ": -0.25 * W0_eff,
        "C0_F": p.C_F0, "C1_F": p.C_F1,
    }


# ---------------------------------------------------------------------------
# High-accuracy Fermi-Dirac integrals F_k(eta) = int_0^inf x^k / (exp(x-eta)+1) dx
# ---------------------------------------------------------------------------
_FD_X_GL, _FD_W_GL = np.polynomial.legendre.leggauss(64)


def fermi_dirac(k: float, eta: float) -> float:
    """Compute F_k(eta) = int_0^inf x^k / (1 + exp(x - eta)) dx to ~1e-14 accuracy.
    Uses x = t^2 substitution near x = 0 to remove the half-integer branch singularity.
    """
    if eta < -40.0:
        return math.gamma(k + 1.0) * math.exp(eta) if eta > -700.0 else 0.0
    if eta <= 0.0:
        # Substitute x = t^2 on [0, t_max] with t_max = sqrt(45) -> dx = 2 t dt
        t_max = math.sqrt(45.0)
        t = 0.5 * t_max * (_FD_X_GL + 1.0)
        w = 0.5 * t_max * _FD_W_GL
        x = t * t
        arg = x - eta
        f = np.where(arg > 700.0, 0.0, 1.0 / (np.exp(np.minimum(arg, 700.0)) + 1.0))
        return float(np.sum(w * 2.0 * (t ** (2.0 * k + 1.0)) * f))
    else:
        a0 = max(0.0, eta - 45.0)
        res = (a0 ** (k + 1.0)) / (k + 1.0) if a0 > 0.0 else 0.0
        if a0 == 0.0:
            # Substitute x = t^2 on [0, sqrt(eta)] to remove x^k singularity at 0
            tm = math.sqrt(eta)
            t = 0.5 * tm * (_FD_X_GL + 1.0)
            w = 0.5 * tm * _FD_W_GL
            x1 = t * t
            res += float(np.sum(w * 2.0 * (t ** (2.0 * k + 1.0)) / (1.0 + np.exp(x1 - eta))))
        else:
            x1 = 0.5 * (eta - a0) * (_FD_X_GL + 1.0) + a0
            w1 = 0.5 * (eta - a0) * _FD_W_GL
            res += float(np.sum(w1 * (x1 ** k) / (1.0 + np.exp(x1 - eta))))
        b = 45.0
        x2 = 0.5 * b * (_FD_X_GL + 1.0) + eta
        w2 = 0.5 * b * _FD_W_GL
        e2 = np.exp(-(x2 - eta))
        res += float(np.sum(w2 * (x2 ** k) * e2 / (1.0 + e2)))
        return res


def invert_fermi_half(target: float) -> float:
    """Invert F_{1/2}(eta) = target for eta in (-700, 1e5)."""
    if target <= 0.0:
        return -700.0
    g = 0.5 * math.sqrt(math.pi)
    if target < 1e-8:
        return math.log(target / g)
    # Initial bracket
    eta_mb = math.log(target / g)
    eta_deg = (1.5 * target) ** (2.0 / 3.0)
    lo = min(eta_mb, eta_deg) - 5.0
    hi = max(eta_mb, eta_deg) + 5.0
    while fermi_dirac(0.5, lo) > target:
        lo -= max(10.0, abs(lo))
    while fermi_dirac(0.5, hi) < target:
        hi += max(10.0, abs(hi))
    return optimize.brentq(lambda e: fermi_dirac(0.5, e) - target, lo, hi, xtol=1e-13, rtol=1e-13)


def fd_density_to_state(n_tau: float, m_star_mev: float, T: float) -> tuple[float, float, float]:
    """
    Given density n_tau [fm^-3], effective mass m* [MeV], and temperature T [MeV],
    return (eta_tau, nu_tau = mu_tau - U_tau [MeV], tau_tau [fm^-5]).
    Spin degeneracy g_s = 2:
      n_tau = (1 / (2 pi^2)) * (2 m* T / hbar^2)^{3/2} * F_{1/2}(eta)
      tau_tau = (1 / (2 pi^2)) * (2 m* T / hbar^2)^{5/2} * F_{3/2}(eta)
    """
    if n_tau <= 0.0:
        return -700.0, -700.0 * T, 0.0
    kT_fac = 2.0 * m_star_mev * T / (HBARC * HBARC)  # fm^-2
    F_half = 2.0 * math.pi * math.pi * n_tau / (kT_fac ** 1.5)
    eta = invert_fermi_half(F_half)
    F_3half = fermi_dirac(1.5, eta)
    tau = (kT_fac ** 2.5) * F_3half / (2.0 * math.pi * math.pi)
    return eta, eta * T, tau


@dataclass
class EOSState:
    params: SkyrmeParams
    rho: float         # fm^-3
    T: float           # MeV
    Yp: float
    rho_n: float       # fm^-3
    rho_p: float       # fm^-3
    tau_n: float       # fm^-5
    tau_p: float       # fm^-5
    m_star_n: float    # MeV
    m_star_p: float    # MeV
    inv_2m_n: float    # MeV fm^2 (hbar^2 / 2 m_n*)
    inv_2m_p: float    # MeV fm^2 (hbar^2 / 2 m_p*)
    U_n: float         # MeV
    U_p: float         # MeV
    mu_n: float        # MeV (includes U_n, excludes rest mass)
    mu_p: float        # MeV (includes U_p, excludes rest mass)
    eta_n: float       # (mu_n - U_n)/T
    eta_p: float       # (mu_p - U_p)/T
    e_kin: float       # kinetic energy density [MeV fm^-3]
    e_pot: float       # potential energy density [MeV fm^-3]
    energy_per_A: float  # MeV
    free_energy_per_A: float  # MeV
    entropy_per_A: float # dimensionless (k_B = 1)
    pressure: float    # MeV fm^-3
    kFn: float         # fm^-1 (T=0 reference Fermi momentum)
    kFp: float         # fm^-1
    vFn_over_c: float  # kFn / m_n* (nonrel Fermi velocity / c; >1 is superluminal pathology!)
    vFp_over_c: float
    C: dict            # Skyrme C coefficients at rho


def compute_eos(p: SkyrmeParams, rho: float, T: float, Yp: float) -> EOSState:
    """Compute exact self-consistent finite-T HF EOS state at (rho [fm^-3], T [MeV], Yp)."""
    rho_p = rho * Yp
    rho_n = rho * (1.0 - Yp)
    rho_3 = rho_n - rho_p
    C = skyrme_C(p, rho)

    # Effective masses: hbar^2 / (2 m_tau*) = hbar^2/(2m) + C0_tau * rho + tau3 * C1_tau * (rho_n - rho_p)
    inv_2m_n = HBAR2_2M + C["C0_tau"] * rho + C["C1_tau"] * rho_3
    inv_2m_p = HBAR2_2M + C["C0_tau"] * rho - C["C1_tau"] * rho_3
    if inv_2m_n <= 0.0 or inv_2m_p <= 0.0:
        raise ValueError(f"{p.name}: negative effective mass at rho={rho}, Yp={Yp}")
    m_star_n = (HBARC * HBARC) / (2.0 * inv_2m_n)
    m_star_p = (HBARC * HBARC) / (2.0 * inv_2m_p)

    # Exact finite-T densities and kinetic energy densities
    eta_n, nu_n, tau_n = fd_density_to_state(rho_n, m_star_n, T)
    eta_p, nu_p, tau_p = fd_density_to_state(rho_p, m_star_p, T)
    tau = tau_n + tau_p
    tau_3 = tau_n - tau_p

    # Mean-field single-particle potentials U_tau = delta E_pot / delta rho_tau (at fixed tau_n, tau_p)
    # E_pot = C0_rho rho^2 + C1_rho rho_3^2 + C0_tau rho tau + C1_tau rho_3 tau_3
    U_rearr = (
        C["C0_rho_d1"] * rho * rho
        + C["C1_rho_d1"] * rho_3 * rho_3
        + C["C0_tau_d1"] * rho * tau
        + C["C1_tau_d1"] * rho_3 * tau_3
    )
    U_n = U_rearr + 2.0 * C["C0_rho"] * rho + 2.0 * C["C1_rho"] * rho_3 + C["C0_tau"] * tau + C["C1_tau"] * tau_3
    U_p = U_rearr + 2.0 * C["C0_rho"] * rho - 2.0 * C["C1_rho"] * rho_3 + C["C0_tau"] * tau - C["C1_tau"] * tau_3

    mu_n = nu_n + U_n
    mu_p = nu_p + U_p

    e_kin = HBAR2_2M * tau
    e_pot = (
        C["C0_rho"] * rho * rho
        + C["C1_rho"] * rho_3 * rho_3
        + C["C0_tau"] * rho * tau
        + C["C1_tau"] * rho_3 * tau_3
    )
    e_tot = e_kin + e_pot
    # Entropy density: s_tau = (5/3) * (hbar^2/(2 m_tau*)) * tau_tau / T - eta_tau * rho_tau
    s_n = (5.0 / 3.0) * inv_2m_n * tau_n / T - eta_n * rho_n if rho_n > 0 else 0.0
    s_p = (5.0 / 3.0) * inv_2m_p * tau_p / T - eta_p * rho_p if rho_p > 0 else 0.0
    s_tot = s_n + s_p
    f_tot = e_tot - T * s_tot
    pressure = rho_n * mu_n + rho_p * mu_p - f_tot

    kFn = (3.0 * math.pi * math.pi * rho_n) ** (1.0 / 3.0) if rho_n > 0 else 0.0
    kFp = (3.0 * math.pi * math.pi * rho_p) ** (1.0 / 3.0) if rho_p > 0 else 0.0
    vFn = (HBARC * kFn) / m_star_n
    vFp = (HBARC * kFp) / m_star_p

    return EOSState(
        params=p, rho=rho, T=T, Yp=Yp,
        rho_n=rho_n, rho_p=rho_p, tau_n=tau_n, tau_p=tau_p,
        m_star_n=m_star_n, m_star_p=m_star_p,
        inv_2m_n=inv_2m_n, inv_2m_p=inv_2m_p,
        U_n=U_n, U_p=U_p, mu_n=mu_n, mu_p=mu_p,
        eta_n=eta_n, eta_p=eta_p,
        e_kin=e_kin, e_pot=e_pot,
        energy_per_A=e_tot / rho,
        free_energy_per_A=f_tot / rho,
        entropy_per_A=s_tot / rho,
        pressure=pressure,
        kFn=kFn, kFp=kFp, vFn_over_c=vFn, vFp_over_c=vFp, C=C,
    )


def eos_zero_T(p: SkyrmeParams, rho: float, Yp: float) -> tuple[float, float, float, float, float]:
    """Exact T=0 (energy_per_A, pressure, mu_n, mu_p, m_star_n/m_N)."""
    rho_p = rho * Yp
    rho_n = rho * (1.0 - Yp)
    rho_3 = rho_n - rho_p
    C = skyrme_C(p, rho)
    kFn = (3.0 * math.pi * math.pi * rho_n) ** (1.0 / 3.0) if rho_n > 0 else 0.0
    kFp = (3.0 * math.pi * math.pi * rho_p) ** (1.0 / 3.0) if rho_p > 0 else 0.0
    tau_n = 0.6 * kFn * kFn * rho_n
    tau_p = 0.6 * kFp * kFp * rho_p
    tau = tau_n + tau_p
    tau_3 = tau_n - tau_p
    e_tot = HBAR2_2M * tau + C["C0_rho"] * rho ** 2 + C["C1_rho"] * rho_3 ** 2 + C["C0_tau"] * rho * tau + C["C1_tau"] * rho_3 * tau_3
    inv_2m_n = HBAR2_2M + C["C0_tau"] * rho + C["C1_tau"] * rho_3
    inv_2m_p = HBAR2_2M + C["C0_tau"] * rho - C["C1_tau"] * rho_3
    U_rearr = C["C0_rho_d1"] * rho ** 2 + C["C1_rho_d1"] * rho_3 ** 2 + C["C0_tau_d1"] * rho * tau + C["C1_tau_d1"] * rho_3 * tau_3
    U_n = U_rearr + 2 * C["C0_rho"] * rho + 2 * C["C1_rho"] * rho_3 + C["C0_tau"] * tau + C["C1_tau"] * tau_3
    U_p = U_rearr + 2 * C["C0_rho"] * rho - 2 * C["C1_rho"] * rho_3 + C["C0_tau"] * tau - C["C1_tau"] * tau_3
    mu_n = inv_2m_n * kFn * kFn + U_n
    mu_p = inv_2m_p * kFp * kFp + U_p
    P = rho_n * mu_n + rho_p * mu_p - e_tot
    return e_tot / rho, P, mu_n, mu_p, HBAR2_2M / inv_2m_n


def landau_parameters(p: SkyrmeParams, rho: float, matter: str = "SNM") -> dict[str, float]:
    """
    Compute exact zero-temperature Skyrme Landau parameters F_0, F_0', G_0, G_0' (SNM)
    or F_0, G_0 (PNM) at density rho [fm^-3], plus effective mass m*/m_N.

    Conventions (Davesne et al. 2014 / Pastore et al. 2015 / Duan & Urban 2025):
      SNM: N_0 = 2 m* k_F / (pi^2 hbar^2), where k_F = (3 pi^2 rho / 2)^{1/3}
           f_0 = (C0_rho rho^2)'' + (C0_tau rho)'' tau + 2 k_F^2 (C0_tau rho)' - 2 C0_tau k_F^2
                 (Wait: exact is f_0 = v_1(q=0) + k_F^2 (v_2 + v_28) + ... verified directly
                 against K_0 = 3 hbar^2 k_F^2 / m* * (1 + F_0)!)
      PNM: N_0 = m* k_F / (pi^2 hbar^2), where k_F = (3 pi^2 rho)^{1/3}.
    """
    C = skyrme_C(p, rho)
    if matter == "SNM":
        kF = (1.5 * math.pi * math.pi * rho) ** (1.0 / 3.0)
        tau = 0.6 * kF * kF * rho
        inv_2m = HBAR2_2M + C["C0_tau"] * rho
        m_star = (HBARC ** 2) / (2.0 * inv_2m)
        N0 = 2.0 * m_star * kF / (math.pi ** 2 * HBARC ** 2)  # MeV^-1 fm^-3
        # f_0 from exact compressibility K_0 = 9 rho d(mu)/d(rho) = 3 * (2 kF^2 / (2m*)) * (1 + F_0)
        # Note for SNM, F_1 = -6 (m*/m - 1)? Check: 1/m* = 1/m (1 + F_1/3) => F_1 = 3(m/m* - 1)?
        # Specifically m*/m = 1 + F_1/3 (standard Landau relation)!
        # Using exact thermodynamic derivative for F_0 and F_0':
        h = 1e-5 * rho
        _, _, mu_p1, _, _ = eos_zero_T(p, rho + h, 0.5)
        _, _, mu_m1, _, _ = eos_zero_T(p, rho - h, 0.5)
        dmu_drho = (mu_p1 - mu_m1) / (2.0 * h)
        # Compressibility: dmu/drho = (1/N0) * (1 + F_0)
        F0 = N0 * dmu_drho - 1.0
        # Symmetry energy: E_sym = (1/6) (hbar^2 kF^2 / 2m*) * 2 * (1 + F_0') = (1 / (2 N0)) * rho * (1 + F_0')
        # Exact: (d^2 (E/A) / d delta^2)|_0 / 2 = S(rho) = (kF^2/(6m*)) * (1 + F_0')
        eps = 1e-4
        ep, _, _, _, _ = eos_zero_T(p, rho, 0.5 + eps)
        em, _, _, _, _ = eos_zero_T(p, rho, 0.5 - eps)
        e0, _, _, _, _ = eos_zero_T(p, rho, 0.5)
        S_sym = (ep - 2.0 * e0 + em) / (4.0 * eps * eps) / 2.0  # E_sym: E/A = e0 + S_sym * delta^2, delta=1-2Yp=-2*eps
        # Since delta = -2 eps, delta^2 = 4 eps^2, so S_sym = (ep - 2 e0 + em) / (2 * 4 * eps^2)
        F0p = S_sym / (HBARC ** 2 * kF ** 2 / (6.0 * m_star)) - 1.0
        # Spin Landau parameters (exact from v_4 + 2 kF^2 v_5, noting average p1.p2 = 0 for l=0!)
        # SNM isoscalar: (nn + np)/2 => 2 C0_s + 2 C0_sT kF^2; isovector: (nn - np)/2 => 2 C1_s + 2 C1_sT kF^2
        # Check factor: in E_spin = C0_s s^2 + C0_sT (s.T - J^2), with s = n_up - n_dn and T = 0.6 kF^2 (n_up + n_dn)?
        # Wait: d^2 E / ds^2 = 2 C0_s + 2 C0_sT (d^2 (s.T)/ds^2) / 2.
        # In polarized matter, n_up = rho/2 + s/2, n_dn = rho/2 - s/2,
        # T_tau = tau_up - tau_dn = (3/5) (6pi^2)^{2/3} (n_up^{5/3} - n_dn^{5/3}) = kF^2 s + O(s^3)!
        # So s.T = kF^2 s^2, giving d^2(C0_sT s.T)/ds^2 = 2 C0_sT kF^2!
        # Wait: kinetic energy contributes (1/2) (1/N0) s^2, so d^2 E/ds^2 = 1/N0 + 2 C0_s + 2 C0_sT kF^2!
        # Wait: verify with standard SLy4 formula: G_0 = N_0 * [2 C0_s + 2 kF^2 C0_sT] (wait, factor of 2 in s=rho_u-rho_d vs 1/2!)
        # Test: for pure contact V = (t0 + y0 P_sigma) delta:
        #   E_spin = -(1/8)(t0 - 2 y0) s^2 - (1/8) t0 (s_n - s_p)^2.
        #   For t0 only, standard Landau g_0 = -(1/4) t0 (1 - 2 x0) = 2 C0_s!
        #   Check at T=0, P_sigma on s-state: G_0 = N_0 * g_0 = N_0 * (2 C0_s + 2 kF^2 C0_sT).
        #   Wait: check kinetic energy d^2(e_kin)/ds^2 for SNM!
        #   e_kin = (3/10 m) (6 pi^2)^{2/3} (n_nu^{5/3} + n_nd^{5/3} + n_pu^{5/3} + n_pd^{5/3}).
        #   With n_nu = n_pu = rho/4 + s/4, n_nd = n_pd = rho/4 - s/4:
        #   d^2 e_kin / ds^2 = 4 * (1/16) * (3/10 m) * (10/9) (6pi^2)^{2/3} (rho/4)^{-1/3} = (1/4) * kF^2/(3 m rho) * 4 = kF^2/(3 m rho)?
        #   Recall N_0 = 2 m kF / (pi^2) and rho = 2 kF^3 / (3 pi^2), so 1/N_0 = kF^2 / (3 m rho)!
        #   YES!! d^2 e_kin / ds^2 = 1/N_0, and d^2 (C0_s s^2)/ds^2 = 2 C0_s!
        #   AND wait: C0_sT s.T has T = T_n + T_p = (tau_nu - tau_nd) + (tau_pu - tau_pd) = kF^2 s!
        #   So d^2 (C0_sT s.T)/ds^2 = 2 C0_sT kF^2!
        #   AND remember Skyrme effective-mass splitting in spin-polarized matter!
        #   Does C0_sT ALSO give G_1? Check: C0_sT (s.T - J^2) gives v5 = C0_sT, v6 = -2 C0_sT =>
        #   f_1/3: g_1 = -2 C0_sT kF^2 => G_1 = -2 N_0 C0_sT kF^2? Wait: chi_F/chi = 1 + G_0 = 1 + N_0 (2 C0_s + 2 kF^2 C0_sT)!
        #   Check: at fixed s, 2 C0_sT kF^2 matches d^2(C0_sT s.T)/ds^2 identically!
        g0 = 2.0 * C["C0_s"] + 2.0 * C["C0_sT"] * kF * kF
        g0p = 2.0 * C["C1_s"] + 2.0 * C["C1_sT"] * kF * kF
        G0 = N0 * g0
        G0p = N0 * g0p
        G1 = -2.0 * N0 * C["C0_sT"] * kF * kF
        G1p = -2.0 * N0 * C["C1_sT"] * kF * kF
        F1 = 3.0 * (m_star / M_N_AVG - 1.0)
        return {
            "N0": N0, "m_star_over_m": m_star / M_N_AVG,
            "F0": F0, "F0p": F0p, "F1": F1, "G0": G0, "G0p": G0p, "G1": G1, "G1p": G1p,
        }
    elif matter == "PNM":
        kF = (3.0 * math.pi * math.pi * rho) ** (1.0 / 3.0)
        inv_2m = HBAR2_2M + (C["C0_tau"] + C["C1_tau"]) * rho
        m_star = (HBARC ** 2) / (2.0 * inv_2m)
        N0 = m_star * kF / (math.pi ** 2 * HBARC ** 2)
        h = 1e-5 * rho
        _, _, mu_p1, _, _ = eos_zero_T(p, rho + h, 0.0)
        _, _, mu_m1, _, _ = eos_zero_T(p, rho - h, 0.0)
        dmu_drho = (mu_p1 - mu_m1) / (2.0 * h)
        F0 = N0 * dmu_drho - 1.0
        g0 = 2.0 * (C["C0_s"] + C["C1_s"]) + 2.0 * (C["C0_sT"] + C["C1_sT"]) * kF * kF
        G0 = N0 * g0
        G1 = -2.0 * N0 * (C["C0_sT"] + C["C1_sT"]) * kF * kF
        F1 = 3.0 * (m_star / M_N_AVG - 1.0)
        return {"N0": N0, "m_star_over_m": m_star / M_N_AVG, "F0": F0, "F1": F1, "G0": G0, "G1": G1}
    raise ValueError(matter)


def saturation_properties(p: SkyrmeParams) -> dict[str, float]:
    """Compute infinite nuclear matter saturation properties at T=0."""
    rho0 = optimize.minimize_scalar(
        lambda r: eos_zero_T(p, r, 0.5)[0], bounds=(0.12, 0.19), method="bounded", options={"xatol": 1e-8}
    ).x
    E0, _, _, _, ms_over_m = eos_zero_T(p, rho0, 0.5)
    h = 1e-4
    ep, _, _, _, _ = eos_zero_T(p, rho0 + h, 0.5)
    em, _, _, _, _ = eos_zero_T(p, rho0 - h, 0.5)
    K0 = 9.0 * rho0 * rho0 * (ep - 2.0 * E0 + em) / (h * h)

    def S_of_rho(r: float) -> float:
        eps = 1e-3
        e_p, _, _, _, _ = eos_zero_T(p, r, 0.5 + eps)
        e_m, _, _, _, _ = eos_zero_T(p, r, 0.5 - eps)
        e_0, _, _, _, _ = eos_zero_T(p, r, 0.5)
        return (e_p - 2.0 * e_0 + e_m) / (8.0 * eps * eps)

    J0 = S_of_rho(rho0)
    Sp = S_of_rho(rho0 + h)
    Sm = S_of_rho(rho0 - h)
    L0 = 3.0 * rho0 * (Sp - Sm) / (2.0 * h)
    Ksym = 9.0 * rho0 * rho0 * (Sp - 2.0 * J0 + Sm) / (h * h)
    # Isovector effective mass at saturation: m_v*/m = 1 / (1 + 2m/hbar^2 * (C0_tau - C1_tau) * rho0)
    C = skyrme_C(p, rho0)
    mv_over_m = HBAR2_2M / (HBAR2_2M + (C["C0_tau"] - C["C1_tau"]) * rho0)
    return {
        "rho0": rho0, "E0": E0, "K0": K0, "J0": J0, "L0": L0, "Ksym": Ksym,
        "ms0_over_m": ms_over_m, "mv0_over_m": mv_over_m,
    }


def lepton_density(mu: float, T: float, m_l: float) -> float:
    """Net relativistic lepton number density n_{l-} - n_{l+} [fm^-3] (g=2)."""
    if m_l < 1.0 and abs(mu / T) < 50.0:
        # Ultrarelativistic exact analytic check? Use quadrature for exact mass!
        pass
    x_gl, w_gl = _FD_X_GL, _FD_W_GL
    p_max = max(mu, 0.0) + 45.0 * T
    # Split at max(0, mu)
    def int_seg(a, b, sign):
        p = 0.5 * (b - a) * (x_gl + 1.0) + a
        w = 0.5 * (b - a) * w_gl
        E = np.sqrt(p * p + m_l * m_l)
        arg = (E - sign * mu) / T
        f = np.where(arg > 700.0, 0.0, np.where(arg < -700.0, 1.0, 1.0 / (np.exp(np.clip(arg, -700, 700)) + 1.0)))
        return float(np.sum(w * p * p * f))

    p0 = math.sqrt(max(mu * mu - m_l * m_l, 0.0)) if mu > m_l else 0.0
    p0a = math.sqrt(max(mu * mu - m_l * m_l, 0.0)) if mu < -m_l else 0.0
    n_minus = int_seg(0.0, p0, 1.0) + int_seg(p0, p0 + 45.0 * T, 1.0)
    n_plus = int_seg(0.0, p0a, -1.0) + int_seg(p0a, p0a + 45.0 * T, -1.0)
    return (n_minus - n_plus) / (math.pi * math.pi * (HBARC ** 3))


def solve_mu_lepton(n_l: float, T: float, m_l: float = M_E) -> float:
    """Solve for relativistic lepton chemical potential mu_l [MeV] given net density n_l [fm^-3]."""
    if abs(n_l) < 1e-30:
        return 0.0
    # Estimate ultrarelativistic guess
    mu_g = math.copysign((3.0 * math.pi * math.pi * abs(n_l)) ** (1.0 / 3.0) * HBARC, n_l)
    lo = min(mu_g - 5.0 * T - m_l, -5.0 * T - m_l)
    hi = max(mu_g + 5.0 * T + m_l, 5.0 * T + m_l)
    while lepton_density(lo, T, m_l) > n_l:
        lo -= max(50.0, abs(lo))
    while lepton_density(hi, T, m_l) < n_l:
        hi += max(50.0, abs(hi))
    return optimize.brentq(lambda m: lepton_density(m, T, m_l) - n_l, lo, hi, xtol=1e-10, rtol=1e-10)


def fermi_occ(E: np.ndarray | float, mu: float, T: float):
    arg = (E - mu) / T
    if np.ndim(arg) == 0:
        if arg > 700.0:
            return 0.0
        if arg < -700.0:
            return 1.0
        return 1.0 / (math.exp(arg) + 1.0)
    out = np.empty_like(arg, dtype=float)
    hi = arg > 700.0
    lo = arg < -700.0
    mid = ~(hi | lo)
    out[hi] = 0.0
    out[lo] = 1.0
    out[mid] = 1.0 / (np.exp(arg[mid]) + 1.0)
    return out


def _self_test() -> None:
    print("=== skyrme_eos.py self-test ===")
    for name in ("Sky3", "Sky4", "Sky3s", "Sky4s", "SLy4", "SLy5", "BSk20"):
        p = get_skyrme(name)
        sat = saturation_properties(p)
        lp_snm = landau_parameters(p, 0.16, "SNM")
        lp_pnm = landau_parameters(p, 0.16, "PNM")
        print(
            f"{name:6s}: rho0={sat['rho0']:.4f} E0={sat['E0']:.2f} K0={sat['K0']:.1f} "
            f"J0={sat['J0']:.2f} L0={sat['L0']:.1f} Ksym={sat['Ksym']:.1f} "
            f"ms*={sat['ms0_over_m']:.4f} mv*={sat['mv0_over_m']:.4f} | "
            f"0.16: G0={lp_snm['G0']:+.3f} G0'={lp_snm['G0p']:+.3f} G0(PNM)={lp_pnm['G0']:+.3f}"
        )

    # Thermodynamic consistency at finite T
    print("\n--- Thermodynamic consistency check (T=12 MeV, rho=0.12 fm^-3, Yp=0.25) ---")
    for name in ("Sky3s", "SLy4", "BSk20"):
        p = get_skyrme(name)
        rho, T, Yp = 0.12, 12.0, 0.25
        st = compute_eos(p, rho, T, Yp)
        h = 1e-6
        stp = compute_eos(p, rho + h, T, Yp)
        stm = compute_eos(p, rho - h, T, Yp)
        P_fd = rho * rho * (stp.free_energy_per_A - stm.free_energy_per_A) / (2.0 * h)
        # mu_n = d f / d rho_n at fixed rho_p, T
        stnp = compute_eos(p, rho + h, T, (rho * Yp) / (rho + h))
        stnm = compute_eos(p, rho - h, T, (rho * Yp) / (rho - h))
        mun_fd = (stnp.rho * stnp.free_energy_per_A - stnm.rho * stnm.free_energy_per_A) / (2.0 * h)
        stpp = compute_eos(p, rho + h, T, (rho * Yp + h) / (rho + h))
        stpm = compute_eos(p, rho - h, T, (rho * Yp - h) / (rho - h))
        mup_fd = (stpp.rho * stpp.free_energy_per_A - stpm.rho * stpm.free_energy_per_A) / (2.0 * h)
        # s = -df/dT
        stTp = compute_eos(p, rho, T + 1e-5, Yp)
        stTm = compute_eos(p, rho, T - 1e-5, Yp)
        s_fd = -(stTp.free_energy_per_A - stTm.free_energy_per_A) / 2e-5
        print(
            f"{name:6s}: |dP|/P={abs(st.pressure-P_fd)/abs(st.pressure):.2e}  "
            f"|dmun|={abs(st.mu_n-mun_fd):.2e}  |dmup|={abs(st.mu_p-mup_fd):.2e}  "
            f"|ds|/s={abs(st.entropy_per_A-s_fd)/st.entropy_per_A:.2e}  "
            f"vFn/c(0.32)={compute_eos(p,0.32,10.0,0.05).vFn_over_c:.3f}"
        )


if __name__ == "__main__":
    _self_test()
