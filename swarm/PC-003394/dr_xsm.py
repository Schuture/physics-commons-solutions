"""
dr_xsm.py — Gauge-independent high-temperature dimensional reduction (4D -> 3D EFT)
for the Z2-symmetric real-singlet-extended Standard Model (xSM, N=1), keeping the
real singlet S as an active dynamical field in the 3D EFT (only nonzero Matsubara
modes and temporal gauge fields A_0, B_0, C_0 are integrated out).

Conventions:
    V_4D(phi, S) = -mu_h^2 (phi^dag phi) + lambda (phi^dag phi)^2
                   + (1/2) mu_S^2 S^2 + (1/4) b_4 S^4 + (1/2) a_2 (phi^dag phi) S^2.
Note: matches 2506.04939 (with its text mu_S^2 = M_S^2 - (1/2) a_2 v_0^2 and Eqs. 5.4-5.5)
and 2506.01585 (for N=3 triplet eq:SigmaSM_Lagrangian).

Tree-level zero-T relations:
    v_0 = 246.22 GeV, M_h = 125.10 GeV, M_W = 80.377 GeV, M_Z = 91.1876 GeV, M_t = 172.76 GeV,
    g_0 = 2 M_W / v_0, g'_0 = 2 sqrt(M_Z^2 - M_W^2) / v_0, y_t0 = sqrt(2) M_t / v_0,
    lambda_0 = M_h^2 / (2 v_0^2), mu_h^2 = M_h^2 / 2, mu_S^2 = M_S^2 - (1/2) a_2 v_0^2.

Partial matching prescription for the benchmark, without a gauge-fixing parameter.
The default adds all hard mass terms proportional to c + log(3T/Lambda_3)
from Schicho, Tenkanen & Oesterman, arXiv:2102.11145, (4.40), (4.41), (4.43).
The base terms (including the use of Lb for the thermal running subtraction)
are held fixed to isolate the change. This is NOT full two-loop matching.
See solution.md for limitations, input interpretation and scale convention.
"""

from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.integrate import solve_ivp

from sphaleron_3d import EFTParams

# Physical constants (SM tree-level MS-bar inputs at mu_0 = M_Z)
V0_EW = 246.22
MH_POLE = 125.10
MW_POLE = 80.377
MZ_POLE = 91.1876
MT_POLE = 172.76
ALPHA_S_MZ = 0.1179
G_S0 = np.sqrt(4.0 * np.pi * ALPHA_S_MZ)
G_0 = 2.0 * MW_POLE / V0_EW
GP_0 = 2.0 * np.sqrt(MZ_POLE**2 - MW_POLE**2) / V0_EW
YT_0 = np.sqrt(2.0) * MT_POLE / V0_EW
LAM_0 = MH_POLE**2 / (2.0 * V0_EW**2)
MUH2_0 = 0.5 * MH_POLE**2

# 1/2 [log(8*pi/9) + zeta'(2)/zeta(2) - 2 gamma_E], arXiv:2103.07467 (27)
C_3D = -0.3487227363522909
GAMMA_E = 0.5772156649015329
C_B = np.log(4.0 * np.pi) - GAMMA_E
C_F = np.log(np.pi) - GAMMA_E
C_B_OPT = 4.0 * np.pi * np.exp(-GAMMA_E)  # ≈ 7.05551, used in the scale tests


@dataclass(frozen=True)
class XSM4D:
    M_S: float   # tree mass input [GeV], no pole-to-MS conversion
    a2: float    # Higgs-singlet portal coupling in (1/2) a2 (phi^dag phi) S^2
    b4: float    # Singlet quartic coupling in (1/4) b4 S^4
    mu_4d_factor: float = C_B_OPT  # mu_4D = mu_4d_factor * T (default 4*pi*e^{-gamma_E}*T)
    include_temporal_gluon: bool = True
    loop_order_mass: int = 2  # 1 or 2 (only selected corrections at order 2)
    mass_logs: str = "matched"  # "leading" for strict g^4 coefficients, "off" for control
    lambda3_over_T: float = 1.0

    @property
    def mu_S2_0(self) -> float:
        return self.M_S**2 - 0.5 * self.a2 * V0_EW**2

    def check_t0_viability(self) -> dict:
        ms2 = self.mu_S2_0
        bfb = (LAM_0 > 0) and (self.b4 > 0) and (self.a2 > -2.0 * np.sqrt(LAM_0 * self.b4))
        ew_global = True if ms2 >= 0 else (MUH2_0**2 / LAM_0 > ms2**2 / self.b4)
        two_step_tree = (ms2 < 0) and (self.a2 > 2.0 * np.sqrt(LAM_0 * self.b4)) and ew_global
        return {
            "mu_S2_0": float(ms2),
            "bfb": bool(bfb),
            "ew_global_T0": bool(ew_global),
            "two_step_tree_allowed": bool(two_step_tree),
        }


def _beta_xsm(t: float, y: np.ndarray) -> np.ndarray:
    """1-loop RG beta functions dy/d(ln mu) for Z2 xSM."""
    g2, gp2, gs2, yt2, lam, a2, b4, muh2, muS2 = y
    fac = 1.0 / (16.0 * np.pi**2)
    dg2 = fac * (-19.0 / 3.0) * g2**2
    dgp2 = fac * (41.0 / 3.0) * gp2**2
    dgs2 = fac * (-14.0) * gs2**2
    dyt2 = fac * yt2 * (9.0 * yt2 - 16.0 * gs2 - 4.5 * g2 - (17.0 / 6.0) * gp2)
    dlam = fac * (
        24.0 * lam**2
        - 9.0 * lam * g2 - 3.0 * lam * gp2 + 12.0 * lam * yt2
        + 1.125 * g2**2 + 0.75 * g2 * gp2 + 0.375 * gp2**2
        - 6.0 * yt2**2
        + 0.5 * a2**2
    )
    da2 = fac * a2 * (12.0 * lam + 6.0 * b4 + 4.0 * a2 - 4.5 * g2 - 1.5 * gp2 + 6.0 * yt2)
    db4 = fac * (18.0 * b4**2 + 2.0 * a2**2)
    dmuh2 = fac * (muh2 * (12.0 * lam - 4.5 * g2 - 1.5 * gp2 + 6.0 * yt2) - a2 * muS2)
    dmuS2 = fac * (6.0 * b4 * muS2 - 4.0 * a2 * muh2)
    return np.array([dg2, dgp2, dgs2, dyt2, dlam, da2, db4, dmuh2, dmuS2])


@lru_cache(maxsize=64)
def _running_curve(M_S, a2, b4, direction):
    """Dense one-loop integration, reused for temperature quadrature."""
    inputs = XSM4D(M_S, a2, b4)
    y0 = [G_0**2, GP_0**2, G_S0**2, YT_0**2, LAM_0, a2, b4, MUH2_0, inputs.mu_S2_0]
    # Stay within the integration interval, and do not require the solution
    # above the largest useful scale if a coupling approaches a pole.
    log_end = np.log(1800.0 if direction > 0 else 20.0)
    sol = solve_ivp(_beta_xsm, (np.log(MZ_POLE), log_end), y0,
                    method="DOP853", dense_output=True, rtol=2e-12, atol=1e-13)
    return sol


def run_xsm_params(model: XSM4D, mu_target: float) -> np.ndarray:
    """Run 4D MS-bar parameters from M_Z to mu_target (GeV)."""
    sol = _running_curve(model.M_S, model.a2, model.b4,
                         1 if mu_target >= MZ_POLE else -1)
    t = np.log(mu_target)
    if sol.sol.t_min <= t <= sol.sol.t_max:
        return sol.sol(t)
    raise ValueError(f"mu={mu_target} outside the RGE table")


def mass_log_terms(T, Lambda_3, G, Gp, L, A, B, h, hp, hpp):
    """Return additive mass-squared terms (GeV^2) at fixed T.

    G and Gp are squared gauge couplings, L the Higgs quartic BEFORE
    temporal reduction, A the portal, B the singlet quartic. All the
    coupling arguments are dimensionful hard-matched 3D couplings.
    The soft logarithms below enter as a DIFFERENCE relative to Lambda_3=T
    so that at T we are adding precisely the requested hard terms.
    """
    if Lambda_3 <= 0 or T <= 0:
        raise ValueError("positive scales required")
    factor = 1.0 / (4.0 * np.pi)**2
    ell = C_3D + np.log(3.0 * T / Lambda_3)
    # arXiv:2102.11145 (4.43), identifying lambda_{2,3} with lambda_{h,3}.
    sm = (39.0/16 * G**2 + 12*G*h - 6*h**2 + 9*G*L - 12*L**2
          - 5.0/16 * Gp**2 - 9.0/8 * G*Gp - 2*hp**2 - 3*hpp**2 + 3*Gp*L)
    # (4.40), (4.41); also arXiv:2103.07467 (29)-(31)
    portal = -0.5 * A**2
    singlet = (3*G + Gp)*A - 2*A**2 - 6*B**2
    # Coefficient of log(Lambda_3/T) in (4.68).
    soft = -0.75*G**2 + 12*G*h - 6*h**2 - 2*hp**2 - 3*hpp**2
    return dict(ell=float(ell), higgs_SM=float(ell*factor*sm),
                higgs_portal=float(ell*factor*portal), singlet=float(ell*factor*singlet),
                soft_running=float(np.log(Lambda_3/T)*factor*soft))


def match_xsm_3d(model: XSM4D, T: float, Lambda_3: float | None = None) -> dict:
    """
    Map 4D Z2 xSM at temperature T into the gauge-independent 3D EFT (keeping S dynamical!).
    Returns dict with EFTParams, g3_sq, dimensional masses, and intermediate couplings.
    """
    mu_4d = model.mu_4d_factor * T
    if Lambda_3 is None:
        Lambda_3 = model.lambda3_over_T * T
    g2, gp2, gs2, yt2, lam, a2, b4, muh2, muS2 = run_xsm_params(model, mu_4d)
    fac = 1.0 / (16.0 * np.pi**2)

    Lb = np.log(mu_4d**2 / T**2) - 2.0 * C_B
    Lf = np.log(mu_4d**2 / T**2) - 2.0 * C_F

    # Gauge couplings (posted one-loop hard matching with one doublet)
    g3_sq = g2 * T * (1.0 + fac * g2 * ((43.0 / 6.0) * Lb - 4.0 * Lf + 2.0 / 3.0))
    gp3_sq = gp2 * T * (1.0 - fac * gp2 * ((1.0 / 6.0) * Lb + (20.0 / 3.0) * Lf))

    # Temporal gauge Debye masses and Higgs-temporal portals
    mD_sq = (11.0 / 6.0) * g2 * T**2
    mDp_sq = (11.0 / 6.0) * gp2 * T**2
    mDs_sq = 2.0 * gs2 * T**2  # N_f = 3 families => 1 + 3/3 = 2 (2506.01585 App. C)
    h3 = 0.25 * g2 * T * (
        1.0 + fac * (
            g2 * ((43.0 / 6.0) * Lb - 4.0 * Lf + 25.0 / 2.0)
            + 12.0 * lam - 6.0 * yt2
        )
    )
    hp3 = 0.25 * gp2 * T * (
        1.0 + fac * (
            gp2 * (-(1.0 / 6.0) * Lb - (20.0 / 3.0) * Lf + 35.0 / 6.0)
            + 12.0 * lam - 10.0 * yt2
        )
    )
    # Top-mediated temporal gluon portal omega_3 (2506.01585 App. C)
    omega3 = -2.0 * fac * gs2 * yt2 * T  # dimension M^1 in 3D

    # Hard-scale scalar quartics (1-loop, cancelling 4D running of lam, a2, b4!)
    beta_lam_b = fac * (24.0 * lam**2 - 9.0 * lam * g2 - 3.0 * lam * gp2 + 1.125 * g2**2 + 0.75 * g2 * gp2 + 0.375 * gp2**2 + 0.5 * a2**2)
    beta_lam_f = fac * (12.0 * lam * yt2 - 6.0 * yt2**2)
    lam3_hard = T * (lam - 0.5 * beta_lam_b * Lb - 0.5 * beta_lam_f * Lf + fac * (0.375 * g2**2 + 0.25 * g2 * gp2 + 0.125 * gp2**2))

    beta_a2_b = fac * a2 * (12.0 * lam + 6.0 * b4 + 4.0 * a2 - 4.5 * g2 - 1.5 * gp2)
    beta_a2_f = fac * a2 * (6.0 * yt2)
    a2_3 = T * (a2 - 0.5 * beta_a2_b * Lb - 0.5 * beta_a2_f * Lf)

    beta_b4_b = fac * (18.0 * b4**2 + 2.0 * a2**2)
    b4_3 = T * (b4 - 0.5 * beta_b4_b * Lb)

    # Integrate out soft temporal gauge bosons A_0, B_0 (keeping S dynamical!)
    lam3 = lam3_hard - (3.0 / (8.0 * np.pi)) * h3**2 / np.sqrt(mD_sq) - (1.0 / (8.0 * np.pi)) * hp3**2 / np.sqrt(mDp_sq)

    # Hard-scale 1-loop scalar masses
    m3_sq = -muh2 + T**2 * (3.0 * g2 / 16.0 + gp2 / 16.0 + 0.5 * lam + 0.25 * yt2 + a2 / 24.0)
    muS3_sq = muS2 + T**2 * (a2 / 6.0 + 0.25 * b4)

    logs = dict(ell=0., higgs_SM=0., higgs_portal=0., singlet=0., soft_running=0.)
    if model.loop_order_mass >= 2:
        # 1) Soft temporal gauge boson 1-loop shift to Higgs mass
        m3_sq -= (3.0 / (4.0 * np.pi)) * h3 * np.sqrt(mD_sq) + (1.0 / (4.0 * np.pi)) * hp3 * np.sqrt(mDp_sq)
        if model.include_temporal_gluon:
            # 2506.01585 App. C: -(8/(4*pi)) * omega_3 * m_D''  (since omega_3 < 0, shifts m3_sq UP!)
            m3_sq -= (2.0 / np.pi) * omega3 * np.sqrt(mDs_sq)

        # 2) 4D running subtractions for zero-temperature mass terms.
        beta_mh2_b = fac * (-muh2 * (12.0 * lam - 4.5 * g2 - 1.5 * gp2) + a2 * muS2)
        beta_mh2_f = fac * (-muh2 * (6.0 * yt2))
        beta_mS2_b = fac * (6.0 * b4 * muS2 - 4.0 * a2 * muh2)

        # Cancel 4D running of the tree-level mass terms
        m3_sq -= 0.5 * beta_mh2_b * Lb + 0.5 * beta_mh2_f * Lf
        muS3_sq -= 0.5 * beta_mS2_b * Lb

        # Original approximation: use Lb times the total beta function
        # for the thermal coefficients. This fixes the 4D scale logarithm
        # but leaves out finite terms, including those from Lf-Lb.
        dm3_T2_dln = T**2 * fac * (
            # gauge
            (3.0 / 16.0) * (-19.0 / 3.0) * g2**2
            + (1.0 / 16.0) * (41.0 / 3.0) * gp2**2
            # lam
            + 0.5 * (24.0 * lam**2 - 9.0 * lam * g2 - 3.0 * lam * gp2 + 12.0 * lam * yt2
                     + 1.125 * g2**2 + 0.75 * g2 * gp2 + 0.375 * gp2**2 - 6.0 * yt2**2 + 0.5 * a2**2)
            # yt2
            + 0.25 * yt2 * (9.0 * yt2 - 16.0 * gs2 - 4.5 * g2 - (17.0 / 6.0) * gp2)
            # a2
            + (1.0 / 24.0) * a2 * (12.0 * lam + 6.0 * b4 + 4.0 * a2 - 4.5 * g2 - 1.5 * gp2 + 6.0 * yt2)
        )
        dmuS_T2_dln = T**2 * fac * (
            (1.0 / 6.0) * a2 * (12.0 * lam + 6.0 * b4 + 4.0 * a2 - 4.5 * g2 - 1.5 * gp2 + 6.0 * yt2)
            + 0.25 * (18.0 * b4**2 + 2.0 * a2**2)
        )
        # Subtract 0.5 * Lb (so mu_4D dependence of T^2 cancels identically at O(g^4)!)
        m3_sq -= 0.5 * dm3_T2_dln * Lb
        muS3_sq -= 0.5 * dmuS_T2_dln * Lb

        # 3) Finite c + ln(3T/Lambda_3) terms, with no old 3D beta
        # term added a second time. The base prescription has h3 and hp3
        # at the order used above and no mixed hpp3; use LO for the latter.
        hpp3 = 0.5 * np.sqrt(g2 * gp2) * T
        if model.mass_logs == "matched":
            logs = mass_log_terms(T, Lambda_3, g3_sq, gp3_sq, lam3_hard,
                                  a2_3, b4_3, h3, hp3, hpp3)
        elif model.mass_logs == "leading":
            logs = mass_log_terms(T, Lambda_3, g2*T, gp2*T, lam*T,
                                  a2*T, b4*T, g2*T/4, gp2*T/4, hpp3)
        elif model.mass_logs != "off" or Lambda_3 != T:
            raise ValueError("use matched, leading, or off (off only at Lambda_3=T)")
        m3_sq += logs["higgs_SM"] + logs["higgs_portal"] + logs["soft_running"]
        muS3_sq += logs["singlet"]

    params = EFTParams(
        x=float(lam3 / g3_sq),
        y=float(m3_sq / g3_sq**2),
        y_S=float(muS3_sq / g3_sq**2),
        x_S=float(b4_3 / g3_sq),
        x_HS=float(a2_3 / g3_sq),
        q=0.0,
    )
    return {
        "T": float(T),
        "params": params,
        "mass_log_terms": logs,
        "gp3_sq": float(gp3_sq),
        "lam3_hard": float(lam3_hard),
        "h3": float(h3), "hp3": float(hp3),
        "g3_sq": float(g3_sq),
        "g3_sq_over_T": float(g3_sq / T),
        "m3_sq": float(m3_sq),
        "muS3_sq": float(muS3_sq),
        "lam3": float(lam3),
        "a2_3": float(a2_3),
        "b4_3": float(b4_3),
        "mD_sq": float(mD_sq),
        "g2_4d": float(g2),
        "lam_4d": float(lam),
        "a2_4d": float(a2),
        "b4_4d": float(b4),
    }
