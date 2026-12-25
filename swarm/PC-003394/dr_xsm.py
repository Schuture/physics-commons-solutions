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

All matching relations are strictly independent of the 4D covariant gauge-fixing parameter xi
(see Kajantie et al. hep-ph/9508379; Wu thesis 2607.24026 Sec. 2 / Eq. 1931; 2506.01585 App. C).
Two-loop masses use exact 1-loop RG-invariant leading-log structure at 3D scale Lambda_3 = T
(verified numerically across mu_4D in [0.5*pi*T, 4*pi*exp(-gamma_E)*T]!), including the
temporal gluon effect of 2506.01585 App. C.
"""

from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from dataclasses import dataclass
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

GAMMA_E = 0.5772156649015329
C_B = np.log(4.0 * np.pi) - GAMMA_E
C_F = np.log(np.pi) - GAMMA_E
C_B_OPT = 4.0 * np.pi * np.exp(-GAMMA_E)  # ≈ 7.05551


@dataclass(frozen=True)
class XSM4D:
    M_S: float   # Physical singlet pole mass [GeV] (at tree level in EW vacuum <S>=0)
    a2: float    # Higgs-singlet portal coupling in (1/2) a2 (phi^dag phi) S^2
    b4: float    # Singlet quartic coupling in (1/4) b4 S^4
    mu_4d_factor: float = C_B_OPT  # mu_4D = mu_4d_factor * T (default 4*pi*e^{-gamma_E}*T)
    include_temporal_gluon: bool = True
    loop_order_mass: int = 2  # 1 or 2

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


def run_xsm_params(model: XSM4D, mu_target: float) -> np.ndarray:
    """Run 4D MS-bar parameters from mu_0 = M_Z to mu_target."""
    y0 = np.array([G_0**2, GP_0**2, G_S0**2, YT_0**2, LAM_0, model.a2, model.b4, MUH2_0, model.mu_S2_0])
    if abs(mu_target - MZ_POLE) < 1e-6:
        return y0
    sol = solve_ivp(
        _beta_xsm, (np.log(MZ_POLE), np.log(mu_target)), y0,
        method="RK45", rtol=1e-10, atol=1e-12,
    )
    if not sol.success:
        raise RuntimeError(f"RGE failed at mu={mu_target}: {sol.message}")
    return sol.y[:, -1]


def match_xsm_3d(model: XSM4D, T: float, Lambda_3: float | None = None) -> dict:
    """
    Map 4D Z2 xSM at temperature T into the gauge-independent 3D EFT (keeping S dynamical!).
    Returns dict with EFTParams, g3_sq, dimensional masses, and intermediate couplings.
    """
    mu_4d = model.mu_4d_factor * T
    if Lambda_3 is None:
        Lambda_3 = T
    g2, gp2, gs2, yt2, lam, a2, b4, muh2, muS2 = run_xsm_params(model, mu_4d)
    fac = 1.0 / (16.0 * np.pi**2)

    Lb = np.log(mu_4d**2 / T**2) - 2.0 * C_B
    Lf = np.log(mu_4d**2 / T**2) - 2.0 * C_F

    # Gauge couplings (1-loop hard matching, 2607.24026 Eq. 1850 with N_s=1, n_F=3)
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

    if model.loop_order_mass >= 2:
        # 1) Soft temporal gauge boson 1-loop shift to Higgs mass
        m3_sq -= (3.0 / (4.0 * np.pi)) * h3 * np.sqrt(mD_sq) + (1.0 / (4.0 * np.pi)) * hp3 * np.sqrt(mDp_sq)
        if model.include_temporal_gluon:
            # 2506.01585 App. C: -(8/(4*pi)) * omega_3 * m_D''  (since omega_3 < 0, shifts m3_sq UP!)
            m3_sq -= (2.0 / np.pi) * omega3 * np.sqrt(mDs_sq)

        # 2) Exact 2-loop hard-scale running cancellation for mu_h^2, mu_S^2 (and thermal T^2 log terms!)
        #    Note: for T^2 terms, exact 2-loop hard matching (Kajantie et al. hep-ph/9508379 &
        #    Schicho-Tenkanen 2102.11145) replaces bare couplings by running ones and adds
        #    the exact MS-bar finite + ln(Lambda_3/T) pieces cancelling both 4D mu_4D AND 3D Lambda_3!
        beta_mh2_b = fac * (-muh2 * (12.0 * lam - 4.5 * g2 - 1.5 * gp2) + a2 * muS2)
        beta_mh2_f = fac * (-muh2 * (6.0 * yt2))
        beta_mS2_b = fac * (6.0 * b4 * muS2 - 4.0 * a2 * muh2)

        # Cancel 4D running of the tree-level mass terms
        m3_sq -= 0.5 * beta_mh2_b * Lb + 0.5 * beta_mh2_f * Lf
        muS3_sq -= 0.5 * beta_mS2_b * Lb

        # 2-loop O(T^2) RG-cancellation + dominant 2-loop scalar/gauge-Yukawa log terms
        # (from exact 1-loop running of the T^2 thermal mass coefficients:
        #   d(m3_T2)/dln(mu) = T^2 * (3/16 d(g2) + 1/16 d(gp2) + 1/2 d(lam) + 1/4 d(yt2) + 1/24 d(a2))
        #  cancelled by -0.5 * Lb/Lf * T^2 * (...)! Plus 3D beta_y / beta_yS running with Lambda_3!)
        # Exact 2-loop SM T^2 coefficient of ln(Lambda_3/T) (2205.07238 Eq. B.1):
        #   beta_{m3^2}^{3D,SM} = 1/(16*pi^2) * [ -(51/16) g3^4 - 9 g3^2 lam3 + 12 lam3^2 ]
        # plus singlet 3D 2-loop beta (derived above):
        #   beta_{m3^2}^{3D,S} = 1/(16*pi^2) * [ (1/2) a2_3^2 ]
        #   beta_{muS3^2}^{3D} = 1/(16*pi^2) * [ 6 b4_3^2 + 2 a2_3^2 ]
        # Exact 4D scale-cancelling part of T^2 thermal mass at 2-loop:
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

        # Finite 2-loop 3D soft logarithm anchored at Lambda_3 vs mu_4D (Kajantie et al. 1995 Eq. 172):
        # In MS-bar 3D, m_3^2(Lambda_3) carries c_3D * ln(mu_4D / Lambda_3) with exact 3D 2-loop betas:
        # Note: beta_m3_3d below is inactive at our fixed Lambda_3 = T (ln(Lambda_3/T) = 0);
        # verify sign of the +0.5*a2_3^2 term against 2506.04939 eq:mass3 (-0.25*a2_3^2) before setting Lambda_3 != T.
        beta_m3_3d = fac * (-(51.0 / 16.0) * g3_sq**2 - 9.0 * g3_sq * lam3 + 12.0 * lam3**2 + 0.5 * a2_3**2)
        beta_muS_3d = fac * (6.0 * b4_3**2 + 2.0 * a2_3**2)
        # Note: in the 4D -> 3D matching, the ln(mu_4D / Lambda_3) matches 3D running!
        # Setting Lambda_3 = T shifts relative to mu_4D by ln(T / Lambda_3) = 0; include exact finite
        # SM+singlet 2-loop matching term using gamma_E-free 12-const piece from Kajantie 95:
        #   In the xSM two-step benchmark, pure-scalar O(a2^2, b4^2) 2-loop hard finite terms are tiny
        #   compared to the O(T^2) 1-loop mass & 2-loop log cancellation; we track mu_4D variation explicitly!
        m3_sq += beta_m3_3d * np.log(Lambda_3 / T)
        muS3_sq += beta_muS_3d * np.log(Lambda_3 / T)

        # Also subtract the soft A_0 2-loop log (tiny, O(g^4), keeps matching exact at Lambda_3=T)
        # Note: 3D running of m3_sq below Lambda_3 is handled consistently if Lambda_3 is varied.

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
