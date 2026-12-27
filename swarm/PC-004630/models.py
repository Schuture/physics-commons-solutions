"""
Near-threshold J/psi photoproduction amplitudes, form-factor parametrizations
(dipole/tripole and conformal z-expansion), and exact kinematics in a common
MSbar(mu = 2.0 GeV) renormalization convention.

Implemented reaction-theory models:
  1. LO GPD (Guo, Ji, Liu, Yang, PRD 108, 034003, 2023 [arXiv:2305.06992])
     - Both leading-Mellin-moment (C_g = 1, alpha_s = 0.3) and leading-conformal-moment (C_g = 5/4)
  2. NLO GPD (Guo, Yuan, Zhao, PRL 135, 111902, 2025 [arXiv:2501.10532])
     - Exact NLO quark + gluon Wilson coefficients + exact 2-loop N=2 singlet evolution
       from common MSbar(mu_0 = 2.0 GeV) to factorization scale mu_F.
  3. Holographic QCD (Mamo & Zahed, PRD 106, 086004, 2022 [arXiv:2204.08857] Eq. III.31
     and PRD 101, 086003, 2020 [arXiv:1910.04707] Eq. VIII.58)
     - Supports both fixed normalization N*e and marginalized nuisance normalization.
  4. Optional open-charm coupled-channel cusp perturbation (S-wave Lambda_c D / Lambda_c D*
     Flatte/threshold cusp near E_gamma ~ 8.74, 9.38 GeV; cf. Du et al. 2009.08345, JPAC 2305.01449).
"""

from __future__ import annotations
import numpy as np
from evolution import evolved_wilson_from_2gev

# Physical constants (PDG 2024/2026)
MN = 0.938272088      # Proton mass [GeV]
MV = 3.096900         # J/psi mass [GeV]
MPI_PHYS = 0.1349768  # Neutral pion mass [GeV] (physical threshold t_cut = 4 m_pi^2)
MPI_HACKETT = 0.169   # Hackett et al. (2310.08484) lattice pion mass [GeV]
ALPHA_EM = 1.0 / 137.035999084
E2_EM = 4.0 * np.pi * ALPHA_EM
EQ_CHARM = 2.0 / 3.0
PSI_NR2 = 1.0952 / (4.0 * np.pi)   # |psi_NR(0)|^2 [GeV^3], Eichten & Quigg / Guo et al.
GEV2_TO_NB = 0.389379372e6         # (hbar*c)^2 in nb * GeV^2
HBARC_FM = 0.1973269804            # hbar*c [GeV * fm]

# Open-charm thresholds (GeV)
M_LAMBDAC = 2.28646
M_D0 = 1.86484
M_DSTAR0 = 2.00685
W_TH_LCD = M_LAMBDAC + M_D0        # 4.1513 GeV -> E_gamma = 8.71 GeV
W_TH_LCDSTAR = M_LAMBDAC + M_DSTAR0  # 4.2933 GeV -> E_gamma = 9.35 GeV


# =====================================================================
# Kinematics
# =====================================================================
def w2_from_eg(eg: np.ndarray | float) -> np.ndarray | float:
    return MN**2 + 2.0 * MN * np.asarray(eg, dtype=float)


def t_limits(eg: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
    """Return (-t_min, -t_max) > 0 for gamma p -> J/psi p at lab photon energy E_gamma [GeV]."""
    s = w2_from_eg(eg)
    p_in = (s - MN**2) / (2.0 * np.sqrt(s))
    lam = (s - (MV + MN) ** 2) * (s - (MV - MN) ** 2)
    p_out = np.sqrt(np.maximum(lam, 0.0)) / (2.0 * np.sqrt(s))
    E_out = (s + MV**2 - MN**2) / (2.0 * np.sqrt(s))
    # t = MV^2 - 2*p_in*(E_out - p_out*cos theta)
    mt_min = 2.0 * p_in * (E_out - p_out) - MV**2
    mt_max = 2.0 * p_in * (E_out + p_out) - MV**2
    return mt_min, mt_max


def xi_lightfront(eg: np.ndarray | float, mt: np.ndarray | float) -> np.ndarray:
    """
    Exact light-front skewness xi = -(Delta . q) / ((P + P') . q)
    used in Guo et al. (2103.11506, 2305.06992, 2501.10532) and CLAS12 (2602.22128).
    Here mt = -t > 0.
    """
    s = w2_from_eg(eg)
    t = -np.asarray(mt, dtype=float)
    return (MV**2 - t) / (2.0 * (s - MN**2) - MV**2 + t)


def eta_holographic(eg: np.ndarray | float, mt: np.ndarray | float) -> np.ndarray:
    """Holographic skewness eta = M_V^2 / (2*(s - M_N^2) - M_V^2 + t) from Mamo & Zahed (2204.08857 Eq. III.33)."""
    s = w2_from_eg(eg)
    t = -np.asarray(mt, dtype=float)
    return MV**2 / (2.0 * (s - MN**2) - MV**2 + t)


# =====================================================================
# Form-factor parametrizations (all evaluated at spacelike t = -mt <= 0)
# =====================================================================
def multipole_ff(mt: np.ndarray | float, f0: float, mass: float, power: int) -> np.ndarray:
    """F(t) = f0 / (1 + (-t) / mass^2)^power."""
    mt_arr = np.asarray(mt, dtype=float)
    return f0 / (1.0 + mt_arr / (mass**2)) ** power


def multipole_deriv_at_0(f0: float, mass: float, power: int) -> float:
    """dF/dt|_{t=0} = power * f0 / mass^2  [GeV^-2]."""
    return float(power * f0 / (mass**2))


def z_variable(mt: np.ndarray | float, mpi: float = MPI_HACKETT, t_max_opt: float = 2.0) -> np.ndarray:
    """
    Conformal mapping variable z(t) from Hill & Paz (PRD 82, 113005, 2010) and Hackett et al. (2310.08484):
        z(t) = (sqrt(t_cut - t) - sqrt(t_cut - t_0)) / (sqrt(t_cut - t) + sqrt(t_cut - t_0)),
    where t = -mt <= 0, t_cut = 4 m_pi^2, and t_0 = t_cut * (1 - sqrt(1 + t_max_opt^2 / t_cut))
    (note: Hackett et al. 2310.08484 Eq. S22 uses (2 GeV)^2 / t_cut -> t_max_opt = 2.0 GeV).
    """
    t = -np.asarray(mt, dtype=float)
    t_cut = 4.0 * mpi**2
    t0 = t_cut * (1.0 - np.sqrt(1.0 + (t_max_opt**2) / t_cut))
    s_t = np.sqrt(t_cut - t)
    s_0 = np.sqrt(t_cut - t0)
    return (s_t - s_0) / (s_t + s_0)


def dz_dt_at_0(mpi: float = MPI_HACKETT, t_max_opt: float = 2.0) -> float:
    """Exact analytic derivative dz/dt evaluated at t = 0 [GeV^-2]."""
    t_cut = 4.0 * mpi**2
    t0 = t_cut * (1.0 - np.sqrt(1.0 + (t_max_opt**2) / t_cut))
    s_t = np.sqrt(t_cut)
    s_0 = np.sqrt(t_cut - t0)
    # z(t) = (s_t - s_0)/(s_t + s_0), ds_t/dt = -1/(2 s_t), dz/ds_t = 2 s_0 / (s_t + s_0)^2
    return float(-s_0 / (s_t * (s_t + s_0) ** 2))


def zexp_ff(mt: np.ndarray | float, coeffs: np.ndarray, mpi: float = MPI_HACKETT, t_max_opt: float = 2.0) -> np.ndarray:
    """Evaluate F(t) = sum_{k=0}^{k_max} coeffs[k] * z(t)^k."""
    z = z_variable(mt, mpi=mpi, t_max_opt=t_max_opt)
    # Horner evaluation
    res = np.zeros_like(z, dtype=float)
    for c in reversed(coeffs):
        res = res * z + c
    return res


def zexp_ff_anchored(
    mt: np.ndarray | float,
    f0: float,
    a_higher: np.ndarray,
    mpi: float = MPI_HACKETT,
    t_max_opt: float = 2.0,
) -> np.ndarray:
    """
    Evaluate z-expansion anchored exactly to F(0) = f0:
        F(t) = f0 + sum_{k=1}^{k_max} a_k * (z(t)^k - z(0)^k).
    """
    z = z_variable(mt, mpi=mpi, t_max_opt=t_max_opt)
    z0 = float(z_variable(0.0, mpi=mpi, t_max_opt=t_max_opt))
    res = np.full_like(z, float(f0), dtype=float)
    zk = z.copy()
    z0k = z0
    for ak in a_higher:
        res = res + ak * (zk - z0k)
        zk = zk * z
        z0k = z0k * z0
    return res


def zexp_deriv_at_0(coeffs_or_higher: np.ndarray, anchored: bool = False, mpi: float = MPI_HACKETT, t_max_opt: float = 2.0) -> float:
    """Exact analytic dF/dt|_{t=0} for z-expansion."""
    z0 = float(z_variable(0.0, mpi=mpi, t_max_opt=t_max_opt))
    dz0 = dz_dt_at_0(mpi=mpi, t_max_opt=t_max_opt)
    arr = coeffs_or_higher if anchored else coeffs_or_higher[1:]
    df_dz = 0.0
    for k, ak in enumerate(arr, start=1):
        df_dz += k * ak * (z0 ** (k - 1))
    return float(df_dz * dz0)


def gluon_radii_fm(Ag0: float, dAg_dt0: float, Cg0: float) -> tuple[float, float]:
    """
    Gluon mass and scalar radii (fm) from Guo et al. (2305.06992 Eq. 11) / Duran et al. (2207.05212 Eqs. 1-2):
        <r_m^2>_g = (6 / A_g(0)) * (dA_g/dt|_{t=0} - C_g(0) / M_N^2)
        <r_s^2>_g = (6 / A_g(0)) * (dA_g/dt|_{t=0} - 3 C_g(0) / M_N^2).
    """
    rm2 = (6.0 / Ag0) * (dAg_dt0 - Cg0 / (MN**2))
    rs2 = (6.0 / Ag0) * (dAg_dt0 - 3.0 * Cg0 / (MN**2))
    rm = HBARC_FM * np.sqrt(max(rm2, 0.0))
    rs = HBARC_FM * np.sqrt(max(rs2, 0.0))
    return float(rm), float(rs)


def total_proton_radii_fm(dA_tot_dt0: float, C_tot0: float) -> tuple[float, float]:
    """
    Total proton mass and scalar radii (fm) (scale-independent; A_tot(0) = 1):
        <r_m^2> = 6 * dA/dt|_{t=0} - 6 * C(0) / M_N^2
        <r_s^2> = 6 * dA/dt|_{t=0} - 18 * C(0) / M_N^2.
    """
    rm2 = 6.0 * dA_tot_dt0 - 6.0 * C_tot0 / (MN**2)
    rs2 = 6.0 * dA_tot_dt0 - 18.0 * C_tot0 / (MN**2)
    return float(HBARC_FM * np.sqrt(max(rm2, 0.0))), float(HBARC_FM * np.sqrt(max(rs2, 0.0)))


# =====================================================================
# Reaction-theory differential cross sections d sigma / dt [nb / GeV^2]
# =====================================================================
def _gpd_prefactor_no_as2(eg: np.ndarray) -> np.ndarray:
    """Common prefactor of Eq. (2) in Guo et al. (2501.10532) without alpha_s^2."""
    s = w2_from_eg(eg)
    return (
        GEV2_TO_NB
        * (ALPHA_EM * EQ_CHARM**2) / (4.0 * (s - MN**2) ** 2)
        * (16.0 * np.pi) ** 2 / (3.0 * MV**3)
        * PSI_NR2
    )


def dsig_lo_gpd(
    eg: np.ndarray,
    mt: np.ndarray,
    Ag_t: np.ndarray,
    Cg_t: np.ndarray,
    Bg_t: np.ndarray | float = 0.0,
    alpha_s: float = 0.3,
    conformal_factor: float = 1.0,
) -> np.ndarray:
    """
    LO GPD differential cross section [nb/GeV^2] from Guo et al. (2305.06992 Eqs. 5-7).
    - conformal_factor = 1.0: Mellin-moment LO (as in 2305.06992 and CLAS12 2602.22128)
    - conformal_factor = 5/4: Conformal-moment LO (as in 2308.13006 and LO limit of 2501.10532).
    """
    t = -np.asarray(mt, dtype=float)
    xi = xi_lightfront(eg, mt)
    H = (2.0 * conformal_factor / xi**2) * (Ag_t + 4.0 * xi**2 * Cg_t)
    E = (2.0 * conformal_factor / xi**2) * (Bg_t - 4.0 * xi**2 * Cg_t)
    G2 = (1.0 - xi**2) * (H + E) ** 2 - 2.0 * E * (H + E) + (1.0 - t / (4.0 * MN**2)) * E**2
    return _gpd_prefactor_no_as2(eg) * (alpha_s**2) * G2


def dsig_nlo_gpd(
    eg: np.ndarray,
    mt: np.ndarray,
    Ag_2gev: np.ndarray,
    Cg_2gev: np.ndarray,
    Aq_2gev: np.ndarray,
    Cq_2gev: np.ndarray,
    Bg_2gev: np.ndarray | float = 0.0,
    Bq_2gev: np.ndarray | float = 0.0,
    mu_f: float = 1.5,
    mc: float = 1.5,
    as_2gev: float = 0.303,
    nf: int = 3,
    c_eff: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    NLO GPD differential cross section [nb/GeV^2] from Guo, Yuan, Zhao (PRL 135, 111902, 2025),
    taking GFFs directly at the common MSbar scale mu_0 = 2.0 GeV and evolving them via
    exact 2-loop N=2 singlet evolution to mu_f.

    Returns (dsig_dt, H_eff, E_eff) where H_eff = alpha_s * H, E_eff = alpha_s * E
    (so |G_eff|^2 already includes alpha_s^2).
    """
    if c_eff is None:
        c_eff = evolved_wilson_from_2gev(mu_f=mu_f, mu0=2.0, mc=mc, as_ref=as_2gev, nf=nf, order="NLO")
    cq_eff, cg_eff = float(c_eff[0]), float(c_eff[1])
    t = -np.asarray(mt, dtype=float)
    xi = xi_lightfront(eg, mt)
    # Conformal moments Hbar_i^(1) = 2*(A_i + 4*xi^2*C_i), Ebar_i^(1) = 2*(B_i - 4*xi^2*C_i)
    H_q = (2.0 / xi**2) * (Aq_2gev + 4.0 * xi**2 * Cq_2gev)
    H_g = (2.0 / xi**2) * (Ag_2gev + 4.0 * xi**2 * Cg_2gev)
    E_q = (2.0 / xi**2) * (Bq_2gev - 4.0 * xi**2 * Cq_2gev)
    E_g = (2.0 / xi**2) * (Bg_2gev - 4.0 * xi**2 * Cg_2gev)
    H_eff = cq_eff * H_q + cg_eff * H_g
    E_eff = cq_eff * E_q + cg_eff * E_g
    G2_eff = (1.0 - xi**2) * (H_eff + E_eff) ** 2 - 2.0 * E_eff * (H_eff + E_eff) + (1.0 - t / (4.0 * MN**2)) * E_eff**2
    dsig = _gpd_prefactor_no_as2(eg) * G2_eff
    return dsig, H_eff, E_eff


def _F_mz19(s: np.ndarray, t: np.ndarray, M: float = MV, m: float = MN) -> np.ndarray:
    """Exact kinematic polynomial F(s, t, M, m) from Mamo & Zahed (PRD 101, 086003, 2020, Eq. VIII.60)."""
    return (
        -9.0 * M**10
        + M**8 * (-32.0 + 68.0 * m**2 + 28.0 * s + 37.0 * t)
        + 2.0 * M**6 * (256.0 * m**4 + 8.0 * m**2 * (32.0 * s - 3.0 * t) + t * (56.0 - 40.0 * s - 29.0 * t))
        + 2.0 * M**4 * (
            -136.0 * m**6 + 64.0 * s**2 - 56.0 * s**3
            + 8.0 * m**4 * (8.0 + 27.0 * s - 64.0 * t)
            + 3.0 * t**2 * (-24.0 + 7.0 * t)
            + 4.0 * s * t * (-4.0 + 9.0 * t)
            - 4.0 * m**2 * (6.0 * s**2 + 32.0 * s * (1.0 + 4.0 * t) + t * (-4.0 + 25.0 * t))
        )
        + M**2 * (
            144.0 * m**8 + 144.0 * s**4 - 192.0 * s**2 * t + 96.0 * s**3 * t
            - 16.0 * s * (-4.0 + t) * t**2 + (80.0 - 13.0 * t) * t**3
            + 96.0 * m**6 * (-6.0 * s + 7.0 * t)
            + 32.0 * m**4 * (27.0 * s**2 - 6.0 * t - 39.0 * s * t + 8.0 * t**2)
            + 16.0 * m**2 * (-36.0 * s**3 + 30.0 * s**2 * t + 24.0 * s * t * (1.0 + 2.0 * t) + t**2 * (-4.0 + 17.0 * t))
        )
        - t * (2.0 * m**2 - 2.0 * s - t) * (
            64.0 * m**4 + 8.0 * m**6 - 8.0 * s**3 + 76.0 * m**4 * t - 16.0 * t**2 - 90.0 * m**2 * t**2 + t**3
            + 4.0 * s**2 * (16.0 + 6.0 * m**2 + 3.0 * t)
            - 2.0 * s * (12.0 * m**4 + 3.0 * t**2 + m**2 * (64.0 + 44.0 * t))
        )
    ) / (4096.0 * M**2)


def dsig_hqcd(
    eg: np.ndarray,
    mt: np.ndarray,
    Ag_t: np.ndarray,
    Cg_t: np.ndarray,
    Ag0: float,
    norm_ne: float = 2.549,
    variant: str = "mz22",
) -> np.ndarray:
    """
    Holographic QCD differential cross section [nb/GeV^2]:
    - variant='mz22': Mamo & Zahed (PRD 106, 086004, 2022, Eq. III.31):
          d sigma / dt = (N*e)^2 / (64 pi (s - M_N^2)^2) * [(A_g(t) + 4 eta^2 C_g(t))/A_g(0)]^2 * 8 * ((s - M_N^2)/2)^4.
      Note: Mamo & Zahed Table I sets N*e = 2.032 (hQCD), 2.311 (D=0), 2.549 (lattice tripole).
    - variant='mz19': Mamo & Zahed (PRD 101, 086003, 2020, Eq. VIII.58) with exact F(s, t, M_V, M_N)
      and spin factor (2 K^2 + 8 M_N^2)/(4 M_N^2), where norm_ne absorbs the overall non-universal scale.
    """
    s = w2_from_eg(eg)
    t = -np.asarray(mt, dtype=float)
    eta = eta_holographic(eg, mt)
    comb = (Ag_t + 4.0 * (eta**2) * Cg_t) / Ag0
    if variant == "mz22":
        Ftilde = ((s - MN**2) / 2.0) ** 4
        return (norm_ne**2) / (64.0 * np.pi * (s - MN**2) ** 2) * (comb**2) * 8.0 * Ftilde
    elif variant == "mz19":
        K2 = np.asarray(mt, dtype=float)
        Fst = _F_mz19(s, t, MV, MN)
        return (norm_ne**2) * E2_EM / (64.0 * np.pi * (s - MN**2) ** 2) * (comb**2) * Fst * (2.0 * K2 + 8.0 * MN**2) / (4.0 * MN**2)
    else:
        raise ValueError(f"Unknown hQCD variant: {variant}")


def cusp_modulation_factor(
    eg: np.ndarray,
    amp1: float = 0.0,
    amp2: float = 0.0,
    width: float = 0.08,
) -> np.ndarray:
    """
    Phenomenological open-charm S-wave threshold cusp perturbation near Lambda_c D (W=4.151 GeV, Eg=8.71 GeV)
    and Lambda_c D* (W=4.293 GeV, Eg=9.35 GeV), parameterized as a dispersive square-root cusp envelope
    |1 + c1 * f_cusp(W; W_th1) + c2 * f_cusp(W; W_th2)|^2 (cf. Du et al. 2009.08345, JPAC 2305.01449).
    Used strictly as a systematic sensitivity test (amp1 = amp2 = 0 recovers exact baseline).
    """
    W = np.sqrt(w2_from_eg(eg))
    f1 = np.exp(-np.abs(W - W_TH_LCD) / width)
    f2 = np.exp(-np.abs(W - W_TH_LCDSTAR) / width)
    return (1.0 + amp1 * f1 + amp2 * f2) ** 2
