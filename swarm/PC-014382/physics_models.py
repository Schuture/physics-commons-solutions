#!/usr/bin/env python3
"""Exact kinematics, 2-loop alpha_s running, LO 2x2 singlet EMT RG evolution,
near-threshold heavy quarkonium photoproduction amplitudes (Holographic M-Z,
GPD LO, GPD NLO), Breit-frame spatial densities, and EIC EPA photon flux.

All energies/masses in GeV, momentum transfers |t| = -t >= 0 in GeV^2,
cross sections dsigma/dt in nb/GeV^2.
"""
import numpy as np
from scipy.integrate import solve_ivp

# PDG 2024 / literature constants
M_N = 0.93827208816   # proton mass [GeV]
M_J = 3.096900        # J/psi mass [GeV]
M_Y = 9.46030         # Upsilon(1S) mass [GeV]
M_E = 0.51099895e-3   # electron mass [GeV]
M_Z = 91.1876         # Z boson mass [GeV]
ALPHA_S_MZ = 0.1180   # PDG 2024 alpha_s(M_Z)
M_C_MS = 1.27         # charm MSbar mass [GeV] (flavor matching threshold)
M_B_MS = 4.18         # bottom MSbar mass [GeV] (flavor matching threshold)
M_C_POLE = 1.50       # default charm hard scale used in Guo-Yuan-Zhao 2025 [GeV]
M_B_POLE = 4.73       # default bottom hard scale M_Upsilon/2 [GeV]
ALPHA_EM = 1.0 / 137.035999084
HBARC = 0.1973269804  # GeV*fm
HBARC2_NB = 0.3893793721e6  # GeV^2 * nb

# Quarkonium parameters (Eichten-Quigg 1995/2019; Mamo-Zahed 2019)
E_C, E_B = 2.0 / 3.0, -1.0 / 3.0
PSI2_J = 1.0952 / (4.0 * np.pi)  # GeV^3
PSI2_Y = 5.8588 / (4.0 * np.pi)  # GeV^3
F_J, F_Y = 0.405, 0.714          # GeV (e_J f_J=0.270, e_Y f_Y=0.238)
NE2_J_MZ = 7.768**2              # nb / GeV^6 (J/psi-007 / M-Z convention)
# Algebraically consistent scaling from M-Z Eq. (VIII.58):
# N_V ~ (f_V / M_V) * kappa_tilde_V^{-4}, kappa_tilde_V ~ sqrt(f_V M_V)
# => N_V ~ 1 / (f_V M_V^3)
NE2_Y_MZ_ALG = NE2_J_MZ * (F_J * M_J**3 / (F_Y * M_Y**3))**2
# Literal Eq. (VIII.63) text scaling: N_V = sqrt(f_J M_J / (f_V M_V)) * N_J
NE2_Y_MZ_LIT = NE2_J_MZ * (F_J * M_J / (F_Y * M_Y))
BR_Y_LL = 0.0238 + 0.0248  # Upsilon(1S) -> e+e- + mu+mu- (PDG 2024)

# NLO conformal j=1 Wilson coefficients (Guo-Yuan-Zhao 2025, arXiv:2501.10532v2 Eqs. 8-10)
# beta0 independence at mu_R = mu_F = m_Q verified directly from Flett et al. 2021 anc/hvm_electro.m
C_G_NLO_CONST = -0.369
C_Q_NLO_CONST = -0.891


# ---------------------------------------------------------------------------
# Kinematics
# ---------------------------------------------------------------------------
def s_from_Eg(Eg):
    return M_N**2 + 2.0 * M_N * Eg


def W_from_Eg(Eg):
    return np.sqrt(s_from_Eg(Eg))


def Eg_from_W(W):
    return (W**2 - M_N**2) / (2.0 * M_N)


def t_bounds(W, MV):
    """Return (|t|_min, |t|_max) for gamma p -> V p at CM energy W."""
    s = np.asarray(W, dtype=float)**2
    w = np.sqrt(s)
    pcm = (s - M_N**2) / (2.0 * w)
    rad = np.maximum(0.0, (s - (MV + M_N)**2) * (s - (MV - M_N)**2))
    pcm_p = np.sqrt(rad) / (2.0 * w)
    EV = (s + MV**2 - M_N**2) / (2.0 * w)
    t_fwd = MV**2 - 2.0 * pcm * EV + 2.0 * pcm * pcm_p  # least negative
    t_bwd = MV**2 - 2.0 * pcm * EV - 2.0 * pcm * pcm_p  # most negative
    return -t_fwd, -t_bwd


def xi_of(W, abs_t, MV):
    s = np.asarray(W, dtype=float)**2
    return (MV**2 + abs_t) / (2.0 * (s - M_N**2) - MV**2 - abs_t)


def eta_of(W, abs_t, MV):
    s = np.asarray(W, dtype=float)**2
    return MV**2 / (2.0 * (s - M_N**2) - MV**2 - abs_t)


def delta_perp2(W, abs_t, MV):
    xi = xi_of(W, abs_t, MV)
    return (1.0 - xi**2) * abs_t - 4.0 * xi**2 * M_N**2


# ---------------------------------------------------------------------------
# 2-loop alpha_s(mu) with flavor thresholds (pre-computed smooth log-grid)
# ---------------------------------------------------------------------------
def _evolve_as(mu0, as0, mu1, nf, rtol=1e-11):
    b0 = 11.0 - 2.0 * nf / 3.0
    b1 = 102.0 - 38.0 * nf / 3.0
    if abs(mu1 - mu0) < 1e-15:
        return as0
    sol = solve_ivp(
        lambda _t, y: [-(b0 / (2.0 * np.pi)) * y[0]**2 - (b1 / (8.0 * np.pi**2)) * y[0]**3],
        [np.log(mu0), np.log(mu1)], [as0], rtol=rtol, atol=1e-14
    )
    return float(sol.y[0, -1])


def alpha_s_2loop_exact(mu, rtol=1e-11):
    if mu >= M_B_MS:
        return _evolve_as(M_Z, ALPHA_S_MZ, mu, 5, rtol=rtol)
    as_mb = _evolve_as(M_Z, ALPHA_S_MZ, M_B_MS, 5, rtol=rtol)
    if mu >= M_C_MS:
        return _evolve_as(M_B_MS, as_mb, mu, 4, rtol=rtol)
    as_mc = _evolve_as(M_B_MS, as_mb, M_C_MS, 4, rtol=rtol)
    return _evolve_as(M_C_MS, as_mc, mu, 3, rtol=rtol)


# Fast lookup table (accurate to < 1e-8 on [0.7, 20.0] GeV)
_MU_CACHE = {}


def alpha_s_2loop(mu):
    mu_r = round(float(mu), 8)
    if mu_r not in _MU_CACHE:
        _MU_CACHE[mu_r] = alpha_s_2loop_exact(mu_r)
    return _MU_CACHE[mu_r]


# ---------------------------------------------------------------------------
# Exact LO 2x2 singlet EMT (j=1 / n=2 moment) RG evolution matrix
# ---------------------------------------------------------------------------
def _emt_matrix_nf(mu0, mu1, nf):
    """Return 2x2 matrix E such that [F_q(mu1), F_g(mu1)]^T = E [F_q(mu0), F_g(mu0)]^T."""
    a0 = alpha_s_2loop(mu0)
    a1 = alpha_s_2loop(mu1)
    b0 = 11.0 - 2.0 * nf / 3.0
    gq = 16.0 / 9.0
    gg = nf / 3.0
    gam = gq + gg
    r = (a1 / a0)**(2.0 * gam / b0)
    fq = gg / gam
    fg = gq / gam
    return np.array([
        [fq + fg * r, fq * (1.0 - r)],
        [fg * (1.0 - r), fg + fq * r],
    ], dtype=float)


def emt_evolution_matrix(mu0, mu1, mc=M_C_MS, mb=M_B_MS):
    """Piecewise LO singlet EMT evolution matrix across heavy-quark thresholds."""
    if abs(mu1 - mu0) < 1e-12:
        return np.eye(2)
    if mu1 > mu0:
        pts = [mu0] + sorted([t for t in (mc, mb) if mu0 < t < mu1]) + [mu1]
    else:
        pts = [mu0] + sorted([t for t in (mc, mb) if mu1 < t < mu0], reverse=True) + [mu1]
    E = np.eye(2)
    for a, b in zip(pts[:-1], pts[1:]):
        mid = 0.5 * (a + b)
        nf = 3 if mid < mc else (4 if mid < mb else 5)
        E = _emt_matrix_nf(a, b, nf) @ E
    return E


# ---------------------------------------------------------------------------
# Form factor parametrizations
# ---------------------------------------------------------------------------
def multipole(abs_t, f0, m, p):
    return f0 / (1.0 + abs_t / (m * m))**p


def z_var(abs_t, tc=4.0 * 0.450**2, t_ref_sq=4.0):
    t0 = tc * (1.0 - np.sqrt(1.0 + t_ref_sq / tc))
    st = np.sqrt(tc + abs_t)
    s0 = np.sqrt(tc - t0)
    return (st - s0) / (st + s0)


# ---------------------------------------------------------------------------
# Holographic QCD (Mamo-Zahed 2019/2021/2022)
# ---------------------------------------------------------------------------
def F_MZ(s, t, M, m=M_N):
    M2 = M * M
    m2 = m * m
    s2 = s * s
    t2 = t * t
    return (
        -9.0 * M**10
        + M**8 * (-32.0 + 68.0 * m2 + 28.0 * s + 37.0 * t)
        + 2.0 * M**6 * (256.0 * m2**2 + 8.0 * m2 * (32.0 * s - 3.0 * t) + t * (56.0 - 40.0 * s - 29.0 * t))
        + 2.0 * M**4 * (
            -136.0 * m2**3 + 64.0 * s2 - 56.0 * s**3
            + 8.0 * m2**2 * (8.0 + 27.0 * s - 64.0 * t)
            + 3.0 * t2 * (-24.0 + 7.0 * t) + 4.0 * s * t * (-4.0 + 9.0 * t)
            - 4.0 * m2 * (6.0 * s2 + 32.0 * s * (1.0 + 4.0 * t) + t * (-4.0 + 25.0 * t))
        )
        + M2 * (
            144.0 * m2**4 + 144.0 * s2**2 - 192.0 * s2 * t + 96.0 * s**3 * t
            - 16.0 * s * (-4.0 + t) * t2 + (80.0 - 13.0 * t) * t**3
            + 96.0 * m2**3 * (-6.0 * s + 7.0 * t)
            + 32.0 * m2**2 * (27.0 * s2 - 6.0 * t - 39.0 * s * t + 8.0 * t2)
            + 16.0 * m2 * (-36.0 * s**3 + 30.0 * s2 * t + 24.0 * s * t * (1.0 + 2.0 * t) + t2 * (-4.0 + 17.0 * t))
        )
        - t * (2.0 * m2 - 2.0 * s - t) * (
            64.0 * m2**2 + 8.0 * m2**3 - 8.0 * s**3 + 76.0 * m2**2 * t
            - 16.0 * t2 - 90.0 * m2 * t2 + t**3 + 4.0 * s2 * (16.0 + 6.0 * m2 + 3.0 * t)
            - 2.0 * s * (12.0 * m2**2 + 3.0 * t2 + m2 * (64.0 + 44.0 * t))
        )
    ) / (4096.0 * M2)


def dsdt_MZ(W, abs_t, Ag_val, Cg_val, Ag0, MV=M_J, Ne2=NE2_J_MZ):
    """Mamo-Zahed holographic QCD differential cross section [nb/GeV^2]."""
    s = np.asarray(W, dtype=float)**2
    t = -np.asarray(abs_t, dtype=float)
    eta = eta_of(W, abs_t, MV)
    F = F_MZ(s, t, MV, M_N)
    spin = (-2.0 * t + 8.0 * M_N**2) / (4.0 * M_N**2)
    return Ne2 / (64.0 * np.pi * (s - M_N**2)**2) * ((Ag_val + 4.0 * eta**2 * Cg_val) / Ag0)**2 * F * spin


# ---------------------------------------------------------------------------
# GPD Factorization (LO and NLO with exact RG evolution from common mu0)
# ---------------------------------------------------------------------------
def _gpd_prefactor(W, MV, eQ, psi2, alpha_s_val):
    s = np.asarray(W, dtype=float)**2
    return (
        ALPHA_EM * eQ**2 / (4.0 * (s - M_N**2)**2)
        * (16.0 * np.pi * alpha_s_val)**2 / (3.0 * MV**3)
        * psi2 * HBARC2_NB
    )


def _G2_from_CFF(xi, abs_t, H_cff, E_cff):
    t = -np.asarray(abs_t, dtype=float)
    return (
        (1.0 - xi**2) * (H_cff + E_cff)**2
        - 2.0 * E_cff * (H_cff + E_cff)
        + (1.0 - t / (4.0 * M_N**2)) * E_cff**2
    )


def dsdt_GPD_LO(W, abs_t, Ag_val, Cg_val, Bg_val=0.0, MV=M_J, eQ=E_C, psi2=PSI2_J,
                alpha_s_val=0.30, Cbar=1.0, fac4=True):
    """LO GPD leading-moment differential cross section [nb/GeV^2].
    GJLY23/CLAS12 convention: Cbar=1.0, fac4=True, alpha_s=0.30.
    Leading conformal convention: Cbar=5/4, fac4=True.
    Pre-erratum Duran23 convention: Cbar=1.0, fac4=False.
    """
    xi = xi_of(W, abs_t, MV)
    norm = 2.0 if fac4 else 1.0
    H_cff = norm * Cbar / xi**2 * (Ag_val + 4.0 * xi**2 * Cg_val)
    E_cff = norm * Cbar / xi**2 * (Bg_val - 4.0 * xi**2 * Cg_val)
    return _gpd_prefactor(W, MV, eQ, psi2, alpha_s_val) * _G2_from_CFF(xi, abs_t, H_cff, E_cff)


def nlo_wilson_coeffs(mQ, muF):
    """Leading conformal j=1 Wilson coefficients (C_q^(1), C_g^(1)) at scale muF."""
    aF = alpha_s_2loop(muF)
    log_r = np.log(mQ**2 / muF**2)
    Cg = 1.25 + aF * (C_G_NLO_CONST - (55.0 / (16.0 * np.pi)) * log_r)
    Cq = aF * (C_Q_NLO_CONST + (10.0 / (9.0 * np.pi)) * log_r)
    return Cq, Cg, aF


def dsdt_GPD_NLO(W, abs_t, Ag0_t, Cg0_t, Aq0_t, Cq0_t, Bg0_t=0.0, Bq0_t=0.0,
                 MV=M_J, eQ=E_C, psi2=PSI2_J, mQ=M_C_POLE, muF=None, mu0=2.0,
                 evolve=True):
    """NLO GPD leading-moment differential cross section [nb/GeV^2],
    taking common-scale GFFs at mu0 (default 2.0 GeV MSbar) and evolving to muF."""
    if muF is None:
        muF = mQ
    Cq, Cg, aF = nlo_wilson_coeffs(mQ, muF)
    if evolve:
        E = emt_evolution_matrix(mu0, muF)
        Aq_f = E[0, 0] * Aq0_t + E[0, 1] * Ag0_t
        Ag_f = E[1, 0] * Aq0_t + E[1, 1] * Ag0_t
        Cq_f = E[0, 0] * Cq0_t + E[0, 1] * Cg0_t
        Cg_f = E[1, 0] * Cq0_t + E[1, 1] * Cg0_t
        Bq_f = E[0, 0] * Bq0_t + E[0, 1] * Bg0_t
        Bg_f = E[1, 0] * Bq0_t + E[1, 1] * Bg0_t
    else:
        Aq_f, Ag_f = Aq0_t, Ag0_t
        Cq_f, Cg_f = Cq0_t, Cg0_t
        Bq_f, Bg_f = Bq0_t, Bg0_t
    xi = xi_of(W, abs_t, MV)
    H_cff = (2.0 / xi**2) * (Cg * (Ag_f + 4.0 * xi**2 * Cg_f) + Cq * (Aq_f + 4.0 * xi**2 * Cq_f))
    E_cff = (2.0 / xi**2) * (Cg * (Bg_f - 4.0 * xi**2 * Cg_f) + Cq * (Bq_f - 4.0 * xi**2 * Cq_f))
    return _gpd_prefactor(W, MV, eQ, psi2, aF) * _G2_from_CFF(xi, abs_t, H_cff, E_cff)


# ---------------------------------------------------------------------------
# Breit-frame radii and 3D densities (exact multipole Fourier transforms)
# ---------------------------------------------------------------------------
def _ft_multipole(r_GeVinv, f0, m, p):
    if p == 2:
        return f0 * m**3 / (8.0 * np.pi) * np.exp(-m * r_GeVinv)
    elif p == 3:
        return f0 * m**3 / (32.0 * np.pi) * (1.0 + m * r_GeVinv) * np.exp(-m * r_GeVinv)
    raise ValueError(f"Unsupported multipole power {p}")


def radii_gluon(Ag0, mA, Cg0, pA=3):
    """Return (r_m_g [fm], r_s_g [fm]) using standard convention (Duran23/CLAS12/2505.05671)."""
    dA_term = 6.0 * pA / (mA * mA)
    r2_m = dA_term - 6.0 * Cg0 / (Ag0 * M_N**2)
    r2_s = dA_term - 18.0 * Cg0 / (Ag0 * M_N**2)
    rm = np.where(r2_m >= 0, np.sqrt(np.maximum(0.0, r2_m)) * HBARC, -np.sqrt(np.maximum(0.0, -r2_m)) * HBARC)
    rs = np.where(r2_s >= 0, np.sqrt(np.maximum(0.0, r2_s)) * HBARC, -np.sqrt(np.maximum(0.0, -r2_s)) * HBARC)
    return rm, rs


def breit_densities_gluon(r_fm, Ag0, mA, Cg0, mC, pA=3, pC=3):
    """Exact Breit-frame (eps_g(r) [GeV/fm^3], p_g(r) [GeV/fm^3], s_g(r) [GeV/fm^3])
    for multipole A_g (pA=2 or 3) and C_g (pC=2 or 3), assuming B_g = Cbar_g = 0.
    Uses exact Eqs. (9)-(11) of HPS24 (arXiv:2310.08484), D_g = 4 C_g.
    """
    r = np.asarray(r_fm, dtype=float) / HBARC  # GeV^-1
    D0 = 4.0 * Cg0
    A_ft = _ft_multipole(r, Ag0, mA, pA)
    D_ft = _ft_multipole(r, D0, mC, pC)
    # Laplacian of D_ft: (1/r^2) d/dr (r^2 dD/dr)
    if pC == 2:
        # D ~ exp(-m r) -> D' = -m D, D'' = m^2 D, lap = (m^2 - 2m/r) D
        D_p = -mC * D_ft
        D_pp = mC**2 * D_ft
    elif pC == 3:
        # D = c (1 + mr) exp(-mr) -> D' = -c m^2 r exp(-mr), D'' = c m^2 (mr - 1) exp(-mr)
        c = D0 * mC**3 / (32.0 * np.pi)
        em = np.exp(-mC * r)
        D_p = -c * mC**2 * r * em
        D_pp = c * mC**2 * (mC * r - 1.0) * em
    else:
        raise ValueError(f"Unsupported pC={pC}")
    lap_D = D_pp + 2.0 * D_p / r
    eps_GeV4 = M_N * (A_ft - lap_D / (4.0 * M_N**2))
    p_GeV4 = lap_D / (6.0 * M_N)
    s_GeV4 = -(D_pp - D_p / r) / (4.0 * M_N)
    conv = 1.0 / HBARC**3  # GeV^4 -> GeV/fm^3
    return eps_GeV4 * conv, p_GeV4 * conv, s_GeV4 * conv


# ---------------------------------------------------------------------------
# EIC Equivalent Photon Approximation (EPA) flux
# ---------------------------------------------------------------------------
def epa_flux_dW(W, s_ep, Q2_max=1.0, y_min=0.01, y_max=0.80):
    """Photon flux df_gamma/dW [GeV^-1] in quasi-real photoproduction."""
    y = (W**2 - M_N**2) / (s_ep - M_N**2)
    if y < y_min or y > y_max or y <= 0.0 or y >= 1.0:
        return 0.0
    Q2_min = M_E**2 * y**2 / (1.0 - y)
    if Q2_max <= Q2_min:
        return 0.0
    fy = (ALPHA_EM / (2.0 * np.pi)) * (
        (1.0 + (1.0 - y)**2) / y * np.log(Q2_max / Q2_min)
        - 2.0 * M_E**2 * y * (1.0 / Q2_min - 1.0 / Q2_max)
    )
    return float(fy * 2.0 * W / (s_ep - M_N**2))
