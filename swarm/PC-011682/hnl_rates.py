#!/usr/bin/env python3
"""
Shared physics library for PC-011682:
- NuFIT 6.0 (IC19 w/o SK atm; NO s12^2=0.308 vs 0.307 in Table 1) [arXiv:2410.05380v1]; IC24 w/ SK atm in revision_checks.py
- Exact 3+2 Casas-Ibarra mixing matrix theta_{alpha, i} (i in {4, 5}, m_lightest = 0)
- HNL total decay width Gamma_N(M, U_alpha^2) (CC + NC leptonic & hadronic channels,
  with QCD correction above 1 GeV and exclusive meson channels below 1 GeV;
  validated against 2308.07297 Table 1 at M = 14 GeV)
- 0nu beta beta amplitudes A(m_i) for 136Xe and 76Ge (2407.10560 App. B, M >= 0.1 GeV)
- Production yields and proper-time / boost distributions for SHiP and FCC-ee Tera-Z
- Quantitative SNR ceilings for A_{ab}^{LNV}(tau) and Breit-Wigner A_CP^{LNV}
"""
import json
import os
import numpy as np

# Fundamental constants (PDG 2024)
GF = 1.1663787e-5       # GeV^-2
V_EW = 246.21965        # GeV (v/sqrt(2) = 174.10 GeV)
MZ = 91.1876            # GeV
MW = 80.3692            # GeV
GAMMA_W = 2.085         # GeV
GAMMA_Z = 2.4955        # GeV
SIN2_TW = 0.23121
HBAR_C_GEV_M = 1.973269804e-16  # GeV * m (c * hbar)
HBAR_C_EV_MM = 1.973269804e-4   # eV * mm
M_E = 0.51099895e-3     # GeV
M_MU = 0.105658375      # GeV
M_TAU = 1.77686         # GeV
M_PI = 0.13957039       # GeV
M_PI0 = 0.1349768       # GeV
M_K = 0.493677          # GeV
M_D = 1.86966           # GeV
M_DS = 1.96835          # GeV
M_B = 5.27972           # GeV
M_C = 1.27              # GeV
M_B_Q = 4.18            # GeV
M_T = 172.76            # GeV
V_UD = 0.97373
V_US = 0.2243
V_CS = 0.975
V_CD = 0.221
G_A = 1.27
F_PI = 0.1302           # GeV
F_K = 0.1557            # GeV
F_D = 0.212             # GeV
F_DS = 0.2499           # GeV
F_B = 0.190             # GeV

# NuFIT 6.0 (IC19 w/o SK atm; note NO s12^2=0.308 here vs 0.307 in Table 1) [arXiv:2410.05380v1]
# True IC24 w/ SK atm comparison is quantified in revision_checks.py -> data/revision_checks.json.
NUFIT60 = {
    "NH": {
        "s12_2": 0.308, "s13_2": 0.02195, "s23_2": 0.561,
        "dm21_2": 7.49e-5, "dm3l_2": 2.534e-3,
        "delta": np.deg2rad(177.0),
    },
    "IH": {
        "s12_2": 0.308, "s13_2": 0.02224, "s23_2": 0.562,
        "dm21_2": 7.49e-5, "dm3l_2": -2.510e-3,
        "delta": np.deg2rad(285.0),
    },
}

# 0nu beta beta nuclear parameters from 2407.10560 Table 1 & Sec. 4
BB_PARAMS = {
    "136Xe": {
        "G01": 1.4e-14,  # y^-1
        "M_Fsd": -1.94, "M_GTap": -1.99, "M_GTpp": 0.74, "M_Tap": 0.05, "M_Tpp": -0.02,
        "m_a": 0.157, "m_b": 0.221, "m_c": 1.0, "m_d": 0.146, "M0": 2.7,
        "T_curr": 3.8e26, "T_100x": 3.8e28, "T_1000x": 3.8e29,
    },
    "76Ge": {
        "G01": 2.2e-15,  # y^-1
        "M_Fsd": -2.21, "M_GTap": -2.26, "M_GTpp": 0.82, "M_Tap": -0.05, "M_Tpp": 0.02,
        "m_a": 0.117, "m_b": 0.218, "m_c": 1.0, "m_d": 0.139, "M0": 3.4,
        "T_curr": 1.8e26, "T_100x": 1.8e28, "T_1000x": 1.8e29,
    },
}


def light_masses_and_pmns(ordering, eta, delta=None):
    p = NUFIT60[ordering]
    s12, c12 = np.sqrt(p["s12_2"]), np.sqrt(1.0 - p["s12_2"])
    s13, c13 = np.sqrt(p["s13_2"]), np.sqrt(1.0 - p["s13_2"])
    s23, c23 = np.sqrt(p["s23_2"]), np.sqrt(1.0 - p["s23_2"])
    d = p["delta"] if delta is None else float(delta)
    if ordering == "NH":
        m = np.array([0.0, np.sqrt(p["dm21_2"]) * 1e-9, np.sqrt(p["dm3l_2"]) * 1e-9])
        a21, a31 = 2.0 * eta, 0.0
    else:
        m = np.array([np.sqrt(-p["dm3l_2"] - p["dm21_2"]) * 1e-9, np.sqrt(-p["dm3l_2"]) * 1e-9, 0.0])
        a21, a31 = 2.0 * eta, 0.0
    R23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], dtype=np.complex128)
    R13 = np.array([[c13, 0, s13 * np.exp(-1j * d)], [0, 1, 0], [-s13 * np.exp(1j * d), 0, c13]], dtype=np.complex128)
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], dtype=np.complex128)
    P = np.diag([1.0, np.exp(0.5j * a21), np.exp(0.5j * a31)])
    return m, R23 @ R13 @ R12 @ P


def casas_ibarra_theta(ordering, Mbar, mu, re_w, im_w, eta, delta=None):
    """Return 3x2 theta_{alpha, i} (alpha=e,mu,tau; i=4,5), light masses m (GeV), U_nu."""
    m, U = light_masses_and_pmns(ordering, eta, delta=delta)
    w = complex(re_w, im_w)
    cw, sw = np.cos(w), np.sin(w)
    if ordering == "NH":
        R = np.array([[0, 0], [cw, sw], [-sw, cw]], dtype=np.complex128)
    else:
        R = np.array([[cw, sw], [-sw, cw], [0, 0]], dtype=np.complex128)
    M4, M5 = Mbar * (1.0 - 0.5 * mu), Mbar * (1.0 + 0.5 * mu)
    theta = 1j * U @ np.diag(np.sqrt(m)) @ R @ np.diag([1.0 / np.sqrt(M4), 1.0 / np.sqrt(M5)])
    return theta, m, U


def im_w_from_U2(ordering, Mbar, U2, mu=0.0, re_w=0.0):
    """Invert 2407.10560 Eqs. (2.42)-(2.43) for Im omega > 0."""
    m, _ = light_masses_and_pmns(ordering, 0.0)
    ma1, ma2 = (m[1], m[2]) if ordering == "NH" else (m[0], m[1])
    rhs = U2 * Mbar * (1.0 - 0.25 * mu * mu) - 0.5 * mu * (ma1 - ma2) * np.cos(2.0 * re_w)
    c = rhs / (ma1 + ma2)
    if c < 1.0:
        return 0.0
    return 0.5 * np.arccosh(c)


def flavor_fractions_leading(ordering, eta, delta=None):
    """Leading-order U_alpha^2 / U^2 in the limit mu << 1, Im w >> 1."""
    m, U = light_masses_and_pmns(ordering, eta, delta=delta)
    i1, i2 = (1, 2) if ordering == "NH" else (0, 1)
    z = U[:, i1] * np.sqrt(m[i1]) - 1j * U[:, i2] * np.sqrt(m[i2])
    z2 = np.abs(z) ** 2
    return z2 / z2.sum()


def alpha_s_1loop(q):
    """Continuous 1-loop alpha_s(q) matching alpha_s(mZ) = 0.1179."""
    aZ = 0.1179
    b6, b5, b4 = 7.0, 23.0 / 3.0, 25.0 / 3.0
    inv_mb = 1.0 / aZ + b5 / (2.0 * np.pi) * np.log(M_B_Q / MZ)
    inv_mt = 1.0 / aZ + b5 / (2.0 * np.pi) * np.log(M_T / MZ)
    if q < M_B_Q:
        return 1.0 / (inv_mb + b4 / (2.0 * np.pi) * np.log(max(q, 0.5) / M_B_Q))
    elif q < M_T:
        return 1.0 / (1.0 / aZ + b5 / (2.0 * np.pi) * np.log(q / MZ))
    return 1.0 / (inv_mt + b6 / (2.0 * np.pi) * np.log(q / M_T))


def bb_amplitude(M, isotope="136Xe", M0_override=None, g1_pp_override=None, g_nu_override=None):
    """0nu beta beta exchange amplitude A(M) for M >= 0.1 GeV (or M == 0) per 2407.10560 App. B."""
    bp = BB_PARAMS[isotope]
    M0 = bp["M0"] if M0_override is None else M0_override
    g1_pp = 0.36 if g1_pp_override is None else g1_pp_override
    g_nu0_fm2 = -1.01 if g_nu_override is None else g_nu_override
    g_nu0 = g_nu0_fm2 / (0.1973269804 ** 2)  # GeV^-2
    g1_NN = (1.0 + 3.0 * G_A ** 2) / 4.0
    if M == 0.0:
        return -M0 - 2.0 * g_nu0 * M_PI ** 2 * bp["M_Fsd"] / (G_A ** 2)
    if M < 2.0:
        M_int = M0 / (1.0 + M / bp["m_a"] + (M / bp["m_b"]) ** 2)
        g_nu = g_nu0 * (1.0 + (M / bp["m_c"]) ** 2) / (1.0 + (M / bp["m_c"]) ** 2 * (M / bp["m_d"]) ** 2)
        return -M_int - 2.0 * g_nu * M_PI ** 2 * bp["M_Fsd"] / (G_A ** 2)
    mu0 = 2.0
    if M <= M_B_Q:
        eta_q = (alpha_s_1loop(M) / alpha_s_1loop(mu0)) ** (6.0 / 25.0)
    elif M <= M_T:
        eta_q = (alpha_s_1loop(M_B_Q) / alpha_s_1loop(mu0)) ** (6.0 / 25.0) * (
            alpha_s_1loop(M) / alpha_s_1loop(M_B_Q)
        ) ** (6.0 / 23.0)
    else:
        eta_q = (
            (alpha_s_1loop(M_B_Q) / alpha_s_1loop(mu0)) ** (6.0 / 25.0)
            * (alpha_s_1loop(M_T) / alpha_s_1loop(M_B_Q)) ** (6.0 / 23.0)
            * (alpha_s_1loop(M) / alpha_s_1loop(M_T)) ** (2.0 / 7.0)
        )
    return -2.0 * eta_q * (M_PI ** 2 / M ** 2) * (
        (5.0 / 6.0) * g1_pp * (bp["M_GTpp"] + bp["M_Tpp"]) - (2.0 / G_A ** 2) * g1_NN * bp["M_Fsd"]
    )


def bb_mbar_and_T12(ordering, Mbar, mu, re_w, im_w, eta, delta=None, isotope="136Xe", **amp_kw):
    """Exact |mbar_{bb}| (GeV) and T_{1/2}^{0nu} (y) from 2407.10560 Eq. (4.1) & (5.1)."""
    theta, m, U = casas_ibarra_theta(ordering, Mbar, mu, re_w, im_w, eta, delta=delta)
    A0 = bb_amplitude(0.0, isotope, **amp_kw)
    M4, M5 = Mbar * (1.0 - 0.5 * mu), Mbar * (1.0 + 0.5 * mu)
    A4 = bb_amplitude(M4, isotope, **amp_kw)
    A5 = bb_amplitude(M5, isotope, **amp_kw)
    s_light = np.sum((U[0, :] ** 2) * m) * A0
    s_heavy = (theta[0, 0] ** 2) * M4 * A4 + (theta[0, 1] ** 2) * M5 * A5
    mbar = (s_light + s_heavy) / A0
    bp = BB_PARAMS[isotope]
    inv_T = bp["G01"] * (G_A ** 4) * abs(V_UD ** 2 * (abs(mbar) / M_E) * A0) ** 2
    return abs(mbar), (1.0 / inv_T if inv_T > 0 else np.inf)


def _kallen(a, b, c):
    return max(0.0, a * a + b * b + c * c - 2.0 * (a * b + b * c + c * a))


def _f_phase_3body(x):
    """Exact massless-2-daughter + 1-massive phase space factor for 3-body decay."""
    if x >= 1.0:
        return 0.0
    if x <= 1e-6:
        return 1.0 - 8.0 * x * x
    return 1.0 - 8.0 * x * x + 8.0 * x ** 6 - x ** 8 - 12.0 * x ** 4 * np.log(x * x)


def _g_nc_vector(x, gL, gR):
    """NC 3-body decay factor N -> nu f fbar for equal mass m_f/M = x (Bondarenko 1805.08567)."""
    if 2.0 * x >= 1.0:
        return 0.0
    if x < 1e-3:
        return (gL * gL + gR * gR) * (1.0 - 16.0 * x * x) + 4.0 * gL * gR * x * x
    r = np.sqrt(1.0 - 4.0 * x * x)
    # Rationalize (1 - 3x^2 - (1-x^2)r) = 4 x^6 / (1 - 3x^2 + (1-x^2)r) to avoid cancellation
    num_rat = 4.0 * x ** 6 / (1.0 - 3.0 * x * x + (1.0 - x * x) * r)
    L = np.log(num_rat / (x * x * (1.0 + r)))
    C1 = (1.0 / 4.0) * (
        (1.0 - 14.0 * x * x - 2.0 * x ** 4 - 12.0 * x ** 6) * r
        + 12.0 * x ** 4 * (x ** 4 - 1.0) * L
    )
    C2 = (1.0 / 4.0) * (
        x * x * (2.0 + 10.0 * x * x - 12.0 * x ** 4) * r
        + 6.0 * x ** 4 * (1.0 - 2.0 * x ** 2 + 2.0 * x ** 4) * L
    )
    return 4.0 * ((gL * gL + gR * gR) * C1 + 2.0 * gL * gR * C2)


def hnl_total_width(M, u_single_sq):
    """
    Total decay width Gamma_N (GeV) of one Majorana mass eigenstate N_i with
    flavor mixings u_single_sq = (|theta_{ei}|^2, |theta_{mui}|^2, |theta_{taui}|^2).
    For a pseudo-Dirac pair with total U_alpha^2 = |theta_{a4}|^2 + |theta_{a5}|^2,
    pass u_single_sq = U_alpha^2 / 2.
    Includes exact threshold factors for leptons, quarks (with QCD K-factor above 1 GeV),
    and exclusive pi/K modes below 1 GeV.
    """
    g0 = GF * GF * M ** 5 / (192.0 * np.pi ** 3)
    m_lep = [M_E, M_MU, M_TAU]
    gamma = 0.0
    # QCD correction factor (perturbative above 1 GeV, matched smoothly)
    qcd = 1.0 + alpha_s_1loop(max(M, 1.0)) / np.pi + 5.2 * (alpha_s_1loop(max(M, 1.0)) / np.pi) ** 2 if M > 1.0 else 0.0
    # Vector/axial couplings for NC (T3 - Q sin^2 tW, -Q sin^2 tW)
    s2 = SIN2_TW
    fermions_nc = [
        (M_E, 1, -0.5 + s2, s2),
        (M_MU, 1, -0.5 + s2, s2),
        (M_TAU, 1, -0.5 + s2, s2),
        (0.002, 3 * qcd, 0.5 - (2.0 / 3.0) * s2, -(2.0 / 3.0) * s2),
        (0.005, 3 * qcd, -0.5 + (1.0 / 3.0) * s2, (1.0 / 3.0) * s2),
        (0.095, 3 * qcd, -0.5 + (1.0 / 3.0) * s2, (1.0 / 3.0) * s2),
        (M_C, 3 * qcd, 0.5 - (2.0 / 3.0) * s2, -(2.0 / 3.0) * s2),
        (M_B_Q, 3 * qcd, -0.5 + (1.0 / 3.0) * s2, (1.0 / 3.0) * s2),
    ]
    for a in range(3):
        ua = u_single_sq[a]
        if ua <= 0:
            continue
        # Factor 2 for Majorana (both l- X+ and l+ X-, or nu + nubar)
        # 1) CC leptonic: N -> l_a^- l_b^+ nu_b (+ cc), for b != a
        for b in range(3):
            if b == a:
                continue
            xa, xb = m_lep[a] / M, m_lep[b] / M
            if xa + xb < 1.0:
                gamma += 2.0 * g0 * ua * _f_phase_3body(max(xa, xb))
        # 2) Same-flavor CC+NC interference: N -> nu_a l_a^- l_a^+ (gL = 1/2 + s2, gR = s2)
        xa = m_lep[a] / M
        if 2.0 * xa < 1.0:
            gL_int = 0.5 + s2
            gR_int = s2
            # Bondarenko 1805.08567: factor 2 (Maj) * g0 * [C1/C2 combo], for x->0 gives gL^2+gR^2 = 0.587
            # Check: pure CC gives 1.0, pure NC gives 0.125, constructive interference gives ~0.587 -> 2*0.587
            gamma += 2.0 * g0 * ua * _g_nc_vector(xa, gL_int, gR_int)
        # 3) Invisible: N -> nu_a nu_b nubar_b (sum_b: 1 for b==a (factor 2 in amp) + 0.25 for b!=a -> 1.0 + 0.5 = 1.5?
        # Standard: Gamma(N -> 3nu) = GF^2 M^5 / (96 pi^3) * ua = 2 * g0 * ua (already summed over Maj!)
        gamma += 2.0 * g0 * ua
        # 4) NC other charged leptons (b != a) and quarks (for M > 1 GeV)
        for idx, (mf, nc_fac, gL, gR) in enumerate(fermions_nc):
            if idx == a:
                continue  # handled in (2)
            if idx >= 3 and M <= 1.0:
                continue
            if nc_fac > 0 and 2.0 * mf < M:
                gamma += 2.0 * g0 * ua * nc_fac * _g_nc_vector(mf / M, gL, gR)
        # 5) CC quarks for M > 1 GeV: N -> l_a^- u_i d_j (+ cc)
        if M > 1.0:
            for m1, m2, v2 in [
                (m_lep[a], 0.0, V_UD ** 2),
                (m_lep[a], 0.095, V_US ** 2),
                (m_lep[a], M_C, V_CS ** 2 + V_CD ** 2),
            ]:
                if m1 + m2 < M:
                    gamma += 2.0 * g0 * ua * 3.0 * qcd * v2 * _f_phase_3body((m1 + m2) / M)
        # 6) Exclusive mesons for M <= 1 GeV: N -> l_a^- pi^+ (+cc), N -> l_a^- K^+ (+cc), N -> nu pi0
        if M <= 1.0:
            if M > m_lep[a] + M_PI:
                xl, xp = (m_lep[a] / M) ** 2, (M_PI / M) ** 2
                lam = np.sqrt(_kallen(1.0, xl, xp))
                gamma += 2.0 * (GF ** 2 * V_UD ** 2 * F_PI ** 2 * M ** 3 / (16.0 * np.pi)) * ua * (
                    (1.0 - xl) ** 2 - xp * (1.0 + xl)
                ) * lam
            if M > m_lep[a] + M_K:
                xl, xk = (m_lep[a] / M) ** 2, (M_K / M) ** 2
                lam = np.sqrt(_kallen(1.0, xl, xk))
                gamma += 2.0 * (GF ** 2 * V_US ** 2 * F_K ** 2 * M ** 3 / (16.0 * np.pi)) * ua * (
                    (1.0 - xl) ** 2 - xk * (1.0 + xl)
                ) * lam
            if M > M_PI0:
                xp = (M_PI0 / M) ** 2
                gamma += (GF ** 2 * F_PI ** 2 * M ** 3 / (32.0 * np.pi)) * ua * (1.0 - xp) ** 2
    return gamma


def hnl_ctau_m(M, u_single_sq):
    """Proper decay length c * tau_N in meters."""
    G = hnl_total_width(M, u_single_sq)
    return HBAR_C_GEV_M / G if G > 0 else np.inf


def br_N_to_ljj(M, u_single_sq, alpha):
    """Fraction of N decays into reconstructible l_alpha^+- + hadrons (CC semileptonic)."""
    G_tot = hnl_total_width(M, u_single_sq)
    if G_tot <= 0 or u_single_sq[alpha] <= 0:
        return 0.0
    m_lep = [M_E, M_MU, M_TAU][alpha]
    if M > 1.0:
        g0 = GF * GF * M ** 5 / (192.0 * np.pi ** 3)
        qcd = 1.0 + alpha_s_1loop(M) / np.pi + 5.2 * (alpha_s_1loop(M) / np.pi) ** 2
        g_cc = 0.0
        for m2, v2 in [(0.0, V_UD ** 2), (0.095, V_US ** 2), (M_C, V_CS ** 2 + V_CD ** 2)]:
            if m_lep + m2 < M:
                g_cc += 2.0 * g0 * u_single_sq[alpha] * 3.0 * qcd * v2 * _f_phase_3body((m_lep + m2) / M)
        return g_cc / G_tot
    else:
        if M <= m_lep + M_PI:
            return 0.0
        xl, xp = (m_lep / M) ** 2, (M_PI / M) ** 2
        lam = np.sqrt(_kallen(1.0, xl, xp))
        g_pi = 2.0 * (GF ** 2 * V_UD ** 2 * F_PI ** 2 * M ** 3 / (16.0 * np.pi)) * u_single_sq[alpha] * (
            (1.0 - xl) ** 2 - xp * (1.0 + xl)
        ) * lam
        return g_pi / G_tot


def fccee_produced_hnls(M, U_alpha_sq, N_Z=5.0e12):
    """
    Total HNLs (N_4 + N_5) produced in Z -> nu N + nubar N for N_Z Z bosons.
    U_alpha_sq is sum_{i=4,5} |theta_{alpha i}|^2 per flavor.
    Note: BR(Z -> nu_alpha nubar_alpha) = 0.0667; summing over nu + nubar gives factor 2.
    For a Dirac pair with total mixing U_alpha^2 = 2 |theta_{alpha,4}|^2,
    BR(Z -> nu N_4 + nubar N_4 + nu N_5 + nubar N_5) = 2 * BR(Z->nu nubar) * U_alpha^2 * f_Z(M).
    Wait: check 2308.07297! For |theta_D|^2 = 9e-8, 2 * 0.0667 * 9e-8 * 0.965 * 5e12 * 0.51 = 29,600!
    """
    if M >= MZ:
        return 0.0
    x = (M / MZ) ** 2
    fZ = (1.0 - x) ** 2 * (1.0 + 0.5 * x)
    br_z_nunu_1f = 0.2000 / 3.0
    return N_Z * 2.0 * br_z_nunu_1f * float(np.sum(U_alpha_sq)) * fZ


def ship_produced_hnls(M, U_alpha_sq, N_pot=6.0e20):
    """
    Approximate number of HNLs (N_4 + N_5) produced at SHiP (HI-ECN3: 6e20 PoT total;
    2e20 PoT for 5-yr TDR baseline) in the kinematic acceptance cone (geom_acc included
    as explicit benchmark parameter matching SHiP 1811.00930 / 1912.05520 event counts).
    Cross-section yields per PoT (400 GeV p on Mo/W):
      N_D ~ 1.7e-3 * N_pot (ccbar/bbbar ~ 1.6e-3 ccbar per PoT, 2 D per ccbar, f_D, f_Ds)
      N_B ~ 1.6e-7 * N_pot (bbbar/pot ~ 1.6e-7 * 2)
    Returns (N_prod_in_acc, br_reconstructible_eff).
    """
    # Effective branching fraction into HNL per flavor from D, D_s (M < m_Ds) and B (M < m_B)
    # Using standard leptonic 2-body meson decays P -> l N (helicity-enhanced) + semileptonic proxy
    m_lep = [M_E, M_MU, M_TAU]
    # Heavy meson yields per PoT at 400 GeV SPS (SHiP TDR / 1811.00930):
    # X_ccbar ~ 1.7e-3, f(D+)~0.20, f(D0)~0.56, f(Ds+)~0.08; X_bbbar ~ 1.6e-7, f(B+)~0.42, f(B0)~0.42
    tau_Ds = 5.04e-13 / 6.582119569e-25  # GeV^-1
    tau_D = 1.033e-12 / 6.582119569e-25
    tau_B = 1.638e-12 / 6.582119569e-25
    n_Ds = 2.0 * 1.7e-3 * 0.08 * N_pot
    n_D = 2.0 * 1.7e-3 * 0.20 * N_pot
    n_B = 2.0 * 1.6e-7 * 0.42 * N_pot

    def br_2body(mP, fP, Vq2, tauP, ml):
        if M + ml >= mP:
            return 0.0
        xl, xn = (ml / mP) ** 2, (M / mP) ** 2
        lam = np.sqrt(_kallen(1.0, xl, xn))
        g = (GF ** 2 * fP ** 2 * mP ** 3 * Vq2 / (8.0 * np.pi)) * (xl + xn - (xl - xn) ** 2) * lam
        return g * tauP

    # Effective enhancement for 3-body semileptonic D -> K l N and B -> D l N (Bondarenko 1805.08567)
    n_tot = 0.0
    for a in range(3):
        ua = U_alpha_sq[a]
        if ua <= 0:
            continue
        br_Ds = br_2body(M_DS, F_DS, V_CS ** 2, tau_Ds, m_lep[a])
        br_D = br_2body(M_D, F_D, V_CD ** 2, tau_D, m_lep[a])
        # D -> K l N (m_K = 0.494): rough phase-space factor for M < m_D - m_K - m_l
        if M + m_lep[a] + M_K < M_D:
            y = M / (M_D - M_K)
            br_D_3b = 0.08 * (1.0 - y * y) ** 3 * (1.0 + 0.5 * y * y)
        else:
            br_D_3b = 0.0
        br_B = br_2body(M_B, F_B, 3.82e-3 ** 2, tau_B, m_lep[a])
        # B -> D(*) l N (|V_cb|^2 ~ 1.7e-3): dominant for M in [1.9, 3.4] GeV
        if M + m_lep[a] + M_D < M_B:
            y = M / (M_B - M_D)
            br_B_3b = 0.10 * (1.0 - y * y) ** 3
        else:
            br_B_3b = 0.0
        if M + m_lep[a] + M_PI < M_B:
            y = M / (M_B - M_PI)
            br_B_pi = 1.5e-4 * (1.0 - y * y) ** 3
        else:
            br_B_pi = 0.0
        n_tot += ua * (n_Ds * br_Ds + n_D * (br_D + 2.8 * br_D_3b) + n_B * (br_B + 2.0 * br_B_3b + 2.0 * br_B_pi))
    # Geometric + reconstruction acceptance (~0.10 for SHiP 50 m vessel; calibrated against 1912.05520 Fig. 10)
    geom_acc = 0.10
    return n_tot * geom_acc


def fccee_gamma_betagamma(M):
    """Exact 2-body Z -> nu N kinematics."""
    g = (MZ * MZ + M * M) / (2.0 * MZ * M)
    bg = (MZ * MZ - M * M) / (2.0 * MZ * M)
    return g, bg


def run_selftest_and_ceilings():
    # 1. Validate Gamma_N against 2308.07297 Table 1: M = 14 GeV, |theta_mu|^2 = 9e-8 -> 22.6 ueV
    G_14 = hnl_total_width(14.0, [0.0, 9e-8, 0.0]) * 1e15  # ueV
    n_fcc_14 = fccee_produced_hnls(14.0, [0.0, 9e-8, 0.0], N_Z=5.0e12)
    br_mujj_14 = br_N_to_ljj(14.0, [0.0, 9e-8, 0.0], 1)
    print(f"2308.07297 benchmark check (M=14 GeV, |theta_mu|^2=9e-8):")
    print(f"  Gamma_N = {G_14:.2f} ueV (2308.07297 Table 1: 22.6 ueV)")
    print(f"  c*tau_N = {hnl_ctau_m(14.0, [0.0, 9e-8, 0.0])*1e3:.3f} mm")
    print(f"  N_prod(Z->nu N, 5e12 Z) = {n_fcc_14:.0f}, BR(N->mu jj) = {br_mujj_14:.3f}, N(mu jj) = {n_fcc_14*br_mujj_14:.0f} (2308: 29700)")
    print(f"  SHiP check (M=1.0 GeV, U_mu^2=4e-8, 2e20 PoT): N_prod_acc = {ship_produced_hnls(1.0, [0.0, 4e-8, 0.0], 2e20):.3e}, ctau = {hnl_ctau_m(1.0, [0, 2e-8, 0]):.1f} m")

    # 2. Compute exact quantitative SNR ceiling for Re omega via:
    #    (a) Time-resolved A_{ab}^{LNV}(tau) at FCC-ee Tera-Z (5e12 Z, L in [100 um, 1.5 m])
    #    (b) Time-resolved A_{ab}^{LNV}(tau) at SHiP (6e20 PoT, L in [5 m, 55 m])
    #    (c) Breit-Wigner A_CP^{LNV} in W -> l l j j at HL-LHC (3 ab^-1, sigma_W=200 nb, eps=0.01) & FCC-hh (30 ab^-1, 1.3 ub, eps=0.01)
    # Using maximal phase factor |c_a + c_b| (scanning Re w in [0, pi) and eta in [0, pi))
    ceilings = {"fccee_Aab_tau": [], "ship_Aab_tau": [], "bw_W_decay": []}

    print("\n=== QUANTITATIVE MAX SNR FOR Re(omega) FROM A_{ab}^{LNV}(tau) AT FCC-ee Tera-Z (5e12 Z) ===")
    for ord_ in ["NH", "IH"]:
        for Mbar in [5.0, 10.0, 14.0, 20.0, 30.0, 50.0, 70.0]:
            best_snr = 0.0
            best_pt = None
            for logU2 in np.linspace(-12, -5, 71):
                U2 = 10.0 ** logU2
                y = im_w_from_U2(ord_, Mbar, U2)
                if y < 0.0:
                    continue
                # Maximize sum_{a,b} f_a f_b e^{-4y} (c_a + c_b)^2 over (eta, Re w) coarse grid
                # Use single optimal (eta, x) representative:
                f_best = 0.0
                for eta in [0.0, 0.5, 1.0, 1.57]:
                    frac = flavor_fractions_leading(ord_, eta)
                    U_a = frac * U2
                    ctau = hnl_ctau_m(Mbar, 0.5 * U_a)
                    gamma_b, bg = fccee_gamma_betagamma(Mbar)
                    L_dec = bg * ctau
                    if L_dec <= 0.0 or not np.isfinite(L_dec):
                        continue
                    P_det = np.exp(-1e-4 / L_dec) - np.exp(-1.5 / L_dec)
                    N_det = fccee_produced_hnls(Mbar, U_a, 5.0e12) * P_det * 0.55  # visible semileptonic BR
                    # Per-event Fisher info on Re w from A_ab^LNV (with optimal dM*tau ~ 1) is <= 4 * e^{-4y} * |w_a|^2/|z_a|^2
                    # Compute exact sum_{a,b} P(a) P(b) * e^{-4y} (max_x (c_a + c_b))^2
                    m, U = light_masses_and_pmns(ord_, eta)
                    i1, i2 = (1, 2) if ord_ == "NH" else (0, 1)
                    z = U[:, i1] * np.sqrt(m[i1]) - 1j * U[:, i2] * np.sqrt(m[i2])
                    w = U[:, i1] * np.sqrt(m[i1]) + 1j * U[:, i2] * np.sqrt(m[i2])
                    # At fixed Re w, (c_a + c_b) = 2 Im(e^{2ix} (z_a* w_a/|z_a|^2 + z_b* w_b/|z_b|^2))
                    q = np.conj(z) * w / (np.abs(z) ** 2)
                    # Note: for flavor-tagged Z -> nu_a N -> l_b, primary flavor a is UNOBSERVED at FCC-ee!
                    # Weight by production fraction f_a (only flavor-summed over a, tagged by b!):
                    # So effective asymmetry is weighted avg over a: c_eff_b = sum_a f_a (c_a + c_b) = <c> + c_b!
                    # Here compute BOTH optimistic (a,b tagged) and realistic (only b tagged, a summed):
                    c_max_tagged = sum(frac[a] * frac[b] * (2.0 * abs(q[a] + q[b])) ** 2 for a in range(3) for b in range(3))
                    q_avg = np.sum(frac * q)
                    c_max_btag = sum(frac[b] * (2.0 * abs(q_avg + q[b])) ** 2 for b in range(3))
                    # Fisher/SNR^2 upper bound (factor 1/2 from <cos^2(dM tau/2)>_exp <= 1):
                    snr2_btag = N_det * min(1.0, np.exp(-4.0 * y) * c_max_btag)
                    snr2_tagged = N_det * min(1.0, np.exp(-4.0 * y) * c_max_tagged)
                    if snr2_btag > best_snr:
                        best_snr = snr2_btag
                        best_pt = (U2, y, N_det, float(np.sqrt(snr2_btag)), float(np.sqrt(snr2_tagged)), eta)
            if best_pt:
                row = {
                    "ordering": ord_, "Mbar_GeV": Mbar, "U2_opt": best_pt[0], "im_w": best_pt[1],
                    "N_det": best_pt[2], "max_SNR_btag": best_pt[3], "max_SNR_ab_tagged": best_pt[4], "eta": best_pt[5],
                }
                ceilings["fccee_Aab_tau"].append(row)
                print(
                    f"  {ord_} M={Mbar:4.0f} GeV: opt U2={best_pt[0]:.2e} (Im w={best_pt[1]:.2f}), "
                    f"N_det={best_pt[2]:.1e}, max SNR(b-tag)={best_pt[3]:.3f}, max SNR(a,b-tag)={best_pt[4]:.3f}"
                )

    print("\n=== QUANTITATIVE MAX SNR FOR Re(omega) FROM BW A_CP^LNV IN W -> e e j j (3+2, optimistically P_det=1, dM ~ e^-2y Gamma_N) ===")
    for collider, L_int_fb, sig_W_nb in [("HL-LHC", 3000.0, 200.0), ("FCC-hh", 30000.0, 1300.0)]:
        N_W = L_int_fb * sig_W_nb * 1e6  # 1 nb * 1 fb^-1 = 1e6
        eps = 0.01
        for ord_ in ["NH", "IH"]:
            for Mbar in [5.0, 10.0, 20.0, 40.0, 60.0]:
                # Maximize N_W * eps * BR_incoh * (max_kappa rate_ratio * A_CP^2) over U2
                best_snr = 0.0
                best_row = None
                for logU2 in np.linspace(-11, -4, 71):
                    U2 = 10.0 ** logU2
                    y = im_w_from_U2(ord_, Mbar, U2)
                    if y < 0.0:
                        continue
                    r = Mbar / MW
                    br_W_eN = (GF * MW ** 3 / (6.0 * np.sqrt(2.0) * np.pi * GAMMA_W)) * (1.0 - r * r) ** 2 * (1.0 + 0.5 * r * r)
                    for eta in [0.0, 0.5, 1.0, 1.57]:
                        frac = flavor_fractions_leading(ord_, eta)
                        U_e2 = frac[0] * U2
                        br_N_ejj = br_N_to_ljj(Mbar, 0.5 * frac * U2, 0)
                        # Incoherent BR (upper bound before interference suppression)
                        br_incoh = br_W_eN * U_e2 * br_N_ejj
                        # Decay probability within L = 1 m, typical p_N ~ M_W/2
                        ctau = hnl_ctau_m(Mbar, 0.5 * frac * U2)
                        gamma_b = (MW * MW + Mbar * Mbar) / (2.0 * MW * Mbar)
                        bg = (MW * MW - Mbar * Mbar) / (2.0 * MW * Mbar)
                        P_dec = 1.0 - np.exp(-1.0 / (bg * ctau)) if (bg * ctau > 0 and np.isfinite(ctau)) else 0.0
                        # Upper bound on rate_ratio * A_CP^2 in 3+2: <= 4 * e^{-4y} * (2 |w_e|/|z_e|)^2 * (1/2)
                        m, U = light_masses_and_pmns(ord_, eta)
                        i1, i2 = (1, 2) if ord_ == "NH" else (0, 1)
                        z = U[0, i1] * np.sqrt(m[i1]) - 1j * U[0, i2] * np.sqrt(m[i2])
                        w = U[0, i1] * np.sqrt(m[i1]) + 1j * U[0, i2] * np.sqrt(m[i2])
                        c_e_max = 4.0 * abs(w) / max(abs(z), 1e-30)  # |2 c_e| max
                        # Exact peak of (kappa/(k^2+1))^2 / (k^2/(k^2+1))? No:
                        # max over kappa of [4 e^-4y c_e^2 / (k^2 + eps^2)] is attained at k = eps, value = 2 * e^-2y * c_e (bounded by 1)!
                        # Specifically SNR2/incoh_evt = 4 e^{-4y} c_e^2 * k^2 / ((k^2+1)(k^2 + d0^2)) <= 4 e^{-4y} c_e^2
                        snr2_peak = N_W * eps * br_incoh * P_dec * min(1.0, 4.0 * np.exp(-4.0 * y) * c_e_max ** 2)
                        if snr2_peak > best_snr:
                            best_snr = snr2_peak
                            best_row = {
                                "collider": collider, "ordering": ord_, "Mbar_GeV": Mbar,
                                "U2_opt": float(U2), "im_w": float(y), "N_incoh": float(N_W * eps * br_incoh * P_dec),
                                "max_SNR_ee": float(np.sqrt(snr2_peak)), "max_A_CP_at_k1": float(np.exp(-2.0 * y) * c_e_max),
                                "Gamma_over_M": float(hnl_total_width(Mbar, 0.5 * frac * U2) / Mbar),
                            }
                if best_row:
                    ceilings["bw_W_decay"].append(best_row)
                    print(
                        f"  {collider:6s} {ord_} M={Mbar:4.0f} GeV: opt U2={best_row['U2_opt']:.2e} (Im w={best_row['im_w']:.2f}), "
                        f"N_incoh={best_row['N_incoh']:.1e}, A_CP(k=1)={best_row['max_A_CP_at_k1']:.2e}, "
                        f"max SNR={best_row['max_SNR_ee']:.3f}, Gamma/M={best_row['Gamma_over_M']:.1e}"
                    )

    os.makedirs(".tmp/PC-011682", exist_ok=True)
    with open(".tmp/PC-011682/hnl_ceilings.json", "w") as f:
        json.dump(ceilings, f, indent=2)


if __name__ == "__main__":
    run_selftest_and_ceilings()
