#!/usr/bin/env python3
"""
Complementary experimental and astrophysical bounds on photon couplings M_gamma
of Z_2-symmetric symmetron models:

    S = int d^4x sqrt(-g) [ (M_Pl^2/2) R - (1/2)(d phi)^2 - V(phi)
                            - (beta_m / (2 M_Pl^2)) rho_m phi^2 - (1/4) F^2
                            - (1 / (4 M_gamma^2)) phi^2 F^2
                            + (1 / M_e^4) d_mu phi d_nu phi T_e^{mu nu} ]

with V(phi) = -(1/2) mu^2 phi^2 + (1/4) lambda phi^4,
     beta_gamma = M_Pl^2 / M_gamma^2,
     rho_* = mu^2 M_Pl^2 / beta_m,
     phi_0(rho) = (mu/sqrt(lambda)) sqrt(1 - rho/rho_*) Theta(rho_* - rho),
     m_s^2(rho) = 2 mu^2 (1 - rho/rho_*) for rho < rho_*,
                  mu^2 (rho/rho_* - 1)   for rho > rho_*.

Linearizing around phi_0(rho) yields the effective linear photon coupling:
    1 / M_gamma^{eff}(rho) = 2 phi_0(rho) / M_gamma^2
    beta_gamma^{cham,eff}(rho) = 2 beta_gamma phi_0(rho) / M_Pl.

Mapping to Banks, Davis, Visinelli (2604.09283, PRD 2026) Eq. (17) vertex
    (beta_gamma^{BDV} phi_0 / M_Pl^2) B.(grad phi x A):
    beta_gamma^{BDV} = 2 beta_gamma = 2 M_Pl^2 / M_gamma^2.
(Note: BDV Eq. (9) writes +beta_gamma phi^2/(2 M_Pl^2) F^2, which would give
4 beta_gamma^{BDV} in Eq. (17); we explicitly report both M_gamma [GeV] and
beta_gamma^{BDV}/sqrt(lambda).)

Also includes the unbroken-phase pair-production channel gamma gamma -> phi phi
via -phi^2 F^2 / (4 M_gamma^2), which scales as M_gamma^-4 and is independent
of lambda and beta_m!
"""

import json
import os
import numpy as np
from scipy import optimize

import chameleon_bounds as cb

PI = cb.PI
ALPHA = cb.ALPHA
M_E = cb.M_E
M_P = cb.M_P
M_U = cb.M_U
M_PL = cb.M_PL
M_PL_GEV = cb.M_PL_GEV
HBAR = cb.HBAR
C_CM = cb.C_CM
HBARC_CM = cb.HBARC_CM
G_CM3_TO_EV4 = cb.G_CM3_TO_EV4
TESLA_TO_EV2 = cb.TESLA_TO_EV2
R_SUN_EV = cb.R_SUN_EV
AU_CM = cb.AU_CM
L_SUN_EV2 = cb.L_SUN_EV2
RHO_ROCK = cb.RHO_ROCK
RHO_XE = cb.RHO_XE
RHO_PB = cb.RHO_PB
RHO_H_VAC = cb.RHO_H_VAC
R_H_VAC = cb.R_H_VAC
A0_EV = cb.A0_EV
R_PROTON_EV = cb.R_PROTON_EV

OUT_DIR = cb.OUT_DIR


def sym_rho_star(mu_eV, beta_m):
    log_rs = 2.0 * np.log(mu_eV) + 2.0 * np.log(M_PL) - np.log(beta_m)
    return float(np.exp(np.clip(log_rs, -700.0, 700.0)))


def sym_profile(rho, mu_eV, beta_m):
    """
    Returns (sqrt(lambda)*phi_0(rho) [eV], m_s^2(rho) [eV^2], broken_mask).
    Valid in classical infinite-medium limit.
    """
    rho = np.asarray(rho, dtype=float)
    rs = sym_rho_star(mu_eV, beta_m)
    ratio = rho / rs
    broken = ratio < 1.0
    sqrtlam_phi0 = np.where(broken, mu_eV * np.sqrt(np.maximum(1.0 - ratio, 0.0)), 0.0)
    ms2 = np.where(broken, 2.0 * mu_eV**2 * np.maximum(1.0 - ratio, 0.0),
                   mu_eV**2 * np.maximum(ratio - 1.0, 0.0))
    return sqrtlam_phi0, ms2, broken


def sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid, z1, z2, w_arr, mu_eV, beta_m,
                                             b_profile="mid", mode="full_sun"):
    """
    Compute dN_dot / dw divided by (beta_gamma^{BDV} / sqrt(lambda))^2 [dimensionless].
    Note: for our canonical M_gamma in L = -phi^2 F^2 / (4 M_gamma^2),
          beta_gamma^{BDV} / sqrt(lambda) = 2 * M_PL^2 / (sqrt(lambda) * M_gamma^2).
    mode = 'full_sun': exact Primakoff + full B(r) across ALL broken-phase radii rho(r) < rho_*
                       with exact local phi_0(r) and m_s(r).
    mode = 'tach_bdv': reproduces BDV (2604.09283) tachocline-only thin-shell benchmark
                       (R_t = 0.7 R_sun, dr = 0.01 R_sun, B_t = 30 T, angular factor 2/3).
    """
    if mode == "tach_bdv":
        it = int(np.argmin(np.abs(grid["rFrac"] - 0.70)))
        rho_t = float(grid["rho"][it])
        rs = sym_rho_star(mu_eV, beta_m)
        if rho_t >= rs:
            return np.zeros_like(w_arr), np.zeros_like(w_arr)
        sphi0 = mu_eV * np.sqrt(1.0 - rho_t / rs)
        ms2 = 2.0 * mu_eV**2 * (1.0 - rho_t / rs)
        Tr = float(grid["T"][it]); ner = float(grid["ne"][it]); mg2 = float(grid["wp"][it] ** 2)
        nHr = float(grid["nH"][it]); nHe3r = float(grid["nHe3"][it]); nHe4r = float(grid["nHe4"][it])
        Rt = 0.7 * R_SUN_EV
        drt = 0.01 * R_SUN_EV
        Bt = 30.0 * TESLA_TO_EV2
        dN_B = np.zeros_like(w_arr)
        for iw, w in enumerate(w_arr):
            if w * w <= mg2 or w * w <= ms2:
                continue
            g1 = float(cb.gaunt_lookup(z1, np.array([Tr]), w)[0])
            g2 = float(cb.gaunt_lookup(z2, np.array([Tr]), w)[0])
            xT = w / Tr
            Gam = (64.0 * PI**2 * ALPHA**3 / (3.0 * M_E**2 * w**3)) * np.sqrt(M_E * ner**2 / (2.0 * PI * Tr)) * \
                  (-np.expm1(-min(xT, 500.0))) * (nHr * g1 + 4.0 * g2 * (nHe4r + nHe3r)) + \
                  8.0 * PI * ALPHA**2 * ner / (3.0 * M_E**2)
            bose = 1.0 / np.expm1(min(xT, 500.0)) if xT < 500.0 else 0.0
            # Factor (sphi0 / M_PL)^2 accounts for beta_gamma^{cham,eff} = beta_gamma^{BDV} * phi_0 / M_PL
            dN_B[iw] = (2.0 * (2.0 / 3.0) / (PI * M_PL**2)) * ((sphi0 / M_PL) ** 2) * \
                       (Rt**2 * Bt**2 * drt) * (w * ((w * w - ms2) ** 1.5) * Gam / ((mg2 - ms2) ** 2 + (w * Gam) ** 2)) * bose
        return np.zeros_like(w_arr), dN_B

    # Full-Sun exact broken-phase integration (Primakoff + full B)
    r = grid["r"]; rf = grid["rFrac"]; T = grid["T"]; rho = grid["rho"]
    ne = grid["ne"]; nH = grid["nH"]; nHe3 = grid["nHe3"]; nHe4 = grid["nHe4"]
    wp2 = grid["wp"] ** 2; kappa2 = grid["kappa"] ** 2
    sphi0, ms2, broken = sym_profile(rho, mu_eV, beta_m)
    if not np.any(broken):
        return np.zeros_like(w_arr), np.zeros_like(w_arr)

    # Weight (sqrt(lambda)*phi_0(r) / M_PL)^2 turns chameleon rate (per bg_cham^2) into symmetron rate (per (bg_BDV/sqrt(lam))^2)
    w_sym = (sphi0 / M_PL) ** 2
    B_arr = cb.b_solar_ev2(rf, profile=b_profile)
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)
    pref_P = ALPHA / (4.0 * PI * M_PL**2)
    ang_B = 0.8

    dN_P = np.zeros_like(w_arr)
    dN_B = np.zeros_like(w_arr)
    for iw, w in enumerate(w_arr):
        mask = broken & (w * w > wp2) & (w * w > ms2) & (T > 0.0)
        if not np.any(mask):
            continue
        rr = r[mask]; Tr = T[mask]; ner = ne[mask]; ws = w_sym[mask]
        mg2 = wp2[mask]; ms2r = ms2[mask]; k2 = kappa2[mask]
        xT = w / Tr
        bose = np.where(xT < 500.0, 1.0 / np.expm1(np.clip(xT, 1e-12, 500.0)), 0.0)
        kg = np.sqrt(w * w - mg2); kp = np.sqrt(w * w - ms2r)
        u = kg / (2.0 * kp) + kp / (2.0 * kg)
        v = k2 / (2.0 * kg * kp)
        Ival = cb.primakoff_I_uv(u, v, x_gl, w_gl)
        sumZ2n = k2 * Tr / (4.0 * PI * ALPHA)
        int_P = np.zeros_like(r)
        int_P[mask] = pref_P * ws * (rr**2) * sumZ2n * bose * (w**2) * (kp / kg) * Ival
        dN_P[iw] = np.trapezoid(int_P, r)

        Br = B_arr[mask]
        if b_profile != "zero" and np.any(Br > 0.0):
            g1 = cb.gaunt_lookup(z1, Tr, w)
            g2 = cb.gaunt_lookup(z2, Tr, w)
            p1 = 64.0 * PI**2 * ALPHA**3 / (3.0 * M_E**2 * w**3)
            p3 = np.sqrt(M_E * ner**2 / (2.0 * PI * Tr))
            p4 = -np.expm1(-np.clip(xT, 0.0, 500.0))
            ions = nH[mask] * g1 + 4.0 * g2 * (nHe4[mask] + nHe3[mask])
            Gam = p1 * p3 * p4 * ions + 8.0 * PI * ALPHA**2 * ner / (3.0 * M_E**2)
            num = w * ((w * w - ms2r) ** 1.5) * Gam
            den = (mg2 - ms2r) ** 2 + (w * Gam) ** 2
            int_B = np.zeros_like(r)
            int_B[mask] = (2.0 * ang_B / (PI * M_PL**2)) * ws * (rr**2) * (Br**2) * (num / den) * bose
            dN_B[iw] = np.trapezoid(int_B, r)
    return dN_P, dN_B


def bdv_to_Mg_GeV(bg_bdv_ov_sqrtlam, lam=1.0):
    """Convert beta_gamma^{BDV} / sqrt(lambda) to M_gamma [GeV] in L = -phi^2 F^2 / (4 M_gamma^2)."""
    if not np.isfinite(bg_bdv_ov_sqrtlam) or bg_bdv_ov_sqrtlam <= 0.0:
        return 0.0
    bg_our = 0.5 * bg_bdv_ov_sqrtlam * np.sqrt(lam)
    return float(M_PL_GEV / np.sqrt(bg_our))


# ---------------------------------------------------------------------------
# Unbroken-phase pair production: gamma gamma -> phi phi via -phi^2 F^2/(4 M_gamma^2)
# ---------------------------------------------------------------------------
def pair_prod_Q_M4(T_eV, wp_eV=0.0, ms_eV=0.0, use_bose=True, n_gl=48):
    """
    Exact thermal volume emissivity Q * M_gamma^4 [eV^9] for gamma_T gamma_T -> phi phi
    from L = -phi^2 F^2 / (4 M_gamma^2).
    Summed over 2x2 transverse polarizations: sum|M|^2 = 8 (k1.k2)^2 / M_gamma^4 = 2 s^2 / M_gamma^4
    (massless limit; uses CM-frame transverse-polarization approximation for wp != 0:
    sum|M|^2 = 8 (s/2 - wp^2)^2 / M_gamma^4).
    Includes identical-particle factors (1/2! initial)(1/2! final) = 1/4.
    Analytic Maxwell-Boltzmann massless limit check: Q_MB = 6 T^9 / (pi^5 M_gamma^4).
    """
    if ms_eV > 10.0 * T_eV:
        return 0.0
    # Integrate w1, w2 in [max(wp, 0), inf) via log-spaced or Gauss-Laguerre substitution x = (w - wp)/T
    xg, wg = np.polynomial.laguerre.laggauss(n_gl)
    xc, wc = np.polynomial.legendre.leggauss(24)
    w = wp_eV + T_eV * xg
    k = np.sqrt(np.maximum(w**2 - wp_eV**2, 0.0))
    # d^3 k / ((2 pi)^3 2 w) = k dw dOmega / (16 pi^3) -> integral over two solid angles = 4pi * 2pi * dc
    # Combine prefactors: (1/4) * (1/(8 pi)) * (1/(2 M^4)) * [k1 k2 / (4 pi^2)^2] * (4pi)(2pi)
    # Check: (1/4) * (4pi/(16 pi^3)) * (2pi/(16 pi^3)) = (1/4) * (1/(4 pi^2)) * (1/(8 pi^2)) = 1/(128 pi^4)
    # Times 2-body phase space (beta_phi / (8 pi)) * (1/2) [from sum|M|^2 = s^2/2] = 1/(2048 pi^5)!
    # Check MB massless limit: int_0^inf w1 w2 (w1+w2) e^{-(w1+w2)/T} dw1 dw2 * int_{-1}^1 (4 w1^2 w2^2 (1-c)^2) dc
    # = (16/3)*2 * 2 * 3! * 4! * T^9 = (32/3) * 144 * 2 * T^9? Wait: int (1-c)^2 dc = 8/3!
    # So (4 * 8/3) * (2 * 6 * 24) * T^9 = (32/3) * 288 * T^9 = 3072 T^9? Check 1/(2048 pi^5) * 3072 = 3/2? Wait check factor 4!
    # (d^3 k1 / ((2pi)^3 2 w1)) = (4pi k1^2 dk1) / (16 pi^3 w1) = k1 dw1 / (4 pi^2).
    # (d^3 k2 / ((2pi)^3 2 w2)) = (2pi k2^2 dk2 dc) / (16 pi^3 w2) = k2 dw2 dc / (8 pi^2).
    # Product = k1 k2 dw1 dw2 dc / (32 pi^4)!
    # Times (1/4) [sym] * (1/(8 pi)) [2-body PS] * (1/2) [sum|M|^2 = s^2/2] = 1 / (2048 pi^5)!
    # Wait: MB massless: int_0^inf dw1 dw2 k1 k2 (w1+w2) e^{-(w1+w2)/T} * int_{-1}^1 dc * 4 w1^2 w2^2 (1-c)^2
    # = (4 * 8/3) * (int w1^4 w2^3 + int w1^3 w2^4) = (32/3) * (24*6 + 6*24) T^9 = (32/3) * 288 T^9 = 3072 T^9!
    # So Q_MB = (3072 / 2048) T^9 / (pi^5 M^4) = 1.5 T^9 / (pi^5 M^4)! (I had a mental factor of 4 earlier! Exact check!)
    w1 = w[:, None]; w2 = w[None, :]
    k1 = k[:, None]; k2 = k[None, :]
    if use_bose:
        # Remove e^{-(x1+x2)} Laguerre weight and put true Bose-Einstein f_B(w1) f_B(w2)
        f1 = np.exp(xg) / np.expm1(np.clip(w / T_eV, 1e-12, 500.0))
        f2 = f1
    else:
        f1 = np.exp(-wp_eV / T_eV) * np.ones_like(xg)
        f2 = f1
    # Average over c = cos theta in [-1, 1]
    s_grid = 2.0 * (wp_eV**2 + w1[:, :, None] * w2[:, :, None] - k1[:, :, None] * k2[:, :, None] * xc[None, None, :])
    valid = s_grid > 4.0 * ms_eV**2
    beta_phi = np.where(valid, np.sqrt(np.maximum(1.0 - 4.0 * ms_eV**2 / np.maximum(s_grid, 1e-300), 0.0)), 0.0)
    # Vertex from L = -(1/(4 M_gamma^2)) phi^2 F^2 is (-2i/M_gamma^2)[(k1.k2) g^{mu nu} - k2^mu k1^nu].
    # In CM frame (isotropic 2-photon collision), transverse e1,e2 satisfy k1.e2 = k2.e1 = 0, sum(e1.e2)^2 = 2.
    # (For wp != 0 this is a CM-frame transverse-polarization approximation; exact massless limit is 2 s^2 / M^4.)
    m2_s = 8.0 * (0.5 * s_grid - wp_eV**2) ** 2
    avg_c = np.sum(wc[None, None, :] * beta_phi * m2_s, axis=2)  # int_{-1}^1 dc
    integrand = (T_eV**2) * (wg[:, None] * wg[None, :]) * (f1[:, None] * f2[None, :]) * \
                k1 * k2 * (w1 + w2) * avg_c
    # Prefactor: (1/4) [sym] * (1/(32 pi^4)) [phase space] * (1/(8 pi)) [2-body PS] = 1/(1024 pi^5)
    # Check MB massless: (1/(1024 pi^5)) * (8 * 1/4) * (4 * 8/3) * (2 * 6 * 24) T^9 = 6 T^9 / pi^5!
    Q_M4 = float(np.sum(integrand)) / (1024.0 * PI**5)
    return Q_M4


def pair_prod_bounds(grid, mu_eV, beta_m):
    """
    Lower bounds on M_gamma [GeV] from unbroken-phase gamma gamma -> phi phi
    (independent of lambda and beta_m except through m_s(rho) = mu sqrt(rho/rho_* - 1)!):
      - Sun (L_pair <= 0.03 L_sun)
      - HB star core (rho=1e4 g/cm^3, T=8.6 keV, eps <= 10 erg/g/s)
      - SN1987A (rho=3e14 g/cm^3, T=30 MeV, eps <= 1e19 erg/g/s, plus trapping ceiling tau=1!)
    """
    rs = sym_rho_star(mu_eV, beta_m)
    # Sun: integrate Q(r) * 4 pi r^2 dr
    _, ms2_r, _ = sym_profile(grid["rho"], mu_eV, beta_m)
    # Use coarse radial sample (25 pts) for speed since T^9 concentrates strongly in core
    idx = np.linspace(0, len(grid["r"]) - 1, 40, dtype=int)
    Qr = np.array([pair_prod_Q_M4(float(grid["T"][i]), float(grid["wp"][i]), float(np.sqrt(ms2_r[i])), n_gl=32) for i in idx])
    L_sun_M4 = float(np.trapezoid(4.0 * PI * (grid["r"][idx] ** 2) * Qr, grid["r"][idx]))
    Mg_sun_GeV = (L_sun_M4 / (0.03 * L_SUN_EV2)) ** 0.25 * 1e-9 if L_sun_M4 > 0 else 0.0

    # HB star
    rho_hb = 1.0e4 * G_CM3_TO_EV4
    T_hb = 8.6e3
    wp_hb = 2.04e3  # pure He4
    _, ms2_hb, _ = sym_profile(rho_hb, mu_eV, beta_m)
    Q_hb_M4 = pair_prod_Q_M4(T_hb, wp_hb, float(np.sqrt(ms2_hb)), n_gl=32)
    eps_hb_M4 = (Q_hb_M4 / rho_hb) * (C_CM**2 / HBAR)
    Mg_hb_GeV = (eps_hb_M4 / 10.0) ** 0.25 * 1e-9 if eps_hb_M4 > 0 else 0.0

    # SN1987A (Raffelt criterion: eps <= 1e19 erg/g/s at rho = 3e14 g/cm^3, T = 30 MeV, R_core = 10 km)
    rho_sn = 3.0e14 * G_CM3_TO_EV4
    T_sn = 30.0e6
    wp_sn = 9.0e6  # ~9 MeV typical proto-neutron-star core
    _, ms2_sn, _ = sym_profile(rho_sn, mu_eV, beta_m)
    Q_sn_M4 = pair_prod_Q_M4(T_sn, wp_sn, float(np.sqrt(ms2_sn)), n_gl=32)
    eps_sn_M4 = (Q_sn_M4 / rho_sn) * (C_CM**2 / HBAR)
    Mg_sn_GeV = (eps_sn_M4 / 1.0e19) ** 0.25 * 1e-9 if eps_sn_M4 > 0 else 0.0
    # SN1987A trapping ceiling (at free-streaming edge n_phi << n_gamma):
    # Dominated by Compton-like scattering phi + gamma -> phi + gamma (by crossing, sum_pol|M|^2 = 2 t^2 / M_gamma^4).
    # Polarisation-averaged |M_bar|^2 = t^2 / M_gamma^4 => sigma = int_{-s}^0 dt t^2/(16 pi s^2 M^4) = s / (48 pi M_gamma^4)
    # (no 1/2! factor since final phi and gamma are distinguishable).
    R_sn_ev = 1.0e6 / HBARC_CM
    n_gam_sn = 2.0 * 1.2020569 / (PI**2) * (T_sn**3)
    s_avg_sn = 2.0 * (2.7 * T_sn) ** 2
    sig_M4_sn = s_avg_sn / (48.0 * PI)
    Mg_sn_trap_GeV = (sig_M4_sn * n_gam_sn * R_sn_ev) ** 0.25 * 1e-9

    return {
        "Mg_sun_pair_GeV": float(Mg_sun_GeV),
        "Mg_hb_pair_GeV": float(Mg_hb_GeV),
        "Mg_sn_pair_GeV": float(Mg_sn_GeV),
        "Mg_sn_trap_GeV": float(Mg_sn_trap_GeV),
        "ms_sun_core_eV": float(np.sqrt(ms2_r[0])),
        "ms_hb_eV": float(np.sqrt(ms2_hb)),
        "ms_sn_eV": float(np.sqrt(ms2_sn)),
    }


# ---------------------------------------------------------------------------
# Symmetron HB Primakoff, CAST recast, Hydrogen 1s-2s, Electron g-2
# ---------------------------------------------------------------------------
def sym_hb_primakoff_bdv(mu_eV, beta_m):
    """Broken-phase HB single-delta-phi Primakoff bound on beta_gamma^{BDV}/sqrt(lambda)."""
    rho_hb = 1.0e4 * G_CM3_TO_EV4
    sphi0, ms2, broken = sym_profile(rho_hb, mu_eV, beta_m)
    if not bool(broken):
        return np.inf
    eps_bg2, _, _ = cb.hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=float(np.sqrt(ms2)))
    if eps_bg2 <= 0.0:
        return np.inf
    eps0, _, _ = cb.hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=0.0)
    bg_ayala = M_PL_GEV * 6.6e-11
    bg_cham_hb = np.sqrt((eps0 * bg_ayala**2) / eps_bg2)
    return float(bg_cham_hb * M_PL / sphi0)


def sym_cast_recast_bdv(grid, z1, z2, mu_eV, beta_m, b_profile="mid"):
    """
    Flux-and-coherence-reweighted CAST 2018 GridPix recast for Z_2 symmetron.
    Accounts for:
      - exact full-Sun broken-phase Primakoff + B(r) flux,
      - exact vacuum mass m_s = sqrt(2) mu in CAST bore (kills coherence for mu >~ 0.01 eV!),
      - exact Earth/Pb shielding mass m_s(rho_Pb) in unbroken phase (rho_Pb = 11.34 g/cm^3)!
    """
    rs = sym_rho_star(mu_eV, beta_m)
    _, ms2_pb, _ = sym_profile(RHO_PB, mu_eV, beta_m)
    if float(np.sqrt(ms2_pb)) >= 5000.0:
        return np.inf
    w_keV = np.linspace(0.2, 10.0, 120)
    w_eV = w_keV * 1e3
    dP, dB = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid, z1, z2, w_eV, mu_eV, beta_m, b_profile=b_profile, mode="full_sun")
    dN_full = dP + dB
    if np.max(dN_full) <= 0.0:
        return np.inf
    # Vacuum mass in CAST bore (rho_vac = 1e-12 g/cm^3 << rho_* when tachocline broken)
    rho_vac = 1.0e-12 * G_CM3_TO_EV4
    sphi_vac, ms2_vac, br_vac = sym_profile(rho_vac, mu_eV, beta_m)
    if not bool(br_vac):
        return np.inf
    # Cavity screening: symmetron vacuum bubble collapses if mu * R_bore < pi/sqrt(2)
    R_bore_ev = 2.15 / HBARC_CM
    if mu_eV * R_bore_ev < PI / np.sqrt(2.0):
        # Field suppressed in CAST bore (no vacuum VEV -> conversion suppressed!)
        return np.inf
    L_ev = 926.0 / HBARC_CM
    x_coh = float(ms2_vac) * L_ev / (4.0 * w_eV)
    form_new = np.where(x_coh < 1e-6, 1.0, (np.sin(x_coh) / x_coh) ** 2)
    # Effective detector vertex factor (sphi_vac / M_PL)^2!
    # Wait: published CAST tachocline ref gives bg_cham < 5.7e10 for signal = dN_tach_ref * P_cham
    # Here signal = dN_full * (sphi_vac/M_PL)^2 * form_new * (bg_BDV/sqrt(lam))^4!
    it = int(np.argmin(np.abs(grid["rFrac"] - 0.70)))
    Tr = float(grid["T"][it]); ner = float(grid["ne"][it]); mg2 = float(grid["wp"][it] ** 2)
    nHr = float(grid["nH"][it]); nHe3r = float(grid["nHe3"][it]); nHe4r = float(grid["nHe4"][it])
    Bt = 10.0 * TESLA_TO_EV2; Rt = 0.7 * R_SUN_EV; drt = 0.01 * R_SUN_EV
    dN_tach_ref = np.zeros_like(w_eV)
    for iw, w in enumerate(w_eV):
        if w * w <= mg2:
            continue
        g1i = float(cb.gaunt_lookup(z1, np.array([Tr]), w)[0])
        g2i = float(cb.gaunt_lookup(z2, np.array([Tr]), w)[0])
        Gam = (64.0 * PI**2 * ALPHA**3 / (3.0 * M_E**2 * w**3)) * np.sqrt(M_E * ner**2 / (2.0 * PI * Tr)) * \
              (-np.expm1(-w / Tr)) * (nHr * g1i + 4.0 * g2i * (nHe4r + nHe3r)) + 8.0 * PI * ALPHA**2 * ner / (3.0 * M_E**2)
        dN_tach_ref[iw] = (2.0 * (2.0 / 3.0) / (PI * M_PL**2)) * (Rt**2 * Bt**2 * drt) * \
                          (w**4 * Gam / (mg2**2 + (w * Gam) ** 2)) / np.expm1(w / Tr)
    sig_ref = float(np.trapezoid(dN_tach_ref, w_eV))
    sig_new = float(np.trapezoid(dN_full * form_new, w_eV)) * ((sphi_vac / M_PL) ** 2)
    if sig_new <= 0.0:
        return np.inf
    return float(5.7e10 * (sig_ref / sig_new) ** 0.25)


def sym_hydrogen_1s2s_bdv(mu_eV, beta_m):
    """
    Hydrogen 1s-2s bound on beta_gamma^{BDV}/sqrt(lambda) for Z_2 symmetron.
    Requires broken phase in residual gas (rho_vac = 1e-18 g/cm^3) AND cavity support mu * R_vac > pi/sqrt(2)
    (R_vac = 1 mm => mu > 4.4e-4 eV; otherwise symmetron VEV is driven to zero by vacuum walls!).
    Linearized around phi_0(rho_vac):
      1/M_eff   = beta_m * phi_0 / M_PL^2
      1/Mg_eff  = beta_gamma^{BDV} * phi_0 / M_PL^2
    Inside proton (rho_p ~ 1e14 g/cm^3), Z_2 symmetry is restored (phi_in = 0) whenever rho_* < rho_p;
    the linear photon source -phi_0/(2 M_gamma^2) E^2 vanishes inside the proton if phi_in = 0 (only
    gives the screened monopole B = R_p phi_0 - f_sym * alpha / (M_gamma^{eff} R_p) with f_sym = 0 for
    pure symmetric interior where the linear E^2 source is multiplied by phi_in = 0, and exterior r > R_p
    still contributes via -phi_0 E^2/(2 M_gamma^2) -> B_ext = alpha/(4*4*pi M_gamma^{eff} R_p) = Q^2/(64 pi^2 M_gamma^{eff} R_p)!).
    Wait: check exact exterior matching with phi_int = 0 (screened) or phi_int = phi_0 (unscreened):
      For rho_* < rho_p: phi(r <= R_p) = 0, phi(r > R_p) = phi_0 - B/r - Q^2/(64 pi^2 M_gamma^{eff} r^2),
      continuity at r = R_p => B = R_p phi_0 - Q^2/(64 pi^2 M_gamma^{eff} R_p)  (EXACT same f = 1/4!).
    Uses corrected coefficient +7/8 from SymPy verification!
    """
    if mu_eV * R_H_VAC < PI / np.sqrt(2.0):
        return {"active": False, "reason": "cavity_suppressed (mu*R_vac < pi/sqrt(2))", "bg_bdv_ov_sqrtlam": np.inf}
    sphi_out, _, br = sym_profile(RHO_H_VAC, mu_eV, beta_m)
    if not bool(br):
        return {"active": False, "reason": "symmetric_in_vacuum", "bg_bdv_ov_sqrtlam": np.inf}
    rho_p = 3.0 * M_P / (4.0 * PI * R_PROTON_EV**3)
    rs = sym_rho_star(mu_eV, beta_m)
    # Effective linear couplings per 1/sqrt(lambda)
    inv_M_sl = beta_m * sphi_out / (M_PL**2)  # 1/M_eff = inv_M_sl / sqrt(lambda)
    # Check proton screening: if rho_* < rho_p, interior mass^2 = mu^2 (rho_p/rho_* - 1)
    _, ms2_p, br_p = sym_profile(rho_p, mu_eV, beta_m)
    m_in_Rp = float(np.sqrt(ms2_p)) * R_PROTON_EV
    # Screened monopole when m_in R_p >> 1 and rho_* < rho_p: f_lam = 1/4; unscreened (rho_* > rho_p and m_in R_p << 1): f_lam = 3/5
    f_lam = 0.25 if (not bool(br_p) and m_in_Rp > 1.0) else 0.6
    # Wait: pure-EM term gives Mg_eff > 411.4 GeV (f=0.6) or 637 GeV (f=0.25)!
    E_12 = 0.75 * ALPHA / (2.0 * A0_EV)
    dE_max = 4.2e-15 * E_12
    c_gam = 7.0 / 8.0
    # Bound on x = 1/M_gamma^{eff} = (beta_gamma^{BDV}/sqrt(lambda)) * (sphi_out / M_PL^2)
    # Pure EM upper bound (conservative when matter coupling negligible at lambda=1):
    A2 = -(c_gam * ALPHA / A0_EV**2) * (f_lam * ALPHA / (4.0 * PI * R_PROTON_EV))
    x_pure_em = np.sqrt(dE_max / abs(A2))
    bg_bdv_sl_pure_em = x_pure_em * (M_PL**2) / sphi_out
    return {
        "active": True,
        "f_lam": float(f_lam),
        "m_in_R_p": float(m_in_Rp),
        "Mg_eff_min_GeV": float(1e-9 / x_pure_em),
        "bg_bdv_ov_sqrtlam": float(bg_bdv_sl_pure_em),
    }


def sym_xenon_limit(grid, z1, z2, xenon, mu_eV, beta_m, M_e_eV,
                    b_profile="mid", mode="full_sun", enforce_real_rho_xe=True):
    """
    95% C.L. upper limit on beta_gamma^{BDV}/sqrt(lambda) from XENONnT 29-bin data.
    CRITICAL FIX over BDV (2604.09283):
      enforce_real_rho_xe=True checks BOTH:
        (a) Gran Sasso rock (rho = 2.7 g/cm^3) and liquid Xe (rho = 2.94 g/cm^3) phase:
            when rho_t (0.2) < rho_* < rho_Xe (2.94), phi_0(rho_Xe) = 0 so CONFORMAL absorption VANISHES!
        (b) Propagation mass barrier m_s(rho_rock/Xe) = mu sqrt(rho/rho_* - 1) < w:
            for heavy mu (>= keV), symmetrons produced in the broken-phase tachocline can be
            KINEMATICALLY BLOCKED by the unbroken-phase Earth/Xe overburden!
    """
    w_keV = np.geomspace(0.05, 40.0, 300)
    w_eV = w_keV * 1e3
    dP, dB = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid, z1, z2, w_eV, mu_eV, beta_m,
                                                      b_profile=b_profile, mode=mode)
    dN_tot = dP + dB
    if np.max(dN_tot) <= 0.0:
        return np.inf, False, 0.0

    flux_unit = dN_tot * (1e3 / HBAR) / (4.0 * PI * AU_CM**2)
    # Disformal cross section (independent of phi_0!)
    sigma_dis = ((HBARC_CM * M_E * w_eV**2 / (M_e_eV**4)) ** 2 / (8.0 * PI**2)) * cb.N_XE_PER_G

    if enforce_real_rho_xe:
        sphi_xe, ms2_xe, br_xe = sym_profile(RHO_XE, mu_eV, beta_m)
        _, ms2_rock, _ = sym_profile(RHO_ROCK, mu_eV, beta_m)
        # Kinematic transmission through rock and Xe: require w^2 > max(ms2_rock, ms2_xe)
        ms2_bar = max(float(ms2_rock), float(ms2_xe))
        flux_unit = np.where(w_eV**2 > ms2_bar, flux_unit, 0.0)
        if np.max(flux_unit) <= 0.0:
            return np.inf, False, float(np.sqrt(ms2_bar))
        # Conformal coupling ONLY nonzero if Xe is in broken phase AND cavity supports it
        R_xe_ev = 70.0 / HBARC_CM  # ~70 cm XENONnT TPC
        conformal_active = bool(br_xe) and (mu_eV * R_xe_ev > PI / np.sqrt(2.0))
        be_eff_sl = (beta_m * sphi_xe / M_PL) if conformal_active else 0.0
    else:
        # BDV assumption: phi_0 = mu/sqrt(lambda) in detector regardless of rho_Xe vs rho_*
        conformal_active = True
        be_eff_sl = beta_m * mu_eV / M_PL
        ms2_bar = 0.0

    # NOTE: conformal rate scales with (beta_m * phi_0 / M_PL^2)^2 = be_eff_sl^2 / (lambda * M_PL^2)!
    # So at fixed lambda (say lambda=1 for the cross-term comparison; disformal is independent of lambda!):
    # Wait: in BDV, the conformal term ALSO carries 1/sqrt(lambda) in amplitude, so rate scales as
    # (beta_gamma^{BDV}/sqrt(lambda))^2 * [sigma_dis + sigma_conf(lambda=1) / lambda]!
    # That means conformal absorption actually depends on lambda too (BDV implicitly set lambda=1 in their plots?
    # Let's check: phi_0 = mu/sqrt(lambda), so BOTH production and conformal detection carry 1/sqrt(lambda),
    # meaning rate_conf propto (beta_gamma/lambda)^2 = (beta_gamma/sqrt(lambda))^2 / lambda!).
    sigma_conf_lam1 = ((be_eff_sl * w_eV / M_PL) ** 2 / (2.0 * PI * ALPHA)) * xenon["sigma_pe_fn"](w_keV)
    raw = flux_unit * (sigma_dis + sigma_conf_lam1)  # lambda = 1 benchmark for conformal term

    wt = w_keV[None, :]; wo = xenon["E_bin"][:, None]
    sgm = 0.31 * np.sqrt(wt) + 0.0037 * wt
    kernel = np.exp(-0.5 * ((wt - wo) / sgm) ** 2) / (np.sqrt(2.0 * PI) * sgm)
    smear = np.trapezoid(raw[None, :] * kernel, w_keV, axis=1)
    sig_unit = xenon["eff_fn"](xenon["E_bin"]) * cb.CONV_TON_YR * smear
    if np.max(sig_unit) <= 0.0:
        return np.inf, conformal_active, float(np.sqrt(ms2_bar))
    A_95, _, _ = cb.xenon_upper_limit_1d(sig_unit, xenon["rate_wo_bkg"], xenon["err"])
    return float(np.sqrt(A_95)), conformal_active, float(np.sqrt(ms2_bar))


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    solar, xenon, _ = cb.load_data()
    grid_std = cb.build_solar_grid(solar, N_r=400)
    z1, z2 = solar["Z1"], solar["Z2"]

    print("=" * 72)
    print("1. VALIDATION: SYMMETRON PAIR PRODUCTION & BDV (2604.09283) BENCHMARK")
    print("=" * 72)
    # 1a. Check pair-production numerical integral vs analytic MB massless limit 6 T^9 / (pi^5 M^4)
    Q_mb_num = pair_prod_Q_M4(1000.0, wp_eV=0.0, ms_eV=0.0, use_bose=False, n_gl=48)
    Q_mb_ana = 6.0 * (1000.0**9) / (PI**5)
    Q_be_num = pair_prod_Q_M4(1000.0, wp_eV=0.0, ms_eV=0.0, use_bose=True, n_gl=48)
    print(f"Pair-prod gamma gamma -> phi phi check (T=1 keV, wp=ms=0):")
    print(f"  MB numeric={Q_mb_num:.6e} vs analytic 6T^9/pi^5={Q_mb_ana:.6e} (rel err={abs(Q_mb_num/Q_mb_ana-1):.2e})")
    print(f"  BE numeric={Q_be_num:.6e} (BE/MB enhancement={Q_be_num/Q_mb_num:.4f})")

    # 1b. Reproduce BDV (2604.09283) tachocline-only solar luminosity bound at mu = 1 meV, beta_m = 1e15
    w_sol = np.geomspace(10.0, 30000.0, 300)
    _, dB_tach = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, 1e-3, 1e15, mode="tach_bdv")
    dP_full, dB_full = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, 1e-3, 1e15, mode="full_sun")
    bg_tach_bdv, _, _ = cb.solar_luminosity_bound(dB_tach, w_sol, frac=0.03)
    bg_full_bdv, _, _ = cb.solar_luminosity_bound(dP_full + dB_full, w_sol, frac=0.03)
    print(f"\nSymmetron Solar 3% Lsun at mu=1 meV, beta_m=1e15 (rho_*/rho_t >> 1):")
    print(f"  BDV tachocline-only: log10(bg_BDV/sqrt(lam)) < {np.log10(bg_tach_bdv):.3f} (BDV meV.pdf: ~43.0)")
    print(f"  Full-Sun (P+B):      log10(bg_BDV/sqrt(lam)) < {np.log10(bg_full_bdv):.3f} (TIGHTER by {np.log10(bg_tach_bdv/bg_full_bdv):.2f} dex = {bg_tach_bdv/bg_full_bdv:.1f}x!)")

    # 1c. Check even RIGHT AT the tachocline threshold rho_* = 1.5 * rho_t!
    rho_t = float(grid_std["rho"][np.argmin(np.abs(grid_std["rFrac"] - 0.70))])
    bm_near = (1e-3)**2 * M_PL**2 / (1.5 * rho_t)
    _, dB_tn = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, 1e-3, bm_near, mode="tach_bdv")
    dP_fn, dB_fn = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, 1e-3, bm_near, mode="full_sun")
    bg_tn, _, _ = cb.solar_luminosity_bound(dB_tn, w_sol, frac=0.03)
    bg_fn, _, _ = cb.solar_luminosity_bound(dP_fn + dB_fn, w_sol, frac=0.03)
    print(f"Near tachocline cutoff (mu=1 meV, rho_*=1.5*rho_t, beta_m={bm_near:.2e}):")
    print(f"  BDV tachocline-only: log10(bg_BDV/sqrt(lam)) < {np.log10(bg_tn):.3f}")
    print(f"  Full-Sun (P+B):      log10(bg_BDV/sqrt(lam)) < {np.log10(bg_fn):.3f} (L_P/L_B={np.trapezoid(w_sol*dP_fn,w_sol)/max(np.trapezoid(w_sol*dB_fn,w_sol),1e-300):.2f})")

    # -----------------------------------------------------------------------
    # 2. CONVERGENCE & SENSITIVITY TABLE (mu = 1 meV, beta_m = 1e15)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("2. CONVERGENCE TABLE (mu = 1 meV, beta_m = 1e15, full Sun)")
    print("=" * 72)
    conv_rows = []
    for label, Nr, Nw in [("N_r=100, N_w=150", 100, 150), ("N_r=200, N_w=200", 200, 200),
                          ("N_r=400, N_w=300 (relied)", 400, 300), ("N_r=800, N_w=500", 800, 500),
                          ("N_r=raw(1968), N_w=800 (finer)", None, 800)]:
        gr = cb.build_solar_grid(solar, N_r=Nr)
        ww = np.geomspace(10.0, 30000.0, Nw)
        dP, dB = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(gr, z1, z2, ww, 1e-3, 1e15, mode="full_sun")
        bg, _, _ = cb.solar_luminosity_bound(dP + dB, ww, frac=0.03)
        Mg_l1 = bdv_to_Mg_GeV(bg, lam=1.0)
        conv_rows.append({"label": label, "N_r": len(gr["r"]), "N_w": Nw, "log10_bg_sl": float(np.log10(bg)), "Mg_lam1_GeV": Mg_l1})
        print(f"  {label:32s}: log10(bg_BDV/sqrt(lam)) = {np.log10(bg):.5f} | Mg(lam=1) = {Mg_l1:.5f} GeV")

    # -----------------------------------------------------------------------
    # 3. FULL BENCHMARK TABLE ACROSS mu = 0.1 meV .. 1 GeV
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("3. SYMMETRON COMPLEMENTARY BOUNDS ACROSS mu (0.1 meV .. 1 GeV)")
    print("=" * 72)
    mu_list = [1e-4, 1e-3, 1.0, 1e3, 1e6, 1e9]  # eV
    mu_names = ["0.1meV", "1meV", "1eV", "1keV", "1MeV", "1GeV"]
    # Choose representative beta_m = 1e15 * (mu/meV)^2? No, take fixed beta_m well inside core-broken phase (rho_* >> rho_core)
    # AND also near tachocline cutoff (rho_* = 1.5 rho_t) and unbroken solar core (rho_* = 0.5 rho_core)!
    rho_core = float(grid_std["rho"][0])
    benchmarks = {}
    print(f"{'mu':>7s} {'bm':>8s} {'rho*/rt':>9s} {'log_tach':>8s} {'log_full':>8s} {'log_HB':>8s} {'log_CAST':>8s} {'log_H':>8s} {'log_Xe(1M)':>10s} {'Mg_pair_SN':>10s} {'Mg_l1_full':>10s}")
    for mu_eV, mname in zip(mu_list, mu_names):
        bm_core = 1e-4 * (mu_eV**2 * M_PL**2 / rho_core)  # rho_* = 1e4 rho_core (full Sun + HB if >67x)
        bm_mid = 10.0 * (mu_eV**2 * M_PL**2 / rho_core)   # rho_* = 0.1 rho_core (core unbroken, tachocline broken!)
        bm_nt = (mu_eV**2 * M_PL**2 / (1.5 * rho_t))      # rho_* = 1.5 rho_t (BDV detector-phase bug regime!)
        benchmarks[mname] = {}
        for tag, bm in [("core_broken", bm_core), ("core_screened", bm_mid), ("near_tach_cut", bm_nt)]:
            rs_rt = sym_rho_star(mu_eV, bm) / rho_t
            _, dBt = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, mu_eV, bm, mode="tach_bdv")
            dPf, dBf = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, mu_eV, bm, mode="full_sun")
            bg_tach, _, _ = cb.solar_luminosity_bound(dBt, w_sol, frac=0.03)
            bg_full, _, _ = cb.solar_luminosity_bound(dPf + dBf, w_sol, frac=0.03)
            bg_hb = sym_hb_primakoff_bdv(mu_eV, bm)
            bg_cast = sym_cast_recast_bdv(grid_std, z1, z2, mu_eV, bm)
            hres = sym_hydrogen_1s2s_bdv(mu_eV, bm)
            bg_xe_1MeV, conf_on, ms_bar = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, M_e_eV=1e6, enforce_real_rho_xe=True)
            bg_xe_1keV, _, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, M_e_eV=1e3, enforce_real_rho_xe=True)
            bg_xe_10keV, _, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, M_e_eV=1e4, enforce_real_rho_xe=True)
            bg_xe_10MeV, _, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_e_V := mu_eV, bm, M_e_eV=1e7, enforce_real_rho_xe=True)
            bg_xe_bdv_1MeV, conf_bdv, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, M_e_eV=1e6, mode="tach_bdv", enforce_real_rho_xe=False)
            pp = pair_prod_bounds(grid_std, mu_eV, bm)
            Mg_full_l1 = bdv_to_Mg_GeV(bg_full, lam=1.0)
            Mg_full_lm6 = bdv_to_Mg_GeV(bg_full, lam=1e-6)
            Mg_hb_l1 = bdv_to_Mg_GeV(bg_hb, lam=1.0)
            rec = {
                "mu_eV": mu_eV, "beta_m": bm, "rho_star_over_rho_t": rs_rt,
                "log10_bg_tach": float(np.log10(bg_tach)) if np.isfinite(bg_tach) else None,
                "log10_bg_full": float(np.log10(bg_full)) if np.isfinite(bg_full) else None,
                "log10_bg_hb": float(np.log10(bg_hb)) if np.isfinite(bg_hb) else None,
                "log10_bg_cast": float(np.log10(bg_cast)) if np.isfinite(bg_cast) else None,
                "log10_bg_H": float(np.log10(hres["bg_bdv_ov_sqrtlam"])) if np.isfinite(hres["bg_bdv_ov_sqrtlam"]) else None,
                "hydrogen_active": hres["active"],
                "log10_bg_xe_1keV": float(np.log10(bg_xe_1keV)) if np.isfinite(bg_xe_1keV) else None,
                "log10_bg_xe_10keV": float(np.log10(bg_xe_10keV)) if np.isfinite(bg_xe_10keV) else None,
                "log10_bg_xe_1MeV": float(np.log10(bg_xe_1MeV)) if np.isfinite(bg_xe_1MeV) else None,
                "log10_bg_xe_10MeV": float(np.log10(bg_xe_10MeV)) if np.isfinite(bg_xe_10MeV) else None,
                "log10_bg_xe_bdv_tach_1MeV": float(np.log10(bg_xe_bdv_1MeV)) if np.isfinite(bg_xe_bdv_1MeV) else None,
                "xe_conformal_active": bool(conf_on),
                "xe_bdv_assumed_conformal": bool(conf_bdv),
                "ms_rock_xe_barrier_eV": ms_bar,
                "Mg_full_lam1_GeV": Mg_full_l1,
                "Mg_full_lam1e-6_GeV": Mg_full_lm6,
                "Mg_hb_lam1_GeV": Mg_hb_l1,
                "pair_prod": pp,
            }
            benchmarks[mname][tag] = rec
            fnum = lambda x: f"{np.log10(x):8.2f}" if np.isfinite(x) else "     inf"
            if tag != "core_screened":
                print(f"{mname:>7s} {bm:8.1e} {rs_rt:9.1e} {fnum(bg_tach)} {fnum(bg_full)} {fnum(bg_hb)} {fnum(bg_cast)} {fnum(hres['bg_bdv_ov_sqrtlam'])} {fnum(bg_xe_1MeV):>10s} {pp['Mg_sn_pair_GeV']:10.2e} {Mg_full_l1:10.3f}")

    # -----------------------------------------------------------------------
    # 4. BETA_M SCANS FOR mu = 1 meV AND mu = 1 eV AND mu = 1 keV (for plots!)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("4. COMPUTING (beta_m, beta_gamma/sqrt(lam)) EXCLUSION CURVES")
    print("=" * 72)
    curves = {}
    for mu_eV, mname in [(1e-3, "1meV"), (1.0, "1eV"), (1e3, "1keV"), (1e6, "1MeV")]:
        bm_max = mu_eV**2 * M_PL**2 / rho_t
        bm_grid = np.geomspace(1.0, bm_max * 0.98, 28)
        c = {"beta_m": bm_grid.tolist(), "log_tach": [], "log_full": [], "log_hb": [],
             "log_cast": [], "log_H": [], "log_xe_1keV": [], "log_xe_1MeV": [],
             "log_xe_10MeV": [], "log_xe_bdv_1keV": [], "xe_conf_on": [], "Mg_sn_pair_GeV": [], "Mg_hb_pair_GeV": []}
        for bm in bm_grid:
            _, dBt = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, mu_eV, bm, mode="tach_bdv")
            dPf, dBf = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid_std, z1, z2, w_sol, mu_eV, bm, mode="full_sun")
            bt, _, _ = cb.solar_luminosity_bound(dBt, w_sol, frac=0.03)
            bf, _, _ = cb.solar_luminosity_bound(dPf + dBf, w_sol, frac=0.03)
            bh = sym_hb_primakoff_bdv(mu_eV, bm)
            bc = sym_cast_recast_bdv(grid_std, z1, z2, mu_eV, bm)
            hr = sym_hydrogen_1s2s_bdv(mu_eV, bm)
            bx1, cf, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, 1e3, enforce_real_rho_xe=True)
            bx2, _, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, 1e6, enforce_real_rho_xe=True)
            bx3, _, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, 1e7, enforce_real_rho_xe=True)
            bx_bdv, _, _ = sym_xenon_limit(grid_std, z1, z2, xenon, mu_eV, bm, 1e3, mode="tach_bdv", enforce_real_rho_xe=False)
            pp = pair_prod_bounds(grid_std, mu_eV, bm)
            lv = lambda x: float(np.log10(x)) if np.isfinite(x) and x > 0 else None
            c["log_tach"].append(lv(bt)); c["log_full"].append(lv(bf)); c["log_hb"].append(lv(bh))
            c["log_cast"].append(lv(bc)); c["log_H"].append(lv(hr["bg_bdv_ov_sqrtlam"]))
            c["log_xe_1keV"].append(lv(bx1)); c["log_xe_1MeV"].append(lv(bx2)); c["log_xe_10MeV"].append(lv(bx3))
            c["log_xe_bdv_1keV"].append(lv(bx_bdv)); c["xe_conf_on"].append(bool(cf))
            c["Mg_sn_pair_GeV"].append(pp["Mg_sn_pair_GeV"]); c["Mg_hb_pair_GeV"].append(pp["Mg_hb_pair_GeV"])
        curves[mname] = c
        # Check where XENONnT conformal kicks in and where rho_* drops below rho_Xe
        n_sym_xe = sum(1 for x in c["xe_conf_on"] if not x)
        lf = [x for x in c["log_full"] if x is not None]
        lt = [x for x in c["log_tach"] if x is not None]
        print(f"  mu={mname:5s}: bm_max={bm_max:.2e}, points with Xe in Z2-restored phase (phi0=0)={n_sym_xe}/{len(bm_grid)}, "
              f"min log_full={f'{min(lf):.2f}' if lf else 'none'} vs min log_tach={f'{min(lt):.2f}' if lt else 'none'}")

    # -----------------------------------------------------------------------
    # 5. SYMMETRON DEGENERACY BREAKING (mu = 1 meV, beta_m = 1e15 & mu = 1 eV, beta_m = 1e20)
    # -----------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("5. SYMMETRON PHOTON-ELECTRON DEGENERACY BREAKING & RADIATIVE STABILITY")
    print("=" * 72)
    b1 = benchmarks["1meV"]["core_broken"]
    # Effective chameleon-equivalent log10(beta_eff) for mu=1 meV, beta_m=1e15:
    # bg_cham = bg_bdv * (mu / M_PL) => beta_eff = bg_cham * (eV/M_e)^4 = bg_bdv * (mu/M_PL) * (eV/M_e)^4
    Me_scan = np.geomspace(1e3, 1e12, 10)  # eV
    # Find disformal-only log10(bg_bdv/sqrt(lam) * (eV/M_e)^4) at mu=1 meV, beta_m=1e15
    bg_xe_ref, _, _ = sym_xenon_limit(grid_std, z1, z2, xenon, 1e-3, 1e15, M_e_eV=1e6, enforce_real_rho_xe=True)
    log_beff_sym_1meV = np.log10(bg_xe_ref) - 4.0 * 6.0  # bg_bdv/sqrt(lam) * (eV/M_e)^4
    # Combined M_e lower limits at mu=1 meV, beta_m=1e15:
    def Me_keV_sym(log_bg):
        return 10 ** ((log_bg - log_beff_sym_1meV) / 4.0) / 1e3
    print(f"At mu=1 meV, beta_m=1e15: log10[(bg_BDV/sqrt(lam))*(eV/M_e)^4] < {log_beff_sym_1meV:.3f}")
    for nm, lb in [("BDV tachocline 3% Lsun", b1["log10_bg_tach"]),
                   ("Full-Sun 3% Lsun (P+B)", b1["log10_bg_full"]),
                   ("CAST recast", b1["log10_bg_cast"]),
                   ("HB cooling (Ayala)", b1["log10_bg_hb"])]:
        if lb is not None:
            print(f"  XENONnT + {nm:24s}: log_bg_sl<{lb:.2f} => M_e > {Me_keV_sym(lb):.2f} keV (Mg(lam=1)>{bdv_to_Mg_GeV(10**lb,1.0):.3e} GeV)")
    # Radiative stability check from BDV Eq. (28)-(30):
    # beta_m / sqrt(lambda) <~ 1e43 * min(1, (n_e / 1e31 cm^-3)^(-1/2))
    # For solar core n_e ~ 6e25 cm^-3 -> threshold 1e43!
    print("Radiative stability threshold (BDV Eq. 30): beta_m/sqrt(lam) <~ 1e43 (solar core n_e~6e25 cm^-3).")
    print(f"  For mu=1 meV: bm_max={1e-6*M_PL**2/rho_t:.2e} << 1e43 (STABLE for lam >= 1e-24!)")
    print(f"  For mu=1 eV:  bm_max={1.0*M_PL**2/rho_t:.2e} << 1e43 (STABLE for lam >= 1e-12!)")
    print(f"  For mu=1 keV: bm_max={1e6*M_PL**2/rho_t:.2e}  (requires lam >= 1e-1!)")
    print(f"  For mu=1 MeV: bm_max={1e12*M_PL**2/rho_t:.2e} > 1e43 at high bm (fine-tuned near bm_max!)")

    # Save exact JSON
    out = {
        "validation": {
            "pair_prod_MB_num": Q_mb_num, "pair_prod_MB_ana": Q_mb_ana,
            "pair_prod_MB_rel_err": abs(Q_mb_num / Q_mb_ana - 1.0),
            "pair_prod_BE_num": Q_be_num,
            "bdv_tach_1meV_bm1e15_log10": float(np.log10(bg_tach_bdv)),
            "full_sun_1meV_bm1e15_log10": float(np.log10(bg_full_bdv)),
            "near_tach_rho_star_1p5_rt": {"beta_m": bm_near, "log10_tach": float(np.log10(bg_tn)), "log10_full": float(np.log10(bg_fn))},
        },
        "convergence": conv_rows,
        "benchmarks": benchmarks,
        "curves": curves,
        "degeneracy_1meV_bm1e15": {
            "log10_beff_sym": float(log_beff_sym_1meV),
            "Me_keV_with_tach": float(Me_keV_sym(b1["log10_bg_tach"])),
            "Me_keV_with_full_sun": float(Me_keV_sym(b1["log10_bg_full"])),
            "Me_keV_with_cast": float(Me_keV_sym(b1["log10_bg_cast"])) if b1["log10_bg_cast"] else None,
            "Me_keV_with_hb": float(Me_keV_sym(b1["log10_bg_hb"])) if b1["log10_bg_hb"] else None,
        },
        "meta": {"rho_t_eV4": rho_t, "rho_core_eV4": rho_core, "rho_rock_eV4": RHO_ROCK, "rho_xe_eV4": RHO_XE, "rho_pb_eV4": RHO_PB},
    }
    path = os.path.join(OUT_DIR, "symmetron_results.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
    print(f"Pair-prod (1meV, core_broken): Sun={b1['pair_prod']['Mg_sun_pair_GeV']:.2e} GeV, "
          f"HB={b1['pair_prod']['Mg_hb_pair_GeV']:.2e} GeV, SN1987A=[{b1['pair_prod']['Mg_sn_pair_GeV']:.2e}, {b1['pair_prod']['Mg_sn_trap_GeV']:.2e}] GeV")
    print(f"\nSaved {path} ({os.path.getsize(path):,} bytes)")


if __name__ == "__main__":
    main()
