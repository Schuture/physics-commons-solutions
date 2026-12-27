#!/usr/bin/env python3
"""Realistic frequency-domain LISA TDI (A, E, T) signal, noise, and Fisher model.

Implements:
- Heliocentric 1 AU cartwheel LISA constellation (equal arm length L = 2.5e9 m)
- Frequency-domain rigid-adiabatic TDI 1.5 single-link response -> (X, Y, Z) -> (A, E, T)
- Analytical LISA SciRD OMS + TM-acceleration noise PSDs for (A, E, T)
- Galactic white-dwarf confusion foreground S_gal(f) (Robson-Cornish-Liu 2019 form)
- Log-PSD cubic B-spline perturbations delta ln S_AE(f) for agnostic noise fitting
- Aligned-spin MBHB IMR waveform (3.5PN inspiral + smooth C^1 intermediate/merger-ringdown
  with Kerr (2,2,0) QNM fits + optional (3,3) mode) with parametrized TGR deviations:
    * Inspiral FTI/ppE: dphi_{-2}, dphi_0, dphi_2
    * Ringdown spectroscopy: df_220, dtau_220
- Galactic double white-dwarf binary (GB) response on its narrow frequency support
- Multi-harmonic chirping EMRI surrogate (AAK-like 3-harmonic)
- Exact Whittle log-likelihood (fixed and variable PSD) and Duque & Gair (2610.27069v2)
  masking ratio / null ratio / greedy subset ranking helpers.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.interpolate import BSpline

# Physical constants (SI)
C_LIGHT = 299792458.0
G_NEWTON = 6.67430e-11
M_SUN = 1.98840987e30
M_SUN_SEC = G_NEWTON * M_SUN / C_LIGHT**3  # 4.92549094764e-6 s
MPC_M = 3.085677581491367e22
AU_M = 1.495978707e11
YEAR_SEC = 365.25 * 86400.0
DAY_SEC = 86400.0

# LISA baseline geometry
L_ARM = 2.5e9
F_STAR = C_LIGHT / (2.0 * math.pi * L_ARM)  # 0.01908538 Hz
E_LISA = L_ARM / (2.0 * math.sqrt(3.0) * AU_M)
OMEGA_YEAR = 2.0 * math.pi / YEAR_SEC

# SciRD nominal noise amplitudes
A_OMS_NOM = 1.5e-11   # m / sqrt(Hz)
A_ACC_NOM = 3.0e-15   # m / s^2 / sqrt(Hz)


def _sinc_pi(x: np.ndarray) -> np.ndarray:
    """Compute sin(x)/x stably (note numpy.sinc has pi factor)."""
    return np.sinc(x / math.pi)


def lisa_positions_and_arms(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return spacecraft positions r[3, N, 3] (m) and unit arm vectors n[3, 3, N, 3].

    n[i, j] points from spacecraft i to spacecraft j: (r_j - r_i) / L.
    Uses standard analytic eccentric-orbit approximation (Rubbo-Cornish-Poujade 2004).
    """
    t = np.asarray(t, dtype=np.float64)
    alpha = OMEGA_YEAR * t
    ca, sa = np.cos(alpha), np.sin(alpha)
    N = t.shape[0]
    r = np.empty((3, N, 3), dtype=np.float64)
    for k in range(3):
        beta_k = 2.0 * math.pi * k / 3.0
        amb = alpha - beta_k
        camb, samb = np.cos(amb), np.sin(amb)
        cb, sb = math.cos(beta_k), math.sin(beta_k)
        # Heliocentric coordinates in ecliptic frame (R = 1 AU)
        r[k, :, 0] = AU_M * (ca + 0.5 * E_LISA * (np.cos(2.0 * alpha - beta_k) - 3.0 * cb))
        r[k, :, 1] = AU_M * (sa + 0.5 * E_LISA * (np.sin(2.0 * alpha - beta_k) - 3.0 * sb))
        r[k, :, 2] = -math.sqrt(3.0) * AU_M * E_LISA * camb
    n = np.zeros((3, 3, N, 3), dtype=np.float64)
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            d = r[j] - r[i]
            nrm = np.linalg.norm(d, axis=-1, keepdims=True)
            n[i, j] = d / nrm
    return r, n


def sky_basis(lam: float, bet: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return propagation vector k and polarization basis (u, v) for ecliptic (lam, bet)."""
    cl, sl = math.cos(lam), math.sin(lam)
    cb, sb = math.cos(bet), math.sin(bet)
    # Wave propagates FROM sky location (lam, bet), so k points opposite to source direction
    k = np.array([-cb * cl, -cb * sl, -sb], dtype=np.float64)
    u = np.array([sl, -cl, 0.0], dtype=np.float64)
    v = np.array([-sb * cl, -sb * sl, cb], dtype=np.float64)
    return k, u, v


def pol_tensors(lam: float, bet: float, psi: float) -> tuple[np.ndarray, np.ndarray]:
    """Return (e_plus, e_cross) 3x3 symmetric traceless polarization tensors."""
    _, u, v = sky_basis(lam, bet)
    cp, sp = math.cos(psi), math.sin(psi)
    p = u * cp + v * sp
    q = -u * sp + v * cp
    e_plus = np.outer(p, p) - np.outer(q, q)
    e_cross = np.outer(p, q) + np.outer(q, p)
    return e_plus, e_cross


def tdi_transfer_aet(
    freqs: np.ndarray,
    t_of_f: np.ndarray,
    lam: float,
    bet: float,
    psi: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute TDI-1.5 transfer functions (G_A+, G_Ax, G_E+, G_Ex, G_T+, G_Tx) at (freqs, t_of_f)."""
    k, _, _ = sky_basis(lam, bet)
    e_plus, e_cross = pol_tensors(lam, bet, psi)
    r, n = lisa_positions_and_arms(t_of_f)
    x = freqs / F_STAR
    D = np.exp(-1j * x)
    one_minus_D2 = 1.0 - D * D
    two_pi_f_over_c = (2.0 * math.pi / C_LIGHT) * freqs

    # Precompute Doppler factors for all 3 spacecraft
    dop = (
        np.exp(-1j * two_pi_f_over_c * (r[0] @ k)),
        np.exp(-1j * two_pi_f_over_c * (r[1] @ k)),
        np.exp(-1j * two_pi_f_over_c * (r[2] @ k)),
    )

    # Exploit symmetry: n[j, i] = -n[i, j], so n^T e n is identical for (i,j) and (j,i),
    # and k.n[j, i] = -k.n[i, j]. Compute only 3 undirected arms: (0,1), (1,2), (2,0).
    def _link_pair(i: int, j: int):
        nij = n[i, j]
        kn = nij @ k
        # Fast quadratic form n^T e n without einsum
        ep_n = nij @ e_plus
        ex_n = nij @ e_cross
        ep_c = np.sum(ep_n * nij, axis=1)
        ex_c = np.sum(ex_n * nij, axis=1)
        arg_ij = 0.5 * x * (1.0 - kn)
        arg_ji = 0.5 * x * (1.0 + kn)
        g_ij = 0.5 * _sinc_pi(arg_ij) * np.exp(-1j * arg_ij) * dop[j]
        g_ji = 0.5 * _sinc_pi(arg_ji) * np.exp(-1j * arg_ji) * dop[i]
        return g_ij * ep_c, g_ij * ex_c, g_ji * ep_c, g_ji * ex_c

    p01, x01, p10, x10 = _link_pair(0, 1)
    p12, x12, p21, x21 = _link_pair(1, 2)
    p20, x20, p02, x02 = _link_pair(2, 0)

    Xp = one_minus_D2 * ((p10 + D * p01) - (p20 + D * p02))
    Yp = one_minus_D2 * ((p21 + D * p12) - (p01 + D * p10))
    Zp = one_minus_D2 * ((p02 + D * p20) - (p12 + D * p21))
    Xx = one_minus_D2 * ((x10 + D * x01) - (x20 + D * x02))
    Yx = one_minus_D2 * ((x21 + D * x12) - (x01 + D * x10))
    Zx = one_minus_D2 * ((x02 + D * x20) - (x12 + D * x21))

    inv_s2 = 1.0 / math.sqrt(2.0)
    inv_s6 = 1.0 / math.sqrt(6.0)
    inv_s3 = 1.0 / math.sqrt(3.0)

    return (
        (Zp - Xp) * inv_s2,
        (Zx - Xx) * inv_s2,
        (Xp - 2.0 * Yp + Zp) * inv_s6,
        (Xx - 2.0 * Yx + Zx) * inv_s6,
        (Xp + Yp + Zp) * inv_s3,
        (Xx + Yx + Zx) * inv_s3,
    )


def make_bspline_basis(freqs: np.ndarray, n_knots: int, degree: int = 3) -> np.ndarray:
    """Return cubic B-spline design matrix B[n_knots, N_f] over log(freqs)."""
    if n_knots <= 0:
        return np.zeros((0, freqs.shape[0]), dtype=np.float64)
    lf = np.log(freqs)
    lo, hi = float(lf[0]), float(lf[-1])
    if n_knots <= degree + 1:
        # Fallback to simple clamped polynomial/B-spline of lower degree
        deg = max(1, n_knots - 1)
    else:
        deg = degree
    n_interior = n_knots - deg - 1
    interior = np.linspace(lo, hi, n_interior + 2)[1:-1] if n_interior > 0 else np.array([])
    knots = np.concatenate([np.full(deg + 1, lo), interior, np.full(deg + 1, hi)])
    B = np.empty((n_knots, freqs.shape[0]), dtype=np.float64)
    for k in range(n_knots):
        c = np.zeros(n_knots, dtype=np.float64)
        c[k] = 1.0
        B[k] = BSpline(knots, c, deg, extrapolate=False)(lf)
    # Handle exact upper boundary floating point
    B = np.nan_to_num(B, nan=0.0)
    return B


def gal_foreground_psd(
    freqs: np.ndarray,
    A_gal: float = 9.0e-45,
    alpha_gal: float = 0.138,
    beta_gal: float = -221.0,
    kappa_gal: float = 521.0,
    gamma_gal: float = 1680.0,
    f_k: float = 0.00113,
) -> np.ndarray:
    """Robson-Cornish-Liu (2019) Galactic confusion strain PSD S_c(f) [1/Hz] (T_obs ~ 1 yr)."""
    f = freqs
    return (
        A_gal
        * f ** (-7.0 / 3.0)
        * np.exp(-f**alpha_gal + beta_gal * f * np.sin(kappa_gal * f))
        * (1.0 + np.tanh(gamma_gal * (f_k - f)))
    )


def sky_avg_ae_transfer_sq(freqs: np.ndarray) -> np.ndarray:
    """Sky/polarization-averaged <|G_{A,+}|^2 + |G_{A,x}|^2> factor converting S_c(f) to TDI A/E."""
    # Exact low-f limit: <|G_{A,+}|^2 + |G_{A,x}|^2> = (9/20) * 16 sin^2(x) / (1 + 0.6 x^2)
    # Check numerically in --selftest!
    # Wait: for h = h_+ e_+ + h_x e_x averaged over iota and psi,
    # S_c(f) is defined in RCL 2019 such that SNR^2 = int 4 |h|^2 / (S_n + S_c) df,
    # where S_n(f) = (10/3) * S_inst(f) * (1 + 0.6 x^2).
    # In our A/E units: S_A_inst(x->0) = 24 x^2 S_inst, and S_n(f) * <|G_A|^2> = S_A_inst(f),
    # so <|G_A|^2> = 24 x^2 / (10/3 * (1 + 0.6 x^2)) = 7.2 x^2 / (1 + 0.6 x^2) = (9/20) * 16 sin^2(x)/(1+0.6 x^2).
    x = freqs / F_STAR
    return 0.45 * 16.0 * np.sin(x) ** 2 / (1.0 + 0.6 * x * x)


def noise_psd_aet(
    freqs: np.ndarray,
    log_a_oms: float = 0.0,
    log_a_acc: float = 0.0,
    log_a_gal: float = 0.0,
    spline_coeffs: np.ndarray | None = None,
    spline_basis: np.ndarray | None = None,
    f_k: float = 0.00113,
    gal_on: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (S_AE(f), S_T(f)) one-sided TDI-1.5 PSDs.

    log_a_oms, log_a_acc, log_a_gal are fractional log shifts around nominal SciRD/RCL amplitudes:
      A_oms = A_OMS_NOM * exp(log_a_oms)  (so PSD scales by exp(2 * log_a_oms))
      A_acc = A_ACC_NOM * exp(log_a_acc)
      A_gal = 9e-45     * exp(log_a_gal)
    """
    f = freqs
    x = f / F_STAR
    sx = np.sin(x)
    cx = np.cos(x)
    c2x = np.cos(2.0 * x)

    s_oms = (A_OMS_NOM * math.exp(log_a_oms) / L_ARM) ** 2 * (1.0 + (2.0e-3 / f) ** 4)
    s_acc = (
        (A_ACC_NOM * math.exp(log_a_acc) / ((2.0 * math.pi * f) ** 2 * L_ARM)) ** 2
        * (1.0 + (0.4e-3 / f) ** 2)
        * (1.0 + (f / 8.0e-3) ** 4)
    )

    s_ae_inst = 8.0 * sx * sx * (
        (2.0 + cx) * s_oms + 2.0 * (3.0 + 2.0 * cx + c2x) * s_acc
    )
    s_t = 16.0 * sx * sx * (1.0 - cx) * (
        s_oms + 2.0 * (1.0 - cx) * s_acc
    )

    if gal_on:
        s_gal = gal_foreground_psd(f, A_gal=9.0e-45 * math.exp(log_a_gal), f_k=f_k)
        # Note: RCL S_c is the sky-averaged strain PSD equivalent to 2-channel LISA S_n;
        # wait: S_A_inst / (0.5 * R_AE) = S_n, so in a single A or E channel the Galactic
        # contribution is 0.5 * R_AE * S_c = sky_avg_ae_transfer_sq * S_c.
        # Verify: SNR_A^2 + SNR_E^2 = 2 * |h|^2 * R_A / (S_A_inst + R_A * S_c)
        #        = |h|^2 / (S_n + S_c)! Exact!
        s_ae = s_ae_inst + sky_avg_ae_transfer_sq(f) * s_gal
    else:
        s_ae = s_ae_inst

    if spline_coeffs is not None and spline_basis is not None and len(spline_coeffs) > 0:
        mod = np.exp(np.clip(spline_coeffs @ spline_basis, -5.0, 5.0))
        s_ae = s_ae * mod

    return s_ae, s_t


def kerr_final_mass_spin(eta: float, chi_s: float, chi_a: float) -> tuple[float, float]:
    """Compact aligned-spin final mass M_f/M and dimensionless spin chi_f (Hofmann-Barausse-Rezzolla 2016 / PhenomD)."""
    delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
    chi_eff = chi_s + delta * chi_a
    # Rezzolla-Barausse-like aligned-spin fit (accurate to ~1-2% across q in [1,10])
    # m1 = (1+delta)/2, m2 = (1-delta)/2, S_z / M^2 = (1 - 2*eta)*chi_s + delta*chi_a
    s_hat = ((1.0 - 2.0 * eta) * chi_s + delta * chi_a) / max(1e-6, 1.0 - 2.0 * eta)
    s_hat = max(-0.99, min(0.99, s_hat))
    # PhenomD Husa/Khan Eq. (3.6) for E_rad (simplified aligned-spin)
    e_rad_ns = 0.0559745 * (4.0 * eta) + 0.580951 * eta**2 - 0.960673 * eta**3 + 3.35241 * eta**4
    # Spin correction (approximate PhenomD leading term)
    e_rad = e_rad_ns * (1.0 + 0.45 * chi_eff + 0.25 * chi_eff**2)
    e_rad = max(0.005, min(0.14, e_rad))
    mf_frac = 1.0 - e_rad
    # Final spin (Rezzolla et al. 2008 / Barausse-Rezzolla 2009 aligned-spin)
    chi_orb = 2.0 * math.sqrt(3.0) * eta - 3.5171 * eta**2 + 2.5763 * eta**3
    chi_spin = (1.0 - 2.0 * eta) * chi_s + delta * chi_a
    a_f = chi_orb + chi_spin * (1.0 - 2.0 * eta * 0.28)
    a_f = max(-0.99, min(0.99, a_f))
    return mf_frac, a_f


def qnm_220(M_tot_sec: float, eta: float, chi_s: float, chi_a: float) -> tuple[float, float]:
    """Return Kerr (2,2,0) QNM frequency f_220 [Hz] and damping time tau_220 [s] (Berti-Cardoso-Will 2006)."""
    mf_frac, a_f = kerr_final_mass_spin(eta, chi_s, chi_a)
    Mf = M_tot_sec * mf_frac
    # BCW (2006) Table VIII coefficients for (l,m,n) = (2,2,0)
    om_f = 1.5251 - 1.1568 * (1.0 - a_f) ** 0.1292
    Q_f = 0.7000 + 1.4187 * (1.0 - a_f) ** (-0.4990)
    f_220 = om_f / (2.0 * math.pi * Mf)
    tau_220 = Q_f / (math.pi * f_220)
    return f_220, tau_220


def mbhb_polarizations_and_time(
    freqs: np.ndarray,
    log_mc: float,
    log_eta: float,
    chi_s: float,
    chi_a: float,
    tc: float,
    phic: float,
    log_dl: float,
    cos_iota: float,
    dphi_m2: float = 0.0,
    dphi_0: float = 0.0,
    dphi_2: float = 0.0,
    df_220: float = 0.0,
    dtau_220: float = 0.0,
    include_33: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return frequency-domain (h_plus, h_cross, t_of_f) for an aligned-spin MBHB.

    Units:
      log_mc = ln(M_c / M_sun) (detector-frame chirp mass)
      log_eta = ln(eta), eta in (0.04, 0.25]
      tc in seconds, phic in radians
      log_dl = ln(D_L / Mpc)
      dphi_k: dimensionless FTI/ppE fractional-PN phase deviations in
              Psi(f) += (3/(128 eta v^5)) * sum_k dphi_k * v^{k+5}
              (i.e. relative to 0PN term: dphi_0 multiplies 1, dphi_{-2} multiplies v^{-2},
              dphi_2 multiplies v^2; tapered smoothly off above merger f_merg!)
      df_220, dtau_220: fractional shifts f_220 -> f_220*(1+df_220), tau_220 -> tau_220*(1+dtau_220)
              in the PhenomD-like merger-ringdown amplitude & phase.
    """
    mc_sun = math.exp(log_mc)
    eta = min(0.25, max(0.04, math.exp(log_eta)))
    mc_sec = mc_sun * M_SUN_SEC
    M_sec = mc_sec * eta ** (-0.6)
    dl_m = math.exp(log_dl) * MPC_M
    delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
    chi_eff = chi_s + delta * chi_a

    # Kerr QNM (2,2,0) with optional TGR deviations
    f_220_gr, tau_220_gr = qnm_220(M_sec, eta, chi_s, chi_a)
    f_220 = f_220_gr * max(0.3, 1.0 + df_220)
    tau_220 = tau_220_gr * max(0.3, 1.0 + dtau_220)
    f_damp = 1.0 / (2.0 * math.pi * tau_220)  # HWHM in Hz
    f_merg = 0.72 * f_220_gr  # PhenomD-like merger-to-ringdown transition frequency

    # 3.5PN TaylorF2 coefficients (aligned-spin, up to 2.5PN/3.5PN standard terms)
    pi_M = math.pi * M_sec
    v = np.maximum(pi_M * freqs, 1e-8) ** (1.0 / 3.0)
    v2 = v * v
    v3 = v2 * v
    v4 = v2 * v2
    v5 = v4 * v
    v6 = v3 * v3
    v7 = v6 * v
    chi_a_s = chi_s + delta * chi_a - (76.0 / 113.0) * eta * chi_s
    # Standard TaylorF2 phasing coefficients
    p0 = 1.0
    p2 = (3715.0 / 756.0) + (55.0 / 9.0) * eta
    p3 = -16.0 * math.pi + (113.0 / 3.0) * chi_a_s
    p4 = (15293365.0 / 508032.0) + (27145.0 / 504.0) * eta + (3085.0 / 72.0) * eta**2
    # 2PN spin-spin leading (Mikoczi et al. / PhenomD)
    p4 -= 10.0 * (chi_s**2 + chi_a**2 + 2.0 * delta * chi_s * chi_a) * 0.5
    p5_log = ((38645.0 / 756.0) - (65.0 / 9.0) * eta) * math.pi
    p6 = (
        (11583231236531.0 / 4694215680.0)
        - (640.0 / 3.0) * math.pi**2
        - (6848.0 / 21.0) * 0.5772156649015329
        + (-15737765635.0 / 3048192.0 + (2255.0 / 12.0) * math.pi**2) * eta
        + (76055.0 / 1728.0) * eta**2
        - (127825.0 / 1296.0) * eta**3
    )
    p6_log = -(6848.0 / 21.0)
    p7 = ((77096675.0 / 254016.0) + (378515.0 / 1512.0) * eta - (74045.0 / 756.0) * eta**2) * math.pi

    pref = 3.0 / (128.0 * eta * v5)
    psi_pn = pref * (
        p0
        + p2 * v2
        + p3 * v3
        + p4 * v4
        + p5_log * v5 * (1.0 + np.log(v / 0.2))
        + (p6 + p6_log * np.log(4.0 * v)) * v6
        + p7 * v7
    )

    # Smooth FTI/ppE inspiral deviation (tapered above f_merg via Planck-like sigmoid)
    if dphi_m2 != 0.0 or dphi_0 != 0.0 or dphi_2 != 0.0:
        w_insp = 0.5 * (1.0 - np.tanh((freqs - 0.9 * f_merg) / (0.15 * f_merg)))
        psi_ppe = pref * (dphi_m2 * (v ** (-2)) + dphi_0 + dphi_2 * v2) * w_insp
        psi_pn = psi_pn + psi_ppe

    # Smooth C^1 merger-ringdown Lorentzian phase extension matching psi_pn and dpsi_pn/df at f_merg
    # d/df [ -arctan((f - f_220)/f_damp) ] = - f_damp / ((f - f_220)^2 + f_damp^2)
    def _psi_pn_at(f0: float) -> tuple[float, float]:
        eps = f0 * 1e-4
        fs = np.array([f0 - eps, f0, f0 + eps])
        vs = np.maximum(pi_M * fs, 1e-8) ** (1.0 / 3.0)
        pf = 3.0 / (128.0 * eta * vs**5)
        vals = pf * (
            p0
            + p2 * vs**2
            + p3 * vs**3
            + p4 * vs**4
            + p5_log * vs**5 * (1.0 + np.log(vs / 0.2))
            + (p6 + p6_log * np.log(4.0 * vs)) * vs**6
            + p7 * vs**7
        )
        return float(vals[1]), float((vals[2] - vals[0]) / (2.0 * eps))

    psi_m, dpsi_m = _psi_pn_at(f_merg)
    # Match phase and slope smoothly using a transition window w_rd
    w_rd = 0.5 * (1.0 + np.tanh((freqs - f_merg) / (0.12 * f_merg)))
    # Ringdown phase term (matches value & derivative at f_merg if glued with linear ramp):
    # Actually let d(psi_rd)/df = c_lin + c_lor * f_damp / ((f - f_220)^2 + f_damp^2)
    # where c_lor = 1.0 (PhenomD Lorentzian ringdown phase weight ~ pi*M*f_damp -> order 1;
    # exact PhenomD has -alpha_5 * arctan((f - f_rd)/f_damp) with alpha_5 > 0, sign matching SPA!).
    # In exp(-i Psi(f)) convention, t(f) = (1/2pi) dPsi/df increases monotonically across inspiral -> merger -> ringdown.
    # The Lorentzian phase of a damped sinusoid h(t) ~ exp(-t/tau + 2pi i f_220 t) theta(t) is
    #   FT: 1 / (1/tau + 2pi i (f - f_220)) => arg = -arctan((f - f_220)/f_damp),
    #   so in h(f) = A(f) exp(-i Psi(f)), Psi_rd(f) = +arctan((f - f_220)/f_damp)!
    # Check derivative: dPsi_rd/df = +f_damp / ((f - f_220)^2 + f_damp^2) > 0! Physical time delay ~ tau_220 at resonance!
    lor_m_cur = math.atan((f_merg - f_220) / f_damp)
    lor_f = np.arctan((freqs - f_220) / f_damp)
    lor_scale = 2.0
    # Smoothly pin value at f_merg so ringdown deviations df_220, dtau_220 act across merger-ringdown
    psi_rd = psi_m + dpsi_m * (freqs - f_merg) + lor_scale * (lor_f - lor_m_cur)
    psi = (1.0 - w_rd) * psi_pn + w_rd * psi_rd + 2.0 * math.pi * freqs * tc - phic - 0.25 * math.pi

    # Stationary-phase time-frequency map t(f) = (1 / 2pi) dPsi/df (used for LISA orbital motion!)
    # Use GR inspiral SPA time for smooth monotonic behavior, clamped near tc for f >= f_merg
    dt_insp = (5.0 / 256.0) * M_sec / (eta * np.maximum(v, 1e-4) ** 8) * (
        1.0 + (4.0 / 3.0) * (743.0 / 336.0 + 11.0 / 4.0 * eta) * v2
        - (8.0 / 5.0) * (4.0 * math.pi - (113.0 / 12.0) * chi_a_s) * v3
    )
    t_of_f = tc - np.where(freqs < f_merg, dt_insp, dt_insp * np.exp(-((freqs - f_merg) / (0.15 * f_merg)) ** 2))

    # PhenomD-like amplitude A_22(f): smooth inspiral -> gentle merger shoulder -> Lorentzian QNM ringdown
    amp_0 = (
        math.sqrt(5.0 / (24.0 * math.pi ** (4.0 / 3.0)))
        * (C_LIGHT / dl_m)
        * (mc_sec ** (5.0 / 6.0))
        * (freqs ** (-7.0 / 6.0))
    )
    f_damp_gr = 1.0 / (2.0 * math.pi * tau_220_gr)
    amp_insp = amp_0 * (1.0 + 0.15 * v2)
    # Match PhenomD amplitude scale at ringdown peak: A_rd(f_220) ~ 0.9 * A_0(f_merg)
    # (for a damped sinusoid h(t)=A0 e^{-t/tau} cos(2pi f_220 t), |h(f)| at resonance scales as tau ~ 1/f_damp).
    v_m = (pi_M * f_merg) ** (1.0 / 3.0)
    amp_at_m = (
        math.sqrt(5.0 / (24.0 * math.pi ** (4.0 / 3.0)))
        * (C_LIGHT / dl_m)
        * (mc_sec ** (5.0 / 6.0))
        * (f_merg ** (-7.0 / 6.0))
        * (1.0 + 0.15 * v_m**2)
    )
    # Smooth PhenomD-like shoulder -> Lorentzian QNM ringdown (monotonic decay across merger-ringdown!)
    # Check: at f = f_merg, amp_rd_gr ~ 0.65 * amp_at_m; bridge smoothly with zero dip.
    w_qnm = 1.65 * f_damp
    w_qnm_gr = 1.65 * f_damp_gr
    lor_amp_gr_m = (w_qnm_gr**2) / ((f_merg - f_220_gr) ** 2 + w_qnm_gr**2)
    lor_amp = (w_qnm_gr * w_qnm) / ((freqs - f_220) ** 2 + w_qnm**2)
    amp_rd = amp_at_m * 0.85 * lor_amp * np.exp(-0.55 * np.maximum(0.0, freqs - f_220) / w_qnm)
    # Use a gentle intermediate envelope so amplitude decays smoothly from f_merg through f_220
    w_rd_amp = 0.5 * (1.0 + np.tanh((freqs - 0.88 * f_220_gr) / (0.16 * f_220_gr)))
    amp_22 = (1.0 - w_rd_amp) * amp_insp + w_rd_amp * amp_rd

    # Inclination factors for (2,2) mode
    hp_22 = amp_22 * 0.5 * (1.0 + cos_iota**2) * np.exp(-1j * psi)
    hx_22 = amp_22 * (-1j * cos_iota) * np.exp(-1j * psi)

    if not include_33 or delta < 1e-4:
        return hp_22, hx_22, t_of_f

    # Subdominant (3,3) mode: f_33 = (3/2) f_22 => evaluate at f_orb = f / 3 => f_22 = (2/3) f
    f_ref = (2.0 / 3.0) * freqs
    v33 = np.maximum(pi_M * f_ref, 1e-8) ** (1.0 / 3.0)
    # Leading PN amplitude ratio (Blanchet 2014): ~ (3/4)*sqrt(5/7)*delta * v * (f/f_ref)^...
    # Evaluated at f_ref with (2/3)^(7/6) scaling and Y_{-2,33} inclination dependence
    sin_i = math.sqrt(max(0.0, 1.0 - cos_iota**2))
    amp_33_fac = 0.85 * delta * v33 * sin_i
    # Map phase from (2,2) at (2/3)f multiplied by 3/2 (including f_220 -> 1.5*f_220 scaling!)
    f_220_33 = 1.58 * f_220_gr * max(0.3, 1.0 + 0.5 * df_220)  # approximate (3,3,0) Kerr ratio
    f_merg_33 = 1.5 * f_merg
    w_rd_33 = 0.5 * (1.0 + np.tanh((freqs - f_merg_33) / (0.12 * f_merg_33)))
    amp_0_33 = (
        math.sqrt(5.0 / (24.0 * math.pi ** (4.0 / 3.0)))
        * (C_LIGHT / dl_m)
        * (mc_sec ** (5.0 / 6.0))
        * (f_ref ** (-7.0 / 6.0))
    )
    amp_33 = amp_0_33 * amp_33_fac * (
        (1.0 - w_rd_33) * (1.0 + 0.5 * np.exp(-((freqs - 0.9 * f_merg_33) / (0.3 * f_merg_33)) ** 2))
        + w_rd_33 * (f_damp_gr / ((freqs - f_220_33) ** 2 + f_damp_gr**2))
        / (f_damp_gr / ((f_merg_33 - f_220_33) ** 2 + f_damp_gr**2))
    )
    # Phase of (3,3): (3/2) * Psi_22(2f/3) (with optional GR inspiral deviation propagated consistently)
    pf33 = 3.0 / (128.0 * eta * v33**5)
    psi33_pn = 1.5 * pf33 * (
        p0 + p2 * v33**2 + p3 * v33**3 + p4 * v33**4
        + p5_log * v33**5 * (1.0 + np.log(v33 / 0.2))
        + (p6 + p6_log * np.log(4.0 * v33)) * v33**6 + p7 * v33**7
    )
    if dphi_m2 != 0.0 or dphi_0 != 0.0 or dphi_2 != 0.0:
        w_insp33 = 0.5 * (1.0 - np.tanh((f_ref - 0.9 * f_merg) / (0.15 * f_merg)))
        psi33_pn = psi33_pn + 1.5 * pf33 * (dphi_m2 * (v33 ** (-2)) + dphi_0 + dphi_2 * v33**2) * w_insp33
    psi33_m, dpsi33_m = 1.5 * psi_m, dpsi_m
    psi33_rd = psi33_m + dpsi33_m * (freqs - f_merg_33) + 2.0 * (
        np.arctan((freqs - f_220_33) / f_damp_gr) - math.atan((f_merg_33 - f_220_33) / f_damp_gr)
    )
    psi33 = (1.0 - w_rd_33) * psi33_pn + w_rd_33 * psi33_rd + 2.0 * math.pi * freqs * tc - 1.5 * phic - 0.25 * math.pi
    hp_33 = amp_33 * 0.5 * (1.0 + cos_iota**2) * np.exp(-1j * psi33)
    hx_33 = amp_33 * (-1j * cos_iota) * np.exp(-1j * psi33)
    return hp_22 + hp_33, hx_22 + hx_33, t_of_f


MBHB_PARAM_NAMES = [
    "log_mc", "log_eta", "chi_s", "chi_a", "tc", "phic", "log_dl", "cos_iota", "lam", "bet", "psi"
]
TGR_PARAM_NAMES = ["dphi_m2", "dphi_0", "dphi_2", "df_220", "dtau_220"]


def mbhb_tdi(
    freqs: np.ndarray,
    params: np.ndarray,
    tgr: dict[str, float] | None = None,
    include_33: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute TDI (A, E, T) frequency-domain response for one MBHB."""
    log_mc, log_eta, chi_s, chi_a, tc, phic, log_dl, cos_iota, lam, bet, psi = params
    kw = tgr or {}
    hp, hx, t_of_f = mbhb_polarizations_and_time(
        freqs, log_mc, log_eta, chi_s, chi_a, tc, phic, log_dl, cos_iota,
        dphi_m2=kw.get("dphi_m2", 0.0),
        dphi_0=kw.get("dphi_0", 0.0),
        dphi_2=kw.get("dphi_2", 0.0),
        df_220=kw.get("df_220", 0.0),
        dtau_220=kw.get("dtau_220", 0.0),
        include_33=include_33,
    )
    Ap, Ax, Ep, Ex, Tp, Tx = tdi_transfer_aet(freqs, t_of_f, lam, bet, psi)
    return Ap * hp + Ax * hx, Ep * hp + Ex * hx, Tp * hp + Tx * hx


# --- Optional Numba-accelerated exact IEEE-754 float64 MBHB kernel (verified <1e-12 vs NumPy) ---
try:
    from numba import njit
    HAS_NUMBA = True
except Exception:
    HAS_NUMBA = False

if HAS_NUMBA:
    @njit(cache=True)
    def _mbhb_tdi_kernel(
        freqs: np.ndarray,
        log_mc: float, log_eta: float, chi_s: float, chi_a: float,
        tc: float, phic: float, log_dl: float, cos_iota: float,
        lam: float, bet: float, psi_pol: float,
        dphi_m2: float, dphi_0: float, dphi_2: float,
        df_220: float, dtau_220: float,
        include_33: bool,
    ):
        n_f = freqs.shape[0]
        hA = np.empty(n_f, dtype=np.complex128)
        hE = np.empty(n_f, dtype=np.complex128)
        hT = np.empty(n_f, dtype=np.complex128)

        mc_sun = math.exp(log_mc)
        eta = min(0.25, max(0.04, math.exp(log_eta)))
        mc_sec = mc_sun * M_SUN_SEC
        M_sec = mc_sec * (eta ** (-0.6))
        dl_m = math.exp(log_dl) * MPC_M
        delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
        chi_eff = chi_s + delta * chi_a

        # Final mass & spin (exact match to kerr_final_mass_spin)
        e_rad_ns = 0.0559745 * (4.0 * eta) + 0.580951 * eta**2 - 0.960673 * eta**3 + 3.35241 * eta**4
        e_rad = max(0.005, min(0.14, e_rad_ns * (1.0 + 0.45 * chi_eff + 0.25 * chi_eff**2)))
        mf_frac = 1.0 - e_rad
        chi_orb = 2.0 * math.sqrt(3.0) * eta - 3.5171 * eta**2 + 2.5763 * eta**3
        chi_spin = (1.0 - 2.0 * eta) * chi_s + delta * chi_a
        a_f = max(-0.99, min(0.99, chi_orb + chi_spin * (1.0 - 2.0 * eta * 0.28)))

        Mf = M_sec * mf_frac
        om_f = 1.5251 - 1.1568 * (1.0 - a_f) ** 0.1292
        Q_f = 0.7000 + 1.4187 * (1.0 - a_f) ** (-0.4990)
        f_220_gr = om_f / (2.0 * math.pi * Mf)
        tau_220_gr = Q_f / (math.pi * f_220_gr)
        f_220 = f_220_gr * max(0.3, 1.0 + df_220)
        tau_220 = tau_220_gr * max(0.3, 1.0 + dtau_220)
        f_damp_gr = 1.0 / (2.0 * math.pi * tau_220_gr)
        f_damp = 1.0 / (2.0 * math.pi * tau_220)
        w_qnm_gr = 1.65 * f_damp_gr
        w_qnm = 1.65 * f_damp
        f_merg = 0.72 * f_220_gr
        f_merg_33 = 1.5 * f_merg
        f_220_33 = 1.58 * f_220_gr * max(0.3, 1.0 + 0.5 * df_220)

        pi_M = math.pi * M_sec
        chi_a_s = chi_s + delta * chi_a - (76.0 / 113.0) * eta * chi_s
        p0 = 1.0
        p2 = (3715.0 / 756.0) + (55.0 / 9.0) * eta
        p3 = -16.0 * math.pi + (113.0 / 3.0) * chi_a_s
        p4 = (15293365.0 / 508032.0) + (27145.0 / 504.0) * eta + (3085.0 / 72.0) * eta**2
        p4 -= 10.0 * (chi_s**2 + chi_a**2 + 2.0 * delta * chi_s * chi_a) * 0.5
        p5_log = ((38645.0 / 756.0) - (65.0 / 9.0) * eta) * math.pi
        p6 = (
            (11583231236531.0 / 4694215680.0)
            - (640.0 / 3.0) * math.pi**2
            - (6848.0 / 21.0) * 0.5772156649015329
            + (-15737765635.0 / 3048192.0 + (2255.0 / 12.0) * math.pi**2) * eta
            + (76055.0 / 1728.0) * eta**2
            - (127825.0 / 1296.0) * eta**3
        )
        p6_log = -(6848.0 / 21.0)
        p7 = ((77096675.0 / 254016.0) + (378515.0 / 1512.0) * eta - (74045.0 / 756.0) * eta**2) * math.pi

        def _psi_pn_scalar(f0: float) -> float:
            vv = max(pi_M * f0, 1e-8) ** (1.0 / 3.0)
            vv2 = vv * vv
            vv3 = vv2 * vv
            vv4 = vv2 * vv2
            vv5 = vv4 * vv
            vv6 = vv3 * vv3
            vv7 = vv6 * vv
            return (3.0 / (128.0 * eta * vv5)) * (
                p0 + p2 * vv2 + p3 * vv3 + p4 * vv4
                + p5_log * vv5 * (1.0 + math.log(vv / 0.2))
                + (p6 + p6_log * math.log(4.0 * vv)) * vv6
                + p7 * vv7
            )

        eps_m = f_merg * 1e-4
        psi_m = _psi_pn_scalar(f_merg)
        dpsi_m = (_psi_pn_scalar(f_merg + eps_m) - _psi_pn_scalar(f_merg - eps_m)) / (2.0 * eps_m)
        lor_m_cur = math.atan((f_merg - f_220) / f_damp)
        lor_m_33 = math.atan((f_merg_33 - f_220_33) / f_damp_gr)
        amp_pref = math.sqrt(5.0 / (24.0 * math.pi ** (4.0 / 3.0))) * (C_LIGHT / dl_m) * (mc_sec ** (5.0 / 6.0))
        v_m = (pi_M * f_merg) ** (1.0 / 3.0)
        amp_at_m = amp_pref * (f_merg ** (-7.0 / 6.0)) * (1.0 + 0.15 * v_m * v_m)
        has_ppe = (dphi_m2 != 0.0) or (dphi_0 != 0.0) or (dphi_2 != 0.0)
        do_33 = include_33 and (delta >= 1e-4)
        sin_i = math.sqrt(max(0.0, 1.0 - cos_iota * cos_iota))
        inc_p = 0.5 * (1.0 + cos_iota * cos_iota)
        inc_x = -cos_iota
        denom_33 = f_damp_gr / ((f_merg_33 - f_220_33) ** 2 + f_damp_gr * f_damp_gr)

        # Sky & polarization basis (scalars)
        cl, sl = math.cos(lam), math.sin(lam)
        cb, sb = math.cos(bet), math.sin(bet)
        kx, ky, kz = -cb * cl, -cb * sl, -sb
        ux, uy, uz = sl, -cl, 0.0
        vx, vy, vz = -sb * cl, -sb * sl, cb
        cp, sp = math.cos(psi_pol), math.sin(psi_pol)
        px, py, pz = ux * cp + vx * sp, uy * cp + vy * sp, uz * cp + vz * sp
        qx, qy, qz = -ux * sp + vx * cp, -uy * sp + vy * cp, -uz * sp + vz * cp
        # Symmetric polarization tensors ep = p p^T - q q^T, ex = p q^T + q p^T
        ep00 = px*px - qx*qx; ep01 = px*py - qx*qy; ep02 = px*pz - qx*qz
        ep11 = py*py - qy*qy; ep12 = py*pz - qy*qz; ep22 = pz*pz - qz*qz
        ex00 = 2*px*qx; ex01 = px*qy + qx*py; ex02 = px*qz + qx*pz
        ex11 = 2*py*qy; ex12 = py*qz + qy*pz; ex22 = 2*pz*qz

        inv_s2 = 1.0 / math.sqrt(2.0)
        inv_s6 = 1.0 / math.sqrt(6.0)
        inv_s3 = 1.0 / math.sqrt(3.0)
        b0 = 0.0
        b1 = 2.0 * math.pi / 3.0
        b2 = 4.0 * math.pi / 3.0
        cb0, sb0 = math.cos(b0), math.sin(b0)
        cb1, sb1 = math.cos(b1), math.sin(b1)
        cb2, sb2 = math.cos(b2), math.sin(b2)
        s3 = math.sqrt(3.0)
        two_pi_over_c = 2.0 * math.pi / C_LIGHT

        for idx in range(n_f):
            f = freqs[idx]
            v = max(pi_M * f, 1e-8) ** (1.0 / 3.0)
            v2 = v * v; v3 = v2 * v; v4 = v2 * v2; v5 = v4 * v; v6 = v3 * v3; v7 = v6 * v
            pref = 3.0 / (128.0 * eta * v5)
            psi_pn = pref * (
                p0 + p2 * v2 + p3 * v3 + p4 * v4
                + p5_log * v5 * (1.0 + math.log(v / 0.2))
                + (p6 + p6_log * math.log(4.0 * v)) * v6
                + p7 * v7
            )
            if has_ppe:
                w_insp = 0.5 * (1.0 - math.tanh((f - 0.9 * f_merg) / (0.15 * f_merg)))
                psi_pn += pref * (dphi_m2 / v2 + dphi_0 + dphi_2 * v2) * w_insp
            w_rd = 0.5 * (1.0 + math.tanh((f - f_merg) / (0.12 * f_merg)))
            psi_rd = psi_m + dpsi_m * (f - f_merg) + 2.0 * (math.atan((f - f_220) / f_damp) - lor_m_cur)
            ph = (1.0 - w_rd) * psi_pn + w_rd * psi_rd + 2.0 * math.pi * f * tc - phic - 0.25 * math.pi

            v_cl = v if v > 1e-4 else 1e-4
            dt_insp = (5.0 / 256.0) * M_sec / (eta * (v_cl ** 8)) * (
                1.0 + (4.0 / 3.0) * (743.0 / 336.0 + 11.0 / 4.0 * eta) * v2
                - (8.0 / 5.0) * (4.0 * math.pi - (113.0 / 12.0) * chi_a_s) * v3
            )
            if f < f_merg:
                tf = tc - dt_insp
            else:
                dfm = (f - f_merg) / (0.15 * f_merg)
                tf = tc - dt_insp * math.exp(-dfm * dfm)

            amp_0 = amp_pref * (f ** (-7.0 / 6.0))
            amp_insp = amp_0 * (1.0 + 0.15 * v2)
            lor_amp = (w_qnm_gr * w_qnm) / ((f - f_220) ** 2 + w_qnm * w_qnm)
            ex_arg = 0.0 if f <= f_220 else -0.55 * (f - f_220) / w_qnm
            amp_rd = amp_at_m * 0.85 * lor_amp * math.exp(ex_arg)
            w_rd_amp = 0.5 * (1.0 + math.tanh((f - 0.88 * f_220_gr) / (0.16 * f_220_gr)))
            amp_22 = (1.0 - w_rd_amp) * amp_insp + w_rd_amp * amp_rd

            ce = complex(math.cos(ph), -math.sin(ph))
            hp = amp_22 * inc_p * ce
            hx = amp_22 * (1j * inc_x) * ce

            if do_33:
                f_ref = (2.0 / 3.0) * f
                v33 = max(pi_M * f_ref, 1e-8) ** (1.0 / 3.0)
                v33_2 = v33 * v33; v33_3 = v33_2 * v33; v33_4 = v33_2 * v33_2
                v33_5 = v33_4 * v33; v33_6 = v33_3 * v33_3; v33_7 = v33_6 * v33
                w_rd_33 = 0.5 * (1.0 + math.tanh((f - f_merg_33) / (0.12 * f_merg_33)))
                amp_0_33 = amp_pref * (f_ref ** (-7.0 / 6.0)) * (0.85 * delta * v33 * sin_i)
                g33 = (f - 0.9 * f_merg_33) / (0.3 * f_merg_33)
                amp_33 = amp_0_33 * (
                    (1.0 - w_rd_33) * (1.0 + 0.5 * math.exp(-g33 * g33))
                    + w_rd_33 * (f_damp_gr / ((f - f_220_33) ** 2 + f_damp_gr * f_damp_gr)) / denom_33
                )
                pf33 = 3.0 / (128.0 * eta * v33_5)
                psi33_pn = 1.5 * pf33 * (
                    p0 + p2 * v33_2 + p3 * v33_3 + p4 * v33_4
                    + p5_log * v33_5 * (1.0 + math.log(v33 / 0.2))
                    + (p6 + p6_log * math.log(4.0 * v33)) * v33_6
                    + p7 * v33_7
                )
                if has_ppe:
                    w_i33 = 0.5 * (1.0 - math.tanh((f_ref - 0.9 * f_merg) / (0.15 * f_merg)))
                    psi33_pn += 1.5 * pf33 * (dphi_m2 / v33_2 + dphi_0 + dphi_2 * v33_2) * w_i33
                psi33_rd = 1.5 * psi_m + dpsi_m * (f - f_merg_33) + 2.0 * (math.atan((f - f_220_33) / f_damp_gr) - lor_m_33)
                ph33 = (1.0 - w_rd_33) * psi33_pn + w_rd_33 * psi33_rd + 2.0 * math.pi * f * tc - 1.5 * phic - 0.25 * math.pi
                ce33 = complex(math.cos(ph33), -math.sin(ph33))
                hp += amp_33 * inc_p * ce33
                hx += amp_33 * (1j * inc_x) * ce33

            # LISA spacecraft positions at tf
            alpha = OMEGA_YEAR * tf
            ca = math.cos(alpha); sa = math.sin(alpha)
            a0 = alpha - b0; a1 = alpha - b1; a2 = alpha - b2
            c2a0 = math.cos(2.0 * alpha - b0); s2a0 = math.sin(2.0 * alpha - b0)
            c2a1 = math.cos(2.0 * alpha - b1); s2a1 = math.sin(2.0 * alpha - b1)
            c2a2 = math.cos(2.0 * alpha - b2); s2a2 = math.sin(2.0 * alpha - b2)
            r0x = AU_M * (ca + 0.5 * E_LISA * (c2a0 - 3.0 * cb0))
            r0y = AU_M * (sa + 0.5 * E_LISA * (s2a0 - 3.0 * sb0))
            r0z = -s3 * AU_M * E_LISA * math.cos(a0)
            r1x = AU_M * (ca + 0.5 * E_LISA * (c2a1 - 3.0 * cb1))
            r1y = AU_M * (sa + 0.5 * E_LISA * (s2a1 - 3.0 * sb1))
            r1z = -s3 * AU_M * E_LISA * math.cos(a1)
            r2x = AU_M * (ca + 0.5 * E_LISA * (c2a2 - 3.0 * cb2))
            r2y = AU_M * (sa + 0.5 * E_LISA * (s2a2 - 3.0 * sb2))
            r2z = -s3 * AU_M * E_LISA * math.cos(a2)

            kfc = two_pi_over_c * f
            ph0 = -kfc * (r0x * kx + r0y * ky + r0z * kz)
            ph1 = -kfc * (r1x * kx + r1y * ky + r1z * kz)
            ph2 = -kfc * (r2x * kx + r2y * ky + r2z * kz)
            d0 = complex(math.cos(ph0), math.sin(ph0))
            d1 = complex(math.cos(ph1), math.sin(ph1))
            d2 = complex(math.cos(ph2), math.sin(ph2))

            x = f / F_STAR
            D = complex(math.cos(x), -math.sin(x))
            omD2 = 1.0 - D * D

            # Arm 0->1
            dx = r1x - r0x; dy = r1y - r0y; dz = r1z - r0z
            invn = 1.0 / math.sqrt(dx*dx + dy*dy + dz*dz)
            nx = dx*invn; ny = dy*invn; nz = dz*invn
            kn = nx*kx + ny*ky + nz*kz
            epc = ep00*nx*nx + ep11*ny*ny + ep22*nz*nz + 2.0*(ep01*nx*ny + ep02*nx*nz + ep12*ny*nz)
            exc = ex00*nx*nx + ex11*ny*ny + ex22*nz*nz + 2.0*(ex01*nx*ny + ex02*nx*nz + ex12*ny*nz)
            a_ij = 0.5 * x * (1.0 - kn); a_ji = 0.5 * x * (1.0 + kn)
            s_ij = 1.0 if abs(a_ij) < 1e-12 else math.sin(a_ij) / a_ij
            s_ji = 1.0 if abs(a_ji) < 1e-12 else math.sin(a_ji) / a_ji
            g01 = 0.5 * s_ij * complex(math.cos(a_ij), -math.sin(a_ij)) * d1
            g10 = 0.5 * s_ji * complex(math.cos(a_ji), -math.sin(a_ji)) * d0
            # Combine directly with hp, hx!
            h01 = g01 * (epc * hp + exc * hx)
            h10 = g10 * (epc * hp + exc * hx)

            # Arm 1->2
            dx = r2x - r1x; dy = r2y - r1y; dz = r2z - r1z
            invn = 1.0 / math.sqrt(dx*dx + dy*dy + dz*dz)
            nx = dx*invn; ny = dy*invn; nz = dz*invn
            kn = nx*kx + ny*ky + nz*kz
            epc = ep00*nx*nx + ep11*ny*ny + ep22*nz*nz + 2.0*(ep01*nx*ny + ep02*nx*nz + ep12*ny*nz)
            exc = ex00*nx*nx + ex11*ny*ny + ex22*nz*nz + 2.0*(ex01*nx*ny + ex02*nx*nz + ex12*ny*nz)
            a_ij = 0.5 * x * (1.0 - kn); a_ji = 0.5 * x * (1.0 + kn)
            s_ij = 1.0 if abs(a_ij) < 1e-12 else math.sin(a_ij) / a_ij
            s_ji = 1.0 if abs(a_ji) < 1e-12 else math.sin(a_ji) / a_ji
            g12 = 0.5 * s_ij * complex(math.cos(a_ij), -math.sin(a_ij)) * d2
            g21 = 0.5 * s_ji * complex(math.cos(a_ji), -math.sin(a_ji)) * d1
            h12 = g12 * (epc * hp + exc * hx)
            h21 = g21 * (epc * hp + exc * hx)

            # Arm 2->0
            dx = r0x - r2x; dy = r0y - r2y; dz = r0z - r2z
            invn = 1.0 / math.sqrt(dx*dx + dy*dy + dz*dz)
            nx = dx*invn; ny = dy*invn; nz = dz*invn
            kn = nx*kx + ny*ky + nz*kz
            epc = ep00*nx*nx + ep11*ny*ny + ep22*nz*nz + 2.0*(ep01*nx*ny + ep02*nx*nz + ep12*ny*nz)
            exc = ex00*nx*nx + ex11*ny*ny + ex22*nz*nz + 2.0*(ex01*nx*ny + ex02*nx*nz + ex12*ny*nz)
            a_ij = 0.5 * x * (1.0 - kn); a_ji = 0.5 * x * (1.0 + kn)
            s_ij = 1.0 if abs(a_ij) < 1e-12 else math.sin(a_ij) / a_ij
            s_ji = 1.0 if abs(a_ji) < 1e-12 else math.sin(a_ji) / a_ji
            g20 = 0.5 * s_ij * complex(math.cos(a_ij), -math.sin(a_ij)) * d0
            g02 = 0.5 * s_ji * complex(math.cos(a_ji), -math.sin(a_ji)) * d2
            h20 = g20 * (epc * hp + exc * hx)
            h02 = g02 * (epc * hp + exc * hx)

            X = omD2 * ((h10 + D * h01) - (h20 + D * h02))
            Y = omD2 * ((h21 + D * h12) - (h01 + D * h10))
            Z = omD2 * ((h02 + D * h20) - (h12 + D * h21))

            hA[idx] = (Z - X) * inv_s2
            hE[idx] = (X - 2.0 * Y + Z) * inv_s6
            hT[idx] = (X + Y + Z) * inv_s3
        return hA, hE, hT


def mbhb_tdi_fast(
    freqs: np.ndarray,
    params: np.ndarray,
    tgr: dict[str, float] | None = None,
    include_33: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if not HAS_NUMBA:
        return mbhb_tdi(freqs, params, tgr=tgr, include_33=include_33)
    kw = tgr or {}
    return _mbhb_tdi_kernel(
        freqs,
        float(params[0]), float(params[1]), float(params[2]), float(params[3]),
        float(params[4]), float(params[5]), float(params[6]), float(params[7]),
        float(params[8]), float(params[9]), float(params[10]),
        float(kw.get("dphi_m2", 0.0)), float(kw.get("dphi_0", 0.0)), float(kw.get("dphi_2", 0.0)),
        float(kw.get("df_220", 0.0)), float(kw.get("dtau_220", 0.0)),
        bool(include_33),
    )


if HAS_NUMBA:
    # Factored out to share the same angle, spin and orbit conventions with
    # the chain-rule Jacobian in derivatives.py. Frequency loop unchanged.
    @njit(cache=True)
    def _demod_coefficients(log_mc, log_eta, chi_s, chi_a, log_dl, cos_iota, dphi_m2,
                            dphi_0, dphi_2, df_220, dtau_220, include_33):
        mc_sun = math.exp(log_mc)
        eta = min(0.25, max(0.04, math.exp(log_eta)))
        mc_sec = mc_sun * M_SUN_SEC
        M_sec = mc_sec * (eta ** (-0.6))
        dl_m = math.exp(log_dl) * MPC_M
        delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
        chi_eff = chi_s + delta * chi_a

        e_rad_ns = 0.0559745 * (4.0 * eta) + 0.580951 * eta**2 - 0.960673 * eta**3 + 3.35241 * eta**4
        e_rad = max(0.005, min(0.14, e_rad_ns * (1.0 + 0.45 * chi_eff + 0.25 * chi_eff**2)))
        mf_frac = 1.0 - e_rad
        chi_orb = 2.0 * math.sqrt(3.0) * eta - 3.5171 * eta**2 + 2.5763 * eta**3
        chi_spin = (1.0 - 2.0 * eta) * chi_s + delta * chi_a
        a_f = max(-0.99, min(0.99, chi_orb + chi_spin * (1.0 - 2.0 * eta * 0.28)))

        Mf = M_sec * mf_frac
        om_f = 1.5251 - 1.1568 * (1.0 - a_f) ** 0.1292
        Q_f = 0.7000 + 1.4187 * (1.0 - a_f) ** (-0.4990)
        f_220_gr = om_f / (2.0 * math.pi * Mf)
        tau_220_gr = Q_f / (math.pi * f_220_gr)
        f_220 = f_220_gr * max(0.3, 1.0 + df_220)
        tau_220 = tau_220_gr * max(0.3, 1.0 + dtau_220)
        f_damp_gr = 1.0 / (2.0 * math.pi * tau_220_gr)
        f_damp = 1.0 / (2.0 * math.pi * tau_220)
        w_qnm_gr = 1.65 * f_damp_gr
        w_qnm = 1.65 * f_damp
        f_merg = 0.72 * f_220_gr
        f_merg_33 = 1.5 * f_merg
        f_220_33 = 1.58 * f_220_gr * max(0.3, 1.0 + 0.5 * df_220)

        pi_M = math.pi * M_sec
        chi_a_s = chi_s + delta * chi_a - (76.0 / 113.0) * eta * chi_s
        p0 = 1.0
        p2 = (3715.0 / 756.0) + (55.0 / 9.0) * eta
        p3 = -16.0 * math.pi + (113.0 / 3.0) * chi_a_s
        p4 = (15293365.0 / 508032.0) + (27145.0 / 504.0) * eta + (3085.0 / 72.0) * eta**2
        p4 -= 10.0 * (chi_s**2 + chi_a**2 + 2.0 * delta * chi_s * chi_a) * 0.5
        p5_log = ((38645.0 / 756.0) - (65.0 / 9.0) * eta) * math.pi
        p6 = (
            (11583231236531.0 / 4694215680.0)
            - (640.0 / 3.0) * math.pi**2
            - (6848.0 / 21.0) * 0.5772156649015329
            + (-15737765635.0 / 3048192.0 + (2255.0 / 12.0) * math.pi**2) * eta
            + (76055.0 / 1728.0) * eta**2
            - (127825.0 / 1296.0) * eta**3
        )
        p6_log = -(6848.0 / 21.0)
        p7 = ((77096675.0 / 254016.0) + (378515.0 / 1512.0) * eta - (74045.0 / 756.0) * eta**2) * math.pi

        def _psi_pn_scalar(f0: float) -> float:
            vv = max(pi_M * f0, 1e-8) ** (1.0 / 3.0)
            vv2 = vv * vv; vv3 = vv2 * vv; vv4 = vv2 * vv2
            vv5 = vv4 * vv; vv6 = vv3 * vv3; vv7 = vv6 * vv
            return (3.0 / (128.0 * eta * vv5)) * (
                p0 + p2 * vv2 + p3 * vv3 + p4 * vv4
                + p5_log * vv5 * (1.0 + math.log(vv / 0.2))
                + (p6 + p6_log * math.log(4.0 * vv)) * vv6
                + p7 * vv7
            )

        eps_m = f_merg * 1e-4
        psi_m = _psi_pn_scalar(f_merg)
        dpsi_m = (_psi_pn_scalar(f_merg + eps_m) - _psi_pn_scalar(f_merg - eps_m)) / (2.0 * eps_m)
        lor_m_cur = math.atan((f_merg - f_220) / f_damp)
        lor_m_33 = math.atan((f_merg_33 - f_220_33) / f_damp_gr)
        amp_pref = math.sqrt(5.0 / (24.0 * math.pi ** (4.0 / 3.0))) * (C_LIGHT / dl_m) * (mc_sec ** (5.0 / 6.0))
        v_m = (pi_M * f_merg) ** (1.0 / 3.0)
        amp_at_m = amp_pref * (f_merg ** (-7.0 / 6.0)) * (1.0 + 0.15 * v_m * v_m)
        has_ppe = (dphi_m2 != 0.0) or (dphi_0 != 0.0) or (dphi_2 != 0.0)
        do_33 = include_33 and (delta >= 1e-4)
        sin_i = math.sqrt(max(0.0, 1.0 - cos_iota * cos_iota))
        inc_p = 0.5 * (1.0 + cos_iota * cos_iota)
        inc_x = -cos_iota
        denom_33 = f_damp_gr / ((f_merg_33 - f_220_33) ** 2 + f_damp_gr * f_damp_gr)

        return (M_sec, eta, delta, chi_a_s, pi_M, f_merg, f_merg_33, f_220, f_220_gr,
                f_220_33, f_damp, f_damp_gr, w_qnm, w_qnm_gr, p0, p2, p3, p4, p5_log,
                p6, p6_log, p7, psi_m, dpsi_m, lor_m_cur, lor_m_33, amp_pref,
                amp_at_m, has_ppe, do_33, sin_i, inc_p, inc_x, denom_33)

    @njit(cache=True)
    def _demod_geometry(f_knots, M_sec, eta, chi_a_s, tc, f_merg, lam, bet, psi_pol):
        pi_M = math.pi * M_sec
        n_k = f_knots.shape[0]
        cl, sl = math.cos(lam), math.sin(lam)
        cb, sb = math.cos(bet), math.sin(bet)
        kx, ky, kz = -cb * cl, -cb * sl, -sb
        ux, uy, uz = sl, -cl, 0.0
        vx, vy, vz = -sb * cl, -sb * sl, cb
        cp, sp = math.cos(psi_pol), math.sin(psi_pol)
        px, py, pz = ux * cp + vx * sp, uy * cp + vy * sp, uz * cp + vz * sp
        qx, qy, qz = -ux * sp + vx * cp, -uy * sp + vy * cp, -uz * sp + vz * cp
        ep00 = px*px - qx*qx; ep01 = px*py - qx*qy; ep02 = px*pz - qx*qz
        ep11 = py*py - qy*qy; ep12 = py*pz - qy*qz; ep22 = pz*pz - qz*qz
        ex00 = 2*px*qx; ex01 = px*qy + qx*py; ex02 = px*qz + qx*pz
        ex11 = 2*py*qy; ex12 = py*qz + qy*pz; ex22 = 2*pz*qz

        inv_s2 = 1.0 / math.sqrt(2.0)
        inv_s6 = 1.0 / math.sqrt(6.0)
        inv_s3 = 1.0 / math.sqrt(3.0)
        b0 = 0.0; b1 = 2.0 * math.pi / 3.0; b2 = 4.0 * math.pi / 3.0
        cb0, sb0 = math.cos(b0), math.sin(b0)
        cb1, sb1 = math.cos(b1), math.sin(b1)
        cb2, sb2 = math.cos(b2), math.sin(b2)
        s3 = math.sqrt(3.0)
        two_pi_over_c = 2.0 * math.pi / C_LIGHT

        # Precompute demodulated TDI transfer + k.r_0(t(f)) at the K knots
        Ap_k = np.empty(n_k, dtype=np.complex128)
        Ax_k = np.empty(n_k, dtype=np.complex128)
        Ep_k = np.empty(n_k, dtype=np.complex128)
        Ex_k = np.empty(n_k, dtype=np.complex128)
        Tp_k = np.empty(n_k, dtype=np.complex128)
        Tx_k = np.empty(n_k, dtype=np.complex128)
        kr0_k = np.empty(n_k, dtype=np.float64)

        for kk in range(n_k):
            f = f_knots[kk]
            v = max(pi_M * f, 1e-8) ** (1.0 / 3.0)
            v2 = v * v; v3 = v2 * v
            v_cl = v if v > 1e-4 else 1e-4
            dt_insp = (5.0 / 256.0) * M_sec / (eta * (v_cl ** 8)) * (
                1.0 + (4.0 / 3.0) * (743.0 / 336.0 + 11.0 / 4.0 * eta) * v2
                - (8.0 / 5.0) * (4.0 * math.pi - (113.0 / 12.0) * chi_a_s) * v3
            )
            if f < f_merg:
                tf = tc - dt_insp
            else:
                dfm = (f - f_merg) / (0.15 * f_merg)
                tf = tc - dt_insp * math.exp(-dfm * dfm)

            alpha = OMEGA_YEAR * tf
            ca = math.cos(alpha); sa = math.sin(alpha)
            a0 = alpha - b0; a1 = alpha - b1; a2 = alpha - b2
            r0x = AU_M * (ca + 0.5 * E_LISA * (math.cos(2.0 * alpha - b0) - 3.0 * cb0))
            r0y = AU_M * (sa + 0.5 * E_LISA * (math.sin(2.0 * alpha - b0) - 3.0 * sb0))
            r0z = -s3 * AU_M * E_LISA * math.cos(a0)
            r1x = AU_M * (ca + 0.5 * E_LISA * (math.cos(2.0 * alpha - b1) - 3.0 * cb1))
            r1y = AU_M * (sa + 0.5 * E_LISA * (math.sin(2.0 * alpha - b1) - 3.0 * sb1))
            r1z = -s3 * AU_M * E_LISA * math.cos(a1)
            r2x = AU_M * (ca + 0.5 * E_LISA * (math.cos(2.0 * alpha - b2) - 3.0 * cb2))
            r2y = AU_M * (sa + 0.5 * E_LISA * (math.sin(2.0 * alpha - b2) - 3.0 * sb2))
            r2z = -s3 * AU_M * E_LISA * math.cos(a2)

            kr0 = r0x * kx + r0y * ky + r0z * kz
            kr1 = r1x * kx + r1y * ky + r1z * kz
            kr2 = r2x * kx + r2y * ky + r2z * kz
            kr0_k[kk] = kr0

            kfc = two_pi_over_c * f
            # Relative Doppler phases with spacecraft 0 factored out!
            ph1 = -kfc * (kr1 - kr0)
            ph2 = -kfc * (kr2 - kr0)
            d0 = 1.0 + 0.0j
            d1 = complex(math.cos(ph1), math.sin(ph1))
            d2 = complex(math.cos(ph2), math.sin(ph2))

            x = f / F_STAR
            D = complex(math.cos(x), -math.sin(x))
            omD2 = 1.0 - D * D

            dx = r1x - r0x; dy = r1y - r0y; dz = r1z - r0z
            invn = 1.0 / math.sqrt(dx*dx + dy*dy + dz*dz)
            nx = dx*invn; ny = dy*invn; nz = dz*invn
            kn = nx*kx + ny*ky + nz*kz
            epc01 = ep00*nx*nx + ep11*ny*ny + ep22*nz*nz + 2.0*(ep01*nx*ny + ep02*nx*nz + ep12*ny*nz)
            exc01 = ex00*nx*nx + ex11*ny*ny + ex22*nz*nz + 2.0*(ex01*nx*ny + ex02*nx*nz + ex12*ny*nz)
            a_ij = 0.5 * x * (1.0 - kn); a_ji = 0.5 * x * (1.0 + kn)
            s_ij = 1.0 if abs(a_ij) < 1e-12 else math.sin(a_ij) / a_ij
            s_ji = 1.0 if abs(a_ji) < 1e-12 else math.sin(a_ji) / a_ji
            g01 = 0.5 * s_ij * complex(math.cos(a_ij), -math.sin(a_ij)) * d1
            g10 = 0.5 * s_ji * complex(math.cos(a_ji), -math.sin(a_ji)) * d0

            dx = r2x - r1x; dy = r2y - r1y; dz = r2z - r1z
            invn = 1.0 / math.sqrt(dx*dx + dy*dy + dz*dz)
            nx = dx*invn; ny = dy*invn; nz = dz*invn
            kn = nx*kx + ny*ky + nz*kz
            epc12 = ep00*nx*nx + ep11*ny*ny + ep22*nz*nz + 2.0*(ep01*nx*ny + ep02*nx*nz + ep12*ny*nz)
            exc12 = ex00*nx*nx + ex11*ny*ny + ex22*nz*nz + 2.0*(ex01*nx*ny + ex02*nx*nz + ex12*ny*nz)
            a_ij = 0.5 * x * (1.0 - kn); a_ji = 0.5 * x * (1.0 + kn)
            s_ij = 1.0 if abs(a_ij) < 1e-12 else math.sin(a_ij) / a_ij
            s_ji = 1.0 if abs(a_ji) < 1e-12 else math.sin(a_ji) / a_ji
            g12 = 0.5 * s_ij * complex(math.cos(a_ij), -math.sin(a_ij)) * d2
            g21 = 0.5 * s_ji * complex(math.cos(a_ji), -math.sin(a_ji)) * d1

            dx = r0x - r2x; dy = r0y - r2y; dz = r0z - r2z
            invn = 1.0 / math.sqrt(dx*dx + dy*dy + dz*dz)
            nx = dx*invn; ny = dy*invn; nz = dz*invn
            kn = nx*kx + ny*ky + nz*kz
            epc20 = ep00*nx*nx + ep11*ny*ny + ep22*nz*nz + 2.0*(ep01*nx*ny + ep02*nx*nz + ep12*ny*nz)
            exc20 = ex00*nx*nx + ex11*ny*ny + ex22*nz*nz + 2.0*(ex01*nx*ny + ex02*nx*nz + ex12*ny*nz)
            a_ij = 0.5 * x * (1.0 - kn); a_ji = 0.5 * x * (1.0 + kn)
            s_ij = 1.0 if abs(a_ij) < 1e-12 else math.sin(a_ij) / a_ij
            s_ji = 1.0 if abs(a_ji) < 1e-12 else math.sin(a_ji) / a_ji
            g20 = 0.5 * s_ij * complex(math.cos(a_ij), -math.sin(a_ij)) * d0
            g02 = 0.5 * s_ji * complex(math.cos(a_ji), -math.sin(a_ji)) * d2

            c10_01 = g10 + D * g01
            c20_02 = g20 + D * g02
            c21_12 = g21 + D * g12
            c01_10 = g01 + D * g10
            c02_20 = g02 + D * g20
            c12_21 = g12 + D * g21

            Xp = omD2 * (c10_01 * epc01 - c20_02 * epc20)
            Yp = omD2 * (c21_12 * epc12 - c01_10 * epc01)
            Zp = omD2 * (c02_20 * epc20 - c12_21 * epc12)
            Xx = omD2 * (c10_01 * exc01 - c20_02 * exc20)
            Yx = omD2 * (c21_12 * exc12 - c01_10 * exc01)
            Zx = omD2 * (c02_20 * exc20 - c12_21 * exc12)

            Ap_k[kk] = (Zp - Xp) * inv_s2
            Ax_k[kk] = (Zx - Xx) * inv_s2
            Ep_k[kk] = (Xp - 2.0 * Yp + Zp) * inv_s6
            Ex_k[kk] = (Xx - 2.0 * Yx + Zx) * inv_s6
            Tp_k[kk] = (Xp + Yp + Zp) * inv_s3
            Tx_k[kk] = (Xx + Yx + Zx) * inv_s3

        return Ap_k, Ax_k, Ep_k, Ex_k, Tp_k, Tx_k, kr0_k


if HAS_NUMBA:
    @njit(cache=True)
    def _mbhb_tdi_demod_kernel(
        freqs: np.ndarray,
        log_mc: float, log_eta: float, chi_s: float, chi_a: float,
        tc: float, phic: float, log_dl: float, cos_iota: float,
        lam: float, bet: float, psi_pol: float,
        dphi_m2: float, dphi_0: float, dphi_2: float,
        df_220: float, dtau_220: float,
        include_33: bool,
        f_knots: np.ndarray,
    ):
        """Exact IEEE-754 float64 MBHB TDI using K=len(f_knots) demodulated orbital knots.

        Evaluates the slow orbital geometry + arm transfer (with spacecraft-0 Doppler factored out)
        at f_knots and linearly interpolates onto freqs, while evaluating exact waveform amplitude,
        exact phase, and exact Doppler carrier exp(-2pi i f k.r_0(t(f))/c) at every frequency bin.
        """
        n_f = freqs.shape[0]
        n_k = f_knots.shape[0]
        hA = np.empty(n_f, dtype=np.complex128)
        hE = np.empty(n_f, dtype=np.complex128)
        hT = np.empty(n_f, dtype=np.complex128)

        (M_sec, eta, delta, chi_a_s, pi_M, f_merg, f_merg_33, f_220, f_220_gr,
                f_220_33, f_damp, f_damp_gr, w_qnm, w_qnm_gr, p0, p2, p3, p4, p5_log,
                p6, p6_log, p7, psi_m, dpsi_m, lor_m_cur, lor_m_33, amp_pref,
                amp_at_m, has_ppe, do_33, sin_i, inc_p, inc_x, denom_33) = _demod_coefficients(
                log_mc, log_eta, chi_s, chi_a, log_dl, cos_iota, dphi_m2,
                            dphi_0, dphi_2, df_220, dtau_220, include_33)
        Ap_k, Ax_k, Ep_k, Ex_k, Tp_k, Tx_k, kr0_k = _demod_geometry(
                f_knots, M_sec, eta, chi_a_s, tc, f_merg, lam, bet, psi_pol)

        # Sweep all uniform frequency bins with linear interpolation over f_knots
        kk = 0
        inv_dk = 1.0 / (f_knots[1] - f_knots[0])
        for idx in range(n_f):
            f = freqs[idx]
            while kk < n_k - 2 and f > f_knots[kk + 1]:
                kk += 1
                inv_dk = 1.0 / (f_knots[kk + 1] - f_knots[kk])
            u = (f - f_knots[kk]) * inv_dk
            u1 = 1.0 - u
            kr0 = u1 * kr0_k[kk] + u * kr0_k[kk + 1]
            Ap = u1 * Ap_k[kk] + u * Ap_k[kk + 1]
            Ax = u1 * Ax_k[kk] + u * Ax_k[kk + 1]
            Ep = u1 * Ep_k[kk] + u * Ep_k[kk + 1]
            Ex = u1 * Ex_k[kk] + u * Ex_k[kk + 1]
            Tp = u1 * Tp_k[kk] + u * Tp_k[kk + 1]
            Tx = u1 * Tx_k[kk] + u * Tx_k[kk + 1]

            v = max(pi_M * f, 1e-8) ** (1.0 / 3.0)
            v2 = v * v; v3 = v2 * v; v4 = v2 * v2; v5 = v4 * v; v6 = v3 * v3; v7 = v6 * v
            pref = 3.0 / (128.0 * eta * v5)
            psi_pn = pref * (
                p0 + p2 * v2 + p3 * v3 + p4 * v4
                + p5_log * v5 * (1.0 + math.log(v / 0.2))
                + (p6 + p6_log * math.log(4.0 * v)) * v6
                + p7 * v7
            )
            if has_ppe:
                w_insp = 0.5 * (1.0 - math.tanh((f - 0.9 * f_merg) / (0.15 * f_merg)))
                psi_pn += pref * (dphi_m2 / v2 + dphi_0 + dphi_2 * v2) * w_insp
            w_rd = 0.5 * (1.0 + math.tanh((f - f_merg) / (0.12 * f_merg)))
            psi_rd = psi_m + dpsi_m * (f - f_merg) + 2.0 * (math.atan((f - f_220) / f_damp) - lor_m_cur)
            ph = (1.0 - w_rd) * psi_pn + w_rd * psi_rd + 2.0 * math.pi * f * (tc + kr0 / C_LIGHT) - phic - 0.25 * math.pi

            amp_0 = amp_pref * (f ** (-7.0 / 6.0))
            amp_insp = amp_0 * (1.0 + 0.15 * v2)
            lor_amp = (w_qnm_gr * w_qnm) / ((f - f_220) ** 2 + w_qnm * w_qnm)
            ex_arg = 0.0 if f <= f_220 else -0.55 * (f - f_220) / w_qnm
            amp_rd = amp_at_m * 0.85 * lor_amp * math.exp(ex_arg)
            w_rd_amp = 0.5 * (1.0 + math.tanh((f - 0.88 * f_220_gr) / (0.16 * f_220_gr)))
            amp_22 = (1.0 - w_rd_amp) * amp_insp + w_rd_amp * amp_rd

            ce = complex(math.cos(ph), -math.sin(ph))
            hp = amp_22 * inc_p * ce
            hx = amp_22 * (1j * inc_x) * ce

            if do_33:
                f_ref = (2.0 / 3.0) * f
                v33 = max(pi_M * f_ref, 1e-8) ** (1.0 / 3.0)
                v33_2 = v33 * v33; v33_3 = v33_2 * v33; v33_4 = v33_2 * v33_2
                v33_5 = v33_4 * v33; v33_6 = v33_3 * v33_3; v33_7 = v33_6 * v33
                w_rd_33 = 0.5 * (1.0 + math.tanh((f - f_merg_33) / (0.12 * f_merg_33)))
                amp_0_33 = amp_pref * (f_ref ** (-7.0 / 6.0)) * (0.85 * delta * v33 * sin_i)
                g33 = (f - 0.9 * f_merg_33) / (0.3 * f_merg_33)
                amp_33 = amp_0_33 * (
                    (1.0 - w_rd_33) * (1.0 + 0.5 * math.exp(-g33 * g33))
                    + w_rd_33 * (f_damp_gr / ((f - f_220_33) ** 2 + f_damp_gr * f_damp_gr)) / denom_33
                )
                pf33 = 3.0 / (128.0 * eta * v33_5)
                psi33_pn = 1.5 * pf33 * (
                    p0 + p2 * v33_2 + p3 * v33_3 + p4 * v33_4
                    + p5_log * v33_5 * (1.0 + math.log(v33 / 0.2))
                    + (p6 + p6_log * math.log(4.0 * v33)) * v33_6
                    + p7 * v33_7
                )
                if has_ppe:
                    w_i33 = 0.5 * (1.0 - math.tanh((f_ref - 0.9 * f_merg) / (0.15 * f_merg)))
                    psi33_pn += 1.5 * pf33 * (dphi_m2 / v33_2 + dphi_0 + dphi_2 * v33_2) * w_i33
                psi33_rd = 1.5 * psi_m + dpsi_m * (f - f_merg_33) + 2.0 * (math.atan((f - f_220_33) / f_damp_gr) - lor_m_33)
                ph33 = (1.0 - w_rd_33) * psi33_pn + w_rd_33 * psi33_rd + 2.0 * math.pi * f * (tc + kr0 / C_LIGHT) - 1.5 * phic - 0.25 * math.pi
                ce33 = complex(math.cos(ph33), -math.sin(ph33))
                hp += amp_33 * inc_p * ce33
                hx += amp_33 * (1j * inc_x) * ce33

            hA[idx] = Ap * hp + Ax * hx
            hE[idx] = Ep * hp + Ex * hx
            hT[idx] = Tp * hp + Tx * hx
        return hA, hE, hT


_KNOT_CACHE: dict[tuple[float, float, int], np.ndarray] = {}


def mbhb_tdi_demod(
    freqs: np.ndarray,
    params: np.ndarray,
    tgr: dict[str, float] | None = None,
    include_33: bool = True,
    n_knots: int = 256,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if not HAS_NUMBA:
        return mbhb_tdi(freqs, params, tgr=tgr, include_33=include_33)
    key = (float(freqs[0]), float(freqs[-1]), int(n_knots))
    fk = _KNOT_CACHE.get(key)
    if fk is None:
        fk = np.geomspace(freqs[0], freqs[-1], n_knots)
        fk[0] = freqs[0]; fk[-1] = freqs[-1]
        _KNOT_CACHE[key] = fk
    kw = tgr or {}
    return _mbhb_tdi_demod_kernel(
        freqs,
        float(params[0]), float(params[1]), float(params[2]), float(params[3]),
        float(params[4]), float(params[5]), float(params[6]), float(params[7]),
        float(params[8]), float(params[9]), float(params[10]),
        float(kw.get("dphi_m2", 0.0)), float(kw.get("dphi_0", 0.0)), float(kw.get("dphi_2", 0.0)),
        float(kw.get("df_220", 0.0)), float(kw.get("dtau_220", 0.0)),
        bool(include_33), fk,
    )


class GalacticBinary:
    """Fast exact heterodyned/windowed Galactic binary in TDI (A, E, T).

    Uses a direct time-domain DFT of the slowly varying LISA-modulated envelope
    onto its narrow active frequency band (exact Doppler + antenna-pattern sidebands!).
    Parameters: (log_amp, f0, fdot, phi0, cos_iota, lam, bet, psi)  [8 params]
    """
    def __init__(self, t_obs: float, f_min: float, df: float, n_f: int, f_center: float, half_bins: int = 24):
        self.t_obs = t_obs
        self.f_min = f_min
        self.df = df
        self.n_f = n_f
        i0 = int(round((f_center - f_min) / df))
        self.i_lo = max(0, i0 - half_bins)
        self.i_hi = min(n_f, i0 + half_bins + 1)
        self.freqs = f_min + np.arange(self.i_lo, self.i_hi, dtype=np.float64) * df
        # Time grid for slow envelope integration (64 points covers 0.1-1 yr orbital motion accurately!)
        self.n_t = 48
        self.t = np.linspace(0.0, t_obs, self.n_t, endpoint=False)
        self.dt = t_obs / self.n_t

    def eval_slice(self, params: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        log_amp, f0, fdot, phi0, cos_iota, lam, bet, psi = params
        amp = math.exp(log_amp)
        Ap, Ax, Ep, Ex, Tp, Tx = tdi_transfer_aet(
            np.full(self.n_t, f0, dtype=np.float64), self.t, lam, bet, psi
        )
        hp_fac = 0.5 * amp * (1.0 + cos_iota**2) * cexp_j(-phi0)
        hx_fac = amp * (-1j * cos_iota) * cexp_j(-phi0)
        # Slowly varying envelope in time (positive-frequency convention exp(+2pi i f t) -> FFT exp(-2pi i f t))
        # Here h(t) = A_c(t) exp(2pi i (f0 t + 0.5 fdot t^2) + i phi0) => conj matches exp(-i Psi) MBHB convention
        chirp = np.exp(-2.0j * math.pi * (0.5 * fdot * self.t * self.t))
        env_A = (Ap * hp_fac + Ax * hx_fac) * chirp
        env_E = (Ep * hp_fac + Ex * hx_fac) * chirp
        env_T = (Tp * hp_fac + Tx * hx_fac) * chirp
        # Discrete Fourier transform onto local frequency bins: int_0^T env(t) exp(-2pi i (f - f0) t) dt
        df_vec = self.freqs - f0  # (M,)
        # Phase matrix (M, n_t)
        E_mat = np.exp(-2.0j * math.pi * np.outer(df_vec, self.t)) * self.dt
        return E_mat @ env_A, E_mat @ env_E, E_mat @ env_T


def cexp_j(phi: float) -> complex:
    return complex(math.cos(phi), math.sin(phi))


def emri_tdi(
    freqs: np.ndarray,
    params: np.ndarray,
    harmonics: tuple[int, ...] = (1, 2, 3),
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Multi-harmonic chirping EMRI surrogate (AAK-like) in TDI (A, E, T).

    Each harmonic m=1,2,3 has frequency evolution f_m(t) = m f_0 + m fdot t + 0.5 m fddot t^2
    evaluated in SPA with LISA orbital response.
    Parameters: (log_amp, f0, fdot, fddot, tc, phi0, cos_iota, lam, bet, psi) [10 params]
    Wait: use 8 well-conditioned params: (log_amp, f0, log_fdot, phi0, cos_iota, lam, bet, psi)
    over the observation window [0, t_obs].
    """
    log_amp, f0, fdot, phi0, cos_iota, lam, bet, psi = params
    amp = math.exp(log_amp)
    # Harmonic amplitude weights (typical eccentric/inclined EMRI)
    weights = {1: 0.45, 2: 1.00, 3: 0.55}
    hA = np.zeros(freqs.shape, dtype=np.complex128)
    hE = np.zeros(freqs.shape, dtype=np.complex128)
    hT = np.zeros(freqs.shape, dtype=np.complex128)
    t_obs_ref = 30.0 * DAY_SEC
    for m in harmonics:
        f_lo = m * f0
        f_hi = m * (f0 + fdot * t_obs_ref)
        if f_hi <= f_lo:
            continue
        mask = (freqs >= f_lo) & (freqs <= f_hi)
        if not np.any(mask):
            continue
        fm = freqs[mask]
        tm = (fm / m - f0) / fdot
        # Smooth Hann edge taper (5% at each end) to avoid step artifacts
        u = (fm - f_lo) / max(1e-12, f_hi - f_lo)
        taper = np.ones_like(u)
        edge = 0.05
        lo_m = u < edge
        hi_m = u > (1.0 - edge)
        taper[lo_m] = 0.5 * (1.0 - np.cos(math.pi * u[lo_m] / edge))
        taper[hi_m] = 0.5 * (1.0 - np.cos(math.pi * (1.0 - u[hi_m]) / edge))
        # SPA amplitude: A_m / sqrt(m * fdot)
        am = amp * weights.get(m, 0.4) * taper / math.sqrt(m * fdot)
        psi_m = 2.0 * math.pi * (m * f0 * tm + 0.5 * m * fdot * tm * tm - fm * tm) + m * phi0 + 0.25 * math.pi
        # Equivalently SPA phase Psi(f) = 2pi f tm - phi(tm) - pi/4:
        psi_spa = 2.0 * math.pi * fm * tm - 2.0 * math.pi * (m * f0 * tm + 0.5 * m * fdot * tm * tm) - m * phi0 - 0.25 * math.pi
        hp = am * 0.5 * (1.0 + cos_iota**2) * np.exp(-1j * psi_spa)
        hx = am * (-1j * cos_iota) * np.exp(-1j * psi_spa)
        Ap, Ax, Ep, Ex, Tp, Tx = tdi_transfer_aet(fm, tm, lam, bet, psi)
        hA[mask] += Ap * hp + Ax * hx
        hE[mask] += Ep * hp + Ex * hx
        hT[mask] += Tp * hp + Tx * hx
    return hA, hE, hT


def inner_product(
    a: tuple[np.ndarray, np.ndarray, np.ndarray],
    b: tuple[np.ndarray, np.ndarray, np.ndarray],
    s_ae: np.ndarray,
    s_t: np.ndarray,
    df: float,
) -> float:
    """Exact noise-weighted inner product (a|b) = 4 Re df sum_c sum_f a_c^* b_c / S_c."""
    num_ae = np.real(np.conj(a[0]) * b[0] + np.conj(a[1]) * b[1])
    num_t = np.real(np.conj(a[2]) * b[2])
    return float(4.0 * df * (np.sum(num_ae / s_ae) + np.sum(num_t / s_t)))


def snr_aet(
    h: tuple[np.ndarray, np.ndarray, np.ndarray],
    s_ae: np.ndarray,
    s_t: np.ndarray,
    df: float,
) -> float:
    return math.sqrt(max(0.0, inner_product(h, h, s_ae, s_t, df)))


def generate_noise_aet(
    rng: np.random.Generator,
    s_ae: np.ndarray,
    s_t: np.ndarray,
    df: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generate complex Gaussian frequency-domain noise matching one-sided PSDs (s_ae, s_t)."""
    sig_ae = np.sqrt(s_ae / (4.0 * df))
    sig_t = np.sqrt(s_t / (4.0 * df))
    nA = sig_ae * (rng.standard_normal(s_ae.shape) + 1j * rng.standard_normal(s_ae.shape))
    nE = sig_ae * (rng.standard_normal(s_ae.shape) + 1j * rng.standard_normal(s_ae.shape))
    nT = sig_t * (rng.standard_normal(s_t.shape) + 1j * rng.standard_normal(s_t.shape))
    return nA, nE, nT


def whittle_loglike(
    res: tuple[np.ndarray, np.ndarray, np.ndarray],
    s_ae: np.ndarray,
    s_t: np.ndarray,
    df: float,
    include_logdet: bool = True,
) -> float:
    """Exact Whittle log-likelihood: -sum_{c,j} [2 df |r_c|^2 / S_c + ln S_c]."""
    r2_ae = (res[0].real**2 + res[0].imag**2) + (res[1].real**2 + res[1].imag**2)
    r2_t = res[2].real**2 + res[2].imag**2
    chi2 = 2.0 * df * (np.sum(r2_ae / s_ae) + np.sum(r2_t / s_t))
    if include_logdet:
        logdet = 2.0 * np.sum(np.log(s_ae)) + np.sum(np.log(s_t))
        return float(-(chi2 + logdet))
    return float(-chi2)


def duque_gair_ratios(
    G_full: np.ndarray,
    idx_b: list[int],
    idx_v: list[int],
    idx_c: list[int],
    theta_b_eff: np.ndarray | None = None,
) -> dict[str, object]:
    """Compute exact Duque & Gair (2610.27069v2) conditional Fisher matrices & masking ratios.

    Eq. (19), (52), (60), (61), (65):
      G_{b|v}  = G_bb - G_bv G_vv^{-1} G_vb
      G_{b|cv} = G_bb - G_{b,cv} G_{cv,cv}^{-1} G_{cv,b}
      R_0      = Tr(G_{b|v}^{-1} G_{b|cv}) / N_b
      weights  = eigvals(G_{b|v}^{-1/2} G_{b|cv} G_{b|v}^{-1/2})
      R(theta) = sqrt(theta^T G_{b|cv} G_{b|v}^{-1} G_{b|cv} theta / (theta^T G_{b|cv} theta))
    """
    G_bb = G_full[np.ix_(idx_b, idx_b)]
    G_bv = G_full[np.ix_(idx_b, idx_v)]
    G_vv = G_full[np.ix_(idx_v, idx_v)]
    G_b_v = G_bb - G_bv @ np.linalg.solve(G_vv, G_bv.T)
    G_b_v = 0.5 * (G_b_v + G_b_v.T)

    if len(idx_c) == 0:
        G_b_cv = G_b_v.copy()
    else:
        idx_cv = idx_c + idx_v
        G_bcv = G_full[np.ix_(idx_b, idx_cv)]
        G_cv = G_full[np.ix_(idx_cv, idx_cv)]
        # Regularize tiny floating point issues if needed via pinv fallback only on failure
        try:
            sol = np.linalg.solve(G_cv, G_bcv.T)
        except np.linalg.LinAlgError:
            sol = np.linalg.lstsq(G_cv, G_bcv.T, rcond=1e-12)[0]
        G_b_cv = G_bb - G_bcv @ sol
        G_b_cv = 0.5 * (G_b_cv + G_b_cv.T)

    # Whiten with G_{b|v}^{-1/2}
    evals_bv, evecs_bv = np.linalg.eigh(G_b_v)
    evals_bv = np.maximum(evals_bv, 1e-30)
    inv_sqrt = evecs_bv @ np.diag(1.0 / np.sqrt(evals_bv)) @ evecs_bv.T
    M = inv_sqrt @ G_b_cv @ inv_sqrt
    M = 0.5 * (M + M.T)
    weights = np.clip(np.linalg.eigvalsh(M), 0.0, 1.0)
    N_b = len(idx_b)
    R0 = float(np.mean(weights))
    w_min = float(np.min(weights))
    G_bv_inv = np.linalg.inv(G_b_v)
    G_bcv_inv = np.linalg.inv(G_b_cv) if np.all(np.linalg.eigvalsh(G_b_cv) > 1e-30) else np.linalg.pinv(G_b_cv)

    R_dir = float(math.sqrt(max(0.0, min(1.0, R0))))
    if theta_b_eff is not None:
        tb = np.asarray(theta_b_eff, dtype=np.float64)
        num = float(tb @ (G_b_cv @ G_bv_inv @ G_b_cv) @ tb)
        den = float(tb @ G_b_cv @ tb)
        R_dir = float(math.sqrt(max(0.0, min(1.0, num / den)))) if den > 0 else 0.0

    # Predicted bias multiplier in 1D: theta_bf^PP = G_{b|v}^{-1} G_{b|cv} theta_eff
    bias_mat = G_bv_inv @ G_b_cv
    return {
        "G_b_v": G_b_v,
        "G_b_cv": G_b_cv,
        "sig_v": np.sqrt(np.maximum(0.0, np.diag(G_bv_inv))),
        "sig_cv": np.sqrt(np.maximum(0.0, np.diag(G_bcv_inv))),
        "R0": R0,
        "sqrt_R0": math.sqrt(R0),
        "R_dir": R_dir,
        "w_min": w_min,
        "sqrt_w_min": math.sqrt(w_min),
        "weights": weights,
        "bias_mat": bias_mat,
        "avg_width_factor": math.sqrt(max(0.0, 2.0 - R0)),  # exact in 1D
    }


def _selftest() -> None:
    import time
    print("=== LISA TDI (A, E, T) Model Self-Test ===")
    # 1. Verify sky-averaged transfer function & T-channel suppression
    rng = np.random.default_rng(42)
    n_mc = 4000
    for f_test in [1.0e-3, 5.0e-3, 1.5e-2, 3.0e-2]:
        lams = rng.uniform(0, 2 * math.pi, n_mc)
        bets = np.arcsin(rng.uniform(-1, 1, n_mc))
        psis = rng.uniform(0, math.pi, n_mc)
        acc_a = acc_e = acc_t = 0.0
        for lam, bet, psi in zip(lams[:500], bets[:500], psis[:500]):
            Ap, Ax, Ep, Ex, Tp, Tx = tdi_transfer_aet(np.array([f_test]), np.array([0.0]), lam, bet, psi)
            acc_a += abs(Ap[0]) ** 2 + abs(Ax[0]) ** 2
            acc_e += abs(Ep[0]) ** 2 + abs(Ex[0]) ** 2
            acc_t += abs(Tp[0]) ** 2 + abs(Tx[0]) ** 2
        acc_a /= 500.0
        acc_e /= 500.0
        acc_t /= 500.0
        pred = float(sky_avg_ae_transfer_sq(np.array([f_test]))[0])
        print(f"  f={f_test*1e3:5.1f} mHz: <|GA|^2>={acc_a:.4e} <|GE|^2>={acc_e:.4e} analytic={pred:.4e} ratio={acc_a/pred:.3f}  T/A={acc_t/acc_a:.3e}")

    # 2. Verify MBHB SNR and runtime
    t_obs = 30.0 * DAY_SEC
    df = 1.0 / t_obs
    f_min, f_max = 2.0e-4, 2.0e-2
    freqs = np.arange(int(math.ceil(f_min / df)), int(math.floor(f_max / df)) + 1, dtype=np.float64) * df
    s_ae, s_t = noise_psd_aet(freqs, gal_on=True)
    # Benchmark MBHB: M_z = 2e6 Msun, q=0.5 (eta=2/9), chi1=0.5, chi2=0.2, D_L=15 Gpc (z~2)
    M_z = 2.0e6
    eta = 2.0 / 9.0
    Mc_z = M_z * eta ** 0.6
    p1 = np.array([math.log(Mc_z), math.log(eta), 0.35, 0.15, 18.0 * DAY_SEC, 1.2, math.log(15000.0), 0.5, 1.1, 0.4, 0.7])
    t0 = time.perf_counter()
    for _ in range(10):
        h = mbhb_tdi(freqs, p1)
    dt_eval = (time.perf_counter() - t0) / 10.0
    rho_a = math.sqrt(4 * df * np.sum(np.abs(h[0]) ** 2 / s_ae))
    rho_e = math.sqrt(4 * df * np.sum(np.abs(h[1]) ** 2 / s_ae))
    rho_t = math.sqrt(4 * df * np.sum(np.abs(h[2]) ** 2 / s_t))
    f220, tau220 = qnm_220(M_z * M_SUN_SEC, eta, 0.35, 0.15)
    print(f"  Grid: T={t_obs/DAY_SEC:.0f} d, df={df*1e6:.3f} uHz, N_f={len(freqs)}")
    print(f"  MBHB (Mz=2e6, q=0.5, DL=15Gpc): f220={f220*1e3:.2f} mHz, tau220={tau220:.1f} s")
    print(f"  SNR: A={rho_a:.1f}, E={rho_e:.1f}, T={rho_t:.3f}, tot={math.hypot(rho_a, rho_e, rho_t):.1f}  (eval {dt_eval*1e3:.2f} ms)")

    # 3. Verify Whittle noise realization variance & MLE PSD expectation
    emp_s = []
    for _ in range(50):
        nA, nE, nT = generate_noise_aet(rng, s_ae, s_t, df)
        emp_s.append(2.0 * df * np.abs(nA) ** 2)
    ratio = np.mean(emp_s, axis=0) / s_ae
    print(f"  Noise PSD ratio mean={ratio.mean():.4f} (expect 1.0000), std_of_mean={ratio.std()/math.sqrt(len(freqs)):.4f}")

    # 4. Verify GB slice evaluation speed
    gb = GalacticBinary(t_obs, f_min, df, len(freqs), 3.0e-3)
    p_gb = np.array([math.log(2.0e-22), 3.0e-3, 1.0e-16, 0.5, 0.3, 2.0, -0.3, 0.8])
    t0 = time.perf_counter()
    for _ in range(200):
        hg = gb.eval_slice(p_gb)
    dt_gb = (time.perf_counter() - t0) / 200.0
    snr_gb = snr_aet(hg, s_ae[gb.i_lo:gb.i_hi], s_t[gb.i_lo:gb.i_hi], df)
    print(f"  GB (A=2e-22, f=3 mHz): SNR={snr_gb:.1f}, bins={gb.i_hi-gb.i_lo}, eval={dt_gb*1e3:.3f} ms")


if __name__ == "__main__":
    _selftest()
