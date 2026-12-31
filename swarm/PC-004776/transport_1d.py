#!/usr/bin/env python3
"""
Controlled 1D spherically symmetric stationary multi-group neutrino transport
for assessing the impact of self-consistent Skyrme HF+RPA opacities on
neutrinosphere radii, emergent spectra, and gain-region shock heating (PC-004776).

IMPORTANT SCOPE NOTE:
  This is a *fixed-background* 1D steady-state Boltzmann transport calculation
  (NOT a full 3D general-relativistic neutrino-radiation-MHD supernova simulation).
  It isolates the direct response of decoupling radii, emergent luminosities,
  mean/RMS energies, and net gain-region heating power to nuclear microphysics
  (EOS family, HF vs Landau vs full RPA, spin-Landau G0/G0', spin-gradient/tensor,
  and exact weak magnetism) on three explicitly parameterized proto-neutron-star
  profiles (A: t_pb ~ 200 ms, B: t_pb ~ 400 ms, C: compact late-time PNS surface).

Transport method:
  Stationary spherically symmetric isoenergetic Boltzmann equation solved along
  tangent rays using Numba-compiled piecewise-parabolic short characteristics
  (Olson & Kunasz 1987) with logarithmic-mean optical depth, exact piecewise-linear
  angular moment weights (J, H, K), and Krylov GMRES iteration (rtol = 1e-11)
  for each flavor (nu_e, nubar_e, nu_x) and each Gauss-Legendre energy bin E_g:
      mu dI/dr + ((1 - mu^2)/r) dI/dmu = j(r, E) - kappa_a^*(r, E) I
                                         + kappa_s^{tr}(r, E) (J(r, E) - I)
  where I(r, mu, E) is the dimensionless occupation-number intensity
  (J = 0.5 int_{-1}^1 I dmu, H = 0.5 int_{-1}^1 mu I dmu, K = 0.5 int_{-1}^1 mu^2 I dmu),
  j = kappa_a^* * f_eq(r, E), and kappa_tot = kappa_a^* + kappa_s^{tr}.
  - Preserves BOTH the exact optically thick asymptotic diffusion limit
    J -> S + (1/3) d^2 S / dtau^2, H = -(1 / (3 kappa_tot)) dJ/dr at arbitrary
    cell optical depth dtau (eliminating the O(dtau) diffusion error of linear
    short characteristics in high-albedo nu_x layers) AND exact exponential
    attenuation at semi-transparent boundaries and free-streaming radii.
  - Exact piecewise-linear angular moment weights guarantee K/J = 1/3 identically
    in the isotropic limit.
  - GMRES linear solve eliminates O(N_r^2) diagonal-ALI stagnation for high-albedo nu_x.

Gain-region heating definition:
  Primary metric (Q_gain_51, eta_heat, R_g_km): integral of 4 pi r^2 Q_vol(r)
  over the self-consistent contiguous post-shock gain region [R_g, R_s], where
  R_g is the outermost cooling-to-heating zero-crossing (Q_vol <= 0 to Q_vol > 0)
  below R_s (and Q_gain = 0 if Q_vol(R_s) <= 0, as on pure-cooling Profile C).
  Secondary diagnostics: Q_gain_refR_51 integrates over the fixed reference
  heating window [R_g_ref, R_s] anchored at the baseline Sky3s_RPA_WM gain radius
  (isolating rate shifts at fixed volume without cooling-layer cancellation);
  Q_gain_nom_51 reports the integral over the nominal analytic window [R_g_nom, R_s].

Saves compact JSON to data/transport_1d.json.
"""

from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import pathlib
import sys
import time
import warnings
import numpy as np
from numba import njit
from scipy.sparse.linalg import LinearOperator, gmres

import skyrme_eos as eos
import skyrme_rpa as rpa
import fast_rpa as frpa

OUT_DIR = pathlib.Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SOLVER_VERSION = "parabolic_sc_gmres_dm_v3"

# Unit conversion factors
MEV_TO_ERG = 1.602176634e-6
C_LIGHT_CMS = 2.99792458e10
HC_MEV_CM = eos.HBARC * 1e-13
H_PLANCK_C_CM = 2.0 * math.pi * HC_MEV_CM
FLUX_PREF = C_LIGHT_CMS * (4.0 * math.pi / (H_PLANCK_C_CM ** 3)) * MEV_TO_ERG


# Exact relativistic tree-level free-nucleon CC cross-section ratio (sigma_rel / sigma_0)
# including nucleon recoil, weak magnetism, m_n - m_p = DELTA_M_NP, and m_e (Vogel & Beacom 1999; Horowitz 2002).
_REL_CC_CACHE: dict[tuple[float, bool], float] = {}


def rel_cc_recoil_wm_factor(E_nu: float, is_nubar: bool = False) -> float:
    """Return exact relativistic tree-level sigma_CC(E_nu) / sigma_0(E_nu) on a free nucleon at rest,
    including exact nucleon recoil, weak magnetism (g_V=1, g_A=1.23, g_M=3.706), m_n-m_p, and m_e."""
    key = (round(float(E_nu), 10), bool(is_nubar))
    if key in _REL_CC_CACHE:
        return _REL_CC_CACHE[key]
    M = eos.M_N_AVG
    dm = eos.DELTA_M_NP
    m_e = eos.M_E
    gV, gA, gM = eos.G_V, eos.G_A, eos.G_M
    M1 = M + 0.5 * dm if not is_nubar else M - 0.5 * dm
    M2 = M - 0.5 * dm if not is_nubar else M + 0.5 * dm
    E_l0 = E_nu + (dm if not is_nubar else -dm)
    if E_l0 <= m_e:
        _REL_CC_CACHE[key] = 0.0
        return 0.0
    s = M1 * M1 + 2.0 * M1 * E_nu
    sqrt_s = math.sqrt(s)
    if sqrt_s <= M2 + m_e:
        _REL_CC_CACHE[key] = 0.0
        return 0.0
    E_nu_cm = (s - M1 * M1) / (2.0 * sqrt_s)
    E_l_cm = (s + m_e * m_e - M2 * M2) / (2.0 * sqrt_s)
    p_l_cm = math.sqrt(max(E_l_cm * E_l_cm - m_e * m_e, 0.0))

    g0 = np.diag([1.0, 1.0, -1.0, -1.0]).astype(np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    Z2 = np.zeros((2, 2), dtype=np.complex128)
    g1 = np.block([[Z2, sx], [-sx, Z2]])
    g2 = np.block([[Z2, sy], [-sy, Z2]])
    g3 = np.block([[Z2, sz], [-sz, Z2]])
    g5 = 1j * g0 @ g1 @ g2 @ g3
    gam = (g0, g1, g2, g3)
    eta_m = (1.0, -1.0, -1.0, -1.0)
    I4 = np.eye(4, dtype=np.complex128)
    P_L = I4 - g5

    def slash(p: np.ndarray) -> np.ndarray:
        return p[0] * g0 - p[1] * g1 - p[2] * g2 - p[3] * g3

    xg, wg = np.polynomial.legendre.leggauss(16)
    sig_tot = 0.0
    for c_cm, w_cm in zip(xg, wg):
        s_cm = math.sqrt(max(1.0 - c_cm * c_cm, 0.0))
        k1 = np.array([E_nu_cm, 0.0, 0.0, E_nu_cm])
        p1 = np.array([sqrt_s - E_nu_cm, 0.0, 0.0, -E_nu_cm])
        k2 = np.array([E_l_cm, p_l_cm * s_cm, 0.0, p_l_cm * c_cm])
        p2 = np.array([sqrt_s - E_l_cm, -p_l_cm * s_cm, 0.0, -p_l_cm * c_cm])
        sl_q = slash(p2 - p1)
        sl_k1, sl_k2 = slash(k1), slash(k2)
        sl_p1, sl_p2 = slash(p1), slash(p2)
        G_list = []
        Gbar_list = []
        for mu in range(4):
            G_mu = gV * gam[mu] - gA * (gam[mu] @ g5) - (gM / (4.0 * M)) * (gam[mu] @ sl_q - sl_q @ gam[mu])
            G_list.append(G_mu)
            Gbar_list.append(g0 @ G_mu.conj().T @ g0)
        amp2 = 0.0
        for mu in range(4):
            for nu in range(4):
                H_mn = np.trace((sl_p2 + M2 * I4) @ G_list[mu] @ (sl_p1 + M1 * I4) @ Gbar_list[nu])
                if not is_nubar:
                    L_mn = np.trace((sl_k2 + m_e * I4) @ gam[mu] @ P_L @ sl_k1 @ gam[nu] @ P_L)
                else:
                    L_mn = np.trace(sl_k1 @ gam[mu] @ P_L @ (sl_k2 - m_e * I4) @ gam[nu] @ P_L)
                amp2 += eta_m[mu] * eta_m[nu] * (H_mn * L_mn).real
        sig_tot += (1.0 / (32.0 * math.pi * s)) * (p_l_cm / E_nu_cm) * (0.25 * amp2) * float(w_cm)
    p_l0 = math.sqrt(E_l0 * E_l0 - m_e * m_e)
    sig0 = (p_l0 * E_l0 / math.pi) * (gV * gV + 3.0 * gA * gA)
    ratio = float(sig_tot / sig0)
    _REL_CC_CACHE[key] = ratio
    return ratio


# ---------------------------------------------------------------------------
# Parametric post-bounce stalled-shock CCSN radial profiles (explicit analytic formulas)
# ---------------------------------------------------------------------------
def build_profile(name: str = "A", n_r: int = 144) -> dict[str, np.ndarray]:
    """
    Build radial grid r [cm] from r_min (deep optically thick PNS core)
    to r_max = R_shock with smooth analytic rho(r), T(r), Y_e(r).
    Grid is concentrated near the PNS surface / decoupling zone.
    """
    if name == "A":
        # t_pb ~ 200 ms stalled shock (R_s = 150 km; nominal R_g_nom = 75 km)
        r_min_km, r_max_km = 12.0, 150.0
        rho_core = 2.6e14
        R_edge, w_edge = 19.0, 2.2
        rho_atm0, r_atm_ref, H_atm = 5.0e12, 27.0, 3.8
        rho_g0, r_g_ref, p_g = 9.0e9, 75.0, 2.8
        T_base, T_peak, r_peak, w_peak = 0.72, 21.0, 18.0, 6.2
        T_atm0, p_T = 5.4, 1.05
        ye_core, ye_min, ye_out = 0.25, 0.11, 0.48
        R_ye_rise = 64.0
        R_g_km = 75.0
    elif name == "B":
        # t_pb ~ 400 ms hotter/denser contracting PNS (R_s = 130 km; nominal R_g_nom = 60 km)
        r_min_km, r_max_km = 12.0, 130.0
        rho_core = 3.8e14
        R_edge, w_edge = 17.5, 2.1
        rho_atm0, r_atm_ref, H_atm = 5.5e12, 25.0, 3.4
        rho_g0, r_g_ref, p_g = 1.2e10, 60.0, 2.9
        T_base, T_peak, r_peak, w_peak = 0.68, 27.0, 16.5, 5.5
        T_atm0, p_T = 6.2, 1.08
        ye_core, ye_min, ye_out = 0.21, 0.09, 0.48
        R_ye_rise = 56.0
        R_g_km = 60.0
    elif name == "C":
        # Late-time compact PNS cooling surface (t_pb ~ 1-2 s, R_s = 28 km):
        # neutrinospheres sit directly in dense uniform matter (rho ~ 1e12 - 3e13 g cm^-3)
        r_min_km, r_max_km = 10.0, 28.0
        rho_core = 4.2e14
        R_edge, w_edge = 15.0, 1.8
        rho_atm0, r_atm_ref, H_atm = 2.0e13, 18.5, 1.6
        rho_g0, r_g_ref, p_g = 2.0e11, 25.0, 3.0
        T_base, T_peak, r_peak, w_peak = 2.5, 32.0, 14.0, 4.0
        T_atm0, p_T = 8.0, 0.85
        ye_core, ye_min, ye_out = 0.16, 0.06, 0.10
        R_ye_rise = 99.0
        R_g_km = 24.0
    else:
        raise ValueError(name)

    u = np.linspace(0.0, 1.0, n_r)
    r_km = r_min_km + (r_max_km - r_min_km) * (u ** 1.65)
    r_cm = r_km * 1e5

    rho_c = rho_core / (1.0 + np.exp((r_km - R_edge) / w_edge))
    rho_a = rho_atm0 * np.exp(-(r_km - r_atm_ref) / H_atm) / (1.0 + np.exp((22.0 - r_km) / 2.2))
    rho_g = rho_g0 * ((r_g_ref / r_km) ** p_g) / (1.0 + np.exp((28.0 - r_km) / 4.0))
    rho = rho_c + rho_a + rho_g
    n_b = rho / eos.RHO_CONV_GCM3  # fm^-3

    T_pns = T_peak * np.exp(-0.5 * ((r_km - r_peak) / w_peak) ** 2)
    r_T_ref = 22.0 if name == "C" else 38.0
    T_a = T_atm0 * ((r_T_ref / r_km) ** p_T) / (1.0 + np.exp(((15.0 if name == "C" else 23.0) - r_km) / 3.2))
    T = np.maximum(T_pns + T_a, T_base)

    ye_dip = ye_min + (ye_core - ye_min) / (1.0 + np.exp((r_km - 21.0) / 3.0))
    ye_rise = (ye_out - ye_min) / (1.0 + np.exp(-(r_km - R_ye_rise) / 9.0))
    Ye = np.clip(ye_dip + ye_rise, 0.05, 0.49)

    return {
        "name": name,
        "r_km": r_km,
        "r_cm": r_cm,
        "rho_gcm3": rho,
        "n_b_fm3": n_b,
        "T_MeV": T,
        "Ye": Ye,
        "R_g_km": R_g_km,
        "R_s_km": r_max_km,
    }


# ---------------------------------------------------------------------------
# 1D spherical stationary tangent-ray Boltzmann solver:
# Piecewise-parabolic short characteristics + exact angular moment weights + GMRES
# ---------------------------------------------------------------------------
def _build_ray_geometry(r: np.ndarray, n_core_rays: int = 12) -> dict:
    """Precompute tangent-ray path lengths and exact piecewise-linear angular moment weights."""
    N = len(r)
    x_c, _ = np.polynomial.legendre.leggauss(n_core_rays)
    mu0_c = 0.5 * (x_c + 1.0)
    p_core = r[0] * np.sqrt(np.maximum(0.0, 1.0 - mu0_c * mu0_c))
    p_all = np.concatenate([p_core[::-1], r[:-1]])
    n_rays = len(p_all)
    start_idx = np.zeros(n_rays, dtype=np.int64)
    ds_list = []
    for ir, p in enumerate(p_all):
        i0 = 0 if ir < n_core_rays else (ir - n_core_rays)
        start_idx[ir] = i0
        rr = r[i0:]
        ss = np.sqrt(np.maximum(rr * rr - p * p, 0.0))
        ds_list.append(np.diff(ss))

    ds_flat = np.concatenate(ds_list).astype(np.float64)
    ds_off = np.zeros(n_rays + 1, dtype=np.int64)
    for ir, d in enumerate(ds_list):
        ds_off[ir + 1] = ds_off[ir] + len(d)

    sh_irs, sh_wJ, sh_wH, sh_wK = [], [], [], []
    sh_off = [0]
    w_off = [0]
    has_lo = []
    has_hi = []
    for i in range(N):
        n_rays_i = n_core_rays + min(i + 1, N - 1)
        irs = np.arange(n_rays_i, dtype=np.int64)
        mus = np.sqrt(np.maximum(1.0 - (p_all[:n_rays_i] / r[i]) ** 2, 0.0))
        order = np.argsort(mus)
        mus = mus[order]
        irs_s = irs[order]
        hlo = bool(mus[0] > 0.0)
        hhi = bool(mus[-1] < 1.0)
        mus_ext = mus
        if hlo:
            mus_ext = np.concatenate([[0.0], mus_ext])
        if hhi:
            mus_ext = np.concatenate([mus_ext, [1.0]])
        a = mus_ext[:-1]
        b = mus_ext[1:]
        dm = b - a
        # Exact moment integrals of piecewise-linear u(mu), v(mu) on [a, b]:
        #   int_a^b f(mu) dmu = 0.5*dm*(f_a + f_b)
        #   int_a^b mu f(mu) dmu = (dm/6)*[(2a+b) f_a + (a+2b) f_b]
        #   int_a^b mu^2 f(mu) dmu = (dm/12)*[(3a^2+2ab+b^2) f_a + (a^2+2ab+3b^2) f_b]
        wJ = np.zeros_like(mus_ext)
        wH = np.zeros_like(mus_ext)
        wK = np.zeros_like(mus_ext)
        wJ[:-1] += 0.5 * dm
        wJ[1:] += 0.5 * dm
        wH[:-1] += (dm / 6.0) * (2.0 * a + b)
        wH[1:] += (dm / 6.0) * (a + 2.0 * b)
        wK[:-1] += (dm / 12.0) * (3.0 * a * a + 2.0 * a * b + b * b)
        wK[1:] += (dm / 12.0) * (a * a + 2.0 * a * b + 3.0 * b * b)
        sh_irs.append(irs_s)
        sh_wJ.append(wJ)
        sh_wH.append(wH)
        sh_wK.append(wK)
        sh_off.append(sh_off[-1] + len(irs_s))
        w_off.append(w_off[-1] + len(wJ))
        has_lo.append(1 if hlo else 0)
        has_hi.append(1 if hhi else 0)

    packed = (
        int(n_core_rays),
        start_idx,
        ds_flat,
        ds_off,
        np.concatenate(sh_irs),
        np.concatenate(sh_wJ),
        np.concatenate(sh_wH),
        np.concatenate(sh_wK),
        np.array(sh_off, dtype=np.int64),
        np.array(w_off, dtype=np.int64),
        np.array(has_lo, dtype=np.int64),
        np.array(has_hi, dtype=np.int64),
    )
    return {"N": N, "n_core": n_core_rays, "packed": packed}


@njit(cache=True)
def _sc_moments(dt: float) -> tuple[float, float, float, float]:
    """Exact moments w_k = int_0^dt x^k exp(-x) dx for k = 0, 1, 2."""
    if dt < 1e-4:
        dt2 = dt * dt
        dt3 = dt2 * dt
        dt4 = dt2 * dt2
        e = 1.0 - dt + 0.5 * dt2 - dt3 / 6.0 + dt4 / 24.0
        w0 = dt * (1.0 - 0.5 * dt + dt2 / 6.0 - dt3 / 24.0)
        w1 = dt2 * (0.5 - dt / 3.0 + dt2 / 8.0 - dt3 / 30.0)
        w2 = dt3 * (1.0 / 3.0 - 0.25 * dt + dt2 / 10.0 - dt3 / 36.0)
        return e, w0, w1, w2
    if dt > 500.0:
        return 0.0, 1.0, 1.0, 2.0
    e = math.exp(-dt)
    w0 = 1.0 - e
    w1 = w0 - dt * e
    w2 = 2.0 * w1 - dt * dt * e
    return e, w0, w1, w2


@njit(cache=True)
def _parabolic_weights(dt_prev: float, dt_next: float) -> tuple[float, float, float, float]:
    """Olson & Kunasz (1987) quadratic short-characteristics weights across [-dt_prev, 0]
    using upstream (-dt_prev), current (0), and downstream (+dt_next) nodes."""
    e, w0, w1, w2 = _sc_moments(dt_prev)
    s = dt_prev + dt_next
    a_prev = (w2 + dt_next * w1) / (dt_prev * s)
    a_next = (w2 - dt_prev * w1) / (dt_next * s)
    a_0 = w0 - a_prev - a_next
    return e, a_prev, a_0, a_next


@njit(cache=True)
def _parabolic_weights_end(dt_prev: float, dt_prev2: float) -> tuple[float, float, float, float]:
    """Boundary-segment quadratic weights using two upstream points (prev2, prev, curr)."""
    e, w0, w1, w2 = _sc_moments(dt_prev)
    x2 = dt_prev + dt_prev2
    a_prev = (x2 * w1 - w2) / (dt_prev * dt_prev2)
    a_prev2 = (w2 - dt_prev * w1) / (x2 * dt_prev2)
    a_0 = w0 - a_prev - a_prev2
    return e, a_prev2, a_prev, a_0


@njit(cache=True)
def _sweep_parabolic_jit(
    N: int,
    n_core: int,
    start_idx: np.ndarray,
    ds_flat: np.ndarray,
    ds_off: np.ndarray,
    sh_irs: np.ndarray,
    sh_wJ: np.ndarray,
    sh_wH: np.ndarray,
    sh_wK: np.ndarray,
    sh_off: np.ndarray,
    w_off: np.ndarray,
    sh_has_lo: np.ndarray,
    sh_has_hi: np.ndarray,
    kappa_tot: np.ndarray,
    source_tot: np.ndarray,
    I_core: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n_rays = start_idx.shape[0]
    S = np.empty(N, dtype=np.float64)
    for i in range(N):
        kt = kappa_tot[i] if kappa_tot[i] > 1e-300 else 1e-300
        S[i] = source_tot[i] / kt

    I_plus = np.zeros((n_rays, N), dtype=np.float64)
    I_minus = np.zeros((n_rays, N), dtype=np.float64)

    for ir in range(n_rays):
        i0 = start_idx[ir]
        m = N - i0
        off = ds_off[ir]
        dt = np.empty(m - 1, dtype=np.float64)
        for j in range(m - 1):
            ii = i0 + j
            k1 = kappa_tot[ii]
            k2 = kappa_tot[ii + 1]
            # Logarithmic-mean opacity (exact for exponential opacity profiles)
            if k1 > 0.0 and k2 > 0.0 and abs(k1 - k2) > 1e-6 * (k1 + k2):
                k_eff = (k2 - k1) / math.log(k2 / k1)
            else:
                k_eff = 0.5 * (k1 + k2)
            dt[j] = k_eff * ds_flat[off + j]

        # Inward sweep
        im = 0.0
        I_minus[ir, N - 1] = 0.0
        for j in range(m - 2, -1, -1):
            ii = i0 + j
            if j > 0:
                e, ap, a0, an = _parabolic_weights(dt[j], dt[j - 1])
                im = im * e + ap * S[ii + 1] + a0 * S[ii] + an * S[ii - 1]
            elif ir >= n_core:
                # Exact spherical symmetry across the tangent point i0
                e, ap, a0, an = _parabolic_weights(dt[0], dt[0])
                im = im * e + (ap + an) * S[i0 + 1] + a0 * S[i0]
            elif m >= 3:
                e, ap2, ap, a0 = _parabolic_weights_end(dt[0], dt[1])
                im = im * e + ap2 * S[ii + 2] + ap * S[ii + 1] + a0 * S[ii]
            else:
                e, w0, w1, _ = _sc_moments(dt[0])
                ap = w1 / dt[0]
                im = im * e + ap * S[ii + 1] + (w0 - ap) * S[ii]
            I_minus[ir, ii] = im

        # Outward sweep
        ip = I_core if ir < n_core else im
        I_plus[ir, i0] = ip
        for j in range(m - 1):
            ii = i0 + j
            if j + 1 < m - 1:
                e, ap, a0, an = _parabolic_weights(dt[j], dt[j + 1])
                ip = ip * e + ap * S[ii] + a0 * S[ii + 1] + an * S[ii + 2]
            elif m >= 3:
                e, ap2, ap, a0 = _parabolic_weights_end(dt[j], dt[j - 1])
                ip = ip * e + ap2 * S[ii - 1] + ap * S[ii] + a0 * S[ii + 1]
            else:
                e, w0, w1, _ = _sc_moments(dt[j])
                ap = w1 / dt[j]
                ip = ip * e + ap * S[ii] + (w0 - ap) * S[ii + 1]
            I_plus[ir, ii + 1] = ip

    J = np.zeros(N, dtype=np.float64)
    H = np.zeros(N, dtype=np.float64)
    K = np.zeros(N, dtype=np.float64)
    for i in range(N):
        a = sh_off[i]
        b = sh_off[i + 1]
        wo = w_off[i]
        hlo = sh_has_lo[i]
        hhi = sh_has_hi[i]
        js = 0.0
        hs = 0.0
        ks = 0.0
        idx_w = wo
        if hlo == 1:
            ir0 = sh_irs[a]
            u0 = 0.5 * (I_plus[ir0, i] + I_minus[ir0, i])
            js += sh_wJ[idx_w] * u0
            ks += sh_wK[idx_w] * u0
            idx_w += 1
        for k in range(a, b):
            ir = sh_irs[k]
            ip = I_plus[ir, i]
            im = I_minus[ir, i]
            u = 0.5 * (ip + im)
            v = 0.5 * (ip - im)
            js += sh_wJ[idx_w] * u
            hs += sh_wH[idx_w] * v
            ks += sh_wK[idx_w] * u
            idx_w += 1
        if hhi == 1:
            ir1 = sh_irs[b - 1]
            ip1 = I_plus[ir1, i]
            im1 = I_minus[ir1, i]
            u1 = 0.5 * (ip1 + im1)
            v1 = 0.5 * (ip1 - im1)
            js += sh_wJ[idx_w] * u1
            hs += sh_wH[idx_w] * v1
            ks += sh_wK[idx_w] * u1
        J[i] = js
        H[i] = hs
        K[i] = ks
    return J, H, K


def solve_spherical_boltzmann(
    r: np.ndarray,
    kappa_a_star: np.ndarray,
    kappa_s_tr: np.ndarray,
    f_eq: np.ndarray,
    geom: dict | None = None,
    n_core_rays: int = 12,
    tol: float = 1e-11,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Solve stationary spherical Boltzmann equation to machine/Krylov tolerance via GMRES."""
    N = len(r)
    kappa_tot = np.maximum(kappa_a_star + kappa_s_tr, 1e-30)
    if geom is None:
        geom = _build_ray_geometry(r, n_core_rays=n_core_rays)
    pg = geom["packed"]
    I_core = float(f_eq[0])
    src_th = kappa_a_star * f_eq
    J0, _, _ = _sweep_parabolic_jit(N, *pg, kappa_tot, src_th, I_core)

    def matvec(v: np.ndarray) -> np.ndarray:
        Jv, _, _ = _sweep_parabolic_jit(N, *pg, kappa_tot, kappa_s_tr * v, 0.0)
        return v - Jv

    Aop = LinearOperator((N, N), matvec=matvec, dtype=np.float64)
    J, info = gmres(Aop, J0, x0=f_eq, rtol=tol, atol=1e-15, restart=100, maxiter=500)
    if info != 0:
        # Exact dense linear solve fallback (fast for N <= 300)
        M = np.empty((N, N), dtype=np.float64)
        e_vec = np.zeros(N, dtype=np.float64)
        for j in range(N):
            e_vec[j] = 1.0
            M[:, j] = matvec(e_vec)
            e_vec[j] = 0.0
        J = np.linalg.solve(M, J0)
    J = np.maximum(J, 0.0)
    J_fin, H_fin, K_fin = _sweep_parabolic_jit(N, *pg, kappa_tot, src_th + kappa_s_tr * J, I_core)
    return J_fin, H_fin, K_fin


def _optical_depth_radius(r_km: np.ndarray, kappa_cm: np.ndarray, target: float = 2.0 / 3.0) -> float:
    """Integrate optical depth inward from outer boundary and return radius [km] where tau = target."""
    r_cm = r_km * 1e5
    tau = 0.0
    for i in range(len(r_cm) - 2, -1, -1):
        k1, k2 = float(kappa_cm[i]), float(kappa_cm[i + 1])
        if k1 > 0.0 and k2 > 0.0 and abs(k1 - k2) > 1e-6 * (k1 + k2):
            k_eff = (k2 - k1) / math.log(k2 / k1)
        else:
            k_eff = 0.5 * (k1 + k2)
        dt = k_eff * (r_cm[i + 1] - r_cm[i])
        if tau + dt >= target:
            frac = (target - tau) / max(dt, 1e-30)
            return float(r_km[i + 1] - frac * (r_km[i + 1] - r_km[i]))
        tau += dt
    return float(r_km[0])


def _eval_shell_worker(args: tuple) -> tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Worker evaluating all energies at a single radial shell (1 thread per worker)."""
    (ir, nb, T, Ye, rho_g, E_grid, model_name, approx, include_wm, wm_mode,
     dCs_frac, dC_grad_s, dC_F, inner_only_rpa, n_mu, n_w, n_gl, use_e_interp, rho_rpa_thresh) = args

    warnings.filterwarnings("ignore", category=UserWarning)
    try:
        from scipy.integrate import IntegrationWarning
        warnings.filterwarnings("ignore", category=IntegrationWarning)
    except Exception:
        pass

    N_E = len(E_grid)
    ka_nue = np.zeros(N_E)
    ks_nue = np.zeros(N_E)
    feq_nue = np.zeros(N_E)
    ka_an = np.zeros(N_E)
    ks_an = np.zeros(N_E)
    feq_an = np.zeros(N_E)
    ka_nux = np.zeros(N_E)
    ks_nux = np.zeros(N_E)
    feq_nux = np.zeros(N_E)

    mu_e = eos.solve_mu_lepton(nb * Ye, T, eos.M_E)
    use_interacting = (rho_g >= rho_rpa_thresh) and (approx != "Ideal")
    if inner_only_rpa and rho_g < 1.0e12:
        use_interacting = False

    if use_interacting:
        p = eos.get_skyrme(model_name)
        if dCs_frac != 0.0:
            C_ref = eos.skyrme_C(p, nb)
            p.dCs0 = dCs_frac * C_ref["C0_s"]
            p.dCs1 = dCs_frac * C_ref["C1_s"]
        p.dC_grad_s0 = dC_grad_s
        p.dC_grad_s1 = dC_grad_s
        p.C_F0 = dC_F
        p.C_F1 = dC_F
        st = eos.compute_eos(p, nb, T, Ye)
        ap = approx
    else:
        st = eos.compute_eos(eos.get_skyrme("Ideal"), nb, T, Ye)
        ap = "Ideal"

    mu_nue_eq = mu_e + st.mu_p - st.mu_n - eos.DELTA_M_NP
    mu_an_eq = -mu_nue_eq

    for ie, E in enumerate(E_grid):
        Ef = float(E)
        feq_nue[ie] = eos.fermi_occ(Ef, mu_nue_eq, T)
        feq_an[ie] = eos.fermi_occ(Ef, mu_an_eq, T)
        feq_nux[ie] = eos.fermi_occ(Ef, 0.0, T)
        ka_nux[ie] = 8.0e-9 * ((rho_g / 1e12) ** 2.0) * ((T / 5.0) ** 3.0) * (15.0 / max(Ef, 2.0))

    if use_interacting:
        E_sub = np.geomspace(float(E_grid[0]), float(E_grid[-1]), 8) if (use_e_interp and N_E >= 10) else E_grid
        n_sub = len(E_sub)
        s_kan = np.empty(n_sub)
        s_kaa = np.empty(n_sub)
        s_ksn = np.empty(n_sub)
        s_ksa = np.empty(n_sub)
        for j, E in enumerate(E_sub):
            Ef = float(E)
            nc_nu, nc_an = frpa.nc_scattering_opacity_pair_fast(
                st, Ef, approx=ap, include_wm=include_wm, n_mu=n_mu, n_w=n_w, n_gl=n_gl
            )
            cc_nu = frpa.cc_absorption_opacity_fast(
                st, Ef, mu_e, False, approx=ap, include_wm=include_wm, wm_mode=wm_mode,
                n_mu=n_mu, n_w=n_w, n_gl=n_gl, n_sc=24, quad_limit=50, eps_rel_override=2e-3,
            )
            cc_an = frpa.cc_absorption_opacity_fast(
                st, Ef, mu_e, True, approx=ap, include_wm=include_wm, wm_mode=wm_mode,
                n_mu=n_mu, n_w=n_w, n_gl=n_gl, n_sc=24, quad_limit=50, eps_rel_override=2e-3,
            )
            s_kan[j] = max(cc_nu["kappa_star_cm"], 1e-30)
            s_kaa[j] = max(cc_an["kappa_star_cm"], 1e-30)
            s_ksn[j] = max(nc_nu["kappa_tr_cm"], 1e-30)
            s_ksa[j] = max(nc_an["kappa_tr_cm"], 1e-30)
        if use_e_interp and N_E >= 10:
            lnE_sub = np.log(E_sub)
            lnE_full = np.log(E_grid)
            ka_nue[:] = np.exp(np.interp(lnE_full, lnE_sub, np.log(s_kan)))
            ka_an[:] = np.exp(np.interp(lnE_full, lnE_sub, np.log(s_kaa)))
            ks_nue[:] = np.exp(np.interp(lnE_full, lnE_sub, np.log(s_ksn)))
            ks_an[:] = np.exp(np.interp(lnE_full, lnE_sub, np.log(s_ksa)))
        else:
            ka_nue[:] = s_kan
            ka_an[:] = s_kaa
            ks_nue[:] = s_ksn
            ks_an[:] = s_ksa
        ks_nux[:] = 0.5 * (ks_nue + ks_an)
    else:
        nn_cm3 = nb * (1.0 - Ye) * 1e39
        np_cm3 = nb * Ye * 1e39
        for ie, E in enumerate(E_grid):
            E_f = float(E)
            pref_nc = ((eos.G_F_MEVFM3 / eos.HBARC ** 3) ** 2) * E_f * E_f / (4.0 * math.pi) * (eos.HBARC * 1e-13) ** 2
            sig_tr_n = pref_nc * ((2.0 / 3.0) * eos.C_V["n"] ** 2 + (10.0 / 3.0) * eos.C_A["n"] ** 2)
            sig_tr_p = pref_nc * ((2.0 / 3.0) * eos.C_V["p"] ** 2 + (10.0 / 3.0) * eos.C_A["p"] ** 2)
            if include_wm:
                r_n = (16.0 / 3.0) * eos.C_A["n"] * eos.C_M_TILDE["n"] / ((2.0 / 3.0) * eos.C_V["n"] ** 2 + (10.0 / 3.0) * eos.C_A["n"] ** 2) * E_f / eos.M_N_AVG
                r_p = (16.0 / 3.0) * eos.C_A["p"] * eos.C_M_TILDE["p"] / ((2.0 / 3.0) * eos.C_V["p"] ** 2 + (10.0 / 3.0) * eos.C_A["p"] ** 2) * E_f / eos.M_N_AVG
                wm_n_nu, wm_n_an = 1.0 + r_n, max(1.0 - r_n, 0.2)
                wm_p_nu, wm_p_an = 1.0 + r_p, max(1.0 - r_p, 0.2)
            else:
                wm_n_nu = wm_n_an = wm_p_nu = wm_p_an = 1.0
            ks_nue[ie] = nn_cm3 * sig_tr_n * wm_n_nu + np_cm3 * sig_tr_p * wm_p_nu
            ks_an[ie] = nn_cm3 * sig_tr_n * wm_n_an + np_cm3 * sig_tr_p * wm_p_an
            ks_nux[ie] = 0.5 * (ks_nue[ie] + ks_an[ie])

            # Charged-current dilute free-nucleon rates including m_n - m_p = DELTA_M_NP
            # in outgoing lepton energies, Pauli blocking, and threshold:
            #   nu_e + n -> p + e^-:    E_{e^-} = E_nu + DELTA_M_NP
            #   nubar_e + p -> n + e^+: E_{e^+} = E_nubar - DELTA_M_NP  (threshold E_nubar > DELTA_M_NP + m_e)
            E_em = E_f + eos.DELTA_M_NP
            pe_em = math.sqrt(max(E_em * E_em - eos.M_E ** 2, 0.0))
            pref_cc_nu = ((eos.G_CC_MEVFM3 / eos.HBARC ** 3) ** 2) * (pe_em * E_em / math.pi) * (eos.G_V ** 2 + 3.0 * eos.G_A ** 2) * (eos.HBARC * 1e-13) ** 2
            bl_em = 1.0 - eos.fermi_occ(E_em, mu_e, T)

            E_ep = E_f - eos.DELTA_M_NP
            if E_ep > eos.M_E:
                pe_ep = math.sqrt(E_ep * E_ep - eos.M_E ** 2)
                pref_cc_an = ((eos.G_CC_MEVFM3 / eos.HBARC ** 3) ** 2) * (pe_ep * E_ep / math.pi) * (eos.G_V ** 2 + 3.0 * eos.G_A ** 2) * (eos.HBARC * 1e-13) ** 2
                bl_ep = 1.0 - eos.fermi_occ(E_ep, -mu_e, T)
            else:
                pe_ep = 0.0
                pref_cc_an = 0.0
                bl_ep = 0.0

            wm_nu = 1.0
            wm_an = 1.0
            if include_wm:
                if wm_mode == "horowitz":
                    # Horowitz (2002) linear nucleon recoil + weak-magnetism factors
                    wm_nu = 1.0 + 1.01 * E_f / eos.M_N_AVG
                    wm_an = max(1.0 - 7.22 * E_f / eos.M_N_AVG, 0.2)
                elif wm_mode == "rel_recoil":
                    # Exact relativistic tree-level recoil + weak magnetism (with m_n-m_p, m_e, g_A=1.23)
                    wm_nu = rel_cc_recoil_wm_factor(E_f, False)
                    wm_an = rel_cc_recoil_wm_factor(E_f, True)
                else:
                    # Pure weak-magnetism term alone (omitting nucleon recoil in dilute branch;
                    # matches exact angular integral of 2611.29499 Eq. 7 at omega_nuc = 0)
                    wm_c = 2.0 * eos.G_A * eos.G_M_TILDE / (eos.G_V ** 2 + 3.0 * eos.G_A ** 2)
                    wm_q2_c = (eos.G_M_TILDE ** 2) / (2.0 * (eos.G_V ** 2 + 3.0 * eos.G_A ** 2))
                    wm_nu = (
                        1.0
                        + wm_c * (E_f + (pe_em * pe_em) / E_em) / eos.M_N_AVG
                        + wm_q2_c * (E_f * E_f + pe_em * pe_em + (4.0 / 3.0) * E_f * pe_em * pe_em / E_em) / (eos.M_N_AVG ** 2)
                    )
                    if E_ep > eos.M_E:
                        wm_an = max(
                            1.0
                            - wm_c * (E_f + (pe_ep * pe_ep) / E_ep) / eos.M_N_AVG
                            + wm_q2_c * (E_f * E_f + pe_ep * pe_ep + (4.0 / 3.0) * E_f * pe_ep * pe_ep / E_ep) / (eos.M_N_AVG ** 2),
                            0.2,
                        )
                    else:
                        wm_an = 0.0
            elif wm_mode == "recoil_only":
                # Free-nucleon kinematic recoil without weak magnetism
                rec_c = (2.0 * eos.G_V ** 2 + 10.0 * eos.G_A ** 2) / (eos.G_V ** 2 + 3.0 * eos.G_A ** 2)
                wm_nu = max(1.0 - rec_c * E_f / eos.M_N_AVG, 0.2)
                wm_an = max(1.0 - rec_c * E_f / eos.M_N_AVG, 0.2)

            kabs_nu = nn_cm3 * pref_cc_nu * bl_em * wm_nu
            kabs_an = np_cm3 * pref_cc_an * bl_ep * wm_an
            ka_nue[ie] = kabs_nu / max(1.0 - feq_nue[ie], 1e-30)
            ka_an[ie] = kabs_an / max(1.0 - feq_an[ie], 1e-30)

    return ir, ka_nue, ks_nue, feq_nue, ka_an, ks_an, feq_an, ka_nux, ks_nux, feq_nux


def compute_opacity_table_on_profile(
    prof: dict[str, np.ndarray],
    E_grid: np.ndarray,
    model_name: str,
    approx: str = "RPA",
    include_wm: bool = True,
    wm_mode: str = "exact",
    dCs_frac: float = 0.0,
    dC_grad_s: float = 0.0,
    dC_F: float = 0.0,
    inner_only_rpa: bool = False,
    n_mu: int = 6,
    n_w: int = 20,
    n_gl: int = 20,
    use_e_interp: bool = False,
    rho_rpa_thresh: float = 1.0e11,
    executor: ProcessPoolExecutor | None = None,
) -> dict[str, np.ndarray]:
    """
    Evaluate energy- and radius-dependent opacities [cm^-1] and equilibrium distributions
    for nu_e, nubar_e, and nu_x directly at every radial shell (no radial interpolation).
    """
    N_r = len(prof["r_cm"])
    N_E = len(E_grid)
    ka_nue = np.zeros((N_E, N_r))
    ks_nue = np.zeros((N_E, N_r))
    feq_nue = np.zeros((N_E, N_r))
    ka_an = np.zeros((N_E, N_r))
    ks_an = np.zeros((N_E, N_r))
    feq_an = np.zeros((N_E, N_r))
    ka_nux = np.zeros((N_E, N_r))
    ks_nux = np.zeros((N_E, N_r))
    feq_nux = np.zeros((N_E, N_r))

    tasks = [
        (ir, float(prof["n_b_fm3"][ir]), float(prof["T_MeV"][ir]), float(prof["Ye"][ir]),
         float(prof["rho_gcm3"][ir]), E_grid, model_name, approx, include_wm, wm_mode,
         dCs_frac, dC_grad_s, dC_F, inner_only_rpa, n_mu, n_w, n_gl, use_e_interp, rho_rpa_thresh)
        for ir in range(N_r)
    ]

    if executor is not None and approx != "Ideal":
        results = list(executor.map(_eval_shell_worker, tasks, chunksize=4))
    else:
        results = [_eval_shell_worker(t) for t in tasks]

    for ir, kan, ksn, fn, kaa, ksa, fa, kax, ksx, fx in results:
        ka_nue[:, ir] = kan
        ks_nue[:, ir] = ksn
        feq_nue[:, ir] = fn
        ka_an[:, ir] = kaa
        ks_an[:, ir] = ksa
        feq_an[:, ir] = fa
        ka_nux[:, ir] = kax
        ks_nux[:, ir] = ksx
        feq_nux[:, ir] = fx

    return {
        "ka_nue": ka_nue, "ks_nue": ks_nue, "feq_nue": feq_nue,
        "ka_an": ka_an, "ks_an": ks_an, "feq_an": feq_an,
        "ka_nux": ka_nux, "ks_nux": ks_nux, "feq_nux": feq_nux,
    }


def _integrate_from_r0(r_km: np.ndarray, dQ_dr_cm: np.ndarray, r0_km: float) -> float:
    """Integrate dQ/dr (in erg s^-1 cm^-1) from r0_km to r_km[-1] using linear endpoint interpolation; returns B/s."""
    r_cm = r_km * 1e5
    if r0_km >= r_km[-1]:
        return 0.0
    if r0_km <= r_km[0]:
        return float(np.trapezoid(dQ_dr_cm, r_cm)) / 1e51
    idx = int(np.searchsorted(r_km, r0_km, side="right"))
    if idx <= 0:
        return float(np.trapezoid(dQ_dr_cm, r_cm)) / 1e51
    if idx >= len(r_km):
        return 0.0
    frac = (r0_km - r_km[idx - 1]) / max(r_km[idx] - r_km[idx - 1], 1e-30)
    dq0 = dQ_dr_cm[idx - 1] + frac * (dQ_dr_cm[idx] - dQ_dr_cm[idx - 1])
    r_sub = np.concatenate([[r0_km * 1e5], r_cm[idx:]])
    dq_sub = np.concatenate([[dq0], dQ_dr_cm[idx:]])
    return float(np.trapezoid(dq_sub, r_sub)) / 1e51


def run_transport_model(
    prof: dict[str, np.ndarray],
    E_grid: np.ndarray,
    dE_grid: np.ndarray,
    tab: dict[str, np.ndarray],
    R_g_ref_km: float | None = None,
    geom: dict | None = None,
) -> dict:
    r = prof["r_cm"]
    r_km = prof["r_km"]
    N_E, N_r = len(E_grid), len(r)
    if geom is None:
        geom = _build_ray_geometry(r, n_core_rays=12)

    out_flav = {}
    J_store = {}
    H_store = {}
    ka_store = {}
    feq_store = {}

    for fl, ka_k, ks_k, feq_k in [
        ("nue", "ka_nue", "ks_nue", "feq_nue"),
        ("nuebar", "ka_an", "ks_an", "feq_an"),
        ("nux", "ka_nux", "ks_nux", "feq_nux"),
    ]:
        ka = tab[ka_k]
        ks = tab[ks_k]
        feq = tab[feq_k]
        J_all = np.zeros((N_E, N_r))
        H_all = np.zeros((N_E, N_r))
        for ie in range(N_E):
            J_all[ie], H_all[ie], _ = solve_spherical_boltzmann(r, ka[ie], ks[ie], feq[ie], geom=geom)
        J_store[fl] = J_all
        H_store[fl] = H_all
        ka_store[fl] = ka
        feq_store[fl] = feq

        r_out = r[-1]
        dL_dE = FLUX_PREF * (4.0 * math.pi * r_out * r_out) * (E_grid ** 3) * H_all[:, -1]
        dN_dE = dL_dE / (E_grid * MEV_TO_ERG)
        L_tot = float(np.dot(dE_grid, dL_dE))
        N_tot = float(np.dot(dE_grid, dN_dE))
        E_mean = L_tot / (N_tot * MEV_TO_ERG) if N_tot > 0 else 0.0
        E2_mean = float(np.dot(dE_grid, E_grid * dL_dE)) / (N_tot * MEV_TO_ERG) if N_tot > 0 else 0.0
        E_rms = math.sqrt(max(E2_mean, 0.0))
        ratio = E2_mean / max(E_mean * E_mean, 1e-30)
        alpha_pinch = (2.0 - ratio) / max(ratio - 1.0, 1e-6) if ratio > 1.0 else 99.0

        ie15 = int(np.argmin(np.abs(E_grid - 15.0)))
        ie25 = int(np.argmin(np.abs(E_grid - 25.0)))
        keff_15 = np.sqrt(3.0 * ka[ie15] * (ka[ie15] + ks[ie15]))
        ktot_15 = ka[ie15] + ks[ie15]
        w_spec = np.maximum(dL_dE * dE_grid, 0.0)
        w_spec = w_spec / max(np.sum(w_spec), 1e-30)
        R_tr_avg = sum(float(w_spec[ie]) * _optical_depth_radius(r_km, ka[ie] + ks[ie]) for ie in range(N_E))
        R_eff_avg = sum(float(w_spec[ie]) * _optical_depth_radius(r_km, np.sqrt(3.0 * ka[ie] * (ka[ie] + ks[ie]))) for ie in range(N_E))

        out_flav[fl] = {
            "L_51": L_tot / 1e51,
            "E_mean_MeV": E_mean,
            "E_rms_MeV": E_rms,
            "alpha_pinch": alpha_pinch,
            "R_tr_15_km": _optical_depth_radius(r_km, ktot_15),
            "R_eff_15_km": _optical_depth_radius(r_km, keff_15),
            "R_tr_25_km": _optical_depth_radius(r_km, ka[ie25] + ks[ie25]),
            "R_tr_avg_km": R_tr_avg,
            "R_eff_avg_km": R_eff_avg,
            "flux_factor_out": float(np.dot(dE_grid, (E_grid ** 3) * H_all[:, -1]) / max(np.dot(dE_grid, (E_grid ** 3) * J_all[:, -1]), 1e-30)),
        }

    # Net volumetric heating rate Q_vol(r) [erg cm^-3 s^-1] from nu_e + nubar_e CC exchange
    Q_vol = np.zeros(N_r)
    for fl in ("nue", "nuebar"):
        integrand = (E_grid[:, None] ** 3) * ka_store[fl] * (J_store[fl] - feq_store[fl])
        Q_vol += FLUX_PREF * (dE_grid[:, None] * integrand).sum(axis=0)
    dQ_dr = 4.0 * math.pi * (r ** 2) * Q_vol

    # Primary gain-region definition: self-consistent contiguous post-shock heating layer [R_g, R_s]
    # Exists iff Q_vol(R_s) > 0; R_g is the outermost cooling-to-heating zero crossing below R_s.
    if Q_vol[-1] > 0.0:
        idx_g = 0
        for i in range(N_r - 1, 0, -1):
            if Q_vol[i - 1] <= 0.0 and Q_vol[i] > 0.0:
                idx_g = i
                break
        if idx_g > 0:
            frac = -Q_vol[idx_g - 1] / (Q_vol[idx_g] - Q_vol[idx_g - 1])
            R_g_km = float(r_km[idx_g - 1] + frac * (r_km[idx_g] - r_km[idx_g - 1]))
            r_sub = np.concatenate([[R_g_km * 1e5], r[idx_g:]])
            dq_sub = np.concatenate([[0.0], dQ_dr[idx_g:]])
            Q_gain_51 = float(np.trapezoid(dq_sub, r_sub)) / 1e51
        else:
            R_g_km = float(r_km[0])
            Q_gain_51 = float(np.trapezoid(dQ_dr, r)) / 1e51
    else:
        R_g_km = float(prof["R_s_km"])
        Q_gain_51 = 0.0

    # Secondary diagnostics:
    # 1. Fixed nominal analytic window [R_g_nom, R_s] (for explicit comparison with nominal bounds)
    Q_gain_nom_51 = _integrate_from_r0(r_km, dQ_dr, float(prof["R_g_km"]))
    # 2. Fixed reference heating window [R_g_ref, R_s] anchored at baseline Sky3s_RPA_WM R_g
    if R_g_ref_km is not None:
        Q_gain_refR_51 = _integrate_from_r0(r_km, dQ_dr, float(R_g_ref_km))
    else:
        Q_gain_refR_51 = Q_gain_51

    L_sum = out_flav["nue"]["L_51"] + out_flav["nuebar"]["L_51"]
    return {
        "flavors": out_flav,
        "Q_gain_51": Q_gain_51,
        "eta_heat": Q_gain_51 / max(L_sum, 1e-30),
        "R_g_km": R_g_km,
        "Q_gain_refR_51": Q_gain_refR_51,
        "eta_heat_refR": Q_gain_refR_51 / max(L_sum, 1e-30),
        "Q_gain_nom_51": Q_gain_nom_51,
        "eta_heat_nom": Q_gain_nom_51 / max(L_sum, 1e-30),
    }


def _energy_grid(N_E: int = 14, E_min: float = 2.0, E_max: float = 80.0) -> tuple[np.ndarray, np.ndarray]:
    """Log-spaced Gauss-Legendre energy quadrature grid."""
    x, w = np.polynomial.legendre.leggauss(N_E)
    la, lb = math.log(E_min), math.log(E_max)
    lnE = 0.5 * (lb - la) * (x + 1.0) + la
    E = np.exp(lnE)
    dE = 0.5 * (lb - la) * w * E
    return E, dE


def _verify_solver() -> dict:
    """Verify exact diffusion limit, Eddington factor K/J = 1/3, and flux conservation."""
    r = np.linspace(1e6, 1.5e7, 60)
    ka = 1e-9 * np.exp(-(r - 1e6) / 2e6)
    ks = 5e-9 * np.exp(-(r - 1e6) / 2e6)
    feq = 0.3 * np.exp(-(r - 1e6) / 3e6)
    J, H, K = solve_spherical_boltzmann(r, ka, ks, feq)
    lhs = 4.0 * math.pi * (r[-1] ** 2) * H[-1] - 4.0 * math.pi * (r[0] ** 2) * H[0]
    rhs = float(np.trapezoid(4.0 * math.pi * (r ** 2) * ka * (feq - J), r))
    cons_err = abs(lhs - rhs) / max(abs(lhs), 1e-30)

    ka2 = np.full_like(r, 1e-5)
    ks2 = np.full_like(r, 5e-5)
    feq2 = 0.5 * np.exp(-(r - 1e6) / 5e6)
    J2, H2, K2 = solve_spherical_boltzmann(r, ka2, ks2, feq2)
    dJ_dr = np.gradient(J2, r)
    H_diff = -dJ_dr / (3.0 * (ka2 + ks2))
    diff_err = abs(H2[10] - H_diff[10]) / max(abs(H_diff[10]), 1e-30)
    edd_10 = K2[10] / J2[10]
    return {
        "flux_conservation_relerr": float(cons_err),
        "diffusion_limit_relerr_i10": float(diff_err),
        "eddington_factor_thick_i10": float(edd_10),
    }


def _derive_recoil_wm_tables(
    prof: dict[str, np.ndarray],
    E_grid: np.ndarray,
    twm: dict[str, np.ndarray],
    tnw: dict[str, np.ndarray],
) -> dict[str, dict[str, np.ndarray]]:
    """Construct exact derived CC+WM/recoil opacity tables from cached (twm, tnw) at zero RPA cost:
      - 'horowitz':       global Horowitz (2002) linear recoil+WM on tnw (matches saved Horowitz runs)
      - 'wm_recoil':      RPA+WM (already has nonrel kinematic recoil) for rho>=1e11, Horowitz recoil+WM for rho<1e11
      - 'wm_rel_recoil':  RPA+WM for rho>=1e11, exact relativistic tree-level recoil+WM (with m_n-m_p, g_A=1.23) for rho<1e11
      - 'nowm_recoil':    RPA noWM for rho>=1e11, free-nucleon kinematic recoil (no WM) for rho<1e11
    """
    dil_mask = (prof["rho_gcm3"] < 1.0e11)[None, :]  # shape (1, N_r)
    hor_nu = (1.0 + 1.01 * E_grid / eos.M_N_AVG)[:, None]
    hor_an = np.maximum(1.0 - 7.22 * E_grid / eos.M_N_AVG, 0.2)[:, None]
    rel_nu = np.array([rel_cc_recoil_wm_factor(float(E), False) for E in E_grid])[:, None]
    rel_an = np.array([rel_cc_recoil_wm_factor(float(E), True) for E in E_grid])[:, None]
    rec_c = (2.0 * eos.G_V ** 2 + 10.0 * eos.G_A ** 2) / (eos.G_V ** 2 + 3.0 * eos.G_A ** 2)
    rec_f = np.maximum(1.0 - rec_c * E_grid / eos.M_N_AVG, 0.2)[:, None]

    def _pack(ka_nue: np.ndarray, ka_an: np.ndarray, src: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        return {
            "ka_nue": ka_nue, "ks_nue": src["ks_nue"], "feq_nue": src["feq_nue"],
            "ka_an": ka_an, "ks_an": src["ks_an"], "feq_an": src["feq_an"],
            "ka_nux": src["ka_nux"], "ks_nux": src["ks_nux"], "feq_nux": src["feq_nux"],
        }

    return {
        "horowitz": _pack(tnw["ka_nue"] * hor_nu, tnw["ka_an"] * hor_an, twm),
        "wm_recoil": _pack(
            np.where(dil_mask, tnw["ka_nue"] * hor_nu, twm["ka_nue"]),
            np.where(dil_mask, tnw["ka_an"] * hor_an, twm["ka_an"]),
            twm,
        ),
        "wm_rel_recoil": _pack(
            np.where(dil_mask, tnw["ka_nue"] * rel_nu, twm["ka_nue"]),
            np.where(dil_mask, tnw["ka_an"] * rel_an, twm["ka_an"]),
            twm,
        ),
        "nowm_recoil": _pack(
            np.where(dil_mask, tnw["ka_nue"] * rec_f, tnw["ka_nue"]),
            np.where(dil_mask, tnw["ka_an"] * rec_f, tnw["ka_an"]),
            tnw,
        ),
    }


def _pack_conv_row(
    nr: int, ne: int, res_wm: dict, res_nw: dict,
    res_hw: dict | None = None, res_wr: dict | None = None,
) -> dict:
    fw = res_wm["flavors"]
    fn = res_nw["flavors"]
    qw, qn = res_wm["Q_gain_51"], res_nw["Q_gain_51"]
    qfw, qfn = res_wm["Q_gain_nom_51"], res_nw["Q_gain_nom_51"]
    qrw, qrn = res_wm["Q_gain_refR_51"], res_nw["Q_gain_refR_51"]
    row = {
        "N_r": nr,
        "N_E": ne,
        "L_nue": fw["nue"]["L_51"],
        "L_nuebar": fw["nuebar"]["L_51"],
        "L_nux": fw["nux"]["L_51"],
        "E_nue": fw["nue"]["E_mean_MeV"],
        "E_nuebar": fw["nuebar"]["E_mean_MeV"],
        "E_nux": fw["nux"]["E_mean_MeV"],
        "L_nue_noWM": fn["nue"]["L_51"],
        "L_nuebar_noWM": fn["nuebar"]["L_51"],
        "L_nux_noWM": fn["nux"]["L_51"],
        "Q_gain": qw,
        "Q_gain_noWM": qn,
        "wm_Q_gain_rel": (qw - qn) / qn if abs(qn) > 1e-12 else 0.0,
        "R_g_km": res_wm["R_g_km"],
        "R_g_noWM_km": res_nw["R_g_km"],
        "Q_gain_refR": qrw,
        "Q_gain_refR_noWM": qrn,
        "wm_Q_gain_refR_rel": (qrw - qrn) / qrn if abs(qrn) > 1e-12 else 0.0,
        "Q_gain_nom": qfw,
        "Q_gain_nom_noWM": qfn,
        "wm_Q_gain_nom_rel": (qfw - qfn) / abs(qfn) if abs(qfn) > 1e-12 else 0.0,
    }
    if res_hw is not None:
        qhw = res_hw["Q_gain_51"]
        row["Q_gain_Horowitz"] = qhw
        row["R_g_Horowitz_km"] = res_hw["R_g_km"]
        row["wm_Horowitz_Q_gain_rel"] = (qhw - qn) / qn if abs(qn) > 1e-12 else 0.0
    if res_wr is not None:
        qwr = res_wr["Q_gain_51"]
        row["Q_gain_WM_Recoil"] = qwr
        row["R_g_WM_Recoil_km"] = res_wr["R_g_km"]
        row["wm_Recoil_Q_gain_rel"] = (qwr - qn) / qn if abs(qn) > 1e-12 else 0.0
    return row


def _save_ckpt(ckpt_path: pathlib.Path, payload: dict) -> None:
    tmp = ckpt_path.with_suffix(".tmp.json")
    tmp.write_text(json.dumps(payload, indent=2))
    tmp.replace(ckpt_path)


def main() -> None:
    t0 = time.time()
    fresh = ("--fresh" in sys.argv)
    n_workers = max(1, min(2, int(os.environ.get("TRANSPORT_WORKERS", "2"))))

    ver = _verify_solver()
    print(f"Transport solver check ({SOLVER_VERSION}, workers={n_workers}): "
          f"flux_cons={ver['flux_conservation_relerr']:.2e}, "
          f"diff_err={ver['diffusion_limit_relerr_i10']:.2e}, "
          f"K/J(thick)={ver['eddington_factor_thick_i10']:.6f}", flush=True)

    N_r_prod, N_E_prod = 144, 14
    Eg_prod, dEg_prod = _energy_grid(N_E_prod, 2.0, 80.0)

    ckpt_path = OUT_DIR / "transport_1d.json"
    if ckpt_path.exists() and not fresh:
        saved = json.loads(ckpt_path.read_text())
        if saved.get("solver_version") == SOLVER_VERSION:
            profiles_out = saved.get("profiles", {})
            conv_ideal = saved.get("grid_convergence_ideal", {})
            conv_sky3s = saved.get("grid_convergence_sky3s", {})
            conv_energy = saved.get("energy_convergence_ideal", {})
            quad_check = saved.get("opacity_quadrature_check", {})
            sly4_c_288 = saved.get("sly4_c_288_check", {})
            prev_runtime = float(saved.get("runtime_sec", 0.0))
        else:
            profiles_out, conv_ideal, conv_sky3s, conv_energy, quad_check, sly4_c_288 = {}, {}, {}, {}, {}, {}
            prev_runtime = 0.0
    else:
        profiles_out, conv_ideal, conv_sky3s, conv_energy, quad_check, sly4_c_288 = {}, {}, {}, {}, {}, {}
        prev_runtime = 0.0

    def checkpoint() -> None:
        _save_ckpt(ckpt_path, {
            "solver_version": SOLVER_VERSION,
            "delta_m_np_MeV": eos.DELTA_M_NP,
            "solver_verification": ver,
            "production_grid": {
                "N_r": N_r_prod, "N_E": N_E_prod, "E_min": 2.0, "E_max": 80.0,
                "n_core_rays": 12, "opacity_quad": [6, 20, 20],
                "radial_interpolation": False, "energy_interpolation": False,
            },
            "grid_convergence_ideal": conv_ideal,
            "grid_convergence_sky3s": conv_sky3s,
            "energy_convergence_ideal": conv_energy,
            "opacity_quadrature_check": quad_check,
            "sly4_c_288_check": sly4_c_288,
            "profiles": profiles_out,
            "runtime_sec": round(prev_runtime + (time.time() - t0), 2),
        })

    # 1. Ideal radial & energy convergence across ALL THREE profiles (fast: ~30 s total)
    for pname in ("A", "B", "C"):
        if pname not in conv_ideal:
            rows = []
            for nr in (36, 72, 144, 288):
                pr = build_profile(pname, n_r=nr)
                geom = _build_ray_geometry(pr["r_cm"], n_core_rays=12)
                tab_w = compute_opacity_table_on_profile(pr, Eg_prod, "Ideal", approx="Ideal", include_wm=True, wm_mode="exact")
                tab_n = compute_opacity_table_on_profile(pr, Eg_prod, "Ideal", approx="Ideal", include_wm=False)
                tab_h = compute_opacity_table_on_profile(pr, Eg_prod, "Ideal", approx="Ideal", include_wm=True, wm_mode="horowitz")
                rw = run_transport_model(pr, Eg_prod, dEg_prod, tab_w, geom=geom)
                rn = run_transport_model(pr, Eg_prod, dEg_prod, tab_n, R_g_ref_km=rw["R_g_km"], geom=geom)
                rh = run_transport_model(pr, Eg_prod, dEg_prod, tab_h, R_g_ref_km=rw["R_g_km"], geom=geom)
                rows.append(_pack_conv_row(nr, N_E_prod, rw, rn, res_hw=rh, res_wr=rh))
            conv_ideal[pname] = rows
            checkpoint()
        print(f"\nIdeal radial convergence — Profile {pname} (N_E={N_E_prod}):", flush=True)
        for r in conv_ideal[pname]:
            print(f"  N_r={r['N_r']:3d}: L_e={r['L_nue']:6.2f} L_a={r['L_nuebar']:6.2f} L_x={r['L_nux']:6.2f} "
                  f"<E_x>={r['E_nux']:5.2f} | Q_gain={r['Q_gain']:6.3f} (WM-only {r['wm_Q_gain_rel']*100:+6.2f}%, "
                  f"Hor {r['wm_Horowitz_Q_gain_rel']*100:+6.2f}%) Rg={r['R_g_km']:5.2f}", flush=True)

        if pname not in conv_energy:
            erows = []
            pr = build_profile(pname, n_r=N_r_prod)
            geom = _build_ray_geometry(pr["r_cm"], n_core_rays=12)
            for ne in (10, 14, 18, 24):
                Eg_e, dEg_e = _energy_grid(ne, 2.0, 80.0)
                tw = compute_opacity_table_on_profile(pr, Eg_e, "Ideal", approx="Ideal", include_wm=True, wm_mode="exact")
                tn = compute_opacity_table_on_profile(pr, Eg_e, "Ideal", approx="Ideal", include_wm=False)
                th = compute_opacity_table_on_profile(pr, Eg_e, "Ideal", approx="Ideal", include_wm=True, wm_mode="horowitz")
                rw = run_transport_model(pr, Eg_e, dEg_e, tw, geom=geom)
                rn = run_transport_model(pr, Eg_e, dEg_e, tn, R_g_ref_km=rw["R_g_km"], geom=geom)
                rh = run_transport_model(pr, Eg_e, dEg_e, th, R_g_ref_km=rw["R_g_km"], geom=geom)
                erows.append(_pack_conv_row(N_r_prod, ne, rw, rn, res_hw=rh, res_wr=rh))
            conv_energy[pname] = erows
            checkpoint()

    configs = [
        ("Sky3s_RPA_WM",          "Sky3s", "RPA",    True,  "exact",      0.0,  0.0,   0.0),
        ("Sky3s_RPA_noWM",        "Sky3s", "RPA",    False, "exact",      0.0,  0.0,   0.0),
        ("Sky3s_RPA_Horowitz",    "Sky3s", "RPA",    True,  "horowitz",   0.0,  0.0,   0.0),
        ("Sky3s_RPA_WM_Recoil",   "Sky3s", "RPA",    True,  "wm_recoil",  0.0,  0.0,   0.0),
        ("Sky3s_RPA_WM_RelRecoil","Sky3s", "RPA",    True,  "wm_rel",     0.0,  0.0,   0.0),
        ("Sky3s_RPA_noWM_Recoil", "Sky3s", "RPA",    False, "nowm_rec",   0.0,  0.0,   0.0),
        ("Sky3s_Landau_WM",       "Sky3s", "Landau", True,  "exact",      0.0,  0.0,   0.0),
        ("Sky3s_HF_WM",           "Sky3s", "HF",     True,  "exact",      0.0,  0.0,   0.0),
        ("Sky3s_SpinM30",         "Sky3s", "RPA",    True,  "exact",     -0.3,  0.0,   0.0),
        ("Sky3s_SpinP30",         "Sky3s", "RPA",    True,  "exact",     +0.3,  0.0,   0.0),
        ("Sky3s_TensorP40",       "Sky3s", "RPA",    True,  "exact",      0.0,  0.0, +40.0),
        ("Sky3_RPA_WM",           "Sky3",  "RPA",    True,  "exact",      0.0,  0.0,   0.0),
        ("Sky4s_RPA_WM",          "Sky4s", "RPA",    True,  "exact",      0.0,  0.0,   0.0),
        ("BSk20_RPA_WM",          "BSk20", "RPA",    True,  "exact",      0.0,  0.0,   0.0),
        ("SLy4_RPA_WM",           "SLy4",  "RPA",    True,  "exact",      0.0,  0.0,   0.0),
        ("Ideal_WM",              "Ideal", "Ideal",  True,  "exact",      0.0,  0.0,   0.0),
        ("Ideal_noWM",            "Ideal", "Ideal",  False, "exact",      0.0,  0.0,   0.0),
        ("Ideal_Horowitz",        "Ideal", "Ideal",  True,  "horowitz",   0.0,  0.0,   0.0),
        ("Ideal_RelRecoil",       "Ideal", "Ideal",  True,  "rel_recoil", 0.0,  0.0,   0.0),
        ("Ideal_noWM_Recoil",     "Ideal", "Ideal",  False, "recoil_only",0.0,  0.0,   0.0),
    ]

    derived_map = {
        "Sky3s_RPA_Horowitz": "horowitz",
        "Sky3s_RPA_WM_Recoil": "wm_recoil",
        "Sky3s_RPA_WM_RelRecoil": "wm_rel_recoil",
        "Sky3s_RPA_noWM_Recoil": "nowm_recoil",
    }

    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        # 2. Production runs at (N_r=144, N_E=14) with ZERO radial and ZERO energy interpolation
        for pname in ("A", "B", "C"):
            prof = build_profile(pname, n_r=N_r_prod)
            geom = _build_ray_geometry(prof["r_cm"], n_core_rays=12)
            print(f"\n=== Profile {pname} (N_r={N_r_prod}, N_E={N_E_prod}, R_s={prof['R_s_km']} km, "
                  f"rho_c={prof['rho_gcm3'][0]:.2e}, T_max={np.max(prof['T_MeV']):.1f} MeV) ===", flush=True)
            if pname not in profiles_out:
                profiles_out[pname] = {
                    "profile_summary": {
                        "R_s_km": float(prof["R_s_km"]),
                        "R_g_nom_km": float(prof["R_g_km"]),
                        "rho_core_gcm3": float(prof["rho_gcm3"][0]),
                        "T_max_MeV": float(np.max(prof["T_MeV"])),
                        "Ye_min": float(np.min(prof["Ye"])),
                    },
                    "runs": {},
                }
            runs = profiles_out[pname]["runs"]
            run_list = configs if pname in ("A", "C") else [c for c in configs if c[0] in (
                "Sky3s_RPA_WM", "Sky3s_RPA_noWM", "Sky3s_RPA_Horowitz", "Sky3s_RPA_WM_Recoil",
                "Sky3s_RPA_WM_RelRecoil", "Sky3s_RPA_noWM_Recoil", "Sky3s_HF_WM",
                "Sky3_RPA_WM", "Sky4s_RPA_WM", "BSk20_RPA_WM", "SLy4_RPA_WM",
                "Ideal_WM", "Ideal_noWM", "Ideal_Horowitz", "Ideal_RelRecoil", "Ideal_noWM_Recoil",
            )]

            # Keep Sky3s_RPA_WM and Sky3s_RPA_noWM tables in memory to construct derived recoil+WM runs cleanly
            tab_cache: dict[str, dict[str, np.ndarray]] = {}
            derived_tabs: dict[str, dict[str, np.ndarray]] | None = None
            R_g_ref_km = runs["Sky3s_RPA_WM"]["R_g_km"] if "Sky3s_RPA_WM" in runs else None

            for tag, model, ap, wm, wmm, dcs, dgs, dcf in run_list:
                if tag in runs:
                    res = runs[tag]
                    f = res["flavors"]
                else:
                    ts = time.time()
                    if tag in derived_map:
                        if derived_tabs is None:
                            if "Sky3s_RPA_WM" not in tab_cache:
                                tab_cache["Sky3s_RPA_WM"] = compute_opacity_table_on_profile(
                                    prof, Eg_prod, "Sky3s", approx="RPA", include_wm=True, wm_mode="exact",
                                    n_mu=6, n_w=20, n_gl=20, use_e_interp=False, executor=pool,
                                )
                            if "Sky3s_RPA_noWM" not in tab_cache:
                                tab_cache["Sky3s_RPA_noWM"] = compute_opacity_table_on_profile(
                                    prof, Eg_prod, "Sky3s", approx="RPA", include_wm=False, wm_mode="exact",
                                    n_mu=6, n_w=20, n_gl=20, use_e_interp=False, executor=pool,
                                )
                            derived_tabs = _derive_recoil_wm_tables(
                                prof, Eg_prod, tab_cache["Sky3s_RPA_WM"], tab_cache["Sky3s_RPA_noWM"]
                            )
                        tab = derived_tabs[derived_map[tag]]
                    else:
                        tab = compute_opacity_table_on_profile(
                            prof, Eg_prod, model, approx=ap, include_wm=wm, wm_mode=wmm,
                            dCs_frac=dcs, dC_grad_s=dgs, dC_F=dcf,
                            n_mu=6, n_w=20, n_gl=20, use_e_interp=False, executor=pool,
                        )
                        if tag in ("Sky3s_RPA_WM", "Sky3s_RPA_noWM"):
                            tab_cache[tag] = tab
                    res = run_transport_model(prof, Eg_prod, dEg_prod, tab, R_g_ref_km=R_g_ref_km, geom=geom)
                    if tag == "Sky3s_RPA_WM":
                        R_g_ref_km = res["R_g_km"]
                        profiles_out[pname]["profile_summary"]["R_g_ref_km"] = R_g_ref_km
                    runs[tag] = res
                    checkpoint()
                    f = res["flavors"]
                    print(f"  [done {time.time()-ts:5.1f}s] ", end="")
                print(
                    f"  {tag:22s}: L_e={f['nue']['L_51']:6.2f} <E>={f['nue']['E_mean_MeV']:5.2f} "
                    f"L_a={f['nuebar']['L_51']:6.2f} <E>={f['nuebar']['E_mean_MeV']:5.2f} "
                    f"L_x={f['nux']['L_51']:6.2f} <E>={f['nux']['E_mean_MeV']:5.2f} | "
                    f"Q_g={res['Q_gain_51']:6.3f} (nom={res['Q_gain_nom_51']:7.3f}) Rg={res['R_g_km']:5.2f}",
                    flush=True,
                )

        # 3. Full interacting Sky3s_RPA radial convergence across ALL THREE profiles (36, 72, 144, 288)
        for pname in ("A", "B", "C"):
            if pname not in conv_sky3s:
                conv_sky3s[pname] = []
            existing_nrs = {r["N_r"]: r for r in conv_sky3s[pname]}
            for nr in (36, 72, 144, 288):
                if nr in existing_nrs:
                    continue
                if nr == N_r_prod and "Sky3s_RPA_WM" in profiles_out[pname]["runs"] and "Sky3s_RPA_noWM" in profiles_out[pname]["runs"]:
                    rw = profiles_out[pname]["runs"]["Sky3s_RPA_WM"]
                    rn = profiles_out[pname]["runs"]["Sky3s_RPA_noWM"]
                    rh = profiles_out[pname]["runs"].get("Sky3s_RPA_Horowitz")
                    rwr = profiles_out[pname]["runs"].get("Sky3s_RPA_WM_Recoil")
                else:
                    ts = time.time()
                    pr = build_profile(pname, n_r=nr)
                    geom = _build_ray_geometry(pr["r_cm"], n_core_rays=12)
                    tw = compute_opacity_table_on_profile(
                        pr, Eg_prod, "Sky3s", approx="RPA", include_wm=True,
                        n_mu=6, n_w=20, n_gl=20, use_e_interp=False, executor=pool,
                    )
                    rw = run_transport_model(pr, Eg_prod, dEg_prod, tw, geom=geom)
                    if pname in ("A", "B"):
                        tn = compute_opacity_table_on_profile(
                            pr, Eg_prod, "Sky3s", approx="RPA", include_wm=False,
                            n_mu=6, n_w=20, n_gl=20, use_e_interp=False, executor=pool,
                        )
                        rn = run_transport_model(pr, Eg_prod, dEg_prod, tn, R_g_ref_km=rw["R_g_km"], geom=geom)
                        dtabs = _derive_recoil_wm_tables(pr, Eg_prod, tw, tn)
                        rh = run_transport_model(pr, Eg_prod, dEg_prod, dtabs["horowitz"], R_g_ref_km=rw["R_g_km"], geom=geom)
                        rwr = run_transport_model(pr, Eg_prod, dEg_prod, dtabs["wm_recoil"], R_g_ref_km=rw["R_g_km"], geom=geom)
                    else:
                        # Profile C is pure cooling (Q_gain = 0 identically); noWM already evaluated at N_r=144
                        rn, rh, rwr = rw, None, None
                    print(f"  [Sky3s conv Prof {pname} N_r={nr:3d} done in {time.time()-ts:.1f}s]", flush=True)
                existing_nrs[nr] = _pack_conv_row(nr, N_E_prod, rw, rn, res_hw=rh, res_wr=rwr)
                conv_sky3s[pname] = [existing_nrs[k] for k in sorted(existing_nrs)]
                checkpoint()
            print(f"\nSky3s_RPA radial convergence — Profile {pname} (N_E={N_E_prod}):", flush=True)
            for r in conv_sky3s[pname]:
                hw_str = f", Hor {r['wm_Horowitz_Q_gain_rel']*100:+6.2f}%" if "wm_Horowitz_Q_gain_rel" in r else ""
                print(f"  N_r={r['N_r']:3d}: L_e={r['L_nue']:6.2f} L_a={r['L_nuebar']:6.2f} L_x={r['L_nux']:6.2f} "
                      f"<E_x>={r['E_nux']:5.2f} | Q_gain={r['Q_gain']:6.3f} (WM-only {r['wm_Q_gain_rel']*100:+6.2f}%{hw_str}) "
                      f"Rg={r['R_g_km']:5.2f}", flush=True)

        # 4. Opacity quadrature check: (6, 20, 20) vs (8, 24, 24) on Profile A and C at N_r=144
        for pname in ("A", "C"):
            if pname not in quad_check:
                pr = build_profile(pname, n_r=N_r_prod)
                geom = _build_ray_geometry(pr["r_cm"], n_core_rays=12)
                tab_hi = compute_opacity_table_on_profile(
                    pr, Eg_prod, "Sky3s", approx="RPA", include_wm=True,
                    n_mu=8, n_w=24, n_gl=24, use_e_interp=False, executor=pool,
                )
                res_hi = run_transport_model(pr, Eg_prod, dEg_prod, tab_hi, geom=geom)
                res_lo = profiles_out[pname]["runs"]["Sky3s_RPA_WM"]
                quad_check[pname] = {
                    "lo_6_20_20": {
                        "L_nue": res_lo["flavors"]["nue"]["L_51"],
                        "L_nuebar": res_lo["flavors"]["nuebar"]["L_51"],
                        "L_nux": res_lo["flavors"]["nux"]["L_51"],
                        "Q_gain": res_lo["Q_gain_51"],
                    },
                    "hi_8_24_24": {
                        "L_nue": res_hi["flavors"]["nue"]["L_51"],
                        "L_nuebar": res_hi["flavors"]["nuebar"]["L_51"],
                        "L_nux": res_hi["flavors"]["nux"]["L_51"],
                        "Q_gain": res_hi["Q_gain_51"],
                    },
                }
                checkpoint()

        # 5. Direct differential convergence check: SLy4 vs Sky3s on Profile C at N_r=288
        if not sly4_c_288:
            ts = time.time()
            pr_c288 = build_profile("C", n_r=288)
            geom_c288 = _build_ray_geometry(pr_c288["r_cm"], n_core_rays=12)
            tab_sly4_288 = compute_opacity_table_on_profile(
                pr_c288, Eg_prod, "SLy4", approx="RPA", include_wm=True,
                n_mu=6, n_w=20, n_gl=20, use_e_interp=False, executor=pool,
            )
            res_sly4_288 = run_transport_model(pr_c288, Eg_prod, dEg_prod, tab_sly4_288, geom=geom_c288)
            sky_288 = {r["N_r"]: r for r in conv_sky3s["C"]}[288]
            sky_144 = profiles_out["C"]["runs"]["Sky3s_RPA_WM"]["flavors"]
            sly_144 = profiles_out["C"]["runs"]["SLy4_RPA_WM"]["flavors"]
            sly_288 = res_sly4_288["flavors"]
            sly4_c_288 = {
                "N_r": 288,
                "N_E": N_E_prod,
                "SLy4_288": {
                    "L_nue": sly_288["nue"]["L_51"],
                    "L_nuebar": sly_288["nuebar"]["L_51"],
                    "L_nux": sly_288["nux"]["L_51"],
                    "E_nue": sly_288["nue"]["E_mean_MeV"],
                    "E_nuebar": sly_288["nuebar"]["E_mean_MeV"],
                    "E_nux": sly_288["nux"]["E_mean_MeV"],
                },
                "Sky3s_288": {
                    "L_nue": sky_288["L_nue"],
                    "L_nuebar": sky_288["L_nuebar"],
                    "L_nux": sky_288["L_nux"],
                    "E_nue": sky_288["E_nue"],
                    "E_nuebar": sky_288["E_nuebar"],
                    "E_nux": sky_288["E_nux"],
                },
                "rel_shift_144": {
                    "L_nue": (sly_144["nue"]["L_51"] - sky_144["nue"]["L_51"]) / sky_144["nue"]["L_51"],
                    "L_nuebar": (sly_144["nuebar"]["L_51"] - sky_144["nuebar"]["L_51"]) / sky_144["nuebar"]["L_51"],
                    "L_nux": (sly_144["nux"]["L_51"] - sky_144["nux"]["L_51"]) / sky_144["nux"]["L_51"],
                },
                "rel_shift_288": {
                    "L_nue": (sly_288["nue"]["L_51"] - sky_288["L_nue"]) / sky_288["L_nue"],
                    "L_nuebar": (sly_288["nuebar"]["L_51"] - sky_288["L_nuebar"]) / sky_288["L_nuebar"],
                    "L_nux": (sly_288["nux"]["L_51"] - sky_288["L_nux"]) / sky_288["L_nux"],
                },
                "SLy4_144_to_288_rel": {
                    "L_nue": (sly_288["nue"]["L_51"] - sly_144["nue"]["L_51"]) / sly_144["nue"]["L_51"],
                    "L_nuebar": (sly_288["nuebar"]["L_51"] - sly_144["nuebar"]["L_51"]) / sly_144["nuebar"]["L_51"],
                    "L_nux": (sly_288["nux"]["L_51"] - sly_144["nux"]["L_51"]) / sly_144["nux"]["L_51"],
                },
            }
            print(f"\nSLy4 vs Sky3s Profile C differential convergence ({time.time()-ts:.1f}s):", flush=True)
            for k in ("L_nue", "L_nuebar", "L_nux"):
                print(f"  {k:8s}: shift@144={sly4_c_288['rel_shift_144'][k]*100:+6.2f}%, "
                      f"shift@288={sly4_c_288['rel_shift_288'][k]*100:+6.2f}%, "
                      f"SLy4(144->288)={sly4_c_288['SLy4_144_to_288_rel'][k]*100:+6.3f}%", flush=True)
            checkpoint()

        # 6. All-radius full finite-T RPA check on Profiles A & B (rho_rpa_thresh = 0.0, zero 1e11 dilute cutoff):
        #    Evaluates full finite-T Lindhard+RPA+WM (including nucleon kinetic recoil and thermal motion)
        #    across all 144 shells from core through neutrinospheres and entire post-shock gain region.
        for pname in ("A", "B"):
            prof = build_profile(pname, n_r=N_r_prod)
            geom = _build_ray_geometry(prof["r_cm"], n_core_rays=12)
            runs = profiles_out[pname]["runs"]
            R_g_ref_km = runs["Sky3s_RPA_WM"]["R_g_km"]
            for tag, inc_wm in (("Sky3s_RPA_WM_fullR", True), ("Sky3s_RPA_noWM_fullR", False)):
                if tag in runs:
                    continue
                ts = time.time()
                tab = compute_opacity_table_on_profile(
                    prof, Eg_prod, "Sky3s", approx="RPA", include_wm=inc_wm, wm_mode="exact",
                    n_mu=6, n_w=20, n_gl=20, use_e_interp=False, rho_rpa_thresh=0.0, executor=pool,
                )
                res = run_transport_model(prof, Eg_prod, dEg_prod, tab, R_g_ref_km=R_g_ref_km, geom=geom)
                runs[tag] = res
                checkpoint()
                f = res["flavors"]
                print(
                    f"  [done {time.time()-ts:5.1f}s] Prof {pname} {tag:22s}: "
                    f"L_e={f['nue']['L_51']:6.2f} L_a={f['nuebar']['L_51']:6.2f} L_x={f['nux']['L_51']:6.2f} | "
                    f"Q_g={res['Q_gain_51']:6.3f} (refR={res['Q_gain_refR_51']:6.3f}) Rg={res['R_g_km']:5.2f}",
                    flush=True,
                )

    checkpoint()
    print(f"\nSaved {ckpt_path} in {round(time.time() - t0, 2)} s", flush=True)


if __name__ == "__main__":
    main()
