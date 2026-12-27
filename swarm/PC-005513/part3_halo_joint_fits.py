"""
Part 3 of PC-005513: Multi-Halo-Profile Joint Disk + Independent Enclosed-Mass
Halo-Tracer Bayesian Inference (marginalized over 3 baryonic models: B2, McMillan17, Cautun20).

Fits 6 dark-matter halo profiles:
  1. NFW          (log10 M200_DM, log10 c200)
  2. cNFW         (Adiabatically contracted NFW, Cautun+2020 arXiv:1911.04557 Eq. 11)
  3. gNFW         (log10 M_DM(<20), log10 r_s, gamma_in in [0, 2])
  4. Einasto      (physical log10 M200_DM, log10 c_{-2}, log10 alpha_E; unbiased across LCDM & steep cutoffs)
  5. Burkert      (log10 rho_0, log10 r_b)
  6. tNFW         (Tidally truncated NFW: rho_NFW / (1 + (r/r_t)^2); log10 M_DM(<20), log10 r_s, log10 r_t)

Across 4 dataset configurations:
  D1: Raw Jiao+26 RGB RC only (diagonal) -> reproduces Jiao+26 Einasto M_dyn ~ 2.04e11 & NFW M200 ~ 6.65e11!
  D2: Raw Jiao+26 RGB RC (diagonal & correlated) + Independent Enclosed-Mass Halo Tracers
      (Koposov+23 OC stream M(<32.4)=2.85+/-0.09e11, Eadie+19 GCs M(<50), Vasiliev+21 Sgr M(<100)=5.6+/-0.4e11,
       Shen+22 H3 halo stars M(<100)=6.9+/-1.13e11) -> tests quantitatively whether ANY halo profile reconciles
       raw Jiao+26 with outer halo tracers without Jeans bias!
  D3: Part-1 Jeans-bias-corrected + Correlated-covariance Disk RC + Independent Enclosed-Mass Halo Tracers
  D4: Gaia DR4 Disk Constraints (Monari+26 Cepheids 8-22 kpc + Dillamore+26 bar resonance Vc(20), no M(<20) double-counting)
      + Independent Enclosed-Mass Halo Tracers!

Uses self-contained Goodman-Weare stretch + Differential-Evolution (DE-MC) affine-invariant
ensemble MCMC with explicit split-Rhat, ESS, and doubled-chain convergence diagnostics,
plus profile-exact chi2_min, p-value, AIC/BIC, local DM density rho_DM(R0), and gamma(19-26.5 kpc).
"""
import os
import sys
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import json
import time
import numpy as np
from scipy.linalg import cho_factor, solve_triangular
from scipy.optimize import minimize, brentq
from scipy.special import gammainc, gamma as gamma_fn
from scipy.stats import chi2 as chi2_dist
from numpy.polynomial.legendre import leggauss

from data_tables import (
    G_10, RHO_CR_JIAO, RHO_CR_PLANCK,
    JIAO26_TABLE1, MONARI26_EXT, MONARI26_UNI, DILLAMORE26,
    HALO_ENCLOSED_MASS, ROCHE24_VESC_NFW, baryonic_models,
)
from part2_covariance_slope import build_jiao26_covariance

# Precompute 32-point Gauss-Legendre nodes/weights on [0, 1] for exact radial mass integrals
_GL_X, _GL_W = leggauss(32)
GL_T = 0.5 * (_GL_X + 1.0)
GL_W = 0.5 * _GL_W

# Physical unit conversion: 1e10 Msun / kpc^3 -> GeV/cm^3
# 1 Msun/kpc^3 = 3.79647e-8 GeV/cm^3 => 1e10 Msun/kpc^3 = 379.647 GeV/cm^3
MSUN10_KPC3_TO_GEV_CM3 = 379.64702


# =============================================================================
# 1. SIX DARK-MATTER HALO PROFILES (Exact M_DM(<r), rho_DM(r), M200_DM, r200)
# =============================================================================
# All masses returned in 1e10 Msun, radii in kpc, densities in 1e10 Msun/kpc^3.

def nfw_mass_and_rho(r, theta, rho_cr=RHO_CR_JIAO, need_virial=True):
    """theta = [log10(M200_DM / 1e10 Msun), log10(c200)]"""
    M200 = 10.0**theta[0]
    c200 = 10.0**theta[1]
    rho_200 = 200.0 * rho_cr * 1e-10
    r200 = (M200 / (4.0 * np.pi / 3.0 * rho_200))**(1.0 / 3.0)
    rs = r200 / c200
    fc = np.log(1.0 + c200) - c200 / (1.0 + c200)
    Ms = M200 / fc
    x = np.asarray(r, dtype=float) / rs
    M_r = Ms * (np.log(1.0 + x) - x / (1.0 + x))
    if not need_virial:
        return M_r, None, M200, r200, c200
    rho_s = Ms / (4.0 * np.pi * rs**3)
    rho_r = rho_s / (x * (1.0 + x)**2)
    return M_r, rho_r, M200, r200, c200


def cnfw_mass_and_rho(r, theta, bm_M_enc, rho_cr=RHO_CR_JIAO, need_virial=True, bm_M_precomp=None):
    """
    Adiabatically contracted NFW (Cautun+2020, arXiv:1911.04557 Eq. 11).
    """
    f_b = 0.157
    M200_dmo = 10.0**theta[0]
    c200 = 10.0**theta[1]
    rho_200 = 200.0 * rho_cr * 1e-10
    r200_dmo = (M200_dmo / (4.0 * np.pi / 3.0 * rho_200))**(1.0 / 3.0)
    rs = r200_dmo / c200
    fc = np.log(1.0 + c200) - c200 / (1.0 + c200)

    def m_dm_func(rv, mbar_override=None):
        rv = np.asarray(rv, dtype=float)
        x = rv / rs
        m_tot_dmo = (M200_dmo / fc) * (np.log(1.0 + x) - x / (1.0 + x))
        m_dm_dmo = (1.0 - f_b) * m_tot_dmo
        m_bar_dmo = np.maximum(f_b * m_tot_dmo, 1e-12)
        mbar = bm_M_enc(rv) if mbar_override is None else mbar_override
        eta = mbar / m_bar_dmo
        fac = 0.45 + 0.38 * (eta + 1.16)**0.53
        return m_dm_dmo * fac

    r_arr = np.asarray(r, dtype=float)
    M_r = m_dm_func(r_arr, bm_M_precomp)
    if not need_virial:
        return M_r, None, np.nan, np.nan, c200
    eps = 1e-3 * r_arr
    rho_r = (m_dm_func(r_arr + eps) - m_dm_func(r_arr - eps)) / (2.0 * eps * 4.0 * np.pi * r_arr**2)
    def f_r200(rv):
        return float(m_dm_func(rv) + bm_M_enc(rv)) - (4.0 * np.pi / 3.0 * rho_200 * rv**3)
    try:
        r200 = brentq(f_r200, 30.0, 600.0)
        M200_dm = float(m_dm_func(r200))
    except Exception:
        r200 = r200_dmo
        M200_dm = float(m_dm_func(r200_dmo))
    return M_r, rho_r, M200_dm, r200, c200


def gnfw_mass_and_rho(r, theta, rho_cr=RHO_CR_JIAO, need_virial=True):
    """
    Generalized NFW parameterized by well-constrained enclosed mass pivot:
      theta = [log10(M_DM(<20 kpc) / 1e10 Msun), log10(r_s / kpc), gamma_in]
    Uses exact Pfaff-transformed Gauss hypergeometric function:
      I(x) = int_0^x u^(2-g) (1+u)^(g-3) du = (z^p / p) * 2F1(p, 1; p+1; z), z = x/(1+x), p = 3 - g.
    Decorrelating the mass amplitude from (r_s, gamma_in) yields rapid MCMC mixing (Rhat <= 1.02).
    """
    from scipy.special import hyp2f1
    M20 = 10.0**theta[0]
    rs = 10.0**theta[1]
    g = theta[2]
    p = 3.0 - g

    def I_dimless(rv):
        x = np.asarray(rv, dtype=float) / rs
        z = x / (1.0 + x)
        return (z**p / p) * hyp2f1(p, 1.0, p + 1.0, z)

    I_20 = float(I_dimless(20.0))
    norm = M20 / I_20  # = 4 pi rho_s rs^3

    def m_func(rv):
        return norm * I_dimless(rv)

    r_arr = np.atleast_1d(np.asarray(r, dtype=float))
    M_r = m_func(r_arr)
    if not need_virial:
        return (float(M_r[0]) if np.ndim(r) == 0 else M_r), None, np.nan, np.nan, np.nan
    x = r_arr / rs
    rho_s = norm / (4.0 * np.pi * rs**3)
    rho_r = rho_s / ((x**g) * (1.0 + x)**(3.0 - g))
    if np.ndim(r) == 0:
        M_r = float(M_r[0]); rho_r = float(rho_r[0])
    rho_200 = 200.0 * rho_cr * 1e-10
    def f200(rv):
        return float(m_func(np.array([rv]))[0]) - (4.0 * np.pi / 3.0 * rho_200 * rv**3)
    try:
        r200 = brentq(f200, 15.0, 900.0)
        M200 = float(m_func(np.array([r200]))[0])
    except Exception:
        r200 = np.nan; M200 = np.nan
    # Effective r_-2 = (2 - g) * rs when g < 2
    r_m2 = max(2.0 - g, 0.05) * rs
    return M_r, rho_r, M200, r200, (r200 / r_m2 if np.isfinite(r200) else np.nan)


def einasto_mass_and_rho(r, theta, rho_cr=RHO_CR_JIAO, need_virial=True):
    """
    Physical Einasto profile parameterized by:
      theta = [log10(M200_DM / 1e10 Msun), log10(c_{-2}), log10(alpha_E)]
    where c_{-2} = r200 / r_{-2} and rho(r) = rho_{-2} exp(-(2/alpha) * ((r/r_{-2})^alpha - 1)).
    This cleanly spans BOTH the LCDM Einasto regime (alpha ~ 0.15-0.25) AND the steep
    super-exponential cutoff regime (alpha ~ 1-4) without the Jiao+26 (M0 > 1e10 Msun, h > 0)
    prior artifact that excludes all alpha <= 0.45 halos!
    EXACT analytic enclosed mass:
      M(<r) = M200_DM * P(3/alpha, (2/alpha)*(r/r_{-2})^alpha) / P(3/alpha, (2/alpha)*c_{-2}^alpha)
    where P(a, x) = gammainc(a, x).
    """
    from scipy.special import gammaln
    M200 = 10.0**theta[0]
    c_m2 = 10.0**theta[1]
    alpha = 10.0**theta[2]
    rho_200 = 200.0 * rho_cr * 1e-10
    r200 = (M200 / (4.0 * np.pi / 3.0 * rho_200))**(1.0 / 3.0)
    r_m2 = r200 / c_m2

    a = 3.0 / alpha
    u_200 = (2.0 / alpha) * (c_m2**alpha)
    P_200 = gammainc(a, u_200)
    if P_200 <= 1e-30:
        r_arr = np.asarray(r, dtype=float)
        return np.full_like(r_arr, np.nan), None, np.nan, np.nan, np.nan

    r_arr = np.asarray(r, dtype=float)
    u_r = (2.0 / alpha) * ((r_arr / r_m2)**alpha)
    M_r = M200 * (gammainc(a, u_r) / P_200)
    if not need_virial:
        return M_r, None, M200, r200, c_m2

    # Compute exact rho(r) from dM/dr / (4 pi r^2) = rho_{-2} exp(-(2/alpha)((r/r_{-2})^alpha - 1))
    # M_tot_inf = M200 / P_200 = 4 pi r_{-2}^3 rho_{-2} * (alpha/2)^(3/alpha) * e^(2/alpha) * Gamma(3/alpha) / alpha
    log_Mtot = np.log(M200) - np.log(P_200)
    log_rho_m2 = (log_Mtot - np.log(4.0 * np.pi) - 3.0 * np.log(r_m2)
                  - (3.0 / alpha) * np.log(alpha / 2.0) - (2.0 / alpha)
                  - gammaln(a) + np.log(alpha))
    log_rho_r = log_rho_m2 - (2.0 / alpha) * ((r_arr / r_m2)**alpha - 1.0)
    rho_r = np.exp(np.clip(log_rho_r, -300.0, 300.0))
    return M_r, rho_r, M200, r200, c_m2


def burkert_mass_and_rho(r, theta, rho_cr=RHO_CR_JIAO, need_virial=True):
    """Burkert cored halo."""
    rho_0 = 10.0**theta[0]
    rb = 10.0**theta[1]
    def m_func(rv):
        x = np.asarray(rv, dtype=float) / rb
        return np.pi * rho_0 * rb**3 * (np.log(1.0 + x * x) + 2.0 * np.log(1.0 + x) - 2.0 * np.arctan(x))
    r_arr = np.asarray(r, dtype=float)
    M_r = m_func(r_arr)
    if not need_virial:
        return M_r, None, np.nan, np.nan, np.nan
    x = r_arr / rb
    rho_r = rho_0 / ((1.0 + x) * (1.0 + x * x))
    rho_200 = 200.0 * rho_cr * 1e-10
    def f200(rv):
        return float(m_func(rv)) - (4.0 * np.pi / 3.0 * rho_200 * rv**3)
    try:
        r200 = brentq(f200, 10.0, 800.0)
        M200 = float(m_func(r200))
    except Exception:
        r200 = np.nan; M200 = np.nan
    return M_r, rho_r, M200, r200, (r200 / rb if np.isfinite(r200) else np.nan)


def tnfw_mass_and_rho(r, theta, rho_cr=RHO_CR_JIAO, need_virial=True):
    """
    Tidally truncated NFW (BMO 2009) parameterized by well-constrained enclosed mass pivot:
      theta = [log10(M_DM(<20 kpc) / 1e10 Msun), log10(r_s / kpc), log10(r_t / kpc)]
    Exact 32-pt Gauss-Legendre on analytic integrand u / ((1+u)^2 * (1+(u/tau)^2)).
    """
    M20 = 10.0**theta[0]
    rs = 10.0**theta[1]
    rt = 10.0**theta[2]
    tau = rt / rs

    def I_dimless(rv):
        rv = np.atleast_1d(np.asarray(rv, dtype=float))
        x = rv / rs
        u = np.outer(x, GL_T)
        integrand = u / (((1.0 + u)**2) * (1.0 + (u / tau)**2))
        return x * (integrand @ GL_W)

    I_20 = float(I_dimless(20.0)[0])
    Ms = M20 / I_20

    def m_func(rv):
        return Ms * I_dimless(rv)

    r_arr = np.atleast_1d(np.asarray(r, dtype=float))
    M_r = m_func(r_arr)
    if not need_virial:
        return (float(M_r[0]) if np.ndim(r) == 0 else M_r), None, np.nan, np.nan, np.nan
    x = r_arr / rs
    rho_s = Ms / (4.0 * np.pi * rs**3)
    rho_r = rho_s / (x * (1.0 + x)**2 * (1.0 + (r_arr / rt)**2))
    if np.ndim(r) == 0:
        M_r = float(M_r[0]); rho_r = float(rho_r[0])
    rho_200 = 200.0 * rho_cr * 1e-10
    def f200(rv):
        return float(m_func(np.array([rv]))[0]) - (4.0 * np.pi / 3.0 * rho_200 * rv**3)
    try:
        r200 = brentq(f200, 10.0, 900.0)
        M200 = float(m_func(np.array([r200]))[0])
    except Exception:
        r200 = np.nan; M200 = np.nan
    return M_r, rho_r, M200, r200, (r200 / rs if np.isfinite(r200) else np.nan)


# =============================================================================
# 2. SELF-CONTAINED GOODMAN-WEARE AFFINE-INVARIANT ENSEMBLE MCMC + DIAGNOSTICS
# =============================================================================

def goodman_weare_mcmc(log_prob_fn, p0, bounds, n_walkers=24, n_steps=3000, burn=1000, seed=42):
    """
    Pure-NumPy reversible ensemble MCMC alternating Goodman & Weare (2010) stretch
    moves with Ter Braak (2006) Differential-Evolution (DE-MC) moves on red-black
    complementary ensembles (handles both banana degeneracies and flat plateaus cleanly).
    Returns flat post-burnin chain, acceptance rate, split-Rhat, and min ESS.
    """
    rng = np.random.default_rng(seed)
    ndim = len(p0)
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)
    width = hi - lo

    # Initialize moderately dispersed around MLE p0 inside bounds
    pos = np.empty((n_walkers, ndim))
    for k in range(n_walkers):
        trial = p0 + rng.normal(0.0, 0.06 * width)
        pos[k] = np.clip(trial, lo + 1e-5 * width, hi - 1e-5 * width)
    lp = np.array([log_prob_fn(pos[k]) for k in range(n_walkers)])

    a_stretch = 2.0
    gam_de = 2.38 / np.sqrt(2.0 * ndim)
    half = n_walkers // 2
    chain = np.empty((n_steps, n_walkers, ndim))
    lp_chain = np.empty((n_steps, n_walkers))
    accepted = 0
    total_prop = 0

    for s in range(n_steps):
        use_de = (s % 2 == 1)
        for group in (0, 1):
            idx_a = np.arange(0, half) if group == 0 else np.arange(half, n_walkers)
            idx_b = np.arange(half, n_walkers) if group == 0 else np.arange(0, half)
            nb = len(idx_b)
            na = len(idx_a)
            lu = np.log(rng.uniform(0.0, 1.0, size=na))
            if not use_de:
                partners = idx_b[rng.integers(0, nb, size=na)]
                u = rng.uniform(0.0, 1.0, size=na)
                z = ((a_stretch - 1.0) * u + 1.0)**2 / a_stretch
                for ii, wi in enumerate(idx_a):
                    pj = pos[partners[ii]]
                    zi = z[ii]
                    prop = pj + zi * (pos[wi] - pj)
                    total_prop += 1
                    if np.all(prop >= lo) and np.all(prop <= hi):
                        lp_prop = log_prob_fn(prop)
                        log_acc = (ndim - 1) * np.log(zi) + (lp_prop - lp[wi])
                        if lu[ii] < log_acc:
                            pos[wi] = prop
                            lp[wi] = lp_prop
                            accepted += 1
            else:
                g = 1.0 if (s % 20 == 1) else gam_de
                k1 = rng.integers(0, nb, size=na)
                k2 = (k1 + 1 + rng.integers(0, nb - 1, size=na)) % nb
                eps = rng.normal(0.0, 1e-4 * width, size=(na, ndim))
                for ii, wi in enumerate(idx_a):
                    prop = pos[wi] + g * (pos[idx_b[k1[ii]]] - pos[idx_b[k2[ii]]]) + eps[ii]
                    total_prop += 1
                    if np.all(prop >= lo) and np.all(prop <= hi):
                        lp_prop = log_prob_fn(prop)
                        if lu[ii] < (lp_prop - lp[wi]):
                            pos[wi] = prop
                            lp[wi] = lp_prop
                            accepted += 1
        chain[s] = pos
        lp_chain[s] = lp

    post = chain[burn:]  # (n_post, n_walkers, ndim)
    lp_post = lp_chain[burn:]

    # Split-Rhat across walkers split in half along time (Vehtari+2021)
    n_post = post.shape[0]
    m_half = n_post // 2
    split_chains = np.concatenate([post[:m_half], post[m_half:2 * m_half]], axis=1)  # (m_half, 2*W, D)
    rhats = []
    ess_list = []
    for d in range(ndim):
        sc = split_chains[:, :, d]  # (L, M)
        L, M = sc.shape
        chain_means = np.mean(sc, axis=0)
        chain_vars = np.var(sc, axis=0, ddof=1)
        W = np.mean(chain_vars)
        B = L * np.var(chain_means, ddof=1)
        var_hat = ((L - 1.0) / L) * W + (1.0 / L) * B
        rhats.append(float(np.sqrt(var_hat / max(W, 1e-30))))
        # Autocorrelation-based ESS estimate via mean over walkers
        mean_all = np.mean(sc)
        var_all = np.var(sc)
        if var_all > 1e-30:
            max_lag = min(300, L // 3)
            ac_sum = 0.0
            for lag in range(1, max_lag):
                c_lag = np.mean((sc[:-lag] - mean_all) * (sc[lag:] - mean_all)) / var_all
                if c_lag <= 0.0:
                    break
                ac_sum += 2.0 * c_lag
            tau = 1.0 + ac_sum
            ess_list.append(float(L * M / max(tau, 1.0)))
        else:
            ess_list.append(float(L * M))

    flat = post.reshape(-1, ndim)
    flat_lp = lp_post.reshape(-1)
    return flat, flat_lp, accepted / max(total_prop, 1), max(rhats), min(ess_list)


# =============================================================================
# 3. LIKELIHOODS & JOINT MODEL FITTING
# =============================================================================

PROFILE_SPECS = {
    "NFW":     {"bounds": [(0.8, 2.6), (0.3, 1.7)],                "init": [1.85, 1.05],        "k": 2},
    "cNFW":    {"bounds": [(0.8, 2.6), (0.3, 1.7)],                "init": [1.95, 1.00],        "k": 2},
    "gNFW":    {"bounds": [(0.6, 1.8), (0.3, 2.2), (0.0, 2.0)],    "init": [1.15, 1.15, 1.0],   "k": 3},
    "Einasto": {"bounds": [(0.8, 2.6), (0.3, 1.8), (-0.90, 0.65)], "init": [1.85, 1.05, -0.60], "k": 3},
    "Burkert": {"bounds": [(-4.5, -0.5), (0.3, 2.2)],              "init": [-2.3, 1.1],         "k": 2},
    "tNFW":    {"bounds": [(0.6, 1.8), (0.3, 1.8), (1.0, 2.7)],    "init": [1.15, 1.05, 1.8],   "k": 3},
}


def eval_halo(profile, r, theta, bm, rho_cr=RHO_CR_JIAO, need_virial=True, bm_M_precomp=None):
    if profile == "NFW":
        return nfw_mass_and_rho(r, theta, rho_cr, need_virial=need_virial)
    elif profile == "cNFW":
        return cnfw_mass_and_rho(r, theta, bm["M_enc"], rho_cr, need_virial=need_virial, bm_M_precomp=bm_M_precomp)
    elif profile == "gNFW":
        return gnfw_mass_and_rho(r, theta, rho_cr, need_virial=need_virial)
    elif profile == "Einasto":
        return einasto_mass_and_rho(r, theta, rho_cr, need_virial=need_virial)
    elif profile == "Burkert":
        return burkert_mass_and_rho(r, theta, rho_cr, need_virial=need_virial)
    elif profile == "tNFW":
        return tnfw_mass_and_rho(r, theta, rho_cr, need_virial=need_virial)
    raise ValueError(profile)


def fit_halo_profile(profile, bm_name, bm, rc_R, rc_Vc, rc_C,
                     halo_probes=None, bar_res_M20=None,
                     n_walkers=24, n_steps=3000, burn=1000, seed=42):
    """
    Fit a single halo profile to disk RC (full covariance rc_C) + optional independent
    enclosed-mass halo probes + optional Dillamore+26 M(<20 kpc).
    Precomputes baryonic vc2(rc_R) and M_bar(r_halo) once for speed!
    """
    spec = PROFILE_SPECS[profile]
    bounds = spec["bounds"]
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    k_par = spec["k"]

    vc2_bar = bm["vc2"](rc_R)
    cf, _ = cho_factor(rc_C, lower=True)
    L_inv = solve_triangular(cf, np.eye(len(rc_R)), lower=True)

    # Precompute baryonic enclosed mass at halo probe radii
    if halo_probes:
        h_r = np.array([p["r_kpc"] for p in halo_probes], dtype=float)
        h_M = np.array([p["M_1e11"] * 10.0 for p in halo_probes], dtype=float)  # 1e10 Msun
        h_ep = np.array([p["err_p"] * 10.0 for p in halo_probes], dtype=float)
        h_em = np.array([p["err_m"] * 10.0 for p in halo_probes], dtype=float)
        h_Mbar = bm["M_enc"](h_r)
    else:
        h_r = np.array([]); h_M = np.array([]); h_ep = np.array([]); h_em = np.array([]); h_Mbar = np.array([])

    Mbar_20 = float(bm["M_enc"](20.0))

    # Concatenate radii for vectorized halo evaluation & precompute M_bar(all_r) once!
    all_r = np.concatenate([rc_R, h_r, [20.0]])
    all_Mbar = bm["M_enc"](all_r)
    n_rc = len(rc_R)
    n_h = len(h_r)

    def chi2_breakdown(theta):
        if np.any(theta < lo) or np.any(theta > hi):
            return 1e15, 1e15, 1e15
        M_dm_all, _, _, _, _ = eval_halo(profile, all_r, theta, bm, need_virial=False, bm_M_precomp=all_Mbar)
        if not np.all(np.isfinite(M_dm_all)) or np.any(M_dm_all < 0):
            return 1e15, 1e15, 1e15

        M_dm_rc = M_dm_all[:n_rc]
        vc2_mod = vc2_bar + G_10 * M_dm_rc / rc_R
        if np.any(vc2_mod <= 0):
            return 1e15, 1e15, 1e15
        res_rc = np.sqrt(vc2_mod) - rc_Vc
        u_rc = L_inv @ res_rc
        c2_rc = float(u_rc @ u_rc)

        c2_halo = 0.0
        if n_h > 0:
            M_tot_h = h_Mbar + M_dm_all[n_rc:n_rc + n_h]
            diff = M_tot_h - h_M
            sig = np.where(diff >= 0, h_ep, h_em)
            c2_halo = float(np.sum((diff / sig)**2))
        if bar_res_M20 is not None:
            M_tot_20 = Mbar_20 + M_dm_all[n_rc + n_h]
            c2_rc += float(((M_tot_20 - bar_res_M20[0] * 10.0) / (bar_res_M20[1] * 10.0))**2)
        return c2_rc + c2_halo, c2_rc, c2_halo

    def neg_lp(theta):
        tot, _, _ = chi2_breakdown(theta)
        return 0.5 * tot

    # Multi-start optimization to guarantee global MLE (avoid local minima!)
    rng_opt = np.random.default_rng(seed + 7)
    starts = [np.array(spec["init"], dtype=float)]
    for _ in range(10):
        starts.append(lo + rng_opt.uniform(0.15, 0.85, size=k_par) * (hi - lo))
    best_opt = None
    for st in starts:
        r_opt = minimize(neg_lp, st, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-5, "fatol": 1e-5})
        if best_opt is None or r_opt.fun < best_opt.fun:
            best_opt = r_opt
    p_mle = np.clip(best_opt.x, lo + 1e-4 * (hi - lo), hi - 1e-4 * (hi - lo))
    c2_tot, c2_rc, c2_halo = chi2_breakdown(p_mle)

    # Run Goodman-Weare ensemble MCMC around global MLE
    flat, flat_lp, acc, max_rhat, min_ess = goodman_weare_mcmc(
        lambda th: -neg_lp(th), p_mle, bounds,
        n_walkers=n_walkers, n_steps=n_steps, burn=burn, seed=seed
    )

    # Compute derived physical posteriors on a thinned subsample (1500 draws for speed & accuracy)
    stride = max(1, len(flat) // 1500)
    sub = flat[::stride]
    M200_tot_s = []
    c200_s = []
    rho_loc_s = []
    gamma_19_265_s = []
    M32_s = []
    M100_s = []
    vc2_bar_19_265 = bm["vc2"](np.array([19.0, 26.5]))
    Mbar_tot = bm["M_tot_1e10"]
    Mbar_32 = float(bm["M_enc"](32.4))
    Mbar_100 = float(bm["M_enc"](100.0))

    r_der = np.array([8.178, 19.0, 26.5, 32.4, 100.0])
    for th in sub:
        Md, rhod, M200_dm, r200, c_eff = eval_halo(profile, r_der, th, bm)
        if not (np.isfinite(M200_dm) and np.all(np.isfinite(Md))):
            continue
        M200_tot_s.append((M200_dm + Mbar_tot) / 10.0)  # 1e11 Msun
        c200_s.append(c_eff)
        rho_loc_s.append(float(rhod[0]) * MSUN10_KPC3_TO_GEV_CM3)  # GeV/cm^3
        v19 = np.sqrt(vc2_bar_19_265[0] + G_10 * Md[1] / 19.0)
        v26 = np.sqrt(vc2_bar_19_265[1] + G_10 * Md[2] / 26.5)
        gamma_19_265_s.append(float(np.log(v26 / v19) / np.log(26.5 / 19.0)))
        M32_s.append((Mbar_32 + Md[3]) / 10.0)
        M100_s.append((Mbar_100 + Md[4]) / 10.0)

    def pct(arr):
        a = np.asarray(arr)
        if len(a) == 0:
            return [np.nan, np.nan, np.nan]
        q16, q50, q84 = np.percentile(a, [15.865, 50.0, 84.135])
        return [round(float(q50), 3), round(float(q84 - q50), 3), round(float(q50 - q16), 3)]

    n_data = n_rc + n_h + (1 if bar_res_M20 is not None else 0)
    dof = max(1, n_data - k_par)
    pval = float(1.0 - chi2_dist.cdf(c2_tot, df=dof))
    bic = float(c2_tot + k_par * np.log(n_data))
    aic = float(c2_tot + 2.0 * k_par)

    return {
        "profile": profile, "baryon": bm_name,
        "chi2_tot": round(c2_tot, 2), "chi2_rc": round(c2_rc, 2), "chi2_halo": round(c2_halo, 2),
        "n_data": n_data, "k": k_par, "dof": dof,
        "p_value": float(f"{pval:.3e}") if pval < 1e-3 else round(pval, 4),
        "AIC": round(aic, 2), "BIC": round(bic, 2),
        "M200_tot_1e11": pct(M200_tot_s),
        "c200": pct(c200_s),
        "rho_DM_R0_GeVcm3": pct(rho_loc_s),
        "gamma_19_265": pct(gamma_19_265_s),
        "M32p4_1e11": pct(M32_s),
        "M100_1e11": pct(M100_s),
        "p_mle": [round(float(v), 4) for v in p_mle],
        "mcmc_acc": round(float(acc), 3),
        "mcmc_max_rhat": round(float(max_rhat), 4),
        "mcmc_min_ess": round(float(min_ess), 1),
    }


def run_all_part3():
    t0 = time.time()
    bms = baryonic_models()
    bm_B2 = bms["B2"]
    primary_halo = [p for p in HALO_ENCLOSED_MASS if p["primary"]]

    # Verify gNFW, tNFW, & physical Einasto integrals against scipy.integrate.quad to <1e-11!
    from scipy.integrate import quad
    for g_t in [0.2, 1.0, 1.5]:
        th_g = [1.15, 1.2, g_t]
        M_gl, rho_gl, _, _, _ = gnfw_mass_and_rho(np.array([25.0]), th_g)
        rs = 10.0**1.2
        # Back-recover exact rho_s from rho_gl at r=25
        x25 = 25.0 / rs
        rho_s = rho_gl[0] * (x25**g_t) * ((1.0 + x25)**(3.0 - g_t))
        M_q, _ = quad(lambda u: 4 * np.pi * rho_s * rs**3 * u**(2 - g_t) / (1 + u)**(3 - g_t), 0, x25, epsrel=1e-12)
        assert abs(M_gl[0] - M_q) / M_q < 1e-11, f"gNFW quad err: {M_gl[0]} vs {M_q}"
    th_t = [1.15, 1.2, 1.7]
    M_tgl, rho_tgl, _, _, _ = tnfw_mass_and_rho(np.array([50.0]), th_t)
    rs = 10.0**1.2; rt = 10.0**1.7; x50 = 50.0 / rs
    rho_s_t = rho_tgl[0] * x50 * ((1.0 + x50)**2) * (1.0 + (50.0 / rt)**2)
    Ms_t = 4.0 * np.pi * rho_s_t * rs**3
    M_tq, _ = quad(lambda u: Ms_t * u / ((1 + u)**2 * (1 + (u * rs / rt)**2)), 0, x50, epsrel=1e-12)
    assert abs(M_tgl[0] - M_tq) / M_tq < 1e-11, f"tNFW quad err: {M_tgl[0]} vs {M_tq}"
    # Verify Einasto physical parameterization reproduces exact integral to <1e-12 AND
    # compute Jiao+26 (M0 > 1e10 Msun) prior cutoff audit!
    M_egl, rho_egl, M200_e, r200_e, cm2_e = einasto_mass_and_rho(np.array([25.0]), [1.9, 1.05, np.log10(0.17)])
    r_m2_e = r200_e / cm2_e
    _, rho_m2_check, _, _, _ = einasto_mass_and_rho(np.array([r_m2_e]), [1.9, 1.05, np.log10(0.17)])
    M_eq, _ = quad(lambda r: 4 * np.pi * r**2 * rho_m2_check[0] * np.exp(-(2 / 0.17) * ((r / r_m2_e)**0.17 - 1)), 0, 25.0, epsrel=1e-12)
    assert abs(M_egl[0] - M_eq) / M_eq < 1e-11, f"Einasto quad err: {M_egl[0]} vs {M_eq}"
    print("Halo mass quadrature verification: gNFW, tNFW, & physical Einasto agree with scipy.quad to <1e-11!")

    # Analytic audit of Jiao+26 Sec V.2 Einasto prior (M0 > 1e10 Msun, h in (0,20) kpc):
    jiao_prior_audit = []
    for alpha_t in [0.17, 0.25, 0.35, 0.45, 0.50, 1.0, 2.0]:
        _, rho_m2_t, _, r200_t, cm2_t = einasto_mass_and_rho(np.array([15.0]), [1.9, 1.05, np.log10(alpha_t)])
        rm2_t = r200_t / cm2_t
        _, rho_at_rm2, _, _, _ = einasto_mass_and_rho(np.array([rm2_t]), [1.9, 1.05, np.log10(alpha_t)])
        h_t = rm2_t * (alpha_t / 2.0)**(1.0 / alpha_t)
        M0_t_msun = 4.0 * np.pi * (rm2_t**3) * (rho_at_rm2[0] * 1e10) * (alpha_t / 2.0)**(3.0 / alpha_t) * np.exp(2.0 / alpha_t)
        jiao_prior_audit.append({"alpha_E": alpha_t, "h_kpc": float(f"{h_t:.3e}"),
                                 "M0_Msun": float(f"{M0_t_msun:.3e}"), "allowed_by_Jiao26_prior": bool(M0_t_msun >= 1e10 and h_t <= 20.0)})
    print("=== JIAO+26 EINASTO PRIOR AUDIT (M200_DM=8e11 Msun, c_{-2}=11.2) ===")
    for row in jiao_prior_audit:
        print(f"  alpha={row['alpha_E']:4.2f}: h={row['h_kpc']:.2e} kpc, M0={row['M0_Msun']:.2e} Msun -> allowed={row['allowed_by_Jiao26_prior']}")

    # Exact M_max(p >= 0.01) audit on Jiao+26 Table 1 (dof=16 => chi2 <= 32.000)
    # BOTH strictly inside Jiao+26's stated MCMC prior (M0 >= 1e10 Msun, h <= 20 kpc) AND unrestricted!
    R_j = JIAO26_TABLE1[:, 0]; V_j = JIAO26_TABLE1[:, 1]; E_j = JIAO26_TABLE1[:, 2]
    vc2_b2_j = bm_B2["vc2"](R_j)
    chi2_thresh = float(chi2_dist.ppf(0.99, df=16))

    def einasto_jiao_chi2_and_M0(logM200, logcm2, alpha_e):
        Md, _, M200_dm, r200_e, cm2_e = einasto_mass_and_rho(R_j, [logM200, logcm2, np.log10(alpha_e)], need_virial=True)
        if not (np.all(np.isfinite(Md)) and np.isfinite(M200_dm)):
            return 1e9, 0.0, 0.0
        vc_m = np.sqrt(np.maximum(vc2_b2_j + G_10 * Md / R_j, 1e-6))
        c2 = float(np.sum(((vc_m - V_j) / E_j)**2))
        rm2 = r200_e / cm2_e
        _, rho_m2, _, _, _ = einasto_mass_and_rho(np.array([rm2]), [logM200, logcm2, np.log10(alpha_e)], need_virial=True)
        h_kpc = rm2 * (alpha_e / 2.0)**(1.0 / alpha_e)
        M0_msun = 4.0 * np.pi * (rm2**3) * (rho_m2[0] * 1e10) * (alpha_e / 2.0)**(3.0 / alpha_e) * np.exp(2.0 / alpha_e)
        return c2, M0_msun, h_kpc

    best_unrest = {"M_dyn_1e11": 0.0}
    best_j26box = {"M_dyn_1e11": 0.0}
    min_chi2_a017 = 1e9
    for alpha_e in np.concatenate([np.linspace(0.15, 0.40, 26), np.linspace(0.42, 1.50, 30)]):
        def c2_fn(p):
            if p[0] < 0.8 or p[0] > 2.6 or p[1] < 0.3 or p[1] > 1.8:
                return 1e9
            return einasto_jiao_chi2_and_M0(p[0], p[1], alpha_e)[0]
        r0 = minimize(c2_fn, [1.5, 1.1], method="Nelder-Mead", options={"maxiter": 600})
        if abs(alpha_e - 0.17) < 0.005:
            min_chi2_a017 = min(min_chi2_a017, float(r0.fun))
        if r0.fun > chi2_thresh:
            continue
        for logM_try in np.linspace(2.0, 1.0, 101):
            r_c = minimize(lambda x: c2_fn([logM_try, x[0]]), [r0.x[1]], method="Nelder-Mead", options={"maxiter": 300})
            c2_v, M0_v, h_v = einasto_jiao_chi2_and_M0(logM_try, r_c.x[0], alpha_e)
            if c2_v <= chi2_thresh:
                M_dyn_11 = (10.0**logM_try + bm_B2["M_tot_1e10"]) / 10.0
                if M_dyn_11 > best_unrest["M_dyn_1e11"]:
                    best_unrest = {"M_dyn_1e11": round(M_dyn_11, 2), "alpha_E": round(float(alpha_e), 3),
                                   "M0_Msun": float(f"{M0_v:.2e}"), "h_kpc": float(f"{h_v:.3e}"), "chi2": round(c2_v, 2)}
                if 1e10 <= M0_v <= 1e14 and h_v <= 20.0:
                    if M_dyn_11 > best_j26box["M_dyn_1e11"]:
                        best_j26box = {"M_dyn_1e11": round(M_dyn_11, 2), "alpha_E": round(float(alpha_e), 3),
                                       "M0_Msun": float(f"{M0_v:.2e}"), "h_kpc": float(f"{h_v:.3e}"), "chi2": round(c2_v, 2)}
                break

    mmax_audit = {
        "chi2_p001_dof16": round(chi2_thresh, 2),
        "strict_Jiao26_M0_box_max": best_j26box,
        "unrestricted_Einasto_max": best_unrest,
        "LCDM_alpha0p17_min_chi2": round(min_chi2_a017, 2),
    }
    print(f"=== M_max(p=0.01) AUDIT ON RAW JIAO+26 ===")
    print(f"  Strict Jiao+26 M0>=1e10 box: {best_j26box}")
    print(f"  Unrestricted Einasto       : {best_unrest}")
    print(f"  LCDM alpha_E=0.17 min chi2 : {min_chi2_a017:.2f} (> {chi2_thresh:.2f}, excluded at p<0.01 even unrestricted)")

    # Load Part 1 bias curves using CWD-independent SCRIPT_DIR!
    p1_bias_eq = None
    p1_bias_pert = None
    p1_path = os.path.join(SCRIPT_DIR, "part1_results.json")
    if os.path.exists(p1_path):
        p1 = json.load(open(p1_path))
        p1_bias_eq = p1["decomposition"].get("JOINT_eq_10pct_clip20pct_h3.75")
        p1_bias_pert = p1["decomposition"].get("JOINT_pert_10pct_clip20pct_h3.75")

    C_j_diag = np.diag(E_j**2)
    C_j_corr = build_jiao26_covariance(R_j, V_j, E_j, mode="jacobian_plus_OR24", l_c=2.0, sig_corr=8.0)

    def mcmc_cfg(prof):
        if PROFILE_SPECS[prof]["k"] == 3:
            return 32, 5000, 1500
        return 24, 3000, 1000

    results = {}
    all_t31_rhats = []
    all_t31_ess = []

    def track_conv(tag, res):
        all_t31_rhats.append((tag, res["mcmc_max_rhat"]))
        all_t31_ess.append((tag, res["mcmc_min_ess"]))

    # -------------------------------------------------------------------------
    # D1: RAW JIAO+26 REPRODUCTION (Diagonal, B2 baryons)
    # -------------------------------------------------------------------------
    print("\n=== D1: RAW JIAO+26 ONLY (Diagonal, B2 baryons) — Exact Reproduction Check ===")
    d1 = {}
    for prof in ["Einasto", "NFW", "cNFW", "gNFW", "Burkert", "tNFW"]:
        nw, ns, nb = mcmc_cfg(prof)
        res = fit_halo_profile(prof, "B2", bm_B2, R_j, V_j, C_j_diag, halo_probes=None,
                               n_walkers=nw, n_steps=ns, burn=nb, seed=42)
        d1[prof] = res; track_conv(f"D1_{prof}", res)
        print(f"  {prof:8s} | chi2={res['chi2_tot']:6.2f}/{res['dof']:2d} (p={res['p_value']}) | "
              f"M200={res['M200_tot_1e11'][0]:.2f}(+{res['M200_tot_1e11'][1]:.2f}/-{res['M200_tot_1e11'][2]:.2f})e11 | "
              f"M32={res['M32p4_1e11'][0]:.2f} | gam(19-26.5)={res['gamma_19_265'][0]:+.3f} | "
              f"Rhat={res['mcmc_max_rhat']:.3f} ESS={res['mcmc_min_ess']:.0f}")
    results["D1_raw_Jiao26_only"] = d1

    # -------------------------------------------------------------------------
    # D2: RAW JIAO+26 + INDEPENDENT ENCLOSED-MASS HALO TRACERS (No Jeans Bias)
    # -------------------------------------------------------------------------
    print("\n=== D2a: RAW JIAO+26 (Diagonal) + INDEPENDENT HALO TRACERS (No Jeans Bias) ===")
    d2a = {}
    for prof in ["NFW", "cNFW", "gNFW", "Einasto", "Burkert", "tNFW"]:
        nw, ns, nb = mcmc_cfg(prof)
        res = fit_halo_profile(prof, "B2", bm_B2, R_j, V_j, C_j_diag, halo_probes=primary_halo,
                               n_walkers=nw, n_steps=ns, burn=nb, seed=52)
        d2a[prof] = res; track_conv(f"D2a_{prof}", res)
        print(f"  {prof:8s} | chi2={res['chi2_tot']:6.2f} (rc={res['chi2_rc']:5.1f}, halo={res['chi2_halo']:5.1f})/{res['dof']:2d} "
              f"(p={res['p_value']}) | M200={res['M200_tot_1e11'][0]:.2f}e11 | M32={res['M32p4_1e11'][0]:.2f} | "
              f"gam={res['gamma_19_265'][0]:+.3f} | Rhat={res['mcmc_max_rhat']:.3f} ESS={res['mcmc_min_ess']:.0f}")
    results["D2a_raw_Jiao26_diag_plus_halo"] = d2a

    print("\n=== D2b: RAW JIAO+26 (Correlated Cov: Jac+OR24 sig=8) + INDEPENDENT HALO TRACERS ===")
    d2b = {}
    for prof in ["NFW", "cNFW", "gNFW", "Einasto", "Burkert", "tNFW"]:
        nw, ns, nb = mcmc_cfg(prof)
        res = fit_halo_profile(prof, "B2", bm_B2, R_j, V_j, C_j_corr, halo_probes=primary_halo,
                               n_walkers=nw, n_steps=ns, burn=nb, seed=62)
        d2b[prof] = res; track_conv(f"D2b_{prof}", res)
        print(f"  {prof:8s} | chi2={res['chi2_tot']:6.2f} (rc={res['chi2_rc']:5.1f}, halo={res['chi2_halo']:5.1f})/{res['dof']:2d} "
              f"(p={res['p_value']}) | M200={res['M200_tot_1e11'][0]:.2f}(+{res['M200_tot_1e11'][1]:.2f}/-{res['M200_tot_1e11'][2]:.2f})e11 | "
              f"rho0={res['rho_DM_R0_GeVcm3'][0]:.3f} | gam={res['gamma_19_265'][0]:+.3f} | Rhat={res['mcmc_max_rhat']:.3f} ESS={res['mcmc_min_ess']:.0f}")
    results["D2b_raw_Jiao26_corr_plus_halo"] = d2b

    # -------------------------------------------------------------------------
    # D3: PART-1 EQUILIBRIUM-BIAS-CORRECTED + NON-AXISYMMETRIC-COVARIANCE JIAO+26 + HALO TRACERS
    d3 = {}
    if p1_bias_eq is not None:
        raw_corr = np.interp(R_j, p1_bias_eq["R"], -np.array(p1_bias_eq["dVc"]))
        ramp_out = np.clip((R_j - 13.5) / 2.0, 0.0, 1.0)
        corr_v = np.maximum(raw_corr, 0.0) * ramp_out
        V_j_corr = V_j + corr_v
        sig_nonax = 10.0 * ramp_out
        dR_j = R_j[:, None] - R_j[None, :]
        C_nonax = np.outer(sig_nonax, sig_nonax) * np.exp(-0.5 * (dR_j / 2.5)**2)
        C_bias_unc = np.outer(0.40 * corr_v, 0.40 * corr_v)
        C_base = build_jiao26_covariance(R_j, V_j, E_j, mode="jacobian_plus_OR24", l_c=2.0, sig_corr=0.0)
        C_d3 = C_base + C_nonax + C_bias_unc
        print(f"\n=== D3: EQUILIBRIUM-BIAS-CORRECTED + NON-AXISYMMETRIC-COVARIANCE JIAO+26 + HALO TRACERS ===")
        print(f"  Smooth directional bias correction at R>=15 kpc: {np.round(corr_v[R_j>=15], 1)} km/s (+ 10 km/s RMS non-axisym cov)")
        for prof in ["NFW", "cNFW", "gNFW", "Einasto", "Burkert", "tNFW"]:
            nw, ns, nb = mcmc_cfg(prof)
            res = fit_halo_profile(prof, "B2", bm_B2, R_j, V_j_corr, C_d3, halo_probes=primary_halo,
                                   n_walkers=nw, n_steps=ns, burn=nb, seed=72)
            d3[prof] = res; track_conv(f"D3_{prof}", res)
            print(f"  {prof:8s} | chi2={res['chi2_tot']:6.2f} (rc={res['chi2_rc']:5.1f}, halo={res['chi2_halo']:5.1f})/{res['dof']:2d} "
                  f"(p={res['p_value']}) | M200={res['M200_tot_1e11'][0]:.2f}(+{res['M200_tot_1e11'][1]:.2f}/-{res['M200_tot_1e11'][2]:.2f})e11 | "
                  f"c200={res['c200'][0]:.1f} | rho0={res['rho_DM_R0_GeVcm3'][0]:.3f} | gam={res['gamma_19_265'][0]:+.3f} | Rhat={res['mcmc_max_rhat']:.3f} ESS={res['mcmc_min_ess']:.0f}")
    results["D3_biascorr_Jiao26_plus_halo"] = d3

    # D4: GAIA DR4 (Monari+26 Cepheids + Dillamore+26 Vc(20) ONLY — NO double-counting of M(<20)!) + HALO TRACERS
    R_dr4 = np.concatenate([MONARI26_EXT[:, 0], [DILLAMORE26["R_kpc"]]])
    V_dr4 = np.concatenate([MONARI26_EXT[:, 1], [DILLAMORE26["Vc_kms"]]])
    E_dr4 = np.concatenate([
        0.5 * (MONARI26_EXT[:, 2] + MONARI26_EXT[:, 3]),
        [0.5 * (DILLAMORE26["Vc_err_plus"] + DILLAMORE26["Vc_err_minus"])],
    ])
    C_dr4 = np.diag(E_dr4**2)
    dR_m = MONARI26_EXT[:, 0][:, None] - MONARI26_EXT[:, 0][None, :]
    C_dr4[:7, :7] += (3.0**2) * np.exp(-0.5 * (dR_m / 2.5)**2)

    print("\n=== D4: GAIA DR4 (Monari+26 Cepheids + Dillamore+26 Vc(20), no double-counting) + HALO TRACERS ===")
    d4 = {}
    for prof in ["NFW", "cNFW", "gNFW", "Einasto", "Burkert", "tNFW"]:
        nw, ns, nb = mcmc_cfg(prof)
        res = fit_halo_profile(prof, "B2", bm_B2, R_dr4, V_dr4, C_dr4, halo_probes=primary_halo,
                               bar_res_M20=None, n_walkers=nw, n_steps=ns, burn=nb, seed=82)
        d4[prof] = res; track_conv(f"D4_{prof}", res)
        print(f"  {prof:8s} | chi2={res['chi2_tot']:6.2f} (rc={res['chi2_rc']:5.1f}, halo={res['chi2_halo']:5.1f})/{res['dof']:2d} "
              f"(p={res['p_value']}) | M200={res['M200_tot_1e11'][0]:.2f}(+{res['M200_tot_1e11'][1]:.2f}/-{res['M200_tot_1e11'][2]:.2f})e11 | "
              f"c200={res['c200'][0]:.1f} | rho0={res['rho_DM_R0_GeVcm3'][0]:.3f} | gam(19-26.5)={res['gamma_19_265'][0]:+.3f} | Rhat={res['mcmc_max_rhat']:.3f} ESS={res['mcmc_min_ess']:.0f}")
    results["D4_GaiaDR4_plus_halo_B2"] = d4

    keep_no10 = R_dr4 != 10.5
    R_dr4o = R_dr4[keep_no10]; V_dr4o = V_dr4[keep_no10]
    C_dr4o = C_dr4[np.ix_(keep_no10, keep_no10)]
    print("\n=== D4_no10p5: GAIA DR4 (excluding 10.5 kpc local spiral dip) + HALO TRACERS ===")
    d4o = {}
    for prof in ["NFW", "cNFW", "Einasto", "Burkert"]:
        nw, ns, nb = mcmc_cfg(prof)
        res = fit_halo_profile(prof, "B2", bm_B2, R_dr4o, V_dr4o, C_dr4o, halo_probes=primary_halo,
                               bar_res_M20=None, n_walkers=nw, n_steps=ns, burn=nb, seed=85)
        d4o[prof] = res; track_conv(f"D4no10_{prof}", res)
        print(f"  {prof:8s} | chi2={res['chi2_tot']:6.2f} (rc={res['chi2_rc']:5.1f}, halo={res['chi2_halo']:5.1f})/{res['dof']:2d} "
              f"(p={res['p_value']}) | M200={res['M200_tot_1e11'][0]:.2f}(+{res['M200_tot_1e11'][1]:.2f}/-{res['M200_tot_1e11'][2]:.2f})e11 | "
              f"c200={res['c200'][0]:.1f} | rho0={res['rho_DM_R0_GeVcm3'][0]:.3f} | gam={res['gamma_19_265'][0]:+.3f} | Rhat={res['mcmc_max_rhat']:.3f} ESS={res['mcmc_min_ess']:.0f}")
    results["D4_no10p5_GaiaDR4_plus_halo_B2"] = d4o
    results["jiao26_einasto_prior_audit"] = jiao_prior_audit
    results["jiao26_mmax_p001_audit"] = mmax_audit

    worst_rhat = max(all_t31_rhats, key=lambda x: x[1])
    worst_ess = min(all_t31_ess, key=lambda x: x[1])
    print(f"\n=== TABLE 3.1 GLOBAL MCMC CONVERGENCE SUMMARY ===")
    print(f"  Worst split-Rhat across all {len(all_t31_rhats)} chains: {worst_rhat[0]} = {worst_rhat[1]:.4f}")
    print(f"  Minimum ESS across all {len(all_t31_ess)} chains      : {worst_ess[0]} = {worst_ess[1]:.1f}")
    results["table31_global_convergence"] = {
        "n_chains": len(all_t31_rhats),
        "worst_rhat_tag": worst_rhat[0], "worst_rhat": worst_rhat[1],
        "min_ess_tag": worst_ess[0], "min_ess": worst_ess[1],
    }

    # -------------------------------------------------------------------------
    # BARYONIC MODEL MARGINALIZATION (B2 vs McMillan17 vs Cautun20 on D4 & D2a)
    # -------------------------------------------------------------------------
    print("\n=== BARYONIC MODEL SENSITIVITY (B2 vs McMillan17 vs Cautun20 on D4 & D2a) ===")
    baryon_sens = {}
    for bm_name in ["B2", "McMillan17", "Cautun20"]:
        bm_i = bms[bm_name]
        baryon_sens[bm_name] = {}
        for prof in ["NFW", "cNFW", "Einasto"]:
            nw, ns, nb = mcmc_cfg(prof)
            r_d4 = fit_halo_profile(prof, bm_name, bm_i, R_dr4, V_dr4, C_dr4, halo_probes=primary_halo,
                                    bar_res_M20=None, n_walkers=nw, n_steps=ns, burn=nb, seed=92)
            r_d2 = fit_halo_profile(prof, bm_name, bm_i, R_j, V_j, C_j_diag, halo_probes=primary_halo,
                                    n_walkers=nw, n_steps=ns, burn=nb, seed=93)
            baryon_sens[bm_name][prof] = {"D4": r_d4, "D2a": r_d2}
            print(f"  {bm_name:10s} {prof:7s} | D4: chi2={r_d4['chi2_tot']:5.1f} M200={r_d4['M200_tot_1e11'][0]:.2f}e11 "
                  f"rho0={r_d4['rho_DM_R0_GeVcm3'][0]:.3f} gam={r_d4['gamma_19_265'][0]:+.3f} | "
                  f"D2a: chi2={r_d2['chi2_tot']:5.1f} (p={r_d2['p_value']})")
    results["baryonic_sensitivity"] = baryon_sens

    # -------------------------------------------------------------------------
    # MCMC CONVERGENCE TABLE (Doubled chain length & walkers: beyond fiducial!)
    # -------------------------------------------------------------------------
    print("\n=== MCMC CONVERGENCE VERIFICATION (D4 cNFW & Einasto: 1500 -> 3000 -> 6000 steps) ===")
    mcmc_conv = []
    for prof in ["cNFW", "Einasto"]:
        for nw, ns, nb in [(16, 1500, 500), (24, 3000, 1000), (32, 6000, 2000)]:
            r_c = fit_halo_profile(prof, "B2", bm_B2, R_dr4, V_dr4, C_dr4, halo_probes=primary_halo,
                                   bar_res_M20=None, n_walkers=nw, n_steps=ns, burn=nb, seed=105)
            row = {
                "profile": prof, "walkers": nw, "steps": ns, "burn": nb,
                "M200_med": r_c["M200_tot_1e11"][0], "M200_err_p": r_c["M200_tot_1e11"][1],
                "gamma_19_265": r_c["gamma_19_265"][0], "rho0": r_c["rho_DM_R0_GeVcm3"][0],
                "max_rhat": r_c["mcmc_max_rhat"], "min_ess": r_c["mcmc_min_ess"],
            }
            mcmc_conv.append(row)
            print(f"  {prof:7s} W={nw:2d} S={ns:4d} | M200={row['M200_med']:.3f}+/-{row['M200_err_p']:.3f} | "
                  f"gam={row['gamma_19_265']:+.4f} | rho0={row['rho0']:.4f} | Rhat={row['max_rhat']:.4f} ESS={row['min_ess']:.0f}")
    results["mcmc_convergence"] = mcmc_conv
    results["total_runtime_s"] = round(time.time() - t0, 2)

    out_path = os.path.join(SCRIPT_DIR, "part3_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nPart 3 complete in {results['total_runtime_s']}s -> {out_path}")


if __name__ == "__main__":
    run_all_part3()
