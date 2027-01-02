#!/usr/bin/env python3
"""
PC-003186: Redshift-dependent Type Ia supernova distance bias from progenitor-age evolution.

Self-contained, offline-reproducible analysis pipeline combining:
  1. Full-covariance GLS & exact marginalized Bayesian Errors-in-Variables (EIV) empirical
     tests across DES-Dovekie (N=1,820, STAT+SYS & STATONLY), Pantheon+ (N=1,590, STAT+SYS &
     STATONLY) cross-matched with Gupta+11 (N=165) & Rose+19 (N=66, global & local ages),
     and Rigault+20 SNfactory (N=141), explicitly controlling host mass, dust/color (c<0 vs c>=0),
     stretch stratification (4-cell x1-cut scan, 6-bin disjoint x1 profile with heterogeneity
     test, and continuous SF*x1 interaction), photometric contamination (PROBIA_BEAMS), and redshift.
  2. First-principles intrinsic scatter measurements (SALT2+vpec+lensing error propagation) and
     an empirically calibrated galaxy SFH x DTD forward model yielding conditional Law-of-Total-Variance
     benchmarks on linear progenitor-age slopes |s_prog| (conditional on the assumed unselected
     delay-time distributions and fixed host age gaps), testing Chung et al. (2026, arXiv:2605.21586)
     Sec. 3's DTD-slope cancellation claim.
  3. Joint inference of residual linear progenitor-age slope s_prog and two-population
     prompt/delayed step Delta_PD (including x1-cut sensitivity at x1=-1.0, -0.5, 0.0 and
     cut-free deconvolved high-mass SF-Q), yielding redshift-dependent shifts Delta_mu_age(z).
  4. Exact full-covariance cosmological likelihood propagation (flat LCDM, flat wCDM,
     flat w0waCDM) for SN-only, direct per-SN DES-Dovekie standardization (MAP + MCMC),
     and SN + DESI DR2 BAO + Planck 2018 CMB distance priors, using Gauss-Legendre quadrature
     and exact K=24 Chebyshev full-covariance quadratic projection (verified to <5e-11 in chi2
     against direct 1820x1820 evaluation), with deterministic emcee MCMC posteriors, nuisance
     marginalization, and convergence/sensitivity checks running one step beyond every relied-on
     numerical/statistical resolution.

Usage:
  # Optional (if STAT+SYS .npz files are not yet present in ./data):
  python3 fetch_covariances.py
  # Full offline deterministic reproduction (~10.0 min on 1 CPU thread):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
      python3 run_analysis.py --outdir results
"""

import argparse
import json
import os
import time
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from scipy import integrate, optimize, stats
import emcee

# ---------------------------------------------------------------------------
# Physical & Cosmological Constants
# ---------------------------------------------------------------------------
C_KMS = 299792.458
TCMB = 2.7255
THETA27 = TCMB / 2.7
INV_4OG = 31500.0 * (THETA27 ** (-4))  # 3 / (4 * Om_gamma * h^2), Chen+19 Eq. 3
GYR_PER_H0INV = 977.79222168           # (100 km/s/Mpc)^-1 * 100 in Gyr

# DESI DR2 BAO Table 4 (Abdul Karim et al. 2025, arXiv:2503.14738)
DESI_BGS = (0.295, 7.942, 0.075)  # z_eff, DV/rd, sigma
DESI_ANISO = [
    # z_eff, DM/rd, s_DM, DH/rd, s_DH, r_MH
    (0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
    (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
    (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
    (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
    (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
    (2.330, 38.988, 0.531,  8.632, 0.101, -0.431),
]
DESI_Z_ALL = np.array([DESI_BGS[0]] + [r[0] for r in DESI_ANISO], dtype=np.float64)

# Planck 2018 TT,TE,EE+lowE compressed distance priors (Chen, Huang & Wang 2019, arXiv:1808.05724, App. A)
CMB_MEAN = np.array([1.750235, 301.4707, 0.02235976], dtype=np.float64)
CMB_INVCOV = np.array([
    [94392.3971,   -1360.4913,  1664517.2916],
    [-1360.4913,     161.4349,     3671.6180],
    [1664517.2916,  3671.6180, 79719182.5162],
], dtype=np.float64)

# Precomputed Gauss-Legendre rules on [0, 1]
_GL_CACHE = {}
def get_gl01(n_gl=64):
    if n_gl not in _GL_CACHE:
        x, w = leggauss(n_gl)
        _GL_CACHE[n_gl] = (0.5 * (x + 1.0), 0.5 * w)
    return _GL_CACHE[n_gl]


# ---------------------------------------------------------------------------
# Fast, Machine-Exact Cosmology Functions (Gauss-Legendre + Chebyshev)
# ---------------------------------------------------------------------------
def z_star_hs96(om_m_h2, om_b_h2):
    g1 = 0.0783 * (om_b_h2 ** (-0.238)) / (1.0 + 39.5 * (om_b_h2 ** 0.763))
    g2 = 0.560 / (1.0 + 21.1 * (om_b_h2 ** 1.81))
    return 1048.0 * (1.0 + 0.00124 * (om_b_h2 ** (-0.738))) * (1.0 + g1 * (om_m_h2 ** g2))


def rd_aubourg15(om_m, h, om_b_h2, om_nu_h2=0.00064):
    """CAMB-calibrated sound horizon at drag epoch (Aubourg et al. 2015, PRD 92, 123516 Eq. 16)."""
    om_cb_h2 = om_m * h * h - om_nu_h2
    if om_cb_h2 <= 0.0:
        return 1e-6
    return 55.154 * np.exp(-72.3 * (om_nu_h2 + 0.0006) ** 2) / (
        (om_cb_h2 ** 0.25351) * (om_b_h2 ** 0.12807)
    )


def rs_star_gl(z_lim, om_m, h, om_b_h2, w0=-1.0, wa=0.0, n_gl=64):
    """Comoving sound horizon r_s(z_*) via exact Gauss-Legendre quadrature in scale factor a."""
    om_m_h2 = om_m * h * h
    z_eq = 2.5e4 * om_m_h2 * (THETA27 ** (-4))
    om_r = om_m / (1.0 + z_eq)
    om_de = 1.0 - om_m - om_r
    a_max = 1.0 / (1.0 + z_lim)
    t, wt = get_gl01(n_gl)
    a = a_max * t
    de = om_de * (a ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a))
    a2E2 = om_r + om_m * a + de * (a ** 4)
    if np.any(a2E2 <= 0.0):
        return np.nan
    cs_inv = np.sqrt(3.0 * (1.0 + INV_4OG * om_b_h2 * a))
    return (C_KMS / (100.0 * h)) * a_max * float(np.sum(wt / (np.sqrt(a2E2) * cs_inv)))


def dc_over_z_gl(z_vec, om_m, w0=-1.0, wa=0.0, om_r=0.0, n_gl=64):
    """Exact dimensionless (1/z) * int_0^z dz'/E(z') via Gauss-Legendre quadrature (analytic at z=0)."""
    om_de = 1.0 - om_m - om_r
    t, wt = get_gl01(n_gl)
    zp = z_vec[:, None] * t[None, :]  # (M, n_gl)
    a = 1.0 / (1.0 + zp)
    de = om_de * (a ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a))
    Ez2 = om_r * ((1.0 + zp) ** 4) + om_m * ((1.0 + zp) ** 3) + de
    if np.any(Ez2 <= 0.0):
        return np.full_like(z_vec, np.nan)
    return np.sum(wt[None, :] / np.sqrt(Ez2), axis=1)


def dm_zstar_gl(z_star, om_m, h, w0=-1.0, wa=0.0, om_r=0.0, n_gl=64):
    """Exact comoving distance D_M(z_*) using log(1+z) change of variable for z in [0, z_*]."""
    om_de = 1.0 - om_m - om_r
    t, wt = get_gl01(n_gl)
    u_max = np.log1p(z_star)
    u = u_max * t
    opz = np.exp(u)  # 1 + z
    a = 1.0 / opz
    de = om_de * (a ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a))
    Ez2 = om_r * (opz ** 4) + om_m * (opz ** 3) + de
    if np.any(Ez2 <= 0.0):
        return np.nan
    # dz = (1+z) du
    val = u_max * float(np.sum(wt * opz / np.sqrt(Ez2)))
    return (C_KMS / (100.0 * h)) * val


def mu_flat_w0wa_exact(zHD, zHEL, om_m, w0=-1.0, wa=0.0, n_gl=64):
    dcz = dc_over_z_gl(zHD, om_m, w0=w0, wa=wa, om_r=0.0, n_gl=n_gl)
    if np.any(np.isnan(dcz)):
        return np.full_like(zHD, np.nan)
    dl = (1.0 + zHEL) * (C_KMS / 70.0) * zHD * dcz
    return 5.0 * np.log10(np.maximum(dl, 1e-12)) + 25.0


def marg_chi2_sn_direct(mu_obs, mu_mod, inv_cov, Csum):
    if np.any(np.isnan(mu_mod)):
        return 1e12, 0.0
    d = mu_obs - mu_mod
    icd = inv_cov @ d
    A = float(d @ icd)
    B = float(np.sum(icd))
    return A - (B * B) / Csum, B / Csum


class ChebyshevSNLikelihood:
    """
    Exact full-covariance marginalized SN Ia likelihood accelerated via K-node Chebyshev
    expansion of g(z) = mu_theory(z; h=0.7) - 5 log10(z) on [0, z_max].
    Since g(z) is analytic on [0, z_max], K=24 reproduces the exact N_sn x N_sn quadratic
    form to < 5e-11 in chi2 while running ~5,000x faster during MCMC.
    Supports optional linear nuisance basis vector b (mu_corr = mu_obs - A * b) with zero approximation.
    """
    def __init__(self, zHD, zHEL, mu_obs, inv_cov, K=24, n_gl=64, nuisance_basis=None):
        self.zHD = np.asarray(zHD, dtype=np.float64)
        self.zHEL = np.asarray(zHEL, dtype=np.float64)
        self.K = int(K)
        self.n_gl = int(n_gl)
        self.zmax = float(np.max(self.zHD))
        self.Csum = float(np.sum(inv_cov))

        # Shift exact known kinematic/log-z terms into data vector y_res, and center by
        # constant mu0_ref (cancels identically in y_res - g_nd) for ~1e-13 float64 conditioning!
        y_raw = np.asarray(mu_obs, dtype=np.float64) - 5.0 * np.log10((1.0 + self.zHEL) / (1.0 + self.zHD)) - 5.0 * np.log10(self.zHD)
        self.mu0_ref = 5.0 * np.log10(C_KMS / 70.0) + 25.0
        y_res = y_raw - self.mu0_ref

        # Chebyshev nodes on [0, zmax]
        k_idx = np.arange(self.K)
        u_nodes = np.cos(np.pi * (2.0 * k_idx + 1.0) / (2.0 * self.K))
        self.z_nodes = 0.5 * self.zmax * (u_nodes + 1.0)
        u_sn = 2.0 * self.zHD / self.zmax - 1.0

        B = np.polynomial.chebyshev.chebvander(u_sn, self.K - 1)           # (N, K)
        T_nodes = np.polynomial.chebyshev.chebvander(u_nodes, self.K - 1)  # (K, K)
        self.C_from_nodes = np.linalg.inv(T_nodes)

        ic_B = inv_cov @ B
        self.M_BB = B.T @ ic_B           # (K, K)
        self.v_1B = np.sum(ic_B, axis=0) # (K,)

        ic_y = inv_cov @ y_res
        self.y_ic_y = float(y_res @ ic_y)
        self.v_yB = y_res @ ic_B         # (K,)
        self.v_1y = float(np.sum(ic_y))

        self.has_nuisance = nuisance_basis is not None
        if self.has_nuisance:
            b = np.asarray(nuisance_basis, dtype=np.float64)
            ic_b = inv_cov @ b
            self.b_ic_b = float(b @ ic_b)
            self.y_ic_b = float(y_res @ ic_b)
            self.v_bB = b @ ic_B
            self.v_1b = float(np.sum(ic_b))

    def chi2(self, om_m, w0=-1.0, wa=0.0, A=0.0):
        dcz = dc_over_z_gl(self.z_nodes, om_m, w0=w0, wa=wa, om_r=0.0, n_gl=self.n_gl)
        if np.any(np.isnan(dcz)):
            return 1e12
        g_nd = 5.0 * np.log10((1.0 + self.z_nodes) * (C_KMS / 70.0) * dcz) + 25.0 - self.mu0_ref
        c = self.C_from_nodes @ g_nd
        if not self.has_nuisance or A == 0.0:
            A_q = self.y_ic_y - 2.0 * float(self.v_yB @ c) + float(c @ self.M_BB @ c)
            B_q = self.v_1y - float(self.v_1B @ c)
        else:
            # Replace y_res -> y_res - A * b analytically!
            yiy = self.y_ic_y - 2.0 * A * self.y_ic_b + (A * A) * self.b_ic_b
            vyB = self.v_yB - A * self.v_bB
            v1y = self.v_1y - A * self.v_1b
            A_q = yiy - 2.0 * float(vyB @ c) + float(c @ self.M_BB @ c)
            B_q = v1y - float(self.v_1B @ c)
        return A_q - (B_q * B_q) / self.Csum


    def chi2_batch(self, om_m, w0, wa, A=None):
        """Vectorized exact Chebyshev chi2 for a batch of M walkers (shape (M,))."""
        om_m = np.asarray(om_m, dtype=np.float64)
        w0 = np.asarray(w0, dtype=np.float64)
        wa = np.asarray(wa, dtype=np.float64)
        M = len(om_m)
        t, wt = get_gl01(self.n_gl)
        # zp: (K, n_gl)
        zp = self.z_nodes[:, None] * t[None, :]
        opz = 1.0 + zp
        opz3 = opz ** 3
        a = 1.0 / opz
        log_a = np.log(a)
        oma = 1.0 - a
        # Broadcast to (M, K, n_gl)
        expo = -3.0 * (1.0 + w0[:, None, None] + wa[:, None, None]) * log_a[None, :, :] - 3.0 * wa[:, None, None] * oma[None, :, :]
        Ez2 = om_m[:, None, None] * opz3[None, :, :] + (1.0 - om_m[:, None, None]) * np.exp(np.clip(expo, -500.0, 500.0))
        bad = np.any(Ez2 <= 0.0, axis=(1, 2))
        Ez2_safe = np.where(Ez2 > 0.0, Ez2, 1.0)
        dcz = np.sum(wt[None, None, :] / np.sqrt(Ez2_safe), axis=2)  # (M, K)
        g_nd = 5.0 * np.log10((1.0 + self.z_nodes[None, :]) * (C_KMS / 70.0) * dcz) + 25.0 - self.mu0_ref  # (M, K)
        c = g_nd @ self.C_from_nodes.T  # (M, K)
        cMc = np.einsum("mk,kj,mj->m", c, self.M_BB, c)
        v1c = c @ self.v_1B
        if not self.has_nuisance or A is None:
            Aq = self.y_ic_y - 2.0 * (c @ self.v_yB) + cMc
            Bq = self.v_1y - v1c
        else:
            A = np.asarray(A, dtype=np.float64)
            yiy = self.y_ic_y - 2.0 * A * self.y_ic_b + (A * A) * self.b_ic_b
            vyB_c = (c @ self.v_yB) - A * (c @ self.v_bB)
            v1y = self.v_1y - A * self.v_1b
            Aq = yiy - 2.0 * vyB_c + cMc
            Bq = v1y - v1c
        out = Aq - (Bq * Bq) / self.Csum
        out[bad] = 1e12
        return out


def chi2_desi_cmb_batch(om_m, h, obh2, w0, wa, n_gl=64):
    """Vectorized exact DESI DR2 BAO + Planck 2018 CMB chi2 for M walkers."""
    om_m = np.asarray(om_m, dtype=np.float64)
    h = np.asarray(h, dtype=np.float64)
    obh2 = np.asarray(obh2, dtype=np.float64)
    w0 = np.asarray(w0, dtype=np.float64)
    wa = np.asarray(wa, dtype=np.float64)
    M = len(om_m)
    out = np.full(M, 1e12, dtype=np.float64)

    ok = (om_m > 0.05) & (om_m < 0.80) & (h > 0.40) & (h < 1.00) & (obh2 > 0.015) & (obh2 < 0.030)
    if not np.any(ok):
        return out

    om = om_m[ok]; hh = h[ok]; ob = obh2[ok]; w0v = w0[ok]; wav = wa[ok]
    om_m_h2 = om * hh * hh
    z_eq = 2.5e4 * om_m_h2 * (THETA27 ** (-4))
    om_r = om / (1.0 + z_eq)
    om_de = 1.0 - om - om_r
    t, wt = get_gl01(n_gl)

    # z_star
    g1 = 0.0783 * (ob ** (-0.238)) / (1.0 + 39.5 * (ob ** 0.763))
    g2 = 0.560 / (1.0 + 21.1 * (ob ** 1.81))
    zs = 1048.0 * (1.0 + 0.00124 * (ob ** (-0.738))) * (1.0 + g1 * (om_m_h2 ** g2))

    # rs_star via GL in a in [0, 1/(1+zs)]
    a_max = 1.0 / (1.0 + zs)
    a_rs = a_max[:, None] * t[None, :]
    exp_rs = -3.0 * (1.0 + w0v[:, None] + wav[:, None]) * np.log(a_rs) - 3.0 * wav[:, None] * (1.0 - a_rs)
    a2E2 = om_r[:, None] + om[:, None] * a_rs + om_de[:, None] * np.exp(np.clip(exp_rs, -500.0, 500.0)) * (a_rs ** 4)
    bad_rs = np.any(a2E2 <= 0.0, axis=1)
    a2E2_s = np.where(a2E2 > 0.0, a2E2, 1.0)
    cs_inv = np.sqrt(3.0 * (1.0 + INV_4OG * ob[:, None] * a_rs))
    rs_s = (C_KMS / (100.0 * hh)) * a_max * np.sum(wt[None, :] / (np.sqrt(a2E2_s) * cs_inv), axis=1)

    # dm_zstar via log(1+z) GL
    u_max = np.log1p(zs)
    u = u_max[:, None] * t[None, :]
    opz_s = np.exp(u)
    a_dm = 1.0 / opz_s
    exp_dm = -3.0 * (1.0 + w0v[:, None] + wav[:, None]) * (-u) - 3.0 * wav[:, None] * (1.0 - a_dm)
    Ez2_s = om_r[:, None] * (opz_s ** 4) + om[:, None] * (opz_s ** 3) + om_de[:, None] * np.exp(np.clip(exp_dm, -500.0, 500.0))
    bad_dm = np.any(Ez2_s <= 0.0, axis=1)
    Ez2_ss = np.where(Ez2_s > 0.0, Ez2_s, 1.0)
    dm_s = (C_KMS / (100.0 * hh)) * u_max * np.sum(wt[None, :] * opz_s / np.sqrt(Ez2_ss), axis=1)

    # CMB chi2
    R = dm_s * np.sqrt(om * (100.0 * hh) ** 2) / C_KMS
    lA = np.pi * dm_s / rs_s
    dv = np.column_stack([R, lA, ob]) - CMB_MEAN[None, :]
    c2_cmb = np.einsum("mi,ij,mj->m", dv, CMB_INVCOV, dv)

    # BAO rd (Aubourg+15)
    om_nu_h2 = 0.00064
    om_cb_h2 = np.maximum(om_m_h2 - om_nu_h2, 1e-6)
    rd = 55.154 * np.exp(-72.3 * (om_nu_h2 + 0.0006) ** 2) / ((om_cb_h2 ** 0.25351) * (ob ** 0.12807))

    # BAO distances at 7 redshifts (K_bao=7, n_gl)
    zp_b = DESI_Z_ALL[:, None] * t[None, :]
    opz_b = 1.0 + zp_b
    a_b = 1.0 / opz_b
    exp_b = -3.0 * (1.0 + w0v[:, None, None] + wav[:, None, None]) * np.log(a_b)[None, :, :] - 3.0 * wav[:, None, None] * (1.0 - a_b)[None, :, :]
    Ez2_b = om_r[:, None, None] * (opz_b ** 4)[None, :, :] + om[:, None, None] * (opz_b ** 3)[None, :, :] + om_de[:, None, None] * np.exp(np.clip(exp_b, -500.0, 500.0))
    bad_b = np.any(Ez2_b <= 0.0, axis=(1, 2))
    Ez2_bs = np.where(Ez2_b > 0.0, Ez2_b, 1.0)
    dcz_b = np.sum(wt[None, None, :] / np.sqrt(Ez2_bs), axis=2)
    dm_b = (C_KMS / (100.0 * hh))[:, None] * DESI_Z_ALL[None, :] * dcz_b

    opz_e = 1.0 + DESI_Z_ALL
    a_e = 1.0 / opz_e
    exp_e = -3.0 * (1.0 + w0v[:, None] + wav[:, None]) * np.log(a_e)[None, :] - 3.0 * wav[:, None] * (1.0 - a_e)[None, :]
    Ez2_e = om_r[:, None] * (opz_e ** 4)[None, :] + om[:, None] * (opz_e ** 3)[None, :] + om_de[:, None] * np.exp(np.clip(exp_e, -500.0, 500.0))
    bad_e = np.any(Ez2_e <= 0.0, axis=1)
    Ez2_es = np.where(Ez2_e > 0.0, Ez2_e, 1.0)
    dh_b = (C_KMS / (100.0 * hh))[:, None] / np.sqrt(Ez2_es)

    dv_bgs = ((DESI_BGS[0] * (dm_b[:, 0] ** 2) * dh_b[:, 0]) ** (1.0 / 3.0)) / rd
    c2_bao = ((dv_bgs - DESI_BGS[1]) / DESI_BGS[2]) ** 2
    for idx, (_, dm_obs, s_dm, dh_obs, s_dh, rho) in enumerate(DESI_ANISO):
        u_v = (dm_b[:, idx + 1] / rd - dm_obs) / s_dm
        v_v = (dh_b[:, idx + 1] / rd - dh_obs) / s_dh
        c2_bao += (u_v * u_v + v_v * v_v - 2.0 * rho * u_v * v_v) / (1.0 - rho * rho)

    tot = c2_cmb + c2_bao
    tot[bad_rs | bad_dm | bad_b | bad_e | (om_m_h2 <= om_nu_h2)] = 1e12
    out[ok] = tot
    return out


def chi2_desi_cmb(om_m, h, obh2, w0=-1.0, wa=0.0, n_gl=64):
    if not (0.05 < om_m < 0.80 and 0.40 < h < 1.00 and 0.015 < obh2 < 0.030):
        return 1e12
    om_m_h2 = om_m * h * h
    z_eq = 2.5e4 * om_m_h2 * (THETA27 ** (-4))
    om_r = om_m / (1.0 + z_eq)
    om_de = 1.0 - om_m - om_r

    zs = z_star_hs96(om_m_h2, obh2)
    rs_s = rs_star_gl(zs, om_m, h, obh2, w0=w0, wa=wa, n_gl=n_gl)
    if np.isnan(rs_s) or rs_s <= 0.0:
        return 1e12
    dm_s = dm_zstar_gl(zs, om_m, h, w0=w0, wa=wa, om_r=om_r, n_gl=n_gl)
    if np.isnan(dm_s):
        return 1e12

    # Planck 2018 CMB compressed likelihood
    R = dm_s * np.sqrt(om_m * (100.0 * h) ** 2) / C_KMS
    lA = np.pi * dm_s / rs_s
    dv = np.array([R, lA, obh2]) - CMB_MEAN
    c2_cmb = float(dv @ CMB_INVCOV @ dv)

    # DESI DR2 BAO likelihood
    rd = rd_aubourg15(om_m, h, obh2)
    dcz_bao = dc_over_z_gl(DESI_Z_ALL, om_m, w0=w0, wa=wa, om_r=om_r, n_gl=n_gl)
    if np.any(np.isnan(dcz_bao)):
        return 1e12
    dm_bao = (C_KMS / (100.0 * h)) * DESI_Z_ALL * dcz_bao

    a_bao = 1.0 / (1.0 + DESI_Z_ALL)
    Ez2_bao = om_r * ((1.0 + DESI_Z_ALL) ** 4) + om_m * ((1.0 + DESI_Z_ALL) ** 3) + om_de * (
        a_bao ** (-3.0 * (1.0 + w0 + wa))
    ) * np.exp(-3.0 * wa * (1.0 - a_bao))
    if np.any(Ez2_bao <= 0.0):
        return 1e12
    dh_bao = C_KMS / (100.0 * h * np.sqrt(Ez2_bao))

    dv_bgs = ((DESI_BGS[0] * (dm_bao[0] ** 2) * dh_bao[0]) ** (1.0 / 3.0)) / rd
    c2_bao = ((dv_bgs - DESI_BGS[1]) / DESI_BGS[2]) ** 2
    for idx, (z, dm_obs, s_dm, dh_obs, s_dh, rho) in enumerate(DESI_ANISO):
        u = (dm_bao[idx + 1] / rd - dm_obs) / s_dm
        v = (dh_bao[idx + 1] / rd - dh_obs) / s_dh
        c2_bao += (u * u + v * v - 2.0 * rho * u * v) / (1.0 - rho * rho)
    return c2_cmb + c2_bao


def make_age_grid(om=0.315, H0=67.4, w0=-1.0, wa=0.0, nz=4000):
    zg = np.concatenate([np.linspace(0.0, 5.0, nz // 2), np.geomspace(5.0, 100.0, nz // 2)[1:]])
    a = 1.0 / (1.0 + zg)
    de = (1.0 - om) * (a ** (-3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * (1.0 - a))
    Ez = np.sqrt(np.maximum(om * ((1.0 + zg) ** 3) + de, 1e-12))
    dt_dz = (GYR_PER_H0INV / H0) / ((1.0 + zg) * Ez)
    t_lb = integrate.cumulative_trapezoid(dt_dz, zg, initial=0.0)
    t0 = float(t_lb[-1])
    t_age = t0 - t_lb
    return zg, t_age, t0


# ---------------------------------------------------------------------------
# Data Loading
# ---------------------------------------------------------------------------
def load_datasets(data_dir):
    hd = pd.read_csv(os.path.join(data_dir, "DES-Dovekie_HD.csv"), comment="#", sep=r"\s+")
    if hd.columns[0] == "VARNAMES:":
        cols = list(hd.columns[1:])
        hd = hd.iloc[:, 1:].copy()
        hd.columns = cols
    meta = pd.read_csv(os.path.join(data_dir, "DES-Dovekie_Metadata.csv"), comment="#", sep=r"\s+")
    if meta.columns[0] == "VARNAMES:":
        cols = list(meta.columns[1:])
        meta = meta.iloc[:, 1:].copy()
        meta.columns = cols
    hd["CID"] = hd["CID"].astype(str)
    meta["CID"] = meta["CID"].astype(str)
    des = hd.merge(meta, on=["CID", "IDSURVEY"], suffixes=("", "_meta"), how="left", validate="one_to_one")

    def load_des_invcov(fn):
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p):
            raise FileNotFoundError(
                f"Missing {p}. Run 'python3 fetch_covariances.py --data-dir {data_dir} --all' "
                "to download and verify official DES-SN5YR and Pantheon+ covariance matrices."
            )
        d = np.load(p)
        n = int(d["nsn"][0])
        ic = np.zeros((n, n), dtype=np.float64)
        ic[np.triu_indices(n)] = d["cov"]
        il = np.tril_indices(n, -1)
        ic[il] = ic.T[il]
        return ic

    ic_des_sys = load_des_invcov("DES_STAT+SYS.npz")
    ic_des_stat = load_des_invcov("DES_STATONLY.npz")
    cov_des_sys = np.linalg.inv(ic_des_sys)
    cov_des_stat = np.linalg.inv(ic_des_stat)

    p_all = pd.read_csv(os.path.join(data_dir, "Pantheon+SH0ES.dat"), sep=r"\s+")
    p_all["CID"] = p_all["CID"].astype(str)
    p_all["row_idx"] = np.arange(len(p_all))

    def load_p_cov(fn):
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p):
            raise FileNotFoundError(
                f"Missing {p}. Run 'python3 fetch_covariances.py --data-dir {data_dir} --all' "
                "to download and verify official DES-SN5YR and Pantheon+ covariance matrices."
            )
        d = np.load(p)
        n = int(d["nsn"][0])
        C = np.zeros((n, n), dtype=np.float64)
        C[np.triu_indices(n)] = d["cov_triu"]
        il = np.tril_indices(n, -1)
        C[il] = C.T[il]
        return C

    cov_p_sys = load_p_cov("PantheonPlus_STAT+SYS.npz")
    cov_p_stat = load_p_cov("PantheonPlus_STATONLY.npz")

    g11 = pd.read_csv(os.path.join(data_dir, "gupta2011_table2.csv"))
    g11["CID"] = g11["SNID"].astype(str)
    g11["e_Age"] = 0.5 * (g11["B_Age"] - g11["b_Age"])

    r19_t1 = pd.read_csv(os.path.join(data_dir, "rose2019_t1.csv"))
    r19_t4 = pd.read_csv(os.path.join(data_dir, "rose2019_t4.csv"))
    r19 = r19_t4.merge(r19_t1[["SNID", "z", "HR", "e_HR"]], on="SNID", how="left")
    r19["CID"] = r19["SNID"].astype(str)

    r20 = pd.read_csv(os.path.join(data_dir, "rigault2020_table2.csv"))

    return {
        "des": des,
        "ic_des_sys": ic_des_sys,
        "ic_des_stat": ic_des_stat,
        "cov_des_sys": cov_des_sys,
        "cov_des_stat": cov_des_stat,
        "p_all": p_all,
        "cov_p_sys": cov_p_sys,
        "cov_p_stat": cov_p_stat,
        "g11": g11,
        "r19": r19,
        "r20": r20,
    }


# ---------------------------------------------------------------------------
# Statistical Helpers: GLS & Exact Marginalized Full-Covariance EIV Regression
# ---------------------------------------------------------------------------
def gls_fit(X, y, inv_cov):
    Cb = np.linalg.inv(X.T @ inv_cov @ X)
    b = Cb @ (X.T @ inv_cov @ y)
    se = np.sqrt(np.diag(Cb))
    return b, se, Cb


def fit_eiv_fullcov(x_obs, sx, y_obs, C_y, Z=None, add_sig_int=False):
    n = len(x_obs)
    Xz = np.ones((n, 1)) if Z is None else np.column_stack([np.ones(n), Z])
    nz = Xz.shape[1]

    def neg_log_lik(params):
        gx = params[:nz]
        log_tau = params[nz]
        b = params[nz + 1]
        gy = params[nz + 2 : nz + 2 + nz]
        sig_int = np.exp(params[-1]) if add_sig_int else 0.0
        if log_tau < np.log(0.2) or log_tau > np.log(15.0):
            return 1e12
        if add_sig_int and (params[-1] < np.log(1e-3) or params[-1] > np.log(1.0)):
            return 1e12
        tau2 = np.exp(2.0 * log_tau)
        mx0 = Xz @ gx
        vx = tau2 + sx ** 2
        ll_x = -0.5 * np.sum(np.log(2.0 * np.pi * vx) + (x_obs - mx0) ** 2 / vx)
        w = tau2 / vx
        m_post = w * x_obs + (1.0 - w) * mx0
        v_post = tau2 * (sx ** 2) / vx
        Cy_tot = C_y + np.diag(sig_int ** 2 + (b ** 2) * v_post)
        sign, logdet = np.linalg.slogdet(Cy_tot)
        if sign <= 0:
            return 1e12
        r = y_obs - (b * m_post + Xz @ gy)
        try:
            sol = np.linalg.solve(Cy_tot, r)
        except np.linalg.LinAlgError:
            return 1e12
        ll_y = -0.5 * (logdet + float(r @ sol) + n * np.log(2.0 * np.pi))
        return -(ll_x + ll_y)

    gx0 = np.linalg.lstsq(Xz, x_obs, rcond=None)[0]
    tau0 = np.log(max(float(np.std(x_obs - Xz @ gx0)) * 0.8, 0.5))
    gy0 = np.linalg.lstsq(Xz, y_obs, rcond=None)[0]
    p0 = np.concatenate([gx0, [tau0, -0.01], gy0, [np.log(0.08)] if add_sig_int else []])
    res = optimize.minimize(neg_log_lik, p0, method="BFGS")
    b_hat = float(res.x[nz + 1])

    eps = 1e-4
    k = len(res.x)
    H = np.zeros((k, k))
    for i in range(k):
        for j in range(i, k):
            ei = np.zeros(k); ei[i] = eps
            ej = np.zeros(k); ej[j] = eps
            H[i, j] = H[j, i] = (
                neg_log_lik(res.x + ei + ej)
                - neg_log_lik(res.x + ei - ej)
                - neg_log_lik(res.x - ei + ej)
                + neg_log_lik(res.x - ei - ej)
            ) / (4.0 * eps * eps)
    try:
        cov_p = np.linalg.inv(H)
        se_b = float(np.sqrt(max(cov_p[nz + 1, nz + 1], 1e-12)))
    except np.linalg.LinAlgError:
        se_b = float("nan")
    return {
        "slope": b_hat,
        "se": se_b,
        "z_stat": b_hat / se_b if se_b > 0 else float("nan"),
        "tau_x": float(np.exp(res.x[nz])),
        "sig_int": float(np.exp(res.x[-1])) if add_sig_int else 0.0,
        "n": int(n),
    }


# ---------------------------------------------------------------------------
# MODULE 1: Empirical Multi-Dataset Host-Age / sSFR / Dust / Stretch Analysis
# ---------------------------------------------------------------------------
def run_empirical_analysis(data, rng):
    out = {}
    des = data["des"]
    ic_des_sys = data["ic_des_sys"]
    cov_des_sys = data["cov_des_sys"]
    cov_des_stat = data["cov_des_stat"]
    n_des = len(des)

    zHD_d = des["zHD"].values.astype(float)
    zHEL_d = des["zHEL"].values.astype(float)
    mu_d = des["MU"].values.astype(float)
    Csum_des = float(np.sum(ic_des_sys))

    res_d0 = optimize.minimize_scalar(
        lambda om: marg_chi2_sn_direct(mu_d, mu_flat_w0wa_exact(zHD_d, zHEL_d, om), ic_des_sys, Csum_des)[0],
        bounds=(0.1, 0.6), method="bounded",
    )
    chi2_d0, M0_d0 = marg_chi2_sn_direct(mu_d, mu_flat_w0wa_exact(zHD_d, zHEL_d, res_d0.x), ic_des_sys, Csum_des)
    hr_d = mu_d - mu_flat_w0wa_exact(zHD_d, zHEL_d, res_d0.x) - M0_d0

    is_sf = (des["HOST_LOGsSFR"].values >= -10.5).astype(float)
    is_hm = (des["HOST_LOGMASS"].values >= 10.0).astype(float)
    x1_d = des["x1"].values.astype(float)
    c_d = des["c"].values.astype(float)
    prob_ia = des["PROBIA_BEAMS"].values.astype(float)

    def subset_gls_sf(mask, cov_mat, ctrl_mass=False, ctrl_z=False):
        idx = np.where(mask)[0]
        ic = np.linalg.inv(cov_mat[np.ix_(idx, idx)])
        cols = [np.ones(len(idx)), is_sf[idx]]
        if ctrl_mass:
            cols.append(is_hm[idx])
        if ctrl_z:
            cols.append(zHD_d[idx])
        X = np.column_stack(cols)
        b, se, _ = gls_fit(X, hr_d[idx], ic)
        return {
            "sf_minus_q": float(b[1]),
            "se": float(se[1]),
            "z_stat": float(b[1] / se[1]),
            "n_q": int((is_sf[idx] == 0).sum()),
            "n_sf": int((is_sf[idx] == 1).sum()),
            "mass_step": float(b[2]) if ctrl_mass else None,
            "mass_se": float(se[2]) if ctrl_mass else None,
        }

    des_tests = {}
    des_tests["baseline_lcdm"] = {"om": float(res_d0.x), "chi2": float(chi2_d0), "dof": int(n_des - 2)}
    des_tests["all_stat_sys"] = subset_gls_sf(np.ones(n_des, dtype=bool), cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["all_stat_only"] = subset_gls_sf(np.ones(n_des, dtype=bool), cov_des_stat, ctrl_mass=True, ctrl_z=True)
    des_tests["prob_gt_090"] = subset_gls_sf(prob_ia > 0.90, cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["prob_gt_095"] = subset_gls_sf(prob_ia > 0.95, cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["prob_gt_099"] = subset_gls_sf(prob_ia > 0.99, cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["spec_lowz"] = subset_gls_sf(des["IDSURVEY"].values != 10, cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["des_phot_p99"] = subset_gls_sf((des["IDSURVEY"].values == 10) & (prob_ia > 0.99), cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["high_mass_all"] = subset_gls_sf(is_hm == 1, cov_des_sys, ctrl_mass=False, ctrl_z=True)
    des_tests["high_mass_p99"] = subset_gls_sf((is_hm == 1) & (prob_ia > 0.99), cov_des_sys, ctrl_mass=False, ctrl_z=True)
    des_tests["blue_all_p99"] = subset_gls_sf((c_d < 0) & (prob_ia > 0.99), cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["blue_hm_p99"] = subset_gls_sf((c_d < 0) & (is_hm == 1) & (prob_ia > 0.99), cov_des_sys, ctrl_mass=False, ctrl_z=True)
    des_tests["ultrablue_hm_p99"] = subset_gls_sf((c_d < -0.03) & (is_hm == 1) & (prob_ia > 0.99), cov_des_sys, ctrl_mass=False, ctrl_z=True)
    des_tests["red_all_p99"] = subset_gls_sf((c_d >= 0) & (prob_ia > 0.99), cov_des_sys, ctrl_mass=True, ctrl_z=True)
    des_tests["red_hm_p99"] = subset_gls_sf((c_d >= 0) & (is_hm == 1) & (prob_ia > 0.99), cov_des_sys, ctrl_mass=False, ctrl_z=True)

    # Broken stretch & color hinge control
    idx99 = np.where(prob_ia > 0.99)[0]
    ic99 = np.linalg.inv(cov_des_sys[np.ix_(idx99, idx99)])
    X_brk = np.column_stack([
        np.ones(len(idx99)), is_sf[idx99], is_hm[idx99],
        x1_d[idx99], np.minimum(x1_d[idx99] + 0.5, 0.0),
        c_d[idx99], np.maximum(c_d[idx99], 0.0),
    ])
    b_brk, se_brk, _ = gls_fit(X_brk, hr_d[idx99], ic99)
    des_tests["broken_x1_c_p99"] = {
        "sf_minus_q": float(b_brk[1]), "se": float(se_brk[1]), "z_stat": float(b_brk[1] / se_brk[1]),
        "dx1_lo": float(b_brk[4]), "dx1_lo_se": float(se_brk[4]),
        "dc_hi": float(b_brk[6]), "dc_hi_se": float(se_brk[6]),
    }

    # sSFR threshold scan
    ssfr_scan = {}
    for thr in [-11.5, -11.0, -10.5, -10.0, -9.5]:
        sf_t = (des["HOST_LOGsSFR"].values >= thr).astype(float)
        X_t = np.column_stack([np.ones(n_des), sf_t, is_hm])
        bt, set_, _ = gls_fit(X_t, hr_d, ic_des_sys)
        ssfr_scan[f"{thr:.1f}"] = {
            "sf_minus_q": float(bt[1]), "se": float(set_[1]), "z_stat": float(bt[1] / set_[1]),
            "n_q": int((sf_t == 0).sum()), "n_sf": int((sf_t == 1).sum()),
        }
    des_tests["ssfr_threshold_scan"] = ssfr_scan

    # 4-Cell (x1 split) x (Q vs SF) GLS Decomposition
    def four_cell(mask, xcut=-0.5):
        idx = np.where(mask)[0]
        ic = np.linalg.inv(cov_des_sys[np.ix_(idx, idx)])
        c0 = ((x1_d[idx] < xcut) & (is_sf[idx] == 0)).astype(float)
        c1 = ((x1_d[idx] < xcut) & (is_sf[idx] == 1)).astype(float)
        c2 = ((x1_d[idx] >= xcut) & (is_sf[idx] == 0)).astype(float)
        c3 = ((x1_d[idx] >= xcut) & (is_sf[idx] == 1)).astype(float)
        X4 = np.column_stack([c0, c1, c2, c3])
        b4, se4, Cb4 = gls_fit(X4, hr_d[idx], ic)
        def contrast(v):
            val = float(v @ b4)
            err = float(np.sqrt(v @ Cb4 @ v))
            return {"val": val, "se": err, "z_stat": val / err}
        return {
            "low_x1_Q": {"mean": float(b4[0]), "se": float(se4[0]), "n": int(c0.sum())},
            "low_x1_SF": {"mean": float(b4[1]), "se": float(se4[1]), "n": int(c1.sum())},
            "high_x1_Q": {"mean": float(b4[2]), "se": float(se4[2]), "n": int(c2.sum())},
            "high_x1_SF": {"mean": float(b4[3]), "se": float(se4[3]), "n": int(c3.sum())},
            "sf_q_low_x1": contrast(np.array([-1.0, 1.0, 0.0, 0.0])),
            "sf_q_high_x1": contrast(np.array([0.0, 0.0, -1.0, 1.0])),
            "interaction": contrast(np.array([-1.0, 1.0, 1.0, -1.0])),
            "low_x1_Q_vs_hi_x1_SF": contrast(np.array([-1.0, 0.0, 0.0, 1.0])),
        }

    des_tests["four_cell_all_x05"] = four_cell(np.ones(n_des, dtype=bool), -0.5)
    des_tests["four_cell_p99_x05"] = four_cell(prob_ia > 0.99, -0.5)
    des_tests["four_cell_blue_x05"] = four_cell(c_d < 0, -0.5)
    des_tests["four_cell_blue_p99_x05"] = four_cell((c_d < 0) & (prob_ia > 0.99), -0.5)
    des_tests["four_cell_all_x10"] = four_cell(np.ones(n_des, dtype=bool), -1.0)
    des_tests["four_cell_all_x00"] = four_cell(np.ones(n_des, dtype=bool), 0.0)
    des_tests["four_cell_p99_x15"] = four_cell(prob_ia > 0.99, -1.5)
    des_tests["four_cell_p99_x10"] = four_cell(prob_ia > 0.99, -1.0)
    des_tests["four_cell_p99_x00"] = four_cell(prob_ia > 0.99, 0.0)
    des_tests["four_cell_blue_p99_x10"] = four_cell((c_d < 0) & (prob_ia > 0.99), -1.0)
    des_tests["four_cell_hm_p99_x05"] = four_cell((is_hm == 1) & (prob_ia > 0.99), -0.5)
    des_tests["four_cell_hm_p99_x10"] = four_cell((is_hm == 1) & (prob_ia > 0.99), -1.0)

    # Fine x1-cut threshold scan on pure P_Ia > 0.99
    x1_cut_scan_p99 = {}
    for xc in [-1.5, -1.25, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5]:
        x1_cut_scan_p99[f"{xc:+.2f}"] = four_cell(prob_ia > 0.99, xc)
    des_tests["x1_cut_scan_p99"] = x1_cut_scan_p99

    # Disjoint 6-bin x1 GLS profile (SF - Q) with exact full-covariance heterogeneity test
    x1_bin_edges = [(-4.0, -1.5), (-1.5, -1.0), (-1.0, -0.5), (-0.5, 0.0), (0.0, 0.5), (0.5, 4.0)]
    def disjoint_x1_profile(mask):
        idx = np.where(mask)[0]
        ic = np.linalg.inv(cov_des_sys[np.ix_(idx, idx)])
        cols = []
        ns = []
        for lo, hi in x1_bin_edges:
            for sf_v in (0, 1):
                col = ((x1_d[idx] >= lo) & (x1_d[idx] < hi) & (is_sf[idx] == sf_v)).astype(float)
                cols.append(col)
                ns.append(int(col.sum()))
        X = np.column_stack(cols)
        b, se, Cb = gls_fit(X, hr_d[idx], ic)
        nb = len(x1_bin_edges)
        A = np.zeros((nb, 2 * nb))
        for k in range(nb):
            A[k, 2 * k] = -1.0
            A[k, 2 * k + 1] = 1.0
        d_vec = A @ b
        Cd = A @ Cb @ A.T
        iCd = np.linalg.inv(Cd)
        ones = np.ones(nb)
        d_bar = float((ones @ iCd @ d_vec) / (ones @ iCd @ ones))
        chi2_het = float((d_vec - d_bar) @ iCd @ (d_vec - d_bar))
        p_het = float(stats.chi2.sf(chi2_het, df=nb - 1))
        bins_out = []
        for k, (lo, hi) in enumerate(x1_bin_edges):
            ed = float(np.sqrt(Cd[k, k]))
            bins_out.append({
                "x1_range": f"[{lo:+.1f},{hi:+.1f})",
                "q_mean": float(b[2 * k]), "q_se": float(se[2 * k]), "n_q": ns[2 * k],
                "sf_mean": float(b[2 * k + 1]), "sf_se": float(se[2 * k + 1]), "n_sf": ns[2 * k + 1],
                "sf_minus_q": float(d_vec[k]), "se": ed, "z_stat": float(d_vec[k] / ed),
            })
        return {
            "bins": bins_out,
            "weighted_mean_sf_q": d_bar,
            "heterogeneity_chi2": chi2_het,
            "heterogeneity_dof": int(nb - 1),
            "heterogeneity_p": p_het,
        }

    des_tests["x1_disjoint_bins"] = {
        "all": disjoint_x1_profile(np.ones(n_des, dtype=bool)),
        "p99": disjoint_x1_profile(prob_ia > 0.99),
        "blue_p99": disjoint_x1_profile((c_d < 0) & (prob_ia > 0.99)),
    }

    # Continuous linear SF * x1 interaction test (controlling host mass and redshift)
    cont_inter = {}
    for sname, m in [
        ("all", np.ones(n_des, dtype=bool)),
        ("p99", prob_ia > 0.99),
        ("blue_p99", (c_d < 0) & (prob_ia > 0.99)),
        ("high_mass_p99", (is_hm == 1) & (prob_ia > 0.99)),
    ]:
        idx = np.where(m)[0]
        ic = np.linalg.inv(cov_des_sys[np.ix_(idx, idx)])
        cols = [np.ones(len(idx)), is_sf[idx], x1_d[idx], is_sf[idx] * x1_d[idx]]
        if np.std(is_hm[idx]) > 0:
            cols.append(is_hm[idx])
        cols.append(zHD_d[idx])
        b_ci, se_ci, _ = gls_fit(np.column_stack(cols), hr_d[idx], ic)
        cont_inter[sname] = {
            "n": int(len(idx)),
            "sf_at_x1_0": float(b_ci[1]), "sf_at_x1_0_se": float(se_ci[1]),
            "x1_slope_Q": float(b_ci[2]), "x1_slope_Q_se": float(se_ci[2]),
            "sf_x1_interaction": float(b_ci[3]), "sf_x1_interaction_se": float(se_ci[3]),
            "sf_x1_interaction_z": float(b_ci[3] / se_ci[3]),
        }
    des_tests["continuous_sf_x1_interaction"] = cont_inter

    # Redshift evolution of gamma_SF(z) and gamma_M(z) + binned high-mass SF-Q
    X_ev = np.column_stack([np.ones(n_des), is_sf, is_sf * zHD_d, is_hm, is_hm * zHD_d, zHD_d])
    b_ev, se_ev, _ = gls_fit(X_ev, hr_d, ic_des_sys)
    des_tests["z_evolution"] = {
        nm: {"val": float(v), "se": float(e), "z_stat": float(v / e)}
        for nm, v, e in zip(["int", "gSF_0", "gSF_1", "gM_0", "gM_1", "z_lin"], b_ev, se_ev)
    }
    des_tests["high_mass_zbins"] = {}
    for z0, z1 in [(0.02, 0.20), (0.20, 0.45), (0.45, 0.70), (0.70, 1.15)]:
        m_zb = (is_hm == 1) & (zHD_d >= z0) & (zHD_d < z1)
        des_tests["high_mass_zbins"][f"{z0:.2f}-{z1:.2f}"] = subset_gls_sf(m_zb, cov_des_sys, ctrl_mass=False, ctrl_z=False)

    demog = []
    for z0, z1 in [(0.02, 0.15), (0.15, 0.30), (0.30, 0.45), (0.45, 0.60), (0.60, 0.80), (0.80, 1.15)]:
        m = (zHD_d >= z0) & (zHD_d < z1)
        demog.append({
            "z_range": f"{z0:.2f}-{z1:.2f}",
            "n": int(m.sum()),
            "f_SF": float(is_sf[m].mean()),
            "f_HM": float(is_hm[m].mean()),
            "f_low_x1_Q": float(((x1_d[m] < -0.5) & (is_sf[m] == 0)).mean()),
            "f_low_x10_Q": float(((x1_d[m] < -1.0) & (is_sf[m] == 0)).mean()),
        })
    des_tests["demographics_vs_z"] = demog

    # Color distribution diagnostics for P_Ia > 0.99 (Brout & Scolnic 2021 Eq. 9 context: c < 0 is not dust-free)
    p99_m = prob_ia > 0.99
    def _cstats(m):
        cv = c_d[m]
        return {
            "n": int(len(cv)),
            "mean_c": float(np.mean(cv)),
            "median_c": float(np.median(cv)),
            "frac_c_lt_0": float(np.mean(cv < 0.0)),
        }
    des_tests["color_diagnostics_p99"] = {
        "Q": _cstats(p99_m & (is_sf == 0)),
        "SF": _cstats(p99_m & (is_sf == 1)),
        "HM_Q": _cstats(p99_m & (is_hm == 1) & (is_sf == 0)),
        "HM_SF": _cstats(p99_m & (is_hm == 1) & (is_sf == 1)),
        "HM_Q_blue": _cstats(p99_m & (is_hm == 1) & (is_sf == 0) & (c_d < 0.0)),
        "HM_SF_blue": _cstats(p99_m & (is_hm == 1) & (is_sf == 1) & (c_d < 0.0)),
    }

    # Color-cut scan, disjoint 5-bin high-mass color profile, and continuous SF*c interaction (P_Ia > 0.99)
    ccut_scan = {"all_p99": {}, "hm_p99": {}}
    for ccut in [-0.08, -0.06, -0.05, -0.03, 0.00, 0.05]:
        ccut_scan["all_p99"][f"c_lt_{ccut:+.2f}"] = subset_gls_sf(p99_m & (c_d < ccut), cov_des_sys, ctrl_mass=True, ctrl_z=True)
        ccut_scan["hm_p99"][f"c_lt_{ccut:+.2f}"] = subset_gls_sf(p99_m & (is_hm == 1) & (c_d < ccut), cov_des_sys, ctrl_mass=False, ctrl_z=True)
    des_tests["color_cut_scan_p99"] = ccut_scan

    c_edges = [(-0.40, -0.08), (-0.08, -0.03), (-0.03, 0.00), (0.00, 0.08), (0.08, 0.40)]
    idx_hm99 = np.where(p99_m & (is_hm == 1))[0]
    ic_hm99 = np.linalg.inv(cov_des_sys[np.ix_(idx_hm99, idx_hm99)])
    c_cols = []
    c_ns = []
    for lo, hi in c_edges:
        for sfv in (0, 1):
            col = ((c_d[idx_hm99] >= lo) & (c_d[idx_hm99] < hi) & (is_sf[idx_hm99] == sfv)).astype(float)
            c_cols.append(col)
            c_ns.append(int(col.sum()))
    c_cols.append(zHD_d[idx_hm99] - float(np.mean(zHD_d[idx_hm99])))
    b_cb, se_cb, Cb_cb = gls_fit(np.column_stack(c_cols), hr_d[idx_hm99], ic_hm99)
    nb_c = len(c_edges)
    A_c = np.zeros((nb_c, 2 * nb_c + 1))
    for k in range(nb_c):
        A_c[k, 2 * k] = -1.0
        A_c[k, 2 * k + 1] = 1.0
    d_cvec = A_c @ b_cb
    Cd_c = A_c @ Cb_cb @ A_c.T
    iCd_c = np.linalg.inv(Cd_c)
    ones_c = np.ones(nb_c)
    d_cbar = float((ones_c @ iCd_c @ d_cvec) / (ones_c @ iCd_c @ ones_c))
    chi2_chet = float((d_cvec - d_cbar) @ iCd_c @ (d_cvec - d_cbar))
    p_chet = float(stats.chi2.sf(chi2_chet, df=nb_c - 1))
    cbins_out = []
    for k, (lo, hi) in enumerate(c_edges):
        ed = float(np.sqrt(Cd_c[k, k]))
        cbins_out.append({
            "c_range": f"[{lo:+.2f},{hi:+.2f})",
            "n_q": c_ns[2 * k], "n_sf": c_ns[2 * k + 1],
            "sf_minus_q": float(d_cvec[k]), "se": ed, "z_stat": float(d_cvec[k] / ed),
        })
    des_tests["color_disjoint_bins_hm_p99"] = {
        "bins": cbins_out,
        "weighted_mean_sf_q": d_cbar,
        "heterogeneity_chi2": chi2_chet,
        "heterogeneity_dof": int(nb_c - 1),
        "heterogeneity_p": p_chet,
    }

    cont_c = {}
    for sname, m in [("all_p99", p99_m), ("hm_p99", p99_m & (is_hm == 1))]:
        idx = np.where(m)[0]
        ic = np.linalg.inv(cov_des_sys[np.ix_(idx, idx)])
        cols = [np.ones(len(idx)), is_sf[idx], c_d[idx], is_sf[idx] * c_d[idx]]
        if np.std(is_hm[idx]) > 0:
            cols.append(is_hm[idx])
        cols.append(zHD_d[idx])
        b_cc, se_cc, _ = gls_fit(np.column_stack(cols), hr_d[idx], ic)
        cont_c[sname] = {
            "n": int(len(idx)),
            "sf_at_c_0": float(b_cc[1]), "sf_at_c_0_se": float(se_cc[1]),
            "c_slope_Q": float(b_cc[2]), "c_slope_Q_se": float(se_cc[2]),
            "sf_c_interaction": float(b_cc[3]), "sf_c_interaction_se": float(se_cc[3]),
            "sf_c_interaction_z": float(b_cc[3] / se_cc[3]),
        }
    des_tests["continuous_sf_c_interaction"] = cont_c

    # Within-blue-cut linear color control (testing whether the HM c=-0.079 vs -0.090 offset drives the blue step)
    blue_c_ctrl = {}
    for lbl, m, cm in [
        ("blue_all_p99", p99_m & (c_d < 0.0), True),
        ("blue_hm_p99", p99_m & (is_hm == 1) & (c_d < 0.0), False),
        ("c_lt_m03_hm_p99", p99_m & (is_hm == 1) & (c_d < -0.03), False),
    ]:
        idx = np.where(m)[0]
        ic = np.linalg.inv(cov_des_sys[np.ix_(idx, idx)])
        cols = [np.ones(len(idx)), is_sf[idx]]
        if cm:
            cols.append(is_hm[idx])
        cols.extend([zHD_d[idx], c_d[idx]])
        bc, sec, _ = gls_fit(np.column_stack(cols), hr_d[idx], ic)
        blue_c_ctrl[lbl] = {
            "n": int(len(idx)),
            "sf_minus_q": float(bc[1]), "se": float(sec[1]), "z_stat": float(bc[1] / sec[1]),
            "c_slope": float(bc[-1]), "c_slope_se": float(sec[-1]),
        }
    des_tests["blue_c_ctrl_p99"] = blue_c_ctrl

    # Quantitative Brout & Scolnic (2021, Eq. 9) residual host-sSFR extinction illustration (dedicated local RNG)
    rng_bs = np.random.default_rng(20260420)
    n_bs = 200000
    bs_diag = {}
    for btag, (tau_q, tau_sf, rv_q, rv_sf) in [
        ("dRv040_dtau004", (0.05, 0.09, 2.00, 2.40)),
        ("dRv050_dtau004", (0.05, 0.09, 2.00, 2.50)),
    ]:
        ci_q = rng_bs.normal(-0.084, 0.042, n_bs); ci_sf = rng_bs.normal(-0.084, 0.042, n_bs)
        e_q = rng_bs.exponential(tau_q, n_bs); e_sf = rng_bs.exponential(tau_sf, n_bs)
        ep_q = rng_bs.normal(0.0, 0.025, n_bs); ep_sf = rng_bs.normal(0.0, 0.025, n_bs)
        co_q = ci_q + e_q + ep_q; co_sf = ci_sf + e_sf + ep_sf
        rv_qv = np.maximum(rng_bs.normal(rv_q, 0.5, n_bs), 0.5)
        rv_sfv = np.maximum(rng_bs.normal(rv_sf, 0.5, n_bs), 0.5)
        rq = (2.0 - 3.1) * ci_q + (rv_qv + 1.0 - 3.1) * e_q - 3.1 * ep_q
        rsf = (2.0 - 3.1) * ci_sf + (rv_sfv + 1.0 - 3.1) * e_sf - 3.1 * ep_sf
        mq_a = (co_q > -0.3) & (co_q < 0.3); msf_a = (co_sf > -0.3) & (co_sf < 0.3)
        entry = {
            "params": {"tau_Q": tau_q, "tau_SF": tau_sf, "Rv_Q": rv_q, "Rv_SF": rv_sf},
            "mean_c_Q": float(co_q[mq_a].mean()), "mean_c_SF": float(co_sf[msf_a].mean()),
            "dHR_all": float(rsf[msf_a].mean() - rq[mq_a].mean()),
            "dHR_red_c_ge_0": float(rsf[msf_a & (co_sf >= 0.0)].mean() - rq[mq_a & (co_q >= 0.0)].mean()),
        }
        for ccut in [0.00, -0.03, -0.08]:
            mq = mq_a & (co_q < ccut); msf = msf_a & (co_sf < ccut)
            ck = f"c_lt_{ccut:+.2f}"
            entry[ck] = {
                "dHR_SF_minus_Q": float(rsf[msf].mean() - rq[mq].mean()),
                "mean_Edust_Q": float(e_q[mq].mean()),
                "mean_Edust_SF": float(e_sf[msf].mean()),
            }
        narrow_bins = {}
        for lo, hi in [(-0.12, -0.08), (-0.08, -0.04), (-0.04, 0.00)]:
            mq = (co_q >= lo) & (co_q < hi); msf = (co_sf >= lo) & (co_sf < hi)
            narrow_bins[f"[{lo:+.2f},{hi:+.2f})"] = {
                "dHR_SF_minus_Q": float(rsf[msf].mean() - rq[mq].mean()),
                "mean_Edust_Q": float(e_q[mq].mean()),
                "mean_Edust_SF": float(e_sf[msf].mean()),
            }
        entry["fixed_narrow_blue_bins"] = narrow_bins
        bs_diag[btag] = entry
    des_tests["bs21_eq9_residual_dust_check"] = bs_diag
    out["des_dovekie"] = des_tests

    # Pantheon+ baseline + Gupta+11 & Rose+19 EIV & GLS cross-matches
    p_all = data["p_all"].copy()
    cov_p_sys = data["cov_p_sys"]
    mz = p_all["zHD"].values > 0.01
    p_hf = p_all[mz].reset_index(drop=True)
    ic_p_hf = np.linalg.inv(cov_p_sys[np.ix_(mz, mz)])
    Csum_p = float(np.sum(ic_p_hf))
    res_p0 = optimize.minimize_scalar(
        lambda om: marg_chi2_sn_direct(p_hf["m_b_corr"].values, mu_flat_w0wa_exact(p_hf["zHD"].values, p_hf["zHEL"].values, om), ic_p_hf, Csum_p)[0],
        bounds=(0.1, 0.6), method="bounded",
    )
    chi2_p0, M0_p0 = marg_chi2_sn_direct(p_hf["m_b_corr"].values, mu_flat_w0wa_exact(p_hf["zHD"].values, p_hf["zHEL"].values, res_p0.x), ic_p_hf, Csum_p)

    p_all["mu_mod"] = mu_flat_w0wa_exact(p_all["zHD"].values, p_all["zHEL"].values, res_p0.x)
    p_all["hr_corr"] = p_all["m_b_corr"] - p_all["mu_mod"] - M0_p0
    p_all["hr_raw"] = (p_all["mB"] + 0.148 * p_all["x1"] - 3.09 * p_all["c"]) - p_all["mu_mod"]
    p_all["hr_raw"] -= np.median(p_all.loc[mz, "hr_raw"])

    p_all["is_sdss"] = (p_all["IDSURVEY"] == 1).astype(int)
    p_dedup = p_all.sort_values(["is_sdss", "m_b_corr_err_DIAG"], ascending=[False, True]).drop_duplicates("CID").copy()

    mg = data["g11"].merge(p_dedup, on="CID", how="inner", suffixes=("_g11", ""))
    mr = data["r19"].merge(p_dedup, on="CID", how="inner", suffixes=("_r19", ""))

    def run_age_reg(df, acol, ecol, mcol):
        idx = df["row_idx"].values
        x = df[acol].values.astype(float)
        sx = np.maximum(df[ecol].values.astype(float), 0.1)
        m_vals = df[mcol].values.astype(float)
        assert not np.any(np.isclose(m_vals, 7.0)), f"Sentinel mass 7.0 detected in {mcol}"
        C_cor = cov_p_sys[np.ix_(idx, idx)]
        C_raw = np.diag(df["m_b_corr_err_RAW"].values ** 2 + df["m_b_corr_err_VPEC"].values ** 2)
        Z_mz = np.column_stack([m_vals - 10.0, df["zHD"].values - df["zHD"].mean()])
        ic_c = np.linalg.inv(C_cor)
        X1 = np.column_stack([np.ones(len(df)), x])
        X2 = np.column_stack([np.ones(len(df)), x, Z_mz])
        bg1, seg1, _ = gls_fit(X1, df["hr_corr"].values, ic_c)
        bg2, seg2, _ = gls_fit(X2, df["hr_corr"].values, ic_c)
        return {
            "n": int(len(df)),
            "mass_col": mcol,
            "gls_corr": {"slope": float(bg1[1]), "se": float(seg1[1]), "z_stat": float(bg1[1] / seg1[1])},
            "gls_corr_mz": {"slope": float(bg2[1]), "se": float(seg2[1]), "z_stat": float(bg2[1] / seg2[1])},
            "eiv_raw": fit_eiv_fullcov(x, sx, df["hr_raw"].values, C_raw, Z=None, add_sig_int=True),
            "eiv_raw_mz": fit_eiv_fullcov(x, sx, df["hr_raw"].values, C_raw, Z=Z_mz, add_sig_int=True),
            "eiv_corr": fit_eiv_fullcov(x, sx, df["hr_corr"].values, C_cor, Z=None, add_sig_int=False),
            "eiv_corr_mz": fit_eiv_fullcov(x, sx, df["hr_corr"].values, C_cor, Z=Z_mz, add_sig_int=False),
        }

    # Verify zero Pantheon+ missing-mass placeholders (HOST_LOGMASS == 7.0) enter regression:
    # use each catalog's sentinel-free co-measured host stellar mass (M for Gupta+11, logM for Rose+19)
    # and report Pantheon+ HOST_LOGMASS != 7.0 sensitivity cross-checks explicitly.
    assert int(np.sum(np.isclose(des["HOST_LOGMASS"].values.astype(float), 7.0))) == 0, "DES mass sentinel!"
    p_tests = {
        "baseline_lcdm": {"om": float(res_p0.x), "chi2": float(chi2_p0), "n": int(mz.sum())},
        "gupta11_all": run_age_reg(mg, "Age", "e_Age", "M"),
        "gupta11_all_pantheonM_nosentinel": run_age_reg(mg[~np.isclose(mg["HOST_LOGMASS"].values, 7.0)], "Age", "e_Age", "HOST_LOGMASS"),
        "gupta11_narrow_z": run_age_reg(mg[mg["zHD"] <= 0.20], "Age", "e_Age", "M"),
        "gupta11_blue": run_age_reg(mg[mg["c"] < 0], "Age", "e_Age", "M"),
        "gupta11_red": run_age_reg(mg[mg["c"] >= 0], "Age", "e_Age", "M"),
        "rose19_global_all": run_age_reg(mr, "logAg", "e_logAg", "logM"),
        "rose19_global_pantheonM": run_age_reg(mr, "logAg", "e_logAg", "HOST_LOGMASS"),
        "rose19_local_all": run_age_reg(mr, "logAl", "e_logAl", "logM"),
        "rose19_local_blue": run_age_reg(mr[mr["c"] < 0], "logAl", "e_logAl", "logM"),
    }
    r19_only = mr[~mr["CID"].isin(set(mg["CID"]))].copy()
    p_tests["rose19_nonoverlap_global"] = run_age_reg(r19_only, "logAg", "e_logAg", "logM")
    p_tests["rose19_nonoverlap_pantheonM"] = run_age_reg(r19_only, "logAg", "e_logAg", "HOST_LOGMASS")
    s1, e1 = p_tests["gupta11_all"]["eiv_corr_mz"]["slope"], p_tests["gupta11_all"]["eiv_corr_mz"]["se"]
    s2, e2 = p_tests["rose19_nonoverlap_global"]["eiv_corr_mz"]["slope"], p_tests["rose19_nonoverlap_global"]["eiv_corr_mz"]["se"]
    w1, w2 = 1.0 / (e1 ** 2), 1.0 / (e2 ** 2)
    s_comb = (w1 * s1 + w2 * s2) / (w1 + w2)
    e_comb = float(np.sqrt(1.0 / (w1 + w2)))
    p_tests["combined_global_eiv_corr_mz"] = {
        "slope": float(s_comb), "se": e_comb, "z_stat": float(s_comb / e_comb),
        "n_total": int(len(mg) + len(r19_only)),
    }
    # Joint 200x200 full-covariance EIV cross-check (accounting for shared off-diagonal Pantheon+ calibration covariance)
    idx200 = np.concatenate([mg["row_idx"].values, r19_only["row_idx"].values])
    x200 = np.concatenate([mg["Age"].values.astype(float), r19_only["logAg"].values.astype(float)])
    sx200 = np.maximum(np.concatenate([mg["e_Age"].values.astype(float), r19_only["e_logAg"].values.astype(float)]), 0.1)
    m200 = np.concatenate([mg["M"].values.astype(float), r19_only["logM"].values.astype(float)])
    z200 = np.concatenate([mg["zHD"].values.astype(float), r19_only["zHD"].values.astype(float)])
    y200 = np.concatenate([mg["hr_corr"].values.astype(float), r19_only["hr_corr"].values.astype(float)])
    is_r19_200 = np.concatenate([np.zeros(len(mg)), np.ones(len(r19_only))])
    C200 = cov_p_sys[np.ix_(idx200, idx200)]
    p_tests["combined_global_joint200_eiv_corr_mz"] = fit_eiv_fullcov(
        x200, sx200, y200, C200,
        Z=np.column_stack([m200 - 10.0, z200 - np.mean(z200), is_r19_200]),
        add_sig_int=False,
    )
    out["pantheon_host_ages"] = p_tests

    # Rigault+20 SNfactory
    r20 = data["r20"]
    r20_tests = {}
    for lbl, sub in [("all", r20), ("blue", r20[r20["c"] < 0]), ("red", r20[r20["c"] >= 0])]:
        py = sub["PY"].values / 100.0
        y = sub["DBmagcorr"].values
        hm_r = (sub["logMG"].values >= 10.0).astype(float)
        X1 = np.column_stack([np.ones(len(sub)), py])
        b1 = np.linalg.lstsq(X1, y, rcond=None)[0]
        s2_1 = float(np.sum((y - X1 @ b1) ** 2) / (len(sub) - 2))
        se1 = np.sqrt(np.diag(np.linalg.inv(X1.T @ X1)) * s2_1)
        X2 = np.column_stack([np.ones(len(sub)), py, hm_r])
        b2 = np.linalg.lstsq(X2, y, rcond=None)[0]
        s2_2 = float(np.sum((y - X2 @ b2) ** 2) / (len(sub) - 3))
        se2 = np.sqrt(np.diag(np.linalg.inv(X2.T @ X2)) * s2_2)
        r20_tests[lbl] = {
            "n": int(len(sub)),
            "py_only": float(b1[1]), "py_only_se": float(se1[1]),
            "py_given_m": float(b2[1]), "py_given_m_se": float(se2[1]), "py_given_m_z": float(b2[1] / se2[1]),
            "m_given_py": float(b2[2]), "m_given_py_se": float(se2[2]),
        }
    out["rigault20"] = r20_tests

    # First-principles intrinsic scatter measurements (deduplicated to unique physical SNe for i.i.d. bootstrap)
    p_sc = p_all[mz].sort_values("m_b_corr_err_DIAG").drop_duplicates("CID").reset_index(drop=True)
    alpha_p, beta_p = 0.148, 3.09
    dmB_dx0 = -2.5 / (np.log(10.0) * p_sc["x0"].values)
    var_salt = np.maximum(
        p_sc["mBERR"].values ** 2
        + (alpha_p ** 2) * (p_sc["x1ERR"].values ** 2)
        + (beta_p ** 2) * (p_sc["cERR"].values ** 2)
        + 2.0 * alpha_p * dmB_dx0 * p_sc["COV_x1_x0"].values
        - 2.0 * beta_p * dmB_dx0 * p_sc["COV_c_x0"].values
        - 2.0 * alpha_p * beta_p * p_sc["COV_x1_c"].values,
        1e-6,
    )
    e_p_fp = np.sqrt(var_salt + p_sc["m_b_corr_err_VPEC"].values ** 2 + (0.055 * p_sc["zHD"].values) ** 2)
    e_d_raw = np.sqrt(des["MUERR_RAW"].values ** 2 + des["MUERR_VPEC"].values ** 2 + (0.055 * zHD_d) ** 2)

    def meas_sig_int(r_all, e_all, n_boot=500):
        med = float(np.median(r_all))
        mad = float(1.4826 * np.median(np.abs(r_all - med)))
        ok = np.abs(r_all - med) < 4.0 * mad
        def mle_s(r, e):
            return float(optimize.minimize_scalar(
                lambda s: 0.5 * np.sum(np.log(e ** 2 + s ** 2) + (r - np.mean(r)) ** 2 / (e ** 2 + s ** 2)),
                bounds=(0.0, 0.5), method="bounded",
            ).x)
        r_c, e_c = r_all[ok], e_all[ok]
        s_clip = mle_s(r_c, e_c)
        s_noclip = mle_s(r_all, e_all)
        boots = np.array([mle_s(r_c[ii], e_c[ii]) for ii in (rng.integers(0, len(r_c), len(r_c)) for _ in range(n_boot))])
        return {
            "n_clipped": int(len(r_c)), "n_total": int(len(r_all)),
            "mad": mad, "sig_int": s_clip, "sig_int_unclipped": s_noclip,
            "ucl95": float(np.percentile(boots, 95)),
            "boot_std": float(np.std(boots)),
        }

    out["intrinsic_scatter"] = {
        "pantheon_raw_all": meas_sig_int(p_sc["hr_raw"].values, e_p_fp),
        "pantheon_raw_blue": meas_sig_int(p_sc.loc[p_sc["c"] < 0, "hr_raw"].values, e_p_fp[p_sc["c"].values < 0]),
        "pantheon_raw_blue_lowz": meas_sig_int(
            p_sc.loc[(p_sc["c"] < 0) & (p_sc["zHD"] < 0.15), "hr_raw"].values,
            e_p_fp[(p_sc["c"].values < 0) & (p_sc["zHD"].values < 0.15)],
        ),
        "pantheon_corr_all": meas_sig_int(p_sc["hr_corr"].values, e_p_fp),
        "pantheon_corr_blue": meas_sig_int(p_sc.loc[p_sc["c"] < 0, "hr_corr"].values, e_p_fp[p_sc["c"].values < 0]),
        "pantheon_corr_red": meas_sig_int(p_sc.loc[p_sc["c"] >= 0, "hr_corr"].values, e_p_fp[p_sc["c"].values >= 0]),
        "des_p99_all": meas_sig_int(hr_d[prob_ia > 0.99], e_d_raw[prob_ia > 0.99]),
        "des_p99_blue": meas_sig_int(hr_d[(prob_ia > 0.99) & (c_d < 0)], e_d_raw[(prob_ia > 0.99) & (c_d < 0)]),
        "des_p99_red": meas_sig_int(hr_d[(prob_ia > 0.99) & (c_d >= 0)], e_d_raw[(prob_ia > 0.99) & (c_d >= 0)]),
        "des_p99_Q": meas_sig_int(hr_d[(prob_ia > 0.99) & (is_sf == 0)], e_d_raw[(prob_ia > 0.99) & (is_sf == 0)]),
        "des_p99_SF": meas_sig_int(hr_d[(prob_ia > 0.99) & (is_sf == 1)], e_d_raw[(prob_ia > 0.99) & (is_sf == 1)]),
    }

    # Redshift-binned Pantheon+ raw blue scatter diagnostic (dedicated local RNG; preserves shared rng identically)
    rng_zb = np.random.default_rng(20260421)
    def meas_sig_int_loc(r_all, e_all, n_boot=500):
        med = float(np.median(r_all))
        mad = float(1.4826 * np.median(np.abs(r_all - med)))
        ok = np.abs(r_all - med) < 4.0 * mad
        def mle_s(r, e):
            return float(optimize.minimize_scalar(
                lambda s: 0.5 * np.sum(np.log(e ** 2 + s ** 2) + (r - np.mean(r)) ** 2 / (e ** 2 + s ** 2)),
                bounds=(0.0, 0.5), method="bounded",
            ).x)
        r_c, e_c = r_all[ok], e_all[ok]
        s_clip = mle_s(r_c, e_c)
        boots = np.array([mle_s(r_c[ii], e_c[ii]) for ii in (rng_zb.integers(0, len(r_c), len(r_c)) for _ in range(n_boot))])
        return {"n_clipped": int(len(r_c)), "n_total": int(len(r_all)), "sig_int": s_clip, "ucl95": float(np.percentile(boots, 95))}

    pblue_zbins = []
    z_pb_all = p_sc["zHD"].values.astype(float)
    c_pb_all = p_sc["c"].values.astype(float)
    hr_pb_all = p_sc["hr_raw"].values.astype(float)
    for zlo, zhi in [(0.01, 0.08), (0.08, 0.25), (0.25, 0.50), (0.50, 2.30)]:
        mb = (c_pb_all < 0.0) & (z_pb_all >= zlo) & (z_pb_all < zhi)
        st = meas_sig_int_loc(hr_pb_all[mb], e_p_fp[mb])
        st["z_range"] = f"[{zlo:.2f},{zhi:.2f})"
        st["z_median"] = float(np.median(z_pb_all[mb]))
        pblue_zbins.append(st)
    out["pantheon_raw_blue_zbins"] = pblue_zbins
    return out


# ---------------------------------------------------------------------------
# MODULE 2: Cosmic CSFH x DTD & Galaxy SFH x DTD Forward Model + Variance Bound
# ---------------------------------------------------------------------------
def csfh_md14(z):
    return 0.015 * ((1.0 + z) ** 2.7) / (1.0 + ((1.0 + z) / 2.9) ** 5.6)


def csfh_b13(z):
    return 0.180 / (10.0 ** (-0.997 * (z - 1.243)) + 10.0 ** (0.241 * (z - 1.243)))


def csfh_steep(z):
    return 0.022 * ((1.0 + z) ** 2.2) / (1.0 + ((1.0 + z) / 2.3) ** 5.8)


def get_dtd_specs():
    return {
        "W26_004_m113": ("Wiseman+26 (0.04 Gyr, -1.13)", 0.04, lambda t: np.where(t >= 0.04, t ** (-1.13), 0.0)),
        "M26_004_m107": ("Murakami+26 (0.04 Gyr, -1.07)", 0.04, lambda t: np.where(t >= 0.04, t ** (-1.07), 0.0)),
        "PL_004_m100": ("Power-law (0.04 Gyr, -1.00)", 0.04, lambda t: np.where(t >= 0.04, t ** (-1.00), 0.0)),
        "PL_010_m107": ("Power-law (0.10 Gyr, -1.07)", 0.10, lambda t: np.where(t >= 0.10, t ** (-1.07), 0.0)),
        "PL_004_m120": ("Steep PL (0.04 Gyr, -1.20)", 0.04, lambda t: np.where(t >= 0.04, t ** (-1.20), 0.0)),
        "C14_030_m100": ("Childress+14/Son+25 (0.30 Gyr, -1.00)", 0.01, lambda t: (
            (np.maximum(t / 0.30, 1e-6) ** 10.0) / ((np.maximum(t / 0.30, 1e-6) ** 11.0) + 1.0)
        )),
    }


def spad_moments_at_z(z_obs, csfh_fn, dtd_fn, zg, tage, nt=4000, t_min=0.01):
    t_now = float(np.interp(z_obs, zg, tage))
    tau = np.geomspace(t_min, t_now * 0.9999, nt)
    t_birth = t_now - tau
    z_birth = np.interp(t_birth, tage[::-1], zg[::-1])
    w = csfh_fn(z_birth) * dtd_fn(tau)
    norm = float(np.trapezoid(w, tau))
    p = w / norm
    mean_t = float(np.trapezoid(tau * p, tau))
    std_t = float(np.sqrt(np.trapezoid(((tau - mean_t) ** 2) * p, tau)))
    cdf = integrate.cumulative_trapezoid(p, tau, initial=0.0)
    med_t = float(np.interp(0.5, cdf, tau))
    fp05 = float(np.interp(0.5, tau, cdf))
    fp10 = float(np.interp(1.0, tau, cdf))
    fp20 = float(np.interp(2.0, tau, cdf))
    return {"mean": mean_t, "med": med_t, "std": std_t, "fp05": fp05, "fp10": fp10, "fp20": fp20}


def build_galaxy_ensemble(n_gal=4000, seed=2026, bursty=False, nt=1500):
    rng = np.random.default_rng(seed)
    t_univ0 = 13.10
    tau_base = np.geomspace(0.01, t_univ0 * 0.995, nt)
    # Include exact DTD/sSFR knot points so piecewise quadrature has zero boundary jump
    tau_grid = np.unique(np.concatenate([tau_base, [0.04, 0.10, 0.50, 1.00, 2.00]]))
    nt_eff = len(tau_grid)

    logM = rng.uniform(8.6, 11.5, n_gal)
    p_q = 1.0 / (1.0 + np.exp(-(logM - 9.90) / 0.38))
    is_q = rng.random(n_gal) < p_q

    t_form_lb = np.clip(10.2 + 1.4 * (logM - 10.0) + rng.normal(0.0, 0.9, n_gal), 4.5, t_univ0 - 0.3)
    psi_mat = np.zeros((n_gal, nt_eff), dtype=np.float64)
    t_mwa = np.zeros(n_gal, dtype=np.float64)
    log_ssfr = np.zeros(n_gal, dtype=np.float64)

    for i in range(n_gal):
        t_age_g = t_form_lb[i] - tau_grid
        valid = t_age_g > 0.0
        if not is_q[i]:
            tau_sf = 10.0 ** rng.uniform(0.10, 0.60)
            psi = np.where(valid, t_age_g * np.exp(-t_age_g / tau_sf), 0.0)
            if bursty:
                b_amp = np.exp(rng.normal(0.0, 0.5))
                psi = np.where(tau_grid < 0.3, psi * b_amp, psi)
        else:
            tau_sf = 10.0 ** rng.uniform(-0.35, 0.20)
            t_q_lb = rng.uniform(2.0, max(2.5, t_form_lb[i] - 1.8))
            psi_base = np.where(valid, t_age_g * np.exp(-t_age_g / tau_sf), 0.0)
            q_fac = np.where(
                tau_grid < t_q_lb,
                np.exp(-(t_q_lb - tau_grid) / 0.25) + 10.0 ** rng.uniform(-4.5, -3.0),
                1.0,
            )
            psi = psi_base * q_fac
        m_tot = float(np.trapezoid(psi, tau_grid))
        psi /= m_tot
        psi_mat[i] = psi
        t_mwa[i] = float(np.trapezoid(tau_grid * psi, tau_grid))
        m_rec = float(np.trapezoid(psi[tau_grid <= 0.10], tau_grid[tau_grid <= 0.10])) / 0.10
        log_ssfr[i] = np.log10(max(m_rec / 1e9, 1e-14))

    m_ratio = 10.0 ** (logM - 10.65)
    smf_w = (m_ratio ** (-0.25)) * np.exp(-m_ratio)
    return {
        "tau_grid": tau_grid, "logM": logM, "t_mwa": t_mwa,
        "log_ssfr": log_ssfr, "psi_mat": psi_mat, "smf_w": smf_w,
    }


def evaluate_galaxy_ensemble(ens, dtd_fn, sig_blue_ucl, sig_all_ucl, t_min=0.01):
    # Integrate strictly on smooth support tau >= t_min (t_min is an exact knot in tau_grid)
    tau_full = ens["tau_grid"]
    m_sup = tau_full >= t_min
    tau = tau_full[m_sup]
    phi = dtd_fn(tau)
    W = ens["psi_mat"][:, m_sup] * phi[None, :]
    R_per_M = np.trapezoid(W, tau, axis=1)
    sn_w = ens["smf_w"] * R_per_M
    sn_w /= np.sum(sn_w)

    P_i = W / R_per_M[:, None]
    E_t = np.trapezoid(P_i * tau[None, :], tau, axis=1)
    E_t2 = np.trapezoid(P_i * (tau[None, :] ** 2), tau, axis=1)
    Var_in = np.maximum(E_t2 - E_t ** 2, 0.0)
    fp05 = np.trapezoid(P_i[:, tau <= 0.50], tau[tau <= 0.50], axis=1)
    fp10 = np.trapezoid(P_i[:, tau <= 1.00], tau[tau <= 1.00], axis=1)
    fp20 = np.trapezoid(P_i[:, tau <= 2.00], tau[tau <= 2.00], axis=1)

    mean_p = float(np.sum(sn_w * E_t))
    var_bet = float(np.sum(sn_w * (E_t - mean_p) ** 2))
    var_in = float(np.sum(sn_w * Var_in))
    sig_bet = float(np.sqrt(var_bet))
    sig_in = float(np.sqrt(var_in))
    sig_tot = float(np.sqrt(var_bet + var_in))

    P_stack = np.sum(sn_w[:, None] * P_i, axis=0)
    med_p = float(np.interp(0.5, integrate.cumulative_trapezoid(P_stack, tau, initial=0.0), tau))

    sf_m = ens["log_ssfr"] >= -10.5
    q_m = ~sf_m
    hm_sf = sf_m & (ens["logM"] >= 10.0)
    hm_q = q_m & (ens["logM"] >= 10.0)
    f_sf_sn = float(np.sum(sn_w[sf_m]))
    E_sf = float(np.sum(sn_w[sf_m] * E_t[sf_m]) / np.sum(sn_w[sf_m]))
    E_q = float(np.sum(sn_w[q_m] * E_t[q_m]) / np.sum(sn_w[q_m]))
    dE_hm = float(
        (np.sum(sn_w[hm_q] * E_t[hm_q]) / np.sum(sn_w[hm_q]))
        - (np.sum(sn_w[hm_sf] * E_t[hm_sf]) / np.sum(sn_w[hm_sf]))
    )
    dfp05_hm = float((np.sum(sn_w[hm_sf] * fp05[hm_sf]) / np.sum(sn_w[hm_sf])) - (np.sum(sn_w[hm_q] * fp05[hm_q]) / np.sum(sn_w[hm_q])))
    dfp10_hm = float((np.sum(sn_w[hm_sf] * fp10[hm_sf]) / np.sum(sn_w[hm_sf])) - (np.sum(sn_w[hm_q] * fp10[hm_q]) / np.sum(sn_w[hm_q])))
    dfp20_hm = float((np.sum(sn_w[hm_sf] * fp20[hm_sf]) / np.sum(sn_w[hm_sf])) - (np.sum(sn_w[hm_q] * fp20[hm_q]) / np.sum(sn_w[hm_q])))

    t_mwa = ens["t_mwa"]
    mean_mwa = float(np.sum(sn_w * t_mwa))
    K_all = float(np.sum(sn_w * (E_t - mean_p) * (t_mwa - mean_mwa)) / np.sum(sn_w * (t_mwa - mean_mwa) ** 2))
    mwa_sf_mean = float(np.sum(sn_w[sf_m] * t_mwa[sf_m]) / np.sum(sn_w[sf_m]))
    K_sf = float(
        np.sum(sn_w[sf_m] * (E_t[sf_m] - E_sf) * (t_mwa[sf_m] - mwa_sf_mean))
        / np.sum(sn_w[sf_m] * (t_mwa[sf_m] - mwa_sf_mean) ** 2)
    )

    return {
        "mean_tprog": mean_p, "med_tprog": med_p, "f_SF_sn": f_sf_sn,
        "E_tprog_SF": E_sf, "E_tprog_Q": E_q,
        "dE_tprog_HM_Q_minus_SF": dE_hm,
        "dfp05_HM": dfp05_hm, "dfp10_HM": dfp10_hm, "dfp20_HM": dfp20_hm,
        "sig_within": sig_in, "sig_between": sig_bet, "sig_tot": sig_tot,
        "K_all": K_all, "K_SF": K_sf,
        "s_max_within_blue95": sig_blue_ucl / sig_in,
        "s_max_tot_blue95": sig_blue_ucl / sig_tot,
        "s_max_tot_all95": sig_all_ucl / sig_tot,
        "chung26_sig_within_if_s012": 0.12 * sig_in,
        "chung26_sig_tot_if_s012": 0.12 * sig_tot,
        "chung26_pred_dHR_HM_if_s012": 0.12 * dE_hm,
        "son25_pred_dHR_HM_if_s003": 0.03 * dE_hm,
    }


def run_sfh_dtd_module(emp_res, data=None):
    zg_lcdm, tage_lcdm, t0_lcdm = make_age_grid(0.315, 67.4, -1.0, 0.0)
    zg_desi, tage_desi, t0_desi = make_age_grid(0.353, 64.0, -0.42, -1.75)

    dtds = get_dtd_specs()
    csfhs = {"MD14": csfh_md14, "B13": csfh_b13, "Steep_TITAN": csfh_steep}

    cosmic_grid = {}
    for cname, cfn in csfhs.items():
        cosmic_grid[cname] = {}
        for dkey, (_, tmin, dfn) in dtds.items():
            st0 = spad_moments_at_z(0.0, cfn, dfn, zg_lcdm, tage_lcdm, nt=4000, t_min=tmin)
            st1 = spad_moments_at_z(1.0, cfn, dfn, zg_lcdm, tage_lcdm, nt=4000, t_min=tmin)
            st0_d = spad_moments_at_z(0.0, cfn, dfn, zg_desi, tage_desi, nt=4000, t_min=tmin)
            st1_d = spad_moments_at_z(1.0, cfn, dfn, zg_desi, tage_desi, nt=4000, t_min=tmin)
            cosmic_grid[cname][dkey] = {
                "z0": st0, "z1": st1,
                "dMean_0_1": st0["mean"] - st1["mean"],
                "dMed_0_1": st0["med"] - st1["med"],
                "dfp05_0_1": st1["fp05"] - st0["fp05"],
                "dfp10_0_1": st1["fp10"] - st0["fp10"],
                "dfp20_0_1": st1["fp20"] - st0["fp20"],
                "dMean_0_1_DESIcosmo": st0_d["mean"] - st1_d["mean"],
                "dMed_0_1_DESIcosmo": st0_d["med"] - st1_d["med"],
            }

    sig_blue_ucl = emp_res["intrinsic_scatter"]["pantheon_raw_blue"]["ucl95"]
    sig_all_ucl = emp_res["intrinsic_scatter"]["pantheon_raw_all"]["ucl95"]
    ens_smooth = build_galaxy_ensemble(n_gal=4000, seed=2026, bursty=False, nt=1500)
    ens_bursty = build_galaxy_ensemble(n_gal=4000, seed=2027, bursty=True, nt=1500)

    gal_res = {dkey: evaluate_galaxy_ensemble(ens_smooth, dfn, sig_blue_ucl, sig_all_ucl, t_min=tmin) for dkey, (_, tmin, dfn) in dtds.items()}
    gal_res_bursty = {dkey: evaluate_galaxy_ensemble(ens_bursty, dfn, sig_blue_ucl, sig_all_ucl, t_min=tmin) for dkey, (_, tmin, dfn) in dtds.items()}

    des_hm_sf = emp_res["des_dovekie"]["high_mass_p99"]["sf_minus_q"]
    des_hm_se = emp_res["des_dovekie"]["high_mass_p99"]["se"]
    des_blue_sf = emp_res["des_dovekie"]["blue_hm_p99"]["sf_minus_q"]
    des_blue_se = emp_res["des_dovekie"]["blue_hm_p99"]["se"]
    p_glob_s = emp_res["pantheon_host_ages"]["combined_global_eiv_corr_mz"]["slope"]
    p_glob_se = emp_res["pantheon_host_ages"]["combined_global_eiv_corr_mz"]["se"]

    g_m26 = gal_res["M26_004_m107"]
    dE_hm_m26 = g_m26["dE_tprog_HM_Q_minus_SF"]
    K_all_m26 = g_m26["K_all"]

    s_from_des = -des_hm_sf / dE_hm_m26
    se_from_des = des_hm_se / dE_hm_m26
    s_from_des_blue = -des_blue_sf / dE_hm_m26
    se_from_des_blue = des_blue_se / dE_hm_m26
    s_from_p = p_glob_s / K_all_m26
    se_from_p = p_glob_se / K_all_m26
    w_d, w_p = 1.0 / (se_from_des ** 2), 1.0 / (se_from_p ** 2)
    s_prog_joint = (w_d * s_from_des + w_p * s_from_p) / (w_d + w_p)
    se_s_prog_joint = float(np.sqrt(1.0 / (w_d + w_p)))
    s_from_des_titan = -des_hm_sf / 3.30
    se_from_des_titan = des_hm_se / 3.30

    d_4cell = emp_res["des_dovekie"]["four_cell_p99_x05"]["sf_q_low_x1"]["val"]
    se_4cell = emp_res["des_dovekie"]["four_cell_p99_x05"]["sf_q_low_x1"]["se"]
    d_4cell_x10 = emp_res["des_dovekie"]["four_cell_p99_x10"]["sf_q_low_x1"]["val"]
    se_4cell_x10 = emp_res["des_dovekie"]["four_cell_p99_x10"]["sf_q_low_x1"]["se"]
    d_4cell_all_x10 = emp_res["des_dovekie"]["four_cell_all_x10"]["sf_q_low_x1"]["val"]
    se_4cell_all_x10 = emp_res["des_dovekie"]["four_cell_all_x10"]["sf_q_low_x1"]["se"]
    d_4cell_x00 = emp_res["des_dovekie"]["four_cell_p99_x00"]["sf_q_low_x1"]["val"]
    se_4cell_x00 = emp_res["des_dovekie"]["four_cell_p99_x00"]["sf_q_low_x1"]["se"]
    dfp1_hm = g_m26["dfp10_HM"]
    d_deconv = des_hm_sf / dfp1_hm
    se_deconv = des_hm_se / dfp1_hm
    d_local_env = emp_res["rigault20"]["blue"]["py_given_m"]
    se_local_env = emp_res["rigault20"]["blue"]["py_given_m_se"]

    sig_tot_cosmic_m26 = cosmic_grid["MD14"]["M26_004_m107"]["z0"]["std"]
    s_max_cosmic_blue95 = sig_blue_ucl / sig_tot_cosmic_m26

    z_curve = np.linspace(0.0, 2.30, 231)
    _, tmin_m26, dfn_m26_c = dtds["M26_004_m107"]
    _, tmin_c14, dfn_c14_c = dtds["C14_030_m100"]
    m26_moments = [spad_moments_at_z(z, csfh_md14, dfn_m26_c, zg_lcdm, tage_lcdm, nt=2000, t_min=tmin_m26) for z in z_curve]
    mean_t_m26 = np.array([m["mean"] for m in m26_moments])
    std_t_m26 = np.array([m["std"] for m in m26_moments])
    fp10_m26 = np.array([m["fp10"] for m in m26_moments])
    med_t_c14 = np.array([spad_moments_at_z(z, csfh_b13, dfn_c14_c, zg_desi, tage_desi, nt=2000, t_min=tmin_c14)["med"] for z in z_curve])

    # Diagnostic quantifying the z=0 vs across-redshift SPAD & galaxy-ensemble dispersion mismatch
    z_matched_diag = None
    gal_z_evol = None
    if data is not None:
        p_all = data["p_all"]
        p_sc = p_all[p_all["zHD"].values > 0.01].sort_values("m_b_corr_err_DIAG").drop_duplicates("CID")
        z_p_blue = p_sc.loc[p_sc["c"].values < 0.0, "zHD"].values.astype(float)
        z_p_blue_lo = z_p_blue[z_p_blue < 0.15]
        des_df = data["des"]
        p99_d = des_df["PROBIA_BEAMS"].values > 0.99
        z_d_blue = des_df.loc[p99_d & (des_df["c"].values < 0.0), "zHD"].values.astype(float)
        z_d_hm = des_df.loc[p99_d & (des_df["HOST_LOGMASS"].values >= 10.0), "zHD"].values.astype(float)
        sig_d_blue_ucl = emp_res["intrinsic_scatter"]["des_p99_blue"]["ucl95"]

        m_sn = np.interp(z_p_blue, z_curve, mean_t_m26)
        s_sn = np.interp(z_p_blue, z_curve, std_t_m26)
        rms_within_z = float(np.sqrt(np.mean(s_sn ** 2)))
        tot_zmix_std = float(np.sqrt(np.mean(s_sn ** 2) + np.var(m_sn)))
        s_sn_lo = np.interp(z_p_blue_lo, z_curve, std_t_m26)
        rms_within_z_lo = float(np.sqrt(np.mean(s_sn_lo ** 2)))
        sig_blue_lo_ucl = emp_res["intrinsic_scatter"]["pantheon_raw_blue_lowz"]["ucl95"]
        dmean_0_1_m26 = cosmic_grid["MD14"]["M26_004_m107"]["dMean_0_1"]

        # Full 18-model (3 CSFH x 6 DTD) redshift-matched unselected cosmic SPAD grid (dz=0.01)
        z_grid18 = np.linspace(0.0, 2.0, 201)
        all18 = {}
        s0_l, szm_l, slo_l = [], [], []
        d0_l, dzm_l, dlo_l = [], [], []
        for cname, cfn in csfhs.items():
            all18[cname] = {}
            for dkey, (_, tmin, dfn) in dtds.items():
                m18 = [spad_moments_at_z(zv, cfn, dfn, zg_lcdm, tage_lcdm, nt=1000, t_min=tmin) for zv in z_grid18]
                st18 = np.array([m["std"] for m in m18])
                dm01 = cosmic_grid[cname][dkey]["dMean_0_1"]
                st0 = cosmic_grid[cname][dkey]["z0"]["std"]
                st_pb = float(np.sqrt(np.mean(np.interp(z_p_blue, z_grid18, st18) ** 2)))
                st_lo = float(np.sqrt(np.mean(np.interp(z_p_blue_lo, z_grid18, st18) ** 2)))
                st_db = float(np.sqrt(np.mean(np.interp(z_d_blue, z_grid18, st18) ** 2)))
                s0v = sig_blue_ucl / st0; szmv = sig_blue_ucl / st_pb; slov = sig_blue_lo_ucl / st_lo
                s0_l.append(s0v); szm_l.append(szmv); slo_l.append(slov)
                d0_l.append(s0v * dm01); dzm_l.append(szmv * dm01); dlo_l.append(slov * dm01)
                all18[cname][dkey] = {
                    "std_z0": float(st0), "s_max_z0": float(s0v), "dmu_z1_z0": float(s0v * dm01),
                    "std_pblue_rms": st_pb, "s_max_pblue_rms": float(szmv), "dmu_z1_pblue_rms": float(szmv * dm01),
                    "std_lowz_rms": st_lo, "s_max_lowz_rms": float(slov), "dmu_z1_lowz_rms": float(slov * dm01),
                    "std_desblue_rms": st_db, "s_max_desblue_rms": float(sig_d_blue_ucl / st_db),
                }

        z_matched_diag = {
            "pantheon_blue_n": int(len(z_p_blue)),
            "pantheon_blue_z_median": float(np.median(z_p_blue)),
            "pantheon_blue_z_mean": float(np.mean(z_p_blue)),
            "pantheon_blue_z_p90": float(np.percentile(z_p_blue, 90)),
            "des_blue_n": int(len(z_d_blue)),
            "des_blue_z_median": float(np.median(z_d_blue)),
            "des_hm_n": int(len(z_d_hm)),
            "des_hm_z_median": float(np.median(z_d_hm)),
            "unselected_z0_std_Gyr": float(sig_tot_cosmic_m26),
            "s_max_unselected_z0": float(s_max_cosmic_blue95),
            "dmu_z1_unselected_z0": float(s_max_cosmic_blue95 * dmean_0_1_m26),
            "z_matched_rms_within_z_std_Gyr": rms_within_z,
            "s_max_z_matched_within_z": float(sig_blue_ucl / rms_within_z),
            "dmu_z1_z_matched_within_z": float((sig_blue_ucl / rms_within_z) * dmean_0_1_m26),
            "z_matched_total_mixture_std_Gyr": tot_zmix_std,
            "s_max_z_matched_total_mixture": float(sig_blue_ucl / tot_zmix_std),
            "dmu_z1_z_matched_total_mixture": float((sig_blue_ucl / tot_zmix_std) * dmean_0_1_m26),
            "lowz_lt_015_n": int(len(z_p_blue_lo)),
            "lowz_lt_015_z_median": float(np.median(z_p_blue_lo)),
            "lowz_lt_015_ucl95": float(sig_blue_lo_ucl),
            "lowz_lt_015_rms_std_Gyr": rms_within_z_lo,
            "s_max_lowz_z_matched": float(sig_blue_lo_ucl / rms_within_z_lo),
            "dmu_z1_lowz_z_matched": float((sig_blue_lo_ucl / rms_within_z_lo) * dmean_0_1_m26),
            "pantheon_blue_zbins_md14_m26": [
                dict(
                    zb,
                    md14_m26_rms_std_Gyr=(
                        rms_b := float(np.sqrt(np.mean(np.interp(
                            z_p_blue[(z_p_blue >= float(zb["z_range"].split(",")[0][1:])) & (z_p_blue < float(zb["z_range"].split(",")[1][:-1]))],
                            z_curve, std_t_m26,
                        ) ** 2)))
                    ),
                    s_max_ucl95=float(zb["ucl95"] / rms_b),
                    dmu_z1_ucl95=float((zb["ucl95"] / rms_b) * dmean_0_1_m26),
                )
                for zb in emp_res.get("pantheon_raw_blue_zbins", [])
            ],
            "all_18_models": all18,
            "ranges_all_18": {
                "s_max_z0": [float(min(s0_l)), float(max(s0_l))],
                "dmu_z1_z0": [float(min(d0_l)), float(max(d0_l))],
                "s_max_pblue_rms": [float(min(szm_l)), float(max(szm_l))],
                "dmu_z1_pblue_rms": [float(min(dzm_l)), float(max(dzm_l))],
                "s_max_lowz_rms": [float(min(slo_l)), float(max(slo_l))],
                "dmu_z1_lowz_rms": [float(min(dlo_l)), float(max(dlo_l))],
            },
        }

        # Galaxy SFH x DTD ensemble lookback-time evolution over DES-Dovekie HM & Pantheon+ blue redshifts
        tau_full = ens_smooth["tau_grid"]
        t_005 = float(np.interp(0.05, zg_lcdm, tage_lcdm))
        z_pts = np.array([0.05, 0.15, 0.25, 0.35, 0.50, 0.65, 0.80, 1.00])
        shifted = []
        for z_obs in z_pts:
            t_obs = float(np.interp(z_obs, zg_lcdm, tage_lcdm))
            dt_lb = max(t_005 - t_obs, 0.0)
            m_all = tau_full <= t_obs * 0.995
            tau_a = tau_full[m_all]
            tau_old = tau_a + dt_lb
            idx_hi = np.clip(np.searchsorted(tau_full, tau_old), 1, len(tau_full) - 1)
            idx_lo = idx_hi - 1
            frac = np.clip((tau_old - tau_full[idx_lo]) / (tau_full[idx_hi] - tau_full[idx_lo]), 0.0, 1.0)
            in_rng = tau_old <= tau_full[-1]
            psi_z = ((1.0 - frac)[None, :] * ens_smooth["psi_mat"][:, idx_lo] + frac[None, :] * ens_smooth["psi_mat"][:, idx_hi]) * in_rng[None, :]
            m_tot = np.trapezoid(psi_z, tau_a, axis=1)
            valid = m_tot > 1e-8
            psi_z = psi_z[valid] / m_tot[valid, None]
            m_rec = np.trapezoid(psi_z[:, tau_a <= 0.10], tau_a[tau_a <= 0.10], axis=1) / 0.10
            lssfr_z = np.log10(np.maximum(m_rec / 1e9, 1e-14))
            shifted.append((z_obs, tau_a, psi_z, ens_smooth["logM"][valid], ens_smooth["smf_w"][valid], lssfr_z))

        gal_z_evol = {}
        for dkey, (_, tmin, dfn) in dtds.items():
            dE_l, sin_l, stot_l = [], [], []
            for z_obs, tau_a, psi_z, logM_z, smf_w_z, lssfr_z in shifted:
                m_sup = tau_a >= tmin
                tau = tau_a[m_sup]
                W = psi_z[:, m_sup] * dfn(tau)[None, :]
                R = np.trapezoid(W, tau, axis=1)
                ok = R > 0
                W, R, logM_o, smf_o, ls_o = W[ok], R[ok], logM_z[ok], smf_w_z[ok], lssfr_z[ok]
                sn_w = smf_o * R; sn_w /= np.sum(sn_w)
                P_i = W / R[:, None]
                E_t = np.trapezoid(P_i * tau[None, :], tau, axis=1)
                E_t2 = np.trapezoid(P_i * (tau[None, :] ** 2), tau, axis=1)
                Var_in = np.maximum(E_t2 - E_t ** 2, 0.0)
                mp = float(np.sum(sn_w * E_t))
                sin_l.append(float(np.sqrt(np.sum(sn_w * Var_in))))
                stot_l.append(float(np.sqrt(np.sum(sn_w * (Var_in + (E_t - mp) ** 2)))))
                hm_sf = (ls_o >= -10.5) & (logM_o >= 10.0)
                hm_q = (ls_o < -10.5) & (logM_o >= 10.0)
                dE_l.append(float(np.sum(sn_w[hm_q] * E_t[hm_q]) / np.sum(sn_w[hm_q]) - np.sum(sn_w[hm_sf] * E_t[hm_sf]) / np.sum(sn_w[hm_sf])))
            dE_des = float(np.mean(np.interp(np.clip(z_d_hm, 0.05, 1.00), z_pts, dE_l)))
            sin_pb = float(np.sqrt(np.mean(np.interp(np.clip(z_p_blue, 0.05, 1.00), z_pts, sin_l) ** 2)))
            stot_pb = float(np.sqrt(np.mean(np.interp(np.clip(z_p_blue, 0.05, 1.00), z_pts, stot_l) ** 2)))
            gal_z_evol[dkey] = {
                "dE_HM_z005": float(dE_l[0]),
                "dE_HM_z050": float(dE_l[4]),
                "dE_HM_DES_zweighted": dE_des,
                "chung26_pred_dHR_HM_DES_zweighted": float(0.12 * dE_des),
                "chung26_fixed_gap_sigma_DES_zweighted": float((0.12 * dE_des - des_hm_sf) / des_hm_se),
                "pblue_zweighted_sig_within": sin_pb,
                "pblue_zweighted_s_max_within": float(sig_blue_ucl / sin_pb),
                "pblue_zweighted_sig_tot": stot_pb,
                "pblue_zweighted_s_max_tot": float(sig_blue_ucl / stot_pb),
            }

    dt_mean_m26 = mean_t_m26[0] - mean_t_m26
    dfp10_m26 = fp10_m26 - fp10_m26[0]
    dt_med_c14 = med_t_c14[0] - med_t_c14

    # Keep the original 7 scenario keys in their original order so RNG seeds (200..206, 300..306)
    # remain bit-exact; append new x1-cut and cut-free step sensitivity scenarios after them.
    scenarios = {
        "S0_base": {
            "label": "Baseline (zero residual age bias)",
            "dmu_curve": np.zeros_like(z_curve),
            "dmu_se_curve": np.zeros_like(z_curve),
        },
        "S2_emp_linear": {
            "label": "Empirically constrained linear progenitor-age (joint DES+P+, MD14+M26 mean)",
            "dmu_curve": (-s_prog_joint) * dt_mean_m26,
            "dmu_se_curve": se_s_prog_joint * dt_mean_m26,
        },
        "S2b_emp_linear_TITAN": {
            "label": "Linear progenitor-age (DES HM + TITAN dE=3.30 Gyr, MD14+M26 mean)",
            "dmu_curve": (-s_from_des_titan) * dt_mean_m26,
            "dmu_se_curve": se_from_des_titan * dt_mean_m26,
        },
        "S3_emp_step": {
            "label": "Two-population prompt/delayed step (DES 4-cell x1<-0.5, t_crit=1 Gyr)",
            "dmu_curve": d_4cell * dfp10_m26,
            "dmu_se_curve": se_4cell * dfp10_m26,
        },
        "S3b_local_env": {
            "label": "Conservative local-sSFR upper envelope (Rigault+20 blue PY|M, t_crit=1 Gyr)",
            "dmu_curve": d_local_env * dfp10_m26,
            "dmu_se_curve": se_local_env * dfp10_m26,
        },
        "S4_var_ceiling": {
            "label": "Conditional cosmic-SPAD variance benchmark (P+ blue across-z 95% UCL / unselected z=0 sigma_tot)",
            "dmu_curve": s_max_cosmic_blue95 * dt_mean_m26,
            "dmu_se_curve": np.zeros_like(z_curve),
        },
        "S5_Son25_ref": {
            "label": "Son+25 / Chung+26 uncorrected benchmark (0.030 mag/Gyr x B13+C14 median)",
            "dmu_curve": 0.030 * dt_med_c14,
            "dmu_se_curve": 0.004 * dt_med_c14,
        },
        "S3_emp_step_x10": {
            "label": "Two-population prompt/delayed step (DES 4-cell x1<-1.0, t_crit=1 Gyr)",
            "dmu_curve": d_4cell_x10 * dfp10_m26,
            "dmu_se_curve": se_4cell_x10 * dfp10_m26,
        },
        "S3_emp_step_deconv": {
            "label": "Two-population prompt/delayed step (cut-free deconvolved DES HM SF-Q, t_crit=1 Gyr)",
            "dmu_curve": d_deconv * dfp10_m26,
            "dmu_se_curve": se_deconv * dfp10_m26,
        },
    }

    dmu_table = {}
    for skey, sc in scenarios.items():
        dmu_table[skey] = {
            "label": sc["label"],
            "dmu_at_z": {f"{z:.2f}": float(np.interp(z, z_curve, sc["dmu_curve"])) for z in [0.0, 0.2, 0.5, 0.8, 1.0, 1.5]},
            "dmu_se_at_z": {f"{z:.2f}": float(np.interp(z, z_curve, sc["dmu_se_curve"])) for z in [0.0, 0.2, 0.5, 0.8, 1.0, 1.5]},
        }

    # Sensitivity matrix across ALL (CSFH x DTD)
    dmu_z1_sensitivity = {}
    for cname in csfhs:
        dmu_z1_sensitivity[cname] = {}
        for dkey in dtds:
            g = gal_res[dkey]
            cg = cosmic_grid[cname][dkey]
            s_d = -des_hm_sf / g["dE_tprog_HM_Q_minus_SF"]
            se_d = des_hm_se / g["dE_tprog_HM_Q_minus_SF"]
            s_p = p_glob_s / g["K_all"]
            se_p = p_glob_se / g["K_all"]
            sj = (s_d / se_d**2 + s_p / se_p**2) / (1.0 / se_d**2 + 1.0 / se_p**2)
            sej = float(np.sqrt(1.0 / (1.0 / se_d**2 + 1.0 / se_p**2)))
            d_dec_m = des_hm_sf / g["dfp10_HM"]
            se_dec_m = des_hm_se / g["dfp10_HM"]
            dmu_z1_sensitivity[cname][dkey] = {
                "s_prog_joint": float(sj), "s_prog_se": sej,
                "dmu_z1_lin_mean": float((-sj) * cg["dMean_0_1"]),
                "dmu_z1_lin_se": float(sej * cg["dMean_0_1"]),
                "dmu_z1_step_1Gyr": float(d_4cell * cg["dfp10_0_1"]),
                "dmu_z1_step_se": float(se_4cell * cg["dfp10_0_1"]),
                "dmu_z1_step_x10_1Gyr": float(d_4cell_x10 * cg["dfp10_0_1"]),
                "dmu_z1_step_x10_se": float(se_4cell_x10 * cg["dfp10_0_1"]),
                "dmu_z1_step_deconv_1Gyr": float(d_dec_m * cg["dfp10_0_1"]),
                "dmu_z1_step_deconv_se": float(se_dec_m * cg["dfp10_0_1"]),
                "dmu_z1_var_ceiling": float((sig_blue_ucl / cg["z0"]["std"]) * cg["dMean_0_1"]),
            }

    return {
        "cosmic_ages": {"Planck_LCDM_Gyr": t0_lcdm, "DESI_w0wa_Gyr": t0_desi},
        "cosmic_spad_grid": cosmic_grid,
        "galaxy_ensemble_smooth": gal_res,
        "galaxy_ensemble_bursty": gal_res_bursty,
        "inferred_parameters": {
            "s_prog_from_des_hm": {"val": float(s_from_des), "se": float(se_from_des)},
            "s_prog_from_des_blue_hm": {"val": float(s_from_des_blue), "se": float(se_from_des_blue)},
            "s_prog_from_des_titan330": {"val": float(s_from_des_titan), "se": float(se_from_des_titan)},
            "s_prog_from_pantheon_global": {"val": float(s_from_p), "se": float(se_from_p)},
            "s_prog_joint": {"val": float(s_prog_joint), "se": se_s_prog_joint},
            "s_max_cosmic_spad_blue95": float(s_max_cosmic_blue95),
            "s_max_within_host_blue95": float(g_m26["s_max_within_blue95"]),
            "delta_PD_4cell": {"val": float(d_4cell), "se": float(se_4cell)},
            "delta_PD_4cell_x10": {"val": float(d_4cell_x10), "se": float(se_4cell_x10)},
            "delta_PD_4cell_all_x10": {"val": float(d_4cell_all_x10), "se": float(se_4cell_all_x10)},
            "delta_PD_4cell_x00": {"val": float(d_4cell_x00), "se": float(se_4cell_x00)},
            "delta_PD_deconv_HM": {"val": float(d_deconv), "se": float(se_deconv)},
            "delta_PD_local_env": {"val": float(d_local_env), "se": float(se_local_env)},
        },
        "dmu_table": dmu_table,
        "dmu_z1_sensitivity": dmu_z1_sensitivity,
        "z_matched_spad_diagnostics": z_matched_diag,
        "galaxy_ensemble_z_evolution": gal_z_evol,
        "z_curve": z_curve,
        "scenarios_raw": scenarios,
        "basis_curves": {
            "dt_mean_m26": dt_mean_m26,
            "dfp10_m26": dfp10_m26,
            "dt_med_c14": dt_med_c14,
        },
    }


# ---------------------------------------------------------------------------
# MODULE 3: Full-Covariance Cosmological Likelihood Propagation + emcee MCMC
# ---------------------------------------------------------------------------
def split_rhat(chain_3d):
    n_steps, n_walk, n_dim = chain_3d.shape
    half = n_steps // 2
    chains = np.concatenate([chain_3d[:half], chain_3d[half : 2 * half]], axis=1)
    n = chains.shape[0]
    means = np.mean(chains, axis=0)
    vars_ = np.var(chains, axis=0, ddof=1)
    W = np.mean(vars_, axis=0)
    B = n * np.var(means, axis=0, ddof=1)
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    return np.sqrt(var_hat / np.maximum(W, 1e-15))


def run_mcmc_w0wa_joint(sn_like, n_walkers=32, n_steps=4000, burn=1200, n_gl=64, seed=101,
                        nuisance_prior=None, nuisance_flat_bounds=None, nuisance_init=0.0):
    has_nuis = (nuisance_prior is not None) or (nuisance_flat_bounds is not None)
    ndim = 6 if has_nuis else 5

    def log_prob_scalar(theta):
        om, h, obh2, w0, wa = theta[:5]
        if not (0.10 < om < 0.65 and 0.45 < h < 0.90 and 0.018 < obh2 < 0.027
                and -2.5 < w0 < 0.5 and -4.0 < wa < 2.0):
            return -np.inf
        if w0 + wa > 0.0:
            return -np.inf
        c2_bc = chi2_desi_cmb(om, h, obh2, w0=w0, wa=wa, n_gl=n_gl)
        if c2_bc >= 1e11:
            return -np.inf
        if not has_nuis:
            c2_sn = sn_like.chi2(om, w0=w0, wa=wa, A=0.0)
            c2_prior = 0.0
        elif nuisance_prior is not None:
            A = theta[5]
            mu_A, sig_A = nuisance_prior
            if abs(A - mu_A) > 6.0 * sig_A:
                return -np.inf
            c2_sn = sn_like.chi2(om, w0=w0, wa=wa, A=A)
            c2_prior = ((A - mu_A) / sig_A) ** 2
        else:
            A = theta[5]
            lo_A, hi_A = nuisance_flat_bounds
            if not (lo_A <= A <= hi_A):
                return -np.inf
            c2_sn = sn_like.chi2(om, w0=w0, wa=wa, A=A)
            c2_prior = 0.0
        if c2_sn >= 1e11:
            return -np.inf
        return -0.5 * (c2_bc + c2_sn + c2_prior)

    def log_prob_vec(theta_mat):
        # theta_mat: (M, ndim)
        om = theta_mat[:, 0]; h = theta_mat[:, 1]; obh2 = theta_mat[:, 2]
        w0 = theta_mat[:, 3]; wa = theta_mat[:, 4]
        out = np.full(len(om), -np.inf, dtype=np.float64)
        ok = (
            (om > 0.10) & (om < 0.65) & (h > 0.45) & (h < 0.90)
            & (obh2 > 0.018) & (obh2 < 0.027)
            & (w0 > -2.5) & (w0 < 0.5) & (wa > -4.0) & (wa < 2.0)
            & ((w0 + wa) <= 0.0)
        )
        if nuisance_prior is not None:
            A_all = theta_mat[:, 5]
            mu_A, sig_A = nuisance_prior
            ok &= np.abs(A_all - mu_A) <= 6.0 * sig_A
        elif nuisance_flat_bounds is not None:
            A_all = theta_mat[:, 5]
            lo_A, hi_A = nuisance_flat_bounds
            ok &= (A_all >= lo_A) & (A_all <= hi_A)
        if not np.any(ok):
            return out
        c2_bc = chi2_desi_cmb_batch(om[ok], h[ok], obh2[ok], w0[ok], wa[ok], n_gl=n_gl)
        if not has_nuis:
            c2_sn = sn_like.chi2_batch(om[ok], w0[ok], wa[ok], A=None)
            c2_pr = 0.0
        elif nuisance_prior is not None:
            A_ok = theta_mat[ok, 5]
            c2_sn = sn_like.chi2_batch(om[ok], w0[ok], wa[ok], A=A_ok)
            c2_pr = ((A_ok - nuisance_prior[0]) / nuisance_prior[1]) ** 2
        else:
            A_ok = theta_mat[ok, 5]
            c2_sn = sn_like.chi2_batch(om[ok], w0[ok], wa[ok], A=A_ok)
            c2_pr = 0.0
        tot = c2_bc + c2_sn + c2_pr
        good = (c2_bc < 1e11) & (c2_sn < 1e11)
        vals = np.full(int(np.sum(ok)), -np.inf, dtype=np.float64)
        vals[good] = -0.5 * tot[good]
        out[ok] = vals
        return out

    a_init = nuisance_prior[0] if nuisance_prior is not None else nuisance_init
    x0 = [0.315, 0.675, 0.0224, -0.80, -0.70] + ([a_init] if has_nuis else [])
    r_map = optimize.minimize(lambda x: -2.0 * log_prob_scalar(x), x0, method="Nelder-Mead", options={"maxiter": 5000})
    map_x = r_map.x
    chi2_map = float(r_map.fun)

    def c2_lcdm(x3):
        om, h, obh2 = x3[:3]
        if not (0.10 < om < 0.65 and 0.45 < h < 0.90 and 0.018 < obh2 < 0.027):
            return 1e12
        if not has_nuis:
            A = 0.0; c2_p = 0.0
        elif nuisance_prior is not None:
            A = x3[3]; c2_p = ((A - nuisance_prior[0]) / nuisance_prior[1]) ** 2
        else:
            A = x3[3]
            if not (nuisance_flat_bounds[0] <= A <= nuisance_flat_bounds[1]):
                return 1e12
            c2_p = 0.0
        return chi2_desi_cmb(om, h, obh2, -1.0, 0.0, n_gl=n_gl) + sn_like.chi2(om, -1.0, 0.0, A=A) + c2_p

    x0_l = [0.312, 0.676, 0.0224] + ([a_init] if has_nuis else [])
    r_lcdm = optimize.minimize(c2_lcdm, x0_l, method="Nelder-Mead", options={"maxiter": 4000})
    dchi2_lcdm = max(float(r_lcdm.fun - chi2_map), 0.0)
    p_lcdm = float(stats.chi2.sf(dchi2_lcdm, df=2))
    sig_lcdm = float(stats.norm.isf(max(p_lcdm, 1e-300) / 2.0))

    rng = np.random.default_rng(seed)
    a_scale = nuisance_prior[1] * 0.3 if nuisance_prior is not None else 0.004
    scales = np.array([0.005, 0.004, 0.0001, 0.03, 0.12] + ([a_scale] if has_nuis else []))
    p_init = map_x[None, :] + rng.normal(0.0, 1.0, (n_walkers, ndim)) * scales[None, :]
    for w_i in range(n_walkers):
        while not np.isfinite(log_prob_scalar(p_init[w_i])):
            p_init[w_i] = map_x + rng.normal(0.0, 0.25, ndim) * scales

    sampler = emcee.EnsembleSampler(n_walkers, ndim, log_prob_vec, vectorize=True)
    sampler._random = np.random.RandomState(seed)
    sampler.run_mcmc(p_init, n_steps, progress=False)
    chain = sampler.get_chain(discard=burn)
    rhat = split_rhat(chain)
    tau_arr = sampler.get_autocorr_time(discard=burn, quiet=True)
    max_tau = float(np.max(tau_arr))
    flat = chain.reshape(-1, ndim)
    om_s, h_s, w0_s, wa_s = flat[:, 0], flat[:, 1], flat[:, 3], flat[:, 4]
    q0_s = 0.5 * om_s + 0.5 * (1.0 - om_s) * (1.0 + 3.0 * w0_s)

    def summ(arr):
        return {
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr)),
            "p16": float(np.percentile(arr, 16)),
            "p50": float(np.percentile(arr, 50)),
            "p84": float(np.percentile(arr, 84)),
        }

    res_out = {
        "Om": summ(om_s), "h": summ(h_s), "w0": summ(w0_s), "wa": summ(wa_s), "q0": summ(q0_s),
        "P_decelerating_q0_gt_0": float(np.mean(q0_s > 0.0)),
        "map": {
            "Om": float(map_x[0]), "h": float(map_x[1]), "w0": float(map_x[3]), "wa": float(map_x[4]),
            "q0": float(0.5 * map_x[0] + 0.5 * (1.0 - map_x[0]) * (1.0 + 3.0 * map_x[3])),
        },
        "chi2_map": chi2_map, "chi2_lcdm": float(r_lcdm.fun),
        "dchi2_lcdm": dchi2_lcdm, "sigma_vs_lcdm": sig_lcdm,
        "max_rhat": float(np.max(rhat)),
        "max_tau": max_tau,
        "n_eff_tau": float((n_steps - burn) / max(max_tau, 1e-6)),
        "acc_frac": float(np.mean(sampler.acceptance_fraction)),
    }
    if has_nuis:
        res_out["nuisance_A"] = summ(flat[:, 5])
    return res_out


def fit_sn_only_models(sn_like):
    def c2_l(om):
        return sn_like.chi2(om, -1.0, 0.0)
    rl = optimize.minimize_scalar(c2_l, bounds=(0.05, 0.80), method="bounded")
    eps = 1e-3
    d2l = (c2_l(rl.x + eps) - 2.0 * rl.fun + c2_l(rl.x - eps)) / (eps * eps)
    se_om_l = float(np.sqrt(2.0 / max(d2l, 1e-8)))

    def c2_w(th):
        if not (0.02 < th[0] < 0.85 and -2.5 < th[1] < 0.2):
            return 1e12
        return sn_like.chi2(th[0], th[1], 0.0)
    rw = optimize.minimize(c2_w, [0.28, -0.90], method="Nelder-Mead", options={"maxiter": 3000})
    om_w, w_w = float(rw.x[0]), float(rw.x[1])
    q0_w = 0.5 * om_w + 0.5 * (1.0 - om_w) * (1.0 + 3.0 * w_w)
    ew = np.array([2e-3, 5e-3])
    Hw = np.zeros((2, 2))
    for i in range(2):
        for j in range(i, 2):
            ei = np.zeros(2); ei[i] = ew[i]
            ej = np.zeros(2); ej[j] = ew[j]
            Hw[i, j] = Hw[j, i] = (c2_w(rw.x + ei + ej) - c2_w(rw.x + ei - ej) - c2_w(rw.x - ei + ej) + c2_w(rw.x - ei - ej)) / (4.0 * ew[i] * ew[j])
    try:
        Cw = 2.0 * np.linalg.inv(Hw)
        se_om_w = float(np.sqrt(max(Cw[0, 0], 1e-12)))
        se_w_w = float(np.sqrt(max(Cw[1, 1], 1e-12)))
        gq = np.array([-1.5 * w_w, 1.5 * (1.0 - om_w)])
        se_q0_w = float(np.sqrt(max(float(gq @ Cw @ gq), 1e-12)))
    except np.linalg.LinAlgError:
        se_om_w = se_w_w = se_q0_w = float("nan")

    return {
        "lcdm": {"Om": float(rl.x), "se_Om": se_om_l, "chi2": float(rl.fun)},
        "wcdm": {"Om": om_w, "se_Om": se_om_w, "w": w_w, "se_w": se_w_w,
                 "q0": float(q0_w), "se_q0": se_q0_w, "chi2": float(rw.fun)},
    }


def run_cosmology_module(data, dtd_res, n_steps=6400, burn=1600):
    des = data["des"]
    ic_des = data["ic_des_sys"]
    zHD_d = des["zHD"].values.astype(float)
    zHEL_d = des["zHEL"].values.astype(float)
    mu_d = des["MU"].values.astype(float)
    is_sf_d = (des["HOST_LOGsSFR"].values >= -10.5).astype(float)
    is_del_d = ((des["x1"].values < -0.5) & (des["HOST_LOGsSFR"].values < -10.5)).astype(float)
    is_del_x10_d = ((des["x1"].values < -1.0) & (des["HOST_LOGsSFR"].values < -10.5)).astype(float)

    p_all = data["p_all"]
    mz = p_all["zHD"].values > 0.01
    zHD_p = p_all.loc[mz, "zHD"].values.astype(float)
    zHEL_p = p_all.loc[mz, "zHEL"].values.astype(float)
    mb_p = p_all.loc[mz, "m_b_corr"].values.astype(float)
    ic_p = np.linalg.inv(data["cov_p_sys"][np.ix_(mz, mz)])

    z_curve = dtd_res["z_curve"]
    scenarios = dtd_res["scenarios_raw"]

    out = {"des_sn_only": {}, "pantheon_sn_only": {}, "des_joint_mcmc": {}, "pantheon_joint_mcmc": {},
           "des_direct_perSN": {}, "des_direct_perSN_extended": {}, "des_direct_perSN_mcmc": {}}

    # 3A. Direct per-SN standardization inside DES-Dovekie full-covariance likelihood (NO CSFH assumed!)
    sn_d0 = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=24, n_gl=64)
    r_l0 = optimize.minimize_scalar(lambda om: sn_d0.chi2(om, -1.0, 0.0), bounds=(0.1, 0.6), method="bounded")
    r_w0 = optimize.minimize(lambda th: sn_d0.chi2(th[0], th[1], 0.0), [0.26, -0.83], method="Nelder-Mead")
    r_j0 = optimize.minimize(
        lambda x: chi2_desi_cmb(x[0], x[1], x[2], x[3], x[4]) + sn_d0.chi2(x[0], x[3], x[4]),
        [0.314, 0.675, 0.0224, -0.80, -0.70], method="Nelder-Mead", options={"maxiter": 4000},
    )
    q0_j0 = 0.5 * r_j0.x[0] + 0.5 * (1.0 - r_j0.x[0]) * (1.0 + 3.0 * r_j0.x[3])
    for tag, ind_vec, init_g in [
        ("perSN_SF_step", is_sf_d, 0.03),
        ("perSN_delayed_lowx1_Q", is_del_d, -0.04),
        ("perSN_delayed_lowx1_Q_x10", is_del_x10_d, -0.03),
    ]:
        sn_di = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=24, n_gl=64, nuisance_basis=ind_vec)
        r_l1 = optimize.minimize(lambda th: sn_di.chi2(th[0], -1.0, 0.0, A=th[1]), [0.33, init_g], method="Nelder-Mead")
        r_w1 = optimize.minimize(lambda th: sn_di.chi2(th[0], th[1], 0.0, A=th[2]), [0.26, -0.83, init_g], method="Nelder-Mead")
        r_j1 = optimize.minimize(
            lambda x: chi2_desi_cmb(x[0], x[1], x[2], x[3], x[4]) + sn_di.chi2(x[0], x[3], x[4], A=x[5]),
            [0.314, 0.675, 0.0224, -0.80, -0.70, init_g], method="Nelder-Mead", options={"maxiter": 5000},
        )
        q0_j1 = 0.5 * r_j1.x[0] + 0.5 * (1.0 - r_j1.x[0]) * (1.0 + 3.0 * r_j1.x[3])
        out["des_direct_perSN"][tag] = {
            "lcdm_dOm": float(r_l1.x[0] - r_l0.x), "lcdm_gamma": float(r_l1.x[1]), "lcdm_dchi2": float(r_l0.fun - r_l1.fun),
            "wcdm_dOm": float(r_w1.x[0] - r_w0.x[0]), "wcdm_dw": float(r_w1.x[1] - r_w0.x[1]),
            "wcdm_gamma": float(r_w1.x[2]), "wcdm_dchi2": float(r_w0.fun - r_w1.fun),
            "joint_w0wa_dOm": float(r_j1.x[0] - r_j0.x[0]), "joint_w0wa_dw0": float(r_j1.x[3] - r_j0.x[3]),
            "joint_w0wa_dwa": float(r_j1.x[4] - r_j0.x[4]), "joint_w0wa_dq0": float(q0_j1 - q0_j0),
            "joint_w0wa_gamma": float(r_j1.x[5]),
            "joint_w0wa_dchi2": float(r_j0.fun - r_j1.fun),
        }

    # Extended direct per-SN checks: simultaneous 4-cell (3 nuis), z-evolving SF step (g0 + g1*z), STATONLY
    Csum_des = float(np.sum(ic_des))
    c0_d = ((des["x1"].values < -0.5) & (is_sf_d == 0)).astype(float)
    c1_d = ((des["x1"].values < -0.5) & (is_sf_d == 1)).astype(float)
    c2_d = ((des["x1"].values >= -0.5) & (is_sf_d == 0)).astype(float)
    def _c2_4cell(x):
        om, h, ob, w0, wa, g0, g1, g2 = x
        c2_bc = chi2_desi_cmb(om, h, ob, w0, wa, n_gl=32)
        if c2_bc >= 1e11:
            return 1e12
        return c2_bc + marg_chi2_sn_direct(mu_d - g0 * c0_d - g1 * c1_d - g2 * c2_d, mu_flat_w0wa_exact(zHD_d, zHEL_d, om, w0, wa, n_gl=32), ic_des, Csum_des)[0]
    r_4c = optimize.minimize(_c2_4cell, [0.314, 0.675, 0.0224, -0.816, -0.658, -0.044, 0.002, -0.012], method="Powell", options={"xtol": 1e-6, "ftol": 1e-6})
    q0_4c = 0.5 * r_4c.x[0] + 0.5 * (1.0 - r_4c.x[0]) * (1.0 + 3.0 * r_4c.x[3])
    out["des_direct_perSN_extended"]["perSN_4cell_x05"] = {
        "gammas": [float(r_4c.x[5]), float(r_4c.x[6]), float(r_4c.x[7])],
        "joint_w0wa_dOm": float(r_4c.x[0] - r_j0.x[0]), "joint_w0wa_dw0": float(r_4c.x[3] - r_j0.x[3]),
        "joint_w0wa_dwa": float(r_4c.x[4] - r_j0.x[4]), "joint_w0wa_dq0": float(q0_4c - q0_j0),
        "joint_w0wa_dchi2": float(r_j0.fun - r_4c.fun),
    }
    def _c2_sfz(x):
        om, h, ob, w0, wa, g0, g1 = x
        c2_bc = chi2_desi_cmb(om, h, ob, w0, wa, n_gl=32)
        if c2_bc >= 1e11:
            return 1e12
        return c2_bc + marg_chi2_sn_direct(mu_d - (g0 + g1 * zHD_d) * is_sf_d, mu_flat_w0wa_exact(zHD_d, zHEL_d, om, w0, wa, n_gl=32), ic_des, Csum_des)[0]
    r_sfz = optimize.minimize(_c2_sfz, [0.314, 0.675, 0.0224, -0.816, -0.658, 0.027, 0.010], method="Powell", options={"xtol": 1e-6, "ftol": 1e-6})
    q0_sfz = 0.5 * r_sfz.x[0] + 0.5 * (1.0 - r_sfz.x[0]) * (1.0 + 3.0 * r_sfz.x[3])
    out["des_direct_perSN_extended"]["perSN_SF_z_evol"] = {
        "g0": float(r_sfz.x[5]), "g1": float(r_sfz.x[6]),
        "joint_w0wa_dOm": float(r_sfz.x[0] - r_j0.x[0]), "joint_w0wa_dw0": float(r_sfz.x[3] - r_j0.x[3]),
        "joint_w0wa_dwa": float(r_sfz.x[4] - r_j0.x[4]), "joint_w0wa_dq0": float(q0_sfz - q0_j0),
        "joint_w0wa_dchi2": float(r_j0.fun - r_sfz.fun),
    }
    sn_st0 = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, data["ic_des_stat"], K=24, n_gl=64)
    sn_st1 = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, data["ic_des_stat"], K=24, n_gl=64, nuisance_basis=is_sf_d)
    r_st0 = optimize.minimize(lambda x: chi2_desi_cmb(x[0], x[1], x[2], x[3], x[4]) + sn_st0.chi2(x[0], x[3], x[4]),
                              [0.318, 0.675, 0.0224, -0.77, -0.79], method="Nelder-Mead", options={"maxiter": 5000})
    r_st1 = optimize.minimize(lambda x: chi2_desi_cmb(x[0], x[1], x[2], x[3], x[4]) + sn_st1.chi2(x[0], x[3], x[4], A=x[5]),
                              [0.318, 0.675, 0.0224, -0.77, -0.79, 0.036], method="Nelder-Mead", options={"maxiter": 6000})
    q0_st0 = 0.5 * r_st0.x[0] + 0.5 * (1.0 - r_st0.x[0]) * (1.0 + 3.0 * r_st0.x[3])
    q0_st1 = 0.5 * r_st1.x[0] + 0.5 * (1.0 - r_st1.x[0]) * (1.0 + 3.0 * r_st1.x[3])
    out["des_direct_perSN_extended"]["perSN_SF_step_STATONLY"] = {
        "joint_w0wa_gamma": float(r_st1.x[5]),
        "joint_w0wa_dOm": float(r_st1.x[0] - r_st0.x[0]), "joint_w0wa_dw0": float(r_st1.x[3] - r_st0.x[3]),
        "joint_w0wa_dwa": float(r_st1.x[4] - r_st0.x[4]), "joint_w0wa_dq0": float(q0_st1 - q0_st0),
        "joint_w0wa_dchi2": float(r_st0.fun - r_st1.fun),
    }

    # High-statistics (16,000-step) 6-parameter MCMC for direct per-SN DES-Dovekie standardization
    # compared against a matched 16,000-step S0_base reference so sub-0.01 shifts have <0.001 MC noise.
    n_steps_psn = max(int(round(n_steps * 2.5)), 16000)
    burn_psn = max(int(round(burn * 2.5)), 4000)
    like_d0_psn = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=24, n_gl=32)
    out["des_direct_perSN_mcmc"]["S0_base_16k"] = run_mcmc_w0wa_joint(
        like_d0_psn, n_walkers=32, n_steps=n_steps_psn, burn=burn_psn, n_gl=32, seed=700,
    )
    for tag, ind_vec, init_g, sd_mc in [
        ("perSN_SF_step", is_sf_d, 0.03, 701),
        ("perSN_delayed_lowx1_Q", is_del_d, -0.04, 702),
    ]:
        like_psn = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=24, n_gl=32, nuisance_basis=ind_vec)
        out["des_direct_perSN_mcmc"][tag] = run_mcmc_w0wa_joint(
            like_psn, n_walkers=32, n_steps=n_steps_psn, burn=burn_psn, n_gl=32, seed=sd_mc,
            nuisance_flat_bounds=(-0.3, 0.3), nuisance_init=init_g,
        )

    # 3B. Propagate ALL scenarios through SN-only and SN + DESI DR2 BAO + Planck 2018 CMB!
    for idx_s, (skey, sc) in enumerate(scenarios.items()):
        dmu_d = np.interp(zHD_d, z_curve, sc["dmu_curve"])
        dmu_p = np.interp(zHD_p, z_curve, sc["dmu_curve"])
        like_d = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d - dmu_d, ic_des, K=24, n_gl=32)
        like_p = ChebyshevSNLikelihood(zHD_p, zHEL_p, mb_p - dmu_p, ic_p, K=24, n_gl=32)
        out["des_sn_only"][skey] = fit_sn_only_models(like_d)
        out["pantheon_sn_only"][skey] = fit_sn_only_models(like_p)
        out["des_joint_mcmc"][skey] = run_mcmc_w0wa_joint(
            like_d, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=200 + idx_s,
        )
        out["pantheon_joint_mcmc"][skey] = run_mcmc_w0wa_joint(
            like_p, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=300 + idx_s,
        )

    # 3C. Nuisance-marginalized MCMC (propagating empirical uncertainty on |s_prog| and Delta_PD)
    ip = dtd_res["inferred_parameters"]
    dt_mean_d = np.interp(zHD_d, z_curve, dtd_res["basis_curves"]["dt_mean_m26"])
    dt_mean_p = np.interp(zHD_p, z_curve, dtd_res["basis_curves"]["dt_mean_m26"])
    dfp_d = np.interp(zHD_d, z_curve, dtd_res["basis_curves"]["dfp10_m26"])
    dfp_p = np.interp(zHD_p, z_curve, dtd_res["basis_curves"]["dfp10_m26"])

    like_d_lin = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=24, n_gl=32, nuisance_basis=dt_mean_d)
    like_p_lin = ChebyshevSNLikelihood(zHD_p, zHEL_p, mb_p, ic_p, K=24, n_gl=32, nuisance_basis=dt_mean_p)
    like_d_stp = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=24, n_gl=32, nuisance_basis=dfp_d)
    like_p_stp = ChebyshevSNLikelihood(zHD_p, zHEL_p, mb_p, ic_p, K=24, n_gl=32, nuisance_basis=dfp_p)

    # Self-test: verify vectorized batch likelihood matches scalar likelihood to <1e-10 (~1e-13 relative!)
    _t_om = np.array([0.314, 0.350]); _t_h = np.array([0.675, 0.640]); _t_ob = np.array([0.0224, 0.0223])
    _t_w0 = np.array([-0.81, -0.45]); _t_wa = np.array([-0.68, -1.65]); _t_A = np.array([0.006, 0.015])
    _bc_b = chi2_desi_cmb_batch(_t_om, _t_h, _t_ob, _t_w0, _t_wa, n_gl=32)
    _bc_s = np.array([chi2_desi_cmb(_t_om[i], _t_h[i], _t_ob[i], _t_w0[i], _t_wa[i], n_gl=32) for i in range(2)])
    assert np.max(np.abs(_bc_b - _bc_s)) < 1e-10, f"Batch BAO+CMB mismatch: {np.max(np.abs(_bc_b - _bc_s))}"
    _sn_b = like_d_lin.chi2_batch(_t_om, _t_w0, _t_wa, A=_t_A)
    _sn_s = np.array([like_d_lin.chi2(_t_om[i], _t_w0[i], _t_wa[i], A=_t_A[i]) for i in range(2)])
    assert np.max(np.abs(_sn_b - _sn_s)) < 1e-10, f"Batch SN mismatch: {np.max(np.abs(_sn_b - _sn_s))}"

    out["nuisance_marginalized_mcmc"] = {
        "des_linear_marg": run_mcmc_w0wa_joint(
            like_d_lin, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=401,
            nuisance_prior=(-ip["s_prog_joint"]["val"], ip["s_prog_joint"]["se"]),
        ),
        "pantheon_linear_marg": run_mcmc_w0wa_joint(
            like_p_lin, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=402,
            nuisance_prior=(-ip["s_prog_joint"]["val"], ip["s_prog_joint"]["se"]),
        ),
        "des_step_marg": run_mcmc_w0wa_joint(
            like_d_stp, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=403,
            nuisance_prior=(ip["delta_PD_4cell"]["val"], ip["delta_PD_4cell"]["se"]),
        ),
        "pantheon_step_marg": run_mcmc_w0wa_joint(
            like_p_stp, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=404,
            nuisance_prior=(ip["delta_PD_4cell"]["val"], ip["delta_PD_4cell"]["se"]),
        ),
        "des_step_x10_marg": run_mcmc_w0wa_joint(
            like_d_stp, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=405,
            nuisance_prior=(ip["delta_PD_4cell_x10"]["val"], ip["delta_PD_4cell_x10"]["se"]),
        ),
        "pantheon_step_x10_marg": run_mcmc_w0wa_joint(
            like_p_stp, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=406,
            nuisance_prior=(ip["delta_PD_4cell_x10"]["val"], ip["delta_PD_4cell_x10"]["se"]),
        ),
    }

    # 3D. Sensitivity check: DES-Dovekie STATONLY & PROBIA>0.99 & Pantheon+ STATONLY under S2_emp_linear
    dmu_s2_d = np.interp(zHD_d, z_curve, scenarios["S2_emp_linear"]["dmu_curve"])
    dmu_s2_p = np.interp(zHD_p, z_curve, scenarios["S2_emp_linear"]["dmu_curve"])
    ic_des_stat = data["ic_des_stat"]
    ic_p_stat = np.linalg.inv(data["cov_p_stat"][np.ix_(mz, mz)])
    idx99 = np.where(des["PROBIA_BEAMS"].values > 0.99)[0]
    ic_des_p99 = np.linalg.inv(data["cov_des_sys"][np.ix_(idx99, idx99)])

    def map_shift(z1, z2, y, dmu, ic):
        l0 = ChebyshevSNLikelihood(z1, z2, y, ic, K=24, n_gl=64)
        l1 = ChebyshevSNLikelihood(z1, z2, y - dmu, ic, K=24, n_gl=64)
        r0 = optimize.minimize(lambda x: chi2_desi_cmb(x[0], x[1], x[2], x[3], x[4]) + l0.chi2(x[0], x[3], x[4]),
                               [0.314, 0.675, 0.0224, -0.80, -0.70], method="Nelder-Mead", options={"maxiter": 4000})
        r1 = optimize.minimize(lambda x: chi2_desi_cmb(x[0], x[1], x[2], x[3], x[4]) + l1.chi2(x[0], x[3], x[4]),
                               [0.314, 0.675, 0.0224, -0.80, -0.70], method="Nelder-Mead", options={"maxiter": 4000})
        q0_0 = 0.5 * r0.x[0] + 0.5 * (1.0 - r0.x[0]) * (1.0 + 3.0 * r0.x[3])
        q0_1 = 0.5 * r1.x[0] + 0.5 * (1.0 - r1.x[0]) * (1.0 + 3.0 * r1.x[3])
        return {
            "base": {"Om": float(r0.x[0]), "w0": float(r0.x[3]), "wa": float(r0.x[4]), "q0": float(q0_0)},
            "shifted": {"Om": float(r1.x[0]), "w0": float(r1.x[3]), "wa": float(r1.x[4]), "q0": float(q0_1)},
            "delta": {"dOm": float(r1.x[0] - r0.x[0]), "dw0": float(r1.x[3] - r0.x[3]),
                      "dwa": float(r1.x[4] - r0.x[4]), "dq0": float(q0_1 - q0_0)},
        }

    out["covariance_and_cut_sensitivity_S2"] = {
        "DES_STAT_SYS": map_shift(zHD_d, zHEL_d, mu_d, dmu_s2_d, ic_des),
        "DES_STATONLY": map_shift(zHD_d, zHEL_d, mu_d, dmu_s2_d, ic_des_stat),
        "DES_PROBIA_gt_099": map_shift(zHD_d[idx99], zHEL_d[idx99], mu_d[idx99], dmu_s2_d[idx99], ic_des_p99),
        "Pantheon_STAT_SYS": map_shift(zHD_p, zHEL_p, mb_p, dmu_s2_p, ic_p),
        "Pantheon_STATONLY": map_shift(zHD_p, zHEL_p, mb_p, dmu_s2_p, ic_p_stat),
    }

    for ds_key in ["des_joint_mcmc", "pantheon_joint_mcmc"]:
        base = out[ds_key]["S0_base"]
        for skey, val in out[ds_key].items():
            val["shifts_vs_S0"] = {
                "dOm": float(val["Om"]["mean"] - base["Om"]["mean"]),
                "dw0": float(val["w0"]["mean"] - base["w0"]["mean"]),
                "dwa": float(val["wa"]["mean"] - base["wa"]["mean"]),
                "dq0": float(val["q0"]["mean"] - base["q0"]["mean"]),
            }
    base_des_16k = out["des_direct_perSN_mcmc"]["S0_base_16k"]
    for skey, val in out["des_direct_perSN_mcmc"].items():
        val["shifts_vs_S0"] = {
            "dOm": float(val["Om"]["mean"] - base_des_16k["Om"]["mean"]),
            "dw0": float(val["w0"]["mean"] - base_des_16k["w0"]["mean"]),
            "dwa": float(val["wa"]["mean"] - base_des_16k["wa"]["mean"]),
            "dq0": float(val["q0"]["mean"] - base_des_16k["q0"]["mean"]),
        }

    # 3E. Redshift-matched S4 diagnostic MCMC (quantifying sensitivity of S4 cosmology to z=0 vs Pantheon+ blue z-distribution)
    zmd = dtd_res.get("z_matched_spad_diagnostics")
    if zmd is not None:
        s4_sens = {}
        dt_m26 = dtd_res["basis_curves"]["dt_mean_m26"]
        for tag, s_val, sd_d, sd_p in [
            ("S4_var_lowz", zmd["s_max_lowz_z_matched"], 801, 802),
            ("S4_var_zmatched", zmd["s_max_z_matched_within_z"], 803, 804),
        ]:
            dmu_d = np.interp(zHD_d, z_curve, s_val * dt_m26)
            dmu_p = np.interp(zHD_p, z_curve, s_val * dt_m26)
            lk_d = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d - dmu_d, ic_des, K=24, n_gl=32)
            lk_p = ChebyshevSNLikelihood(zHD_p, zHEL_p, mb_p - dmu_p, ic_p, K=24, n_gl=32)
            mc_d = run_mcmc_w0wa_joint(lk_d, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=sd_d)
            mc_p = run_mcmc_w0wa_joint(lk_p, n_walkers=32, n_steps=n_steps, burn=burn, n_gl=32, seed=sd_p)
            for mc_v, base_v in [(mc_d, out["des_joint_mcmc"]["S0_base"]), (mc_p, out["pantheon_joint_mcmc"]["S0_base"])]:
                mc_v["shifts_vs_S0"] = {
                    "dOm": float(mc_v["Om"]["mean"] - base_v["Om"]["mean"]),
                    "dw0": float(mc_v["w0"]["mean"] - base_v["w0"]["mean"]),
                    "dwa": float(mc_v["wa"]["mean"] - base_v["wa"]["mean"]),
                    "dq0": float(mc_v["q0"]["mean"] - base_v["q0"]["mean"]),
                }
            s4_sens[f"des_{tag}"] = mc_d
            s4_sens[f"pantheon_{tag}"] = mc_p
        out["s4_zmatched_sensitivity_mcmc"] = s4_sens
    return out


# ---------------------------------------------------------------------------
# MODULE 4: Convergence & Numerical Sensitivity Verification (1 Step Beyond!)
# ---------------------------------------------------------------------------
def run_convergence_checks(data, emp_res, dtd_res):
    conv = {}
    des = data["des"]
    ic_des = data["ic_des_sys"]
    Csum_des = float(np.sum(ic_des))
    zHD_d = des["zHD"].values.astype(float)
    zHEL_d = des["zHEL"].values.astype(float)
    mu_d = des["MU"].values.astype(float)

    # 1. Gauss-Legendre order N_GL: 16 -> 32 -> 64 -> 128 (rely on 64, verify 128)
    gl_tab = {}
    for ngl in [16, 32, 64, 128]:
        lk = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=24, n_gl=ngl)
        r = optimize.minimize(
            lambda x: chi2_desi_cmb(x[0], x[1], x[2], x[3], x[4], n_gl=ngl) + lk.chi2(x[0], x[3], x[4]),
            [0.314, 0.675, 0.0224, -0.808, -0.703], method="Nelder-Mead", options={"maxiter": 5000},
        )
        gl_tab[str(ngl)] = {"Om": float(r.x[0]), "w0": float(r.x[3]), "wa": float(r.x[4]), "chi2": float(r.fun)}
    conv["gauss_legendre_order"] = gl_tab

    # 2. Chebyshev basis order K: 12 -> 16 -> 24 -> 32 vs exact direct 1820x1820 chi2!
    cheb_tab = {}
    test_pts = [(0.3143, -0.808, -0.703), (0.350, -0.42, -1.75), (0.250, -1.35, +0.80)]
    direct_vals = [
        marg_chi2_sn_direct(mu_d, mu_flat_w0wa_exact(zHD_d, zHEL_d, om, w0, wa, n_gl=64), ic_des, Csum_des)[0]
        for om, w0, wa in test_pts
    ]
    for K in [12, 16, 24, 32]:
        lk = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d, ic_des, K=K, n_gl=64)
        errs = [abs(lk.chi2(om, w0, wa) - dv) for (om, w0, wa), dv in zip(test_pts, direct_vals)]
        cheb_tab[str(K)] = {"max_abs_chi2_err_vs_direct_1820x1820": float(max(errs)), "chi2_at_MAP": float(lk.chi2(*test_pts[0]))}
    cheb_tab["direct_1820x1820"] = {"max_abs_chi2_err_vs_direct_1820x1820": 0.0, "chi2_at_MAP": float(direct_vals[0])}
    conv["chebyshev_projection_vs_direct"] = cheb_tab

    # 3. SPAD delay-time quadrature N_tau: 500 -> 1000 -> 2000 -> 4000 -> 8000 (rely on 4000, verify 8000)
    zg_l, tage_l, _ = make_age_grid(0.315, 67.4, -1.0, 0.0)
    _, tmin_m26, dfn_m26 = get_dtd_specs()["M26_004_m107"]
    nt_tab = {}
    for nt in [500, 1000, 2000, 4000, 8000]:
        s0 = spad_moments_at_z(0.0, csfh_md14, dfn_m26, zg_l, tage_l, nt=nt, t_min=tmin_m26)
        s1 = spad_moments_at_z(1.0, csfh_md14, dfn_m26, zg_l, tage_l, nt=nt, t_min=tmin_m26)
        nt_tab[str(nt)] = {
            "mean_z0": s0["mean"], "std_z0": s0["std"],
            "dMean_0_1": s0["mean"] - s1["mean"], "dfp10_0_1": s1["fp10"] - s0["fp10"],
        }
    conv["ntau_spad_quadrature"] = nt_tab

    # 4. Galaxy SFH ensemble size N_gal: 1000 -> 2000 -> 4000 -> 8000 (rely on 4000, verify 8000)
    sig_b = emp_res["intrinsic_scatter"]["pantheon_raw_blue"]["ucl95"]
    sig_a = emp_res["intrinsic_scatter"]["pantheon_raw_all"]["ucl95"]
    ngal_tab = {}
    for ng in [1000, 2000, 4000, 8000]:
        ens = build_galaxy_ensemble(n_gal=ng, seed=2026, bursty=False, nt=1500)
        ev = evaluate_galaxy_ensemble(ens, dfn_m26, sig_b, sig_a, t_min=tmin_m26)
        ngal_tab[str(ng)] = {
            "mean_tprog": ev["mean_tprog"], "dE_HM": ev["dE_tprog_HM_Q_minus_SF"],
            "sig_within": ev["sig_within"], "sig_tot": ev["sig_tot"], "K_all": ev["K_all"],
        }
    conv["ngal_sfh_ensemble"] = ngal_tab

    # 5. emcee chain length convergence on DES-Dovekie + DESI DR2 + CMB S2_emp_linear:
    #    4000 -> 6400 -> 10000 steps (rely on 6400, verify 10000!)
    dmu_s2 = np.interp(zHD_d, dtd_res["z_curve"], dtd_res["scenarios_raw"]["S2_emp_linear"]["dmu_curve"])
    lk_s2 = ChebyshevSNLikelihood(zHD_d, zHEL_d, mu_d - dmu_s2, ic_des, K=24, n_gl=32)
    mcmc_tab = {}
    for nst, brn in [(4000, 1200), (6400, 1600), (10000, 2500)]:
        mc = run_mcmc_w0wa_joint(lk_s2, n_walkers=32, n_steps=nst, burn=brn, n_gl=32, seed=900)
        mcmc_tab[str(nst)] = {
            "Om_mean": mc["Om"]["mean"], "Om_std": mc["Om"]["std"],
            "w0_mean": mc["w0"]["mean"], "w0_std": mc["w0"]["std"],
            "wa_mean": mc["wa"]["mean"], "wa_std": mc["wa"]["std"],
            "q0_mean": mc["q0"]["mean"], "max_rhat": mc["max_rhat"],
            "max_tau": mc["max_tau"], "n_eff_tau": mc["n_eff_tau"],
        }
    conv["mcmc_chain_length"] = mcmc_tab
    return conv


# ---------------------------------------------------------------------------
# Pretty Printing & Main
# ---------------------------------------------------------------------------
def format_summary_text(summary):
    lines = []
    lines.append("=" * 88)
    lines.append("PC-003186: TYPE Ia SUPERNOVA PROGENITOR-AGE BIAS — FULL SUMMARY TABLES")
    lines.append("=" * 88)

    des = summary["empirical"]["des_dovekie"]
    lines.append("\n[1] DES-DOVEKIE (N=1,820, 0.025 < z < 1.144, FULL STAT+SYS GLS)")
    lines.append(f"  Baseline flat LCDM: Om = {des['baseline_lcdm']['om']:.4f}, chi2 = {des['baseline_lcdm']['chi2']:.2f} / {des['baseline_lcdm']['dof']} dof")
    for k in ["all_stat_sys", "all_stat_only", "prob_gt_090", "prob_gt_095", "prob_gt_099",
              "high_mass_all", "high_mass_p99", "blue_all_p99", "blue_hm_p99", "ultrablue_hm_p99", "red_hm_p99"]:
        v = des[k]
        ms = f", M_step={v['mass_step']:+.4f}±{v['mass_se']:.4f}" if v["mass_step"] is not None else ""
        lines.append(f"  {k:18s}: SF-Q = {v['sf_minus_q']:+.4f} ± {v['se']:.4f} ({v['z_stat']:+.2f}s) [Q={v['n_q']}, SF={v['n_sf']}]{ms}")
    brk = des["broken_x1_c_p99"]
    lines.append(f"  broken_x1_c_p99   : SF-Q = {brk['sf_minus_q']:+.4f} ± {brk['se']:.4f} ({brk['z_stat']:+.2f}s)")
    cdiag = des["color_diagnostics_p99"]
    lines.append(
        f"  color_diag (p99)  : HM Q mean c={cdiag['HM_Q']['mean_c']:+.4f} (med {cdiag['HM_Q']['median_c']:+.4f}, f[c<0]={cdiag['HM_Q']['frac_c_lt_0']:.3f}) | "
        f"HM SF mean c={cdiag['HM_SF']['mean_c']:+.4f} (med {cdiag['HM_SF']['median_c']:+.4f}, f[c<0]={cdiag['HM_SF']['frac_c_lt_0']:.3f}) | "
        f"within c<0: HM Q={cdiag['HM_Q_blue']['mean_c']:+.4f} vs HM SF={cdiag['HM_SF_blue']['mean_c']:+.4f}"
    )
    cc_i = des["continuous_sf_c_interaction"]
    cb_hm = des["color_disjoint_bins_hm_p99"]
    lines.append(
        f"  color_inter (p99) : SF*c all={cc_i['all_p99']['sf_c_interaction']:+.4f}±{cc_i['all_p99']['sf_c_interaction_se']:.4f} ({cc_i['all_p99']['sf_c_interaction_z']:+.2f}s) | "
        f"HM={cc_i['hm_p99']['sf_c_interaction']:+.4f}±{cc_i['hm_p99']['sf_c_interaction_se']:.4f} ({cc_i['hm_p99']['sf_c_interaction_z']:+.2f}s) | "
        f"5-bin HM color het chi2={cb_hm['heterogeneity_chi2']:.2f}/{cb_hm['heterogeneity_dof']} (p={cb_hm['heterogeneity_p']:.3f})"
    )
    bs_d = des["bs21_eq9_residual_dust_check"]["dRv050_dtau004"]
    bcc = des["blue_c_ctrl_p99"]["blue_hm_p99"]
    lines.append(
        f"  blue_c_ctrl (p99) : HM c<0 with c-ctrl={bcc['sf_minus_q']:+.4f}±{bcc['se']:.4f} ({bcc['z_stat']:+.2f}s) | "
        f"BS21 Eq.9 (dRv=0.50, dtau=0.04): dHR(c<0)={bs_d['c_lt_+0.00']['dHR_SF_minus_Q']:+.4f} (<E>={bs_d['c_lt_+0.00']['mean_Edust_Q']:.3f}/{bs_d['c_lt_+0.00']['mean_Edust_SF']:.3f}), "
        f"fixed [-0.12,-0.08)/[-0.08,-0.04)/[-0.04,0): {bs_d['fixed_narrow_blue_bins']['[-0.12,-0.08)']['dHR_SF_minus_Q']:+.4f}/{bs_d['fixed_narrow_blue_bins']['[-0.08,-0.04)']['dHR_SF_minus_Q']:+.4f}/{bs_d['fixed_narrow_blue_bins']['[-0.04,+0.00)']['dHR_SF_minus_Q']:+.4f}"
    )

    lines.append("\n  4-Cell (x1 < x_cut vs >= x_cut) x (Q vs SF) GLS Decomposition & Cut Sensitivity:")
    for tag in ["four_cell_all_x05", "four_cell_p99_x05", "four_cell_p99_x10", "four_cell_p99_x00",
                "four_cell_p99_x15", "four_cell_blue_p99_x05", "four_cell_blue_p99_x10",
                "four_cell_hm_p99_x05", "four_cell_hm_p99_x10", "four_cell_all_x10", "four_cell_all_x00"]:
        fc = des[tag]
        lines.append(
            f"  {tag:24s}: lo-x1 Q={fc['low_x1_Q']['mean']:+.4f}±{fc['low_x1_Q']['se']:.4f} (N={fc['low_x1_Q']['n']}), "
            f"lo-x1 SF={fc['low_x1_SF']['mean']:+.4f}±{fc['low_x1_SF']['se']:.4f} (N={fc['low_x1_SF']['n']}), "
            f"hi-x1 Q={fc['high_x1_Q']['mean']:+.4f}±{fc['high_x1_Q']['se']:.4f}, hi-x1 SF={fc['high_x1_SF']['mean']:+.4f}±{fc['high_x1_SF']['se']:.4f}"
        )
        lines.append(
            f"    -> SF-Q(lo-x1)={fc['sf_q_low_x1']['val']:+.4f}±{fc['sf_q_low_x1']['se']:.4f} ({fc['sf_q_low_x1']['z_stat']:+.2f}s) | "
            f"SF-Q(hi-x1)={fc['sf_q_high_x1']['val']:+.4f}±{fc['sf_q_high_x1']['se']:.4f} ({fc['sf_q_high_x1']['z_stat']:+.2f}s) | "
            f"Inter={fc['interaction']['val']:+.4f}±{fc['interaction']['se']:.4f} ({fc['interaction']['z_stat']:+.2f}s)"
        )
    lines.append("\n  Disjoint 6-Bin x1 Profile (P_Ia > 0.99, STAT+SYS) & Continuous SF*x1 Interaction:")
    dp99 = des["x1_disjoint_bins"]["p99"]
    for b in dp99["bins"]:
        lines.append(
            f"    x1 {b['x1_range']:12s}: Q={b['q_mean']:+.4f}±{b['q_se']:.4f} (N={b['n_q']:2d}) | "
            f"SF={b['sf_mean']:+.4f}±{b['sf_se']:.4f} (N={b['n_sf']:3d}) | "
            f"SF-Q={b['sf_minus_q']:+.4f}±{b['se']:.4f} ({b['z_stat']:+.2f}s)"
        )
    lines.append(
        f"    6-bin heterogeneity: chi2={dp99['heterogeneity_chi2']:.2f} / {dp99['heterogeneity_dof']} dof "
        f"(p={dp99['heterogeneity_p']:.4f}; All: chi2={des['x1_disjoint_bins']['all']['heterogeneity_chi2']:.2f}, "
        f"p={des['x1_disjoint_bins']['all']['heterogeneity_p']:.4f})"
    )
    for sname, ci in des["continuous_sf_x1_interaction"].items():
        lines.append(
            f"    Continuous SF*x1 ({sname:13s}): {ci['sf_x1_interaction']:+.4f} ± {ci['sf_x1_interaction_se']:.4f} ({ci['sf_x1_interaction_z']:+.2f}s)"
        )

    lines.append("\n[2] PANTHEON+ (N=1,590) x GUPTA+11 & ROSE+19 EXACT FULL-COV BAYESIAN EIV (mag/Gyr)")
    pt = summary["empirical"]["pantheon_host_ages"]
    lines.append(f"  Baseline flat LCDM (z>0.01): Om = {pt['baseline_lcdm']['om']:.4f}, chi2 = {pt['baseline_lcdm']['chi2']:.2f}")
    for k in ["gupta11_all", "gupta11_all_pantheonM_nosentinel", "gupta11_narrow_z", "gupta11_blue", "gupta11_red",
              "rose19_global_all", "rose19_global_pantheonM", "rose19_local_all", "rose19_nonoverlap_global"]:
        r = pt[k]
        lines.append(
            f"  {k:33s} (N={r['n']:3d}): EIV_RAW={r['eiv_raw']['slope']:+.4f}±{r['eiv_raw']['se']:.4f} | "
            f"EIV_CORR={r['eiv_corr']['slope']:+.4f}±{r['eiv_corr']['se']:.4f} | "
            f"EIV_CORR|M,z={r['eiv_corr_mz']['slope']:+.4f}±{r['eiv_corr_mz']['se']:.4f} ({r['eiv_corr_mz']['z_stat']:+.2f}s)"
        )
    cb = pt["combined_global_eiv_corr_mz"]
    cb200 = pt["combined_global_joint200_eiv_corr_mz"]
    lines.append(
        f"  Combined Global EIV CORR|M,z (N={cb['n_total']}): {cb['slope']:+.4f} ± {cb['se']:.4f} ({cb['z_stat']:+.2f}s) "
        f"[Joint 200x200 full-cov: {cb200['slope']:+.4f} ± {cb200['se']:.4f} ({cb200['z_stat']:+.2f}s)]"
    )

    lines.append("\n[3] FIRST-PRINCIPLES INTRINSIC SCATTER & CONDITIONAL LAW-OF-TOTAL-VARIANCE BENCHMARKS vs CHUNG+26 Sec. 3")
    isc = summary["empirical"]["intrinsic_scatter"]
    for k in ["pantheon_raw_all", "pantheon_raw_blue", "pantheon_raw_blue_lowz", "pantheon_corr_blue", "des_p99_all", "des_p99_blue"]:
        v = isc[k]
        lines.append(f"  {k:24s}: sig_int={v['sig_int']:.4f} (95% UCL={v['ucl95']:.4f}, unclipped={v['sig_int_unclipped']:.4f}, N={v['n_clipped']})")
    zmd = summary["sfh_dtd"].get("z_matched_spad_diagnostics")
    if zmd:
        r18 = zmd["ranges_all_18"]
        lines.append(
            f"  MD14+M26 z-match diag   : P+ blue (N={zmd['pantheon_blue_n']}, med z={zmd['pantheon_blue_z_median']:.3f}) -> "
            f"unsel z=0 std={zmd['unselected_z0_std_Gyr']:.3f} Gyr (|s|<={zmd['s_max_unselected_z0']:.4f}, dmu1={zmd['dmu_z1_unselected_z0']:+.4f}) | "
            f"z-matched RMS std={zmd['z_matched_rms_within_z_std_Gyr']:.3f} Gyr (|s|<={zmd['s_max_z_matched_within_z']:.4f}, dmu1={zmd['dmu_z1_z_matched_within_z']:+.4f}) | "
            f"low-z (<0.15, N={zmd['lowz_lt_015_n']}) std={zmd['lowz_lt_015_rms_std_Gyr']:.3f} Gyr (|s|<={zmd['s_max_lowz_z_matched']:.4f}, dmu1={zmd['dmu_z1_lowz_z_matched']:+.4f})"
        )
        lines.append(
            f"  18-model z-match ranges : z=0 |s| in [{r18['s_max_z0'][0]:.4f},{r18['s_max_z0'][1]:.4f}] (dmu1 [{r18['dmu_z1_z0'][0]:+.4f},{r18['dmu_z1_z0'][1]:+.4f}]) | "
            f"P+ blue RMS |s| in [{r18['s_max_pblue_rms'][0]:.4f},{r18['s_max_pblue_rms'][1]:.4f}] (dmu1 [{r18['dmu_z1_pblue_rms'][0]:+.4f},{r18['dmu_z1_pblue_rms'][1]:+.4f}]) | "
            f"low-z RMS |s| in [{r18['s_max_lowz_rms'][0]:.4f},{r18['s_max_lowz_rms'][1]:.4f}] (dmu1 [{r18['dmu_z1_lowz_rms'][0]:+.4f},{r18['dmu_z1_lowz_rms'][1]:+.4f}])"
        )
        zbs = zmd.get("pantheon_blue_zbins_md14_m26", [])
        if zbs:
            zbs_str = " | ".join(
                f"{b['z_range']} sig={b['sig_int']:.4f}(UCL={b['ucl95']:.4f})/std={b['md14_m26_rms_std_Gyr']:.2f}->|s|<={b['s_max_ucl95']:.4f}"
                for b in zbs
            )
            lines.append(f"  P+ blue z-binned scatter: {zbs_str}")

    ge = summary["sfh_dtd"]["galaxy_ensemble_smooth"]
    gze = summary["sfh_dtd"].get("galaxy_ensemble_z_evolution", {})
    lines.append("\n  Galaxy SFH x DTD Ensemble (N_gal=4000, unselected z=0.05; conditional on assumed DTD/SFH & fixed age gaps):")
    for dkey, v in ge.items():
        z_str = ""
        if dkey in gze:
            gz = gze[dkey]
            z_str = f" | DES-z dE_HM={gz['dE_HM_DES_zweighted']:.2f} ({gz['chung26_fixed_gap_sigma_DES_zweighted']:.1f}s), P+blu sig_in={gz['pblue_zweighted_sig_within']:.2f} (s_max={gz['pblue_zweighted_s_max_within']:.3f})"
        lines.append(
            f"  {dkey:14s}: <t>={v['mean_tprog']:.2f}, med={v['med_tprog']:.2f}, f_SF={v['f_SF_sn']:.2f}, dE_HM={v['dE_tprog_HM_Q_minus_SF']:.2f}, "
            f"sig_in={v['sig_within']:.2f}, sig_tot={v['sig_tot']:.2f}, K_all={v['K_all']:.2f}, s_max(in)={v['s_max_within_blue95']:.3f} | "
            f"C26(|s|=0.12)->sig_in={v['chung26_sig_within_if_s012']:.3f}, dHR_HM={v['chung26_pred_dHR_HM_if_s012']:.3f}{z_str}"
        )

    lines.append("\n[4] INFERRED PROGENITOR-AGE PARAMETERS & REDSHIFT SHIFT Delta_mu_age(z)")
    ip = summary["sfh_dtd"]["inferred_parameters"]
    lines.append(f"  s_prog (DES HM):  {ip['s_prog_from_des_hm']['val']:+.4f} ± {ip['s_prog_from_des_hm']['se']:.4f} mag/Gyr")
    lines.append(f"  s_prog (P+ glob): {ip['s_prog_from_pantheon_global']['val']:+.4f} ± {ip['s_prog_from_pantheon_global']['se']:.4f} mag/Gyr")
    zmd_str = f"; P+ blue z-matched unsel. RMS: |s|<={zmd['s_max_z_matched_within_z']:.4f}" if zmd else ""
    lines.append(f"  s_prog (JOINT):   {ip['s_prog_joint']['val']:+.4f} ± {ip['s_prog_joint']['se']:.4f} mag/Gyr (cond. unsel. z=0 cosmic SPAD benchmark: |s|<={ip['s_max_cosmic_spad_blue95']:.4f}{zmd_str})")
    lines.append(
        f"  Delta_PD (4-cell x1<-0.5): {ip['delta_PD_4cell']['val']:+.4f} ± {ip['delta_PD_4cell']['se']:.4f} mag; "
        f"(x1<-1.0): {ip['delta_PD_4cell_x10']['val']:+.4f} ± {ip['delta_PD_4cell_x10']['se']:.4f} mag; "
        f"(deconv HM): {ip['delta_PD_deconv_HM']['val']:+.4f} ± {ip['delta_PD_deconv_HM']['se']:.4f} mag"
    )
    for skey, v in summary["sfh_dtd"]["dmu_table"].items():
        dz = v["dmu_at_z"]
        se = v["dmu_se_at_z"]
        lines.append(
            f"  {skey:20s}: z=0.5: {dz['0.50']:+.4f}±{se['0.50']:.4f} | z=1.0: {dz['1.00']:+.4f}±{se['1.00']:.4f} | z=1.5: {dz['1.50']:+.4f}±{se['1.50']:.4f}"
        )

    lines.append("\n[5] FULL-COVARIANCE COSMOLOGICAL PROPAGATION (flat w0waCDM, SN + DESI DR2 BAO + Planck 2018 CMB)")
    for ds_lbl, ds_key in [("DES-Dovekie + DESI DR2 + CMB", "des_joint_mcmc"), ("Pantheon+ + DESI DR2 + CMB", "pantheon_joint_mcmc")]:
        lines.append(f"  --- {ds_lbl} ---")
        for skey, v in summary["cosmology"][ds_key].items():
            sh = v["shifts_vs_S0"]
            lines.append(
                f"  {skey:20s}: Om={v['Om']['mean']:.4f}±{v['Om']['std']:.4f} (d={sh['dOm']:+.4f}) | "
                f"w0={v['w0']['mean']:+.3f}±{v['w0']['std']:.3f} (d={sh['dw0']:+.3f}) | "
                f"wa={v['wa']['mean']:+.3f}±{v['wa']['std']:.3f} (d={sh['dwa']:+.3f}) | "
                f"q0={v['q0']['mean']:+.3f}±{v['q0']['std']:.3f} (d={sh['dq0']:+.3f}) | "
                f"P(q0>0)={v['P_decelerating_q0_gt_0']:.3f} | sig_LCDM={v['sigma_vs_lcdm']:.2f}s | Rhat={v['max_rhat']:.4f}"
            )

    lines.append("\n  --- Direct Per-SN Standardization Inside DES-Dovekie Full Covariance (MAP & 16k-Step MCMC) ---")
    for k, v in summary["cosmology"]["des_direct_perSN"].items():
        lines.append(
            f"  {k:26s}: LCDM dOm={v['lcdm_dOm']:+.4f} (g={v['lcdm_gamma']:+.4f}, dchi2={v['lcdm_dchi2']:.2f}) | "
            f"wCDM dw={v['wcdm_dw']:+.4f} | Joint w0wa MAP: dOm={v['joint_w0wa_dOm']:+.4f}, dw0={v['joint_w0wa_dw0']:+.4f}, dwa={v['joint_w0wa_dwa']:+.4f}, dq0={v['joint_w0wa_dq0']:+.4f} (dchi2={v['joint_w0wa_dchi2']:.2f})"
        )
    for k, v in summary["cosmology"]["des_direct_perSN_extended"].items():
        lines.append(
            f"  {k:26s}: Joint w0wa MAP: dOm={v['joint_w0wa_dOm']:+.4f}, dw0={v['joint_w0wa_dw0']:+.4f}, dwa={v['joint_w0wa_dwa']:+.4f}, dq0={v['joint_w0wa_dq0']:+.4f} (dchi2={v['joint_w0wa_dchi2']:.2f})"
        )
    for k, v in summary["cosmology"]["des_direct_perSN_mcmc"].items():
        sh = v["shifts_vs_S0"]
        g_str = f"g={v['nuisance_A']['mean']:+.4f}±{v['nuisance_A']['std']:.4f} | " if "nuisance_A" in v else ""
        lines.append(
            f"  {k+'_MCMC':26s}: Om={v['Om']['mean']:.4f}±{v['Om']['std']:.4f} (d={sh['dOm']:+.4f}) | "
            f"w0={v['w0']['mean']:+.3f}±{v['w0']['std']:.3f} (d={sh['dw0']:+.3f}) | "
            f"wa={v['wa']['mean']:+.3f}±{v['wa']['std']:.3f} (d={sh['dwa']:+.3f}) | "
            f"q0={v['q0']['mean']:+.3f}±{v['q0']['std']:.3f} (d={sh['dq0']:+.3f}) | "
            f"{g_str}Rhat={v['max_rhat']:.4f}"
        )

    lines.append("\n  --- Nuisance-Marginalized MCMC (Propagating Bias Amplitude Uncertainty) ---")
    for k, v in summary["cosmology"]["nuisance_marginalized_mcmc"].items():
        lines.append(
            f"  {k:22s}: Om={v['Om']['mean']:.4f}±{v['Om']['std']:.4f} | w0={v['w0']['mean']:+.3f}±{v['w0']['std']:.3f} | "
            f"wa={v['wa']['mean']:+.3f}±{v['wa']['std']:.3f} | q0={v['q0']['mean']:+.3f}±{v['q0']['std']:.3f} | "
            f"A={v['nuisance_A']['mean']:+.4f}±{v['nuisance_A']['std']:.4f} | Rhat={v['max_rhat']:.4f}"
        )

    s4_sens = summary["cosmology"].get("s4_zmatched_sensitivity_mcmc")
    if s4_sens:
        lines.append("\n  --- Redshift-Matched S4 Conditional Benchmark Sensitivity MCMC (MD14+M26) ---")
        for k, v in s4_sens.items():
            sh = v["shifts_vs_S0"]
            lines.append(
                f"  {k:26s}: Om={v['Om']['mean']:.4f}±{v['Om']['std']:.4f} (d={sh['dOm']:+.4f}) | "
                f"w0={v['w0']['mean']:+.3f}±{v['w0']['std']:.3f} (d={sh['dw0']:+.3f}) | "
                f"wa={v['wa']['mean']:+.3f}±{v['wa']['std']:.3f} (d={sh['dwa']:+.3f}) | "
                f"q0={v['q0']['mean']:+.3f}±{v['q0']['std']:.3f} (d={sh['dq0']:+.3f}) | "
                f"P(q0>0)={v['P_decelerating_q0_gt_0']:.3f} | sig_LCDM={v['sigma_vs_lcdm']:.2f}s | Rhat={v['max_rhat']:.4f}"
            )

    lines.append("\n[6] CONVERGENCE CHECKS (ONE STEP BEYOND RELIED-ON SETTINGS)")
    c = summary["convergence"]
    lines.append("  Gauss-Legendre order N_GL (DES+DESI+CMB w0waCDM MAP):")
    for k, v in c["gauss_legendre_order"].items():
        lines.append(f"    N_GL={k:3s}: Om={v['Om']:.6f}, w0={v['w0']:+.6f}, wa={v['wa']:+.6f}, chi2={v['chi2']:.6f}")
    lines.append("  Chebyshev basis K vs direct 1820x1820 full covariance:")
    for k, v in c["chebyshev_projection_vs_direct"].items():
        lines.append(f"    K={k:16s}: max|dchi2|={v['max_abs_chi2_err_vs_direct_1820x1820']:.3e}, chi2_MAP={v['chi2_at_MAP']:.6f}")
    lines.append("  N_tau SPAD quadrature (MD14+M26):")
    for k, v in c["ntau_spad_quadrature"].items():
        lines.append(f"    Ntau={k:4s}: mean_z0={v['mean_z0']:.6f}, std_z0={v['std_z0']:.6f}, dMean(0->1)={v['dMean_0_1']:.6f}, dfp10={v['dfp10_0_1']:.6f}")
    lines.append("  N_gal SFH ensemble (M26):")
    for k, v in c["ngal_sfh_ensemble"].items():
        lines.append(f"    Ngal={k:4s}: <t>={v['mean_tprog']:.4f}, dE_HM={v['dE_HM']:.4f}, sig_in={v['sig_within']:.4f}, sig_tot={v['sig_tot']:.4f}, K_all={v['K_all']:.4f}")
    lines.append("  emcee chain length (DES+DESI+CMB S2_emp_linear):")
    for k, v in c["mcmc_chain_length"].items():
        lines.append(f"    steps={k:4s}: Om={v['Om_mean']:.4f}±{v['Om_std']:.4f}, w0={v['w0_mean']:+.4f}±{v['w0_std']:.4f}, wa={v['wa_mean']:+.4f}±{v['wa_std']:.4f}, q0={v['q0_mean']:+.4f}, Rhat={v['max_rhat']:.4f}, tau={v['max_tau']:.1f} ({v['n_eff_tau']:.1f}x)")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="PC-003186 SN Ia Progenitor-Age Bias Analysis")
    parser.add_argument("--data-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    parser.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
    parser.add_argument("--mcmc-steps", type=int, default=6400)
    parser.add_argument("--mcmc-burn", type=int, default=1600)
    args = parser.parse_args()

    t0 = time.time()
    os.makedirs(args.outdir, exist_ok=True)
    rng = np.random.default_rng(20261226)

    print("[1/5] Loading offline SN Ia datasets and full covariance matrices...", flush=True)
    data = load_datasets(args.data_dir)

    print("[2/5] Running empirical multi-dataset GLS, color-split, 4-cell, EIV, and intrinsic scatter tests...", flush=True)
    emp_res = run_empirical_analysis(data, rng)

    print("[3/5] Running cosmic CSFH x DTD and galaxy SFH x DTD forward model + conditional variance benchmark...", flush=True)
    dtd_res = run_sfh_dtd_module(emp_res, data=data)

    print("[4/5] Running full-covariance cosmological propagation (SN-only & SN + DESI DR2 + Planck 2018 CMB MCMC)...", flush=True)
    cosmo_res = run_cosmology_module(data, dtd_res, n_steps=args.mcmc_steps, burn=args.mcmc_burn)

    print("[5/5] Running numerical & statistical convergence suite (one step beyond relied-on settings)...", flush=True)
    conv_res = run_convergence_checks(data, emp_res, dtd_res)

    dtd_save = {k: v for k, v in dtd_res.items() if k not in ("z_curve", "scenarios_raw", "basis_curves")}
    summary = {
        "runtime_seconds": round(time.time() - t0, 2),
        "empirical": emp_res,
        "sfh_dtd": dtd_save,
        "cosmology": cosmo_res,
        "convergence": conv_res,
    }
    json_path = os.path.join(args.outdir, "summary.json")
    with open(json_path, "w") as f:
        json.dump(summary, f, indent=2)

    txt = format_summary_text(summary)
    txt_path = os.path.join(args.outdir, "tables.txt")
    with open(txt_path, "w") as f:
        f.write(txt + "\n")

    print(txt)
    print(f"\nSaved {json_path} and {txt_path} in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
