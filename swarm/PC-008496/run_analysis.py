#!/usr/bin/env python3
"""
PC-008496: Origin of the High-Density Pressure Softening in Chiral EFT
Neutron-Star Matter and Quantitative Reliability Ceiling of the N3LO Band.

Self-contained deterministic analysis script reading ONLY local data in
data/ (from Zenodo 18983106, BUQEYE nuclear-matter-convergence,
and Zenodo 17377267) and writing results_summary.json.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_analysis.py
"""

import argparse
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.optimize import brentq, minimize
from scipy.stats import chi2, qmc
from itertools import permutations
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite import hermgauss

# ---------------------------------------------------------------------------
# Physical constants (CODATA 2018 / nuclear physics standard)
# ---------------------------------------------------------------------------
HBARC = 197.3269804        # MeV fm
MN = 939.56542052          # MeV
MP = 938.27208816          # MeV
M_AVG = 0.5 * (MN + MP)    # 938.91875434 MeV
DM_NP = MN - MP            # 1.29333236 MeV
ME = 0.51099895000         # MeV
N0 = 0.16                  # fm^-3 (empirical nuclear saturation density)
PI = math.pi
# Chiral 3N EFT constants (Epelbaum et al. 2002 / Hebeler & Schwenk 2010 / Drischler et al. 2019)
FPI = 92.4                 # MeV
GA = 1.29
MPI = 138.039              # MeV (isospin-averaged pion mass)
LCHI = 700.0               # MeV


# ---------------------------------------------------------------------------
# Free Fermi gas and relativistic electron thermodynamics
# ---------------------------------------------------------------------------
def kf_species(n, x):
    """Neutron and proton Fermi momenta [fm^-1] for density n [fm^-3] and proton fraction x."""
    n = np.asarray(n, dtype=float)
    x = np.asarray(x, dtype=float)
    kfn = np.cbrt(3.0 * PI**2 * np.maximum(n * (1.0 - x), 0.0))
    kfp = np.cbrt(3.0 * PI**2 * np.maximum(n * x, 0.0))
    return kfn, kfp


def kf_eff_mev(n, x, mode="max"):
    """Expansion momentum scale [MeV] as in Göttling et al. (2512.19593) and Drischler et al. (2004.07805)."""
    kfn, kfp = kf_species(n, x)
    if mode == "max":
        kf = np.maximum(kfn, kfp)
    elif mode == "rms":
        # Density-weighted rms momentum sqrt(<k^2>) = sqrt(3/5) * [(1-x)kfn^2 + x kfp^2]^{1/2}
        kf = np.sqrt(0.6 * ((1.0 - x) * kfn**2 + x * kfp**2))
    elif mode == "snm_equiv":
        kf = np.cbrt(1.5 * PI**2 * np.maximum(n, 0.0))
    else:
        raise ValueError(f"Unknown mode: {mode}")
    return kf * HBARC


def e_fg(n, x, use_split_mass=False):
    """Non-relativistic free Fermi gas energy per nucleon [MeV]."""
    kfn, kfp = kf_species(n, x)
    mn = MN if use_split_mass else M_AVG
    mp = MP if use_split_mass else M_AVG
    en = (3.0 / 10.0) * (HBARC**2 / mn) * kfn**2
    ep = (3.0 / 10.0) * (HBARC**2 / mp) * kfp**2
    return (1.0 - x) * en + x * ep


def d_e_fg_dn(n, x, use_split_mass=False):
    """Exact d(E_FG)/dn [MeV fm^3] = (2/3) E_FG / n."""
    return (2.0 / 3.0) * e_fg(n, x, use_split_mass=use_split_mass) / n


def d_e_fg_dx(n, x, use_split_mass=False):
    """Exact d(E_FG)/dx [MeV] = (5/3)(e_p - e_n) = (1/2) hbar^2 (kfp^2/mp - kfn^2/mn)."""
    kfn, kfp = kf_species(n, x)
    mn = MN if use_split_mass else M_AVG
    mp = MP if use_split_mass else M_AVG
    mun_fg = 0.5 * (HBARC**2 / mn) * kfn**2
    mup_fg = 0.5 * (HBARC**2 / mp) * kfp**2
    return mup_fg - mun_fg


def electron_thermo(ne):
    """Exact zero-temperature relativistic electron Fermi gas: mu_e [MeV], eps_e_full [MeV/fm^3], P_e [MeV/fm^3]."""
    ne = np.asarray(ne, dtype=float)
    kfe = np.cbrt(3.0 * PI**2 * np.maximum(ne, 0.0)) * HBARC  # MeV
    mu_e = np.sqrt(kfe**2 + ME**2)
    z = kfe / ME
    # Exact standard relativistic Fermi gas integrals (eps_e_full includes electron rest mass ne*ME)
    sq = np.sqrt(1.0 + z**2)
    arsinh_z = np.arcsinh(z)
    pref = (ME**4) / (8.0 * PI**2 * HBARC**3)
    eps_e_full = pref * (z * sq * (1.0 + 2.0 * z**2) - arsinh_z)
    p_e = pref * (z * sq * (2.0 * z**2 / 3.0 - 1.0) + arsinh_z)
    return mu_e, eps_e_full, p_e


def e_ref_bq(n):
    """BUQEYE / Göttling baseline reference energy scale E_ref = 16 (n/n0)^{2/3} [MeV]."""
    return 16.0 * (np.asarray(n, dtype=float) / N0) ** (2.0 / 3.0)


def p_ref_bq(n):
    """Consistent pressure reference scale P_ref = n^2 d(E_ref)/dn = (2/3) n E_ref [MeV/fm^3]."""
    n = np.asarray(n, dtype=float)
    return (2.0 / 3.0) * n * e_ref_bq(n)


# ---------------------------------------------------------------------------
# GP Kernels and Analytic Derivatives
# ---------------------------------------------------------------------------
def rbf_kernel_1d(x1, x2, ell):
    d = (x1[:, None] - x2[None, :]) / ell
    return np.exp(-0.5 * d**2)


def matern52_kernel_1d(x1, x2, ell):
    r = np.abs(x1[:, None] - x2[None, :]) / ell
    s5r = math.sqrt(5.0) * r
    return (1.0 + s5r + (5.0 / 3.0) * r**2) * np.exp(-s5r)


def matern32_kernel_1d(x1, x2, ell):
    r = np.abs(x1[:, None] - x2[None, :]) / ell
    s3r = math.sqrt(3.0) * r
    return (1.0 + s3r) * np.exp(-s3r)


def kernel_1d(x1, x2, ell, kind="rbf"):
    if kind == "rbf":
        return rbf_kernel_1d(x1, x2, ell)
    if kind == "matern52":
        return matern52_kernel_1d(x1, x2, ell)
    if kind == "matern32":
        return matern32_kernel_1d(x1, x2, ell)
    raise ValueError(f"Unknown kernel: {kind}")


class SmoothGP1D:
    """
    1D Gaussian Process regressor for E_int(u) with exact analytic 1st and 2nd
    derivatives in coordinate u (typically k_F or n). Used to emulate noisy MBPT
    curves smoothly and extract P(n) = n^2 dE/dn and c_s^2(n) cleanly.
    """

    def __init__(self, u_train, y_train, noise_std=None, ell_bounds=(0.15, 2.5)):
        self.u_train = np.asarray(u_train, dtype=float)
        self.y_train = np.asarray(y_train, dtype=float)
        self.y_mean = float(np.mean(self.y_train))
        self.y_std = float(np.std(self.y_train)) if np.std(self.y_train) > 1e-12 else 1.0
        yc = (self.y_train - self.y_mean) / self.y_std
        self.yc = yc
        npts = len(self.u_train)

        def neg_lml(params):
            log_sig, log_ell, log_sn = params
            sig2 = math.exp(2.0 * log_sig)
            ell = math.exp(log_ell)
            sn2 = math.exp(2.0 * log_sn) if noise_std is None else (noise_std / self.y_std) ** 2
            K = sig2 * rbf_kernel_1d(self.u_train, self.u_train, ell) + (sn2 + 1e-10) * np.eye(npts)
            try:
                L, lower = cho_factor(K, lower=True, check_finite=False)
            except np.linalg.LinAlgError:
                return 1e12
            alpha = cho_solve((L, lower), yc, check_finite=False)
            logdet = 2.0 * np.sum(np.log(np.diag(L)))
            return 0.5 * (float(yc @ alpha) + logdet + npts * math.log(2.0 * PI))

        if noise_std is None:
            bounds = [(-3.0, 3.0), (math.log(ell_bounds[0]), math.log(ell_bounds[1])), (-12.0, -2.5)]
            inits = [(0.0, math.log(0.6), math.log(1e-3)), (0.5, math.log(1.0), math.log(5e-4))]
        else:
            sn_fix = math.log(max(noise_std / self.y_std, 1e-7))
            bounds = [(-3.0, 3.0), (math.log(ell_bounds[0]), math.log(ell_bounds[1])), (sn_fix, sn_fix)]
            inits = [(0.0, math.log(0.6), sn_fix), (0.5, math.log(1.0), sn_fix)]

        best_res = None
        for x0 in inits:
            res = minimize(neg_lml, x0, method="L-BFGS-B", bounds=bounds)
            if best_res is None or res.fun < best_res.fun:
                best_res = res

        self.sig2 = math.exp(2.0 * best_res.x[0])
        self.ell = math.exp(best_res.x[1])
        self.sn2 = math.exp(2.0 * best_res.x[2]) if noise_std is None else (noise_std / self.y_std) ** 2
        K = self.sig2 * rbf_kernel_1d(self.u_train, self.u_train, self.ell) + (self.sn2 + 1e-10) * np.eye(npts)
        self.L, self.lower = cho_factor(K, lower=True, check_finite=False)
        self.alpha = cho_solve((self.L, self.lower), yc, check_finite=False)

    def predict(self, u_eval):
        """Return (y, dy/du, d2y/du2, std_y, std_dy_du)."""
        u_eval = np.atleast_1d(np.asarray(u_eval, dtype=float))
        diff = u_eval[:, None] - self.u_train[None, :]
        inv_l2 = 1.0 / (self.ell**2)
        K_s = self.sig2 * np.exp(-0.5 * (diff**2) * inv_l2)
        dK_s = -diff * inv_l2 * K_s
        d2K_s = ((diff**2) * (inv_l2**2) - inv_l2) * K_s

        y = self.y_mean + self.y_std * (K_s @ self.alpha)
        dy = self.y_std * (dK_s @ self.alpha)
        d2y = self.y_std * (d2K_s @ self.alpha)

        v = solve_triangular(self.L, K_s.T, lower=True, check_finite=False)
        var_y = np.maximum(self.sig2 - np.sum(v**2, axis=0), 0.0) * (self.y_std**2)

        vd = solve_triangular(self.L, dK_s.T, lower=True, check_finite=False)
        var_dy = np.maximum(self.sig2 * inv_l2 - np.sum(vd**2, axis=0), 0.0) * (self.y_std**2)
        return y, dy, d2y, np.sqrt(var_y), np.sqrt(var_dy)


class SmoothGP2D:
    """
    2D RBF Gaussian Process emulator for E_int(u, x) with exact analytic
    partial derivatives dE/du and dE/dx, reproducing the 2D emulator architecture
    of Göttling et al. (2512.19593).
    """

    def __init__(self, u_train, x_train, y_train, noise_std=0.020):
        self.u_train = np.asarray(u_train, dtype=float)
        self.x_train = np.asarray(x_train, dtype=float)
        self.y_train = np.asarray(y_train, dtype=float)
        self.y_mean = float(np.mean(self.y_train))
        self.y_std = float(np.std(self.y_train)) if np.std(self.y_train) > 1e-12 else 1.0
        self.yc = (self.y_train - self.y_mean) / self.y_std
        self.noise_std = float(noise_std)
        npts = len(self.y_train)
        sn2_scaled = (self.noise_std / self.y_std) ** 2

        du2 = (self.u_train[:, None] - self.u_train[None, :]) ** 2
        dx2 = (self.x_train[:, None] - self.x_train[None, :]) ** 2

        def neg_lml(params):
            log_sig, log_lu, log_lx = params
            sig2 = math.exp(2.0 * log_sig)
            lu = math.exp(log_lu)
            lx = math.exp(log_lx)
            K = sig2 * np.exp(-0.5 * (du2 / lu**2 + dx2 / lx**2)) + (sn2_scaled + 1e-10) * np.eye(npts)
            try:
                L, lower = cho_factor(K, lower=True, check_finite=False)
            except np.linalg.LinAlgError:
                return 1e12
            alpha = cho_solve((L, lower), self.yc, check_finite=False)
            logdet = 2.0 * np.sum(np.log(np.diag(L)))
            return 0.5 * (float(self.yc @ alpha) + logdet + npts * math.log(2.0 * PI))

        bounds = [(-3.0, 4.0), (math.log(0.05), math.log(3.0)), (math.log(0.05), math.log(2.5))]
        best_res = None
        for x0 in [(0.0, math.log(0.5), math.log(0.4)), (0.5, math.log(0.2), math.log(0.25))]:
            res = minimize(neg_lml, x0, method="L-BFGS-B", bounds=bounds)
            if best_res is None or res.fun < best_res.fun:
                best_res = res

        self.sig2 = math.exp(2.0 * best_res.x[0])
        self.lu = math.exp(best_res.x[1])
        self.lx = math.exp(best_res.x[2])
        K = self.sig2 * np.exp(-0.5 * (du2 / self.lu**2 + dx2 / self.lx**2)) + (sn2_scaled + 1e-10) * np.eye(npts)
        self.L, self.lower = cho_factor(K, lower=True, check_finite=False)
        self.alpha = cho_solve((self.L, self.lower), self.yc, check_finite=False)

    def predict(self, u_eval, x_eval):
        u_eval = np.atleast_1d(np.asarray(u_eval, dtype=float))
        x_eval = np.atleast_1d(np.asarray(x_eval, dtype=float))
        du = u_eval[:, None] - self.u_train[None, :]
        dx = x_eval[:, None] - self.x_train[None, :]
        K_s = self.sig2 * np.exp(-0.5 * (du**2 / self.lu**2 + dx**2 / self.lx**2))
        dK_du = -(du / self.lu**2) * K_s
        dK_dx = -(dx / self.lx**2) * K_s
        y = self.y_mean + self.y_std * (K_s @ self.alpha)
        dy_du = self.y_std * (dK_du @ self.alpha)
        dy_dx = self.y_std * (dK_dx @ self.alpha)
        return y, dy_du, dy_dx


def emulate_eos_1d(n_arr, e_arr, n_eval, x_val, use_kf=True, noise_std=None):
    """
    Fit SmoothGP1D to interaction energy E_int(u) and return E, P, dP/dn, c_s^2
    on n_eval. Also returns cubic-spline cross-check.
    """
    n_arr = np.asarray(n_arr, dtype=float)
    e_arr = np.asarray(e_arr, dtype=float)
    n_eval = np.asarray(n_eval, dtype=float)
    e_int = e_arr - e_fg(n_arr, x_val)

    if use_kf:
        # Use standard k_F = (3 pi^2 n / 2)^{1/3} for SNM or (3 pi^2 n)^{1/3} for PNM
        fac = 3.0 * PI**2 if x_val == 0.0 else 1.5 * PI**2
        u_tr = np.cbrt(fac * n_arr)
        u_ev = np.cbrt(fac * n_eval)
        du_dn = u_ev / (3.0 * n_eval)
        d2u_dn2 = -2.0 * u_ev / (9.0 * n_eval**2)
    else:
        u_tr = n_arr
        u_ev = n_eval
        du_dn = np.ones_like(n_eval)
        d2u_dn2 = np.zeros_like(n_eval)

    gp = SmoothGP1D(u_tr, e_int, noise_std=noise_std)
    ei, dei_du, d2ei_du2, sei, sdei_du = gp.predict(u_ev)

    e_tot = e_fg(n_eval, x_val) + ei
    de_dn = d_e_fg_dn(n_eval, x_val) + dei_du * du_dn
    d2e_dn2 = -(2.0 / 9.0) * e_fg(n_eval, x_val) / (n_eval**2) + d2ei_du2 * (du_dn**2) + dei_du * d2u_dn2
    p = (n_eval**2) * de_dn
    dp_dn = 2.0 * n_eval * de_dn + (n_eval**2) * d2e_dn2
    eps = n_eval * (M_AVG + e_tot)
    deps_dn = M_AVG + e_tot + n_eval * de_dn
    cs2 = dp_dn / deps_dn
    p_std_emu = (n_eval**2) * sdei_du * np.abs(du_dn)

    # Cross-check with natural cubic spline directly on E_int(n)
    cs_spl = CubicSpline(n_arr, e_int, bc_type="natural")
    p_spl = (n_eval**2) * (d_e_fg_dn(n_eval, x_val) + cs_spl(n_eval, 1))

    return {
        "n": n_eval,
        "E": e_tot,
        "E_int": ei,
        "dE_dn": de_dn,
        "P": p,
        "P_spline": p_spl,
        "P_std_emu": p_std_emu,
        "dP_dn": dp_dn,
        "eps": eps,
        "cs2": cs2,
        "gp_ell": gp.ell,
        "gp_noise_mev": math.sqrt(gp.sn2) * gp.y_std,
    }


def solve_beta_eq_quadratic(n_eval, eos_pnm, eos_snm, include_dm_np=True, nq_shift_fn=None):
    """
    Solve cold beta-equilibrium mu_n - mu_p + (m_n - m_p) = mu_e
    under quadratic isospin interpolation of E_int:
      E_int(n, x) = E_int_SNM(n) + S2_int(n) * (1 - 2x)^2 + nq_shift(n, x)
    with exact kinetic energy E_FG(n, x) and exact relativistic electron gas.
    Also computes the exact thermodynamic total energy per baryon
      E_tot = E_nuc + eps_e_full / n - x_beta * (m_n - m_p)
    which obeys dE_tot/dx = 0 at beta-equilibrium and n^2 dE_tot/dn = P_tot = P_nuc + P_e identically.
    """
    n_eval = np.asarray(n_eval, dtype=float)
    ei_pnm = eos_pnm["E_int"]
    ei_snm = eos_snm["E_int"]
    dei_pnm = eos_pnm["dE_dn"] - d_e_fg_dn(n_eval, 0.0)
    dei_snm = eos_snm["dE_dn"] - d_e_fg_dn(n_eval, 0.5)
    s2_int = ei_pnm - ei_snm
    ds2_int_dn = dei_pnm - dei_snm

    xb_arr = np.zeros_like(n_eval)
    e_nuc = np.zeros_like(n_eval)
    e_tot = np.zeros_like(n_eval)
    p_nuc = np.zeros_like(n_eval)
    p_e_arr = np.zeros_like(n_eval)
    mu_n_arr = np.zeros_like(n_eval)
    mu_p_arr = np.zeros_like(n_eval)
    mu_e_arr = np.zeros_like(n_eval)
    eps_tot = np.zeros_like(n_eval)

    dm = DM_NP if include_dm_np else 0.0

    for i, n in enumerate(n_eval):
        def beta_residual(x):
            de_int_dx = -4.0 * (1.0 - 2.0 * x) * s2_int[i]
            if nq_shift_fn is not None:
                _, dnq_dx, _ = nq_shift_fn(n, x)
                de_int_dx += dnq_dx
            d_e_tot_dx = d_e_fg_dx(n, x) + de_int_dx
            mu_e_val, _, _ = electron_thermo(n * x)
            return (-d_e_tot_dx + dm) - float(mu_e_val)

        f_lo = beta_residual(1e-6)
        f_hi = beta_residual(0.45)
        if f_lo * f_hi < 0:
            xb = brentq(beta_residual, 1e-6, 0.45, xtol=1e-11)
        else:
            xb = 1e-6 if f_lo < 0 else 0.45
        xb_arr[i] = xb

        nq_e, nq_dx, nq_dn = (0.0, 0.0, 0.0) if nq_shift_fn is None else nq_shift_fn(n, xb)
        delta = 1.0 - 2.0 * xb
        e_val = e_fg(n, xb) + ei_snm[i] + s2_int[i] * (delta**2) + nq_e
        de_dn_val = d_e_fg_dn(n, xb) + dei_snm[i] + ds2_int_dn[i] * (delta**2) + nq_dn
        de_dx_val = d_e_fg_dx(n, xb) - 4.0 * delta * s2_int[i] + nq_dx

        p_n = (n**2) * de_dn_val
        mu_e_val, eps_e_full, p_e_val = electron_thermo(n * xb)
        mu_n_val = e_val + n * de_dn_val - xb * de_dx_val
        mu_p_val = e_val + n * de_dn_val + (1.0 - xb) * de_dx_val

        e_nuc[i] = e_val
        e_tot[i] = e_val + float(eps_e_full) / n - xb * dm
        p_nuc[i] = p_n
        p_e_arr[i] = float(p_e_val)
        mu_n_arr[i] = mu_n_val
        mu_p_arr[i] = mu_p_val
        mu_e_arr[i] = float(mu_e_val)
        eps_tot[i] = n * ((1.0 - xb) * MN + xb * MP + e_val) + float(eps_e_full) if include_dm_np else (
            n * (M_AVG + e_val) + float(eps_e_full)
        )

    p_tot = p_nuc + p_e_arr
    cs_p = CubicSpline(n_eval, p_tot)
    cs_e = CubicSpline(n_eval, eps_tot)
    cs2 = cs_p(n_eval, 1) / cs_e(n_eval, 1)

    return {
        "n": n_eval,
        "x_beta": xb_arr,
        "E_nuc": e_nuc,
        "E_tot": e_tot,
        "P_nuc": p_nuc,
        "P_e": p_e_arr,
        "P_tot": p_tot,
        "mu_n": mu_n_arr,
        "mu_p": mu_p_arr,
        "mu_e": mu_e_arr,
        "eps_tot": eps_tot,
        "cs2": cs2,
    }


# ---------------------------------------------------------------------------
# Hierarchical Bayesian GP Truncation Model (BUQEYE / Melendez et al. 2019,
# Drischler et al. 2020 PRC 102, 054315, Göttling et al. 2512.19593)
# ---------------------------------------------------------------------------
def log_marginal_likelihood_gp_truncation(
    u_pts,
    delta_y_dict,
    y_ref,
    kf_mev,
    lambda_b,
    ell,
    nu0=1.0,
    tau0=1.0,
    kernel="rbf",
    jitter=1e-4,
    orders=(2, 3, 4),
    use_pressure_factor=False,
):
    """
    Exact log marginal likelihood log p({Delta y_k}_{k in orders} | Lambda_b, ell)
    under the BUQEYE hierarchical GP model:
      c_k(u) ~ GP(0, cbar^2 * k(u, u'; ell)),  cbar^2 ~ Inv-chi^2(nu0, tau0^2)
      Delta y_k(u) = y_ref(u) * fac_k * Q(u)^k * c_k(u)
    with exact change-of-variables Jacobian:
      log |det J| = -sum_{k in orders} sum_i log(y_ref_i * fac_k * Q_i^k).
    """
    Q = kf_mev / lambda_b
    if np.any(Q <= 0.0) or np.any(Q >= 1.5):
        return -np.inf

    n_pts = len(u_pts)
    R = kernel_1d(u_pts, u_pts, ell, kind=kernel) + jitter * np.eye(n_pts)
    try:
        L, lower = cho_factor(R, lower=True, check_finite=False)
    except np.linalg.LinAlgError:
        return -np.inf

    logdet_R = 2.0 * np.sum(np.log(np.diag(L)))
    n_ord = len(orders)

    quad_sum = 0.0
    log_jac = 0.0
    for k in orders:
        fac_k = (1.0 + 0.5 * k) if use_pressure_factor else 1.0
        scale = y_ref * fac_k * (Q**k)
        c_k = delta_y_dict[k] / scale
        v = solve_triangular(L, c_k, lower=True, check_finite=False)
        quad_sum += float(np.dot(v, v))
        log_jac -= float(np.sum(np.log(np.abs(scale))))

    nu = nu0 + n_ord * n_pts
    nu_tau2 = nu0 * (tau0**2) + quad_sum

    # Exact student-t marginal likelihood (up to constants independent of Lambda_b, ell)
    log_p_c = -0.5 * n_ord * logdet_R - 0.5 * nu * math.log(nu_tau2)
    return log_p_c + log_jac


def infer_lambda_b_1d(
    u_pts,
    delta_y_dict,
    y_ref,
    kf_mev,
    lb_grid=None,
    ell_grid=None,
    nu0=1.0,
    tau0=1.0,
    kernel="rbf",
    jitter=1e-4,
    orders=(2, 3, 4),
    lb_prior="uniform",
    use_pressure_factor=False,
):
    """
    Compute full 2D posterior p(Lambda_b, ell | {Delta y_k}) on a quadrature grid,
    marginalize over ell (log-uniform prior on ell, i.e., flat in log(ell)),
    and return median, mean, 68% and 95% credible intervals of Lambda_b,
    plus MAP (Lambda_b, ell) and posterior-mean cbar.
    """
    if lb_grid is None:
        lb_grid = np.linspace(220.0, 1000.0, 120)
    if ell_grid is None:
        u_span = float(np.max(u_pts) - np.min(u_pts))
        ell_grid = np.geomspace(max(0.08 * u_span, 0.03), max(3.5 * u_span, 0.6), 40)

    log_ell = np.log(ell_grid)
    log_post = np.full((len(lb_grid), len(ell_grid)), -np.inf)

    for i, lb in enumerate(lb_grid):
        if lb_prior == "uniform":
            lp_lb = 0.0
        elif lb_prior == "gaussian_600_150":
            lp_lb = -0.5 * ((lb - 600.0) / 150.0) ** 2
        elif lb_prior == "jeffreys":
            lp_lb = -math.log(lb)
        else:
            raise ValueError(f"Unknown prior: {lb_prior}")

        for j, ell in enumerate(ell_grid):
            ll = log_marginal_likelihood_gp_truncation(
                u_pts, delta_y_dict, y_ref, kf_mev, lb, ell,
                nu0=nu0, tau0=tau0, kernel=kernel, jitter=jitter,
                orders=orders, use_pressure_factor=use_pressure_factor
            )
            log_post[i, j] = ll + lp_lb

    m_max = float(np.max(log_post))
    if not np.isfinite(m_max):
        return {"median": float("nan"), "ci68": [float("nan"), float("nan")], "ci95": [float("nan"), float("nan")]}

    w = np.exp(log_post - m_max)
    # Marginalize over log(ell) using trapezoidal rule (scale-invariant Jeffreys prior on ell)
    p_lb_unnorm = np.trapezoid(w, log_ell, axis=1)
    norm_lb = float(np.trapezoid(p_lb_unnorm, lb_grid))
    p_lb = p_lb_unnorm / norm_lb

    # Marginalize over lb for ell posterior
    p_logell_unnorm = np.trapezoid(w, lb_grid, axis=0)
    p_logell = p_logell_unnorm / float(np.trapezoid(p_logell_unnorm, log_ell))
    ell_med = float(math.exp(np.interp(0.5, np.cumsum(0.5 * (p_logell[:-1] + p_logell[1:]) * np.diff(log_ell)), log_ell[1:])))

    # CDF of Lambda_b
    cdf = np.zeros_like(lb_grid)
    cdf[1:] = np.cumsum(0.5 * (p_lb[:-1] + p_lb[1:]) * np.diff(lb_grid))
    cdf /= cdf[-1]

    def q_val(q):
        return float(np.interp(q, cdf, lb_grid))

    mean_lb = float(np.trapezoid(lb_grid * p_lb, lb_grid))
    i_map, j_map = np.unravel_index(int(np.argmax(log_post)), log_post.shape)
    lb_map = float(lb_grid[i_map])
    ell_map = float(ell_grid[j_map])

    # Compute posterior-mean cbar at MAP (lb_map, ell_map)
    R = kernel_1d(u_pts, u_pts, ell_map, kind=kernel) + jitter * np.eye(len(u_pts))
    L, lower = cho_factor(R, lower=True, check_finite=False)
    Q_map = kf_mev / lb_map
    quad_sum = 0.0
    for k in orders:
        fac_k = (1.0 + 0.5 * k) if use_pressure_factor else 1.0
        c_k = delta_y_dict[k] / (y_ref * fac_k * (Q_map**k))
        v = solve_triangular(L, c_k, lower=True, check_finite=False)
        quad_sum += float(np.dot(v, v))
    nu = nu0 + len(orders) * len(u_pts)
    cbar_hat = math.sqrt((nu0 * tau0**2 + quad_sum) / nu)

    return {
        "median": q_val(0.50),
        "mean": mean_lb,
        "ci68": [q_val(0.16), q_val(0.84)],
        "ci95": [q_val(0.025), q_val(0.975)],
        "map_lb": lb_map,
        "map_ell": ell_map,
        "med_ell": ell_med,
        "cbar_at_map": cbar_hat,
    }


def infer_lambda_b_2d(
    u_pts,
    x_pts,
    delta_y_dict,
    y_ref,
    kf_mev,
    lb_grid=None,
    lu_grid=None,
    lx_grid=None,
    nu0=1.0,
    tau0=1.0,
    jitter=1e-4,
    orders=(2, 3, 4),
):
    """Exact 2D (n, x) Bayesian GP marginal likelihood for Lambda_b marginalizing over (l_u, l_x)."""
    if lb_grid is None:
        lb_grid = np.linspace(260.0, 900.0, 65)
    if lu_grid is None:
        lu_grid = np.geomspace(0.08, 1.2, 14)
    if lx_grid is None:
        lx_grid = np.geomspace(0.08, 1.2, 14)

    n_pts = len(u_pts)
    du2 = (u_pts[:, None] - u_pts[None, :]) ** 2
    dx2 = (x_pts[:, None] - x_pts[None, :]) ** 2

    # Precompute Cholesky factors for each (lu, lx) pair (independent of Lambda_b!)
    chol_cache = []
    for lu in lu_grid:
        for lx in lx_grid:
            R = np.exp(-0.5 * (du2 / lu**2 + dx2 / lx**2)) + jitter * np.eye(n_pts)
            L, lower = cho_factor(R, lower=True, check_finite=False)
            logdet = 2.0 * np.sum(np.log(np.diag(L)))
            chol_cache.append((lu, lx, L, logdet))

    n_ord = len(orders)
    nu = nu0 + n_ord * n_pts
    log_post = np.full((len(lb_grid), len(lu_grid), len(lx_grid)), -np.inf)

    for i, lb in enumerate(lb_grid):
        Q = kf_mev / lb
        c_list = []
        log_jac = 0.0
        for k in orders:
            scale = y_ref * (Q**k)
            c_list.append(delta_y_dict[k] / scale)
            log_jac -= float(np.sum(np.log(np.abs(scale))))
        idx = 0
        for j in range(len(lu_grid)):
            for m in range(len(lx_grid)):
                _, _, L, logdet = chol_cache[idx]
                idx += 1
                quad_sum = 0.0
                for c_k in c_list:
                    v = solve_triangular(L, c_k, lower=True, check_finite=False)
                    quad_sum += float(np.dot(v, v))
                log_post[i, j, m] = -0.5 * n_ord * logdet - 0.5 * nu * math.log(nu0 * tau0**2 + quad_sum) + log_jac

    m_max = float(np.max(log_post))
    w = np.exp(log_post - m_max)
    w_x = np.trapezoid(w, np.log(lx_grid), axis=2)
    p_lb_unnorm = np.trapezoid(w_x, np.log(lu_grid), axis=1)
    p_lb = p_lb_unnorm / float(np.trapezoid(p_lb_unnorm, lb_grid))
    cdf = np.zeros_like(lb_grid)
    cdf[1:] = np.cumsum(0.5 * (p_lb[:-1] + p_lb[1:]) * np.diff(lb_grid))
    cdf /= cdf[-1]

    i_map, j_map, m_map = np.unravel_index(int(np.argmax(log_post)), log_post.shape)
    return {
        "median": float(np.interp(0.50, cdf, lb_grid)),
        "mean": float(np.trapezoid(lb_grid * p_lb, lb_grid)),
        "ci68": [float(np.interp(0.16, cdf, lb_grid)), float(np.interp(0.84, cdf, lb_grid))],
        "ci95": [float(np.interp(0.025, cdf, lb_grid)), float(np.interp(0.975, cdf, lb_grid))],
        "map_lb": float(lb_grid[i_map]),
        "map_lu": float(lu_grid[j_map]),
        "map_lx": float(lx_grid[m_map]),
    }


def gp_truncation_diagnostics_and_pressure_band(
    n_pts,
    c_dict,
    e_ref_fn,
    kf_mev_fn,
    lambda_b,
    orders_train=(2, 3),
    order_test=4,
    ell_fixed=None,
    nu0=1.0,
    tau0=1.0,
    kernel="rbf",
    jitter=1e-4,
    n_eval=None,
    use_kf_coord=True,
    x_val=0.0,
):
    """
    Fit BUQEYE GP model to expansion coefficients c_k for k in orders_train
    at fixed Lambda_b, evaluate:
      - Mahalanobis distance D^2_MD(c_test), D^2_MD/M, upper-tail p-value;
      - Pivoted Cholesky diagnostic D_PC(c_test) (Bastos & O'Hagan 2009 / Melendez et al. 2019);
      - Truncation standard deviations sigma_N2LO(E, P) and sigma_N3LO(E, P) via exact
        analytic GP derivative propagation:
          Var(delta E_k) = cbar^2 * [E_ref * Q^{k+1}/sqrt(1-Q^2)]^2 * k(u, u)
          Var(delta P_k) = n^4 * d^2/dn_1 dn_2 Cov(delta E_k(n_1), delta E_k(n_2))|_{n_1=n_2=n}.
    """
    n_pts = np.asarray(n_pts, dtype=float)
    if n_eval is None:
        n_eval = n_pts

    def n_to_u(nv):
        if use_kf_coord:
            fac = 3.0 * PI**2 if x_val == 0.0 else 1.5 * PI**2
            return np.cbrt(fac * nv)
        return nv

    def du_dn_fn(nv):
        if use_kf_coord:
            fac = 3.0 * PI**2 if x_val == 0.0 else 1.5 * PI**2
            return np.cbrt(fac * nv) / (3.0 * nv)
        return np.ones_like(nv)

    u_tr = n_to_u(n_pts)
    n_m = len(n_pts)

    # Optimize ell on orders_train if not fixed
    if ell_fixed is None:
        u_span = float(np.max(u_tr) - np.min(u_tr))
        ell_grid = np.geomspace(max(0.10 * u_span, 0.04), max(3.0 * u_span, 0.8), 60)
        best_ll, best_ell = -np.inf, ell_grid[len(ell_grid) // 2]
        for ell in ell_grid:
            R = kernel_1d(u_tr, u_tr, ell, kind=kernel) + jitter * np.eye(n_m)
            try:
                L, lower = cho_factor(R, lower=True, check_finite=False)
            except np.linalg.LinAlgError:
                continue
            logdet = 2.0 * np.sum(np.log(np.diag(L)))
            qs = 0.0
            for k in orders_train:
                v = solve_triangular(L, c_dict[k], lower=True, check_finite=False)
                qs += float(np.dot(v, v))
            nu = nu0 + len(orders_train) * n_m
            ll = -0.5 * len(orders_train) * logdet - 0.5 * nu * math.log(nu0 * tau0**2 + qs)
            if ll > best_ll:
                best_ll, best_ell = ll, float(ell)
        ell = best_ell
    else:
        ell = float(ell_fixed)

    # Estimate cbar^2 using all orders_train (for predictive test on order_test) and all orders_train + (order_test,)
    R = kernel_1d(u_tr, u_tr, ell, kind=kernel) + jitter * np.eye(n_m)
    L, lower = cho_factor(R, lower=True, check_finite=False)

    qs_train = 0.0
    for k in orders_train:
        v = solve_triangular(L, c_dict[k], lower=True, check_finite=False)
        qs_train += float(np.dot(v, v))
    nu_train = nu0 + len(orders_train) * n_m
    # Expected value of Inv-chi^2(nu, tau^2) is nu/(nu-2) * tau^2
    tau2_train = (nu0 * tau0**2 + qs_train) / nu_train
    cbar2_train = tau2_train * (nu_train / max(nu_train - 2.0, 1.0))

    # Full cbar^2 including order_test (for N3LO truncation band)
    v_test = solve_triangular(L, c_dict[order_test], lower=True, check_finite=False)
    qs_test = float(np.dot(v_test, v_test))
    nu_all = nu0 + (len(orders_train) + 1) * n_m
    tau2_all = (nu0 * tau0**2 + qs_train + qs_test) / nu_all
    cbar2_all = tau2_all * (nu_all / max(nu_all - 2.0, 1.0))

    # Mahalanobis distance of order_test against prior Cov = cbar2_train * R
    d2_md = qs_test / cbar2_train
    d2_md_per_dof = d2_md / n_m
    p_val_md = float(1.0 - chi2.cdf(d2_md, df=n_m))

    # Spectral / eigenmode decomposition of D^2_MD (ascending eigenvalues of R)
    eigvals_R, eigvecs_R = np.linalg.eigh(R)
    proj_test = eigvecs_R.T @ c_dict[order_test]
    eig_mode_contrib_d2 = (proj_test**2) / (cbar2_train * eigvals_R)

    # Pivoted Cholesky diagnostic D_PC = G^{-1} c_test where P^T (cbar2_train R) P = L_p L_p^T
    K_prior = cbar2_train * R
    # Exact pivoted Cholesky factorization (complete diagonal pivoting)
    A = K_prior.copy()
    perm = list(range(n_m))
    Lp = np.zeros((n_m, n_m))
    for i in range(n_m):
        piv_rel = int(np.argmax(np.diag(A)[i:]))
        piv = i + piv_rel
        if piv != i:
            A[[i, piv], :] = A[[piv, i], :]
            A[:, [i, piv]] = A[:, [piv, i]]
            Lp[[i, piv], :i] = Lp[[piv, i], :i]
            perm[i], perm[piv] = perm[piv], perm[i]
        diag_val = max(A[i, i], 1e-15)
        Lp[i, i] = math.sqrt(diag_val)
        if i + 1 < n_m:
            Lp[i + 1:, i] = A[i + 1:, i] / Lp[i, i]
            A[i + 1:, i + 1:] -= np.outer(Lp[i + 1:, i], Lp[i + 1:, i])
    c_perm = c_dict[order_test][perm]
    d_pc_pivoted = solve_triangular(Lp, c_perm, lower=True, check_finite=False)
    # Map back to density order for interpretability
    d_pc_by_n = np.zeros(n_m)
    for idx_p, orig_i in enumerate(perm):
        d_pc_by_n[orig_i] = d_pc_pivoted[idx_p]

    # Exact analytic truncation std for E and P at N2LO (k_max=3, omits k>=4) and N3LO (k_max=4, omits k>=5)
    # For delta E_{>k}(n) = sum_{m=k+1}^inf E_ref(n) Q(n)^m c_m(n) with independent stationary GP c_m ~ GP(0, cbar^2 k):
    #   Cov(delta E(n1), delta E(n2)) = cbar^2 * k(u1, u2) * sum_{m=k+1}^inf f_m(n1) f_m(n2)
    # where f_m(n) = E_ref(n) Q(n)^m.
    # For stationary RBF k(u1, u2) = exp(-(u1-u2)^2 / (2 ell^2)), at u1 = u2 = u:
    #   k = 1, dk/du1 = 0, dk/du2 = 0, d^2 k / (du1 du2) = 1 / ell^2.
    # Therefore at n1 = n2 = n:
    #   Var(delta E(n)) = cbar^2 * sum_{m=k+1}^inf f_m(n)^2
    #   Var(d(delta E)/dn) = cbar^2 * sum_{m=k+1}^inf [ (f_m'(n))^2 + (f_m(n) * du/dn / ell)^2 ]
    # Because f_m(n) = E_ref(n) Q(n)^m with E_ref ~ n^{2/3} and Q ~ n^{1/3}, f_m ~ n^{(2+m)/3},
    # we evaluate f_m'(n) exactly via f_m'(n) = f_m(n) * (d ln E_ref / dn + m d ln Q / dn)!
    n_ev = np.asarray(n_eval, dtype=float)
    q_ev = kf_mev_fn(n_ev) / lambda_b
    eref_ev = e_ref_fn(n_ev)
    du_dn_ev = du_dn_fn(n_ev)
    # Numerical log derivatives (exact to <1e-10 for smooth E_ref, kf_mev)
    eps_h = 1e-6 * n_ev
    dln_eref = (np.log(e_ref_fn(n_ev + eps_h)) - np.log(e_ref_fn(n_ev - eps_h))) / (2.0 * eps_h)
    dln_q = (np.log(kf_mev_fn(n_ev + eps_h)) - np.log(kf_mev_fn(n_ev - eps_h))) / (2.0 * eps_h)

    d2k_factor = {"rbf": 1.0, "matern52": 5.0 / 3.0, "matern32": 3.0}[kernel]

    def trunc_bands(k_max, cbar2_use):
        # Exact closed-form geometric series for r = Q^2 < 1:
        #   S0 = sum_{m=k+1}^inf r^m = r^{k+1} / (1 - r)
        #   S1 = sum_{m=k+1}^inf m r^m = r^{k+1} ((k+1) - k r) / (1 - r)^2
        #   S2 = sum_{m=k+1}^inf m^2 r^m = r^{k+1} ((k+1)^2 - (2k^2 + 2k - 1) r + k^2 r^2) / (1 - r)^3
        r = q_ev**2
        valid = r < 1.0 - 1e-12
        r_safe = np.where(valid, r, 0.5)
        rk1 = r_safe ** (k_max + 1)
        omr = 1.0 - r_safe
        S0 = rk1 / omr
        S1 = rk1 * ((k_max + 1) - k_max * r_safe) / (omr**2)
        S2 = rk1 * ((k_max + 1) ** 2 - (2 * k_max**2 + 2 * k_max - 1) * r_safe + (k_max**2) * (r_safe**2)) / (omr**3)
        var_e = np.where(valid, (eref_ev**2) * S0, np.inf)
        var_dedn = np.where(
            valid,
            (eref_ev**2) * (
                (dln_eref**2 + d2k_factor * (du_dn_ev / ell) ** 2) * S0
                + 2.0 * dln_eref * dln_q * S1
                + (dln_q**2) * S2
            ),
            np.inf,
        )
        sig_e = np.sqrt(np.maximum(cbar2_use * var_e, 0.0))
        sig_p = (n_ev**2) * np.sqrt(np.maximum(cbar2_use * var_dedn, 0.0))
        return sig_e, sig_p

    sig_e_n2lo, sig_p_n2lo = trunc_bands(3, cbar2_train)
    sig_e_n3lo, sig_p_n3lo = trunc_bands(4, cbar2_all)

    return {
        "lambda_b": float(lambda_b),
        "kernel": kernel,
        "jitter": float(jitter),
        "ell": float(ell),
        "cbar_train": math.sqrt(cbar2_train),
        "cbar_all": math.sqrt(cbar2_all),
        "d2_md": float(d2_md),
        "d2_md_per_dof": float(d2_md_per_dof),
        "p_val_md": float(p_val_md),
        "d_pc_max_abs": float(np.max(np.abs(d_pc_pivoted))),
        "d_pc_by_n": d_pc_by_n,
        "d_pc_pivoted": d_pc_pivoted,
        "pivot_n_order": n_pts[perm],
        "eigvals_R": eigvals_R,
        "eig_mode_contrib_d2": eig_mode_contrib_d2,
        "sig_E_N2LO": sig_e_n2lo,
        "sig_P_N2LO": sig_p_n2lo,
        "sig_E_N3LO": sig_e_n3lo,
        "sig_P_N3LO": sig_p_n3lo,
    }


# ---------------------------------------------------------------------------
# First-Principles Regulated N2LO-Topology Chiral 3N Hartree-Fock Integrator
# ---------------------------------------------------------------------------
def hf_3n_kernels(k0, k1, k2, channel="nnp"):
    """
    Exact closed-form spin-isospin traces Tr_sigma <t0 t1 t2 | A_123 V_3N^{N2LO} | t0 t1 t2>
    for charge state channel='nnn' (t=(1,1,1), |T_z|=3/2, pure T=3/2) or channel='nnp'
    (t=(1,1,0), |T_z|=1/2, mixing T=1/2 and T=3/2), with k0, k1, k2 in MeV (shape (..., 3)).
    Verified to <1e-15 against exact 64x64 Pauli traces.
    """
    q01 = k1 - k0
    q12 = k2 - k1
    q20 = k0 - k2
    d01 = np.sum(q01 * q01, axis=-1)
    d12 = np.sum(q12 * q12, axis=-1)
    d20 = np.sum(q20 * q20, axis=-1)
    D01 = d01 + MPI**2
    D12 = d12 + MPI**2
    D20 = d20 + MPI**2
    dot_01_12 = np.sum(q01 * q12, axis=-1)
    dot_12_20 = np.sum(q12 * q20, axis=-1)
    dot_20_01 = np.sum(q20 * q01, axis=-1)
    cross2 = d01 * d12 - dot_01_12**2

    pref_2pi = (GA / (2.0 * FPI)) ** 2 / (FPI**2)
    pref_1pi = -(GA / (8.0 * FPI**4 * LCHI))
    pref_ct = 1.0 / (2.0 * FPI**4 * LCHI)

    if channel == "nnn":
        c1 = pref_2pi * (-4.0 * MPI**2) * 4.0 * (
            d01 / D01**2 + d12 / D12**2 + d20 / D20**2
            + dot_01_12 / (D01 * D12) + dot_12_20 / (D12 * D20) + dot_20_01 / (D20 * D01)
        )
        c3 = pref_2pi * 8.0 * (
            -(d01**2 / D01**2 + d12**2 / D12**2 + d20**2 / D20**2)
            + (dot_01_12**2 / (D01 * D12) + dot_12_20**2 / (D12 * D20) + dot_20_01**2 / (D20 * D01))
        )
        z = np.zeros_like(d01)
        return {"c1": c1, "c3": c3, "c4": z, "cD": z, "cE": z}
    c1 = pref_2pi * (-4.0 * MPI**2) * (
        4.0 * d01 / D01**2 + 8.0 * d20 / D20**2 + 8.0 * d12 / D12**2 + 8.0 * dot_12_20 / (D12 * D20)
    )
    c3 = pref_2pi * (
        -2.0 * (4.0 * d01**2 / D01**2 + 8.0 * d20**2 / D20**2 + 8.0 * d12**2 / D12**2)
        + 16.0 * dot_12_20**2 / (D12 * D20)
    )
    c4 = pref_2pi * (-8.0) * cross2 * (1.0 / (D01 * D12) + 1.0 / (D20 * D01) + 1.0 / (D12 * D20))
    cD = pref_1pi * (-8.0) * (d01 / D01 + d12 / D12 + d20 / D20)
    cE = pref_ct * (-24.0) * np.ones_like(d01)
    return {"c1": c1, "c3": c3, "c4": c4, "cD": cD, "cE": cE}


def _a_loop_mev(q):
    """Chiral 1-loop function A(q) = arctan(q / (2 m_pi)) / (2 q) [MeV^-1], q in MeV."""
    q = np.asarray(q, dtype=float)
    out = np.empty_like(q)
    small = q < 0.05
    qs = q[small]
    out[small] = 1.0 / (4.0 * MPI) - (qs**2) / (48.0 * MPI**3) + (qs**4) / (320.0 * MPI**5)
    ql = q[~small]
    out[~small] = np.arctan(ql / (2.0 * MPI)) / (2.0 * ql)
    return out


def _f_2pi1pi_mev(q):
    """BEKM (PRC 77, 064004 (2008)) Eqs. (2.17)-(2.20) scalar structure functions F_1..F_8(q) in MeV units."""
    q = np.asarray(q, dtype=float)
    q2 = q * q
    A = _a_loop_mev(q)
    small = q < 0.2
    t1 = np.empty_like(q)
    t2 = np.empty_like(q)
    qs2 = q2[small]
    t1[small] = -1.0 / (12.0 * MPI) + qs2 / (240.0 * MPI**3) - (qs2**2) / (2240.0 * MPI**5)
    t2[small] = 1.0 / (3.0 * MPI) - qs2 / (40.0 * MPI**3) + (qs2**2) / (448.0 * MPI**5)
    ql2 = q2[~small]
    Al = A[~small]
    t1[~small] = (2.0 * MPI - (8.0 * MPI**2 + ql2) * Al) / ql2
    t2[~small] = (MPI + (ql2 - 4.0 * MPI**2) * Al) / ql2
    c6 = (GA**6) / (256.0 * PI * FPI**6)
    c4 = (GA**4) / (256.0 * PI * FPI**6)
    F1 = -c6 * (MPI / (4.0 * MPI**2 + q2) + t1) + c4 * t2
    F2 = 2.0 * c4 * (MPI + (q2 + 2.0 * MPI**2) * A)
    F3 = -c6 * (3.0 * MPI + (8.0 * MPI**2 + 3.0 * q2) * A) + c4 * (MPI + (q2 + 4.0 * MPI**2) * A)
    F4 = -2.0 * c6 * A
    F5 = -q2 * F4
    F6 = 4.0 * c4 * (MPI + (q2 + 2.0 * MPI**2) * A)
    F7 = 2.0 * c4 * (MPI + (q2 + 2.0 * MPI**2) * A)
    F8 = -0.5 * c4 * (MPI + (q2 + 4.0 * MPI**2) * A)
    return F1, F2, F3, F4, F5, F6, F7, F8


def _g1_g2_2pi_n3lo_mev(q1, q3):
    """BEKM (PRC 77, 064004 (2008)) Eq. (2.14) subleading N3LO 2pi Graph (20) scalar kernels (g1, g2) in MeV units."""
    q2 = -(q1 + q3)
    q1sq = np.sum(q1 * q1, axis=-1)
    q3sq = np.sum(q3 * q3, axis=-1)
    q13 = np.sum(q1 * q3, axis=-1)
    Aq2 = _a_loop_mev(np.sqrt(np.sum(q2 * q2, axis=-1)))
    pref = (GA**4) / (256.0 * PI * FPI**6) / ((q1sq + MPI**2) * (q3sq + MPI**2))
    g1 = pref * (
        MPI * (MPI**2 + 3.0 * q1sq + 3.0 * q3sq + 4.0 * q13)
        + (2.0 * MPI**2 + q1sq + q3sq + 2.0 * q13) * (3.0 * MPI**2 + 3.0 * q1sq + 3.0 * q3sq + 4.0 * q13) * Aq2
    )
    g2 = pref * (MPI + (4.0 * MPI**2 + q1sq + q3sq + 2.0 * q13) * Aq2)
    return g1, g2


def hf_3n_n3lo_sub_kernels(k0, k1, k2, channel="nnp"):
    """
    Exact closed-form spin-isospin traces Tr_sigma <t0 t1 t2 | A_123 sum_{i!=j!=k} V_3N^{(4)} | t0 t1 t2>
    (WITHOUT 1/3! factor, matching hf_3n_kernels convention; k0,k1,k2 in MeV) for:
      - 'v2pi_g20': subleading N3LO 2pi-exchange Graph (20) [BEKM Eq. (2.14)]
      - 'v2pi1pi' : subleading N3LO 2pi-1pi-exchange [BEKM Eqs. (2.16)-(2.20)]
    Symmetrized in k0 <-> k1 for channel='nnp' (and cyclic in k0,k1,k2 for 'nnn').
    Verified to <1e-14 against exact 64x64 Pauli traces and Krueger et al. (PRC 88, 025802 (2013)).
    """
    d01 = k0 - k1
    d02 = k0 - k2
    d12 = k1 - k2
    s01 = np.sum(d01 * d01, axis=-1)
    s02 = np.sum(d02 * d02, axis=-1)
    s12 = np.sum(d12 * d12, axis=-1)
    K01 = s01 + MPI**2
    K02 = s02 + MPI**2
    K12 = s12 + MPI**2
    d01_02 = np.sum(d01 * d02, axis=-1)
    d01_12 = np.sum(d01 * d12, axis=-1)
    d02_12 = np.sum(d02 * d12, axis=-1)
    d10_12 = -d01_12
    csq = s01 * s02 - d01_02**2

    # Subleading N3LO 2pi Graph (20)
    g1_01_2b, _ = _g1_g2_2pi_n3lo_mev(-d01, d01)
    g1_02_2b, _ = _g1_g2_2pi_n3lo_mev(-d02, d02)
    g1_12_2b, _ = _g1_g2_2pi_n3lo_mev(-d12, d12)
    g1_a, g2_a = _g1_g2_2pi_n3lo_mev(-d01, d02)
    g1_b, g2_b = _g1_g2_2pi_n3lo_mev(d01, d12)
    g1_c, g2_c = _g1_g2_2pi_n3lo_mev(d02, -d12)
    if channel == "nnn":
        v2pi_g20 = 8.0 * (
            s01 * g1_01_2b + s02 * g1_02_2b + s12 * g1_12_2b
            - d01_02 * g1_a + d01_12 * g1_b - d02_12 * g1_c
        )
    else:
        v2pi_g20 = (
            8.0 * s01 * g1_01_2b
            + 16.0 * (s02 * g1_02_2b + s12 * g1_12_2b)
            - 16.0 * d02_12 * g1_c
            + 16.0 * csq * (g2_a + g2_b + g2_c)
        )

    # Subleading N3LO 2pi-1pi
    F0 = [float(x[0]) for x in _f_2pi1pi_mev(np.array([0.0]))]
    F01 = _f_2pi1pi_mev(np.sqrt(s01))
    F02 = _f_2pi1pi_mev(np.sqrt(s02))
    F12 = _f_2pi1pi_mev(np.sqrt(s12))
    if channel == "nnn":
        # Symmetrized average over all 6 permutations of (k0, k1, k2) -> exact per triplet
        def _nnn_one(F_a, dot_ab, s_b, K_b, s_c, K_c):
            return 24.0 * (
                (F_a[0] + F_a[3]) * (dot_ab**2) / K_b
                - (F_a[1] + F_a[5]) * dot_ab / K_b
                + (F_a[2] + F_a[4] + F_a[6]) * s_b / K_b
                - (F0[2] + F0[6]) * s_c / K_c
            )
        v2pi1pi = (
            _nnn_one(F01, d01_02, s02, K02, s12, K12)
            + _nnn_one(F01, d10_12, s12, K12, s02, K02)
            + _nnn_one(F02, d01_02, s01, K01, s12, K12)
            + _nnn_one(F02, d02_12, s12, K12, s01, K01)
            + _nnn_one(F12, d10_12, s01, K01, s02, K02)
            + _nnn_one(F12, d02_12, s02, K02, s01, K01)
        ) / 6.0
    else:
        t1 = 8.0 * (F02[0] * (d02_12**2) / K12 + F12[0] * (d02_12**2) / K02)
        t2 = -8.0 * (F02[1] * d02_12 / K12 + F12[1] * d02_12 / K02)
        t3 = 8.0 * (F0[2] * s01 / K01 + F02[2] * s12 / K12 + F12[2] * s02 / K02)
        t45 = 8.0 * F01[3] * ((d01_02**2 - s01 * s02) / K02 + (d10_12**2 - s01 * s12) / K12)
        t6 = -8.0 * F01[5] * (d01_02 / K02 + d10_12 / K12)
        t7 = -8.0 * F0[6] * s01 / K01 - 16.0 * F0[6] * (s02 / K02 + s12 / K12) + 8.0 * F01[6] * (s02 / K02 + s12 / K12)
        t8 = 16.0 * (
            F01[7] * (d01_02 / K02 + d10_12 / K12)
            + (F02[7] * d01_02 + F12[7] * d10_12) / K01
            + F02[7] * d02_12 / K12
            + F12[7] * d02_12 / K02
        )
        v2pi1pi = t1 + t2 + t3 + t45 + t6 + t7 + t8
    return {"v2pi_g20": v2pi_g20, "v2pi1pi": v2pi1pi}


def hf_3n_n3lo_sub_at_nx(n, x, lam_mev, sobol_vecs):
    """Evaluate regulated HF energy per nucleon for subleading N3LO 2pi Graph (20) and 2pi-1pi,
    returning both charge compositions (nnn+ppp, nnp+npp) and exact total-isospin components
    (T=3/2, T=1/2 via explicit projectors P_{T=3/2}, P_{T=1/2})."""
    kfn = np.cbrt(3.0 * PI**2 * max(n * (1.0 - x), 0.0)) * HBARC
    kfp = np.cbrt(3.0 * PI**2 * max(n * x, 0.0)) * HBARC
    r0, r1, r2, u0, u1, u2 = sobol_vecs

    def _eval_ch(kf0, kf1, kf2, ch):
        if kf0 <= 0.0 or kf1 <= 0.0 or kf2 <= 0.0:
            return {"v2pi_g20": 0.0, "v2pi1pi": 0.0}
        k0 = (kf0 * r0)[:, None] * u0
        k1 = (kf1 * r1)[:, None] * u1
        k2 = (kf2 * r2)[:, None] * u2
        q01 = k1 - k0
        q12 = k2 - k1
        q20 = k0 - k2
        pq2 = (np.sum(q01 * q01, axis=-1) + np.sum(q12 * q12, axis=-1) + np.sum(q20 * q20, axis=-1)) / 6.0
        freg = np.ones_like(pq2) if lam_mev is None else np.exp(-2.0 * ((pq2 / (lam_mev**2)) ** 4))
        ker = hf_3n_n3lo_sub_kernels(k0, k1, k2, channel=ch)
        vol = ((kf0 * kf1 * kf2) ** 3) / ((6.0 * PI**2) ** 3) / (HBARC**3)
        return {k: float(vol * np.mean(freg * arr)) for k, arr in ker.items()}

    I_nnn = _eval_ch(kfn, kfn, kfn, "nnn")
    I_ppp = _eval_ch(kfp, kfp, kfp, "nnn")
    I_nnp = _eval_ch(kfn, kfn, kfp, "nnp")
    I_npp = _eval_ch(kfp, kfp, kfn, "nnp")
    # Exact P_{T=3/2} projection of nnp/npp: 3 * I_{nnp}^{(T=3/2)} = I_{nnn-ker}(kfn, kfn, kfp)
    if abs(x - 0.5) < 1e-12:
        I_nnp_32 = I_nnn
        I_npp_32 = I_ppp
    else:
        I_nnp_32 = _eval_ch(kfn, kfn, kfp, "nnn")
        I_npp_32 = _eval_ch(kfp, kfp, kfn, "nnn")
    ch_like = {k: (I_nnn[k] + I_ppp[k]) / (6.0 * n) for k in I_nnn}
    ch_mix = {k: (3.0 * I_nnp[k] + 3.0 * I_npp[k]) / (6.0 * n) for k in I_nnp}
    iso_T32 = {k: (I_nnn[k] + I_ppp[k] + I_nnp_32[k] + I_npp_32[k]) / (6.0 * n) for k in I_nnn}
    iso_T12 = {k: (3.0 * I_nnp[k] + 3.0 * I_npp[k] - I_nnp_32[k] - I_npp_32[k]) / (6.0 * n) for k in I_nnp}
    return ch_like, ch_mix, iso_T32, iso_T12


def _make_tri_quad(n_gl=7):
    """2D Gauss-Legendre rule on Feynman-parameter simplex u>=0, v>=0, u+v<=1."""
    xg, wg = leggauss(n_gl)
    s_1d = 0.5 * (xg + 1.0)
    ws_1d = 0.5 * wg
    S_g, T_g = np.meshgrid(s_1d, s_1d, indexing="ij")
    U = S_g.ravel()
    V = ((1.0 - S_g) * T_g).ravel()
    W = 1.0 - U - V
    WT = ((1.0 - S_g) * ws_1d[:, None] * ws_1d[None, :]).ravel()
    return U, V, W, WT


def _ring_amplitudes_mev(q1, q3, quad):
    """
    Exact d=3 dimensional-regularization Feynman-parameter loop amplitudes for BEKM
    (PRC 77, 064004 (2008)) pion-ring diagrams (1-2) and (5) in MeV units (scalar-reduced,
    zero (-1+z^2) singularities). Returns (A5_sc, A5_sp, A12_sp_tau, A12_sc_tau, A12_sp_1) in MeV^-5.
    """
    U, V, W, WT = quad
    q1sq = np.sum(q1 * q1, axis=-1)[:, None]
    q3sq = np.sum(q3 * q3, axis=-1)[:, None]
    q13 = np.sum(q1 * q3, axis=-1)[:, None]
    u = U[None, :]
    v = V[None, :]
    w = W[None, :]
    D = MPI**2 + u * (1.0 - u) * q3sq + w * (1.0 - w) * q1sq + 2.0 * u * w * q13

    def ddot(c1, c3, d1, d3):
        return (c1 * d1) * q1sq + (c3 * d3) * q3sq + (c1 * d3 + c3 * d1) * q13

    a11 = ddot(-w, u - 1.0, -w, u - 1.0)
    a22 = ddot(-w, u, -w, u)
    a12 = ddot(-w, u - 1.0, -w, u)
    a13 = ddot(-w, u - 1.0, 1.0 - w, u)
    a23 = ddot(-w, u, 1.0 - w, u)
    u12_23 = ddot(-2.0 * w, 2.0 * u - 1.0, 1.0 - 2.0 * w, 2.0 * u)
    u22_13 = ddot(-2.0 * w, 2.0 * u, 1.0 - 2.0 * w, 2.0 * u - 1.0)
    u12_13 = ddot(-2.0 * w, 2.0 * u - 1.0, 1.0 - 2.0 * w, 2.0 * u - 1.0)
    u13_23 = ddot(1.0 - 2.0 * w, 2.0 * u - 1.0, 1.0 - 2.0 * w, 2.0 * u)
    u11_23 = ddot(-2.0 * w, 2.0 * u - 2.0, 1.0 - 2.0 * w, 2.0 * u)
    u23_23 = ddot(1.0 - 2.0 * w, 2.0 * u, 1.0 - 2.0 * w, 2.0 * u)
    u13_13 = ddot(1.0 - 2.0 * w, 2.0 * u - 1.0, 1.0 - 2.0 * w, 2.0 * u - 1.0)

    sqD = np.sqrt(D)
    inv_sq = 1.0 / sqD
    inv_D = 1.0 / D
    c1_4 = inv_sq / (32.0 * PI)
    c0_4 = c1_4 * inv_D
    c2_4 = -sqD / (32.0 * PI)
    m4_1223 = 15.0 * c2_4 + c1_4 * (3.0 * (a12 + a23) + u12_23) + c0_4 * (a12 * a23)
    m4_2213 = 15.0 * c2_4 + c1_4 * (3.0 * (a22 + a13) + u22_13) + c0_4 * (a22 * a13)
    wt5 = 2.0 * WT[None, :] * ((GA**4) / (32.0 * FPI**6))
    A5_sc = np.sum(wt5 * (2.0 * m4_1223), axis=1)
    A5_sp = np.sum(wt5 * (-2.0 * (m4_1223 - m4_2213)), axis=1)

    c2_6 = inv_sq / (192.0 * PI)
    c1_6 = c2_6 * inv_D
    c0_6 = 3.0 * c1_6 * inv_D
    c3_6 = -sqD / (192.0 * PI)

    def m6(s1, s2, s3, u12, u23, u31):
        return (
            105.0 * c3_6
            + c2_6 * (15.0 * (s1 + s2 + s3) + 5.0 * (u12 + u23 + u31))
            + c1_6 * (3.0 * (s1 * s2 + s2 * s3 + s3 * s1) + s1 * u23 + s2 * u31 + s3 * u12)
            + c0_6 * (s1 * s2 * s3)
        )

    m6_121323 = m6(a12, a13, a23, u12_13, u13_23, u12_23)
    m6_112323 = m6(a11, a23, a23, u11_23, u23_23, u11_23)
    m6_221313 = m6(a22, a13, a13, u22_13, u13_13, u22_13)
    wt12 = 6.0 * (v * WT[None, :]) * ((GA**6) / (64.0 * FPI**6))
    A12_sp_tau = np.sum(wt12 * (-8.0 * (m6_112323 - m6_121323)), axis=1)
    A12_sc_tau = np.sum(wt12 * (-4.0 * m6_121323), axis=1)
    A12_sp_1 = np.sum(wt12 * (6.0 * (m6_121323 - m6_221313)), axis=1)
    return A5_sc, A5_sp, A12_sp_tau, A12_sc_tau, A12_sp_1


def _build_ring_trace_groups():
    """Exact 64x64 Pauli spin-isospin trace weights for pion-ring HF, orbit-reduced under channel symmetry."""
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    SIG = [sx, sy, sz]
    P_N = np.diag([0.0, 1.0]).astype(complex)
    P_P = np.diag([1.0, 0.0]).astype(complex)
    kron3 = lambda a, b, c: np.kron(np.kron(a, b), c)

    def dot3(i, j):
        out = np.zeros((8, 8), dtype=complex)
        for t in SIG:
            m = [I2, I2, I2]
            m[i] = t
            m[j] = t
            out += kron3(*m)
        return out

    def pmat8(p):
        P = np.zeros((8, 8), dtype=complex)
        for idx in range(8):
            b = [(idx >> 2) & 1, (idx >> 1) & 1, idx & 1]
            P[(b[p[0]] << 2) | (b[p[1]] << 1) | b[p[2]], idx] = 1.0
        return P

    I8 = np.eye(8, dtype=complex)
    OPS = [
        np.kron(I8, dot3(0, 1)),
        np.kron(dot3(0, 2) / 3.0, dot3(0, 1)),
        np.kron(dot3(1, 2) / 3.0, dot3(0, 1)),
        np.kron(I8, dot3(0, 2)),
        np.kron(dot3(0, 2) / 3.0, I8),
    ]
    PERMS = [((0, 1, 2), 1.0), ((1, 0, 2), -1.0), ((0, 2, 1), -1.0), ((2, 1, 0), -1.0), ((1, 2, 0), 1.0), ((2, 0, 1), 1.0)]
    ABCS = list(permutations([0, 1, 2]))

    def canon(pa, a, pc, c, syms):
        cands = []
        for sp in syms:
            for fl in (False, True):
                p1, a1 = (a, pa) if fl else (pa, a)
                p3, c3 = (c, pc) if fl else (pc, c)
                n1 = (0, 0) if p1 == a1 else (sp[p1], sp[a1])
                n3 = (0, 0) if p3 == c3 else (sp[p3], sp[c3])
                cands.append((n1[0], n1[1], n3[0], n3[1]))
        return min(cands)

    def _grp(iso, syms):
        g = {}
        for oi, Op in enumerate(OPS):
            for pp, sgn in PERMS:
                P64 = np.kron(pmat8(pp), pmat8(pp))
                for abc in ABCS:
                    U64 = np.kron(pmat8(abc), pmat8(abc))
                    w = sgn * np.trace(P64.T @ (U64.T @ Op @ U64) @ np.kron(I8, iso)).real
                    if abs(w) < 1e-12:
                        continue
                    ck = canon(pp[abc[0]], abc[0], pp[abc[2]], abc[2], syms)
                    g.setdefault(ck, np.zeros(5))[oi] += w
        return {k: v for k, v in g.items() if np.any(np.abs(v) > 1e-12)}

    P32_iso = 0.5 * I8 + (dot3(0, 1) + dot3(1, 2) + dot3(2, 0)) / 6.0
    P12_iso = I8 - P32_iso
    G_nnn = _grp(kron3(P_N, P_N, P_N), ABCS)
    G_nnp = _grp(kron3(P_N, P_N, P_P), [(0, 1, 2), (1, 0, 2)])
    G_nnp_T32 = _grp(P32_iso @ kron3(P_N, P_N, P_P), [(0, 1, 2), (1, 0, 2)])
    G_nnp_T12 = _grp(P12_iso @ kron3(P_N, P_N, P_P), [(0, 1, 2), (1, 0, 2)])
    all_k = set(G_nnp) | set(G_nnp_T32) | set(G_nnp_T12)
    assert max(np.max(np.abs(G_nnp.get(k, 0.0) - (G_nnp_T32.get(k, 0.0) + G_nnp_T12.get(k, 0.0)))) for k in all_k) < 1e-13
    return G_nnn, G_nnp, G_nnp_T32, G_nnp_T12


def hf_3n_ring_at_nx(n, x, lam_mev, sobol_vecs, quad, ring_groups):
    """Evaluate exact regulated pion-ring N3LO 3N HF energy per nucleon at (n, x),
    returning (e_tot, e_charge_nnn_ppp, e_charge_nnp_npp, e_T32, e_T12)."""
    G_nnn, G_nnp, G_nnp_T32, G_nnp_T12 = ring_groups
    kfn = np.cbrt(3.0 * PI**2 * max(n * (1.0 - x), 0.0)) * HBARC
    kfp = np.cbrt(3.0 * PI**2 * max(n * x, 0.0)) * HBARC
    r0, r1, r2, u0, u1, u2 = sobol_vecs

    def _eval_ch(kf0, kf1, kf2, G):
        if kf0 <= 0.0 or kf1 <= 0.0 or kf2 <= 0.0:
            return 0.0
        ks = [(kf0 * r0)[:, None] * u0, (kf1 * r1)[:, None] * u1, (kf2 * r2)[:, None] * u2]
        d01 = ks[0] - ks[1]
        d02 = ks[0] - ks[2]
        d12 = ks[1] - ks[2]
        pq2 = (np.sum(d01 * d01, axis=-1) + np.sum(d02 * d02, axis=-1) + np.sum(d12 * d12, axis=-1)) / 6.0
        freg = np.ones_like(pq2) if lam_mev is None else np.exp(-2.0 * ((pq2 / (lam_mev**2)) ** 4))
        tot = np.zeros_like(pq2)
        for (pa, a, pc, c), w5 in G.items():
            if pa == a and pc == c:
                amps = _ring_amplitudes_mev(np.zeros((1, 3)), np.zeros((1, 3)), quad)
                tot += sum(w5[oi] * float(amps[oi][0]) for oi in range(5))
            else:
                q1 = np.zeros_like(ks[0]) if pa == a else (ks[pa] - ks[a])
                q3 = np.zeros_like(ks[0]) if pc == c else (ks[pc] - ks[c])
                amps = _ring_amplitudes_mev(q1, q3, quad)
                for oi in range(5):
                    if abs(w5[oi]) > 1e-12:
                        tot += w5[oi] * amps[oi]
        vol = ((kf0 * kf1 * kf2) ** 3) / ((6.0 * PI**2) ** 3) / (HBARC**3)
        return float(vol * np.mean(freg * tot))

    I_nnn = _eval_ch(kfn, kfn, kfn, G_nnn)
    I_ppp = _eval_ch(kfp, kfp, kfp, G_nnn)
    I_nnp = _eval_ch(kfn, kfn, kfp, G_nnp)
    I_npp = _eval_ch(kfp, kfp, kfn, G_nnp)
    if x <= 1e-12:
        I_nnp_32 = I_npp_32 = I_nnp_12 = I_npp_12 = 0.0
    elif abs(x - 0.5) < 1e-12:
        I_nnp_32 = I_nnn / 3.0
        I_npp_32 = I_ppp / 3.0
        I_nnp_12 = I_nnp - I_nnp_32
        I_npp_12 = I_npp - I_npp_32
    else:
        I_nnp_32 = _eval_ch(kfn, kfn, kfp, G_nnp_T32)
        I_npp_32 = _eval_ch(kfp, kfp, kfn, G_nnp_T32)
        I_nnp_12 = _eval_ch(kfn, kfn, kfp, G_nnp_T12)
        I_npp_12 = _eval_ch(kfp, kfp, kfn, G_nnp_T12)
    e_like = (I_nnn + I_ppp) / (6.0 * n)
    e_mix = (3.0 * I_nnp + 3.0 * I_npp) / (6.0 * n)
    e_T32 = (I_nnn + I_ppp + 3.0 * I_nnp_32 + 3.0 * I_npp_32) / (6.0 * n)
    e_T12 = (3.0 * I_nnp_12 + 3.0 * I_npp_12) / (6.0 * n)
    e_tot = e_like + e_mix
    assert abs((e_T32 + e_T12) - e_tot) < 1e-11
    return e_tot, e_like, e_mix, e_T32, e_T12


# ---------------------------------------------------------------------------
# Exact Subleading N3LO Short-Range (2pi-cont) & Relativistic (1/M) 3N HF
# (Bernard, Epelbaum, Krebs, Meissner, Phys. Rev. C 84, 054001 (2011))
# ---------------------------------------------------------------------------
def _build_2picont_trace_weights():
    """Exact 64x64 Pauli spin-isospin trace weights for V_{2pi-cont}^{(4)} (BEKM II Eqs. 3.1, 3.5),
    with explicit orthogonal total-isospin projectors P_{T=3/2}, P_{T=1/2}."""
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    I8 = np.eye(8, dtype=complex)
    kron3 = lambda a, b, c: np.kron(np.kron(a, b), c)
    S = [
        [kron3(sx, I2, I2), kron3(sy, I2, I2), kron3(sz, I2, I2)],
        [kron3(I2, sx, I2), kron3(I2, sy, I2), kron3(I2, sz, I2)],
        [kron3(I2, I2, sx), kron3(I2, I2, sy), kron3(I2, I2, sz)],
    ]
    T = S
    tt = [[sum(T[i][a] @ T[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
    P_N = np.diag([0.0, 1.0]).astype(complex)
    P_P = np.diag([1.0, 0.0]).astype(complex)
    P32_iso = 0.5 * I8 + (tt[0][1] + tt[1][2] + tt[2][0]) / 6.0
    P12_iso = I8 - P32_iso

    def pmat8(p):
        P = np.zeros((8, 8), dtype=complex)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    tup = (a, b, c)
                    P[4 * a + 2 * b + c, 4 * tup[p[0]] + 2 * tup[p[1]] + tup[p[2]]] = 1.0
        return P

    perms = [
        (p, sgn, pmat8(p))
        for p, sgn in [((0, 1, 2), +1), ((1, 0, 2), -1), ((2, 1, 0), -1), ((0, 2, 1), -1), ((1, 2, 0), +1), ((2, 0, 1), +1)]
    ]
    triples = list(permutations([0, 1, 2]))

    def _agg(iso_proj):
        agg = {}
        for p, sgn, P8 in perms:
            for i, j, k in triples:
                w1 = sgn * np.trace(P8 @ tt[i][j] @ iso_proj).real * (3.0 * np.trace(P8 @ S[j][0] @ S[k][0]).real)
                w2 = sgn * np.trace(P8 @ I8 @ iso_proj).real * (-2.0 * np.trace(P8 @ S[i][0] @ S[j][0]).real)
                if abs(w1) < 1e-12 and abs(w2) < 1e-12:
                    continue
                key = (0, 0) if p[i] == i else (min(p[i], i), max(p[i], i))
                agg.setdefault(key, [0.0, 0.0])
                agg[key][0] += w1
                agg[key][1] += w2
        return {k: (v[0], v[1]) for k, v in agg.items() if abs(v[0]) > 1e-12 or abs(v[1]) > 1e-12}

    W_nnn = _agg(kron3(P_N, P_N, P_N))
    W_nnp = _agg(kron3(P_N, P_N, P_P))
    W_nnp_T32 = _agg(P32_iso @ kron3(P_N, P_N, P_P))
    W_nnp_T12 = _agg(P12_iso @ kron3(P_N, P_N, P_P))
    return W_nnn, W_nnp, W_nnp_T32, W_nnp_T12


def _eval_2picont_kernel(k0, k1, k2, W, cT_fm2):
    cT = cT_fm2 / (HBARC**2)
    ks = [k0, k1, k2]
    tot = np.zeros(k0.shape[:-1], dtype=float)
    for (a, b), (w1, w2) in W.items():
        if a == b:
            s = np.zeros(k0.shape[:-1], dtype=float)
            Aq = np.full(k0.shape[:-1], 1.0 / (4.0 * MPI))
        else:
            d = ks[a] - ks[b]
            s = np.sum(d * d, axis=-1)
            Aq = _a_loop_mev(np.sqrt(s))
        c_ts = cT * (
            (GA**4 / (24.0 * PI * FPI**4)) * (3.0 * MPI - (MPI**3) / (4.0 * MPI**2 + s) + 2.0 * (2.0 * MPI**2 + s) * Aq)
            - (GA**2 / (24.0 * PI * FPI**4)) * (MPI + (2.0 * MPI**2 + s) * Aq)
        )
        c_te = cT * (GA**4 / (48.0 * PI * FPI**4)) * 9.0 * Aq * s
        tot += w1 * c_ts + w2 * c_te
    return tot


def hf_3n_2picont_at_nx(n, x, lam_mev, cT_fm2, sobol_vecs, weights_2c):
    """Evaluate exact regulated subleading N3LO V_{2pi-cont}^{(4)} HF energy per nucleon at (n, x),
    returning (e_tot, e_charge_nnn_ppp, e_charge_nnp_npp, e_T32, e_T12)."""
    W_nnn, W_nnp, W_nnp_T32, W_nnp_T12 = weights_2c
    kfn = np.cbrt(3.0 * PI**2 * max(n * (1.0 - x), 0.0)) * HBARC
    kfp = np.cbrt(3.0 * PI**2 * max(n * x, 0.0)) * HBARC
    r0, r1, r2, u0, u1, u2 = sobol_vecs

    def _ev(kf0, kf1, kf2, W):
        if kf0 <= 0.0 or kf1 <= 0.0 or kf2 <= 0.0:
            return 0.0
        k0 = (kf0 * r0)[:, None] * u0
        k1 = (kf1 * r1)[:, None] * u1
        k2 = (kf2 * r2)[:, None] * u2
        d01, d12, d20 = k1 - k0, k2 - k1, k0 - k2
        pq2 = (np.sum(d01 * d01, axis=-1) + np.sum(d12 * d12, axis=-1) + np.sum(d20 * d20, axis=-1)) / 6.0
        freg = np.ones_like(pq2) if lam_mev is None else np.exp(-2.0 * ((pq2 / (lam_mev**2)) ** 4))
        vol = ((kf0 * kf1 * kf2) ** 3) / ((6.0 * PI**2) ** 3) / (HBARC**3)
        return float(vol * np.mean(freg * _eval_2picont_kernel(k0, k1, k2, W, cT_fm2)))

    I_nnn, I_ppp = _ev(kfn, kfn, kfn, W_nnn), _ev(kfp, kfp, kfp, W_nnn)
    I_nnp, I_npp = _ev(kfn, kfn, kfp, W_nnp), _ev(kfp, kfp, kfn, W_nnp)
    if x <= 1e-12:
        I_nnp_32 = I_npp_32 = I_nnp_12 = I_npp_12 = 0.0
    elif abs(x - 0.5) < 1e-12:
        I_nnp_32 = I_nnn / 3.0
        I_npp_32 = I_ppp / 3.0
        I_nnp_12 = I_nnp - I_nnp_32
        I_npp_12 = I_npp - I_npp_32
    else:
        I_nnp_32 = _ev(kfn, kfn, kfp, W_nnp_T32)
        I_npp_32 = _ev(kfp, kfp, kfn, W_nnp_T32)
        I_nnp_12 = _ev(kfn, kfn, kfp, W_nnp_T12)
        I_npp_12 = _ev(kfp, kfp, kfn, W_nnp_T12)
    e_like = (I_nnn + I_ppp) / (6.0 * n)
    e_mix = (3.0 * I_nnp + 3.0 * I_npp) / (6.0 * n)
    e_T32 = (I_nnn + I_ppp + 3.0 * I_nnp_32 + 3.0 * I_npp_32) / (6.0 * n)
    e_T12 = (3.0 * I_nnp_12 + 3.0 * I_npp_12) / (6.0 * n)
    e_tot = e_like + e_mix
    assert abs((e_T32 + e_T12) - e_tot) < 1e-11
    return e_tot, e_like, e_mix, e_T32, e_T12


def _build_1m_trace_weights():
    """Exact 64x64 Pauli spin-isospin trace weights for relativistic V_{1/M}^{(4)} (BEKM II Eqs. 4.7-4.10),
    with explicit orthogonal total-isospin projectors P_{T=3/2}, P_{T=1/2}."""
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    I8 = np.eye(8, dtype=complex)
    kron3 = lambda a, b, c: np.kron(np.kron(a, b), c)
    S = [
        [kron3(sx, I2, I2), kron3(sy, I2, I2), kron3(sz, I2, I2)],
        [kron3(I2, sx, I2), kron3(I2, sy, I2), kron3(I2, sz, I2)],
        [kron3(I2, I2, sx), kron3(I2, I2, sy), kron3(I2, I2, sz)],
    ]
    T = S
    tt = [[sum(T[i][a] @ T[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
    P_N = np.diag([0.0, 1.0]).astype(complex)
    P_P = np.diag([1.0, 0.0]).astype(complex)
    P32_iso = 0.5 * I8 + (tt[0][1] + tt[1][2] + tt[2][0]) / 6.0
    P12_iso = I8 - P32_iso
    eps3 = np.zeros((3, 3, 3))
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1.0
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1.0

    def pmat8(p):
        P = np.zeros((8, 8), dtype=complex)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    tup = (a, b, c)
                    P[4 * a + 2 * b + c, 4 * tup[p[0]] + 2 * tup[p[1]] + tup[p[2]]] = 1.0
        return P

    perms = [
        (p, sgn, pmat8(p))
        for p, sgn in [((0, 1, 2), +1), ((1, 0, 2), -1), ((2, 1, 0), -1), ((0, 2, 1), -1), ((1, 2, 0), +1), ((2, 0, 1), +1)]
    ]
    triples = list(permutations([0, 1, 2]))

    def _rows(iso_proj):
        rows = []
        for p, sgn, P8 in perms:
            for i, j, k in triples:
                if p[i] == i:
                    continue
                t_ijk = sum(
                    eps3[a, b, c] * (T[i][a] @ T[j][b] @ T[k][c])
                    for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
                )
                tr_tik = sgn * np.trace(P8 @ tt[i][k] @ iso_proj)
                tr_tijk = sgn * np.trace(P8 @ t_ijk @ iso_proj)
                tr_tij = sgn * np.trace(P8 @ tt[i][j] @ iso_proj)
                sp_ik = np.trace(P8 @ S[i][0] @ S[k][0])
                sp_ikj = np.trace(P8 @ (1j * S[i][0] @ S[k][1] @ S[j][2]))
                sp_ij = np.trace(P8 @ S[i][0] @ S[j][0])
                sp_i_jxk = np.trace(P8 @ (1j * S[i][0] @ (S[j][1] @ S[k][2] - S[j][2] @ S[k][1])))
                z0 = 0.0 if p[k] == k else 1.0
                w = (
                    (z0 * tr_tik * sp_ik).real,
                    (z0 * tr_tik * sp_ikj).real,
                    (z0 * tr_tijk * sp_ik).imag,
                    (z0 * tr_tijk * sp_ikj).imag,
                    (z0 * tr_tij * sp_ij).real,
                    (z0 * tr_tij * sp_ik).real,
                    (tr_tij * sp_i_jxk).real,
                )
                if any(abs(v) > 1e-12 for v in w):
                    rows.append((p, i, j, k, w))
        return rows

    return (
        _rows(kron3(P_N, P_N, P_N)),
        _rows(kron3(P_N, P_N, P_P)),
        _rows(P32_iso @ kron3(P_N, P_N, P_P)),
        _rows(P12_iso @ kron3(P_N, P_N, P_P)),
    )


def _eval_1m_kernel(k0, k1, k2, rows, b8, b9, cS_fm2, cT_fm2):
    cS = cS_fm2 / (HBARC**2)
    cT = cT_fm2 / (HBARC**2)
    ks = [k0, k1, k2]
    tot = np.zeros(k0.shape[:-1], dtype=float)
    for p, i, j, k, (w_Asc, w_Acr, w_Bsc_im, w_Bcr_im, w_1sj, w_1sk, w_1cr) in rows:
        q1 = ks[p[i]] - ks[i]
        q3 = ks[p[k]] - ks[k]
        k1v = 0.5 * (ks[i] + ks[p[i]])
        k2v = 0.5 * (ks[j] + ks[p[j]])
        k3v = 0.5 * (ks[k] + ks[p[k]])
        q1sq = np.sum(q1 * q1, axis=-1)
        q3sq = np.sum(q3 * q3, axis=-1)
        q13 = np.sum(q1 * q3, axis=-1)
        D1 = q1sq + MPI**2
        D3 = q3sq + MPI**2
        ret = (1.0 - 2.0 * b8) * np.sum(q1 * k2v, axis=-1) + (1.0 + 2.0 * b8) * np.sum(q1 * k1v, axis=-1)
        if abs(w_Asc) > 1e-12 or abs(w_Acr) > 1e-12 or abs(w_Bsc_im) > 1e-12 or abs(w_Bcr_im) > 1e-12:
            pref2 = (GA**2) / (32.0 * M_AVG * FPI**4 * D1 * D3)
            if abs(w_Asc) > 1e-12:
                tot += pref2 * w_Asc * q13 * (-(GA**2 / D1) * (1.0 - 2.0 * b8) * (q13**2) - (GA**2) * (2.0 * b9 - 1.0) * q1sq)
            if abs(w_Acr) > 1e-12 or abs(w_Bcr_im) > 1e-12:
                q1x3 = np.cross(q1, q3)
                q1x3_sq = np.sum(q1x3 * q1x3, axis=-1)
                if abs(w_Acr) > 1e-12:
                    tot += pref2 * w_Acr * (
                        (GA**2 / D1) * (2.0 * ret) * q1x3_sq
                        - 2.0 * (GA**2) * (2.0 * b9 - 1.0) * np.sum(q1x3 * np.cross(q1, k2v), axis=-1)
                        + 2.0 * (GA**2) * (2.0 * b9 + 1.0) * np.sum(np.cross(q1, k3v) * q1x3, axis=-1)
                    )
                if abs(w_Bcr_im) > 1e-12:
                    tot += pref2 * w_Bcr_im * (-(GA**2 / D1) * (1.0 - 2.0 * b8) * q13 - 1.0) * q1x3_sq
            if abs(w_Bsc_im) > 1e-12:
                b_sc_im = -(GA**2 / D1) * (2.0 * q13 * ret) + 2.0 * np.sum(q3 * (k3v - k2v), axis=-1) + 2.0 * (GA**2) * (2.0 * b9 - 1.0) * np.sum(q1 * k2v, axis=-1)
                d_sc_im = -2.0 * (GA**2) * (2.0 * b9 + 1.0) * q13
                tot += pref2 * (-w_Bsc_im) * (q13 * b_sc_im + np.sum(q1 * k3v, axis=-1) * d_sc_im)
        if abs(w_1sj) > 1e-12 or abs(w_1sk) > 1e-12 or abs(w_1cr) > 1e-12:
            pref1 = (GA**2) / (8.0 * M_AVG * FPI**2 * D1)
            if abs(w_1sj) > 1e-12:
                tot += pref1 * w_1sj * cS * ((1.0 - 2.0 * b8) * q13 * q1sq / D1 + (2.0 * b9 - 1.0) * q13)
            if abs(w_1sk) > 1e-12:
                tot += pref1 * w_1sk * cT * ((1.0 - 2.0 * b8) * q13 * q1sq / D1 + (2.0 * b9 - 1.0) * q13)
            if abs(w_1cr) > 1e-12:
                tot += pref1 * w_1cr * cT * (
                    2.0 * ret * q1sq / D1
                    + 2.0 * (2.0 * b9 - 1.0) * np.sum(q1 * k2v, axis=-1)
                    - 2.0 * (2.0 * b9 + 1.0) * np.sum(k1v * q1, axis=-1)
                )
    return tot


def hf_3n_1m_at_nx(n, x, lam_mev, b8, b9, cS_fm2, cT_fm2, sobol_vecs, weights_1m):
    """Evaluate exact regulated relativistic V_{1/M}^{(4)} 3N HF energy per nucleon at (n, x),
    returning (e_tot, e_charge_nnn_ppp, e_charge_nnp_npp, e_T32, e_T12)."""
    W_nnn, W_nnp, W_nnp_T32, W_nnp_T12 = weights_1m
    kfn = np.cbrt(3.0 * PI**2 * max(n * (1.0 - x), 0.0)) * HBARC
    kfp = np.cbrt(3.0 * PI**2 * max(n * x, 0.0)) * HBARC
    r0, r1, r2, u0, u1, u2 = sobol_vecs

    def _ev(kf0, kf1, kf2, rows):
        if kf0 <= 0.0 or kf1 <= 0.0 or kf2 <= 0.0:
            return 0.0
        k0 = (kf0 * r0)[:, None] * u0
        k1 = (kf1 * r1)[:, None] * u1
        k2 = (kf2 * r2)[:, None] * u2
        d01, d12, d20 = k1 - k0, k2 - k1, k0 - k2
        pq2 = (np.sum(d01 * d01, axis=-1) + np.sum(d12 * d12, axis=-1) + np.sum(d20 * d20, axis=-1)) / 6.0
        freg = np.ones_like(pq2) if lam_mev is None else np.exp(-2.0 * ((pq2 / (lam_mev**2)) ** 4))
        vol = ((kf0 * kf1 * kf2) ** 3) / ((6.0 * PI**2) ** 3) / (HBARC**3)
        return float(vol * np.mean(freg * _eval_1m_kernel(k0, k1, k2, rows, b8, b9, cS_fm2, cT_fm2)))

    I_nnn, I_ppp = _ev(kfn, kfn, kfn, W_nnn), _ev(kfp, kfp, kfp, W_nnn)
    I_nnp, I_npp = _ev(kfn, kfn, kfp, W_nnp), _ev(kfp, kfp, kfn, W_nnp)
    if x <= 1e-12:
        I_nnp_32 = I_npp_32 = I_nnp_12 = I_npp_12 = 0.0
    elif abs(x - 0.5) < 1e-12:
        I_nnp_32 = I_nnn / 3.0
        I_npp_32 = I_ppp / 3.0
        I_nnp_12 = I_nnp - I_nnp_32
        I_npp_12 = I_npp - I_npp_32
    else:
        I_nnp_32 = _ev(kfn, kfn, kfp, W_nnp_T32)
        I_npp_32 = _ev(kfp, kfp, kfn, W_nnp_T32)
        I_nnp_12 = _ev(kfn, kfn, kfp, W_nnp_T12)
        I_npp_12 = _ev(kfp, kfp, kfn, W_nnp_T12)
    e_like = (I_nnn + I_ppp) / (6.0 * n)
    e_mix = (3.0 * I_nnp + 3.0 * I_npp) / (6.0 * n)
    e_T32 = (I_nnn + I_ppp + 3.0 * I_nnp_32 + 3.0 * I_npp_32) / (6.0 * n)
    e_T12 = (3.0 * I_nnp_12 + 3.0 * I_npp_12) / (6.0 * n)
    e_tot = e_like + e_mix
    assert abs((e_T32 + e_T12) - e_tot) < 1e-11
    return e_tot, e_like, e_mix, e_T32, e_T12


# ---------------------------------------------------------------------------
# Exact Zero-Derivative Integral Theorem for Asymmetric Two-Body NN HF
# ---------------------------------------------------------------------------
def nn_hf_asymmetric_theorem(kf_pnm, e_pnm, kf_snm, e_snm, n, x, method="even_spline"):
    """
    Exact closed-form zero-derivative integral identity for the first-order (Hartree-Fock)
    energy per nucleon of any Galilean-invariant, rotationally-invariant, charge-independent
    two-body NN interaction (local or nonlocal in relative momentum) at arbitrary (n, x):
      E_HF^NN(n, x) = (1-x) e_PNM(kFn) + x e_PNM(kFp)
        + [2 / (kFn^3 + kFp^3)] * [ kFn kFp (k_+ e_np(k_+) + k_- e_np(k_-))
                                    - 4 k_+^2 k_-^2 int_{k_-}^{k_+} (e_np(p) / p^2) dp ]
    where e_np(p) = e_SNM(p) - e_PNM(p), k_+ = (kFn+kFp)/2, k_- = |kFn-kFp|/2.
    """
    kfn = np.cbrt(3.0 * PI**2 * max(n * (1.0 - x), 0.0))
    kfp = np.cbrt(3.0 * PI**2 * max(n * x, 0.0))

    def _make_fn(kf, e):
        y = e / (kf**3)
        k0 = float(kf[0])
        cs_hi = CubicSpline(kf, y)
        if method == "even_spline":
            cs = CubicSpline(np.concatenate([-kf[::-1], kf]), np.concatenate([y[::-1], y]))
            return (lambda k: (k**3) * float(cs(k))), k0
        elif method == "even_poly":
            X = np.column_stack([np.ones(5), kf[:5] ** 2, kf[:5] ** 4])
            c = np.linalg.lstsq(X, y[:5], rcond=None)[0]
            return (lambda k: (k**3) * (float(c[0] + c[1] * k**2 + c[2] * k**4) if k < k0 else float(cs_hi(k)))), k0
        elif method == "zero_below_k0":
            return (lambda k: 0.0 if k < k0 else (k**3) * float(cs_hi(k))), k0
        elif method == "double_below_k0":
            y0 = float(y[0])
            return (lambda k: (k**3) * (2.0 * y0 if k < k0 else float(cs_hi(k)))), k0
        raise ValueError(f"Unknown low-k method: {method}")

    fp, k0p = _make_fn(kf_pnm, e_pnm)
    fs, k0s = _make_fn(kf_snm, e_snm)
    if x <= 1e-12:
        return fp(kfn)
    if abs(x - 0.5) < 1e-12:
        return fs(kfn)
    kp = 0.5 * (kfn + kfp)
    km = 0.5 * abs(kfn - kfp)
    e_np = lambda p: fs(p) - fp(p)
    # Split cleanly at all spline knots inside (km, kp) so every subinterval is smooth (zero quadrature warnings)
    all_knots = list(kf_pnm) + list(kf_snm) + [k0p, k0s]
    knots = sorted(set([km, kp] + [float(p) for p in all_knots if km < p < kp]))
    integ = 0.0
    for a, b in zip(knots[:-1], knots[1:]):
        val, _ = quad(lambda p: e_np(p) / (p**2), a, b, epsabs=1e-12, epsrel=1e-12, limit=200)
        integ += val
    t_nn_pp = (1.0 - x) * fp(kfn) + x * fp(kfp)
    t_np = (2.0 / (kfn**3 + kfp**3)) * (kfn * kfp * (kp * e_np(kp) + km * e_np(km)) - 4.0 * (kp**2) * (km**2) * integ)
    return float(t_nn_pp + t_np)


def verify_nn_hf_theorem():
    """Verify exact NN HF integral theorem to <1e-14 on a synthetic 2-channel regulated potential,
    and compute the EMN nonlocal-regulator CIB ^1S_0 contact non-quadratic ratio at 2n0, x=0.1."""
    def v_T1(p):
        return -12.0 * np.exp(-0.6 * p**2) + 5.0 * (p**2) / (p**2 + 0.5) * np.exp(-2.0 * (p / 2.3) ** 8)
    def v_T0(p):
        return -22.0 * np.exp(-0.4 * p**2) + 11.0 * (p**4) / (p**2 + 0.49) * np.exp(-2.0 * (p / 2.3) ** 8)
    def I_dir(k1, k2, vfn):
        kp, km = 0.5 * (k1 + k2), 0.5 * abs(k1 - k2)
        def K(p):
            if p <= km:
                return min(k1, k2) ** 3
            return 0.5 * p**3 - 0.75 * (k1**2 + k2**2) * p + 0.5 * (k1**3 + k2**3) - (3.0 / 32.0) * ((k1**2 - k2**2) ** 2) / p
        v1, _ = quad(lambda p: K(p) * (p**2) * vfn(p), 0.0, km, epsabs=1e-13, epsrel=1e-13) if km > 0 else (0.0, 0.0)
        v2, _ = quad(lambda p: K(p) * (p**2) * vfn(p), km, kp, epsabs=1e-13, epsrel=1e-13)
        return v1 + v2
    e_pnm_ex = lambda k: I_dir(k, k, v_T1) / (k**3)
    e_snm_ex = lambda k: (3.0 * I_dir(k, k, v_T1) + I_dir(k, k, v_T0)) / (2.0 * k**3)
    max_err = 0.0
    for xv in [0.05, 0.10, 0.20, 0.35]:
        kfn = np.cbrt(3.0 * PI**2 * 0.32 * (1.0 - xv))
        kfp = np.cbrt(3.0 * PI**2 * 0.32 * xv)
        ed = (I_dir(kfn, kfn, v_T1) + I_dir(kfp, kfp, v_T1) + I_dir(kfn, kfp, v_T1) + I_dir(kfn, kfp, v_T0)) / (kfn**3 + kfp**3)
        kp, km = 0.5 * (kfn + kfp), 0.5 * abs(kfn - kfp)
        enp = lambda p: e_snm_ex(p) - e_pnm_ex(p)
        integ, _ = quad(lambda p: enp(p) / (p**2), km, kp, epsabs=1e-13, epsrel=1e-13)
        et = (1.0 - xv) * e_pnm_ex(kfn) + xv * e_pnm_ex(kfp) + (2.0 / (kfn**3 + kfp**3)) * (
            kfn * kfp * (kp * enp(kp) + km * enp(km)) - 4.0 * (kp**2) * (km**2) * integ
        )
        max_err = max(max_err, abs(ed - et) / abs(ed))
    # CIB ^1S_0 contact (pure np) non-quadratic ratio at 2n0, x=0.1 for EMN 450 & 500
    cib_ratios = {}
    kfn1 = np.cbrt(3.0 * PI**2 * 0.32 * 0.9)
    kfp1 = np.cbrt(3.0 * PI**2 * 0.32 * 0.1)
    kfs = np.cbrt(3.0 * PI**2 * 0.32 * 0.5)
    for lam_mev in [450, 500]:
        lam_fm = lam_mev / HBARC
        v_cib = lambda p, lf=lam_fm: np.exp(-2.0 * ((p / lf) ** 8))
        e_x01 = I_dir(kfn1, kfp1, v_cib) / (kfn1**3 + kfp1**3)
        e_snm = I_dir(kfs, kfs, v_cib) / (2.0 * kfs**3)
        cib_ratios[str(lam_mev)] = float((e_x01 - e_snm * 0.36) / e_snm)
    return max_err, cib_ratios


def verify_ring_s1_and_wick():
    """Verify Feynman-parameter S_1 against BEKM Appendix A closed form and M_6 Wick contraction via Gauss-Hermite."""
    # 1. S_1(q1, q3) vs BEKM Appendix A (PRC 77, 064004 (2008))
    quad12 = _make_tri_quad(12)
    U, _, W, WT = quad12
    rng = np.random.default_rng(7)
    q1 = rng.normal(0.0, 200.0, size=(1, 3))
    q3 = rng.normal(0.0, 200.0, size=(1, 3))
    A5_sc, _, _, _, _ = _ring_amplitudes_mev(q1, q3, quad12)
    s1_feyn = float(A5_sc[0])
    q1v, q3v = q1[0], q3[0]
    q2v = -(q1v + q3v)
    nq1, nq2, nq3 = float(np.linalg.norm(q1v)), float(np.linalg.norm(q2v)), float(np.linalg.norm(q3v))
    q13 = float(np.dot(q1v, q3v))
    D = MPI**2 + U * (1.0 - U) * (nq3**2) + W * (1.0 - W) * (nq1**2) + 2.0 * U * W * q13
    I4 = float(np.sum(WT / (32.0 * PI * D**1.5)))
    A_fn = lambda qv: float(_a_loop_mev(np.array([qv]))[0])
    s1_bekm = (
        -A_fn(nq1) * (GA**4) * (2.0 * MPI**2 + nq1**2) / (128.0 * PI * FPI**6)
        - A_fn(nq2) * (GA**4) * (4.0 * MPI**2 + nq1**2 + q13 + nq3**2) / (128.0 * PI * FPI**6)
        - A_fn(nq3) * (GA**4) * (2.0 * MPI**2 + nq3**2) / (128.0 * PI * FPI**6)
        + I4 * (GA**4) * (2.0 * MPI**2 + nq1**2) * (2.0 * MPI**2 + nq3**2) / (32.0 * FPI**6)
        - (GA**4) * MPI / (64.0 * PI * FPI**6)
    )
    s1_rel_err = abs(s1_feyn - s1_bekm) / abs(s1_bekm)

    # 2. Exact 3D Gauss-Hermite verification of M_6 Wick contraction
    xh, wh = hermgauss(6)
    g1 = np.sqrt(2.0) * xh
    w1 = wh / np.sqrt(PI)
    Gx, Gy, Gz = np.meshgrid(g1, g1, g1, indexing="ij")
    Wg = (w1[:, None, None] * w1[None, :, None] * w1[None, None, :]).ravel()
    G = np.stack([Gx.ravel(), Gy.ravel(), Gz.ravel()], axis=-1)
    u1, u2, u3 = rng.normal(size=(3, 3))
    s1, s2, s3 = rng.normal(size=3)
    t = 0.7
    g2 = np.sum(G * G, axis=-1)
    ex = float(np.sum(Wg * (t**2 * g2 + t * (G @ u1) + s1) * (t**2 * g2 + t * (G @ u2) + s2) * (t**2 * g2 + t * (G @ u3) + s3)))
    an = float(
        s1 * s2 * s3
        + t**2 * (3.0 * (s1 * s2 + s2 * s3 + s3 * s1) + s1 * np.dot(u2, u3) + s2 * np.dot(u3, u1) + s3 * np.dot(u1, u2))
        + t**4 * (15.0 * (s1 + s2 + s3) + 5.0 * (np.dot(u1, u2) + np.dot(u2, u3) + np.dot(u3, u1)))
        + t**6 * 105.0
    )
    wick_rel_err = abs(ex - an) / abs(ex)
    return s1_rel_err, wick_rel_err


def verify_hf_3n_pauli_traces_64():
    """Verify closed-form hf_3n_kernels against exact 64x64 spin-isospin Pauli matrices."""
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    I8 = np.eye(8, dtype=complex)
    kron3 = lambda A, B, C: np.kron(np.kron(A, B), C)
    S = [
        [kron3(sx, I2, I2), kron3(sy, I2, I2), kron3(sz, I2, I2)],
        [kron3(I2, sx, I2), kron3(I2, sy, I2), kron3(I2, sz, I2)],
        [kron3(I2, I2, sx), kron3(I2, I2, sy), kron3(I2, I2, sz)],
    ]
    T = S
    def perm_mat_8(p):
        M = np.zeros((8, 8), dtype=complex)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    tup = (a, b, c)
                    M[4 * a + 2 * b + c, 4 * tup[p[0]] + 2 * tup[p[1]] + tup[p[2]]] = 1.0
        return M
    perms_ops = [
        (p, sgn, np.kron(perm_mat_8(p), perm_mat_8(p)))
        for p, sgn in [((0, 1, 2), +1), ((1, 0, 2), -1), ((2, 1, 0), -1), ((0, 2, 1), -1), ((1, 2, 0), +1), ((2, 0, 1), +1)]
    ]
    eps3 = np.zeros((3, 3, 3))
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1.0
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1.0
    rng = np.random.default_rng(7)
    kt = rng.normal(0.0, 200.0, size=(3, 3))
    triples = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    pref_2pi = 0.5 * (GA / (2.0 * FPI)) ** 2 / (FPI**2)
    pref_1pi = -(GA / (8.0 * FPI**4 * LCHI))
    pref_ct = 1.0 / (2.0 * FPI**4 * LCHI)

    max_rel_err = 0.0
    for ch, t_tr in [("nnn", (1, 1, 1)), ("nnp", (1, 1, 0))]:
        iso_idx = 4 * t_tr[0] + 2 * t_tr[1] + t_tr[2]
        idxs = [8 * s + iso_idx for s in range(8)]
        ref = {lec: 0.0 for lec in ["c1", "c3", "c4", "cD", "cE"]}
        for p, sgn, P64 in perms_ops:
            q = np.array([kt[p[0]] - kt[0], kt[p[1]] - kt[1], kt[p[2]] - kt[2]])
            sq = [[sum(S[i][a] * q[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
            tt = [[sum(T[i][a] @ T[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
            denom = [float(np.dot(q[i], q[i]) + MPI**2) for i in range(3)]
            Vc1 = np.zeros((64, 64), complex); Vc3 = np.zeros((64, 64), complex); Vc4 = np.zeros((64, 64), complex)
            VcD = np.zeros((64, 64), complex); VcE = np.zeros((64, 64), complex)
            for i, j, k in triples:
                s_ij = sq[i][i] @ sq[j][j]
                fac = pref_2pi / (denom[i] * denom[j])
                Vc1 += fac * (-4.0 * MPI**2) * np.kron(s_ij, tt[i][j])
                Vc3 += fac * (2.0 * float(np.dot(q[i], q[j]))) * np.kron(s_ij, tt[i][j])
                qcr = np.cross(q[i], q[j])
                sk_cr = sum(S[k][a] * qcr[a] for a in range(3))
                t_eps = sum(
                    eps3[a, b, c] * (T[i][a] @ T[j][b] @ T[k][c])
                    for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
                )
                Vc4 += fac * np.kron(s_ij @ sk_cr, t_eps)
                VcD += (pref_1pi / denom[j]) * np.kron(sq[j][j] @ sq[i][j], tt[i][j])
            for j in range(3):
                for k in range(3):
                    if j != k:
                        VcE += pref_ct * np.kron(I8, tt[j][k])
            for lec, V in [("c1", Vc1), ("c3", Vc3), ("c4", Vc4), ("cD", VcD), ("cE", VcE)]:
                M = P64 @ V
                ref[lec] += sgn * float(np.real(np.sum(M[idxs, idxs])))
        alg = hf_3n_kernels(kt[0], kt[1], kt[2], channel=ch)
        for lec in ref:
            r_v, a_v = ref[lec], float(alg[lec])
            err = abs(a_v - r_v) / max(abs(r_v), 1e-30) if abs(r_v) > 1e-25 else abs(a_v - r_v)
            max_rel_err = max(max_rel_err, err)

    # Also verify subleading N3LO 2pi Graph (20) and 2pi-1pi against exact 64x64 Pauli traces
    max_sub_rel_err = 0.0
    t_eps_012 = sum(
        eps3[a, b, c] * (T[0][a] @ T[1][b] @ T[2][c])
        for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
    )
    def _trace_sub_single(k_trip, idxs_in):
        v_g20 = 0.0
        v_21 = 0.0
        for p, sgn, P64 in perms_ops:
            q = np.array([k_trip[p[0]] - k_trip[0], k_trip[p[1]] - k_trip[1], k_trip[p[2]] - k_trip[2]])
            sq = [[sum(S[i][a] * q[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
            tt = [[sum(T[i][a] @ T[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
            denom = [float(np.dot(q[i], q[i]) + MPI**2) for i in range(3)]
            Vg20 = np.zeros((64, 64), complex)
            V21 = np.zeros((64, 64), complex)
            for i, j, k in triples:
                # 2pi Graph (20): BEKM Eq. (2.14) with (1,2,3) -> (i,j,k)
                g1_v, g2_v = _g1_g2_2pi_n3lo_mev(q[i], q[k])
                s_ik = sq[i][i] @ sq[k][k]
                qcr = np.cross(q[i], q[k])
                sj_cr = sum(S[j][a] * qcr[a] for a in range(3))
                # tau_i x tau_k . tau_j = sgn_ijk * (tau_0 x tau_2 . tau_1) = -sgn_ijk * t_eps_012
                # Compute exact eps_{abc} T_i^a T_k^b T_j^c
                t_ikj = sum(
                    eps3[a, b, c] * (T[i][a] @ T[k][b] @ T[j][c])
                    for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
                )
                Vg20 += float(g1_v) * np.kron(s_ik, tt[i][k]) - float(g2_v) * np.kron(s_ik @ sj_cr, t_ikj)

                # 2pi-1pi: BEKM Eq. (2.16) with (1,2,3) -> (i,j,k)
                qi_n = float(np.linalg.norm(q[i]))
                Fv = [float(x[0]) for x in _f_2pi1pi_mev(np.array([qi_n]))]
                qik = float(np.dot(q[i], q[k]))
                sk_qk = sq[k][k] / denom[k]
                s_t13 = sk_qk @ (sq[j][i] * qik * Fv[0] + sq[j][i] * Fv[1] + sq[j][k] * Fv[2])
                s_t23 = sk_qk @ (sq[i][i] * qik * Fv[3] + sq[i][k] * Fv[4] + sq[j][i] * Fv[5] + sq[j][k] * Fv[6])
                s_cr = sum(
                    eps3[a, b, c] * float(q[i][c]) * (S[i][a] @ S[j][b])
                    for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
                )
                t_ijk = -t_ikj
                V21 += np.kron(s_t13, tt[i][k]) + np.kron(s_t23, tt[j][k]) + np.kron(sk_qk @ s_cr * Fv[7], t_ijk)
            Mg20 = P64 @ Vg20
            M21 = P64 @ V21
            v_g20 += sgn * float(np.real(np.sum(Mg20[idxs_in, idxs_in])))
            v_21 += sgn * float(np.real(np.sum(M21[idxs_in, idxs_in])))
        return v_g20, v_21

    for ch, t_tr, sym_perms in [
        ("nnn", (1, 1, 1), triples),
        ("nnp", (1, 1, 0), [(0, 1, 2), (1, 0, 2)]),
    ]:
        iso_idx = 4 * t_tr[0] + 2 * t_tr[1] + t_tr[2]
        idxs = [8 * s + iso_idx for s in range(8)]
        acc_g20, acc_21 = 0.0, 0.0
        for sp in sym_perms:
            vg, v21 = _trace_sub_single(np.array([kt[sp[0]], kt[sp[1]], kt[sp[2]]]), idxs)
            acc_g20 += vg
            acc_21 += v21
        ref_sub = {"v2pi_g20": acc_g20 / len(sym_perms), "v2pi1pi": acc_21 / len(sym_perms)}
        alg_sub = hf_3n_n3lo_sub_kernels(kt[0], kt[1], kt[2], channel=ch)
        for k_s in ref_sub:
            r_v, a_v = ref_sub[k_s], float(alg_sub[k_s])
            err = abs(a_v - r_v) / max(abs(r_v), 1e-30) if abs(r_v) > 1e-25 else abs(a_v - r_v)
            max_sub_rel_err = max(max_sub_rel_err, err)
    # Also verify exact total-isospin projectors P_{T=3/2} and P_{T=1/2} on 64x64 traces:
    # (i) idempotence/orthogonality & [V, P_{T=3/2}] = 0 for all leading/subleading operators;
    # (ii) exact Wigner-Eckart identity Tr_sigma <nnp|A P_{T=3/2} V|nnp> = (1/3) Tr_sigma <nnn|A V|nnn>;
    # (iii) exact S3 permutation symmetry of the 'nnn' closed-form kernels.
    tt_base = [[sum(T[i][a] @ T[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
    P32_iso = 0.5 * I8 + (tt_base[0][1] + tt_base[1][2] + tt_base[2][0]) / 6.0
    P12_iso = I8 - P32_iso
    P32_64 = np.kron(I8, P32_iso)
    P12_64 = np.kron(I8, P12_iso)
    max_iso_proj_err = max(
        float(np.max(np.abs(P32_iso @ P32_iso - P32_iso))),
        float(np.max(np.abs(P12_iso @ P12_iso - P12_iso))),
        float(np.max(np.abs(P32_iso @ P12_iso))),
    )
    idxs_nnn = [8 * s + 7 for s in range(8)]
    idxs_nnp = [8 * s + 6 for s in range(8)]
    proj_acc = {k: [0.0, 0.0, 0.0, 0.0] for k in ["c1", "c3", "c4", "cD", "cE", "v2pi_g20", "v2pi1pi"]}
    for p, sgn, P64 in perms_ops:
        q = np.array([kt[p[0]] - kt[0], kt[p[1]] - kt[1], kt[p[2]] - kt[2]])
        sq = [[sum(S[i][a] * q[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
        denom = [float(np.dot(q[i], q[i]) + MPI**2) for i in range(3)]
        ops_chk = {k: np.zeros((64, 64), complex) for k in proj_acc}
        for i, j, k in triples:
            s_ij = sq[i][i] @ sq[j][j]
            fac = pref_2pi / (denom[i] * denom[j])
            ops_chk["c1"] += fac * (-4.0 * MPI**2) * np.kron(s_ij, tt_base[i][j])
            ops_chk["c3"] += fac * (2.0 * float(np.dot(q[i], q[j]))) * np.kron(s_ij, tt_base[i][j])
            qcr = np.cross(q[i], q[j])
            sk_cr = sum(S[k][a] * qcr[a] for a in range(3))
            t_eps = sum(
                eps3[a, b, c] * (T[i][a] @ T[j][b] @ T[k][c])
                for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
            )
            ops_chk["c4"] += fac * np.kron(s_ij @ sk_cr, t_eps)
            ops_chk["cD"] += (pref_1pi / denom[j]) * np.kron(sq[j][j] @ sq[i][j], tt_base[i][j])
            g1_v, g2_v = _g1_g2_2pi_n3lo_mev(q[i], q[k])
            s_ik = sq[i][i] @ sq[k][k]
            qcr2 = np.cross(q[i], q[k])
            sj_cr = sum(S[j][a] * qcr2[a] for a in range(3))
            t_ikj = sum(
                eps3[a, b, c] * (T[i][a] @ T[k][b] @ T[j][c])
                for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
            )
            ops_chk["v2pi_g20"] += float(g1_v) * np.kron(s_ik, tt_base[i][k]) - float(g2_v) * np.kron(s_ik @ sj_cr, t_ikj)
            qi_n = float(np.linalg.norm(q[i]))
            Fv = [float(x[0]) for x in _f_2pi1pi_mev(np.array([qi_n]))]
            qik = float(np.dot(q[i], q[k]))
            sk_qk = sq[k][k] / denom[k]
            s_t13 = sk_qk @ (sq[j][i] * qik * Fv[0] + sq[j][i] * Fv[1] + sq[j][k] * Fv[2])
            s_t23 = sk_qk @ (sq[i][i] * qik * Fv[3] + sq[i][k] * Fv[4] + sq[j][i] * Fv[5] + sq[j][k] * Fv[6])
            s_cr = sum(
                eps3[a, b, c] * float(q[i][c]) * (S[i][a] @ S[j][b])
                for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
            )
            ops_chk["v2pi1pi"] += np.kron(s_t13, tt_base[i][k]) + np.kron(s_t23, tt_base[j][k]) + np.kron(sk_qk @ s_cr * Fv[7], -t_ikj)
        for j in range(3):
            for k in range(3):
                if j != k:
                    ops_chk["cE"] += pref_ct * np.kron(I8, tt_base[j][k])
        for k_op, V_op in ops_chk.items():
            vnorm = max(float(np.max(np.abs(V_op))), 1e-30)
            max_iso_proj_err = max(max_iso_proj_err, float(np.max(np.abs(V_op @ P32_64 - P32_64 @ V_op))) / vnorm)
            M0 = P64 @ V_op
            M32 = P64 @ P32_64 @ V_op
            M12 = P64 @ P12_64 @ V_op
            proj_acc[k_op][0] += sgn * float(np.real(np.sum(M0[idxs_nnn, idxs_nnn])))
            proj_acc[k_op][1] += sgn * float(np.real(np.sum(M0[idxs_nnp, idxs_nnp])))
            proj_acc[k_op][2] += sgn * float(np.real(np.sum(M32[idxs_nnp, idxs_nnp])))
            proj_acc[k_op][3] += sgn * float(np.real(np.sum(M12[idxs_nnp, idxs_nnp])))
    for k_op, (v_nnn, v_nnp, v_nnp32, v_nnp12) in proj_acc.items():
        sc_n = max(abs(v_nnn), abs(v_nnp), 1e-30)
        max_iso_proj_err = max(max_iso_proj_err, abs(v_nnp32 - v_nnn / 3.0) / sc_n, abs((v_nnp32 + v_nnp12) - v_nnp) / sc_n)
    # Check exact S3 permutation symmetry of closed-form 'nnn' kernels
    ref_l_nnn = hf_3n_kernels(kt[0], kt[1], kt[2], channel="nnn")
    ref_s_nnn = hf_3n_n3lo_sub_kernels(kt[0], kt[1], kt[2], channel="nnn")
    for sp in triples:
        al_p = hf_3n_kernels(kt[sp[0]], kt[sp[1]], kt[sp[2]], channel="nnn")
        as_p = hf_3n_n3lo_sub_kernels(kt[sp[0]], kt[sp[1]], kt[sp[2]], channel="nnn")
        for lk in ("c1", "c3"):
            max_iso_proj_err = max(max_iso_proj_err, abs(float(al_p[lk]) - float(ref_l_nnn[lk])) / max(abs(float(ref_l_nnn[lk])), 1e-30))
        for sk in ("v2pi_g20", "v2pi1pi"):
            max_iso_proj_err = max(max_iso_proj_err, abs(float(as_p[sk]) - float(ref_s_nnn[sk])) / max(abs(float(ref_s_nnn[sk])), 1e-30))
    # Also verify exact 64x64 traces + total-isospin projectors for V_{2pi-cont}^{(4)} and V_{1/M}^{(4)}
    w2c_pack = _build_2picont_trace_weights()
    w1m_pack = _build_1m_trace_weights()
    ss_base = [[sum(S[i][a] @ S[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
    b8_t, b9_t = 0.25, -0.25
    cS_fm2_t, cT_fm2_t = -4.59935, -0.16328
    cS_t, cT_t = cS_fm2_t / (HBARC**2), cT_fm2_t / (HBARC**2)
    sr_acc = {op: [0.0, 0.0, 0.0, 0.0] for op in ("v2picont", "v1m")}
    for p, sgn, P64 in perms_ops:
        q = np.array([kt[p[i]] - kt[i] for i in range(3)])
        kv = np.array([0.5 * (kt[i] + kt[p[i]]) for i in range(3)])
        sq = [[sum(S[i][a] * q[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
        sk = [[sum(S[i][a] * kv[j][a] for a in range(3)) for j in range(3)] for i in range(3)]
        denom = [float(np.dot(q[i], q[i]) + MPI**2) for i in range(3)]
        V2c = np.zeros((64, 64), complex)
        V1m = np.zeros((64, 64), complex)
        for i, j, k in triples:
            qi2 = float(np.dot(q[i], q[i]))
            Aq = float(_a_loop_mev(np.array([math.sqrt(qi2)]))[0])
            c_ts = cT_t * (
                (GA**4 / (24.0 * PI * FPI**4)) * (3.0 * MPI - (MPI**3) / (4.0 * MPI**2 + qi2) + 2.0 * (2.0 * MPI**2 + qi2) * Aq)
                - (GA**2 / (24.0 * PI * FPI**4)) * (MPI + (2.0 * MPI**2 + qi2) * Aq)
            )
            c_te = cT_t * (GA**4 / (48.0 * PI * FPI**4)) * 9.0 * Aq
            V2c += c_ts * np.kron(ss_base[j][k], tt_base[i][j]) + c_te * np.kron(sq[i][i] @ sq[j][i] - qi2 * ss_base[i][j], I8)
            q1, q3 = q[i], q[k]
            k1v, k2v, k3v = kv[i], kv[j], kv[k]
            q1sq, q13 = float(np.dot(q1, q1)), float(np.dot(q1, q3))
            q1x3, q1xk2 = np.cross(q1, q3), np.cross(q1, k2v)
            s2_q1x3 = sum(S[j][a] * q1x3[a] for a in range(3))
            s2_q1xk2 = sum(S[j][a] * q1xk2[a] for a in range(3))
            t_ijk = sum(
                eps3[a, b, c] * (T[i][a] @ T[j][b] @ T[k][c])
                for a in range(3) for b in range(3) for c in range(3) if eps3[a, b, c] != 0
            )
            ret = (1.0 - 2.0 * b8_t) * float(np.dot(q1, k2v)) + (1.0 + 2.0 * b8_t) * float(np.dot(q1, k1v))
            a_op = -(GA**2 / denom[i]) * ((1.0 - 2.0 * b8_t) * (q13**2) * I8 - 2j * ret * s2_q1x3) - (GA**2) * (2.0 * b9_t - 1.0) * (q1sq * I8 + 2j * s2_q1xk2)
            c_op = 2j * (GA**2) * (2.0 * b9_t + 1.0) * s2_q1x3
            b_op = -(GA**2 / denom[i]) * ((1.0 - 2.0 * b8_t) * q13 * s2_q1x3 + 2j * q13 * ret * I8) + (2j * float(np.dot(q3, k3v - k2v)) + 2j * (GA**2) * (2.0 * b9_t - 1.0) * float(np.dot(q1, k2v))) * I8 - s2_q1x3
            d_op = -2j * (GA**2) * (2.0 * b9_t + 1.0) * q13 * I8
            V1m += (GA**2 / (32.0 * M_AVG * FPI**4 * denom[i] * denom[k])) * (
                np.kron((sq[i][i] @ sq[k][k]) @ a_op + (sq[i][i] @ sk[k][k]) @ c_op, tt_base[i][k])
                + np.kron((sq[i][i] @ sq[k][k]) @ b_op + (sq[i][i] @ sk[k][k]) @ d_op, t_ijk)
            )
            s2xs3 = [sum(eps3[a, b, c] * (S[j][b] @ S[k][c]) for b in range(3) for c in range(3) if eps3[a, b, c] != 0) for a in range(3)]
            q1_s2xs3 = sum(q1[a] * s2xs3[a] for a in range(3))
            k2_s2xs3 = sum(k2v[a] * s2xs3[a] for a in range(3))
            f_op = (1.0 / denom[i]) * ((1.0 - 2.0 * b8_t) * q13 * (cS_t * sq[j][i] + cT_t * sq[k][i]) + 2j * cT_t * ret * q1_s2xs3) + (2.0 * b9_t - 1.0) * (cS_t * sq[j][k] + cT_t * sq[k][k]) + 2j * cT_t * (2.0 * b9_t - 1.0) * k2_s2xs3
            g_op = -2j * cT_t * (2.0 * b9_t + 1.0) * q1_s2xs3
            V1m += (GA**2 / (8.0 * M_AVG * FPI**2 * denom[i])) * np.kron(sq[i][i] @ f_op + sk[i][i] @ g_op, tt_base[i][j])
        for nm, V_op in (("v2picont", V2c), ("v1m", V1m)):
            vnorm = float(np.max(np.abs(V_op)))
            if vnorm > 1e-30:
                max_iso_proj_err = max(max_iso_proj_err, float(np.max(np.abs(V_op @ P32_64 - P32_64 @ V_op))) / vnorm)
            M0, M32, M12 = P64 @ V_op, P64 @ P32_64 @ V_op, P64 @ P12_64 @ V_op
            sr_acc[nm][0] += sgn * float(np.real(np.sum(M0[idxs_nnn, idxs_nnn])))
            sr_acc[nm][1] += sgn * float(np.real(np.sum(M0[idxs_nnp, idxs_nnp])))
            sr_acc[nm][2] += sgn * float(np.real(np.sum(M32[idxs_nnp, idxs_nnp])))
            sr_acc[nm][3] += sgn * float(np.real(np.sum(M12[idxs_nnp, idxs_nnp])))
    max_sr_rel_err = 0.0
    for nm, (vn, vp, vp32, vp12) in sr_acc.items():
        sc_n = max(abs(vn), abs(vp), 1e-30)
        max_iso_proj_err = max(max_iso_proj_err, abs(vp32 - vn / 3.0) / sc_n, abs((vp32 + vp12) - vp) / sc_n)
    for idx_w, ref_v in enumerate(sr_acc["v2picont"]):
        a_v = float(_eval_2picont_kernel(kt[0:1], kt[1:2], kt[2:3], w2c_pack[idx_w], cT_fm2_t)[0])
        max_sr_rel_err = max(max_sr_rel_err, abs(a_v - ref_v) / max(abs(ref_v), 1e-30))
    for idx_w, ref_v in enumerate(sr_acc["v1m"]):
        a_v = float(_eval_1m_kernel(kt[0:1], kt[1:2], kt[2:3], w1m_pack[idx_w], b8_t, b9_t, cS_fm2_t, cT_fm2_t)[0])
        max_sr_rel_err = max(max_sr_rel_err, abs(a_v - ref_v) / max(abs(ref_v), 1e-30))
    return max_rel_err, max_sub_rel_err, max_sr_rel_err, max_iso_proj_err


def make_sobol_3n_vecs(m=17, seed=12345):
    """Precompute 6D scrambled Sobol quadrature nodes in spherical Fermi-ball coordinates."""
    U = qmc.Sobol(d=6, scramble=True, seed=seed).random_base2(m=m)
    r0, r1, r2 = np.cbrt(U[:, 0]), np.cbrt(U[:, 1]), np.cbrt(U[:, 2])
    ct1 = 2.0 * U[:, 3] - 1.0
    st1 = np.sqrt(np.maximum(1.0 - ct1**2, 0.0))
    ct2 = 2.0 * U[:, 4] - 1.0
    st2 = np.sqrt(np.maximum(1.0 - ct2**2, 0.0))
    phi2 = 2.0 * PI * U[:, 5]
    u0 = np.zeros((len(r0), 3))
    u0[:, 2] = 1.0
    u1 = np.stack([st1, np.zeros_like(st1), ct1], axis=-1)
    u2 = np.stack([st2 * np.cos(phi2), st2 * np.sin(phi2), ct2], axis=-1)
    return r0, r1, r2, u0, u1, u2


def hf_3n_channel_integrals(kf0, kf1, kf2, lam_mev, channel, sobol_vecs):
    """
    Evaluate regulated 3-body Fermi-sphere integral with EMN nonlocal regulator
      f_Lam^2(p, q) = exp(-2 * ((p^2 + 3/4 q^2) / Lam^2)^4)
    where p^2 + 3/4 q^2 = (k_12^2 + k_23^2 + k_31^2)/6 is exactly permutation-invariant.
    Returns dict {c1, c3, c4, cD, cE} in MeV fm^-3 per unit LEC (c1,c3,c4 in GeV^-1; cD,cE dimensionless).
    """
    if kf0 <= 0.0 or kf1 <= 0.0 or kf2 <= 0.0:
        return {k: 0.0 for k in ["c1", "c3", "c4", "cD", "cE"]}
    r0, r1, r2, u0, u1, u2 = sobol_vecs
    k0 = (kf0 * r0)[:, None] * u0
    k1 = (kf1 * r1)[:, None] * u1
    k2 = (kf2 * r2)[:, None] * u2
    q01 = k1 - k0
    q12 = k2 - k1
    q20 = k0 - k2
    pq2 = (np.sum(q01 * q01, axis=-1) + np.sum(q12 * q12, axis=-1) + np.sum(q20 * q20, axis=-1)) / 6.0
    freg = np.ones_like(pq2) if lam_mev is None else np.exp(-2.0 * ((pq2 / (lam_mev**2)) ** 4))
    ker = hf_3n_kernels(k0, k1, k2, channel=channel)
    vol = ((kf0 * kf1 * kf2) ** 3) / ((6.0 * PI**2) ** 3) / (HBARC**3)
    return {
        lec: float(vol * (1e-3 if lec in ("c1", "c3", "c4") else 1.0) * np.mean(freg * arr))
        for lec, arr in ker.items()
    }


def hf_3n_basis_at_nx(n, x, lam_mev, sobol_vecs):
    """Compute LEC-independent charge-composition (nnn+ppp, nnp+npp) and exact total-isospin
    (T=3/2, T=1/2 via explicit projectors P_{T=3/2}, P_{T=1/2}) energy-per-nucleon basis at (n, x)."""
    kfn = np.cbrt(3.0 * PI**2 * max(n * (1.0 - x), 0.0)) * HBARC
    kfp = np.cbrt(3.0 * PI**2 * max(n * x, 0.0)) * HBARC
    I_nnn = hf_3n_channel_integrals(kfn, kfn, kfn, lam_mev, "nnn", sobol_vecs)
    I_ppp = hf_3n_channel_integrals(kfp, kfp, kfp, lam_mev, "nnn", sobol_vecs)
    I_nnp = hf_3n_channel_integrals(kfn, kfn, kfp, lam_mev, "nnp", sobol_vecs)
    I_npp = hf_3n_channel_integrals(kfp, kfp, kfn, lam_mev, "nnp", sobol_vecs)
    # Exact P_{T=3/2} projection of nnp/npp: 3 * I_{nnp}^{(T=3/2)} = I_{nnn-ker}(kfn, kfn, kfp)
    if abs(x - 0.5) < 1e-12:
        I_nnp_32 = I_nnn
        I_npp_32 = I_ppp
    else:
        I_nnp_32 = hf_3n_channel_integrals(kfn, kfn, kfp, lam_mev, "nnn", sobol_vecs)
        I_npp_32 = hf_3n_channel_integrals(kfp, kfp, kfn, lam_mev, "nnn", sobol_vecs)
    ch_like = {k: (I_nnn[k] + I_ppp[k]) / (6.0 * n) for k in I_nnn}
    ch_mix = {k: (3.0 * I_nnp[k] + 3.0 * I_npp[k]) / (6.0 * n) for k in I_nnp}
    iso_T32 = {k: (I_nnn[k] + I_ppp[k] + I_nnp_32[k] + I_npp_32[k]) / (6.0 * n) for k in I_nnn}
    iso_T12 = {k: (3.0 * I_nnp[k] + 3.0 * I_npp[k] - I_nnp_32[k] - I_npp_32[k]) / (6.0 * n) for k in I_nnp}
    return ch_like, ch_mix, iso_T32, iso_T12


def hf_3n_combine(ch_like, ch_mix, iso_T32, iso_T12, c1, c3, c4, cD, cE):
    lecs = {"c1": c1, "c3": c3, "c4": c4, "cD": cD, "cE": cE}
    e_like = sum(ch_like[k] * v for k, v in lecs.items())
    e_mix = sum(ch_mix[k] * v for k, v in lecs.items())
    e_T32 = sum(iso_T32[k] * v for k, v in lecs.items())
    e_T12 = sum(iso_T12[k] * v for k, v in lecs.items())
    by_lec = {k: (ch_like[k] + ch_mix[k]) * v for k, v in lecs.items()}
    return e_like + e_mix, e_like, e_mix, e_T32, e_T12, by_lec


# ---------------------------------------------------------------------------
# Main Analysis Pipeline
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    parser = argparse.ArgumentParser()
    script_dir = Path(__file__).resolve().parent
    parser.add_argument("--data-dir", type=Path, default=script_dir / "data")
    parser.add_argument("--out", type=Path, default=script_dir / "results_summary.json")
    args = parser.parse_args()
    data_dir = args.data_dir

    results = {
        "meta": {
            "problem_id": "PC-008496",
            "script": "run_analysis.py",
            "data_dir": "data",
            "constants": {"HBARC": HBARC, "MN": MN, "MP": MP, "M_AVG": M_AVG, "ME": ME, "N0": N0},
        }
    }

    # Verify data manifest SHA256 integrity
    manifest_path = data_dir / "MANIFEST.sha256"
    manifest_ok = True
    manifest_count = 0
    if manifest_path.exists():
        for line in manifest_path.read_text().splitlines():
            if not line.strip():
                continue
            h_exp, rel = line.split("  ", 1)
            h_got = hashlib.sha256((data_dir / rel).read_bytes()).hexdigest()
            manifest_count += 1
            if h_got != h_exp:
                manifest_ok = False
                raise RuntimeError(f"SHA256 mismatch for {rel}: expected {h_exp}, got {h_got}")
    results["meta"]["manifest_verified"] = manifest_ok
    results["meta"]["manifest_files"] = manifest_count

    # =======================================================================
    # MODULE 0: Limiting-Case & Analytical Unit Tests
    # =======================================================================
    unit_tests = {}

    # 1. Free Fermi gas exact thermodynamic identities
    n_ut = np.linspace(0.06, 0.32, 14)
    max_fg_p_err = 0.0
    max_fg_dx_sym = 0.0
    for xv in [0.0, 0.1, 0.25, 0.5]:
        e_v = e_fg(n_ut, xv)
        de_num = (e_fg(n_ut + 1e-6, xv) - e_fg(n_ut - 1e-6, xv)) / 2e-6
        p_num = (n_ut**2) * de_num
        p_exact = (2.0 / 3.0) * n_ut * e_v
        max_fg_p_err = max(max_fg_p_err, float(np.max(np.abs(p_num - p_exact))))
    max_fg_dx_sym = float(np.max(np.abs(d_e_fg_dx(n_ut, 0.5))))
    unit_tests["free_fermi_gas_P_identity_max_err"] = max_fg_p_err
    unit_tests["free_fermi_gas_snm_dEdx_zero_max_err"] = max_fg_dx_sym

    # 2. Analytic GP derivative check against finite difference
    y_sin = np.sin(2.0 * n_ut) + 3.0 * n_ut**2
    gp_ut = SmoothGP1D(n_ut, y_sin, noise_std=1e-3)
    y_ev, dy_ev, d2y_ev, _, _ = gp_ut.predict(n_ut[1:-1])
    h1 = 1e-5
    y_p1, _, _, _, _ = gp_ut.predict(n_ut[1:-1] + h1)
    y_m1, _, _, _, _ = gp_ut.predict(n_ut[1:-1] - h1)
    dy_fd = (y_p1 - y_m1) / (2.0 * h1)
    h2 = 1e-4
    y_p2, _, _, _, _ = gp_ut.predict(n_ut[1:-1] + h2)
    y_m2, _, _, _, _ = gp_ut.predict(n_ut[1:-1] - h2)
    d2y_fd = (y_p2 - 2.0 * y_ev + y_m2) / (h2**2)
    unit_tests["gp_analytic_d1_vs_fd_max_err"] = float(np.max(np.abs(dy_ev - dy_fd)))
    unit_tests["gp_analytic_d2_vs_fd_max_err"] = float(np.max(np.abs(d2y_ev - d2y_fd)))

    # 3. Zero-correction truncation test -> sigma_E = 0, sigma_P = 0
    c_zero = {2: np.zeros_like(n_ut), 3: np.zeros_like(n_ut), 4: np.zeros_like(n_ut)}
    tr_zero = gp_truncation_diagnostics_and_pressure_band(
        n_ut, c_zero, e_ref_bq, lambda nv: kf_eff_mev(nv, 0.0), 600.0, nu0=1e-12, tau0=1e-12
    )
    unit_tests["zero_correction_max_sigP"] = float(np.max(tr_zero["sig_P_N3LO"]))

    # 4. Exact Cov(dE/dn) analytic vs finite-difference covariance check
    # Check at n = 0.24 fm^-3, Lambda_b = 600, ell = 0.4, cbar = 1.0
    n_chk = 0.24
    h_chk = 1e-5
    ell_chk = 0.4
    def cov_delta_e(n1, n2, k_max=4):
        u1, u2 = np.cbrt(3.0 * PI**2 * n1), np.cbrt(3.0 * PI**2 * n2)
        k_val = math.exp(-0.5 * ((u1 - u2) / ell_chk) ** 2)
        q1 = kf_eff_mev(n1, 0.0) / 600.0
        q2 = kf_eff_mev(n2, 0.0) / 600.0
        s = sum((e_ref_bq(n1) * q1**m) * (e_ref_bq(n2) * q2**m) for m in range(k_max + 1, k_max + 65))
        return k_val * s
    var_dedn_fd = (
        cov_delta_e(n_chk + h_chk, n_chk + h_chk)
        - cov_delta_e(n_chk + h_chk, n_chk - h_chk)
        - cov_delta_e(n_chk - h_chk, n_chk + h_chk)
        + cov_delta_e(n_chk - h_chk, n_chk - h_chk)
    ) / (4.0 * h_chk**2)
    sig_p_fd = (n_chk**2) * math.sqrt(var_dedn_fd)
    # Analytic formula from our routine (with cbar2 = 1 -> pass c with exact cbar2_all check)
    tr_chk = gp_truncation_diagnostics_and_pressure_band(
        n_ut, {2: np.ones_like(n_ut), 3: np.ones_like(n_ut), 4: np.ones_like(n_ut)},
        e_ref_bq, lambda nv: kf_eff_mev(nv, 0.0), 600.0, ell_fixed=ell_chk, n_eval=np.array([n_chk])
    )
    sig_p_ana_unit_cbar = float(tr_chk["sig_P_N3LO"][0] / tr_chk["cbar_all"])
    unit_tests["trunc_sigP_analytic_vs_covFD_rel_err"] = abs(sig_p_ana_unit_cbar - sig_p_fd) / sig_p_fd

    # 4b. Same covariance FD check for Matern-5/2 kernel (verifying d2k_factor = 5/3)
    def cov_delta_e_m52(n1, n2, k_max=4):
        u1, u2 = np.cbrt(3.0 * PI**2 * n1), np.cbrt(3.0 * PI**2 * n2)
        r = abs(u1 - u2) / ell_chk
        s5r = math.sqrt(5.0) * r
        k_val = (1.0 + s5r + (5.0 / 3.0) * r**2) * math.exp(-s5r)
        q1 = kf_eff_mev(n1, 0.0) / 600.0
        q2 = kf_eff_mev(n2, 0.0) / 600.0
        s = sum((e_ref_bq(n1) * q1**m) * (e_ref_bq(n2) * q2**m) for m in range(k_max + 1, k_max + 65))
        return k_val * s
    var_dedn_fd_m52 = (
        cov_delta_e_m52(n_chk + h_chk, n_chk + h_chk)
        - cov_delta_e_m52(n_chk + h_chk, n_chk - h_chk)
        - cov_delta_e_m52(n_chk - h_chk, n_chk + h_chk)
        + cov_delta_e_m52(n_chk - h_chk, n_chk - h_chk)
    ) / (4.0 * h_chk**2)
    sig_p_fd_m52 = (n_chk**2) * math.sqrt(var_dedn_fd_m52)
    tr_chk_m52 = gp_truncation_diagnostics_and_pressure_band(
        n_ut, {2: np.ones_like(n_ut), 3: np.ones_like(n_ut), 4: np.ones_like(n_ut)},
        e_ref_bq, lambda nv: kf_eff_mev(nv, 0.0), 600.0, kernel="matern52", ell_fixed=ell_chk, n_eval=np.array([n_chk])
    )
    sig_p_ana_m52 = float(tr_chk_m52["sig_P_N3LO"][0] / tr_chk_m52["cbar_all"])
    unit_tests["trunc_sigP_matern52_vs_covFD_rel_err"] = abs(sig_p_ana_m52 - sig_p_fd_m52) / sig_p_fd_m52

    # 5. Exact closed-form geometric sums S0, S1, S2 vs 500-term truncation at Q = 0.95
    q_geo = 0.95
    r_geo = q_geo**2
    k_g = 4
    s0_num = sum(r_geo**m for m in range(k_g + 1, 600))
    s1_num = sum(m * (r_geo**m) for m in range(k_g + 1, 600))
    s2_num = sum((m**2) * (r_geo**m) for m in range(k_g + 1, 600))
    omr_g = 1.0 - r_geo
    s0_ex = (r_geo ** (k_g + 1)) / omr_g
    s1_ex = (r_geo ** (k_g + 1)) * ((k_g + 1) - k_g * r_geo) / (omr_g**2)
    s2_ex = (r_geo ** (k_g + 1)) * ((k_g + 1) ** 2 - (2 * k_g**2 + 2 * k_g - 1) * r_geo + (k_g**2) * (r_geo**2)) / (omr_g**3)
    unit_tests["closed_form_geom_sums_Q0p95_rel_err"] = max(
        abs(s0_ex - s0_num) / s0_ex, abs(s1_ex - s1_num) / s1_ex, abs(s2_ex - s2_num) / s2_ex
    )

    # 6. First-principles chiral 3N HF exact 64x64 Pauli trace + total-isospin projector check,
    # exact ring S1 & Wick check, exact NN HF integral theorem check, & exact unregulated cE limit
    lead_trace_err, sub_trace_err, sr_trace_err, iso_proj_err = verify_hf_3n_pauli_traces_64()
    ring_s1_err, ring_wick_err = verify_ring_s1_and_wick()
    nn_thm_err, cib_ratios_ut = verify_nn_hf_theorem()
    unit_tests["hf_3n_pauli_trace_64x64_max_rel_err"] = lead_trace_err
    unit_tests["hf_3n_n3lo_sub_pauli_trace_64x64_max_rel_err"] = sub_trace_err
    unit_tests["hf_3n_n3lo_short_rel_pauli_trace_64x64_max_rel_err"] = sr_trace_err
    unit_tests["hf_3n_isospin_projector_64x64_max_rel_err"] = iso_proj_err
    unit_tests["hf_3n_ring_S1_vs_BEKM_rel_err"] = ring_s1_err
    unit_tests["hf_3n_ring_M6_wick_rel_err"] = ring_wick_err
    unit_tests["nn_hf_integral_theorem_max_rel_err"] = nn_thm_err
    sobol_ut = make_sobol_3n_vecs(m=15, seed=12345)
    b_ut = hf_3n_basis_at_nx(0.32, 0.1, None, sobol_ut)
    e_cE_x01_num, e_cE_like, e_cE_mix, e_cE_T32, e_cE_T12, _ = hf_3n_combine(*b_ut, 0.0, 0.0, 0.0, 0.0, 1.0)
    e_cE_x01_exact = -(3.0 / 4.0) * 0.1 * 0.9 * (0.32**2) * (HBARC**6) / (FPI**4 * LCHI)
    unit_tests["hf_3n_unreg_cE_x01_analytic_rel_err"] = abs(e_cE_x01_num - e_cE_x01_exact) / abs(e_cE_x01_exact)
    unit_tests["hf_3n_cE_pure_T12_err"] = max(abs(e_cE_like), abs(e_cE_T32), abs(e_cE_T12 - e_cE_x01_num))
    # Verify SNM T=3/2 quartet degeneracy (iso_T32 == 2 * ch_like at x=0.5) & exact sum identity at x=0.1
    b_snm_ut = hf_3n_basis_at_nx(0.32, 0.5, 450, sobol_ut)
    e_snm_t, e_snm_lk, e_snm_mx, e_snm_32, e_snm_12, _ = hf_3n_combine(*b_snm_ut, -0.74, -3.61, 2.44, 2.25, 0.0701)
    unit_tests["hf_3n_snm_T32_quartet_degeneracy_rel_err"] = max(
        abs(e_snm_32 - 2.0 * e_snm_lk) / abs(e_snm_32),
        abs((e_snm_32 + e_snm_12) - e_snm_t) / abs(e_snm_t),
    )

    # Assert strict pass
    assert max_fg_p_err < 1e-8
    assert max_fg_dx_sym < 1e-12
    assert unit_tests["gp_analytic_d1_vs_fd_max_err"] < 1e-6
    assert unit_tests["zero_correction_max_sigP"] < 1e-10
    assert unit_tests["trunc_sigP_analytic_vs_covFD_rel_err"] < 1e-6
    assert unit_tests["trunc_sigP_matern52_vs_covFD_rel_err"] < 1e-5
    assert unit_tests["closed_form_geom_sums_Q0p95_rel_err"] < 1e-12
    assert unit_tests["hf_3n_pauli_trace_64x64_max_rel_err"] < 1e-14
    assert unit_tests["hf_3n_n3lo_sub_pauli_trace_64x64_max_rel_err"] < 1e-14
    assert unit_tests["hf_3n_n3lo_short_rel_pauli_trace_64x64_max_rel_err"] < 1e-14
    assert unit_tests["hf_3n_isospin_projector_64x64_max_rel_err"] < 1e-14
    assert unit_tests["hf_3n_ring_S1_vs_BEKM_rel_err"] < 1e-8
    assert unit_tests["hf_3n_ring_M6_wick_rel_err"] < 1e-12
    assert unit_tests["nn_hf_integral_theorem_max_rel_err"] < 1e-13
    assert unit_tests["hf_3n_unreg_cE_x01_analytic_rel_err"] < 1e-14
    assert unit_tests["hf_3n_cE_pure_T12_err"] < 1e-14
    assert unit_tests["hf_3n_snm_T32_quartet_degeneracy_rel_err"] < 1e-14
    unit_tests["all_passed"] = True
    results["unit_tests"] = unit_tests

    # =======================================================================
    # MODULE 1: Baseline Reproduction of Göttling et al. (2512.19593)
    # =======================================================================
    z18 = data_dir / "zenodo_18983106"
    cbq = np.loadtxt(z18 / "Coefficients_ErefBQ.txt", skiprows=1)
    c2d = np.loadtxt(z18 / "Coefficients_Eref2D.txt", skiprows=1)
    diag_md_pub = np.loadtxt(z18 / "diagnostics_MD.txt", skiprows=1)
    diag_pcd_pub = np.loadtxt(z18 / "diagnostics_PCD_errors.txt", skiprows=1)

    # Load published 2D GP curves
    pub_curves = {}
    for order in ["NLO", "N2LO", "N3LO"]:
        for mode in ["beta", "PNM", "x10"]:
            arr = np.loadtxt(z18 / f"{order}_{mode}_X2D.txt", skiprows=1)
            pub_curves[(order, mode)] = arr
    pub_snm_2d = np.loadtxt(z18 / "results_2D_Y3B_SNM.txt", skiprows=1)
    pub_pnm_2d = np.loadtxt(z18 / "results_2D_Y3B_PNM.txt", skiprows=1)

    # Reconstruct exact E_k(n, x) from Coefficients_ErefBQ.txt:
    #   E_LO = E_ref * C0
    #   E_NLO = E_LO + E_ref * Q^2 * C2
    #   E_N2LO = E_NLO + E_ref * Q^3 * C3
    #   E_N3LO = E_N2LO + E_ref * Q^4 * C4
    n_cbq = cbq[:, 0]
    x_cbq = cbq[:, 1]
    eref_cbq = e_ref_bq(n_cbq)
    q_cbq = kf_eff_mev(n_cbq, x_cbq, mode="max") / 600.0
    E_gott = {
        "LO": eref_cbq * cbq[:, 2],
        "NLO": eref_cbq * (cbq[:, 2] + (q_cbq**2) * cbq[:, 3]),
        "N2LO": eref_cbq * (cbq[:, 2] + (q_cbq**2) * cbq[:, 3] + (q_cbq**3) * cbq[:, 4]),
        "N3LO": eref_cbq * (cbq[:, 2] + (q_cbq**2) * cbq[:, 3] + (q_cbq**3) * cbq[:, 4] + (q_cbq**4) * cbq[:, 5]),
    }

    # Verify x <-> 1-x symmetry in Coefficients_ErefBQ.txt (x=0.3 vs 0.7, x=0.4 vs 0.6)
    sym_err = 0.0
    for xa, xb in [(0.3, 0.7), (0.4, 0.6)]:
        ma = np.isclose(x_cbq, xa)
        mb = np.isclose(x_cbq, xb)
        sym_err = max(sym_err, float(np.max(np.abs(E_gott["N3LO"][ma] - E_gott["N3LO"][mb]))))

    # Extract E_ref^{2D}(n, x) = E_ref^{BQ}(n) * C0_BQ / C0_2D on x <= 0.5
    mask_xle05 = x_cbq <= 0.501
    n_2d = n_cbq[mask_xle05]
    x_2d = x_cbq[mask_xle05]
    eref_2d = e_ref_bq(n_2d) * (cbq[mask_xle05, 2] / c2d[:, 2])
    # Verify exact ratio consistency across C2, C3, C4
    eref_2d_c4_check = float(np.max(np.abs(eref_2d * c2d[:, 5] - e_ref_bq(n_2d) * cbq[mask_xle05, 5])))

    # Fit independent 2D RBF GP emulator on E_int(n, x) for NLO, N2LO, N3LO (using all x=0..0.7 for boundary symmetry!)
    # Coordinate u = n (also check k_F in sensitivity).
    repro_summary = {
        "isospin_mirror_max_err_MeV": sym_err,
        "eref2d_reconstruction_max_err_MeV": eref_2d_c4_check,
        "published_beta_summary": {},
        "independent_2d_gp_reproduction": {},
        "published_diagnostics": {
            "MD": {"LO": float(diag_md_pub[0]), "NLO": float(diag_md_pub[1]), "N2LO": float(diag_md_pub[2]), "N3LO": float(diag_md_pub[3])},
            "PCD_max_abs": {
                "LO": float(np.max(np.abs(diag_pcd_pub[:, 0]))),
                "NLO": float(np.max(np.abs(diag_pcd_pub[:, 1]))),
                "N2LO": float(np.max(np.abs(diag_pcd_pub[:, 2]))),
                "N3LO": float(np.max(np.abs(diag_pcd_pub[:, 3]))),
            },
        },
    }

    # Summarize published Göttling curves at key densities
    key_dens = [0.08, 0.12, 0.16, 0.20, 0.24, 0.28, 0.32]
    for mode in ["beta", "PNM", "x10"]:
        repro_summary["published_beta_summary"][mode] = {}
        for order in ["NLO", "N2LO", "N3LO"]:
            arr = pub_curves[(order, mode)]
            rows_k = {}
            for nd in key_dens:
                idx = int(np.argmin(np.abs(arr[:, 0] - nd)))
                rows_k[f"{nd:.2f}"] = {
                    "n": float(arr[idx, 0]),
                    "x": float(arr[idx, 1]),
                    "eps": float(arr[idx, 2]),
                    "mu_n": float(arr[idx, 3]),
                    "mu_p": float(arr[idx, 5]),
                    "mu_e": float(arr[idx, 7]),
                    "P_nuc": float(arr[idx, 8]),
                    "P_e": float(arr[idx, 9]),
                    "P_tot": float(arr[idx, 8] + arr[idx, 9]),
                    "P_std": float(arr[idx, 10]),
                    "E": float(arr[idx, 11]),
                    "E_std": float(arr[idx, 12]),
                }
            repro_summary["published_beta_summary"][mode][order] = rows_k

    # Also compute exact c_s^2 = dP_tot / d(eps_nuc + eps_e) and verify n^2 dE_tot/dn == P_tot along published beta-eq curves
    pub_beta_cs2 = {}
    max_etot_ptot_err = 0.0
    for order in ["NLO", "N2LO", "N3LO"]:
        arr = pub_curves[(order, "beta")]
        m = (arr[:, 0] >= 0.06) & (arr[:, 0] <= 0.321)
        nv = arr[m, 0]
        xv = arr[m, 1]
        pn = arr[m, 8]
        pe = arr[m, 9]
        pt = pn + pe
        _, eps_e_v, _ = electron_thermo(nv * xv)
        # Column 2 in Zenodo 18983106 is nucleonic-only energy density eps_nuc; add eps_e_v for total eps_tot!
        ep_tot = arr[m, 2] + eps_e_v
        etot_v = arr[m, 11] + eps_e_v / nv - xv * DM_NP
        ptot_from_etot = (nv**2) * np.gradient(etot_v, nv)
        max_etot_ptot_err = max(max_etot_ptot_err, float(np.max(np.abs(ptot_from_etot[2:-2] - pt[2:-2]))))
        dp_dn = np.gradient(pt, nv)
        dpnuc_dn = np.gradient(pn, nv)
        deps_dn = np.gradient(ep_tot, nv)
        cs2 = dp_dn / deps_dn
        idx_peak = int(np.argmax(cs2))
        pub_beta_cs2[order] = {
            "n_peak_cs2": float(nv[idx_peak]),
            "max_cs2": float(cs2[idx_peak]),
            "cs2_at_0.16": float(np.interp(0.16, nv, cs2)),
            "cs2_at_0.24": float(np.interp(0.24, nv, cs2)),
            "cs2_at_0.28": float(np.interp(0.28, nv, cs2)),
            "cs2_at_0.32": float(np.interp(0.32, nv, cs2)),
            "dPnuc_dn_at_0.24": float(np.interp(0.24, nv, dpnuc_dn)),
            "dPnuc_dn_at_0.32": float(np.interp(0.32, nv, dpnuc_dn)),
            "dPtot_dn_at_0.32": float(np.interp(0.32, nv, dp_dn)),
        }
    unit_tests["beta_eq_n2_dEtot_dn_vs_Ptot_max_err_MeVfm3"] = max_etot_ptot_err
    assert max_etot_ptot_err < 0.05
    repro_summary["published_beta_cs2"] = pub_beta_cs2

    # Independent 2D GP emulator reproduction of beta-equilibrium for NLO, N2LO, N3LO
    n_check_grid = np.linspace(0.08, 0.32, 25)
    gp2d_models = {}
    for order in ["LO", "NLO", "N2LO", "N3LO"]:
        e_int_tr = E_gott[order] - e_fg(n_cbq, x_cbq)
        gp2d = SmoothGP2D(n_cbq, x_cbq, e_int_tr, noise_std=0.020)
        gp2d_models[order] = gp2d

    for order in ["NLO", "N2LO", "N3LO"]:
        gp2d = gp2d_models[order]
        arr_pub = pub_curves[(order, "beta")]
        xb_rep, e_rep, p_rep, pe_rep, mun_rep, mup_rep = [], [], [], [], [], []
        for nv in n_check_grid:
            def res_fn(xv):
                _, _, dei_dx = gp2d.predict([nv], [xv])
                de_dx = float(d_e_fg_dx(nv, xv) + dei_dx[0])
                mue_v, _, _ = electron_thermo(nv * xv)
                # Göttling et al. include neutron-proton mass difference mn-mp? Check both; test without first, then check!
                return (-de_dx + DM_NP) - float(mue_v)
            xb = brentq(res_fn, 1e-5, 0.35, xtol=1e-11)
            ei, dei_dn, dei_dx = gp2d.predict([nv], [xb])
            ev = float(e_fg(nv, xb) + ei[0])
            dedn = float(d_e_fg_dn(nv, xb) + dei_dn[0])
            dedx = float(d_e_fg_dx(nv, xb) + dei_dx[0])
            pn = (nv**2) * dedn
            mue_v, _, pe_v = electron_thermo(nv * xb)
            xb_rep.append(xb)
            e_rep.append(ev)
            p_rep.append(pn)
            pe_rep.append(float(pe_v))
            mun_rep.append(ev + nv * dedn - xb * dedx)
            mup_rep.append(ev + nv * dedn + (1.0 - xb) * dedx)

        xb_rep = np.array(xb_rep)
        e_rep = np.array(e_rep)
        p_rep = np.array(p_rep)
        pe_rep = np.array(pe_rep)

        e_pub = np.interp(n_check_grid, arr_pub[:, 0], arr_pub[:, 11])
        p_pub = np.interp(n_check_grid, arr_pub[:, 0], arr_pub[:, 8])
        x_pub = np.interp(n_check_grid, arr_pub[:, 0], arr_pub[:, 1])
        pe_pub = np.interp(n_check_grid, arr_pub[:, 0], arr_pub[:, 9])

        # Also test with DM_NP = 0 to identify Göttling's exact convention
        xb_nodm = []
        for nv in n_check_grid:
            def res_nodm(xv):
                _, _, dei_dx = gp2d.predict([nv], [xv])
                de_dx = float(d_e_fg_dx(nv, xv) + dei_dx[0])
                mue_v, _, _ = electron_thermo(nv * xv)
                return (-de_dx) - float(mue_v)
            xb_nodm.append(brentq(res_nodm, 1e-5, 0.35, xtol=1e-11))
        xb_nodm = np.array(xb_nodm)

        repro_summary["independent_2d_gp_reproduction"][order] = {
            "E_rms_diff_MeV": float(np.sqrt(np.mean((e_rep - e_pub) ** 2))),
            "E_max_diff_MeV": float(np.max(np.abs(e_rep - e_pub))),
            "P_nuc_rms_diff_MeVfm3": float(np.sqrt(np.mean((p_rep - p_pub) ** 2))),
            "P_nuc_max_diff_MeVfm3": float(np.max(np.abs(p_rep - p_pub))),
            "x_beta_rms_diff_with_dmNP": float(np.sqrt(np.mean((xb_rep - x_pub) ** 2))),
            "x_beta_rms_diff_no_dmNP": float(np.sqrt(np.mean((xb_nodm - x_pub) ** 2))),
            "at_0.32": {
                "E_repro": float(e_rep[-1]), "E_pub": float(e_pub[-1]),
                "P_nuc_repro": float(p_rep[-1]), "P_nuc_pub": float(p_pub[-1]),
                "P_e_repro": float(pe_rep[-1]), "P_e_pub": float(pe_pub[-1]),
                "x_beta_repro": float(xb_rep[-1]), "x_beta_pub": float(x_pub[-1]),
            },
        }

    # Published N3LO - N2LO pressure shift in beta-eq, PNM, x=0.1
    dP_gott_beta = {}
    for nd in [0.16, 0.20, 0.24, 0.28, 0.32]:
        k = f"{nd:.2f}"
        b2 = repro_summary["published_beta_summary"]["beta"]["N2LO"][k]
        b3 = repro_summary["published_beta_summary"]["beta"]["N3LO"][k]
        p2 = repro_summary["published_beta_summary"]["PNM"]["N2LO"][k]
        p3 = repro_summary["published_beta_summary"]["PNM"]["N3LO"][k]
        x2 = repro_summary["published_beta_summary"]["x10"]["N2LO"][k]
        x3 = repro_summary["published_beta_summary"]["x10"]["N3LO"][k]
        dP_gott_beta[k] = {
            "dP_nuc_beta": b3["P_nuc"] - b2["P_nuc"],
            "dP_tot_beta": b3["P_tot"] - b2["P_tot"],
            "rel_dP_nuc_beta_pct": 100.0 * (b3["P_nuc"] - b2["P_nuc"]) / b2["P_nuc"],
            "dP_PNM": p3["P_nuc"] - p2["P_nuc"],
            "dP_x10": x3["P_nuc"] - x2["P_nuc"],
            "x_beta_N2LO": b2["x"],
            "x_beta_N3LO": b3["x"],
            "sigP_N2LO_beta": b2["P_std"],
            "sigP_N3LO_beta": b3["P_std"],
            "z32_beta": abs(b3["P_nuc"] - b2["P_nuc"]) / b2["P_std"],
        }
    repro_summary["gottling_dP_N3LO_minus_N2LO"] = dP_gott_beta
    results["module1_baseline_reproduction"] = repro_summary

    # =======================================================================
    # MODULE 2: Multi-Cutoff (450 vs 500), Multi-Fit, Multi-Code, MBPT(3/4),
    #           NN-only vs NN+3N, Diagram-by-Diagram, and Multi-Regulator Dissection
    # =======================================================================
    df_bq = pd.read_csv(data_dir / "buqeye" / "buqeye_high_density_all_fits.csv")
    df_bq_sm = pd.read_csv(data_dir / "buqeye" / "all_matter_data_high_density_smooth.csv")
    df_alp = pd.read_csv(data_dir / "zenodo_17377267" / "alp2025_mbpt3_diagrams.csv")

    n_eval_std = np.round(np.arange(0.08, 0.321, 0.01), 4)
    idx_eval = {f"{nd:.2f}": int(np.argmin(np.abs(n_eval_std - nd))) for nd in [0.16, 0.20, 0.24, 0.28, 0.32]}

    def get_buqeye_curve(lam, body, order, x_val, fit_id, mbpt_ord=4):
        sub = df_bq[
            (df_bq["Lambda"] == lam)
            & (df_bq["Body"] == body)
            & (df_bq["OrderEFT"] == order)
            & (np.isclose(df_bq["x"], x_val))
            & (df_bq["fit"] == fit_id)
        ].sort_values("n")
        if len(sub) == 0:
            raise ValueError(f"Missing BUQEYE curve: {lam} {body} {order} x={x_val} fit={fit_id}")
        n_v = sub["n"].to_numpy(dtype=float)
        if mbpt_ord == 4:
            e_v = sub["total"].to_numpy(dtype=float)
        elif mbpt_ord == 3:
            e_v = (sub["Kin"] + sub["HF"] + sub["MBPT2"] + sub["MBPT3"]).to_numpy(dtype=float)
        elif mbpt_ord == 2:
            e_v = (sub["Kin"] + sub["HF"] + sub["MBPT2"]).to_numpy(dtype=float)
        elif mbpt_ord == 1:
            e_v = (sub["Kin"] + sub["HF"]).to_numpy(dtype=float)
        else:
            raise ValueError(mbpt_ord)
        return n_v, e_v

    # Fit pairings from DHS_hamiltonians_2017.par:
    # Lambda=450: N2LO fits (1,2,3) <-> N3LO fits (7,8,9); PNM has (1) <-> (7)
    # Lambda=500: N2LO fits (4,5,6) <-> N3LO fits (10,11,12); PNM has (4) <-> (10)
    fit_specs = {
        450: [
            {"label": "fit1", "n2lo_snm": 1, "n3lo_snm": 7, "n2lo_pnm": 1, "n3lo_pnm": 7, "cD_N2LO": 2.25, "cE_N2LO": 0.0701, "cD_N3LO": 0.00, "cE_N3LO": -1.3210},
            {"label": "fit2", "n2lo_snm": 2, "n3lo_snm": 8, "n2lo_pnm": 1, "n3lo_pnm": 7, "cD_N2LO": 2.50, "cE_N2LO": 0.1024, "cD_N3LO": 0.25, "cE_N3LO": -1.2831},
            {"label": "fit3", "n2lo_snm": 3, "n3lo_snm": 9, "n2lo_pnm": 1, "n3lo_pnm": 7, "cD_N2LO": 2.75, "cE_N2LO": 0.1342, "cD_N3LO": 0.50, "cE_N3LO": -1.2456},
        ],
        500: [
            {"label": "fit1", "n2lo_snm": 4, "n3lo_snm": 10, "n2lo_pnm": 4, "n3lo_pnm": 10, "cD_N2LO": -1.75, "cE_N2LO": -0.6408, "cD_N3LO": -3.00, "cE_N3LO": -2.2224},
            {"label": "fit2", "n2lo_snm": 5, "n3lo_snm": 11, "n2lo_pnm": 4, "n3lo_pnm": 10, "cD_N2LO": -1.50, "cE_N2LO": -0.6128, "cD_N3LO": -2.75, "cE_N3LO": -2.1866},
            {"label": "fit3", "n2lo_snm": 6, "n3lo_snm": 12, "n2lo_pnm": 4, "n3lo_pnm": 10, "cD_N2LO": -1.25, "cE_N2LO": -0.5855, "cD_N3LO": -2.50, "cE_N3LO": -2.1517},
        ],
    }

    buqeye_dissection = {"NN+3N": {}, "NN-only": {}}
    # Store full emulated curves for later modules
    bq_eos_cache = {}

    for lam in [450, 500]:
        buqeye_dissection["NN+3N"][str(lam)] = {}
        buqeye_dissection["NN-only"][str(lam)] = {}
        for mbpt_ord in [1, 2, 3, 4]:
            # NN-only (fit1 only since NN-only is identical across 3N fits; verify!)
            f0 = fit_specs[lam][0]
            nn_res = {}
            for xv, tag, fn2, fn3 in [(0.0, "PNM", f0["n2lo_pnm"], f0["n3lo_pnm"]), (0.5, "SNM", f0["n2lo_snm"], f0["n3lo_snm"])]:
                n2, e2 = get_buqeye_curve(lam, "NN-only", "N2LO", xv, fn2, mbpt_ord)
                n3, e3 = get_buqeye_curve(lam, "NN-only", "N3LO", xv, fn3, mbpt_ord)
                em2 = emulate_eos_1d(n2, e2, n_eval_std, xv)
                em3 = emulate_eos_1d(n3, e3, n_eval_std, xv)
                nn_res[tag] = {
                    k: {
                        "P_N2LO": float(em2["P"][idx]),
                        "P_N3LO": float(em3["P"][idx]),
                        "dP": float(em3["P"][idx] - em2["P"][idx]),
                        "dP_spline": float(em3["P_spline"][idx] - em2["P_spline"][idx]),
                    }
                    for k, idx in idx_eval.items()
                }
            buqeye_dissection["NN-only"][str(lam)][f"MBPT{mbpt_ord}"] = nn_res

            # NN+3N across all 3 fits (for MBPT1/2 compute fit1 for HF/M2 NN vs 3N split; for MBPT3/4 all 3 fits)
            fits_iter = fit_specs[lam] if mbpt_ord in (3, 4) else [fit_specs[lam][0]]
            fits_out = {}
            for fs in fits_iter:
                # LO, NLO, N2LO, N3LO
                lo_fit = 1 if lam == 450 else 6
                nlo_fit = 2 if lam == 450 else 7
                e_dict_pnm, e_dict_snm = {}, {}
                for ord_name, fid_p, fid_s in [
                    ("LO", lo_fit, lo_fit),
                    ("NLO", nlo_fit, nlo_fit),
                    ("N2LO", fs["n2lo_pnm"], fs["n2lo_snm"]),
                    ("N3LO", fs["n3lo_pnm"], fs["n3lo_snm"]),
                ]:
                    np_, ep_ = get_buqeye_curve(lam, "NN+3N", ord_name, 0.0, fid_p, mbpt_ord)
                    ns_, es_ = get_buqeye_curve(lam, "NN+3N", ord_name, 0.5, fid_s, mbpt_ord)
                    e_dict_pnm[ord_name] = emulate_eos_1d(np_, ep_, n_eval_std, 0.0)
                    e_dict_snm[ord_name] = emulate_eos_1d(ns_, es_, n_eval_std, 0.5)

                beta_lo = solve_beta_eq_quadratic(n_eval_std, e_dict_pnm["LO"], e_dict_snm["LO"])
                beta_nlo = solve_beta_eq_quadratic(n_eval_std, e_dict_pnm["NLO"], e_dict_snm["NLO"])
                beta_n2 = solve_beta_eq_quadratic(n_eval_std, e_dict_pnm["N2LO"], e_dict_snm["N2LO"])
                beta_n3 = solve_beta_eq_quadratic(n_eval_std, e_dict_pnm["N3LO"], e_dict_snm["N3LO"])

                bq_eos_cache[(lam, mbpt_ord, fs["label"])] = {
                    "PNM": e_dict_pnm,
                    "SNM": e_dict_snm,
                    "beta_quad": {"LO": beta_lo, "NLO": beta_nlo, "N2LO": beta_n2, "N3LO": beta_n3},
                }

                fits_out[fs["label"]] = {
                    "params": {k: fs[k] for k in ["cD_N2LO", "cE_N2LO", "cD_N3LO", "cE_N3LO"]},
                    "PNM": {
                        k: {
                            "P_N2LO": float(e_dict_pnm["N2LO"]["P"][idx]),
                            "P_N3LO": float(e_dict_pnm["N3LO"]["P"][idx]),
                            "dP": float(e_dict_pnm["N3LO"]["P"][idx] - e_dict_pnm["N2LO"]["P"][idx]),
                            "dP_spline": float(e_dict_pnm["N3LO"]["P_spline"][idx] - e_dict_pnm["N2LO"]["P_spline"][idx]),
                            "E_N2LO": float(e_dict_pnm["N2LO"]["E"][idx]),
                            "E_N3LO": float(e_dict_pnm["N3LO"]["E"][idx]),
                        }
                        for k, idx in idx_eval.items()
                    },
                    "SNM": {
                        k: {
                            "P_N2LO": float(e_dict_snm["N2LO"]["P"][idx]),
                            "P_N3LO": float(e_dict_snm["N3LO"]["P"][idx]),
                            "dP": float(e_dict_snm["N3LO"]["P"][idx] - e_dict_snm["N2LO"]["P"][idx]),
                            "dP_spline": float(e_dict_snm["N3LO"]["P_spline"][idx] - e_dict_snm["N2LO"]["P_spline"][idx]),
                            "rel_dP_pct": float(100.0 * (e_dict_snm["N3LO"]["P"][idx] - e_dict_snm["N2LO"]["P"][idx]) / e_dict_snm["N2LO"]["P"][idx])
                            if abs(e_dict_snm["N2LO"]["P"][idx]) > 0.5 else float("nan"),
                            "E_N2LO": float(e_dict_snm["N2LO"]["E"][idx]),
                            "E_N3LO": float(e_dict_snm["N3LO"]["E"][idx]),
                        }
                        for k, idx in idx_eval.items()
                    },
                    "beta_quad": {
                        k: {
                            "P_nuc_N2LO": float(beta_n2["P_nuc"][idx]),
                            "P_nuc_N3LO": float(beta_n3["P_nuc"][idx]),
                            "dP_nuc": float(beta_n3["P_nuc"][idx] - beta_n2["P_nuc"][idx]),
                            "P_tot_N2LO": float(beta_n2["P_tot"][idx]),
                            "P_tot_N3LO": float(beta_n3["P_tot"][idx]),
                            "dP_tot": float(beta_n3["P_tot"][idx] - beta_n2["P_tot"][idx]),
                            "rel_dP_nuc_pct": float(100.0 * (beta_n3["P_nuc"][idx] - beta_n2["P_nuc"][idx]) / beta_n2["P_nuc"][idx]),
                            "x_beta_N2LO": float(beta_n2["x_beta"][idx]),
                            "x_beta_N3LO": float(beta_n3["x_beta"][idx]),
                            "cs2_N2LO": float(beta_n2["cs2"][idx]),
                            "cs2_N3LO": float(beta_n3["cs2"][idx]),
                        }
                        for k, idx in idx_eval.items()
                    },
                }
            buqeye_dissection["NN+3N"][str(lam)][f"MBPT{mbpt_ord}"] = fits_out

    # Alp et al. (2504.18259, Zenodo 17377267) ChiralEOS MBPT(3) diagram-by-diagram & multi-regulator dissection
    alp_models = {}
    for mod in sorted(df_alp["model"].unique()):
        sub_m = df_alp[df_alp["model"] == mod]
        alp_models[mod] = {}
        for xv, tag in [(0.0, "PNM"), (0.5, "SNM")]:
            s = sub_m[np.isclose(sub_m["x"], xv)].sort_values("n")
            nv = s["n"].to_numpy(dtype=float)
            # Restrict to n >= 0.04 fm^-3 to match smooth high-density region
            m_hi = nv >= 0.04
            nv = nv[m_hi]
            ev = s["E_MBPT3_norel"].to_numpy(dtype=float)[m_hi]
            em = emulate_eos_1d(nv, ev, n_eval_std, xv)
            # Also emulate individual diagram contributions as functions of n
            diag_p = {}
            for col in ["E_HF_norel", "omega1_NN", "omega1_3N", "E_M2_NN", "E_M2_3N", "E_M3_NN", "E_M3_3N"]:
                vals = s[col].to_numpy(dtype=float)[m_hi]
                if col == "E_HF_norel":
                    # Subtract E_FG before GP to keep exact kinetic pressure
                    em_c = emulate_eos_1d(nv, vals, n_eval_std, xv)
                    diag_p[col] = em_c["P"]
                else:
                    if np.max(np.abs(vals)) < 1e-12:
                        diag_p[col] = np.zeros_like(n_eval_std)
                    else:
                        fac = 3.0 * PI**2 if xv == 0.0 else 1.5 * PI**2
                        u_tr = np.cbrt(fac * nv)
                        u_ev = np.cbrt(fac * n_eval_std)
                        du_dn = u_ev / (3.0 * n_eval_std)
                        gp_c = SmoothGP1D(u_tr, vals)
                        _, dy_du, _, _, _ = gp_c.predict(u_ev)
                        diag_p[col] = (n_eval_std**2) * dy_du * du_dn
            alp_models[mod][tag] = {"eos": em, "diag_P": diag_p}
        alp_models[mod]["beta_quad"] = solve_beta_eq_quadratic(
            n_eval_std, alp_models[mod]["PNM"]["eos"], alp_models[mod]["SNM"]["eos"]
        )

    # Diagram-by-diagram N3LO - N2LO breakdown for EMN 450 and EMN 500
    alp_diagram_breakdown = {}
    for lam, m2, m3 in [(450, "N2LOEMN450", "N3LOEMN450"), (500, "N2LOEMN500", "N3LOEMN500")]:
        alp_diagram_breakdown[str(lam)] = {}
        for tag in ["PNM", "SNM"]:
            bd = {}
            for k, idx in idx_eval.items():
                p2_tot = float(alp_models[m2][tag]["eos"]["P"][idx])
                p3_tot = float(alp_models[m3][tag]["eos"]["P"][idx])
                comp = {}
                # Note: in Alp ChiralEOS, T_kin = omega0 + (1-x)mu_n + x*mu_p uses self-consistent HF mu_n, mu_p,
                # so E_HF_norel = T_kin + omega1_NN + omega1_3N is the exact physical HF energy (matches .txt to 5e-9 MeV).
                for col in ["E_HF_norel", "E_M2_NN", "E_M2_3N", "E_M3_NN", "E_M3_3N"]:
                    comp[col] = float(alp_models[m3][tag]["diag_P"][col][idx] - alp_models[m2][tag]["diag_P"][col][idx])
                sum_comp = comp["E_HF_norel"] + comp["E_M2_NN"] + comp["E_M2_3N"] + comp["E_M3_NN"] + comp["E_M3_3N"]
                bd[k] = {
                    "P_N2LO": p2_tot,
                    "P_N3LO": p3_tot,
                    "dP_total": p3_tot - p2_tot,
                    "dP_diagram_sum": sum_comp,
                    "dP_components": comp,
                }
            alp_diagram_breakdown[str(lam)][tag] = bd
        # Also beta_quad from Alp ChiralEOS
        b2 = alp_models[m2]["beta_quad"]
        b3 = alp_models[m3]["beta_quad"]
        alp_diagram_breakdown[str(lam)]["beta_quad"] = {
            k: {
                "P_nuc_N2LO": float(b2["P_nuc"][idx]),
                "P_nuc_N3LO": float(b3["P_nuc"][idx]),
                "dP_nuc": float(b3["P_nuc"][idx] - b2["P_nuc"][idx]),
                "P_tot_N2LO": float(b2["P_tot"][idx]),
                "P_tot_N3LO": float(b3["P_tot"][idx]),
                "dP_tot": float(b3["P_tot"][idx] - b2["P_tot"][idx]),
            }
            for k, idx in idx_eval.items()
        }

    # Multi-regulator comparison table across all Alp 2025 chiral EFT interactions
    reg_list = [
        "N2LOEMN450", "N3LOEMN450", "N2LOEMN500", "N3LOEMN500",
        "DeltaGONLO450", "DeltaGON2LO450", "DeltaGON2LO394",
        "EM500", "EM500_75", "sim75",
    ]
    multi_regulator = {}
    for mod in reg_list:
        multi_regulator[mod] = {
            k: {
                "P_PNM": float(alp_models[mod]["PNM"]["eos"]["P"][idx]),
                "P_SNM": float(alp_models[mod]["SNM"]["eos"]["P"][idx]),
                "P_nuc_beta_quad": float(alp_models[mod]["beta_quad"]["P_nuc"][idx]),
                "P_tot_beta_quad": float(alp_models[mod]["beta_quad"]["P_tot"][idx]),
                "E_PNM": float(alp_models[mod]["PNM"]["eos"]["E"][idx]),
                "E_SNM": float(alp_models[mod]["SNM"]["eos"]["E"][idx]),
            }
            for k, idx in idx_eval.items()
        }

    # Explicit cutoff-shift decomposition (Lambda = 500 minus 450 MeV) separately for N2LO and N3LO,
    # across all 3 fits (BUQEYE MBPT4), NN-only vs 3N-only, and MBPT(1-4) increments
    cutoff_shift_500_minus_450 = {"buqeye_MBPT4_by_density": {}, "buqeye_MBPT4_2n0_NN_vs_3N": {}, "alp2025_MBPT3_2n0": {}}
    for k in ["0.16", "0.24", "0.32"]:
        cutoff_shift_500_minus_450["buqeye_MBPT4_by_density"][k] = {}
        for sys_name in ["PNM", "SNM", "beta_quad"]:
            by_fit = {}
            for fl in ["fit1", "fit2", "fit3"]:
                r4 = buqeye_dissection["NN+3N"]["450"]["MBPT4"][fl][sys_name][k]
                r5 = buqeye_dissection["NN+3N"]["500"]["MBPT4"][fl][sys_name][k]
                p2_4 = r4["P_nuc_N2LO"] if sys_name == "beta_quad" else r4["P_N2LO"]
                p3_4 = r4["P_nuc_N3LO"] if sys_name == "beta_quad" else r4["P_N3LO"]
                p2_5 = r5["P_nuc_N2LO"] if sys_name == "beta_quad" else r5["P_N2LO"]
                p3_5 = r5["P_nuc_N3LO"] if sys_name == "beta_quad" else r5["P_N3LO"]
                by_fit[fl] = {
                    "P_N2LO_450": p2_4, "P_N2LO_500": p2_5, "shift_N2LO_500_minus_450": p2_5 - p2_4,
                    "P_N3LO_450": p3_4, "P_N3LO_500": p3_5, "shift_N3LO_500_minus_450": p3_5 - p3_4,
                    "dP32_450": p3_4 - p2_4, "dP32_500": p3_5 - p2_5,
                    "shift_dP32_500_minus_450": (p3_5 - p2_5) - (p3_4 - p2_4),
                }
            cutoff_shift_500_minus_450["buqeye_MBPT4_by_density"][k][sys_name] = by_fit

    for tag in ["PNM", "SNM"]:
        by_ord = {}
        for ord_lbl, pkey in [("N2LO", "P_N2LO"), ("N3LO", "P_N3LO")]:
            p4_tot = {m: buqeye_dissection["NN+3N"]["450"][f"MBPT{m}"]["fit1"][tag]["0.32"][pkey] for m in [1, 2, 3, 4]}
            p5_tot = {m: buqeye_dissection["NN+3N"]["500"][f"MBPT{m}"]["fit1"][tag]["0.32"][pkey] for m in [1, 2, 3, 4]}
            p4_nn = {m: buqeye_dissection["NN-only"]["450"][f"MBPT{m}"][tag]["0.32"][pkey] for m in [1, 2, 3, 4]}
            p5_nn = {m: buqeye_dissection["NN-only"]["500"][f"MBPT{m}"][tag]["0.32"][pkey] for m in [1, 2, 3, 4]}
            p4_3n = {m: p4_tot[m] - p4_nn[m] for m in [1, 2, 3, 4]}
            p5_3n = {m: p5_tot[m] - p5_nn[m] for m in [1, 2, 3, 4]}
            inc = lambda dd: {1: dd[1], 2: dd[2] - dd[1], 3: dd[3] - dd[2], 4: dd[4] - dd[3]}
            in4, in5 = inc(p4_nn), inc(p5_nn)
            i34, i35 = inc(p4_3n), inc(p5_3n)
            by_ord[ord_lbl] = {
                "total_450": p4_tot[4], "total_500": p5_tot[4], "total_shift": p5_tot[4] - p4_tot[4],
                "NN_450": p4_nn[4], "NN_500": p5_nn[4], "NN_shift": p5_nn[4] - p4_nn[4],
                "3N_450": p4_3n[4], "3N_500": p5_3n[4], "3N_shift": p5_3n[4] - p4_3n[4],
                "NN_shift_by_MBPT_order": {f"M{m}": in5[m] - in4[m] for m in [1, 2, 3, 4]},
                "3N_shift_by_MBPT_order": {f"M{m}": i35[m] - i34[m] for m in [1, 2, 3, 4]},
            }
        cutoff_shift_500_minus_450["buqeye_MBPT4_2n0_NN_vs_3N"][tag] = by_ord

    for sys_name in ["PNM", "SNM", "beta_quad"]:
        r4 = alp_diagram_breakdown["450"][sys_name]["0.32"]
        r5 = alp_diagram_breakdown["500"][sys_name]["0.32"]
        p2_4 = r4["P_nuc_N2LO"] if sys_name == "beta_quad" else r4["P_N2LO"]
        p3_4 = r4["P_nuc_N3LO"] if sys_name == "beta_quad" else r4["P_N3LO"]
        p2_5 = r5["P_nuc_N2LO"] if sys_name == "beta_quad" else r5["P_N2LO"]
        p3_5 = r5["P_nuc_N3LO"] if sys_name == "beta_quad" else r5["P_N3LO"]
        cutoff_shift_500_minus_450["alp2025_MBPT3_2n0"][sys_name] = {
            "P_N2LO_450": p2_4, "P_N2LO_500": p2_5, "shift_N2LO_500_minus_450": p2_5 - p2_4,
            "P_N3LO_450": p3_4, "P_N3LO_500": p3_5, "shift_N3LO_500_minus_450": p3_5 - p3_4,
            "dP32_450": p3_4 - p2_4, "dP32_500": p3_5 - p2_5,
        }

    results["module2_dissection"] = {
        "buqeye": buqeye_dissection,
        "alp2025_diagram_breakdown": alp_diagram_breakdown,
        "cutoff_shift_500_minus_450": cutoff_shift_500_minus_450,
        "multi_regulator_comparison": multi_regulator,
    }

    # =======================================================================
    # MODULE 3: Non-Quadratic Isospin Breakdown at N3LO & Calibrated Envelope
    # =======================================================================
    # Use Coefficients_ErefBQ.txt grid: 14 densities x 6 proton fractions (0.0..0.5)
    n_grid_g = np.unique(np.round(n_2d, 6))
    x_grid_g = np.unique(np.round(x_2d, 6))  # [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]

    def get_gott_grid(order):
        mat = np.zeros((len(n_grid_g), len(x_grid_g)))
        for i, nv in enumerate(n_grid_g):
            for j, xv in enumerate(x_grid_g):
                m = np.isclose(n_cbq, nv) & np.isclose(x_cbq, xv)
                mat[i, j] = float(E_gott[order][m][0])
        return mat

    E_grid = {o: get_gott_grid(o) for o in ["LO", "NLO", "N2LO", "N3LO"]}
    E_fg_grid = np.array([[float(e_fg(nv, xv)) for xv in x_grid_g] for nv in n_grid_g])
    E_int_grid = {o: E_grid[o] - E_fg_grid for o in ["LO", "NLO", "N2LO", "N3LO"]}

    # Non-quadratic interaction energy: dE_nq(n, x) = E_int(n, x) - [E_int(n, 0.5) + (E_int(n, 0) - E_int(n, 0.5))(1-2x)^2]
    dE_nq = {}
    for o in ["LO", "NLO", "N2LO", "N3LO"]:
        ei = E_int_grid[o]
        s2 = ei[:, 0:1] - ei[:, 5:6]
        quad = ei[:, 5:6] + s2 * ((1.0 - 2.0 * x_grid_g[None, :]) ** 2)
        dE_nq[o] = ei - quad

    # Power-law scaling fit for dE_nq(N3LO - N2LO) at x=0.1 across n in [0.16, 0.32]
    m_pow = n_grid_g >= 0.159
    dd_nq_x10 = dE_nq["N3LO"][:, 1] - dE_nq["N2LO"][:, 1]
    coef_pow = np.polyfit(np.log(n_grid_g[m_pow] / N0), np.log(np.abs(dd_nq_x10[m_pow])), 1)
    alpha_nq = float(coef_pow[0])
    amp_nq_n0 = -float(math.exp(coef_pow[1]))

    # Smooth polynomial extrapolation in delta^2 = (1-2x)^2 from x in {0.1, 0.2, 0.3, 0.4, 0.5} to x=0
    delta2_all = (1.0 - 2.0 * x_grid_g) ** 2
    cliff_table = {}
    dE_32 = E_int_grid["N3LO"] - E_int_grid["N2LO"]
    for i, nv in enumerate(n_grid_g):
        if round(float(nv), 2) in (0.16, 0.20, 0.24, 0.28, 0.32):
            # Fit quadratic in delta^2 to x = 0.1..0.5
            p_quad = np.polyfit(delta2_all[1:], dE_32[i, 1:], 2)
            pred_x0 = float(np.polyval(p_quad, 1.0))
            fit_rms = float(np.sqrt(np.mean((np.polyval(p_quad, delta2_all[1:]) - dE_32[i, 1:]) ** 2)))
            actual_x0 = float(dE_32[i, 0])
            cliff_table[f"{nv:.2f}"] = {
                "dE_32_by_x": {f"{xv:.1f}": float(dE_32[i, j]) for j, xv in enumerate(x_grid_g)},
                "dE_nq_N2LO_x01": float(dE_nq["N2LO"][i, 1]),
                "dE_nq_N3LO_x01": float(dE_nq["N3LO"][i, 1]),
                "ddE_nq_N3LO_minus_N2LO_x01": float(dd_nq_x10[i]),
                "extrap_x0_from_xge01": pred_x0,
                "actual_x0": actual_x0,
                "cliff_x0_minus_extrap": actual_x0 - pred_x0,
                "poly_fit_rms_xge01_MeV": fit_rms,
            }

    # Exact decomposition of Göttling 450 beta-eq dP_{N3LO-N2LO} into PNM + quadratic E_sym + non-quadratic
    # Build smooth 1D EOS from Göttling's own x=0 and x=0.5 columns
    gott_pnm = {o: emulate_eos_1d(n_grid_g, E_grid[o][:, 0], n_eval_std, 0.0) for o in ["LO", "NLO", "N2LO", "N3LO"]}
    gott_snm = {o: emulate_eos_1d(n_grid_g, E_grid[o][:, 5], n_eval_std, 0.5) for o in ["LO", "NLO", "N2LO", "N3LO"]}
    gott_beta_quad = {o: solve_beta_eq_quadratic(n_eval_std, gott_pnm[o], gott_snm[o]) for o in ["LO", "NLO", "N2LO", "N3LO"]}

    # Fit smooth 2D GP specifically to dE_nq(n, x) at each order (with x=0..0.7 mirrored so x=0.5 is symmetric)
    # Build full (n, x) array for dE_nq using E_gott
    gp_nq = {}
    for o in ["N2LO", "N3LO"]:
        ei_full = E_gott[o] - e_fg(n_cbq, x_cbq)
        # Subtract quadratic interpolation on each density row
        nq_full = np.zeros_like(ei_full)
        for i_row, nv in enumerate(n_cbq):
            idx_n = int(np.argmin(np.abs(n_grid_g - nv)))
            ei0 = E_int_grid[o][idx_n, 0]
            ei5 = E_int_grid[o][idx_n, 5]
            quad_v = ei5 + (ei0 - ei5) * ((1.0 - 2.0 * x_cbq[i_row]) ** 2)
            nq_full[i_row] = ei_full[i_row] - quad_v
        gp_nq[o] = SmoothGP2D(n_cbq, x_cbq, nq_full, noise_std=0.015)

    def make_nq_fn(order, scale=1.0):
        gp_obj = gp_nq[order]
        def fn(nv, xv):
            val, dv_dn, dv_dx = gp_obj.predict([nv], [xv])
            return scale * float(val[0]), scale * float(dv_dx[0]), scale * float(dv_dn[0])
        return fn

    decomp_450 = {}
    for k, idx in idx_eval.items():
        nd = float(k)
        # Published exact 2D Göttling
        b2_pub = repro_summary["published_beta_summary"]["beta"]["N2LO"][k]
        b3_pub = repro_summary["published_beta_summary"]["beta"]["N3LO"][k]
        dP_2d_exact = b3_pub["P_nuc"] - b2_pub["P_nuc"]
        dP_pnm = float(gott_pnm["N3LO"]["P"][idx] - gott_pnm["N2LO"]["P"][idx])
        dP_quad = float(gott_beta_quad["N3LO"]["P_nuc"][idx] - gott_beta_quad["N2LO"]["P_nuc"][idx])
        decomp_450[k] = {
            "dP_PNM": dP_pnm,
            "dP_quad_Esym_contrib": dP_quad - dP_pnm,
            "dP_beta_quad_total": dP_quad,
            "dP_nonquad_contrib": dP_2d_exact - dP_quad,
            "dP_beta_2D_exact": dP_2d_exact,
            "nonquad_share_pct": float(100.0 * (dP_2d_exact - dP_quad) / dP_2d_exact) if abs(dP_2d_exact) > 0.1 else float("nan"),
        }

    # Order-by-order non-quadratic residuals across LO, NLO, N2LO, N3LO (energy and beta-eq pressure)
    nonquad_by_order = {"dE_nq_by_order_x01": {}, "dE_nq_increments_2n0": {}, "gottling_450_beta_quad_vs_2D_by_order": {}}
    for o in ["LO", "NLO", "N2LO", "N3LO"]:
        nonquad_by_order["dE_nq_by_order_x01"][o] = {}
        for nd in [0.16, 0.24, 0.32]:
            i_n = int(np.argmin(np.abs(n_grid_g - nd)))
            nonquad_by_order["dE_nq_by_order_x01"][o][f"{nd:.2f}"] = {
                f"{xv:.1f}": float(dE_nq[o][i_n, j]) for j, xv in enumerate(x_grid_g)
            }
    i_32g = int(np.argmin(np.abs(n_grid_g - 0.32)))
    for o_hi, o_lo, lbl in [("NLO", "LO", "NLO_minus_LO"), ("N2LO", "NLO", "N2LO_minus_NLO"), ("N3LO", "N2LO", "N3LO_minus_N2LO")]:
        de_inc = E_int_grid[o_hi][i_32g] - E_int_grid[o_lo][i_32g]
        de_nq_inc = dE_nq[o_hi][i_32g] - dE_nq[o_lo][i_32g]
        nonquad_by_order["dE_nq_increments_2n0"][lbl] = {
            "dE_by_x": {f"{xv:.1f}": float(de_inc[j]) for j, xv in enumerate(x_grid_g)},
            "dE_nq_by_x": {f"{xv:.1f}": float(de_nq_inc[j]) for j, xv in enumerate(x_grid_g)},
        }
    for o in ["NLO", "N2LO", "N3LO"]:
        nonquad_by_order["gottling_450_beta_quad_vs_2D_by_order"][o] = {}
        for k in ["0.16", "0.24", "0.32"]:
            idx_k = idx_eval[k]
            p_q = float(gott_beta_quad[o]["P_nuc"][idx_k])
            p_2d = repro_summary["published_beta_summary"]["beta"][o][k]["P_nuc"]
            nonquad_by_order["gottling_450_beta_quad_vs_2D_by_order"][o][k] = {
                "P_nuc_quad": p_q, "P_nuc_2D": p_2d, "P_nuc_nonquad": p_2d - p_q,
            }

    # Lambda = 500 MeV illustrative non-quadratic transfer scenarios (NOT a rigorous bound!):
    # scale = 0.0 is directly computed from 500 MeV PNM+SNM data (strict quadratic);
    # scale = 0.5 and 1.0 are unverified illustrative assumptions transferring 50% or 100% of the 450 MeV nq shift.
    env_500 = {
        "note": "Only quad_only_0pct is directly computed from Lambda=500 MeV data; 50% and 100% transfer scenarios are unverified illustrative assumptions, not bounds."
    }
    c500 = bq_eos_cache[(500, 4, "fit1")]
    for scale_label, sc in [("quad_only_0pct", 0.0), ("illustrative_50pct_assumption", 0.5), ("illustrative_100pct_assumption", 1.0)]:
        fn2 = None if sc == 0.0 else make_nq_fn("N2LO", scale=sc)
        fn3 = None if sc == 0.0 else make_nq_fn("N3LO", scale=sc)
        b2_e = solve_beta_eq_quadratic(n_eval_std, c500["PNM"]["N2LO"], c500["SNM"]["N2LO"], nq_shift_fn=fn2)
        b3_e = solve_beta_eq_quadratic(n_eval_std, c500["PNM"]["N3LO"], c500["SNM"]["N3LO"], nq_shift_fn=fn3)
        env_500[scale_label] = {
            k: {
                "P_nuc_N2LO": float(b2_e["P_nuc"][idx]),
                "P_nuc_N3LO": float(b3_e["P_nuc"][idx]),
                "dP_nuc": float(b3_e["P_nuc"][idx] - b2_e["P_nuc"][idx]),
                "P_tot_N2LO": float(b2_e["P_tot"][idx]),
                "P_tot_N3LO": float(b3_e["P_tot"][idx]),
                "dP_tot": float(b3_e["P_tot"][idx] - b2_e["P_tot"][idx]),
                "x_beta_N2LO": float(b2_e["x_beta"][idx]),
                "x_beta_N3LO": float(b3_e["x_beta"][idx]),
            }
            for k, idx in idx_eval.items()
        }

    results["module3_nonquadratic_isospin"] = {
        "power_law_fit_x01_0p16_to_0p32": {"amplitude_at_n0_MeV": amp_nq_n0, "exponent_alpha": alpha_nq},
        "cliff_and_nonquad_table": cliff_table,
        "nonquad_by_order": nonquad_by_order,
        "gottling_450_beta_decomposition": decomp_450,
        "emn500_beta_illustrative_nq_scenarios": env_500,
    }

    # =======================================================================
    # MODULE 4: Expansion Coefficients c_k(n), c_k^P(n) & Bayesian Lambda_b(n_max)
    # =======================================================================
    # Use smooth GP-emulated curves sampled at standard Delta n = 0.02 fm^-3 (n = 0.08..0.32)
    # to eliminate 20-100 keV MC jitter (which we explicitly quantify in Module 6!).
    n_bayes_std = np.round(np.arange(0.08, 0.321, 0.02), 4)
    idx_std_in_eval = [int(np.argmin(np.abs(n_eval_std - nv))) for nv in n_bayes_std]

    def build_delta_e_dict_from_eos(eos_dict, idxs):
        return {
            2: eos_dict["NLO"]["E"][idxs] - eos_dict["LO"]["E"][idxs],
            3: eos_dict["N2LO"]["E"][idxs] - eos_dict["NLO"]["E"][idxs],
            4: eos_dict["N3LO"]["E"][idxs] - eos_dict["N2LO"]["E"][idxs],
        }

    def build_delta_p_dict_from_eos(eos_dict, idxs, key="P"):
        return {
            2: eos_dict["NLO"][key][idxs] - eos_dict["LO"][key][idxs],
            3: eos_dict["N2LO"][key][idxs] - eos_dict["NLO"][key][idxs],
            4: eos_dict["N3LO"][key][idxs] - eos_dict["N2LO"][key][idxs],
        }

    # Compute c_k(n) and c_k^P(n) at fixed Lambda_b = 600 MeV for key systems.
    # CRITICAL THERMODYNAMIC CONSISTENCY: Along beta-equilibrium x = x_beta(n),
    # we use (E_tot, P_tot) where E_tot = E_nuc + eps_e/n - x_beta*(m_n-m_p) obeys
    # dE_tot/dx = 0 and n^2 dE_tot/dn = P_tot = P_nuc + P_e identically!
    ck_tables = {}
    systems_for_ck = {
        "PNM_450_MBPT4": (bq_eos_cache[(450, 4, "fit1")]["PNM"], 0.0, "E", "P"),
        "PNM_500_MBPT4": (bq_eos_cache[(500, 4, "fit1")]["PNM"], 0.0, "E", "P"),
        "SNM_450_MBPT4_fit1": (bq_eos_cache[(450, 4, "fit1")]["SNM"], 0.5, "E", "P"),
        "SNM_500_MBPT4_fit1": (bq_eos_cache[(500, 4, "fit1")]["SNM"], 0.5, "E", "P"),
        "beta_450_quad_fit1": (bq_eos_cache[(450, 4, "fit1")]["beta_quad"], "beta", "E_tot", "P_tot"),
        "beta_500_quad_fit1": (bq_eos_cache[(500, 4, "fit1")]["beta_quad"], "beta", "E_tot", "P_tot"),
    }
    # Add Göttling exact 2D beta-eq (using E_tot, P_tot), x=0.1, AND fixed-x slices x=0.050, 0.075 bracketing beta-eq!
    gott_x10_eos = {o: emulate_eos_1d(n_grid_g, E_grid[o][:, 1], n_eval_std, 0.1) for o in ["LO", "NLO", "N2LO", "N3LO"]}
    gott_fixed_x_slices = {}
    for x_fix, x_tag in [(0.050, "x050_450_Gottling"), (0.075, "x075_450_Gottling")]:
        sl = {}
        for o in ["LO", "NLO", "N2LO", "N3LO"]:
            ei_s, dei_dn_s, _ = gp2d_models[o].predict(n_eval_std, np.full_like(n_eval_std, x_fix))
            e_s = e_fg(n_eval_std, x_fix) + ei_s
            p_s = (n_eval_std**2) * (d_e_fg_dn(n_eval_std, x_fix) + dei_dn_s)
            sl[o] = {"E": e_s, "P": p_s}
        gott_fixed_x_slices[x_tag] = (sl, x_fix)

    gott_beta_exact = {}
    for o in ["NLO", "N2LO", "N3LO"]:
        arr = pub_curves[(o, "beta")]
        xb_o = np.interp(n_eval_std, arr[:, 0], arr[:, 1])
        enuc_o = np.interp(n_eval_std, arr[:, 0], arr[:, 11])
        pnuc_o = np.interp(n_eval_std, arr[:, 0], arr[:, 8])
        pe_o = np.interp(n_eval_std, arr[:, 0], arr[:, 9])
        _, ee_o, _ = electron_thermo(n_eval_std * xb_o)
        gott_beta_exact[o] = {
            "E_nuc": enuc_o,
            "E_tot": enuc_o + ee_o / n_eval_std - xb_o * DM_NP,
            "P_nuc": pnuc_o,
            "P_e": pe_o,
            "P_tot": pnuc_o + pe_o,
            "P_std": np.interp(n_eval_std, arr[:, 0], arr[:, 10]),
            "x_beta": xb_o,
        }
    # For LO beta-eq on Göttling 450 2D grid, solve via gp2d_models["LO"]
    lo_b_e, lo_b_etot, lo_b_p, lo_b_ptot, lo_b_x = [], [], [], [], []
    for nv in n_eval_std:
        def res_lo(xv):
            _, _, dei_dx = gp2d_models["LO"].predict([nv], [xv])
            mue_v, _, _ = electron_thermo(nv * xv)
            return -(float(d_e_fg_dx(nv, xv) + dei_dx[0])) + DM_NP - float(mue_v)
        xb = brentq(res_lo, 1e-5, 0.35, xtol=1e-11)
        ei, dei_dn, _ = gp2d_models["LO"].predict([nv], [xb])
        ev = float(e_fg(nv, xb) + ei[0])
        pn = float((nv**2) * (d_e_fg_dn(nv, xb) + dei_dn[0]))
        _, ee_v, pe_v = electron_thermo(nv * xb)
        lo_b_x.append(xb)
        lo_b_e.append(ev)
        lo_b_etot.append(ev + float(ee_v) / nv - xb * DM_NP)
        lo_b_p.append(pn)
        lo_b_ptot.append(pn + float(pe_v))
    gott_beta_exact["LO"] = {
        "E_nuc": np.array(lo_b_e), "E_tot": np.array(lo_b_etot),
        "P_nuc": np.array(lo_b_p), "P_tot": np.array(lo_b_ptot), "x_beta": np.array(lo_b_x),
    }

    systems_for_ck["x050_450_Gottling"] = (gott_fixed_x_slices["x050_450_Gottling"][0], 0.050, "E", "P")
    systems_for_ck["x075_450_Gottling"] = (gott_fixed_x_slices["x075_450_Gottling"][0], 0.075, "E", "P")
    systems_for_ck["x10_450_Gottling"] = (gott_x10_eos, 0.1, "E", "P")
    systems_for_ck["beta_450_2D_Gottling"] = (gott_beta_exact, "beta", "E_tot", "P_tot")

    for sname, (eos_d, x_spec, ek, pk) in systems_for_ck.items():
        if x_spec == "beta":
            xv_arr = eos_d["N3LO"]["x_beta"]
        else:
            xv_arr = np.full_like(n_eval_std, float(x_spec))
        q600 = kf_eff_mev(n_eval_std, xv_arr) / 600.0
        er = e_ref_bq(n_eval_std)
        pr = p_ref_bq(n_eval_std)
        de = {
            2: eos_d["NLO"][ek] - eos_d["LO"][ek],
            3: eos_d["N2LO"][ek] - eos_d["NLO"][ek],
            4: eos_d["N3LO"][ek] - eos_d["N2LO"][ek],
        }
        dp = {
            2: eos_d["NLO"][pk] - eos_d["LO"][pk],
            3: eos_d["N2LO"][pk] - eos_d["NLO"][pk],
            4: eos_d["N3LO"][pk] - eos_d["N2LO"][pk],
        }
        c_e = {k: de[k] / (er * q600**k) for k in (2, 3, 4)}
        c_p = {k: dp[k] / ((1.0 + 0.5 * k) * pr * q600**k) for k in (2, 3, 4)}
        ndc_dn = {k: n_eval_std * np.gradient(c_e[k], n_eval_std) for k in (2, 3, 4)}
        ck_tables[sname] = {
            k: {
                "Q600": float(q600[idx]),
                "c2_E": float(c_e[2][idx]), "c3_E": float(c_e[3][idx]), "c4_E": float(c_e[4][idx]),
                "c2_P": float(c_p[2][idx]), "c3_P": float(c_p[3][idx]), "c4_P": float(c_p[4][idx]),
                "ndc4_dn": float(ndc_dn[4][idx]),
            }
            for k, idx in idx_eval.items()
        }

    # Bayesian Lambda_b(n_max) trajectories across n_max in {0.16, 0.20, 0.24, 0.28, 0.32}
    n_max_list = [0.16, 0.20, 0.24, 0.28, 0.32]
    lambda_b_trajectories = {}

    for sname, (eos_d, x_spec, ek, pk) in systems_for_ck.items():
        traj = {}
        for nmax in n_max_list:
            m = n_bayes_std <= nmax + 1e-6
            nv = n_bayes_std[m]
            idxs = [int(np.argmin(np.abs(n_eval_std - v))) for v in nv]
            if x_spec == "beta":
                xv_arr = eos_d["N3LO"]["x_beta"][idxs]
                fac_u = 3.0 * PI**2
            else:
                xv_arr = np.full_like(nv, float(x_spec))
                fac_u = 3.0 * PI**2 if x_spec == 0.0 else 1.5 * PI**2
            u_pts = np.cbrt(fac_u * nv)
            kf_v = kf_eff_mev(nv, xv_arr)
            de = {
                2: eos_d["NLO"][ek][idxs] - eos_d["LO"][ek][idxs],
                3: eos_d["N2LO"][ek][idxs] - eos_d["NLO"][ek][idxs],
                4: eos_d["N3LO"][ek][idxs] - eos_d["N2LO"][ek][idxs],
            }
            post = infer_lambda_b_1d(u_pts, de, e_ref_bq(nv), kf_v)
            post["Q_eff_at_nmax"] = float(kf_v[-1] / post["median"])
            traj[f"{nmax:.2f}"] = post
        lambda_b_trajectories[sname] = traj

    # Also infer Lambda_b for SNM fits 2 and 3 at both 450 and 500 (at n_max=0.20 and 0.32) to check fit invariance
    snm_fit_lb = {}
    for lam in [450, 500]:
        snm_fit_lb[str(lam)] = {}
        for fl in ["fit1", "fit2", "fit3"]:
            eos_d = bq_eos_cache[(lam, 4, fl)]["SNM"]
            snm_fit_lb[str(lam)][fl] = {}
            for nmax in [0.20, 0.32]:
                m = n_bayes_std <= nmax + 1e-6
                nv = n_bayes_std[m]
                idxs = [int(np.argmin(np.abs(n_eval_std - v))) for v in nv]
                u_pts = np.cbrt(1.5 * PI**2 * nv)
                de = {
                    2: eos_d["NLO"]["E"][idxs] - eos_d["LO"]["E"][idxs],
                    3: eos_d["N2LO"]["E"][idxs] - eos_d["NLO"]["E"][idxs],
                    4: eos_d["N3LO"]["E"][idxs] - eos_d["N2LO"]["E"][idxs],
                }
                snm_fit_lb[str(lam)][fl][f"{nmax:.2f}"] = infer_lambda_b_1d(
                    u_pts, de, e_ref_bq(nv), kf_eff_mev(nv, 0.5)
                )

    # Full 2D (n, x) Bayesian Lambda_b(n_max) on Göttling's 450 MeV asymmetric matter (all x<=0.5 and neutron-rich x<=0.2)
    lambda_b_2d = {"ErefBQ_allx": {}, "Eref2D_allx": {}, "ErefBQ_xle02": {}}
    for nmax in [0.16, 0.20, 0.24, 0.28, 0.32]:
        m = (n_2d >= 0.079) & (n_2d <= nmax + 1e-6)
        nv = n_2d[m]
        xv = x_2d[m]
        kf_v = kf_eff_mev(nv, xv)
        u_pts = np.cbrt(1.5 * PI**2 * nv)
        de_2d = {
            2: (E_gott["NLO"] - E_gott["LO"])[mask_xle05][m],
            3: (E_gott["N2LO"] - E_gott["NLO"])[mask_xle05][m],
            4: (E_gott["N3LO"] - E_gott["N2LO"])[mask_xle05][m],
        }
        lambda_b_2d["ErefBQ_allx"][f"{nmax:.2f}"] = infer_lambda_b_2d(u_pts, xv, de_2d, e_ref_bq(nv), kf_v)
        lambda_b_2d["Eref2D_allx"][f"{nmax:.2f}"] = infer_lambda_b_2d(u_pts, xv, de_2d, eref_2d[m], kf_v)
        m_nr = m & (x_2d <= 0.201)
        de_nr = {
            2: (E_gott["NLO"] - E_gott["LO"])[mask_xle05][m_nr],
            3: (E_gott["N2LO"] - E_gott["NLO"])[mask_xle05][m_nr],
            4: (E_gott["N3LO"] - E_gott["N2LO"])[mask_xle05][m_nr],
        }
        lambda_b_2d["ErefBQ_xle02"][f"{nmax:.2f}"] = infer_lambda_b_2d(
            np.cbrt(3.0 * PI**2 * n_2d[m_nr]), x_2d[m_nr], de_nr, e_ref_bq(n_2d[m_nr]), kf_eff_mev(n_2d[m_nr], x_2d[m_nr])
        )

    # Benchmark vs Drischler et al. (2020) PRC 102, 054315 on BUQEYE smooth CSV at n <= 0.20 fm^-3
    # Also demonstrate pressure-level inference with vs without (1 + k/2) derivative factor!
    drischler_benchmark = {}
    for lam in [450, 500]:
        for xv, tag in [(0.0, "PNM"), (0.5, "SNM")]:
            sub_sm = df_bq_sm[
                (df_bq_sm["Lambda"] == lam) & (df_bq_sm["Body"] == "NN+3N") & (np.isclose(df_bq_sm["x"], xv))
            ]
            curves_sm = {}
            for ord_n in ["LO", "NLO", "N2LO", "N3LO"]:
                s = sub_sm[sub_sm["OrderEFT"] == ord_n].sort_values("n")
                curves_sm[ord_n] = (s["n"].to_numpy(float), s["total"].to_numpy(float))
            # Sample at Drischler et al. grid n = 0.08, 0.10, ..., 0.20 (and up to 0.32)
            for nmax, tag_n in [(0.20, "le_0p20"), (0.32, "le_0p32")]:
                nv = np.round(np.arange(0.08, nmax + 1e-6, 0.02), 4)
                de = {}
                for k, (o_hi, o_lo) in [(2, ("NLO", "LO")), (3, ("N2LO", "NLO")), (4, ("N3LO", "N2LO"))]:
                    e_hi = np.interp(nv, curves_sm[o_hi][0], curves_sm[o_hi][1])
                    e_lo = np.interp(nv, curves_sm[o_lo][0], curves_sm[o_lo][1])
                    de[k] = e_hi - e_lo
                fac_u = 3.0 * PI**2 if xv == 0.0 else 1.5 * PI**2
                post = infer_lambda_b_1d(np.cbrt(fac_u * nv), de, e_ref_bq(nv), kf_eff_mev(nv, xv))
                drischler_benchmark[f"{tag}_{lam}_{tag_n}"] = post

    # Pressure-level Lambda_b check: with vs without exact (1 + k/2) derivative factor
    eos_p450 = bq_eos_cache[(450, 4, "fit1")]["PNM"]
    eos_s450 = bq_eos_cache[(450, 4, "fit1")]["SNM"]
    dp_pitfall = {}
    for tag, eos_d, xv in [("PNM_450", eos_p450, 0.0), ("SNM_450", eos_s450, 0.5)]:
        nv = n_bayes_std
        idxs = idx_std_in_eval
        fac_u = 3.0 * PI**2 if xv == 0.0 else 1.5 * PI**2
        u_pts = np.cbrt(fac_u * nv)
        kf_v = kf_eff_mev(nv, xv)
        dp = build_delta_p_dict_from_eos(eos_d, idxs)
        dp_pitfall[tag] = {
            "pressure_with_exact_1_plus_k_over_2": infer_lambda_b_1d(
                u_pts, dp, p_ref_bq(nv), kf_v, use_pressure_factor=True
            ),
            "pressure_naive_missing_prefactor": infer_lambda_b_1d(
                u_pts, dp, p_ref_bq(nv), kf_v, use_pressure_factor=False
            ),
        }

    results["module4_bayesian_lambda_b"] = {
        "expansion_coefficients_at_Lb600": ck_tables,
        "lambda_b_trajectories_1d": lambda_b_trajectories,
        "lambda_b_snm_all_fits": snm_fit_lb,
        "lambda_b_2d_gottling": lambda_b_2d,
        "drischler2020_benchmark_buqeye_smooth": drischler_benchmark,
        "pressure_inference_prefactor_check": dp_pitfall,
    }

    # =======================================================================
    # MODULE 5: Quantitative Reliability Ceiling n_rel for N3LO Pressure Band
    # =======================================================================
    # Evaluate 6 diagnostics across n_max in [0.14, 0.32] (step 0.02)
    rel_n_grid = np.round(np.arange(0.14, 0.321, 0.02), 4)
    diagnostics_by_n = {}

    # Prepare dense pressure trajectories for beta_450_2D, beta_450_quad, beta_500_quad, PNM_450/500, SNM_450/500
    # Compute GP truncation bands at both fixed Lambda_b=600 MeV AND inferred Lambda_b(n_max)
    # Smooth CubicSpline for x_beta(n) inside dln_q (avoid piecewise-linear np.interp!)
    cs_xbeta_n3 = CubicSpline(n_eval_std, gott_beta_exact["N3LO"]["x_beta"])

    for nmax in rel_n_grid:
        k_n = f"{nmax:.2f}"
        m_b = n_bayes_std <= nmax + 1e-6
        nv_b = n_bayes_std[m_b]
        idxs_b = [int(np.argmin(np.abs(n_eval_std - v))) for v in nv_b]
        idx_now = int(np.argmin(np.abs(n_eval_std - nmax)))

        # 1. Göttling 2D exact beta-eq (thermodynamically consistent E_tot, P_tot along beta-eq)
        xb_b = gott_beta_exact["N3LO"]["x_beta"][idxs_b]
        kf_beta_b = kf_eff_mev(nv_b, xb_b)
        de_beta = {
            2: gott_beta_exact["NLO"]["E_tot"][idxs_b] - gott_beta_exact["LO"]["E_tot"][idxs_b],
            3: gott_beta_exact["N2LO"]["E_tot"][idxs_b] - gott_beta_exact["NLO"]["E_tot"][idxs_b],
            4: gott_beta_exact["N3LO"]["E_tot"][idxs_b] - gott_beta_exact["N2LO"]["E_tot"][idxs_b],
        }
        u_beta_b = np.cbrt(3.0 * PI**2 * nv_b)
        post_b = infer_lambda_b_1d(u_beta_b, de_beta, e_ref_bq(nv_b), kf_beta_b)
        lb_inf_b = post_b["median"]

        q600_b = kf_beta_b / 600.0
        c600_b = {k: de_beta[k] / (e_ref_bq(nv_b) * q600_b**k) for k in (2, 3, 4)}
        tr_600 = gp_truncation_diagnostics_and_pressure_band(
            nv_b, c600_b, e_ref_bq,
            lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            600.0, kernel="rbf", jitter=1e-4, n_eval=np.array([nmax]), x_val=0.0
        )

        tr_600_m52 = gp_truncation_diagnostics_and_pressure_band(
            nv_b, c600_b, e_ref_bq,
            lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            600.0, kernel="matern52", jitter=1e-4, n_eval=np.array([nmax]), x_val=0.0
        )

        tr_600_rbf_j1e3 = gp_truncation_diagnostics_and_pressure_band(
            nv_b, c600_b, e_ref_bq,
            lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            600.0, kernel="rbf", jitter=1e-3, n_eval=np.array([nmax]), x_val=0.0
        )

        qinf_b = kf_beta_b / lb_inf_b
        cinf_b = {k: de_beta[k] / (e_ref_bq(nv_b) * qinf_b**k) for k in (2, 3, 4)}
        tr_inf = gp_truncation_diagnostics_and_pressure_band(
            nv_b, cinf_b, e_ref_bq,
            lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            lb_inf_b, kernel="rbf", jitter=1e-4, n_eval=np.array([nmax]), x_val=0.0
        )

        tr_inf_m52 = gp_truncation_diagnostics_and_pressure_band(
            nv_b, cinf_b, e_ref_bq,
            lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            lb_inf_b, kernel="matern52", jitter=1e-4, n_eval=np.array([nmax]), x_val=0.0
        )

        # Also fixed-x slices x = 0.050 and x = 0.075 (zero dx_beta/dn contamination!)
        fixed_x_diag = {}
        for x_tag, x_val_f in [("x050_450_Gottling", 0.050), ("x075_450_Gottling", 0.075)]:
            sl_f = gott_fixed_x_slices[x_tag][0]
            de_fx = {
                2: sl_f["NLO"]["E"][idxs_b] - sl_f["LO"]["E"][idxs_b],
                3: sl_f["N2LO"]["E"][idxs_b] - sl_f["NLO"]["E"][idxs_b],
                4: sl_f["N3LO"]["E"][idxs_b] - sl_f["N2LO"]["E"][idxs_b],
            }
            kf_fx = kf_eff_mev(nv_b, x_val_f)
            post_fx = infer_lambda_b_1d(u_beta_b, de_fx, e_ref_bq(nv_b), kf_fx)
            c600_fx = {k: de_fx[k] / (e_ref_bq(nv_b) * (kf_fx / 600.0) ** k) for k in (2, 3, 4)}
            tr_fx = gp_truncation_diagnostics_and_pressure_band(
                nv_b, c600_fx, e_ref_bq, lambda nv, xf=x_val_f: kf_eff_mev(nv, xf),
                600.0, kernel="rbf", jitter=1e-4, n_eval=np.array([nmax]), x_val=0.0
            )
            tr_fx_m52 = gp_truncation_diagnostics_and_pressure_band(
                nv_b, c600_fx, e_ref_bq, lambda nv, xf=x_val_f: kf_eff_mev(nv, xf),
                600.0, kernel="matern52", jitter=1e-4, n_eval=np.array([nmax]), x_val=0.0
            )
            fixed_x_diag[x_tag] = {
                "Lb_med": float(post_fx["median"]),
                "ell_rbf": float(tr_fx["ell"]),
                "MD_per_dof": float(tr_fx["d2_md_per_dof"]),
                "MD_pval": float(tr_fx["p_val_md"]),
                "DPC_max": float(tr_fx["d_pc_max_abs"]),
                "MD_per_dof_matern52": float(tr_fx_m52["d2_md_per_dof"]),
                "MD_pval_matern52": float(tr_fx_m52["p_val_md"]),
                "DPC_max_matern52": float(tr_fx_m52["d_pc_max_abs"]),
            }

        # Published Göttling beta-eq numbers at nmax (P_tot and P_nuc)
        p2_pub = float(gott_beta_exact["N2LO"]["P_nuc"][idx_now])
        p3_pub = float(gott_beta_exact["N3LO"]["P_nuc"][idx_now])
        p2_tot_pub = float(gott_beta_exact["N2LO"]["P_tot"][idx_now])
        p3_tot_pub = float(gott_beta_exact["N3LO"]["P_tot"][idx_now])
        sig2_pub = float(gott_beta_exact["N2LO"]["P_std"][idx_now])
        sig3_pub = float(gott_beta_exact["N3LO"]["P_std"][idx_now])

        # Cutoff discrepancy (500 vs 450) in PNM, SNM, and quadratic beta-eq (BUQEYE MBPT4 fit1)
        p3_pnm_450 = float(bq_eos_cache[(450, 4, "fit1")]["PNM"]["N3LO"]["P"][idx_now])
        p3_pnm_500 = float(bq_eos_cache[(500, 4, "fit1")]["PNM"]["N3LO"]["P"][idx_now])
        p3_snm_450 = float(bq_eos_cache[(450, 4, "fit1")]["SNM"]["N3LO"]["P"][idx_now])
        p3_snm_500 = float(bq_eos_cache[(500, 4, "fit1")]["SNM"]["N3LO"]["P"][idx_now])
        p3_bq_450 = float(bq_eos_cache[(450, 4, "fit1")]["beta_quad"]["N3LO"]["P_nuc"][idx_now])
        p3_bq_500 = float(bq_eos_cache[(500, 4, "fit1")]["beta_quad"]["N3LO"]["P_nuc"][idx_now])
        p2_bq_500 = float(bq_eos_cache[(500, 4, "fit1")]["beta_quad"]["N2LO"]["P_nuc"][idx_now])

        # SNM 450 and 500 GP truncation diagnostics up to nmax
        de_s450 = build_delta_e_dict_from_eos(bq_eos_cache[(450, 4, "fit1")]["SNM"], idxs_b)
        q600_s = kf_eff_mev(nv_b, 0.5) / 600.0
        c600_s450 = {k: de_s450[k] / (e_ref_bq(nv_b) * q600_s**k) for k in (2, 3, 4)}
        tr_s450 = gp_truncation_diagnostics_and_pressure_band(
            nv_b, c600_s450, e_ref_bq, lambda nv: kf_eff_mev(nv, 0.5),
            600.0, n_eval=np.array([nmax]), x_val=0.5
        )

        # PNM 450 and 500 GP truncation diagnostics up to nmax
        de_p500 = build_delta_e_dict_from_eos(bq_eos_cache[(500, 4, "fit1")]["PNM"], idxs_b)
        q600_p = kf_eff_mev(nv_b, 0.0) / 600.0
        c600_p500 = {k: de_p500[k] / (e_ref_bq(nv_b) * q600_p**k) for k in (2, 3, 4)}
        tr_p500 = gp_truncation_diagnostics_and_pressure_band(
            nv_b, c600_p500, e_ref_bq, lambda nv: kf_eff_mev(nv, 0.0),
            600.0, n_eval=np.array([nmax]), x_val=0.0
        )

        # Published 2D exact cs2 = dP_tot / d(eps_nuc + eps_e) at nmax
        arr_b3 = pub_curves[("N3LO", "beta")]
        m_a = (arr_b3[:, 0] >= 0.06) & (arr_b3[:, 0] <= 0.321)
        _, ee_a, _ = electron_thermo(arr_b3[m_a, 0] * arr_b3[m_a, 1])
        cs2_pub_n = float(np.interp(
            nmax, arr_b3[m_a, 0],
            np.gradient(arr_b3[m_a, 8] + arr_b3[m_a, 9], arr_b3[m_a, 0]) / np.gradient(arr_b3[m_a, 2] + ee_a, arr_b3[m_a, 0])
        ))

        diagnostics_by_n[k_n] = {
            "n": float(nmax),
            "n_over_n0": float(nmax / N0),
            "kf_n_MeV": float(kf_beta_b[-1]),
            "Q_at_600": float(kf_beta_b[-1] / 600.0),
            "Lb_inferred_beta2D_MeV": float(lb_inf_b),
            "Lb_inferred_beta2D_ci68": post_b["ci68"],
            "Q_eff_beta2D": float(kf_beta_b[-1] / lb_inf_b),
            "beta2D_ell_RBF_Lb600": float(tr_600["ell"]),
            "beta2D_MD_per_dof_Lb600": float(tr_600["d2_md_per_dof"]),
            "beta2D_MD_pval_Lb600": float(tr_600["p_val_md"]),
            "beta2D_DPC_max_Lb600": float(tr_600["d_pc_max_abs"]),
            "beta2D_ell_Mat52_Lb600": float(tr_600_m52["ell"]),
            "beta2D_MD_per_dof_Mat52_Lb600": float(tr_600_m52["d2_md_per_dof"]),
            "beta2D_MD_pval_Mat52_Lb600": float(tr_600_m52["p_val_md"]),
            "beta2D_DPC_max_Mat52_Lb600": float(tr_600_m52["d_pc_max_abs"]),
            "beta2D_MD_per_dof_RBF_j1e3_Lb600": float(tr_600_rbf_j1e3["d2_md_per_dof"]),
            "beta2D_MD_pval_RBF_j1e3_Lb600": float(tr_600_rbf_j1e3["p_val_md"]),
            "beta2D_DPC_max_RBF_j1e3_Lb600": float(tr_600_rbf_j1e3["d_pc_max_abs"]),
            "beta2D_MD_per_dof_Lbinf": float(tr_inf["d2_md_per_dof"]),
            "beta2D_MD_pval_Lbinf": float(tr_inf["p_val_md"]),
            "beta2D_DPC_max_Lbinf": float(tr_inf["d_pc_max_abs"]),
            "beta2D_MD_per_dof_Mat52_Lbinf": float(tr_inf_m52["d2_md_per_dof"]),
            "beta2D_MD_pval_Mat52_Lbinf": float(tr_inf_m52["p_val_md"]),
            "beta2D_DPC_max_Mat52_Lbinf": float(tr_inf_m52["d_pc_max_abs"]),
            "fixed_x_slices": fixed_x_diag,
            "beta2D_P_N2LO": p2_pub,
            "beta2D_P_N3LO": p3_pub,
            "beta2D_Ptot_N2LO": p2_tot_pub,
            "beta2D_Ptot_N3LO": p3_tot_pub,
            "beta2D_dP_32": p3_pub - p2_pub,
            "beta2D_dPtot_32": p3_tot_pub - p2_tot_pub,
            "beta2D_sigP_N2LO_pub": sig2_pub,
            "beta2D_sigP_N3LO_pub": sig3_pub,
            "beta2D_sigP_N3LO_1DGP_Lb600": float(tr_600["sig_P_N3LO"][0]),
            "beta2D_sigP_N3LO_1DGP_Lbinf": float(tr_inf["sig_P_N3LO"][0]),
            "z32_beta2D_pub": abs(p3_pub - p2_pub) / sig2_pub,
            "z32_beta2D_1DGP_Lb600": abs(p3_tot_pub - p2_tot_pub) / float(tr_600["sig_P_N2LO"][0]),
            "z32_beta2D_1DGP_Lbinf": abs(p3_tot_pub - p2_tot_pub) / float(tr_inf["sig_P_N2LO"][0]),
            "rel_sigP_N3LO_pub_pct": 100.0 * sig3_pub / p3_pub,
            "rel_sigP_N3LO_Lbinf_pct": 100.0 * float(tr_inf["sig_P_N3LO"][0]) / p3_tot_pub,
            "cutoff_diff_PNM_500_minus_450": p3_pnm_500 - p3_pnm_450,
            "cutoff_diff_SNM_500_minus_450": p3_snm_500 - p3_snm_450,
            "cutoff_diff_beta_quad_500_minus_450": p3_bq_500 - p3_bq_450,
            "z_cut_PNM": abs(p3_pnm_500 - p3_pnm_450) / float(tr_p500["sig_P_N3LO"][0]),
            "z_cut_SNM": abs(p3_snm_500 - p3_snm_450) / float(tr_s450["sig_P_N3LO"][0]),
            "z_cut_beta_quad_vs_pub_sig": abs(p3_bq_500 - p3_bq_450) / sig3_pub,
            "SNM450_MD_per_dof_Lb600": float(tr_s450["d2_md_per_dof"]),
            "SNM450_DPC_max_Lb600": float(tr_s450["d_pc_max_abs"]),
            "beta2D_N3LO_cs2_pub": cs2_pub_n,
            "beta500_quad_dP_32": p3_bq_500 - p2_bq_500,
        }

    # Determine exact crossing densities for each reliability criterion (evaluated on high-density onset n >= 0.18 where M >= 6)
    ns_diag = np.array([diagnostics_by_n[f"{nv:.2f}"]["n"] for nv in rel_n_grid])
    def first_crossing(vals, thresh, above=True, n_min=0.14):
        vals = np.asarray(vals, dtype=float)
        for i in range(len(vals)):
            if ns_diag[i] < n_min - 1e-6:
                continue
            cond = (vals[i] >= thresh) if above else (vals[i] <= thresh)
            if cond:
                if i == 0 or ns_diag[i - 1] < n_min - 1e-6:
                    return float(ns_diag[i])
                v0, v1 = vals[i - 1], vals[i]
                if abs(v1 - v0) < 1e-12:
                    return float(ns_diag[i])
                return float(ns_diag[i - 1] + (thresh - v0) / (v1 - v0) * (ns_diag[i] - ns_diag[i - 1]))
        return None

    crossings = {
        "beta2D_N3LO_cs2_peak": float(pub_beta_cs2["N3LO"]["n_peak_cs2"]),
        "Q_eff_beta2D_ge_0p65": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["Q_eff_beta2D"] for nv in rel_n_grid], 0.65, n_min=0.18),
        "Q_eff_beta2D_ge_0p70": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["Q_eff_beta2D"] for nv in rel_n_grid], 0.70, n_min=0.18),
        "DPC_max_beta2D_Lb600_ge_2_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_DPC_max_Lb600"] for nv in rel_n_grid], 2.0, n_min=0.20),
        "DPC_max_beta2D_Lb600_ge_3_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_DPC_max_Lb600"] for nv in rel_n_grid], 3.0, n_min=0.20),
        "MD_pval_beta2D_Lb600_le_0p05_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_MD_pval_Lb600"] for nv in rel_n_grid], 0.05, above=False, n_min=0.20),
        "DPC_max_beta2D_Lbinf_ge_3_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_DPC_max_Lbinf"] for nv in rel_n_grid], 3.0, n_min=0.20),
        "MD_pval_beta2D_Lbinf_le_0p05_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_MD_pval_Lbinf"] for nv in rel_n_grid], 0.05, above=False, n_min=0.20),
        "DPC_max_beta2D_Mat52_Lb600_ge_3_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_DPC_max_Mat52_Lb600"] for nv in rel_n_grid], 3.0, n_min=0.20),
        "MD_pval_beta2D_Mat52_Lb600_le_0p05_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_MD_pval_Mat52_Lb600"] for nv in rel_n_grid], 0.05, above=False, n_min=0.20),
        "DPC_max_beta2D_RBF_j1e3_Lb600_ge_3_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_DPC_max_RBF_j1e3_Lb600"] for nv in rel_n_grid], 3.0, n_min=0.20),
        "MD_pval_beta2D_RBF_j1e3_Lb600_le_0p05_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["beta2D_MD_pval_RBF_j1e3_Lb600"] for nv in rel_n_grid], 0.05, above=False, n_min=0.20),
        "MD_pval_x050_RBF_Lb600_le_0p05_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["fixed_x_slices"]["x050_450_Gottling"]["MD_pval"] for nv in rel_n_grid], 0.05, above=False, n_min=0.20),
        "MD_pval_x075_RBF_Lb600_le_0p05_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["fixed_x_slices"]["x075_450_Gottling"]["MD_pval"] for nv in rel_n_grid], 0.05, above=False, n_min=0.20),
        "rel_sigP_N3LO_Lbinf_ge_25pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_Lbinf_pct"] for nv in rel_n_grid], 25.0, n_min=0.20),
        "rel_sigP_N3LO_Lbinf_ge_50pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_Lbinf_pct"] for nv in rel_n_grid], 50.0, n_min=0.20),
        "rel_sigP_N3LO_pub_ge_35pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_pub_pct"] for nv in rel_n_grid], 35.0, n_min=0.18),
        "rel_sigP_N3LO_pub_ge_50pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_pub_pct"] for nv in rel_n_grid], 50.0, n_min=0.18),
        "z32_beta2D_pub_ge_1sigma": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["z32_beta2D_pub"] for nv in rel_n_grid], 1.0, n_min=0.18),
        "z_cut_PNM_ge_1sigma_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["z_cut_PNM"] for nv in rel_n_grid], 1.0, n_min=0.18),
    }

    # Spectral eigenmode and pivot audit of 1D beta-eq RBF vs Matern-5/2 diagnostics at n_max in {0.20, 0.22, 0.24, 0.26}
    beta2d_eigen_audit = {}
    for nmax_a in [0.20, 0.22, 0.24, 0.26]:
        m_a = n_bayes_std <= nmax_a + 1e-6
        nv_a = n_bayes_std[m_a]
        idxs_a = [int(np.argmin(np.abs(n_eval_std - v))) for v in nv_a]
        xb_a = gott_beta_exact["N3LO"]["x_beta"][idxs_a]
        q6_a = kf_eff_mev(nv_a, xb_a) / 600.0
        de_a = {
            2: gott_beta_exact["NLO"]["E_tot"][idxs_a] - gott_beta_exact["LO"]["E_tot"][idxs_a],
            3: gott_beta_exact["N2LO"]["E_tot"][idxs_a] - gott_beta_exact["NLO"]["E_tot"][idxs_a],
            4: gott_beta_exact["N3LO"]["E_tot"][idxs_a] - gott_beta_exact["N2LO"]["E_tot"][idxs_a],
        }
        c6_a = {k: de_a[k] / (e_ref_bq(nv_a) * q6_a**k) for k in (2, 3, 4)}
        tr_r = gp_truncation_diagnostics_and_pressure_band(
            nv_a, c6_a, e_ref_bq, lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            600.0, kernel="rbf", jitter=1e-4, n_eval=np.array([nmax_a]), x_val=0.0
        )
        tr_m = gp_truncation_diagnostics_and_pressure_band(
            nv_a, c6_a, e_ref_bq, lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            600.0, kernel="matern52", jitter=1e-4, n_eval=np.array([nmax_a]), x_val=0.0
        )
        # Share of D^2_MD from the 3rd- and 4th-largest eigenmodes (quadratic/cubic curvature) vs jitter-floor modes
        mc_r = tr_r["eig_mode_contrib_d2"]
        curv_sum = float(mc_r[-3] + mc_r[-4])
        jitter_sum = float(np.sum(mc_r[:-4]))
        beta2d_eigen_audit[f"{nmax_a:.2f}"] = {
            "rbf_j1e4": {
                "ell": float(tr_r["ell"]),
                "d2_md": float(tr_r["d2_md"]),
                "d2_md_per_dof": float(tr_r["d2_md_per_dof"]),
                "p_val_md": float(tr_r["p_val_md"]),
                "d_pc_max_abs": float(tr_r["d_pc_max_abs"]),
                "peak_dpc_n": float(tr_r["pivot_n_order"][int(np.argmax(np.abs(tr_r["d_pc_pivoted"])))]),
                "eigvals_R": [float(v) for v in tr_r["eigvals_R"]],
                "eig_mode_contrib_d2": [float(v) for v in mc_r],
                "curvature_modes_3_4_sum": curv_sum,
                "curvature_modes_3_4_share_pct": float(100.0 * curv_sum / tr_r["d2_md"]),
                "jitter_floor_modes_sum": jitter_sum,
                "pivot_n_order": [float(v) for v in tr_r["pivot_n_order"]],
                "d_pc_pivoted": [float(v) for v in tr_r["d_pc_pivoted"]],
            },
            "matern52_j1e4": {
                "ell": float(tr_m["ell"]),
                "d2_md": float(tr_m["d2_md"]),
                "d2_md_per_dof": float(tr_m["d2_md_per_dof"]),
                "p_val_md": float(tr_m["p_val_md"]),
                "d_pc_max_abs": float(tr_m["d_pc_max_abs"]),
                "peak_dpc_n": float(tr_m["pivot_n_order"][int(np.argmax(np.abs(tr_m["d_pc_pivoted"])))]),
            },
        }

    # Raw 2D grid MD & Pivoted-Cholesky localization audit directly on Göttling's Coefficients_ErefBQ/2D
    # (comparing BOTH RBF and Matern-5/2 kernels, jitter=1e-3 for raw MC grid points)
    def k2d_mat(u_v, x_v, lu_v, lx_v, kind_v):
        ru = np.abs(u_v[:, None] - u_v[None, :]) / lu_v
        rx = np.abs(x_v[:, None] - x_v[None, :]) / lx_v
        if kind_v == "rbf":
            return np.exp(-0.5 * (ru**2 + rx**2))
        s5u = math.sqrt(5.0) * ru
        s5x = math.sqrt(5.0) * rx
        return ((1.0 + s5u + (5.0 / 3.0) * ru**2) * np.exp(-s5u)) * ((1.0 + s5x + (5.0 / 3.0) * rx**2) * np.exp(-s5x))

    raw_2d_md_audit = {}
    C_bq_raw = {2: cbq[mask_xle05, 3], 3: cbq[mask_xle05, 4], 4: cbq[mask_xle05, 5]}
    C_2d_raw = {2: c2d[:, 3], 3: c2d[:, 4], 4: c2d[:, 5]}
    for tag_2d, xmax_2d, C_raw_use in [
        ("ErefBQ_xle02", 0.201, C_bq_raw),
        ("ErefBQ_xle05", 0.501, C_bq_raw),
        ("Eref2D_xle05", 0.501, C_2d_raw),
    ]:
        raw_2d_md_audit[tag_2d] = {}
        for kind_2d in ["rbf", "matern52"]:
            raw_2d_md_audit[tag_2d][kind_2d] = {}
            for nmax_2d in [0.16, 0.20, 0.24, 0.28, 0.32]:
                m_2 = (n_2d >= 0.079) & (n_2d <= nmax_2d + 1e-6) & (x_2d <= xmax_2d)
                nv_2, xv_2 = n_2d[m_2], x_2d[m_2]
                u_2 = np.cbrt((3.0 if xmax_2d < 0.3 else 1.5) * PI**2 * nv_2)
                nm_2 = len(nv_2)
                best_ll, best_l = -np.inf, (0.5, 0.3)
                for lu in np.geomspace(0.08, 1.5, 16):
                    for lx in np.geomspace(0.08, 1.5, 16):
                        R_2 = k2d_mat(u_2, xv_2, lu, lx, kind_2d) + 1e-3 * np.eye(nm_2)
                        L_2, _ = cho_factor(R_2, lower=True, check_finite=False)
                        ld_2 = 2.0 * np.sum(np.log(np.diag(L_2)))
                        qs_2 = sum(
                            float(np.dot(solve_triangular(L_2, C_raw_use[k][m_2], lower=True),
                                         solve_triangular(L_2, C_raw_use[k][m_2], lower=True)))
                            for k in (2, 3)
                        )
                        nu_2 = 1.0 + 2 * nm_2
                        ll_2 = -0.5 * 2 * ld_2 - 0.5 * nu_2 * math.log(1.0 + qs_2)
                        if ll_2 > best_ll:
                            best_ll, best_l = ll_2, (float(lu), float(lx))
                lu, lx = best_l
                R_2 = k2d_mat(u_2, xv_2, lu, lx, kind_2d) + 1e-3 * np.eye(nm_2)
                L_2, _ = cho_factor(R_2, lower=True, check_finite=False)
                qs_tr2 = sum(
                    float(np.dot(solve_triangular(L_2, C_raw_use[k][m_2], lower=True),
                                 solve_triangular(L_2, C_raw_use[k][m_2], lower=True)))
                    for k in (2, 3)
                )
                nu_tr2 = 1.0 + 2 * nm_2
                cbar2_2 = ((1.0 + qs_tr2) / nu_tr2) * (nu_tr2 / max(nu_tr2 - 2.0, 1.0))
                v4_2 = solve_triangular(L_2, C_raw_use[4][m_2], lower=True)
                d2_2 = float(np.dot(v4_2, v4_2)) / cbar2_2
                # Exact 2D Pivoted Cholesky outlier localization
                A2 = cbar2_2 * R_2.copy()
                perm2 = list(range(nm_2))
                Lp2 = np.zeros((nm_2, nm_2))
                for ii in range(nm_2):
                    piv2 = ii + int(np.argmax(np.diag(A2)[ii:]))
                    if piv2 != ii:
                        A2[[ii, piv2], :] = A2[[piv2, ii], :]
                        A2[:, [ii, piv2]] = A2[:, [piv2, ii]]
                        Lp2[[ii, piv2], :ii] = Lp2[[piv2, ii], :ii]
                        perm2[ii], perm2[piv2] = perm2[piv2], perm2[ii]
                    Lp2[ii, ii] = math.sqrt(max(A2[ii, ii], 1e-15))
                    if ii + 1 < nm_2:
                        Lp2[ii + 1:, ii] = A2[ii + 1:, ii] / Lp2[ii, ii]
                        A2[ii + 1:, ii + 1:] -= np.outer(Lp2[ii + 1:, ii], Lp2[ii + 1:, ii])
                d_pc2 = solve_triangular(Lp2, C_raw_use[4][m_2][perm2], lower=True)
                imax2 = int(np.argmax(np.abs(d_pc2)))
                orig2 = perm2[imax2]
                raw_2d_md_audit[tag_2d][kind_2d][f"{nmax_2d:.2f}"] = {
                    "M": int(nm_2), "lu": lu, "lx": lx, "cbar": math.sqrt(cbar2_2),
                    "MD_per_dof": float(d2_2 / nm_2), "MD_pval": float(1.0 - chi2.cdf(d2_2, df=nm_2)),
                    "peak_DPC": float(d_pc2[imax2]), "peak_DPC_abs": float(abs(d_pc2[imax2])),
                    "peak_DPC_n": float(nv_2[orig2]), "peak_DPC_x": float(xv_2[orig2]),
                }

    results["module5_reliability_ceiling"] = {
        "diagnostics_by_density": diagnostics_by_n,
        "criterion_crossings_fm3": crossings,
        "beta2d_rbf_vs_matern52_eigenmode_audit": beta2d_eigen_audit,
        "raw_2d_grid_md_audit": raw_2d_md_audit,
    }

    # =======================================================================
    # MODULE 6: Exhaustive Convergence & Sensitivity Studies
    # (Including One Finer Resolution Beyond What Is Relied On)
    # =======================================================================
    conv = {}

    # 6a. Density grid spacing convergence: Delta n = 0.04 -> 0.02 (relied-on) -> 0.01 (finer verification)
    # Test both RBF (jitter=1e-4) and Matern-5/2 (jitter=1e-5, better conditioned at fine spacing!)
    conv["density_grid_spacing"] = {}
    conv["density_grid_spacing_matern52_j1e5"] = {}
    for sname, eos_d, xv in [
        ("PNM_450", bq_eos_cache[(450, 4, "fit1")]["PNM"], 0.0),
        ("PNM_500", bq_eos_cache[(500, 4, "fit1")]["PNM"], 0.0),
        ("SNM_450", bq_eos_cache[(450, 4, "fit1")]["SNM"], 0.5),
        ("SNM_500", bq_eos_cache[(500, 4, "fit1")]["SNM"], 0.5),
        ("beta_450_2D", gott_beta_exact, "beta"),
    ]:
        conv["density_grid_spacing"][sname] = {}
        conv["density_grid_spacing_matern52_j1e5"][sname] = {}
        ek = "E_tot" if xv == "beta" else "E"
        for dn in [0.04, 0.02, 0.01]:
            nv = np.round(np.arange(0.08, 0.321, dn), 4)
            idxs = [int(np.argmin(np.abs(n_eval_std - v))) for v in nv]
            xv_arr = eos_d["N3LO"]["x_beta"][idxs] if xv == "beta" else np.full_like(nv, float(xv))
            fac_u = 3.0 * PI**2 if (xv == 0.0 or xv == "beta") else 1.5 * PI**2
            de = {
                2: eos_d["NLO"][ek][idxs] - eos_d["LO"][ek][idxs],
                3: eos_d["N2LO"][ek][idxs] - eos_d["NLO"][ek][idxs],
                4: eos_d["N3LO"][ek][idxs] - eos_d["N2LO"][ek][idxs],
            }
            conv["density_grid_spacing"][sname][f"dn_{dn:.2f}"] = infer_lambda_b_1d(
                np.cbrt(fac_u * nv), de, e_ref_bq(nv), kf_eff_mev(nv, xv_arr)
            )
            conv["density_grid_spacing_matern52_j1e5"][sname][f"dn_{dn:.2f}"] = infer_lambda_b_1d(
                np.cbrt(fac_u * nv), de, e_ref_bq(nv), kf_eff_mev(nv, xv_arr), kernel="matern52", jitter=1e-5
            )

    # 6b. Quadrature grid convergence: (60,20) -> (120,40) [relied-on] -> (240,80) [finer]
    conv["quadrature_grid"] = {}
    eos_ref = bq_eos_cache[(450, 4, "fit1")]["SNM"]
    de_ref = build_delta_e_dict_from_eos(eos_ref, idx_std_in_eval)
    u_ref = np.cbrt(1.5 * PI**2 * n_bayes_std)
    kf_ref = kf_eff_mev(n_bayes_std, 0.5)
    for nlb, nell in [(60, 20), (120, 40), (240, 80)]:
        u_span = float(np.max(u_ref) - np.min(u_ref))
        lbg = np.linspace(220.0, 1000.0, nlb)
        ellg = np.geomspace(max(0.08 * u_span, 0.03), max(3.5 * u_span, 0.6), nell)
        conv["quadrature_grid"][f"{nlb}x{nell}"] = infer_lambda_b_1d(
            u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, lb_grid=lbg, ell_grid=ellg
        )

    # 6c. GP Kernel sensitivity: RBF vs Matern-5/2 vs Matern-3/2
    conv["kernel_sensitivity"] = {}
    for sname, eos_d, xv in [
        ("PNM_450", bq_eos_cache[(450, 4, "fit1")]["PNM"], 0.0),
        ("SNM_450", bq_eos_cache[(450, 4, "fit1")]["SNM"], 0.5),
        ("SNM_500", bq_eos_cache[(500, 4, "fit1")]["SNM"], 0.5),
        ("beta_450_2D", gott_beta_exact, "beta"),
    ]:
        conv["kernel_sensitivity"][sname] = {}
        ek = "E_tot" if xv == "beta" else "E"
        xv_arr = eos_d["N3LO"]["x_beta"][idx_std_in_eval] if xv == "beta" else np.full_like(n_bayes_std, float(xv))
        fac_u = 3.0 * PI**2 if (xv == 0.0 or xv == "beta") else 1.5 * PI**2
        de = {
            2: eos_d["NLO"][ek][idx_std_in_eval] - eos_d["LO"][ek][idx_std_in_eval],
            3: eos_d["N2LO"][ek][idx_std_in_eval] - eos_d["NLO"][ek][idx_std_in_eval],
            4: eos_d["N3LO"][ek][idx_std_in_eval] - eos_d["N2LO"][ek][idx_std_in_eval],
        }
        for kern in ["rbf", "matern52", "matern32"]:
            conv["kernel_sensitivity"][sname][kern] = infer_lambda_b_1d(
                np.cbrt(fac_u * n_bayes_std), de, e_ref_bq(n_bayes_std), kf_eff_mev(n_bayes_std, xv_arr), kernel=kern
            )

    # 6d. Prior, jitter, reference scale, momentum-scale invariance, and raw vs smooth MC noise pitfall
    conv["prior_and_jitter_sensitivity_SNM450"] = {
        "nu0_1_uniform_j1e4": infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, nu0=1.0, jitter=1e-4, lb_prior="uniform"),
        "nu0_5_uniform_j1e4": infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, nu0=5.0, jitter=1e-4, lb_prior="uniform"),
        "nu0_10_uniform_j1e4": infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, nu0=10.0, jitter=1e-4, lb_prior="uniform"),
        "nu0_1_gauss600_150": infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, nu0=1.0, jitter=1e-4, lb_prior="gaussian_600_150"),
        "nu0_1_jeffreys": infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, nu0=1.0, jitter=1e-4, lb_prior="jeffreys"),
        "jitter_1e5": infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, nu0=1.0, jitter=1e-5),
        "jitter_1e3": infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_ref, nu0=1.0, jitter=1e-3),
        "Eref_FG": infer_lambda_b_1d(u_ref, de_ref, e_fg(n_bayes_std, 0.5), kf_ref, nu0=1.0, jitter=1e-4),
    }

    # Momentum scale invariance test: p = k_F vs p_rms = sqrt(3/5) k_F
    post_kf = infer_lambda_b_1d(u_ref, de_ref, e_ref_bq(n_bayes_std), kf_eff_mev(n_bayes_std, 0.5, mode="max"))
    post_rms = infer_lambda_b_1d(
        u_ref, de_ref, e_ref_bq(n_bayes_std), kf_eff_mev(n_bayes_std, 0.5, mode="rms"),
        lb_grid=np.linspace(170.0, 780.0, 120)
    )
    conv["momentum_scale_invariance_SNM450"] = {
        "Lb_max_kF_MeV": post_kf["median"],
        "Lb_rms_MeV": post_rms["median"],
        "ratio_Lb_rms_over_kF": post_rms["median"] / post_kf["median"],
        "exact_sqrt_3_over_5": math.sqrt(0.6),
        "Q_eff_max_kF_at_2n0": float(kf_eff_mev(0.32, 0.5, mode="max") / post_kf["median"]),
        "Q_eff_rms_at_2n0": float(kf_eff_mev(0.32, 0.5, mode="rms") / post_rms["median"]),
    }

    # Raw (unsmoothed MC) vs Smooth BUQEYE data pitfall test (SNM 450, n = 0.08..0.32, dn = 0.02)
    raw_curves = {}
    for ord_n, fid in [("LO", 1), ("NLO", 2), ("N2LO", 1), ("N3LO", 7)]:
        nv_r, ev_r = get_buqeye_curve(450, "NN+3N", ord_n, 0.5, fid, mbpt_ord=4)
        raw_curves[ord_n] = np.interp(n_bayes_std, nv_r, ev_r)
    de_raw = {2: raw_curves["NLO"] - raw_curves["LO"], 3: raw_curves["N2LO"] - raw_curves["NLO"], 4: raw_curves["N3LO"] - raw_curves["N2LO"]}
    conv["raw_mc_vs_smooth_pitfall_SNM450"] = {
        "raw_MC_jitter_1e5": infer_lambda_b_1d(u_ref, de_raw, e_ref_bq(n_bayes_std), kf_ref, jitter=1e-5),
        "raw_MC_jitter_1e4": infer_lambda_b_1d(u_ref, de_raw, e_ref_bq(n_bayes_std), kf_ref, jitter=1e-4),
        "raw_MC_jitter_1e3": infer_lambda_b_1d(u_ref, de_raw, e_ref_bq(n_bayes_std), kf_ref, jitter=1e-3),
        "GP_smoothed_jitter_1e4": post_kf,
    }

    # 2D GP emulator nugget convergence on Göttling N3LO beta-eq (sigma_n = 50 -> 20 -> 10 keV)
    conv["emulator_2d_nugget_convergence"] = {}
    arr_b3_pub = pub_curves[("N3LO", "beta")]
    p_pub_chk = np.interp(n_check_grid, arr_b3_pub[:, 0], arr_b3_pub[:, 8])
    for sn_kev in [50.0, 20.0, 10.0]:
        gp_tmp = SmoothGP2D(n_cbq, x_cbq, E_gott["N3LO"] - e_fg(n_cbq, x_cbq), noise_std=sn_kev * 1e-3)
        p_tmp = []
        for nv in n_check_grid:
            def rfn(xv):
                _, _, dei_dx = gp_tmp.predict([nv], [xv])
                mue_v, _, _ = electron_thermo(nv * xv)
                return -(float(d_e_fg_dx(nv, xv) + dei_dx[0])) + DM_NP - float(mue_v)
            xb = brentq(rfn, 1e-5, 0.35, xtol=1e-11)
            _, dei_dn, _ = gp_tmp.predict([nv], [xb])
            p_tmp.append(float((nv**2) * (d_e_fg_dn(nv, xb) + dei_dn[0])))
        p_tmp = np.array(p_tmp)
        conv["emulator_2d_nugget_convergence"][f"sigma_{int(sn_kev)}keV"] = {
            "P_nuc_at_0.32": float(p_tmp[-1]),
            "P_nuc_rms_vs_pub": float(np.sqrt(np.mean((p_tmp - p_pub_chk) ** 2))),
        }

    # 6e. Grid-spacing audit of 1D beta-eq MD/DPC (dn = 0.04 vs 0.02 vs 0.01) for RBF and Matern-5/2
    conv["beta2D_md_grid_spacing_audit"] = {}
    for dn_m in [0.04, 0.02, 0.01]:
        conv["beta2D_md_grid_spacing_audit"][f"dn_{dn_m:.2f}"] = {}
        for nmax_m in [0.20, 0.24, 0.28, 0.32]:
            nv_m = np.round(np.arange(0.08, nmax_m + 1e-6, dn_m), 4)
            idxs_m = [int(np.argmin(np.abs(n_eval_std - v))) for v in nv_m]
            xb_m = gott_beta_exact["N3LO"]["x_beta"][idxs_m]
            q6_m = kf_eff_mev(nv_m, xb_m) / 600.0
            de_m = {
                2: gott_beta_exact["NLO"]["E_tot"][idxs_m] - gott_beta_exact["LO"]["E_tot"][idxs_m],
                3: gott_beta_exact["N2LO"]["E_tot"][idxs_m] - gott_beta_exact["NLO"]["E_tot"][idxs_m],
                4: gott_beta_exact["N3LO"]["E_tot"][idxs_m] - gott_beta_exact["N2LO"]["E_tot"][idxs_m],
            }
            c6_m = {k: de_m[k] / (e_ref_bq(nv_m) * q6_m**k) for k in (2, 3, 4)}
            tr_mr = gp_truncation_diagnostics_and_pressure_band(
                nv_m, c6_m, e_ref_bq, lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
                600.0, kernel="rbf", jitter=1e-4, n_eval=np.array([nmax_m]), x_val=0.0
            )
            tr_mm = gp_truncation_diagnostics_and_pressure_band(
                nv_m, c6_m, e_ref_bq, lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
                600.0, kernel="matern52", jitter=1e-4, n_eval=np.array([nmax_m]), x_val=0.0
            )
            conv["beta2D_md_grid_spacing_audit"][f"dn_{dn_m:.2f}"][f"{nmax_m:.2f}"] = {
                "M": int(len(nv_m)),
                "rbf_MD_per_dof": float(tr_mr["d2_md_per_dof"]),
                "rbf_MD_pval": float(tr_mr["p_val_md"]),
                "rbf_DPC_max": float(tr_mr["d_pc_max_abs"]),
                "matern52_MD_per_dof": float(tr_mm["d2_md_per_dof"]),
                "matern52_MD_pval": float(tr_mm["p_val_md"]),
                "matern52_DPC_max": float(tr_mm["d_pc_max_abs"]),
            }

    # =======================================================================
    # MODULE 7: First-Principles Regulated Chiral 3N Hartree-Fock Dissection
    # (Benchmarked to <0.01% vs BUQEYE across all fits & cutoffs; exact
    #  charge-composition [nnn+ppp vs nnp+npp] and projector-based total-isospin
    #  [T=3/2 vs T=1/2] non-quadratic residuals & subleading N3LO 3N isolation)
    # =======================================================================
    sobol_17 = make_sobol_3n_vecs(m=17, seed=12345)
    hf3_basis_cache = {}
    def get_hf3_basis(nv_q, xv_q, lam_q):
        key = (round(float(nv_q), 4), round(float(xv_q), 4), lam_q)
        if key not in hf3_basis_cache:
            hf3_basis_cache[key] = hf_3n_basis_at_nx(nv_q, xv_q, lam_q, sobol_17)
        return hf3_basis_cache[key]

    def bq_hf3_curve(lam_q, ord_q, xv_q, fid_q):
        s3 = df_bq[(df_bq["Lambda"] == lam_q) & (df_bq["Body"] == "NN+3N") & (df_bq["OrderEFT"] == ord_q) & (np.isclose(df_bq["x"], xv_q)) & (df_bq["fit"] == fid_q)].sort_values("n")
        s2 = df_bq[(df_bq["Lambda"] == lam_q) & (df_bq["Body"] == "NN-only") & (df_bq["OrderEFT"] == ord_q) & (np.isclose(df_bq["x"], xv_q)) & (df_bq["fit"] == fid_q)].sort_values("n")
        return s3["n"].to_numpy(float), s3["HF"].to_numpy(float) - s2["HF"].to_numpy(float)

    def bq_hf_nn_curve(lam_q, ord_q, xv_q, fid_q):
        s2 = df_bq[(df_bq["Lambda"] == lam_q) & (df_bq["Body"] == "NN-only") & (df_bq["OrderEFT"] == ord_q) & (np.isclose(df_bq["x"], xv_q)) & (df_bq["fit"] == fid_q)].sort_values("n")
        return s2["n"].to_numpy(float), s2["HF"].to_numpy(float)

    # 7a. Benchmark vs BUQEYE N2LO HF_3N across all 6 Hamiltonians + N3LO (cD, cE) fit differences
    hf3_bench = {"N2LO_all_fits": {}, "N3LO_cD_cE_fit_diffs": {}}
    max_n2lo_bench_rel_pct = 0.0
    for lam_b, xv_b, tag_b, fid_b, cD_b, cE_b in [
        (450, 0.0, "PNM_fit1", 1, 2.25, 0.0701),
        (450, 0.5, "SNM_fit1", 1, 2.25, 0.0701),
        (450, 0.5, "SNM_fit2", 2, 2.50, 0.102375),
        (450, 0.5, "SNM_fit3", 3, 2.75, 0.134237),
        (500, 0.0, "PNM_fit4", 4, -1.75, -0.64084),
        (500, 0.5, "SNM_fit4", 4, -1.75, -0.64084),
        (500, 0.5, "SNM_fit5", 5, -1.50, -0.612781),
        (500, 0.5, "SNM_fit6", 6, -1.25, -0.585532),
    ]:
        nv_bq, hf_bq = bq_hf3_curve(lam_b, "N2LO", xv_b, fid_b)
        entry = {}
        for nd in [0.16, 0.24, 0.32]:
            b_nd = get_hf3_basis(nd, xv_b, lam_b)
            e_calc = hf_3n_combine(*b_nd, -0.74, -3.61, 2.44, cD_b, cE_b)[0]
            e_ref = float(np.interp(nd, nv_bq, hf_bq))
            rel_pct = 100.0 * (e_calc - e_ref) / e_ref
            max_n2lo_bench_rel_pct = max(max_n2lo_bench_rel_pct, abs(rel_pct))
            entry[f"{nd:.2f}"] = {"calc_MeV": e_calc, "buqeye_MeV": e_ref, "rel_diff_pct": rel_pct}
        hf3_bench["N2LO_all_fits"][f"EMN{lam_b}_{tag_b}"] = entry
    hf3_bench["max_N2LO_rel_err_pct"] = max_n2lo_bench_rel_pct
    assert max_n2lo_bench_rel_pct < 0.05

    for lam_b, f_a, f_b, dcD, dcE in [
        (450, 7, 8, 0.25, -1.28313 - (-1.32101)),
        (500, 10, 11, 0.25, -2.18664 - (-2.22241)),
    ]:
        nv_a, hf_a = bq_hf3_curve(lam_b, "N3LO", 0.5, f_a)
        nv_b, hf_b = bq_hf3_curve(lam_b, "N3LO", 0.5, f_b)
        entry = {}
        for nd in [0.16, 0.24, 0.32]:
            b_nd = get_hf3_basis(nd, 0.5, lam_b)
            d_calc = hf_3n_combine(*b_nd, 0.0, 0.0, 0.0, dcD, dcE)[0]
            d_ref = float(np.interp(nd, nv_b, hf_b) - np.interp(nd, nv_a, hf_a))
            entry[f"{nd:.2f}"] = {"calc_MeV": d_calc, "buqeye_MeV": d_ref, "rel_diff_pct": 100.0 * (d_calc - d_ref) / d_ref}
        hf3_bench["N3LO_cD_cE_fit_diffs"][f"EMN{lam_b}_fit{f_b}_minus_fit{f_a}"] = entry

    # 7b. Exact N2LO PNM cutoff stiffening by operator (c1 vs c3; 450 vs 500 vs unregulated)
    pnm_n2lo_cut = {}
    for lec_k, lec_v in [("c1", -0.74), ("c3", -3.61)]:
        row = {}
        for tag_l, lam_l in [("450", 450), ("500", 500), ("unreg", None)]:
            ch_like_lo = get_hf3_basis(0.30, 0.0, lam_l)[0]
            ch_like_hi = get_hf3_basis(0.34, 0.0, lam_l)[0]
            row[f"P_2n0_{tag_l}"] = (0.32**2) * (ch_like_hi[lec_k] - ch_like_lo[lec_k]) / 0.04 * lec_v
        row["shift_500_minus_450"] = row["P_2n0_500"] - row["P_2n0_450"]
        pnm_n2lo_cut[lec_k] = row

    # 7c. Isolation of Subleading N3LO 3N HF energies & pressures + NN HF endpoint shifts
    subleading_n3lo_hf = {}
    nn_hf_endpoints = {}
    for lam_b, f2_b, f3_b, cD2, cE2, cD3, cE3 in [
        (450, 1, 7, 2.25, 0.0701, 0.0, -1.32101),
        (500, 4, 10, -1.75, -0.64084, -3.0, -2.22241),
    ]:
        subleading_n3lo_hf[str(lam_b)] = {}
        nn_hf_endpoints[str(lam_b)] = {}
        for xv_b, tag_x in [(0.0, "PNM"), (0.5, "SNM")]:
            nv_3, hf_3 = bq_hf3_curve(lam_b, "N3LO", xv_b, f3_b)
            nv_nn2, hf_nn2 = bq_hf_nn_curve(lam_b, "N2LO", xv_b, f2_b)
            nv_nn3, hf_nn3 = bq_hf_nn_curve(lam_b, "N3LO", xv_b, f3_b)
            nn_hf_endpoints[str(lam_b)][tag_x] = {
                f"{nd:.2f}": {
                    "E_HF_NN_N2LO_MeV": float(np.interp(nd, nv_nn2, hf_nn2)),
                    "E_HF_NN_N3LO_MeV": float(np.interp(nd, nv_nn3, hf_nn3)),
                    "dE_HF_NN_N3_minus_N2_MeV": float(np.interp(nd, nv_nn3, hf_nn3) - np.interp(nd, nv_nn2, hf_nn2)),
                }
                for nd in [0.16, 0.24, 0.32]
            }
            e_sub_d, e_lead_d = {}, {}
            for nd in [0.16, 0.24, 0.30, 0.32, 0.34]:
                b_nd = get_hf3_basis(nd, xv_b, lam_b)
                e_n3_lead, _, _, _, _, by_lec_3 = hf_3n_combine(*b_nd, -1.07, -5.32, 3.56, cD3, cE3)
                e_dlec = hf_3n_combine(*b_nd, -0.33, -1.71, 1.12, cD3 - cD2, cE3 - cE2)[0]
                e_bq3 = float(np.interp(nd, nv_3, hf_3))
                e_sub_d[nd] = e_bq3 - e_n3_lead
                e_lead_d[nd] = e_dlec
                if nd == 0.32:
                    e_bq3_32, e_n3_lead_32, by_lec_32 = e_bq3, e_n3_lead, by_lec_3
            p_sub_32 = (0.32**2) * (e_sub_d[0.34] - e_sub_d[0.30]) / 0.04
            p_lead_32 = (0.32**2) * (e_lead_d[0.34] - e_lead_d[0.30]) / 0.04
            subleading_n3lo_hf[str(lam_b)][tag_x] = {
                "E_buqeye_N3LO_HF3N_2n0": e_bq3_32,
                "E_leading_N3LO_LECs_2n0": e_n3_lead_32,
                "E_leading_N3LO_LECs_by_LEC_2n0": by_lec_32,
                "E_subleading_N3LO_3N": {"0.16": e_sub_d[0.16], "0.24": e_sub_d[0.24], "0.32": e_sub_d[0.32]},
                "dE_leading_LEC_shift_N3_minus_N2": {"0.16": e_lead_d[0.16], "0.24": e_lead_d[0.24], "0.32": e_lead_d[0.32]},
                "P_subleading_N3LO_3N_2n0": p_sub_32,
                "dP_leading_LEC_shift_2n0": p_lead_32,
                "dP_HF3N_total_FD_2n0": p_sub_32 + p_lead_32,
            }

    # 7d. Exact regulated asymmetric-matter HF 3N non-quadratic residuals across x = 0..0.5 at 2n0
    xs_hf = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    hf3_nonquad = {}
    for lbl_q, lam_q, c1_q, c3_q, c4_q, cD_q, cE_q in [
        ("N2LO_EMN450_fit1", 450, -0.74, -3.61, 2.44, 2.25, 0.0701),
        ("N2LO_EMN500_fit4", 500, -0.74, -3.61, 2.44, -1.75, -0.64084),
        ("N2LO_unreg_fit1", None, -0.74, -3.61, 2.44, 2.25, 0.0701),
        ("N3LO_LECs_EMN450_fit7", 450, -1.07, -5.32, 3.56, 0.0, -1.32101),
        ("N3LO_LECs_EMN500_fit10", 500, -1.07, -5.32, 3.56, -3.0, -2.22241),
        ("dLEC_N3_minus_N2_EMN450", 450, -0.33, -1.71, 1.12, -2.25, -1.32101 - 0.0701),
        ("dLEC_N3_minus_N2_EMN500", 500, -0.33, -1.71, 1.12, -1.25, -2.22241 - (-0.64084)),
    ]:
        et, e_lk, e_mx, e_t32, e_t12 = [], [], [], [], []
        by_l = {k: [] for k in ["c1", "c3", "c4", "cD", "cE"]}
        for xv_q in xs_hf:
            b_q = get_hf3_basis(0.32, xv_q, lam_q)
            tot_q, lk_q, mx_q, t32_q, t12_q, bl_q = hf_3n_combine(*b_q, c1_q, c3_q, c4_q, cD_q, cE_q)
            et.append(tot_q); e_lk.append(lk_q); e_mx.append(mx_q); e_t32.append(t32_q); e_t12.append(t12_q)
            for k in by_l:
                by_l[k].append(bl_q[k])
        et, e_lk, e_mx, e_t32, e_t12 = map(np.array, (et, e_lk, e_mx, e_t32, e_t12))
        nq_fn = lambda arr: arr - (arr[-1] + (arr[0] - arr[-1]) * ((1.0 - 2.0 * xs_hf) ** 2))
        nq_tot, nq_lk, nq_mx, nq_t32, nq_t12 = map(nq_fn, (et, e_lk, e_mx, e_t32, e_t12))
        # Pressure of non-quadratic term at x=0.1 via centered FD (0.30, 0.34)
        nq_x01_by_n = {}
        for nd_fd in [0.30, 0.34]:
            vals_fd = [hf_3n_combine(*get_hf3_basis(nd_fd, xv_fd, lam_q), c1_q, c3_q, c4_q, cD_q, cE_q)[0] for xv_fd in [0.0, 0.1, 0.5]]
            nq_x01_by_n[nd_fd] = vals_fd[1] - (vals_fd[2] + (vals_fd[0] - vals_fd[2]) * 0.64)
        p_nq_x01 = (0.32**2) * (nq_x01_by_n[0.34] - nq_x01_by_n[0.30]) / 0.04
        hf3_nonquad[lbl_q] = {
            "E_HF_2n0_by_x": {f"{xv_q:.1f}": float(et[j]) for j, xv_q in enumerate(xs_hf)},
            "dE_nq_2n0_by_x": {f"{xv_q:.1f}": float(nq_tot[j]) for j, xv_q in enumerate(xs_hf)},
            "dE_nq_x01_tot": float(nq_tot[1]),
            "dE_nq_x01_charge_nnn_ppp": float(nq_lk[1]),
            "dE_nq_x01_charge_nnp_npp": float(nq_mx[1]),
            "dE_nq_x01_isospin_T32": float(nq_t32[1]),
            "dE_nq_x01_isospin_T12": float(nq_t12[1]),
            "dE_nq_x01_by_LEC": {k: float(nq_fn(np.array(v))[1]) for k, v in by_l.items()},
            "dP_nq_x01_2n0": float(p_nq_x01),
        }

    # 7e. ALL FIVE subleading N3LO 3N topologies: long-range (2pi, 2pi-1pi, pion-ring)
    #     + short-range (2pi-cont) + relativistic (1/M) [BEKM I (2008) & BEKM II (2011)]
    ring_groups = _build_ring_trace_groups()
    weights_2c = _build_2picont_trace_weights()
    weights_1m = _build_1m_trace_weights()
    quad_ring_7 = _make_tri_quad(7)
    sobol_13 = make_sobol_3n_vecs(m=13, seed=2026)

    # EMN CS, CT from DHS_hamiltonians_2017.par [fm^2]
    emn_cs_ct = {
        "450": (-4.59935, -0.0101239),
        "500": (-4.78327, -0.16328),
        "unreg": (-4.59935, -0.0101239),  # EMN 450 contacts for unregulated comparison
    }

    dc1_bekm = -((GA**2) * MPI / (64.0 * PI * FPI**2)) * 1000.0
    dc3_bekm = +((GA**4) * MPI / (16.0 * PI * FPI**2)) * 1000.0
    dc4_bekm = -dc3_bekm
    sub_cache = {}
    def get_sub_nx(nv_q, xv_q, lam_q):
        key = (round(float(nv_q), 4), round(float(xv_q), 4), lam_q)
        if key not in sub_cache:
            s_lk, s_mx, s_t32, s_t12 = hf_3n_n3lo_sub_at_nx(nv_q, xv_q, lam_q, sobol_17)
            b_q = get_hf3_basis(nv_q, xv_q, lam_q)
            _, dc_lk, dc_mx, dc_t32, dc_t12, _ = hf_3n_combine(*b_q, dc1_bekm, dc3_bekm, dc4_bekm, 0.0, 0.0)
            sub_cache[key] = {
                "v2pi_like": dc_lk + s_lk["v2pi_g20"], "v2pi_mix": dc_mx + s_mx["v2pi_g20"],
                "v2pi_T32": dc_t32 + s_t32["v2pi_g20"], "v2pi_T12": dc_t12 + s_t12["v2pi_g20"],
                "v2pi1pi_like": s_lk["v2pi1pi"], "v2pi1pi_mix": s_mx["v2pi1pi"],
                "v2pi1pi_T32": s_t32["v2pi1pi"], "v2pi1pi_T12": s_t12["v2pi1pi"],
            }
        return sub_cache[key]

    sub_asym = {
        "bekm_delta_ci_GeVinv": {"dc1": dc1_bekm, "dc3": dc3_bekm, "dc4": dc4_bekm},
        "krueger_n0_benchmarks": {},
        "at_2n0_x01": {},
        "complete_5topo_closure_vs_buqeye_and_alp": {},
    }
    for nd_k in [0.16, 0.17]:
        d_pnm_k = get_sub_nx(nd_k, 0.0, 450)
        d_snm_k = get_sub_nx(nd_k, 0.5, 450)
        r_pnm_k = hf_3n_ring_at_nx(nd_k, 0.0, 450, sobol_13, quad_ring_7, ring_groups)[0]
        r_snm_k = hf_3n_ring_at_nx(nd_k, 0.5, 450, sobol_13, quad_ring_7, ring_groups)[0]
        # Krueger et al. (2013) Table I EGM 450/500 (C_S=-4.19, C_T=-0.45, b8=1/4, b9=0) and EM 500 (C_T=+0.22)
        c2_pnm_egm = hf_3n_2picont_at_nx(nd_k, 0.0, 450, -0.45, sobol_17, weights_2c)[0]
        c2_snm_egm = hf_3n_2picont_at_nx(nd_k, 0.5, 450, -0.45, sobol_17, weights_2c)[0]
        c2_snm_em = hf_3n_2picont_at_nx(nd_k, 0.5, 450, +0.22, sobol_17, weights_2c)[0]
        r1m_pnm_egm = hf_3n_1m_at_nx(nd_k, 0.0, 450, 0.25, 0.0, -4.19, -0.45, sobol_17, weights_1m)[0]
        r1m_snm_egm = hf_3n_1m_at_nx(nd_k, 0.5, 450, 0.25, 0.0, -4.19, -0.45, sobol_17, weights_1m)[0]
        sub_asym["krueger_n0_benchmarks"][f"n_{nd_k:.2f}_Lam450"] = {
            "PNM_V2pi_MeV": d_pnm_k["v2pi_like"] + d_pnm_k["v2pi_mix"],
            "SNM_V2pi_MeV": d_snm_k["v2pi_like"] + d_snm_k["v2pi_mix"],
            "PNM_V2pi1pi_MeV": d_pnm_k["v2pi1pi_like"] + d_pnm_k["v2pi1pi_mix"],
            "SNM_V2pi1pi_MeV": d_snm_k["v2pi1pi_like"] + d_snm_k["v2pi1pi_mix"],
            "PNM_Vring_MeV": r_pnm_k,
            "SNM_Vring_MeV": r_snm_k,
            "PNM_V2picont_EGM450_500_MeV": c2_pnm_egm,
            "SNM_V2picont_EGM450_500_MeV": c2_snm_egm,
            "SNM_V2picont_EM500_MeV": c2_snm_em,
            "PNM_V1M_EGM450_500_b9_0_MeV": r1m_pnm_egm,
            "SNM_V1M_EGM450_500_b9_0_MeV": r1m_snm_egm,
        }

    # 7f. Exact zero-derivative integral theorem for asymmetric NN Hartree-Fock across x in [0, 0.5]
    nn_hf_exact = {"buqeye": {}, "alp_cross_check": {}, "cib_1S0_contact_nq_ratio": cib_ratios_ut}
    for lam_n, f_map_n in [(450, {"LO": 1, "NLO": 2, "N2LO": 1, "N3LO": 7}), (500, {"LO": 6, "NLO": 7, "N2LO": 4, "N3LO": 10})]:
        tag_n = str(lam_n)
        nn_hf_exact["buqeye"][tag_n] = {"by_order_2n0_x01": {}, "N3_minus_N2_2n0_x01": {}}
        kf_ord, e_ord = {}, {}
        for ord_n in ["LO", "NLO", "N2LO", "N3LO"]:
            sp_n = df_bq[(df_bq["Lambda"] == lam_n) & (df_bq["Body"] == "NN-only") & (df_bq["OrderEFT"] == ord_n) & (df_bq["x"] == 0.0) & (df_bq["fit"] == f_map_n[ord_n])].sort_values("n")
            ss_n = df_bq[(df_bq["Lambda"] == lam_n) & (df_bq["Body"] == "NN-only") & (df_bq["OrderEFT"] == ord_n) & (df_bq["x"] == 0.5) & (df_bq["fit"] == f_map_n[ord_n])].sort_values("n")
            kf_p, e_p = sp_n["kf"].to_numpy(float), sp_n["HF"].to_numpy(float)
            kf_s, e_s = ss_n["kf"].to_numpy(float), ss_n["HF"].to_numpy(float)
            kf_ord[ord_n], e_ord[ord_n] = (kf_p, kf_s), (e_p, e_s)
            v0 = nn_hf_asymmetric_theorem(kf_p, e_p, kf_s, e_s, 0.32, 0.0, "even_spline")
            v1 = nn_hf_asymmetric_theorem(kf_p, e_p, kf_s, e_s, 0.32, 0.1, "even_spline")
            v5 = nn_hf_asymmetric_theorem(kf_p, e_p, kf_s, e_s, 0.32, 0.5, "even_spline")
            nn_hf_exact["buqeye"][tag_n]["by_order_2n0_x01"][ord_n] = {
                "PNM_MeV": v0, "x01_MeV": v1, "SNM_MeV": v5, "dE_nq_x01_MeV": v1 - (v5 + (v0 - v5) * 0.64),
            }
        dep = e_ord["N3LO"][0] - e_ord["N2LO"][0]
        des = e_ord["N3LO"][1] - e_ord["N2LO"][1]
        kf_p, kf_s = kf_ord["N2LO"]
        for meth_n in ["even_spline", "even_poly", "zero_below_k0", "double_below_k0"]:
            v0 = nn_hf_asymmetric_theorem(kf_p, dep, kf_s, des, 0.32, 0.0, meth_n)
            v1 = nn_hf_asymmetric_theorem(kf_p, dep, kf_s, des, 0.32, 0.1, meth_n)
            v5 = nn_hf_asymmetric_theorem(kf_p, dep, kf_s, des, 0.32, 0.5, meth_n)
            nn_hf_exact["buqeye"][tag_n]["N3_minus_N2_2n0_x01"][meth_n] = {
                "PNM_MeV": v0, "x01_MeV": v1, "SNM_MeV": v5, "dE_nq_x01_MeV": v1 - (v5 + (v0 - v5) * 0.64),
            }
        # Pressure of NN HF non-quadratic term at 2n0 via centered FD (0.30, 0.34)
        nq_nn_fd = {}
        for nd_fd in [0.30, 0.34]:
            v0f = nn_hf_asymmetric_theorem(kf_p, dep, kf_s, des, nd_fd, 0.0, "even_spline")
            v1f = nn_hf_asymmetric_theorem(kf_p, dep, kf_s, des, nd_fd, 0.1, "even_spline")
            v5f = nn_hf_asymmetric_theorem(kf_p, dep, kf_s, des, nd_fd, 0.5, "even_spline")
            nq_nn_fd[nd_fd] = v1f - (v5f + (v0f - v5f) * 0.64)
        nn_hf_exact["buqeye"][tag_n]["dP_nq_x01_2n0_MeVfm3"] = float((0.32**2) * (nq_nn_fd[0.34] - nq_nn_fd[0.30]) / 0.04)

        # Alp ChiralEOS cross-check (n >= 0.04 fm^-3, E_HF_NN(N3LO-N2LO) = -(omega1_NN_N3 - omega1_NN_N2))
        sp2a = df_alp[(df_alp["model"] == f"N2LOEMN{lam_n}") & (df_alp["x"] == 0.0)].sort_values("n")
        sp3a = df_alp[(df_alp["model"] == f"N3LOEMN{lam_n}") & (df_alp["x"] == 0.0)].sort_values("n")
        ss2a = df_alp[(df_alp["model"] == f"N2LOEMN{lam_n}") & (df_alp["x"] == 0.5)].sort_values("n")
        ss3a = df_alp[(df_alp["model"] == f"N3LOEMN{lam_n}") & (df_alp["x"] == 0.5)].sort_values("n")
        kfp_a = np.cbrt(3.0 * PI**2 * sp2a["n"].to_numpy(float))
        kfs_a = np.cbrt(1.5 * PI**2 * ss2a["n"].to_numpy(float))
        dep_a = -(sp3a["omega1_NN"].to_numpy(float) - sp2a["omega1_NN"].to_numpy(float))
        des_a = -(ss3a["omega1_NN"].to_numpy(float) - ss2a["omega1_NN"].to_numpy(float))
        nn_hf_exact["alp_cross_check"][tag_n] = {}
        for meth_n in ["even_spline", "even_poly", "zero_below_k0", "double_below_k0"]:
            v0 = nn_hf_asymmetric_theorem(kfp_a, dep_a, kfs_a, des_a, 0.32, 0.0, meth_n)
            v1 = nn_hf_asymmetric_theorem(kfp_a, dep_a, kfs_a, des_a, 0.32, 0.1, meth_n)
            v5 = nn_hf_asymmetric_theorem(kfp_a, dep_a, kfs_a, des_a, 0.32, 0.5, meth_n)
            nn_hf_exact["alp_cross_check"][tag_n][meth_n] = {
                "PNM_MeV": v0, "x01_MeV": v1, "SNM_MeV": v5, "dE_nq_x01_MeV": v1 - (v5 + (v0 - v5) * 0.64),
            }

    for tag_l, lam_l in [("450", 450), ("500", 500), ("unreg", None)]:
        res_l = {}
        nq3 = lambda arr: arr[1] - (arr[2] + (arr[0] - arr[2]) * 0.64)
        for topo in ["v2pi", "v2pi1pi"]:
            v_lk = [get_sub_nx(0.32, xv, lam_l)[f"{topo}_like"] for xv in [0.0, 0.1, 0.5]]
            v_mx = [get_sub_nx(0.32, xv, lam_l)[f"{topo}_mix"] for xv in [0.0, 0.1, 0.5]]
            v_t32 = [get_sub_nx(0.32, xv, lam_l)[f"{topo}_T32"] for xv in [0.0, 0.1, 0.5]]
            v_t12 = [get_sub_nx(0.32, xv, lam_l)[f"{topo}_T12"] for xv in [0.0, 0.1, 0.5]]
            v_tot = [v_lk[i] + v_mx[i] for i in range(3)]
            nq_fd = {}
            for nd_fd in [0.30, 0.34]:
                vf = [get_sub_nx(nd_fd, xv, lam_l)[f"{topo}_like"] + get_sub_nx(nd_fd, xv, lam_l)[f"{topo}_mix"] for xv in [0.0, 0.1, 0.5]]
                nq_fd[nd_fd] = vf[1] - (vf[2] + (vf[0] - vf[2]) * 0.64)
            p_nq = (0.32**2) * (nq_fd[0.34] - nq_fd[0.30]) / 0.04
            res_l[topo] = {
                "PNM_2n0_MeV": v_tot[0],
                "x01_2n0_MeV": v_tot[1],
                "SNM_2n0_MeV": v_tot[2],
                "dE_nq_x01_tot": nq3(v_tot),
                "dE_nq_x01_charge_nnn_ppp": nq3(v_lk),
                "dE_nq_x01_charge_nnp_npp": nq3(v_mx),
                "dE_nq_x01_isospin_T32": nq3(v_t32),
                "dE_nq_x01_isospin_T12": nq3(v_t12),
                "dP_nq_x01_2n0": p_nq,
            }
        # Exact pion-ring V_ring^{(4)} at 2n0
        r_res = [hf_3n_ring_at_nx(0.32, xv, lam_l, sobol_13, quad_ring_7, ring_groups) for xv in [0.0, 0.1, 0.5]]
        res_l["vring"] = {
            "PNM_2n0_MeV": r_res[0][0],
            "x01_2n0_MeV": r_res[1][0],
            "SNM_2n0_MeV": r_res[2][0],
            "dE_nq_x01_tot": nq3([x[0] for x in r_res]),
            "dE_nq_x01_charge_nnn_ppp": nq3([x[1] for x in r_res]),
            "dE_nq_x01_charge_nnp_npp": nq3([x[2] for x in r_res]),
            "dE_nq_x01_isospin_T32": nq3([x[3] for x in r_res]),
            "dE_nq_x01_isospin_T12": nq3([x[4] for x in r_res]),
        }
        # Exact short-range V_{2pi-cont}^{(4)} at 2n0 (with centered-FD pressure)
        cS_l, cT_l = emn_cs_ct[tag_l]
        c2_res = [hf_3n_2picont_at_nx(0.32, xv, lam_l, cT_l, sobol_17, weights_2c) for xv in [0.0, 0.1, 0.5]]
        c2_fd = {
            nd_fd: nq3([hf_3n_2picont_at_nx(nd_fd, xv, lam_l, cT_l, sobol_17, weights_2c)[0] for xv in [0.0, 0.1, 0.5]])
            for nd_fd in [0.30, 0.34]
        }
        res_l["v2picont"] = {
            "C_T_fm2": cT_l,
            "PNM_2n0_MeV": c2_res[0][0],
            "x01_2n0_MeV": c2_res[1][0],
            "SNM_2n0_MeV": c2_res[2][0],
            "dE_nq_x01_tot": nq3([x[0] for x in c2_res]),
            "dE_nq_x01_charge_nnn_ppp": nq3([x[1] for x in c2_res]),
            "dE_nq_x01_charge_nnp_npp": nq3([x[2] for x in c2_res]),
            "dE_nq_x01_isospin_T32": nq3([x[3] for x in c2_res]),
            "dE_nq_x01_isospin_T12": nq3([x[4] for x in c2_res]),
            "dP_nq_x01_2n0": float((0.32**2) * (c2_fd[0.34] - c2_fd[0.30]) / 0.04),
        }
        # Exact relativistic V_{1/M}^{(4)} at 2n0 (EMN-consistent b8=1/4, b9=-1/4 + b9=0 sensitivity check)
        r1m_res = [hf_3n_1m_at_nx(0.32, xv, lam_l, 0.25, -0.25, cS_l, cT_l, sobol_17, weights_1m) for xv in [0.0, 0.1, 0.5]]
        r1m_fd = {
            nd_fd: nq3([hf_3n_1m_at_nx(nd_fd, xv, lam_l, 0.25, -0.25, cS_l, cT_l, sobol_17, weights_1m)[0] for xv in [0.0, 0.1, 0.5]])
            for nd_fd in [0.30, 0.34]
        }
        r1m_b90 = [hf_3n_1m_at_nx(0.32, xv, lam_l, 0.25, 0.0, cS_l, cT_l, sobol_17, weights_1m) for xv in [0.0, 0.1, 0.5]]
        res_l["v1m"] = {
            "C_S_fm2": cS_l,
            "C_T_fm2": cT_l,
            "beta8": 0.25,
            "beta9": -0.25,
            "PNM_2n0_MeV": r1m_res[0][0],
            "x01_2n0_MeV": r1m_res[1][0],
            "SNM_2n0_MeV": r1m_res[2][0],
            "dE_nq_x01_tot": nq3([x[0] for x in r1m_res]),
            "dE_nq_x01_charge_nnn_ppp": nq3([x[1] for x in r1m_res]),
            "dE_nq_x01_charge_nnp_npp": nq3([x[2] for x in r1m_res]),
            "dE_nq_x01_isospin_T32": nq3([x[3] for x in r1m_res]),
            "dE_nq_x01_isospin_T12": nq3([x[4] for x in r1m_res]),
            "dP_nq_x01_2n0": float((0.32**2) * (r1m_fd[0.34] - r1m_fd[0.30]) / 0.04),
            "sensitivity_beta9_0": {
                "PNM_2n0_MeV": r1m_b90[0][0],
                "SNM_2n0_MeV": r1m_b90[2][0],
                "dE_nq_x01_tot": nq3([x[0] for x in r1m_b90]),
            },
        }
        if tag_l in ("450", "500"):
            dlec_entry = hf3_nonquad[f"dLEC_N3_minus_N2_EMN{tag_l}"]
            lr_keys = ("v2pi", "v2pi1pi", "vring")
            all5_keys = ("v2pi", "v2pi1pi", "vring", "v2picont", "v1m")
            res_l["combined_long_range_3N_HF_dLEC_2pi_2pi1pi_ring"] = {
                fld: dlec_entry[fld] + sum(res_l[tk][fld] for tk in lr_keys)
                for fld in ("dE_nq_x01_tot", "dE_nq_x01_charge_nnn_ppp", "dE_nq_x01_charge_nnp_npp", "dE_nq_x01_isospin_T32", "dE_nq_x01_isospin_T12")
            }
            res_l["combined_complete_3N_HF_all_5_topos"] = {
                fld: dlec_entry[fld] + sum(res_l[tk][fld] for tk in all5_keys)
                for fld in ("dE_nq_x01_tot", "dE_nq_x01_charge_nnn_ppp", "dE_nq_x01_charge_nnp_npp", "dE_nq_x01_isospin_T32", "dE_nq_x01_isospin_T12")
            }
            nn_nq_sp = nn_hf_exact["buqeye"][tag_l]["N3_minus_N2_2n0_x01"]["even_spline"]["dE_nq_x01_MeV"]
            nn_nq_alp_lo = min(
                nn_hf_exact["alp_cross_check"][tag_l][m]["dE_nq_x01_MeV"]
                for m in ("even_spline", "even_poly", "zero_below_k0", "double_below_k0")
            )
            res_l["combined_complete_NN_plus_3N_HF"] = {
                "NN_HF_dE_nq_x01_MeV": nn_nq_sp,
                "complete_3N_HF_dE_nq_x01_MeV": res_l["combined_complete_3N_HF_all_5_topos"]["dE_nq_x01_tot"],
                "total_NN_plus_3N_HF_dE_nq_x01_MeV": nn_nq_sp + res_l["combined_complete_3N_HF_all_5_topos"]["dE_nq_x01_tot"],
                "worst_case_adversarial_lowk_and_b9_0_MeV": (
                    nn_nq_alp_lo
                    + res_l["combined_complete_3N_HF_all_5_topos"]["dE_nq_x01_tot"]
                    - res_l["v1m"]["dE_nq_x01_tot"]
                    + res_l["v1m"]["sensitivity_beta9_0"]["dE_nq_x01_tot"]
                ),
            }
            # Exact 5-topology closure vs BUQEYE at n = 0.16, 0.24, 0.32 and Alp ChiralEOS at n = 0.32
            clos_l = {}
            for tag_x, xv_c in [("PNM", 0.0), ("SNM", 0.5)]:
                clos_x = {}
                for nd_c in [0.16, 0.24, 0.32]:
                    d_s = get_sub_nx(nd_c, xv_c, lam_l)
                    e_2pi = d_s["v2pi_like"] + d_s["v2pi_mix"]
                    e_21 = d_s["v2pi1pi_like"] + d_s["v2pi1pi_mix"]
                    e_rg = hf_3n_ring_at_nx(nd_c, xv_c, lam_l, sobol_13, quad_ring_7, ring_groups)[0]
                    e_2c = hf_3n_2picont_at_nx(nd_c, xv_c, lam_l, cT_l, sobol_17, weights_2c)[0]
                    e_1m = hf_3n_1m_at_nx(nd_c, xv_c, lam_l, 0.25, -0.25, cS_l, cT_l, sobol_17, weights_1m)[0]
                    e_all5 = e_2pi + e_21 + e_rg + e_2c + e_1m
                    bq_sub = subleading_n3lo_hf[tag_l][tag_x]["E_subleading_N3LO_3N"][f"{nd_c:.2f}"]
                    clos_x[f"{nd_c:.2f}"] = {
                        "BUQEYE_sub_MeV": bq_sub,
                        "all5_calc_MeV": e_all5,
                        "diff_BUQEYE_minus_all5_MeV": bq_sub - e_all5,
                        "V2picont_MeV": e_2c,
                        "V1M_MeV": e_1m,
                    }
                # Pure BUQEYE and pure Alp ChiralEOS (-omega1_3N / 2) PNM total N3LO HF_3N cross-check at 2n0 (fit-independent in PNM)
                if tag_x == "PNM":
                    sa_p = df_alp[(df_alp["model"] == f"N3LOEMN{lam_l}") & (df_alp["x"] == 0.0) & (np.isclose(df_alp["n"], 0.32))].iloc[0]
                    alp_hf3_2n0 = float(-0.5 * sa_p["omega1_3N"])
                    bq_tot_hf3_2n0 = subleading_n3lo_hf[tag_l]["PNM"]["E_leading_N3LO_LECs_2n0"] + clos_x["0.32"]["BUQEYE_sub_MeV"]
                    calc_tot_hf3_2n0 = subleading_n3lo_hf[tag_l]["PNM"]["E_leading_N3LO_LECs_2n0"] + clos_x["0.32"]["all5_calc_MeV"]
                    clos_x["0.32"]["BUQEYE_total_N3LO_HF3N_MeV"] = bq_tot_hf3_2n0
                    clos_x["0.32"]["Alp_total_N3LO_HF3N_MeV"] = alp_hf3_2n0
                    clos_x["0.32"]["calc_total_N3LO_HF3N_MeV"] = calc_tot_hf3_2n0
                    clos_x["0.32"]["diff_Alp_minus_calc_MeV"] = alp_hf3_2n0 - calc_tot_hf3_2n0
                clos_l[tag_x] = clos_x
            sub_asym["complete_5topo_closure_vs_buqeye_and_alp"][tag_l] = clos_l
        sub_asym["at_2n0_x01"][tag_l] = res_l

    # 6f. Finer-resolution Sobol QMC & triangle-GL convergence verification (m = 15 -> 17 -> 19; ring GL7/m13 vs GL10/m14)
    conv["hf_3n_sobol_qmc_convergence"] = {}
    for m_qmc in [15, 17, 19]:
        sv_m = make_sobol_3n_vecs(m=m_qmc, seed=12345)
        e_snm_m = hf_3n_combine(*hf_3n_basis_at_nx(0.32, 0.5, 450, sv_m), -0.74, -3.61, 2.44, 2.25, 0.0701)[0]
        e_pnm_m = hf_3n_combine(*hf_3n_basis_at_nx(0.32, 0.0, 450, sv_m), -0.74, -3.61, 2.44, 2.25, 0.0701)[0]
        v_d = [
            hf_3n_combine(*hf_3n_basis_at_nx(0.32, xv_m, 450, sv_m), -0.33, -1.71, 1.12, -2.25, -1.32101 - 0.0701)[0]
            for xv_m in [0.0, 0.1, 0.5]
        ]
        v_21 = []
        for xv_m in [0.0, 0.1, 0.5]:
            s_lk_m, s_mx_m, _, _ = hf_3n_n3lo_sub_at_nx(0.32, xv_m, 450, sv_m)
            v_21.append(s_lk_m["v2pi1pi"] + s_mx_m["v2pi1pi"])
        v_2c_m = [hf_3n_2picont_at_nx(0.32, xv_m, 500, -0.16328, sv_m, weights_2c)[0] for xv_m in [0.0, 0.1, 0.5]]
        v_1m_m = [hf_3n_1m_at_nx(0.32, xv_m, 450, 0.25, -0.25, -4.59935, -0.0101239, sv_m, weights_1m)[0] for xv_m in [0.0, 0.1, 0.5]]
        conv["hf_3n_sobol_qmc_convergence"][f"m{m_qmc}_N{2**m_qmc}"] = {
            "EMN450_SNM_N2LO_MeV": float(e_snm_m),
            "EMN450_PNM_N2LO_MeV": float(e_pnm_m),
            "EMN450_dLEC_dE_nq_x01_MeV": float(v_d[1] - (v_d[2] + (v_d[0] - v_d[2]) * 0.64)),
            "EMN450_V2pi1pi_dE_nq_x01_MeV": float(v_21[1] - (v_21[2] + (v_21[0] - v_21[2]) * 0.64)),
            "EMN500_V2picont_dE_nq_x01_MeV": float(v_2c_m[1] - (v_2c_m[2] + (v_2c_m[0] - v_2c_m[2]) * 0.64)),
            "EMN450_V1M_dE_nq_x01_MeV": float(v_1m_m[1] - (v_1m_m[2] + (v_1m_m[0] - v_1m_m[2]) * 0.64)),
        }
    quad_ring_10 = _make_tri_quad(10)
    sobol_14 = make_sobol_3n_vecs(m=14, seed=2026)
    r_fine_full = [hf_3n_ring_at_nx(0.32, xv, 450, sobol_14, quad_ring_10, ring_groups) for xv in [0.0, 0.1, 0.5]]
    r_fine = [x[0] for x in r_fine_full]
    r_fine_T32 = [x[3] for x in r_fine_full]
    r_fine_T12 = [x[4] for x in r_fine_full]
    conv["hf_3n_ring_convergence_EMN450_2n0"] = {
        "relied_GL7_m13": {
            "PNM_MeV": sub_asym["at_2n0_x01"]["450"]["vring"]["PNM_2n0_MeV"],
            "SNM_MeV": sub_asym["at_2n0_x01"]["450"]["vring"]["SNM_2n0_MeV"],
            "dE_nq_x01_MeV": sub_asym["at_2n0_x01"]["450"]["vring"]["dE_nq_x01_tot"],
            "dE_nq_x01_isospin_T32_MeV": sub_asym["at_2n0_x01"]["450"]["vring"]["dE_nq_x01_isospin_T32"],
            "dE_nq_x01_isospin_T12_MeV": sub_asym["at_2n0_x01"]["450"]["vring"]["dE_nq_x01_isospin_T12"],
        },
        "finer_GL10_m14": {
            "PNM_MeV": r_fine[0],
            "SNM_MeV": r_fine[2],
            "dE_nq_x01_MeV": r_fine[1] - (r_fine[2] + (r_fine[0] - r_fine[2]) * 0.64),
            "dE_nq_x01_isospin_T32_MeV": r_fine_T32[1] - (r_fine_T32[2] + (r_fine_T32[0] - r_fine_T32[2]) * 0.64),
            "dE_nq_x01_isospin_T12_MeV": r_fine_T12[1] - (r_fine_T12[2] + (r_fine_T12[0] - r_fine_T12[2]) * 0.64),
        },
    }

    results["module6_convergence_and_sensitivity"] = conv
    results["module7_microscopic_hf_3n_dissection"] = {
        "buqeye_benchmark": hf3_bench,
        "pnm_n2lo_cutoff_by_operator": pnm_n2lo_cut,
        "subleading_n3lo_3n_hf_isolation": subleading_n3lo_hf,
        "nn_hf_endpoints_N3_minus_N2": nn_hf_endpoints,
        "nn_hf_asymmetric_exact_theorem": nn_hf_exact,
        "asymmetric_nonquadratic_hf_3n": hf3_nonquad,
        "subleading_n3lo_long_range_and_complete_asymmetric": sub_asym,
    }
    results["meta"]["runtime_seconds"] = round(time.time() - t0, 2)

    # Write JSON cleanly
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)

    # Print concise executive summary to stdout
    print(f"=== PC-008496 Analysis Complete in {results['meta']['runtime_seconds']} s ===")
    print(f"Manifest verified: {manifest_ok} ({manifest_count} files)")
    print(f"Unit tests passed: {unit_tests['all_passed']} (FG_err={unit_tests['free_fermi_gas_P_identity_max_err']:.2e}, "
          f"covFD_rel={unit_tests['trunc_sigP_analytic_vs_covFD_rel_err']:.2e})")
    r3 = repro_summary["independent_2d_gp_reproduction"]["N3LO"]
    print(f"Göttling N3LO 2D beta-eq repro: E_rms={r3['E_rms_diff_MeV']:.3f} MeV, P_rms={r3['P_nuc_rms_diff_MeVfm3']:.3f} MeV/fm^3, "
          f"P(2n0)={r3['at_0.32']['P_nuc_repro']:.2f} vs pub {r3['at_0.32']['P_nuc_pub']:.2f} MeV/fm^3")
    print("\n--- Key dP_{N3LO-N2LO} at n = 2 n0 = 0.32 fm^-3 [MeV/fm^3] ---")
    for lam in ["450", "500"]:
        f1 = buqeye_dissection["NN+3N"][lam]["MBPT4"]["fit1"]
        f2 = buqeye_dissection["NN+3N"][lam]["MBPT4"]["fit2"]
        f3 = buqeye_dissection["NN+3N"][lam]["MBPT4"]["fit3"]
        nn = buqeye_dissection["NN-only"][lam]["MBPT4"]
        print(f"  EMN {lam} MBPT4: PNM={f1['PNM']['0.32']['dP']:+.2f} (NN-only={nn['PNM']['0.32']['dP']:+.2f}), "
              f"SNM=[{f1['SNM']['0.32']['dP']:+.2f}, {f2['SNM']['0.32']['dP']:+.2f}, {f3['SNM']['0.32']['dP']:+.2f}] "
              f"(NN-only={nn['SNM']['0.32']['dP']:+.2f}), "
              f"beta_quad=[{f1['beta_quad']['0.32']['dP_nuc']:+.2f}, {f2['beta_quad']['0.32']['dP_nuc']:+.2f}, {f3['beta_quad']['0.32']['dP_nuc']:+.2f}]")
    print(f"  Göttling 450 2D exact beta-eq: dP_nuc(2n0)={decomp_450['0.32']['dP_beta_2D_exact']:+.2f} "
          f"(PNM={decomp_450['0.32']['dP_PNM']:+.2f}, quad_Esym={decomp_450['0.32']['dP_quad_Esym_contrib']:+.2f}, "
          f"nonquad={decomp_450['0.32']['dP_nonquad_contrib']:+.2f})")
    print(f"  Non-quadratic power law at x=0.1: d(dE_nq) = {amp_nq_n0:.3f} * (n/n0)^{alpha_nq:.2f} MeV")
    print("\n--- Module 7 Complete Plane-Wave NN + 3N HF at x = 0.1, 2 n0 [MeV] ---")
    for lam in ["450", "500"]:
        c3 = sub_asym["at_2n0_x01"][lam]["combined_complete_3N_HF_all_5_topos"]
        ct = sub_asym["at_2n0_x01"][lam]["combined_complete_NN_plus_3N_HF"]
        print(f"  EMN {lam}: NN={ct['NN_HF_dE_nq_x01_MeV']:+.3f}, 3N(all 5)={c3['dE_nq_x01_tot']:+.3f} "
              f"(ch {c3['dE_nq_x01_charge_nnn_ppp']:+.3f}/{c3['dE_nq_x01_charge_nnp_npp']:+.3f}; "
              f"T {c3['dE_nq_x01_isospin_T32']:+.3f}/{c3['dE_nq_x01_isospin_T12']:+.3f}), "
              f"NN+3N={ct['total_NN_plus_3N_HF_dE_nq_x01_MeV']:+.3f} (worst-case={ct['worst_case_adversarial_lowk_and_b9_0_MeV']:+.3f})")
    print("\n--- Reliability Ceiling Crossings [fm^-3] ---")
    for k, v in crossings.items():
        print(f"  {k:34s}: {v if v is None else f'{v:.4f}'}")


if __name__ == "__main__":
    main()
