#!/usr/bin/env python3
"""
PC-008496: Origin of the High-Density Pressure Softening in Chiral EFT
Neutron-Star Matter and Quantitative Reliability Ceiling of the N3LO Band.

Self-contained deterministic analysis script reading ONLY local data in
submission/PC-008496/data/ (from Zenodo 18983106, BUQEYE nuclear-matter-convergence,
and Zenodo 17377267) and writing submission/PC-008496/results_summary.json.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-008496/run_analysis.py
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
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.optimize import brentq, minimize
from scipy.stats import chi2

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
            R = rbf_kernel_1d(u_tr, u_tr, ell) + jitter * np.eye(n_m)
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
    R = rbf_kernel_1d(u_tr, u_tr, ell) + jitter * np.eye(n_m)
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
                (dln_eref**2 + (du_dn_ev / ell) ** 2) * S0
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
        "ell": float(ell),
        "cbar_train": math.sqrt(cbar2_train),
        "cbar_all": math.sqrt(cbar2_all),
        "d2_md": float(d2_md),
        "d2_md_per_dof": float(d2_md_per_dof),
        "p_val_md": float(p_val_md),
        "d_pc_max_abs": float(np.max(np.abs(d_pc_pivoted))),
        "d_pc_by_n": d_pc_by_n,
        "sig_E_N2LO": sig_e_n2lo,
        "sig_P_N2LO": sig_p_n2lo,
        "sig_E_N3LO": sig_e_n3lo,
        "sig_P_N3LO": sig_p_n3lo,
    }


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
            "script": "submission/PC-008496/run_analysis.py",
            "data_dir": str(data_dir),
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

    # Assert strict pass
    assert max_fg_p_err < 1e-8
    assert max_fg_dx_sym < 1e-12
    assert unit_tests["gp_analytic_d1_vs_fd_max_err"] < 1e-6
    assert unit_tests["zero_correction_max_sigP"] < 1e-10
    assert unit_tests["trunc_sigP_analytic_vs_covFD_rel_err"] < 1e-6
    assert unit_tests["closed_form_geom_sums_Q0p95_rel_err"] < 1e-12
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

    results["module2_dissection"] = {
        "buqeye": buqeye_dissection,
        "alp2025_diagram_breakdown": alp_diagram_breakdown,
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

    # Lambda = 500 MeV calibrated beta-equilibrium envelope: scale = 0.0 (strict quadratic), 0.5, 1.0 of 450 non-quadratic shift
    env_500 = {}
    c500 = bq_eos_cache[(500, 4, "fit1")]
    for scale_label, sc in [("quad_only_0pct", 0.0), ("calibrated_50pct", 0.5), ("calibrated_100pct", 1.0)]:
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
        "gottling_450_beta_decomposition": decomp_450,
        "emn500_beta_calibrated_envelope": env_500,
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
            600.0, n_eval=np.array([nmax]), x_val=0.0
        )

        qinf_b = kf_beta_b / lb_inf_b
        cinf_b = {k: de_beta[k] / (e_ref_bq(nv_b) * qinf_b**k) for k in (2, 3, 4)}
        tr_inf = gp_truncation_diagnostics_and_pressure_band(
            nv_b, cinf_b, e_ref_bq,
            lambda nv: kf_eff_mev(nv, cs_xbeta_n3(nv)),
            lb_inf_b, n_eval=np.array([nmax]), x_val=0.0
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
                600.0, n_eval=np.array([nmax]), x_val=0.0
            )
            fixed_x_diag[x_tag] = {
                "Lb_med": float(post_fx["median"]),
                "MD_per_dof": float(tr_fx["d2_md_per_dof"]),
                "MD_pval": float(tr_fx["p_val_md"]),
                "DPC_max": float(tr_fx["d_pc_max_abs"]),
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
            "beta2D_MD_per_dof_Lb600": float(tr_600["d2_md_per_dof"]),
            "beta2D_MD_pval_Lb600": float(tr_600["p_val_md"]),
            "beta2D_DPC_max_Lb600": float(tr_600["d_pc_max_abs"]),
            "beta2D_MD_per_dof_Lbinf": float(tr_inf["d2_md_per_dof"]),
            "beta2D_DPC_max_Lbinf": float(tr_inf["d_pc_max_abs"]),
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
        "rel_sigP_N3LO_Lbinf_ge_25pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_Lbinf_pct"] for nv in rel_n_grid], 25.0, n_min=0.20),
        "rel_sigP_N3LO_Lbinf_ge_50pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_Lbinf_pct"] for nv in rel_n_grid], 50.0, n_min=0.20),
        "rel_sigP_N3LO_pub_ge_35pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_pub_pct"] for nv in rel_n_grid], 35.0, n_min=0.18),
        "rel_sigP_N3LO_pub_ge_50pct": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["rel_sigP_N3LO_pub_pct"] for nv in rel_n_grid], 50.0, n_min=0.18),
        "z32_beta2D_pub_ge_1sigma": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["z32_beta2D_pub"] for nv in rel_n_grid], 1.0, n_min=0.18),
        "z_cut_PNM_ge_1sigma_highn": first_crossing([diagnostics_by_n[f"{nv:.2f}"]["z_cut_PNM"] for nv in rel_n_grid], 1.0, n_min=0.18),
    }

    results["module5_reliability_ceiling"] = {
        "diagnostics_by_density": diagnostics_by_n,
        "criterion_crossings_fm3": crossings,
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

    results["module6_convergence_and_sensitivity"] = conv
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
    print("\n--- Reliability Ceiling Crossings [fm^-3] ---")
    for k, v in crossings.items():
        print(f"  {k:34s}: {v if v is None else f'{v:.4f}'}")


if __name__ == "__main__":
    main()
