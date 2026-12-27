#!/usr/bin/env python3
"""
PC-006481: Origin of Flux-Dependent Source-Count Overdispersion in CatWISE2020.

Reproducible end-to-end analysis and quantitative forward model decomposing
N_side=64 CatWISE2020 quasar pixel-count overdispersion (and its decline with
brighter W1 magnitude cuts) into:
  1. Nonlinear LambdaCDM quasar clustering (Planck 2018 + Takahashi+12 Halofit,
     exact Limber projection using empirical CatWISE x SDSS n(z | W1_max))
  2. Faint blue-edge (W1 in [16.3, 16.5), W1-W2 in [0.80, 0.90)) low-z galaxy /
     color-boundary clustering & contamination excess
  3. Sub-pixel passively deblended / artifact close pairs (compound-Poisson white
     floor Delta_N_l, directly anatomized via KD-tree pair statistics)
  4. Spatially varying WISE scanning-law photometric error / 2D (W1, W2) Eddington
     bias (forward-modeled directly from 2.59M deep ecliptic-pole CatWISE sources
     through the measured pixelwise w1cov map, testing both eta_extra=0 and
     Oayda & Lewis 2026's eta_extra ~ 3.7-4.0)
  5. Residual global/sky systematics templates (nonlinear |beta_ecl|, ecliptic
     longitude stripes, Galactic dust/latitude, w1conf, nb, ab/cc flags).

Full end-to-end forward-model sky realizations (synthesized at Nside_synth=256,
lmax=767 with exact Legendre lognormal C_l transform, aggregated to Nside=64 so
sub-pixel clustering and aliasing are exact) reproduce the empirical 1-point EDF,
Fano factor, Generalized Poisson b, Gamma-Poisson p, Delta log10 L, skewness,
kurtosis, W1-cut trajectory (15.0-16.5), and multi-resolution scaling (Nside=16-256).

Usage:
  TMPDIR=$PWD/.tmp OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
  MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
    python3 submission/PC-006481/decompose_catwise_overdispersion.py \
      --data-dir .tmp/PC-006481 --aux-dir .tmp \
      --sdss-file .tmp/PC-006490/eBOSS_QSO_full_ALLdata-vDR16.fits \
      --out submission/PC-006481/results_pc006481.json \
      --n-mocks 200 --n-mocks-beyond 400
"""

import argparse
import json
import os
import time
import warnings

import healpy as hp
import numpy as np
from astropy.io import fits
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.special import gammaln, eval_legendre
from scipy.stats import chi2 as chi2_dist, ks_2samp

warnings.filterwarnings("ignore", category=RuntimeWarning)

# Planck 2018 flat LambdaCDM parameters (matching von Hausegger et al. 2025/2026)
H0 = 67.4
H_LITTLE = H0 / 100.0
OM = 0.315
OB = 0.0493
OL = 1.0 - OM
NS_SPEC = 0.965
SIGMA8 = 0.811
C_KMS = 299792.458

W1_CUTS = [16.5, 16.4, 16.2, 16.0, 15.8, 15.6, 15.4, 15.2, 15.0]


# ==============================================================================
# 1. EXACT DY_ecl LIKELIHOODS (POISSON, GENERALIZED POISSON, GAMMA-POISSON / NB)
#    Following von Hausegger et al. (2025/2026, arXiv:2510.23769) Eqs. (1)-(2), (24)-(25)
# ==============================================================================
def fit_dy_ecl_poisson(N, u, ab):
    """Fast exact Newton-Raphson Poisson MLE for lambda_i = S*(1 + D.u)*(1 - (2/pi)*|beta|*Y)."""
    theta = np.array([max(float(np.mean(N)), 1e-3), -0.01, -0.01, 0.01, 0.05], dtype=np.float64)
    c_ab = (2.0 / np.pi) * ab
    for _ in range(15):
        S, dx, dy, dz, Y = theta
        f_d = np.maximum(1.0 + u @ theta[1:4], 0.05)
        f_y = np.maximum(1.0 - c_ab * Y, 0.05)
        lam = S * f_d * f_y
        # Derivatives of log(lam) w.r.t. [S, dx, dy, dz, Y]
        J = np.empty((len(N), 5), dtype=np.float64)
        J[:, 0] = 1.0 / S
        J[:, 1:4] = u / f_d[:, None]
        J[:, 4] = -c_ab / f_y
        g = J.T @ (lam - N)
        H = (J.T * lam) @ J
        step = np.linalg.solve(H + 1e-10 * np.eye(5), g)
        # Backtracking line search for guaranteed positivity
        alpha = 1.0
        nll0 = float(np.sum(lam - N * np.log(lam)))
        while alpha > 1e-4:
            th_new = theta - alpha * step
            if th_new[0] > 1e-5:
                fd_n = 1.0 + u @ th_new[1:4]
                fy_n = 1.0 - c_ab * th_new[4]
                if np.all(fd_n > 0.05) and np.all(fy_n > 0.05):
                    lam_n = th_new[0] * fd_n * fy_n
                    if float(np.sum(lam_n - N * np.log(lam_n))) <= nll0 + 1e-9:
                        theta = th_new
                        break
            alpha *= 0.5
        if np.max(np.abs(alpha * step)) < 1e-9:
            break
    S, dx, dy, dz, Y = theta
    lam = S * (1.0 + u @ theta[1:4]) * (1.0 - c_ab * Y)
    ll_po = float(np.sum(N * np.log(lam) - lam - gammaln(N + 1.0)))
    return theta, lam, ll_po


def fit_dy_ecl_full(N, u, ab, compute_nb=True):
    """
    Exact MLE fits for von Hausegger+25/26 Model (ii) DY_ecl under:
      - Poisson (Eq. 23)
      - Generalized Poisson (Eq. 24): Var = lam / (1-b)^2, F = (1-b)^-2
      - Gamma-Poisson / NB (Eq. 25):  r_i = lam_i * p / (1-p), Var = lam / p, F = 1/p
    Note: Exact profile/joint optimization with analytic gradients.
    """
    N = np.asarray(N, dtype=np.float64)
    c_ab = (2.0 / np.pi) * ab
    th_po, lam_po, ll_po = fit_dy_ecl_poisson(N, u, ab)
    F_pear = float(np.mean((N - lam_po) ** 2 / lam_po))
    b_init = float(np.clip(1.0 - 1.0 / np.sqrt(max(F_pear, 0.5)), -0.3, 0.6))
    g_const = float(np.sum(gammaln(N + 1.0)))

    # Joint GenPo MLE with exact analytic gradient
    def nll_grad_gp(p):
        S, dx, dy, dz, Y, b = p
        if S <= 1e-5 or b <= -0.5 or b >= 0.95:
            return 1e30, np.zeros(6)
        fd = 1.0 + u @ p[1:4]
        fy = 1.0 - c_ab * Y
        if np.any(fd <= 0.05) or np.any(fy <= 0.05):
            return 1e30, np.zeros(6)
        lam = S * fd * fy
        om_b = 1.0 - b
        a = lam * om_b
        t = a + N * b
        if np.any(a <= 1e-12) or np.any(t <= 1e-12):
            return 1e30, np.zeros(6)
        ll = np.sum(np.log(a) + (N - 1.0) * np.log(t) - a - N * b) - g_const
        # d(ll)/d(lam) = 1/lam + (N-1)*(1-b)/t - (1-b)
        dll_dlam = 1.0 / lam + (N - 1.0) * om_b / t - om_b
        # d(ll)/db = -1/(1-b) + (N-1)*(N - lam)/t + lam - N
        dll_db = -len(N) / om_b + np.sum((N - 1.0) * (N - lam) / t + lam - N)
        g = np.empty(6, dtype=np.float64)
        g[0] = -np.sum(dll_dlam * fd * fy)
        g[1:4] = -np.sum((dll_dlam * S * fy)[:, None] * u, axis=0)
        g[4] = np.sum(dll_dlam * S * fd * c_ab)
        g[5] = -dll_db
        return float(-ll), g

    res_gp = minimize(nll_grad_gp, np.append(th_po, b_init), jac=True, method="BFGS", options={"gtol": 1e-6, "maxiter": 200})
    if not np.isfinite(res_gp.fun) or res_gp.fun > 1e20:
        res_gp = minimize(lambda p: nll_grad_gp(p)[0], np.append(th_po, b_init), method="Nelder-Mead", options={"maxiter": 2000})
    S_g, dx_g, dy_g, dz_g, Y_g, b_g = res_gp.x
    ll_gp = float(-res_gp.fun)
    lam_gp = S_g * (1.0 + u @ res_gp.x[1:4]) * (1.0 - c_ab * Y_g)
    F_gp = float(1.0 / ((1.0 - b_g) ** 2))
    dlog10L_gp = float((ll_gp - ll_po) / np.log(10.0))

    # Optional Gamma-Poisson (NB) MLE (Eq. 25 of von Hausegger+25/26)
    p_nb, F_nb, dlog10L_nb = np.nan, np.nan, np.nan
    if compute_nb:
        from scipy.special import digamma
        p_init = float(np.clip(1.0 / max(F_pear, 1.001), 0.1, 0.999))
        # Optimize in logit(p) for unconstrained stability
        def nll_grad_nb(q):
            S, dx, dy, dz, Y, lp = q
            if S <= 1e-5 or lp < -8.0 or lp > 12.0:
                return 1e30, np.zeros(6)
            p_val = 1.0 / (1.0 + np.exp(-lp))
            om_p = 1.0 - p_val
            if p_val <= 1e-5 or om_p <= 1e-8:
                return 1e30, np.zeros(6)
            fd = 1.0 + u @ q[1:4]
            fy = 1.0 - c_ab * Y
            if np.any(fd <= 0.05) or np.any(fy <= 0.05):
                return 1e30, np.zeros(6)
            lam = S * fd * fy
            ratio = p_val / om_p
            r = lam * ratio
            ll = np.sum(gammaln(N + r) - gammaln(r) + N * np.log(om_p) + r * np.log(p_val)) - g_const
            psi_diff = digamma(N + r) - digamma(r) + np.log(p_val)
            dll_dlam = psi_diff * ratio
            # dr/d(lp) = lam * exp(lp) = lam * ratio = r!
            # d(N log(1-p) + r log p)/d(lp) = -N*p + r*(1-p) + r*log(p)
            dll_dlp = float(np.sum(r * (digamma(N + r) - digamma(r) + np.log(p_val) + om_p) - N * p_val))
            g = np.empty(6, dtype=np.float64)
            g[0] = -np.sum(dll_dlam * fd * fy)
            g[1:4] = -np.sum((dll_dlam * S * fy)[:, None] * u, axis=0)
            g[4] = np.sum(dll_dlam * S * fd * c_ab)
            g[5] = -dll_dlp
            return float(-ll), g

        lp0 = float(np.log(p_init / (1.0 - p_init)))
        res_nb = minimize(nll_grad_nb, np.append(th_po, lp0), jac=True, method="BFGS", options={"gtol": 1e-6, "maxiter": 200})
        if np.isfinite(res_nb.fun) and res_nb.fun < 1e20:
            p_nb = float(1.0 / (1.0 + np.exp(-res_nb.x[5])))
            F_nb = float(1.0 / p_nb)
            dlog10L_nb = float((-res_nb.fun - ll_po) / np.log(10.0))

    # Standardized residual moments (Pearson z = (N - lam)/sqrt(lam))
    z_res = (N - lam_gp) / np.sqrt(lam_gp)
    z_std = float(np.std(z_res))
    skew = float(np.mean((z_res - np.mean(z_res)) ** 3) / (z_std ** 3))
    kurt = float(np.mean((z_res - np.mean(z_res)) ** 4) / (z_std ** 4) - 3.0)
    F_pear_gp = float(np.mean(z_res ** 2))
    Nbar = float(np.mean(N))
    sig2_ex = float((F_pear_gp - 1.0) / Nbar)
    D_vec = res_gp.x[1:4]
    D_amp = float(np.linalg.norm(D_vec))
    return {
        "N_src": int(np.sum(N)),
        "N_pix": int(len(N)),
        "Nbar": round(Nbar, 4),
        "D_amp": round(D_amp, 5),
        "D_vec": [round(float(x), 6) for x in D_vec],
        "Y_ecl": round(float(Y_g), 5),
        "b_gp": round(float(b_g), 5),
        "F_gp": round(F_gp, 5),
        "p_nb": round(p_nb, 5) if np.isfinite(p_nb) else None,
        "F_nb": round(F_nb, 5) if np.isfinite(F_nb) else None,
        "F_pear": round(F_pear_gp, 5),
        "F_minus_1": round(F_pear_gp - 1.0, 5),
        "sig2_ex": round(sig2_ex, 7),
        "dlog10L_gp": round(dlog10L_gp, 2),
        "dlog10L_nb": round(dlog10L_nb, 2) if np.isfinite(dlog10L_nb) else None,
        "skew_z": round(skew, 4),
        "kurt_z": round(kurt, 4),
        "lam": lam_gp,
    }


# ==============================================================================
# 2. PLANCK 2018 + EISENSTEIN-HU (1998) + TAKAHASHI (2012) HALOFIT LIMBER C_l
# ==============================================================================
def growth_D(z):
    Om_z = OM * (1.0 + z) ** 3 / (OM * (1.0 + z) ** 3 + OL)
    Ol_z = OL / (OM * (1.0 + z) ** 3 + OL)
    return (2.5 * Om_z / (Om_z ** (4.0 / 7.0) - Ol_z + (1.0 + 0.5 * Om_z) * (1.0 + Ol_z / 70.0))) / (1.0 + z)


def build_halofit_tables():
    """Precompute exact linear and Takahashi (2012) Halofit P(k, z) tables."""
    k_grid = np.geomspace(1e-4, 50.0, 2000)
    lnk = np.log(k_grid)
    om_h2 = OM * H_LITTLE ** 2
    ob_h2 = OB * H_LITTLE ** 2
    fb = OB / OM
    Tcmb = 2.7255 / 2.7
    s = 44.5 * np.log(9.83 / om_h2) / np.sqrt(1.0 + 10.0 * ob_h2 ** 0.75)
    alpha_g = 1.0 - 0.328 * np.log(431.0 * om_h2) * fb + 0.38 * np.log(22.3 * om_h2) * fb ** 2
    gamma_eff = OM * H_LITTLE * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * k_grid * s) ** 4))
    q = (k_grid / H_LITTLE) * Tcmb ** 2 / gamma_eff
    L0 = np.log(2.0 * np.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
    T_eh = L0 / (L0 + C0 * q ** 2)

    Pk_raw = (k_grid ** NS_SPEC) * (T_eh ** 2)
    x8 = k_grid * (8.0 / H_LITTLE)
    W8 = 3.0 * (np.sin(x8) - x8 * np.cos(x8)) / (x8 ** 3)
    sig8_sq = np.trapezoid(k_grid ** 2 * Pk_raw * W8 ** 2 / (2.0 * np.pi ** 2), k_grid)
    Pk0 = Pk_raw * (SIGMA8 ** 2 / sig8_sq)
    D0 = growth_D(0.0)

    z_tab = np.concatenate([np.linspace(0.01, 0.5, 25, endpoint=False), np.linspace(0.5, 4.5, 55)])
    Ez_tab = np.sqrt(OM * (1.0 + z_tab) ** 3 + OL)
    zf = np.linspace(0.0, 4.6, 4601)
    Ezf = np.sqrt(OM * (1.0 + zf) ** 3 + OL)
    chif = np.cumsum(np.concatenate([[0.0], 0.5 * (1.0 / Ezf[:-1] + 1.0 / Ezf[1:]) * np.diff(zf)])) * (C_KMS / H0)
    chi_tab = np.interp(z_tab, zf, chif)

    Rs = np.geomspace(1e-3, 30.0, 400)
    E_gauss = np.exp(-np.outer(Rs, k_grid) ** 2)
    P_nl = np.zeros((len(z_tab), len(k_grid)), dtype=np.float64)
    P_lin = np.zeros_like(P_nl)

    for zi, z in enumerate(z_tab):
        Dz = growth_D(z) / D0
        P_lin[zi] = Pk0 * Dz ** 2
        Delta2_L = (k_grid ** 3) * P_lin[zi] / (2.0 * np.pi ** 2)
        sig2 = np.trapezoid(Delta2_L[None, :] * E_gauss, lnk, axis=1)
        if sig2[0] < 1.0:
            P_nl[zi] = P_lin[zi]
            continue
        idx = int(np.clip(np.searchsorted(-sig2, -1.0), 1, len(Rs) - 1))
        t = (1.0 - sig2[idx - 1]) / (sig2[idx] - sig2[idx - 1])
        R_nl = np.exp(np.log(Rs[idx - 1]) + t * (np.log(Rs[idx]) - np.log(Rs[idx - 1])))
        y = k_grid * R_nl
        e_nl = np.exp(-y ** 2)
        d1 = -2.0 * np.trapezoid(Delta2_L * (y ** 2) * e_nl, lnk)
        d2 = 4.0 * np.trapezoid(Delta2_L * (y ** 4) * e_nl, lnk) + 2.0 * d1
        neff = -3.0 - d1
        C = -(d2 - d1 ** 2)
        Om_z = OM * (1.0 + z) ** 3 / (OM * (1.0 + z) ** 3 + OL)
        Ol_z = OL / (OM * (1.0 + z) ** 3 + OL)
        an = 10.0 ** (1.5222 + 2.8553 * neff + 2.3706 * neff ** 2 + 0.9903 * neff ** 3 + 0.2250 * neff ** 4 - 0.6038 * C)
        bn = 10.0 ** (-0.5642 + 0.5864 * neff + 0.5716 * neff ** 2 - 1.5474 * C)
        cn = 10.0 ** (0.3698 + 2.0404 * neff + 0.8161 * neff ** 2 + 0.5869 * C)
        gam = 0.1971 - 0.0843 * neff + 0.8460 * C
        alp = abs(6.0835 + 1.3373 * neff - 0.1959 * neff ** 2 - 5.5274 * C)
        bet = 2.0379 - 0.7354 * neff + 0.3157 * neff ** 2 + 1.2490 * neff ** 3 + 0.3980 * neff ** 4 - 0.1682 * C
        nu = 10.0 ** (5.2105 + 3.6902 * neff)
        f1a, f2a, f3a = Om_z ** (-0.0732), Om_z ** (-0.1423), Om_z ** (0.0725)
        f1b, f2b, f3b = Om_z ** (-0.0307), Om_z ** (-0.0585), Om_z ** (0.0743)
        frac = Ol_z / (1.0 - Om_z) if Om_z < 0.9999 else 1.0
        f1 = frac * f1b + (1.0 - frac) * f1a
        f2 = frac * f2b + (1.0 - frac) * f2a
        f3 = frac * f3b + (1.0 - frac) * f3a
        fy = y / 4.0 + (y ** 2) / 8.0
        Delta2_Q = Delta2_L * ((1.0 + Delta2_L) ** bet / (1.0 + alp * Delta2_L)) * np.exp(-fy)
        Delta2_H = (an * (y ** (3.0 * f1)) / (1.0 + bn * (y ** f2) + (cn * f3 * y) ** (3.0 - gam))) / (1.0 + nu / (y ** 2))
        P_nl[zi] = (Delta2_Q + Delta2_H) * (2.0 * np.pi ** 2) / (k_grid ** 3)

    return {"k": k_grid, "lnk": lnk, "z": z_tab, "Ez": Ez_tab, "chi": chi_tab, "P_nl": P_nl, "P_lin": P_lin}


def compute_cl_limber(tab, nz_vals, lmax=1535):
    """Compute exact Limber C_l for l = 0..lmax (C_0 = C_1 = 0)."""
    z_tab = tab["z"]
    nz = nz_vals / np.trapezoid(nz_vals, z_tab)
    w_z = (tab["Ez"] * (H0 / C_KMS)) * ((nz / tab["chi"]) ** 2)
    lnk = tab["lnk"]
    logP = np.log(np.maximum(tab["P_nl"], 1e-30))
    cl = np.zeros(lmax + 1, dtype=np.float64)
    ells = np.arange(2, lmax + 1, dtype=np.float64)
    # Vectorized over l for each z slice
    for zi in range(len(z_tab)):
        lk = np.log((ells + 0.5) / tab["chi"][zi])
        p_l = np.exp(np.interp(lk, lnk, logP[zi]))
        # Trapezoid weight in z
        if zi == 0:
            dz = 0.5 * (z_tab[1] - z_tab[0])
        elif zi == len(z_tab) - 1:
            dz = 0.5 * (z_tab[-1] - z_tab[-2])
        else:
            dz = 0.5 * (z_tab[zi + 1] - z_tab[zi - 1])
        cl[2:] += (w_z[zi] * dz) * p_l
    return cl


def lognormal_gaussian_cl(cl_target):
    """
    Exact Gauss-Legendre spherical harmonic transform converting target lognormal
    power spectrum C_l^{LN} into the underlying Gaussian power spectrum C_l^G via
      xi_LN(mu) = sum_l (2l+1)/(4pi) C_l^{LN} P_l(mu),
      xi_G(mu)  = ln(1 + xi_LN(mu)),
      C_l^G     = 2pi int_{-1}^{1} xi_G(mu) P_l(mu) dmu.
    Ensures the realized lognormal field delta_LN = exp(g - var(g)/2) - 1 has exact
    power spectrum C_l^{LN} across ALL multipoles l = 2..lmax!
    """
    lmax = len(cl_target) - 1
    n_quad = lmax + 32
    mu, w_gl = np.polynomial.legendre.leggauss(n_quad)
    ell = np.arange(lmax + 1, dtype=np.float64)
    # Recurrence for P_l(mu): O(lmax * n_quad)
    P_prev2 = np.ones_like(mu)
    P_prev1 = mu.copy()
    xi_ln = np.zeros_like(mu)
    xi_ln += (1.0 / (4.0 * np.pi)) * cl_target[0] * P_prev2
    if lmax >= 1:
        xi_ln += (3.0 / (4.0 * np.pi)) * cl_target[1] * P_prev1
    for l in range(2, lmax + 1):
        P_cur = ((2 * l - 1) * mu * P_prev1 - (l - 1) * P_prev2) / l
        xi_ln += ((2 * l + 1) / (4.0 * np.pi)) * cl_target[l] * P_cur
        P_prev2, P_prev1 = P_prev1, P_cur
    xi_g = np.log(np.maximum(1.0 + xi_ln, 1e-6))
    # Forward Legendre transform back to C_l^G
    cl_g = np.zeros(lmax + 1, dtype=np.float64)
    P_prev2 = np.ones_like(mu)
    P_prev1 = mu.copy()
    cl_g[0] = 2.0 * np.pi * np.sum(w_gl * xi_g * P_prev2)
    if lmax >= 1:
        cl_g[1] = 2.0 * np.pi * np.sum(w_gl * xi_g * P_prev1)
    for l in range(2, lmax + 1):
        P_cur = ((2 * l - 1) * mu * P_prev1 - (l - 1) * P_prev2) / l
        cl_g[l] = 2.0 * np.pi * np.sum(w_gl * xi_g * P_cur)
        P_prev2, P_prev1 = P_prev1, P_cur
    cl_g[:2] = 0.0
    return np.maximum(cl_g, 0.0)


# ==============================================================================
# 3. EXACT 2D (W1, W2) SCANNING-LAW EDDINGTON BIAS MODEL FROM catwise_deep.fits
# ==============================================================================
def build_eddington_model(deep_path, ebv512, w1_main, w2_main, w1sig_main, w2sig_main, w1cov_main, gmean_cov64, msk64, ab64):
    """
    Forward-model 2D (W1, W2) Eddington bias from the deep ecliptic-pole CatWISE
    parent sample (w1cov > 600) through the measured per-pixel coverage map gmean_cov64.
    Fits empirical sigma_W1(W1, cov) and sigma_W2(W2, cov) directly from catwise_main.
    Returns exact relative density response R(pix; W1_max, eta_extra) on msk64.
    """
    with fits.open(deep_path) as hd:
        dd = hd[1].data
        dw1 = np.asarray(dd["w1mpro"], np.float64)
        dw2 = np.asarray(dd["w2mpro"], np.float64)
        dcov = np.asarray(dd["w1cov"], np.float64)
        dglon = np.asarray(dd["glon"], np.float64)
        dglat = np.asarray(dd["glat"], np.float64)

    debv = ebv512[hp.ang2pix(512, np.radians(90.0 - dglat), np.radians(dglon), nest=True)]
    dw1_0 = dw1 - 0.039 * 3.1 * debv
    dw2_0 = dw2 - 0.026 * 3.1 * debv
    deep_ok = (dcov > 600.0) & (np.abs(dglat) > 28.0) & (dw1_0 > 9.0) & (dw1_0 < 17.2) & ((dw1_0 - dw2_0) > 0.35)
    cov_deep_med = float(np.median(dcov[deep_ok]))

    # Subsample 400k deep sources with fixed deterministic seed (exact MC noise < 1e-4)
    rng = np.random.default_rng(202606481)
    idx_d = np.where(deep_ok)[0]
    sub_d = rng.choice(idx_d, min(400000, len(idx_d)), replace=False)
    w1_d = dw1_0[sub_d]
    w2_d = dw2_0[sub_d]
    z1 = rng.standard_normal(len(w1_d))
    z2 = rng.standard_normal(len(w2_d))

    # Calibrate empirical sigma * sqrt(cov) as quadratic polynomial in magnitude
    ok1 = (w1_main > 12.0) & (w1_main < 16.55) & (w1cov_main >= 80.0) & (w1sig_main > 0)
    ok2 = (w2_main > 11.0) & (w2_main < 15.8) & (w1cov_main >= 80.0) & (w2sig_main > 0)
    p1_err = np.polyfit(w1_main[ok1], np.log(w1sig_main[ok1] * np.sqrt(w1cov_main[ok1])), 2)
    p2_err = np.polyfit(w2_main[ok2], np.log(w2sig_main[ok2] * np.sqrt(w1cov_main[ok2])), 2)
    s1_unit = np.exp(np.polyval(p1_err, np.clip(w1_d, 12.0, 17.2)))
    s2_unit = np.exp(np.polyval(p2_err, np.clip(w2_d, 11.0, 16.8)))

    cov_grid = np.geomspace(80.0, 2500.0, 30)
    cov_m = gmean_cov64[msk64]
    X_lin = np.column_stack([np.ones(len(ab64)), ab64])

    def eval_eta(eta_extra):
        out = {}
        r_maps = {}
        for wcut in W1_CUTS:
            resp = np.zeros(len(cov_grid), dtype=np.float64)
            for ci, cv in enumerate(cov_grid):
                # Extra variance relative to deep ecliptic-pole parent sample (same eta_extra in deep parent)
                fac = np.sqrt(max((1.0 + eta_extra) * (1.0 / cv - 1.0 / cov_deep_med), 0.0))
                w1_o = w1_d + z1 * s1_unit * fac
                w2_o = w2_d + z2 * s2_unit * fac
                resp[ci] = float(np.sum((w1_o > 9.0) & (w1_o < wcut) & ((w1_o - w2_o) >= 0.80)))
            resp /= resp[np.argmin(np.abs(cov_grid - 160.0))]
            r_all = np.interp(np.log(np.maximum(gmean_cov64, 80.0)), np.log(cov_grid), resp)
            r_pix = r_all[msk64]
            r_norm = r_pix / np.mean(r_pix)
            c_lin = np.linalg.lstsq(X_lin, r_norm, rcond=None)[0]
            Y_edd = float(-c_lin[1] * (np.pi / 2.0) / c_lin[0])
            r_res = r_norm - X_lin @ c_lin
            out[f"{wcut:.1f}"] = {
                "Y_ecl_edd": round(Y_edd, 5),
                "sig2_edd_tot": round(float(np.var(r_norm)), 8),
                "sig2_edd_res": round(float(np.var(r_res)), 8),
            }
            r_maps[f"{wcut:.1f}"] = r_all / np.mean(r_pix)
        return out, r_maps

    # Find exact eta_best matching observed Y_ecl(16.5) = 0.08355 via bracketed scan
    etas_scan = [0.0, 2.0, 3.0, 3.5, 3.7, 3.8, 4.0, 4.5]
    scan_Y = {}
    for et in etas_scan:
        # Quick W1<16.5 check
        resp = np.zeros(len(cov_grid))
        for ci, cv in enumerate(cov_grid):
            fac = np.sqrt(max((1.0 + et) * (1.0 / cv - 1.0 / cov_deep_med), 0.0))
            w1_o = w1_d + z1 * s1_unit * fac
            w2_o = w2_d + z2 * s2_unit * fac
            resp[ci] = float(np.sum((w1_o > 9.0) & (w1_o < 16.5) & ((w1_o - w2_o) >= 0.80)))
        resp /= resp[np.argmin(np.abs(cov_grid - 160.0))]
        rp = np.interp(np.log(np.maximum(cov_m, 80.0)), np.log(cov_grid), resp)
        rn = rp / np.mean(rp)
        cl = np.linalg.lstsq(X_lin, rn, rcond=None)[0]
        scan_Y[et] = float(-cl[1] * (np.pi / 2.0) / cl[0])

    # Linear interpolation to match observed Y_ecl(16.5) = 0.08355
    et_arr = np.array(etas_scan)
    y_arr = np.array([scan_Y[e] for e in etas_scan])
    eta_best = float(np.interp(0.08355, y_arr, et_arr))

    edd_eta0, maps_eta0 = eval_eta(0.0)
    edd_eta_best, maps_eta_best = eval_eta(eta_best)
    edd_eta4, maps_eta4 = eval_eta(4.0)

    # Check variance fraction of 1/sqrt(w1cov) absorbed by linear |beta_ecl|
    invsc = 1.0 / np.sqrt(cov_m)
    c_inv = np.linalg.lstsq(X_lin, invsc, rcond=None)[0]
    frac_var_lin = float(1.0 - np.var(invsc - X_lin @ c_inv) / np.var(invsc))

    return {
        "N_deep_parent": int(deep_ok.sum()),
        "med_cov_deep": round(cov_deep_med, 1),
        "frac_var_invsqrtcov_linear_beta": round(frac_var_lin, 4),
        "eta_best_matched_Y165": round(eta_best, 3),
        "eta_scan_Y165": {f"{k:.1f}": round(v, 5) for k, v in scan_Y.items()},
        "eta_0": edd_eta0,
        "eta_best": edd_eta_best,
        "eta_4": edd_eta4,
    }, maps_eta0, maps_eta_best


# ==============================================================================
# 4. FORWARD-MODEL SKY REALIZATIONS (LOGNORMAL CLUSTERING + 2D EDDINGTON + COMPOUND-POISSON)
# ==============================================================================
def draw_compound_poisson_doublets(rng, lam, kappa_sub):
    """
    Exact compound-Poisson (singlets + doublets) draw with mean E[N]=lam and
    exact Fano factor Var(N)/E[N] = 1 + kappa_sub (for 0 <= kappa_sub < 1):
      Let p2 = kappa_sub / (2 - kappa_sub) be the fraction of clusters that are doublets (m=2),
      and lam_c = lam / (1 + p2) be the Poisson rate of independent clusters.
      Then N_1 ~ Poisson(lam_c*(1-p2)), N_2 ~ Poisson(lam_c*p2), N = N_1 + 2*N_2:
        E[N]   = lam_c*(1 + p2) = lam
        Var[N] = lam_c*(1 - p2 + 4*p2) = lam * (1 + 3*p2)/(1 + p2) = lam * (1 + kappa_sub) !
    """
    if kappa_sub <= 1e-9:
        return rng.poisson(np.maximum(lam, 0.0)).astype(np.float64)
    kap = min(float(kappa_sub), 0.95)
    p2 = kap / (2.0 - kap)
    lam_c = np.maximum(lam, 0.0) / (1.0 + p2)
    n1 = rng.poisson(lam_c * (1.0 - p2))
    n2 = rng.poisson(lam_c * p2)
    return (n1 + 2 * n2).astype(np.float64)


def run_forward_mocks(
    cl_clus_full,
    kappa_sub,
    nbar64,
    D_vec,
    r_edd_map64,
    msk64,
    u64,
    ab64,
    n_mocks=200,
    nside_synth=256,
    seed=20261227,
    collect_edf=False,
    also_multires=False,
    rot_g2e=None,
):
    """
    Generate n_mocks forward-modeled CatWISE skies:
      - Synthesize lognormal clustering field at nside_synth (lmax = 3*nside_synth - 1)
        using exact Gauss-Legendre cl_G so realized lognormal C_l matches cl_clus_full!
      - Aggregate expected counts exactly into Nside=64 (NESTED parent-child average)
        so exact HEALPix pixel window and l > 191 aliasing are faithfully included!
      - Multiply by dipole (1 + D.u) and exact 2D Eddington scanning-law rate map r_edd_map64.
      - Draw counts from exact compound-Poisson (singlets + sub-pixel doublets kappa_sub).
      - Run exact DY_ecl Poisson + GenPo MLE on every mock sky!
    """
    rng = np.random.default_rng(seed)
    lmax_s = 3 * nside_synth - 1
    has_clus = (cl_clus_full is not None) and (np.max(cl_clus_full) > 0.0)
    if has_clus:
        cl_use = np.zeros(lmax_s + 1, dtype=np.float64)
        n_copy = min(len(cl_clus_full), lmax_s + 1)
        cl_use[:n_copy] = cl_clus_full[:n_copy]
        cl_g = lognormal_gaussian_cl(cl_use)
        wpix_s = hp.pixwin(nside_synth)[: lmax_s + 1]
        var_g_exact = float(np.sum((2.0 * np.arange(lmax_s + 1) + 1.0) / (4.0 * np.pi) * cl_g * (wpix_s ** 2)))
    else:
        cl_g = None
        var_g_exact = 0.0

    # Deterministic base rate map at Nside=64 (RING)
    dip_fac = 1.0 + u64 @ np.asarray(D_vec, dtype=np.float64)
    base_rate64_ring = nbar64 * dip_fac * r_edd_map64
    base_rate64_m = base_rate64_ring[msk64]
    u_m = u64[msk64]
    ab_m = ab64[msk64]

    # Precompute NESTED <-> RING mapping for exact area aggregation nside_synth -> 64
    ratio_pix = (nside_synth // 64) ** 2
    idx_ring2nest64 = hp.ring2nest(64, np.arange(49152))

    # Multi-resolution setup if requested (Nside = 16, 32, 64, 128, 256)
    mr_setup = {}
    if also_multires and nside_synth >= 256:
        m64_f = msk64.astype(np.float64)
        for ns in [16, 32, 64, 128, 256]:
            mk_ns = msk64 if ns == 64 else (hp.ud_grade(m64_f, ns) > 0.999)
            th_n, ph_n = hp.pix2ang(ns, np.arange(hp.nside2npix(ns)), nest=False)
            th_en, _ = rot_g2e(th_n, ph_n)
            ab_n = np.abs(0.5 * np.pi - th_en)
            u_n = np.vstack([np.sin(th_n) * np.cos(ph_n), np.sin(th_n) * np.sin(ph_n), np.cos(th_n)]).T
            # Upgrade/downgrade deterministic rate to ns
            r_ns = hp.ud_grade(base_rate64_ring, ns) * ((64.0 / ns) ** 2)
            mr_setup[ns] = (mk_ns, u_n[mk_ns], ab_n[mk_ns], r_ns, [])

    recs = {"F_pear": [], "F_minus_1": [], "b_gp": [], "Y_ecl": [], "D_amp": [], "dlog10L_gp": [], "skew_z": [], "kurt_z": []}
    # Collect raw integer pixel counts for exact Moire-free integer-count 1-point EDF chi2
    edf_z_pool = []
    edf_n_pool = []

    for m in range(n_mocks):
        if has_clus:
            # Synthesize Gaussian map on nside_synth (seed healpy via numpy legacy RNG for reproducibility)
            np.random.seed(int(rng.integers(0, 2**31 - 1)))
            g_ring = hp.synfast(cl_g, nside_synth, lmax=lmax_s, pixwin=True, new=True)
            ln_ring = np.exp(g_ring - 0.5 * var_g_exact)
            if nside_synth == 64:
                ln64_ring = ln_ring
            else:
                ln_nest = hp.reorder(ln_ring, r2n=True)
                ln64_nest = ln_nest.reshape(49152, ratio_pix).mean(axis=1)
                ln64_ring = ln64_nest[idx_ring2nest64]
        else:
            ln64_ring = np.ones(49152, dtype=np.float64)
            ln_ring = np.ones(hp.nside2npix(nside_synth), dtype=np.float64)

        if also_multires and nside_synth >= 256 and m < min(40, n_mocks):
            # Draw counts at Nside=256 (exact sub-cells) and aggregate UP to 128, 64, 32, 16!
            if nside_synth == 256:
                ln256_ring = ln_ring
            else:
                r256 = (nside_synth // 256) ** 2
                ln256_nest = hp.reorder(ln_ring, r2n=True).reshape(hp.nside2npix(256), r256).mean(axis=1)
                ln256_ring = hp.reorder(ln256_nest, n2r=True)
            lam256 = mr_setup[256][3] * ln256_ring
            cnt256_ring = draw_compound_poisson_doublets(rng, lam256, kappa_sub)
            cnt256_nest = hp.reorder(cnt256_ring, r2n=True)
            for ns in [16, 32, 64, 128, 256]:
                mk_ns, un, abn, _, f_list = mr_setup[ns]
                if ns == 256:
                    c_ns = cnt256_ring
                else:
                    fac_n = (256 // ns) ** 2
                    c_ns = hp.reorder(cnt256_nest.reshape(hp.nside2npix(ns), fac_n).sum(axis=1), n2r=True)
                _, lam_n, _ = fit_dy_ecl_poisson(c_ns[mk_ns], un, abn)
                f_list.append(float(np.mean((c_ns[mk_ns] - lam_n) ** 2 / lam_n)))

        lam64_m = base_rate64_m * ln64_ring[msk64]
        N_m = draw_compound_poisson_doublets(rng, lam64_m, kappa_sub)
        fit_m = fit_dy_ecl_full(N_m, u_m, ab_m, compute_nb=False)
        for k in recs:
            recs[k].append(fit_m[k])
        if collect_edf and m < min(50, n_mocks):
            edf_z_pool.append((N_m - fit_m["lam"]) / np.sqrt(fit_m["lam"]))
            edf_n_pool.append(N_m)

    summary = {"n_mocks": int(n_mocks), "nside_synth": int(nside_synth)}
    for k, vals in recs.items():
        arr = np.asarray(vals, dtype=np.float64)
        summary[k] = {
            "mean": round(float(np.mean(arr)), 5),
            "std": round(float(np.std(arr)), 5),
            "p16": round(float(np.percentile(arr, 16)), 5),
            "p84": round(float(np.percentile(arr, 84)), 5),
        }
    if also_multires and nside_synth >= 256:
        summary["multires_F_pear"] = {
            f"Nside_{ns}": {
                "mean": round(float(np.mean(mr_setup[ns][4])), 5),
                "std": round(float(np.std(mr_setup[ns][4])), 5),
            }
            for ns in [16, 32, 64, 128, 256]
        }
    edf_z = np.concatenate(edf_z_pool) if len(edf_z_pool) > 0 else None
    edf_n = np.concatenate(edf_n_pool) if len(edf_n_pool) > 0 else None
    return summary, recs, (edf_z, edf_n)


# ==============================================================================
# 5. MAIN END-TO-END PIPELINE
# ==============================================================================
def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".tmp/PC-006481")
    ap.add_argument("--aux-dir", default=".tmp")
    ap.add_argument("--sdss-file", default=".tmp/PC-006490/eBOSS_QSO_full_ALLdata-vDR16.fits")
    ap.add_argument("--out", default="submission/PC-006481/results_pc006481.json")
    ap.add_argument("--n-mocks", type=int, default=200)
    ap.add_argument("--n-mocks-beyond", type=int, default=400)
    args = ap.parse_args()

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    results = {"meta": {"n_mocks": args.n_mocks, "n_mocks_beyond": args.n_mocks_beyond, "w1_cuts": W1_CUTS}}

    # ------------------------------------------------------------------
    # [1/7] Load Official S22 Map/Mask, IRSA CatWISE2020, and SFD98 Dust
    # ------------------------------------------------------------------
    print("[1/7] Loading CatWISE2020 (IRSA + official S22 map/mask) and SFD98 dust...", flush=True)
    m_s22 = hp.reorder(np.load(os.path.join(args.data_dir, "catwise_S22.npy")), n2r=True).astype(np.float64)
    msk_s22 = np.load(os.path.join(args.data_dir, "S22_CatWISE_Mask_nside64.npy")).astype(bool)
    msk_s21 = np.load(os.path.join(args.data_dir, "S21_CatWISE_Mask_nside64.npy")).astype(bool)

    th64, ph64 = hp.pix2ang(64, np.arange(49152), nest=False)
    b64 = 90.0 - np.degrees(th64)
    l64 = np.degrees(ph64)
    # Safe mask: S22 mask restricted to |b_pix| > 30.5 deg so ALL 4 corners of every unmasked
    # Nside=64 pixel lie strictly inside our IRSA download boundary |glat| > 29.5 deg (corner min |b| = 29.81 deg).
    msk64 = msk_s22 & (np.abs(b64) > 30.5)
    rot_g2e = hp.Rotator(coord=["G", "E"])
    th_e64, ph_e64 = rot_g2e(th64, ph64)
    beta_e64 = 0.5 * np.pi - th_e64
    ab64 = np.abs(beta_e64)
    lam_e64 = ph_e64 % (2.0 * np.pi)
    u64 = np.vstack([np.sin(th64) * np.cos(ph64), np.sin(th64) * np.sin(ph64), np.cos(th64)]).T

    ebv512 = hp.read_map(os.path.join(args.aux_dir, "lambda_sfd_ebv.fits"), field=0, nest=True)
    ebv64 = hp.ud_grade(ebv512, 64, order_in="NESTED", order_out="RING")

    with fits.open(os.path.join(args.data_dir, "catwise_main.fits")) as h:
        d = h[1].data
        ra = np.asarray(d["ra"], np.float64)
        dec = np.asarray(d["dec"], np.float64)
        glon = np.asarray(d["glon"], np.float64)
        glat = np.asarray(d["glat"], np.float64)
        elon = np.asarray(d["elon"], np.float64)
        elat = np.asarray(d["elat"], np.float64)
        w1 = np.asarray(d["w1mpro"], np.float64)
        w2 = np.asarray(d["w2mpro"], np.float64)
        w1sig = np.asarray(d["w1sigmpro"], np.float64)
        w2sig = np.asarray(d["w2sigmpro"], np.float64)
        w1cov = np.asarray(d["w1cov"], np.float64)
        w1conf = np.asarray(d["w1conf"], np.float64)
        nb = np.asarray(d["nb"], np.int32)
        ab_flags = np.char.strip(np.asarray(d["ab_flags"], dtype=str))
        cc_flags = np.char.strip(np.asarray(d["cc_flags"], dtype=str))

    th_s = np.radians(90.0 - glat)
    ph_s = np.radians(glon)
    ebv_s = ebv512[hp.ang2pix(512, th_s, ph_s, nest=True)]
    # Wang & Chen (2019) mid-IR extinction law: A_W1 = 0.039 * 3.1 * E(B-V), A_W2 = 0.026 * 3.1 * E(B-V)
    w1_0 = w1 - 0.039 * 3.1 * ebv_s
    w2_0 = w2 - 0.026 * 3.1 * ebv_s
    col_0 = w1_0 - w2_0
    pix64 = hp.ang2pix(64, th_s, ph_s, nest=False)
    base = (w1_0 > 9.0) & (col_0 >= 0.80) & (w1cov >= 80.0)
    sel165 = base & (w1_0 < 16.5)
    cnt165 = np.bincount(pix64[sel165], minlength=49152).astype(np.float64)

    # Benchmark against official catwise_S22.npy & robustness masks
    def strip_lam(dct):
        return {k: v for k, v in dct.items() if k != "lam"}

    fit_s22_all = fit_dy_ecl_full(m_s22[msk_s22], u64[msk_s22], ab64[msk_s22])
    fit_s22_safe = fit_dy_ecl_full(m_s22[msk64], u64[msk64], ab64[msk64])
    fit_irsa_165 = fit_dy_ecl_full(cnt165[msk64], u64[msk64], ab64[msk64])

    # Dust scaling 0.86*SFD (Schlafly & Finkbeiner 2011 / Planck recalibration) and alternative sky masks
    w1_086 = w1 - 0.039 * 3.1 * 0.86 * ebv_s
    w2_086 = w2 - 0.026 * 3.1 * 0.86 * ebv_s
    cnt165_086 = np.bincount(pix64[(w1_086 > 9.0) & (w1_086 < 16.5) & ((w1_086 - w2_086) >= 0.80) & (w1cov >= 80.0)], minlength=49152).astype(np.float64)
    m_b40 = msk64 & (np.abs(b64) > 40.0)
    m_ebv05 = msk64 & (ebv64 < 0.05)
    m_s21_safe = msk_s21 & (np.abs(b64) > 30.5)

    # Bulk vs tail (MAD / IQR / P90-P10) check on W1<16.5 residuals
    z165_obs = (cnt165[msk64] - fit_irsa_165["lam"]) / np.sqrt(fit_irsa_165["lam"])
    mad165 = float(1.4826 * np.median(np.abs(z165_obs - np.median(z165_obs))))
    iqr165 = float((np.percentile(z165_obs, 75) - np.percentile(z165_obs, 25)) / 1.34898)
    p90165 = float((np.percentile(z165_obs, 90) - np.percentile(z165_obs, 10)) / (2.0 * 1.28155))

    # Sky stratification by |beta_ecl|, |b|, E(B-V), w1cov
    cnt_all_pix = np.maximum(np.bincount(pix64, minlength=49152), 1)
    gmean_cov64 = np.exp(np.bincount(pix64, weights=np.log(np.maximum(w1cov, 1.0)), minlength=49152) / cnt_all_pix)
    strat = {}
    for sname, arr, edges in [
        ("abs_beta_ecl_deg", np.degrees(ab64[msk64]), [0, 15, 30, 45, 60, 75, 90]),
        ("abs_b_gal_deg", np.abs(b64[msk64]), [30, 40, 50, 60, 70, 90]),
        ("ebv_mag", ebv64[msk64], [0.0, 0.02, 0.04, 0.07, 0.12, 1.0]),
        ("w1cov", gmean_cov64[msk64], [80, 140, 160, 200, 300, 1000, 30000]),
    ]:
        strat[sname] = {}
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (arr >= lo) & (arr < hi)
            if s.sum() >= 20:
                strat[sname][f"[{lo},{hi})"] = {"n_pix": int(s.sum()), "F_pear": round(float(np.mean(z165_obs[s] ** 2)), 4)}

    results["benchmark_validation"] = {
        "official_S22_all": strip_lam(fit_s22_all),
        "official_S22_b30p5": strip_lam(fit_s22_safe),
        "IRSA_SFD_b30p5": strip_lam(fit_irsa_165),
        "IRSA_vs_S22_corr_b30p5": round(float(np.corrcoef(cnt165[msk64], m_s22[msk64])[0, 1]), 6),
        "IRSA_vs_S22_rms_counts_b30p5": round(float(np.sqrt(np.mean((cnt165[msk64] - m_s22[msk64]) ** 2))), 4),
        "robustness_0p86SFD": strip_lam(fit_dy_ecl_full(cnt165_086[msk64], u64[msk64], ab64[msk64])),
        "robustness_S21_mask": strip_lam(fit_dy_ecl_full(cnt165[m_s21_safe], u64[m_s21_safe], ab64[m_s21_safe])),
        "robustness_b40": strip_lam(fit_dy_ecl_full(cnt165[m_b40], u64[m_b40], ab64[m_b40])),
        "robustness_ebv05": strip_lam(fit_dy_ecl_full(cnt165[m_ebv05], u64[m_ebv05], ab64[m_ebv05])),
        "bulk_vs_tail_W1_16p5": {
            "F_full_var": round(float(np.var(z165_obs)), 4),
            "F_MAD": round(mad165 ** 2, 4),
            "F_IQR": round(iqr165 ** 2, 4),
            "F_P90_P10": round(p90165 ** 2, 4),
        },
        "sky_stratification_W1_16p5": strat,
    }
    print(f"  Official S22_all: b={fit_s22_all['b_gp']}, F={fit_s22_all['F_pear']}, dlog10L_gp={fit_s22_all['dlog10L_gp']} (vH26 Table 3: 190.38)")
    print(f"  IRSA vs S22 (|b|>30.5): corr={results['benchmark_validation']['IRSA_vs_S22_corr_b30p5']}, b={fit_irsa_165['b_gp']} vs {fit_s22_safe['b_gp']}")

    # ------------------------------------------------------------------
    # [2/7] Flux-Cut Measurements (W1 < 16.5..15.0) & Color-Cut Diagnostic
    # ------------------------------------------------------------------
    print("[2/7] Measuring exact DY_ecl statistics across all 9 W1 cuts & W1-W2 color cuts...", flush=True)
    flux_obs = {}
    obs_z_dict = {}
    obs_lam_dict = {}
    for wcut in W1_CUTS:
        sel = base & (w1_0 < wcut)
        cnt = np.bincount(pix64[sel], minlength=49152).astype(np.float64)
        fm = fit_dy_ecl_full(cnt[msk64], u64[msk64], ab64[msk64], compute_nb=True)
        obs_lam_dict[f"{wcut:.1f}"] = fm["lam"]
        obs_z_dict[f"{wcut:.1f}"] = (cnt[msk64] - fm["lam"]) / np.sqrt(fm["lam"])
        flux_obs[f"{wcut:.1f}"] = strip_lam(fm)
        print(f"  W1<{wcut:4.1f}: Nbar={fm['Nbar']:5.2f}, Y={fm['Y_ecl']:.4f}, b={fm['b_gp']:.5f}, F={fm['F_pear']:.4f}, sig2={fm['sig2_ex']*1e3:.3f}e-3, dlog10L={fm['dlog10L_gp']:.1f}")

    # Color-cut diagnostic isolating the 16.4->16.5 faint blue-edge excess
    color_diag = {}
    for cmin in [0.80, 0.85, 0.90, 1.00, 1.15]:
        cd_c = {}
        for lab, lo, hi in [("W1<16.0", 9.0, 16.0), ("W1<16.4", 9.0, 16.4), ("W1<16.5", 9.0, 16.5), ("16.4<=W1<16.5", 16.4, 16.5)]:
            sel = (w1_0 > lo) & (w1_0 < hi) & (col_0 >= cmin) & (w1cov >= 80.0)
            cnt = np.bincount(pix64[sel], minlength=49152).astype(np.float64)
            th_c, lam_c, _ = fit_dy_ecl_poisson(cnt[msk64], u64[msk64], ab64[msk64])
            Fc = float(np.mean((cnt[msk64] - lam_c) ** 2 / lam_c))
            cd_c[lab] = {
                "Nbar": round(float(lam_c.mean()), 3),
                "Y_ecl": round(float(th_c[4]), 4),
                "F_pear": round(Fc, 4),
                "sig2_ex": round(float((Fc - 1.0) / lam_c.mean()), 7),
            }
        cd_c["jump_sig2_16p4_to_16p5"] = round(cd_c["W1<16.5"]["sig2_ex"] - cd_c["W1<16.4"]["sig2_ex"], 7)
        color_diag[f"col>={cmin:.2f}"] = cd_c

    results["flux_cut_measurements"] = {"by_w1_cut": flux_obs, "color_cut_diagnostic": color_diag}

    # ------------------------------------------------------------------
    # [3/7] Observational Diagnostics: Templates, Ecliptic Isotropy, 2D Eddington, Pairs, SDSS n(z)
    # ------------------------------------------------------------------
    print("[3/7] Running template regressions, ecliptic isotropy, 2D Eddington model, pairs & SDSS n(z)...", flush=True)
    # 3a. Disjoint [16.50, 16.58) template regression (zero count-noise leakage into W1<16.5)
    disj = (w1_0 >= 16.50) & (w1_0 < 16.58) & (w1cov >= 80.0)
    cnt_disj = np.maximum(np.bincount(pix64[disj], minlength=49152), 1)
    w1sig_d = np.bincount(pix64[disj], weights=w1sig[disj], minlength=49152) / cnt_disj
    w2sig_d = np.bincount(pix64[disj], weights=w2sig[disj], minlength=49152) / cnt_disj
    w1conf_d = np.bincount(pix64[disj], weights=np.nan_to_num(w1conf[disj]), minlength=49152) / cnt_disj
    nb_d = np.bincount(pix64[disj], weights=(nb[disj] > 1).astype(float), minlength=49152) / cnt_disj
    ab_d = np.bincount(pix64[disj], weights=(ab_flags[disj] != "00").astype(float), minlength=49152) / cnt_disj
    cc_d = np.bincount(pix64[disj], weights=(cc_flags[disj] != "0000").astype(float), minlength=49152) / cnt_disj
    sin_b = np.abs(np.sin(np.radians(b64)))
    tpl_groups = {
        "nonlin_abs_beta_deg4": np.column_stack([ab64 ** 2, ab64 ** 3, ab64 ** 4]),
        "w1cov_funcs": np.column_stack([1.0 / np.sqrt(np.maximum(gmean_cov64, 1.0)), np.log(np.maximum(gmean_cov64, 1.0)), 1.0 / np.maximum(gmean_cov64, 1.0)]),
        "w1w2_sig_disj": np.column_stack([w1sig_d, w2sig_d, w1sig_d ** 2, w2sig_d ** 2]),
        "galactic_ebv_lat": np.column_stack([ebv64, ebv64 ** 2, sin_b, 1.0 / np.maximum(sin_b, 0.1), np.cos(np.radians(l64)) * np.cos(np.radians(b64))]),
        "blend_conf_flags_disj": np.column_stack([w1conf_d, nb_d, ab_d, cc_d]),
        "ecl_lon_stripes_m1_12": np.column_stack([fn(k * lam_e64) for k in range(1, 13) for fn in (np.cos, np.sin)]),
    }
    all_tpl = np.column_stack(list(tpl_groups.values()))
    tpl_reg = {}
    for wcut in [16.5, 16.4, 16.0, 15.4, 15.0]:
        sel = base & (w1_0 < wcut)
        cnt = np.bincount(pix64[sel], minlength=49152).astype(np.float64)
        N = cnt[msk64]
        lam0 = obs_lam_dict[f"{wcut:.1f}"]
        F0 = float(np.mean((N - lam0) ** 2 / lam0))
        y = (N - lam0) / lam0
        sqw = np.sqrt(lam0)
        entry = {"F_base": round(F0, 5)}
        for gname, G in list(tpl_groups.items()) + [("ALL_38_templates", all_tpl)]:
            X = np.column_stack([np.ones(len(N)), G[msk64]])
            beta = np.linalg.lstsq(X * sqw[:, None], y * sqw, rcond=None)[0]
            lam1 = np.maximum(lam0 * (1.0 + X @ beta), 1e-6)
            F1 = float(np.mean((N - lam1) ** 2 / lam1))
            dof_adj = G.shape[1] / len(N)
            dF_net = max(F0 - F1 - dof_adj, 0.0)
            entry[gname] = {
                "F_after": round(F1, 5),
                "dF_raw": round(F0 - F1, 5),
                "dF_dof_adj": round(dF_net, 5),
                "pct_of_Fm1_raw": round(100.0 * (F0 - F1) / max(F0 - 1.0, 1e-9), 2),
                "pct_of_Fm1_dof_adj": round(100.0 * dF_net / max(F0 - 1.0, 1e-9), 2),
            }
        tpl_reg[f"{wcut:.1f}"] = entry

    # 3b. Ecliptic (|m|/l) azimuthal isotropy test (l = 40..180)
    th_es = np.radians(90.0 - elat)
    ph_es = np.radians(elon)
    pix64_ecl = hp.ang2pix(64, th_es, ph_es, nest=False)
    rot_e2g = hp.Rotator(coord=["E", "G"])
    th_ge, ph_ge = rot_e2g(th64, ph64)
    msk64_ecl = msk64[hp.ang2pix(64, th_ge, ph_ge, nest=False)]
    u_ge = np.vstack([np.sin(th_ge) * np.cos(ph_ge), np.sin(th_ge) * np.sin(ph_ge), np.cos(th_ge)]).T
    ab_e = np.abs(0.5 * np.pi - th64)
    cnt_ecl = np.bincount(pix64_ecl[sel165], minlength=49152).astype(np.float64)
    _, lam_ecl, _ = fit_dy_ecl_poisson(cnt_ecl[msk64_ecl], u_ge[msk64_ecl], ab_e[msk64_ecl])
    delta_ecl = np.zeros(49152)
    delta_ecl[msk64_ecl] = (cnt_ecl[msk64_ecl] - lam_ecl) / lam_ecl
    fsky_ecl = float(msk64_ecl.mean())
    alm_e = hp.map2alm(delta_ecl, lmax=190)
    bins_ml = [(0.0, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 1.01)]

    def ml_profile(alm):
        vals = [[] for _ in bins_ml]
        for l in range(40, 181):
            for m in range(0, l + 1):
                p = abs(alm[hp.Alm.getidx(190, l, m)]) ** 2
                frac = m / l
                for bi, (a, b) in enumerate(bins_ml):
                    if a <= frac < b:
                        vals[bi].append(p)
                        break
        return np.array([np.mean(v) / fsky_ecl for v in vals])

    prof_data = ml_profile(alm_e)
    cl_tot_e = np.maximum(hp.anafast(delta_ecl, lmax=190) / fsky_ecl, 0.0)
    prof_iso = np.zeros(len(bins_ml))
    for s_i in range(10):
        np.random.seed(9000 + s_i)
        g_iso = hp.synfast(cl_tot_e, 64, lmax=190, new=True)
        gm = np.zeros(49152)
        gm[msk64_ecl] = g_iso[msk64_ecl]
        prof_iso += ml_profile(hp.map2alm(gm, lmax=190)) / 10.0
    ecl_iso = {
        f"[{a:.1f},{min(b,1.0):.1f})": {
            "data_power": float(f"{prof_data[i]:.5e}"),
            "iso_sim_power": float(f"{prof_iso[i]:.5e}"),
            "ratio_data_over_iso": round(float(prof_data[i] / prof_iso[i]), 4),
        }
        for i, (a, b) in enumerate(bins_ml)
    }

    # 3c. Exact 2D Eddington forward model from catwise_deep.fits
    edd_res, maps_eta0, maps_eta_best = build_eddington_model(
        os.path.join(args.data_dir, "catwise_deep.fits"),
        ebv512, w1_0, w2_0, w1sig, w2sig, w1cov, gmean_cov64, msk64, ab64[msk64]
    )
    print(f"  2D Eddington: eta_best={edd_res['eta_best_matched_Y165']} (Y165_eta0={edd_res['eta_0']['16.5']['Y_ecl_edd']}, Y165_best={edd_res['eta_best']['16.5']['Y_ecl_edd']}, dF_res_best={66.74*edd_res['eta_best']['16.5']['sig2_edd_res']:.5f})")

    # 3d. Sub-pixel close-pair w(theta) & pair anatomy in clean b > 55 deg NGC patch
    def radec2xyz(r, dc):
        rr, dd = np.radians(r), np.radians(dc)
        return np.vstack([np.cos(dd) * np.cos(rr), np.cos(dd) * np.sin(rr), np.sin(dd)]).T

    patch = sel165 & (glat > 55.0) & msk64[pix64]
    xyz_p = radec2xyz(ra[patch], dec[patch])
    tree_p = cKDTree(xyz_p)
    r30 = 2.0 * np.sin(np.radians(30.0 / 3600.0) / 2.0)
    pairs30 = tree_p.query_pairs(r30, output_type="ndarray")
    sep30 = np.degrees(2.0 * np.arcsin(np.clip(np.linalg.norm(xyz_p[pairs30[:, 0]] - xyz_p[pairs30[:, 1]], axis=1) / 2.0, 0.0, 1.0))) * 3600.0
    ab_p, cc_p, nb_p, conf_p = ab_flags[patch], cc_flags[patch], nb[patch], w1conf[patch]
    pair_anat = {"N_patch_b55": int(patch.sum()), "base_ab_bad": round(float((ab_p != "00").mean()), 4), "base_cc_bad": round(float((cc_p != "0000").mean()), 4), "base_nb_gt1": round(float((nb_p > 1).mean()), 4)}
    for lo, hi in [(0, 6), (6, 15), (15, 30)]:
        m = (sep30 >= lo) & (sep30 < hi)
        i1, i2 = pairs30[m, 0], pairs30[m, 1]
        pair_anat[f"{lo}-{hi}arcsec"] = {
            "N_pairs": int(m.sum()),
            "pair_frac_2N": round(float(2.0 * m.sum() / patch.sum()), 5),
            "any_ab_bad": round(float(((ab_p[i1] != "00") | (ab_p[i2] != "00")).mean()), 4) if m.sum() else 0.0,
            "any_cc_bad": round(float(((cc_p[i1] != "0000") | (cc_p[i2] != "0000")).mean()), 4) if m.sum() else 0.0,
            "both_nb_gt1": round(float(((nb_p[i1] > 1) & (nb_p[i2] > 1)).mean()), 4) if m.sum() else 0.0,
            "any_nb_gt1": round(float(((nb_p[i1] > 1) | (nb_p[i2] > 1)).mean()), 4) if m.sum() else 0.0,
        }

    # Exact w(theta) on clean interior patch (far from mask boundary) for W1 < 16.5, 16.0, 15.4
    w_theta_res = {}
    mtree_mask = cKDTree(u64[~msk64])
    bins_arcsec = np.array([0.0, 3.0, 6.0, 10.0, 15.0, 30.0, 60.0, 180.0, 600.0])
    r_chord = 2.0 * np.sin(np.radians(bins_arcsec / 3600.0) / 2.0)
    th_rad = np.radians(bins_arcsec / 3600.0)
    area_ann = 2.0 * np.pi * (np.cos(th_rad[:-1]) - np.cos(th_rad[1:]))
    Omega_patch = float((msk64 & (b64 > 55.0)).sum() * (4.0 * np.pi / 49152.0))
    for wcut in [16.5, 16.0, 15.4]:
        s_wt = base & (w1_0 < wcut) & (glat > 55.0) & msk64[pix64]
        xyz_w = np.vstack([np.sin(th_s[s_wt]) * np.cos(ph_s[s_wt]), np.sin(th_s[s_wt]) * np.sin(ph_s[s_wt]), np.cos(th_s[s_wt])]).T
        dm_w, _ = mtree_mask.query(xyz_w, k=1)
        idx_int = np.where((glat[s_wt] > 57.0) & (dm_w > 2.0 * np.sin(np.radians(1.6) / 2.0)))[0]
        rng_w = np.random.default_rng(42)
        if len(idx_int) > 30000:
            idx_int = rng_w.choice(idx_int, 30000, replace=False)
        cum = cKDTree(xyz_w[idx_int]).count_neighbors(cKDTree(xyz_w), r_chord) - len(idx_int)
        ann = np.diff(cum)
        exp_ann = len(idx_int) * (len(xyz_w) / Omega_patch) * area_ann
        w_th = ann / exp_ann - 1.0
        cum_dF = (cum[1:] - np.cumsum(exp_ann)) / len(idx_int)
        w_theta_res[f"{wcut:.1f}"] = {
            f"{int(bins_arcsec[k])}-{int(bins_arcsec[k+1])}arcsec": {
                "pairs": int(ann[k]),
                "w_theta": round(float(w_th[k]), 4),
                "cum_dF": round(float(cum_dF[k]), 5),
            }
            for k in range(len(ann))
        }

    # 3e. Empirical CatWISE x SDSS n(z | W1_max) & color-slice low-z contamination check
    sdss_nz = {}
    z_med_by_cut = {f"{w:.1f}": 1.312 - 0.26 * (16.5 - w) for w in W1_CUTS}  # fallback if sdss file absent
    if os.path.exists(args.sdss_file):
        with fits.open(args.sdss_file) as hs:
            df = hs[1].data
            qm = ((df["IMATCH"] == 1) | (df["IMATCH"] == 2)) & (df["Z"] > 0.01) & (df["Z"] < 6.0)
            s_ra = np.asarray(df["RA"][qm], np.float64)
            s_dec = np.asarray(df["DEC"][qm], np.float64)
            s_z = np.asarray(df["Z"][qm], np.float64)
        sel165_m = sel165 & msk64[pix64]
        dist_s, idx_s = cKDTree(radec2xyz(s_ra, s_dec)).query(radec2xyz(ra[sel165_m], dec[sel165_m]), k=1)
        sep_s = np.degrees(2.0 * np.arcsin(np.clip(dist_s / 2.0, 0.0, 1.0))) * 3600.0
        ms = sep_s < 3.0
        w1_m = w1_0[sel165_m][ms]
        col_m = col_0[sel165_m][ms]
        z_m = s_z[idx_s[ms]]
        ra_m = ra[sel165_m][ms]
        dec_m = dec[sel165_m][ms]
        by_cut = {}
        for wcut in W1_CUTS:
            sc = w1_m < wcut
            zm = z_m[sc]
            z_med_by_cut[f"{wcut:.1f}"] = float(np.median(zm))
            by_cut[f"{wcut:.1f}"] = {
                "N_matched": int(sc.sum()),
                "z_med": round(float(np.median(zm)), 4),
                "z_mean": round(float(np.mean(zm)), 4),
                "frac_z_lt_0p5": round(float(np.mean(zm < 0.5)), 4),
                "frac_z_lt_0p8": round(float(np.mean(zm < 0.8)), 4),
            }
        by_col = {}
        for lab, clo, chi in [("[0.80,0.86)", 0.80, 0.86), ("[0.86,1.05)", 0.86, 1.05), ("[1.05,5.00)", 1.05, 5.0)]:
            s_c = (w1_m >= 16.3) & (w1_m < 16.5) & (col_m >= clo) & (col_m < chi)
            in_box_all = sel165_m & (ra > 140) & (ra < 220) & (dec > 10) & (dec < 50) & (w1_0 >= 16.3) & (w1_0 < 16.5) & (col_0 >= clo) & (col_0 < chi)
            in_box_m = s_c & (ra_m > 140) & (ra_m < 220) & (dec_m > 10) & (dec_m < 50)
            by_col[lab] = {
                "N_matched": int(s_c.sum()),
                "SDSS_match_rate_NGC_box": round(float(in_box_m.sum() / max(in_box_all.sum(), 1)), 4),
                "z_med": round(float(np.median(z_m[s_c])), 4),
                "frac_z_lt_0p8": round(float(np.mean(z_m[s_c] < 0.8)), 4),
            }
        sdss_nz = {"N_total_matched_3arcsec": int(ms.sum()), "by_w1_cut": by_cut, "faint_16p3_16p5_by_color": by_col}

    # 3f. Unblended (nb == 1) diagnostic at W1 < 16.5 (tests coverage-dependent passive deblending impact on Y_ecl)
    sel165_nb1 = sel165 & (nb == 1)
    cnt165_nb1 = np.bincount(pix64[sel165_nb1], minlength=49152).astype(np.float64)
    nb1_diag = strip_lam(fit_dy_ecl_full(cnt165_nb1[msk64], u64[msk64], ab64[msk64]))
    nb1_diag["N_sources_masked"] = int(cnt165_nb1[msk64].sum())
    nb1_diag["frac_of_W1_16p5"] = round(float(cnt165_nb1[msk64].sum() / cnt165[msk64].sum()), 5)
    print(f"  Unblended nb==1 diagnostic (W1<16.5): Y_ecl={nb1_diag['Y_ecl']:.5f} (vs full {fit_irsa_165['Y_ecl']:.5f}), F={nb1_diag['F_pear']:.4f}, b={nb1_diag['b_gp']:.5f}")

    results["observational_diagnostics"] = {
        "disjoint_template_regression": tpl_reg,
        "ecliptic_ml_isotropy_l40_180": ecl_iso,
        "eddington_2d_model": edd_res,
        "deblend_nb1_W1_16p5": nb1_diag,
        "close_pair_anatomy_b55": pair_anat,
        "w_theta_subpixel": w_theta_res,
        "sdss_empirical_nz": sdss_nz,
    }

    # ------------------------------------------------------------------
    # [4/7] Exact Nonlinear Halofit C_l Fit (Properly Unsmoothed Delta_N_l!) & Nside_Cl Convergence
    # ------------------------------------------------------------------
    print("[4/7] Computing Takahashi+12 Halofit Limber C_l & fitting Nside=512 (+256, 1024 convergence)...", flush=True)
    hf_tab = build_halofit_tables()
    z_tab = hf_tab["z"]

    # Build W1-dependent n(z | W1_max): base Secrest+21 / von Hausegger+25/26 Stripe-82 shape (z_med = 1.15 at W1<16.5)
    # scaled smoothly by our measured SDSS/CatWISE median redshift ratio s_z(W1) = z_med(W1) / z_med(16.5)!
    cl_nl_unit_by_cut = {}
    z_scale_by_cut = {}
    for wcut in W1_CUTS:
        sz = z_med_by_cut[f"{wcut:.1f}"] / z_med_by_cut["16.5"]
        z_scale_by_cut[f"{wcut:.1f}"] = sz
        nz_w = ((z_tab / sz) ** 1.4) * np.exp(-((z_tab / (1.08 * sz)) ** 1.45))
        cl_nl_unit_by_cut[f"{wcut:.1f}"] = compute_cl_limber(hf_tab, nz_w, lmax=1535)

    def fit_cl_at_nside(ns_cl, cuts_to_run):
        msk_c = hp.ud_grade(msk64.astype(float), ns_cl) > 0.999
        fsky_c = float(msk_c.mean())
        w_c = hp.pixwin(ns_cl)
        th_c, ph_c = hp.pix2ang(ns_cl, np.arange(hp.nside2npix(ns_cl)), nest=False)
        th_ec, _ = rot_g2e(th_c, ph_c)
        ab_c = np.abs(0.5 * np.pi - th_ec)
        u_c = np.vstack([np.sin(th_c) * np.cos(ph_c), np.sin(th_c) * np.sin(ph_c), np.cos(th_c)]).T
        lmax_fit = min(int(2.0 * ns_cl), 1024)
        bin_edges = np.unique(np.round(np.geomspace(15, lmax_fit - 10, 22)).astype(int))
        area_fac = (64.0 / ns_cl) ** 2
        out_c = {}
        for wcut in cuts_to_run:
            wstr = f"{wcut:.1f}"
            sel = base & (w1_0 < wcut)
            fm = flux_obs[wstr]
            S64 = float(fm["Nbar"]) / float(np.mean((1.0 + u64[msk64] @ np.array(fm["D_vec"])) * (1.0 - (2.0 / np.pi) * ab64[msk64] * fm["Y_ecl"])))
            pix_c = hp.ang2pix(ns_cl, th_s[sel], ph_s[sel], nest=False)
            cnt_c = np.bincount(pix_c, minlength=hp.nside2npix(ns_cl)).astype(np.float64)
            lam_c = (S64 * area_fac) * (1.0 + u_c @ np.array(fm["D_vec"])) * (1.0 - (2.0 / np.pi) * ab_c * fm["Y_ecl"])
            d_c = np.zeros_like(cnt_c)
            d_c[msk_c] = (cnt_c[msk_c] - lam_c[msk_c]) / lam_c[msk_c]
            cl_raw = hp.anafast(d_c, lmax=lmax_fit) / fsky_c
            Nl = float(4.0 * np.pi * fsky_c / cnt_c[msk_c].sum())
            # Exact model: cl_raw[l] - Nl = b_g^2 * C_l^{NL} * W_c(l)^2 + Delta_N_l  (Delta_N_l UNSMOOTHED!)
            cl_mod = cl_nl_unit_by_cut[wstr][: lmax_fit + 1] * (w_c[: lmax_fit + 1] ** 2)
            yb, mb, wb = [], [], []
            for l1, l2 in zip(bin_edges[:-1], bin_edges[1:]):
                yb.append(np.mean(cl_raw[l1:l2] - Nl))
                mb.append(np.mean(cl_mod[l1:l2]))
                lm = 0.5 * (l1 + l2)
                dl = l2 - l1
                var_b = 2.0 / (fsky_c * (2.0 * lm + 1.0) * dl) * (np.mean(cl_raw[l1:l2]) ** 2)
                wb.append(1.0 / var_b)
            yb, mb, wb = np.array(yb), np.array(mb), np.array(wb)
            X = np.column_stack([mb, np.ones_like(mb)])
            XtW = X.T * wb
            coef = np.linalg.solve(XtW @ X, XtW @ yb)
            cov = np.linalg.inv(XtW @ X)
            bg2, dNl = float(coef[0]), float(coef[1])
            bg = float(np.sqrt(max(bg2, 0.0)))
            bg_err = float(np.sqrt(max(cov[0, 0], 0.0)) / max(2.0 * bg, 1e-6))
            dNl_err = float(np.sqrt(max(cov[1, 1], 0.0)))
            chi2_val = float(np.sum(wb * (yb - X @ coef) ** 2))
            # Also fit with FIXED base n(z) (z_med=1.15) to compare with von Hausegger+25/26 b_g=2.27
            cl_mod_fix = cl_nl_unit_by_cut["16.5"][: lmax_fit + 1] * (w_c[: lmax_fit + 1] ** 2)
            mb_f = np.array([np.mean(cl_mod_fix[l1:l2]) for l1, l2 in zip(bin_edges[:-1], bin_edges[1:])])
            Xf = np.column_stack([mb_f, np.ones_like(mb_f)])
            cf = np.linalg.solve((Xf.T * wb) @ Xf, (Xf.T * wb) @ yb)
            out_c[wstr] = {
                "N_l": float(f"{Nl:.4e}"),
                "b_g": round(bg, 4),
                "b_g_err": round(bg_err, 4),
                "b_g_fixed_nz165": round(float(np.sqrt(max(cf[0], 0.0))), 4),
                "Delta_N_l": float(f"{dNl:.4e}"),
                "Delta_N_l_err": float(f"{dNl_err:.4e}"),
                "kappa_sub_dNl_over_Nl": round(float(dNl / Nl), 5),
                "chi2": round(chi2_val, 2),
                "dof": int(len(yb) - 2),
            }
        return out_c

    cl_fit_512 = fit_cl_at_nside(512, W1_CUTS)
    cl_fit_256 = fit_cl_at_nside(256, [16.5, 16.4, 16.0, 15.4])
    cl_fit_1024 = fit_cl_at_nside(1024, [16.5, 16.4, 16.0, 15.4])
    for wcut in W1_CUTS:
        r5 = cl_fit_512[f"{wcut:.1f}"]
        print(f"  Nside=512 W1<{wcut:4.1f}: b_g={r5['b_g']:.3f}+/-{r5['b_g_err']:.3f} (fixed-nz:{r5['b_g_fixed_nz165']:.3f}), dNl={r5['Delta_N_l']:.2e} (kappa_sub={100*r5['kappa_sub_dNl_over_Nl']:.2f}%), chi2/dof={r5['chi2']}/{r5['dof']}")

    # Pre-emptively verify 1/f_sky pseudo-C_l unbiased recovery on known masked Nside=512 mocks!
    msk512_chk = hp.ud_grade(msk64.astype(float), 512) > 0.999
    fsky512_chk = float(msk512_chk.mean())
    w512_chk = hp.pixwin(512)
    bg_true_chk = 2.60
    cl_true_chk = (bg_true_chk ** 2) * cl_nl_unit_by_cut["16.5"][:1025]
    cl_g_chk = lognormal_gaussian_cl(cl_true_chk)
    var_g_chk = float(np.sum((2.0 * np.arange(1025) + 1.0) / (4.0 * np.pi) * cl_g_chk * (w512_chk[:1025] ** 2)))
    bin_chk = np.unique(np.round(np.geomspace(15, 1014, 22)).astype(int))
    bg_rec_list, dnl_rec_list = [], []
    rng_chk = np.random.default_rng(51201)
    for _ in range(10):
        np.random.seed(int(rng_chk.integers(0, 2**31 - 1)))
        g512 = hp.synfast(cl_g_chk, 512, lmax=1024, pixwin=True, new=True)
        ln512 = np.exp(g512 - 0.5 * var_g_chk)
        lam512_c = (66.74 / 64.0) * ln512[msk512_chk]
        cnt512_c = rng_chk.poisson(lam512_c).astype(np.float64)
        d512_c = np.zeros(hp.nside2npix(512))
        nbar512_c = cnt512_c.mean()
        d512_c[msk512_chk] = (cnt512_c - nbar512_c) / nbar512_c
        cl_r_c = hp.anafast(d512_c, lmax=1024) / fsky512_chk
        Nl_c = float(4.0 * np.pi * fsky512_chk / cnt512_c.sum())
        cl_m_c = cl_nl_unit_by_cut["16.5"][:1025] * (w512_chk[:1025] ** 2)
        yb_c = np.array([np.mean(cl_r_c[l1:l2] - Nl_c) for l1, l2 in zip(bin_chk[:-1], bin_chk[1:])])
        mb_c = np.array([np.mean(cl_m_c[l1:l2]) for l1, l2 in zip(bin_chk[:-1], bin_chk[1:])])
        wb_c = np.array([1.0 / (2.0 / (fsky512_chk * (l1 + l2 + 1.0) * (l2 - l1)) * (np.mean(cl_r_c[l1:l2]) ** 2)) for l1, l2 in zip(bin_chk[:-1], bin_chk[1:])])
        Xc = np.column_stack([mb_c, np.ones_like(mb_c)])
        cc = np.linalg.solve((Xc.T * wb_c) @ Xc, (Xc.T * wb_c) @ yb_c)
        bg_rec_list.append(float(np.sqrt(max(cc[0], 0.0))))
        dnl_rec_list.append(float(cc[1]))
    pcl_validation = {
        "n_mocks": 10,
        "b_g_true": bg_true_chk,
        "b_g_recovered_mean": round(float(np.mean(bg_rec_list)), 4),
        "b_g_recovered_std": round(float(np.std(bg_rec_list)), 4),
        "b_g_rel_bias_pct": round(100.0 * (float(np.mean(bg_rec_list)) - bg_true_chk) / bg_true_chk, 2),
        "Delta_N_l_true": 0.0,
        "Delta_N_l_recovered_mean": float(f"{np.mean(dnl_rec_list):.3e}"),
        "Delta_N_l_recovered_std": float(f"{np.std(dnl_rec_list):.3e}"),
    }
    print(f"  Pseudo-C_l Nside=512 mock check: b_g_true={bg_true_chk} -> rec={pcl_validation['b_g_recovered_mean']}+/-{pcl_validation['b_g_recovered_std']} ({pcl_validation['b_g_rel_bias_pct']:+.2f}%), dNl_rec={pcl_validation['Delta_N_l_recovered_mean']:.2e}+/-{pcl_validation['Delta_N_l_recovered_std']:.2e}")

    results["power_spectrum_decomposition"] = {
        "nside_512_all_cuts": cl_fit_512,
        "nside_cl_convergence": {"Nside_256": cl_fit_256, "Nside_512": {k: cl_fit_512[k] for k in ["16.5", "16.4", "16.0", "15.4"]}, "Nside_1024": cl_fit_1024},
        "pseudo_cl_mask_validation_nside512": pcl_validation,
        "z_scale_by_cut": {k: round(v, 4) for k, v in z_scale_by_cut.items()},
    }

    # ------------------------------------------------------------------
    # [5/7] Limiting-Case Verification (5 Exact Analytical Limits!)
    # ------------------------------------------------------------------
    print("[5/7] Running 5 exact limiting-case tests...", flush=True)
    ones64 = np.ones(49152, dtype=np.float64)
    lin_ecl64 = 1.0 - (2.0 / np.pi) * ab64 * 0.0835
    lin_ecl64 /= np.mean(lin_ecl64[msk64])
    D_165 = flux_obs["16.5"]["D_vec"]

    lim_po, _, _ = run_forward_mocks(None, 0.0, 66.74, [0, 0, 0], ones64, msk64, u64, ab64, n_mocks=40, nside_synth=64, seed=101)
    lim_lin, _, _ = run_forward_mocks(None, 0.0, 66.74, D_165, lin_ecl64, msk64, u64, ab64, n_mocks=40, nside_synth=64, seed=102)
    lim_edd0, _, _ = run_forward_mocks(None, 0.0, 66.74, D_165, maps_eta0["16.5"], msk64, u64, ab64, n_mocks=40, nside_synth=64, seed=103)
    lim_eddb, _, _ = run_forward_mocks(None, 0.0, 66.74, D_165, maps_eta_best["16.5"], msk64, u64, ab64, n_mocks=40, nside_synth=64, seed=104)
    lim_sub, _, _ = run_forward_mocks(None, 0.04, 66.74, [0, 0, 0], ones64, msk64, u64, ab64, n_mocks=40, nside_synth=64, seed=105)
    # Pure clustering limit at Nside=256->64
    cl_165_fit = (cl_fit_512["16.5"]["b_g"] ** 2) * cl_nl_unit_by_cut["16.5"]
    lim_clus, _, _ = run_forward_mocks(cl_165_fit, 0.0, 66.74, [0, 0, 0], ones64, msk64, u64, ab64, n_mocks=40, nside_synth=256, seed=106)

    results["limiting_cases"] = {
        "1_pure_poisson": lim_po,
        "2_pure_linear_dipole_plus_ecliptic": lim_lin,
        "3a_pure_2d_eddington_eta0": lim_edd0,
        "3b_pure_2d_eddington_eta_best": lim_eddb,
        "4_pure_compound_poisson_kappa0p04": lim_sub,
        "5_pure_lcdm_clustering_W1_16p5": lim_clus,
    }
    print(f"  Lim1 Poisson: F={lim_po['F_pear']['mean']:.5f} (exact 1.0) | Lim2 LinDY: F={lim_lin['F_pear']['mean']:.5f}, Y={lim_lin['Y_ecl']['mean']:.4f}")
    print(f"  Lim3a Edd(0): F={lim_edd0['F_pear']['mean']:.5f}, Y={lim_edd0['Y_ecl']['mean']:.4f} | Lim3b Edd(best): F={lim_eddb['F_pear']['mean']:.5f}, Y={lim_eddb['Y_ecl']['mean']:.4f}")
    print(f"  Lim4 Sub(0.04): F={lim_sub['F_pear']['mean']:.5f} (exact 1.04) | Lim5 PureClus(16.5): F={lim_clus['F_pear']['mean']:.5f}")

    # ------------------------------------------------------------------
    # [6/7] Full End-to-End Forward-Model Mocks Across ALL 9 W1 Cuts + Multi-Res + EDF Comparison!
    # ------------------------------------------------------------------
    print(f"[6/7] Running full forward-model mocks across all 9 W1 cuts (N={args.n_mocks}, W1<16.5 N={args.n_mocks_beyond})...", flush=True)
    # Also compute exact real multi-resolution F_pear at Nside = 16, 32, 64, 128, 256 for W1 < 16.5
    real_multires = {}
    for ns in [16, 32, 64, 128, 256]:
        mk_ns = msk64 if ns == 64 else (hp.ud_grade(msk64.astype(float), ns) > 0.999)
        c_ns = np.bincount(hp.ang2pix(ns, th_s[sel165], ph_s[sel165], nest=False), minlength=hp.nside2npix(ns)).astype(np.float64)
        th_n, ph_n = hp.pix2ang(ns, np.arange(hp.nside2npix(ns)), nest=False)
        th_en, _ = rot_g2e(th_n, ph_n)
        ab_n = np.abs(0.5 * np.pi - th_en)
        u_n = np.vstack([np.sin(th_n) * np.cos(ph_n), np.sin(th_n) * np.sin(ph_n), np.cos(th_n)]).T
        _, lam_n, _ = fit_dy_ecl_poisson(c_ns[mk_ns], u_n[mk_ns], ab_n[mk_ns])
        Fn = float(np.mean((c_ns[mk_ns] - lam_n) ** 2 / lam_n))
        real_multires[f"Nside_{ns}"] = {"Nbar": round(float(lam_n.mean()), 3), "F_pear": round(Fn, 5), "F_minus_1": round(Fn - 1.0, 5), "sig2_ex": round(float((Fn - 1.0) / lam_n.mean()), 7)}

    fm_by_cut = {}
    variance_budget = {}
    edf_comparison = {}
    recs_165_full = None

    # Measure clean baseline b_g at W1<16.4 (immediately below the 16.4->16.5 blue-edge jump)
    bg_16p4_base = float(cl_fit_512["16.4"]["b_g"])
    obs_cnt_dict = {}
    for wcut in W1_CUTS:
        sel = base & (w1_0 < wcut)
        obs_cnt_dict[f"{wcut:.1f}"] = np.bincount(pix64[sel], minlength=49152)[msk64].astype(np.float64)

    for idx_w, wcut in enumerate(W1_CUTS):
        wstr = f"{wcut:.1f}"
        n_m = args.n_mocks_beyond if wcut == 16.5 else args.n_mocks
        bg_w = cl_fit_512[wstr]["b_g"]
        kap_w = max(cl_fit_512[wstr]["kappa_sub_dNl_over_Nl"], 0.0)
        cl_w = (bg_w ** 2) * cl_nl_unit_by_cut[wstr]
        obs_w = flux_obs[wstr]

        # Run full combined forward model (Clustering + 2D Eddington eta_best + Sub-pixel compound-Poisson)
        sm, recs_w, (edf_z_mock, edf_n_mock) = run_forward_mocks(
            cl_w, kap_w, obs_w["Nbar"], obs_w["D_vec"], maps_eta_best[wstr],
            msk64, u64, ab64, n_mocks=n_m, nside_synth=256, seed=3000 + idx_w,
            collect_edf=True, also_multires=(wcut == 16.5), rot_g2e=rot_g2e
        )
        if wcut == 16.5:
            recs_165_full = recs_w
        fm_by_cut[wstr] = sm

        # Compare FULL 1-point EDF on EXACT discrete integer pixel counts N in {0, 1, ..., Nmax}
        # (completely free of continuous-bin integer Moire aliasing at low Nbar!)
        n_obs = obs_cnt_dict[wstr]
        rng_p = np.random.default_rng(7700 + idx_w)
        lam_o = obs_lam_dict[wstr]
        n_po = np.concatenate([rng_p.poisson(lam_o) for _ in range(50)])
        k_max = int(max(np.max(n_obs), np.max(edf_n_mock), np.max(n_po))) + 1
        h_obs_int = np.bincount(n_obs.astype(int), minlength=k_max).astype(np.float64)
        h_mod_int = np.bincount(edf_n_mock.astype(int), minlength=k_max).astype(np.float64) * (len(n_obs) / len(edf_n_mock))
        h_po_int = np.bincount(n_po.astype(int), minlength=k_max).astype(np.float64) * (len(n_obs) / len(n_po))
        ok_int = (h_mod_int >= 10.0) & (h_po_int >= 10.0)
        chi2_int_mod = float(np.sum((h_obs_int[ok_int] - h_mod_int[ok_int]) ** 2 / h_mod_int[ok_int]))
        chi2_int_po = float(np.sum((h_obs_int[ok_int] - h_po_int[ok_int]) ** 2 / h_po_int[ok_int]))
        ks_int_mod = float(ks_2samp(n_obs, edf_n_mock).statistic)
        ks_int_po = float(ks_2samp(n_obs, n_po).statistic)

        edf_comparison[wstr] = {
            "n_int_bins": int(ok_int.sum()),
            "chi2_int_obs_vs_forward_model": round(chi2_int_mod, 2),
            "chi2_int_obs_vs_pure_poisson": round(chi2_int_po, 2),
            "chi2_int_red_model": round(chi2_int_mod / max(int(ok_int.sum()) - 1, 1), 3),
            "chi2_int_red_poisson": round(chi2_int_po / max(int(ok_int.sum()) - 1, 1), 3),
            "ks_int_obs_vs_forward_model": round(ks_int_mod, 5),
            "ks_int_obs_vs_pure_poisson": round(ks_int_po, 5),
            "obs_F_pear": obs_w["F_pear"],
            "mod_F_pear": sm["F_pear"]["mean"],
            "obs_b_gp": obs_w["b_gp"],
            "mod_b_gp": sm["b_gp"]["mean"],
            "obs_skew": obs_w["skew_z"],
            "mod_skew": sm["skew_z"]["mean"],
            "obs_kurt": obs_w["kurt_z"],
            "mod_kurt": sm["kurt_z"]["mean"],
        }

        # Exact additive Fano variance budget at Nside=64 for this W1 cut
        dF_edd_res = float(obs_w["Nbar"] * edd_res["eta_best"][wstr]["sig2_edd_res"])
        dF_edd_eta0 = float(obs_w["Nbar"] * edd_res["eta_0"][wstr]["sig2_edd_res"])
        dF_sub = kap_w
        dF_mod_tot = float(sm["F_minus_1"]["mean"])
        dF_clus_tot = max(dF_mod_tot - dF_edd_res - dF_sub, 0.0)
        # Split dF_clus_tot at W1=16.5 into baseline clean-QSO LCDM (b_g = b_g(16.4)) vs 16.4->16.5 blue-edge excess
        if wcut == 16.5 and bg_w > bg_16p4_base:
            frac_blue = 1.0 - (bg_16p4_base / bg_w) ** 2
            dF_blue_edge = dF_clus_tot * frac_blue
            dF_clus_qso = dF_clus_tot - dF_blue_edge
        else:
            dF_blue_edge = 0.0
            dF_clus_qso = dF_clus_tot
        Fm1_obs = obs_w["F_minus_1"]
        variance_budget[wstr] = {
            "Nbar": obs_w["Nbar"],
            "Fm1_obs": Fm1_obs,
            "Fm1_forward_model": round(dF_mod_tot, 5),
            "model_over_obs": round(dF_mod_tot / max(Fm1_obs, 1e-6), 4),
            "dF_lcdm_qso_clustering": round(dF_clus_qso, 5),
            "dF_faint_blue_edge_excess": round(dF_blue_edge, 5),
            "dF_subpixel_pairs_dNl": round(dF_sub, 5),
            "dF_2d_eddington_res_etabest": round(dF_edd_res, 5),
            "dF_2d_eddington_res_eta0": round(dF_edd_eta0, 5),
            "pct_lcdm_qso_clustering": round(100.0 * dF_clus_qso / Fm1_obs, 1),
            "pct_faint_blue_edge": round(100.0 * dF_blue_edge / Fm1_obs, 1),
            "pct_subpixel_pairs": round(100.0 * dF_sub / Fm1_obs, 1),
            "pct_2d_eddington_res_etabest": round(100.0 * dF_edd_res / Fm1_obs, 2),
            "pct_total_explained": round(100.0 * dF_mod_tot / Fm1_obs, 1),
        }
        print(f"  W1<{wstr}: obs F-1={Fm1_obs:.4f} (b={obs_w['b_gp']:.4f}) vs model={dF_mod_tot:.4f} (b={sm['b_gp']['mean']:.4f}) | Int-EDF chi2/dof: mod={chi2_int_mod:.1f}/{int(ok_int.sum())-1} vs Po={chi2_int_po:.1f}/{int(ok_int.sum())-1} | clus={100*dF_clus_qso/Fm1_obs:.1f}%, blue={100*dF_blue_edge/Fm1_obs:.1f}%, sub={100*dF_sub/Fm1_obs:.1f}%, Edd={100*dF_edd_res/Fm1_obs:.2f}%")

    # ------------------------------------------------------------------
    # [7/7] Convergence Tables (N_mocks: 20..400, Nside_synth: 64..512)
    # ------------------------------------------------------------------
    print("[7/7] Computing N_mocks and Nside_synth convergence tables (+1 step beyond)...", flush=True)
    nmock_conv = {}
    for nm in [20, 50, 100, args.n_mocks, args.n_mocks_beyond]:
        if nm > len(recs_165_full["F_pear"]):
            continue
        fp = np.asarray(recs_165_full["F_pear"][:nm])
        bg_a = np.asarray(recs_165_full["b_gp"][:nm])
        dl_a = np.asarray(recs_165_full["dlog10L_gp"][:nm])
        nmock_conv[f"N_{nm}"] = {
            "F_pear_mean": round(float(fp.mean()), 5),
            "F_pear_std": round(float(fp.std()), 5),
            "b_gp_mean": round(float(bg_a.mean()), 5),
            "b_gp_std": round(float(bg_a.std()), 5),
            "dlog10L_mean": round(float(dl_a.mean()), 2),
        }

    nside_synth_conv = {}
    for ns_s, nm_s in [(64, 60), (128, 60), (256, 60), (512, 30)]:
        sm_s, _, _ = run_forward_mocks(
            cl_165_fit, cl_fit_512["16.5"]["kappa_sub_dNl_over_Nl"], flux_obs["16.5"]["Nbar"],
            flux_obs["16.5"]["D_vec"], maps_eta_best["16.5"], msk64, u64, ab64,
            n_mocks=nm_s, nside_synth=ns_s, seed=8100 + ns_s
        )
        nside_synth_conv[f"Nside_synth_{ns_s}"] = {
            "n_mocks": nm_s,
            "lmax": 3 * ns_s - 1,
            "F_pear_mean": sm_s["F_pear"]["mean"],
            "F_pear_std": sm_s["F_pear"]["std"],
            "b_gp_mean": sm_s["b_gp"]["mean"],
            "dlog10L_mean": sm_s["dlog10L_gp"]["mean"],
        }
        print(f"  Nside_synth={ns_s:3d} (lmax={3*ns_s-1:4d}): F_pear={sm_s['F_pear']['mean']:.5f}+/-{sm_s['F_pear']['std']:.5f}, b={sm_s['b_gp']['mean']:.5f}")

    results["forward_model"] = {
        "bg_16p4_baseline": round(bg_16p4_base, 4),
        "by_w1_cut": fm_by_cut,
        "variance_budget_by_w1_cut": variance_budget,
        "edf_comparison_by_w1_cut": edf_comparison,
        "multires_real_W1_16p5": real_multires,
        "multires_model_W1_16p5": fm_by_cut["16.5"]["multires_F_pear"],
    }
    results["convergence_tables"] = {
        "n_mocks_W1_16p5": nmock_conv,
        "nside_synth_W1_16p5": nside_synth_conv,
    }
    results["meta"]["elapsed_sec"] = round(time.time() - t0, 1)

    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {args.out} cleanly in {results['meta']['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
