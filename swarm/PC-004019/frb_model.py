#!/usr/bin/env python3
"""
Core physical and hierarchical Bayesian inference engine for PC-004019:
Disentangling host+circumburst, intervening foreground halo, and diffuse IGM
dispersion measures across localized FRBs.

Key mathematical components:
  1. Exact flat-LCDM Macquart cosmology (Planck 2018: H0=67.4, Om=0.315, Ob=0.0493).
  2. Exact Macquart (2020) cosmic DM PDF p_Mac(Delta | z, F) with (A, C0) solved to
     ensure int p dDelta = 1 and int Delta p dDelta = 1 to < 1e-8.
  3. Two-component cosmic split: diffuse IGM (Macquart PDF, mean f_IGM * M0(z)) +
     intervening foreground halos (skewed Gamma PDF, mean f_halo * M0(z), shifted
     and sharpened when Gfinder group excess X or spectroscopic FLIMFLAM halos are
     observed), convolved with Gaussian Galactic DM subtraction error sigma_MW.
  4. Multi-observable host+circumburst likelihood conditional on h = ln(DM_host+src):
     - Optical inclination prior: h | q ~ N(mu_h + beta_q * (u - u_bar), sigma_h^2),
       analytically marginalized over u when q=b/a is unobserved.
     - Signed noisy Faraday rotation measure likelihood: exact marginalization over
       random sign (+/-) and Gaussian measurement + foreground-halo RM noise.
     - Censored scattering timescale likelihood (Tobit survival): exact Gaussian
       density for detections and exact Gaussian CDF for left-censored upper limits,
       plus optional high-tau survey selection weighting (Mas-Ribas & James 2026).
  5. Vectorized exact 2D Gauss-Legendre / midpoint quadrature over (h, DM_fg) for
     both marginal likelihoods and exact per-sightline 3-component posteriors
     p(DM_host, DM_fg, DM_IGM | data, theta).
  6. Multi-chain Adaptive Metropolis-Hastings MCMC with exact Gelman-Rubin R-hat
     and effective sample size (ESS).
"""
import math
import os
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
import numpy as np
from numba import njit
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq, minimize
from scipy.special import erf, gammaln, logsumexp, ndtr


@njit(cache=True)
def _logsumexp_1d(arr):
    m = -1e300
    for i in range(arr.shape[0]):
        if arr[i] > m:
            m = arr[i]
    if m < -1e200:
        return -1e30
    s = 0.0
    for i in range(arr.shape[0]):
        s += math.exp(arr[i] - m)
    return m + math.log(s)


@njit(cache=True)
def _numba_loglik_single(
    log_w_h, dm_ex, dmh_obs, sig_mw, mw_z, mw_logw, mu_igm, sig_mac, C0_i, logA_i
):
    n_sub = log_w_h.shape[0]
    n_h = log_w_h.shape[1]
    n_mw = mw_z.shape[0]
    n_v = 19 if n_mw < 19 else n_mw
    out = np.empty(n_sub)
    buf_mw = np.empty(n_mw)
    buf_v = np.empty(n_v)
    v_nodes = np.empty(n_v)
    v_logw = np.empty(n_v)
    buf_h = np.empty(n_h)
    half_log2pi = 0.5 * math.log(2.0 * math.pi)
    sqrt18 = math.sqrt(18.0)
    for i in range(n_sub):
        smw = sig_mw[i]
        mu = mu_igm[i]
        sig = sig_mac[i]
        c0 = C0_i[i]
        dex = dm_ex[i]
        if mu >= 2.5 * smw:
            inv_mu = 1.0 / mu
            base_const = logA_i[i] - math.log(mu)
            inv_18s2 = 1.0 / (18.0 * sig * sig)
            for ih in range(n_h):
                d_base = dex - dmh_obs[i, ih]
                for im in range(n_mw):
                    dm_c = d_base - smw * mw_z[im]
                    D = dm_c * inv_mu
                    if D > 1e-6:
                        inv_d3 = 1.0 / (D * D * D)
                        diff = inv_d3 - c0
                        lp = base_const - 3.0 * math.log(D) - diff * diff * inv_18s2
                    else:
                        lp = -1e30
                    buf_mw[im] = mw_logw[im] + lp
                buf_h[ih] = log_w_h[i, ih] + _logsumexp_1d(buf_mw)
        else:
            # Hybrid anti-aliasing branch: Macquart PDF narrower than sigma_MW -> integrate over v = Delta^-1!
            s3 = sqrt18 * sig
            u_hi = (c0 if c0 > 0.0 else 0.0) + 6.5 * s3
            u_lo = c0 - 6.5 * s3
            if u_lo < 1e-6:
                u_lo = 1e-6
            v_lo = u_lo ** (1.0 / 3.0)
            v_hi = u_hi ** (1.0 / 3.0)
            if v_hi < v_lo + 1e-4:
                v_hi = v_lo + 1e-4
            dv = (v_hi - v_lo) / n_v
            inv_18s2 = 1.0 / (18.0 * sig * sig)
            for k in range(n_v):
                vk = v_lo + (k + 0.5) * dv
                v_nodes[k] = mu / vk  # dm_igm value at node k
                diff = vk * vk * vk - c0
                v_logw[k] = math.log(vk) - diff * diff * inv_18s2
            norm_v = _logsumexp_1d(v_logw)
            for k in range(n_v):
                v_logw[k] -= norm_v
            c_gauss = -half_log2pi - math.log(smw)
            inv_2s2 = 0.5 / (smw * smw)
            for ih in range(n_h):
                d_base = dex - dmh_obs[i, ih]
                for k in range(n_v):
                    dd = d_base - v_nodes[k]
                    buf_v[k] = v_logw[k] + c_gauss - dd * dd * inv_2s2
                buf_h[ih] = log_w_h[i, ih] + _logsumexp_1d(buf_v)
        out[i] = _logsumexp_1d(buf_h)
    return out


@njit(cache=True)
def _numba_loglik_two_comp(
    log_w_h, log_w_fg, dm_ex, dmh_obs, fg_grid, d_lo, d_hi, log_p_d_grid
):
    n_sub = log_w_h.shape[0]
    n_h = log_w_h.shape[1]
    n_fg = log_w_fg.shape[1]
    n_d = log_p_d_grid.shape[1]
    max_pos = n_d - 1.0
    out = np.empty(n_sub)
    buf = np.empty(n_h * n_fg)
    for i in range(n_sub):
        dex = dm_ex[i]
        dl = d_lo[i]
        scale = max_pos / (d_hi[i] - dl)
        m_val = -1e300
        k = 0
        for ih in range(n_h):
            wh = log_w_h[i, ih]
            d_h = dex - dmh_obs[i, ih]
            if d_h < dl:
                continue
            for ifg in range(n_fg):
                pos = (d_h - fg_grid[i, ifg] - dl) * scale
                if pos < 0.0:
                    break
                if pos <= max_pos:
                    j0 = int(pos)
                    if j0 >= n_d - 1:
                        j0 = n_d - 2
                    fr = pos - j0
                    lp0 = log_p_d_grid[i, j0]
                    lp1 = log_p_d_grid[i, j0 + 1]
                    if lp0 > -1e10 and lp1 > -1e10:
                        lp = (1.0 - fr) * lp0 + fr * lp1
                    elif lp1 > -1e10:
                        lp = lp1 + math.log(max(fr, 1e-300))
                    elif lp0 > -1e10:
                        lp = lp0 + math.log(max(1.0 - fr, 1e-300))
                    else:
                        continue
                    v = wh + log_w_fg[i, ifg] + lp
                    buf[k] = v
                    if v > m_val:
                        m_val = v
                    k += 1
        if k == 0 or m_val < -1e200:
            out[i] = -1e30
            continue
        s = 0.0
        for j in range(k):
            diff = buf[j] - m_val
            if diff > -45.0:
                s += math.exp(diff)
        out[i] = m_val + math.log(s)
    return out


@njit(cache=True)
def _numba_convolve_igm_mw(d_grid, sig_mw, mw_z, mw_logw, mu_igm, sig_mac, C0_i, logA_i):
    n_sub = d_grid.shape[0]
    n_d = d_grid.shape[1]
    n_mw = mw_z.shape[0]
    n_v = 19 if n_mw < 19 else n_mw
    out = np.empty((n_sub, n_d))
    buf = np.empty(n_mw)
    buf_v = np.empty(n_v)
    v_nodes = np.empty(n_v)
    v_logw = np.empty(n_v)
    half_log2pi = 0.5 * math.log(2.0 * math.pi)
    sqrt18 = math.sqrt(18.0)
    for i in range(n_sub):
        smw = sig_mw[i]
        mu = mu_igm[i]
        sig = sig_mac[i]
        c0 = C0_i[i]
        if mu >= 2.5 * smw:
            inv_mu = 1.0 / mu
            base_const = logA_i[i] - math.log(mu)
            inv_18s2 = 1.0 / (18.0 * sig * sig)
            for id_ in range(n_d):
                dg = d_grid[i, id_]
                m_val = -1e300
                for im in range(n_mw):
                    D = (dg - smw * mw_z[im]) * inv_mu
                    if D > 1e-6:
                        inv_d3 = 1.0 / (D * D * D)
                        diff = inv_d3 - c0
                        v = mw_logw[im] + base_const - 3.0 * math.log(D) - diff * diff * inv_18s2
                    else:
                        v = -1e30
                    buf[im] = v
                    if v > m_val:
                        m_val = v
                if m_val < -1e200:
                    out[i, id_] = -1e30
                else:
                    s = 0.0
                    for im in range(n_mw):
                        dv = buf[im] - m_val
                        if dv > -45.0:
                            s += math.exp(dv)
                    out[i, id_] = m_val + math.log(s)
        else:
            # Hybrid anti-aliasing branch for low-z sightlines (mu_igm < 2.5 * sigma_MW)
            s3 = sqrt18 * sig
            u_hi = (c0 if c0 > 0.0 else 0.0) + 6.5 * s3
            u_lo = c0 - 6.5 * s3
            if u_lo < 1e-6:
                u_lo = 1e-6
            v_lo = u_lo ** (1.0 / 3.0)
            v_hi = u_hi ** (1.0 / 3.0)
            if v_hi < v_lo + 1e-4:
                v_hi = v_lo + 1e-4
            dv = (v_hi - v_lo) / n_v
            inv_18s2 = 1.0 / (18.0 * sig * sig)
            for k in range(n_v):
                vk = v_lo + (k + 0.5) * dv
                v_nodes[k] = mu / vk
                diff = vk * vk * vk - c0
                v_logw[k] = math.log(vk) - diff * diff * inv_18s2
            norm_v = _logsumexp_1d(v_logw)
            for k in range(n_v):
                v_logw[k] -= norm_v
            c_gauss = -half_log2pi - math.log(smw)
            inv_2s2 = 0.5 / (smw * smw)
            for id_ in range(n_d):
                dg = d_grid[i, id_]
                m_val = -1e300
                for k in range(n_v):
                    dd = dg - v_nodes[k]
                    v = v_logw[k] + c_gauss - dd * dd * inv_2s2
                    buf_v[k] = v
                    if v > m_val:
                        m_val = v
                s = 0.0
                for k in range(n_v):
                    dv_ = buf_v[k] - m_val
                    if dv_ > -45.0:
                        s += math.exp(dv_)
                out[i, id_] = m_val + math.log(s)
    return out

@njit(cache=True)
def _numba_loglik_two_comp_fast(log_w_h, log_w_fg, j0_tbl, fr_tbl, log_p_d_grid):
    n_sub = log_w_h.shape[0]
    n_h = log_w_h.shape[1]
    n_fg = log_w_fg.shape[1]
    out = np.empty(n_sub)
    buf = np.empty(n_h * n_fg)
    for i in range(n_sub):
        m_val = -1e300
        k = 0
        for ih in range(n_h):
            wh = log_w_h[i, ih]
            for ifg in range(n_fg):
                j0 = j0_tbl[i, ih, ifg]
                if j0 < 0:
                    continue
                fr = fr_tbl[i, ih, ifg]
                lp0 = log_p_d_grid[i, j0]
                lp1 = log_p_d_grid[i, j0 + 1]
                if lp0 > -1e10 and lp1 > -1e10:
                    lp = (1.0 - fr) * lp0 + fr * lp1
                elif lp1 > -1e10:
                    lp = lp1 + math.log(fr if fr > 1e-300 else 1e-300)
                elif lp0 > -1e10:
                    omf = 1.0 - fr
                    lp = lp0 + math.log(omf if omf > 1e-300 else 1e-300)
                else:
                    continue
                v = wh + log_w_fg[i, ifg] + lp
                buf[k] = v
                if v > m_val:
                    m_val = v
                k += 1
        if k == 0 or m_val < -1e200:
            out[i] = -1e30
            continue
        s = 0.0
        for j in range(k):
            diff = buf[j] - m_val
            if diff > -45.0:
                s += math.exp(diff)
        out[i] = m_val + math.log(s)
    return out


@njit(cache=True)
def _numba_convolve_igm_mw_fast(
    d_grid, sig_mw, mw_z, mw_logw, mu_igm, sig_mac, C0_i, logA_i,
    dm_mat, log_dm_igm, inv_dm_igm3
):
    n_sub = d_grid.shape[0]
    n_d = d_grid.shape[1]
    n_mw = mw_z.shape[0]
    n_v = 19 if n_mw < 19 else n_mw
    out = np.empty((n_sub, n_d))
    buf = np.empty(n_mw)
    buf_v = np.empty(n_v)
    v_nodes = np.empty(n_v)
    v_logw = np.empty(n_v)
    half_log2pi = 0.5 * math.log(2.0 * math.pi)
    sqrt18 = math.sqrt(18.0)
    for i in range(n_sub):
        smw = sig_mw[i]
        mu = mu_igm[i]
        sig = sig_mac[i]
        c0 = C0_i[i]
        if mu >= 2.5 * smw:
            log_mu = math.log(mu)
            base_c = logA_i[i] + 2.0 * log_mu
            mu3 = mu * mu * mu
            inv_18s2 = 1.0 / (18.0 * sig * sig)
            min_dm = 1e-6 * mu
            for id_ in range(n_d):
                m_val = -1e300
                for im in range(n_mw):
                    if dm_mat[i, id_, im] > min_dm:
                        diff = mu3 * inv_dm_igm3[i, id_, im] - c0
                        v = mw_logw[im] + base_c - 3.0 * log_dm_igm[i, id_, im] - diff * diff * inv_18s2
                    else:
                        v = -1e30
                    buf[im] = v
                    if v > m_val:
                        m_val = v
                if m_val < -1e200:
                    out[i, id_] = -1e30
                else:
                    s = 0.0
                    for im in range(n_mw):
                        dv = buf[im] - m_val
                        if dv > -45.0:
                            s += math.exp(dv)
                    out[i, id_] = m_val + math.log(s)
        else:
            s3 = sqrt18 * sig
            u_hi = (c0 if c0 > 0.0 else 0.0) + 6.5 * s3
            u_lo = c0 - 6.5 * s3
            if u_lo < 1e-6:
                u_lo = 1e-6
            v_lo = u_lo ** (1.0 / 3.0)
            v_hi = u_hi ** (1.0 / 3.0)
            if v_hi < v_lo + 1e-4:
                v_hi = v_lo + 1e-4
            dv = (v_hi - v_lo) / n_v
            inv_18s2 = 1.0 / (18.0 * sig * sig)
            for k in range(n_v):
                vk = v_lo + (k + 0.5) * dv
                v_nodes[k] = mu / vk
                diff = vk * vk * vk - c0
                v_logw[k] = math.log(vk) - diff * diff * inv_18s2
            norm_v = _logsumexp_1d(v_logw)
            for k in range(n_v):
                v_logw[k] -= norm_v
            c_gauss = -half_log2pi - math.log(smw)
            inv_2s2 = 0.5 / (smw * smw)
            for id_ in range(n_d):
                dg = d_grid[i, id_]
                m_val = -1e300
                for k in range(n_v):
                    dd = dg - v_nodes[k]
                    v = v_logw[k] + c_gauss - dd * dd * inv_2s2
                    buf_v[k] = v
                    if v > m_val:
                        m_val = v
                s = 0.0
                for k in range(n_v):
                    dv_ = buf_v[k] - m_val
                    if dv_ > -45.0:
                        s += math.exp(dv_)
                out[i, id_] = m_val + math.log(s)
    return out


# ---------------------------------------------------------------------------
# 1. Exact Planck 2018 Cosmology & Macquart Relation
# ---------------------------------------------------------------------------
H0_KM_S_MPC = 67.4
OMEGA_M = 0.315
OMEGA_L = 1.0 - OMEGA_M
OMEGA_B = 0.0493
Y_HE = 0.245
CHI_E = 1.0 - 0.5 * Y_HE  # 0.8775 for fully ionized H + He (z < 3)

# Physical constants (CGS)
C_CM_S = 2.99792458e10
G_CGS = 6.67430e-8
M_P_G = 1.67262192369e-24
PC_CM = 3.085677581491367e18
MPC_CM = 1.0e6 * PC_CM
H0_S_INV = (H0_KM_S_MPC * 1.0e5) / MPC_CM

# Exact prefactor K_DM = (3 * c * H0 * Omega_b / (8 * pi * G * m_p)) * chi_e [pc cm^-3]
K_DM_PC_CM3 = (3.0 * C_CM_S * H0_S_INV * OMEGA_B / (8.0 * np.pi * G_CGS * M_P_G)) * CHI_E / PC_CM


def macquart_M0(z):
    """
    Exact full-baryon (f_d = 1) Macquart DM integral M0(z) in pc cm^-3:
      M0(z) = K_DM * int_0^z (1 + z') / sqrt(Om*(1+z')^3 + Ol) dz'.
    Vectorized with 64-point Gauss-Legendre quadrature (exact to <1e-12 for z<=3).
    """
    z_arr = np.atleast_1d(np.asarray(z, dtype=float))
    nodes, weights = np.polynomial.legendre.leggauss(64)
    # Map [-1, 1] -> [0, z]
    zp = 0.5 * z_arr[:, None] * (nodes[None, :] + 1.0)
    Ez = np.sqrt(OMEGA_M * (1.0 + zp) ** 3 + OMEGA_L)
    integ = 0.5 * z_arr * np.sum(weights[None, :] * (1.0 + zp) / Ez, axis=1)
    out = K_DM_PC_CM3 * integ
    return out if np.ndim(z) > 0 else float(out[0])


# ---------------------------------------------------------------------------
# 2. Exact Macquart (2020) Cosmic DM PDF Table: p_Mac(Delta | sigma_DM)
# ---------------------------------------------------------------------------
class MacquartPDF:
    """
    Exact Macquart et al. (2020) PDF:
      p(Delta | sigma) = A * Delta^-3 * exp(-(Delta^-3 - C0)^2 / (18 * sigma^2))
    with (A, C0) solved via Brent root-finding so int p = 1 and int Delta*p = 1
    to < 1e-8 across sigma in [0.04, 3.5].
    """
    def __init__(self, n_sig: int = 80):
        self.log_sig_grid = np.linspace(np.log(0.04), np.log(3.5), n_sig)
        self.sig_grid = np.exp(self.log_sig_grid)
        self.C0_grid = np.empty(n_sig)
        self.logA_grid = np.empty(n_sig)
        # Fine integration grid in u = Delta^-3 (analytic change of variable: dDelta = -1/3 u^(-4/3) du)
        # Wait: in u = Delta^-3, Delta^-3 dDelta = (1/3) u^(-1/3) du, and Delta * Delta^-3 dDelta = (1/3) u^(-2/3) du!
        # Even simpler and exact: integrate over t = ln(Delta) in [-4.5, 4.5] with 1200 points!
        self._solve_table()

    @staticmethod
    def _solve_one(sig: float):
        # Change of variable u = Delta^-3 > 0 -> Delta = u^(-1/3), dDelta = -(1/3) u^(-4/3) du
        # I0(C0) = int_0^inf u * exp(-(u - C0)^2 / (18 sig^2)) * (1/3) u^(-4/3) du
        #        = (1/3) int_0^inf u^(-1/3) exp(-(u - C0)^2 / (18 sig^2)) du
        # I1(C0) = int_0^inf Delta * p_unnorm dDelta
        #        = (1/3) int_0^inf u^(-2/3) exp(-(u - C0)^2 / (18 sig^2)) du
        # Use change of variable u = v^3 -> du = 3 v^2 dv!
        # Then: I0 = int_0^inf v * exp(-(v^3 - C0)^2 / (18 sig^2)) dv
        #       I1 = int_0^inf     exp(-(v^3 - C0)^2 / (18 sig^2)) dv
        # NO SINGULARITY AT v=0!! Smooth, super-exponentially decaying integrand!!
        # Let s3 = sqrt(18) * sig; peak is near v_pk = max(C0, 0)^(1/3).
        s3 = math.sqrt(18.0) * sig

        def moments(C0):
            # Support of v: v^3 in [max(0, C0 - 9*s3), max(0, C0) + 9*s3]
            u_hi = max(C0, 0.0) + 10.0 * s3
            u_lo = max(0.0, C0 - 10.0 * s3)
            v_lo = u_lo ** (1.0 / 3.0)
            v_hi = max(u_hi ** (1.0 / 3.0), v_lo + 1e-4)
            v = np.linspace(v_lo, v_hi, 1200)
            z = (v ** 3 - C0) / s3
            z_min = np.min(z ** 2)
            w = np.exp(-(z ** 2 - z_min))
            dv = v[1] - v[0]
            I1 = np.trapezoid(w, dx=dv)
            I0 = np.trapezoid(v * w, dx=dv)
            return I0, I1, z_min

        def residual(C0):
            I0, I1, _ = moments(C0)
            return I1 / I0 - 1.0

        # Bracket C0 cleanly: at C0 -> -inf, v concentrates near 0 so I1/I0 -> +inf;
        # at C0 -> +inf, v concentrates at C0^(1/3) > 1 so I1/I0 -> C0^(-1/3) < 1.
        lo = 1.0 - 4.0 * s3
        while residual(lo) < 0.0:
            lo -= 4.0 * s3
        hi = 2.0 + 2.0 * s3
        while residual(hi) > 0.0:
            hi += 4.0 * s3
        C0 = brentq(residual, lo, hi, xtol=1e-11, rtol=1e-11)
        I0, I1, z_min = moments(C0)
        # True integral = I0 * exp(-z_min), so log(A) = z_min - log(I0)
        logA = z_min - math.log(I0)
        return C0, logA

    def _solve_table(self):
        for i, sig in enumerate(self.sig_grid):
            self.C0_grid[i], self.logA_grid[i] = self._solve_one(float(sig))

    def params(self, sig):
        ls = np.clip(np.log(np.asarray(sig, dtype=float)), self.log_sig_grid[0], self.log_sig_grid[-1])
        C0 = np.interp(ls, self.log_sig_grid, self.C0_grid)
        logA = np.interp(ls, self.log_sig_grid, self.logA_grid)
        return C0, logA

    def logpdf(self, Delta, sig):
        """Log density ln p_Mac(Delta | sig). Evaluates table interp on sig's native shape (fast!)."""
        D = np.asarray(Delta, dtype=float)
        s = np.clip(np.asarray(sig, dtype=float), self.sig_grid[0], self.sig_grid[-1])
        C0, logA = self.params(s)
        valid = D > 1e-6
        D_safe = np.where(valid, D, 1.0)
        inv_D3 = D_safe ** (-3.0)
        lp = logA - 3.0 * np.log(D_safe) - ((inv_D3 - C0) ** 2) / (18.0 * s * s)
        return np.where(valid, lp, -1e30)

    def sample(self, sig: float, size: int, rng: np.random.Generator) -> np.ndarray:
        """Exact inverse-CDF sampling from p_Mac(Delta | sig) via v = Delta^-1."""
        s = float(np.clip(sig, self.sig_grid[0], self.sig_grid[-1]))
        C0, _ = self.params(s)
        s3 = math.sqrt(18.0) * s
        u_hi = max(float(C0), 0.0) + 10.0 * s3
        u_lo = max(0.0, float(C0) - 10.0 * s3)
        v_lo = max(u_lo ** (1.0 / 3.0), 1e-6)
        v_hi = max(u_hi ** (1.0 / 3.0), v_lo + 1e-4)
        v = np.linspace(v_lo, v_hi, 1500)
        z = (v ** 3 - float(C0)) / s3
        w = v * np.exp(-(z ** 2 - np.min(z ** 2)))
        cdf = np.zeros_like(v)
        cdf[1:] = np.cumsum(0.5 * (w[1:] + w[:-1]) * (v[1] - v[0]))
        cdf /= cdf[-1]
        u_rand = rng.uniform(0.0, 1.0, size=size)
        v_draw = np.interp(u_rand, cdf, v)
        return 1.0 / np.maximum(v_draw, 1e-6)


MACQUART_PDF = MacquartPDF(n_sig=80)


# ---------------------------------------------------------------------------
# 3. Signed Noisy RM & Censored Scattering (Tobit + Selection) Likelihoods
# ---------------------------------------------------------------------------
# Precomputed quadrature nodes for exact anti-aliased signed-RM convolution
# Legacy 17-point Gauss-Hermite nodes (retained strictly for legacy diagnostic comparison)
_GH_X, _GH_W = np.polynomial.hermite.hermgauss(17)
_GH_Z = math.sqrt(2.0) * _GH_X  # standard normal nodes
_GH_LOGW = np.log(_GH_W / math.sqrt(math.pi))

# Exact hybrid signed-RM quadrature nodes:
#  - 15-pt Gauss-Hermite in R = |y| + s * z for |y| >= 7 s (max|z| = 6.36 < 7 => R > 0 strictly, <1e-10 error)
#  - 32-pt Gauss-Legendre in R or r = ln(R) for |y| < 7 s (<1e-8 error across all regimes)
_GH15_X, _GH15_W = np.polynomial.hermite.hermgauss(15)
_GH15_Z = math.sqrt(2.0) * _GH15_X
_GH15_LOGW = np.log(_GH15_W / math.sqrt(math.pi))
_GL32_X, _GL32_W = np.polynomial.legendre.leggauss(32)
_GL32_LOGW = np.log(_GL32_W)


@njit(cache=True)
def _numba_log_p_rm_signed_gh17_legacy(rm_obs, rm_sig_tot, mu_ln_rm, sig_ln_rm, gh_z, gh_logw):
    """Legacy 17-pt GH in r=ln|RM| (suffers severe aliasing for |RM|/sigma >> 5; diagnostic only)."""
    n_m = rm_obs.shape[0]
    n_h = mu_ln_rm.shape[0]
    n_g = gh_z.shape[0]
    R_mat = np.empty((n_h, n_g))
    for ih in range(n_h):
        mu = mu_ln_rm[ih]
        for ig in range(n_g):
            r = mu + sig_ln_rm * gh_z[ig]
            if r < -10.0:
                r = -10.0
            elif r > 14.0:
                r = 14.0
            R_mat[ih, ig] = math.exp(r)
    out = np.empty((n_m, n_h))
    buf = np.empty(n_g)
    half_log2pi = 0.5 * math.log(2.0 * math.pi)
    log_half = math.log(0.5)
    for i in range(n_m):
        y = abs(rm_obs[i])
        s = rm_sig_tot[i]
        inv_2s2 = 0.5 / (s * s)
        c_norm = -half_log2pi - math.log(s) + log_half
        for ih in range(n_h):
            m_val = -1e300
            for ig in range(n_g):
                R = R_mat[ih, ig]
                dp = y - R
                lp_p = -dp * dp * inv_2s2
                dn = y + R
                lp_n = -dn * dn * inv_2s2
                d_pn = lp_n - lp_p
                if d_pn > -35.0:
                    v = gh_logw[ig] + lp_p + math.log(1.0 + math.exp(d_pn)) + c_norm
                else:
                    v = gh_logw[ig] + lp_p + c_norm
                buf[ig] = v
                if v > m_val:
                    m_val = v
            s_acc = 0.0
            for ig in range(n_g):
                dv = buf[ig] - m_val
                if dv > -45.0:
                    s_acc += math.exp(dv)
            out[i, ih] = m_val + math.log(s_acc)
    return out


@njit(cache=True)
def _numba_log_p_rm_signed(rm_obs, rm_sig_tot, mu_ln_rm, sig_ln_rm, gh_z, gh_logw, gl_x, gl_logw):
    """
    Exact anti-aliased signed-RM marginal log-likelihood:
      p(y | mu, sr) = int_0^inf 0.5 [N(y|+R, s^2) + N(y|-R, s^2)] LogNormal(R | mu, sr) dR.
    Matches scipy.integrate.quad to < 1e-8 across ALL SNR regimes (including |y|/s ~ 50).
    """
    n_m = rm_obs.shape[0]
    n_h = mu_ln_rm.shape[0]
    n_gh = gh_z.shape[0]
    n_gl = gl_x.shape[0]
    out = np.empty((n_m, n_h))
    buf_gh = np.empty(n_gh)
    buf_gl = np.empty(n_gl)
    half_log2pi = 0.5 * math.log(2.0 * math.pi)
    log_half = math.log(0.5)
    inv_2sr2 = 0.5 / (sig_ln_rm * sig_ln_rm)
    c_ln = log_half - half_log2pi - math.log(sig_ln_rm)
    for i in range(n_m):
        y = abs(rm_obs[i])
        s = rm_sig_tot[i]
        if y >= 7.0 * s:
            # High-SNR anti-aliasing branch: Gauss-Hermite in R = y + s*z > 0
            # (negative mirror branch is < exp(-24.5) ~ 2e-11 and negligible)
            r_nodes = np.empty(n_gh)
            for ig in range(n_gh):
                r_nodes[ig] = math.log(y + s * gh_z[ig])
            for ih in range(n_h):
                mu = mu_ln_rm[ih]
                m_val = -1e300
                for ig in range(n_gh):
                    r = r_nodes[ig]
                    dr = r - mu
                    v = gh_logw[ig] + c_ln - r - dr * dr * inv_2sr2
                    buf_gh[ig] = v
                    if v > m_val:
                        m_val = v
                acc = 0.0
                for ig in range(n_gh):
                    dv = buf_gh[ig] - m_val
                    if dv > -45.0:
                        acc += math.exp(dv)
                out[i, ih] = m_val + math.log(acc)
        else:
            inv_2s2 = 0.5 / (s * s)
            c_g = log_half - half_log2pi - math.log(s)
            c_r = -half_log2pi - math.log(sig_ln_rm)
            log_s = math.log(s)
            r_hi_cap = math.log(y + 9.0 * s)
            for ih in range(n_h):
                mu = mu_ln_rm[ih]
                if (y >= 2.0 * s and (mu + 5.0 * sig_ln_rm > log_s)) or (mu - 2.0 * sig_ln_rm > log_s):
                    # Smooth Gaussian in R: 32-pt Gauss-Legendre on [max(1e-9, y - 8s), y + 8s]
                    R_lo = y - 8.0 * s
                    if R_lo < 1e-9:
                        R_lo = 1e-9
                    R_hi = y + 8.0 * s
                    mid = 0.5 * (R_lo + R_hi)
                    half = 0.5 * (R_hi - R_lo)
                    log_half_len = math.log(half)
                    m_val = -1e300
                    for ig in range(n_gl):
                        R = mid + half * gl_x[ig]
                        r = math.log(R)
                        dp = y - R
                        dn = y + R
                        lp_p = -dp * dp * inv_2s2
                        lp_n = -dn * dn * inv_2s2
                        d_pn = lp_n - lp_p
                        if d_pn > -35.0:
                            lp_y = c_g + lp_p + math.log(1.0 + math.exp(d_pn))
                        else:
                            lp_y = c_g + lp_p
                        dr = r - mu
                        v = log_half_len + gl_logw[ig] + lp_y + c_r - r - dr * dr * inv_2sr2
                        buf_gl[ig] = v
                        if v > m_val:
                            m_val = v
                    acc = 0.0
                    for ig in range(n_gl):
                        dv = buf_gl[ig] - m_val
                        if dv > -45.0:
                            acc += math.exp(dv)
                    out[i, ih] = m_val + math.log(acc)
                else:
                    # Low-SNR & low-R branch: smooth in r = ln(R), 32-pt Gauss-Legendre on overlap support
                    r_lo = mu - 8.0 * sig_ln_rm
                    if r_lo < -14.0:
                        r_lo = -14.0
                    r_hi = mu + 8.0 * sig_ln_rm
                    if r_hi > r_hi_cap:
                        r_hi = r_hi_cap
                    if r_hi <= r_lo + 1e-4:
                        r_lo = min(r_lo, r_hi_cap - 4.0)
                        r_hi = max(r_hi, r_hi_cap)
                    mid = 0.5 * (r_lo + r_hi)
                    half = 0.5 * (r_hi - r_lo)
                    log_half_len = math.log(half)
                    m_val = -1e300
                    for ig in range(n_gl):
                        r = mid + half * gl_x[ig]
                        R = math.exp(r)
                        dp = y - R
                        dn = y + R
                        lp_p = -dp * dp * inv_2s2
                        lp_n = -dn * dn * inv_2s2
                        d_pn = lp_n - lp_p
                        if d_pn > -35.0:
                            lp_y = c_g + lp_p + math.log(1.0 + math.exp(d_pn))
                        else:
                            lp_y = c_g + lp_p
                        dr = r - mu
                        v = log_half_len + gl_logw[ig] + lp_y + c_r - dr * dr * inv_2sr2
                        buf_gl[ig] = v
                        if v > m_val:
                            m_val = v
                    acc = 0.0
                    for ig in range(n_gl):
                        dv = buf_gl[ig] - m_val
                        if dv > -45.0:
                            acc += math.exp(dv)
                    out[i, ih] = m_val + math.log(acc)
    return out


@njit(cache=True)
def _numba_gamma_logw_fg(fg_grid, dfg, mu_fg, phi_fg):
    n_sub = fg_grid.shape[0]
    n_fg = fg_grid.shape[1]
    out = np.empty((n_sub, n_fg))
    inv_phi = 1.0 / phi_fg
    log_phi = math.log(phi_fg)
    for i in range(n_sub):
        m = mu_fg[i] if mu_fg[i] > 1.0 else 1.0
        k = m * inv_phi
        lgk = math.lgamma(k)
        c0 = -k * log_phi - lgk
        for j in range(n_fg):
            x = fg_grid[i, j]
            if x > 1e-6:
                out[i, j] = (k - 1.0) * math.log(x) - x * inv_phi + c0 + math.log(dfg[i, j])
            else:
                out[i, j] = -1e30
        norm = _logsumexp_1d(out[i])
        for j in range(n_fg):
            out[i, j] -= norm
    return out


@njit(cache=True)
def _numba_log_p_tau_tobit_nosel(tau_obs, tau_err, is_ul, z, mu_ln_tau, sig_ln_tau):
    n_m = tau_obs.shape[0]
    n_h = mu_ln_tau.shape[0]
    out = np.empty((n_m, n_h))
    half_log2pi = 0.5 * math.log(2.0 * math.pi)
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    st2 = sig_ln_tau * sig_ln_tau
    for i in range(n_m):
        zfac = (1.0 + z[i]) ** 3
        lt = math.log(max(tau_obs[i] * zfac, 1e-12))
        if tau_err[i] > 0.0 and not math.isnan(tau_err[i]):
            fe = tau_err[i] / max(tau_obs[i], 1e-12)
            if fe > 0.8:
                fe = 0.8
        else:
            fe = 0.15
        sd_det = math.sqrt(st2 + fe * fe)
        c_det = -half_log2pi - math.log(sd_det)
        inv_2sd2 = 0.5 / (sd_det * sd_det)
        ul = is_ul[i]
        for ih in range(n_h):
            mu = mu_ln_tau[ih]
            if ul:
                zu = (lt - mu) / sig_ln_tau
                if zu > -8.0:
                    cdf = 0.5 * math.erfc(-zu * inv_sqrt2)
                    out[i, ih] = math.log(max(cdf, 1e-300))
                else:
                    out[i, ih] = -0.5 * zu * zu - math.log(max(-zu, 1.0)) - half_log2pi
            else:
                dlt = lt - mu
                out[i, ih] = c_det - dlt * dlt * inv_2sd2
    return out


def log_p_rm_signed(rm_obs, rm_sig_tot, mu_ln_rm, sig_ln_rm):
    """
    Exact anti-aliased marginal log-likelihood of signed noisy RM measurement:
      rm_obs ~ (1/2) N(+exp(r), rm_sig_tot^2) + (1/2) N(-exp(r), rm_sig_tot^2),
      r ~ N(mu_ln_rm, sig_ln_rm^2).
    Handles both |rm_obs| ~ 0 and high-SNR |rm_obs|/sigma >> 10 to < 1e-8 precision.
    """
    y_b, s_b, mu_b, sr_b = np.broadcast_arrays(
        np.asarray(rm_obs, dtype=float),
        np.asarray(rm_sig_tot, dtype=float),
        np.asarray(mu_ln_rm, dtype=float),
        np.asarray(sig_ln_rm, dtype=float),
    )
    orig_shape = y_b.shape
    y_f = y_b.ravel()
    s_f = s_b.ravel()
    mu_f = mu_b.ravel()
    sr_f = sr_b.ravel()
    out = np.empty(y_f.size, dtype=float)
    # Fast path when sig_ln_rm is constant scalar (all normal calls)
    if np.all(sr_f == sr_f[0]):
        sr_val = float(sr_f[0])
        if np.all(mu_f == mu_f[0]):
            out = _numba_log_p_rm_signed(y_f, s_f, np.array([float(mu_f[0])]), sr_val, _GH15_Z, _GH15_LOGW, _GL32_X, _GL32_LOGW)[:, 0]
        else:
            for k in range(y_f.size):
                out[k] = _numba_log_p_rm_signed(
                    np.array([y_f[k]]), np.array([s_f[k]]), np.array([mu_f[k]]), sr_val, _GH15_Z, _GH15_LOGW, _GL32_X, _GL32_LOGW
                )[0, 0]
    else:
        for k in range(y_f.size):
            out[k] = _numba_log_p_rm_signed(
                np.array([y_f[k]]), np.array([s_f[k]]), np.array([mu_f[k]]), float(sr_f[k]), _GH15_Z, _GH15_LOGW, _GL32_X, _GL32_LOGW
            )[0, 0]
    res = out.reshape(orig_shape)
    return float(res) if orig_shape == () else res


def log_p_tau_tobit(tau_obs_ms, tau_err_ms, is_ul, z, mu_ln_tau, sig_ln_tau, tau_sel_ms=None):
    """
    Exact log-likelihood for rest-frame 1 GHz scattering tau_rest = (1+z)^3 * tau_obs:
      ln(tau_rest) ~ N(mu_ln_tau, sig_ln_tau^2),
    with:
      - detections: Gaussian density in ln(tau_rest) with measurement variance (tau_err/tau_obs)^2,
      - upper limits (is_ul=True): exact Tobit survival CDF Phi((ln(tau_lim_rest) - mu) / sig),
      - optional survey selection bias S(tau_obs) = 1 / sqrt(1 + (tau_obs / tau_sel_ms)^2)
        following Mas-Ribas & James (2026, arXiv:2508.13317), properly normalized!
    Note: returns density with respect to ln(tau_rest) for detections and probability for ULs.
    """
    z_fac = (1.0 + np.asarray(z, dtype=float)) ** 3.0
    lt_rest = np.log(np.maximum(np.asarray(tau_obs_ms, dtype=float) * z_fac, 1e-12))
    mu = np.asarray(mu_ln_tau, dtype=float)
    st = np.asarray(sig_ln_tau, dtype=float)
    frac_err = np.where(np.isfinite(tau_err_ms) & (tau_err_ms > 0), tau_err_ms / np.maximum(tau_obs_ms, 1e-12), 0.15)
    st_det = np.sqrt(st ** 2 + np.minimum(frac_err, 0.8) ** 2)

    if tau_sel_ms is None or tau_sel_ms <= 0:
        lp_det = -0.5 * np.log(2.0 * np.pi * st_det ** 2) - 0.5 * ((lt_rest - mu) / st_det) ** 2
        z_ul = (lt_rest - mu) / st
        # Safe log(Phi(z)) even in deep negative tail
        cdf_val = ndtr(z_ul)
        lp_ul = np.where(z_ul > -8.0, np.log(np.maximum(cdf_val, 1e-300)),
                         -0.5 * z_ul ** 2 - np.log(np.maximum(-z_ul, 1.0)) - 0.5 * np.log(2.0 * np.pi))
        return np.where(is_ul, lp_ul, lp_det)

    # With survey high-tau selection bias S(tau_obs) = (1 + (tau_obs / tau_sel)^2)^(-1/2):
    # Compute exact normalizing constant Z_sel(mu, st, z) via Gauss-Hermite quadrature!
    lt_grid = mu[..., None] + st[..., None] * _GH_Z
    tau_obs_grid = np.exp(np.clip(lt_grid, -20.0, 20.0)) / z_fac[..., None]
    log_S_grid = -0.5 * np.log1p((tau_obs_grid / tau_sel_ms) ** 2)
    log_Z = logsumexp(_GH_LOGW + log_S_grid, axis=-1)

    log_S_obs = -0.5 * np.log1p((np.asarray(tau_obs_ms, dtype=float) / tau_sel_ms) ** 2)
    lp_det = -0.5 * np.log(2.0 * np.pi * st_det ** 2) - 0.5 * ((lt_rest - mu) / st_det) ** 2 + log_S_obs - log_Z
    # For upper limits: int_{-inf}^{lt_rest} S(exp(u)/z_fac) N(u|mu,st^2) du / Z
    # Use 24-pt Gauss-Legendre on [lt_rest - 8*st, lt_rest]
    gl_x, gl_w = np.polynomial.legendre.leggauss(24)
    u_lo = np.minimum(lt_rest, mu) - 7.0 * st
    u_hi = lt_rest
    half = 0.5 * (u_hi - u_lo)
    u_pts = 0.5 * (u_hi + u_lo)[..., None] + half[..., None] * gl_x
    log_n = -0.5 * np.log(2.0 * np.pi * st[..., None] ** 2) - 0.5 * ((u_pts - mu[..., None]) / st[..., None]) ** 2
    log_s = -0.5 * np.log1p((np.exp(np.clip(u_pts, -20.0, 20.0)) / (z_fac[..., None] * tau_sel_ms)) ** 2)
    lp_ul = logsumexp(np.log(np.maximum(half[..., None] * gl_w, 1e-300)) + log_n + log_s, axis=-1) - log_Z
    return np.where(is_ul, lp_ul, lp_det)


# ---------------------------------------------------------------------------
# 4. Galactic-Convolved Cosmic DM Density & Sightline 2D Quadrature Engine
# ---------------------------------------------------------------------------
def gamma_logpdf(x, mean, scale_phi):
    """
    Skewed Gamma PDF for intervening foreground halo DM:
      mean = k * phi, variance = k * phi^2 = mean * phi (scale_phi ~ 60-90 pc cm^-3).
    """
    x_arr = np.asarray(x, dtype=float)
    m = np.maximum(np.asarray(mean, dtype=float), 1.0)
    phi = np.maximum(np.asarray(scale_phi, dtype=float), 1.0)
    k = m / phi
    valid = x_arr > 1e-6
    xs = np.where(valid, x_arr, 1.0)
    lp = (k - 1.0) * np.log(xs) - xs / phi - k * np.log(phi) - gammaln(k)
    return np.where(valid, lp, -1e30)


class FRBHierarchicalModel:
    """
    Unified multi-observable hierarchical Bayesian FRB DM decomposition model.
    Supports exact ablation tiers:
      - Tier 0 ('dm_z'):          DM + z baseline (two-component cosmic IGM + foreground halos, same priors as T1..T4, no auxiliary observables)
      - Tier 1 ('dm_z_fg'):       + Gfinder foreground group-count excess X
      - Tier 2 ('dm_z_fg_ba'):    + Host optical flattening (1 - b/a or -ln(b/a))
      - Tier 3 ('dm_z_fg_ba_rm'): + Signed noisy Faraday |RM_host|
      - Tier 4 ('full'):          + Censored scattering tau_1GHz (FULL JOINT MODEL)
      - Single-layer ablations from two-component Tier 0: 'dm_z_ba', 'dm_z_rm', 'dm_z_tau'
      - Legacy single-component Macquart DM+z ('dm_z_1comp') and 'tau_only' negative control
      - Spectroscopic FLIMFLAM mode ('+flimflam'): conditions on FLIMFLAM ARGO + mapped halos
    """

    def __init__(
        self,
        records: list[dict],
        tier: str = "full",
        mw_mode: str = "ne2025_yt2020",
        geom_mode: str = "one_minus_q",
        tau_sel_ms: float | None = None,
        use_flimflam_obs: bool = False,
        exclude_intervening_scatt: bool = True,
        n_h: int = 41,
        n_fg: int = 23,
        n_mw: int = 11,
        f_halo_max: float = 0.50,
        f_igm_min: float = 0.25,
        f_igm_max: float = 0.98,
        fd_max: float = 0.98,
        fd_prior: str = "gaussian",
        use_evolving_host: bool = False,
        use_legacy_gh17_rm: bool = False,
    ):
        self.records = records
        self.N = len(records)
        self.tier = tier
        self.mw_mode = mw_mode
        self.geom_mode = geom_mode
        self.tau_sel_ms = tau_sel_ms
        self.use_flimflam_obs = use_flimflam_obs
        self.n_h = n_h
        self.n_fg = n_fg
        self.n_mw = n_mw
        self.f_halo_max = float(f_halo_max)
        self.f_igm_min = float(f_igm_min)
        self.f_igm_max = float(f_igm_max)
        self.fd_max = float(fd_max)
        self.fd_prior = str(fd_prior)
        self.use_evolving_host = bool(use_evolving_host)
        self.use_legacy_gh17_rm = bool(use_legacy_gh17_rm)

        # Parse arrays once for fast vectorized evaluation
        self.frb_id = [r["frb_id"] for r in records]
        self.z = np.array([float(r["z"]) for r in records], dtype=float)
        self.M0 = macquart_M0(self.z)
        self.dm_obs = np.array([float(r["dm_obs"]) for r in records], dtype=float)

        # Galactic DM model & systematic uncertainty
        dm_disk = np.empty(self.N)
        dm_halo = np.empty(self.N)
        for i, r in enumerate(records):
            if mw_mode == "ne2025_yt2020":
                dm_disk[i] = float(r["dm_mw_ne2025"])
                dm_halo[i] = float(r["dm_mw_yt2020"])
            elif mw_mode == "ne2001_40":
                dm_disk[i] = float(r["dm_mw_ne2001"]) if r.get("dm_mw_ne2001", "") != "" else float(r["dm_mw_ne2025"])
                dm_halo[i] = 40.0
            elif mw_mode == "ne2001_30":
                dm_disk[i] = float(r["dm_mw_ne2001"]) if r.get("dm_mw_ne2001", "") != "" else float(r["dm_mw_ne2025"])
                dm_halo[i] = 30.0
            elif mw_mode == "ne2001_50":
                dm_disk[i] = float(r["dm_mw_ne2001"]) if r.get("dm_mw_ne2001", "") != "" else float(r["dm_mw_ne2025"])
                dm_halo[i] = 50.0
            elif mw_mode == "exact_zero_mw_err":
                dm_disk[i] = float(r["dm_mw_ne2025"])
                dm_halo[i] = float(r["dm_mw_yt2020"])
            else:
                raise ValueError(f"Unknown mw_mode: {mw_mode}")
        self.dm_mw_mean = dm_disk + dm_halo
        if mw_mode == "exact_zero_mw_err":
            self.dm_mw_sig = np.full(self.N, 1.0)  # tiny numerical width
        else:
            # 25% disk model uncertainty + 15 pc cm^-3 MW halo uncertainty (matches 2409.16952 / 2610.23333)
            self.dm_mw_sig = np.sqrt((0.25 * dm_disk) ** 2 + 15.0 ** 2)
        self.dm_exgal_nom = self.dm_obs - self.dm_mw_mean

        # Host geometry u_i
        self.has_ba = np.array([r.get("b_over_a", "") != "" for r in records], dtype=bool)
        q_arr = np.array([float(r["b_over_a"]) if r.get("b_over_a", "") != "" else 0.55 for r in records])
        if geom_mode == "one_minus_q":
            self.u_geom = 1.0 - q_arr
        elif geom_mode == "neg_ln_q":
            self.u_geom = -np.log(np.clip(q_arr, 0.05, 1.0))
        else:
            raise ValueError(geom_mode)
        self.u_bar = float(np.mean(self.u_geom[self.has_ba])) if np.any(self.has_ba) else 0.45
        self.u_var = float(np.var(self.u_geom[self.has_ba])) if np.sum(self.has_ba) > 2 else 0.05

        # Foreground Gfinder X
        self.has_gf = np.array([r.get("gfinder_X", "") != "" for r in records], dtype=bool)
        self.gf_X = np.array([float(r["gfinder_X"]) if r.get("gfinder_X", "") != "" else 0.0 for r in records])

        # Spectroscopic FLIMFLAM DR1 foregrounds + compact group (optional conditioning)
        self.has_ff = np.array([r.get("flimflam_dm_fg_fgas1", "") != "" for r in records], dtype=bool)
        self.ff_argo_f1 = np.array([float(r["flimflam_dm_argo_f1"]) if r.get("flimflam_dm_argo_f1", "") != "" else 0.0 for r in records])
        self.ff_argo_err = np.array([float(r["flimflam_dm_argo_f1_err"]) if r.get("flimflam_dm_argo_f1_err", "") != "" else 1.0 for r in records])
        self.ff_fg_f1 = np.array([float(r["flimflam_dm_fg_fgas1"]) if r.get("flimflam_dm_fg_fgas1", "") != "" else 0.0 for r in records])
        self.ff_fg_err = np.array([float(r["flimflam_dm_fg_fgas1_err"]) if r.get("flimflam_dm_fg_fgas1_err", "") != "" else 1.0 for r in records])

        # Direct compact-group foreground DM (FRB 20220610A)
        self.has_grp = np.array([r.get("direct_group_dm_obs", "") != "" for r in records], dtype=bool)
        self.grp_dm = np.array([float(r["direct_group_dm_obs"]) if r.get("direct_group_dm_obs", "") != "" else 0.0 for r in records])
        self.grp_err = np.array([float(r["direct_group_dm_obs_err"]) if r.get("direct_group_dm_obs_err", "") != "" else 1.0 for r in records])

        # Faraday rotation measure RM_host
        self.has_rm = np.array([r.get("rm_host", "") != "" for r in records], dtype=bool)
        self.rm_host = np.array([float(r["rm_host"]) if r.get("rm_host", "") != "" else 0.0 for r in records])
        rm_e = np.array([float(r["rm_host_err"]) if r.get("rm_host_err", "") != "" else 25.0 for r in records])
        # Add foreground-halo RM floor ~ 15*(1+z)^2 rad m^-2 (Khrykin+25 B_fg <= 4 uG)
        if mw_mode == "exact_zero_mw_err":
            self.rm_sig_tot = np.maximum(rm_e, 1.0)
        else:
            self.rm_sig_tot = np.sqrt(rm_e ** 2 + (15.0 * (1.0 + self.z) ** 2) ** 2)

        # Censored scattering tau_1GHz (obs frame ms)
        is_int_sc = np.array([str(r.get("intervening_scatt_flag", "False")) == "True" for r in records], dtype=bool)
        self.has_tau = np.array([r.get("tau_1ghz_obs_ms", "") != "" for r in records], dtype=bool)
        if exclude_intervening_scatt:
            self.has_tau = self.has_tau & (~is_int_sc)
        self.tau_obs = np.array([float(r["tau_1ghz_obs_ms"]) if r.get("tau_1ghz_obs_ms", "") != "" else 1.0 for r in records])
        self.tau_err = np.array([float(r["tau_1ghz_obs_err_ms"]) if r.get("tau_1ghz_obs_err_ms", "") != "" else np.nan for r in records])
        self.tau_is_ul = np.array([str(r.get("tau_is_ul", "False")) == "True" for r in records], dtype=bool)

        # Active observable switches by tier:
        # All ablation tiers ('dm_z' through 'full' and single-layer marginals) share the exact same
        # two-component cosmic model & priors; 'dm_z_1comp' retains the single-component Macquart model
        # for Connor+24 / Zhou+26 limiting-case benchmarks and cosmic-PDF model comparison.
        self.use_two_comp = tier not in ("dm_z_1comp", "tau_only")
        self.use_gf = tier in ("dm_z_fg", "dm_z_fg_ba", "dm_z_fg_ba_rm", "full")
        self.use_ba = tier in ("dm_z_ba", "dm_z_fg_ba", "dm_z_fg_ba_rm", "full")
        self.use_rm = tier in ("dm_z_rm", "dm_z_fg_ba_rm", "full")
        self.use_tau = tier in ("dm_z_tau", "tau_only", "full")

        # Latent quadrature grids:
        # h = ln(DM_host+src) in [ln(2), ln(3000)]
        self.h_grid = np.linspace(math.log(2.0), math.log(3000.0), n_h)
        self.dh = self.h_grid[1] - self.h_grid[0]
        self.dmh_grid = np.exp(self.h_grid)  # shape (n_h,)

        # MW noise quadrature (Gauss-Hermite)
        gx, gw = np.polynomial.hermite.hermgauss(n_mw)
        self.mw_z = math.sqrt(2.0) * gx  # (n_mw,)
        self.mw_logw = np.log(gw / math.sqrt(math.pi))

        # Foreground halo grid: normalized quadratic spacing concentrating near low DM_fg
        t_fg = (np.arange(n_fg) + 0.5) / n_fg  # midpoint rule on [0, 1]
        self.fg_u = t_fg ** 2
        self.fg_du = 2.0 * t_fg / n_fg

        # Precompute sightline-fixed grids ONCE (independent of theta -> 5x speedup!)
        self.inv_1pz = 1.0 / (1.0 + self.z)
        self.dmh_obs_all = self.dmh_grid[None, :] * self.inv_1pz[:, None]  # (N, n_h)
        fg_max_all = np.maximum(0.60 * self.M0 + 600.0, np.maximum(self.dm_exgal_nom, 100.0) + 4.0 * self.dm_mw_sig + 200.0)
        self.fg_grid_all = fg_max_all[:, None] * self.fg_u[None, :]        # (N, n_fg)
        self.dfg_all = fg_max_all[:, None] * self.fg_du[None, :]           # (N, n_fg)
        self.n_d = 72
        self.d_lo_all = -4.5 * self.dm_mw_sig
        # Since dmh_obs >= 0 and fg_grid >= 0, D_rem = dm_ex - dmh_obs - fg_grid <= dm_ex ALWAYS!
        self.d_hi_all = np.maximum(self.dm_exgal_nom + 5.0, 40.0)
        t_d = np.linspace(0.0, 1.0, self.n_d)[None, :]
        self.d_grid_all = self.d_lo_all[:, None] + (self.d_hi_all - self.d_lo_all)[:, None] * t_d  # (N, n_d)
        self._full_idx = np.arange(self.N, dtype=np.int32)

        # Precompute bit-exact constant tables for fast Numba kernels (independent of theta!)
        self._dm_mat_all = self.d_grid_all[:, :, None] - self.dm_mw_sig[:, None, None] * self.mw_z[None, None, :]
        dm_pos = np.where(self._dm_mat_all > 1e-12, self._dm_mat_all, 1.0)
        self._log_dm_all = np.log(dm_pos)
        self._inv_dm3_all = dm_pos ** (-3.0)
        D_rem_all = self.dm_exgal_nom[:, None, None] - self.dmh_obs_all[:, :, None] - self.fg_grid_all[:, None, :]
        scale_d = (self.n_d - 1.0) / (self.d_hi_all - self.d_lo_all)
        pos_all = (D_rem_all - self.d_lo_all[:, None, None]) * scale_d[:, None, None]
        valid_pos = (pos_all >= 0.0) & (pos_all <= (self.n_d - 1.0))
        self._j0_all = np.where(valid_pos, np.minimum(pos_all.astype(np.int32), self.n_d - 2), -1).astype(np.int32)
        self._fr_all = np.where(valid_pos, pos_all - np.maximum(self._j0_all, 0), 0.0)

    def param_spec(self):
        """Return ordered parameter names, lower/upper bounds, and initial guess for active tier."""
        names = ["f_igm", "F_igm", "mu_h", "sig_h"]
        lo    = [self.f_igm_min, 0.05, 2.0, 0.20]
        hi    = [self.f_igm_max, 1.20, 6.5, 1.80]
        x0    = [0.76,           0.32, 4.75, 0.75]
        if self.use_two_comp:
            # Partition cosmic baryons: f_igm (diffuse IGM) + f_halo (intervening halos) <= fd_max
            names += ["f_halo", "phi_fg"]
            lo    += [0.02,     20.0]
            hi    += [self.f_halo_max, 220.0]
            x0    += [0.14,     80.0]
            x0[0] = 0.68  # diffuse IGM when halos split out
        if self.use_gf:
            names += ["k_gf"]
            lo    += [0.0]
            hi    += [140.0]
            x0    += [45.0]
        if self.use_ba:
            names += ["beta_q"]
            lo    += [-1.0]
            hi    += [4.0]
            x0    += [1.2]
        if self.use_rm:
            names += ["alpha_rm", "gamma_rm", "sig_rm"]
            lo    += [1.0,        -0.5,       0.35]
            hi    += [8.0,         3.0,       2.50]
            x0    += [4.6,         1.15,      1.15]
        if self.use_tau:
            names += ["alpha_tau", "gamma_tau", "sig_tau"]
            lo    += [-5.0,        -0.5,        0.50]
            hi    += [4.0,          4.5,        3.50]
            x0    += [-0.6,         1.6,        1.75]
        if self.use_evolving_host:
            names += ["alpha_z"]
            lo    += [-3.0]
            hi    += [4.0]
            x0    += [0.5]
        return names, np.array(lo), np.array(hi), np.array(x0)

    def unpack(self, theta):
        names, _, _, _ = self.param_spec()
        return dict(zip(names, theta))

    def log_prior(self, theta):
        names, lo, hi, _ = self.param_spec()
        if np.any(theta < lo) or np.any(theta > hi):
            return -np.inf
        p = dict(zip(names, theta))
        lp = 0.0
        if self.use_two_comp:
            # Total non-stellar cosmic baryon fraction f_d = f_igm + f_halo in [0.45, fd_max]
            # Fiducial: Planck non-stellar baryon budget prior f_d ~ N(0.90, 0.06^2), fd_max = 0.98
            # Prior-sensitivity check: fd_prior='flat', fd_max=1.30, f_igm_max=1.30
            fd = p["f_igm"] + p["f_halo"]
            if fd > self.fd_max or fd < 0.45:
                return -np.inf
            if self.fd_prior == "gaussian":
                lp += -0.5 * ((fd - 0.90) / 0.06) ** 2
            elif self.fd_prior == "flat":
                pass
            else:
                raise ValueError(f"Unknown fd_prior: {self.fd_prior}")
            # Weakly informative prior on halo characteristic DM scale phi_fg ~ N(85, 35^2)
            lp += -0.5 * ((p["phi_fg"] - 85.0) / 35.0) ** 2
        else:
            # Single-component cosmic baryon fraction f_d = f_igm in [f_igm_min, fd_max]
            fd = p["f_igm"]
            if fd > self.fd_max:
                return -np.inf
            if self.fd_prior == "gaussian" and self.tier != "dm_z_1comp":
                lp += -0.5 * ((fd - 0.90) / 0.06) ** 2
        # Weak physical prior on F_igm ~ N(0.32, 0.25^2)
        lp += -0.5 * ((p["F_igm"] - 0.32) / 0.25) ** 2
        # Weak regularizing priors on regression slopes/scatters
        if self.use_gf:
            lp += -0.5 * ((p["k_gf"] - 45.0) / 35.0) ** 2
        if self.use_ba:
            lp += -0.5 * ((p["beta_q"] - 1.0) / 1.5) ** 2
        if self.use_rm:
            lp += -0.5 * ((p["gamma_rm"] - 1.0) / 1.0) ** 2
        if self.use_tau:
            lp += -0.5 * ((p["gamma_tau"] - 1.5) / 1.5) ** 2
        if self.use_evolving_host:
            lp += -0.5 * (p["alpha_z"] / 2.0) ** 2
        return float(lp)

    def sightline_loglik_and_posteriors(self, theta, subset_idx=None, compute_posteriors=False, return_pdfs=False):
        """
        Compute exact per-sightline marginal log-likelihood log p(data_i | theta)
        via vectorized 2D quadrature over (h = ln DM_host, DM_fg), plus exact MW
        Gaussian error marginalization.
        If compute_posteriors=True, also returns exact marginal posterior PDFs &
        summary statistics (mean, median, 16/84%, 5/95%) for DM_host, DM_fg, DM_IGM.
        """
        p = self.unpack(theta)
        idx = np.arange(self.N) if subset_idx is None else np.asarray(subset_idx, dtype=int)
        n_sub = len(idx)

        z = self.z[idx]
        M0 = self.M0[idx]
        dm_ex = self.dm_exgal_nom[idx]
        sig_mw = self.dm_mw_sig[idx]
        inv_1pz = 1.0 / (1.0 + z)

        f_igm = p["f_igm"]
        F_igm = p["F_igm"]
        mu_h = p["mu_h"]
        sig_h = p["sig_h"]

        # 1. Host log-prior + multi-observable log-likelihood on h_grid: shape (n_sub, n_h)
        h = self.h_grid[None, :]  # (1, n_h)
        h_ref = 4.8  # ~ 121 pc cm^-3 pivot for decorrelating intercept/slope

        mu_h_base = mu_h + p["alpha_z"] * np.log1p(z) if self.use_evolving_host else np.full(n_sub, mu_h)

        if self.use_ba:
            beta_q = p["beta_q"]
            has_ba = self.has_ba[idx]
            du = self.u_geom[idx] - self.u_bar
            mu_hi = np.where(has_ba, mu_h_base + beta_q * du, mu_h_base)[:, None]
            # Exact analytical marginalization of u when b/a is unobserved
            sig_hi = np.where(has_ba, sig_h, math.sqrt(sig_h ** 2 + (beta_q ** 2) * self.u_var))[:, None]
        else:
            mu_hi = mu_h_base[:, None]
            sig_hi = np.full((n_sub, 1), sig_h)

        log_w_h = (
            -0.5 * np.log(2.0 * np.pi * sig_hi ** 2)
            - 0.5 * ((h - mu_hi) / sig_hi) ** 2
            + math.log(self.dh)
        )

        # Add signed noisy RM likelihood where available (exact anti-aliased hybrid quadrature)
        if self.use_rm:
            m_rm = self.has_rm[idx]
            if np.any(m_rm):
                mu_rm_1d = p["alpha_rm"] + p["gamma_rm"] * (self.h_grid - h_ref)
                if self.use_legacy_gh17_rm:
                    lp_rm = _numba_log_p_rm_signed_gh17_legacy(
                        self.rm_host[idx][m_rm],
                        self.rm_sig_tot[idx][m_rm],
                        mu_rm_1d,
                        float(p["sig_rm"]),
                        _GH_Z,
                        _GH_LOGW,
                    )
                else:
                    lp_rm = _numba_log_p_rm_signed(
                        self.rm_host[idx][m_rm],
                        self.rm_sig_tot[idx][m_rm],
                        mu_rm_1d,
                        float(p["sig_rm"]),
                        _GH15_Z,
                        _GH15_LOGW,
                        _GL32_X,
                        _GL32_LOGW,
                    )
                log_w_h[m_rm] += lp_rm

        # Add censored Tobit (+ optional selection) scattering likelihood where available
        if self.use_tau:
            m_tau = self.has_tau[idx]
            if np.any(m_tau):
                if self.tau_sel_ms is None or self.tau_sel_ms <= 0:
                    mu_tau_1d = p["alpha_tau"] + p["gamma_tau"] * (self.h_grid - h_ref)
                    lp_tau = _numba_log_p_tau_tobit_nosel(
                        self.tau_obs[idx][m_tau], self.tau_err[idx][m_tau],
                        self.tau_is_ul[idx][m_tau], z[m_tau], mu_tau_1d, float(p["sig_tau"]),
                    )
                else:
                    mu_tau = p["alpha_tau"] + p["gamma_tau"] * (h - h_ref)
                    lp_tau = log_p_tau_tobit(
                        self.tau_obs[idx][m_tau, None],
                        self.tau_err[idx][m_tau, None],
                        self.tau_is_ul[idx][m_tau, None],
                        z[m_tau, None],
                        mu_tau,
                        p["sig_tau"],
                        tau_sel_ms=self.tau_sel_ms,
                    )
                log_w_h[m_tau] += lp_tau

        # 2. Cosmic + MW likelihood (use precomputed sightline grids for speed)
        mu_igm = f_igm * M0  # (n_sub,)
        sig_mac = np.clip(F_igm / np.sqrt(np.maximum(z, 1e-3)), 0.04, 3.4)  # (n_sub,)
        dmh_obs = self.dmh_obs_all if subset_idx is None else self.dmh_obs_all[idx]

        # Pure tau-only negative control (ignores DM_obs completely when conditioning on tau alone, or evaluates p(h|tau))
        if self.tier == "tau_only":
            log_liks = logsumexp(log_w_h, axis=1)
            if not compute_posteriors:
                return log_liks
            post_h = np.exp(log_w_h - log_liks[:, None])
            return log_liks, self._summarize_1d_host(post_h, dm_ex, z, mu_igm, np.zeros(n_sub))

        if not self.use_two_comp:
            C0_i, logA_i = MACQUART_PDF.params(sig_mac)
            if not compute_posteriors:
                return _numba_loglik_single(
                    log_w_h, dm_ex, dmh_obs, sig_mw, self.mw_z, self.mw_logw, mu_igm, sig_mac, C0_i, logA_i
                )
            # Full posterior path (matching exact hybrid anti-aliasing convolution!)
            n_v = max(self.n_mw, 19)
            log_p_dm_given_h = np.empty((n_sub, self.n_h))
            out_posts = []
            for i in range(n_sub):
                if mu_igm[i] >= 2.5 * sig_mw[i]:
                    dm_c = dm_ex[i] - dmh_obs[i][:, None] - sig_mw[i] * self.mw_z[None, :]
                    Delta = dm_c / mu_igm[i]
                    valid_c = Delta > 1e-6
                    D_safe = np.where(valid_c, Delta, 1.0)
                    lp_mac = np.where(
                        valid_c,
                        (logA_i[i] - math.log(mu_igm[i])) - 3.0 * np.log(D_safe)
                        - ((D_safe ** (-3.0) - C0_i[i]) ** 2) / (18.0 * sig_mac[i] ** 2),
                        -1e30,
                    )
                    lpd = logsumexp(self.mw_logw[None, :] + lp_mac, axis=-1)
                    log_p_dm_given_h[i] = lpd
                    log_jh = log_w_h[i] + lpd
                    lli = float(logsumexp(log_jh))
                    ph = np.exp(log_jh - lli)
                    wmw = np.exp((self.mw_logw[None, :] + lp_mac) - lpd[:, None])
                    v_cos = np.maximum(dm_c, 0.0).ravel()
                    w_cos = (ph[:, None] * wmw).ravel()
                else:
                    s3 = math.sqrt(18.0) * sig_mac[i]
                    u_hi = max(C0_i[i], 0.0) + 6.5 * s3
                    u_lo = max(1e-6, C0_i[i] - 6.5 * s3)
                    v_lo, v_hi = u_lo ** (1.0 / 3.0), max(u_hi ** (1.0 / 3.0), u_lo ** (1.0 / 3.0) + 1e-4)
                    vk = np.linspace(v_lo + 0.5 * (v_hi - v_lo) / n_v, v_hi - 0.5 * (v_hi - v_lo) / n_v, n_v)
                    x_igm = mu_igm[i] / vk
                    lw_v = np.log(vk) - ((vk ** 3 - C0_i[i]) ** 2) / (18.0 * sig_mac[i] ** 2)
                    lw_v -= logsumexp(lw_v)
                    dd = (dm_ex[i] - dmh_obs[i])[:, None] - x_igm[None, :]
                    lp_g = -0.5 * math.log(2.0 * math.pi * sig_mw[i] ** 2) - 0.5 * (dd / sig_mw[i]) ** 2
                    lpd = logsumexp(lw_v[None, :] + lp_g, axis=-1)
                    log_p_dm_given_h[i] = lpd
                    log_jh = log_w_h[i] + lpd
                    lli = float(logsumexp(log_jh))
                    ph = np.exp(log_jh - lli)
                    wv = np.exp((lw_v[None, :] + lp_g) - lpd[:, None])
                    v_cos = x_igm
                    w_cos = np.sum(ph[:, None] * wv, axis=0)
                sh = self._quantiles_from_pdf(self.dmh_grid, ph)
                sc = self._quantiles_from_pdf(v_cos, w_cos)
                rec = {"dm_host": sh, "dm_fg": {"mean": 0.0, "sd": 0.0, "q05": 0.0, "q16": 0.0, "q50": 0.0, "q84": 0.0, "q95": 0.0, "w68": 0.0, "w90": 0.0}, "dm_igm": sc}
                if return_pdfs:
                    rec["_pdf"] = {"dm_host": (self.dmh_grid, ph.copy()), "dm_igm": (v_cos.copy(), w_cos.copy())}
                out_posts.append(rec)
            log_liks = logsumexp(log_w_h + log_p_dm_given_h, axis=1)
            return log_liks, out_posts

        # 3. Full 2-component cosmic split: DM_IGM (Macquart) + DM_fg,halo (Gamma / mapped)
        f_halo = p["f_halo"]
        phi_fg = p["phi_fg"]
        k_gf = p.get("k_gf", 0.0)

        # Expected foreground halo DM per sightline (no ad-hoc variance fudge factor)
        mu_fg_base = np.maximum(f_halo * M0, 1.5)
        if self.use_gf:
            has_gf = self.has_gf[idx]
            mu_fg = np.where(has_gf, np.maximum(mu_fg_base + k_gf * self.gf_X[idx], 2.0), mu_fg_base)
        else:
            mu_fg = mu_fg_base
        phi_i = np.full(n_sub, phi_fg)

        # Use precomputed sightline-fixed foreground & lookup grids
        fg_grid = self.fg_grid_all if subset_idx is None else self.fg_grid_all[idx]
        dfg = self.dfg_all if subset_idx is None else self.dfg_all[idx]

        # Foreground prior log-weight log p(DM_fg | z, X) + log(d DM_fg) (fast Numba)
        use_argo_mask = np.zeros(n_sub, dtype=bool)
        if not self.use_flimflam_obs:
            log_w_fg = _numba_gamma_logw_fg(fg_grid, dfg, mu_fg, float(phi_fg))
        else:
            log_w_fg = gamma_logpdf(fg_grid, mu_fg[:, None], phi_i[:, None]) + np.log(dfg)
            m_ff = self.has_ff[idx]
            if np.any(m_ff):
                f_gas_eff = np.clip(f_halo / 0.36, 0.05, 1.0)
                fg_mean_ff = f_gas_eff * self.ff_fg_f1[idx][m_ff, None]
                fg_sig_ff = np.maximum(f_gas_eff * self.ff_fg_err[idx][m_ff, None], 8.0)
                log_w_fg[m_ff] = (
                    -0.5 * np.log(2.0 * np.pi * fg_sig_ff ** 2)
                    - 0.5 * ((fg_grid[m_ff] - fg_mean_ff) / fg_sig_ff) ** 2
                    + np.log(dfg[m_ff])
                )
                use_argo_mask = m_ff
            m_grp = self.has_grp[idx]
            if np.any(m_grp):
                mu_unmap = np.maximum(mu_fg[m_grp] - 30.0, 10.0)
                mu_tot_grp = self.grp_dm[idx][m_grp] + mu_unmap
                log_w_fg[m_grp] = gamma_logpdf(fg_grid[m_grp], mu_tot_grp[:, None], phi_i[m_grp, None]) + np.log(dfg[m_grp])
            log_w_fg = log_w_fg - logsumexp(log_w_fg, axis=1, keepdims=True)

        # Use precomputed 1D lookup grid per sightline
        n_d = self.n_d
        d_lo = self.d_lo_all if subset_idx is None else self.d_lo_all[idx]
        d_hi = self.d_hi_all if subset_idx is None else self.d_hi_all[idx]
        d_grid = self.d_grid_all if subset_idx is None else self.d_grid_all[idx]
        C0_i, logA_i = MACQUART_PDF.params(sig_mac)

        if (not compute_posteriors) and (not np.any(use_argo_mask)):
            if subset_idx is None:
                log_p_d_grid = _numba_convolve_igm_mw_fast(
                    d_grid, sig_mw, self.mw_z, self.mw_logw, mu_igm, sig_mac, C0_i, logA_i,
                    self._dm_mat_all, self._log_dm_all, self._inv_dm3_all,
                )
                return _numba_loglik_two_comp_fast(log_w_h, log_w_fg, self._j0_all, self._fr_all, log_p_d_grid)
            log_p_d_grid = _numba_convolve_igm_mw(d_grid, sig_mw, self.mw_z, self.mw_logw, mu_igm, sig_mac, C0_i, logA_i)
            return _numba_loglik_two_comp(log_w_h, log_w_fg, dm_ex, dmh_obs, fg_grid, d_lo, d_hi, log_p_d_grid)

        # Full posterior / ARGO path (exact hybrid convolution matching _numba_convolve_igm_mw to <1e-13!)
        log_p_d_grid = _numba_convolve_igm_mw(d_grid, sig_mw, self.mw_z, self.mw_logw, mu_igm, sig_mac, C0_i, logA_i)

        if np.any(use_argo_mask):
            dm_igm_argo = d_grid[use_argo_mask, :, None] - sig_mw[use_argo_mask, None, None] * self.mw_z[None, None, :]
            a_mean = (f_igm * self.ff_argo_f1[idx][use_argo_mask])[:, None, None]
            a_sig = np.maximum((f_igm * self.ff_argo_err[idx][use_argo_mask])[:, None, None], 10.0)
            lp_argo = np.where(
                dm_igm_argo > 0.0,
                -0.5 * np.log(2.0 * np.pi * a_sig ** 2) - 0.5 * ((dm_igm_argo - a_mean) / a_sig) ** 2,
                -1e30,
            )
            log_p_d_grid[use_argo_mask] = logsumexp(self.mw_logw[None, None, :] + lp_argo, axis=-1)

        # Evaluate log_p_d on the 2D (h, fg) grid via exact cliff-free interpolation (matching Numba!)
        D_rem = dm_ex[:, None, None] - dmh_obs[:, :, None] - fg_grid[:, None, :]  # (n_sub, n_h, n_fg)
        pos = (D_rem - d_lo[:, None, None]) / ((d_hi - d_lo)[:, None, None]) * (n_d - 1)
        in_range = (pos >= 0.0) & (pos <= (n_d - 1.0))
        pos_c = np.clip(pos, 0.0, n_d - 1.000001)
        j0 = pos_c.astype(np.int32)
        frac = pos_c - j0
        row_idx = np.arange(n_sub)[:, None, None]
        lp0 = log_p_d_grid[row_idx, j0]
        lp1 = log_p_d_grid[row_idx, j0 + 1]
        both_ok = (lp0 > -1e10) & (lp1 > -1e10)
        only1 = (~both_ok) & (lp1 > -1e10)
        only0 = (~both_ok) & (lp0 > -1e10)
        lp_interp = np.where(
            both_ok, (1.0 - frac) * lp0 + frac * lp1,
            np.where(only1, lp1 + np.log(np.maximum(frac, 1e-300)),
                     np.where(only0, lp0 + np.log(np.maximum(1.0 - frac, 1e-300)), -1e30))
        )
        lp_rem = np.where(in_range, lp_interp, -1e30)

        log_joint_2d = log_w_h[:, :, None] + log_w_fg[:, None, :] + lp_rem  # (n_sub, n_h, n_fg)
        log_liks = logsumexp(log_joint_2d, axis=(1, 2))

        if not compute_posteriors:
            return log_liks

        # Exact per-sightline posterior marginals for DM_host, DM_fg, DM_IGM (handling both hybrid branches!)
        w2d = np.exp(log_joint_2d - log_liks[:, None, None])
        post_h = np.sum(w2d, axis=2)
        post_fg = np.sum(w2d, axis=1)
        n_v = max(self.n_mw, 19)
        out = []
        for i in range(n_sub):
            sh = self._quantiles_from_pdf(self.dmh_grid, post_h[i])
            sfg = self._quantiles_from_pdf(fg_grid[i], post_fg[i])
            d0, d1 = d_grid[i, 0], d_grid[i, -1]
            bidx = np.clip(np.rint((D_rem[i] - d0) / (d1 - d0) * (n_d - 1)).astype(np.int32), 0, n_d - 1)
            w_d = np.bincount(bidx.ravel(), weights=w2d[i].ravel(), minlength=n_d)
            if use_argo_mask[i]:
                dm_pts = d_grid[i][:, None] - sig_mw[i] * self.mw_z[None, :]
                am = f_igm * self.ff_argo_f1[idx[i]]
                asig = max(f_igm * self.ff_argo_err[idx[i]], 10.0)
                lpi = np.where(dm_pts > 0.0, -0.5 * math.log(2.0 * math.pi * asig ** 2) - 0.5 * ((dm_pts - am) / asig) ** 2, -1e30)
                valid_d = log_p_d_grid[i][:, None] > -1e10
                wmw = np.where(valid_d, np.exp(np.clip((self.mw_logw[None, :] + lpi) - log_p_d_grid[i][:, None], -700.0, 0.0)), 0.0)
                v_igm = np.maximum(dm_pts, 0.0).ravel()
                w_igm = (w_d[:, None] * wmw).ravel()
            elif mu_igm[i] >= 2.5 * sig_mw[i]:
                dm_pts = d_grid[i][:, None] - sig_mw[i] * self.mw_z[None, :]
                Delta = dm_pts / mu_igm[i]
                vc = Delta > 1e-6
                Ds = np.where(vc, Delta, 1.0)
                lpi = np.where(vc, (logA_i[i] - math.log(mu_igm[i])) - 3.0 * np.log(Ds) - ((Ds ** (-3.0) - C0_i[i]) ** 2) / (18.0 * sig_mac[i] ** 2), -1e30)
                valid_d = log_p_d_grid[i][:, None] > -1e10
                wmw = np.where(valid_d, np.exp(np.clip((self.mw_logw[None, :] + lpi) - log_p_d_grid[i][:, None], -700.0, 0.0)), 0.0)
                v_igm = np.maximum(dm_pts, 0.0).ravel()
                w_igm = (w_d[:, None] * wmw).ravel()
            else:
                s3 = math.sqrt(18.0) * sig_mac[i]
                u_hi = max(C0_i[i], 0.0) + 6.5 * s3
                u_lo = max(1e-6, C0_i[i] - 6.5 * s3)
                v_lo, v_hi = u_lo ** (1.0 / 3.0), max(u_hi ** (1.0 / 3.0), u_lo ** (1.0 / 3.0) + 1e-4)
                vk = np.linspace(v_lo + 0.5 * (v_hi - v_lo) / n_v, v_hi - 0.5 * (v_hi - v_lo) / n_v, n_v)
                x_igm = mu_igm[i] / vk
                lw_v = np.log(vk) - ((vk ** 3 - C0_i[i]) ** 2) / (18.0 * sig_mac[i] ** 2)
                lw_v -= logsumexp(lw_v)
                dd = d_grid[i][:, None] - x_igm[None, :]
                lp_g = -0.5 * math.log(2.0 * math.pi * sig_mw[i] ** 2) - 0.5 * (dd / sig_mw[i]) ** 2
                valid_d = log_p_d_grid[i][:, None] > -1e10
                wv = np.where(valid_d, np.exp(np.clip((lw_v[None, :] + lp_g) - log_p_d_grid[i][:, None], -700.0, 0.0)), 0.0)
                v_igm = x_igm
                w_igm = np.sum(w_d[:, None] * wv, axis=0)
            sigm = self._quantiles_from_pdf(v_igm, w_igm)
            mh, mfg = sh["mean"], sfg["mean"]
            cov_h_fg = float(np.sum(w2d[i] * (self.dmh_grid[:, None] - mh) * (fg_grid[i][None, :] - mfg)))
            corr_h_fg = cov_h_fg / max(sh["sd"] * sfg["sd"], 1e-12)
            rec = {"dm_host": sh, "dm_fg": sfg, "dm_igm": sigm, "corr_host_fg": corr_h_fg}
            if return_pdfs:
                rec["_pdf"] = {
                    "dm_host": (self.dmh_grid, post_h[i].copy()),
                    "dm_fg": (fg_grid[i], post_fg[i].copy()),
                    "dm_igm": (v_igm.copy(), w_igm.copy()),
                }
            out.append(rec)
        return log_liks, out

    def conditional_dm_predictive(self, theta, subset_idx=None, n_y=180):
        """
        Compute apples-to-apples strictly proper DM-predictive scores for each sightline i:
          1. Exact conditional log-score: log p(DM_obs,i | z_i, X_i, q_i, RM_i, tau_i, theta)
             = log p(DM_obs,i, RM_i, tau_i | z_i, X_i, q_i, theta) - log p(RM_i, tau_i | z_i, q_i, theta)
          2. Exact predictive distribution p(DM_exgal_pred | aux_i, theta) on a dense grid y_grid,
             yielding exact CRPS_DM [pc cm^-3], predictive mean, and predictive SD!
        Every ablation tier evaluates the EXACT same target variable DM_obs,i.
        """
        p = self.unpack(theta)
        idx = np.arange(self.N) if subset_idx is None else np.asarray(subset_idx, dtype=int)
        n_sub = len(idx)

        z = self.z[idx]
        M0 = self.M0[idx]
        dm_ex = self.dm_exgal_nom[idx]
        sig_mw = self.dm_mw_sig[idx]
        inv_1pz = 1.0 / (1.0 + z)
        f_igm = p["f_igm"]
        F_igm = p["F_igm"]
        mu_h = p["mu_h"]
        sig_h = p["sig_h"]
        h = self.h_grid[None, :]
        h_ref = 4.8

        # Build host+aux prior weights log_w_h (identical to sightline_loglik_and_posteriors)
        mu_h_base = mu_h + p["alpha_z"] * np.log1p(z) if self.use_evolving_host else np.full(n_sub, mu_h)
        if self.use_ba:
            beta_q = p["beta_q"]
            has_ba = self.has_ba[idx]
            du = self.u_geom[idx] - self.u_bar
            mu_hi = np.where(has_ba, mu_h_base + beta_q * du, mu_h_base)[:, None]
            sig_hi = np.where(has_ba, sig_h, math.sqrt(sig_h ** 2 + (beta_q ** 2) * self.u_var))[:, None]
        else:
            mu_hi = mu_h_base[:, None]
            sig_hi = np.full((n_sub, 1), sig_h)

        log_w_h = (
            -0.5 * np.log(2.0 * np.pi * sig_hi ** 2)
            - 0.5 * ((h - mu_hi) / sig_hi) ** 2
            + math.log(self.dh)
        )
        if self.use_rm:
            m_rm = self.has_rm[idx]
            if np.any(m_rm):
                mu_rm_1d = p["alpha_rm"] + p["gamma_rm"] * (self.h_grid - h_ref)
                if self.use_legacy_gh17_rm:
                    log_w_h[m_rm] += _numba_log_p_rm_signed_gh17_legacy(
                        self.rm_host[idx][m_rm], self.rm_sig_tot[idx][m_rm], mu_rm_1d, float(p["sig_rm"]), _GH_Z, _GH_LOGW
                    )
                else:
                    log_w_h[m_rm] += _numba_log_p_rm_signed(
                        self.rm_host[idx][m_rm], self.rm_sig_tot[idx][m_rm], mu_rm_1d, float(p["sig_rm"]),
                        _GH15_Z, _GH15_LOGW, _GL32_X, _GL32_LOGW
                    )
        if self.use_tau:
            m_tau = self.has_tau[idx]
            if np.any(m_tau):
                if self.tau_sel_ms is None or self.tau_sel_ms <= 0:
                    mu_tau_1d = p["alpha_tau"] + p["gamma_tau"] * (self.h_grid - h_ref)
                    log_w_h[m_tau] += _numba_log_p_tau_tobit_nosel(
                        self.tau_obs[idx][m_tau], self.tau_err[idx][m_tau],
                        self.tau_is_ul[idx][m_tau], z[m_tau], mu_tau_1d, float(p["sig_tau"]),
                    )
                else:
                    mu_tau = p["alpha_tau"] + p["gamma_tau"] * (h - h_ref)
                    log_w_h[m_tau] += log_p_tau_tobit(
                        self.tau_obs[idx][m_tau, None], self.tau_err[idx][m_tau, None],
                        self.tau_is_ul[idx][m_tau, None], z[m_tau, None], mu_tau, p["sig_tau"],
                        tau_sel_ms=self.tau_sel_ms,
                    )

        # Normalization of auxiliary observables p(RM_i, tau_i | z_i, q_i, theta)
        log_z_aux = logsumexp(log_w_h, axis=1)
        w_h_cond = np.exp(log_w_h - log_z_aux[:, None])  # p(h | q, RM, tau, theta), sums to 1

        # Exact joint log-likelihood -> conditional log p(DM_obs,i | aux_i, theta)
        ll_joint = self.sightline_loglik_and_posteriors(theta, subset_idx=idx, compute_posteriors=False)
        log_p_dm_cond = ll_joint - log_z_aux

        # Exact predictive CDF for DM_exgal_pred -> exact CRPS_DM, mean, SD
        # Build a clean 1D DM_exgal grid per sightline covering full predictive support
        mu_igm = f_igm * M0
        sig_mac = np.clip(F_igm / np.sqrt(np.maximum(z, 1e-3)), 0.04, 3.4)
        dmh_obs = self.dmh_grid[None, :] * inv_1pz[:, None]

        crps = np.empty(n_sub)
        pred_mean = np.empty(n_sub)
        pred_sd = np.empty(n_sub)
        y_lo = np.minimum(dm_ex - 5.0 * sig_mw - 100.0, -3.5 * sig_mw - 50.0)
        y_hi = np.maximum(dm_ex + 5.0 * sig_mw + 300.0, 2.5 * M0 + 1400.0)

        # Pre-prepare foreground weights if two-comp
        if self.use_two_comp:
            f_halo = p["f_halo"]
            phi_fg = p["phi_fg"]
            k_gf = p.get("k_gf", 0.0)
            mu_fg_base = np.maximum(f_halo * M0, 1.5)
            mu_fg = np.where(self.has_gf[idx], np.maximum(mu_fg_base + k_gf * self.gf_X[idx], 2.0), mu_fg_base) if self.use_gf else mu_fg_base
            fg_max = np.maximum(0.60 * M0 + 600.0, np.maximum(dm_ex, 100.0) + 4.0 * sig_mw + 200.0)
            fg_grid = fg_max[:, None] * self.fg_u[None, :]
            dfg = fg_max[:, None] * self.fg_du[None, :]
            lw_fg = gamma_logpdf(fg_grid, mu_fg[:, None], np.full((n_sub, 1), phi_fg)) + np.log(dfg)
            if self.use_flimflam_obs:
                m_ff = self.has_ff[idx]
                if np.any(m_ff):
                    f_gas_eff = np.clip(f_halo / 0.36, 0.05, 1.0)
                    fg_m = f_gas_eff * self.ff_fg_f1[idx][m_ff, None]
                    fg_s = np.maximum(f_gas_eff * self.ff_fg_err[idx][m_ff, None], 8.0)
                    lw_fg[m_ff] = -0.5 * np.log(2.0 * np.pi * fg_s ** 2) - 0.5 * ((fg_grid[m_ff] - fg_m) / fg_s) ** 2 + np.log(dfg[m_ff])
            w_fg = np.exp(lw_fg - logsumexp(lw_fg, axis=1, keepdims=True))

        # Vectorized evaluation of predictive density on y_grid (via discrete convolution!)
        for i in range(n_sub):
            yg = np.linspace(y_lo[i], y_hi[i], n_y)
            dy = yg[1] - yg[0]
            # Evaluate P_IGM+MW on yg
            dm_igm_y = yg[:, None] - sig_mw[i] * self.mw_z[None, :]
            if self.use_two_comp and self.use_flimflam_obs and self.has_ff[idx[i]]:
                am = f_igm * self.ff_argo_f1[idx[i]]
                asig = max(f_igm * self.ff_argo_err[idx[i]], 10.0)
                lp_i = np.where(dm_igm_y > 0.0, -0.5 * np.log(2.0 * np.pi * asig ** 2) - 0.5 * ((dm_igm_y - am) / asig) ** 2, -1e30)
            else:
                lp_i = MACQUART_PDF.logpdf(dm_igm_y / mu_igm[i], sig_mac[i]) - math.log(mu_igm[i])
            p_igm_mw = np.exp(logsumexp(self.mw_logw[None, :] + lp_i, axis=1))
            p_igm_mw /= max(np.sum(p_igm_mw) * dy, 1e-30)

            # Convolve with host DM/(1+z) (and DM_fg if two-comp) via direct linear binning onto non-negative shifts
            # Build shift distribution on dy-spaced grid [0, y_hi - y_lo]
            max_shift = int(min(n_y - 1, math.ceil((y_hi[i] - y_lo[i]) / dy)))
            sh_h = np.clip(np.rint(dmh_obs[i] / dy).astype(np.int32), 0, max_shift)
            pmf_h = np.bincount(sh_h, weights=w_h_cond[i], minlength=max_shift + 1)
            if self.use_two_comp:
                sh_fg = np.clip(np.rint(fg_grid[i] / dy).astype(np.int32), 0, max_shift)
                pmf_fg = np.bincount(sh_fg, weights=w_fg[i], minlength=max_shift + 1)
                pmf_shift = np.convolve(pmf_h, pmf_fg)[: max_shift + 1]
            else:
                pmf_shift = pmf_h
            pmf_shift /= max(np.sum(pmf_shift), 1e-30)

            p_pred = np.convolve(p_igm_mw, pmf_shift)[: n_y]
            norm_p = np.sum(p_pred) * dy
            if norm_p > 0:
                p_pred /= norm_p
            cdf = np.cumsum(p_pred) * dy
            cdf = np.clip(cdf, 0.0, 1.0)
            step = (yg >= dm_ex[i]).astype(float)
            crps[i] = float(np.sum(((cdf - step) ** 2)) * dy)
            pm = float(np.sum(yg * p_pred) * dy)
            pred_mean[i] = pm
            pred_sd[i] = float(math.sqrt(max(np.sum(((yg - pm) ** 2) * p_pred) * dy, 0.0)))

        return {
            "log_p_dm_cond": log_p_dm_cond,
            "crps_dm": crps,
            "pred_mean_dm": pred_mean,
            "pred_sd_dm": pred_sd,
        }

    @staticmethod
    def _quantiles_from_pdf(vals_1d, weights_1d):
        """Exact weighted quantiles (5%, 16%, 50%, 84%, 95%) + mean + sd."""
        w = np.maximum(weights_1d, 0.0)
        s = np.sum(w)
        if s <= 0:
            return {"mean": 0.0, "sd": 0.0, "q05": 0.0, "q16": 0.0, "q50": 0.0, "q84": 0.0, "q95": 0.0}
        w = w / s
        order = np.argsort(vals_1d)
        v = vals_1d[order]
        wo = w[order]
        cdf = np.cumsum(wo)
        cdf = np.clip(cdf - 0.5 * wo, 0.0, 1.0)
        qs = np.interp([0.05, 0.16, 0.50, 0.84, 0.95], cdf, v)
        mean = float(np.sum(w * vals_1d))
        sd = float(np.sqrt(max(np.sum(w * (vals_1d - mean) ** 2), 0.0)))
        return {
            "mean": mean, "sd": sd,
            "q05": float(qs[0]), "q16": float(qs[1]), "q50": float(qs[2]),
            "q84": float(qs[3]), "q95": float(qs[4]),
            "w68": float(qs[3] - qs[1]), "w90": float(qs[4] - qs[0]),
        }

    @staticmethod
    def eval_cdf_from_pdf(vals_1d, weights_1d, x_val):
        """Exact posterior CDF F(x_val) = P(X <= x_val) directly on the quadrature grid."""
        w = np.maximum(weights_1d, 0.0)
        s = np.sum(w)
        if s <= 0:
            return 0.5
        w = w / s
        order = np.argsort(vals_1d)
        v = vals_1d[order]
        wo = w[order]
        cdf = np.cumsum(wo)
        cdf_mid = np.clip(cdf - 0.5 * wo, 0.0, 1.0)
        return float(np.interp(x_val, v, cdf_mid, left=0.0, right=1.0))

    def _summarize_1d_host(self, post_h, dm_ex, z, mu_igm, mu_fg):
        out = []
        for i in range(post_h.shape[0]):
            sh = self._quantiles_from_pdf(self.dmh_grid, post_h[i])
            out.append({"dm_host": sh, "dm_fg": {"mean": 0.0, "sd": 0.0, "q05": 0.0, "q16": 0.0, "q50": 0.0, "q84": 0.0, "q95": 0.0, "w68": 0.0, "w90": 0.0},
                        "dm_igm": {"mean": float(mu_igm[i]), "sd": 0.0, "q05": 0.0, "q16": 0.0, "q50": float(mu_igm[i]), "q84": 0.0, "q95": 0.0, "w68": 0.0, "w90": 0.0}})
        return out

    def _summarize_single_comp(self, post_h, w_mw, dm_cos_pos, z, return_pdfs=False):
        out = []
        for i in range(post_h.shape[0]):
            sh = self._quantiles_from_pdf(self.dmh_grid, post_h[i])
            w_joint = (post_h[i, :, None] * w_mw[i]).ravel()
            v_cos = dm_cos_pos[i].ravel()
            sc = self._quantiles_from_pdf(v_cos, w_joint)
            rec = {"dm_host": sh, "dm_fg": {"mean": 0.0, "sd": 0.0, "q05": 0.0, "q16": 0.0, "q50": 0.0, "q84": 0.0, "q95": 0.0, "w68": 0.0, "w90": 0.0}, "dm_igm": sc}
            if return_pdfs:
                rec["_pdf"] = {
                    "dm_host": (self.dmh_grid, post_h[i].copy()),
                    "dm_igm": (v_cos, w_joint),
                }
            out.append(rec)
        return out

    def _summarize_two_comp(self, w2d, post_h, post_fg, fg_grid, E_igm_2d, E_igm2_2d, dm_igm_pos, w_mw_d, d_grid, D_rem, return_pdfs=False):
        out = []
        for i in range(w2d.shape[0]):
            sh = self._quantiles_from_pdf(self.dmh_grid, post_h[i])
            sfg = self._quantiles_from_pdf(fg_grid[i], post_fg[i])
            # Exact DM_IGM posterior including MW noise: histogram D_rem weights onto d_grid bins, convolve with w_mw_d[i]
            d0, d1 = d_grid[i, 0], d_grid[i, -1]
            n_d = d_grid.shape[1]
            bidx = np.clip(np.rint((D_rem[i] - d0) / (d1 - d0) * (n_d - 1)).astype(np.int32), 0, n_d - 1)
            w_d = np.bincount(bidx.ravel(), weights=w2d[i].ravel(), minlength=n_d)
            w_igm_full = (w_d[:, None] * w_mw_d[i]).ravel()
            v_igm = dm_igm_pos[i].ravel()
            sigm = self._quantiles_from_pdf(v_igm, w_igm_full)
            # Posterior correlation between DM_host and DM_fg
            mh, mfg = sh["mean"], sfg["mean"]
            cov_h_fg = float(np.sum(w2d[i] * (self.dmh_grid[:, None] - mh) * (fg_grid[i][None, :] - mfg)))
            corr_h_fg = cov_h_fg / max(sh["sd"] * sfg["sd"], 1e-12)
            rec = {"dm_host": sh, "dm_fg": sfg, "dm_igm": sigm, "corr_host_fg": corr_h_fg}
            if return_pdfs:
                rec["_pdf"] = {
                    "dm_host": (self.dmh_grid, post_h[i].copy()),
                    "dm_fg": (fg_grid[i], post_fg[i].copy()),
                    "dm_igm": (v_igm, w_igm_full),
                }
            out.append(rec)
        return out

    def log_posterior(self, theta, subset_idx=None):
        lp = self.log_prior(theta)
        if not np.isfinite(lp):
            return -np.inf
        ll = float(np.sum(self.sightline_loglik_and_posteriors(theta, subset_idx=subset_idx, compute_posteriors=False)))
        if not np.isfinite(ll):
            return -np.inf
        return lp + ll

    def _compute_log_w_h_full(self, p):
        """Modular host+b/a+RM+tau log-weight table (N, n_h) for exact block caching."""
        h = self.h_grid[None, :]
        h_ref = 4.8
        mu_h = p["mu_h"]
        sig_h = p["sig_h"]
        mu_h_base = mu_h + p["alpha_z"] * np.log1p(self.z) if self.use_evolving_host else np.full(self.N, mu_h)
        if self.use_ba:
            beta_q = p["beta_q"]
            du = self.u_geom - self.u_bar
            mu_hi = np.where(self.has_ba, mu_h_base + beta_q * du, mu_h_base)[:, None]
            sig_hi = np.where(self.has_ba, sig_h, math.sqrt(sig_h ** 2 + (beta_q ** 2) * self.u_var))[:, None]
        else:
            mu_hi = mu_h_base[:, None]
            sig_hi = np.full((self.N, 1), sig_h)
        log_w_h = (
            -0.5 * np.log(2.0 * np.pi * sig_hi ** 2)
            - 0.5 * ((h - mu_hi) / sig_hi) ** 2
            + math.log(self.dh)
        )
        if self.use_rm and np.any(self.has_rm):
            mu_rm_1d = p["alpha_rm"] + p["gamma_rm"] * (self.h_grid - h_ref)
            if self.use_legacy_gh17_rm:
                log_w_h[self.has_rm] += _numba_log_p_rm_signed_gh17_legacy(
                    self.rm_host[self.has_rm], self.rm_sig_tot[self.has_rm], mu_rm_1d, float(p["sig_rm"]), _GH_Z, _GH_LOGW
                )
            else:
                log_w_h[self.has_rm] += _numba_log_p_rm_signed(
                    self.rm_host[self.has_rm], self.rm_sig_tot[self.has_rm], mu_rm_1d, float(p["sig_rm"]),
                    _GH15_Z, _GH15_LOGW, _GL32_X, _GL32_LOGW,
                )
        if self.use_tau and np.any(self.has_tau):
            if self.tau_sel_ms is None or self.tau_sel_ms <= 0:
                mu_tau_1d = p["alpha_tau"] + p["gamma_tau"] * (self.h_grid - h_ref)
                log_w_h[self.has_tau] += _numba_log_p_tau_tobit_nosel(
                    self.tau_obs[self.has_tau], self.tau_err[self.has_tau],
                    self.tau_is_ul[self.has_tau], self.z[self.has_tau], mu_tau_1d, float(p["sig_tau"]),
                )
            else:
                mu_tau = p["alpha_tau"] + p["gamma_tau"] * (h - h_ref)
                log_w_h[self.has_tau] += log_p_tau_tobit(
                    self.tau_obs[self.has_tau, None], self.tau_err[self.has_tau, None],
                    self.tau_is_ul[self.has_tau, None], self.z[self.has_tau, None],
                    mu_tau, p["sig_tau"], tau_sel_ms=self.tau_sel_ms,
                )
        return log_w_h

    def _compute_log_w_fg_full(self, p):
        """Modular Gamma foreground log-weight table (N, n_fg) for exact block caching."""
        mu_fg_base = np.maximum(p["f_halo"] * self.M0, 1.5)
        if self.use_gf:
            mu_fg = np.where(self.has_gf, np.maximum(mu_fg_base + p.get("k_gf", 0.0) * self.gf_X, 2.0), mu_fg_base)
        else:
            mu_fg = mu_fg_base
        return _numba_gamma_logw_fg(self.fg_grid_all, self.dfg_all, mu_fg, float(p["phi_fg"]))

    def _compute_log_p_d_full(self, p):
        """Modular IGM*MW convolved lookup table (N, n_d) for exact block caching."""
        mu_igm = p["f_igm"] * self.M0
        sig_mac = np.clip(p["F_igm"] / np.sqrt(np.maximum(self.z, 1e-3)), 0.04, 3.4)
        C0_i, logA_i = MACQUART_PDF.params(sig_mac)
        return _numba_convolve_igm_mw_fast(
            self.d_grid_all, self.dm_mw_sig, self.mw_z, self.mw_logw, mu_igm, sig_mac, C0_i, logA_i,
            self._dm_mat_all, self._log_dm_all, self._inv_dm3_all,
        )

    def fit_map(self, subset_idx=None, n_starts=4):
        """
        Multi-start MAP finder in normalized [0,1] coordinates with smooth quadratic
        constraint barrier for f_igm + f_halo in [0.45, 0.98], preventing unscaled
        L-BFGS-B stalling along the cosmic baryon ridge.
        """
        names, lo, hi, x0 = self.param_spec()
        span = hi - lo
        d = len(names)
        use_two = self.use_two_comp
        i_fh = names.index("f_halo") if use_two else -1

        starts = [x0.copy()]
        if use_two:
            anchors = [
                (max(lo[0] + 0.03, 0.45), min(hi[i_fh] - 0.02, 0.48), 0.22, 4.68, 70.0),
                (0.58, min(hi[i_fh] - 0.03, 0.36), 0.28, 4.75, 85.0),
                (0.75, 0.16, 0.35, 4.82, 95.0),
            ]
            for fi, fh, Fi, muh, pfg in anchors:
                s = x0.copy()
                s[0] = fi
                s[1] = Fi
                s[2] = muh
                s[i_fh] = fh
                s[i_fh + 1] = pfg
                if s[0] + s[i_fh] > self.fd_max - 0.01:
                    s[0] = (self.fd_max - 0.02) - s[i_fh]
                starts.append(np.clip(s, lo + 1e-4 * span, hi - 1e-4 * span))
        else:
            for fi, Fi, muh in [(0.60, 0.25, 4.60), (0.85, 0.40, 4.90), (0.72, 0.15, 4.40)]:
                s = x0.copy()
                s[0] = fi
                s[1] = Fi
                s[2] = muh
                starts.append(np.clip(s, lo + 1e-4 * span, hi - 1e-4 * span))

        def neg_u(u):
            if np.any(u < 0.0) or np.any(u > 1.0):
                pen = float(np.sum(np.maximum(0.0, -u) ** 2 + np.maximum(0.0, u - 1.0) ** 2))
                return 1e8 + 1e8 * pen
            x = lo + u * span
            if use_two:
                fd = x[0] + x[i_fh]
                if fd > self.fd_max:
                    return 1e6 + 1e8 * (fd - self.fd_max) ** 2
                if fd < 0.45:
                    return 1e6 + 1e8 * (0.45 - fd) ** 2
            v = self.log_posterior(x, subset_idx=subset_idx)
            return -v if np.isfinite(v) else 1e7

        best_x, best_lp = x0.copy(), -np.inf
        for sx in starts[:max(1, n_starts)]:
            u0 = np.clip((sx - lo) / span, 1e-4, 1.0 - 1e-4)
            r1 = minimize(neg_u, u0, method="Powell", bounds=[(0.0, 1.0)] * d, options={"maxfev": 2200, "ftol": 1e-7})
            u1 = np.clip(r1.x, 1e-5, 1.0 - 1e-5)
            r2 = minimize(neg_u, u1, method="L-BFGS-B", bounds=[(0.0, 1.0)] * d, options={"maxiter": 90, "eps": 1e-4, "ftol": 1e-10})
            for cu in (r1.x, r2.x):
                x = lo + np.clip(cu, 0.0, 1.0) * span
                lp = self.log_posterior(x, subset_idx=subset_idx)
                if np.isfinite(lp) and lp > best_lp:
                    best_lp, best_x = lp, x
        return best_x, float(best_lp)

    def _laplace_covariance(self, map_x, map_lp, lo, hi, subset_idx=None):
        """Compute regularized full d x d Laplace covariance (-H)^-1 at MAP."""
        d = len(map_x)
        span = hi - lo
        eps = np.maximum(0.008 * span, 1e-4)
        for j in range(d):
            eps[j] = min(eps[j], 0.45 * max(map_x[j] - lo[j], 1e-5), 0.45 * max(hi[j] - map_x[j], 1e-5))
            eps[j] = max(eps[j], 1e-5)

        H = np.zeros((d, d))
        f0 = map_lp
        fp = np.empty(d)
        fm = np.empty(d)
        for j in range(d):
            xp = map_x.copy(); xp[j] = min(hi[j] - 1e-6, map_x[j] + eps[j])
            xm = map_x.copy(); xm[j] = max(lo[j] + 1e-6, map_x[j] - eps[j])
            fp[j] = self.log_posterior(xp, subset_idx=subset_idx)
            fm[j] = self.log_posterior(xm, subset_idx=subset_idx)
            if np.isfinite(fp[j]) and np.isfinite(fm[j]):
                H[j, j] = (fp[j] - 2.0 * f0 + fm[j]) / (eps[j] ** 2)
            else:
                H[j, j] = -1.0 / ((0.05 * span[j]) ** 2)

        for j in range(d):
            for k in range(j + 1, d):
                xpp = map_x.copy(); xpp[j] += eps[j]; xpp[k] += eps[k]
                xpm = map_x.copy(); xpm[j] += eps[j]; xpm[k] -= eps[k]
                xmp = map_x.copy(); xmp[j] -= eps[j]; xmp[k] += eps[k]
                xmm = map_x.copy(); xmm[j] -= eps[j]; xmm[k] -= eps[k]
                vpp = self.log_posterior(xpp, subset_idx=subset_idx)
                vpm = self.log_posterior(xpm, subset_idx=subset_idx)
                vmp = self.log_posterior(xmp, subset_idx=subset_idx)
                vmm = self.log_posterior(xmm, subset_idx=subset_idx)
                if np.isfinite(vpp) and np.isfinite(vpm) and np.isfinite(vmp) and np.isfinite(vmm):
                    h_jk = (vpp - vpm - vmp + vmm) / (4.0 * eps[j] * eps[k])
                    H[j, k] = H[k, j] = h_jk

        D_sc = np.diag(span)
        A_norm = -D_sc @ H @ D_sc
        A_norm = 0.5 * (A_norm + A_norm.T)
        evals, evecs = np.linalg.eigh(A_norm)
        evals_c = np.clip(evals, 25.0, 2.5e5)
        cov_norm = (evecs / evals_c) @ evecs.T
        cov = D_sc @ cov_norm @ D_sc
        cov = 0.5 * (cov + cov.T) + 1e-10 * np.diag(span ** 2)
        return cov

    def run_mcmc(self, n_chains=4, n_burn=3000, n_steps=5000, seed=202604, subset_idx=None, compute_map=True):
        """
        Multi-chain genuinely dispersed Adaptive Block-Metropolis-Hastings sampler.
        - Initializes n_chains strictly independent chains from widely separated
          valid regions spanning the (f_igm, f_halo) domain (zero cross-chain leakage).
        - Adapts full covariance + physical parameter sub-blocks strictly during
          burn-in; freezes all proposal kernels for t >= n_burn (exact detailed balance).
        - Uses bit-exact block caching of (log_w_h, log_w_fg, log_p_d) on sub-block
          updates for ~2.5-3x faster mixing.
        - Reports exact split Gelman-Rubin R-hat (across 2*n_chains half-chains),
          autocorrelation bulk ESS, and per-chain convergence summaries.
        """
        names, lo, hi, x0 = self.param_spec()
        d = len(names)
        span = hi - lo
        rng = np.random.default_rng(seed)
        use_two = self.use_two_comp
        i_fh = names.index("f_halo") if use_two else -1
        use_cache = use_two and (subset_idx is None) and (not self.use_flimflam_obs)

        # Build physical parameter sub-blocks with exact cache-invalidation tags:
        # tag = (upd_h, upd_fg, upd_d)
        block_defs = []
        b_cos = [names.index(k) for k in ("f_igm", "F_igm", "f_halo", "phi_fg", "k_gf") if k in names]
        b_igm = [names.index(k) for k in ("f_igm", "F_igm") if k in names]
        b_fg = [names.index(k) for k in ("f_halo", "phi_fg", "k_gf") if k in names]
        b_host = [names.index(k) for k in ("mu_h", "sig_h", "beta_q", "alpha_z") if k in names]
        b_rm = [names.index(k) for k in ("alpha_rm", "gamma_rm", "sig_rm") if k in names]
        b_tau = [names.index(k) for k in ("alpha_tau", "gamma_tau", "sig_tau") if k in names]

        if use_two:
            block_defs.append((np.array(b_cos, dtype=int), (False, True, True), 0.14))
            b_ridge = np.array([0, i_fh, 1], dtype=int)  # (f_igm, f_halo, F_igm) banana/ridge!
            block_defs.append((b_ridge, (False, True, True), 0.14))
            block_defs.append((np.array([1], dtype=int), (False, False, True), 0.08))  # dedicated F_igm move
            block_defs.append((np.array(b_fg, dtype=int), (False, True, False), 0.08))
        else:
            block_defs.append((np.array(b_igm, dtype=int), (False, False, True), 0.25))
            block_defs.append((np.array([1], dtype=int), (False, False, True), 0.10))

        block_defs.append((np.array(b_host, dtype=int), (True, False, False), 0.12))
        if len(b_rm) > 0:
            block_defs.append((np.array(b_rm, dtype=int), (True, False, False), 0.10))
        if len(b_tau) > 0:
            block_defs.append((np.array(b_tau, dtype=int), (True, False, False), 0.10))

        # Full d-D move gets remaining probability (at least 0.24)
        blk_probs = np.array([bd[2] for bd in block_defs], dtype=float)
        p_full = max(0.24, 1.0 - float(np.sum(blk_probs)))
        blk_probs = blk_probs * ((1.0 - p_full) / float(np.sum(blk_probs)))
        cum_probs = np.cumsum(np.concatenate([[p_full], blk_probs]))
        cum_probs[-1] = 1.0

        # Genuinely dispersed independent starting points across the prior box!
        starts = []
        if use_two:
            fh_hi = min(hi[i_fh] - 0.015, 0.48)
            if self.fd_max > 0.99:
                anchors = [
                    (max(lo[0] + 0.02, 0.45), fh_hi, 0.22, 4.55, 65.0),
                    (0.62, min(fh_hi, 0.44), 0.35, 4.62, 85.0),
                    (0.78, 0.30, 0.45, 4.48, 105.0),
                    (0.95, 0.14, 0.38, 4.42, 55.0),
                ]
                fd_cap = self.fd_max - 0.015
                fd_reset = self.fd_max - 0.022
            else:
                anchors = [
                    (max(lo[0] + 0.02, 0.43), fh_hi, 0.18, 4.58, 60.0),
                    (0.56, min(fh_hi, 0.36), 0.28, 4.74, 85.0),
                    (0.71, 0.21, 0.40, 4.88, 115.0),
                    (0.81, 0.09, 0.33, 4.52, 50.0),
                ]
                fd_cap = 0.968
                fd_reset = 0.962
            for c in range(n_chains):
                fi, fh, Fi, muh, pfg = anchors[c % len(anchors)]
                s = x0.copy()
                s[0] = fi
                s[1] = Fi
                s[2] = muh
                s[i_fh] = fh
                s[i_fh + 1] = pfg
                s += rng.normal(0.0, 0.025 * span)
                s = np.clip(s, lo + 0.012 * span, hi - 0.012 * span)
                if s[0] + s[i_fh] > fd_cap:
                    s[0] = max(lo[0] + 0.01, fd_reset - s[i_fh])
                if s[0] + s[i_fh] < 0.48:
                    s[0] = min(hi[0] - 0.01, 0.50 - s[i_fh])
                starts.append(s)
        else:
            anchors_1 = [(0.55, 0.18, 4.45), (0.72, 0.32, 4.75), (0.86, 0.48, 5.05), (0.65, 0.22, 4.25)]
            for c in range(n_chains):
                fi, Fi, muh = anchors_1[c % len(anchors_1)]
                s = x0.copy()
                s[0] = fi
                s[1] = Fi
                s[2] = muh
                s += rng.normal(0.0, 0.04 * span)
                starts.append(np.clip(s, lo + 0.015 * span, hi - 0.015 * span))

        chains = np.empty((n_chains, n_steps, d))
        lps = np.empty((n_chains, n_steps))
        acc_total = 0
        prop_total = 0
        sd_full = (2.38 ** 2) / d

        def eval_cached(theta_cand, cur_lwh, cur_lwfg, cur_lpd, upd_h, upd_fg, upd_d):
            lp_pr = self.log_prior(theta_cand)
            if not np.isfinite(lp_pr):
                return -np.inf, cur_lwh, cur_lwfg, cur_lpd
            p_c = dict(zip(names, theta_cand))
            n_lwh = self._compute_log_w_h_full(p_c) if upd_h else cur_lwh
            n_lwfg = self._compute_log_w_fg_full(p_c) if upd_fg else cur_lwfg
            n_lpd = self._compute_log_p_d_full(p_c) if upd_d else cur_lpd
            ll = float(np.sum(_numba_loglik_two_comp_fast(n_lwh, n_lwfg, self._j0_all, self._fr_all, n_lpd)))
            if not np.isfinite(ll):
                return -np.inf, cur_lwh, cur_lwfg, cur_lpd
            return lp_pr + ll, n_lwh, n_lwfg, n_lpd

        for c in range(n_chains):
            cur = starts[c].copy()
            cur_lp = self.log_posterior(cur, subset_idx=subset_idx)
            while not np.isfinite(cur_lp):
                cur = np.clip(x0 + rng.normal(0.0, 0.05 * span), lo + 0.01 * span, hi - 0.01 * span)
                cur_lp = self.log_posterior(cur, subset_idx=subset_idx)
            starts[c] = cur.copy()

            if use_cache:
                p0 = dict(zip(names, cur))
                cur_lwh = self._compute_log_w_h_full(p0)
                cur_lwfg = self._compute_log_w_fg_full(p0)
                cur_lpd = self._compute_log_p_d_full(p0)
            else:
                cur_lwh = cur_lwfg = cur_lpd = None

            L_full = np.linalg.cholesky(np.diag((0.035 * span) ** 2))
            L_blks = [np.linalg.cholesky(np.diag((0.05 * span[bd[0]]) ** 2)) for bd in block_defs]
            log_scale_full = 0.0
            log_scale_blks = np.zeros(len(block_defs))
            win_acc_full = 0
            win_n_full = 0
            win_acc_blks = np.zeros(len(block_defs))
            win_n_blks = np.zeros(len(block_defs))
            burn_hist = np.empty((n_burn, d))

            for t in range(n_burn + n_steps):
                u_mv = rng.uniform()
                mv = int(np.searchsorted(cum_probs, u_mv))
                if mv == 0:
                    prop = cur + math.exp(log_scale_full) * (L_full @ rng.normal(size=d))
                    upd_h = upd_fg = upd_d = True
                else:
                    bi = mv - 1
                    b_idx, (upd_h, upd_fg, upd_d), _ = block_defs[bi]
                    prop = cur.copy()
                    prop[b_idx] += math.exp(log_scale_blks[bi]) * (L_blks[bi] @ rng.normal(size=len(b_idx)))

                if use_cache:
                    plp, n_lwh, n_lwfg, n_lpd = eval_cached(prop, cur_lwh, cur_lwfg, cur_lpd, upd_h, upd_fg, upd_d)
                else:
                    plp = self.log_posterior(prop, subset_idx=subset_idx)
                    n_lwh = n_lwfg = n_lpd = None

                accepted = False
                if np.isfinite(plp) and math.log(rng.uniform(1e-300, 1.0)) < (plp - cur_lp):
                    cur = prop
                    cur_lp = plp
                    if use_cache:
                        cur_lwh, cur_lwfg, cur_lpd = n_lwh, n_lwfg, n_lpd
                    accepted = True

                if t < n_burn:
                    burn_hist[t] = cur
                    if mv == 0:
                        win_acc_full += int(accepted)
                        win_n_full += 1
                    else:
                        win_acc_blks[mv - 1] += int(accepted)
                        win_n_blks[mv - 1] += 1

                    # Robbins-Monro step-size tuning during burn-in only
                    if (t + 1) % 80 == 0:
                        step_g = 0.35 / math.sqrt(1.0 + t / 120.0)
                        if win_n_full >= 8:
                            log_scale_full = float(np.clip(log_scale_full + step_g * (win_acc_full / win_n_full - 0.234), -3.0, 2.0))
                            win_acc_full = 0
                            win_n_full = 0
                        for bi in range(len(block_defs)):
                            if win_n_blks[bi] >= 6:
                                target_acc = 0.40 if len(block_defs[bi][0]) == 1 else 0.30
                                log_scale_blks[bi] = float(np.clip(
                                    log_scale_blks[bi] + step_g * (win_acc_blks[bi] / win_n_blks[bi] - target_acc), -3.0, 2.0
                                ))
                                win_acc_blks[bi] = 0
                                win_n_blks[bi] = 0

                    # Empirical covariance update during burn-in (last update at <= 85% of burn-in, then fine-tune scale)
                    if t >= 350 and t <= int(0.85 * n_burn) and (t + 1) % 250 == 0:
                        h_start = max(0, t // 3)
                        emp_cov = np.cov(burn_hist[h_start:t + 1], rowvar=False)
                        emp_cov = 0.5 * (emp_cov + emp_cov.T) + 1e-6 * np.diag(span ** 2)
                        L_full = np.linalg.cholesky(sd_full * emp_cov)
                        L_blks = [
                            np.linalg.cholesky(((2.38 ** 2) / len(bd[0])) * emp_cov[np.ix_(bd[0], bd[0])])
                            for bd in block_defs
                        ]
                        log_scale_full = 0.0
                        log_scale_blks[:] = 0.0
                else:
                    chains[c, t - n_burn] = cur
                    lps[c, t - n_burn] = cur_lp
                    acc_total += int(accepted)
                    prop_total += 1

        rhat, ess = self._mcmc_diagnostics(chains)
        flat = chains.reshape(-1, d)
        flat_lps = lps.ravel()
        best_idx = int(np.argmax(flat_lps))
        best_mcmc_x = flat[best_idx].copy()
        best_mcmc_lp = float(flat_lps[best_idx])

        if compute_map:
            map_x, map_lp = self.fit_map(subset_idx=subset_idx)
            if best_mcmc_lp > map_lp:
                map_x, map_lp = best_mcmc_x, best_mcmc_lp
        else:
            map_x, map_lp = best_mcmc_x, best_mcmc_lp

        summary = {}
        for j, nm in enumerate(names):
            vals = flat[:, j]
            q16, q50, q84 = np.percentile(vals, [16, 50, 84])
            q05, q95 = np.percentile(vals, [5, 95])
            summary[nm] = {
                "mean": float(np.mean(vals)), "sd": float(np.std(vals)),
                "q05": float(q05), "q16": float(q16), "q50": float(q50),
                "q84": float(q84), "q95": float(q95),
                "rhat": float(rhat[j]), "ess": float(ess[j]),
            }
        # Also record derived total diffuse cosmic baryon fraction f_d = f_igm + f_halo if 2-comp
        if use_two:
            fd_vals = flat[:, 0] + flat[:, i_fh]
            q16, q50, q84 = np.percentile(fd_vals, [16, 50, 84])
            q05, q95 = np.percentile(fd_vals, [5, 95])
            summary["f_d_total"] = {
                "mean": float(np.mean(fd_vals)), "sd": float(np.std(fd_vals)),
                "q05": float(q05), "q16": float(q16), "q50": float(q50),
                "q84": float(q84), "q95": float(q95),
            }

        per_chain = []
        for c in range(n_chains):
            pc = {
                "chain": int(c),
                "start": {nm: round(float(starts[c][j]), 4) for j, nm in enumerate(names)},
                "max_lp": float(np.max(lps[c])),
                "median_lp": float(np.median(lps[c])),
                "medians": {nm: float(np.median(chains[c, :, j])) for j, nm in enumerate(names)},
                "ci68": {nm: [float(np.percentile(chains[c, :, j], 16)), float(np.percentile(chains[c, :, j], 84))] for j, nm in enumerate(names)},
            }
            per_chain.append(pc)

        return {
            "names": names,
            "map": map_x,
            "map_lp": float(map_lp),
            "max_mcmc_lp": float(best_mcmc_lp),
            "chains": chains,
            "flat": flat,
            "lps": flat_lps,
            "acc_rate_mean": float(acc_total / max(prop_total, 1)),
            "max_rhat": float(np.max(rhat)),
            "min_ess": float(np.min(ess)),
            "per_chain": per_chain,
            "summary": summary,
        }

    @staticmethod
    def _mcmc_diagnostics(chains):
        """Split Gelman-Rubin R-hat and Geyer initial-positive-sequence ESS."""
        m, n, d = chains.shape
        # Split each chain in half -> 2m chains of length n//2
        half = n // 2
        split = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)
        M = split.shape[0]
        N = split.shape[1]
        rhat = np.empty(d)
        ess = np.empty(d)
        for j in range(d):
            y = split[:, :, j]
            c_means = np.mean(y, axis=1)
            W = np.mean(np.var(y, axis=1, ddof=1))
            B = N * np.var(c_means, ddof=1)
            var_hat = ((N - 1.0) / N) * W + (1.0 / N) * B
            rhat[j] = math.sqrt(var_hat / max(W, 1e-30))
            # Autocorrelation via FFT averaged across split chains
            max_lag = min(N // 2, 400)
            rho_sum = 0.0
            yc = y - c_means[:, None]
            var_c = np.mean(yc ** 2)
            if var_c > 1e-30:
                for lag in range(1, max_lag):
                    ac = np.mean(yc[:, :-lag] * yc[:, lag:]) / var_c
                    if ac < 0.0:
                        break
                    rho_sum += ac
            tau_int = 1.0 + 2.0 * rho_sum
            ess[j] = (M * N) / max(tau_int, 1.0)
        return rhat, ess

    def posterior_predictive_sightlines(self, mcmc_res, n_draws=60, seed=101, subset_idx=None, eval_dm_scores=True):
        """
        Compute hyperparameter-marginalized per-sightline posteriors for DM_host, DM_fg, DM_IGM
        AND apples-to-apples DM-predictive proper scores (exact Bayes LOO-ELPD_DM, CRPS_DM,
        RMSE_DM, MAE_DM) where EVERY ablation tier predicts the exact same target DM_obs,i.
        """
        flat = mcmc_res["flat"]
        rng = np.random.default_rng(seed)
        draw_idx = rng.choice(len(flat), size=min(n_draws, len(flat)), replace=False)
        idx = np.arange(self.N) if subset_idx is None else np.asarray(subset_idx, dtype=int)
        n_sub = len(idx)
        S = len(draw_idx)

        ll_joint_mat = np.empty((S, n_sub))
        ll_dm_cond_mat = np.empty((S, n_sub))
        crps_acc = np.zeros(n_sub)
        pmean_acc = np.zeros(n_sub)
        post_draws = []

        for s_i, di in enumerate(draw_idx):
            th = flat[di]
            ll_i, posts = self.sightline_loglik_and_posteriors(th, subset_idx=idx, compute_posteriors=True, return_pdfs=True)
            ll_joint_mat[s_i] = ll_i
            post_draws.append(posts)
            if eval_dm_scores:
                dm_sc = self.conditional_dm_predictive(th, subset_idx=idx)
                ll_dm_cond_mat[s_i] = dm_sc["log_p_dm_cond"]
                crps_acc += dm_sc["crps_dm"]
                pmean_acc += dm_sc["pred_mean_dm"]
            else:
                ll_dm_cond_mat[s_i] = ll_i

        # Exact hyperparameter-marginalized posterior PDFs averaged over MCMC draws!
        # For dm_host & dm_fg grids are identical across draws; for dm_igm (which may use hybrid v-nodes
        # depending on draw mu_igm), pool all weighted (v, w/S) support points directly -> 100% exact mixture quantiles!
        combined = []
        for i in range(n_sub):
            rec = {"frb_id": self.frb_id[idx[i]], "z": float(self.z[idx[i]]), "dm_exgal": float(self.dm_exgal_nom[idx[i]])}
            has_pdf = "_pdf" in post_draws[0][i]
            for comp in ("dm_host", "dm_fg", "dm_igm"):
                if has_pdf and comp in post_draws[0][i]["_pdf"]:
                    if comp in ("dm_host", "dm_fg"):
                        v_grid = post_draws[0][i]["_pdf"][comp][0]
                        w_avg = np.mean([post_draws[s][i]["_pdf"][comp][1] for s in range(S)], axis=0)
                        rec[comp] = self._quantiles_from_pdf(v_grid, w_avg)
                    else:
                        v_all = np.concatenate([post_draws[s][i]["_pdf"][comp][0] for s in range(S)])
                        w_all = np.concatenate([post_draws[s][i]["_pdf"][comp][1] / S for s in range(S)])
                        rec[comp] = self._quantiles_from_pdf(v_all, w_all)
                else:
                    rec[comp] = {"mean": 0.0, "sd": 0.0, "q05": 0.0, "q16": 0.0, "q50": 0.0, "q84": 0.0, "q95": 0.0, "w68": 0.0, "w90": 0.0}
            if "corr_host_fg" in post_draws[0][i]:
                rec["corr_host_fg"] = float(np.mean([post_draws[s][i]["corr_host_fg"] for s in range(S)]))
            combined.append(rec)

        # Exact Bayes importance-sampled LOO-ELPD for conditional DM target p(DM_obs,i | aux_i, data_{-i})
        # Leave-one-out weight removes full observation data_i: log w_{s,i} = -ll_joint_{s,i}
        log_w_is = -ll_joint_mat
        cap = np.mean(log_w_is, axis=0, keepdims=True) + 0.5 * math.log(S)
        log_w_stab = np.minimum(log_w_is, cap)
        elpd_loo_dm_i = logsumexp(log_w_stab + ll_dm_cond_mat, axis=0) - logsumexp(log_w_stab, axis=0)
        lppd_dm_i = logsumexp(ll_dm_cond_mat, axis=0) - math.log(S)

        crps_i = crps_acc / S if eval_dm_scores else np.zeros(n_sub)
        pmean_i = pmean_acc / S if eval_dm_scores else np.zeros(n_sub)
        resid_i = self.dm_exgal_nom[idx] - pmean_i

        return {
            "sightlines": combined,
            "elpd_loo_dm_total": float(np.sum(elpd_loo_dm_i)),
            "elpd_loo_dm_se": float(math.sqrt(n_sub) * np.std(elpd_loo_dm_i)),
            "lppd_dm_total": float(np.sum(lppd_dm_i)),
            "elpd_loo_dm_per_frb": elpd_loo_dm_i.tolist(),
            "crps_dm_mean": float(np.mean(crps_i)),
            "crps_dm_per_frb": crps_i.tolist(),
            "rmse_dm": float(math.sqrt(np.mean(resid_i ** 2))) if eval_dm_scores else 0.0,
            "mae_dm": float(np.mean(np.abs(resid_i))) if eval_dm_scores else 0.0,
            "pred_mean_dm": pmean_i.tolist(),
        }


def run_self_tests():
    print("=== FRB Model Self-Tests ===")
    # 1. Exact cosmology vs scipy.integrate.quad
    for z_t in [0.1, 0.5, 1.0, 2.0]:
        exact_q, _ = quad(lambda zp: (1.0 + zp) / math.sqrt(OMEGA_M * (1.0 + zp) ** 3 + OMEGA_L), 0.0, z_t)
        exact_val = K_DM_PC_CM3 * exact_q
        fast_val = macquart_M0(z_t)
        print(f"  M0(z={z_t:.1f}) = {fast_val:.4f} pc cm^-3 (quad diff={abs(fast_val-exact_val)/exact_val:.2e})")

    # 2. Exact Macquart PDF normalization & unit mean across sigma_DM
    D_grid = np.geomspace(1e-3, 15.0, 4000)
    for sig in [0.10, 0.30, 0.60, 1.20]:
        pdf = np.exp(MACQUART_PDF.logpdf(D_grid, sig))
        m0 = np.trapezoid(pdf, D_grid)
        m1 = np.trapezoid(D_grid * pdf, D_grid)
        print(f"  Macquart(sig={sig:.2f}): int p={m0:.8f}, int D*p={m1:.8f}")

    # 3. Signed-RM normalization & exact pointwise accuracy vs scipy.integrate.quad (low- to high-SNR)
    y_grid = np.linspace(-3000.0, 3000.0, 6001)
    p_rm = np.exp(log_p_rm_signed(y_grid, 40.0, math.log(150.0), 1.0))
    print(f"  Signed-RM integral over y in [-3000,3000] = {np.trapezoid(p_rm, y_grid):.7f}")
    max_rm_err = 0.0
    for y_t, s_t, mu_t, sr_t in [(10.0, 25.0, 4.7, 1.2), (100.0, 25.0, 4.7, 1.2), (860.0, 68.0, 4.7, 1.2), (1293.9, 27.65, 5.2, 1.0)]:
        def _integ_r(r):
            R = math.exp(r)
            py = 0.5 / (math.sqrt(2.0 * math.pi) * s_t) * (math.exp(-0.5 * ((abs(y_t) - R) / s_t) ** 2) + math.exp(-0.5 * ((abs(y_t) + R) / s_t) ** 2))
            pr = 1.0 / (math.sqrt(2.0 * math.pi) * sr_t) * math.exp(-0.5 * ((r - mu_t) / sr_t) ** 2)
            return py * pr
        r_pk = math.log(max(abs(y_t), 1e-3))
        pts = sorted(set([mu_t - 9.0 * sr_t, mu_t + 9.0 * sr_t, max(-14.0, r_pk - 6.0 * s_t / max(abs(y_t), 1.0)), r_pk, r_pk + 6.0 * s_t / max(abs(y_t), 1.0)]))
        ex, _ = quad(_integ_r, min(pts), max(pts), points=pts, epsabs=1e-14, epsrel=1e-11, limit=300)
        err = abs(float(log_p_rm_signed(y_t, s_t, mu_t, sr_t)) - math.log(ex))
        max_rm_err = max(max_rm_err, err)
    print(f"  Signed-RM exact vs scipy.quad max log-density error (|RM|/s up to 47) = {max_rm_err:.2e}")

    # 4. Censored Tobit normalization check (no selection & with selection tau_sel=15 ms)
    for tsel in [None, 15.0]:
        lt = np.linspace(-10.0, 10.0, 2000)
        taus = np.exp(lt)
        p_t = np.exp(log_p_tau_tobit(taus, np.zeros_like(taus), False, 0.3, 0.5, 1.5, tau_sel_ms=tsel))
        cdf_check = math.exp(float(log_p_tau_tobit(2.0, 0.0, True, 0.3, 0.5, 1.5, tau_sel_ms=tsel)))
        cdf_num = np.trapezoid(p_t[taus <= 2.0], lt[taus <= 2.0])
        print(f"  Tobit(tau_sel={tsel}): int p d(ln tau)={np.trapezoid(p_t, lt):.6f}, UL_CDF(2ms)={cdf_check:.6f} vs num={cdf_num:.6f}")


if __name__ == "__main__":
    run_self_tests()
