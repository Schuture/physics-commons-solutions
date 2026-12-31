"""Converged Bayesian (direct conditional quadrature + full-D importance sampling + slice nested sampling)
and frequentist (profile chi2) analysis for PC-013439.

Revisions addressing review feedback:
  Round 1:
  1. No-CMB growth fit (`DESI_PP_RSD`) treats fluctuation amplitude sigma8(0) as a free, marginalized
     parameter (flat prior sigma8 in [0.4, 1.2], matching Mitra 2026 Eq. 14; also checked against
     [0.5, 1.2] and flat ln(sigma8) / ln(A_s), plus h_fix invariance across h in [0.67, 0.73]).
  2. All Bayesian evidences ln Z and Delta ln Z across all 5 datasets, 5 models, and 15 prior-volume
     sensitivity runs are computed by converged Direct Conditional Quadrature (piecewise Gauss-Legendre
     with exact breakpoint splitting at BAO/RSD discontinuities for abrupt Lambda_sCDM, combined with
     3D Gauss-Hermite over (wb, wc, h) for CMB and exact hrd + analytic erf sigma8 marginalization
     for no-CMB), independently verified by 3-level grid + GH-order convergence tests, full-dimensional
     Student-t Monte Carlo Importance Sampling, and covariance-whitened slice-sampling nested sampling.

  Round 2:
  3. Compressed Planck 2018 CMB likelihood recalibrated and correlated:
     - Calibrates r_*(z_*) via RS_PLANCK18_CAL (analogous to rd_planck_calibrated) so that at the
       Planck 2018 Table 2 fiducial (wb=0.02237, wc=0.1200, H0=67.36) the pipeline reproduces
       100*theta_* = 1.041100 (r_* = 144.429 Mpc vs Planck 2018 144.43 Mpc), removing the earlier
       +0.000337 (+1.09 sigma) bias and matching official Planck 2018 CAMB chains to 0.029 sigma RMS.
     - Replaces the diagonal CMB covariance with the exact published Planck 2018 PR3
       (TT,TE,EE+lowl+lowE+lensing, PLA R3.00 base_plikHM_TTTEEE_lowl_lowE_lensing) 3x3 covariance
       matrix of [100*theta_*, omega_b, omega_c].
     - Audits all compressed-CMB variants (uncalibrated diagonal, recalibrated diagonal, recalibrated
       correlated Planck 2018 PR3 lensing / no-lensing, Plc4D-correlation approximation, and DESI DR2
       Appendix A / Lemos & Lewis 2023 CamSpec PR4 late-time-independent prior).
"""

from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import sys
import time
import numpy as np
from scipy.special import logsumexp, erf, gammaln
from scipy.optimize import minimize
from scipy.interpolate import RegularGridInterpolator

from dark_sector_models import (
    C_KM_S, OMEGA_G, OMEGA_R_REL, OMEGA_R_ALL, MNU_DEFAULT,
    omega_nu_of_z, z_star_hu_sugiyama, rs_integral, rs_star_planck_calibrated,
    RS_PLANCK18_CAL, rd_planck_calibrated,
)
from likelihoods import FastCosmoLikelihoods
from sign_switch_models import (
    omega_d_profile, eval_E2, solve_growth_ss, fast_growth_ss,
    fast_growth_ss_batch, eh98_sigma8_transfer_ratio_batch, compute_s8_fs8,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

# Reference Planck 2018 LCDM growth normalization (used in CMB+RSD runs and fixed-A_s diagnostic)
_GR = solve_growth_ss(0.02237, 0.1200, 0.6736, model='lcdm', z_eval=(0.0, 0.38, 0.51, 0.698, 1.48))
D0_REF = _GR['D0']
S8_REF = compute_s8_fs8(_GR, 0.02237, 0.1200, 0.6736, D0_ref=D0_REF)['S8']

# Precompute GL quadrature nodes for CMB distance integral
_XL, _WL = np.polynomial.legendre.leggauss(48)
_TL, _WTL = 0.5 * (_XL + 1.0), 0.5 * _WL
_XH, _WH = np.polynomial.legendre.leggauss(64)
_TH, _WTH = 0.5 * (_XH + 1.0), 0.5 * _WH

# Vectorized sound-horizon quadrature grid (exact match to rs_integral n_grid=600)
_RS_T = np.linspace(0.0, 1.0, 600)

# Exact BAO/RSD discontinuity redshifts in z > 1 for abrupt Lambda_sCDM
ABRUPT_DISCONT_Z = (1.321, 1.480, 1.484, 2.330)

# Prior boxes (unchanged from original submission, plus free sigma8 in [0.4, 1.2] for no-CMB RSD)
BOUNDS_CMB = np.array([[0.0210, 0.0238], [0.105, 0.135], [0.60, 0.82]], dtype=float)
LO_CMB, HI_CMB = BOUNDS_CMB[:, 0], BOUNDS_CMB[:, 1]
V_CMB = float(np.prod(HI_CMB - LO_CMB))
OM_BOUNDS = (0.20, 0.45)
HRD_BOUNDS = (9000.0, 11200.0)
SIGMA8_BOUNDS = (0.4, 1.2)


def make_gl_grid(breaks, ns):
    """Piecewise Gauss-Legendre nodes and prior-normalized weights on [breaks[0], breaks[-1]]."""
    xs, ws = [], []
    span = float(breaks[-1] - breaks[0])
    for a, b, n in zip(breaks[:-1], breaks[1:], ns):
        tx, tw = np.polynomial.legendre.leggauss(int(n))
        xs.append(0.5 * (b - a) * tx + 0.5 * (a + b))
        ws.append(0.5 * (b - a) * tw / span)
    return np.concatenate(xs), np.concatenate(ws)


def quantiles_centered(vals, weights):
    """Weighted 16/50/84% quantiles using centered CDF to avoid right-endpoint bin shift."""
    w = np.asarray(weights, dtype=float)
    w = w / np.sum(w)
    cdf = np.cumsum(w) - 0.5 * w
    return [float(q) for q in np.interp([0.15865, 0.5, 0.84135], cdf, vals)]


def quantiles_gaussian_mixture(means, stds, weights, grid_lo=None, grid_hi=None, n_grid=600):
    """Exact 16/50/84% quantiles of a 1D Gaussian mixture sum_i w_i N(means_i, stds_i^2)."""
    w = np.asarray(weights, dtype=float).ravel()
    w = w / np.sum(w)
    mu = np.asarray(means, dtype=float).ravel()
    sd = np.maximum(np.asarray(stds, dtype=float).ravel(), 1e-9)
    mask = w > 1e-12
    w, mu, sd = w[mask], mu[mask], sd[mask]
    if grid_lo is None:
        grid_lo = float(np.min(mu - 5.0 * sd))
    if grid_hi is None:
        grid_hi = float(np.max(mu + 5.0 * sd))
    xg = np.linspace(grid_lo, grid_hi, n_grid)
    cdf = np.sum(w[:, None] * 0.5 * (1.0 + erf((xg[None, :] - mu[:, None]) / (np.sqrt(2.0) * sd[:, None]))), axis=0)
    return [float(q) for q in np.interp([0.15865, 0.5, 0.84135], cdf, xg)]


def _interp_weights(z_target, z_grid):
    idx = np.clip(np.searchsorted(z_grid, z_target) - 1, 0, len(z_grid) - 2)
    t = (z_target - z_grid[idx]) / (z_grid[idx + 1] - z_grid[idx])
    return idx, t


def _rs_integral_batch(wb, wm_no_nu, z_end, calibrate_planck18=True):
    a_end = 1.0 / (1.0 + z_end)
    ag = 1e-10 + (a_end - 1e-10)[:, None] * _RS_T[None, :]
    Rb = (3.0 * wb[:, None]) / (4.0 * OMEGA_G) * ag
    cs = 1.0 / np.sqrt(3.0 * (1.0 + Rb))
    denom = np.sqrt(OMEGA_R_ALL + wm_no_nu[:, None] * ag)
    rs = (C_KM_S / 100.0) * np.trapezoid(cs / denom, ag, axis=1)
    return rs * RS_PLANCK18_CAL if calibrate_planck18 else rs


# Precompute 1D GL grid for exact hrd marginalization in [9000, 11200]
_HRD_GRID, _HRD_W = make_gl_grid([9000.0, 9600.0, 10600.0, 11200.0], [16, 48, 16])
_LOG_HRD_W = np.log(_HRD_W)
_INV_HRD = 1.0 / _HRD_GRID


class SignSwitchLikelihood:
    def __init__(self, lk_u, lk_mb, z_grid_low=None, calibrate_rs=True, cmb_mode='Plc4D_P18'):
        self.lk_u = lk_u
        self.lk_mb = lk_mb
        self.calibrate_rs = bool(calibrate_rs)
        self.cmb_mode = cmb_mode
        if z_grid_low is None:
            self.z_low = np.unique(np.concatenate([
                np.linspace(0.0, 0.1, 45),
                np.linspace(0.1, 0.5, 45),
                np.linspace(0.5, lk_u.z_low_max, 80),
            ]))
        else:
            self.z_low = z_grid_low
        self.a_low = 1.0 / (1.0 + self.z_low)
        self.dz_low = np.diff(self.z_low)
        self.min_chi2_sn = np.inf
        self._ib_default, self._tb_default = _interp_weights(lk_u.bao_z, self.z_low)
        self._is_u_default, self._ts_u_default = _interp_weights(lk_u.sn_zHD, self.z_low)
        self._is_mb_default, self._ts_mb_default = _interp_weights(lk_mb.sn_zHD, self.z_low)

    def _cmb_obs_inv(self, cmb_mode=None):
        mode = self.cmb_mode if cmb_mode is None else cmb_mode
        if mode == 'Plc4D_P18':
            return self.lk_u.p18_obs, self.lk_u.p18_inv
        elif mode == 'Plc4D_P18_chain':
            return self.lk_u.p18_chain_obs, self.lk_u.p18_inv
        elif mode == 'Plc4D_P18_diag':
            return self.lk_u.p18_obs, self.lk_u.p18_diag_inv
        elif mode == 'Plc4D_P18_plc4corr':
            return self.lk_u.p18_obs, self.lk_u.p18_plc4corr_inv
        elif mode == 'Plc4D_P18_nolens':
            return self.lk_u.p18_nolens_obs, self.lk_u.p18_nolens_inv
        elif mode == 'DESI_PR4':
            return self.lk_u.desi_pr4_obs, self.lk_u.desi_pr4_inv
        elif mode == 'Plc4D':
            return self.lk_u.plc4_obs, self.lk_u.plc4_inv
        else:
            raise ValueError(f"Unknown cmb_mode: {mode}")

    def eval_cmb_quantities(self, wb, wc, h, model='lcdm', z_dag=2.5, width=5.0, calibrate_rs=None):
        """Return (100*theta_*, r_star [Mpc], chi_star [Mpc], z_star, r_d [Mpc]) at (wb, wc, h)."""
        cal = self.calibrate_rs if calibrate_rs is None else bool(calibrate_rs)
        DH0 = C_KM_S / (100.0 * h)
        z_star = float(z_star_hu_sugiyama(wb, wb + wc, calibrate_planck18=True))
        z_cut = min(max(z_dag + 0.5, 4.0), z_star)
        if model == 'abrupt' and z_dag < z_star:
            z1 = z_dag * _TL
            z2 = z_dag + (z_cut - z_dag) * _TL
            _, _, _, _, E2_1 = eval_E2(1.0 / (1.0 + z1), wb, wc, h, model=model, z_dag=z_dag, width=width)
            _, _, _, _, E2_2 = eval_E2(1.0 / (1.0 + z2), wb, wc, h, model=model, z_dag=z_dag, width=width)
            I_low = z_dag * float(np.sum(_WTL / np.sqrt(E2_1))) + (z_cut - z_dag) * float(np.sum(_WTL / np.sqrt(E2_2)))
        else:
            z1 = z_cut * _TL
            _, _, _, _, E2_1 = eval_E2(1.0 / (1.0 + z1), wb, wc, h, model=model, z_dag=z_dag, width=width)
            I_low = z_cut * float(np.sum(_WTL / np.sqrt(E2_1)))
        a_min, a_cut = 1.0 / (1.0 + z_star), 1.0 / (1.0 + z_cut)
        x_lo, x_hi = math.log(a_min), math.log(a_cut)
        a_hi = np.exp(x_lo + (x_hi - x_lo) * _TH)
        _, _, _, _, E2_hi = eval_E2(a_hi, wb, wc, h, model=model, z_dag=z_dag, width=width)
        I_star = I_low + (x_hi - x_lo) * float(np.sum(_WTH / (a_hi * np.sqrt(E2_hi))))
        chi_s_mpc = DH0 * I_star
        rs_s = float(rs_star_planck_calibrated(wb, wb + wc, z_star, n_grid=600) if cal else rs_integral(wb, wb + wc, z_star, n_grid=600))
        th100 = 100.0 * rs_s / chi_s_mpc
        rd = float(rd_planck_calibrated(wb, wb + wc))
        return th100, rs_s, chi_s_mpc, z_star, rd

    def chi2_bg_and_cmb(self, wb, wc, h, model='lcdm', z_dag=2.5, width=5.0,
                        use_cmb=True, use_shoes=False, cmb_mode=None,
                        hrd_override=None, max_tot=None):
        """Return (chi2_cmb, chi2_bao, chi2_sn) for sign-switching model."""
        if wb < 0.015 or wb > 0.032 or wc < 0.03 or wc > 0.30 or h < 0.50 or h > 0.90:
            return 1e10, 1e10, 1e10
        Ob0 = wb / h ** 2; Oc0 = wc / h ** 2; Onu0 = (MNU_DEFAULT / 93.14) / h ** 2
        Or0 = OMEGA_R_REL / h ** 2
        if 1.0 - Ob0 - Oc0 - Onu0 - Or0 <= 0.05:
            return 1e10, 1e10, 1e10

        if model == 'abrupt' and z_dag < self.z_low[-1]:
            z_g = np.unique(np.concatenate([self.z_low, [z_dag - 1e-6, z_dag + 1e-6]]))
            a_g = 1.0 / (1.0 + z_g)
            dz_g = np.diff(z_g)
        else:
            z_g, a_g, dz_g = self.z_low, self.a_low, self.dz_low
        _, _, _, _, E2_low = eval_E2(a_g, wb, wc, h, model=model, z_dag=z_dag, width=width)
        if np.any(E2_low <= 1e-6) or not np.all(np.isfinite(E2_low)):
            return 1e10, 1e10, 1e10
        E_low = np.sqrt(E2_low)
        invE = 1.0 / E_low
        chi_low = np.concatenate([[0.0], np.cumsum(0.5 * (invE[:-1] + invE[1:]) * dz_g)])

        # BAO
        DH0 = C_KM_S / (100.0 * h)
        rd = (hrd_override / (100.0 * h)) if (hrd_override is not None) else rd_planck_calibrated(wb, wb + wc)
        chi_b = np.interp(self.lk_u.bao_z, z_g, chi_low)
        E_b = np.interp(self.lk_u.bao_z, z_g, E_low)
        DM_b, DH_b = DH0 * chi_b, DH0 / E_b
        bp = np.empty(len(self.lk_u.bao_z))
        for i, q in enumerate(self.lk_u.bao_type):
            if q == 'DM_over_rs': bp[i] = DM_b[i] / rd
            elif q == 'DH_over_rs': bp[i] = DH_b[i] / rd
            else: bp[i] = (self.lk_u.bao_z[i] * DM_b[i] ** 2 * DH_b[i]) ** (1.0 / 3.0) / rd
        rb = bp - self.lk_u.bao_obs
        c_bao = float(rb @ self.lk_u.bao_inv @ rb)

        c_cmb = 0.0
        if use_cmb:
            z_star = z_star_hu_sugiyama(wb, wb + wc, calibrate_planck18=True)
            z_cut = min(max(z_dag + 0.5, 4.0), z_star)
            if model == 'abrupt' and z_dag < z_star:
                z1 = z_dag * _TL
                z2 = z_dag + (z_cut - z_dag) * _TL
                _, _, _, _, E2_1 = eval_E2(1.0 / (1.0 + z1), wb, wc, h, model=model, z_dag=z_dag, width=width)
                _, _, _, _, E2_2 = eval_E2(1.0 / (1.0 + z2), wb, wc, h, model=model, z_dag=z_dag, width=width)
                if np.any(E2_1 <= 1e-6) or np.any(E2_2 <= 1e-6):
                    return 1e10, 1e10, 1e10
                I_low = z_dag * float(np.sum(_WTL / np.sqrt(E2_1))) + (z_cut - z_dag) * float(np.sum(_WTL / np.sqrt(E2_2)))
            else:
                z1 = z_cut * _TL
                _, _, _, _, E2_1 = eval_E2(1.0 / (1.0 + z1), wb, wc, h, model=model, z_dag=z_dag, width=width)
                if np.any(E2_1 <= 1e-6):
                    return 1e10, 1e10, 1e10
                I_low = z_cut * float(np.sum(_WTL / np.sqrt(E2_1)))
            a_min, a_cut = 1.0 / (1.0 + z_star), 1.0 / (1.0 + z_cut)
            x_lo, x_hi = np.log(a_min), np.log(a_cut)
            a_hi = np.exp(x_lo + (x_hi - x_lo) * _TH)
            _, _, _, _, E2_hi = eval_E2(a_hi, wb, wc, h, model=model, z_dag=z_dag, width=width)
            if np.any(E2_hi <= 1e-6):
                return 1e10, 1e10, 1e10
            I_star = I_low + (x_hi - x_lo) * float(np.sum(_WTH / (a_hi * np.sqrt(E2_hi))))

            chi_s_mpc = DH0 * I_star
            rs_s = (rs_star_planck_calibrated(wb, wb + wc, z_star, n_grid=600)
                    if self.calibrate_rs else rs_integral(wb, wb + wc, z_star, n_grid=600))
            th100 = 100.0 * rs_s / chi_s_mpc
            wm = wb + wc + MNU_DEFAULT / 93.14
            R_sh = (np.sqrt(wm) / h) * I_star
            l_A = np.pi * chi_s_mpc / rs_s
            mode = self.cmb_mode if cmb_mode is None else cmb_mode
            if mode == 'PlcShift3D':
                rp = np.array([R_sh, l_A, wb]) - self.lk_u.shift_obs
                c_cmb = float(rp @ self.lk_u.shift_inv @ rp)
            else:
                obs_c, inv_c = self._cmb_obs_inv(mode)
                rp = np.array([th100, wb, wc]) - obs_c
                c_cmb = float(rp @ inv_c @ rp)

        if max_tot is not None and (c_cmb + c_bao) > (max_tot - 1300.0):
            return c_cmb, c_bao, 1e10

        lk_s = self.lk_mb if use_shoes else self.lk_u
        chi_s = np.interp(lk_s.sn_zHD, z_g, chi_low)
        mu = 5.0 * np.log10((1.0 + lk_s.sn_zHEL) * DH0 * chi_s) + 25.0
        rsn = (lk_s.sn_mb - mu - lk_s.MB_mean) if use_shoes else (lk_s.sn_mb - mu)
        c_sn = float(rsn @ (lk_s.sn_M @ rsn))
        if c_sn < self.min_chi2_sn:
            self.min_chi2_sn = c_sn
        return c_cmb, c_bao, c_sn

    def chi2_rsd(self, wb, wc, h, model='lcdm', z_dag=2.5, width=5.0,
                 use_fd=False, k_hmpc=0.1, fast=True, sigma8_override=None):
        """Evaluate SDSS DR16 f*sigma8 chi2 (at fixed Planck A_s unless sigma8_override is provided)."""
        try:
            if not use_fd and fast:
                g = fast_growth_ss(wb, wc, h, model=model, z_dag=z_dag, width=width,
                                   z_eval=(0.0, 0.38, 0.51, 0.698, 1.48))
            else:
                g = solve_growth_ss(wb, wc, h, model=model, z_dag=z_dag, width=width,
                                    use_fd=use_fd, k_hmpc=k_hmpc,
                                    z_eval=(0.0, 0.38, 0.51, 0.698, 1.48),
                                    rtol=1e-6, atol=1e-8)
            if sigma8_override is not None:
                sig8 = float(sigma8_override)
                S8 = sig8 * np.sqrt(g['Om0'] / 0.3)
                fs8 = g['f_z'] * sig8 * (g['D_z'] / g['D0'])
            else:
                sb = compute_s8_fs8(g, wb, wc, h, D0_ref=D0_REF)
                sig8, S8, fs8 = sb['sigma8'], sb['S8'], sb['fs8_z']
            c2 = self.lk_u.chi2_fs8(fs8[1:])
            return c2, sig8, S8
        except Exception:
            return 1e10, np.nan, np.nan

    def chi2_rsd_profile_sigma8(self, Om0, model='lcdm', z_dag=2.5, width=5.0,
                                h_fix=0.70, wb_fix=0.02237, fast=True):
        """Exact analytically profiled (minimum over sigma8) RSD chi2 and sigma8_hat."""
        wc = Om0 * h_fix ** 2 - wb_fix - MNU_DEFAULT / 93.14
        try:
            if fast:
                g = fast_growth_ss(wb_fix, wc, h_fix, model=model, z_dag=z_dag, width=width,
                                   z_eval=(0.0, 0.38, 0.51, 0.698, 1.48))
            else:
                g = solve_growth_ss(wb_fix, wc, h_fix, model=model, z_dag=z_dag, width=width,
                                    z_eval=(0.0, 0.38, 0.51, 0.698, 1.48), rtol=1e-7, atol=1e-9)
            t_z = g['f_z'][1:] * (g['D_z'][1:] / g['D0'])
            Cinv = self.lk_u.fs8_inv
            obs = self.lk_u.fs8_obs
            a = float(t_z @ Cinv @ t_z)
            b = float(t_z @ Cinv @ obs)
            s8_hat = float(np.clip(b / a, SIGMA8_BOUNDS[0], SIGMA8_BOUNDS[1]))
            r = s8_hat * t_z - obs
            c2 = float(r @ Cinv @ r)
            S8_hat = s8_hat * np.sqrt(g['Om0'] / 0.3)
            return c2, s8_hat, S8_hat, a
        except Exception:
            return 1e10, np.nan, np.nan, np.nan

    def batch_chi2_cmb_vec(self, X, model, z_dag, width, use_shoes=False, use_rsd=True,
                           sigma_lna_s=0.0):
        """Vectorized exact total chi2 for N points X=(wb, wc, h) at fixed (model, z_dag, width).

        Matches scalar chi2_bg_and_cmb + chi2_rsd to <1e-9.
        If sigma_lna_s > 0 (optional Planck A_s prior check), marginalizes a fractional sigma8
        amplitude prior N(1, (0.5*sigma_lna_s)^2) exactly via the Woodbury/Sherman-Morrison formula.
        """
        X = np.atleast_2d(np.asarray(X, dtype=float))
        N = X.shape[0]
        wb, wc, h = X[:, 0], X[:, 1], X[:, 2]
        h2 = h * h
        Ob0 = wb / h2; Oc0 = wc / h2; Onu0 = (MNU_DEFAULT / 93.14) / h2; Or0 = OMEGA_R_REL / h2
        Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or0
        valid = (wb >= 0.015) & (wb <= 0.032) & (wc >= 0.03) & (wc <= 0.30) & (h >= 0.50) & (h <= 0.90) & (Ode0 > 0.05)
        out = np.full(N, 1e10)
        if not np.any(valid):
            return out
        iv = np.where(valid)[0]
        wb, wc, h, h2, Ob0, Oc0, Ode0 = wb[iv], wc[iv], h[iv], h2[iv], Ob0[iv], Oc0[iv], Ode0[iv]
        Nv = len(iv)

        lk_s = self.lk_mb if use_shoes else self.lk_u
        if model == 'abrupt' and z_dag < self.z_low[-1]:
            z_g = np.unique(np.concatenate([self.z_low, [z_dag - 1e-6, z_dag + 1e-6]]))
            a_g = 1.0 / (1.0 + z_g)
            dz_g = np.diff(z_g)
            ib, tb = _interp_weights(self.lk_u.bao_z, z_g)
            is_, ts_ = _interp_weights(lk_s.sn_zHD, z_g)
        else:
            z_g, a_g, dz_g = self.z_low, self.a_low, self.dz_low
            ib, tb = self._ib_default, self._tb_default
            is_, ts_ = (self._is_mb_default, self._ts_mb_default) if use_shoes else (self._is_u_default, self._ts_u_default)

        od_unit, _, _ = omega_d_profile(a_g, 1.0, model=model, z_dag=z_dag, width=width)
        orn_num = (OMEGA_R_REL + omega_nu_of_z(z_g, MNU_DEFAULT)) * a_g ** (-4.0)
        a3 = a_g ** (-3.0)
        E2_low = (Ob0 + Oc0)[:, None] * a3[None, :] + Ode0[:, None] * od_unit[None, :] + (1.0 / h2)[:, None] * orn_num[None, :]
        ok = np.all(E2_low > 1e-6, axis=1) & np.all(np.isfinite(E2_low), axis=1)

        E_low = np.sqrt(np.maximum(E2_low, 1e-30))
        invE = 1.0 / E_low
        chi_low = np.zeros_like(E_low)
        chi_low[:, 1:] = np.cumsum(0.5 * (invE[:, :-1] + invE[:, 1:]) * dz_g[None, :], axis=1)

        DH0 = C_KM_S / (100.0 * h)
        # BAO
        chi_b = (1.0 - tb)[None, :] * chi_low[:, ib] + tb[None, :] * chi_low[:, ib + 1]
        E_b = (1.0 - tb)[None, :] * E_low[:, ib] + tb[None, :] * E_low[:, ib + 1]
        rd = rd_planck_calibrated(wb, wb + wc)
        DM_b = DH0[:, None] * chi_b
        DH_b = DH0[:, None] / E_b
        bp = np.empty((Nv, len(self.lk_u.bao_z)))
        for k, q in enumerate(self.lk_u.bao_type):
            if q == 'DM_over_rs': bp[:, k] = DM_b[:, k] / rd
            elif q == 'DH_over_rs': bp[:, k] = DH_b[:, k] / rd
            else: bp[:, k] = (self.lk_u.bao_z[k] * DM_b[:, k] ** 2 * DH_b[:, k]) ** (1.0 / 3.0) / rd
        rb = bp - self.lk_u.bao_obs[None, :]
        c_bao = np.einsum('ij,jk,ik->i', rb, self.lk_u.bao_inv, rb)

        # CMB
        z_star = z_star_hu_sugiyama(wb, wb + wc, calibrate_planck18=True)
        zc = max(z_dag + 0.5, 4.0)
        if model == 'abrupt' and z_dag < 500.0:
            z1 = z_dag * _TL; z2 = z_dag + (zc - z_dag) * _TL
            a1 = 1.0 / (1.0 + z1); a2 = 1.0 / (1.0 + z2)
            od1, _, _ = omega_d_profile(a1, 1.0, model=model, z_dag=z_dag, width=width)
            od2, _, _ = omega_d_profile(a2, 1.0, model=model, z_dag=z_dag, width=width)
            E2_1 = (Ob0 + Oc0)[:, None] * (a1 ** -3)[None, :] + Ode0[:, None] * od1[None, :] + (1.0 / h2)[:, None] * ((OMEGA_R_REL + omega_nu_of_z(z1, MNU_DEFAULT)) * a1 ** -4)[None, :]
            E2_2 = (Ob0 + Oc0)[:, None] * (a2 ** -3)[None, :] + Ode0[:, None] * od2[None, :] + (1.0 / h2)[:, None] * ((OMEGA_R_REL + omega_nu_of_z(z2, MNU_DEFAULT)) * a2 ** -4)[None, :]
            ok &= np.all(E2_1 > 1e-6, axis=1) & np.all(E2_2 > 1e-6, axis=1)
            I_low = z_dag * np.sum(_WTL[None, :] / np.sqrt(np.maximum(E2_1, 1e-30)), axis=1) + \
                    (zc - z_dag) * np.sum(_WTL[None, :] / np.sqrt(np.maximum(E2_2, 1e-30)), axis=1)
        else:
            z1 = zc * _TL; a1 = 1.0 / (1.0 + z1)
            od1, _, _ = omega_d_profile(a1, 1.0, model=model, z_dag=z_dag, width=width)
            E2_1 = (Ob0 + Oc0)[:, None] * (a1 ** -3)[None, :] + Ode0[:, None] * od1[None, :] + (1.0 / h2)[:, None] * ((OMEGA_R_REL + omega_nu_of_z(z1, MNU_DEFAULT)) * a1 ** -4)[None, :]
            ok &= np.all(E2_1 > 1e-6, axis=1)
            I_low = zc * np.sum(_WTL[None, :] / np.sqrt(np.maximum(E2_1, 1e-30)), axis=1)

        x_lo = -np.log1p(z_star)
        x_hi = -math.log1p(zc)
        a_hi = np.exp(x_lo[:, None] + (x_hi - x_lo)[:, None] * _TH[None, :])
        z_hi = 1.0 / a_hi - 1.0
        od_hi, _, _ = omega_d_profile(a_hi.ravel(), 1.0, model=model, z_dag=z_dag, width=width)
        od_hi = od_hi.reshape(a_hi.shape)
        orn_hi = (OMEGA_R_REL + omega_nu_of_z(z_hi, MNU_DEFAULT)) * a_hi ** (-4.0)
        E2_hi = (Ob0 + Oc0)[:, None] * a_hi ** (-3.0) + Ode0[:, None] * od_hi + (1.0 / h2)[:, None] * orn_hi
        ok &= np.all(E2_hi > 1e-6, axis=1)
        I_star = I_low + (x_hi - x_lo) * np.sum(_WTH[None, :] / (a_hi * np.sqrt(np.maximum(E2_hi, 1e-30))), axis=1)

        chi_s_mpc = DH0 * I_star
        rs_s = _rs_integral_batch(wb, wb + wc, z_star, calibrate_planck18=self.calibrate_rs)
        th100 = 100.0 * rs_s / chi_s_mpc
        obs_c, inv_c = self._cmb_obs_inv(self.cmb_mode)
        rp = np.column_stack([th100, wb, wc]) - obs_c[None, :]
        c_cmb = np.einsum('ij,jk,ik->i', rp, inv_c, rp)

        # SN (BLAS-3 DGEMM)
        chi_s = (1.0 - ts_)[None, :] * chi_low[:, is_] + ts_[None, :] * chi_low[:, is_ + 1]
        mu = 5.0 * np.log10((1.0 + lk_s.sn_zHEL)[None, :] * DH0[:, None] * np.maximum(chi_s, 1e-30)) + 25.0
        R_sn = (lk_s.sn_mb[None, :] - mu - lk_s.MB_mean) if use_shoes else (lk_s.sn_mb[None, :] - mu)
        c_sn = np.einsum('ij,ij->i', R_sn @ lk_s.sn_M, R_sn)
        min_c = float(np.min(c_sn[ok])) if np.any(ok) else np.inf
        if min_c < self.min_chi2_sn:
            self.min_chi2_sn = min_c

        # RSD
        c_rsd = np.zeros(Nv)
        if use_rsd:
            gb = fast_growth_ss_batch(wb, wc, h, model=model, z_dag=z_dag, width=width)
            ok &= gb['ok']
            tf_v = eh98_sigma8_transfer_ratio_batch(wb, wc, h)
            sig8_v = 0.8111 * tf_v * (gb['D0'] / D0_REF)
            fs8_v = gb['f_z'][:, 1:] * sig8_v[:, None] * (gb['D_z'][:, 1:] / gb['D0'][:, None])
            rr = fs8_v - self.lk_u.fs8_obs[None, :]
            if sigma_lna_s <= 0.0:
                c_rsd = np.einsum('ij,jk,ik->i', rr, self.lk_u.fs8_inv, rr)
            else:
                # Marginalize fractional amplitude shift delta_a ~ N(0, (0.5*sigma_lna_s)^2):
                # -2 ln int da p(a) exp(-0.5 (r + a*fs8)^T C^-1 (r + a*fs8))
                # = r^T C^-1 r - (r^T C^-1 fs8)^2 / (fs8^T C^-1 fs8 + 1/s_a^2) + ln(1 + s_a^2 * fs8^T C^-1 fs8)
                s_a2 = (0.5 * sigma_lna_s) ** 2
                Cinv = self.lk_u.fs8_inv
                rCr = np.einsum('ij,jk,ik->i', rr, Cinv, rr)
                fCf = np.einsum('ij,jk,ik->i', fs8_v, Cinv, fs8_v)
                rCf = np.einsum('ij,jk,ik->i', rr, Cinv, fs8_v)
                c_rsd = rCr - (rCf ** 2) / (fCf + 1.0 / s_a2) + np.log1p(s_a2 * fCf)

        out[iv] = np.where(ok, c_cmb + c_bao + c_sn + c_rsd, 1e10)
        return out


# ==============================================================================
# Direct Conditional Quadrature Engines (CMB and No-CMB)
# ==============================================================================

_EPS_FD = np.array([3e-5, 2.5e-4, 6e-4])
_OFF_19 = [np.zeros(3)]
for _i in range(3):
    _e = np.zeros(3); _e[_i] = _EPS_FD[_i]
    _OFF_19.extend([_e, -_e])
_PAIRS = [(0, 1), (0, 2), (1, 2)]
for _i, _j in _PAIRS:
    _ei = np.zeros(3); _ei[_i] = _EPS_FD[_i]
    _ej = np.zeros(3); _ej[_j] = _EPS_FD[_j]
    _OFF_19.extend([_ei + _ej, _ei - _ej, -_ei + _ej, -_ei - _ej])
_OFF_19 = np.array(_OFF_19)

_GH_CACHE = {}
def _get_gh3d(n_gh):
    if n_gh not in _GH_CACHE:
        t, w = np.polynomial.hermite.hermgauss(n_gh)
        lw = np.log(w)
        T = np.stack(np.meshgrid(t, t, t, indexing='ij'), axis=-1).reshape(-1, 3)
        LW = (lw[:, None, None] + lw[None, :, None] + lw[None, None, :]).reshape(-1)
        T2 = np.sum(T ** 2, axis=1)
        _GH_CACHE[n_gh] = (T, LW, T2)
    return _GH_CACHE[n_gh]


def cond_evidence_cmb(ss_lk, model, z_dag, width, use_shoes=False, use_rsd=True,
                      n_gh=3, x0=None, f_cutoff=None, sigma_lna_s=0.0):
    """Exact conditional integral over (wb, wc, h) given (model, z_dag, width).

    Returns (logZ_cond, chi2_mode, x_mode, cov_3x3, logZ_laplace).
    Uses warm-started damped Newton + exact 3D Gauss-Hermite quadrature.
    """
    x = np.array([0.02237, 0.1200, 0.688]) if x0 is None else np.array(x0, dtype=float)
    last_vals = None
    for it in range(5):
        vals = ss_lk.batch_chi2_cmb_vec(x[None, :] + _OFF_19, model, z_dag, width,
                                        use_shoes=use_shoes, use_rsd=use_rsd, sigma_lna_s=sigma_lna_s)
        f0 = vals[0]
        g = np.array([(vals[1 + 2 * i] - vals[2 + 2 * i]) / (2.0 * _EPS_FD[i]) for i in range(3)])
        H = np.zeros((3, 3))
        for i in range(3):
            H[i, i] = (vals[1 + 2 * i] - 2.0 * f0 + vals[2 + 2 * i]) / (_EPS_FD[i] ** 2)
        for p_idx, (i, j) in enumerate(_PAIRS):
            b = 7 + 4 * p_idx
            H[i, j] = H[j, i] = (vals[b] - vals[b + 1] - vals[b + 2] + vals[b + 3]) / (4.0 * _EPS_FD[i] * _EPS_FD[j])
        ev, evec = np.linalg.eigh(H)
        step = -(evec @ np.diag(1.0 / np.maximum(ev, 1e-4)) @ evec.T) @ g
        xn = np.clip(x + step, LO_CMB + 1e-6, HI_CMB - 1e-6)
        step_norm = float(np.linalg.norm(step / _EPS_FD))
        if step_norm < 3e-2:
            # One quadratic refinement update at xn; reuse Hessian H if already converged tightly!
            if step_norm < 5e-3:
                x = xn
                last_vals = (f0 + 0.5 * float(g @ step), H)
                break
            x = xn
            last_vals = None
            break
        fn = ss_lk.batch_chi2_cmb_vec(xn[None, :], model, z_dag, width,
                                      use_shoes=use_shoes, use_rsd=use_rsd, sigma_lna_s=sigma_lna_s)[0]
        if fn <= f0 + 1e-7:
            x = xn; f0 = fn
        else:
            for al in (0.5, 0.25, 0.1):
                xt = np.clip(x + al * step, LO_CMB + 1e-6, HI_CMB - 1e-6)
                ft = ss_lk.batch_chi2_cmb_vec(xt[None, :], model, z_dag, width,
                                              use_shoes=use_shoes, use_rsd=use_rsd, sigma_lna_s=sigma_lna_s)[0]
                if ft <= f0 + 1e-7:
                    x = xt; f0 = ft; break

    if last_vals is None:
        vals = ss_lk.batch_chi2_cmb_vec(x[None, :] + _OFF_19, model, z_dag, width,
                                        use_shoes=use_shoes, use_rsd=use_rsd, sigma_lna_s=sigma_lna_s)
        f0 = vals[0]
        H = np.zeros((3, 3))
        for i in range(3):
            H[i, i] = (vals[1 + 2 * i] - 2.0 * f0 + vals[2 + 2 * i]) / (_EPS_FD[i] ** 2)
        for p_idx, (i, j) in enumerate(_PAIRS):
            b = 7 + 4 * p_idx
            H[i, j] = H[j, i] = (vals[b] - vals[b + 1] - vals[b + 2] + vals[b + 3]) / (4.0 * _EPS_FD[i] * _EPS_FD[j])
    else:
        f0, H = last_vals

    # H_neglogL = 0.5 * H_chi2
    ev, evec = np.linalg.eigh(0.5 * H)
    cov = evec @ np.diag(1.0 / np.maximum(ev, 1e-6)) @ evec.T
    L = np.linalg.cholesky(cov)
    _, logdet = np.linalg.slogdet(cov)
    logZ_lap = float(-0.5 * f0 + 1.5 * np.log(2.0 * np.pi) + 0.5 * logdet - np.log(V_CMB))

    if n_gh == 0 or (f_cutoff is not None and f0 > f_cutoff):
        return logZ_lap, float(f0), x, cov, logZ_lap

    T, LW, T2 = _get_gh3d(n_gh)
    X_gh = x[None, :] + np.sqrt(2.0) * (T @ L.T)
    in_box = np.all((X_gh >= LO_CMB) & (X_gh <= HI_CMB), axis=1)
    c2_gh = ss_lk.batch_chi2_cmb_vec(X_gh[in_box], model, z_dag, width,
                                     use_shoes=use_shoes, use_rsd=use_rsd, sigma_lna_s=sigma_lna_s)
    logZ_gh = float(logsumexp(LW[in_box] - 0.5 * c2_gh + T2[in_box])) + 1.5 * np.log(2.0) + 0.5 * logdet - np.log(V_CMB)
    return logZ_gh, float(f0), x, cov, logZ_lap


def _abrupt_z_breaks(z_max, level='fine'):
    """Exact discontinuity-aligned piecewise Gauss-Legendre grid for abrupt Lambda_sCDM."""
    base_b = [1.0, 1.321, 1.480, 1.484, 2.330, 3.2]
    if z_max <= 4.01:
        breaks = base_b + [z_max]
        ns_map = {'coarse': [4, 2, 2, 6, 12, 8],
                  'fine':   [6, 3, 2, 10, 20, 14],
                  'ultra':  [8, 4, 3, 14, 32, 22]}
    elif z_max <= 6.01:
        breaks = base_b + [4.5, z_max]
        ns_map = {'coarse': [4, 2, 2, 6, 12, 8, 6],
                  'fine':   [6, 3, 2, 10, 20, 14, 10],
                  'ultra':  [8, 4, 3, 14, 32, 22, 16]}
    else:
        breaks = base_b + [4.5, 7.0, z_max]
        ns_map = {'coarse': [4, 2, 2, 6, 12, 8, 6, 6],
                  'fine':   [6, 3, 2, 10, 20, 14, 10, 10],
                  'ultra':  [8, 4, 3, 14, 32, 22, 16, 16]}
    return make_gl_grid(breaks, ns_map[level])


def _smooth_zw_grids(model, z_max, width_mode='log', level='fine', no_cmb=False):
    """Piecewise Gauss-Legendre grids in (z_dag, w_param) for smooth models."""
    w_min = 1.0 if model == 'tanh' else 0.5
    w_max = 50.0
    if no_cmb:
        breaks_z = [1.0, 1.4, 2.0, 3.2, z_max]
        ns_z_map = {'coarse': [6, 6, 6, 6], 'fine': [10, 10, 8, 8], 'ultra': [14, 14, 12, 12]}
    else:
        if z_max <= 4.01:
            breaks_z = [1.0, 1.8, 2.33, 3.2, z_max]
            ns_z_map = {'coarse': [4, 4, 6, 6], 'fine': [6, 6, 10, 10], 'ultra': [8, 10, 16, 14]}
        elif z_max <= 6.01:
            breaks_z = [1.0, 1.8, 2.33, 3.2, 4.5, z_max]
            ns_z_map = {'coarse': [4, 4, 6, 6, 4], 'fine': [6, 6, 10, 10, 6], 'ultra': [8, 10, 16, 14, 10]}
        else:
            breaks_z = [1.0, 1.8, 2.33, 3.2, 4.8, 8.0, z_max]
            ns_z_map = {'coarse': [4, 4, 6, 6, 4, 4], 'fine': [6, 6, 10, 10, 6, 6], 'ultra': [8, 10, 16, 14, 10, 10]}
    zg, wzg = make_gl_grid(breaks_z, ns_z_map[level])

    if width_mode == 'log':
        lw_lo, lw_hi = math.log10(w_min), math.log10(w_max)
        lw_mid = 0.5 * (lw_lo + lw_hi)
        ns_w_map = {'coarse': [6, 6], 'fine': [10, 10], 'ultra': [14, 14]}
        wg, wwg = make_gl_grid([lw_lo, lw_mid, lw_hi], ns_w_map[level])
    else:
        breaks_w = [w_min, 2.5, 8.0, 20.0, w_max]
        ns_w_map = {'coarse': [4, 4, 3, 3], 'fine': [6, 6, 4, 4], 'ultra': [9, 9, 6, 6]}
        wg, wwg = make_gl_grid(breaks_w, ns_w_map[level])
    return zg, wzg, wg, wwg


def compute_evidence_cmb_quad(ss_lk, model, use_shoes=False, use_rsd=True,
                              z_max=6.0, width_mode='log', level='fine',
                              n_gh=3, f_ref_lcdm=None, sigma_lna_s=0.0):
    """Compute exact CMB(+BAO+SN[+SH0ES][+RSD]) evidence, quantiles, and conditional proposal grid."""
    if model == 'lcdm':
        lz, c2, xm, cov, lz_lap = cond_evidence_cmb(
            ss_lk, 'lcdm', 2.5, 5.0, use_shoes=use_shoes, use_rsd=use_rsd,
            n_gh=max(n_gh, 5), sigma_lna_s=sigma_lna_s,
        )
        sd = np.sqrt(np.diag(cov))
        qs = [[float(xm[j] - sd[j]), float(xm[j]), float(xm[j] + sd[j])] for j in range(3)]
        return {
            'logZ': lz, 'logZ_lap': lz_lap, 'chi2_grid_min': c2,
            'x_grid_best': xm.tolist(), 'quantiles': qs,
            'H0_q': [float((xm[2] - sd[2]) * 100), float(xm[2] * 100), float((xm[2] + sd[2]) * 100)],
            'proposal': {'xm': xm, 'cov': cov},
        }

    f_cut = (f_ref_lcdm + 45.0) if f_ref_lcdm is not None else None
    if model == 'abrupt':
        zg, wzg = _abrupt_z_breaks(z_max, level=level)
        nz = len(zg)
        lzs = np.empty(nz); c2s = np.empty(nz)
        xms = np.empty((nz, 3)); covs = np.empty((nz, 3, 3))
        xp = np.array([0.02237, 0.1200, 0.688])
        for i, zv in enumerate(zg):
            lzs[i], c2s[i], xp, covs[i], _ = cond_evidence_cmb(
                ss_lk, 'abrupt', float(zv), 5.0, use_shoes=use_shoes, use_rsd=use_rsd,
                n_gh=n_gh, x0=xp, f_cutoff=f_cut, sigma_lna_s=sigma_lna_s,
            )
            xms[i] = xp
        logW = np.log(wzg)
        logZ = float(logsumexp(lzs + logW))
        pw = np.exp(lzs + logW - logZ); pw /= pw.sum()
        ib = int(np.argmin(c2s))
        qs = [quantiles_gaussian_mixture(xms[:, j], np.sqrt(covs[:, j, j]), pw) for j in range(3)]
        qs.append(quantiles_centered(zg, pw))
        H0_q = [v * 100.0 for v in qs[2]]
        return {
            'logZ': logZ, 'chi2_grid_min': float(c2s[ib]),
            'x_grid_best': [float(xms[ib, 0]), float(xms[ib, 1]), float(xms[ib, 2]), float(zg[ib])],
            'quantiles': qs, 'H0_q': H0_q,
            'proposal': {'zg': zg, 'lzs': lzs, 'xms': xms, 'covs': covs, 'pw': pw},
        }

    # Smooth model (tanh, erf, sscdm)
    zg, wzg, wg, wwg = _smooth_zw_grids(model, z_max, width_mode=width_mode, level=level, no_cmb=False)
    nz, nw = len(zg), len(wg)
    Lmat = np.empty((nz, nw)); Cmat = np.empty((nz, nw))
    Xmat = np.empty((nz, nw, 3)); Covmat = np.empty((nz, nw, 3, 3))
    for j, wraw in enumerate(wg):
        wv = (10.0 ** float(wraw)) if width_mode == 'log' else float(wraw)
        xp = np.array([0.02237, 0.1200, 0.688])
        for i, zv in enumerate(zg):
            Lmat[i, j], Cmat[i, j], xp, Covmat[i, j], _ = cond_evidence_cmb(
                ss_lk, model, float(zv), wv, use_shoes=use_shoes, use_rsd=use_rsd,
                n_gh=n_gh, x0=xp, f_cutoff=f_cut, sigma_lna_s=sigma_lna_s,
            )
            Xmat[i, j] = xp
    logW = np.log(wzg)[:, None] + np.log(wwg)[None, :]
    logZ = float(logsumexp(Lmat + logW))
    pw2 = np.exp(Lmat + logW - logZ); pw2 /= pw2.sum()
    bi, bj = np.unravel_index(int(np.argmin(Cmat)), Cmat.shape)
    qs = [quantiles_gaussian_mixture(Xmat[:, :, k], np.sqrt(Covmat[:, :, k, k]), pw2) for k in range(3)]
    qs.append(quantiles_centered(zg, pw2.sum(axis=1)))
    qs.append(quantiles_centered(wg, pw2.sum(axis=0)))
    H0_q = [v * 100.0 for v in qs[2]]
    return {
        'logZ': logZ, 'chi2_grid_min': float(Cmat[bi, bj]),
        'x_grid_best': [float(Xmat[bi, bj, 0]), float(Xmat[bi, bj, 1]), float(Xmat[bi, bj, 2]),
                        float(zg[bi]), float(wg[bj])],
        'quantiles': qs, 'H0_q': H0_q,
        'proposal': {'zg': zg, 'wg': wg, 'Lmat': Lmat, 'Xmat': Xmat, 'Covmat': Covmat, 'pw2': pw2},
    }


def _log_marg_hrd_vec(lk_u, bp_units):
    """Vectorized exact 1D GL marginalization over hrd in [9000, 11200] for N models (bp_units: N x 13)."""
    # preds shape: (N, N_hrd, 13)
    preds = bp_units[:, None, :] * _INV_HRD[None, :, None]
    R = preds - lk_u.bao_obs[None, None, :]
    c_bao = np.einsum('nij,jk,nik->ni', R, lk_u.bao_inv, R)
    log_int = logsumexp(-0.5 * c_bao + _LOG_HRD_W[None, :], axis=1)
    # Also return conditional mean and std of hrd for quantile extraction
    w = np.exp(-0.5 * c_bao + _LOG_HRD_W[None, :] - log_int[:, None])
    w /= np.sum(w, axis=1, keepdims=True)
    mu_h = np.sum(w * _HRD_GRID[None, :], axis=1)
    sd_h = np.sqrt(np.maximum(np.sum(w * (_HRD_GRID[None, :] - mu_h[:, None]) ** 2, axis=1), 1e-6))
    return log_int, mu_h, sd_h


def _log_marg_sigma8_vec(lk_u, T_z, s_lo=0.4, s_hi=1.2, log_prior=False):
    """Vectorized exact marginalization over sigma8 in [s_lo, s_hi] given templates T_z (N x 4)."""
    Cinv = lk_u.fs8_inv
    obs = lk_u.fs8_obs
    a = np.einsum('ij,jk,ik->i', T_z, Cinv, T_z)
    b = np.einsum('ij,jk,k->i', T_z, Cinv, obs)
    s_hat = b / np.maximum(a, 1e-30)
    R0 = s_hat[:, None] * T_z - obs[None, :]
    c0 = np.einsum('ij,jk,ik->i', R0, Cinv, R0)
    if not log_prior:
        sq = np.sqrt(0.5 * np.maximum(a, 1e-30))
        ef = erf(sq * (s_hi - s_hat)) - erf(sq * (s_lo - s_hat))
        log_int = np.empty(len(a))
        good = ef > 1e-300
        log_int[good] = (-0.5 * c0[good] + 0.5 * np.log(np.pi / (2.0 * a[good]))
                         + np.log(ef[good]) - math.log(s_hi - s_lo))
        if not np.all(good):
            sg, sw = make_gl_grid([s_lo, s_hi], [64])
            for idx in np.where(~good)[0]:
                c2s = c0[idx] + a[idx] * (sg - s_hat[idx]) ** 2
                log_int[idx] = float(logsumexp(-0.5 * c2s + np.log(sw)))
        return log_int, c0, s_hat, a
    else:
        lsg, lsw = make_gl_grid([math.log(s_lo), math.log(s_hi)], [64])
        sg = np.exp(lsg)
        c2s = c0[:, None] + a[:, None] * (sg[None, :] - s_hat[:, None]) ** 2
        log_int = logsumexp(-0.5 * c2s + np.log(lsw)[None, :], axis=1)
        return log_int, c0, s_hat, a


def eval_om_slice_nocmb(ss_lk, om_grid, model, z_dag, width, use_rsd=False,
                        free_sigma8=True, s_lo=0.4, s_hi=1.2, h_fix=0.70, log_s8=False):
    """Fully vectorized exact log-marginalized likelihood over (hrd[, sigma8]) for all Om0 in om_grid."""
    om_grid = np.asarray(om_grid, dtype=float)
    N = len(om_grid)
    wb = np.full(N, 0.02237)
    h = np.full(N, h_fix)
    h2 = h * h
    wc = om_grid * h2 - wb - MNU_DEFAULT / 93.14
    Ob0 = wb / h2; Oc0 = wc / h2; Onu0 = (MNU_DEFAULT / 93.14) / h2; Or0 = OMEGA_R_REL / h2
    Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or0
    valid = (wc >= 0.03) & (wc <= 0.30) & (Ode0 > 0.05)

    logL = np.full(N, -1e10)
    mu_h = np.full(N, 10100.0); sd_h = np.full(N, 60.0)
    s8_hat = np.full(N, 0.83); s8_a = np.full(N, 500.0)
    if not np.any(valid):
        return logL, mu_h, sd_h, s8_hat, s8_a

    iv = np.where(valid)[0]
    wb_v, wc_v, h_v, h2_v = wb[iv], wc[iv], h[iv], h2[iv]
    Ob0_v, Oc0_v, Ode0_v = Ob0[iv], Oc0[iv], Ode0[iv]
    Nv = len(iv)

    if model == 'abrupt' and z_dag < ss_lk.z_low[-1]:
        z_g = np.unique(np.concatenate([ss_lk.z_low, [z_dag - 1e-6, z_dag + 1e-6]]))
        a_g = 1.0 / (1.0 + z_g)
        dz_g = np.diff(z_g)
        ib, tb = _interp_weights(ss_lk.lk_u.bao_z, z_g)
        is_, ts_ = _interp_weights(ss_lk.lk_u.sn_zHD, z_g)
    else:
        z_g, a_g, dz_g = ss_lk.z_low, ss_lk.a_low, ss_lk.dz_low
        ib, tb = ss_lk._ib_default, ss_lk._tb_default
        is_, ts_ = ss_lk._is_u_default, ss_lk._ts_u_default

    od_unit, _, _ = omega_d_profile(a_g, 1.0, model=model, z_dag=z_dag, width=width)
    orn_num = (OMEGA_R_REL + omega_nu_of_z(z_g, MNU_DEFAULT)) * a_g ** (-4.0)
    E2_low = (Ob0_v + Oc0_v)[:, None] * (a_g ** -3)[None, :] + Ode0_v[:, None] * od_unit[None, :] + (1.0 / h2_v)[:, None] * orn_num[None, :]
    ok = np.all(E2_low > 1e-6, axis=1) & np.all(np.isfinite(E2_low), axis=1)

    E_low = np.sqrt(np.maximum(E2_low, 1e-30))
    invE = 1.0 / E_low
    chi_low = np.zeros_like(E_low)
    chi_low[:, 1:] = np.cumsum(0.5 * (invE[:, :-1] + invE[:, 1:]) * dz_g[None, :], axis=1)

    # BAO unit vector (pred = bp_unit / hrd)
    chi_b = (1.0 - tb)[None, :] * chi_low[:, ib] + tb[None, :] * chi_low[:, ib + 1]
    E_b = (1.0 - tb)[None, :] * E_low[:, ib] + tb[None, :] * E_low[:, ib + 1]
    bp_units = np.empty((Nv, len(ss_lk.lk_u.bao_z)))
    for k, q in enumerate(ss_lk.lk_u.bao_type):
        if q == 'DM_over_rs': bp_units[:, k] = C_KM_S * chi_b[:, k]
        elif q == 'DH_over_rs': bp_units[:, k] = C_KM_S / E_b[:, k]
        else: bp_units[:, k] = C_KM_S * (ss_lk.lk_u.bao_z[k] * chi_b[:, k] ** 2 / E_b[:, k]) ** (1.0 / 3.0)
    log_bao, mh_v, sh_v = _log_marg_hrd_vec(ss_lk.lk_u, bp_units)

    # SN (unanchored, BLAS-3 DGEMM)
    DH0 = C_KM_S / (100.0 * h_v)
    chi_s = (1.0 - ts_)[None, :] * chi_low[:, is_] + ts_[None, :] * chi_low[:, is_ + 1]
    mu = 5.0 * np.log10((1.0 + ss_lk.lk_u.sn_zHEL)[None, :] * DH0[:, None] * np.maximum(chi_s, 1e-30)) + 25.0
    R_sn = ss_lk.lk_u.sn_mb[None, :] - mu
    c_sn = np.einsum('ij,ij->i', R_sn @ ss_lk.lk_u.sn_M, R_sn)

    log_rsd = np.zeros(Nv)
    if use_rsd:
        gb = fast_growth_ss_batch(wb_v, wc_v, h_v, model=model, z_dag=z_dag, width=width)
        ok &= gb['ok']
        if free_sigma8:
            T_z = gb['f_z'][:, 1:] * (gb['D_z'][:, 1:] / gb['D0'][:, None])
            lr_v, _, sh8_v, sa8_v = _log_marg_sigma8_vec(ss_lk.lk_u, T_z, s_lo=s_lo, s_hi=s_hi, log_prior=log_s8)
            log_rsd = lr_v
            s8_hat[iv] = sh8_v
            s8_a[iv] = sa8_v
        else:
            tf_v = eh98_sigma8_transfer_ratio_batch(wb_v, wc_v, h_v)
            sig8_v = 0.8111 * tf_v * (gb['D0'] / D0_REF)
            fs8_v = gb['f_z'][:, 1:] * sig8_v[:, None] * (gb['D_z'][:, 1:] / gb['D0'][:, None])
            rr = fs8_v - ss_lk.lk_u.fs8_obs[None, :]
            c_rsd = np.einsum('ij,jk,ik->i', rr, ss_lk.lk_u.fs8_inv, rr)
            log_rsd = -0.5 * c_rsd
            s8_hat[iv] = sig8_v

    logL[iv] = np.where(ok, log_bao - 0.5 * c_sn + log_rsd, -1e10)
    mu_h[iv] = mh_v; sd_h[iv] = sh_v
    return logL, mu_h, sd_h, s8_hat, s8_a


def compute_evidence_nocmb_quad(ss_lk, model, use_rsd=False, free_sigma8=True,
                                z_max=6.0, width_mode='log', level='fine',
                                s_lo=0.4, s_hi=1.2, h_fix=0.70, log_s8=False):
    """Exact direct Gauss-Legendre evidence & quantiles for DESI_PP and DESI_PP_RSD."""
    om_ns = {'coarse': [6, 12, 12, 6], 'fine': [8, 16, 16, 8], 'ultra': [12, 24, 24, 12]}[level]
    om_grid, om_w = make_gl_grid([0.20, 0.27, 0.33, 0.38, 0.45], om_ns)
    log_om_w = np.log(om_w)

    if model == 'lcdm':
        ll, mh, sh, s8h, s8a = eval_om_slice_nocmb(
            ss_lk, om_grid, 'lcdm', 2.5, 5.0, use_rsd=use_rsd,
            free_sigma8=free_sigma8, s_lo=s_lo, s_hi=s_hi, h_fix=h_fix, log_s8=log_s8,
        )
        logZ = float(logsumexp(ll + log_om_w))
        pw = np.exp(ll + log_om_w - logZ); pw /= pw.sum()
        qs = [quantiles_centered(om_grid, pw), quantiles_gaussian_mixture(mh, sh, pw)]
        if use_rsd and free_sigma8:
            qs.append(quantiles_gaussian_mixture(s8h, 1.0 / np.sqrt(np.maximum(s8a, 1e-6)), pw, grid_lo=s_lo, grid_hi=s_hi))
        return {'logZ': logZ, 'quantiles': qs, 'grid': {'om_grid': om_grid, 'pw': pw, 'mh': mh, 'sh': sh, 's8h': s8h, 's8a': s8a}}

    if model == 'abrupt':
        zg, wzg = _abrupt_z_breaks(z_max, level=level)
        nz, nom = len(zg), len(om_grid)
        L = np.empty((nz, nom)); MH = np.empty_like(L); SH = np.empty_like(L)
        S8H = np.empty_like(L); S8A = np.empty_like(L)
        for i, zv in enumerate(zg):
            L[i], MH[i], SH[i], S8H[i], S8A[i] = eval_om_slice_nocmb(
                ss_lk, om_grid, 'abrupt', float(zv), 5.0, use_rsd=use_rsd,
                free_sigma8=free_sigma8, s_lo=s_lo, s_hi=s_hi, h_fix=h_fix, log_s8=log_s8,
            )
        logW = np.log(wzg)[:, None] + log_om_w[None, :]
        logZ = float(logsumexp(L + logW))
        pw2 = np.exp(L + logW - logZ); pw2 /= pw2.sum()
        qs = [quantiles_centered(om_grid, pw2.sum(axis=0)),
              quantiles_gaussian_mixture(MH, SH, pw2),
              quantiles_centered(zg, pw2.sum(axis=1))]
        if use_rsd and free_sigma8:
            qs.append(quantiles_gaussian_mixture(S8H, 1.0 / np.sqrt(np.maximum(S8A, 1e-6)), pw2, grid_lo=s_lo, grid_hi=s_hi))
        return {'logZ': logZ, 'quantiles': qs,
                'grid': {'zg': zg, 'om_grid': om_grid, 'pw2': pw2, 'MH': MH, 'SH': SH, 'S8H': S8H, 'S8A': S8A}}

    zg, wzg, wg, wwg = _smooth_zw_grids(model, z_max, width_mode=width_mode, level=level, no_cmb=True)
    nz, nw, nom = len(zg), len(wg), len(om_grid)
    L3 = np.empty((nz, nw, nom)); MH3 = np.empty_like(L3); SH3 = np.empty_like(L3)
    S8H3 = np.empty_like(L3); S8A3 = np.empty_like(L3)
    for i, zv in enumerate(zg):
        for j, wraw in enumerate(wg):
            wv = (10.0 ** float(wraw)) if width_mode == 'log' else float(wraw)
            L3[i, j], MH3[i, j], SH3[i, j], S8H3[i, j], S8A3[i, j] = eval_om_slice_nocmb(
                ss_lk, om_grid, model, float(zv), wv, use_rsd=use_rsd,
                free_sigma8=free_sigma8, s_lo=s_lo, s_hi=s_hi, h_fix=h_fix, log_s8=log_s8,
            )
    logW3 = np.log(wzg)[:, None, None] + np.log(wwg)[None, :, None] + log_om_w[None, None, :]
    logZ = float(logsumexp(L3 + logW3))
    pw3 = np.exp(L3 + logW3 - logZ); pw3 /= pw3.sum()
    qs = [quantiles_centered(om_grid, pw3.sum(axis=(0, 1))),
          quantiles_gaussian_mixture(MH3, SH3, pw3),
          quantiles_centered(zg, pw3.sum(axis=(1, 2))),
          quantiles_centered(wg, pw3.sum(axis=(0, 2)))]
    if use_rsd and free_sigma8:
        qs.append(quantiles_gaussian_mixture(S8H3, 1.0 / np.sqrt(np.maximum(S8A3, 1e-6)), pw3, grid_lo=s_lo, grid_hi=s_hi))
    return {'logZ': logZ, 'quantiles': qs,
            'grid': {'zg': zg, 'wg': wg, 'om_grid': om_grid, 'pw3': pw3, 'MH3': MH3, 'SH3': SH3, 'S8H3': S8H3, 'S8A3': S8A3}}


# ==============================================================================
# Independent Full-Dimensional Student-t Monte Carlo Importance Sampling
# ==============================================================================

def _mv_student_t(rng, mu, L, df, n):
    d = len(mu)
    z = rng.standard_normal((n, d))
    c2 = rng.chisquare(df, size=n)
    sc = np.sqrt(df / c2)
    X = mu[None, :] + (z @ L.T) * sc[:, None]
    y = np.linalg.solve(L, (X - mu[None, :]).T).T
    quad = np.sum(y * y, axis=1)
    logdet = 2.0 * np.sum(np.log(np.diag(L)))
    logp = (gammaln(0.5 * (df + d)) - gammaln(0.5 * df) - 0.5 * d * math.log(df * math.pi)
            - 0.5 * logdet - 0.5 * (df + d) * np.log1p(quad / df))
    return X, logp


def _batch_eval_arbitrary_cmb(ss_lk, X_wb_wc_h, z_arr, w_arr, model, use_shoes=False, use_rsd=True):
    """Exact total chi2 for N continuous 4D/5D points with arbitrary (z_dag_i, width_i) — batched SN DGEMM!"""
    N = len(X_wb_wc_h)
    lk_s = ss_lk.lk_mb if use_shoes else ss_lk.lk_u
    c_cmb = np.zeros(N); c_bao = np.zeros(N); c_rsd = np.zeros(N)
    R_sn = np.zeros((N, lk_s.sn_n))
    ok = np.ones(N, dtype=bool)
    for k in range(N):
        wb, wc, h = float(X_wb_wc_h[k, 0]), float(X_wb_wc_h[k, 1]), float(X_wb_wc_h[k, 2])
        if wb < LO_CMB[0] or wb > HI_CMB[0] or wc < LO_CMB[1] or wc > HI_CMB[1] or h < LO_CMB[2] or h > HI_CMB[2]:
            ok[k] = False; continue
        Ob0 = wb / h ** 2; Oc0 = wc / h ** 2; Onu0 = (MNU_DEFAULT / 93.14) / h ** 2; Or0 = OMEGA_R_REL / h ** 2
        if 1.0 - Ob0 - Oc0 - Onu0 - Or0 <= 0.05:
            ok[k] = False; continue
        zd = float(z_arr[k]); wv = float(w_arr[k])
        if model == 'abrupt' and zd < ss_lk.z_low[-1]:
            z_g = np.unique(np.concatenate([ss_lk.z_low, [zd - 1e-6, zd + 1e-6]]))
            a_g = 1.0 / (1.0 + z_g); dz_g = np.diff(z_g)
        else:
            z_g, a_g, dz_g = ss_lk.z_low, ss_lk.a_low, ss_lk.dz_low
        _, _, _, _, E2_low = eval_E2(a_g, wb, wc, h, model=model, z_dag=zd, width=wv)
        if np.any(E2_low <= 1e-6) or not np.all(np.isfinite(E2_low)):
            ok[k] = False; continue
        E_low = np.sqrt(E2_low); invE = 1.0 / E_low
        chi_low = np.concatenate([[0.0], np.cumsum(0.5 * (invE[:-1] + invE[1:]) * dz_g)])
        DH0 = C_KM_S / (100.0 * h)
        rd = rd_planck_calibrated(wb, wb + wc)
        chi_b = np.interp(ss_lk.lk_u.bao_z, z_g, chi_low)
        E_b = np.interp(ss_lk.lk_u.bao_z, z_g, E_low)
        DM_b, DH_b = DH0 * chi_b, DH0 / E_b
        bp = np.empty(len(ss_lk.lk_u.bao_z))
        for j, q in enumerate(ss_lk.lk_u.bao_type):
            if q == 'DM_over_rs': bp[j] = DM_b[j] / rd
            elif q == 'DH_over_rs': bp[j] = DH_b[j] / rd
            else: bp[j] = (ss_lk.lk_u.bao_z[j] * DM_b[j] ** 2 * DH_b[j]) ** (1.0 / 3.0) / rd
        rb = bp - ss_lk.lk_u.bao_obs
        c_bao[k] = float(rb @ ss_lk.lk_u.bao_inv @ rb)

        # CMB
        z_star = z_star_hu_sugiyama(wb, wb + wc, calibrate_planck18=True)
        z_cut = min(max(zd + 0.5, 4.0), z_star)
        if model == 'abrupt' and zd < z_star:
            z1 = zd * _TL; z2 = zd + (z_cut - zd) * _TL
            _, _, _, _, E2_1 = eval_E2(1.0 / (1.0 + z1), wb, wc, h, model=model, z_dag=zd, width=wv)
            _, _, _, _, E2_2 = eval_E2(1.0 / (1.0 + z2), wb, wc, h, model=model, z_dag=zd, width=wv)
            if np.any(E2_1 <= 1e-6) or np.any(E2_2 <= 1e-6):
                ok[k] = False; continue
            I_low = zd * float(np.sum(_WTL / np.sqrt(E2_1))) + (z_cut - zd) * float(np.sum(_WTL / np.sqrt(E2_2)))
        else:
            z1 = z_cut * _TL
            _, _, _, _, E2_1 = eval_E2(1.0 / (1.0 + z1), wb, wc, h, model=model, z_dag=zd, width=wv)
            if np.any(E2_1 <= 1e-6):
                ok[k] = False; continue
            I_low = z_cut * float(np.sum(_WTL / np.sqrt(E2_1)))
        a_min, a_cut = 1.0 / (1.0 + z_star), 1.0 / (1.0 + z_cut)
        x_lo, x_hi = math.log(a_min), math.log(a_cut)
        a_hi = np.exp(x_lo + (x_hi - x_lo) * _TH)
        _, _, _, _, E2_hi = eval_E2(a_hi, wb, wc, h, model=model, z_dag=zd, width=wv)
        if np.any(E2_hi <= 1e-6):
            ok[k] = False; continue
        I_star = I_low + (x_hi - x_lo) * float(np.sum(_WTH / (a_hi * np.sqrt(E2_hi))))
        rs_s = (rs_star_planck_calibrated(wb, wb + wc, z_star, n_grid=600)
                if ss_lk.calibrate_rs else rs_integral(wb, wb + wc, z_star, n_grid=600))
        th100 = 100.0 * rs_s / (DH0 * I_star)
        obs_c, inv_c = ss_lk._cmb_obs_inv(ss_lk.cmb_mode)
        rp = np.array([th100, wb, wc]) - obs_c
        c_cmb[k] = float(rp @ inv_c @ rp)

        # SN residual vector
        chi_s = np.interp(lk_s.sn_zHD, z_g, chi_low)
        mu = 5.0 * np.log10((1.0 + lk_s.sn_zHEL) * DH0 * chi_s) + 25.0
        R_sn[k] = (lk_s.sn_mb - mu - lk_s.MB_mean) if use_shoes else (lk_s.sn_mb - mu)

        if use_rsd:
            cr, _, _ = ss_lk.chi2_rsd(wb, wc, h, model=model, z_dag=zd, width=wv, fast=True)
            if cr > 1e8:
                ok[k] = False; continue
            c_rsd[k] = cr

    logL = np.full(N, -np.inf)
    if np.any(ok):
        Rv = R_sn[ok]
        c_sn = np.einsum('ij,ij->i', Rv @ lk_s.sn_M, Rv)
        logL[ok] = -0.5 * (c_cmb[ok] + c_bao[ok] + c_sn + c_rsd[ok])
    return logL


def verify_is_cmb(ss_lk, model, quad_res, use_shoes=False, use_rsd=True,
                  z_max=6.0, n_samples=5000, seed=9001):
    """Unbiased full-dimensional Student-t Monte Carlo Importance Sampling verification (no Gaussian assumption!)."""
    rng = np.random.default_rng(seed)
    prop = quad_res['proposal']
    if model == 'lcdm':
        L = np.linalg.cholesky(prop['cov'] * 1.25)
        N = max(n_samples, 10000)
        X, logq = _mv_student_t(rng, prop['xm'], L, df=5.0, n=N)
        in_box = np.all((X >= LO_CMB) & (X <= HI_CMB), axis=1)
        logL = np.full(N, -np.inf)
        idx = np.where(in_box)[0]
        for s in range(0, len(idx), 500):
            sl = idx[s:s + 500]
            logL[sl] = -0.5 * ss_lk.batch_chi2_cmb_vec(X[sl], 'lcdm', 2.5, 5.0, use_shoes=use_shoes, use_rsd=use_rsd)
        lw = logL - logq - math.log(V_CMB)
    elif model == 'abrupt':
        nb = 50
        edges = np.linspace(1.0, z_max, nb + 1); dz = (z_max - 1.0) / nb
        centers = 0.5 * (edges[:-1] + edges[1:])
        zg = prop['zg']; lzs = prop['lzs']; xms = prop['xms']; covs = prop['covs']
        idx_c = np.array([int(np.argmin(np.abs(zg - c))) for c in centers])
        p_bin = np.exp(lzs[idx_c] - logsumexp(lzs[idx_c]))
        p_bin = 0.90 * p_bin + 0.10 / nb
        bins = rng.choice(nb, size=n_samples, p=p_bin)
        z_s = edges[bins] + rng.uniform(0.0, dz, size=n_samples)
        logq_z = np.log(p_bin[bins] / dz)
        X = np.empty((n_samples, 3)); logq_x = np.empty(n_samples)
        for bi in range(nb):
            m = (bins == bi); nm = int(m.sum())
            if nm == 0: continue
            ic = idx_c[bi]
            Lb = np.linalg.cholesky(covs[ic] * 1.35)
            Xb, lqb = _mv_student_t(rng, xms[ic], Lb, df=5.0, n=nm)
            X[m] = Xb; logq_x[m] = lqb
        logL = _batch_eval_arbitrary_cmb(ss_lk, X, z_s, np.full(n_samples, 5.0), 'abrupt', use_shoes=use_shoes, use_rsd=use_rsd)
        lw = logL - (logq_z + logq_x) - math.log(V_CMB * (z_max - 1.0))
    else:
        w_min = 1.0 if model == 'tanh' else 0.5
        lw_lo, lw_hi = math.log10(w_min), math.log10(50.0)
        zg, wg = prop['zg'], prop['wg']
        interp_x = [RegularGridInterpolator((zg, wg), prop['Xmat'][:, :, k], bounds_error=False, fill_value=None) for k in range(3)]
        interp_L = RegularGridInterpolator((zg, wg), prop['Lmat'], bounds_error=False, fill_value=None)
        nz_b, nw_b = 30, 18
        ze = np.linspace(1.0, z_max, nz_b + 1); dz = (z_max - 1.0) / nz_b
        we = np.linspace(lw_lo, lw_hi, nw_b + 1); dw = (lw_hi - lw_lo) / nw_b
        zc = 0.5 * (ze[:-1] + ze[1:]); wc = 0.5 * (we[:-1] + we[1:])
        ZZ, WW = np.meshgrid(zc, wc, indexing='ij')
        Lsub = interp_L(np.column_stack([ZZ.ravel(), WW.ravel()])).reshape(nz_b, nw_b)
        p_cell = np.exp(Lsub - logsumexp(Lsub)).ravel()
        p_cell = 0.92 * p_cell + 0.08 / (nz_b * nw_b)
        cells = rng.choice(nz_b * nw_b, size=n_samples, p=p_cell)
        bi = cells // nw_b; bj = cells % nw_b
        z_s = ze[bi] + rng.uniform(0.0, dz, size=n_samples)
        lw_s = we[bj] + rng.uniform(0.0, dw, size=n_samples)
        w_s = 10.0 ** lw_s
        logq_zw = np.log(p_cell[cells] / (dz * dw))
        # Bilinearly interpolate conditional mode xm(z_dag, log10w) along curved CMB 100*theta_* ridge
        pts_zw = np.column_stack([np.clip(z_s, zg[0], zg[-1]), np.clip(lw_s, wg[0], wg[-1])])
        xm_s = np.column_stack([interp_x[k](pts_zw) for k in range(3)])
        iz_near = np.array([int(np.argmin(np.abs(zg - v))) for v in z_s])
        iw_near = np.array([int(np.argmin(np.abs(wg - v))) for v in lw_s])
        L_grid = np.empty_like(prop['Covmat'])
        for i in range(len(zg)):
            for j in range(len(wg)):
                L_grid[i, j] = np.linalg.cholesky(prop['Covmat'][i, j] * 1.25)
        df = 5.0
        z_std = rng.standard_normal((n_samples, 3))
        c2_t = rng.chisquare(df, size=n_samples)
        sc_t = np.sqrt(df / c2_t)
        X = np.empty((n_samples, 3)); logq_x = np.empty(n_samples)
        c_norm = math.lgamma(0.5 * (df + 3.0)) - math.lgamma(0.5 * df) - 1.5 * math.log(df * math.pi)
        for k in range(n_samples):
            Lk = L_grid[iz_near[k], iw_near[k]]
            dx = (Lk @ z_std[k]) * sc_t[k]
            X[k] = xm_s[k] + dx
            y = np.linalg.solve(Lk, dx)
            logdet = 2.0 * float(np.sum(np.log(np.diag(Lk))))
            logq_x[k] = c_norm - 0.5 * logdet - 0.5 * (df + 3.0) * math.log1p(float(y @ y) / df)
        logL = _batch_eval_arbitrary_cmb(ss_lk, X, z_s, w_s, model, use_shoes=use_shoes, use_rsd=use_rsd)
        lw = logL - (logq_zw + logq_x) - math.log(V_CMB * (z_max - 1.0) * (lw_hi - lw_lo))

    N_tot = len(lw)
    logZ_is = float(logsumexp(lw) - math.log(N_tot))
    w_norm = np.exp(lw - logsumexp(lw))
    ess = float(1.0 / np.sum(w_norm ** 2))
    se_is = float(math.sqrt(max(1.0 / ess - 1.0 / N_tot, 0.0)))
    return {'logZ_is': logZ_is, 'se_is': se_is, 'ess': ess, 'n_samples': N_tot,
            'diff_vs_quad': float(logZ_is - quad_res['logZ'])}


def verify_is_nocmb(ss_lk, model, quad_res, use_rsd=True, z_max=6.0, n_samples=4000, seed=9101):
    """Unbiased full-dimensional posterior-adapted Monte Carlo IS verification for DESI_PP_RSD (free sigma8)."""
    rng = np.random.default_rng(seed)
    om_lo, om_hi = OM_BOUNDS; hrd_lo, hrd_hi = HRD_BOUNDS; s_lo, s_hi = SIGMA8_BOUNDS
    g = quad_res['grid']
    om_grid = g['om_grid']
    if model == 'lcdm':
        mu_om = float(np.sum(g['pw'] * om_grid))
        sd_om = float(np.sqrt(np.sum(g['pw'] * (om_grid - mu_om) ** 2))) * 1.3
        om_s = rng.normal(mu_om, sd_om, size=n_samples)
        m_u = rng.uniform(size=n_samples) < 0.08
        om_s[m_u] = rng.uniform(om_lo, om_hi, size=int(m_u.sum()))
        p_om = 0.92 * np.exp(-0.5 * ((om_s - mu_om) / sd_om) ** 2) / (sd_om * math.sqrt(2 * math.pi)) + 0.08 / (om_hi - om_lo)
        z_s = np.full(n_samples, 2.5); w_s = np.full(n_samples, 5.0)
        logq_zw = np.zeros(n_samples); vol_zw = 1.0
        oc = np.clip(om_s, om_grid[0], om_grid[-1])
        mh_s = np.interp(oc, om_grid, g['mh'])
        sh_s = np.interp(oc, om_grid, g['sh']) * 1.25
        ms_s = np.interp(oc, om_grid, g['s8h'])
        ss_s = np.interp(oc, om_grid, 1.0 / np.sqrt(np.maximum(g['s8a'], 1e-6))) * 1.25
    elif model == 'abrupt':
        pom = g['pw2'].sum(axis=0)
        mu_om = float(np.sum(pom * om_grid))
        sd_om = float(np.sqrt(np.sum(pom * (om_grid - mu_om) ** 2))) * 1.3
        om_s = rng.normal(mu_om, sd_om, size=n_samples)
        m_u = rng.uniform(size=n_samples) < 0.08
        om_s[m_u] = rng.uniform(om_lo, om_hi, size=int(m_u.sum()))
        p_om = 0.92 * np.exp(-0.5 * ((om_s - mu_om) / sd_om) ** 2) / (sd_om * math.sqrt(2 * math.pi)) + 0.08 / (om_hi - om_lo)
        nb = 25; edges = np.linspace(1.0, z_max, nb + 1); dz = (z_max - 1.0) / nb
        p_bin = np.zeros(nb)
        for zv, wv in zip(g['zg'], g['pw2'].sum(axis=1)):
            p_bin[min(int((zv - 1.0) / dz), nb - 1)] += wv
        p_bin = 0.92 * (p_bin / p_bin.sum()) + 0.08 / nb
        bins = rng.choice(nb, size=n_samples, p=p_bin)
        z_s = edges[bins] + rng.uniform(0.0, dz, size=n_samples)
        w_s = np.full(n_samples, 5.0)
        logq_zw = np.log(p_bin[bins] / dz); vol_zw = z_max - 1.0
        mh_om = np.sum(g['pw2'] * g['MH'], axis=0) / np.maximum(pom, 1e-30)
        sh_om = np.sum(g['pw2'] * g['SH'], axis=0) / np.maximum(pom, 1e-30)
        ms_om = np.sum(g['pw2'] * g['S8H'], axis=0) / np.maximum(pom, 1e-30)
        ss_om = np.sum(g['pw2'] / np.sqrt(np.maximum(g['S8A'], 1e-6)), axis=0) / np.maximum(pom, 1e-30)
        oc = np.clip(om_s, om_grid[0], om_grid[-1])
        mh_s = np.interp(oc, om_grid, mh_om); sh_s = np.interp(oc, om_grid, sh_om) * 1.3
        ms_s = np.interp(oc, om_grid, ms_om); ss_s = np.interp(oc, om_grid, ss_om) * 1.3
    else:
        w_min = 1.0 if model == 'tanh' else 0.5
        lw_lo, lw_hi = math.log10(w_min), math.log10(50.0)
        zg, wg, pw3 = g['zg'], g['wg'], g['pw3']
        nz_b, nw_b = 20, 12
        ze = np.linspace(1.0, z_max, nz_b + 1); dz = (z_max - 1.0) / nz_b
        we = np.linspace(lw_lo, lw_hi, nw_b + 1); dw = (lw_hi - lw_lo) / nw_b
        p_cell = np.zeros((nz_b, nw_b))
        pw_zw = pw3.sum(axis=2)
        for i, zv in enumerate(zg):
            bi = min(int((zv - 1.0) / dz), nz_b - 1)
            for j, lwv in enumerate(wg):
                p_cell[bi, min(int((lwv - lw_lo) / dw), nw_b - 1)] += pw_zw[i, j]
        cell_om_mu = np.full((nz_b, nw_b), 0.315); cell_om_sd = np.full((nz_b, nw_b), 0.025)
        cell_mh = np.full((nz_b, nw_b), 10060.0); cell_sh = np.full((nz_b, nw_b), 90.0)
        cell_ms = np.full((nz_b, nw_b), 0.84); cell_ss = np.full((nz_b, nw_b), 0.06)
        zc = 0.5 * (ze[:-1] + ze[1:]); wc = 0.5 * (we[:-1] + we[1:])
        for bi in range(nz_b):
            gi = int(np.argmin(np.abs(zg - zc[bi])))
            for bj in range(nw_b):
                gj = int(np.argmin(np.abs(wg - wc[bj])))
                po = pw3[gi, gj]; s_po = po.sum()
                if s_po > 1e-30:
                    po = po / s_po
                    mu = float(np.sum(po * om_grid))
                    sd = max(float(np.sqrt(np.sum(po * (om_grid - mu) ** 2))), 0.008) * 1.4
                    cell_om_mu[bi, bj] = mu; cell_om_sd[bi, bj] = sd
                    cell_mh[bi, bj] = float(np.sum(po * g['MH3'][gi, gj]))
                    cell_sh[bi, bj] = max(float(np.sum(po * g['SH3'][gi, gj])), 40.0) * 1.4
                    cell_ms[bi, bj] = float(np.sum(po * g['S8H3'][gi, gj]))
                    cell_ss[bi, bj] = max(float(np.sum(po / np.sqrt(np.maximum(g['S8A3'][gi, gj], 1e-6)))), 0.03) * 1.4
        p_flat = 0.90 * (p_cell.ravel() / p_cell.sum()) + 0.10 / (nz_b * nw_b)
        cells = rng.choice(nz_b * nw_b, size=n_samples, p=p_flat)
        bi = cells // nw_b; bj = cells % nw_b
        z_s = ze[bi] + rng.uniform(0.0, dz, size=n_samples)
        lw_s = we[bj] + rng.uniform(0.0, dw, size=n_samples)
        w_s = 10.0 ** lw_s
        logq_zw = np.log(p_flat[cells] / (dz * dw)); vol_zw = (z_max - 1.0) * (lw_hi - lw_lo)
        mu_om = cell_om_mu[bi, bj]; sd_om = cell_om_sd[bi, bj]
        om_s = rng.normal(mu_om, sd_om)
        m_u = rng.uniform(size=n_samples) < 0.08
        om_s[m_u] = rng.uniform(om_lo, om_hi, size=int(m_u.sum()))
        p_om = 0.92 * np.exp(-0.5 * ((om_s - mu_om) / sd_om) ** 2) / (sd_om * math.sqrt(2 * math.pi)) + 0.08 / (om_hi - om_lo)
        mh_s = cell_mh[bi, bj]; sh_s = cell_sh[bi, bj]
        ms_s = cell_ms[bi, bj]; ss_s = cell_ss[bi, bj]

    hrd_s = rng.normal(mh_s, sh_s)
    mh_u = rng.uniform(size=n_samples) < 0.06
    hrd_s[mh_u] = rng.uniform(hrd_lo, hrd_hi, size=int(mh_u.sum()))
    p_hrd = 0.94 * np.exp(-0.5 * ((hrd_s - mh_s) / sh_s) ** 2) / (sh_s * math.sqrt(2 * math.pi)) + 0.06 / (hrd_hi - hrd_lo)

    if use_rsd:
        s8_s = rng.normal(ms_s, ss_s)
        ms_u = rng.uniform(size=n_samples) < 0.06
        s8_s[ms_u] = rng.uniform(s_lo, s_hi, size=int(ms_u.sum()))
        p_s8 = 0.94 * np.exp(-0.5 * ((s8_s - ms_s) / ss_s) ** 2) / (ss_s * math.sqrt(2 * math.pi)) + 0.06 / (s_hi - s_lo)
        logq_tot = np.log(p_om) + np.log(p_hrd) + np.log(p_s8) + logq_zw
        vol_tot = (om_hi - om_lo) * (hrd_hi - hrd_lo) * (s_hi - s_lo) * vol_zw
    else:
        s8_s = np.full(n_samples, 0.84)
        logq_tot = np.log(p_om) + np.log(p_hrd) + logq_zw
        vol_tot = (om_hi - om_lo) * (hrd_hi - hrd_lo) * vol_zw

    # Evaluate exact likelihood (batched SN DGEMM)
    c_bao = np.zeros(n_samples); c_rsd = np.zeros(n_samples)
    R_sn = np.zeros((n_samples, ss_lk.lk_u.sn_n))
    ok = (om_s >= om_lo) & (om_s <= om_hi) & (hrd_s >= hrd_lo) & (hrd_s <= hrd_hi)
    if use_rsd:
        ok &= (s8_s >= s_lo) & (s8_s <= s_hi)
    wb, h = 0.02237, 0.70
    DH0 = C_KM_S / (100.0 * h)
    for k in range(n_samples):
        if not ok[k]: continue
        Om = float(om_s[k]); hrd = float(hrd_s[k]); zd = float(z_s[k]); wv = float(w_s[k])
        wc = Om * h ** 2 - wb - MNU_DEFAULT / 93.14
        if wc < 0.03 or wc > 0.30 or (1.0 - Om - OMEGA_R_REL / h ** 2) <= 0.05:
            ok[k] = False; continue
        if model == 'abrupt' and zd < ss_lk.z_low[-1]:
            z_g = np.unique(np.concatenate([ss_lk.z_low, [zd - 1e-6, zd + 1e-6]]))
            a_g = 1.0 / (1.0 + z_g); dz_g = np.diff(z_g)
        else:
            z_g, a_g, dz_g = ss_lk.z_low, ss_lk.a_low, ss_lk.dz_low
        _, _, _, _, E2_low = eval_E2(a_g, wb, wc, h, model=model, z_dag=zd, width=wv)
        if np.any(E2_low <= 1e-6) or not np.all(np.isfinite(E2_low)):
            ok[k] = False; continue
        E_low = np.sqrt(E2_low); invE = 1.0 / E_low
        chi_low = np.concatenate([[0.0], np.cumsum(0.5 * (invE[:-1] + invE[1:]) * dz_g)])
        rd = hrd / (100.0 * h)
        chi_b = np.interp(ss_lk.lk_u.bao_z, z_g, chi_low)
        E_b = np.interp(ss_lk.lk_u.bao_z, z_g, E_low)
        DM_b, DH_b = DH0 * chi_b, DH0 / E_b
        bp = np.empty(len(ss_lk.lk_u.bao_z))
        for j, q in enumerate(ss_lk.lk_u.bao_type):
            if q == 'DM_over_rs': bp[j] = DM_b[j] / rd
            elif q == 'DH_over_rs': bp[j] = DH_b[j] / rd
            else: bp[j] = (ss_lk.lk_u.bao_z[j] * DM_b[j] ** 2 * DH_b[j]) ** (1.0 / 3.0) / rd
        rb = bp - ss_lk.lk_u.bao_obs
        c_bao[k] = float(rb @ ss_lk.lk_u.bao_inv @ rb)
        chi_s = np.interp(ss_lk.lk_u.sn_zHD, z_g, chi_low)
        mu = 5.0 * np.log10((1.0 + ss_lk.lk_u.sn_zHEL) * DH0 * chi_s) + 25.0
        R_sn[k] = ss_lk.lk_u.sn_mb - mu
        if use_rsd:
            cr, _, _ = ss_lk.chi2_rsd(wb, wc, h, model=model, z_dag=zd, width=wv, fast=True, sigma8_override=float(s8_s[k]))
            if cr > 1e8:
                ok[k] = False; continue
            c_rsd[k] = cr

    logL = np.full(n_samples, -np.inf)
    if np.any(ok):
        Rv = R_sn[ok]
        c_sn = np.einsum('ij,ij->i', Rv @ ss_lk.lk_u.sn_M, Rv)
        logL[ok] = -0.5 * (c_bao[ok] + c_sn + c_rsd[ok])
    lw = logL - logq_tot - math.log(vol_tot)
    logZ_is = float(logsumexp(lw) - math.log(n_samples))
    w_norm = np.exp(lw - logsumexp(lw))
    ess = float(1.0 / np.sum(w_norm ** 2))
    se_is = float(math.sqrt(max(1.0 / ess - 1.0 / n_samples, 0.0)))
    return {'logZ_is': logZ_is, 'se_is': se_is, 'ess': ess, 'n_samples': n_samples,
            'diff_vs_quad': float(logZ_is - quad_res['logZ'])}


# ==============================================================================
# Converged Slice-Sampling Nested Sampler (replaces biased n_mcmc=9 RWMH)
# ==============================================================================

def nested_sample_slice(loglike_fn, bounds, n_live=300, tol_dlogz=0.02, n_slices=None, seed=42, max_iter=30000):
    """Converged Skilling nested sampling using covariance-whitened random-direction slice sampling."""
    rng = np.random.default_rng(seed)
    ndim = len(bounds)
    if n_slices is None:
        n_slices = max(2 * ndim, 6)
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)
    span = hi - lo

    u_live = rng.uniform(0.0, 1.0, size=(n_live, ndim))
    logl_live = np.array([loglike_fn(lo + span * u) for u in u_live], dtype=float)
    for i in range(n_live):
        tries = 0
        while logl_live[i] < -1e8 and tries < 200:
            u = rng.uniform(0.0, 1.0, size=ndim)
            lv = loglike_fn(lo + span * u)
            if lv > -1e8:
                u_live[i] = u; logl_live[i] = lv
            tries += 1

    dead_u, dead_logl, dead_logw = [], [], []
    logZ = -np.inf
    chol_u = np.eye(ndim) * 0.3
    log_X_prev = 0.0
    n_evals = n_live
    for it in range(1, max_iter + 1):
        idx_min = int(np.argmin(logl_live))
        L_star = float(logl_live[idx_min])
        u_star = u_live[idx_min].copy()
        log_X_curr = -it / float(n_live)
        log_w = log_X_prev + math.log(-math.expm1(log_X_curr - log_X_prev))
        log_X_prev = log_X_curr

        dead_u.append(lo + span * u_star)
        dead_logl.append(L_star)
        dead_logw.append(log_w)
        logZ = float(np.logaddexp(logZ, L_star + log_w))

        if it % 20 == 0:
            c = np.atleast_2d(np.cov(u_live, rowvar=False)) + 1e-8 * np.eye(ndim)
            try:
                chol_u = np.linalg.cholesky(c)
            except np.linalg.LinAlgError:
                chol_u = np.diag(np.sqrt(np.maximum(np.diag(c), 1e-8)))

        pick = int(rng.integers(0, n_live))
        while pick == idx_min:
            pick = int(rng.integers(0, n_live))
        u_cur = u_live[pick].copy()
        L_cur = float(logl_live[pick])

        for _ in range(n_slices):
            v = rng.standard_normal(ndim)
            v /= np.linalg.norm(v)
            d = chol_u @ v
            t_min, t_max = -1e9, 1e9
            for j in range(ndim):
                if abs(d[j]) > 1e-15:
                    a_t = (0.0 - u_cur[j]) / d[j]
                    b_t = (1.0 - u_cur[j]) / d[j]
                    lo_t, hi_t = (a_t, b_t) if a_t < b_t else (b_t, a_t)
                    if lo_t > t_min: t_min = lo_t
                    if hi_t < t_max: t_max = hi_t
            w_init = 2.5
            u_r = rng.uniform()
            t_L = max(t_min, -u_r * w_init)
            t_R = min(t_max, t_L + w_init)
            for _s in range(5):
                if t_L <= t_min: break
                n_evals += 1
                try: lv = float(loglike_fn(lo + span * (u_cur + t_L * d), max_tot=-2.0 * L_star))
                except TypeError: lv = float(loglike_fn(lo + span * (u_cur + t_L * d)))
                if lv <= L_star: break
                t_L = max(t_min, t_L - w_init)
            for _s in range(5):
                if t_R >= t_max: break
                n_evals += 1
                try: lv = float(loglike_fn(lo + span * (u_cur + t_R * d), max_tot=-2.0 * L_star))
                except TypeError: lv = float(loglike_fn(lo + span * (u_cur + t_R * d)))
                if lv <= L_star: break
                t_R = min(t_max, t_R + w_init)
            for _k in range(40):
                t_p = rng.uniform(t_L, t_R)
                u_p = u_cur + t_p * d
                n_evals += 1
                try: Lp = float(loglike_fn(lo + span * u_p, max_tot=-2.0 * L_star))
                except TypeError: Lp = float(loglike_fn(lo + span * u_p))
                if Lp > L_star:
                    u_cur = u_p; L_cur = Lp
                    break
                if t_p < 0.0: t_L = t_p
                else: t_R = t_p

        u_live[idx_min] = u_cur
        logl_live[idx_min] = L_cur
        L_max_live = float(np.max(logl_live))
        dlogZ = float(np.logaddexp(logZ, L_max_live + log_X_curr) - logZ)
        if it > n_live and dlogZ < tol_dlogz:
            break

    log_w_rem = log_X_prev - math.log(n_live)
    for i in range(n_live):
        dead_u.append(lo + span * u_live[i])
        dead_logl.append(float(logl_live[i]))
        dead_logw.append(log_w_rem)
        logZ = float(np.logaddexp(logZ, float(logl_live[i]) + log_w_rem))

    dead_u = np.array(dead_u); dead_logl = np.array(dead_logl); dead_logw = np.array(dead_logw)
    lw = dead_logl + dead_logw - logZ
    weights = np.exp(np.clip(lw, -700, 0)); weights /= np.sum(weights)
    H_exact = float(np.sum(weights * (dead_logl - logZ)))
    logZ_err = float(math.sqrt(max(H_exact, 0.0) / n_live))
    i_best = int(np.argmax(dead_logl))
    qs = []
    for j in range(ndim):
        order = np.argsort(dead_u[:, j])
        vals = dead_u[order, j]
        cdf = np.cumsum(weights[order]) - 0.5 * weights[order]
        qs.append([float(v) for v in np.interp([0.15865, 0.5, 0.84135], cdf, vals)])
    return {
        'logZ': float(logZ), 'logZ_err': logZ_err, 'H_info': H_exact,
        'chi2_min': float(-2.0 * dead_logl[i_best]), 'x_best': [float(v) for v in dead_u[i_best]],
        'quantiles': qs, 'n_iter': it, 'n_evals': n_evals, 'n_live': n_live,
    }


def make_runner(ss_lk, dataset, model, z_max=6.0, width_mode='log', w_range=(0.5, 50.0), free_sigma8=True):
    """Build (loglike_fn, bounds, param_names, n_data) for nested_sample_slice or best-fit optimization."""
    use_cmb = ('CMB' in dataset)
    use_shoes = ('SH0ES' in dataset)
    use_rsd = ('RSD' in dataset)
    n_data = 13 + 1580 + (3 if use_cmb else 0) + (4 if use_rsd else 0)

    if use_cmb:
        bounds = [(0.0210, 0.0238), (0.105, 0.135), (0.60, 0.82)]
        names = ['wb', 'wc', 'h']
    else:
        bounds = [OM_BOUNDS, HRD_BOUNDS]
        names = ['Om0', 'hrd']

    if model != 'lcdm':
        bounds.append((1.0, z_max))
        names.append('z_dag')
    if model in ('tanh', 'erf', 'sscdm'):
        if width_mode == 'log':
            bounds.append((math.log10(w_range[0]), math.log10(w_range[1])))
            names.append('log10_width')
        else:
            bounds.append((w_range[0], w_range[1]))
            names.append('width')
    if (not use_cmb) and use_rsd and free_sigma8:
        bounds.append(SIGMA8_BOUNDS)
        names.append('sigma8')

    def loglike(x, max_tot=None):
        for v, (lo, hi) in zip(x, bounds):
            if v < lo or v > hi:
                return -1e10
        idx = 0
        if use_cmb:
            wb, wc, h = float(x[0]), float(x[1]), float(x[2]); idx = 3
            hrd_ov = None
        else:
            Om0, hrd = float(x[0]), float(x[1]); idx = 2
            wb = 0.02237; h = 0.70
            wc = Om0 * h ** 2 - wb - MNU_DEFAULT / 93.14
            hrd_ov = hrd
        z_dag = float(x[idx]) if model != 'lcdm' else 2.5
        if model != 'lcdm': idx += 1
        if model in ('tanh', 'erf', 'sscdm'):
            w_raw = float(x[idx]); idx += 1
            width = (10.0 ** w_raw) if width_mode == 'log' else w_raw
        else:
            width = 5.0
        sig8_ov = float(x[idx]) if ((not use_cmb) and use_rsd and free_sigma8) else None

        cc, cb, cs = ss_lk.chi2_bg_and_cmb(wb, wc, h, model=model, z_dag=z_dag, width=width,
                                           use_cmb=use_cmb, use_shoes=use_shoes,
                                           hrd_override=hrd_ov, max_tot=max_tot)
        if cc > 1e8 or cb > 1e8 or cs > 1e8:
            return -1e10
        tot = cc + cb + cs
        if use_rsd:
            cr, _, _ = ss_lk.chi2_rsd(wb, wc, h, model=model, z_dag=z_dag, width=width,
                                      use_fd=False, sigma8_override=sig8_ov)
            if cr > 1e8:
                return -1e10
            tot += cr
        return -0.5 * tot

    return loglike, bounds, names, n_data


def polish_best_fit(ss_lk, dataset, model, starts, z_max=6.0, width_mode='log', free_sigma8=True):
    """Multi-start Nelder-Mead global best-fit polish respecting prior bounds."""
    w_rng = (1.0, 50.0) if model == 'tanh' else (0.5, 50.0)
    ll, bnd, names, ndata = make_runner(ss_lk, dataset, model, z_max=z_max, width_mode=width_mode,
                                        w_range=w_rng, free_sigma8=free_sigma8)
    best_f = 1e10; best_x = None
    for x0 in starts:
        rp = minimize(lambda u: -2.0 * ll(u), x0, method='Nelder-Mead',
                      options={'xatol': 1e-5, 'fatol': 1e-4, 'maxiter': 1500})
        if rp.fun < best_f:
            best_f = float(rp.fun)
            best_x = [float(v) for v in rp.x]
    return best_f, best_x, names, len(names), ndata


_WORKER_LK = {}


def _init_worker():
    """Initialize public cosmological likelihoods once per worker process."""
    lk_u = FastCosmoLikelihoods(sn_mode='pp1580_unanch')
    lk_mb = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    _WORKER_LK['lk_u'] = lk_u
    _WORKER_LK['lk_mb'] = lk_mb
    _WORKER_LK['ss_lk'] = SignSwitchLikelihood(lk_u, lk_mb, calibrate_rs=True, cmb_mode='Plc4D_P18')


def _get_worker_ss(calibrate_rs=True, cmb_mode='Plc4D_P18'):
    if 'lk_u' not in _WORKER_LK:
        _init_worker()
    if calibrate_rs and cmb_mode == 'Plc4D_P18':
        return _WORKER_LK['ss_lk']
    return SignSwitchLikelihood(_WORKER_LK['lk_u'], _WORKER_LK['lk_mb'],
                                calibrate_rs=calibrate_rs, cmb_mode=cmb_mode)


def _run_matrix_entry(args):
    """Run coarse+fine direct quadrature and multi-start best-fit polish for one (dataset, model)."""
    ds, m, f_ref_lcdm = args
    ss_lk = _get_worker_ss(calibrate_rs=True, cmb_mode='Plc4D_P18')
    use_cmb = ('CMB' in ds)
    use_shoes = ('SH0ES' in ds)
    use_rsd = ('RSD' in ds)

    if not use_cmb:
        q_c = compute_evidence_nocmb_quad(ss_lk, m, use_rsd=use_rsd, free_sigma8=True,
                                          z_max=6.0, width_mode='log', level='coarse')
        q_f = compute_evidence_nocmb_quad(ss_lk, m, use_rsd=use_rsd, free_sigma8=True,
                                          z_max=6.0, width_mode='log', level='fine')
        quad_err = abs(q_f['logZ'] - q_c['logZ'])
        if m == 'lcdm':
            starts = [[0.304, 10100.0] + ([0.855] if use_rsd else [])]
        elif m == 'abrupt':
            starts = [
                [0.304, 10100.0, 2.5] + ([0.855] if use_rsd else []),
                [0.304, 10100.0, 3.8] + ([0.855] if use_rsd else []),
                [0.304, 10100.0, 2.0] + ([0.855] if use_rsd else []),
            ]
        else:
            w0_low = 0.28 if m == 'tanh' else (0.51 if m == 'erf' else 0.15)
            starts = [
                [0.344, 9975.0, 1.46, w0_low] + ([0.827] if use_rsd else []),
                [0.305, 10100.0, 3.5, 0.8] + ([0.855] if use_rsd else []),
            ]
        chi2_min, x_best, names, k, ndata = polish_best_fit(
            ss_lk, ds, m, starts, z_max=6.0, width_mode='log', free_sigma8=True,
        )
        Om_b, hrd_b = x_best[0], x_best[1]
        zd_b = x_best[2] if m != 'lcdm' else 2.5
        w_b = (10.0 ** x_best[3]) if m in ('tanh', 'erf', 'sscdm') else 5.0
        s8_b = x_best[-1] if use_rsd else None
        wb_t, h_t = 0.02237, 0.70
        wc_t = Om_b * h_t ** 2 - wb_t - MNU_DEFAULT / 93.14
        _, cb_b, cs_b = ss_lk.chi2_bg_and_cmb(wb_t, wc_t, h_t, model=m, z_dag=zd_b, width=w_b,
                                              use_cmb=False, use_shoes=False, hrd_override=hrd_b)
        if use_rsd:
            cr_b, sig8_b, S8_b = ss_lk.chi2_rsd(wb_t, wc_t, h_t, model=m, z_dag=zd_b, width=w_b,
                                                fast=False, sigma8_override=s8_b)
        else:
            cr_b, sig8_b, S8_b, _ = ss_lk.chi2_rsd_profile_sigma8(Om_b, model=m, z_dag=zd_b, width=w_b, fast=False)
        entry = {
            'logZ': float(q_f['logZ']),
            'logZ_coarse': float(q_c['logZ']),
            'logZ_err': float(max(quad_err, 1e-4)),
            'chi2_min': float(chi2_min),
            'x_best': x_best,
            'quantiles': q_f['quantiles'],
            'Om0_best': float(Om_b),
            'hrd_best': float(hrd_b),
            'sigma8_best': float(sig8_b),
            'S8_best': float(S8_b),
            'chi2_parts': {'cmb': 0.0, 'bao': cb_b, 'sn': cs_b, 'rsd': cr_b},
            'names': names, 'k': k, 'n_data': ndata,
            'free_sigma8': bool(use_rsd),
        }
    else:
        q_c = compute_evidence_cmb_quad(ss_lk, m, use_shoes=use_shoes, use_rsd=use_rsd,
                                        z_max=6.0, width_mode='log', level='coarse', n_gh=3, f_ref_lcdm=f_ref_lcdm)
        q_f = compute_evidence_cmb_quad(ss_lk, m, use_shoes=use_shoes, use_rsd=use_rsd,
                                        z_max=6.0, width_mode='log', level='fine', n_gh=3, f_ref_lcdm=f_ref_lcdm)
        quad_err = abs(q_f['logZ'] - q_c['logZ'])
        starts = [q_f['x_grid_best']]
        if m == 'abrupt':
            starts.append([0.02237, 0.1200, 0.690, 2.55])
            starts.append([0.02237, 0.1200, 0.688, 2.85])
        elif m in ('tanh', 'erf', 'sscdm'):
            starts.append([0.02237, 0.1200, 0.692, 2.6, 0.4])
            starts.append([0.02237, 0.1200, 0.688, 2.9, 1.3])
        chi2_min, x_best, names, k, ndata = polish_best_fit(
            ss_lk, ds, m, starts, z_max=6.0, width_mode='log', free_sigma8=False,
        )
        wb_b, wc_b, h_b = x_best[0], x_best[1], x_best[2]
        zd_b = x_best[3] if m != 'lcdm' else 2.5
        w_b = (10.0 ** x_best[4]) if m in ('tanh', 'erf', 'sscdm') else 5.0
        cc_b, cb_b, cs_b = ss_lk.chi2_bg_and_cmb(wb_b, wc_b, h_b, model=m, z_dag=zd_b, width=w_b,
                                                 use_cmb=True, use_shoes=use_shoes)
        cr_b, sig8_b, S8_b = ss_lk.chi2_rsd(wb_b, wc_b, h_b, model=m, z_dag=zd_b, width=w_b, fast=False)
        entry = {
            'logZ': float(q_f['logZ']),
            'logZ_coarse': float(q_c['logZ']),
            'logZ_err': float(max(quad_err, 1e-4)),
            'chi2_min': float(chi2_min),
            'x_best': x_best,
            'quantiles': q_f['quantiles'],
            'H0_q': q_f['H0_q'],
            'H0_best': float(h_b * 100.0),
            'S8_best': float(S8_b),
            'sigma8_best': float(sig8_b),
            'Om0_best': float((wb_b + wc_b + MNU_DEFAULT / 93.14) / h_b ** 2),
            'chi2_parts': {'cmb': cc_b, 'bao': cb_b, 'sn': cs_b, 'rsd': cr_b},
            'names': names, 'k': k, 'n_data': ndata,
        }

    keep_q = q_f if ds in ('DESI_PP_RSD', 'CMB_DESI_PP_RSD', 'CMB_DESI_PP_SH0ES_RSD') else None
    return ds, m, entry, keep_q, float(ss_lk.min_chi2_sn)


def _run_cmb_audit_variant(args):
    """Evaluate one compressed-CMB calibration/covariance variant on CMB_DESI_PP_RSD and CMB_DESI_PP_SH0ES_RSD."""
    tag, cal_rs, cmb_mode, models_rsd, models_shoes = args
    ss_v = _get_worker_ss(calibrate_rs=cal_rs, cmb_mode=cmb_mode)
    out = {'tag': tag, 'calibrate_rs': cal_rs, 'cmb_mode': cmb_mode, 'CMB_DESI_PP_RSD': {}, 'CMB_DESI_PP_SH0ES_RSD': {}}
    for ds, mods in [('CMB_DESI_PP_RSD', models_rsd), ('CMB_DESI_PP_SH0ES_RSD', models_shoes)]:
        use_shoes = ('SH0ES' in ds)
        ref_z = ref_c = None
        for m in mods:
            qc = compute_evidence_cmb_quad(ss_v, m, use_shoes=use_shoes, use_rsd=True,
                                           z_max=6.0, width_mode='log', level='coarse', n_gh=3, f_ref_lcdm=ref_c)
            qf = compute_evidence_cmb_quad(ss_v, m, use_shoes=use_shoes, use_rsd=True,
                                           z_max=6.0, width_mode='log', level='fine', n_gh=3, f_ref_lcdm=ref_c)
            starts = [qf['x_grid_best']]
            if m == 'abrupt':
                starts.append([0.02237, 0.1200, 0.690, 2.55])
            elif m in ('tanh', 'erf', 'sscdm'):
                starts.append([0.02237, 0.1200, 0.692, 2.6, 0.4])
            c2, xb, _, k, ndata = polish_best_fit(ss_v, ds, m, starts, z_max=6.0, width_mode='log', free_sigma8=False)
            if m == 'lcdm':
                ref_z = qf['logZ']; ref_c = c2
            dc2 = float(c2 - ref_c)
            dk = k - 3
            out[ds][m] = {
                'logZ': float(qf['logZ']),
                'logZ_err': float(max(abs(qf['logZ'] - qc['logZ']), 1e-4)),
                'dlogZ': float(qf['logZ'] - ref_z),
                'chi2_min': float(c2),
                'dchi2': dc2,
                'dAIC': float(dc2 + 2.0 * dk),
                'dBIC': float(dc2 + math.log(ndata) * dk),
                'H0_best': float(xb[2] * 100.0),
                'z_dag_q': qf['quantiles'][3] if m != 'lcdm' else None,
            }
    return tag, out, float(ss_v.min_chi2_sn)


def _run_prior_task(args):
    """Run coarse+fine direct quadrature for one prior-sensitivity configuration on CMB_DESI_PP_RSD."""
    key, m, z_max, wm, refZ, refC, refErr = args
    ss_lk = _get_worker_ss(calibrate_rs=True, cmb_mode='Plc4D_P18')
    qc = compute_evidence_cmb_quad(ss_lk, m, use_shoes=False, use_rsd=True,
                                   z_max=z_max, width_mode=wm if wm != 'none' else 'log',
                                   level='coarse', n_gh=3, f_ref_lcdm=refC)
    qf = compute_evidence_cmb_quad(ss_lk, m, use_shoes=False, use_rsd=True,
                                   z_max=z_max, width_mode=wm if wm != 'none' else 'log',
                                   level='fine', n_gh=3, f_ref_lcdm=refC)
    err = max(abs(qf['logZ'] - qc['logZ']), 1e-4)
    names = ['wb', 'wc', 'h', 'z_dag'] if m == 'abrupt' else ['wb', 'wc', 'h', 'z_dag', 'log10_width' if wm == 'log' else 'width']
    res = {
        'logZ': float(qf['logZ']), 'logZ_coarse': float(qc['logZ']), 'logZ_err': float(err),
        'dlogZ': float(qf['logZ'] - refZ), 'dlogZ_err': float(math.hypot(err, refErr)),
        'chi2_min': float(qf['chi2_grid_min']), 'quantiles': qf['quantiles'],
        'z_max': float(z_max), 'width_mode': wm, 'names': names,
    }
    return key, res, float(ss_lk.min_chi2_sn)


def _run_is_task(args):
    """Run one independent full-dimensional Student-t Monte Carlo IS verification."""
    ds_is, m, q_f, n_samples, seed = args
    ss_lk = _get_worker_ss(calibrate_rs=True, cmb_mode='Plc4D_P18')
    if ds_is == 'DESI_PP_RSD':
        isr = verify_is_nocmb(ss_lk, m, q_f, use_rsd=True, n_samples=n_samples, seed=seed)
    else:
        isr = verify_is_cmb(ss_lk, m, q_f, use_shoes=('SH0ES' in ds_is), use_rsd=True, n_samples=n_samples, seed=seed)
    return ds_is, m, isr


def _run_ns_task(args):
    """Run one converged covariance-whitened slice-sampling nested sampler cross-check."""
    m_ns, sd_ns, quad_logZ = args
    ss_lk = _get_worker_ss(calibrate_rs=True, cmb_mode='Plc4D_P18')
    ll_ns, bnd_ns, _, _ = make_runner(ss_lk, 'CMB_DESI_PP_RSD', m_ns, z_max=6.0, width_mode='log')
    res_ns = nested_sample_slice(ll_ns, bnd_ns, n_live=250, tol_dlogz=0.02, n_slices=6, seed=sd_ns)
    out = {
        'n_live': res_ns['n_live'], 'logZ': res_ns['logZ'], 'logZ_err': res_ns['logZ_err'],
        'chi2_min': res_ns['chi2_min'], 'n_iter': res_ns['n_iter'], 'n_evals': res_ns['n_evals'],
        'diff_vs_quad': float(res_ns['logZ'] - quad_logZ),
    }
    return m_ns, out, float(ss_lk.min_chi2_sn)


def main():
    t0 = time.time()
    n_workers = max(1, int(os.environ.get('PC013439_WORKERS', '2')))
    lk_u = FastCosmoLikelihoods(sn_mode='pp1580_unanch')
    lk_mb = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    ss_lk = SignSwitchLikelihood(lk_u, lk_mb, calibrate_rs=True, cmb_mode='Plc4D_P18')
    min_chi2_sn_global = np.inf

    # Startup self-check: verify Planck 2018 fiducial 100*theta_* calibration & scalar/batch agreement
    th_uncal, rs_uncal, chi_fid, zs_fid, rd_fid = ss_lk.eval_cmb_quantities(0.02237, 0.1200, 0.6736, calibrate_rs=False)
    th_cal, rs_cal, _, _, _ = ss_lk.eval_cmb_quantities(0.02237, 0.1200, 0.6736, calibrate_rs=True)
    cc_fid, cb_fid, cs_fid = ss_lk.chi2_bg_and_cmb(0.02237, 0.1200, 0.6736, model='lcdm', use_cmb=True)
    cr_fid, _, _ = ss_lk.chi2_rsd(0.02237, 0.1200, 0.6736, model='lcdm', fast=True)
    c_vec_fid = float(ss_lk.batch_chi2_cmb_vec(np.array([[0.02237, 0.1200, 0.6736]]), 'lcdm', 2.5, 5.0, use_shoes=False, use_rsd=True)[0])
    assert abs(th_cal - 1.04110) < 1e-8, f"Calibration failed: 100*theta_*={th_cal}"
    assert abs(cc_fid) < 1e-10, f"Non-zero CMB chi2 at Planck18 fiducial: {cc_fid}"
    assert abs((cc_fid + cb_fid + cs_fid + cr_fid) - c_vec_fid) < 1e-8, f"Scalar vs batch mismatch: {cc_fid+cb_fid+cs_fid+cr_fid} vs {c_vec_fid}"
    print(f"Ref Planck18: D0={D0_REF:.4f}, S8={S8_REF:.4f} | workers={n_workers}", flush=True)
    print(f"CMB fiducial (0.02237, 0.1200, 67.36): uncal 100*theta_*={th_uncal:.6f} (r_*={rs_uncal:.4f} Mpc) "
          f"-> cal 100*theta_*={th_cal:.6f} (r_*={rs_cal:.4f} Mpc, RS_CAL={RS_PLANCK18_CAL:.8f}, chi2_cmb={cc_fid:.2e})", flush=True)

    results = {
        'S8_REF': S8_REF,
        'cmb_calibration': {
            'fiducial_params': {'wb': 0.02237, 'wc': 0.1200, 'H0': 67.36},
            'z_star': zs_fid, 'chi_star_mpc': chi_fid, 'r_d_mpc': rd_fid,
            'uncal_rs_star_mpc': rs_uncal, 'uncal_100theta_star': th_uncal,
            'cal_rs_star_mpc': rs_cal, 'cal_100theta_star': th_cal,
            'RS_PLANCK18_CAL': float(RS_PLANCK18_CAL),
            'p18_obs': lk_u.p18_obs.tolist(),
            'p18_cov': lk_u.p18_cov.tolist(),
            'p18_std': np.sqrt(np.diag(lk_u.p18_cov)).tolist(),
            'p18_corr': (lk_u.p18_cov / np.outer(np.sqrt(np.diag(lk_u.p18_cov)), np.sqrt(np.diag(lk_u.p18_cov)))).tolist(),
        },
        'datasets': {},
        'no_cmb_amplitude_audit': {},
        'cmb_calibration_audit': {},
        'prior_sensitivity': {},
        'fd_comparison': [],
        'profile_2d': {},
        'convergence': {},
    }

    models = ['lcdm', 'abrupt', 'tanh', 'erf', 'sscdm']
    datasets = [
        'DESI_PP',
        'DESI_PP_RSD',
        'CMB_DESI_PP',
        'CMB_DESI_PP_RSD',
        'CMB_DESI_PP_SH0ES_RSD',
    ]

    saved_quad = {}
    pool = ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker) if n_workers > 1 else None
    try:
        # ==========================================================================
        # 1. Main Model Comparison Matrix (Converged Direct Conditional Quadrature)
        # ==========================================================================
        print("\n=== 1. Main Model Comparison Matrix (Recalibrated Correlated Planck 2018 PR3, z_dag in [1, 6], log10 width) ===", flush=True)
        for ds in datasets:
            t_ds = time.time()
            results['datasets'][ds] = {}
            use_cmb = ('CMB' in ds)
            use_rsd = ('RSD' in ds)
            k_base = 3 if use_cmb else (3 if use_rsd else 2)

            # Run lcdm first to obtain exact reference logZ, chi2, and cutoff
            _, _, entry_l, q_l, msn_l = _run_matrix_entry((ds, 'lcdm', None))
            min_chi2_sn_global = min(min_chi2_sn_global, msn_l)
            ref_logZ = entry_l['logZ']; ref_chi2 = entry_l['chi2_min']; ref_quad_err = entry_l['logZ_err']
            f_ref_lcdm = ref_chi2 if use_cmb else None
            entry_l['dchi2'] = 0.0; entry_l['dAIC'] = 0.0; entry_l['dBIC'] = 0.0
            entry_l['dlogZ'] = 0.0; entry_l['dlogZ_err'] = float(entry_l['logZ_err'])
            results['datasets'][ds]['lcdm'] = entry_l
            if q_l is not None:
                saved_quad[(ds, 'lcdm')] = q_l

            tasks = [(ds, m, f_ref_lcdm) for m in models[1:]]
            res_list = list(pool.map(_run_matrix_entry, tasks)) if pool is not None else [_run_matrix_entry(t) for t in tasks]
            for _, m, entry, q_f, msn in res_list:
                min_chi2_sn_global = min(min_chi2_sn_global, msn)
                entry['dchi2'] = float(entry['chi2_min'] - ref_chi2)
                entry['dAIC'] = float(entry['dchi2'] + 2.0 * (entry['k'] - k_base))
                entry['dBIC'] = float(entry['dchi2'] + math.log(entry['n_data']) * (entry['k'] - k_base))
                entry['dlogZ'] = float(entry['logZ'] - ref_logZ)
                entry['dlogZ_err'] = float(math.hypot(entry['logZ_err'], ref_quad_err))
                results['datasets'][ds][m] = entry
                if q_f is not None:
                    saved_quad[(ds, m)] = q_f

            for m in models:
                entry = results['datasets'][ds][m]
                zd_idx = 3 if use_cmb else 2
                zd_str = f"z_dag={entry['quantiles'][zd_idx][1]:.2f}[{entry['quantiles'][zd_idx][0]:.2f},{entry['quantiles'][zd_idx][2]:.2f}]" if m != 'lcdm' else ""
                if use_cmb:
                    p_str = f"H0={entry['H0_best']:.2f} S8={entry['S8_best']:.3f}"
                elif use_rsd:
                    p_str = f"Om={entry['Om0_best']:.4f} s8={entry['sigma8_best']:.3f}"
                else:
                    p_str = f"Om={entry['Om0_best']:.4f}"
                print(f"  {ds:22s} {m:6s}: dc2={entry['dchi2']:+6.2f} dAIC={entry['dAIC']:+6.2f} dBIC={entry['dBIC']:+6.2f} "
                      f"dlnZ={entry['dlogZ']:+6.3f}±{entry['dlogZ_err']:.4f} {p_str} {zd_str}", flush=True)
            print(f"  [{ds} done in {time.time() - t_ds:.1f}s]", flush=True)

        # ==========================================================================
        # 2. No-CMB Amplitude & h-Sensitivity Audit (Review Round 1 Point 1)
        # ==========================================================================
        print("\n=== 2. No-CMB Amplitude & h-Sensitivity Audit (Review Round 1 Point 1) ===", flush=True)
        fixed_as_at_bg = {}
        for m in ['lcdm', 'tanh', 'erf', 'sscdm']:
            ebg = results['datasets']['DESI_PP'][m]
            Om_b = ebg['Om0_best']
            zd_b = ebg['x_best'][2] if m != 'lcdm' else 2.5
            w_b = (10.0 ** ebg['x_best'][3]) if m in ('tanh', 'erf', 'sscdm') else 5.0
            wb_t, h_t = 0.02237, 0.70
            wc_t = Om_b * h_t ** 2 - wb_t - MNU_DEFAULT / 93.14
            cr_fix, s8_fix, S8_fix = ss_lk.chi2_rsd(wb_t, wc_t, h_t, model=m, z_dag=zd_b, width=w_b, fast=False)
            cr_free, s8_free, S8_free, _ = ss_lk.chi2_rsd_profile_sigma8(Om_b, model=m, z_dag=zd_b, width=w_b, fast=False)
            fixed_as_at_bg[m] = {
                'Om0_bg': Om_b, 'sigma8_fixed_As_h070': s8_fix, 'S8_fixed_As_h070': S8_fix,
                'chi2_rsd_fixed_As_h070': cr_fix,
                'sigma8_free': s8_free, 'S8_free': S8_free, 'chi2_rsd_free': cr_free,
            }
            print(f"  DESI_PP best-fit {m:6s} (Om={Om_b:.4f}): fixed-As(h=0.70) s8={s8_fix:.4f} c2_rsd={cr_fix:5.2f} | "
                  f"free-s8 s8={s8_free:.4f} c2_rsd={cr_free:.2f}", flush=True)

        h_sweep = []
        for h_fix in [0.67, 0.68, 0.69, 0.70, 0.71, 0.72, 0.73]:
            def _obj_fix(x, mod):
                Om, hrd = x[0], x[1]
                wb = 0.02237; wc = Om * h_fix ** 2 - wb - MNU_DEFAULT / 93.14
                zd = x[2] if mod != 'lcdm' else 2.5
                w = (10.0 ** x[3]) if mod != 'lcdm' else 5.0
                if Om < 0.20 or Om > 0.45 or hrd < 9000 or hrd > 11200: return 1e10
                if mod != 'lcdm' and (zd < 1.0 or zd > 6.0 or w < 0.5 or w > 50.0): return 1e10
                _, cb, cs = ss_lk.chi2_bg_and_cmb(wb, wc, h_fix, model=mod, z_dag=zd, width=w, use_cmb=False, hrd_override=hrd)
                cr, _, _ = ss_lk.chi2_rsd(wb, wc, h_fix, model=mod, z_dag=zd, width=w, fast=True)
                return cb + cs + cr
            rl = minimize(_obj_fix, [0.304, 10100.0], args=('lcdm',), method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-4})
            re1 = minimize(_obj_fix, [0.335, 9990.0, 1.6, 0.45], args=('erf',), method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-4, 'maxiter': 1500})
            re2 = minimize(_obj_fix, [0.306, 10090.0, 3.8, 0.4], args=('erf',), method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-4, 'maxiter': 1500})
            re = re1 if re1.fun < re2.fun else re2
            row = {
                'h': h_fix, 'chi2_lcdm': float(rl.fun), 'Om_lcdm': float(rl.x[0]),
                'chi2_erf': float(re.fun), 'Om_erf': float(re.x[0]),
                'z_dag_erf': float(re.x[2]), 'log10_eta_erf': float(re.x[3]),
                'dchi2_erf': float(re.fun - rl.fun),
            }
            h_sweep.append(row)
            print(f"  Fixed-As h={h_fix:.2f}: lcdm={rl.fun:.3f} (Om={rl.x[0]:.4f}), erf={re.fun:.3f} (Om={re.x[0]:.4f}, zd={re.x[2]:.2f}), dchi2={re.fun - rl.fun:+.3f}", flush=True)

        free_invariance = {}
        for hf in [0.67, 0.70, 0.73]:
            ql = compute_evidence_nocmb_quad(ss_lk, 'lcdm', use_rsd=True, free_sigma8=True, level='fine', h_fix=hf)
            qe = compute_evidence_nocmb_quad(ss_lk, 'erf', use_rsd=True, free_sigma8=True, level='coarse', h_fix=hf)
            free_invariance[f'h_{hf:.2f}'] = {'logZ_lcdm': ql['logZ'], 'logZ_erf': qe['logZ'], 'dlogZ_erf': qe['logZ'] - ql['logZ']}
            print(f"  Free-s8 full integral (h={hf:.2f}): dlogZ_erf={qe['logZ'] - ql['logZ']:+.5f}", flush=True)
        for tag, s_lo, s_hi, lp in [('flat_0.4_1.2', 0.4, 1.2, False), ('flat_0.5_1.2', 0.5, 1.2, False), ('log_0.4_1.2', 0.4, 1.2, True)]:
            ql = compute_evidence_nocmb_quad(ss_lk, 'lcdm', use_rsd=True, free_sigma8=True, level='fine', s_lo=s_lo, s_hi=s_hi, log_s8=lp)
            qe = compute_evidence_nocmb_quad(ss_lk, 'erf', use_rsd=True, free_sigma8=True, level='coarse', s_lo=s_lo, s_hi=s_hi, log_s8=lp)
            free_invariance[f'prior_{tag}'] = {'logZ_lcdm': ql['logZ'], 'logZ_erf': qe['logZ'], 'dlogZ_erf': qe['logZ'] - ql['logZ']}
            print(f"  Free-s8 prior {tag:12s}: dlogZ_erf={qe['logZ'] - ql['logZ']:+.5f}", flush=True)

        # (d) CMB+RSD Planck A_s prior marginalization sanity check (sigma(ln A_s)=0.014 -> +-0.7% in sigma8)
        ql_as = compute_evidence_cmb_quad(ss_lk, 'lcdm', use_shoes=False, use_rsd=True, level='fine', n_gh=5, sigma_lna_s=0.014)
        qa_as = compute_evidence_cmb_quad(ss_lk, 'abrupt', use_shoes=False, use_rsd=True, level='fine', n_gh=3,
                                          f_ref_lcdm=ql_as['chi2_grid_min'], sigma_lna_s=0.014)
        qe_as = compute_evidence_cmb_quad(ss_lk, 'erf', use_shoes=False, use_rsd=True, level='coarse', n_gh=3,
                                          f_ref_lcdm=ql_as['chi2_grid_min'], sigma_lna_s=0.014)
        cmb_as_check = {
            'sigma_lnAs': 0.014,
            'dlogZ_abrupt_fixedAs': results['datasets']['CMB_DESI_PP_RSD']['abrupt']['dlogZ'],
            'dlogZ_abrupt_margAs': qa_as['logZ'] - ql_as['logZ'],
            'dlogZ_erf_fixedAs': results['datasets']['CMB_DESI_PP_RSD']['erf']['dlogZ'],
            'dlogZ_erf_margAs': qe_as['logZ'] - ql_as['logZ'],
        }
        print(f"  CMB+RSD Planck A_s marg (0.7% s8): abrupt dlnZ {cmb_as_check['dlogZ_abrupt_fixedAs']:+.4f} -> {cmb_as_check['dlogZ_abrupt_margAs']:+.4f}, "
              f"erf {cmb_as_check['dlogZ_erf_fixedAs']:+.4f} -> {cmb_as_check['dlogZ_erf_margAs']:+.4f}", flush=True)

        results['no_cmb_amplitude_audit'] = {
            'fixed_as_at_bg_bestfit': fixed_as_at_bg,
            'fixed_as_h_sweep_erf': h_sweep,
            'free_sigma8_invariance': free_invariance,
            'cmb_rsd_planck_As_marginalization_check': cmb_as_check,
        }

        # ==========================================================================
        # 2b. Compressed-CMB Calibration & Covariance Audit (Review Round 2 Point 1)
        # ==========================================================================
        print("\n=== 2b. Compressed-CMB Calibration & Covariance Audit (Review Round 2 Point 1) ===", flush=True)
        t_aud = time.time()
        audit_specs = [
            ('uncal_diag',      False, 'Plc4D_P18_diag',     ['lcdm', 'abrupt', 'erf'], ['lcdm', 'abrupt']),
            ('cal_diag',        True,  'Plc4D_P18_diag',     ['lcdm', 'abrupt', 'tanh', 'erf', 'sscdm'], ['lcdm', 'abrupt', 'erf']),
            ('cal_plc4_corr',   True,  'Plc4D_P18_plc4corr', ['lcdm', 'abrupt', 'erf'], ['lcdm', 'abrupt']),
            ('cal_p18_chain',   True,  'Plc4D_P18_chain',    ['lcdm', 'abrupt', 'erf'], ['lcdm', 'abrupt']),
            ('cal_p18_nolens',  True,  'Plc4D_P18_nolens',   ['lcdm', 'abrupt', 'erf'], ['lcdm', 'abrupt']),
            ('cal_desi_pr4',    True,  'DESI_PR4',           ['lcdm', 'abrupt', 'erf'], ['lcdm', 'abrupt']),
        ]
        # Store primary cal_p18_corr directly from Section 1
        results['cmb_calibration_audit']['cal_p18_corr'] = {
            'tag': 'cal_p18_corr', 'calibrate_rs': True, 'cmb_mode': 'Plc4D_P18',
            'CMB_DESI_PP_RSD': {m: {k: results['datasets']['CMB_DESI_PP_RSD'][m][k]
                                    for k in ('logZ', 'logZ_err', 'dlogZ', 'chi2_min', 'dchi2', 'dAIC', 'dBIC', 'H0_best')}
                                for m in models},
            'CMB_DESI_PP_SH0ES_RSD': {m: {k: results['datasets']['CMB_DESI_PP_SH0ES_RSD'][m][k]
                                          for k in ('logZ', 'logZ_err', 'dlogZ', 'chi2_min', 'dchi2', 'dAIC', 'dBIC', 'H0_best')}
                                      for m in models},
        }
        aud_res = list(pool.map(_run_cmb_audit_variant, audit_specs)) if pool is not None else [_run_cmb_audit_variant(s) for s in audit_specs]
        for tag, out, msn in aud_res:
            min_chi2_sn_global = min(min_chi2_sn_global, msn)
            results['cmb_calibration_audit'][tag] = out
            ra = out['CMB_DESI_PP_RSD']['abrupt']
            re = out['CMB_DESI_PP_RSD']['erf']
            sa = out['CMB_DESI_PP_SH0ES_RSD']['abrupt']
            print(f"  {tag:16s}: abrupt dlnZ={ra['dlogZ']:+.3f} dchi2={ra['dchi2']:+.2f} dBIC={ra['dBIC']:+.2f} | "
                  f"erf dlnZ={re['dlogZ']:+.3f} | SH0ES abrupt={sa['dlogZ']:+.3f} dBIC={sa['dBIC']:+.2f}", flush=True)
        print(f"  [CMB audit done in {time.time() - t_aud:.1f}s]", flush=True)

        # ==========================================================================
        # 3. Prior-Volume Sensitivity (CMB_DESI_PP_RSD, Converged Direct Quadrature)
        # ==========================================================================
        print("\n=== 3. Prior-Volume Sensitivity (CMB_DESI_PP_RSD, Converged Direct Quadrature) ===", flush=True)
        t_pr = time.time()
        refZ = results['datasets']['CMB_DESI_PP_RSD']['lcdm']['logZ']
        refC = results['datasets']['CMB_DESI_PP_RSD']['lcdm']['chi2_min']
        refErr = results['datasets']['CMB_DESI_PP_RSD']['lcdm']['logZ_err']

        prior_keys_order = []
        prior_tasks = []
        for z_max in [4.0, 6.0, 12.0]:
            key = f'abrupt_zmax{int(z_max)}'
            prior_keys_order.append((key, 'abrupt'))
            if z_max == 6.0:
                e = dict(results['datasets']['CMB_DESI_PP_RSD']['abrupt'])
                e['z_max'] = z_max; e['width_mode'] = 'none'
                results['prior_sensitivity'][key] = e
            else:
                prior_tasks.append((key, 'abrupt', z_max, 'none', refZ, refC, refErr))

        for m in ['erf', 'tanh']:
            for z_max in [4.0, 6.0, 12.0]:
                for wm in ['log', 'flat']:
                    key = f'{m}_zmax{int(z_max)}_{wm}'
                    prior_keys_order.append((key, m))
                    if z_max == 6.0 and wm == 'log':
                        e = dict(results['datasets']['CMB_DESI_PP_RSD'][m])
                        e['z_max'] = z_max; e['width_mode'] = wm
                        results['prior_sensitivity'][key] = e
                    else:
                        prior_tasks.append((key, m, z_max, wm, refZ, refC, refErr))

        pr_res = list(pool.map(_run_prior_task, prior_tasks)) if pool is not None else [_run_prior_task(t) for t in prior_tasks]
        for key, res, msn in pr_res:
            min_chi2_sn_global = min(min_chi2_sn_global, msn)
            results['prior_sensitivity'][key] = res

        for key, m in prior_keys_order:
            ps = results['prior_sensitivity'][key]
            qz = ps['quantiles'][3]
            w_str = f" w={ps['quantiles'][4][1]:.2f}[{ps['quantiles'][4][0]:.2f},{ps['quantiles'][4][2]:.2f}]" if m != 'abrupt' else ""
            print(f"  {key:18s}: dlnZ={ps['dlogZ']:+6.3f}±{ps['dlogZ_err']:.4f} z_dag={qz[1]:.2f}[{qz[0]:.2f},{qz[2]:.2f}]{w_str}", flush=True)
        print(f"  [Prior sensitivity done in {time.time() - t_pr:.1f}s]", flush=True)

        # ==========================================================================
        # 4. Regularized DE Perturbations (f_d-ON vs f_d-OFF)
        # ==========================================================================
        print("\n=== 4. f_d-ON vs f_d-OFF Sensitivity (ECDM erf & tanh, k=0.001..0.1 h/Mpc) ===", flush=True)
        wb_f, wc_f, h_f = 0.02237, 0.1200, 0.688
        c2_lcdm_rsd, _, _ = ss_lk.chi2_rsd(wb_f, wc_f, h_f, model='lcdm', fast=False)
        for model_fd in ['erf', 'tanh']:
            for zd in ([1.8, 2.5, 2.93, 4.0] if model_fd == 'erf' else [2.93]):
                for eta in ([1.0, 3.0, 6.5, 15.0, 31.6] if model_fd == 'erf' else [6.5, 31.6]):
                    g_off = solve_growth_ss(wb_f, wc_f, h_f, model=model_fd, z_dag=zd, width=eta, use_fd=False)
                    sb_off = compute_s8_fs8(g_off, wb_f, wc_f, h_f, D0_ref=D0_REF)
                    c_off = float(ss_lk.lk_u.chi2_fs8(sb_off['fs8_z'][1:]))
                    row = {'model': model_fd, 'z_dag': zd, 'eta': eta, 'chi2_rsd_off': c_off,
                           'S8_off': sb_off['S8'], 'sig8_off': sb_off['sigma8'], 'modes': {}}
                    for kk in [0.001, 0.003, 0.01, 0.1]:
                        g_on = solve_growth_ss(wb_f, wc_f, h_f, model=model_fd, z_dag=zd, width=eta, use_fd=True, k_hmpc=kk)
                        sb_on = compute_s8_fs8(g_on, wb_f, wc_f, h_f, D0_ref=D0_REF)
                        c_on = float(ss_lk.lk_u.chi2_fs8(sb_on['fs8_z'][1:]))
                        row['modes'][str(kk)] = {'S8_on': sb_on['S8'], 'dS8': sb_on['S8'] - sb_off['S8'],
                                                 'chi2_rsd_on': c_on, 'max_drho_ratio': g_on['drho_d_ratio_max']}
                    results['fd_comparison'].append(row)
                    if eta in (1.0, 6.5, 31.6):
                        mstr = " ".join(f"k={kk}:{v['dS8']:+.4f}(r={v['max_drho_ratio']:.1e})" for kk, v in row['modes'].items())
                        print(f"  {model_fd:4s} z_dag={zd:.2f} eta={eta:4.1f} OFF={sb_off['S8']:.4f} | {mstr}", flush=True)

        # ==========================================================================
        # 5. 2D Frequentist Profile Likelihood (ECDM erf, 9x8 grid -> profile_2d.npz)
        # ==========================================================================
        print("\n=== 5. 2D Profile chi2(z_dag, eta) & Conditional RSD-Only Check (ECDM erf) ===", flush=True)
        zd_grid = np.array([1.2, 1.5, 1.8, 2.1, 2.5, 2.93, 3.5, 4.5, 6.0])
        eta_grid = np.array([0.7, 1.2, 2.0, 3.5, 6.5, 12.0, 25.0, 50.0])
        prof_dist = np.zeros((len(zd_grid), len(eta_grid)))
        prof_dist_shoes = np.zeros((len(zd_grid), len(eta_grid)))
        prof_rsd_cond = np.zeros((len(zd_grid), len(eta_grid)))
        prof_s8 = np.zeros((len(zd_grid), len(eta_grid)))

        _, c2_l0, xl0, _, _ = cond_evidence_cmb(ss_lk, 'lcdm', 2.5, 5.0, use_shoes=False, use_rsd=False, n_gh=0)
        _, c2_ls, xls, _, _ = cond_evidence_cmb(ss_lk, 'lcdm', 2.5, 5.0, use_shoes=True, use_rsd=False, n_gh=0)
        print(f"  LCDM ref: dist={c2_l0:.2f} (H0={xl0[2]*100:.2f}), dist+SH0ES={c2_ls:.2f} (H0={xls[2]*100:.2f}), RSD={c2_lcdm_rsd:.2f}", flush=True)
        for i, zd in enumerate(zd_grid):
            xp0 = xl0.copy(); xps = xls.copy()
            for j, eta in enumerate(eta_grid):
                _, f0, xp0, _, _ = cond_evidence_cmb(ss_lk, 'erf', float(zd), float(eta), use_shoes=False, use_rsd=False, n_gh=0, x0=xp0)
                _, fs, xps, _, _ = cond_evidence_cmb(ss_lk, 'erf', float(zd), float(eta), use_shoes=True, use_rsd=False, n_gh=0, x0=xps)
                cr, _, s8v = ss_lk.chi2_rsd(xp0[0], xp0[1], xp0[2], model='erf', z_dag=float(zd), width=float(eta), fast=True)
                prof_dist[i, j] = f0 - c2_l0
                prof_dist_shoes[i, j] = fs - c2_ls
                prof_rsd_cond[i, j] = cr - c2_lcdm_rsd
                prof_s8[i, j] = s8v
        i0, j0 = np.unravel_index(np.argmin(prof_dist), prof_dist.shape)
        is0, js0 = np.unravel_index(np.argmin(prof_dist_shoes), prof_dist_shoes.shape)
        ir0, jr0 = np.unravel_index(np.argmin(prof_rsd_cond), prof_rsd_cond.shape)
        print(f"  Best dist (no SH0ES) : dchi2={prof_dist[i0, j0]:+.2f} at z_dag={zd_grid[i0]}, eta={eta_grid[j0]}, S8={prof_s8[i0, j0]:.3f}", flush=True)
        print(f"  Best dist (+SH0ES)   : dchi2={prof_dist_shoes[is0, js0]:+.2f} at z_dag={zd_grid[is0]}, eta={eta_grid[js0]}", flush=True)
        print(f"  Best RSD (cond.)     : dchi2={prof_rsd_cond[ir0, jr0]:+.2f} at z_dag={zd_grid[ir0]}, eta={eta_grid[jr0]}, S8={prof_s8[ir0, jr0]:.3f}", flush=True)
        results['profile_2d'] = {
            'zd_grid': zd_grid.tolist(), 'eta_grid': eta_grid.tolist(),
            'c2_lcdm_dist': float(c2_l0), 'c2_lcdm_dist_shoes': float(c2_ls), 'c2_lcdm_rsd': float(c2_lcdm_rsd),
            'best_dist': {'dchi2': float(prof_dist[i0, j0]), 'z_dag': float(zd_grid[i0]), 'eta': float(eta_grid[j0]), 'S8': float(prof_s8[i0, j0])},
            'best_dist_shoes': {'dchi2': float(prof_dist_shoes[is0, js0]), 'z_dag': float(zd_grid[is0]), 'eta': float(eta_grid[js0])},
            'best_rsd_cond': {'dchi2': float(prof_rsd_cond[ir0, jr0]), 'z_dag': float(zd_grid[ir0]), 'eta': float(eta_grid[jr0]), 'S8': float(prof_s8[ir0, jr0])},
        }
        np.savez_compressed(os.path.join(OUT_DIR, 'profile_2d.npz'),
                            zd_grid=zd_grid, eta_grid=eta_grid,
                            prof_dist=prof_dist, prof_dist_shoes=prof_dist_shoes,
                            prof_rsd_cond=prof_rsd_cond, prof_s8=prof_s8)

        # ==========================================================================
        # 6. Convergence & Independent Verification Suite
        # ==========================================================================
        print("\n=== 6. Convergence & Independent Verification Suite ===", flush=True)
        t_conv = time.time()
        conv_ev_quad = {}
        gh_chk = {}
        for ngh in [0, 3, 5, 7]:
            lz_l, _, _, _, _ = cond_evidence_cmb(ss_lk, 'lcdm', 2.5, 5.0, use_shoes=False, use_rsd=True, n_gh=ngh)
            lz_a, _, _, _, _ = cond_evidence_cmb(ss_lk, 'abrupt', 2.6, 5.0, use_shoes=False, use_rsd=True, n_gh=ngh)
            lz_e, _, _, _, _ = cond_evidence_cmb(ss_lk, 'erf', 2.93, 6.5, use_shoes=False, use_rsd=True, n_gh=ngh)
            gh_chk[f'n_gh_{ngh}'] = {'lcdm': lz_l, 'abrupt_z2.6': lz_a, 'erf_z2.93_w6.5': lz_e}
        conv_ev_quad['gh_order'] = gh_chk
        print(f"  GH order (lcdm): Lap={gh_chk['n_gh_0']['lcdm']:.6f}, GH3={gh_chk['n_gh_3']['lcdm']:.6f}, "
              f"GH5={gh_chk['n_gh_5']['lcdm']:.6f}, GH7={gh_chk['n_gh_7']['lcdm']:.6f}", flush=True)

        qa_u = compute_evidence_cmb_quad(ss_lk, 'abrupt', use_shoes=False, use_rsd=True, level='ultra', n_gh=5, f_ref_lcdm=refC)
        qe_u = compute_evidence_cmb_quad(ss_lk, 'erf', use_shoes=False, use_rsd=True, level='ultra', n_gh=3, f_ref_lcdm=refC)
        qnl_u = compute_evidence_nocmb_quad(ss_lk, 'lcdm', use_rsd=True, free_sigma8=True, level='ultra')
        qne_u = compute_evidence_nocmb_quad(ss_lk, 'erf', use_rsd=True, free_sigma8=True, level='ultra')
        conv_ev_quad['grid_refinement'] = {
            'CMB_DESI_PP_RSD_abrupt': {
                'coarse': results['datasets']['CMB_DESI_PP_RSD']['abrupt']['logZ_coarse'],
                'fine': results['datasets']['CMB_DESI_PP_RSD']['abrupt']['logZ'],
                'ultra': qa_u['logZ'],
            },
            'CMB_DESI_PP_RSD_erf': {
                'coarse': results['datasets']['CMB_DESI_PP_RSD']['erf']['logZ_coarse'],
                'fine': results['datasets']['CMB_DESI_PP_RSD']['erf']['logZ'],
                'ultra': qe_u['logZ'],
            },
            'DESI_PP_RSD_lcdm': {
                'coarse': results['datasets']['DESI_PP_RSD']['lcdm']['logZ_coarse'],
                'fine': results['datasets']['DESI_PP_RSD']['lcdm']['logZ'],
                'ultra': qnl_u['logZ'],
            },
            'DESI_PP_RSD_erf': {
                'coarse': results['datasets']['DESI_PP_RSD']['erf']['logZ_coarse'],
                'fine': results['datasets']['DESI_PP_RSD']['erf']['logZ'],
                'ultra': qne_u['logZ'],
            },
        }
        for k_g, v_g in conv_ev_quad['grid_refinement'].items():
            print(f"  Grid refine {k_g:24s}: coarse={v_g['coarse']:.5f}, fine={v_g['fine']:.5f}, ultra={v_g['ultra']:.5f} "
                  f"(|fine-ultra|={abs(v_g['fine']-v_g['ultra']):.5f})", flush=True)
        results['convergence']['quadrature_evidence'] = conv_ev_quad

        # 6b. Independent Full-Dimensional Monte Carlo Importance Sampling (parallelized across 2 workers)
        print("  Running independent full-dimensional Student-t Monte Carlo Importance Sampling...", flush=True)
        is_tasks = []
        for ds_is in ['DESI_PP_RSD', 'CMB_DESI_PP_RSD', 'CMB_DESI_PP_SH0ES_RSD']:
            for idx_m, m in enumerate(models):
                seed = (9100 + idx_m) if ds_is == 'DESI_PP_RSD' else (9200 + 10 * ('SH0ES' in ds_is) + idx_m)
                is_tasks.append((ds_is, m, saved_quad[(ds_is, m)], 4000, seed))
        is_raw = list(pool.map(_run_is_task, is_tasks)) if pool is not None else [_run_is_task(t) for t in is_tasks]
        is_map = {(ds_is, m): isr for ds_is, m, isr in is_raw}
        is_verif = {}
        for ds_is in ['DESI_PP_RSD', 'CMB_DESI_PP_RSD', 'CMB_DESI_PP_SH0ES_RSD']:
            is_verif[ds_is] = {}
            ref_is = is_map[(ds_is, 'lcdm')]['logZ_is']
            ref_se = is_map[(ds_is, 'lcdm')]['se_is']
            for m in models:
                isr = is_map[(ds_is, m)]
                isr['dlogZ_is'] = float(isr['logZ_is'] - ref_is)
                isr['dlogZ_is_se'] = float(math.hypot(isr['se_is'], ref_se)) if m != 'lcdm' else float(isr['se_is'])
                isr['dlogZ_quad'] = results['datasets'][ds_is][m]['dlogZ']
                is_verif[ds_is][m] = isr
                print(f"    IS {ds_is:22s} {m:6s}: lnZ_IS={isr['logZ_is']:.4f}±{isr['se_is']:.4f} (ESS={isr['ess']:5.0f}) "
                      f"vs quad={saved_quad[(ds_is, m)]['logZ']:.4f} (diff={isr['diff_vs_quad']:+.4f}) | "
                      f"dlnZ_IS={isr['dlogZ_is']:+.3f}±{isr['dlogZ_is_se']:.3f} vs quad={isr['dlogZ_quad']:+.3f}", flush=True)
        results['convergence']['importance_sampling'] = is_verif

        # 6c. Fast RK4 vs DOP853, distance quadrature, and ODE rtol checks
        conv_rk4 = []
        for m_t, zd_t, w_t in [('lcdm', 2.5, 5.0), ('abrupt', 2.0, 5.0), ('erf', 2.93, 6.5), ('tanh', 2.5, 40.0), ('sscdm', 2.5, 30.0)]:
            gr_d = solve_growth_ss(0.02237, 0.1200, 0.688, model=m_t, z_dag=zd_t, width=w_t, use_fd=False)
            gr_f = fast_growth_ss(0.02237, 0.1200, 0.688, model=m_t, z_dag=zd_t, width=w_t)
            conv_rk4.append({'model': m_t, 'z_dag': zd_t, 'width': w_t,
                             'rel_err_D0': float(abs(gr_f['D0'] - gr_d['D0']) / gr_d['D0']),
                             'max_err_f': float(np.max(np.abs(gr_f['f_z'] - gr_d['f_z'])))})
        results['convergence']['fast_rk4_vs_dop853'] = conv_rk4

        conv_quad = []
        for nz_fac in [1, 2, 4]:
            zg = np.unique(np.concatenate([
                np.linspace(0.0, 0.1, 25 * nz_fac),
                np.linspace(0.1, 0.5, 25 * nz_fac),
                np.linspace(0.5, lk_u.z_low_max, 40 * nz_fac),
            ]))
            s2 = SignSwitchLikelihood(lk_u, lk_mb, z_grid_low=zg, calibrate_rs=True, cmb_mode='Plc4D_P18')
            cc, cb, cs = s2.chi2_bg_and_cmb(0.02237, 0.120, 0.688, model='erf', z_dag=2.5, width=6.5, use_cmb=True)
            conv_quad.append({'n_z_low': len(zg), 'chi2_tot': cc + cb + cs, 'chi2_sn': cs, 'chi2_bao': cb})
        results['convergence']['quadrature'] = conv_quad

        conv_ode = []
        for rtol in [1e-5, 1e-7, 1e-9]:
            g_off = solve_growth_ss(0.02237, 0.120, 0.688, model='erf', z_dag=2.5, width=6.5, use_fd=False, rtol=rtol, atol=rtol * 1e-2)
            g_on = solve_growth_ss(0.02237, 0.120, 0.688, model='erf', z_dag=2.5, width=6.5, use_fd=True, k_hmpc=0.1, rtol=rtol, atol=rtol * 1e-2)
            conv_ode.append({'rtol': rtol, 'D0_off': g_off['D0'], 'D0_on': g_on['D0']})
        results['convergence']['ode'] = conv_ode

        # 6d. Converged Slice-Sampling Nested Sampler cross-check (parallelized across 2 workers)
        if '--skip-slice-ns' not in sys.argv:
            print("  Running converged slice-sampling nested sampler cross-check (CMB_DESI_PP_RSD: lcdm & abrupt)...", flush=True)
            ns_tasks = [
                ('lcdm', 777, results['datasets']['CMB_DESI_PP_RSD']['lcdm']['logZ']),
                ('abrupt', 778, results['datasets']['CMB_DESI_PP_RSD']['abrupt']['logZ']),
            ]
            ns_raw = list(pool.map(_run_ns_task, ns_tasks)) if pool is not None else [_run_ns_task(t) for t in ns_tasks]
            ns_chk = {}
            for m_ns, out_ns, msn in ns_raw:
                min_chi2_sn_global = min(min_chi2_sn_global, msn)
                ns_chk[m_ns] = out_ns
                print(f"    rslice NS ({m_ns:6s}): lnZ={out_ns['logZ']:.4f}±{out_ns['logZ_err']:.4f} "
                      f"vs quad={results['datasets']['CMB_DESI_PP_RSD'][m_ns]['logZ']:.4f} "
                      f"(diff={out_ns['diff_vs_quad']:+.4f})", flush=True)
            ns_chk['dlogZ_abrupt'] = float(ns_chk['abrupt']['logZ'] - ns_chk['lcdm']['logZ'])
            ns_chk['dlogZ_abrupt_err'] = float(math.hypot(ns_chk['abrupt']['logZ_err'], ns_chk['lcdm']['logZ_err']))
            results['convergence']['slice_nested_sampling'] = ns_chk
        print(f"  [Convergence suite done in {time.time() - t_conv:.1f}s]", flush=True)
    finally:
        if pool is not None:
            pool.shutdown(wait=True)

    min_chi2_sn_global = min(min_chi2_sn_global, float(ss_lk.min_chi2_sn))
    dt = time.time() - t0
    results['runtime_sec'] = dt
    results['min_chi2_sn_seen'] = float(min_chi2_sn_global)
    assert min_chi2_sn_global > 1300.0, f"chi2_sn dropped below floor: {min_chi2_sn_global}"
    with open(os.path.join(OUT_DIR, 'results_pc013439.json'), 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nDONE in {dt:.1f}s (min_chi2_sn_seen={min_chi2_sn_global:.2f} > 1300 floor). Saved results_pc013439.json and profile_2d.npz.", flush=True)


if __name__ == '__main__':
    main()
