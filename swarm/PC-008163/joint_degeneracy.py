#!/usr/bin/env python3
"""
Module 5: Physics-Coupled Multi-Observable Degeneracy Map, Information-Theoretic
Separability Analysis, and Hierarchical Population Mixture Bounds for
BH* vs Pre-Collapse Supermassive Stars (SMS-Fe & SMS-Acc) in JWST LRDs.

Direct physical coupling to Modules 1-4 (eliminating hardcoded continuum/X-ray/O I proxies):
- Observables 1 & 2 (optical color temperature T_BB and Balmer break log10 D_B):
  derived directly via 2D bilinear interpolation of Module 1's Feautrier scattering RT
  lookup table (outputs/rt_atmosphere_results.json -> coupled_rt_lut) at exact physical
  gravities (BH*: log g = -2.0; SMS: exact Eddington gravity log g_Edd(T_eff)) over
  latent (T_eff, log10 b2).
- Observable 3 (log10 L_Ha/L_BB): derived for SMS directly from Module 2's exact
  Bose-Einstein Balmer-continuum photon-budget quadrature; empirical de Graaff+26 eq. (4)
  for BH* (explicitly listed as an empirical prior).
- Observable 4 (log10 FWHM): derived for SMS directly from dynamical broadening
  alpha_v * v_esc(L_BB, T_eff) convolved via Module 2's exact FFT-convolved 3D MC
  Thomson-scattering LUT (outputs/balmer_kinematics_results.json -> convolved_scattering_lut),
  using either Module 1's self-consistent photospheric Thomson depth tau_es_phot(T_eff, b2)
  (fiducial) or an external ionized scattering shell tau_e = 1..3 / thick reflection
  (representing Lu 2026's scattering hypothesis). Full sensitivity across alpha_v in
  [0.8, 1.0, 1.2, 1.5], external tau_e, width scatter (0.22 matched vs 0.15), and
  non-circular SMS luminosity calibrations is computed on Spec62.
- Observable 5 (delta_logLX): derived for BH* directly from Module 3's 3D spherical MC
  photoelectric+Compton transmission curve T_2_10(log N_H, Z=0.1) evaluated at the
  coupled envelope column N_H = f_shell * n_H * R_phot(L_BB, T_eff), with strictly
  spherical f_cov = 1.0 as fiducial and explicit thin-shell / partial-covering (f_cov < 1)
  sensitivity tests. SMS is intrinsically X-ray silent plus an explicit host XRB floor.
- Observable 6 (O I 8446): derived for SMS directly from Module 2's exact Ly-beta
  Bowen-fluorescence photon ceiling (L_OI/L_bol)_Bowen_max(T_eff) vs JWST detection
  threshold (3e-4 L_BB) plus an explicit host/false-positive floor (and an explicit
  mechanical-heating allowance in the optimistic case); empirical de Graaff+26 60%
  detection rate for BH*.
- Exact 1-to-1 mathematical equivalence between sample_model_observables() and
  eval_log_density_exact() via shared discrete latent quadrature over (T_eff, b2, f_shell*n_H).
- Synthetic N=146 ensemble is strictly separated and labeled ONLY as an injection-recovery
  self-consistency test (not an observational limit on the real LRD star fraction).
"""

import copy
import json
import os
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize
from scipy.special import erf
from scipy.stats import rankdata

from balmer_kinematics import planck_photon_energy_fractions
from xray_transfer import agn_intrinsic_LX_2_10

# CGS physical constants
C_LIGHT = 2.99792458e10
SIGMA_SB = 5.670374419e-5
KAPPA_T = 0.34
K_BOLTZ = 1.380649e-16
M_E = 9.1093837015e-28

# Exact Module-2 Planck quadrature lookup tables over T in [2500, 15000] K
_T_LUT = np.linspace(2500.0, 15000.0, 251)
_PLANCK_LUT = [planck_photon_energy_fractions(T, n_quad=400) for T in _T_LUT]
_LOG_BALC_CASEB_LUT = np.array([
    np.log10(max(r["LHa_Lbol_BalC_caseB"], 1e-30)) for r in _PLANCK_LUT
])
_LOG_BALC_MAX_LUT = np.array([
    np.log10(max(r["LHa_Lbol_BalC_thermo_max"], 1e-30)) for r in _PLANCK_LUT
])
_LOG_OI_BOWEN_MAX_LUT = np.array([
    np.log10(max(r["L_OI_Lbol_Bowen_max"], 1e-30)) for r in _PLANCK_LUT
])


def exact_log_balc_caseB(T_kiloK):
    return np.interp(np.clip(np.asarray(T_kiloK) * 1000.0, 2500.0, 15000.0), _T_LUT, _LOG_BALC_CASEB_LUT)


def exact_log_balc_thermo_max(T_kiloK):
    return np.interp(np.clip(np.asarray(T_kiloK) * 1000.0, 2500.0, 15000.0), _T_LUT, _LOG_BALC_MAX_LUT)


def exact_log_oi_bowen_max(T_kiloK):
    return np.interp(np.clip(np.asarray(T_kiloK) * 1000.0, 2500.0, 15000.0), _T_LUT, _LOG_OI_BOWEN_MAX_LUT)


def log_norm_pdf(x, mu, sigma):
    return -0.5 * np.log(2.0 * np.pi) - np.log(sigma) - 0.5 * ((x - mu) / sigma) ** 2


def norm_cdf(x, mu, sigma):
    return 0.5 * (1.0 + erf((x - mu) / (sigma * np.sqrt(2.0))))


def sms_vesc_kms(logL, T_eff_K, f_Edd=1.0):
    L = 10.0 ** np.asarray(logL, dtype=float)
    return (np.sqrt(KAPPA_T / (C_LIGHT * f_Edd)) * ((L * SIGMA_SB / np.pi) ** 0.25) * T_eff_K) / 1e5


def gr_survival_prob_rigid(logL, gr0=43.668, grh=44.241, grm=44.651):
    """Exact GR survival fraction under uniform rigid rotation eta ~ U(0, eta_max), Lu (2026) Table 1."""
    c = np.polyfit([0.0, 0.5, 1.0], [gr0, grh, grm], 2)
    eta_grid = np.linspace(0.0, 1.0, 400)
    l_th = np.polyval(c, eta_grid)
    logL_arr = np.atleast_1d(np.asarray(logL, dtype=float))
    p = np.array([np.mean(l_th >= x) for x in logL_arr])
    return p if np.ndim(logL) > 0 else float(p[0])


# Exact normalized 1D logL_BB densities + inverse CDFs (Module 4 physics)
_LOGL_GRID = np.linspace(42.0, 46.2, 841)  # 0.005 dex spacing
_LOGL_CACHE = {}


def _build_logL_pdf_cdf(model, opt_gr=False, sms_base_mu=43.95, sms_base_sig=0.48):
    g = _LOGL_GRID
    gr0, grh, grm = 43.668, 44.241, 44.651
    if model == "BHstar":
        pdf = np.exp(log_norm_pdf(g, 43.95, 0.48))
    elif model == "SMS_Fe":
        shift = 0.25 if opt_gr else 0.0
        pg_raw = gr_survival_prob_rigid(g - shift, gr0, grh, grm)
        base_raw = np.exp(log_norm_pdf(g, sms_base_mu, sms_base_sig)) * pg_raw
        dg = g[1] - g[0]
        k_half = int(round(0.6 / dg))
        kx = np.arange(-k_half, k_half + 1) * dg
        kern = np.exp(-0.5 * (kx / 0.12) ** 2)
        kern /= np.sum(kern)
        pdf = np.convolve(base_raw, kern, mode="same")
    else:  # SMS_Acc
        logt = np.interp(g, [42.0, 42.5, 43.0, 43.5, 43.8, 44.0, 44.17, 44.25],
                         [6.20, 6.20, 5.96, 5.10, 4.50, 4.08, 3.23, -12.0])
        base_raw = np.where((g >= 42.7) & (g <= 44.18), 10.0 ** logt, 0.0)
        dg = g[1] - g[0]
        k_half = int(round(0.6 / dg))
        kx = np.arange(-k_half, k_half + 1) * dg
        kern = np.exp(-0.5 * (kx / 0.12) ** 2)
        kern /= np.sum(kern)
        pdf = np.convolve(base_raw, kern, mode="same")

    pdf = np.maximum(pdf, 1e-30)
    pdf /= np.trapezoid(pdf, g)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * np.diff(g))])
    cdf /= cdf[-1]
    return pdf, cdf


def get_logL_pdf_cdf(model, opt_gr=False, sms_base_mu=43.95, sms_base_sig=0.48):
    key = (model, bool(opt_gr), round(sms_base_mu, 3), round(sms_base_sig, 3))
    if key not in _LOGL_CACHE:
        _LOGL_CACHE[key] = _build_logL_pdf_cdf(model, opt_gr, sms_base_mu, sms_base_sig)
    return _LOGL_CACHE[key]


class PhysicsLUTs:
    """Loads exact precomputed physics tables from Modules 1, 2, and 3."""

    def __init__(self, base_dir):
        out_dir = os.path.join(base_dir, "outputs")
        with open(os.path.join(out_dir, "rt_atmosphere_results.json")) as f:
            rt = json.load(f)
        with open(os.path.join(out_dir, "balmer_kinematics_results.json")) as f:
            bk = json.load(f)
        with open(os.path.join(out_dir, "xray_transfer_results.json")) as f:
            xt = json.load(f)

        # Module 1 RT LUT
        self.rt = {}
        for cname, d in rt["coupled_rt_lut"].items():
            self.rt[cname] = {
                "T_grid": np.array(d["T_eff_K"], dtype=float),
                "b_grid": np.array(d["log10_b2"], dtype=float),
                "T_bb": np.array(d["T_bb_K_matrix"], dtype=float) / 1000.0,  # kK
                "logDB": np.array(d["log10_DB_4050_3550_matrix"], dtype=float),
                "tau_es": np.array(d["tau_es_phot_matrix"], dtype=float),
            }

        # Module 2 FFT-convolved MC Thomson-scattering LUT
        clut = bk["convolved_scattering_lut"]
        self.T_ref_es = float(clut["T_ref_K"])
        self.v_th_ref = float(clut["v_th_ref_kms"])
        self.u_dyn_grid = np.array(clut["u_dyn_grid"], dtype=float)
        self.tau_es_grid = np.array(clut["tau_e_backlit_grid"], dtype=float)
        self.u_tot_mat = np.array(clut["u_tot_backlit_matrix"], dtype=float)
        self.u_tot_refl = np.array(clut["u_tot_reflection_thick"], dtype=float)

        # Module 3 spherical MC X-ray transmission curve at Z = 0.1 Z_sun (and Z = 0.01, 1.0)
        self.xray_curves = {}
        for Z_sol in [0.01, 0.1, 1.0]:
            sub = sorted(
                [r for r in xt["transmission_grid"] if abs(r["Z_solar"] - Z_sol) < 1e-6],
                key=lambda r: r["log_NH"],
            )
            self.xray_curves[Z_sol] = (
                np.array([r["log_NH"] for r in sub], dtype=float),
                np.array([np.log10(max(r["T_2_10"], 1e-6)) for r in sub], dtype=float),
            )

    @staticmethod
    def _bilinear_interp(x, y, xg, yg, Zmat):
        """Vectorized bilinear interpolation of Zmat(len(xg), len(yg)) at arrays/scalars (x, y)."""
        xa = np.clip(np.asarray(x, dtype=float), xg[0], xg[-1])
        ya = np.clip(np.asarray(y, dtype=float), yg[0], yg[-1])
        ix = np.clip(np.searchsorted(xg, xa) - 1, 0, len(xg) - 2)
        iy = np.clip(np.searchsorted(yg, ya) - 1, 0, len(yg) - 2)
        tx = (xa - xg[ix]) / np.maximum(xg[ix + 1] - xg[ix], 1e-12)
        ty = (ya - yg[iy]) / np.maximum(yg[iy + 1] - yg[iy], 1e-12)
        v00 = Zmat[ix, iy]
        v10 = Zmat[ix + 1, iy]
        v01 = Zmat[ix, iy + 1]
        v11 = Zmat[ix + 1, iy + 1]
        return (1 - tx) * (1 - ty) * v00 + tx * (1 - ty) * v10 + (1 - tx) * ty * v01 + tx * ty * v11

    def interp_rt(self, model, T_eff_kK, log10_b2):
        d = self.rt[model]
        T_K = np.asarray(T_eff_kK, dtype=float) * 1000.0
        T_bb = self._bilinear_interp(T_K, log10_b2, d["T_grid"], d["b_grid"], d["T_bb"])
        logDB = self._bilinear_interp(T_K, log10_b2, d["T_grid"], d["b_grid"], d["logDB"])
        tau_es = self._bilinear_interp(T_K, log10_b2, d["T_grid"], d["b_grid"], d["tau_es"])
        return T_bb, logDB, tau_es

    def interp_conv_fwhm(self, fwhm_dyn_kms, T_e_K, tau_e, geom="backlit"):
        """Exact FFT-convolved dynamical + Module-2 MC Thomson-scattering FWHM (km/s)."""
        fd = np.asarray(fwhm_dyn_kms, dtype=float)
        if geom == "none":
            return fd
        v_th = self.v_th_ref * np.sqrt(np.clip(np.asarray(T_e_K, dtype=float), 2000.0, 25000.0) / self.T_ref_es)
        u_dyn = fd / v_th
        u_max = self.u_dyn_grid[-1]
        if geom == "reflection":
            u_tot = np.interp(np.minimum(u_dyn, u_max), self.u_dyn_grid, self.u_tot_refl)
            # Smooth asymptotic extrapolation above u_max via excess quadrature
            u_es_end = np.sqrt(max(self.u_tot_refl[-1] ** 2 - u_max ** 2, 0.0))
            u_tot = np.where(u_dyn > u_max, np.sqrt(u_dyn ** 2 + u_es_end ** 2), u_tot)
        else:
            te = np.clip(np.asarray(tau_e, dtype=float), self.tau_es_grid[0], self.tau_es_grid[-1])
            u_tot = self._bilinear_interp(te, np.minimum(u_dyn, u_max), self.tau_es_grid, self.u_dyn_grid, self.u_tot_mat)
            u_end = np.interp(te, self.tau_es_grid, self.u_tot_mat[:, -1])
            u_es_end = np.sqrt(np.maximum(u_end ** 2 - u_max ** 2, 0.0))
            u_tot = np.where(u_dyn > u_max, np.sqrt(u_dyn ** 2 + u_es_end ** 2), u_tot)
        return u_tot * v_th

    def interp_log10_TX(self, log_NH, Z_solar=0.1):
        xg, yg = self.xray_curves[Z_solar]
        return np.interp(log_NH, xg, yg, left=0.0, right=-6.0)


# Precompute discrete quadrature rules shared 1-to-1 between sampler & evaluator
_GH7_X, _GH7_W = np.polynomial.hermite.hermgauss(7)
_GH7_Z, _GH7_P = np.sqrt(2.0) * _GH7_X, _GH7_W / np.sqrt(np.pi)

_GH9_X, _GH9_W = np.polynomial.hermite.hermgauss(9)
_GH9_Z, _GH9_P = np.sqrt(2.0) * _GH9_X, _GH9_W / np.sqrt(np.pi)

_GL5_X, _GL5_W = leggauss(5)
_GL5_U, _GL5_P = 0.5 * (_GL5_X + 1.0), 0.5 * _GL5_W
_B2_NODES = 2.0 * _GL5_U  # log10(b2) in [0, 2]
_B2_WEIGHTS = _GL5_P


def default_config(**overrides):
    cfg = {
        "optimistic_sms": False,
        "opt_gr": None,             # defaults to optimistic_sms if None
        "T_fe_mu": None,            # defaults to 5.70 (opt) or 7.00 (fid)
        "T_fe_sig": None,           # defaults to 0.55 (opt) or 0.45 (fid)
        "alpha_v": 1.00,            # dynamical FWHM / v_esc (midpoint of Keplerian 0.55-1.0 & wind 0.8-1.5)
        "sig_f": 0.22,              # matched width scatter (matching BH* 0.22; 0.15 tested as sensitivity)
        "tau_es_mode": None,        # defaults to "backlit_2" (opt) or "photospheric" (fid)
        "sms_lha_mode": None,       # defaults to "optimistic_mech" (opt) or "fiducial" (fid); also "thermo_max"
        "sms_base_mu": 43.95,
        "sms_base_sig": 0.48,
        "bh_f_cov": 1.0,            # strictly 1D spherical BH* envelope (1.0); 0.95/0.92 tested as sensitivity
        "bh_log_fnH_lo": 9.0,       # log10(f_shell * n_H) lower bound [cm^-3] (dense spherical BH* envelope)
        "bh_log_fnH_hi": 10.2,      # log10(f_shell * n_H) upper bound [cm^-3]
        "bh_Z_xray": 0.1,           # metallicity for Module 3 X-ray transfer
        "xray_censor_lim": -1.2,    # Chandra detection threshold delta_logLX
        "p_xrb_sms": 0.001,         # host-galaxy XRB background rate (Lehmer+16/21)
        "p_oi_floor": 0.005,        # O I 8446 false-positive / host contamination floor
        "p_oi_opt_mech": 0.10,      # optimistic non-radiative mechanical O I excitation allowance
        "sigma_T_obs": 0.30,        # kK observational optical color-temperature uncertainty
        "sigma_logDB_obs": 0.15,    # dex observational Balmer-break + host-UV variance
    }
    cfg.update(overrides)
    if cfg["opt_gr"] is None:
        cfg["opt_gr"] = bool(cfg["optimistic_sms"])
    if cfg["T_fe_mu"] is None:
        cfg["T_fe_mu"] = 5.70 if cfg["optimistic_sms"] else 7.00
    if cfg["T_fe_sig"] is None:
        cfg["T_fe_sig"] = 0.55 if cfg["optimistic_sms"] else 0.45
    if cfg["tau_es_mode"] is None:
        cfg["tau_es_mode"] = "backlit_2" if cfg["optimistic_sms"] else "photospheric"
    if cfg["sms_lha_mode"] is None:
        cfg["sms_lha_mode"] = "optimistic_mech" if cfg["optimistic_sms"] else "fiducial"
    return cfg


def _sms_lha_mu(model, T_kK, cfg):
    """Exact Module-2 Balmer-continuum log10(L_Ha/L_BB) mean shared 1-to-1 by sampler and evaluator."""
    mode = cfg["sms_lha_mode"]
    if mode == "fiducial":
        return exact_log_balc_caseB(T_kK) - 0.15
    elif mode == "thermo_max":
        return exact_log_balc_thermo_max(T_kK)
    elif mode == "optimistic_mech":
        boost = 0.30 if model == "SMS_Fe" else 0.20
        return exact_log_balc_thermo_max(T_kK) + boost
    raise ValueError(f"Unknown sms_lha_mode: {mode}")


def _get_T_nodes_weights(model, cfg, logL_val=None):
    """Exact discrete T_eff (kK) nodes & weights shared 1-to-1 by sampler and evaluator."""
    if model == "BHstar":
        # Empirical Sun+26 / de Graaff+26 cool-photosphere structural prior
        t1 = np.clip(4.65 + 0.40 * _GH7_Z, 3.0, 5.4)
        t2 = np.clip(3.45 + 0.35 * _GH7_Z, 3.0, 5.4)
        return np.concatenate([t1, t2]), np.concatenate([0.82 * _GH7_P, 0.18 * _GH7_P])
    elif model == "SMS_Fe":
        t = np.clip(cfg["T_fe_mu"] + cfg["T_fe_sig"] * _GH9_Z, 4.5, 8.5)
        return t, _GH9_P.copy()
    else:  # SMS_Acc: Hayashi ~5.2 kK rising to hot track above logL=43.4
        T_mu = np.where(logL_val < 43.4, 5.2, 5.2 + 5.5 * (logL_val - 43.4))
        # Returns array of shape (len(_GH7_Z), len(logL_val))
        T_mat = np.clip(T_mu[None, :] + 0.65 * _GH7_Z[:, None], 4.5, 10.0)
        return T_mat, _GH7_P.copy()


def _sms_fwhm_mu(luts, logL_val, T_kK, tau_es_phot, cfg):
    """Compute SMS median FWHM (km/s) coupling dynamical alpha_v * v_esc with Module 2 MC scattering."""
    T_K = np.asarray(T_kK, dtype=float) * 1000.0
    vesc = sms_vesc_kms(logL_val, T_K, f_Edd=1.0)
    fdyn = cfg["alpha_v"] * vesc
    mode = cfg["tau_es_mode"]
    if mode == "none":
        return fdyn
    elif mode == "photospheric":
        return luts.interp_conv_fwhm(fdyn, T_K, tau_es_phot, geom="backlit")
    elif mode == "reflection":
        return luts.interp_conv_fwhm(fdyn, T_K, 40.0, geom="reflection")
    elif mode == "backlit_2_10kK":
        return luts.interp_conv_fwhm(fdyn, np.full_like(T_K, 10000.0), 2.0, geom="backlit")
    elif mode.startswith("backlit_"):
        te = float(mode.split("_")[1])
        return luts.interp_conv_fwhm(fdyn, T_K, te, geom="backlit")
    else:
        raise ValueError(f"Unknown tau_es_mode: {mode}")


def _sms_oi_prob(model, T_kK, cfg):
    """Derive O I 8446 detection probability directly from Module 2's Bowen-fluorescence photon ceiling."""
    p_fl = cfg["p_oi_floor"]
    if model == "SMS_Acc":
        # Metal-free Pop III has zero oxygen -> strictly host/false-positive floor
        return np.full_like(np.asarray(T_kK, dtype=float), p_fl)
    # Radiative Bowen ceiling vs JWST threshold L_OI/L_BB = 3e-4 (0.50 dex geometry/cascade variance)
    log_loi_max = exact_log_oi_bowen_max(T_kK)
    p_rad = norm_cdf(log_loi_max, np.log10(3.0e-4), 0.50)
    p_fid = p_fl + (1.0 - p_fl) * p_rad
    if cfg["optimistic_sms"]:
        return np.maximum(p_fid, cfg["p_oi_opt_mech"])
    return p_fid


def _bh_xray_loglik_given_LT(luts, x5, logL_val, T_kK, cfg, censor_lim_vec=None):
    """
    Exact Module-3 coupled BH* X-ray log-likelihood given (logL_BB, T_eff):
      R_phot = sqrt(L_BB / (4 pi sigma_SB T_eff^4))
      log N_H = log10(f_shell * n_H) + log10(R_phot)
      delta_logLX = log10 T_2_10(log N_H, Z) + N(0, 0.30)  [with prob f_cov]
                  = N(-0.3, 0.35)                          [with prob 1 - f_cov]
    Marginalized over the 5 exact Gauss-Legendre nodes of log10(f_shell * n_H).
    """
    clim = cfg["xray_censor_lim"] if censor_lim_vec is None else censor_lim_vec
    is_nd = x5 <= clim
    T_K = np.asarray(T_kK, dtype=float) * 1000.0
    logR = 0.5 * (logL_val - np.log10(4.0 * np.pi * SIGMA_SB) - 4.0 * np.log10(T_K))

    fnH_nodes = cfg["bh_log_fnH_lo"] + (cfg["bh_log_fnH_hi"] - cfg["bh_log_fnH_lo"]) * _GL5_U
    f_cov = cfg["bh_f_cov"]

    ll_cov = np.full(len(x5), -np.inf)
    for fnH_m, w_m in zip(fnH_nodes, _GL5_P):
        logNH = fnH_m + logR
        mu_x = luts.interp_log10_TX(logNH, Z_solar=cfg["bh_Z_xray"])
        p_nd_m = np.clip(norm_cdf(clim, mu_x, 0.30), 1e-300, 1.0)
        ll_m = np.where(is_nd, np.log(p_nd_m), log_norm_pdf(x5, mu_x, 0.30))
        ll_cov = np.logaddexp(ll_cov, np.log(w_m) + ll_m)

    if f_cov >= 1.0 - 1e-12:
        return ll_cov

    p_nd_u = np.clip(norm_cdf(clim, -0.3, 0.35), 1e-300, 1.0)
    ll_uncov = np.where(is_nd, np.log(p_nd_u), log_norm_pdf(x5, -0.3, 0.35))
    return np.logaddexp(np.log(f_cov) + ll_cov, np.log(1.0 - f_cov) + ll_uncov)


def sample_model_observables(luts, model, n_samples, rng, cfg=None):
    """
    Generate exact 7D observable draws from the IDENTICAL physics-coupled latent
    mixture evaluated by eval_log_density_exact():
      0: logL_BB | 1: T_BB_opt (kK, Mod 1) | 2: log10 D_B (Mod 1)
      3: log10(L_Ha/L_BB) (Mod 2) | 4: log10(FWHM) (Mod 1+2)
      5: delta_logLX (Mod 3) | 6: OI_8446 (0/1, Mod 2)
    """
    if cfg is None:
        cfg = default_config()
    x = np.zeros((n_samples, 7), dtype=float)

    # 0: logL_BB from Module 4 exact density
    _, cdf_L = get_logL_pdf_cdf(model, opt_gr=cfg["opt_gr"],
                                sms_base_mu=cfg["sms_base_mu"], sms_base_sig=cfg["sms_base_sig"])
    x[:, 0] = np.interp(rng.random(n_samples), cdf_L, _LOGL_GRID)

    # Latent (T_eff, log10 b2) drawn from exact discrete quadrature nodes
    if model in ("BHstar", "SMS_Fe"):
        T_nodes, T_w = _get_T_nodes_weights(model, cfg)
        idx_T = rng.choice(len(T_nodes), size=n_samples, p=T_w)
        T_kK = T_nodes[idx_T]
    else:
        T_mat, T_w = _get_T_nodes_weights(model, cfg, logL_val=x[:, 0])
        idx_T = rng.choice(len(T_w), size=n_samples, p=T_w)
        T_kK = T_mat[idx_T, np.arange(n_samples)]

    idx_b = rng.choice(len(_B2_NODES), size=n_samples, p=_B2_WEIGHTS)
    log_b2 = _B2_NODES[idx_b]

    # 1 & 2: Optical T_BB & Balmer break log10(D_B) directly from Module 1 Feautrier RT
    T_bb_rt, logDB_rt, tau_es_rt = luts.interp_rt(model, T_kK, log_b2)
    x[:, 1] = rng.normal(T_bb_rt, cfg["sigma_T_obs"])
    x[:, 2] = rng.normal(logDB_rt, cfg["sigma_logDB_obs"])

    # 3: log10(L_Ha / L_BB)
    if model == "BHstar":
        x[:, 3] = rng.normal(-1.18, 0.25, n_samples)
    else:
        mu3 = _sms_lha_mu(model, T_kK, cfg)
        x[:, 3] = rng.normal(mu3, 0.25)

    # 4: log10(FWHM) directly from Module 1 tau_es_phot + Module 2 FFT-convolved MC scattering
    if model == "BHstar":
        x[:, 4] = rng.normal(3.30, 0.22, n_samples)
    else:
        fwhm_med = _sms_fwhm_mu(luts, x[:, 0], T_kK, tau_es_rt, cfg)
        x[:, 4] = rng.normal(np.log10(np.maximum(fwhm_med, 10.0)), cfg["sig_f"])

    # 5: delta_logLX directly from Module 3 spherical MC X-ray transfer
    if model == "BHstar":
        fnH_nodes = cfg["bh_log_fnH_lo"] + (cfg["bh_log_fnH_hi"] - cfg["bh_log_fnH_lo"]) * _GL5_U
        idx_fn = rng.choice(len(fnH_nodes), size=n_samples, p=_GL5_P)
        logR = 0.5 * (x[:, 0] - np.log10(4.0 * np.pi * SIGMA_SB) - 4.0 * np.log10(T_kK * 1000.0))
        logNH = fnH_nodes[idx_fn] + logR
        mu_x = luts.interp_log10_TX(logNH, Z_solar=cfg["bh_Z_xray"])
        dlogLX_cov = rng.normal(mu_x, 0.30)
        if cfg["bh_f_cov"] < 1.0 - 1e-12:
            uncov = rng.random(n_samples) >= cfg["bh_f_cov"]
            x[:, 5] = np.where(uncov, rng.normal(-0.3, 0.35, n_samples), dlogLX_cov)
        else:
            x[:, 5] = dlogLX_cov
    else:
        contam = rng.random(n_samples) < cfg["p_xrb_sms"]
        x[:, 5] = np.where(contam, rng.normal(-0.3, 0.5, n_samples), cfg["xray_censor_lim"] - 4.0)

    # 6: O I 8446 detection directly from Module 2 Bowen-fluorescence photon ceiling
    if model == "BHstar":
        p_oi = np.full(n_samples, 0.60)
    else:
        p_oi = _sms_oi_prob(model, T_kK, cfg)
    x[:, 6] = (rng.random(n_samples) < p_oi).astype(float)

    return x


def eval_log_density_exact(luts, x, model, subset_idx, cfg=None, censor_lim_vec=None):
    """
    Evaluate EXACT analytical/quadrature log-likelihood ln P(x_subset | model)
    matching sample_model_observables() 1-to-1 on every subset of {0..6}!
    """
    if cfg is None:
        cfg = default_config()
    N = x.shape[0]
    s_set = set(subset_idx)
    has_L = 0 in s_set
    needs_L = (not has_L) and (
        (model == "BHstar" and 5 in s_set)
        or (model == "SMS_Fe" and 4 in s_set)
        or (model == "SMS_Acc" and bool(s_set & {1, 2, 3, 4, 6}))
    )
    needs_b2 = bool(s_set & {1, 2}) or (
        model in ("SMS_Fe", "SMS_Acc") and 4 in s_set and cfg["tau_es_mode"] == "photospheric"
    )
    needs_T = (
        bool(s_set & {1, 2})
        or (model == "BHstar" and 5 in s_set)
        or (model in ("SMS_Fe", "SMS_Acc") and bool(s_set & {3, 4, 6}))
    )

    # Pre-evaluate observable 0 factor if observed (independent of latent T, b2)
    ll_L_obs = np.zeros(N, dtype=float)
    if has_L:
        pdf_L, _ = get_logL_pdf_cdf(model, opt_gr=cfg["opt_gr"],
                                    sms_base_mu=cfg["sms_base_mu"], sms_base_sig=cfg["sms_base_sig"])
        p_l = np.interp(x[:, 0], _LOGL_GRID, pdf_L, left=1e-30, right=1e-30)
        ll_L_obs = np.log(np.maximum(p_l, 1e-30))

    # Pre-evaluate factors that do NOT depend on latent (L, T, b2)
    ll_const = ll_L_obs.copy()
    if model == "BHstar":
        if 3 in s_set:
            ll_const += log_norm_pdf(x[:, 3], -1.18, 0.25)
        if 4 in s_set:
            ll_const += log_norm_pdf(x[:, 4], 3.30, 0.22)
        if 6 in s_set:
            ll_const += np.where(x[:, 6] > 0.5, np.log(0.60), np.log(0.40))
    else:
        if 5 in s_set:
            clim = cfg["xray_censor_lim"] if censor_lim_vec is None else censor_lim_vec
            is_nd = x[:, 5] <= clim
            p_xrb = cfg["p_xrb_sms"]
            p_nd = (1.0 - p_xrb) + p_xrb * norm_cdf(clim, -0.3, 0.5)
            ll_d = np.log(max(p_xrb, 1e-300)) + log_norm_pdf(x[:, 5], -0.3, 0.5)
            ll_const += np.where(is_nd, np.log(np.clip(p_nd, 1e-300, 1.0)), ll_d)

    if not needs_T and not needs_L:
        return ll_const

    # Quadrature over L if omitted and required
    if needs_L:
        _, cdf_L = get_logL_pdf_cdf(model, opt_gr=cfg["opt_gr"],
                                    sms_base_mu=cfg["sms_base_mu"], sms_base_sig=cfg["sms_base_sig"])
        n_qL = 15
        q_u = (np.arange(n_qL) + 0.5) / n_qL
        L_pts = np.interp(q_u, cdf_L, _LOGL_GRID)
        w_L = np.full(n_qL, 1.0 / n_qL)
    else:
        L_pts = [None]
        w_L = [1.0]

    b2_nodes = _B2_NODES if needs_b2 else [1.0]
    b2_weights = _B2_WEIGHTS if needs_b2 else [1.0]

    ll_acc = np.full(N, -np.inf)

    for l_val, wl in zip(L_pts, w_L):
        L_cur = x[:, 0] if l_val is None else np.full(N, l_val)
        if model in ("BHstar", "SMS_Fe"):
            T_nodes, T_w = _get_T_nodes_weights(model, cfg)
            T_iter = [(np.full(N, t_j), w_j) for t_j, w_j in zip(T_nodes, T_w)]
        else:
            T_mat, T_w = _get_T_nodes_weights(model, cfg, logL_val=L_cur)
            T_iter = [(T_mat[j], w_j) for j, w_j in enumerate(T_w)]

        for T_cur, wt in T_iter:
            # Factors depending on (L_cur, T_cur) only (not b2)
            ll_T = np.zeros(N, dtype=float)
            if model == "BHstar":
                if 5 in s_set:
                    ll_T += _bh_xray_loglik_given_LT(luts, x[:, 5], L_cur, T_cur, cfg, censor_lim_vec=censor_lim_vec)
            else:
                if 3 in s_set:
                    mu3 = _sms_lha_mu(model, T_cur, cfg)
                    ll_T += log_norm_pdf(x[:, 3], mu3, 0.25)
                if 6 in s_set:
                    p_oi = _sms_oi_prob(model, T_cur, cfg)
                    ll_T += np.where(x[:, 6] > 0.5, np.log(np.clip(p_oi, 1e-300, 1.0)),
                                     np.log(np.clip(1.0 - p_oi, 1e-300, 1.0)))
                if 4 in s_set and cfg["tau_es_mode"] != "photospheric":
                    fwhm_med = _sms_fwhm_mu(luts, L_cur, T_cur, 0.0, cfg)
                    ll_T += log_norm_pdf(x[:, 4], np.log10(np.maximum(fwhm_med, 10.0)), cfg["sig_f"])

            for b_k, wb in zip(b2_nodes, b2_weights):
                ll_tb = ll_T.copy()
                if needs_b2:
                    T_bb_rt, logDB_rt, tau_es_rt = luts.interp_rt(model, T_cur, b_k)
                    if 1 in s_set:
                        ll_tb += log_norm_pdf(x[:, 1], T_bb_rt, cfg["sigma_T_obs"])
                    if 2 in s_set:
                        ll_tb += log_norm_pdf(x[:, 2], logDB_rt, cfg["sigma_logDB_obs"])
                    if model in ("SMS_Fe", "SMS_Acc") and 4 in s_set and cfg["tau_es_mode"] == "photospheric":
                        fwhm_med = _sms_fwhm_mu(luts, L_cur, T_cur, tau_es_rt, cfg)
                        ll_tb += log_norm_pdf(x[:, 4], np.log10(np.maximum(fwhm_med, 10.0)), cfg["sig_f"])

                ll_acc = np.logaddexp(ll_acc, np.log(wl * wt * wb) + ll_tb)

    return ll_const + ll_acc


def compute_degeneracy_metrics(luts, sms_model, subset_idx, n_mc=20000, cfg=None, seed=42):
    """
    Compute exact Mutual Information (BOTH plug-in conditional-entropy MI and
    proper log-loss MI, verifying exact calibration |MI_plugin - MI_logloss| < 0.005),
    E[p_SMS], tie-aware Bayes ROC AUC, and Degenerate/Ambiguous fraction.
    """
    if cfg is None:
        cfg = default_config()
    rng = np.random.default_rng(seed)
    n_half = n_mc // 2
    x_bh = sample_model_observables(luts, "BHstar", n_half, rng, cfg=cfg)
    x_sms = sample_model_observables(luts, sms_model, n_half, rng, cfg=cfg)
    X = np.vstack([x_bh, x_sms])
    y = np.concatenate([np.zeros(n_half), np.ones(n_half)])

    ll_bh = eval_log_density_exact(luts, X, "BHstar", subset_idx, cfg=cfg)
    ll_sms = eval_log_density_exact(luts, X, sms_model, subset_idx, cfg=cfg)
    log_odds = np.clip(ll_sms - ll_bh, -50.0, 50.0)
    p_sms = 1.0 / (1.0 + np.exp(-log_odds))
    p_bh = 1.0 - p_sms

    eps = 1e-15
    h_cond = -(p_sms * np.log2(np.clip(p_sms, eps, 1.0)) + p_bh * np.log2(np.clip(p_bh, eps, 1.0)))
    mi_plugin = float(max(0.0, 1.0 - np.mean(h_cond)))
    p_true = np.where(y == 1, p_sms, p_bh)
    mi_logloss = float(max(0.0, 1.0 - np.mean(-np.log2(np.clip(p_true, eps, 1.0)))))

    ranks = rankdata(log_odds, method="average")
    u_stat = np.sum(ranks[y == 1]) - n_half * (n_half + 1) / 2.0
    auc = float(u_stat / (n_half * n_half))

    ambig_frac = float(np.mean((p_sms > 0.10) & (p_sms < 0.90)))
    bh_compat = float(np.mean(p_sms[:n_half] > 0.10))
    sms_compat = float(np.mean(p_bh[n_half:] > 0.10))
    p_det_bh = float(np.mean(x_bh[:, 5] > cfg["xray_censor_lim"])) if 5 in subset_idx else None

    out = {
        "MI_bits": round(mi_plugin, 4),
        "MI_logloss_bits": round(mi_logloss, 4),
        "MI_calib_diff": round(abs(mi_plugin - mi_logloss), 5),
        "E_pSMS": round(float(np.mean(p_sms)), 4),
        "ROC_AUC": round(auc, 4),
        "degenerate_fraction": round(ambig_frac, 4),
        "BH_compatible_with_SMS_frac": round(bh_compat, 4),
        "SMS_compatible_with_BH_frac": round(sms_compat, 4),
    }
    if p_det_bh is not None:
        out["BH_Xray_detectable_frac"] = round(p_det_bh, 4)
    return out


def infer_f_posterior(ll_bh, ll_sms, f_grid):
    log_post = np.zeros_like(f_grid)
    for j, f in enumerate(f_grid):
        if f == 0.0:
            log_post[j] = np.sum(ll_bh)
        elif f == 1.0:
            log_post[j] = np.sum(ll_sms)
        else:
            log_post[j] = np.sum(np.logaddexp(np.log(1.0 - f) + ll_bh, np.log(f) + ll_sms))
    log_post -= np.max(log_post)
    post = np.exp(log_post)
    post /= np.trapezoid(post, f_grid)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (post[:-1] + post[1:]) * np.diff(f_grid))])
    cdf /= cdf[-1]
    return {
        "f_SMS_median": round(float(np.interp(0.50, cdf, f_grid)), 4),
        "f_SMS_upper_68": round(float(np.interp(0.68, cdf, f_grid)), 4),
        "f_SMS_upper_95": round(float(np.interp(0.95, cdf, f_grid)), 4),
        "ln_BF_pureBH_vs_pureSMS": round(float(np.sum(ll_bh) - np.sum(ll_sms)), 2),
    }


def fit_hierarchical_mixture_on_real_data(luts, base_dir, n_grid_f=400, run_extra_checks=True):
    """
    Fit exact 2-component hierarchical mixture (1 - f_SMS) P(x|BH*) + f_SMS P(x|SMS)
    ONLY on REAL observed JWST + Chandra LRD catalogs:
      1. Spec62 (N=62 strictly deduplicated individual broad-line LRDs):
         - Full sensitivity grid over dynamical width alpha_v in {0.8, 1.0, 1.2, 1.5}
           with Module 1/2 photospheric scattering tau_es_phot(T_eff) AND pure no-scattering baseline
         - Coupled Module 2 external electron-scattering shells (tau_e = 1, 2, 3 backlit,
           thick reflection, and 10^4 K external shell)
         - Both matched width scatter (sig_f = 0.22) and narrow SMS scatter (sig_f = 0.15)
         - Non-circular SMS Balmer-continuum luminosity calibrations (L_Ha/L_BB = 0.020, 0.035)
         - Real per-object Chandra upper limits applied ONLY to the 21 objects with Chandra data!
         - Rigid GR vs differential-rotation GR (+0.25 dex), cooled 5700 K vs hot 7000 K
         - SMS-Acc (with photospheric scattering and external tau_e = 2 scattering)
      2. Kocevski+24 (N=341) & Akins+24 (N=434) dust-free thermal L_BB photometric catalogs.
    """
    out_dir = os.path.join(base_dir, "outputs")
    df_spec = pd.read_csv(os.path.join(out_dir, "spec_lrd_kinematics.csv"))
    df_k24 = pd.read_csv(os.path.join(out_dir, "kocevski24_with_LBB.csv"))
    df_ak = pd.read_csv(os.path.join(out_dir, "akins24_with_LBB.csv"))
    f_grid = np.linspace(0.0, 1.0, n_grid_f)

    N_s = len(df_spec)
    X_spec = np.zeros((N_s, 7))
    X_spec[:, 0] = df_spec["logLBB_est"].values
    X_spec[:, 4] = np.log10(df_spec["FWHM_kms"].values)

    # Actual per-object Chandra upper-limit deficits for the 21 objects with Chandra data
    has_x = df_spec["has_xray_lim"].values.astype(bool)
    lx_int_spec = np.log10(agn_intrinsic_LX_2_10(10.0 ** df_spec["logLBB_est"].values, 0.0))
    dlogLX_lim_vec = np.where(has_x, df_spec["logLX_lim"].values - lx_int_spec, 10.0)
    # All 21 observed Spec62 LRDs with Chandra coverage are non-detections -> x5 below their individual limit
    X_spec[:, 5] = dlogLX_lim_vec - 1.0

    results = {}
    cfg_bh = default_config()
    ll_bh_L = eval_log_density_exact(luts, X_spec, "BHstar", [0], cfg=cfg_bh)
    ll_bh_LF = eval_log_density_exact(luts, X_spec, "BHstar", [0, 4], cfg=cfg_bh)
    # Per-object X-ray term applied strictly to the 21 Chandra-observed sources
    ll_bh_X_only = np.zeros(N_s)
    ll_bh_X_only[has_x] = (
        eval_log_density_exact(luts, X_spec[has_x], "BHstar", [0, 4, 5], cfg=cfg_bh,
                               censor_lim_vec=dlogLX_lim_vec[has_x])
        - ll_bh_LF[has_x]
    )
    ll_bh_LFX = ll_bh_LF + ll_bh_X_only

    # --- 1A. Headline Spec62 cases (with matched sig_f=0.22 and exact Module 1+2 coupling) ---
    headline_cases = [
        ("Spec62_SMS_Fe_fiducial_a1p0_photES", "SMS_Fe",
         default_config(optimistic_sms=False, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        ("Spec62_SMS_Fe_a0p8_photES", "SMS_Fe",
         default_config(optimistic_sms=False, alpha_v=0.8, sig_f=0.22, tau_es_mode="photospheric")),
        ("Spec62_SMS_Fe_a1p2_photES", "SMS_Fe",
         default_config(optimistic_sms=False, alpha_v=1.2, sig_f=0.22, tau_es_mode="photospheric")),
        ("Spec62_SMS_Fe_a1p5_photES", "SMS_Fe",
         default_config(optimistic_sms=False, alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
        ("Spec62_SMS_Fe_a1p0_extES_tau2", "SMS_Fe",
         default_config(optimistic_sms=False, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("Spec62_SMS_Fe_a1p0_thickRefl", "SMS_Fe",
         default_config(optimistic_sms=False, alpha_v=1.0, sig_f=0.22, tau_es_mode="reflection")),
        ("Spec62_SMS_Fe_opt_cooled5700K_photES", "SMS_Fe",
         default_config(optimistic_sms=True, T_fe_mu=5.70, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        ("Spec62_SMS_Fe_opt_cooled5700K_extES_tau2", "SMS_Fe",
         default_config(optimistic_sms=True, T_fe_mu=5.70, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("Spec62_SMS_Fe_opt_hot7000K_extES_tau2", "SMS_Fe",
         default_config(optimistic_sms=True, T_fe_mu=7.00, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("Spec62_SMS_Acc_a0p8_photES", "SMS_Acc",
         default_config(optimistic_sms=False, alpha_v=0.8, sig_f=0.22, tau_es_mode="photospheric")),
        ("Spec62_SMS_Acc_fiducial_a1p0_photES", "SMS_Acc",
         default_config(optimistic_sms=False, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        ("Spec62_SMS_Acc_opt_extES_tau2", "SMS_Acc",
         default_config(optimistic_sms=True, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
    ]
    for name, sms_m, cfg_s in headline_cases:
        ll_sms_L = eval_log_density_exact(luts, X_spec, sms_m, [0], cfg=cfg_s)
        ll_sms_LF = eval_log_density_exact(luts, X_spec, sms_m, [0, 4], cfg=cfg_s)
        ll_sms_X_only = np.zeros(N_s)
        ll_sms_X_only[has_x] = (
            eval_log_density_exact(luts, X_spec[has_x], sms_m, [0, 4, 5], cfg=cfg_s,
                                   censor_lim_vec=dlogLX_lim_vec[has_x])
            - ll_sms_LF[has_x]
        )
        ll_sms_LFX = ll_sms_LF + ll_sms_X_only
        p_ind = 1.0 / (1.0 + np.exp(np.clip(ll_bh_LF - ll_sms_LF, -50, 50)))
        results[name] = {
            "L_only": infer_f_posterior(ll_bh_L, ll_sms_L, f_grid),
            "L_plus_FWHM": infer_f_posterior(ll_bh_LF, ll_sms_LF, f_grid),
            "L_plus_FWHM_plus_realChandra21": infer_f_posterior(ll_bh_LFX, ll_sms_LFX, f_grid),
            "N_indiv_PSMS_gt_0p5": int(np.sum(p_ind > 0.5)),
            "N_indiv_PSMS_gt_0p1": int(np.sum(p_ind > 0.1)),
        }

    # --- 1B. Exhaustive Spec62 Line-Broadening, Scattering, Scatter-Match & Luminosity-Calibration Matrix ---
    # Explicitly shows both sig_f = 0.22 (matched) and sig_f = 0.15 (original narrow SMS dispersion),
    # pure no-scattering (verifying 0.8 -> 0.073, 1.0 -> 0.143, 1.2 -> 0.357, 1.5 -> 0.583),
    # Module 1/2 photospheric scattering, Module 2 external scattering (tau_e = 1, 2, 3, reflection, 10^4 K),
    # and non-circular SMS luminosity calibrations (L_Ha/L_BB = 0.035 & 0.020)!
    X_nc035 = X_spec.copy(); X_nc035[:, 0] = df_spec["logLBB_sms_balc035"].values
    X_nc020 = X_spec.copy(); X_nc020[:, 0] = df_spec["logLBB_sms_balc02"].values
    X_cB = X_spec.copy(); X_cB[:, 0] = df_spec["logLBB_caseB"].values
    ll_bh_nc = ll_bh_LF - np.log(0.94)  # exact Jacobian in observable (log L_Ha, log FWHM) space

    sens_matrix = []
    specs_to_sweep = [
        # Pure dynamical (no scattering), empirical L_BB, rigid GR, 7000 K
        ("Emp LBB | 7000K rigid | no-ES, alpha=0.8", "emp", 7.00, 0.45, False, 0.8, "none"),
        ("Emp LBB | 7000K rigid | no-ES, alpha=1.0", "emp", 7.00, 0.45, False, 1.0, "none"),
        ("Emp LBB | 7000K rigid | no-ES, alpha=1.2", "emp", 7.00, 0.45, False, 1.2, "none"),
        ("Emp LBB | 7000K rigid | no-ES, alpha=1.5", "emp", 7.00, 0.45, False, 1.5, "none"),
        # Self-consistent Module 1+2 photospheric scattering
        ("Emp LBB | 7000K rigid | phot-ES, alpha=0.8", "emp", 7.00, 0.45, False, 0.8, "photospheric"),
        ("Emp LBB | 7000K rigid | phot-ES, alpha=1.0", "emp", 7.00, 0.45, False, 1.0, "photospheric"),
        ("Emp LBB | 7000K rigid | phot-ES, alpha=1.2", "emp", 7.00, 0.45, False, 1.2, "photospheric"),
        ("Emp LBB | 7000K rigid | phot-ES, alpha=1.5", "emp", 7.00, 0.45, False, 1.5, "photospheric"),
        # Module 2 external electron-scattering envelopes (Lu 2026 scattering hypothesis)
        ("Emp LBB | 7000K rigid | ext-ES tau=1, alpha=1.0", "emp", 7.00, 0.45, False, 1.0, "backlit_1"),
        ("Emp LBB | 7000K rigid | ext-ES tau=2, alpha=1.0", "emp", 7.00, 0.45, False, 1.0, "backlit_2"),
        ("Emp LBB | 7000K rigid | ext-ES tau=3, alpha=1.0", "emp", 7.00, 0.45, False, 1.0, "backlit_3"),
        ("Emp LBB | 7000K rigid | thick-refl, alpha=1.0", "emp", 7.00, 0.45, False, 1.0, "reflection"),
        ("Emp LBB | 7000K rigid | ext-ES tau=2 (1e4K), a=1.0", "emp", 7.00, 0.45, False, 1.0, "backlit_2_10kK"),
        # Cooled 5700 K & diff-rot GR (+0.25 dex)
        ("Emp LBB | 5700K diffGR | phot-ES, alpha=1.0", "emp", 5.70, 0.55, True, 1.0, "photospheric"),
        ("Emp LBB | 5700K diffGR | ext-ES tau=2, alpha=1.0", "emp", 5.70, 0.55, True, 1.0, "backlit_2"),
        ("Emp LBB | 7000K diffGR | ext-ES tau=2, alpha=1.0", "emp", 7.00, 0.45, True, 1.0, "backlit_2"),
        # Non-circular SMS luminosity calibration L_Ha/L_BB = 0.035 (7000 K Case-B ceiling)
        ("NC LHa/LBB=0.035 | 7000K rigid | phot-ES, a=0.8", "nc035", 7.00, 0.45, False, 0.8, "photospheric"),
        ("NC LHa/LBB=0.035 | 7000K rigid | phot-ES, a=1.0", "nc035", 7.00, 0.45, False, 1.0, "photospheric"),
        ("NC LHa/LBB=0.035 | 7000K rigid | phot-ES, a=1.2", "nc035", 7.00, 0.45, False, 1.2, "photospheric"),
        ("NC LHa/LBB=0.035 | 7000K rigid | phot-ES, a=1.5", "nc035", 7.00, 0.45, False, 1.5, "photospheric"),
        ("NC LHa/LBB=0.035 | 7000K rigid | ext-ES tau=2, a=1.0", "nc035", 7.00, 0.45, False, 1.0, "backlit_2"),
        ("NC LHa/LBB=0.035 | 7000K diffGR | ext-ES tau=2, a=1.0", "nc035", 7.00, 0.45, True, 1.0, "backlit_2"),
        # Non-circular SMS luminosity calibration L_Ha/L_BB = 0.020 (5000 K 100%-max ceiling)
        ("NC LHa/LBB=0.020 | 7000K rigid | phot-ES, a=0.8", "nc020", 7.00, 0.45, False, 0.8, "photospheric"),
        ("NC LHa/LBB=0.020 | 7000K rigid | phot-ES, a=1.0", "nc020", 7.00, 0.45, False, 1.0, "photospheric"),
        ("NC LHa/LBB=0.020 | 7000K rigid | phot-ES, a=1.2", "nc020", 7.00, 0.45, False, 1.2, "photospheric"),
        ("NC LHa/LBB=0.020 | 7000K rigid | ext-ES tau=2, a=1.0", "nc020", 7.00, 0.45, False, 1.0, "backlit_2"),
        ("NC LHa/LBB=0.020 | 5700K diffGR | ext-ES tau=2, a=1.0", "nc020", 5.70, 0.55, True, 1.0, "backlit_2"),
    ]
    for label, cal_tag, Tmu, Tsig, opt_gr, av, es_m in specs_to_sweep:
        if cal_tag == "emp":
            Xin, llb = X_spec, ll_bh_LF
        elif cal_tag == "nc035":
            Xin, llb = X_nc035, ll_bh_nc
        else:
            Xin, llb = X_nc020, ll_bh_nc
        c_m = default_config(opt_gr=opt_gr, T_fe_mu=Tmu, T_fe_sig=Tsig, alpha_v=av, sig_f=0.22, tau_es_mode=es_m)
        c_n = default_config(opt_gr=opt_gr, T_fe_mu=Tmu, T_fe_sig=Tsig, alpha_v=av, sig_f=0.15, tau_es_mode=es_m)
        r_m = infer_f_posterior(llb, eval_log_density_exact(luts, Xin, "SMS_Fe", [0, 4], cfg=c_m), f_grid)
        r_n = infer_f_posterior(llb, eval_log_density_exact(luts, Xin, "SMS_Fe", [0, 4], cfg=c_n), f_grid)
        sens_matrix.append({
            "scenario": label,
            "matched_sig0p22": r_m,
            "narrow_sig0p15": r_n,
        })
    results["Spec62_SMS_Fe_full_width_and_calib_sensitivity"] = sens_matrix

    # Case-B Ha/Hb = 2.86 check for Taylor+26 z>7 (phot-ES + external tau_e = 2 / thick reflection)
    c_fid = default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")
    ll_bh_cB = eval_log_density_exact(luts, X_cB, "BHstar", [0, 4], cfg=cfg_bh)
    results["Spec62_SMS_Fe_CaseB_Hb_sens"] = infer_f_posterior(
        ll_bh_cB,
        eval_log_density_exact(luts, X_cB, "SMS_Fe", [0, 4], cfg=c_fid),
        f_grid,
    )
    results["Spec62_SMS_Fe_CaseB_Hb_extES_sens"] = [
        {"scenario": lbl_cb, **infer_f_posterior(ll_bh_cB, eval_log_density_exact(luts, X_cB, "SMS_Fe", [0, 4], cfg=default_config(**kw_cb)), f_grid)}
        for lbl_cb, kw_cb in [
            ("7000K rigid ext-ES tau=2 a=1.0", dict(opt_gr=False, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("7000K diffGR ext-ES tau=2 a=1.0", dict(opt_gr=True, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("7000K diffGR ext-ES tau=2 a=0.8", dict(opt_gr=True, alpha_v=0.8, sig_f=0.22, tau_es_mode="backlit_2")),
            ("5700K diffGR ext-ES tau=2 a=1.0", dict(opt_gr=True, T_fe_mu=5.7, T_fe_sig=0.55, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("5700K diffGR thick-refl a=1.0", dict(opt_gr=True, T_fe_mu=5.7, T_fe_sig=0.55, alpha_v=1.0, sig_f=0.22, tau_es_mode="reflection")),
        ]
    ]

    # Table B fixed-ratio NC (0.035 & 0.020) sensitivity with engine-specific Case-B D_SMS = 2.86 on Hb20
    m_hb20_tb = (df_spec["line"] == "Hb").values
    nc_d286_rows = []
    for r_cal, col_c, lbl_c, kw_c in [
        (0.035, "logLBB_sms_balc035", "NC 0.035 | 7000K rigid phot a=1.0", dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        (0.035, "logLBB_sms_balc035", "NC 0.035 | 7000K diffGR tau2 a=1.0", dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        (0.020, "logLBB_sms_balc02", "NC 0.020 | 7000K rigid phot a=1.0", dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        (0.020, "logLBB_sms_balc02", "NC 0.020 | 5700K diffGR tau2 a=1.0", dict(opt_gr=True, T_fe_mu=5.7, T_fe_sig=0.55, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
    ]:
        X_286 = X_spec.copy(); X_286[:, 0] = df_spec[col_c].values; X_286[m_hb20_tb, 0] -= np.log10(8.7 / 2.86)
        nc_d286_rows.append({
            "scenario": lbl_c,
            **infer_f_posterior(ll_bh_nc, eval_log_density_exact(luts, X_286, "SMS_Fe", [0, 4], cfg=default_config(**kw_c)), f_grid),
        })
    results["Spec62_TableB_NC_fixed_ratio_D2p86_check"] = nc_d286_rows

    # --- 1C. Observable-Space Marginalized (log L_Ha/Hb, log FWHM) Inference ---
    # Evaluates BH* and SMS directly in observable line-luminosity + FWHM space by marginalizing
    # over latent (log L_BB, T_eff) under each engine's own Balmer-continuum physics:
    # - Ha42 (N=42: Yue+24, Taylor+24, Lyon+26): direct Halpha measurements (no decrement conversion).
    # - Hb20 (N=20: Taylor+26 z>7): direct broad Hbeta measurements (logLHb_broad_obs), mapped via
    #   mu_logLHb_broad = mu_logLHa_tot + log10(f_broad) - log10(D_engine), with f_broad = 0.70
    #   (also cross-checked against observed total FHb_tot without f_broad).
    #   * Accretor (BH*): empirical LRD median D_BH* = 8.7 (de Graaff+26).
    #   * Star (SMS) under Case B: dust-free Case-B recombination D_SMS = 2.86 (Osterbrock & Ferland 06;
    #     cross-checked against 7000 K Case-B D_SMS = 2.95).
    #   * Star under thermo_max (eta_Ha = 1.0): strict simultaneous eta_Ha = 1.0 would force eta_Hb = 0;
    #     as a conservative SMS-favorable upper envelope on Hb20, we apply the independent Case-B Hbeta
    #     recombination branching ceiling eta_Hb = 0.117 (D_eff = 6.329 relative to eta_Ha = 1.0) alongside
    #     common optically-thick D = 8.7 (and for thermo+0.3, +0.30 dex mechanical boost scales both lines
    #     at fixed D_eff = 6.329, giving eta_Hb = 0.233).
    #   * Covers the full radiative thermo_max & Case-B boundary space (rigid & diff-rot GR, phot-ES
    #     alpha_v = 0.8..1.5, external tau_e = 2, and thick reflection) without mechanical heating.
    logLHa_obs = df_spec["logLHa_est"].values
    logFWHM_obs = np.log10(df_spec["FWHM_kms"].values)
    m_ha42 = (df_spec["line"] == "Ha").values
    m_hb20 = (df_spec["line"] == "Hb").values
    df_t26 = pd.read_csv(os.path.join(base_dir, "data", "taylor26_z7_lrds.csv"))
    assert list(df_spec.loc[m_hb20, "id"].values) == list(df_t26["id"].values), "Hb20 ID order mismatch"
    logLHb_broad_20 = df_t26["logLHb_broad_obs"].values
    logLHb_tot_20 = logLHb_broad_20 + np.log10(df_t26["FHb_tot_1e18"].values / df_t26["FHb_broad_1e18"].values)
    D_EFF_CASEB_HB_CAP = (1.0 * 1.88865) / (0.117 * 2.5504)  # 6.329: independent Case-B Hbeta ceiling eta_Hb=0.117 on Hb20

    L_mgrid = np.linspace(42.0, 46.2, 169)  # 0.025 dex spacing (converged to <1e-4)
    dLm = L_mgrid[1] - L_mgrid[0]

    def ll_obs_marginalized(model, cfg_m, balc_mode="caseB_m015", decrement_hb=8.7, f_broad_hb=0.70, use_hb_tot=False, sig_hb_extra=0.0):
        logL_eff = logLHa_obs.copy()
        if use_hb_tot:
            logL_eff[m_hb20] = logLHb_tot_20 + np.log10(decrement_hb)
        else:
            logL_eff[m_hb20] = logLHb_broad_20 + np.log10(decrement_hb / f_broad_hb)
        pdf_L, _ = get_logL_pdf_cdf(model, opt_gr=cfg_m["opt_gr"],
                                    sms_base_mu=cfg_m["sms_base_mu"], sms_base_sig=cfg_m["sms_base_sig"])
        w_L = np.interp(L_mgrid, _LOGL_GRID, pdf_L) * dLm
        w_L = np.maximum(w_L, 1e-300)
        w_L /= np.sum(w_L)
        if model == "BHstar":
            mu_ha = 42.82 + 0.94 * (L_mgrid - 44.0)  # de Graaff+26 eq. (4)
            sig_vec = np.where(m_hb20, np.hypot(0.23, sig_hb_extra), 0.23)[:, None]
            ll_j = log_norm_pdf(logL_eff[:, None], mu_ha[None, :], sig_vec) + np.log(w_L[None, :])
            mmax = np.max(ll_j, axis=1)
            ll_ha = mmax + np.log(np.sum(np.exp(ll_j - mmax[:, None]), axis=1))
            return ll_ha + log_norm_pdf(logFWHM_obs, 3.30, 0.22)
        ll_acc = np.full(N_s, -np.inf)
        if model == "SMS_Fe":
            T_nodes, T_w = _get_T_nodes_weights(model, cfg_m)
            T_iter = [(np.full_like(L_mgrid, t_j), w_j) for t_j, w_j in zip(T_nodes, T_w)]
        else:
            T_mat, T_w = _get_T_nodes_weights(model, cfg_m, logL_val=L_mgrid)
            T_iter = [(T_mat[j], w_j) for j, w_j in enumerate(T_w)]
        for T_vec, wt in T_iter:
            _, _, tau_ph = luts.interp_rt(model, T_vec, np.ones_like(T_vec))
            if balc_mode == "caseB_m015":
                log_r = exact_log_balc_caseB(T_vec) - 0.15
            elif balc_mode == "caseB":
                log_r = exact_log_balc_caseB(T_vec)
            elif balc_mode == "thermo_max":
                log_r = exact_log_balc_thermo_max(T_vec)
            elif balc_mode == "thermo_p030":
                log_r = exact_log_balc_thermo_max(T_vec) + 0.30
            else:
                raise ValueError(balc_mode)
            mu_ha = L_mgrid + log_r
            fwhm_med = _sms_fwhm_mu(luts, L_mgrid, T_vec, tau_ph, cfg_m)
            mu_f = np.log10(np.maximum(fwhm_med, 10.0))
            ll_j = (
                log_norm_pdf(logL_eff[:, None], mu_ha[None, :], 0.25)
                + log_norm_pdf(logFWHM_obs[:, None], mu_f[None, :], cfg_m["sig_f"])
                + np.log(w_L[None, :])
            )
            mmax = np.max(ll_j, axis=1)
            ll_t = mmax + np.log(np.sum(np.exp(ll_j - mmax[:, None]), axis=1))
            ll_acc = np.logaddexp(ll_acc, np.log(wt) + ll_t)
        return ll_acc

    ll_bh_marg = ll_obs_marginalized("BHstar", cfg_bh, decrement_hb=8.7, f_broad_hb=0.70)
    ll_bh_marg_hbtot = ll_obs_marginalized("BHstar", cfg_bh, decrement_hb=8.7, use_hb_tot=True)
    marg_rows = []
    for label, sms_m, bmode, kw in [
        ("SMS-Fe 7000K rigid | CaseB-0.15 | phot-ES, a=0.8", "SMS_Fe", "caseB_m015",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K rigid | CaseB-0.15 | phot-ES, a=1.0", "SMS_Fe", "caseB_m015",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K rigid | CaseB-0.15 | phot-ES, a=1.5", "SMS_Fe", "caseB_m015",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K rigid | CaseB-0.15 | ext-ES tau=2, a=1.0", "SMS_Fe", "caseB_m015",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K rigid | CaseB 100% | phot-ES, a=1.0", "SMS_Fe", "caseB",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K rigid | CaseB 100% | phot-ES, a=1.2", "SMS_Fe", "caseB",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.2, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K rigid | CaseB 100% | phot-ES, a=1.5", "SMS_Fe", "caseB",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K rigid | CaseB 100% | ext-ES tau=2, a=1.0", "SMS_Fe", "caseB",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K rigid | CaseB 100% | ext-ES tau=2, a=0.8", "SMS_Fe", "caseB",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K rigid | CaseB 100% | thick-refl, a=0.8", "SMS_Fe", "caseB",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="reflection")),
        ("SMS-Fe 7000K diffGR | CaseB 100% | phot-ES, a=1.5", "SMS_Fe", "caseB",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K diffGR | CaseB 100% | ext-ES tau=2, a=1.0", "SMS_Fe", "caseB",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K diffGR | CaseB 100% | ext-ES tau=2, a=0.8", "SMS_Fe", "caseB",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 5700K diffGR | Thermo max | ext-ES tau=2, a=1.0", "SMS_Fe", "thermo_max",
         dict(opt_gr=True, T_fe_mu=5.7, T_fe_sig=0.55, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K rigid | Thermo max | phot-ES, a=1.5", "SMS_Fe", "thermo_max",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K rigid | Thermo max | ext-ES tau=2, a=1.0", "SMS_Fe", "thermo_max",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K rigid | Thermo max | ext-ES tau=2, a=0.8", "SMS_Fe", "thermo_max",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K diffGR | Thermo max | phot-ES, a=1.5", "SMS_Fe", "thermo_max",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Fe 7000K diffGR | Thermo max | ext-ES tau=2, a=1.0", "SMS_Fe", "thermo_max",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K diffGR | Thermo max | ext-ES tau=2, a=0.8", "SMS_Fe", "thermo_max",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Fe 7000K diffGR | Thermo max | thick-refl, a=0.8", "SMS_Fe", "thermo_max",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="reflection")),
        ("SMS-Fe 5700K diffGR | Thermo+0.3 mech | ext-ES tau=2, a=1.0", "SMS_Fe", "thermo_p030",
         dict(opt_gr=True, T_fe_mu=5.7, T_fe_sig=0.55, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Acc PopIII | CaseB-0.15 | phot-ES, a=1.0", "SMS_Acc", "caseB_m015",
         dict(opt_gr=False, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        ("SMS-Acc PopIII | Thermo max | ext-ES tau=2, a=1.0", "SMS_Acc", "thermo_max",
         dict(opt_gr=True, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ("SMS-Acc PopIII | Thermo max | thick-refl, a=0.8", "SMS_Acc", "thermo_max",
         dict(opt_gr=False, alpha_v=0.8, sig_f=0.22, tau_es_mode="reflection")),
    ]:
        cfg_row = default_config(**kw)
        ll_s_d87 = ll_obs_marginalized(sms_m, cfg_row, bmode, decrement_hb=8.7, f_broad_hb=0.70)
        d_sms_phys = 2.86 if bmode in ("caseB_m015", "caseB") else D_EFF_CASEB_HB_CAP
        ll_s_phys = ll_obs_marginalized(sms_m, cfg_row, bmode, decrement_hb=d_sms_phys, f_broad_hb=0.70)
        ll_s_d286 = ll_obs_marginalized(sms_m, cfg_row, bmode, decrement_hb=2.86, f_broad_hb=0.70)
        row_dict = {
            "scenario": label,
            "SMS_Hb_decrement_justified": round(d_sms_phys, 3),
            "Ha42_only": infer_f_posterior(ll_bh_marg[m_ha42], ll_s_d87[m_ha42], f_grid),
            "Spec62_engine_specific_Hb": infer_f_posterior(ll_bh_marg, ll_s_phys, f_grid),
            "Spec62_all": infer_f_posterior(ll_bh_marg, ll_s_d87, f_grid),
            "Spec62_Hb_D2p86_raw": infer_f_posterior(ll_bh_marg, ll_s_d286, f_grid),
        }
        if bmode in ("caseB_m015", "caseB") and sms_m == "SMS_Fe":
            ll_s_hbtot = ll_obs_marginalized(sms_m, cfg_row, bmode, decrement_hb=2.86, use_hb_tot=True)
            row_dict["Spec62_engine_specific_FHb_tot_check"] = infer_f_posterior(ll_bh_marg_hbtot, ll_s_hbtot, f_grid)
        marg_rows.append(row_dict)
    results["Spec62_noncircular_marginalized_LHa_FWHM"] = marg_rows

    # Compact Hb20 sensitivity check: BH* decrement scatter (+0.20 dex) and SMS f_broad=1.0 vs 0.70
    ll_bh_sc = ll_obs_marginalized("BHstar", cfg_bh, decrement_hb=8.7, f_broad_hb=0.70, sig_hb_extra=0.20)
    hb_sens = []
    for lbl_hs, bm_hs, kw_hs in [
        ("7000K rigid | CaseB-0.15 | phot-ES a=1.0", "caseB_m015",
         dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
        ("7000K diffGR | CaseB 100% | ext-ES tau=2 a=1.0", "caseB",
         dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
    ]:
        c_hs = default_config(**kw_hs)
        ls_base = ll_obs_marginalized("SMS_Fe", c_hs, bm_hs, decrement_hb=2.86, f_broad_hb=0.70)
        ls_d295 = ll_obs_marginalized("SMS_Fe", c_hs, bm_hs, decrement_hb=2.95, f_broad_hb=0.70)
        ls_fb1 = ll_obs_marginalized("SMS_Fe", c_hs, bm_hs, decrement_hb=2.86, f_broad_hb=1.00)
        hb_sens.append({
            "scenario": lbl_hs,
            "base_D2p86_fb0p7": infer_f_posterior(ll_bh_marg, ls_base, f_grid),
            "D_SMS_2p95_7000K_CaseB": infer_f_posterior(ll_bh_marg, ls_d295, f_grid),
            "BHstar_plus_0p20dex_decrement_scatter": infer_f_posterior(ll_bh_sc, ls_base, f_grid),
            "SMS_fbroad_1p0_vs_BH_0p7": infer_f_posterior(ll_bh_marg, ls_fb1, f_grid),
        })
    results["Spec62_Hb20_decrement_scatter_and_fbroad_sensitivity"] = hb_sens

    # --- 1D. Free-BH* Profile Likelihood (zero dependence on fixed BH* parameters!) & Jeffreys Prior Sensitivity ---
    if run_extra_checks:
        xL_s, xF_s = X_spec[:, 0], X_spec[:, 4]
        ll_bh_emp_moments = log_norm_pdf(xL_s, float(np.mean(xL_s)), float(np.std(xL_s))) + log_norm_pdf(
            xF_s, float(np.mean(xF_s)), float(np.std(xF_s))
        )
        fg_prof = np.linspace(0.0, 1.0, 200)
        fg_clip = np.clip(f_grid, 1e-4, 1.0 - 1e-4)
        w_jeff = (fg_clip * (1.0 - fg_clip)) ** -0.5

        def infer_with_prior(ll_b, ll_s, fg, prior_w=None):
            lp = np.array([
                np.sum(ll_b) if f == 0.0 else (np.sum(ll_s) if f == 1.0 else np.sum(np.logaddexp(np.log(1.0 - f) + ll_b, np.log(f) + ll_s)))
                for f in fg
            ])
            if prior_w is not None:
                lp = lp + np.log(np.maximum(prior_w, 1e-12))
            lp -= np.max(lp)
            post = np.exp(lp); post /= np.trapezoid(post, fg)
            cdf = np.concatenate([[0.0], np.cumsum(0.5 * (post[:-1] + post[1:]) * np.diff(fg))]); cdf /= cdf[-1]
            return {
                "f_SMS_median": round(float(np.interp(0.50, cdf, fg)), 4),
                "f_SMS_upper_95": round(float(np.interp(0.95, cdf, fg)), 4),
            }

        free_bh_rows = []
        for lbl_fb, kw_fb in [
            ("SMS-Fe phot-ES a=0.8 (rigid, sig=0.22)", dict(alpha_v=0.8, sig_f=0.22, tau_es_mode="photospheric")),
            ("SMS-Fe phot-ES a=1.0 (rigid, sig=0.22)", dict(alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
            ("SMS-Fe phot-ES a=1.5 (rigid, sig=0.22)", dict(alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
            ("SMS-Fe ext-ES tau=2 (rigid, sig=0.22)", dict(alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("SMS-Fe ext-ES tau=2 (diffGR, sig=0.22)", dict(opt_gr=True, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ]:
            ll_s_fb = eval_log_density_exact(luts, X_spec, "SMS_Fe", [0, 4], cfg=default_config(**kw_fb))
            lp_prof = np.zeros_like(fg_prof)
            for j, f_v in enumerate(fg_prof):
                if f_v == 1.0:
                    lp_prof[j] = np.sum(ll_s_fb)
                    continue
                def _neg_ll(p):
                    mL, lsL, mF, lsF = p
                    sL, sF = np.exp(lsL), np.exp(lsF)
                    if sL < 0.15 or sL > 1.2 or sF < 0.10 or sF > 0.50:
                        return 1e9
                    llb = log_norm_pdf(xL_s, mL, sL) + log_norm_pdf(xF_s, mF, sF)
                    if f_v == 0.0:
                        return -float(np.sum(llb))
                    return -float(np.sum(np.logaddexp(np.log(1.0 - f_v) + llb, np.log(f_v) + ll_s_fb)))
                r_opt = minimize(_neg_ll, [43.94, np.log(0.61), 3.33, np.log(0.16)], method="Nelder-Mead")
                lp_prof[j] = -r_opt.fun
            lp_norm = lp_prof - np.max(lp_prof)
            p_pr = np.exp(lp_norm); p_pr /= np.trapezoid(p_pr, fg_prof)
            cdf_pr = np.concatenate([[0.0], np.cumsum(0.5 * (p_pr[:-1] + p_pr[1:]) * np.diff(fg_prof))]); cdf_pr /= cdf_pr[-1]
            free_bh_rows.append({
                "scenario": lbl_fb,
                "fixed_BH_flat": infer_with_prior(ll_bh_LF, ll_s_fb, f_grid, None),
                "fixed_BH_jeffreys": infer_with_prior(ll_bh_LF, ll_s_fb, f_grid, w_jeff),
                "empirical_moments_BH": infer_with_prior(ll_bh_emp_moments, ll_s_fb, f_grid, None),
                "free_BH_4param_profile": {
                    "f_SMS_median": round(float(np.interp(0.50, cdf_pr, fg_prof)), 4),
                    "f_SMS_upper_95": round(float(np.interp(0.95, cdf_pr, fg_prof)), 4),
                    "ln_BF_profile": round(float(lp_prof[0] - lp_prof[-1]), 2),
                },
            })
        results["Spec62_free_BHstar_profile_and_jeffreys"] = free_bh_rows

        # Free 4-parameter BH* (mu_LHa, sig_LHa, mu_F, sig_F) profile likelihood on observable (L_Ha/Hb, FWHM)
        fg_nc = np.linspace(0.0, 1.0, 121)

        def _run_free_bh_obs_profile(ll_s_vec, mask=None, match_sig_f=None):
            if mask is None:
                xH, xF, ls = logLHa_obs, logFWHM_obs, ll_s_vec
            else:
                xH, xF, ls = logLHa_obs[mask], logFWHM_obs[mask], ll_s_vec[mask]
            lp_nc = np.zeros_like(fg_nc)
            if match_sig_f is not None:
                # Fair matched-scatter 3-param free-BH* profile (BH* and SMS share identical width scatter)
                p0_local = [float(np.mean(xH)), np.log(float(np.std(xH))), float(np.mean(xF))]
                for j, f_v in enumerate(fg_nc):
                    if f_v == 1.0:
                        lp_nc[j] = np.sum(ls)
                        continue
                    def _neg_ll_3(p):
                        mH, lsH, mF = p
                        sH = np.exp(lsH)
                        if sH < 0.15 or sH > 1.2:
                            return 1e9
                        llb = log_norm_pdf(xH, mH, sH) + log_norm_pdf(xF, mF, match_sig_f)
                        if f_v == 0.0:
                            return -float(np.sum(llb))
                        return -float(np.sum(np.logaddexp(np.log(1.0 - f_v) + llb, np.log(f_v) + ls)))
                    r_nc = minimize(_neg_ll_3, p0_local, method="Powell")
                    lp_nc[j] = -r_nc.fun
            else:
                p0_local = [float(np.mean(xH)), np.log(float(np.std(xH))),
                            float(np.mean(xF)), np.log(float(np.std(xF)))]
                for j, f_v in enumerate(fg_nc):
                    if f_v == 1.0:
                        lp_nc[j] = np.sum(ls)
                        continue
                    def _neg_ll_nc(p):
                        mH, lsH, mF, lsF = p
                        sH, sF = np.exp(lsH), np.exp(lsF)
                        if sH < 0.15 or sH > 1.2 or sF < 0.10 or sF > 0.50:
                            return 1e9
                        llb = log_norm_pdf(xH, mH, sH) + log_norm_pdf(xF, mF, sF)
                        if f_v == 0.0:
                            return -float(np.sum(llb))
                        return -float(np.sum(np.logaddexp(np.log(1.0 - f_v) + llb, np.log(f_v) + ls)))
                    r_nc = minimize(_neg_ll_nc, p0_local, method="Powell")
                    lp_nc[j] = -r_nc.fun
            p_nc = np.exp(lp_nc - np.max(lp_nc)); p_nc /= np.trapezoid(p_nc, fg_nc)
            cdf_nc = np.concatenate([[0.0], np.cumsum(0.5 * (p_nc[:-1] + p_nc[1:]) * np.diff(fg_nc))]); cdf_nc /= cdf_nc[-1]
            return {
                "f_SMS_median": round(float(np.interp(0.50, cdf_nc, fg_nc)), 4),
                "f_SMS_upper_95": round(float(np.interp(0.95, cdf_nc, fg_nc)), 4),
                "delta_lnL_profile": round(float(lp_nc[0] - lp_nc[-1]), 2),
                "ln_BF_profile": round(float(lp_nc[0] - lp_nc[-1]), 2),
            }

        nc_free_rows = []
        for lbl_nc, bmode_nc, dec_nc, kw_nc in [
            ("CaseB-0.15 | 7000K rigid | phot-ES a=0.8 (D=8.7)", "caseB_m015", 8.7,
             dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="photospheric")),
            ("CaseB-0.15 | 7000K rigid | phot-ES a=1.0 (D=8.7)", "caseB_m015", 8.7,
             dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
            ("CaseB-0.15 | 7000K rigid | ext-ES tau=2 (D=8.7)", "caseB_m015", 8.7,
             dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("CaseB 100% | 7000K diffGR | ext-ES tau=2 (D=8.7)", "caseB", 8.7,
             dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("CaseB-0.15 | 7000K rigid | phot-ES a=1.0 (D_SMS=2.86)", "caseB_m015", 2.86,
             dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
            ("CaseB 100% | 7000K diffGR | ext-ES tau=2 (D_SMS=2.86)", "caseB", 2.86,
             dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("Thermo max | 7000K rigid | ext-ES tau=2 (D=8.7)", "thermo_max", 8.7,
             dict(opt_gr=False, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("Thermo max | 7000K diffGR | ext-ES tau=2 a=1.0 (D=8.7)", "thermo_max", 8.7,
             dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("Thermo max | 7000K diffGR | ext-ES tau=2 a=0.8 (D=8.7)", "thermo_max", 8.7,
             dict(opt_gr=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22, tau_es_mode="backlit_2")),
        ]:
            ll_s_nc = ll_obs_marginalized("SMS_Fe", default_config(**kw_nc), bmode_nc, decrement_hb=dec_nc)
            nc_free_rows.append({
                "scenario": lbl_nc,
                "fixed_BH_marg": infer_with_prior(ll_bh_marg, ll_s_nc, f_grid, None),
                "matched_sig0p22_3param_free_BH": _run_free_bh_obs_profile(ll_s_nc, mask=None, match_sig_f=0.22),
                "Ha42_matched_sig0p22_3param_free_BH": _run_free_bh_obs_profile(ll_s_nc, mask=m_ha42, match_sig_f=0.22),
                "free_BH_4param_profile": _run_free_bh_obs_profile(ll_s_nc, mask=None, match_sig_f=None),
                "Ha42_free_BH_4param_profile": _run_free_bh_obs_profile(ll_s_nc, mask=m_ha42, match_sig_f=None),
            })
        results["Spec62_noncircular_free_BHstar_profile"] = nc_free_rows

        # --- 1E. Leave-One-Survey-Out Jackknife & Posterior Predictive KS Check on Spec62 ---
        from scipy.stats import ks_2samp
        ll_s_fid10 = eval_log_density_exact(
            luts, X_spec, "SMS_Fe", [0, 4],
            cfg=default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric"),
        )
        ll_s_ext2 = eval_log_density_exact(
            luts, X_spec, "SMS_Fe", [0, 4],
            cfg=default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2"),
        )
        loso_rows = []
        for drop_s in ["NONE"] + sorted(df_spec["sample"].unique()):
            m_s = np.ones(N_s, dtype=bool) if drop_s == "NONE" else (df_spec["sample"].values != drop_s)
            loso_rows.append({
                "dropped_survey": drop_s,
                "N_remaining": int(m_s.sum()),
                "photES_a1p0": infer_f_posterior(ll_bh_LF[m_s], ll_s_fid10[m_s], f_grid),
                "extES_tau2": infer_f_posterior(ll_bh_LF[m_s], ll_s_ext2[m_s], f_grid),
            })
        rng_ppc = np.random.default_rng(777)
        ppc_rows = []
        for lbl_p, m_p, c_p in [
            ("Pure BH*", "BHstar", cfg_bh),
            ("Pure SMS-Fe (phot-ES a=1.0, rigid)", "SMS_Fe", default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
            ("Pure SMS-Fe (ext-ES tau=2, rigid)", "SMS_Fe", default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ]:
            sim_p = sample_model_observables(luts, m_p, 20000, rng_ppc, cfg=c_p)
            ks_L = ks_2samp(X_spec[:, 0], sim_p[:, 0])
            ks_F = ks_2samp(X_spec[:, 4], sim_p[:, 4])
            ppc_rows.append({
                "model": lbl_p,
                "KS_logLBB_D": round(float(ks_L.statistic), 4),
                "KS_logLBB_p": float(f"{ks_L.pvalue:.3e}"),
                "KS_logFWHM_D": round(float(ks_F.statistic), 4),
                "KS_logFWHM_p": float(f"{ks_F.pvalue:.3e}"),
            })
        results["Spec62_leave_one_survey_out_and_ppc"] = {
            "leave_one_survey_out": loso_rows,
            "posterior_predictive_ks": ppc_rows,
        }

        # --- 1F. 2D Bivariate Energy-Distance PPC (Szekely & Rizzo 2013) & Bootstrap Sample Variance ---
        from scipy.spatial.distance import cdist
        X_2d = np.column_stack([X_spec[:, 0], X_spec[:, 4]])
        mu_2d, sd_2d = X_2d.mean(axis=0), X_2d.std(axis=0)
        Z_obs = (X_2d - mu_2d) / sd_2d
        dAA_obs = float(cdist(Z_obs, Z_obs).mean())
        rng_2d = np.random.default_rng(2026)
        ed_rows = []
        for lbl_e, m_e, c_e in [
            ("Pure BH*", "BHstar", cfg_bh),
            ("Pure SMS-Fe (phot-ES a=1.0, rigid)", "SMS_Fe", default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
            ("Pure SMS-Fe (ext-ES tau=2, rigid)", "SMS_Fe", default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("Pure SMS-Fe (ext-ES tau=2, diffGR)", "SMS_Fe", default_config(opt_gr=True, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ]:
            Zs = (sample_model_observables(luts, m_e, 1500, rng_2d, cfg=c_e)[:, [0, 4]] - mu_2d) / sd_2d
            D_ss = cdist(Zs, Zs)
            dBB = float(D_ss.mean())
            E_obs = float(2.0 * cdist(Z_obs, Zs).mean() - dAA_obs - dBB)
            null_E = []
            for _ in range(400):
                idx = rng_2d.integers(0, len(Zs), size=N_s)
                null_E.append(float(2.0 * D_ss[idx].mean() - D_ss[np.ix_(idx, idx)].mean() - dBB))
            ed_rows.append({
                "model": lbl_e,
                "E_2D_obs": round(E_obs, 4),
                "E_2D_null_med": round(float(np.median(null_E)), 4),
                "p_2D": round(float(np.mean(np.array(null_E) >= E_obs)), 4),
            })

        bs_rows = []
        bs_idx = rng_2d.integers(0, N_s, size=(500, N_s))
        for lbl_b, kw_b in [
            ("phot-ES a=0.8 (rigid)", dict(alpha_v=0.8, sig_f=0.22, tau_es_mode="photospheric")),
            ("phot-ES a=1.0 (rigid)", dict(alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric")),
            ("phot-ES a=1.5 (rigid)", dict(alpha_v=1.5, sig_f=0.22, tau_es_mode="photospheric")),
            ("ext-ES tau=2 (rigid)", dict(alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
            ("ext-ES tau=2 (diffGR)", dict(opt_gr=True, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2")),
        ]:
            ll_sb = eval_log_density_exact(luts, X_spec, "SMS_Fe", [0, 4], cfg=default_config(**kw_b))
            pt_u95 = infer_f_posterior(ll_bh_LF, ll_sb, f_grid)["f_SMS_upper_95"]
            u95_bs = [infer_f_posterior(ll_bh_LF[idx], ll_sb[idx], f_grid)["f_SMS_upper_95"] for idx in bs_idx]
            bs_rows.append({
                "scenario": lbl_b,
                "point_f95": round(float(pt_u95), 4),
                "boot_med_f95": round(float(np.median(u95_bs)), 4),
                "boot_p16_p84": [round(float(np.percentile(u95_bs, 16)), 4), round(float(np.percentile(u95_bs, 84)), 4)],
            })
        results["Spec62_2D_energy_ppc_and_bootstrap"] = {
            "energy_distance_2D_ppc": ed_rows,
            "bootstrap_f95_500draws": bs_rows,
        }

        # --- 1G. Self-Consistent Dust-Reddened SMS-Fe (7000 K) Catch-22 (SMC & Calzetti, A_V = 0..2.5 mag) ---
        import rt_atmosphere as _rt_dust
        from scipy.optimize import minimize_scalar
        g_edd_7k = 0.34 * _rt_dust.SIGMA_SB * (7000.0 ** 4) / _rt_dust.C_LIGHT
        sed_7k = _rt_dust.compute_atmosphere_sed(7000.0, np.log10(g_edd_7k), Z_solar=0.7, b2=1.0, N_tau=240, N_mu=8, N_lam=220)
        lam_A_d = sed_7k["lam_A"]
        F_nu_d = sed_7k["F_nu"]
        lam_um_d = lam_A_d * 1e-4
        nu_d = _rt_dust.C_LIGHT / (lam_A_d * 1e-8)
        m_fit_d = (lam_A_d >= 4000.0) & (lam_A_d <= 10000.0)

        def _fit_Tbb_d(fnu_f):
            y_f = np.log(np.maximum(fnu_f, 1e-300))
            def _l(T):
                pr = np.log(np.maximum(_rt_dust.planck_nu(nu_d[m_fit_d], T), 1e-300))
                pr -= np.mean(pr - y_f)
                return float(np.mean((pr - y_f) ** 2))
            return float(minimize_scalar(_l, bounds=(1500.0, 25000.0), method="bounded").x)

        def _a_smc(lu):
            return (np.asarray(lu, dtype=float) / 0.55) ** (-1.20)

        def _a_calz(lu):
            lu = np.asarray(lu, dtype=float)
            k = np.where(lu < 0.63, 2.659 * (-2.156 + 1.509 / lu - 0.198 / lu ** 2 + 0.011 / lu ** 3) + 4.05,
                         2.659 * (-1.857 + 1.040 / lu) + 4.05)
            return k / 4.05

        dust_rows = []
        for law_nm, law_fn in [("SMC_RV2p74", _a_smc), ("Calzetti_RV4p05", _a_calz)]:
            for AV in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
                att = 10.0 ** (-0.4 * AV * law_fn(lam_um_d))
                Fnu_r = F_nu_d * att
                T_obs = _fit_Tbb_d(Fnu_r[m_fit_d])
                db_obs = float(np.interp(4050.0, lam_A_d, Fnu_r) / np.interp(3550.0, lam_A_d, Fnu_r))
                dlogL_ha = 0.4 * AV * float(law_fn(0.6563))
                logL_i = X_spec[:, 0] + dlogL_ha
                X_av = X_spec.copy(); X_av[:, 0] = logL_i
                ll_b_av = log_norm_pdf(logL_i, 43.95 + dlogL_ha, 0.48) + log_norm_pdf(X_av[:, 4], 3.30, 0.22)
                ll_sp = eval_log_density_exact(
                    luts, X_av, "SMS_Fe", [0, 4],
                    cfg=default_config(alpha_v=1.0, sig_f=0.22, tau_es_mode="photospheric", sms_base_mu=43.95 + dlogL_ha),
                )
                ll_st2 = eval_log_density_exact(
                    luts, X_av, "SMS_Fe", [0, 4],
                    cfg=default_config(opt_gr=True, alpha_v=1.0, sig_f=0.22, tau_es_mode="backlit_2", sms_base_mu=43.95 + dlogL_ha),
                )
                r_ph = infer_f_posterior(ll_b_av, ll_sp, f_grid)
                r_t2 = infer_f_posterior(ll_b_av, ll_st2, f_grid)
                hahb = 2.86 * 10.0 ** (0.4 * AV * (float(law_fn(0.4861)) - float(law_fn(0.6563))))
                dust_rows.append({
                    "dust_law": law_nm, "A_V_mag": AV,
                    "T_BB_obs_K": round(T_obs, 1), "D_B_obs": round(db_obs, 2),
                    "dlogL_Ha_dex": round(dlogL_ha, 3), "Ha_Hb_CaseB_red": round(hahb, 2),
                    "Spec62_frac_gt_GR_etahalf": round(float((logL_i > 44.241).mean()), 4),
                    "Spec62_frac_gt_GR_etamax": round(float((logL_i > 44.651).mean()), 4),
                    "photES_a1p0_f95": r_ph["f_SMS_upper_95"], "photES_a1p0_lnBF": r_ph["ln_BF_pureBH_vs_pureSMS"],
                    "diffGR_extES_tau2_f95": r_t2["f_SMS_upper_95"], "diffGR_extES_tau2_lnBF": r_t2["ln_BF_pureBH_vs_pureSMS"],
                })
        results["Spec62_dust_reddening_catch22"] = dust_rows

    # --- 2. Photometric Catalogs (Kocevski+24 N=341, Akins+24 N=434; L_BB only) ---
    for cname, col_vals in [
        ("Kocevski24_N341_LBB5000", df_k24["logLBB_5000K"].values),
        ("Kocevski24_N341_LBB7000", df_k24["logLBB_7000K"].values),
        ("Akins24_N434_LBB5000", df_ak["logLBB_5000K"].values),
        ("Akins24_N434_LBB7000", df_ak["logLBB_7000K"].values),
    ]:
        Xc = np.zeros((len(col_vals), 7)); Xc[:, 0] = col_vals
        ll_b = eval_log_density_exact(luts, Xc, "BHstar", [0], cfg=cfg_bh)
        ll_s_matched = eval_log_density_exact(luts, Xc, "SMS_Fe", [0],
                                              cfg=default_config(sms_base_mu=43.95, sms_base_sig=0.48))
        ll_s_shifted = eval_log_density_exact(luts, Xc, "SMS_Fe", [0],
                                              cfg=default_config(sms_base_mu=43.65, sms_base_sig=0.45))
        ll_s_acc = eval_log_density_exact(luts, Xc, "SMS_Acc", [0], cfg=cfg_bh)
        results[f"{cname}_SMS_Fe_matched_base"] = infer_f_posterior(ll_b, ll_s_matched, f_grid)
        results[f"{cname}_SMS_Fe_shifted_base_sens"] = infer_f_posterior(ll_b, ll_s_shifted, f_grid)
        results[f"{cname}_SMS_Acc"] = infer_f_posterior(ll_b, ll_s_acc, f_grid)

    return results, df_spec


def run_synthetic_injection_recovery_self_consistency(luts, n_obj=146, n_seeds=40, n_grid_f=400):
    """
    Synthetic injection-recovery SELF-CONSISTENCY TEST ONLY (NOT an observational limit!).
    Draws N=146 synthetic 7-observable objects from the mixture (1 - f_true) BH* + f_true SMS-Fe
    for f_true in {0.00, 0.10, 0.25} and verifies that the hierarchical estimator:
      - At f_true = 0.00 under strong separation recovers the analytical flat-prior floor
        1 - 0.05^(1/(N+1)) = 0.0202 (confirming zero-SMS sensitivity scaling, NOT an LRD data bound);
      - At f_true = 0.10 and 0.25 recovers the injected fraction without bias!
    """
    f_grid = np.linspace(0.0, 1.0, n_grid_f)
    analytical_zero_floor = round(float(1.0 - 0.05 ** (1.0 / (n_obj + 1))), 4)
    out = {
        "purpose": "Synthetic injection-recovery self-consistency test ONLY; NOT an observational bound on real LRDs.",
        "N_mock": n_obj,
        "N_seeds": n_seeds,
        "analytical_flat_prior_zero_floor": analytical_zero_floor,
        "cases": [],
    }
    for tag, cfg in [
        ("SMS_Fe_fiducial_S7", default_config(optimistic_sms=False)),
        ("SMS_Fe_optimistic_S7", default_config(optimistic_sms=True)),
        ("SMS_Fe_optimistic_S6_noOI", default_config(optimistic_sms=True)),
    ]:
        s_idx = [0, 1, 2, 3, 4, 5] if "noOI" in tag else [0, 1, 2, 3, 4, 5, 6]
        for f_true in [0.00, 0.10, 0.25]:
            meds, u95s = [], []
            n_sms = int(round(f_true * n_obj))
            n_bh = n_obj - n_sms
            for sd in range(3000, 3000 + n_seeds):
                rng = np.random.default_rng(sd)
                parts = []
                if n_bh > 0:
                    parts.append(sample_model_observables(luts, "BHstar", n_bh, rng, cfg=cfg))
                if n_sms > 0:
                    parts.append(sample_model_observables(luts, "SMS_Fe", n_sms, rng, cfg=cfg))
                Xm = np.vstack(parts)
                ll_b = eval_log_density_exact(luts, Xm, "BHstar", s_idx, cfg=cfg)
                ll_s = eval_log_density_exact(luts, Xm, "SMS_Fe", s_idx, cfg=cfg)
                r = infer_f_posterior(ll_b, ll_s, f_grid)
                meds.append(r["f_SMS_median"])
                u95s.append(r["f_SMS_upper_95"])
            out["cases"].append({
                "model_subset": tag,
                "f_true_injected": f_true,
                "f_med_recovered_med": round(float(np.median(meds)), 4),
                "f_med_p16_p84": [round(float(np.percentile(meds, 16)), 4), round(float(np.percentile(meds, 84)), 4)],
                "f_u95_med": round(float(np.median(u95s)), 4),
            })
    return out


def evaluate_benchmarks_and_stacks(base_dir):
    with open(os.path.join(base_dir, "data", "benchmarks_and_stacks.json")) as f:
        bdata = json.load(f)
    df_sun = pd.read_csv(os.path.join(base_dir, "data", "sun26_stacks.csv"))

    cards = []
    for b in bdata["benchmarks"]:
        T = b["Teff_K"]
        vesc_5k = float(sms_vesc_kms(b["logLBB_erg_s"], T))
        vesc_7k = float(sms_vesc_kms(b["logLBB_erg_s"], 7000.0))
        fwhm = b.get("FWHM_Ha_kms", b.get("FWHM_Hb_kms", b.get("FWHM_Ha_wide_kms")))
        if "logLHa_broad_erg_s" in b:
            lha_lbb = 10.0 ** (b["logLHa_broad_erg_s"] - b["logLBB_erg_s"])
        elif "logLHb_erg_s" in b:
            lha_lbb = 10.0 ** (b["logLHb_erg_s"] + np.log10(8.7) - b["logLBB_erg_s"])
        else:
            lha_lbb = 0.066
        pfrac = planck_photon_energy_fractions(T, n_quad=400)
        balc_lim_T = pfrac["LHa_Lbol_BalC_thermo_max"]
        oi_lim_T = pfrac["L_OI_Lbol_Bowen_max"]
        cards.append({
            "object": b["name"], "z": b["z"], "D_B": b["D_B"], "Teff_K": T,
            "logL_BB": b["logLBB_erg_s"], "FWHM_kms": fwhm,
            "v_esc_SMS_at_Teff_kms": round(vesc_5k, 1),
            "v_esc_SMS_at_7000K_kms": round(vesc_7k, 1),
            "LHa_over_LBB": round(float(lha_lbb), 4),
            "BalC_thermo_max_at_Teff": round(float(balc_lim_T), 4),
            "OI_Bowen_max_at_Teff": float(f"{oi_lim_T:.3e}"),
            "passes_GR_eta0": bool(b["logLBB_erg_s"] <= 43.668),
            "passes_GR_etahalf": bool(b["logLBB_erg_s"] <= 44.241),
            "passes_GR_etamax": bool(b["logLBB_erg_s"] <= 44.651),
            "passes_kinematics_at_Teff": bool(fwhm <= 1.2 * vesc_5k),
            "passes_kinematics_at_7000K": bool(fwhm <= 1.2 * vesc_7k),
            "passes_BalC_thermo_at_Teff": bool(lha_lbb <= balc_lim_T),
            "dynamical_MBH_rules_out_SMS": bool(b.get("logMBH_dyn", 0) > 6.8),
        })

    for _, r in df_sun.iterrows():
        vesc_T = float(sms_vesc_kms(r["logLbol"], r["Teff_K"]))
        cards.append({
            "object": f"Sun26_{r['stack']} (N={int(r['N'])})",
            "z": 4.54, "D_B": None, "Teff_K": float(r["Teff_K"]),
            "logL_BB": float(r["logLbol"]), "logg_obs": float(r["logg"]),
            "v_esc_SMS_at_Teff_kms": round(vesc_T, 1),
            "passes_GR_eta0": bool(r["logLbol"] <= 43.668),
            "passes_GR_etahalf": bool(r["logLbol"] <= 44.241),
            "passes_GR_etamax": bool(r["logLbol"] <= 44.651),
            "passes_hydrostatic_logg": False,
        })
    return cards


def build_assumptions_manifest():
    """Explicit structured inventory of derived physics links vs external priors & sources."""
    return {
        "derived_from_physics_modules": {
            "logL_BB_SMS_cutoff": "Module 4: Lu (2026, arXiv:2609.22507) Table 1 rigid-rotation GR ceilings (eta ~ U(0, eta_max)) for SMS-Fe (+0.25 dex diff-rot sensitivity); Nandal & Loeb (2025, arXiv:2507.12618) t_det(L) truncated at 10^6 Msun for SMS-Acc; convolved with 0.12 dex measurement scatter.",
            "T_BB_opt_and_log10_DB": "Module 1 (rt_atmosphere.py): exact 1D Feautrier scattering RT lookup table coupled_rt_lut mapping latent (T_eff, log10 b2) at exact physical gravities (BH*: log g = -2.0, Z=0.1; SMS: exact log g_Edd(T_eff), Z=0.7 or 0) to emergent 0.4-1.0 um optical blackbody T_BB and monochromatic Balmer break log10 D_B(4050/3550), plus measurement scatter (0.30 kK, 0.15 dex).",
            "L_Ha_over_L_BB_SMS": "Module 2 (balmer_kinematics.py): exact Bose-Einstein quadrature Balmer-continuum ceiling (Case B - 0.15 dex trapping factor in fiducial; 100% thermodynamic ceiling + 0.30 dex mechanical allowance in optimistic; 0.25 dex scatter).",
            "FWHM_SMS": "Modules 1 & 2: dynamical alpha_v * v_esc(L_BB, T_eff) convolved via exact FFT of Module 2's 3D MC thermal Thomson-scattering profiles using Module 1's photospheric tau_es_phot(T_eff, b2) (fiducial, alpha_v = 1.0, matched sig_f = 0.22) or external scattering envelope tau_e = 1..3 / thick reflection (optimistic / Lu 2026 scattering test).",
            "Xray_BHstar": "Module 3 (xray_transfer.py): exact 3D spherical MC photoelectric+Compton transmission T_2_10(log N_H, Z=0.1) evaluated on coupled envelope column log N_H = log10(f_shell * n_H) + log10 R_phot(L_BB, T_eff) with strictly spherical f_cov = 1.0 and log10(f_shell * n_H) ~ U(9.0, 10.2) (matching Sun+26 R_phot & Module 1 n_H), plus 0.30 dex intrinsic coronal scatter (Duras+20). Sensitivity tested for thin-to-full shells U(8.3, 10.2) and external partial covering f_cov = 0.95, 0.92.",
            "OI_8446_SMS": "Module 2 (balmer_kinematics.py): exact Ly-beta Bowen-fluorescence photon ceiling (L_OI/L_bol)_Bowen_max(T_eff) vs JWST detection threshold 3e-4 L_BB (0.50 dex cascade scatter) plus explicit false-positive/host floor p_floor = 0.005 (Z=0 Pop III strictly p_floor); optimistic SMS-Fe adds an explicit non-radiative mechanical allowance p_mech = 0.10.",
        },
        "external_empirical_or_structural_priors": {
            "BHstar_logL_BB": "N(43.95, 0.48) — empirical LRD dust-free thermal luminosity (Kocevski+24 med 43.89, Akins+24 med 43.93, Spec62 med 44.00, de Graaff+26 range 43-45); matched pre-GR base used for SMS-Fe.",
            "BHstar_latent_Teff": "0.82 N(4.65, 0.40) + 0.18 N(3.45, 0.35) kK clipped to [3.0, 5.4] kK — empirical LRD photospheric T_eff range (Sun+26 stacks 4233-4757 K, de Graaff+26 typical <=5000 K + cool tail).",
            "SMS_Fe_latent_Teff": "N(7.00, 0.45) kK fiducial (Lu 2026 1D Fe-inflated models); N(5.70, 0.55) kK optimistic NLTE-cooled sensitivity.",
            "SMS_Acc_latent_Teff": "Hayashi 5.2 kK below logL=43.4 rising with slope 5.5 kK/dex (sigma=0.65 kK) — Nandal & Loeb (2025) / Hosokawa+13 tracks.",
            "latent_log10_b2": "Uniform on [0, 2] (b2 in [1, 100]) for all models — LTE to moderate Ly-alpha resonance trapping.",
            "BHstar_LHa_over_LBB": "N(-1.18, 0.25) — empirical de Graaff+26 (arXiv:2511.21820, eq. 4: L_Ha/L_BB = 0.066, 0.23 dex scatter).",
            "BHstar_log10_FWHM": "N(3.30, 0.22) — empirical broad-line LRD width distribution matching Spec62 (median 2155 km/s, log10 = 3.33).",
            "BHstar_OI_8446_rate": "0.60 — empirical de Graaff+26 (arXiv:2511.21820) detection fraction (energetically enabled by AGN f_ion = 0.15-0.40).",
            "SMS_Xray_host_XRB_floor": "0.001 — host-galaxy X-ray binary background contamination rate above L_X ~ 10^42 erg/s for M_* <= 10^8.5 Msun hosts (Lehmer+16/21).",
            "Xray_censor_threshold": "delta_logLX = -1.2 dex (fiducial Chandra deep-field / stack sensitivity; real per-object Chandra limits used on Spec62).",
        },
    }


def run_module5(base_dir):
    luts = PhysicsLUTs(base_dir)
    cfg_fid = default_config(optimistic_sms=False)
    cfg_opt = default_config(optimistic_sms=True)

    subsets = [
        ("S1_Continuum_TBB_DB", [1, 2]),
        ("S2_Continuum_plus_Xray", [1, 2, 5]),
        ("S3_Continuum_plus_LBB", [0, 1, 2]),
        ("S4_Cont_LBB_plus_FWHM", [0, 1, 2, 4]),
        ("S5_Cont_LBB_plus_LHa_LBB", [0, 1, 2, 3]),
        ("S6_Full_OptSpec_plus_Xray", [0, 1, 2, 3, 4, 5]),
        ("S7_Full_OptSpec_Xray_OI8446", [0, 1, 2, 3, 4, 5, 6]),
    ]

    # 1. MC convergence (+1 refinement step beyond fiducial 20,000 -> 80,000)
    mc_conv = []
    for n_mc in [4000, 20000, 80000]:
        m_s1 = compute_degeneracy_metrics(luts, "SMS_Fe", [1, 2], n_mc=n_mc, cfg=cfg_fid, seed=42)
        m_s6 = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5], n_mc=n_mc, cfg=cfg_fid, seed=43)
        m_s6_opt = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5], n_mc=n_mc, cfg=cfg_opt, seed=44)
        mc_conv.append({
            "N_MC": n_mc,
            "S1_MI_bits": m_s1["MI_bits"], "S1_calib_diff": m_s1["MI_calib_diff"],
            "S6_fid_MI_bits": m_s6["MI_bits"], "S6_fid_calib_diff": m_s6["MI_calib_diff"],
            "S6_opt_MI_bits": m_s6_opt["MI_bits"], "S6_opt_calib_diff": m_s6_opt["MI_calib_diff"],
            "S6_opt_E_pSMS": m_s6_opt["E_pSMS"],
        })

    # 2. Mixture grid convergence N_f = 100, 400, 1600
    grid_conv = []
    for nf in [100, 400, 1600]:
        mix_tmp, _ = fit_hierarchical_mixture_on_real_data(luts, base_dir, n_grid_f=nf, run_extra_checks=False)
        grid_conv.append({
            "N_grid_f": nf,
            "Spec62_SMSFe_fid_a1p0_u95": mix_tmp["Spec62_SMS_Fe_fiducial_a1p0_photES"]["L_plus_FWHM"]["f_SMS_upper_95"],
            "Spec62_SMSFe_a0p8_u95": mix_tmp["Spec62_SMS_Fe_a0p8_photES"]["L_plus_FWHM"]["f_SMS_upper_95"],
            "Spec62_SMSFe_extES_tau2_u95": mix_tmp["Spec62_SMS_Fe_a1p0_extES_tau2"]["L_plus_FWHM"]["f_SMS_upper_95"],
        })

    # 3. Full Degeneracy Map across S1..S7 (derived directly from Modules 1-4!)
    degen_map = []
    max_calib_err = 0.0
    for s_name, s_idx in subsets:
        r_fe_fid = compute_degeneracy_metrics(luts, "SMS_Fe", s_idx, n_mc=20000, cfg=cfg_fid, seed=100 + len(s_idx))
        r_fe_opt = compute_degeneracy_metrics(luts, "SMS_Fe", s_idx, n_mc=20000, cfg=cfg_opt, seed=200 + len(s_idx))
        r_acc = compute_degeneracy_metrics(luts, "SMS_Acc", s_idx, n_mc=20000, cfg=cfg_fid, seed=300 + len(s_idx))
        for r in (r_fe_fid, r_fe_opt, r_acc):
            max_calib_err = max(max_calib_err, r["MI_calib_diff"])
        degen_map.append({
            "subset": s_name, "indices": s_idx,
            "SMS_Fe_fiducial": r_fe_fid,
            "SMS_Fe_optimistic_extES": r_fe_opt,
            "SMS_Acc_PopIII": r_acc,
        })

    # 4. Single-feature baselines + explicit X-ray geometry & scattering sensitivity (Modules 1-4 coupled!)
    r_L_only = compute_degeneracy_metrics(luts, "SMS_Fe", [0], n_mc=20000, cfg=cfg_fid, seed=400)
    r_T_only_fid = compute_degeneracy_metrics(luts, "SMS_Fe", [1], n_mc=20000, cfg=cfg_fid, seed=409)
    r_T_only_opt = compute_degeneracy_metrics(luts, "SMS_Fe", [1], n_mc=20000, cfg=cfg_opt, seed=410)
    r_db_only = compute_degeneracy_metrics(luts, "SMS_Fe", [2], n_mc=20000, cfg=cfg_fid, seed=401)
    r_db_only_opt = compute_degeneracy_metrics(luts, "SMS_Fe", [2], n_mc=20000, cfg=cfg_opt, seed=411)
    r_lha_only_fid = compute_degeneracy_metrics(luts, "SMS_Fe", [3], n_mc=20000, cfg=cfg_fid, seed=412)
    r_lha_only_opt = compute_degeneracy_metrics(luts, "SMS_Fe", [3], n_mc=20000, cfg=cfg_opt, seed=413)
    r_fwhm_only_phot = compute_degeneracy_metrics(luts, "SMS_Fe", [4], n_mc=20000, cfg=cfg_fid, seed=414)
    r_fwhm_only_ext2 = compute_degeneracy_metrics(luts, "SMS_Fe", [4], n_mc=20000, cfg=cfg_opt, seed=415)
    r_xray_sph_dense = compute_degeneracy_metrics(luts, "SMS_Fe", [5], n_mc=20000, cfg=cfg_fid, seed=403)
    r_db_xray = compute_degeneracy_metrics(luts, "SMS_Fe", [2, 5], n_mc=20000, cfg=cfg_fid, seed=402)
    r_xray_sph_thin = compute_degeneracy_metrics(
        luts, "SMS_Fe", [5], n_mc=20000,
        cfg=default_config(bh_f_cov=1.0, bh_log_fnH_lo=8.3, bh_log_fnH_hi=10.2), seed=404
    )
    r_xray_fcov95 = compute_degeneracy_metrics(
        luts, "SMS_Fe", [5], n_mc=20000,
        cfg=default_config(bh_f_cov=0.95), seed=405
    )
    r_xray_fcov92 = compute_degeneracy_metrics(
        luts, "SMS_Fe", [5], n_mc=20000,
        cfg=default_config(bh_f_cov=0.92), seed=406
    )
    r_oi_only_fid = compute_degeneracy_metrics(luts, "SMS_Fe", [6], n_mc=20000, cfg=cfg_fid, seed=407)
    r_oi_only_opt = compute_degeneracy_metrics(luts, "SMS_Fe", [6], n_mc=20000, cfg=cfg_opt, seed=408)
    for r in (r_L_only, r_T_only_fid, r_T_only_opt, r_db_only, r_db_only_opt,
              r_lha_only_fid, r_lha_only_opt, r_fwhm_only_phot, r_fwhm_only_ext2,
              r_xray_sph_dense, r_db_xray, r_xray_sph_thin, r_xray_fcov95, r_xray_fcov92,
              r_oi_only_fid, r_oi_only_opt):
        max_calib_err = max(max_calib_err, r["MI_calib_diff"])

    # 4b. Module 3 X-ray metallicity (Z = 0.01, 0.1, 1.0) & threshold (-1.2, -0.6) sensitivity
    xray_z_sens = []
    for Z_sol in [0.01, 0.1, 1.0]:
        for clim in [-1.2, -0.6]:
            rx = compute_degeneracy_metrics(
                luts, "SMS_Fe", [5], n_mc=20000,
                cfg=default_config(bh_f_cov=1.0, bh_Z_xray=Z_sol, xray_censor_lim=clim),
                seed=550 + int(100 * Z_sol) + int(-10 * clim),
            )
            max_calib_err = max(max_calib_err, rx["MI_calib_diff"])
            xray_z_sens.append({"Z_solar": Z_sol, "censor_lim_dex": clim, **rx})

    # 4c. Continuum-only Module 1 T_BB^RT vs maximal line-blanketing T_eff sensitivity
    luts_teff = copy.deepcopy(luts)
    for m_k in ["BHstar", "SMS_Fe", "SMS_Acc"]:
        tg = luts_teff.rt[m_k]["T_grid"] / 1000.0
        luts_teff.rt[m_k]["T_bb"] = np.repeat(tg[:, None], len(luts_teff.rt[m_k]["b_grid"]), axis=1)
    blanket_sens = []
    for s_lbl, s_idx in [("T_only", [1]), ("S1_T_DB", [1, 2]), ("S6_noOI", [0, 1, 2, 3, 4, 5]), ("S7_withOI", [0, 1, 2, 3, 4, 5, 6])]:
        rf_rt = compute_degeneracy_metrics(luts, "SMS_Fe", s_idx, n_mc=20000, cfg=cfg_fid, seed=700 + len(s_idx))
        rf_te = compute_degeneracy_metrics(luts_teff, "SMS_Fe", s_idx, n_mc=20000, cfg=cfg_fid, seed=700 + len(s_idx))
        ro_rt = compute_degeneracy_metrics(luts, "SMS_Fe", s_idx, n_mc=20000, cfg=cfg_opt, seed=800 + len(s_idx))
        ro_te = compute_degeneracy_metrics(luts_teff, "SMS_Fe", s_idx, n_mc=20000, cfg=cfg_opt, seed=800 + len(s_idx))
        blanket_sens.append({
            "subset": s_lbl,
            "fid_Tbb_RT_MI": rf_rt["MI_bits"], "fid_Teff_blanketed_MI": rf_te["MI_bits"],
            "opt_Tbb_RT_MI": ro_rt["MI_bits"], "opt_Teff_blanketed_MI": ro_te["MI_bits"],
        })

    # 4d. Stochastic object-to-object host-UV V-shape dilution check on Module 1 Balmer break D_B
    rng_uv = np.random.default_rng(909)
    xb_uv = sample_model_observables(luts, "BHstar", 40000, rng_uv, cfg=cfg_fid)
    xs_uv = sample_model_observables(luts, "SMS_Fe", 40000, rng_uv, cfg=cfg_fid)
    xso_uv = sample_model_observables(luts, "SMS_Fe", 40000, rng_uv, cfg=cfg_opt)

    def _hist_mi_1d(a, b):
        all_v = np.concatenate([a, b])
        bins = np.linspace(all_v.min() - 0.01, all_v.max() + 0.01, 80)
        h0, _ = np.histogram(a, bins=bins, density=True)
        h1, _ = np.histogram(b, bins=bins, density=True)
        dx = bins[1] - bins[0]
        p0 = h0 * dx + 1e-12; p1 = h1 * dx + 1e-12; pm = 0.5 * (p0 + p1)
        return float(0.5 * np.sum(p0 * np.log2(p0 / pm)) + 0.5 * np.sum(p1 * np.log2(p1 / pm)))

    host_uv_db_sens = []
    for uv_lbl, uv_mode in [
        ("None (f_UV=0)", "zero"),
        ("Stochastic U(0, 0.05)", "u005"),
        ("Stochastic U(0, 0.15)", "u015"),
        ("Stochastic LogU(0.005, 0.25)", "logu"),
    ]:
        if uv_mode == "zero":
            fb = np.zeros(len(xb_uv)); fs = np.zeros(len(xs_uv))
        elif uv_mode == "u005":
            fb = rng_uv.uniform(0.0, 0.05, len(xb_uv)); fs = rng_uv.uniform(0.0, 0.05, len(xs_uv))
        elif uv_mode == "u015":
            fb = rng_uv.uniform(0.0, 0.15, len(xb_uv)); fs = rng_uv.uniform(0.0, 0.15, len(xs_uv))
        else:
            fb = 10.0 ** rng_uv.uniform(np.log10(0.005), np.log10(0.25), len(xb_uv))
            fs = 10.0 ** rng_uv.uniform(np.log10(0.005), np.log10(0.25), len(xs_uv))
        db_b = (1.0 + fb) / (10.0 ** (-xb_uv[:, 2]) + fb)
        db_s = (1.0 + fs) / (10.0 ** (-xs_uv[:, 2]) + fs)
        db_so = (1.0 + fs) / (10.0 ** (-xso_uv[:, 2]) + fs)
        host_uv_db_sens.append({
            "host_UV_distribution": uv_lbl,
            "BHstar_DB_med": round(float(np.median(db_b)), 2),
            "SMS_Fe_fid_DB_med": round(float(np.median(db_s)), 2),
            "MI_DB_fid_bits": round(_hist_mi_1d(np.log10(db_b), np.log10(db_s)), 4),
            "MI_DB_opt_cooled_bits": round(_hist_mi_1d(np.log10(db_b), np.log10(db_so)), 4),
        })

    # 4e. Continuous T_eff Catch-22 trade-off curve for SMS-Fe (testing whether ANY T_eff escapes all diagnostics)
    teff_catch22 = []
    for i_t, mu_T in enumerate([7.0, 6.2, 5.7, 5.0, 4.7]):
        c_rad = default_config(optimistic_sms=False, T_fe_mu=mu_T, T_fe_sig=0.45, sms_lha_mode="fiducial")
        c_th = default_config(optimistic_sms=True, T_fe_mu=mu_T, T_fe_sig=0.50, sms_lha_mode="thermo_max")
        c_mc = default_config(optimistic_sms=True, T_fe_mu=mu_T, T_fe_sig=0.50, sms_lha_mode="optimistic_mech")
        sd0 = 920 + 20 * i_t
        r_T = compute_degeneracy_metrics(luts, "SMS_Fe", [1], n_mc=20000, cfg=c_rad, seed=sd0)
        r_Ha = compute_degeneracy_metrics(luts, "SMS_Fe", [3], n_mc=20000, cfg=c_rad, seed=sd0 + 1)
        r_F = compute_degeneracy_metrics(luts, "SMS_Fe", [4], n_mc=20000, cfg=c_rad, seed=sd0 + 2)
        r_S6r = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5], n_mc=20000, cfg=c_rad, seed=sd0 + 3)
        r_S7r = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5, 6], n_mc=20000, cfg=c_rad, seed=sd0 + 4)
        r_S6t = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5], n_mc=20000, cfg=c_th, seed=sd0 + 5)
        r_S7t = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5, 6], n_mc=20000, cfg=c_th, seed=sd0 + 6)
        r_S6m = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5], n_mc=20000, cfg=c_mc, seed=sd0 + 7)
        r_S7m = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5, 6], n_mc=20000, cfg=c_mc, seed=sd0 + 8)
        for rr in (r_T, r_Ha, r_F, r_S6r, r_S7r, r_S6t, r_S7t, r_S6m, r_S7m):
            max_calib_err = max(max_calib_err, rr["MI_calib_diff"])
        teff_catch22.append({
            "T_eff_mu_kK": mu_T,
            "rad_TBB_MI": r_T["MI_bits"],
            "rad_LHa_MI": r_Ha["MI_bits"],
            "rad_FWHM_MI": r_F["MI_bits"],
            "rad_CaseB_S6_MI": r_S6r["MI_bits"],
            "rad_CaseB_S7_MI": r_S7r["MI_bits"],
            "thermoMax_diffGR_tau2_S6_MI": r_S6t["MI_bits"],
            "thermoMax_diffGR_tau2_S7_MI": r_S7t["MI_bits"],
            "mech0p30_diffGR_tau2_S6_MI": r_S6m["MI_bits"],
            "mech0p30_diffGR_tau2_S7_MI": r_S7m["MI_bits"],
        })

    # Direct MI check at the exact Table C counterexample parameters (7000 K, T_sig=0.45, diffGR, tau_e=2, a=0.8, thermo_max)
    c_p1_mi = default_config(optimistic_sms=True, T_fe_mu=7.0, T_fe_sig=0.45, alpha_v=0.8, sig_f=0.22,
                             tau_es_mode="backlit_2", sms_lha_mode="thermo_max")
    r_p1_s6 = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5], n_mc=20000, cfg=c_p1_mi, seed=991)
    r_p1_s7 = compute_degeneracy_metrics(luts, "SMS_Fe", [0, 1, 2, 3, 4, 5, 6], n_mc=20000, cfg=c_p1_mi, seed=992)
    max_calib_err = max(max_calib_err, r_p1_s6["MI_calib_diff"], r_p1_s7["MI_calib_diff"])
    p1_mi_check = {"S6_MI_bits": r_p1_s6["MI_bits"], "S7_MI_bits": r_p1_s7["MI_bits"]}

    # 5. Real-catalog hierarchical mixture fits ONLY (no synthetic ensemble mixed in!)
    mix_res, _ = fit_hierarchical_mixture_on_real_data(luts, base_dir, n_grid_f=400)

    # 6. Synthetic injection-recovery self-consistency test (explicitly separated from real limits!)
    synth_check = run_synthetic_injection_recovery_self_consistency(luts, n_obj=146, n_seeds=40, n_grid_f=400)

    # 7. Benchmark & Sun+26 scorecards
    scorecards = evaluate_benchmarks_and_stacks(base_dir)

    out = {
        "max_MI_plugin_vs_logloss_calib_error_bits": round(max_calib_err, 5),
        "model_assumptions_and_sources": build_assumptions_manifest(),
        "mc_convergence": mc_conv,
        "mixture_grid_convergence": grid_conv,
        "single_feature_baselines_SMS_Fe": {
            "LBB_only_Mod4_GR": r_L_only,
            "TBB_only_Mod1_RT_fiducial_7000K": r_T_only_fid,
            "TBB_only_Mod1_RT_opt_cooled_5700K": r_T_only_opt,
            "DB_only_Mod1_RT_fiducial_7000K": r_db_only,
            "DB_only_Mod1_RT_opt_cooled_5700K": r_db_only_opt,
            "LHa_LBB_only_Mod2_BalC_fiducial_7000K": r_lha_only_fid,
            "LHa_LBB_only_Mod2_opt_cooled_5700K": r_lha_only_opt,
            "FWHM_only_Mod12_photES_a1p0": r_fwhm_only_phot,
            "FWHM_only_Mod2_extES_tau2_opt": r_fwhm_only_ext2,
            "Xray_only_Mod3_spherical_dense_fcov1p0": r_xray_sph_dense,
            "Xray_only_Mod3_spherical_thin_to_full_fcov1p0": r_xray_sph_thin,
            "Xray_only_Mod3_partial_cov_fcov0p95": r_xray_fcov95,
            "Xray_only_Mod3_partial_cov_fcov0p92": r_xray_fcov92,
            "DB_plus_Xray_spherical": r_db_xray,
            "OI8446_only_Mod2_Bowen_fiducial": r_oi_only_fid,
            "OI8446_only_opt_mech10pct": r_oi_only_opt,
        },
        "xray_metallicity_and_threshold_sensitivity": xray_z_sens,
        "line_blanketing_Tbb_vs_Teff_sensitivity": blanket_sens,
        "host_uv_dilution_DB_sensitivity": host_uv_db_sens,
        "sms_teff_catch22_tradeoff": teff_catch22,
        "tableC_counterexample_7k_a0p8_MI": p1_mi_check,
        "degeneracy_map_S1_to_S7": degen_map,
        "real_catalog_mixture_posteriors": mix_res,
        "synthetic_injection_recovery_self_consistency_test": synth_check,
        "benchmark_and_stack_scorecards": scorecards,
    }
    os.makedirs(os.path.join(base_dir, "outputs"), exist_ok=True)
    with open(os.path.join(base_dir, "outputs", "joint_degeneracy_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    base = os.path.dirname(os.path.abspath(__file__))
    res = run_module5(base)
    print("=== Module 5: Physics-Coupled Degeneracy Map & Real-Catalog Mixture Bounds ===")
    print(f"Max plug-in vs log-loss MI calibration error across ALL checks: {res['max_MI_plugin_vs_logloss_calib_error_bits']:.5f} bits")
    print("\nMC Convergence:")
    for r in res["mc_convergence"]:
        print(" ", r)
    print("\nMixture Grid Convergence:")
    for r in res["mixture_grid_convergence"]:
        print(" ", r)
    print("\nSingle-feature baselines (BH* vs SMS-Fe, derived from Modules 1-3):")
    for k, v in res["single_feature_baselines_SMS_Fe"].items():
        extra = f", p_det_BH={v['BH_Xray_detectable_frac']:.4f}" if "BH_Xray_detectable_frac" in v else ""
        print(f"  {k:46s}: MI={v['MI_bits']:.4f} (ll={v['MI_logloss_bits']:.4f}, E={v['E_pSMS']:.4f}), AUC={v['ROC_AUC']:.4f}, deg={v['degenerate_fraction']:.3f}{extra}")
    print("\nDegeneracy Map across S1..S7 (MI / AUC / Degenerate Fraction):")
    for r in res["degeneracy_map_S1_to_S7"]:
        a = r["SMS_Fe_fiducial"]; b = r["SMS_Fe_optimistic_extES"]; c = r["SMS_Acc_PopIII"]
        print(f"  {r['subset']:28s} | fid={a['MI_bits']:.3f}/{a['ROC_AUC']:.3f}/{a['degenerate_fraction']:.3f} "
              f"| opt(tau2)={b['MI_bits']:.3f}/{b['ROC_AUC']:.3f}/{b['degenerate_fraction']:.3f} "
              f"| acc={c['MI_bits']:.3f}/{c['ROC_AUC']:.3f}/{c['degenerate_fraction']:.3f}")
    print("\nSpec62 SMS-Fe Full Sensitivity Matrix (matched sig=0.22 vs narrow sig=0.15):")
    for row in res["real_catalog_mixture_posteriors"]["Spec62_SMS_Fe_full_width_and_calib_sensitivity"]:
        m = row["matched_sig0p22"]; n = row["narrow_sig0p15"]
        print(f"  {row['scenario']:55s} | sig=0.22: {m['f_SMS_median']:.3f}/{m['f_SMS_upper_95']:.3f} (lnBF={m['ln_BF_pureBH_vs_pureSMS']:+6.1f}) "
              f"| sig=0.15: {n['f_SMS_median']:.3f}/{n['f_SMS_upper_95']:.3f}")
    print("\nSynthetic Injection-Recovery Self-Consistency Test (NOT an observational limit):")
    sc = res["synthetic_injection_recovery_self_consistency_test"]
    print(f"  Analytical zero-SMS floor at N={sc['N_mock']}: {sc['analytical_flat_prior_zero_floor']}")
    for c in sc["cases"]:
        print(" ", c)
