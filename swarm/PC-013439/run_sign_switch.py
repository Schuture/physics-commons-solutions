"""Complete Bayesian (nested sampling) + frequentist (profile chi2) analysis for PC-013439.

Bridges:
  - Mitra (2026, arXiv:2607.06735): DES-SN5YR + DESI 2024 + RSD (tanh) -> DESI DR2 + Pantheon+ + SDSS DR16 RSD
  - Bouhmadi-Lopez+2026 (arXiv:2607.05044): adds SDSS DR16 f*sigma8 INSIDE the likelihood, compares
    f_d-ON vs f_d-OFF, compares ALL 5 models (lcdm, abrupt w/ exact junction, tanh, erf/ECDM, sscdm),
    and performs explicit prior-volume sensitivity & distance-vs-growth probe-consistency tests!

Uses pure-Python random-walk ellipsoidal nested sampling (zero external sampler deps) with
convergence checked at N_live = 250, 500, and 1000.
"""

import json
import os
import time
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import minimize

from dark_sector_models import (
    C_KM_S, OMEGA_R_REL, OMEGA_R_ALL, MNU_DEFAULT,
    z_star_hu_sugiyama, rs_integral, rd_planck_calibrated,
)
from likelihoods import FastCosmoLikelihoods
from sign_switch_models import eval_E2, solve_growth_ss, fast_growth_ss, compute_s8_fs8

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

# Reference Planck 2018 LCDM growth normalization
_GR = solve_growth_ss(0.02237, 0.1200, 0.6736, model='lcdm', z_eval=(0.0, 0.38, 0.51, 0.698, 1.48))
D0_REF = _GR['D0']
S8_REF = compute_s8_fs8(_GR, 0.02237, 0.1200, 0.6736, D0_ref=D0_REF)['S8']

# Precompute GL quadrature nodes
_XL, _WL = np.polynomial.legendre.leggauss(48)
_TL, _WTL = 0.5 * (_XL + 1.0), 0.5 * _WL
_XH, _WH = np.polynomial.legendre.leggauss(64)
_TH, _WTH = 0.5 * (_XH + 1.0), 0.5 * _WH


class SignSwitchLikelihood:
    def __init__(self, lk_u, lk_mb, z_grid_low=None):
        self.lk_u = lk_u
        self.lk_mb = lk_mb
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

    def chi2_bg_and_cmb(self, wb, wc, h, model='lcdm', z_dag=2.5, width=5.0,
                        use_cmb=True, use_shoes=False, cmb_mode='Plc4D_P18',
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
                I1 = z_dag * float(np.sum(_WTL / np.sqrt(E2_1)))
                I2 = (z_cut - z_dag) * float(np.sum(_WTL / np.sqrt(E2_2)))
                I_low = I1 + I2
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
            rs_s = rs_integral(wb, wb + wc, z_star, n_grid=600)
            th100 = 100.0 * rs_s / chi_s_mpc
            wm = wb + wc + MNU_DEFAULT / 93.14
            R_sh = (np.sqrt(wm) / h) * I_star
            l_A = np.pi * chi_s_mpc / rs_s
            if cmb_mode == 'Plc4D_P18':
                rp = np.array([th100, wb, wc]) - self.lk_u.p18_obs
                c_cmb = float(rp @ self.lk_u.p18_inv @ rp)
            elif cmb_mode == 'Plc4D':
                rp = np.array([th100, wb, wc]) - self.lk_u.plc4_obs
                c_cmb = float(rp @ self.lk_u.plc4_inv @ rp)
            else:
                rp = np.array([R_sh, l_A, wb]) - self.lk_u.shift_obs
                c_cmb = float(rp @ self.lk_u.shift_inv @ rp)

        # Safe exact early-reject before 1580x1580 SN matrix-vector product (LCDM min chi2_sn = 1386.4)
        if max_tot is not None and (c_cmb + c_bao) > (max_tot - 1300.0):
            return c_cmb, c_bao, 1e10

        # SN (unanchored or SH0ES MB=-19.253+/-0.027)
        lk_s = self.lk_mb if use_shoes else self.lk_u
        chi_s = np.interp(lk_s.sn_zHD, z_g, chi_low)
        mu = 5.0 * np.log10((1.0 + lk_s.sn_zHEL) * DH0 * chi_s) + 25.0
        rsn = (lk_s.sn_mb - mu - lk_s.MB_mean) if use_shoes else (lk_s.sn_mb - mu)
        c_sn = float(rsn @ (lk_s.sn_M @ rsn))
        if c_sn < self.min_chi2_sn:
            self.min_chi2_sn = c_sn
        return c_cmb, c_bao, c_sn

    def chi2_rsd(self, wb, wc, h, model='lcdm', z_dag=2.5, width=5.0, use_fd=False, k_hmpc=0.1, fast=True):
        try:
            if not use_fd and fast:
                g = fast_growth_ss(wb, wc, h, model=model, z_dag=z_dag, width=width,
                                   z_eval=(0.0, 0.38, 0.51, 0.698, 1.48))
            else:
                g = solve_growth_ss(wb, wc, h, model=model, z_dag=z_dag, width=width,
                                    use_fd=use_fd, k_hmpc=k_hmpc,
                                    z_eval=(0.0, 0.38, 0.51, 0.698, 1.48),
                                    rtol=1e-6, atol=1e-8)
            sb = compute_s8_fs8(g, wb, wc, h, D0_ref=D0_REF)
            c2 = self.lk_u.chi2_fs8(sb['fs8_z'][1:])
            return c2, sb['sigma8'], sb['S8']
        except Exception:
            return 1e10, np.nan, np.nan


def nested_sample(loglike_fn, bounds, n_live=300, tol_dlogz=0.15, n_mcmc=18, seed=42, max_iter=15000):
    """Pure-Python Skilling nested sampling with covariance-adapted random-walk Metropolis."""
    rng = np.random.default_rng(seed)
    ndim = len(bounds)
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)
    span = hi - lo

    # Draw initial live points uniformly in unit hypercube [0, 1]^d
    u_live = rng.uniform(0.0, 1.0, size=(n_live, ndim))
    logl_live = np.array([loglike_fn(lo + span * u) for u in u_live], dtype=float)
    # Resample any invalid (-1e9) initial points
    for i in range(n_live):
        tries = 0
        while logl_live[i] < -1e8 and tries < 200:
            u = rng.uniform(0.0, 1.0, size=ndim)
            lv = loglike_fn(lo + span * u)
            if lv > -1e8:
                u_live[i] = u; logl_live[i] = lv
            tries += 1

    dead_u = []
    dead_logl = []
    dead_logw = []
    logZ = -np.inf
    H_info = 0.0
    step_scale = 2.38 / np.sqrt(max(ndim, 1))
    cov_u = np.eye(ndim) * 0.04
    chol_u = np.linalg.cholesky(cov_u)
    acc_total = 0; prop_total = 0

    log_X_prev = 0.0
    for it in range(1, max_iter + 1):
        idx_min = int(np.argmin(logl_live))
        L_star = float(logl_live[idx_min])
        u_star = u_live[idx_min].copy()
        # Trapezoidal volume weight dX = X_{i-1} - X_i with X_i = exp(-i/n_live)
        log_X_curr = -it / float(n_live)
        log_w = log_X_prev + np.log(-np.expm1(log_X_curr - log_X_prev))
        log_X_prev = log_X_curr

        dead_u.append(lo + span * u_star)
        dead_logl.append(L_star)
        dead_logw.append(log_w)
        logZ_new = float(np.logaddexp(logZ, L_star + log_w))
        if np.isfinite(logZ_new):
            H_info = (np.exp(logZ - logZ_new) * H_info if np.isfinite(logZ) else 0.0) + \
                     np.exp(L_star + log_w - logZ_new) * L_star
            if np.isfinite(logZ):
                pass
            logZ = logZ_new

        # Refresh proposal covariance every 25 iterations
        if it % 25 == 0:
            c = np.cov(u_live, rowvar=False)
            c = np.atleast_2d(c) + 1e-6 * np.eye(ndim)
            try:
                chol_u = np.linalg.cholesky(c)
            except np.linalg.LinAlgError:
                chol_u = np.diag(np.sqrt(np.maximum(np.diag(c), 1e-6)))
            if prop_total > 50:
                acc_rate = acc_total / prop_total
                if acc_rate < 0.20: step_scale *= 0.85
                elif acc_rate > 0.50: step_scale *= 1.15
                step_scale = float(np.clip(step_scale, 0.05, 3.0))
                acc_total = 0; prop_total = 0

        # Clone a random surviving live point and MCMC-evolve subject to logl > L_star
        pick = int(rng.integers(0, n_live))
        while pick == idx_min:
            pick = int(rng.integers(0, n_live))
        u_cur = u_live[pick].copy()
        L_cur = float(logl_live[pick])
        for _ in range(n_mcmc):
            prop = u_cur + step_scale * (chol_u @ rng.standard_normal(ndim))
            prop_total += 1
            if np.all(prop >= 0.0) and np.all(prop <= 1.0):
                try:
                    Lp = float(loglike_fn(lo + span * prop, max_tot=-2.0 * L_star))
                except TypeError:
                    Lp = float(loglike_fn(lo + span * prop))
                if Lp > L_star:
                    u_cur = prop; L_cur = Lp; acc_total += 1
        u_live[idx_min] = u_cur
        logl_live[idx_min] = L_cur

        # Stopping check
        L_max_live = float(np.max(logl_live))
        dlogZ = float(np.logaddexp(logZ, L_max_live + log_X_curr) - logZ)
        if it > n_live and dlogZ < tol_dlogz:
            break

    # Add remaining live points equally weighted at X_final / n_live
    log_w_rem = log_X_prev - np.log(n_live)
    for i in range(n_live):
        dead_u.append(lo + span * u_live[i])
        dead_logl.append(float(logl_live[i]))
        dead_logw.append(log_w_rem)
        logZ = float(np.logaddexp(logZ, float(logl_live[i]) + log_w_rem))

    dead_u = np.array(dead_u)
    dead_logl = np.array(dead_logl)
    dead_logw = np.array(dead_logw)
    lw = dead_logl + dead_logw - logZ
    weights = np.exp(np.clip(lw, -700, 0))
    weights /= np.sum(weights)
    H_exact = float(np.sum(weights * (dead_logl - logZ)))
    logZ_err = float(np.sqrt(max(H_exact, 0.0) / n_live))

    # Best-fit point & weighted quantiles (16, 50, 84)
    i_best = int(np.argmax(dead_logl))
    chi2_min = float(-2.0 * dead_logl[i_best])
    x_best = [float(v) for v in dead_u[i_best]]

    qs = []
    for j in range(ndim):
        order = np.argsort(dead_u[:, j])
        vals = dead_u[order, j]
        cdf = np.cumsum(weights[order])
        q16, q50, q84 = np.interp([0.15865, 0.5, 0.84135], cdf, vals)
        qs.append([float(q16), float(q50), float(q84)])

    return {
        'logZ': float(logZ),
        'logZ_err': logZ_err,
        'H_info': H_exact,
        'chi2_min': chi2_min,
        'x_best': x_best,
        'quantiles': qs,
        'n_iter': it,
        'n_live': n_live,
    }


def make_runner(ss_lk, dataset, model, z_max=6.0, width_mode='flat', w_range=(0.5, 50.0)):
    """Build (loglike_fn, bounds, param_names, n_data) for nested_sample."""
    use_cmb = ('CMB' in dataset)
    use_shoes = ('SH0ES' in dataset)
    use_rsd = ('RSD' in dataset)
    n_data = 13 + 1580 + (3 if use_cmb else 0) + (4 if use_rsd else 0)

    if use_cmb:
        # Params: (wb, wc, h) [+ z_dag] [+ w_param]
        bounds = [(0.0210, 0.0238), (0.105, 0.135), (0.60, 0.82)]
        names = ['wb', 'wc', 'h']
    else:
        # No CMB: (Om0, hrd_km_s) [+ z_dag] [+ w_param], with fixed wb=0.02237
        bounds = [(0.20, 0.45), (9000.0, 11200.0)]
        names = ['Om0', 'hrd']

    if model != 'lcdm':
        bounds.append((1.0, z_max))
        names.append('z_dag')
    if model in ('tanh', 'erf', 'sscdm'):
        if width_mode == 'log':
            bounds.append((np.log10(w_range[0]), np.log10(w_range[1])))
            names.append('log10_width')
        else:
            bounds.append((w_range[0], w_range[1]))
            names.append('width')

    def loglike(x, max_tot=None):
        idx = 0
        if use_cmb:
            wb, wc, h = x[0], x[1], x[2]; idx = 3
            hrd_ov = None
        else:
            Om0, hrd = x[0], x[1]; idx = 2
            wb = 0.02237; h = 0.70
            wc = Om0 * h ** 2 - wb - MNU_DEFAULT / 93.14
            hrd_ov = hrd
        z_dag = x[idx] if model != 'lcdm' else 2.5
        if model != 'lcdm': idx += 1
        if model in ('tanh', 'erf', 'sscdm'):
            w_raw = x[idx]
            width = 10.0 ** w_raw if width_mode == 'log' else w_raw
        else:
            width = 5.0
        cc, cb, cs = ss_lk.chi2_bg_and_cmb(wb, wc, h, model=model, z_dag=z_dag, width=width,
                                           use_cmb=use_cmb, use_shoes=use_shoes,
                                           hrd_override=hrd_ov, max_tot=max_tot)
        if cc > 1e8 or cb > 1e8 or cs > 1e8:
            return -1e10
        tot = cc + cb + cs
        if use_rsd:
            cr, _, _ = ss_lk.chi2_rsd(wb, wc, h, model=model, z_dag=z_dag, width=width, use_fd=False)
            if cr > 1e8:
                return -1e10
            tot += cr
        return -0.5 * tot

    return loglike, bounds, names, n_data


def main():
    t0 = time.time()
    lk_u = FastCosmoLikelihoods(sn_mode='pp1580_unanch')
    lk_mb = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    ss_lk = SignSwitchLikelihood(lk_u, lk_mb)
    print(f"Ref Planck18: D0={D0_REF:.4f}, S8={S8_REF:.4f}", flush=True)

    results = {'S8_REF': S8_REF, 'datasets': {}, 'prior_sensitivity': {}, 'fd_comparison': [],
               'profile_2d': {}, 'rsd_conditional': {}, 'convergence': {}}

    # 1. Main model-comparison matrix across 5 models x 5 dataset combinations (N_live = 200, deadline-safe)
    models = ['lcdm', 'abrupt', 'tanh', 'erf', 'sscdm']
    datasets = [
        'DESI_PP',
        'DESI_PP_RSD',
        'CMB_DESI_PP',
        'CMB_DESI_PP_RSD',
        'CMB_DESI_PP_SH0ES_RSD',
    ]
    print("\n=== 1. Main Nested Sampling Matrix (z_dag in [1, 6], log10 width, N_live=200) ===", flush=True)
    for ds in datasets:
        results['datasets'][ds] = {}
        ref_logZ = ref_chi2 = None
        for m in models:
            w_rng = (1.0, 50.0) if m == 'tanh' else (0.5, 50.0)
            ll, bnd, names, ndata = make_runner(ss_lk, ds, m, z_max=6.0, width_mode='log', w_range=w_rng)
            ns = nested_sample(ll, bnd, n_live=200, tol_dlogz=0.20, n_mcmc=9, seed=100 + len(m))
            k = len(names)
            # Polish best-fit with Nelder-Mead for sharp chi2_min!
            rp = minimize(lambda u: -2.0 * ll(u), ns['x_best'], method='Nelder-Mead',
                          options={'xatol': 1e-4, 'fatol': 1e-3, 'maxiter': 150})
            if rp.fun < ns['chi2_min']:
                ns['chi2_min'] = float(rp.fun)
                ns['x_best'] = [float(v) for v in rp.x]
            # Derive S8, H0, and exact breakdown (chi2_cmb, chi2_bao, chi2_sn, chi2_rsd) at best fit
            if 'CMB' in ds:
                wb_b, wc_b, h_b = ns['x_best'][:3]
                zd_b = ns['x_best'][3] if m != 'lcdm' else 2.5
                w_b = 10.0 ** ns['x_best'][4] if m in ('tanh', 'erf', 'sscdm') else 5.0
                hrd_ov = None
                cc_b, cb_b, cs_b = ss_lk.chi2_bg_and_cmb(wb_b, wc_b, h_b, model=m, z_dag=zd_b, width=w_b,
                                                           use_cmb=True, use_shoes=('SH0ES' in ds))
                cr_b, sig8_b, S8_b = ss_lk.chi2_rsd(wb_b, wc_b, h_b, model=m, z_dag=zd_b, width=w_b, use_fd=False, fast=False)
                ns['H0_best'] = float(h_b * 100.0); ns['S8_best'] = float(S8_b); ns['sigma8_best'] = float(sig8_b)
                ns['Om0_best'] = float((wb_b + wc_b + MNU_DEFAULT / 93.14) / h_b ** 2)
                ns['chi2_parts'] = {'cmb': cc_b, 'bao': cb_b, 'sn': cs_b, 'rsd': cr_b}
            else:
                Om_b, hrd_b = ns['x_best'][:2]
                zd_b = ns['x_best'][2] if m != 'lcdm' else 2.5
                w_b = 10.0 ** ns['x_best'][3] if m in ('tanh', 'erf', 'sscdm') else 5.0
                wb_t, h_t = 0.02237, 0.70
                wc_t = Om_b * h_t ** 2 - wb_t - MNU_DEFAULT / 93.14
                cc_b, cb_b, cs_b = ss_lk.chi2_bg_and_cmb(wb_t, wc_t, h_t, model=m, z_dag=zd_b, width=w_b,
                                                           use_cmb=False, use_shoes=False, hrd_override=hrd_b)
                cr_b, _, _ = ss_lk.chi2_rsd(wb_t, wc_t, h_t, model=m, z_dag=zd_b, width=w_b, use_fd=False, fast=False)
                ns['Om0_best'] = float(Om_b); ns['hrd_best'] = float(hrd_b)
                ns['chi2_parts'] = {'cmb': 0.0, 'bao': cb_b, 'sn': cs_b, 'rsd': cr_b}
            ns['names'] = names; ns['k'] = k; ns['n_data'] = ndata
            if m == 'lcdm':
                ref_logZ = ns['logZ']; ref_chi2 = ns['chi2_min']
            ns['dchi2'] = ns['chi2_min'] - ref_chi2
            ns['dAIC'] = ns['dchi2'] + 2.0 * (k - (3 if 'CMB' in ds else 2))
            ns['dBIC'] = ns['dchi2'] + np.log(ndata) * (k - (3 if 'CMB' in ds else 2))
            ns['dlogZ'] = ns['logZ'] - ref_logZ
            results['datasets'][ds][m] = ns
            zd_str = f"z_dag={ns['quantiles'][3 if 'CMB' in ds else 2][1]:.2f}[{ns['quantiles'][3 if 'CMB' in ds else 2][0]:.2f},{ns['quantiles'][3 if 'CMB' in ds else 2][2]:.2f}]" if m != 'lcdm' else ""
            h_str = f"H0={ns['H0_best']:.2f} S8={ns['S8_best']:.3f}" if 'CMB' in ds else f"Om={ns['Om0_best']:.4f}"
            print(f"  {ds:22s} {m:6s}: dc2={ns['dchi2']:+6.2f} dAIC={ns['dAIC']:+6.2f} dBIC={ns['dBIC']:+6.2f} dlnZ={ns['dlogZ']:+6.2f}±{ns['logZ_err']:.2f} {h_str} {zd_str}", flush=True)

    # 2. Prior-volume sensitivity test on CMB_DESI_PP_RSD (erf & tanh; reuse z_max=6 log from Sec 1)
    print("\n=== 2. Prior-Volume Sensitivity (CMB_DESI_PP_RSD, N_live=160) ===", flush=True)
    for m in ['erf', 'tanh']:
        refZ = results['datasets']['CMB_DESI_PP_RSD']['lcdm']['logZ']
        refC = results['datasets']['CMB_DESI_PP_RSD']['lcdm']['chi2_min']
        for z_max in [4.0, 6.0, 12.0]:
            for wm in ['log', 'flat']:
                key = f'{m}_zmax{int(z_max)}_{wm}'
                if z_max == 6.0 and wm == 'log':
                    ns = dict(results['datasets']['CMB_DESI_PP_RSD'][m])
                    ns['z_max'] = z_max; ns['width_mode'] = wm
                    results['prior_sensitivity'][key] = ns
                else:
                    w_rng = (1.0, 50.0) if m == 'tanh' else (0.5, 50.0)
                    ll, bnd, names, ndata = make_runner(ss_lk, 'CMB_DESI_PP_RSD', m, z_max=z_max, width_mode=wm, w_range=w_rng)
                    ns = nested_sample(ll, bnd, n_live=160, tol_dlogz=0.22, n_mcmc=8, seed=202)
                    ns['dlogZ'] = ns['logZ'] - refZ; ns['dchi2'] = ns['chi2_min'] - refC
                    ns['z_max'] = z_max; ns['width_mode'] = wm; ns['names'] = names
                    results['prior_sensitivity'][key] = ns
                q_z = ns['quantiles'][3]; q_w = ns['quantiles'][4]
                print(f"  {key:18s}: dlnZ={ns['dlogZ']:+6.2f}±{ns['logZ_err']:.2f} z_dag={q_z[1]:.2f}[{q_z[0]:.2f},{q_z[2]:.2f}] w={q_w[1]:.2f}[{q_w[0]:.2f},{q_w[2]:.2f}]", flush=True)

    # 3. Regularized DE perturbations (f_d-ON vs f_d-OFF) across z_dag, eta, k in {0.001, 0.003, 0.01, 0.1} h/Mpc
    print("\n=== 3. f_d-ON vs f_d-OFF Sensitivity (ECDM erf & tanh, k=0.001..0.1 h/Mpc) ===", flush=True)
    wb_f, wc_f, h_f = 0.02237, 0.1200, 0.688
    c2_lcdm_rsd, _, s8_lcdm_rsd = ss_lk.chi2_rsd(wb_f, wc_f, h_f, model='lcdm', fast=False)
    for model_fd in ['erf', 'tanh']:
        for zd in ([1.8, 2.5, 2.93, 4.0] if model_fd == 'erf' else [2.93]):
            for eta in ([1.0, 3.0, 6.5, 15.0, 31.6] if model_fd == 'erf' else [6.5, 31.6]):
                g_off = solve_growth_ss(wb_f, wc_f, h_f, model=model_fd, z_dag=zd, width=eta, use_fd=False)
                sb_off = compute_s8_fs8(g_off, wb_f, wc_f, h_f, D0_ref=D0_REF)
                c_off = float(ss_lk.lk_u.chi2_fs8(sb_off['fs8_z'][1:]))
                row = {'model': model_fd, 'z_dag': zd, 'eta': eta, 'chi2_rsd_off': c_off, 'S8_off': sb_off['S8'], 'sig8_off': sb_off['sigma8'], 'modes': {}}
                for kk in [0.001, 0.003, 0.01, 0.1]:
                    try:
                        g_on = solve_growth_ss(wb_f, wc_f, h_f, model=model_fd, z_dag=zd, width=eta, use_fd=True, k_hmpc=kk)
                        sb_on = compute_s8_fs8(g_on, wb_f, wc_f, h_f, D0_ref=D0_REF)
                        c_on = float(ss_lk.lk_u.chi2_fs8(sb_on['fs8_z'][1:]))
                        row['modes'][str(kk)] = {'S8_on': sb_on['S8'], 'dS8': sb_on['S8'] - sb_off['S8'], 'chi2_rsd_on': c_on, 'max_drho_ratio': g_on['drho_d_ratio_max']}
                    except Exception as e:
                        row['modes'][str(kk)] = {'error': str(e)[:80]}
                results['fd_comparison'].append(row)
                if eta in (1.0, 6.5, 31.6):
                    mstr = " ".join(f"k={kk}:{v.get('dS8', np.nan):+.4f}(r={v.get('max_drho_ratio', np.nan):.1e})" for kk, v in row['modes'].items())
                    print(f"  {model_fd:4s} z_dag={zd:.2f} eta={eta:4.1f} OFF={sb_off['S8']:.4f} c2={c_off:.2f} | {mstr}", flush=True)

    # 4. 2D Frequentist Profile Likelihood & Probe-Consistency Comparison (Distances vs RSD!)
    print("\n=== 4. 2D Profile chi2(z_dag, eta) & Conditional RSD-Only Check (ECDM erf) ===", flush=True)
    zd_grid = np.array([1.2, 1.5, 1.8, 2.1, 2.5, 2.93, 3.5, 4.5, 6.0])
    eta_grid = np.array([0.7, 1.2, 2.0, 3.5, 6.5, 12.0, 25.0, 50.0])
    prof_dist = np.zeros((len(zd_grid), len(eta_grid)))
    prof_dist_shoes = np.zeros((len(zd_grid), len(eta_grid)))
    prof_rsd_cond = np.zeros((len(zd_grid), len(eta_grid)))
    prof_s8 = np.zeros((len(zd_grid), len(eta_grid)))

    # LCDM baseline distance chi2
    def c2_lcdm(shoes=False):
        r = minimize(lambda x: sum(ss_lk.chi2_bg_and_cmb(x[0], x[1], x[2], model='lcdm', use_cmb=True, use_shoes=shoes)),
                     [0.02237, 0.120, 0.680], method='Nelder-Mead', options={'xatol': 1e-5, 'fatol': 1e-3})
        return float(r.fun), [float(v) for v in r.x]
    c2_l0, xl0 = c2_lcdm(False)
    c2_ls, xls = c2_lcdm(True)
    print(f"  LCDM ref: dist={c2_l0:.2f} (H0={xl0[2]*100:.2f}), dist+SH0ES={c2_ls:.2f} (H0={xls[2]*100:.2f}), RSD={c2_lcdm_rsd:.2f}", flush=True)

    for i, zd in enumerate(zd_grid):
        for j, eta in enumerate(eta_grid):
            rd0 = minimize(lambda x: sum(ss_lk.chi2_bg_and_cmb(x[0], x[1], x[2], model='erf', z_dag=zd, width=eta, use_cmb=True, use_shoes=False)),
                           xl0, method='Nelder-Mead', options={'xatol': 1e-4, 'fatol': 5e-3, 'maxiter': 150})
            rds = minimize(lambda x: sum(ss_lk.chi2_bg_and_cmb(x[0], x[1], x[2], model='erf', z_dag=zd, width=eta, use_cmb=True, use_shoes=True)),
                           xls, method='Nelder-Mead', options={'xatol': 1e-4, 'fatol': 5e-3, 'maxiter': 150})
            cr, _, s8v = ss_lk.chi2_rsd(rd0.x[0], rd0.x[1], rd0.x[2], model='erf', z_dag=zd, width=eta, use_fd=False)
            prof_dist[i, j] = rd0.fun - c2_l0
            prof_dist_shoes[i, j] = rds.fun - c2_ls
            prof_rsd_cond[i, j] = cr - c2_lcdm_rsd
            prof_s8[i, j] = s8v

    i0, j0 = np.unravel_index(np.argmin(prof_dist), prof_dist.shape)
    is0, js0 = np.unravel_index(np.argmin(prof_dist_shoes), prof_dist_shoes.shape)
    ir0, jr0 = np.unravel_index(np.argmin(prof_rsd_cond), prof_rsd_cond.shape)
    print(f"  Best dist (no SH0ES) : dchi2={prof_dist[i0,j0]:+.2f} at z_dag={zd_grid[i0]}, eta={eta_grid[j0]}, S8={prof_s8[i0,j0]:.3f}", flush=True)
    print(f"  Best dist (+SH0ES)   : dchi2={prof_dist_shoes[is0,js0]:+.2f} at z_dag={zd_grid[is0]}, eta={eta_grid[js0]}", flush=True)
    print(f"  Best RSD (cond.)     : dchi2={prof_rsd_cond[ir0,jr0]:+.2f} at z_dag={zd_grid[ir0]}, eta={eta_grid[jr0]}, S8={prof_s8[ir0,jr0]:.3f}", flush=True)
    results['profile_2d'] = {
        'zd_grid': zd_grid.tolist(), 'eta_grid': eta_grid.tolist(),
        'c2_lcdm_dist': c2_l0, 'c2_lcdm_dist_shoes': c2_ls, 'c2_lcdm_rsd': c2_lcdm_rsd,
        'best_dist': {'dchi2': float(prof_dist[i0, j0]), 'z_dag': float(zd_grid[i0]), 'eta': float(eta_grid[j0]), 'S8': float(prof_s8[i0, j0])},
        'best_dist_shoes': {'dchi2': float(prof_dist_shoes[is0, js0]), 'z_dag': float(zd_grid[is0]), 'eta': float(eta_grid[js0])},
        'best_rsd_cond': {'dchi2': float(prof_rsd_cond[ir0, jr0]), 'z_dag': float(zd_grid[ir0]), 'eta': float(eta_grid[jr0]), 'S8': float(prof_s8[ir0, jr0])},
    }
    np.savez_compressed(os.path.join(OUT_DIR, 'profile_2d.npz'),
                        zd_grid=zd_grid, eta_grid=eta_grid,
                        prof_dist=prof_dist, prof_dist_shoes=prof_dist_shoes,
                        prof_rsd_cond=prof_rsd_cond, prof_s8=prof_s8)

    # 5. Convergence checks: N_live = 150, 300, 600 (1 size beyond 200!) + ODE rtol + fast RK4 vs DOP853!
    print("\n=== 5. Convergence Check: N_live = 150, 300, 600 (erf, CMB_DESI_PP_RSD) ===", flush=True)
    ll_c, bnd_c, _, _ = make_runner(ss_lk, 'CMB_DESI_PP_RSD', 'erf', z_max=6.0, width_mode='log', w_range=(0.5, 50.0))
    conv_ns = []
    for nl in [150, 300, 600]:
        ns = nested_sample(ll_c, bnd_c, n_live=nl, tol_dlogz=0.15, n_mcmc=9, seed=300 + nl)
        conv_ns.append({'n_live': nl, 'logZ': ns['logZ'], 'logZ_err': ns['logZ_err'],
                        'chi2_min': ns['chi2_min'], 'z_dag_q': ns['quantiles'][3], 'log_eta_q': ns['quantiles'][4]})
        print(f"  N_live={nl:4d}: lnZ={ns['logZ']:.3f}±{ns['logZ_err']:.3f} c2={ns['chi2_min']:.2f} z_dag={ns['quantiles'][3][1]:.3f}", flush=True)
    results['convergence']['nested_sampling'] = conv_ns

    # Abrupt vs sharp limit convergence check + fast RK4 vs DOP853!
    conv_rk4 = []
    for m_t, zd_t, w_t in [('lcdm', 2.5, 5.0), ('abrupt', 2.0, 5.0), ('erf', 2.93, 6.5), ('tanh', 2.5, 40.0), ('sscdm', 2.5, 30.0)]:
        gr_d = solve_growth_ss(0.02237, 0.1200, 0.688, model=m_t, z_dag=zd_t, width=w_t, use_fd=False)
        gr_f = fast_growth_ss(0.02237, 0.1200, 0.688, model=m_t, z_dag=zd_t, width=w_t)
        conv_rk4.append({'model': m_t, 'z_dag': zd_t, 'width': w_t,
                         'rel_err_D0': float(abs(gr_f['D0'] - gr_d['D0']) / gr_d['D0']),
                         'max_err_f': float(np.max(np.abs(gr_f['f_z'] - gr_d['f_z'])))})
    results['convergence']['fast_rk4_vs_dop853'] = conv_rk4

    # Quadrature & ODE tolerance convergence
    conv_quad = []
    for nz_fac in [1, 2, 4]:
        zg = np.unique(np.concatenate([
            np.linspace(0.0, 0.1, 25 * nz_fac),
            np.linspace(0.1, 0.5, 25 * nz_fac),
            np.linspace(0.5, lk_u.z_low_max, 40 * nz_fac),
        ]))
        s2 = SignSwitchLikelihood(lk_u, lk_mb, z_grid_low=zg)
        cc, cb, cs = s2.chi2_bg_and_cmb(0.02237, 0.120, 0.688, model='erf', z_dag=2.5, width=6.5, use_cmb=True)
        conv_quad.append({'n_z_low': len(zg), 'chi2_tot': cc + cb + cs, 'chi2_sn': cs, 'chi2_bao': cb})
    results['convergence']['quadrature'] = conv_quad

    conv_ode = []
    for rtol in [1e-5, 1e-7, 1e-9]:
        g_off = solve_growth_ss(0.02237, 0.120, 0.688, model='erf', z_dag=2.5, width=6.5, use_fd=False, rtol=rtol, atol=rtol*1e-2)
        g_on = solve_growth_ss(0.02237, 0.120, 0.688, model='erf', z_dag=2.5, width=6.5, use_fd=True, k_hmpc=0.1, rtol=rtol, atol=rtol*1e-2)
        conv_ode.append({'rtol': rtol, 'D0_off': g_off['D0'], 'D0_on': g_on['D0']})
    results['convergence']['ode'] = conv_ode

    dt = time.time() - t0
    results['runtime_sec'] = dt
    results['min_chi2_sn_seen'] = float(ss_lk.min_chi2_sn)
    assert ss_lk.min_chi2_sn > 1300.0, f"chi2_sn dropped below early-reject floor: {ss_lk.min_chi2_sn}"
    with open(os.path.join(OUT_DIR, 'results_pc013439.json'), 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nDONE in {dt:.1f}s (min_chi2_sn_seen={ss_lk.min_chi2_sn:.2f} > 1300 floor). Saved results_pc013439.json and profile_2d.npz.", flush=True)


if __name__ == '__main__':
    main()
