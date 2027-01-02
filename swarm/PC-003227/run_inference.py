#!/usr/bin/env python3
"""
Module 5: Full Joint 4-Reservoir Profile-Likelihood & Multi-Chain Adaptive MCMC
Inference over 27 Primary/Mostly-Primary Elements (H-Zr) + 9 Stable Isotopic
Ratios + 60Fe/56Fe & 59Ni/60Ni Clocks (Prior-Free on WTS Fraction x_w).

Exact Gaussian Marginal Likelihood:
  - Fixed observed elemental vector y_i = C_obs(100 keV/n) with fixed baseline
    variance sigma_{base,i}^2 = sigma_{stat,i}^2 + I(Z_i<=2)*(0.35*y_i)^2;
    the H/He E_min spectral-slope factor s_i(w_E) = (C_100/C_3M)^{w_E} acts
    purely on the forward model prediction so neither data nor reference
    variance depends on w_E.
  - Because the elemental forward model is strictly linear in ISM dust depletion
    f_{d,0,i}, marginalizing independent Gaussian depletion uncertainties
    delta_i ~ N(0, fd_err_i^2) alongside an optional fractional elemental
    systematic floor sigma_sys yields the exact marginal Gaussian likelihood:
      v_i(theta, eps_gas, sigma_sys) = sigma_{base,i}^2 + (sigma_sys * y_i)^2
                                       + (eps_gas * s_i * dC_raw/df_{d,0,i} * fd_err_i)^2
      -2 ln L = sum_i [(y_i - eps_gas*s_i*C_raw_i)^2 / v_i + ln(v_i / sigma_{base,i}^2)]
                + (R_iso - R_iso_obs)^T Sigma_iso^{-1} (R_iso - R_iso_obs)
    relative to the strictly parameter-independent reference constant
    sum_i ln(2*pi*sigma_{base,i}^2) + ln det(2*pi*Sigma_iso).
  - Profile-likelihood fits and scans minimize the FULL elemental objective
    (chi2_el + logdet_el) over eps_gas > 0 via exact safeguarded Newton-Raphson
    with bracketed scipy.optimize.minimize_scalar fallback.
  - Bayesian MCMC chains sample the gas normalization jointly alongside physical
    parameters using the unit-Jacobian orthogonalized coordinate
    log10(eps_gas * eps_eff) (flat prior on eps_eff x scale-invariant Jeffreys
    prior p(eps_gas) proportional to 1/eps_gas), yielding exact marginal
    posteriors with no profile approximation on eps_gas.

Tests 7 nested physical models (M0-M6) plus compact-cluster cavity spallation (M7):
  M0: Warm ISM (70% WNM/30% WIM) + WTS + ISM dust
  M1: Hot SB bulk wind mixing + ISM dust (Tatischeff Model 2 + isotopes)
  M2: Hot SB gas + dust-free WTS + ISM dust (Tatischeff Model 3 + isotopes)
  M3: M2 + size-resolved SB thermal dust sputtering chi_sput (C/PAH vs silicates)
  M4: M2 + fresh CCSN/WR ejecta dust fraction x_d^ej
  M5: M2 + Galactic metallicity baseline shift Z_src / Z_sun
  M6: Full 4-Reservoir Unified Model (SB+WIM gas, WTS, sputtered/WIM dust,
      CCSN/WR ejecta dust, Z_src, E_min, eps_gas) -- strictly prior-free on x_w
  M7: Compact-cluster cavity spallation scan n_cav (Blasi & Morlino 2024),
      prior-free profile likelihood for both M6+n_cav and M4+n_cav, with nominal,
      free-sigma_sys, and overdispersion-adjusted (F-test / quasi-likelihood)
      confidence limits and subset checks.
"""
import json
import os
import time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import chi2 as chi2_dist, f as f_dist

from propagation import (
    run_propagation_tests,
    solve_cluster_cavity_survival,
    solve_cluster_cavity_secondary_21ne,
)
from dust_sputtering import run_dust_tests
from model_and_bounds import (
    load_all_data,
    evaluate_analytic_theorem_table,
    reproduce_tatischeff2021_table4,
    reproduce_binns2005_limit,
    UnifiedGCRModel,
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def minimize_eps_gas_exact(y, r, c, a):
    """
    Minimize the full elemental negative twice log-likelihood over g = eps_gas > 0:
      J(g) = sum_i [ (y_i - g * r_i)^2 / (c_i + a_i * g^2) + ln(c_i + a_i * g^2) ]
    using exact analytic safeguarded Newton-Raphson with a bracketed log-space
    minimize_scalar fallback. Verified to <1e-13 objective error vs minimize_scalar.
    """
    # Fast WLS initial estimate
    denom0 = float(np.sum((r * r) / c))
    if denom0 <= 0.0:
        return 1.0
    g0 = max(float(np.sum(y * r / c) / denom0), 1e-10)
    g = g0
    for _ in range(2):
        v = c + (g * g) * a
        d = float(np.sum((r * r) / v))
        if d > 0.0:
            g = max(float(np.sum(y * r / v) / d), 1e-10)

    converged = False
    for _ in range(25):
        v = c + (g * g) * a
        e = y - g * r
        rc_agy = r * c + a * g * y
        f1 = float(np.sum((-2.0 * e * rc_agy) / (v * v) + (2.0 * a * g) / v))
        f2 = float(np.sum(
            (2.0 * (r * rc_agy - a * y * e) * v + 8.0 * a * g * e * rc_agy) / (v * v * v)
            + (2.0 * a * (c - a * g * g)) / (v * v)
        ))
        if abs(f1) < 1e-11 and f2 > 0.0:
            converged = True
            break
        if f2 <= 1e-15:
            break
        step = f1 / f2
        g_new = g - step
        if g_new <= 0.05 * g or g_new >= 20.0 * g:
            break
        g = g_new
        if abs(step) <= 1e-13 * max(g, 1e-12) and f2 > 0.0:
            converged = True
            break

    if not converged:
        log_g0 = float(np.log(max(g0, 1e-12)))

        def obj_log(lg):
            gg = np.exp(lg)
            vv = c + (gg * gg) * a
            return float(np.sum(((y - gg * r) ** 2) / vv + np.log(vv)))

        res = minimize_scalar(
            obj_log, bounds=(log_g0 - 6.0, log_g0 + 6.0),
            method="bounded", options={"xatol": 1e-12},
        )
        g = float(np.exp(res.x))
    return float(g)


# ---------------------------------------------------------------------------
# Exact Marginal Gaussian Joint Log-Likelihood (27 elements + 9 isotopes)
# ---------------------------------------------------------------------------
class JointLikelihood:
    def __init__(self, model, iso_mean, iso_cov, bulk_sb_wind=False,
                 geneva_R58=None, geneva_R22=None, metals_only=False,
                 elem_mask=None, chi2_scale=1.0, use_sys_floor=False):
        self.model = model
        self.iso_mean = np.array(iso_mean, dtype=float)
        self.iso_cov = np.array(iso_cov, dtype=float)
        self.iso_inv_cov = np.linalg.inv(self.iso_cov)
        self.bulk_sb_wind = bulk_sb_wind
        self.geneva_R58 = geneva_R58
        self.geneva_R22 = geneva_R22
        self.metals_only = metals_only
        self.chi2_scale = float(chi2_scale)
        self.use_sys_floor = bool(use_sys_floor)

        elems = model.elems
        self.gcr_100 = np.array([e["gcr_100"] for e in elems])
        self.gcr_100_err = np.array([e["gcr_100_err"] for e in elems])
        self.gcr_3M = np.array([e["gcr_3M"] for e in elems])
        self.gcr_3M_err = np.array([e["gcr_3M_err"] for e in elems])
        self.fd_err = np.array([e["fd_err"] for e in elems])
        self.is_H_He = np.array([e["Z"] <= 2 for e in elems])
        if elem_mask is not None:
            self.el_mask = np.array(elem_mask, dtype=bool)
        else:
            self.el_mask = (~self.is_H_He) if metals_only else np.ones(len(elems), dtype=bool)

        # Total active observables (elements + isotopes) and effective count after 1 gas norm
        self.n_obs = int(np.sum(self.el_mask)) + len(self.iso_mean)
        self.n_eff = self.n_obs - 1

        # Strictly parameter-independent observed vector and reference baseline variance
        self.y_fixed = self.gcr_100.copy()
        self.base_err2_fixed = (self.gcr_100_err ** 2) + np.where(
            self.is_H_He, (0.35 * self.gcr_100) ** 2, 0.0
        )
        # Forward-model E_min spectral-slope factor for H and He (1.0 for Z > 2)
        self.hhe_ratio = np.where(self.is_H_He, self.gcr_100 / self.gcr_3M, 1.0)

    def eval_chi2(self, params):
        """
        Evaluate exact negative twice marginal Gaussian log-likelihood (-2 ln L):
          nll2 = chi2_el + logdet_el + chi2_iso
        where logdet_el = sum_{i in mask} ln(var_i / base_err2_fixed_i) accounts
        consistently for BOTH depletion-error propagation and the systematic floor
        sigma_sys against the strictly fixed reference variance base_err2_fixed_i.

        Gas normalization eps_gas:
          - If 'log10_eps_dust_eff', 'log10_eps_gas', or 'eps_gas' is provided in
            params (e.g. during joint Bayesian MCMC), uses that exact value.
          - Otherwise (MLE and profile-likelihood scans), minimizes the FULL
            elemental objective (chi2_el + logdet_el) over eps_gas > 0 exactly.
        """
        w_E = params.get("w_Emin", 0.5)
        sig_sys = params.get("sigma_sys", 0.0) if self.use_sys_floor else 0.0

        p_eval = params
        if "log10_chi_sput" in params or "eps_eff" in params:
            p_eval = dict(params)
            if "log10_chi_sput" in p_eval:
                p_eval["chi_sput"] = 10.0 ** p_eval["log10_chi_sput"]
            if "eps_eff" in p_eval:
                ch = p_eval.get("chi_sput", 0.0)
                _, _, _, f_fe = self.model._sput_interp(p_eval.get("logT_SB", 6.6), ch)
                p_eval["eps"] = p_eval["eps_eff"] / max(f_fe, 1e-4)

        pred = self.model.predict(
            p_eval, bulk_sb_wind=self.bulk_sb_wind,
            geneva_R58_override=self.geneva_R58,
            geneva_R22_override=self.geneva_R22,
        )
        scale_hhe = self.hhe_ratio ** w_E
        C_obs = self.y_fixed
        base_err2 = self.base_err2_fixed
        raw = pred["C_tot_el"] * scale_hhe
        d_raw = pred["dC_dfd0"] * scale_hhe
        C_err2 = base_err2 + ((sig_sys * C_obs) ** 2)
        mk = self.el_mask

        if "log10_eps_dust_eff" in params:
            eps_scale = params.get("eps_eff", params.get("eps", 1.0))
            eg = float((10.0 ** params["log10_eps_dust_eff"]) / max(eps_scale, 1e-8))
        elif "log10_eps_gas" in params:
            eg = float(10.0 ** params["log10_eps_gas"])
        elif "eps_gas" in params:
            eg = float(params["eps_gas"])
        else:
            y_m = C_obs[mk]
            r_m = raw[mk]
            c_m = C_err2[mk]
            a_m = (d_raw[mk] * self.fd_err[mk]) ** 2
            eg = minimize_eps_gas_exact(y_m, r_m, c_m, a_m)

        var = C_err2 + ((eg * d_raw * self.fd_err) ** 2)
        resid_el = (C_obs - eg * raw) / np.sqrt(var)
        chi2_el = float(np.sum(resid_el[mk] ** 2))
        logdet_el = float(np.sum(np.log(var[mk] / base_err2[mk])))

        d_iso = pred["R_iso"] - self.iso_mean
        chi2_iso = float(d_iso @ self.iso_inv_cov @ d_iso)
        nll2 = chi2_el + logdet_el + chi2_iso
        chi2_fit = chi2_el + chi2_iso

        return {
            "chi2_tot": nll2 / self.chi2_scale,  # scaled objective (-2 ln L / chi2_scale)
            "nll2": nll2,                        # exact unscaled -2 ln L
            "chi2_fit": chi2_fit,                # Pearson standardized residual sum of squares
            "chi2_el": chi2_el,
            "chi2_iso": chi2_iso,
            "logdet_el": logdet_el,
            "eps_gas": eg,
            "R_iso": pred["R_iso"],
            "resid_el": resid_el,
            "C_pred": eg * raw,
            "C_obs": C_obs,
            "C_sig": np.sqrt(var),
            "f_56Fe_ej_dust": pred["f_56Fe_ej_dust"],
            "fe60_56_undecayed": pred["fe60_56_undecayed"],
            "sput_info": pred["sput_info"],
        }


# ---------------------------------------------------------------------------
# Optimization & Multi-Chain Adaptive Metropolis-Hastings MCMC
# ---------------------------------------------------------------------------
def fit_model_mle(lik, free_specs, fixed_params, n_restarts=8, seed=101):
    """Multi-start L-BFGS-B + Nelder-Mead polish to guarantee global optimum."""
    rng = np.random.default_rng(seed)
    names = [s[0] for s in free_specs]
    bounds = [(s[1], s[2]) for s in free_specs]

    def vec_to_params(v):
        p = dict(fixed_params)
        for nm, val in zip(names, v):
            p[nm] = float(val)
        return p

    def obj(v):
        for val, (lo, hi) in zip(v, bounds):
            if val < lo or val > hi:
                return 1e12
        return lik.eval_chi2(vec_to_params(v))["chi2_tot"]

    best_res = None
    for r in range(n_restarts):
        if r == 0:
            x0 = np.array([s[3] for s in free_specs], dtype=float)
        else:
            x0 = np.array([rng.uniform(lo + 0.1 * (hi - lo), hi - 0.1 * (hi - lo)) for lo, hi in bounds])
        res = minimize(obj, x0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-11, "maxiter": 600})
        res2 = minimize(obj, res.x, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-7, "maxiter": 1500})
        if res2.fun < res.fun and all(lo <= x <= hi for x, (lo, hi) in zip(res2.x, bounds)):
            x_best, f_best = res2.x, res2.fun
        else:
            x_best, f_best = res.x, res.fun
        if best_res is None or f_best < best_res[1]:
            best_res = (x_best.copy(), float(f_best))

    p_best = vec_to_params(best_res[0])
    detail = lik.eval_chi2(p_best)
    return p_best, detail


def run_adaptive_mcmc(lik, free_specs, fixed_params, x_init, n_chains=4, n_steps=80000,
                      burn_frac=0.25, seed=2026):
    """
    Multi-chain Adaptive Metropolis (Haario et al. 2001) MCMC sampler with:
      - Exact flat priors on bounded physical intervals (and unit-Jacobian
        log10(eps_gas * eps_eff) = Jeffreys 1/eps_gas prior on gas normalization)
      - Split-Rhat (Gelman-Rubin, Vehtari et al. 2021) convergence diagnostic
      - Autocorrelation-based effective sample size (ESS)
    """
    names = [s[0] for s in free_specs]
    bounds = np.array([(s[1], s[2]) for s in free_specs], dtype=float)
    d = len(names)
    span = bounds[:, 1] - bounds[:, 0]

    def log_post(v):
        if np.any(v < bounds[:, 0]) or np.any(v > bounds[:, 1]):
            return -np.inf
        p = dict(fixed_params)
        for nm, val in zip(names, v):
            p[nm] = float(val)
        return -0.5 * lik.eval_chi2(p)["chi2_tot"]

    rng = np.random.default_rng(seed)
    n_burn = int(n_steps * burn_frac)
    n_keep = n_steps - n_burn
    chains = np.zeros((n_chains, n_keep, d))
    acc_rates = []

    scale_opt = (2.38 ** 2) / max(d, 1)
    for c in range(n_chains):
        cur = np.clip(
            x_init + rng.normal(0.0, 0.03 * span),
            bounds[:, 0] + 1e-6 * span,
            bounds[:, 1] - 1e-6 * span,
        )
        cur_lp = log_post(cur)
        cov = np.diag((0.025 * span) ** 2)
        chol = np.linalg.cholesky(cov)
        n_acc = 0
        adapt_end = n_burn
        buf = np.zeros((adapt_end, d))

        for t in range(n_steps):
            prop = cur + chol @ rng.normal(0.0, 1.0, size=d)
            lp = log_post(prop)
            if lp >= cur_lp or np.log(rng.random()) < (lp - cur_lp):
                cur = prop
                cur_lp = lp
                n_acc += 1
            if t < adapt_end:
                buf[t] = cur
                if t >= 300 and t % 150 == 0:
                    emp_cov = np.cov(buf[:t + 1], rowvar=False)
                    if d == 1:
                        emp_cov = np.array([[float(emp_cov)]])
                    cov = scale_opt * (emp_cov + 1e-6 * np.diag(span ** 2))
                    chol = np.linalg.cholesky(cov)
            else:
                chains[c, t - n_burn] = cur
        acc_rates.append(n_acc / n_steps)

    # Split-Rhat (splitting each chain into two halves -> 2*n_chains subchains)
    half = n_keep // 2
    sub = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)
    n_sub = sub.shape[1]
    chain_means = np.mean(sub, axis=1)
    chain_vars = np.var(sub, axis=1, ddof=1)
    W = np.mean(chain_vars, axis=0)
    B = n_sub * np.var(chain_means, axis=0, ddof=1)
    var_hat = ((n_sub - 1.0) / n_sub) * W + (1.0 / n_sub) * B
    rhat = np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))

    # Bulk ESS via FFT autocorrelation summed over positive pairs (Geyer initial monotone)
    ess = np.zeros(d)
    for j in range(d):
        tau_list = []
        for c in range(n_chains):
            x = chains[c, :, j] - np.mean(chains[c, :, j])
            v = np.var(x)
            if v < 1e-30:
                tau_list.append(1.0)
                continue
            nfft = 1 << (2 * len(x) - 1).bit_length()
            f = np.fft.rfft(x, n=nfft)
            acf = np.fft.irfft(f * np.conj(f), n=nfft)[:len(x)] / (len(x) * v)
            s_rho = 0.0
            for k in range(1, min(len(x) // 2, 2000), 2):
                pair = acf[k] + acf[k + 1]
                if pair <= 0.0:
                    break
                s_rho += pair
            tau_list.append(max(1.0, 1.0 + 2.0 * s_rho))
        ess[j] = (n_chains * n_keep) / np.mean(tau_list)

    flat = chains.reshape(-1, d)
    summary = {}
    for j, nm in enumerate(names):
        q = np.percentile(flat[:, j], [2.5, 5.0, 16.0, 50.0, 84.0, 95.0, 97.5])
        summary[nm] = {
            "mean": float(np.mean(flat[:, j])),
            "std": float(np.std(flat[:, j], ddof=1)),
            "q025": float(q[0]), "q05": float(q[1]), "q16": float(q[2]),
            "median": float(q[3]), "q84": float(q[4]), "q95": float(q[5]), "q975": float(q[6]),
            "rhat": float(rhat[j]), "ess": float(ess[j]),
        }
    return {
        "n_chains": n_chains, "n_steps_per_chain": n_steps, "total_post_draws": int(flat.shape[0]),
        "acc_rate_mean": float(np.mean(acc_rates)),
        "max_rhat": float(np.max(rhat)), "min_ess": float(np.min(ess)),
        "params": summary, "samples": flat,
    }


def summarize_cavity_profile(lik, fspec, fx_base, nc_grid, n_restarts=8, seed=7):
    """Run prior-free exact profile-likelihood scan over n_cav (minimizing full -2 ln L over eps_gas)."""
    rows = []
    for nc in nc_grid:
        fx = dict(fx_base, n_cav=nc)
        pb, det = fit_model_mle(lik, fspec, fx, n_restarts=n_restarts, seed=seed)
        if "log10_chi_sput" in pb:
            pb["chi_sput"] = float(10.0 ** pb["log10_chi_sput"])
        if "eps_eff" in pb:
            _, _, _, f_fe_b = lik.model._sput_interp(pb.get("logT_SB", 6.6), pb.get("chi_sput", 0.0))
            pb["eps"] = float(pb["eps_eff"] / max(f_fe_b, 1e-4))
        s_ne20 = float(lik.model._cavity_survival(20, 10, nc))
        s_fe56 = float(lik.model._cavity_survival(56, 26, nc))
        rows.append({
            "n_cav_cm3": float(nc),
            "S_Ne20": s_ne20,
            "S_Fe56": s_fe56,
            "x_w": float(pb["x_w"]),
            "nll2": float(det["nll2"]),
            "chi2_tot": float(det["chi2_tot"]),
            "chi2_fit": float(det["chi2_fit"]),
            "chi2_el": float(det["chi2_el"]),
            "logdet_el": float(det["logdet_el"]),
            "chi2_iso": float(det["chi2_iso"]),
            "eps_gas": float(det["eps_gas"]),
            "R22": float(det["R_iso"][0]),
            "R58": float(det["R_iso"][7]),
            "chi_sput": float(pb.get("chi_sput", 0.0)),
            "Z_src": float(pb.get("Z_src", 1.0)),
            "f_SB": float(pb.get("f_SB", 1.0)),
            "sigma_sys": float(pb.get("sigma_sys", 0.0)),
            "_resid_el": det["resid_el"],
        })

    # Reference minimum (at n_cav=0; guard against minor non-monotonicity)
    i_min = int(np.argmin([r["nll2"] for r in rows]))
    nll2_min = rows[i_min]["nll2"]
    chi2_fit_min = rows[i_min]["chi2_fit"]
    dof = lik.n_obs - (len(fspec) + 1)
    s2 = chi2_fit_min / dof
    pval_min = float(chi2_dist.sf(chi2_fit_min, dof))

    # Locate n_cav = 10.0 cm^-3 benchmark row (or last grid point if grid ends < 10)
    idx_10 = None
    for idx_r, r in enumerate(rows):
        if abs(r["n_cav_cm3"] - 10.0) < 1e-6:
            idx_10 = idx_r
            break
    if idx_10 is None:
        idx_10 = len(rows) - 1

    el_names = [e["elem"] for e in lik.model.elems]
    dz2_10 = {
        nm: float(r10 ** 2 - r0 ** 2)
        for nm, r0, r10 in zip(el_names, rows[i_min]["_resid_el"], rows[idx_10]["_resid_el"])
        if abs(r10 ** 2 - r0 ** 2) > 0.3
    }
    for r in rows:
        del r["_resid_el"]
        r["delta_nll2"] = float(r["nll2"] - nll2_min)
        r["delta_chi2"] = float(r["delta_nll2"])
        r["F_stat"] = float(r["delta_nll2"] / s2)

    ncs = np.array([r["n_cav_cm3"] for r in rows])
    dnll = np.array([r["delta_nll2"] for r in rows])
    xws = np.array([r["x_w"] for r in rows])

    def interp_thresh(thresh):
        for j in range(i_min + 1, len(rows)):
            if dnll[j] >= thresh and dnll[j - 1] <= thresh:
                frac = (thresh - dnll[j - 1]) / max(dnll[j] - dnll[j - 1], 1e-30)
                n_val = float(ncs[j - 1] + frac * (ncs[j] - ncs[j - 1]))
                xw_val = float(np.interp(n_val, ncs, xws))
                return {"n_cav_cm3": n_val, "x_w": xw_val, "delta_nll2_thresh": float(thresh)}
        return {"n_cav_cm3": None, "x_w": None, "delta_nll2_thresh": float(thresh)}

    dnll_10 = float(rows[idx_10]["delta_nll2"])
    F_10 = dnll_10 / s2
    pF_10 = float(f_dist.sf(F_10, 1, dof))

    bounds = {
        "nll2_min": float(nll2_min),
        "chi2_fit_min": float(chi2_fit_min),
        "chi2_el_min": float(rows[i_min]["chi2_el"]),
        "logdet_el_min": float(rows[i_min]["logdet_el"]),
        "chi2_iso_min": float(rows[i_min]["chi2_iso"]),
        "dof": int(dof),
        "chi2_red": float(s2),
        "p_value_min": pval_min,
        "ref_n_cav_cm3": float(rows[idx_10]["n_cav_cm3"]),
        "delta_nll2_at_10": dnll_10,
        "delta_chi2_at_10": dnll_10,
        "delta_chi2_el_at_10": float(rows[idx_10]["chi2_el"] - rows[i_min]["chi2_el"]),
        "delta_logdet_el_at_10": float(rows[idx_10]["logdet_el"] - rows[i_min]["logdet_el"]),
        "delta_chi2_iso_at_10": float(rows[idx_10]["chi2_iso"] - rows[i_min]["chi2_iso"]),
        "elem_delta_z2_at_10": dz2_10,
        "nominal_sigma_at_10": float(np.sqrt(max(dnll_10, 0.0))),
        "F_stat_at_10": float(F_10),
        "p_value_F_at_10": pF_10,
        "unrescaled_68_1s_2s": interp_thresh(1.00),
        "unrescaled_90_1s": interp_thresh(chi2_dist.ppf(0.80, 1)),
        "unrescaled_95_1s_boundary": interp_thresh(chi2_dist.ppf(0.90, 1)),
        "unrescaled_95_2s_wilks": interp_thresh(chi2_dist.ppf(0.95, 1)),
        "unrescaled_99_2s": interp_thresh(chi2_dist.ppf(0.99, 1)),
        "scaled_95_1s": interp_thresh(s2 * chi2_dist.ppf(0.90, 1)),
        "scaled_95_2s": interp_thresh(s2 * chi2_dist.ppf(0.95, 1)),
        "Ftest_95_1s": interp_thresh(s2 * f_dist.ppf(0.90, 1, dof)),
        "Ftest_95_2s": interp_thresh(s2 * f_dist.ppf(0.95, 1, dof)),
        "diagnostic_xw_10pct_n_cav": float(np.interp(0.10, xws, ncs)),
        "diagnostic_xw_16pct_n_cav": float(np.interp(0.16, xws, ncs)),
    }
    return {"profile": rows, "bounds": bounds}


def main():
    t0 = time.time()
    t21, lc18, crdb = load_all_data()

    print("=== STEP 1: Galactic & Cluster-Cavity Propagation Inversion ===")
    prop_res = run_propagation_tests()
    inv = prop_res["galactic_inversion"]
    iso_mean = np.array(inv["source_rel_solar"])
    iso_cov = np.array(inv["cov_total"])
    print(f"  Lambda_0 = {inv['Lambda_0_gcm2']:.2f} g/cm^2 | 22Ne/20Ne = {iso_mean[0]:.3f}+-{inv['err_total'][0]:.3f} | 58Fe/56Fe = {iso_mean[7]:.3f}+-{inv['err_total'][7]:.3f} (Ulysses={inv['ulysses_58Fe_rel_solar']:.3f})")

    print("\n=== STEP 2: Dust Thermal Sputtering Tests ===")
    dust_res = run_dust_tests()

    print("\n=== STEP 3: Analytic Upper-Bound Theorem & Limiting-Case Reproductions ===")
    theorem_table = evaluate_analytic_theorem_table(t21, lc18)
    t21_repro = reproduce_tatischeff2021_table4(t21)
    binns_repro = reproduce_binns2005_limit(lc18)

    print("\n=== STEP 4: Nested Physical Model Ladder (M0 - M6, Exact Marginal Gaussian Likelihood, Prior-Free) ===")
    mod_wts = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wts_pw_voss",
                              ejecta_mode="ccsn_only_setR_clean54", wts_dust_free=True, use_t21_acc_winds_elem=False)
    mod_bulk = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wind_unw",
                               ejecta_mode="ccsn_only_setR_clean54", wts_dust_free=False, use_t21_acc_winds_elem=False)

    lik_wts = JointLikelihood(mod_wts, iso_mean, iso_cov)
    lik_bulk = JointLikelihood(mod_bulk, iso_mean, iso_cov, bulk_sb_wind=True)

    N_obs = lik_wts.n_obs  # 27 elements + 9 isotopes = 36 observables
    model_defs = [
        ("M0: Warm ISM + WTS + ISM dust", lik_wts,
         [("eps", 5.0, 80.0, 30.0), ("x_w", 0.001, 0.50, 0.12), ("w_Emin", 0.0, 1.0, 0.5)],
         {"f_SB": 0.0, "logT_SB": 6.6, "x_d_ej": 0.0, "chi_sput": 0.0, "Z_src": 1.0, "n_cav": 0.0}),
        ("M1: Hot SB bulk wind mix + ISM dust", lik_bulk,
         [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 22.0), ("x_w", 0.01, 0.99, 0.70), ("w_Emin", 0.0, 1.0, 0.5)],
         {"f_SB": 1.0, "x_d_ej": 0.0, "chi_sput": 0.0, "Z_src": 1.0, "n_cav": 0.0}),
        ("M2: Hot SB + dust-free WTS + ISM dust (T21 M3 ext.)", lik_wts,
         [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 20.0), ("x_w", 0.001, 0.50, 0.07), ("w_Emin", 0.0, 1.0, 0.5)],
         {"f_SB": 1.0, "x_d_ej": 0.0, "chi_sput": 0.0, "Z_src": 1.0, "n_cav": 0.0}),
        ("M3: M2 + SB thermal dust sputtering (chi_sput)", lik_wts,
         [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 120.0, 24.0), ("x_w", 0.001, 0.50, 0.07),
          ("chi_sput", 0.0, 0.20, 0.01), ("w_Emin", 0.0, 1.0, 0.5)],
         {"f_SB": 1.0, "x_d_ej": 0.0, "Z_src": 1.0, "n_cav": 0.0}),
        ("M4: M2 + fresh CCSN ejecta dust (x_d^ej)", lik_wts,
         [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 20.0), ("x_w", 0.001, 0.50, 0.07),
          ("x_d_ej", 0.0, 0.80, 0.25), ("w_Emin", 0.0, 1.0, 0.5)],
         {"f_SB": 1.0, "chi_sput": 0.0, "Z_src": 1.0, "n_cav": 0.0}),
        ("M5: M2 + Galactic metallicity gradient (Z_src)", lik_wts,
         [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 20.0), ("x_w", 0.001, 0.50, 0.07),
          ("Z_src", 0.70, 2.00, 1.15), ("w_Emin", 0.0, 1.0, 0.5)],
         {"f_SB": 1.0, "x_d_ej": 0.0, "chi_sput": 0.0, "n_cav": 0.0}),
        ("M6: Unified 4-Reservoir (prior-free)", lik_wts,
         [("f_SB", 0.0, 1.0, 0.90), ("logT_SB", 6.0, 7.0, 6.6), ("eps_eff", 5.0, 60.0, 19.0),
          ("x_w", 0.001, 0.50, 0.06), ("x_d_ej", 0.0, 0.80, 0.02),
          ("log10_chi_sput", -4.0, -1.0, -2.2), ("Z_src", 0.70, 2.00, 1.02), ("w_Emin", 0.0, 1.0, 0.7)],
         {"n_cav": 0.0}),
    ]

    ladder_results = []
    mle_cache = {}
    for label, lk, fspec, fx in model_defs:
        p_best, det = fit_model_mle(lk, fspec, fx, n_restarts=10, seed=42)
        if "log10_chi_sput" in p_best:
            p_best["chi_sput"] = float(10.0 ** p_best["log10_chi_sput"])
        if "eps_eff" in p_best:
            _, _, _, f_fe_b = lk.model._sput_interp(p_best.get("logT_SB", 6.6), p_best.get("chi_sput", 0.0))
            p_best["eps"] = float(p_best["eps_eff"] / max(f_fe_b, 1e-4))
        p_best["eps_gas"] = float(det["eps_gas"])
        k_phys = len(fspec)
        k_tot = k_phys + 1  # includes exact profiled gas normalization eps_gas
        dof = N_obs - k_tot
        chi2_fit = det["chi2_fit"]
        chi2_red = chi2_fit / dof
        pval = float(chi2_dist.sf(chi2_fit, dof))
        aic = det["nll2"] + 2.0 * k_tot
        bic = det["nll2"] + k_tot * np.log(N_obs)

        f60_undec = det["fe60_56_undecayed"]
        fe60_obs = 7.5e-5
        tau_60_Myr = 2.62 / np.log(2.0)
        dt_60_Myr = float(tau_60_Myr * np.log(f60_undec / fe60_obs)) if f60_undec > fe60_obs else None
        nod = lk.model.tot_nod
        ej_d = lk.model.ej_num
        r_ni59_fe56_cc = nod["Ni59"] / max(ej_d["Fe56"], 1e-30)
        r_ni60_fe56_cc = ej_d["Ni60"] / max(ej_d["Fe56"], 1e-30)
        r_ni60_fe56_ss = lk.model.init_num["Ni60"] / lk.model.init_num["Fe56"]
        f_ej = det["f_56Fe_ej_dust"]
        ni59_60_undec = (f_ej * r_ni59_fe56_cc) / max((1.0 - f_ej) * r_ni60_fe56_ss + f_ej * r_ni60_fe56_cc, 1e-30)
        ni59_surv = float(ni59_60_undec * np.exp(-dt_60_Myr / (0.076 / np.log(2.0)))) if dt_60_Myr is not None else 0.0

        row = {
            "model": label, "k_free": k_phys, "k_tot": k_tot, "dof": dof,
            "nll2": det["nll2"], "chi2_tot": det["nll2"],
            "chi2_fit": chi2_fit, "chi2_el": det["chi2_el"],
            "logdet_el": det["logdet_el"], "chi2_iso": det["chi2_iso"],
            "chi2_red": float(chi2_red), "p_value": pval,
            "AIC": float(aic), "BIC": float(bic),
            "params": p_best,
            "pred_22Ne": float(det["R_iso"][0]),
            "pred_58Fe": float(det["R_iso"][7]),
            "pred_54Fe": float(det["R_iso"][5]),
            "pred_25Mg": float(det["R_iso"][1]),
            "pred_26Mg": float(det["R_iso"][2]),
            "pred_29Si": float(det["R_iso"][3]),
            "pred_30Si": float(det["R_iso"][4]),
            "pred_60Ni": float(det["R_iso"][8]),
            "f_56Fe_ej_dust": det["f_56Fe_ej_dust"],
            "fe60_56_undecayed": f60_undec,
            "dt_60Fe_Myr": dt_60_Myr,
            "ni59_60_prim_surv": ni59_surv,
            "F_C_sput": det["sput_info"]["F_C"],
        }
        ladder_results.append(row)
        mle_cache[label.split(":")[0]] = (p_best, det, fspec, fx, lk)
        print(f"  {label:52s} | -2lnL={det['nll2']:6.2f} (ld={det['logdet_el']:5.2f}) | chi2_fit={chi2_fit:5.2f}/{dof:2d} (red={chi2_red:.2f}, p={pval:.1e}) | AIC={aic:5.1f} | x_w={100*p_best['x_w']:5.2f}% | R58={det['R_iso'][7]:.3f}")

    # Detailed residual diagnosis & WTS particle shares for M6 MLE
    p6_mle, det6_mle, fspec_m6, fx_m6, lk_m6 = mle_cache["M6"]
    el_Z = np.array([e["Z"] for e in mod_wts.elems])
    el_names = [e["elem"] for e in mod_wts.elems]
    sig_iso = np.sqrt(np.diag(iso_cov))
    t_sb = np.clip(p6_mle["logT_SB"] - 6.0, 0.0, 1.0)
    faq_sb_6 = (mod_wts.faq_sb6 ** (1.0 - t_sb)) * (mod_wts.faq_sb7 ** t_sb)
    faq_sc_6 = p6_mle["f_SB"] * faq_sb_6 + (1.0 - p6_mle["f_SB"]) * mod_wts.faq_warm
    fc6, fo6, fs6, ff6 = mod_wts._sput_interp(p6_mle["logT_SB"], p6_mle["chi_sput"])
    mult6 = np.where(mod_wts.is_C, fc6, np.where(mod_wts.is_O, fo6, np.where(mod_wts.is_FeGrp, ff6, np.where(mod_wts.is_Sil, fs6, 0.0))))
    fd_eff6 = mod_wts.fd0 * mult6
    fg_eff6 = 1.0 - fd_eff6
    SCZ6 = mod_wts.SC * np.where(mod_wts.is_metal, p6_mle["Z_src"], 1.0)
    C_gsc6 = SCZ6 * fg_eff6 * (1.0 - p6_mle["x_w"]) * faq_sc_6
    C_gw6 = SCZ6 * p6_mle["x_w"] * mod_wts.fw_elem * mod_wts.faq_w
    C_d6 = SCZ6 * fd_eff6 * p6_mle["eps"] * ((1.0 - p6_mle["x_d_ej"]) + p6_mle["x_d_ej"] * mod_wts.fej_elem)
    C_tot6 = C_gsc6 + C_gw6 + C_d6
    m6_diagnostics = {
        "elem_z_scores": {nm: float(z) for nm, z in zip(el_names, det6_mle["resid_el"])},
        "iso_z_scores": {k: float((rp - ro) / s) for k, rp, ro, s in zip(mod_wts.ISO_KEYS, det6_mle["R_iso"], iso_mean, sig_iso)},
        "chi2_el_Z_le_30": float(np.sum(det6_mle["resid_el"][el_Z <= 30] ** 2)),
        "chi2_el_Z_gt_30": float(np.sum(det6_mle["resid_el"][el_Z > 30] ** 2)),
        "chi2_el_Z_le_30_excl_Na": float(np.sum(det6_mle["resid_el"][(el_Z <= 30) & (el_Z != 11)] ** 2)),
        "wts_particle_share_all": float(np.sum(C_gw6) / np.sum(C_tot6)),
        "wts_nucleon_share_all": float(np.sum(C_gw6 * mod_wts.A_round) / np.sum(C_tot6 * mod_wts.A_round)),
        "wts_particle_share_metals": float(np.sum(C_gw6[2:]) / np.sum(C_tot6[2:])),
        "wts_share_by_elem": {el_names[i]: float(C_gw6[i] / C_tot6[i]) for i in [0, 1, 2, 4, 5, 13]},
    }

    # STEP 5: Prior-Free Profile-Likelihood Scans (M7 cavity density n_cav, chi_sput SB vs WIM dust)
    print("\n=== STEP 5: Prior-Free Profile-Likelihood Scans (M7 n_cav & chi_sput) ===")
    nc_grid_fine = [0.0, 0.2, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 12.0, 15.0]
    nc_grid_sub = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0]
    fspec_m6_nc = [
        ("f_SB", 0.0, 1.0, 0.95), ("logT_SB", 6.0, 7.0, 6.9), ("eps_eff", 5.0, 60.0, 17.0),
        ("x_w", 0.001, 0.90, 0.07), ("x_d_ej", 0.0, 0.80, 0.01),
        ("log10_chi_sput", -4.0, -1.0, -2.15), ("Z_src", 0.70, 2.00, 1.01), ("w_Emin", 0.0, 1.0, 0.6),
    ]
    fspec_m4_nc = [
        ("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 20.0), ("x_w", 0.001, 0.90, 0.08),
        ("x_d_ej", 0.0, 0.80, 0.02), ("w_Emin", 0.0, 1.0, 0.6),
    ]
    fx_m4_nc = {"f_SB": 1.0, "chi_sput": 0.0, "Z_src": 1.0}

    cav_M6 = summarize_cavity_profile(lik_wts, fspec_m6_nc, {}, nc_grid_fine, n_restarts=8, seed=7)
    cav_M4 = summarize_cavity_profile(lik_wts, fspec_m4_nc, fx_m4_nc, nc_grid_fine, n_restarts=6, seed=7)

    # Subset / Ulysses-HET goodness-of-fit sensitivity checks for n_cav (prior-free)
    iso_uly = iso_mean.copy(); iso_uly[7] = inv["ulysses_58Fe_rel_solar"]
    cov_uly = iso_cov.copy(); cov_uly[7, 7] = (0.38 ** 2)
    mask_Z30_noNa = (el_Z <= 30) & (el_Z != 11)

    cav_M6_uly = summarize_cavity_profile(
        JointLikelihood(mod_wts, iso_uly, cov_uly), fspec_m6_nc, {}, nc_grid_sub, n_restarts=6, seed=7
    )
    cav_M6_clean_uly = summarize_cavity_profile(
        JointLikelihood(mod_wts, iso_uly, cov_uly, elem_mask=mask_Z30_noNa),
        fspec_m6_nc, {}, nc_grid_sub, n_restarts=6, seed=7
    )
    cav_M4_clean_uly = summarize_cavity_profile(
        JointLikelihood(mod_wts, iso_uly, cov_uly, elem_mask=mask_Z30_noNa),
        fspec_m4_nc, fx_m4_nc, nc_grid_sub, n_restarts=6, seed=7
    )

    # Explicit fractional systematic error floor sigma_sys (consistent full log-det)
    lik_sf = JointLikelihood(mod_wts, iso_mean, iso_cov, use_sys_floor=True)
    fspec_m6_sf_nc = fspec_m6_nc + [("sigma_sys", 0.0, 0.50, 0.16)]
    cav_M6_sf = summarize_cavity_profile(lik_sf, fspec_m6_sf_nc, {}, nc_grid_sub, n_restarts=6, seed=7)

    # Energy, D0, and cavity-geometry sensitivity of prior-free M6+n_cav
    def run_cav_variant(E_el, E_iso, Rs_pc, Rb_pc, D0, nc_g):
        class VarCavModel(UnifiedGCRModel):
            def _cavity_survival(self, A, Z, n_cav):
                if n_cav <= 1e-6:
                    return 1.0
                return solve_cluster_cavity_survival(A, Z, E_el, n_cav, R_s_pc=Rs_pc, R_b_pc=Rb_pc, D0_cm2s=D0, N_r=200)[0]

            def _cavity_vectors(self, n_cav):
                if n_cav <= 1e-6:
                    return np.ones(self.n_el), np.ones(len(self.ISO_PAIRS)), np.ones(len(self.ISO_PAIRS)), 1.0
                key = round(float(n_cav), 4)
                if key not in self._cav_vec_cache:
                    sel = np.array([solve_cluster_cavity_survival(int(self.A_round[i]), int(self.Z_arr[i]), E_el, n_cav, R_s_pc=Rs_pc, R_b_pc=Rb_pc, D0_cm2s=D0, N_r=200)[0] for i in range(self.n_el)])
                    s1 = np.array([solve_cluster_cavity_survival(int(self.iso_A1[m]), int(self.iso_Z[m]), E_iso, n_cav, R_s_pc=Rs_pc, R_b_pc=Rb_pc, D0_cm2s=D0, N_r=200)[0] for m in range(len(self.ISO_PAIRS))])
                    s2 = np.array([solve_cluster_cavity_survival(int(self.iso_A2[m]), int(self.iso_Z[m]), E_iso, n_cav, R_s_pc=Rs_pc, R_b_pc=Rb_pc, D0_cm2s=D0, N_r=200)[0] for m in range(len(self.ISO_PAIRS))])
                    s56 = solve_cluster_cavity_survival(56, 26, E_iso, n_cav, R_s_pc=Rs_pc, R_b_pc=Rb_pc, D0_cm2s=D0, N_r=200)[0]
                    self._cav_vec_cache[key] = (sel, s1, s2, s56)
                return self._cav_vec_cache[key]

        mv = VarCavModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wts_pw_voss",
                         ejecta_mode="ccsn_only_setR_clean54", wts_dust_free=True, use_t21_acc_winds_elem=False)
        return summarize_cavity_profile(JointLikelihood(mv, iso_mean, iso_cov), fspec_m6_nc, {}, nc_g, n_restarts=5, seed=7)

    iso_bos = iso_mean.copy(); iso_bos[0] = 4.31
    mod_v150 = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="v150", wts_mode="wts_pw_voss", ejecta_mode="ccsn_only_setR_clean54")
    mod_v000 = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="v000", wts_mode="wts_pw_voss", ejecta_mode="ccsn_only_setR_clean54")

    cav_variants = {
        "energy_matched_Eel1_Eiso05": run_cav_variant(1.0, 0.5, 24.3, 139.0, 3.0e26, [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0]),
        "high_energy_E10": run_cav_variant(10.0, 10.0, 24.3, 139.0, 3.0e26, [0.0, 1.0, 2.0, 3.0, 5.0, 10.0, 15.0, 25.0, 35.0]),
        "lower_D0_1p1e25": run_cav_variant(1.0, 1.0, 24.3, 139.0, 1.1e25, [0.0, 0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0]),
        "smaller_cavity_Rs10_Rb50": run_cav_variant(1.0, 1.0, 10.0, 50.0, 3.0e26, [0.0, 2.0, 5.0, 10.0, 15.0, 25.0, 40.0, 60.0, 80.0]),
        "boschini2020_22Ne": summarize_cavity_profile(JointLikelihood(mod_wts, iso_bos, iso_cov), fspec_m6_nc, {}, nc_grid_sub, n_restarts=5, seed=7),
        "lc18_v000": summarize_cavity_profile(JointLikelihood(mod_v000, iso_mean, iso_cov), fspec_m6_nc, {}, nc_grid_sub, n_restarts=5, seed=7),
        "lc18_v150": summarize_cavity_profile(JointLikelihood(mod_v150, iso_mean, iso_cov), fspec_m6_nc, {}, nc_grid_sub, n_restarts=5, seed=7),
        "fixed_T_SB_4MK": summarize_cavity_profile(lik_wts, [s for s in fspec_m6_nc if s[0] != "logT_SB"], {"logT_SB": 6.6}, nc_grid_sub, n_restarts=5, seed=7),
        "metals_only_Zge6": summarize_cavity_profile(JointLikelihood(mod_wts, iso_mean, iso_cov, metals_only=True), [s for s in fspec_m6_nc if s[0] != "w_Emin"], {"w_Emin": 0.5}, nc_grid_sub, n_restarts=5, seed=7),
    }

    # Coupled in-cavity secondary 21Ne diagnostic (22Ne + p -> 21Ne inside cavity)
    cav_sec21 = [solve_cluster_cavity_secondary_21ne(nc) for nc in [0.0, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0]]

    for tag, obj in [
        ("M6+n_cav (full 9-param w/ eg, prior-free)", cav_M6),
        ("M4+n_cav (6-param w/ eg, sput=0, prior-free)", cav_M4),
        ("M6+sigma_sys+n_cav (consistent log-det)", cav_M6_sf),
        ("M6+n_cav (Ulysses 58Fe, all 27 el)", cav_M6_uly),
        ("M6+n_cav (Ulysses 58Fe, Z<=30 excl Na)", cav_M6_clean_uly),
        ("M4+n_cav (Ulysses 58Fe, Z<=30 excl Na)", cav_M4_clean_uly),
    ]:
        b = obj["bounds"]
        u1 = b["unrescaled_95_1s_boundary"]["n_cav_cm3"]
        u2 = b["unrescaled_95_2s_wilks"]["n_cav_cm3"]
        f1 = b["Ftest_95_1s"]["n_cav_cm3"]
        f2 = b["Ftest_95_2s"]["n_cav_cm3"]
        u_str = f"95% 1s={u1:.2f}, 2s={u2:.2f}" if (u1 is not None and u2 is not None) else f"95% 1s={u1}, 2s={u2}"
        f_str = f"F-95% 1s={f1:.2f}, 2s={f2:.2f}" if (f1 is not None and f2 is not None) else f"F-95% 1s={f1}, 2s={f2}"
        print(f"  {tag:45s} | -2lnL={b['nll2_min']:.2f} chi2_fit={b['chi2_fit_min']:.2f}/{b['dof']} (red={b['chi2_red']:.2f}, p={b['p_value_min']:.2g}) | "
              f"d(-2lnL)(10)={b['delta_nll2_at_10']:.2f} | {u_str} | {f_str}")

    # Profile scan over thermal sputtering chi_sput in [0, 0.15] cm^-3 Myr (SB vs WIM dust)
    sput_profile = []
    for chi_v in [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15]:
        fspec_sp = [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 140.0, 22.0), ("x_w", 0.001, 0.50, 0.07),
                    ("x_d_ej", 0.0, 0.80, 0.25), ("w_Emin", 0.0, 1.0, 0.5)]
        fx_sp = {"f_SB": 1.0, "chi_sput": chi_v, "Z_src": 1.0, "n_cav": 0.0}
        pb_sp, det_sp = fit_model_mle(lik_wts, fspec_sp, fx_sp, n_restarts=5, seed=9)
        sput_profile.append({
            "chi_sput": chi_v, "logT_SB": pb_sp["logT_SB"],
            "nll2": det_sp["nll2"], "chi2_tot": det_sp["nll2"],
            "chi2_fit": det_sp["chi2_fit"], "chi2_el": det_sp["chi2_el"],
            "logdet_el": det_sp["logdet_el"], "eps_gas": det_sp["eps_gas"],
            "eps": pb_sp["eps"], "F_C": det_sp["sput_info"]["F_C"], "F_Fe": det_sp["sput_info"]["F_Fe"],
            "C_pred_over_obs": float(det_sp["C_pred"][2] / det_sp["C_obs"][2]),
            "O_pred_over_obs": float(det_sp["C_pred"][4] / det_sp["C_obs"][4]),
        })
        print(f"  chi_sput={chi_v:5.3f} (logT={pb_sp['logT_SB']:.2f}): -2lnL={det_sp['nll2']:5.2f} (el={det_sp['chi2_el']:4.1f}, ld={det_sp['logdet_el']:4.1f}) | eps={pb_sp['eps']:5.1f} | F_C={det_sp['sput_info']['F_C']:.3f} F_Fe={det_sp['sput_info']['F_Fe']:.3f} | C_mod/obs={det_sp['C_pred'][2]/det_sp['C_obs'][2]:.3f}")

    # STEP 6: Sensitivity Matrix across Data & Stellar Yield Prescriptions
    print("\n=== STEP 6: Sensitivity Matrix (Ulysses 58Fe, Boschini 22Ne, Set F, v=0/150, Geneva WR) ===")
    sens_cases = []
    mod_setF = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wts_pw_voss", ejecta_mode="tot_setF")
    mod_raw54 = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wts_pw_voss", ejecta_mode="ccsn_only_setR")
    mod_wrdust = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wts_pw_voss", ejecta_mode="wc_phase_only")
    mod_t21el = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wts_pw_voss", ejecta_mode="ccsn_only_setR_clean54", use_t21_acc_winds_elem=True)

    fspec_m4 = [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 20.0), ("x_w", 0.001, 0.50, 0.07),
                ("x_d_ej", 0.0, 0.80, 0.05), ("w_Emin", 0.0, 1.0, 0.7)]
    fspec_m2 = [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 20.0), ("x_w", 0.001, 0.50, 0.07), ("w_Emin", 0.0, 1.0, 0.7)]
    fx_base = {"f_SB": 1.0, "chi_sput": 0.0, "Z_src": 1.0, "n_cav": 0.0}
    fx_m2 = {"f_SB": 1.0, "x_d_ej": 0.0, "chi_sput": 0.0, "Z_src": 1.0, "n_cav": 0.0}

    for sname, lk_s in [
        ("Baseline (ACE-CRIS + LC18 Prantzos18 Set R clean54)", lik_wts),
        ("Metals-only Z>=6 (25 elem + 9 iso, no H/He slope)", JointLikelihood(mod_wts, iso_mean, iso_cov, metals_only=True)),
        ("Ulysses-HET 58Fe/56Fe (1.14+-0.38)", JointLikelihood(mod_wts, iso_uly, cov_uly)),
        ("Boschini+2020 22Ne/20Ne (4.31x SC)", JointLikelihood(mod_wts, iso_bos, iso_cov)),
        ("LC18 pure rotating v=150 km/s", JointLikelihood(mod_v150, iso_mean, iso_cov)),
        ("LC18 non-rotating v=0 km/s", JointLikelihood(mod_v000, iso_mean, iso_cov)),
        ("LC18 Set F (all M<=120 explode)", JointLikelihood(mod_setF, iso_mean, iso_cov)),
        ("LC18 Set R RAW (incl. 015a150 54Fe spike)", JointLikelihood(mod_raw54, iso_mean, iso_cov)),
        ("Cure D: Pure WC-phase WR dust (x_d^WR)", JointLikelihood(mod_wrdust, iso_mean, iso_cov)),
        ("T21 Geneva elem winds + LC18 isotopes", JointLikelihood(mod_t21el, iso_mean, iso_cov)),
        ("Geneva WR high-58Fe (R58=4.0x, R22=21.2x)", JointLikelihood(mod_t21el, iso_mean, iso_cov, geneva_R58=4.0, geneva_R22=21.2)),
    ]:
        fs2 = [s for s in fspec_m2 if not (lk_s.metals_only and s[0] == "w_Emin")]
        fs4 = [s for s in fspec_m4 if not (lk_s.metals_only and s[0] == "w_Emin")]
        fx2 = dict(fx_m2, w_Emin=0.5) if lk_s.metals_only else fx_m2
        fx4 = dict(fx_base, w_Emin=0.5) if lk_s.metals_only else fx_base
        p2, d2 = fit_model_mle(lk_s, fs2, fx2, n_restarts=6, seed=13)
        p4, d4 = fit_model_mle(lk_s, fs4, fx4, n_restarts=6, seed=13)
        dnll = d2["nll2"] - d4["nll2"]
        dof2 = lk_s.n_obs - (len(fs2) + 1)
        sens_cases.append({
            "scenario": sname,
            "M2_dof": dof2,
            "M2_nll2": d2["nll2"], "M2_chi2_fit": d2["chi2_fit"],
            "M2_chi2_red": float(d2["chi2_fit"] / dof2),
            "M2_p_value": float(chi2_dist.sf(d2["chi2_fit"], dof2)),
            "M2_R58": float(d2["R_iso"][7]),
            "M4_nll2": d4["nll2"], "M4_chi2_fit": d4["chi2_fit"],
            "M4_R58": float(d4["R_iso"][7]),
            "Delta_nll2_M2_minus_M4": float(dnll),
            "M4_x_w": p4["x_w"], "M4_x_d_ej": p4["x_d_ej"], "M4_f56_ej": d4["f_56Fe_ej_dust"],
            "M4_eps": p4["eps"], "M4_eps_gas": d4["eps_gas"],
        })
        print(f"  {sname:52s} | M2 -2lnL={d2['nll2']:5.1f} (fit={d2['chi2_fit']:5.1f}, red={d2['chi2_fit']/dof2:.2f}, R58={d2['R_iso'][7]:.2f}) -> M4={d4['nll2']:5.1f} | x_w={100*p4['x_w']:4.1f}% x_d^ej={100*p4['x_d_ej']:4.1f}%")

    # STEP 7: Multi-Chain Adaptive MCMC Sampling Gas Normalization Jointly
    print("\n=== STEP 7: Multi-Chain Adaptive MCMC + Convergence Table (Joint over theta & eps_gas) ===")
    p4_mle, det4_mle, fspec_m4_c, fx_m4_c, lk_m4_c = mle_cache["M4"]
    fspec_m4_mcmc = fspec_m4_c + [("log10_eps_dust_eff", -1.0, 1.0, float(np.log10(det4_mle["eps_gas"] * p4_mle["eps"])))]
    x4_init = np.array([p4_mle[s[0]] for s in fspec_m4_c] + [float(np.log10(det4_mle["eps_gas"] * p4_mle["eps"]))])
    mcmc_conv_M4 = {}
    for n_per_chain, label_n in [(5000, "20k"), (20000, "80k"), (80000, "320k")]:
        mc = run_adaptive_mcmc(lk_m4_c, fspec_m4_mcmc, fx_m4_c, x4_init, n_chains=4, n_steps=n_per_chain, seed=2026)
        mcmc_conv_M4[label_n] = {k: v for k, v in mc.items() if k != "samples"}
        print(f"  M4 MCMC ({label_n:4s}): acc={mc['acc_rate_mean']:.3f}, max_Rhat={mc['max_rhat']:.4f}, min_ESS={mc['min_ess']:.0f} | "
              f"eps={mc['params']['eps']['median']:.2f}+-{mc['params']['eps']['std']:.2f}, "
              f"x_w={100*mc['params']['x_w']['median']:.2f}+-{100*mc['params']['x_w']['std']:.2f}%, "
              f"x_d^ej={100*mc['params']['x_d_ej']['median']:.1f}+-{100*mc['params']['x_d_ej']['std']:.1f}%")

    # Full production MCMC on M6 (8 physical params + log10(eps_gas*eps_eff) = 9 params) at 4x80k = 320k steps
    fspec_m6_mcmc = fspec_m6 + [("log10_eps_dust_eff", -1.0, 1.0, float(np.log10(det6_mle["eps_gas"] * p6_mle["eps_eff"])))]
    x6_init = np.array([p6_mle[s[0]] for s in fspec_m6] + [float(np.log10(det6_mle["eps_gas"] * p6_mle["eps_eff"]))])
    mc_M6 = run_adaptive_mcmc(lk_m6, fspec_m6_mcmc, fx_m6, x6_init, n_chains=4, n_steps=80000, seed=2028)
    print(f"  M6 MCMC (320k, joint w/ eps_gas, prior-free): acc={mc_M6['acc_rate_mean']:.3f}, max_Rhat={mc_M6['max_rhat']:.4f}, min_ESS={mc_M6['min_ess']:.0f}")
    for nm, st in mc_M6["params"].items():
        print(f"    {nm:18s}: median={st['median']:.4f} [68%: {st['q16']:.4f}, {st['q84']:.4f}] [95%: {st['q025']:.4f}, {st['q975']:.4f}] (q05={st['q05']:.4f}, q95={st['q95']:.4f}) Rhat={st['rhat']:.4f} ESS={st['ess']:.0f}")

    # Derived posterior quantities on prior-free M6 samples (thin by 20 -> 12,000 draws)
    thin = mc_M6["samples"][::20]
    derived = {
        "eps_gas": [], "f_56Fe_ej": [], "fe60_56_undec": [], "eps_raw": [], "eps_eff": [],
        "chi_sput": [], "R58_56": [], "R22_20": [], "dt_60_Myr": [], "F_C": [], "ni59_surv": [],
    }
    f_names = [s[0] for s in fspec_m6_mcmc]
    tau_60 = 2.62 / np.log(2.0)
    tau_59 = 0.076 / np.log(2.0)
    nod_m = mod_wts.tot_nod
    ej_m = mod_wts.ej_num
    r_ni59_fe56_cc = nod_m["Ni59"] / max(ej_m["Fe56"], 1e-30)
    r_ni60_fe56_cc = ej_m["Ni60"] / max(ej_m["Fe56"], 1e-30)
    r_ni60_fe56_ss = mod_wts.init_num["Ni60"] / mod_wts.init_num["Fe56"]
    rng_60 = np.random.default_rng(777)
    for row in thin:
        p = dict(fx_m6)
        for nm, val in zip(f_names, row):
            p[nm] = float(val)
        p["chi_sput"] = 10.0 ** p["log10_chi_sput"]
        _, _, _, f_fe_p = mod_wts._sput_interp(p.get("logT_SB", 6.6), p["chi_sput"])
        p["eps"] = p["eps_eff"] / max(f_fe_p, 1e-4)
        eg_p = (10.0 ** p["log10_eps_dust_eff"]) / max(p["eps_eff"], 1e-8)
        pr = mod_wts.predict(p)
        derived["eps_gas"].append(float(eg_p))
        derived["f_56Fe_ej"].append(pr["f_56Fe_ej_dust"])
        derived["fe60_56_undec"].append(pr["fe60_56_undecayed"])
        derived["eps_raw"].append(p["eps"])
        derived["eps_eff"].append(p["eps"] * pr["sput_info"]["F_Fe"])
        derived["chi_sput"].append(p["chi_sput"])
        derived["R58_56"].append(float(pr["R_iso"][7]))
        derived["R22_20"].append(float(pr["R_iso"][0]))
        derived["F_C"].append(pr["sput_info"]["F_C"])
        fe60_obs_draw = max(rng_60.normal(7.5e-5, 2.9e-5), 1.0e-5)
        if pr["fe60_56_undecayed"] > fe60_obs_draw:
            dt = tau_60 * np.log(pr["fe60_56_undecayed"] / fe60_obs_draw)
            derived["dt_60_Myr"].append(float(dt))
            f_ej_p = pr["f_56Fe_ej_dust"]
            ni59_60_0 = (f_ej_p * r_ni59_fe56_cc) / max((1.0 - f_ej_p) * r_ni60_fe56_ss + f_ej_p * r_ni60_fe56_cc, 1e-30)
            derived["ni59_surv"].append(float(ni59_60_0 * np.exp(-dt / tau_59)))

    derived_summary = {}
    for k, arr in derived.items():
        a = np.array(arr)
        if len(a) > 0:
            q = np.percentile(a, [2.5, 5.0, 16.0, 50.0, 84.0, 95.0, 97.5])
            derived_summary[k] = {
                "n_valid": int(len(a)),
                "n_total": int(len(thin)),
                "median": float(q[3]),
                "q025": float(q[0]), "q05": float(q[1]), "q16": float(q[2]),
                "q84": float(q[4]), "q95": float(q[5]), "q975": float(q[6]),
            }
    print("\n  M6 (Prior-Free, Exact Marginal) Derived Posterior Quantities:")
    for k, v in derived_summary.items():
        print(f"    {k:14s}: median={v['median']:.4g} [68%: {v['q16']:.4g}, {v['q84']:.4g}] [95%: {v['q025']:.4g}, {v['q975']:.4g}] (q95={v['q95']:.4g}, n={v['n_valid']}/{v['n_total']})")

    def summarize_extra_mcmc(lk_ex, fspec_phys, fx_ex, seed_ex, n_steps_ex=50000):
        p_ex, d_ex = fit_model_mle(lk_ex, fspec_phys, fx_ex, n_restarts=6, seed=42)
        lg_de = float(np.log10(d_ex["eps_gas"] * p_ex["eps_eff"]))
        fspec_ex = fspec_phys + [("log10_eps_dust_eff", -1.0, 1.0, lg_de)]
        x0_ex = np.array([p_ex[s[0]] for s in fspec_phys] + [lg_de])
        mc_ex = run_adaptive_mcmc(lk_ex, fspec_ex, fx_ex, x0_ex, n_chains=4, n_steps=n_steps_ex, seed=seed_ex)
        thin_ex = mc_ex["samples"][::20]
        fn_ex = [s[0] for s in fspec_ex]
        r58_e, f56_e, fe60_e, eg_e = [], [], [], []
        for row in thin_ex:
            p = dict(fx_ex)
            for nm, val in zip(fn_ex, row):
                p[nm] = float(val)
            p["chi_sput"] = 10.0 ** p["log10_chi_sput"]
            _, _, _, ff = mod_wts._sput_interp(p.get("logT_SB", 6.6), p["chi_sput"])
            p["eps"] = p["eps_eff"] / max(ff, 1e-4)
            eg_e.append(float((10.0 ** p["log10_eps_dust_eff"]) / max(p["eps_eff"], 1e-8)))
            pr = mod_wts.predict(p)
            r58_e.append(float(pr["R_iso"][7]))
            f56_e.append(pr["f_56Fe_ej_dust"])
            fe60_e.append(pr["fe60_56_undecayed"])
        der_ex = {}
        for k, arr in [("eps_gas", eg_e), ("R58_56", r58_e), ("f_56Fe_ej", f56_e), ("fe60_56_undec", fe60_e)]:
            q = np.percentile(arr, [2.5, 5.0, 16.0, 50.0, 84.0, 95.0, 97.5])
            der_ex[k] = {"median": float(q[3]), "q025": float(q[0]), "q05": float(q[1]),
                         "q16": float(q[2]), "q84": float(q[4]), "q95": float(q[5]), "q975": float(q[6])}
        p_ex["eps_gas"] = float(d_ex["eps_gas"])
        return {
            "mle_nll2": float(d_ex["nll2"]),
            "mle_chi2_fit": float(d_ex["chi2_fit"]),
            "mle_chi2_el": float(d_ex["chi2_el"]),
            "mle_logdet_el": float(d_ex["logdet_el"]),
            "mle_chi2_iso": float(d_ex["chi2_iso"]),
            "mle_params": p_ex,
            **{k: v for k, v in mc_ex.items() if k != "samples"},
            "derived": der_ex,
        }

    # Power-likelihood tempered M6 sensitivity (L^{1/s^2} with s^2 = chi2_fit_M6 / dof)
    s2_m6 = det6_mle["chi2_fit"] / (N_obs - (len(fspec_m6) + 1))
    lik_m6_temp = JointLikelihood(mod_wts, iso_mean, iso_cov, chi2_scale=s2_m6)
    mc_M6_temp = summarize_extra_mcmc(lik_m6_temp, fspec_m6, fx_m6, seed_ex=3030, n_steps_ex=50000)
    mc_M6_temp["chi2_scale"] = float(s2_m6)

    # Complementary poor-fit checks: (a) explicit elemental sigma_sys floor (consistent log-det), (b) well-fit subset
    fspec_m6_sf = fspec_m6 + [("sigma_sys", 0.0, 0.50, 0.16)]
    mc_M6_sf = summarize_extra_mcmc(lik_sf, fspec_m6_sf, fx_m6, seed_ex=5050, n_steps_ex=50000)
    lik_clean = JointLikelihood(mod_wts, iso_uly, cov_uly, elem_mask=mask_Z30_noNa)
    mc_M6_clean = summarize_extra_mcmc(lik_clean, fspec_m6, fx_m6, seed_ex=4040, n_steps_ex=50000)

    print(f"\n  M6 Power-Tempered MCMC (s^2={s2_m6:.3f}, 200k): max_Rhat={mc_M6_temp['max_rhat']:.4f}, min_ESS={mc_M6_temp['min_ess']:.0f} | "
          f"f_SB={mc_M6_temp['params']['f_SB']['median']:.3f}, x_w={100*mc_M6_temp['params']['x_w']['median']:.2f}%, R58={mc_M6_temp['derived']['R58_56']['median']:.3f}")
    print(f"  M6 + sigma_sys MCMC (200k): max_Rhat={mc_M6_sf['max_rhat']:.4f}, min_ESS={mc_M6_sf['min_ess']:.0f} | "
          f"sig_sys={100*mc_M6_sf['params']['sigma_sys']['median']:.1f}%, f_SB={mc_M6_sf['params']['f_SB']['median']:.3f}, "
          f"x_w={100*mc_M6_sf['params']['x_w']['median']:.2f}%, R58={mc_M6_sf['derived']['R58_56']['median']:.3f}")
    print(f"  M6 Well-Fit Subset MCMC (Z<=30 excl Na + Ulysses 58Fe, 200k): max_Rhat={mc_M6_clean['max_rhat']:.4f}, min_ESS={mc_M6_clean['min_ess']:.0f} | "
          f"f_SB={mc_M6_clean['params']['f_SB']['median']:.3f}, x_w={100*mc_M6_clean['params']['x_w']['median']:.2f}%, R58={mc_M6_clean['derived']['R58_56']['median']:.3f}")

    out = {
        "runtime_sec": float(time.time() - t0),
        "propagation": prop_res,
        "dust_sputtering": dust_res,
        "analytic_theorem_table": theorem_table,
        "limiting_case_tatischeff2021": t21_repro,
        "limiting_case_binns2005": binns_repro,
        "model_ladder_M0_M6": ladder_results,
        "m6_diagnostics": m6_diagnostics,
        "cavity_density_profile_M7": {
            "M6_full_8param": cav_M6,
            "M4_restricted_5param": cav_M4,
            "M6_sigma_sys": cav_M6_sf,
            "M6_ulysses58": cav_M6_uly,
            "M6_Zle30_noNa_ulysses58": cav_M6_clean_uly,
            "M4_Zle30_noNa_ulysses58": cav_M4_clean_uly,
        },
        "cavity_geometry_energy_sensitivity": cav_variants,
        "cavity_secondary_21Ne": cav_sec21,
        "sputtering_profile_SB_vs_WIM": sput_profile,
        "sensitivity_matrix": sens_cases,
        "mcmc_convergence_M4": mcmc_conv_M4,
        "mcmc_M6": {k: v for k, v in mc_M6.items() if k != "samples"},
        "mcmc_M6_derived": derived_summary,
        "mcmc_M6_tempered": mc_M6_temp,
        "mcmc_M6_sigma_sys": mc_M6_sf,
        "mcmc_M6_clean_subset": mc_M6_clean,
    }
    out_path = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved {out_path} in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
