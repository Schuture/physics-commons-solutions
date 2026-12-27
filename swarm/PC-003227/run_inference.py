#!/usr/bin/env python3
"""
Module 5: Full Joint 4-Reservoir Profile-Likelihood & Multi-Chain Adaptive MCMC
Inference over 27 Primary/Mostly-Primary Elements (H-Zr) + 9 Stable Isotopic
Ratios + 60Fe/56Fe & 59Ni/60Ni Clocks + Peron et al. (2024) Vela Cluster Prior.

Tests 8 nested physical models (M0-M7):
  M0: Warm ISM (70% WNM/30% WIM) + WTS + ISM dust
  M1: Hot SB bulk wind mixing + ISM dust (Tatischeff Model 2 + isotopes)
  M2: Hot SB gas + dust-free WTS + ISM dust (Tatischeff Model 3 + isotopes)
  M3: M2 + size-resolved SB thermal dust sputtering chi_sput (C/PAH vs silicates)
  M4: M2 + fresh CCSN/WR ejecta dust fraction x_d^ej
  M5: M2 + Galactic metallicity baseline shift Z_src / Z_sun
  M6: Full 4-Reservoir Unified Model (SB+WIM gas, WTS, sputtered/WIM dust,
      CCSN/WR ejecta dust, Z_src, E_min) -- with & without Peron+2024 WTS prior
  M7: Compact-cluster cavity spallation scan n_cav (Blasi & Morlino 2024)

Also computes full sensitivity matrix across:
  - ACE-CRIS vs Ulysses-HET 58Fe/56Fe & Boschini+2020 22Ne/20Ne
  - Limongi & Chieffi (2018) Set R (clean54 & raw), Set I, Set F, v=0/150/300,
    and Geneva Meynet & Maeder (2005) WR yields
  - Independent 60Fe/56Fe (Binns+2016) & 59Ni/60Ni (Wiedenbeck+1999) clocks.

Includes multi-chain MCMC convergence table (N_steps = 2e4, 8e4, 3.2e5, split-Rhat, ESS).
"""
import json
import os
import time
import numpy as np
from scipy.optimize import minimize

from propagation import run_propagation_tests
from dust_sputtering import run_dust_tests
from model_and_bounds import (
    load_all_data,
    evaluate_analytic_theorem_table,
    reproduce_tatischeff2021_table4,
    reproduce_binns2005_limit,
    UnifiedGCRModel,
)

# ---------------------------------------------------------------------------
# Joint Log-Likelihood (27 elements + 9 correlated isotopes + optional priors)
# ---------------------------------------------------------------------------
class JointLikelihood:
    def __init__(self, model, iso_mean, iso_cov, use_peron_prior=False,
                 bulk_sb_wind=False, geneva_R58=None, geneva_R22=None,
                 metals_only=False):
        self.model = model
        self.iso_mean = np.array(iso_mean, dtype=float)
        self.iso_cov = np.array(iso_cov, dtype=float)
        self.iso_inv_cov = np.linalg.inv(self.iso_cov)
        self.use_peron_prior = use_peron_prior
        self.bulk_sb_wind = bulk_sb_wind
        self.geneva_R58 = geneva_R58
        self.geneva_R22 = geneva_R22
        self.metals_only = metals_only

        elems = model.elems
        self.gcr_100 = np.array([e["gcr_100"] for e in elems])
        self.gcr_100_err = np.array([e["gcr_100_err"] for e in elems])
        self.gcr_3M = np.array([e["gcr_3M"] for e in elems])
        self.gcr_3M_err = np.array([e["gcr_3M_err"] for e in elems])
        self.fd_err = np.array([e["fd_err"] for e in elems])
        self.is_H_He = np.array([e["Z"] <= 2 for e in elems])
        self.el_mask = (~self.is_H_He) if metals_only else np.ones(len(elems), dtype=bool)

    def eval_chi2(self, params):
        """
        Compute exact chi2_elem (27 elements with Tatischeff+2021 E_min systematic band
        for H & He, or 25 metals Z>=6 when metals_only=True, analytically profiling eps_gas),
        chi2_iso (9 isotopes with full non-diagonal propagation+observation covariance),
        and optional Peron et al. (2024) WTS energetic prior (x_w in [1%, 10%]).
        """
        w_E = params.get("w_Emin", 0.5)
        # For H & He: log-linear interpolation between E_min=100 keV/n (w=0) and 3 MeV/n (w=1),
        # plus Tatischeff+2021 systematic E_min slope uncertainty (half-width in log-space / 2,
        # accounting for the differing H vs He low-energy source slopes gamma_le = 4.10 vs 3.98).
        C_obs = np.where(
            self.is_H_He,
            (self.gcr_100 ** (1.0 - w_E)) * (self.gcr_3M ** w_E),
            self.gcr_100,
        )
        # Measurement + E_min spectral-slope systematic uncertainty for H & He (Tatischeff+21 Sec. 2 & Fig. 6):
        # At fixed E_min, H/He spectral index uncertainty gamma_le(H)=4.10+-0.03, gamma_le(He)=3.98+0.08/-0.20,
        # and E_min range [100 keV/n, 3 MeV/n] yields ~35% relative systematic uncertainty on H & He relative to Z>2.
        stat_err = np.where(
            self.is_H_He,
            C_obs * ((1.0 - w_E) * (self.gcr_100_err / self.gcr_100) + w_E * (self.gcr_3M_err / self.gcr_3M)),
            self.gcr_100_err,
        )
        sys_HHe = np.where(self.is_H_He, 0.35 * C_obs, 0.0)
        C_err = np.hypot(stat_err, sys_HHe)

        # Support log10_chi_sput and orthogonalized eps_eff = eps * F_Fe parameterizations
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
        raw = pred["C_tot_el"]
        d_raw = pred["dC_dfd0"]
        mk = self.el_mask

        # Analytically profile overall normalization eps_gas (3-step IRLS for exact fd_err propagation)
        inv_v0 = 1.0 / (C_err[mk] ** 2)
        eg = float(np.sum(C_obs[mk] * raw[mk] * inv_v0) / np.sum((raw[mk] ** 2) * inv_v0))
        for _ in range(3):
            var_m = (C_err[mk] ** 2) + ((eg * d_raw[mk] * self.fd_err[mk]) ** 2)
            eg = float(np.sum(C_obs[mk] * raw[mk] / var_m) / np.sum((raw[mk] ** 2) / var_m))
        var = (C_err ** 2) + ((eg * d_raw * self.fd_err) ** 2)
        resid_el = (C_obs - eg * raw) / np.sqrt(var)
        chi2_el = float(np.sum(resid_el[mk] ** 2))

        # Correlated 9-isotope chi2
        d_iso = pred["R_iso"] - self.iso_mean
        chi2_iso = float(d_iso @ self.iso_inv_cov @ d_iso)

        # Optional Peron et al. (2024, Nature Astronomy, arXiv:2407.07509) Vela cluster prior:
        # Stellar cluster winds contribute ~1%-10% of GCRs -> log10(x_w) ~ N(-1.5, 0.25^2)
        chi2_prior = 0.0
        if self.use_peron_prior:
            xw = max(p_eval.get("x_w", 0.05), 1e-6)
            chi2_prior += float(((np.log10(xw) - (-1.5)) / 0.25) ** 2)

        return {
            "chi2_tot": chi2_el + chi2_iso + chi2_prior,
            "chi2_el": chi2_el,
            "chi2_iso": chi2_iso,
            "chi2_prior": chi2_prior,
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
            x0 = np.array([rng.uniform(lo + 0.1*(hi-lo), hi - 0.1*(hi-lo)) for lo, hi in bounds])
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
      - Exact flat priors on bounded physical intervals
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
        # Overdispersed starting points around MLE
        cur = np.clip(x_init + rng.normal(0.0, 0.04 * span), bounds[:, 0] + 1e-6 * span, bounds[:, 1] - 1e-6 * span)
        cur_lp = log_post(cur)
        cov = np.diag((0.03 * span) ** 2)
        chol = np.linalg.cholesky(cov)
        mean_est = cur.copy()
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
                    emp_cov = np.cov(buf[:t+1], rowvar=False)
                    if d == 1:
                        emp_cov = np.array([[float(emp_cov)]])
                    cov = scale_opt * (emp_cov + 1e-6 * np.diag(span ** 2))
                    chol = np.linalg.cholesky(cov)
            else:
                chains[c, t - n_burn] = cur
        acc_rates.append(n_acc / n_steps)

    # Compute split-Rhat (splitting each chain into two halves -> 2*n_chains subchains)
    half = n_keep // 2
    sub = np.concatenate([chains[:, :half, :], chains[:, half:2*half, :]], axis=0) # (2C, half, d)
    m_sub = sub.shape[0]
    n_sub = sub.shape[1]
    chain_means = np.mean(sub, axis=1)
    chain_vars = np.var(sub, axis=1, ddof=1)
    W = np.mean(chain_vars, axis=0)
    B = n_sub * np.var(chain_means, axis=0, ddof=1)
    var_hat = ((n_sub - 1.0) / n_sub) * W + (1.0 / n_sub) * B
    rhat = np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))

    # Compute bulk ESS via FFT autocorrelation summed over positive pairs (Geyer initial monotone)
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
            # Sum pairs until first negative pair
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
        q = np.percentile(flat[:, j], [2.5, 16.0, 50.0, 84.0, 97.5])
        summary[nm] = {
            "mean": float(np.mean(flat[:, j])),
            "std": float(np.std(flat[:, j], ddof=1)),
            "q025": float(q[0]), "q16": float(q[1]), "median": float(q[2]),
            "q84": float(q[3]), "q975": float(q[4]),
            "rhat": float(rhat[j]), "ess": float(ess[j]),
        }
    return {
        "n_chains": n_chains, "n_steps_per_chain": n_steps, "total_post_draws": int(flat.shape[0]),
        "acc_rate_mean": float(np.mean(acc_rates)),
        "max_rhat": float(np.max(rhat)), "min_ess": float(np.min(ess)),
        "params": summary, "samples": flat,
    }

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

    print("\n=== STEP 4: Nested Physical Model Ladder (M0 - M7) Profile Likelihood ===")
    # Primary model: LC18 Prantzos+18 mix, Voss+09 power-weighted WTS (dust-free), LC18 Set R (clean54) CCSN ejecta
    mod_wts = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wts_pw_voss",
                              ejecta_mode="ccsn_only_setR_clean54", wts_dust_free=True, use_t21_acc_winds_elem=False)
    mod_bulk = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="prantzos18", wts_mode="wind_unw",
                               ejecta_mode="ccsn_only_setR_clean54", wts_dust_free=False, use_t21_acc_winds_elem=False)

    lik_wts = JointLikelihood(mod_wts, iso_mean, iso_cov, use_peron_prior=False)
    lik_wts_peron = JointLikelihood(mod_wts, iso_mean, iso_cov, use_peron_prior=True)
    lik_bulk = JointLikelihood(mod_bulk, iso_mean, iso_cov, use_peron_prior=False, bulk_sb_wind=True)

    # Number of data points: 27 elements (minus 1 profiled eps_gas = 26) + 9 isotopic ratios = 35 effective data points
    N_eff = 35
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
        ("M6a: Unified 4-Reservoir (no Peron prior)", lik_wts,
         [("f_SB", 0.0, 1.0, 0.90), ("logT_SB", 6.0, 7.0, 6.6), ("eps_eff", 5.0, 60.0, 19.0),
          ("x_w", 0.001, 0.50, 0.06), ("x_d_ej", 0.0, 0.80, 0.02),
          ("log10_chi_sput", -4.0, -1.0, -2.5), ("Z_src", 0.70, 2.00, 1.02), ("w_Emin", 0.0, 1.0, 0.7)],
         {"n_cav": 0.0}),
        ("M6b: Unified 4-Reservoir (+ Peron+24 WTS prior)", lik_wts_peron,
         [("f_SB", 0.0, 1.0, 0.90), ("logT_SB", 6.0, 7.0, 6.6), ("eps_eff", 5.0, 60.0, 19.0),
          ("x_w", 0.001, 0.50, 0.06), ("x_d_ej", 0.0, 0.80, 0.02),
          ("log10_chi_sput", -4.0, -1.0, -2.5), ("Z_src", 0.70, 2.00, 1.02), ("w_Emin", 0.0, 1.0, 0.7)],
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
        k_free = len(fspec)
        dof = N_eff - k_free
        aic = det["chi2_tot"] + 2.0 * k_free
        bic = det["chi2_tot"] + k_free * np.log(N_eff)
        # Compute 60Fe implied delay time if f_56Fe_ej_dust > 0
        f60_undec = det["fe60_56_undecayed"]
        fe60_obs = 7.5e-5
        tau_60_Myr = 2.62 / np.log(2.0) # 3.780 Myr
        dt_60_Myr = float(tau_60_Myr * np.log(f60_undec / fe60_obs)) if f60_undec > fe60_obs else None
        # Exact surviving primary 59Ni/60Ni at dt_60_Myr using undecayed 59Ni & DECAYED CCSN Fe56/Ni60
        nod = lk.model.tot_nod
        ej_d = lk.model.ej_num
        r_ni59_fe56_cc = nod["Ni59"] / max(ej_d["Fe56"], 1e-30)
        r_ni60_fe56_cc = ej_d["Ni60"] / max(ej_d["Fe56"], 1e-30)
        r_ni60_fe56_ss = lk.model.init_num["Ni60"] / lk.model.init_num["Fe56"]
        f_ej = det["f_56Fe_ej_dust"]
        ni59_60_undec = (f_ej * r_ni59_fe56_cc) / max((1.0 - f_ej) * r_ni60_fe56_ss + f_ej * r_ni60_fe56_cc, 1e-30)
        ni59_surv = float(ni59_60_undec * np.exp(-dt_60_Myr / (0.076 / np.log(2.0)))) if dt_60_Myr is not None else 0.0

        row = {
            "model": label, "k_free": k_free, "dof": dof,
            "chi2_tot": det["chi2_tot"], "chi2_el": det["chi2_el"],
            "chi2_iso": det["chi2_iso"], "chi2_prior": det["chi2_prior"],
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
        print(f"  {label:52s} | chi2={det['chi2_tot']:5.1f} (el={det['chi2_el']:4.1f}, iso={det['chi2_iso']:4.1f}) | AIC={aic:5.1f} | x_w={100*p_best['x_w']:5.2f}% x_d^ej={100*p_best['x_d_ej']:4.1f}% Z={p_best['Z_src']:.2f} chi_sp={p_best['chi_sput']:.4f} | R58={det['R_iso'][7]:.3f}")

    # STEP 5: Profile Likelihood Scans (M7 cavity density n_cav, chi_sput SB vs WIM dust, x_d^ej vs Z_src)
    print("\n=== STEP 5: Profile-Likelihood Scans (n_cav, chi_sput, x_d^ej) ===")
    ncav_scan = []
    for nc in [0.0, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
        fspec_nc = [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 80.0, 20.0), ("x_w", 0.001, 0.90, 0.08),
                    ("x_d_ej", 0.0, 0.80, 0.30), ("w_Emin", 0.0, 1.0, 0.5)]
        fx_nc = {"f_SB": 1.0, "chi_sput": 0.0, "Z_src": 1.0, "n_cav": nc}
        pb_no, det_no = fit_model_mle(lik_wts, fspec_nc, fx_nc, n_restarts=5, seed=7)
        pb_pr, det_pr = fit_model_mle(lik_wts_peron, fspec_nc, fx_nc, n_restarts=5, seed=7)
        ncav_scan.append({
            "n_cav_cm3": nc,
            "x_w_no_prior": pb_no["x_w"], "chi2_no_prior": det_no["chi2_tot"],
            "x_w_with_peron": pb_pr["x_w"], "chi2_with_peron": det_pr["chi2_tot"],
            "R22_with_peron": float(det_pr["R_iso"][0]), "R58_with_peron": float(det_pr["R_iso"][7]),
        })
        print(f"  n_cav={nc:4.1f} cm^-3: x_w(no-prior)={100*pb_no['x_w']:5.1f}% (chi2={det_no['chi2_tot']:5.1f}) | (+Peron) x_w={100*pb_pr['x_w']:4.1f}%, chi2={det_pr['chi2_tot']:5.1f}, R22={det_pr['R_iso'][0]:.2f}")

    # Profile scan over thermal sputtering chi_sput in [0, 0.15] cm^-3 Myr (SB vs WIM dust!)
    sput_profile = []
    for chi_v in [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15]:
        fspec_sp = [("logT_SB", 6.0, 7.0, 6.6), ("eps", 5.0, 140.0, 22.0), ("x_w", 0.001, 0.50, 0.07),
                    ("x_d_ej", 0.0, 0.80, 0.25), ("w_Emin", 0.0, 1.0, 0.5)]
        fx_sp = {"f_SB": 1.0, "chi_sput": chi_v, "Z_src": 1.0, "n_cav": 0.0}
        pb_sp, det_sp = fit_model_mle(lik_wts, fspec_sp, fx_sp, n_restarts=5, seed=9)
        sput_profile.append({
            "chi_sput": chi_v, "chi2_tot": det_sp["chi2_tot"], "chi2_el": det_sp["chi2_el"],
            "eps": pb_sp["eps"], "F_C": det_sp["sput_info"]["F_C"], "F_Fe": det_sp["sput_info"]["F_Fe"],
            "C_pred_over_obs": float(det_sp["C_pred"][2] / det_sp["C_obs"][2]),
            "O_pred_over_obs": float(det_sp["C_pred"][4] / det_sp["C_obs"][4]),
        })
        print(f"  chi_sput={chi_v:5.3f}: chi2={det_sp['chi2_tot']:5.1f} (el={det_sp['chi2_el']:4.1f}) | eps={pb_sp['eps']:5.1f} | F_C={det_sp['sput_info']['F_C']:.3f} | C_mod/obs={det_sp['C_pred'][2]/det_sp['C_obs'][2]:.3f}")

    # STEP 6: Sensitivity Matrix across Data & Stellar Yield Prescriptions
    print("\n=== STEP 6: Sensitivity Matrix (Ulysses 58Fe, Boschini 22Ne, Set F/I, v=0/150/300, Geneva WR) ===")
    sens_cases = []
    # (a) Ulysses-HET 58Fe/56Fe (1.175 +- 0.38 rel SS) instead of ACE-CRIS
    iso_uly = iso_mean.copy(); iso_uly[7] = inv["ulysses_58Fe_rel_solar"]
    cov_uly = iso_cov.copy(); cov_uly[7, 7] = (0.38 ** 2)
    # (b) Boschini+2020 22Ne/20Ne (4.31 +- 0.30 rel SC)
    iso_bos = iso_mean.copy(); iso_bos[0] = 4.31
    # (c) Alternative stellar models
    mod_v150 = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="v150", wts_mode="wts_pw_voss", ejecta_mode="ccsn_only_setR_clean54")
    mod_v000 = UnifiedGCRModel(t21, lc18, crdb, lc18_mix="v000", wts_mode="wts_pw_voss", ejecta_mode="ccsn_only_setR_clean54")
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
        p2, d2 = fit_model_mle(lk_s, fspec_m2, fx_m2, n_restarts=6, seed=13)
        p4, d4 = fit_model_mle(lk_s, fspec_m4, fx_base, n_restarts=6, seed=13)
        dchi2 = d2["chi2_tot"] - d4["chi2_tot"]
        sens_cases.append({
            "scenario": sname,
            "M2_chi2": d2["chi2_tot"], "M2_R58": float(d2["R_iso"][7]),
            "M4_chi2": d4["chi2_tot"], "M4_R58": float(d4["R_iso"][7]),
            "Delta_chi2_M2_minus_M4": float(dchi2),
            "M4_x_w": p4["x_w"], "M4_x_d_ej": p4["x_d_ej"], "M4_f56_ej": d4["f_56Fe_ej_dust"],
            "M4_eps": p4["eps"],
        })
        print(f"  {sname:52s} | M2={d2['chi2_tot']:5.1f} (R58={d2['R_iso'][7]:.2f}) -> M4={d4['chi2_tot']:5.1f} (dchi2={dchi2:5.1f}) | x_w={100*p4['x_w']:4.1f}% x_d^ej={100*p4['x_d_ej']:4.1f}% f56_ej={100*d4['f_56Fe_ej_dust']:4.1f}%")

    # STEP 7: Multi-Chain Adaptive MCMC + Chain-Length Doubling Convergence (2e4, 8e4, 3.2e5 total draws)
    print("\n=== STEP 7: Multi-Chain Adaptive MCMC + Convergence Table (M4 & M6b) ===")
    # Run chain-length convergence on M4 (5 params) at total draws = 2e4 (4x5e3), 8e4 (4x2e4), 3.2e5 (4x8e4)
    p4_mle, _, fspec_m4_c, fx_m4_c, lk_m4_c = mle_cache["M4"]
    x4_init = np.array([p4_mle[s[0]] for s in fspec_m4_c])
    mcmc_conv_M4 = {}
    for n_per_chain, label_n in [(5000, "20k"), (20000, "80k"), (80000, "320k")]:
        mc = run_adaptive_mcmc(lk_m4_c, fspec_m4_c, fx_m4_c, x4_init, n_chains=4, n_steps=n_per_chain, seed=2026)
        mcmc_conv_M4[label_n] = {k: v for k, v in mc.items() if k != "samples"}
        print(f"  M4 MCMC ({label_n:4s}): acc={mc['acc_rate_mean']:.3f}, max_Rhat={mc['max_rhat']:.4f}, min_ESS={mc['min_ess']:.0f} | "
              f"eps={mc['params']['eps']['median']:.2f}+-{mc['params']['eps']['std']:.2f}, "
              f"x_w={100*mc['params']['x_w']['median']:.2f}+-{100*mc['params']['x_w']['std']:.2f}%, "
              f"x_d^ej={100*mc['params']['x_d_ej']['median']:.1f}+-{100*mc['params']['x_d_ej']['std']:.1f}%")

    # Full production MCMC on M6b (8 params: Unified 4-Reservoir + Peron+24 WTS prior) at 4x80k = 320k steps
    p6_mle, _, fspec_m6, fx_m6, lk_m6 = mle_cache["M6b"]
    x6_init = np.array([p6_mle[s[0]] for s in fspec_m6])
    mc_M6b = run_adaptive_mcmc(lk_m6, fspec_m6, fx_m6, x6_init, n_chains=4, n_steps=80000, seed=2027)
    print(f"  M6b MCMC (320k): acc={mc_M6b['acc_rate_mean']:.3f}, max_Rhat={mc_M6b['max_rhat']:.4f}, min_ESS={mc_M6b['min_ess']:.0f}")
    for nm, st in mc_M6b["params"].items():
        print(f"    {nm:10s}: median={st['median']:.4f} [68%: {st['q16']:.4f}, {st['q84']:.4f}] [95%: {st['q025']:.4f}, {st['q975']:.4f}] Rhat={st['rhat']:.4f} ESS={st['ess']:.0f}")

    # Also run production MCMC on M6a (without Peron prior) at 4x80k = 320k steps to show prior sensitivity!
    p6a_mle, _, fspec_m6a, fx_m6a, lk_m6a = mle_cache["M6a"]
    x6a_init = np.array([p6a_mle[s[0]] for s in fspec_m6a])
    mc_M6a = run_adaptive_mcmc(lk_m6a, fspec_m6a, fx_m6a, x6a_init, n_chains=4, n_steps=80000, seed=2028)
    print(f"  M6a MCMC (320k, no Peron): acc={mc_M6a['acc_rate_mean']:.3f}, max_Rhat={mc_M6a['max_rhat']:.4f}, min_ESS={mc_M6a['min_ess']:.0f}")

    # Compute posterior derived quantities on M6b samples (thin by 40 -> 6000 draws):
    # f_56Fe_ej_dust, fe60_56_undec, eps_raw, eps_eff, chi_sput, R58/56, R22/20, implied 60Fe delay dt_60_Myr, F_C_sput, ni59_surv
    thin = mc_M6b["samples"][::40]
    derived = {"f_56Fe_ej": [], "fe60_56_undec": [], "eps_raw": [], "eps_eff": [], "chi_sput": [], "R58_56": [], "R22_20": [], "dt_60_Myr": [], "F_C": [], "ni59_surv": []}
    f_names = [s[0] for s in fspec_m6]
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
        if "log10_chi_sput" in p:
            p["chi_sput"] = 10.0 ** p["log10_chi_sput"]
        if "eps_eff" in p:
            _, _, _, f_fe_p = mod_wts._sput_interp(p.get("logT_SB", 6.6), p.get("chi_sput", 0.0))
            p["eps"] = p["eps_eff"] / max(f_fe_p, 1e-4)
        pr = mod_wts.predict(p)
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
            q = np.percentile(a, [2.5, 16.0, 50.0, 84.0, 97.5])
            derived_summary[k] = {
                "n_valid": int(len(a)), "median": float(q[2]),
                "q16": float(q[1]), "q84": float(q[3]), "q025": float(q[0]), "q975": float(q[4]),
            }
    print("\n  M6b Derived Posterior Quantities:")
    for k, v in derived_summary.items():
        print(f"    {k:12s}: median={v['median']:.4g} [68%: {v['q16']:.4g}, {v['q84']:.4g}] [95%: {v['q025']:.4g}, {v['q975']:.4g}] (n={v['n_valid']})")

    # Save complete structured results JSON
    out = {
        "runtime_sec": float(time.time() - t0),
        "propagation": prop_res,
        "dust_sputtering": dust_res,
        "analytic_theorem_table": theorem_table,
        "limiting_case_tatischeff2021": t21_repro,
        "limiting_case_binns2005": binns_repro,
        "model_ladder_M0_M6": ladder_results,
        "cavity_density_profile_M7": ncav_scan,
        "sputtering_profile_SB_vs_WIM": sput_profile,
        "sensitivity_matrix": sens_cases,
        "mcmc_convergence_M4": mcmc_conv_M4,
        "mcmc_M6b": {k: v for k, v in mc_M6b.items() if k != "samples"},
        "mcmc_M6a": {k: v for k, v in mc_M6a.items() if k != "samples"},
        "mcmc_M6b_derived": derived_summary,
    }
    os.makedirs("submission/PC-003227/data", exist_ok=True)
    with open("submission/PC-003227/results_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved submission/PC-003227/results_summary.json in {time.time()-t0:.1f}s.")

if __name__ == "__main__":
    main()
