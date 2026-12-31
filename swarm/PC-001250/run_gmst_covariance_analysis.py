#!/usr/bin/env python3
"""
Documented GMST error-covariance derivation and comprehensive sensitivity suite
for PC-001250 (N=200,000, dt=0.5 yr, seed=20261225).

Replaces the independent-error assumption across the three 1850-1900-referenced
GMST warming windows (1951-1980, 1995-2014, 2016-2025) with documented error
covariances Sigma_GMST = Sigma_obs + Sigma_IV built directly from raw files in
data/:
  1. Observational covariance Sigma_obs:
     - HadCRUT5.1.0.0 200-member ensemble + uncorrelated annual coverage variance
       (Morice et al. 2021; exact HadCRUT5 version adopted in IGCC 2025), plus
       within-period-correlated coverage check.
     - IGCC 2025 Table 5 multi-dataset observational covariance: adds shared
       1850-1900 structural baseline variance (sb_struct = 0.0568 K) matching
       IGCC Table 5's 0.070 K observational 1-sigma on 2016-2025.
  2. Internal-variability covariance Sigma_IV:
     - 40 strictly clean CMIP6 models in 4xCO2_cummins_ebm3.csv (Cummins et al.
       2020; Smith et al. 2024 OMS-NetZero/FAIR): exact analytical continuous-time
       annual-averaged stationary autocovariance (40-model mean and median, plus
       instantaneous annual check).
     - Empirical Ribes, Qasmi & Gillett (2021) MAR(2) MLE and single-timescale
       AR(1) MLE on 1850-2025 IGCC-minus-forced residuals jointly accounting for
       HadCRUT5.1.0.0's 176x176 measurement error covariance (iterated to fixed
       point; plus 1900-2025 and HadCRUT5.1-target cross-checks).
     - Canonical interannual AR(1) (sigma=0.10 K, phi=0.60, matching Sec. 4.2.1).
  3. Diagnostic stress tests:
     - Original diagonal (rho = 0).
     - Fixed original marginals [0.080, 0.065, 0.070] K with equicorrelation
       rho in {0.3, 0.5, 0.6, 0.7, 0.8}.
     - Original diagonal + shared baseline term sb in {0.04, 0.05, 0.07} K.

Evaluates all 17 covariance specifications at N=200,000, dt=0.5 yr on Part (i)
(C1/C2 ERF_aer, ECS, TCR, variance-removal ceiling) and Part (ii) (P0 drop,
P0 hold-2025-nat, P0 anthro-only, P3 drop/hold, P7b drop/hold, P8_ssp1vl and
matched-contrails frozen-aer, and stop_2020).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_gmst_covariance_analysis.py
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve, expm, solve_continuous_lyapunov
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aerosol_nz as rz
import run_sensitivities as rs
import run_review_analyses as rr

DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "gmst_covariance_outputs.json")


def cov_diagnostics(S):
    S = np.asarray(S, dtype=float)
    sd = np.sqrt(np.diag(S))
    corr = S / np.outer(sd, sd)
    invS = np.linalg.inv(S)
    one = np.ones(3)
    sig_lvl = float(1.0 / np.sqrt(one @ invS @ one))
    d21 = float(np.sqrt(S[0, 0] + S[1, 1] - 2.0 * S[0, 1]))
    d32 = float(np.sqrt(S[1, 1] + S[2, 2] - 2.0 * S[1, 2]))
    d31 = float(np.sqrt(S[0, 0] + S[2, 2] - 2.0 * S[0, 2]))
    return {
        "cov_K2": S.tolist(),
        "sd_K": sd.tolist(),
        "corr": corr.tolist(),
        "corr_pairs_12_13_23": [float(corr[0, 1]), float(corr[0, 2]), float(corr[1, 2])],
        "sigma_level_K": sig_lvl,
        "diff_sd_21_32_31_K": [d21, d32, d31],
        "eigenvalues_K2": np.linalg.eigvalsh(S).tolist(),
    }


def build_all_components(data_dir=DATA_DIR):
    """Build exact HadCRUT5.1.0.0 and 40-model CMIP6 EBM3 covariance components from raw CSVs."""
    # 1. HadCRUT5.1.0.0 (1850..2025)
    had_path = os.path.join(data_dir, "HadCRUT.5.1.0.0.analysis.ensemble_series.global.annual.csv")
    with open(had_path) as fp:
        hrows = list(csv.reader(fp))
    h_filt = [r for r in hrows[1:] if 1850 <= int(r[0]) <= 2025]
    yrs = np.array([int(r[0]) for r in h_filt], dtype=int)
    cov_sd = np.array([float(r[2]) for r in h_filt], dtype=float)
    ens = np.array([[float(x) for x in r[3:]] for r in h_filt], dtype=float)
    nT = len(yrs)
    assert nT == 176
    W = rz.get_gmst_window_operator(nT)

    # Raw period means (relative to 1961-1990) for provenance
    raw_periods = {}
    p_vecs = []
    for lbl, y0, y1 in [("1850-1900", 1850, 1900), ("1951-1980", 1951, 1980), ("1995-2014", 1995, 2014), ("2016-2025", 2016, 2025)]:
        m = (yrs >= y0) & (yrs <= y1)
        pm = ens[m].mean(axis=0)
        p_vecs.append(pm)
        raw_periods[lbl] = {
            "ens_mean_rel_61_90": float(pm.mean()),
            "ens_sd_K": float(pm.std(ddof=1)),
            "rms_annual_cov_sd_K": float(np.sqrt(np.mean(cov_sd[m] ** 2))),
            "mean_cov_sd_uncorr_K": float(np.sqrt(np.sum(cov_sd[m] ** 2)) / np.sum(m)),
            "mean_cov_sd_fullcorr_K": float(np.mean(cov_sd[m])),
        }

    S_meas_ens_176 = np.cov(ens, ddof=1)
    S_meas_tot_176 = S_meas_ens_176 + np.diag(cov_sd ** 2)
    S_obs_had_ens = W @ S_meas_ens_176 @ W.T
    S_obs_had = W @ S_meas_tot_176 @ W.T
    # Upper-bound check: fully correlated coverage error within each period
    c_p = [raw_periods[k]["mean_cov_sd_fullcorr_K"] for k in ["1850-1900", "1951-1980", "1995-2014", "2016-2025"]]
    S_obs_had_corr_cov = S_obs_had_ens + (c_p[0] ** 2) * np.ones((3, 3)) + np.diag([c_p[1] ** 2, c_p[2] ** 2, c_p[3] ** 2])

    sb_struct = float(np.sqrt(max(0.0, 0.070 ** 2 - float(S_obs_had[2, 2]))))
    S_obs_igcc = S_obs_had + (sb_struct ** 2) * np.ones((3, 3))

    # 2. 40 strictly clean CMIP6 Cummins/FaIR 3-layer stochastic EBM IV
    ebm_path = os.path.join(data_dir, "4xCO2_cummins_ebm3.csv")
    with open(ebm_path) as fp:
        crows = list(csv.DictReader(fp))
    lags = np.abs(np.arange(nT)[:, None] - np.arange(nT)[None, :])
    seen = set()
    S_avg_list, S_inst_list = [], []
    ann_sd_avg, ann_sd_inst = [], []
    models_used = []
    for r in crows:
        m = r["model"]
        if m in seen or r["conv"] != "TRUE":
            continue
        v = {k: float(r[k]) for k in ["gamma", "C1", "C2", "C3", "kappa1", "kappa2", "kappa3", "epsilon", "sigma_eta", "sigma_xi"]}
        if not (v["gamma"] > 0.5 and v["C1"] > 1.8 and v["C2"] > v["C1"] and v["C3"] > v["C2"]
                and v["kappa1"] > 0.3 and v["kappa2"] > 0 and v["kappa3"] > 0
                and 0.5 <= v["epsilon"] <= 2.5 and v["sigma_eta"] > 0 and v["sigma_xi"] > 0):
            continue
        seen.add(m)
        models_used.append(m)
        g, C1, C2, C3 = v["gamma"], v["C1"], v["C2"], v["C3"]
        k1, k2, k3, eps = v["kappa1"], v["kappa2"], v["kappa3"], v["epsilon"]
        A = np.array([
            [-g, 0.0, 0.0, 0.0],
            [1.0 / C1, -(k1 + k2) / C1, k2 / C1, 0.0],
            [0.0, k2 / C2, -(k2 + eps * k3) / C2, (eps * k3) / C2],
            [0.0, 0.0, k3 / C3, -k3 / C3],
        ])
        Q = np.diag([v["sigma_eta"] ** 2, (v["sigma_xi"] / C1) ** 2, 0.0, 0.0])
        P = solve_continuous_lyapunov(A, -Q)
        Ad1 = expm(A * 1.0)
        acov_inst = np.zeros(nT, dtype=float)
        Ak = np.eye(4)
        for L in range(nT):
            acov_inst[L] = (Ak @ P)[1, 1]
            Ak = Ak @ Ad1
        Ad5 = expm(A * 0.2)
        C_sub = np.zeros((nT + 1) * 5, dtype=float)
        Ak = np.eye(4)
        for kk in range(len(C_sub)):
            C_sub[kk] = (Ak @ P)[1, 1]
            Ak = Ak @ Ad5
        acov_avg = np.array([
            C_sub[np.abs(5 * L + np.arange(5)[:, None] - np.arange(5)[None, :])].mean()
            for L in range(nT)
        ])
        ann_sd_avg.append(float(np.sqrt(acov_avg[0])))
        ann_sd_inst.append(float(np.sqrt(acov_inst[0])))
        S_avg_list.append(W @ acov_avg[lags] @ W.T)
        S_inst_list.append(W @ acov_inst[lags] @ W.T)

    return {
        "nT": nT,
        "W": W,
        "lags": lags,
        "had_mean_176": ens.mean(axis=1),
        "S_meas_tot_176": S_meas_tot_176,
        "had_raw_periods": raw_periods,
        "S_obs_had_ens": S_obs_had_ens,
        "S_obs_had": S_obs_had,
        "S_obs_had_corr_cov": S_obs_had_corr_cov,
        "sb_struct_igcc_K": sb_struct,
        "S_obs_igcc": S_obs_igcc,
        "cmip6_models_count": len(models_used),
        "cmip6_ann_sd_avg_med_mean_p16_p84": [
            float(np.median(ann_sd_avg)), float(np.mean(ann_sd_avg)),
            float(np.percentile(ann_sd_avg, 16)), float(np.percentile(ann_sd_avg, 84)),
        ],
        "cmip6_ann_sd_inst_med_mean": [float(np.median(ann_sd_inst)), float(np.mean(ann_sd_inst))],
        "S_iv_cmip_mean": np.mean(S_avg_list, axis=0),
        "S_iv_cmip_med": np.median(S_avg_list, axis=0),
        "S_iv_cmip_inst_mean": np.mean(S_inst_list, axis=0),
    }


def fit_ar1_mle(resid_vec, S_meas, sl=slice(None)):
    rv = resid_vec[sl]
    Sm = S_meas[sl, sl]
    n = len(rv)
    lg = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    o1 = np.ones(n)

    def nll(p):
        sig = np.exp(p[0])
        phi = 1.0 / (1.0 + np.exp(-p[1]))
        if phi > 0.995:
            return 1e12
        S = Sm + (sig ** 2) * (phi ** lg)
        try:
            c, low = cho_factor(S)
        except np.linalg.LinAlgError:
            return 1e12
        Sr = cho_solve((c, low), rv)
        S1 = cho_solve((c, low), o1)
        mu = np.dot(o1, Sr) / np.dot(o1, S1)
        rc = rv - mu
        return 0.5 * (2.0 * np.sum(np.log(np.diag(c))) + np.dot(rc, cho_solve((c, low), rc)))

    o = minimize(nll, [np.log(0.11), 0.3], method="Nelder-Mead", options={"maxiter": 4000})
    return {
        "sigma_K": float(np.exp(o.x[0])),
        "phi": float(1.0 / (1.0 + np.exp(-o.x[1]))),
        "nll": float(o.fun),
    }


def fit_mar2_mle(resid_vec, S_meas, sl=slice(None)):
    """Exact Ribes, Qasmi & Gillett (2021) Eq. 4 profiled-mean Gaussian MLE for MAR(2) IV."""
    rv = resid_vec[sl]
    Sm = S_meas[sl, sl]
    n = len(rv)
    lg = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    o1 = np.ones(n)

    def nll(p):
        sf, ss = np.exp(p[0]), np.exp(p[2])
        af = 1.0 / (1.0 + np.exp(-p[1]))
        as_ = 1.0 / (1.0 + np.exp(-p[3]))
        if af > as_ or as_ > 0.995:
            return 1e12
        S = Sm + (sf ** 2) * (af ** lg) + (ss ** 2) * (as_ ** lg)
        try:
            c, low = cho_factor(S)
        except np.linalg.LinAlgError:
            return 1e12
        Sr = cho_solve((c, low), rv)
        S1 = cho_solve((c, low), o1)
        mu = np.dot(o1, Sr) / np.dot(o1, S1)
        rc = rv - mu
        return 0.5 * (2.0 * np.sum(np.log(np.diag(c))) + np.dot(rc, cho_solve((c, low), rc)))

    best = None
    for init in [
        [np.log(0.09), -0.3, np.log(0.07), 2.2],
        [np.log(0.08), 0.1, np.log(0.06), 1.8],
        [np.log(0.10), -0.5, np.log(0.06), 2.5],
    ]:
        o = minimize(nll, init, method="Nelder-Mead", options={"maxiter": 6000})
        if best is None or o.fun < best.fun:
            best = o
    p = best.x
    sf, ss = float(np.exp(p[0])), float(np.exp(p[2]))
    af, as_ = float(1.0 / (1.0 + np.exp(-p[1]))), float(1.0 / (1.0 + np.exp(-p[3])))
    return {
        "sigma_fast_K": sf,
        "alpha_fast": af,
        "tau_fast_yr": float(-1.0 / np.log(max(af, 1e-12))),
        "sigma_slow_K": ss,
        "alpha_slow": as_,
        "tau_slow_yr": float(-1.0 / np.log(as_)),
        "total_ann_sd_K": float(np.hypot(sf, ss)),
        "nll": float(best.fun),
    }


def main():
    t0 = time.time()
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    cmip_fits = inp["cmip6_2layer_fits"]
    N = 200_000
    years, base_em = rz.build_emissions_arrays(inp, end_yr=2120)
    prior = rz.sample_prior(N, cmip_fits, seed=20261225)
    eb = inp["erf_best"]
    sol_25, vol_25 = float(eb["solar"][-1]), float(eb["volcanic"][-1])

    print("=== 1. BUILDING DOCUMENTED COVARIANCE COMPONENTS FROM RAW DATA ===")
    comp = build_all_components(DATA_DIR)
    W, lags = comp["W"], comp["lags"]
    S_obs_had = comp["S_obs_had"]
    S_obs_igcc = comp["S_obs_igcc"]
    S_iv_cmip_mean = comp["S_iv_cmip_mean"]
    S_iv_cmip_med = comp["S_iv_cmip_med"]

    print(f"  HadCRUT5.1 obs SD: {np.round(np.sqrt(np.diag(S_obs_had)), 4)}, corr={np.round(cov_diagnostics(S_obs_had)['corr_pairs_12_13_23'], 4)}")
    print(f"  IGCC Table 5 obs SD: {np.round(np.sqrt(np.diag(S_obs_igcc)), 4)} (sb_struct={comp['sb_struct_igcc_K']:.4f} K)")
    print(f"  CMIP6 EBM3 ({comp['cmip6_models_count']} models) IV mean SD: {np.round(np.sqrt(np.diag(S_iv_cmip_mean)), 4)}, "
          f"med SD: {np.round(np.sqrt(np.diag(S_iv_cmip_med)), 4)}")

    print("\n=== 2. SIMULATING KEY PATHWAYS AT N=200,000, dt=0.5 yr ===")
    em_p0, hal_p0, lu_p0, con_p0 = rz.make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2, save_hist=True)
    hc = res_p0["hist_cache"]
    T_hist_176 = res_p0["T_hist"][:, (1850 - 1750):276].copy()
    del res_p0["T_hist"]

    # Fit Ribes et al. (2021) MAR(2) and AR(1) MLE on 1850-2025 IGCC-minus-forced residuals (fixed-point iterated)
    T_obs_176 = np.array(inp["gmst_K"], dtype=float)
    T_obs_reb = T_obs_176 - T_obs_176[:51].mean()
    T_had_reb = comp["had_mean_176"] - comp["had_mean_176"][:51].mean()

    w_it, _ = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full", gmst_cov_mode="Had5_CMIP6_EBM3")
    mar2_iters = []
    for it in range(3):
        T_mod_176 = np.sum(w_it[:, None] * T_hist_176, axis=0)
        resid_176 = T_obs_reb - T_mod_176
        fit_m = fit_mar2_mle(resid_176, comp["S_meas_tot_176"])
        mar2_iters.append(fit_m)
        S_iv_m = W @ ((fit_m["sigma_fast_K"] ** 2) * (fit_m["alpha_fast"] ** lags)
                      + (fit_m["sigma_slow_K"] ** 2) * (fit_m["alpha_slow"] ** lags)) @ W.T
        w_it, _ = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full", gmst_cov=S_obs_had + S_iv_m)
    mar2_fp = mar2_iters[-1]
    T_mod_fp = np.sum(w_it[:, None] * T_hist_176, axis=0)
    ar1_fp = fit_ar1_mle(T_obs_reb - T_mod_fp, comp["S_meas_tot_176"])
    mar2_1900 = fit_mar2_mle(T_obs_reb - T_mod_fp, comp["S_meas_tot_176"], sl=slice(50, None))
    mar2_had = fit_mar2_mle(T_had_reb - T_mod_fp, comp["S_meas_tot_176"])
    del T_hist_176

    print(f"  MAR(2) MLE fixed-point: sf={mar2_fp['sigma_fast_K']:.4f} (af={mar2_fp['alpha_fast']:.4f}), "
          f"ss={mar2_fp['sigma_slow_K']:.4f} (as={mar2_fp['alpha_slow']:.4f}), tot={mar2_fp['total_ann_sd_K']:.4f} K")
    print(f"  AR(1)  MLE fixed-point: sig={ar1_fp['sigma_K']:.4f}, phi={ar1_fp['phi']:.4f}")

    S_iv_mar2 = W @ ((mar2_fp["sigma_fast_K"] ** 2) * (mar2_fp["alpha_fast"] ** lags)
                     + (mar2_fp["sigma_slow_K"] ** 2) * (mar2_fp["alpha_slow"] ** lags)) @ W.T
    S_iv_ar1_mle = W @ ((ar1_fp["sigma_K"] ** 2) * (ar1_fp["phi"] ** lags)) @ W.T
    S_iv_ar1_std = W @ ((0.10 ** 2) * (0.60 ** lags)) @ W.T

    # Simulate coupled pathways needed for covariance sweep
    res_p0_hold = rs.run_post2025_coupled(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, hc, sol_fut=sol_25, vol_fut=vol_25)
    res_p0_anth = rr.simulate_stop_at_year(years, base_em, inp, prior, stop_yr=2025, anthro_only=True)
    res_stop2020 = rr.simulate_stop_at_year(years, base_em, inp, prior, stop_yr=2020, anthro_only=False)

    em_p3, hal_p3, lu_p3, con_p3 = rz.make_pathway_emissions(years, base_em, inp, "P3_nz_co2_zero_all_aer")
    res_p3_drop = rz.simulate_ensemble(years, em_p3, hal_p3, lu_p3, con_p3, inp, prior, substeps=2, hist_cache=hc)
    res_p3_hold = rs.run_post2025_coupled(years, em_p3, hal_p3, lu_p3, con_p3, inp, prior, hc, sol_fut=sol_25, vol_fut=vol_25)

    em_7b, hal_7b, lu_7b, con_7b = rz.make_pathway_emissions(years, base_em, inp, "P7b_nzco2_slow_aer30_fast_ch410")
    res_7b_drop = rz.simulate_ensemble(years, em_7b, hal_7b, lu_7b, con_7b, inp, prior, substeps=2, hist_cache=hc)
    res_7b_hold = rs.run_post2025_coupled(years, em_7b, hal_7b, lu_7b, con_7b, inp, prior, hc, sol_fut=sol_25, vol_fut=vol_25)

    em_p8, hal_p8, lu_p8, con_p8 = rz.make_pathway_emissions(years, base_em, inp, "P8_ssp1vl")
    res_p8 = rz.simulate_ensemble(years, em_p8, hal_p8, lu_p8, con_p8, inp, prior, substeps=2, hist_cache=hc)
    em_p8f, hal_p8f, lu_p8f, _ = rz.make_pathway_emissions(years, base_em, inp, "P8_ssp1vl_frozen_aer")
    res_p8f = rs.run_post2025_coupled(years, em_p8f, hal_p8f, lu_p8f, con_p8, inp, prior, hc, sol_fut=0.01, vol_fut=0.0)
    i46 = 2046 - 2026

    # Build full 17-specification covariance dictionary
    sig_orig = np.array([0.080, 0.065, 0.070])
    S_diag_orig = np.diag(sig_orig ** 2)
    cov_specs = [
        ("Had5_CMIP6_EBM3", "Primary documented: HadCRUT5.1.0.0 (200-mem+cov) + 40-model CMIP6 EBM3 mean IV", S_obs_had + S_iv_cmip_mean),
        ("Had5_CMIP6_EBM3_med", "Documented: HadCRUT5.1.0.0 + 40-model CMIP6 EBM3 median IV", S_obs_had + S_iv_cmip_med),
        ("IGCC_CMIP6_EBM3", "Documented: IGCC Table 5 multi-dataset obs + 40-model CMIP6 EBM3 mean IV", S_obs_igcc + S_iv_cmip_mean),
        ("Had5_MAR2_MLE", "Documented: HadCRUT5.1.0.0 + fixed-point Ribes (2021) MAR(2) MLE IV", S_obs_had + S_iv_mar2),
        ("IGCC_MAR2_MLE", "Documented: IGCC Table 5 multi-dataset obs + Ribes MAR(2) MLE IV", S_obs_igcc + S_iv_mar2),
        ("Had5_AR1_MLE", "Documented (weak-decadal-IV): HadCRUT5.1.0.0 + AR(1) MLE IV", S_obs_had + S_iv_ar1_mle),
        ("IGCC_AR1_MLE", "Documented (weak-decadal-IV): IGCC Table 5 obs + AR(1) MLE IV", S_obs_igcc + S_iv_ar1_mle),
        ("Had5_AR1_std", "Documented (canonical AR1): HadCRUT5.1.0.0 + AR(1) (0.10 K, phi=0.60)", S_obs_had + S_iv_ar1_std),
        ("diag_orig", "Previous assumption: independent diag([0.080, 0.065, 0.070]^2)", S_diag_orig),
    ]
    for rho in [0.3, 0.5, 0.6, 0.7, 0.8]:
        C_eq = np.full((3, 3), rho)
        np.fill_diagonal(C_eq, 1.0)
        cov_specs.append((
            f"fixed_marg_rho{int(round(rho*10)):02d}",
            f"Diagnostic: fixed orig marginals [0.080,0.065,0.070], equicorrelation rho={rho:.1f}",
            np.outer(sig_orig, sig_orig) * C_eq,
        ))
    for sb in [0.04, 0.05, 0.07]:
        cov_specs.append((
            f"diag_plus_sb{int(round(sb*100)):03d}",
            f"Diagnostic: orig diagonal + shared baseline sb={sb:.2f} K on top",
            S_diag_orig + (sb ** 2) * np.ones((3, 3)),
        ))

    print("\n=== 3. EVALUATING ALL 17 COVARIANCE SPECIFICATIONS (N=200,000) ===")
    dTpk_p0_drop = np.max(res_p0["dT_fut"][:, :50], axis=1)
    R_obs = np.column_stack([res_p0["T_1951_1980"] - 0.258, res_p0["T_1995_2014"] - 0.838, res_p0["T_2016_2025"] - 1.256])

    spec_results = {}
    for key, desc, S in cov_specs:
        w1, ess1 = rz.compute_weights(res_p0, prior, mode="C1_GMST_OHC_only", gmst_cov=S)
        w2, ess2 = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full", gmst_cov=S)
        w4, ess4 = rz.compute_weights(res_p0, prior, mode="C4_narrow50_aer", gmst_cov=S)
        wp, essp = rz.compute_weights(res_p0, prior, mode="PIN_-0.96", gmst_cov=S)

        sd_c2 = rz.w_mean_sd(dTpk_p0_drop, w2)[1]
        sd_c4 = rz.w_mean_sd(dTpk_p0_drop, w4)[1]
        sd_pin = rz.w_mean_sd(dTpk_p0_drop, wp)[1]

        p0_d = rr.summarize_thresholds_extended(res_p0["T_2025"], res_p0["T_fut_rel"], w2, start_yr=2025)
        p0_h = rr.summarize_thresholds_extended(res_p0_hold["T_2025"], res_p0_hold["T_fut_rel"], w2, start_yr=2025)
        p0_a = rr.summarize_thresholds_extended(res_p0_anth["T_base"], res_p0_anth["T_fut_rel"], w2, start_yr=2025)
        p3_d = rr.summarize_thresholds_extended(res_p3_drop["T_2025"], res_p3_drop["T_fut_rel"], w2, start_yr=2025)
        p3_h = rr.summarize_thresholds_extended(res_p3_hold["T_2025"], res_p3_hold["T_fut_rel"], w2, start_yr=2025)
        p7b_d = rr.summarize_thresholds_extended(res_7b_drop["T_2025"], res_7b_drop["T_fut_rel"], w2, start_yr=2025)
        p7b_h = rr.summarize_thresholds_extended(res_7b_hold["T_2025"], res_7b_hold["T_fut_rel"], w2, start_yr=2025)
        p8_s = rr.summarize_thresholds_extended(res_p8["T_fut_rel"][:, i46], res_p8["T_fut_rel"][:, i46 + 1:], w2, start_yr=2046)
        p8_cleanup = rz.w_quantiles(res_p8["T_fut_rel"][:, i46] - res_p8f["T_fut_rel"][:, i46], w2)
        s20 = rr.summarize_thresholds_extended(res_stop2020["T_base"], res_stop2020["T_fut_rel"], w2, start_yr=2020)

        entry = {
            "description": desc,
            "matrix": cov_diagnostics(S),
            "C1_ESS": ess1,
            "C1_ERF_aer": rz.w_quantiles(res_p0["aer_2025"], w1),
            "C2_ESS": ess2,
            "C2_ERF_aer": rz.w_quantiles(res_p0["aer_2025"], w2),
            "C2_ERF_ari": rz.w_quantiles(prior["erf_ari_25"], w2),
            "C2_ERF_aci": rz.w_quantiles(prior["erf_aci_25"], w2),
            "C2_ECS": rz.w_quantiles(prior["ECS"], w2),
            "C2_TCR": rz.w_quantiles(prior["TCR"], w2),
            "C2_T_2025": rz.w_quantiles(res_p0["T_2025"], w2),
            "C2_OHC_1971_2024_ZJ": rz.w_quantiles(res_p0["OHC_1971_2024_ZJ"], w2),
            "C2_mean_gmst_residuals_K": [float(np.sum(w2 * R_obs[:, j])) for j in range(3)],
            "C2_var_removed_C4_narrow50": float(1.0 - (sd_c4 / sd_c2) ** 2),
            "C2_var_removed_PIN_m0p96": float(1.0 - (sd_pin / sd_c2) ** 2),
            "P0_drop": p0_d,
            "P0_hold": p0_h,
            "P0_anthro_only": p0_a,
            "P3_drop": p3_d,
            "P3_hold": p3_h,
            "P7b_drop": p7b_d,
            "P7b_hold": p7b_h,
            "P8_ssp1vl": p8_s,
            "P8_preNZ_cleanup_matched_con_2046": p8_cleanup,
            "stop_2020_igcc_nat": s20,
        }
        spec_results[key] = entry
        m = entry["matrix"]
        print(f"  {key:20s} | ESS={ess2:4.0f} slvl={m['sigma_level_K']:.3f} d32={m['diff_sd_21_32_31_K'][1]:.3f} | "
              f"alr15={100*p0_d['P_already_gt1p5']:4.1f}% | "
              f"D:pk={100*p0_d['gt1p5']['pk50']['P_total']:4.1f}(n{100*p0_d['gt1p5']['pk50']['P_newly_crossing']:4.1f}) "
              f"m20={100*p0_d['gt1p5']['m20']['P_total']:4.1f}(n{100*p0_d['gt1p5']['m20']['P_newly_crossing']:4.1f}) | "
              f"H:pk={100*p0_h['gt1p5']['pk50']['P_total']:4.1f} m20={100*p0_h['gt1p5']['m20']['P_total']:4.1f}(n{100*p0_h['gt1p5']['m20']['P_newly_crossing']:4.1f}) | "
              f"aer={entry['C2_ERF_aer']['p50']:+.3f} dTpk={p0_d['dT_pk50']['p50']:+.3f}/{p0_h['dT_pk50']['p50']:+.3f} "
              f"P0>2={100*p0_d['gt2p0']['pk50']['P_total']:.2f}/{100*p0_h['gt2p0']['pk50']['P_total']:.2f}%")

    # Verify machine-zero identity between run_aerosol_nz.load_documented_gmst_covariance and build_all_components
    S_chk = rz.load_documented_gmst_covariance("Had5_CMIP6_EBM3")
    max_cov_diff = float(np.max(np.abs(S_chk - (S_obs_had + S_iv_cmip_mean))))
    assert max_cov_diff < 1e-15, f"Covariance mismatch: {max_cov_diff}"

    payload = {
        "runtime_sec": float(time.time() - t0),
        "N": N,
        "dt_yr": 0.5,
        "primary_mode": "Had5_CMIP6_EBM3",
        "max_abs_diff_vs_run_aerosol_nz_cov": max_cov_diff,
        "components": {
            "hadcrut5_1_raw_periods": comp["had_raw_periods"],
            "S_obs_had_ens_only": cov_diagnostics(comp["S_obs_had_ens"]),
            "S_obs_had_uncorr_cov": cov_diagnostics(S_obs_had),
            "S_obs_had_fullcorr_cov": cov_diagnostics(comp["S_obs_had_corr_cov"]),
            "sb_struct_igcc_K": comp["sb_struct_igcc_K"],
            "S_obs_igcc_table5": cov_diagnostics(S_obs_igcc),
            "cmip6_ebm3_n_models": comp["cmip6_models_count"],
            "cmip6_ebm3_ann_sd_avg_med_mean_p16_p84": comp["cmip6_ann_sd_avg_med_mean_p16_p84"],
            "cmip6_ebm3_ann_sd_inst_med_mean": comp["cmip6_ann_sd_inst_med_mean"],
            "S_iv_cmip6_ebm3_mean": cov_diagnostics(S_iv_cmip_mean),
            "S_iv_cmip6_ebm3_med": cov_diagnostics(S_iv_cmip_med),
            "S_iv_cmip6_ebm3_inst_mean": cov_diagnostics(comp["S_iv_cmip_inst_mean"]),
            "mar2_mle_iterations": mar2_iters,
            "mar2_mle_fixed_point": mar2_fp,
            "mar2_mle_1900_2025": mar2_1900,
            "mar2_mle_hadcrut5_target": mar2_had,
            "ar1_mle_fixed_point": ar1_fp,
            "S_iv_mar2_mle": cov_diagnostics(S_iv_mar2),
            "S_iv_ar1_mle": cov_diagnostics(S_iv_ar1_mle),
            "S_iv_ar1_std": cov_diagnostics(S_iv_ar1_std),
        },
        "covariance_specifications": spec_results,
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(payload, fp, indent=2)
    print(f"\nSaved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
