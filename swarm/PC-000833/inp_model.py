#!/usr/bin/env python3
"""
PC-000833: Three-component, censored-likelihood spectral INP model and empirical
baseline benchmarks for polar mixed-phase clouds and marine cold-air outbreaks.

Inputs (local, offline-reproducible):
  data/inp_observations_1K.csv     (344 filters, 7309 sample x 1K bins; Wex 2019,
                                    Hartmann 2019 PAMARCMiP, Hartmann 2020 PS106,
                                    Eckermann 2025 Neumayer III INDA+LINA & PES)
  data/neumayer_heated_pairs.csv   (28 filters, 126 matched unheated/heated T-bins)
  data/ps106_berner_stages.csv     (75 rows, 15x5 Berner impactor stages, PANGAEA.932569)
  data/ps106_filter_times.csv      (181 PS106 filter sampling windows, PANGAEA.919194)
  data/neumayer_2017_las_daily.csv (297 paired 2017 LAS PSD + airchem days, PANGAEA.899430/893176)
  data/neumayer_matched_aerosol.csv (38 Neumayer III filter-matched 2019-2021 ion/neph rows)
  data/arctic_coastal_freud_stations.csv (20 station x season Freud 2017 20-500 nm PSD summaries)
  data/arctic_coastal_freud_matched.csv (103 Wex 2019 filters matched to Freud 2017 hourly PSDs)
  data/arctic_coastal_sodium_stations.csv (25 station x season EBAS/NOAA PMEL bulk/PM10 Na+ summaries)
  data/arctic_coastal_sodium_matched.csv (103 Wex 2019 filters matched to EBAS/NOAA PMEL Na+)
  data/arctic_coastal_neph_stations.csv  (15 station x season EBAS dry TSI 3563 PM10/PM1 scattering)
  data/arctic_coastal_neph_matched.csv   (103 Wex 2019 filters matched to EBAS dry PM10/PM1 scattering)
  data/zeppelin_2024_aps_daily.csv  (244 daily 2024 Zeppelin dry APS 0.5-10 um coarse PSD + Na+ rows)
  data/gruvebadet_impactor_stages.csv (414 rows = 69 6-stage sea-level Gruvebadet Na+/Cl- samples, PANGAEA.928104-928106)
  data/villum_sze2023_1K.csv        (181 unseen-years 2018-2020 Villum filters, 2725 1K bins, PANGAEA.953838)
  data/villum_sze2023_na_matched.csv (181 Sze 2023 Villum filters matched to EBAS DK0010G weekly Na+)

Outputs:
  data/model_results.json          (all tables, CV scores, baselines, profile NLLs, convergence)
  data/fitted_inp_params.json      (conditional fixed-SSA and free-fit parameters)
  data/spectral_predictions.csv    (T = -35 to 0 C conditional & free-fit scenario predictions)
"""
import json
import os
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import log_ndtr, spherical_jn, spherical_yn
from scipy.stats import pearsonr, spearmanr, wilcoxon

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

# ---------------------------------------------------------------------------
# Published immersion-freezing active site densities n_s(T) in m^-2
# All verified directly from opened full-text papers / dimensional check.
# ---------------------------------------------------------------------------
def ns_atkinson2013_kf(T_C):
    """Atkinson et al. (2013) K-feldspar, m^-2. Formula: 1e4 * exp(-1.038*T_K + 275.26)."""
    T_K = np.asarray(T_C, dtype=float) + 273.15
    arg = np.clip(-1.038 * T_K + 275.26, -50.0, 50.0)
    return 1e4 * np.exp(arg)


def ns_ullrich2017_dust(T_C):
    """Ullrich et al. (2017) bulk desert dust, m^-2. Formula: exp(150.577 - 0.517*T_K)."""
    T_K = np.asarray(T_C, dtype=float) + 273.15
    arg = np.clip(150.577 - 0.517 * T_K, -50.0, 50.0)
    return np.exp(arg)


def ns_herbert2025_dust_opt(T_C):
    """Herbert et al. (2025, ACP 25:291, Sect. 5.4) optimized hypothetical
    parameterization of total dust INP activity for -10 to -30 C:
    n_s(T) = exp(-0.4*T_K + 110.777) in cm^-2 (log10 slope -0.174 K^-1),
    converted to m^-2 via 1e4. Note: Herbert et al. (2025) introduces this as
    a replacement for K-feldspar for total dust INP activity and explicitly
    leaves open whether the shallow slope comes from organic material or
    another INP species; it is NOT added to K-feldspar or counted as organic."""
    T_K = np.asarray(T_C, dtype=float) + 273.15
    arg = np.clip(-0.4 * T_K + 110.777, -50.0, 50.0)
    return 1e4 * np.exp(arg)


def ns_mccluskey2018_ssa(T_C):
    """McCluskey et al. (2018a/b) sea spray aerosol, m^-2.
    Formula: exp(-0.545*T_C + 1.0125)."""
    T_C = np.asarray(T_C, dtype=float)
    arg = np.clip(-0.545 * T_C + 1.0125, -50.0, 50.0)
    return np.exp(arg)


def wilson2015_pmoa_per_g(T_C):
    """Wilson et al. (2015) / Herbert (2025 Eq.3) / Chatziparaschos (2025 Eq.3):
    N_INP,PMOA [m^-3] = PMOC [g m^-3] * exp(11.2186 - 0.44593 * T_C)."""
    T_C = np.asarray(T_C, dtype=float)
    arg = np.clip(11.2186 - 0.44593 * T_C, -50.0, 50.0)
    return np.exp(arg)


def phi_bio_sigmoid(T_C, T_mid=-12.0, steep=0.65):
    """Normalized warm-T proteinaceous/biological INP pool activation curve [0,1].
    Represents a finite pool of heat-labile biological macromolecules activating
    between ~-18 C and -6 C (saturates at colder T rather than diverging)."""
    T_C = np.asarray(T_C, dtype=float)
    arg = np.clip(steep * (T_C - T_mid), -40.0, 40.0)
    return 1.0 / (1.0 + np.exp(arg))


# Unit conversion: surface area loading S [um^2 cm^-3] -> [m^2 L^-1]
# 1 um^2 = 1e-12 m^2; 1 cm^-3 = 1e3 L^-1 => 1 um^2 cm^-3 = 1e-9 m^2 L^-1.
UM2CM3_TO_M2L = 1e-9


def lognormal_surface_area_um2_cm3(N_cm3, Dg_um, sigma_g):
    """Analytical surface area of a lognormal mode: S = N * pi * Dg^2 * exp(2 * (ln sigma_g)^2)."""
    return N_cm3 * np.pi * (Dg_um ** 2) * np.exp(2.0 * (np.log(sigma_g) ** 2))


# Exact singular Poisson saturation: for unit surface area loading S=1 um^2/cm^3
# distributed over particles of representative diameter d_p [m], the number
# concentration is N_p = (1e-9 m^2/L) / (pi * d_p^2), so active INP = N_p*(1 - exp(-n_s*pi*d_p^2)).
# Reduces identically to n_s * 1e-9 when n_s*pi*d_p^2 << 1 and prevents unphysical
# divergence of steep parameterizations (e.g., Atkinson 2013 KF) below -28 C.
D_DUST_EFF_M = 1.0e-6   # representative Arctic/polar dust diameter (1.0 um)
D_SSA_EFF_M = 0.5e-6    # representative coarse sea-spray diameter (0.5 um, PSD_ZSM Mode 3)
F_KF_DEFAULT = 0.05     # K-feldspar mineral fraction (Herbert et al. 2025)


def _sat_basis(ns_m2, d_m):
    S_p = np.pi * d_m * d_m
    x = np.asarray(ns_m2, dtype=float) * S_p
    return (UM2CM3_TO_M2L / S_p) * (-np.expm1(-np.minimum(x, 700.0)))


def dust_basis_L(T_C, dust_kind="U17", d_dust_m=D_DUST_EFF_M, f_kf=F_KF_DEFAULT):
    """Unit-loading (1 um^2 cm^-3) dust INP concentration [L^-1] for a single
    dust parameterization (never adding two total-dust parameterizations together)."""
    if dust_kind == "KF":
        return f_kf * _sat_basis(ns_atkinson2013_kf(T_C), d_dust_m)
    elif dust_kind == "U17":
        return _sat_basis(ns_ullrich2017_dust(T_C), d_dust_m)
    elif dust_kind == "H25opt":
        return _sat_basis(ns_herbert2025_dust_opt(T_C), d_dust_m)
    else:
        raise ValueError(f"Unknown dust_kind: {dust_kind}")


def predict_3comp_L(T_C, S_dust, S_ssa, A_bio, dust_kind="U17",
                    d_dust_m=D_DUST_EFF_M, f_kf=F_KF_DEFAULT,
                    T_mid=-12.0, steep=0.65):
    """Predict N_INP [L^-1] for the clean 3-component model (Dust + SSA + BIO)."""
    T_C = np.asarray(T_C, dtype=float)
    n_dust = S_dust * dust_basis_L(T_C, dust_kind=dust_kind, d_dust_m=d_dust_m, f_kf=f_kf)
    n_ssa = S_ssa * _sat_basis(ns_mccluskey2018_ssa(T_C), D_SSA_EFF_M)
    n_bio = A_bio * phi_bio_sigmoid(T_C, T_mid=T_mid, steep=steep)
    return {
        "dust": n_dust,
        "ssa": n_ssa,
        "bio": n_bio,
        "total": n_dust + n_ssa + n_bio,
    }


def predict_single_mode_L(T_C, model_name, scale_param):
    """Single-species baseline models for ablation comparison."""
    T_C = np.asarray(T_C, dtype=float)
    if model_name == "KF_Atkinson2013":
        return scale_param * dust_basis_L(T_C, dust_kind="KF")
    elif model_name == "Dust_Ullrich2017":
        return scale_param * dust_basis_L(T_C, dust_kind="U17")
    elif model_name == "Dust_Herbert2025_opt":
        return scale_param * dust_basis_L(T_C, dust_kind="H25opt")
    elif model_name == "SSA_McCluskey2018":
        return scale_param * _sat_basis(ns_mccluskey2018_ssa(T_C), D_SSA_EFF_M)
    else:
        raise ValueError(model_name)


# ---------------------------------------------------------------------------
# Tobit censored log10-normal likelihood
# ---------------------------------------------------------------------------
def tobit_nll(mu_log10, sigma, y_log10, lod_log10, cens_code, right_log10=None):
    """Negative log-likelihood for censored log10(N_INP) observations.
    cens_code: 0 = uncensored ('ok'), 1 = left-censored ('left'), 2 = right-censored ('right')."""
    sigma = max(float(sigma), 0.05)
    nll = 0.0
    m0 = cens_code == 0
    if m0.any():
        z = (y_log10[m0] - mu_log10[m0]) / sigma
        nll += np.sum(0.5 * z * z + np.log(sigma) + 0.5 * np.log(2.0 * np.pi))
    m1 = cens_code == 1
    if m1.any():
        z = (lod_log10[m1] - mu_log10[m1]) / sigma
        nll -= np.sum(log_ndtr(z))
    m2 = cens_code == 2
    if m2.any():
        z = (right_log10[m2] - mu_log10[m2]) / sigma
        nll -= np.sum(log_ndtr(-z))
    return float(nll)


def encode_obs(df):
    """Prepare arrays for fast likelihood evaluation."""
    T = df["T_bin"].values.astype(float)
    cens_str = df["cens"].values
    cens = np.where(cens_str == "ok", 0, np.where(cens_str == "left", 1, 2))
    y_raw = df["N_INP_L"].values.astype(float)
    lod_raw = df["LOD_L"].values.astype(float)
    fallback_lod = df.groupby("station")["LOD_L"].transform("median").values
    lod_raw = np.where(np.isfinite(lod_raw) & (lod_raw > 0), lod_raw, fallback_lod)
    lod_raw = np.where(np.isfinite(lod_raw) & (lod_raw > 0), lod_raw, 1e-4)
    y_log10 = np.where(cens == 0, np.log10(np.maximum(y_raw, 1e-12)), 0.0)
    lod_log10 = np.log10(np.maximum(lod_raw, 1e-12))
    right_log10 = lod_log10 + np.log10(400.0)
    return T, y_log10, lod_log10, right_log10, cens


# ---------------------------------------------------------------------------
# Empirical censored polynomial-in-T baselines (Tobit_linear_T, quad, cubic)
# ---------------------------------------------------------------------------
def fit_poly_tobit(df_sub, deg, positive_only=False):
    """Fit a censored log10(N_INP) = sum_{k=0}^{deg} c_k * ((T+18)/10)^k model."""
    if positive_only:
        df_sub = df_sub[df_sub["cens"] == "ok"]
    T, y, lod, rlim, cens = encode_obs(df_sub)
    if len(T) < deg + 3:
        return None
    t_sc = (T + 18.0) / 10.0

    def obj(th):
        mu = np.zeros_like(t_sc)
        for k in range(deg + 1):
            mu = mu + th[k] * (t_sc ** k)
        return tobit_nll(mu, th[-1], y, lod, cens, rlim)

    bounds = [(-15.0, 10.0)] * (deg + 1) + [(0.15, 2.0)]
    inits = [
        [-2.0, -2.0] + [0.0] * (deg - 1) + [0.65],
        [-4.0, -1.5] + [0.0] * (deg - 1) + [0.85],
    ]
    best = None
    for x0 in inits:
        res = minimize(obj, x0, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-11, "maxiter": 400})
        if best is None or res.fun < best.fun:
            best = res
    return {
        "mode": f"Tobit_poly_deg{deg}",
        "deg": deg,
        "theta": best.x.tolist(),
        "nll": float(best.fun),
        "n": int(len(T)),
        "n_pos": int((cens == 0).sum()),
        "success": bool(best.success),
    }


def pred_poly_tobit(fit, T):
    T = np.asarray(T, dtype=float)
    t_sc = (T + 18.0) / 10.0
    th = fit["theta"]
    deg = fit["deg"]
    mu = np.zeros_like(t_sc)
    for k in range(deg + 1):
        mu = mu + th[k] * (t_sc ** k)
    return 10.0 ** np.clip(mu, -18.0, 10.0)


# ---------------------------------------------------------------------------
# Physical species-resolved Tobit MLE (1-, 2-, and 3-component models)
# ---------------------------------------------------------------------------
def fit_species_tobit(df_sub, mode="3comp_U17", T_mid=-12.0, steep=0.65,
                      fixed_ssa=None, prior_ssa=None, prior_ssa_sd_dex=0.5,
                      ridge=1e-4, positive_only=False, x0_init=None,
                      d_dust_m=D_DUST_EFF_M, multi_start=True):
    """Fit single-, two-, or three-component physical INP models via Tobit MLE."""
    if positive_only:
        df_sub = df_sub[df_sub["cens"] == "ok"]
    T, y, lod, rlim, cens = encode_obs(df_sub)
    if len(T) < 5:
        return None

    b_kf = dust_basis_L(T, dust_kind="KF", d_dust_m=d_dust_m)
    b_u17 = dust_basis_L(T, dust_kind="U17", d_dust_m=d_dust_m)
    b_h25 = dust_basis_L(T, dust_kind="H25opt", d_dust_m=d_dust_m)
    b_ssa = _sat_basis(ns_mccluskey2018_ssa(T), D_SSA_EFF_M)
    b_bio = phi_bio_sigmoid(T, T_mid=T_mid, steep=steep)

    if mode in ("KF_Atkinson2013", "Dust_Ullrich2017", "Dust_Herbert2025_opt", "SSA_McCluskey2018"):
        b_single = {
            "KF_Atkinson2013": b_kf,
            "Dust_Ullrich2017": b_u17,
            "Dust_Herbert2025_opt": b_h25,
            "SSA_McCluskey2018": b_ssa,
        }[mode]
        bounds = [(-8.0, 5.0), (0.15, 2.0)]
        inits = [[-0.5, 0.7], [-3.0, 0.8]]
        idx_ssa = None

        def mu_fn(th):
            return np.log10(np.maximum((10.0 ** th[0]) * b_single, 1e-18))

    elif mode in ("KF+SSA", "U17+SSA", "H25opt+SSA"):
        bd = {"KF+SSA": b_kf, "U17+SSA": b_u17, "H25opt+SSA": b_h25}[mode]
        if fixed_ssa is not None:
            lss = float(np.log10(max(fixed_ssa, 1e-8)))
            bounds = [(-8.0, 5.0), (lss - 1e-9, lss + 1e-9), (0.15, 2.0)]
            inits = [[-1.0, lss, 0.65], [-4.0, lss, 0.75]]
        else:
            bounds = [(-8.0, 5.0), (-8.0, 5.0), (0.15, 2.0)]
            inits = [[-1.0, 0.5, 0.65], [-5.0, 1.5, 0.65], [-0.5, -2.0, 0.75]]
        idx_ssa = 1

        def mu_fn(th):
            s_val = fixed_ssa if fixed_ssa is not None else (10.0 ** th[1])
            return np.log10(np.maximum((10.0 ** th[0]) * bd + s_val * b_ssa, 1e-18))

    elif mode in ("KF+BIO", "U17+BIO", "H25opt+BIO", "SSA+BIO"):
        b0 = {"KF+BIO": b_kf, "U17+BIO": b_u17, "H25opt+BIO": b_h25, "SSA+BIO": b_ssa}[mode]
        bounds = [(-8.0, 5.0), (-8.0, 1.0), (0.15, 2.0)]
        inits = [[-1.0, -3.0, 0.6], [-3.5, -5.0, 0.75]]
        idx_ssa = 0 if mode == "SSA+BIO" else None

        def mu_fn(th):
            return np.log10(np.maximum((10.0 ** th[0]) * b0 + (10.0 ** th[1]) * b_bio, 1e-18))

    elif mode in ("3comp_KF", "3comp_U17", "3comp_H25opt"):
        bd = {"3comp_KF": b_kf, "3comp_U17": b_u17, "3comp_H25opt": b_h25}[mode]
        if fixed_ssa is not None:
            lss = float(np.log10(max(fixed_ssa, 1e-8)))
            bounds = [(-8.0, 5.0), (lss - 1e-9, lss + 1e-9), (-8.0, 1.0), (0.15, 2.0)]
            inits = [[-1.5, lss, -3.0, 0.6], [-4.5, lss, -4.5, 0.75]]
        else:
            bounds = [(-8.0, 5.0), (-8.0, 5.0), (-8.0, 1.0), (0.15, 2.0)]
            inits = [[-1.5, 0.5, -3.0, 0.6], [-5.5, 1.8, -3.0, 0.6], [-3.5, -1.5, -4.8, 0.8]]
        idx_ssa = 1

        def mu_fn(th):
            s_val = fixed_ssa if fixed_ssa is not None else (10.0 ** th[1])
            tot = (10.0 ** th[0]) * bd + s_val * b_ssa + (10.0 ** th[2]) * b_bio
            return np.log10(np.maximum(tot, 1e-18))
    else:
        raise ValueError(f"Unknown mode: {mode}")

    def obj(th):
        mu = mu_fn(th[:-1])
        val = tobit_nll(mu, th[-1], y, lod, cens, rlim)
        val += ridge * float(np.sum(np.square(th[:-1])))
        if prior_ssa is not None and fixed_ssa is None and idx_ssa is not None:
            val += 0.5 * ((th[idx_ssa] - np.log10(prior_ssa)) / prior_ssa_sd_dex) ** 2
        return val

    if x0_init is not None:
        inits = [[float(np.clip(v, b[0], b[1])) for v, b in zip(x0_init, bounds)]]
    elif not multi_start:
        inits = [inits[0]]

    best = None
    for xi in inits:
        xi_c = [float(np.clip(v, b[0], b[1])) for v, b in zip(xi, bounds)]
        res = minimize(obj, xi_c, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-10, "maxiter": 350})
        if best is None or res.fun < best.fun:
            best = res

    # Also compute pure Tobit NLL (without ridge/prior) for exact 2*dNLL profile likelihoods
    pure_nll = tobit_nll(mu_fn(best.x[:-1]), best.x[-1], y, lod, cens, rlim)
    return {
        "mode": mode,
        "theta": best.x.tolist(),
        "obj": float(best.fun),
        "nll": float(pure_nll),
        "n": int(len(T)),
        "n_pos": int((cens == 0).sum()),
        "fixed_ssa": None if fixed_ssa is None else float(fixed_ssa),
        "success": bool(best.success),
    }


def pred_species(fit, T, T_mid=-12.0, steep=0.65, d_dust_m=D_DUST_EFF_M):
    T = np.asarray(T, dtype=float)
    th = fit["theta"]
    mode = fit["mode"]
    fssa = fit.get("fixed_ssa", None)
    if mode in ("KF_Atkinson2013", "Dust_Ullrich2017", "Dust_Herbert2025_opt", "SSA_McCluskey2018"):
        return predict_single_mode_L(T, mode, 10.0 ** th[0])
    elif mode in ("KF+SSA", "U17+SSA", "H25opt+SSA"):
        dk = mode.split("+")[0]
        s_val = fssa if fssa is not None else (10.0 ** th[1])
        return predict_3comp_L(T, 10.0 ** th[0], s_val, 0.0, dust_kind=dk, d_dust_m=d_dust_m, T_mid=T_mid, steep=steep)["total"]
    elif mode in ("KF+BIO", "U17+BIO", "H25opt+BIO"):
        dk = mode.split("+")[0]
        return predict_3comp_L(T, 10.0 ** th[0], 0.0, 10.0 ** th[1], dust_kind=dk, d_dust_m=d_dust_m, T_mid=T_mid, steep=steep)["total"]
    elif mode == "SSA+BIO":
        return predict_3comp_L(T, 0.0, 10.0 ** th[0], 10.0 ** th[1], dust_kind="U17", d_dust_m=d_dust_m, T_mid=T_mid, steep=steep)["total"]
    elif mode in ("3comp_KF", "3comp_U17", "3comp_H25opt"):
        dk = mode.replace("3comp_", "")
        s_val = fssa if fssa is not None else (10.0 ** th[1])
        return predict_3comp_L(T, 10.0 ** th[0], s_val, 10.0 ** th[2], dust_kind=dk, d_dust_m=d_dust_m, T_mid=T_mid, steep=steep)["total"]
    else:
        raise ValueError(f"Unknown mode: {mode}")


def eval_metrics(df_eval, pred_L):
    """Evaluate RMSE, MBE (log10 space), Herbert (2025) delta_Pbias on uncensored obs,
    Tobit NLL per obs, and left-censored consistency (fraction predicted <= 3*LOD)."""
    ok = df_eval["cens"].values == "ok"
    left = df_eval["cens"].values == "left"
    T_ok = df_eval["T_bin"].values[ok].astype(float)
    y_ok = np.log10(np.maximum(df_eval["N_INP_L"].values[ok], 1e-12))
    p_ok = np.log10(np.maximum(pred_L[ok], 1e-18))
    err = p_ok - y_ok
    rmse = float(np.sqrt(np.mean(err ** 2)))
    mbe = float(np.mean(err))
    mae = float(np.mean(np.abs(err)))
    w = T_ok > -17.0
    c = T_ok < -21.0
    mbe_warm = float(np.mean(err[w])) if w.sum() >= 5 else np.nan
    mbe_cold = float(np.mean(err[c])) if c.sum() >= 5 else np.nan
    dP_bias = float((mbe_warm - mbe_cold) / 0.22) if (np.isfinite(mbe_warm) and np.isfinite(mbe_cold)) else np.nan

    _, y_a, lod_a, rlim_a, cens_a = encode_obs(df_eval)
    p_a = np.log10(np.maximum(pred_L, 1e-18))
    sigma_emp = max(rmse, 0.25)
    tnll_per_obs = tobit_nll(p_a, sigma_emp, y_a, lod_a, cens_a, rlim_a) / len(df_eval)

    if left.any():
        lod_l = np.log10(np.maximum(df_eval["LOD_L"].values[left], 1e-12))
        frac_le_3lod = float(np.mean(p_a[left] <= lod_l + np.log10(3.0)))
    else:
        frac_le_3lod = np.nan

    return {
        "n_ok": int(ok.sum()),
        "n_left": int(left.sum()),
        "rmse_log10": round(rmse, 4),
        "mbe_log10": round(mbe, 4),
        "mae_log10": round(mae, 4),
        "mbe_warm_gt_m17": round(mbe_warm, 4) if np.isfinite(mbe_warm) else None,
        "mbe_cold_lt_m21": round(mbe_cold, 4) if np.isfinite(mbe_cold) else None,
        "delta_Pbias_C": round(dP_bias, 2) if np.isfinite(dP_bias) else None,
        "tobit_nll_per_obs": round(tnll_per_obs, 4),
        "left_cens_le_3LOD_frac": round(frac_le_3lod, 3) if np.isfinite(frac_le_3lod) else None,
    }


def _fractions_dict(S_dust, S_ssa, A_bio, dust_kind, T_eval, T_mid=-12.0, steep=0.65):
    comp = predict_3comp_L(T_eval, S_dust, S_ssa, A_bio, dust_kind=dust_kind, T_mid=T_mid, steep=steep)
    fracs = {}
    preds = {}
    for i, t in enumerate(T_eval):
        tot = max(float(comp["total"][i]), 1e-30)
        preds[str(int(t))] = round(float(np.log10(tot)), 3)
        fracs[str(int(t))] = {
            "dust": round(float(comp["dust"][i] / tot), 3),
            "ssa": round(float(comp["ssa"][i] / tot), 3),
            "bio": round(float(comp["bio"][i] / tot), 3),
        }
    return preds, fracs


def main():
    t0 = time.time()
    df = pd.read_csv(os.path.join(DATA_DIR, "inp_observations_1K.csv"))
    df_heat = pd.read_csv(os.path.join(DATA_DIR, "neumayer_heated_pairs.csv"))

    def region_of(row):
        if row["env"].startswith("Antarctic"):
            return "Antarctic"
        elif row["station"] == "PS106":
            return "Arctic_Ocean_ship"
        elif row["station"] == "PAMARCMiP":
            return "Arctic_Airborne_MAM"
        else:
            return "Arctic_Coastal"

    df["region"] = df.apply(region_of, axis=1)

    # Physical SSA anchor from COMBLE-MIP Zeppelin springtime median PSD_ZSM (Williams et al. 2024):
    # Note: this is a climatological reference (Svalbard, spring 2020), NOT matched sample-by-sample
    # to the Wex (2019), PS106 (2017), or Neumayer III (2019-2021) filters.
    rho_z = 1.27
    S_m2_ssa = 0.5 * lognormal_surface_area_um2_cm3(105.5 * rho_z, 0.14, 1.6)
    S_m3_ssa = 1.0 * lognormal_surface_area_um2_cm3(1.6 * rho_z, 0.50, 1.7)
    S_ssa_zsm = S_m2_ssa + S_m3_ssa
    S_ssa_cao_m3 = lognormal_surface_area_um2_cm3(8.0, 0.50, 1.7)
    S_ssa_cao_tot = S_m2_ssa + S_ssa_cao_m3
    print("Physical SSA surface area reference from COMBLE-MIP PSD_ZSM (Williams et al. 2024):")
    print(f"  Mode 2 (50% SSA): {S_m2_ssa:.2f} um^2 cm^-3; Mode 3 bg: {S_m3_ssa:.2f} -> total bg = {S_ssa_zsm:.2f} um^2 cm^-3")
    print(f"  Mode 3 Andenes CAO (N=8 cm^-3): {S_ssa_cao_m3:.2f} -> total CAO = {S_ssa_cao_tot:.2f} um^2 cm^-3")

    # 1. Identifiability diagnostics: linear-space condition number & dust-SSA cosine similarity (-23..-2 C)
    T_mid_opt, steep_opt = -12.0, 0.65
    T_col = np.arange(-23, -1, 1.0)
    ident_diag = {}
    for dk in ("KF", "U17", "H25opt"):
        B_lin = np.vstack([
            dust_basis_L(T_col, dust_kind=dk),
            _sat_basis(ns_mccluskey2018_ssa(T_col), D_SSA_EFF_M),
            phi_bio_sigmoid(T_col, T_mid=T_mid_opt, steep=steep_opt),
        ])
        B_norm = B_lin / np.maximum(np.linalg.norm(B_lin, axis=1, keepdims=True), 1e-30)
        ident_diag[f"3comp_{dk}"] = {
            "linear_cond_m23_to_m2C": round(float(np.linalg.cond(B_norm)), 2),
            "cosine_dust_ssa_m23_to_m2C": round(float(B_norm[0] @ B_norm[1]), 6),
        }
        print(f"  Identifiability 3comp_{dk:6s} (-23..-2 C): cond={ident_diag[f'3comp_{dk}']['linear_cond_m23_to_m2C']:.2f}, cos(dust,SSA)={ident_diag[f'3comp_{dk}']['cosine_dust_ssa_m23_to_m2C']:.6f}")

    ac = df[df["region"] == "Arctic_Coastal"].copy().reset_index(drop=True)
    ps = df[df["station"] == "PS106"].copy().reset_index(drop=True)
    pam = df[df["station"] == "PAMARCMiP"].copy().reset_index(drop=True)
    nm = df[df["station"] == "NeumayerIII"].copy().reset_index(drop=True)
    pes = df[df["station"] == "PrincessElisabeth"].copy().reset_index(drop=True)

    # 2. Fixed a-priori BIO sigmoid sensitivity grid (Arctic_Coastal, 5-fold CV, 3comp_U17 & 3comp_KF fixedSSA=9.22)
    print("\n=== STEP 1: BIO SIGMOID SENSITIVITY (Arctic_Coastal, 5-fold sample-blocked CV) ===")
    rng = np.random.default_rng(42)
    fids_ac = np.array(sorted(ac["filter_id"].unique()))
    rng.shuffle(fids_ac)
    ac["fold"] = ac["filter_id"].map({fid: i % 5 for i, fid in enumerate(fids_ac)})
    bio_grid = []
    for dk in ("U17", "KF"):
        for T_mid in [-14.0, -12.5, -11.5, -10.5, -9.0]:
            for steep in [0.40, 0.55, 0.75]:
                preds = np.zeros(len(ac))
                for f in range(5):
                    tr, te = ac[ac["fold"] != f], ac[ac["fold"] == f]
                    fit = fit_species_tobit(tr, mode=f"3comp_{dk}", T_mid=T_mid, steep=steep,
                                            fixed_ssa=S_ssa_zsm, multi_start=False)
                    preds[ac["fold"] == f] = pred_species(fit, te["T_bin"].values, T_mid=T_mid, steep=steep)
                m_res = eval_metrics(ac, preds)
                bio_grid.append({"model": f"3comp_{dk}_fixedSSA", "T_mid": T_mid, "steep": steep, **m_res})
    u17_rmses = [r["rmse_log10"] for r in bio_grid if r["model"] == "3comp_U17_fixedSSA"]
    kf_rmses = [r["rmse_log10"] for r in bio_grid if r["model"] == "3comp_KF_fixedSSA"]
    print(f"  Fixed zero-leakage BIO sigmoid: T_mid={T_mid_opt} C, steep={steep_opt} K^-1")
    print(f"  Grid RMSE span: 3comp_U17 [{min(u17_rmses):.3f}, {max(u17_rmses):.3f}] dex; 3comp_KF [{min(kf_rmses):.3f}, {max(kf_rmses):.3f}] dex")

    # 3. 5-fold sample-blocked CV across ALL 3 main domains:
    #    Strong empirical Tobit polynomials + single-species + 2-component + 3-component (fixed & free SSA)
    model_specs = [
        # Empirical temperature-only Tobit baselines (stronger non-species baselines!)
        ("Tobit_linear_T", "poly", 1, None, None),
        ("Tobit_quad_T", "poly", 2, None, None),
        ("Tobit_cubic_T", "poly", 3, None, None),
        # Single-species baselines
        ("KF_Atkinson2013", "species", "KF_Atkinson2013", None, None),
        ("Dust_Ullrich2017", "species", "Dust_Ullrich2017", None, None),
        ("Dust_Herbert2025_opt", "species", "Dust_Herbert2025_opt", None, None),
        ("SSA_McCluskey2018", "species", "SSA_McCluskey2018", None, None),
        # Two-component ablations
        ("U17+BIO", "species", "U17+BIO", None, None),
        ("KF+BIO", "species", "KF+BIO", None, None),
        ("H25opt+BIO", "species", "H25opt+BIO", None, None),
        ("SSA+BIO", "species", "SSA+BIO", None, None),
        # Clean 3-component models (Dust + SSA + BIO), NO double-counting of dust
        ("3comp_U17_fixedSSA", "species", "3comp_U17", "fixed", None),
        ("3comp_U17_freeSSA", "species", "3comp_U17", None, None),
        ("3comp_KF_fixedSSA", "species", "3comp_KF", "fixed", None),
        ("3comp_KF_freeSSA", "species", "3comp_KF", None, None),
        ("3comp_H25opt_fixedSSA", "species", "3comp_H25opt", "fixed", None),
        ("3comp_H25opt_freeSSA", "species", "3comp_H25opt", None, None),
    ]

    ablations = {}
    for dom_name, fixed_s in [("Arctic_Coastal", S_ssa_zsm),
                              ("Arctic_Ocean_ship", 12.0),
                              ("Antarctic", 0.15)]:
        sub = df[(df["region"] == dom_name) if dom_name != "Antarctic" else (df["station"] == "NeumayerIII")].copy().reset_index(drop=True)
        fids = np.array(sorted(sub["filter_id"].unique()))
        # Exact same deterministic fold seed as original submission for full comparability
        rng_d = np.random.default_rng(100 + len(dom_name))
        rng_d.shuffle(fids)
        sub["fold"] = sub["filter_id"].map({fid: i % 5 for i, fid in enumerate(fids)})
        print(f"\n=== STEP 2: 5-FOLD SAMPLE-BLOCKED CV — {dom_name} ({len(fids)} filters, {len(sub)} bins) ===")
        ablations[dom_name] = {}
        for label, kind, spec, fflag, _ in model_specs:
            preds = np.zeros(len(sub))
            for f in range(5):
                tr, te = sub[sub["fold"] != f], sub[sub["fold"] == f]
                if kind == "poly":
                    fit = fit_poly_tobit(tr, spec)
                    preds[sub["fold"] == f] = pred_poly_tobit(fit, te["T_bin"].values)
                else:
                    fs = fixed_s if fflag == "fixed" else None
                    fit = fit_species_tobit(tr, mode=spec, T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=fs)
                    preds[sub["fold"] == f] = pred_species(fit, te["T_bin"].values, T_mid=T_mid_opt, steep=steep_opt)
            met = eval_metrics(sub, preds)
            ablations[dom_name][label] = met
            print(f"  {label:22s} | RMSE={met['rmse_log10']:.4f} MBE={met['mbe_log10']:+.4f} dP={str(met['delta_Pbias_C']):>6s} K | NLL/obs={met['tobit_nll_per_obs']:.4f} | <=3LOD:{str(met['left_cens_le_3LOD_frac']):>5s}")

    # 3b. Multi-seed 5-fold CV robustness check (5 seeds) for key baselines & 3-comp models
    print("\n=== STEP 2b: 5-SEED CV ROBUSTNESS CHECK ===")
    cv_seed_robust = {}
    for dom_name, sub, fixed_s in [("Arctic_Coastal", ac, S_ssa_zsm),
                                   ("Arctic_Ocean_ship", ps, 12.0),
                                   ("Antarctic", nm, 0.15)]:
        fids = np.array(sorted(sub["filter_id"].unique()))
        cv_seed_robust[dom_name] = {}
        for label, kind, spec, fflag in [
            ("Dust_Herbert2025_opt", "species", "Dust_Herbert2025_opt", None),
            ("Tobit_quad_T", "poly", 2, None),
            ("Tobit_cubic_T", "poly", 3, None),
            ("3comp_U17_fixedSSA", "species", "3comp_U17", "fixed"),
            ("3comp_KF_fixedSSA", "species", "3comp_KF", "fixed"),
        ]:
            rmses = []
            for seed in (42, 100 + len(dom_name), 777, 999, 2026):
                rng_s = np.random.default_rng(seed)
                fsh = fids.copy()
                rng_s.shuffle(fsh)
                folds = sub["filter_id"].map({fid: i % 5 for i, fid in enumerate(fsh)}).values
                preds = np.zeros(len(sub))
                for f in range(5):
                    tr, te = sub[folds != f], sub[folds == f]
                    if kind == "poly":
                        fit = fit_poly_tobit(tr, spec)
                        preds[folds == f] = pred_poly_tobit(fit, te["T_bin"].values)
                    else:
                        fs = fixed_s if fflag == "fixed" else None
                        fit = fit_species_tobit(tr, mode=spec, T_mid=T_mid_opt, steep=steep_opt,
                                                fixed_ssa=fs, multi_start=False)
                        preds[folds == f] = pred_species(fit, te["T_bin"].values, T_mid=T_mid_opt, steep=steep_opt)
                rmses.append(eval_metrics(sub, preds)["rmse_log10"])
            cv_seed_robust[dom_name][label] = {
                "mean_rmse": round(float(np.mean(rmses)), 4),
                "sd_rmse": round(float(np.std(rmses)), 4),
            }
        print(f"  {dom_name:18s}: " + "  ".join(
            f"{k}={v['mean_rmse']:.4f}+/-{v['sd_rmse']:.4f}" for k, v in cv_seed_robust[dom_name].items()
        ))

    # 4. Tobit censored MLE vs naive positive-only fit on PS106 (quantifying detection-floor bias)
    T_chk = np.array([-10.0, -12.0, -15.0, -20.0, -25.0])
    censor_bias = {}
    print("\n=== STEP 3: PS106 CENSORING BIAS (Positive-only minus Tobit censored) ===")
    for label, kind, spec, fssa in [
        ("3comp_U17_fixedSSA12", "species", "3comp_U17", 12.0),
        ("3comp_U17_freeSSA", "species", "3comp_U17", None),
        ("3comp_KF_fixedSSA12", "species", "3comp_KF", 12.0),
        ("3comp_KF_freeSSA", "species", "3comp_KF", None),
        ("Tobit_quad_T", "poly", 2, None),
    ]:
        if kind == "poly":
            ft = fit_poly_tobit(ps, spec, positive_only=False)
            fp = fit_poly_tobit(ps, spec, positive_only=True)
            pt = np.log10(pred_poly_tobit(ft, T_chk))
            pp = np.log10(pred_poly_tobit(fp, T_chk))
        else:
            ft = fit_species_tobit(ps, mode=spec, T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=fssa, positive_only=False)
            fp = fit_species_tobit(ps, mode=spec, T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=fssa, positive_only=True)
            pt = np.log10(pred_species(ft, T_chk, T_mid=T_mid_opt, steep=steep_opt))
            pp = np.log10(pred_species(fp, T_chk, T_mid=T_mid_opt, steep=steep_opt))
        censor_bias[label] = {
            str(int(t)): {
                "tobit_log10": round(float(a), 3),
                "pos_only_log10": round(float(b), 3),
                "bias_dex": round(float(b - a), 3),
            }
            for t, a, b in zip(T_chk, pt, pp)
        }
        print(f"  {label:22s}: " + "  ".join(
            f"{int(t)}:{b - a:+.2f}" for t, a, b in zip(T_chk, pt, pp)
        ))

    # 5. Spatial (LOSO station), Seasonal (LOSO season), Cross-Campaign, and Cold-Tail Extrapolation CV
    eval_suite = [
        ("Tobit_linear_T", "poly", 1, None),
        ("Tobit_quad_T", "poly", 2, None),
        ("Tobit_cubic_T", "poly", 3, None),
        ("KF_Atkinson2013", "species", "KF_Atkinson2013", None),
        ("Dust_Ullrich2017", "species", "Dust_Ullrich2017", None),
        ("Dust_Herbert2025_opt", "species", "Dust_Herbert2025_opt", None),
        ("3comp_U17_fixedSSA", "species", "3comp_U17", "fixed"),
        ("3comp_U17_freeSSA", "species", "3comp_U17", None),
        ("3comp_KF_fixedSSA", "species", "3comp_KF", "fixed"),
        ("3comp_KF_freeSSA", "species", "3comp_KF", None),
    ]

    def run_eval_pair(tr, te, fixed_s):
        res = {}
        for label, kind, spec, fflag in eval_suite:
            if kind == "poly":
                fit = fit_poly_tobit(tr, spec)
                p = pred_poly_tobit(fit, te["T_bin"].values)
            else:
                fs = fixed_s if fflag == "fixed" else None
                fit = fit_species_tobit(tr, mode=spec, T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=fs)
                p = pred_species(fit, te["T_bin"].values, T_mid=T_mid_opt, steep=steep_opt)
            res[label] = eval_metrics(te, p)
        return res

    print("\n=== STEP 4: LOSO (STATION/SEASON) & CROSS-CAMPAIGN / COLD-TAIL EXTRAPOLATION ===")
    loso_station = {}
    for st in sorted(ac["station"].unique()):
        loso_station[st] = run_eval_pair(ac[ac["station"] != st], ac[ac["station"] == st], S_ssa_zsm)
        r = loso_station[st]
        print(f"  LOSO station {st:10s}: U17_fix={r['3comp_U17_fixedSSA']['rmse_log10']:.3f} KF_fix={r['3comp_KF_fixedSSA']['rmse_log10']:.3f} | H25={r['Dust_Herbert2025_opt']['rmse_log10']:.3f} Quad={r['Tobit_quad_T']['rmse_log10']:.3f} Cubic={r['Tobit_cubic_T']['rmse_log10']:.3f}")

    loso_season = {}
    for se in ["DJF", "MAM", "JJA", "SON"]:
        loso_season[se] = run_eval_pair(ac[ac["season"] != se], ac[ac["season"] == se], S_ssa_zsm)
        r = loso_season[se]
        print(f"  LOSO season  {se:10s}: U17_fix={r['3comp_U17_fixedSSA']['rmse_log10']:.3f} KF_fix={r['3comp_KF_fixedSSA']['rmse_log10']:.3f} | H25={r['Dust_Herbert2025_opt']['rmse_log10']:.3f} Quad={r['Tobit_quad_T']['rmse_log10']:.3f} Cubic={r['Tobit_cubic_T']['rmse_log10']:.3f}")

    cross_camp = {
        "AC_to_PS106_all": run_eval_pair(ac, ps, S_ssa_zsm),
        "AC_to_PS106_cold_le_m18C": run_eval_pair(ac, ps[ps["T_bin"] <= -18], S_ssa_zsm),
        "AC_to_PS106_extrap_le_m24C": run_eval_pair(ac, ps[ps["T_bin"] <= -24], S_ssa_zsm),
        "AC_to_PAMARCMiP_MAM": run_eval_pair(ac, pam, S_ssa_zsm),
        "NM_to_PrincessElisabeth": run_eval_pair(nm, pes, 0.15),
        "PS106_warm_ge_m20_to_cold_lt_m20": run_eval_pair(ps[ps["T_bin"] >= -20], ps[ps["T_bin"] < -20], 12.0),
        "NM_warm_ge_m22_to_cold_lt_m22": run_eval_pair(nm[nm["T_bin"] >= -22], nm[nm["T_bin"] < -22], 0.15),
    }
    for cname, r in cross_camp.items():
        print(f"  Transfer {cname:33s}: U17_fix={r['3comp_U17_fixedSSA']['rmse_log10']:.3f} KF_fix={r['3comp_KF_fixedSSA']['rmse_log10']:.3f} | Lin={r['Tobit_linear_T']['rmse_log10']:.3f} Quad={r['Tobit_quad_T']['rmse_log10']:.3f} Cubic={r['Tobit_cubic_T']['rmse_log10']:.3f} H25={r['Dust_Herbert2025_opt']['rmse_log10']:.3f}")

    # 6. Profile likelihood & full conditional-scenario bracket (INCLUDING unconstrained free fit!)
    #    Computed cleanly for ALL THREE domains and BOTH 3comp_U17 and 3comp_KF!
    print("\n=== STEP 5: PROFILE LIKELIHOOD & CONDITIONAL-SCENARIO SHARE RANGES (INCLUDING FREE FIT) ===")
    profile_ssa = {}
    domain_grids = [
        ("Arctic_Coastal_ALL", ac, [("free_MLE", None), ("SSA_3.0_low", 3.0), ("SSA_9.22_ZSM", S_ssa_zsm),
                                    ("SSA_17.45_CAO", S_ssa_cao_tot), ("SSA_30.0_high", 30.0)]),
        ("Arctic_Ocean_PS106_MJJ", ps, [("free_MLE", None), ("SSA_3.0_low", 3.0), ("SSA_12.0_ref", 12.0),
                                        ("SSA_30.0_high", 30.0), ("SSA_60.0_vhigh", 60.0)]),
        ("Antarctic_NM_ALL", nm, [("free_MLE", None), ("SSA_0.05_low", 0.05), ("SSA_0.15_ref", 0.15),
                                  ("SSA_0.50_high", 0.50), ("SSA_1.50_vhigh", 1.50)]),
    ]
    T_eval_prof = np.array([-15.0, -20.0, -25.0])
    for dname, dsub, grid in domain_grids:
        profile_ssa[dname] = {}
        for dk in ("U17", "KF"):
            fit_free = fit_species_tobit(dsub, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
            nll_free = fit_free["nll"]
            entries = {}
            f15_d, f15_s, f15_b = [], [], []
            f20_d, f20_s, f20_b = [], [], []
            for label, fssa in grid:
                ff = fit_free if fssa is None else fit_species_tobit(
                    dsub, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=fssa
                )
                th = ff["theta"]
                sd = 10.0 ** th[0]
                sv = (10.0 ** th[1]) if fssa is None else float(fssa)
                ab = 10.0 ** th[2]
                preds, fracs = _fractions_dict(sd, sv, ab, dk, T_eval_prof, T_mid=T_mid_opt, steep=steep_opt)
                p_in = pred_species(ff, dsub["T_bin"].values, T_mid=T_mid_opt, steep=steep_opt)
                pm = eval_metrics(dsub, p_in)
                entries[label] = {
                    "S_dust_um2cm3": float(f"{sd:.6g}"),
                    "S_ssa_um2cm3": float(f"{sv:.6g}"),
                    "A_bio_L": float(f"{ab:.6g}"),
                    "nll": round(float(ff["nll"]), 3),
                    "two_delta_nll_vs_free": round(float(2.0 * (ff["nll"] - nll_free)), 2),
                    "rmse_log10": pm["rmse_log10"],
                    "mbe_log10": pm["mbe_log10"],
                    "log10_N_-15C": preds["-15"],
                    "log10_N_-20C": preds["-20"],
                    "log10_N_-25C": preds["-25"],
                    "f_dust_-15C": fracs["-15"]["dust"],
                    "f_ssa_-15C": fracs["-15"]["ssa"],
                    "f_bio_-15C": fracs["-15"]["bio"],
                    "f_dust_-20C": fracs["-20"]["dust"],
                    "f_ssa_-20C": fracs["-20"]["ssa"],
                    "f_bio_-20C": fracs["-20"]["bio"],
                }
                f15_d.append(fracs["-15"]["dust"]); f15_s.append(fracs["-15"]["ssa"]); f15_b.append(fracs["-15"]["bio"])
                f20_d.append(fracs["-20"]["dust"]); f20_s.append(fracs["-20"]["ssa"]); f20_b.append(fracs["-20"]["bio"])
            entries["_full_range_incl_free"] = {
                "-15C_dust": [min(f15_d), max(f15_d)],
                "-15C_ssa": [min(f15_s), max(f15_s)],
                "-15C_bio": [min(f15_b), max(f15_b)],
                "-20C_dust": [min(f20_d), max(f20_d)],
                "-20C_ssa": [min(f20_s), max(f20_s)],
                "-20C_bio": [min(f20_b), max(f20_b)],
            }
            profile_ssa[dname][f"3comp_{dk}"] = entries
            rng20 = entries["_full_range_incl_free"]
            ref_key = [k for k, _ in grid if "ZSM" in k or "ref" in k][0]
            ref = entries[ref_key]
            fr = entries["free_MLE"]
            print(
                f"  {dname:22s} 3comp_{dk:3s} | {ref_key} (2dNLL={ref['two_delta_nll_vs_free']:+6.2f}): "
                f"-20C D/S/B={ref['f_dust_-20C']:.2f}/{ref['f_ssa_-20C']:.2f}/{ref['f_bio_-20C']:.2f} | "
                f"FREE (S_ssa={fr['S_ssa_um2cm3']:.3g}): {fr['f_dust_-20C']:.2f}/{fr['f_ssa_-20C']:.2f}/{fr['f_bio_-20C']:.2f} | "
                f"full range D:{rng20['-20C_dust']} S:{rng20['-20C_ssa']} B:{rng20['-20C_bio']}"
            )

    # 7. Seasonal & regional conditional fits (BOTH 3comp_U17 and 3comp_KF),
    #    storing BOTH fixed-SSA conditional fit AND unconstrained free fit side-by-side!
    print("\n=== STEP 6: SEASONAL & REGIONAL CONDITIONAL + FREE FITS (3comp_U17 & 3comp_KF) ===")
    groups = [
        ("Arctic_Coastal_DJF", ac[ac["season"] == "DJF"], S_ssa_zsm, "conditional_COMBLE_PSD_ZSM_Williams2024"),
        ("Arctic_Coastal_MAM", ac[ac["season"] == "MAM"], S_ssa_zsm, "conditional_COMBLE_PSD_ZSM_Williams2024"),
        ("Arctic_Coastal_JJA", ac[ac["season"] == "JJA"], S_ssa_zsm, "conditional_COMBLE_PSD_ZSM_Williams2024"),
        ("Arctic_Coastal_SON", ac[ac["season"] == "SON"], S_ssa_zsm, "conditional_COMBLE_PSD_ZSM_Williams2024"),
        ("Arctic_Coastal_ALL", ac, S_ssa_zsm, "conditional_COMBLE_PSD_ZSM_Williams2024"),
        ("Arctic_Ocean_PS106_MJJ", ps, 12.0, "conditional_assumed_open_ocean_bracket_3_to_60"),
        ("Arctic_Airborne_PAM_MAM", pam, S_ssa_zsm, "conditional_COMBLE_PSD_ZSM_Williams2024"),
        ("Antarctic_NM_DJF", nm[nm["season"] == "DJF"], 0.15, "conditional_illustrative_no_Antarctic_PSD"),
        ("Antarctic_NM_MAM", nm[nm["season"] == "MAM"], 0.15, "conditional_illustrative_no_Antarctic_PSD"),
        ("Antarctic_NM_JJA", nm[nm["season"] == "JJA"], 0.15, "conditional_illustrative_no_Antarctic_PSD"),
        ("Antarctic_NM_SON", nm[nm["season"] == "SON"], 0.15, "conditional_illustrative_no_Antarctic_PSD"),
        ("Antarctic_NM_ALL", nm, 0.15, "conditional_illustrative_no_Antarctic_PSD"),
    ]
    T_eval_seas = np.array([-10.0, -12.0, -15.0, -20.0, -25.0, -30.0])
    seasonal_fits = {"3comp_U17": {}, "3comp_KF": {}}
    boot_targets = {
        "Arctic_Coastal_ALL", "Arctic_Coastal_MAM", "Arctic_Coastal_JJA",
        "Arctic_Coastal_DJF", "Arctic_Coastal_SON", "Arctic_Ocean_PS106_MJJ", "Antarctic_NM_ALL"
    }

    for dk in ("U17", "KF"):
        print(f"\n  --- Model: 3comp_{dk} ---")
        for gname, gsub, f_ssa_val, anchor_tag in groups:
            fit_fix = fit_species_tobit(gsub, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=f_ssa_val)
            fit_fr = fit_species_tobit(gsub, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
            th_f = fit_fix["theta"]
            th_0 = fit_fr["theta"]
            S_d_f, S_s_f, A_b_f, sig_f = 10.0 ** th_f[0], float(f_ssa_val), 10.0 ** th_f[2], th_f[3]
            S_d_0, S_s_0, A_b_0, sig_0 = 10.0 ** th_0[0], 10.0 ** th_0[1], 10.0 ** th_0[2], th_0[3]

            preds_f, fracs_f = _fractions_dict(S_d_f, S_s_f, A_b_f, dk, T_eval_seas, T_mid=T_mid_opt, steep=steep_opt)
            preds_0, fracs_0 = _fractions_dict(S_d_0, S_s_0, A_b_0, dk, T_eval_seas, T_mid=T_mid_opt, steep=steep_opt)
            p_in_f = pred_species(fit_fix, gsub["T_bin"].values, T_mid=T_mid_opt, steep=steep_opt)
            m_in_f = eval_metrics(gsub, p_in_f)

            ci_tot = None
            if gname in boot_targets:
                fids_g = np.array(sorted(gsub["filter_id"].unique()))
                rng_b = np.random.default_rng(2026)
                idx_map = {fid: gsub.index[gsub["filter_id"] == fid].values for fid in fids_g}
                n_run = 400 if gname != "Arctic_Ocean_PS106_MJJ" else 200
                b_n15, b_n20, b_n25 = [], [], []
                b_fd20, b_fs20, b_fb20 = [], [], []
                for _ in range(n_run):
                    pick = rng_b.choice(fids_g, size=len(fids_g), replace=True)
                    rows_idx = np.concatenate([idx_map[k] for k in pick])
                    bf = fit_species_tobit(
                        gsub.loc[rows_idx], mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt,
                        fixed_ssa=f_ssa_val, x0_init=th_f, multi_start=False
                    )
                    bt = bf["theta"]
                    bc = predict_3comp_L(np.array([-15.0, -20.0, -25.0]), 10.0 ** bt[0], f_ssa_val, 10.0 ** bt[2],
                                         dust_kind=dk, T_mid=T_mid_opt, steep=steep_opt)
                    b_n15.append(np.log10(bc["total"][0]))
                    b_n20.append(np.log10(bc["total"][1]))
                    b_n25.append(np.log10(bc["total"][2]))
                    b_fd20.append(bc["dust"][1] / bc["total"][1])
                    b_fs20.append(bc["ssa"][1] / bc["total"][1])
                    b_fb20.append(bc["bio"][1] / bc["total"][1])

                def q95(a):
                    return [round(float(np.percentile(a, 2.5)), 3), round(float(np.percentile(a, 97.5)), 3)]

                ci_tot = {
                    "B": n_run,
                    "note": "Filter-block bootstrap at FIXED S_SSA; total N_INP CI is robust, whereas species-share CIs reflect sampling error only and exclude S_SSA & dust-slope uncertainty (see free_fit and profile_ssa).",
                    "log10_N_-15C_95CI": q95(b_n15),
                    "log10_N_-20C_95CI": q95(b_n20),
                    "log10_N_-25C_95CI": q95(b_n25),
                    "conditional_fixed_ssa_f_dust_-20C_95CI": q95(b_fd20),
                    "conditional_fixed_ssa_f_ssa_-20C_95CI": q95(b_fs20),
                    "conditional_fixed_ssa_f_bio_-20C_95CI": q95(b_fb20),
                }

            seasonal_fits[f"3comp_{dk}"][gname] = {
                "n_filters": int(gsub["filter_id"].nunique()),
                "n_bins": int(len(gsub)),
                "n_cold_le_m20C": int((gsub["T_bin"] <= -20).sum()),
                "T_min_obs_C": int(gsub["T_bin"].min()),
                "ssa_anchor_note": anchor_tag,
                "conditional_fixed_ssa": {
                    "S_dust_um2cm3": float(f"{S_d_f:.6g}"),
                    "S_ssa_um2cm3": float(f"{S_s_f:.6g}"),
                    "A_bio_L": float(f"{A_b_f:.6g}"),
                    "sigma_dex": round(float(sig_f), 4),
                    "nll": round(float(fit_fix["nll"]), 3),
                    "two_delta_nll_vs_free": round(float(2.0 * (fit_fix["nll"] - fit_fr["nll"])), 2),
                    "fit_rmse_log10": m_in_f["rmse_log10"],
                    "fit_mbe_log10": m_in_f["mbe_log10"],
                    "pred_log10_L": preds_f,
                    "species_fracs": fracs_f,
                },
                "unconstrained_free_fit": {
                    "S_dust_um2cm3": float(f"{S_d_0:.6g}"),
                    "S_ssa_um2cm3": float(f"{S_s_0:.6g}"),
                    "A_bio_L": float(f"{A_b_0:.6g}"),
                    "sigma_dex": round(float(sig_0), 4),
                    "nll": round(float(fit_fr["nll"]), 3),
                    "pred_log10_L": preds_0,
                    "species_fracs": fracs_0,
                },
                "bootstrap_95CI": ci_tot,
            }
            print(
                f"  {gname:24s} (n={gsub['filter_id'].nunique():3d}): S_d={S_d_f:.3g} A_b={A_b_f:.2e} 2dNLL={2*(fit_fix['nll']-fit_fr['nll']):+6.1f} | "
                f"-20C fix({fracs_f['-20']['dust']:.2f}/{fracs_f['-20']['ssa']:.2f}/{fracs_f['-20']['bio']:.2f}) "
                f"vs free(S_ssa={S_s_0:.3g}: {fracs_0['-20']['dust']:.2f}/{fracs_0['-20']['ssa']:.2f}/{fracs_0['-20']['bio']:.2f}) | RMSE={m_in_f['rmse_log10']:.3f}"
            )

    # 8. Neumayer III heat-treatment comparison (both clipped & unclipped, both 3comp_U17 & 3comp_KF, fixed & free)
    T_h = df_heat["T_bin"].values.astype(float)
    obs_lab = df_heat["f_heat_labile"].values
    obs_lab_unclip = (df_heat["K_unh"].values - df_heat["K_hea"].values) / np.maximum(df_heat["K_unh"].values, 1e-12)
    n_k_rev = int(np.sum(df_heat["K_hea"].values > df_heat["K_unh"].values))
    n_warm_14_filters = int(df_heat.loc[df_heat["T_bin"] >= -14, "sample_id"].nunique())
    n_warm_14_pairs = int((df_heat["T_bin"] >= -14).sum())

    pred_bio_nm = {}
    for dk in ("U17", "KF"):
        rec = seasonal_fits[f"3comp_{dk}"]["Antarctic_NM_ALL"]
        for tag, subr in [("fixed0.15", rec["conditional_fixed_ssa"]), ("free", rec["unconstrained_free_fit"])]:
            ch = predict_3comp_L(T_h, subr["S_dust_um2cm3"], subr["S_ssa_um2cm3"], subr["A_bio_L"],
                                 dust_kind=dk, T_mid=T_mid_opt, steep=steep_opt)
            pred_bio_nm[f"3comp_{dk}_{tag}"] = ch["bio"] / ch["total"]

    heat_summary = []
    for label, mask in [("warm_gt_-17C", T_h > -17),
                        ("mid_-20_to_-17C", (T_h <= -17) & (T_h >= -20)),
                        ("cold_lt_-20C", T_h < -20)]:
        row = {
            "T_band": label,
            "n_pairs": int(mask.sum()),
            "n_Khea_gt_Kunh": int(np.sum(df_heat["K_hea"].values[mask] > df_heat["K_unh"].values[mask])),
            "n_zero_clipped": int(np.sum(obs_lab[mask] == 0.0)),
            "n_one_clipped": int(np.sum(obs_lab[mask] == 1.0)),
            "obs_f_labile_clipped_mean": round(float(np.mean(obs_lab[mask])), 3),
            "obs_f_labile_unclipped_mean": round(float(np.mean(obs_lab_unclip[mask])), 3),
            "obs_f_labile_median": round(float(np.median(obs_lab[mask])), 3),
            "obs_f_labile_IQR": [round(float(np.percentile(obs_lab[mask], 25)), 3),
                                 round(float(np.percentile(obs_lab[mask], 75)), 3)],
        }
        for k, arr in pred_bio_nm.items():
            row[f"pred_f_bio_{k}"] = round(float(np.mean(arr[mask])), 3)
        heat_summary.append(row)
    print(f"\n=== STEP 7: NEUMAYER III HEAT-TREATMENT COMPARISON (rev={n_k_rev}/126; T>=-14C: {n_warm_14_pairs} pairs / {n_warm_14_filters} filters) ===")
    for r in heat_summary:
        print(f"  {r['T_band']:16s} (n={r['n_pairs']:2d}, rev={r['n_Khea_gt_Kunh']:2d}): clip={r['obs_f_labile_clipped_mean']:.3f} unclip={r['obs_f_labile_unclipped_mean']:.3f} med={r['obs_f_labile_median']:.3f} | U17_fix={r['pred_f_bio_3comp_U17_fixed0.15']:.3f} KF_fix={r['pred_f_bio_3comp_KF_fixed0.15']:.3f}")

    # 9. Convergence checks (bootstrap B=100..1000, T-bin width 1K/2K/4K, dust diameter d_d 0.5..5.0 um)
    print("\n=== STEP 8: NUMERICAL CONVERGENCE & DUST-DIAMETER SENSITIVITY ===")
    conv_boot = {}
    idx_map_ac = {fid: ac.index[ac["filter_id"] == fid].values for fid in fids_ac}
    for dk in ("U17", "KF"):
        rng_c = np.random.default_rng(777)
        x0_ac = fit_species_tobit(ac, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=S_ssa_zsm)["theta"]
        all_n15, all_n20 = [], []
        for _ in range(1000):
            pick = rng_c.choice(fids_ac, size=len(fids_ac), replace=True)
            rows_idx = np.concatenate([idx_map_ac[k] for k in pick])
            bf = fit_species_tobit(ac.loc[rows_idx], mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt,
                                   fixed_ssa=S_ssa_zsm, x0_init=x0_ac, multi_start=False)
            bt = bf["theta"]
            bc = predict_3comp_L(np.array([-15.0, -20.0]), 10.0 ** bt[0], S_ssa_zsm, 10.0 ** bt[2],
                                 dust_kind=dk, T_mid=T_mid_opt, steep=steep_opt)
            all_n15.append(np.log10(bc["total"][0]))
            all_n20.append(np.log10(bc["total"][1]))
        conv_boot[f"3comp_{dk}"] = {}
        for B_n in (100, 250, 500, 1000):
            s15, s20 = all_n15[:B_n], all_n20[:B_n]
            conv_boot[f"3comp_{dk}"][str(B_n)] = {
                "n15_mean": round(float(np.mean(s15)), 4),
                "n15_ci_width": round(float(np.percentile(s15, 97.5) - np.percentile(s15, 2.5)), 4),
                "n20_mean": round(float(np.mean(s20)), 4),
                "n20_ci_width": round(float(np.percentile(s20, 97.5) - np.percentile(s20, 2.5)), 4),
            }
        print(f"  Bootstrap 3comp_{dk} B=1000: -15C={conv_boot[f'3comp_{dk}']['1000']['n15_mean']:+.4f} (CIw {conv_boot[f'3comp_{dk}']['1000']['n15_ci_width']:.4f}), -20C={conv_boot[f'3comp_{dk}']['1000']['n20_mean']:+.4f} (CIw {conv_boot[f'3comp_{dk}']['1000']['n20_ci_width']:.4f})")

    conv_tbin = {"3comp_U17": {}, "3comp_KF": {}}
    for w in (1, 2, 4):
        tmp = ac.copy()
        tmp["T_bin"] = (np.round(tmp["T_bin"] / w) * w).astype(float)
        if w > 1:
            agg_rows = []
            for (fid, st, se, tb), grp in tmp.groupby(["filter_id", "station", "season", "T_bin"]):
                n_med = float(np.median(grp["N_INP_L"].values))
                lod_med = float(np.median(grp["LOD_L"].values))
                if n_med > 0.0:
                    agg_rows.append((fid, st, se, tb, "ok", n_med, lod_med))
                else:
                    agg_rows.append((fid, st, se, tb, "left", 0.0, lod_med))
            tmp = pd.DataFrame(agg_rows, columns=["filter_id", "station", "season", "T_bin", "cens", "N_INP_L", "LOD_L"])
        for dk in ("U17", "KF"):
            fw = fit_species_tobit(tmp, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=S_ssa_zsm)
            pw = np.log10(pred_species(fw, np.array([-10.0, -15.0, -20.0]), T_mid=T_mid_opt, steep=steep_opt))
            conv_tbin[f"3comp_{dk}"][f"{w}K"] = {
                "n_rows": int(len(tmp)),
                "log10_N_-10C": round(float(pw[0]), 4),
                "log10_N_-15C": round(float(pw[1]), 4),
                "log10_N_-20C": round(float(pw[2]), 4),
            }
        print(f"  T-bin {w}K (n={len(tmp):4d}): U17(-20C)={conv_tbin['3comp_U17'][f'{w}K']['log10_N_-20C']:+.4f}  KF(-20C)={conv_tbin['3comp_KF'][f'{w}K']['log10_N_-20C']:+.4f}")

    dd_sens = {"3comp_U17": {}, "3comp_KF": {}}
    mam_sub = ac[ac["season"] == "MAM"]
    for dk in ("U17", "KF"):
        for dd_um in (0.5, 1.0, 2.0, 5.0):
            dd_m = dd_um * 1e-6
            fd = fit_species_tobit(mam_sub, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt,
                                   fixed_ssa=S_ssa_zsm, d_dust_m=dd_m)
            td = fd["theta"]
            c_e = predict_3comp_L(np.array([-20.0, -25.0, -30.0]), 10.0 ** td[0], S_ssa_zsm, 10.0 ** td[2],
                                  dust_kind=dk, d_dust_m=dd_m, T_mid=T_mid_opt, steep=steep_opt)
            dd_sens[f"3comp_{dk}"][f"{dd_um}um"] = {
                "nll": round(float(fd["nll"]), 3),
                "S_dust": round(float(10.0 ** td[0]), 5),
                "log10_N_-25C": round(float(np.log10(c_e["total"][1])), 3),
                "log10_N_-30C": round(float(np.log10(c_e["total"][2])), 3),
                "f_dust_-30C": round(float(c_e["dust"][2] / c_e["total"][2]), 3),
            }
        print(f"  d_d sens 3comp_{dk} (0.5..5.0 um): -25C=[{dd_sens[f'3comp_{dk}']['0.5um']['log10_N_-25C']:+.2f}, {dd_sens[f'3comp_{dk}']['5.0um']['log10_N_-25C']:+.2f}], -30C=[{dd_sens[f'3comp_{dk}']['0.5um']['log10_N_-30C']:+.2f}, {dd_sens[f'3comp_{dk}']['5.0um']['log10_N_-30C']:+.2f}]")

    # 10. Conditional CAO & background scenario predictions (-35 to 0 C)
    #     Export BOTH 3comp_U17 and 3comp_KF conditional scenarios, plus unconstrained free-fit reference!
    T_grid = np.arange(-35.0, 0.5, 1.0)
    pred_rows = []
    scenario_summary = {}
    for dk in ("U17", "KF"):
        mam_c = seasonal_fits[f"3comp_{dk}"]["Arctic_Coastal_MAM"]["conditional_fixed_ssa"]
        mam_fr = seasonal_fits[f"3comp_{dk}"]["Arctic_Coastal_MAM"]["unconstrained_free_fit"]
        djf_c = seasonal_fits[f"3comp_{dk}"]["Arctic_Coastal_DJF"]["conditional_fixed_ssa"]
        nm_c = seasonal_fits[f"3comp_{dk}"]["Antarctic_NM_ALL"]["conditional_fixed_ssa"]
        nm_fr = seasonal_fits[f"3comp_{dk}"]["Antarctic_NM_ALL"]["unconstrained_free_fit"]

        scens = {
            f"Arctic_bg_DJF_{dk}": (djf_c["S_dust_um2cm3"], djf_c["S_ssa_um2cm3"], djf_c["A_bio_L"], "conditional_S_SSA=9.22_obs_T:-23..-2C"),
            f"Arctic_bg_MAM_{dk}": (mam_c["S_dust_um2cm3"], mam_c["S_ssa_um2cm3"], mam_c["A_bio_L"], "conditional_S_SSA=9.22_obs_T:-23..-2C"),
            f"Arctic_bg_MAM_freeSSA_{dk}": (mam_fr["S_dust_um2cm3"], mam_fr["S_ssa_um2cm3"], mam_fr["A_bio_L"], "unconstrained_free_fit_obs_T:-23..-2C"),
            f"COMBLE_CAO_MAM_base_{dk}": (mam_c["S_dust_um2cm3"], S_ssa_cao_tot, mam_c["A_bio_L"], "conditional_PSD_ZSM+Williams2024_CAO_S_SSA=17.45"),
            f"COMBLE_CAO_MAM_strongwind_{dk}": (mam_c["S_dust_um2cm3"], S_ssa_cao_tot * (20.0 / 15.0) ** 3.41, mam_c["A_bio_L"], "conditional_illustrative_2.67x_Mode2+3_Jaegle2011_flux_ratio"),
            f"COMBLE_CAO_MAM_HLD_plume_5x_{dk}": (5.0 * mam_c["S_dust_um2cm3"], S_ssa_cao_tot, mam_c["A_bio_L"], "conditional_5x_dust_plume_S_SSA=17.45"),
            f"Antarctic_SO_bg_{dk}": (nm_c["S_dust_um2cm3"], nm_c["S_ssa_um2cm3"], nm_c["A_bio_L"], "conditional_illustrative_S_SSA=0.15_obs_T:-32..-4C"),
            f"Antarctic_SO_bg_freeSSA_{dk}": (nm_fr["S_dust_um2cm3"], nm_fr["S_ssa_um2cm3"], nm_fr["A_bio_L"], "unconstrained_free_fit_obs_T:-32..-4C"),
            f"Antarctic_SO_CAO_gale_{dk}": (nm_c["S_dust_um2cm3"], nm_c["S_ssa_um2cm3"] * 3.0, nm_c["A_bio_L"], "conditional_3x_SSA_SouthernOcean_CAO"),
        }
        for sname, (sd, ss, ab, tag) in scens.items():
            c = predict_3comp_L(T_grid, sd, ss, ab, dust_kind=dk, T_mid=T_mid_opt, steep=steep_opt)
            scenario_summary[sname] = {}
            for i, t in enumerate(T_grid):
                tot = max(float(c["total"][i]), 1e-30)
                is_extrap = bool(
                    (t < -23.0 and (("Arctic" in sname) or ("COMBLE" in sname)))
                    or (t < -30.0 and ("Antarctic" in sname))
                )
                pred_rows.append({
                    "scenario": sname,
                    "dust_model": f"3comp_{dk}",
                    "note": tag,
                    "T_C": float(t),
                    "extrapolated": is_extrap,
                    "N_dust_L": float(c["dust"][i]),
                    "N_ssa_L": float(c["ssa"][i]),
                    "N_bio_L": float(c["bio"][i]),
                    "N_total_L": tot,
                    "f_dust": float(c["dust"][i] / tot),
                    "f_ssa": float(c["ssa"][i] / tot),
                    "f_bio": float(c["bio"][i] / tot),
                })
                if int(t) in (-30, -25, -20, -15, -10):
                    scenario_summary[sname][str(int(t))] = {
                        "log10_N": round(float(np.log10(tot)), 2),
                        "f_dust": round(float(c["dust"][i] / tot), 3),
                        "f_ssa": round(float(c["ssa"][i] / tot), 3),
                        "f_bio": round(float(c["bio"][i] / tot), 3),
                    }
    df_pred = pd.DataFrame(pred_rows)
    df_pred.to_csv(os.path.join(DATA_DIR, "spectral_predictions.csv"), index=False)

    # Wilson (2015) consistency cross-check at -20 C
    n_m18_20 = S_ssa_zsm * UM2CM3_TO_M2L * ns_mccluskey2018_ssa(-20.0)
    pmoc_eq_ug_m3 = (n_m18_20 * 1000.0 / wilson2015_pmoa_per_g(-20.0)) * 1e6

    # -----------------------------------------------------------------------
    # 11. STEP 9: Sample-matched co-located aerosol constraints (all 3 domains)
    # -----------------------------------------------------------------------
    print("\n=== STEP 9: CO-LOCATED AEROSOL CONSTRAINTS (PS106, NEUMAYER III & ARCTIC COASTAL) ===")

    # 9a. PS106: 5-stage Berner impactor (PANGAEA.932569) matched to PS106 filters (PANGAEA.919194)
    df_bs = pd.read_csv(os.path.join(DATA_DIR, "ps106_berner_stages.csv"))
    df_pst = pd.read_csv(os.path.join(DATA_DIR, "ps106_filter_times.csv"))
    df_bs["da_mid"] = np.sqrt(df_bs["da_lo_um"] * df_bs["da_hi_um"])
    rho_ss_dry = 2.16
    d_dry_A = df_bs["da_mid"] / np.sqrt(rho_ss_dry)
    d_dry_B = df_bs["da_mid"] / (np.sqrt(1.18) * 1.8)  # ~75-80% RH impaction sensitivity
    df_bs["M_ss_na"] = 3.256 * df_bs["Na_ngm3"]
    df_bs["M_ss_sum"] = df_bs["Na_ngm3"] + df_bs["Cl_ngm3"] + df_bs["Mg_ngm3"] + 0.252 * df_bs["Na_ngm3"]
    df_bs["S_ssa_dry_A"] = 6e-3 * df_bs["M_ss_na"] / (rho_ss_dry * d_dry_A)
    df_bs["S_ssa_dry_B"] = 6e-3 * df_bs["M_ss_na"] / (rho_ss_dry * d_dry_B)
    df_bs["S_ssa_sum_A"] = 6e-3 * df_bs["M_ss_sum"] / (rho_ss_dry * d_dry_A)
    df_bs["S_ssa_coarse_gt042"] = np.where(df_bs["da_lo_um"] >= 0.42, df_bs["S_ssa_dry_A"], 0.0)
    df_bs["S_ssa_coarse_gt12"] = np.where(df_bs["da_lo_um"] >= 1.2, df_bs["S_ssa_dry_A"], 0.0)
    stage_r = df_bs["da_hi_um"] / df_bs["da_lo_um"]
    log_unif_ratio = (np.sqrt(stage_r) - 1.0 / np.sqrt(stage_r)) / np.log(stage_r)
    df_bs["M_ion_tot"] = (
        df_bs["Na_ngm3"] + df_bs["Cl_ngm3"] + df_bs["Mg_ngm3"] + df_bs["K_ngm3"]
        + df_bs["SO4_ngm3"] + df_bs["NO3_ngm3"] + df_bs["NH4_ngm3"] + df_bs["MSA_ngm3"]
    )
    df_bs["S_tot_ion_A"] = 6e-3 * df_bs["M_ion_tot"] / (1.8 * (df_bs["da_mid"] / np.sqrt(1.8)))
    df_bs["lat_mid"] = 0.5 * (df_bs["lat_start"] + df_bs["lat_end"])

    b_samp = df_bs.groupby(["t_start", "t_end"], as_index=False).agg(
        Na_ngm3=("Na_ngm3", "sum"),
        MSA_ngm3=("MSA_ngm3", "sum"),
        S_ssa_dry_A=("S_ssa_dry_A", "sum"),
        S_ssa_dry_B=("S_ssa_dry_B", "sum"),
        S_ssa_sum_A=("S_ssa_sum_A", "sum"),
        S_ssa_coarse_gt042=("S_ssa_coarse_gt042", "sum"),
        S_ssa_coarse_gt12=("S_ssa_coarse_gt12", "sum"),
        S_tot_ion_A=("S_tot_ion_A", "sum"),
        lat_mid=("lat_mid", "mean"),
    )
    b_ts = pd.to_datetime(b_samp["t_start"]).values
    b_te = pd.to_datetime(b_samp["t_end"]).values
    df_pst["ts"] = pd.to_datetime(df_pst["t_start"])
    df_pst["te"] = pd.to_datetime(df_pst["t_end"])

    ps_cov_rows = []
    for _, r in df_pst.iterrows():
        ov_s = np.maximum(b_ts, r["ts"].to_datetime64())
        ov_e = np.minimum(b_te, r["te"].to_datetime64())
        ov_sec = np.maximum((ov_e - ov_s).astype("timedelta64[s]").astype(float), 0.0)
        if ov_sec.sum() > 0:
            w = ov_sec / ov_sec.sum()
            ps_cov_rows.append({
                "filter_id": r["filter_id"],
                "S_ssa_dry_A": float(np.sum(w * b_samp["S_ssa_dry_A"].values)),
                "S_ssa_dry_B": float(np.sum(w * b_samp["S_ssa_dry_B"].values)),
                "S_tot_ion_A": float(np.sum(w * b_samp["S_tot_ion_A"].values)),
                "Na_ngm3": float(np.sum(w * b_samp["Na_ngm3"].values)),
                "MSA_ngm3": float(np.sum(w * b_samp["MSA_ngm3"].values)),
                "lat_berner": float(np.sum(w * b_samp["lat_mid"].values)),
            })
    df_ps_cov = pd.DataFrame(ps_cov_rows)
    ps_m = ps.merge(df_ps_cov, on="filter_id", how="inner").reset_index(drop=True)
    u_ps = ps_m.drop_duplicates("filter_id")

    def fit_sample_matched_ssa(df_sub, s_col, dk):
        T, y, lod, rlim, cens = encode_obs(df_sub)
        S_vec = df_sub[s_col].values.astype(float)
        bd = dust_basis_L(T, dust_kind=dk)
        bs = S_vec * _sat_basis(ns_mccluskey2018_ssa(T), D_SSA_EFF_M)
        bb = phi_bio_sigmoid(T, T_mid=T_mid_opt, steep=steep_opt)
        bnds = [(-8.0, 5.0), (-8.0, 1.0), (0.15, 2.0)]

        def obj(th):
            tot = (10.0 ** th[0]) * bd + bs + (10.0 ** th[1]) * bb
            return tobit_nll(np.log10(np.maximum(tot, 1e-18)), th[2], y, lod, cens, rlim) + 1e-4 * (th[0] ** 2 + th[1] ** 2)

        best = None
        for xi in ([-1.5, -3.0, 0.6], [-4.5, -5.0, 0.75]):
            res = minimize(obj, xi, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-10, "maxiter": 350})
            if best is None or res.fun < best.fun:
                best = res
        th = best.x
        pred_all = (10.0 ** th[0]) * bd + bs + (10.0 ** th[1]) * bb
        pure_nll = tobit_nll(np.log10(np.maximum(pred_all, 1e-18)), th[2], y, lod, cens, rlim)
        T20 = np.array([-20.0])
        nd20 = (10.0 ** th[0]) * dust_basis_L(T20, dust_kind=dk)[0]
        ns20 = float(np.median(df_sub.drop_duplicates("filter_id")[s_col])) * _sat_basis(ns_mccluskey2018_ssa(T20), D_SSA_EFF_M)[0]
        nb20 = (10.0 ** th[1]) * phi_bio_sigmoid(T20, T_mid=T_mid_opt, steep=steep_opt)[0]
        nt20 = nd20 + ns20 + nb20
        return {
            "theta": th.tolist(),
            "nll": float(pure_nll),
            "S_dust_um2cm3": float(f"{10.0**th[0]:.6g}"),
            "A_bio_L": float(f"{10.0**th[1]:.6g}"),
            "eval_in": eval_metrics(df_sub, pred_all),
            "med_fracs_-20C": {
                "dust": round(float(nd20 / nt20), 3),
                "ssa": round(float(ns20 / nt20), 3),
                "bio": round(float(nb20 / nt20), 3),
            },
        }

    # PS106 -20 C direct M18 check + raw & latitude-controlled partial Spearman correlations
    ps_s20 = ps_m[(ps_m["T_bin"] == -20) & (ps_m["cens"] == "ok")].copy()
    rx = ps_s20["S_ssa_dry_A"].rank().values
    ry = np.log10(ps_s20["N_INP_L"]).rank().values
    rz = ps_s20["lat_berner"].rank().values
    rx_res = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ry_res = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    r_raw_s, p_raw_s = spearmanr(ps_s20["S_ssa_dry_A"], np.log10(ps_s20["N_INP_L"]))
    r_raw_lat, p_raw_lat = spearmanr(ps_s20["lat_berner"], np.log10(ps_s20["N_INP_L"]))
    r_slat, _ = spearmanr(ps_s20["S_ssa_dry_A"], ps_s20["lat_berner"])
    r_part_s, p_part_s = spearmanr(rx_res, ry_res)

    n_obs20_ps = float(np.median(ps_s20["N_INP_L"]))
    m18_20_A = float(np.median(ps_s20["S_ssa_dry_A"]) * _sat_basis(ns_mccluskey2018_ssa(-20.0), D_SSA_EFF_M))
    m18_20_B = float(np.median(ps_s20["S_ssa_dry_B"]) * _sat_basis(ns_mccluskey2018_ssa(-20.0), D_SSA_EFF_M))

    ps_matched_fits = {}
    for dk in ("U17", "KF"):
        ff_m = fit_species_tobit(ps_m, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
        for s_col in ("S_ssa_dry_A", "S_ssa_dry_B"):
            rf = fit_sample_matched_ssa(ps_m, s_col, dk)
            rf["two_delta_nll_vs_free"] = round(float(2.0 * (rf["nll"] - ff_m["nll"])), 2)
            ps_matched_fits[f"3comp_{dk}_{s_col}"] = rf

    # 5-fold CV on the 179 matched PS106 filters comparing sample-matched S_SSA(i) vs baselines
    fids_psm = np.array(sorted(ps_m["filter_id"].unique()))
    rng_psm = np.random.default_rng(117)
    rng_psm.shuffle(fids_psm)
    ps_m["fold"] = ps_m["filter_id"].map({fid: i % 5 for i, fid in enumerate(fids_psm)})
    ps_matched_cv = {}
    for label, kind, spec in [
        ("Tobit_quad_T", "poly", 2),
        ("Tobit_cubic_T", "poly", 3),
        ("Dust_Herbert2025_opt", "species", "Dust_Herbert2025_opt"),
        ("3comp_U17_matched_dryA", "matched", ("U17", "S_ssa_dry_A")),
        ("3comp_U17_matched_rhB", "matched", ("U17", "S_ssa_dry_B")),
        ("3comp_KF_matched_dryA", "matched", ("KF", "S_ssa_dry_A")),
    ]:
        preds = np.zeros(len(ps_m))
        for f in range(5):
            tr, te = ps_m[ps_m["fold"] != f], ps_m[ps_m["fold"] == f]
            T_te = te["T_bin"].values.astype(float)
            if kind == "poly":
                ft = fit_poly_tobit(tr, spec)
                preds[ps_m["fold"] == f] = pred_poly_tobit(ft, T_te)
            elif kind == "species":
                ft = fit_species_tobit(tr, mode=spec, T_mid=T_mid_opt, steep=steep_opt)
                preds[ps_m["fold"] == f] = pred_species(ft, T_te, T_mid=T_mid_opt, steep=steep_opt)
            else:
                dk, scol = spec
                rf = fit_sample_matched_ssa(tr, scol, dk)
                th = rf["theta"]
                preds[ps_m["fold"] == f] = (
                    (10.0 ** th[0]) * dust_basis_L(T_te, dust_kind=dk)
                    + te[scol].values * _sat_basis(ns_mccluskey2018_ssa(T_te), D_SSA_EFF_M)
                    + (10.0 ** th[1]) * phi_bio_sigmoid(T_te, T_mid=T_mid_opt, steep=steep_opt)
                )
        ps_matched_cv[label] = eval_metrics(ps_m, preds)

    ps106_colocated = {
        "n_matched_filters": int(len(u_ps)),
        "n_total_filters": int(ps["filter_id"].nunique()),
        "S_ssa_dry_A_um2cm3": {
            "median": round(float(u_ps["S_ssa_dry_A"].median()), 3),
            "mean": round(float(u_ps["S_ssa_dry_A"].mean()), 3),
            "IQR": [round(float(np.percentile(u_ps["S_ssa_dry_A"], 25)), 3),
                    round(float(np.percentile(u_ps["S_ssa_dry_A"], 75)), 3)],
            "max": round(float(u_ps["S_ssa_dry_A"].max()), 3),
        },
        "S_ssa_dry_B_rh75_um2cm3": {
            "median": round(float(u_ps["S_ssa_dry_B"].median()), 3),
            "mean": round(float(u_ps["S_ssa_dry_B"].mean()), 3),
            "IQR": [round(float(np.percentile(u_ps["S_ssa_dry_B"], 25)), 3),
                    round(float(np.percentile(u_ps["S_ssa_dry_B"], 75)), 3)],
            "max": round(float(u_ps["S_ssa_dry_B"].max()), 3),
        },
        "S_tot_ion_A_um2cm3": {
            "median": round(float(u_ps["S_tot_ion_A"].median()), 3),
            "IQR": [round(float(np.percentile(u_ps["S_tot_ion_A"], 25)), 3),
                    round(float(np.percentile(u_ps["S_tot_ion_A"], 75)), 3)],
        },
        "berner_sensitivity_checks": {
            "sample_median_S_sum_Cl_depleted_um2cm3": round(float(b_samp["S_ssa_sum_A"].median()), 3),
            "sample_median_S_coarse_gt042_um2cm3": round(float(b_samp["S_ssa_coarse_gt042"].median()), 3),
            "sample_median_S_coarse_gt12_um2cm3": round(float(b_samp["S_ssa_coarse_gt12"].median()), 3),
            "log_uniform_vs_midpoint_ratio_range": [round(float(log_unif_ratio.min()), 4),
                                                    round(float(log_unif_ratio.max()), 4)],
        },
        "M18_direct_frac_of_obs_-20C": {
            "dry_A_pct": round(100.0 * m18_20_A / n_obs20_ps, 2),
            "rh75_B_pct": round(100.0 * m18_20_B / n_obs20_ps, 2),
        },
        "correlations_-20C": {
            "n_ok": int(len(ps_s20)),
            "spearman_N20_Sssa_raw": round(float(r_raw_s), 3),
            "p_N20_Sssa_raw": float(f"{p_raw_s:.3e}"),
            "spearman_N20_lat": round(float(r_raw_lat), 3),
            "p_N20_lat": float(f"{p_raw_lat:.3e}"),
            "spearman_Sssa_lat": round(float(r_slat), 3),
            "spearman_N20_Sssa_partial_given_lat": round(float(r_part_s), 3),
            "p_partial_given_lat": round(float(p_part_s), 4),
        },
        "sample_matched_fits": ps_matched_fits,
        "cv_5fold_179_matched": ps_matched_cv,
    }
    print(f"  PS106 ({len(u_ps)}/181 matched): S_ssa_dry_A med={ps106_colocated['S_ssa_dry_A_um2cm3']['median']:.2f} (B={ps106_colocated['S_ssa_dry_B_rh75_um2cm3']['median']:.2f}) um^2 cm^-3; M18 accounts for {ps106_colocated['M18_direct_frac_of_obs_-20C']['dry_A_pct']:.1f}-{ps106_colocated['M18_direct_frac_of_obs_-20C']['rh75_B_pct']:.1f}% at -20C")
    print(f"    PS106 -20C corr: raw r(S_ssa)={r_raw_s:+.3f} (p={p_raw_s:.2e}), r(lat)={r_raw_lat:+.3f} (p={p_raw_lat:.2e}) -> partial r(S_ssa|lat)={r_part_s:+.3f} (p={p_part_s:.3f})")
    print(f"    PS106 matched CV (n=179): U17_dryA={ps_matched_cv['3comp_U17_matched_dryA']['rmse_log10']:.4f}, Quad={ps_matched_cv['Tobit_quad_T']['rmse_log10']:.4f}, Cubic={ps_matched_cv['Tobit_cubic_T']['rmse_log10']:.4f}, H25={ps_matched_cv['Dust_Herbert2025_opt']['rmse_log10']:.4f}")

    # 9b. Neumayer III: 2017 LAS-ion/neph calibration (PANGAEA.899430/893176) applied to 38/38 matched 2019-2021 INP filters
    df_las17 = pd.read_csv(os.path.join(DATA_DIR, "neumayer_2017_las_daily.csv"))
    df_nm_cov = pd.read_csv(os.path.join(DATA_DIR, "neumayer_matched_aerosol.csv"))
    df_las17["M_ss_ug"] = 3.256 * df_las17["Na_ngm3"] / 1000.0
    df_las17["M_chem_ng"] = 3.256 * df_las17["Na_ngm3"] + df_las17["SO4_ngm3"].fillna(0.0) + df_las17["MSA_ngm3"].fillna(0.0)
    df_las17["M_las_tot_ng"] = df_las17["V_tot_um3cm3"] * rho_ss_dry * 1e3
    df_las17["M_las_gt250_ng"] = df_las17["V_gt250_um3cm3"] * rho_ss_dry * 1e3
    w17 = df_las17[df_las17["month"].isin([5, 6, 7, 8, 9])].copy()
    r_tot_cal = float((w17["S_tot_um2cm3"] / w17["M_ss_ug"]).median())
    r_250_cal = float((w17["S_gt250_um2cm3"] / w17["M_ss_ug"]).median())
    r_500_cal = float((w17["S_gt500_um2cm3"] / w17["M_ss_ug"]).median())
    n17_ok = df_las17.dropna(subset=["scgreen_Mm1"])
    n17_ok = n17_ok[n17_ok["scgreen_Mm1"] > 0.05]
    k_neph_tot = float((n17_ok["S_tot_um2cm3"] / n17_ok["scgreen_Mm1"]).median())
    k_neph_250 = float((n17_ok["S_gt250_um2cm3"] / n17_ok["scgreen_Mm1"]).median())

    df_nm_cov["M_ss_ug"] = 3.256 * df_nm_cov["Na_ngm3"] / 1000.0
    df_nm_cov["S_ssa_tot"] = df_nm_cov["M_ss_ug"] * r_tot_cal
    df_nm_cov["S_ssa_gt250"] = df_nm_cov["M_ss_ug"] * r_250_cal
    df_nm_cov["S_ssa_gt500"] = df_nm_cov["M_ss_ug"] * r_500_cal
    df_nm_cov["S_neph_tot"] = df_nm_cov["scgreen_Mm1"] * k_neph_tot
    df_nm_cov["S_neph_gt250"] = df_nm_cov["scgreen_Mm1"] * k_neph_250
    nm_m = nm.merge(df_nm_cov, on="filter_id", how="inner").reset_index(drop=True)

    nm_m18_tests = {}
    T_nm = nm_m["T_bin"].values.astype(float)
    ff_nm_u17 = fit_species_tobit(nm_m, mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
    ff_nm_kf = fit_species_tobit(nm_m, mode="3comp_KF", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
    nm_s20 = nm_m[(nm_m["T_bin"] == -20) & (nm_m["cens"] == "ok")]
    obs20_nm = float(np.median(nm_s20["N_INP_L"]))

    for s_col in ("S_ssa_gt500", "S_ssa_gt250", "S_ssa_tot"):
        p_m18 = nm_m[s_col].values * _sat_basis(ns_mccluskey2018_ssa(T_nm), D_SSA_EFF_M)
        m18_20 = float(np.median(nm_s20[s_col]) * _sat_basis(ns_mccluskey2018_ssa(-20.0), D_SSA_EFF_M))
        rf_u = fit_sample_matched_ssa(nm_m, s_col, "U17")
        rf_k = fit_sample_matched_ssa(nm_m, s_col, "KF")
        nm_m18_tests[s_col] = {
            "median_S_um2cm3": round(float(df_nm_cov[s_col].median()), 3),
            "IQR_S_um2cm3": [round(float(np.percentile(df_nm_cov[s_col], 25)), 3),
                             round(float(np.percentile(df_nm_cov[s_col], 75)), 3)],
            "M18_alone_eval": eval_metrics(nm_m, p_m18),
            "M18_overpred_-20C_dex": round(float(np.log10(m18_20 / obs20_nm)), 3),
            "3comp_U17_2dNLL_vs_free": round(float(2.0 * (rf_u["nll"] - ff_nm_u17["nll"])), 2),
            "3comp_KF_2dNLL_vs_free": round(float(2.0 * (rf_k["nll"] - ff_nm_kf["nll"])), 2),
            "3comp_U17_MBE_dex": rf_u["eval_in"]["mbe_log10"],
            "3comp_KF_MBE_dex": rf_k["eval_in"]["mbe_log10"],
        }

    # Check filter-level correlations of Neumayer N_INP(-20C, -25C) with Na+, nss-Ca2+, MSA
    nm_corrs = {}
    for tc in (-15, -20, -25):
        st_df = nm_m[(nm_m["T_bin"] == tc) & (nm_m["cens"] == "ok")]
        row_c = {"n_ok": int(len(st_df))}
        for cname in ("Na_ngm3", "nss_Ca_ngm3", "MSA_ngm3"):
            sub_v = st_df[["N_INP_L", cname]].dropna()
            if len(sub_v) >= 8 and sub_v[cname].nunique() > 1:
                rv, pv = spearmanr(np.log10(sub_v["N_INP_L"]), sub_v[cname])
                row_c[f"r_{cname}"] = round(float(rv), 3)
                row_c[f"p_{cname}"] = round(float(pv), 3)
        nm_corrs[str(tc)] = row_c

    # Seasonal breakdown of Neumayer III matched Na+, MSA, S_SSA, and McCluskey overprediction
    nm_seasonal_m18 = {}
    for se in ("DJF", "MAM", "JJA", "SON"):
        sub_s = nm_m[nm_m["season"] == se]
        u_s = sub_s.drop_duplicates("filter_id")
        T_s = sub_s["T_bin"].values.astype(float)
        p250 = sub_s["S_ssa_gt250"].values * _sat_basis(ns_mccluskey2018_ssa(T_s), D_SSA_EFF_M)
        ptot = sub_s["S_ssa_tot"].values * _sat_basis(ns_mccluskey2018_ssa(T_s), D_SSA_EFF_M)
        m250 = eval_metrics(sub_s, p250)
        mtot = eval_metrics(sub_s, ptot)
        s20_s = sub_s[(sub_s["T_bin"] == -20) & (sub_s["cens"] == "ok")]
        o20 = float(np.log10(s20_s["N_INP_L"].median())) if len(s20_s) else np.nan
        m18_20_s = float(np.log10(u_s["S_ssa_gt250"].median() * _sat_basis(ns_mccluskey2018_ssa(-20.0), D_SSA_EFF_M)))
        nm_seasonal_m18[se] = {
            "n_filters": int(len(u_s)),
            "Na_median_ngm3": round(float(u_s["Na_ngm3"].median()), 1),
            "MSA_median_ngm3": round(float(u_s["MSA_ngm3"].median()), 1),
            "S_ssa_gt250_median": round(float(u_s["S_ssa_gt250"].median()), 2),
            "S_ssa_tot_median": round(float(u_s["S_ssa_tot"].median()), 2),
            "M18_gt250_allT_MBE_dex": round(float(m250["mbe_log10"]), 3),
            "M18_tot_allT_MBE_dex": round(float(mtot["mbe_log10"]), 3),
            "obs_med_log10N_-20C": round(o20, 2) if np.isfinite(o20) else None,
            "M18_gt250_log10N_-20C": round(m18_20_s, 2),
            "M18_gt250_overpred_-20C_dex": round(m18_20_s - o20, 2) if np.isfinite(o20) else None,
        }

    nm_colocated = {
        "n_matched_filters": int(len(df_nm_cov)),
        "calibration_2017_LAS": {
            "n_paired_days": int(len(df_las17)),
            "n_winter_MJJAS_days": int(len(w17)),
            "mass_closure_ratio_tot": round(float((df_las17["M_las_tot_ng"] / df_las17["M_chem_ng"]).median()), 3),
            "mass_closure_ratio_gt250_vs_ss": round(float((df_las17["M_las_gt250_ng"] / (3.256 * df_las17["Na_ngm3"])).median()), 3),
            "winter_spearman_Na_Stot": round(float(spearmanr(w17["Na_ngm3"], w17["S_tot_um2cm3"]).statistic), 3),
            "winter_spearman_Na_Sgt250": round(float(spearmanr(w17["Na_ngm3"], w17["S_gt250_um2cm3"]).statistic), 3),
            "winter_S_per_Mss_tot": round(r_tot_cal, 3),
            "winter_S_per_Mss_gt250": round(r_250_cal, 3),
            "winter_S_per_Mss_gt500": round(r_500_cal, 3),
            "neph_spearman_Sgt250": round(float(spearmanr(n17_ok["scgreen_Mm1"], n17_ok["S_gt250_um2cm3"]).statistic), 3),
            "neph_Sgt250_per_Mm1": round(k_neph_250, 3),
        },
        "matched_2019_2021_summary": {
            "Na_ngm3_median": round(float(df_nm_cov["Na_ngm3"].median()), 2),
            "Na_ngm3_IQR": [round(float(np.percentile(df_nm_cov["Na_ngm3"], 25)), 2),
                            round(float(np.percentile(df_nm_cov["Na_ngm3"], 75)), 2)],
            "S_neph_gt250_median": round(float(df_nm_cov["S_neph_gt250"].median()), 3),
            "S_neph_gt250_IQR": [round(float(np.percentile(df_nm_cov["S_neph_gt250"], 25)), 3),
                                 round(float(np.percentile(df_nm_cov["S_neph_gt250"], 75)), 3)],
            "implied_alpha_M18_U17free_vs_Sgt250": round(float((10.0 ** ff_nm_u17["theta"][1]) / df_nm_cov["S_ssa_gt250"].median()), 3),
            "implied_alpha_M18_U17free_vs_Stot": round(float((10.0 ** ff_nm_u17["theta"][1]) / df_nm_cov["S_ssa_tot"].median()), 3),
        },
        "M18_overprediction_tests": nm_m18_tests,
        "seasonal_M18_breakdown": nm_seasonal_m18,
        "ion_correlations": nm_corrs,
    }
    print(f"  Neumayer III ({len(df_nm_cov)}/38 matched): Na+ med={nm_colocated['matched_2019_2021_summary']['Na_ngm3_median']:.1f} ng/m^3 -> S_ssa(>=250nm)={nm_m18_tests['S_ssa_gt250']['median_S_um2cm3']:.2f} (neph cross-check {nm_colocated['matched_2019_2021_summary']['S_neph_gt250_median']:.2f}), S_tot={nm_m18_tests['S_ssa_tot']['median_S_um2cm3']:.2f} um^2 cm^-3")
    print(f"    M18(S_gt250) alone: MBE={nm_m18_tests['S_ssa_gt250']['M18_alone_eval']['mbe_log10']:+.3f} dex (-20C {nm_m18_tests['S_ssa_gt250']['M18_overpred_-20C_dex']:+.2f} dex), 2dNLL=+{nm_m18_tests['S_ssa_gt250']['3comp_U17_2dNLL_vs_free']:.1f}/+{nm_m18_tests['S_ssa_gt250']['3comp_KF_2dNLL_vs_free']:.1f}; implied alpha_M18={nm_colocated['matched_2019_2021_summary']['implied_alpha_M18_U17free_vs_Sgt250']:.2f} (gt250) / {nm_colocated['matched_2019_2021_summary']['implied_alpha_M18_U17free_vs_Stot']:.2f} (tot)")

    # 9c. Arctic Coastal: Freud et al. (2017) pan-Arctic hourly dry 20-500 nm PSDs at all 4 Wex (2019) stations
    df_fr_st = pd.read_csv(os.path.join(DATA_DIR, "arctic_coastal_freud_stations.csv"))
    df_fr_m = pd.read_csv(os.path.join(DATA_DIR, "arctic_coastal_freud_matched.csv"))
    st_freud_summary = {}
    for st in ("Alert", "NyAlesund", "Utqiagvik", "Villum"):
        sub_s = df_fr_st[df_fr_st["station"] == st]
        row_all = sub_s[sub_s["season"] == "ALL"].iloc[0]
        seas_d = {}
        for se in ("DJF", "MAM", "JJA", "SON"):
            rs = sub_s[sub_s["season"] == se].iloc[0]
            seas_d[se] = {
                "n_hr": int(rs["n_hr"]),
                "S_tot_med": round(float(rs["S_tot_med_um2_cm3"]), 2),
                "S_tot_IQR": [round(float(rs["S_tot_q25_um2_cm3"]), 2), round(float(rs["S_tot_q75_um2_cm3"]), 2)],
                "S_tot_p90": round(float(rs["S_tot_p90_um2_cm3"]), 2),
                "S_250_med": round(float(rs["S_250_med_um2_cm3"]), 2),
            }
        st_freud_summary[st] = {
            "doi": str(row_all["doi"]),
            "n_hr_total": int(row_all["n_hr"]),
            "N_to_CP_ratio_med": round(float(row_all["N_to_CP_ratio_med"]), 4),
            "annual_S_tot_med": round(float(row_all["S_tot_med_um2_cm3"]), 2),
            "annual_S_tot_IQR": [round(float(row_all["S_tot_q25_um2_cm3"]), 2), round(float(row_all["S_tot_q75_um2_cm3"]), 2)],
            "annual_S_tot_p95": round(float(row_all["S_tot_p95_um2_cm3"]), 2),
            "annual_S_250_med": round(float(row_all["S_250_med_um2_cm3"]), 2),
            "seasonal": seas_d,
        }

    # Exact time-matched subset (>=24 h overlap)
    ov24 = df_fr_m[df_fr_m["n_hr_overlap"] >= 24].copy()
    ac_fr = ac.merge(df_fr_m[["filter_id", "n_hr_overlap", "S_tot_mean_um2_cm3", "S_250_mean_um2_cm3", "clim_S_tot_med_um2_cm3"]],
                     on="filter_id", how="left")
    ac_fr_corrs = {}
    for tc in (-15, -18, -20):
        sub_t = ac_fr[(ac_fr["T_bin"] == tc) & (ac_fr["cens"] == "ok") & (ac_fr["n_hr_overlap"] >= 24)].dropna(subset=["S_tot_mean_um2_cm3"])
        entry = {"n_filters_ge24h": int(len(sub_t))}
        if len(sub_t) >= 5:
            rp_f, pp_f = pearsonr(np.log10(sub_t["N_INP_L"]), np.log10(sub_t["S_tot_mean_um2_cm3"]))
            rs_f, ps_f = spearmanr(np.log10(sub_t["N_INP_L"]), sub_t["S_tot_mean_um2_cm3"])
            entry["pearson_logN_logS"] = round(float(rp_f), 3)
            entry["p_pearson"] = float(f"{pp_f:.3e}")
            entry["spearman_rho"] = round(float(rs_f), 3)
            entry["p_spearman"] = float(f"{ps_f:.3e}")
            by_st = {}
            for st in ("NyAlesund", "Utqiagvik"):
                gs = sub_t[sub_t["station"] == st]
                if len(gs) >= 5:
                    rps, pps = pearsonr(np.log10(gs["N_INP_L"]), np.log10(gs["S_tot_mean_um2_cm3"]))
                    rss, pss = spearmanr(np.log10(gs["N_INP_L"]), gs["S_tot_mean_um2_cm3"])
                    by_st[st] = {
                        "n": int(len(gs)),
                        "pearson_logN_logS": round(float(rps), 3),
                        "p_pearson": round(float(pps), 4),
                        "spearman_rho": round(float(rss), 3),
                        "p_spearman": round(float(pss), 4),
                    }
            entry["by_station"] = by_st
        # Also all-103 seasonal-climatology correlation
        sub_c = ac_fr[(ac_fr["T_bin"] == tc) & (ac_fr["cens"] == "ok")].dropna(subset=["clim_S_tot_med_um2_cm3"])
        if len(sub_c) >= 10:
            rc, pc = pearsonr(np.log10(sub_c["N_INP_L"]), np.log10(sub_c["clim_S_tot_med_um2_cm3"]))
            rsc, psc = spearmanr(np.log10(sub_c["N_INP_L"]), sub_c["clim_S_tot_med_um2_cm3"])
            entry["all4_clim_n"] = int(len(sub_c))
            entry["all4_clim_pearson"] = round(float(rc), 3)
            entry["all4_clim_p_pearson"] = float(f"{pc:.3e}")
            entry["all4_clim_spearman"] = round(float(rsc), 3)
            entry["all4_clim_p_spearman"] = float(f"{psc:.3e}")
        ac_fr_corrs[str(tc)] = entry

    # Compare unconstrained Arctic Coastal free-fit S_SSA (pooled + seasonal) to Freud total dry submicron S_tot (20-500 nm)
    ac_free_vs_freud = {}
    for sea in ("ALL", "DJF", "MAM", "JJA", "SON"):
        sub_ac = ac if sea == "ALL" else ac[ac["season"] == sea]
        rf_u = fit_species_tobit(sub_ac, mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
        rf_k = fit_species_tobit(sub_ac, mode="3comp_KF", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
        s_free_u = float(10.0 ** rf_u["theta"][1])
        s_free_k = float(10.0 ** rf_k["theta"][1])
        st_meds = [float(df_fr_st[(df_fr_st["station"] == st) & (df_fr_st["season"] == sea)].iloc[0]["S_tot_med_um2_cm3"])
                   for st in ("Alert", "NyAlesund", "Utqiagvik", "Villum")]
        ac_free_vs_freud[sea] = {
            "n_filters": int(sub_ac["filter_id"].nunique()),
            "free_S_ssa_U17": round(s_free_u, 2),
            "free_S_ssa_KF": round(s_free_k, 2),
            "freud_station_S_tot_med_range": [round(min(st_meds), 2), round(max(st_meds), 2)],
            "ratio_free_to_freud_S_tot": [round(s_free_u / max(st_meds), 1), round(s_free_u / min(st_meds), 1)],
        }

    # Conditional 3comp_U17 & 3comp_KF shares evaluated at Freud station annual median bounds (6.42 and 18.16 um^2/cm^3)
    freud_bound_fits = {}
    ff_ac_u = fit_species_tobit(ac, mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
    ff_ac_k = fit_species_tobit(ac, mode="3comp_KF", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
    for label_b, s_b in [("Alert_med_6.42", 6.42), ("Utqiagvik_med_18.16", 18.16)]:
        freud_bound_fits[label_b] = {}
        for dk, ff_ref in [("U17", ff_ac_u), ("KF", ff_ac_k)]:
            rb = fit_species_tobit(ac, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=s_b)
            _, fr_b = _fractions_dict(10.0 ** rb["theta"][0], s_b, 10.0 ** rb["theta"][2], dk, [-20.0], T_mid_opt, steep_opt)
            freud_bound_fits[label_b][f"3comp_{dk}"] = {
                "S_ssa_um2cm3": s_b,
                "two_delta_nll_vs_free": round(float(2.0 * (rb["nll"] - ff_ref["nll"])), 2),
                "fracs_-20C": fr_b["-20"],
            }

    ac_colocated = {
        "total_freud_hours_4stations": int(df_fr_st[df_fr_st["season"] == "ALL"]["n_hr"].sum()),
        "n_wex_filters_total": int(len(df_fr_m)),
        "n_wex_filters_time_matched_ge24h": int(len(ov24)),
        "time_matched_counts_by_station": {k: int(v) for k, v in ov24["station"].value_counts().sort_index().items()},
        "time_matched_S_tot_20_500nm_um2cm3": {
            "median": round(float(ov24["S_tot_mean_um2_cm3"].median()), 2),
            "IQR": [round(float(ov24["S_tot_mean_um2_cm3"].quantile(0.25)), 2),
                    round(float(ov24["S_tot_mean_um2_cm3"].quantile(0.75)), 2)],
            "max": round(float(ov24["S_tot_mean_um2_cm3"].max()), 2),
            "S_250_500nm_median": round(float(ov24["S_250_mean_um2_cm3"].median()), 2),
        },
        "stations_freud_20_500nm": st_freud_summary,
        "free_fit_vs_freud_total_submicron": ac_free_vs_freud,
        "correlations_N_INP_vs_S_tot": ac_fr_corrs,
        "conditional_fits_at_freud_station_medians": freud_bound_fits,
    }
    print(f"  Arctic Coastal Freud (2017) ({ac_colocated['total_freud_hours_4stations']} hr across 4 Wex stations, {len(ov24)} exact >=24h filters):")
    print(f"    Annual station S_tot (20-500 nm, all species): 6.42-18.16 um^2/cm^3 (JJA 3.06-7.39, SON 2.98-8.88); 20 matched filters med={ac_colocated['time_matched_S_tot_20_500nm_um2cm3']['median']:.2f} (max {ac_colocated['time_matched_S_tot_20_500nm_um2cm3']['max']:.2f})")
    print(f"    Free-fit S_SSA = {ac_free_vs_freud['ALL']['free_S_ssa_U17']:.1f} pooled ({ac_free_vs_freud['JJA']['free_S_ssa_U17']:.1f} JJA, {ac_free_vs_freud['SON']['free_S_ssa_U17']:.1f} SON) -> {ac_free_vs_freud['ALL']['ratio_free_to_freud_S_tot'][0]:.1f}-{ac_free_vs_freud['ALL']['ratio_free_to_freud_S_tot'][1]:.1f}x annual ({ac_free_vs_freud['JJA']['ratio_free_to_freud_S_tot'][0]:.1f}-{ac_free_vs_freud['JJA']['ratio_free_to_freud_S_tot'][1]:.1f}x JJA) total submicron S_tot!")
    print(f"    Matched filter corr (-15C, n={ac_fr_corrs['-15']['n_filters_ge24h']}): r={ac_fr_corrs['-15']['pearson_logN_logS']:+.3f} (p={ac_fr_corrs['-15']['p_pearson']:.2e}), rho={ac_fr_corrs['-15']['spearman_rho']:+.3f}; (-18C, n={ac_fr_corrs['-18']['n_filters_ge24h']}): r={ac_fr_corrs['-18']['pearson_logN_logS']:+.3f}")

    # 9d. Arctic Coastal: Independent bulk/coarse Na+ (EBAS TSP/filter_3pack + NOAA PMEL PM10 sub1+super1)
    #     and Zeppelin 2024 dry TSI 3321 APS (0.50-10 um) closing the >500 nm coarse-mode bound!
    df_na_st = pd.read_csv(os.path.join(DATA_DIR, "arctic_coastal_sodium_stations.csv"))
    df_na_m = pd.read_csv(os.path.join(DATA_DIR, "arctic_coastal_sodium_matched.csv"))
    df_aps = pd.read_csv(os.path.join(DATA_DIR, "zeppelin_2024_aps_daily.csv"))

    # Exact distribution-free geometric ceiling for spherical dry sea salt with D_p >= 0.50 um:
    # S_ss(>=0.50 um) <= 6 * M_ss / (rho_ss * 0.50 um) = 5.5556 * M_ss = 18.0889 * [Na+] [um^2 cm^-3 per ug m^-3 Na+]
    # Non-spherical cubic NaCl crystal factor: (6/pi)^(1/3) = 1.24070.
    k_coarse_max_na = 6.0 * 3.256 / (rho_ss_dry * 0.50)
    cubic_shape_factor = float((6.0 / np.pi) ** (1.0 / 3.0))

    # Multi-year station sodium + combined submicron+coarse hard upper bounds
    na_station_bounds = {}
    for st in ("Alert", "NyAlesund", "Utqiagvik", "Villum"):
        sub_na = df_na_st[df_na_st["station"] == st]
        sub_fr = df_fr_st[df_fr_st["station"] == st]
        row_a = sub_na[sub_na["season"] == "ALL"].iloc[0]
        seas_b = {}
        for se in ("ALL", "DJF", "MAM", "JJA", "SON"):
            rn = sub_na[sub_na["season"] == se].iloc[0]
            rf = sub_fr[sub_fr["season"] == se].iloc[0]
            na_med = float(rn["Na_med_ugm3"])
            na_p90 = float(rn["Na_p90_ugm3"])
            s_sub_med = float(rf["S_tot_med_um2_cm3"])
            s_sub_p90 = float(rf["S_tot_p90_um2_cm3"])
            s_cmax = na_med * k_coarse_max_na
            s_cmax_cub = s_cmax * cubic_shape_factor
            s_hard = s_sub_med + s_cmax
            s_hard_cub = s_sub_med + s_cmax_cub
            s_hard_p90 = s_sub_p90 + na_p90 * k_coarse_max_na
            s_emp_tot = na_med * 3.256 * r_tot_cal
            s_free_u = ac_free_vs_freud[se]["free_S_ssa_U17"]
            seas_b[se] = {
                "n_samples": int(rn["n_samples"]),
                "Na_med_ugm3": round(na_med, 4),
                "Na_IQR_ugm3": [round(float(rn["Na_q25_ugm3"]), 4), round(float(rn["Na_q75_ugm3"]), 4)],
                "Na_p90_ugm3": round(na_p90, 4),
                "Na_max_ugm3": round(float(rn["Na_max_ugm3"]), 4),
                "S_sub_20_500_med": round(s_sub_med, 2),
                "S_coarse_max_ge500_sph": round(s_cmax, 2),
                "S_coarse_max_ge500_cub": round(s_cmax_cub, 2),
                "S_combined_hard_bound_sph": round(s_hard, 2),
                "S_combined_hard_bound_cub": round(s_hard_cub, 2),
                "S_combined_p90_bound_sph": round(s_hard_p90, 2),
                "S_emp_tot_LAScal": round(s_emp_tot, 2),
                "ratio_free_to_hard_bound_sph": round(s_free_u / s_hard, 1),
                "ratio_free_to_hard_bound_cub": round(s_free_u / s_hard_cub, 1),
            }
        na_station_bounds[st] = {
            "source_id": str(row_a["source_id"]),
            "inlet_cut": str(row_a["inlet_cut"]),
            "period": str(row_a["period"]),
            "seasons": seas_b,
        }

    # Exact filter-level matched sodium (cov >= 0.25) across the 103 Wex 2019 filters
    comb_na = df_na_m.merge(
        df_fr_m[["filter_id", "n_hr_overlap", "S_tot_mean_um2_cm3", "clim_S_tot_med_um2_cm3"]],
        on="filter_id", how="left",
    )
    comb_na["Na_tot_ok"] = np.where((comb_na["cov_tot"] >= 0.25) & comb_na["Na_tot_ugm3"].notna(), comb_na["Na_tot_ugm3"], np.nan)
    comb_na["S_sub_use"] = np.where(
        (comb_na["n_hr_overlap"] >= 24) & comb_na["S_tot_mean_um2_cm3"].notna(),
        comb_na["S_tot_mean_um2_cm3"], comb_na["clim_S_tot_med_um2_cm3"]
    )
    comb_na["S_cmax_sph"] = comb_na["Na_tot_ok"] * k_coarse_max_na
    comb_na["S_cmax_cub"] = comb_na["S_cmax_sph"] * cubic_shape_factor
    comb_na["S_hard_sph"] = comb_na["S_sub_use"] + comb_na["S_cmax_sph"]
    comb_na["S_hard_cub"] = comb_na["S_sub_use"] + comb_na["S_cmax_cub"]
    comb_na["S_emp_tot"] = comb_na["Na_tot_ok"] * 3.256 * r_tot_cal
    comb_na["S_emp_gt250"] = comb_na["Na_tot_ok"] * 3.256 * r_250_cal

    ok71 = comb_na[comb_na["Na_tot_ok"].notna()].copy()
    ok19_both = ok71[ok71["n_hr_overlap"] >= 24].copy()
    ac_na71 = ac.merge(
        ok71[["filter_id", "Na_tot_ok", "Na_sup1_ugm3", "S_cmax_sph", "S_hard_sph", "S_hard_cub", "S_emp_tot", "S_emp_gt250"]],
        on="filter_id", how="inner",
    ).reset_index(drop=True)

    # Station-level matched summary
    matched_by_station = {}
    for st in ("Alert", "NyAlesund", "Utqiagvik", "Villum"):
        gt = ok71[ok71["station"] == st]
        matched_by_station[st] = {
            "n_matched": int(len(gt)),
            "n_total": int((comb_na["station"] == st).sum()),
            "Na_med_ugm3": round(float(gt["Na_tot_ok"].median()), 3),
            "Na_max_ugm3": round(float(gt["Na_tot_ok"].max()), 3),
            "S_hard_sph_med": round(float(gt["S_hard_sph"].median()), 2),
            "S_hard_sph_max": round(float(gt["S_hard_sph"].max()), 2),
            "S_hard_cub_max": round(float(gt["S_hard_cub"].max()), 2),
        }

    # Seasonal matched summary
    matched_by_season = {}
    for se in ("DJF", "MAM", "JJA", "SON"):
        gs = ok71[ok71["season"] == se]
        matched_by_season[se] = {
            "n_filters": int(len(gs)),
            "Na_med_ugm3": round(float(gs["Na_tot_ok"].median()), 3),
            "Na_max_ugm3": round(float(gs["Na_tot_ok"].max()), 3),
            "S_cmax_sph_med": round(float(gs["S_cmax_sph"].median()), 2),
            "S_hard_sph_med": round(float(gs["S_hard_sph"].median()), 2),
            "S_hard_sph_max": round(float(gs["S_hard_sph"].max()), 2),
            "S_hard_cub_max": round(float(gs["S_hard_cub"].max()), 2),
        }

    # Direct McCluskey (2018a/b) fraction of observed -20 C INPs + sample-matched 3comp fits on the 71 matched filters
    s20_71 = ac_na71[(ac_na71["T_bin"] == -20) & (ac_na71["cens"] == "ok")]
    obs20_71 = float(s20_71["N_INP_L"].median())
    b_m18_20 = float(_sat_basis(ns_mccluskey2018_ssa(-20.0), D_SSA_EFF_M))
    ac71_direct_m18 = {}
    for scol in ("S_emp_gt250", "S_emp_tot", "S_cmax_sph", "S_hard_sph", "S_hard_cub"):
        s_all = float(ok71[scol].median())
        s_sub20 = float(s20_71[scol].median())
        ac71_direct_m18[scol] = {
            "all71_med_S": round(s_all, 2),
            "all71_M18_pct_of_obs_-20C": round(100.0 * s_all * b_m18_20 / obs20_71, 1),
            "T20_subset_med_S": round(s_sub20, 2),
            "T20_subset_M18_pct_of_obs_-20C": round(100.0 * s_sub20 * b_m18_20 / obs20_71, 1),
        }

    ac71_matched_fits = {}
    for dk in ("U17", "KF"):
        ff71 = fit_species_tobit(ac_na71, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
        ac71_matched_fits[f"3comp_{dk}_free71"] = {
            "S_ssa_free_um2cm3": round(float(10.0 ** ff71["theta"][1]), 2),
            "nll": round(float(ff71["nll"]), 3),
        }
        for scol in ("S_emp_gt250", "S_emp_tot", "S_hard_sph", "S_hard_cub"):
            rf71 = fit_sample_matched_ssa(ac_na71, scol, dk)
            rf71["two_delta_nll_vs_free71"] = round(float(2.0 * (rf71["nll"] - ff71["nll"])), 2)
            ac71_matched_fits[f"3comp_{dk}_{scol}"] = rf71

    # Conditional fits on all 103 AC filters at the station-median combined hard-bound bracket (7.88 to 24.68)
    ac_hard_bracket_fits = {}
    for label_b, s_b in [("Villum_HardBound_7.88", 7.88), ("Utqiagvik_HardBound_24.68", 24.68)]:
        ac_hard_bracket_fits[label_b] = {}
        for dk, ff_ref in [("U17", ff_ac_u), ("KF", ff_ac_k)]:
            rb = fit_species_tobit(ac, mode=f"3comp_{dk}", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=s_b)
            _, fr_b = _fractions_dict(10.0 ** rb["theta"][0], s_b, 10.0 ** rb["theta"][2], dk, [-20.0], T_mid_opt, steep_opt)
            ac_hard_bracket_fits[label_b][f"3comp_{dk}"] = {
                "S_ssa_um2cm3": s_b,
                "two_delta_nll_vs_free": round(float(2.0 * (rb["nll"] - ff_ref["nll"])), 2),
                "fracs_-20C": fr_b["-20"],
            }

    # Filter-level correlations of N_INP vs exact time-matched Na+
    ac_na_corrs = {}
    for tc in (-15, -18, -20):
        sub_c = ac_na71[(ac_na71["T_bin"] == tc) & (ac_na71["cens"] == "ok")].copy()
        rs_n, ps_n = spearmanr(np.log10(sub_c["N_INP_L"]), sub_c["Na_tot_ok"])
        sub_p = sub_c[sub_c["Na_tot_ok"] > 0]
        rp_n, pp_n = pearsonr(np.log10(sub_p["N_INP_L"]), np.log10(sub_p["Na_tot_ok"]))
        ac_na_corrs[str(tc)] = {
            "n_filters": int(len(sub_c)),
            "spearman_rho": round(float(rs_n), 3),
            "p_spearman": round(float(ps_n), 4),
            "pearson_logN_logNa": round(float(rp_n), 3),
            "p_pearson": round(float(pp_n), 4),
        }

    # Zeppelin 2024 dry TSI 3321 APS (0.50-10 um) coarse-mode PSD & 2024 daily Na+ closure
    aps_seas = {}
    for se in ("ALL", "DJF", "MAM", "JJA", "SON"):
        ga = df_aps if se == "ALL" else df_aps[df_aps["season"] == se]
        aps_seas[se] = {
            "n_days": int(len(ga)),
            "n_hr": int(ga["n_hr"].sum()),
            "S_dg_ge05_med": round(float(ga["S_dg_ge05_um2cm3"].median()), 2),
            "S_dg_ge05_IQR": [round(float(ga["S_dg_ge05_um2cm3"].quantile(0.25)), 2),
                              round(float(ga["S_dg_ge05_um2cm3"].quantile(0.75)), 2)],
            "S_dg_ge05_p90": round(float(ga["S_dg_ge05_um2cm3"].quantile(0.90)), 2),
            "S_da_pm10_med": round(float(ga["S_da_pm10_um2cm3"].median()), 2),
            "M_aps_med_ugm3": round(float(ga["M_aps_ugm3"].median()), 3),
        }
    p24 = df_aps.dropna(subset=["Na_ugm3"]).copy()
    p24["M_ss"] = 3.256 * p24["Na_ugm3"]
    p24_pos = p24[p24["M_ss"] > 0.05]
    r_aps_m, p_aps_m = spearmanr(p24["M_ss"], p24["M_aps_ugm3"])
    r_aps_s, p_aps_s = spearmanr(p24["M_ss"], p24["S_dg_ge05_um2cm3"])
    zep_aps_summary = {
        "source": "EBAS NO0042G 2024 TSI 3321 dry APS (PM10 inlet, 52 bins 0.50-19.8 um D_a) paired with NO0042G daily filter_3pack Na+",
        "n_valid_days_ge18hr": int(len(df_aps)),
        "n_paired_days_with_Na": int(len(p24)),
        "mass_closure_M_aps_over_M_ss_med": round(float((p24_pos["M_aps_ugm3"] / p24_pos["M_ss"]).median()), 3),
        "S_dg_ge05_per_M_ss_med": round(float((p24_pos["S_dg_ge05_um2cm3"] / p24_pos["M_ss"]).median()), 3),
        "spearman_M_ss_M_aps": round(float(r_aps_m), 3),
        "p_spearman_M_aps": float(f"{p_aps_m:.3e}"),
        "spearman_M_ss_S_dg_ge05": round(float(r_aps_s), 3),
        "p_spearman_S_dg_ge05": float(f"{p_aps_s:.3e}"),
        "giant_10_20um_med_diff_um2cm3": round(float((df_aps["S_dg_all52_ge05_um2cm3"] - df_aps["S_dg_ge05_um2cm3"]).median()), 5),
        "seasonal": aps_seas,
    }

    ac_sodium_colocated = {
        "formula_note": (
            "Distribution-free geometric upper bound on coarse (>=500 nm) dry sea-salt area: "
            "S_ss_max(>=500 nm) = 6 * 3.256 * [Na+] / (2.16 * 0.50 um) = 18.089 * [Na+] [um^2 cm^-3 per ug m^-3 Na+]; "
            "cubic NaCl crystal factor = (6/pi)^(1/3) = 1.2407. Combined hard upper bound = Freud S_tot(20-500 nm) + S_ss_max(>=500 nm) "
            "(double-counts submicron sea salt and includes all non-SSA submicron species)."
        ),
        "total_multiyear_na_samples_4stations": int(df_na_st[(df_na_st["station"].isin(["Alert", "NyAlesund", "Utqiagvik", "Villum"])) & (df_na_st["season"] == "ALL")]["n_samples"].sum()),
        "n_wex_filters_matched_na_cov25": int(len(ok71)),
        "matched_counts_by_station": {k: int(v) for k, v in ok71["station"].value_counts().sort_index().items()},
        "n_wex_filters_exact_both_freud_and_na": int(len(ok19_both)),
        "matched_71_summary": {
            "Na_tot_med_ugm3": round(float(ok71["Na_tot_ok"].median()), 3),
            "Na_tot_IQR_ugm3": [round(float(ok71["Na_tot_ok"].quantile(0.25)), 3),
                                round(float(ok71["Na_tot_ok"].quantile(0.75)), 3)],
            "Na_tot_max_ugm3": round(float(ok71["Na_tot_ok"].max()), 3),
            "S_cmax_sph_med": round(float(ok71["S_cmax_sph"].median()), 2),
            "S_cmax_sph_IQR": [round(float(ok71["S_cmax_sph"].quantile(0.25)), 2),
                               round(float(ok71["S_cmax_sph"].quantile(0.75)), 2)],
            "S_cmax_sph_max": round(float(ok71["S_cmax_sph"].max()), 2),
            "S_hard_sph_med": round(float(ok71["S_hard_sph"].median()), 2),
            "S_hard_sph_IQR": [round(float(ok71["S_hard_sph"].quantile(0.25)), 2),
                               round(float(ok71["S_hard_sph"].quantile(0.75)), 2)],
            "S_hard_sph_max": round(float(ok71["S_hard_sph"].max()), 2),
            "S_hard_cub_med": round(float(ok71["S_hard_cub"].median()), 2),
            "S_hard_cub_max": round(float(ok71["S_hard_cub"].max()), 2),
            "S_emp_tot_med": round(float(ok71["S_emp_tot"].median()), 2),
            "S_emp_gt250_med": round(float(ok71["S_emp_gt250"].median()), 2),
            "exact19_both_hard_sph_med": round(float(ok19_both["S_hard_sph"].median()), 2),
            "exact19_both_hard_sph_max": round(float(ok19_both["S_hard_sph"].max()), 2),
        },
        "matched_71_by_station": matched_by_station,
        "matched_71_by_season": matched_by_season,
        "stations_multiyear_bounds": na_station_bounds,
        "direct_M18_ceiling_-20C_matched71": ac71_direct_m18,
        "sample_matched_fits_71": ac71_matched_fits,
        "conditional_fits_at_hard_bound_station_medians": ac_hard_bracket_fits,
        "correlations_N_INP_vs_Na_matched71": ac_na_corrs,
        "zeppelin_2024_aps_coarse_psd": zep_aps_summary,
    }
    print(f"  Arctic Coastal Bulk/Coarse Na+ ({ac_sodium_colocated['total_multiyear_na_samples_4stations']} multi-year samples; {len(ok71)}/103 Wex filters matched):")
    print(f"    Annual station S_cmax(>=500nm)={na_station_bounds['Villum']['seasons']['ALL']['S_coarse_max_ge500_sph']:.2f}-{na_station_bounds['Utqiagvik']['seasons']['ALL']['S_coarse_max_ge500_sph']:.2f}; Combined HardBound={na_station_bounds['Villum']['seasons']['ALL']['S_combined_hard_bound_sph']:.2f}-{na_station_bounds['Utqiagvik']['seasons']['ALL']['S_combined_hard_bound_sph']:.2f} um^2/cm^3 (JJA {na_station_bounds['Villum']['seasons']['JJA']['S_combined_hard_bound_sph']:.2f}-{na_station_bounds['Utqiagvik']['seasons']['JJA']['S_combined_hard_bound_sph']:.2f}, SON {na_station_bounds['Alert']['seasons']['SON']['S_combined_hard_bound_sph']:.2f}-{na_station_bounds['Utqiagvik']['seasons']['SON']['S_combined_hard_bound_sph']:.2f})")
    print(f"    Matched 71 filters: HardBound med={ac_sodium_colocated['matched_71_summary']['S_hard_sph_med']:.2f}, max={ac_sodium_colocated['matched_71_summary']['S_hard_sph_max']:.2f} (cubic max {ac_sodium_colocated['matched_71_summary']['S_hard_cub_max']:.2f}) vs free fit 86.8; Zeppelin 2024 APS S(D_g>=0.5um) med={aps_seas['ALL']['S_dg_ge05_med']:.2f} (p90 {aps_seas['ALL']['S_dg_ge05_p90']:.2f}), mass closure={zep_aps_summary['mass_closure_M_aps_over_M_ss_med']:.3f}")

    # 9e. Composition-independent Mie optical coarse-mode cross-check (EBAS dry TSI 3563 PM10/PM1 nephelometers,
    #     550 nm, Anderson 1998 truncation-corrected) + independent 181-filter Sze (2023) Villum Na+ confrontation!
    def _mie_q_scat_full(D_um, m_ref, lam_um=0.550):
        x = np.pi * D_um / lam_um
        nmax = int(np.ceil(x + 4.0 * (x ** (1.0 / 3.0)) + 2.0))
        n = np.arange(1, nmax + 1)
        mx = m_ref * x
        nmx = int(max(nmax, np.ceil(abs(mx))) + 15)
        D_arr = np.zeros(nmx + 1, dtype=complex)
        for k in range(nmx, 0, -1):
            D_arr[k - 1] = (k / mx) - 1.0 / (D_arr[k] + k / mx)
        Dn = D_arr[1:nmax + 1]
        jn, jn_m1 = spherical_jn(n, x), spherical_jn(n - 1, x)
        yn, yn_m1 = spherical_yn(n, x), spherical_yn(n - 1, x)
        psi, psi_m1 = x * jn, x * jn_m1
        xi, xi_m1 = x * (jn + 1j * yn), x * (jn_m1 + 1j * yn_m1)
        an = ((Dn / m_ref + n / x) * psi - psi_m1) / ((Dn / m_ref + n / x) * xi - xi_m1)
        bn = ((m_ref * Dn + n / x) * psi - psi_m1) / ((m_ref * Dn + n / x) * xi - xi_m1)
        return float((2.0 / (x ** 2)) * np.sum((2 * n + 1) * (np.abs(an) ** 2 + np.abs(bn) ** 2)))

    D_mie = np.geomspace(0.50, 10.0, 500)
    q_nacl = np.array([_mie_q_scat_full(d, 1.54 + 0j) for d in D_mie])
    q_org = np.array([_mie_q_scat_full(d, 1.45 + 0j) for d in D_mie])
    q_dust = np.array([_mie_q_scat_full(d, 1.53 + 0.003j) for d in D_mie])
    k_mie_nacl = float(4.0 / q_nacl.min())  # 2.4508 um^2 cm^-3 per Mm^-1 (strict monodisperse worst-case for D_p in [0.5, 10] um)
    q_eff_nacl_list = []
    for dg_c in np.geomspace(0.5, 5.0, 30):
        w_ln = np.exp(-0.5 * (np.log(D_mie / dg_c) / np.log(1.5)) ** 2) * (D_mie ** 2)
        q_eff_nacl_list.append(float(np.sum(w_ln * q_nacl) / np.sum(w_ln)))
    q_eff_poly_min = float(min(q_eff_nacl_list))
    k_mie_poly = float(4.0 / q_eff_poly_min)  # ~1.827 um^2 cm^-3 per Mm^-1 (polydisperse sigma_g=1.5)

    df_nst = pd.read_csv(os.path.join(DATA_DIR, "arctic_coastal_neph_stations.csv"))
    df_nm_opt = pd.read_csv(os.path.join(DATA_DIR, "arctic_coastal_neph_matched.csv"))
    df_nm_opt["pm10_f"] = pd.to_numeric(df_nm_opt["sc550_pm10_mean"], errors="coerce")
    df_nm_opt["crs_f"] = pd.to_numeric(df_nm_opt["sc550_coarse_mean"], errors="coerce")

    neph_station_bounds = {}
    for st in ("Alert", "NyAlesund", "Utqiagvik"):
        sub_n = df_nst[df_nst["station"] == st]
        sub_fr = df_fr_st[df_fr_st["station"] == st]
        seas_n = {}
        for se in ("ALL", "DJF", "MAM", "JJA", "SON"):
            rn = sub_n[sub_n["season"] == se].iloc[0]
            rf = sub_fr[sub_fr["season"] == se].iloc[0]
            s_sub = float(rf["S_tot_med_um2_cm3"])
            pm10_m = float(rn["sc550_pm10_med"])
            crs_m = float(rn["sc550_coarse_med"]) if pd.notna(rn["sc550_coarse_med"]) else None
            seas_n[se] = {
                "n_hr": int(rn["n_hr"]),
                "sc550_pm10_med_Mm1": round(pm10_m, 2),
                "sc550_pm10_p90_Mm1": round(float(rn["sc550_pm10_p90"]), 2),
                "sc550_coarse_med_Mm1": round(crs_m, 2) if crs_m is not None else None,
                "S_mie_coarse_bound": round(k_mie_nacl * crs_m, 2) if crs_m is not None else None,
                "S_combined_sub_plus_coarse_allspecies": round(s_sub + k_mie_nacl * crs_m, 2) if crs_m is not None else None,
                "S_mie_pm10_all_0p5_10um_bound": round(k_mie_nacl * pm10_m, 2),
                "S_combined_sub_plus_pm10_allspecies": round(s_sub + k_mie_nacl * pm10_m, 2),
            }
        neph_station_bounds[st] = {
            "source_id": str(sub_n.iloc[0]["source_id"]),
            "period": str(sub_n.iloc[0]["period"]),
            "seasons": seas_n,
        }

    comb_opt = df_nm_opt.merge(
        df_fr_m[["filter_id", "n_hr_overlap", "S_tot_mean_um2_cm3", "clim_S_tot_med_um2_cm3"]],
        on="filter_id", how="left",
    )
    comb_opt["S_sub_use"] = np.where(
        (comb_opt["n_hr_overlap"] >= 24) & comb_opt["S_tot_mean_um2_cm3"].notna(),
        comb_opt["S_tot_mean_um2_cm3"], comb_opt["clim_S_tot_med_um2_cm3"]
    )
    comb_opt["S_opt_pm10_bound"] = comb_opt["S_sub_use"] + k_mie_nacl * comb_opt["pm10_f"]
    comb_opt["S_opt_pm10_poly"] = comb_opt["S_sub_use"] + k_mie_poly * comb_opt["pm10_f"]
    comb_opt["S_opt_crs_bound"] = comb_opt["S_sub_use"] + k_mie_nacl * comb_opt["crs_f"]
    comb_opt["S_opt_crs_poly"] = comb_opt["S_sub_use"] + k_mie_poly * comb_opt["crs_f"]
    ok81_opt = comb_opt[comb_opt["pm10_f"].notna()].copy()
    ok67_crs = comb_opt[comb_opt["crs_f"].notna()].copy()
    al16_gap = ok81_opt[ok81_opt["filter_id"].isin(comb_na[(comb_na["station"] == "Alert") & (comb_na["cov_tot"] < 0.25)]["filter_id"])]
    n_either_89 = len(set(ok71["filter_id"]) | set(ok81_opt["filter_id"]))

    ac_opt_corrs = {}
    ac_opt_df = ac.merge(df_nm_opt[["filter_id", "pm10_f", "crs_f"]], on="filter_id", how="left")
    for label_c, col_c in [("pm10_sc550", "pm10_f"), ("coarse_sc550", "crs_f")]:
        ac_opt_corrs[label_c] = {}
        for tc in (-15, -18, -20):
            gc = ac_opt_df[(ac_opt_df["T_bin"] == tc) & (ac_opt_df["cens"] == "ok") & ac_opt_df[col_c].notna()]
            rs_o, ps_o = spearmanr(np.log10(gc["N_INP_L"]), gc[col_c])
            ac_opt_corrs[label_c][str(tc)] = {
                "n_filters": int(len(gc)),
                "spearman_rho": round(float(rs_o), 3),
                "p_spearman": float(f"{ps_o:.3e}"),
            }

    # Independent 181-filter Sze (2023) Villum (2018-2020) Na+ confrontation (EBAS DK0010G)
    df_sze_local = pd.read_csv(os.path.join(DATA_DIR, "villum_sze2023_1K.csv"))
    df_sz_na = pd.read_csv(os.path.join(DATA_DIR, "villum_sze2023_na_matched.csv"))
    df_sz_na["Na_f"] = pd.to_numeric(df_sz_na["Na_ugm3"], errors="coerce")
    ok_sz136 = df_sz_na[(df_sz_na["cov_na"] >= 0.5) & df_sz_na["Na_f"].notna()].copy()
    sz_free_u17 = fit_species_tobit(df_sze_local, mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
    sz_free_kf = fit_species_tobit(df_sze_local, mode="3comp_KF", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
    sz_merged = df_sze_local.merge(ok_sz136[["filter_id", "Na_f"]], on="filter_id", how="inner")
    sz_na_corrs = {}
    for tc in (-15, -20, -25):
        gsz = sz_merged[(sz_merged["T_bin"] == tc) & (sz_merged["cens"] == "ok")]
        rs_z, ps_z = spearmanr(np.log10(gsz["N_INP_L"]), gsz["Na_f"])
        sz_na_corrs[str(tc)] = {
            "n_filters": int(len(gsz)),
            "spearman_rho": round(float(rs_z), 3),
            "p_spearman": float(f"{ps_z:.3e}"),
        }
    vil_sub_med = float(df_fr_st[(df_fr_st["station"] == "Villum") & (df_fr_st["season"] == "ALL")].iloc[0]["S_tot_med_um2_cm3"])
    sz_cmax_med = float(ok_sz136["Na_f"].median() * k_coarse_max_na)
    sz_cmax_max = float(ok_sz136["Na_f"].max() * k_coarse_max_na)

    # Sea-level Gruvebadet (Ny-Alesund) multi-year 6-stage cascade impactor Na+ (PANGAEA.928104/928105/928106, Feltracco et al. 2021)
    df_gvb = pd.read_csv(os.path.join(DATA_DIR, "gruvebadet_impactor_stages.csv"))
    gvb_stage_bnds = {
        "10.00": (7.20, 10.00), "7.20": (3.00, 7.20), "3.00": (1.50, 3.00),
        "1.50": (0.95, 1.50), "0.95": (0.49, 0.95), "<0.49": (0.05, 0.49),
    }
    gvb_rows = []
    for sid_g, gg in df_gvb.groupby("sample_id"):
        if len(gg) != 6:
            continue
        na_tot_ng = float(gg["Na_ngm3"].sum())
        na_crs_ng = float(gg[gg["stage_upper_um"].astype(str).str.strip() != "<0.49"]["Na_ngm3"].sum())
        s_crs_dry = s_crs_rh = s_tot_dry = s_tot_rh = 0.0
        for _, rg in gg.iterrows():
            fu = str(rg["stage_upper_um"]).strip()
            if fu not in gvb_stage_bnds or pd.isna(rg["Na_ngm3"]):
                continue
            d1, d2 = gvb_stage_bnds[fu]
            inv_da = (1.0 / d1 - 1.0 / d2) / np.log(d2 / d1)
            m_ss_ug = 3.256 * float(rg["Na_ngm3"]) * 1e-3
            sd = (6.0 * m_ss_ug / 2.16) * (np.sqrt(2.16) * inv_da)
            sr = (6.0 * m_ss_ug / 2.16) * (1.8 * np.sqrt(1.18) * inv_da)
            s_tot_dry += sd; s_tot_rh += sr
            if fu != "<0.49":
                s_crs_dry += sd; s_crs_rh += sr
        gvb_rows.append({
            "sample_id": sid_g, "doi": str(gg["doi"].iloc[0]), "season": str(gg["season"].iloc[0]),
            "Na_tot_ugm3": na_tot_ng * 1e-3,
            "coarse_mass_frac": na_crs_ng / na_tot_ng if na_tot_ng > 0 else np.nan,
            "S_coarse_dry": s_crs_dry, "S_coarse_rh": s_crs_rh,
            "S_tot_dry": s_tot_dry, "S_tot_rh": s_tot_rh,
            "S_cmax_18p09": k_coarse_max_na * (na_tot_ng * 1e-3),
        })
    df_gvb_s = pd.DataFrame(gvb_rows)
    gvb_seas = {}
    for se_g in ("ALL", "DJF", "MAM", "JJA", "SON"):
        sg = df_gvb_s if se_g == "ALL" else df_gvb_s[df_gvb_s["season"] == se_g]
        s_sub_ny = float(df_fr_st[(df_fr_st["station"] == "NyAlesund") & (df_fr_st["season"] == se_g)].iloc[0]["S_tot_med_um2_cm3"])
        gvb_seas[se_g] = {
            "n_samples": int(len(sg)),
            "Na_tot_med_ugm3": round(float(sg["Na_tot_ugm3"].median()), 3),
            "Na_tot_p90_ugm3": round(float(sg["Na_tot_ugm3"].quantile(0.90)), 3),
            "Na_tot_max_ugm3": round(float(sg["Na_tot_ugm3"].max()), 3),
            "S_coarse_0p49_10um_dry_med": round(float(sg["S_coarse_dry"].median()), 2),
            "S_coarse_0p49_10um_dry_max": round(float(sg["S_coarse_dry"].max()), 2),
            "S_coarse_0p49_10um_rh_med": round(float(sg["S_coarse_rh"].median()), 2),
            "S_coarse_0p49_10um_rh_max": round(float(sg["S_coarse_rh"].max()), 2),
            "S_tot_6stage_dry_med": round(float(sg["S_tot_dry"].median()), 2),
            "S_tot_6stage_rh_med": round(float(sg["S_tot_rh"].median()), 2),
            "S_combined_hard_bound_with_Freud_sub": round(s_sub_ny + float(sg["S_cmax_18p09"].median()), 2),
        }
    gvb_yr1819 = df_gvb_s[df_gvb_s["doi"].str.contains("928106")]
    gruvebadet_sealevel_impactor = {
        "dois": ["10.1594/PANGAEA.928104", "10.1594/PANGAEA.928105", "10.1594/PANGAEA.928106"],
        "n_samples": int(len(df_gvb_s)),
        "n_samples_year_round_2018_2019": int(len(gvb_yr1819)),
        "year_round_2018_2019_Na_med_ugm3": round(float(gvb_yr1819["Na_tot_ugm3"].median()), 3),
        "coarse_ge0p49_mass_frac_med": round(float(df_gvb_s["coarse_mass_frac"].median()), 3),
        "stage_Cl_to_Na_med": {
            fu: round(float((df_gvb[df_gvb["stage_upper_um"] == fu]["Cl_ngm3"] / df_gvb[df_gvb["stage_upper_um"] == fu]["Na_ngm3"].replace(0, np.nan)).median()), 2)
            for fu in ("10.00", "7.20", "3.00", "1.50", "0.95", "<0.49")
        },
        "seasonal": gvb_seas,
    }

    # Mechanistic diagnosis: knife-edge dust-slope collinearity across ALL 3 polar domains, Sze (2023) truncation invariance,
    # dust-mass vs sea-salt-mass physical reality check, coarse organic-fraction / Mie impossibility,
    # complete 96/103 coarse coverage, Villum PANGAEA.899700 erratum n=70 sensitivity, and 71-filter matched CV.
    ns20_u17_k = float(ns_ullrich2017_dust(np.array([-20.0]))[0])
    cross_domain_slope_knife_edge = {}
    for dnm_k, dsub_k in (("Arctic_Coastal", ac), ("PS106", ps), ("NeumayerIII", nm)):
        T_k, y_k, lod_k, rlim_k, cens_k = encode_obs(dsub_k)
        bs_k = _sat_basis(ns_mccluskey2018_ssa(T_k), D_SSA_EFF_M)
        bb_k = phi_bio_sigmoid(T_k, T_mid=T_mid_opt, steep=steep_opt)
        res_dk = {}
        for b_ln in (-0.517, -0.535, -0.545, -0.560, -0.600):
            bd_p = _sat_basis(ns20_u17_k * np.exp(b_ln * ((T_k + 273.15) - 253.15)), D_DUST_EFF_M)
            best_r = None
            for x0 in ([-1.5, 1.0, -2.8, 0.65], [-6.0, 1.9, -2.8, 0.65], [-1.5, -5.0, -2.8, 0.65],
                       [-4.2, -0.5, -5.0, 0.85], [-4.2, -5.0, -5.0, 0.85]):
                rk = minimize(
                    lambda th: tobit_nll(np.log10(np.maximum((10.0 ** th[0]) * bd_p + (10.0 ** th[1]) * bs_k + (10.0 ** th[2]) * bb_k, 1e-18)), th[3], y_k, lod_k, cens_k, rlim_k),
                    x0, method="L-BFGS-B", bounds=[(-10, 4), (-10, 4), (-9, 1), (0.15, 2.0)],
                )
                if best_r is None or rk.fun < best_r.fun:
                    best_r = rk
            res_dk[f"{b_ln:.3f}"] = {
                "slope_dex_K": round(float(b_ln / np.log(10.0)), 4),
                "nll": round(float(best_r.fun), 2),
                "S_dust_um2cm3": round(float(10.0 ** best_r.x[0]), 5),
                "S_ssa_free_um2cm3": round(float(10.0 ** best_r.x[1]), 2),
            }
        cross_domain_slope_knife_edge[dnm_k] = res_dk
    slope_knife_edge = cross_domain_slope_knife_edge["Arctic_Coastal"]

    dust_vs_ss_mass = {}
    for reg_m, lbl_m in (("Arctic_Coastal_ALL", "Arctic_Coastal"), ("Arctic_Ocean_PS106_MJJ", "PS106"), ("Antarctic_NM_ALL", "NeumayerIII")):
        sd_m = float(seasonal_fits["3comp_U17"][reg_m]["conditional_fixed_ssa"]["S_dust_um2cm3"])
        ss_m = float(seasonal_fits["3comp_U17"][reg_m]["unconstrained_free_fit"]["S_ssa_um2cm3"])
        dust_vs_ss_mass[lbl_m] = {
            "S_dust_cond_um2cm3": round(sd_m, 5),
            "M_dust_1um_ugm3": round((2.6 * 1.0 / 6.0) * sd_m, 5),
            "M_dust_5um_ugm3": round((2.6 * 5.0 / 6.0) * sd_m, 5),
            "S_ssa_free_um2cm3": round(ss_m, 2),
            "min_Na_required_at_0p50um_ugm3": round(ss_m / k_coarse_max_na, 3),
        }

    ok70_no_err = ok71[ok71["filter_id"] != "Villum_29.06.215"]
    villum_erratum_n70 = {
        "note": "Upstream PANGAEA.899700 erratum: sample 29-Jun (Villum_29.06.215) carries Date/Time 2015-12-07 copied from 07-Dec; excluding it yields n=70 unambiguous filters with virtually identical bounds.",
        "n_filters": int(len(ok70_no_err)),
        "Na_tot_med_ugm3": round(float(ok70_no_err["Na_tot_ok"].median()), 3),
        "S_hard_sph_med": round(float(ok70_no_err["S_hard_sph"].median()), 2),
        "S_hard_sph_max": round(float(ok70_no_err["S_hard_sph"].max()), 2),
        "Villum_n4_S_hard_max": round(float(ok70_no_err[ok70_no_err["station"] == "Villum"]["S_hard_sph"].max()), 2),
    }

    # Simultaneous Wex filter-level chemical (Na+) vs optical (PM10-PM1 coarse scattering) positive control
    m_pos = df_na_m.merge(df_nm_opt[["filter_id", "pm10_f", "crs_f"]], on="filter_id", how="inner")
    m_pos["Na_f"] = np.where(m_pos["cov_tot"] >= 0.25, pd.to_numeric(m_pos["Na_tot_ugm3"], errors="coerce"), np.nan)
    pc_crs = m_pos[m_pos["Na_f"].notna() & m_pos["crs_f"].notna()]
    pc_pm10 = m_pos[m_pos["Na_f"].notna() & m_pos["pm10_f"].notna()]
    r_pc_c, p_pc_c = spearmanr(pc_crs["Na_f"], pc_crs["crs_f"])
    r_pc_p, p_pc_p = spearmanr(pc_pm10["Na_f"], pc_pm10["pm10_f"])
    pc_by_st = {}
    for st_pc, g_pc in pc_crs.groupby("station"):
        rs_pc, ps_pc = spearmanr(g_pc["Na_f"], g_pc["crs_f"])
        pc_by_st[st_pc] = {
            "n_filters": int(len(g_pc)),
            "spearman_rho": round(float(rs_pc), 3),
            "p_spearman": float(f"{ps_pc:.3e}"),
            "med_sc_coarse_per_M_ss_m2g": round(float((g_pc["crs_f"] / (3.256 * g_pc["Na_f"])).median()), 2),
        }
    chem_opt_positive_control = {
        "dualcut_coarse_vs_Na_all": {"n_filters": int(len(pc_crs)), "spearman_rho": round(float(r_pc_c), 3), "p_spearman": float(f"{p_pc_c:.3e}")},
        "dualcut_by_station": pc_by_st,
        "pm10_vs_Na_all": {"n_filters": int(len(pc_pm10)), "spearman_rho": round(float(r_pc_p), 3), "p_spearman": float(f"{p_pc_p:.3e}")},
    }

    # Unified 4-platform polar specific dry sea-salt surface area (S_ss / M_ss [um^2 cm^-3 per ug m^-3])
    df_ps_b = pd.read_csv(os.path.join(DATA_DIR, "ps106_berner_stages.csv"))
    ps_sm_crs_d, ps_sm_crs_r, ps_sm_tot_d, ps_sm_tot_r = [], [], [], []
    for _, gp_b in df_ps_b.groupby(["t_start", "t_end"]):
        mt_b = 3.256 * float(gp_b["Na_ngm3"].sum()) * 1e-3
        if mt_b <= 0.01:
            continue
        scd = scr = std = strh = 0.0
        for _, rp_b in gp_b.iterrows():
            d1_b, d2_b = float(rp_b["da_lo_um"]), float(rp_b["da_hi_um"])
            inv_b = (1.0 / d1_b - 1.0 / d2_b) / np.log(d2_b / d1_b)
            mk_b = 3.256 * float(rp_b["Na_ngm3"]) * 1e-3
            sd_b = (6.0 * mk_b / 2.16) * (np.sqrt(2.16) * inv_b)
            sr_b = (6.0 * mk_b / 2.16) * (1.8 * np.sqrt(1.18) * inv_b)
            std += sd_b; strh += sr_b
            if d1_b >= 0.40:
                scd += sd_b; scr += sr_b
        ps_sm_crs_d.append(scd / mt_b); ps_sm_crs_r.append(scr / mt_b)
        ps_sm_tot_d.append(std / mt_b); ps_sm_tot_r.append(strh / mt_b)
    gvb_m_tot = 3.256 * df_gvb_s["Na_tot_ugm3"]
    gvb_pos = df_gvb_s[gvb_m_tot > 0.01]
    gvb_m_pos = 3.256 * gvb_pos["Na_tot_ugm3"]
    unified_4plat_S_per_Mss = {
        "geometric_hard_ceiling_ge0p50um": round(6.0 / (2.16 * 0.50), 3),
        "PS106_Berner_n15": {
            "coarse_ge0p42um_dry": round(float(np.median(ps_sm_crs_d)), 2),
            "coarse_ge0p42um_rh": round(float(np.median(ps_sm_crs_r)), 2),
            "total_5stage_dry": round(float(np.median(ps_sm_tot_d)), 2),
            "total_5stage_rh": round(float(np.median(ps_sm_tot_r)), 2),
        },
        "Zeppelin_APS_2024_n241": {
            "coarse_ge0p50um_dry": round(float(zep_aps_summary["S_dg_ge05_per_M_ss_med"]), 2),
            "D_eff_coarse_um": round(float(6.0 / (2.16 * zep_aps_summary["S_dg_ge05_per_M_ss_med"])), 2),
        },
        "Neumayer_LAS_2017_n130_MJJAS": {
            "coarse_ge0p50um_dry": 1.51,
            "D_eff_coarse_um": round(6.0 / (2.16 * 1.51), 2),
            "total_90_5000nm_dry": 6.07,
        },
        "Gruvebadet_Impactor_n69": {
            "coarse_ge0p49um_dry": round(float((gvb_pos["S_coarse_dry"] / gvb_m_pos).median()), 2),
            "coarse_ge0p49um_rh": round(float((gvb_pos["S_coarse_rh"] / gvb_m_pos).median()), 2),
            "D_eff_coarse_dry_um": round(float(6.0 / (2.16 * (gvb_pos["S_coarse_dry"] / gvb_m_pos).median())), 2),
            "total_6stage_dry": round(float((gvb_pos["S_tot_dry"] / gvb_m_pos).median()), 2),
            "total_6stage_rh": round(float((gvb_pos["S_tot_rh"] / gvb_m_pos).median()), 2),
        },
        "Freud_independent_Arctic_coastal_total_S_SSA_range": [
            round(float(0.073 * 3.256 * (gvb_pos["S_tot_dry"] / gvb_m_pos).median()), 2),
            round(float(0.3604 * 3.256 * 6.074), 2),
        ],
    }

    sz_t23_u17 = fit_species_tobit(df_sze_local[df_sze_local["T_bin"] >= -23].copy(), mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)
    sz_t21_u17 = fit_species_tobit(df_sze_local[df_sze_local["T_bin"] >= -21].copy(), mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None)

    k_mie_org = float(4.0 / q_org.min())
    org_sensitivity = {}
    for st_o in ("Villum", "Alert", "NyAlesund", "Utqiagvik"):
        na_m_o = float(na_station_bounds[st_o]["seasons"]["ALL"]["Na_med_ugm3"])
        s_sub_o = float(na_station_bounds[st_o]["seasons"]["ALL"]["S_sub_20_500_med"])
        s_c0_o = k_coarse_max_na * na_m_o
        mult_req = (86.8 - s_sub_o) / s_c0_o
        r_org = (mult_req - 1.0) / (2.16 / 1.20)
        org_sensitivity[st_o] = {
            "S_hard_f_org_25pct": round(s_sub_o + s_c0_o * (1.0 + (2.16 / 1.20) * (0.25 / 0.75)), 2),
            "S_hard_f_org_50pct": round(s_sub_o + s_c0_o * (1.0 + (2.16 / 1.20) * 1.0), 2),
            "f_org_pct_required_for_86p8_at_500nm": round(100.0 * r_org / (1.0 + r_org), 1),
            "min_coarse_sc550_Mm1_for_86p8_org": round((86.8 - s_sub_o) / k_mie_org, 1),
        }

    # Complete coarse-mode filter coverage including the 7 extra Utqiagvik filters with 1-10 um supermicron Na+
    comb_sup = df_na_m.copy()
    comb_sup["Na_sup1_ok"] = np.where((comb_sup["cov_sup1"] >= 0.25) & comb_sup["Na_sup1_ugm3"].notna(),
                                      pd.to_numeric(comb_sup["Na_sup1_ugm3"], errors="coerce"), np.nan)
    ok_sup_ids = set(comb_sup[comb_sup["Na_sup1_ok"].notna()]["filter_id"])
    n_any_coarse_96 = len(set(ok71["filter_id"]) | set(ok81_opt["filter_id"]) | ok_sup_ids)
    extra7 = comb_sup[comb_sup["filter_id"].isin(ok_sup_ids - (set(ok71["filter_id"]) | set(ok81_opt["filter_id"])))]
    k_sup1_max = 6.0 * 3.256 / (2.16 * 1.00)  # D_p >= 1.0 um geometric ceiling = 9.044

    # 5-fold CV on the 71 Na+-matched Wex filters: constant 9.22 vs per-filter S_emp_tot vs per-filter S_hard_sph
    sub71_cv = ac.merge(ok71[["filter_id", "S_hard_sph", "S_emp_tot"]], on="filter_id", how="inner").reset_index(drop=True)
    fids71 = np.array(sorted(sub71_cv["filter_id"].unique()))
    rng71 = np.random.default_rng(171)
    rng71.shuffle(fids71)
    sub71_cv["fold"] = sub71_cv["filter_id"].map({fid: i % 5 for i, fid in enumerate(fids71)})
    cv71_res = {}
    for lbl71, col71 in (("const_9p22", None), ("matched_S_emp_tot", "S_emp_tot"), ("matched_S_hard_sph", "S_hard_sph")):
        p71 = np.zeros(len(sub71_cv))
        for f71 in range(5):
            tr71, te71 = sub71_cv[sub71_cv["fold"] != f71], sub71_cv[sub71_cv["fold"] == f71]
            T71, y71, lod71, rlim71, cens71 = encode_obs(tr71)
            bd71 = dust_basis_L(T71, "U17")
            bs71 = (S_ssa_zsm if col71 is None else tr71[col71].values) * _sat_basis(ns_mccluskey2018_ssa(T71), D_SSA_EFF_M)
            bb71 = phi_bio_sigmoid(T71, T_mid=T_mid_opt, steep=steep_opt)
            r71 = minimize(
                lambda th: tobit_nll(np.log10(np.maximum((10.0 ** th[0]) * bd71 + bs71 + (10.0 ** th[1]) * bb71, 1e-18)), th[2], y71, lod71, cens71, rlim71),
                [-1.5, -2.8, 0.65], method="L-BFGS-B", bounds=[(-8, 5), (-8, 1), (0.15, 2.0)],
            )
            T71_te = te71["T_bin"].values.astype(float)
            bs71_te = (S_ssa_zsm if col71 is None else te71[col71].values) * _sat_basis(ns_mccluskey2018_ssa(T71_te), D_SSA_EFF_M)
            p71[sub71_cv["fold"] == f71] = (10.0 ** r71.x[0]) * dust_basis_L(T71_te, "U17") + bs71_te + (10.0 ** r71.x[1]) * phi_bio_sigmoid(T71_te, T_mid=T_mid_opt, steep=steep_opt)
        ev71 = eval_metrics(sub71_cv, p71)
        cv71_res[lbl71] = {"rmse_log10": ev71["rmse_log10"], "tobit_nll_per_obs": ev71["tobit_nll_per_obs"]}

    # Free-multiplier proxy Tobit LRT: tests whether S_SSA,i = alpha * proxy_i (with arbitrary alpha >= 0,
    # dropping any assumption on McCluskey 2018a/b's prefactor) can explain filter-level Arctic coastal INP
    def _opt_log_det(fn, starts):
        best_v, best_x = 1e18, None
        for x0 in starts:
            r1 = minimize(fn, x0, method="Nelder-Mead", options={"maxiter": 6000, "xatol": 1e-7, "fatol": 1e-7})
            r2 = minimize(fn, r1.x, method="BFGS")
            cand = r2 if float(r2.fun) < float(r1.fun) else r1
            if float(cand.fun) < best_v:
                best_v, best_x = float(cand.fun), np.array(cand.x, dtype=float)
        return best_v, best_x

    def _free_proxy_tobit_suite(df_sub, pcol):
        T_s, y_s, lod_s, rlim_s, cens_s = encode_obs(df_sub)
        px = np.maximum(df_sub[pcol].to_numpy(dtype=float), 0.01 if pcol == "crs_f" else 1e-6)
        med_px = float(np.median(df_sub.groupby("filter_id")[pcol].first()))
        med_px = max(med_px, 0.01)
        s_u = _sat_basis(ns_mccluskey2018_ssa(T_s), D_SSA_EFF_M)
        b_u = phi_bio_sigmoid(T_s, T_mid=T_mid_opt, steep=steep_opt)
        res_out = {"n_filters": int(df_sub["filter_id"].nunique()), "n_bins": int(len(df_sub)), "proxy_med": round(med_px, 4)}
        for dk in ("U17", "KF"):
            d_u = dust_basis_L(T_s, dk)
            nll0, x0 = _opt_log_det(
                lambda x: tobit_nll(np.log10(np.maximum(np.exp(x[0]) * d_u + np.exp(x[1]) * b_u, 1e-30)),
                                    float(np.exp(x[2])), y_s, lod_s, cens_s, rlim_s),
                [[-3.5, -6.5, np.log(0.65)], [-2.5, -7.5, np.log(0.65)]],
            )
            nll_po, x_po = _opt_log_det(
                lambda x: tobit_nll(np.log10(np.maximum((np.exp(x[0]) * px) * s_u + np.exp(x[1]) * b_u, 1e-30)),
                                    float(np.exp(x[2])), y_s, lod_s, cens_s, rlim_s),
                [[np.log(10.0 / med_px), -6.5, np.log(0.65)], [np.log(80.0 / med_px), -6.5, np.log(0.65)]],
            )
            nll_pi, x_pi = _opt_log_det(
                lambda x: tobit_nll(np.log10(np.maximum(np.exp(x[0]) * d_u + (np.exp(x[1]) * px) * s_u + np.exp(x[2]) * b_u, 1e-30)),
                                    float(np.exp(x[3])), y_s, lod_s, cens_s, rlim_s),
                [[-3.5, np.log(5.0 / med_px), -6.5, np.log(0.65)],
                 [-4.5, np.log(50.0 / med_px), -6.5, np.log(0.65)],
                 [-8.0, np.log(80.0 / med_px), -6.5, np.log(0.65)]],
            )
            nll_p, sd_p, a_p = min(
                [(nll0, float(np.exp(x0[0])), 0.0),
                 (nll_po, 0.0, float(np.exp(x_po[0]))),
                 (nll_pi, float(np.exp(x_pi[0])), float(np.exp(x_pi[1])))],
                key=lambda t: t[0],
            )
            nll_co, x_co = _opt_log_det(
                lambda x: tobit_nll(np.log10(np.maximum(np.exp(x[0]) * s_u + np.exp(x[1]) * b_u, 1e-30)),
                                    float(np.exp(x[2])), y_s, lod_s, cens_s, rlim_s),
                [[np.log(80.0), -6.5, np.log(0.65)]],
            )
            nll_ci, x_ci = _opt_log_det(
                lambda x: tobit_nll(np.log10(np.maximum(np.exp(x[0]) * d_u + np.exp(x[1]) * s_u + np.exp(x[2]) * b_u, 1e-30)),
                                    float(np.exp(x[3])), y_s, lod_s, cens_s, rlim_s),
                [[-3.5, np.log(10.0), -6.5, np.log(0.65)], [-6.0, np.log(80.0), -6.5, np.log(0.65)]],
            )
            nll_c, sd_c, ss_c = min(
                [(nll0, float(np.exp(x0[0])), 0.0),
                 (nll_co, 0.0, float(np.exp(x_co[0]))),
                 (nll_ci, float(np.exp(x_ci[0])), float(np.exp(x_ci[1])))],
                key=lambda t: t[0],
            )
            res_out[f"3comp_{dk}"] = {
                "null_nll": round(nll0, 3),
                "free_proxy_nll": round(nll_p, 3),
                "free_proxy_alpha": round(a_p, 4),
                "free_proxy_2dNLL_over_null": round(2.0 * (nll0 - nll_p), 3),
                "free_const_nll": round(nll_c, 3),
                "free_const_S_ssa": round(ss_c, 2),
                "const_2dNLL_over_proxy": round(2.0 * (nll_p - nll_c), 3),
                "pure_proxy_nll": round(nll_po, 3),
                "pure_proxy_2dNLL_worse_than_const": round(2.0 * (nll_po - nll_c), 2),
                "pure_proxy_2dNLL_worse_than_null": round(2.0 * (nll_po - nll0), 2),
            }
            if dk == "U17":
                resid_info = {}
                for bname, bmask in (("cold_Tle_m17", df_sub["T_bin"] <= -17.0), ("warm_Tgt_m17", df_sub["T_bin"] > -17.0)):
                    sub_b = df_sub[bmask & (df_sub["cens"] == "ok")].copy()
                    mu0_b = np.log10(np.maximum(
                        np.exp(x0[0]) * dust_basis_L(sub_b["T_bin"].to_numpy(dtype=float), "U17")
                        + np.exp(x0[1]) * phi_bio_sigmoid(sub_b["T_bin"].to_numpy(dtype=float), T_mid=T_mid_opt, steep=steep_opt),
                        1e-30,
                    ))
                    sub_b["resid"] = np.log10(sub_b["N_INP_L"]) - mu0_b
                    sub_b["_px"] = np.maximum(sub_b[pcol].to_numpy(dtype=float), 0.01 if pcol == "crs_f" else 1e-6)
                    fg = sub_b.groupby(["filter_id", "station", "season"]).agg(resid=("resid", "mean"), px=("_px", "first")).reset_index()
                    r_raw, p_raw = spearmanr(fg["px"], fg["resid"])
                    fg["r_dm"] = fg["resid"] - fg.groupby(["station", "season"])["resid"].transform("mean")
                    fg["p_dm"] = np.log10(fg["px"]) - fg.groupby(["station", "season"])["px"].transform(lambda s: np.mean(np.log10(s)))
                    r_dm, p_dm = spearmanr(fg["p_dm"], fg["r_dm"])
                    resid_info[bname] = {
                        "n_filters": int(len(fg)),
                        "raw_spearman_rho": round(float(r_raw), 3),
                        "raw_p": float(f"{p_raw:.3g}"),
                        "within_station_season_rho": round(float(r_dm), 3),
                        "within_station_season_p": float(f"{p_dm:.3g}"),
                    }
                res_out["within_station_season_U17_residuals"] = resid_info
        return res_out

    free_multiplier_proxy_test = {
        "wex_71_na": _free_proxy_tobit_suite(ac.merge(ok71[["filter_id", "Na_tot_ok"]], on="filter_id", how="inner"), "Na_tot_ok"),
        "wex_67_coarse_sc550": _free_proxy_tobit_suite(ac.merge(ok67_crs[["filter_id", "crs_f"]], on="filter_id", how="inner"), "crs_f"),
        "sze2023_136_na": _free_proxy_tobit_suite(df_sze_local.merge(ok_sz136[["filter_id", "Na_f"]], on="filter_id", how="inner"), "Na_f"),
    }

    ac_optical_and_sze2023 = {
        "free_multiplier_proxy_tobit_test": free_multiplier_proxy_test,
        "mie_550nm_bounds_0p5_to_10um": {
            "dry_NaCl_m1p54": {"Q_min": round(float(q_nacl.min()), 3), "max_S_per_Mm1": round(k_mie_nacl, 3)},
            "marine_organic_m1p45": {"Q_min": round(float(q_org.min()), 3), "max_S_per_Mm1": round(float(4.0 / q_org.min()), 3)},
            "absorbing_dust_m1p53_0p003i": {"Q_min": round(float(q_dust.min()), 3), "max_S_per_Mm1": round(float(4.0 / q_dust.min()), 3)},
            "polydisperse_NaCl_sg1p5": {"Q_eff_min": round(q_eff_poly_min, 3), "max_S_per_Mm1": round(k_mie_poly, 3)},
        },
        "total_neph_hours_3stations": int(df_nst[df_nst["season"] == "ALL"]["n_hr"].sum()),
        "n_wex_filters_matched_pm10_neph": int(len(ok81_opt)),
        "n_wex_filters_matched_dualcut_coarse": int(len(ok67_crs)),
        "n_wex_filters_matched_na_or_pm10_neph": int(n_either_89),
        "n_wex_filters_matched_any_coarse_incl_sup1": int(n_any_coarse_96),
        "extra7_utqiagvik_sup1_only_S_ge1um_max_range": [
            round(float(k_sup1_max * extra7["Na_sup1_ok"].min()), 2),
            round(float(k_sup1_max * extra7["Na_sup1_ok"].max()), 2),
        ],
        "matched_71_5fold_cv_U17": cv71_res,
        "villum_erratum_n70_sensitivity": villum_erratum_n70,
        "chemical_vs_optical_positive_control": chem_opt_positive_control,
        "unified_4platform_polar_S_per_Mss": unified_4plat_S_per_Mss,
        "dust_slope_collinearity_knife_edge": slope_knife_edge,
        "cross_domain_slope_knife_edge": cross_domain_slope_knife_edge,
        "dust_vs_seasalt_mass_balance": dust_vs_ss_mass,
        "sze2023_truncated_free_S_ssa_U17": {
            "full_Tge_m30": round(float(10.0 ** sz_free_u17["theta"][1]), 2),
            "trunc_Tge_m23": round(float(10.0 ** sz_t23_u17["theta"][1]), 2),
            "trunc_Tge_m21": round(float(10.0 ** sz_t21_u17["theta"][1]), 2),
        },
        "coarse_organic_enrichment_and_mie_impossibility": org_sensitivity,
        "stations_multiyear_optical_bounds": neph_station_bounds,
        "matched_81_pm10_summary": {
            "by_station": {k: int(v) for k, v in ok81_opt["station"].value_counts().sort_index().items()},
            "sc550_pm10_med_Mm1": round(float(ok81_opt["pm10_f"].median()), 2),
            "sc550_pm10_max_Mm1": round(float(ok81_opt["pm10_f"].max()), 2),
            "S_sub_plus_2p45_PM10_med": round(float(ok81_opt["S_opt_pm10_bound"].median()), 2),
            "S_sub_plus_2p45_PM10_IQR": [round(float(ok81_opt["S_opt_pm10_bound"].quantile(0.25)), 2),
                                         round(float(ok81_opt["S_opt_pm10_bound"].quantile(0.75)), 2)],
            "S_sub_plus_2p45_PM10_p90": round(float(ok81_opt["S_opt_pm10_bound"].quantile(0.90)), 2),
            "S_sub_plus_2p45_PM10_max": round(float(ok81_opt["S_opt_pm10_bound"].max()), 2),
            "S_sub_plus_poly_PM10_med": round(float(ok81_opt["S_opt_pm10_poly"].median()), 2),
            "S_sub_plus_poly_PM10_max": round(float(ok81_opt["S_opt_pm10_poly"].max()), 2),
            "dualcut_67_coarse_sc550_med_Mm1": round(float(ok67_crs["crs_f"].median()), 2),
            "dualcut_67_S_sub_plus_2p45_coarse_med": round(float(ok67_crs["S_opt_crs_bound"].median()), 2),
            "dualcut_67_S_sub_plus_2p45_coarse_IQR": [round(float(ok67_crs["S_opt_crs_bound"].quantile(0.25)), 2),
                                                      round(float(ok67_crs["S_opt_crs_bound"].quantile(0.75)), 2)],
            "dualcut_67_S_sub_plus_2p45_coarse_max": round(float(ok67_crs["S_opt_crs_bound"].max()), 2),
            "dualcut_67_S_sub_plus_poly_coarse_med": round(float(ok67_crs["S_opt_crs_poly"].median()), 2),
            "dualcut_67_S_sub_plus_poly_coarse_max": round(float(ok67_crs["S_opt_crs_poly"].max()), 2),
            "alert_16_missing_2016_HV_S_sub_plus_2p45_coarse_med": round(float(al16_gap["S_opt_crs_bound"].median()), 2),
            "alert_16_missing_2016_HV_S_sub_plus_2p45_coarse_max": round(float(al16_gap["S_opt_crs_bound"].max()), 2),
            "alert_16_missing_2016_HV_S_sub_plus_2p45_PM10_med": round(float(al16_gap["S_opt_pm10_bound"].median()), 2),
            "alert_16_missing_2016_HV_S_sub_plus_2p45_PM10_max": round(float(al16_gap["S_opt_pm10_bound"].max()), 2),
        },
        "correlations_N_INP_vs_scattering": ac_opt_corrs,
        "sze2023_villum_independent_na_check": {
            "n_matched_cov50": int(len(ok_sz136)),
            "n_total_filters": int(len(df_sz_na)),
            "Na_med_ugm3": round(float(ok_sz136["Na_f"].median()), 4),
            "Na_IQR_ugm3": [round(float(ok_sz136["Na_f"].quantile(0.25)), 4),
                            round(float(ok_sz136["Na_f"].quantile(0.75)), 4)],
            "Na_max_ugm3": round(float(ok_sz136["Na_f"].max()), 4),
            "S_cmax_ge500_med": round(sz_cmax_med, 2),
            "S_cmax_ge500_max": round(sz_cmax_max, 2),
            "S_combined_hard_bound_med": round(vil_sub_med + sz_cmax_med, 2),
            "free_S_ssa_3comp_U17_um2cm3": round(float(10.0 ** sz_free_u17["theta"][1]), 2),
            "free_S_ssa_3comp_KF_um2cm3": round(float(10.0 ** sz_free_kf["theta"][1]), 2),
            "correlations_N_INP_vs_Na": sz_na_corrs,
        },
        "gruvebadet_sealevel_impactor_69": gruvebadet_sealevel_impactor,
    }
    print(f"  Arctic Coastal Mie Optical Cross-Check ({ac_optical_and_sze2023['total_neph_hours_3stations']} hr; {len(ok81_opt)}/92 PM10, {len(ok67_crs)} dual-cut; {n_either_89}/103 total Na+ or optical):")
    print(f"    Mie 550 nm Q_min (0.5-10 um, 500pt): NaCl={q_nacl.min():.3f} (<= {k_mie_nacl:.2f} um^2/cm^3 per Mm^-1), Org={q_org.min():.3f} (<= {4/q_org.min():.2f}), Poly(sg=1.5)={q_eff_poly_min:.3f} (<= {k_mie_poly:.2f}); 67 dual-cut med={ac_optical_and_sze2023['matched_81_pm10_summary']['dualcut_67_S_sub_plus_2p45_coarse_med']:.2f}, max={ac_optical_and_sze2023['matched_81_pm10_summary']['dualcut_67_S_sub_plus_2p45_coarse_max']:.2f}; 81 PM10 med={ac_optical_and_sze2023['matched_81_pm10_summary']['S_sub_plus_2p45_PM10_med']:.2f}, max={ac_optical_and_sze2023['matched_81_pm10_summary']['S_sub_plus_2p45_PM10_max']:.2f} (poly max {ac_optical_and_sze2023['matched_81_pm10_summary']['S_sub_plus_poly_PM10_max']:.2f})")
    print(f"  Sea-Level Gruvebadet 6-Stage Impactor (PANGAEA.928104-928106, n={len(df_gvb_s)}): Na+ med={gvb_seas['ALL']['Na_tot_med_ugm3']:.3f} ug/m3 (96.3% >=0.49um); S_coarse(0.49-10um) dry={gvb_seas['ALL']['S_coarse_0p49_10um_dry_med']:.2f} (max {gvb_seas['ALL']['S_coarse_0p49_10um_dry_max']:.2f}), 75-80%RH={gvb_seas['ALL']['S_coarse_0p49_10um_rh_med']:.2f} (max {gvb_seas['ALL']['S_coarse_0p49_10um_rh_max']:.2f}); S_tot(6-stage)={gvb_seas['ALL']['S_tot_6stage_dry_med']:.2f}-{gvb_seas['ALL']['S_tot_6stage_rh_med']:.2f} um^2/cm^3")
    print(f"  Sze (2023) Villum 2018-2020 Na+ ({len(ok_sz136)}/181 matched): Na med={ok_sz136['Na_f'].median():.3f} (S_cmax={sz_cmax_med:.2f}); free S_SSA U17={10**sz_free_u17['theta'][1]:.2f}, KF={10**sz_free_kf['theta'][1]:.1f}; rho(-15C)={sz_na_corrs['-15']['spearman_rho']:+.3f} (p={sz_na_corrs['-15']['p_spearman']:.1e})")

    # -----------------------------------------------------------------------
    # 12. STEP 10: Non-parametric 1K-bin Tobit oracle floor & seasonal sharing CV
    # -----------------------------------------------------------------------
    print("\n=== STEP 10: NON-PARAMETRIC 1K TOBIT ORACLE FLOOR & SEASONAL SHARING CV ===")
    oracle_floor = {}
    for dom_name in ("Arctic_Coastal", "Arctic_Ocean_ship", "Antarctic"):
        sub = df[(df["region"] == dom_name) if dom_name != "Antarctic" else (df["station"] == "NeumayerIII")].copy().reset_index(drop=True)
        fids = np.array(sorted(sub["filter_id"].unique()))
        rng_d = np.random.default_rng(100 + len(dom_name))
        rng_d.shuffle(fids)
        sub["fold"] = sub["filter_id"].map({fid: i % 5 for i, fid in enumerate(fids)})
        preds_ora = np.zeros(len(sub))
        for f in range(5):
            tr, te = sub[sub["fold"] != f], sub[sub["fold"] == f]
            T_tr, y_tr, lod_tr, rlim_tr, cens_tr = encode_obs(tr)
            uT = np.sort(np.unique(T_tr))
            t2i = {t: i for i, t in enumerate(uT)}
            idx_tr = np.array([t2i[t] for t in T_tr])
            fp2 = fit_poly_tobit(tr, 2)
            x0 = np.log10(pred_poly_tobit(fp2, uT)).tolist() + [fp2["theta"][-1]]
            bnds = [(-12.0, 5.0)] * len(uT) + [(0.15, 2.0)]
            res_o = minimize(
                lambda th: tobit_nll(th[:-1][idx_tr], th[-1], y_tr, lod_tr, cens_tr, rlim_tr) + 1e-4 * float(np.sum(np.diff(th[:-1]) ** 2)),
                x0, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-10, "maxiter": 400}
            )
            preds_ora[sub["fold"] == f] = 10.0 ** np.interp(te["T_bin"].values.astype(float), uT, res_o.x[:-1])
        oracle_floor[dom_name] = eval_metrics(sub, preds_ora)
        print(f"  Oracle_1K_bin {dom_name:18s}: RMSE={oracle_floor[dom_name]['rmse_log10']:.4f} NLL/obs={oracle_floor[dom_name]['tobit_nll_per_obs']:.4f}")

    # Season-aware 5-fold CV on Arctic Coastal (exact same 5 folds as Step 2!)
    fids_ac2 = np.array(sorted(ac["filter_id"].unique()))
    rng_ac2 = np.random.default_rng(100 + len("Arctic_Coastal"))
    rng_ac2.shuffle(fids_ac2)
    ac_f2 = ac["filter_id"].map({fid: i % 5 for i, fid in enumerate(fids_ac2)}).values
    seasonal_cv_ac = {}
    for label, kind in [
        ("SharedDust_SeasBio_U17_5p", "u17_sb"),
        ("Season_3comp_U17_fix_8p", "u17"),
        ("Season_3comp_KF_fix_8p", "kf"),
        ("Season_Tobit_quad_T_12p", "quad"),
        ("Season_Tobit_cubic_T_16p", "cubic"),
    ]:
        preds = np.zeros(len(ac))
        for f in range(5):
            tr, te = ac[ac_f2 != f], ac[ac_f2 == f]
            if kind == "u17_sb":
                T_tr, y_tr, lod_tr, rlim_tr, cens_tr = encode_obs(tr)
                si_tr = tr["season"].map({"DJF": 0, "MAM": 1, "JJA": 2, "SON": 3}).values
                bd = dust_basis_L(T_tr, "U17")
                bs = S_ssa_zsm * _sat_basis(ns_mccluskey2018_ssa(T_tr), D_SSA_EFF_M)
                bb = phi_bio_sigmoid(T_tr, T_mid=T_mid_opt, steep=steep_opt)
                res_sb = minimize(
                    lambda th: tobit_nll(np.log10(np.maximum((10.0 ** th[0]) * bd + bs + ((10.0 ** th[1:5])[si_tr]) * bb, 1e-18)), th[5], y_tr, lod_tr, cens_tr, rlim_tr) + 1e-4 * float(np.sum(th[:5] ** 2)),
                    [-1.5, -3.0, -3.0, -2.3, -2.7, 0.55], method="L-BFGS-B", bounds=[(-8, 5)] + [(-8, 1)] * 4 + [(0.15, 2.0)]
                )
                th = res_sb.x
                T_te = te["T_bin"].values.astype(float)
                si_te = te["season"].map({"DJF": 0, "MAM": 1, "JJA": 2, "SON": 3}).values
                preds[ac_f2 == f] = (
                    (10.0 ** th[0]) * dust_basis_L(T_te, "U17")
                    + S_ssa_zsm * _sat_basis(ns_mccluskey2018_ssa(T_te), D_SSA_EFF_M)
                    + ((10.0 ** th[1:5])[si_te]) * phi_bio_sigmoid(T_te, T_mid=T_mid_opt, steep=steep_opt)
                )
            else:
                for se in ("DJF", "MAM", "JJA", "SON"):
                    tr_s = tr[tr["season"] == se]
                    m_te = (ac_f2 == f) & (ac["season"].values == se)
                    T_te = ac.loc[m_te, "T_bin"].values.astype(float)
                    if kind == "quad":
                        preds[m_te] = pred_poly_tobit(fit_poly_tobit(tr_s, 2), T_te)
                    elif kind == "cubic":
                        preds[m_te] = pred_poly_tobit(fit_poly_tobit(tr_s, 3), T_te)
                    elif kind == "u17":
                        preds[m_te] = pred_species(fit_species_tobit(tr_s, "3comp_U17", fixed_ssa=S_ssa_zsm, multi_start=False), T_te)
                    elif kind == "kf":
                        preds[m_te] = pred_species(fit_species_tobit(tr_s, "3comp_KF", fixed_ssa=S_ssa_zsm, multi_start=False), T_te)
        seasonal_cv_ac[label] = eval_metrics(ac, preds)
        print(f"  AC seasonal CV {label:26s}: RMSE={seasonal_cv_ac[label]['rmse_log10']:.4f} NLL/obs={seasonal_cv_ac[label]['tobit_nll_per_obs']:.4f}")

    # 12b. STEP 10b: Paired filter-cluster bootstrap (B=2000) & Wilcoxon signed-rank tests vs baselines
    print("\n=== STEP 10b: PAIRED FILTER-LEVEL SIGNIFICANCE TESTS VS STRONGER BASELINES ===")

    def _fit_pred_pair(tr, te, mname, s_fix=None):
        T_te = te["T_bin"].values.astype(float)
        if mname.startswith("Tobit_"):
            deg = {"Tobit_linear_T": 1, "Tobit_quad_T": 2, "Tobit_cubic_T": 3}[mname]
            ft = fit_poly_tobit(tr, deg)
            return pred_poly_tobit(ft, T_te), float(ft["theta"][-1])
        elif mname in ("KF_Atkinson2013", "Dust_Ullrich2017", "Dust_Herbert2025_opt"):
            ft = fit_species_tobit(tr, mode=mname, T_mid=T_mid_opt, steep=steep_opt, multi_start=True)
            return pred_species(ft, T_te, T_mid=T_mid_opt, steep=steep_opt), float(ft["theta"][-1])
        elif mname == "3comp_U17_fixedSSA":
            ft = fit_species_tobit(tr, mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=s_fix, multi_start=True)
            return pred_species(ft, T_te, T_mid=T_mid_opt, steep=steep_opt), float(ft["theta"][-1])
        elif mname == "3comp_U17_freeSSA":
            ft = fit_species_tobit(tr, mode="3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=None, multi_start=True)
            return pred_species(ft, T_te, T_mid=T_mid_opt, steep=steep_opt), float(ft["theta"][-1])
        elif mname == "3comp_KF_fixedSSA":
            ft = fit_species_tobit(tr, mode="3comp_KF", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=s_fix, multi_start=True)
            return pred_species(ft, T_te, T_mid=T_mid_opt, steep=steep_opt), float(ft["theta"][-1])
        raise ValueError(mname)

    def _paired_filter_compare(df_ev, pA, sA, pB, sB):
        d_ev = df_ev.copy()
        lpA = np.log10(np.maximum(pA, 1e-18))
        lpB = np.log10(np.maximum(pB, 1e-18))
        ok = d_ev["cens"].values == "ok"
        y_ok = np.log10(d_ev["N_INP_L"].clip(lower=1e-18).values)
        d_ev["seA"] = np.where(ok, (lpA - y_ok) ** 2, np.nan)
        d_ev["seB"] = np.where(ok, (lpB - y_ok) ** 2, np.nan)
        T, y, lod, rlim, cens = encode_obs(d_ev)
        d_ev["nllA"] = [tobit_nll(lpA[i:i+1], sA[i], y[i:i+1], lod[i:i+1], cens[i:i+1], rlim[i:i+1]) for i in range(len(d_ev))]
        d_ev["nllB"] = [tobit_nll(lpB[i:i+1], sB[i], y[i:i+1], lod[i:i+1], cens[i:i+1], rlim[i:i+1]) for i in range(len(d_ev))]
        fg = d_ev.groupby("filter_id").agg(
            sseA=("seA", "sum"), sseB=("seB", "sum"), n_ok=("seA", "count"),
            nllA=("nllA", "sum"), nllB=("nllB", "sum"), n_all=("nllA", "count"),
        )
        fg_ok = fg[fg["n_ok"] > 0]
        dmse = (fg_ok["sseA"] / fg_ok["n_ok"]) - (fg_ok["sseB"] / fg_ok["n_ok"])
        dnll = (fg["nllA"] / fg["n_all"]) - (fg["nllB"] / fg["n_all"])
        p_mse = float(wilcoxon(dmse).pvalue) if np.any(dmse != 0) else 1.0
        p_nll = float(wilcoxon(dnll).pvalue) if np.any(dnll != 0) else 1.0
        rng_p = np.random.default_rng(42)
        n_f = len(fg)
        sseA_v, sseB_v, nok_v = fg["sseA"].values, fg["sseB"].values, fg["n_ok"].values
        nllA_v, nllB_v, nall_v = fg["nllA"].values, fg["nllB"].values, fg["n_all"].values
        d_rmse = float(np.sqrt(sseA_v.sum() / nok_v.sum()) - np.sqrt(sseB_v.sum() / nok_v.sum()))
        d_nll_obs = float((nllA_v.sum() - nllB_v.sum()) / nall_v.sum())
        idx = rng_p.integers(0, n_f, size=(2000, n_f))
        b_dr = np.sqrt(sseA_v[idx].sum(axis=1) / nok_v[idx].sum(axis=1)) - np.sqrt(sseB_v[idx].sum(axis=1) / nok_v[idx].sum(axis=1))
        b_dn = (nllA_v[idx].sum(axis=1) - nllB_v[idx].sum(axis=1)) / nall_v[idx].sum(axis=1)
        ci_r = np.percentile(b_dr, [2.5, 97.5])
        ci_n = np.percentile(b_dn, [2.5, 97.5])
        return {
            "n_filters": int(n_f),
            "n_ok_filters": int(len(fg_ok)),
            "delta_rmse": round(d_rmse, 4),
            "delta_rmse_ci95": [round(float(ci_r[0]), 4), round(float(ci_r[1]), 4)],
            "wilcoxon_p_mse": float(f"{p_mse:.3e}"),
            "delta_nll_per_obs": round(d_nll_obs, 4),
            "delta_nll_ci95": [round(float(ci_n[0]), 4), round(float(ci_n[1]), 4)],
            "wilcoxon_p_nll": float(f"{p_nll:.3e}"),
        }

    paired_tests = {"cv_5fold": {}, "extrapolation": {}}
    var_decomp = {}
    dom_ssa_map = {"Arctic_Coastal": S_ssa_zsm, "Arctic_Ocean_ship": 12.0, "Antarctic": 0.15}
    for dom_name in ("Arctic_Coastal", "Arctic_Ocean_ship", "Antarctic"):
        sub = df[(df["region"] == dom_name) if dom_name != "Antarctic" else (df["station"] == "NeumayerIII")].copy().reset_index(drop=True)
        fids = np.array(sorted(sub["filter_id"].unique()))
        rng_d = np.random.default_rng(100 + len(dom_name))
        rng_d.shuffle(fids)
        sub["fold"] = sub["filter_id"].map({fid: i % 5 for i, fid in enumerate(fids)})
        mlist = ["Tobit_linear_T", "Tobit_quad_T", "Tobit_cubic_T", "KF_Atkinson2013",
                 "Dust_Ullrich2017", "Dust_Herbert2025_opt", "3comp_U17_fixedSSA", "3comp_KF_fixedSSA"]
        pr_m = {m: np.zeros(len(sub)) for m in mlist}
        sg_m = {m: np.zeros(len(sub)) for m in mlist}
        for f in range(5):
            tr, te = sub[sub["fold"] != f], sub[sub["fold"] == f]
            mk = (sub["fold"] == f).values
            for m in mlist:
                pm, sm = _fit_pred_pair(tr, te, m, s_fix=dom_ssa_map[dom_name])
                pr_m[m][mk] = pm
                sg_m[m][mk] = sm
        dom_res = {}
        for base in ("Dust_Herbert2025_opt", "Tobit_quad_T", "Tobit_cubic_T"):
            dom_res[f"3comp_U17_fix_vs_{base}"] = _paired_filter_compare(
                sub, pr_m["3comp_U17_fixedSSA"], sg_m["3comp_U17_fixedSSA"], pr_m[base], sg_m[base]
            )
        if dom_name == "Antarctic":
            for base in ("Dust_Herbert2025_opt", "Tobit_quad_T", "Tobit_cubic_T"):
                dom_res[f"3comp_KF_fix_vs_{base}"] = _paired_filter_compare(
                    sub, pr_m["3comp_KF_fixedSSA"], sg_m["3comp_KF_fixedSSA"], pr_m[base], sg_m[base]
                )
        paired_tests["cv_5fold"][dom_name] = dom_res

        # STEP 10d: Within-filter spectral-shape vs between-filter vertical-shift variance decomposition
        vd_dom = {}
        ok_mask = sub["cens"].values == "ok"
        ok_base = sub.loc[ok_mask, ["filter_id", "N_INP_L"]].copy()
        y_ok_log = np.log10(ok_base["N_INP_L"].clip(lower=1e-18).values)
        for m in mlist:
            res_ok = np.log10(np.maximum(pr_m[m][ok_mask], 1e-18)) - y_ok_log
            ok_base["res"] = res_ok
            cnt_f = ok_base.groupby("filter_id")["res"].transform("count")
            ok3 = ok_base[cnt_f >= 3]
            fmean = ok3.groupby("filter_id")["res"].transform("mean")
            r_shp = ok3["res"] - fmean
            vd_dom[m] = {
                "rmse_tot": round(float(np.sqrt(np.mean(res_ok ** 2))), 4),
                "rmse_between": round(float(np.sqrt(np.mean(fmean ** 2))), 4),
                "var_frac_between_pct": round(float(100.0 * np.mean(fmean ** 2) / np.mean(ok3["res"] ** 2)), 1),
                "rmse_shape": round(float(np.sqrt(np.mean(r_shp ** 2))), 4),
            }
        var_decomp[dom_name] = vd_dom
        print(f"  VarDecomp {dom_name:18s}: U17_fix btw={vd_dom['3comp_U17_fixedSSA']['var_frac_between_pct']:.1f}% shape={vd_dom['3comp_U17_fixedSSA']['rmse_shape']:.4f} | Cubic shape={vd_dom['Tobit_cubic_T']['rmse_shape']:.4f} | H25 shape={vd_dom['Dust_Herbert2025_opt']['rmse_shape']:.4f} | KF_only shape={vd_dom['KF_Atkinson2013']['rmse_shape']:.4f}")

    for ex_name, tr_ex, te_ex, s_ex in [
        ("AC_to_PS106_ALL", ac, ps, S_ssa_zsm),
        ("AC_to_PS106_Tle_m24", ac, ps[ps["T_bin"] <= -24].copy().reset_index(drop=True), S_ssa_zsm),
        ("PS106_Tge_m20_to_Tlt_m20", ps[ps["T_bin"] >= -20].copy().reset_index(drop=True),
         ps[ps["T_bin"] < -20].copy().reset_index(drop=True), 12.0),
    ]:
        p_u, s_u = _fit_pred_pair(tr_ex, te_ex, "3comp_U17_fixedSSA", s_fix=s_ex)
        ex_res = {}
        for base in ("Tobit_linear_T", "Tobit_quad_T", "Tobit_cubic_T", "Dust_Herbert2025_opt"):
            p_b, s_b = _fit_pred_pair(tr_ex, te_ex, base, s_fix=s_ex)
            ex_res[f"3comp_U17_fix_vs_{base}"] = _paired_filter_compare(
                te_ex, p_u, np.full(len(te_ex), s_u), p_b, np.full(len(te_ex), s_b)
            )
        paired_tests["extrapolation"][ex_name] = ex_res
        r_q = ex_res["3comp_U17_fix_vs_Tobit_quad_T"]
        r_c = ex_res["3comp_U17_fix_vs_Tobit_cubic_T"]
        r_h = ex_res["3comp_U17_fix_vs_Dust_Herbert2025_opt"]
        print(f"  {ex_name:24s}: vs Quad dRMSE={r_q['delta_rmse']:+.3f} (p={r_q['wilcoxon_p_mse']:.1e}), vs Cubic {r_c['delta_rmse']:+.3f} (p={r_c['wilcoxon_p_mse']:.1e}), vs H25 {r_h['delta_rmse']:+.3f} (p={r_h['wilcoxon_p_mse']:.1e})")

    # 12c. STEP 10c: External unseen-years validation on Sze et al. (2023) Villum (2018-2020, 181 filters, PANGAEA.953838)
    print("\n=== STEP 10c: EXTERNAL UNSEEN-YEARS VALIDATION — WEX 2019 AC (-23..-2C) -> SZE 2023 VILLUM (2018-2020, -30..-4C) ===")
    sze = pd.read_csv(os.path.join(DATA_DIR, "villum_sze2023_1K.csv"))
    sze_in = sze[sze["T_bin"] >= -23].copy().reset_index(drop=True)
    sze_ex = sze[sze["T_bin"] <= -24].copy().reset_index(drop=True)
    sze_metrics = {}
    sze_preds, sze_sigs = {}, {}
    for m in ("Tobit_linear_T", "Tobit_quad_T", "Tobit_cubic_T", "KF_Atkinson2013",
              "Dust_Ullrich2017", "Dust_Herbert2025_opt", "3comp_U17_fixedSSA", "3comp_U17_freeSSA", "3comp_KF_fixedSSA"):
        pm, sm = _fit_pred_pair(ac, sze, m, s_fix=S_ssa_zsm)
        sze_preds[m], sze_sigs[m] = pm, sm
        m_all = eval_metrics(sze, pm)
        m_in = eval_metrics(sze_in, pm[sze["T_bin"].values >= -23])
        m_ex = eval_metrics(sze_ex, pm[sze["T_bin"].values <= -24])
        sze_metrics[m] = {
            "all_T_rmse": m_all["rmse_log10"], "all_T_mbe": m_all["mbe_log10"],
            "in_range_Tge_m23_rmse": m_in["rmse_log10"], "in_range_Tge_m23_mbe": m_in["mbe_log10"],
            "extrap_Tle_m24_rmse": m_ex["rmse_log10"], "extrap_Tle_m24_mbe": m_ex["mbe_log10"],
        }
        print(f"  Sze2023 {m:22s} | ALL={m_all['rmse_log10']:.3f} (MBE {m_all['mbe_log10']:+.3f}) | In={m_in['rmse_log10']:.3f} | Extrap(T<=-24)={m_ex['rmse_log10']:.3f} (MBE {m_ex['mbe_log10']:+.3f})")

    sze_paired_all, sze_paired_ex = {}, {}
    mk_ex = sze["T_bin"].values <= -24
    for base in ("Tobit_linear_T", "Tobit_quad_T", "Tobit_cubic_T", "Dust_Herbert2025_opt"):
        sze_paired_all[f"3comp_U17_fix_vs_{base}"] = _paired_filter_compare(
            sze, sze_preds["3comp_U17_fixedSSA"], np.full(len(sze), sze_sigs["3comp_U17_fixedSSA"]),
            sze_preds[base], np.full(len(sze), sze_sigs[base])
        )
        sze_paired_ex[f"3comp_U17_fix_vs_{base}"] = _paired_filter_compare(
            sze_ex, sze_preds["3comp_U17_fixedSSA"][mk_ex], np.full(len(sze_ex), sze_sigs["3comp_U17_fixedSSA"]),
            sze_preds[base][mk_ex], np.full(len(sze_ex), sze_sigs[base])
        )
    # Seasonal zero-shot transfer: Wex 2019 (DJF/MAM/JJA/SON) -> Sze 2023 Villum (2018-2020, 181 filters)
    T_ac_s, y_ac_s, lod_ac_s, rlim_ac_s, cens_ac_s = encode_obs(ac)
    si_ac_s = ac["season"].map({"DJF": 0, "MAM": 1, "JJA": 2, "SON": 3}).values
    bd_ac_s = dust_basis_L(T_ac_s, "U17")
    bs_ac_s = S_ssa_zsm * _sat_basis(ns_mccluskey2018_ssa(T_ac_s), D_SSA_EFF_M)
    bb_ac_s = phi_bio_sigmoid(T_ac_s, T_mid=T_mid_opt, steep=steep_opt)
    res_sb_full = minimize(
        lambda th: tobit_nll(np.log10(np.maximum((10.0 ** th[0]) * bd_ac_s + bs_ac_s + ((10.0 ** th[1:5])[si_ac_s]) * bb_ac_s, 1e-18)), th[5], y_ac_s, lod_ac_s, cens_ac_s, rlim_ac_s) + 1e-4 * float(np.sum(th[:5] ** 2)),
        [-1.5, -3.0, -3.0, -2.3, -2.7, 0.55], method="L-BFGS-B", bounds=[(-8, 5)] + [(-8, 1)] * 4 + [(0.15, 2.0)],
    )
    th_sbf = res_sb_full.x
    T_sz_v = sze["T_bin"].values.astype(float)
    si_sz_v = sze["season"].map({"DJF": 0, "MAM": 1, "JJA": 2, "SON": 3}).values
    p_sz_sb = (
        (10.0 ** th_sbf[0]) * dust_basis_L(T_sz_v, "U17")
        + S_ssa_zsm * _sat_basis(ns_mccluskey2018_ssa(T_sz_v), D_SSA_EFF_M)
        + ((10.0 ** th_sbf[1:5])[si_sz_v]) * phi_bio_sigmoid(T_sz_v, T_mid=T_mid_opt, steep=steep_opt)
    )
    sig_sz_sb = np.full(len(sze), float(th_sbf[5]))
    seas_sz_preds = {"SharedDust_SeasBio_U17_5p": (p_sz_sb, sig_sz_sb)}
    for m_label, m_kind in [
        ("Season_3comp_U17_fix_8p", "u17"),
        ("Season_3comp_KF_fix_8p", "kf"),
        ("Season_Dust_H25opt_4p", "h25"),
        ("Season_Tobit_quad_T_12p", "quad"),
        ("Season_Tobit_cubic_T_16p", "cubic"),
    ]:
        p_tmp = np.zeros(len(sze))
        s_tmp = np.zeros(len(sze))
        for se in ("DJF", "MAM", "JJA", "SON"):
            tr_s = ac[ac["season"] == se]
            mk_s = sze["season"].values == se
            Ts = sze.loc[mk_s, "T_bin"].values.astype(float)
            if m_kind == "quad":
                ft_s = fit_poly_tobit(tr_s, 2); p_tmp[mk_s] = pred_poly_tobit(ft_s, Ts); s_tmp[mk_s] = ft_s["theta"][-1]
            elif m_kind == "cubic":
                ft_s = fit_poly_tobit(tr_s, 3); p_tmp[mk_s] = pred_poly_tobit(ft_s, Ts); s_tmp[mk_s] = ft_s["theta"][-1]
            elif m_kind == "u17":
                ft_s = fit_species_tobit(tr_s, "3comp_U17", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=S_ssa_zsm); p_tmp[mk_s] = pred_species(ft_s, Ts, T_mid=T_mid_opt, steep=steep_opt); s_tmp[mk_s] = ft_s["theta"][-1]
            elif m_kind == "kf":
                ft_s = fit_species_tobit(tr_s, "3comp_KF", T_mid=T_mid_opt, steep=steep_opt, fixed_ssa=S_ssa_zsm); p_tmp[mk_s] = pred_species(ft_s, Ts, T_mid=T_mid_opt, steep=steep_opt); s_tmp[mk_s] = ft_s["theta"][-1]
            elif m_kind == "h25":
                ft_s = fit_species_tobit(tr_s, "Dust_Herbert2025_opt", T_mid=T_mid_opt, steep=steep_opt); p_tmp[mk_s] = pred_species(ft_s, Ts, T_mid=T_mid_opt, steep=steep_opt); s_tmp[mk_s] = ft_s["theta"][-1]
        seas_sz_preds[m_label] = (p_tmp, s_tmp)

    sze_seas_metrics = {}
    for m_label, (pm, sm) in seas_sz_preds.items():
        m_a = eval_metrics(sze, pm)
        m_e = eval_metrics(sze_ex, pm[mk_ex])
        by_se = {se: eval_metrics(sze[sze["season"] == se], pm[sze["season"].values == se])["rmse_log10"] for se in ("DJF", "MAM", "JJA", "SON")}
        sze_seas_metrics[m_label] = {"all_T_rmse": m_a["rmse_log10"], "extrap_Tle_m24_rmse": m_e["rmse_log10"], "by_season_rmse": by_se}
    sze_seas_paired = {}
    for base in ("Season_Tobit_quad_T_12p", "Season_Tobit_cubic_T_16p", "Season_Dust_H25opt_4p", "Season_3comp_U17_fix_8p"):
        sze_seas_paired[f"SharedDust_5p_vs_{base}"] = _paired_filter_compare(
            sze, seas_sz_preds["SharedDust_SeasBio_U17_5p"][0], seas_sz_preds["SharedDust_SeasBio_U17_5p"][1],
            seas_sz_preds[base][0], seas_sz_preds[base][1]
        )

    ext_val_sze2023 = {
        "doi": "10.1594/PANGAEA.953838",
        "n_filters": int(sze["filter_id"].nunique()),
        "n_bins_all": int(len(sze)),
        "n_bins_in_range": int(len(sze_in)),
        "n_bins_extrap_Tle_m24": int(len(sze_ex)),
        "n_filters_extrap_Tle_m24": int(sze_ex["filter_id"].nunique()),
        "season_filter_counts": {k: int(v) for k, v in sze.groupby("season")["filter_id"].nunique().items()},
        "models": sze_metrics,
        "paired_tests_all": sze_paired_all,
        "paired_tests_extrap_Tle_m24": sze_paired_ex,
        "seasonal_transfer_models": sze_seas_metrics,
        "seasonal_transfer_paired_all": sze_seas_paired,
    }
    print(f"  Sze2023 paired ALL (n=181): vs Quad {sze_paired_all['3comp_U17_fix_vs_Tobit_quad_T']['delta_rmse']:+.3f} (p={sze_paired_all['3comp_U17_fix_vs_Tobit_quad_T']['wilcoxon_p_mse']:.1e}), vs Cubic {sze_paired_all['3comp_U17_fix_vs_Tobit_cubic_T']['delta_rmse']:+.3f} (p={sze_paired_all['3comp_U17_fix_vs_Tobit_cubic_T']['wilcoxon_p_mse']:.1e}), vs H25 {sze_paired_all['3comp_U17_fix_vs_Dust_Herbert2025_opt']['delta_rmse']:+.3f} (p={sze_paired_all['3comp_U17_fix_vs_Dust_Herbert2025_opt']['wilcoxon_p_mse']:.1e})")
    print(f"  Sze2023 paired T<=-24 (n=59): vs Quad {sze_paired_ex['3comp_U17_fix_vs_Tobit_quad_T']['delta_rmse']:+.3f} (p={sze_paired_ex['3comp_U17_fix_vs_Tobit_quad_T']['wilcoxon_p_mse']:.1e}), vs Cubic {sze_paired_ex['3comp_U17_fix_vs_Tobit_cubic_T']['delta_rmse']:+.3f} (p={sze_paired_ex['3comp_U17_fix_vs_Tobit_cubic_T']['wilcoxon_p_mse']:.1e}), vs H25 {sze_paired_ex['3comp_U17_fix_vs_Dust_Herbert2025_opt']['delta_rmse']:+.3f} (p={sze_paired_ex['3comp_U17_fix_vs_Dust_Herbert2025_opt']['wilcoxon_p_mse']:.1e})")
    print(f"  Sze2023 SEASONAL transfer (n=181): SharedDust_5p={sze_seas_metrics['SharedDust_SeasBio_U17_5p']['all_T_rmse']:.3f} (T<=-24 {sze_seas_metrics['SharedDust_SeasBio_U17_5p']['extrap_Tle_m24_rmse']:.3f}) vs SeasonQuad_12p={sze_seas_metrics['Season_Tobit_quad_T_12p']['all_T_rmse']:.3f} (p={sze_seas_paired['SharedDust_5p_vs_Season_Tobit_quad_T_12p']['wilcoxon_p_mse']:.1e}) vs SeasonCubic_16p={sze_seas_metrics['Season_Tobit_cubic_T_16p']['all_T_rmse']:.3f} (p={sze_seas_paired['SharedDust_5p_vs_Season_Tobit_cubic_T_16p']['wilcoxon_p_mse']:.1e})")

    out = {
        "metadata": {
            "n_total_rows": int(len(df)),
            "n_unique_filters": int(df["filter_id"].nunique()),
            "n_positive_bins": int((df["cens"] == "ok").sum()),
            "n_left_censored_bins": int((df["cens"] == "left").sum()),
            "n_right_censored_bins": int((df["cens"] == "right").sum()),
            "S_ssa_zsm_um2cm3": round(float(S_ssa_zsm), 4),
            "S_ssa_cao_tot_um2cm3": round(float(S_ssa_cao_tot), 4),
            "bio_sigmoid_T_mid_C": T_mid_opt,
            "bio_sigmoid_steep_Kinv": steep_opt,
            "f_kf": F_KF_DEFAULT,
            "wilson2015_equiv_pmoc_ugm3_at_m20C": round(float(pmoc_eq_ug_m3), 5),
            "model_family_note": (
                "Clean 3-component (Dust + SSA + BIO) models evaluating Ullrich (2017) bulk dust (3comp_U17), "
                "Atkinson (2013) K-feldspar (3comp_KF), and Herbert (2025) optimized total dust (3comp_H25opt) "
                "separately (never adding Herbert 2025 onto K-feldspar or labeling it as organic), benchmarked "
                "against empirical censored Tobit linear/quadratic/cubic temperature polynomials."
            ),
        },
        "identifiability_diagnostics": ident_diag,
        "bio_sigmoid_grid": bio_grid,
        "ablations_5fold_cv": ablations,
        "cv_5seed_robustness": cv_seed_robust,
        "ps106_censoring_bias": censor_bias,
        "leave_one_station_out_AC": loso_station,
        "leave_one_season_out_AC": loso_season,
        "cross_campaign_and_extrapolation_cv": cross_camp,
        "profile_likelihood_ssa": profile_ssa,
        "seasonal_fits": seasonal_fits,
        "scenario_summary": scenario_summary,
        "neumayer_heat_validation": {
            "n_total_pairs": int(len(df_heat)),
            "n_filters": int(df_heat["sample_id"].nunique()),
            "n_Khea_gt_Kunh_total": n_k_rev,
            "n_pairs_T_ge_m14C": n_warm_14_pairs,
            "n_filters_T_ge_m14C": n_warm_14_filters,
            "bands": heat_summary,
        },
        "convergence_bootstrap": conv_boot,
        "convergence_tbin": conv_tbin,
        "dust_diameter_sensitivity_MAM": dd_sens,
        "colocated_aerosol_ps106": ps106_colocated,
        "colocated_aerosol_neumayer": nm_colocated,
        "colocated_aerosol_arctic_coastal": ac_colocated,
        "colocated_aerosol_arctic_coastal_sodium_coarse": ac_sodium_colocated,
        "colocated_aerosol_arctic_coastal_optical_and_sze2023_na": ac_optical_and_sze2023,
        "oracle_1K_bin_cv_floor": oracle_floor,
        "arctic_coastal_seasonal_cv": seasonal_cv_ac,
        "paired_baseline_tests": paired_tests,
        "variance_decomposition_5fold_cv": var_decomp,
        "external_validation_sze2023_villum": ext_val_sze2023,
        "herbert2025_table1_benchmark": {
            "Arctic_Harrison2019": {"rmse": 1.85, "mbe": -1.4},
            "Arctic_Atkinson2013": {"rmse": 1.69, "mbe": -0.8},
            "Arctic_OSullivan2014": {"rmse": 1.19, "mbe": 0.4},
            "Arctic_Optimized": {"rmse": 1.10, "mbe": 0.4},
            "Global_Optimized": {"rmse": 0.71, "mbe": 0.0, "delta_Pbias_C": -0.6},
            "SouthernOcean_Optimized": {"rmse": 0.54, "mbe": -0.2},
        },
    }
    with open(os.path.join(DATA_DIR, "model_results.json"), "w") as f:
        json.dump(out, f, indent=2)

    export_params = {
        "T_mid_C": T_mid_opt,
        "steep_Kinv": steep_opt,
        "f_kf": F_KF_DEFAULT,
        "S_ssa_zsm_um2cm3": round(float(S_ssa_zsm), 4),
        "S_ssa_cao_tot_um2cm3": round(float(S_ssa_cao_tot), 4),
        "note": "All fixed-SSA fits are conditional scenarios; unconstrained_free_fit entries are exported alongside.",
    }
    for dk in ("U17", "KF"):
        export_params[f"3comp_{dk}"] = {}
        for gname in ("Arctic_Coastal_MAM", "Arctic_Coastal_DJF", "Arctic_Coastal_JJA",
                      "Arctic_Coastal_SON", "Arctic_Coastal_ALL", "Arctic_Ocean_PS106_MJJ",
                      "Antarctic_NM_ALL"):
            rec = seasonal_fits[f"3comp_{dk}"][gname]
            export_params[f"3comp_{dk}"][gname] = {
                "conditional_fixed_ssa": {
                    k: rec["conditional_fixed_ssa"][k] for k in ("S_dust_um2cm3", "S_ssa_um2cm3", "A_bio_L")
                },
                "unconstrained_free_fit": {
                    k: rec["unconstrained_free_fit"][k] for k in ("S_dust_um2cm3", "S_ssa_um2cm3", "A_bio_L")
                },
            }
    with open(os.path.join(DATA_DIR, "fitted_inp_params.json"), "w") as f:
        json.dump(export_params, f, indent=2)

    elapsed = time.time() - t0
    print(f"\nSaved model_results.json, fitted_inp_params.json, spectral_predictions.csv in {elapsed:.1f} s")


if __name__ == "__main__":
    main()
