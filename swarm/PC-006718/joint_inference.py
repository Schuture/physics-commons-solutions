#!/usr/bin/env python3
"""
Module 4: Joint Bayesian / Monte Carlo consistency inference coupling:
  1. Multi-model global S-wave tomography (SEMUCB-WM1, SEISGLOB2, S40RTS)
     integrated lower-mantle deficits I = int (-dlnVs) dA [m^2] at z = 1800 km
     with synthetic-resolution amplitude recovery f_rec and effective conduit count N_eff.
  2. Mineral-physics & thermochemical trade-off (H1: pure thermal, H2: Fe-enriched LLSVP,
     H3: recycled oceanic crust MORB).
  3. Exact calibrated axisymmetric Stokes-Poiseuille velocity scaling C_geom(bc, gamma_eta, R)
     and compressible von Mises ascent retention surrogates trained across the expanded
     252-case PDE grid (dT_base in [250, 1400] K, B_r in [0, 0.65], R_base in [150, 400] km,
     dT_sub in [0, 300] K -> zero upper-edge dT_base and B_r clipping!) for
     L(200/1800), L(1000/1800), L(1800/2700), L(200/2700), conserved compositional
     buoyancy ratio evolution r_Br_200_1800 = B_r(200 km) / B_r(1800 km), and PDE-consistent
     1800/2700 temperature & radius ratios.
  4. Consistent physical basal excess-temperature limit dT_base(2700 km) <= 1280 K
     (matching the quoted Steinberger et al. 2025 CMB temperature drop dT_CMB = 1280 K,
     with sensitivity ablations at <=1000, <=1200, <=1400 K and PDE-consistent mapping).
  5. Uppermost-mantle swell buoyancy flux constraints from Hoggard et al. (2020)
     (S1 magmatic: 46.2 +/- 7.5 Mg/s; S2 all swells: 150 +/- 25 Mg/s; S3 flat plateau
     bridging S1..S2) with Liu et al. (2025, PMC12617514) swell-capture bias f_swell
     (baseline conservative [0.67, 1.0] + full Liu-2025 sensitivity [0.50, 0.67]).
  6. Core-mantle boundary heat-loss budget Q_CMB = 12 +/- 5 TW (truncated to [3, 25] TW),
     reporting posteriors BOTH before and after imposing Q_plume^CMB <= Q_CMB, posterior
     Q_CMB itself (upward conditioning shift), residual slab-rewarming sink
     Q_slab^CMB = Q_CMB - Q_plume^CMB, AND Q_1000 / Q_CMB vs. Zhang et al. (2026).

Includes comprehensive audits requested in review:
  - Tomography information-content audit (scaling I_obs x0.5/x2, wide I_obs [0.2x, 5x],
    dropping swell likelihood, dropping tomography completely, dropping CMB cap) showing
    that Q_CMB^plume and f_plume rest mainly on swell flux, CMB cap, and model priors,
    while tomography constrains the internal viscosity-velocity trade-off (eta_m, w).
  - 2D spherical forward-filtered Posterior Predictive Check (PPC) placing posterior
    model conduits at real hotspot locations on the 1800-km shell, filtering with
    SEMUCB-WM1-calibrated spherical-harmonic operators, and comparing component counts,
    areas, equivalent radii (R_med, R_max), amplitudes, and contour recovery directly
    against SEMUCB-WM1, SEISGLOB2, and S40RTS.
  - Consistent basal excess-temperature cap ablation (<=1000, <=1200, <=1280, <=1400 K,
    PDE-consistent r_dT/r_R, and pre-revision legacy comparison).
  - Geotherm, N_eff, unequal flux (CV=0.93), f_rec, f_swell ablations + MC convergence.
"""

import json
import os
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import RBFInterpolator
from scipy.stats import spearmanr

BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def fit_ascent_surrogates(ascent_json):
    """
    Fit smooth cubic RBF interpolators in normalized coordinates
    [dT_base, log(R_base), B_r, dT_sub/dT_base] across the 252-case
    von Mises ascent PDE grid (dT_base = 250..1400 K, B_r = 0..0.65).
    """
    cases = ascent_json["grid_cases"]
    pts = []
    pts_br = []
    targets = {
        "L_200_1800": [],
        "L_1800_2700": [],
        "L_200_2700": [],
        "L_1500_2700": [],
        "L_1000_1800": [],
        "r_dT_1800_2700": [],
        "r_R_1800_2700": [],
    }
    y_rbr = []
    y_dT_ratio_check = []
    for c in cases:
        if c["L_200_over_1800"] < 0.04 or c["L_1800_over_2700"] < 0.04 or c["L_200_over_2700"] < 0.03:
            continue
        p = c["params"]
        feat = [
            (p["dT_base"] - 800.0) / 400.0,
            np.log(p["R_base_km"] / 250.0) / 0.5,
            p["B_r"] / 0.30,
            (p["dT_sub"] / p["dT_base"]) / 0.30,
        ]
        pts.append(feat)
        targets["L_200_1800"].append(np.log(c["L_200_over_1800"]))
        targets["L_1800_2700"].append(np.log(c["L_1800_over_2700"]))
        targets["L_200_2700"].append(np.log(c["L_200_over_2700"]))
        L_1500_2700 = c["Q_H_1500_TW"] / max(c["Q_H_2700_TW"], 1e-12)
        targets["L_1500_2700"].append(np.log(max(L_1500_2700, 0.04)))
        L_1000_1800 = c["Q_H_1000_TW"] / max(c["Q_H_1800_TW"], 1e-12)
        targets["L_1000_1800"].append(np.log(max(L_1000_1800, 0.05)))
        targets["r_dT_1800_2700"].append(np.log(max(c["dT_max_1800"] / max(c["dT_max_2700"], 1e-6), 0.1)))
        targets["r_R_1800_2700"].append(np.log(max(c["R_eff_1800_km"] / max(c["R_eff_2700_km"], 1e-6), 0.5)))
        if p["B_r"] > 0.0 and c.get("B_r_eff_1800", 0.0) > 0.01 and c.get("B_r_eff_200", 0.0) > 0.01:
            rbr = c["B_r_eff_200"] / c["B_r_eff_1800"]
            if 0.05 < rbr < 5.0:
                pts_br.append(feat)
                y_rbr.append(np.log(rbr))
                y_dT_ratio_check.append((1.60e-5 / 3.30e-5) / max(c["dT_avg_200_over_1800"], 1e-6))

    pts = np.array(pts)
    models = {}
    meta = {}
    for name, vals in targets.items():
        y = np.array(vals)
        sm = 1e-4 if name.startswith("L_") else 1e-3
        rbf = RBFInterpolator(pts, y, kernel="cubic", smoothing=sm)
        pred = rbf(pts)
        rmse = float(np.sqrt(np.mean((y - pred) ** 2)))
        loo_err = []
        for i in range(len(pts)):
            mask = np.arange(len(pts)) != i
            ri = RBFInterpolator(pts[mask], y[mask], kernel="cubic", smoothing=sm)
            loo_err.append(float(y[i] - ri(pts[i:i + 1])[0]))
        loo_rmse = float(np.sqrt(np.mean(np.array(loo_err) ** 2)))
        r2_loo = float(1.0 - np.sum(np.array(loo_err) ** 2) / np.sum((y - y.mean()) ** 2))
        models[name] = rbf
        meta[name] = {"n_fit": int(len(pts)), "rmse_train_log": rmse, "rmse_loo_log": loo_rmse, "r2_loo": r2_loo}

    pts_br = np.array(pts_br)
    y_rbr = np.array(y_rbr)
    rbf_br = RBFInterpolator(pts_br, y_rbr, kernel="cubic", smoothing=1e-3)
    loo_br = []
    for i in range(len(pts_br)):
        mask = np.arange(len(pts_br)) != i
        ri = RBFInterpolator(pts_br[mask], y_rbr[mask], kernel="cubic", smoothing=1e-3)
        loo_br.append(float(y_rbr[i] - ri(pts_br[i:i + 1])[0]))
    models["r_Br_200_1800"] = rbf_br
    id_err = float(np.median(np.abs(np.exp(y_rbr) - np.array(y_dT_ratio_check)) / np.exp(y_rbr)))
    meta["r_Br_200_1800"] = {
        "n_fit": int(len(pts_br)),
        "rmse_loo_log": float(np.sqrt(np.mean(np.array(loo_br) ** 2))),
        "r2_loo": float(1.0 - np.sum(np.array(loo_br) ** 2) / np.sum((y_rbr - y_rbr.mean()) ** 2)),
        "median_rel_diff_vs_alpha_dT_identity": id_err,
    }
    return models, meta


def eval_surrogate(rbf, dT_base, R_base_km, B_r, dT_sub, track_clips=False):
    dT_b = np.clip(dT_base, 250.0, 1400.0)
    R_b = np.clip(R_base_km, 150.0, 400.0)
    Br_b = np.clip(B_r, 0.0, 0.65)
    raw_ratio = dT_sub / np.maximum(dT_b, 1.0)
    ratio = np.clip(raw_ratio, 0.0, 0.70)
    X = np.column_stack([
        (dT_b - 800.0) / 400.0,
        np.log(R_b / 250.0) / 0.5,
        Br_b / 0.30,
        ratio / 0.30,
    ])
    val = rbf(X)
    if track_clips:
        clips = {
            "dT_base_lo": dT_base < 250.0,
            "dT_base_hi": dT_base > 1400.0,
            "dT_base_gt_1280": dT_base > 1280.0,
            "dT_base_gt_1200": dT_base > 1200.0,
            "R_base_out": (R_base_km < 150.0) | (R_base_km > 400.0),
            "B_r_hi": B_r > 0.65,
            "sub_ratio_hi": raw_ratio > 0.70,
        }
        return val, clips
    return val


def calibrate_C_geom(ascent_json):
    tab = ascent_json["C_geom_calibration"]
    fits = {}
    for bc in ["no_slip", "zero_flux"]:
        rows = [r for r in tab if r["bc"] == bc]
        X = np.array([[1.0, np.log(r["gamma_eta"]), np.log(r["R_km"] / 250.0)] for r in rows])
        y = np.array([np.log(r["C_geom_vs_eta_m"]) for r in rows])
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        rmse = float(np.sqrt(np.mean((y - X @ beta) ** 2)))
        fits[bc] = {"beta": beta.tolist(), "rmse_log": rmse}
    return fits


def weighted_quantiles(x, w, qs=(0.025, 0.16, 0.50, 0.84, 0.975)):
    w = np.asarray(w, dtype=np.float64)
    x = np.asarray(x, dtype=np.float64)
    m = np.isfinite(x) & np.isfinite(w) & (w > 0)
    if np.sum(m) < 5:
        return [float("nan")] * len(qs)
    x, w = x[m], w[m]
    order = np.argsort(x)
    x, w = x[order], w[order]
    cdf = np.cumsum(w) / np.sum(w)
    return [float(np.interp(q, cdf, x)) for q in qs]


def ess_of(w):
    s = np.sum(w)
    if s <= 0:
        return 0.0
    wn = w / s
    return float(1.0 / np.sum(wn ** 2))


def sample_prior(N, rng, mode, tomo_I_range, A_tot_1800, f_swell_range, dT_sub_range=(0.0, 250.0),
                 N_eff_range=(4.0, 28.0), R_base_range=(150.0, 400.0), bc_mix_range=(0.0, 1.0),
                 f_rec_range=(0.45, 0.90), cv_flux=0.0):
    I_obs = rng.uniform(tomo_I_range[0], tomo_I_range[1], N)
    f_rec = rng.uniform(f_rec_range[0], f_rec_range[1], N)
    I_true = I_obs / f_rec

    S_T = 10.0 ** rng.uniform(np.log10(4.0e-5), np.log10(9.0e-5), N)
    alpha_lm = np.clip(rng.normal(1.60e-5, 0.19e-5, N), 1.1e-5, 2.1e-5)
    alpha_um = np.clip(rng.normal(3.0e-5, 0.25e-5, N), 2.4e-5, 3.6e-5)
    cp = rng.uniform(1200.0, 1280.0, N)

    if mode == "thermal":
        B_r = np.zeros(N)
        S_eff = S_T
        f_s = np.zeros(N)
    elif mode == "Fe_LLSVP":
        B_r = rng.uniform(0.05, 0.65, N)
        c_Fe = rng.uniform(0.8, 1.5, N)
        S_eff = S_T + c_Fe * B_r * alpha_lm
        f_s = (c_Fe * B_r * alpha_lm) / S_eff
    elif mode == "MORB":
        B_r = rng.uniform(0.05, 0.65, N)
        c_M = rng.uniform(0.0, 0.7, N)
        S_eff = S_T - c_M * B_r * alpha_lm
        f_s = -(c_M * B_r * alpha_lm) / np.maximum(S_eff, 1e-12)
    else:
        raise ValueError(mode)

    N_eff = 10.0 ** rng.uniform(np.log10(N_eff_range[0]), np.log10(N_eff_range[1]), N)
    R_base_km = rng.uniform(R_base_range[0], R_base_range[1], N)
    eta_m = 10.0 ** rng.uniform(22.0, 23.1, N)
    gamma_eta = 10.0 ** rng.uniform(np.log10(2.0), np.log10(35.0), N)
    dT_sub = rng.uniform(dT_sub_range[0], dT_sub_range[1], N)
    f_660 = rng.uniform(0.70, 1.0, N)
    l_model_noise = rng.normal(0.0, 0.12, N)
    f_swell = rng.uniform(f_swell_range[0], f_swell_range[1], N)
    bc_w_zf = rng.uniform(bc_mix_range[0], bc_mix_range[1], N)

    Q_CMB = rng.normal(12.0, 5.0, N)
    bad = (Q_CMB < 3.0) | (Q_CMB > 25.0)
    while np.any(bad):
        Q_CMB[bad] = rng.normal(12.0, 5.0, int(np.sum(bad)))
        bad = (Q_CMB < 3.0) | (Q_CMB > 25.0)
    f_tbl = rng.uniform(0.85, 1.0, N)

    return {
        "I_obs": I_obs, "f_rec": f_rec, "I_true": I_true, "A_tot_1800": np.full(N, A_tot_1800),
        "S_T": S_T, "S_eff": S_eff, "f_s": f_s, "alpha_lm": alpha_lm, "alpha_um": alpha_um,
        "cp": cp, "B_r": B_r, "N_eff": N_eff, "R_base_km": R_base_km,
        "eta_m": eta_m, "gamma_eta": gamma_eta, "dT_sub": dT_sub, "f_660": f_660,
        "l_model_noise": l_model_noise, "f_swell": f_swell, "bc_w_zf": bc_w_zf,
        "Q_CMB": Q_CMB, "f_tbl": f_tbl, "cv_flux": cv_flux,
    }


def forward_eval(s, surr, cgeom_fit, dT_base_max=1280.0, dT_base_min=100.0,
                 legacy_dTpeak_only=False, pde_consistent_1800=False):
    rho18 = 5017.0
    g18 = 9.95
    valid = s["S_eff"] > 0.20 * s["S_T"]
    S_eff_safe = np.where(valid, s["S_eff"], 1e-4)

    J_tot = s["I_true"] / S_eff_safe
    dT_mean_1800 = J_tot / s["A_tot_1800"]

    if pde_consistent_1800:
        # Self-consistent 3-step fixed point using PDE-derived r_dT(1800/2700) and r_R(1800/2700)
        R_1800_m = 0.90 * s["R_base_km"] * 1e3
        dT_base_est = np.clip(J_tot / (s["N_eff"] * np.pi * (R_1800_m ** 2)) / 0.80, 100.0, 2500.0)
        for _ in range(3):
            r_R = np.clip(np.exp(eval_surrogate(surr["r_R_1800_2700"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"])), 0.80, 1.35)
            r_dT = np.clip(np.exp(eval_surrogate(surr["r_dT_1800_2700"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"])), 0.45, 0.92)
            R_1800_m = r_R * s["R_base_km"] * 1e3
            dT_peak_1800 = J_tot / (s["N_eff"] * np.pi * (R_1800_m ** 2))
            dT_base_est = dT_peak_1800 / r_dT
    else:
        R_1800_m = 0.90 * s["R_base_km"] * 1e3
        dT_peak_1800 = J_tot / (s["N_eff"] * np.pi * (R_1800_m ** 2))
        dT_base_est = dT_peak_1800 / 0.78

    if legacy_dTpeak_only:
        # Pre-revision check (limits 1800 km peak to 1200 K only -> allows dT_base up to 1538 K)
        valid = valid & (dT_peak_1800 > 50.0) & (dT_peak_1800 < 1200.0)
    else:
        # Consistent physical limit applied directly to basal excess temperature dT_base(2700 km)
        # At dT_base_max = 1280 K (Steinberger et al. 2025 CMB drop), dT_peak_1800 <= 998.4 K.
        valid = valid & (dT_base_est >= dT_base_min) & (dT_base_est <= dT_base_max)

    A_1e_frac_of_obs = (s["N_eff"] * np.pi * (R_1800_m ** 2)) / s["A_tot_1800"]

    b_ns = cgeom_fit["no_slip"]["beta"]
    b_zf = cgeom_fit["zero_flux"]["beta"]
    R_geom_km = np.clip(R_1800_m / 1e3, 135.0, 450.0)
    lC_ns = b_ns[0] + b_ns[1] * np.log(s["gamma_eta"]) + b_ns[2] * np.log(R_geom_km / 250.0)
    lC_zf = b_zf[0] + b_zf[1] * np.log(s["gamma_eta"]) + b_zf[2] * np.log(R_geom_km / 250.0)
    C_geom = np.exp((1.0 - s["bc_w_zf"]) * lC_ns + s["bc_w_zf"] * lC_zf)

    uneq_fac = 1.0 + s["cv_flux"] ** 2
    sum_J2 = uneq_fac * (J_tot ** 2) / s["N_eff"]
    Q_1800_W = C_geom * (rho18 ** 2 * s["cp"] * s["alpha_lm"] * g18 * (1.0 - s["B_r"]) / (4.0 * np.pi * s["eta_m"])) * sum_J2
    Q_1800_TW = Q_1800_W / 1e12

    w_1800_cmyr = (Q_1800_W / (rho18 * s["cp"] * np.maximum(J_tot, 1e-12))) * 3.15576e7 * 100.0

    # Ascent retention ratios from 252-case RBF surrogate (dT_base in [250, 1400] K, B_r in [0, 0.65])
    log_L_200_1800, clips = eval_surrogate(surr["L_200_1800"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"], track_clips=True)
    log_L_200_1800 = log_L_200_1800 + s["l_model_noise"]
    log_L_1800_2700 = eval_surrogate(surr["L_1800_2700"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"]) + 0.4 * s["l_model_noise"]
    log_L_1000_1800 = eval_surrogate(surr["L_1000_1800"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"]) + 0.4 * s["l_model_noise"]

    r_Br = np.exp(np.clip(eval_surrogate(surr["r_Br_200_1800"], dT_base_est, s["R_base_km"], np.maximum(s["B_r"], 0.20), s["dT_sub"]), -1.2, 1.5))
    B_r_200 = np.where(s["B_r"] > 0.0, s["B_r"] * r_Br, 0.0)
    valid = valid & (B_r_200 < 0.98)

    L_200_1800 = np.clip(np.exp(log_L_200_1800), 0.10, 0.96) * s["f_660"]
    L_1800_2700 = np.clip(np.exp(log_L_1800_2700), 0.35, 1.02)
    L_1000_1800 = np.clip(np.exp(log_L_1000_1800), 0.30, 1.00)

    Q_2700_TW = Q_1800_TW / L_1800_2700
    Q_CMB_plume_TW = Q_2700_TW / s["f_tbl"]
    Q_1000_TW = Q_1800_TW * L_1000_1800
    Q_um_TW = Q_1800_TW * L_200_1800

    Q_B_um_Mgs = np.maximum(1.0 - B_r_200, 0.0) * (s["alpha_um"] / s["cp"]) * (Q_um_TW * 1e12) / 1e3
    Q_B_swell_Mgs = s["f_swell"] * Q_B_um_Mgs

    f_plume = Q_CMB_plume_TW / s["Q_CMB"]
    f_1000_over_CMB = Q_1000_TW / s["Q_CMB"]
    Q_slab_TW = s["Q_CMB"] - Q_CMB_plume_TW

    return {
        "valid": valid,
        "clips": clips,
        "Q_1800_TW": Q_1800_TW,
        "Q_1000_TW": Q_1000_TW,
        "Q_2700_TW": Q_2700_TW,
        "Q_CMB_plume_TW": Q_CMB_plume_TW,
        "Q_um_TW": Q_um_TW,
        "Q_B_um_Mgs": Q_B_um_Mgs,
        "Q_B_swell_Mgs": Q_B_swell_Mgs,
        "dT_mean_1800": dT_mean_1800,
        "dT_peak_1800": dT_peak_1800,
        "dT_base_est": dT_base_est,
        "w_1800_cmyr": w_1800_cmyr,
        "A_1e_frac_of_obs": A_1e_frac_of_obs,
        "B_r_200": B_r_200,
        "r_Br_200_1800": np.where(s["B_r"] > 0.0, r_Br, 1.0),
        "L_200_1800": L_200_1800,
        "L_1800_2700": L_1800_2700,
        "L_200_2700": L_200_1800 * L_1800_2700,
        "f_plume": f_plume,
        "f_1000_over_CMB": f_1000_over_CMB,
        "Q_slab_TW": Q_slab_TW,
    }


def log_lik_swell(Q_B_pred, scenario):
    if scenario == "S1_magmatic":
        return -0.5 * ((Q_B_pred - 46.2) / 7.5) ** 2
    if scenario == "S2_all":
        return -0.5 * ((Q_B_pred - 150.0) / 25.0) ** 2
    if scenario == "S3_plateau":
        ll = np.zeros_like(Q_B_pred)
        lo = Q_B_pred < 46.2
        hi = Q_B_pred > 150.0
        ll[lo] = -0.5 * ((Q_B_pred[lo] - 46.2) / 7.5) ** 2
        ll[hi] = -0.5 * ((Q_B_pred[hi] - 150.0) / 25.0) ** 2
        return ll
    raise ValueError(scenario)


def summarize_posterior(s, out, w):
    res = {"ess": ess_of(w)}
    if res["ess"] < 10:
        return res
    wn = w / np.sum(w)
    for k in ["Q_CMB_plume_TW", "Q_2700_TW", "Q_1800_TW", "Q_1000_TW", "Q_um_TW", "Q_B_um_Mgs",
              "f_plume", "f_1000_over_CMB", "Q_slab_TW", "dT_mean_1800", "dT_peak_1800", "dT_base_est",
              "w_1800_cmyr", "A_1e_frac_of_obs", "B_r_200", "L_200_2700", "L_200_1800", "L_1800_2700"]:
        if k in out:
            qs = weighted_quantiles(out[k], w)
            res[k] = {"p025": qs[0], "p16": qs[1], "p50": qs[2], "p84": qs[3], "p975": qs[4]}
    for k in ["B_r", "eta_m", "N_eff", "R_base_km", "S_T", "f_rec", "f_s", "dT_sub", "f_swell", "f_660", "Q_CMB"]:
        if k in s:
            qs = weighted_quantiles(s[k], w)
            res[k] = {"p025": qs[0], "p16": qs[1], "p50": qs[2], "p84": qs[3], "p975": qs[4]}
    if "clips" in out:
        res["clip_rates"] = {ck: float(np.sum(wn[cm])) for ck, cm in out["clips"].items()}
    res["valid_frac_prior"] = float(np.mean(out["valid"]))
    res["P_plume_gt_50pct_CMB"] = float(np.sum(wn[out["f_plume"] > 0.5]))
    res["P_plume_lt_CMB"] = float(np.sum(wn[out["Q_CMB_plume_TW"] <= s["Q_CMB"]]))
    return res


def run_no_tomography_baseline(N, rng, surr, scen="S3_plateau", f_swell_range=(0.67, 1.0),
                               dT_sub_range=(0.0, 250.0), dT_base_max=1280.0):
    """
    Pure Swell + Ascent PDE + CMB cap baseline with NO tomography integral I_obs at all:
    samples Q_1800 directly from an uninformative log-uniform prior [0.5, 60] TW and
    dT_base directly from U(350, dT_base_max) K, using the identical ascent PDE surrogate,
    conserved B_r(200 km), swell likelihood, and Q_CMB prior.
    """
    Q_1800_TW = 10.0 ** rng.uniform(np.log10(0.5), np.log10(60.0), N)
    dT_base = rng.uniform(350.0, dT_base_max, N)
    R_base_km = rng.uniform(150.0, 400.0, N)
    B_r = rng.uniform(0.05, 0.65, N)
    dT_sub = rng.uniform(dT_sub_range[0], dT_sub_range[1], N)
    f_660 = rng.uniform(0.70, 1.0, N)
    f_tbl = rng.uniform(0.85, 1.0, N)
    f_swell = rng.uniform(f_swell_range[0], f_swell_range[1], N)
    alpha_um = np.clip(rng.normal(3.0e-5, 0.25e-5, N), 2.4e-5, 3.6e-5)
    cp = rng.uniform(1200.0, 1280.0, N)
    l_noise = rng.normal(0.0, 0.12, N)

    Q_CMB = rng.normal(12.0, 5.0, N)
    bad = (Q_CMB < 3.0) | (Q_CMB > 25.0)
    while np.any(bad):
        Q_CMB[bad] = rng.normal(12.0, 5.0, int(np.sum(bad)))
        bad = (Q_CMB < 3.0) | (Q_CMB > 25.0)

    L_200_1800 = np.clip(np.exp(eval_surrogate(surr["L_200_1800"], dT_base, R_base_km, B_r, dT_sub) + l_noise), 0.10, 0.96) * f_660
    L_1800_2700 = np.clip(np.exp(eval_surrogate(surr["L_1800_2700"], dT_base, R_base_km, B_r, dT_sub) + 0.4 * l_noise), 0.35, 1.02)
    L_1000_1800 = np.clip(np.exp(eval_surrogate(surr["L_1000_1800"], dT_base, R_base_km, B_r, dT_sub) + 0.4 * l_noise), 0.30, 1.00)
    r_Br = np.exp(np.clip(eval_surrogate(surr["r_Br_200_1800"], dT_base, R_base_km, np.maximum(B_r, 0.20), dT_sub), -1.2, 1.5))
    B_r_200 = B_r * r_Br
    valid = B_r_200 < 0.98

    Q_2700_TW = Q_1800_TW / L_1800_2700
    Q_CMB_plume_TW = Q_2700_TW / f_tbl
    Q_1000_TW = Q_1800_TW * L_1000_1800
    Q_um_TW = Q_1800_TW * L_200_1800
    Q_B_um_Mgs = np.maximum(1.0 - B_r_200, 0.0) * (alpha_um / cp) * (Q_um_TW * 1e12) / 1e3
    Q_B_swell_Mgs = f_swell * Q_B_um_Mgs
    f_plume = Q_CMB_plume_TW / Q_CMB
    f_1000_over_CMB = Q_1000_TW / Q_CMB
    Q_slab_TW = Q_CMB - Q_CMB_plume_TW

    s_d = {"B_r": B_r, "R_base_km": R_base_km, "dT_sub": dT_sub, "f_swell": f_swell, "f_660": f_660, "Q_CMB": Q_CMB}
    out_d = {
        "valid": valid, "Q_1800_TW": Q_1800_TW, "Q_1000_TW": Q_1000_TW, "Q_2700_TW": Q_2700_TW,
        "Q_CMB_plume_TW": Q_CMB_plume_TW, "Q_um_TW": Q_um_TW, "Q_B_um_Mgs": Q_B_um_Mgs,
        "dT_base_est": dT_base, "B_r_200": B_r_200, "L_200_1800": L_200_1800,
        "L_1800_2700": L_1800_2700, "L_200_2700": L_200_1800 * L_1800_2700,
        "f_plume": f_plume, "f_1000_over_CMB": f_1000_over_CMB, "Q_slab_TW": Q_slab_TW,
    }
    ll = log_lik_swell(Q_B_swell_Mgs, scen)
    w_no = np.where(valid, np.exp(ll - float(np.max(ll[valid]))), 0.0)
    w_yes = w_no * (Q_CMB_plume_TW <= Q_CMB).astype(np.float64)
    return {"no_cmb_cap": summarize_posterior(s_d, out_d, w_no), "with_cmb_cap": summarize_posterior(s_d, out_d, w_yes)}


def run_bottom_up_generative_check(N, rng, surr, cgeom_fit, I_lo, I_hi, dT_base_max=1280.0):
    """
    Independent bottom-up generative Bayesian cross-check (Fe-LLSVP):
    Samples physical basal excess temperature dT_base ~ U(350, dT_base_max) K
    directly at z = 2700 km (zero rejection of unphysical basal temperatures,
    zero change-of-variables Jacobian from inverting I_obs), propagates upward
    via the 252-case PDE surrogates (r_dT, r_R, L, r_Br), and conditions via
    explicit likelihoods on I_obs (both multi-model envelope box [I_lo, I_hi]
    and tight -0.5% Gaussian 16.85 +- 3.0e10 m^2), Q_B^swell, and Q_CMB^plume <= Q_CMB.
    """
    dT_base = rng.uniform(350.0, dT_base_max, N)
    R_base_km = rng.uniform(150.0, 400.0, N)
    N_eff = 10.0 ** rng.uniform(np.log10(4.0), np.log10(28.0), N)
    B_r = rng.uniform(0.05, 0.65, N)
    c_Fe = rng.uniform(0.8, 1.5, N)
    S_T = 10.0 ** rng.uniform(np.log10(4.0e-5), np.log10(9.0e-5), N)
    alpha_lm = np.clip(rng.normal(1.60e-5, 0.19e-5, N), 1.1e-5, 2.1e-5)
    alpha_um = np.clip(rng.normal(3.0e-5, 0.25e-5, N), 2.4e-5, 3.6e-5)
    cp = rng.uniform(1200.0, 1280.0, N)
    S_eff = S_T + c_Fe * B_r * alpha_lm
    f_rec = rng.uniform(0.45, 0.90, N)
    eta_m = 10.0 ** rng.uniform(22.0, 23.1, N)
    gamma_eta = 10.0 ** rng.uniform(np.log10(2.0), np.log10(35.0), N)
    dT_sub = rng.uniform(0.0, 250.0, N)
    f_660 = rng.uniform(0.70, 1.0, N)
    f_tbl = rng.uniform(0.85, 1.0, N)
    f_swell = rng.uniform(0.67, 1.0, N)
    bc_w_zf = rng.uniform(0.0, 1.0, N)
    l_noise = rng.normal(0.0, 0.12, N)

    Q_CMB = rng.normal(12.0, 5.0, N)
    bad = (Q_CMB < 3.0) | (Q_CMB > 25.0)
    while np.any(bad):
        Q_CMB[bad] = rng.normal(12.0, 5.0, int(np.sum(bad)))
        bad = (Q_CMB < 3.0) | (Q_CMB > 25.0)

    r_dT = np.clip(np.exp(eval_surrogate(surr["r_dT_1800_2700"], dT_base, R_base_km, B_r, dT_sub)), 0.45, 0.92)
    r_R = np.clip(np.exp(eval_surrogate(surr["r_R_1800_2700"], dT_base, R_base_km, B_r, dT_sub)), 0.80, 1.35)
    R_1800_m = r_R * R_base_km * 1e3
    dT_peak_1800 = dT_base * r_dT
    J_tot = N_eff * np.pi * (R_1800_m ** 2) * dT_peak_1800
    I_obs_pred = J_tot * S_eff * f_rec

    rho18, g18 = 5017.0, 9.95
    b_ns, b_zf = cgeom_fit["no_slip"]["beta"], cgeom_fit["zero_flux"]["beta"]
    R_geom_km = np.clip(R_1800_m / 1e3, 135.0, 450.0)
    lC_ns = b_ns[0] + b_ns[1] * np.log(gamma_eta) + b_ns[2] * np.log(R_geom_km / 250.0)
    lC_zf = b_zf[0] + b_zf[1] * np.log(gamma_eta) + b_zf[2] * np.log(R_geom_km / 250.0)
    C_geom = np.exp((1.0 - bc_w_zf) * lC_ns + bc_w_zf * lC_zf)
    Q_1800_W = C_geom * (rho18 ** 2 * cp * alpha_lm * g18 * (1.0 - B_r) / (4.0 * np.pi * eta_m)) * ((J_tot ** 2) / N_eff)
    Q_1800_TW = Q_1800_W / 1e12
    w_1800 = (Q_1800_W / (rho18 * cp * np.maximum(J_tot, 1e-12))) * 3.15576e7 * 100.0

    L_200_1800 = np.clip(np.exp(eval_surrogate(surr["L_200_1800"], dT_base, R_base_km, B_r, dT_sub) + l_noise), 0.10, 0.96) * f_660
    L_1800_2700 = np.clip(np.exp(eval_surrogate(surr["L_1800_2700"], dT_base, R_base_km, B_r, dT_sub) + 0.4 * l_noise), 0.35, 1.02)
    L_1000_1800 = np.clip(np.exp(eval_surrogate(surr["L_1000_1800"], dT_base, R_base_km, B_r, dT_sub) + 0.4 * l_noise), 0.30, 1.00)
    r_Br = np.exp(np.clip(eval_surrogate(surr["r_Br_200_1800"], dT_base, R_base_km, np.maximum(B_r, 0.20), dT_sub), -1.2, 1.5))
    B_r_200 = B_r * r_Br
    valid = B_r_200 < 0.98

    Q_2700_TW = Q_1800_TW / L_1800_2700
    Q_CMB_plume_TW = Q_2700_TW / f_tbl
    Q_1000_TW = Q_1800_TW * L_1000_1800
    Q_um_TW = Q_1800_TW * L_200_1800
    Q_B_um_Mgs = np.maximum(1.0 - B_r_200, 0.0) * (alpha_um / cp) * (Q_um_TW * 1e12) / 1e3
    Q_B_swell_Mgs = f_swell * Q_B_um_Mgs
    f_plume = Q_CMB_plume_TW / Q_CMB
    f_1000_over_CMB = Q_1000_TW / Q_CMB
    Q_slab_TW = Q_CMB - Q_CMB_plume_TW

    s_bu = {"B_r": B_r, "eta_m": eta_m, "N_eff": N_eff, "R_base_km": R_base_km, "S_T": S_T,
            "f_rec": f_rec, "dT_sub": dT_sub, "f_swell": f_swell, "f_660": f_660, "Q_CMB": Q_CMB}
    out_bu = {
        "valid": valid, "Q_1800_TW": Q_1800_TW, "Q_1000_TW": Q_1000_TW, "Q_2700_TW": Q_2700_TW,
        "Q_CMB_plume_TW": Q_CMB_plume_TW, "Q_um_TW": Q_um_TW, "Q_B_um_Mgs": Q_B_um_Mgs,
        "dT_peak_1800": dT_peak_1800, "dT_base_est": dT_base, "w_1800_cmyr": w_1800,
        "B_r_200": B_r_200, "L_200_1800": L_200_1800, "L_1800_2700": L_1800_2700,
        "L_200_2700": L_200_1800 * L_1800_2700, "f_plume": f_plume,
        "f_1000_over_CMB": f_1000_over_CMB, "Q_slab_TW": Q_slab_TW,
    }

    m_box = (I_obs_pred >= I_lo) & (I_obs_pred <= I_hi)
    m_box_05 = (I_obs_pred >= 0.5 * I_lo) & (I_obs_pred <= 0.5 * I_hi)
    m_box_20 = (I_obs_pred >= 2.0 * I_lo) & (I_obs_pred <= 2.0 * I_hi)
    ll_tight = -0.5 * ((I_obs_pred - 16.85e10) / 3.0e10) ** 2
    ll_s3 = log_lik_swell(Q_B_swell_Mgs, "S3_plateau")
    ll_s1 = log_lik_swell(Q_B_swell_Mgs, "S1_magmatic")
    m_cmb = (Q_CMB_plume_TW <= Q_CMB).astype(np.float64)

    def pack(w_raw):
        w = np.where(valid, w_raw, 0.0)
        r = summarize_posterior(s_bu, out_bu, w)
        qs_I = weighted_quantiles(I_obs_pred / 1e10, w)
        r["I_obs_pred_e10"] = {"p025": qs_I[0], "p16": qs_I[1], "p50": qs_I[2], "p84": qs_I[3], "p975": qs_I[4]}
        return r

    def kl_bits_1d(x, w_post, w_ref, bins):
        h_r, _ = np.histogram(x, bins=bins, weights=w_ref, density=False)
        h_q, _ = np.histogram(x, bins=bins, weights=w_post, density=False)
        p_r = h_r / np.sum(h_r)
        p_q = h_q / np.sum(h_q)
        mk = (p_q > 0) & (p_r > 0)
        return float(np.sum(p_q[mk] * np.log2(p_q[mk] / p_r[mk])))

    w0 = valid.astype(np.float64)
    w_s3c = w0 * np.exp(ll_s3) * m_cmb
    w_tc = w0 * m_box.astype(np.float64) * m_cmb
    w_joint = w0 * np.exp(ll_s3) * m_box * m_cmb
    w_jt = w0 * np.exp(ll_s3 + ll_tight) * m_cmb
    bins_Q = np.geomspace(0.1, 300.0, 80)
    bins_fp = np.linspace(0.0, 1.0, 51)
    bins_eta = np.linspace(22.0, 23.1, 45)
    bins_w = np.geomspace(0.05, 50.0, 80)

    kl_bits = {
        "from_prior_S3_cmb_no_tomo": {
            "Q_CMB_plume": kl_bits_1d(Q_CMB_plume_TW, w_s3c, w0, bins_Q),
            "eta_m": kl_bits_1d(np.log10(eta_m), w_s3c, w0, bins_eta),
            "w_1800": kl_bits_1d(w_1800, w_s3c, w0, bins_w),
        },
        "from_prior_joint_box": {
            "Q_CMB_plume": kl_bits_1d(Q_CMB_plume_TW, w_joint, w0, bins_Q),
            "eta_m": kl_bits_1d(np.log10(eta_m), w_joint, w0, bins_eta),
            "w_1800": kl_bits_1d(w_1800, w_joint, w0, bins_w),
        },
        "add_tomo_box_over_S3_cmb": {
            "Q_CMB_plume": kl_bits_1d(Q_CMB_plume_TW, w_joint, w_s3c, bins_Q),
            "f_plume": kl_bits_1d(f_plume, w_joint, w_s3c, bins_fp),
            "eta_m": kl_bits_1d(np.log10(eta_m), w_joint, w_s3c, bins_eta),
            "w_1800": kl_bits_1d(w_1800, w_joint, w_s3c, bins_w),
        },
        "add_tomo_tight_over_S3_cmb": {
            "Q_CMB_plume": kl_bits_1d(Q_CMB_plume_TW, w_jt, w_s3c, bins_Q),
            "f_plume": kl_bits_1d(f_plume, w_jt, w_s3c, bins_fp),
            "eta_m": kl_bits_1d(np.log10(eta_m), w_jt, w_s3c, bins_eta),
            "w_1800": kl_bits_1d(w_1800, w_jt, w_s3c, bins_w),
        },
        "add_S3_swell_over_tomo_cmb": {
            "Q_CMB_plume": kl_bits_1d(Q_CMB_plume_TW, w_joint, w_tc, bins_Q),
            "f_plume": kl_bits_1d(f_plume, w_joint, w_tc, bins_fp),
            "eta_m": kl_bits_1d(np.log10(eta_m), w_joint, w_tc, bins_eta),
            "w_1800": kl_bits_1d(w_1800, w_joint, w_tc, bins_w),
        },
    }

    bu_dict = {
        "prior_only": pack(np.ones(N)),
        "no_tomo_S3_cmb": pack(np.exp(ll_s3) * m_cmb),
        "no_swell_tomo_box_cmb": pack(m_box.astype(np.float64) * m_cmb),
        "tomo_box_S3_cmb": pack(np.exp(ll_s3) * m_box * m_cmb),
        "tomo_tight_16.85_S3_cmb": pack(np.exp(ll_s3 + ll_tight) * m_cmb),
        "tomo_box_0.5x_S3_cmb": pack(np.exp(ll_s3) * m_box_05 * m_cmb),
        "tomo_box_2.0x_S3_cmb": pack(np.exp(ll_s3) * m_box_20 * m_cmb),
        "tomo_box_S1_cmb": pack(np.exp(ll_s1) * m_box * m_cmb),
        "no_tomo_S1_cmb": pack(np.exp(ll_s1) * m_cmb),
    }
    return bu_dict, kl_bits


def run_tomo_width_ppc(s_base, w_base, s_broad, w_broad, A_tot_1800, tomo_json, rng, M_draws=150):
    """
    2D spherical forward-filtered Posterior Predictive Check (PPC):
    Places posterior model conduits (N_eff, R_1800, peak dlnVs) at real Earth hotspot
    locations (FR15 deep-rooted + top magmatic hotspots from Hoggard et al. 2020) on
    the 1800-km spherical shell (2-deg grid), applies exact spherical-harmonic isotropic
    tomographic filters calibrated to SEMUCB-WM1's measured degree spectrum, and runs the
    identical connected-component segmentation analyze_slice() at -0.5% and -0.7%.
    """
    from tomography_inventory import HOTSPOTS, EARTH_RADIUS_M, unit_vecs, analyze_slice

    r_m = EARTH_RADIUS_M - 1800.0e3
    lat2 = np.linspace(-90.0, 90.0, 91)
    lon2 = np.arange(-180.0, 180.0, 2.0)
    gx, gy, gz = unit_vecs(lat2[:, None], lon2[None, :])
    gz = np.broadcast_to(gz, (len(lat2), len(lon2)))

    fr15_hs = sorted([(k, v[0], v[1], v[3]) for k, v in HOTSPOTS.items() if v[4]], key=lambda x: -x[3])
    other_mag = sorted([(k, v[0], v[1], v[3]) for k, v in HOTSPOTS.items() if v[2] == "mag" and not v[4]], key=lambda x: -x[3])
    ordered_hs = fr15_hs + other_mag

    gammas = []
    qbs_ord = []
    for (_, hlat, hlon, hqb) in ordered_hs[:36]:
        hx, hy, hz = unit_vecs(hlat, hlon)
        gammas.append(np.arccos(np.clip(gx * hx + gy * hy + gz * hz, -1.0, 1.0)))
        qbs_ord.append(max(hqb, 0.15))
    qbs_ord = np.array(qbs_ord)

    mu, w_gl = leggauss(240)
    s_gl = r_m * np.arccos(mu)
    L_calc = 40
    P_gl = np.zeros((L_calc + 1, len(mu)))
    P_gl[0] = 1.0
    P_gl[1] = mu
    for l in range(1, L_calc):
        P_gl[l + 1] = ((2 * l + 1) * mu * P_gl[l] - l * P_gl[l - 1]) / (l + 1)

    theta_tab = np.linspace(0.0, np.pi, 901)
    mu_tab = np.cos(theta_tab)
    P_tab = np.zeros((L_calc + 1, len(theta_tab)))
    P_tab[0] = 1.0
    P_tab[1] = mu_tab
    for l in range(1, L_calc):
        P_tab[l + 1] = ((2 * l + 1) * mu_tab * P_tab[l] - l * P_tab[l - 1]) / (l + 1)

    def make_prof(R_km, L_max, sig_deg, fd, l_min=1):
        f_true = np.exp(-(s_gl / (R_km * 1e3)) ** 2)
        f_anom = f_true - 0.5 * np.sum(f_true * w_gl)
        c_l = np.array([(2 * l + 1) * 0.5 * np.sum(f_anom * P_gl[l] * w_gl) for l in range(L_max + 1)])
        l_arr = np.arange(L_max + 1)
        g = np.exp(-0.5 * l_arr * (l_arr + 1) * (np.deg2rad(sig_deg) ** 2)) if sig_deg > 0 else np.ones(L_max + 1)
        mask = (l_arr >= l_min) & (l_arr <= L_max)
        return -fd * np.sum((c_l[mask] * g[mask])[:, None] * P_tab[:L_max + 1][mask, :], axis=0)

    def run_cfg(s_src, w_src, L_max, sig_deg, qb_wt, fixed_fd=None):
        wn = w_src / np.sum(w_src)
        idx = rng.choice(len(wn), size=M_draws, replace=True, p=wn)
        keys = ["A1e_ratio_pct", "A_peak_pct", "area_05_pct", "I_05_e10", "rec_05",
                "n_comp_05", "R_med_05_km", "R_max_05_km", "mean_dvs_05_pct", "min_dvs_05_pct",
                "area_07_pct", "I_07_e10", "rms_pct",
                "hp_area_05_pct", "hp_I_05_e10", "hp_n_comp_05", "hp_R_med_05_km", "hp_R_max_05_km",
                "hp_min_dvs_05_pct", "hp_rms_pct", "lp_rms_pct", "L1_5_var_frac"]
        st = {k: [] for k in keys}
        for ii in idx:
            N_c = int(np.clip(np.round(s_src["N_eff"][ii]), 4, 35))
            R_18 = 0.90 * s_src["R_base_km"][ii]
            I_true = s_src["I_true"][ii]
            A_avg_pct = 100.0 * I_true / (N_c * np.pi * (R_18 * 1e3) ** 2)
            fd = fixed_fd if fixed_fd is not None else s_src["f_rec"][ii]
            prof_full = make_prof(R_18, L_max, sig_deg, fd, l_min=1)
            prof_hp = make_prof(R_18, L_max, sig_deg, fd, l_min=6)
            prof_lp = make_prof(R_18, min(5, L_max), sig_deg, fd, l_min=1)
            if qb_wt:
                wa = np.sqrt(qbs_ord[:N_c])
                wa = wa * (N_c / np.sum(wa))
            else:
                wa = np.ones(N_c)
            sl_syn = np.zeros_like(gx)
            sl_hp = np.zeros_like(gx)
            sl_lp = np.zeros_like(gx)
            for k in range(N_c):
                amp_k = A_avg_pct * wa[k]
                sl_syn += amp_k * np.interp(gammas[k], theta_tab, prof_full)
                sl_hp += amp_k * np.interp(gammas[k], theta_tab, prof_hp)
                sl_lp += amp_k * np.interp(gammas[k], theta_tab, prof_lp)
            r05 = analyze_slice(1800.0, lat2, lon2, sl_syn, -0.5, assoc_deg=8.0)
            r07 = analyze_slice(1800.0, lat2, lon2, sl_syn, -0.7, assoc_deg=8.0)
            rhp = analyze_slice(1800.0, lat2, lon2, sl_hp, -0.5, assoc_deg=8.0)
            rlp = analyze_slice(1800.0, lat2, lon2, sl_lp, -0.5, assoc_deg=8.0)
            mc = r05["mag_comp"]
            mc7 = r07["mag_comp"]
            mch = rhp["mag_comp"]
            st["A1e_ratio_pct"].append((N_c * np.pi * (R_18 * 1e3) ** 2) / A_tot_1800 * 100.0)
            st["A_peak_pct"].append(A_avg_pct)
            st["area_05_pct"].append(mc["area_frac"] * 100.0)
            st["I_05_e10"].append(mc["I_m2"] / 1e10)
            st["rec_05"].append(mc["I_m2"] / I_true)
            st["n_comp_05"].append(mc["n_comp"])
            st["R_med_05_km"].append(mc["R_eq_median_km"])
            st["R_max_05_km"].append(mc["R_eq_max_km"])
            st["mean_dvs_05_pct"].append(mc["mean_dvs_pct"])
            st["min_dvs_05_pct"].append(mc["min_dvs_pct"])
            st["area_07_pct"].append(mc7["area_frac"] * 100.0)
            st["I_07_e10"].append(mc7["I_m2"] / 1e10)
            st["rms_pct"].append(r05["rms_pct"])
            st["hp_area_05_pct"].append(mch["area_frac"] * 100.0)
            st["hp_I_05_e10"].append(mch["I_m2"] / 1e10)
            st["hp_n_comp_05"].append(mch["n_comp"])
            st["hp_R_med_05_km"].append(mch["R_eq_median_km"])
            st["hp_R_max_05_km"].append(mch["R_eq_max_km"])
            st["hp_min_dvs_05_pct"].append(mch["min_dvs_pct"])
            st["hp_rms_pct"].append(rhp["rms_pct"])
            st["lp_rms_pct"].append(rlp["rms_pct"])
            vtot = rlp["rms_pct"] ** 2 + rhp["rms_pct"] ** 2
            st["L1_5_var_frac"].append((rlp["rms_pct"] ** 2) / max(vtot, 1e-12))

        out = {"M_draws": M_draws, "L_max": L_max, "sigma_deg": sig_deg, "qb_weighted": qb_wt}
        for k in keys:
            p16, p50, p84 = np.percentile(st[k], [16, 50, 84])
            out[k] = {"p16": float(p16), "p50": float(p50), "p84": float(p84)}
        return out

    # Grid-resolution convergence check for 2D PPC (1-deg vs 2-deg on median realization)
    lat1 = np.linspace(-90.0, 90.0, 181)
    lon1 = np.arange(-180.0, 180.0, 1.0)
    g1x, g1y, g1z = unit_vecs(lat1[:, None], lon1[None, :])
    g1z = np.broadcast_to(g1z, (len(lat1), len(lon1)))
    prof_chk = make_prof(250.0, 32, 3.0, 0.70, l_min=1)
    sl1 = np.zeros_like(g1x)
    sl2 = np.zeros_like(gx)
    N_chk = 16
    wa_chk = np.sqrt(qbs_ord[:N_chk])
    wa_chk = wa_chk * (N_chk / np.sum(wa_chk))
    for k in range(N_chk):
        hx, hy, hz = unit_vecs(ordered_hs[k][1], ordered_hs[k][2])
        g1 = np.arccos(np.clip(g1x * hx + g1y * hy + g1z * hz, -1.0, 1.0))
        sl1 += (4.6 * wa_chk[k]) * np.interp(g1, theta_tab, prof_chk)
        sl2 += (4.6 * wa_chk[k]) * np.interp(gammas[k], theta_tab, prof_chk)
    r1_chk = analyze_slice(1800.0, lat1, lon1, sl1, -0.5, assoc_deg=8.0)["mag_comp"]
    r2_chk = analyze_slice(1800.0, lat2, lon2, sl2, -0.5, assoc_deg=8.0)["mag_comp"]
    ppc_grid_conv = {
        "grid_1deg": {"area_05_pct": r1_chk["area_frac"] * 100.0, "I_05_e10": r1_chk["I_m2"] / 1e10,
                      "n_comp": r1_chk["n_comp"], "R_med_km": r1_chk["R_eq_median_km"], "R_max_km": r1_chk["R_eq_max_km"]},
        "grid_2deg": {"area_05_pct": r2_chk["area_frac"] * 100.0, "I_05_e10": r2_chk["I_m2"] / 1e10,
                      "n_comp": r2_chk["n_comp"], "R_med_km": r2_chk["R_eq_median_km"], "R_max_km": r2_chk["R_eq_max_km"]},
        "rel_diff_area": float(abs(r2_chk["area_frac"] - r1_chk["area_frac"]) / max(r1_chk["area_frac"], 1e-12)),
        "rel_diff_I": float(abs(r2_chk["I_m2"] - r1_chk["I_m2"]) / max(r1_chk["I_m2"], 1e-12)),
    }

    # Also compute single isolated conduit benchmarks (R_1800=250 km, A_peak=4.6% ~ posterior median)
    single_bench = []
    for L_max, sig_deg, fd in [(24, 3.5, 0.70), (32, 3.0, 0.70), (24, 4.0, 0.70)]:
        R_18 = 250.0
        A_pk = 4.6
        prof = A_pk * make_prof(R_18, L_max, sig_deg, fd) # negative = slow in %
        peak_filt = float(prof.min())
        # Compute 1/e and -0.5% equivalent radii in km along 1D theta_tab
        s_km = r_m * theta_tab / 1e3
        idx_e = np.where(prof <= peak_filt / np.e)[0]
        R_1e_app = float(s_km[idx_e[-1]]) if len(idx_e) > 0 else 0.0
        idx_05 = np.where(prof <= -0.5)[0]
        R_05_app = float(s_km[idx_05[-1]]) if len(idx_05) > 0 else 0.0
        idx_07 = np.where(prof <= -0.7)[0]
        R_07_app = float(s_km[idx_07[-1]]) if len(idx_07) > 0 else 0.0
        single_bench.append({
            "R_true_1800_km": R_18, "A_peak_true_pct": A_pk,
            "L_max": L_max, "sigma_deg": sig_deg, "f_damp": fd,
            "peak_filt_pct": peak_filt, "R_1e_app_km": R_1e_app,
            "R_05_app_km": R_05_app, "R_07_app_km": R_07_app,
        })

    # Superposition PPC: Real planetary L=1..5 background (reconstructed from saved SH coeffs)
    # + Filtered L>=6 posterior conduits (Q_B-weighted, L32 s3.0, M=100 draws) across all 3 models!
    from scipy.special import sph_harm_y
    theta_2deg = np.deg2rad(90.0 - lat2)
    nlat2, nlon2 = len(lat2), len(lon2)
    superposition_res = {}
    superposition_res_L24 = {}
    wn_base = w_base / np.sum(w_base)
    idx_sup = rng.choice(len(wn_base), size=100, replace=True, p=wn_base)
    for mname in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]:
        clm_list = tomo_json["models"][mname]["sh_1800"]["L1_5_clm"]
        F_lp = np.zeros((nlat2, nlon2 // 2 + 1), dtype=np.complex128)
        for l_i, m_i, re_v, im_v in clm_list:
            Y = sph_harm_y(l_i, m_i, theta_2deg, np.zeros_like(theta_2deg)).real
            F_lp[:, m_i] += (re_v + 1j * im_v) * Y
        sl_lp_real = np.fft.irfft(F_lp * nlon2, n=nlon2, axis=1)
        st_s = {k: [] for k in ["area_05_pct", "I_05_e10", "n_comp_05", "R_med_05_km", "R_max_05_km", "mean_dvs_05_pct", "min_dvs_05_pct", "rms_pct"]}
        st_s24 = {k: [] for k in ["area_05_pct", "I_05_e10", "n_comp_05", "R_med_05_km", "R_max_05_km", "mean_dvs_05_pct", "min_dvs_05_pct", "rms_pct"]}
        for ii in idx_sup:
            N_c = int(np.clip(np.round(s_base["N_eff"][ii]), 4, 28))
            R_18 = 0.90 * s_base["R_base_km"][ii]
            A_avg = 100.0 * s_base["I_true"][ii] / (N_c * np.pi * (R_18 * 1e3) ** 2)
            prof_hp = make_prof(R_18, 32, 3.0, s_base["f_rec"][ii], l_min=6)
            prof_hp24 = make_prof(R_18, 24, 3.5, s_base["f_rec"][ii], l_min=6)
            wa = np.sqrt(qbs_ord[:N_c])
            wa = wa * (N_c / np.sum(wa))
            sl_sup = sl_lp_real.copy()
            sl_sup24 = sl_lp_real.copy()
            for k in range(N_c):
                sl_sup += (A_avg * wa[k]) * np.interp(gammas[k], theta_tab, prof_hp)
                sl_sup24 += (A_avg * wa[k]) * np.interp(gammas[k], theta_tab, prof_hp24)
            for sl_cur, st_cur in [(sl_sup, st_s), (sl_sup24, st_s24)]:
                r05 = analyze_slice(1800.0, lat2, lon2, sl_cur, -0.5, assoc_deg=8.0)
                mc = r05["mag_comp"]
                st_cur["area_05_pct"].append(mc["area_frac"] * 100.0)
                st_cur["I_05_e10"].append(mc["I_m2"] / 1e10)
                st_cur["n_comp_05"].append(mc["n_comp"])
                st_cur["R_med_05_km"].append(mc["R_eq_median_km"])
                st_cur["R_max_05_km"].append(mc["R_eq_max_km"])
                st_cur["mean_dvs_05_pct"].append(mc["mean_dvs_pct"])
                st_cur["min_dvs_05_pct"].append(mc["min_dvs_pct"])
                st_cur["rms_pct"].append(r05["rms_pct"])
        l15_mc = tomo_json["models"][mname]["sh_1800"]["L1_5_slice_05"]["mag_comp"]
        full_mc = tomo_json["models"][mname]["slices_abs"]["1800"]["-0.5"]["mag_comp"]
        ref_l15 = {
            "area_05_pct": float(l15_mc["area_frac"] * 100.0),
            "I_05_e10": float(l15_mc["I_m2"] / 1e10),
            "n_comp_05": int(l15_mc["n_comp"]),
            "R_med_05_km": float(l15_mc["R_eq_median_km"]),
            "R_max_05_km": float(l15_mc["R_eq_max_km"]),
            "mean_dvs_05_pct": float(l15_mc["mean_dvs_pct"]),
            "min_dvs_05_pct": float(l15_mc["min_dvs_pct"]),
        }
        ref_full = {
            "area_05_pct": float(full_mc["area_frac"] * 100.0),
            "I_05_e10": float(full_mc["I_m2"] / 1e10),
            "n_comp_05": int(full_mc["n_comp"]),
            "R_med_05_km": float(full_mc["R_eq_median_km"]),
            "R_max_05_km": float(full_mc["R_eq_max_km"]),
            "mean_dvs_05_pct": float(full_mc["mean_dvs_pct"]),
            "min_dvs_05_pct": float(full_mc["min_dvs_pct"]),
        }
        sup_dict = {k: {"p16": float(np.percentile(v, 16)), "p50": float(np.percentile(v, 50)), "p84": float(np.percentile(v, 84))}
                    for k, v in st_s.items()}
        sup_dict["real_L1_5_only"] = ref_l15
        sup_dict["real_full_field"] = ref_full
        superposition_res[mname] = sup_dict

        sup_dict24 = {k: {"p16": float(np.percentile(v, 16)), "p50": float(np.percentile(v, 50)), "p84": float(np.percentile(v, 84))}
                      for k, v in st_s24.items()}
        sup_dict24["real_L1_5_only"] = ref_l15
        sup_dict24["real_full_field"] = ref_full
        superposition_res_L24[mname] = sup_dict24

    return {
        "single_conduit_benchmark": single_bench,
        "ppc_grid_convergence": ppc_grid_conv,
        "baseline_equal_L24_s3.5": run_cfg(s_base, w_base, 24, 3.5, qb_wt=False),
        "baseline_QBwt_L24_s3.5": run_cfg(s_base, w_base, 24, 3.5, qb_wt=True),
        "baseline_QBwt_L32_s3.0": run_cfg(s_base, w_base, 32, 3.0, qb_wt=True),
        "contour_frec_broad_QBwt_L32_s3.0": run_cfg(s_broad, w_broad, 32, 3.0, qb_wt=True, fixed_fd=0.70),
        "superposition_real_L1_5_plus_conduits_L32": superposition_res,
        "superposition_real_L1_5_plus_conduits_L24": superposition_res_L24,
    }


def run_inference(
    tomo_path=None,
    ascent_path=None,
    out_path=None,
    N_main=500000,
    seed=20261225,
    dT_base_cap_primary=1280.0,
):
    if tomo_path is None:
        tomo_path = os.path.join(BASE_DIR, "data", "tomography_summary.json")
    if ascent_path is None:
        ascent_path = os.path.join(BASE_DIR, "data", "ascent_suite.json")
    if out_path is None:
        out_path = os.path.join(BASE_DIR, "data", "joint_posterior.json")

    tomo = json.load(open(tomo_path))
    ascent = json.load(open(ascent_path))
    surr, surr_meta = fit_ascent_surrogates(ascent)
    cgeom_fit = calibrate_C_geom(ascent)

    from tomography_inventory import HOTSPOTS
    mag_qbs = np.array([v[3] for v in HOTSPOTS.values() if v[2] == "mag"])
    cv_hoggard = float(np.std(mag_qbs) / np.mean(mag_qbs))

    print("RBF ascent surrogate fits (252-case PDE grid, LOO-CV):")
    for k, v in surr_meta.items():
        extra = f", med_id_diff={v['median_rel_diff_vs_alpha_dT_identity']:.3f}" if "median_rel_diff_vs_alpha_dT_identity" in v else ""
        print(f"  {k:16s}: n={v['n_fit']:3d}, RMSE_LOO={v['rmse_loo_log']:.4f}, R2_LOO={v['r2_loo']:.4f}{extra}")
    print(f"Hoggard 48 magmatic swells CV = {cv_hoggard:.3f} (1 + CV^2 = {1.0 + cv_hoggard**2:.2f})")

    r18_m = (6371.0 - 1800.0) * 1e3
    sphere_18 = 4.0 * np.pi * r18_m ** 2
    I_vals_mag, A_vals_mag, I_vals_all = [], [], []
    direct_benchmarks = {}
    for m in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]:
        s05 = tomo["models"][m]["slices_abs"]["1800"]["-0.5"]
        s07 = tomo["models"][m]["slices_abs"]["1800"]["-0.7"]
        s1s = tomo["models"][m]["slices_sigma"]["1800"]["-1.00"]
        I_vals_mag.extend([s05["mag_comp"]["I_m2"], s07["mag_comp"]["I_m2"], s1s["mag_comp"]["I_m2"]])
        A_vals_mag.append(s05["mag_comp"]["area_frac"] * sphere_18)
        I_vals_all.append(s05["all_comp"]["I_m2"])
        direct_benchmarks[m] = {
            "I_mag_05": s05["mag_comp"]["I_m2"],
            "sum_I_sq_mag_05": s05["mag_comp"]["sum_I_sq_m4"],
            "Neff_merged_05": s05["mag_comp"]["I_m2"] ** 2 / max(s05["mag_comp"]["sum_I_sq_m4"], 1e-30),
            "area_mag_05_m2": s05["mag_comp"]["area_frac"] * sphere_18,
            "area_mag_05_pct": s05["mag_comp"]["area_frac"] * 100.0,
            "area_mag_07_pct": s07["mag_comp"]["area_frac"] * 100.0,
            "I_mag_07": s07["mag_comp"]["I_m2"],
            "I_all_05": s05["all_comp"]["I_m2"],
        }
    I_lo = float(min(I_vals_mag))
    I_hi = float(max(max(I_vals_mag), max(I_vals_all)))
    A_tot_1800 = float(np.mean(A_vals_mag))
    print(f"Data-driven 1800 km: I_obs in [{I_lo/1e10:.2f}, {I_hi/1e10:.2f}]e10 m^2, mean A_mag(-0.5%)={A_tot_1800/1e12:.2f}e12 m^2")
    print(f"Primary basal excess temperature limit: dT_base(2700 km) <= {dT_base_cap_primary:.0f} K (0% > 1280 K, 0% upper-grid clip)")

    rng = np.random.default_rng(seed)
    results = {
        "dT_base_cap_primary_K": dT_base_cap_primary,
        "surrogate_meta": surr_meta,
        "cgeom_fit": cgeom_fit,
        "hoggard_48_mag_cv": cv_hoggard,
        "hoggard_48_uneq_factor": 1.0 + cv_hoggard ** 2,
        "tomo_I_obs_range_m2": [I_lo, I_hi],
        "A_tot_1800_m2": A_tot_1800,
        "direct_tomo_benchmarks": direct_benchmarks,
        "posteriors": {},
        "prior_only": {},
        "tomography_information_audit": {},
        "dT_base_cap_ablation": {},
        "bottom_up_generative_check": {},
        "tomo_width_ppc": {},
        "geotherm_ablation": {},
        "neff_ablation": {},
        "extra_ablations": {},
        "mc_convergence": [],
        "spearman_sensitivity": {},
    }

    s_primary_saved = None
    out_primary_saved = None
    w_primary_saved = None

    for mode in ["thermal", "Fe_LLSVP", "MORB"]:
        s = sample_prior(N_main, rng, mode, (I_lo, I_hi), A_tot_1800, (0.67, 1.0))
        out = forward_eval(s, surr, cgeom_fit, dT_base_max=dT_base_cap_primary)
        w_prior = out["valid"].astype(np.float64)
        results["prior_only"][mode] = summarize_posterior(s, out, w_prior)

        results["posteriors"][mode] = {}
        for scen in ["S1_magmatic", "S2_all", "S3_plateau"]:
            ll = log_lik_swell(out["Q_B_swell_Mgs"], scen)
            m_ok = w_prior > 0
            w_no_cmb = np.where(m_ok, np.exp(ll - float(np.max(ll[m_ok]))), 0.0)
            w_with_cmb = w_no_cmb * (out["Q_CMB_plume_TW"] <= s["Q_CMB"]).astype(np.float64)
            results["posteriors"][mode][scen] = {
                "no_cmb_cap": summarize_posterior(s, out, w_no_cmb),
                "with_cmb_cap": summarize_posterior(s, out, w_with_cmb),
            }

            if mode == "Fe_LLSVP" and scen == "S3_plateau":
                s_primary_saved = s
                out_primary_saved = out
                w_primary_saved = w_with_cmb
                wn = w_with_cmb / np.sum(w_with_cmb)
                idx = rng.choice(N_main, size=min(25000, N_main), replace=True, p=wn)
                sens_q, sens_f = {}, {}
                for pk in ["I_obs", "f_rec", "S_T", "alpha_lm", "B_r", "N_eff", "R_base_km", "eta_m", "gamma_eta", "dT_sub", "f_660", "f_swell", "Q_CMB"]:
                    sens_q[pk] = float(spearmanr(s[pk][idx], out["Q_CMB_plume_TW"][idx]).statistic)
                    sens_f[pk] = float(spearmanr(s[pk][idx], out["f_plume"][idx]).statistic)
                results["spearman_sensitivity"]["Fe_LLSVP_S3_Q_CMB_plume"] = sens_q
                results["spearman_sensitivity"]["Fe_LLSVP_S3_f_plume"] = sens_f

    def run_ablation(mode="Fe_LLSVP", scen="S3_plateau", N=300000, I_range=None,
                     use_swell=True, dT_base_max=dT_base_cap_primary,
                     legacy_dTpeak_only=False, pde_consistent_1800=False, **kw):
        Ir = (I_lo, I_hi) if I_range is None else I_range
        sa = sample_prior(N, rng, mode, Ir, A_tot_1800, **kw)
        oa = forward_eval(sa, surr, cgeom_fit, dT_base_max=dT_base_max,
                          legacy_dTpeak_only=legacy_dTpeak_only,
                          pde_consistent_1800=pde_consistent_1800)
        mok = oa["valid"]
        if use_swell:
            lla = log_lik_swell(oa["Q_B_swell_Mgs"], scen)
            w_no = np.where(mok, np.exp(lla - float(np.max(lla[mok]))), 0.0)
        else:
            w_no = mok.astype(np.float64)
        w_yes = w_no * (oa["Q_CMB_plume_TW"] <= sa["Q_CMB"]).astype(np.float64)
        return (
            {"no_cmb_cap": summarize_posterior(sa, oa, w_no), "with_cmb_cap": summarize_posterior(sa, oa, w_yes)},
            sa, w_yes,
        )

    # --- 1. Tomography information-content audit (Point 1) ---
    audit = {}
    audit["baseline_I_1.0x"] = results["posteriors"]["Fe_LLSVP"]["S3_plateau"]
    audit["scale_I_0.5x"], _, _ = run_ablation(I_range=(0.5 * I_lo, 0.5 * I_hi), f_swell_range=(0.67, 1.0))
    audit["scale_I_2.0x"], _, _ = run_ablation(I_range=(2.0 * I_lo, 2.0 * I_hi), f_swell_range=(0.67, 1.0))
    audit["wide_I_0.2x_5.0x"], _, _ = run_ablation(I_range=(0.2 * I_lo, 5.0 * I_hi), f_swell_range=(0.67, 1.0))
    audit["no_swell_tomo_plus_cmb"], _, _ = run_ablation(use_swell=False, f_swell_range=(0.67, 1.0))
    audit["no_tomo_swell_plus_cmb"] = run_no_tomography_baseline(300000, rng, surr, scen="S3_plateau", dT_base_max=dT_base_cap_primary)
    audit["contour_frec_broad_endmember"], s_broad_saved, w_broad_saved = run_ablation(
        f_swell_range=(0.67, 1.0), f_rec_range=(0.25, 0.50), R_base_range=(250.0, 400.0), N_eff_range=(18.0, 35.0)
    )
    results["tomography_information_audit"] = audit

    # --- 2. Basal excess-temperature physical limit ablation (Point 2) ---
    tcap = {}
    tcap["dT_base_le_1280_primary"] = results["posteriors"]["Fe_LLSVP"]["S3_plateau"]
    tcap["dT_base_le_1200_dpp_drop"], _, _ = run_ablation(f_swell_range=(0.67, 1.0), dT_base_max=1200.0)
    tcap["dT_base_le_1000_strong_dpp"], _, _ = run_ablation(f_swell_range=(0.67, 1.0), dT_base_max=1000.0)
    tcap["dT_base_le_1400_high_Tcmb"], _, _ = run_ablation(f_swell_range=(0.67, 1.0), dT_base_max=1400.0)
    tcap["pde_consistent_r_dT_r_R_le_1280"], _, _ = run_ablation(f_swell_range=(0.67, 1.0), dT_base_max=1280.0, pde_consistent_1800=True)
    tcap["legacy_dTpeak_lt_1200_unfiltered"], _, _ = run_ablation(f_swell_range=(0.67, 1.0), legacy_dTpeak_only=True)
    results["dT_base_cap_ablation"] = tcap

    # --- 3. Independent bottom-up generative Bayesian cross-check (Point 1 & Point 2) ---
    print("\nRunning independent bottom-up generative Bayesian check (N=500,000, dT_base ~ U[350, 1280] K)...")
    rng_bu = np.random.default_rng(seed + 202)
    results["bottom_up_generative_check"], results["kl_information_bits"] = run_bottom_up_generative_check(
        500000, rng_bu, surr, cgeom_fit, I_lo, I_hi, dT_base_max=dT_base_cap_primary
    )

    # --- 4. 2D spherical forward-filtered conduit PPC against real tomography (Point 1) ---
    print("Running 2D spherical forward-filtered conduit PPC (150 draws x 4 configs + 3-model L<=5 superposition)...")
    rng_ppc = np.random.default_rng(seed + 99)
    results["tomo_width_ppc"] = run_tomo_width_ppc(
        s_primary_saved, w_primary_saved, s_broad_saved, w_broad_saved, A_tot_1800, tomo, rng_ppc, M_draws=150
    )

    # --- 4. Standard targeted ablations ---
    results["extra_ablations"]["f_swell_1.0_S3"], _, _ = run_ablation(f_swell_range=(1.0, 1.0))
    results["extra_ablations"]["f_swell_liu2025_0.50_0.67_S3"], _, _ = run_ablation(f_swell_range=(0.50, 0.67))
    results["extra_ablations"]["f_swell_liu2025_0.50_0.67_S2"], _, _ = run_ablation(scen="S2_all", f_swell_range=(0.50, 0.67))
    results["extra_ablations"]["uneq_cv_0.93_S3"], _, _ = run_ablation(f_swell_range=(0.67, 1.0), cv_flux=cv_hoggard)
    results["extra_ablations"]["f_rec_clipped_0.25_0.70_S3"], _, _ = run_ablation(f_swell_range=(0.67, 1.0), f_rec_range=(0.25, 0.70))

    for glabel, grange in [("adiabatic_0K", (0.0, 1.0)), ("mod_subad_100_200K", (100.0, 200.0)), ("strong_subad_200_300K", (200.0, 300.0))]:
        results["geotherm_ablation"][glabel], _, _ = run_ablation(N=250000, f_swell_range=(0.67, 1.0), dT_sub_range=grange)

    for nlabel, nrange in [("merged_stems_3_7", (3.0, 7.0)), ("individual_conduits_12_28", (12.0, 28.0))]:
        results["neff_ablation"][nlabel], _, _ = run_ablation(N=250000, f_swell_range=(0.67, 1.0), N_eff_range=nrange)

    # --- 6. Additional robustness checks (conduit radius sensitivity, slab bounds, Q_CMB prior, 1500 km anchor) ---
    rob = {}
    R_1800_p = 0.90 * s_primary_saved["R_base_km"]
    for R_tgt in [200, 290, 340]:
        rob[f"radius_R1800_{R_tgt}pm50"] = summarize_posterior(
            s_primary_saved, out_primary_saved,
            w_primary_saved * np.exp(-0.5 * ((R_1800_p - float(R_tgt)) / 50.0) ** 2),
        )
    rng_rad = np.random.default_rng(seed + 404)
    s_rn = sample_prior(250000, rng_rad, "Fe_LLSVP", (I_lo, I_hi), A_tot_1800, (0.67, 1.0), R_base_range=(150.0, 250.0))
    o_rn = forward_eval(s_rn, surr, cgeom_fit, dT_base_max=dT_base_cap_primary)
    mok_rn = o_rn["valid"]
    ll_rn = log_lik_swell(o_rn["Q_B_swell_Mgs"], "S3_plateau")
    w_rn = np.where(mok_rn, np.exp(ll_rn - float(np.max(ll_rn[mok_rn]))), 0.0) * (o_rn["Q_CMB_plume_TW"] <= s_rn["Q_CMB"])
    rob["radius_Rbase_150_250"] = summarize_posterior(s_rn, o_rn, w_rn)
    # Conduit-scale (L>=6) only tomographic anchor (excluding 100% of planetary l<=5 LLSVP background)
    rng_hp = np.random.default_rng(seed + 505)
    I_hp05 = [tomo["models"][m]["sh_1800"]["Lge6_slice_05"]["mag_comp"]["I_m2"] for m in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]]
    I_hp03 = [tomo["models"][m]["sh_1800"]["Lge6_slice_03"]["mag_comp"]["I_m2"] for m in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]]
    for hp_key, hp_range, hp_frec in [
        ("Lge6_only_05pct_hp_calibrated", (min(I_hp05), max(I_hp05)), (0.12, 0.28)),
        ("Lge6_only_03pct_base_frec", (min(I_hp03), max(I_hp03)), (0.45, 0.90)),
    ]:
        s_hp = sample_prior(250000, rng_hp, "Fe_LLSVP", hp_range, A_tot_1800, (0.67, 1.0), f_rec_range=hp_frec)
        o_hp = forward_eval(s_hp, surr, cgeom_fit, dT_base_max=dT_base_cap_primary)
        mok_hp = o_hp["valid"]
        ll_hp = log_lik_swell(o_hp["Q_B_swell_Mgs"], "S3_plateau")
        w_hp = np.where(mok_hp, np.exp(ll_hp - float(np.max(ll_hp[mok_hp]))), 0.0) * (o_hp["Q_CMB_plume_TW"] <= s_hp["Q_CMB"])
        rob[hp_key] = summarize_posterior(s_hp, o_hp, w_hp)
    rob["slab_ge_2TW"] = summarize_posterior(
        s_primary_saved, out_primary_saved,
        w_primary_saved * (out_primary_saved["Q_slab_TW"] >= 2.0),
    )
    rob["anderson2002_slab_3.8pm0.6"] = summarize_posterior(
        s_primary_saved, out_primary_saved,
        w_primary_saved * np.exp(-0.5 * ((out_primary_saved["Q_slab_TW"] - 3.8) / 0.6) ** 2),
    )
    ll_q12_5 = -0.5 * ((s_primary_saved["Q_CMB"] - 12.0) / 5.0) ** 2
    rob["Q_CMB_prior_12pm3"] = summarize_posterior(
        s_primary_saved, out_primary_saved,
        w_primary_saved * np.exp(-0.5 * ((s_primary_saved["Q_CMB"] - 12.0) / 3.0) ** 2 - ll_q12_5),
    )
    rob["Q_CMB_prior_15pm5"] = summarize_posterior(
        s_primary_saved, out_primary_saved,
        w_primary_saved * np.exp(-0.5 * ((s_primary_saved["Q_CMB"] - 15.0) / 5.0) ** 2 - ll_q12_5),
    )
    # Multi-depth tomography anchor check at z = 1500 km
    rng_15 = np.random.default_rng(seed + 303)
    r15_m = (6371.0 - 1500.0) * 1e3
    sph15 = 4.0 * np.pi * (r15_m ** 2)
    Iv15, Av15 = [], []
    for m in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]:
        s05 = tomo["models"][m]["slices_abs"]["1500"]["-0.5"]
        s07 = tomo["models"][m]["slices_abs"]["1500"]["-0.7"]
        s1s = tomo["models"][m]["slices_sigma"]["1500"]["-1.00"]
        Iv15.extend([s05["mag_comp"]["I_m2"], s07["mag_comp"]["I_m2"], s1s["mag_comp"]["I_m2"]])
        Av15.append(s05["mag_comp"]["area_frac"] * sph15)
    I15_lo = float(min(Iv15))
    I15_hi = float(max(max(Iv15), max(tomo["models"][m]["slices_abs"]["1500"]["-0.5"]["all_comp"]["I_m2"] for m in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"])))
    s15 = sample_prior(300000, rng_15, "Fe_LLSVP", (I15_lo, I15_hi), float(np.mean(Av15)), (0.67, 1.0))
    s15["alpha_lm"] = s15["alpha_lm"] * (1.74 / 1.60)
    s15["eta_m"] = s15["eta_m"] * 0.71
    s15["S_eff"] = s15["S_T"] + (s15["S_eff"] - s15["S_T"]) * (1.74 / 1.60)
    v15 = s15["S_eff"] > 0.20 * s15["S_T"]
    J15 = s15["I_true"] / np.where(v15, s15["S_eff"], 1e-4)
    R15_m = 0.87 * s15["R_base_km"] * 1e3
    dTp15 = J15 / (s15["N_eff"] * np.pi * (R15_m ** 2))
    dTb15 = dTp15 / 0.72
    v15 = v15 & (dTb15 >= 100.0) & (dTb15 <= dT_base_cap_primary)
    b_ns, b_zf = cgeom_fit["no_slip"]["beta"], cgeom_fit["zero_flux"]["beta"]
    R_gk15 = np.clip(R15_m / 1e3, 135.0, 450.0)
    C15 = np.exp((1.0 - s15["bc_w_zf"]) * (b_ns[0] + b_ns[1] * np.log(s15["gamma_eta"]) + b_ns[2] * np.log(R_gk15 / 250.0)) +
                 s15["bc_w_zf"] * (b_zf[0] + b_zf[1] * np.log(s15["gamma_eta"]) + b_zf[2] * np.log(R_gk15 / 250.0)))
    Q15_TW = C15 * (4860.0 ** 2 * s15["cp"] * s15["alpha_lm"] * 9.93 * (1.0 - s15["B_r"]) / (4.0 * np.pi * s15["eta_m"])) * ((J15 ** 2) / s15["N_eff"]) / 1e12
    L15_27 = np.clip(np.exp(eval_surrogate(surr["L_1500_2700"], dTb15, s15["R_base_km"], s15["B_r"], s15["dT_sub"]) + 0.5 * s15["l_model_noise"]), 0.30, 1.02)
    L200_27 = np.clip(np.exp(eval_surrogate(surr["L_200_2700"], dTb15, s15["R_base_km"], s15["B_r"], s15["dT_sub"]) + s15["l_model_noise"]), 0.08, 0.96) * s15["f_660"]
    rBr15 = np.exp(np.clip(eval_surrogate(surr["r_Br_200_1800"], dTb15, s15["R_base_km"], np.maximum(s15["B_r"], 0.20), s15["dT_sub"]), -1.2, 1.5))
    Br200_15 = s15["B_r"] * rBr15
    v15 = v15 & (Br200_15 < 0.98)
    Q27_15 = Q15_TW / L15_27
    QCMB_p15 = Q27_15 / s15["f_tbl"]
    Qum_15 = Q27_15 * L200_27
    QBs_15 = s15["f_swell"] * np.maximum(1.0 - Br200_15, 0.0) * (s15["alpha_um"] / s15["cp"]) * (Qum_15 * 1e12) / 1e3
    ll15 = log_lik_swell(QBs_15, "S3_plateau")
    w15 = np.where(v15, np.exp(ll15 - float(np.max(ll15[v15]))), 0.0) * (QCMB_p15 <= s15["Q_CMB"])
    out15 = {
        "valid": v15, "Q_1800_TW": Q15_TW, "Q_CMB_plume_TW": QCMB_p15,
        "f_plume": QCMB_p15 / s15["Q_CMB"], "Q_slab_TW": s15["Q_CMB"] - QCMB_p15,
        "dT_base_est": dTb15,
    }
    rob["anchor_depth_1500km"] = summarize_posterior(s15, out15, w15)
    # Single-tomography-model conditioning checks (pure reweighting of primary ensemble on each model's 1800 km bracket)
    for m_ind in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]:
        s05_m = tomo["models"][m_ind]["slices_abs"]["1800"]["-0.5"]
        s07_m = tomo["models"][m_ind]["slices_abs"]["1800"]["-0.7"]
        s1s_m = tomo["models"][m_ind]["slices_sigma"]["1800"]["-1.00"]
        lo_m = float(min(s07_m["mag_comp"]["I_m2"], s1s_m["mag_comp"]["I_m2"]))
        hi_m = float(s05_m["all_comp"]["I_m2"])
        w_m = w_primary_saved * ((s_primary_saved["I_obs"] >= lo_m) & (s_primary_saved["I_obs"] <= hi_m)).astype(float)
        rob[f"indiv_{m_ind.replace('-', '_')}"] = summarize_posterior(s_primary_saved, out_primary_saved, w_m)
    results["robustness_checks"] = rob

    # --- 7. MC convergence (N = 5e4..1e6) ---
    for Nc in [50000, 100000, 200000, 500000, 1000000]:
        rc = np.random.default_rng(seed + 17)
        sc = sample_prior(Nc, rc, "Fe_LLSVP", (I_lo, I_hi), A_tot_1800, (0.67, 1.0))
        oc = forward_eval(sc, surr, cgeom_fit, dT_base_max=dT_base_cap_primary)
        mok = oc["valid"]
        llc = log_lik_swell(oc["Q_B_swell_Mgs"], "S3_plateau")
        wc = np.where(mok, np.exp(llc - float(np.max(llc[mok]))), 0.0) * (oc["Q_CMB_plume_TW"] <= sc["Q_CMB"])
        qQ = weighted_quantiles(oc["Q_CMB_plume_TW"], wc)
        q18 = weighted_quantiles(oc["Q_1800_TW"], wc)
        qf = weighted_quantiles(oc["f_plume"], wc)
        results["mc_convergence"].append({
            "N": Nc, "ess": ess_of(wc),
            "Q_1800_p50": q18[2],
            "Q_CMB_plume_p16": qQ[1], "Q_CMB_plume_p50": qQ[2], "Q_CMB_plume_p84": qQ[3],
            "f_plume_p16": qf[1], "f_plume_p50": qf[2], "f_plume_p84": qf[3],
        })

    # --- Print clean summary tables ---
    print("\n=== NO CMB CAP (dT_base <= 1280 K) ===")
    for mode in ["thermal", "Fe_LLSVP", "MORB"]:
        for scen in ["S1_magmatic", "S2_all", "S3_plateau"]:
            r = results["posteriors"][mode][scen]["no_cmb_cap"]
            if r["ess"] < 10:
                continue
            print(f"  {mode:8s} {scen:11s} (ESS={r['ess']:6.0f}): "
                  f"Q1800={r['Q_1800_TW']['p50']:5.2f} [{r['Q_1800_TW']['p16']:4.2f},{r['Q_1800_TW']['p84']:5.2f}] | "
                  f"Q_CMB_p={r['Q_CMB_plume_TW']['p50']:5.2f} [{r['Q_CMB_plume_TW']['p16']:4.2f},{r['Q_CMB_plume_TW']['p84']:5.2f}] | "
                  f"P(<=CMB)={r['P_plume_lt_CMB']:.2f} | >1280={r['clip_rates']['dT_base_gt_1280']:.3f} | clip_hi={r['clip_rates']['dT_base_hi']:.3f} | clip_Br={r['clip_rates']['B_r_hi']:.3f}")

    print("\n=== WITH CMB CAP (Q_plume^CMB <= 12 +- 5 TW, dT_base <= 1280 K) ===")
    for mode in ["thermal", "Fe_LLSVP", "MORB"]:
        for scen in ["S1_magmatic", "S2_all", "S3_plateau"]:
            r = results["posteriors"][mode][scen]["with_cmb_cap"]
            if r["ess"] < 10:
                continue
            print(f"  {mode:8s} {scen:11s} (ESS={r['ess']:6.0f}): "
                  f"Q1800={r['Q_1800_TW']['p50']:4.2f} [{r['Q_1800_TW']['p16']:4.2f},{r['Q_1800_TW']['p84']:5.2f}] | "
                  f"Q1000={r['Q_1000_TW']['p50']:4.2f} ({r['f_1000_over_CMB']['p50']:.2f} CMB) | "
                  f"Q_CMB_p={r['Q_CMB_plume_TW']['p50']:5.2f} [{r['Q_CMB_plume_TW']['p16']:4.2f},{r['Q_CMB_plume_TW']['p84']:5.2f}] | "
                  f"Q_CMB={r['Q_CMB']['p50']:5.2f} | f_p={r['f_plume']['p50']:.2f} [{r['f_plume']['p16']:.2f},{r['f_plume']['p84']:.2f}] | "
                  f"Qslab={r['Q_slab_TW']['p50']:4.2f} | dTb={r['dT_base_est']['p50']:.0f}K | clip_lo={r['clip_rates']['dT_base_lo']:.3f}")

    print("\n=== TOMOGRAPHY INFORMATION AUDIT (Fe_LLSVP, S3, with CMB cap) ===")
    for k, d in audit.items():
        ry = d["with_cmb_cap"]
        eta_str = f"{ry['eta_m']['p50']:.2e}" if "eta_m" in ry else "   n/a  "
        w_str = f"{ry['w_1800_cmyr']['p50']:4.2f}" if "w_1800_cmyr" in ry else " n/a"
        a1e_str = f"{ry['A_1e_frac_of_obs']['p50']*100:4.1f}%" if "A_1e_frac_of_obs" in ry else " n/a "
        print(f"  {k:30s}: Q18={ry['Q_1800_TW']['p50']:5.2f} Q_CMB_p={ry['Q_CMB_plume_TW']['p50']:5.2f} [{ry['Q_CMB_plume_TW']['p16']:4.2f},{ry['Q_CMB_plume_TW']['p84']:5.2f}] "
              f"f_p={ry['f_plume']['p50']:.3f} [{ry['f_plume']['p16']:.2f},{ry['f_plume']['p84']:.2f}] | eta={eta_str} w={w_str} A1e/Aobs={a1e_str}")

    print("\n=== BASAL TEMPERATURE CAP ABLATION (Fe_LLSVP, S3, with CMB cap) ===")
    for k, d in tcap.items():
        ry = d["with_cmb_cap"]
        print(f"  {k:34s}: Q18={ry['Q_1800_TW']['p50']:5.2f} Q_CMB_p={ry['Q_CMB_plume_TW']['p50']:5.2f} [{ry['Q_CMB_plume_TW']['p16']:4.2f},{ry['Q_CMB_plume_TW']['p84']:5.2f}] "
              f"f_p={ry['f_plume']['p50']:.3f} | dTp={ry['dT_peak_1800']['p50']:.0f}K dTb={ry['dT_base_est']['p50']:.0f}K "
              f"(>1280:{ry['clip_rates']['dT_base_gt_1280']:.3f}, >1200:{ry['clip_rates']['dT_base_gt_1200']:.3f}, >1400:{ry['clip_rates']['dT_base_hi']:.3f})")

    print("\n=== INDEPENDENT BOTTOM-UP GENERATIVE BAYESIAN CHECK (Fe_LLSVP, dT_base ~ U[350,1280] K) ===")
    for k, ry in results["bottom_up_generative_check"].items():
        print(f"  {k:26s}: ESS={ry['ess']:6.0f} Q18={ry['Q_1800_TW']['p50']:5.2f} Q_CMB_p={ry['Q_CMB_plume_TW']['p50']:5.2f} [{ry['Q_CMB_plume_TW']['p16']:4.2f},{ry['Q_CMB_plume_TW']['p84']:5.2f}] "
              f"f_p={ry['f_plume']['p50']:.3f} | eta={ry['eta_m']['p50']:.2e} w={ry['w_1800_cmyr']['p50']:.2f} I_pred={ry['I_obs_pred_e10']['p50']:.1f}e10")
    kl = results["kl_information_bits"]
    print("  Incremental Shannon KL divergence (bits):")
    for k in ["add_tomo_box_over_S3_cmb", "add_tomo_tight_over_S3_cmb", "add_S3_swell_over_tomo_cmb"]:
        v = kl[k]
        print(f"    {k:28s}: Q_CMB_p={v['Q_CMB_plume']:.3f}, f_plume={v['f_plume']:.3f}, eta_m={v['eta_m']:.3f}, w_1800={v['w_1800']:.3f}")

    print("\n=== 2D SPHERICAL FORWARD-FILTERED PPC (1800 km, -0.5% / -0.7% / L>=6 magmatic) ===")
    for k in ["baseline_equal_L24_s3.5", "baseline_QBwt_L24_s3.5", "baseline_QBwt_L32_s3.0", "contour_frec_broad_QBwt_L32_s3.0"]:
        p = results["tomo_width_ppc"][k]
        print(f"  {k:34s}: A05={p['area_05_pct']['p50']:.2f}% [{p['area_05_pct']['p16']:.2f},{p['area_05_pct']['p84']:.2f}] "
              f"n={p['n_comp_05']['p50']:.0f} Rmed={p['R_med_05_km']['p50']:.0f} Rmax={p['R_max_05_km']['p50']:.0f}km "
              f"mean={p['mean_dvs_05_pct']['p50']:.2f}% min={p['min_dvs_05_pct']['p50']:.2f}% "
              f"I05={p['I_05_e10']['p50']:.2f}e10 (rec={p['rec_05']['p50']:.2f}) | "
              f"L>=6: A={p['hp_area_05_pct']['p50']:.2f}% Rmax={p['hp_R_max_05_km']['p50']:.0f}km min={p['hp_min_dvs_05_pct']['p50']:.2f}% "
              f"L1-5_var={p['L1_5_var_frac']['p50']*100:.0f}%")
    print("  --- Real L<=5 alone vs. Real L<=5 + Filtered Conduits (L32 s3.0 & L24 s3.5) vs. Real Full ---")
    for mname, ps in results["tomo_width_ppc"]["superposition_real_L1_5_plus_conduits_L32"].items():
        ps24 = results["tomo_width_ppc"]["superposition_real_L1_5_plus_conduits_L24"][mname]
        l15 = ps["real_L1_5_only"]
        fl = ps["real_full_field"]
        print(f"  {mname:12s} L<=5 ALONE           : A05={l15['area_05_pct']:.2f}% n={l15['n_comp_05']:2d} Rmed={l15['R_med_05_km']:.0f} Rmax={l15['R_max_05_km']:.0f}km "
              f"mean={l15['mean_dvs_05_pct']:.2f}% min={l15['min_dvs_05_pct']:.2f}% I05={l15['I_05_e10']:.2f}e10")
        print(f"  {mname:12s} L<=5 + CONDUITS L32  : A05={ps['area_05_pct']['p50']:.2f}% [{ps['area_05_pct']['p16']:.2f},{ps['area_05_pct']['p84']:.2f}] "
              f"n={ps['n_comp_05']['p50']:.1f} Rmed={ps['R_med_05_km']['p50']:.0f} Rmax={ps['R_max_05_km']['p50']:.0f}km "
              f"mean={ps['mean_dvs_05_pct']['p50']:.2f}% min={ps['min_dvs_05_pct']['p50']:.2f}% I05={ps['I_05_e10']['p50']:.2f}e10 rms={ps['rms_pct']['p50']:.2f}%")
        print(f"  {mname:12s} L<=5 + CONDUITS L24  : A05={ps24['area_05_pct']['p50']:.2f}% [{ps24['area_05_pct']['p16']:.2f},{ps24['area_05_pct']['p84']:.2f}] "
              f"n={ps24['n_comp_05']['p50']:.1f} Rmed={ps24['R_med_05_km']['p50']:.0f} Rmax={ps24['R_max_05_km']['p50']:.0f}km "
              f"I05={ps24['I_05_e10']['p50']:.2f}e10")
        print(f"  {mname:12s} REAL FULL            : A05={fl['area_05_pct']:.2f}% n={fl['n_comp_05']:2d} Rmed={fl['R_med_05_km']:.0f} Rmax={fl['R_max_05_km']:.0f}km "
              f"mean={fl['mean_dvs_05_pct']:.2f}% min={fl['min_dvs_05_pct']:.2f}% I05={fl['I_05_e10']:.2f}e10")

    print("\n=== ROBUSTNESS CHECKS (Fe_LLSVP, S3, dT_base <= 1280 K, with CMB cap) ===")
    for rk, rv in results["robustness_checks"].items():
        print(f"  {rk:28s}: ESS={rv['ess']:6.0f} Q_CMB_p={rv['Q_CMB_plume_TW']['p50']:5.2f} [{rv['Q_CMB_plume_TW']['p16']:4.2f},{rv['Q_CMB_plume_TW']['p84']:5.2f}] "
              f"Q_CMB={rv['Q_CMB']['p50']:5.2f} f_p={rv['f_plume']['p50']:.3f} [{rv['f_plume']['p16']:.2f},{rv['f_plume']['p84']:.2f}] Qslab={rv['Q_slab_TW']['p50']:4.2f}")

    print("\n=== MC CONVERGENCE ===")
    for c in results["mc_convergence"]:
        print(f"  N={c['N']:7d} ESS={c['ess']:7.0f}: Q1800={c['Q_1800_p50']:.4f} Q_CMB_p={c['Q_CMB_plume_p50']:.4f} f_p={c['f_plume_p50']:.4f}")

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_inference()
