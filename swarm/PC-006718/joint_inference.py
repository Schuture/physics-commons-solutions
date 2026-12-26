#!/usr/bin/env python3
"""
Module 4: Joint Bayesian / Monte Carlo consistency inference coupling:
  1. Multi-model global S-wave tomography (SEMUCB-WM1, SEISGLOB2, S40RTS)
     integrated lower-mantle deficits I = int (-dlnVs) dA [m^2] at z = 1800 km
     with synthetic-resolution amplitude recovery f_rec and effective conduit count N_eff.
  2. Mineral-physics & thermochemical trade-off (H1: pure thermal, H2: Fe-enriched LLSVP,
     H3: recycled oceanic crust MORB).
  3. Exact calibrated axisymmetric Stokes-Poiseuille velocity scaling C_geom(bc, gamma_eta, R)
     and compressible von Mises ascent retention surrogates trained across dT_base in
     [350, 550, 800, 1000, 1200] K (135 PDE runs, zero extrapolation above 800 K!) for
     L(200/1800), L(1000/1800), L(1800/2700), L(200/2700), AND conserved compositional
     buoyancy ratio evolution r_Br_200_1800 = B_r(200 km) / B_r(1800 km).
  4. Uppermost-mantle swell buoyancy flux constraints from Hoggard et al. (2020)
     (S1 magmatic: 46.2 +/- 7.5 Mg/s; S2 all swells: 150 +/- 25 Mg/s; S3 flat plateau
     bridging S1..S2) with Liu et al. (2025, PMC12617514) swell-capture bias f_swell
     (baseline conservative [0.67, 1.0] + full Liu-2025 sensitivity [0.50, 0.67]).
  5. Core-mantle boundary heat-loss budget Q_CMB = 12 +/- 5 TW (truncated to [3, 25] TW),
     reporting posteriors BOTH before and after imposing Q_plume^CMB <= Q_CMB, posterior
     Q_CMB itself (explicitly showing upward conditioning shift), residual slab-rewarming
     sink Q_slab^CMB = Q_CMB - Q_plume^CMB, AND Q_1000 / Q_CMB for exact apples-to-apples
     comparison with Zhang et al. (2026, EPSL 692:120242: 35-45% at ~1040 km depth).

Includes ablations for:
  - Geotherm (dT_sub = 0, 100-200, 200-300 K)
  - Conduit count N_eff (3-7 merged stems vs 12-28 individual conduits)
  - Unequal plume fluxes (CV = 0.93 from Hoggard Table 2 magmatic swells -> 1+CV^2 = 1.86)
  - Contour-clipped recovery factor f_rec in [0.25, 0.70]
  - Swell-capture efficiency f_swell = 1.0 and [0.50, 0.67] (Liu et al. 2025)
  - Surrogate clip hit rates + MC sample-size convergence (N = 5e4..1e6) + Spearman rank
"""

import json
import os
import numpy as np
from scipy.interpolate import RBFInterpolator
from scipy.stats import spearmanr


def fit_ascent_surrogates(ascent_json):
    """
    Fit smooth cubic RBF interpolators in normalized coordinates
    [dT_base, log(R_base), B_r, dT_sub/dT_base] to log(L) across the 135-case
    von Mises ascent PDE grid (dT_base = 350..1200 K). Also fits log(r_Br_200_1800)
    where r_Br_200_1800 = B_r_eff(200) / B_r_eff(1800) (on B_r > 0 surviving cases)
    so Q_B(200 km) uses the conserved compositional buoyancy ratio B_r(200 km)!
    """
    cases = ascent_json["grid_cases"]
    pts = []
    pts_br = []
    targets = {"L_200_1800": [], "L_1800_2700": [], "L_200_2700": [], "L_1000_1800": []}
    y_rbr = []
    y_dT_ratio_check = []
    for c in cases:
        if c["L_200_over_1800"] < 0.04 or c["L_1800_over_2700"] < 0.04 or c["L_200_over_2700"] < 0.03:
            continue
        p = c["params"]
        feat = [
            (p["dT_base"] - 700.0) / 350.0,
            np.log(p["R_base_km"] / 250.0) / 0.5,
            p["B_r"] / 0.25,
            (p["dT_sub"] / p["dT_base"]) / 0.3,
        ]
        pts.append(feat)
        targets["L_200_1800"].append(np.log(c["L_200_over_1800"]))
        targets["L_1800_2700"].append(np.log(c["L_1800_over_2700"]))
        targets["L_200_2700"].append(np.log(c["L_200_over_2700"]))
        L_1000_1800 = c["Q_H_1000_TW"] / max(c["Q_H_1800_TW"], 1e-12)
        targets["L_1000_1800"].append(np.log(max(L_1000_1800, 0.05)))
        if p["B_r"] > 0.0 and c.get("B_r_eff_1800", 0.0) > 0.01 and c.get("B_r_eff_200", 0.0) > 0.01:
            pts_br.append(feat)
            rbr = c["B_r_eff_200"] / c["B_r_eff_1800"]
            y_rbr.append(np.log(rbr))
            # Check exact conserved-dlnrho_C identity: alpha(1800)/alpha(200) * (1/dT_avg_200_over_1800)
            y_dT_ratio_check.append((1.60e-5 / 3.30e-5) / max(c["dT_avg_200_over_1800"], 1e-6))

    pts = np.array(pts)
    models = {}
    meta = {}
    for name, vals in targets.items():
        y = np.array(vals)
        rbf = RBFInterpolator(pts, y, kernel="cubic", smoothing=1e-4)
        pred = rbf(pts)
        rmse = float(np.sqrt(np.mean((y - pred) ** 2)))
        loo_err = []
        for i in range(len(pts)):
            mask = np.arange(len(pts)) != i
            ri = RBFInterpolator(pts[mask], y[mask], kernel="cubic", smoothing=1e-4)
            loo_err.append(float(y[i] - ri(pts[i:i + 1])[0]))
        loo_rmse = float(np.sqrt(np.mean(np.array(loo_err) ** 2)))
        r2_loo = float(1.0 - np.sum(np.array(loo_err) ** 2) / np.sum((y - y.mean()) ** 2))
        models[name] = rbf
        meta[name] = {"n_fit": int(len(pts)), "rmse_train_log": rmse, "rmse_loo_log": loo_rmse, "r2_loo": r2_loo}

    # Fit r_Br_200_1800 on B_r > 0 surviving cases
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
    dT_b = np.clip(dT_base, 350.0, 1200.0)
    R_b = np.clip(R_base_km, 150.0, 400.0)
    Br_b = np.clip(B_r, 0.0, 0.50)
    raw_ratio = dT_sub / np.maximum(dT_b, 1.0)
    ratio = np.clip(raw_ratio, 0.0, 0.60)
    X = np.column_stack([
        (dT_b - 700.0) / 350.0,
        np.log(R_b / 250.0) / 0.5,
        Br_b / 0.25,
        ratio / 0.3,
    ])
    val = rbf(X)
    if track_clips:
        clips = {
            "dT_base_lo": dT_base < 350.0,
            "dT_base_hi": dT_base > 1200.0,
            "R_base_out": (R_base_km < 150.0) | (R_base_km > 400.0),
            "B_r_hi": B_r > 0.50,
            "sub_ratio_hi": raw_ratio > 0.60,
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
                 N_eff_range=(4.0, 28.0), bc_mix_range=(0.0, 1.0), f_rec_range=(0.45, 0.90),
                 cv_flux=0.0):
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
    R_base_km = rng.uniform(150.0, 400.0, N)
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


def forward_eval(s, surr, cgeom_fit):
    rho18 = 5017.0
    g18 = 9.95
    valid = s["S_eff"] > 0.20 * s["S_T"]
    S_eff_safe = np.where(valid, s["S_eff"], 1e-4)

    J_tot = s["I_true"] / S_eff_safe
    dT_mean_1800 = J_tot / s["A_tot_1800"]

    R_1800_m = 0.90 * s["R_base_km"] * 1e3
    dT_peak_1800 = J_tot / (s["N_eff"] * np.pi * (R_1800_m ** 2))
    # Do NOT silently clip below 1200 K: pass exact dT_base_est up to 1400 K check,
    # flag >1400 K as unphysical (exceeds CMB T drop ~1280 K), and track surrogate clips [350, 1200] K!
    dT_base_raw = dT_peak_1800 / 0.78
    valid = valid & (dT_peak_1800 > 50.0) & (dT_peak_1800 < 1200.0)
    dT_base_est = dT_base_raw

    b_ns = cgeom_fit["no_slip"]["beta"]
    b_zf = cgeom_fit["zero_flux"]["beta"]
    R_geom_km = np.clip(0.90 * s["R_base_km"], 135.0, 450.0)
    lC_ns = b_ns[0] + b_ns[1] * np.log(s["gamma_eta"]) + b_ns[2] * np.log(R_geom_km / 250.0)
    lC_zf = b_zf[0] + b_zf[1] * np.log(s["gamma_eta"]) + b_zf[2] * np.log(R_geom_km / 250.0)
    C_geom = np.exp((1.0 - s["bc_w_zf"]) * lC_ns + s["bc_w_zf"] * lC_zf)

    # Unequal plume flux factor: sum_j J_j^2 = (1 + CV^2) * J_tot^2 / N_eff
    uneq_fac = 1.0 + s["cv_flux"] ** 2
    sum_J2 = uneq_fac * (J_tot ** 2) / s["N_eff"]
    Q_1800_W = C_geom * (rho18 ** 2 * s["cp"] * s["alpha_lm"] * g18 * (1.0 - s["B_r"]) / (4.0 * np.pi * s["eta_m"])) * sum_J2
    Q_1800_TW = Q_1800_W / 1e12

    w_1800_cmyr = (Q_1800_W / (rho18 * s["cp"] * np.maximum(J_tot, 1e-12))) * 3.15576e7 * 100.0

    # Ascent retention ratios from 135-case RBF surrogate (trained on dT_base in [350, 1200] K)
    log_L_200_1800, clips = eval_surrogate(surr["L_200_1800"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"], track_clips=True)
    log_L_200_1800 = log_L_200_1800 + s["l_model_noise"]
    log_L_1800_2700 = eval_surrogate(surr["L_1800_2700"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"]) + 0.4 * s["l_model_noise"]
    log_L_1000_1800 = eval_surrogate(surr["L_1000_1800"], dT_base_est, s["R_base_km"], s["B_r"], s["dT_sub"]) + 0.4 * s["l_model_noise"]

    # Conserved compositional buoyancy ratio evolution: B_r(200 km) = B_r(1800 km) * r_Br_200_1800
    # Note: for B_r == 0 (thermal), B_r_200 == 0 identically.
    r_Br = np.exp(np.clip(eval_surrogate(surr["r_Br_200_1800"], dT_base_est, s["R_base_km"], np.maximum(s["B_r"], 0.15), s["dT_sub"]), -1.2, 1.5))
    B_r_200 = np.where(s["B_r"] > 0.0, s["B_r"] * r_Br, 0.0)
    # Reject thermochemical plumes that lose positive buoyancy before reaching 200 km (B_r(200) >= 1)
    valid = valid & (B_r_200 < 0.98)

    L_200_1800 = np.clip(np.exp(log_L_200_1800), 0.10, 0.96) * s["f_660"]
    L_1800_2700 = np.clip(np.exp(log_L_1800_2700), 0.35, 1.02)
    L_1000_1800 = np.clip(np.exp(log_L_1000_1800), 0.30, 1.00)

    Q_2700_TW = Q_1800_TW / L_1800_2700
    Q_CMB_plume_TW = Q_2700_TW / s["f_tbl"]
    Q_1000_TW = Q_1800_TW * L_1000_1800
    Q_um_TW = Q_1800_TW * L_200_1800

    # Uppermost-mantle buoyancy flux [Mg/s] using CONSERVED B_r(200 km)!
    Q_B_um_Mgs = np.maximum(1.0 - B_r_200, 0.0) * (s["alpha_um"] / s["cp"]) * (Q_um_TW * 1e12) / 1e3
    Q_B_swell_Mgs = s["f_swell"] * Q_B_um_Mgs

    f_plume = Q_CMB_plume_TW / s["Q_CMB"]
    f_1000_over_CMB = Q_1000_TW / s["Q_CMB"]  # Exact apples-to-apples metric vs Zhang et al. (2026) 35-45%!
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
              "w_1800_cmyr", "B_r_200", "L_200_2700", "L_200_1800", "L_1800_2700"]:
        qs = weighted_quantiles(out[k], w)
        res[k] = {"p025": qs[0], "p16": qs[1], "p50": qs[2], "p84": qs[3], "p975": qs[4]}
    for k in ["B_r", "eta_m", "N_eff", "R_base_km", "S_T", "f_rec", "f_s", "dT_sub", "f_swell", "f_660", "Q_CMB"]:
        qs = weighted_quantiles(s[k], w)
        res[k] = {"p025": qs[0], "p16": qs[1], "p50": qs[2], "p84": qs[3], "p975": qs[4]}
    res["clip_rates"] = {ck: float(np.sum(wn[cm])) for ck, cm in out["clips"].items()}
    res["valid_frac_prior"] = float(np.mean(out["valid"]))
    res["P_plume_gt_50pct_CMB"] = float(np.sum(wn[out["f_plume"] > 0.5]))
    res["P_plume_lt_CMB"] = float(np.sum(wn[out["Q_CMB_plume_TW"] <= s["Q_CMB"]]))
    return res


def run_inference(
    tomo_path="submission/PC-006718/data/tomography_summary.json",
    ascent_path="submission/PC-006718/data/ascent_suite.json",
    out_path="submission/PC-006718/data/joint_posterior.json",
    N_main=500000,
    seed=20261225,
):
    tomo = json.load(open(tomo_path))
    ascent = json.load(open(ascent_path))
    surr, surr_meta = fit_ascent_surrogates(ascent)
    cgeom_fit = calibrate_C_geom(ascent)

    # Compute exact Hoggard (2020) Table 2 magmatic swell flux CV directly from HOTSPOTS dict
    from tomography_inventory import HOTSPOTS
    mag_qbs = np.array([v[3] for v in HOTSPOTS.values() if v[2] == "mag"])
    cv_hoggard = float(np.std(mag_qbs) / np.mean(mag_qbs))

    print("RBF ascent surrogate fits (135-case PDE grid, LOO-CV):")
    for k, v in surr_meta.items():
        extra = f", med_id_diff={v['median_rel_diff_vs_alpha_dT_identity']:.3f}" if "median_rel_diff_vs_alpha_dT_identity" in v else ""
        print(f"  {k:14s}: n={v['n_fit']:3d}, RMSE_LOO={v['rmse_loo_log']:.4f}, R2_LOO={v['r2_loo']:.4f}{extra}")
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
            "I_all_05": s05["all_comp"]["I_m2"],
        }
    I_lo = float(min(I_vals_mag))
    I_hi = float(max(max(I_vals_mag), max(I_vals_all)))
    A_tot_1800 = float(np.mean(A_vals_mag))
    print(f"Data-driven 1800 km: I_obs in [{I_lo/1e10:.2f}, {I_hi/1e10:.2f}]e10 m^2, mean A_mag(-0.5%)={A_tot_1800/1e12:.2f}e12 m^2")

    rng = np.random.default_rng(seed)
    results = {
        "surrogate_meta": surr_meta,
        "cgeom_fit": cgeom_fit,
        "hoggard_48_mag_cv": cv_hoggard,
        "hoggard_48_uneq_factor": 1.0 + cv_hoggard ** 2,
        "tomo_I_obs_range_m2": [I_lo, I_hi],
        "A_tot_1800_m2": A_tot_1800,
        "direct_tomo_benchmarks": direct_benchmarks,
        "posteriors": {},
        "prior_only": {},
        "geotherm_ablation": {},
        "neff_ablation": {},
        "extra_ablations": {},
        "mc_convergence": [],
        "spearman_sensitivity": {},
    }

    for mode in ["thermal", "Fe_LLSVP", "MORB"]:
        s = sample_prior(N_main, rng, mode, (I_lo, I_hi), A_tot_1800, (0.67, 1.0))
        out = forward_eval(s, surr, cgeom_fit)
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
                wn = w_with_cmb / np.sum(w_with_cmb)
                idx = rng.choice(N_main, size=min(20000, N_main), replace=True, p=wn)
                sens_q, sens_f = {}, {}
                for pk in ["I_obs", "f_rec", "S_T", "alpha_lm", "B_r", "N_eff", "R_base_km", "eta_m", "gamma_eta", "dT_sub", "f_660", "f_swell", "Q_CMB"]:
                    sens_q[pk] = float(spearmanr(s[pk][idx], out["Q_CMB_plume_TW"][idx]).statistic)
                    sens_f[pk] = float(spearmanr(s[pk][idx], out["f_plume"][idx]).statistic)
                results["spearman_sensitivity"]["Fe_LLSVP_S3_Q_CMB_plume"] = sens_q
                results["spearman_sensitivity"]["Fe_LLSVP_S3_f_plume"] = sens_f

    # Extra targeted ablations (Fe_LLSVP, 300k draws each for clean ESS)
    def run_ablation(label, mode="Fe_LLSVP", scen="S3_plateau", N=300000, **kw):
        sa = sample_prior(N, rng, mode, (I_lo, I_hi), A_tot_1800, **kw)
        oa = forward_eval(sa, surr, cgeom_fit)
        mok = oa["valid"]
        lla = log_lik_swell(oa["Q_B_swell_Mgs"], scen)
        w_no = np.where(mok, np.exp(lla - float(np.max(lla[mok]))), 0.0)
        w_yes = w_no * (oa["Q_CMB_plume_TW"] <= sa["Q_CMB"]).astype(np.float64)
        return {"no_cmb_cap": summarize_posterior(sa, oa, w_no), "with_cmb_cap": summarize_posterior(sa, oa, w_yes)}

    results["extra_ablations"]["f_swell_1.0_S3"] = run_ablation("f_swell_1.0", f_swell_range=(1.0, 1.0))
    results["extra_ablations"]["f_swell_liu2025_0.50_0.67_S3"] = run_ablation("liu_S3", f_swell_range=(0.50, 0.67))
    results["extra_ablations"]["f_swell_liu2025_0.50_0.67_S2"] = run_ablation("liu_S2", scen="S2_all", f_swell_range=(0.50, 0.67))
    results["extra_ablations"]["uneq_cv_0.93_S3"] = run_ablation("cv_0.93", f_swell_range=(0.67, 1.0), cv_flux=cv_hoggard)
    results["extra_ablations"]["f_rec_clipped_0.25_0.70_S3"] = run_ablation("f_rec_clip", f_swell_range=(0.67, 1.0), f_rec_range=(0.25, 0.70))

    # Geotherm ablation (Fe_LLSVP, S3_plateau)
    for glabel, grange in [("adiabatic_0K", (0.0, 1.0)), ("mod_subad_100_200K", (100.0, 200.0)), ("strong_subad_200_300K", (200.0, 300.0))]:
        results["geotherm_ablation"][glabel] = run_ablation(glabel, N=250000, f_swell_range=(0.67, 1.0), dT_sub_range=grange)

    # N_eff ablation (Fe_LLSVP, S3_plateau)
    for nlabel, nrange in [("merged_stems_3_7", (3.0, 7.0)), ("individual_conduits_12_28", (12.0, 28.0))]:
        results["neff_ablation"][nlabel] = run_ablation(nlabel, N=250000, f_swell_range=(0.67, 1.0), N_eff_range=nrange)

    # MC convergence table (N = 5e4..1e6)
    for Nc in [50000, 100000, 200000, 500000, 1000000]:
        rc = np.random.default_rng(seed + 17)
        sc = sample_prior(Nc, rc, "Fe_LLSVP", (I_lo, I_hi), A_tot_1800, (0.67, 1.0))
        oc = forward_eval(sc, surr, cgeom_fit)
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

    # Print clean summary tables
    print("\n=== NO CMB CAP (TOMOGRAPHY + ASCENT + SWELLS ONLY) ===")
    for mode in ["thermal", "Fe_LLSVP", "MORB"]:
        for scen in ["S1_magmatic", "S2_all", "S3_plateau"]:
            r = results["posteriors"][mode][scen]["no_cmb_cap"]
            if r["ess"] < 10:
                continue
            print(f"  {mode:8s} {scen:11s} (ESS={r['ess']:6.0f}): "
                  f"Q1800={r['Q_1800_TW']['p50']:5.2f} [{r['Q_1800_TW']['p16']:4.2f},{r['Q_1800_TW']['p84']:5.2f}] | "
                  f"Q1000={r['Q_1000_TW']['p50']:5.2f} | "
                  f"Q_CMB_p={r['Q_CMB_plume_TW']['p50']:5.2f} [{r['Q_CMB_plume_TW']['p16']:4.2f},{r['Q_CMB_plume_TW']['p84']:5.2f}] | "
                  f"Ltot={r['L_200_2700']['p50']:.2f} | P(<=CMB)={r['P_plume_lt_CMB']:.2f} | "
                  f"Br200={r['B_r_200']['p50']:.2f} | clip_dT_hi={r['clip_rates']['dT_base_hi']:.3f}")

    print("\n=== WITH CMB CAP (Q_plume^CMB <= 12 +- 5 TW) ===")
    for mode in ["thermal", "Fe_LLSVP", "MORB"]:
        for scen in ["S1_magmatic", "S2_all", "S3_plateau"]:
            r = results["posteriors"][mode][scen]["with_cmb_cap"]
            if r["ess"] < 10:
                continue
            print(f"  {mode:8s} {scen:11s} (ESS={r['ess']:6.0f}): "
                  f"Q1800={r['Q_1800_TW']['p50']:4.2f} [{r['Q_1800_TW']['p16']:4.2f},{r['Q_1800_TW']['p84']:4.2f}] | "
                  f"Q1000={r['Q_1000_TW']['p50']:4.2f} ({r['f_1000_over_CMB']['p50']:.2f} CMB) | "
                  f"Q_CMB_p={r['Q_CMB_plume_TW']['p50']:5.2f} [{r['Q_CMB_plume_TW']['p16']:4.2f},{r['Q_CMB_plume_TW']['p84']:5.2f}] | "
                  f"Q_CMB={r['Q_CMB']['p50']:4.1f} | f_p={r['f_plume']['p50']:.2f} [{r['f_plume']['p16']:.2f},{r['f_plume']['p84']:.2f}] | "
                  f"Qslab={r['Q_slab_TW']['p50']:4.2f} | Br200={r['B_r_200']['p50']:.2f} | clip_dT_hi={r['clip_rates']['dT_base_hi']:.3f}")

    print("\n=== EXTRA ABLATIONS ===")
    for k, d in results["extra_ablations"].items():
        ry = d["with_cmb_cap"]; rn = d["no_cmb_cap"]
        print(f"  {k:28s}: NO_CAP Q_CMB_p={rn['Q_CMB_plume_TW']['p50']:5.2f} P(<=CMB)={rn['P_plume_lt_CMB']:.3f} | "
              f"CAP Q_CMB_p={ry['Q_CMB_plume_TW']['p50']:5.2f} [{ry['Q_CMB_plume_TW']['p16']:4.2f},{ry['Q_CMB_plume_TW']['p84']:5.2f}] "
              f"f_p={ry['f_plume']['p50']:.2f} Qslab={ry['Q_slab_TW']['p50']:.2f}")

    print("\n=== GEOTHERM & N_EFF ABLATIONS (Fe_LLSVP, S3_plateau) ===")
    for gl, d in results["geotherm_ablation"].items():
        rn, ry = d["no_cmb_cap"], d["with_cmb_cap"]
        print(f"  {gl:24s}: NO_CAP Q_CMB_p={rn['Q_CMB_plume_TW']['p50']:5.2f} Ltot={rn['L_200_2700']['p50']:.2f} P={rn['P_plume_lt_CMB']:.2f} | "
              f"CAP Q_CMB_p={ry['Q_CMB_plume_TW']['p50']:5.2f} f_p={ry['f_plume']['p50']:.2f} Qslab={ry['Q_slab_TW']['p50']:.2f}")
    for nl, d in results["neff_ablation"].items():
        ry = d["with_cmb_cap"]
        print(f"  {nl:24s} (ESS={ry['ess']:5.0f}, valid={ry['valid_frac_prior']:.2f}): Q1800={ry['Q_1800_TW']['p50']:.2f} Q_CMB_p={ry['Q_CMB_plume_TW']['p50']:.2f} f_p={ry['f_plume']['p50']:.2f} dTp={ry['dT_peak_1800']['p50']:.0f}K")

    print("\n=== MC CONVERGENCE ===")
    for c in results["mc_convergence"]:
        print(f"  N={c['N']:7d} ESS={c['ess']:7.0f}: Q1800={c['Q_1800_p50']:.4f} Q_CMB_p={c['Q_CMB_plume_p50']:.4f} f_p={c['f_plume_p50']:.4f}")

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_inference()
