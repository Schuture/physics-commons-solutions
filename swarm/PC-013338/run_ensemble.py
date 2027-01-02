"""
Master Multi-Observatory, Multi-R_ss, Ballistic-Monte-Carlo PFSS Back-Mapping Ensemble
for PC-013338 (Ulysses 1993-2003).

Runs:
  1. 3 independent magnetogram observatories x 5 source-surface radii R_ss in {1.5, 2.0, 2.5, 3.0, 3.5} R_sun:
       - NSO/KPVT (CR 1864-2000, 1993-2003, l_max=90, native 180x360)
       - SOHO/MDI (CR 1911-2000, 1996-2003, l_max=90, 360x720 polar-filled)
       - WSO      (CR 1864-2000, 1993-2003, l_max=29, native 30x72)
  2. Per-CR polarity-optimal R_ss*(CR) hybrid ensemble member (for KPVT, MDI, and WSO).
  3. Inside EVERY (obs, R_ss) member: N_mc = 50 Monte Carlo ballistic back-mapping perturbations
     per day (sigma_lon = 7.5 deg, sigma_v/v = 10%, sigma_lat = 2.5 deg), recording:
       - Per-MC-draw Strong vs Weak O7+/O6+ and Fe/O contrast distributions
       - Nominal-to-perturbed 4x4 class-transition sensitivity matrix T[nominal_class, perturbed_class]
         among {Far >25 Mm, Near Weak <30 G, Near Mid 30-100 G, Near Strong >100 G}
         (legacy JSON keys T_true_to_mapped / P_true_given_mapped retained for schema compatibility)
       - Hypothetical 4x4 matrix-inverted class means (sensitivity test contingent on equating
         P(true | nominal) with P(nominal | perturbed) and assuming non-differential misclassification)
  4. Dedicated ballistic perturbation sensitivity sweep sigma_lon in {0, 4, 7.5, 12, 18} deg on KPVT R_ss=2.5
     (legacy JSON key ballistic_attenuation_scan retained for schema compatibility).

Saves compact derived ensemble tables and JSON summaries to data/
and intermediate per-member mapped CSVs to .tmp/PC-013338/ensemble/.
"""

import os
import sys
import json
import time
import math
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfss_engine import (
    SphericalHarmonicPFSS,
    trace_down_batch,
    compute_photospheric_connectivity_adaptive,
    query_ocb_properties,
)
from ulysses_data import build_daily_ulysses_dataset, ballistic_backmap

TMP_BASE = ".tmp/PC-013338"
ENS_DIR = os.path.join(TMP_BASE, "ensemble")
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(ENS_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

# Cross-observatory Gauss calibration factors (measured vs KPVT over all overlapping CRs 1993-2003):
#   - KPVT: native Gauss (1.0)
#   - MDI:  median std(MDI)/std(KPVT) = 1.673 -> scale by 1/1.673 to match KPVT Gauss scale
#   - WSO:  raw is microTesla -> *0.01 = raw Gauss; median std(KPVT)/std(WSO_G) = 7.009
#           (note: PFSS field-line geometry d_ocb & f_s is 100% invariant under any scale factor;
#            we also compute scale-invariant quantile contrasts P85 vs P50 for every observatory!)
OBS_CONFIG = {
    "kpvt": {"lmax": 90, "b_scale_to_kpvt": 1.0,            "cache_dir": f"{TMP_BASE}/cache/kpvt", "prefix": "kpvt"},
    "mdi":  {"lmax": 90, "b_scale_to_kpvt": 1.0 / 1.673,    "cache_dir": f"{TMP_BASE}/cache/mdi",  "prefix": "mdi"},
    "wso":  {"lmax": 29, "b_scale_to_kpvt": 0.01 * 7.009,   "cache_dir": f"{TMP_BASE}/cache/wso",  "prefix": "wso"},
}

RSS_LIST = [1.5, 2.0, 2.5, 3.0, 3.5]


def compute_contrast_stats(df, b_col="B_closed_cal", strong_thr=100.0, weak_thr=30.0, d_thr=25.0):
    """Compute strong-vs-weak contrast statistics within d_ocb <= d_thr."""
    valid = df.dropna(subset=["d_ocb", b_col, "O7_O6", "Fe_O"])
    near = valid[valid["d_ocb"] <= d_thr]
    far = valid[valid["d_ocb"] > d_thr]

    def _pair_stats(s, w):
        if len(s) < 5 or len(w) < 5:
            return {"n_strong": int(len(s)), "n_weak": int(len(w)), "valid": False}
        u1, p1 = mannwhitneyu(s["O7_O6"], w["O7_O6"])
        u2, p2 = mannwhitneyu(s["Fe_O"], w["Fe_O"])
        u3, p3 = mannwhitneyu(s["v_alpha"], w["v_alpha"])
        cd1 = float(2.0 * u1 / (len(s) * len(w)) - 1.0)
        cd2 = float(2.0 * u2 / (len(s) * len(w)) - 1.0)
        cd3 = float(2.0 * u3 / (len(s) * len(w)) - 1.0)
        m_o7_s, m_o7_w = float(s["O7_O6"].median()), float(w["O7_O6"].median())
        m_fe_s, m_fe_w = float(s["Fe_O"].median()), float(w["Fe_O"].median())
        m_va_s, m_va_w = float(s["v_alpha"].median()), float(w["v_alpha"].median())
        dlog_o7 = float(np.median(np.log10(s["O7_O6"])) - np.median(np.log10(w["O7_O6"])))
        d_feo = float(m_fe_s - m_fe_w)
        return {
            "valid": True,
            "n_strong": int(len(s)),
            "n_weak": int(len(w)),
            "O76_strong_med": m_o7_s,
            "O76_weak_med": m_o7_w,
            "O76_ratio": m_o7_s / m_o7_w,
            "O76_dlog10": dlog_o7,
            "O76_cliff_d": cd1,
            "O76_p": float(p1),
            "FeO_strong_med": m_fe_s,
            "FeO_weak_med": m_fe_w,
            "FeO_ratio": m_fe_s / m_fe_w,
            "FeO_diff": d_feo,
            "FeO_cliff_d": cd2,
            "FeO_p": float(p2),
            "Va_strong_med": m_va_s,
            "Va_weak_med": m_va_w,
            "Va_cliff_d": cd3,
            "fs_strong_med": float(s["f_s"].median()) if "f_s" in s else np.nan,
            "fs_weak_med": float(w["f_s"].median()) if "f_s" in w else np.nan,
        }

    # 1. Fixed physical Gauss thresholds (>100 G vs <30 G, matching Wilkins+2026)
    s_abs = near[near[b_col] > strong_thr]
    w_abs = near[near[b_col] < weak_thr]
    abs_stats = _pair_stats(s_abs, w_abs)

    # 2. Scale-invariant quantile thresholds (top 15% > P85 vs bottom 50% < P50 inside near-OCB)
    if len(near) >= 30:
        p85 = float(near[b_col].quantile(0.85))
        p50 = float(near[b_col].quantile(0.50))
        q_stats = _pair_stats(near[near[b_col] >= p85], near[near[b_col] <= p50])
        q_stats["p85_G"] = p85
        q_stats["p50_G"] = p50
        rho_o7, p_ro7 = spearmanr(near[b_col], near["O7_O6"])
        rho_fe, p_rfe = spearmanr(near[b_col], near["Fe_O"])
    else:
        q_stats = {"valid": False}
        rho_o7, p_ro7, rho_fe, p_rfe = np.nan, np.nan, np.nan, np.nan

    # Polarity hit rate
    pol_mask = np.isfinite(valid["br_ss"]) & np.isfinite(valid["Br_med"]) & (valid["Br_med"].abs() > 0.05)
    pol_hit = float(np.mean((valid.loc[pol_mask, "br_ss"] * valid.loc[pol_mask, "Br_med"]) > 0)) if pol_mask.any() else np.nan

    # Polarity-verified subset
    near_pol = near[(near["br_ss"] * near["Br_med"]) > 0]
    pol_abs = _pair_stats(near_pol[near_pol[b_col] > strong_thr], near_pol[near_pol[b_col] < weak_thr])

    # Slow wind only (v_alpha < 500)
    near_slow = near[near["v_alpha"] < 500.0]
    slow_abs = _pair_stats(near_slow[near_slow[b_col] > strong_thr], near_slow[near_slow[b_col] < weak_thr])

    return {
        "n_valid": int(len(valid)),
        "n_near": int(len(near)),
        "n_far": int(len(far)),
        "frac_near": float(len(near) / max(1, len(valid))),
        "polarity_hit_rate": pol_hit,
        "abs_100_vs_30": abs_stats,
        "quantile_P85_vs_P50": q_stats,
        "pol_verified_abs": pol_abs,
        "slow_only_abs": slow_abs,
        "spearman_O76": float(rho_o7),
        "spearman_O76_p": float(p_ro7),
        "spearman_FeO": float(rho_fe),
        "spearman_FeO_p": float(p_rfe),
    }


def classify_4bin(d_ocb, b_cal):
    """
    4-class partition:
      0: Far from OCB (d_ocb > 25 Mm)
      1: Near OCB, Weak closed field (d_ocb <= 25, B_closed < 30 G)
      2: Near OCB, Mid closed field  (d_ocb <= 25, 30 <= B_closed <= 100 G)
      3: Near OCB, Strong closed field (d_ocb <= 25, B_closed > 100 G)
    """
    cls = np.full(len(d_ocb), -1, dtype=np.int8)
    ok = np.isfinite(d_ocb) & np.isfinite(b_cal)
    cls[ok & (d_ocb > 25.0)] = 0
    near = ok & (d_ocb <= 25.0)
    cls[near & (b_cal < 30.0)] = 1
    cls[near & (b_cal >= 30.0) & (b_cal <= 100.0)] = 2
    cls[near & (b_cal > 100.0)] = 3
    return cls


def run_single_member(obs, r_ss, daily, solver, lats_ocb, lons_ocb,
                      n_mc=50, sigma_lon=7.5, sigma_v_frac=0.10, sigma_lat=2.5,
                      mc_seed=2026):
    """
    Run one full (obs, r_ss) member across all available CRs + N_mc ballistic MC draws.
    """
    t0 = time.time()
    cfg = OBS_CONFIG[obs]
    b_scale = cfg["b_scale_to_kpvt"]

    ss_lat, ss_lon, cr_num, dt_days, jd_ss = ballistic_backmap(daily, r_ss=r_ss)
    n = len(daily)

    # Pre-generate ballistic MC perturbations per day (reproducible across members)
    rng = np.random.default_rng(mc_seed)
    if n_mc > 0:
        mc_dlon = rng.normal(0.0, sigma_lon, size=(n_mc, n))
        mc_vsc = np.clip(rng.normal(1.0, sigma_v_frac, size=(n_mc, n)), 0.6, 1.5)
        mc_dlat = rng.normal(0.0, sigma_lat, size=(n_mc, n))
        # Compute exact perturbed (ss_lat, ss_lon) for all MC draws
        # Delta lon from velocity perturbation: dt_new - dt_nom = dt_nom * (1/vsc - 1)
        # In Carrington lon: ss_lon_new = ss_lon + (360/25.38)*dt_days*(1/vsc - 1) + mc_dlon
        rot_per_day = 360.0 / 25.38
        mc_ss_lon = np.mod(
            ss_lon[None, :] + rot_per_day * dt_days[None, :] * (1.0 / mc_vsc - 1.0) + mc_dlon,
            360.0
        )
        mc_ss_lat = np.clip(ss_lat[None, :] + mc_dlat, -89.5, 89.5)
        # Arrays storing MC d_ocb & B_closed_cal for all (n_mc, n)
        mc_docb = np.full((n_mc, n), np.nan, dtype=np.float32)
        mc_bcal = np.full((n_mc, n), np.nan, dtype=np.float32)
        mc_fs = np.full((n_mc, n), np.nan, dtype=np.float32)
    else:
        mc_docb = mc_bcal = mc_fs = None

    # Nominal output arrays
    fp_lat = np.full(n, np.nan); fp_lon = np.full(n, np.nan)
    br_ss = np.full(n, np.nan); br_open = np.full(n, np.nan); bmag_open = np.full(n, np.nan)
    fs_arr = np.full(n, np.nan); d_ocb = np.full(n, np.nan)
    b_cl_raw = np.full(n, np.nan); b_cl_mag_raw = np.full(n, np.nan)
    apex_cl = np.full(n, np.nan); b_cl_nb_raw = np.full(n, np.nan)

    unique_crs = sorted(np.unique(cr_num))
    n_cr_used = 0
    for cr in unique_crs:
        fn = os.path.join(cfg["cache_dir"], f"{cfg['prefix']}_{cr}.npy")
        if not os.path.exists(fn):
            continue
        idxs = np.where(cr_num == cr)[0]
        if len(idxs) == 0:
            continue
        n_cr_used += 1

        arr = np.load(fn).astype(np.float64)
        c_lm = solver.project_magnetogram(arr)
        cube = solver.build_field_cube(c_lm, r_ss=r_ss)

        # Build photospheric OCB connectivity map ONCE per CR
        conn, br_ph, bm_ph, ap = compute_photospheric_connectivity_adaptive(
            lats_ocb, lons_ocb, cube["Br"], cube["Btheta"], cube["Bphi"],
            r_ss, coarse_stride=4, ds=0.02, max_steps=1200
        )

        # Trace nominal + all MC points for this CR in ONE batched Numba call!
        if n_mc > 0:
            lat_all = np.concatenate([
                np.radians(ss_lat[idxs]),
                np.radians(mc_ss_lat[:, idxs].ravel())
            ])
            lon_all = np.concatenate([
                np.radians(ss_lon[idxs]),
                np.radians(mc_ss_lon[:, idxs].ravel())
            ])
        else:
            lat_all = np.radians(ss_lat[idxs])
            lon_all = np.radians(ss_lon[idxs])

        st, fl, flo, brs, brp, bmp, fs, _ = trace_down_batch(
            lat_all, lon_all, cube["Br"], cube["Btheta"], cube["Bphi"],
            r_ss, ds=0.015, max_steps=1500
        )
        docb, bcb, bcm, apc, bcn = query_ocb_properties(
            fl, flo, lats_ocb, lons_ocb, conn, br_ph, bm_ph, ap
        )

        m_nom = len(idxs)
        ok_nom = (st[:m_nom] == 1)
        fp_lat[idxs[ok_nom]] = np.degrees(fl[:m_nom][ok_nom])
        fp_lon[idxs[ok_nom]] = np.degrees(flo[:m_nom][ok_nom])
        br_ss[idxs[ok_nom]] = brs[:m_nom][ok_nom] * b_scale
        br_open[idxs[ok_nom]] = np.abs(brp[:m_nom][ok_nom]) * b_scale
        bmag_open[idxs[ok_nom]] = bmp[:m_nom][ok_nom] * b_scale
        fs_arr[idxs[ok_nom]] = fs[:m_nom][ok_nom]
        d_ocb[idxs[ok_nom]] = docb[:m_nom][ok_nom]
        b_cl_raw[idxs[ok_nom]] = bcb[:m_nom][ok_nom]
        b_cl_mag_raw[idxs[ok_nom]] = bcm[:m_nom][ok_nom]
        apex_cl[idxs[ok_nom]] = apc[:m_nom][ok_nom]
        b_cl_nb_raw[idxs[ok_nom]] = bcn[:m_nom][ok_nom]

        if n_mc > 0:
            st_mc = st[m_nom:].reshape((n_mc, m_nom)) == 1
            d_mc = docb[m_nom:].reshape((n_mc, m_nom))
            b_mc = bcb[m_nom:].reshape((n_mc, m_nom)) * b_scale
            f_mc = fs[m_nom:].reshape((n_mc, m_nom))
            d_mc = np.where(st_mc, d_mc, np.nan)
            b_mc = np.where(st_mc, b_mc, np.nan)
            f_mc = np.where(st_mc, f_mc, np.nan)
            mc_docb[:, idxs] = d_mc.astype(np.float32)
            mc_bcal[:, idxs] = b_mc.astype(np.float32)
            mc_fs[:, idxs] = f_mc.astype(np.float32)

    df = daily.copy()
    df["cr_num"] = cr_num
    df["ss_lat"] = ss_lat
    df["ss_lon"] = ss_lon
    df["fp_lat"] = fp_lat
    df["fp_lon"] = fp_lon
    df["br_ss"] = br_ss
    df["B_open_cal"] = br_open
    df["Bmag_open_cal"] = bmag_open
    df["f_s"] = fs_arr
    df["d_ocb"] = d_ocb
    df["B_closed_raw"] = b_cl_raw
    df["B_closed_cal"] = b_cl_raw * b_scale
    df["Bmag_closed_cal"] = b_cl_mag_raw * b_scale
    df["B_closed_nb15_cal"] = b_cl_nb_raw * b_scale
    df["apex_closed_Rs"] = apex_cl

    out_csv = os.path.join(ENS_DIR, f"{obs}_rss{r_ss:.1f}.csv.gz")
    df.to_csv(out_csv, index=False, compression="gzip")

    summary = compute_contrast_stats(df, b_col="B_closed_cal")
    summary["obs"] = obs
    summary["r_ss"] = r_ss
    summary["n_cr_used"] = n_cr_used
    summary["runtime_s"] = round(time.time() - t0, 2)

    # Compute Monte Carlo perturbation sensitivity statistics & 4x4 nominal-to-perturbed transition matrix
    if n_mc > 0:
        nom_cls = classify_4bin(df["d_ocb"].to_numpy(), df["B_closed_cal"].to_numpy())
        o76 = df["O7_O6"].to_numpy()
        feo = df["Fe_O"].to_numpy()
        va = df["v_alpha"].to_numpy()

        mc_o7_rat = []; mc_o7_cd = []; mc_fe_rat = []; mc_fe_cd = []
        mc_q_o7_rat = []; mc_q_fe_rat = []
        T_counts = np.zeros((4, 4), dtype=np.int64)

        for k in range(n_mc):
            dk = mc_docb[k]; bk = mc_bcal[k]
            ck = classify_4bin(dk, bk)
            ok = (nom_cls >= 0) & (ck >= 0)
            for c_nom in range(4):
                mt = ok & (nom_cls == c_nom)
                if np.any(mt):
                    for c_pert in range(4):
                        T_counts[c_nom, c_pert] += int(np.sum(ck[mt] == c_pert))

            # Strong (>100) vs Weak (<30) in draw k
            ms = (ck == 3); mw = (ck == 1)
            if np.sum(ms) >= 5 and np.sum(mw) >= 5:
                mc_o7_rat.append(float(np.median(o76[ms]) / np.median(o76[mw])))
                mc_fe_rat.append(float(np.median(feo[ms]) / np.median(feo[mw])))
                u1, _ = mannwhitneyu(o76[ms], o76[mw])
                u2, _ = mannwhitneyu(feo[ms], feo[mw])
                mc_o7_cd.append(float(2.0 * u1 / (np.sum(ms) * np.sum(mw)) - 1.0))
                mc_fe_cd.append(float(2.0 * u2 / (np.sum(ms) * np.sum(mw)) - 1.0))
            # Quantile P85 vs P50 in draw k
            mn = (ck >= 1)
            if np.sum(mn) >= 30:
                p85 = np.percentile(bk[mn], 85)
                p50 = np.percentile(bk[mn], 50)
                msq = mn & (bk >= p85); mwq = mn & (bk <= p50)
                mc_q_o7_rat.append(float(np.median(o76[msq]) / np.median(o76[mwq])))
                mc_q_fe_rat.append(float(np.median(feo[msq]) / np.median(feo[mwq])))

        # Row-normalized transition matrix T[nom, pert] and column-normalized P(nom | pert)
        # (stored under legacy keys T_true_to_mapped / P_true_given_mapped for schema compatibility)
        T_row = T_counts / np.maximum(1, T_counts.sum(axis=1, keepdims=True))
        P_nom_given_pert = T_counts / np.maximum(1, T_counts.sum(axis=0, keepdims=True))

        # Hypothetical 4x4 matrix inversion sensitivity test on observed nominal class means:
        # Applying M^{-1} to nominal class means yields true-class means ONLY under two unverified
        # assumptions: (1) P(true=i | nominal=j) == P(nominal=i | perturbed=j), and
        # (2) non-differential misclassification, E[Y | true=i, nominal=j] == E[Y | true=i].
        M = P_nom_given_pert.T
        obs_mean_logO7 = np.array([np.mean(np.log10(o76[nom_cls == c])) if np.any(nom_cls == c) else np.nan for c in range(4)])
        obs_mean_FeO = np.array([np.mean(feo[nom_cls == c]) if np.any(nom_cls == c) else np.nan for c in range(4)])
        obs_med_O7 = np.array([np.median(o76[nom_cls == c]) if np.any(nom_cls == c) else np.nan for c in range(4)])
        obs_med_FeO = np.array([np.median(feo[nom_cls == c]) if np.any(nom_cls == c) else np.nan for c in range(4)])

        hyp_inv = {}
        if np.all(np.isfinite(obs_mean_logO7)) and abs(np.linalg.det(M)) > 1e-4:
            hyp_logO7 = np.linalg.solve(M, obs_mean_logO7)
            hyp_FeO = np.linalg.solve(M, obs_mean_FeO)
            hyp_inv = {
                "cond_M": float(np.linalg.cond(M)),
                "obs_geom_mean_O76": [float(10 ** x) for x in obs_mean_logO7],
                "deconv_geom_mean_O76": [float(10 ** x) for x in hyp_logO7],
                "obs_O76_strong_over_weak_gmean": float(10 ** (obs_mean_logO7[3] - obs_mean_logO7[1])),
                "deconv_O76_strong_over_weak_gmean": float(10 ** (hyp_logO7[3] - hyp_logO7[1])),
                "obs_mean_FeO": [float(x) for x in obs_mean_FeO],
                "deconv_mean_FeO": [float(x) for x in hyp_FeO],
                "obs_FeO_strong_over_weak_mean": float(obs_mean_FeO[3] / obs_mean_FeO[1]),
                "deconv_FeO_strong_over_weak_mean": float(hyp_FeO[3] / hyp_FeO[1]),
            }

        summary["mc"] = {
            "n_mc": n_mc,
            "sigma_lon_deg": sigma_lon,
            "sigma_v_frac": sigma_v_frac,
            "sigma_lat_deg": sigma_lat,
            "O76_ratio_med": float(np.median(mc_o7_rat)) if mc_o7_rat else np.nan,
            "O76_ratio_iqr": [float(np.percentile(mc_o7_rat, 25)), float(np.percentile(mc_o7_rat, 75))] if mc_o7_rat else [np.nan, np.nan],
            "O76_ratio_95ci": [float(np.percentile(mc_o7_rat, 2.5)), float(np.percentile(mc_o7_rat, 97.5))] if mc_o7_rat else [np.nan, np.nan],
            "O76_cliff_d_med": float(np.median(mc_o7_cd)) if mc_o7_cd else np.nan,
            "FeO_ratio_med": float(np.median(mc_fe_rat)) if mc_fe_rat else np.nan,
            "FeO_ratio_iqr": [float(np.percentile(mc_fe_rat, 25)), float(np.percentile(mc_fe_rat, 75))] if mc_fe_rat else [np.nan, np.nan],
            "FeO_ratio_95ci": [float(np.percentile(mc_fe_rat, 2.5)), float(np.percentile(mc_fe_rat, 97.5))] if mc_fe_rat else [np.nan, np.nan],
            "FeO_cliff_d_med": float(np.median(mc_fe_cd)) if mc_fe_cd else np.nan,
            "qP85_P50_O76_ratio_med": float(np.median(mc_q_o7_rat)) if mc_q_o7_rat else np.nan,
            "qP85_P50_FeO_ratio_med": float(np.median(mc_q_fe_rat)) if mc_q_fe_rat else np.nan,
            "T_true_to_mapped": T_row.round(4).tolist(),
            "P_true_given_mapped": P_nom_given_pert.round(4).tolist(),
            "deconvolution": hyp_inv,
        }

        # Also store per-day MC stability metrics (fraction of MC draws in near-OCB & strong/weak)
        mc_df = pd.DataFrame({
            "date": df["date"],
            "p_near": np.nanmean(mc_docb <= 25.0, axis=0),
            "p_strong": np.nanmean((mc_docb <= 25.0) & (mc_bcal > 100.0), axis=0),
            "p_weak": np.nanmean((mc_docb <= 25.0) & (mc_bcal < 30.0), axis=0),
            "mc_docb_med": np.nanmedian(mc_docb, axis=0),
            "mc_bcal_med": np.nanmedian(mc_bcal, axis=0),
            "mc_bcal_std": np.nanstd(mc_bcal, axis=0),
            "mc_fs_med": np.nanmedian(mc_fs, axis=0),
        })
        mc_df.to_csv(os.path.join(ENS_DIR, f"{obs}_rss{r_ss:.1f}_mc.csv.gz"), index=False, compression="gzip")

    print(
        f"[{obs.upper():4s} R_ss={r_ss:.1f}] N={summary['n_valid']:4d} (near={summary['n_near']:4d}), "
        f"pol={summary['polarity_hit_rate']*100:.1f}%, "
        f"O76={summary['abs_100_vs_30'].get('O76_ratio', np.nan):.2f}x (d={summary['abs_100_vs_30'].get('O76_cliff_d', np.nan):+.3f}), "
        f"FeO={summary['abs_100_vs_30'].get('FeO_ratio', np.nan):.2f}x (d={summary['abs_100_vs_30'].get('FeO_cliff_d', np.nan):+.3f}), "
        f"MC O76={summary.get('mc', {}).get('O76_ratio_med', np.nan):.2f}x, "
        f"t={summary['runtime_s']:.1f}s",
        flush=True,
    )
    return summary, df


def build_polarity_optimal_rss(obs, dfs_by_rss):
    """
    Construct the per-CR polarity-optimal R_ss*(CR) hybrid member:
    For each Carrington rotation (using a 3-CR centered window to reduce noise), select the
    R_ss in {1.5, 2.0, 2.5, 3.0, 3.5} maximizing Ulysses in-situ Br polarity match.
    """
    base_df = dfs_by_rss[2.5]
    crs = sorted(base_df["cr_num"].dropna().unique().astype(int))
    best_rss_per_cr = {}
    for cr in crs:
        best_r = 2.5
        best_hit = -1.0
        for r in RSS_LIST:
            d = dfs_by_rss[r]
            w = d[(d["cr_num"] >= cr - 1) & (d["cr_num"] <= cr + 1)]
            m = np.isfinite(w["br_ss"]) & np.isfinite(w["Br_med"]) & (w["Br_med"].abs() > 0.05)
            if m.sum() >= 5:
                hit = float(np.mean((w.loc[m, "br_ss"] * w.loc[m, "Br_med"]) > 0))
            else:
                hit = -1.0
            # Tie-break toward 2.5 R_sun
            if hit > best_hit + 1e-9 or (abs(hit - best_hit) <= 1e-9 and abs(r - 2.5) < abs(best_r - 2.5)):
                best_hit = hit
                best_r = r
        best_rss_per_cr[cr] = best_r

    rows = []
    for cr in crs:
        r_opt = best_rss_per_cr[cr]
        sub = dfs_by_rss[r_opt]
        sub_cr = sub[sub["cr_num"] == cr].copy()
        sub_cr["r_ss_opt"] = r_opt
        rows.append(sub_cr)
    opt_df = pd.concat(rows, ignore_index=True).sort_values("date").reset_index(drop=True)
    opt_df.to_csv(os.path.join(ENS_DIR, f"{obs}_rss_opt.csv.gz"), index=False, compression="gzip")

    summary = compute_contrast_stats(opt_df, b_col="B_closed_cal")
    summary["obs"] = obs
    summary["r_ss"] = "polarity_optimal"
    summary["rss_distribution"] = {str(r): int(sum(v == r for v in best_rss_per_cr.values())) for r in RSS_LIST}
    print(
        f"[{obs.upper():4s} R_ss=OPT] N={summary['n_valid']:4d} (near={summary['n_near']:4d}), "
        f"pol={summary['polarity_hit_rate']*100:.1f}%, "
        f"O76={summary['abs_100_vs_30'].get('O76_ratio', np.nan):.2f}x (d={summary['abs_100_vs_30'].get('O76_cliff_d', np.nan):+.3f}), "
        f"FeO={summary['abs_100_vs_30'].get('FeO_ratio', np.nan):.2f}x (d={summary['abs_100_vs_30'].get('FeO_cliff_d', np.nan):+.3f}), "
        f"R_ss dist={summary['rss_distribution']}",
        flush=True,
    )
    return summary, opt_df


def run_ballistic_attenuation_scan(daily, solver_kpvt, lats_ocb, lons_ocb):
    """
    Forward ballistic-perturbation sensitivity scan sigma_lon in {0, 4, 7.5, 12, 18} deg
    (with proportional velocity perturbation sigma_v/v in {0, 0.05, 0.10, 0.15, 0.22})
    around nominal KPVT R_ss = 2.5 footpoints (legacy function/key name retained for compatibility).
    """
    print("\n=== Ballistic Perturbation Sensitivity Scan (KPVT R_ss=2.5) ===", flush=True)
    levels = [
        (0.0,  0.00, 0.0, 1),
        (4.0,  0.05, 1.5, 50),
        (7.5,  0.10, 2.5, 50),
        (12.0, 0.15, 4.0, 50),
        (18.0, 0.22, 6.0, 50),
    ]
    ss_lat, ss_lon, cr_num, dt_days, _ = ballistic_backmap(daily, r_ss=2.5)
    n = len(daily)
    unique_crs = sorted(np.unique(cr_num))

    # Pre-generate all perturbation arrays for all 5 levels, then trace ALL in ONE single pass over CRs!
    rng = np.random.default_rng(777)
    rot_per_day = 360.0 / 25.38
    pert_data = []
    for slon, sv, slat, nmc in levels:
        if nmc == 1 and slon == 0.0:
            plon = ss_lon[None, :]
            plat = ss_lat[None, :]
        else:
            dl = rng.normal(0.0, slon, size=(nmc, n))
            vs = np.clip(rng.normal(1.0, sv, size=(nmc, n)), 0.5, 1.8)
            dla = rng.normal(0.0, slat, size=(nmc, n))
            plon = np.mod(ss_lon[None, :] + rot_per_day * dt_days[None, :] * (1.0 / vs - 1.0) + dl, 360.0)
            plat = np.clip(ss_lat[None, :] + dla, -89.5, 89.5)
        pert_data.append({
            "slon": slon, "sv": sv, "slat": slat, "nmc": nmc,
            "plat": plat, "plon": plon,
            "docb": np.full((nmc, n), np.nan, dtype=np.float32),
            "bcal": np.full((nmc, n), np.nan, dtype=np.float32),
        })

    for cr in unique_crs:
        idxs = np.where(cr_num == cr)[0]
        arr = np.load(f"{TMP_BASE}/cache/kpvt/kpvt_{cr}.npy").astype(np.float64)
        c_lm = solver_kpvt.project_magnetogram(arr)
        cube = solver_kpvt.build_field_cube(c_lm, r_ss=2.5)
        conn, br_ph, bm_ph, ap = compute_photospheric_connectivity_adaptive(
            lats_ocb, lons_ocb, cube["Br"], cube["Btheta"], cube["Bphi"],
            2.5, coarse_stride=4, ds=0.02, max_steps=1200
        )
        # Concatenate all levels for this CR
        lats_cat = np.concatenate([np.radians(p["plat"][:, idxs].ravel()) for p in pert_data])
        lons_cat = np.concatenate([np.radians(p["plon"][:, idxs].ravel()) for p in pert_data])
        st, fl, flo, _, _, _, _, _ = trace_down_batch(
            lats_cat, lons_cat, cube["Br"], cube["Btheta"], cube["Bphi"],
            2.5, ds=0.015, max_steps=1500
        )
        docb, bcb, _, _, _ = query_ocb_properties(fl, flo, lats_ocb, lons_ocb, conn, br_ph, bm_ph, ap)
        off = 0
        m_cr = len(idxs)
        for p in pert_data:
            cnt = p["nmc"] * m_cr
            stk = (st[off:off + cnt] == 1).reshape((p["nmc"], m_cr))
            dk = np.where(stk, docb[off:off + cnt].reshape((p["nmc"], m_cr)), np.nan)
            bk = np.where(stk, bcb[off:off + cnt].reshape((p["nmc"], m_cr)), np.nan)
            p["docb"][:, idxs] = dk.astype(np.float32)
            p["bcal"][:, idxs] = bk.astype(np.float32)
            off += cnt

    o76 = daily["O7_O6"].to_numpy()
    feo = daily["Fe_O"].to_numpy()
    scan_results = []
    for p in pert_data:
        o7_rats, fe_rats, o7_cds, fe_cds = [], [], [], []
        n_s_list, n_w_list = [], []
        for k in range(p["nmc"]):
            ck = classify_4bin(p["docb"][k], p["bcal"][k])
            ms = (ck == 3); mw = (ck == 1)
            if np.sum(ms) >= 5 and np.sum(mw) >= 5:
                o7_rats.append(float(np.median(o76[ms]) / np.median(o76[mw])))
                fe_rats.append(float(np.median(feo[ms]) / np.median(feo[mw])))
                u1, _ = mannwhitneyu(o76[ms], o76[mw])
                u2, _ = mannwhitneyu(feo[ms], feo[mw])
                o7_cds.append(float(2.0 * u1 / (np.sum(ms) * np.sum(mw)) - 1.0))
                fe_cds.append(float(2.0 * u2 / (np.sum(ms) * np.sum(mw)) - 1.0))
                n_s_list.append(int(np.sum(ms))); n_w_list.append(int(np.sum(mw)))
        rec = {
            "sigma_lon_deg": p["slon"],
            "sigma_v_frac": p["sv"],
            "sigma_lat_deg": p["slat"],
            "n_mc": p["nmc"],
            "n_strong_med": float(np.median(n_s_list)),
            "n_weak_med": float(np.median(n_w_list)),
            "O76_ratio_med": float(np.median(o7_rats)),
            "O76_ratio_std": float(np.std(o7_rats)),
            "O76_cliff_d_med": float(np.median(o7_cds)),
            "FeO_ratio_med": float(np.median(fe_rats)),
            "FeO_ratio_std": float(np.std(fe_rats)),
            "FeO_cliff_d_med": float(np.median(fe_cds)),
        }
        scan_results.append(rec)
        print(
            f"  sigma_lon={p['slon']:4.1f} deg, dv/v={p['sv']*100:4.0f}%: "
            f"O76={rec['O76_ratio_med']:.3f}x (d={rec['O76_cliff_d_med']:+.3f}), "
            f"FeO={rec['FeO_ratio_med']:.3f}x (d={rec['FeO_cliff_d_med']:+.3f})",
            flush=True,
        )
    return scan_results


def main():
    t_start = time.time()
    daily = build_daily_ulysses_dataset()
    print(f"Loaded daily Ulysses dataset: N={len(daily)} days", flush=True)

    # Photospheric OCB grid: 360x720 uniform in (lat, lon) matching Wilkins+2026
    lats_ocb = np.radians(np.linspace(-89.75, 89.75, 360))
    lons_ocb = np.radians(np.linspace(0.25, 359.75, 720))

    solver_90 = SphericalHarmonicPFSS(lmax=90, nr=55, nmu_grid=181, nphi_grid=360)
    solver_29 = SphericalHarmonicPFSS(lmax=29, nr=55, nmu_grid=121, nphi_grid=240)

    all_summaries = []
    for obs in ["kpvt", "mdi", "wso"]:
        solver = solver_29 if obs == "wso" else solver_90
        dfs_by_rss = {}
        for r_ss in RSS_LIST:
            summ, df = run_single_member(obs, r_ss, daily, solver, lats_ocb, lons_ocb, n_mc=50)
            all_summaries.append(summ)
            dfs_by_rss[r_ss] = df
        # Build polarity-optimal R_ss*(CR) hybrid for each observatory
        opt_summ, _ = build_polarity_optimal_rss(obs, dfs_by_rss)
        all_summaries.append(opt_summ)

    # Forward ballistic-perturbation sensitivity scan on KPVT R_ss = 2.5
    att_scan = run_ballistic_attenuation_scan(daily, solver_90, lats_ocb, lons_ocb)

    out_payload = {
        "n_days_total": int(len(daily)),
        "obs_config": {k: {"lmax": v["lmax"], "b_scale_to_kpvt": v["b_scale_to_kpvt"]} for k, v in OBS_CONFIG.items()},
        "ensemble_members": all_summaries,
        "ballistic_attenuation_scan": att_scan,
        "total_runtime_s": round(time.time() - t_start, 2),
    }
    with open(os.path.join(OUT_DIR, "ensemble_summary.json"), "w") as f:
        json.dump(out_payload, f, indent=2)
    print(f"\nDONE! Total ensemble runtime: {time.time() - t_start:.1f} s", flush=True)


if __name__ == "__main__":
    main()
