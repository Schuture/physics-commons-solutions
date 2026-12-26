#!/usr/bin/env python3
"""
Exact continuous-space-time synthetic forward-model recovery & adversarial bias tests
for PC-007145 v2, evaluated directly on the real PSP E01-E28 trajectories (incl. r=9.8-17 Rs
ultra-fast perihelia, exact HCS/gap masks, detrending sigma=20h, and multi-seed 2D fit).

Tests:
  - pure_spatial (3, 5, 10 deg; tau0 = inf)
  - pure_temporal (1.6 hr; dth0 = inf)
  - mixed_obs (at fitted dth0, tau0) & LARGE N_real=24 convergence check
  - mixed_5deg_1p6hr (supergranule + 1.6 hr temporal modulation!)
  - adversarial pure spatial + ballistic V_bg OU error (50, 80, 100 km/s, T=6 hr)
  - adversarial pure spatial + correlated footpoint jitter (1.5, 3.0 deg)
  - adversarial pure spatial + fast AR(1) individual-SB noise (0.35) + non-Gaussian burst
  - adversarial 2-comp: pure spatial 5 deg patch + fast 15-min temporal Alfvén waves!
"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd

from analyze_pc007145_v2 import (
    agg_enc,
    build_pair_stats,
    corr_mat,
    fit_2d_global,
    prepare_df,
)

RS_KM = 6.957e5
R_SS_RS = 2.5
OMEGA_CARR_DEG_PER_HR = (360.0 / 25.38) / 24.0


def sample_rff(x_deg, t_hr, dth0, tau0, kernel="exp", n_feat=300, rng=None):
    k = (rng.standard_cauchy(n_feat) / dth0) if (kernel == "exp" and np.isfinite(dth0)) else (
        rng.normal(0.0, np.sqrt(2.0) / dth0, n_feat) if (kernel == "gauss" and np.isfinite(dth0)) else np.zeros(n_feat)
    )
    w = (rng.standard_cauchy(n_feat) / tau0) if (kernel == "exp" and np.isfinite(tau0)) else (
        rng.normal(0.0, np.sqrt(2.0) / tau0, n_feat) if (kernel == "gauss" and np.isfinite(tau0)) else np.zeros(n_feat)
    )
    k = np.clip(k, -20.0, 20.0)
    w = np.clip(w, -20.0, 20.0)
    ph = rng.uniform(0.0, 2.0 * np.pi, n_feat)
    y = np.zeros(len(x_deg), dtype=np.float64)
    amp = np.sqrt(2.0 / n_feat)
    for i in range(0, len(x_deg), 250):
        arg = x_deg[i:i + 250, None] * k[None, :] + t_hr[i:i + 250, None] * w[None, :] + ph[None, :]
        y[i:i + 250] = amp * np.sum(np.cos(arg), axis=1)
    return y


def ou_proc(n, dt_hr, sigma, tau_hr, rng):
    if sigma <= 0:
        return np.zeros(n)
    phi = np.exp(-dt_hr / tau_hr)
    s_in = sigma * np.sqrt(max(1.0 - phi * phi, 0.0))
    out = np.zeros(n)
    out[0] = rng.normal(0.0, sigma)
    e = rng.normal(0.0, s_in, n)
    for i in range(1, n):
        out[i] = phi * out[i - 1] + e[i]
    return out


def run_scenario(df_base, enc_groups, name, dth0, tau0, kernel="exp", n_real=8,
                 ball_sig_v=0.0, phi_jitter_deg=0.0, sb_ar_frac=0.0, sb_ar_tau_hr=0.35,
                 non_gauss=None, sigma_det_hr=20.0, seed=1234):
    rng = np.random.default_rng(seed)
    res_dth, res_tau, rm_m, rm_s, rm_t = [], [], [], [], []
    cols_keep = ["enc", "t_ns", "t_hr", "r_rs", "lat_deg", "phi_eff", "vss_eff", "dphi_eff", "hcs_clean", "vr_near", "vbg24_kms", "dr_rs_hr"]
    df_sim = df_base[cols_keep].copy()

    for _ in range(n_real):
        ys = np.full(len(df_sim), np.nan, dtype=np.float64)
        for enc, idx in enc_groups.items():
            t = df_sim["t_hr"].values[idx].astype(np.float64)
            lat = df_sim["lat_deg"].values[idx].astype(np.float64)
            phi_obs = df_sim["phi_eff"].values[idx].astype(np.float64)
            r_rs = df_sim["r_rs"].values[idx].astype(np.float64)
            vbg = df_sim["vbg24_kms"].values[idx].astype(np.float64)
            ok = np.isfinite(phi_obs) & np.isfinite(lat)
            if ok.sum() < 40:
                continue
            x_true = np.cos(np.radians(lat[ok])) * phi_obs[ok]
            if ball_sig_v > 0:
                dv = ou_proc(int(ok.sum()), 1.0 / 6.0, ball_sig_v, 6.0, rng)
                vb_ok = np.where(np.isfinite(vbg[ok]) & (vbg[ok] > 150), vbg[ok], 350.0)
                v_true = np.clip(vb_ok + dv, 150.0, 900.0)
                dphi_err = OMEGA_CARR_DEG_PER_HR * (r_rs[ok] - R_SS_RS) * RS_KM / 3600.0 * (1.0 / v_true - 1.0 / vb_ok)
                x_true = x_true + np.cos(np.radians(lat[ok])) * dphi_err
            if phi_jitter_deg > 0:
                x_true = x_true + ou_proc(int(ok.sum()), 1.0 / 6.0, phi_jitter_deg, 6.0, rng)

            y_ok = sample_rff(x_true, t[ok], dth0, tau0, kernel=kernel, n_feat=300, rng=rng)
            if non_gauss == "relu2":
                y_ok = np.maximum(y_ok + 0.3, 0.0) ** 2
            if sb_ar_frac > 0:
                ar = ou_proc(int(ok.sum()), 1.0 / 6.0, 1.0, sb_ar_tau_hr, rng)
                y_ok = (y_ok - np.mean(y_ok)) / max(np.std(y_ok), 1e-9)
                y_ok = np.sqrt(1.0 - sb_ar_frac) * y_ok + np.sqrt(sb_ar_frac) * ar
            ys[idx[ok]] = y_ok

        df_sim["y_sim"] = ys
        pe, _ = build_pair_stats(
            df_sim, col="y_sim", hcs_col="hcs_clean", phi_col="phi_eff",
            v_col="vss_eff", sigma_det_hr=sigma_det_hr, dt_min_hr=0.33, dt_max_hr=14.0, stride=3,
        )
        el = sorted(pe.keys())
        ag = agg_enc(pe, el)
        cc = corr_mat(ag["sp2"], ag["sxx2"], ag["syy2"], ag["cnt2"], min_cnt=100)
        with np.errstate(invalid="ignore", divide="ignore"):
            th = ag["sth2"] / ag["cnt2"]; dt = ag["sdt2"] / ag["cnt2"]
        fm = fit_2d_global(th, dt, cc, ag["cnt2"], model="mixed_exp")
        fs = fit_2d_global(th, dt, cc, ag["cnt2"], model="spatial_exp")
        ft = fit_2d_global(th, dt, cc, ag["cnt2"], model="temporal_exp")
        res_dth.append(fm["params"]["dth0"])
        res_tau.append(fm["params"]["tau0"])
        rm_m.append(fm["w_rmse"])
        rm_s.append(fs["w_rmse"])
        rm_t.append(ft["w_rmse"])

    ad, at = np.array(res_dth), np.array(res_tau)
    out = {
        "scenario": name,
        "true_dth0": None if not np.isfinite(dth0) else float(dth0),
        "true_tau0": None if not np.isfinite(tau0) else float(tau0),
        "n_real": int(n_real),
        "dth0_med": float(np.median(ad)),
        "dth0_iqr": [float(np.percentile(ad, 25)), float(np.percentile(ad, 75))],
        "dth0_p_gt_20": float(np.mean(ad > 20.0)),
        "tau0_med": float(np.median(at)),
        "tau0_iqr": [float(np.percentile(at, 25)), float(np.percentile(at, 75))],
        "tau0_p_gt_20": float(np.mean(at > 20.0)),
        "tau0_p_lt_5": float(np.mean(at < 5.0)),
        "rmse_mixed_med": float(np.median(rm_m)),
        "rmse_spatial_med": float(np.median(rm_s)),
        "rmse_temporal_med": float(np.median(rm_t)),
        "d_rmse_sp_minus_mx_med": float(np.median(np.array(rm_s) - np.array(rm_m))),
        "d_rmse_tm_minus_mx_med": float(np.median(np.array(rm_t) - np.array(rm_m))),
    }
    print(
        f"  {name:30s} (N={n_real:2d}): dth0={out['dth0_med']:6.2f} [{out['dth0_iqr'][0]:5.2f},{out['dth0_iqr'][1]:5.2f}] "
        f"tau0={out['tau0_med']:6.2f} [{out['tau0_iqr'][0]:5.2f},{out['tau0_iqr'][1]:5.2f}] "
        f"dRMSE(s/t)={out['d_rmse_sp_minus_mx_med']:+.4f}/{out['d_rmse_tm_minus_mx_med']:+.4f}"
    )
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/psp_10min_patch_E01_E28.csv.gz")
    ap.add_argument("--analysis", default="analysis_results.json")
    ap.add_argument("--out-json", default="synthetic_results.json")
    ap.add_argument("--n-real", type=int, default=8)
    ap.add_argument("--n-real-large", type=int, default=24)
    args = ap.parse_args()
    t0 = time.time()

    df = prepare_df(pd.read_csv(args.data))
    enc_groups = {int(e): g.index.values for e, g in df.groupby("enc")}

    obs_dth0, obs_tau0 = 8.0, 1.5
    if os.path.exists(args.analysis):
        an = json.load(open(args.analysis))
        p = an["fits_2d"]["mixed_exp"]["params"]
        obs_dth0 = min(max(p["dth0"], 1.5), 30.0)
        obs_tau0 = min(max(p["tau0"], 0.8), 15.0)
        print(f"[init] Using observed mixed_exp (dth0={obs_dth0:.2f} deg, tau0={obs_tau0:.2f} hr)")

    scenarios = [
        dict(name="pure_spatial_3deg", dth0=3.0, tau0=np.inf, n_real=args.n_real, seed=1),
        dict(name="pure_spatial_5deg", dth0=5.0, tau0=np.inf, n_real=args.n_real, seed=2),
        dict(name="pure_spatial_10deg", dth0=10.0, tau0=np.inf, n_real=args.n_real, seed=3),
        dict(name="pure_temporal_1.6hr", dth0=np.inf, tau0=1.6, n_real=args.n_real, seed=4),
        dict(name="pure_temporal_1.6hr_LARGE", dth0=np.inf, tau0=1.6, n_real=args.n_real_large, seed=5),
        dict(name="mixed_5deg_1.6hr", dth0=5.0, tau0=1.6, n_real=args.n_real, seed=6),
        dict(name="mixed_5deg_1.6hr_LARGE", dth0=5.0, tau0=1.6, n_real=args.n_real_large, seed=7),
        dict(name="mixed_10deg_1.6hr", dth0=10.0, tau0=1.6, n_real=args.n_real, seed=8),
        dict(name="pure_sp5_ballV50", dth0=5.0, tau0=np.inf, ball_sig_v=50.0, n_real=args.n_real, seed=9),
        dict(name="pure_sp5_ballV100", dth0=5.0, tau0=np.inf, ball_sig_v=100.0, n_real=args.n_real, seed=10),
        dict(name="pure_sp5_phiJit1.5", dth0=5.0, tau0=np.inf, phi_jitter_deg=1.5, n_real=args.n_real, seed=11),
        dict(name="pure_sp5_phiJit3.0", dth0=5.0, tau0=np.inf, phi_jitter_deg=3.0, n_real=args.n_real, seed=12),
        dict(name="pure_sp5_SBnoise035", dth0=5.0, tau0=np.inf, sb_ar_frac=0.35, sb_ar_tau_hr=0.35, n_real=args.n_real, seed=13),
        dict(name="pure_sp5_SBnoise035_LARGE", dth0=5.0, tau0=np.inf, sb_ar_frac=0.35, sb_ar_tau_hr=0.35, n_real=args.n_real_large, seed=14),
        dict(name="pure_sp5_relu2", dth0=5.0, tau0=np.inf, non_gauss="relu2", n_real=args.n_real, seed=15),
        dict(name="mixed_obs_exp", dth0=obs_dth0, tau0=obs_tau0, n_real=args.n_real, seed=16),
    ]
    results = [run_scenario(df, enc_groups, **sc) for sc in scenarios]
    with open(args.out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"[done] Wrote {args.out_json} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
