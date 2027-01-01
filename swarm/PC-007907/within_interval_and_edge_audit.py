#!/usr/bin/env python3
"""
Supplementary Physics & Control Audit for PC-007907:
  1. Within-interval k-NN (k=5, 10% caliper) and dimensionless |db|/V_A0 = |dB|/B_0
     amplitude-matched controls (eliminating cross-interval Simpson's paradox across
     r, B_0, V_A0, beta_p, sigma_c, sigma_r) for both BD vs QQ and SS vs QQ (for
     both eps_noncol and total eps_cyl), plus individual lag-by-lag 40-bin |db|
     matching across all 21 inertial lags and velocity |dv| / joint (|db|, |dv|)
     envelope-scaled controls, with 1,000-resample interval bootstrap 95% CIs and
     paired Wilcoxon signed-rank tests.
  2. Leading-edge (BD_lead: z1 <= zc < z2) vs trailing-edge (BD_trail: z1 > zc >= z2)
     switchback decomposition (plus quiet-wind QQ_inc vs QQ_dec baseline) of
     eps_cyl, eps_res, eps_noncol, and perpendicular magnetic skewness S_{b,perp},
     directly testing Theorem 2A's opposite-sign edge cancellation prediction with
     1,000-resample 95% CIs and per-interval medians/sign fractions.
  3. Per-class compressible Andres-Sahraoui (2017) fluxes (eps_F1, eps_F2, eps_F1+F2)
     with 1,000-resample 95% CIs across QQ, QQ_inc, QQ_dec, BD, BD_lead, BD_trail, SS, ALL.
  4. Multi-lag ([9-90s], [18-270s], [18-600s]) and multi-window (1h, 2h, 6h, 12h)
     PSP E1 correlation sweep against Hernandez et al. (2021).
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from psp_solo_analysis import load_psp_spc_day, load_solo_day, MU0, MP
from wind_analysis import load_wind_day, classify_interval


def extract_full_interval(B, V, n, cs, Vrel_vec, z_arr, sigma_out, dt_sec, lags_sec):
    """Extract per-lag arrays including incompressible Y_tot/Y_res/Y_noncol, compressible F1/F2, S_{b,perp}, and |db|/V_A0."""
    n0 = float(np.mean(n))
    B0_mag = float(np.mean(np.linalg.norm(B, axis=1)))
    conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
    b = B * conv
    VA0 = max(B0_mag * conv, 1e-12)
    vA_loc = B * 1e-9 / np.sqrt(MU0 * MP * n[:, None] * 1e6) / 1e3
    rho_rel = n / n0
    e_int = (cs**2) * np.log(np.maximum(rho_rel, 1e-6))
    rhoV = rho_rel[:, None] * V
    rhovA = rho_rel[:, None] * vA_loc
    Vrel_mag = float(np.linalg.norm(Vrel_vec))

    per_lag = {}
    for tau in lags_sec:
        step = int(round(tau / dt_sec))
        if step <= 0 or step >= len(B) // 2:
            continue
        ell_vec = -Vrel_vec * tau
        ell_mag = Vrel_mag * tau
        dV = V[step:] - V[:-step]
        db = b[step:] - b[:-step]
        B_mid = 0.5 * (B[step:] + B[:-step])
        B_mid_mag = np.linalg.norm(B_mid, axis=1)
        vb = B_mid_mag > 1e-6
        if vb.mean() < 0.5:
            continue
        e_B = np.zeros_like(B_mid)
        e_B[vb] = B_mid[vb] / B_mid_mag[vb, None]

        l_par = e_B @ ell_vec
        lp_vec = ell_vec[None, :] - l_par[:, None] * e_B
        lp_mag = np.linalg.norm(lp_vec, axis=1)
        vlp = vb & (lp_mag > 1e-3 * ell_mag)
        if not np.any(vlp):
            continue

        e_lp = lp_vec[vlp] / lp_mag[vlp, None]
        e_Bv = e_B[vlp]
        dVv = dV[vlp]
        dbv = db[vlp]
        lpv = lp_mag[vlp]

        db2 = np.sum(dbv**2, axis=1)
        dv2 = np.sum(dVv**2, axis=1)
        dvdb = np.sum(dVv * dbv, axis=1)
        c_col = dvdb / (db2 + 1e-30)
        Y_res = (c_col * (dv2 - db2))[:, None] * dbv
        dv_orth = dVv - c_col[:, None] * dbv
        Y_noncol = (dv2 + db2)[:, None] * dv_orth
        Y_tot = Y_res + Y_noncol

        # Compressible AS17 F1, F2 (normalized by rho0)
        dvA = (vA_loc[step:] - vA_loc[:-step])[vlp]
        drhoV = (rhoV[step:] - rhoV[:-step])[vlp]
        drhovA = (rhovA[step:] - rhovA[:-step])[vlp]
        F1_v = (
            (np.sum(drhoV * dVv, axis=1) + np.sum(drhovA * dvA, axis=1))[:, None] * dVv
            - (np.sum(drhoV * dvA, axis=1) + np.sum(dVv * drhovA, axis=1))[:, None] * dvA
        )
        F2_v = (2.0 * (e_int[step:] - e_int[:-step])[vlp] * (rho_rel[step:] - rho_rel[:-step])[vlp])[:, None] * dVv

        def proj_ce(vec):
            vp = vec - np.sum(vec * e_Bv, axis=1)[:, None] * e_Bv
            return np.sum(vp * e_lp, axis=1)

        db_p = dbv - np.sum(dbv * e_Bv, axis=1)[:, None] * e_Bv
        sk_p = (-sigma_out) * np.sum(db_p * e_lp, axis=1) * db2

        db_mag = np.sqrt(db2)
        dv_mag = np.sqrt(dv2)
        per_lag[int(tau)] = dict(
            Yt=proj_ce(Y_tot),
            Yr=proj_ce(Y_res),
            Yn=proj_ce(Y_noncol),
            F1=proj_ce(F1_v),
            F2=proj_ce(F2_v),
            skp=sk_p,
            lp=lpv,
            db=db_mag,
            dv=dv_mag,
            db_norm=db_mag / VA0,
            z1=z_arr[:-step][vlp],
            z2=z_arr[step:][vlp],
        )
    return per_lag


def load_all_three_missions():
    missions = {}

    # 1. PSP E1
    lags_e1 = [18, 30, 51, 90, 150, 270, 450, 600]
    e1_list = []
    for d_str in [f"201811{d:02d}" for d in range(1, 11)]:
        df = load_psp_spc_day(d_str, dt_sec=3)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if float(sub[cols].notna().all(axis=1).mean()) < 0.75: continue
            d = sub.interpolate(limit=4).dropna(subset=cols)
            if len(d) < 0.75 * len(sub) or len(d) < 300: continue
            B = d[["BR", "BT", "BN"]].values
            V = d[["VR", "VT", "VN"]].values
            Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n = d["n"].values
            cs = float(d["cs"].median()) if d["cs"].notna().any() else 40.0
            B_med = np.median(B, axis=0)
            B_bg = B_med / (np.linalg.norm(B_med) + 1e-12)
            sigma_out = -1.0 if B_bg[0] > 0 else +1.0
            z_arr = 0.5 * (1.0 - np.clip((B @ B_bg) / (np.linalg.norm(B, axis=1) + 1e-12), -1.0, 1.0))
            pl = extract_full_interval(B, V, n, cs, np.mean(V - Vsc, axis=0), z_arr, sigma_out, 3, lags_e1)
            if pl: e1_list.append((f"E1_{d_str}_{h0:02d}h", pl))
    missions["PSP_E1"] = (lags_e1, e1_list)

    # 2. Solar Orbiter
    lags_so = [40, 80, 140, 240, 420, 720, 1200]
    so_dates = [f"202202{d:02d}" for d in [27, 28]] + [f"202203{d:02d}" for d in [1, 2, 3, 4]] + [f"202203{d:02d}" for d in range(23, 30)]
    so_list = []
    for d_str in so_dates:
        df = load_solo_day(d_str, dt_sec=4)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if float(sub[cols].notna().all(axis=1).mean()) < 0.75: continue
            d = sub.interpolate(limit=4).dropna(subset=cols)
            if len(d) < 0.75 * len(sub) or len(d) < 300: continue
            B = d[["BR", "BT", "BN"]].values
            V = d[["VR", "VT", "VN"]].values
            Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n = d["n"].values
            cs = float(d["cs"].median()) if d["cs"].notna().any() else 40.0
            B_med = np.median(B, axis=0)
            B_bg = B_med / (np.linalg.norm(B_med) + 1e-12)
            sigma_out = -1.0 if B_bg[0] > 0 else +1.0
            z_arr = 0.5 * (1.0 - np.clip((B @ B_bg) / (np.linalg.norm(B, axis=1) + 1e-12), -1.0, 1.0))
            pl = extract_full_interval(B, V, n, cs, np.mean(V - Vsc, axis=0), z_arr, sigma_out, 4, lags_so)
            if pl: so_list.append((f"SOLO_{d_str}_{h0:02d}h", pl))
    missions["SOLO"] = (lags_so, so_list)

    # 3. Wind 1 au
    lags_wi = [300, 480, 600, 900, 1200, 1800]
    df_w = pd.read_csv(os.path.join(SCRIPT_DIR, "wind_intervals_summary.csv"))
    w_cache, wi_list = {}, []
    for _, row in df_w.iterrows():
        d_str = str(int(row["date"]))
        h0 = int(row["h0"])
        if d_str not in w_cache:
            w_cache[d_str] = load_wind_day(d_str, dt_sec=10)
        dfd = w_cache[d_str]
        if dfd is None: continue
        t0 = dfd.index[0].floor("D") + pd.Timedelta(hours=h0)
        sub = dfd.loc[(dfd.index >= t0) & (dfd.index < t0 + pd.Timedelta(hours=8))]
        meta = classify_interval(sub, strict=False, skip_cuts=True)
        if meta is None: continue
        d = meta["df"]
        B = d[["Bx", "By", "Bz"]].values
        V = d[["Vx", "Vy", "Vz"]].values
        n = d["n"].values
        pl = extract_full_interval(B, V, n, meta["cs"], np.mean(V, axis=0), meta["z_arr"], meta["sigma_out"], 10, lags_wi)
        if pl: wi_list.append((row["id"], pl))
    missions["WIND"] = (lags_wi, wi_list)
    return missions


def analyze_leading_trailing_and_compressible(name, lags, intervals, zc=0.25, n_boot=1000, seed=42):
    """Leading vs trailing BD edge decomposition (plus QQ_inc vs QQ_dec baseline) + per-class compressible F1/F2 with 1,000 bootstrap CIs."""
    N, L = len(intervals), len(lags)
    cls_names = ["QQ", "QQ_inc", "QQ_dec", "BD", "BD_lead", "BD_trail", "SS", "ALL"]
    C = len(cls_names)
    S_Yt = np.zeros((N, L, C))
    S_Yr = np.zeros((N, L, C))
    S_Yn = np.zeros((N, L, C))
    S_F1 = np.zeros((N, L, C))
    S_F2 = np.zeros((N, L, C))
    S_sk = np.zeros((N, L, C))
    S_lp = np.zeros((N, L, C))
    S_cnt = np.zeros((N, L, C))

    for i, (_, pl) in enumerate(intervals):
        for li, tau in enumerate(lags):
            if tau not in pl: continue
            d = pl[tau]
            s1, s2 = d["z1"] > zc, d["z2"] > zc
            qq = (~s1) & (~s2)
            masks = [
                qq,                          # 0: QQ
                qq & (d["z2"] > d["z1"]),    # 1: QQ_inc (increasing deflection inside quiet wind)
                qq & (d["z2"] < d["z1"]),    # 2: QQ_dec (decreasing deflection inside quiet wind)
                s1 ^ s2,                     # 3: BD
                (~s1) & s2,                  # 4: BD_lead (entering SB)
                s1 & (~s2),                  # 5: BD_trail (exiting SB)
                s1 & s2,                     # 6: SS
                np.ones_like(s1, bool),      # 7: ALL
            ]
            for ci, m in enumerate(masks):
                if not np.any(m): continue
                S_Yt[i, li, ci] = float(np.sum(d["Yt"][m]))
                S_Yr[i, li, ci] = float(np.sum(d["Yr"][m]))
                S_Yn[i, li, ci] = float(np.sum(d["Yn"][m]))
                S_F1[i, li, ci] = float(np.sum(d["F1"][m]))
                S_F2[i, li, ci] = float(np.sum(d["F2"][m]))
                S_sk[i, li, ci] = float(np.sum(d["skp"][m]))
                S_lp[i, li, ci] = float(np.sum(d["lp"][m]))
                S_cnt[i, li, ci] = int(np.sum(m))

    def eval_w(w_int):
        w = w_int[:, None, None]
        Yt, Yr, Yn = np.sum(w*S_Yt, 0), np.sum(w*S_Yr, 0), np.sum(w*S_Yn, 0)
        F1, F2, sk = np.sum(w*S_F1, 0), np.sum(w*S_F2, 0), np.sum(w*S_sk, 0)
        lp, cnt = np.sum(w*S_lp, 0), np.sum(w*S_cnt, 0)
        ok = (lp > 0) & (cnt >= 10)
        def rate(X):
            return np.nanmean(np.where(ok, -0.5 * X / np.maximum(lp, 1e-30) * 1e6, np.nan), axis=0)
        f_pair = np.mean(cnt / np.maximum(cnt[:, 7:8], 1.0), axis=0)
        sk_mean = np.nanmean(np.where(ok, sk / np.maximum(cnt, 1.0), np.nan), axis=0)
        r_cyl, r_res, r_nc = rate(Yt), rate(Yr), rate(Yn)
        r_f1, r_f2, r_f12 = rate(F1), rate(F2), rate(F1 + F2)
        out = {}
        for ci, c in enumerate(cls_names):
            out[c] = dict(
                f_pair=float(f_pair[ci]),
                eps_cyl=float(r_cyl[ci]),
                eps_res=float(r_res[ci]),
                eps_nc=float(r_nc[ci]),
                eps_F1=float(r_f1[ci]),
                eps_F2=float(r_f2[ci]),
                eps_F12=float(r_f12[ci]),
                skew_b_perp=float(sk_mean[ci]),
            )
        # Lead - Trail differences & cancellation ratio |eps_res(BD)| / (0.5*(|eps_res(lead)| + |eps_res(trail)|))
        out["lead_minus_trail"] = dict(
            eps_cyl=float(r_cyl[4] - r_cyl[5]),
            eps_res=float(r_res[4] - r_res[5]),
            eps_nc=float(r_nc[4] - r_nc[5]),
            skew_b_perp=float(sk_mean[4] - sk_mean[5]),
            res_cancellation_ratio=float(abs(r_res[3]) / max(0.5 * (abs(r_res[4]) + abs(r_res[5])), 1e-12)),
        )
        out["qq_inc_minus_dec"] = dict(
            eps_cyl=float(r_cyl[1] - r_cyl[2]),
            eps_res=float(r_res[1] - r_res[2]),
            eps_nc=float(r_nc[1] - r_nc[2]),
            skew_b_perp=float(sk_mean[1] - sk_mean[2]),
        )
        return out

    pt = eval_w(np.ones(N))
    rng = np.random.default_rng(seed)
    boot = {k: {fk: [] for fk in pt[k]} for k in pt}
    for _ in range(n_boot):
        idx = rng.integers(0, N, size=N)
        br = eval_w(np.bincount(idx, minlength=N).astype(float))
        for k in pt:
            for fk in pt[k]:
                boot[k][fk].append(br[k][fk])

    def ci(arr):
        a = np.asarray(arr, float); a = a[np.isfinite(a)]
        return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) >= 20 else [None, None]

    res = {
        k: {fk: {"point": pt[k][fk], "ci95": ci(boot[k][fk])} for fk in pt[k]}
        for k in pt
    }

    # Per-interval medians & sign fractions for BD_lead vs BD_trail (robust to high-V_A0 / sr>0 outliers)
    lead_res, trail_res, lead_cyl, trail_cyl = [], [], [], []
    for i in range(N):
        ok_l = (S_lp[i, :, 4] > 0) & (S_cnt[i, :, 4] >= 5)
        ok_t = (S_lp[i, :, 5] > 0) & (S_cnt[i, :, 5] >= 5)
        ok_b = ok_l & ok_t
        if np.any(ok_b):
            lead_res.append(float(np.mean(-0.5 * S_Yr[i, ok_b, 4] / S_lp[i, ok_b, 4] * 1e6)))
            trail_res.append(float(np.mean(-0.5 * S_Yr[i, ok_b, 5] / S_lp[i, ok_b, 5] * 1e6)))
            lead_cyl.append(float(np.mean(-0.5 * S_Yt[i, ok_b, 4] / S_lp[i, ok_b, 4] * 1e6)))
            trail_cyl.append(float(np.mean(-0.5 * S_Yt[i, ok_b, 5] / S_lp[i, ok_b, 5] * 1e6)))
    lr_a, tr_a = np.asarray(lead_res), np.asarray(trail_res)
    lc_a, tc_a = np.asarray(lead_cyl), np.asarray(trail_cyl)
    res["per_interval_edge_signs"] = dict(
        n_intervals_both_edges=int(len(lr_a)),
        lead_res_median=float(np.median(lr_a)), lead_res_frac_neg=float(np.mean(lr_a < 0)),
        trail_res_median=float(np.median(tr_a)), trail_res_frac_pos=float(np.mean(tr_a > 0)),
        lead_cyl_median=float(np.median(lc_a)), lead_cyl_frac_neg=float(np.mean(lc_a < 0)),
        trail_cyl_median=float(np.median(tc_a)), trail_cyl_frac_pos=float(np.mean(tc_a > 0)),
    )
    return res


def analyze_within_interval_and_norm_matching(name, lags, intervals, zc=0.25, n_boot=1000, seed=42):
    """
    Two brand-new amplitude-control tests eliminating cross-interval Simpson's paradox:
      (A) Dimensionless |db|/V_A0 = |dB|/B_0 40-quantile matching (both lp-rate and cubic-scaled)
      (B) Exact WITHIN-INTERVAL k-NN (k=5, 10% relative caliper) matching in |db| at the
          exact same interval i and lag tau, for BOTH BD vs QQ and SS vs QQ!
    """
    N, L = len(intervals), len(lags)

    # (A) Dimensionless |db|/V_A0 = |dB|/B_0 40-quantile matching
    n_bins = 40
    edges = []
    for tau in lags:
        arr = np.concatenate([pl[tau]["db_norm"] for _, pl in intervals if tau in pl])
        ed = np.percentile(arr, np.linspace(0, 100, n_bins + 1))
        ed[0], ed[-1] = -1.0, np.inf
        edges.append(ed)

    S_Yn = np.zeros((N, L, 4, n_bins))
    S_lp = np.zeros((N, L, 4, n_bins))
    S_cnt = np.zeros((N, L, 4, n_bins))
    S_db3 = np.zeros((N, L, 4, n_bins))

    for i, (_, pl) in enumerate(intervals):
        for li, tau in enumerate(lags):
            if tau not in pl: continue
            d = pl[tau]
            bidx = np.clip(np.searchsorted(edges[li], d["db_norm"], side="right") - 1, 0, n_bins - 1)
            s1, s2 = d["z1"] > zc, d["z2"] > zc
            db3 = d["db"] ** 3
            for ci, m in enumerate([(~s1) & (~s2), s1 ^ s2, s1 & s2, np.ones_like(s1, bool)]):
                if not np.any(m): continue
                bm = bidx[m]
                S_Yn[i, li, ci] = np.bincount(bm, weights=d["Yn"][m], minlength=n_bins)
                S_lp[i, li, ci] = np.bincount(bm, weights=d["lp"][m], minlength=n_bins)
                S_cnt[i, li, ci] = np.bincount(bm, minlength=n_bins)
                S_db3[i, li, ci] = np.bincount(bm, weights=db3[m], minlength=n_bins)

    def eval_norm(w_int):
        w = w_int[:, None, None, None]
        Yn, lp, cnt, db3 = np.sum(w*S_Yn, 0), np.sum(w*S_lp, 0), np.sum(w*S_cnt, 0), np.sum(w*S_db3, 0)
        Yn_t, lp_t, cnt_t = np.sum(Yn, 2), np.sum(lp, 2), np.sum(cnt, 2)
        f_pair = np.mean(cnt_t / np.maximum(cnt_t[:, 3:4], 1.0), axis=0)
        eps_nc = np.nanmean(np.where((lp_t > 0) & (cnt_t >= 10), -0.5 * Yn_t / np.maximum(lp_t, 1e-30) * 1e6, np.nan), axis=0)
        pw_tot = float(np.sum(f_pair[:3] * eps_nc[:3]))
        out = {}
        for rname, rci in [("QQ", 0), ("ALL", 3)]:
            ok = (cnt[:, rci, :] >= 5) & (lp[:, rci, :] > 0) & (db3[:, rci, :] > 0)
            r_lp = np.where(ok, Yn[:, rci, :] / np.maximum(lp[:, rci, :], 1e-30), 0.0)
            r_db3 = np.where(ok, Yn[:, rci, :] / np.maximum(db3[:, rci, :], 1e-30), 0.0)
            for cname, ci in [("BD", 1), ("SS", 2)]:
                lp_s = np.sum(np.where(ok, lp[:, ci, :], 0.0), axis=1)
                cnt_s = np.sum(np.where(ok, cnt[:, ci, :], 0.0), axis=1)
                cov = float(np.mean(cnt_s / np.maximum(cnt_t[:, ci], 1.0)))
                ok_l = lp_s > 0
                obs = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, Yn[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                p_lp = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, r_lp * lp[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                p_v3 = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, r_db3 * db3[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                out[f"{cname}_ref_{rname}"] = dict(
                    cov=cov, obs=obs, pred_lp=p_lp, pred_v3=p_v3,
                    ex_lp=obs - p_lp, ex_v3=obs - p_v3,
                    sh_obs=float(f_pair[ci] * eps_nc[ci] / pw_tot),
                    sh_pred_lp=float(f_pair[ci] * p_lp / pw_tot),
                    sh_pred_v3=float(f_pair[ci] * p_v3 / pw_tot),
                )
        return out

    pt_n = eval_norm(np.ones(N))
    rng = np.random.default_rng(seed)
    bn = {k: {fk: [] for fk in pt_n[k]} for k in pt_n}
    for _ in range(n_boot):
        idx = rng.integers(0, N, size=N)
        br = eval_norm(np.bincount(idx, minlength=N).astype(float))
        for k in pt_n:
            for fk in pt_n[k]:
                bn[k][fk].append(br[k][fk])

    def ci(arr):
        a = np.asarray(arr, float); a = a[np.isfinite(a)]
        return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) >= 20 else [None, None]

    norm_res = {k: {fk: {"point": pt_n[k][fk], "ci95": ci(bn[k][fk])} for fk in pt_n[k]} for k in pt_n}

    # (B) Exact WITHIN-INTERVAL k-NN (k=5, 10% relative caliper) matching in |db| at same (interval, lag)
    knn_res = {}
    for target_name, target_fn in [("BD", lambda s1, s2: s1 ^ s2), ("SS", lambda s1, s2: s1 & s2)]:
        # Per-interval accumulators across lags
        int_obs_nc, int_pred_nc_lp, int_pred_nc_v3 = [], [], []
        int_obs_tot, int_pred_tot_lp = [], []
        int_covs = []
        # Also pooled pair-weighted across intervals (same estimator as headline!)
        pool_Yobs = np.zeros((N, L))
        pool_Ypred_lp = np.zeros((N, L))
        pool_Ypred_v3 = np.zeros((N, L))
        pool_Ytobs = np.zeros((N, L))
        pool_Ytpred_lp = np.zeros((N, L))
        pool_lp = np.zeros((N, L))
        pool_cnt_m = np.zeros((N, L))
        pool_cnt_all = np.zeros((N, L))

        for i, (_, pl) in enumerate(intervals):
            lag_o, lag_pl, lag_pv, lag_to, lag_tp, lag_cov = [], [], [], [], [], []
            for li, tau in enumerate(lags):
                if tau not in pl: continue
                d = pl[tau]
                s1, s2 = d["z1"] > zc, d["z2"] > zc
                mq = (~s1) & (~s2)
                mt = target_fn(s1, s2)
                nq, nt = int(np.sum(mq)), int(np.sum(mt))
                pool_cnt_all[i, li] = nt
                if nq < 20 or nt < 5:
                    continue
                db_q = d["db"][mq]
                order = np.argsort(db_q)
                db_qs = db_q[order]
                Yn_qs = d["Yn"][mq][order]
                Yt_qs = d["Yt"][mq][order]
                lp_qs = d["lp"][mq][order]
                db3_qs = db_qs ** 3

                db_t = d["db"][mt]
                Yn_t = d["Yn"][mt]
                Yt_t = d["Yt"][mt]
                lp_t = d["lp"][mt]
                db3_t = db_t ** 3

                # Vectorized k=5 nearest neighbors in sorted 1D array db_qs
                pos = np.searchsorted(db_qs, db_t)
                # Take window of 5 neighbors centered around pos (clamped to [0, nq-5])
                start = np.clip(pos - 2, 0, nq - 5)
                offsets = np.arange(5)[None, :]
                nbr_idx = start[:, None] + offsets  # (nt, 5)
                nbr_db = db_qs[nbr_idx]
                rel_err = np.mean(np.abs(nbr_db - db_t[:, None]) / np.maximum(db_t[:, None], 1e-12), axis=1)
                valid_m = rel_err <= 0.10  # strict 10% relative amplitude caliper!
                if np.sum(valid_m) < 3:
                    continue

                # Predict Yn for each matched target pair from its 5 nearest QQ neighbors in the SAME interval & lag!
                nbr_Yn_sum = np.sum(Yn_qs[nbr_idx[valid_m]], axis=1)
                nbr_Yt_sum = np.sum(Yt_qs[nbr_idx[valid_m]], axis=1)
                nbr_lp_sum = np.sum(lp_qs[nbr_idx[valid_m]], axis=1)
                nbr_db3_sum = np.sum(db3_qs[nbr_idx[valid_m]], axis=1)

                pred_Yn_lp = (nbr_Yn_sum / np.maximum(nbr_lp_sum, 1e-30)) * lp_t[valid_m]
                pred_Yn_v3 = (nbr_Yn_sum / np.maximum(nbr_db3_sum, 1e-30)) * db3_t[valid_m]
                pred_Yt_lp = (nbr_Yt_sum / np.maximum(nbr_lp_sum, 1e-30)) * lp_t[valid_m]

                lp_m_sum = float(np.sum(lp_t[valid_m]))
                y_obs_sum = float(np.sum(Yn_t[valid_m]))
                y_pl_sum = float(np.sum(pred_Yn_lp))
                y_pv_sum = float(np.sum(pred_Yn_v3))

                pool_Yobs[i, li] = y_obs_sum
                pool_Ypred_lp[i, li] = y_pl_sum
                pool_Ypred_v3[i, li] = y_pv_sum
                pool_Ytobs[i, li] = float(np.sum(Yt_t[valid_m]))
                pool_Ytpred_lp[i, li] = float(np.sum(pred_Yt_lp))
                pool_lp[i, li] = lp_m_sum
                pool_cnt_m[i, li] = int(np.sum(valid_m))

                lag_o.append(-0.5 * y_obs_sum / lp_m_sum * 1e6)
                lag_pl.append(-0.5 * y_pl_sum / lp_m_sum * 1e6)
                lag_pv.append(-0.5 * y_pv_sum / lp_m_sum * 1e6)
                lag_to.append(-0.5 * float(np.sum(Yt_t[valid_m])) / lp_m_sum * 1e6)
                lag_tp.append(-0.5 * float(np.sum(pred_Yt_lp)) / lp_m_sum * 1e6)
                lag_cov.append(float(np.mean(valid_m)))

            if lag_o:
                int_obs_nc.append(float(np.mean(lag_o)))
                int_pred_nc_lp.append(float(np.mean(lag_pl)))
                int_pred_nc_v3.append(float(np.mean(lag_pv)))
                int_obs_tot.append(float(np.mean(lag_to)))
                int_pred_tot_lp.append(float(np.mean(lag_tp)))
                int_covs.append(float(np.mean(lag_cov)))

        # (1) Paired per-interval summary + Wilcoxon signed-rank test
        a_o, a_pl, a_pv = np.array(int_obs_nc), np.array(int_pred_nc_lp), np.array(int_pred_nc_v3)
        diff_lp = a_o - a_pl
        diff_v3 = a_o - a_pv
        w_stat_lp, w_p_lp = wilcoxon(diff_lp) if len(diff_lp) >= 6 else (np.nan, np.nan)
        w_stat_v3, w_p_v3 = wilcoxon(diff_v3) if len(diff_v3) >= 6 else (np.nan, np.nan)

        # Bootstrap paired interval mean difference
        rng_k = np.random.default_rng(seed + 7)
        Ni_m = len(diff_lp)
        b_dl, b_dv = [], []
        for _ in range(n_boot):
            idx = rng_k.integers(0, Ni_m, size=Ni_m)
            b_dl.append(float(np.mean(diff_lp[idx])))
            b_dv.append(float(np.mean(diff_v3[idx])))

        # (2) Pooled equal-lag within-interval k-NN estimator (exact apples-to-apples with Table 4.4A!)
        def eval_pool(w_int):
            w = w_int[:, None]
            lp_s = np.sum(w * pool_lp, axis=0)
            ok = lp_s > 0
            obs = float(np.nanmean(np.where(ok, -0.5 * np.sum(w * pool_Yobs, axis=0) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
            plp = float(np.nanmean(np.where(ok, -0.5 * np.sum(w * pool_Ypred_lp, axis=0) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
            pv3 = float(np.nanmean(np.where(ok, -0.5 * np.sum(w * pool_Ypred_v3, axis=0) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
            tobs = float(np.nanmean(np.where(ok, -0.5 * np.sum(w * pool_Ytobs, axis=0) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
            tplp = float(np.nanmean(np.where(ok, -0.5 * np.sum(w * pool_Ytpred_lp, axis=0) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
            cov = float(np.sum(w * pool_cnt_m) / max(float(np.sum(w * pool_cnt_all)), 1.0))
            return obs, plp, pv3, obs - plp, obs - pv3, cov, tobs, tplp, tobs - tplp

        pt_p = eval_pool(np.ones(N))
        bp_l, bp_v, bp_t = [], [], []
        for _ in range(n_boot):
            idx = rng_k.integers(0, N, size=N)
            r = eval_pool(np.bincount(idx, minlength=N).astype(float))
            bp_l.append(r[3]); bp_v.append(r[4]); bp_t.append(r[8])

        knn_res[target_name] = dict(
            n_matched_intervals=int(Ni_m),
            mean_pair_coverage_within_10pct_caliper=float(pt_p[5]),
            per_interval_mean_obs=float(np.mean(a_o)),
            per_interval_mean_pred_lp=float(np.mean(a_pl)),
            per_interval_mean_pred_v3=float(np.mean(a_pv)),
            per_interval_diff_lp=dict(point=float(np.mean(diff_lp)), ci95=ci(b_dl), median=float(np.median(diff_lp)), wilcoxon_p=float(w_p_lp)),
            per_interval_diff_v3=dict(point=float(np.mean(diff_v3)), ci95=ci(b_dv), median=float(np.median(diff_v3)), wilcoxon_p=float(w_p_v3)),
            pooled_equal_lag=dict(
                obs=pt_p[0], pred_lp=pt_p[1], pred_v3=pt_p[2],
                excess_lp=dict(point=pt_p[3], ci95=ci(bp_l)),
                excess_v3=dict(point=pt_p[4], ci95=ci(bp_v)),
                tot_obs=pt_p[6], tot_pred_lp=pt_p[7],
                tot_excess_lp=dict(point=pt_p[8], ci95=ci(bp_t)),
            ),
        )

    # (C) Individual lag-by-lag 40-quantile |db| matching (BD vs QQ, testing short boundary-resolving lags vs long lags)
    per_lag_40q = {}
    for li, tau in enumerate(lags):
        arr = np.concatenate([pl[tau]["db"] for _, pl in intervals if tau in pl])
        ed = np.percentile(arr, np.linspace(0, 100, n_bins + 1))
        ed[0], ed[-1] = -1.0, np.inf
        L_Yn = np.zeros((N, 2, n_bins))
        L_lp = np.zeros((N, 2, n_bins))
        L_cnt = np.zeros((N, 2, n_bins))
        L_db3 = np.zeros((N, 2, n_bins))
        for i, (_, pl) in enumerate(intervals):
            if tau not in pl: continue
            d = pl[tau]
            bidx = np.clip(np.searchsorted(ed, d["db"], side="right") - 1, 0, n_bins - 1)
            s1, s2 = d["z1"] > zc, d["z2"] > zc
            db3 = d["db"] ** 3
            for cls_i, m in enumerate([(~s1) & (~s2), s1 ^ s2]):
                if not np.any(m): continue
                bm = bidx[m]
                L_Yn[i, cls_i] = np.bincount(bm, weights=d["Yn"][m], minlength=n_bins)
                L_lp[i, cls_i] = np.bincount(bm, weights=d["lp"][m], minlength=n_bins)
                L_cnt[i, cls_i] = np.bincount(bm, minlength=n_bins)
                L_db3[i, cls_i] = np.bincount(bm, weights=db3[m], minlength=n_bins)

        def eval_one_lag(w_int):
            Yn, lp, cnt, db3 = np.tensordot(w_int, L_Yn, 1), np.tensordot(w_int, L_lp, 1), np.tensordot(w_int, L_cnt, 1), np.tensordot(w_int, L_db3, 1)
            ok = (cnt[0] >= 5) & (lp[0] > 0) & (db3[0] > 0)
            lps = float(np.sum(lp[1, ok]))
            if lps <= 0:
                return np.nan, np.nan, np.nan
            obs = float(-0.5 * np.sum(Yn[1, ok]) / lps * 1e6)
            plp = float(-0.5 * np.sum((Yn[0, ok] / lp[0, ok]) * lp[1, ok]) / lps * 1e6)
            pv3 = float(-0.5 * np.sum((Yn[0, ok] / db3[0, ok]) * db3[1, ok]) / lps * 1e6)
            return obs, obs - plp, obs - pv3

        pt_l = eval_one_lag(np.ones(N))
        rng_l = np.random.default_rng(seed + 100 + li)
        bl, bv = [], []
        for _ in range(n_boot):
            r = eval_one_lag(np.bincount(rng_l.integers(0, N, size=N), minlength=N).astype(float))
            bl.append(r[1]); bv.append(r[2])
        per_lag_40q[str(int(tau))] = dict(
            obs=pt_l[0],
            ex_lp=dict(point=pt_l[1], ci95=ci(bl)),
            ex_v3=dict(point=pt_l[2], ci95=ci(bv)),
        )

    # (D) Velocity-increment |dv| (40q) and Joint (|db|, |dv|) (20q x 5q = 100 bins, scaled by exact envelope (dv^2+db^2)*dv)
    dv_joint = {}
    for sname, mode in [("dv_40q", "dv"), ("joint_db20q_dv5q", "joint")]:
        nb = 40 if mode == "dv" else 100
        J_Yn = np.zeros((N, L, 3, nb))
        J_lp = np.zeros((N, L, 3, nb))
        J_cnt = np.zeros((N, L, 3, nb))
        J_env = np.zeros((N, L, 3, nb))
        for li, tau in enumerate(lags):
            if mode == "dv":
                arr = np.concatenate([pl[tau]["dv"] for _, pl in intervals if tau in pl])
                ed_v = np.percentile(arr, np.linspace(0, 100, 41)); ed_v[0], ed_v[-1] = -1.0, np.inf
            else:
                arr_b = np.concatenate([pl[tau]["db"] for _, pl in intervals if tau in pl])
                arr_v = np.concatenate([pl[tau]["dv"] for _, pl in intervals if tau in pl])
                ed_b = np.percentile(arr_b, np.linspace(0, 100, 21)); ed_b[0], ed_b[-1] = -1.0, np.inf
                ed_v = np.percentile(arr_v, np.linspace(0, 100, 6)); ed_v[0], ed_v[-1] = -1.0, np.inf
            for i, (_, pl) in enumerate(intervals):
                if tau not in pl: continue
                d = pl[tau]
                if mode == "dv":
                    bidx = np.clip(np.searchsorted(ed_v, d["dv"], side="right") - 1, 0, 39)
                else:
                    bb = np.clip(np.searchsorted(ed_b, d["db"], side="right") - 1, 0, 19)
                    bv_i = np.clip(np.searchsorted(ed_v, d["dv"], side="right") - 1, 0, 4)
                    bidx = bb * 5 + bv_i
                env = (d["dv"]**2 + d["db"]**2) * d["dv"]
                s1, s2 = d["z1"] > zc, d["z2"] > zc
                for cls_i, m in enumerate([(~s1) & (~s2), s1 ^ s2, np.ones_like(s1, bool)]):
                    if not np.any(m): continue
                    bm = bidx[m]
                    J_Yn[i, li, cls_i] = np.bincount(bm, weights=d["Yn"][m], minlength=nb)
                    J_lp[i, li, cls_i] = np.bincount(bm, weights=d["lp"][m], minlength=nb)
                    J_cnt[i, li, cls_i] = np.bincount(bm, minlength=nb)
                    J_env[i, li, cls_i] = np.bincount(bm, weights=env[m], minlength=nb)

        def eval_j(w_int):
            w = w_int[:, None, None, None]
            Yn, lp, cnt, env = np.sum(w*J_Yn, 0), np.sum(w*J_lp, 0), np.sum(w*J_cnt, 0), np.sum(w*J_env, 0)
            out_j = {}
            for rname, rci in [("QQ", 0), ("ALL", 2)]:
                ok = (cnt[:, rci, :] >= 5) & (lp[:, rci, :] > 0) & (env[:, rci, :] > 0)
                r_lp = np.where(ok, Yn[:, rci, :] / np.maximum(lp[:, rci, :], 1e-30), 0.0)
                r_env = np.where(ok, Yn[:, rci, :] / np.maximum(env[:, rci, :], 1e-30), 0.0)
                lp_s = np.sum(np.where(ok, lp[:, 1, :], 0.0), axis=1)
                cnt_s = np.sum(np.where(ok, cnt[:, 1, :], 0.0), axis=1)
                cnt_all_bd = np.sum(cnt[:, 1, :], axis=1)
                cov = float(np.mean(cnt_s / np.maximum(cnt_all_bd, 1.0)))
                ok_l = lp_s > 0
                obs = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, Yn[:, 1, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                plp = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, r_lp * lp[:, 1, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                penv = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, r_env * env[:, 1, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                out_j[rname] = dict(cov=cov, obs=obs, pred_lp=plp, pred_env=penv, ex_lp=obs - plp, ex_env=obs - penv)
            return out_j

        pt_j = eval_j(np.ones(N))
        rng_j = np.random.default_rng(seed + 200)
        bj = {r: {fk: [] for fk in pt_j[r]} for r in pt_j}
        for _ in range(n_boot):
            br = eval_j(np.bincount(rng_j.integers(0, N, size=N), minlength=N).astype(float))
            for r in pt_j:
                for fk in pt_j[r]:
                    bj[r][fk].append(br[r][fk])
        dv_joint[sname] = {r: {fk: {"point": pt_j[r][fk], "ci95": ci(bj[r][fk])} for fk in pt_j[r]} for r in pt_j}

    return dict(
        dimless_db_over_VA0_40q=norm_res,
        within_interval_knn5_cal10pct=knn_res,
        per_lag_40q_db_BD_vs_QQ=per_lag_40q,
        dv_and_joint_db_dv_controls=dv_joint,
    )


def psp_e1_multi_lag_window_sweep():
    """Comprehensive PSP E1 sweep over lag bands and window durations to test Hernandez et al. (2021)."""
    dfs = [load_psp_spc_day(f"201811{d:02d}", dt_sec=3) for d in range(1, 11)]
    full = pd.concat([x for x in dfs if x is not None]).sort_index()
    # Compute 6-hr running background direction B_bg_6h for each timestamp
    B_roll = full[["BR", "BT", "BN"]].rolling("6h", center=True, min_periods=600).median()
    B_roll_hat = B_roll.values / (np.linalg.norm(B_roll.values, axis=1, keepdims=True) + 1e-12)
    B_all = full[["BR", "BT", "BN"]].values
    B_mag = np.linalg.norm(B_all, axis=1)
    full["z_6h"] = 0.5 * (1.0 - np.clip(np.sum(B_all * B_roll_hat, axis=1) / (B_mag + 1e-12), -1.0, 1.0))

    lag_bands = {
        "short_9_90s": [9, 18, 30, 51, 90],
        "mid_18_270s": [18, 30, 51, 90, 150, 270],
        "full_18_600s": [18, 30, 51, 90, 150, 270, 450, 600],
    }
    win_specs = [(1, 1), (2, 1), (6, 6), (6, 1), (12, 2)]
    t_start, t_end = full.index[0].floor("h"), full.index[-1]

    out = {}
    for bname, lags in lag_bands.items():
        out[bname] = {}
        for dur_h, step_h in win_specs:
            rows = []
            t0 = t_start
            while t0 + pd.Timedelta(hours=dur_h) <= t_end:
                sub = full.loc[(full.index >= t0) & (full.index < t0 + pd.Timedelta(hours=dur_h))]
                t0 += pd.Timedelta(hours=step_h)
                cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
                if len(sub) < 0.75 * dur_h * 1200 or float(sub[cols].notna().all(axis=1).mean()) < 0.75:
                    continue
                d = sub.interpolate(limit=4).dropna(subset=cols)
                if len(d) < 300: continue
                B = d[["BR", "BT", "BN"]].values
                V = d[["VR", "VT", "VN"]].values
                Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
                n = d["n"].values
                n0 = float(np.mean(n))
                conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
                b = B * conv
                Vrel = np.mean(V - Vsc, axis=0)
                Vrel_mag = float(np.linalg.norm(Vrel))
                l_hat = -Vrel / Vrel_mag
                Bmag = np.linalg.norm(B, axis=1)
                sgn_r = 1.0 if np.median(B[:, 0]) > 0 else -1.0
                z_rad = float(np.mean(0.5 * (1.0 - np.clip(sgn_r * B[:, 0] / (Bmag + 1e-12), -1, 1))))
                z_6h = float(d["z_6h"].mean())
                sin2 = float(np.mean(1.0 - np.clip((B @ (-l_hat)) / (Bmag + 1e-12), -1, 1)**2))

                ells, YLs, eps_is = [], [], []
                for tau in lags:
                    st = int(round(tau / 3))
                    if st >= len(B) // 2: continue
                    dV, db = V[st:] - V[:-st], b[st:] - b[:-st]
                    Yt = (np.sum(dV**2, axis=1) + np.sum(db**2, axis=1))[:, None] * dV - 2.0 * np.sum(dV * db, axis=1)[:, None] * db
                    YL = float(np.mean(Yt @ l_hat))
                    ell = Vrel_mag * tau
                    ells.append(ell); YLs.append(YL); eps_is.append(-0.75 * YL / ell * 1e6)
                if len(ells) < 3: continue
                ells, YLs = np.array(ells), np.array(YLs)
                eps_mean = float(np.mean(eps_is))
                eps_fit = float(-0.75 * np.sum(ells * YLs) / np.sum(ells**2) * 1e6)
                rows.append(dict(
                    z_rad=z_rad, z_6h=z_6h, sin2=sin2,
                    eps_mean=eps_mean, eps_fit=eps_fit,
                    eps_mean_corr=eps_mean / (1.5 * sin2),
                    eps_fit_corr=eps_fit / (1.5 * sin2),
                ))
            dfr = pd.DataFrame(rows)
            pm, pf = dfr["eps_mean"] > 0, dfr["eps_fit"] > 0
            key = f"dur{dur_h}h_step{step_h}h"
            out[bname][key] = dict(
                n=int(len(dfr)), n_pos_mean=int(pm.sum()), n_pos_fit=int(pf.sum()),
                r_z6h_sin2=float(spearmanr(dfr["z_6h"], dfr["sin2"])[0]),
                r_pos_mean_z6h=[float(x) for x in spearmanr(dfr.loc[pm, "z_6h"], dfr.loc[pm, "eps_mean"])],
                r_pos_mean_zrad=[float(x) for x in spearmanr(dfr.loc[pm, "z_rad"], dfr.loc[pm, "eps_mean"])],
                r_abs_mean_z6h=[float(x) for x in spearmanr(dfr["z_6h"], np.abs(dfr["eps_mean"]))],
                r_pos_mean_corr_z6h=[float(x) for x in spearmanr(dfr.loc[pm, "z_6h"], dfr.loc[pm, "eps_mean_corr"])],
                r_pos_fit_z6h=[float(x) for x in spearmanr(dfr.loc[pf, "z_6h"], dfr.loc[pf, "eps_fit"])],
                r_pos_fit_corr_z6h=[float(x) for x in spearmanr(dfr.loc[pf, "z_6h"], dfr.loc[pf, "eps_fit_corr"])],
            )
    return out


def run_40q_stratified_and_F1(missions, zc=0.25, n_boot=1000, seed=42):
    """40-bin (lag, |db|) amplitude-matched controls for compressible F1/rho0 and 7 wind/distance regimes."""
    df_ps = pd.read_csv(os.path.join(SCRIPT_DIR, "psp_solo_intervals_summary.csv")).set_index("id")
    df_w = pd.read_csv(os.path.join(SCRIPT_DIR, "wind_intervals_summary.csv")).set_index("id")

    def _run_40q(lags, ints, field="Yn"):
        N, L, nb = len(ints), len(lags), 40
        S_Y = np.zeros((N, L, 3, nb)); S_lp = np.zeros((N, L, 3, nb))
        S_cnt = np.zeros((N, L, 3, nb)); S_db3 = np.zeros((N, L, 3, nb))
        for li, tau in enumerate(lags):
            arr = np.concatenate([pl[tau]["db"] for _, pl in ints if tau in pl])
            ed = np.percentile(arr, np.linspace(0, 100, nb + 1)); ed[0], ed[-1] = -1.0, np.inf
            for i, (_, pl) in enumerate(ints):
                if tau not in pl: continue
                d = pl[tau]
                b = np.clip(np.searchsorted(ed, d["db"], side="right") - 1, 0, nb - 1)
                s1, s2 = d["z1"] > zc, d["z2"] > zc
                db3 = d["db"] ** 3
                for cls_i, m in enumerate([(~s1) & (~s2), s1 ^ s2, np.ones_like(s1, bool)]):
                    if not np.any(m): continue
                    bm = b[m]
                    S_Y[i, li, cls_i] = np.bincount(bm, weights=d[field][m], minlength=nb)
                    S_lp[i, li, cls_i] = np.bincount(bm, weights=d["lp"][m], minlength=nb)
                    S_cnt[i, li, cls_i] = np.bincount(bm, minlength=nb)
                    S_db3[i, li, cls_i] = np.bincount(bm, weights=db3[m], minlength=nb)

        def ev(w):
            w4 = w[:, None, None, None]
            Y, lp, cnt, db3 = np.sum(w4*S_Y, 0), np.sum(w4*S_lp, 0), np.sum(w4*S_cnt, 0), np.sum(w4*S_db3, 0)
            res = {}
            for rname, rci in [("QQ", 0), ("ALL", 2)]:
                ok = (cnt[:, rci, :] >= 5) & (lp[:, rci, :] > 0) & (db3[:, rci, :] > 0)
                r_lp = np.where(ok, Y[:, rci, :] / np.maximum(lp[:, rci, :], 1e-30), 0.0)
                r_v3 = np.where(ok, Y[:, rci, :] / np.maximum(db3[:, rci, :], 1e-30), 0.0)
                lps = np.sum(np.where(ok, lp[:, 1, :], 0.0), axis=1)
                okl = lps > 0
                obs = float(np.nanmean(np.where(okl, -0.5 * np.sum(np.where(ok, Y[:, 1, :], 0.0), axis=1) / np.maximum(lps, 1e-30) * 1e6, np.nan)))
                plp = float(np.nanmean(np.where(okl, -0.5 * np.sum(np.where(ok, r_lp * lp[:, 1, :], 0.0), axis=1) / np.maximum(lps, 1e-30) * 1e6, np.nan)))
                pv3 = float(np.nanmean(np.where(okl, -0.5 * np.sum(np.where(ok, r_v3 * db3[:, 1, :], 0.0), axis=1) / np.maximum(lps, 1e-30) * 1e6, np.nan)))
                res[rname] = (obs, obs - plp, obs - pv3)
            return res

        pt = ev(np.ones(N))
        rng = np.random.default_rng(seed)
        boot = {r: ([], []) for r in ["QQ", "ALL"]}
        for _ in range(n_boot):
            br = ev(np.bincount(rng.integers(0, N, size=N), minlength=N).astype(float))
            for r in ["QQ", "ALL"]:
                boot[r][0].append(br[r][1]); boot[r][1].append(br[r][2])

        def _ci(arr):
            a = np.asarray(arr, float); a = a[np.isfinite(a)]
            return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) >= 20 else [None, None]

        return {
            r: dict(
                n_intervals=int(N),
                obs=pt[r][0],
                ex_lp=dict(point=pt[r][1], ci95=_ci(boot[r][0])),
                ex_v3=dict(point=pt[r][2], ci95=_ci(boot[r][1])),
            )
            for r in ["QQ", "ALL"]
        }

    f1_ctrl = {m: _run_40q(missions[m][0], missions[m][1], field="F1") for m in ["WIND", "SOLO", "PSP_E1"]}
    strata_defs = [
        ("SOLO_0p57au", "SOLO", lambda iid: df_ps.loc[iid, "r_au"] > 0.45),
        ("SOLO_0p33au", "SOLO", lambda iid: df_ps.loc[iid, "r_au"] <= 0.45),
        ("SOLO_FastAlf", "SOLO", lambda iid: df_ps.loc[iid, "regime"] == "fast_Alfvenic"),
        ("WIND_SB", "WIND", lambda iid: df_w.loc[iid, "cls"] == "SB"),
        ("WIND_highSc", "WIND", lambda iid: abs(df_w.loc[iid, "sc"]) >= 0.70),
        ("PSP_E1_highSB", "PSP_E1", lambda iid: df_ps.loc[iid, "z_mean"] >= 0.10),
        ("PSP_E1_lowSB", "PSP_E1", lambda iid: df_ps.loc[iid, "z_mean"] < 0.10),
    ]
    strata_ctrl = {}
    for sname, m, pred in strata_defs:
        lags, ints = missions[m]
        ref_idx = df_w.index if m == "WIND" else df_ps.index
        sub = [(iid, pl) for iid, pl in ints if iid in ref_idx and pred(iid)]
        strata_ctrl[sname] = _run_40q(lags, sub, field="Yn")
    return dict(compressible_F1_40q_db=f1_ctrl, regime_stratified_40q_db=strata_ctrl)


def main():
    t0 = time.time()
    if "--download" in sys.argv:
        from amplitude_control_audit import download_from_official_archives
        download_from_official_archives()
    missions = load_all_three_missions()
    print(f"Loaded all 3 missions in {time.time()-t0:.1f}s", flush=True)

    out = {"leading_trailing_and_compressible": {}, "within_interval_and_norm_control": {}, "psp_e1_lag_window_sweep": {}}

    for mname in ["WIND", "SOLO", "PSP_E1"]:
        lags, ints = missions[mname]
        lt = analyze_leading_trailing_and_compressible(mname, lags, ints, zc=0.25)
        wi = analyze_within_interval_and_norm_matching(mname, lags, ints, zc=0.25)
        out["leading_trailing_and_compressible"][mname] = lt
        out["within_interval_and_norm_control"][mname] = wi

        print(f"\n==================== {mname} (N={len(ints)}, zc=0.25) ====================")
        print("--- Leading vs Trailing Edge (with QQ_inc/QQ_dec baseline) & Compressible F1/F2 ---")
        for c in ["QQ", "QQ_inc", "QQ_dec", "BD", "BD_lead", "BD_trail", "SS", "ALL"]:
            v = lt[c]
            print(f"  {c:8s} f={v['f_pair']['point']:.3f} | cyl={v['eps_cyl']['point']:+9.0f} {np.round(v['eps_cyl']['ci95'],0).tolist()} "
                  f"| res={v['eps_res']['point']:+9.0f} {np.round(v['eps_res']['ci95'],0).tolist()} "
                  f"| nc={v['eps_nc']['point']:+8.0f} {np.round(v['eps_nc']['ci95'],0).tolist()} "
                  f"| F1={v['eps_F1']['point']:+9.0f} {np.round(v['eps_F1']['ci95'],0).tolist()} "
                  f"| F2={v['eps_F2']['point']:+6.0f} | sk={v['skew_b_perp']['point']:+8.0f}")
        lmt = lt["lead_minus_trail"]
        pe = lt["per_interval_edge_signs"]
        print(f"  LEAD-TRAIL: d_cyl={lmt['eps_cyl']['point']:+.0f} {np.round(lmt['eps_cyl']['ci95'],0).tolist()} | "
              f"d_res={lmt['eps_res']['point']:+.0f} {np.round(lmt['eps_res']['ci95'],0).tolist()} | "
              f"d_nc={lmt['eps_nc']['point']:+.0f} {np.round(lmt['eps_nc']['ci95'],0).tolist()} | "
              f"res_cancel_ratio={lmt['res_cancellation_ratio']['point']:.3f}")
        print(f"  PER-INT MEDIANS (N={pe['n_intervals_both_edges']}): "
              f"lead_res={pe['lead_res_median']:+.0f} ({pe['lead_res_frac_neg']*100:.0f}%<0), "
              f"trail_res={pe['trail_res_median']:+.0f} ({pe['trail_res_frac_pos']*100:.0f}%>0) | "
              f"lead_cyl={pe['lead_cyl_median']:+.0f} ({pe['lead_cyl_frac_neg']*100:.0f}%<0), "
              f"trail_cyl={pe['trail_cyl_median']:+.0f} ({pe['trail_cyl_frac_pos']*100:.0f}%>0)")

        print("--- Dimensionless |db|/V_A0 40q Matching (BD & SS vs QQ/ALL) ---")
        dn = wi["dimless_db_over_VA0_40q"]
        for k in ["BD_ref_QQ", "BD_ref_ALL", "SS_ref_QQ"]:
            v = dn[k]
            print(f"  {k:10s} cov={v['cov']['point']*100:5.1f}% | obs={v['obs']['point']:+8.0f} pred_lp={v['pred_lp']['point']:+8.0f} pred_v3={v['pred_v3']['point']:+8.0f} "
                  f"| ex_lp={v['ex_lp']['point']:+8.0f} {np.round(v['ex_lp']['ci95'],0).tolist()} "
                  f"| ex_v3={v['ex_v3']['point']:+8.0f} {np.round(v['ex_v3']['ci95'],0).tolist()} "
                  f"| sh_obs={v['sh_obs']['point']*100:+5.1f}% sh_pred_lp={v['sh_pred_lp']['point']*100:+5.1f}% sh_pred_v3={v['sh_pred_v3']['point']*100:+5.1f}%")

        print("--- Exact Within-Interval k-NN (k=5, 10% caliper) Matching (same interval & lag!) ---")
        kn = wi["within_interval_knn5_cal10pct"]
        for tk in ["BD", "SS"]:
            v = kn[tk]
            pl = v["pooled_equal_lag"]
            pi = v["per_interval_diff_v3"]
            print(f"  {tk:3s} (N_int={v['n_matched_intervals']:2d}, cov={v['mean_pair_coverage_within_10pct_caliper']*100:5.1f}%): "
                  f"pooled obs={pl['obs']:+8.0f} pred_lp={pl['pred_lp']:+8.0f} pred_v3={pl['pred_v3']:+8.0f} "
                  f"| ex_lp={pl['excess_lp']['point']:+8.0f} {np.round(pl['excess_lp']['ci95'],0).tolist()} "
                  f"| ex_v3={pl['excess_v3']['point']:+8.0f} {np.round(pl['excess_v3']['ci95'],0).tolist()} "
                  f"| tot_obs={pl['tot_obs']:+8.0f} tot_pred={pl['tot_pred_lp']:+8.0f} tot_ex={pl['tot_excess_lp']['point']:+8.0f} {np.round(pl['tot_excess_lp']['ci95'],0).tolist()} "
                  f"| per-int diff_v3={pi['point']:+8.0f} {np.round(pi['ci95'],0).tolist()} (Wilcoxon p={pi['wilcoxon_p']:.3g})")

        print("--- Individual Lag-by-Lag 40q |db| Matching (BD vs QQ) ---")
        for tau_k, lv in wi["per_lag_40q_db_BD_vs_QQ"].items():
            print(f"  tau={int(tau_k):4d}s: obs={lv['obs']:+9.0f} | ex_lp={lv['ex_lp']['point']:+9.0f} {np.round(lv['ex_lp']['ci95'],0).tolist()} | ex_v3={lv['ex_v3']['point']:+9.0f} {np.round(lv['ex_v3']['ci95'],0).tolist()}")
        print("--- Velocity |dv| (40q) & Joint (|db|, |dv|) (20q x 5q, env-scaled) Matching ---")
        for sname, sd in wi["dv_and_joint_db_dv_controls"].items():
            for ref in ["QQ", "ALL"]:
                v = sd[ref]
                print(f"  {sname:16s} ref={ref:3s} cov={v['cov']['point']*100:5.1f}% | obs={v['obs']['point']:+8.0f} pred_lp={v['pred_lp']['point']:+8.0f} pred_env={v['pred_env']['point']:+8.0f} "
                      f"| ex_lp={v['ex_lp']['point']:+8.0f} {np.round(v['ex_lp']['ci95'],0).tolist()} "
                      f"| ex_env={v['ex_env']['point']:+8.0f} {np.round(v['ex_env']['ci95'],0).tolist()}")

    out["compressible_F1_and_regime_controls"] = run_40q_stratified_and_F1(missions, zc=0.25)
    print("\n=== COMPRESSIBLE F1/rho0 & REGIME-STRATIFIED 40q |db| CONTROLS ===")
    for m, d in out["compressible_F1_and_regime_controls"]["compressible_F1_40q_db"].items():
        for ref in ["QQ", "ALL"]:
            v = d[ref]
            print(f"  {m:6s} F1 ref={ref:3s}: obs={v['obs']:+9.0f} | ex_lp={v['ex_lp']['point']:+9.0f} {np.round(v['ex_lp']['ci95'],0).tolist()} | ex_v3={v['ex_v3']['point']:+9.0f} {np.round(v['ex_v3']['ci95'],0).tolist()}")
    for sname, d in out["compressible_F1_and_regime_controls"]["regime_stratified_40q_db"].items():
        vq, va = d["QQ"], d["ALL"]
        print(f"  {sname:14s} (N={vq['n_intervals']:2d}): obs={vq['obs']:+8.0f} | QQ ex_v3={vq['ex_v3']['point']:+8.0f} {np.round(vq['ex_v3']['ci95'],0).tolist()} | ALL ex_v3={va['ex_v3']['point']:+8.0f} {np.round(va['ex_v3']['ci95'],0).tolist()}")

    out["psp_e1_lag_window_sweep"] = psp_e1_multi_lag_window_sweep()
    print("\n=== PSP E1 MULTI-LAG & MULTI-WINDOW SWEEP (Hernandez et al. 2021 check) ===")
    for bname, bd in out["psp_e1_lag_window_sweep"].items():
        print(f"  Band: {bname}")
        for wkey, wv in bd.items():
            print(f"    {wkey:14s} (N={wv['n']:3d}, pos_m={wv['n_pos_mean']:3d}): r(z6h,sin2)={wv['r_z6h_sin2']:+.3f} | "
                  f"pos_mean(z6h)={wv['r_pos_mean_z6h'][0]:+.3f}(p={wv['r_pos_mean_z6h'][1]:.2g}) "
                  f"pos_mean(zrad)={wv['r_pos_mean_zrad'][0]:+.3f} "
                  f"corr={wv['r_pos_mean_corr_z6h'][0]:+.3f} | "
                  f"pos_fit(z6h)={wv['r_pos_fit_z6h'][0]:+.3f} corr={wv['r_pos_fit_corr_z6h'][0]:+.3f}")

    out_path = os.path.join(SCRIPT_DIR, "within_interval_and_edge_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
