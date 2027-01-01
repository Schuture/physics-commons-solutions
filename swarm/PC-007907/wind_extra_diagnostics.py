#!/usr/bin/env python3
"""
Supplementary Wind 1 au diagnostics (PC-007907):
  1. Equal-lag-averaged, pair-fraction-weighted & common-support matched-theta_vB
     decomposition of eps_tot, eps_res, and eps_noncol across QQ / BD / SS for
     z_c in {0.15, 0.25, 0.50} with 500-resample interval bootstrap 95% CIs on every row.
  2. Lag-range convergence (short 120-480s, Bourouaine 300-1800s, long 600-3600s).
  3. Perpendicular magnetic skewness skew_b_perp vs eps_col_rinf & eps_cyl_e_rinf,
     plus 10,000-draw 11-interval subsample test of Bourouaine (2026) Table 1.
  4. Wind 3DP -6s timestamp-alignment sensitivity audit (known 2-spin 3DP lag vs MFI Epoch3).
"""
import json
import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from wind_analysis import MU0, MP, load_wind_day, classify_interval

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
INERTIAL_LAGS = [300, 480, 600, 900, 1200, 1800]


def _empty_b():
    return {"Y": 0.0, "Yc": 0.0, "Yo": 0.0, "lp": 0.0, "cnt": 0,
            "th_Y": np.zeros(6), "th_Yc": np.zeros(6), "th_Yo": np.zeros(6),
            "th_lp": np.zeros(6), "th_cnt": np.zeros(6)}


def compute_extra_for_interval(meta, lags_sec, z_crits=(0.15, 0.25, 0.50), dt_sec=10):
    d = meta["df"]
    B = d[["Bx", "By", "Bz"]].values
    V = d[["Vx", "Vy", "Vz"]].values
    n = d["n"].values
    z_arr = meta["z_arr"]
    n0 = meta["n0"]
    conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
    b = B * conv
    V0_vec = np.mean(V, axis=0)
    V0_mag = float(np.linalg.norm(V0_vec))
    sigma_out = meta["sigma_out"]
    th_edges = np.array([0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.1])

    pair = {zc: {mk: _empty_b() for mk in ["QQ", "BD", "SS", "ALL"]} for zc in z_crits}
    pair["by_lag"] = {}
    skew_perp_vals = []
    lag_eps = {}

    for tau in lags_sec:
        step = int(round(tau / dt_sec))
        if step <= 0 or step >= len(B) // 2:
            continue
        ell_vec = -V0_vec * tau
        ell_mag = V0_mag * tau
        dV = V[step:] - V[:-step]
        db = b[step:] - b[:-step]
        B_mid = 0.5 * (B[step:] + B[:-step])
        B_mid_mag = np.linalg.norm(B_mid, axis=1)
        vb = B_mid_mag > 1e-6
        e_B = np.zeros_like(B_mid)
        e_B[vb] = B_mid[vb] / B_mid_mag[vb, None]

        l_par = e_B @ ell_vec
        lp_vec = ell_vec[None, :] - l_par[:, None] * e_B
        lp_mag = np.linalg.norm(lp_vec, axis=1)
        vlp = vb & (lp_mag > 1e-3 * ell_mag)
        e_lp = np.zeros_like(lp_vec)
        e_lp[vlp] = lp_vec[vlp] / lp_mag[vlp, None]
        th_loc = np.degrees(np.arcsin(np.clip(lp_mag / ell_mag, 0.0, 1.0)))

        # Theorem 2B exact orthogonal decomposition directly from dv, db
        db2 = np.sum(db**2, axis=1)
        dv2 = np.sum(dV**2, axis=1)
        dvdb = np.sum(dV * db, axis=1)
        Y_res = ((dvdb / (db2 + 1e-30)) * (dv2 - db2))[:, None] * db
        dv_orth = dV - (dvdb / (db2 + 1e-30))[:, None] * db
        Y_noncol = (dv2 + db2)[:, None] * dv_orth
        Y_tot = Y_res + Y_noncol

        def proj_ce(vec):
            vp = vec - np.sum(vec * e_B, axis=1)[:, None] * e_B
            return np.sum(vp * e_lp, axis=1)

        Yt_ce = proj_ce(Y_tot)
        Yr_ce = proj_ce(Y_res)
        Yn_ce = proj_ce(Y_noncol)

        db_p = db - np.sum(db * e_B, axis=1)[:, None] * e_B
        sk_p = float(np.mean((-sigma_out) * np.sum(db_p[vlp] * e_lp[vlp], axis=1) * db2[vlp]))
        if 280 <= tau <= 1850:
            skew_perp_vals.append(sk_p)

        lp_m = float(np.mean(lp_mag[vlp]))
        lag_eps[int(tau)] = dict(
            tot=float(-0.5 * np.mean(Yt_ce[vlp]) / lp_m * 1e6),
            res=float(-0.5 * np.mean(Yr_ce[vlp]) / lp_m * 1e6),
            noncol=float(-0.5 * np.mean(Yn_ce[vlp]) / lp_m * 1e6),
        )

        if int(tau) in INERTIAL_LAGS:
            th_b = np.clip(np.digitize(th_loc, th_edges) - 1, 0, 5)
            tk = int(tau)
            pair["by_lag"][tk] = {zc: {mk: _empty_b() for mk in ["QQ", "BD", "SS", "ALL"]} for zc in z_crits}
            for zc in z_crits:
                s1 = z_arr[:-step] > zc
                s2 = z_arr[step:] > zc
                for mk, m in [("QQ", vlp & (~s1) & (~s2)), ("BD", vlp & (s1 ^ s2)), ("SS", vlp & s1 & s2), ("ALL", vlp)]:
                    if not np.any(m):
                        continue
                    for st in (pair[zc][mk], pair["by_lag"][tk][zc][mk]):
                        st["Y"] += float(np.sum(Yt_ce[m]))
                        st["Yc"] += float(np.sum(Yr_ce[m]))
                        st["Yo"] += float(np.sum(Yn_ce[m]))
                        st["lp"] += float(np.sum(lp_mag[m]))
                        st["cnt"] += int(np.sum(m))
                        for bi in range(6):
                            mb = m & (th_b == bi)
                            if np.any(mb):
                                st["th_Y"][bi] += float(np.sum(Yt_ce[mb]))
                                st["th_Yc"][bi] += float(np.sum(Yr_ce[mb]))
                                st["th_Yo"][bi] += float(np.sum(Yn_ce[mb]))
                                st["th_lp"][bi] += float(np.sum(lp_mag[mb]))
                                st["th_cnt"][bi] += int(np.sum(mb))
    return pair, float(np.mean(skew_perp_vals)), lag_eps


def agg_equal_lag_wind(per_int_pairs, zc, n_boot=500, seed=123, min_bin_cnt=200):
    N_int = len(per_int_pairs)

    def aggregate(indices):
        pool_cnt = {mk: np.zeros(6) for mk in ["QQ", "BD", "SS", "ALL"]}
        pool_tot_cnt = {mk: 0 for mk in ["QQ", "BD", "SS", "ALL"]}
        for idx in indices:
            p = per_int_pairs[idx][1][zc]
            for mk in ["QQ", "BD", "SS", "ALL"]:
                pool_cnt[mk] += p[mk]["th_cnt"]
                pool_tot_cnt[mk] += p[mk]["cnt"]

        # Common-support bins in [15, 90] deg (indices 1..5)
        common_all = np.array([False, True, True, True, True, True])
        for mk in ["QQ", "BD", "SS"]:
            common_all &= (pool_cnt[mk] >= min_bin_cnt)
        common_qbd = np.array([False, True, True, True, True, True]) & (pool_cnt["QQ"] >= min_bin_cnt) & (pool_cnt["BD"] >= min_bin_cnt)
        use_mask = common_all if common_all.any() else common_qbd
        w_common = np.where(use_mask, pool_cnt["ALL"].astype(float), 0.0)
        w_common = w_common / max(w_common.sum(), 1.0)

        lr = {mk: {k: [] for k in ["tot", "res", "noncol", "tot_thM", "res_thM", "noncol_thM", "f_pair", "f_lp"]}
              for mk in ["QQ", "BD", "SS", "ALL"]}

        for tau in INERTIAL_LAGS:
            t_agg = {mk: _empty_b() for mk in ["QQ", "BD", "SS", "ALL"]}
            for idx in indices:
                p = per_int_pairs[idx][1]["by_lag"][tau][zc]
                for mk in ["QQ", "BD", "SS", "ALL"]:
                    d = t_agg[mk]
                    for k in ["Y", "Yc", "Yo", "lp", "cnt"]:
                        d[k] += p[mk][k]
                    for k in ["th_Y", "th_Yc", "th_Yo", "th_lp", "th_cnt"]:
                        d[k] += p[mk][k]
            all_cnt = max(t_agg["ALL"]["cnt"], 1)
            all_lp = max(t_agg["ALL"]["lp"], 1e-30)
            for mk in ["QQ", "BD", "SS", "ALL"]:
                d = t_agg[mk]
                lr[mk]["f_pair"].append(d["cnt"] / all_cnt)
                lr[mk]["f_lp"].append(d["lp"] / all_lp)
                if d["lp"] > 0 and d["cnt"] >= 10:
                    lr[mk]["tot"].append(-0.5 * d["Y"] / d["lp"] * 1e6)
                    lr[mk]["res"].append(-0.5 * d["Yc"] / d["lp"] * 1e6)
                    lr[mk]["noncol"].append(-0.5 * d["Yo"] / d["lp"] * 1e6)
                else:
                    lr[mk]["tot"].append(np.nan)
                    lr[mk]["res"].append(np.nan)
                    lr[mk]["noncol"].append(np.nan)
                th_y = np.where(d["th_lp"] > 0, -0.5 * d["th_Y"] / np.maximum(d["th_lp"], 1e-30) * 1e6, np.nan)
                th_yc = np.where(d["th_lp"] > 0, -0.5 * d["th_Yc"] / np.maximum(d["th_lp"], 1e-30) * 1e6, np.nan)
                th_yo = np.where(d["th_lp"] > 0, -0.5 * d["th_Yo"] / np.maximum(d["th_lp"], 1e-30) * 1e6, np.nan)
                ok = use_mask & np.isfinite(th_yo) & (d["th_cnt"] >= 15)
                if ok.any():
                    wk = w_common[ok] / max(w_common[ok].sum(), 1e-30)
                    lr[mk]["tot_thM"].append(float(np.sum(wk * th_y[ok])))
                    lr[mk]["res_thM"].append(float(np.sum(wk * th_yc[ok])))
                    lr[mk]["noncol_thM"].append(float(np.sum(wk * th_yo[ok])))
                else:
                    lr[mk]["tot_thM"].append(np.nan)
                    lr[mk]["res_thM"].append(np.nan)
                    lr[mk]["noncol_thM"].append(np.nan)

        res = {"common_bins_idx": np.where(use_mask)[0].tolist()}
        for mk in ["QQ", "BD", "SS", "ALL"]:
            def _nm(a):
                arr = np.asarray(a, dtype=float)
                return float(np.nanmean(arr)) if np.isfinite(arr).any() else np.nan
            res[mk] = dict(
                cnt=int(pool_tot_cnt[mk]),
                pair_frac=float(np.mean(lr[mk]["f_pair"])),
                lp_frac=float(np.mean(lr[mk]["f_lp"])),
                eps_tot=_nm(lr[mk]["tot"]),
                eps_res=_nm(lr[mk]["res"]),
                eps_noncol=_nm(lr[mk]["noncol"]),
                eps_tot_thMatch=_nm(lr[mk]["tot_thM"]),
                eps_res_thMatch=_nm(lr[mk]["res_thM"]),
                eps_noncol_thMatch=_nm(lr[mk]["noncol_thM"]),
            )

        for field, out_k in [
            ("eps_tot", "pw_share_tot"),
            ("eps_noncol", "pw_share_noncol"),
            ("eps_noncol_thMatch", "thM_pw_share_noncol"),
        ]:
            contribs = {mk: (res[mk]["pair_frac"] * res[mk][field] if np.isfinite(res[mk][field]) else 0.0)
                        for mk in ["QQ", "BD", "SS"]}
            tot_pw = sum(contribs.values())
            res["ALL"][f"{field}_pw_total"] = float(tot_pw)
            for mk in ["QQ", "BD", "SS"]:
                res[mk][out_k] = float(contribs[mk] / tot_pw) if abs(tot_pw) > 1e-12 else np.nan
            res["ALL"][out_k] = 1.0
        return res

    pt = aggregate(range(N_int))
    rng = np.random.default_rng(seed)
    bkeys = ["eps_tot", "eps_res", "eps_noncol", "eps_tot_thMatch", "eps_noncol_thMatch",
             "pw_share_tot", "pw_share_noncol", "thM_pw_share_noncol"]
    b_samples = {mk: {k: [] for k in bkeys} for mk in ["QQ", "BD", "SS", "ALL"]}
    for _ in range(n_boot):
        bidx = rng.integers(0, N_int, size=N_int)
        br = aggregate(bidx)
        for mk in ["QQ", "BD", "SS", "ALL"]:
            for k in bkeys:
                b_samples[mk][k].append(br[mk].get(k, np.nan))
    for mk in ["QQ", "BD", "SS", "ALL"]:
        for k, arr in b_samples[mk].items():
            a = np.asarray(arr, dtype=float)
            a = a[np.isfinite(a)]
            pt[mk][f"{k}_ci95"] = [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) > 10 else [None, None]
    return pt


def main():
    df_w = pd.read_csv(os.path.join(OUT_DIR, "wind_intervals_summary.csv"))
    lags = [120, 180, 240, 300, 480, 600, 900, 1200, 1800, 2400, 3600]
    day_cache = {}
    per_int_pairs = []
    skew_p_list = []
    lag_bands = {"short_120_480s": [], "mid_300_1800s": [], "long_600_3600s": []}

    for _, row in df_w.iterrows():
        d_str = str(int(row["date"]))
        h0 = int(row["h0"])
        if d_str not in day_cache:
            day_cache[d_str] = load_wind_day(d_str, dt_sec=10)
        dfd = day_cache[d_str]
        t0 = dfd.index[0].floor("D") + pd.Timedelta(hours=h0)
        sub = dfd.loc[(dfd.index >= t0) & (dfd.index < t0 + pd.Timedelta(hours=8))]
        meta = classify_interval(sub, strict=True)
        if meta is None:
            continue
        pair, sk_p, leps = compute_extra_for_interval(meta, lags)
        per_int_pairs.append((row["cls"], pair))
        skew_p_list.append((row["id"], row["cls"], sk_p, row["eps_col_rinf"], row["eps_orth_rinf"], row["eps_cyl_e_rinf"], row["eps_cyl_e_r0p2"]))
        for bname, tset in [("short_120_480s", [120, 180, 240, 300, 480]),
                            ("mid_300_1800s", [300, 480, 600, 900, 1200, 1800]),
                            ("long_600_3600s", [600, 900, 1200, 1800, 2400, 3600])]:
            vals = [leps[t] for t in tset if t in leps]
            lag_bands[bname].append(dict(
                cls=row["cls"],
                tot=float(np.mean([v["tot"] for v in vals])),
                res=float(np.mean([v["res"] for v in vals])),
                noncol=float(np.mean([v["noncol"] for v in vals])),
            ))

    # 1. Skew_b_perp correlation check
    df_sk = pd.DataFrame(skew_p_list, columns=["id", "cls", "skew_b_perp", "eps_col_rinf", "eps_orth_rinf", "eps_cyl_e_rinf", "eps_cyl_e_r0p2"])
    r_p_col, p_p_col = pearsonr(df_sk["skew_b_perp"], df_sk["eps_col_rinf"])
    r_s_col, p_s_col = spearmanr(df_sk["skew_b_perp"], df_sk["eps_col_rinf"])
    r_p_tot, p_p_tot = pearsonr(df_sk["skew_b_perp"], df_sk["eps_cyl_e_rinf"])
    r_s_tot, p_s_tot = spearmanr(df_sk["skew_b_perp"], df_sk["eps_cyl_e_rinf"])
    r_s_orth, p_s_orth = spearmanr(df_sk["skew_b_perp"], df_sk["eps_orth_rinf"])

    # 2. Equal-lag pair-fraction-weighted & matched-theta_vB decomposition + CIs across z_c
    z_decomp = {f"zc_{zc:.2f}": agg_equal_lag_wind(per_int_pairs, zc=zc, n_boot=500, seed=123)
                for zc in (0.15, 0.25, 0.50)}

    # 3. Lag-range convergence summary
    lag_conv = {}
    for bname, rows in lag_bands.items():
        dfb = pd.DataFrame(rows)
        lag_conv[bname] = {}
        for grp in ["NSB", "SB", "MIXED"]:
            s = dfb if grp == "MIXED" else dfb[dfb["cls"] == grp]
            lag_conv[bname][grp] = dict(
                n=len(s),
                tot=float(s["tot"].mean()), res=float(s["res"].mean()), noncol=float(s["noncol"].mean()),
                tot_med=float(s["tot"].median()), noncol_med=float(s["noncol"].median()),
            )

    # 4. Bourouaine 11-interval Monte Carlo subsample audit on SB (N=42)
    rng = np.random.default_rng(123)
    sb_df = df_w[df_w["cls"] == "SB"]
    mc = {}
    for col in ["eps_cyl_e_r0p2", "eps_cyl_l_r0p2", "eps_col_r0p2", "eps_orth_r0p2", "eps_out_g_r0p2", "eps_out_loc_r0p2"]:
        vals = sb_df[col].dropna().values
        draws = np.array([rng.choice(vals, size=11, replace=False).mean() for _ in range(10000)])
        mc[col] = dict(
            n_total=len(vals),
            frac_neg_intervals=float(np.mean(vals < 0)),
            median_interval=float(np.median(vals)),
            mean_all=float(np.mean(vals)),
            P_11draw_mean_neg=float(np.mean(draws < 0)),
            P_11draw_mean_le_m1800=float(np.mean(draws <= -1800.0)),
            p05_11draw=float(np.percentile(draws, 5)),
            p50_11draw=float(np.percentile(draws, 50)),
            p95_11draw=float(np.percentile(draws, 95)),
        )

    # 5. Wind 3DP -6s timestamp-alignment sensitivity check (known 2-spin 3DP lag relative to MFI Epoch3)
    day_cache_m6 = {}
    pairs_m6 = []
    int_eps_m6 = {"tot": [], "res": [], "noncol": []}
    for _, row in df_w.iterrows():
        d_str = str(int(row["date"]))
        h0 = int(row["h0"])
        if d_str not in day_cache_m6:
            day_cache_m6[d_str] = load_wind_day(d_str, dt_sec=10, shift_3dp_sec=-6.0)
        dfd = day_cache_m6[d_str]
        t0 = dfd.index[0].floor("D") + pd.Timedelta(hours=h0)
        sub = dfd.loc[(dfd.index >= t0) & (dfd.index < t0 + pd.Timedelta(hours=8))]
        meta = classify_interval(sub, strict=False, skip_cuts=True)
        if meta is None:
            continue
        pair_m6, _, leps_m6 = compute_extra_for_interval(meta, INERTIAL_LAGS, z_crits=(0.25,))
        pairs_m6.append((row["cls"], pair_m6))
        int_eps_m6["tot"].append(float(np.mean([leps_m6[t]["tot"] for t in INERTIAL_LAGS])))
        int_eps_m6["res"].append(float(np.mean([leps_m6[t]["res"] for t in INERTIAL_LAGS])))
        int_eps_m6["noncol"].append(float(np.mean([leps_m6[t]["noncol"] for t in INERTIAL_LAGS])))
    z25_m6 = agg_equal_lag_wind(pairs_m6, zc=0.25, n_boot=200, seed=123)
    nom_nc = float(df_w["eps_orth_rinf"].mean())
    m6_nc = float(np.mean(int_eps_m6["noncol"]))
    nom_bd_sh = z_decomp["zc_0.25"]["BD"]["pw_share_noncol"]
    m6_bd_sh = z25_m6["BD"]["pw_share_noncol"]
    wind_3dp_m6 = dict(
        n_intervals=len(pairs_m6),
        nominal_0s=dict(
            MIXED_eps_tot=float(df_w["eps_cyl_e_rinf"].mean()),
            MIXED_eps_res=float(df_w["eps_col_rinf"].mean()),
            MIXED_eps_noncol=nom_nc,
            BD_pw_share_noncol=nom_bd_sh,
            BD_thM_pw_share_noncol=z_decomp["zc_0.25"]["BD"]["thM_pw_share_noncol"],
        ),
        shifted_m6s=dict(
            MIXED_eps_tot=float(np.mean(int_eps_m6["tot"])),
            MIXED_eps_res=float(np.mean(int_eps_m6["res"])),
            MIXED_eps_noncol=m6_nc,
            BD_pw_share_noncol=m6_bd_sh,
            BD_thM_pw_share_noncol=z25_m6["BD"]["thM_pw_share_noncol"],
        ),
        rel_diff_eps_noncol_pct=float(100.0 * (m6_nc - nom_nc) / abs(nom_nc)),
        abs_diff_BD_share_pct_pts=float(100.0 * (m6_bd_sh - nom_bd_sh)),
    )

    out = dict(
        skew_b_perp_corr=dict(
            N=len(df_sk),
            pearson_vs_eps_col=[float(r_p_col), float(p_p_col)],
            spearman_vs_eps_col=[float(r_s_col), float(p_s_col)],
            pearson_vs_eps_tot=[float(r_p_tot), float(p_p_tot)],
            spearman_vs_eps_tot=[float(r_s_tot), float(p_s_tot)],
            spearman_vs_eps_orth=[float(r_s_orth), float(p_s_orth)],
        ),
        z_threshold_spatial_decomp=z_decomp,
        lag_range_convergence=lag_conv,
        bourouaine_11interval_mc_audit=mc,
        wind_3dp_minus6s_sensitivity=wind_3dp_m6,
    )
    with open(os.path.join(OUT_DIR, "wind_extra_results.json"), "w") as f:
        json.dump(out, f, indent=2)

    print("=== Wind Equal-Lag Pair-Weighted Spatial Decomp (zc=0.25) ===")
    for mk in ["QQ", "BD", "SS", "ALL"]:
        v = z_decomp["zc_0.25"][mk]
        print(f"  {mk:3s} f_pair={v['pair_frac']:.3f} f_lp={v['lp_frac']:.3f} | "
              f"tot={v['eps_tot']:+7.1f} | res={v['eps_res']:+7.1f} | "
              f"noncol={v['eps_noncol']:+7.1f} CI={np.round(v['eps_noncol_ci95'],1).tolist()} | "
              f"thM={v['eps_noncol_thMatch']:+7.1f} CI={np.round(v['eps_noncol_thMatch_ci95'],1).tolist()} | "
              f"pw_sh={v['pw_share_noncol']*100:+5.1f}% CI={np.round(np.array(v['pw_share_noncol_ci95'])*100,1).tolist()} | "
              f"thM_sh={v['thM_pw_share_noncol']*100:+5.1f}% CI={np.round(np.array(v['thM_pw_share_noncol_ci95'])*100,1).tolist()}")
    print("\n=== Wind 3DP -6s Alignment Sensitivity ===")
    print(json.dumps(wind_3dp_m6, indent=2))


if __name__ == "__main__":
    main()
