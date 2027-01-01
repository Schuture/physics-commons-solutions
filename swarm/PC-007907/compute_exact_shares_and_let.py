#!/usr/bin/env python3
"""
Equal-lag-averaged, pair-fraction-weighted & common-support matched-theta_vB
spatial decomposition (QQ / BD / SS) with 500-resample interval-bootstrap 95% CIs
across PSP E1, PSP Perihelion Super-Alfvenic, Solar Orbiter (0.33 & 0.57 au), and
Fast Alfvenic regimes (PC-007907).

Avoids both unnormalized cross-lag pooling biases:
  (a) lp-weighting geometry bias (sin(theta_vB) inflating BD share under uniform eps),
  (b) lag-scale bias (Y ~ tau overweighting tau_max by up to 33x over tau_min).
"""
import json
import os
import numpy as np
import pandas as pd

from psp_solo_analysis import (
    load_psp_spc_day, load_psp_spi_day, load_solo_day, analyze_rtn_interval
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def equal_lag_pair_weighted_shares(ps_list, zc=0.25, min_bin_cnt=300, n_boot=500, seed=7):
    """
    Compute equal-lag-averaged, pair-fraction-weighted shares:
        eps_k        = mean_tau( -0.5 * sum_i Y_k(i,tau) / sum_i lp_k(i,tau) * 1e6 )
        f_pair_k     = mean_tau( sum_i cnt_k(i,tau) / sum_i cnt_ALL(i,tau) )
        pw_share_k   = (f_pair_k * eps_k) / sum_{j in QQ,BD,SS} (f_pair_j * eps_j)
    and common-support matched-theta_vB ([15,90] deg, excluding singular [0,15] bin)
    equal-lag rates and pair-weighted shares with interval-bootstrap 95% CIs on every row.
    """
    lags = sorted(ps_list[0]["by_lag"].keys())

    def eval_subset(indices):
        # First compute pooled totals across all lags ONLY for reporting lp_frac & choosing common theta_vB bins
        pool_cnt = {mk: np.zeros(6) for mk in ["QQ", "BD", "SS", "ALL"]}
        pool_lp = {mk: 0.0 for mk in ["QQ", "BD", "SS", "ALL"]}
        pool_tot_cnt = {mk: 0 for mk in ["QQ", "BD", "SS", "ALL"]}
        for i in indices:
            s = ps_list[i][zc]
            for mk in ["QQ", "BD", "SS", "ALL"]:
                pool_cnt[mk] += s[mk]["th_cnt"]
                pool_lp[mk] += s[mk]["sum_lp"]
                pool_tot_cnt[mk] += s[mk]["cnt"]

        # Common-support theta_vB bins in [15, 90] deg (indices 1..5)
        common_all = np.array([False, True, True, True, True, True])
        for mk in ["QQ", "BD", "SS"]:
            common_all &= (pool_cnt[mk] >= min_bin_cnt)
        common_qbd = np.array([False, True, True, True, True, True]) & (pool_cnt["QQ"] >= min_bin_cnt) & (pool_cnt["BD"] >= min_bin_cnt)
        use_mask = common_all if common_all.any() else common_qbd
        w_common = np.where(use_mask, pool_cnt["ALL"].astype(float), 0.0)
        w_common = w_common / max(w_common.sum(), 1.0)

        # Evaluate per-lag rates and average equally across lags!
        lag_rates = {mk: {k: [] for k in ["cyl", "res", "noncol", "cyl_thM", "res_thM", "noncol_thM", "f_pair", "f_lp"]}
                     for mk in ["QQ", "BD", "SS", "ALL"]}
        th_bin_rates = {mk: {"cyl": [], "noncol": []} for mk in ["QQ", "BD", "SS", "ALL"]}

        for tau in lags:
            t_agg = {mk: {"Y": 0.0, "Yc": 0.0, "Yo": 0.0, "lp": 0.0, "cnt": 0,
                          "th_Y": np.zeros(6), "th_Yc": np.zeros(6), "th_Yo": np.zeros(6),
                          "th_lp": np.zeros(6), "th_cnt": np.zeros(6)}
                     for mk in ["QQ", "BD", "SS", "ALL"]}
            for i in indices:
                if tau not in ps_list[i]["by_lag"]:
                    continue
                s = ps_list[i]["by_lag"][tau][zc]
                for mk in ["QQ", "BD", "SS", "ALL"]:
                    d = t_agg[mk]
                    d["Y"] += s[mk]["sum_Y"]
                    d["Yc"] += s[mk]["sum_Y_col"]
                    d["Yo"] += s[mk]["sum_Y_orth"]
                    d["lp"] += s[mk]["sum_lp"]
                    d["cnt"] += s[mk]["cnt"]
                    d["th_Y"] += s[mk]["th_Y"]
                    d["th_Yc"] += s[mk]["th_Y_col"]
                    d["th_Yo"] += s[mk]["th_Y_orth"]
                    d["th_lp"] += s[mk]["th_lp"]
                    d["th_cnt"] += s[mk]["th_cnt"]

            all_cnt_t = max(t_agg["ALL"]["cnt"], 1)
            all_lp_t = max(t_agg["ALL"]["lp"], 1e-30)
            for mk in ["QQ", "BD", "SS", "ALL"]:
                d = t_agg[mk]
                lag_rates[mk]["f_pair"].append(d["cnt"] / all_cnt_t)
                lag_rates[mk]["f_lp"].append(d["lp"] / all_lp_t)
                if d["lp"] > 0 and d["cnt"] >= 10:
                    lag_rates[mk]["cyl"].append(-0.5 * d["Y"] / d["lp"] * 1e6)
                    lag_rates[mk]["res"].append(-0.5 * d["Yc"] / d["lp"] * 1e6)
                    lag_rates[mk]["noncol"].append(-0.5 * d["Yo"] / d["lp"] * 1e6)
                else:
                    lag_rates[mk]["cyl"].append(np.nan)
                    lag_rates[mk]["res"].append(np.nan)
                    lag_rates[mk]["noncol"].append(np.nan)

                # Per-lag bin rates for matched-theta_vB
                th_c = np.where(d["th_lp"] > 0, -0.5 * d["th_Y"] / np.maximum(d["th_lp"], 1e-30) * 1e6, np.nan)
                th_r = np.where(d["th_lp"] > 0, -0.5 * d["th_Yc"] / np.maximum(d["th_lp"], 1e-30) * 1e6, np.nan)
                th_n = np.where(d["th_lp"] > 0, -0.5 * d["th_Yo"] / np.maximum(d["th_lp"], 1e-30) * 1e6, np.nan)
                th_bin_rates[mk]["cyl"].append(th_c)
                th_bin_rates[mk]["noncol"].append(th_n)
                ok = use_mask & np.isfinite(th_n) & (d["th_cnt"] >= 15)
                if ok.any():
                    wk = w_common[ok] / max(w_common[ok].sum(), 1e-30)
                    lag_rates[mk]["cyl_thM"].append(float(np.sum(wk * th_c[ok])))
                    lag_rates[mk]["res_thM"].append(float(np.sum(wk * th_r[ok])))
                    lag_rates[mk]["noncol_thM"].append(float(np.sum(wk * th_n[ok])))
                else:
                    lag_rates[mk]["cyl_thM"].append(np.nan)
                    lag_rates[mk]["res_thM"].append(np.nan)
                    lag_rates[mk]["noncol_thM"].append(np.nan)

        out = {"common_bins_idx": np.where(use_mask)[0].tolist(), "lags_sec": lags}
        for mk in ["QQ", "BD", "SS", "ALL"]:
            lr = lag_rates[mk]
            def _nm(a):
                arr = np.asarray(a, dtype=float)
                return float(np.nanmean(arr)) if np.isfinite(arr).any() else np.nan
            th_c_eq = np.nanmean(np.vstack(th_bin_rates[mk]["cyl"]), axis=0)
            th_n_eq = np.nanmean(np.vstack(th_bin_rates[mk]["noncol"]), axis=0)
            out[mk] = dict(
                cnt=int(pool_tot_cnt[mk]),
                pair_frac=float(np.mean(lr["f_pair"])),
                lp_frac=float(np.mean(lr["f_lp"])),
                eps_cyl=_nm(lr["cyl"]),
                eps_res=_nm(lr["res"]),
                eps_noncol=_nm(lr["noncol"]),
                eps_cyl_common_thvB=_nm(lr["cyl_thM"]),
                eps_res_common_thvB=_nm(lr["res_thM"]),
                eps_noncol_common_thvB=_nm(lr["noncol_thM"]),
                th_eps_cyl=[float(x) if np.isfinite(x) else None for x in th_c_eq],
                th_eps_noncol=[float(x) if np.isfinite(x) else None for x in th_n_eq],
                th_cnt=pool_cnt[mk].astype(int).tolist(),
            )

        # Pair-fraction-weighted total and exact additive shares (summing identically to 1.0 across QQ+BD+SS!):
        # Under uniform eps_k == const, pw_share_k == pair_frac_k identically (zero sin(theta_vB) bias!).
        def _fill_pw_shares(field, out_key):
            contribs = {}
            for mk in ["QQ", "BD", "SS"]:
                v = out[mk][field]
                contribs[mk] = out[mk]["pair_frac"] * v if np.isfinite(v) else 0.0
            tot_pw = sum(contribs.values())
            out["ALL"][f"{field}_pw_total"] = float(tot_pw)
            for mk in ["QQ", "BD", "SS"]:
                out[mk][out_key] = float(contribs[mk] / tot_pw) if abs(tot_pw) > 1e-12 else np.nan
            out["ALL"][out_key] = 1.0

        _fill_pw_shares("eps_cyl", "pw_share_cyl")
        _fill_pw_shares("eps_noncol", "pw_share_noncol")
        _fill_pw_shares("eps_noncol_common_thvB", "thM_pw_share_noncol")
        _fill_pw_shares("eps_cyl_common_thvB", "thM_pw_share_cyl")

        q_n = out["QQ"]["eps_noncol_common_thvB"]
        b_n = out["BD"]["eps_noncol_common_thvB"]
        out["ratio_BD_over_QQ_noncol_thMatch"] = float(b_n / q_n) if (np.isfinite(q_n) and abs(q_n) > 1e-6) else np.nan
        return out

    N = len(ps_list)
    pt = eval_subset(range(N))
    rng = np.random.default_rng(seed)
    boot_keys = [
        "eps_cyl", "eps_res", "eps_noncol",
        "pw_share_cyl", "pw_share_noncol",
        "eps_cyl_common_thvB", "eps_noncol_common_thvB",
        "thM_pw_share_noncol",
    ]
    boot = {mk: {k: [] for k in boot_keys} for mk in ["QQ", "BD", "SS", "ALL"]}
    for _ in range(n_boot):
        bidx = rng.integers(0, N, size=N)
        br = eval_subset(bidx)
        for mk in ["QQ", "BD", "SS", "ALL"]:
            for k in boot_keys:
                boot[mk][k].append(br[mk].get(k, np.nan))
    for mk in ["QQ", "BD", "SS", "ALL"]:
        for k, vals in boot[mk].items():
            a = np.asarray(vals, dtype=float)
            a = a[np.isfinite(a)]
            pt[mk][f"{k}_ci95"] = [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) >= 20 else [None, None]
    return pt


def main():
    groups = {
        "PSP_E1_SPC": [],
        "PSP_PERI_SUPER_ALF": [],
        "SOLO_0p33au": [],
        "SOLO_0p57au": [],
        "SOLO_ALL": [],
        "REGIME_fast_Alfvenic": [],
    }

    # PSP E1
    lags_e1 = [18, 30, 51, 90, 150, 270, 450, 600]
    for d in [f"201811{i:02d}" for i in range(1, 11)]:
        df = load_psp_spc_day(d, dt_sec=3)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            m, ps = analyze_rtn_interval(sub, 3, "E1", f"E1_{d}_{h0}", lags_e1)
            if m is not None:
                groups["PSP_E1_SPC"].append(ps)
                if m["regime"] == "fast_Alfvenic":
                    groups["REGIME_fast_Alfvenic"].append(ps)

    # PSP Perihelion super-Alfvenic
    lags_p = [12, 21, 36, 60, 105, 180, 300]
    for d in ["20210428", "20210429", "20210430", "20211120", "20211121", "20211122", "20211123",
              "20220224", "20220225", "20220226", "20220227", "20230316", "20230317", "20230318", "20230319"]:
        df = load_psp_spi_day(d, dt_sec=3)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 4, 8, 12, 16, 20]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 4))]
            m, ps = analyze_rtn_interval(sub, 3, "PERI", f"P_{d}_{h0}", lags_p)
            if m is not None and m["MA"] >= 1.8 and m["Cn"] < 0.25:
                groups["PSP_PERI_SUPER_ALF"].append(ps)

    # SolO
    lags_s = [40, 80, 140, 240, 420, 720, 1200]
    for d in ["20220227", "20220228", "20220301", "20220302", "20220303", "20220304",
              "20220323", "20220324", "20220325", "20220326", "20220327", "20220328", "20220329"]:
        df = load_solo_day(d, dt_sec=4)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            m, ps = analyze_rtn_interval(sub, 4, "SOLO", f"S_{d}_{h0}", lags_s)
            if m is not None:
                groups["SOLO_ALL"].append(ps)
                groups["SOLO_0p33au" if m["r_au"] < 0.45 else "SOLO_0p57au"].append(ps)
                if m["regime"] == "fast_Alfvenic":
                    groups["REGIME_fast_Alfvenic"].append(ps)

    # Note: REGIME_fast_Alfvenic spans both E1 and SolO with different lag grids; filter to SolO fast_Alfvenic
    # (actually check how many fast_Alfvenic come from SolO vs E1 vs Peri!)
    # Re-collect REGIME_fast_Alfvenic cleanly using normalized lag index (all SolO fast intervals have same lags_s)
    solo_fast = []
    for d in ["20220227", "20220228", "20220301", "20220302", "20220303", "20220304",
              "20220323", "20220324", "20220325", "20220326", "20220327", "20220328", "20220329"]:
        df = load_solo_day(d, dt_sec=4)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            m, ps = analyze_rtn_interval(sub, 4, "SOLO", f"S_{d}_{h0}", lags_s)
            if m is not None and m["regime"] == "fast_Alfvenic":
                solo_fast.append(ps)
    groups["SOLO_FAST_ALF"] = solo_fast
    del groups["REGIME_fast_Alfvenic"]

    out = {}
    for gname, plist in groups.items():
        if not plist: continue
        out[gname] = {f"zc_{zc:.2f}": equal_lag_pair_weighted_shares(plist, zc=zc, min_bin_cnt=300, n_boot=500)
                      for zc in (0.15, 0.25, 0.50)}
        d = out[gname]["zc_0.25"]
        print(f"\n=== {gname} (N={len(plist)}, zc=0.25, common_bins={d['common_bins_idx']}) ===")
        sh_sum = sum(d[mk]["pw_share_noncol"] for mk in ["QQ", "BD", "SS"])
        print(f"  Verify sum(pw_share_noncol) = {sh_sum*100:.2f}% | pw_total_noncol={d['ALL']['eps_noncol_pw_total']:+.0f}")
        for mk in ["QQ", "BD", "SS", "ALL"]:
            v = d[mk]
            ci_e = [round(x, 0) if x is not None else None for x in v["eps_noncol_ci95"]]
            ci_t = [round(x, 0) if x is not None else None for x in v["eps_noncol_common_thvB_ci95"]]
            ci_s = [round(x*100, 1) if x is not None else None for x in v["pw_share_noncol_ci95"]]
            ci_st = [round(x*100, 1) if x is not None else None for x in v["thM_pw_share_noncol_ci95"]]
            print(f"  {mk:3s} f_pair={v['pair_frac']:.3f} f_lp={v['lp_frac']:.3f} | "
                  f"cyl={v['eps_cyl']:+8.0f} | res={v['eps_res']:+8.0f} | "
                  f"noncol={v['eps_noncol']:+8.0f} CI={ci_e} | "
                  f"thM={v['eps_noncol_common_thvB']:+8.0f} CI={ci_t} | "
                  f"pw_sh={v['pw_share_noncol']*100:+5.1f}% CI={ci_s} | "
                  f"thM_sh={v['thM_pw_share_noncol']*100:+5.1f}% CI={ci_st}")

    with open(os.path.join(OUT_DIR, "exact_shares_common_th.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
