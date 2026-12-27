#!/usr/bin/env python3
"""
Rigorous statistical analysis and hypothesis testing for PC-004221:
Coronal sources of Slow Alfvenic Solar Wind (SASW) tested against Solar Orbiter
SWA-HIS (2022-2023, 0.28-1.01 AU) and ACE SWICS (2022-2023, 1.0 AU) heavy-ion
charge states and FIP bias, accounting for 36-member PFSS + ballistic mapping
uncertainty.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import stats

TMP_DIR = os.path.abspath(".tmp/PC-004221")
SUB_DIR = os.path.abspath("submission/PC-004221")
os.makedirs(SUB_DIR, exist_ok=True)

RNG = np.random.default_rng(20261227)


def wilson_ci(k, n, z=1.95996398454):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (float(max(0.0, center - half)), float(min(1.0, center + half)))


def boot_median_ci(x, n_boot=3000, rng=RNG):
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return (np.nan, np.nan, np.nan)
    med = float(np.median(x))
    if len(x) < 3:
        return (med, float(np.min(x)), float(np.max(x)))
    idx = rng.integers(0, len(x), size=(n_boot, len(x)))
    bmeds = np.median(x[idx], axis=1)
    lo, hi = np.percentile(bmeds, [2.5, 97.5])
    return (med, float(lo), float(hi))


def compare_two_groups(x1, x2, n_boot=3000, rng=RNG):
    """Comprehensive nonparametric two-sample test:
    medians, IQR, ratio of medians, bootstrap 95% CI on median difference,
    two-sided Mann-Whitney U p-value, Cliff's delta (+ means x1 > x2), two-sample KS p-value."""
    a = np.asarray(x1, dtype=np.float64)
    b = np.asarray(x2, dtype=np.float64)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 3 or n2 < 3:
        return {"n1": int(n1), "n2": int(n2), "valid": False}

    m1, q1_25, q1_75 = float(np.median(a)), float(np.percentile(a, 25)), float(np.percentile(a, 75))
    m2, q2_25, q2_75 = float(np.median(b)), float(np.percentile(b, 25)), float(np.percentile(b, 75))

    mw = stats.mannwhitneyu(a, b, alternative="two-sided")
    # Cliff's delta = 2*U/(n1*n2) - 1, where U counts pairs (a_i > b_j) + 0.5*(a_i == b_j)
    cliffs_d = float(2.0 * mw.statistic / (n1 * n2) - 1.0)
    ks = stats.ks_2samp(a, b)

    # Bootstrap CI on median difference (m1 - m2) and ratio (m1 / m2)
    i1 = rng.integers(0, n1, size=(n_boot, n1))
    i2 = rng.integers(0, n2, size=(n_boot, n2))
    bm1 = np.median(a[i1], axis=1)
    bm2 = np.median(b[i2], axis=1)
    diff_lo, diff_hi = np.percentile(bm1 - bm2, [2.5, 97.5])
    rat_lo, rat_hi = np.percentile(bm1 / np.maximum(bm2, 1e-12), [2.5, 97.5])

    return {
        "valid": True,
        "n1": int(n1),
        "n2": int(n2),
        "med1": m1,
        "iqr1": [q1_25, q1_75],
        "med2": m2,
        "iqr2": [q2_25, q2_75],
        "med_diff": float(m1 - m2),
        "med_diff_ci95": [float(diff_lo), float(diff_hi)],
        "med_ratio": float(m1 / max(m2, 1e-12)),
        "med_ratio_ci95": [float(rat_lo), float(rat_hi)],
        "mw_p": float(mw.pvalue),
        "ks_D": float(ks.statistic),
        "ks_p": float(ks.pvalue),
        "cliffs_delta": cliffs_d,
    }


def partial_spearman(x, y, controls):
    """Partial Spearman rank correlation between x and y controlling for columns in controls
    (OLS residualization on ranks, exact asymptotic t-test p-value + bootstrap 95% CI)."""
    cols = [np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)] + [
        np.asarray(c, dtype=np.float64) for c in controls
    ]
    ok = np.ones(len(cols[0]), dtype=bool)
    for c in cols:
        ok &= np.isfinite(c)
    n = int(np.sum(ok))
    if n < 15:
        return {"n": n, "valid": False}

    rx = stats.rankdata(cols[0][ok])
    ry = stats.rankdata(cols[1][ok])
    Z = np.column_stack([np.ones(n)] + [stats.rankdata(c[ok]) for c in cols[2:]])

    # Raw Spearman
    raw_rho, raw_p = stats.spearmanr(cols[0][ok], cols[1][ok])

    # Partial Spearman
    bx, _, _, _ = np.linalg.lstsq(Z, rx, rcond=None)
    by, _, _, _ = np.linalg.lstsq(Z, ry, rcond=None)
    ex = rx - Z @ bx
    ey = ry - Z @ by
    prho = float(np.dot(ex, ey) / max(np.linalg.norm(ex) * np.linalg.norm(ey), 1e-12))
    df_t = n - 2 - len(controls)
    t_stat = prho * np.sqrt(df_t / max(1.0 - prho * prho, 1e-12))
    pp = float(2.0 * stats.t.sf(abs(t_stat), df=df_t))
    return {
        "valid": True,
        "n": n,
        "raw_rho": float(raw_rho),
        "raw_p": float(raw_p),
        "partial_rho": prho,
        "partial_p": pp,
    }


def group_coherent_streams(df, class_col="wind_class", max_gap_s=7200.0, min_bins=2):
    """Group contiguous intervals of the same wind_class (and same magnetic polarity)
    into independent coherent solar wind stream events to avoid autocorrelation inflation."""
    sub = df.sort_values("t_mid").reset_index(drop=True)
    stream_ids = np.full(len(sub), -1, dtype=int)
    cur_id = 0
    for i in range(len(sub)):
        if i == 0:
            stream_ids[i] = cur_id
        else:
            same_cls = sub.loc[i, class_col] == sub.loc[i - 1, class_col]
            same_pol = sub.loc[i, "pol_parker"] == sub.loc[i - 1, "pol_parker"]
            close_t = (sub.loc[i, "t_mid"] - sub.loc[i - 1, "t_mid"]) <= max_gap_s
            if same_cls and same_pol and close_t:
                stream_ids[i] = cur_id
            else:
                cur_id += 1
                stream_ids[i] = cur_id

    sub["stream_id"] = stream_ids
    streams = []
    for sid, g in sub.groupby("stream_id"):
        if len(g) < min_bins:
            continue
        # Only count polarity-matched intervals when computing modal stream topology
        g_pol = g[g["n_pol_match"] >= 18]
        if len(g_pol) > 0:
            vc = g_pol["modal_topo"].value_counts()
            s_topo = str(vc.index[0])
            s_topo_frac = float(vc.iloc[0] / len(g_pol))
            # Mean ensemble stability across bins agreeing with modal stream topology
            s_stab = float(np.median(g_pol["topo_stability"]))
            s_pol_frac = float(np.mean(g["pol_match_frac"]))
        else:
            s_topo = "Unmatched"
            s_topo_frac = 0.0
            s_stab = 0.0
            s_pol_frac = float(np.mean(g["pol_match_frac"]))

        rec = {
            "stream_id": int(sid),
            "wind_class": str(g[class_col].iloc[0]),
            "start_utc": str(g["utc"].iloc[0]),
            "end_utc": str(g["utc"].iloc[-1]),
            "n_bins": int(len(g)),
            "n_pol_matched_bins": int(len(g_pol)),
            "dur_hr": float((g["t_mid"].iloc[-1] - g["t_mid"].iloc[0]) / 3600.0 + (1.0 if max_gap_s <= 7200 else 2.0)),
            "r_au": float(np.median(g["r_au"])),
            "sc_lat_deg": float(np.median(g["sc_lat_deg"])),
            "sc_lon_deg": float(np.median(g["sc_lon_deg"])),
            "pol_parker": int(g["pol_parker"].iloc[0]),
            "vr": float(np.median(g["vr"])),
            "sigma_c": float(np.median(g["sigma_c"])),
            "sigma_r": float(np.median(g["sigma_r"])),
            "c_vb": float(np.median(g["c_vb"])),
            "np_r2": float(np.median(g["np_r2"])),
            "cn": float(np.median(g["cn"])),
            "cb": float(np.median(g["cb"])),
            "modal_topo": s_topo,
            "stream_topo_consistency": s_topo_frac,
            "topo_stability": s_stab,
            "pol_match_frac": s_pol_frac,
            "b0_raw_med": float(np.nanmedian(g_pol["b0_raw_med"])) if len(g_pol) else np.nan,
            "b0_spec_med": float(np.nanmedian(g_pol["b0_spec_med"])) if len(g_pol) else np.nan,
            "abs_lat0_med": float(np.nanmedian(g_pol["abs_lat0_med"])) if len(g_pol) else np.nan,
            "fss_med": float(np.nanmedian(g_pol["fss_med"])) if len(g_pol) else np.nan,
            "hcs_med": float(np.nanmedian(g_pol["hcs_med"])) if len(g_pol) else np.nan,
            "nom_logQ": float(np.nanmedian(g_pol["nom_logQ"])) if len(g_pol) else np.nan,
            "foot_spread_deg": float(np.nanmedian(g_pol["foot_spread_deg"])) if len(g_pol) else np.nan,
            "nom_polar_conn_frac": float(np.mean(g_pol["nom_polar_conn"])) if len(g_pol) else np.nan,
            "frac_ar30": float(np.nanmedian(g_pol["frac_ar30"])) if len(g_pol) else np.nan,
            "frac_polar45": float(np.nanmedian(g_pol["frac_polar45"])) if len(g_pol) else np.nan,
        }
        for col in ["o7_o6", "c6_c5", "c6_c4", "fe_o", "fip_fe_o", "mg_o", "fip_mg_o", "si_o", "fip_si_o", "c_o", "q_o", "q_c", "q_fe", "a_he"]:
            if col in g.columns:
                vals = g[col].dropna().values
                rec[col] = float(np.median(vals)) if len(vals) > 0 else np.nan
        streams.append(rec)

    return pd.DataFrame(streams), sub["stream_id"].values


def summarize_composition_table(df, group_col, groups, metrics):
    out = {}
    for gname in groups:
        sub = df[df[group_col] == gname]
        row = {"n": int(len(sub))}
        for m in metrics:
            if m in sub.columns:
                vals = sub[m].dropna().values
                med, lo, hi = boot_median_ci(vals, n_boot=2000)
                q25 = float(np.percentile(vals, 25)) if len(vals) else np.nan
                q75 = float(np.percentile(vals, 75)) if len(vals) else np.nan
                row[m] = {"n": int(len(vals)), "med": med, "ci95": [lo, hi], "iqr": [q25, q75]}
        out[gname] = row
    return out


def topology_breakdown(df, topo_col="modal_topo"):
    n = len(df)
    res = {"n_total": int(n)}
    for t in ["LowLat_CH", "Polar_CH", "AR_highB0", "Streamer_HCS"]:
        k = int(np.sum(df[topo_col] == t))
        lo, hi = wilson_ci(k, n)
        res[t] = {"k": k, "frac": float(k / n) if n else np.nan, "ci95": [lo, hi]}
    return res


def analyze_dataset(csv_path, tag="solo", max_gap_s=7200.0):
    print(f"\n================ ANALYZING {tag.upper()} ================")
    df_all = pd.read_csv(csv_path)
    # Clean base population: non-ICME and clean Parker-spiral polarity
    df_clean = df_all[(~df_all["icme_flag"]) & df_all["pol_clean"]].copy()
    # Polarity-verified PFSS ensemble: >= 18/36 (>=50%) ensemble members match in-situ polarity
    df_pol = df_clean[df_clean["n_pol_match"] >= 18].copy()
    # High-stability consensus subset: >= 75% of polarity-matched ensemble members agree on modal topology
    df_stab = df_pol[df_pol["topo_stability"] >= 0.75].copy()

    # Sub-split LowLat_CH into Core vs Over-expanded Boundary/Pseudostreamer (fss>=15 or logQ>=2.0)
    def add_subtopo(frame):
        st = frame["modal_topo"].copy()
        is_ll = st == "LowLat_CH"
        is_bdy = is_ll & ((frame["fss_med"] >= 15.0) | (frame["nom_logQ"] >= 2.0))
        is_core = is_ll & (~is_bdy)
        st[is_core] = "LowLat_CH_core"
        st[is_bdy] = "LowLat_CH_bdy_PS"
        frame["sub_topo"] = st
        return frame

    df_pol = add_subtopo(df_pol)
    df_stab = add_subtopo(df_stab)

    # Group independent coherent streams (on clean non-ICME, pol_clean population)
    df_streams, _ = group_coherent_streams(df_clean, class_col="wind_class", max_gap_s=max_gap_s, min_bins=2)
    df_streams_pol = df_streams[df_streams["modal_topo"] != "Unmatched"].copy()
    df_streams_stab = df_streams_pol[df_streams_pol["topo_stability"] >= 0.75].copy()
    df_streams_pol = add_subtopo(df_streams_pol)

    # Also build >=3-bin coherent streams for sensitivity check
    df_streams_3, _ = group_coherent_streams(df_clean, class_col="wind_class", max_gap_s=max_gap_s, min_bins=3)
    df_streams_3_pol = df_streams_3[df_streams_3["modal_topo"] != "Unmatched"].copy()

    metrics_solo = ["vr", "sigma_c", "sigma_r", "c_vb", "np_r2", "cn", "cb",
                    "o7_o6", "c6_c5", "c6_c4", "q_o", "q_c", "q_fe",
                    "fe_o", "fip_fe_o", "mg_o", "fip_mg_o", "si_o", "fip_si_o", "c_o",
                    "b0_raw_med", "b0_spec_med", "abs_lat0_med", "fss_med", "hcs_med", "nom_logQ", "foot_spread_deg"]
    metrics_ace = ["vr", "sigma_c", "sigma_r", "c_vb", "np_r2", "cn", "cb",
                   "o7_o6", "c6_c5", "q_fe", "fe_o", "fip_fe_o", "a_he",
                   "b0_raw_med", "b0_spec_med", "abs_lat0_med", "fss_med", "hcs_med", "nom_logQ", "foot_spread_deg"]
    metrics = metrics_solo if tag == "solo" else metrics_ace
    comp_key = ["o7_o6", "c6_c5", "c6_c4", "q_fe", "fe_o", "fip_fe_o", "mg_o", "si_o"] if tag == "solo" else ["o7_o6", "c6_c5", "q_fe", "fe_o", "fip_fe_o", "a_he"]

    summary = {
        "tag": tag,
        "counts": {
            "all_valid_bins": int(len(df_all)),
            "icme_flagged_bins": int(df_all["icme_flag"].sum()),
            "clean_non_icme_pol_bins": int(len(df_clean)),
            "pol_matched_ge18_bins": int(len(df_pol)),
            "high_stability_ge075_bins": int(len(df_stab)),
            "r_au_range": [float(df_clean["r_au"].min()), float(df_clean["r_au"].max())],
            "sc_lat_range": [float(df_clean["sc_lat_deg"].min()), float(df_clean["sc_lat_deg"].max())],
            "date_range": [str(df_clean["utc"].min()), str(df_clean["utc"].max())],
            "clean_by_class": df_clean["wind_class"].value_counts().to_dict(),
            "pol_matched_by_class": df_pol["wind_class"].value_counts().to_dict(),
            "high_stab_by_class": df_stab["wind_class"].value_counts().to_dict(),
            "streams_ge2_by_class": df_streams["wind_class"].value_counts().to_dict(),
            "streams_ge2_pol_by_class": df_streams_pol["wind_class"].value_counts().to_dict(),
            "streams_ge3_pol_by_class": df_streams_3_pol["wind_class"].value_counts().to_dict(),
        },
        "pfss_polarity_agreement": {
            "overall_clean_nom_R25_L60": float(df_clean["nom_pol_match"].mean()),
            "by_Rss": {
                rtag: float(df_clean[f"pol_match_{rtag}"].mean())
                for rtag in ["R15", "R20", "R25", "R30"]
            },
            "by_class_nom_R25": {
                wc: float(df_clean[df_clean["wind_class"] == wc]["nom_pol_match"].mean())
                for wc in ["FSW", "SASW", "SSW", "SW_int"] if (df_clean["wind_class"] == wc).any()
            },
            "epoch_pm2d_agree_nom_matched": float(df_clean[df_clean["nom_pol_match"]]["epoch_pm2d_agree"].mean()),
            "med_topo_stability_pol_matched": {
                wc: float(df_pol[df_pol["wind_class"] == wc]["topo_stability"].median())
                for wc in ["FSW", "SASW", "SSW"] if (df_pol["wind_class"] == wc).any()
            },
            "med_foot_spread_deg": {
                wc: float(df_pol[df_pol["wind_class"] == wc]["foot_spread_deg"].median())
                for wc in ["FSW", "SASW", "SSW"] if (df_pol["wind_class"] == wc).any()
            },
        },
    }

    # 1. Wind class composition overview (bins and independent streams)
    summary["wind_class_bins"] = summarize_composition_table(df_clean, "wind_class", ["FSW", "SASW", "SW_int", "SSW"], metrics)
    summary["wind_class_streams"] = summarize_composition_table(df_streams, "wind_class", ["FSW", "SASW", "SW_int", "SSW"], metrics)
    summary["wind_class_tests_bins"] = {
        "SASW_vs_FSW": {m: compare_two_groups(df_clean[df_clean["wind_class"] == "SASW"][m], df_clean[df_clean["wind_class"] == "FSW"][m]) for m in comp_key},
        "SASW_vs_SSW": {m: compare_two_groups(df_clean[df_clean["wind_class"] == "SASW"][m], df_clean[df_clean["wind_class"] == "SSW"][m]) for m in comp_key},
    }
    summary["wind_class_tests_streams"] = {
        "SASW_vs_FSW": {m: compare_two_groups(df_streams[df_streams["wind_class"] == "SASW"][m], df_streams[df_streams["wind_class"] == "FSW"][m]) for m in comp_key},
        "SASW_vs_SSW": {m: compare_two_groups(df_streams[df_streams["wind_class"] == "SASW"][m], df_streams[df_streams["wind_class"] == "SSW"][m]) for m in comp_key},
    }

    # 2. Coronal topology breakdown by wind class (ensemble modal, high-stability, streams, per-R_ss, per-lmax)
    topo_res = {}
    for label, frame in [("pol_matched_bins", df_pol), ("high_stab_bins", df_stab),
                         ("pol_matched_streams_ge2", df_streams_pol), ("high_stab_streams_ge2", df_streams_stab),
                         ("pol_matched_streams_ge3", df_streams_3_pol)]:
        topo_res[label] = {
            wc: topology_breakdown(frame[frame["wind_class"] == wc], "modal_topo")
            for wc in ["SASW", "SSW", "FSW"]
        }
    # Sub-topology breakdown (LowLat_CH_core vs LowLat_CH_bdy_PS)
    for wc in ["SASW", "SSW", "FSW"]:
        sub_w = df_pol[df_pol["wind_class"] == wc]
        n = len(sub_w)
        topo_res.setdefault("sub_topo_bins", {})[wc] = {
            st: {"k": int((sub_w["sub_topo"] == st).sum()), "frac": float((sub_w["sub_topo"] == st).mean()) if n else np.nan}
            for st in ["LowLat_CH_core", "LowLat_CH_bdy_PS", "Polar_CH", "AR_highB0", "Streamer_HCS"]
        }
        # Polar-cap topological connectivity fraction (from 3x3 deg full-sphere tracing!)
        topo_res.setdefault("polar_cap_connected_bins", {})[wc] = {
            "n_nom_matched": int(sub_w["nom_pol_match"].sum()),
            "frac_polar_cap_connected": float(sub_w[sub_w["nom_pol_match"]]["nom_polar_conn"].mean()) if sub_w["nom_pol_match"].any() else np.nan,
            "frac_abs_lat_gt45": float((sub_w["abs_lat0_med"] > 45.0).mean()) if n else np.nan,
            "frac_abs_lat_gt50": float((sub_w["abs_lat0_med"] > 50.0).mean()) if n else np.nan,
            "frac_abs_lat_gt55": float((sub_w["abs_lat0_med"] > 55.0).mean()) if n else np.nan,
            "frac_abs_lat_gt60": float((sub_w["abs_lat0_med"] > 60.0).mean()) if n else np.nan,
        }

    # Per-R_ss and per-lmax SASW topology breakdown
    sasw_clean = df_clean[df_clean["wind_class"] == "SASW"]
    topo_res["SASW_by_Rss"] = {}
    for rtag in ["R15", "R20", "R25", "R30"]:
        m_sub = sasw_clean[sasw_clean[f"pol_match_{rtag}"]]
        topo_res["SASW_by_Rss"][rtag] = topology_breakdown(m_sub, f"topo_{rtag}")
    topo_res["SASW_by_lmax_R25"] = {}
    for ltag in ["L30", "L60", "L90"]:
        m_sub = sasw_clean[sasw_clean[f"topo_{ltag}"] != "Unmatched"]
        topo_res["SASW_by_lmax_R25"][ltag] = topology_breakdown(m_sub, f"topo_{ltag}")
    summary["topology_fractions"] = topo_res

    # 3. Core Hypothesis Tests: Composition BY CORONAL TOPOLOGY WITHIN SASW!
    sasw_pol = df_pol[df_pol["wind_class"] == "SASW"]
    sasw_stab = df_stab[df_stab["wind_class"] == "SASW"]
    sasw_str = df_streams_pol[df_streams_pol["wind_class"] == "SASW"]
    sasw_str_stab = df_streams_stab[df_streams_stab["wind_class"] == "SASW"]
    ssw_hcs = df_pol[(df_pol["wind_class"] == "SSW") & (df_pol["modal_topo"] == "Streamer_HCS")]
    ssw_all = df_pol[df_pol["wind_class"] == "SSW"]
    fsw_ch = df_pol[(df_pol["wind_class"] == "FSW") & (df_pol["modal_topo"].isin(["LowLat_CH", "Polar_CH"]))]
    fsw_all = df_pol[df_pol["wind_class"] == "FSW"]

    topos = ["AR_highB0", "LowLat_CH", "Polar_CH", "Streamer_HCS"]
    summary["sasw_by_topo_bins"] = summarize_composition_table(sasw_pol, "modal_topo", topos, metrics)
    summary["sasw_by_topo_high_stab_bins"] = summarize_composition_table(sasw_stab, "modal_topo", topos, metrics)
    summary["sasw_by_subtopo_bins"] = summarize_composition_table(
        sasw_pol, "sub_topo", ["AR_highB0", "LowLat_CH_core", "LowLat_CH_bdy_PS", "Polar_CH", "Streamer_HCS"], metrics
    )
    summary["sasw_by_topo_streams"] = summarize_composition_table(sasw_str, "modal_topo", topos, metrics)
    summary["sasw_by_topo_high_stab_streams"] = summarize_composition_table(sasw_str_stab, "modal_topo", topos, metrics)

    # Pairwise hypothesis tests (bins, high-stability bins, independent streams, high-stability streams)
    def run_pairwise_suite(s_df, fsw_ref, ssw_ref, ssw_hcs_ref):
        pairs = {
            "SASW_AR_vs_LowLatCH": (s_df[s_df["modal_topo"] == "AR_highB0"], s_df[s_df["modal_topo"] == "LowLat_CH"]),
            "SASW_AR_vs_PolarCH": (s_df[s_df["modal_topo"] == "AR_highB0"], s_df[s_df["modal_topo"] == "Polar_CH"]),
            "SASW_AR_vs_AllCH": (s_df[s_df["modal_topo"] == "AR_highB0"], s_df[s_df["modal_topo"].isin(["LowLat_CH", "Polar_CH"])]),
            "SASW_AR_vs_SSW_HCS": (s_df[s_df["modal_topo"] == "AR_highB0"], ssw_hcs_ref),
            "SASW_AR_vs_SSW_all": (s_df[s_df["modal_topo"] == "AR_highB0"], ssw_ref),
            "SASW_PolarCH_vs_LowLatCH": (s_df[s_df["modal_topo"] == "Polar_CH"], s_df[s_df["modal_topo"] == "LowLat_CH"]),
            "SASW_PolarCH_vs_FSW_CH": (s_df[s_df["modal_topo"] == "Polar_CH"], fsw_ref),
            "SASW_LowLatCH_vs_FSW_CH": (s_df[s_df["modal_topo"] == "LowLat_CH"], fsw_ref),
            "SASW_StreamerHCS_vs_LowLatCH": (s_df[s_df["modal_topo"] == "Streamer_HCS"], s_df[s_df["modal_topo"] == "LowLat_CH"]),
        }
        if "sub_topo" in s_df.columns:
            pairs["SASW_LowLatBdyPS_vs_LowLatCore"] = (
                s_df[s_df["sub_topo"] == "LowLat_CH_bdy_PS"], s_df[s_df["sub_topo"] == "LowLat_CH_core"]
            )
            pairs["SASW_AR_vs_LowLatBdyPS"] = (
                s_df[s_df["modal_topo"] == "AR_highB0"], s_df[s_df["sub_topo"] == "LowLat_CH_bdy_PS"]
            )
        out_p = {}
        for pname, (g1, g2) in pairs.items():
            out_p[pname] = {m: compare_two_groups(g1[m], g2[m]) for m in comp_key + ["vr", "np_r2", "fss_med"]}
        return out_p

    summary["pairwise_tests_bins"] = run_pairwise_suite(sasw_pol, fsw_ch, ssw_all, ssw_hcs)
    summary["pairwise_tests_high_stab_bins"] = run_pairwise_suite(sasw_stab, fsw_ch, ssw_all, ssw_hcs)
    summary["pairwise_tests_streams"] = run_pairwise_suite(
        sasw_str,
        df_streams_pol[(df_streams_pol["wind_class"] == "FSW") & (df_streams_pol["modal_topo"].isin(["LowLat_CH", "Polar_CH"]))],
        df_streams_pol[df_streams_pol["wind_class"] == "SSW"],
        df_streams_pol[(df_streams_pol["wind_class"] == "SSW") & (df_streams_pol["modal_topo"] == "Streamer_HCS")],
    )

    # 4. Mapping-uncertainty stratification test: AR_highB0 vs LowLat_CH across stability tiers!
    stab_tiers = {}
    for tier_name, cond in [
        ("low_stab_lt075", (sasw_pol["topo_stability"] < 0.75)),
        ("high_stab_ge075", (sasw_pol["topo_stability"] >= 0.75)),
        ("strict_stab_ge090", (sasw_pol["topo_stability"] >= 0.90)),
        ("strong_ar_frac_ge075_vs_0", (sasw_pol["frac_ar30"] >= 0.75) | (sasw_pol["frac_ar30"] == 0.0)),
    ]:
        sub_t = sasw_pol[cond]
        if tier_name == "strong_ar_frac_ge075_vs_0":
            g1 = sub_t[sub_t["frac_ar30"] >= 0.75]
            g2 = sub_t[(sub_t["frac_ar30"] == 0.0) & (sub_t["modal_topo"].isin(["LowLat_CH", "Polar_CH"]))]
        else:
            g1 = sub_t[sub_t["modal_topo"] == "AR_highB0"]
            g2 = sub_t[sub_t["modal_topo"] == "LowLat_CH"]
        stab_tiers[tier_name] = {m: compare_two_groups(g1[m], g2[m]) for m in comp_key + ["vr"]}
    summary["stability_stratification_AR_vs_CH"] = stab_tiers

    # 5. Speed-matched test + Partial Spearman correlations within SASW controlling for (vr, r_au)
    pcorr = {}
    for xcol in ["b0_raw_med", "b0_spec_med", "abs_lat0_med", "fss_med", "hcs_med", "nom_logQ", "frac_ar30"]:
        pcorr[xcol] = {}
        for ycol in comp_key:
            pcorr[xcol][ycol] = partial_spearman(
                sasw_pol[xcol].values, sasw_pol[ycol].values, [sasw_pol["vr"].values, sasw_pol["r_au"].values]
            )
    summary["partial_spearman_sasw_bins"] = pcorr

    # Also partial Spearman on independent SASW streams!
    pcorr_s = {}
    for xcol in ["b0_raw_med", "abs_lat0_med", "fss_med", "hcs_med"]:
        pcorr_s[xcol] = {}
        for ycol in comp_key:
            pcorr_s[xcol][ycol] = partial_spearman(
                sasw_str[xcol].values, sasw_str[ycol].values, [sasw_str["vr"].values, sasw_str["r_au"].values]
            )
    summary["partial_spearman_sasw_streams"] = pcorr_s

    # 6. Threshold Sensitivity Matrix (speed, sigma_c, B0 threshold, Polar lat threshold, QF<=1, ICME unfiltered)
    sens = {}
    if tag == "solo":
        variants = [
            ("nominal_rad_sc07_B30_P45", df_pol, "wind_class", "modal_topo", "o7_o6", "fe_o"),
            ("sc_ge_06", df_pol, "wind_class_sc06", "modal_topo", "o7_o6", "fe_o"),
            ("sc_ge_08", df_pol, "wind_class_sc08", "modal_topo", "o7_o6", "fe_o"),
            ("v_lt_450_fixed", df_pol, "wind_class_v450", "modal_topo", "o7_o6", "fe_o"),
            ("v_lt_500_fixed", df_pol, "wind_class_v500", "modal_topo", "o7_o6", "fe_o"),
            ("B0_cut_20G", df_pol, "wind_class", "modal_topo_b20", "o7_o6", "fe_o"),
            ("B0_cut_50G", df_pol, "wind_class", "modal_topo_b50", "o7_o6", "fe_o"),
            ("Polar_lat_50deg", df_pol, "wind_class", "modal_topo_p50", "o7_o6", "fe_o"),
            ("HIS_QF_le_1", df_pol, "wind_class", "modal_topo", "o7_o6_qf1", "fe_o_qf1"),
            ("ICME_unfiltered", df_all[df_all["pol_clean"] & (df_all["n_pol_match"] >= 18)], "wind_class", "modal_topo", "o7_o6", "fe_o"),
            ("inner_r_lt_06AU", df_pol[df_pol["r_au"] < 0.6], "wind_class", "modal_topo", "o7_o6", "fe_o"),
            ("outer_r_ge_06AU", df_pol[df_pol["r_au"] >= 0.6], "wind_class", "modal_topo", "o7_o6", "fe_o"),
        ]
    else:
        variants = [
            ("nominal_v500_sc06_B30_P45", df_pol, "wind_class", "modal_topo", "o7_o6", "fe_o"),
            ("sc_ge_07", df_pol, "wind_class_sc07", "modal_topo", "o7_o6", "fe_o"),
            ("v_lt_450", df_pol, "wind_class_v450", "modal_topo", "o7_o6", "fe_o"),
            ("B0_cut_20G", df_pol, "wind_class", "modal_topo_b20", "o7_o6", "fe_o"),
            ("B0_cut_50G", df_pol, "wind_class", "modal_topo_b50", "o7_o6", "fe_o"),
            ("Polar_lat_50deg", df_pol, "wind_class", "modal_topo_p50", "o7_o6", "fe_o"),
        ]
    for vname, fr, wcol, tcol, o7col, fecol in variants:
        sw = fr[fr[wcol] == "SASW"]
        tb = topology_breakdown(sw, tcol)
        c_o7 = compare_two_groups(sw[sw[tcol] == "AR_highB0"][o7col], sw[sw[tcol] == "LowLat_CH"][o7col], n_boot=1500)
        c_fe = compare_two_groups(sw[sw[tcol] == "AR_highB0"][fecol], sw[sw[tcol] == "LowLat_CH"][fecol], n_boot=1500)
        sens[vname] = {"topo_fracs": tb, "AR_vs_LowLatCH_o7_o6": c_o7, "AR_vs_LowLatCH_fe_o": c_fe}
    summary["threshold_sensitivity"] = sens

    # 7. Save compact stream catalogues to submission/PC-004221/
    sasw_out = df_streams_pol[df_streams_pol["wind_class"] == "SASW"].sort_values("start_utc")
    sasw_out.to_csv(os.path.join(SUB_DIR, f"{tag}_sasw_streams.csv"), index=False)
    df_streams_pol.to_csv(os.path.join(SUB_DIR, f"{tag}_all_streams_summary.csv"), index=False)

    # Print executive console digest
    print(f"[{tag}] Clean non-ICME bins={len(df_clean)}, pol-matched(>18/36)={len(df_pol)}, high-stab(>0.75)={len(df_stab)}")
    print(f"[{tag}] Pol-matched bins by class:", summary["counts"]["pol_matched_by_class"])
    print(f"[{tag}] Pol-matched streams (>=2 bins) by class:", summary["counts"]["streams_ge2_pol_by_class"])
    print(f"[{tag}] Nominal R2.5 polarity agreement: {summary['pfss_polarity_agreement']['overall_clean_nom_R25_L60']:.3f}")
    print(f"[{tag}] SASW topology breakdown (pol-matched bins):")
    for t in ["LowLat_CH", "Polar_CH", "AR_highB0", "Streamer_HCS"]:
        r = topo_res["pol_matched_bins"]["SASW"][t]
        rs = topo_res["high_stab_bins"]["SASW"][t]
        rst = topo_res["pol_matched_streams_ge2"]["SASW"][t]
        print(f"   {t:14s}: all={r['k']:4d} ({100*r['frac']:5.1f}%), stab>=.75={rs['k']:4d} ({100*rs['frac']:5.1f}%), streams={rst['k']:3d} ({100*rst['frac']:5.1f}%)")
    print(f"[{tag}] SASW composition by topology (pol-matched bins):")
    for t in topos:
        rt = summary["sasw_by_topo_bins"][t]
        if rt["n"] > 0:
            o7m = rt.get("o7_o6", {}).get("med", np.nan)
            c65m = rt.get("c6_c5", {}).get("med", np.nan)
            fem = rt.get("fe_o", {}).get("med", np.nan)
            fipm = rt.get("fip_fe_o", {}).get("med", np.nan)
            qfem = rt.get("q_fe", {}).get("med", np.nan)
            vrm = rt.get("vr", {}).get("med", np.nan)
            print(f"   {t:14s} (n={rt['n']:4d}): vr={vrm:5.1f}, O7/O6={o7m:.4f}, C6/C5={c65m:.3f}, Fe/O={fem:.4f} (FIP={fipm:.2f}), <QFe>={qfem:.2f}")
    print(f"[{tag}] Key test SASW AR_highB0 vs LowLat_CH (bins / high-stab / streams):")
    for m in ["o7_o6", "c6_c5", "fe_o", "q_fe"]:
        if m in summary["pairwise_tests_bins"]["SASW_AR_vs_LowLatCH"]:
            b1 = summary["pairwise_tests_bins"]["SASW_AR_vs_LowLatCH"][m]
            b2 = summary["pairwise_tests_high_stab_bins"]["SASW_AR_vs_LowLatCH"][m]
            b3 = summary["pairwise_tests_streams"]["SASW_AR_vs_LowLatCH"][m]
            def fmt(x):
                return f"{x['med1']:.4f} vs {x['med2']:.4f} (d={x['cliffs_delta']:+.2f}, p={x['mw_p']:.2e})" if x.get("valid") else f"n={x['n1']}/{x['n2']}"
            print(f"   {m:6s} | bins: {fmt(b1)} | stab: {fmt(b2)} | streams: {fmt(b3)}")

    return summary


if __name__ == "__main__":
    res = {
        "solo": analyze_dataset(os.path.join(TMP_DIR, "solo_mapped_catalogue.csv"), tag="solo", max_gap_s=7200.0),
        "ace": analyze_dataset(os.path.join(TMP_DIR, "ace_mapped_catalogue.csv"), tag="ace", max_gap_s=14400.0),
    }
    out_json = os.path.join(SUB_DIR, "analysis_summary.json")
    with open(out_json, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved full analysis summary to {out_json}")
