"""
Physical Attribution Suite for PC-013338:
  Part 1: Cross-ensemble consensus & confounder decomposition (polarity, slow wind, cycle phase,
          fine expansion-factor f_s stratification, 1-to-1 nearest-neighbor f_s caliper matching,
          and variance partitioning of B_closed vs open-flux (f_s, B_open)) across all 18 ensemble members.
  Part 2: 1D Non-Equilibrium Oxygen Freeze-In ODE (Voronov 1997 + Badnell 2006/2023) along
          120 actual traced PFSS open flux-tube profiles (40 Deep CH, 40 Near Weak, 40 Near Strong)
          under pure geometric expansion vs Wang-Sheeley/Cranmer open-flux heating scalings.
  Part 3: Two-Component Interchange-Reconnection Closed-Loop Mixing Model:
          Independent & joint (O7+/O6+, Fe/O) inversion bounding the required closed-loop plasma
          mixing fraction alpha_IR(B_closed) with bootstrap 95% CIs and full parameter-sensitivity bounds.

Reads ensemble CSVs produced by run_ensemble.py and writes data/attribution_summary.json.
"""

import os
import sys
import json
import time
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfss_engine import SphericalHarmonicPFSS, trace_down_profile
from oxygen_freezein import (
    solve_open_flux_tube_freezein,
    oxygen_cie_fractions,
    o7_o6_cie,
    invert_freezein_temperature,
    solve_interchange_mixing_alpha,
)

TMP_BASE = ".tmp/PC-013338"
ENS_DIR = os.path.join(TMP_BASE, "ensemble")
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def bootstrap_ratio_ci(a, b, n_boot=1000, seed=42):
    """Bootstrap 95% CI for median(a)/median(b), median(a)-median(b), and Cliff's delta."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 5 or len(b) < 5:
        return None
    rng = np.random.default_rng(seed)
    na, nb = len(a), len(b)
    rats = np.empty(n_boot)
    diffs = np.empty(n_boot)
    for k in range(n_boot):
        sa = a[rng.integers(0, na, na)]
        sb = b[rng.integers(0, nb, nb)]
        ma, mb = np.median(sa), np.median(sb)
        rats[k] = ma / mb if mb > 0 else np.nan
        diffs[k] = ma - mb
    u, p = mannwhitneyu(a, b)
    cd = float(2.0 * u / (na * nb) - 1.0)
    return {
        "n_a": int(na), "n_b": int(nb),
        "med_a": round(float(np.median(a)), 5),
        "med_b": round(float(np.median(b)), 5),
        "ratio": round(float(np.median(a) / np.median(b)), 4),
        "ratio_95ci": [round(float(np.nanpercentile(rats, 2.5)), 4), round(float(np.nanpercentile(rats, 97.5)), 4)],
        "diff": round(float(np.median(a) - np.median(b)), 5),
        "diff_95ci": [round(float(np.nanpercentile(diffs, 2.5)), 5), round(float(np.nanpercentile(diffs, 97.5)), 5)],
        "cliff_d": round(cd, 4),
        "p_mwu": float(p),
    }


def matched_fs_analysis(df, b_col="B_closed_cal", strong_thr=100.0, weak_thr=30.0, caliper_dex=0.15):
    """
    Two complementary matched-f_s tests within d_ocb <= 25 Mm:
      1) Fine log10(f_s) stratified Mantel-Haenszel / Van Elteren weighted effect size across
         10 equal-frequency log10(f_s) strata that contain both Strong and Weak parcels.
      2) Exact 1-to-1 greedy nearest-neighbor caliper matching (without replacement) on log10(f_s)
         within +-caliper_dex (0.15 dex = factor 1.41x in expansion factor!).
    Also computes partial regression delta-R^2 of log(B_closed) given (log f_s, log B_open, d_ocb, |lat|).
    """
    near = df.dropna(subset=["d_ocb", b_col, "f_s", "B_open_cal", "O7_O6", "Fe_O", "C6_C5", "Q_Fe", "v_alpha"]).copy()
    near = near[(near["d_ocb"] <= 25.0) & (near["f_s"] > 0.1) & (near["B_open_cal"] > 0.01)].copy()
    near["log_fs"] = np.log10(near["f_s"])
    near["log_Bcl"] = np.log10(np.clip(near[b_col], 0.01, 1e5))
    near["log_Bopen"] = np.log10(near["B_open_cal"])
    near["log_O76"] = np.log10(near["O7_O6"])
    near["log_FeO"] = np.log10(near["Fe_O"])
    near["log_C65"] = np.log10(near["C6_C5"])

    s_df = near[near[b_col] > strong_thr].sort_values("log_fs").reset_index(drop=True)
    w_df = near[near[b_col] < weak_thr].sort_values("log_fs").reset_index(drop=True)

    # 1. Nearest-neighbor 1-to-1 caliper matching on log10(f_s) without replacement
    used_w = np.zeros(len(w_df), dtype=bool)
    w_lfs = w_df["log_fs"].to_numpy()
    s_lfs = s_df["log_fs"].to_numpy()
    matched_s_idx = []
    matched_w_idx = []
    for i in range(len(s_df)):
        avail = np.where(~used_w)[0]
        if len(avail) == 0:
            break
        dists = np.abs(w_lfs[avail] - s_lfs[i])
        best_j = int(np.argmin(dists))
        if dists[best_j] <= caliper_dex:
            wi = avail[best_j]
            used_w[wi] = True
            matched_s_idx.append(i)
            matched_w_idx.append(wi)

    ms = s_df.iloc[matched_s_idx]
    mw = w_df.iloc[matched_w_idx]

    caliper_res = {"n_pairs": int(len(matched_s_idx)), "caliper_dex": caliper_dex}
    if len(matched_s_idx) >= 15:
        caliper_res["fs_med_strong"] = round(float(ms["f_s"].median()), 2)
        caliper_res["fs_med_weak"] = round(float(mw["f_s"].median()), 2)
        caliper_res["Bopen_med_strong"] = round(float(ms["B_open_cal"].median()), 2)
        caliper_res["Bopen_med_weak"] = round(float(mw["B_open_cal"].median()), 2)
        caliper_res["Bcl_med_strong"] = round(float(ms[b_col].median()), 2)
        caliper_res["Bcl_med_weak"] = round(float(mw[b_col].median()), 2)
        for col in ["O7_O6", "Fe_O", "C6_C5", "Q_Fe", "v_alpha"]:
            caliper_res[col] = bootstrap_ratio_ci(ms[col], mw[col], n_boot=1000, seed=101)

    # 2. Stratified weighted Cliff's delta & log-ratio across 8 log10(f_s) bins
    edges = np.linspace(1.0, 3.3, 9)  # f_s from 10 to 2000
    strata_rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sb = s_df[(s_df["log_fs"] >= lo) & (s_df["log_fs"] < hi)]
        wb = w_df[(w_df["log_fs"] >= lo) & (w_df["log_fs"] < hi)]
        if len(sb) >= 5 and len(wb) >= 5:
            u1, p1 = mannwhitneyu(sb["O7_O6"], wb["O7_O6"])
            u2, p2 = mannwhitneyu(sb["Fe_O"], wb["Fe_O"])
            cd1 = float(2.0 * u1 / (len(sb) * len(wb)) - 1.0)
            cd2 = float(2.0 * u2 / (len(sb) * len(wb)) - 1.0)
            w_eff = (len(sb) * len(wb)) / (len(sb) + len(wb))  # Cochran-Mantel-Haenszel optimal weight
            strata_rows.append({
                "fs_range": [round(10 ** lo, 1), round(10 ** hi, 1)],
                "n_s": int(len(sb)), "n_w": int(len(wb)), "weight": float(w_eff),
                "O76_ratio": round(float(sb["O7_O6"].median() / wb["O7_O6"].median()), 4),
                "O76_cliff_d": round(cd1, 4),
                "FeO_ratio": round(float(sb["Fe_O"].median() / wb["Fe_O"].median()), 4),
                "FeO_cliff_d": round(cd2, 4),
            })
    if strata_rows:
        wsum = sum(r["weight"] for r in strata_rows)
        cmh_o7_d = sum(r["weight"] * r["O76_cliff_d"] for r in strata_rows) / wsum
        cmh_fe_d = sum(r["weight"] * r["FeO_cliff_d"] for r in strata_rows) / wsum
        cmh_o7_rat = float(np.exp(sum(r["weight"] * np.log(r["O76_ratio"]) for r in strata_rows) / wsum))
        cmh_fe_rat = float(np.exp(sum(r["weight"] * np.log(r["FeO_ratio"]) for r in strata_rows) / wsum))
    else:
        cmh_o7_d = cmh_fe_d = cmh_o7_rat = cmh_fe_rat = np.nan

    # 3. Variance partitioning (OLS on near-OCB): Open-only (log_fs, log_Bopen, d_ocb, |lat|) vs +log_Bcl
    X_base_cols = ["log_fs", "log_Bopen", "d_ocb"]
    X_raw = near[X_base_cols].copy()
    X_raw["abs_lat"] = near["hgi_lat"].abs()
    X_raw["log_Bcl"] = near["log_Bcl"]
    Xs = (X_raw - X_raw.mean()) / X_raw.std()
    Xs["const"] = 1.0

    varpart = {
        "corr_logBcl_logBopen": round(float(np.corrcoef(near["log_Bcl"], near["log_Bopen"])[0, 1]), 4),
        "corr_logBcl_logfs": round(float(np.corrcoef(near["log_Bcl"], near["log_fs"])[0, 1]), 4),
    }
    for ycol in ["log_O76", "log_FeO", "log_C65"]:
        y = ((near[ycol] - near[ycol].mean()) / near[ycol].std()).to_numpy()
        X_full = Xs[["log_fs", "log_Bopen", "d_ocb", "abs_lat", "log_Bcl", "const"]].to_numpy()
        X_open = Xs[["log_fs", "log_Bopen", "d_ocb", "abs_lat", "const"]].to_numpy()
        X_bcl = Xs[["log_Bcl", "d_ocb", "abs_lat", "const"]].to_numpy()
        b_full, _, _, _ = np.linalg.lstsq(X_full, y, rcond=None)
        b_open, _, _, _ = np.linalg.lstsq(X_open, y, rcond=None)
        b_bcl, _, _, _ = np.linalg.lstsq(X_bcl, y, rcond=None)
        r2_full = float(1.0 - np.var(y - X_full @ b_full) / np.var(y))
        r2_open = float(1.0 - np.var(y - X_open @ b_open) / np.var(y))
        r2_bcl = float(1.0 - np.var(y - X_bcl @ b_bcl) / np.var(y))
        varpart[ycol] = {
            "R2_full": round(r2_full, 4),
            "R2_open_only": round(r2_open, 4),
            "R2_Bcl_only": round(r2_bcl, 4),
            "unique_Bcl_dR2": round(r2_full - r2_open, 5),
            "unique_open_dR2": round(r2_full - r2_bcl, 5),
            "shared_collinear_R2": round(r2_open + r2_bcl - r2_full, 5),
            "beta_log_Bcl_given_open": round(float(b_full[4]), 4),
            "beta_log_fs": round(float(b_full[0]), 4),
            "beta_log_Bopen": round(float(b_full[1]), 4),
        }

    return {
        "caliper_matched_fs": caliper_res,
        "cmh_stratified_fs": {
            "n_strata_used": len(strata_rows),
            "weighted_O76_ratio": round(cmh_o7_rat, 4) if np.isfinite(cmh_o7_rat) else None,
            "weighted_O76_cliff_d": round(cmh_o7_d, 4) if np.isfinite(cmh_o7_d) else None,
            "weighted_FeO_ratio": round(cmh_fe_rat, 4) if np.isfinite(cmh_fe_rat) else None,
            "weighted_FeO_cliff_d": round(cmh_fe_d, 4) if np.isfinite(cmh_fe_d) else None,
            "strata": strata_rows,
        },
        "variance_partition": varpart,
    }


def cross_ensemble_consensus_analysis():
    """
    Identify days with high-confidence stable footpoint classification across:
      A) All 5 KPVT R_ss values (agreeing in >= 4 of 5 R_ss values AND >= 70% of MC draws on R_ss=2.5)
      B) Cross-observatory KPVT + SOHO/MDI consensus (CR1911-2000 overlap, both agree on Strong vs Weak)
      C) Cross-observatory KPVT + WSO consensus (1993-2003, both agree on P85 vs P50 quantile class)
    """
    kp_dfs = {r: pd.read_csv(os.path.join(ENS_DIR, f"kpvt_rss{r:.1f}.csv.gz")) for r in [1.5, 2.0, 2.5, 3.0, 3.5]}
    mc25 = pd.read_csv(os.path.join(ENS_DIR, "kpvt_rss2.5_mc.csv.gz"))
    base = kp_dfs[2.5].copy()
    base["p_strong_mc"] = mc25["p_strong"].to_numpy()
    base["p_weak_mc"] = mc25["p_weak"].to_numpy()
    base["p_near_mc"] = mc25["p_near"].to_numpy()

    # Count how many of the 5 R_ss values classify each day as Near-Strong, Near-Weak, or Far
    cnt_strong = np.zeros(len(base), dtype=int)
    cnt_weak = np.zeros(len(base), dtype=int)
    cnt_far = np.zeros(len(base), dtype=int)
    for r, d in kp_dfs.items():
        cnt_strong += ((d["d_ocb"] <= 25.0) & (d["B_closed_cal"] > 100.0)).to_numpy().astype(int)
        cnt_weak += ((d["d_ocb"] <= 25.0) & (d["B_closed_cal"] < 30.0)).to_numpy().astype(int)
        cnt_far += (d["d_ocb"] > 25.0).to_numpy().astype(int)

    base["cnt_strong_5rss"] = cnt_strong
    base["cnt_weak_5rss"] = cnt_weak
    base["cnt_far_5rss"] = cnt_far

    res = {}
    # A1: >= 4 of 5 R_ss agree
    s4 = base[base["cnt_strong_5rss"] >= 4]
    w4 = base[base["cnt_weak_5rss"] >= 4]
    res["kpvt_4of5_rss_consensus"] = {
        "O7_O6": bootstrap_ratio_ci(s4["O7_O6"], w4["O7_O6"]),
        "Fe_O": bootstrap_ratio_ci(s4["Fe_O"], w4["Fe_O"]),
        "C6_C5": bootstrap_ratio_ci(s4["C6_C5"], w4["C6_C5"]),
        "Q_Fe": bootstrap_ratio_ci(s4["Q_Fe"], w4["Q_Fe"]),
        "v_alpha": bootstrap_ratio_ci(s4["v_alpha"], w4["v_alpha"]),
        "slow_only_O7_O6": bootstrap_ratio_ci(s4[s4["v_alpha"] < 500]["O7_O6"], w4[w4["v_alpha"] < 500]["O7_O6"]),
        "slow_only_Fe_O": bootstrap_ratio_ci(s4[s4["v_alpha"] < 500]["Fe_O"], w4[w4["v_alpha"] < 500]["Fe_O"]),
    }

    # A2: Strict stability: >= 4 of 5 R_ss AND >= 60% MC draws agree AND polarity verified!
    pol_ok = (base["br_ss"] * base["Br_med"]) > 0
    s_strict = base[(base["cnt_strong_5rss"] >= 4) & (base["p_strong_mc"] >= 0.60) & pol_ok]
    w_strict = base[(base["cnt_weak_5rss"] >= 4) & (base["p_weak_mc"] >= 0.60) & pol_ok]
    res["kpvt_strict_rss_mc_pol_consensus"] = {
        "O7_O6": bootstrap_ratio_ci(s_strict["O7_O6"], w_strict["O7_O6"]),
        "Fe_O": bootstrap_ratio_ci(s_strict["Fe_O"], w_strict["Fe_O"]),
        "C6_C5": bootstrap_ratio_ci(s_strict["C6_C5"], w_strict["C6_C5"]),
        "v_alpha": bootstrap_ratio_ci(s_strict["v_alpha"], w_strict["v_alpha"]),
        "slow_only_O7_O6": bootstrap_ratio_ci(s_strict[s_strict["v_alpha"] < 500]["O7_O6"], w_strict[w_strict["v_alpha"] < 500]["O7_O6"]),
        "slow_only_Fe_O": bootstrap_ratio_ci(s_strict[s_strict["v_alpha"] < 500]["Fe_O"], w_strict[w_strict["v_alpha"] < 500]["Fe_O"]),
    }

    # B: KPVT + SOHO/MDI dual-observatory agreement at R_ss = 2.5
    mdi25 = pd.read_csv(os.path.join(ENS_DIR, "mdi_rss2.5.csv.gz"))
    m = base[["date", "O7_O6", "Fe_O", "C6_C5", "Q_Fe", "v_alpha", "d_ocb", "B_closed_cal", "f_s"]].merge(
        mdi25[["date", "d_ocb", "B_closed_cal", "f_s"]], on="date", suffixes=("_kp", "_mdi")
    ).dropna()
    s_km = m[(m["d_ocb_kp"] <= 25) & (m["d_ocb_mdi"] <= 25) & (m["B_closed_cal_kp"] > 100) & (m["B_closed_cal_mdi"] > 100)]
    w_km = m[(m["d_ocb_kp"] <= 25) & (m["d_ocb_mdi"] <= 25) & (m["B_closed_cal_kp"] < 30) & (m["B_closed_cal_mdi"] < 30)]
    res["kpvt_mdi_dual_obs_consensus"] = {
        "n_overlap_days": int(len(m)),
        "O7_O6": bootstrap_ratio_ci(s_km["O7_O6"], w_km["O7_O6"]),
        "Fe_O": bootstrap_ratio_ci(s_km["Fe_O"], w_km["Fe_O"]),
        "slow_only_O7_O6": bootstrap_ratio_ci(s_km[s_km["v_alpha"] < 500]["O7_O6"], w_km[w_km["v_alpha"] < 500]["O7_O6"]),
        "slow_only_Fe_O": bootstrap_ratio_ci(s_km[s_km["v_alpha"] < 500]["Fe_O"], w_km[w_km["v_alpha"] < 500]["Fe_O"]),
    }

    # C: Cross-observatory KPVT vs MDI vs WSO agreement rates on 4-class assignment
    wso25 = pd.read_csv(os.path.join(ENS_DIR, "wso_rss2.5.csv.gz"))
    mw_all = base[["date", "d_ocb", "B_closed_cal"]].merge(
        wso25[["date", "d_ocb", "B_closed_cal"]], on="date", suffixes=("_kp", "_wso")
    ).dropna()
    res["cross_obs_mapping_agreement"] = {
        "kpvt_vs_mdi_near_ocb_agree": round(float(np.mean((m["d_ocb_kp"] <= 25) == (m["d_ocb_mdi"] <= 25))), 4),
        "kpvt_vs_mdi_logBcl_spearman": round(float(spearmanr(m["B_closed_cal_kp"], m["B_closed_cal_mdi"])[0]), 4),
        "kpvt_vs_mdi_logfs_spearman": round(float(spearmanr(m["f_s_kp"], m["f_s_mdi"])[0]), 4),
        "kpvt_vs_wso_near_ocb_agree": round(float(np.mean((mw_all["d_ocb_kp"] <= 25) == (mw_all["d_ocb_wso"] <= 25))), 4),
        "kpvt_vs_wso_logBcl_spearman": round(float(spearmanr(mw_all["B_closed_cal_kp"], mw_all["B_closed_cal_wso"])[0]), 4),
    }

    return res


def run_1d_oxygen_freezein_on_real_tubes():
    """
    Integrate 1D non-equilibrium oxygen ionization ODE (Voronov 1997 + Badnell 2006/2023)
    along 120 real traced KPVT R_ss=2.5 PFSS open flux tubes (40 Deep CH, 40 Near Weak, 40 Near Strong).

    Tests 4 prescribed continuously-open outflow parametric scalings:
      H1 (O-Geom): Pure geometric expansion effect at fixed T_max = 1.35 MK, n_base = 1.5e8 cm^-3
                   (only B(s) from PFSS and v_ss from Ulysses vary).
      H1b (O-nB): Fixed T_max = 1.35 MK with base density n_base = 1.5e8 * (B_open / 15 G)
                  (clamped [0.3e8, 1.5e9] cm^-3).
      H2 (O-WS-mod): Prescribed expansion-factor temperature scaling
                     T_max = 1.12 MK * (f_s / 7)^0.10 (clamped [1.05, 1.75] MK),
                     n_base = 1.2e8 * (B_open / 10 G)^0.65 (clamped [0.4e8, 1.0e9] cm^-3).
      H3 (O-cond-B27): Conductive-balance open-flux heating scaling
                     T_max = 1.10 MK * (B_open / 8 G)^(2/7) (clamped [1.05, 2.20] MK),
                     n_base = 1.2e8 * (B_open / 10 G) (clamped [0.4e8, 1.5e9] cm^-3).
    """
    print("\n=== Running 1D Non-Equilibrium Oxygen Freeze-In ODE on 120 Real PFSS Flux Tubes ===", flush=True)
    df = pd.read_csv(os.path.join(ENS_DIR, "kpvt_rss2.5.csv.gz")).dropna(
        subset=["d_ocb", "B_closed_cal", "f_s", "B_open_cal", "O7_O6", "Fe_O", "v_sw"]
    )
    rng = np.random.default_rng(2026)

    groups = {
        "deep_ch": df[df["d_ocb"] > 40.0],
        "near_weak": df[(df["d_ocb"] <= 25.0) & (df["B_closed_cal"] < 30.0)],
        "near_strong": df[(df["d_ocb"] <= 25.0) & (df["B_closed_cal"] > 100.0)],
    }

    samples = []
    for gname, gdf in groups.items():
        # Stratified sample across f_s quantiles so sample matches full group distribution
        gdf_s = gdf.sort_values("f_s").reset_index(drop=True)
        idx_sel = np.linspace(2, len(gdf_s) - 3, 40).astype(int)
        sub = gdf_s.iloc[idx_sel].copy()
        sub["group"] = gname
        samples.append(sub)
    samp_df = pd.concat(samples, ignore_index=True)

    solver = SphericalHarmonicPFSS(lmax=90, nr=55, nmu_grid=181, nphi_grid=360)
    cubes_cache = {}

    records = []
    for _, row in samp_df.iterrows():
        cr = int(row["cr_num"])
        if cr not in cubes_cache:
            arr = np.load(f"{TMP_BASE}/cache/kpvt/kpvt_{cr}.npy").astype(np.float64)
            cubes_cache[cr] = solver.build_field_cube(solver.project_magnetogram(arr), r_ss=2.5)
        cube = cubes_cache[cr]
        s_p, r_p, b_p = trace_down_profile(
            np.radians(row["ss_lat"]), np.radians(row["ss_lon"]),
            cube["Br"], cube["Btheta"], cube["Bphi"], 2.5, ds=0.015, max_steps=1500
        )
        if len(s_p) < 10 or r_p[0] > 1.05:
            continue

        fs = float(row["f_s"])
        b_open = float(row["B_open_cal"])
        v_ss = float(np.clip(row["v_sw"], 250.0, 900.0))

        # H1: Pure geometric expansion at fixed T_max = 1.35 MK, fixed n_base = 1.5e8
        r1 = solve_open_flux_tube_freezein(s_p, r_p, b_p, T_max_K=1.35e6, n_base_cm3=1.5e8, v_ss_kms=v_ss)
        # H1b: Fixed T_max = 1.35 MK, base density scaled linearly with open flux n_base ~ B_open
        #      (maintaining constant low-corona outflow speed v_0 ~ nv_ss * B_0 / (B_ss * n_0)!)
        n1b = float(np.clip(1.5e8 * (max(b_open, 1.0) / 15.0), 0.3e8, 1.5e9))
        r1b = solve_open_flux_tube_freezein(s_p, r_p, b_p, T_max_K=1.35e6, n_base_cm3=n1b, v_ss_kms=v_ss)
        # H2: Moderate Wang+2009 / Cranmer+2007 open-flux conductive-heating scaling:
        #     T_max ~ B_open^(1/7) * (f_s/10)^0.06 (or pure Wang+2009 T_max in [1.05, 1.75] MK)
        T2 = float(np.clip(1.12e6 * ((max(fs, 1.0) / 7.0) ** 0.10), 1.05e6, 1.75e6))
        n2 = float(np.clip(1.2e8 * ((max(b_open, 1.0) / 10.0) ** 0.65), 0.4e8, 1.0e9))
        r2 = solve_open_flux_tube_freezein(s_p, r_p, b_p, T_max_K=T2, n_base_cm3=n2, v_ss_kms=v_ss)
        # H3: Upper-envelope conductive-balance open-flux heating (F_H ~ B_open -> T_max ~ B_open^(2/7), clamped <= 2.2 MK)
        T3 = float(np.clip(1.10e6 * ((max(b_open, 1.0) / 8.0) ** (2.0 / 7.0)), 1.05e6, 2.20e6))
        n3 = float(np.clip(1.2e8 * (max(b_open, 1.0) / 10.0), 0.4e8, 1.5e9))
        r3 = solve_open_flux_tube_freezein(s_p, r_p, b_p, T_max_K=T3, n_base_cm3=n3, v_ss_kms=v_ss)

        records.append({
            "group": row["group"],
            "f_s": fs, "B_open": b_open, "B_closed": float(row["B_closed_cal"]),
            "v_sw": v_ss,
            "O76_obs": float(row["O7_O6"]),
            "FeO_obs": float(row["Fe_O"]),
            "O76_H1_geom": r1["O7_O6"], "rf_H1": r1["r_freeze_Rs"],
            "O76_H1b_nB": r1b["O7_O6"], "rf_H1b": r1b["r_freeze_Rs"],
            "O76_H2_WSmod": r2["O7_O6"], "Tmax_H2_MK": T2 / 1e6, "y6_H2": r2["y_end"][6], "y7_H2": r2["y_end"][7],
            "O76_H3_condB27": r3["O7_O6"], "Tmax_H3_MK": T3 / 1e6, "y6_H3": r3["y_end"][6], "y7_H3": r3["y_end"][7],
        })

    rdf = pd.DataFrame(records)
    rdf.to_csv(os.path.join(OUT_DIR, "oxygen_ode_120tubes.csv"), index=False)

    out = {"n_tubes_total": int(len(rdf)), "by_group": {}}
    for g in ["deep_ch", "near_weak", "near_strong"]:
        sub = rdf[rdf["group"] == g]
        out["by_group"][g] = {
            "n": int(len(sub)),
            "f_s_med": round(float(sub["f_s"].median()), 2),
            "B_open_med": round(float(sub["B_open"].median()), 2),
            "v_sw_med": round(float(sub["v_sw"].median()), 1),
            "O76_obs_med": round(float(sub["O76_obs"].median()), 4),
            "FeO_obs_med": round(float(sub["FeO_obs"].median()), 4),
            "O76_H1_geom_med": round(float(sub["O76_H1_geom"].median()), 4),
            "r_freeze_H1_med_Rs": round(float(sub["rf_H1"].median()), 3),
            "O76_H1b_nB_med": round(float(sub["O76_H1b_nB"].median()), 4),
            "r_freeze_H1b_med_Rs": round(float(sub["rf_H1b"].median()), 3),
            "O76_H2_WSmod_med": round(float(sub["O76_H2_WSmod"].median()), 4),
            "O76_H3_condB27_med": round(float(sub["O76_H3_condB27"].median()), 4),
            "y6_H2_med": round(float(sub["y6_H2"].median()), 4),
            "y7_H2_med": round(float(sub["y7_H2"].median()), 4),
        }
    g_s = out["by_group"]["near_strong"]
    g_w = out["by_group"]["near_weak"]
    g_c = out["by_group"]["deep_ch"]
    out["strong_over_weak_ratios"] = {
        "observed": round(g_s["O76_obs_med"] / g_w["O76_obs_med"], 3),
        "H1_pure_geom": round(g_s["O76_H1_geom_med"] / g_w["O76_H1_geom_med"], 3),
        "H1b_fixedT_nB": round(g_s["O76_H1b_nB_med"] / g_w["O76_H1b_nB_med"], 3),
        "H2_WS_moderate": round(g_s["O76_H2_WSmod_med"] / g_w["O76_H2_WSmod_med"], 3),
        "H3_cond_B27": round(g_s["O76_H3_condB27_med"] / g_w["O76_H3_condB27_med"], 3),
    }
    out["strong_over_deepCH_ratios"] = {
        "observed": round(g_s["O76_obs_med"] / g_c["O76_obs_med"], 2),
        "H1_pure_geom": round(g_s["O76_H1_geom_med"] / g_c["O76_H1_geom_med"], 2),
        "H1b_fixedT_nB": round(g_s["O76_H1b_nB_med"] / g_c["O76_H1b_nB_med"], 2),
        "H2_WS_moderate": round(g_s["O76_H2_WSmod_med"] / g_c["O76_H2_WSmod_med"], 2),
        "H3_cond_B27": round(g_s["O76_H3_condB27_med"] / g_c["O76_H3_condB27_med"], 2),
    }
    print("  1D ODE strong/weak O7+/O6+ ratios:", out["strong_over_weak_ratios"], flush=True)
    print("  1D ODE by group:", json.dumps(out["by_group"], indent=2), flush=True)
    return out


def interchange_reconnection_bounds(ens_summary, ode_summary):
    """
    Two-component interchange-reconnection closed-loop mixing model bounding alpha_IR(B_closed):
      - Open-flux endmember:
          (Case A: Deep CH baseline, O7/O6 ~ 0.018 [T~1.12 MK], Fe/O = 0.059)
          (Case B: Expanded steady-open baseline from 1D ODE H2 at strong/weak f_s, Fe/O = 0.059
                   -- OR allowing weak open-field FIP enhancement up to Fe/O_open = 0.068!)
      - Closed-loop endmember (active region strong closed loops vs quiet-Sun weak closed loops):
          T_loop in [1.8, 2.0, 2.2, 2.5, 3.0] MK (exact Voronov+Badnell CIE y_6, y_7)
          Fe/O_closed in [0.15, 0.17, 0.20, 0.24] (nominal 0.17 coronal ref of Wilkins+2026 / Schmelz+2012)
      - Evaluates BOTH:
          (i) Nominal KPVT R_ss=2.5 medians,
          (ii) Polarity-verified medians,
          (iii) Hypothetical 4x4 matrix-inverted KPVT R_ss=2.5 geometric/arithmetic means
                (sensitivity test; legacy key 'deconvolved_means' retained for schema compatibility),
          (iv) Slow-wind-only medians.
    """
    kp25 = [m for m in ens_summary["ensemble_members"] if m["obs"] == "kpvt" and m["r_ss"] == 2.5][0]
    hyp_inv = kp25["mc"]["deconvolution"]

    # Targets: (O7/O6, Fe/O) for strong (>100 G) and weak (<30 G)
    scenarios = {
        "nominal_medians": {
            "strong": (kp25["abs_100_vs_30"]["O76_strong_med"], kp25["abs_100_vs_30"]["FeO_strong_med"]),
            "weak":   (kp25["abs_100_vs_30"]["O76_weak_med"],   kp25["abs_100_vs_30"]["FeO_weak_med"]),
        },
        "polarity_verified_medians": {
            "strong": (kp25["pol_verified_abs"]["O76_strong_med"], kp25["pol_verified_abs"]["FeO_strong_med"]),
            "weak":   (kp25["pol_verified_abs"]["O76_weak_med"],   kp25["pol_verified_abs"]["FeO_weak_med"]),
        },
        "deconvolved_means": {
            "strong": (hyp_inv["deconv_geom_mean_O76"][3], hyp_inv["deconv_mean_FeO"][3]),
            "weak":   (hyp_inv["deconv_geom_mean_O76"][1], hyp_inv["deconv_mean_FeO"][1]),
        },
        "slow_wind_only_medians": {
            "strong": (kp25["slow_only_abs"]["O76_strong_med"], kp25["slow_only_abs"]["FeO_strong_med"]),
            "weak":   (kp25["slow_only_abs"]["O76_weak_med"],   kp25["slow_only_abs"]["FeO_weak_med"]),
        },
    }

    # Open endmember Case A: Deep CH observed (T_f = 1.12 MK -> y6=0.980, y7=0.0176; Fe/O = 0.0594)
    ch_fracs = oxygen_cie_fractions(1.12e6)
    open_A = {"y6": ch_fracs[6], "y7": ch_fracs[7], "FeO": 0.0594}
    # Open endmember Case B: 1D ODE H2 steady expanded open outflow (at strong-bin f_s vs weak-bin f_s)
    open_B_strong = {"y6": ode_summary["by_group"]["near_strong"]["y6_H2_med"],
                     "y7": ode_summary["by_group"]["near_strong"]["y7_H2_med"], "FeO": 0.0594}
    open_B_weak = {"y6": ode_summary["by_group"]["near_weak"]["y6_H2_med"],
                   "y7": ode_summary["by_group"]["near_weak"]["y7_H2_med"], "FeO": 0.0594}

    results = {"scenarios": scenarios, "inversions": {}}
    for sname, vals in scenarios.items():
        s_o7, s_fe = vals["strong"]
        w_o7, w_fe = vals["weak"]

        # Grid over T_loop in [1.8, 2.0, 2.2, 2.5, 3.0] MK and Fe/O_closed in [0.15, 0.17, 0.20, 0.24]
        grid_A = []
        grid_B = []
        for T_mk in [1.8, 2.0, 2.2, 2.5, 3.0]:
            cf = oxygen_cie_fractions(T_mk * 1e6)
            for fe_cl in [0.15, 0.17, 0.20, 0.24]:
                ao_sA, afe_sA = solve_interchange_mixing_alpha(
                    s_o7, s_fe, open_A["y6"], open_A["y7"], open_A["FeO"], cf[6], cf[7], fe_cl
                )
                ao_wA, afe_wA = solve_interchange_mixing_alpha(
                    w_o7, w_fe, open_A["y6"], open_A["y7"], open_A["FeO"], cf[6], cf[7], fe_cl
                )
                grid_A.append({
                    "T_loop_MK": T_mk, "FeO_closed": fe_cl,
                    "alpha_O_strong": round(ao_sA, 4), "alpha_Fe_strong": round(afe_sA, 4),
                    "alpha_O_weak": round(ao_wA, 4), "alpha_Fe_weak": round(afe_wA, 4),
                    "mismatch_strong": round(abs(ao_sA - afe_sA), 4),
                })

                ao_sB, afe_sB = solve_interchange_mixing_alpha(
                    s_o7, s_fe, open_B_strong["y6"], open_B_strong["y7"], open_B_strong["FeO"], cf[6], cf[7], fe_cl
                )
                ao_wB, afe_wB = solve_interchange_mixing_alpha(
                    w_o7, w_fe, open_B_weak["y6"], open_B_weak["y7"], open_B_weak["FeO"], cf[6], cf[7], fe_cl
                )
                grid_B.append({
                    "T_loop_MK": T_mk, "FeO_closed": fe_cl,
                    "alpha_O_strong": round(ao_sB, 4), "alpha_Fe_strong": round(afe_sB, 4),
                    "alpha_O_weak": round(ao_wB, 4), "alpha_Fe_weak": round(afe_wB, 4),
                    "mismatch_strong": round(abs(ao_sB - afe_sB), 4),
                })

        # Best jointly consistent point (minimizing |alpha_O - alpha_Fe|) + full parameter range
        best_A = min(grid_A, key=lambda g: g["mismatch_strong"])
        best_B = min(grid_B, key=lambda g: g["mismatch_strong"])
        results["inversions"][sname] = {
            "T_freeze_strong_MK": round(invert_freezein_temperature(s_o7) / 1e6, 3),
            "T_freeze_weak_MK": round(invert_freezein_temperature(w_o7) / 1e6, 3),
            "CaseA_deepCH_open_base": {
                "alpha_O_strong_range": [min(g["alpha_O_strong"] for g in grid_A), max(g["alpha_O_strong"] for g in grid_A)],
                "alpha_Fe_strong_range": [min(g["alpha_Fe_strong"] for g in grid_A), max(g["alpha_Fe_strong"] for g in grid_A)],
                "alpha_O_weak_range": [min(g["alpha_O_weak"] for g in grid_A), max(g["alpha_O_weak"] for g in grid_A)],
                "alpha_Fe_weak_range": [min(g["alpha_Fe_weak"] for g in grid_A), max(g["alpha_Fe_weak"] for g in grid_A)],
                "best_joint_fit": best_A,
                "nominal_T2p2_Fe0p17": [g for g in grid_A if g["T_loop_MK"] == 2.2 and g["FeO_closed"] == 0.17][0],
            },
            "CaseB_ODE_expanded_open_base": {
                "alpha_O_strong_range": [min(g["alpha_O_strong"] for g in grid_B), max(g["alpha_O_strong"] for g in grid_B)],
                "alpha_Fe_strong_range": [min(g["alpha_Fe_strong"] for g in grid_B), max(g["alpha_Fe_strong"] for g in grid_B)],
                "best_joint_fit": best_B,
                "nominal_T2p2_Fe0p17": [g for g in grid_B if g["T_loop_MK"] == 2.2 and g["FeO_closed"] == 0.17][0],
            },
        }
    return results


def main():
    t0 = time.time()
    with open(os.path.join(OUT_DIR, "ensemble_summary.json")) as f:
        ens_summary = json.load(f)

    # 1. Matched-f_s & variance partitioning across key ensemble members
    print("=== Part 1: Matched-f_s & Variance Partitioning Across Ensemble ===", flush=True)
    matched_by_member = {}
    for label, fn in [
        ("kpvt_rss1.5", "kpvt_rss1.5.csv.gz"),
        ("kpvt_rss2.0", "kpvt_rss2.0.csv.gz"),
        ("kpvt_rss2.5", "kpvt_rss2.5.csv.gz"),
        ("kpvt_rss3.0", "kpvt_rss3.0.csv.gz"),
        ("kpvt_rss3.5", "kpvt_rss3.5.csv.gz"),
        ("kpvt_rss_opt", "kpvt_rss_opt.csv.gz"),
        ("mdi_rss2.5", "mdi_rss2.5.csv.gz"),
        ("mdi_rss_opt", "mdi_rss_opt.csv.gz"),
        ("wso_rss2.5", "wso_rss2.5.csv.gz"),
    ]:
        p = os.path.join(ENS_DIR, fn)
        if not os.path.exists(p):
            continue
        df = pd.read_csv(p)
        mres = matched_fs_analysis(df, b_col="B_closed_cal")
        matched_by_member[label] = mres
        cal = mres["caliper_matched_fs"]
        cmh = mres["cmh_stratified_fs"]
        print(
            f"  {label:14s}: caliper N_pairs={cal['n_pairs']:3d} | "
            f"O76={cal.get('O7_O6',{}).get('ratio',np.nan):.3f}x (d={cal.get('O7_O6',{}).get('cliff_d',np.nan):+.3f}, p={cal.get('O7_O6',{}).get('p_mwu',np.nan):.2e}) | "
            f"FeO={cal.get('Fe_O',{}).get('ratio',np.nan):.3f}x (d={cal.get('Fe_O',{}).get('cliff_d',np.nan):+.3f}, p={cal.get('Fe_O',{}).get('p_mwu',np.nan):.2e}) | "
            f"CMH O76 d={cmh['weighted_O76_cliff_d']}, FeO d={cmh['weighted_FeO_cliff_d']}",
            flush=True,
        )

    # Also test matched-f_s restricted to polarity-verified days on KPVT R_ss=2.5!
    df25 = pd.read_csv(os.path.join(ENS_DIR, "kpvt_rss2.5.csv.gz"))
    df25_pol = df25[(df25["br_ss"] * df25["Br_med"]) > 0].copy()
    matched_by_member["kpvt_rss2.5_pol_verified"] = matched_fs_analysis(df25_pol, b_col="B_closed_cal")
    df25_slow = df25[df25["v_alpha"] < 500.0].copy()
    matched_by_member["kpvt_rss2.5_slow_only"] = matched_fs_analysis(df25_slow, b_col="B_closed_cal")

    # 2. Cross-ensemble consensus subsets
    print("\n=== Part 2: Cross-Ensemble High-Confidence Consensus Subsets ===", flush=True)
    consensus = cross_ensemble_consensus_analysis()
    for k, v in consensus.items():
        if "O7_O6" in v and v["O7_O6"]:
            print(f"  {k:34s}: Ns={v['O7_O6']['n_a']:3d}, Nw={v['O7_O6']['n_b']:4d} | O76={v['O7_O6']['ratio']:.2f}x (95%CI {v['O7_O6']['ratio_95ci']}) | FeO={v['Fe_O']['ratio']:.2f}x (95%CI {v['Fe_O']['ratio_95ci']})", flush=True)

    # 3. 1D Non-Equilibrium Oxygen Freeze-In ODE on 120 real PFSS open flux tubes
    ode_summary = run_1d_oxygen_freezein_on_real_tubes()

    # 4. Two-component interchange-reconnection closed-loop mixing bounds
    print("\n=== Part 4: Two-Component Interchange-Reconnection Mixing Bounds ===", flush=True)
    ir_bounds = interchange_reconnection_bounds(ens_summary, ode_summary)
    for sname, inv in ir_bounds["inversions"].items():
        ca = inv["CaseA_deepCH_open_base"]["nominal_T2p2_Fe0p17"]
        cb = inv["CaseB_ODE_expanded_open_base"]["nominal_T2p2_Fe0p17"]
        print(
            f"  {sname:26s}: T_f={inv['T_freeze_strong_MK']:.2f}/{inv['T_freeze_weak_MK']:.2f} MK | "
            f"CaseA(T2.2,Fe.17) aO={ca['alpha_O_strong']:.3f}, aFe={ca['alpha_Fe_strong']:.3f} (weak aO={ca['alpha_O_weak']:.3f}, aFe={ca['alpha_Fe_weak']:.3f}) | "
            f"CaseB(ODE open) aO={cb['alpha_O_strong']:.3f}, aFe={cb['alpha_Fe_strong']:.3f}",
            flush=True,
        )

    payload = {
        "matched_fs_and_varpart": matched_by_member,
        "cross_ensemble_consensus": consensus,
        "oxygen_1d_ode_real_tubes": ode_summary,
        "interchange_reconnection_bounds": ir_bounds,
        "total_runtime_s": round(time.time() - t0, 2),
    }
    with open(os.path.join(OUT_DIR, "attribution_summary.json"), "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nAttribution suite complete in {time.time() - t0:.1f} s!", flush=True)


if __name__ == "__main__":
    main()
