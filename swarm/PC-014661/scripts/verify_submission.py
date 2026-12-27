#!/usr/bin/env python3
"""Independent zero-network verification suite for the PC-014661 submission.

Runs in ~1 s without importing analyze_damip_feedback.py and verifies:
  1. All required data bundles, pinned rebuild scripts, figures, and docs exist.
  2. Structural integrity of data/damip_bundle.npz (486 arrays) and data/obs_sst_compact.npz (31 arrays).
  3. Machine-precision closure bounds recorded in results_summary.json.
  4. Independent re-derivation (from raw NPZ/CSV inputs) of:
     - All 7 Smith full-DAMIP models' hist-GHG, hist-aer, hist-nat, and hist-nat-volc OLS feedbacks (< 1e-10).
     - Exact 7-model MMM 30-yr rolling bridge (GHG+aer, Full+nat own, Salvi Eq. 9) (< 1e-10).
     - Real-world 1750-2024 median 2-layer EBM OLS weights (1950-1979 & 1980-2024) (< 1e-10).
  5. Document/figure/JSON consistency checks.

Usage:
  python3 scripts/verify_submission.py
"""
import hashlib
import json
import os
import re
import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.stats import pearsonr

SUB_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(SUB_DIR, "data")


def ols_slope(y, x):
    xc = x - np.mean(x)
    return float(np.dot(y - np.mean(y), xc) / np.dot(xc, xc))


def rms_centered(a):
    return float(np.sqrt(np.mean((a - np.mean(a)) ** 2)))


def run_2l_ebm(F, lam, C, C0, gam, eps):
    M = np.array([[(lam - eps * gam) / C, (eps * gam) / C], [gam / C0, -gam / C0]])
    E = expm(M)
    B = np.linalg.inv(M) @ (E - np.eye(2)) @ np.array([1.0 / C, 0.0])
    x = np.zeros(2)
    T = np.empty(len(F), dtype=float)
    for i, fv in enumerate(F):
        x = E @ x + B * fv
        T[i] = x[0]
    return T


def main():
    # 1. File presence check
    required_files = [
        "analyze_damip_feedback.py", "results_summary.json",
        "solution.md", "result.json", "ISSUE.md", "RESPONSE.md",
        "fig1_agent_feedbacks_and_efficacies.png",
        "fig2_exact_decomposition_timeseries.png",
        "fig3_model_epoch_attribution.png",
        "fig4_gf_mechanism_and_pattern.png",
        "fig5_real_world_mc_and_convergence.png",
        "fig6_salvi2023_mmm_and_volcanic_bridge.png",
        "data/damip_bundle.npz", "data/obs_sst_compact.npz", "data/gf_native.npz",
        "data/AR6_ERF_1750-2019.csv", "data/ERF_best_1750-2024.csv",
        "data/ERF_ssp245_pc05.csv", "data/ERF_ssp245_pc95.csv",
        "data/cmip6_twolayer.csv", "data/smith2020_rfmip.csv",
        "scripts/build_damip_bundle.py", "scripts/damip_manifest.json",
        "scripts/build_obs_sst_compact.py", "scripts/README.md",
    ]
    for rel in required_files:
        p = os.path.join(SUB_DIR, rel)
        assert os.path.isfile(p) and os.path.getsize(p) > 0, f"Missing or empty: {rel}"

    # 2. Bundle SHA-256 & array structural integrity
    expected_sha256 = {
        "data/damip_bundle.npz": "c46f78e94cb64d1deeeefffa7ea5f7931872d4266454011285e4c70c79be959e",
        "data/obs_sst_compact.npz": "9019de2dcf03a91b0c0b9364d1215778e3087e9952b512772a038b9c2cfb3d2c",
        "data/gf_native.npz": "1a184a3a07f3b7002dbec857f1f1927e9d1682db545c859eb5404f5bb9a479b0",
        "data/AR6_ERF_1750-2019.csv": "420e5b0bb96d6b19eed6bf1f1e890bf6f9e8548f29b6600c628c80a7e66ed63e",
        "data/ERF_best_1750-2024.csv": "8128bcd5ed5a59f9f57eca8e4fde6ed90f316e0d9962e5b978f28f01cbebdbd1",
        "data/ERF_ssp245_pc05.csv": "49ee66e205b6b3f4e4d85abcbc33f413fcfe1e28f5d8c373bdadc401912bc03b",
        "data/ERF_ssp245_pc95.csv": "b900f1d46d95bc10c3bb94912059c3554f7518d0cf01f0a511039592782c5f22",
        "data/cmip6_twolayer.csv": "16f11b8b90704485918a407c18d46394315bb0d10e643714ddcc7360b106915e",
        "data/smith2020_rfmip.csv": "619ae9624d65d37f9fdade2900df7720f8f93ee2203e004b5da196c46fede7fe",
    }
    for rel, exp_h in expected_sha256.items():
        h = hashlib.sha256()
        with open(os.path.join(SUB_DIR, rel), "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        assert h.hexdigest() == exp_h, f"SHA-256 mismatch on {rel}: {h.hexdigest()} != {exp_h}"

    damip = np.load(os.path.join(DATA_DIR, "damip_bundle.npz"), allow_pickle=True)
    obs = np.load(os.path.join(DATA_DIR, "obs_sst_compact.npz"), allow_pickle=True)
    assert len(damip.files) == 486, f"Expected 486 DAMIP arrays, got {len(damip.files)}"
    assert len(obs.files) == 31, f"Expected 31 obs arrays, got {len(obs.files)}"
    assert len(damip["models"]) == 10, f"Expected 10 models, got {len(damip['models'])}"

    # 3. Closure bounds & JSON validity
    with open(os.path.join(SUB_DIR, "results_summary.json")) as f:
        res = json.load(f)
    with open(os.path.join(SUB_DIR, "result.json")) as f:
        rjson = json.load(f)
    assert rjson["verdict"] == "partial"
    assert res["metadata"]["max_algebraic_closure_err"] < 1e-13
    assert res["metadata"]["max_weight_sum_err"] < 1e-14
    assert res["multimodel_epoch_attribution"]["forcing_free_gf_rolling30"]["max_closure_err"] < 1e-14
    dyn_ebm = res["real_world"]["mc_full_mix_sensitivities"]["dynamic_agent_feedback_ebm"]
    for sk in ("baseline_ols_nat", "eiv_deattenuated_nat", "mmm7_deattenuated_nat"):
        assert dyn_ebm[sk]["dynamic_agent_lamk"]["rolling_30yr_rms_wc_1900_2024"]["p50"] < dyn_ebm[sk]["linear_shared_lamg"]["rolling_30yr_rms_wc_1900_2024"]["p50"]

    # 4a. Independent re-derivation of 7 Smith full-DAMIP models & 7-model MMM bridge
    ar6 = pd.read_csv(os.path.join(DATA_DIR, "AR6_ERF_1750-2019.csv")).set_index("year")
    smith = pd.read_csv(os.path.join(DATA_DIR, "smith2020_rfmip.csv")).set_index("model")
    yrs = np.arange(1850, 2015)
    f_g = (ar6.loc[yrs, "co2"] + ar6.loc[yrs, "ch4"] + ar6.loc[yrs, "n2o"] + ar6.loc[yrs, "other_wmghg"]).values
    f_g = f_g - f_g[0]
    f_a = (ar6.loc[yrs, "aerosol-radiation_interactions"] + ar6.loc[yrs, "aerosol-cloud_interactions"]).values
    f_a = f_a - f_a[0]
    f_n = (ar6.loc[yrs, "solar"] + ar6.loc[yrs, "volcanic"]).values
    f_n = f_n - f_n[0]
    f_o = (ar6.loc[yrs, "o3"] + ar6.loc[yrs, "h2o_stratospheric"] + ar6.loc[yrs, "contrails"]
           + ar6.loc[yrs, "bc_on_snow"] + ar6.loc[yrs, "land_use"]).values
    f_o = f_o - f_o[0]
    volc_mask = ar6.loc[yrs, "volcanic"].values < 0.0

    smith7 = res["metadata"]["smith_nat_models"]
    assert len(smith7) == 7
    m_series = {}
    max_fb_diff = 0.0
    for m in smith7:
        tp = damip[f"{m}__piControl_tas_gm"].astype(float)
        np_ = (damip[f"{m}__piControl_rsdt_gm"] - damip[f"{m}__piControl_rsut_gm"] - damip[f"{m}__piControl_rlut_gm"]).astype(float)
        idx_p = np.arange(len(tp), dtype=float)
        bT, bN = ols_slope(tp, idx_p), ols_slope(np_, idx_p)
        Fg = f_g * (float(smith.loc[m, "WMGHGs"]) / f_g[-1]); Fg -= Fg[:30].mean()
        Fa = f_a * (float(smith.loc[m, "Aerosols"]) / f_a[-1]); Fa -= Fa[:30].mean()
        Fn = f_n.copy(); Fn -= Fn[:30].mean()
        Fh = Fg + Fa + Fn + (f_o - f_o[:30].mean())
        ti = np.arange(len(yrs), dtype=float)
        d = {}
        for exp, F in (("historical", Fh), ("hist-GHG", Fg), ("hist-aer", Fa), ("hist-nat", Fn)):
            T = damip[f"{m}__{exp}_tas_gm"].astype(float).mean(axis=0) - bT * ti; T -= T[:30].mean()
            N = (damip[f"{m}__{exp}_rsdt_gm"] - damip[f"{m}__{exp}_rsut_gm"] - damip[f"{m}__{exp}_rlut_gm"]).astype(float).mean(axis=0) - bN * ti
            N -= N[:30].mean()
            d[exp] = (T, N - F)
        m_series[m] = d
        rm = res["model_results"][m]
        for exp in ("hist-GHG", "hist-aer", "hist-nat"):
            val = ols_slope(d[exp][1], d[exp][0])
            max_fb_diff = max(max_fb_diff, abs(val - rm["lam_bar_ols_A1"][exp]))
        val_nv = ols_slope(d["hist-nat"][1][volc_mask], d["hist-nat"][0][volc_mask])
        max_fb_diff = max(max_fb_diff, abs(val_nv - rm["lam_nat_volc_A1"]))
    assert max_fb_diff < 1e-10, f"Agent feedback mismatch: {max_fb_diff}"

    # 4b. Independent 7-model MMM 30-yr bridge verification
    T_mmm = {e: np.mean([m_series[m][e][0] for m in smith7], axis=0) for e in ("historical", "hist-GHG", "hist-aer", "hist-nat")}
    R_mmm = {e: np.mean([m_series[m][e][1] for m in smith7], axis=0) for e in ("historical", "hist-GHG", "hist-aer", "hist-nat")}
    lg_m = ols_slope(R_mmm["hist-GHG"], T_mmm["hist-GHG"])
    la_m = ols_slope(R_mmm["hist-aer"], T_mmm["hist-aer"])
    ln_m = ols_slope(R_mmm["hist-nat"], T_mmm["hist-nat"])
    Ts_m = T_mmm["hist-GHG"] + T_mmm["hist-aer"] + T_mmm["hist-nat"]
    R_ga = lg_m * T_mmm["hist-GHG"] + la_m * T_mmm["hist-aer"] + lg_m * T_mmm["hist-nat"]
    R_fn = lg_m * T_mmm["hist-GHG"] + la_m * T_mmm["hist-aer"] + ln_m * T_mmm["hist-nat"]
    R_e9 = lg_m * T_mmm["hist-GHG"] + la_m * T_mmm["hist-aer"] + R_mmm["hist-nat"]
    lh, lga, lfn, le9 = [], [], [], []
    for i in range(len(yrs) - 29):
        sl = slice(i, i + 30)
        lh.append(ols_slope(R_mmm["historical"][sl], T_mmm["historical"][sl]))
        lga.append(ols_slope(R_ga[sl], Ts_m[sl]))
        lfn.append(ols_slope(R_fn[sl], Ts_m[sl]))
        le9.append(ols_slope(R_e9[sl], Ts_m[sl]))
    lh, lga, lfn, le9 = map(np.array, (lh, lga, lfn, le9))
    mmm_ref = res["salvi2023_mmm_comparison"]["smith7_with_nat_A1"]["window_30yr"]["all_1879_2014"]
    max_mmm_diff = max(
        abs(rms_centered(lga) / rms_centered(lh) - mmm_ref["mix_ghg_aer"]["ratio_rms_to_hist"]),
        abs(rms_centered(lfn) / rms_centered(lh) - mmm_ref["mix_full_own"]["ratio_rms_to_hist"]),
        abs(rms_centered(le9) / rms_centered(lh) - mmm_ref["salvi_eq9"]["ratio_rms_to_hist"]),
        abs(pearsonr(lfn, lh)[0] - mmm_ref["mix_full_own"]["r"]),
        abs(pearsonr(le9, lh)[0] - mmm_ref["salvi_eq9"]["r"]),
    )
    assert max_mmm_diff < 1e-10, f"MMM bridge mismatch: {max_mmm_diff}"

    # 4c. Independent real-world 2L-EBM weights verification
    eb = pd.read_csv(os.path.join(DATA_DIR, "ERF_best_1750-2024.csv"), index_col=0)
    eb.index = np.floor(eb.index.values).astype(int)
    twol = pd.read_csv(os.path.join(DATA_DIR, "cmip6_twolayer.csv"), index_col=0)
    med = twol.median(numeric_only=True)
    y_eb = np.arange(1750, 2025)
    args = (-abs(med["lamg"]), med["cmix"], med["cdeep"], med["gamma_2l"], med["eff"])
    T_tot = run_2l_ebm(eb.loc[1750:2024, "total"].values, *args)
    T_aer = run_2l_ebm(eb.loc[1750:2024, "aerosol"].values, *args)
    T_nat = run_2l_ebm((eb.loc[1750:2024, "solar"] + eb.loc[1750:2024, "volcanic"]).values, *args)
    w_ref = res["real_world"]["weights_median_2l"]
    max_ebm_diff = 0.0
    for tag, y0, y1 in (("1950_79", 1950, 1979), ("1980_24", 1980, 2024)):
        mk = (y_eb >= y0) & (y_eb <= y1)
        vt = float(np.var(T_tot[mk]))
        sa = float(np.cov(T_aer[mk], T_tot[mk], bias=True)[0, 1] / vt)
        sn = float(np.cov(T_nat[mk], T_tot[mk], bias=True)[0, 1] / vt)
        max_ebm_diff = max(max_ebm_diff, abs(sa - w_ref[f"s_aer_ols_{tag}"]), abs(sn - w_ref[f"s_nat_ols_{tag}"]))
    assert max_ebm_diff < 1e-10, f"EBM weight mismatch: {max_ebm_diff}"

    # 5. Markdown image & RESPONSE length checks
    with open(os.path.join(SUB_DIR, "solution.md")) as f:
        sol_txt = f.read()
    for im in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", sol_txt):
        assert os.path.isfile(os.path.join(SUB_DIR, im)), f"Missing referenced image: {im}"
    with open(os.path.join(SUB_DIR, "RESPONSE.md")) as f:
        resp_words = len(f.read().split())
    assert resp_words <= 620, f"RESPONSE.md unexpectedly long: {resp_words} words"

    print(
        f"PASS: all 25 files present (9/9 data SHA-256 verified); damip_bundle={len(damip.files)} arrays, "
        f"obs_sst_compact={len(obs.files)} arrays; "
        f"closure={res['metadata']['max_algebraic_closure_err']:.2e}, "
        f"GF_closure={res['multimodel_epoch_attribution']['forcing_free_gf_rolling30']['max_closure_err']:.2e}; "
        f"independent diffs: fb={max_fb_diff:.2e}, mmm={max_mmm_diff:.2e}, ebm={max_ebm_diff:.2e}; "
        f"RESPONSE={resp_words} words."
    )


if __name__ == "__main__":
    main()
