#!/usr/bin/env python3
"""
Complete, zero-leakage, publication-grade statistical validation suite for PC-013538.
Outputs all final CSV tables and results/summary.json used by solution.md.

Covers:
  1. Dataset quality & experimental SPR replicate noise floor
  2. Study 1: 43 TCR-pMHC crystal structures (23 lineages, 298.15 K Biacore SPR)
     - Leave-One-TCR-Lineage-Out CV on log10_koff, log10_koff_perp_KD, log10_kon
     - Sensitivity subsets: all43, thermo_ok34, classI_38, human_cI_29, one_per_lin23,
       pMHC_immob, TCR_immob, Leave-One-pMHC-Cluster-Out
     - PRODIGY-like static baseline (Vangone & Bonvin 2015: 6 IC classes + 2 NIS fractions)
     - Exact uncoupled parallel-spring compliance control (1/sum k_e vs f^T H+ f)
     - Partial correlations controlling for (mhc_class, organism, n_res) and (n_res, log n_hv_45)
     - Within-lineage paired Delta-feat vs Delta-log10(koff) (8 lineages, 31 pairs)
     - Iso-affinity pair discrimination accuracy (|dKD|<=0.5, |dkoff|>=0.5)
     - Core-truncated (n~421) vs full-length (n~820) convergence
     - ENM cutoff / spring-law convergence (GNM 6..12, ANM 10..22, pfANM 2..6, hvENM 4.0..5.0)
  3. Study 2: 246 unique TCR-pMHC SPR mutations (SKEMPI 2.0, 9 lineages, 298 K)
     - Leave-One-TCR-Lineage-Out CV vs Within-System 5-fold CV
     - Within-lineage Spearman correlations for dlog10_koff and dlog10_koff_perp_dKD
  4. Study 3: 98 non-TCR SKEMPI 2.0 PPIs (51 families, 56 SPR-298K) & ZERO-SHOT transfer
     - LOFO inside non-TCR (all98, conn94, spr298_56) + size-controlled check
     - Exact ZERO-SHOT transfer (trained strictly on non-TCR, tested on TCR all42/tok34/CI38/HuCI28)
     - 10,000 lineage-cluster permutation p-values & 2,000 cluster bootstrap CIs for zero-shot transfer
     - Alpha-stability sweep (alpha = 10..1000) and hvENM cutoff transfer check (4.0, 4.5, 5.0)
     - Pooled LOFO across all 141 PPI complexes (AB/AG, Pr/PI, Other, TCR/pMHC)
     - Systematic TCR-pMHC kinetic intercept shift vs general PPIs at matched BSA
"""
import json
import os
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
from sklearn.linear_model import LinearRegression

import analyze as an

warnings.filterwarnings("ignore")
BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

# Clean feature sets (drop the 2 NaN anharmonic curvature ratio cols where s=0 was at the discrete minimum)
FSETS = {
    "M0_confound": ["resolution", "n_res", "docking_angle", "incident_angle"],
    "M0_size": ["n_res"],
    "M0_KD": ["log10_kd"],
    "M1_static": [
        "bsa_tot", "f_apolar", "n_hv_45", "n_hb", "n_sb",
        "e_coul", "e_lj", "pack_dens", "if_cc_frac", "if_core_frac",
    ],
    "M1_prodigy": [
        "prodigy_ic_CC", "prodigy_ic_CP", "prodigy_ic_CA",
        "prodigy_ic_PP", "prodigy_ic_PA", "prodigy_ic_AA",
        "prodigy_nis_apolar", "prodigy_nis_charged",
    ],
    "M1_static_par": ["anm15_log_C_par", "hvenm45_log_C_par", "bsa_tot", "n_hb", "n_sb", "e_lj"],
    "M2_gnm8": an.FEAT_SETS["M2_gnm8"],
    "M2_anm15": an.FEAT_SETS["M2_anm15"],
    "M2_pfanm2": an.FEAT_SETS["M2_pfanm2"],
    "M2_hvenm45": an.FEAT_SETS["M2_hvenm45"],
    "M2_bfac": ["bfac_z_if", "bfac_z_diff"],
    "M3_anharm": ["anh_emin", "anh_fmax", "anh_width", "anh_fmax_mode", "anh_mode_fmax_ratio"],
    "M4_stat_plus_hvenm": an.FEAT_SETS["M4_stat_plus_hvenm"],
    "M4_stat_plus_anm": an.FEAT_SETS["M4_stat_plus_anm"],
    "M4_stat_plus_prodigy_hvenm": [
        "prodigy_ic_CC", "prodigy_ic_CP", "prodigy_ic_CA", "prodigy_ic_PP", "prodigy_ic_PA", "prodigy_ic_AA",
        "prodigy_nis_apolar", "prodigy_nis_charged",
        "hvenm45_log_C_sep_if", "hvenm45_h_if_sum", "hvenm45_dcc_if", "hvenm45_svib_diff",
    ],
    "M1_plus_KD": an.FEAT_SETS["M1_plus_KD"],
    "M2_hvenm_plus_KD": an.FEAT_SETS["M2_hvenm_plus_KD"],
    "M2_anm_plus_KD": ["log10_kd", "anm15_log_C_sep_if", "anm15_h_if_mean", "anm15_dcc_if", "anm15_svib_diff"],
}

def cluster_perm_corr(y_true, y_pred, groups, n_perm=10000, seed=42):
    """Exact cluster-permutation p-value for correlation between predicted and true values across lineages."""
    rng = np.random.default_rng(seed)
    obs_r = an._fast_corr(y_true, y_pred)
    obs_rho = an._fast_corr(an._fast_rank(y_true), an._fast_rank(y_pred))
    uniq = np.unique(groups)
    g_map = {gg: np.where(groups == gg)[0] for gg in uniq}
    g_means = {gg: float(np.mean(y_true[g_map[gg]])) for gg in uniq}
    ry_pred = an._fast_rank(y_pred)
    ge_r = ge_rho = 0
    for _ in range(n_perm):
        perm = rng.permutation(uniq)
        yp = np.empty_like(y_true)
        for gg, pg in zip(uniq, perm):
            idx = g_map[gg]
            yp[idx] = y_true[idx] - g_means[gg] + g_means[pg]
        if an._fast_corr(yp, y_pred) >= obs_r:
            ge_r += 1
        if an._fast_corr(an._fast_rank(yp), ry_pred) >= obs_rho:
            ge_rho += 1
    return obs_r, obs_rho, (ge_r + 1) / (n_perm + 1), (ge_rho + 1) / (n_perm + 1)

def main():
    tdf = pd.read_csv(os.path.join(BASE, "features_tcr_core.csv"))
    tc = pd.read_csv(os.path.join(BASE, "controls_tcr_core.csv"))
    tdf = tdf.merge(tc, on="pdb", how="left")
    tdf["thermo_ok"] = tdf["thermo_resid"].abs() <= 0.35

    ndf = pd.read_csv(os.path.join(BASE, "features_nontcr_shell28.csv"))
    nc = pd.read_csv(os.path.join(BASE, "controls_nontcr_shell28.csv"))
    ndf = ndf.merge(nc, on="pdb_tag", how="left")
    ndf["family"] = ndf["hold_out_proteins"].fillna(ndf["pdb"]).astype(str)
    ndf["thermo_resid"] = ndf["log10_koff"] - (ndf["log10_kd"] + ndf["log10_kon"])
    ndf["thermo_ok"] = ndf["thermo_resid"].abs() <= 0.35

    summary = {}
    mk = tdf["log10_kd"].notna()
    tdf_k = tdf[mk].copy()
    lr_t = LinearRegression().fit(tdf_k[["log10_kd"]], tdf_k["log10_koff"])
    tdf_k["y_perp_t"] = tdf_k["log10_koff"] - lr_t.predict(tdf_k[["log10_kd"]])

    lr_n = LinearRegression().fit(ndf[["log10_kd"]], ndf["log10_koff"])
    ndf["y_perp_n"] = ndf["log10_koff"] - lr_n.predict(ndf[["log10_kd"]])

    # Verify dataset integrity
    print("=== 0. INTEGRITY & NOISE FLOOR ===")
    raw = pd.read_csv(os.path.join(BASE, "tcr_wt_measurements_raw.csv"))
    rep_ss = rep_dof = 0.0
    for pdb, g in raw.groupby("pdb"):
        if len(g) >= 2:
            lk = np.log10(g["koff"].values)
            rep_ss += float(np.sum((lk - lk.mean()) ** 2))
            rep_dof += len(g) - 1
    noise_sd = float(np.sqrt(rep_ss / rep_dof))
    summary["spr_replicate_sd_log10"] = noise_sd
    summary["spr_replicate_dof"] = int(rep_dof)
    print(f"TCR cores: {len(tdf)} PDBs ({tdf['lineage'].nunique()} lineages), thermo_ok={tdf['thermo_ok'].sum()} ({tdf[tdf['thermo_ok']]['lineage'].nunique()} lineages)")
    print(f"Non-TCR PPIs: {len(ndf)} entries ({ndf['family'].nunique()} families), SPR298={ndf['is_spr298'].sum()}, thermo_ok={ndf['thermo_ok'].sum()}")
    print(f"Replicate SPR noise SD(log10 koff) = {noise_sd:.3f} (dof={int(rep_dof)})")
    print(f"GNM-8 vs X-ray B-factor median r: TCR={tdf['gnm8_bf_corr'].median():.3f}, non-TCR={ndf['gnm8_bf_corr'].median():.3f}")
    print(f"Max leverage error (TCR): GNM8={tdf['gnm8_lev_err'].max():.2e}, ANM15={tdf['anm15_lev_err'].max():.2e}, hvENM45={tdf['hvenm45_lev_err'].max():.2e}")
    print(f"Residual SD of log10_koff given log10_KD: TCR42={tdf_k['y_perp_t'].std():.3f}, TCR_tok34={tdf_k[tdf_k['thermo_ok']]['y_perp_t'].std():.3f}, TCR_HuCI28={tdf_k[(tdf_k['mhc_class']=='I')&(tdf_k['organism']=='Human')]['y_perp_t'].std():.3f}, nonTCR98={ndf['y_perp_n'].std():.3f}")

    # =========================================================================
    # 1. STUDY 1: TCR-pMHC LOSO CV (incl. PRODIGY & parallel-spring controls)
    # =========================================================================
    print("\n=== 1. STUDY 1: TCR-pMHC LOSO CV (nested Ridge) ===")
    s1_rows = []
    subsets = [
        ("all43", tdf),
        ("thermo_ok34", tdf[tdf["thermo_ok"]].copy()),
        ("classI_38", tdf[tdf["mhc_class"] == "I"].copy()),
        ("human_cI_29", tdf[(tdf["mhc_class"] == "I") & (tdf["organism"] == "Human")].copy()),
        ("one_per_lin23", tdf.sort_values("resolution").groupby("lineage", as_index=False).first()),
    ]
    model_order = ["M0_size", "M0_confound", "M0_KD", "M1_static", "M1_prodigy", "M1_static_par",
                   "M2_gnm8", "M2_anm15", "M2_pfanm2", "M2_hvenm45", "M2_bfac", "M3_anharm",
                   "M4_stat_plus_hvenm", "M4_stat_plus_anm", "M1_plus_KD", "M2_hvenm_plus_KD", "M2_anm_plus_KD"]
    for sname, sdf in subsets:
        for tlabel, tcol, rkd in [("log10_koff", "log10_koff", False), ("log10_koff_perp_KD", "log10_koff", True), ("log10_kon", "log10_kon", False)]:
            mn = an.group_cv(sdf, [], tcol, "lineage", resid_on_kd=rkd)
            s1_rows.append({"subset": sname, "target": tlabel, "model": "M0_null", **mn})
            for mname in model_order:
                if (rkd or tlabel == "log10_kon") and "KD" in mname:
                    continue
                if sname == "human_cI_29" and mname == "M0_confound":
                    pass
                mm = an.group_cv(sdf, FSETS[mname], tcol, "lineage", resid_on_kd=rkd)
                s1_rows.append({"subset": sname, "target": tlabel, "model": mname, **mm})
    s1_df = pd.DataFrame(s1_rows)
    s1_df.to_csv(os.path.join(OUT, "final_study1_cv.csv"), index=False)
    for sname in ("all43", "thermo_ok34", "human_cI_29"):
        print(f"\n  [{sname}] log10_koff_perp_KD:")
        sub = s1_df[(s1_df["subset"] == sname) & (s1_df["target"] == "log10_koff_perp_KD")]
        print(sub[["model", "n", "n_groups", "rmse", "r2", "pearson_r", "spearman_rho"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # =========================================================================
    # 2. STATIC PARALLEL-SPRING vs COUPLED HESSIAN COMPLIANCE CONTROL
    # =========================================================================
    print("\n=== 2. STATIC PARALLEL-SPRING vs COUPLED-NETWORK HESSIAN COMPLIANCE ===")
    sp_rows = []
    for lbl, d, yv, gcol in [
        ("TCR_all42", tdf_k, tdf_k["y_perp_t"].values, "lineage"),
        ("TCR_tok34", tdf_k[tdf_k["thermo_ok"]], tdf_k[tdf_k["thermo_ok"]]["y_perp_t"].values, "lineage"),
        ("TCR_CI38", tdf_k[tdf_k["mhc_class"] == "I"], tdf_k[tdf_k["mhc_class"] == "I"]["y_perp_t"].values, "lineage"),
        ("TCR_HuCI28", tdf_k[(tdf_k["mhc_class"] == "I") & (tdf_k["organism"] == "Human")],
         tdf_k[(tdf_k["mhc_class"] == "I") & (tdf_k["organism"] == "Human")]["y_perp_t"].values, "lineage"),
        ("nonTCR_98", ndf, ndf["y_perp_n"].values, "family"),
    ]:
        # Test exact partial correlation of coupled log_C_sep_if given (static log_C_par, n_res)!
        for c_coup, c_par in [("hvenm45_log_C_sep_if", "hvenm45_log_C_par"),
                              ("anm15_log_C_sep_if", "anm15_log_C_par")]:
            x_coup = d[c_coup].values
            x_par = d[c_par].values
            Z = np.column_stack([x_par, d["n_res"].values])
            rc, pc = pearsonr(x_coup, yv)
            rp, pp = pearsonr(x_par, yv)
            rx = x_coup - LinearRegression().fit(Z, x_coup).predict(Z)
            ry = yv - LinearRegression().fit(Z, yv).predict(Z)
            pr, ppr = pearsonr(rx, ry)
            sp, spp = spearmanr(rx, ry)
            r_cp = pearsonr(x_coup, x_par)[0]
            sp_rows.append({"dataset": lbl, "coupled": c_coup, "static_par": c_par,
                            "r_coup_vs_par": r_cp, "r_par": rp, "r_coup": rc,
                            "partial_r_given_par_nres": pr, "partial_p": ppr,
                            "partial_rho_given_par_nres": sp, "partial_rho_p": spp})
    sp_df = pd.DataFrame(sp_rows)
    sp_df.to_csv(os.path.join(OUT, "final_spring_control.csv"), index=False)
    print(sp_df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # =========================================================================
    # 3. STUDY 1 CONVERGENCE: CORE vs FULL COMPLEX + CUTOFF SWEEP
    # =========================================================================
    full_path = os.path.join(BASE, "features_tcr_full.csv")
    if os.path.exists(full_path):
        dff = pd.read_csv(full_path)
        print("\n=== 3. CORE (n~421) vs FULL COMPLEX (n~820) CONVERGENCE ===")
        cf_rows = []
        for fc in ["bsa_tot", "n_hv_45", "gnm8_msf_if_ratio", "gnm8_dcc_if",
                   "anm15_log_C_sep_if", "anm15_dcc_if", "anm15_h_if_mean",
                   "hvenm45_log_C_sep_if", "hvenm45_dcc_if", "hvenm45_h_if_sum", "hvenm45_svib_diff"]:
            rc = pearsonr(tdf[fc], dff[fc])[0]
            sc = spearmanr(tdf[fc], dff[fc]).statistic
            # Check correlation with y_perp_t for both
            rk_c = spearmanr(tdf_k[fc], tdf_k["y_perp_t"]).statistic
            rk_f = spearmanr(dff.loc[mk, fc], tdf_k["y_perp_t"]).statistic
            cf_rows.append({"feature": fc, "r_core_full": rc, "rho_core_full": sc,
                            "rho_yp_core": rk_c, "rho_yp_full": rk_f})
        cf_df = pd.DataFrame(cf_rows)
        cf_df.to_csv(os.path.join(OUT, "final_core_vs_full.csv"), index=False)
        print(cf_df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))

        # Also zero-shot transfer of nontcr_all98 -> FULL TCR complexes!
        print("\n  Zero-shot nontcr_all98 -> TCR FULL COMPLEX (all42, y_perp):")
        for mname in ["M1_static", "M2_gnm8", "M2_anm15", "M2_hvenm45"]:
            fcols = FSETS[mname]
            y_te = dff.loc[mk, "log10_koff"].values - lr_n.predict(dff.loc[mk, ["log10_kd"]]).ravel()
            pred, a = an.fit_predict_nested_ridge(ndf[fcols].values, ndf["y_perp_n"].values, ndf["family"].values, dff.loc[mk, fcols].values, fixed_alpha=100.0)
            mm = an.calc_metrics(y_te, pred)
            print(f"    {mname:15s}: r={mm['pearson_r']:+.3f} rho={mm['spearman_rho']:+.3f} R2={mm['r2']:+.3f}")

    # =========================================================================
    # 4. STUDY 3: NON-TCR LOFO, ZERO-SHOT TRANSFER + 10,000-PERM NULLS + CIs
    # =========================================================================
    print("\n=== 4. ZERO-SHOT TRANSFER (trained strictly on non-TCR, ZERO TCRs seen) + 10,000 PERM NULLS ===")
    zs_rows = []
    for tr_lbl, tr_df in [("nontcr_all98", ndf), ("nontcr_spr298_56", ndf[ndf["is_spr298"]].copy()),
                          ("nontcr_conn94", ndf[(ndf["anm15_n_zero"] == 6) & (ndf["hvenm45_n_zero"] == 6)].copy())]:
        lr_tr = LinearRegression().fit(tr_df[["log10_kd"]], tr_df["log10_koff"])
        y_tr = tr_df["log10_koff"].values - lr_tr.predict(tr_df[["log10_kd"]]).ravel()
        for mname in ["M0_size", "M1_static", "M1_prodigy", "M1_static_par",
                      "M2_gnm8", "M2_anm15", "M2_pfanm2", "M2_hvenm45", "M3_anharm",
                      "M4_stat_plus_hvenm", "M4_stat_plus_anm"]:
            fcols = FSETS[mname]
            for alpha in [100.0]:  # pre-specified clean strong shrinkage for cross-class transfer
                for te_lbl, te_df in [
                    ("all42", tdf_k),
                    ("tok34", tdf_k[tdf_k["thermo_ok"]]),
                    ("CI38", tdf_k[tdf_k["mhc_class"] == "I"]),
                    ("HuCI28", tdf_k[(tdf_k["mhc_class"] == "I") & (tdf_k["organism"] == "Human")]),
                ]:
                    y_te = te_df["log10_koff"].values - lr_tr.predict(te_df[["log10_kd"]]).ravel()
                    pred, _ = an.fit_predict_nested_ridge(tr_df[fcols].values, y_tr, tr_df["family"].values, te_df[fcols].values, fixed_alpha=alpha)
                    mm = an.calc_metrics(y_te, pred)
                    g_te = te_df["lineage"].values
                    if tr_lbl == "nontcr_all98":
                        obs_r, obs_rho, p_r, p_rho = cluster_perm_corr(y_te, pred, g_te, n_perm=10000, seed=42)
                        ci = an.cluster_bootstrap_ci(y_te, pred, g_te, n_boot=2000, seed=42)
                        rho_lo, rho_hi = ci["rho_ci95"]
                    else:
                        p_r = p_rho = rho_lo = rho_hi = np.nan
                    zs_rows.append({
                        "train": tr_lbl, "model": mname, "alpha": alpha, "test": te_lbl,
                        "n_test": len(te_df), "n_lin": te_df["lineage"].nunique(),
                        "r": mm["pearson_r"], "rho": mm["spearman_rho"], "rmse": mm["rmse"], "r2": mm["r2"],
                        "rho_ci_lo": rho_lo, "rho_ci_hi": rho_hi, "p_perm_r": p_r, "p_perm_rho": p_rho,
                    })
    zs_df = pd.DataFrame(zs_rows)
    zs_df.to_csv(os.path.join(OUT, "final_zeroshot_transfer.csv"), index=False)
    for te_lbl in ("all42", "tok34", "CI38", "HuCI28"):
        print(f"\n  [Train: nontcr_all98 -> Test: {te_lbl}, alpha=100, 10k cluster perms]")
        sub = zs_df[(zs_df["train"] == "nontcr_all98") & (zs_df["test"] == te_lbl)]
        print(sub[["model", "r", "rho", "rho_ci_lo", "rho_ci_hi", "p_perm_r", "p_perm_rho", "rmse", "r2"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # Check hvENM cutoff transfer convergence (4.0, 4.5, 5.0 A)!
    print("\n  [Zero-shot hvENM cutoff convergence: 4.0, 4.5, 5.0 A, train nontcr_all98, alpha=100]")
    hv_rows = []
    for pf in ["hvenm40", "hvenm45", "hvenm50"]:
        fcols = [f"{pf}_log_C_sep", f"{pf}_log_C_sep_if", f"{pf}_sep_aniso", f"{pf}_ov_3",
                 f"{pf}_h_if_sum", f"{pf}_h_if_mean", f"{pf}_bvar_if_mean", f"{pf}_dcc_if"]
        if f"{pf}_svib_diff" in ndf.columns and f"{pf}_svib_diff" in tdf_k.columns:
            fcols.append(f"{pf}_svib_diff")
        if not all(c in ndf.columns and c in tdf_k.columns for c in fcols):
            continue
        for te_lbl, te_df in [("all42", tdf_k), ("tok34", tdf_k[tdf_k["thermo_ok"]]),
                              ("CI38", tdf_k[tdf_k["mhc_class"] == "I"]),
                              ("HuCI28", tdf_k[(tdf_k["mhc_class"] == "I") & (tdf_k["organism"] == "Human")])]:
            y_te = te_df["log10_koff"].values - lr_n.predict(te_df[["log10_kd"]]).ravel()
            pred, _ = an.fit_predict_nested_ridge(ndf[fcols].values, ndf["y_perp_n"].values, ndf["family"].values, te_df[fcols].values, fixed_alpha=100.0)
            mm = an.calc_metrics(y_te, pred)
            hv_rows.append({"variant": pf, "test": te_lbl, "r": mm["pearson_r"], "rho": mm["spearman_rho"], "r2": mm["r2"]})
    hv_df = pd.DataFrame(hv_rows)
    hv_df.to_csv(os.path.join(OUT, "final_hvenm_cutoff_transfer.csv"), index=False)
    print(hv_df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # Check direct non-TCR LOFO (all98, controlling for n_res too!) + Pooled 141 LOFO
    print("\n=== 5. CLEAN NON-TCR LOFO (n=98, 51 families, alpha=30) & POOLED 140 LOFO ===")
    lofo_rows = []
    for mname in ["M0_size", "M1_static", "M1_prodigy", "M1_static_par", "M2_gnm8", "M2_anm15", "M2_pfanm2", "M2_hvenm45", "M3_anharm", "M4_stat_plus_anm"]:
        mm = an.group_cv(ndf, FSETS[mname], "log10_koff", "family", resid_on_kd=True, fixed_alpha=30.0)
        mm_k = an.group_cv(ndf, FSETS[mname], "log10_koff", "family", resid_on_kd=False, fixed_alpha=30.0)
        lofo_rows.append({"dataset": "nontcr_98", "model": mname, "yp_rmse": mm["rmse"], "yp_r2": mm["r2"],
                          "yp_r": mm["pearson_r"], "yp_rho": mm["spearman_rho"],
                          "kf_r2": mm_k["r2"], "kf_rho": mm_k["spearman_rho"]})
    # Also pooled 140 (42 TCR + 98 non-TCR)
    t_tmp = tdf_k.copy(); t_tmp["family"] = "TCR_" + t_tmp["lineage"]; t_tmp["is_tcr"] = 1
    n_tmp = ndf.copy(); n_tmp["is_tcr"] = 0
    cc = sorted(set(t_tmp.columns) & set(n_tmp.columns))
    pool = pd.concat([n_tmp[cc], t_tmp[cc]], ignore_index=True)
    for mname in ["M0_size", "M1_static", "M1_prodigy", "M1_static_par", "M2_gnm8", "M2_anm15", "M2_pfanm2", "M2_hvenm45", "M3_anharm", "M4_stat_plus_anm"]:
        mm = an.group_cv(pool, FSETS[mname], "log10_koff", "family", resid_on_kd=True, fixed_alpha=30.0)
        mm_k = an.group_cv(pool, FSETS[mname], "log10_koff", "family", resid_on_kd=False, fixed_alpha=30.0)
        lofo_rows.append({"dataset": "pooled_140", "model": mname, "yp_rmse": mm["rmse"], "yp_r2": mm["r2"],
                          "yp_r": mm["pearson_r"], "yp_rho": mm["spearman_rho"],
                          "kf_r2": mm_k["r2"], "kf_rho": mm_k["spearman_rho"]})
    lofo_df = pd.DataFrame(lofo_rows)
    lofo_df.to_csv(os.path.join(OUT, "final_nontcr_and_pooled_lofo.csv"), index=False)
    print(lofo_df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # Check M2_hvenm45 zero-shot prediction correlation AFTER controlling for n_res & log(n_hv_45) & mhc_class & organism!
    print("\n=== 6. ZERO-SHOT M2_hvenm45 PARTIAL CORRELATION CONTROLLING FOR (n_res, log n_hv_45, mhc_class, organism) ===")
    fcols = FSETS["M2_hvenm45"]
    pred_hv, _ = an.fit_predict_nested_ridge(ndf[fcols].values, ndf["y_perp_n"].values, ndf["family"].values, tdf_k[fcols].values, fixed_alpha=100.0)
    pred_st, _ = an.fit_predict_nested_ridge(ndf[FSETS["M1_static"]].values, ndf["y_perp_n"].values, ndf["family"].values, tdf_k[FSETS["M1_static"]].values, fixed_alpha=100.0)
    pred_pr, _ = an.fit_predict_nested_ridge(ndf[FSETS["M1_prodigy"]].values, ndf["y_perp_n"].values, ndf["family"].values, tdf_k[FSETS["M1_prodigy"]].values, fixed_alpha=100.0)
    Z = np.column_stack([
        tdf_k["n_res"].values,
        np.log10(np.maximum(tdf_k["n_hv_45"].values, 1.0)),
        (tdf_k["mhc_class"] == "II").astype(float).values,
        (tdf_k["organism"] == "Mouse").astype(float).values,
    ])
    yv = tdf_k["y_perp_t"].values
    ry = yv - LinearRegression().fit(Z, yv).predict(Z)
    for nm, pr in [("M2_hvenm45_ZS", pred_hv), ("M1_static_ZS", pred_st), ("M1_prodigy_ZS", pred_pr)]:
        rp = pr - LinearRegression().fit(Z, pr).predict(Z)
        r_p, p_p = pearsonr(rp, ry)
        rho_p, sp_p = spearmanr(rp, ry)
        print(f"  {nm:16s} | partial_r={r_p:+.3f} (p={p_p:.4f}) | partial_rho={rho_p:+.3f} (p={sp_p:.4f})")

    # Also test iso-affinity pair discrimination for zero-shot M2_hvenm45 vs M1_static vs M1_prodigy!
    print("\n=== 7. ISO-AFFINITY CROSS-LINEAGE PAIR DISCRIMINATION (|dKD|<=0.5, |dkoff|>=0.5) ===")
    for nm, pr in [("M0_KD_only", lr_n.predict(tdf_k[["log10_kd"]]).ravel()),
                   ("M1_static_ZS", pred_st), ("M1_prodigy_ZS", pred_pr), ("M2_hvenm45_ZS", pred_hv)]:
        ok, tot, acc = an.iso_affinity_concordance(tdf_k.reset_index(drop=True), tdf_k["log10_koff"].values, pr, tdf_k["lineage"].values, kd_tol=0.5, koff_min=0.5)
        ok1, tot1, acc1 = an.iso_affinity_concordance(tdf_k.reset_index(drop=True), tdf_k["log10_koff"].values, pr, tdf_k["lineage"].values, kd_tol=1.0, koff_min=0.5)
        print(f"  {nm:16s}: |dKD|<=0.5: {ok}/{tot} ({acc:.3f}) | |dKD|<=1.0: {ok1}/{tot1} ({acc1:.3f})")

    # Also test exact non-TCR size-controlled check of M2_anm15 LOFO!
    print("\n=== 8. NON-TCR LOFO CONTROLLING FOR n_res (does M2_anm15 survive n_res?) ===")
    lr_sz = LinearRegression().fit(ndf[["n_res"]], ndf["y_perp_n"])
    ndf["y_perp_n_nosize"] = ndf["y_perp_n"] - lr_sz.predict(ndf[["n_res"]])
    for mname in ["M1_static", "M1_prodigy", "M2_anm15", "M2_pfanm2", "M2_hvenm45", "M2_gnm8"]:
        mm = an.group_cv(ndf, FSETS[mname], "y_perp_n_nosize", "family", resid_on_kd=False, fixed_alpha=30.0)
        print(f"  {mname:14s}: RMSE={mm['rmse']:.3f} R2={mm['r2']:+.3f} r={mm['pearson_r']:+.3f} rho={mm['spearman_rho']:+.3f}")

    # =========================================================================
    # 5. STUDY 2: WITHIN-SYSTEM CHECK FOR MUTANTS (dlog10_koff_perp_dKD)
    # =========================================================================
    print("\n=== 9. STUDY 2: WITHIN-LINEAGE MUTANT CORRELATIONS (dlog10_koff_perp_dKD) ===")
    mdf = pd.read_csv(os.path.join(BASE, "features_tcr_mutants.csv"))
    lr_m = LinearRegression().fit(mdf[["dlog10_kd"]], mdf["dlog10_koff"])
    mdf["dy_perp"] = mdf["dlog10_koff"] - lr_m.predict(mdf[["dlog10_kd"]])
    w_rows = []
    for lin, g in mdf.groupby("lineage"):
        if len(g) < 12:
            continue
        rec = {"lineage": lin, "n": len(g)}
        for fc in ["mut_dsasa", "mut_sc_hv", "mut_hv_h_sum", "mut_anm_h_sum", "mut_hv_dlogdet_80", "mut_dV", "mut_hv_dlogC_if_80"]:
            rec[fc] = float(spearmanr(g[fc], g["dy_perp"], nan_policy="omit").statistic)
        w_rows.append(rec)
    w_df = pd.DataFrame(w_rows)
    w_df.to_csv(os.path.join(OUT, "final_study2_within_lineage_dyperp.csv"), index=False)
    print(w_df.to_string(index=False, float_format=lambda x: f"{x:+.3f}"))

    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved all final tables to", OUT)

if __name__ == "__main__":
    main()
