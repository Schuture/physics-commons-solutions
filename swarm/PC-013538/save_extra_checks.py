#!/usr/bin/env python3
"""
Extra precision checks for PC-013538:
  1. Direct M0_KD + zero-shot residual prediction (M2_hvenm45, M2_hvenm_inv4, M1_static, M1_prodigy, M0_size)
     on absolute log10(k_off) AND iso-affinity pair concordance (|dKD|<=0.5, |dkoff|>=0.5).
  2. Core-vs-full invariant 4-feature dynamic set: [log_C_sep_if, h_if_sum, h_if_mean, svib_diff]
     (ALL r_core_full >= 0.990!), zero-shot trained on non-TCR (both all98 and spr298_56) -> TCR core & full!
  3. Exact p-value for paired bootstrap ΔRMSE vs M0_KD and vs M1_static / M1_prodigy.
  4. Exact verification of Study 1 M2_hvenm_plus_KD vs M0_KD on thermo_ok34 and all43.
"""
import json
import os
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
from sklearn.linear_model import LinearRegression
import analyze as an
import final_analysis as fa

warnings.filterwarnings("ignore")
BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")

def main():
    tdf = pd.read_csv(os.path.join(BASE, "features_tcr_core.csv")).merge(
        pd.read_csv(os.path.join(BASE, "controls_tcr_core.csv")), on="pdb", how="left"
    )
    tdf["thermo_ok"] = tdf["thermo_resid"].abs() <= 0.35
    dff = pd.read_csv(os.path.join(BASE, "features_tcr_full.csv"))
    ndf = pd.read_csv(os.path.join(BASE, "features_nontcr_shell28.csv")).merge(
        pd.read_csv(os.path.join(BASE, "controls_nontcr_shell28.csv")), on="pdb_tag", how="left"
    )
    ndf["family"] = ndf["hold_out_proteins"].fillna(ndf["pdb"]).astype(str)

    mk = tdf["log10_kd"].notna()
    tdf_k = tdf[mk].reset_index(drop=True)
    dff_k = dff[mk].reset_index(drop=True)

    # Fit KD -> log10_koff strictly on non-TCR!
    lr_n = LinearRegression().fit(ndf[["log10_kd"]], ndf["log10_koff"])
    y_tr_res = ndf["log10_koff"].values - lr_n.predict(ndf[["log10_kd"]]).ravel()

    inv4_hv = ["hvenm45_log_C_sep_if", "hvenm45_h_if_sum", "hvenm45_h_if_mean", "hvenm45_svib_diff"]
    inv4_anm = ["anm15_log_C_sep_if", "anm15_h_if_sum", "anm15_h_if_mean", "anm15_svib_diff"]
    models = {
        "M0_KD_only": [],
        "M0_KD+size": ["n_res"],
        "M0_KD+M1_static": fa.FSETS["M1_static"],
        "M0_KD+M1_prodigy": fa.FSETS["M1_prodigy"],
        "M0_KD+M1_static_par": fa.FSETS["M1_static_par"],
        "M0_KD+M2_gnm8": fa.FSETS["M2_gnm8"],
        "M0_KD+M2_anm15": fa.FSETS["M2_anm15"],
        "M0_KD+M2_hvenm45": fa.FSETS["M2_hvenm45"],
        "M0_KD+M2_hvenm_inv4": inv4_hv,
        "M0_KD+M2_anm_inv4": inv4_anm,
    }

    rows = []
    print("=== 1. ZERO-SHOT ABSOLUTE log10(k_off) = KD_hat(nTCR) + dyn_hat(nTCR) ===")
    for tr_lbl, tr_df in [("nontcr_all98", ndf), ("nontcr_spr298_56", ndf[ndf["is_spr298"]].copy())]:
        lr_tr = LinearRegression().fit(tr_df[["log10_kd"]], tr_df["log10_koff"])
        ytr = tr_df["log10_koff"].values - lr_tr.predict(tr_df[["log10_kd"]]).ravel()
        for te_lbl, te_df in [
            ("all42", tdf_k),
            ("tok34", tdf_k[tdf_k["thermo_ok"]].reset_index(drop=True)),
            ("CI38", tdf_k[tdf_k["mhc_class"] == "I"].reset_index(drop=True)),
            ("HuCI28", tdf_k[(tdf_k["mhc_class"] == "I") & (tdf_k["organism"] == "Human")].reset_index(drop=True)),
            ("full42", dff_k),
        ]:
            base_pred = lr_tr.predict(te_df[["log10_kd"]]).ravel()
            y_true = te_df["log10_koff"].values
            g_te = te_df["lineage"].values
            if te_lbl == "full42":
                # full df doesn't carry all controls; skip control-only models
                pass
            for mname, fcols in models.items():
                if te_lbl == "full42" and not all(c in te_df.columns for c in fcols):
                    continue
                if len(fcols) == 0:
                    pred_res = np.zeros_like(base_pred)
                else:
                    pred_res, _ = an.fit_predict_nested_ridge(
                        tr_df[fcols].values, ytr, tr_df["family"].values, te_df[fcols].values, fixed_alpha=100.0
                    )
                pred_tot = base_pred + pred_res
                mm = an.calc_metrics(y_true, pred_tot)
                # Iso-affinity pair concordance
                ok, tot, acc = an.iso_affinity_concordance(te_df, y_true, pred_tot, g_te, kd_tol=0.5, koff_min=0.5)
                # Residual correlation vs y_true - base_pred
                y_res_true = y_true - base_pred
                if len(fcols) > 0:
                    r_res, rho_res, pr, prho = fa.cluster_perm_corr(y_res_true, pred_res, g_te, n_perm=10000, seed=42)
                    # Paired bootstrap dRMSE vs M0_KD_only
                    ci = an.cluster_bootstrap_ci(y_true, pred_tot, g_te, n_boot=2000, seed=42, ref_pred=base_pred)
                    p_beat = ci["p_better_than_ref"]
                    dr_lo, dr_hi = ci["drmse_ci95"]
                else:
                    r_res = rho_res = pr = prho = p_beat = dr_lo = dr_hi = np.nan
                rows.append({
                    "train": tr_lbl, "test": te_lbl, "model": mname,
                    "rmse": mm["rmse"], "r2": mm["r2"], "rho": mm["spearman_rho"],
                    "iso_ok": ok, "iso_tot": tot, "iso_acc": acc,
                    "res_r": r_res, "res_rho": rho_res, "res_p_perm_r": pr, "res_p_perm_rho": prho,
                    "drmse_vs_KD_lo": dr_lo, "drmse_vs_KD_hi": dr_hi, "p_beat_KD": p_beat,
                })
    rdf = pd.DataFrame(rows)
    rdf.to_csv(os.path.join(OUT, "extra_zeroshot_combined.csv"), index=False)

    for tr_lbl in ("nontcr_all98", "nontcr_spr298_56"):
        for te_lbl in ("all42", "tok34", "CI38", "HuCI28", "full42"):
            if tr_lbl == "nontcr_spr298_56" and te_lbl in ("CI38", "full42"):
                continue
            print(f"\n  [Train={tr_lbl} -> Test={te_lbl}]")
            sub = rdf[(rdf["train"] == tr_lbl) & (rdf["test"] == te_lbl)]
            print(sub[["model", "rmse", "r2", "iso_ok", "iso_tot", "iso_acc", "res_r", "res_rho", "res_p_perm_rho", "p_beat_KD"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    # Check exact TCR internal M2_hvenm_plus_KD / M2_anm_plus_KD vs M0_KD paired bootstrap!
    print("\n=== 2. WITHIN-TCR LOSO CV: M2_*_plus_KD vs M0_KD (paired cluster bootstrap) ===")
    s1_rows = []
    for slbl, sdf in [("all43", tdf), ("thermo_ok34", tdf[tdf["thermo_ok"]].copy())]:
        m0, ye, yp0, ge = an.group_cv(sdf, ["log10_kd"], "log10_koff", "lineage", return_pred=True)
        print(f"  [{slbl}] M0_KD: RMSE={m0['rmse']:.3f} R2={m0['r2']:.3f} rho={m0['spearman_rho']:.3f}")
        for mname in ["M1_plus_KD", "M2_hvenm_plus_KD", "M2_anm_plus_KD"]:
            mm, ye2, yp, ge2 = an.group_cv(sdf, fa.FSETS[mname], "log10_koff", "lineage", return_pred=True)
            ci = an.cluster_bootstrap_ci(ye2, yp, ge2, n_boot=2000, seed=42, ref_pred=yp0)
            s1_rows.append({"subset": slbl, "model": mname, "rmse": mm["rmse"], "r2": mm["r2"], "rho": mm["spearman_rho"],
                            "drmse_lo": ci["drmse_ci95"][0], "drmse_hi": ci["drmse_ci95"][1], "p_beat_KD": ci["p_better_than_ref"]})
            print(f"    {mname:18s}: RMSE={mm['rmse']:.3f} R2={mm['r2']:.3f} rho={mm['spearman_rho']:.3f} dRMSE_CI=[{ci['drmse_ci95'][0]:+.3f},{ci['drmse_ci95'][1]:+.3f}] p_beat_KD={ci['p_better_than_ref']:.3f}")
    pd.DataFrame(s1_rows).to_csv(os.path.join(OUT, "extra_tcr_plus_kd_bootstrap.csv"), index=False)

    # Check single zero-parameter invariant observable hvenm45_log_C_sep_if across ALL 43 core + full + nonTCR!
    print("\n=== 3. ZERO-PARAMETER SINGLE OBSERVABLE hvenm45_log_C_sep_if ACROSS ALL COHORTS ===")
    lr_t = LinearRegression().fit(tdf_k[["log10_kd"]], tdf_k["log10_koff"])
    yp_t = tdf_k["log10_koff"].values - lr_t.predict(tdf_k[["log10_kd"]]).ravel()
    lr_n2 = LinearRegression().fit(ndf[["log10_kd"]], ndf["log10_koff"])
    yp_n = ndf["log10_koff"].values - lr_n2.predict(ndf[["log10_kd"]]).ravel()
    for lbl, d, yv, gcol in [
        ("TCR_core_all42", tdf_k, yp_t, "lineage"),
        ("TCR_full_all42", dff_k, yp_t, "lineage"),
        ("TCR_tok34", tdf_k[tdf_k["thermo_ok"]], yp_t[tdf_k["thermo_ok"].values], "lineage"),
        ("TCR_CI38", tdf_k[tdf_k["mhc_class"]=="I"], yp_t[(tdf_k["mhc_class"]=="I").values], "lineage"),
        ("TCR_HuCI28", tdf_k[(tdf_k["mhc_class"]=="I")&(tdf_k["organism"]=="Human")], yp_t[((tdf_k["mhc_class"]=="I")&(tdf_k["organism"]=="Human")).values], "lineage"),
        ("nonTCR_98", ndf, yp_n, "family"),
    ]:
        xv = d["hvenm45_log_C_sep_if"].values
        r, rho, pr, prho = fa.cluster_perm_corr(yv, xv, d[gcol].values, n_perm=10000, seed=42)
        print(f"  {lbl:16s}: r={r:+.3f} (p={pr:.4f}) rho={rho:+.3f} (p={prho:.4f})")

    # Also test M2_hvenm_inv4 controlled for (n_res, log n_hv_45, mhc_class, organism)
    print("\n=== 4. INVARIANT 4-FEATURE M2_hvenm_inv4 PARTIAL CHECK (n_res, log n_hv_45, mhc_class, organism) ===")
    pred_inv4, _ = an.fit_predict_nested_ridge(ndf[inv4_hv].values, y_tr_res, ndf["family"].values, tdf_k[inv4_hv].values, fixed_alpha=100.0)
    Z = np.column_stack([tdf_k["n_res"].values, np.log10(tdf_k["n_hv_45"].values),
                         (tdf_k["mhc_class"]=="II").astype(float).values,
                         (tdf_k["organism"]=="Mouse").astype(float).values])
    ry = yp_t - LinearRegression().fit(Z, yp_t).predict(Z)
    rp = pred_inv4 - LinearRegression().fit(Z, pred_inv4).predict(Z)
    print(f"  M2_hvenm_inv4_ZS partial_r={pearsonr(rp, ry)[0]:+.3f} (p={pearsonr(rp, ry)[1]:.4f}) partial_rho={spearmanr(rp, ry).statistic:+.3f} (p={spearmanr(rp, ry).pvalue:.4f})")
    # Also check standardized weights of inv4_hv
    X = ndf[inv4_hv].values
    Xs = (X - X.mean(0)) / X.std(0)
    w = np.linalg.solve(Xs.T @ Xs + 100.0 * np.eye(4), Xs.T @ (y_tr_res - y_tr_res.mean()))
    print("  inv4_hv weights (trained on nonTCR_98, alpha=100):", {c: round(float(wi), 4) for c, wi in zip(inv4_hv, w)})

if __name__ == "__main__":
    main()
