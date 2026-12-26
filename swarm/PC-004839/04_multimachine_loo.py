#!/usr/bin/env python3
"""
04_multimachine_loo.py
Cross-machine synthesis & leave-one-device-out (LOO) evaluation:
  1. Disentangling delta_top, delta_bot, P, and W_fi/W_mhd inside digitized AUG (Vanovac 2026)
  2. Zero-shape-parameter engineering law transfer: DIII-D -> AUG (Fig. 10 tau_E vs P_net) & TCV/JET
  3. Zero-shape-parameter geometric-proxy LOO prediction of NT/PT gain & H98 across DIII-D/TCV/AUG/JET
  4. Regularized cross-machine shape scaling regression (Ridge path, df_eff, condition number,
     strict LOO-by-device blow-up diagnostic, error-propagation bootstrap N=5000).
"""
import os
import json
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats, optimize
from sklearn.linear_model import Ridge

ROOT = ""
DATA_DIR = os.path.join(ROOT, "submission/PC-004839/data")

IPB98 = dict(C=0.0562, ip=0.93, bt=0.15, ne=0.41, P=-0.69, R=1.97, kappa_a=0.78, eps=0.58, M=0.19)


def ipb98_tau(ip, bt, ne, P, R, ka, eps, M=2.0):
    return (IPB98["C"] * ip**IPB98["ip"] * bt**IPB98["bt"] * ne**IPB98["ne"] *
            P**IPB98["P"] * R**IPB98["R"] * ka**IPB98["kappa_a"] * eps**IPB98["eps"] * M**IPB98["M"])


def ols_hc(X, y):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    bread = np.linalg.pinv(X.T @ X)
    meat = (X * r[:, None]).T @ (X * r[:, None])
    # HC1
    n, k = X.shape
    cov = (n / max(1, n - k)) * (bread @ meat @ bread)
    r2 = 1.0 - np.sum(r**2) / np.sum((y - y.mean())**2)
    return b, r, np.sqrt(np.diag(cov)), r2, float(np.sqrt(np.mean(r**2)))


def main():
    d3d = pd.read_csv(os.path.join(DATA_DIR, "diiid_nt_clean.csv"))
    d3d_sub = d3d[d3d["valid_tauth"] & d3d["fgw_le_1"]].copy().reset_index(drop=True)
    d3d_res = json.load(open(os.path.join(DATA_DIR, "diiid_reanalysis_summary.json")))
    aug_m = pd.read_csv(os.path.join(DATA_DIR, "vanovac_aug_matched.csv"))
    aug_f10 = pd.read_csv(os.path.join(DATA_DIR, "vanovac_aug_fig10.csv"))
    df_prox = pd.read_csv(os.path.join(DATA_DIR, "proxy_multimachine_cases.csv"))
    bal_prof = pd.read_csv(os.path.join(DATA_DIR, "balestri_profiles_proxies.csv"))
    bal_q = pd.read_csv(os.path.join(DATA_DIR, "balestri_fig23_heat_fluxes.csv"))

    results = {}

    # ------------------------------------------------------------------
    # 1. Within-AUG Partial Regression (Vanovac 2026 Figs 3, 9, 10, 11)
    # ------------------------------------------------------------------
    print("[1. Within-AUG Confounding Analysis (Vanovac 2026 digitized n=51/53)]")
    am = aug_m.dropna(subset=["delta_bot", "Wfi_Wmhd_pct"]).copy().reset_index(drop=True)
    am["delta_avg"] = 0.5 * (am["delta_top"] + am["delta_bot"])
    am["f_fi"] = am["Wfi_Wmhd_pct"] / 100.0
    print(f"  Complete matched AUG phases: n={len(am)}")
    print(f"  Ranges: delta_top=[{am['delta_top'].min():.3f}, {am['delta_top'].max():.3f}], "
          f"delta_bot=[{am['delta_bot'].min():.3f}, {am['delta_bot'].max():.3f}], "
          f"P=[{am['P_MW'].min():.2f}, {am['P_MW'].max():.2f}] MW, "
          f"H98=[{am['H98'].min():.3f}, {am['H98'].max():.3f}], "
          f"Wfi/Wmhd=[{am['f_fi'].min():.2f}, {am['f_fi'].max():.2f}]")
    print("  Correlations with P_MW and H98:")
    for col in ["delta_top", "delta_bot", "delta_avg", "P_MW", "f_fi"]:
        cp = np.corrcoef(am[col], am["P_MW"])[0, 1]
        ch = np.corrcoef(am[col], am["H98"])[0, 1]
        print(f"    {col:10s}: r(P)={cp:+.3f}, r(H98)={ch:+.3f}")

    y_aug = np.log(am["H98"].values)
    aug_models = [
        ("delta_top only", ["delta_top"]),
        ("delta_avg only", ["delta_avg"]),
        ("ln(P) only", ["lnP"]),
        ("delta_top + ln(P)", ["delta_top", "lnP"]),
        ("delta_top + delta_bot + ln(P)", ["delta_top", "delta_bot", "lnP"]),
        ("delta_top + ln(P) + f_fi", ["delta_top", "lnP", "f_fi"]),
        ("delta_top + delta_bot + ln(P) + f_fi", ["delta_top", "delta_bot", "lnP", "f_fi"]),
    ]
    am["lnP"] = np.log(am["P_MW"].values)
    aug_reg_rows = []
    for mnm, cols in aug_models:
        Xa = np.column_stack([np.ones(len(am))] + [am[c].values for c in cols])
        ba, ra, sea, r2a, rmsea = ols_hc(Xa, y_aug)
        # Print nicely
        parts = [f"{c}={bb:+.3f}±{ss:.3f}" for c, bb, ss in zip(cols, ba[1:], sea[1:])]
        print(f"  {mnm:38s}: R2={r2a:.3f} | " + ", ".join(parts))
        row = dict(model=mnm, R2=float(r2a), rmse=rmsea)
        for c, bb, ss in zip(cols, ba[1:], sea[1:]):
            row[f"b_{c}"] = float(bb); row[f"se_{c}"] = float(ss)
        aug_reg_rows.append(row)
    pd.DataFrame(aug_reg_rows).to_csv(os.path.join(DATA_DIR, "aug_within_confounding.csv"), index=False)

    # Also test exact Fig. 10 nonlinear curve_fit vs log-log OLS!
    print("\n  [Vanovac Fig. 10 power-law fit comparison (n=39)]")
    f10_rows = []
    for nb, ref_a in [("ne_3_4", 0.77), ("ne_4_5", 0.95), ("ne_5_6", 0.88)]:
        g = aug_f10[aug_f10["ne_bin"] == nb]
        sl, ic = np.polyfit(np.log(g["P_net_MW"]), np.log(g["tau_E_s"]), 1)
        # Nonlinear least squares: tau = A * P^(-alpha)
        popt, pcov = optimize.curve_fit(lambda P, A, al: A * P**(-al), g["P_net_MW"], g["tau_E_s"], p0=[0.1, 0.85])
        # Pooled H98 implied using Balestri AUG #43493 LCFS (R=1.634, a=0.460, ka=1.480, eps=0.281, Ip=0.6, Bt=2.5)
        tau98_g = ipb98_tau(0.6, 2.5, g["ne_mid_1e19"].values, g["P_net_MW"].values, 1.634, 1.480, 0.281)
        h98_imp = g["tau_E_s"].values / tau98_g
        print(f"    {nb} (n={len(g):2d}): log-log alpha={-sl:.3f}, NLS alpha={popt[1]:.3f}±{np.sqrt(pcov[1,1]):.3f} (paper={ref_a:.2f}), "
              f"implied H98 med={np.median(h98_imp):.3f} [{h98_imp.min():.2f}, {h98_imp.max():.2f}]")
        f10_rows.append(dict(ne_bin=nb, n=len(g), alpha_loglog=float(-sl), alpha_nls=float(popt[1]),
                             alpha_nls_se=float(np.sqrt(pcov[1,1])), alpha_paper=ref_a,
                             H98_imp_med=float(np.median(h98_imp))))
    # Pooled Fig. 10 regression ln(tau_E) ~ ln(P_net) + ln(ne_mid)
    Xf10 = np.column_stack([np.ones(len(aug_f10)), np.log(aug_f10["P_net_MW"]), np.log(aug_f10["ne_mid_1e19"])])
    bf10, _, sef10, r2f10, rmsef10 = ols_hc(Xf10, np.log(aug_f10["tau_E_s"].values))
    print(f"    Pooled AUG Fig.10 (n={len(aug_f10)}): alpha_P={bf10[1]:+.3f}±{sef10[1]:.3f}, alpha_n={bf10[2]:+.3f}±{sef10[2]:.3f}, R2={r2f10:.3f}")
    results["aug_within"] = {"n_matched": int(len(am)), "models": aug_reg_rows, "fig10_bins": f10_rows,
                             "fig10_pooled": {"beta": bf10.tolist(), "se": sef10.tolist(), "R2": float(r2f10)}}

    # ------------------------------------------------------------------
    # 2. Zero-Shape-Parameter Engineering Law Transfer: DIII-D -> AUG Fig. 10!
    # ------------------------------------------------------------------
    print("\n[2. Zero-Shape-Parameter DIII-D -> AUG Fig. 10 Transfer Test (ZERO AUG parameters fitted!)]")
    # Geometries tested: (a) Balestri #43493 LCFS, (b) standard AUG (R=1.65, a=0.50, ka=1.50), (c) Ip=0.8 MA typo check!
    geom_aug_list = [
        ("Balestri_43493_Ip0.6", 0.6, 2.5, 1.634, 1.480, 0.2814),
        ("Std_AUG_Ip0.6",        0.6, 2.5, 1.650, 1.500, 0.3030),
        ("Check_Ip0.8_typo",     0.8, 2.5, 1.634, 1.480, 0.2814),
    ]
    # Models trained ONLY on DIII-D (or IPB98 PT H-mode ref)
    b_lun = np.array([np.log(0.0821), 1.02, 0.11, 0.51, -0.91])
    b_kde_lin = np.array(d3d_res["lunia_replication"]["kde_lin"]["beta"])
    b_ols = np.array(d3d_res["lunia_replication"]["ols"]["beta"])
    b_bh = np.array(d3d_res["bayesian"]["base"]["mean"])
    # Also DIII-D + v_rot! Evaluate at AUG assumed v_rot = 40, 70, 100 km/s
    c_vr = d3d_res["omitted_predictors"]["single_additions"][1]
    # Fit exact +vrot on DIII-D ext_f
    ef = d3d[d3d["valid_tauth"] & d3d["fgw_le_1"] & d3d["has_rot"] & d3d["has_zeff"] & d3d["ti_core"].notna()].copy()
    sf_ef = ef["kappa_a"]**IPB98["kappa_a"] * ef["eps"]**IPB98["eps"] * ef["rsurf"]**IPB98["R"] * 2.0**IPB98["M"]
    X_vr = np.column_stack([np.ones(len(ef)), np.log(ef["ip"]), np.log(ef["bcentr"]), np.log(ef["density"]),
                            np.log(ef["ptot"]), np.log(ef["v_rot,core"])])
    b_vr, *_ = np.linalg.lstsq(X_vr, np.log(ef["tauth"]/sf_ef), rcond=None)

    transfer_rows = []
    tau_obs = aug_f10["tau_E_s"].values
    P_aug = aug_f10["P_net_MW"].values
    ne_aug = aug_f10["ne_mid_1e19"].values

    for gname, Ip, Bt, R, ka, eps in geom_aug_list:
        sf_a = R**IPB98["R"] * ka**IPB98["kappa_a"] * eps**IPB98["eps"] * 2.0**IPB98["M"]
        sf_a_noM = R**IPB98["R"] * ka**IPB98["kappa_a"] * eps**IPB98["eps"]
        models_pred = [
            ("IPB98(y,2)_PT_ref",     ipb98_tau(Ip, Bt, ne_aug, P_aug, R, ka, eps)),
            ("Lunia2025_Tab1(noM)",   np.exp(b_lun[0]) * Ip**b_lun[1] * Bt**b_lun[2] * ne_aug**b_lun[3] * P_aug**b_lun[4] * sf_a_noM),
            ("DIIID_KDE_lin_M2",      np.exp(b_kde_lin[0]) * Ip**b_kde_lin[1] * Bt**b_kde_lin[2] * ne_aug**b_kde_lin[3] * P_aug**b_kde_lin[4] * sf_a),
            ("DIIID_OLS_n260",        np.exp(b_ols[0]) * Ip**b_ols[1] * Bt**b_ols[2] * ne_aug**b_ols[3] * P_aug**b_ols[4] * sf_a),
            ("DIIID_BayesHier_n260",  np.exp(b_bh[0]) * Ip**b_bh[1] * Bt**b_bh[2] * ne_aug**b_bh[3] * P_aug**b_bh[4] * sf_a),
            ("DIIID+vrot(30km/s)",    np.exp(b_vr[0]) * Ip**b_vr[1] * Bt**b_vr[2] * ne_aug**b_vr[3] * P_aug**b_vr[4] * (30.0**b_vr[5]) * sf_a),
            ("DIIID+vrot(66km/s)",    np.exp(b_vr[0]) * Ip**b_vr[1] * Bt**b_vr[2] * ne_aug**b_vr[3] * P_aug**b_vr[4] * (66.0**b_vr[5]) * sf_a),
        ]
        # Note: Check Lunia C with M^0.19 NOT double-counted! In 02_diiid_reanalysis, noM gave C=0.0863!
        for mnm, t_pred in models_pred:
            # Multiplicative bias ratio (obs / pred) and log-RMSE
            lr = np.log(tau_obs / t_pred)
            rmse_log = float(np.sqrt(np.mean(lr**2)))
            mae_rel = float(np.mean(np.abs(tau_obs / t_pred - 1.0)))
            med_rat = float(np.median(tau_obs / t_pred))
            bias_log = float(np.mean(lr))
            # Check correlation & residual slope vs ln(P_net)!
            sl_res, _ = np.polyfit(np.log(P_aug), lr, 1)
            r2_oos = float(1.0 - np.sum(lr**2) / np.sum((np.log(tau_obs) - np.log(tau_obs).mean())**2))
            if gname == "Balestri_43493_Ip0.6":
                print(f"  [{gname}] {mnm:22s}: obs/pred med={med_rat:.3f}, logRMSE={rmse_log:.3f}, R2_OOS={r2_oos:+.3f}, res_slope(lnP)={sl_res:+.3f}")
            transfer_rows.append(dict(aug_geom=gname, model=mnm, obs_over_pred_med=med_rat,
                                      bias_log=bias_log, rmse_log=rmse_log, mae_rel=mae_rel,
                                      r2_oos=r2_oos, resid_slope_lnP=float(sl_res)))
    df_tr = pd.DataFrame(transfer_rows)
    df_tr.to_csv(os.path.join(DATA_DIR, "loo_diiid_to_aug_transfer.csv"), index=False)
    print("  Check Ip=0.8 MA typo sensitivity for Lunia2025:",
          f"obs/pred med={df_tr[(df_tr['aug_geom']=='Check_Ip0.8_typo')&(df_tr['model']=='Lunia2025_Tab1(noM)')]['obs_over_pred_med'].values[0]:.3f}")
    # Also check DIII-D+vrot at TCV kappa=1.5 #85531 (low rotation ECRH-only: v_rot ~ 5-15 km/s!) and #86414 (k=0.95)!
    # Check what DIII-D+vrot predicts for AUG absolute bias AND for TCV ECRH!
    results["diiid_to_aug_transfer"] = transfer_rows

    # ------------------------------------------------------------------
    # 3. Zero-Shape-Parameter Geometric-Proxy LOO Prediction
    # ------------------------------------------------------------------
    print("\n[3. Zero-Shape-Parameter Geometric-Proxy LOO Tests]")
    # Part A: Experimental H98 across 6 distinct shape configurations spanning 4 devices
    # (DIII-D armor med, DIII-D #171421, TCV #85531 k=1.5, TCV #86414 k=0.95, AUG #43493, AUG 2022 weak, JET #105835)
    exp_pts = df_prox[df_prox["exp_H98"].notna() & (~df_prox["name"].isin(["AUG_43493_LCFS", "JET_105835_symA"]))].copy().reset_index(drop=True)
    # Also add a pure matched-NT/PT gain dataset (TCV k=1.5 & k=0.95 exp H98 ratio, TCV 68145 / DIII-D 171421 / AUG 43493 / JET 105835 GENE Q_PT/Q_NT!)
    # Convert exp_ratio_NT_PT (H98_NT/H98_PT) and gene_QPT_QNT (at fixed gradient; roughly chi_PT/chi_NT) to log_gain
    gain_pts = df_prox[df_prox["exp_ratio_NT_PT"].notna() | df_prox["gene_QPT_QNT"].notna()].copy()
    gain_pts = gain_pts[~gain_pts["name"].isin(["JET_105835_symA"])].copy().reset_index(drop=True)
    gain_pts["log_gain"] = np.where(gain_pts["exp_ratio_NT_PT"].notna(),
                                    np.log(gain_pts["exp_ratio_NT_PT"]),
                                    np.log(gain_pts["gene_QPT_QNT"]))
    gain_pts["gain_type"] = np.where(gain_pts["exp_ratio_NT_PT"].notna(), "exp_H98_ratio", "GENE_QPT_QNT")
    # Also add Balestri's own vector-extracted proxy ratios (Figs. 14, 16, 18) where available!
    def get_bal_proxy_stab(case_nt, case_pt, rho_t):
        out = {}
        for qn in ["vDy", "dvDy_dz", "gyy"]:
            gn = bal_prof[(bal_prof["case"]==case_nt) & (bal_prof["qty"]==qn)].sort_values("rho_tor")
            gp = bal_prof[(bal_prof["case"]==case_pt) & (bal_prof["qty"]==qn)].sort_values("rho_tor")
            if len(gn) and len(gp):
                vn = float(np.interp(rho_t, gn["rho_tor"], gn["value"]))
                vp = float(np.interp(rho_t, gp["rho_tor"], gp["value"]))
                out[qn] = (vn / vp) - 1.0  # positive = NT stabilizing
        out["mean3"] = np.mean([out["vDy"], out["dvDy_dz"], out["gyy"]])
        return out

    bal_map = {
        "TCV_85531_k150":   ("TCV_85531_NT_k150", "TCV_85520_PT_k150", 0.85),
        "TCV_86414_k095":   ("TCV_86414_NT_k095", "TCV_86284_PT_k095", 0.85),
        "DIIID_171421_lim": ("DIIID_171421_NT",   "DIIID_171421_PT",   0.80),
        "AUG_43493_core":   ("AUG_43493_NT",      "AUG_36157_PT",      0.85),
    }
    bal_rows = []
    for nm, (cn, cp, rh) in bal_map.items():
        st = get_bal_proxy_stab(cn, cp, rh)
        row_g = gain_pts[gain_pts["name"]==nm].iloc[0]
        bal_rows.append(dict(name=nm, machine=row_g["machine"], log_gain=row_g["log_gain"],
                             gain_type=row_g["gain_type"], exp_H98=row_g["exp_H98"],
                             bal_vDy=st["vDy"], bal_dvDy=st["dvDy_dz"], bal_gyy=st["gyy"], bal_mean3=st["mean3"],
                             neg_delta_avg=-row_g["delta_avg"], neg_delta_nonX=-row_g["delta_nonX"]))
    df_bal4 = pd.DataFrame(bal_rows)
    df_bal4.to_csv(os.path.join(DATA_DIR, "proxy_balestri_exact_4cases.csv"), index=False)

    # Zero-parameter / 1-slope LOO-by-device evaluator
    def loo_1param_by_device(df_in, xcol, ycol, sign_flip=1.0):
        x = sign_flip * df_in[xcol].values
        y = df_in[ycol].values
        devs = df_in["machine"].values
        preds = np.zeros(len(y))
        for dv in np.unique(devs):
            te = (devs == dv); tr = ~te
            # 1-slope model: y = c0 + c1 * x (or zero-intercept for ratio gain!)
            if ycol == "log_gain":
                # Zero-intercept: c1 = (x'y)/(x'x) -> ZERO shape parameters!
                c1 = np.dot(x[tr], y[tr]) / max(np.dot(x[tr], x[tr]), 1e-12)
                preds[te] = c1 * x[te]
            else:
                A = np.column_stack([np.ones(tr.sum()), x[tr]])
                b, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
                preds[te] = b[0] + b[1] * x[te]
        rmse = float(np.sqrt(np.mean((y - preds)**2)))
        r_p = float(np.corrcoef(x, y)[0, 1]) if np.std(x) > 0 and np.std(y) > 0 else np.nan
        rho_s = float(stats.spearmanr(x, y).statistic)
        # Null RMSE (predicting mean of training devices)
        p_null = np.array([y[devs != dv].mean() for dv in devs])
        rmse_null = float(np.sqrt(np.mean((y - p_null)**2)))
        return dict(predictor=xcol, n=len(y), n_devices=int(len(np.unique(devs))),
                    pearson_r=r_p, spearman_rho=rho_s, loo_rmse=rmse, null_rmse=rmse_null,
                    skill_vs_null=float(1.0 - rmse / rmse_null), preds=preds.tolist())

    print("  [A] Experimental ln(H98) across 6 shapes / 4 devices (TCV k=1.5/0.95, DIII-D lim/div, AUG strong/weak, JET):")
    exp_pts["neg_delta_avg"] = -exp_pts["delta_avg"]
    exp_pts["neg_delta_nonX"] = -exp_pts["delta_nonX"]
    exp_pts["neg_delta_min"] = -exp_pts["delta_min"]
    exp_pts["log_H98"] = np.log(exp_pts["exp_H98"])
    loo_h98 = []
    for xcol in ["neg_delta_avg", "neg_delta_nonX", "neg_delta_min", "kappa", "stab_vDy", "stab_dvDy", "stab_gyy", "stab_mean3", "stab_vDy_gyy"]:
        res = loo_1param_by_device(exp_pts, xcol, "log_H98")
        loo_h98.append(res)
        print(f"    {xcol:15s}: r={res['pearson_r']:+.3f}, rho={res['spearman_rho']:+.3f}, LOO_RMSE={res['loo_rmse']:.3f} (null={res['null_rmse']:.3f}, skill={res['skill_vs_null']:+.3f})")

    print("  [B] Matched NT/PT ln(gain) [TCV exp k=1.5/0.95 + GENE Q_PT/Q_NT for TCV/DIII-D/AUG/JET, n=6, 4 devices]:")
    gain_pts["neg_delta_avg"] = -gain_pts["delta_avg"]
    gain_pts["neg_delta_nonX"] = -gain_pts["delta_nonX"]
    gain_pts["neg_delta_min"] = -gain_pts["delta_min"]
    loo_gain = []
    for xcol in ["neg_delta_avg", "neg_delta_nonX", "neg_delta_min", "stab_vDy", "stab_dvDy", "stab_gyy", "stab_mean3", "stab_vDy_gyy"]:
        res = loo_1param_by_device(gain_pts, xcol, "log_gain")
        loo_gain.append(res)
        print(f"    {xcol:15s}: r={res['pearson_r']:+.3f}, rho={res['spearman_rho']:+.3f}, LOO_RMSE={res['loo_rmse']:.3f} (null={res['null_rmse']:.3f}, skill={res['skill_vs_null']:+.3f})")

    print("  [C] Exact Balestri vector-extracted proxies (Figs 14/16/18, n=4 cases / 3 devices: TCV x2, DIII-D, AUG):")
    loo_bal4 = []
    for xcol in ["neg_delta_avg", "neg_delta_nonX", "bal_vDy", "bal_dvDy", "bal_gyy", "bal_mean3"]:
        res = loo_1param_by_device(df_bal4, xcol, "log_gain")
        loo_bal4.append(res)
        print(f"    {xcol:15s}: r={res['pearson_r']:+.3f}, rho={res['spearman_rho']:+.3f}, LOO_RMSE={res['loo_rmse']:.3f} (null={res['null_rmse']:.3f}, skill={res['skill_vs_null']:+.3f})")
    pd.DataFrame(loo_h98).drop(columns=["preds"]).to_csv(os.path.join(DATA_DIR, "loo_proxy_h98.csv"), index=False)
    pd.DataFrame(loo_gain).drop(columns=["preds"]).to_csv(os.path.join(DATA_DIR, "loo_proxy_gain.csv"), index=False)
    results["loo_proxies"] = {"h98": loo_h98, "gain": loo_gain, "bal4_exact": loo_bal4}

    # ------------------------------------------------------------------
    # 4. Regularized Cross-Machine Shape Scaling & Overfit/Identifiability
    # ------------------------------------------------------------------
    print("\n[4. Regularized Cross-Machine Shape Scaling (DIII-D n=260 + AUG n=51 + TCV n=2 + JET n=1)]")
    # Build harmonized table for log(H98) ~ (delta_u, delta_l, ln_kappa_a, ln_eps, ln_P)
    # Assign DIII-D armor campaign LCFS delta_u = -0.50, delta_l = -0.50 (Marinoni 2026 / Paz-Soldan 2024;
    # sensitivity tested below at -0.35, -0.45, -0.55!)
    def build_pooled(d3d_delta=-0.50):
        rows = []
        for _, r in d3d_sub.iterrows():
            rows.append(dict(machine="DIII-D", delta_u=d3d_delta, delta_l=d3d_delta,
                             kappa_a=r["kappa_a"], eps=r["eps"], R=r["rsurf"], P=r["ptot"],
                             q95=r["q95"], H98=r["h98"], source="PazSoldan2024_xlsx"))
        for _, r in am.iterrows():
            rows.append(dict(machine="AUG", delta_u=r["delta_top"], delta_l=r["delta_bot"],
                             kappa_a=1.480, eps=0.2814, R=1.634, P=r["P_MW"],
                             q95=5.3, H98=r["H98"], source="Vanovac2026_Fig3_9_11"))
        # TCV elongation scan (Balestri 2026 Fig 9-11, P=0.5 MW ECRH + ~0.2 MW Ohmic => P_tot~0.75 MW)
        rows.append(dict(machine="TCV", delta_u=-0.276, delta_l=-0.273,
                         kappa_a=1.548, eps=0.2719, R=0.883, P=0.75, q95=3.5, H98=0.90, source="Balestri2026_85531"))
        rows.append(dict(machine="TCV", delta_u=-0.192, delta_l=-0.251,
                         kappa_a=0.972, eps=0.2706, R=0.881, P=0.75, q95=3.5, H98=0.77, source="Balestri2026_86414"))
        # JET #105835 (Balestri 2026 Fig 19 & text P=20 MW, H98=0.82)
        rows.append(dict(machine="JET", delta_u=-0.223, delta_l=+0.275,
                         kappa_a=1.546, eps=0.3135, R=2.900, P=20.0, q95=3.78, H98=0.82, source="Balestri2026_105835"))
        return pd.DataFrame(rows)

    pooled = build_pooled(-0.50)
    pooled.to_csv(os.path.join(DATA_DIR, "harmonized_multimachine_nt.csv"), index=False)
    feat_cols = ["delta_u", "delta_l", "ln_ka", "ln_eps", "ln_P"]
    pooled["ln_ka"] = np.log(pooled["kappa_a"])
    pooled["ln_eps"] = np.log(pooled["eps"])
    pooled["ln_P"] = np.log(pooled["P"])
    pooled["ln_H98"] = np.log(pooled["H98"])

    # Equal-device weights (avoid DIII-D 83% dominance!) AND row-weighted comparison!
    dev_counts = pooled["machine"].value_counts()
    w_eq = pooled["machine"].map(lambda m: len(pooled) / (len(dev_counts) * dev_counts[m])).values
    print(f"  Pooled counts: {dev_counts.to_dict()} (total={len(pooled)})")

    X_p = pooled[feat_cols].values
    y_p = pooled["ln_H98"].values
    devs_p = pooled["machine"].values
    # Check condition number (raw standardized) & correlation with device indicator!
    Z_p = (X_p - X_p.mean(0)) / X_p.std(0)
    sv_p = np.linalg.svd(Z_p, compute_uv=False)
    cond_p = float(sv_p[0] / sv_p[-1])
    # Device-weighted design matrix
    Z_w = (X_p - np.average(X_p, axis=0, weights=w_eq)) / np.sqrt(np.average((X_p - np.average(X_p, axis=0, weights=w_eq))**2, axis=0, weights=w_eq))
    sv_w = np.linalg.svd(Z_w * np.sqrt(w_eq)[:, None], compute_uv=False)
    cond_w = float(sv_w[0] / sv_w[-1])
    print(f"  Design matrix cond# (row-wt) = {cond_p:.2f}, singular vals = {np.round(sv_p, 2)}")
    print(f"  Design matrix cond# (eq-dev) = {cond_w:.2f}, singular vals = {np.round(sv_w, 2)}")
    # Check R^2 predicting each shape variable from device dummies alone (confounding diagnostic!)
    print("  Variance explained by device identity alone (R^2_dev — confounding check!):")
    D_dum = pd.get_dummies(pooled["machine"]).values.astype(float)
    r2_dev_map = {}
    for col in feat_cols:
        yv_c = pooled[col].values
        bd, *_ = np.linalg.lstsq(D_dum, yv_c, rcond=None)
        r2d = 1.0 - np.var(yv_c - D_dum @ bd) / np.var(yv_c)
        r2_dev_map[col] = float(r2d)
        print(f"    {col:8s}: R2_device = {r2d:.4f}")

    # Ridge regularization path with strict LOO-by-device (eq-device and row-weighted!)
    lambdas = np.logspace(-4, 4, 33)
    mm_path = []
    for lam in lambdas:
        for wmode, wvec in [("row_weighted", np.ones(len(pooled))), ("equal_device", w_eq)]:
            # Compute df_eff on full weighted standardized X
            mu_f = np.average(X_p, axis=0, weights=wvec)
            sd_f = np.sqrt(np.average((X_p - mu_f)**2, axis=0, weights=wvec))
            Z_f = (X_p - mu_f) / sd_f
            sw_f = np.sqrt(wvec)
            sv_f = np.linalg.svd(Z_f * sw_f[:, None], compute_uv=False)
            df_eff = float(np.sum(sv_f**2 / (sv_f**2 + lam)))
            # Full fit coefficients (unstandardized)
            m_full = Ridge(alpha=lam).fit(Z_f, y_p, sample_weight=wvec)
            coef_raw = m_full.coef_ / sd_f

            # Strict LOO-by-device predictions!
            pred_loo = np.zeros(len(pooled))
            dev_rmses = {}
            for dv in ["DIII-D", "AUG", "TCV", "JET"]:
                te = (devs_p == dv); tr = ~te
                wt = wvec[tr]
                mu_t = np.average(X_p[tr], axis=0, weights=wt)
                sd_t = np.sqrt(np.average((X_p[tr] - mu_t)**2, axis=0, weights=wt))
                sd_t = np.where(sd_t < 1e-8, 1.0, sd_t)
                Zt = (X_p[tr] - mu_t) / sd_t
                Zte = (X_p[te] - mu_t) / sd_t
                m_t = Ridge(alpha=lam).fit(Zt, y_p[tr], sample_weight=wt)
                pred_loo[te] = m_t.predict(Zte)
                dev_rmses[dv] = float(np.sqrt(np.mean((y_p[te] - pred_loo[te])**2)))
            overall_rmse = float(np.sqrt(np.average((y_p - pred_loo)**2, weights=wvec)))
            rec = dict(weight_mode=wmode, lam=float(lam), df_eff=df_eff,
                       loo_rmse_all=overall_rmse,
                       loo_rmse_DIIID=dev_rmses["DIII-D"], loo_rmse_AUG=dev_rmses["AUG"],
                       loo_rmse_TCV=dev_rmses["TCV"], loo_rmse_JET=dev_rmses["JET"])
            for cn, cf in zip(feat_cols, coef_raw):
                rec[f"b_{cn}"] = float(cf)
            mm_path.append(rec)
    df_mm = pd.DataFrame(mm_path)
    df_mm.to_csv(os.path.join(DATA_DIR, "multimachine_ridge_loo_path.csv"), index=False)

    print("\n  Strict LOO-by-device Ridge path (key lambda points):")
    for wmode in ["row_weighted", "equal_device"]:
        sub_m = df_mm[df_mm["weight_mode"] == wmode]
        best = sub_m.loc[sub_m["loo_rmse_all"].idxmin()]
        unreg = sub_m.iloc[0]
        print(f"  [{wmode}]")
        print(f"    Unreg (lam=1e-4, df={unreg['df_eff']:.2f}): LOO RMSE all={unreg['loo_rmse_all']:.3f} "
              f"[D3D={unreg['loo_rmse_DIIID']:.3f}, AUG={unreg['loo_rmse_AUG']:.3f}, TCV={unreg['loo_rmse_TCV']:.3f}, JET={unreg['loo_rmse_JET']:.3f}]")
        print(f"      coefs: du={unreg['b_delta_u']:+.2f}, dl={unreg['b_delta_l']:+.2f}, ka={unreg['b_ln_ka']:+.2f}, eps={unreg['b_ln_eps']:+.2f}, P={unreg['b_ln_P']:+.2f}")
        print(f"    Best  (lam={best['lam']:.2g}, df={best['df_eff']:.2f}): LOO RMSE all={best['loo_rmse_all']:.3f} "
              f"[D3D={best['loo_rmse_DIIID']:.3f}, AUG={best['loo_rmse_AUG']:.3f}, TCV={best['loo_rmse_TCV']:.3f}, JET={best['loo_rmse_JET']:.3f}]")
        print(f"      coefs: du={best['b_delta_u']:+.2f}, dl={best['b_delta_l']:+.2f}, ka={best['b_ln_ka']:+.2f}, eps={best['b_ln_eps']:+.2f}, P={best['b_ln_P']:+.2f}")

    # Bootstrap (N=5000) of equal-device Ridge at lam=10 vs unreg, INCLUDING digitization & DIII-D delta uncertainty!
    rng = np.random.default_rng(77)
    N_mb = 5000
    b_boot_unreg = np.zeros((N_mb, 5))
    b_boot_lam10 = np.zeros((N_mb, 5))
    idx_d3d = np.where(devs_p == "DIII-D")[0]
    idx_aug = np.where(devs_p == "AUG")[0]
    idx_tcv = np.where(devs_p == "TCV")[0]
    idx_jet = np.where(devs_p == "JET")[0]
    for i in range(N_mb):
        # Resample within DIII-D & AUG, keep TCV & JET with shape/H98 error jitter!
        ii = np.concatenate([
            rng.choice(idx_d3d, len(idx_d3d), replace=True),
            rng.choice(idx_aug, len(idx_aug), replace=True),
            idx_tcv, idx_jet
        ])
        Xi = X_p[ii].copy()
        yi = y_p[ii].copy()
        wi = w_eq[ii]
        # Propagate DIII-D unmeasured (delta_u, delta_l) uncertainty +-0.05 & AUG digitization +-0.006, H98 +-0.02, TCV +-0.05
        m_d3d = (devs_p[ii] == "DIII-D")
        m_aug = (devs_p[ii] == "AUG")
        m_tj  = np.isin(devs_p[ii], ["TCV", "JET"])
        d_shift = rng.normal(0.0, 0.05)  # systematic campaign delta uncertainty!
        Xi[m_d3d, 0] += d_shift
        Xi[m_d3d, 1] += d_shift
        Xi[m_aug, 0] += rng.normal(0.0, 0.006, m_aug.sum())
        Xi[m_aug, 1] += rng.normal(0.0, 0.006, m_aug.sum())
        yi[m_aug] += rng.normal(0.0, 0.015, m_aug.sum())
        yi[m_tj]  += rng.normal(0.0, 0.05, m_tj.sum())
        mu_i = np.average(Xi, axis=0, weights=wi)
        sd_i = np.sqrt(np.average((Xi - mu_i)**2, axis=0, weights=wi))
        Zi = (Xi - mu_i) / sd_i
        b_boot_unreg[i] = Ridge(alpha=1e-4).fit(Zi, yi, sample_weight=wi).coef_ / sd_i
        b_boot_lam10[i] = Ridge(alpha=10.0).fit(Zi, yi, sample_weight=wi).coef_ / sd_i
    print("\n  Equal-device bootstrap + digitization/DIII-D-delta error propagation (N=5000):")
    boot_mm = []
    for j, cn in enumerate(feat_cols):
        u_lo, u_hi = np.quantile(b_boot_unreg[:, j], [0.025, 0.975])
        r_lo, r_hi = np.quantile(b_boot_lam10[:, j], [0.025, 0.975])
        print(f"    {cn:8s} | unreg 95%CI=[{u_lo:+.2f}, {u_hi:+.2f}] | Ridge(10) med={np.median(b_boot_lam10[:,j]):+.2f}, 95%CI=[{r_lo:+.2f}, {r_hi:+.2f}]")
        boot_mm.append(dict(param=cn, unreg_med=float(np.median(b_boot_unreg[:,j])), unreg_lo=float(u_lo), unreg_hi=float(u_hi),
                            lam10_med=float(np.median(b_boot_lam10[:,j])), lam10_lo=float(r_lo), lam10_hi=float(r_hi)))
    pd.DataFrame(boot_mm).to_csv(os.path.join(DATA_DIR, "multimachine_bootstrap_ci.csv"), index=False)

    # Sensitivity to assumed DIII-D delta (-0.35, -0.45, -0.50, -0.55)
    print("\n  Sensitivity to assumed DIII-D campaign delta (equal-device unreg vs Ridge lam=10):")
    sens_d = []
    for d3 in [-0.35, -0.45, -0.50, -0.55]:
        pp = build_pooled(d3)
        pp["ln_ka"] = np.log(pp["kappa_a"]); pp["ln_eps"] = np.log(pp["eps"]); pp["ln_P"] = np.log(pp["P"])
        Xp = pp[feat_cols].values; yp = np.log(pp["H98"].values)
        mu = np.average(Xp, axis=0, weights=w_eq)
        sd = np.sqrt(np.average((Xp - mu)**2, axis=0, weights=w_eq))
        Zp = (Xp - mu) / sd
        cu = Ridge(alpha=1e-4).fit(Zp, yp, sample_weight=w_eq).coef_ / sd
        cr = Ridge(alpha=10.0).fit(Zp, yp, sample_weight=w_eq).coef_ / sd
        print(f"    d_D3D={d3:.2f}: unreg du={cu[0]:+.2f}, dl={cu[1]:+.2f} | Ridge(10) du={cr[0]:+.2f}, dl={cr[1]:+.2f}, ka={cr[2]:+.2f}, P={cr[4]:+.2f}")
        sens_d.append(dict(d_D3D=d3, unreg_du=float(cu[0]), unreg_dl=float(cu[1]),
                           r10_du=float(cr[0]), r10_dl=float(cr[1]), r10_ka=float(cr[2]), r10_eps=float(cr[3]), r10_P=float(cr[4])))
    results["multimachine_regression"] = {
        "counts": {k: int(v) for k, v in dev_counts.to_dict().items()},
        "cond_row": cond_p, "cond_eq": cond_w,
        "r2_device_alone": r2_dev_map,
        "bootstrap_ci": boot_mm,
        "d3d_delta_sens": sens_d,
    }

    with open(os.path.join(DATA_DIR, "multimachine_loo_summary.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved multimachine_loo_summary.json and all CSV tables.")


if __name__ == "__main__":
    main()
