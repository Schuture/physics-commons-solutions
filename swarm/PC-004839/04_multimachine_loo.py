#!/usr/bin/env python3
"""
04_multimachine_loo.py
Cross-machine synthesis & leave-one-device-out (LOO) evaluation:
  1. Disentangling delta_top, delta_bot, P, and W_fi/W_mhd inside digitized AUG (Vanovac 2026)
  2. Zero-shape-parameter engineering law transfer: DIII-D -> AUG (Fig. 10 tau_E vs P_net)
  3. Zero-shape-parameter geometric-proxy LOO prediction of NT/PT gain & H98 across DIII-D/TCV/AUG/JET
  4. Regularized cross-machine shape scaling regression (Ridge path, df_eff, condition number,
     strict LOO-by-device blow-up diagnostic, error-propagation bootstrap N=5000).
"""
import os
import sys
import json
import importlib.util
import warnings
warnings.filterwarnings("ignore")
sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.stats import gaussian_kde
from sklearn.linear_model import Ridge

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")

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
    print("[1. Within-AUG Confounding Analysis (Vanovac 2026 digitized n=50)]")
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
    b_ipb = np.array([np.log(IPB98["C"]), IPB98["ip"], IPB98["bt"], IPB98["ne"], IPB98["P"]])
    b_lun = np.array([np.log(0.0821), 1.02, 0.11, 0.51, -0.91])
    b_kde_lin = np.array(d3d_res["lunia_replication"]["kde_lin"]["beta"])
    b_kde_log = np.array(d3d_res["lunia_replication"]["kde_log"]["beta"])
    b_ols = np.array(d3d_res["lunia_replication"]["ols"]["beta"])
    b_bh = np.array(d3d_res["bayesian"]["base"]["mean"])
    # Fit exact +vrot on DIII-D ext_f
    ef = d3d[d3d["valid_tauth"] & d3d["fgw_le_1"] & d3d["has_rot"] & d3d["has_zeff"] & d3d["ti_core"].notna()].copy()
    sf_ef = ef["kappa_a"]**IPB98["kappa_a"] * ef["eps"]**IPB98["eps"] * ef["rsurf"]**IPB98["R"] * 2.0**IPB98["M"]
    X_vr = np.column_stack([np.ones(len(ef)), np.log(ef["ip"]), np.log(ef["bcentr"]), np.log(ef["density"]),
                            np.log(ef["ptot"]), np.log(ef["v_rot,core"])])
    b_vr, *_ = np.linalg.lstsq(X_vr, np.log(ef["tauth"]/sf_ef), rcond=None)

    transfer_rows = []
    tau_obs = aug_f10["tau_E_s"].values
    y_obs_aug = np.log(tau_obs)
    var_y_aug = float(np.var(y_obs_aug))
    P_aug = aug_f10["P_net_MW"].values
    ne_aug = aug_f10["ne_mid_1e19"].values
    bins_aug = aug_f10["ne_bin"].values
    n_aug = len(tau_obs)

    preds_by_geom = {}
    for gname, Ip, Bt, R, ka, eps in geom_aug_list:
        sf_a = R**IPB98["R"] * ka**IPB98["kappa_a"] * eps**IPB98["eps"] * 2.0**IPB98["M"]
        sf_a_noM = R**IPB98["R"] * ka**IPB98["kappa_a"] * eps**IPB98["eps"]
        models_pred = [
            ("IPB98(y,2)_PT_ref",     ipb98_tau(Ip, Bt, ne_aug, P_aug, R, ka, eps)),
            ("Lunia2025_Tab1(noM)",   np.exp(b_lun[0]) * Ip**b_lun[1] * Bt**b_lun[2] * ne_aug**b_lun[3] * P_aug**b_lun[4] * sf_a_noM),
            ("DIIID_KDE_lin_M2",      np.exp(b_kde_lin[0]) * Ip**b_kde_lin[1] * Bt**b_kde_lin[2] * ne_aug**b_kde_lin[3] * P_aug**b_kde_lin[4] * sf_a),
            ("DIIID_KDE_log_M2",      np.exp(b_kde_log[0]) * Ip**b_kde_log[1] * Bt**b_kde_log[2] * ne_aug**b_kde_log[3] * P_aug**b_kde_log[4] * sf_a),
            ("DIIID_OLS_n260",        np.exp(b_ols[0]) * Ip**b_ols[1] * Bt**b_ols[2] * ne_aug**b_ols[3] * P_aug**b_ols[4] * sf_a),
            ("DIIID_BayesHier_n260",  np.exp(b_bh[0]) * Ip**b_bh[1] * Bt**b_bh[2] * ne_aug**b_bh[3] * P_aug**b_bh[4] * sf_a),
            ("DIIID+vrot(30km/s)",    np.exp(b_vr[0]) * Ip**b_vr[1] * Bt**b_vr[2] * ne_aug**b_vr[3] * P_aug**b_vr[4] * (30.0**b_vr[5]) * sf_a),
            ("DIIID+vrot(66km/s)",    np.exp(b_vr[0]) * Ip**b_vr[1] * Bt**b_vr[2] * ne_aug**b_vr[3] * P_aug**b_vr[4] * (66.0**b_vr[5]) * sf_a),
        ]
        preds_by_geom[gname] = {mnm: np.log(tp) for mnm, tp in models_pred}
        # Note: Check Lunia C with M^0.19 NOT double-counted! In 02_diiid_reanalysis, noM gave C=0.0863!
        var_tau_aug = float(np.var(tau_obs))
        for mnm, t_pred in models_pred:
            # Multiplicative bias ratio (obs / pred), log-RMSE, bias-variance decomposition, AND linear-space tau_E metrics
            lr = y_obs_aug - np.log(t_pred)
            mse_log = float(np.mean(lr**2))
            rmse_log = float(np.sqrt(mse_log))
            mae_rel = float(np.mean(np.abs(tau_obs / t_pred - 1.0)))
            med_rat = float(np.median(tau_obs / t_pred))
            bias_log = float(np.mean(lr))
            var_e = float(np.var(lr))
            sd_resid = float(np.sqrt(var_e))
            frac_bias = float((bias_log**2) / mse_log)
            r2_oos = float(1.0 - mse_log / var_y_aug)
            r2_cent = float(1.0 - var_e / var_y_aug)
            sl_res, _ = np.polyfit(np.log(P_aug), lr, 1)
            # Linear-space tau_E [s] OOS metrics
            e_lin = tau_obs - t_pred
            rmse_lin = float(np.sqrt(np.mean(e_lin**2)))
            mae_lin = float(np.mean(np.abs(e_lin)))
            r2_oos_lin = float(1.0 - np.mean(e_lin**2) / var_tau_aug)
            if gname == "Balestri_43493_Ip0.6":
                print(f"  [{gname}] {mnm:22s}: obs/pred med={med_rat:.3f}, logRMSE={rmse_log:.3f}, R2_log={r2_oos:+.3f}, "
                      f"R2_lin={r2_oos_lin:+.3f}, R2_cent={r2_cent:+.3f} (bias^2={100*frac_bias:4.1f}%), res_slope(lnP)={sl_res:+.3f}")
            transfer_rows.append(dict(aug_geom=gname, model=mnm, obs_over_pred_med=med_rat,
                                      bias_log=bias_log, sd_resid_log=sd_resid, frac_mse_bias=frac_bias,
                                      rmse_log=rmse_log, mae_rel=mae_rel, r2_oos=r2_oos,
                                      r2_centered=r2_cent, r2_oos_lin=r2_oos_lin,
                                      rmse_lin_s=rmse_lin, mae_lin_s=mae_lin, resid_slope_lnP=float(sl_res)))
    df_tr = pd.DataFrame(transfer_rows)
    df_tr.to_csv(os.path.join(DATA_DIR, "loo_diiid_to_aug_transfer.csv"), index=False)
    print("  Check Ip=0.8 MA typo sensitivity for Lunia2025:",
          f"obs/pred med={df_tr[(df_tr['aug_geom']=='Check_Ip0.8_typo')&(df_tr['model']=='Lunia2025_Tab1(noM)')]['obs_over_pred_med'].values[0]:.3f}")
    results["diiid_to_aug_transfer"] = transfer_rows

    # ------------------------------------------------------------------
    # 2b. Paired Bootstrap & Joint DIII-D+AUG Uncertainty on AUG Transfer
    # ------------------------------------------------------------------
    print("\n[2b. Paired Bootstrap (B=20,000) & Joint DIII-D+AUG Uncertainty on AUG Fig. 10 (n=39)]")
    rng_tr = np.random.default_rng(42)
    B_tr = 20000
    idx_iid = rng_tr.integers(0, n_aug, size=(B_tr, n_aug))
    bin_indices = [np.where(bins_aug == bn)[0] for bn in ["ne_3_4", "ne_4_5", "ne_5_6"]]
    idx_strat = np.hstack([rng_tr.choice(bi, size=(B_tr, len(bi)), replace=True) for bi in bin_indices])
    yb_iid = y_obs_aug[idx_iid]
    vy_iid = np.var(yb_iid, axis=1)
    yb_st = y_obs_aug[idx_strat]
    vy_st = np.var(yb_st, axis=1)
    vt_iid = np.var(tau_obs[idx_iid], axis=1)
    # Coarse (ne_bin, 0.5 MW) discharge-cluster bootstrap indices (B=10,000) & sign-flip permutation matrix (B=50,000)
    rng_extra = np.random.default_rng(777)
    cl_ids = np.array([f"{b}_{int(round(p * 2.0))}" for b, p in zip(bins_aug, P_aug)])
    ucl = np.unique(cl_ids)
    cl_map = {c: np.where(cl_ids == c)[0] for c in ucl}
    B_cl = 10000
    cl_draws = [np.concatenate([cl_map[c] for c in rng_extra.choice(ucl, size=len(ucl), replace=True)]) for _ in range(B_cl)]
    B_perm = 50000
    perm_signs = rng_extra.choice([-1.0, 1.0], size=(B_perm, n_aug))

    def _r2_oos(y_v, yp_v):
        return float(1.0 - np.mean((y_v - yp_v)**2) / np.var(y_v))

    boot_rows = []
    for gname in ["Balestri_43493_Ip0.6", "Std_AUG_Ip0.6"]:
        y_ipb_g = preds_by_geom[gname]["IPB98(y,2)_PT_ref"]
        e_ipb_g = y_obs_aug - y_ipb_g
        se_ipb_g = e_ipb_g**2
        r2_ipb_obs = _r2_oos(y_obs_aug, y_ipb_g)
        r2_ipb_iid = 1.0 - np.mean(se_ipb_g[idx_iid], axis=1) / vy_iid
        r2_ipb_st = 1.0 - np.mean(se_ipb_g[idx_strat], axis=1) / vy_st
        rmse_ipb_iid = np.sqrt(np.mean(se_ipb_g[idx_iid], axis=1))
        vc_ipb_iid = np.var(e_ipb_g[idx_iid], axis=1)
        # Linear-space IPB98 baseline
        se_lin_ipb = (tau_obs - np.exp(y_ipb_g))**2
        r2_lin_ipb_obs = float(1.0 - np.mean(se_lin_ipb) / np.var(tau_obs))
        r2_lin_ipb_iid = 1.0 - np.mean(se_lin_ipb[idx_iid], axis=1) / vt_iid
        if gname == "Balestri_43493_Ip0.6":
            print(f"  IPB98(y,2) own R2_log={r2_ipb_obs:+.4f}, 95% AUG-boot CI=[{np.quantile(r2_ipb_iid,0.025):+.4f}, {np.quantile(r2_ipb_iid,0.975):+.4f}] | R2_lin={r2_lin_ipb_obs:+.4f}")
        for mnm, yp_m in preds_by_geom[gname].items():
            if mnm == "IPB98(y,2)_PT_ref":
                continue
            e_m = y_obs_aug - yp_m
            se_m = e_m**2
            r2_m_obs = _r2_oos(y_obs_aug, yp_m)
            dr2_obs = r2_m_obs - r2_ipb_obs
            r2_m_iid = 1.0 - np.mean(se_m[idx_iid], axis=1) / vy_iid
            dr2_iid = r2_m_iid - r2_ipb_iid
            r2_m_st = 1.0 - np.mean(se_m[idx_strat], axis=1) / vy_st
            dr2_st = r2_m_st - r2_ipb_st
            drmse_iid = np.sqrt(np.mean(se_m[idx_iid], axis=1)) - rmse_ipb_iid
            # Linear-space tau_E paired bootstrap
            se_lin_m = (tau_obs - np.exp(yp_m))**2
            r2_lin_m_obs = float(1.0 - np.mean(se_lin_m) / np.var(tau_obs))
            dr2_lin_obs = r2_lin_m_obs - r2_lin_ipb_obs
            dr2_lin_iid = (1.0 - np.mean(se_lin_m[idx_iid], axis=1) / vt_iid) - r2_lin_ipb_iid
            p_boot_lin_2s = float(2.0 * min(np.mean(dr2_lin_iid >= 0), np.mean(dr2_lin_iid <= 0)))
            # Coarse discharge-cluster bootstrap & paired sign-flip permutation test
            dr2_cl = np.array([(np.mean(se_ipb_g[ii]) - np.mean(se_m[ii])) / np.var(y_obs_aug[ii]) for ii in cl_draws])
            d_sq = se_m - se_ipb_g
            perm_d = np.mean(perm_signs * d_sq[None, :], axis=1)
            p_perm_log = float(np.mean(np.abs(perm_d) >= abs(np.mean(d_sq))))

            # BCa 95% CI on i.i.d. bootstrap
            z0 = stats.norm.ppf(np.clip(np.mean(dr2_iid < dr2_obs), 1e-6, 1.0 - 1e-6))
            jk = np.array([_r2_oos(np.delete(y_obs_aug, k), np.delete(yp_m, k))
                           - _r2_oos(np.delete(y_obs_aug, k), np.delete(y_ipb_g, k)) for k in range(n_aug)])
            jk_m = jk.mean()
            acc = float(np.sum((jk_m - jk)**3) / (6.0 * (np.sum((jk_m - jk)**2)**1.5 + 1e-18)))
            q_lo = float(stats.norm.cdf(z0 + (z0 + stats.norm.ppf(0.025)) / max(1e-6, 1.0 - acc * (z0 + stats.norm.ppf(0.025)))))
            q_hi = float(stats.norm.cdf(z0 + (z0 + stats.norm.ppf(0.975)) / max(1e-6, 1.0 - acc * (z0 + stats.norm.ppf(0.975)))))
            bca_lo, bca_hi = np.quantile(dr2_iid, [np.clip(q_lo, 0.0, 1.0), np.clip(q_hi, 0.0, 1.0)])

            # Centered R2 difference (bias-removed)
            dr2c_obs = float((np.var(e_ipb_g) - np.var(e_m)) / var_y_aug)
            dr2c_iid = (vc_ipb_iid - np.var(e_m[idx_iid], axis=1)) / vy_iid

            # Paired tests on squared log-errors d_i = e_m^2 - e_ipb^2 (negative = model better)
            _, p_t = stats.ttest_1samp(d_sq, 0.0)
            _, p_w = stats.wilcoxon(d_sq)
            n_better = int(np.sum(d_sq < 0))
            p_sign = float(stats.binomtest(n_better, n_aug, 0.5).pvalue)
            pr_pos = float(np.mean(dr2_iid > 0))
            p_boot_2s = float(2.0 * min(np.mean(dr2_iid >= 0), np.mean(dr2_iid <= 0)))

            rec_b = dict(
                aug_geom=gname, model=mnm, r2_oos=r2_m_obs, r2_ipb98=r2_ipb_obs,
                delta_r2=dr2_obs,
                r2_ci95_lo=float(np.quantile(r2_m_iid, 0.025)), r2_ci95_hi=float(np.quantile(r2_m_iid, 0.975)),
                dr2_iid_lo=float(np.quantile(dr2_iid, 0.025)), dr2_iid_hi=float(np.quantile(dr2_iid, 0.975)),
                dr2_bca_lo=float(bca_lo), dr2_bca_hi=float(bca_hi),
                dr2_strat_lo=float(np.quantile(dr2_st, 0.025)), dr2_strat_hi=float(np.quantile(dr2_st, 0.975)),
                dr2_clust_lo=float(np.quantile(dr2_cl, 0.025)), dr2_clust_hi=float(np.quantile(dr2_cl, 0.975)),
                drmse_iid_lo=float(np.quantile(drmse_iid, 0.025)), drmse_iid_hi=float(np.quantile(drmse_iid, 0.975)),
                pr_dr2_gt0=pr_pos, p_boot_2s=p_boot_2s, p_perm_log=p_perm_log, p_paired_t=float(p_t), p_wilcoxon=float(p_w),
                n_better_of_39=n_better, p_sign=p_sign,
                delta_r2_cent=dr2c_obs,
                dr2_cent_lo=float(np.quantile(dr2c_iid, 0.025)), dr2_cent_hi=float(np.quantile(dr2c_iid, 0.975)),
                r2_oos_lin=r2_lin_m_obs, delta_r2_lin=dr2_lin_obs,
                dr2_lin_iid_lo=float(np.quantile(dr2_lin_iid, 0.025)), dr2_lin_iid_hi=float(np.quantile(dr2_lin_iid, 0.975)),
                p_boot_lin_2s=p_boot_lin_2s,
            )
            boot_rows.append(rec_b)
            if gname == "Balestri_43493_Ip0.6":
                print(f"  {mnm:22s}: dR2_log={dr2_obs:+.4f} [{rec_b['dr2_iid_lo']:+.4f}, {rec_b['dr2_iid_hi']:+.4f}] "
                      f"(p_boot={p_boot_2s:.3f}, p_perm={p_perm_log:.3f}) | "
                      f"dR2_lin={dr2_lin_obs:+.4f} [{rec_b['dr2_lin_iid_lo']:+.4f}, {rec_b['dr2_lin_iid_hi']:+.4f}] (p={p_boot_lin_2s:.3f})")

    # Per-density-bin and low-vs-high-power breakdown on Balestri_43493_Ip0.6
    strat_rows = []
    for slbl, smask in [
        ("ne_3_4", bins_aug == "ne_3_4"),
        ("ne_4_5", bins_aug == "ne_4_5"),
        ("ne_5_6", bins_aug == "ne_5_6"),
        ("P_lt_3.5MW", P_aug < 3.5),
        ("P_ge_3.5MW", P_aug >= 3.5),
    ]:
        ym = y_obs_aug[smask]
        for mnm in ["IPB98(y,2)_PT_ref", "DIIID_KDE_lin_M2", "Lunia2025_Tab1(noM)",
                    "DIIID_BayesHier_n260", "DIIID_OLS_n260", "DIIID_KDE_log_M2"]:
            em = ym - preds_by_geom["Balestri_43493_Ip0.6"][mnm][smask]
            strat_rows.append(dict(
                stratum=slbl, n=int(smask.sum()), model=mnm,
                obs_over_pred_med=float(np.median(np.exp(em))),
                rmse_log=float(np.sqrt(np.mean(em**2))),
                r2_oos_log=float(1.0 - np.mean(em**2) / np.var(ym)),
            ))
    pd.DataFrame(strat_rows).to_csv(os.path.join(DATA_DIR, "loo_diiid_to_aug_stratified.csv"), index=False)

    # Bootstrap convergence check for KDE-lin vs IPB98(y,2)
    e_k0 = y_obs_aug - preds_by_geom["Balestri_43493_Ip0.6"]["DIIID_KDE_lin_M2"]
    se_k0 = e_k0**2
    se_i0 = (y_obs_aug - preds_by_geom["Balestri_43493_Ip0.6"]["IPB98(y,2)_PT_ref"])**2
    boot_conv = []
    for B_c in [2000, 5000, 10000, 20000, 50000]:
        rc = np.random.default_rng(42)
        ii = rc.integers(0, n_aug, size=(B_c, n_aug))
        dr = (np.mean(se_i0[ii], axis=1) - np.mean(se_k0[ii], axis=1)) / np.var(y_obs_aug[ii], axis=1)
        boot_conv.append(dict(B=B_c, dr2_lo=float(np.quantile(dr, 0.025)), dr2_hi=float(np.quantile(dr, 0.975)),
                              pr_gt0=float(np.mean(dr > 0))))

    # Joint DIII-D training-set uncertainty + 39-point AUG resampling (Balestri_43493_Ip0.6)
    sf_d3d = (d3d_sub["kappa_a"].values**IPB98["kappa_a"] * d3d_sub["eps"].values**IPB98["eps"] *
              d3d_sub["rsurf"].values**IPB98["R"] * 2.0**IPB98["M"])
    y_d3d = np.log(d3d_sub["tauth"].values / sf_d3d)
    X_d3d = np.column_stack([np.ones(len(d3d_sub)), np.log(d3d_sub["ip"]), np.log(d3d_sub["bcentr"]),
                             np.log(d3d_sub["density"]), np.log(d3d_sub["ptot"])])
    shots_d3d = d3d_sub["shotnum"].values

    def _kde_w(X_feat):
        Z = (X_feat - X_feat.mean(axis=0)) / X_feat.std(axis=0)
        dens = gaussian_kde(Z.T, bw_method="scott")(Z.T)
        w = 1.0 / np.maximum(dens, 1e-12)
        return w / w.mean()

    def _wls_b(Xm, ym, wm):
        sw = np.sqrt(wm)
        b_v, *_ = np.linalg.lstsq(Xm * sw[:, None], ym * sw, rcond=None)
        return b_v

    w_kde_lin = _kde_w(d3d_sub[["ip", "bcentr", "density", "ptot"]].values)
    w_kde_log = _kde_w(X_d3d[:, 1:])

    Ip0, Bt0, R0_a, ka0, eps0 = 0.6, 2.5, 1.634, 1.480, 0.2814
    sf_a0 = R0_a**IPB98["R"] * ka0**IPB98["kappa_a"] * eps0**IPB98["eps"] * 2.0**IPB98["M"]
    X_aug0 = np.column_stack([np.ones(n_aug), np.full(n_aug, np.log(Ip0)), np.full(n_aug, np.log(Bt0)),
                              np.log(ne_aug), np.log(P_aug)])
    y_ipb0 = preds_by_geom["Balestri_43493_Ip0.6"]["IPB98(y,2)_PT_ref"]

    rng_j = np.random.default_rng(123)
    ug_d = np.unique(shots_d3d)
    G_d = len(ug_d)
    idx_map_d = {g: np.where(shots_d3d == g)[0] for g in ug_d}
    B_j = 2000
    joint_unc = {}
    for mnm, w_vec in [("DIIID_KDE_lin_M2", w_kde_lin), ("DIIID_KDE_log_M2", w_kde_log),
                       ("DIIID_OLS_n260", np.ones(len(y_d3d)))]:
        r2_d3d_only = np.zeros(B_j)
        dr2_joint = np.zeros(B_j)
        for bi in range(B_j):
            chosen = rng_j.choice(ug_d, size=G_d, replace=True)
            ii = np.concatenate([idx_map_d[g] for g in chosen])
            b_i = _wls_b(X_d3d[ii], y_d3d[ii], w_vec[ii])
            yp_i = np.log(sf_a0) + X_aug0 @ b_i
            r2_d3d_only[bi] = 1.0 - np.mean((y_obs_aug - yp_i)**2) / var_y_aug
            jj = rng_j.integers(0, n_aug, size=n_aug)
            vy_j = np.var(y_obs_aug[jj])
            dr2_joint[bi] = (np.mean((y_obs_aug[jj] - y_ipb0[jj])**2) - np.mean((y_obs_aug[jj] - yp_i[jj])**2)) / vy_j
        joint_unc[mnm] = dict(
            d3d_only_r2_lo=float(np.quantile(r2_d3d_only, 0.025)),
            d3d_only_r2_hi=float(np.quantile(r2_d3d_only, 0.975)),
            joint_dr2_lo=float(np.quantile(dr2_joint, 0.025)),
            joint_dr2_hi=float(np.quantile(dr2_joint, 0.975)),
            joint_pr_gt0=float(np.mean(dr2_joint > 0)),
        )

    # Also check re-estimating KDE weights on each DIII-D shot-cluster resample (B=1000)
    X_lin_feat = d3d_sub[["ip", "bcentr", "density", "ptot"]].values
    B_rk = 1000
    r2_rk = np.zeros(B_rk); dr2_rk = np.zeros(B_rk)
    for bi in range(B_rk):
        chosen = rng_j.choice(ug_d, size=G_d, replace=True)
        ii = np.concatenate([idx_map_d[g] for g in chosen])
        Xf = X_lin_feat[ii] + rng_j.normal(0.0, 1e-6, size=(len(ii), 4))
        b_i = _wls_b(X_d3d[ii], y_d3d[ii], _kde_w(Xf))
        yp_i = np.log(sf_a0) + X_aug0 @ b_i
        r2_rk[bi] = 1.0 - np.mean((y_obs_aug - yp_i)**2) / var_y_aug
        jj = rng_j.integers(0, n_aug, size=n_aug)
        dr2_rk[bi] = (np.mean((y_obs_aug[jj] - y_ipb0[jj])**2) - np.mean((y_obs_aug[jj] - yp_i[jj])**2)) / np.var(y_obs_aug[jj])
    joint_unc["DIIID_KDE_lin_reKDE"] = dict(
        d3d_only_r2_lo=float(np.quantile(r2_rk, 0.025)), d3d_only_r2_hi=float(np.quantile(r2_rk, 0.975)),
        joint_dr2_lo=float(np.quantile(dr2_rk, 0.025)), joint_dr2_hi=float(np.quantile(dr2_rk, 0.975)),
        joint_pr_gt0=float(np.mean(dr2_rk > 0)),
    )

    # Exact Bayes Hier Gibbs posterior propagation (importing bayesian_hierarchical_gibbs from 02_diiid_reanalysis.py)
    spec02 = importlib.util.spec_from_file_location("m02_diiid", os.path.join(BASE_DIR, "02_diiid_reanalysis.py"))
    m02_mod = importlib.util.module_from_spec(spec02)
    spec02.loader.exec_module(m02_mod)
    bh_post = m02_mod.bayesian_hierarchical_gibbs(X_d3d, y_d3d, shots_d3d, n_chains=4, n_warmup=1500, n_samples=5000, prior_sd=10.0, seed=11)
    flat_bh = bh_post["flat_beta"]
    draw_bh = rng_j.integers(0, len(flat_bh), size=B_j)
    r2_bh_o = np.zeros(B_j); dr2_bh_j = np.zeros(B_j)
    for bi in range(B_j):
        yp_i = np.log(sf_a0) + X_aug0 @ flat_bh[draw_bh[bi]]
        r2_bh_o[bi] = 1.0 - np.mean((y_obs_aug - yp_i)**2) / var_y_aug
        jj = rng_j.integers(0, n_aug, size=n_aug)
        dr2_bh_j[bi] = (np.mean((y_obs_aug[jj] - y_ipb0[jj])**2) - np.mean((y_obs_aug[jj] - yp_i[jj])**2)) / np.var(y_obs_aug[jj])
    joint_unc["DIIID_BayesHier_n260"] = dict(
        d3d_only_r2_lo=float(np.quantile(r2_bh_o, 0.025)), d3d_only_r2_hi=float(np.quantile(r2_bh_o, 0.975)),
        joint_dr2_lo=float(np.quantile(dr2_bh_j, 0.025)), joint_dr2_hi=float(np.quantile(dr2_bh_j, 0.975)),
        joint_pr_gt0=float(np.mean(dr2_bh_j > 0)),
    )

    # Joint DIII-D shot-cluster + AUG resampling for DIII-D + ln(v_rot) at 30 and 66 km/s
    y_ef_v = np.log(ef["tauth"].values / sf_ef.values)
    shots_ef = ef["shotnum"].values
    ug_ef = np.unique(shots_ef)
    idx_map_ef = {g: np.where(shots_ef == g)[0] for g in ug_ef}
    for vr_lbl, vr_val in [("DIIID+vrot(30km/s)", 30.0), ("DIIID+vrot(66km/s)", 66.0)]:
        X_aug_vr = np.column_stack([X_aug0, np.full(n_aug, np.log(vr_val))])
        r2_vr_o = np.zeros(B_j); dr2_vr_j = np.zeros(B_j)
        for bi in range(B_j):
            chosen = rng_j.choice(ug_ef, size=len(ug_ef), replace=True)
            ii = np.concatenate([idx_map_ef[g] for g in chosen])
            b_i, *_ = np.linalg.lstsq(X_vr[ii], y_ef_v[ii], rcond=None)
            yp_i = np.log(sf_a0) + X_aug_vr @ b_i
            r2_vr_o[bi] = 1.0 - np.mean((y_obs_aug - yp_i)**2) / var_y_aug
            jj = rng_j.integers(0, n_aug, size=n_aug)
            dr2_vr_j[bi] = (np.mean((y_obs_aug[jj] - y_ipb0[jj])**2) - np.mean((y_obs_aug[jj] - yp_i[jj])**2)) / np.var(y_obs_aug[jj])
        joint_unc[vr_lbl] = dict(
            d3d_only_r2_lo=float(np.quantile(r2_vr_o, 0.025)), d3d_only_r2_hi=float(np.quantile(r2_vr_o, 0.975)),
            joint_dr2_lo=float(np.quantile(dr2_vr_j, 0.025)), joint_dr2_hi=float(np.quantile(dr2_vr_j, 0.975)),
            joint_pr_gt0=float(np.mean(dr2_vr_j > 0)),
        )

    print("  Joint DIII-D training + AUG 39-pt resampling 95% CIs (vs IPB98):")
    for mnm, ju in joint_unc.items():
        print(f"    {mnm:22s}: D3D-only R2=[{ju['d3d_only_r2_lo']:+.3f}, {ju['d3d_only_r2_hi']:+.3f}] | "
              f"Joint dR2=[{ju['joint_dr2_lo']:+.3f}, {ju['joint_dr2_hi']:+.3f}], P(>0)={ju['joint_pr_gt0']:.3f}")

    # Merge joint uncertainty into boot_rows for Balestri_43493_Ip0.6
    for r in boot_rows:
        if r["aug_geom"] == "Balestri_43493_Ip0.6" and r["model"] in joint_unc:
            r.update(joint_unc[r["model"]])
    df_boot = pd.DataFrame(boot_rows)
    df_boot.to_csv(os.path.join(DATA_DIR, "loo_diiid_to_aug_bootstrap.csv"), index=False)

    # Mean log-prediction extrapolation decomposition at AUG mean (Ip=0.6, Bt=2.5, ne, P)
    # Both raw MA/T units and unit-invariant lever-arm shifts relative to DIII-D geometric mean
    x_aug_mean = np.array([1.0, np.log(Ip0), np.log(Bt0), float(np.mean(np.log(ne_aug))), float(np.mean(np.log(P_aug)))])
    x_d3d_mean = np.array([0.0, float(np.mean(np.log(d3d_sub["ip"]))), float(np.mean(np.log(d3d_sub["bcentr"].abs()))),
                           float(np.mean(np.log(d3d_sub["density"]))), float(np.mean(np.log(d3d_sub["ptot"])))])
    b_lun_eq = b_lun.copy(); b_lun_eq[0] -= IPB98["M"] * np.log(2.0)
    extrap_decomp = {}
    extrap_decomp_ui = {}
    for mnm, bv in [("Lunia2025_Tab1(noM)", b_lun_eq), ("DIIID_KDE_lin_M2", b_kde_lin),
                    ("DIIID_KDE_log_M2", b_kde_log), ("DIIID_OLS_n260", b_ols), ("DIIID_BayesHier_n260", b_bh)]:
        parts = (bv - b_ipb) * x_aug_mean
        extrap_decomp[mnm] = dict(total=float(parts.sum()), lnC=float(parts[0]), Ip=float(parts[1]),
                                  Bt=float(parts[2]), ne=float(parts[3]), P=float(parts[4]))
        dx = x_aug_mean[1:] - x_d3d_mean[1:]
        p_ui = (bv[1:] - b_ipb[1:]) * dx
        d_d3d_mean = float((bv[0] - b_ipb[0]) + np.dot(bv[1:] - b_ipb[1:], x_d3d_mean[1:]))
        extrap_decomp_ui[mnm] = dict(total=float(d_d3d_mean + p_ui.sum()), at_d3d_geomean=d_d3d_mean,
                                     Ip=float(p_ui[0]), Bt=float(p_ui[1]), ne=float(p_ui[2]), P=float(p_ui[3]))

    # AUG density-bin width + digitization jitter sensitivity (B=5000)
    lo_map = {"ne_3_4": 3.0, "ne_4_5": 4.0, "ne_5_6": 5.0}
    ne_lo = np.array([lo_map[b] for b in bins_aug])
    dr2_ne = np.zeros(5000)
    for bi in range(5000):
        ne_i = ne_lo + rng_j.uniform(0.0, 1.0, size=n_aug)
        P_i = np.clip(P_aug + rng_j.normal(0.0, aug_f10["P_net_err"].values), 0.1, None)
        t_i = np.clip(tau_obs + rng_j.normal(0.0, aug_f10["tau_E_err"].values), 1e-4, None)
        yi = np.log(t_i)
        Xi = np.column_stack([np.ones(n_aug), np.full(n_aug, np.log(Ip0)), np.full(n_aug, np.log(Bt0)), np.log(ne_i), np.log(P_i)])
        yp_k = np.log(sf_a0) + Xi @ b_kde_lin
        yp_i = np.log(sf_a0) + Xi @ b_ipb
        dr2_ne[bi] = (np.mean((yi - yp_i)**2) - np.mean((yi - yp_k)**2)) / np.var(yi)

    # DIII-D KDE hyperparameter & power-definition specification sensitivity -> AUG Fig. 10
    def _fit_d3d_spec(space="lin", bw="scott", power=1.0, clip=None, use_pin=False):
        pcol = "pin_loss_calc" if use_pin else "ptot"
        Xs = np.column_stack([np.ones(len(d3d_sub)), np.log(d3d_sub["ip"]), np.log(d3d_sub["bcentr"]),
                              np.log(d3d_sub["density"]), np.log(d3d_sub[pcol])])
        Xf = d3d_sub[["ip", "bcentr", "density", pcol]].values if space == "lin" else Xs[:, 1:]
        Z = (Xf - Xf.mean(axis=0)) / Xf.std(axis=0)
        if isinstance(bw, (int, float)):
            kde = gaussian_kde(Z.T, bw_method=lambda k: k.scotts_factor() * bw)
        else:
            kde = gaussian_kde(Z.T, bw_method=bw)
        w = (1.0 / np.maximum(kde(Z.T), 1e-12))**power
        if clip is not None:
            lo_q, hi_q = np.quantile(w, clip)
            w = np.clip(w, lo_q, hi_q)
        w = w / w.mean()
        return _wls_b(Xs, y_d3d, w)

    spec_defs = [
        ("KDE-lin_bw0.5xScott",  dict(space="lin", bw=0.5)),
        ("KDE-lin_bw0.75xScott", dict(space="lin", bw=0.75)),
        ("KDE-lin_bw1.0xScott",  dict(space="lin", bw="scott")),
        ("KDE-lin_Silverman",    dict(space="lin", bw="silverman")),
        ("KDE-lin_bw1.5xScott",  dict(space="lin", bw=1.5)),
        ("KDE-lin_bw2.0xScott",  dict(space="lin", bw=2.0)),
        ("KDE-lin_clip5_95",     dict(space="lin", bw="scott", clip=(0.05, 0.95))),
        ("KDE-lin_power0.5",     dict(space="lin", bw="scott", power=0.5)),
        ("KDE-lin_PinMinusWdot", dict(space="lin", bw="scott", use_pin=True)),
        ("KDE-log_bw1.0xScott",  dict(space="log", bw="scott")),
        ("KDE-log_clip5_95",     dict(space="log", bw="scott", clip=(0.05, 0.95))),
        ("KDE-log_power0.5",     dict(space="log", bw="scott", power=0.5)),
        ("KDE-log_PinMinusWdot", dict(space="log", bw="scott", use_pin=True)),
    ]
    spec_rows = []
    var_tau0 = float(np.var(tau_obs))
    for sname, kw in spec_defs:
        bs = _fit_d3d_spec(**kw)
        yp_s = np.log(sf_a0) + X_aug0 @ bs
        e_s = y_obs_aug - yp_s
        spec_rows.append(dict(
            spec=sname, alpha_I=float(bs[1]), alpha_B=float(bs[2]), alpha_n=float(bs[3]), alpha_P=float(bs[4]),
            obs_over_pred_med=float(np.median(np.exp(e_s))),
            r2_oos_log=float(1.0 - np.mean(e_s**2) / var_y_aug),
            r2_oos_lin=float(1.0 - np.mean((tau_obs - np.exp(yp_s))**2) / var_tau0),
            r2_centered=float(1.0 - np.var(e_s) / var_y_aug),
        ))
    pd.DataFrame(spec_rows).to_csv(os.path.join(DATA_DIR, "loo_diiid_to_aug_spec_sensitivity.csv"), index=False)

    results["diiid_to_aug_bootstrap"] = {
        "B_aug": B_tr,
        "B_joint": B_j,
        "B_cluster": B_cl,
        "n_coarse_clusters": int(len(ucl)),
        "B_perm": B_perm,
        "ipb98_r2_ci95_balestri": [float(np.quantile(1.0 - np.mean(se_i0[idx_iid], axis=1) / vy_iid, 0.025)),
                                   float(np.quantile(1.0 - np.mean(se_i0[idx_iid], axis=1) / vy_iid, 0.975))],
        "models": boot_rows,
        "stratified": strat_rows,
        "spec_sensitivity": spec_rows,
        "kde_lin_convergence": boot_conv,
        "joint_d3d_aug": joint_unc,
        "extrapolation_decomp_vs_ipb98": extrap_decomp,
        "extrapolation_decomp_unit_invariant_vs_d3d_geomean": extrap_decomp_ui,
        "aug_ne_bin_dig_jitter_dr2_ci95": [float(np.quantile(dr2_ne, 0.025)), float(np.quantile(dr2_ne, 0.975))],
    }

    # ------------------------------------------------------------------
    # 3. Zero-Shape-Parameter Geometric-Proxy LOO Prediction
    # ------------------------------------------------------------------
    print("\n[3. Zero-Shape-Parameter Geometric-Proxy LOO Tests]")
    # Part A: Experimental H98 across 7 distinct shape configurations spanning 4 devices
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

    print("  [A] Experimental ln(H98) across 7 shapes / 4 devices (TCV k=1.5/0.95, DIII-D lim/div, AUG strong/weak, JET):")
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
    print("\n[4. Regularized Cross-Machine Shape Scaling (DIII-D n=260 + AUG n=50 + TCV n=2 + JET n=1)]")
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
