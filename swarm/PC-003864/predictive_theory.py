#!/usr/bin/env python3
"""
Phase 3: Analytical Three-Mechanism Theory & Out-of-Sample Cross-System Prediction for PC-003864.

Decomposes beta(d_min, c_min, N_min; model) into three physical/statistical mechanisms:
  1. Density-Allometry Scaling:     beta_dens = 1 + gamma_eff * (1 - beta_A)
  2. Footprint/Core-Clipping Shift: beta_clip = lambda_clip * Cov(ln N, ln(A / (A + A0))) / Var(ln N)
  3. Estimator Shift (OLS - LN_free):
       (a) First-order WLS/Jensen decomposition: Delta_Jensen + Delta_Reweight (checks smallness of variance-score term)
       (b) Non-tautological smooth curvature test: Delta_Jensen + c2 * [slope_unw(z^2, z) - slope_w(z^2, z)]
           (zero city-by-city residuals; directly tests the concavity x heteroskedastic-reweighting mechanism!)

All geometric predictors (alpha_rho, clip_A{A0}) are computed STRICTLY on N >= N_min (ZERO target-Y mask!).
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from city_delineation import UrbanSystem
from scaling_models import fit_ln_free

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

A0_GRID = [5, 10, 20, 40, 80, 150, 300, 600, 1200, 2500, 5000]


def compute_exact_geometry_and_estimator_terms(
    sys_obj,
    df_cube,
    y_keys=("odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential", "graced_Industry", "graced_Power"),
):
    """Compute strictly zero-Y-leakage geometric footprint-clipping covariates (on N >= N_min only)
    and both first-order WLS/Jensen and non-tautological smooth-curvature estimator-shift terms!
    """
    cache_cores = {}
    cache_delin = {}

    dc_pairs = df_cube[["d_min", "c_min"]].drop_duplicates().values
    for d_min in np.unique(dc_pairs[:, 0]):
        cache_cores[d_min] = sys_obj.build_density_cores(d_min)
    for d_min, c_min in dc_pairs:
        cs = cache_cores[d_min]
        base = sys_obj.delineate(cs, c_min, y_key=y_keys[0])
        assign = base["assign"]
        valid = assign >= 0
        a_v = assign[valid]
        n_cores = cs["n_cores"]
        ys = {y_keys[0]: base["Y"]}
        for yk in y_keys[1:]:
            if yk in sys_obj.emissions:
                ys[yk] = np.bincount(a_v, weights=sys_obj.emissions[yk][valid], minlength=n_cores)
        cache_delin[(d_min, c_min)] = (base["N"], base["A"], base["n_units"], ys)

    extra_rows = []
    for _, row in df_cube.iterrows():
        d_min, c_min, n_min, yk = row["d_min"], row["c_min"], row["N_min"], row["y_key"]
        N_all, A_all, nu_all, ys = cache_delin[(d_min, c_min)]
        Y_all = ys[yk]

        # 1. STRICTLY ZERO-Y GEOMETRY (computed on N_all >= n_min only; no Y > 0 filter!)
        mg = N_all >= n_min
        Ng = N_all[mg]
        Ag = np.maximum(A_all[mg], 1e-6)
        nug = nu_all[mg]
        lnNg = np.log(Ng)
        zg = lnNg - lnNg.mean()
        vzg = float(np.dot(zg, zg))
        rec = {
            "med_A": float(np.median(Ag)),
            "frac_single_unit": float(np.mean(nug == 1)),
            "slope_inv_nu": float(np.dot(zg, -1.0 / np.maximum(nug, 1.0)) / max(vzg, 1e-12)),
            "mean_ln_rho": float(np.mean(np.log(Ng / Ag))),
        }
        for A0 in A0_GRID:
            cap = np.log(Ag / (Ag + A0))
            rec[f"clip_A{int(A0)}"] = float(np.dot(zg, cap - cap.mean()) / max(vzg, 1e-12))

        # 2. Estimator-shift decomposition on Y > 0 cities (exact same sample as LN_OLS & LN_free)
        my = (N_all >= n_min) & (Y_all > 0)
        N, Y = N_all[my], Y_all[my]
        lnN = np.log(N)
        z = lnN - lnN.mean()
        vz = float(np.dot(z, z))
        lnY = np.log(Y)

        rf = fit_ln_free(N, Y)
        u = np.clip(rf["log_c"] + (rf["delta"] - 2.0) * rf["beta"] * z, -50.0, 40.0)
        s2_vec = np.maximum(np.where(u > 20.0, u, np.log1p(np.exp(np.minimum(u, 20.0)))), 1e-12)
        y_tilde = lnY + 0.5 * s2_vec
        term_jensen = float(-0.5 * np.dot(z, s2_vec - s2_vec.mean()) / vz)
        slope_unw_yt = float(np.dot(z, y_tilde - y_tilde.mean()) / vz)
        w = 1.0 / s2_vec
        w /= w.sum()
        zw = z - np.sum(w * z)
        vzw = float(np.sum(w * zw * zw))
        ytw = y_tilde - np.sum(w * y_tilde)
        slope_w_yt = float(np.sum(w * zw * ytw) / max(vzw, 1e-12))
        term_reweight = slope_unw_yt - slope_w_yt

        # Non-tautological smooth quadratic-curvature reweighting term (zero city-by-city residuals!):
        # Fit smooth quadratic ln(Y/N) ~ c0 + c1*z + c2*z^2, then compute exact reweighting shift of c2*z^2!
        if len(N) >= 5:
            p2 = np.polyfit(z, lnY - lnN, 2)
            curv = float(p2[0])
            z2 = z * z
            sl_unw_z2 = float(np.dot(z, z2 - z2.mean()) / vz)
            sl_w_z2 = float(np.sum(w * zw * (z2 - np.sum(w * z2))) / max(vzw, 1e-12))
            term_curv_reweight = curv * (sl_unw_z2 - sl_w_z2)
        else:
            curv = np.nan
            term_curv_reweight = np.nan

        rec["term_jensen"] = term_jensen
        rec["term_reweight"] = term_reweight
        rec["term_total_est_shift"] = term_jensen + term_reweight
        rec["term_curv_reweight"] = term_curv_reweight
        rec["term_jensen_plus_curv"] = term_jensen + term_curv_reweight
        rec["curv_ln_e"] = curv
        extra_rows.append(rec)

    df_ex = pd.DataFrame(extra_rows, index=df_cube.index)
    # Drop any overlapping columns before concat
    drop_cols = [c for c in df_ex.columns if c in df_cube.columns]
    return pd.concat([df_cube.drop(columns=drop_cols), df_ex], axis=1)


def run_cross_system_prediction(df_all):
    print("\n=====================================================================")
    print("A. ESTIMATOR-SHIFT DECOMPOSITION: OLS - LN_free = Jensen + Reweight")
    print("   (1) Full first-order WLS/Jensen vs (2) Non-tautological smooth curvature")
    print("=====================================================================")
    est_rows = []
    for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential", "graced_Industry", "graced_Power"]:
        sub = df_all[df_all["y_key"] == yk].dropna(subset=["term_jensen_plus_curv"])
        emp = sub["beta_LN_OLS"] - sub["beta_LN_free"]
        j_only = sub["term_jensen"]
        j_plus_w = sub["term_total_est_shift"]
        j_plus_c = sub["term_jensen_plus_curv"]

        r_j = float(emp.corr(j_only))
        rmse_j = float(np.sqrt(np.mean((emp - j_only) ** 2)))
        r_jw = float(emp.corr(j_plus_w))
        rmse_jw = float(np.sqrt(np.mean((emp - j_plus_w) ** 2)))
        r2_jw = float(1.0 - np.sum((emp - j_plus_w) ** 2) / np.sum((emp - emp.mean()) ** 2))
        r_jc = float(emp.corr(j_plus_c))
        rmse_jc = float(np.sqrt(np.mean((emp - j_plus_c) ** 2)))
        r2_jc = float(1.0 - np.sum((emp - j_plus_c) ** 2) / np.sum((emp - emp.mean()) ** 2))
        r_rw_curv = float(sub["term_reweight"].corr(sub["term_curv_reweight"]))
        frac_bound = float((sub["delta_LN_free"] <= 0.501).mean())

        print(f"  {yk:23s} (n={len(sub):4d}, d=0.5:{frac_bound*100:4.1f}%): med_emp={emp.median():+.4f} | "
              f"Jensen r={r_j:.3f} | Smooth(J+Curv): r={r_jc:.3f}, R2={r2_jc:.3f}, RMSE={rmse_jc:.4f} [rw_r={r_rw_curv:.3f}] | "
              f"WLS(J+Rw): r={r_jw:.4f}, R2={r2_jw:.4f}, RMSE={rmse_jw:.4f}")
        est_rows.append({
            "y_key": yk, "n": len(sub), "frac_delta_05": frac_bound,
            "med_emp": float(emp.median()), "med_curv": float(sub["curv_ln_e"].median()),
            "r_jensen": r_j, "rmse_jensen": rmse_j,
            "r_smooth_jc": r_jc, "r2_smooth_jc": r2_jc, "rmse_smooth_jc": rmse_jc, "r_rw_vs_curv": r_rw_curv,
            "r_wls_jw": r_jw, "r2_wls_jw": r2_jw, "rmse_wls_jw": rmse_jw,
        })
    pd.DataFrame(est_rows).to_csv(f"{RES}/estimator_shift_summary.csv", index=False)

    print("\n=====================================================================")
    print("B. CROSS-SYSTEM (LEAVE-ONE-COUNTRY-OUT) PREDICTION (EXTENDED A0 GRID)")
    print("=====================================================================")
    systems = ["UK_MSOA", "FR_Commune", "US_County"]
    results_loco = []

    for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential", "graced_Industry"]:
        sub_y = df_all[df_all["y_key"] == yk].copy()
        print(f"\n--- Indicator: {yk} ---")
        for target_col in ["beta_LN_OLS", "beta_LN_free", "beta_Gamma_GLM", "beta_Person_QPM"]:
            loco_preds_2p = np.zeros(len(sub_y))
            loco_preds_1p = np.zeros(len(sub_y))
            per_sys_stats = []

            for test_sys in systems:
                tr_mask = (sub_y["system"] != test_sys).values
                te_mask = (sub_y["system"] == test_sys).values
                tr = sub_y[tr_mask]
                te = sub_y[te_mask]

                w_tr = np.zeros(len(tr))
                for s in tr["system"].unique():
                    sm = (tr["system"] == s).values
                    w_tr[sm] = 1.0 / np.sum(sm)
                sw = np.sqrt(w_tr)
                y_tr = (tr[target_col] - 1.0).values
                y_te = te[target_col].values

                X1_tr = tr[["alpha_rho"]].values
                c1, _, _, _ = np.linalg.lstsq(X1_tr * sw[:, None], y_tr * sw, rcond=None)
                loco_preds_1p[te_mask] = 1.0 + te[["alpha_rho"]].values @ c1

                best_a0, best_loss, best_c2 = None, 1e30, None
                for A0 in A0_GRID:
                    X2_tr = tr[["alpha_rho", f"clip_A{A0}"]].values
                    c2, _, _, _ = np.linalg.lstsq(X2_tr * sw[:, None], y_tr * sw, rcond=None)
                    loss = float(np.sum(w_tr * (y_tr - X2_tr @ c2) ** 2))
                    if loss < best_loss:
                        best_loss, best_a0, best_c2 = loss, A0, c2
                p2 = 1.0 + te[["alpha_rho", f"clip_A{best_a0}"]].values @ best_c2
                loco_preds_2p[te_mask] = p2

                r_2p = float(np.corrcoef(y_te, p2)[0, 1])
                rmse_2p = float(np.sqrt(np.mean((y_te - p2) ** 2)))
                per_sys_stats.append((test_sys, best_a0, best_c2, r_2p, rmse_2p))

            y_all = sub_y[target_col].values
            r_1 = float(np.corrcoef(y_all, loco_preds_1p)[0, 1])
            rmse_1 = float(np.sqrt(np.mean((y_all - loco_preds_1p) ** 2)))
            r2_1 = float(1.0 - np.sum((y_all - loco_preds_1p) ** 2) / np.sum((y_all - y_all.mean()) ** 2))
            r_2 = float(np.corrcoef(y_all, loco_preds_2p)[0, 1])
            rmse_2 = float(np.sqrt(np.mean((y_all - loco_preds_2p) ** 2)))
            r2_2 = float(1.0 - np.sum((y_all - loco_preds_2p) ** 2) / np.sum((y_all - y_all.mean()) ** 2))
            acc_2 = float(np.mean((y_all > 1.0) == (loco_preds_2p > 1.0)))

            print(f"  {target_col:15s} | 1p-Dens: R2={r2_1:+.3f}, r={r_1:.3f}, RMSE={rmse_1:.3f} | "
                  f"2p-Dens+Clip: R2={r2_2:+.3f}, r={r_2:.3f}, RMSE={rmse_2:.3f}, signAcc={acc_2*100:.1f}%")
            if target_col in ("beta_LN_OLS", "beta_LN_free"):
                for ts, a0, c2, r2s, rm2 in per_sys_stats:
                    print(f"      Held-out {ts:10s}: A0={a0:4d}, params(g={c2[0]:+.2f}, lam={c2[1]:+.2f}) -> r={r2s:.3f}, RMSE={rm2:.3f}")
            results_loco.append({
                "y_key": yk, "model": target_col,
                "r2_1p": r2_1, "r_1p": r_1, "rmse_1p": rmse_1,
                "r2_2p": r2_2, "r_2p": r_2, "rmse_2p": rmse_2, "acc_2p": acc_2,
            })
    return pd.DataFrame(results_loco)


if __name__ == "__main__":
    dfs = []
    for tag, npz_fn, csv_fn in [
        ("UK_MSOA", "uk_msoa.npz", "cube_uk_msoa.csv.gz"),
        ("FR_Commune", "fr_commune.npz", "cube_fr_commune.csv.gz"),
        ("US_County", "us_county.npz", "cube_us_county.csv.gz"),
    ]:
        print(f"Enriching {tag} with zero-Y geometry & two-term estimator shift...", flush=True)
        sys_obj = UrbanSystem.from_npz(tag, f"{DATA}/{npz_fn}")
        df = pd.read_csv(f"{RES}/{csv_fn}")
        df_en = compute_exact_geometry_and_estimator_terms(sys_obj, df)
        df_en.to_csv(f"{RES}/{csv_fn.replace('.csv.gz', '_enriched.csv.gz')}", index=False)
        dfs.append(df_en)

    df_all = pd.concat(dfs, ignore_index=True)
    df_loco = run_cross_system_prediction(df_all)
    df_loco.to_csv(f"{RES}/loco_summary.csv", index=False)
