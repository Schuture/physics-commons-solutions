#!/usr/bin/env python3
"""
Phase 4b: Definitive 3D Regime-Robustness Atlas, Matched-Weighting Cross-System Prediction
(strictly zero target-Y geometry, extended A0 grid), Cross-Granularity Out-of-Sample Test
(UK_LTLA & FR_EPCI), Zero-Shot Micro-Transfer, and Dragon-King / M_min Sensitivity for PC-003864.
"""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from city_delineation import UrbanSystem
from scaling_models import fit_ln_ols

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

A0_GRID = (5, 10, 20, 40, 80, 150, 300, 600, 1200, 2500, 5000)


def add_weighted_geometry(sys_obj, df_cube, A0_list=A0_GRID):
    """Compute strictly ZERO-Y-LEAKAGE unweighted, sqrt(N)-weighted, and N-weighted geometric
    covariates strictly on N_all >= N_min (NO Y > 0 filter!).
    """
    cache_cores = {}
    cache_delin = {}
    dc_pairs = df_cube[["d_min", "c_min"]].drop_duplicates().values
    for d_min in np.unique(dc_pairs[:, 0]):
        cache_cores[d_min] = sys_obj.build_density_cores(d_min)
    for d_min, c_min in dc_pairs:
        cs = cache_cores[d_min]
        base = sys_obj.delineate(cs, c_min, y_key="odiac_annual")
        cache_delin[(d_min, c_min)] = (base["N"], base["A"], base["n_units"])

    rows = []
    for _, row in df_cube.iterrows():
        N_all, A_all, nu_all = cache_delin[(row["d_min"], row["c_min"])]
        m = N_all >= row["N_min"]
        N, A = N_all[m], np.maximum(A_all[m], 1e-6)
        lnN, lnA = np.log(N), np.log(A)
        z = lnN - lnN.mean()
        vz = float(np.dot(z, z))
        # Population weights (matched weight for Person_QPM)
        wN = N / N.sum()
        zN = lnN - np.sum(wN * lnN)
        vzN = float(np.sum(wN * zN * zN))
        # Sqrt-population weights (matched weight for intermediate delta~1.5 LN_free)
        ws = np.sqrt(N); ws /= ws.sum()
        zs = lnN - np.sum(ws * lnN)
        vzs = float(np.sum(ws * zs * zs))

        rec = {
            "alpha_rho_g": 1.0 - float(np.dot(z, lnA - lnA.mean()) / max(vz, 1e-12)),
            "alpha_rho_wN": 1.0 - float(np.sum(wN * zN * (lnA - np.sum(wN * lnA))) / max(vzN, 1e-12)),
            "alpha_rho_ws": 1.0 - float(np.sum(ws * zs * (lnA - np.sum(ws * lnA))) / max(vzs, 1e-12)),
        }
        for A0 in A0_list:
            cap = np.log(A / (A + A0))
            rec[f"clip_g_A{A0}"] = float(np.dot(z, cap - cap.mean()) / max(vz, 1e-12))
            rec[f"clip_wN_A{A0}"] = float(np.sum(wN * zN * (cap - np.sum(wN * cap))) / max(vzN, 1e-12))
            rec[f"clip_ws_A{A0}"] = float(np.sum(ws * zs * (cap - np.sum(ws * cap))) / max(vzs, 1e-12))
        rows.append(rec)

    df_new = pd.DataFrame(rows)
    drop_cols = [c for c in df_new.columns if c in df_cube.columns]
    return pd.concat([df_cube.drop(columns=drop_cols).reset_index(drop=True), df_new], axis=1)


def analyze_regime_zones(df_all):
    """Map exact statistically robust vs regime-flipping zones in (d_min, c_min, N_min) x 6 models."""
    print("\n===============================================================================")
    print("1. 3D BOUNDARY-ZONE x ESTIMATOR REGIME ROBUSTNESS ATLAS (ODIAC 1km & GRACED)")
    print("===============================================================================")
    dc_map = {"UK_MSOA": 125.0, "FR_Commune": 40.0, "US_County": 35.0}

    def assign_zone(r):
        dc = dc_map[r["system"]]
        if r["d_min"] < dc:
            return "Z1_SubPercolation"
        elif (0.05 <= r["c_min"] <= 0.30) and (r["N_min"] >= 50_000):
            return "Z2_FunctionalMetro"
        elif (r["c_min"] >= 0.50) and (r["N_min"] >= 50_000):
            return "Z3a_MorphCore_Large"
        elif r["N_min"] <= 10_000:
            return "Z3b_SmallTowns_LowNmin"
        else:
            return "Z4_Transition"

    df_all["zone"] = df_all.apply(assign_zone, axis=1)
    zone_rows = []
    for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential", "graced_Industry", "graced_Power"]:
        print(f"\n--- Indicator: {yk} ---")
        sub_y = df_all[df_all["y_key"] == yk]
        for sys_name in ["UK_MSOA", "FR_Commune", "US_County"]:
            sub_s = sub_y[sub_y["system"] == sys_name]
            for zname in ["Z1_SubPercolation", "Z2_FunctionalMetro", "Z3a_MorphCore_Large", "Z3b_SmallTowns_LowNmin"]:
                sz = sub_s[sub_s["zone"] == zname]
                if len(sz) == 0:
                    continue
                agree_3 = ((sz["reg_LN_OLS"] == sz["reg_LN_free"]) & (sz["reg_LN_free"] == sz["reg_Gamma_GLM"])).mean()
                flip_ols_lnf = (sz["reg_LN_OLS"] != sz["reg_LN_free"]).mean()
                row = {
                    "y_key": yk, "system": sys_name, "zone": zname, "n_cells": len(sz),
                    "OLS_med": sz["beta_LN_OLS"].median(), "OLS_iqr": sz["beta_LN_OLS"].quantile(0.75) - sz["beta_LN_OLS"].quantile(0.25),
                    "LNf_med": sz["beta_LN_free"].median(), "LNf_iqr": sz["beta_LN_free"].quantile(0.75) - sz["beta_LN_free"].quantile(0.25),
                    "Gauss_med": sz["beta_Gauss_free"].median(),
                    "Gam_med": sz["beta_Gamma_GLM"].median(),
                    "Per_med": sz["beta_Person_QPM"].median(),
                    "ring_core_med": sz["ring_core_e_ratio"].median(),
                    "OLS_sub": (sz["reg_LN_OLS"] == "sublinear").mean(),
                    "OLS_lin": (sz["reg_LN_OLS"] == "linear").mean(),
                    "OLS_sup": (sz["reg_LN_OLS"] == "superlinear").mean(),
                    "LNf_sub": (sz["reg_LN_free"] == "sublinear").mean(),
                    "LNf_lin": (sz["reg_LN_free"] == "linear").mean(),
                    "LNf_sup": (sz["reg_LN_free"] == "superlinear").mean(),
                    "Gam_sup": (sz["reg_Gamma_GLM"] == "superlinear").mean(),
                    "Gauss_sup": (sz["reg_Gauss_free"] == "superlinear").mean(),
                    "Per_sub": (sz["reg_Person_QPM"] == "sublinear").mean(),
                    "Per_sup": (sz["reg_Person_QPM"] == "superlinear").mean(),
                    "agree_3": agree_3, "flip_ols_lnf": flip_ols_lnf,
                }
                zone_rows.append(row)
                if yk in ("odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential"):
                    print(f"  {sys_name:10s} | {zname:22s} (n={len(sz):3d}, r/c={row['ring_core_med']:.2f}): "
                          f"OLS={row['OLS_med']:.3f}(sub:{row['OLS_sub']*100:2.0f}%/lin:{row['OLS_lin']*100:2.0f}%/sup:{row['OLS_sup']*100:4.1f}%) | "
                          f"LNf={row['LNf_med']:.3f}(sub:{row['LNf_sub']*100:2.0f}%/lin:{row['LNf_lin']*100:2.0f}%/sup:{row['LNf_sup']*100:4.1f}%) | "
                          f"Per={row['Per_med']:.3f}(sub:{row['Per_sub']*100:2.0f}%/sup:{row['Per_sup']*100:4.1f}%) | "
                          f"flip={flip_ols_lnf*100:2.0f}%")
    pd.DataFrame(zone_rows).to_csv(f"{RES}/regime_zones_summary.csv", index=False)


def analyze_dragon_king_and_mmin(df_all):
    print("\n===============================================================================")
    print("2. DRAGON-KING (LEAVE-LARGEST-CITY-OUT) & M_min CUTOFF CONVERGENCE")
    print("===============================================================================")
    for yk in ["odiac_annual", "graced_Total4"]:
        sub = df_all[df_all["y_key"] == yk]
        print(f"\n--- Dragon-king shift (beta_full - beta_no_top1) for {yk} ---")
        for s in ["UK_MSOA", "FR_Commune", "US_County"]:
            ss = sub[sub["system"] == s].dropna(subset=["beta_LN_OLS_no1"])
            parts = []
            for m, col_no1 in [("LN_OLS", "beta_LN_OLS_no1"), ("LN_free", "beta_LN_free_no1"),
                               ("Gamma_GLM", "beta_Gamma_no1"), ("Person_QPM", "beta_Person_no1")]:
                diff = ss[f"beta_{m}"] - ss[col_no1]
                parts.append(f"{m}: med={diff.median():+.3f} (max|d|={diff.abs().max():.3f})")
            print(f"  {s:10s} (top1_share med={ss['top1_share'].median():.3f}): " + " | ".join(parts))

    print("\n--- M_min cutoff stability (ODIAC 1km: M >= 20 vs 30 vs 40 vs 60) ---")
    sub_od = df_all[df_all["y_key"] == "odiac_annual"]
    for s in ["UK_MSOA", "FR_Commune", "US_County"]:
        ss = sub_od[sub_od["system"] == s]
        line = []
        for mcut in [20, 30, 40, 60]:
            sm = ss[ss["M"] >= mcut]
            line.append(f"M>={mcut:2d}(n={len(sm):4d}): OLS={sm['beta_LN_OLS'].median():.3f}, LNf={sm['beta_LN_free'].median():.3f}, Per={sm['beta_Person_QPM'].median():.3f}")
        print(f"  {s:10s}: " + " | ".join(line))


def run_matched_loco_and_cross_granularity(df_all, df_coarse):
    print("\n===============================================================================")
    print("3. MATCHED-WEIGHTING LOCO CROSS-SYSTEM & CROSS-GRANULARITY PREDICTION")
    print("   [Strictly zero target-Y geometry; extended A0 grid 5..5000 km^2]")
    print("===============================================================================")
    systems = ["UK_MSOA", "FR_Commune", "US_County"]
    rows = []
    per_sys_rows = []

    for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential", "graced_Industry"]:
        sub_y = df_all[df_all["y_key"] == yk].copy()
        print(f"\n--- Indicator: {yk} ---")
        model_specs = [
            ("beta_LN_OLS", "alpha_rho_g", "clip_g_A"),
            ("beta_Gamma_GLM", "alpha_rho_g", "clip_g_A"),
            ("beta_LN_free", "alpha_rho_ws", "clip_ws_A"),
            ("beta_Person_QPM", "alpha_rho_wN", "clip_wN_A"),
        ]
        for tcol, acol, cprefix in model_specs:
            p0 = np.zeros(len(sub_y))
            p1 = np.zeros(len(sub_y))
            p2 = np.zeros(len(sub_y))
            per_sys = []

            for test_sys in systems:
                tr = sub_y[sub_y["system"] != test_sys]
                te = sub_y[sub_y["system"] == test_sys]
                te_mask = (sub_y["system"] == test_sys).values

                w_tr = np.zeros(len(tr))
                for s in tr["system"].unique():
                    sm = (tr["system"] == s).values
                    w_tr[sm] = 1.0 / np.sum(sm)
                sw = np.sqrt(w_tr)
                y_tr = (tr[tcol] - 1.0).values
                y_te = te[tcol].values

                p0[te_mask] = 1.0 + float(np.sum(w_tr * y_tr) / np.sum(w_tr))

                X1_tr = tr[[acol]].values
                c1, _, _, _ = np.linalg.lstsq(X1_tr * sw[:, None], y_tr * sw, rcond=None)
                p1[te_mask] = 1.0 + te[[acol]].values @ c1

                best_a0, best_loss, best_c2 = None, 1e30, None
                for A0 in A0_GRID:
                    X2_tr = tr[[acol, f"{cprefix}{A0}"]].values
                    c2, _, _, _ = np.linalg.lstsq(X2_tr * sw[:, None], y_tr * sw, rcond=None)
                    loss = float(np.sum(w_tr * (y_tr - X2_tr @ c2) ** 2))
                    if loss < best_loss:
                        best_loss, best_a0, best_c2 = loss, A0, c2
                pred2 = 1.0 + te[[acol, f"{cprefix}{best_a0}"]].values @ best_c2
                p2[te_mask] = pred2

                r_s = float(np.corrcoef(y_te, pred2)[0, 1]) if np.std(pred2) > 1e-12 else 0.0
                rmse_s = float(np.sqrt(np.mean((y_te - pred2) ** 2)))
                r2_raw = float(1.0 - np.sum((y_te - pred2) ** 2) / np.sum((y_te - y_te.mean()) ** 2))
                y_dm, p_dm = y_te - y_te.mean(), pred2 - pred2.mean()
                r2_within = float(1.0 - np.sum((y_dm - p_dm) ** 2) / np.sum(y_dm ** 2))
                per_sys.append((test_sys, best_a0, best_c2, r_s, r2_raw, r2_within, rmse_s))
                per_sys_rows.append({
                    "y_key": yk, "model": tcol, "test_sys": test_sys,
                    "A0": best_a0, "gamma_eff": float(best_c2[0]), "lam_clip": float(best_c2[1]),
                    "r": r_s, "r2_raw": r2_raw, "r2_within": r2_within, "rmse": rmse_s,
                })

            y_all = sub_y[tcol].values
            r2_0 = float(1.0 - np.sum((y_all - p0) ** 2) / np.sum((y_all - y_all.mean()) ** 2))
            r2_1 = float(1.0 - np.sum((y_all - p1) ** 2) / np.sum((y_all - y_all.mean()) ** 2))
            r2_2 = float(1.0 - np.sum((y_all - p2) ** 2) / np.sum((y_all - y_all.mean()) ** 2))
            r_2 = float(np.corrcoef(y_all, p2)[0, 1])
            rho_2 = float(stats.spearmanr(y_all, p2).statistic)
            rmse_0 = float(np.sqrt(np.mean((y_all - p0) ** 2)))
            rmse_2 = float(np.sqrt(np.mean((y_all - p2) ** 2)))
            acc_2 = float(np.mean((y_all > 1.0) == (p2 > 1.0)))

            print(f"  {tcol:15s} ({acol:12s}): Const(R2={r2_0:+.3f}, RMSE={rmse_0:.3f}) | "
                  f"M1-Dens(R2={r2_1:+.3f}) | M2-Dens+Clip(R2={r2_2:+.3f}, r={r_2:.3f}, rho={rho_2:.3f}, RMSE={rmse_2:.3f}, sign={acc_2*100:.1f}%)")
            for ts, a0, c2, rs, r2raw, r2w, rms in per_sys:
                print(f"      Held-out {ts:10s}: A0={a0:4d}, (g={c2[0]:+.2f}, lam={c2[1]:+.2f}) -> r={rs:.3f}, R2_raw={r2raw:+.3f}, R2_within={r2w:+.3f}, RMSE={rms:.3f}")
            rows.append({
                "y_key": yk, "model": tcol, "weight_col": acol,
                "r2_const": r2_0, "rmse_const": rmse_0,
                "r2_1p": r2_1, "r2_2p": r2_2, "r_2p": r_2, "spearman_2p": rho_2, "rmse_2p": rmse_2, "sign_acc": acc_2,
            })

    print("\n--- STRICT CROSS-COUNTRY + CROSS-GRANULARITY TEST (Predict Coarsened UK_LTLA & FR_EPCI!) ---")
    cg_rows = []
    for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential"]:
        for test_coarse, excl_fine in [("UK_LTLA", "UK_MSOA"), ("FR_EPCI", "FR_Commune")]:
            tr = df_all[(df_all["y_key"] == yk) & (df_all["system"] != excl_fine)]
            te = df_coarse[(df_coarse["y_key"] == yk) & (df_coarse["system"] == test_coarse)]
            w_tr = np.zeros(len(tr))
            for s in tr["system"].unique():
                sm = (tr["system"] == s).values
                w_tr[sm] = 1.0 / np.sum(sm)
            sw = np.sqrt(w_tr)
            for tcol, acol, cprefix in [("beta_LN_OLS", "alpha_rho_g", "clip_g_A"), ("beta_LN_free", "alpha_rho_ws", "clip_ws_A")]:
                y_tr = (tr[tcol] - 1.0).values
                y_te = te[tcol].values
                best_a0, best_loss, best_c2 = None, 1e30, None
                for A0 in A0_GRID:
                    X2_tr = tr[[acol, f"{cprefix}{A0}"]].values
                    c2, _, _, _ = np.linalg.lstsq(X2_tr * sw[:, None], y_tr * sw, rcond=None)
                    loss = float(np.sum(w_tr * (y_tr - X2_tr @ c2) ** 2))
                    if loss < best_loss:
                        best_loss, best_a0, best_c2 = loss, A0, c2
                pred = 1.0 + te[[acol, f"{cprefix}{best_a0}"]].values @ best_c2
                rmse = float(np.sqrt(np.mean((y_te - pred) ** 2)))
                mae = float(np.mean(np.abs(y_te - pred)))
                r = float(np.corrcoef(y_te, pred)[0, 1])
                sign_acc = float(np.mean((y_te > 1.0) == (pred > 1.0)))
                print(f"  {yk:22s} | {tcol:12s} -> Held-out {test_coarse:7s} (A0={best_a0:4d}): "
                      f"obs_med={np.median(y_te):.3f}, pred_med={np.median(pred):.3f}, r={r:.3f}, RMSE={rmse:.3f}, sign={sign_acc*100:.1f}%")
                cg_rows.append({
                    "y_key": yk, "model": tcol, "target": test_coarse, "A0": best_a0,
                    "obs_med": float(np.median(y_te)), "pred_med": float(np.median(pred)),
                    "r": r, "rmse": rmse, "mae": mae, "sign_acc": sign_acc,
                })

    pd.DataFrame(rows).to_csv(f"{RES}/loco_matched_summary.csv", index=False)
    pd.DataFrame(per_sys_rows).to_csv(f"{RES}/loco_per_country.csv", index=False)
    pd.DataFrame(cg_rows).to_csv(f"{RES}/cross_granularity_prediction.csv", index=False)


def run_zero_shot_micro_transfer(df_all):
    """ZERO city-cube regression: learn ONLY unit-level micro density elasticity gamma_micro
    from the OTHER TWO countries' elementary units (pop-weighted), synthesize Y_hat_u = N_u * rho_u^gamma_micro
    on held-out country's units, run 3D delineation cube, and compare with observed beta_OLS.
    """
    print("\n===============================================================================")
    print("4. ZERO-SHOT MICRO-UNIT TRANSFER (ZERO CITY-LEVEL TRAINING!)")
    print("===============================================================================")
    sys_objs = {
        "UK_MSOA": UrbanSystem.from_npz("UK_MSOA", f"{DATA}/uk_msoa.npz"),
        "FR_Commune": UrbanSystem.from_npz("FR_Commune", f"{DATA}/fr_commune.npz"),
        "US_County": UrbanSystem.from_npz("US_County", f"{DATA}/us_county.npz"),
    }
    gammas = {}
    for sname, s in sys_objs.items():
        gammas[sname] = {}
        for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential"]:
            y = s.emissions[yk]
            m = (s.pop > 0) & (s.area_km2 > 0) & (y > 0)
            lr = np.log(s.density[m]); le = np.log(y[m] / s.pop[m]); w = s.pop[m]
            mr = np.average(lr, weights=w); me = np.average(le, weights=w)
            gammas[sname][yk] = float(np.average((lr - mr) * (le - me), weights=w) / np.average((lr - mr) ** 2, weights=w))

    zs_rows = []
    for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential"]:
        print(f"\n--- Zero-shot micro transfer: {yk} ---")
        for test_s in ["UK_MSOA", "FR_Commune", "US_County"]:
            g_train = float(np.mean([gammas[s][yk] for s in sys_objs if s != test_s]))
            s = sys_objs[test_s]
            y_syn = s.pop * (np.maximum(s.density, 1e-3) ** g_train)
            sub = df_all[(df_all["system"] == test_s) & (df_all["y_key"] == yk)].copy()
            cache_c = {}
            cache_d = {}
            preds = []
            for _, row in sub.iterrows():
                d0, c0, n0 = row["d_min"], row["c_min"], row["N_min"]
                if d0 not in cache_c:
                    cache_c[d0] = s.build_density_cores(d0)
                if (d0, c0) not in cache_d:
                    cs = cache_c[d0]
                    base = s.delineate(cs, c0, y_key="odiac_annual")
                    assign = base["assign"]; valid = assign >= 0
                    Y_syn_c = np.bincount(assign[valid], weights=y_syn[valid], minlength=cs["n_cores"])
                    cache_d[(d0, c0)] = (base["N"], Y_syn_c)
                N_c, Y_c = cache_d[(d0, c0)]
                m = (N_c >= n0) & (Y_c > 0)
                preds.append(fit_ln_ols(N_c[m], Y_c[m])["beta"])
            preds = np.array(preds)
            obs_ols = sub["beta_LN_OLS"].values
            obs_lnf = sub["beta_LN_free"].values
            r_ols = float(np.corrcoef(obs_ols, preds)[0, 1])
            r_lnf = float(np.corrcoef(obs_lnf, preds)[0, 1])
            rmse_ols = float(np.sqrt(np.mean((obs_ols - preds) ** 2)))
            rmse_lnf = float(np.sqrt(np.mean((obs_lnf - preds) ** 2)))
            print(f"  Held-out {test_s:10s} (g_train={g_train:+.3f}, g_self={gammas[test_s][yk]:+.3f}): "
                  f"vs OLS(r={r_ols:.3f}, RMSE={rmse_ols:.3f}, obs_med={np.median(obs_ols):.3f}, pred_med={np.median(preds):.3f}) | "
                  f"vs LN_free(r={r_lnf:.3f}, RMSE={rmse_lnf:.3f}, obs_med={np.median(obs_lnf):.3f})")
            zs_rows.append({
                "y_key": yk, "system": test_s, "g_train": g_train, "g_self": gammas[test_s][yk],
                "r_ols": r_ols, "rmse_ols": rmse_ols, "obs_ols_med": float(np.median(obs_ols)), "pred_med": float(np.median(preds)),
                "r_lnf": r_lnf, "rmse_lnf": rmse_lnf, "obs_lnf_med": float(np.median(obs_lnf)),
            })
    pd.DataFrame(zs_rows).to_csv(f"{RES}/zero_shot_micro_transfer.csv", index=False)


def analyze_cross_sector_sensitivity_predictability(df_all):
    print("\n===============================================================================")
    print("5. CROSS-SECTOR & CROSS-SYSTEM SENSITIVITY AMPLITUDE PREDICTABILITY")
    print("===============================================================================")
    sys_objs = {
        "UK_MSOA": UrbanSystem.from_npz("UK_MSOA", f"{DATA}/uk_msoa.npz"),
        "FR_Commune": UrbanSystem.from_npz("FR_Commune", f"{DATA}/fr_commune.npz"),
        "US_County": UrbanSystem.from_npz("US_County", f"{DATA}/us_county.npz"),
    }
    rows = []
    for sname, s in sys_objs.items():
        for yk in ["odiac_annual", "graced_Total4", "graced_GroundTransport", "graced_Residential", "graced_Industry", "graced_Power"]:
            y = s.emissions[yk]
            m = (s.pop > 0) & (s.area_km2 > 0) & (y > 0)
            e = y[m] / s.pop[m]
            lr = np.log(s.density[m]); le = np.log(e); w = s.pop[m]
            mr = np.average(lr, weights=w); me = np.average(le, weights=w)
            g_mic = float(np.average((lr - mr) * (le - me), weights=w) / np.average((lr - mr) ** 2, weights=w))
            top1_y = float(np.sort(y[m])[-max(1, len(y[m]) // 100):].sum() / y[m].sum())
            std_le = float(np.std(le))
            es = np.sort(e)
            n = len(es)
            gini_e = float((2.0 * np.dot(np.arange(1, n + 1), es) / (n * es.sum())) - (n + 1.0) / n)

            sub = df_all[(df_all["system"] == sname) & (df_all["y_key"] == yk)]
            rows.append({
                "system": sname, "y_key": yk,
                "abs_gamma_micro": abs(g_mic), "gamma_micro": g_mic,
                "std_ln_e_micro": std_le, "top1_Y_share": top1_y, "gini_e_micro": gini_e,
                "iqr_OLS": float(sub["beta_LN_OLS"].quantile(0.75) - sub["beta_LN_OLS"].quantile(0.25)),
                "range_OLS": float(sub["beta_LN_OLS"].quantile(0.95) - sub["beta_LN_OLS"].quantile(0.05)),
                "iqr_LNf": float(sub["beta_LN_free"].quantile(0.75) - sub["beta_LN_free"].quantile(0.25)),
                "med_jensen_emp": float((sub["beta_LN_OLS"] - sub["beta_LN_free"]).median()),
                "med_delta_LNf": float(sub["delta_LN_free"].median()),
                "frac_OLS_LNf_flip": float((sub["reg_LN_OLS"] != sub["reg_LN_free"]).mean()),
            })
    df_s = pd.DataFrame(rows)
    print(df_s[["system", "y_key", "std_ln_e_micro", "gini_e_micro", "iqr_OLS", "iqr_LNf", "med_jensen_emp", "med_delta_LNf"]].to_string(index=False))
    print("\nCross-system x sector correlations (n=18 system-indicator pairs):")
    print(f"  Spearman(std_ln_e_micro, med_jensen_emp) = {stats.spearmanr(df_s['std_ln_e_micro'], df_s['med_jensen_emp']).statistic:+.3f} "
          f"(p={stats.spearmanr(df_s['std_ln_e_micro'], df_s['med_jensen_emp']).pvalue:.2e})")
    print(f"  Spearman(gini_e_micro,   med_jensen_emp) = {stats.spearmanr(df_s['gini_e_micro'], df_s['med_jensen_emp']).statistic:+.3f} "
          f"(p={stats.spearmanr(df_s['gini_e_micro'], df_s['med_jensen_emp']).pvalue:.2e})")
    print(f"  Spearman(std_ln_e_micro, med_delta_LNf)  = {stats.spearmanr(df_s['std_ln_e_micro'], df_s['med_delta_LNf']).statistic:+.3f} "
          f"(p={stats.spearmanr(df_s['std_ln_e_micro'], df_s['med_delta_LNf']).pvalue:.2e})")
    print(f"  Spearman(std_ln_e_micro, range_OLS)      = {stats.spearmanr(df_s['std_ln_e_micro'], df_s['range_OLS']).statistic:+.3f} "
          f"(p={stats.spearmanr(df_s['std_ln_e_micro'], df_s['range_OLS']).pvalue:.2e})")
    df_s.to_csv(f"{RES}/sensitivity_amplitude_table.csv", index=False)


if __name__ == "__main__":
    dfs = []
    for tag, npz_fn, csv_fn in [
        ("UK_MSOA", "uk_msoa.npz", "cube_uk_msoa_enriched.csv.gz"),
        ("FR_Commune", "fr_commune.npz", "cube_fr_commune_enriched.csv.gz"),
        ("US_County", "us_county.npz", "cube_us_county_enriched.csv.gz"),
    ]:
        s = UrbanSystem.from_npz(tag, f"{DATA}/{npz_fn}")
        df = pd.read_csv(f"{RES}/{csv_fn}")
        dfs.append(add_weighted_geometry(s, df))
    df_all = pd.concat(dfs, ignore_index=True)

    uk_c = UrbanSystem.from_npz("UK_MSOA", f"{DATA}/uk_msoa.npz").coarsen("UK_LTLA")
    fr_c = UrbanSystem.from_npz("FR_Commune", f"{DATA}/fr_commune.npz").coarsen("FR_EPCI")
    df_uk_c = add_weighted_geometry(uk_c, pd.read_csv(f"{RES}/cube_uk_ltla.csv.gz"))
    df_fr_c = add_weighted_geometry(fr_c, pd.read_csv(f"{RES}/cube_fr_epci.csv.gz"))
    df_coarse = pd.concat([df_uk_c, df_fr_c], ignore_index=True)

    analyze_regime_zones(df_all)
    analyze_dragon_king_and_mmin(df_all)
    run_matched_loco_and_cross_granularity(df_all, df_coarse)
    run_zero_shot_micro_transfer(df_all)
    analyze_cross_sector_sensitivity_predictability(df_all)
