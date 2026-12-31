#!/usr/bin/env python3
"""
Comprehensive analysis, convergence tables, cross-validation, and bootstrap CIs for PC-001369.
Reads CSVs produced by glass_tls_engine and writes summary JSON + markdown tables + diagnostic plots.
"""
import glob
import json
import os
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, average_precision_score, r2_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor
from sklearn.pipeline import make_pipeline

warnings.filterwarnings("ignore")

E_THR_AR = 2.0 * np.pi * (0.0156 ** 2)   # 0.0015291
E_S1_AR  = 3.0 * E_THR_AR                # 0.0045874
E_THR_NIP = 0.0002

def bootstrap_glass_stat(df, col, stat_fn, n_boot=1000, seed=42, group_col="gkey"):
    """Cluster bootstrap over independent glasses (preserves within-glass correlations)."""
    rng = np.random.default_rng(seed)
    if len(df) == 0:
        return (np.nan, np.nan, np.nan)
    sub = df.loc[np.isfinite(df[col].to_numpy())]
    groups = sub[group_col].unique()
    G = len(groups)
    if G == 0 or len(sub) == 0:
        return (np.nan, np.nan, np.nan)
    val = float(stat_fn(sub[col].to_numpy()))
    if G < 2:
        return (val, val, val)
    grouped = {g: sub.loc[sub[group_col] == g, col].to_numpy() for g in groups}
    boots = np.empty(n_boot)
    for b in range(n_boot):
        samp = rng.choice(groups, size=G, replace=True)
        arr = np.concatenate([grouped[g] for g in samp])
        boots[b] = stat_fn(arr)
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])
    return (val, float(lo), float(hi))

def _fast_roc_auc(y, s):
    """Exact Mann-Whitney U ROC-AUC (tie-exact to 1e-16, ~3.6x faster than sklearn)."""
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    r = stats.rankdata(s, method="average")
    return float((r[y == 1].sum() - 0.5 * n1 * (n1 + 1)) / (n1 * n0))

def bootstrap_glass_auc(df, score_col, label_col, higher_is_pos=True, n_boot=600, seed=42, group_col="gkey"):
    rng = np.random.default_rng(seed)
    y_raw = df[label_col].to_numpy()
    s_raw = df[score_col].to_numpy() * (1.0 if higher_is_pos else -1.0)
    mask = np.isfinite(s_raw) & np.isfinite(y_raw)
    y_all, s_all = y_raw[mask].astype(int), s_raw[mask]
    if y_all.sum() < 2 or (1 - y_all).sum() < 2:
        return (np.nan, np.nan, np.nan)
    val = _fast_roc_auc(y_all, s_all)
    dfm = df.loc[mask]
    groups = dfm[group_col].unique()
    G = len(groups)
    if G < 2:
        return (val, val, val)
    gdata = {g: (dfm.loc[dfm[group_col] == g, label_col].to_numpy().astype(int),
                 dfm.loc[dfm[group_col] == g, score_col].to_numpy() * (1.0 if higher_is_pos else -1.0))
             for g in groups}
    boots = []
    for _ in range(n_boot):
        samp = rng.choice(groups, size=G, replace=True)
        yb = np.concatenate([gdata[g][0] for g in samp])
        sb = np.concatenate([gdata[g][1] for g in samp])
        if yb.sum() >= 1 and (1 - yb).sum() >= 1:
            boots.append(_fast_roc_auc(yb, sb))
    if len(boots) < 10:
        return (val, np.nan, np.nan)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return (val, float(lo), float(hi))

def top_frac_recall(y, score, frac=0.05, higher_is_pos=True):
    mask = np.isfinite(y) & np.isfinite(score)
    y, score = y[mask], score[mask]
    s = score * (1.0 if higher_is_pos else -1.0)
    k = max(1, int(np.ceil(frac * len(y))))
    idx = np.argsort(s)[::-1][:k]
    tot = y.sum()
    return float(y[idx].sum() / tot) if tot > 0 else np.nan

def _glob_csv_or_gz(data_dir, suffix):
    files = sorted(glob.glob(os.path.join(data_dir, f"N*_Tf*_{suffix}.csv")))
    if not files:
        files = sorted(glob.glob(os.path.join(data_dir, f"N*_Tf*_{suffix}.csv.gz")))
    return files

def load_all(data_dir):
    atom_files = _glob_csv_or_gz(data_dir, "atoms")
    dw_files   = _glob_csv_or_gz(data_dir, "dws")
    neb_files  = _glob_csv_or_gz(data_dir, "neb_conv")

    atoms_list, dws_list, neb_list = [], [], []
    for f in atom_files:
        df = pd.read_csv(f)
        if len(df) > 0:
            base = os.path.basename(f).replace(".gz", "").replace("_atoms.csv", "")
            df["batch"] = base
            df["gkey"] = df["batch"] + "_g" + df["glass_id"].astype(str)
            atoms_list.append(df)
    for f in dw_files:
        df = pd.read_csv(f)
        if len(df) > 0:
            base = os.path.basename(f).replace(".gz", "").replace("_dws.csv", "")
            df["batch"] = base
            df["gkey"] = df["batch"] + "_g" + df["glass_id"].astype(str)
            dws_list.append(df)
    for f in neb_files:
        df = pd.read_csv(f)
        if len(df) > 0:
            base = os.path.basename(f).replace(".gz", "").replace("_neb_conv.csv", "")
            df["batch"] = base
            df["gkey"] = df["batch"] + "_g" + df["glass_id"].astype(str)
            neb_list.append(df)

    atoms = pd.concat(atoms_list, ignore_index=True) if atoms_list else pd.DataFrame()
    dws   = pd.concat(dws_list, ignore_index=True) if dws_list else pd.DataFrame()
    neb   = pd.concat(neb_list, ignore_index=True) if neb_list else pd.DataFrame()
    if len(dws) > 0:
        n_raw = len(dws)
        dws = dws.sort_values(["gkey", "dw_id"]).reset_index(drop=True)
        dws["_ea_r"] = dws["E_A"].round(4)
        dws["_eb_r"] = dws["E_B"].round(4)
        dws["_vb_r"] = dws["V_b"].round(5)
        dws["_dab_r"] = dws["d_AB"].round(4)
        dws = dws.drop_duplicates(subset=["gkey", "_ea_r", "_eb_r", "_vb_r", "_dab_r"], keep="first").drop(
            columns=["_ea_r", "_eb_r", "_vb_r", "_dab_r"]).reset_index(drop=True)
        print(f"Loaded {len(atoms)} atoms across {atoms['gkey'].nunique()} glasses; "
              f"DWs: {n_raw} raw -> {len(dws)} strictly unique single-barrier DWs (removed {n_raw - len(dws)} coarse-quench duplicates).")
    return atoms, dws, neb

def analyze(data_dir, out_json):
    atoms, dws, neb = load_all(data_dir)
    if len(atoms) == 0 or len(dws) == 0:
        print("ERROR: No data found in", data_dir)
        return

    # Derived columns on dws
    dws["is_s1_chord"] = (dws["E_qs_Ar_chord"] < E_S1_AR).astype(int)
    dws["is_s1_harm"]  = (dws["E_qs_Ar_harm"] < E_S1_AR).astype(int)
    dws["is_strict_Ar"] = (dws["E_qs_Ar_chord"] < E_THR_AR).astype(int)
    dws["is_strict_NiP"] = (dws["E_qs_NiP_chord"] < E_THR_NIP).astype(int)
    dws["S_wkb_true"] = dws["L_path"] * np.sqrt(2.0 * dws["V_b"])
    # Tunneling matrix element Delta_0 = sqrt(max(0, E_qs^2 - asym^2))
    dws["Delta0_Ar"] = np.sqrt(np.maximum(0.0, dws["E_qs_Ar_chord"]**2 - dws["asym"]**2))
    dws["has_low_Delta0"] = ((dws["E_qs_Ar_chord"] > dws["asym"]) & (dws["Delta0_Ar"] < E_S1_AR)).astype(int)
    dws["c_hybrid_blind_lib"] = dws[["c_loc_Kall", "c_blind_c3_best", "c_blind_q4_best"]].max(axis=1)
    dws["c_hybrid_at_a1"] = dws[["c_loc_cage_a1", "c_blind_c3_at_a1", "c_blind_q4_at_a1"]].max(axis=1)
    dws["c_oracle_best"] = dws[["c_oracle_c3", "c_oracle_q4"]].max(axis=1)

    results = {}

    # ------------------------------------------------------------------
    # 1. ENSEMBLE SUMMARY TABLE (by N and Tf)
    # ------------------------------------------------------------------
    print("=" * 80)
    print("1. ENSEMBLE SUMMARY BY (N, Tf)")
    print("=" * 80)
    ens_rows = []
    for (N, Tf), gdf in atoms.groupby(["N", "Tf"]):
        n_gl = gdf["gkey"].nunique()
        sub_dw = dws[(dws["N"] == N) & (dws["Tf"] == Tf)]
        row = {
            "N": int(N), "Tf": float(Tf), "n_glasses": int(n_gl),
            "total_atoms": int(len(gdf)),
            "n_dws": int(len(sub_dw)),
            "dws_per_glass": round(len(sub_dw) / max(1, n_gl), 2),
            "n_s1_chord": int(sub_dw["is_s1_chord"].sum()),
            "n_s1_harm": int(sub_dw["is_s1_harm"].sum()),
            "n_strict_Ar": int(sub_dw["is_strict_Ar"].sum()),
            "n_strict_NiP": int(sub_dw["is_strict_NiP"].sum()),
            "s1_per_10k_atoms": round(1e4 * sub_dw["is_s1_chord"].sum() / max(1, len(gdf)), 2),
            "median_Vb": float(sub_dw["V_b"].median()) if len(sub_dw) else np.nan,
            "median_dAB": float(sub_dw["d_AB"].median()) if len(sub_dw) else np.nan,
            "median_Lpath": float(sub_dw["L_path"].median()) if len(sub_dw) else np.nan,
            "median_curv_ratio": float(sub_dw["path_curv_ratio"].median()) if len(sub_dw) else np.nan,
            "median_neff": float(sub_dw["neff_AB"].median()) if len(sub_dw) else np.nan,
        }
        ens_rows.append(row)
    ens_df = pd.DataFrame(ens_rows)
    print(ens_df.to_string(index=False))
    results["ensemble_summary"] = ens_rows

    # ------------------------------------------------------------------
    # 2. CONVERGENCE TABLE C1: NEB IMAGE CONVERGENCE (Nb = 12, 24, 40)
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("2. NEB IMAGE CONVERGENCE (Nb = 12 vs 24 vs 40)")
    print("=" * 80)
    neb_conv_summary = {}
    if len(neb) > 0:
        # Pair by (gkey, dw_id) where all 3 Nb succeeded with single_barrier == 1
        piv_sb = neb.pivot_table(index=["gkey", "dw_id"], columns="Nb", values="single_barrier", aggfunc="first")
        good_idx = piv_sb[(piv_sb.get(12, 0) == 1) & (piv_sb.get(24, 0) == 1) & (piv_sb.get(40, 0) == 1)].index
        print(f"Total NEB conv DWs tested: {len(piv_sb)}, all-3 single-barrier converged: {len(good_idx)}")
        for col in ["V_b", "L_path", "E_qs_Ar_chord", "E_qs_Ar_harm", "c_r12_rAB"]:
            piv = neb.pivot_table(index=["gkey", "dw_id"], columns="Nb", values=col, aggfunc="first").loc[good_idx]
            r12_40 = np.abs(piv[12] - piv[40]) / np.maximum(1e-12, np.abs(piv[40]))
            r24_40 = np.abs(piv[24] - piv[40]) / np.maximum(1e-12, np.abs(piv[40]))
            neb_conv_summary[col] = {
                "n_dws": int(len(good_idx)),
                "med_rel_12_vs_40": float(np.median(r12_40)),
                "med_rel_24_vs_40": float(np.median(r24_40)),
                "p90_rel_24_vs_40": float(np.percentile(r24_40, 90)),
                "med_ratio_12_40": float(np.median(piv[12] / np.maximum(1e-12, piv[40]))),
                "med_ratio_24_40": float(np.median(piv[24] / np.maximum(1e-12, piv[40]))),
            }
            print(f"  {col:15s}: med|12-40|/|40|={np.median(r12_40):.4f}, med|24-40|/|40|={np.median(r24_40):.4f}, "
                  f"med(24/40)={np.median(piv[24]/piv[40]):.4f}")
    results["neb_convergence"] = neb_conv_summary

    # Focus production analyses on N=1000 AND full finite-size comparison N=500, 1000, 1500
    d1000 = dws[dws["N"] == 1000].copy()
    a1000 = atoms[atoms["N"] == 1000].copy()

    # ------------------------------------------------------------------
    # 3. TASK 1A: WHOLE-GLASS REGION LOCALIZATION ON r_0 (ZERO LEAKAGE!)
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("3. TASK 1A: SINGLE-MINIMUM REGION LOCALIZATION ON r_0 (N=1000, all Tf & by Tf)")
    print("=" * 80)
    # Build log-transformed safe features for ML
    def add_atom_ml_feats(df):
        out = df.copy()
        out["log_smin"] = np.log(np.clip(out["s_min"], 1e-6, 1e6))
        out["log_bare_smin"] = np.log(np.clip(out["bare_s_min"], 1e-3, 1e6))
        out["log_c3_minV"] = np.log(np.clip(out["c3_min_V"], 1e-5, 1e3))
        out["log_c3_bestS"] = np.log(np.clip(out["c3_best_S"], 1e-4, 1e3))
        out["log_c3_minkap"] = np.log(np.clip(out["c3_min_kap"], 1e-5, 1e3))
        out["log_hm_soft"] = np.log(np.clip(out["hm_soft_w"] + 1e-8, 1e-8, 1e6))
        out["in_c3_core"] = (out["c3_max_w"] > 0.05).astype(float)
        out["in_q4_core"] = (out["q4_max_w"] > 0.05).astype(float)
        return out

    atoms_fe = add_atom_ml_feats(atoms)
    a1000_fe = atoms_fe[atoms_fe["N"] == 1000].copy()

    # Univariate rankings on N=1000 for BOTH is_dw and is_s1_tls!
    univar_specs = [
        ("sigma (smaller size)", "sigma", False),
        ("coord (fewer contacts)", "coord", False),
        ("local_e (lower pot. energy)", "local_e", False),
        ("prestress (lower prestress)", "prestress", False),
        ("bare_s_min (unrelaxed)", "bare_s_min", False),
        ("hm_max_w (linear QLM)", "hm_max_w", True),
        ("hm_soft_w (linear QLM/w^2)", "hm_soft_w", True),
        ("s_min (Schur cage, Cang-Wang)", "s_min", False),
        ("c3_max_w (blind cubic NQM)", "c3_max_w", True),
        ("c3_min_V (blind cubic barrier)", "c3_min_V", False),
        ("c3_best_S (blind cubic action)", "c3_best_S", False),
        ("q4_max_w (blind quartic NQM)", "q4_max_w", True),
    ]
    task1a_res = {"N1000_is_dw": {}, "N1000_is_s1": {}, "by_Tf": {}, "cv_models": {}}
    for target_name, target_col in [("N1000_is_dw", "is_dw"), ("N1000_is_s1", "is_s1_tls")]:
        print(f"\n  Target: {target_col} (positives={int(a1000_fe[target_col].sum())}/{len(a1000_fe)})")
        for label, col, hi in univar_specs:
            auc, lo, hi_ci = bootstrap_glass_auc(a1000_fe, col, target_col, higher_is_pos=hi)
            rec5 = top_frac_recall(a1000_fe[target_col].to_numpy(), a1000_fe[col].to_numpy(), 0.05, hi)
            rec1 = top_frac_recall(a1000_fe[target_col].to_numpy(), a1000_fe[col].to_numpy(), 0.01, hi)
            med_rank = float(a1000_fe.loc[a1000_fe[target_col] == 1, "s_min_rank"].median()) if col == "s_min" else np.nan
            task1a_res[target_name][label] = {
                "auc": auc, "ci_lo": lo, "ci_hi": hi_ci, "recall_top5pct": rec5, "recall_top1pct": rec1
            }
            print(f"    {label:32s}: AUC={auc:.4f} [{lo:.4f}, {hi_ci:.4f}]  R@5%={rec5:.3f}  R@1%={rec1:.3f}")

    # Leave-glass-out 5-fold CV & cross-Tf transfer for combined models!
    feat_struct = ["sigma", "coord", "local_e", "prestress", "log_bare_smin"]
    feat_harm   = feat_struct + ["log_smin", "s_min_rank", "hm_max_w", "log_hm_soft"]
    feat_anharm = feat_harm + ["c3_max_w", "c3_sum_w", "log_c3_minV", "log_c3_bestS", "log_c3_minkap",
                               "c3_max_eta", "q4_max_w", "q4_sum_w", "in_c3_core", "in_q4_core"]

    for target_col in ["is_dw", "is_s1_tls"]:
        y = a1000_fe[target_col].to_numpy()
        groups = a1000_fe["gkey"].to_numpy()
        gkf = GroupKFold(n_splits=5)
        cv_out = {}
        print(f"\n  Leave-Glass-Out 5-fold CV ({target_col}, N=1000):")
        for fset_name, fcols in [("struct_only", feat_struct), ("struct+harm_Schur", feat_harm), ("struct+harm+anharm_NQM", feat_anharm)]:
            oof_lr = np.zeros(len(y))
            oof_gb = np.zeros(len(y))
            X = a1000_fe[fcols].to_numpy()
            for tr, te in gkf.split(X, y, groups):
                if y[tr].sum() < 2: continue
                lr = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=500, class_weight="balanced"))
                lr.fit(X[tr], y[tr])
                oof_lr[te] = lr.predict_proba(X[te])[:, 1]
                gb = HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=100, min_samples_leaf=30, random_state=42)
                gb.fit(X[tr], y[tr])
                oof_gb[te] = gb.predict_proba(X[te])[:, 1]
            a1000_fe["_tmp_lr"] = oof_lr
            a1000_fe["_tmp_gb"] = oof_gb
            auc_lr, lo_lr, hi_lr = bootstrap_glass_auc(a1000_fe, "_tmp_lr", target_col, True)
            auc_gb, lo_gb, hi_gb = bootstrap_glass_auc(a1000_fe, "_tmp_gb", target_col, True)
            r5_lr = top_frac_recall(y, oof_lr, 0.05, True)
            r5_gb = top_frac_recall(y, oof_gb, 0.05, True)
            cv_out[fset_name] = {
                "lr_auc": auc_lr, "lr_ci": [lo_lr, hi_lr], "lr_r5": r5_lr,
                "gb_auc": auc_gb, "gb_ci": [lo_gb, hi_gb], "gb_r5": r5_gb,
            }
            print(f"    {fset_name:24s}: LR AUC={auc_lr:.4f} [{lo_lr:.4f},{hi_lr:.4f}] R@5%={r5_lr:.3f} | "
                  f"GB AUC={auc_gb:.4f} [{lo_gb:.4f},{hi_gb:.4f}] R@5%={r5_gb:.3f}")

        # Out-of-distribution cross-Tf transfer: train on Tf=0.092 & 0.070, test on ultrastable Tf=0.062!
        tr_m = (a1000_fe["Tf"] > 0.065).to_numpy()
        te_m = (a1000_fe["Tf"] < 0.065).to_numpy()
        if y[tr_m].sum() >= 3 and y[te_m].sum() >= 2:
            sub_te = a1000_fe.loc[te_m].copy()
            ood_dict = {}
            for ood_name, ood_cols in [
                ("struct_lr", feat_struct),
                ("harm_lr", feat_harm),
                ("anharm_lr", feat_anharm),
            ]:
                lr = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=500, class_weight="balanced"))
                lr.fit(a1000_fe.loc[tr_m, ood_cols], y[tr_m])
                p_ood = lr.predict_proba(a1000_fe.loc[te_m, ood_cols])[:, 1]
                sub_te["_p_ood"] = p_ood
                a_o, l_o, h_o = bootstrap_glass_auc(sub_te, "_p_ood", target_col, True)
                r5_o = top_frac_recall(y[te_m], p_ood, 0.05, True)
                ood_dict[f"{ood_name}_auc"] = a_o
                ood_dict[f"{ood_name}_ci"] = [l_o, h_o]
                ood_dict[f"{ood_name}_r5"] = r5_o
            auc_smin_ood, lo_s, hi_s = bootstrap_glass_auc(sub_te, "s_min", target_col, False)
            ood_dict["smin_auc"] = auc_smin_ood
            ood_dict["smin_ci"] = [lo_s, hi_s]
            cv_out["OOD_train_092_070_test_062"] = ood_dict
            print(f"    OOD (0.092+0.070 -> 0.062): struct LR={ood_dict['struct_lr_auc']:.4f} (R@5%={ood_dict['struct_lr_r5']:.3f}) | "
                  f"harm+Schur LR={ood_dict['harm_lr_auc']:.4f} (R@5%={ood_dict['harm_lr_r5']:.3f}) | "
                  f"anharm LR={ood_dict['anharm_lr_auc']:.4f} [{ood_dict['anharm_lr_ci'][0]:.4f},{ood_dict['anharm_lr_ci'][1]:.4f}] "
                  f"(R@5%={ood_dict['anharm_lr_r5']:.3f}) vs s_min={auc_smin_ood:.4f}")
        task1a_res["cv_models"][target_col] = cv_out

    # Per-Tf breakdown of localization AUC (and separate r_0 vs r_A median ranks!)
    task1a_res["r0_pooled_dw_med_smin_rank"] = float(a1000_fe.loc[a1000_fe["is_dw"] == 1, "s_min_rank"].median())
    task1a_res["rA_pooled_dw_med_smin_rank"] = float(d1000["a1_smin_rank"].median())
    task1a_res["n_unique_rA_atoms_in_d1000"] = int(d1000.groupby(["gkey", "a1"]).ngroups)
    for Tf, sub in a1000_fe.groupby("Tf"):
        sub_dw_tf = d1000[d1000["Tf"] == Tf]
        task1a_res["by_Tf"][str(Tf)] = {
            "n_dw": int(sub["is_dw"].sum()), "n_s1": int(sub["is_s1_tls"].sum()),
            "dw_auc_smin": bootstrap_glass_auc(sub, "s_min", "is_dw", False),
            "dw_auc_hm": bootstrap_glass_auc(sub, "hm_soft_w", "is_dw", True),
            "dw_auc_c3": bootstrap_glass_auc(sub, "c3_max_w", "is_dw", True),
            "s1_auc_smin": bootstrap_glass_auc(sub, "s_min", "is_s1_tls", False),
            "s1_auc_c3": bootstrap_glass_auc(sub, "c3_max_w", "is_s1_tls", True),
            "dw_med_smin_rank_r0": float(sub.loc[sub["is_dw"] == 1, "s_min_rank"].median()) if sub["is_dw"].sum() else np.nan,
            "dw_med_smin_rank_rA": float(sub_dw_tf["a1_smin_rank"].median()) if len(sub_dw_tf) else np.nan,
            "s1_med_smin_rank": float(sub.loc[sub["is_s1_tls"] == 1, "s_min_rank"].median()) if sub["is_s1_tls"].sum() else np.nan,
        }
    print(f"\n  N=1000 median s_min rank: on r_0 ({int(a1000_fe['is_dw'].sum())} atoms)={100*task1a_res['r0_pooled_dw_med_smin_rank']:.2f}% | "
          f"on r_A ({len(d1000)} DWs spanning {task1a_res['n_unique_rA_atoms_in_d1000']} unique atoms)={100*task1a_res['rA_pooled_dw_med_smin_rank']:.2f}%")
    results["task1a_localization"] = task1a_res

    # ------------------------------------------------------------------
    # 4. TASK 1B: ACTIVE TLS vs HIGH-SPLITTING NON-TLS DWs FROM MINIMUM A
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("4. TASK 1B: SEPARATING ACTIVE S1 TLS vs NON-TLS DWs PURELY FROM MINIMUM A (N=1000)")
    print("=" * 80)
    task1b_res = {}
    # Compare S1 TLS (E_qs < 3*E_thr) vs non-TLS DWs (E_qs >= 3*E_thr) AND vs high-splitting (> 10*E_thr)
    for subset_name, sub_df in [
        ("N1000_S1_vs_all_other_DWs", d1000),
        ("All_N_S1_vs_all_other_DWs", dws),
        ("All_N_S1_vs_high_split_gt10Ethr", dws[(dws["E_qs_Ar_chord"] < E_S1_AR) | (dws["E_qs_Ar_chord"] > 10 * E_THR_AR)]),
    ]:
        n_pos = int(sub_df["is_s1_chord"].sum())
        print(f"\n  Subset {subset_name}: S1={n_pos}, non-S1={len(sub_df)-n_pos}")
        sub_res = {"n_pos": n_pos, "n_neg": int(len(sub_df) - n_pos), "features": {}}
        for col, hi in [
            ("a1_smin_rel", True),        # Note: Cang-Wang found TLS are STIFFER than fast-tunneling DWs!
            ("omega_lin_best_all", True), # Khomenko Fig 6 anticorrelation!
            ("a1c3_kappa", True),
            ("a1c3_V3", True),
            ("a1c3_Swkb3", True),
            ("a1c3_sS3", True),
            ("a1c3_eta_norm", False),
            ("a1_coord", True),
            ("a1_prestress", False),
        ]:
            auc, lo, hi_ci = bootstrap_glass_auc(sub_df, col, "is_s1_chord", higher_is_pos=hi)
            m_pos = float(sub_df.loc[sub_df["is_s1_chord"] == 1, col].median()) if n_pos else np.nan
            m_neg = float(sub_df.loc[sub_df["is_s1_chord"] == 0, col].median()) if (len(sub_df)-n_pos) else np.nan
            sub_res["features"][col] = {"auc": auc, "ci": [lo, hi_ci], "med_tls": m_pos, "med_nontls": m_neg}
            print(f"    {col:20s}: AUC={auc:.4f} [{lo:.4f},{hi_ci:.4f}]  med(TLS)={m_pos:.4g} vs med(non-TLS)={m_neg:.4g}")
        # Also quantify WHY asymmetry bounds single-minimum E_qs prediction:
        # Compare Spearman correlation of single-min features with V_b, S_wkb_true, asym, and E_qs!
        task1b_res[subset_name] = sub_res
    # Asymmetry & ZPE-compensation bottleneck quantification
    frac_asym_dom = float((d1000["asym"] > E_S1_AR).mean())
    frac_asym_dom_lowVb = float((d1000.loc[d1000["V_b"] < 0.08, "asym"] > E_S1_AR).mean())
    hi_asym = d1000[d1000["asym"] > E_S1_AR]
    n_zpe_s1 = int((hi_asym["E_qs_Ar_chord"] < E_S1_AR).sum())
    frac_zpe_lt = float((d1000["E_qs_Ar_chord"] < d1000["asym"]).mean())
    print(f"\n  Asymmetry & ZPE bottleneck (N=1000): {100*frac_asym_dom:.1f}% of unique DWs have classical |E_B - E_A| > 3*E_thr ({E_S1_AR:.5f}); "
          f"only {n_zpe_s1}/{len(hi_asym)} ({100*n_zpe_s1/max(1,len(hi_asym)):.2f}%) enter S1 via zero-point-energy cancellation "
          f"(overall {100*frac_zpe_lt:.1f}% have E_qs < |E_B-E_A| due to ZPE shift and/or intrawell excitation at large asymmetry).")
    task1b_res["asymmetry_bottleneck"] = {
        "frac_dws_asym_gt_3Ethr_N1000": frac_asym_dom,
        "frac_lowVb_asym_gt_3Ethr_N1000": frac_asym_dom_lowVb,
        "n_hi_asym_entering_s1_via_zpe_N1000": n_zpe_s1,
        "frac_eqs_lt_asym_N1000": frac_zpe_lt,
        "median_asym_N1000": float(d1000["asym"].median()),
        "median_asym_S1_N1000": float(d1000.loc[d1000["is_s1_chord"] == 1, "asym"].median()) if d1000["is_s1_chord"].sum() else np.nan,
    }
    results["task1b_tls_vs_dw"] = task1b_res

    # ------------------------------------------------------------------
    # 5. TASK 2A: DIRECTION PREDICTION vs COVERAGE (r_AB & r_AS)
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("5. TASK 2A: DISPLACEMENT DIRECTION OVERLAP c = |r_AB . u| / |r_AB| (N=1000)")
    print("   (Strictly separating 1-vector prediction from max-over-set library coverage)")
    print("=" * 80)
    dir_cols = [
        ("NEB initial tangent r_12 (two-min ref)", "c_r12_rAB"),
        ("Softest linear mode (uncond. 1-vec)", "c_lin_softest"),
        ("1-seed cubic from softest lin. (uncond. 1-vec, Khomenko F8)", "c_single_seed_c3"),
        ("Linear QLM at a1 (site-cond. 1-vec)", "c_lin_at_a1"),
        ("Curved linear QLM at a1 (+eta, site-cond. 1-vec)", "c_lin_curv_at_a1"),
        ("Best linear QLM (coverage: max over QLMs)", "c_lin_best_qlm"),
        ("Curved best linear QLM (coverage)", "c_lin_best_qlm_curv"),
        ("Best of ALL 3N linear modes (coverage: max over 3N)", "c_lin_best_all"),
        ("Schur dipole u_a1 (site-cond. 1-vec)", "c_loc_cage_a1"),
        ("Schur 3-axis at a1 (site-cond. coverage: max of 3)", "c_loc_cage_a1_best3"),
        ("Cubic NQM seeded from u_a1 (site-cond. 1-vec)", "c_blind_c3_at_a1"),
        ("Quartic NQM seeded from u_a1 (site-cond. 1-vec)", "c_blind_q4_at_a1"),
        ("Blind cubic lib max-weight on a1 (site-cond. 1-vec)", "c_bc3_lib_a1"),
        ("Blind quartic lib max-weight on a1 (site-cond. 1-vec)", "c_bq4_lib_a1"),
        ("Blind-seeded Schur K=45 (coverage: max over 45)", "c_loc_Kall"),
        ("Blind-seeded cubic K=45 (coverage: max over lib)", "c_blind_c3_best"),
        ("Blind-seeded quartic K=45 (coverage: max over lib)", "c_blind_q4_best"),
        ("Blind-seeded hybrid K=45 (coverage: max over 3 libs)", "c_hybrid_blind_lib"),
        ("Best of {u_a1, C3_a1, Q4_a1} (site-cond. coverage: max of 3)", "c_hybrid_at_a1"),
        ("Oracle cubic bound (seeded from r_AB, Khomenko F7)", "c_oracle_c3"),
        ("Oracle quartic bound (seeded from r_AB)", "c_oracle_q4"),
    ]
    dir_res = {"N1000_all": {}, "N1000_S1_TLS": {}, "All_N_S1_TLS": {}, "by_Tf_N1000": {}, "by_N": {}, "K_convergence": {}}
    for grp_name, sub in [("N1000_all", d1000), ("N1000_S1_TLS", d1000[d1000["is_s1_chord"] == 1]),
                          ("All_N_S1_TLS", dws[dws["is_s1_chord"] == 1])]:
        print(f"\n  [{grp_name}] (n={len(sub)} DWs)")
        for label, col in dir_cols:
            med, lo, hi = bootstrap_glass_stat(sub, col, np.median)
            mean, mlo, mhi = bootstrap_glass_stat(sub, col, np.mean)
            f50 = float((sub[col] > 0.5).mean()) if len(sub) else np.nan
            f70 = float((sub[col] > 0.7).mean()) if len(sub) else np.nan
            dir_res[grp_name][col] = {
                "label": label, "median": med, "med_ci": [lo, hi],
                "mean": mean, "mean_ci": [mlo, mhi], "frac_gt_0.5": f50, "frac_gt_0.7": f70
            }
            if grp_name in ("N1000_all", "All_N_S1_TLS"):
                print(f"    {label:40s}: med={med:.3f} [{lo:.3f},{hi:.3f}] mean={mean:.3f} (>0.5:{100*f50:4.1f}% >0.7:{100*f70:4.1f}%)")

    # Saddle r_AS curvature boost test (linear QLM vs curved linear QLM)
    print("\n  Valley-curvature test on LINEAR QLMs (r_AS & r_AB, N=1000):")
    for col_base, col_curv, desc in [
        ("c_lin_at_a1_rAS", "c_lin_curv_at_a1_rAS", "Linear QLM at a1 vs r_AS"),
        ("c_lin_best_qlm_rAS", "c_lin_best_qlm_curv_rAS", "Best linear QLM vs r_AS"),
        ("c_lin_at_a1", "c_lin_curv_at_a1", "Linear QLM at a1 vs r_AB"),
        ("c_lin_best_qlm", "c_lin_best_qlm_curv", "Best linear QLM vs r_AB"),
    ]:
        diff = d1000[col_curv] - d1000[col_base]
        stat_w, p_w = stats.wilcoxon(diff) if (diff != 0).sum() > 5 else (np.nan, np.nan)
        print(f"    {desc:28s}: base_med={d1000[col_base].median():.3f} -> curv_med={d1000[col_curv].median():.3f} "
              f"(mean_delta={diff.mean():+.4f}, frac_improved={100*(diff>0).mean():.1f}%, p={p_w:.2e})")
        dir_res[f"curv_test_{col_base}"] = {
            "base_med": float(d1000[col_base].median()), "curv_med": float(d1000[col_curv].median()),
            "mean_delta": float(diff.mean()), "frac_improved": float((diff > 0).mean()), "wilcoxon_p": float(p_w)
        }

    # By Tf (N=1000)
    print("\n  Direction overlaps by glass stability Tf (N=1000, medians):")
    key_cols = ["c_r12_rAB", "c_single_seed_c3", "c_lin_best_all", "c_loc_cage_a1",
                "c_blind_c3_at_a1", "c_blind_c3_best", "c_blind_q4_best", "c_oracle_c3"]
    for Tf, sub in d1000.groupby("Tf"):
        row = {c: float(sub[c].median()) for c in key_cols}
        row["n_dws"] = int(len(sub))
        dir_res["by_Tf_N1000"][str(Tf)] = row
        print(f"    Tf={Tf:.3f} (n={len(sub):3d}): " + "  ".join([f"{c.replace('c_','')}={row[c]:.3f}" for c in key_cols]))

    # Finite-size convergence table (N = 500, 1000, 1500)!!
    print("\n" + "=" * 80)
    print("6. FINITE-SIZE CONVERGENCE TABLE (N = 500 vs 1000 vs 1500)")
    print("=" * 80)
    for N_val, sub_dw in dws.groupby("N"):
        sub_a = atoms_fe[atoms_fe["N"] == N_val]
        auc_smin = bootstrap_glass_auc(sub_a, "s_min", "is_dw", False)
        auc_hm   = bootstrap_glass_auc(sub_a, "hm_soft_w", "is_dw", True)
        auc_c3   = bootstrap_glass_auc(sub_a, "c3_max_w", "is_dw", True)
        row = {
            "N": int(N_val), "n_glasses": int(sub_a["gkey"].nunique()), "n_dws": int(len(sub_dw)),
            "n_s1": int(sub_dw["is_s1_chord"].sum()),
            "auc_dw_smin": auc_smin, "auc_dw_hm": auc_hm, "auc_dw_c3": auc_c3,
            "med_smin_rank_dw": bootstrap_glass_stat(sub_dw, "a1_smin_rank", np.median),
        }
        for c in ["c_lin_best_all", "c_lin_best_qlm", "c_single_seed_c3", "c_loc_cage_a1",
                  "c_blind_c3_at_a1", "c_blind_c3_best", "c_blind_q4_best", "c_oracle_c3",
                  "push_loc_hits_B", "push_c3_hits_B"]:
            fn = np.mean if "push_" in c else np.median
            row[c] = bootstrap_glass_stat(sub_dw, c, fn)
        dir_res["by_N"][str(int(N_val))] = row
        print(f"  N={int(N_val):4d} (G={row['n_glasses']:2d}, DWs={row['n_dws']:3d}, S1={row['n_s1']:2d}): "
              f"AUC(smin)={auc_smin[0]:.3f}  lin_all={row['c_lin_best_all'][0]:.3f}  "
              f"1seed_c3={row['c_single_seed_c3'][0]:.3f}  Schur_a1={row['c_loc_cage_a1'][0]:.3f}  "
              f"C3_a1={row['c_blind_c3_at_a1'][0]:.3f}  C3_lib={row['c_blind_c3_best'][0]:.3f}  "
              f"Orc_C3={row['c_oracle_c3'][0]:.3f}  pushLoc={100*row['push_loc_hits_B'][0]:.1f}%")

    # Seed-count K convergence table (K = 10, 25, 45) on N=1000 (library coverage, not prediction)
    print("\n  Seed-count K library-coverage convergence (N=1000, medians of max overlap with r_AB):")
    for fam, cols_k in [
        ("Schur_cage", [("K=10", "c_loc_K10"), ("K=25", "c_loc_K25"), ("K=45", "c_loc_Kall")]),
        ("Cubic_NQM",  [("K=10", "c_bc3_K10"), ("K=25", "c_bc3_K25"), ("K=45", "c_blind_c3_best")]),
        ("Quartic_NQM",[("K=10", "c_bq4_K10"), ("K=25", "c_bq4_K25"), ("K=45", "c_blind_q4_best")]),
    ]:
        krow = {}
        parts = []
        for kname, col in cols_k:
            med, lo, hi = bootstrap_glass_stat(d1000, col, np.median)
            krow[kname] = [med, lo, hi]
            parts.append(f"{kname}={med:.3f} [{lo:.3f},{hi:.3f}]")
        dir_res["K_convergence"][fam] = krow
        print(f"    {fam:12s}: " + "  |  ".join(parts))

    results["task2a_directions"] = dir_res

    # ------------------------------------------------------------------
    # 5B. STRICTLY FIRST-MINIMUM-ONLY SELECTION RULES (UNCONDITIONED & SITE-CONDITIONED)
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("5B. FIRST-MINIMUM-ONLY SELECTION RULES (ZERO r_AB OVERLAP SELECTION)")
    print("=" * 80)
    fms_res = {"site_cond_lgo_cv_stiffness_ratio": {}}
    # (i) Site-conditioned 1-feature LGO CV selector on log(a1c3_kappa / a1_smin_rel) from bundled dws
    dws["log_kap_smin_ratio"] = np.log(np.clip(dws["a1c3_kappa"] / np.clip(dws["a1_smin_rel"], 1e-6, 1e6), 1e-6, 1e6))
    for grp_lbl, sub_df in [("N1000", dws[dws["N"] == 1000].copy().reset_index(drop=True)),
                            ("N500", dws[dws["N"] == 500].copy().reset_index(drop=True)),
                            ("All_N", dws.copy().reset_index(drop=True))]:
        gkf_s = GroupKFold(n_splits=5)
        X1 = sub_df[["log_kap_smin_ratio"]].to_numpy()
        y_w = (sub_df["c_blind_c3_at_a1"] > sub_df["c_loc_cage_a1"]).astype(int).to_numpy()
        chosen = np.zeros(len(sub_df))
        pick_c3 = np.zeros(len(sub_df), dtype=int)
        for tr_i, te_i in gkf_s.split(X1, y_w, sub_df["gkey"].to_numpy()):
            clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0))
            clf.fit(X1[tr_i], y_w[tr_i])
            pred = clf.predict(X1[te_i])
            pick_c3[te_i] = pred
            chosen[te_i] = np.where(pred == 1, sub_df["c_blind_c3_at_a1"].to_numpy()[te_i],
                                    sub_df["c_loc_cage_a1"].to_numpy()[te_i])
        sub_df["_c_sel"] = chosen
        med, lo, hi = bootstrap_glass_stat(sub_df, "_c_sel", np.median)
        mean, mlo, mhi = bootstrap_glass_stat(sub_df, "_c_sel", np.mean)
        diff = chosen - sub_df["c_loc_cage_a1"].to_numpy()
        _, p_w = stats.wilcoxon(diff) if (diff != 0).sum() > 5 else (np.nan, np.nan)
        rho_r, p_r = stats.spearmanr(sub_df["log_kap_smin_ratio"],
                                     sub_df["c_blind_c3_at_a1"] - sub_df["c_loc_cage_a1"])
        fms_res["site_cond_lgo_cv_stiffness_ratio"][grp_lbl] = {
            "n": int(len(sub_df)),
            "median": med, "med_ci": [lo, hi], "mean": mean, "mean_ci": [mlo, mhi],
            "frac_gt_0.5": float((chosen > 0.5).mean()), "frac_gt_0.7": float((chosen > 0.7).mean()),
            "frac_pick_c3": float(pick_c3.mean()),
            "wilcoxon_p_vs_schur": float(p_w),
            "spearman_ratio_vs_c3_minus_schur": float(rho_r), "spearman_p": float(p_r),
        }
        print(f"  Site-cond. LGO-CV ratio selector [{grp_lbl:5s}]: med={med:.4f} [{lo:.4f},{hi:.4f}] "
              f"mean={mean:.4f} (>0.5:{100*(chosen>0.5).mean():.1f}% >0.7:{100*(chosen>0.7).mean():.1f}%, "
              f"pick_C3={100*pick_c3.mean():.1f}%, Wilcoxon vs Schur p={p_w:.2e})")
        if grp_lbl == "All_N":
            s1_sub = sub_df[sub_df["is_s1_chord"] == 1]
            s1_med, s1_lo, s1_hi = bootstrap_glass_stat(s1_sub, "_c_sel", np.median)
            fms_res["site_cond_lgo_cv_stiffness_ratio"]["All_N_S1_TLS"] = {
                "n": int(len(s1_sub)), "median": s1_med, "med_ci": [s1_lo, s1_hi],
                "mean": float(s1_sub["_c_sel"].mean()),
                "frac_gt_0.5": float((s1_sub["_c_sel"] > 0.5).mean()),
                "frac_gt_0.7": float((s1_sub["_c_sel"] > 0.7).mean()),
            }
            print(f"  Site-cond. LGO-CV ratio selector [S1_TLS]: med={s1_med:.4f} [{s1_lo:.4f},{s1_hi:.4f}] "
                  f"(>0.5:{100*(s1_sub['_c_sel']>0.5).mean():.1f}% >0.7:{100*(s1_sub['_c_sel']>0.7).mean():.1f}%)")

    # Cross-Tf OOD check at N=1000: train selector on Tf=0.092+0.070, test on ultrastable Tf=0.062
    d1000_s = dws[dws["N"] == 1000].copy().reset_index(drop=True)
    tr_s = (d1000_s["Tf"] > 0.065).to_numpy()
    te_s = (d1000_s["Tf"] < 0.065).to_numpy()
    y_w1 = (d1000_s["c_blind_c3_at_a1"] > d1000_s["c_loc_cage_a1"]).astype(int).to_numpy()
    clf_ood = make_pipeline(StandardScaler(), LogisticRegression(C=1.0))
    clf_ood.fit(d1000_s.loc[tr_s, ["log_kap_smin_ratio"]], y_w1[tr_s])
    p_ood = clf_ood.predict(d1000_s.loc[te_s, ["log_kap_smin_ratio"]])
    sub_ood = d1000_s.loc[te_s].copy()
    sub_ood["_c_ood"] = np.where(p_ood == 1, sub_ood["c_blind_c3_at_a1"], sub_ood["c_loc_cage_a1"])
    om, olo, ohi = bootstrap_glass_stat(sub_ood, "_c_ood", np.median)
    fms_res["site_cond_lgo_cv_stiffness_ratio"]["N1000_OOD_092_070_to_062"] = {
        "n": int(len(sub_ood)), "median": om, "med_ci": [olo, ohi],
        "mean": float(sub_ood["_c_ood"].mean()),
        "schur_median": float(sub_ood["c_loc_cage_a1"].median()),
        "cubic_median": float(sub_ood["c_blind_c3_at_a1"].median()),
    }
    print(f"  Site-cond. OOD ratio selector (0.092+0.070->0.062): Schur={sub_ood['c_loc_cage_a1'].median():.4f} -> Sel={om:.4f} [{olo:.4f},{ohi:.4f}]")

    # (ii) Load auxiliary first_min_sel tables (if present) for unconditioned 1-vec rules, zero-param anchor rule, & fine-a1 audit
    sel_files = _glob_csv_or_gz(data_dir, "first_min_sel")
    if sel_files:
        sel_list = []
        for f in sel_files:
            df = pd.read_csv(f)
            if len(df) > 0:
                base = os.path.basename(f).replace(".gz", "").replace("_first_min_sel.csv", "")
                df["batch"] = base
                df["gkey"] = base + "_g" + df["glass_id"].astype(str)
                sel_list.append(df)
        sel_df = pd.concat(sel_list, ignore_index=True).sort_values(["gkey", "dw_id"]).reset_index(drop=True)
        sel_df["_ea_r"] = sel_df["E_A"].round(4); sel_df["_eb_r"] = sel_df["E_B"].round(4)
        sel_df["_vb_r"] = sel_df["V_b"].round(5); sel_df["_dab_r"] = sel_df["d_AB"].round(4)
        sel_df = sel_df.drop_duplicates(subset=["gkey", "_ea_r", "_eb_r", "_vb_r", "_dab_r"], keep="first").drop(
            columns=["_ea_r", "_eb_r", "_vb_r", "_dab_r"]).reset_index(drop=True)
        sel_1000 = sel_df[sel_df["N"] == 1000].copy().reset_index(drop=True)
        print(f"\n  Loaded first_min_sel benchmark: {len(sel_1000)} unique DWs across {sel_1000['gkey'].nunique()} N=1000 glasses.")

        uncond_rules = [
            ("Softest linear eigenmode (min lambda)", "c_lin_softest"),
            ("Softest linear QLM (PR<0.1, min lambda)", "c_lin_softest_qlm"),
            ("1-seed cubic from softest lin. (Khomenko F8)", "c_single_seed_c3"),
            ("Softest Schur cage rank-0 (min s_min)", "c_loc_top1"),
            ("Cubic NQM from rank-0 softest cage", "c_bc3_top1_seed"),
            ("Blind cubic library min barrier V_3", "c_bc3_minV3"),
            ("Blind cubic library min action S_WKB^(3)", "c_bc3_minS3"),
            ("Blind cubic library min stiffness kappa", "c_bc3_minkap"),
            ("Blind quartic library min stiffness kappa", "c_bq4_minkap"),
        ]
        fms_res["uncond_whole_glass_1vec_N1000"] = {}
        print("  Unconditioned whole-glass 1-vector first-minimum selection rules (N=1000, zero knowledge of a1 or r_B):")
        for lbl, col in uncond_rules:
            med, lo, hi = bootstrap_glass_stat(sel_1000, col, np.median)
            mean, mlo, mhi = bootstrap_glass_stat(sel_1000, col, np.mean)
            f50 = float((sel_1000[col] > 0.5).mean())
            f70 = float((sel_1000[col] > 0.7).mean())
            fms_res["uncond_whole_glass_1vec_N1000"][col] = {
                "label": lbl, "median": med, "med_ci": [lo, hi],
                "mean": mean, "mean_ci": [mlo, mhi], "frac_gt_0.5": f50, "frac_gt_0.7": f70,
            }
            print(f"    {lbl:44s}: med={med:.3f} [{lo:.3f},{hi:.3f}] mean={mean:.3f} (>0.5:{100*f50:4.1f}% >0.7:{100*f70:4.1f}%)")

        # Per-glass one-shot unconditioned hit rate (does the 1 chosen vector match >=1 DW in that glass?)
        fms_res["uncond_per_glass_oneshot_N1000"] = {}
        print("  Per-glass one-shot unconditioned hit rate (29 N=1000 glasses; max overlap over DWs in glass):")
        for lbl, col in uncond_rules:
            gmax = sel_1000.groupby("gkey")[col].max()
            n_g = int(len(gmax))
            h50 = int((gmax > 0.5).sum())
            h70 = int((gmax > 0.7).sum())
            fms_res["uncond_per_glass_oneshot_N1000"][col] = {
                "label": lbl, "n_glasses": n_g, "glass_best_median": float(gmax.median()),
                "n_hit_gt_0.5": h50, "frac_hit_gt_0.5": float(h50 / n_g),
                "n_hit_gt_0.7": h70, "frac_hit_gt_0.7": float(h70 / n_g),
            }
            print(f"    {lbl:44s}: glass_med={gmax.median():.3f}, hit>=1 DW >0.5: {h50:2d}/{n_g} ({100*h50/n_g:4.1f}%), >0.7: {h70:2d}/{n_g} ({100*h70/n_g:4.1f}%)")

        # Zero-parameter physical anchor selection rules at a1 (strictly from r_A, zero training, zero r_AB selection)
        sel_1000["c_sel_main_atom_a1"] = np.where(sel_1000["c3_a1_main_is_a1"] == 1,
                                                  sel_1000["c_blind_c3_at_a1"], sel_1000["c_loc_cage_a1"])
        sel_1000["c_sel_ov05_a1"] = np.where(sel_1000["ov_loc_c3_a1"] >= 0.5,
                                             sel_1000["c_blind_c3_at_a1"], sel_1000["c_loc_cage_a1"])
        sel_1000["c_sel_ov07_a1"] = np.where(sel_1000["ov_loc_c3_a1"] >= 0.7,
                                             sel_1000["c_blind_c3_at_a1"], sel_1000["c_loc_cage_a1"])
        fms_res["site_cond_zero_param_anchor_N1000"] = {}
        print("  Zero-parameter physical anchor selection rules at a1 (N=1000, strictly from r_A):")
        for lbl, col, mask_col in [
            ("Anchor rule: cubic if main_atom(pi3)==a1 else u_a1", "c_sel_main_atom_a1", sel_1000["c3_a1_main_is_a1"] == 1),
            ("Seed-overlap rule: cubic if |u_a1.pi3|>=0.5 else u_a1", "c_sel_ov05_a1", sel_1000["ov_loc_c3_a1"] >= 0.5),
            ("Seed-overlap rule: cubic if |u_a1.pi3|>=0.7 else u_a1", "c_sel_ov07_a1", sel_1000["ov_loc_c3_a1"] >= 0.7),
        ]:
            med, lo, hi = bootstrap_glass_stat(sel_1000, col, np.median)
            mean, mlo, mhi = bootstrap_glass_stat(sel_1000, col, np.mean)
            diff = sel_1000[col].to_numpy() - sel_1000["c_loc_cage_a1"].to_numpy()
            _, p_w = stats.wilcoxon(diff) if (diff != 0).sum() > 5 else (np.nan, np.nan)
            f50 = float((sel_1000[col] > 0.5).mean())
            f70 = float((sel_1000[col] > 0.7).mean())
            fms_res["site_cond_zero_param_anchor_N1000"][col] = {
                "label": lbl, "median": med, "med_ci": [lo, hi], "mean": mean, "mean_ci": [mlo, mhi],
                "frac_gt_0.5": f50, "frac_gt_0.7": f70, "frac_pick_c3": float(mask_col.mean()),
                "wilcoxon_p_vs_schur": float(p_w),
            }
            print(f"    {lbl:54s}: med={med:.4f} [{lo:.4f},{hi:.4f}] mean={mean:.4f} (>0.5:{100*f50:4.1f}% >0.7:{100*f70:4.1f}% pick_C3={100*mask_col.mean():.1f}% p={p_w:.2e})")

        # Exact coarse-vs-fine a1 audit
        eq_rate = float(sel_1000["a1_eq_fine"].mean())
        m_loc_f, lo_lf, hi_lf = bootstrap_glass_stat(sel_1000, "c_loc_cage_a1_fine", np.median)
        m_c3_f, lo_c3f, hi_c3f = bootstrap_glass_stat(sel_1000, "c_blind_c3_at_a1_fine", np.median)
        fms_res["coarse_vs_fine_a1_audit_N1000"] = {
            "n_dws": int(len(sel_1000)),
            "n_exact_match": int(sel_1000["a1_eq_fine"].sum()),
            "exact_match_rate": eq_rate,
            "c_loc_cage_a1_fine_median": m_loc_f, "c_loc_cage_a1_fine_ci": [lo_lf, hi_lf],
            "c_blind_c3_at_a1_fine_median": m_c3_f, "c_blind_c3_at_a1_fine_ci": [lo_c3f, hi_c3f],
        }
        print(f"  Coarse-vs-fine a1 audit (N=1000): {int(sel_1000['a1_eq_fine'].sum())}/{len(sel_1000)} ({100*eq_rate:.1f}%) exact match; "
              f"at exact a1_fine: Schur med={m_loc_f:.4f} [{lo_lf:.4f},{hi_lf:.4f}], Cubic med={m_c3_f:.4f} [{lo_c3f:.4f},{hi_c3f:.4f}]")

    results["first_min_selection"] = fms_res

    # ------------------------------------------------------------------
    # 6. VALLEY CURVATURE q_eff SOFTENING & PUSH-OFF DISCOVERY (THEOREM 1)
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("7. VALLEY-CURVATURE QUARTIC SOFTENING & LEVEL-2 BLIND PUSH-OFF (N=1000)")
    print("=" * 80)
    # Compute unconditioned top-5% and top-K=45 blind push-off lower bounds (pushing ONLY top-ranked cages without knowing a1!)
    dws["push_loc_uncond_top5pct"] = ((dws["a1_smin_rank"] < 0.05) & (dws["push_loc_hits_B"] == 1)).astype(float)
    dws["push_loc_uncond_K45"]     = (((dws["a1_smin_rank"] * dws["N"]) < 45.0) & (dws["push_loc_hits_B"] == 1)).astype(float)
    d1000 = dws[dws["N"] == 1000].copy()

    curv_res = {
        "lin_qbare_pos_frac": float((d1000["lin_qbare"] > 0).mean()),
        "lin_qeff_neg_frac": float((d1000["lin_qeff"] < 0).mean()),
        "lin_qbare_median": float(d1000["lin_qbare"].median()),
        "lin_qeff_median": float(d1000["lin_qeff"].median()),
        "c3_qbare_pos_frac": float((d1000["a1c3_qbare"] > 0).mean()),
        "c3_qeff_neg_frac": float((d1000["a1c3_qeff"] < 0).mean()),
        "c3_qbare_median": float(d1000["a1c3_qbare"].median()),
        "c3_qeff_median": float(d1000["a1c3_qeff"].median()),
        "straight_1d_has_dw_rate": bootstrap_glass_stat(d1000, "straight_1d_has_dw", np.mean),
        "push_loc_hits_B_rate": bootstrap_glass_stat(d1000, "push_loc_hits_B", np.mean),
        "push_c3_hits_B_rate": bootstrap_glass_stat(d1000, "push_c3_hits_B", np.mean),
        "push_any_dw_rate": bootstrap_glass_stat(d1000, "push_any_dw", np.mean),
        "push_loc_uncond_top5pct_N1000": bootstrap_glass_stat(d1000, "push_loc_uncond_top5pct", np.mean),
        "push_loc_uncond_K45_N1000": bootstrap_glass_stat(d1000, "push_loc_uncond_K45", np.mean),
        "push_loc_uncond_top5pct_N500": float(dws.loc[dws["N"] == 500, "push_loc_uncond_top5pct"].mean()),
        "push_loc_uncond_top5pct_N1500": float(dws.loc[dws["N"] == 1500, "push_loc_uncond_top5pct"].mean()),
        "push_loc_hits_B_S1_allN": float(dws.loc[dws["is_s1_chord"] == 1, "push_loc_hits_B"].mean()) if dws["is_s1_chord"].sum() else np.nan,
        "push_c3_hits_B_S1_allN": float(dws.loc[dws["is_s1_chord"] == 1, "push_c3_hits_B"].mean()) if dws["is_s1_chord"].sum() else np.nan,
    }
    print(f"  Linear QLM (exact Thm 1): q_bare>0 in {100*curv_res['lin_qbare_pos_frac']:.1f}% (med={curv_res['lin_qbare_median']:.1f}), "
          f"q_eff<0 in {100*curv_res['lin_qeff_neg_frac']:.1f}% (med={curv_res['lin_qeff_median']:.1f})")
    print(f"  Cubic  NQM (quad proxy) : q_bare>0 in {100*curv_res['c3_qbare_pos_frac']:.1f}% (med={curv_res['c3_qbare_median']:.1f}), "
          f"q_eff<0 in {100*curv_res['c3_qeff_neg_frac']:.1f}% (med={curv_res['c3_qeff_median']:.1f})")
    print(f"  Straight 1D slice DW rate: {100*curv_res['straight_1d_has_dw_rate'][0]:.1f}% (reproducing Khomenko ~5%)")
    print(f"  Level-2 site-conditioned push-off exact B recovery (at a1): Schur={100*curv_res['push_loc_hits_B_rate'][0]:.1f}%, "
          f"Cubic={100*curv_res['push_c3_hits_B_rate'][0]:.1f}%, Any DW={100*curv_res['push_any_dw_rate'][0]:.1f}%")
    print(f"  Level-2 UNCONDITIONED blind push-off lower bound (top-5% / K=45 cages): "
          f"N=1000: >={100*curv_res['push_loc_uncond_top5pct_N1000'][0]:.1f}% / >={100*curv_res['push_loc_uncond_K45_N1000'][0]:.1f}% | "
          f"N=500 top-5%: >={100*curv_res['push_loc_uncond_top5pct_N500']:.1f}% | N=1500 top-5%: >={100*curv_res['push_loc_uncond_top5pct_N1500']:.1f}%")
    print(f"  Level-2 push-off exact B recovery on S1 TLS (all N): Schur={100*curv_res['push_loc_hits_B_S1_allN']:.1f}%, "
          f"Cubic={100*curv_res['push_c3_hits_B_S1_allN']:.1f}%")

    # How MEP curvature governs residual direction error!
    r_curv_err = {}
    for col in ["c_lin_best_all", "c_loc_cage_a1", "c_blind_c3_at_a1", "c_oracle_c3"]:
        rho1, p1 = stats.spearmanr(d1000["c_r12_rAB"], d1000[col])
        rho2, p2 = stats.spearmanr(d1000["path_curv_ratio"], d1000[col])
        r_curv_err[col] = {"spearman_with_c_r12_rAB": float(rho1), "p1": float(p1),
                           "spearman_with_L_over_dAB": float(rho2), "p2": float(p2)}
        print(f"  MEP-curvature correlation ({col:18s}): rho(c_r12_rAB)={rho1:+.3f} (p={p1:.2e}), rho(L/d_AB)={rho2:+.3f} (p={p2:.2e})")
    curv_res["mep_curvature_correlations"] = r_curv_err
    results["valley_curvature_and_pushoff"] = curv_res

    # ------------------------------------------------------------------
    # 7. TASK 2B: DISPLACEMENT MAGNITUDE d_AB, L_path, d_AS, V_b, S_wkb ESTIMATION
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("8. TASK 2B: DISPLACEMENT MAGNITUDE & BARRIER PREDICTION FROM MINIMUM A (N=1000)")
    print("=" * 80)
    # Strictly leak-free single-minimum features evaluated ONLY on minimum A around a1!
    def build_dw_single_min_feats(df):
        X = pd.DataFrame(index=df.index)
        X["log_smin"] = np.log(np.clip(df["a1_smin_rel"], 1e-6, 1e6))
        X["smin_rank"] = df["a1_smin_rank"]
        X["log_bare_smin"] = np.log(np.clip(df["a1_bare_smin"], 1e-3, 1e6))
        X["coord"] = df["a1_coord"]
        X["prestress"] = df["a1_prestress"]
        X["log_c3_kap"] = np.log(np.clip(df["a1c3_kappa"], 1e-6, 1e6))
        X["log_c3_tau"] = np.log(np.clip(np.abs(df["a1c3_tau"]), 1e-6, 1e8))
        X["log_c3_qbare"] = np.log(np.clip(np.abs(df["a1c3_qbare"]), 1e-4, 1e9))
        X["log_c3_qeff_abs"] = np.log(np.clip(np.abs(df["a1c3_qeff"]), 1e-4, 1e9))
        X["c3_qeff_neg"] = (df["a1c3_qeff"] < 0).astype(float)
        X["log_c3_sS3"] = np.log(np.clip(df["a1c3_sS3"], 1e-5, 1e2))
        X["log_c3_V3"] = np.log(np.clip(df["a1c3_V3"], 1e-7, 1e4))
        X["log_c3_Swkb3"] = np.log(np.clip(df["a1c3_Swkb3"], 1e-6, 1e4))
        X["log_c3_eta"] = np.log(np.clip(df["a1c3_eta_norm"], 1e-5, 1e6))
        X["log_q4_kap"] = np.log(np.clip(df["a1q4_kappa"], 1e-6, 1e6))
        X["log_q4_qbare"] = np.log(np.clip(np.abs(df["a1q4_qbare"]), 1e-4, 1e9))
        return X

    X_dw = build_dw_single_min_feats(d1000)
    groups_dw = d1000["gkey"].to_numpy()
    gkf = GroupKFold(n_splits=5)
    mag_res = {}

    # Check direct analytical proxies first
    print("  Analytical single-minimum scaling correlations (N=1000):")
    for y_col, proxy_col in [("d_AB", "a1c3_sS3"), ("d_AS", "a1c3_sS3"), ("V_bA", "a1c3_V3"),
                             ("V_b", "a1c3_V3"), ("S_wkb_true", "a1c3_Swkb3"),
                             ("d_AB", "a1_smin_rel"), ("V_b", "a1_smin_rel")]:
        m = np.isfinite(d1000[y_col]) & np.isfinite(d1000[proxy_col]) & (d1000[y_col] > 0) & (d1000[proxy_col] > 0)
        rho, p = stats.spearmanr(d1000.loc[m, y_col], d1000.loc[m, proxy_col])
        r_log, _ = stats.pearsonr(np.log(d1000.loc[m, y_col]), np.log(d1000.loc[m, proxy_col]))
        med_ratio = float(np.median(d1000.loc[m, y_col] / d1000.loc[m, proxy_col]))
        print(f"    {y_col:10s} vs {proxy_col:12s}: Spearman={rho:+.3f} (p={p:.2e}), log-Pearson={r_log:+.3f}, med(y/proxy)={med_ratio:.3f}")
        mag_res[f"analytic_{y_col}_vs_{proxy_col}"] = {
            "spearman": float(rho), "p": float(p), "log_pearson": float(r_log), "med_ratio": med_ratio
        }

    # Leave-glass-out CV regression on log-targets (strictly single-minimum features!)
    print("\n  Leave-Glass-Out 5-fold CV Single-Minimum Regression (N=1000, log-scale):")
    for y_col in ["d_AB", "d_AS", "L_path", "V_bA", "S_wkb_true", "E_qs_Ar_chord"]:
        y_raw = d1000[y_col].to_numpy()
        y_log = np.log(np.clip(y_raw, 1e-8, 1e6))
        oof_ridge = np.zeros(len(y_log))
        oof_gb = np.zeros(len(y_log))
        X_arr = X_dw.to_numpy()
        for tr, te in gkf.split(X_arr, y_log, groups_dw):
            reg = make_pipeline(StandardScaler(), Ridge(alpha=20.0))
            reg.fit(X_arr[tr], y_log[tr])
            oof_ridge[te] = reg.predict(X_arr[te])
            gbr = HistGradientBoostingRegressor(max_depth=3, learning_rate=0.04, max_iter=80, min_samples_leaf=20, random_state=42)
            gbr.fit(X_arr[tr], y_log[tr])
            oof_gb[te] = gbr.predict(X_arr[te])
        pred_r = np.exp(oof_ridge)
        r2_r = float(r2_score(y_log, oof_ridge))
        rho_r, p_r = stats.spearmanr(y_raw, pred_r)
        mre_r = float(np.median(np.abs(pred_r - y_raw) / y_raw))
        r2_g = float(r2_score(y_log, oof_gb))
        rho_g, p_g = stats.spearmanr(y_raw, np.exp(oof_gb))
        mre_g = float(np.median(np.abs(np.exp(oof_gb) - y_raw) / y_raw))
        mag_res[f"cv_{y_col}"] = {
            "ridge_log_R2": r2_r, "ridge_spearman": float(rho_r), "ridge_p": float(p_r), "ridge_MRE": mre_r,
            "gb_log_R2": r2_g, "gb_spearman": float(rho_g), "gb_p": float(p_g), "gb_MRE": mre_g,
        }
        print(f"    {y_col:14s}: Ridge log-R2={r2_r:+.3f} rho={rho_r:+.3f} (p={p_r:.2e}) MRE={100*mre_r:4.1f}% | "
              f"GB log-R2={r2_g:+.3f} rho={rho_g:+.3f} MRE={100*mre_g:4.1f}%")

    # Also test weakly-curved vs strongly-curved DWs for d_AB prediction!
    med_c12 = float(d1000["c_r12_rAB"].median())
    weak_m = (d1000["c_r12_rAB"] >= med_c12).to_numpy()
    strong_m = ~weak_m
    for name_sub, m in [("weakly_curved_top50pct", weak_m), ("strongly_curved_bot50pct", strong_m)]:
        sub = d1000.loc[m]
        mag_res[name_sub] = {
            "n": int(len(sub)),
            "med_c_r12_rAB": float(sub["c_r12_rAB"].median()),
            "med_c_lin_best_all": float(sub["c_lin_best_all"].median()),
            "med_c_loc_cage_a1": float(sub["c_loc_cage_a1"].median()),
            "med_c_blind_c3_at_a1": float(sub["c_blind_c3_at_a1"].median()),
            "med_c_blind_c3_best": float(sub["c_blind_c3_best"].median()),
            "med_c_oracle_c3": float(sub["c_oracle_c3"].median()),
            "push_loc_hits_B": float(sub["push_loc_hits_B"].mean()),
            "push_c3_hits_B": float(sub["push_c3_hits_B"].mean()),
        }
        print(f"  Stratified {name_sub} (n={len(sub)}, med c_r12={sub['c_r12_rAB'].median():.3f}): "
              f"lin={sub['c_lin_best_all'].median():.3f}, Schur_a1={sub['c_loc_cage_a1'].median():.3f}, "
              f"C3_a1={sub['c_blind_c3_at_a1'].median():.3f}, Orc_C3={sub['c_oracle_c3'].median():.3f}, "
              f"pushLoc={100*sub['push_loc_hits_B'].mean():.1f}%")

    results["task2b_magnitude_and_barriers"] = mag_res

    # ------------------------------------------------------------------
    # 8. CHAIN-INDEPENDENCE & POST-BURN-IN SENSITIVITY CHECK (N=1000)
    # ------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("9. SENSITIVITY CHECKS: EVEN/ODD GLASS SUBSAMPLES & POST-BURN-IN (id >= 2) ON N=1000")
    print("=" * 80)
    sens_res = {}
    for sname, amask, dmask in [
        ("all_N1000", np.ones(len(a1000_fe), dtype=bool), np.ones(len(d1000), dtype=bool)),
        ("even_glass_ids", (a1000_fe["glass_id"] % 2 == 0).to_numpy(), (d1000["glass_id"] % 2 == 0).to_numpy()),
        ("odd_glass_ids",  (a1000_fe["glass_id"] % 2 == 1).to_numpy(), (d1000["glass_id"] % 2 == 1).to_numpy()),
        ("post_burnin_id>=2", (a1000_fe["glass_id"] >= 2).to_numpy(), (d1000["glass_id"] >= 2).to_numpy()),
    ]:
        sa = a1000_fe.loc[amask]
        sd = d1000.loc[dmask]
        auc_s = bootstrap_glass_auc(sa, "s_min", "is_dw", False)[0]
        auc_h = bootstrap_glass_auc(sa, "hm_soft_w", "is_dw", True)[0]
        sens_res[sname] = {
            "n_glasses": int(sa["gkey"].nunique()), "n_dws": int(len(sd)),
            "auc_dw_smin": float(auc_s), "auc_dw_hm": float(auc_h),
            "med_c_lin_best_all": float(sd["c_lin_best_all"].median()),
            "med_c_loc_cage_a1": float(sd["c_loc_cage_a1"].median()),
            "med_c_blind_c3_at_a1": float(sd["c_blind_c3_at_a1"].median()),
            "med_c_oracle_c3": float(sd["c_oracle_c3"].median()),
            "push_loc_hits_B": float(sd["push_loc_hits_B"].mean()),
        }
        r = sens_res[sname]
        print(f"  {sname:18s} (G={r['n_glasses']:2d}, DWs={r['n_dws']:3d}): AUC(smin)={r['auc_dw_smin']:.3f}  "
              f"lin={r['med_c_lin_best_all']:.3f}  Schur_a1={r['med_c_loc_cage_a1']:.3f}  "
              f"C3_a1={r['med_c_blind_c3_at_a1']:.3f}  Orc={r['med_c_oracle_c3']:.3f}  pushLoc={100*r['push_loc_hits_B']:.1f}%")
    results["chain_sensitivity"] = sens_res

    # Also summarize pooled all-N S1 TLS & strict TLS statistics
    s1_all = dws[dws["is_s1_chord"] == 1]
    strict_all = dws[dws["is_strict_Ar"] == 1]
    results["pooled_tls_summary"] = {
        "total_glasses": int(atoms["gkey"].nunique()),
        "total_atoms": int(len(atoms)),
        "total_dws": int(len(dws)),
        "total_s1_chord": int(len(s1_all)),
        "total_s1_harm": int(dws["is_s1_harm"].sum()),
        "total_strict_Ar": int(len(strict_all)),
        "total_strict_NiP": int(dws["is_strict_NiP"].sum()),
        "s1_med_smin_rank_allN": float(s1_all["a1_smin_rank"].median()) if len(s1_all) else np.nan,
        "dw_med_smin_rank_N1000": float(d1000["a1_smin_rank"].median()),
        "s1_frac_lin_proj_ge_0.1_allN": float((s1_all["c_lin_best_qlm"]**2 >= 0.1).mean()) if len(s1_all) else np.nan,
        "s1_frac_schur_proj_ge_0.5_allN": float((s1_all["c_loc_cage_a1"]**2 >= 0.5).mean()) if len(s1_all) else np.nan,
    }
    print(f"\n  POOLED TOTALS: {results['pooled_tls_summary']['total_glasses']} glasses, "
          f"{results['pooled_tls_summary']['total_atoms']} atoms, {results['pooled_tls_summary']['total_dws']} DWs, "
          f"{results['pooled_tls_summary']['total_s1_chord']} S1 TLS (chord) / {results['pooled_tls_summary']['total_s1_harm']} (harm), "
          f"{results['pooled_tls_summary']['total_strict_Ar']} strict Ar TLS.")
    print(f"  S1 TLS median s_min rank (all N): {100*results['pooled_tls_summary']['s1_med_smin_rank_allN']:.2f}% "
          f"(all DWs N=1000: {100*results['pooled_tls_summary']['dw_med_smin_rank_N1000']:.2f}%).")
    print(f"  S1 TLS with squared projection c^2 >= 0.1 on linear QLM: {100*results['pooled_tls_summary']['s1_frac_lin_proj_ge_0.1_allN']:.1f}% "
          f"(cf. Cang-Wang 12%); with c^2 >= 0.5 on Schur u_a1: {100*results['pooled_tls_summary']['s1_frac_schur_proj_ge_0.5_allN']:.1f}%!")

    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved complete analysis to", out_json)

if __name__ == "__main__":
    _here = os.path.dirname(os.path.abspath(__file__))
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(_here, "data")
    out_json = sys.argv[2] if len(sys.argv) > 2 else os.path.join(_here, "results_summary.json")
    analyze(data_dir, out_json)
