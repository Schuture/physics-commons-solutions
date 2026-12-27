"""Fast batch analyzer for Batch 2 sweeps, controls, multi-load pooling,
oracle-Ip ceiling, permutation importance, linear-space s_ML (Hiemer 2022),
and binary early-warning AUROC.
"""
import json
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import analyze_v2 as av
import fit_powerlaw as fp


def eval_fast_hgb(X, y_log, sid, fsets, seed=42, sample_equal=True):
    gkf = GroupKFold(5)
    folds = list(gkf.split(X, y_log, sid))
    uniq, inv, cnts = np.unique(sid, return_inverse=True, return_counts=True)
    sw = (1.0 / cnts[inv]) if sample_equal else np.ones(len(y_log))
    sw *= len(uniq) / np.sum(sw)
    ns = len(uniq)
    leaf = max(120, int(ns * 0.7))
    oofs = {}
    res = {}
    ybar = np.sum(sw * y_log) / np.sum(sw)
    sst = np.sum(sw * (y_log - ybar) ** 2)
    for nm, cols in fsets.items():
        oof = np.zeros(len(y_log))
        for tr, te in folds:
            m = HistGradientBoostingRegressor(
                max_iter=100, max_depth=3, learning_rate=0.05,
                min_samples_leaf=leaf, l2_regularization=40.0,
                max_features=min(1.0, max(0.5, 10.0 / max(len(cols), 1))),
                random_state=seed,
            )
            m.fit(X[tr][:, cols], y_log[tr], sample_weight=sw[tr])
            oof[te] = m.predict(X[te][:, cols])
        oofs[nm] = oof
        res[nm] = dict(
            r2_log=float(1.0 - np.sum(sw * (y_log - oof) ** 2) / sst),
            mae_log=float(np.sum(sw * np.abs(y_log - oof)) / np.sum(sw)),
        )
    # Bootstrap SEs vs BASE_LT and MACRO_V
    rng = np.random.default_rng(seed)
    bidx = rng.integers(0, ns, size=(800, ns))
    def agg(p):
        se = np.zeros(ns); ae = np.zeros(ns); st = np.zeros(ns)
        np.add.at(se, inv, sw * (y_log - p) ** 2)
        np.add.at(ae, inv, sw * np.abs(y_log - p))
        np.add.at(st, inv, sw * (y_log - ybar) ** 2)
        return se, ae, st
    se_b, ae_b, st_a = agg(oofs["BASE_LT"])
    has_c = "COUNT" in oofs
    se_c, ae_c, _ = agg(oofs["COUNT"]) if has_c else (se_b, ae_b, st_a)
    has_v = "MACRO_V" in oofs
    se_v, ae_v, _ = agg(oofs["MACRO_V"]) if has_v else (se_b, ae_b, st_a)
    st_b = st_a[bidx].sum(1)
    r2_bb = 1.0 - se_b[bidx].sum(1) / st_b
    r2_cb = 1.0 - se_c[bidx].sum(1) / st_b
    r2_vb = 1.0 - se_v[bidx].sum(1) / st_b
    for nm in fsets:
        se_m, ae_m, _ = agg(oofs[nm])
        r2_mb = 1.0 - se_m[bidx].sum(1) / st_b
        res[nm]["dR2_B"] = float(res[nm]["r2_log"] - res["BASE_LT"]["r2_log"])
        res[nm]["dR2_B_se"] = float(np.std(r2_mb - r2_bb))
        res[nm]["sMAE_B"] = float(1.0 - res[nm]["mae_log"] / res["BASE_LT"]["mae_log"])
        if has_c:
            res[nm]["dR2_C"] = float(res[nm]["r2_log"] - res["COUNT"]["r2_log"])
            res[nm]["dR2_C_se"] = float(np.std(r2_mb - r2_cb))
            res[nm]["sMAE_C"] = float(1.0 - res[nm]["mae_log"] / res["COUNT"]["mae_log"])
        if has_v:
            res[nm]["dR2_V"] = float(res[nm]["r2_log"] - res["MACRO_V"]["r2_log"])
            res[nm]["dR2_V_se"] = float(np.std(r2_mb - r2_vb))
            res[nm]["sMAE_V"] = float(1.0 - res[nm]["mae_log"] / res["MACRO_V"]["mae_log"])
    return res, oofs


def eval_avalanche_pl(prefix):
    meta, evs, _, _, _, _ = av.load_dataset(prefix, has_bonds=False)
    sa = []
    for row in meta.itertuples(index=False):
        if row.imm_fail == 1 or row.ev_count <= 1:
            continue
        sl = evs[int(row.ev_offset):int(row.ev_offset) + int(row.ev_count) - 1]
        sa.append(sl["s"])
    if not sa:
        return None
    sa = np.concatenate(sa)
    r = fp.analyze_avalanches(sa, xmin_candidates=(1, 2, 3, 4, 5))
    return dict(n_aval=int(len(sa)), smax=int(sa.max()), f_gt1=float((sa > 1).mean()),
                n_ge10=int((sa >= 10).sum()), n_ge30=int((sa >= 30).sum()), best=r)


def eval_hiemer_linear_and_auroc(d, fsets=("BASE_LT", "COUNT", "AVAL_ONLY", "SPACE_ONLY", "HIST_NO_V", "MACRO_V", "FULL")):
    """Linear-space median-error score s_ML (Hiemer 2022) & horizon AUROC (t_f - t <= 0.5*t_med)."""
    X, y_rem, y_log, sid, meta = d["X"], d["y_rem"], d["y_log"], d["sid"], d["meta"]
    ok = meta[(meta["imm_fail"] == 0) & (meta["ev_count"] > 1)]
    t_med = float(np.median(ok["t_fail"].values))
    horizon = 0.5 * t_med
    y_bin = (y_rem <= horizon).astype(np.int64)
    uniq, inv, cnts = np.unique(sid, return_inverse=True, return_counts=True)
    sw = 1.0 / cnts[inv]; sw *= len(uniq) / np.sum(sw)
    folds = list(GroupKFold(5).split(X, y_log, sid))
    ns = len(uniq); leaf = max(120, int(ns * 0.7))

    # Dynamic median baseline t_BA(t) = max(0, median(t_f | t_f > t) - t) computed STRICTLY on training fold!
    oof_dynmed = np.zeros(len(y_rem))
    t_col = X[:, 1]
    for tr, te in folds:
        tr_sids = np.unique(sid[tr])
        tr_tf = np.sort(ok.set_index("sample_id").loc[tr_sids, "t_fail"].values)
        for i in te:
            tv = t_col[i]
            pos = np.searchsorted(tr_tf, tv, side="right")
            if pos < len(tr_tf):
                oof_dynmed[i] = max(0.0, float(np.median(tr_tf[pos:])) - tv)
            else:
                oof_dynmed[i] = 0.0
    # Normalized error e = |pred - y_rem| / t_med (and / t_f as Hiemer Eq. 9)
    tf_arr = d["tf"]
    e_dm_tf = float(np.sum(sw * np.abs(oof_dynmed - y_rem) / tf_arr) / np.sum(sw))
    # Also log-prediction exp(yhat) -> linear remaining life (strictly positive!)
    out = dict(horizon=horizon, e_dynmed_over_tf=e_dm_tf, sets={})
    for nm in fsets:
        if nm not in av.FEATURE_SETS:
            continue
        cols = av.FEATURE_SETS[nm]
        oof_log = np.zeros(len(y_rem))
        oof_prob = np.zeros(len(y_rem))
        for tr, te in folds:
            m = HistGradientBoostingRegressor(max_iter=100, max_depth=3, learning_rate=0.05,
                                              min_samples_leaf=leaf, l2_regularization=40.0, random_state=42)
            m.fit(X[tr][:, cols], y_log[tr], sample_weight=sw[tr])
            oof_log[te] = m.predict(X[te][:, cols])
            if len(np.unique(y_bin[tr])) == 2:
                # Calibrated linear/tree probability? Use simple logistic on scaled features for stability
                clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.5, max_iter=300))
                clf.fit(X[tr][:, cols], y_bin[tr])
                oof_prob[te] = clf.predict_proba(X[te][:, cols])[:, 1]
        pred_rem = np.exp(np.clip(oof_log, -30, 30))
        e_m_tf = float(np.sum(sw * np.abs(pred_rem - y_rem) / tf_arr) / np.sum(sw))
        s_vs_dm = 1.0 - e_m_tf / max(e_dm_tf, 1e-12)
        auc = float(roc_auc_score(y_bin, oof_prob, sample_weight=sw)) if len(np.unique(y_bin)) == 2 else np.nan
        # Also negative predicted log-rem as threshold-free score for imminent failure!
        auc_reg = float(roc_auc_score(y_bin, -oof_log, sample_weight=sw)) if len(np.unique(y_bin)) == 2 else np.nan
        out["sets"][nm] = dict(e_over_tf=e_m_tf, s_ML_vs_dynmed=float(s_vs_dm), auroc_logreg=auc, auroc_from_reg=auc_reg)
    return out


def eval_oracle_ceiling(d):
    """How much of ln(t_f - t) is determined by (I_load, t, G, I_p) vs intrinsic stochasticity?"""
    X, y_log, sid, meta = d["X"], d["y_log"], d["sid"], d["meta"]
    ip_map = meta.set_index("sample_id")["Ip"].to_dict()
    ip_col = np.array([ip_map[s] for s in sid], dtype=np.float64)
    if ip_col.min() <= 0 or np.std(ip_col) < 1e-12:
        return None
    uniq, inv, cnts = np.unique(sid, return_inverse=True, return_counts=True)
    sw = 1.0 / cnts[inv]; sw *= len(uniq) / np.sum(sw)
    X_or = np.column_stack([X[:, :13], ip_col, X[:, 0] / ip_col, X[:, 14]])
    X_ip_t = np.column_stack([X[:, :3], ip_col, X[:, 0] / ip_col])
    ns = len(uniq); leaf = max(120, int(ns * 0.7))
    folds = list(GroupKFold(5).split(X, y_log, sid))
    ybar = np.sum(sw * y_log) / np.sum(sw)
    sst = np.sum(sw * (y_log - ybar) ** 2)
    out = {}
    for nm, xm in [("BASE_LT", X[:, :3]), ("ORACLE_Ip_t", X_ip_t), ("MACRO_V", X[:, :13]), ("ORACLE_Ip_V_d", X_or)]:
        oof = np.zeros(len(y_log))
        for tr, te in folds:
            m = HistGradientBoostingRegressor(max_iter=120, max_depth=4, learning_rate=0.05,
                                              min_samples_leaf=leaf, l2_regularization=20.0, random_state=42)
            m.fit(xm[tr], y_log[tr], sample_weight=sw[tr])
            oof[te] = m.predict(xm[te])
        out[nm] = float(1.0 - np.sum(sw * (y_log - oof) ** 2) / sst)
    return out


def single_feature_scan(d, fidx_list):
    """Out-of-fold R2_log of BASE_LT + single feature f."""
    X, y_log, sid = d["X"], d["y_log"], d["sid"]
    uniq, inv, cnts = np.unique(sid, return_inverse=True, return_counts=True)
    sw = 1.0 / cnts[inv]; sw *= len(uniq) / np.sum(sw)
    ns = len(uniq); leaf = max(120, int(ns * 0.7))
    folds = list(GroupKFold(5).split(X, y_log, sid))
    ybar = np.sum(sw * y_log) / np.sum(sw)
    sst = np.sum(sw * (y_log - ybar) ** 2)
    def score(cols):
        oof = np.zeros(len(y_log))
        for tr, te in folds:
            m = HistGradientBoostingRegressor(max_iter=80, max_depth=3, learning_rate=0.05,
                                              min_samples_leaf=leaf, l2_regularization=40.0, random_state=42)
            m.fit(X[tr][:, cols], y_log[tr], sample_weight=sw[tr])
            oof[te] = m.predict(X[te][:, cols])
        return float(1.0 - np.sum(sw * (y_log - oof) ** 2) / sst)
    base_r2 = score([0, 1, 2])
    rows = []
    for fi in fidx_list:
        r2 = score([0, 1, 2, fi])
        rows.append((r2 - base_r2, av.FEAT_NAMES[fi], r2))
    rows.sort(reverse=True)
    return base_r2, rows


def run_all():
    os.makedirs("results", exist_ok=True)

    # 1. Single-feature scan + oracle ceiling + linear s_ML/AUROC on FSS L=32, 48, 64
    diag_fss = {}
    print("=== 1. ORACLE CEILING, HIEMER s_ML, AUROC, & TOP SINGLE FEATURES (L=32,48,64) ===")
    for L in [32, 48, 64]:
        d = av.build_event_table(f"prod/fss_L{L}_w1_T0.05_f0.85")
        orc = eval_oracle_ceiling(d)
        hm = eval_hiemer_linear_and_auroc(d)
        # Scan all individual non-MACRO_V features
        b_r2, srows = single_feature_scan(d, [3, 6, 8, 11, 13, 14, 15, 16, 18, 25, 27, 28, 29, 30, 32, 33, 34, 35, 36, 37, 38, 39, 40, 42, 43, 44, 45, 46, 49, 50, 51, 52, 53, 55, 56, 57, 58, 60, 61, 62, 63])
        print(f"\n[L={L}] Oracle ceiling: {orc}")
        print(f"  Hiemer s_ML vs dynmed (e_dm/tf={hm['e_dynmed_over_tf']:.3f}): " +
              " ".join(f"{k}:{v['s_ML_vs_dynmed']:+.3f}(AUC={v['auroc_from_reg']:.3f})" for k, v in hm["sets"].items()))
        print(f"  Top single features over BASE_LT ({b_r2:.4f}):")
        for dr, fn, r2 in srows[:14]:
            print(f"    {fn:18s} dR2={dr:+.4f} (R2={r2:.4f})")
        diag_fss[str(L)] = dict(oracle=orc, hiemer_auroc=hm, base_r2=b_r2, top_single=[(fn, dr, r2) for dr, fn, r2 in srows])
    with open("results/diag_fss.json", "w") as f:
        json.dump(diag_fss, f, indent=2)

    # 2. Multi-load pooled dataset (L=32, f in {0.60, 0.70, 0.80, 0.85})
    print("\n=== 2. MULTI-LOAD POOLED DATASET (L=32, weibull k=1.0, T=0.05, f in {0.60,0.70,0.80,0.85}) ===")
    prefs = [("prod/load_f0.60", 0), ("prod/load_f0.70", 10000), ("prod/load_f0.80", 20000), ("prod/fss_L32_w1_T0.05_f0.85", 30000)]
    Xs, ys, sids, metas = [], [], [], []
    for p, off in prefs:
        if not os.path.exists(p + "_meta.csv"):
            continue
        di = av.build_event_table(p)
        Xs.append(di["X"]); ys.append(di["y_log"]); sids.append(di["sid"] + off)
        m = di["meta"].copy(); m["sample_id"] += off; metas.append(m)
    if len(Xs) == 4:
        Xm = np.vstack(Xs); ym = np.concatenate(ys); sidm = np.concatenate(sids)
        # Subsample 350 samples from f=0.85 so loads are balanced!
        fsets_m = {k: av.FEATURE_SETS[k] for k in ["BASE_LT", "COUNT", "TIMING", "AVAL_ONLY", "AVAL", "SPACE_ONLY", "SPACE_NORM", "COUNT+SPACE_NORM", "SPACE_FRAC", "HIST_NO_V", "MACRO_V_STAT", "MACRO_V", "MACRO_VS+TIMING", "MACRO_VS+AVAL", "MACRO_VS+SPACE", "FULL"]}
        res_m, _ = eval_fast_hgb(Xm, ym, sidm, fsets_m)
        print(f"  pooled samples={len(np.unique(sidm))}, rows={len(ym)}, std(y_log)={np.std(ym):.3f}")
        for k, v in res_m.items():
            print(f"  {k:18s} R2={v['r2_log']:.4f} dB={v['dR2_B']:+.4f}±{v['dR2_B_se']:.4f} dV={v['dR2_V']:+.4f}±{v['dR2_V_se']:.4f} sMAE_B={v['sMAE_B']:+.4f}")
        with open("results/multiload_L32.json", "w") as f:
            json.dump(dict(n_samples=int(len(np.unique(sidm))), n_rows=int(len(ym)), results=res_m), f, indent=2)

    # 3. Sweeps & controls summary table
    sweep_list = [
        ("load_f0.60", "prod/load_f0.60", True),
        ("load_f0.70", "prod/load_f0.70", True),
        ("load_f0.80", "prod/load_f0.80", True),
        ("load_f0.85", "prod/fss_L32_w1_T0.05_f0.85", True),
        ("temp_T0.01", "prod/temp_T0.01", True),
        ("temp_T0.02", "prod/temp_T0.02", True),
        ("temp_T0.05", "prod/fss_L32_w1_T0.05_f0.85", True),
        ("temp_T0.10", "prod/temp_T0.10", True),
        ("temp_T0.20", "prod/temp_T0.20", True),
        ("dis_wk0.5", "prod/dis_wk0.5", True),
        ("dis_wk1.0", "prod/fss_L32_w1_T0.05_f0.85", True),
        ("dis_wk2.0", "prod/dis_wk2.0", True),
        ("dis_wk4.0", "prod/dis_wk4.0", True),
        ("dis_wk100.0", "prod/dis_wk100.0", True),
        ("ln1.5_L32", "prod/ln1.5_L32", True),
        ("ln1.5_L48", "prod/ln1.5_L48", True),
        ("ctrl_sampleIp", "prod/ctrl_sampleIp", True),
        ("ctrl_eta0.05", "prod/ctrl_eta0.05", True),
        ("dfbm_eta0", "prod/dfbm_eta0", False),
        ("dfbm_eta0.05", "prod/dfbm_eta0.05", False),
    ]
    print("\n=== 3. SWEEPS & CONTROLS (R2_log, dR2_B, rank persistence j=1,5) ===")
    print(f"{'name':15s} {'ok/n':>9s} {'nth':>5s} {'f>1':>5s} {'smax':>4s} {'tau':>5s} {'BASE':>6s} {'CNT':>6s} {'TIM':>6s} {'AVL':>6s} {'SPC':>6s} {'S-Sh':>6s} {'HIST':>6s} {'MVst':>6s} {'MV':>6s} {'FULL':>6s} {'rp1':>6s} {'rp5':>6s} {'rIp':>6s}")
    sw_out = {}
    for name, pref, hs in sweep_list:
        if not os.path.exists(pref + "_meta.csv"):
            continue
        meta_check = pd.read_csv(pref + "_meta.csv")
        ok_check = meta_check[(meta_check["imm_fail"] == 0) & (meta_check["ev_count"] > 1)]
        if len(ok_check) < 60:
            print(f"{name:15s} {len(ok_check):4d}/{len(meta_check):4d} SKIP (<=1 thermal event; mean nth={meta_check.loc[meta_check.imm_fail==0, 'n_thermal'].mean():.2f})")
            sw_out[name] = dict(n_ok=int(len(ok_check)), n_total=int(len(meta_check)), nth_mean=float(meta_check.loc[meta_check.imm_fail==0, "n_thermal"].mean()), skipped=True)
            continue
        pl = eval_avalanche_pl(pref)
        d = av.build_event_table(pref, has_space=hs)
        meta = d["meta"]; ok = meta[(meta["imm_fail"] == 0) & (meta["ev_count"] > 1)]
        if len(ok) < 60:
            print(f"{name:15s} {len(ok):4d}/{len(meta):4d} SKIP (too few ok)")
            continue
        if hs:
            keys = ["BASE_LT", "COUNT", "TIMING", "AVAL_ONLY", "AVAL", "SPACE_ONLY", "SPACE_NORM", "HIST_NO_V", "MACRO_V_STAT", "MACRO_V", "FULL"]
            fsets_s = {k: av.FEATURE_SETS[k] for k in keys}
        else:
            fsets_s = dict(
                BASE_LT=[0, 1, 2], COUNT=[0, 1, 2, 13, 14, 15],
                TIMING=[0, 1, 2] + list(range(16, 32)),
                AVAL_ONLY=[0, 1, 2] + list(range(32, 44)),
                AVAL=[0, 1, 2, 13, 14, 15] + list(range(32, 44)),
                HIST_NO_V=[0, 1, 2] + list(range(13, 44)),
                MACRO_V_STAT=list(range(0, 10)),
                MACRO_V=list(range(0, 13)),
                FULL=list(range(0, 44)),
            )
        rs, oofs_s = eval_fast_hgb(d["X"], d["y_log"], d["sid"], fsets_s)
        sh_diff = np.nan
        sh_diff_se = np.nan
        if hs:
            ds = av.build_event_table(pref, shuffle_space=True, has_space=True)
            rsh, oofs_sh = eval_fast_hgb(ds["X"], ds["y_log"], ds["sid"], {"BASE_LT": [0, 1, 2], "SPACE_ONLY": av.FEATURE_SETS["SPACE_ONLY"]})
            sh_diff, sh_diff_se = av.paired_r2_diff_se(d["y_log"], d["sid"], oofs_s["SPACE_ONLY"], oofs_sh["SPACE_ONLY"], seed=42, n_boot=800)
        rp = av.rank_persistence(d, js=(1, 5, 10))
        rp1 = rp.get("1", {}).get("spearman_tf", np.nan)
        rp5 = rp.get("5", {}).get("spearman_tf", np.nan)
        ltf = np.log(np.maximum(ok["t_fail"].values, 1e-300))
        rip = float(stats.spearmanr(ok["Ip"].values, ltf)[0]) if (ok["Ip"].min() > 0 and np.std(ok["Ip"]) > 1e-12) else np.nan
        tau = pl["best"]["tau"] if (pl and pl["best"]) else np.nan
        spc = rs["SPACE_ONLY"]["r2_log"] if hs else np.nan
        print(f"{name:15s} {len(ok):4d}/{len(meta):4d} {ok['n_thermal'].mean():5.0f} {pl['f_gt1']:5.3f} {pl['smax']:4d} {tau:5.2f} "
              f"{rs['BASE_LT']['r2_log']:6.3f} {rs['COUNT']['r2_log']:6.3f} {rs['TIMING']['r2_log']:6.3f} "
              f"{rs['AVAL_ONLY']['r2_log']:6.3f} {spc:6.3f} {sh_diff:+6.3f} {rs['HIST_NO_V']['r2_log']:6.3f} "
              f"{rs['MACRO_V_STAT']['r2_log']:6.3f} {rs['MACRO_V']['r2_log']:6.3f} {rs['FULL']['r2_log']:6.3f} "
              f"{rp1:+6.3f} {rp5:+6.3f} {rip:+6.3f}")
        sw_out[name] = dict(
            n_ok=int(len(ok)), n_total=int(len(meta)), nth_mean=float(ok["n_thermal"].mean()),
            nbrok_mean=float(ok["n_total"].mean()), logtf_mean=float(ltf.mean()), logtf_std=float(ltf.std()),
            avalanche=pl, results=rs,
            shuf_diff_space_only=float(sh_diff) if np.isfinite(sh_diff) else None,
            shuf_diff_space_only_se=float(sh_diff_se) if np.isfinite(sh_diff_se) else None,
            rank_persistence=rp, spearman_Ip_tf=float(rip) if np.isfinite(rip) else None,
        )
    with open("results/sweeps_controls.json", "w") as f:
        json.dump(sw_out, f, indent=2)


if __name__ == "__main__":
    run_all()
