"""Archived multi-model robustness check at L=32 (HGB vs RandomForest vs Spline-Ridge)
with paired sample-level bootstrap SEs relative to BASE_LT, COUNT, and MACRO_V.
"""
import json
import os
import sys
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer, StandardScaler
from sklearn.model_selection import GroupKFold

import analyze_v2 as av


def eval_spline_ridge(X, y_log, sid, feature_sets, n_splits=5, seed=42):
    gkf = GroupKFold(n_splits=n_splits)
    folds = list(gkf.split(X, y_log, groups=sid))
    n = len(y_log)
    uniq, inv, cnts = np.unique(sid, return_inverse=True, return_counts=True)
    sw = 1.0 / cnts[inv]
    sw *= len(uniq) / np.sum(sw)
    ybar = np.sum(sw * y_log) / np.sum(sw)
    ss_tot = np.sum(sw * (y_log - ybar) ** 2)

    results, oofs = {}, {}
    for name, cols in feature_sets.items():
        oof = np.zeros(n, dtype=np.float64)
        for tr, te in folds:
            m = make_pipeline(
                StandardScaler(),
                SplineTransformer(n_knots=4, degree=2, include_bias=False),
                Ridge(alpha=500.0),
            )
            m.fit(X[tr][:, cols], y_log[tr], ridge__sample_weight=sw[tr])
            oof[te] = m.predict(X[te][:, cols])
        oofs[name] = oof
        ss_res = np.sum(sw * (y_log - oof) ** 2)
        results[name] = dict(
            r2_log=float(1.0 - ss_res / ss_tot),
            mae_log=float(np.sum(sw * np.abs(y_log - oof)) / np.sum(sw)),
        )

    rng = np.random.default_rng(seed)
    ns = len(uniq)
    bidx = rng.integers(0, ns, size=(1000, ns))

    def agg(pred):
        se = np.zeros(ns); st = np.zeros(ns)
        np.add.at(se, inv, sw * (y_log - pred) ** 2)
        np.add.at(st, inv, sw * (y_log - ybar) ** 2)
        return se, st

    se_b, st_a = agg(oofs["BASE_LT"])
    se_c, _ = agg(oofs["COUNT"])
    se_v, _ = agg(oofs["MACRO_V"])
    st_b = st_a[bidx].sum(axis=1)
    r2_bb = 1.0 - se_b[bidx].sum(axis=1) / st_b
    r2_cb = 1.0 - se_c[bidx].sum(axis=1) / st_b
    r2_vb = 1.0 - se_v[bidx].sum(axis=1) / st_b
    for nm in feature_sets:
        se_m, _ = agg(oofs[nm])
        r2_mb = 1.0 - se_m[bidx].sum(axis=1) / st_b
        results[nm]["dR2_B"] = float(results[nm]["r2_log"] - results["BASE_LT"]["r2_log"])
        results[nm]["dR2_B_se"] = float(np.std(r2_mb - r2_bb))
        results[nm]["dR2_C"] = float(results[nm]["r2_log"] - results["COUNT"]["r2_log"])
        results[nm]["dR2_C_se"] = float(np.std(r2_mb - r2_cb))
        results[nm]["dR2_V"] = float(results[nm]["r2_log"] - results["MACRO_V"]["r2_log"])
        results[nm]["dR2_V_se"] = float(np.std(r2_mb - r2_vb))
    return results


def run_model_crosscheck(prefix="prod/fss_L32_w1_T0.05_f0.85", out_path="results/model_crosscheck_L32.json"):
    d = av.build_event_table(prefix, has_space=True)
    keys = [
        "BASE_LT", "COUNT", "TIMING", "AVAL_ONLY", "AVAL",
        "SPACE_ONLY", "COUNT+SPACE_NORM", "HIST_NO_V",
        "MACRO_V_STAT", "MACRO_V", "FULL",
    ]
    fsets = {k: av.FEATURE_SETS[k] for k in keys}
    res_hgb, _ = av.eval_cv(d["X"], d["y_log"], d["sid"], fsets, model_type="hgb")
    res_rf, _ = av.eval_cv(d["X"], d["y_log"], d["sid"], fsets, model_type="rf")
    res_sr = eval_spline_ridge(d["X"], d["y_log"], d["sid"], fsets)

    out = dict(
        prefix=prefix,
        n_ok=int(len(np.unique(d["sid"]))),
        n_rows=int(len(d["y_log"])),
        hgb=res_hgb,
        rf=res_rf,
        spline_ridge=res_sr,
    )
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    for mname, res in [("HGB", res_hgb), ("RF", res_rf), ("SplineRidge", res_sr)]:
        print(f"=== L=32 {mname} ===")
        for k in keys:
            r = res[k]
            print(f"  {k:18s}: R2={r['r2_log']:.4f} dB={r['dR2_B']:+.4f}+-{r['dR2_B_se']:.4f} dC={r['dR2_C']:+.4f}+-{r['dR2_C_se']:.4f}")
    return out


if __name__ == "__main__":
    pref = sys.argv[1] if len(sys.argv) > 1 else "prod/fss_L32_w1_T0.05_f0.85"
    opath = sys.argv[2] if len(sys.argv) > 2 else "results/model_crosscheck_L32.json"
    run_model_crosscheck(pref, opath)
