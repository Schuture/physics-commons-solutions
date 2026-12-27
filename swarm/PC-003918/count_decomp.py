"""Decompose HIST_NO_V - COUNT into broken-bond count, total ratio n_broken/n_ev,
mean creep avalanche size s_mean, avalanche tail features, and spatial features.
"""
import json
import os
import sys
import numpy as np
import analyze_v2 as av


def run_count_decomp(prod_dir="prod", out_path="results/count_decomp_fss.json"):
    out = {}
    for L in [16, 24, 32, 48, 64]:
        pref = os.path.join(prod_dir, f"fss_L{L}_w1_T0.05_f0.85")
        d = av.build_event_table(pref, has_space=True)
        X, y, sid = d["X"], d["y_log"], d["sid"]
        ratio = (X[:, 14] / np.maximum(X[:, 13], 1.0)).reshape(-1, 1)
        X2 = np.hstack([X, ratio])
        fsets = {
            "BASE_LT": [0, 1, 2],
            "NBROKEN_ONLY": [0, 1, 2, 14],
            "COUNT": [0, 1, 2, 13, 14, 15],
            "COUNT+RATIO": [0, 1, 2, 13, 14, 15, 64],
            "COUNT+S_MEAN": [0, 1, 2, 13, 14, 15, 34],
            "COUNT+S_TAIL": [0, 1, 2, 13, 14, 15, 32, 33, 35, 36, 37, 38, 39, 40, 41, 42, 43],
            "AVAL": av.FEATURE_SETS["AVAL"],
            "SPACE_ONLY": av.FEATURE_SETS["SPACE_ONLY"],
            "COUNT+SPACE": [0, 1, 2, 13, 14, 15] + list(range(44, 64)),
            "HIST_NO_V": av.FEATURE_SETS["HIST_NO_V"],
            "MACRO_V_STAT": av.FEATURE_SETS["MACRO_V_STAT"],
        }
        res, oofs = av.eval_cv(X2, y, sid, fsets, model_type="hgb")
        d_hr, se_hr = av.paired_r2_diff_se(y, sid, oofs["HIST_NO_V"], oofs["COUNT+RATIO"])
        d_ar, se_ar = av.paired_r2_diff_se(y, sid, oofs["AVAL"], oofs["COUNT+RATIO"])
        d_rc, se_rc = av.paired_r2_diff_se(y, sid, oofs["COUNT+RATIO"], oofs["COUNT"])
        d_sm, se_sm = av.paired_r2_diff_se(y, sid, oofs["COUNT+S_MEAN"], oofs["COUNT"])
        d_cs, se_cs = av.paired_r2_diff_se(y, sid, oofs["COUNT+SPACE"], oofs["COUNT"])
        out[str(L)] = dict(
            res=res,
            ratio_minus_count=[d_rc, se_rc],
            smean_minus_count=[d_sm, se_sm],
            aval_minus_ratio=[d_ar, se_ar],
            hist_minus_ratio=[d_hr, se_hr],
            count_space_minus_count=[d_cs, se_cs],
        )
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    pdir = sys.argv[1] if len(sys.argv) > 1 else "prod"
    opath = sys.argv[2] if len(sys.argv) > 2 else "results/count_decomp_fss.json"
    run_count_decomp(pdir, opath)
