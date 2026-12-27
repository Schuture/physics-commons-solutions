"""Independent L=64 validation (seed=20000, n=250) and combined n=500 (n_ok=492) check."""
import json
import os
import sys
import numpy as np
import analyze_v2 as av
import fit_powerlaw as fp


def run_l64_ext(prod_dir="prod", out_path="results/fss_L64_n500_check.json"):
    p1 = os.path.join(prod_dir, "fss_L64_w1_T0.05_f0.85")
    p2 = os.path.join(prod_dir, "fss_L64_w1_T0.05_f0.85_ext")
    d1 = av.build_event_table(p1, has_space=True)
    d2 = av.build_event_table(p2, has_space=True)
    d1s = av.build_event_table(p1, shuffle_space=True, has_space=True)
    d2s = av.build_event_table(p2, shuffle_space=True, has_space=True)

    fsets = {k: av.FEATURE_SETS[k] for k in [
        "BASE_LT", "COUNT", "TIMING", "AVAL_ONLY", "AVAL",
        "SPACE_ONLY", "SPACE_NORM", "COUNT+SPACE_NORM", "SPACE_FRAC",
        "HIST_NO_V", "MACRO_V_STAT", "MACRO_V", "FULL",
    ]}
    sh_keys = ["BASE_LT", "COUNT", "SPACE_ONLY", "COUNT+SPACE_NORM", "HIST_NO_V"]

    r2, _ = av.eval_cv(d2["X"], d2["y_log"], d2["sid"], fsets, model_type="hgb")

    Xc = np.vstack([d1["X"], d2["X"]])
    yc = np.concatenate([d1["y_log"], d2["y_log"]])
    sidc = np.concatenate([d1["sid"], d2["sid"] + 10000])
    Xcs = np.vstack([d1s["X"], d2s["X"]])

    rc, oc = av.eval_cv(Xc, yc, sidc, fsets, model_type="hgb")
    rcs, ocs = av.eval_cv(Xcs, yc, sidc, {k: fsets[k] for k in sh_keys}, model_type="hgb")
    sh_paired = {}
    for k in ["SPACE_ONLY", "COUNT+SPACE_NORM", "HIST_NO_V"]:
        dd, se = av.paired_r2_diff_se(yc, sidc, oc[k], ocs[k], seed=42, n_boot=1000)
        sh_paired[k] = dict(unshuf=rc[k]["r2_log"], shuf=rcs[k]["r2_log"], diff=dd, se=se)

    s_all = []
    for pref in [p1, p2]:
        meta, evs, _, _, _, _ = av.load_dataset(pref, has_bonds=False)
        for row in meta.itertuples(index=False):
            if row.imm_fail == 1 or row.ev_count <= 1:
                continue
            s_all.append(evs[int(row.ev_offset):int(row.ev_offset) + int(row.ev_count) - 1]["s"])
    sa = np.concatenate(s_all)
    pl500 = fp.analyze_avalanches(sa, xmin_candidates=(1, 2, 3, 4, 5))

    out = dict(
        n_total=500, n_ok=int(len(np.unique(sidc))), n_rows=int(len(yc)),
        batch2_n_ok=int(len(np.unique(d2["sid"]))),
        batch2=r2, combined=rc, shuffle_paired=sh_paired,
        avalanche=dict(
            n_aval=int(len(sa)), smax=int(sa.max()),
            f_gt1=float((sa > 1).mean()), n_ge30=int((sa >= 30).sum()), best=pl500,
        ),
    )
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    pdir = sys.argv[1] if len(sys.argv) > 1 else "prod"
    opath = sys.argv[2] if len(sys.argv) > 2 else "results/fss_L64_n500_check.json"
    run_l64_ext(pdir, opath)
