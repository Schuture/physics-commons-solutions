#!/usr/bin/env python3
"""
reproduce_analysis.py - Self-contained reproduction of all metrics, tables,
ablations, mechanism medians, ML comparison (incl. zero-shot Tf=0.070 -> Tf=0.092),
paired glass-level bootstrap CIs, exact polar-polytope checks, and convergence
summaries for PC-011530.

Reads ONLY files in data/ relative to this script (zero external dependencies).
Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 reproduce_analysis.py
"""
import os, json, warnings
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
LAMBDA = 0.0156
E_THR = 2.0 * np.pi * LAMBDA ** 2  # 0.00152908...

COOP_FEATS = [
    "log_s1_rel", "log_pair_smin", "log_pair_shear_smin", "pair_coop_ratio",
    "pair_pr_best", "log_nbr_s1_min", "relax_ratio",
    "log_k2_u", "log_B3_u", "log_B3_p", "z_all", "nu_exact",
]


def compute_rank_frac(sc_pos, sc_all):
    n = len(sc_all)
    gt = np.sum(sc_all > sc_pos)
    eq = np.sum(sc_all == sc_pos)
    return float((gt + 0.5 * (eq - 1)) / max(n - 1, 1))


def glass_bootstrap_ci(gids, va, vb=None, stat="mean", n_boot=10000, seed=42):
    rng = np.random.default_rng(seed)
    gids = np.asarray(gids)
    diff = np.asarray(va, dtype=np.float64) if vb is None else (
        np.asarray(va, dtype=np.float64) - np.asarray(vb, dtype=np.float64)
    )
    ug = np.unique(gids)
    ng = len(ug)
    if stat == "mean":
        g_sum = np.array([np.sum(diff[gids == g]) for g in ug], dtype=np.float64)
        g_cnt = np.array([np.sum(gids == g) for g in ug], dtype=np.float64)
        pt = float(np.sum(g_sum) / np.sum(g_cnt))
        # Exact paired glass-cluster bootstrap via multinomial counts
        counts = rng.multinomial(ng, np.full(ng, 1.0 / ng), size=n_boot).astype(np.float64)
        boots = (counts @ g_sum) / (counts @ g_cnt)
    else:
        idx_by_g = [np.where(gids == g)[0] for g in ug]
        pt = float(np.median(diff))
        boots = np.empty(n_boot)
        for b in range(n_boot):
            pick = rng.integers(0, ng, size=ng)
            boots[b] = np.median(diff[np.concatenate([idx_by_g[p] for p in pick])])
    lo, hi = np.quantile(boots, [0.025, 0.975])
    if vb is not None:
        p = 2.0 * min(np.mean(boots <= 0.0), np.mean(boots >= 0.0))
        return pt, float(lo), float(hi), float(p)
    return pt, float(lo), float(hi)


def z_is(arr, act):
    a = arr[act]
    return (arr - float(np.mean(a))) / max(float(np.std(a)), 1e-12)


def safe_log(x, eps=1e-12):
    return np.log(np.maximum(np.asarray(x, dtype=np.float64), eps))


def build_coop_matrix(d):
    act = d["active"].astype(bool)
    s1_med = float(np.median(d["s1"][act]))
    c1_med = float(np.median(d["c1"][act]))
    cols = {
        "log_s1_rel": safe_log(d["s1"] / s1_med),
        "log_pair_smin": safe_log(d["pair_smin_min"] / s1_med),
        "log_pair_shear_smin": safe_log(d["pair_shear_smin"] / s1_med),
        "pair_coop_ratio": d["pair_coop_ratio"],
        "pair_pr_best": d["pair_pr_best"],
        "log_nbr_s1_min": safe_log(d["nbr_s1_min"] / s1_med),
        "relax_ratio": safe_log(d["c1"] / c1_med) - safe_log(d["s1"] / s1_med),
        "log_k2_u": safe_log(np.abs(d["k2_u"]) / s1_med),
        "log_B3_u": safe_log(np.abs(d["B3_u"])),
        "log_B3_p": safe_log(np.abs(d["B3_p"])),
        "z_all": d["z_all"],
        "nu_exact": d["nu_exact"],
    }
    return np.column_stack([cols[k] for k in COOP_FEATS])


def build_train_matrix(dw_tr, bundle, neg_per_is=80, seed=42):
    rng = np.random.default_rng(seed)
    Xs, ys, ws = [], [], []
    by_is = {}
    for _, row in dw_tr.iterrows():
        nm = row["is_a_file"]
        if nm not in bundle:
            continue
        by_is.setdefault(nm, []).append(row)
    for nm in sorted(by_is.keys()):
        d = bundle[nm]
        act = d["active"].astype(bool)
        M = build_coop_matrix(d)
        pos_ids = set()
        for row in by_is[nm]:
            m0 = int(row["m0"])
            if act[m0] and float(row["Eq_chord"]) < 3.0 * E_THR:
                Xs.append(M[m0]); ys.append(1); ws.append(1.0); pos_ids.add(m0)
        if not pos_ids:
            continue
        hi_ids = [int(row["m0"]) for row in by_is[nm] if act[int(row["m0"])] and float(row["Eq_chord"]) >= 0.01]
        for h in hi_ids:
            Xs.append(M[h]); ys.append(0); ws.append(1.0)
        cand = np.where(act)[0]
        cand = np.array([c for c in cand if c not in pos_ids and c not in hi_ids])
        if len(cand) > neg_per_is:
            cand = rng.choice(cand, size=neg_per_is, replace=False)
        for c in cand:
            Xs.append(M[c]); ys.append(0); ws.append(0.25)
    return np.array(Xs), np.array(ys), np.array(ws)


def scores_from_npz(d):
    """All strictly single-IS scores (higher = higher TLS likelihood). Zero training parameters."""
    act = d["active"].astype(bool)
    s1_med = float(np.median(d["s1"][act]))
    c1_med = float(np.median(d["c1"][act]))
    s1_rel = np.where(act, d["s1"] / s1_med, 1.0)
    c1_rel = np.where(act, d["c1"] / c1_med, 1.0)
    ls1 = -np.log(np.maximum(s1_rel, 1e-8))
    lc1 = -np.log(np.maximum(c1_rel, 1e-8))
    amp = np.log(np.maximum(d["c1"] / np.maximum(d["s1"], 1e-30), 1e-8))
    aniso = -np.log(np.maximum(d["s1"] / np.maximum(d["s3"], 1e-30), 1e-8))  # log(s3/s1)
    nu = d["nu_exact"]
    theta = np.arccos(np.clip(nu, -1.0, 1.0))
    dw = np.log(np.maximum(d["dw_all"] / max(float(np.median(d["dw_all"][act])), 1e-30), 1e-8))
    out = {
        "QLM_sum_cw": d["qlm_sum_cw"],
        "QLM_max_cw": d["qlm_max_cw"],
        "QLM_sum_krz": d["qlm_sum_krz"],
        "QLM_max_krz": d["qlm_max_krz"],
        "QLM_invw2_low": d["qlm_invw2_low"],
        "QLM_soft_005": d["qlm_soft_005"],
        "QLM_soft_02": d["qlm_soft_02"],
        "QLM_sum_all_loc": d["qlm_sum_all_loc"],
        "sigma_small": -d["sig"],
        "coord_neg_z": -d["z_all"],
        "clamped_c1": lc1,
        "DW_factor": dw,
        "void_EXACT": -nu,
        "s_min_CW26": ls1,
        "relax_amp": amp,
        "s_aniso": aniso,
        "chi_SZ": z_is(ls1, act) + z_is(-d["z_all"], act),
        "chi_CV": z_is(lc1, act) + z_is(-nu, act),
        "chi_SV_EXACT": z_is(ls1, act) + z_is(-nu, act),
        "chi_SV_theta": z_is(ls1, act) + z_is(theta, act),
        "chi_SVA_EXACT": z_is(ls1, act) + z_is(-nu, act) + z_is(amp, act),
        "chi_anV_EXACT": z_is(aniso, act) + z_is(-nu, act),
    }
    if "void_cos_min" in d:
        out["void_fib120"] = -d["void_cos_min"]
        out["chi_SV_fib120"] = z_is(ls1, act) + z_is(-d["void_cos_min"], act)
    return out


def hypergeom_any_hit(n, m_hit, k):
    if k > n - m_hit:
        return 1.0
    return 1.0 - float(np.exp(np.sum(np.log(n - m_hit - np.arange(k)) - np.log(n - np.arange(k)))))


def evaluate_dataset(dw, bundle, use_is0=False, prefix="is", cutoff_col="Eq_chord",
                     cutoff=3*E_THR, hi_cutoff=0.01, use_m01=False, R_reg=0.6,
                     extra_scores=None):
    sc_cache = {}
    keys = None
    for nm in sorted(bundle.keys()):
        d = bundle[nm]
        sc_cache[nm] = scores_from_npz(d)
        if keys is None:
            keys = list(sc_cache[nm].keys())
        if extra_scores is not None:
            for ek, ed in extra_scores.items():
                if nm in ed:
                    sc_cache[nm][ek] = ed[nm]
                    if ek not in keys:
                        keys.append(ek)
    out = {}
    for k in keys:
        pos_rk, hi_rk, pos_sc, hi_sc, pos_g, hi_g = [], [], [], [], [], []
        reg1, reg5, r1_rand, r5_rand = [], [], [], []
        for _, row in dw.iterrows():
            nm = f"{prefix}_g{int(row['gid']):04d}_i0000.bin" if use_is0 else row["is_a_file"]
            if nm not in bundle or k not in sc_cache[nm]:
                continue
            d = bundle[nm]
            act = d["active"].astype(bool)
            m0 = int(row["m0"]); m1 = int(row["m1"])
            if not act[m0]:
                continue
            sc = sc_cache[nm][k]
            sca = sc[act]
            if use_m01 and act[m1]:
                rk = min(compute_rank_frac(sc[m0], sca), compute_rank_frac(sc[m1], sca))
                scp = max(float(sc[m0]), float(sc[m1]))
            else:
                rk = compute_rank_frac(sc[m0], sca)
                scp = float(sc[m0])
            val = float(row[cutoff_col])
            is_pos = (val < cutoff)
            if cutoff_col == "D0_chord":
                is_pos = is_pos and (abs(float(row["dE"])) < cutoff) and (float(row["Eq_chord"]) > abs(float(row["dE"])))
            if is_pos:
                pos_rk.append(rk); pos_sc.append(scp); pos_g.append(int(row["gid"]))
                r_all = d["r"][act]; r_pos = d["r"][m0]; L = float(d["L"])
                dv = r_all - r_pos[None, :]; dv -= L * np.rint(dv / L)
                d2 = np.sum(dv * dv, axis=1)
                order = np.argsort(-sca, kind="mergesort")
                n = len(sca); m_hit = int(np.sum(d2 <= R_reg * R_reg))
                for fr, arr, ra in ((0.01, reg1, r1_rand), (0.05, reg5, r5_rand)):
                    kk = max(1, int(round(fr * n)))
                    arr.append(1.0 if np.any(d2[order[:kk]] <= R_reg * R_reg) else 0.0)
                    ra.append(hypergeom_any_hit(n, m_hit, kk))
            elif val >= hi_cutoff:
                hi_rk.append(rk); hi_sc.append(scp); hi_g.append(int(row["gid"]))
        pos_rk = np.array(pos_rk); hi_rk = np.array(hi_rk)
        auc_th = roc_auc_score([1]*len(pos_sc)+[0]*len(hi_sc), pos_sc+hi_sc) if (len(pos_sc) and len(hi_sc)) else float("nan")
        auc_th_rk = roc_auc_score([1]*len(pos_rk)+[0]*len(hi_rk), list(-pos_rk)+list(-hi_rk)) if (len(pos_rk) and len(hi_rk)) else float("nan")
        out[k] = {
            "n_tls": int(len(pos_rk)), "n_hi": int(len(hi_rk)),
            "med_rk_pct": round(100.0 * float(np.median(pos_rk)), 3) if len(pos_rk) else None,
            "mean_rk_pct": round(100.0 * float(np.mean(pos_rk)), 3) if len(pos_rk) else None,
            "R@1%": round(float(np.mean(pos_rk < 0.01)), 4) if len(pos_rk) else None,
            "R@5%": round(float(np.mean(pos_rk < 0.05)), 4) if len(pos_rk) else None,
            "R@10%": round(float(np.mean(pos_rk < 0.10)), 4) if len(pos_rk) else None,
            "Reg1%": round(float(np.mean(reg1)), 4) if reg1 else None,
            "Reg5%": round(float(np.mean(reg5)), 4) if reg5 else None,
            "Reg1%_rand": round(float(np.mean(r1_rand)), 4) if r1_rand else None,
            "Reg5%_rand": round(float(np.mean(r5_rand)), 4) if r5_rand else None,
            "AUC_all": round(1.0 - float(np.mean(pos_rk)), 4) if len(pos_rk) else None,
            "Hi_MedRk%": round(100.0 * float(np.median(hi_rk)), 3) if len(hi_rk) else None,
            "TLSvHi_sc": round(float(auc_th), 4) if np.isfinite(auc_th) else None,
            "TLSvHi_rk": round(float(auc_th_rk), 4) if np.isfinite(auc_th_rk) else None,
            "_pos_rk": pos_rk, "_pos_g": np.array(pos_g),
        }
    return out


def mechanism_medians(dw, bundle):
    """Physical property medians separating TLS, STM_loD0, STM_hiD0, HiQS, and background."""
    subsets = {
        "StrictAr (<0.0015)": dw[dw["Eq_chord"] < 0.0015],
        "S1_c (<3 E_thr)": dw[dw["Eq_chord"] < 3.0 * E_THR],
        "STM_loD0": dw[(dw["D0_chord"] < 3.0 * E_THR) & (dw["dE"].abs() < 3.0 * E_THR) & (dw["Eq_chord"] > dw["dE"].abs())],
        "STM_hiD0": dw[(dw["D0_chord"] >= 0.01) & (dw["dE"].abs() < 3.0 * E_THR)],
        "HiQS (>=0.01)": dw[dw["Eq_chord"] >= 0.01],
    }
    res = {}
    for lbl, sub in subsets.items():
        vals = {k: [] for k in ["s1_rel", "c1_rel", "c1_over_s1", "nu_exact", "sig", "z", "V_b", "delta"]}
        for _, row in sub.iterrows():
            nm = row["is_a_file"]
            if nm not in bundle:
                continue
            d = bundle[nm]; act = d["active"].astype(bool); m0 = int(row["m0"])
            if not act[m0]:
                continue
            vals["s1_rel"].append(float(d["s1"][m0] / np.median(d["s1"][act])))
            vals["c1_rel"].append(float(d["c1"][m0] / np.median(d["c1"][act])))
            vals["c1_over_s1"].append(float(d["c1"][m0] / max(float(d["s1"][m0]), 1e-30)))
            vals["nu_exact"].append(float(d["nu_exact"][m0]))
            vals["sig"].append(float(d["sig"][m0]))
            vals["z"].append(float(d["z_all"][m0]))
            vals["V_b"].append(float(row["V_b"]))
            vals["delta"].append(float(row["delta"]))
        res[lbl] = {"n": len(vals["s1_rel"])}
        for k, arr in vals.items():
            res[lbl][k] = round(float(np.median(arr)), 4) if arr else None
    # Background over all IS_0 active particles
    bg = {k: [] for k in ["s1_rel", "c1_rel", "c1_over_s1", "nu_exact", "sig", "z"]}
    for nm in sorted(k for k in bundle if k.endswith("_i0000.bin")):
        d = bundle[nm]; act = d["active"].astype(bool)
        sm = float(np.median(d["s1"][act])); cm = float(np.median(d["c1"][act]))
        bg["s1_rel"].extend((d["s1"][act] / sm).tolist())
        bg["c1_rel"].extend((d["c1"][act] / cm).tolist())
        bg["c1_over_s1"].extend((d["c1"][act] / np.maximum(d["s1"][act], 1e-30)).tolist())
        bg["nu_exact"].extend(d["nu_exact"][act].tolist())
        bg["sig"].extend(d["sig"][act].tolist())
        bg["z"].extend(d["z_all"][act].tolist())
    res["Background_IS0"] = {"n": len(bg["s1_rel"])}
    for k, arr in bg.items():
        res["Background_IS0"][k] = round(float(np.median(arr)), 4) if arr else None
    return res


def load_bundle(path):
    raw = np.load(path, allow_pickle=False)
    names = sorted({k.split("::")[0] for k in raw.files})
    bundle = {}
    for nm in names:
        pfx = nm + "::"
        bundle[nm] = {k[len(pfx):]: raw[k] for k in raw.files if k.startswith(pfx)}
    return bundle


def strip_private(res):
    return {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in res.items()}


def print_table(title, res, order=None):
    print(f"\n=== {title} ===")
    keys = order if order else list(res.keys())
    print(f"{'Indicator':18s} {'MedRk%':>7s} {'R@1%':>6s} {'R@5%':>6s} {'R@10%':>6s} {'Reg5%':>6s} {'AUC_all':>8s} {'HiRk%':>7s} {'TLSvHi':>7s}")
    for k in keys:
        if k not in res:
            continue
        v = res[k]
        print(f"{k:18s} {v['med_rk_pct']:6.2f}% {v['R@1%']:6.3f} {v['R@5%']:6.3f} {v['R@10%']:6.3f} {v['Reg5%']:6.3f} {v['AUC_all']:8.4f} {v['Hi_MedRk%']:6.2f}% {v['TLSvHi_sc']:7.4f}")


def main():
    summary = {}
    show = ["QLM_sum_cw", "QLM_max_cw", "QLM_sum_krz", "QLM_invw2_low", "QLM_soft_02", "QLM_sum_all_loc",
            "sigma_small", "coord_neg_z", "clamped_c1", "DW_factor", "void_fib120", "void_EXACT",
            "s_min_CW26", "relax_amp", "chi_SZ", "chi_CV", "chi_SV_fib120", "chi_SV_EXACT",
            "chi_SV_theta", "chi_SVA_EXACT", "chi_anV_EXACT"]

    # Fit ML_CoopPhys ONLY on Tf0070 (for 5-fold CV, locked 28/20, and zero-shot Tf0092)
    ml_full_clf = None
    ml_full_sc = None
    ml_cv_scores = {}
    ml_lock_scores = {}
    ml_lock_gids = set()
    p70_c = os.path.join(DATA, "dw_Tf0070.csv")
    p70_n = os.path.join(DATA, "feats_Tf0070.npz")
    if os.path.exists(p70_c) and os.path.exists(p70_n):
        dw70 = pd.read_csv(p70_c)
        b70 = load_bundle(p70_n)
        # 5-fold glass CV on Tf0070
        gkf = GroupKFold(n_splits=5)
        for _, te_idx in gkf.split(dw70, groups=dw70["gid"]):
            te_g = set(dw70.iloc[te_idx]["gid"].unique())
            dtr = dw70[~dw70["gid"].isin(te_g)]
            X, y, w = build_train_matrix(dtr, b70, neg_per_is=80, seed=42)
            sc = StandardScaler().fit(X)
            clf = LogisticRegression(C=0.3, class_weight="balanced", max_iter=1000).fit(sc.transform(X), y, sample_weight=w)
            for g in te_g:
                for nm in set(dw70[dw70["gid"] == g]["is_a_file"].tolist()):
                    if nm in b70:
                        ml_cv_scores[nm] = clf.decision_function(sc.transform(build_coop_matrix(b70[nm])))
        # Locked 28/20 split
        ml_lock_gids = set(range(28, 48))
        dtr = dw70[dw70["gid"] < 28]
        X, y, w = build_train_matrix(dtr, b70, neg_per_is=80, seed=42)
        sc = StandardScaler().fit(X)
        clf = LogisticRegression(C=0.3, class_weight="balanced", max_iter=1000).fit(sc.transform(X), y, sample_weight=w)
        for nm in set(dw70[dw70["gid"] >= 28]["is_a_file"].tolist()):
            if nm in b70:
                ml_lock_scores[nm] = clf.decision_function(sc.transform(build_coop_matrix(b70[nm])))
        # Full Tf0070 fit ONLY for zero-shot transfer to Tf0092
        Xf, yf, wf = build_train_matrix(dw70, b70, neg_per_is=80, seed=42)
        ml_full_sc = StandardScaler().fit(Xf)
        ml_full_clf = LogisticRegression(C=0.3, class_weight="balanced", max_iter=1000).fit(ml_full_sc.transform(Xf), yf, sample_weight=wf)

    for tag, csv_name, npz_name in [
        ("Tf0070", "dw_Tf0070.csv", "feats_Tf0070.npz"),
        ("Tf0092", "dw_Tf0092.csv", "feats_Tf0092.npz"),
    ]:
        cp = os.path.join(DATA, csv_name)
        np_ = os.path.join(DATA, npz_name)
        if not (os.path.exists(cp) and os.path.exists(np_)):
            continue
        dw = pd.read_csv(cp)
        bundle = load_bundle(np_)
        ng = int(dw["gid"].nunique())

        extra = {}
        if tag == "Tf0070" and ml_cv_scores:
            extra["ML_Coop_5foldCV"] = ml_cv_scores
        elif tag == "Tf0092" and ml_full_clf is not None:
            extra["ML_Coop_zeroshot"] = {
                nm: ml_full_clf.decision_function(ml_full_sc.transform(build_coop_matrix(bundle[nm])))
                for nm in bundle
            }

        r_0 = evaluate_dataset(dw, bundle, True, "is", "Eq_chord", 3*E_THR, 0.01, False, 1.0)
        print_table(f"{tag} PRIMARY: STRICT IS_0 S1_c ({ng} glasses, n_tls={r_0['chi_SV_EXACT']['n_tls']}, n_hi={r_0['chi_SV_EXACT']['n_hi']}, R=1.0 rand 5%={r_0['chi_SV_EXACT']['Reg5%_rand']:.3f})", r_0,
                    ["QLM_sum_cw", "QLM_sum_krz", "QLM_soft_02", "sigma_small", "coord_neg_z", "clamped_c1", "DW_factor", "void_EXACT", "s_min_CW26", "chi_SZ", "chi_CV", "chi_SV_EXACT", "chi_SV_theta", "chi_SVA_EXACT", "chi_anV_EXACT"])

        # Paired glass-level bootstrap CIs on STRICT IS_0 (10,000 glass resamples)
        boots_is0 = {}
        print(f"\n--- {tag} STRICT IS_0 Paired Glass-Level Bootstrap (10,000 resamples) ---")
        for cand in ["void_EXACT", "chi_SV_EXACT", "chi_SV_theta", "chi_SVA_EXACT", "chi_anV_EXACT", "s_min_CW26"]:
            for ref in ["QLM_sum_cw", "QLM_sum_krz", "QLM_soft_02", "s_min_CW26", "chi_SZ", "chi_CV", "void_EXACT"]:
                if cand == ref:
                    continue
                rc, rb = r_0[cand], r_0[ref]
                dm, lo, hi, p = glass_bootstrap_ci(rc["_pos_g"], rb["_pos_rk"], rc["_pos_rk"], "mean", 10000, 42)
                dr, l5, h5, p5 = glass_bootstrap_ci(rc["_pos_g"], (rc["_pos_rk"]<0.05).astype(float), (rb["_pos_rk"]<0.05).astype(float), "mean", 10000, 42)
                boots_is0[f"{cand}_vs_{ref}"] = {
                    "dMeanRk_pct": round(100*dm, 3), "ci95": [round(100*lo, 3), round(100*hi, 3)],
                    "p_dMeanRk": p, "dR5": round(dr, 4), "dR5_ci95": [round(l5, 4), round(h5, 4)], "p_dR5": p5,
                }
                if (cand == "chi_SV_EXACT" and ref in ("QLM_sum_cw", "QLM_sum_krz", "QLM_soft_02", "s_min_CW26", "chi_SZ", "chi_CV", "void_EXACT")) or \
                   (cand in ("s_min_CW26", "void_EXACT") and ref in ("QLM_sum_cw", "s_min_CW26")):
                    print(f"  {cand:14s} vs {ref:12s}: dMeanRk={100*dm:+6.2f}% [{100*lo:+6.2f},{100*hi:+6.2f}] p={p:.2e} | dR@5%={dr:+.3f} [{l5:+.3f},{h5:+.3f}] p={p5:.2e}")

        r_a = evaluate_dataset(dw, bundle, False, "is", "Eq_chord", 3*E_THR, 0.01, False, 0.6, extra_scores=extra)
        show_tag = show + (["ML_Coop_5foldCV"] if tag == "Tf0070" else ["ML_Coop_zeroshot"])
        print_table(f"{tag} DIAGNOSTIC IS_a S1_c ({ng} glasses, n_tls={r_a['chi_SV_EXACT']['n_tls']}, n_hi={r_a['chi_SV_EXACT']['n_hi']}, R=0.6 rand 1%/5%={r_a['chi_SV_EXACT']['Reg1%_rand']:.3f}/{r_a['chi_SV_EXACT']['Reg5%_rand']:.3f})", r_a, show_tag)

        # Converged-only sensitivity check
        r_conv = evaluate_dataset(dw[dw["converged"] == 1].reset_index(drop=True), bundle, False, "is", "Eq_chord", 3*E_THR, 0.01, False, 0.6)
        r_r1 = evaluate_dataset(dw, bundle, False, "is", "Eq_chord", 3*E_THR, 0.01, False, 1.0)
        r_m01 = evaluate_dataset(dw, bundle, False, "is", "Eq_chord", 3*E_THR, 0.01, True, 1.0)
        print(f"  [{tag} R=1.0 rand 1%/5%={r_r1['chi_SV_EXACT']['Reg1%_rand']:.4f}/{r_r1['chi_SV_EXACT']['Reg5%_rand']:.4f}] "
              f"chi_SV Reg1%/5%={r_r1['chi_SV_EXACT']['Reg1%']:.3f}/{r_r1['chi_SV_EXACT']['Reg5%']:.3f} | "
              f"s_min={r_r1['s_min_CW26']['Reg1%']:.3f}/{r_r1['s_min_CW26']['Reg5%']:.3f} | "
              f"QLM_cw={r_r1['QLM_sum_cw']['Reg1%']:.3f}/{r_r1['QLM_sum_cw']['Reg5%']:.3f}")
        print(f"  [{tag} converged-only n_tls={r_conv['chi_SV_EXACT']['n_tls']}] "
              f"chi_SV MedRk={r_conv['chi_SV_EXACT']['med_rk_pct']:.2f}% R@5%={r_conv['chi_SV_EXACT']['R@5%']:.3f} AUC={r_conv['chi_SV_EXACT']['AUC_all']:.4f}")
        print(f"  [{tag} top-2 movers {{m0,m1}}] "
              f"chi_SV MedRk={r_m01['chi_SV_EXACT']['med_rk_pct']:.2f}% R@1%={r_m01['chi_SV_EXACT']['R@1%']:.3f} R@5%={r_m01['chi_SV_EXACT']['R@5%']:.3f} AUC={r_m01['chi_SV_EXACT']['AUC_all']:.4f} | "
              f"s_min={r_m01['s_min_CW26']['med_rk_pct']:.2f}%/{r_m01['s_min_CW26']['R@5%']:.3f} | "
              f"QLM_cw={r_m01['QLM_sum_cw']['med_rk_pct']:.2f}%/{r_m01['QLM_sum_cw']['R@5%']:.3f}")

        # Paired bootstrap CIs on IS_a (10,000 glass resamples)
        boots = {}
        print(f"\n--- {tag} DIAGNOSTIC IS_a Paired Glass-Level Bootstrap (10,000 resamples) ---")
        for cand in ["void_EXACT", "chi_SV_EXACT", "chi_SV_theta", "chi_SVA_EXACT", "chi_anV_EXACT"]:
            for ref in ["QLM_sum_cw", "QLM_sum_krz", "QLM_soft_02", "s_min_CW26", "chi_SZ", "chi_CV", "void_EXACT"]:
                if cand == ref:
                    continue
                rc, rb = r_a[cand], r_a[ref]
                dm, lo, hi, p = glass_bootstrap_ci(rc["_pos_g"], rb["_pos_rk"], rc["_pos_rk"], "mean", 10000, 42)
                dr, l5, h5, p5 = glass_bootstrap_ci(rc["_pos_g"], (rc["_pos_rk"]<0.05).astype(float), (rb["_pos_rk"]<0.05).astype(float), "mean", 10000, 42)
                boots[f"{cand}_vs_{ref}"] = {
                    "dMeanRk_pct": round(100*dm, 3), "ci95": [round(100*lo, 3), round(100*hi, 3)],
                    "p_dMeanRk": p, "dR5": round(dr, 4), "dR5_ci95": [round(l5, 4), round(h5, 4)], "p_dR5": p5,
                }
                if (cand == "chi_SV_EXACT" and ref in ("QLM_sum_cw", "QLM_sum_krz", "QLM_soft_02", "s_min_CW26", "chi_SZ", "chi_CV", "void_EXACT")) or \
                   (cand in ("void_EXACT", "chi_SVA_EXACT", "chi_anV_EXACT") and ref in ("QLM_sum_cw", "s_min_CW26")):
                    print(f"  {cand:14s} vs {ref:12s}: dMeanRk={100*dm:+6.2f}% [{100*lo:+6.2f},{100*hi:+6.2f}] p={p:.2e} | dR@5%={dr:+.3f} [{l5:+.3f},{h5:+.3f}] p={p5:.2e}")

        # Alternate TLS cutoffs & CW26 barrier window
        alts = {}
        for albl, dsub, col, cut, hicut in [
            ("strict_Ar_0.0015", dw, "Eq_chord", 0.0015, 0.01),
            ("harmonic_S1_h", dw, "Eq_harm", 3*E_THR, 0.01),
            ("STM_D0_c", dw, "D0_chord", 3*E_THR, 0.01),
            ("CW26_window", dw[(dw.V_b>=0.01)&(dw.V_b<=0.15)&(dw.dE.abs()<=0.01)].reset_index(drop=True), "Eq_chord", 3*E_THR, 0.008),
        ]:
            rx = evaluate_dataset(dsub, bundle, False, "is", col, cut, hicut, False, 0.6)
            alts[albl] = strip_private(rx)
            print_table(f"{tag} {albl} (n_tls={rx['chi_SV_EXACT']['n_tls']}, n_hi={rx['chi_SV_EXACT']['n_hi']})", rx,
                        ["QLM_sum_cw", "QLM_soft_02", "void_EXACT", "s_min_CW26", "relax_amp", "chi_SV_EXACT", "chi_SVA_EXACT"])

        mech = mechanism_medians(dw, bundle)
        print(f"\n--- {tag} Mechanism Medians ---")
        for lbl, m in mech.items():
            print(f"  {lbl:20s} (n={m['n']:5d}): " + " ".join(f"{kk}={vv}" for kk, vv in m.items() if kk != "n"))

        lock_res = None
        if tag == "Tf0070" and ml_lock_scores:
            dte = dw[dw["gid"].isin(ml_lock_gids)].reset_index(drop=True)
            lock_res = strip_private(evaluate_dataset(dte, bundle, False, "is", "Eq_chord", 3*E_THR, 0.01, False, 0.6,
                                                      extra_scores={"ML_Coop_locked20": ml_lock_scores}))
            print(f"\n  [Tf0070 locked 28/20 test, n_tls={lock_res['chi_SV_EXACT']['n_tls']}] "
                  f"chi_SV={lock_res['chi_SV_EXACT']['med_rk_pct']:.2f}%/{lock_res['chi_SV_EXACT']['R@5%']:.3f}/{lock_res['chi_SV_EXACT']['AUC_all']:.4f} | "
                  f"ML_Coop={lock_res['ML_Coop_locked20']['med_rk_pct']:.2f}%/{lock_res['ML_Coop_locked20']['R@5%']:.3f}/{lock_res['ML_Coop_locked20']['AUC_all']:.4f} (TLSvHi={lock_res['ML_Coop_locked20']['TLSvHi_sc']:.4f})")

        in_hull_ok = sum(int(bundle[nm]["in_hull_ok"]) for nm in bundle if "in_hull_ok" in bundle[nm])
        in_hull_n = sum(int(bundle[nm]["in_hull_n"]) for nm in bundle if "in_hull_n" in bundle[nm])
        if in_hull_n > 0:
            print(f"  [{tag} polar-polytope in_hull across all {len(bundle)} bundled ISs: {in_hull_ok}/{in_hull_n}]")

        summary[tag] = {
            "n_glasses": ng, "n_dedup_dw": int(len(dw)),
            "n_bundled_is": int(len(bundle)),
            "in_hull_ok": int(in_hull_ok) if in_hull_n > 0 else None,
            "in_hull_n": int(in_hull_n) if in_hull_n > 0 else None,
            "IS_0_R1": strip_private(r_0), "bootstrap_IS0": boots_is0,
            "IS_a": strip_private(r_a), "IS_a_R1": strip_private(r_r1),
            "IS_a_converged_only": strip_private(r_conv),
            "IS_a_m01_R1": strip_private(r_m01),
            "bootstrap": boots, "alternate_cutoffs": alts,
            "mechanism_medians": mech,
            "locked_28_20": lock_res,
        }

    # Optional convergence and cone-direction JSONs
    for extra_j in ("convergence.json", "cone_direction.json"):
        ep = os.path.join(DATA, extra_j)
        if os.path.exists(ep):
            summary[extra_j.replace(".json", "")] = json.load(open(ep))

    out_path = os.path.join(HERE, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
