#!/usr/bin/env python3
"""Comprehensive statistical analysis & figure generator for PC-007932."""
import glob, json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from stats_tools import aic_compare, cluster_bootstrap_beta, two_sample_shape_test

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

def load_merged(model, N, Tp=None, tag_filter=None):
    """Load and merge all .npz chunks matching (model, N, Tp)."""
    pat = os.path.join(DATA_DIR, f"{model}_N{N}_Tp*.npz")
    files = sorted(glob.glob(pat))
    chosen = []
    for f in files:
        base = os.path.basename(f)
        if tag_filter is not None:
            if tag_filter == "":
                # exclude special tags like tol10, aqs, etc.
                if any(t in base for t in ["_tol10", "_p0", "_dg", "_Tp0.2", "_Tp1.0"]):
                    continue
            elif f"_{tag_filter}" not in base:
                continue
        d = np.load(f, allow_pickle=False)
        meta = json.loads(str(d["meta"]))
        if Tp is not None and abs(meta["Tp"] - Tp) > 1e-6:
            continue
        chosen.append((f, d, meta))
    if not chosen:
        return None
    # Offset parent_id across chunks so bootstrap clusters stay strictly independent
    cfgs, pids, cids, stabs, ws, prs, mpfs, gss, gds = [], [], [], [], [], [], [], [], []
    ps_hist = np.zeros(56, dtype=np.int64)
    ps_tot = 0
    ps_bins = chosen[0][1]["ps_bins"]
    cfg_cols = json.loads(str(chosen[0][1]["cfg_cols"]))
    p_off = 0
    for f, d, meta in chosen:
        c = d["cfg"].copy()
        if len(c) == 0:
            continue
        c[:, 0] += p_off
        cfgs.append(c)
        mp = d["m_pid"].copy() + p_off
        pids.append(mp)
        cids.append(d["m_cid"])
        stabs.append(d["m_stab"])
        ws.append(d["m_w"])
        prs.append(d["m_pr"])
        mpfs.append(d["m_mpf"])
        gss.append(d["m_gs"])
        gds.append(d["m_gd"])
        ps_hist += d["ps_hist"]
        ps_tot += int(d["ps_tot"])
        p_off = int(c[:, 0].max()) + 1
    return {
        "files": [os.path.basename(x[0]) for x in chosen],
        "cfg_cols": cfg_cols,
        "col": {k: i for i, k in enumerate(cfg_cols)},
        "cfg": np.vstack(cfgs),
        "m_pid": np.concatenate(pids),
        "m_cid": np.concatenate(cids),
        "m_stab": np.concatenate(stabs),
        "m_w": np.concatenate(ws).astype(np.float64),
        "m_pr": np.concatenate(prs).astype(np.float64),
        "m_mpf": np.concatenate(mpfs).astype(np.float64),
        "m_gs": np.concatenate(gss).astype(np.float64),
        "m_gd": np.concatenate(gds).astype(np.float64),
        "ps_bins": ps_bins,
        "ps_hist": ps_hist,
        "ps_tot": ps_tot,
        "N": N,
        "model": model,
    }

def build_subset(ds, cfg_mask, eps_pr=1.0, freq_unit="w0", N=None):
    """Extract (w_norm, parent_ids, N_modes_tot, n_cfgs, n_parents, w_max_min) for cfg subset."""
    if N is None:
        N = ds["N"]
    col = ds["col"]
    cfg = ds["cfg"]
    sub = cfg[cfg_mask]
    if len(sub) == 0:
        return None
    # Key each config by (pid, cid, stab)
    keys = set((int(r[col["parent_id"]]), int(r[col["chain_id"]]), int(r[col["stab"]])) for r in sub)
    # Build mapping (pid, cid, stab) -> freq_unit_val
    unit_map = {}
    for r in sub:
        k = (int(r[col["parent_id"]]), int(r[col["chain_id"]]), int(r[col["stab"]]))
        unit_map[k] = float(r[col["omega_0"]] if freq_unit == "w0" else r[col["omega_D"]])
    # Filter modes belonging to sub
    mp, mc, ms = ds["m_pid"], ds["m_cid"], ds["m_stab"]
    w_sel, p_sel, pr_sel, gs_sel, mpf_sel = [], [], [], [], []
    w_max_per_cfg = {}
    for i in range(len(mp)):
        k = (int(mp[i]), int(mc[i]), int(ms[i]))
        if k in unit_map:
            wn = ds["m_w"][i] / unit_map[k]
            if wn > 0:
                if k not in w_max_per_cfg or wn > w_max_per_cfg[k]:
                    w_max_per_cfg[k] = wn
                w_sel.append(wn)
                p_sel.append(k[0])
                pr_sel.append(ds["m_pr"][i])
                gs_sel.append(ds["m_gs"][i])
                mpf_sel.append(ds["m_mpf"][i])
    w_sel = np.array(w_sel, dtype=np.float64)
    p_sel = np.array(p_sel, dtype=np.int64)
    pr_sel = np.array(pr_sel, dtype=np.float64)
    gs_sel = np.array(gs_sel, dtype=np.float64)
    mpf_sel = np.array(mpf_sel, dtype=np.float64)
    pr_thr = (1.0 + eps_pr) / N
    gen_mask = pr_sel > pr_thr
    ult_mask = ~gen_mask
    n_tot_modes = 3 * (N - 1) * len(sub)
    wmax_vals = np.array(list(w_max_per_cfg.values()))
    return {
        "w_all": w_sel, "p_all": p_sel,
        "w_gen": w_sel[gen_mask], "p_gen": p_sel[gen_mask], "gs_gen": gs_sel[gen_mask], "pr_gen": pr_sel[gen_mask],
        "w_ult": w_sel[ult_mask], "p_ult": p_sel[ult_mask], "gs_ult": gs_sel[ult_mask], "pr_ult": pr_sel[ult_mask],
        "mpf_all": mpf_sel,
        "n_tot_modes": n_tot_modes,
        "n_cfgs": int(len(sub)),
        "n_parents": int(len(np.unique(sub[:, col["parent_id"]]))),
        "all_pids": np.unique(sub[:, col["parent_id"]]).astype(np.int64),
        "wmax_min": float(wmax_vals.min()) if len(wmax_vals) else np.nan,
        "wmax_med": float(np.median(wmax_vals)) if len(wmax_vals) else np.nan,
        "f_ult_in_range": float(np.sum(ult_mask) / max(1, len(w_sel))),
    }

def cum_F(w_arr, n_tot, w_grid):
    ws = np.sort(w_arr)
    return np.searchsorted(ws, w_grid, side='right') / float(n_tot)

def analyze_dataset(ds, eps_pr=1.0, windows=((0.01, 0.35), (0.01, 0.45), (0.01, 0.50), (0.05, 0.55), (0.05, 0.70))):
    col = ds["col"]
    cfg = ds["cfg"]
    N = ds["N"]
    # Quality control: non-saddle FB (stab==0) and SM (stab==1 or 2)
    fb_all = cfg[:, col["stab"]] == 0
    sm_all = (cfg[:, col["stab"]] == 1) | (cfg[:, col["stab"]] == 2)
    fb_ok = fb_all & (cfg[:, col["n_neg_H"]] == 0)
    sm_ok = sm_all & (cfg[:, col["n_neg_H"]] == 0)
    sm_vp_ok = sm_ok & (cfg[:, col["n_neg_M5_wal"]] == 0)

    qc = {
        "files": ds["files"],
        "n_FB_tot": int(fb_all.sum()), "n_FB_saddle": int((fb_all & (cfg[:, col["n_neg_H"]] > 0)).sum()),
        "n_SM_tot": int(sm_all.sum()), "n_SM_saddle": int((sm_all & (cfg[:, col["n_neg_H"]] > 0)).sum()),
        "n_SM_negM5": int((sm_ok & (cfg[:, col["n_neg_M5_wal"]] > 0)).sum()),
        "FB_fnorm_max": float(cfg[fb_ok, col["fnorm"]].max()) if fb_ok.any() else np.nan,
        "SM_fnorm_max": float(cfg[sm_ok, col["fnorm"]].max()) if sm_ok.any() else np.nan,
        "SM_sdev_max": float(cfg[sm_ok, col["sdev"]].max()) if sm_ok.any() else np.nan,
        "FB_K_mean": float(cfg[fb_ok, col["K"]].mean()) if fb_ok.any() else np.nan,
        "FB_G_mean": float(cfg[fb_ok, col["G"]].mean()) if fb_ok.any() else np.nan,
        "FB_p_mean": float(cfg[fb_ok, col["p"]].mean()) if fb_ok.any() else np.nan,
        "FB_eIS_mean": float(cfg[fb_ok, col["e_IS"]].mean()) if fb_ok.any() else np.nan,
        "FB_w0_mean": float(cfg[fb_ok, col["omega_0"]].mean()) if fb_ok.any() else np.nan,
        "FB_wD_mean": float(cfg[fb_ok, col["omega_D"]].mean()) if fb_ok.any() else np.nan,
        "SM_K_mean": float(cfg[sm_ok, col["K"]].mean()) if sm_ok.any() else np.nan,
        "SM_G_mean": float(cfg[sm_ok, col["G"]].mean()) if sm_ok.any() else np.nan,
        "SM_p_mean": float(cfg[sm_ok, col["p"]].mean()) if sm_ok.any() else np.nan,
        "SM_eIS_mean": float(cfg[sm_ok, col["e_IS"]].mean()) if sm_ok.any() else np.nan,
        "frac_EH_lin5_unstable": float((cfg[fb_ok, col["n_neg_M5_lin"]] > 0).mean()) if fb_ok.any() else np.nan,
        "frac_EH_lin6_unstable": float((cfg[fb_ok, col["n_neg_M6_lin"]] > 0).mean()) if fb_ok.any() else np.nan,
        "frac_EH_VP5_unstable": float((cfg[fb_ok, col["n_neg_M5_wal"]] > 0).mean()) if fb_ok.any() else np.nan,
        "frac_EH_VP6_unstable": float((cfg[fb_ok, col["n_neg_M6_wal"]] > 0).mean()) if fb_ok.any() else np.nan,
    }

    # Stability class masks
    masks = {
        "FB": fb_ok,
        "EH_lin5+": fb_ok & (cfg[:, col["n_neg_M5_lin"]] == 0),
        "EH_lin5-": fb_ok & (cfg[:, col["n_neg_M5_lin"]] > 0),
        "EH_VP5+": fb_ok & (cfg[:, col["n_neg_M5_wal"]] == 0),
        "EH_VP5-": fb_ok & (cfg[:, col["n_neg_M5_wal"]] > 0),
        "SM": sm_vp_ok,
    }
    # Add AQS True/Fictitious branch masks if available
    aqs_mask = fb_ok & (cfg[:, col["aqs_s_msd"]] >= 0) & (cfg[:, col["aqs_p_msd"]] >= 0)
    if aqs_mask.sum() >= 10:
        msd_thr = 1e-6
        ST = aqs_mask & (cfg[:, col["aqs_s_msd"]] < msd_thr)
        SF = aqs_mask & (cfg[:, col["aqs_s_msd"]] >= msd_thr)
        PT = aqs_mask & (cfg[:, col["aqs_p_msd"]] < msd_thr)
        PF = aqs_mask & (cfg[:, col["aqs_p_msd"]] >= msd_thr)
        masks["AQS_all"] = aqs_mask
        masks["ST"] = ST; masks["SF"] = SF; masks["PT"] = PT; masks["PF"] = PF
        masks["ST_PT"] = ST & PT
        masks["SF_PF"] = SF & PF
        masks["mixed_TF"] = (ST & PF) | (SF & PT)
        masks["EH_VP5+_ST_PT"] = masks["EH_VP5+"] & ST & PT
        qc["aqs_n"] = int(aqs_mask.sum())
        qc["aqs_frac_ST"] = float(ST.sum() / aqs_mask.sum())
        qc["aqs_frac_PT"] = float(PT.sum() / aqs_mask.sum())
        qc["aqs_frac_ST_PT"] = float((ST & PT).sum() / aqs_mask.sum())
        qc["aqs_frac_SF_PF"] = float((SF & PF).sum() / aqs_mask.sum())
        # Check bimodality gap around 1e-6 (true branch: <1e-12; fictitious: >1e-6)
        s_msds = cfg[aqs_mask, col["aqs_s_msd"]]
        p_msds = cfg[aqs_mask, col["aqs_p_msd"]]
        qc["aqs_s_between_1e12_1e6"] = int(np.sum((s_msds > 1e-12) & (s_msds < 1e-6)))
        qc["aqs_p_between_1e12_1e6"] = int(np.sum((p_msds > 1e-12) & (p_msds < 1e-6)))

    classes = {}
    subsets = {}
    for cname, m in masks.items():
        if m.sum() < 5:
            continue
        sub = build_subset(ds, m, eps_pr=eps_pr, freq_unit="w0", N=N)
        subsets[cname] = sub
        # Note: pass full list of parent IDs (even parents with 0 modes in window) via a dummy wrapper
        rec = {
            "n_cfgs": sub["n_cfgs"],
            "n_parents": sub["n_parents"],
            "wmax_min": sub["wmax_min"],
            "wmax_med": sub["wmax_med"],
            "F_gen_0.5w0": float(np.sum(sub["w_gen"] < 0.5) / sub["n_tot_modes"]),
            "F_gen_0.7w0": float(np.sum(sub["w_gen"] < 0.7) / sub["n_tot_modes"]),
            "F_all_0.5w0": float(np.sum(sub["w_all"] < 0.5) / sub["n_tot_modes"]),
            "F_ult_0.5w0": float(np.sum(sub["w_ult"] < 0.5) / sub["n_tot_modes"]),
            "F_ult_1.0w0": float(np.sum(sub["w_ult"] < 1.0) / sub["n_tot_modes"]),
            "n_detached_rattler_modes": int(np.sum((sub["w_all"] < 0.01) & (sub["w_all"] >= 0) & (sub["mpf_all"] > 0.99))),
            "med_gs_gen_low": float(np.median(sub["gs_gen"][sub["w_gen"] < 0.7])) if np.any(sub["w_gen"] < 0.7) else np.nan,
            "med_gs_ult_low": float(np.median(sub["gs_ult"][sub["w_ult"] < 0.7])) if np.any(sub["w_ult"] < 0.7) else np.nan,
            "windows": {},
        }
        for (w1, w2) in windows:
            wk = f"[{w1:.2f},{w2:.2f}]"
            b_gen = cluster_bootstrap_beta(sub["w_gen"], sub["p_gen"], w1, w2, n_boot=500, rng_seed=42)
            aic_gen = aic_compare(sub["w_gen"], w1, w2)
            b_all = cluster_bootstrap_beta(sub["w_all"], sub["p_all"], w1, w2, n_boot=300, rng_seed=43)
            rec["windows"][wk] = {
                "gen": {k: v for k, v in b_gen.items() if k != "boot"},
                "gen_aic": aic_gen,
                "all": {k: v for k, v in b_all.items() if k != "boot"},
            }
        classes[cname] = rec

    # Fit pair stress exponent p(sigma) ~ sigma^-alpha on [1e-5, 1e-2] * G (if available)
    ps_info = {}
    if ds["ps_tot"] > 0:
        edges = ds["ps_bins"]
        centers = np.sqrt(edges[:-1] * edges[1:])
        widths = np.diff(edges)
        pdf = ds["ps_hist"] / (ds["ps_tot"] * widths)
        # Fit slope in [1e-5, 1e-2] and [1e-4, 1e-2]
        for (s1, s2) in [(1e-5, 1e-2), (1e-4, 5e-2), (1e-6, 1e-3)]:
            mm = (centers >= s1) & (centers <= s2) & (ds["ps_hist"] >= 10)
            if mm.sum() >= 4:
                sl, ic = np.polyfit(np.log10(centers[mm]), np.log10(pdf[mm]), 1)
                ps_info[f"[{s1:.0e},{s2:.0e}]"] = {"alpha": float(-sl), "beta_GHET": float(5.0 + 2.0*sl), "n_bins": int(mm.sum())}
    return {"qc": qc, "classes": classes, "pair_stress": ps_info}, subsets

def main():
    summary = {"datasets": {}, "comparisons": {}}
    all_subs = {}
    all_ds = {}
    for (model, N, Tp) in [
        ("poly", 1500, 0.1), ("m2", 1500, 0.1), ("minf", 1500, 0.1),
        ("kalj", 1000, 0.55),
        ("poly", 3000, 0.1), ("m2", 3000, 0.1), ("minf", 3000, 0.1),
        ("poly", 6000, 0.1), ("m2", 6000, 0.1), ("minf", 6000, 0.1),
        ("kalj", 2000, 0.55),
    ]:
        ds = load_merged(model, N, Tp=Tp, tag_filter="")
        if ds is None:
            continue
        key = f"{model}_N{N}"
        all_ds[key] = ds
        print(f"\n=== {key} (files={ds['files']}) ===")
        res, subs = analyze_dataset(ds, eps_pr=1.0)
        summary["datasets"][key] = res
        all_subs[key] = subs
        qc = res["qc"]
        print(f"  QC: FB={qc['n_FB_tot']} (sad={qc['n_FB_saddle']}), SM={qc['n_SM_tot']} (sad={qc['n_SM_saddle']}, negM5={qc['n_SM_negM5']}), "
              f"K={qc['FB_K_mean']:.2f}, G={qc['FB_G_mean']:.2f}, p={qc['FB_p_mean']:.2f}, eIS={qc['FB_eIS_mean']:.4f}, "
              f"EH_lin5-={qc['frac_EH_lin5_unstable']:.3f}, EH_VP5-={qc['frac_EH_VP5_unstable']:.3f}")
        if "aqs_n" in qc:
            print(f"  AQS (n={qc['aqs_n']}): ST={qc['aqs_frac_ST']:.3f}, PT={qc['aqs_frac_PT']:.3f}, "
                  f"ST+PT={qc['aqs_frac_ST_PT']:.3f}, SF+PF={qc['aqs_frac_SF_PF']:.3f}, "
                  f"gap_S={qc['aqs_s_between_1e12_1e6']}, gap_P={qc['aqs_p_between_1e12_1e6']}")
        for cname in ["FB", "EH_lin5+", "EH_VP5+", "EH_VP5-", "SM", "ST_PT", "SF_PF", "ST", "SF", "PT", "PF"]:
            if cname not in res["classes"]:
                continue
            cr = res["classes"][cname]
            w_key = "[0.01,0.50]"
            bg = cr["windows"][w_key]["gen"]
            bg2 = cr["windows"]["[0.05,0.70]"]["gen"]
            print(f"  {cname:10s} (cfgs={cr['n_cfgs']:4d}, wmax>={cr['wmax_min']:.2f}w0): "
                  f"F>(0.5w0)={cr['F_gen_0.5w0']:.2e} F<(0.5w0)={cr['F_ult_0.5w0']:.2e} | "
                  f"b[0.01,0.50]={bg['beta']:.2f}[{bg['ci_lo']:.2f},{bg['ci_hi']:.2f}](n={bg['n']},p={bg['ks_pval']:.2g}) "
                  f"b[0.05,0.70]={bg2['beta']:.2f}(n={bg2['n']})")

    # Pairwise comparisons at fixed stability class
    pairs = [
        ("poly_N1500", "m2_N1500"),
        ("poly_N1500", "minf_N1500"),
        ("m2_N1500", "minf_N1500"),
        ("poly_N1500", "kalj_N1000"),
        ("minf_N1500", "kalj_N1000"),
        ("poly_N3000", "minf_N3000"),
    ]
    for (kA, kB) in pairs:
        if kA not in all_subs or kB not in all_subs:
            continue
        for cname in ["FB", "EH_VP5+", "EH_lin5+", "SM", "ST_PT", "SF_PF"]:
            if cname not in all_subs[kA] or cname not in all_subs[kB]:
                continue
            sA, sB = all_subs[kA][cname], all_subs[kB][cname]
            for (w1, w2) in [(0.01, 0.45), (0.01, 0.50), (0.05, 0.55), (0.05, 0.70)]:
                ks2 = two_sample_shape_test(sA["w_gen"], sB["w_gen"], w1, w2)
                bA = cluster_bootstrap_beta(sA["w_gen"], sA["p_gen"], w1, w2, n_boot=500, rng_seed=101)
                bB = cluster_bootstrap_beta(sB["w_gen"], sB["p_gen"], w1, w2, n_boot=500, rng_seed=102)
                if len(bA["boot"]) > 10 and len(bB["boot"]) > 10:
                    m_len = min(len(bA["boot"]), len(bB["boot"]))
                    diff = bA["boot"][:m_len] - bB["boot"][:m_len]
                    d_lo, d_hi = float(np.percentile(diff, 2.5)), float(np.percentile(diff, 97.5))
                    d_mean = float(bA["beta"] - bB["beta"])
                    z = d_mean / float(np.std(diff, ddof=1)) if np.std(diff, ddof=1) > 0 else np.nan
                else:
                    d_mean = d_lo = d_hi = z = np.nan
                comp_k = f"{kA}_vs_{kB}__{cname}__[{w1:.2f},{w2:.2f}]"
                summary["comparisons"][comp_k] = {
                    "beta_A": bA["beta"], "beta_B": bB["beta"],
                    "d_beta": d_mean, "ci_lo": d_lo, "ci_hi": d_hi, "z": z,
                    "ks2_stat": ks2["ks"], "ks2_pval": ks2["pval"],
                    "nA": ks2["nA"], "nB": ks2["nB"],
                    "amp_ratio_B_over_A_0.5w0": float(
                        (np.sum(sB["w_gen"] < 0.5)/sB["n_tot_modes"]) /
                        max(1e-12, np.sum(sA["w_gen"] < 0.5)/sA["n_tot_modes"])
                    ),
                }
                if w1 == 0.01 and w2 == 0.50:
                    print(f"  COMP {kA} vs {kB} [{cname:8s}] [0.01,0.50]: d_beta={d_mean:+.2f} [{d_lo:+.2f},{d_hi:+.2f}] z={z:+.2f} | "
                          f"2s-KS={ks2['ks']:.3f} p={ks2['pval']:.2e} | F_B/F_A(0.5w0)={summary['comparisons'][comp_k]['amp_ratio_B_over_A_0.5w0']:.2f}")

    # PR threshold sensitivity for N=1500 models
    pr_sens = {}
    for key in ["poly_N1500", "m2_N1500", "minf_N1500", "kalj_N1000"]:
        if key not in all_ds:
            continue
        ds = all_ds[key]
        col, cfg = ds["col"], ds["cfg"]
        fb_ok = (cfg[:, col["stab"]] == 0) & (cfg[:, col["n_neg_H"]] == 0)
        sm_ok = ((cfg[:, col["stab"]] == 1) | (cfg[:, col["stab"]] == 2)) & (cfg[:, col["n_neg_H"]] == 0) & (cfg[:, col["n_neg_M5_wal"]] == 0)
        pr_sens[key] = {}
        for eps in [0.5, 1.0, 2.0, 5.0, 10.0]:
            pr_sens[key][str(eps)] = {}
            for cn, mk in [("FB", fb_ok), ("SM", sm_ok)]:
                if mk.sum() < 5: continue
                s = build_subset(ds, mk, eps_pr=eps)
                b = cluster_bootstrap_beta(s["w_gen"], s["p_gen"], 0.01, 0.50, n_boot=300, rng_seed=77)
                pr_sens[key][str(eps)][cn] = {
                    "beta": b["beta"], "ci_lo": b["ci_lo"], "ci_hi": b["ci_hi"], "n": b["n"],
                    "F_0.5w0": float(np.sum(s["w_gen"] < 0.5) / s["n_tot_modes"]),
                }
    summary["pr_sensitivity"] = pr_sens

    with open(os.path.join(DATA_DIR, "summary_analysis.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {os.path.join(DATA_DIR, 'summary_analysis.json')}")

    # ---- Figures ----
    make_figures(all_ds, all_subs)

def make_figures(all_ds, all_subs):
    colors = {"poly": "#2ca02c", "m2": "#ff7f0e", "minf": "#9467bd", "kalj": "#1f77b4"}
    labels = {"poly": r"IPL poly ($C^2$)", "m2": r"IPL $m=2$ ($\kappa=6$)", "minf": r"IPL $m=\infty$ ($\kappa=6$)", "kalj": r"KA-LJ ($C^2$)"}
    keys_main = [(k, k.split("_")[0]) for k in ["poly_N1500", "m2_N1500", "minf_N1500", "kalj_N1000"] if k in all_subs]
    if not keys_main:
        return
    wg = np.logspace(-1.5, 0.0, 80)

    # Fig 1: Factorial F_>(w) / (w/w0)^5 across models x {FB, EH_VP5+, SM}
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), sharex=True, sharey=False)
    for ax, (cn, title) in zip(axes, [("FB", "Fixed-box (FB)"), ("EH_VP5+", "EH-stable (VP, 5 shear)"), ("SM", "Shear-minimized (SM)")]):
        for k, m in keys_main:
            if cn not in all_subs[k]: continue
            s = all_subs[k][cn]
            Fv = cum_F(s["w_gen"], s["n_tot_modes"], wg)
            valid = Fv > 0
            ax.loglog(wg[valid], Fv[valid] / (wg[valid]**5), label=f"{labels[m]} (n={s['n_cfgs']})", color=colors[m], lw=1.8)
        # Guide slopes: beta=4 (flat), beta=3 (slope -1), beta=5 (slope +1), beta=6.5 (slope +2.5)
        xr = np.array([0.15, 0.55])
        ax.loglog(xr, 1.5e-3 * (xr/0.3)**0, 'k--', lw=1.0, alpha=0.6, label=r"$\omega^4$ (flat)")
        ax.loglog(xr, 1.5e-3 * (xr/0.3)**(-1), 'k:', lw=1.0, alpha=0.6, label=r"$\omega^3$")
        ax.loglog(xr, 1.5e-3 * (xr/0.3)**2.5, 'k-.', lw=1.0, alpha=0.6, label=r"$\omega^{6.5}$")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel(r"$\omega / \omega_0$")
        ax.set_xlim(0.05, 0.95)
        ax.grid(alpha=0.25, which="both")
    axes[0].set_ylabel(r"$\mathcal{F}_>(\omega)\, /\, (\omega/\omega_0)^5$")
    axes[0].legend(fontsize=7.5, loc="best")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_factorial_rescaled_F.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Raw F_>(w) and F_<(w) for FB vs SM across models
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharex=True)
    for k, m in keys_main:
        for cn, ls in [("FB", "-"), ("SM", "--")]:
            if cn not in all_subs[k]: continue
            s = all_subs[k][cn]
            Fv = cum_F(s["w_gen"], s["n_tot_modes"], wg)
            Ful = cum_F(s["w_ult"], s["n_tot_modes"], wg)
            axes[0].loglog(wg[Fv>0], Fv[Fv>0], ls=ls, color=colors[m], lw=1.6, label=f"{m} {cn}")
            axes[1].loglog(wg[Ful>0], Ful[Ful>0], ls=ls, color=colors[m], lw=1.6, label=f"{m} {cn}")
    axes[0].set_title(r"Genuine nonphononic $\mathcal{F}_>(\omega)$ ($PR > 2/N$)")
    axes[1].set_title(r"Ultralocal $\mathcal{F}_<(\omega)$ ($PR \leq 2/N$)")
    for ax in axes:
        ax.set_xlabel(r"$\omega / \omega_0$")
        ax.set_xlim(0.03, 0.95)
        ax.grid(alpha=0.25, which="both")
        ax.legend(fontsize=7.5, ncol=2)
    axes[0].set_ylabel(r"Cumulative DOS $\mathcal{F}(\omega)$")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_genuine_vs_ultralocal.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Pairwise stress p(|sigma_ij|) and shear coupling g_alpha^2 vs w/w0
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for k, m in keys_main:
        ds = all_ds[k]
        if ds["ps_tot"] > 0:
            edges = ds["ps_bins"]
            centers = np.sqrt(edges[:-1] * edges[1:])
            pdf = ds["ps_hist"] / (ds["ps_tot"] * np.diff(edges))
            mm = pdf > 0
            axes[0].loglog(centers[mm], pdf[mm], color=colors[m], lw=1.6, label=labels[m])
        if "FB" in all_subs[k]:
            s = all_subs[k]["FB"]
            w0_mean = float(np.mean(ds["cfg"][ds["cfg"][:, ds["col"]["stab"]]==0, ds["col"]["omega_0"]]))
            inv_w02 = 1.0 / (w0_mean * w0_mean)
            # Binned median dimensionless shear coupling g^2 / (2 V G omega_0^2) vs w/w0
            bins = np.linspace(0.05, 0.85, 11)
            bx, by = [], []
            for b0, b1 in zip(bins[:-1], bins[1:]):
                mm = (s["w_gen"] >= b0) & (s["w_gen"] < b1)
                if mm.sum() >= 10:
                    bx.append(0.5*(b0+b1)); by.append(np.median(s["gs_gen"][mm]) * inv_w02)
            axes[1].semilogy(bx, by, 'o-', color=colors[m], lw=1.5, label=f"{m} genuine")
            if len(s["w_ult"]) > 10:
                bxu, byu = [], []
                for b0, b1 in zip(bins[:-1], bins[1:]):
                    mm = (s["w_ult"] >= b0) & (s["w_ult"] < b1)
                    if mm.sum() >= 10:
                        bxu.append(0.5*(b0+b1)); byu.append(np.median(s["gs_ult"][mm]) * inv_w02)
                axes[1].semilogy(bxu, byu, 's--', color=colors[m], lw=1.2, alpha=0.75, label=f"{m} ultralocal")
    xr = np.logspace(-4.5, -1.5, 20)
    axes[0].loglog(xr, 0.08 * (xr/1e-3)**(-0.5), 'k--', lw=1.0, label=r"$\sigma^{-1/2}$ ($m=2$)")
    axes[0].loglog(xr, 0.08 * (xr/1e-3)**(-1.0), 'k:', lw=1.0, label=r"$\sigma^{-1}$ ($m=\infty$)")
    axes[0].set_title(r"Pairwise shear stress $p(|\sigma_{ij}|)$")
    axes[0].set_xlabel(r"$|\sigma_{ij}|$"); axes[0].set_ylabel(r"$p(|\sigma_{ij}|)$")
    axes[0].set_xlim(1e-8, 5e1); axes[0].grid(alpha=0.25, which="both"); axes[0].legend(fontsize=7.5)
    axes[1].set_title(r"Shear-strain coupling $g_\alpha^2 / (2VG\omega_0^2)$")
    axes[1].set_xlabel(r"$\omega / \omega_0$"); axes[1].set_ylabel(r"Median $g_\alpha^2 / (2VG\omega_0^2)$")
    axes[1].grid(alpha=0.25, which="both"); axes[1].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_stress_and_shear_coupling.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Window-dependence beta_MLE(w_max) for all 4 models x {FB, SM} + AQS True-branch fraction vs F_>(0.5 w0)
    from stats_tools import mle_powerlaw_window
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    wmax_list = [0.35, 0.40, 0.45, 0.50, 0.55, 0.65, 0.75]
    for k, m in keys_main:
        for cn, ls, mk in [("FB", "-", "o"), ("SM", "--", "s")]:
            if cn not in all_subs[k]: continue
            s = all_subs[k][cn]
            xs, ys, ylo, yhi = [], [], [], []
            for wm in wmax_list:
                b = cluster_bootstrap_beta(s["w_gen"], s["p_gen"], 0.01, wm, n_boot=200, rng_seed=55)
                if b["n"] >= 15 and np.isfinite(b["beta"]):
                    xs.append(wm); ys.append(b["beta"]); ylo.append(b["ci_lo"]); yhi.append(b["ci_hi"])
            axes[0].plot(xs, ys, ls=ls, marker=mk, ms=4, color=colors[m], lw=1.5, label=f"{m} {cn}")
            if cn == "SM":
                axes[0].fill_between(xs, ylo, yhi, color=colors[m], alpha=0.08)
    axes[0].axhline(4.0, color='k', ls='--', lw=1.0, alpha=0.7, label=r"$\beta=4$")
    axes[0].axhline(3.0, color='k', ls=':', lw=1.0, alpha=0.7, label=r"$\beta=3$")
    axes[0].axhline(6.5, color='k', ls='-.', lw=1.0, alpha=0.7, label=r"$\beta=6.5$")
    axes[0].set_title(r"Fitting-window sensitivity $\hat{\beta}_{\rm MLE}(0.01, \omega_{\max})$")
    axes[0].set_xlabel(r"$\omega_{\max} / \omega_0$"); axes[0].set_ylabel(r"$\hat{\beta}_{\rm MLE}$ (genuine, $PR>2/N$)")
    axes[0].set_ylim(2.4, 8.2); axes[0].grid(alpha=0.25); axes[0].legend(fontsize=6.8, ncol=2, loc="upper right")

    # Panel 2: AQS ST+PT & SF+PF fractions vs F_>(0.5 w0)
    f_vals, stpt_vals, sfpf_vals, names_m, cols_m = [], [], [], [], []
    for k, m in keys_main:
        ds = all_ds[k]
        col, cfg = ds["col"], ds["cfg"]
        am = (cfg[:, col["stab"]]==0) & (cfg[:, col["n_neg_H"]]==0) & (cfg[:, col["aqs_s_msd"]]>=0) & (cfg[:, col["aqs_p_msd"]]>=0)
        if am.sum() < 10: continue
        ST = am & (cfg[:, col["aqs_s_msd"]]<1e-6); PT = am & (cfg[:, col["aqs_p_msd"]]<1e-6)
        SF = am & (cfg[:, col["aqs_s_msd"]]>=1e-6); PF = am & (cfg[:, col["aqs_p_msd"]]>=1e-6)
        sfb = all_subs[k]["FB"]
        f_vals.append(np.sum(sfb["w_gen"] < 0.5) / sfb["n_tot_modes"] * 1e4)
        stpt_vals.append((ST & PT).sum() / am.sum())
        sfpf_vals.append((SF & PF).sum() / am.sum())
        names_m.append(m); cols_m.append(colors[m])
    if f_vals:
        for fv, sv, pv, nm, cl in zip(f_vals, stpt_vals, sfpf_vals, names_m, cols_m):
            axes[1].plot(fv, sv, 'o', ms=9, color=cl, label=f"{nm}: ST+PT")
            axes[1].plot(fv, pv, 's', ms=8, mfc='none', mew=1.8, color=cl, label=f"{nm}: SF+PF")
        axes[1].set_title("AQS branch fractions vs QLM density")
        axes[1].set_xlabel(r"$10^4\,\mathcal{F}_>(0.5\,\omega_0)$ (FB)")
        axes[1].set_ylabel("Fraction of FB configurations")
        axes[1].set_ylim(0, 0.72); axes[1].grid(alpha=0.25); axes[1].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_windows_and_aqs_branches.png"), dpi=160)
    plt.close(fig)
    print(f"Saved figures to {FIG_DIR}")

if __name__ == "__main__":
    main()
