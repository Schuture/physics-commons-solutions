"""
Consistent R=10 independent-seed ensemble verification & figure script across ALL 10
synthetic models (6 power-law/TPL models + 4 log-normal and Weibull models) for PC-007796.

1. Fixed-R (R=10) independent-seed ensemble physical FSS across N in {5k..320k} using
   distinct non-overlapping seed streams per (model, N, seed) and per-realization geometric
   means (and medians) of moment ratios <k^i>_r / <k^{i-1}>_r.
2. Consistent per-seed fitted Serafino subsample FSS at N=20k and N=320k (and N=160k for
   false-positive SSF benchmarks tpl_fixed_kc1500 and lognorm_wide):
   - Applies each seed's OWN fitted subsample exponent d_{sub,r}(20k) (not a theoretical
     1/(gamma+1) placeholder) to predict r43(320k) from r43(20k) using both N2/N1 and
     matching n2*/n1*, reporting across-seed geometric-mean error, median, IQR, and [min, max].
   - Reports across-seed mean +/- SD for d_sub(320k), dE_sub(320k), d_raw(320k), and S(320k)
     class counts across all 10 models.
3. Generates Figures 3 & 4:
   - fig3_collapse_showcase.png: Side-by-side subsample vs true physical collapse showcase.
   - fig4_five_domain_scaling.png: Five-domain scaling comparison across all 17 empirical families.
"""

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_fss
import run_theory_and_synthetic as rts

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

MODELS_ALL = [
    ("tpl_fixed_g15", 0.0, 1.5, 5),
    ("tpl_fixed_kc1500", 0.0, 1.5, 15),
    ("tpl_fixed_g07", 0.0, 0.7, 5),
    ("ba_m5", -0.5, 2.0, 10),
    ("cm_natural_g22", -1.0 / 2.2, 2.2, 6),
    ("cm_natural_g15", -0.5, 1.5, 5),
    ("lognorm_narrow", 0.0, None, None),
    ("lognorm_wide", 0.0, None, None),
    ("weibull_h06", 0.0, None, None),
    ("weibull_h03", 0.0, None, None),
]
NS_ALL = [5000, 10000, 20000, 40000, 80000, 160000, 320000]
R_FIXED = 10


def _summarize_rel_errs(errs):
    arr = np.asarray([e for e in errs if np.isfinite(e)], dtype=np.float64)
    if len(arr) == 0:
        return {"n_valid": 0}
    # Geometric-mean ratio error: exp(mean(log(1 + err))) - 1
    pos = np.maximum(1.0 + arr, 1e-12)
    gmean_err = float(np.exp(np.mean(np.log(pos))) - 1.0)
    q25, med, q75 = [float(x) for x in np.percentile(arr, [25.0, 50.0, 75.0])]
    return {
        "n_valid": int(len(arr)),
        "n_positive": int(np.sum(arr > 0.0)),
        "n_negative": int(np.sum(arr < 0.0)),
        "gmean_rel_err": gmean_err,
        "median_rel_err": med,
        "iqr_rel_err": [q25, q75],
        "minmax_rel_err": [float(np.min(arr)), float(np.max(arr))],
        "mean_rel_err": float(np.mean(arr)),
        "std_rel_err": float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0,
    }


def _summarize_vals(vals):
    arr = np.asarray([v for v in vals if np.isfinite(v)], dtype=np.float64)
    if len(arr) == 0:
        return {"n_valid": 0, "mean": float("nan"), "std": float("nan"), "median": float("nan"),
                "iqr": [float("nan"), float("nan")], "minmax": [float("nan"), float("nan")]}
    q25, med, q75 = [float(x) for x in np.percentile(arr, [25.0, 50.0, 75.0])]
    return {
        "n_valid": int(len(arr)),
        "mean": float(np.mean(arr)),
        "std": float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0,
        "median": med,
        "iqr": [q25, q75],
        "minmax": [float(np.min(arr)), float(np.max(arr))],
    }


def _run_one_model(args):
    m_idx, m_name, d_th, g_th, km_hint = args
    t0 = time.time()
    R = R_FIXED
    Ns = NS_ALL

    # Pass 1: Generate degrees across all (idx_n, r) and run subsample FSS at N=20k, N=320k
    # (and N=160k for SSF false-positive showcase models). Keeping only degree arrays in memory.
    degs_by_n = {N: [] for N in Ns}
    sub_20k_list = []
    sub_20k_csn_list = []
    sub_160k_list = []
    sub_320k_list = []

    for idx_n, N in enumerate(Ns):
        for r in range(R):
            seed = 100000 * (m_idx + 1) + 997 * idx_n + 17 * r + 3
            A = rts.generate_model_graph(m_name, N, seed=seed)
            deg = np.diff(A.indptr).astype(np.int64)
            degs_by_n[N].append(deg)

            if N == 20000:
                csn = core_fss.fit_csn_powerlaw(deg)
                km_u = km_hint if km_hint is not None else int(csn["kmin"])
                sub = core_fss.run_subsample_fss(
                    A, km_u, float(csn["gamma"]), protocol="induced",
                    n_ens_collapse=50, n_ens_moments=30, n_q_moments=16,
                    seed=20000 + 100 * m_idx + r,
                )
                sub_20k_list.append({
                    "r": r, "N": int(len(deg)), "kmin": int(km_u),
                    "kmin_csn": int(csn["kmin"]), "gamma_csn": float(csn["gamma"]),
                    "d_pruned": float(sub["d_pruned"]), "d_pruned_err": float(sub["d_pruned_err"]),
                    "dE_pruned": float(sub["dE_pruned"]), "Z_ddE": float(sub["Z_ddE_pruned"]),
                    "d_raw": float(sub["d_raw"]), "theory_d": float(sub["theory_d_pruned"]),
                    "S_pruned": float(sub["S_pruned"]), "serafino_class": sub["serafino_class"],
                    "feasible": bool(sub["feasible"]),
                })
                # Pure-CSN-kmin sensitivity check for models that used a fixed kmin_hint
                if km_hint is not None:
                    if int(csn["kmin"]) == km_u:
                        sub_20k_csn_list.append({"kmin": int(km_u), "d_pruned": float(sub["d_pruned"])})
                    else:
                        sub_c = core_fss.run_subsample_fss(
                            A, int(csn["kmin"]), float(csn["gamma"]), protocol="induced",
                            n_ens_collapse=20, n_ens_moments=20, n_q_moments=12,
                            seed=40000 + 100 * m_idx + r,
                        )
                        sub_20k_csn_list.append({"kmin": int(csn["kmin"]), "d_pruned": float(sub_c["d_pruned"])})
            elif N == 160000 and m_name in ("tpl_fixed_kc1500", "lognorm_wide"):
                csn = core_fss.fit_csn_powerlaw(deg)
                km_u = km_hint if km_hint is not None else int(csn["kmin"])
                sub = core_fss.run_subsample_fss(
                    A, km_u, float(csn["gamma"]), protocol="induced",
                    n_ens_collapse=50, n_ens_moments=15, n_q_moments=12,
                    seed=25000 + 100 * m_idx + r,
                )
                sub_160k_list.append({
                    "r": r, "N": int(len(deg)), "kmin": int(km_u),
                    "gamma_csn": float(csn["gamma"]),
                    "d_pruned": float(sub["d_pruned"]), "dE_pruned": float(sub["dE_pruned"]),
                    "Z_ddE": float(sub["Z_ddE_pruned"]),
                    "d_raw": float(sub["d_raw"]), "theory_d": float(sub["theory_d_pruned"]),
                    "S_pruned": float(sub["S_pruned"]), "serafino_class": sub["serafino_class"],
                    "feasible": bool(sub["feasible"]),
                })
            elif N == 320000:
                csn = core_fss.fit_csn_powerlaw(deg)
                km_u = km_hint if km_hint is not None else int(csn["kmin"])
                sub = core_fss.run_subsample_fss(
                    A, km_u, float(csn["gamma"]), protocol="induced",
                    n_ens_collapse=30, n_ens_moments=15, n_q_moments=12,
                    seed=30000 + 100 * m_idx + r,
                )
                sub_320k_list.append({
                    "r": r, "N": int(len(deg)), "kmin": int(km_u),
                    "kmin_csn": int(csn["kmin"]), "gamma_csn": float(csn["gamma"]),
                    "d_pruned": float(sub["d_pruned"]), "d_pruned_err": float(sub["d_pruned_err"]),
                    "dE_pruned": float(sub["dE_pruned"]), "Z_ddE": float(sub["Z_ddE_pruned"]),
                    "d_raw": float(sub["d_raw"]), "theory_d": float(sub["theory_d_pruned"]),
                    "S_pruned": float(sub["S_pruned"]), "serafino_class": sub["serafino_class"],
                    "feasible": bool(sub["feasible"]),
                })

    # Determine physical FSS (g_ref, km_phys): exact theory/hint for PL/TPL,
    # median CSN gamma at 320k and feasible median CSN kmin at 20k for log-normal & Weibull.
    if g_th is not None and km_hint is not None:
        g_ref = float(g_th)
        km_phys = int(km_hint)
    else:
        g_ref = float(np.median([s["gamma_csn"] for s in sub_320k_list]))
        km_cand = int(np.median([s["kmin_csn"] for s in sub_20k_list]))
        # Ensure every seed at N=5k has >= 10 nodes with k >= km_phys
        while km_cand > 5 and any(int(np.sum(d >= km_cand)) < 10 for d in degs_by_n[5000]):
            km_cand = max(5, int(km_cand * 0.8))
        km_phys = int(km_cand)

    # Pass 2: Ensemble physical FSS across N = 5k..320k
    m_orders = [g_ref + 1.5, g_ref + 2.5, g_ref + 3.5, g_ref + 5.5]
    ratios_gmean = {f"i={m:.2f}": [] for m in m_orders}
    ratios_med = {f"i={m:.2f}": [] for m in m_orders}
    per_seed_ratios = [{f"i={m:.2f}": [] for m in m_orders} for _ in range(R)]
    kmax_gmeans = []
    r43_gmeans = []
    r43_meds = []
    curves = []

    for N in Ns:
        kmaxs = []
        r43_reps = []
        m_reps = {f"i={m:.2f}": [] for m in m_orders}
        pooled_for_ccdf = []
        for r in range(R):
            deg = degs_by_n[N][r]
            kmaxs.append(float(np.max(deg)))
            tl = deg[deg >= km_phys].astype(np.float64)
            if len(tl) >= 2:
                r43_reps.append(float(np.mean(tl ** 4) / np.mean(tl ** 3)))
                for m in m_orders:
                    val = float(np.mean(tl ** m) / np.mean(tl ** (m - 1.0)))
                    m_reps[f"i={m:.2f}"].append(val)
                    per_seed_ratios[r][f"i={m:.2f}"].append(val)
                if N in (10000, 40000, 160000, 320000):
                    pooled_for_ccdf.append(tl.astype(np.int64))
            else:
                for m in m_orders:
                    per_seed_ratios[r][f"i={m:.2f}"].append(float("nan"))

        kmax_gmeans.append(float(np.exp(np.mean(np.log(kmaxs)))))
        r43_gmeans.append(float(np.exp(np.mean(np.log(r43_reps)))))
        r43_meds.append(float(np.median(r43_reps)))
        for m in m_orders:
            key = f"i={m:.2f}"
            ratios_gmean[key].append(float(np.exp(np.mean(np.log(m_reps[key])))))
            ratios_med[key].append(float(np.median(m_reps[key])))
        if N in (10000, 40000, 160000, 320000) and pooled_for_ccdf:
            ks_u, Ps, dPs, _ = core_fss.ccdf_with_poisson_err(np.concatenate(pooled_for_ccdf), n_realizations=R)
            curves.append({"size": float(N), "k": ks_u, "P": Ps, "dP": dPs})

    d_160, d_160_e, _ = core_fss.moment_ratio_exponents(Ns[:-1], {k: v[:-1] for k, v in ratios_gmean.items()})
    d_320, d_320_e, _ = core_fss.moment_ratio_exponents(Ns, ratios_gmean)
    d_40_320, d_40_320_e, _ = core_fss.moment_ratio_exponents(Ns[3:], {k: v[3:] for k, v in ratios_gmean.items()})
    d_320_med, _, _ = core_fss.moment_ratio_exponents(Ns, ratios_med)
    d_kmax_reg = stats.linregress(np.log(Ns), np.log(kmax_gmeans))
    d_kmax = -float(d_kmax_reg.slope)
    d_kmax_e = float(d_kmax_reg.stderr)
    rmse_col = core_fss.collapse_log10_rmse(curves, g_ref, d_320)

    # Per-seed physical slopes (to also record across-seed SD/IQR of d_phys)
    d_phys_per_seed = []
    for r in range(R):
        dr, _, _ = core_fss.moment_ratio_exponents(Ns, per_seed_ratios[r])
        d_phys_per_seed.append(float(dr))

    # Pass 3: Consistent per-seed OOS 20k -> 320k using each seed's FITTED d_sub(20k)
    per_seed_oos = []
    errs_N, errs_nstar, errs_static, errs_r32_N, errs_r32_nstar = [], [], [], [], []
    errs_N_pass_strict, errs_nstar_pass_strict = [], []
    errs_N_pass_S3, errs_nstar_pass_S3 = [], []
    errs_nstar_fail_strict = []
    obs_r43_rats = []
    for r in range(R):
        s20 = sub_20k_list[r]
        d20 = degs_by_n[20000][r]
        d320 = degs_by_n[320000][r]
        km_oos = s20["kmin"]
        t1 = d20[d20 >= km_oos].astype(np.float64)
        t2 = d320[d320 >= km_oos].astype(np.float64)
        r43_1 = float(np.mean(t1 ** 4) / np.mean(t1 ** 3))
        r43_2 = float(np.mean(t2 ** 4) / np.mean(t2 ** 3))
        r32_1 = float(np.mean(t1 ** 3) / np.mean(t1 ** 2))
        r32_2 = float(np.mean(t2 ** 3) / np.mean(t2 ** 2))
        obs_rat_43 = r43_2 / r43_1
        obs_rat_32 = r32_2 / r32_1
        N_rat = float(len(d320) / len(d20))
        ns_rat = float(len(t2) / len(t1))
        d_fit = s20["d_pruned"]
        pred_N = N_rat ** (-d_fit)
        pred_ns = ns_rat ** (-d_fit)
        eN = (pred_N - obs_rat_43) / obs_rat_43
        eNS = (pred_ns - obs_rat_43) / obs_rat_43
        eStat = (1.0 - obs_rat_43) / obs_rat_43
        eN_32 = (pred_N - obs_rat_32) / obs_rat_32
        eNS_32 = (pred_ns - obs_rat_32) / obs_rat_32
        pass_strict_20 = s20["serafino_class"] in ("SSF", "WSF")
        pass_S3_20 = bool(s20["feasible"] and np.isfinite(s20["S_pruned"]) and s20["S_pruned"] <= 3.0)
        obs_r43_rats.append(obs_rat_43)
        errs_N.append(eN)
        errs_nstar.append(eNS)
        errs_static.append(eStat)
        errs_r32_N.append(eN_32)
        errs_r32_nstar.append(eNS_32)
        if pass_strict_20:
            errs_N_pass_strict.append(eN)
            errs_nstar_pass_strict.append(eNS)
        else:
            errs_nstar_fail_strict.append(eNS)
        if pass_S3_20:
            errs_N_pass_S3.append(eN)
            errs_nstar_pass_S3.append(eNS)
        per_seed_oos.append({
            "r": r, "kmin_oos": int(km_oos), "d_sub_20k": float(d_fit),
            "feasible_20k": bool(s20["feasible"]),
            "S_20k": float(s20["S_pruned"]),
            "Z_ddE_20k": float(s20["Z_ddE"]),
            "serafino_class_20k": str(s20["serafino_class"]),
            "pass_strict_20k": bool(pass_strict_20),
            "pass_S3_20k": bool(pass_S3_20),
            "N_ratio": N_rat, "nstar_ratio": ns_rat,
            "r43_20k": r43_1, "r43_320k": r43_2, "obs_r43_ratio": obs_rat_43,
            "pred_factor_N": float(pred_N), "pred_factor_nstar": float(pred_ns),
            "rel_err_N": float(eN), "rel_err_nstar": float(eNS), "rel_err_static": float(eStat),
            "obs_r32_ratio": obs_rat_32, "rel_err_r32_N": float(eN_32), "rel_err_r32_nstar": float(eNS_32),
        })

    # Reference comparison with theoretical -1/(g_th + 1) when g_th is known
    obs_r43_rat_gmean = r43_gmeans[6] / r43_gmeans[2]
    theory_pred_16x = (16.0 ** (1.0 / (g_th + 1.0))) if g_th is not None else None
    theory_ens_rel_err = ((theory_pred_16x - obs_r43_rat_gmean) / obs_r43_rat_gmean) if theory_pred_16x is not None else None

    def _class_counts(sub_list):
        c = {"SSF": 0, "WSF": 0, "NSF": 0}
        for s in sub_list:
            c[s["serafino_class"]] = c.get(s["serafino_class"], 0) + 1
        return c

    sub_320_summary = {
        "d_sub": _summarize_vals([s["d_pruned"] for s in sub_320k_list]),
        "dE_sub": _summarize_vals([s["dE_pruned"] for s in sub_320k_list]),
        "Z_ddE": _summarize_vals([s["Z_ddE"] for s in sub_320k_list]),
        "d_raw": _summarize_vals([s["d_raw"] for s in sub_320k_list]),
        "theory_d": _summarize_vals([s["theory_d"] for s in sub_320k_list]),
        "gamma_csn": _summarize_vals([s["gamma_csn"] for s in sub_320k_list]),
        "S_sub": _summarize_vals([s["S_pruned"] for s in sub_320k_list]),
        "n_feasible": int(sum(1 for s in sub_320k_list if s["feasible"])),
        "class_counts": _class_counts(sub_320k_list),
    }
    sub_20_summary = {
        "d_sub": _summarize_vals([s["d_pruned"] for s in sub_20k_list]),
        "dE_sub": _summarize_vals([s["dE_pruned"] for s in sub_20k_list]),
        "Z_ddE": _summarize_vals([s["Z_ddE"] for s in sub_20k_list]),
        "S_sub": _summarize_vals([s["S_pruned"] for s in sub_20k_list]),
        "gamma_csn": _summarize_vals([s["gamma_csn"] for s in sub_20k_list]),
        "kmin": _summarize_vals([s["kmin"] for s in sub_20k_list]),
        "n_feasible": int(sum(1 for s in sub_20k_list if s["feasible"])),
        "n_pass_strict": int(sum(1 for s in sub_20k_list if s["serafino_class"] in ("SSF", "WSF"))),
        "n_pass_S3": int(sum(1 for s in sub_20k_list if s["feasible"] and np.isfinite(s["S_pruned"]) and s["S_pruned"] <= 3.0)),
        "class_counts": _class_counts(sub_20k_list),
    }
    sub_160_summary = None
    if sub_160k_list:
        sub_160_summary = {
            "d_sub": _summarize_vals([s["d_pruned"] for s in sub_160k_list]),
            "S_sub": _summarize_vals([s["S_pruned"] for s in sub_160k_list]),
            "Z_ddE": _summarize_vals([s["Z_ddE"] for s in sub_160k_list]),
            "n_feasible": int(sum(1 for s in sub_160k_list if s["feasible"])),
            "class_counts": _class_counts(sub_160k_list),
        }

    oos_csn_nstar_sum = None
    if sub_20k_csn_list:
        errs_csn = []
        for r in range(R):
            km_c = sub_20k_csn_list[r]["kmin"]
            d_c = sub_20k_csn_list[r]["d_pruned"]
            d20 = degs_by_n[20000][r]
            d320 = degs_by_n[320000][r]
            t1c = d20[d20 >= km_c].astype(np.float64)
            t2c = d320[d320 >= km_c].astype(np.float64)
            obs_c = (np.mean(t2c ** 4) / np.mean(t2c ** 3)) / (np.mean(t1c ** 4) / np.mean(t1c ** 3))
            pred_c = (len(t2c) / float(len(t1c))) ** (-d_c)
            errs_csn.append(float((pred_c - obs_c) / obs_c))
        oos_csn_nstar_sum = _summarize_rel_errs(errs_csn)
        oos_csn_nstar_sum["kmin_csn_summary"] = _summarize_vals([s["kmin"] for s in sub_20k_csn_list])
        oos_csn_nstar_sum["d_sub_csn_summary"] = _summarize_vals([s["d_pruned"] for s in sub_20k_csn_list])

    oos_N_sum = _summarize_rel_errs(errs_N)
    oos_nstar_sum = _summarize_rel_errs(errs_nstar)
    oos_stat_sum = _summarize_rel_errs(errs_static)
    oos_r32_nstar_sum = _summarize_rel_errs(errs_r32_nstar)
    oos_pass_strict_nstar_sum = _summarize_rel_errs(errs_nstar_pass_strict)
    oos_pass_strict_N_sum = _summarize_rel_errs(errs_N_pass_strict)
    oos_pass_S3_nstar_sum = _summarize_rel_errs(errs_nstar_pass_S3)
    oos_pass_S3_N_sum = _summarize_rel_errs(errs_N_pass_S3)
    oos_fail_strict_nstar_sum = _summarize_rel_errs(errs_nstar_fail_strict)

    # Single-snapshot B=2000 vertex-bootstrap detection power & coverage calibration on strict-passing 20k seeds
    single_snap_boot = None
    if oos_pass_strict_nstar_sum.get("n_valid", 0) > 0:
        pop_gm = oos_pass_strict_nstar_sum["gmean_rel_err"]
        n_excl0_boot, n_cov_boot = 0, 0
        widths_b, w1_b, w2_b = [], [], []
        for r in range(R):
            s20 = sub_20k_list[r]
            if s20["serafino_class"] not in ("SSF", "WSF"):
                continue
            sub_proxy = {
                "gamma_fss": s20["gamma_csn"],
                "gamma_mle": s20["gamma_csn"],
                "d_pruned": s20["d_pruned"],
                "d_pruned_err": s20["d_pruned_err"],
                "d_raw": s20["d_raw"],
                "d_raw_err": 0.0,
            }
            oos_b = core_fss.out_of_sample_tail_prediction(
                degs_by_n[20000][r], sub_proxy, degs_by_n[320000][r],
                s20["kmin"], boot_B=2000, boot_seed=12345 + r,
            )
            sNS_b = oos_b["serafino_pruned_using_nstar"]
            ci_b = sNS_b["rel_err_r43_ci95"]
            if sNS_b["ci95_excludes_zero"]:
                n_excl0_boot += 1
            if ci_b[0] <= pop_gm <= ci_b[1]:
                n_cov_boot += 1
            widths_b.append(float(ci_b[1] - ci_b[0]))
            w1_b.append(float(oos_b["top1_hub_weight_k4_small"]))
            w2_b.append(float(oos_b["top1_hub_weight_k4_large"]))
        single_snap_boot = {
            "n_pass_strict_20k": int(oos_pass_strict_nstar_sum["n_valid"]),
            "n_ci95_excludes_zero": int(n_excl0_boot),
            "n_ci95_covers_pop_gmean": int(n_cov_boot),
            "median_ci95_width": float(np.median(widths_b)),
            "median_top1_w1": float(np.median(w1_b)),
            "median_top1_w2": float(np.median(w2_b)),
        }

    out = {
        "R_fixed": R,
        "theory_d_phys": d_th,
        "theory_gamma": g_th,
        "gamma_ref_phys": g_ref,
        "kmin_phys": km_phys,
        "d_phys_ens_to_160k": d_160, "d_phys_ens_to_160k_err": d_160_e,
        "d_phys_ens_to_320k": d_320, "d_phys_ens_to_320k_err": d_320_e,
        "d_phys_ens_40k_to_320k": d_40_320, "d_phys_ens_40k_to_320k_err": d_40_320_e,
        "d_phys_ens_med_to_320k": d_320_med,
        "d_phys_per_seed_summary": _summarize_vals(d_phys_per_seed),
        "d_kmax_ens_to_320k": d_kmax, "d_kmax_ens_to_320k_err": d_kmax_e,
        "rmse_phys_ens": rmse_col,
        "obs_r43_320k_over_20k_gmean": obs_r43_rat_gmean,
        "obs_r43_320k_over_20k_per_seed": _summarize_vals(obs_r43_rats),
        "theory_pred_r43_16x": theory_pred_16x,
        "theory_ens_rel_err": theory_ens_rel_err,
        "oos_fitted_using_N": oos_N_sum,
        "oos_fitted_using_nstar": oos_nstar_sum,
        "oos_passing_strict_using_nstar": oos_pass_strict_nstar_sum,
        "oos_passing_strict_using_N": oos_pass_strict_N_sum,
        "oos_passing_S3_using_nstar": oos_pass_S3_nstar_sum,
        "oos_passing_S3_using_N": oos_pass_S3_N_sum,
        "oos_failing_strict_using_nstar": oos_fail_strict_nstar_sum,
        "single_snap_boot_passing_20k": single_snap_boot,
        "oos_csn_kmin_using_nstar": oos_csn_nstar_sum,
        "oos_static_d0": oos_stat_sum,
        "oos_r32_fitted_using_nstar": oos_r32_nstar_sum,
        "sub_20k_summary": sub_20_summary,
        "sub_160k_summary": sub_160_summary,
        "sub_320k_summary": sub_320_summary,
        "per_seed_oos": per_seed_oos,
        "kmax_gmeans": kmax_gmeans,
        "r43_gmeans": r43_gmeans,
        "r43_meds": r43_meds,
    }

    iqr_ns = oos_nstar_sum["iqr_rel_err"]
    print(f"ENS(R={R}) {m_name:16s} | phys 320k={d_320:+.3f}+-{d_320_e:.3f} (40-320k={d_40_320:+.3f}) | "
          f"d_sub320={sub_320_summary['d_sub']['mean']:+.3f}+-{sub_320_summary['d_sub']['std']:.3f} "
          f"cls={sub_320_summary['class_counts']} | "
          f"OOS(fit,n*) gmean={oos_nstar_sum['gmean_rel_err']:+.1%} med={oos_nstar_sum['median_rel_err']:+.1%} "
          f"IQR=[{iqr_ns[0]:+.1%},{iqr_ns[1]:+.1%}] ({time.time()-t0:.1f}s)", flush=True)
    return m_name, out


def run_ensemble_physical_convergence():
    tasks = [(i, m, d, g, km) for i, (m, d, g, km) in enumerate(MODELS_ALL)]
    ens_out = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for m_name, res in ex.map(_run_one_model, tasks):
            ens_out[m_name] = res
    return ens_out


def make_showcase_figures():
    emp = json.load(open(os.path.join(RES_DIR, "empirical_analysis.json")))
    manifest = json.load(open(os.path.join(DATA_DIR, "manifest.json")))

    # --- FIGURE 3: 2x4 Side-by-Side Subsample Collapse vs Physical Collapse Showcase ---
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 7.2))
    colors = ["#d62728", "#ff7f0e", "#2ca02c", "#1f77b4"]

    # Col 0: Synthetic Fixed-cutoff TPL Kc=1500
    A_tpl = rts.generate_model_graph("tpl_fixed_kc1500", 80000, seed=777)
    sub_tpl = core_fss.run_subsample_fss(A_tpl, 15, 1.5, protocol="induced", n_ens_collapse=60, n_ens_moments=20, n_q_moments=12, seed=777)
    ax_top, ax_bot = axes[0, 0], axes[1, 0]
    for ci, c in enumerate(sub_tpl["curves_pruned_N"]):
        x = c["k"] * (c["size"] ** sub_tpl["d_pruned"])
        y = c["P"] * (c["k"] ** sub_tpl["gamma_fss"])
        ax_top.plot(x, y, ".", ms=3.5, color=colors[ci], label=f"q={c['q']:.2f} ($n^*$={int(c['size'])})")
    ax_top.set_xscale("log"); ax_top.set_yscale("log")
    ax_top.set_title(f"Fixed-cutoff TPL ($K_c=1500$)\nSubsample: $d_{{\\rm sub}}={sub_tpl['d_pruned']:.2f}, S={sub_tpl['S_pruned']:.2f}$ [{sub_tpl['serafino_class']}]", fontsize=9)
    ax_top.set_xlabel(r"$k (n^*)^{d_{\rm sub}}$"); ax_top.set_ylabel(r"$P^*(k)\,k^{\gamma}$")
    ax_top.legend(fontsize=6.5, loc="lower left"); ax_top.grid(True, alpha=0.3)

    # Bottom Col 0: True physical growth of Fixed-cutoff TPL across N=10k, 40k, 160k, 320k
    for ci, N_sz in enumerate([10000, 40000, 160000, 320000]):
        A_n = rts.generate_model_graph("tpl_fixed_kc1500", N_sz, seed=800 + ci)
        dg = np.diff(A_n.indptr)
        tl = dg[dg >= 15]
        ku, Pu, _, _ = core_fss.ccdf_with_poisson_err(tl, 1)
        ax_bot.plot(ku * (N_sz ** 0.0), Pu * (ku ** 1.5), ".", ms=3.5, color=colors[ci], label=f"N={N_sz//1000}k")
    ax_bot.set_xscale("log"); ax_bot.set_yscale("log")
    ax_bot.set_title("Physical growth ($N=10\\mathrm{k}\\to 320\\mathrm{k}$)\nTrue $d_{\\rm phys}=0.00$ (fixed cutoff)", fontsize=9)
    ax_bot.set_xlabel(r"$k N^{0} = k$"); ax_bot.set_ylabel(r"$P(k,N)\,k^{\gamma}$")
    ax_bot.legend(fontsize=6.5, loc="lower left"); ax_bot.grid(True, alpha=0.3)

    # Cols 1, 2, 3: Real empirical families (debian_deps, sx_askubuntu, china_transit)
    emp_cols = [
        ("debian_deps", "Debian Dependencies (Tech.)"),
        ("sx_askubuntu", "AskUbuntu Q&A (Info.)"),
        ("china_transit", "China Bus Transit (Transp.)"),
    ]
    for col_i, (fid, title_str) in enumerate(emp_cols, start=1):
        ax_top, ax_bot = axes[0, col_i], axes[1, col_i]
        meta = manifest[fid]
        fres = emp[fid]
        pf = fres["phys_fss"]
        ls = fres["latest_subsample"]
        deg_npz = np.load(os.path.join(DATA_DIR, f"{fid}_degrees.npz"))
        edge_npz = np.load(os.path.join(DATA_DIR, f"{fid}_edges.npz"))

        s_idx = ls["idx"]
        u = edge_npz[f"u_{s_idx}"]
        v = edge_npz[f"v_{s_idx}"]
        dg_s = deg_npz[f"deg_{s_idx}"]
        from scipy.sparse import csr_matrix
        rows = np.concatenate([u.astype(np.int64), v.astype(np.int64)])
        cols = np.concatenate([v.astype(np.int64), u.astype(np.int64)])
        A_s = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(len(dg_s), len(dg_s)))
        km_plot = pf["kmin_fixed"] if fid == "china_transit" else ls["kmin"]
        sub_p = core_fss.run_subsample_fss(A_s, km_plot, ls["gamma_mle"], protocol="induced",
                                           n_ens_collapse=50, n_ens_moments=20, n_q_moments=10, seed=42)
        g_plot = sub_p["gamma_fss"] if np.isfinite(sub_p["gamma_fss"]) else ls["gamma_mle"]
        d_plot = sub_p["d_pruned"]
        for ci, c in enumerate(sub_p["curves_pruned_N"]):
            x = c["k"] * (c["size"] ** d_plot)
            y = c["P"] * (c["k"] ** g_plot)
            ax_top.plot(x, y, ".", ms=3.5, color=colors[ci], label=f"q={c['q']:.2f}")
        ax_top.set_xscale("log"); ax_top.set_yscale("log")
        ax_top.set_title(f"{title_str}\nSubsample: $d_{{\\rm sub}}={d_plot:.2f}$ ($-1/(\\gamma+1)={ls['theory_d_pruned']:.2f}$)", fontsize=9)
        ax_top.set_xlabel(r"$k (n^*)^{d_{\rm sub}}$")
        ax_top.legend(fontsize=6.5, loc="lower left"); ax_top.grid(True, alpha=0.3)

        km_f = pf["kmin_fixed"]
        valid_snaps = [sm for sm in meta["snapshots"] if np.sum(deg_npz[f"deg_{sm['idx']}"] >= km_f) >= 20]
        pick = np.unique(np.linspace(0, len(valid_snaps) - 1, 4).astype(int))
        g_p = pf["gamma_phys_fixed"] if np.isfinite(pf["gamma_phys_fixed"]) else pf["gamma_ref"]
        d_p = pf["d_phys"]
        for ci, pi in enumerate(pick):
            sm = valid_snaps[pi]
            tl = deg_npz[f"deg_{sm['idx']}"]
            tl = tl[tl >= km_f]
            ku, Pu, _, _ = core_fss.ccdf_with_poisson_err(tl, 1)
            x = ku * (sm["N"] ** d_p)
            y = Pu * (ku ** g_p)
            ax_bot.plot(x, y, ".", ms=3.5, color=colors[ci], label=f"N={sm['N']:,}")
        ax_bot.set_xscale("log"); ax_bot.set_yscale("log")
        ax_bot.set_title(f"Physical: $d_{{\\rm phys}}={d_p:.2f}\\pm{pf['d_phys_err']:.2f}$, rmse={pf['rmse_phys_fixed']:.3f}", fontsize=9)
        ax_bot.set_xlabel(r"$k N^{d_{\rm phys}}$")
        ax_bot.legend(fontsize=6.5, loc="lower left"); ax_bot.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_collapse_showcase.png"), dpi=180)
    plt.close()

    # --- FIGURE 4: 5-Domain Empirical Scaling Overview (d_phys, d_norm, d_sub side by side) ---
    domain_order = ["Technological", "Informational", "Social", "Biological", "Transportation"]
    sorted_fams = sorted(emp.values(), key=lambda x: (domain_order.index(x["domain"]), x["family_id"]))
    fig, ax = plt.subplots(figsize=(12.0, 5.5))
    x = np.arange(len(sorted_fams))
    w = 0.27
    dp_vals = [-f["phys_fss"]["d_phys"] for f in sorted_fams]
    dp_errs = [f["phys_fss"]["d_phys_err"] for f in sorted_fams]
    dn_vals = [-f["phys_fss"]["d_norm"] for f in sorted_fams]
    ds_vals = [-(f["latest_subsample"]["d_pruned"] if f["latest_subsample"] else np.nan) for f in sorted_fams]

    ax.bar(x - w, dp_vals, width=w, yerr=dp_errs, capsize=2, label=r"True physical growth $-d_{\rm phys}$", color="#1f77b4")
    ax.bar(x, dn_vals, width=w, label=r"Densification-controlled $-d_{\rm norm}$ ($k/\langle k\rangle$)", color="#2ca02c")
    ax.bar(x + w, ds_vals, width=w, label=r"Serafino subsample $-d_{\rm sub} \approx (\gamma+1)^{-1}$", color="#d62728")
    ax.axhline(0.0, color="black", lw=1.0)
    prev_dom = sorted_fams[0]["domain"]
    start_i = 0
    for i, f in enumerate(sorted_fams + [{"domain": "END"}]):
        if f["domain"] != prev_dom:
            if i < len(sorted_fams):
                ax.axvline(i - 0.5, color="gray", ls="--", lw=1.0, alpha=0.7)
            mid = 0.5 * (start_i + i - 1)
            ax.text(mid, ax.get_ylim()[1] * 0.94 if ax.get_ylim()[1] > 1.5 else 1.65, prev_dom,
                    ha="center", va="top", fontsize=9, fontweight="bold")
            prev_dom = f["domain"]
            start_i = i
    ax.set_xticks(x)
    ax.set_xticklabels([f["family_id"] for f in sorted_fams], rotation=38, ha="right", fontsize=8.5)
    ax.set_ylabel(r"Cutoff growth exponent $-d$ ($k_c \propto N^{-d}$)")
    ax.set_title("Protocol-robust 5-domain classification: Physical cutoff growth vs. densification control vs. Serafino subsampling")
    ax.set_ylim(-0.9, 1.85)
    ax.legend(fontsize=8.5, loc="lower left")
    ax.grid(True, axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig4_five_domain_scaling.png"), dpi=180)
    plt.close()
    print("Saved Figures 3 & 4 cleanly.")


def main():
    t0 = time.time()
    ens = run_ensemble_physical_convergence()
    out_path = os.path.join(RES_DIR, "ensemble_physical_convergence.json")
    with open(out_path, "w") as f:
        json.dump(ens, f, indent=2)
    print(f"Saved {out_path} ({len(ens)} models) in {time.time()-t0:.1f}s", flush=True)
    make_showcase_figures()


if __name__ == "__main__":
    main()
