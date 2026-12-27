#!/usr/bin/env python3
"""Exact O(K^2) dynamic program for the coupled two-tip shear-band arrest
distribution P(l_b) and runaway probability P_run(l_0, dSigma), plus
comparison against 1d_straight. Other geometries are controls, not DP predictions.
"""
import os
import json
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np
from scipy.special import erf, gamma as sp_gamma


import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theory_check import eshelby_kernel


def build_tip_tau_and_slip(L, mode="picard", beta=1.0, w=1, max_lb=None):
    """Return tau[lb] (tip stress at r=1 for dSigma=1) and slip_sum[lb] (in G units)."""
    if max_lb is None:
        max_lb = L // 2
    G, sf, _ = eshelby_kernel(L, mode=mode, beta=beta)
    tau = np.zeros(max_lb + 2)
    slip_sum = np.zeros(max_lb + 2)
    y0 = w // 2
    for lb in range(1, max_lb + 1):
        # Solve A gp = 1 where A = -G_band (small enough for direct solve if w=1)
        px = np.arange(lb)
        if w == 1:
            M = -G[(px[:, None] - px[None, :]) % L, 0]
            gp = np.linalg.solve(M, np.ones(lb))
            tau[lb] = float(G[(lb - px) % L, 0] @ gp)
            slip_sum[lb] = float(gp.sum())
        else:
            pts_x = np.tile(px, w)
            pts_y = np.repeat(np.arange(w), lb)
            M = -G[(pts_x[:, None] - pts_x[None, :]) % L, (pts_y[:, None] - pts_y[None, :]) % L]
            gp = np.linalg.solve(M, np.ones(lb * w))
            tau[lb] = float(G[(lb - pts_x) % L, (y0 - pts_y) % L] @ gp)
            slip_sum[lb] = float(gp.sum())
    return tau, slip_sum, sf


def cdf_dist(x, dist, p1, p2):
    x = np.asarray(x, dtype=np.float64)
    if dist == "uniform":
        lo = max(0.0, p1 - p2)
        hi = p1 + p2
        return np.clip((x - lo) / (hi - lo), 0.0, 1.0)
    elif dist == "gaussian":
        # Truncated at x > 0
        def phi(z):
            return 0.5 * (1.0 + erf(z / np.sqrt(2.0)))
        c0 = phi(-p1 / p2)
        return np.clip((phi((x - p1) / p2) - c0) / (1.0 - c0), 0.0, 1.0)
    elif dist == "weibull":
        lam = p1 / sp_gamma(1.0 + 1.0 / p2)
        return np.where(x <= 0.0, 0.0, 1.0 - np.exp(-((np.maximum(x, 0.0) / lam) ** p2)))
    elif dist == "lomax":
        return np.where(x <= 0.0, 0.0, 1.0 - (1.0 + np.maximum(x, 0.0) / p1) ** (-p2))
    raise ValueError(dist)


def exact_one_tip(F_vals):
    """Exact 1-tip survival and arrest PMF given F_vals[m] = F(tau(l0 + m)), m=0..K-1."""
    K = len(F_vals)
    p_arr = np.zeros(K)
    surv = 1.0
    for m in range(K):
        p_arr[m] = surv * (1.0 - F_vals[m])
        surv *= F_vals[m]
    return surv, p_arr


def exact_two_tip(F_vals):
    """Exact O(K^2) DP for a coupled two-tip band with i.i.d. quenched thresholds.
    F_vals[m] = F(tau(l0 + m)) for m = 0, 1, ..., K-1 (runaway when m reaches K).
    Returns (P_run, p_arr[0..K-1]).
    """
    F = np.asarray(F_vals, dtype=float)
    if (not np.all(np.isfinite(F)) or np.any(np.diff(F) < -1e-13)
            or np.any(F < 0) or np.any(F > 1)):
        raise ValueError("Two-tip DP needs nondecreasing probabilities in [0,1]")
    K = len(F)
    # U = first advance at which a freshly exposed site can yield.
    # U=K includes thresholds above the last stress before runaway.
    pU = np.diff(np.r_[0., F, 1.])
    free = np.zeros(K + 1)  # both tips untested
    free[0] = 1.
    blocked = np.zeros(K + 1)  # the first tip is blocked until index b
    p_arr = np.zeros(K)
    for m, f in enumerate(F):
        # Test the first tip of each fresh pair. Aggregate *all* renewals
        # before distributing the blocked mass, for O(K^2) work, O(K) space.
        free[m+1] += free[m]*f
        row = blocked[m+1:]
        row += free[m]*pU[m+1:]
        # A fresh opposite tip either stops the avalanche or advances.
        p_arr[m] = row.sum()*(1.-f)
        row *= f
        if m+1 == K:
            free[K] += row.sum()
        else:
            # If the first tip has just unlocked, consume it immediately.
            # Other b > m+1 remain blocked in the next suffix of this vector.
            free[m+2] += row[0]
    return float(free[K]), p_arr


def load_expB_summary(path):
    """Aggregate expB. Count a span only if the saved extent reached L/2.

    Historical simulation flags include event-limit cases. Keep these out
    of the arrested-only means, and report their counts separately.
    """
    import csv
    groups = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            ds = float(row["dSigma"])
            g = groups.setdefault(ds, {"run": [], "adv": [], "lb": [], "xtip": [], "weff": [], "off": [], "cap": 0})
            rn = int(row["runaway"])
            span = int(row["lb_final"]) >= int(row["L"])//2
            g["run"].append(int(span))
            if rn and not span:
                g["cap"] += 1
            g["lb"].append(int(row["lb_final"]))
            if rn == 0:
                g["adv"].append(int(row["advance"]))
                g["xtip"].append(0.5 * (float(row["x_tip_R"]) + float(row["x_tip_L"])))
            g["weff"].append(float(row["band_width_eff"]))
            g["off"].append(int(row["n_offband"]))
    res = {}
    for ds, g in sorted(groups.items()):
        r = np.array(g["run"], dtype=float)
        n = len(r)
        p = float(r.mean())
        se = float(np.sqrt(max(p * (1.0 - p), 0.0) / n))
        adv = np.array(g["adv"], dtype=float)
        xt = np.array(g["xtip"], dtype=float)
        res[ds] = {
            "n": n,
            "n_capped": g["cap"],
            "P_run": p,
            "P_run_se": se,
            "mean_adv_arr": float(adv.mean()) if len(adv) else None,
            "mean_adv_arr_se": float(adv.std(ddof=1) / np.sqrt(len(adv))) if len(adv) > 1 else None,
            "mean_xtip_arr": float(xt.mean()) if len(xt) else None,
            "mean_weff": float(np.mean(g["weff"])),
            "mean_off": float(np.mean(g["off"])),
        }
    return res


def compare_suite(label, csv_paths, L, mode, dist, p1, p2, w, l0, ctrl="stress"):
    tau, slip_sum, sf = build_tip_tau_and_slip(L, mode=mode, beta=1.0, w=w, max_lb=L // 2)
    K = L // 2 - l0
    sims = {name: load_expB_summary(path) for name, path in csv_paths.items()}
    dS_vals = sorted(next(iter(sims.values())).keys())
    print(f"\n=== {label} (L={L}, {mode}, {dist}({p1},{p2}), w={w}, l0={l0}, {ctrl}) ===")
    rows = []
    max_abs_err = 0.0
    for dS in dS_vals:
        lbs = np.arange(l0, L // 2)
        if ctrl == "stress":
            dS_eff = np.full(K, dS)
        else:
            dS_eff = dS / (1.0 + slip_sum[lbs] / (sf * L * L))
        taus = dS_eff * tau[lbs]
        F_vals = cdf_dist(taus, dist, p1, p2)
        pr1, pa1 = exact_one_tip(F_vals)
        pr2, pa2 = exact_two_tip(F_vals)
        adv_th = float((np.arange(K) * pa2).sum() / pa2.sum()) if pa2.sum() > 1e-12 else None
        row = {
            "dSigma": dS,
            "P_run_1tip": pr1,
            "P_run_2tip_exact": pr2,
            "mean_adv_2tip_exact": adv_th,
        }
        line = f"  dS={dS:.3f} | th_1tip={pr1:.4f} th_2tip={pr2:.4f}"
        for name, sim in sims.items():
            if dS not in sim:
                continue
            s = sim[dS]
            row[f"P_run_{name}"] = s["P_run"]
            row[f"P_run_se_{name}"] = s["P_run_se"]
            row[f"adv_{name}"] = s["mean_adv_arr"]
            row[f"xtip_{name}"] = s["mean_xtip_arr"]
            row[f"weff_{name}"] = s["mean_weff"]
            row[f"off_{name}"] = s["mean_off"]
            line += f" | {name}={s['P_run']:.3f}±{s['P_run_se']:.3f}"
            if name == "1ds":
                max_abs_err = max(max_abs_err, abs(s["P_run"] - pr2))
        if adv_th is not None and "1ds" in sims and sims["1ds"][dS]["mean_adv_arr"] is not None:
            line += f" | adv(th/1ds)={adv_th:.2f}/{sims['1ds'][dS]['mean_adv_arr']:.2f}"
        if "2d_L256" in sims:
            s2 = sims["2d_L256"][dS]
            line += f" | w2d={s2['mean_weff']:.2f} off2d={s2['mean_off']:.1f}"
        print(line)
        rows.append(row)
    print(f"  -> max |P_run_1ds - P_run_2tip_exact| = {max_abs_err:.4f}")
    return rows


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else ("." if os.path.isdir("data") else "work/PC-009531")
    d = os.path.join(base, "data")
    out = {}
    out["uniform_stress_L512"] = compare_suite(
        "Uniform stress",
        {"1ds": f"{d}/expB_uni_1ds_L512_tr.csv",
         "1dsk": f"{d}/expB_uni_1dsk_L512_tr.csv",
         "2d_L256": f"{d}/expB_uni_2dcoh_L256_tr.csv",
         "2d_L512": f"{d}/expB_uni_2dcoh_L512_tr.csv"},
        512, "picard", "uniform", 1.0, 0.5, 1, 16, "stress"
    )
    out["uniform_strain_L512"] = compare_suite(
        "Uniform strain-ctrl",
        {"1ds": f"{d}/expB_uni_1ds_L512_strain.csv"},
        512, "picard", "uniform", 1.0, 0.5, 1, 16, "strain"
    )
    out["uniform_cont_L512"] = compare_suite(
        "Uniform continuum",
        {"1ds": f"{d}/expB_uni_1ds_L512_cont.csv"},
        512, "continuum", "uniform", 1.0, 0.5, 1, 16, "stress"
    )
    out["uniform_stress_L1024"] = compare_suite(
        "Uniform stress L=1024",
        {"1ds": f"{d}/expB_uni_1ds_L1024_tr.csv"},
        1024, "picard", "uniform", 1.0, 0.5, 1, 16, "stress"
    )
    out["gaussian_03_L512"] = compare_suite(
        "Gaussian(1, 0.3)",
        {"1ds": f"{d}/expB_gau03_1ds_L512.csv",
         "2d_L256": f"{d}/expB_gau03_2dcoh_L256.csv"},
        512, "picard", "gaussian", 1.0, 0.3, 1, 16, "stress"
    )
    out["gaussian_01_L512"] = compare_suite(
        "Gaussian(1, 0.1) well-annealed",
        {"1ds": f"{d}/expB_gau01_1ds_L512.csv",
         "2d_L256": f"{d}/expB_gau01_2dcoh_L256.csv"},
        512, "picard", "gaussian", 1.0, 0.1, 1, 16, "stress"
    )
    out["weibull_15_L512"] = compare_suite(
        "Weibull(1, 1.5)",
        {"1ds": f"{d}/expB_wb15_1ds_L512.csv",
         "tip_L512": f"{d}/expB_wb15_tip_L512.csv",
         "row_L512": f"{d}/expB_wb15_row_L512.csv",
         "2d_L512": f"{d}/expB_wb15_2dcoh_L512.csv"},
        512, "picard", "weibull", 1.0, 1.5, 1, 16, "stress"
    )
    out["weibull_20_L512"] = compare_suite(
        "Weibull(1, 2.0)",
        {"1ds": f"{d}/expB_wb20_1ds_L512.csv"},
        512, "picard", "weibull", 1.0, 2.0, 1, 16, "stress"
    )
    out["weibull_40_L512"] = compare_suite(
        "Weibull(1, 4.0)",
        {"1ds": f"{d}/expB_wb40_1ds_L512.csv"},
        512, "picard", "weibull", 1.0, 4.0, 1, 16, "stress"
    )
    print("\n=== Lomax heavy-tail FSS: alpha = 1.5 (<2), 2.0 (=2), 3.0 (>2) at dS=0.8 ===")
    lmx = {}
    cached_tau = {}
    for alpha in [1.5, 2.0, 3.0]:
        tag = f"{int(round(alpha*10))}"
        rows = []
        for L in [128, 256, 512, 1024]:
            if L not in cached_tau:
                cached_tau[L] = build_tip_tau_and_slip(L)[0]
            tau = cached_tau[L]
            lbs = np.arange(16, L // 2)
            F_vals = cdf_dist(0.8 * tau[lbs], "lomax", 0.5, alpha)
            pr1, _ = exact_one_tip(F_vals)
            pr2, pa2 = exact_two_tip(F_vals)
            sim = load_expB_summary(f"{d}/expB_lmx{tag}_L{L}.csv")[0.8]
            print(f"  alpha={alpha:.1f} L={L:4d}: th_1tip={pr1:.4f} th_2tip={pr2:.4f} sim_1ds={sim['P_run']:.4f}±{sim['P_run_se']:.4f} mean_adv_arr={sim['mean_adv_arr']}")
            rows.append({"L": L, "P_run_1tip": pr1, "P_run_2tip": pr2, "sim": sim})
        lmx[f"alpha_{alpha:.1f}"] = rows
    out["lomax_fss"] = lmx

    out_p = os.path.join(base, "exact_dp_comparison.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_p}")


if __name__ == "__main__":
    main()
