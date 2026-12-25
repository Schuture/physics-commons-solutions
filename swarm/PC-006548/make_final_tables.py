#!/usr/bin/env python3
"""
Master reproducible analysis & table generator for PC-006548.
Reads ONLY archived outputs inside submission/PC-006548/:
  - stage1_results.json       (exact heuristic flow Eq. eq:Heuristic)
  - stage1b_results.json      (toy shift PDE, non-commuting f(eps|G), eps=0 qlFlow, eps->0 check)
  - stage1c_results.json      (split-FFT check — note G=135.3 clamp fixed in stage1d/1e)
  - stage1d_results.json      (roundoff-free Eq. eqn:qlFlowPerturbed, dl=0.04 sweep + conv)
  - stage1e_dl02_results.json (dl=0.02 sweep + free-beta fit for Eq. eqn:qlFlowPerturbed)
  - data/pde2/                (full nonlinear Eq. eqn:FullFlow PDE: LRP W=10, SPARSE, LRP W=1, RRG, conv, evolve_E)
  - data/dsmc/                (independent zero-binning DSMC Eq. eqn:FullFlow: LRP W=10, LRP W=1, RRG, evolve_E)
  - data/rrg/                 (exact 3-regular RRG Jacobi: N=128..4096, W=6..22, random_sign)

Writes:
  - submission/PC-006548/final_tables.json
  - submission/PC-006548/figures/summary_PC006548.png
"""
import glob
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "submission/PC-006548")
from analyze_flows import load_hist, compute_theta, fit_critical_models


def ols_theta(h, w_lo, w_hi, use_res1=False, trim_end=2):
    w = h["w_mid"]
    y = h["rho_res1_logw_over_N"] if use_res1 else h["rho_dec_logw_over_N"]
    shift = 0.0 if use_res1 else 1.0
    if trim_end > 0 and len(w) > trim_end + 4:
        w = w[:-trim_end]
        y = y[:-trim_end]
    m = (w >= w_lo) & (w <= w_hi) & (y > 0)
    if np.sum(m) < 4:
        return None
    x = np.log(w[m])
    ly = np.log(y[m])
    sl, ic = np.polyfit(x, ly, 1)
    # Standard error of slope
    res = ly - (sl * x + ic)
    n = int(np.sum(m))
    s2 = float(np.sum(res ** 2) / max(n - 2, 1))
    sxx = float(np.sum((x - np.mean(x)) ** 2))
    se = math.sqrt(s2 / max(sxx, 1e-30))
    return {"theta": float(shift + sl), "se": float(se), "n": n,
            "w_lo_used": float(np.min(w[m])), "w_hi_used": float(np.max(w[m]))}


def cross_level_desc(w, arr, lvl):
    idx = np.where(arr >= lvl)[0]
    if len(idx) == 0:
        return None
    k = int(idx[0])
    if k == 0:
        return float(w[0])
    f = (lvl - arr[k - 1]) / max(arr[k] - arr[k - 1], 1e-30)
    return float(math.exp(math.log(w[k - 1]) + f * (math.log(w[k]) - math.log(w[k - 1]))))


def cross_theta_down(wt, th, lvl, w_max=0.70):
    for k in range(1, len(th)):
        if wt[k] < w_max and th[k - 1] >= lvl and th[k] < lvl:
            f = (th[k - 1] - lvl) / max(th[k - 1] - th[k], 1e-30)
            return float(math.exp(math.log(wt[k - 1]) + f * (math.log(wt[k]) - math.log(wt[k - 1]))))
    return None


def main():
    base = "submission/PC-006548"
    os.makedirs(f"{base}/figures", exist_ok=True)
    out = {}

    # --- 1. Stage 1 Heuristic & Perturbed PDE summaries ---
    with open(f"{base}/stage1_results.json") as f:
        s1 = json.load(f)
    out["heuristic"] = {
        name: {
            "theta_c": v["theta_c"],
            "s200_minus_p2": v["backward_separatrix_rows"][-1]["s_minus_p2"],
            "s200_L_minus_L3": v["backward_separatrix_rows"][-1]["L_minus_L3"],
            "s200_s_over_sqrtL": v["backward_separatrix_rows"][-1]["s_over_sqrt_L"],
            "fits_fwd": v["fits_fwd_1e-3_to_1e-12"],
        }
        for name, v in s1["heuristic"].items()
    }

    with open(f"{base}/stage1b_results.json") as f:
        s1b = json.load(f)
    out["appendixA_checks"] = {
        "toy_shift_pde": s1b["toy_shift_pde"],
        "noncommuting_laplace": s1b["noncommuting_laplace"],
        "exact_qlFlow_eps0": [
            {k: r[k] for k in ["theta0", "include_pc_delta", "diverged", "G_div", "r0_final", "G_final"]}
            for r in s1b["exact_qlFlow_eps0"]
        ],
        "eps_to_zero_check": s1b["eps_to_zero_check"],
    }

    with open(f"{base}/stage1d_results.json") as f:
        s1d = json.load(f)
    with open(f"{base}/stage1e_dl02_results.json") as f:
        s1e = json.load(f)
    out["perturbed_pde"] = {
        "tc_neg_bracket_dl006": s1d["tc_neg_bracket"],
        "tc_m05_bracket_dl003": s1e["bracket_dl003"],
        "fits_dl004_Gm05": s1d.get("fits_G_th_m05"),
        "fits_dl004_Gm1": s1d.get("fits_G_th_m1"),
        "fits_dl004_Gm2": s1d.get("fits_G_th_m2"),
        "fits_dl002_Gm05": s1e.get("fits_G_th_m05"),
        "fits_dl002_Gm1": s1e.get("fits_G_th_m1"),
        "fits_dl002_Gm2": s1e.get("fits_G_th_m2"),
        "convergence_dl": s1d["convergence_dl"],
    }

    # --- 2. Full nonlinear Eq. (eqn:FullFlow) PDE families ---
    def summarize_pde_family(items, th_smooth=2.2, w_max_cross=0.70):
        rows = []
        for th0, path in items:
            if not os.path.exists(path):
                continue
            h = load_hist(path)
            h_trim = {k: v[:-2] for k, v in h.items()} if len(h["w_mid"]) > 8 else h
            wt, th = compute_theta(h_trim, smooth_sigma=th_smooth)
            od = np.argsort(-wt)
            wt, th = wt[od], th[od]
            w_all = h_trim["w_mid"]
            w_min = float(np.min(w_all))
            dec_lo = ols_theta(h, w_min, min(0.5, 5.0 * w_min), use_res1=False, trim_end=2)
            dec_hi = ols_theta(h, min(0.2, 5.0 * w_min), min(0.5, 25.0 * w_min), use_res1=False, trim_end=2)
            res_lo = ols_theta(h, w_min, min(0.5, 5.0 * w_min), use_res1=True, trim_end=2)
            rows.append({
                "theta0": th0,
                "path": path,
                "w_min": w_min,
                "n_dec_max": float(h_trim["n_dec_cum_over_N"][-1]),
                "n_res1_max": float(h_trim["n_res1_cum_over_N"][-1]),
                "n_res2_max": float(h_trim["n_res2_cum_over_N"][-1]),
                "w_cross_0": cross_theta_down(wt, th, 0.0, w_max=w_max_cross),
                "w_cross_m01": cross_theta_down(wt, th, -0.1, w_max=w_max_cross),
                "w_nres_0p1": cross_level_desc(w_all, h_trim["n_res1_cum_over_N"], 0.10),
                "w_nres_0p15": cross_level_desc(w_all, h_trim["n_res1_cum_over_N"], 0.15),
                "w_nres_0p2": cross_level_desc(w_all, h_trim["n_res1_cum_over_N"], 0.20),
                "w_ndec_10": cross_level_desc(w_all, h_trim["n_dec_cum_over_N"], 10.0),
                "theta_dec_tail": dec_lo["theta"] if dec_lo else None,
                "theta_dec_tail_se": dec_lo["se"] if dec_lo else None,
                "theta_dec_prev": dec_hi["theta"] if dec_hi else None,
                "theta_res1_tail": res_lo["theta"] if res_lo else None,
            })
        rows.sort(key=lambda r: r["theta0"])
        res = {"rows": rows}
        # Fit w_cross_0
        pts = [(r["theta0"], r["w_cross_0"]) for r in rows if r["w_cross_0"] is not None]
        if len(pts) >= 5:
            res["fits_w_cross_0"] = fit_critical_models(
                np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
            )
        # Fit theta*(theta0) linear vs sqrt for clean localized runs (theta_dec_tail > 0.06 and w_min <= 1e-3)
        loc = [(r["theta0"], r["theta_dec_tail"]) for r in rows
               if r["theta_dec_tail"] is not None and r["theta_dec_tail"] > 0.06 and r["w_min"] <= 1.2e-3]
        if len(loc) >= 4:
            tx = np.array([p[0] for p in loc]); ty = np.array([p[1] for p in loc])
            lin = np.polyfit(tx, ty, 1)
            rss_lin = float(np.sum((ty - np.polyval(lin, tx)) ** 2))
            # sqrt fit: y = A * sqrt(x - xc)
            tc_hi = float(np.min(tx)) - 1e-4
            rr = least_squares(lambda p: p[1] * np.sqrt(np.maximum(tx - p[0], 0.0)) - ty,
                               [tc_hi - 0.02, 1.0], bounds=([0.0, 0.01], [tc_hi, 20.0]))
            rss_sq = float(np.sum(rr.fun ** 2))
            res["theta_star_fits"] = {
                "n": len(loc),
                "linear": {"slope": float(lin[0]), "tc_intercept": float(-lin[1] / lin[0]),
                           "rmse": math.sqrt(rss_lin / len(loc))},
                "sqrt": {"tc": float(rr.x[0]), "A": float(rr.x[1]),
                         "rmse": math.sqrt(rss_sq / len(loc))},
            }
        return res

    # Deduplicate LRP W=10 taking the deepest run available for each theta0
    lrp10_map = {}
    for p in sorted(glob.glob(f"{base}/data/pde2/fast_lrpW10_N262144_th*_hist.csv")):
        th = float(os.path.basename(p).split("_th")[1].replace("_hist.csv", ""))
        lrp10_map[th] = p
    for pat in ["deep_lrpW10_N1e8_th*_hist.csv", "tight_lrpW10_th*_hist.csv"]:
        for p in sorted(glob.glob(f"{base}/data/pde2/{pat}")):
            th = float(os.path.basename(p).split("_th")[1].replace("_hist.csv", ""))
            lrp10_map[th] = p
    out["pde_lrp_W10"] = summarize_pde_family(sorted(lrp10_map.items()))

    sp_map = {}
    for pat in ["deep_sp005_N1e9_th*_hist.csv", "tight_sp005_th*_hist.csv"]:
        for p in sorted(glob.glob(f"{base}/data/pde2/{pat}")):
            th = float(os.path.basename(p).split("_th")[1].replace("_hist.csv", ""))
            sp_map[th] = p
    out["pde_sparse_c005_W1"] = summarize_pde_family(sorted(sp_map.items()))

    w1_map = {}
    for pat in ["deep_lrpW1_N1e8_th*_hist.csv", "tight_lrpW1_th*_hist.csv"]:
        for p in sorted(glob.glob(f"{base}/data/pde2/{pat}")):
            th = float(os.path.basename(p).split("_th")[1].replace("_hist.csv", ""))
            w1_map[th] = p
    out["pde_lrp_W1"] = summarize_pde_family(sorted(w1_map.items()))

    # --- 3. PDE convergence, N-independence, evolve_E, and DSMC cross-checks ---
    def compare_pair(p1, p2, ws=(0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005)):
        if not (os.path.exists(p1) and os.path.exists(p2)):
            return None
        h1, h2 = load_hist(p1), load_hist(p2)
        rows = []
        for wt in ws:
            if wt < max(h1["w_mid"].min(), h2["w_mid"].min()) or wt > min(h1["w_mid"].max(), h2["w_mid"].max()):
                continue
            j1 = int(np.argmin(np.abs(h1["w_mid"] - wt)))
            j2 = int(np.argmin(np.abs(h2["w_mid"] - wt)))
            nd1, nd2 = float(h1["n_dec_cum_over_N"][j1]), float(h2["n_dec_cum_over_N"][j2])
            nr1, nr2 = float(h1["n_res1_cum_over_N"][j1]), float(h2["n_res1_cum_over_N"][j2])
            rows.append({
                "w": float(wt), "w1": float(h1["w_mid"][j1]), "w2": float(h2["w_mid"][j2]),
                "nd1": nd1, "nd2": nd2, "nd_rel_pct": 100.0 * (nd2 - nd1) / max(nd2, 1e-30),
                "nr1": nr1, "nr2": nr2, "nr_rel_pct": 100.0 * (nr2 - nr1) / max(nr2, 1e-30),
            })
        return rows

    out["pde_grid_conv_th045"] = compare_pair(
        f"{base}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
        f"{base}/data/pde2/conv_K720_a03_N262144_th0.45_hist.csv",
    )
    out["pde_N_indep_th045"] = {
        "16k_vs_262k": compare_pair(
            f"{base}/data/pde2/fast_lrpW10_N16384_th0.45_hist.csv",
            f"{base}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
        ),
        "262k_vs_1M": compare_pair(
            f"{base}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
            f"{base}/data/pde2/fast_lrpW10_N1048576_th0.45_hist.csv",
        ),
    }
    out["pde_vs_dsmc_lrpW10_th045"] = compare_pair(
        f"{base}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
        f"{base}/data/dsmc/lrpW10_N2048_th0.45_hist.csv",
    )
    out["pde_evolveE_th040"] = compare_pair(
        f"{base}/data/pde2/fast_lrpW10_N262144_th0.40_hist.csv",
        f"{base}/data/pde2/fixed_lrpW10eE_N262144_th0.40_hist.csv",
    )
    out["dsmc_evolveE_th040"] = compare_pair(
        f"{base}/data/dsmc/lrpW10_N1024f_th0.40_hist.csv",
        f"{base}/data/dsmc/lrpW10eE_N1024_th0.40_hist.csv",
    )

    # --- 4. SJA (DSMC + PDE) vs Exact RRG Jacobi ---
    rrg_sja_cmp = {}
    for W in [10, 14, 18, 22]:
        rrg_sja_cmp[str(W)] = {
            "dsmc_vs_exact_N1024": compare_pair(
                f"{base}/data/dsmc/rrg_N1024_W{W}_hist.csv",
                f"{base}/data/rrg/rrg_N1024_W{W}_hist.csv",
                ws=(0.5, 0.25, 0.15, 0.10, 0.05, 0.025),
            ),
            "pde16k_vs_exact1024": compare_pair(
                f"{base}/data/pde2/fast_rrg_N16384_W{W}_hist.csv",
                f"{base}/data/rrg/rrg_N1024_W{W}_hist.csv",
                ws=(0.5, 0.25, 0.15, 0.10, 0.05, 0.03),
            ),
        }
    out["sja_vs_exact_rrg"] = rrg_sja_cmp

    # --- 5. Exact RRG Jacobi size scaling N=128..4096 ---
    rrg_table = []
    wb_fits = {}
    for W in [6, 8, 10, 12, 14, 15, 16, 17, 18, 19, 20, 22]:
        wbs = []
        for N in [128, 256, 512, 1024, 2048, 4096]:
            p = f"{base}/data/rrg/rrg_N{N}_W{W}_hist.csv"
            if not os.path.exists(p):
                continue
            h = load_hist(p)
            wt, th = compute_theta(h, smooth_sigma=1.5)
            od = np.argsort(-wt); wt, th = wt[od], th[od]
            m = wt < 0.70
            ib = int(np.argmin(th[m]))
            wb, thm = float(wt[m][ib]), float(th[m][ib])
            # Ramp peak above wb (search [0.05, 0.90] after bare w=1 jump)
            mr = (wt >= 0.05) & (wt <= 0.85)
            wpk = float(wt[mr][int(np.argmax(th[mr]))]) if np.any(mr) else None
            # n_res1 at fixed w values
            def at_w(wtgt, col="n_res1_cum_over_N"):
                if wtgt < h["w_mid"].min() * 0.95:
                    return None
                j = int(np.argmin(np.abs(h["w_mid"] - wtgt)))
                return float(h[col][j])
            row = {
                "W": W, "N": N, "w_min": float(h["w_mid"].min()),
                "w_ramp_peak": wpk, "w_bounce": wb, "theta_min": thm,
                "nr1_0p05": at_w(0.05), "nr1_0p01": at_w(0.01), "nr1_0p005": at_w(0.005),
                "nr1_0p002": at_w(0.002), "nr1_end": float(h["n_res1_cum_over_N"][-1]),
                "nr1_end_se": float(h["n_res1_cum_se"][-1]) if "n_res1_cum_se" in h else None,
                "nr2_end": float(h["n_res2_cum_over_N"][-1]),
                "res2_over_res1": float(h["n_res2_cum_over_N"][-1] / max(h["n_res1_cum_over_N"][-1], 1e-30)),
            }
            rrg_table.append(row)
            if wb < 0.12:  # genuine dense bounce separated from w_ramp ~ 1/W!
                wbs.append((N, wb))
        if len(wbs) >= 3:
            lx = np.log([x[0] for x in wbs]); ly = np.log([x[1] for x in wbs])
            sl, ic = np.polyfit(lx, ly, 1)
            wb_fits[str(W)] = {"n": len(wbs), "exponent": float(sl), "prefactor": float(math.exp(ic)), "points": wbs}
    out["rrg_exact_table"] = rrg_table
    out["rrg_wbounce_fits"] = wb_fits

    # Random-sign check
    out["rrg_random_sign"] = {}
    for W in [14, 18]:
        out["rrg_random_sign"][str(W)] = compare_pair(
            f"{base}/data/rrg/rrg_N512_W{W}_hist.csv",
            f"{base}/data/rrg/rrg_rs_N512_W{W}_hist.csv",
            ws=(0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.002),
        )

    # Fit n_res1(w=0.005)/N and n_res1(w=0.002)/N vs W_c - W (W_c = 18.1) for N=1024 and N=2048
    out["rrg_nres_critical_fits"] = {}
    for N, col in [(1024, "nr1_0p002"), (2048, "nr1_0p002"), (4096, "nr1_0p005")]:
        pts = [(r["W"], r[col]) for r in rrg_table if r["N"] == N and r["W"] < 18.0 and r[col] is not None]
        if len(pts) >= 4:
            Ws = np.array([p[0] for p in pts], dtype=float)
            nrs = np.array([p[1] for p in pts], dtype=float)
            # Fit log(nr) vs log(18.1 - W) (power law), sqrt(-log((18.1-W)/18.1)), and 1/sqrt(18.1-W)
            D = 18.1 - Ws
            res_f = {}
            for name, x in [
                ("power_law: log(nr)=a*log(D)+c", np.log(D)),
                ("sqrt_log: log(nr)=a*sqrt(-log(D/18.1))+c", np.sqrt(-np.log(D / 18.1))),
                ("bkt: log(nr)=a/sqrt(D)+c", 1.0 / np.sqrt(D)),
            ]:
                p = np.polyfit(x, np.log(nrs), 1)
                rss = float(np.sum((np.log(nrs) - np.polyval(p, x)) ** 2))
                res_f[name] = {"slope": float(p[0]), "intercept": float(p[1]), "rmse_log": math.sqrt(rss / len(pts))}
            out["rrg_nres_critical_fits"][f"N{N}_{col}"] = res_f

    with open(f"{base}/final_tables.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {base}/final_tables.json", flush=True)

    # --- 6. Generate concise 2x2 summary figure ---
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(2, 2, figsize=(11, 8.2))

        # (a) Heuristic flow Eq. (eq:Heuristic) exact asymptotic verification
        ax = axes[0, 0]
        r_h = s1["heuristic"]["linear_0.1_plotBoE"]["forward_rows"]
        xs = np.array([math.sqrt(r["neg_log_delta"]) for r in r_h if r["log10_delta"] >= 2])
        ys = np.array([r["log_Gamma_c"] for r in r_h if r["log10_delta"] >= 2])
        bwd = [r for r in s1["heuristic"]["linear_0.1_plotBoE"]["backward_separatrix_rows"] if r["s"] <= 60]
        xb = np.array([math.sqrt(r["L_from_5"]) for r in bwd])
        yb = np.array([r["s"] for r in bwd])
        x_all = np.linspace(min(xs.min(), xb.min()), max(xs.max(), xb.max()), 100)
        p2 = x_all + 0.5 * np.log(x_all) + 0.5 * math.log(20.0)
        ax.plot(xs, ys, "o", ms=4, label=r"Fwd ODE ($\Delta=10^{-2..{-12}}$)")
        ax.plot(xb, yb, "s", ms=4, label=r"Bwd separatrix ($s \leq 60$)")
        ax.plot(x_all, p2, "-", lw=1.2, label=r"Asymp: $\sqrt{L}+\frac{1}{2}\ln\sqrt{L}+\frac{1}{2}\ln(2/f_0)$")
        ax.set_xlabel(r"$\sqrt{-\ln(\theta_c - \theta_0)}$")
        ax.set_ylabel(r"$\ln(-\ln w_c)$")
        ax.set_title(r"(a) Heuristic Eq. (eq:Heuristic) [$f=0.1(1-\theta)$]")
        ax.legend(fontsize=7.5)
        ax.grid(alpha=0.3)

        # (b) Perturbed functional flow Eq. (eqn:qlFlowPerturbed) dl=0.04 & 0.02
        ax = axes[0, 1]
        for label, recs, mk in [("dl=0.04 (G_m1)", s1d["sweep_dl004"], "o"),
                                ("dl=0.02 (G_m1)", s1e["sweep_dl002"], "s")]:
            pts = [(r["theta0"], r["G_th_m1"]) for r in recs if r["G_th_m1"] is not None and r["G_th_m1"] >= 15]
            if pts:
                ax.plot([p[0] for p in pts], [math.log(p[1]) for p in pts], mk + "-", label=label, ms=4)
        ax.set_xlabel(r"$\theta_0$")
        ax.set_ylabel(r"$\ln \Gamma(\theta=-1)$")
        ax.set_title(r"(b) Exact Eq. (eqn:qlFlowPerturbed) ($c=0.013, \epsilon=0.25$)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)

        # (c) Full nonlinear Eq. (eqn:FullFlow) LRP W=10 theta(w) curves
        ax = axes[1, 0]
        for th0 in [0.25, 0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75]:
            p = lrp10_map.get(th0)
            if p and os.path.exists(p):
                h = load_hist(p)
                h_t = {k: v[:-5] for k, v in h.items()} if len(h["w_mid"]) > 12 else h
                wt, th = compute_theta(h_t, smooth_sigma=2.5)
                od = np.argsort(wt); wt, th = wt[od], th[od]
                ax.semilogx(wt, th, label=f"θ0={th0:.2f}")
        ax.axhline(0, color="k", ls="--", lw=0.8)
        ax.set_ylim(-0.6, 0.9)
        ax.set_xlabel(r"$w$")
        ax.set_ylabel(r"$\theta(w)$")
        ax.set_title(r"(c) Full Eq. (eqn:FullFlow): LRP $W=10$ ($N=2.6\times10^5$–$10^8$)")
        ax.legend(fontsize=7, ncol=2)
        ax.grid(alpha=0.3)

        # (d) Exact RRG Jacobi n_res1(w)/N vs SJA DSMC (N=1024)
        ax = axes[1, 1]
        for W, col in [(6, "C0"), (10, "C1"), (14, "C2"), (18, "C3"), (22, "C4")]:
            p = f"{base}/data/rrg/rrg_N1024_W{W}_hist.csv"
            if os.path.exists(p):
                h = load_hist(p)
                ax.semilogx(h["w_mid"], h["n_res1_cum_over_N"], "-", color=col, label=f"Exact W={W}")
            pd = f"{base}/data/dsmc/rrg_N1024_W{W}_hist.csv"
            if os.path.exists(pd) and W in (10, 22):
                hd = load_hist(pd)
                ax.semilogx(hd["w_mid"], hd["n_res1_cum_over_N"], "--", color=col, label=f"SJA-DSMC W={W}")
        ax.set_xlabel(r"$w$")
        ax.set_ylabel(r"$n_{\mathrm{res}}(w)/N$ ($|\omega|<w$)")
        ax.set_title(r"(d) Exact 3-regular RRG ($N=1024$) vs SJA")
        ax.legend(fontsize=7, ncol=2)
        ax.grid(alpha=0.3)

        fig.tight_layout()
        fig.savefig(f"{base}/figures/summary_PC006548.png", dpi=160)
        plt.close(fig)
        print(f"Wrote {base}/figures/summary_PC006548.png", flush=True)
    except Exception as e:
        print(f"Figure skipped: {e}", flush=True)

    # Compact console digest
    print("\n=== LRP W=10 theta* fits ===", out["pde_lrp_W10"].get("theta_star_fits"))
    print("=== SPARSE theta* fits ===", out["pde_sparse_c005_W1"].get("theta_star_fits"))
    print("=== LRP W=1 theta* fits ===", out["pde_lrp_W1"].get("theta_star_fits"))
    print("=== RRG w_bounce fits ===", {k: (round(v["exponent"], 3), round(v["prefactor"], 3)) for k, v in wb_fits.items()})


if __name__ == "__main__":
    main()
