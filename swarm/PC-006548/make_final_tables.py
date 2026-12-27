#!/usr/bin/env python3
"""
Master reproducible analysis & table generator for PC-006548.
Reads ONLY archived outputs inside this submission directory:
  - stage1_results.json       (exact heuristic flow Eq. eq:Heuristic)
  - stage1b_results.json      (toy shift PDE, non-commuting f(eps|G), eps=0 qlFlow, eps->0 check)
  - stage1c_results.json      (split-FFT check — note G=135.3 clamp fixed in stage1d/1e)
  - stage1d_results.json      (roundoff-free Eq. eqn:qlFlowPerturbed, dl=0.04 sweep + conv)
  - stage1e_dl02_results.json (dl=0.02 sweep + free-beta fit for Eq. eqn:qlFlowPerturbed)
  - data/pde2/                (full nonlinear Eq. eqn:FullFlow PDE: beat-free --rec_on_grid 1 families,
                               RRG N=16384 and N=1e6, convergence, N-independence, evolve_E)
  - data/dsmc/                (independent zero-binning DSMC Eq. eqn:FullFlow: LRP, RRG N=512..4096, evolve_E)
  - data/rrg/                 (exact 3-regular RRG Jacobi: N=128..4096, W=6..22, random_sign)

Writes:
  - final_tables.json
  - figures/summary_PC006548.png
"""
import glob
import json
import math
import os
import sys
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
from analyze_flows import load_hist, interp_cum, compute_theta, fit_critical_models


def ols_theta_window(h, w_lo, w_hi, use_res1=False, trim_end=1):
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


def cross_theta_down_exact(w, rho_dec, lvl=0.0, w_max=0.70):
    """Find first downward crossing of central-difference theta_dec(w) on beat-free grid data."""
    if len(w) < 5:
        return None
    # Ensure descending w
    od = np.argsort(-w)
    w = w[od]
    rd = rho_dec[od]
    th = 1.0 + np.log(rd[:-2] / rd[2:]) / np.log(w[:-2] / w[2:])
    wt = w[1:-1]
    for k in range(1, len(th)):
        if wt[k] < w_max and th[k - 1] >= lvl and th[k] < lvl:
            f = (th[k - 1] - lvl) / max(th[k - 1] - th[k], 1e-30)
            return float(math.exp(math.log(wt[k - 1]) + f * (math.log(wt[k]) - math.log(wt[k - 1]))))
    return None


def compare_pair_exact(p1, p2, ws=(0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005)):
    """Compare two histograms at identical common cutoffs w using exact bin-edge interpolation."""
    if not (os.path.exists(p1) and os.path.exists(p2)):
        return None
    h1, h2 = load_hist(p1), load_hist(p2)
    rows = []
    for wt in ws:
        nd1 = interp_cum(h1, wt, "n_dec_cum_over_N")
        nd2 = interp_cum(h2, wt, "n_dec_cum_over_N")
        nr1 = interp_cum(h1, wt, "n_res1_cum_over_N")
        nr2 = interp_cum(h2, wt, "n_res1_cum_over_N")
        if nd1 is None or nd2 is None or nr1 is None or nr2 is None:
            continue
        rows.append({
            "w": float(wt),
            "nd1": nd1, "nd2": nd2,
            "nd_ratio": float(nd1 / max(nd2, 1e-30)),
            "nd_rel_pct": 100.0 * (nd2 - nd1) / max(nd2, 1e-30),
            "nr1": nr1, "nr2": nr2,
            "nr_ratio": float(nr1 / max(nr2, 1e-30)),
            "nr_rel_pct": 100.0 * (nr2 - nr1) / max(nr2, 1e-30),
        })
    return rows


def interval_avg_rho_res1(h, intervals):
    """Exact interval-averaged rho_res1(ln w)/N = (C(w_lo) - C(w_hi)) / ln(w_hi / w_lo)."""
    out = {}
    for lo, hi in intervals:
        c_lo = interp_cum(h, lo, "n_res1_cum_over_N")
        c_hi = interp_cum(h, hi, "n_res1_cum_over_N")
        if c_lo is not None and c_hi is not None:
            out[f"[{lo:g},{hi:g}]"] = float((c_lo - c_hi) / math.log(hi / lo))
    return out


def main():
    os.makedirs(f"{BASE}/figures", exist_ok=True)
    out = {}

    # --- 1. Stage 1 Heuristic & Perturbed PDE summaries ---
    with open(f"{BASE}/stage1_results.json") as f:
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

    with open(f"{BASE}/stage1b_results.json") as f:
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

    with open(f"{BASE}/stage1d_results.json") as f:
        s1d = json.load(f)
    with open(f"{BASE}/stage1e_dl02_results.json") as f:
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

    # --- 2. Full nonlinear Eq. (eqn:FullFlow) beat-free (--rec_on_grid 1) PDE families ---
    def summarize_grid_pde_family(items, w_max_cross=0.70):
        rows = []
        for th0, path in items:
            if not os.path.exists(path):
                continue
            h = load_hist(path)
            # Trim single partially-filled final bin
            w = h["w_mid"][:-1]
            rd = h["rho_dec_logw_over_N"][:-1]
            w_min = float(np.min(w))
            dec_lo = ols_theta_window(h, w_min, min(0.5, 3.0 * w_min), use_res1=False, trim_end=1)
            dec_hi = ols_theta_window(h, min(0.2, 3.0 * w_min), min(0.5, 9.0 * w_min), use_res1=False, trim_end=1)
            res_lo = ols_theta_window(h, w_min, min(0.5, 3.0 * w_min), use_res1=True, trim_end=1)
            th_cd = 1.0 + np.log(rd[:-2] / rd[2:]) / np.log(w[:-2] / w[2:])
            th_last = float(th_cd[-1])
            w0 = cross_theta_down_exact(w, rd, 0.0, w_max=w_max_cross)
            wm01 = cross_theta_down_exact(w, rd, -0.1, w_max=w_max_cross)
            drift_3x = (dec_lo["theta"] - dec_hi["theta"]) if (dec_lo and dec_hi) else None
            if w0 is not None and th_last < 0.0:
                status = "crossed_zero_negative"
            elif drift_3x is not None and drift_3x < -0.015:
                status = "unresolved_drifting_down"
            else:
                status = "positive_slow_drift"
            rel_path = os.path.relpath(path, BASE)
            rows.append({
                "theta0": th0,
                "path": rel_path,
                "w_min": w_min,
                "n_dec_max": float(h["n_dec_cum_over_N"][-2]),
                "n_res1_max": float(h["n_res1_cum_over_N"][-2]),
                "n_res2_max": float(h["n_res2_cum_over_N"][-2]),
                "w_cross_0": w0,
                "w_cross_m01": wm01,
                "theta_dec_tail": dec_lo["theta"] if dec_lo else None,
                "theta_dec_tail_se": dec_lo["se"] if dec_lo else None,
                "theta_dec_prev": dec_hi["theta"] if dec_hi else None,
                "theta_drift_3x": drift_3x,
                "theta_dec_last": th_last,
                "theta_res1_tail": res_lo["theta"] if res_lo else None,
                "status": status,
            })
        rows.sort(key=lambda r: r["theta0"])
        res = {"rows": rows}
        pts = [(r["theta0"], r["w_cross_0"]) for r in rows if r["w_cross_0"] is not None]
        if len(pts) >= 5:
            res["fits_w_cross_0"] = fit_critical_models(
                np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
            )
        return res

    def load_grid_family(prefix):
        m = {}
        for p in sorted(glob.glob(f"{BASE}/data/pde2/{prefix}_th*_hist.csv")):
            th = float(os.path.basename(p).split("_th")[1].replace("_hist.csv", ""))
            m[th] = p
        return sorted(m.items())

    out["pde_lrp_W10"] = summarize_grid_pde_family(load_grid_family("grid_lrpW10_N1e8"))
    out["pde_sparse_c005_W1"] = summarize_grid_pde_family(load_grid_family("grid_sp005_N1e9"))
    out["pde_lrp_W1"] = summarize_grid_pde_family(load_grid_family("grid_lrpW1_N1e8"))

    # --- 3. PDE convergence, N-independence, evolve_E, and DSMC cross-checks (EXACT common cutoffs!) ---
    out["pde_grid_conv_th045"] = compare_pair_exact(
        f"{BASE}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
        f"{BASE}/data/pde2/conv_K720_a03_N262144_th0.45_hist.csv",
    )
    out["pde_grid_conv_th070"] = compare_pair_exact(
        f"{BASE}/data/pde2/grid_lrpW10_N1e8_th0.70_hist.csv",
        f"{BASE}/data/pde2/check_lrpW10_th0.70_hires_hist.csv",
        ws=(0.1, 0.02, 0.005, 0.001, 0.0002, 0.0001),
    )
    out["pde_N_indep_th045"] = {
        "16k_vs_262k": compare_pair_exact(
            f"{BASE}/data/pde2/fast_lrpW10_N16384_th0.45_hist.csv",
            f"{BASE}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
        ),
        "262k_vs_1M": compare_pair_exact(
            f"{BASE}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
            f"{BASE}/data/pde2/fast_lrpW10_N1048576_th0.45_hist.csv",
        ),
    }
    out["pde_N_indep_th050"] = compare_pair_exact(
        f"{BASE}/data/pde2/check_lrpW10_N1e6_th0.50_hist.csv",
        f"{BASE}/data/pde2/grid_lrpW10_N1e8_th0.50_hist.csv",
        ws=(0.1, 0.05, 0.02, 0.005, 0.002, 0.001),
    )
    out["pde_vs_dsmc_lrpW10_th045"] = compare_pair_exact(
        f"{BASE}/data/pde2/fast_lrpW10_N262144_th0.45_hist.csv",
        f"{BASE}/data/dsmc/lrpW10_N2048_th0.45_hist.csv",
    )
    out["pde_evolveE_th040"] = compare_pair_exact(
        f"{BASE}/data/pde2/fast_lrpW10_N262144_th0.40_hist.csv",
        f"{BASE}/data/pde2/fixed_lrpW10eE_N262144_th0.40_hist.csv",
    )
    out["dsmc_evolveE_th040"] = compare_pair_exact(
        f"{BASE}/data/dsmc/lrpW10_N1024f_th0.40_hist.csv",
        f"{BASE}/data/dsmc/lrpW10eE_N1024_th0.40_hist.csv",
    )

    # --- 4. SJA (DSMC + PDE) vs Exact RRG Jacobi at EXACT common cutoffs & size scaling ---
    rrg_sja_cmp = {}
    for W in [10, 14, 18, 22]:
        rrg_sja_cmp[str(W)] = {
            "dsmc_vs_exact_N1024": compare_pair_exact(
                f"{BASE}/data/dsmc/rrg_N1024_W{W}_hist.csv",
                f"{BASE}/data/rrg/rrg_N1024_W{W}_hist.csv",
                ws=(0.5, 0.25, 0.15, 0.10, 0.05, 0.025),
            ),
            "pde1e6_vs_exact1024": compare_pair_exact(
                f"{BASE}/data/pde2/pde_rrg_N1e6_W{W}_hist.csv",
                f"{BASE}/data/rrg/rrg_N1024_W{W}_hist.csv",
                ws=(0.5, 0.25, 0.15, 0.10, 0.05, 0.025),
            ),
        }
    out["sja_vs_exact_rrg"] = rrg_sja_cmp

    # Size scaling of SJA vs Exact RRG at w = 0.025 (and 0.10, 0.05) for W=10, 22 (plus W=14, 18)
    sja_size = {}
    for W in [10, 14, 18, 22]:
        entries = []
        candidates = [
            ("SJA-DSMC", 512, f"{BASE}/data/dsmc/rrg_N512_W{W}_hist.csv"),
            ("SJA-DSMC", 1024, f"{BASE}/data/dsmc/rrg_N1024_W{W}_hist.csv"),
            ("SJA-DSMC", 2048, f"{BASE}/data/dsmc/rrg_N2048_W{W}_hist.csv"),
            ("SJA-DSMC", 4096, f"{BASE}/data/dsmc/rrg_N4096_W{W}_hist.csv"),
            ("SJA-PDE", 16384, f"{BASE}/data/pde2/pde_rrg_N16384_W{W}_hist.csv"),
            ("SJA-PDE", 1000000, f"{BASE}/data/pde2/pde_rrg_N1e6_W{W}_hist.csv"),
            ("Exact-RRG", 512, f"{BASE}/data/rrg/rrg_N512_W{W}_hist.csv"),
            ("Exact-RRG", 1024, f"{BASE}/data/rrg/rrg_N1024_W{W}_hist.csv"),
            ("Exact-RRG", 2048, f"{BASE}/data/rrg/rrg_N2048_W{W}_hist.csv"),
            ("Exact-RRG", 4096, f"{BASE}/data/rrg/rrg_N4096_W{W}_hist.csv"),
        ]
        for method, N, p in candidates:
            if not os.path.exists(p):
                continue
            h = load_hist(p)
            row = {"method": method, "N": N}
            for wt, tag in [(0.10, "0p10"), (0.05, "0p05"), (0.025, "0p025")]:
                row[f"nd_{tag}"] = interp_cum(h, wt, "n_dec_cum_over_N")
                row[f"nr1_{tag}"] = interp_cum(h, wt, "n_res1_cum_over_N")
            entries.append(row)
        sja_size[str(W)] = entries
    out["sja_rrg_size_scaling"] = sja_size

    # Interval-averaged rho_res1(ln w)/N at W=22 (and W=30, 45) testing runaway growth vs flat/decay
    intervals_22 = [(0.15, 0.30), (0.07, 0.15), (0.035, 0.07), (0.02, 0.035), (0.015, 0.02), (0.011, 0.015)]
    out["sja_rrg_W22_rho_res1"] = {
        "DSMC_N512": interval_avg_rho_res1(load_hist(f"{BASE}/data/dsmc/rrg_N512_W22_hist.csv"), intervals_22),
        "DSMC_N1024": interval_avg_rho_res1(load_hist(f"{BASE}/data/dsmc/rrg_N1024_W22_hist.csv"), intervals_22),
        "DSMC_N2048": interval_avg_rho_res1(load_hist(f"{BASE}/data/dsmc/rrg_N2048_W22_hist.csv"), intervals_22),
        "DSMC_N4096": interval_avg_rho_res1(load_hist(f"{BASE}/data/dsmc/rrg_N4096_W22_hist.csv"), intervals_22),
        "PDE_N1e6_K360": interval_avg_rho_res1(load_hist(f"{BASE}/data/pde2/pde_rrg_N1e6_W22_hist.csv"), intervals_22),
        "PDE_N1e6_K600": interval_avg_rho_res1(load_hist(f"{BASE}/data/pde2/pde_rrg_N1e6_W22_hires_hist.csv"), intervals_22),
        "Exact_N1024": interval_avg_rho_res1(load_hist(f"{BASE}/data/rrg/rrg_N1024_W22_hist.csv"), intervals_22),
        "PDE_N1e6_W30": interval_avg_rho_res1(load_hist(f"{BASE}/data/pde2/pde_rrg_N1e6_W30_hist.csv"), intervals_22),
        "PDE_N1e6_W45": interval_avg_rho_res1(load_hist(f"{BASE}/data/pde2/pde_rrg_N1e6_W45_hist.csv"), intervals_22),
    }

    # --- 5. Exact RRG Jacobi size scaling N=128..4096 (exact interpolated fixed-w counts!) ---
    rrg_table = []
    wb_fits = {}
    for W in [6, 8, 10, 12, 14, 15, 16, 17, 18, 19, 20, 22]:
        wbs = []
        for N in [128, 256, 512, 1024, 2048, 4096]:
            p = f"{BASE}/data/rrg/rrg_N{N}_W{W}_hist.csv"
            if not os.path.exists(p):
                continue
            h = load_hist(p)
            wt, th = compute_theta(h, smooth_sigma=1.5)
            od = np.argsort(-wt); wt, th = wt[od], th[od]
            m = wt < 0.70
            ib = int(np.argmin(th[m]))
            wb, thm = float(wt[m][ib]), float(th[m][ib])
            mr = (wt >= 0.05) & (wt <= 0.85)
            wpk = float(wt[mr][int(np.argmax(th[mr]))]) if np.any(mr) else None
            row = {
                "W": W, "N": N, "w_min": float(h["w_lo"].min()),
                "w_ramp_peak": wpk, "w_bounce": wb, "theta_min": thm,
                "nr1_0p05": interp_cum(h, 0.05, "n_res1_cum_over_N"),
                "nr1_0p01": interp_cum(h, 0.01, "n_res1_cum_over_N"),
                "nr1_0p005": interp_cum(h, 0.005, "n_res1_cum_over_N"),
                "nr1_0p002": interp_cum(h, 0.002, "n_res1_cum_over_N"),
                "nr1_end": float(h["n_res1_cum_over_N"][-1]),
                "nr1_end_se": float(h["n_res1_cum_se"][-1]) if "n_res1_cum_se" in h else None,
                "nr2_end": float(h["n_res2_cum_over_N"][-1]),
                "res2_over_res1": float(h["n_res2_cum_over_N"][-1] / max(h["n_res1_cum_over_N"][-1], 1e-30)),
            }
            rrg_table.append(row)
            if wb < 0.12:
                wbs.append((N, wb))
        if len(wbs) >= 3:
            lx = np.log([x[0] for x in wbs]); ly = np.log([x[1] for x in wbs])
            sl, ic = np.polyfit(lx, ly, 1)
            wb_fits[str(W)] = {"n": len(wbs), "exponent": float(sl), "prefactor": float(math.exp(ic)), "points": wbs}
    out["rrg_exact_table"] = rrg_table
    out["rrg_wbounce_fits"] = wb_fits

    # Random-sign check (exact common cutoffs)
    out["rrg_random_sign"] = {}
    for W in [14, 18]:
        out["rrg_random_sign"][str(W)] = compare_pair_exact(
            f"{BASE}/data/rrg/rrg_N512_W{W}_hist.csv",
            f"{BASE}/data/rrg/rrg_rs_N512_W{W}_hist.csv",
            ws=(0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.002),
        )

    # Fit n_res1(w=0.002)/N and n_res1(w=0.005)/N vs W_c - W (W_c = 18.1)
    out["rrg_nres_critical_fits"] = {}
    for N, col in [(1024, "nr1_0p002"), (2048, "nr1_0p002"), (4096, "nr1_0p005")]:
        pts = [(r["W"], r[col]) for r in rrg_table if r["N"] == N and r["W"] < 18.0 and r[col] is not None]
        if len(pts) >= 4:
            Ws = np.array([p[0] for p in pts], dtype=float)
            nrs = np.array([p[1] for p in pts], dtype=float)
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

    with open(f"{BASE}/final_tables.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {BASE}/final_tables.json", flush=True)

    # --- 6. Generate concise 2x2 summary figure ---
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.4))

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

        # (c) Full nonlinear Eq. (eqn:FullFlow) LRP W=10 beat-free theta(w) curves
        ax = axes[1, 0]
        for th0 in [0.40, 0.45, 0.50, 0.52, 0.54, 0.57, 0.60, 0.65, 0.70]:
            p = f"{BASE}/data/pde2/grid_lrpW10_N1e8_th{th0:.2f}_hist.csv"
            if os.path.exists(p):
                h = load_hist(p)
                w = h["w_mid"][:-1]
                rd = h["rho_dec_logw_over_N"][:-1]
                th_cd = 1.0 + np.log(rd[:-2] / rd[2:]) / np.log(w[:-2] / w[2:])
                wt = w[1:-1]
                m = wt <= 0.35
                ax.semilogx(wt[m], th_cd[m], label=f"θ0={th0:.2f}")
        ax.axhline(0, color="k", ls="--", lw=0.9)
        ax.set_ylim(-0.25, 0.55)
        ax.set_xlabel(r"$w$")
        ax.set_ylabel(r"$\theta(w)$ (beat-free PDE grid)")
        ax.set_title(r"(c) Full Eq. (eqn:FullFlow): LRP $W=10$ ($N=10^8$)")
        ax.legend(fontsize=7, ncol=2)
        ax.grid(alpha=0.3)

        # (d) RRG SJA size dependence vs Exact RRG (W=10 and W=22)
        ax = axes[1, 1]
        for label, p, ls, col in [
            ("Exact W=10 (N=1024)", f"{BASE}/data/rrg/rrg_N1024_W10_hist.csv", "-", "C0"),
            ("SJA-DSMC W=10 (N=1024)", f"{BASE}/data/dsmc/rrg_N1024_W10_hist.csv", "--", "C1"),
            ("SJA-DSMC W=10 (N=4096)", f"{BASE}/data/dsmc/rrg_N4096_W10_hist.csv", "-.", "C2"),
            ("SJA-PDE W=10 (N=1e6)", f"{BASE}/data/pde2/pde_rrg_N1e6_W10_hist.csv", ":", "C3"),
            ("Exact W=22 (N=1024)", f"{BASE}/data/rrg/rrg_N1024_W22_hist.csv", "-", "C4"),
            ("SJA-PDE W=22 (N=1e6)", f"{BASE}/data/pde2/pde_rrg_N1e6_W22_hist.csv", "--", "C5"),
        ]:
            if os.path.exists(p):
                h = load_hist(p)
                m = (h["w_lo"] >= 0.012) & (h["w_lo"] <= 0.5)
                ax.semilogx(h["w_lo"][m], h["n_dec_cum_over_N"][m], ls, color=col, lw=1.4, label=label)
        ax.axvline(0.025, color="gray", ls=":", lw=0.8)
        ax.set_xlabel(r"cutoff $w$")
        ax.set_ylabel(r"cumulative $n_{\mathrm{dec}}(w)/N$")
        ax.set_title(r"(d) RRG Exact Jacobi vs SJA ($W=10, 22$ size scaling)")
        ax.legend(fontsize=7, loc="upper right")
        ax.grid(alpha=0.3)

        fig.tight_layout()
        fig.savefig(f"{BASE}/figures/summary_PC006548.png", dpi=160)
        plt.close(fig)
        print(f"Wrote {BASE}/figures/summary_PC006548.png", flush=True)
    except Exception as e:
        print(f"Figure skipped: {e}", flush=True)

    # Compact console digest
    print("\n=== SJA vs Exact RRG (N=1024, w=0.025, exact cutoff) ===")
    for W in ["10", "14", "18", "22"]:
        r = [x for x in out["sja_vs_exact_rrg"][W]["dsmc_vs_exact_N1024"] if abs(x["w"] - 0.025) < 1e-9][0]
        print(f"  W={W}: nd {r['nd1']:.2f} / {r['nd2']:.2f} ({r['nd_ratio']:.2f}x) | nr1 {r['nr1']:.3f} / {r['nr2']:.3f} ({r['nr_ratio']:.2f}x)")
    print("=== RRG w_bounce fits ===", {k: (round(v["exponent"], 3), round(v["prefactor"], 3)) for k, v in wb_fits.items()})


if __name__ == "__main__":
    main()
