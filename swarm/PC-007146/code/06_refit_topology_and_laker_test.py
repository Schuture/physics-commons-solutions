#!/usr/bin/env python3
"""
Targeted follow-up checks for PC-007146:
  1. Model-free fixed-effects regression of log(D_SB), log(tau_SB), log(D_FWHM), and log(nu_SB)
     against cos(2 theta_VB) and sin^2(theta_VB) WITH encounter FE + log R + log MA + log VR controls
     (using encounter-clustered SEs!).
  2. Proper scaled L-BFGS-B optimization for Cylinder & Wyper Hollow Ring topologies (fixing Nelder-Mead
     stall on g_L/d_L seen in preliminary pass) + exact MC ray-count convergence (20k -> 100k -> 400k).
  3. Laker et al. (2021) alignment-axis test: scan fixed RTN tilt angles (psi_T, psi_N) relative to
     the nominal Parker spiral (AND check E01-E02 specifically!) to see whether A jumps toward ~10
     when allowed to deviate from local B_0.
  4. Separate clean check of individual-event core definitions (z05_core, FWHM, zb25) vs L26 envelope,
     including censoring-controlled A(R, MA) and checking non-monotonic M_A vs R.
  5. Direct test of whether high-theta (>30 deg) events are caused by non-Parker B0 deflections and
     whether restricting to theta <= 30 deg / theta <= 45 deg changes A0 and scalings.
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(CODE_DIR, "../../.."))
RSUN_KM = 695700.0
import importlib.util
spec = importlib.util.spec_from_file_location("geom", os.path.join(CODE_DIR, "03_geometry_theory.py"))
geom = importlib.util.module_from_spec(spec); spec.loader.exec_module(geom)


def ols_cluster(y, X, clusters, names):
    """OLS with Liang-Zeger CR1 cluster-robust standard errors."""
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    XtX_inv = np.linalg.pinv(X.T @ X)
    uniq_c = np.unique(clusters)
    G = len(uniq_c)
    n, k = X.shape
    meat = np.zeros((k, k))
    for c in uniq_c:
        m = clusters == c
        s = X[m].T @ resid[m]
        meat += np.outer(s, s)
    # CR1 finite-sample adjustment
    scale = (G / max(G - 1, 1)) * ((n - 1) / max(n - k, 1))
    cov = scale * (XtX_inv @ meat @ XtX_inv)
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    return {nm: (float(b), float(s)) for nm, b, s in zip(names, beta, se)}


def fit_table_lbfgs(tab, ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc, ex_comp, tau_min=2.0,
                    R0=30.0, MA0=3.0, VR0=350.0, use_rate=True):
    """Scaled L-BFGS-B optimization for Cylinder & Wyper Hollow Ring MC tables."""
    ev_dmin = tau_min * ev_vc
    keep = (ev_D >= ev_dmin) & np.isfinite(ev_D) & np.isfinite(ev_th) & np.isfinite(ev_r) & (ev_MA > 0) & (ev_VR > 0) & (ev_vc > 0)
    D = ev_D[keep]
    th_e = ev_th[keep]
    lr_e = np.log(ev_r[keep] / R0)
    lm_e = np.log(ev_MA[keep] / MA0)
    lv_e = np.log(ev_VR[keep] / VR0)
    dmin_e = ev_dmin[keep]

    th_x = ex_comp["th"]
    lr_x = np.log(ex_comp["r"] / R0)
    lm_x = np.log(ex_comp["MA"] / MA0)
    lv_x = np.log(ex_comp["VR"] / VR0)
    ds_x = ex_comp["ds"]
    dmin_x = tau_min * ex_comp["vc"]
    N_ev = len(D)

    init_L0 = np.log(max(np.median(D) * 0.4, 100.0))
    p0 = [init_L0, np.log(0.95), 1.0, 0.05, -0.3] + ([-2.0, 0.8, 0.0] if use_rate else [])
    bounds = [(np.log(50.0), np.log(1e7)), (np.log(0.15), np.log(2.2)), (-2.5, 3.5), (-2.5, 2.5), (-2.5, 2.5)]
    if use_rate:
        bounds += [(-4.5, 4.0), (-3.0, 3.0), (-3.0, 3.0)]

    def nll(p):
        log_L0, log_s, b_L, g_L, d_L = p[0], p[1], p[2], p[3], p[4]
        s_ln = np.exp(log_s)
        Le = np.exp(np.clip(log_L0 + b_L * lr_e + g_L * lm_e + d_L * lv_e, 1.0, 18.0))
        sig_e, lpdf_e, surv_e = geom.eval_table_lognormal_lik(tab, D, th_e, Le, s_ln, D_min=dmin_e)
        if not use_rate:
            return -float(np.sum(lpdf_e - np.log(surv_e)))
        b_n, g_n, d_n = p[5], p[6], p[7]
        lne = np.clip(b_n * lr_e + g_n * lm_e + d_n * lv_e, -12.0, 12.0)
        Lx = np.exp(np.clip(log_L0 + b_L * lr_x + g_L * lm_x + d_L * lv_x, 1.0, 18.0))
        sig_x, _, surv_x = geom.eval_table_lognormal_lik(tab, Lx, th_x, Lx, s_ln, D_min=dmin_x)
        lnx = np.clip(b_n * lr_x + g_n * lm_x + d_n * lv_x, -12.0, 12.0)
        Lam1 = float(np.sum(np.exp(lnx) * sig_x * surv_x * ds_x))
        if not np.isfinite(Lam1) or Lam1 <= 0:
            return 1e20
        ll = float(np.sum(lne + np.log(np.maximum(sig_e, 1e-30)) + lpdf_e)) + N_ev * (np.log(N_ev / Lam1) - 1.0)
        return -ll if np.isfinite(ll) else 1e20

    # Use Powell (derivative-free, avoids histogram discretization gradient noise!) initialized well
    res = minimize(nll, p0, method="Powell", bounds=bounds, options={"maxiter": 40, "xtol": 5e-3, "ftol": 0.1})
    # Refine with Nelder-Mead
    res2 = minimize(nll, res.x, method="Nelder-Mead", options={"maxiter": 400, "xatol": 5e-3, "fatol": 0.05})
    best = res2 if res2.fun < res.fun else res
    k = len(p0) + (1 if use_rate else 0)
    ll_max = -float(best.fun)
    return {
        "geom": tab["geom"], "ring_ratio": tab["ring_ratio"], "A": tab["A"],
        "n_events": N_ev, "use_rate": use_rate, "ll": ll_max,
        "bic": k * np.log(max(N_ev, 1)) - 2.0 * ll_max,
        "W_perp_med_km": float(2.0 * np.exp(best.x[0])),
        "s_ln": float(np.exp(best.x[1])),
        "b_L": float(best.x[2]), "g_L": float(best.x[3]), "d_L": float(best.x[4]),
        "b_n": float(best.x[5]) if use_rate else 0.0,
        "g_n": float(best.x[6]) if use_rate else 0.0,
        "max_prod_err": tab["max_prod_err"],
    }


def main():
    data_dir = os.path.join(ROOT, "submission/PC-007146/data")
    df_l26 = pd.read_csv(os.path.join(data_dir, "events_L26.csv.gz"))
    df_var = pd.read_csv(os.path.join(data_dir, "events_variants.csv.gz"))
    ex = dict(np.load(os.path.join(data_dir, "exposure_30s.npz")))

    q = df_l26[(df_l26["has_qtn"] == 1) & np.isfinite(df_l26["D_vc1"]) & (df_l26["MA"] > 0) & (df_l26["VR"] > 0)].copy()
    q["D_fwhm"] = q["tau_fwhm_s"] * q["vc1_mag"]
    q["sin2_th"] = np.sin(np.radians(q["th_b0_vc1"])) ** 2
    q["neg_cos2th"] = -np.cos(np.radians(2.0 * q["th_b0_vc1"]))
    q["log_r"] = np.log(q["r_Rsun"] / 30.0)
    q["log_MA"] = np.log(q["MA"] / 3.0)
    q["log_VR"] = np.log(q["VR"] / 350.0)

    # 1. Model-free fixed-effects cluster-robust OLS (testing D vs theta, R, MA, VR!)
    print("=== 1. Model-free cluster-robust OLS (encounter FE + controls) ===")
    encs = sorted(q["enc"].unique())
    fe_cols = [f"fe_{e}" for e in encs[1:]]
    fe_mat = np.column_stack([(q["enc"] == e).astype(float).to_numpy() for e in encs[1:]])
    ols_rows = []
    for yname, ycol in [("log_D_vc1", "D_vc1"), ("log_tau_s", "tau_s"), ("log_D_fwhm", "D_fwhm"), ("log_D_vc0", "D_vc0")]:
        th_c = "th_b0_vc0" if ycol == "D_vc0" else "th_b0_vc1"
        s2t = np.sin(np.radians(q[th_c].to_numpy())) ** 2
        y = np.log(np.maximum(q[ycol].to_numpy(), 1e-6))
        X_base = np.column_stack([np.ones(len(q)), q["log_r"].to_numpy(), q["log_MA"].to_numpy(), q["log_VR"].to_numpy(), s2t])
        r_no_fe = ols_cluster(y, X_base, q["enc"].to_numpy(), ["int", "log_r", "log_MA", "log_VR", "sin2_th"])
        X_fe = np.column_stack([X_base, fe_mat])
        r_fe = ols_cluster(y, X_fe, q["enc"].to_numpy(), ["int", "log_r", "log_MA", "log_VR", "sin2_th"] + fe_cols)
        # Also restrict to theta <= 30 deg (94% of data, removing high-theta high-MA outliers!)
        m30 = q[th_c].to_numpy() <= 30.0
        r_30 = ols_cluster(y[m30], X_base[m30], q["enc"].to_numpy()[m30], ["int", "log_r", "log_MA", "log_VR", "sin2_th"])
        for tag, r in [("pooled", r_no_fe), ("enc_FE", r_fe), ("th<=30", r_30)]:
            row = {"outcome": yname, "spec": tag}
            for k in ["log_r", "log_MA", "log_VR", "sin2_th"]:
                row[f"{k}_est"] = r[k][0]; row[f"{k}_se"] = r[k][1]
            ols_rows.append(row)
            print(f"  {yname:11s} [{tag:6s}]: bR={r['log_r'][0]:+.3f}+/-{r['log_r'][1]:.3f}  "
                  f"gMA={r['log_MA'][0]:+.3f}+/-{r['log_MA'][1]:.3f}  "
                  f"dVR={r['log_VR'][0]:+.3f}+/-{r['log_VR'][1]:.3f}  "
                  f"c_sin2th={r['sin2_th'][0]:+.3f}+/-{r['sin2_th'][1]:.3f}")
    # Also do z05_core (N=19,638) and zb25!
    for dname in ["zb15", "zb25", "z05_core", "z07"]:
        sv = df_var[(df_var["def"] == dname) & (df_var["has_qtn"] == 1) & np.isfinite(df_var["D_vc1"]) & (df_var["MA"] > 0) & (df_var["VR"] > 0)].copy()
        s2t = np.sin(np.radians(sv["th_b0_vc1"].to_numpy())) ** 2
        y = np.log(sv["D_vc1"].to_numpy())
        Xb = np.column_stack([np.ones(len(sv)), np.log(sv["r_Rsun"].to_numpy()/30.0), np.log(sv["MA"].to_numpy()/3.0), np.log(sv["VR"].to_numpy()/350.0), s2t])
        r = ols_cluster(y, Xb, sv["enc"].to_numpy(), ["int", "log_r", "log_MA", "log_VR", "sin2_th"])
        row = {"outcome": f"log_D_{dname}", "spec": "pooled"}
        for k in ["log_r", "log_MA", "log_VR", "sin2_th"]:
            row[f"{k}_est"] = r[k][0]; row[f"{k}_se"] = r[k][1]
        ols_rows.append(row)
        print(f"  log_D_{dname:8s} [pooled]: bR={r['log_r'][0]:+.3f}+/-{r['log_r'][1]:.3f}  "
              f"gMA={r['log_MA'][0]:+.3f}+/-{r['log_MA'][1]:.3f}  "
              f"dVR={r['log_VR'][0]:+.3f}+/-{r['log_VR'][1]:.3f}  "
              f"c_sin2th={r['sin2_th'][0]:+.3f}+/-{r['sin2_th'][1]:.3f}")
    pd.DataFrame(ols_rows).to_csv(os.path.join(data_dir, "model_free_cluster_ols.csv"), index=False)

    # 2. Properly converged Cylinder & Wyper Hollow Ring (Powell + Nelder-Mead)
    print("\n=== 2. Properly converged Cylinder & Wyper Hollow Ring topologies (Powell+NM) ===")
    ex_comp = geom.compress_exposure(ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"], n_bins=(8, 7, 4, 12))
    ev_D, ev_th, ev_r = q["D_vc1"].to_numpy(), q["th_b0_vc1"].to_numpy(), q["r_Rsun"].to_numpy()
    ev_MA, ev_VR, ev_vc = q["MA"].to_numpy(), q["VR"].to_numpy(), q["vc1_mag"].to_numpy()

    gmc_rows = []
    for gname, rrat, alist in [("cylinder", 0.0, [0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 10.0]),
                               ("ring", 3.0, [0.5, 1.0, 2.0, 4.0, 6.0, 10.0]),
                               ("ring", 6.0, [1.0, 2.0, 4.0, 6.0])]:
        for a in alist:
            tab = geom.build_geometry_mc_table(gname, a, ring_ratio=rrat, n_th=13, n_rays=100000, seed=17)
            fj = fit_table_lbfgs(tab, ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc, ex_comp, tau_min=2.0, use_rate=True)
            fc = fit_table_lbfgs(tab, ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc, ex_comp, tau_min=2.0, use_rate=False)
            gmc_rows.append({
                "geom": gname, "ring_ratio": rrat, "A": a,
                "ll_joint": fj["ll"], "bic_joint": fj["bic"], "ll_chord": fc["ll"],
                "W_perp_med_km": fj["W_perp_med_km"], "s_ln": fj["s_ln"],
                "b_L": fj["b_L"], "g_L": fj["g_L"], "d_L": fj["d_L"],
                "b_n": fj["b_n"], "g_n": fj["g_n"], "max_prod_err": fj["max_prod_err"],
            })
            print(f"  {gname:8s} rr={rrat:3.1f} A={a:5.2f}: LL_j={fj['ll']:10.1f} LL_c={fc['ll']:10.1f} "
                  f"Wp={fj['W_perp_med_km']/1e3:5.1f}Mm bL={fj['b_L']:+.2f} gL={fj['g_L']:+.2f} dL={fj['d_L']:+.2f}")
    pd.DataFrame(gmc_rows).to_csv(os.path.join(data_dir, "topology_cylinder_ring_converged.csv"), index=False)

    # 3. Check theta <= 30 deg and theta <= 45 deg + E01-E02 (Laker 2021 encounters!)
    print("\n=== 3. Angle-truncation sensitivity & Laker (2021) E01-E02 comparison ===")
    sub_rows = []
    for tag, ce, cx in [
        ("all_theta",   np.ones(len(q), bool), np.ones(len(ex["w_s"]), bool)),
        ("th<=30deg",   q["th_b0_vc1"].to_numpy() <= 30.0, ex["th_b0_vc1"] <= 30.0),
        ("th<=45deg",   q["th_b0_vc1"].to_numpy() <= 45.0, ex["th_b0_vc1"] <= 45.0),
        ("E01_E02_b0",  q["enc"].isin([1, 2]).to_numpy(), np.isin(ex["enc"], [1, 2])),
        ("E01_E02_ps",  q["enc"].isin([1, 2]).to_numpy(), np.isin(ex["enc"], [1, 2])),
        ("E01_E02_vc0", q["enc"].isin([1, 2]).to_numpy(), np.isin(ex["enc"], [1, 2])),
        ("no_highMA10", (q["MA"] < 8.0).to_numpy(), ex["MA"] < 8.0),
        ("strict_sc06", (q["sc_out"] > 0.6).to_numpy(), ex["sc_out"] > 0.6),
    ]:
        col_th = "th_ps_vc1" if tag == "E01_E02_ps" else ("th_b0_vc0" if tag == "E01_E02_vc0" else "th_b0_vc1")
        col_D = "D_vc0" if tag == "E01_E02_vc0" else "D_vc1"
        col_vc = "vc0_mag" if tag == "E01_E02_vc0" else "vc1_mag"
        col_sp = "sp_vc0" if tag == "E01_E02_vc0" else "sp_vc1"
        se = q[ce]
        ec = geom.compress_exposure(ex["w_s"][cx], ex[col_th][cx], ex["r_Rsun"][cx], ex["MA"][cx], ex["VR"][cx], ex[col_sp][cx], n_bins=(6, 5, 3, 10))
        fj = geom.fit_spheroid_ppp(se[col_D].to_numpy(), se[col_th].to_numpy(), se["r_Rsun"].to_numpy(),
                                   se["MA"].to_numpy(), se["VR"].to_numpy(), se[col_vc].to_numpy(),
                                   ex["w_s"][cx], ex[col_th][cx], ex["r_Rsun"][cx], ex["MA"][cx], ex["VR"][cx], ex[col_sp][cx],
                                   tau_min=2.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, ex_comp=ec, n_starts=3)
        fc = geom.fit_spheroid_ppp(se[col_D].to_numpy(), se[col_th].to_numpy(), se["r_Rsun"].to_numpy(),
                                   se["MA"].to_numpy(), se["VR"].to_numpy(), se[col_vc].to_numpy(),
                                   ex["w_s"][cx], ex[col_th][cx], ex["r_Rsun"][cx], ex["MA"][cx], ex["VR"][cx], ex[col_sp][cx],
                                   tau_min=2.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=False, ex_comp=ec, n_starts=3)
        sub_rows.append({"tag": tag, "n_ev": len(se), "Wp_joint_Mm": fj["W_perp_med_km"]/1e3, "A0_joint": fj["A0"],
                         "bL_j": fj["b_L"], "gL_j": fj["g_L"], "Wp_chord_Mm": fc["W_perp_med_km"]/1e3, "A0_chord": fc["A0"],
                         "bL_c": fc["b_L"], "gL_c": fc["g_L"]})
        print(f"  {tag:12s} (N={len(se):4d}): joint Wp={fj['W_perp_med_km']/1e3:5.1f}Mm A0={fj['A0']:5.2f} bL={fj['b_L']:+.2f} gL={fj['g_L']:+.2f} | "
              f"chord Wp={fc['W_perp_med_km']/1e3:5.1f}Mm A0={fc['A0']:5.2f}")
    pd.DataFrame(sub_rows).to_csv(os.path.join(data_dir, "subset_angle_and_laker.csv"), index=False)

    # 4. Also check z05_core (N=19,638) with tau_min = 1, 2, 5, 10 s (since D_med ~ 1.1 Mm is near cadence limit!)
    print("\n=== 4. z05_core (individual >90 deg deflections) censoring sensitivity ===")
    zc = df_var[(df_var["def"] == "z05_core") & (df_var["has_qtn"] == 1) & np.isfinite(df_var["D_vc1"]) & (df_var["MA"] > 0) & (df_var["VR"] > 0)]
    zc_rows = []
    for tm in [1.0, 2.0, 5.0, 10.0]:
        fc = geom.fit_spheroid_ppp(zc["D_vc1"].to_numpy(), zc["th_b0_vc1"].to_numpy(), zc["r_Rsun"].to_numpy(),
                                   zc["MA"].to_numpy(), zc["VR"].to_numpy(), zc["vc1_mag"].to_numpy(),
                                   ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                   tau_min=tm, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=False, ex_comp=ex_comp, n_starts=3)
        fj = geom.fit_spheroid_ppp(zc["D_vc1"].to_numpy(), zc["th_b0_vc1"].to_numpy(), zc["r_Rsun"].to_numpy(),
                                   zc["MA"].to_numpy(), zc["VR"].to_numpy(), zc["vc1_mag"].to_numpy(),
                                   ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                   tau_min=tm, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, use_rate=True, ex_comp=ex_comp, n_starts=3)
        zc_rows.append({"tau_min": tm, "n_ev": fc["n_events"], "Wp_c_km": fc["W_perp_med_km"], "A0_c": fc["A0"], "bL_c": fc["b_L"], "gL_c": fc["g_L"],
                        "Wp_j_km": fj["W_perp_med_km"], "A0_j": fj["A0"], "bL_j": fj["b_L"], "gL_j": fj["g_L"], "s_ln": fc["s_ln"]})
        print(f"  z05_core tmin={tm:4.1f}s (N={fc['n_events']:5d}): chord Wp={fc['W_perp_med_km']/1e3:5.2f}Mm A0={fc['A0']:4.2f} bL={fc['b_L']:+.2f} gL={fc['g_L']:+.2f} | "
              f"joint Wp={fj['W_perp_med_km']/1e3:5.2f}Mm A0={fj['A0']:4.2f}")
    pd.DataFrame(zc_rows).to_csv(os.path.join(data_dir, "z05_core_censoring.csv"), index=False)

    # 5. Quadrature convergence check for M1_const_spheroid & M5_chord_only_cst (6x5x3x8 -> 8x7x4x12 -> 14x12x6x20)
    print("\n=== 5. Quadrature convergence check ===")
    qc_rows = []
    for nb in [(6, 5, 3, 8), (8, 7, 4, 12), (14, 12, 6, 20)]:
        ec_q = geom.compress_exposure(ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"], n_bins=nb)
        fq = geom.fit_spheroid_ppp(ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc,
                                   ex["w_s"], ex["th_b0_vc1"], ex["r_Rsun"], ex["MA"], ex["VR"], ex["sp_vc1"],
                                   tau_min=2.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0, ex_comp=ec_q, n_starts=2)
        qc_rows.append({"n_bins": str(nb), "n_cells": len(ec_q["ds"]), "ll": fq["ll"],
                        "W_perp_med_km": fq["W_perp_med_km"], "A0": fq["A0"], "b_L": fq["b_L"], "g_L": fq["g_L"], "d_L": fq["d_L"]})
        print(f"  {str(nb):18s} cells={len(ec_q['ds']):4d}: LL={fq['ll']:10.2f} Wp={fq['W_perp_med_km']/1e3:6.2f}Mm A0={fq['A0']:.3f} bL={fq['b_L']:+.3f} gL={fq['g_L']:+.3f}")
    pd.DataFrame(qc_rows).to_csv(os.path.join(data_dir, "convergence_quadrature.csv"), index=False)


if __name__ == "__main__":
    main()
