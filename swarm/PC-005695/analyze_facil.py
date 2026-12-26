#!/usr/bin/env python3
"""
Master statistical analysis & figure generator for PC-005695:
Causal rotational dynamic facilitation & early excess-wing decomposition
in the Simon-Barrat-Berthier (PRX 16, 011035, 2026) triangular molecular glass former.

All error bars use parent-level (or trigger-level for interventional) bootstrap
resampling (2000 replicates) so correlated pairs within a parent never inflate significance.
"""
import glob
import json
import math
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import UnivariateSpline

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def boot_ratio(num_arr, den_arr, n_boot=2000, seed=12345, add_one=False):
    """Parent-level bootstrap for pooled ratio sum(num)/sum(den) (+1 if add_one)."""
    num_arr = np.asarray(num_arr, dtype=float)
    den_arr = np.asarray(den_arr, dtype=float)
    n = len(num_arr)
    if n == 0 or np.sum(den_arr) <= 1e-15:
        return (1.0 if add_one else 0.0), 0.0, (1.0 if add_one else 0.0), (1.0 if add_one else 0.0)
    est = np.sum(num_arr) / np.sum(den_arr) + (1.0 if add_one else 0.0)
    if n == 1:
        return float(est), 0.0, float(est), float(est)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    sn = np.sum(num_arr[idx], axis=1)
    sd = np.sum(den_arr[idx], axis=1)
    valid = sd > 1e-15
    vals = (sn[valid] / sd[valid]) + (1.0 if add_one else 0.0)
    return float(est), float(np.std(vals, ddof=1)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def boot_mean(arr, n_boot=2000, seed=12345):
    arr = np.asarray(arr, dtype=float)
    n = len(arr)
    if n == 0:
        return 0.0, 0.0, 0.0, 0.0
    est = float(np.mean(arr))
    if n == 1:
        return est, 0.0, est, est
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    vals = np.mean(arr[idx], axis=1)
    return est, float(np.std(vals, ddof=1)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def compute_chi_pp(t_arr, c2_arr, omega_grid):
    """
    Simon et al. (PRX 16, 011035, 2026) Sec. VI.A susceptibility estimator:
      G(ln tau) = -dC2(tau)/d(ln tau)
      chi''(omega) = int G(ln tau) * [omega*tau / (1 + (omega*tau)^2)] d(ln tau)
    Uses cubic smoothing spline on (ln t, C2) for noise-free differentiation.
    """
    t = np.asarray(t_arr, dtype=float)
    c2 = np.asarray(c2_arr, dtype=float)
    m = (t > 0) & np.isfinite(c2)
    lt = np.log(t[m])
    y = c2[m]
    # Smooth monotone-friendly spline in log-time
    spl = UnivariateSpline(lt, y, k=3, s=len(lt) * 1e-7)
    lt_fine = np.linspace(lt.min(), lt.max(), 400)
    tau_fine = np.exp(lt_fine)
    G = np.maximum(0.0, -spl.derivative(1)(lt_fine))
    dlt = lt_fine[1] - lt_fine[0]
    chi = np.zeros_like(omega_grid, dtype=float)
    for k, w in enumerate(omega_grid):
        wt = w * tau_fine
        chi[k] = np.sum(G * (wt / (1.0 + wt * wt))) * dlt
    return chi


def fit_powerlaw_sigma(t_arr, y_arr, tmin, tmax):
    m = (t_arr >= tmin) & (t_arr <= tmax) & (y_arr > 0)
    if np.sum(m) < 3:
        return np.nan, np.nan
    lx = np.log(t_arr[m])
    ly = np.log(y_arr[m])
    slope, intercept = np.polyfit(lx, ly, 1)
    return float(slope), float(intercept)


def boot_phi_exact(cov_arr, null_arr, K_eff, n_boot=2000, seed=12345):
    """
    Exact finite-K unbiased non-negative causal facilitation ratio:
      p_ab   = null + ((K-1)/K) * cov   (exact unbiased E[p_ab] = P(A,B))
      p_null = null - (1/K) * cov       (exact unbiased E[p_null] = P(A)P(B), always >= 0)
      Phi    = sum(p_ab) / sum(p_null)  (identically 1 under pure propensity, >= 0 always).
    """
    cov = np.asarray(cov_arr, dtype=float)
    nul = np.asarray(null_arr, dtype=float)
    p_ab = np.maximum(0.0, nul + ((K_eff - 1.0) / K_eff) * cov)
    p_nu = np.maximum(0.0, nul - (1.0 / K_eff) * cov)
    return boot_ratio(p_ab, p_nu, n_boot=n_boot, seed=seed, add_one=False)


def safe_read_csv(path):
    if not os.path.exists(path) or os.path.getsize(path) < 20:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()


def summarize_iso_dataset(tag, prefix):
    fac_path = f"{prefix}_facil_by_parent.csv"
    tr_path = f"{prefix}_timeres_by_parent.csv"
    dir_path = f"{prefix}_directional_by_parent.csv"
    wing_path = f"{prefix}_wing_by_parent.csv"
    df_f = safe_read_csv(fac_path)
    if df_f.empty:
        return None
    df_tr = safe_read_csv(tr_path)
    df_d = safe_read_csv(dir_path)
    df_w = safe_read_csv(wing_path)

    K_max = int(df_f["K_used"].max())
    n_parents = int(df_f["parent"].nunique())
    out = {"tag": tag, "K_max": K_max, "n_parents": n_parents, "facil": [], "facil_shell1": [], "timeres": [], "directional": [], "wing": {}}

    # 1. Symmetric Chacko facilitation summary
    for (K_u, dt, cs, cd, rb), g in df_f.groupby(["K_used", "dt", "ch_src", "ch_dst", "rbin"]):
        phi, phi_se, phi_lo, phi_hi = boot_phi_exact(g["cov_sum"], g["null_sum"], float(K_u))
        dr, dr_se, dr_lo, dr_hi = boot_mean(g["Delta_R"])
        cphi, cphi_se, _, _ = boot_ratio(g["chacko_pair_phi"] * g["chacko_npairs"], g["chacko_npairs"], add_one=False)
        pin, pin_se, _, _ = boot_ratio(g["Pin_num"], g["Pin_den"], add_one=False)
        pnear, pnear_se, _, _ = boot_ratio(g["Pnear_num"], g["Pnear_den"], add_one=False)
        pin_ratio = (pin / pnear) if pnear > 1e-12 else np.nan
        if np.sum(g["Pin_den"]) > 0 and np.sum(g["Pnear_den"]) > 0:
            rng = np.random.default_rng(777)
            nn = len(g)
            idx = rng.integers(0, nn, size=(2000, nn))
            pn_v = np.sum(g["Pin_num"].values[idx], axis=1) / np.maximum(1e-15, np.sum(g["Pin_den"].values[idx], axis=1))
            pr_v = np.sum(g["Pnear_num"].values[idx], axis=1) / np.maximum(1e-15, np.sum(g["Pnear_den"].values[idx], axis=1))
            ok = pr_v > 1e-12
            pin_ratio_se = float(np.std(pn_v[ok] / pr_v[ok], ddof=1)) if np.any(ok) else 0.0
        else:
            pin_ratio_se = 0.0
        # Exact non-negative entrainment ratio (entrain_num = null + cov, entrain_den = null)
        ent_cov = g["entrain_num"] - g["entrain_den"]
        ent, ent_se, _, _ = boot_phi_exact(ent_cov, g["entrain_den"], float(K_u))
        out["facil"].append({
            "K_used": int(K_u), "dt": float(dt), "ch_src": int(cs), "ch_dst": int(cd),
            "rbin": int(rb), "r_lo": float(g["r_lo"].iloc[0]), "r_hi": float(g["r_hi"].iloc[0]),
            "r_mid": 0.5 * float(g["r_lo"].iloc[0] + g["r_hi"].iloc[0]),
            "p_src": float(g["p_src_mean"].mean()), "p_dst": float(g["p_dst_mean"].mean()),
            "Phi_df": phi, "Phi_se": phi_se, "Phi_ci": [phi_lo, phi_hi],
            "Delta_R": dr, "Delta_R_se": dr_se, "Delta_R_ci": [dr_lo, dr_hi],
            "chacko_phi": cphi, "chacko_se": cphi_se, "chacko_npairs": int(g["chacko_npairs"].sum()),
            "Pin": pin, "Pin_se": pin_se, "Pnear": pnear, "Pnear_se": pnear_se,
            "Pin_over_Pnear": float(pin_ratio) if np.isfinite(pin_ratio) else None, "Pin_over_Pnear_se": pin_ratio_se,
            "Phi_entrain": ent, "Phi_entrain_se": ent_se,
        })

    # 1b. Pooled first-coordination-shell summary: r < 1.8 (rbins 0,1) and r < 2.3 (rbins 0,1,2, full 1st shell to g_cm min 2.15!)
    for shell_lbl, rbins in [("r<1.8", [0, 1]), ("r<2.3", [0, 1, 2])]:
        sub_s = df_f[df_f["rbin"].isin(rbins)]
        for (K_u, dt, cs, cd), g in sub_s.groupby(["K_used", "dt", "ch_src", "ch_dst"]):
            g = g.copy()
            g["cphi_w"] = g["chacko_pair_phi"] * g["chacko_npairs"]
            gp = g.groupby("parent", as_index=False).agg({
                "cov_sum": "sum", "null_sum": "sum", "n_pairs": "sum",
                "entrain_num": "sum", "entrain_den": "sum",
                "Pin_num": "sum", "Pin_den": "sum", "Pnear_num": "sum", "Pnear_den": "sum",
                "chacko_npairs": "sum", "cphi_w": "sum",
            })
            # Pair-weighted Delta_R per parent
            dr_p = g.groupby("parent").apply(lambda x: np.sum(x["Delta_R"] * x["n_pairs"]) / max(1, np.sum(x["n_pairs"])), include_groups=False).values
            phi, phi_se, phi_lo, phi_hi = boot_phi_exact(gp["cov_sum"], gp["null_sum"], float(K_u))
            dr, dr_se, _, _ = boot_mean(dr_p)
            cphi, cphi_se, _, _ = boot_ratio(gp["cphi_w"], gp["chacko_npairs"], add_one=False)
            ent, ent_se, _, _ = boot_phi_exact(gp["entrain_num"] - gp["entrain_den"], gp["entrain_den"], float(K_u))
            pin, pin_se, _, _ = boot_ratio(gp["Pin_num"], gp["Pin_den"], add_one=False)
            pnear, pnear_se, _, _ = boot_ratio(gp["Pnear_num"], gp["Pnear_den"], add_one=False)
            out["facil_shell1"].append({
                "shell": shell_lbl, "K_used": int(K_u), "dt": float(dt), "ch_src": int(cs), "ch_dst": int(cd),
                "Phi_df": phi, "Phi_se": phi_se, "Phi_ci": [phi_lo, phi_hi],
                "Delta_R": dr, "Delta_R_se": dr_se,
                "chacko_phi": cphi, "chacko_se": cphi_se, "chacko_npairs": int(gp["chacko_npairs"].sum()),
                "Phi_entrain": ent, "Phi_entrain_se": ent_se,
                "Pin": pin, "Pin_se": pin_se, "Pnear": pnear, "Pnear_se": pnear_se,
            })

    # 2. Time-resolved propagation summary (for apples-to-apples interventional calibration!)
    if not df_tr.empty:
        for (dt0, tlag, rb), g in df_tr.groupby(["dt0", "tlag", "rbin"]):
            phi, phi_se, _, _ = boot_phi_exact(g["cov_sum"], g["null_sum"], float(K_max))
            dr, dr_se, _, _ = boot_mean(g["Delta_R"])
            pc, pc_se, _, _ = boot_ratio(g["P_cond_num"], g["P_cond_den"], add_one=False)
            p0, p0_se, _, _ = boot_ratio(g["P_ctrl_num"], g["P_ctrl_den"], add_one=False)
            out["timeres"].append({
                "dt0": float(dt0), "tlag": float(tlag), "rbin": int(rb),
                "r_mid": 0.5 * float(g["r_lo"].iloc[0] + g["r_hi"].iloc[0]),
                "Phi_df": phi, "Phi_se": phi_se, "Delta_R": dr, "Delta_R_se": dr_se,
                "P_cond": pc, "P_ctrl": p0
            })

    # 3. Directional anisotropy summary
    if not df_d.empty:
        for (dt, ax, cb), g in df_d.groupby(["dt", "axis_type", "cos2_bin"]):
            phi, phi_se, _, _ = boot_phi_exact(g["cov_sum"], g["null_sum"], float(K_max))
            dr, dr_se, _, _ = boot_mean(g["Delta_R"])
            out["directional"].append({
                "dt": float(dt), "axis_type": ax, "cos2_bin": int(cb),
                "cos2_mid": 0.125 + 0.25 * int(cb),
                "Phi_df": phi, "Phi_se": phi_se, "Delta_R": dr, "Delta_R_se": dr_se
            })

    # 4. Wing & 3-way propensity-controlled early-mobility decomposition + exponent sigma(T) shift!
    if not df_w.empty:
        times = sorted(df_w["t"].unique())
        rows_w = []
        for tv in times:
            g = df_w[df_w["t"] == tv]
            fm, fm_se, _, _ = boot_mean(g["fmob"])
            c2, c2_se, _, _ = boot_mean(g["C2"])
            f_seq_ex = g["f_seq_r18"] - g["f_seq_shuf_r18"]
            f_coj_ex = g["f_coj_r18"] - g["f_coj_shuf_r18"]
            f_any_ex = g["f_any_r18"] - g["f_any_shuf_r18"]
            f_any23_ex = g["f_any_r23"] - g["f_any_shuf_r23"]
            f_prim = g["fmob"] - f_any_ex
            f_prim23 = g["fmob"] - f_any23_ex
            dc2_ex18 = g["dC2_any_r18"] - g["dC2_any_shuf_r18"]
            dc2_ex23 = g["dC2_any_r23"] - g["dC2_any_shuf_r23"]
            dc2_seq18 = g["dC2_seq_r18"] - g["dC2_seq_shuf_r18"]

            sq, sq_se, _, _ = boot_mean(f_seq_ex)
            cj, cj_se, _, _ = boot_mean(f_coj_ex)
            an, an_se, _, _ = boot_mean(f_any_ex)
            an23, an23_se, _, _ = boot_mean(f_any23_ex)
            pr, pr_se, _, _ = boot_mean(f_prim)
            frac18, frac18_se, _, _ = boot_ratio(f_any_ex, g["fmob"], add_one=False)
            frac_seq18, frac_seq18_se, _, _ = boot_ratio(f_seq_ex, g["fmob"], add_one=False)
            frac_coj18, frac_coj18_se, _, _ = boot_ratio(f_coj_ex, g["fmob"], add_one=False)
            frac23, frac23_se, _, _ = boot_ratio(f_any23_ex, g["fmob"], add_one=False)
            c2_prim, _, _, _ = boot_mean(g["C2"] + dc2_ex18)
            c2_prim23, _, _, _ = boot_mean(g["C2"] + dc2_ex23)
            c2_noseq, _, _, _ = boot_mean(g["C2"] + dc2_seq18)
            rows_w.append({
                "t": float(tv), "C2": c2, "C2_se": c2_se,
                "C2_prim18": c2_prim, "C2_prim23": c2_prim23, "C2_noseq18": c2_noseq,
                "fmob": fm, "fmob_se": fm_se,
                "f_prim18": pr, "f_prim18_se": pr_se, "f_prim23": float(np.mean(f_prim23)),
                "df_seq18": sq, "df_seq18_se": sq_se, "df_coj18": cj, "df_coj18_se": cj_se,
                "df_causal18": an, "df_causal18_se": an_se, "df_causal23": an23, "df_causal23_se": an23_se,
                "F_causal18": frac18, "F_causal18_se": frac18_se,
                "F_seq18": frac_seq18, "F_seq18_se": frac_seq18_se,
                "F_coj18": frac_coj18, "F_coj18_se": frac_coj18_se,
                "F_causal23": frac23, "F_causal23_se": frac23_se,
                "dC2_causal18": float(np.mean(dc2_ex18)), "dC2_causal23": float(np.mean(dc2_ex23)),
            })

        # Fit power-law exponents sigma_real vs sigma_prim over post-caging window t in [4.0, tmax]
        # with parent-level bootstrap error bars on sigma_real, sigma_prim, and Delta_sigma!
        parents = sorted(df_w["parent"].unique())
        t_arr = np.array([r["t"] for r in rows_w])
        tmin_fit, tmax_fit = 4.0, float(t_arr.max())
        sig_real, _ = fit_powerlaw_sigma(t_arr, np.array([r["fmob"] for r in rows_w]), tmin_fit, tmax_fit)
        sig_prim18, _ = fit_powerlaw_sigma(t_arr, np.array([r["f_prim18"] for r in rows_w]), tmin_fit, tmax_fit)
        sig_prim23, _ = fit_powerlaw_sigma(t_arr, np.array([r["f_prim23"] for r in rows_w]), tmin_fit, tmax_fit)
        sig_noseq18, _ = fit_powerlaw_sigma(t_arr, np.array([r["fmob"] - r["df_seq18"] for r in rows_w]), tmin_fit, tmax_fit)

        # Bootstrap across parents for exact CI on Delta_sigma = sigma_real - sigma_prim!
        rng_b = np.random.default_rng(2026)
        nP = len(parents)
        mat_fm = np.zeros((nP, len(t_arr)))
        mat_p18 = np.zeros((nP, len(t_arr)))
        mat_p23 = np.zeros((nP, len(t_arr)))
        mat_ns18 = np.zeros((nP, len(t_arr)))
        for ip, p in enumerate(parents):
            gp = df_w[df_w["parent"] == p].sort_values("t")
            mat_fm[ip] = gp["fmob"].values
            mat_p18[ip] = gp["fmob"].values - (gp["f_any_r18"].values - gp["f_any_shuf_r18"].values)
            mat_p23[ip] = gp["fmob"].values - (gp["f_any_r23"].values - gp["f_any_shuf_r23"].values)
            mat_ns18[ip] = gp["fmob"].values - (gp["f_seq_r18"].values - gp["f_seq_shuf_r18"].values)
        b_sr, b_sp18, b_ds18, b_ds23, b_dns18 = [], [], [], [], []
        for _ in range(1000):
            idx = rng_b.integers(0, nP, size=nP)
            sr, _ = fit_powerlaw_sigma(t_arr, np.mean(mat_fm[idx], axis=0), tmin_fit, tmax_fit)
            sp18, _ = fit_powerlaw_sigma(t_arr, np.mean(mat_p18[idx], axis=0), tmin_fit, tmax_fit)
            sp23, _ = fit_powerlaw_sigma(t_arr, np.mean(mat_p23[idx], axis=0), tmin_fit, tmax_fit)
            sns, _ = fit_powerlaw_sigma(t_arr, np.mean(mat_ns18[idx], axis=0), tmin_fit, tmax_fit)
            if np.isfinite(sr) and np.isfinite(sp18):
                b_sr.append(sr); b_sp18.append(sp18); b_ds18.append(sr - sp18)
                b_ds23.append(sr - sp23); b_dns18.append(sr - sns)

        # Chi''(omega) susceptibility decomposition over accessible window [1/tmax, 0.5]
        om_grid = np.geomspace(1.0 / tmax_fit, 0.5, 40)
        chi_real = compute_chi_pp(t_arr, [r["C2"] for r in rows_w], om_grid)
        chi_p18 = compute_chi_pp(t_arr, [r["C2_prim18"] for r in rows_w], om_grid)
        chi_p23 = compute_chi_pp(t_arr, [r["C2_prim23"] for r in rows_w], om_grid)
        chi_ns18 = compute_chi_pp(t_arr, [r["C2_noseq18"] for r in rows_w], om_grid)

        # Self-consistent post-caging C2 decay (from each curve's own t0=2.0 baseline to tmax)
        c_post = [r for r in rows_w if r["t"] >= 2.0]
        if len(c_post) >= 2:
            dc2_tot_real = c_post[0]["C2"] - c_post[-1]["C2"]
            dc2_tot_prim18 = c_post[0]["C2_prim18"] - c_post[-1]["C2_prim18"]
            dc2_tot_prim23 = c_post[0]["C2_prim23"] - c_post[-1]["C2_prim23"]
            c2_causal_pct18 = 100.0 * (1.0 - dc2_tot_prim18 / dc2_tot_real) if abs(dc2_tot_real) > 1e-12 else 0.0
            c2_causal_pct23 = 100.0 * (1.0 - dc2_tot_prim23 / dc2_tot_real) if abs(dc2_tot_real) > 1e-12 else 0.0
        else:
            dc2_tot_real = dc2_tot_prim18 = c2_causal_pct18 = c2_causal_pct23 = 0.0

        out["wing"] = {
            "curves": rows_w,
            "fit_window": [tmin_fit, tmax_fit],
            "sigma_real": sig_real, "sigma_real_se": float(np.std(b_sr, ddof=1)) if b_sr else 0.0,
            "sigma_prim18": sig_prim18, "sigma_prim18_se": float(np.std(b_sp18, ddof=1)) if b_sp18 else 0.0,
            "sigma_prim23": sig_prim23, "sigma_noseq18": sig_noseq18,
            "dsigma18": sig_real - sig_prim18, "dsigma18_se": float(np.std(b_ds18, ddof=1)) if b_ds18 else 0.0,
            "dsigma23": sig_real - sig_prim23, "dsigma23_se": float(np.std(b_ds23, ddof=1)) if b_ds23 else 0.0,
            "dsigma_seq18": sig_real - sig_noseq18, "dsigma_seq18_se": float(np.std(b_dns18, ddof=1)) if b_dns18 else 0.0,
            "dc2_post_real": float(dc2_tot_real), "dc2_post_prim18": float(dc2_tot_prim18),
            "c2_causal_pct18": float(c2_causal_pct18), "c2_causal_pct23": float(c2_causal_pct23),
            "omega_grid": om_grid.tolist(),
            "chi_real": chi_real.tolist(), "chi_prim18": chi_p18.tolist(),
            "chi_prim23": chi_p23.tolist(), "chi_noseq18": chi_ns18.tolist(),
        }
        # If tmax > 50 (e.g., M256_T095 with tmax=80), also compute matched t <= 42.5 window for apples-to-apples M=500 comparison
        if tmax_fit > 50.0:
            rows_m = [r for r in rows_w if r["t"] <= 43.0]
            t_m = np.array([r["t"] for r in rows_m])
            sr_m, _ = fit_powerlaw_sigma(t_m, np.array([r["fmob"] for r in rows_m]), 4.0, float(t_m.max()))
            sp_m, _ = fit_powerlaw_sigma(t_m, np.array([r["f_prim18"] for r in rows_m]), 4.0, float(t_m.max()))
            sp23_m, _ = fit_powerlaw_sigma(t_m, np.array([r["f_prim23"] for r in rows_m]), 4.0, float(t_m.max()))
            n_m = len(t_m)
            b_srm, b_spm, b_dsm, b_ds23m = [], [], [], []
            rng_m = np.random.default_rng(2027)
            for _ in range(1000):
                idx = rng_m.integers(0, nP, size=nP)
                a1, _ = fit_powerlaw_sigma(t_m, np.mean(mat_fm[idx, :n_m], axis=0), 4.0, float(t_m.max()))
                a2, _ = fit_powerlaw_sigma(t_m, np.mean(mat_p18[idx, :n_m], axis=0), 4.0, float(t_m.max()))
                a3, _ = fit_powerlaw_sigma(t_m, np.mean(mat_p23[idx, :n_m], axis=0), 4.0, float(t_m.max()))
                if np.isfinite(a1) and np.isfinite(a2):
                    b_srm.append(a1); b_spm.append(a2); b_dsm.append(a1 - a2); b_ds23m.append(a1 - a3)
            cp_m = [r for r in rows_m if r["t"] >= 2.0]
            dr_m = cp_m[0]["C2"] - cp_m[-1]["C2"]
            dp_m = cp_m[0]["C2_prim18"] - cp_m[-1]["C2_prim18"]
            out["wing_matched42"] = {
                "tmax": float(t_m.max()),
                "fmob": rows_m[-1]["fmob"], "fmob_se": rows_m[-1]["fmob_se"],
                "F_causal18": rows_m[-1]["F_causal18"], "F_causal18_se": rows_m[-1]["F_causal18_se"],
                "F_causal23": rows_m[-1]["F_causal23"], "F_causal23_se": rows_m[-1]["F_causal23_se"],
                "sigma_real": sr_m, "sigma_real_se": float(np.std(b_srm, ddof=1)) if b_srm else 0.0,
                "sigma_prim18": sp_m, "sigma_prim18_se": float(np.std(b_spm, ddof=1)) if b_spm else 0.0,
                "dsigma18": sr_m - sp_m, "dsigma18_se": float(np.std(b_dsm, ddof=1)) if b_dsm else 0.0,
                "dsigma23": sr_m - sp23_m, "dsigma23_se": float(np.std(b_ds23m, ddof=1)) if b_ds23m else 0.0,
                "c2_causal_pct18": float(100.0 * (1.0 - dp_m / dr_m)) if abs(dr_m) > 1e-12 else 0.0,
            }
    return out


def summarize_interv_dataset(tag, prefix):
    path = f"{prefix}_interv_by_trig.csv"
    df = safe_read_csv(path)
    if df.empty:
        return None
    n_trig_tot = len(df.groupby(["parent", "trig_idx"]))
    out = {"tag": tag, "n_triggers": int(n_trig_tot), "mean_dE_flip": float(df["dE_flip"].mean()), "rows": [], "shell1": []}
    for (tv, rb), g in df.groupby(["t", "rbin"]):
        g_rot, g_rot_se, g_lo, g_hi = boot_mean(g["G_rot"])
        pf_r, pf_se, _, _ = boot_mean(g["P_flip_rot"])
        pc_r, pc_se, _, _ = boot_mean(g["P_ctrl_rot"])
        ratio_r, ratio_se, _, _ = boot_ratio(g["P_flip_rot"], g["P_ctrl_rot"], add_one=False)
        g_tr, g_tr_se, _, _ = boot_mean(g["G_tr"])
        ratio_tr, ratio_tr_se, _, _ = boot_ratio(g["P_flip_tr"], g["P_ctrl_tr"], add_one=False)
        dc2_ex, dc2_se, _, _ = boot_mean(g["dC2_flip"] - g["dC2_ctrl"])
        # Correlation of G_rot with dE_flip across triggers in first shell
        corr_dE = float(np.corrcoef(g["dE_flip"], g["G_rot"])[0, 1]) if len(g) >= 4 and np.std(g["G_rot"]) > 0 else 0.0
        out["rows"].append({
            "t": float(tv), "rbin": int(rb),
            "r_lo": float(g["r_lo"].iloc[0]), "r_hi": float(g["r_hi"].iloc[0]),
            "r_mid": 0.5 * float(g["r_lo"].iloc[0] + g["r_hi"].iloc[0]),
            "P_flip_rot": pf_r, "P_ctrl_rot": pc_r,
            "G_rot": g_rot, "G_rot_se": g_rot_se, "G_rot_ci": [g_lo, g_hi],
            "R_int_rot": ratio_r, "R_int_rot_se": ratio_se,
            "G_tr": g_tr, "G_tr_se": g_tr_se, "R_int_tr": ratio_tr, "R_int_tr_se": ratio_tr_se,
            "dC2_excess": dc2_ex, "dC2_excess_se": dc2_se, "corr_dE_G": corr_dE,
        })
    # Pooled first-shell r<1.8 (rbins 0,1) and r<2.3 (rbins 0,1,2) weighted by n_mol per trigger
    for sh_lbl, rbins in [("r<1.8", [0, 1]), ("r<2.3", [0, 1, 2])]:
        sub_s = df[df["rbin"].isin(rbins)]
        for tv, g in sub_s.groupby("t"):
            gt = g.groupby(["parent", "trig_idx"]).apply(lambda x: pd.Series({
                "P_flip_rot": np.sum(x["P_flip_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "P_ctrl_rot": np.sum(x["P_ctrl_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "G_rot": np.sum(x["G_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "G_tr": np.sum(x["G_tr"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "dE_flip": x["dE_flip"].iloc[0],
            }), include_groups=False)
            g_rot, g_rot_se, g_lo, g_hi = boot_mean(gt["G_rot"])
            pf_r, _, _, _ = boot_mean(gt["P_flip_rot"])
            pc_r, _, _, _ = boot_mean(gt["P_ctrl_rot"])
            ratio_r, ratio_se, _, _ = boot_ratio(gt["P_flip_rot"], gt["P_ctrl_rot"], add_one=False)
            g_tr, g_tr_se, _, _ = boot_mean(gt["G_tr"])
            corr_dE = float(np.corrcoef(gt["dE_flip"], gt["G_rot"])[0, 1]) if len(gt) >= 4 and np.std(gt["G_rot"]) > 0 else 0.0
            out["shell1"].append({
                "shell": sh_lbl, "t": float(tv),
                "P_flip_rot": pf_r, "P_ctrl_rot": pc_r,
                "G_rot": g_rot, "G_rot_se": g_rot_se, "G_rot_ci": [g_lo, g_hi],
                "R_int_rot": ratio_r, "R_int_rot_se": ratio_se,
                "G_tr": g_tr, "G_tr_se": g_tr_se, "corr_dE_G": corr_dE,
            })
    return out


if __name__ == "__main__":
    summary = {"iso": {}, "interv": {}}
    iso_specs = [
        ("M256_T100", os.path.join(DATA_DIR, "iso_m256_T100")),
        ("M256_T095", os.path.join(DATA_DIR, "iso_m256_T095")),
        ("M256_T092", os.path.join(DATA_DIR, "iso_m256_T092")),
        ("M256_T088", os.path.join(DATA_DIR, "iso_m256_T088")),
        ("M500_T095", os.path.join(DATA_DIR, "iso_m500_T095")),
    ]
    for tag, pref in iso_specs:
        res = summarize_iso_dataset(tag, pref)
        if res is not None:
            summary["iso"][tag] = res
            print(f"\n=== ISO {tag} (n_parents={res['n_parents']}, K={res['K_max']}) ===")
            for r in res["facil"]:
                if r["K_used"] == res["K_max"] and r["ch_src"] == 0 and r["ch_dst"] == 0 and r["rbin"] in (0, 1, 2, 4, 6):
                    print(f"  dt={r['dt']:4.0f} r=[{r['r_lo']:.1f},{r['r_hi']:.1f}): "
                          f"Phi={r['Phi_df']:6.3f}±{r['Phi_se']:.3f} | dR={r['Delta_R']:+.5f}±{r['Delta_R_se']:.5f} | "
                          f"chacko={r['chacko_phi']:5.2f}±{r['chacko_se']:.2f} | "
                          f"Pin={r['Pin']:.4f} Pnear={r['Pnear']:.4f} (ratio={r['Pin_over_Pnear']}) | Ent={r['Phi_entrain']:.2f}")
            w = res["wing"]
            if w:
                c_end = w["curves"][-1]
                print(f"  WING [t in {w['fit_window']}]: fmob(tmax)={c_end['fmob']:.5f}, "
                      f"F_causal(r<1.8)={c_end['F_causal18']*100:.1f}%±{c_end['F_causal18_se']*100:.1f}% "
                      f"(seq={c_end['F_seq18']*100:.1f}%, coj={c_end['F_coj18']*100:.1f}%), r<2.3={c_end['F_causal23']*100:.1f}%")
                print(f"  EXPONENTS: sigma_real={w['sigma_real']:.3f}±{w['sigma_real_se']:.3f} | "
                      f"sigma_prim(1.8)={w['sigma_prim18']:.3f}±{w['sigma_prim18_se']:.3f} | "
                      f"Dsigma(1.8)={w['dsigma18']:+.3f}±{w['dsigma18_se']:.3f} | Dsigma(2.3)={w['dsigma23']:+.3f}±{w['dsigma23_se']:.3f}")

    interv_specs = [
        ("M256_T095", os.path.join(DATA_DIR, "interv_m256_T095")),
        ("M256_T092", os.path.join(DATA_DIR, "interv_m256_T092")),
        ("M256_T088", os.path.join(DATA_DIR, "interv_m256_T088")),
        ("M256_T085", os.path.join(DATA_DIR, "interv_m256_T085")),
        ("M256_T082", os.path.join(DATA_DIR, "interv_m256_T082")),
    ]
    for tag, pref in interv_specs:
        res = summarize_interv_dataset(tag, pref)
        if res is not None:
            summary["interv"][tag] = res
            print(f"\n=== INTERV {tag} (n_triggers={res['n_triggers']}, mean_dE={res['mean_dE_flip']:.3f}) ===")
            for r in res["rows"]:
                if r["rbin"] in (0, 1, 2, 5):
                    print(f"  t={r['t']:4.0f} r=[{r['r_lo']:.1f},{r['r_hi']:.1f}): "
                          f"P_flip={r['P_flip_rot']:.5f} P_ctrl={r['P_ctrl_rot']:.5f} | "
                          f"G_rot={r['G_rot']:+.5f}±{r['G_rot_se']:.5f} | R_int={r['R_int_rot']:5.2f}±{r['R_int_rot_se']:.2f}")

    # Also store pooled 7-parent T=0.95 (M256_T095 + M500_T095) and all-T 60-trigger interventional summary
    df256_95 = safe_read_csv(os.path.join(DATA_DIR, "iso_m256_T095_facil_by_parent.csv"))
    df500_95 = safe_read_csv(os.path.join(DATA_DIR, "iso_m500_T095_facil_by_parent.csv"))
    if not df256_95.empty and not df500_95.empty:
        df500_95 = df500_95.copy()
        df500_95["parent"] = df500_95["parent"] + 100
        df7 = pd.concat([df256_95, df500_95], ignore_index=True)
        pool95 = {"n_parents": int(df7["parent"].nunique()), "shell1": [], "by_rbin_dt20": []}
        sub20 = df7[(df7["K_used"] == 64) & (df7["dt"] == 20.0) & (df7["ch_src"] == 0) & (df7["ch_dst"] == 0)]
        for rb, g in sub20.groupby("rbin"):
            phi, phi_se, lo, hi = boot_phi_exact(g["cov_sum"], g["null_sum"], 64.0)
            dr, dr_se, _, _ = boot_mean(g["Delta_R"])
            ent, ent_se, _, _ = boot_phi_exact(g["entrain_num"] - g["entrain_den"], g["entrain_den"], 64.0)
            pool95["by_rbin_dt20"].append({
                "rbin": int(rb), "r_lo": float(g["r_lo"].iloc[0]), "r_hi": float(g["r_hi"].iloc[0]),
                "Phi_df": phi, "Phi_se": phi_se, "Phi_ci": [lo, hi],
                "Delta_R": dr, "Delta_R_se": dr_se, "Phi_entrain": ent, "Phi_entrain_se": ent_se,
            })
        for sh_lbl, rbs in [("r<1.8", [0, 1]), ("r<2.3", [0, 1, 2])]:
            ss = sub20[sub20["rbin"].isin(rbs)].copy()
            ss["cphi_w"] = ss["chacko_pair_phi"] * ss["chacko_npairs"]
            gp = ss.groupby("parent", as_index=False).agg({
                "cov_sum": "sum", "null_sum": "sum", "n_pairs": "sum",
                "entrain_num": "sum", "entrain_den": "sum",
                "Pin_num": "sum", "Pin_den": "sum", "Pnear_num": "sum", "Pnear_den": "sum",
                "chacko_npairs": "sum", "cphi_w": "sum",
            })
            dr_p = ss.groupby("parent").apply(lambda x: np.sum(x["Delta_R"] * x["n_pairs"]) / max(1, np.sum(x["n_pairs"])), include_groups=False).values
            phi, phi_se, lo, hi = boot_phi_exact(gp["cov_sum"], gp["null_sum"], 64.0)
            dr, dr_se, _, _ = boot_mean(dr_p)
            cphi, cphi_se, _, _ = boot_ratio(gp["cphi_w"], gp["chacko_npairs"], add_one=False)
            ent, ent_se, _, _ = boot_phi_exact(gp["entrain_num"] - gp["entrain_den"], gp["entrain_den"], 64.0)
            pin, pin_se, _, _ = boot_ratio(gp["Pin_num"], gp["Pin_den"], add_one=False)
            pnear, pnear_se, _, _ = boot_ratio(gp["Pnear_num"], gp["Pnear_den"], add_one=False)
            pool95["shell1"].append({
                "shell": sh_lbl, "Phi_df": phi, "Phi_se": phi_se, "Phi_ci": [lo, hi],
                "Delta_R": dr, "Delta_R_se": dr_se, "chacko_phi": cphi, "chacko_se": cphi_se,
                "Phi_entrain": ent, "Phi_entrain_se": ent_se, "Pin": pin, "Pnear": pnear,
                "Pin_over_Pnear": float(pin / pnear) if pnear > 1e-12 else None,
            })
        summary["T095_pooled"] = pool95

    dfs_int = []
    for T_str in ["095", "092", "088", "085", "082"]:
        df_i = safe_read_csv(os.path.join(DATA_DIR, f"interv_m256_T{T_str}_interv_by_trig.csv"))
        if not df_i.empty:
            df_i["T"] = float(T_str) / 100.0
            dfs_int.append(df_i)
    if dfs_int:
        adf = pd.concat(dfs_int, ignore_index=True)
        ipool = {"n_triggers": int(len(adf.groupby(["T", "parent", "trig_idx"]))), "shell1": []}
        for sh_lbl, rbs in [("r<1.8", [0, 1]), ("r<2.3", [0, 1, 2])]:
            for subset_lbl, cond in [("all", adf["dE_flip"].notna()), ("dE_pos", adf["dE_flip"] > 0), ("dE_neg", adf["dE_flip"] <= 0)]:
                sub_i = adf[adf["rbin"].isin(rbs) & cond]
                for tv, g in sub_i.groupby("t"):
                    gt = g.groupby(["T", "parent", "trig_idx"]).apply(lambda x: pd.Series({
                        "Pf": np.sum(x["P_flip_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                        "Pc": np.sum(x["P_ctrl_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                        "G": np.sum(x["G_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                        "dC2": np.sum((x["dC2_flip"] - x["dC2_ctrl"]) * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                    }), include_groups=False).reset_index()
                    gm, gse, glo, ghi = boot_mean(gt["G"])
                    cm, cse, _, _ = boot_mean(gt["dC2"])
                    rm, rse, _, _ = boot_ratio(gt["Pf"], gt["Pc"], add_one=False)
                    # Cluster SEs across 20 (T, parent) ICs and 4 independent chains
                    ic_c2 = gt.groupby(["T", "parent"])["dC2"].mean().values
                    ch_c2 = gt.groupby("parent")["dC2"].mean().values
                    se_ic = float(np.std(ic_c2, ddof=1) / np.sqrt(len(ic_c2))) if len(ic_c2) > 1 else 0.0
                    se_ch = float(np.std(ch_c2, ddof=1) / np.sqrt(len(ch_c2))) if len(ch_c2) > 1 else 0.0
                    ipool["shell1"].append({
                        "shell": sh_lbl, "subset": subset_lbl, "t": float(tv), "n_trig": int(len(gt)),
                        "G_rot": gm, "G_rot_se": gse, "G_rot_ci": [glo, ghi],
                        "R_int": rm, "R_int_se": rse,
                        "dC2_ex": cm, "dC2_ex_se": cse, "dC2_ex_se_ic": se_ic, "dC2_ex_se_chain": se_ch,
                    })
        summary["interv_pooled"] = ipool

    with open(os.path.join(DATA_DIR, "summary_all.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved summary_all.json")
