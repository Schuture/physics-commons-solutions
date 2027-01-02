#!/usr/bin/env python3
"""
Master statistical analysis for PC-005695 (revised):
Propensity-controlled rotational dynamic facilitation, coarse vs fine-resolved
ordered and survival-hazard early-mobility decomposition, and interventional
flip analysis in the Simon-Barrat-Berthier (PRX 16, 011035, 2026) 3D triangular
molecular glass former.

All error bars use parent-level (or trigger/IC/chain-level for interventional)
bootstrap resampling (2000 replicates) so correlated pairs within a parent
never inflate statistical significance.
"""
import json
import os
import numpy as np
import pandas as pd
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
    if not np.any(valid):
        return float(est), 0.0, float(est), float(est)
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


def boot_phi_exact(cov_arr, null_arr, K_eff, n_boot=2000, seed=12345):
    """Pooled-K clipped approximation to the two-window conditional ratio.

    Reconstructs parent sums by substituting fixed K_eff for pair-specific
    eligible counts S_ij <= K after pooling and clipping at zero. Exact
    componentwise unbiasedness holds only for unclipped numerator/denominator
    sums when S_ij == K_eff for every pair (e.g., Phi_entrain), and their ratio
    can still exhibit finite-sample bias.
    """
    cov = np.asarray(cov_arr, dtype=float)
    nul = np.asarray(null_arr, dtype=float)
    p_ab = np.maximum(0.0, nul + ((K_eff - 1.0) / K_eff) * cov)
    p_nu = np.maximum(0.0, nul - (1.0 / K_eff) * cov)
    return boot_ratio(p_ab, p_nu, n_boot=n_boot, seed=seed, add_one=False)


def compute_chi_pp(t_arr, c2_arr, omega_grid):
    t = np.asarray(t_arr, dtype=float)
    c2 = np.asarray(c2_arr, dtype=float)
    m = (t > 0) & np.isfinite(c2)
    lt = np.log(t[m])
    y = c2[m]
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
    t_arr = np.asarray(t_arr, dtype=float)
    y_arr = np.asarray(y_arr, dtype=float)
    m = (t_arr >= tmin) & (t_arr <= tmax) & (y_arr > 0)
    if np.sum(m) < 3:
        return np.nan, np.nan
    slope, intercept = np.polyfit(np.log(t_arr[m]), np.log(y_arr[m]), 1)
    return float(slope), float(intercept)


def safe_read_csv(path):
    if not os.path.exists(path) or os.path.getsize(path) < 20:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()


def summarize_coarse_wing_window(df_w, tmax_cap=None):
    """Coarse log-time conditional-excess decomposition reporting seq, coj, and any separately."""
    if tmax_cap is not None:
        df_w = df_w[df_w["t"] <= tmax_cap].copy()
    times = sorted(df_w["t"].unique())
    parents = sorted(df_w["parent"].unique())
    nP = len(parents)
    rows_w = []
    for tv in times:
        g = df_w[df_w["t"] == tv]
        fm, fm_se, _, _ = boot_mean(g["fmob"])
        c2, c2_se, _, _ = boot_mean(g["C2"])
        f_seq18 = g["f_seq_r18"] - g["f_seq_shuf_r18"]
        f_coj18 = g["f_coj_r18"] - g["f_coj_shuf_r18"]
        f_any18 = g["f_any_r18"] - g["f_any_shuf_r18"]
        f_seq23 = g["f_seq_r23"] - g["f_seq_shuf_r23"]
        f_coj23 = g["f_coj_r23"] - g["f_coj_shuf_r23"]
        f_any23 = g["f_any_r23"] - g["f_any_shuf_r23"]
        dc2_seq18 = g["dC2_seq_r18"] - g["dC2_seq_shuf_r18"]
        dc2_coj18 = g["dC2_coj_r18"] - g["dC2_coj_shuf_r18"]
        dc2_any18 = g["dC2_any_r18"] - g["dC2_any_shuf_r18"]
        dc2_any23 = g["dC2_any_r23"] - g["dC2_any_shuf_r23"]

        sq, sq_se, _, _ = boot_mean(f_seq18)
        cj, cj_se, _, _ = boot_mean(f_coj18)
        an, an_se, _, _ = boot_mean(f_any18)
        an23, an23_se, _, _ = boot_mean(f_any23)
        pr, pr_se, _, _ = boot_mean(g["fmob"] - f_any18)
        f18, f18_se, f18_lo, f18_hi = boot_ratio(f_any18, g["fmob"])
        fsq18, fsq18_se, fsq18_lo, fsq18_hi = boot_ratio(f_seq18, g["fmob"])
        fcj18, fcj18_se, fcj18_lo, fcj18_hi = boot_ratio(f_coj18, g["fmob"])
        f23, f23_se, _, _ = boot_ratio(f_any23, g["fmob"])
        fsq23, fsq23_se, _, _ = boot_ratio(f_seq23, g["fmob"])
        fcj23, fcj23_se, _, _ = boot_ratio(f_coj23, g["fmob"])
        rows_w.append({
            "t": float(tv), "C2": c2, "C2_se": c2_se,
            "C2_prim18": float(np.mean(g["C2"] + dc2_any18)),
            "C2_prim23": float(np.mean(g["C2"] + dc2_any23)),
            "C2_noseq18": float(np.mean(g["C2"] + dc2_seq18)),
            "C2_nocoj18": float(np.mean(g["C2"] + dc2_coj18)),
            "fmob": fm, "fmob_se": fm_se,
            "f_prim18": pr, "f_prim18_se": pr_se,
            "f_prim23": float(np.mean(g["fmob"] - f_any23)),
            "f_noseq18": float(np.mean(g["fmob"] - f_seq18)),
            "f_nocoj18": float(np.mean(g["fmob"] - f_coj18)),
            "df_seq18": sq, "df_seq18_se": sq_se,
            "df_coj18": cj, "df_coj18_se": cj_se,
            "df_causal18": an, "df_causal18_se": an_se,
            "df_causal23": an23, "df_causal23_se": an23_se,
            "F_causal18": f18, "F_causal18_se": f18_se, "F_causal18_ci": [f18_lo, f18_hi],
            "F_seq18": fsq18, "F_seq18_se": fsq18_se, "F_seq18_ci": [fsq18_lo, fsq18_hi],
            "F_coj18": fcj18, "F_coj18_se": fcj18_se, "F_coj18_ci": [fcj18_lo, fcj18_hi],
            "F_causal23": f23, "F_causal23_se": f23_se,
            "F_seq23": fsq23, "F_seq23_se": fsq23_se,
            "F_coj23": fcj23, "F_coj23_se": fcj23_se,
        })

    t_arr = np.array([r["t"] for r in rows_w])
    tmin_fit, tmax_fit = 4.0, float(t_arr.max())
    sig_real, _ = fit_powerlaw_sigma(t_arr, [r["fmob"] for r in rows_w], tmin_fit, tmax_fit)
    sig_prim18, _ = fit_powerlaw_sigma(t_arr, [r["f_prim18"] for r in rows_w], tmin_fit, tmax_fit)
    sig_prim23, _ = fit_powerlaw_sigma(t_arr, [r["f_prim23"] for r in rows_w], tmin_fit, tmax_fit)
    sig_noseq18, _ = fit_powerlaw_sigma(t_arr, [r["f_noseq18"] for r in rows_w], tmin_fit, tmax_fit)
    sig_nocoj18, _ = fit_powerlaw_sigma(t_arr, [r["f_nocoj18"] for r in rows_w], tmin_fit, tmax_fit)

    # Parent bootstrap for all exponent shifts (any, seq, coj)
    rng_b = np.random.default_rng(2026)
    mats = {}
    for col in ["fmob", "f_seq_r18", "f_seq_shuf_r18", "f_coj_r18", "f_coj_shuf_r18",
                "f_any_r18", "f_any_shuf_r18", "f_any_r23", "f_any_shuf_r23"]:
        mats[col] = np.array([df_w[df_w["parent"] == p].sort_values("t")[col].values for p in parents])
    b_sr, b_sp18, b_dany18, b_dany23, b_dseq18, b_dcoj18 = [], [], [], [], [], []
    for _ in range(2000):
        idx = rng_b.integers(0, nP, size=nP)
        m_fm = mats["fmob"][idx].mean(axis=0)
        m_sq18 = (mats["f_seq_r18"][idx] - mats["f_seq_shuf_r18"][idx]).mean(axis=0)
        m_cj18 = (mats["f_coj_r18"][idx] - mats["f_coj_shuf_r18"][idx]).mean(axis=0)
        m_an18 = (mats["f_any_r18"][idx] - mats["f_any_shuf_r18"][idx]).mean(axis=0)
        m_an23 = (mats["f_any_r23"][idx] - mats["f_any_shuf_r23"][idx]).mean(axis=0)
        sr, _ = fit_powerlaw_sigma(t_arr, m_fm, tmin_fit, tmax_fit)
        sp18, _ = fit_powerlaw_sigma(t_arr, m_fm - m_an18, tmin_fit, tmax_fit)
        sp23, _ = fit_powerlaw_sigma(t_arr, m_fm - m_an23, tmin_fit, tmax_fit)
        sns, _ = fit_powerlaw_sigma(t_arr, m_fm - m_sq18, tmin_fit, tmax_fit)
        snc, _ = fit_powerlaw_sigma(t_arr, m_fm - m_cj18, tmin_fit, tmax_fit)
        if np.isfinite(sr) and np.isfinite(sp18):
            b_sr.append(sr); b_sp18.append(sp18); b_dany18.append(sr - sp18)
            if np.isfinite(sp23): b_dany23.append(sr - sp23)
            if np.isfinite(sns):  b_dseq18.append(sr - sns)
            if np.isfinite(snc):  b_dcoj18.append(sr - snc)

    def ci_stats(arr):
        if not arr:
            return 0.0, [0.0, 0.0]
        return float(np.std(arr, ddof=1)), [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))]

    c_post = [r for r in rows_w if r["t"] >= 2.0]
    dc2_r = c_post[0]["C2"] - c_post[-1]["C2"]
    c2_any18_pct = 100.0 * (1.0 - (c_post[0]["C2_prim18"] - c_post[-1]["C2_prim18"]) / dc2_r) if abs(dc2_r) > 1e-12 else 0.0
    c2_any23_pct = 100.0 * (1.0 - (c_post[0]["C2_prim23"] - c_post[-1]["C2_prim23"]) / dc2_r) if abs(dc2_r) > 1e-12 else 0.0
    c2_seq18_pct = 100.0 * (1.0 - (c_post[0]["C2_noseq18"] - c_post[-1]["C2_noseq18"]) / dc2_r) if abs(dc2_r) > 1e-12 else 0.0
    c2_coj18_pct = 100.0 * (1.0 - (c_post[0]["C2_nocoj18"] - c_post[-1]["C2_nocoj18"]) / dc2_r) if abs(dc2_r) > 1e-12 else 0.0

    se_sr, _ = ci_stats(b_sr)
    se_sp18, _ = ci_stats(b_sp18)
    se_d18, ci_d18 = ci_stats(b_dany18)
    se_d23, ci_d23 = ci_stats(b_dany23)
    se_dsq, ci_dsq = ci_stats(b_dseq18)
    se_dcj, ci_dcj = ci_stats(b_dcoj18)

    om_grid = np.geomspace(1.0 / tmax_fit, 0.5, 40)
    return {
        "curves": rows_w,
        "fit_window": [tmin_fit, tmax_fit],
        "sigma_real": sig_real, "sigma_real_se": se_sr,
        "sigma_prim18": sig_prim18, "sigma_prim18_se": se_sp18,
        "sigma_prim23": sig_prim23, "sigma_noseq18": sig_noseq18, "sigma_nocoj18": sig_nocoj18,
        "dsigma18": sig_real - sig_prim18, "dsigma18_se": se_d18, "dsigma18_ci": ci_d18,
        "dsigma23": sig_real - sig_prim23, "dsigma23_se": se_d23, "dsigma23_ci": ci_d23,
        "dsigma_seq18": sig_real - sig_noseq18, "dsigma_seq18_se": se_dsq, "dsigma_seq18_ci": ci_dsq,
        "dsigma_coj18": sig_real - sig_nocoj18, "dsigma_coj18_se": se_dcj, "dsigma_coj18_ci": ci_dcj,
        "dc2_post_real": float(dc2_r),
        "c2_causal_pct18": float(c2_any18_pct), "c2_causal_pct23": float(c2_any23_pct),
        "c2_seq_pct18": float(c2_seq18_pct), "c2_coj_pct18": float(c2_coj18_pct),
        "omega_grid": om_grid.tolist(),
        "chi_real": compute_chi_pp(t_arr, [r["C2"] for r in rows_w], om_grid).tolist(),
        "chi_prim18": compute_chi_pp(t_arr, [r["C2_prim18"] for r in rows_w], om_grid).tolist(),
        "chi_noseq18": compute_chi_pp(t_arr, [r["C2_noseq18"] for r in rows_w], om_grid).tolist(),
    }


def summarize_ordered_wing(df_ow, df_lh, tmax_cap=None):
    """Summarize fine-resolution (dt=0.02) ordered shuffle & survival-hazard estimators."""
    if df_ow.empty:
        return {}
    if tmax_cap is not None:
        df_ow = df_ow[df_ow["t"] <= tmax_cap].copy()
    out = {}
    haz_cols = [("0.0", "df_haz_d0", "dC2_haz_d0"),
                ("0.5", "df_haz_d05", "dC2_haz_d05"),
                ("1.0", "df_haz_d1", "dC2_haz_d1"),
                ("2.0", "df_haz_d2", "dC2_haz_d2"),
                ("4.0", "df_haz_d4", "dC2_haz_d4")]

    for (mode, shell), g in df_ow.groupby(["mode", "shell"]):
        key = f"{mode}_{shell}"
        parents = sorted(g["parent"].unique())
        nP = len(parents)
        times = sorted(g["t"].unique())
        t_arr = np.array(times, dtype=float)
        tmin_fit, tmax_fit = 4.0, float(t_arr.max())

        # Per-parent matrices (nP, nT)
        def get_mat(col):
            return np.array([g[g["parent"] == p].sort_values("t")[col].values for p in parents], dtype=float)

        mat_ftot = get_mat("f_tot")
        mat_c2 = get_mat("C2")
        mat_ord_ex = get_mat("f_ord_real") - get_mat("f_ord_shuf")
        mat_tie_ex = get_mat("f_tie_real") - get_mat("f_tie_shuf")
        mat_dc2_ord = get_mat("dC2_ord_real") - get_mat("dC2_ord_shuf")
        mats_haz = {d: get_mat(col) for d, col, _ in haz_cols}
        mats_dc2_haz = {d: get_mat(ccol) for d, _, ccol in haz_cols}

        curves = []
        for it, tv in enumerate(times):
            ft, ft_se, _, _ = boot_mean(mat_ftot[:, it])
            fo, fo_se, fo_lo, fo_hi = boot_ratio(mat_ord_ex[:, it], mat_ftot[:, it])
            ftie, _, _, _ = boot_ratio(mat_tie_ex[:, it], mat_ftot[:, it])
            rec = {
                "t": float(tv), "f_tot": ft, "f_tot_se": ft_se,
                "C2": float(np.mean(mat_c2[:, it])),
                "df_ord": float(np.mean(mat_ord_ex[:, it])),
                "F_ord": fo, "F_ord_se": fo_se, "F_ord_ci": [fo_lo, fo_hi],
                "F_tie": ftie,
                "f_prim_ord": float(np.mean(mat_ftot[:, it] - mat_ord_ex[:, it])),
                "C2_prim_ord": float(np.mean(mat_c2[:, it] + mat_dc2_ord[:, it])),
            }
            for d, _, _ in haz_cols:
                fh, fh_se, fh_lo, fh_hi = boot_ratio(mats_haz[d][:, it], mat_ftot[:, it])
                rec[f"df_haz_{d}"] = float(np.mean(mats_haz[d][:, it]))
                rec[f"F_haz_{d}"] = fh
                rec[f"F_haz_{d}_se"] = fh_se
                rec[f"F_haz_{d}_ci"] = [fh_lo, fh_hi]
                rec[f"f_prim_haz_{d}"] = float(np.mean(mat_ftot[:, it] - mats_haz[d][:, it]))
                rec[f"C2_prim_haz_{d}"] = float(np.mean(mat_c2[:, it] + mats_dc2_haz[d][:, it]))
            curves.append(rec)

        # Exponent fits & parent bootstrap
        sig_real, _ = fit_powerlaw_sigma(t_arr, [r["f_tot"] for r in curves], tmin_fit, tmax_fit)
        sig_ord, _ = fit_powerlaw_sigma(t_arr, [r["f_prim_ord"] for r in curves], tmin_fit, tmax_fit)
        sig_haz = {d: fit_powerlaw_sigma(t_arr, [r[f"f_prim_haz_{d}"] for r in curves], tmin_fit, tmax_fit)[0]
                   for d, _, _ in haz_cols}

        rng_b = np.random.default_rng(2028)
        b_sr, b_dord = [], []
        b_dhaz = {d: [] for d, _, _ in haz_cols}
        for _ in range(2000):
            idx = rng_b.integers(0, nP, size=nP)
            m_ft = mat_ftot[idx].mean(axis=0)
            sr, _ = fit_powerlaw_sigma(t_arr, m_ft, tmin_fit, tmax_fit)
            if not np.isfinite(sr):
                continue
            b_sr.append(sr)
            so, _ = fit_powerlaw_sigma(t_arr, m_ft - mat_ord_ex[idx].mean(axis=0), tmin_fit, tmax_fit)
            if np.isfinite(so):
                b_dord.append(sr - so)
            for d, _, _ in haz_cols:
                sh, _ = fit_powerlaw_sigma(t_arr, m_ft - mats_haz[d][idx].mean(axis=0), tmin_fit, tmax_fit)
                if np.isfinite(sh):
                    b_dhaz[d].append(sr - sh)

        # C2 post-caging shares (for raw_mob where C2 is decomposed)
        c_post = [r for r in curves if r["t"] >= 2.0]
        dc2_r = c_post[0]["C2"] - c_post[-1]["C2"]
        c2_ord_pct = 100.0 * (1.0 - (c_post[0]["C2_prim_ord"] - c_post[-1]["C2_prim_ord"]) / dc2_r) if abs(dc2_r) > 1e-12 else 0.0
        c2_haz_pct = {}
        for d, _, _ in haz_cols:
            dp = c_post[0][f"C2_prim_haz_{d}"] - c_post[-1][f"C2_prim_haz_{d}"]
            c2_haz_pct[d] = 100.0 * (1.0 - dp / dc2_r) if abs(dc2_r) > 1e-12 else 0.0

        haz_summary = {}
        end = curves[-1]
        for d, _, _ in haz_cols:
            bh = b_dhaz[d]
            haz_summary[d] = {
                "F_end": end[f"F_haz_{d}"], "F_end_se": end[f"F_haz_{d}_se"], "F_end_ci": end[f"F_haz_{d}_ci"],
                "sigma_prim": sig_haz[d],
                "dsigma": sig_real - sig_haz[d],
                "dsigma_se": float(np.std(bh, ddof=1)) if bh else 0.0,
                "dsigma_ci": [float(np.percentile(bh, 2.5)), float(np.percentile(bh, 97.5))] if bh else [0.0, 0.0],
                "c2_pct": float(c2_haz_pct[d]),
            }

        # Hazard ratios & lag histogram (only for full tmax where lag_hist is evaluated)
        hr_rows, lag_rows = [], []
        if tmax_cap is None and not df_lh.empty:
            sub_hr = df_lh[(df_lh["kind"] == "haz_ratio") & (df_lh["mode"] == mode) & (df_lh["shell"] == shell)]
            for dv, gh in sub_hr.groupby("bin_val"):
                hr, hr_se, hr_lo, hr_hi = boot_ratio(gh["val_a"], gh["val_b"])
                fh, fh_se, fh_lo, fh_hi = boot_ratio(gh["val_c"], gh["val_d"])
                hr_rows.append({
                    "delta": float(dv),
                    "H_seq": hr, "H_seq_se": hr_se, "H_seq_ci": [hr_lo, hr_hi],
                    "H_num_tot": float(gh["val_a"].sum()), "H_den_tot": float(gh["val_b"].sum()),
                    "F_haz": fh, "F_haz_se": fh_se, "F_haz_ci": [fh_lo, fh_hi],
                })
            sub_lg = df_lh[(df_lh["kind"] == "lag_hist") & (df_lh["mode"] == mode) & (df_lh["shell"] == shell)]
            for (blo, bhi), gl in sub_lg.groupby(["bin_val", "bin_hi"]):
                ex_ear, ex_ear_se, _, _ = boot_mean(gl["val_a"] - gl["val_b"])
                ex_min, ex_min_se, _, _ = boot_mean(gl["val_c"] - gl["val_d"])
                lag_rows.append({
                    "tau_lo": float(blo), "tau_hi": float(bhi),
                    "ear_real": float(gl["val_a"].mean()), "ear_shuf": float(gl["val_b"].mean()),
                    "ear_excess": ex_ear, "ear_excess_se": ex_ear_se,
                    "min_real": float(gl["val_c"].mean()), "min_shuf": float(gl["val_d"].mean()),
                    "min_excess": ex_min, "min_excess_se": ex_min_se,
                })

        out[key] = {
            "mode": mode, "shell": shell, "fit_window": [tmin_fit, tmax_fit],
            "f_tot_end": end["f_tot"], "f_tot_end_se": end["f_tot_se"],
            "sigma_real": sig_real, "sigma_real_se": float(np.std(b_sr, ddof=1)) if b_sr else 0.0,
            "ord_shuf": {
                "F_end": end["F_ord"], "F_end_se": end["F_ord_se"], "F_end_ci": end["F_ord_ci"],
                "F_tie_end": end["F_tie"],
                "sigma_prim": sig_ord,
                "dsigma": sig_real - sig_ord,
                "dsigma_se": float(np.std(b_dord, ddof=1)) if b_dord else 0.0,
                "dsigma_ci": [float(np.percentile(b_dord, 2.5)), float(np.percentile(b_dord, 97.5))] if b_dord else [0.0, 0.0],
                "c2_pct": float(c2_ord_pct),
            },
            "haz": haz_summary,
            "haz_ratios": hr_rows,
            "lag_hist": lag_rows,
            "curves": curves,
        }
    return out


def summarize_iso_dataset(tag, prefix, parent_subset=None):
    df_f = safe_read_csv(f"{prefix}_facil_by_parent.csv")
    if df_f.empty:
        return None
    df_tr = safe_read_csv(f"{prefix}_timeres_by_parent.csv")
    df_d = safe_read_csv(f"{prefix}_directional_by_parent.csv")
    df_w = safe_read_csv(f"{prefix}_wing_by_parent.csv")
    df_ow = safe_read_csv(f"{prefix}_ordered_wing_by_parent.csv")
    df_lh = safe_read_csv(f"{prefix}_lag_hist_by_parent.csv")

    if parent_subset is not None:
        df_f = df_f[df_f["parent"].isin(parent_subset)].copy()
        if not df_tr.empty: df_tr = df_tr[df_tr["parent"].isin(parent_subset)].copy()
        if not df_d.empty:  df_d = df_d[df_d["parent"].isin(parent_subset)].copy()
        if not df_w.empty:  df_w = df_w[df_w["parent"].isin(parent_subset)].copy()
        if not df_ow.empty: df_ow = df_ow[df_ow["parent"].isin(parent_subset)].copy()
        if not df_lh.empty: df_lh = df_lh[df_lh["parent"].isin(parent_subset)].copy()

    K_max = int(df_f["K_used"].max())
    n_parents = int(df_f["parent"].nunique())
    out = {"tag": tag, "K_max": K_max, "n_parents": n_parents,
           "facil": [], "facil_shell1": [], "timeres": [], "directional": [], "wing": {}, "ordered_wing": {}}

    # 1. Symmetric Chacko facilitation summary
    for (K_u, dt, cs, cd, rb), g in df_f.groupby(["K_used", "dt", "ch_src", "ch_dst", "rbin"]):
        phi, phi_se, phi_lo, phi_hi = boot_phi_exact(g["cov_sum"], g["null_sum"], float(K_u))
        dr, dr_se, dr_lo, dr_hi = boot_mean(g["Delta_R"])
        cphi, cphi_se, _, _ = boot_ratio(g["chacko_pair_phi"] * g["chacko_npairs"], g["chacko_npairs"])
        pin, pin_se, _, _ = boot_ratio(g["Pin_num"], g["Pin_den"])
        pnear, pnear_se, _, _ = boot_ratio(g["Pnear_num"], g["Pnear_den"])
        pin_ratio = (pin / pnear) if pnear > 1e-12 else np.nan
        ent, ent_se, _, _ = boot_phi_exact(g["entrain_num"] - g["entrain_den"], g["entrain_den"], float(K_u))
        out["facil"].append({
            "K_used": int(K_u), "dt": float(dt), "ch_src": int(cs), "ch_dst": int(cd),
            "rbin": int(rb), "r_lo": float(g["r_lo"].iloc[0]), "r_hi": float(g["r_hi"].iloc[0]),
            "r_mid": 0.5 * float(g["r_lo"].iloc[0] + g["r_hi"].iloc[0]),
            "p_src": float(g["p_src_mean"].mean()), "p_dst": float(g["p_dst_mean"].mean()),
            "Phi_df": phi, "Phi_se": phi_se, "Phi_ci": [phi_lo, phi_hi],
            "Delta_R": dr, "Delta_R_se": dr_se, "Delta_R_ci": [dr_lo, dr_hi],
            "chacko_phi": cphi, "chacko_se": cphi_se, "chacko_npairs": int(g["chacko_npairs"].sum()),
            "Pin": pin, "Pin_se": pin_se, "Pnear": pnear, "Pnear_se": pnear_se,
            "Pin_over_Pnear": float(pin_ratio) if np.isfinite(pin_ratio) else None,
            "Phi_entrain": ent, "Phi_entrain_se": ent_se,
        })

    # 1b. Pooled first-coordination-shell summary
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
            dr_p = g.groupby("parent").apply(
                lambda x: np.sum(x["Delta_R"] * x["n_pairs"]) / max(1, np.sum(x["n_pairs"])), include_groups=False).values
            phi, phi_se, phi_lo, phi_hi = boot_phi_exact(gp["cov_sum"], gp["null_sum"], float(K_u))
            dr, dr_se, dr_lo, dr_hi = boot_mean(dr_p)
            cphi, cphi_se, _, _ = boot_ratio(gp["cphi_w"], gp["chacko_npairs"])
            ent, ent_se, _, _ = boot_phi_exact(gp["entrain_num"] - gp["entrain_den"], gp["entrain_den"], float(K_u))
            pin, pin_se, _, _ = boot_ratio(gp["Pin_num"], gp["Pin_den"])
            pnear, pnear_se, _, _ = boot_ratio(gp["Pnear_num"], gp["Pnear_den"])
            out["facil_shell1"].append({
                "shell": shell_lbl, "K_used": int(K_u), "dt": float(dt), "ch_src": int(cs), "ch_dst": int(cd),
                "Phi_df": phi, "Phi_se": phi_se, "Phi_ci": [phi_lo, phi_hi],
                "Delta_R": dr, "Delta_R_se": dr_se, "Delta_R_ci": [dr_lo, dr_hi],
                "chacko_phi": cphi, "chacko_se": cphi_se, "chacko_npairs": int(gp["chacko_npairs"].sum()),
                "Phi_entrain": ent, "Phi_entrain_se": ent_se,
                "Pin": pin, "Pin_se": pin_se, "Pnear": pnear, "Pnear_se": pnear_se,
                "Pin_over_Pnear": float(pin / pnear) if pnear > 1e-12 else None,
            })

    # 2. Time-resolved propagation summary
    if not df_tr.empty:
        for (dt0, tlag, rb), g in df_tr.groupby(["dt0", "tlag", "rbin"]):
            phi, phi_se, _, _ = boot_phi_exact(g["cov_sum"], g["null_sum"], float(K_max))
            dr, dr_se, _, _ = boot_mean(g["Delta_R"])
            pc, _, _, _ = boot_ratio(g["P_cond_num"], g["P_cond_den"])
            p0, _, _, _ = boot_ratio(g["P_ctrl_num"], g["P_ctrl_den"])
            out["timeres"].append({
                "dt0": float(dt0), "tlag": float(tlag), "rbin": int(rb),
                "r_mid": 0.5 * float(g["r_lo"].iloc[0] + g["r_hi"].iloc[0]),
                "Phi_df": phi, "Phi_se": phi_se, "Delta_R": dr, "Delta_R_se": dr_se,
                "P_cond": pc, "P_ctrl": p0,
            })

    # 3. Directional anisotropy summary
    if not df_d.empty:
        for (dt, ax, cb), g in df_d.groupby(["dt", "axis_type", "cos2_bin"]):
            phi, phi_se, _, _ = boot_phi_exact(g["cov_sum"], g["null_sum"], float(K_max))
            dr, dr_se, _, _ = boot_mean(g["Delta_R"])
            out["directional"].append({
                "dt": float(dt), "axis_type": ax, "cos2_bin": int(cb),
                "cos2_mid": 0.125 + 0.25 * int(cb),
                "Phi_df": phi, "Phi_se": phi_se, "Delta_R": dr, "Delta_R_se": dr_se,
            })

    # 4. Coarse log-time wing decomposition (full + matched t<=43 if tmax > 50)
    if not df_w.empty:
        out["wing"] = summarize_coarse_wing_window(df_w)
        if float(df_w["t"].max()) > 50.0:
            out["wing_matched42"] = summarize_coarse_wing_window(df_w, tmax_cap=43.0)

    # 5. Fine-resolution ordered-shuffle & survival-hazard decomposition
    if not df_ow.empty:
        out["ordered_wing"] = summarize_ordered_wing(df_ow, df_lh)
        if float(df_ow["t"].max()) > 50.0:
            out["ordered_wing_matched42"] = summarize_ordered_wing(df_ow, df_lh, tmax_cap=43.0)

    return out


def summarize_interv_dataset(tag, prefix):
    df = safe_read_csv(f"{prefix}_interv_by_trig.csv")
    if df.empty:
        return None
    n_trig_tot = len(df.groupby(["parent", "trig_idx"]))
    out = {"tag": tag, "n_triggers": int(n_trig_tot), "mean_dE_flip": float(df["dE_flip"].mean()), "rows": [], "shell1": []}
    for (tv, rb), g in df.groupby(["t", "rbin"]):
        g_rot, g_rot_se, g_lo, g_hi = boot_mean(g["G_rot"])
        pf_r, _, _, _ = boot_mean(g["P_flip_rot"])
        pc_r, _, _, _ = boot_mean(g["P_ctrl_rot"])
        ratio_r, ratio_se, _, _ = boot_ratio(g["P_flip_rot"], g["P_ctrl_rot"])
        g_tr, g_tr_se, _, _ = boot_mean(g["G_tr"])
        ratio_tr, ratio_tr_se, _, _ = boot_ratio(g["P_flip_tr"], g["P_ctrl_tr"])
        dc2_ex, dc2_se, _, _ = boot_mean(g["dC2_flip"] - g["dC2_ctrl"])
        out["rows"].append({
            "t": float(tv), "rbin": int(rb),
            "r_lo": float(g["r_lo"].iloc[0]), "r_hi": float(g["r_hi"].iloc[0]),
            "r_mid": 0.5 * float(g["r_lo"].iloc[0] + g["r_hi"].iloc[0]),
            "P_flip_rot": pf_r, "P_ctrl_rot": pc_r,
            "G_rot": g_rot, "G_rot_se": g_rot_se, "G_rot_ci": [g_lo, g_hi],
            "R_int_rot": ratio_r, "R_int_rot_se": ratio_se,
            "G_tr": g_tr, "G_tr_se": g_tr_se, "R_int_tr": ratio_tr, "R_int_tr_se": ratio_tr_se,
            "dC2_excess": dc2_ex, "dC2_excess_se": dc2_se,
        })
    for sh_lbl, rbins in [("r<1.8", [0, 1]), ("r<2.3", [0, 1, 2])]:
        sub_s = df[df["rbin"].isin(rbins)]
        for tv, g in sub_s.groupby("t"):
            gt = g.groupby(["parent", "trig_idx"]).apply(lambda x: pd.Series({
                "P_flip_rot": np.sum(x["P_flip_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "P_ctrl_rot": np.sum(x["P_ctrl_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "G_rot": np.sum(x["G_rot"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "G_tr": np.sum(x["G_tr"] * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
                "dC2_ex": np.sum((x["dC2_flip"] - x["dC2_ctrl"]) * x["n_mol"]) / max(1, np.sum(x["n_mol"])),
            }), include_groups=False)
            g_rot, g_rot_se, g_lo, g_hi = boot_mean(gt["G_rot"])
            pf_r, _, _, _ = boot_mean(gt["P_flip_rot"])
            pc_r, _, _, _ = boot_mean(gt["P_ctrl_rot"])
            ratio_r, ratio_se, _, _ = boot_ratio(gt["P_flip_rot"], gt["P_ctrl_rot"])
            dc2, dc2_se, _, _ = boot_mean(gt["dC2_ex"])
            out["shell1"].append({
                "shell": sh_lbl, "t": float(tv),
                "P_flip_rot": pf_r, "P_ctrl_rot": pc_r,
                "G_rot": g_rot, "G_rot_se": g_rot_se, "G_rot_ci": [g_lo, g_hi],
                "R_int_rot": ratio_r, "R_int_rot_se": ratio_se,
                "dC2_ex": dc2, "dC2_ex_se": dc2_se,
            })
    return out


def pool_facil_datasets(dfs_list, K_eff=64.0):
    dfs = []
    for idx_d, df in enumerate(dfs_list):
        if df.empty:
            continue
        d = df.copy()
        d["parent"] = d["parent"] + 100 * idx_d
        dfs.append(d)
    if not dfs:
        return None
    df_all = pd.concat(dfs, ignore_index=True)
    sub20 = df_all[(df_all["K_used"] == int(K_eff)) & (df_all["dt"] == 20.0) &
                   (df_all["ch_src"] == 0) & (df_all["ch_dst"] == 0)]
    pool = {"n_parents": int(df_all["parent"].nunique()), "shell1": [], "by_rbin_dt20": []}
    for rb, g in sub20.groupby("rbin"):
        phi, phi_se, lo, hi = boot_phi_exact(g["cov_sum"], g["null_sum"], K_eff)
        dr, dr_se, _, _ = boot_mean(g["Delta_R"])
        ent, ent_se, _, _ = boot_phi_exact(g["entrain_num"] - g["entrain_den"], g["entrain_den"], K_eff)
        pool["by_rbin_dt20"].append({
            "rbin": int(rb), "r_lo": float(g["r_lo"].iloc[0]), "r_hi": float(g["r_hi"].iloc[0]),
            "r_mid": 0.5 * float(g["r_lo"].iloc[0] + g["r_hi"].iloc[0]),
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
        dr_p = ss.groupby("parent").apply(
            lambda x: np.sum(x["Delta_R"] * x["n_pairs"]) / max(1, np.sum(x["n_pairs"])), include_groups=False).values
        phi, phi_se, lo, hi = boot_phi_exact(gp["cov_sum"], gp["null_sum"], K_eff)
        dr, dr_se, dr_lo, dr_hi = boot_mean(dr_p)
        cphi, cphi_se, _, _ = boot_ratio(gp["cphi_w"], gp["chacko_npairs"])
        ent, ent_se, _, _ = boot_phi_exact(gp["entrain_num"] - gp["entrain_den"], gp["entrain_den"], K_eff)
        pin, _, _, _ = boot_ratio(gp["Pin_num"], gp["Pin_den"])
        pnear, _, _, _ = boot_ratio(gp["Pnear_num"], gp["Pnear_den"])
        pool["shell1"].append({
            "shell": sh_lbl, "Phi_df": phi, "Phi_se": phi_se, "Phi_ci": [lo, hi],
            "Delta_R": dr, "Delta_R_se": dr_se, "Delta_R_ci": [dr_lo, dr_hi],
            "chacko_phi": cphi, "chacko_se": cphi_se,
            "Phi_entrain": ent, "Phi_entrain_se": ent_se, "Pin": pin, "Pnear": pnear,
            "Pin_over_Pnear": float(pin / pnear) if pnear > 1e-12 else None,
        })
    return pool


def boot_temp_contrast(df_a, df_b, K_a=64.0, K_b=64.0, rbins=(0, 1), n_boot=2000):
    """Independent-parent bootstrap for Phi(A) - Phi(B) and Delta_R(A) - Delta_R(B)."""
    def prep(df, K_u):
        s = df[(df["K_used"] == int(K_u)) & (df["dt"] == 20.0) &
               (df["ch_src"] == 0) & (df["ch_dst"] == 0) & (df["rbin"].isin(rbins))]
        gp = s.groupby("parent", as_index=False).agg({"cov_sum": "sum", "null_sum": "sum"})
        dr_p = s.groupby("parent").apply(
            lambda x: np.sum(x["Delta_R"] * x["n_pairs"]) / max(1, np.sum(x["n_pairs"])), include_groups=False).values
        pab = np.maximum(0.0, gp["null_sum"].values + ((K_u - 1.0) / K_u) * gp["cov_sum"].values)
        pnu = np.maximum(0.0, gp["null_sum"].values - (1.0 / K_u) * gp["cov_sum"].values)
        return pab, pnu, dr_p

    pab_a, pnu_a, dr_a = prep(df_a, K_a)
    pab_b, pnu_b, dr_b = prep(df_b, K_b)
    rng = np.random.default_rng(9991)
    ia = rng.integers(0, len(pab_a), size=(n_boot, len(pab_a)))
    ib = rng.integers(0, len(pab_b), size=(n_boot, len(pab_b)))
    phi_a = np.sum(pab_a[ia], axis=1) / np.maximum(1e-15, np.sum(pnu_a[ia], axis=1))
    phi_b = np.sum(pab_b[ib], axis=1) / np.maximum(1e-15, np.sum(pnu_b[ib], axis=1))
    dphi = phi_a - phi_b
    ddr = np.mean(dr_a[ia], axis=1) - np.mean(dr_b[ib], axis=1)
    est_dphi = float(np.sum(pab_a) / np.sum(pnu_a) - np.sum(pab_b) / np.sum(pnu_b))
    est_ddr = float(np.mean(dr_a) - np.mean(dr_b))
    return {
        "dPhi": est_dphi, "dPhi_se": float(np.std(dphi, ddof=1)),
        "dPhi_ci": [float(np.percentile(dphi, 2.5)), float(np.percentile(dphi, 97.5))],
        "dDelta_R": est_ddr, "dDelta_R_se": float(np.std(ddr, ddof=1)),
        "dDelta_R_ci": [float(np.percentile(ddr, 2.5)), float(np.percentile(ddr, 97.5))],
    }


def pool_ordered_wing(ow_pairs, lh_pairs):
    """Pool ordered_wing & lag_hist CSVs across (M=256, M=500) with molecule-count weighting."""
    ows, lhs = [], []
    scale_cols = ["f_tot", "f_ord_real", "f_ord_shuf", "f_tie_real", "f_tie_shuf",
                  "dC2_ord_real", "dC2_ord_shuf",
                  "df_haz_d0", "df_haz_d05", "df_haz_d1", "df_haz_d2", "df_haz_d4",
                  "dC2_haz_d0", "dC2_haz_d05", "dC2_haz_d1", "dC2_haz_d2", "dC2_haz_d4"]
    for idx_d, (df_ow, M_val) in enumerate(ow_pairs):
        if df_ow.empty:
            continue
        d = df_ow.copy()
        d["parent"] = d["parent"] + 100 * idx_d
        w = M_val / 500.0
        for col in scale_cols:
            if col in d.columns:
                d[col] = d[col] * w
        ows.append(d)
    for idx_d, (df_lh, M_val) in enumerate(lh_pairs):
        if df_lh.empty:
            continue
        d = df_lh.copy()
        d["parent"] = d["parent"] + 100 * idx_d
        # val_a, val_b in haz_ratio are raw counts (already weighted by M); val_c, val_d are normalized per K*M
        m_hr = d["kind"] == "haz_ratio"
        w = M_val / 500.0
        d.loc[m_hr, "val_c"] = d.loc[m_hr, "val_c"] * w
        d.loc[m_hr, "val_d"] = d.loc[m_hr, "val_d"] * w
        lhs.append(d)
    if not ows:
        return {}
    df_ow_all = pd.concat(ows, ignore_index=True)
    df_lh_all = pd.concat(lhs, ignore_index=True) if lhs else pd.DataFrame()
    return summarize_ordered_wing(df_ow_all, df_lh_all)


if __name__ == "__main__":
    summary = {"iso": {}, "interv": {}, "temp_contrasts": {}}
    iso_specs = [
        ("M256_T100", os.path.join(DATA_DIR, "iso_m256_T100"), None),
        ("M256_T095", os.path.join(DATA_DIR, "iso_m256_T095"), None),
        ("M256_T095_t40", os.path.join(DATA_DIR, "iso_m256_T095_t40"), None),
        ("M256_T092", os.path.join(DATA_DIR, "iso_m256_T092"), None),
        ("M256_T088", os.path.join(DATA_DIR, "iso_m256_T088"), None),
        ("M500_T100", os.path.join(DATA_DIR, "iso_m500_T100"), None),
        ("M500_T095", os.path.join(DATA_DIR, "iso_m500_T095"), None),
        ("M500_T095_3p", os.path.join(DATA_DIR, "iso_m500_T095"), [0, 1, 2]),
    ]
    for tag, pref, psub in iso_specs:
        res = summarize_iso_dataset(tag, pref, parent_subset=psub)
        if res is not None:
            summary["iso"][tag] = res
            s18 = [s for s in res["facil_shell1"] if s["shell"] == "r<1.8" and s["K_used"] == res["K_max"]
                   and abs(s["dt"] - 20.0) < 1e-6 and s["ch_src"] == 0 and s["ch_dst"] == 0]
            print(f"\n=== ISO {tag} (nP={res['n_parents']}, K={res['K_max']}) ===")
            if s18:
                x = s18[0]
                print(f"  r<1.8 dt=20: Phi={x['Phi_df']:.3f}±{x['Phi_se']:.3f} CI[{x['Phi_ci'][0]:.2f},{x['Phi_ci'][1]:.2f}] "
                      f"| dR={x['Delta_R']*100:+.3f}±{x['Delta_R_se']*100:.3f}% | chacko={x['chacko_phi']:.2f} | Ent={x['Phi_entrain']:.2f}")
            w = res["wing"]
            if w:
                ce = w["curves"][-1]
                print(f"  COARSE WING [t<={w['fit_window'][1]:.0f}]: F_any={ce['F_causal18']*100:.1f}±{ce['F_causal18_se']*100:.1f}% "
                      f"= seq({ce['F_seq18']*100:+.1f}±{ce['F_seq18_se']*100:.1f}%) + coj({ce['F_coj18']*100:+.1f}±{ce['F_coj18_se']*100:.1f}%)")
                print(f"    sigma_real={w['sigma_real']:.3f} | dsig_any={w['dsigma18']:+.3f}±{w['dsigma18_se']:.3f} "
                      f"| dsig_seq={w['dsigma_seq18']:+.3f}±{w['dsigma_seq18_se']:.3f} | dsig_coj={w['dsigma_coj18']:+.3f}±{w['dsigma_coj18_se']:.3f}")
            ow = res.get("ordered_wing", {})
            for mkey in ["raw_mob_r18", "pers_mob_r18", "pers_cum_r18"]:
                if mkey in ow:
                    o = ow[mkey]
                    os_d = o["ord_shuf"]
                    print(f"  FINE {mkey}: F_ord(T_n<T_m)={os_d['F_end']*100:+.1f}±{os_d['F_end_se']*100:.1f}% (tie={os_d['F_tie_end']*100:.2f}%), "
                          f"dsig_ord={os_d['dsigma']:+.3f}±{os_d['dsigma_se']:.3f}")
                    hstr = " | ".join(f"d={d}: F={o['haz'][d]['F_end']*100:+.1f}±{o['haz'][d]['F_end_se']*100:.1f}%, "
                                      f"ds={o['haz'][d]['dsigma']:+.3f}±{o['haz'][d]['dsigma_se']:.3f}"
                                      for d in ["0.0", "0.5", "1.0", "2.0", "4.0"])
                    print(f"    HAZ: {hstr}")

    # Pooled T=0.95 (both 7-parent original and 8-parent full) and T=1.00 (8-parent)
    df256_95 = safe_read_csv(os.path.join(DATA_DIR, "iso_m256_T095_facil_by_parent.csv"))
    df500_95 = safe_read_csv(os.path.join(DATA_DIR, "iso_m500_T095_facil_by_parent.csv"))
    df256_100 = safe_read_csv(os.path.join(DATA_DIR, "iso_m256_T100_facil_by_parent.csv"))
    df500_100 = safe_read_csv(os.path.join(DATA_DIR, "iso_m500_T100_facil_by_parent.csv"))
    if not df256_95.empty and not df500_95.empty:
        summary["T095_pooled"] = pool_facil_datasets([df256_95, df500_95], 64.0)
        df500_95_3p = df500_95[df500_95["parent"].isin([0, 1, 2])]
        summary["T095_pooled_7p"] = pool_facil_datasets([df256_95, df500_95_3p], 64.0)
    if not df256_100.empty and not df500_100.empty:
        summary["T100_pooled"] = pool_facil_datasets([df256_100, df500_100], 64.0)

    # 8-parent molecule-weighted pooled ordered/survival-hazard decomposition at T=0.95 and T=1.00
    for lbl_p, p256, p500 in [
        ("T095_pooled_ordered", "iso_m256_T095_t40", "iso_m500_T095"),
        ("T100_pooled_ordered", "iso_m256_T100", "iso_m500_T100"),
    ]:
        ow256 = safe_read_csv(os.path.join(DATA_DIR, f"{p256}_ordered_wing_by_parent.csv"))
        ow500 = safe_read_csv(os.path.join(DATA_DIR, f"{p500}_ordered_wing_by_parent.csv"))
        lh256 = safe_read_csv(os.path.join(DATA_DIR, f"{p256}_lag_hist_by_parent.csv"))
        lh500 = safe_read_csv(os.path.join(DATA_DIR, f"{p500}_lag_hist_by_parent.csv"))
        if not ow256.empty and not ow500.empty:
            summary[lbl_p] = pool_ordered_wing([(ow256, 256.0), (ow500, 500.0)], [(lh256, 256.0), (lh500, 500.0)])
            print(f"\n=== {lbl_p} (8 parents, molecule-weighted) ===")
            for mkey in ["pers_cum_r18", "pers_mob_r18", "raw_mob_r18"]:
                if mkey in summary[lbl_p]:
                    o = summary[lbl_p][mkey]
                    hstr = " | ".join(
                        f"d={d}: H={[z for z in o['haz_ratios'] if abs(z['delta']-float(d))<1e-6][0]['H_seq']:.2f}, "
                        f"F={o['haz'][d]['F_end']*100:+.1f}±{o['haz'][d]['F_end_se']*100:.1f}%, "
                        f"ds={o['haz'][d]['dsigma']:+.3f}±{o['haz'][d]['dsigma_se']:.3f}"
                        for d in ["0.0", "1.0", "2.0", "4.0"]
                    )
                    print(f"  {mkey:12s}: {hstr}")

    # Temperature contrast tests
    if not df500_95.empty and not df500_100.empty:
        summary["temp_contrasts"]["M500_T095_vs_T100_r18"] = boot_temp_contrast(df500_95, df500_100, 64.0, 64.0, (0, 1))
        summary["temp_contrasts"]["M500_T095_vs_T100_r23"] = boot_temp_contrast(df500_95, df500_100, 64.0, 64.0, (0, 1, 2))
    if not df256_95.empty and not df256_100.empty:
        summary["temp_contrasts"]["M256_T095_vs_T100_r18"] = boot_temp_contrast(df256_95, df256_100, 64.0, 64.0, (0, 1))
    df256_88 = safe_read_csv(os.path.join(DATA_DIR, "iso_m256_T088_facil_by_parent.csv"))
    if not df256_88.empty and not df256_100.empty:
        summary["temp_contrasts"]["M256_T088_vs_T100_r18"] = boot_temp_contrast(df256_88, df256_100, 80.0, 64.0, (0, 1))

    # Interventional datasets
    for tag, pref in [
        ("M256_T095", os.path.join(DATA_DIR, "interv_m256_T095")),
        ("M256_T092", os.path.join(DATA_DIR, "interv_m256_T092")),
        ("M256_T088", os.path.join(DATA_DIR, "interv_m256_T088")),
        ("M256_T085", os.path.join(DATA_DIR, "interv_m256_T085")),
        ("M256_T082", os.path.join(DATA_DIR, "interv_m256_T082")),
    ]:
        res = summarize_interv_dataset(tag, pref)
        if res is not None:
            summary["interv"][tag] = res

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
                    cm, cse, clo, chi = boot_mean(gt["dC2"])
                    rm, rse, _, _ = boot_ratio(gt["Pf"], gt["Pc"])
                    ic_c2 = gt.groupby(["T", "parent"])["dC2"].mean().values
                    ch_c2 = gt.groupby("parent")["dC2"].mean().values
                    se_ic = float(np.std(ic_c2, ddof=1) / np.sqrt(len(ic_c2))) if len(ic_c2) > 1 else 0.0
                    se_ch = float(np.std(ch_c2, ddof=1) / np.sqrt(len(ch_c2))) if len(ch_c2) > 1 else 0.0
                    ipool["shell1"].append({
                        "shell": sh_lbl, "subset": subset_lbl, "t": float(tv), "n_trig": int(len(gt)),
                        "P_flip": float(gt["Pf"].mean()), "P_ctrl": float(gt["Pc"].mean()),
                        "G_rot": gm, "G_rot_se": gse, "G_rot_ci": [glo, ghi],
                        "R_int": rm, "R_int_se": rse,
                        "dC2_ex": cm, "dC2_ex_se": cse, "dC2_ex_ci": [clo, chi],
                        "dC2_ex_se_ic": se_ic, "dC2_ex_se_chain": se_ch,
                    })
        summary["interv_pooled"] = ipool

    with open(os.path.join(DATA_DIR, "summary_all.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved summary_all.json")
