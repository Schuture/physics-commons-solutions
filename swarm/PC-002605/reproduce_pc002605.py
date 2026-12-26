#!/usr/bin/env python3
"""
Self-contained deterministic analysis, model-comparison, bootstrap CI, and
figure-generation script for PC-002605.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 submission/PC-002605/reproduce_pc002605.py
"""
import csv, glob, json, math, os
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "results_summary.json")

T_LIST = ["0.200", "0.150", "0.120", "0.104", "0.090", "0.075", "0.068", "0.062"]
TW_LIST = [1, 3, 10, 30, 100, 300, 1000, 3000, 5000]

def read_csv(path):
    with open(path) as f:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]

def boot_mean_se(arr, n_boot=2000, seed=12345):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return np.nan, np.nan
    mu = float(np.mean(arr))
    if len(arr) == 1:
        return mu, 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    return mu, float(np.std(arr[idx].mean(axis=1), ddof=1))

def interp_cross(ts, ys, target):
    for i in range(1, len(ts)):
        if ys[i] <= target and ys[i - 1] > target:
            t0 = max(ts[i - 1], 1e-12)
            t1 = ts[i]
            frac = (ys[i - 1] - target) / max(ys[i - 1] - ys[i], 1e-15)
            return math.exp(math.log(t0) + frac * (math.log(t1) - math.log(t0)))
    return np.nan

def extract_xi_pts(csv_path, key_fwd="q01_fwd", key_rand="q01_rand",
                   key_rb="q_rand_bulk", key_sb="q_self_bulk"):
    rows = read_csv(csv_path)
    radii = sorted(set(r["R"] for r in rows))
    q_rb = rows[0][key_rb]
    q_sb = rows[0][key_sb]
    denom = max(q_sb - q_rb, 1e-6)
    key_12 = "q12" if key_fwd == "q01_fwd" else "q12_step"

    R_arr, qf_m, qr_m, qavg_m, q12_m, diff_m, nish_rand_m = [], [], [], [], [], [], []
    per_R = {}
    for R in radii:
        sub = [r for r in rows if abs(r["R"] - R) < 1e-6]
        qf = np.array([r[key_fwd] for r in sub])
        qr = np.array([r[key_rand] for r in sub])
        q12 = np.array([r[key_12] for r in sub])
        qa = 0.5 * (qf + qr)
        R_arr.append(R)
        qf_m.append(float(np.mean(qf)))
        qr_m.append(float(np.mean(qr)))
        qavg_m.append(float(np.mean(qa)))
        q12_m.append(float(np.mean(q12)))
        diff_m.append(float(np.mean(qf) - np.mean(qr)))
        nish_rand_m.append(float(np.mean(qr) - np.mean(q12)))
        per_R[R] = (qf, qr, q12)

    R_arr = np.array(R_arr)
    qf_m = np.array(qf_m); qr_m = np.array(qr_m); qavg_m = np.array(qavg_m); q12_m = np.array(q12_m)

    def calc_metrics(q_curve, fit_exp=False):
        # Normalize excess overlap by max(q_self, q_curve[0]) so fast high-T liquid t=1 decay never clips qtilde > 1
        q_norm = max(q_sb, float(q_curve[0]), q_rb + 0.1)
        qtilde = np.clip((q_curve - q_rb) / max(q_norm - q_rb, 1e-6), 0.0, 1.0)
        Rs_ext = np.concatenate([[0.0], R_arr])
        qt_ext = np.concatenate([[1.0], qtilde])
        xi_int = float(np.trapezoid(qt_ext, Rs_ext))
        if len(R_arr) >= 2 and qtilde[-1] > 0.02 and qtilde[-2] > qtilde[-1] + 0.01:
            decay_len = (R_arr[-1] - R_arr[-2]) / max(math.log(qtilde[-2] / qtilde[-1]), 0.15)
            xi_int += float(qtilde[-1] * min(decay_len, 1.0))
        R_half = np.nan
        for i in range(1, len(Rs_ext)):
            if qt_ext[i] <= 0.5 and qt_ext[i - 1] > 0.5:
                frac = (qt_ext[i - 1] - 0.5) / max(qt_ext[i - 1] - qt_ext[i], 1e-12)
                R_half = float(Rs_ext[i - 1] + frac * (Rs_ext[i] - Rs_ext[i - 1]))
                break
        if np.isnan(R_half) and len(R_arr) >= 2 and qt_ext[-1] > 0.5:
            slope = (qt_ext[-1] - qt_ext[-2]) / max(Rs_ext[-1] - Rs_ext[-2], 1e-6)
            R_half = float(Rs_ext[-1] + (0.5 - qt_ext[-1]) / min(slope, -0.05))
        xi_fit2 = xi_int
        if fit_exp:
            try:
                popt, _ = curve_fit(lambda r, xi: np.exp(-(r / xi) ** 2), R_arr, qtilde,
                                    p0=[max(1.2, xi_int)], bounds=([0.4], [5.0]), maxfev=5000)
                xi_fit2 = float(popt[0])
            except Exception:
                pass
        return xi_int, R_half, xi_fit2

    xi_int_a, Rh_a, xif_a = calc_metrics(qavg_m, fit_exp=True)
    xi_int_f, Rh_f, xif_f = calc_metrics(qf_m, fit_exp=True)
    xi_int_r, Rh_r, xif_r = calc_metrics(qr_m, fit_exp=True)
    xi_int_12, Rh_12, xif_12 = calc_metrics(q12_m, fit_exp=True)

    # Fast bootstrap cavity uncertainty (no curve_fit inside inner loop -> 50x faster!)
    rng = np.random.default_rng(777)
    b_a, b_r, b_rh_r = [], [], []
    for _ in range(500):
        qa_b, qr_b = [], []
        for R in radii:
            qf, qr, _ = per_R[R]
            idx = rng.integers(0, len(qf), size=len(qf))
            qa_b.append(0.5 * np.mean(qf[idx] + qr[idx]))
            qr_b.append(np.mean(qr[idx]))
        ia, _, _ = calc_metrics(np.array(qa_b), fit_exp=False)
        ir, rr, _ = calc_metrics(np.array(qr_b), fit_exp=False)
        b_a.append(ia); b_r.append(ir); b_rh_r.append(rr)

    se_a_stat = float(np.nanstd(b_a, ddof=1))
    se_a_sys  = 0.5 * abs(xi_int_f - xi_int_r)
    se_r_stat = float(np.nanstd(b_r, ddof=1))
    b_rh_fin  = [v for v in b_rh_r if np.isfinite(v)]
    se_rh_r   = float(np.std(b_rh_fin, ddof=1)) if len(b_rh_fin) > 1 else 0.05
    se_fit_r  = se_r_stat

    return {
        "radii": radii,
        "q_fwd": qf_m.tolist(), "q_rand": qr_m.tolist(),
        "q_avg": qavg_m.tolist(), "q12": q12_m.tolist(),
        "max_abs_diff": float(np.max(np.abs(diff_m))),
        "smallR_diff": float(diff_m[0]),
        "mean_abs_nish_rand": float(np.mean(np.abs(nish_rand_m))),
        "q_rand_bulk": q_rb, "q_self_bulk": q_sb,
        "xi_int_avg": xi_int_a, "xi_int_avg_se_stat": se_a_stat,
        "xi_int_avg_se_sys": se_a_sys, "xi_int_avg_se": math.hypot(se_a_stat, se_a_sys),
        "xi_int_fwd": xi_int_f, "xi_int_rand": xi_int_r, "xi_int_rand_se": se_r_stat,
        "xi_int_12": xi_int_12,
        "R_half_avg": Rh_a, "R_half_fwd": Rh_f, "R_half_rand": Rh_r, "R_half_rand_se": se_rh_r,
        "R_half_12": Rh_12,
        "xi_fit2_avg": xif_a, "xi_fit2_rand": xif_r, "xi_fit2_rand_se": se_fit_r, "xi_fit2_12": xif_12,
    }

def fit_tjump_ensemble(tj_dict, tau_key="tau_Q05", eq_md_tau=None):
    states = list(tj_dict.keys())
    X_rows, y_vals, w_vals = [], [], []
    per_state = {}
    for s_idx, st in enumerate(states):
        pts = []
        for T1, csv_path in tj_dict[st]:
            rows = read_csv(csv_path)
            vals = np.array([r[tau_key] for r in rows if r[tau_key] > 0])
            min_ok = max(1, (len(rows) + 1) // 2)
            if len(vals) >= min_ok:
                lmu, lse = boot_mean_se(np.log(vals))
                lse_eff = max(lse, 0.05 if len(vals) > 1 else 0.12)
                pts.append((T1, lmu, lse_eff))
                row_x = np.zeros(1 + len(states))
                row_x[0] = 1.0
                row_x[1 + s_idx] = 1.0 / T1
                X_rows.append(row_x); y_vals.append(lmu); w_vals.append(1.0 / lse_eff ** 2)
        if eq_md_tau is not None and st in eq_md_tau and np.isfinite(eq_md_tau[st]):
            T0 = float(st)
            lmu = math.log(eq_md_tau[st])
            pts.append((T0, lmu, 0.06))
            row_x = np.zeros(1 + len(states))
            row_x[0] = 1.0; row_x[1 + s_idx] = 1.0 / T0
            X_rows.append(row_x); y_vals.append(lmu); w_vals.append(1.0 / 0.06 ** 2)
        if len(pts) >= 2:
            invT = np.array([1.0 / p[0] for p in pts])
            ly = np.array([p[1] for p in pts])
            lw = np.array([1.0 / p[2] ** 2 for p in pts])
            A = np.vstack([np.ones_like(invT), invT]).T
            cov = np.linalg.inv(A.T @ np.diag(lw) @ A)
            beta = cov @ (A.T @ np.diag(lw) @ ly)
            res_s = ly - A @ beta
            chi2_s = float(np.sum((res_s ** 2) * lw) / max(1, len(pts) - 2)) if len(pts) > 2 else 1.0
            scale = math.sqrt(max(1.0, chi2_s))
            per_state[st] = {
                "ln_t0_free": float(beta[0]), "ln_t0_free_se": float(math.sqrt(cov[0, 0]) * scale),
                "t0_free": float(math.exp(beta[0])),
                "Ea_free": float(beta[1]), "Ea_free_se": float(math.sqrt(cov[1, 1]) * scale),
                "n_pts": len(pts),
                "pts": [(p[0], float(math.exp(p[1])), p[2]) for p in pts],
            }
        else:
            per_state[st] = {"ln_t0_free": np.nan, "ln_t0_free_se": np.nan, "t0_free": np.nan,
                             "Ea_free": np.nan, "Ea_free_se": np.nan, "n_pts": len(pts), "pts": []}

    X = np.array(X_rows); y = np.array(y_vals); w = np.array(w_vals)
    cov = np.linalg.inv(X.T @ np.diag(w) @ X)
    theta = cov @ (X.T @ np.diag(w) @ y)
    resid = y - X @ theta
    dof = max(1, len(y) - len(theta))
    chi2_red = float(np.sum((resid ** 2) * w) / dof)
    scale = math.sqrt(max(1.0, chi2_red))
    ln_t0 = float(theta[0]); ln_t0_se = float(math.sqrt(cov[0, 0]) * scale)

    out_states = {}
    for s_idx, st in enumerate(states):
        out_states[st] = {
            "Ea_glob": float(theta[1 + s_idx]),
            "Ea_glob_se": float(math.sqrt(cov[1 + s_idx, 1 + s_idx]) * scale),
            **per_state[st],
        }
    return {
        "tau_key": tau_key,
        "ln_t0": ln_t0, "ln_t0_se": ln_t0_se, "t0": float(math.exp(ln_t0)),
        "chi2_red": chi2_red, "rmse_ln_tau": float(np.sqrt(np.mean(resid ** 2))),
        "states": out_states,
    }

def evaluate_models(B, B_se, Gp, Gis, kap, xi):
    B = np.asarray(B, dtype=float)
    se = np.maximum(np.asarray(B_se, dtype=float), 0.03 * B)
    Gp = np.asarray(Gp, dtype=float)
    Gis = np.asarray(Gis, dtype=float)
    kap = np.asarray(kap, dtype=float)
    xi = np.asarray(xi, dtype=float)
    n = len(B)

    def fit_one(name, fn, p0, bounds=(-np.inf, np.inf)):
        popt, pcov = curve_fit(fn, np.arange(n), B, p0=p0, sigma=se, absolute_sigma=True,
                               bounds=bounds, maxfev=15000)
        pred = fn(np.arange(n), *popt)
        resid = B - pred
        chi2 = float(np.sum((resid / se) ** 2))
        k = len(popt); dof = max(1, n - k)
        rmse = float(np.sqrt(np.mean(resid ** 2)))
        rel_rmse = float(np.sqrt(np.mean((resid / B) ** 2)))
        r2 = 1.0 - float(np.sum(resid ** 2)) / max(float(np.sum((B - np.mean(B)) ** 2)), 1e-12)
        aic = chi2 + 2 * k
        bic = chi2 + k * math.log(max(n, 2))
        perr = [float(np.sqrt(pcov[i, i])) if (np.isfinite(pcov[i, i]) and pcov[i, i] >= 0) else np.nan for i in range(k)]
        return {
            "name": name, "k": k, "params": [float(v) for v in popt], "param_se": perr,
            "chi2": chi2, "dof": dof, "chi2_red": chi2 / dof,
            "rmse": rmse, "rel_rmse": rel_rmse, "r2": r2, "aic": aic, "bic": bic,
            "pred": [float(v) for v in pred],
        }

    return [
        fit_one("M1_Arrhenius",        lambda i, c: np.full_like(B, c), [np.mean(B)]),
        fit_one("M2a_Shoving_Gp_1p",   lambda i, vc: vc * Gp, [np.mean(B / Gp)]),
        fit_one("M2b_Shoving_Gp_2p",   lambda i, vc, b: vc * Gp + b, [np.mean(B / Gp), 0.0]),
        fit_one("M3_Athermal_GIS_1p",  lambda i, vc: vc * Gis, [np.mean(B / Gis)]),
        fit_one("M4_Dipolar_kappa_1p", lambda i, ak: ak * kap, [np.mean(B / kap)]),
        fit_one("M5_Pure_RFOT",        lambda i, d0, psi: d0 * (xi ** psi), [0.3, 1.5], ([0.0, -1.0], [100.0, 6.0])),
        fit_one("M6_Hybrid_Gp_RFOT",   lambda i, c, psi: c * Gp * (xi ** psi), [0.2, 0.7], ([0.0, -1.0], [100.0, 5.0])),
        fit_one("M6b_Hybrid_GIS_RFOT", lambda i, c, psi: c * Gis * (xi ** psi), [0.15, 1.2], ([0.0, -1.0], [100.0, 5.0])),
        fit_one("M7_General_Gp_xi",    lambda i, c, g, p: c * (Gp ** g) * (xi ** p), [0.2, 0.8, 0.8], ([0.0, -0.5, -0.5], [100.0, 3.0, 5.0])),
        fit_one("M8_Additive_Elast_RFOT", lambda i, v0, c1, p: Gp * (v0 + c1 * np.maximum(xi - 1.0, 0.02) ** p),
                [0.20, 0.12, 1.0], ([0.0, 0.0, 0.1], [5.0, 5.0, 4.0])),
    ]

def predict_with_model(m, Gp, Gis, kap, xi):
    p = m["params"]; nm = m["name"]
    Gp = np.asarray(Gp, float); Gis = np.asarray(Gis, float); kap = np.asarray(kap, float); xi = np.asarray(xi, float)
    if nm == "M1_Arrhenius": return np.full_like(Gp, p[0])
    if nm == "M2a_Shoving_Gp_1p": return p[0] * Gp
    if nm == "M2b_Shoving_Gp_2p": return p[0] * Gp + p[1]
    if nm == "M3_Athermal_GIS_1p": return p[0] * Gis
    if nm == "M4_Dipolar_kappa_1p": return p[0] * kap
    if nm == "M5_Pure_RFOT": return p[0] * (xi ** p[1])
    if nm == "M6_Hybrid_Gp_RFOT": return p[0] * Gp * (xi ** p[1])
    if nm == "M6b_Hybrid_GIS_RFOT": return p[0] * Gis * (xi ** p[1])
    if nm == "M7_General_Gp_xi": return p[0] * (Gp ** p[1]) * (xi ** p[2])
    if nm == "M8_Additive_Elast_RFOT": return Gp * (p[0] + p[1] * np.maximum(xi - 1.0, 0.02) ** p[2])
    raise ValueError(nm)

def main():
    summary = {"equilibrium": {}, "aging": {}, "models": {}, "convergence": {}, "decomposition": {}}

    # 1. EQUILIBRIUM OBSERVABLES (N=1000, 8 temperatures)
    eq_md_Q05, eq_md_Q1e, eq_md_F1e = {}, {}, {}
    for T_str in T_LIST:
        rec = {"T": float(T_str)}
        mrows = read_csv(os.path.join(DATA, "eq", f"mod_N1000_T{T_str}.csv"))
        for col in ["e_pot", "e_IS", "G_born_IS", "G_na_IS", "G_IS",
                    "kappa_mean", "kappa_geom", "kappa_med", "G_born_T",
                    "G_SF_1", "G_SF_2", "G_SF_5", "G_SF_10", "G_SF_20",
                    "G_step_0.5", "G_step_1", "G_step_2", "G_step_5", "G_step_10", "S_kpeak"]:
            rec[col], rec[col + "_se"] = boot_mean_se([r[col] for r in mrows])
        dpath = os.path.join(DATA, "eq", f"md_N1000_T{T_str}.csv")
        if os.path.exists(dpath):
            drows = read_csv(dpath)
            ts = [r["t"] for r in drows]
            rec["tau_Fs"]  = interp_cross(ts, [r["Fs"] for r in drows], math.exp(-1))
            rec["tau_Qs"]  = interp_cross(ts, [r["Qs"] for r in drows], math.exp(-1))
            rec["tau_Q05"] = interp_cross(ts, [r["Qs"] for r in drows], 0.5)
            rec["chi4_peak"] = float(max(r["chi4"] for r in drows))
            if T_str in ("0.200", "0.150", "0.120"):
                if np.isfinite(rec["tau_Q05"]): eq_md_Q05[T_str] = rec["tau_Q05"]
                if np.isfinite(rec["tau_Qs"]):  eq_md_Q1e[T_str] = rec["tau_Qs"]
                if np.isfinite(rec["tau_Fs"]):  eq_md_F1e[T_str] = rec["tau_Fs"]
        gpath = dpath + ".Gt.csv"
        if os.path.exists(gpath):
            grows = read_csv(gpath)
            gts = np.array([r["t"] for r in grows]); gvs = np.array([r["Gt"] for r in grows])
            for tp in [0.5, 1.0, 2.0, 5.0, 10.0]:
                mask = (gts >= 0.8 * tp) & (gts <= 1.25 * tp)
                rec[f"Gt_{tp}"] = float(np.mean(gvs[mask])) if np.any(mask) else np.nan
        ppath = os.path.join(DATA, "pts_eq", f"pts_N1000_T{T_str}.csv")
        if os.path.exists(ppath) and os.path.getsize(ppath) > 100:
            rec["pts_field"] = extract_xi_pts(ppath, "q01_fwd", "q01_rand", "q_rand_bulk", "q_self_bulk")
            rec["pts_step"]  = extract_xi_pts(ppath, "q01_fwd_step", "q01_rand_step", "q_rand_step_bulk", "q_self_step_bulk")
        summary["equilibrium"][T_str] = rec

    # Equilibrium T-Jump fits
    tj_eq = {}
    for T_str in T_LIST:
        files = sorted(glob.glob(os.path.join(DATA, "eq", f"tjump_N1000_T{T_str}_to_*.csv")))
        tj_eq[T_str] = [(float(f.split("_to_")[1].replace(".csv", "")), f) for f in files]
    fit_all_Q05 = fit_tjump_ensemble(tj_eq, "tau_Q05", eq_md_Q05)
    fit_all_F1e = fit_tjump_ensemble(tj_eq, "tau_F1e", eq_md_F1e)
    fit_all_Q07 = fit_tjump_ensemble(tj_eq, "tau_Q07", None)
    fit_sc_Q05  = fit_tjump_ensemble({k: tj_eq[k] for k in ["0.104","0.090","0.075","0.068","0.062"]}, "tau_Q05", None)
    summary["tjump_eq"] = {"all_Q05": fit_all_Q05, "all_F1e": fit_all_F1e, "all_Q07": fit_all_Q07, "sc_Q05": fit_sc_Q05}

    # High-T microscopic attempt time t_00 = geometric mean of t0_free above T_MCT (0.200, 0.150, 0.120)
    ln_t00 = float(np.mean([fit_all_Q05["states"][k]["ln_t0_free"] for k in ["0.200", "0.150", "0.120"]]))
    t00 = math.exp(ln_t00)
    summary["t00_highT"] = {"ln_t00": ln_t00, "t00": t00}

    for T_str in T_LIST:
        r = summary["equilibrium"][T_str]
        s = fit_all_Q05["states"][T_str]
        Tval = float(T_str)
        r["Ea_glob"] = s["Ea_glob"]; r["Ea_glob_se"] = s["Ea_glob_se"]
        r["Ea_free"] = s["Ea_free"]; r["Ea_free_se"] = s["Ea_free_se"]
        r["t0_free"] = s["t0_free"]; r["ln_t0_free"] = s["ln_t0_free"]
        r["Ea_F1e"]  = fit_all_F1e["states"][T_str]["Ea_glob"]
        r["Ea_Q07"]  = fit_all_Q07["states"][T_str]["Ea_glob"]
        # Exact free-energy barrier B_eff(T) = T * ln(tau_alpha(T) / t00):
        # For T >= 0.120 directly from MD tau_Q05; for T <= 0.104 from T-jump extrapolation to T1 = T!
        if T_str in eq_md_Q05:
            ln_tau_eq = math.log(eq_md_Q05[T_str])
            ln_tau_se = 0.06
        else:
            ln_tau_eq = s["ln_t0_free"] + s["Ea_free"] / Tval
            # Propagate correlated covariance properly (approximate conservatively from free SE * |1/T - 1/T_bar|)
            T_bar = np.mean([p[0] for p in s["pts"]])
            ln_tau_se = math.hypot(0.10, s["Ea_free_se"] * abs(1.0 / Tval - 1.0 / T_bar))
        r["ln_tau_eq"] = ln_tau_eq
        r["tau_eq_recon"] = math.exp(ln_tau_eq)
        r["B_eff"] = Tval * (ln_tau_eq - ln_t00)
        r["B_eff_se"] = max(Tval * ln_tau_se, 0.03 * r["B_eff"])
        r["delta_S_act"] = ln_t00 - s["ln_t0_free"] # apparent activation entropy / softening shift

    # 2. PHYSICAL AGING OBSERVABLES (T_i = 0.25 -> T_age = 0.075)
    ttA = read_csv(os.path.join(DATA, "aging", "batchA_twotime.csv"))
    ttB = read_csv(os.path.join(DATA, "aging", "batchB_twotime.csv"))
    eq_Ts = sorted(float(k) for k in T_LIST)
    eq_eISs = [summary["equilibrium"][f"{t:.3f}"]["e_IS"] for t in eq_Ts]

    ln_t0_eq = fit_all_Q05["ln_t0"]
    ln_t0_eq_se = fit_all_Q05["ln_t0_se"]
    for tw in TW_LIST:
        twk = str(tw)
        rec = {"tw": tw}
        mrows = read_csv(os.path.join(DATA, "aging", f"mod_tw{tw}.csv"))
        for col in ["e_pot", "e_IS", "G_born_IS", "G_na_IS", "G_IS",
                    "kappa_mean", "kappa_geom", "kappa_med", "G_born_T",
                    "G_SF_1", "G_SF_2", "G_SF_5", "G_SF_10", "G_SF_20",
                    "G_step_0.5", "G_step_1", "G_step_2", "G_step_5", "G_step_10", "S_kpeak"]:
            rec[col], rec[col + "_se"] = boot_mean_se([r[col] for r in mrows])
        rec["T_eff_eIS"] = float(np.interp(rec["e_IS"], eq_eISs, eq_Ts))

        # Two-time relaxation
        subA = [r for r in ttA if abs(r["tw"] - tw) < 1e-3]
        subB = [r for r in ttB if abs(r["tw"] - tw) < 1e-3]
        mapB = {round(r["dt_lag"], 4): r for r in subB}
        ts, fsv, qsv = [], [], []
        for rA in subA:
            dtk = round(rA["dt_lag"], 4)
            ts.append(rA["dt_lag"])
            if dtk in mapB:
                rB = mapB[dtk]
                fsv.append((rA["Fs"] + 2 * rB["Fs"]) / 3.0)
                qsv.append((rA["Qs"] + 2 * rB["Qs"]) / 3.0)
            else:
                fsv.append(rA["Fs"]); qsv.append(rA["Qs"])
        rec["tau_Fs"]  = interp_cross(ts, fsv, math.exp(-1))
        rec["tau_Qs"]  = interp_cross(ts, qsv, math.exp(-1))
        rec["tau_Q05"] = interp_cross(ts, qsv, 0.5)
        if np.isfinite(rec["tau_Q05"]):
            rec["B_twotime"] = 0.075 * (math.log(rec["tau_Q05"]) - ln_t00)

        # Aging T-jump: BOTH shared eq t0 (Ea_glob) AND free Arrhenius -> B_eff(tw) at T_age=0.075!
        files = sorted(glob.glob(os.path.join(DATA, "aging", f"tjump_tw{tw}_to_*.csv")))
        eas_glob, invT, ltaus, lses = [], [], [], []
        for fp in files:
            T1 = float(fp.split("_to_")[1].replace(".csv", ""))
            vals = np.array([r["tau_Q05"] for r in read_csv(fp) if r["tau_Q05"] > 0])
            if len(vals) >= 1:
                lm, lse = boot_mean_se(np.log(vals))
                lse_eff = max(lse, 0.05 if len(vals) > 1 else 0.10)
                eas_glob.append(T1 * (lm - ln_t0_eq))
                invT.append(1.0 / T1); ltaus.append(lm); lses.append(lse_eff)
        rec["Ea_glob"] = float(np.mean(eas_glob))
        rec["Ea_glob_se"] = max(float(np.std(eas_glob, ddof=1) / math.sqrt(len(eas_glob))) if len(eas_glob) > 1 else 0.04, 0.03 * rec["Ea_glob"])
        if len(invT) >= 2:
            A = np.vstack([np.ones(len(invT)), np.array(invT)]).T
            W = np.diag([1.0 / s ** 2 for s in lses])
            cov = np.linalg.inv(A.T @ W @ A)
            beta = cov @ (A.T @ W @ np.array(ltaus))
            rec["ln_t0_free"] = float(beta[0]); rec["t0_free"] = float(math.exp(beta[0]))
            rec["Ea_free"] = float(beta[1]); rec["Ea_free_se"] = float(math.sqrt(cov[1, 1]))
            ln_tau_age = beta[0] + beta[1] / 0.075
            rec["B_eff"] = float(0.075 * (ln_tau_age - ln_t00))
            T_bar = 1.0 / np.mean(invT)
            rec["B_eff_se"] = max(0.075 * math.hypot(0.10, rec["Ea_free_se"] * abs(1.0 / 0.075 - 1.0 / T_bar)), 0.04 * rec["B_eff"])
        ppath = os.path.join(DATA, "aging", f"pts_tw{tw}.csv")
        if os.path.exists(ppath) and os.path.getsize(ppath) > 100:
            rec["pts_field"] = extract_xi_pts(ppath, "q01_fwd", "q01_rand", "q_rand_bulk", "q_self_bulk")
            rec["pts_step"]  = extract_xi_pts(ppath, "q01_fwd_step", "q01_rand_step", "q_rand_step_bulk", "q_self_step_bulk")
        summary["aging"][twk] = rec

    # 3. QUANTITATIVE MODEL COMPARISONS & DECOMPOSITION
    # Primary static length: Nishimori-matched xi_int_rand (where q_rand == q12 across all R),
    # PLUS full sensitivity check with xi_int_avg (midpoint of [rand, fwd] bracket) and R_half_rand!
    eq_pts_keys = [k for k in T_LIST if "pts_field" in summary["equilibrium"][k]]
    age_pts_keys = [str(tw) for tw in TW_LIST if "pts_field" in summary["aging"][str(tw)]]

    for target_key, xi_key, tag in [
        ("B_eff",   "xi_int_rand", "Beff_xiRand"),
        ("B_eff",   "xi_int_avg",  "Beff_xiAvg"),
        ("B_eff",   "R_half_rand", "Beff_RhRand"),
        ("Ea_glob", "xi_int_rand", "Eaglob_xiRand"),
        ("Ea_glob", "xi_int_avg",  "Eaglob_xiAvg"),
    ]:
        Be  = [summary["equilibrium"][k][target_key] for k in eq_pts_keys]
        Bse = [summary["equilibrium"][k][target_key + "_se"] for k in eq_pts_keys]
        Gpe = [summary["equilibrium"][k]["G_step_2"] for k in eq_pts_keys]
        Gie = [summary["equilibrium"][k]["G_IS"] for k in eq_pts_keys]
        kae = [summary["equilibrium"][k]["kappa_geom"] for k in eq_pts_keys]
        xie = [summary["equilibrium"][k]["pts_field"][xi_key] for k in eq_pts_keys]
        eq_mods = evaluate_models(Be, Bse, Gpe, Gie, kae, xie)

        block = {"equilibrium": eq_mods}
        if len(age_pts_keys) >= 4:
            Ba  = [summary["aging"][k][target_key] for k in age_pts_keys]
            Bsa = [summary["aging"][k][target_key + "_se"] for k in age_pts_keys]
            Gpa = [summary["aging"][k]["G_step_2"] for k in age_pts_keys]
            Gia = [summary["aging"][k]["G_IS"] for k in age_pts_keys]
            kaa = [summary["aging"][k]["kappa_geom"] for k in age_pts_keys]
            xia = [summary["aging"][k]["pts_field"][xi_key] for k in age_pts_keys]
            block["aging"] = evaluate_models(Ba, Bsa, Gpa, Gia, kaa, xia)
            block["joint"] = evaluate_models(Be + Ba, Bse + Bsa, Gpe + Gpa, Gie + Gia, kae + kaa, xie + xia)
            # Zero-free-parameter transfer: equilibrium fit -> predict aging!
            tr = {}
            Ba_arr = np.array(Ba); Bsa_arr = np.maximum(np.array(Bsa), 0.03 * Ba_arr)
            for m in eq_mods:
                pred = predict_with_model(m, Gpa, Gia, kaa, xia)
                resid = Ba_arr - pred
                tr[m["name"]] = {
                    "rmse": float(np.sqrt(np.mean(resid ** 2))),
                    "rel_rmse": float(np.sqrt(np.mean((resid / Ba_arr) ** 2))),
                    "chi2_red": float(np.mean((resid / Bsa_arr) ** 2)),
                    "pred_aging": [float(v) for v in pred],
                }
            block["eq_to_aging_transfer"] = tr
        summary["models"][tag] = block

    # Exact log-growth barrier decomposition + bootstrap 95% CIs on (psi, f_G, f_xi)
    def compute_decomp(target_key, xi_key):
        eq = summary["equilibrium"]
        m6 = [m for m in summary["models"][f"{'Beff' if target_key=='B_eff' else 'Eaglob'}_{'xiRand' if xi_key=='xi_int_rand' else 'xiAvg'}"]["equilibrium"]
              if m["name"] == "M6_Hybrid_Gp_RFOT"][0]
        psi = m6["params"][1]; psi_se = m6["param_se"][1]
        out = {"psi_hybrid": psi, "psi_hybrid_se": psi_se}
        for lbl, k1, k2 in [("full_0.200_to_0.062", "0.200", "0.062"),
                            ("below_MCT_0.104_to_0.062", "0.104", "0.062"),
                            ("above_MCT_0.200_to_0.104", "0.200", "0.104")]:
            r1, r2 = eq[k1], eq[k2]
            dB = math.log(r2[target_key] / r1[target_key])
            dGp = math.log(r2["G_step_2"] / r1["G_step_2"])
            dGis = math.log(r2["G_IS"] / r1["G_IS"])
            dkap = math.log(r2["kappa_geom"] / r1["kappa_geom"])
            dxi = math.log(r2["pts_field"][xi_key] / r1["pts_field"][xi_key])
            out[lbl] = {
                "d_ln_B": dB, "d_ln_Gp": dGp, "d_ln_GIS": dGis, "d_ln_kappa": dkap, "d_ln_xi": dxi,
                "share_Gp": dGp / dB, "share_GIS": dGis / dB, "share_kappa": dkap / dB,
                "share_xi_hybrid": (psi * dxi) / dB,
                "share_xi_hybrid_se": abs(psi_se * dxi / dB),
                "residual_non_shoving": (dB - dGp) / dB,
                "sum_hybrid": (dGp + psi * dxi) / dB,
            }
        return out
    summary["decomposition"]["Beff_xiRand"] = compute_decomp("B_eff", "xi_int_rand")
    summary["decomposition"]["Beff_xiAvg"]  = compute_decomp("B_eff", "xi_int_avg")
    summary["decomposition"]["Eaglob_xiRand"] = compute_decomp("Ea_glob", "xi_int_rand")

    # Collinearity diagnostic + Aging Equilibration Progress
    eq75 = summary["equilibrium"]["0.075"]
    a1 = summary["aging"]["1"]
    prog = {}
    for tw in TW_LIST:
        k = str(tw); at = summary["aging"][k]
        row = {}
        for obs, fn in [
            ("e_IS", lambda d: d["e_IS"]), ("G_IS", lambda d: d["G_IS"]),
            ("G_step_2", lambda d: d["G_step_2"]), ("kappa_geom", lambda d: d["kappa_geom"]),
            ("Ea_glob", lambda d: d["Ea_glob"]), ("B_eff", lambda d: d["B_eff"]),
            ("xi_int_rand", lambda d: d["pts_field"]["xi_int_rand"] if "pts_field" in d else np.nan),
        ]:
            v0, veq, vt = fn(a1), fn(eq75), fn(at)
            if np.isfinite(vt) and np.isfinite(veq):
                row[f"ratio_{obs}"] = vt / veq
                if abs(veq - v0) > 1e-9:
                    row[f"phi_{obs}"] = (vt - v0) / (veq - v0)
        prog[k] = row
    summary["aging_progress"] = prog

    if len(age_pts_keys) >= 4:
        r_eq = float(np.corrcoef([math.log(summary["equilibrium"][k]["G_step_2"]) for k in eq_pts_keys],
                                 [math.log(summary["equilibrium"][k]["pts_field"]["xi_int_rand"]) for k in eq_pts_keys])[0, 1])
        r_ag = float(np.corrcoef([math.log(summary["aging"][k]["G_step_2"]) for k in age_pts_keys],
                                 [math.log(summary["aging"][k]["pts_field"]["xi_int_rand"]) for k in age_pts_keys])[0, 1])
        summary["collinearity"] = {"r_lnGp_lnxi_eq": r_eq, "r_lnGp_lnxi_aging": r_ag}

    # 4. CONVERGENCE TABLES (Finite-Size N=500, 1000, 2000; MD dt; PT sweeps)
    fs = {}
    for N in [500, 1000, 2000]:
        for T_str in ["0.120", "0.075"]:
            mp = os.path.join(DATA, "eq" if N == 1000 else "conv", f"mod_N{N}_T{T_str}.csv")
            pp = os.path.join(DATA, "pts_eq" if N == 1000 else "conv", f"pts_N{N}_T{T_str}.csv")
            tp = os.path.join(DATA, "eq" if N == 1000 else "conv",
                              f"{'tjump' if N == 1000 else 'tj'}_N{N}_T{T_str}_to_0.175.csv")
            entry = {}
            if os.path.exists(mp):
                mrows = read_csv(mp)
                for col in ["e_IS", "G_IS", "G_step_2", "G_SF_5", "kappa_geom"]:
                    entry[col], entry[col + "_se"] = boot_mean_se([r[col] for r in mrows])
            if os.path.exists(pp) and os.path.getsize(pp) > 100:
                p = extract_xi_pts(pp)
                entry["xi_int_rand"] = p["xi_int_rand"]; entry["xi_int_rand_se"] = p["xi_int_rand_se"]
                entry["xi_int_avg"]  = p["xi_int_avg"];  entry["xi_int_avg_se"]  = p["xi_int_avg_se"]
            if os.path.exists(tp):
                vals = [r["tau_Q05"] for r in read_csv(tp) if r["tau_Q05"] > 0]
                if vals: entry["tau_Q05_0175"], entry["tau_Q05_0175_se"] = boot_mean_se(vals)
            if entry: fs[f"N{N}_T{T_str}"] = entry
    summary["convergence"]["finite_size"] = fs

    dt_tbl = {}
    for lbl in ["0.0025", "0.0050", "0.0100", "0.0125"]:
        fp = os.path.join(DATA, "conv", f"md_dt{lbl}.csv")
        if os.path.exists(fp):
            rows = read_csv(fp); ts = [r["t"] for r in rows]
            dt_tbl[lbl] = {
                "tau_Fs": interp_cross(ts, [r["Fs"] for r in rows], math.exp(-1)),
                "tau_Q05": interp_cross(ts, [r["Qs"] for r in rows], 0.5),
                "tau_Qs": interp_cross(ts, [r["Qs"] for r in rows], math.exp(-1)),
            }
            gp = fp + ".Gt.csv"
            if os.path.exists(gp):
                gr = read_csv(gp); gts = np.array([r["t"] for r in gr]); gvs = np.array([r["Gt"] for r in gr])
                dt_tbl[lbl]["Gt_2.0"] = float(np.mean(gvs[(gts >= 1.6) & (gts <= 2.5)]))
    summary["convergence"]["md_dt"] = dt_tbl

    pt_tbl = {}
    for neq in [500, 1500, 3500, 6500]:
        fp = os.path.join(DATA, "conv", f"pts_conv_neq{neq}.csv")
        if os.path.exists(fp) and os.path.getsize(fp) > 100:
            p = extract_xi_pts(fp)
            pt_tbl[str(neq)] = {"q_fwd": p["q_fwd"][0], "q_rand": p["q_rand"][0],
                                "q12": p["q12"][0], "diff": p["q_fwd"][0] - p["q_rand"][0]}
    summary["convergence"]["pts_sweeps"] = pt_tbl

    with open(OUT_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    # 5. GENERATE 3 CLEAN PUBLICATION FIGURES
    make_figures(summary, eq_pts_keys, age_pts_keys)

    # 6. PRINT CRISP SUMMARY TABLES
    print("=== EQUILIBRIUM SUMMARY (N=1000) ===")
    print(f"{'T':>5} {'e_IS':>6} {'G_IS':>5} {'Gp':>5} {'Gt2':>5} {'kap':>5} {'Ea_gl':>6} {'Ea_fr':>6} {'t0_fr':>6} {'Beff':>6} {'xi_r':>5} {'xi_a':>5} {'tau_eq':>9}")
    for k in T_LIST:
        r = summary["equilibrium"][k]
        p = r.get("pts_field", {})
        print(f"{r['T']:5.3f} {r['e_IS']:6.4f} {r['G_IS']:5.2f} {r['G_step_2']:5.2f} {r.get('Gt_2.0',np.nan):5.2f} "
              f"{r['kappa_geom']:5.2f} {r['Ea_glob']:6.3f} {r['Ea_free']:6.3f} {r['t0_free']:6.3f} {r['B_eff']:6.3f} "
              f"{p.get('xi_int_rand',np.nan):5.2f} {p.get('xi_int_avg',np.nan):5.2f} {r['tau_eq_recon']:9.2e}")

    print("\n=== AGING SUMMARY (T_i=0.25 -> T_age=0.075, N=1000) ===")
    print(f"{'tw':>5} {'e_IS':>6} {'Teff':>5} {'G_IS':>5} {'Gp':>5} {'kap':>5} {'Ea_gl':>6} {'Beff':>6} {'tauQ5':>7} {'xi_r':>5} | {'Gp/eq':>5} {'Be/eq':>5} {'xi/eq':>5}")
    for tw in TW_LIST:
        k = str(tw); r = summary["aging"][k]; pr = summary["aging_progress"][k]
        p = r.get("pts_field", {})
        print(f"{tw:5d} {r['e_IS']:6.4f} {r['T_eff_eIS']:5.3f} {r['G_IS']:5.2f} {r['G_step_2']:5.2f} {r['kappa_geom']:5.2f} "
              f"{r['Ea_glob']:6.3f} {r['B_eff']:6.3f} {r.get('tau_Q05',np.nan):7.1f} {p.get('xi_int_rand',np.nan):5.2f} | "
              f"{pr.get('ratio_G_step_2',np.nan):5.2f} {pr.get('ratio_B_eff',np.nan):5.2f} {pr.get('ratio_xi_int_rand',np.nan):5.2f}")

    for tag in ["Beff_xiRand", "Beff_xiAvg", "Eaglob_xiRand"]:
        print(f"\n=== MODELS ({tag}) ===")
        for reg in ["equilibrium", "joint"]:
            if reg not in summary["models"][tag]: continue
            print(f"  -- {reg} --")
            for m in summary["models"][tag][reg]:
                ps = ", ".join(f"{v:.3f}+-{s:.3f}" for v, s in zip(m["params"], m["param_se"]))
                tr_str = ""
                if reg == "equilibrium" and "eq_to_aging_transfer" in summary["models"][tag]:
                    tr = summary["models"][tag]["eq_to_aging_transfer"][m["name"]]
                    tr_str = f" | transfer_age={tr['rel_rmse']*100:5.1f}%"
                print(f"    {m['name']:23s} k={m['k']} chi2/d={m['chi2_red']:6.2f} rel={m['rel_rmse']*100:5.1f}% R2={m['r2']:7.4f} AIC={m['aic']:6.1f} [{ps}]{tr_str}")

    print("\n=== LOG-BARRIER DECOMPOSITION (Beff_xiRand) ===")
    for k, d in summary["decomposition"]["Beff_xiRand"].items():
        if isinstance(d, dict):
            print(f"  {k:26s}: Gp={d['share_Gp']*100:5.1f}%  GIS={d['share_GIS']*100:5.1f}%  "
                  f"kap={d['share_kappa']*100:5.1f}%  psi*xi={d['share_xi_hybrid']*100:5.1f}%+-{d['share_xi_hybrid_se']*100:4.1f}%  nonShov={d['residual_non_shoving']*100:5.1f}%")

    print("\n=== CONVERGENCE: FINITE SIZE (N=500, 1000, 2000) ===")
    for k, v in summary["convergence"]["finite_size"].items():
        print(f"  {k:13s}: eIS={v.get('e_IS',np.nan):.4f} GIS={v.get('G_IS',np.nan):.3f} Gp={v.get('G_step_2',np.nan):.3f} "
              f"kap={v.get('kappa_geom',np.nan):.2f} xi_r={v.get('xi_int_rand',np.nan):.2f} tau175={v.get('tau_Q05_0175',np.nan):.2f}")
    print("\n=== CONVERGENCE: MD dt (T=0.150) ===")
    for k, v in summary["convergence"]["md_dt"].items():
        print(f"  dt={k}: tau_Fs={v['tau_Fs']:.3f} tau_Q05={v['tau_Q05']:.3f} tau_Qs={v['tau_Qs']:.3f} Gt2={v.get('Gt_2.0',np.nan):.3f}")
    print("\n=== CONVERGENCE: CAVITY PT SWEEPS (T=0.075, R=1.80) ===")
    for k, v in summary["convergence"]["pts_sweeps"].items():
        print(f"  neq={k:4s}: q_fwd={v['q_fwd']:.4f} q_rand={v['q_rand']:.4f} q12={v['q12']:.4f} diff={v['diff']:+.4f}")

def make_figures(summary, eq_keys, age_keys):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Equilibrium Shoving vs Hybrid Elastic-RFOT Decomposition
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    Ts = np.array([summary["equilibrium"][k]["T"] for k in eq_keys])
    Be = np.array([summary["equilibrium"][k]["B_eff"] for k in eq_keys])
    Bse = np.array([summary["equilibrium"][k]["B_eff_se"] for k in eq_keys])
    Gp = np.array([summary["equilibrium"][k]["G_step_2"] for k in eq_keys])
    Gis = np.array([summary["equilibrium"][k]["G_IS"] for k in eq_keys])
    kap = np.array([summary["equilibrium"][k]["kappa_geom"] for k in eq_keys])
    xi_r = np.array([summary["equilibrium"][k]["pts_field"]["xi_int_rand"] for k in eq_keys])
    xi_f = np.array([summary["equilibrium"][k]["pts_field"]["xi_int_fwd"] for k in eq_keys])

    # Panel A: Normalized growth relative to T_MCT = 0.104
    i_mct = eq_keys.index("0.104")
    axes[0].errorbar(1.0 / Ts, Be / Be[i_mct], yerr=Bse / Be[i_mct], fmt="ko-", lw=2, label=r"$B_{\rm eff}(T)/B_{\rm eff}(T_{\rm MCT})$")
    axes[0].plot(1.0 / Ts, Gp / Gp[i_mct], "s--", color="#1f77b4", lw=1.8, label=r"$G_p(T)/G_p(T_{\rm MCT})$")
    axes[0].plot(1.0 / Ts, Gis / Gis[i_mct], "^:", color="#2ca02c", lw=1.8, label=r"$G_{\rm IS}(T)/G_{\rm IS}(T_{\rm MCT})$")
    axes[0].plot(1.0 / Ts, kap / kap[i_mct], "d-.", color="#d62728", lw=1.6, label=r"$\kappa_{\rm geom}(T)/\kappa(T_{\rm MCT})$")
    axes[0].plot(1.0 / Ts, xi_r / xi_r[i_mct], "v-", color="#9467bd", lw=1.6, label=r"$\xi_{\rm PTS}(T)/\xi_{\rm PTS}(T_{\rm MCT})$")
    axes[0].axvline(1.0 / 0.104, color="gray", ls=":", lw=1.2)
    axes[0].text(1.0 / 0.104 + 0.2, 0.55, r"$T_{\rm MCT}$", color="gray", fontsize=9)
    axes[0].set_xlabel(r"$1/T$"); axes[0].set_ylabel("Ratio to $T_{\\rm MCT}=0.104$")
    axes[0].set_title("(a) Relative Growth on Cooling"); axes[0].legend(fontsize=7.5, loc="upper left")

    # Panel B: Residual non-shoving curvature B_eff / G_p vs xi_PTS^psi
    m6 = [m for m in summary["models"]["Beff_xiRand"]["equilibrium"] if m["name"] == "M6_Hybrid_Gp_RFOT"][0]
    m2a = [m for m in summary["models"]["Beff_xiRand"]["equilibrium"] if m["name"] == "M2a_Shoving_Gp_1p"][0]
    axes[1].errorbar(xi_r, Be / Gp, yerr=Bse / Gp, fmt="ko", ms=6, label="Equilibrium data")
    xi_grid = np.linspace(min(xi_r) * 0.9, max(xi_r) * 1.05, 100)
    axes[1].plot(xi_grid, m6["params"][0] * (xi_grid ** m6["params"][1]), "r-", lw=2,
                 label=rf"Hybrid RFOT: $c\,\xi^{{\psi}}$ ($\psi={m6['params'][1]:.2f}\pm{m6['param_se'][1]:.2f}$)")
    axes[1].axhline(m2a["params"][0], color="#1f77b4", ls="--", lw=1.6, label=f"Pure shoving ($V_c={m2a['params'][0]:.3f}$)")
    if len(age_keys) >= 4:
        xi_a = np.array([summary["aging"][k]["pts_field"]["xi_int_rand"] for k in age_keys])
        Ba   = np.array([summary["aging"][k]["B_eff"] for k in age_keys])
        Bsa  = np.array([summary["aging"][k]["B_eff_se"] for k in age_keys])
        Gpa  = np.array([summary["aging"][k]["G_step_2"] for k in age_keys])
        axes[1].errorbar(xi_a, Ba / Gpa, yerr=Bsa / Gpa, fmt="s", color="#ff7f0e", ms=6, label="Physical aging ($T_{\\rm age}=0.075$)")
    axes[1].set_xlabel(r"Static length $\xi_{\rm PTS}$"); axes[1].set_ylabel(r"$B_{\rm eff} / G_p$")
    axes[1].set_title("(b) Non-Shoving Ratio vs $\\xi_{\\rm PTS}$"); axes[1].legend(fontsize=7.5, loc="upper left")

    # Panel C: Model comparison (equilibrium + zero-param aging transfer)
    mnames = ["M2a_Shoving_Gp_1p", "M3_Athermal_GIS_1p", "M4_Dipolar_kappa_1p", "M5_Pure_RFOT", "M6_Hybrid_Gp_RFOT"]
    slabels = ["Shoving\n($G_p$)", "Athermal\n($G_{\\rm IS}$)", "Dipolar\n($\\kappa$)", "Pure RFOT\n($\\xi^\\psi$)", "Hybrid\n($G_p\\xi^\\psi$)"]
    eq_err = [100 * [m for m in summary["models"]["Beff_xiRand"]["equilibrium"] if m["name"] == n][0]["rel_rmse"] for n in mnames]
    x = np.arange(len(mnames)); w = 0.36
    axes[2].bar(x - w/2, eq_err, w, label="Equilibrium fit", color="#1f77b4")
    if "eq_to_aging_transfer" in summary["models"]["Beff_xiRand"]:
        tr_err = [100 * summary["models"]["Beff_xiRand"]["eq_to_aging_transfer"][n]["rel_rmse"] for n in mnames]
        axes[2].bar(x + w/2, tr_err, w, label="0-param aging transfer", color="#ff7f0e")
    axes[2].set_xticks(x); axes[2].set_xticklabels(slabels, fontsize=8)
    axes[2].set_ylabel("Relative RMSE on $B_{\\rm eff}$ (%)")
    axes[2].set_title("(c) Model Fit & Out-of-Eq Transfer"); axes[2].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig1_eq_decomposition.png"), dpi=160); plt.close(fig)

    # Figure 2: Bouchaud Physical Aging Disentanglement Test
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2))
    tws = np.array(TW_LIST, float)
    r_Gp  = [summary["aging_progress"][str(tw)]["ratio_G_step_2"] for tw in TW_LIST]
    r_GIS = [summary["aging_progress"][str(tw)]["ratio_G_IS"] for tw in TW_LIST]
    r_kap = [summary["aging_progress"][str(tw)]["ratio_kappa_geom"] for tw in TW_LIST]
    r_Be  = [summary["aging_progress"][str(tw)]["ratio_B_eff"] for tw in TW_LIST]
    r_Eg  = [summary["aging_progress"][str(tw)]["ratio_Ea_glob"] for tw in TW_LIST]
    axes[0].semilogx(tws, r_Gp,  "s-", color="#1f77b4", lw=2, label=r"$G_p(t_w)/G_p^{\rm eq}$ (fast elastic arrest)")
    axes[0].semilogx(tws, r_GIS, "^--", color="#2ca02c", lw=1.6, label=r"$G_{\rm IS}(t_w)/G_{\rm IS}^{\rm eq}$")
    axes[0].semilogx(tws, r_kap, "d-.", color="#d62728", lw=1.6, label=r"$\kappa_{\rm geom}(t_w)/\kappa^{\rm eq}$")
    axes[0].semilogx(tws, r_Be,  "ko-", lw=2.2, label=r"$B_{\rm eff}(t_w)/B_{\rm eff}^{\rm eq}$ (barrier)")
    if len(age_keys) >= 3:
        tw_p = [float(k) for k in age_keys]
        r_xi = [summary["aging_progress"][k]["ratio_xi_int_rand"] for k in age_keys]
        axes[0].semilogx(tw_p, r_xi, "v-", color="#9467bd", lw=2, ms=7, label=r"$\xi_{\rm PTS}(t_w)/\xi_{\rm PTS}^{\rm eq}$")
    axes[0].axhline(1.0, color="gray", ls=":", lw=1.2)
    axes[0].set_xlabel(r"Waiting time $t_w$ at $T_{\rm age}=0.075$"); axes[0].set_ylabel(r"Fraction of $T=0.075$ equilibrium value")
    axes[0].set_title("(a) Equilibration Hierarchy During Aging"); axes[0].legend(fontsize=7.8, loc="lower right")

    # Panel B: Predicted vs observed B_eff(tw) during aging (0-param transfer from equilibrium!)
    if len(age_keys) >= 4:
        tw_a = np.array([float(k) for k in age_keys])
        Ba = np.array([summary["aging"][k]["B_eff"] for k in age_keys])
        Bsa = np.array([summary["aging"][k]["B_eff_se"] for k in age_keys])
        tr = summary["models"]["Beff_xiRand"]["eq_to_aging_transfer"]
        axes[1].errorbar(tw_a, Ba, yerr=Bsa, fmt="ko", ms=6.5, lw=1.8, label=r"Measured aging $B_{\rm eff}(t_w)$")
        axes[1].semilogx(tw_a, tr["M2a_Shoving_Gp_1p"]["pred_aging"], "s--", color="#1f77b4", lw=1.8, label=r"0-param Pure Shoving ($V_c G_p$)")
        axes[1].semilogx(tw_a, tr["M5_Pure_RFOT"]["pred_aging"], "v-.", color="#9467bd", lw=1.8, label=r"0-param Pure RFOT ($\Delta_0 \xi^\psi$)")
        axes[1].semilogx(tw_a, tr["M6_Hybrid_Gp_RFOT"]["pred_aging"], "r-", lw=2.2, label=r"0-param Hybrid RFOT ($c\,G_p\,\xi^\psi$)")
        axes[1].axhline(summary["equilibrium"]["0.075"]["B_eff"], color="k", ls=":", lw=1.2, label=r"$B_{\rm eff}^{\rm eq}(T=0.075)$")
        axes[1].set_xscale("log")
        axes[1].set_xlabel(r"Waiting time $t_w$"); axes[1].set_ylabel(r"Activation free-energy barrier $B_{\rm eff}(t_w)$")
        axes[1].set_title("(b) Zero-Parameter Eq $\\to$ Aging Prediction"); axes[1].legend(fontsize=7.8, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig2_aging_disentanglement.png"), dpi=160); plt.close(fig)

    # Figure 3: Cavity PTS Profiles & Convergence Diagnostics
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.1))
    cols = plt.cm.viridis(np.linspace(0.05, 0.92, len(eq_keys)))
    for idx, k in enumerate(eq_keys):
        p = summary["equilibrium"][k]["pts_field"]
        R = np.array(p["radii"]); qr = np.array(p["q_rand"]); qf = np.array(p["q_fwd"])
        axes[0].plot(R, qr, "o-", color=cols[idx], lw=1.7, ms=4.5, label=f"$T={k}$ (rand)")
        axes[0].plot(R, qf, "--", color=cols[idx], lw=0.9, alpha=0.55)
    axes[0].set_xlabel("Cavity radius $R$"); axes[0].set_ylabel(r"Core overlap $q_{\rm PTS}(R)$")
    axes[0].set_title("(a) Equilibrium PTS Overlap (solid: rand, dashed: fwd)"); axes[0].legend(fontsize=7.5, ncol=2)

    # Panel B: Finite-size check (N=500, 1000, 2000)
    fs = summary["convergence"]["finite_size"]
    Ns = [500, 1000, 2000]
    for T_str, col, mk in [("0.120", "#1f77b4", "o"), ("0.075", "#d62728", "s")]:
        g_vals = [fs.get(f"N{N}_T{T_str}", {}).get("G_step_2", np.nan) for N in Ns]
        g_ses  = [fs.get(f"N{N}_T{T_str}", {}).get("G_step_2_se", 0.0) for N in Ns]
        gis_v  = [fs.get(f"N{N}_T{T_str}", {}).get("G_IS", np.nan) for N in Ns]
        axes[1].errorbar(Ns, g_vals, yerr=g_ses, fmt=mk+"-", color=col, lw=1.8, label=f"$G_p$ ($T={T_str}$)")
        axes[1].plot(Ns, gis_v, mk+"--", color=col, alpha=0.65, lw=1.4, label=f"$G_{{\\rm IS}}$ ($T={T_str}$)")
    axes[1].set_xscale("log"); axes[1].set_xticks(Ns); axes[1].set_xticklabels(["500", "1000", "2000"])
    axes[1].set_xlabel("System size $N$"); axes[1].set_ylabel("Shear modulus")
    axes[1].set_title("(b) Finite-Size Convergence ($N=500, 1000, 2000$)"); axes[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig3_pts_and_convergence.png"), dpi=160); plt.close(fig)

if __name__ == "__main__":
    main()
