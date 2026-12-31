#!/usr/bin/env python3
"""
Self-contained deterministic analysis, equilibration-convergence audit,
T-jump linearity test, 2D sensitivity matrix, competing model comparison,
bootstrap CI, and figure-generation script for PC-002605 (revised).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 -B reproduce_pc002605.py
"""
import csv, glob, json, math, os, warnings
import numpy as np
from scipy.optimize import curve_fit, OptimizeWarning
warnings.filterwarnings("ignore", category=OptimizeWarning)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "results_summary.json")

# Seven demonstrably equilibrated states (T=0.062 withdrawn; see equil_traces)
T_LIST = ["0.200", "0.150", "0.120", "0.104", "0.090", "0.075", "0.068"]
SUB_MCT_LIST = ["0.104", "0.090", "0.075", "0.068"]
TW_LIST = [1, 3, 10, 30, 100, 300, 1000, 3000, 5000]

# Explicit equilibrium T-jump reheating grid matching Table 3 (25 CSV files total)
EQ_TJUMP_GRID = {
    "0.200": ["0.135", "0.170", "0.220"],
    "0.150": ["0.135", "0.175", "0.220"],
    "0.120": ["0.145", "0.175", "0.215"],
    "0.104": ["0.135", "0.155", "0.185", "0.225"],
    "0.090": ["0.155", "0.175", "0.205", "0.245"],
    "0.075": ["0.170", "0.190", "0.215", "0.250"],
    "0.068": ["0.180", "0.200", "0.225", "0.260"],
}


def read_csv(path):
    with open(path) as f:
        out = []
        for row in csv.DictReader(f):
            parsed = {}
            for k, v in row.items():
                try:
                    parsed[k] = float(v)
                except ValueError:
                    parsed[k] = v
            out.append(parsed)
        return out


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


def analyze_equil_traces(data_dir):
    """Parse Swap MC convergence traces and compute tau_Fs_swap, tau_Qs_swap, and e_IS plateaus."""
    trace_dir = os.path.join(data_dir, "equil_traces")
    out = {}
    if not os.path.isdir(trace_dir):
        return out
    spec = {
        "0.120": ["trace_N1000_T0.120.csv"],
        "0.104": ["trace_N1000_T0.104.csv"],
        "0.090": ["trace_N1000_T0.090.csv"],
        "0.075": ["trace_N1000_T0.075_c1.csv", "trace_N1000_T0.075_c23.csv"],
        "0.068": ["trace_N1000_T0.068_c1.csv", "trace_N1000_T0.068_c2.csv"],
        "0.062_diag": ["trace_N1000_T0.062_diag.csv"],
        "0.090_cold": ["trace_N1000_T0.090_cold.csv"],
        "0.075_cold": ["trace_N1000_T0.075_cold.csv"],
    }
    for key, fnames in spec.items():
        chains = []
        for fn in fnames:
            fp = os.path.join(trace_dir, fn)
            if not os.path.exists(fp):
                continue
            rows = read_csv(fp)
            cids = sorted(set(int(r["chain"]) for r in rows))
            for cid in cids:
                sub = [r for r in rows if int(r["chain"]) == cid]
                burn = [r for r in sub if r["phase"] == "burn"]
                prod = [r for r in sub if r["phase"] == "prod"]
                burn_max = int(max(r["sweep"] for r in burn)) if burn else 0
                prod_max = int(max(r["sweep"] for r in prod)) if prod else 0
                tau_fs = interp_cross([r["sweep"] for r in prod], [r["Fs_swap"] for r in prod], math.exp(-1))
                tau_qs = interp_cross([r["sweep"] for r in prod], [r["Qs_swap"] for r in prod], math.exp(-1))
                fs_burn_end = float(burn[-1]["Fs_swap"]) if burn else np.nan
                fs_prod_end = float(prod[-1]["Fs_swap"]) if prod else np.nan
                eis_burn = {int(r["sweep"]): float(r["e_IS"]) for r in burn if r["e_IS"] > 0}
                eis_prod = [float(r["e_IS"]) for r in prod if r["e_IS"] > 0]
                chains.append({
                    "burn_in": burn_max, "prod_sweeps": prod_max, "total_sweeps": burn_max + prod_max,
                    "tau_Fs_swap": tau_fs, "tau_Qs_swap": tau_qs,
                    "fs_burn_end": fs_burn_end, "fs_prod_end": fs_prod_end,
                    "eis_burn": eis_burn, "eis_prod": eis_prod,
                })
        if not chains:
            continue
        tfs = [c["tau_Fs_swap"] for c in chains if np.isfinite(c["tau_Fs_swap"])]
        tqs = [c["tau_Qs_swap"] for c in chains if np.isfinite(c["tau_Qs_swap"])]
        all_eis_prod = [v for c in chains for v in c["eis_prod"]]
        burn_vals = [c["burn_in"] for c in chains]
        tot_vals = [c["total_sweeps"] for c in chains]
        # Representative burn-in e_IS milestones across chains
        milestones = {}
        for sw_m in [0, 1000, 3162, 10000, 31623, 40000, 70000, 100000, 200000, 250000]:
            vs = [c["eis_burn"][sw_m] for c in chains if sw_m in c["eis_burn"]]
            if vs:
                milestones[str(sw_m)] = float(np.mean(vs))
        tau_fs_mean = float(np.mean(tfs)) if tfs else np.nan
        tau_fs_se = float(np.std(tfs, ddof=1) / math.sqrt(len(tfs))) if len(tfs) > 1 else 0.0
        tau_qs_mean = float(np.mean(tqs)) if tqs else np.nan
        tau_qs_se = float(np.std(tqs, ddof=1) / math.sqrt(len(tqs))) if len(tqs) > 1 else 0.0
        eis_p_mean = float(np.mean(all_eis_prod)) if all_eis_prod else np.nan
        eis_p_se = float(np.std(all_eis_prod, ddof=1) / math.sqrt(len(all_eis_prod))) if len(all_eis_prod) > 1 else 0.0
        out[key] = {
            "n_chains": len(chains),
            "burn_in_min": int(min(burn_vals)),
            "burn_in_max": int(max(burn_vals)),
            "total_sweeps_min": int(min(tot_vals)),
            "total_sweeps_max": int(max(tot_vals)),
            "tau_Fs_swap": tau_fs_mean, "tau_Fs_swap_se": tau_fs_se,
            "tau_Qs_swap": tau_qs_mean, "tau_Qs_swap_se": tau_qs_se,
            "burn_over_tau_Fs": float(min(burn_vals) / tau_fs_mean) if np.isfinite(tau_fs_mean) and tau_fs_mean > 0 else np.nan,
            "fs_burn_end_mean": float(np.mean([c["fs_burn_end"] for c in chains])),
            "fs_prod_end_mean": float(np.mean([c["fs_prod_end"] for c in chains])),
            "eis_milestones": milestones,
            "eis_prod_mean": eis_p_mean, "eis_prod_se": eis_p_se,
            "eis_prod_end": float(np.mean([c["eis_prod"][-1] for c in chains if c["eis_prod"]])),
        }
    return out


def extract_xi_pts(csv_path, key_fwd="q01_fwd", key_rand="q01_rand",
                   key_rb="q_rand_bulk", key_sb="q_self_bulk"):
    rows = read_csv(csv_path)
    radii = sorted(set(r["R"] for r in rows))
    q_rb = rows[0][key_rb]
    q_sb = rows[0][key_sb]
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

    q_norm_shared = max(q_sb, float(qf_m[0]), float(qr_m[0]), q_rb + 0.1)

    def calc_metrics(q_curve, fit_exp=False):
        qtilde = np.clip((q_curve - q_rb) / max(q_norm_shared - q_rb, 1e-6), 0.0, 1.0)
        Rs_ext = np.concatenate([[0.0], R_arr])
        qt_ext = np.concatenate([[1.0], qtilde])
        xi_int = float(np.trapezoid(qt_ext, Rs_ext))
        if len(R_arr) >= 2 and qtilde[-1] > 0.02:
            if qtilde[-2] > qtilde[-1] + 0.01:
                decay_len = (R_arr[-1] - R_arr[-2]) / max(math.log(qtilde[-2] / qtilde[-1]), 0.15)
            else:
                decay_len = 1.0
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

    rng = np.random.default_rng(777)
    b_a, b_r, b_rh_r, b_f = [], [], [], []
    for _ in range(500):
        qa_b, qr_b, qf_b = [], [], []
        for R in radii:
            qf, qr, _ = per_R[R]
            idx = rng.integers(0, len(qf), size=len(qf))
            qa_b.append(0.5 * np.mean(qf[idx] + qr[idx]))
            qr_b.append(np.mean(qr[idx]))
            qf_b.append(np.mean(qf[idx]))
        ia, _, _ = calc_metrics(np.array(qa_b), fit_exp=False)
        ir, rr, _ = calc_metrics(np.array(qr_b), fit_exp=False)
        iff, _, _ = calc_metrics(np.array(qf_b), fit_exp=False)
        b_a.append(ia); b_r.append(ir); b_rh_r.append(rr); b_f.append(iff)

    se_a_stat = float(np.nanstd(b_a, ddof=1))
    se_a_sys = 0.5 * abs(xi_int_f - xi_int_r)
    se_r_stat = float(np.nanstd(b_r, ddof=1))
    se_f_stat = float(np.nanstd(b_f, ddof=1))
    b_rh_fin = [v for v in b_rh_r if np.isfinite(v)]
    se_rh_r = float(np.std(b_rh_fin, ddof=1)) if len(b_rh_fin) > 1 else 0.05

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
        "xi_int_fwd": xi_int_f, "xi_int_fwd_se": se_f_stat,
        "xi_int_rand": xi_int_r, "xi_int_rand_se": se_r_stat,
        "xi_int_12": xi_int_12,
        "R_half_avg": Rh_a, "R_half_fwd": Rh_f, "R_half_rand": Rh_r, "R_half_rand_se": se_rh_r,
        "R_half_12": Rh_12,
        "xi_fit2_avg": xif_a, "xi_fit2_rand": xif_r, "xi_fit2_rand_se": se_r_stat, "xi_fit2_12": xif_12,
    }


def fit_tjump_ensemble(tj_dict, tau_key="tau_Q05", eq_md_tau=None):
    states = list(tj_dict.keys())
    X_rows, y_vals, w_vals = [], [], []
    per_state = {}
    for s_idx, st in enumerate(states):
        pts = []
        relax_audit = []
        for T1, csv_path in sorted(tj_dict[st], key=lambda p: p[0]):
            rows = read_csv(csv_path)
            vals = np.array([r[tau_key] for r in rows if r[tau_key] > 0])
            relax_audit.append({"T1": T1, "n_ok": int(len(vals)), "n_tot": int(len(rows))})
            min_ok = max(1, (len(rows) + 1) // 2)
            if len(vals) >= min_ok:
                lmu, lse = boot_mean_se(np.log(vals))
                lse_eff = max(lse, 0.05 if len(vals) > 1 else 0.12)
                pts.append((T1, lmu, lse_eff, "tjump"))
                row_x = np.zeros(1 + len(states))
                row_x[0] = 1.0
                row_x[1 + s_idx] = 1.0 / T1
                X_rows.append(row_x); y_vals.append(lmu); w_vals.append(1.0 / lse_eff ** 2)
        if eq_md_tau is not None and st in eq_md_tau and np.isfinite(eq_md_tau[st]):
            T0 = float(st)
            lmu = math.log(eq_md_tau[st])
            pts.append((T0, lmu, 0.06, "eq_md"))
            row_x = np.zeros(1 + len(states))
            row_x[0] = 1.0; row_x[1 + s_idx] = 1.0 / T0
            X_rows.append(row_x); y_vals.append(lmu); w_vals.append(1.0 / 0.06 ** 2)

        pts_sorted = sorted(pts, key=lambda p: p[0])
        if len(pts_sorted) >= 2:
            invT = np.array([1.0 / p[0] for p in pts_sorted])
            ly = np.array([p[1] for p in pts_sorted])
            lse_arr = np.array([p[2] for p in pts_sorted])
            lw = 1.0 / (lse_arr ** 2)
            A = np.vstack([np.ones_like(invT), invT]).T
            cov = np.linalg.inv(A.T @ np.diag(lw) @ A)
            beta = cov @ (A.T @ np.diag(lw) @ ly)
            res_s = ly - A @ beta
            chi2_lin = float(np.sum((res_s ** 2) * lw))
            dof_lin = len(pts_sorted) - 2
            chi2_red_lin = chi2_lin / max(1, dof_lin) if dof_lin > 0 else 0.0
            scale = math.sqrt(max(1.0, chi2_red_lin))
            cov_scaled = cov * (scale ** 2)

            # Pairwise local Arrhenius slopes (ordered low T1 -> high T1)
            pairwise_Ea = [float((ly[i] - ly[i + 1]) / (invT[i] - invT[i + 1]))
                           for i in range(len(pts_sorted) - 1)]

            # Quadratic linearity check: ln tau = a + b*(x - xm) + c*(x - xm)^2
            quad_info = {"c_quad": np.nan, "c_quad_se": np.nan, "chi2_quad": np.nan, "delta_chi2": np.nan}
            if len(pts_sorted) >= 3:
                xm = float(np.mean(invT))
                dx = invT - xm
                Aq = np.vstack([np.ones_like(dx), dx, dx ** 2]).T
                cov_q = np.linalg.inv(Aq.T @ np.diag(lw) @ Aq)
                bq = cov_q @ (Aq.T @ np.diag(lw) @ ly)
                rq = ly - Aq @ bq
                chi2_q = float(np.sum((rq ** 2) * lw))
                quad_info = {
                    "c_quad": float(bq[2]),
                    "c_quad_se": float(math.sqrt(cov_q[2, 2])),
                    "chi2_quad": chi2_q,
                    "delta_chi2": max(0.0, chi2_lin - chi2_q),
                }

            per_state[st] = {
                "ln_t0_free": float(beta[0]), "ln_t0_free_se": float(math.sqrt(cov_scaled[0, 0])),
                "t0_free": float(math.exp(beta[0])),
                "Ea_free": float(beta[1]), "Ea_free_se": float(math.sqrt(cov_scaled[1, 1])),
                "cov_free": cov_scaled.tolist(),
                "chi2_lin": chi2_lin, "dof_lin": dof_lin, "chi2_red_lin": chi2_red_lin,
                "pairwise_Ea": pairwise_Ea, "quad_test": quad_info,
                "n_pts": len(pts_sorted), "relax_audit": relax_audit,
                "pts": [(p[0], float(math.exp(p[1])), p[2], p[3]) for p in pts_sorted],
            }
        else:
            per_state[st] = {"ln_t0_free": np.nan, "ln_t0_free_se": np.nan, "t0_free": np.nan,
                             "Ea_free": np.nan, "Ea_free_se": np.nan, "cov_free": [[np.nan]*2]*2,
                             "chi2_lin": np.nan, "dof_lin": 0, "chi2_red_lin": np.nan,
                             "pairwise_Ea": [], "quad_test": {}, "n_pts": len(pts_sorted),
                             "relax_audit": relax_audit, "pts": []}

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
        fit_one("M5_Pure_RFOT",        lambda i, d0, psi: d0 * (xi ** psi), [0.3, 1.5], ([0.0, -2.0], [100.0, 6.0])),
        fit_one("M6_Hybrid_Gp_RFOT",   lambda i, c, psi: c * Gp * (xi ** psi), [0.2, 0.7], ([0.0, -2.0], [100.0, 5.0])),
        fit_one("M6b_Hybrid_GIS_RFOT", lambda i, c, psi: c * Gis * (xi ** psi), [0.15, 1.2], ([0.0, -2.0], [100.0, 5.0])),
        fit_one("M7_General_Gp_xi",    lambda i, c, g, p: c * (Gp ** g) * (xi ** p), [0.2, 0.8, 0.8], ([0.0, -0.5, -2.0], [100.0, 3.0, 5.0])),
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


def fit_pair_m6_m2a(B, B_se, G, xi):
    B = np.asarray(B, float); se = np.maximum(np.asarray(B_se, float), 0.03 * B)
    G = np.asarray(G, float); xi = np.asarray(xi, float)
    n = len(B)
    p2, _ = curve_fit(lambda i, vc: vc * G, np.arange(n), B, p0=[np.mean(B / G)], sigma=se, absolute_sigma=True)
    r2_m2 = B - p2[0] * G
    aic_m2 = float(np.sum((r2_m2 / se) ** 2)) + 2.0
    p6, cov6 = curve_fit(lambda i, c, psi: c * G * (xi ** psi), np.arange(n), B,
                         p0=[max(0.05, np.mean(B / G)), 0.5], sigma=se, absolute_sigma=True,
                         bounds=([0.0, -3.0], [100.0, 6.0]), maxfev=15000)
    pred6 = p6[0] * G * (xi ** p6[1])
    res6 = B - pred6
    chi2_6 = float(np.sum((res6 / se) ** 2))
    r2_6 = 1.0 - float(np.sum(res6 ** 2)) / max(float(np.sum((B - np.mean(B)) ** 2)), 1e-12)
    rel6 = float(np.sqrt(np.mean((res6 / B) ** 2)))
    return {
        "c": float(p6[0]), "psi": float(p6[1]), "psi_se": float(math.sqrt(max(0.0, cov6[1, 1]))),
        "r2": r2_6, "rel_rmse": rel6, "aic_m6": chi2_6 + 4.0, "aic_m2a": aic_m2,
        "delta_aic": (chi2_6 + 4.0) - aic_m2,
    }


def main():
    summary = {
        "equilibration": analyze_equil_traces(DATA),
        "equilibrium": {}, "aging": {}, "models": {}, "convergence": {},
        "decomposition": {}, "sensitivity_matrix": {}, "direct_md_benchmark": {},
    }

    # 1. EQUILIBRIUM OBSERVABLES (N=1000, 7 equilibrated temperatures)
    eq_md_Q05, eq_md_Q1e, eq_md_F1e = {}, {}, {}
    for T_str in T_LIST:
        rec = {"T": float(T_str)}
        mrows = read_csv(os.path.join(DATA, "eq", f"mod_N1000_T{T_str}.csv"))
        rec["M_cfg"] = len(mrows)
        for col in ["e_pot", "e_IS", "G_born_IS", "G_na_IS", "G_IS",
                    "kappa_mean", "kappa_geom", "kappa_med", "G_born_T",
                    "G_SF_1", "G_SF_2", "G_SF_5", "G_SF_10", "G_SF_20",
                    "G_step_0.5", "G_step_1", "G_step_2", "G_step_5", "G_step_10", "S_kpeak"]:
            rec[col], rec[col + "_se"] = boot_mean_se([r[col] for r in mrows])
        dpath = os.path.join(DATA, "eq", f"md_N1000_T{T_str}.csv")
        if os.path.exists(dpath):
            drows = read_csv(dpath)
            ts = [r["t"] for r in drows]
            rec["tau_Fs"] = interp_cross(ts, [r["Fs"] for r in drows], math.exp(-1))
            rec["tau_Qs"] = interp_cross(ts, [r["Qs"] for r in drows], math.exp(-1))
            rec["tau_Q05"] = interp_cross(ts, [r["Qs"] for r in drows], 0.5)
            rec["chi4_peak"] = float(max(r["chi4"] for r in drows))
            if T_str in ("0.200", "0.150", "0.120", "0.104"):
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
            rec["pts_step"] = extract_xi_pts(ppath, "q01_fwd_step", "q01_rand_step", "q_rand_step_bulk", "q_self_step_bulk")
        summary["equilibrium"][T_str] = rec

    # Equilibrium T-Jump fits (strictly enforcing EQ_TJUMP_GRID matching Table 3)
    stray_062 = sorted(
        glob.glob(os.path.join(DATA, "eq", "*T0.062*"))
        + glob.glob(os.path.join(DATA, "pts_eq", "*T0.062*"))
    )
    if stray_062:
        raise RuntimeError(f"Unexpected withdrawn T=0.062 files in data/eq or data/pts_eq: {stray_062}")

    tj_eq = {}
    for T_str in T_LIST:
        expected = [os.path.join(DATA, "eq", f"tjump_N1000_T{T_str}_to_{T1}.csv")
                    for T1 in EQ_TJUMP_GRID[T_str]]
        found = sorted(glob.glob(os.path.join(DATA, "eq", f"tjump_N1000_T{T_str}_to_*.csv")))
        if found != sorted(expected):
            extra = sorted(set(found) - set(expected))
            missing = sorted(set(expected) - set(found))
            raise RuntimeError(
                f"Equilibrium T-jump manifest mismatch for T={T_str}: extra={extra}, missing={missing}"
            )
        tj_eq[T_str] = [(float(T1), os.path.join(DATA, "eq", f"tjump_N1000_T{T_str}_to_{T1}.csv"))
                        for T1 in EQ_TJUMP_GRID[T_str]]

    eq_md_hi = {k: v for k, v in eq_md_Q05.items() if k in ("0.200", "0.150", "0.120")}
    fit_all_Q05 = fit_tjump_ensemble(tj_eq, "tau_Q05", eq_md_hi)
    fit_all_Q05_with104 = fit_tjump_ensemble(tj_eq, "tau_Q05", eq_md_Q05)
    fit_all_F1e = fit_tjump_ensemble(tj_eq, "tau_F1e", {k: v for k, v in eq_md_F1e.items() if k in ("0.200", "0.150", "0.120")})
    fit_all_Q07 = fit_tjump_ensemble(tj_eq, "tau_Q07", None)
    fit_sc_Q05 = fit_tjump_ensemble({k: tj_eq[k] for k in SUB_MCT_LIST}, "tau_Q05", None)
    summary["tjump_eq"] = {
        "all_Q05": fit_all_Q05, "all_Q05_with104": fit_all_Q05_with104,
        "all_F1e": fit_all_F1e, "all_Q07": fit_all_Q07, "sc_Q05": fit_sc_Q05,
    }

    # High-T microscopic attempt time t_00 = geometric mean of t0_free above T_MCT (0.200, 0.150, 0.120)
    ln_t00 = float(np.mean([fit_all_Q05["states"][k]["ln_t0_free"] for k in ["0.200", "0.150", "0.120"]]))
    t00 = math.exp(ln_t00)
    summary["t00_highT"] = {"ln_t00": ln_t00, "t00": t00}

    # Direct equilibrium MD benchmark at T = 0.104 vs pure 4-point T-jump free-t0 and shared-t0 predictions!
    if "0.104" in eq_md_Q05:
        s104 = fit_all_Q05["states"]["0.104"]
        T0 = 0.104
        tau_md = eq_md_Q05["0.104"]
        ln_tau_free = s104["ln_t0_free"] + s104["Ea_free"] / T0
        cov104 = np.array(s104["cov_free"])
        ln_tau_free_se = math.sqrt(max(0.0, cov104[0, 0] + 2.0 * cov104[0, 1] / T0 + cov104[1, 1] / (T0 ** 2)))
        ln_tau_glob = fit_all_Q05["ln_t0"] + s104["Ea_glob"] / T0
        ln_tau_sc = fit_sc_Q05["ln_t0"] + fit_sc_Q05["states"]["0.104"]["Ea_glob"] / T0
        summary["direct_md_benchmark"]["0.104"] = {
            "tau_Q05_MD": tau_md,
            "B_MD": T0 * (math.log(tau_md) - ln_t00),
            "tau_Q05_free_extrap": math.exp(ln_tau_free),
            "B_free_extrap": T0 * (ln_tau_free - ln_t00),
            "B_free_extrap_se": T0 * ln_tau_free_se,
            "tau_Q05_glob_extrap": math.exp(ln_tau_glob),
            "B_glob_pred": T0 * (ln_tau_glob - ln_t00),
            "Ea_glob": s104["Ea_glob"],
            "tau_Q05_sc_extrap": math.exp(ln_tau_sc),
            "B_sc_pred": T0 * (ln_tau_sc - ln_t00),
        }

    for T_str in T_LIST:
        r = summary["equilibrium"][T_str]
        s = fit_all_Q05["states"][T_str]
        Tval = float(T_str)
        r["Ea_glob"] = s["Ea_glob"]; r["Ea_glob_se"] = s["Ea_glob_se"]
        r["Ea_free"] = s["Ea_free"]; r["Ea_free_se"] = s["Ea_free_se"]
        r["t0_free"] = s["t0_free"]; r["ln_t0_free"] = s["ln_t0_free"]
        r["Ea_F1e"] = fit_all_F1e["states"][T_str]["Ea_glob"]
        r["Ea_Q07"] = fit_all_Q07["states"][T_str]["Ea_glob"]
        r["tjump_n_pts"] = s["n_pts"]
        r["tjump_chi2_red"] = s["chi2_red_lin"]
        r["tjump_pairwise_Ea"] = s["pairwise_Ea"]
        r["tjump_quad_test"] = s["quad_test"]
        r["tjump_relax_audit"] = s["relax_audit"]
        if T_str in fit_sc_Q05["states"]:
            r["Ea_sc"] = fit_sc_Q05["states"][T_str]["Ea_glob"]
            r["Ea_sc_se"] = fit_sc_Q05["states"][T_str]["Ea_glob_se"]

        # Exact free-energy barrier B_eff(T) = T * ln(tau_alpha(T) / t00):
        # Directly from equilibrium MD wherever MD reaches tau_Q05 (T >= 0.104);
        # from 4-point T-jump linear Arrhenius extrapolation for T <= 0.090 (exact covariance propagation!).
        if T_str in eq_md_Q05:
            ln_tau_eq = math.log(eq_md_Q05[T_str])
            ln_tau_se = 0.06
            r["B_eff_source"] = "direct_MD"
        else:
            ln_tau_eq = s["ln_t0_free"] + s["Ea_free"] / Tval
            cov_m = np.array(s["cov_free"])
            var_lt = cov_m[0, 0] + 2.0 * cov_m[0, 1] / Tval + cov_m[1, 1] / (Tval ** 2)
            ln_tau_se = math.sqrt(max(0.01, var_lt))
            r["B_eff_source"] = "tjump_extrap"
        r["ln_tau_eq"] = ln_tau_eq
        r["tau_eq_recon"] = math.exp(ln_tau_eq)
        r["B_eff"] = Tval * (ln_tau_eq - ln_t00)
        r["B_eff_se"] = max(Tval * ln_tau_se, 0.03 * r["B_eff"])
        r["delta_S_act"] = ln_t00 - s["ln_t0_free"]
        # Also store pure T-jump extrapolated B_eff for T=0.104 comparison
        ln_tau_tj = s["ln_t0_free"] + s["Ea_free"] / Tval
        r["B_eff_tjonly"] = Tval * (ln_tau_tj - ln_t00)

    # 2. PHYSICAL AGING OBSERVABLES (T_i = 0.25 -> T_age = 0.075)
    ttA = read_csv(os.path.join(DATA, "aging", "batchA_twotime.csv"))
    ttB = read_csv(os.path.join(DATA, "aging", "batchB_twotime.csv"))
    eq_Ts = sorted(float(k) for k in T_LIST)
    eq_eISs = [summary["equilibrium"][f"{t:.3f}"]["e_IS"] for t in eq_Ts]

    ln_t0_eq = fit_all_Q05["ln_t0"]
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
        rec["tau_Fs"] = interp_cross(ts, fsv, math.exp(-1))
        rec["tau_Qs"] = interp_cross(ts, qsv, math.exp(-1))
        rec["tau_Q05"] = interp_cross(ts, qsv, 0.5)
        if np.isfinite(rec["tau_Q05"]):
            rec["B_twotime"] = 0.075 * (math.log(rec["tau_Q05"]) - ln_t00)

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
            var_lt = cov[0, 0] + 2.0 * cov[0, 1] / 0.075 + cov[1, 1] / (0.075 ** 2)
            rec["B_eff_se"] = max(0.075 * math.sqrt(max(0.01, var_lt)), 0.04 * rec["B_eff"])
        ppath = os.path.join(DATA, "aging", f"pts_tw{tw}.csv")
        if os.path.exists(ppath) and os.path.getsize(ppath) > 100:
            rec["pts_field"] = extract_xi_pts(ppath, "q01_fwd", "q01_rand", "q_rand_bulk", "q_self_bulk")
            rec["pts_step"] = extract_xi_pts(ppath, "q01_fwd_step", "q01_rand_step", "q_rand_step_bulk", "q_self_step_bulk")
        summary["aging"][twk] = rec

    # 3. QUANTITATIVE MODEL COMPARISONS & 2D SENSITIVITY MATRIX
    eq_pts_keys = [k for k in T_LIST if "pts_field" in summary["equilibrium"][k]]
    age_pts_keys = [str(tw) for tw in TW_LIST if "pts_field" in summary["aging"][str(tw)]]

    for target_key, xi_key, tag in [
        ("B_eff",   "xi_int_rand", "Beff_xiRand"),
        ("B_eff",   "xi_int_avg",  "Beff_xiAvg"),
        ("B_eff",   "xi_int_fwd",  "Beff_xiFwd"),
        ("B_eff",   "R_half_rand", "Beff_RhRand"),
        ("Ea_glob", "xi_int_rand", "Eaglob_xiRand"),
        ("Ea_glob", "xi_int_avg",  "Eaglob_xiAvg"),
    ]:
        Be = [summary["equilibrium"][k][target_key] for k in eq_pts_keys]
        Bse = [summary["equilibrium"][k][target_key + "_se"] for k in eq_pts_keys]
        Gpe = [summary["equilibrium"][k]["G_step_2"] for k in eq_pts_keys]
        Gie = [summary["equilibrium"][k]["G_IS"] for k in eq_pts_keys]
        kae = [summary["equilibrium"][k]["kappa_geom"] for k in eq_pts_keys]
        xie = [summary["equilibrium"][k]["pts_field"][xi_key] for k in eq_pts_keys]
        eq_mods = evaluate_models(Be, Bse, Gpe, Gie, kae, xie)

        block = {"equilibrium": eq_mods}
        if len(age_pts_keys) >= 4:
            Ba = [summary["aging"][k][target_key] for k in age_pts_keys]
            Bsa = [summary["aging"][k][target_key + "_se"] for k in age_pts_keys]
            Gpa = [summary["aging"][k]["G_step_2"] for k in age_pts_keys]
            Gia = [summary["aging"][k]["G_IS"] for k in age_pts_keys]
            kaa = [summary["aging"][k]["kappa_geom"] for k in age_pts_keys]
            xia = [summary["aging"][k]["pts_field"][xi_key] for k in age_pts_keys]
            block["aging"] = evaluate_models(Ba, Bsa, Gpa, Gia, kaa, xia)
            block["joint"] = evaluate_models(Be + Ba, Bse + Bsa, Gpe + Gpa, Gie + Gia, kae + kaa, xie + xia)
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

    # Full 2D sensitivity matrix across plateau definitions x attempt-time choices x xi brackets
    eq = summary["equilibrium"]
    G_CANDS = ["G_step_1", "G_step_2", "G_step_5", "G_SF_5", "G_SF_10", "Gt_2.0", "G_IS", "kappa_geom"]
    sens = {}
    for B_key in ["B_eff", "Ea_glob", "Ea_sc"]:
        sens[B_key] = {}
        keys_use = SUB_MCT_LIST if B_key == "Ea_sc" else T_LIST
        for G_key in G_CANDS:
            # Exact log-growth shares and propagated SEs
            dB_sub = math.log(eq["0.068"][B_key] / eq["0.104"][B_key])
            dG_sub = math.log(eq["0.068"][G_key] / eq["0.104"][G_key])
            sh_sub = dG_sub / dB_sub
            # Propagate SE on G and B for below-T_MCT share
            g_se1 = eq["0.104"].get(G_key + "_se", 0.0) / eq["0.104"][G_key]
            g_se2 = eq["0.068"].get(G_key + "_se", 0.0) / eq["0.068"][G_key]
            b_se1 = eq["0.104"][B_key + "_se"] / eq["0.104"][B_key]
            b_se2 = eq["0.068"][B_key + "_se"] / eq["0.068"][B_key]
            dG_se = math.hypot(g_se1, g_se2)
            dB_se = math.hypot(b_se1, b_se2)
            sh_sub_se = abs(sh_sub) * math.hypot(dG_se / max(abs(dG_sub), 1e-6), dB_se / max(abs(dB_sub), 1e-6))

            row = {"d_ln_B_sub": dB_sub, "d_ln_G_sub": dG_sub, "share_sub": sh_sub, "share_sub_se": sh_sub_se}
            if B_key != "Ea_sc":
                dB_full = math.log(eq["0.068"][B_key] / eq["0.200"][B_key])
                dG_full = math.log(eq["0.068"][G_key] / eq["0.200"][G_key])
                dB_no200 = math.log(eq["0.068"][B_key] / eq["0.150"][B_key])
                dG_no200 = math.log(eq["0.068"][G_key] / eq["0.150"][G_key])
                dB_hi = math.log(eq["0.104"][B_key] / eq["0.200"][B_key])
                dG_hi = math.log(eq["0.104"][G_key] / eq["0.200"][G_key])
                row["share_full"] = dG_full / dB_full
                row["share_noT0200"] = dG_no200 / dB_no200
                row["share_above_MCT"] = dG_hi / dB_hi

            # M6 vs M2a fits across xi_rand, xi_avg, xi_fwd
            fits = {}
            for xi_key in ["xi_int_rand", "xi_int_avg", "xi_int_fwd"]:
                Bv = [eq[k][B_key] for k in keys_use]
                Bsv = [eq[k][B_key + "_se"] for k in keys_use]
                Gv = [eq[k][G_key] for k in keys_use]
                xiv = [eq[k]["pts_field"][xi_key] for k in keys_use]
                fits[xi_key] = fit_pair_m6_m2a(Bv, Bsv, Gv, xiv)
                if B_key != "Ea_sc":
                    Bv_s = [eq[k][B_key] for k in SUB_MCT_LIST]
                    Bsv_s = [eq[k][B_key + "_se"] for k in SUB_MCT_LIST]
                    Gv_s = [eq[k][G_key] for k in SUB_MCT_LIST]
                    xiv_s = [eq[k]["pts_field"][xi_key] for k in SUB_MCT_LIST]
                    fits[xi_key + "_subMCT"] = fit_pair_m6_m2a(Bv_s, Bsv_s, Gv_s, xiv_s)
            row["fits"] = fits
            sens[B_key][G_key] = row
    summary["sensitivity_matrix"] = sens

    # Primary decomposition summaries (for backward compatibility + easy inspection)
    def compute_decomp(target_key, xi_key):
        m6 = [m for m in summary["models"][f"{'Beff' if target_key=='B_eff' else 'Eaglob'}_{'xiRand' if xi_key=='xi_int_rand' else 'xiAvg'}"]["equilibrium"]
              if m["name"] == "M6_Hybrid_Gp_RFOT"][0]
        psi = m6["params"][1]; psi_se = m6["param_se"][1]
        out = {"psi_hybrid": psi, "psi_hybrid_se": psi_se}
        for lbl, k1, k2 in [("full_0.200_to_0.068", "0.200", "0.068"),
                            ("below_MCT_0.104_to_0.068", "0.104", "0.068"),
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
    summary["decomposition"]["Beff_xiAvg"] = compute_decomp("B_eff", "xi_int_avg")
    summary["decomposition"]["Eaglob_xiRand"] = compute_decomp("Ea_glob", "xi_int_rand")

    # Aging Equilibration Progress (normalized by newly equilibrated T=0.075!)
    eq75 = summary["equilibrium"]["0.075"]
    a1 = summary["aging"]["1"]
    prog = {}
    for tw in TW_LIST:
        k = str(tw); at = summary["aging"][k]
        row = {}
        for obs, fn in [
            ("e_IS", lambda d: d["e_IS"]), ("G_IS", lambda d: d["G_IS"]),
            ("G_step_1", lambda d: d["G_step_1"]), ("G_step_2", lambda d: d["G_step_2"]),
            ("G_step_5", lambda d: d["G_step_5"]), ("G_SF_5", lambda d: d["G_SF_5"]),
            ("kappa_geom", lambda d: d["kappa_geom"]),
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
                entry["xi_int_avg"] = p["xi_int_avg"];   entry["xi_int_avg_se"] = p["xi_int_avg_se"]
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

    # 5. GENERATE 3 UPDATED PUBLICATION FIGURES
    make_figures(summary, eq_pts_keys, age_pts_keys)

    # 6. PRINT CRISP SUMMARY TABLES
    print("=== EQUILIBRATION CONVERGENCE (SWAP MC TRACES) ===")
    for k, v in summary["equilibration"].items():
        print(f"  T={k:10s}: chains={v['n_chains']} burn={v['burn_in_min']}-{v['burn_in_max']} "
              f"tau_Fs={v['tau_Fs_swap']:.0f}+-{v['tau_Fs_swap_se']:.0f} "
              f"tau_Qs={v['tau_Qs_swap']:.0f} burn/tauFs={v['burn_over_tau_Fs']:.1f}x "
              f"eIS_prod={v['eis_prod_mean']:.4f}+-{v['eis_prod_se']:.4f} (end={v['eis_prod_end']:.4f})")

    if "0.104" in summary["direct_md_benchmark"]:
        bm = summary["direct_md_benchmark"]["0.104"]
        print("\n=== DIRECT EQUILIBRIUM MD BENCHMARK AT T = T_MCT = 0.104 ===")
        print(f"  Direct MD      : tau_Q05={bm['tau_Q05_MD']:.1f}  B_MD={bm['B_MD']:.3f}")
        print(f"  4-pt Free-t0 TJ: tau_Q05={bm['tau_Q05_free_extrap']:.1f}  B_free={bm['B_free_extrap']:.3f}+-{bm['B_free_extrap_se']:.3f}")
        print(f"  Shared-t0 (all): tau_Q05={bm['tau_Q05_glob_extrap']:.1f}  B_pred={bm['B_glob_pred']:.3f}  (Ea_glob={bm['Ea_glob']:.3f})")
        print(f"  Shared-t0 (sc) : tau_Q05={bm['tau_Q05_sc_extrap']:.1f}  B_pred={bm['B_sc_pred']:.3f}")

    print("\n=== EQUILIBRIUM SUMMARY (N=1000, 7 EQUILIBRATED TEMPERATURES) ===")
    print(f"{'T':>5} {'M':>2} {'e_IS':>6} {'G_IS':>5} {'Gs1':>5} {'Gs2':>5} {'Gs5':>5} {'GSF5':>5} {'Gt2':>5} {'kap':>5} {'Ea_gl':>6} {'Ea_fr':>6} {'t0_fr':>6} {'Beff':>6} {'xi_r':>5} {'xi_a':>5} {'tau_eq':>9}")
    for k in T_LIST:
        r = summary["equilibrium"][k]
        p = r.get("pts_field", {})
        print(f"{r['T']:5.3f} {r['M_cfg']:2d} {r['e_IS']:6.4f} {r['G_IS']:5.2f} {r['G_step_1']:5.2f} {r['G_step_2']:5.2f} "
              f"{r['G_step_5']:5.2f} {r['G_SF_5']:5.2f} {r.get('Gt_2.0',np.nan):5.2f} {r['kappa_geom']:5.2f} "
              f"{r['Ea_glob']:6.3f} {r['Ea_free']:6.3f} {r['t0_free']:6.3f} {r['B_eff']:6.3f} "
              f"{p.get('xi_int_rand',np.nan):5.2f} {p.get('xi_int_avg',np.nan):5.2f} {r['tau_eq_recon']:9.2e}")
    sks = [summary["equilibrium"][k]["S_kpeak"] for k in T_LIST]
    print(f"  S(k_max) range: [{min(sks):.2f}, {max(sks):.2f}] | "
          f"t00={summary['t00_highT']['t00']:.3f}, t0_glob={summary['tjump_eq']['all_Q05']['t0']:.3f}, "
          f"t0_sc={summary['tjump_eq']['sc_Q05']['t0']:.3f}")

    print("\n=== T-JUMP RELAXATION AUDIT & LINEARITY CHECK ===")
    for k in T_LIST:
        r = summary["equilibrium"][k]
        aud = " ".join(f"{a['T1']:.3f}:{a['n_ok']}/{a['n_tot']}" for a in r["tjump_relax_audit"])
        pw = [round(v, 3) for v in r["tjump_pairwise_Ea"]]
        qt = r["tjump_quad_test"]
        t1_min = r["tjump_relax_audit"][0]["T1"]
        gap = (1.0 / float(k) - 1.0 / t1_min) if k in SUB_MCT_LIST else 0.0
        gap_s = f" gap={gap:.2f}" if k in SUB_MCT_LIST else ""
        print(f"  T={k}: [{aud}] | chi2_red={r['tjump_chi2_red']:.2f} pairwise_Ea={pw} c_quad={qt.get('c_quad',np.nan):+.3f}+-{qt.get('c_quad_se',np.nan):.3f}{gap_s}")

    print("\n=== 2D SENSITIVITY MATRIX (BELOW-T_MCT 0.104->0.068 & FULL-RANGE M6 psi ON xi_rand) ===")
    for Bk in ["B_eff", "Ea_glob", "Ea_sc"]:
        print(f"  -- Barrier: {Bk} --")
        for Gk in G_CANDS:
            row = summary["sensitivity_matrix"][Bk][Gk]
            f_r = row["fits"]["xi_int_rand"]
            f_a = row["fits"]["xi_int_avg"]
            f_f = row["fits"]["xi_int_fwd"]
            sh_full = f"{row['share_full']*100:5.1f}%" if "share_full" in row else "   -- "
            print(f"    {Gk:10s}: full={sh_full} subMCT={row['share_sub']*100:5.1f}+-{row['share_sub_se']*100:4.1f}% | "
                  f"psi(rand)={f_r['psi']:+.2f}+-{f_r['psi_se']:.2f} (dAIC={f_r['delta_aic']:+5.1f}) "
                  f"psi(avg)={f_a['psi']:+.2f}+-{f_a['psi_se']:.2f} psi(fwd)={f_f['psi']:+.2f}+-{f_f['psi_se']:.2f}")

    print("\n=== AGING SUMMARY vs NEW EQUILIBRATED T=0.075 ===")
    print(f"{'tw':>5} {'e_IS':>6} {'Teff':>5} {'Gp/eq':>5} {'Gs1/eq':>6} {'GIS/eq':>6} {'kap/eq':>6} | {'Beff/eq':>7} {'Eagl/eq':>7} {'xi/eq':>5}")
    for tw in TW_LIST:
        k = str(tw); r = summary["aging"][k]; pr = summary["aging_progress"][k]
        print(f"{tw:5d} {r['e_IS']:6.4f} {r['T_eff_eIS']:5.3f} {pr['ratio_G_step_2']:5.2f} {pr['ratio_G_step_1']:6.2f} "
              f"{pr['ratio_G_IS']:6.2f} {pr['ratio_kappa_geom']:6.2f} | "
              f"{pr['ratio_B_eff']:7.2f} {pr['ratio_Ea_glob']:7.2f} {pr.get('ratio_xi_int_rand',np.nan):5.2f}")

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

    print("\n=== F1e ROBUSTNESS CHECK (SUB-T_MCT 0.104->0.068) ===")
    ln_t00_f1e = float(np.mean([summary["tjump_eq"]["all_F1e"]["states"][k]["ln_t0_free"] for k in ["0.200", "0.150", "0.120"]]))
    f1e_be, f1e_eg = {}, {}
    for k in SUB_MCT_LIST:
        sf = summary["tjump_eq"]["all_F1e"]["states"][k]
        Tval = float(k)
        f1e_be[k] = Tval * (sf["ln_t0_free"] + sf["Ea_free"] / Tval - ln_t00_f1e)
        f1e_eg[k] = sf["Ea_glob"]
    dG_f = math.log(summary["equilibrium"]["0.068"]["G_step_2"] / summary["equilibrium"]["0.104"]["G_step_2"])
    sh_f_be = 100.0 * dG_f / math.log(f1e_be["0.068"] / f1e_be["0.104"])
    sh_f_eg = 100.0 * dG_f / math.log(f1e_eg["0.068"] / f1e_eg["0.104"])
    print("  B_eff(F1e) :", ", ".join(f"{k}:{f1e_be[k]:.3f}" for k in SUB_MCT_LIST), f"| G_step(2) share={sh_f_be:.1f}%")
    print("  Ea_glob(F1e):", ", ".join(f"{k}:{f1e_eg[k]:.3f}" for k in SUB_MCT_LIST), f"| G_step(2) share={sh_f_eg:.1f}%")

    print("\n=== CONVERGENCE SUMMARY (FINITE SIZE, MD dt, PT SWEEPS) ===")
    for k, v in summary["convergence"]["finite_size"].items():
        xi_s = f"{v['xi_int_rand']:.2f}+-{v['xi_int_rand_se']:.2f}" if "xi_int_rand" in v else "  --  "
        print(f"  {k:12s}: e_IS={v['e_IS']:.4f} G_IS={v['G_IS']:.2f}+-{v['G_IS_se']:.2f} "
              f"Gs2={v['G_step_2']:.2f}+-{v['G_step_2_se']:.2f} kap={v['kappa_geom']:.2f}+-{v['kappa_geom_se']:.2f} xi_r={xi_s}")
    for k, v in summary["convergence"]["md_dt"].items():
        print(f"  MD dt={k}: tau_Fs={v['tau_Fs']:.2f} tau_Q05={v['tau_Q05']:.2f} Gt2={v.get('Gt_2.0', np.nan):.2f}")
    for k, v in summary["convergence"]["pts_sweeps"].items():
        print(f"  PT neq={k:4s}: q_fwd={v['q_fwd']:.4f} q_rand={v['q_rand']:.4f} q12={v['q12']:.4f} diff={v['diff']:+.4f}")


def make_figures(summary, eq_keys, age_keys):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Equilibrium Growth + 2D Sensitivity Across Plateau & Attempt-Time Choices + Model Comparison
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.3))
    Ts = np.array([summary["equilibrium"][k]["T"] for k in eq_keys])
    Be = np.array([summary["equilibrium"][k]["B_eff"] for k in eq_keys])
    Bse = np.array([summary["equilibrium"][k]["B_eff_se"] for k in eq_keys])
    Eg = np.array([summary["equilibrium"][k]["Ea_glob"] for k in eq_keys])
    Gp = np.array([summary["equilibrium"][k]["G_step_2"] for k in eq_keys])
    Gis = np.array([summary["equilibrium"][k]["G_IS"] for k in eq_keys])
    kap = np.array([summary["equilibrium"][k]["kappa_geom"] for k in eq_keys])
    xi_r = np.array([summary["equilibrium"][k]["pts_field"]["xi_int_rand"] for k in eq_keys])

    i_mct = eq_keys.index("0.104")
    axes[0].errorbar(1.0 / Ts, Be / Be[i_mct], yerr=Bse / Be[i_mct], fmt="ko-", lw=2, label=r"$B_{\rm eff}$ (free-$t_0$ / MD)")
    axes[0].plot(1.0 / Ts, Eg / Eg[i_mct], "o--", color="#ff7f0e", lw=1.7, label=r"$E_a^{\rm glob}$ (shared $t_0$)")
    axes[0].plot(1.0 / Ts, Gp / Gp[i_mct], "s--", color="#1f77b4", lw=1.8, label=r"$G_p = G_{\rm step}(2)$")
    axes[0].plot(1.0 / Ts, Gis / Gis[i_mct], "^:", color="#2ca02c", lw=1.6, label=r"$G_{\rm IS}$ (athermal)")
    axes[0].plot(1.0 / Ts, kap / kap[i_mct], "d-.", color="#d62728", lw=1.5, label=r"$\kappa_{\rm geom}$")
    axes[0].plot(1.0 / Ts, xi_r / xi_r[i_mct], "v-", color="#9467bd", lw=1.5, label=r"$\xi_{\rm PTS}^{\rm rand}$")
    axes[0].axvline(1.0 / 0.104, color="gray", ls=":", lw=1.2)
    axes[0].text(1.0 / 0.104 + 0.15, 0.52, r"$T_{\rm MCT}$", color="gray", fontsize=9)
    axes[0].set_xlabel(r"$1/T$"); axes[0].set_ylabel("Ratio to $T_{\\rm MCT}=0.104$")
    axes[0].set_title("(a) Equilibrated Growth ($T\\in[0.200,0.068]$)"); axes[0].legend(fontsize=7.2, loc="upper left")

    # Panel B: Sensitivity of below-T_MCT modulus share across definitions x fixed/free t_0
    g_show = ["G_step_1", "G_step_2", "G_step_5", "G_SF_5", "G_SF_10", "G_IS"]
    g_lbls = [r"$G_{\rm st}(1)$", r"$G_{\rm st}(2)$", r"$G_{\rm st}(5)$", r"$G_{\rm SF}(5)$", r"$G_{\rm SF}(10)$", r"$G_{\rm IS}$"]
    x = np.arange(len(g_show)); w = 0.27
    s_be = [100 * summary["sensitivity_matrix"]["B_eff"][g]["share_sub"] for g in g_show]
    e_be = [100 * summary["sensitivity_matrix"]["B_eff"][g]["share_sub_se"] for g in g_show]
    s_eg = [100 * summary["sensitivity_matrix"]["Ea_glob"][g]["share_sub"] for g in g_show]
    e_eg = [100 * summary["sensitivity_matrix"]["Ea_glob"][g]["share_sub_se"] for g in g_show]
    s_sc = [100 * summary["sensitivity_matrix"]["Ea_sc"][g]["share_sub"] for g in g_show]
    axes[1].bar(x - w, s_be, w, yerr=e_be, capsize=2, label=r"$B_{\rm eff}$ (free $t_0$)", color="#1f77b4")
    axes[1].bar(x,     s_eg, w, yerr=e_eg, capsize=2, label=r"$E_a^{\rm glob}$ (shared $t_0$)", color="#ff7f0e")
    axes[1].bar(x + w, s_sc, w, label=r"$E_a^{\rm sc}$ ($T \leq T_{\rm MCT}$ $t_0$)", color="#2ca02c", alpha=0.8)
    axes[1].axhline(100, color="gray", ls="--", lw=1.0)
    axes[1].set_xticks(x); axes[1].set_xticklabels(g_lbls, fontsize=7.8, rotation=20)
    axes[1].set_ylabel(r"Below-$T_{\rm MCT}$ share $\Delta\ln G / \Delta\ln B$ (%)")
    axes[1].set_title("(b) Sensitivity to $G_p$ & $t_0$ Choice ($0.104\\to 0.068$)"); axes[1].legend(fontsize=7.3, loc="upper right")

    # Panel C: Sensitivity of fitted Hybrid RFOT psi across definitions x xi brackets
    g_psi = ["G_step_1", "G_step_2", "G_SF_5", "G_IS"]
    p_lbls = [r"$G_{\rm st}(1)$", r"$G_{\rm st}(2)$", r"$G_{\rm SF}(5)$", r"$G_{\rm IS}$"]
    xp = np.arange(len(g_psi)); wp = 0.25
    psi_b_r = [summary["sensitivity_matrix"]["B_eff"][g]["fits"]["xi_int_rand"]["psi"] for g in g_psi]
    err_b_r = [summary["sensitivity_matrix"]["B_eff"][g]["fits"]["xi_int_rand"]["psi_se"] for g in g_psi]
    psi_b_a = [summary["sensitivity_matrix"]["B_eff"][g]["fits"]["xi_int_avg"]["psi"] for g in g_psi]
    err_b_a = [summary["sensitivity_matrix"]["B_eff"][g]["fits"]["xi_int_avg"]["psi_se"] for g in g_psi]
    psi_e_r = [summary["sensitivity_matrix"]["Ea_glob"][g]["fits"]["xi_int_rand"]["psi"] for g in g_psi]
    err_e_r = [summary["sensitivity_matrix"]["Ea_glob"][g]["fits"]["xi_int_rand"]["psi_se"] for g in g_psi]
    axes[2].bar(xp - wp, psi_b_r, wp, yerr=err_b_r, capsize=2, label=r"$B_{\rm eff},\,\xi_{\rm rand}$", color="#1f77b4")
    axes[2].bar(xp,      psi_b_a, wp, yerr=err_b_a, capsize=2, label=r"$B_{\rm eff},\,\xi_{\rm avg}$", color="#9467bd")
    axes[2].bar(xp + wp, psi_e_r, wp, yerr=err_e_r, capsize=2, label=r"$E_a^{\rm glob},\,\xi_{\rm rand}$", color="#ff7f0e")
    axes[2].axhline(0.0, color="k", lw=0.8)
    axes[2].set_xticks(xp); axes[2].set_xticklabels(p_lbls, fontsize=8.5)
    axes[2].set_ylabel(r"Fitted exponent $\psi$ in $c\,G\,\xi_{\rm PTS}^\psi$")
    axes[2].set_title("(c) Sensitivity of Hybrid Exponent $\\psi$"); axes[2].legend(fontsize=7.3, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig1_eq_decomposition.png"), dpi=160); plt.close(fig)

    # Figure 2: Bouchaud Physical Aging Disentanglement Test (vs newly equilibrated T=0.075!)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))
    tws = np.array(TW_LIST, float)
    r_Gp = [summary["aging_progress"][str(tw)]["ratio_G_step_2"] for tw in TW_LIST]
    r_G1 = [summary["aging_progress"][str(tw)]["ratio_G_step_1"] for tw in TW_LIST]
    r_GIS = [summary["aging_progress"][str(tw)]["ratio_G_IS"] for tw in TW_LIST]
    r_kap = [summary["aging_progress"][str(tw)]["ratio_kappa_geom"] for tw in TW_LIST]
    r_Be = [summary["aging_progress"][str(tw)]["ratio_B_eff"] for tw in TW_LIST]
    r_Eg = [summary["aging_progress"][str(tw)]["ratio_Ea_glob"] for tw in TW_LIST]
    axes[0].semilogx(tws, r_Gp, "s-", color="#1f77b4", lw=2, label=r"$G_{\rm step}(2)/G^{\rm eq}$")
    axes[0].semilogx(tws, r_G1, "s:", color="#17becf", lw=1.4, label=r"$G_{\rm step}(1)/G^{\rm eq}$")
    axes[0].semilogx(tws, r_GIS, "^--", color="#2ca02c", lw=1.6, label=r"$G_{\rm IS}/G_{\rm IS}^{\rm eq}$")
    axes[0].semilogx(tws, r_kap, "d-.", color="#d62728", lw=1.5, label=r"$\kappa_{\rm geom}/\kappa^{\rm eq}$")
    axes[0].semilogx(tws, r_Be, "ko-", lw=2.2, label=r"$B_{\rm eff}/B_{\rm eff}^{\rm eq}$ (free $t_0$)")
    axes[0].semilogx(tws, r_Eg, "o--", color="#ff7f0e", lw=1.8, label=r"$E_a^{\rm glob}/E_a^{\rm glob,eq}$ (shared $t_0$)")
    if len(age_keys) >= 3:
        tw_p = [float(k) for k in age_keys]
        r_xi = [summary["aging_progress"][k]["ratio_xi_int_rand"] for k in age_keys]
        axes[0].semilogx(tw_p, r_xi, "v-", color="#9467bd", lw=1.7, ms=6.5, label=r"$\xi_{\rm PTS}^{\rm rand}/\xi^{\rm eq}$")
    axes[0].axhline(1.0, color="gray", ls=":", lw=1.2)
    axes[0].set_ylim(0.14, 1.13)
    axes[0].set_xlabel(r"Waiting time $t_w$ at $T_{\rm age}=0.075$"); axes[0].set_ylabel(r"Fraction of equilibrated $T=0.075$ value")
    axes[0].set_title("(a) Equilibration Hierarchy During Physical Aging"); axes[0].legend(fontsize=6.7, loc="lower right", ncol=2, framealpha=0.92)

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
        axes[1].set_xlabel(r"Waiting time $t_w$"); axes[1].set_ylabel(r"Activation barrier $B_{\rm eff}(t_w)$")
        axes[1].set_title("(b) Zero-Parameter Eq $\\to$ Aging Prediction"); axes[1].legend(fontsize=7.5, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig2_aging_disentanglement.png"), dpi=160); plt.close(fig)

    # Figure 3: Equilibration Convergence (Point 1) + 4-Pt T-Jump Linearity & Direct MD (Point 3) + PTS Profiles
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.2))
    trace_dir = os.path.join(DATA, "equil_traces")
    tr_spec = [(r"$T=0.104$", ["trace_N1000_T0.104.csv"], "#1f77b4", "o-"),
               (r"$T=0.090$", ["trace_N1000_T0.090.csv"], "#2ca02c", "s-"),
               (r"$T=0.090$ (cold)", ["trace_N1000_T0.090_cold.csv"], "#2ca02c", "s:"),
               (r"$T=0.075$", ["trace_N1000_T0.075_c1.csv", "trace_N1000_T0.075_c23.csv"], "#ff7f0e", "^-"),
               (r"$T=0.075$ (cold)", ["trace_N1000_T0.075_cold.csv"], "#ff7f0e", "^:"),
               (r"$T=0.068$", ["trace_N1000_T0.068_c1.csv", "trace_N1000_T0.068_c2.csv"], "#d62728", "d-"),
               (r"$T=0.062$ (withdrawn)", ["trace_N1000_T0.062_diag.csv"], "#7f7f7f", "x--")]
    for lbl, fns, col, fmt in tr_spec:
        by_sw = {}
        for fn in fns:
            fp = os.path.join(trace_dir, fn)
            if not os.path.exists(fp): continue
            rows = read_csv(fp)
            cids = sorted(set(int(r["chain"]) for r in rows))
            for cid in cids:
                sub = [r for r in rows if int(r["chain"]) == cid]
                bmax = max((r["sweep"] for r in sub if r["phase"] == "burn"), default=0)
                for r in sub:
                    if r["e_IS"] <= 0: continue
                    sw = int(r["sweep"]) if r["phase"] == "burn" else int(bmax + r["sweep"])
                    if sw >= 100:
                        by_sw.setdefault(sw, []).append(r["e_IS"])
        if by_sw:
            sws = sorted(by_sw.keys())
            vals = [float(np.mean(by_sw[s])) for s in sws]
            axes[0].semilogx(sws, vals, fmt, color=col, lw=1.6, ms=4.5, label=lbl)
    axes[0].axvline(18000, color="k", ls=":", lw=1.1, label="Orig max (18k)")
    axes[0].set_ylim(0.177, 0.244)
    axes[0].set_xlabel("Total Swap MC sweeps"); axes[0].set_ylabel(r"Inherent-structure energy $e_{\rm IS}$")
    axes[0].set_title("(a) Swap MC Equilibration Convergence"); axes[0].legend(fontsize=6.2, loc="upper right", ncol=2, framealpha=0.92)

    # Panel B: 4-point T-jump Arrhenius plots + direct MD benchmark at T=0.104
    cols_tj = {"0.104": "#1f77b4", "0.090": "#2ca02c", "0.075": "#ff7f0e", "0.068": "#d62728"}
    for T_str in SUB_MCT_LIST:
        s = summary["tjump_eq"]["all_Q05"]["states"][T_str]
        pts = [p for p in s["pts"] if p[3] == "tjump"]
        x_p = np.array([1.0 / p[0] for p in pts])
        y_p = np.array([math.log(p[1]) for p in pts])
        e_p = np.array([p[2] for p in pts])
        col = cols_tj[T_str]
        axes[1].errorbar(x_p, y_p, yerr=e_p, fmt="o", color=col, ms=5.5, label=f"$T_0={T_str}$ (4-pt)")
        xg = np.linspace(min(x_p) * 0.95, max(x_p) * 1.12, 50)
        if T_str == "0.104":
            xg = np.linspace(min(x_p) * 0.95, 1.0 / 0.104, 50)
        axes[1].plot(xg, s["ln_t0_free"] + s["Ea_free"] * xg, "-", color=col, lw=1.5)
    if "0.104" in summary["direct_md_benchmark"]:
        bm = summary["direct_md_benchmark"]["0.104"]
        axes[1].plot(1.0 / 0.104, math.log(bm["tau_Q05_MD"]), "*", color="#1f77b4", ms=12, mec="k", label=r"Direct MD ($T=0.104$)")
    axes[1].set_xlabel(r"$1/T_1$"); axes[1].set_ylabel(r"$\ln \tau_{Q05}(T_0 \to T_1)$")
    axes[1].set_title("(b) 4-Point $T$-Jump Linearity & MD Check"); axes[1].legend(fontsize=7.2, loc="upper left")

    # Panel C: Equilibrium PTS Overlap Profiles
    cols_p = plt.cm.viridis(np.linspace(0.05, 0.92, len(eq_keys)))
    for idx, k in enumerate(eq_keys):
        p = summary["equilibrium"][k]["pts_field"]
        R = np.array(p["radii"]); qr = np.array(p["q_rand"]); qf = np.array(p["q_fwd"])
        axes[2].plot(R, qr, "o-", color=cols_p[idx], lw=1.6, ms=4.2, label=f"$T={k}$")
        axes[2].plot(R, qf, "--", color=cols_p[idx], lw=0.9, alpha=0.5)
    axes[2].set_xlabel("Cavity radius $R$"); axes[2].set_ylabel(r"Core overlap $q_{\rm PTS}(R)$")
    axes[2].set_title("(c) Equilibrated PTS (solid: rand, dashed: fwd)"); axes[2].legend(fontsize=7.0, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig3_pts_and_convergence.png"), dpi=160); plt.close(fig)


if __name__ == "__main__":
    main()
