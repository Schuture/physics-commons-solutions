"""Stage 4: Rigorous quantitative comparison of bare Delta E, harmonic TST Delta F_harm(T; t0),
and anharmonic finite-T free-energy barriers Delta F_anh(T; t0) against measured E_a(T; t0)
at the SAME prefactor t0 (macroscopic literature t0_lit, median single-barrier clock t0_ref=1/nu_ref,
and internal N=500 reheating t0_reh), plus exact t0-invariant residuals and full uncertainty budget.

Produces analysis_N500_clean.json and master_metrics_N500.json in data/.
"""
import argparse
import json
import os
import numpy as np
from scipy.optimize import curve_fit, least_squares
from scipy.stats import pearsonr

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(_DIR, "data")

# Published N=2000 bare excitation-spectrum shift = activation-energy change at t0_lit
# (Ji, Pica Ciamarra & Wyart, PNAS 122, e2416800122, 2025, Fig. 1c,d; ref T=0.50).
LIT_T_LIST = [0.60, 0.54, 0.50, 0.45, 0.40, 0.35, 0.30]
LIT_DEA_T0LIT = {0.60: -1.6, 0.54: -0.7, 0.50: 0.0, 0.45: 1.1, 0.40: 2.1, 0.35: 3.6, 0.30: 4.9}
LOG_T0_LIT = -7.58  # t0_lit = 2.7e-5 * tau_on with tau_on = tau_alpha(0.70) ~ 18.9


def fit_reheating(reheat_path, t_min_prime=None, t_max_prime=None, use_half=False, T_ref=0.50):
    """Fit tau(T_par -> T') = t_0 * exp(E_a(T_par) / T') both with free t_0(T) and shared global t_0,
    including full joint-fit covariance SEs for E_a(T) - E_a(T_ref) and KWW beta_reh diagnostics."""
    with open(reheat_path) as f:
        rows = json.load(f)
    key = "tau_half_Qavg" if use_half else "tau_1e_Qavg"
    valid = [r for r in rows if np.isfinite(r[key]) and r[key] > 0]
    if t_min_prime is not None:
        valid = [r for r in valid if r["T_prime"] >= t_min_prime - 1e-9]
    if t_max_prime is not None:
        valid = [r for r in valid if r["T_prime"] <= t_max_prime + 1e-9]
    T_pars = sorted(set(r["T_par"] for r in valid))

    per_T = {}
    log_t0_list = []
    for tp in T_pars:
        sub = [r for r in valid if abs(r["T_par"] - tp) < 1e-6]
        if len(sub) < 2:
            continue
        x = np.array([1.0 / r["T_prime"] for r in sub])
        y = np.array([np.log(r[key]) for r in sub])
        slope, intercept = np.polyfit(x, y, 1)
        resid = y - (intercept + slope * x)
        se_int = float(np.sqrt(np.sum(resid ** 2) / max(1, len(x) - 2) * (1.0 / len(x) + np.mean(x) ** 2 / max(1e-12, np.sum((x - np.mean(x)) ** 2))))) if len(x) > 2 else float("nan")
        se_sl = float(np.sqrt(np.sum(resid ** 2) / max(1, len(x) - 2) / max(1e-12, np.sum((x - np.mean(x)) ** 2)))) if len(x) > 2 else float("nan")
        per_T[f"{tp:.2f}"] = {
            "T": tp, "E_a_free": float(slope), "E_a_se": se_sl,
            "log_t0_free": float(intercept), "t0_free": float(np.exp(intercept)), "log_t0_se": se_int,
            "n_pts": len(sub), "rms_resid": float(np.sqrt(np.mean(resid ** 2))),
        }
        log_t0_list.append(intercept)

    fit_Ts = sorted(float(k) for k in per_T.keys())
    if not fit_Ts:
        return {"per_T": {}, "shared_log_t0": float("nan"), "shared_t0": float("nan"), "shared_E_a": {}}
    t_idx = {tp: i for i, tp in enumerate(fit_Ts)}
    X_rows, y_vec = [], []
    for r in valid:
        if r["T_par"] not in t_idx:
            continue
        row = np.zeros(1 + len(fit_Ts))
        row[0] = 1.0
        row[1 + t_idx[r["T_par"]]] = 1.0 / r["T_prime"]
        X_rows.append(row)
        y_vec.append(np.log(r[key]))
    X = np.array(X_rows)
    y = np.array(y_vec)
    theta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ theta
    dof = max(1, len(y) - X.shape[1])
    s2 = float(np.sum(resid ** 2) / dof)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    shared_log_t0 = float(theta[0])
    shared_log_t0_se = float(se[0])
    ref_T = min(fit_Ts, key=lambda t: abs(t - T_ref))
    i_ref = 1 + t_idx[ref_T]
    shared_Ea = {}
    dEa_vs_ref = {}
    dEa_vs_ref_se = {}
    for tp, i in t_idx.items():
        iT = 1 + i
        tk = f"{tp:.2f}"
        shared_Ea[tk] = {
            "T": tp, "E_a": float(theta[iT]), "E_a_se": float(se[iT]),
            "E_a_fixed_t0_from_free_mean": float(per_T[tk]["E_a_free"]),
        }
        dEa_vs_ref[tk] = float(theta[iT] - theta[i_ref])
        var_diff = cov[iT, iT] + cov[i_ref, i_ref] - 2.0 * cov[iT, i_ref]
        dEa_vs_ref_se[tk] = float(np.sqrt(max(0.0, var_diff))) if tp != ref_T else 0.0

    # KWW compressed/stretched exponent diagnostic on Q_avg(t) for melting-front detection
    kww_diag = []
    for r in rows:
        t = np.array(r["times"])
        Q = np.array(r["Q_avg"])
        m = t >= 2.0
        beta_fit = float("nan")
        try:
            t_guess = r["tau_1e_Qavg"] if (np.isfinite(r["tau_1e_Qavg"]) and r["tau_1e_Qavg"] > 0) else t[-1]
            popt, _ = curve_fit(lambda x, A, tau, b: A * np.exp(-(x / tau) ** b),
                                t[m], Q[m], p0=[0.7, max(10.0, t_guess), 1.0],
                                bounds=([0.3, 1.0, 0.2], [1.0, 1e6, 5.0]), maxfev=10000)
            beta_fit = float(popt[2])
        except Exception:
            pass
        t1e, t12 = r["tau_1e_Qavg"], r["tau_half_Qavg"]
        ratio = float(t1e / t12) if (np.isfinite(t1e) and np.isfinite(t12) and t12 > 0) else float("nan")
        kww_diag.append({
            "T_par": float(r["T_par"]), "T_prime": float(r["T_prime"]),
            "Q_end": float(Q[-1]), "tau_1e_over_half": ratio, "beta_kww": beta_fit,
        })

    return {
        "per_T": per_T,
        "shared_log_t0": shared_log_t0,
        "shared_log_t0_se": shared_log_t0_se,
        "shared_t0": float(np.exp(shared_log_t0)),
        "shared_E_a": shared_Ea,
        "dEa_vs_ref": dEa_vs_ref,
        "dEa_vs_ref_se": dEa_vs_ref_se,
        "rms_resid": float(np.sqrt(np.mean(resid ** 2))),
        "log_t0_free_mean": float(np.mean(log_t0_list)),
        "log_t0_free_std": float(np.std(log_t0_list, ddof=1)) if len(log_t0_list) > 1 else 0.0,
        "kww_diag": kww_diag,
    }


def quantile_shift_spectrum(recs_by_T, field, T_ref=0.50, qs=(0.15, 0.25, 0.35, 0.50)):
    """Fractional-quantile shift E_g(T) - E_g(T_ref) for backward-compatible analysis JSON."""
    Ts = sorted(recs_by_T.keys())
    if T_ref not in recs_by_T:
        T_ref = min(Ts, key=lambda t: abs(t - T_ref))
    vals_by_T = {T: np.sort(np.array([r[field] for r in recs_by_T[T] if np.isfinite(r[field])])) for T in Ts}
    out_q = {}
    for q in qs:
        ref_val = float(np.quantile(vals_by_T[T_ref], q))
        out_q[f"{q:.2f}"] = {f"{T:.2f}": float(np.quantile(vals_by_T[T], q) - ref_val) for T in Ts}

    qgrid = np.linspace(0.08, 0.65, 60)
    Qmat = np.array([np.quantile(vals_by_T[T], qgrid) for T in Ts])
    iref = Ts.index(T_ref)
    shifts = np.mean(Qmat - Qmat[iref:iref + 1, :], axis=1)
    resid_rms = np.sqrt(np.mean((Qmat - shifts[:, None] - Qmat[iref:iref + 1, :]) ** 2, axis=1))
    slopes = []
    qref = Qmat[iref]
    qref_c = qref - np.mean(qref)
    for i in range(len(Ts)):
        qi = Qmat[i] - np.mean(Qmat[i])
        slopes.append(float(np.dot(qi, qref_c) / max(1e-12, np.dot(qref_c, qref_c))))

    shifts_se = {}
    rng = np.random.default_rng(42)
    for i, T in enumerate(Ts):
        if T == T_ref:
            shifts_se[f"{T:.2f}"] = 0.0
            continue
        seeds_T = sorted(set(r["seed"] for r in recs_by_T[T]))
        seeds_R = sorted(set(r["seed"] for r in recs_by_T[T_ref]))
        if len(seeds_T) < 2 or len(seeds_R) < 2:
            shifts_se[f"{T:.2f}"] = float("nan")
            continue
        boot = []
        by_sd_T = {sd: np.array([r[field] for r in recs_by_T[T] if r["seed"] == sd and np.isfinite(r[field])]) for sd in seeds_T}
        by_sd_R = {sd: np.array([r[field] for r in recs_by_T[T_ref] if r["seed"] == sd and np.isfinite(r[field])]) for sd in seeds_R}
        for _ in range(300):
            sT = rng.choice(seeds_T, size=len(seeds_T), replace=True)
            sR = rng.choice(seeds_R, size=len(seeds_R), replace=True)
            vT = np.concatenate([by_sd_T[s] for s in sT])
            vR = np.concatenate([by_sd_R[s] for s in sR])
            boot.append(float(np.mean(np.quantile(vT, qgrid) - np.quantile(vR, qgrid))))
        shifts_se[f"{T:.2f}"] = float(np.std(boot, ddof=1))

    return {
        "T_ref": T_ref,
        "shifts": {f"{T:.2f}": float(shifts[i]) for i, T in enumerate(Ts)},
        "shifts_se": shifts_se,
        "collapse_rms": {f"{T:.2f}": float(resid_rms[i]) for i, T in enumerate(Ts)},
        "shape_slope_vs_ref": {f"{T:.2f}": float(slopes[i]) for i, T in enumerate(Ts)},
        "quantile_shifts": out_q,
        "n_exc": {f"{T:.2f}": int(len(vals_by_T[T])) for T in Ts},
    }


def unnorm_shift_and_se(recs_by_T, cfg_counts, fn, T_ref=0.50, F_lo=4.0, F_hi=22.0, n_boot=500):
    """Unnormalized cumulative excitation-count shift F_T(x) averaged over F in [F_lo, F_hi]
    per 150 probed periodic Voronoi pairs, with seed-level bootstrap SE."""
    Ts = sorted(recs_by_T.keys())
    F_grid = np.linspace(F_lo, F_hi, 37)
    mat = {}
    for T in Ts:
        vals = np.sort(np.array([fn(r) for r in recs_by_T[T] if np.isfinite(fn(r))]))
        nc = cfg_counts[T]
        mat[T] = np.array([vals[min(len(vals) - 1, max(0, int(round(fc * nc)) - 1))] for fc in F_grid])
    ref = mat[T_ref]
    shifts = {f"{T:.2f}": float(np.mean(mat[T] - ref)) for T in Ts}
    rng = np.random.default_rng(42)
    ses = {}
    for T in Ts:
        if abs(T - T_ref) < 1e-9:
            ses[f"{T:.2f}"] = 0.0
            continue
        sT = sorted(set(r["seed"] for r in recs_by_T[T]))
        sR = sorted(set(r["seed"] for r in recs_by_T[T_ref]))
        dT = {sd: np.array([fn(r) for r in recs_by_T[T] if r["seed"] == sd and np.isfinite(fn(r))]) for sd in sT}
        dR = {sd: np.array([fn(r) for r in recs_by_T[T_ref] if r["seed"] == sd and np.isfinite(fn(r))]) for sd in sR}
        bs = []
        for _ in range(n_boot):
            pT = rng.choice(sT, len(sT), replace=True)
            pR = rng.choice(sR, len(sR), replace=True)
            vT = np.sort(np.concatenate([dT[x] for x in pT]))
            vR = np.sort(np.concatenate([dR[x] for x in pR]))
            mT = np.array([vT[min(len(vT) - 1, max(0, int(round(fc * len(pT))) - 1))] for fc in F_grid])
            mR = np.array([vR[min(len(vR) - 1, max(0, int(round(fc * len(pR))) - 1))] for fc in F_grid])
            bs.append(float(np.mean(mT - mR)))
        ses[f"{T:.2f}"] = float(np.std(bs, ddof=1))
    return shifts, ses


def global_power_law_fit(recs_by_T, cfg_counts, fn, T_ref=0.50, F_lo=4.0, F_hi=22.0):
    """Global simultaneous fit x_T(F) = E_g(T) + (F/A)^(1/(a+1)) on F in [F_lo, F_hi]."""
    Ts = sorted(recs_by_T.keys())
    F_grid = np.linspace(F_lo, F_hi, 37)
    X_obs = []
    for T in Ts:
        vals = np.sort(np.array([fn(r) for r in recs_by_T[T] if np.isfinite(fn(r))]))
        nc = cfg_counts[T]
        X_obs.append(np.array([vals[min(len(vals) - 1, max(0, int(round(fc * nc)) - 1))] for fc in F_grid]))
    X_obs = np.array(X_obs)

    def resid(p):
        logA, a = p[0], p[1]
        Egs = p[2:]
        pred = Egs[:, None] + np.exp((np.log(F_grid[None, :]) - logA) / (a + 1.0))
        return (pred - X_obs).ravel()

    p0 = [0.0, 1.5] + [float(X_obs[i, 0]) - 2.0 for i in range(len(Ts))]
    res = least_squares(resid, p0, bounds=([-20.0, 0.1] + [-20.0] * len(Ts), [20.0, 6.0] + [20.0] * len(Ts)))
    Egs = res.x[2:]
    iref = Ts.index(T_ref)
    return {
        "a": float(res.x[1]),
        "rms": float(np.sqrt(np.mean(res.fun ** 2))),
        "shifts": {f"{T:.2f}": float(Egs[i] - Egs[iref]) for i, T in enumerate(Ts)},
    }


def ols_2d(recs, ykey="log_nu_eff"):
    """2D OLS: y = b0 + b_dE * dE_f + b_T * T."""
    sub = [r for r in recs if np.isfinite(r[ykey])]
    X = np.column_stack([np.ones(len(sub)), [r["dE_f"] for r in sub], [r["T"] for r in sub]])
    y = np.array([r[ykey] for r in sub])
    b, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ b
    s2 = float(np.sum(res ** 2) / max(1, len(y) - 3))
    se = np.sqrt(np.maximum(0.0, np.diag(s2 * np.linalg.pinv(X.T @ X))))
    r2 = float(1.0 - np.sum(res ** 2) / max(1e-12, np.sum((y - np.mean(y)) ** 2)))
    return {
        "n": int(len(sub)),
        "b0": float(b[0]), "b0_se": float(se[0]),
        "b_dE": float(b[1]), "b_dE_se": float(se[1]),
        "b_T": float(b[2]), "b_T_se": float(se[2]),
        "sigma_res": float(np.sqrt(s2)), "R2": r2,
    }


def fit_eq_md_tts(md_dict):
    """KWW TTS (beta=0.52) and free-beta fits on equilibrium MD Q_avg(t)."""
    out = {}
    for k, v in sorted(md_dict.items(), key=lambda kv: float(kv[0]), reverse=True):
        t = np.array(v["times"])
        Q = np.array(v["Q_avg"])
        m = t >= 2.0
        tau_tts = float("nan")
        beta_free = float("nan")
        try:
            popt_fix, _ = curve_fit(lambda x, A, tau: A * np.exp(-(x / tau) ** 0.52),
                                    t[m], Q[m], p0=[0.65, max(20.0, t[-1])], maxfev=10000)
            tau_tts = float(popt_fix[1] * (-np.log(1.0 / (np.e * popt_fix[0]))) ** (1.0 / 0.52))
            popt_free, _ = curve_fit(lambda x, A, tau, b: A * np.exp(-(x / tau) ** b),
                                     t[m], Q[m], p0=[0.65, max(20.0, t[-1]), 0.55],
                                     bounds=([0.3, 1.0, 0.2], [1.0, 1e8, 1.5]), maxfev=10000)
            beta_free = float(popt_free[2])
        except Exception:
            pass
        out[k] = {
            "T": float(v["T"]),
            "tau_direct": float(v["tau_from_Qavg"]),
            "tau_tts_b052": tau_tts,
            "beta_free": beta_free,
            "Q_end": float(Q[-1]),
        }
    return out


def analyze_anharmonic_clean(anh_path, recs_by_T, cfg_counts):
    """Analyze native-T anharmonic cv=0 runs, properly selecting the primary production parameters
    (r_cage=0.80, R_active=4.5 on T=0.50 s0 e=17) and reporting full estimator + bootstrap spread.
    Retains raw kBC values solely as a 1D TST breakdown diagnostic (no recrossing-corrected shift)."""
    with open(anh_path) as f:
        anh = json.load(f)
    native = {}
    for r in anh:
        if r["cv_mode"] == 0 and abs(r["T_meas"] - r["T_par"]) < 1e-4 and r["r_cage"] > 0:
            if (r["tag"] == "N500_T0.50_s0" and r["eid"] == 17
                    and (abs(r["r_cage"] - 0.80) > 1e-4 or abs(r["R_active"] - 4.5) > 1e-4)):
                continue
            k = (r["tag"], r["eid"], round(r["T_meas"], 2))
            if k not in native:
                native[k] = r

    stats = {}
    for T in (0.60, 0.50, 0.40, 0.30):
        tk = f"{T:.2f}"
        sub = sorted([v for k, v in native.items() if k[2] == T], key=lambda x: x["dE_f"])
        ov_ok = [r for r in sub if r["ov_min"] >= 0.12]
        v_ov = np.array([r["delta_F_anh"] for r in ov_ok])
        v_all = np.array([r["delta_F_anh"] for r in sub])
        v_t45 = v_ov[np.abs(v_ov) < 4.5]
        v_t35 = v_ov[np.abs(v_ov) < 3.5]
        kbc = [float(r["kappa_bc"]) for r in ov_ok if np.isfinite(r["kappa_bc"])]
        stats[tk] = {
            "n_total": int(len(sub)),
            "n": int(len(v_ov)),
            "cage_hits_mean": float(np.mean([r["cage_hits_mean"] for r in ov_ok])),
            "all10_mean": float(np.mean(v_all)),
            "all10_se": float(np.std(v_all, ddof=1) / np.sqrt(len(v_all))),
            "all10_median": float(np.median(v_all)),
            "mean": float(np.mean(v_ov)),
            "se": float(np.std(v_ov, ddof=1) / np.sqrt(len(v_ov))),
            "median": float(np.median(v_ov)),
            "trim45_n": int(len(v_t45)),
            "trim45_mean": float(np.mean(v_t45)),
            "trim45_se": float(np.std(v_t45, ddof=1) / np.sqrt(len(v_t45))),
            "trim45_med": float(np.median(v_t45)),
            "trim_n": int(len(v_t35)),
            "trim_mean": float(np.mean(v_t35)),
            "trim_se": float(np.std(v_t35, ddof=1) / np.sqrt(len(v_t35))),
            "trim_med": float(np.median(v_t35)),
            "kBC_vals": kbc,
        }

    # Bootstrap CIs and barrier-window sensitivity for T=0.30 minus T=0.50
    v30 = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == 0.30 and v["ov_min"] >= 0.12])
    v50 = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == 0.50 and v["ov_min"] >= 0.12])
    v50_all = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == 0.50])
    v30_t35 = v30[np.abs(v30) < 3.5]
    v50_t35 = v50[np.abs(v50) < 3.5]

    rng = np.random.default_rng(12345)
    B = 20000
    b_mean = np.mean(rng.choice(v30, (B, len(v30)), replace=True), axis=1) - np.mean(rng.choice(v50, (B, len(v50)), replace=True), axis=1)
    b_med = np.median(rng.choice(v30, (B, len(v30)), replace=True), axis=1) - np.median(rng.choice(v50, (B, len(v50)), replace=True), axis=1)
    b_med10 = np.median(rng.choice(v30, (B, len(v30)), replace=True), axis=1) - np.median(rng.choice(v50_all, (B, len(v50_all)), replace=True), axis=1)

    # Energy-window restriction matching F in [4, 22]
    win_vals = {}
    for T in (0.50, 0.30):
        es = np.sort([r["dE_f"] for r in recs_by_T[T]])
        nc = cfg_counts[T]
        elo, ehi = float(es[int(round(4 * nc)) - 1]), float(es[int(round(22 * nc)) - 1])
        sub_w = [v["delta_F_anh"] for k, v in native.items() if k[2] == T and v["ov_min"] >= 0.12 and elo <= v["dE_f"] <= ehi]
        win_vals[T] = (elo, ehi, np.array(sub_w))

    est = {
        "mean_ov012_n9_9": {
            "diff": float(np.mean(v30) - np.mean(v50)),
            "se": float(np.hypot(np.std(v30, ddof=1) / np.sqrt(len(v30)), np.std(v50, ddof=1) / np.sqrt(len(v50)))),
            "boot_ci68": [float(x) for x in np.percentile(b_mean, [16, 84])],
            "boot_ci90": [float(x) for x in np.percentile(b_mean, [5, 95])],
        },
        "median_ov012_n9_9": {
            "diff": float(np.median(v30) - np.median(v50)),
            "boot_se": float(np.std(b_med, ddof=1)),
            "boot_ci68": [float(x) for x in np.percentile(b_med, [16, 84])],
            "boot_ci90": [float(x) for x in np.percentile(b_med, [5, 95])],
        },
        "mean_incl_ov0119_n9_10": {
            "diff": float(np.mean(v30) - np.mean(v50_all)),
            "se": float(np.hypot(np.std(v30, ddof=1) / np.sqrt(len(v30)), np.std(v50_all, ddof=1) / np.sqrt(len(v50_all)))),
        },
        "median_incl_ov0119_n9_10": {
            "diff": float(np.median(v30) - np.median(v50_all)),
            "boot_se": float(np.std(b_med10, ddof=1)),
            "boot_ci68": [float(x) for x in np.percentile(b_med10, [16, 84])],
        },
        "trim35_mean_n9_8": {
            "diff": float(np.mean(v30_t35) - np.mean(v50_t35)),
            "se": float(np.hypot(np.std(v30_t35, ddof=1) / np.sqrt(len(v30_t35)), np.std(v50_t35, ddof=1) / np.sqrt(len(v50_t35)))),
        },
        "trim35_median_n9_8": {
            "diff": float(np.median(v30_t35) - np.median(v50_t35)),
        },
        "F4_22_energy_window": {
            "T050_range": [win_vals[0.50][0], win_vals[0.50][1]],
            "T030_range": [win_vals[0.30][0], win_vals[0.30][1]],
            "n_030": int(len(win_vals[0.30][2])),
            "n_050": int(len(win_vals[0.50][2])),
            "mean_diff": float(np.mean(win_vals[0.30][2]) - np.mean(win_vals[0.50][2])),
            "se": float(np.hypot(np.std(win_vals[0.30][2], ddof=1) / np.sqrt(len(win_vals[0.30][2])),
                                 np.std(win_vals[0.50][2], ddof=1) / np.sqrt(len(win_vals[0.50][2])))),
            "median_diff": float(np.median(win_vals[0.30][2]) - np.median(win_vals[0.50][2])),
        },
    }
    return stats, est


def _rmse_slope(pred_dict, tgt_dict, T_list=LIT_T_LIST, T_ref=0.50):
    p = np.array([pred_dict[f"{t:.2f}"] for t in T_list])
    y = np.array([tgt_dict[f"{t:.2f}"] for t in T_list])
    diff = p - y
    m6 = np.array([abs(t - T_ref) > 1e-6 for t in T_list])
    return {
        "rmse_n7": float(np.sqrt(np.mean(diff ** 2))),
        "rmse_n6": float(np.sqrt(np.mean(diff[m6] ** 2))),
        "slope": float(np.dot(p, y) / max(1e-12, np.dot(y, y))),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=500)
    ap.add_argument("--exc_file", type=str, default="")
    ap.add_argument("--md_file", type=str, default="")
    ap.add_argument("--reheat_file", type=str, default="")
    ap.add_argument("--anh_file", type=str, default="")
    ap.add_argument("--T_ref", type=float, default=0.50)
    ap.add_argument("--out", type=str, default="analysis_N500_clean.json")
    ap.add_argument("--master_out", type=str, default="master_metrics_N500.json")
    args = ap.parse_args()

    out = {"N": args.N, "T_ref": args.T_ref}
    md_path = args.md_file or os.path.join(DATA_DIR, f"md_eq_N{args.N}.json")
    reh_path = args.reheat_file or os.path.join(DATA_DIR, f"reheat_N{args.N}.json")
    exc_path = args.exc_file or os.path.join(DATA_DIR, f"excitations_N{args.N}_clean.json")
    if not os.path.exists(exc_path):
        exc_path = os.path.join(DATA_DIR, f"excitations_N{args.N}.json")
    anh_path = args.anh_file or os.path.join(DATA_DIR, f"anh_N{args.N}_cv0_clean.json")

    reh = None
    log_t0_rh = None
    if os.path.exists(reh_path):
        reh = fit_reheating(reh_path, T_ref=args.T_ref)
        reh_half = fit_reheating(reh_path, use_half=True, T_ref=args.T_ref)
        out["reheat"] = reh
        out["reheat_half"] = {
            "shared_log_t0": reh_half["shared_log_t0"],
            "shared_E_a": reh_half["shared_E_a"],
            "dEa_vs_ref": reh_half["dEa_vs_ref"],
            "dEa_vs_ref_se": reh_half["dEa_vs_ref_se"],
        }
        log_t0_rh = reh["shared_log_t0"]
        print(f"=== Reheating N={args.N}: shared log_t0 = {log_t0_rh:.3f} ± {reh['shared_log_t0_se']:.3f} (t0={np.exp(log_t0_rh):.3e}) ===")
        for k, v in sorted(reh["shared_E_a"].items(), reverse=True):
            pf = reh["per_T"][k]
            print(f"  T={k}: Ea={v['E_a']:.3f}±{v['E_a_se']:.3f} dEa={reh['dEa_vs_ref'][k]:+.3f}±{reh['dEa_vs_ref_se'][k]:.3f} "
                  f"(free Ea={pf['E_a_free']:.3f} log_t0={pf['log_t0_free']:.2f})")

    md_tts = {}
    if os.path.exists(md_path):
        with open(md_path) as f:
            md = json.load(f)
        md_tts = fit_eq_md_tts(md)
        out["md_eq"] = {}
        out["md_eq_tts"] = md_tts
        for k, v in sorted(md.items(), key=lambda kv: float(kv[0]), reverse=True):
            T = v["T"]
            tau = v["tau_from_Qavg"]
            ea_eq = float(T * (np.log(tau) - log_t0_rh)) if (log_t0_rh is not None and np.isfinite(tau) and tau > 0) else float("nan")
            out["md_eq"][k] = {"T": T, "tau": tau, "tau_log_se": v["tau_log_se"], "E_a_eq": ea_eq, "n_rel": v["n_relaxed"], "n_seeds": v["n_seeds"]}

    if not os.path.exists(exc_path):
        raise FileNotFoundError(exc_path)

    with open(exc_path) as f:
        exc_data = json.load(f)
    recs = exc_data["records"]
    sums = exc_data["summaries"]
    recs_by_T, cfg_counts = {}, {}
    for s in sums:
        cfg_counts[s["T"]] = cfg_counts.get(s["T"], 0) + 1
    for r in recs:
        recs_by_T.setdefault(r["T"], []).append(r)
    Ts = sorted(recs_by_T.keys())
    T_ref_use = min(Ts, key=lambda t: abs(t - args.T_ref))
    log_nu_ref = float(np.median([r["log_nu_eff"] for r in recs_by_T[T_ref_use]]))
    log_nu_loc_ref = float(np.median([r["log_nu_loc"] for r in recs_by_T[T_ref_use] if np.isfinite(r["log_nu_loc"])]))
    if log_t0_rh is None:
        log_t0_rh = -log_nu_ref

    for r in recs:
        r["dF_harm_t0"] = r["dE_f"] - r["T"] * (r["log_nu_eff"] + log_t0_rh)
        r["dF_harm_aligned"] = r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref)
        r["dF_harm_loc"] = (r["dE_f"] - r["T"] * (r["log_nu_loc"] + log_t0_rh)) if np.isfinite(r["log_nu_loc"]) else float("nan")

    ent_stats = {}
    for T in sorted(Ts, reverse=True):
        sub = recs_by_T[T]
        dEs = np.array([r["dE_f"] for r in sub])
        lns = np.array([r["log_nu_eff"] for r in sub])
        lns_loc = np.array([r["log_nu_loc"] for r in sub if np.isfinite(r["log_nu_loc"])])
        dbe = np.array([r["db_err"] for r in sub if np.isfinite(r["db_err"])])
        slope_mn, _ = np.polyfit(dEs, lns, 1)
        r_mn, p_mn = pearsonr(dEs, lns)
        low_m = dEs <= np.median(dEs)
        ent_stats[f"{T:.2f}"] = {
            "n": len(sub), "n_loc": int(len(lns_loc)),
            "dE_med": float(np.median(dEs)),
            "log_nu_mean": float(np.mean(lns)),
            "log_nu_se": float(np.std(lns, ddof=1) / np.sqrt(len(lns))),
            "log_nu_std": float(np.std(lns, ddof=1)),
            "log_nu_med": float(np.median(lns)),
            "log_nu_low_mean": float(np.mean(lns[low_m])),
            "log_nu_loc_mean": float(np.mean(lns_loc)) if len(lns_loc) else float("nan"),
            "log_nu_loc_se": float(np.std(lns_loc, ddof=1) / np.sqrt(len(lns_loc))) if len(lns_loc) > 1 else float("nan"),
            "log_nu_loc_med": float(np.median(lns_loc)) if len(lns_loc) else float("nan"),
            "dS_vib_t0_mean": float(np.mean(lns) + log_t0_rh),
            "alpha_MN": float(slope_mn), "r_MN": float(r_mn), "p_MN": float(p_mn),
            "db_err_max": float(np.max(dbe)) if len(dbe) else float("nan"),
            "db_err_med": float(np.median(dbe)) if len(dbe) else float("nan"),
            "n_string_frac": float(np.mean([r["n_p"] >= 1 for r in sub])),
            "V_pr_med": float(np.median([r["V_pr"] for r in sub])),
            "lam_min_IS_med": float(np.median([s["lam_min0"] for s in sums if abs(s["T"] - T) < 1e-6])),
        }

    out["entropy_stats"] = ent_stats
    out["log_nu_ref"] = log_nu_ref
    out["bare_spectrum"] = quantile_shift_spectrum(recs_by_T, "dE_f", T_ref_use)
    out["harm_t0_spectrum"] = quantile_shift_spectrum(recs_by_T, "dF_harm_t0", T_ref_use)
    out["harm_aligned_spectrum"] = quantile_shift_spectrum(recs_by_T, "dF_harm_aligned", T_ref_use)
    out["harm_loc_spectrum"] = quantile_shift_spectrum(recs_by_T, "dF_harm_loc", T_ref_use)

    # --- Unnormalized cumulative spectrum shifts (primary method matching Ji et al. 2025) ---
    bare_sh, bare_se = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"], T_ref_use)
    hal_sh, hal_se = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref), T_ref_use)
    ht1_sh, ht1_se = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * r["log_nu_eff"], T_ref_use)
    hrh_sh, hrh_se = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + log_t0_rh), T_ref_use)
    hlit_sh, hlit_se = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT), T_ref_use)
    hloc_al_sh, hloc_al_se = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: (r["dE_f"] - r["T"] * (r["log_nu_loc"] - log_nu_loc_ref)) if np.isfinite(r["log_nu_loc"]) else np.nan, T_ref_use)
    hloc_lit_sh, hloc_lit_se = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: (r["dE_f"] - r["T"] * (r["log_nu_loc"] + LOG_T0_LIT)) if np.isfinite(r["log_nu_loc"]) else np.nan, T_ref_use)

    # Literature activation-energy change converted to each common prefactor t0:
    # E_a(T; t0_new) - E_a(T_ref; t0_new) = [E_a(T; t0_lit) - E_a(T_ref; t0_lit)] + (T - T_ref)*(log_t0_lit - log_t0_new)
    lit_t0lit = {f"{t:.2f}": float(LIT_DEA_T0LIT[t]) for t in LIT_T_LIST}
    lit_t0ref = {f"{t:.2f}": float(LIT_DEA_T0LIT[t] + (t - T_ref_use) * (LOG_T0_LIT + log_nu_ref)) for t in LIT_T_LIST}
    lit_t0rh = {f"{t:.2f}": float(LIT_DEA_T0LIT[t] + (t - T_ref_use) * (LOG_T0_LIT - log_t0_rh)) for t in LIT_T_LIST}
    diff_harm_minus_lit = {f"{t:.2f}": float(hlit_sh[f"{t:.2f}"] - lit_t0lit[f"{t:.2f}"]) for t in LIT_T_LIST}

    # Anharmonic stats & same-t0 combinations
    dF_anh_stats, anh_est = ({}, {})
    if os.path.exists(anh_path):
        dF_anh_stats, anh_est = analyze_anharmonic_clean(anh_path, recs_by_T, cfg_counts)

    anh_t0lit_mean, anh_t0lit_med = {}, {}
    anh_t0ref_mean, anh_t0ref_med = {}, {}
    anh_t0rh_mean, anh_t0rh_med = {}, {}
    anh_tot_se = {}
    if dF_anh_stats and "0.50" in dF_anh_stats:
        m50 = dF_anh_stats["0.50"]["trim45_mean"]
        se50 = dF_anh_stats["0.50"]["trim45_se"]
        med50 = dF_anh_stats["0.50"]["median"]
        for tk, st in dF_anh_stats.items():
            dm = st["trim45_mean"] - m50
            dmed = st["median"] - med50
            se_d = float(np.hypot(st["trim45_se"], se50)) if tk != "0.50" else 0.0
            anh_t0lit_mean[tk] = float(hlit_sh[tk] + dm)
            anh_t0lit_med[tk] = float(hlit_sh[tk] + dmed)
            anh_t0ref_mean[tk] = float(hal_sh[tk] + dm)
            anh_t0ref_med[tk] = float(hal_sh[tk] + dmed)
            anh_t0rh_mean[tk] = float(hrh_sh[tk] + dm)
            anh_t0rh_med[tk] = float(hrh_sh[tk] + dmed)
            anh_tot_se[tk] = float(np.hypot(hlit_se[tk], se_d)) if tk != "0.50" else 0.0

    # Exact 3-term decomposition of the T=0.50 -> 0.30 harmonic shortfall (strictly t0-invariant)
    # Plus paired seed-bootstrap SE for harm(t0_ref)-bare and harm(t0_lit)-bare (cancels bare seed noise!)
    def _paired_diff_se(recs_in, F_lo=4.0, F_hi=22.0, n_boot=1000):
        bT = {}
        for r in recs_in:
            t_r = round(r["T"], 2)
            if t_r in (0.50, 0.30):
                bT.setdefault(t_r, []).append(r)
        if 0.50 not in bT or 0.30 not in bT:
            return {}
        lr = float(np.median([r["log_nu_eff"] for r in bT[0.50]]))
        fg = np.linspace(F_lo, F_hi, 37)
        s50 = sorted(set(r["seed"] for r in bT[0.50]))
        s30 = sorted(set(r["seed"] for r in bT[0.30]))
        d50 = {sd: [r for r in bT[0.50] if r["seed"] == sd] for sd in s50}
        d30 = {sd: [r for r in bT[0.30] if r["seed"] == sd] for sd in s30}

        def _ev(r50, n50, r30, n30):
            def _sh(fn):
                v50 = np.sort([fn(r) for r in r50])
                v30 = np.sort([fn(r) for r in r30])
                m50 = np.array([v50[min(len(v50) - 1, max(0, int(round(fc * n50)) - 1))] for fc in fg])
                m30 = np.array([v30[min(len(v30) - 1, max(0, int(round(fc * n30)) - 1))] for fc in fg])
                return float(np.mean(m30 - m50))
            b = _sh(lambda r: r["dE_f"])
            hr = _sh(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - lr))
            hl = _sh(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT))
            return hr - b, hl - b

        pt = _ev(bT[0.50], len(s50), bT[0.30], len(s30))
        rng_p = np.random.default_rng(2026)
        bs = np.array([_ev([r for x in p50 for r in d50[x]], len(p50),
                           [r for x in p30 for r in d30[x]], len(p30))
                       for p50, p30 in ((rng_p.choice(s50, len(s50), replace=True),
                                         rng_p.choice(s30, len(s30), replace=True)) for _ in range(n_boot))])
        se = np.std(bs, axis=0, ddof=1)
        return {
            "log_nu_ref_050": lr,
            "harm_ref_minus_bare": float(pt[0]), "harm_ref_minus_bare_se": float(se[0]),
            "harm_lit_minus_bare": float(pt[1]), "harm_lit_minus_bare_se": float(se[1]),
        }

    paired_n500 = _paired_diff_se(recs, 4.0, 22.0)
    paired_n1000 = {}
    n1k_p1 = os.path.join(DATA_DIR, "excitations_N1000.json")
    n1k_p2 = os.path.join(DATA_DIR, "excitations_N1000_t050_t030.json")
    if os.path.exists(n1k_p1) and os.path.exists(n1k_p2):
        paired_n1000 = _paired_diff_se(json.load(open(n1k_p1))["records"] + json.load(open(n1k_p2))["records"], 2.0, 12.0)

    decomp = {
        "total_harm_minus_lit": float(hlit_sh["0.30"] - lit_t0lit["0.30"]),
        "N500_vs_N2000_bare": float(bare_sh["0.30"] - lit_t0lit["0.30"]),
        "intrinsic_dSvib_variation": float(hal_sh["0.30"] - bare_sh["0.30"]),
        "prefactor_entropy_gap": float((0.30 - 0.50) * (-LOG_T0_LIT - log_nu_ref)),
        "prefactor_gap_kB": float(-(LOG_T0_LIT + log_nu_ref)),
        "paired_N500": paired_n500,
        "paired_N1000_pooled": paired_n1000,
    }

    # Sensitivity to published t0_lit = (2.7 ± 1.3)e-5 * tau_on (tau_on in [18.9, 19.8])
    t0_sens = {}
    for lbl, val in [
        ("nominal_tau18.9", 2.7e-5 * 18.9),
        ("nominal_tau19.8", 2.7e-5 * 19.8),
        ("low_1.4e-5_tau18.9", 1.4e-5 * 18.9),
        ("high_4.0e-5_tau19.8", 4.0e-5 * 19.8),
    ]:
        lt0 = float(np.log(val))
        h30 = float(hal_sh["0.30"] + 0.20 * (lt0 + log_nu_ref))
        lit30_ref = float(4.9 - 0.20 * (lt0 + log_nu_ref))
        t0_sens[lbl] = {"log_t0": lt0, "harm_030_at_t0": h30, "diff_vs_4.9": float(h30 - 4.9), "lit_030_at_t0ref": lit30_ref}

    # Meyer-Neldel 2D OLS across clean, all N=500, and N=1000
    ols_dict = {
        "N500_clean_full": ols_2d(recs, "log_nu_eff"),
        "N500_clean_loc": ols_2d(recs, "log_nu_loc"),
    }
    all_n500_path = os.path.join(DATA_DIR, f"excitations_N{args.N}.json")
    if os.path.exists(all_n500_path):
        all_recs = json.load(open(all_n500_path))["records"]
        ols_dict["N500_all_full"] = ols_2d(all_recs, "log_nu_eff")
        ols_dict["N500_all_loc"] = ols_2d(all_recs, "log_nu_loc")
    n1k_path = os.path.join(DATA_DIR, "excitations_N1000.json")
    if os.path.exists(n1k_path):
        recs1k = json.load(open(n1k_path))["records"]
        ols_dict["N1000_full"] = ols_2d(recs1k, "log_nu_eff")
        ols_dict["N1000_loc"] = ols_2d(recs1k, "log_nu_loc")

    # Equilibrium MD TTS t0-invariant check (T = 0.70, 0.60, 0.54, 0.50)
    eq_inv = {}
    if md_tts and "0.50" in md_tts:
        t50_tts = md_tts["0.50"]["tau_tts_b052"]
        ea50_lit = 0.50 * (np.log(t50_tts) - LOG_T0_LIT)
        for tk in ("0.70", "0.60", "0.54", "0.50"):
            if tk in md_tts and np.isfinite(md_tts[tk]["tau_tts_b052"]):
                T = float(tk)
                tau = md_tts[tk]["tau_tts_b052"]
                tlt = float(T * np.log(tau))
                dEa_lit = float(T * (np.log(tau) - LOG_T0_LIT) - ea50_lit)
                eq_inv[tk] = {
                    "tau_tts": float(tau),
                    "T_ln_tau": tlt,
                    "T_ln_tau_minus_dEg_harm_t0_1": float(tlt - ht1_sh[tk]),
                    "dEa_eq_t0lit": dEa_lit,
                    "dEg_harm_t0lit": float(hlit_sh[tk]),
                    "diff_harm_minus_eq": float(hlit_sh[tk] - dEa_lit),
                }

    # Window & global power-law robustness
    win_rob = {}
    for lo, hi in ((2.0, 12.0), (4.0, 22.0), (8.0, 30.0)):
        key = f"F_{int(lo)}_{int(hi)}"
        b_w, _ = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"], T_ref_use, lo, hi, n_boot=50)
        hr_w, _ = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref), T_ref_use, lo, hi, n_boot=50)
        hl_w, _ = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT), T_ref_use, lo, hi, n_boot=50)
        win_rob[key] = {"bare_030": b_w["0.30"], "harm_t0ref_030": hr_w["0.30"], "harm_t0lit_030": hl_w["0.30"]}
    pl_rob = {
        "bare": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"], T_ref_use),
        "harm_t0ref": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref), T_ref_use),
        "harm_t0rh": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + log_t0_rh), T_ref_use),
        "harm_t0lit": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT), T_ref_use),
    }

    dEa_reh = reh["dEa_vs_ref"] if reh else {}
    dEa_reh_se = reh["dEa_vs_ref_se"] if reh else {}

    master = {
        "T_ref": T_ref_use,
        "log_nu_ref": log_nu_ref,
        "nu_ref": float(np.exp(log_nu_ref)),
        "t0_ref": float(np.exp(-log_nu_ref)),
        "log_t0_rh": log_t0_rh,
        "log_t0_lit": LOG_T0_LIT,
        "bare_shifts": bare_sh,
        "bare_se": bare_se,
        "harm_al_shifts": hal_sh,
        "harm_al_se": hal_se,
        "harm_t0_1_shifts": ht1_sh,
        "harm_t0rh_shifts": hrh_sh,
        "harm_t0rh_se": hrh_se,
        "harm_t0lit_shifts": hlit_sh,
        "harm_t0lit_se": hlit_se,
        "harm_loc_al_shifts": hloc_al_sh,
        "harm_loc_al_se": hloc_al_se,
        "harm_loc_t0lit_shifts": hloc_lit_sh,
        "harm_loc_t0lit_se": hloc_lit_se,
        "dEa_reh_N500": dEa_reh,
        "dEa_reh_N500_se": dEa_reh_se,
        "same_t0_comparison": {
            "at_t0_lit": {
                "log_t0": LOG_T0_LIT,
                "lit_Ea_shifts": lit_t0lit,
                "harm_shifts": hlit_sh,
                "harm_se": hlit_se,
                "anh_mean_shifts": anh_t0lit_mean,
                "anh_med_shifts": anh_t0lit_med,
                "anh_tot_se": anh_tot_se,
                "bare_vs_lit_metrics": _rmse_slope(bare_sh, lit_t0lit),
                "harm_vs_lit_metrics": _rmse_slope(hlit_sh, lit_t0lit),
            },
            "at_t0_ref": {
                "log_t0": float(-log_nu_ref),
                "t0": float(np.exp(-log_nu_ref)),
                "lit_Ea_converted": lit_t0ref,
                "harm_shifts": hal_sh,
                "harm_se": hal_se,
                "anh_mean_shifts": anh_t0ref_mean,
                "anh_med_shifts": anh_t0ref_med,
                "anh_tot_se": anh_tot_se,
                "harm_vs_lit_metrics": _rmse_slope(hal_sh, lit_t0ref),
            },
            "at_t0_rh": {
                "log_t0": log_t0_rh,
                "dEa_reh": dEa_reh,
                "dEa_reh_se": dEa_reh_se,
                "lit_Ea_converted": lit_t0rh,
                "harm_shifts": hrh_sh,
                "harm_se": hrh_se,
                "anh_mean_shifts": anh_t0rh_mean,
                "anh_med_shifts": anh_t0rh_med,
                "anh_tot_se": anh_tot_se,
                "harm_vs_reh_metrics": _rmse_slope(hrh_sh, dEa_reh) if dEa_reh else {},
                "harm_vs_lit_metrics": _rmse_slope(hrh_sh, lit_t0rh),
                "reheat_kww_diag": reh["kww_diag"] if reh else [],
            },
            "t0_invariant_diff_harm_minus_lit": diff_harm_minus_lit,
        },
        "shortfall_decomposition_030_050": decomp,
        "t0_lit_sensitivity": t0_sens,
        "dF_anh_stats": dF_anh_stats,
        "anharmonic_estimators_030_050": anh_est,
        "ols_meyer_neldel": ols_dict,
        "eq_md_tts_invariance": eq_inv,
        "window_robustness": win_rob,
        "power_law_robustness": pl_rob,
    }

    # Print same-t0 verification summary
    print("\n=== SAME-t0 COMPARISON (ref T=0.50, unnormalized F_T in [4,22]) ===")
    print(f"{'T':>5} | {'bare':>11} | {'lit(t0_lit)':>11} {'harm(t0_lit)':>12} | {'lit(t0_ref)':>11} {'harm(t0_ref)':>12} | {'harm-lit':>8} | {'reh(t0_rh)':>10} {'harm(t0_rh)':>11}")
    for T in sorted(Ts, reverse=True):
        tk = f"{T:.2f}"
        l_lit = lit_t0lit.get(tk, float("nan"))
        l_ref = lit_t0ref.get(tk, float("nan"))
        df_hl = diff_harm_minus_lit.get(tk, float("nan"))
        rh_v = dEa_reh.get(tk, float("nan"))
        print(f"{T:5.2f} | {bare_sh[tk]:+5.2f}±{bare_se[tk]:.2f} | {l_lit:+11.2f} {hlit_sh[tk]:+6.2f}±{hlit_se[tk]:.2f} | "
              f"{l_ref:+11.2f} {hal_sh[tk]:+6.2f}±{hal_se[tk]:.2f} | {df_hl:+8.2f} | {rh_v:+10.2f} {hrh_sh[tk]:+5.2f}±{hrh_se[tk]:.2f}")
    print(f"\nShortfall decomposition (0.30 vs 0.50, t0-invariant): total={decomp['total_harm_minus_lit']:+.3f} "
          f"= bare_N500_vs_N2000({decomp['N500_vs_N2000_bare']:+.3f}) + intrinsic_dSvib({decomp['intrinsic_dSvib_variation']:+.3f}) "
          f"+ prefactor_gap({decomp['prefactor_entropy_gap']:+.3f})")
    if anh_t0lit_mean:
        print(f"Anharmonic TST at T=0.30 (vs T=0.50):")
        print(f"  @ t0_lit: mean={anh_t0lit_mean['0.30']:+.2f}±{anh_tot_se['0.30']:.2f}, med={anh_t0lit_med['0.30']:+.2f} (vs lit +4.90)")
        print(f"  @ t0_ref: mean={anh_t0ref_mean['0.30']:+.2f}±{anh_tot_se['0.30']:.2f}, med={anh_t0ref_med['0.30']:+.2f} (vs lit {lit_t0ref['0.30']:+.2f})")
        print(f"  @ t0_rh : mean={anh_t0rh_mean['0.30']:+.2f}±{anh_tot_se['0.30']:.2f}, med={anh_t0rh_med['0.30']:+.2f} (vs melting-front reh {dEa_reh.get('0.30', float('nan')):+.2f})")

    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    master_path = os.path.join(DATA_DIR, args.master_out)
    with open(master_path, "w") as f:
        json.dump(master, f, indent=2)
    print(f"\nSaved {out_path} and {master_path}")


if __name__ == "__main__":
    main()
