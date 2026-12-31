"""Stage 4: Quantitative comparison of bare Delta E, harmonic TST Delta F_harm(T; t0),
and anharmonic finite-T free-energy barriers Delta F_anh(T; t0) against independently
measured relaxation-based activation-energy changes Delta E_a(T; t0) restricted to
T >= 0.40 (where relaxation times are actually measured or TTS-extrapolated in
Ciamarra et al. 2024 / Ji et al. 2025; T=0.35 and 0.30 have no measured tau and are
reported strictly as untested low-T spectrum predictions).

Evaluates both prefactor regimes explicitly:
  - Regime A (M = 1, direct single-excitation rate 1/tau = Gamma_g exp(-E0/T) with no
    T-independent multiplicity factor), evaluated at matched t0_lit and equivalently at
    matched t0_ref = 1/nu_ref (identical t0-invariant residuals and RMSE).
  - Regime B (T-independent multiplicity factor M = (nu_ref * t0_lit)^-1 ~ 3.0e3, i.e.
    ln M = 8.01, relating 1/tau = M * Gamma_g exp(-E0/T), so only the (T, dE)-variation
    of vibrational entropy and anharmonicity enters the shift).
  - A completely t0-free test via Delta Y(T) = [T ln(tau(T) Gamma_g(T))]_{0.50}^T = -(T-0.50) ln M.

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

# Independently measured relaxation-based Delta E_a^lit(T) = E_a(T) - E_a(0.50)
# digitized from vector PDF arXiv:2405.00788 Fig. 1(d) (FF1_new.pdf) and verified to <=0.001
# against arXiv:2302.05150 Fig. 2(b) (Fig_Prediction_one_max.pdf) and arXiv:2603.05209 Fig. 2.
# Relaxation-based values exist ONLY for T >= 0.40 (direct MD down to T=0.45; TTS at T=0.43, 0.40).
# T=0.35 and T=0.30 are NOT in Fig. 1(d) and have no measured relaxation time (out of reach).
LIT_T_SUPER = [0.60, 0.54, 0.50, 0.45, 0.40]          # Primary supercooled range T in [0.40, 0.60]
LIT_T_PANEL_D = [0.70, 0.60, 0.54, 0.50, 0.45, 0.40]  # All 6 overlapping points of Fig. 1(d)
LIT_DEA_PANEL_D = {
    0.70: -2.243,  # direct tau(T); 2302 Fig. 2b: -2.243 ± 0.371
    0.60: -1.689,  # direct tau(T); 2302 Fig. 2b: -1.688 ± 0.318
    0.54: -0.846,  # direct tau(T)
    0.50:  0.000,  # reference T_ref = 0.50
    0.45: +0.935,  # direct tau(T); 2302 Fig. 2b: +0.936 ± 0.239
    0.40: +2.121,  # TTS tau(T);    2302 Fig. 2b: +2.122 ± 0.212
}
LIT_DEA_PANEL_D_ERR = {0.70: 0.371, 0.60: 0.318, 0.50: 0.265, 0.45: 0.239, 0.40: 0.212}

# Cross-check: Delta E_a computed directly from arXiv:2302.05150 Fig. 2(a) tau(T)/tau_on
# with the caption prefactor t0/tau_on = 2.7e-5 (ln t0_lit = -7.58 for tau_on = 18.9):
LIT_DEA_TAU_PANEL_A = {0.70: -2.044, 0.60: -1.589, 0.50: 0.000, 0.45: +0.884, 0.40: +2.020}

# Bare T=0 ASEER excitation-spectrum shift E_g(T) - E_g(0.50) from arXiv:2405.00788 Fig. 1(c,d)
# (N=2000). Used ONLY as a bare-to-bare finite-size benchmark, NEVER as measured E_a(T)!
LIT_DEG_ASEER_BARE = {
    0.70: -2.137, 0.60: -1.533, 0.54: -0.603, 0.50: 0.000,
    0.45: +1.240, 0.40: +2.287, 0.35: +3.661, 0.30: +4.858,
}

LOG_T0_LIT = -7.58         # t0_lit = 2.7e-5 * tau_on with tau_on = tau_alpha(0.70) ~ 18.9 (arXiv:2302.05150)
LOG_T0_LIT_REVIEW = -6.57  # t0 ~ 2.4e-3 * t_vib / ln(t0/tau_on) ~ -9.51 matching Fig. 1(d) & arXiv:2603.05209


def fit_reheating(reheat_path, t_min_par=None, t_min_prime=None, t_max_prime=None, use_half=False, T_ref=0.50):
    """Fit tau(T_par -> T') = t_0 * exp(E_a(T_par) / T') both with free t_0(T) and shared global t_0,
    including full joint-fit covariance SEs for E_a(T) - E_a(T_ref) and KWW beta_reh diagnostics."""
    with open(reheat_path) as f:
        rows = json.load(f)
    key = "tau_half_Qavg" if use_half else "tau_1e_Qavg"
    valid = [r for r in rows if np.isfinite(r[key]) and r[key] > 0]
    if t_min_par is not None:
        valid = [r for r in valid if r["T_par"] >= t_min_par - 1e-9]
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
        if t_min_par is not None and r["T_par"] < t_min_par - 1e-9:
            continue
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


def analyze_anharmonic_clean(anh_path, recs_by_T, cfg_counts, extra_anh_paths=()):
    """Analyze native-T anharmonic cv=0 runs, preserving primary production parameters
    (r_cage=0.80, R_active=4.5 on T=0.50 s0 e=17) and optionally merging T=0.45 check data.
    Reports full estimator + bootstrap spread for every available T vs T=0.50.
    Retains raw kBC values solely as a 1D TST breakdown diagnostic (no recrossing-corrected shift)."""
    with open(anh_path) as f:
        anh = json.load(f)
    for ep in extra_anh_paths:
        if ep and os.path.exists(ep):
            with open(ep) as f:
                anh.extend(json.load(f))
    native = {}
    for r in anh:
        if r["cv_mode"] == 0 and abs(r["T_meas"] - r["T_par"]) < 1e-4 and r["r_cage"] > 0:
            if (r["tag"] == "N500_T0.50_s0" and r["eid"] == 17
                    and (abs(r["r_cage"] - 0.80) > 1e-4 or abs(r["R_active"] - 4.5) > 1e-4)):
                continue
            k = (r["tag"], r["eid"], round(r["T_meas"], 2))
            if k not in native:
                native[k] = r

    avail_Ts = sorted(set(k[2] for k in native.keys()), reverse=True)
    stats = {}
    for T in avail_Ts:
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

    # Bootstrap CIs and estimator sensitivity for every T != 0.50 vs T=0.50
    v50 = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == 0.50 and v["ov_min"] >= 0.12])
    v50_all = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == 0.50])
    v50_t45 = v50[np.abs(v50) < 4.5]
    v50_t35 = v50[np.abs(v50) < 3.5]

    es50 = np.sort([r["dE_f"] for r in recs_by_T[0.50]])
    elo50, ehi50 = float(es50[int(round(4 * cfg_counts[0.50])) - 1]), float(es50[int(round(22 * cfg_counts[0.50])) - 1])
    w50 = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == 0.50 and v["ov_min"] >= 0.12 and elo50 <= v["dE_f"] <= ehi50])

    est_by_T = {}
    B = 20000
    for T in avail_Ts:
        if abs(T - 0.50) < 1e-6:
            continue
        tk = f"{T:.2f}"
        vT = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == T and v["ov_min"] >= 0.12])
        vT_all = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == T])
        vT_t45 = vT[np.abs(vT) < 4.5]
        vT_t35 = vT[np.abs(vT) < 3.5]

        rng = np.random.default_rng(12345 + int(round(T * 100)))
        b_t45 = np.mean(rng.choice(vT_t45, (B, len(vT_t45)), replace=True), axis=1) - np.mean(rng.choice(v50_t45, (B, len(v50_t45)), replace=True), axis=1)
        b_ov = np.mean(rng.choice(vT, (B, len(vT)), replace=True), axis=1) - np.mean(rng.choice(v50, (B, len(v50)), replace=True), axis=1)
        b_med = np.median(rng.choice(vT, (B, len(vT)), replace=True), axis=1) - np.median(rng.choice(v50, (B, len(v50)), replace=True), axis=1)
        b_med10 = np.median(rng.choice(vT, (B, len(vT)), replace=True), axis=1) - np.median(rng.choice(v50_all, (B, len(v50_all)), replace=True), axis=1)

        esT = np.sort([r["dE_f"] for r in recs_by_T[T]])
        eloT, ehiT = float(esT[int(round(4 * cfg_counts[T])) - 1]), float(esT[int(round(22 * cfg_counts[T])) - 1])
        wT = np.array([v["delta_F_anh"] for k, v in native.items() if k[2] == T and v["ov_min"] >= 0.12 and abs(v["delta_F_anh"]) < 4.5 and eloT <= v["dE_f"] <= ehiT])

        est_by_T[tk] = {
            "primary_trim45_mean": {
                "n_T": int(len(vT_t45)), "n_050": int(len(v50_t45)),
                "diff": float(np.mean(vT_t45) - np.mean(v50_t45)),
                "se": float(np.hypot(np.std(vT_t45, ddof=1) / np.sqrt(len(vT_t45)), np.std(v50_t45, ddof=1) / np.sqrt(len(v50_t45)))),
                "boot_ci68": [float(x) for x in np.percentile(b_t45, [16, 84])],
                "boot_ci90": [float(x) for x in np.percentile(b_t45, [5, 95])],
            },
            "untrimmed_ov012_mean": {
                "n_T": int(len(vT)), "n_050": int(len(v50)),
                "diff": float(np.mean(vT) - np.mean(v50)),
                "se": float(np.hypot(np.std(vT, ddof=1) / np.sqrt(len(vT)), np.std(v50, ddof=1) / np.sqrt(len(v50)))),
                "boot_ci68": [float(x) for x in np.percentile(b_ov, [16, 84])],
            },
            "primary_ov012_median": {
                "n_T": int(len(vT)), "n_050": int(len(v50)),
                "diff": float(np.median(vT) - np.median(v50)),
                "boot_se": float(np.std(b_med, ddof=1)),
                "boot_ci68": [float(x) for x in np.percentile(b_med, [16, 84])],
                "boot_ci90": [float(x) for x in np.percentile(b_med, [5, 95])],
            },
            "trim45_median": {
                "n_T": int(len(vT_t45)), "n_050": int(len(v50_t45)),
                "diff": float(np.median(vT_t45) - np.median(v50_t45)),
            },
            "incl_ov0119_at_050_trim45_mean": {
                "n_T": int(len(vT_t45)), "n_050": int(len(v50_all)),
                "diff": float(np.mean(vT_t45) - np.mean(v50_all)),
                "se": float(np.hypot(np.std(vT_t45, ddof=1) / np.sqrt(len(vT_t45)), np.std(v50_all, ddof=1) / np.sqrt(len(v50_all)))),
            },
            "incl_ov0119_at_050_median": {
                "n_T": int(len(vT)), "n_050": int(len(v50_all)),
                "diff": float(np.median(vT) - np.median(v50_all)),
                "boot_se": float(np.std(b_med10, ddof=1)),
                "boot_ci68": [float(x) for x in np.percentile(b_med10, [16, 84])],
            },
            "trim35_mean": {
                "n_T": int(len(vT_t35)), "n_050": int(len(v50_t35)),
                "diff": float(np.mean(vT_t35) - np.mean(v50_t35)),
                "se": float(np.hypot(np.std(vT_t35, ddof=1) / np.sqrt(len(vT_t35)), np.std(v50_t35, ddof=1) / np.sqrt(len(v50_t35)))),
            },
            "trim35_median": {
                "n_T": int(len(vT_t35)), "n_050": int(len(v50_t35)),
                "diff": float(np.median(vT_t35) - np.median(v50_t35)),
            },
            "F4_22_energy_window": {
                "T_range": [eloT, ehiT], "T050_range": [elo50, ehi50],
                "n_T": int(len(wT)), "n_050": int(len(w50)),
                "mean_diff": float(np.mean(wT) - np.mean(w50)) if (len(wT) >= 2 and len(w50) >= 2) else float("nan"),
                "se": float(np.hypot(np.std(wT, ddof=1) / np.sqrt(len(wT)), np.std(w50, ddof=1) / np.sqrt(len(w50)))) if (len(wT) >= 2 and len(w50) >= 2) else float("nan"),
                "median_diff": float(np.median(wT) - np.median(w50)) if (len(wT) >= 1 and len(w50) >= 1) else float("nan"),
            },
        }
    return stats, est_by_T


def _rmse_slope(pred_dict, tgt_dict, T_list, T_ref=0.50):
    p = np.array([pred_dict[f"{t:.2f}"] for t in T_list])
    y = np.array([tgt_dict[f"{t:.2f}"] for t in T_list])
    diff = p - y
    m_nr = np.array([abs(t - T_ref) > 1e-6 for t in T_list])
    return {
        "n_all": int(len(T_list)),
        "n_nonref": int(np.sum(m_nr)),
        "rmse_all": float(np.sqrt(np.mean(diff ** 2))),
        "rmse_nonref": float(np.sqrt(np.mean(diff[m_nr] ** 2))),
        "slope": float(np.dot(p, y) / max(1e-12, np.dot(y, y))),
    }


def _paired_diff_se_all_T(recs_in, T_targets, F_lo=4.0, F_hi=22.0, n_boot=1000):
    """Paired seed-bootstrap SE for harm(t0_ref) - bare (intrinsic Delta S_vib variation)
    and harm(t0_lit) - bare (M=1 total harmonic shift relative to bare), canceling bare seed noise."""
    bT = {}
    for r in recs_in:
        bT.setdefault(round(r["T"], 2), []).append(r)
    if 0.50 not in bT:
        return {}
    lr = float(np.median([r["log_nu_eff"] for r in bT[0.50]]))
    fg = np.linspace(F_lo, F_hi, 37)
    s50 = sorted(set(r["seed"] for r in bT[0.50]))
    d50 = {sd: [r for r in bT[0.50] if r["seed"] == sd] for sd in s50}
    out = {"log_nu_ref_050": lr, "by_T": {}}
    for T in T_targets:
        if T not in bT or abs(T - 0.50) < 1e-6:
            continue
        sT = sorted(set(r["seed"] for r in bT[T]))
        dT = {sd: [r for r in bT[T] if r["seed"] == sd] for sd in sT}

        def _ev(r50, n50, rT, nT):
            def _sh(fn):
                v50 = np.sort([fn(r) for r in r50])
                vT = np.sort([fn(r) for r in rT])
                m50 = np.array([v50[min(len(v50) - 1, max(0, int(round(fc * n50)) - 1))] for fc in fg])
                mT = np.array([vT[min(len(vT) - 1, max(0, int(round(fc * nT)) - 1))] for fc in fg])
                return float(np.mean(mT - m50))
            b = _sh(lambda r: r["dE_f"])
            hr = _sh(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - lr))
            hl = _sh(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT))
            return hr - b, hl - b

        pt = _ev(bT[0.50], len(s50), bT[T], len(sT))
        rng_p = np.random.default_rng(2026 + int(round(T * 100)))
        bs = np.array([_ev([r for x in p50 for r in d50[x]], len(p50),
                           [r for x in pT for r in dT[x]], len(pT))
                       for p50, pT in ((rng_p.choice(s50, len(s50), replace=True),
                                        rng_p.choice(sT, len(sT), replace=True)) for _ in range(n_boot))])
        se = np.std(bs, axis=0, ddof=1)
        out["by_T"][f"{T:.2f}"] = {
            "harm_ref_minus_bare": float(pt[0]),
            "harm_ref_minus_bare_se": float(se[0]),
            "harm_lit_minus_bare": float(pt[1]),
            "harm_lit_minus_bare_se": float(se[1]),
        }
    return out


def _fit_delta_Y(dY_dict, T_list, lnM_fixed, T_ref=0.50):
    """Fit the t0-free diagnostic Delta Y(T) = [T ln(tau(T) Gamma_g(T))]_{T_ref}^T = -(T - T_ref) ln M."""
    x = np.array([t - T_ref for t in T_list])
    y = np.array([dY_dict[f"{t:.2f}"] for t in T_list])
    m_nr = np.abs(x) > 1e-6
    slope = float(np.dot(x, y) / max(1e-12, np.dot(x, x)))
    resid = y - slope * x
    dof = max(1, int(np.sum(m_nr)) - 1)
    se_slope = float(np.sqrt(np.sum(resid ** 2) / dof / max(1e-12, np.dot(x, x))))
    return {
        "T_list": list(T_list),
        "lnM_eff": float(-slope),
        "lnM_eff_se": se_slope,
        "M_eff": float(np.exp(-slope)),
        "rms_free_M": float(np.sqrt(np.mean(resid ** 2))),
        "rms_M1": float(np.sqrt(np.mean(y ** 2))),
        "rms_M1_nonref": float(np.sqrt(np.mean(y[m_nr] ** 2))),
        "rms_M_fixed": float(np.sqrt(np.mean((y + lnM_fixed * x) ** 2))),
        "rms_M_fixed_nonref": float(np.sqrt(np.mean((y[m_nr] + lnM_fixed * x[m_nr]) ** 2))),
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
    anh_t45_path = os.path.join(DATA_DIR, f"anh_N{args.N}_T045.json")

    reh = None
    reh_ge040 = None
    reh_ge045 = None
    log_t0_rh = None
    if os.path.exists(reh_path):
        reh = fit_reheating(reh_path, T_ref=args.T_ref)
        reh_ge040 = fit_reheating(reh_path, t_min_par=0.40, T_ref=args.T_ref)
        reh_ge045 = fit_reheating(reh_path, t_min_par=0.45, T_ref=args.T_ref)
        reh_half = fit_reheating(reh_path, use_half=True, T_ref=args.T_ref)
        out["reheat"] = reh
        out["reheat_T_ge_040"] = {
            "shared_log_t0": reh_ge040["shared_log_t0"],
            "shared_log_t0_se": reh_ge040["shared_log_t0_se"],
            "dEa_vs_ref": reh_ge040["dEa_vs_ref"],
            "dEa_vs_ref_se": reh_ge040["dEa_vs_ref_se"],
        }
        out["reheat_T_ge_045"] = {
            "shared_log_t0": reh_ge045["shared_log_t0"],
            "shared_log_t0_se": reh_ge045["shared_log_t0_se"],
            "dEa_vs_ref": reh_ge045["dEa_vs_ref"],
            "dEa_vs_ref_se": reh_ge045["dEa_vs_ref_se"],
        }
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
    lnM_lit = float(-(LOG_T0_LIT + log_nu_ref))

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

    # Independently measured Delta E_a^lit from Fig. 1(d) (T >= 0.40 ONLY), converted to each common t0
    lit_t0lit = {f"{t:.2f}": float(LIT_DEA_PANEL_D[t]) for t in LIT_T_PANEL_D}
    lit_t0ref = {f"{t:.2f}": float(LIT_DEA_PANEL_D[t] + (t - T_ref_use) * (LOG_T0_LIT + log_nu_ref)) for t in LIT_T_PANEL_D}
    lit_t0rh = {f"{t:.2f}": float(LIT_DEA_PANEL_D[t] + (t - T_ref_use) * (LOG_T0_LIT - log_t0_rh)) for t in LIT_T_PANEL_D}
    lit_bare_aseer = {f"{t:.2f}": float(LIT_DEG_ASEER_BARE[t]) for t in sorted(LIT_DEG_ASEER_BARE.keys(), reverse=True)}

    diff_M1_harm_minus_lit = {f"{t:.2f}": float(hlit_sh[f"{t:.2f}"] - lit_t0lit[f"{t:.2f}"]) for t in LIT_T_PANEL_D}
    diff_Mabs_harm_minus_lit = {f"{t:.2f}": float(hal_sh[f"{t:.2f}"] - lit_t0lit[f"{t:.2f}"]) for t in LIT_T_PANEL_D}

    # Anharmonic stats & combinations (both M=1 and M-absorbed)
    dF_anh_stats, anh_est_by_T = ({}, {})
    if os.path.exists(anh_path):
        extras = [anh_t45_path] if os.path.exists(anh_t45_path) else []
        dF_anh_stats, anh_est_by_T = analyze_anharmonic_clean(anh_path, recs_by_T, cfg_counts, extra_anh_paths=extras)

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

    # Paired seed-bootstrap SEs for harm - bare across ALL temperatures (N=500) and pooled N=1000
    paired_n500 = _paired_diff_se_all_T(recs, [0.70, 0.60, 0.54, 0.45, 0.40, 0.35, 0.30], 4.0, 22.0)
    pooled_n1000_recs = []
    for fname in ("excitations_N1000.json", "excitations_N1000_t050_t030.json", "excitations_N1000_t040.json", "excitations_N1000_t050_t040_s45.json"):
        p_1k = os.path.join(DATA_DIR, fname)
        if os.path.exists(p_1k):
            pooled_n1000_recs.extend(json.load(open(p_1k))["records"])
    paired_n1000 = _paired_diff_se_all_T(pooled_n1000_recs, [0.40, 0.30], 2.0, 12.0) if pooled_n1000_recs else {}

    # Pooled N=1000 per-T summary stats
    n1k_per_T = {}
    if pooled_n1000_recs:
        by1k = {}
        for r in pooled_n1000_recs:
            by1k.setdefault(round(r["T"], 2), []).append(r)
        for T in sorted(by1k.keys(), reverse=True):
            sub = by1k[T]
            vf = np.array([r["log_nu_eff"] for r in sub])
            vl = np.array([r["log_nu_loc"] for r in sub if np.isfinite(r["log_nu_loc"])])
            dE = np.array([r["dE_f"] for r in sub])
            db = [r["db_err"] for r in sub if np.isfinite(r["db_err"])]
            n1k_per_T[f"{T:.2f}"] = {
                "n": int(len(sub)), "n_seeds": int(len(set(r["seed"] for r in sub))),
                "dE_med": float(np.median(dE)),
                "log_nu_mean": float(np.mean(vf)), "log_nu_se": float(np.std(vf, ddof=1) / np.sqrt(len(vf))),
                "log_nu_med": float(np.median(vf)),
                "log_nu_loc_mean": float(np.mean(vl)), "log_nu_loc_se": float(np.std(vl, ddof=1) / np.sqrt(len(vl))),
                "db_err_max": float(max(db)) if db else float("nan"),
            }

    # Exact 3-term decompositions at T=0.40 and T=0.45 (strictly t0-invariant under M=1)
    def _decomp_at(T_val):
        tk = f"{T_val:.2f}"
        pb = paired_n500["by_T"][tk]
        return {
            "T": T_val,
            "lit_dEa_panel_d": lit_t0lit[tk],
            "total_M1_harm_minus_lit": float(hlit_sh[tk] - lit_t0lit[tk]),
            "prefactor_gap_term": float((T_val - T_ref_use) * lnM_lit),
            "prefactor_gap_kB": lnM_lit,
            "intrinsic_dSvib_variation": float(hal_sh[tk] - bare_sh[tk]),
            "intrinsic_dSvib_paired_se": pb["harm_ref_minus_bare_se"],
            "N500_bare_minus_lit_dEa": float(bare_sh[tk] - lit_t0lit[tk]),
            "N500_bare_se": bare_se[tk],
            "M_absorbed_harm_minus_lit": float(hal_sh[tk] - lit_t0lit[tk]),
        }

    decomp_040 = _decomp_at(0.40)
    decomp_045 = _decomp_at(0.45)

    # t0-free diagnostic Delta Y(T) = Delta E_a^lit(T; t0) - Delta E_g^FT(T; t0) = -(T - 0.50) ln M
    dY_harm = {f"{t:.2f}": float(lit_t0lit[f"{t:.2f}"] - hlit_sh[f"{t:.2f}"]) for t in LIT_T_PANEL_D}
    anh_Ts_ge040 = sorted([float(k) for k in anh_t0lit_mean.keys() if float(k) >= 0.40 - 1e-6], reverse=True)
    dY_anh_mean = {f"{t:.2f}": float(lit_t0lit[f"{t:.2f}"] - anh_t0lit_mean[f"{t:.2f}"]) for t in anh_Ts_ge040}
    dY_anh_med = {f"{t:.2f}": float(lit_t0lit[f"{t:.2f}"] - anh_t0lit_med[f"{t:.2f}"]) for t in anh_Ts_ge040}
    t0_free_Y = {
        "lnM_from_nu_ref_t0_lit": lnM_lit,
        "M_from_nu_ref_t0_lit": float(np.exp(lnM_lit)),
        "dY_harm": dY_harm,
        "dY_anh_mean": dY_anh_mean,
        "dY_anh_med": dY_anh_med,
        "harm_fit_040_060": _fit_delta_Y(dY_harm, LIT_T_SUPER, lnM_lit, T_ref_use),
        "harm_fit_040_070": _fit_delta_Y(dY_harm, LIT_T_PANEL_D, lnM_lit, T_ref_use),
        "anh_mean_fit_ge040": _fit_delta_Y(dY_anh_mean, anh_Ts_ge040, lnM_lit, T_ref_use) if len(anh_Ts_ge040) >= 3 else {},
        "anh_med_fit_ge040": _fit_delta_Y(dY_anh_med, anh_Ts_ge040, lnM_lit, T_ref_use) if len(anh_Ts_ge040) >= 3 else {},
    }

    # Sensitivity to published t0 conventions on T=0.40 and T=0.45
    t0_conv = {}
    for lbl, lt0, dEa40, dEa45 in [
        ("panel_d_with_t0_2.7e-5_tau18.9", LOG_T0_LIT, LIT_DEA_PANEL_D[0.40], LIT_DEA_PANEL_D[0.45]),
        ("panel_a_tau_with_t0_2.7e-5_tau18.9", LOG_T0_LIT, LIT_DEA_TAU_PANEL_A[0.40], LIT_DEA_TAU_PANEL_A[0.45]),
        ("panel_d_with_2603_review_t0", LOG_T0_LIT_REVIEW, LIT_DEA_PANEL_D[0.40], LIT_DEA_PANEL_D[0.45]),
        ("low_1.4e-5_tau18.9", float(np.log(1.4e-5 * 18.9)), LIT_DEA_PANEL_D[0.40], LIT_DEA_PANEL_D[0.45]),
        ("high_4.0e-5_tau19.8", float(np.log(4.0e-5 * 19.8)), LIT_DEA_PANEL_D[0.40], LIT_DEA_PANEL_D[0.45]),
    ]:
        h40 = float(hal_sh["0.40"] + 0.10 * (lt0 + log_nu_ref))
        h45 = float(hal_sh["0.45"] + 0.05 * (lt0 + log_nu_ref))
        dm40 = anh_t0lit_mean["0.40"] - hlit_sh["0.40"] if "0.40" in anh_t0lit_mean else float("nan")
        t0_conv[lbl] = {
            "log_t0": lt0, "lnM_gap": float(-(lt0 + log_nu_ref)),
            "harm_040": h40, "dEa_040": dEa40, "diff_harm_040": float(h40 - dEa40),
            "anh_mean_040": float(h40 + dm40), "diff_anh_040": float(h40 + dm40 - dEa40),
            "harm_045": h45, "dEa_045": dEa45, "diff_harm_045": float(h45 - dEa45),
        }

    # Meyer-Neldel 2D OLS across N=500 and N=1000
    ols_dict = {
        "N500_clean_full": ols_2d(recs, "log_nu_eff"),
        "N500_clean_loc": ols_2d(recs, "log_nu_loc"),
    }
    all_n500_path = os.path.join(DATA_DIR, f"excitations_N{args.N}.json")
    if os.path.exists(all_n500_path):
        all_recs = json.load(open(all_n500_path))["records"]
        ols_dict["N500_all_full"] = ols_2d(all_recs, "log_nu_eff")
        ols_dict["N500_all_loc"] = ols_2d(all_recs, "log_nu_loc")
    if pooled_n1000_recs:
        ols_dict["N1000_pooled_full"] = ols_2d(pooled_n1000_recs, "log_nu_eff")
        ols_dict["N1000_pooled_loc"] = ols_2d(pooled_n1000_recs, "log_nu_loc")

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
                    "dEg_harm_t0ref": float(hal_sh[tk]),
                    "diff_M1_harm_minus_eq": float(hlit_sh[tk] - dEa_lit),
                    "diff_Mabs_harm_minus_eq": float(hal_sh[tk] - dEa_lit),
                }

    # Window & global power-law robustness (reported at T=0.40, T=0.45, and T=0.30 spectrum)
    win_rob = {}
    for lo, hi in ((2.0, 12.0), (4.0, 22.0), (8.0, 30.0)):
        key = f"F_{int(lo)}_{int(hi)}"
        b_w, _ = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"], T_ref_use, lo, hi, n_boot=50)
        hr_w, _ = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref), T_ref_use, lo, hi, n_boot=50)
        hl_w, _ = unnorm_shift_and_se(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT), T_ref_use, lo, hi, n_boot=50)
        win_rob[key] = {
            "bare_040": b_w["0.40"], "harm_t0ref_040": hr_w["0.40"], "harm_t0lit_040": hl_w["0.40"],
            "bare_045": b_w["0.45"], "harm_t0ref_045": hr_w["0.45"], "harm_t0lit_045": hl_w["0.45"],
            "bare_030": b_w["0.30"], "harm_t0ref_030": hr_w["0.30"], "harm_t0lit_030": hl_w["0.30"],
        }
    pl_rob = {
        "bare": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"], T_ref_use),
        "harm_t0ref": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref), T_ref_use),
        "harm_t0rh": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + log_t0_rh), T_ref_use),
        "harm_t0lit": global_power_law_fit(recs_by_T, cfg_counts, lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + LOG_T0_LIT), T_ref_use),
    }

    dEa_reh = reh["dEa_vs_ref"] if reh else {}
    dEa_reh_se = reh["dEa_vs_ref_se"] if reh else {}

    # Bare-spectrum finite-size benchmark (bare N=500 vs ASEER N=2000 bare E_g ONLY)
    bare_bench = {
        "note": "Bare T=0 excitation-spectrum shift benchmark (N=500 vs Ji et al. 2025 N=2000 ASEER bare E_g from Fig. 1c,d). Not an activation-energy test at T<0.40.",
        "lit_bare_aseer": lit_bare_aseer,
        "metrics_040_060": _rmse_slope(bare_sh, lit_bare_aseer, LIT_T_SUPER, T_ref_use),
        "metrics_030_060": _rmse_slope(bare_sh, lit_bare_aseer, [0.60, 0.54, 0.50, 0.45, 0.40, 0.35, 0.30], T_ref_use),
        "offset_030": float(bare_sh["0.30"] - lit_bare_aseer["0.30"]),
    }

    # Low-T untested predictions (T=0.35, 0.30: no measured Delta E_a exists in literature)
    low_T_pred = {
        "note": "No independently measured relaxation-based Delta E_a exists at T=0.35 or 0.30 in arXiv:2302.05150 or arXiv:2405.00788 (relaxation times there are out of reach and were estimated from bare E_g). Values below are finite-T spectrum predictions only.",
        "0.35": {
            "bare": bare_sh["0.35"], "bare_se": bare_se["0.35"],
            "harm_M1_t0lit": hlit_sh["0.35"], "harm_Mabs_t0ref": hal_sh["0.35"], "harm_se": hlit_se["0.35"],
            "intrinsic_harm_minus_bare": paired_n500["by_T"]["0.35"]["harm_ref_minus_bare"],
            "intrinsic_harm_minus_bare_se": paired_n500["by_T"]["0.35"]["harm_ref_minus_bare_se"],
        },
        "0.30": {
            "bare": bare_sh["0.30"], "bare_se": bare_se["0.30"],
            "harm_M1_t0lit": hlit_sh["0.30"], "harm_Mabs_t0ref": hal_sh["0.30"], "harm_se": hlit_se["0.30"],
            "anh_M1_t0lit_mean": anh_t0lit_mean.get("0.30", float("nan")),
            "anh_M1_t0lit_med": anh_t0lit_med.get("0.30", float("nan")),
            "anh_Mabs_t0ref_mean": anh_t0ref_mean.get("0.30", float("nan")),
            "anh_Mabs_t0ref_med": anh_t0ref_med.get("0.30", float("nan")),
            "anh_tot_se": anh_tot_se.get("0.30", float("nan")),
            "intrinsic_harm_minus_bare": paired_n500["by_T"]["0.30"]["harm_ref_minus_bare"],
            "intrinsic_harm_minus_bare_se": paired_n500["by_T"]["0.30"]["harm_ref_minus_bare_se"],
        },
    }

    master = {
        "T_ref": T_ref_use,
        "log_nu_ref": log_nu_ref,
        "nu_ref": float(np.exp(log_nu_ref)),
        "t0_ref": float(np.exp(-log_nu_ref)),
        "log_t0_rh": log_t0_rh,
        "log_t0_lit": LOG_T0_LIT,
        "lnM_nu_ref_t0_lit": lnM_lit,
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
        "comparison_T_ge_040": {
            "source": "Relaxation-based Delta E_a(T) digitized from vector PDF arXiv:2405.00788 Fig. 1(d) (verified <=0.001 vs arXiv:2302.05150 Fig. 2b). Restricted strictly to T >= 0.40.",
            "lit_Ea_panel_d": lit_t0lit,
            "lit_Ea_panel_d_err_2302": {f"{k:.2f}": v for k, v in LIT_DEA_PANEL_D_ERR.items()},
            "bare_vs_lit_040_060": _rmse_slope(bare_sh, lit_t0lit, LIT_T_SUPER, T_ref_use),
            "bare_vs_lit_040_070": _rmse_slope(bare_sh, lit_t0lit, LIT_T_PANEL_D, T_ref_use),
            "regime_A_M1_same_t0": {
                "description": "Direct single-excitation rate 1/tau = Gamma_g exp(-E0/T) (M = 1, no T-independent multiplicity factor). Residuals and RMSE are identical at any common t0.",
                "at_t0_lit": {
                    "log_t0": LOG_T0_LIT,
                    "lit_Ea_shifts": lit_t0lit,
                    "harm_shifts": {f"{t:.2f}": hlit_sh[f"{t:.2f}"] for t in LIT_T_PANEL_D},
                    "harm_se": {f"{t:.2f}": hlit_se[f"{t:.2f}"] for t in LIT_T_PANEL_D},
                    "anh_mean_shifts": {f"{t:.2f}": anh_t0lit_mean[f"{t:.2f}"] for t in anh_Ts_ge040},
                    "anh_med_shifts": {f"{t:.2f}": anh_t0lit_med[f"{t:.2f}"] for t in anh_Ts_ge040},
                    "anh_tot_se": {f"{t:.2f}": anh_tot_se[f"{t:.2f}"] for t in anh_Ts_ge040},
                    "harm_vs_lit_040_060": _rmse_slope(hlit_sh, lit_t0lit, LIT_T_SUPER, T_ref_use),
                    "harm_vs_lit_040_070": _rmse_slope(hlit_sh, lit_t0lit, LIT_T_PANEL_D, T_ref_use),
                },
                "at_t0_ref": {
                    "log_t0": float(-log_nu_ref),
                    "t0": float(np.exp(-log_nu_ref)),
                    "lit_Ea_converted": lit_t0ref,
                    "harm_shifts": {f"{t:.2f}": hal_sh[f"{t:.2f}"] for t in LIT_T_PANEL_D},
                    "harm_se": {f"{t:.2f}": hal_se[f"{t:.2f}"] for t in LIT_T_PANEL_D},
                    "anh_mean_shifts": {f"{t:.2f}": anh_t0ref_mean[f"{t:.2f}"] for t in anh_Ts_ge040},
                    "anh_med_shifts": {f"{t:.2f}": anh_t0ref_med[f"{t:.2f}"] for t in anh_Ts_ge040},
                    "anh_tot_se": {f"{t:.2f}": anh_tot_se[f"{t:.2f}"] for t in anh_Ts_ge040},
                    "harm_vs_lit_040_060": _rmse_slope(hal_sh, lit_t0ref, LIT_T_SUPER, T_ref_use),
                    "harm_vs_lit_040_070": _rmse_slope(hal_sh, lit_t0ref, LIT_T_PANEL_D, T_ref_use),
                },
                "t0_invariant_diff_harm_minus_lit": diff_M1_harm_minus_lit,
                "t0_invariant_diff_anh_mean_minus_lit": {f"{t:.2f}": float(anh_t0lit_mean[f"{t:.2f}"] - lit_t0lit[f"{t:.2f}"]) for t in anh_Ts_ge040},
                "t0_invariant_diff_anh_med_minus_lit": {f"{t:.2f}": float(anh_t0lit_med[f"{t:.2f}"] - lit_t0lit[f"{t:.2f}"]) for t in anh_Ts_ge040},
            },
            "regime_B_M_absorbed": {
                "description": "T-independent multiplicity factor M = (nu_ref * t0_lit)^-1 ~ 3.0e3 (ln M = 8.01) relating 1/tau = M * Gamma_g exp(-E0/T), so only (T, dE)-variation of vibrational entropy and anharmonicity enters.",
                "lnM": lnM_lit,
                "M": float(np.exp(lnM_lit)),
                "lit_Ea_shifts": lit_t0lit,
                "harm_shifts": {f"{t:.2f}": hal_sh[f"{t:.2f}"] for t in LIT_T_PANEL_D},
                "harm_se": {f"{t:.2f}": hal_se[f"{t:.2f}"] for t in LIT_T_PANEL_D},
                "anh_mean_shifts": {f"{t:.2f}": anh_t0ref_mean[f"{t:.2f}"] for t in anh_Ts_ge040},
                "anh_med_shifts": {f"{t:.2f}": anh_t0ref_med[f"{t:.2f}"] for t in anh_Ts_ge040},
                "anh_tot_se": {f"{t:.2f}": anh_tot_se[f"{t:.2f}"] for t in anh_Ts_ge040},
                "diff_harm_minus_lit": diff_Mabs_harm_minus_lit,
                "diff_anh_mean_minus_lit": {f"{t:.2f}": float(anh_t0ref_mean[f"{t:.2f}"] - lit_t0lit[f"{t:.2f}"]) for t in anh_Ts_ge040},
                "diff_anh_med_minus_lit": {f"{t:.2f}": float(anh_t0ref_med[f"{t:.2f}"] - lit_t0lit[f"{t:.2f}"]) for t in anh_Ts_ge040},
                "harm_vs_lit_040_060": _rmse_slope(hal_sh, lit_t0lit, LIT_T_SUPER, T_ref_use),
                "harm_vs_lit_040_070": _rmse_slope(hal_sh, lit_t0lit, LIT_T_PANEL_D, T_ref_use),
            },
            "t0_free_Y_diagnostic": t0_free_Y,
            "decomposition_040_050": decomp_040,
            "decomposition_045_050": decomp_045,
            "at_t0_rh_internal_N500": {
                "log_t0": log_t0_rh,
                "dEa_reh": dEa_reh,
                "dEa_reh_se": dEa_reh_se,
                "dEa_reh_T_ge_040_fit": reh_ge040["dEa_vs_ref"] if reh_ge040 else {},
                "dEa_reh_T_ge_045_fit": reh_ge045["dEa_vs_ref"] if reh_ge045 else {},
                "lit_Ea_converted_ge040": lit_t0rh,
                "harm_shifts": hrh_sh,
                "harm_se": hrh_se,
                "anh_mean_shifts": anh_t0rh_mean,
                "anh_med_shifts": anh_t0rh_med,
                "anh_tot_se": anh_tot_se,
                "harm_vs_reh_040_060": _rmse_slope(hrh_sh, dEa_reh, LIT_T_SUPER, T_ref_use) if dEa_reh else {},
                "reheat_kww_diag": reh["kww_diag"] if reh else [],
            },
        },
        "bare_benchmark_vs_ASEER_N2000": bare_bench,
        "low_T_predictions_no_measured_Ea": low_T_pred,
        "paired_harm_minus_bare_N500": paired_n500,
        "paired_harm_minus_bare_N1000_pooled": paired_n1000,
        "N1000_pooled_per_T": n1k_per_T,
        "t0_convention_check": t0_conv,
        "dF_anh_stats": dF_anh_stats,
        "anharmonic_estimators_by_T": anh_est_by_T,
        "ols_meyer_neldel": ols_dict,
        "eq_md_tts_invariance": eq_inv,
        "window_robustness": win_rob,
        "power_law_robustness": pl_rob,
    }

    # Print clear T >= 0.40 conditional summary
    print("\n=== T >= 0.40 COMPARISON AGAINST MEASURED Delta E_a^lit (Fig. 1d, ref T=0.50) ===")
    print(f"{'T':>5} | {'dEa_lit':>7} | {'bare':>11} | {'M=1 h(lit)':>11} {'diff':>6} | {'M-abs h':>11} {'diff':>6} | {'M=1 anh_m':>11} {'med':>6} | {'M-abs anh_m':>11}")
    for T in sorted(Ts, reverse=True):
        tk = f"{T:.2f}"
        dEa = LIT_DEA_PANEL_D.get(T, float("nan"))
        d1 = diff_M1_harm_minus_lit.get(tk, float("nan"))
        d2 = diff_Mabs_harm_minus_lit.get(tk, float("nan"))
        am1 = anh_t0lit_mean.get(tk, float("nan"))
        amd1 = anh_t0lit_med.get(tk, float("nan"))
        ase = anh_tot_se.get(tk, float("nan"))
        am2 = anh_t0ref_mean.get(tk, float("nan"))
        tag_t = "" if T >= 0.40 else " [no meas Ea]"
        print(f"{T:5.2f} | {dEa:+7.3f} | {bare_sh[tk]:+5.2f}±{bare_se[tk]:.2f} | {hlit_sh[tk]:+5.2f}±{hlit_se[tk]:.2f} {d1:+6.2f} | "
              f"{hal_sh[tk]:+5.2f}±{hal_se[tk]:.2f} {d2:+6.2f} | {am1:+5.2f}±{ase:.2f} {amd1:+6.2f} | {am2:+5.2f}±{ase:.2f}{tag_t}")

    c = master["comparison_T_ge_040"]
    mA5 = c["regime_A_M1_same_t0"]["at_t0_lit"]["harm_vs_lit_040_060"]
    mB5 = c["regime_B_M_absorbed"]["harm_vs_lit_040_060"]
    mA6 = c["regime_A_M1_same_t0"]["at_t0_lit"]["harm_vs_lit_040_070"]
    mB6 = c["regime_B_M_absorbed"]["harm_vs_lit_040_070"]
    print(f"\nHarmonic metrics on T in [0.40, 0.60] (n=5 / 4 non-ref):")
    print(f"  Regime A (M=1, t0_lit): RMSE={mA5['rmse_all']:.3f} / {mA5['rmse_nonref']:.3f}, slope={mA5['slope']:.3f} (at t0_ref: slope={c['regime_A_M1_same_t0']['at_t0_ref']['harm_vs_lit_040_060']['slope']:.3f})")
    print(f"  Regime B (M-absorbed) : RMSE={mB5['rmse_all']:.3f} / {mB5['rmse_nonref']:.3f}, slope={mB5['slope']:.3f}")
    print(f"  Bare vs dEa_lit       : RMSE={c['bare_vs_lit_040_060']['rmse_all']:.3f} / {c['bare_vs_lit_040_060']['rmse_nonref']:.3f}, slope={c['bare_vs_lit_040_060']['slope']:.3f}")
    print(f"Harmonic metrics on T in [0.40, 0.70] (n=6 / 5 non-ref):")
    print(f"  Regime A (M=1, t0_lit): RMSE={mA6['rmse_all']:.3f} / {mA6['rmse_nonref']:.3f}, slope={mA6['slope']:.3f}")
    print(f"  Regime B (M-absorbed) : RMSE={mB6['rmse_all']:.3f} / {mB6['rmse_nonref']:.3f}, slope={mB6['slope']:.3f}")
    fy = t0_free_Y["harm_fit_040_060"]
    print(f"t0-free Delta Y(T) fit [0.40, 0.60]: ln M_eff = {fy['lnM_eff']:+.2f} ± {fy['lnM_eff_se']:.2f} "
          f"(RMS free={fy['rms_free_M']:.3f}, fixed lnM=8.01={fy['rms_M_fixed']:.3f}, M=1={fy['rms_M1']:.3f})")
    print(f"T=0.40 decomposition (M=1): {decomp_040['total_M1_harm_minus_lit']:+.3f} = prefactor({decomp_040['prefactor_gap_term']:+.3f}) "
          f"+ intrinsic_dSvib({decomp_040['intrinsic_dSvib_variation']:+.3f}±{decomp_040['intrinsic_dSvib_paired_se']:.3f}) "
          f"+ bare_vs_lit({decomp_040['N500_bare_minus_lit_dEa']:+.3f})")

    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    master_path = os.path.join(DATA_DIR, args.master_out)
    with open(master_path, "w") as f:
        json.dump(master, f, indent=2)
    print(f"\nSaved {out_path} and {master_path}")


if __name__ == "__main__":
    main()
