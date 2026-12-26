#!/usr/bin/env python3
"""
PC-009916: Dependence of zero-emissions temperature commitment on prior warming
across the 9 TIPMIP Phase 1 Earth System Models.

Reproduces all tables, uncertainty estimates, two-layer EBM decompositions,
Williams et al. (2025) normalized diagnostics, carbon-budget attributions,
and numerical convergence tests from the compact datasets in ./data/.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-009916/analyze_tipmip_zec.py
"""
import json
import os
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.stats import binomtest, pearsonr, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "analysis_outputs.json")

# Physical constants
SEC_PER_YR = 365.25 * 86400.0
GTC_PER_PPM = 2.124
N2O_PI_PPB = 270.0  # Fixed preindustrial N2O for pure-CO2 forcing

# Models in canonical order
MODELS = [
    "ACCESS-ESM1-5",
    "CESM2",
    "EC-Earth3-ESM-1",
    "GFDL-ESM2M",
    "GISSE2.1-G-CC2",
    "IPSL-CM6-ESMCO2",
    "MIROC-ES2L",
    "NorESM2-LM",
    "UKESM1-2",
]

# Evaluation horizons (elapsed years after cessation)
EVAL_YEARS_ALL9 = [10, 20, 30, 50, 100, 150, 200, 250]
EVAL_YEARS_8 = [280]  # GFDL-ESM2M gwl2p0 ends at year 270 (269 index)
EVAL_YEARS_LONG3 = [300, 350, 400, 450, 480]  # ACCESS, EC-Earth3, UKESM1-2 (500-501 yr)


# ---------------------------------------------------------------------------
# Radiative forcing formulas
# ---------------------------------------------------------------------------
def rf_meinshausen2020_co2(C, C0, N2O=N2O_PI_PPB):
    """Exact Meinshausen et al. (2020) Table 3 CO2 ERF (verified vs fair v2.2.5 ghg.py)."""
    a1, b1, c1, d1 = -2.4785e-7, 0.00075906, -0.0021492, 5.2488
    C = np.asarray(C, dtype=float)
    ca_max = C0 - b1 / (2.0 * a1)
    alpha_p = np.where(
        C <= C0,
        d1,
        np.where(
            C <= ca_max,
            d1 + a1 * (C - C0) ** 2 + b1 * (C - C0),
            d1 - b1 ** 2 / (4.0 * a1),
        ),
    )
    alpha_n2o = c1 * np.sqrt(N2O)
    return (alpha_p + alpha_n2o) * np.log(C / C0)


def rf_etminan2016_co2(C, C0, N2O=N2O_PI_PPB):
    """Etminan et al. (2016) CO2 RF (verified vs fair v2.2.5 ghg.py)."""
    a1, b1, c1, d1 = -2.4e-7, 7.2e-4, -2.1e-4, 5.36
    C = np.asarray(C, dtype=float)
    return (a1 * (C - C0) ** 2 + b1 * np.abs(C - C0) + c1 * N2O + d1) * np.log(C / C0)


def rf_log_co2(C, C0, F2x=3.7):
    """Pure logarithmic CO2 forcing with specified F2x (Myhre 1998 uses F2x=3.708 -> 5.35)."""
    C = np.asarray(C, dtype=float)
    return (F2x / np.log(2.0)) * np.log(C / C0)


# ---------------------------------------------------------------------------
# Two-layer Energy Balance Model (Held et al. 2010 / Geoffroy et al. 2013)
# ---------------------------------------------------------------------------
# Units: C_ml, C_deep in W yr m-2 K-1; lam < 0 (W m-2 K-1); gam > 0 (W m-2 K-1); eps > 0 (-)
def ebm_matrix(lam, gam, C_ml, C_deep, eps):
    A = np.array([
        [(lam - eps * gam) / C_ml, (eps * gam) / C_ml],
        [gam / C_deep, -gam / C_deep],
    ], dtype=float)
    B = np.array([1.0 / C_ml, 0.0], dtype=float)
    return A, B


def run_ebm_exact(forcing, lam, gam, C_ml, C_deep, eps, dt_yr=1.0, substeps=1,
                  x0=None, forcing_mode="piecewise_linear"):
    """
    Exact matrix-exponential integration of the linear 2-layer EBM.
    For piecewise-linear forcing over step h:
        dx/dt = A x + B (f0 + (f1 - f0) s / h)
    Exact solution uses augmented 4x4 block matrix exponential.
    """
    f = np.asarray(forcing, dtype=float)
    n = len(f)
    A, B = ebm_matrix(lam, gam, C_ml, C_deep, eps)
    x = np.zeros((n, 2), dtype=float)
    if x0 is not None:
        x[0] = x0

    h = dt_yr / substeps
    if forcing_mode == "piecewise_constant":
        M = np.zeros((3, 3), dtype=float)
        M[:2, :2] = A
        M[:2, 2] = B
        Phi = expm(M * h)
        P = Phi[:2, :2]
        Q = Phi[:2, 2]
        for i in range(n - 1):
            xi = x[i].copy()
            f0, f1 = f[i], f[i + 1]
            for s in range(substeps):
                fm = f0 + (f1 - f0) * (s + 0.5) / substeps
                xi = P @ xi + Q * fm
            x[i + 1] = xi
    else:
        # Augmented system: [x, f_const, f_slope] with df_const/dt = f_slope, df_slope/dt = 0
        M = np.zeros((4, 4), dtype=float)
        M[:2, :2] = A
        M[:2, 2] = B
        M[2, 3] = 1.0
        Phi = expm(M * h)
        for i in range(n - 1):
            xi = x[i].copy()
            f0, f1 = f[i], f[i + 1]
            slope = (f1 - f0) / dt_yr
            for s in range(substeps):
                fs = f0 + (f1 - f0) * (s / substeps)
                z = np.array([xi[0], xi[1], fs, slope])
                xi = (Phi @ z)[:2]
            x[i + 1] = xi

    T = x[:, 0]
    Td = x[:, 1]
    N = f + lam * T - (eps - 1.0) * gam * (T - Td)
    return T, Td, N


def run_ebm_euler(forcing, lam, gam, C_ml, C_deep, eps, dt_yr=1.0, substeps=1):
    """Forward Euler integration (matching UKESM_TIPMIP_analysis notebook when substeps=1)."""
    f = np.asarray(forcing, dtype=float)
    n = len(f)
    T = np.zeros(n)
    Td = np.zeros(n)
    h = dt_yr / substeps
    for i in range(n - 1):
        t, td = T[i], Td[i]
        f0, f1 = f[i], f[i + 1]
        for s in range(substeps):
            fs = f0 + (f1 - f0) * (s / substeps)
            dt_ml = (fs + lam * t - eps * gam * (t - td)) * h / C_ml
            dt_d = gam * (t - td) * h / C_deep
            t += dt_ml
            td += dt_d
        T[i + 1], Td[i + 1] = t, td
    N = f + lam * T - (eps - 1.0) * gam * (T - Td)
    return T, Td, N


def run_ebm_rk4(forcing, lam, gam, C_ml, C_deep, eps, dt_yr=1.0, substeps=1):
    """Classical 4th-order Runge-Kutta integration for piecewise-linear forcing."""
    f = np.asarray(forcing, dtype=float)
    n = len(f)
    A, B = ebm_matrix(lam, gam, C_ml, C_deep, eps)
    x = np.zeros((n, 2))
    h = dt_yr / substeps
    for i in range(n - 1):
        xi = x[i].copy()
        f0, f1 = f[i], f[i + 1]
        for s in range(substeps):
            fa = f0 + (f1 - f0) * (s / substeps)
            fm = f0 + (f1 - f0) * ((s + 0.5) / substeps)
            fb = f0 + (f1 - f0) * ((s + 1.0) / substeps)
            k1 = A @ xi + B * fa
            k2 = A @ (xi + 0.5 * h * k1) + B * fm
            k3 = A @ (xi + 0.5 * h * k2) + B * fm
            k4 = A @ (xi + h * k3) + B * fb
            xi = xi + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        x[i + 1] = xi
    T, Td = x[:, 0], x[:, 1]
    N = f + lam * T - (eps - 1.0) * gam * (T - Td)
    return T, Td, N


def fit_cmip6_abrupt4xco2(tas, N, max_years=None):
    """Fit 2-layer EBM (lam, gam, C_ml, C_deep, eps, F4x) to CMIP6 abrupt-4xCO2 annual (tas, N)."""
    if max_years is not None:
        tas = tas[:max_years]
        N = N[:max_years]
    n = len(tas)
    # Initial condition at t=0.5 yr (annual mean of year 1) vs t=0 step
    # Evaluate model at t = 0.5, 1.5, ..., n - 0.5 using exact matrix exponential from t=0.
    t_eval = np.arange(n, dtype=float) + 0.5

    def sim(params):
        lam, gam, C_ml, C_deep, eps, F4x = params
        A, B = ebm_matrix(lam, gam, C_ml, C_deep, eps)
        # Constant forcing F4x starting at t=0: step from t=0 to 0.5, then steps of 1.0
        M = np.zeros((3, 3))
        M[:2, :2] = A
        M[:2, 2] = B
        Phi_half = expm(M * 0.5)
        Phi_one = expm(M * 1.0)
        z = np.array([0.0, 0.0, F4x])
        z = Phi_half @ z
        T_out = np.empty(n)
        Td_out = np.empty(n)
        T_out[0], Td_out[0] = z[0], z[1]
        for i in range(1, n):
            z = Phi_one @ z
            T_out[i], Td_out[i] = z[0], z[1]
        N_out = F4x + lam * T_out - (eps - 1.0) * gam * (T_out - Td_out)
        return T_out, N_out

    # Normalize residuals by approximate annual internal-variability SD (0.15 K, 0.4 W m-2)
    def resid(p):
        Tm, Nm = sim(p)
        return np.concatenate([(Tm - tas) / 0.15, (Nm - N) / 0.40])

    p0 = np.array([-1.0, 0.65, 8.0, 100.0, 1.2, 7.5])
    lb = np.array([-2.5, 0.25, 4.0, 30.0, 0.6, 5.0])
    ub = np.array([-0.35, 1.80, 15.0, 300.0, 2.2, 10.5])
    res = least_squares(resid, p0, bounds=(lb, ub), method="trf", ftol=1e-11, xtol=1e-11)
    lam, gam, C_ml, C_deep, eps, F4x = res.x
    Tm, Nm = sim(res.x)
    # Theoretical TCR from 1%/yr CO2 (70 yr ramp from 0 to F2x = F4x/2)
    f_1pct = np.linspace(0.0, F4x / 2.0, 71)
    T_1pct, _, _ = run_ebm_exact(f_1pct, lam, gam, C_ml, C_deep, eps, dt_yr=1.0)
    tcr = float(np.mean(T_1pct[60:71]))
    ecs = float(-(F4x / 2.0) / lam)
    return {
        "lam": float(lam),
        "gam": float(gam),
        "C_ml": float(C_ml),
        "C_deep": float(C_deep),
        "eps": float(eps),
        "F4x": float(F4x),
        "F2x": float(F4x / 2.0),
        "ECS": ecs,
        "TCR_approx": tcr,
        "rmse_T": float(np.sqrt(np.mean((Tm - tas) ** 2))),
        "rmse_N": float(np.sqrt(np.mean((Nm - N) ** 2))),
        "n_yrs": int(n),
    }


def fit_tipmip_lambda(F_ramp, F_2, F_4, T_ramp_obs, T_2_obs, T_4_obs, b2, b4,
                      base_params, fit_gam=False, train_only_2c=False):
    """Fit effective lambda_0 (and optionally gamma) directly to TIPMIP tas trajectories."""
    C_ml, C_deep, eps = base_params["C_ml"], base_params["C_deep"], base_params["eps"]
    gam0 = base_params["gam"]

    def sim_all(lam, gam):
        T_r, _, _ = run_ebm_exact(F_ramp, lam, gam, C_ml, C_deep, eps)
        F2_full = np.concatenate([F_ramp[:b2], F_2])
        F4_full = np.concatenate([F_ramp[:b4], F_4])
        T2_full, _, _ = run_ebm_exact(F2_full, lam, gam, C_ml, C_deep, eps)
        T4_full, _, _ = run_ebm_exact(F4_full, lam, gam, C_ml, C_deep, eps)
        return T_r, T2_full[b2:], T4_full[b4:]

    def resid(p):
        lam = p[0]
        gam = p[1] if fit_gam else gam0
        Tr, T2, T4 = sim_all(lam, gam)
        parts = [Tr - T_ramp_obs[:len(Tr)], T2 - T_2_obs]
        if not train_only_2c:
            parts.append(T4 - T_4_obs)
        return np.concatenate(parts)

    if fit_gam:
        res = least_squares(resid, [base_params["lam"], gam0],
                            bounds=([-2.5, 0.25], [-0.30, 1.80]), ftol=1e-11, xtol=1e-11)
        lam, gam = float(res.x[0]), float(res.x[1])
    else:
        res = least_squares(resid, [base_params["lam"]],
                            bounds=([-2.5], [-0.30]), ftol=1e-11, xtol=1e-11)
        lam, gam = float(res.x[0]), float(gam0)
    Tr, T2, T4 = sim_all(lam, gam)
    return {
        "lam": lam, "gam": gam, "C_ml": C_ml, "C_deep": C_deep, "eps": eps,
        "rmse_ramp": float(np.sqrt(np.mean((Tr - T_ramp_obs[:len(Tr)]) ** 2))),
        "rmse_2c": float(np.sqrt(np.mean((T2 - T_2_obs) ** 2))),
        "rmse_4c": float(np.sqrt(np.mean((T4 - T_4_obs) ** 2))),
    }


# ---------------------------------------------------------------------------
# Windowing & Internal Variability
# ---------------------------------------------------------------------------
def centered_window_mean(stitched, idx, half_w):
    """Mean over [idx - half_w, idx + half_w] inclusive (width = 2*half_w + 1)."""
    lo, hi = idx - half_w, idx + half_w + 1
    if lo < 0 or hi > len(stitched):
        return np.nan
    return float(np.mean(stitched[lo:hi]))


def eval_zec_at_year(stitched, b_idx, base_val, y, half_w=15):
    """Evaluate ZEC at elapsed year y. For y < half_w, use symmetric clipped half-window."""
    hw = min(half_w, y)
    val = centered_window_mean(stitched, b_idx + y, hw)
    return float(val - base_val) if np.isfinite(val) else np.nan


def picontrol_iv_sd(tas_pi, elapsed_yr, base_hw=15, eval_hw=15):
    """
    Standard deviation of (mean[t0+elapsed-ehw : t0+elapsed+ehw+1] - mean[t0-bhw : t0+bhw+1])
    estimated from all sliding paired windows in esm-piControl, with effective sample
    size adjustment for overlapping windows (also returns non-overlapping block SD).
    """
    n = len(tas_pi)
    ehw = min(eval_hw, elapsed_yr)
    diffs = []
    for t0 in range(base_hw, n - elapsed_yr - ehw):
        b = np.mean(tas_pi[t0 - base_hw:t0 + base_hw + 1])
        e = np.mean(tas_pi[t0 + elapsed_yr - ehw:t0 + elapsed_yr + ehw + 1])
        diffs.append(e - b)
    diffs = np.asarray(diffs)
    if len(diffs) < 2:
        return np.nan, np.nan
    sd_slide = float(np.std(diffs, ddof=1))
    # Non-overlapping starting points spaced by 2*max(base_hw, ehw) + 1
    step = max(2 * base_hw + 1, 2 * ehw + 1)
    diffs_no = diffs[::step]
    sd_no = float(np.std(diffs_no, ddof=1)) if len(diffs_no) >= 3 else np.nan
    return sd_slide, sd_no


def summarize_ensemble(vals):
    v = np.asarray([x for x in vals if np.isfinite(x)], dtype=float)
    n = len(v)
    if n == 0:
        return {"n": 0}
    return {
        "n": int(n),
        "mean": float(np.mean(v)),
        "sd": float(np.std(v, ddof=1)) if n > 1 else 0.0,
        "median": float(np.median(v)),
        "q25": float(np.percentile(v, 25)),
        "q75": float(np.percentile(v, 75)),
        "min": float(np.min(v)),
        "max": float(np.max(v)),
        "n_pos": int(np.sum(v > 0)),
        "p_binom_gt0": float(binomtest(int(np.sum(v > 0)), n, 0.5, alternative="two-sided").pvalue),
    }


def main():
    tip = json.load(open(os.path.join(DATA_DIR, "tipmip_annual_data.json")))
    cmip = json.load(open(os.path.join(DATA_DIR, "cmip6_abrupt4xco2.json")))
    uk = json.load(open(os.path.join(DATA_DIR, "ukesm12_multigwl.json")))

    # ------------------------------------------------------------------
    # 1. Calibrate CMIP6 abrupt-4xCO2 two-layer EBMs (+ 150-yr convergence)
    # ------------------------------------------------------------------
    print("=== 1. CMIP6 ABRUPT-4xCO2 TWO-LAYER EBM CALIBRATIONS ===")
    ebm_cmip = {}
    ebm_conv_window = {}
    for m in MODELS:
        cd = cmip["models"][m]
        tas_c = np.array(cd["tas"], dtype=float)
        N_c = np.array(cd["N"], dtype=float)
        fit_full = fit_cmip6_abrupt4xco2(tas_c, N_c, max_years=None)
        fit_full["cmip6_model"] = cd["cmip6_model"]
        ebm_cmip[m] = fit_full
        print(f"  {m:16s} ({cd['cmip6_model']:14s}, n={fit_full['n_yrs']:3d}): "
              f"lam={fit_full['lam']:+.3f} gam={fit_full['gam']:.3f} "
              f"Cml={fit_full['C_ml']:.2f} Cd={fit_full['C_deep']:.1f} eps={fit_full['eps']:.3f} "
              f"F2x={fit_full['F2x']:.2f} ECS={fit_full['ECS']:.2f}K TCR={fit_full['TCR_approx']:.2f}K "
              f"rmse=(T:{fit_full['rmse_T']:.3f}K, N:{fit_full['rmse_N']:.3f}W/m2)")
        if len(tas_c) >= 400:
            ebm_conv_window[m] = {}
            for wy in [150, 300, 500, len(tas_c)]:
                if wy <= len(tas_c):
                    fw = fit_cmip6_abrupt4xco2(tas_c, N_c, max_years=wy)
                    ebm_conv_window[m][str(wy)] = fw

    # Common ensemble-mean parameters
    common_params = {
        k: float(np.mean([ebm_cmip[m][k] for m in MODELS]))
        for k in ("lam", "gam", "C_ml", "C_deep", "eps", "F2x")
    }
    ukesm_armour = {"lam": -0.67, "gam": 0.52, "C_ml": 8.0, "C_deep": 80.0, "eps": 1.13, "F2x": 3.70}
    print("  ENSEMBLE-MEAN:", {k: round(v, 3) for k, v in common_params.items()})

    # ------------------------------------------------------------------
    # 2. Load TIPMIP 9-ESM series, align branches, compute ZEC & carbon budget
    # ------------------------------------------------------------------
    print("\n=== 2. TIPMIP BRANCH ALIGNMENT, REALIZED GWL & ZEC (31-yr centered) ===")
    data_m = {}
    for m in MODELS:
        exps = tip["models"][m]["experiments"]
        tp = np.array(exps["esm-piControl"]["tas_K"], dtype=float)
        tr = np.array(exps["esm-up2p0"]["tas_K"], dtype=float)
        t2 = np.array(exps["esm-up2p0-gwl2p0"]["tas_K"], dtype=float)
        t4 = np.array(exps["esm-up2p0-gwl4p0"]["tas_K"], dtype=float)

        cp = np.array(exps["esm-piControl"]["co2mass_ppm"], dtype=float)
        cr = np.array(exps["esm-up2p0"]["co2mass_ppm"], dtype=float)
        c2 = np.array(exps["esm-up2p0-gwl2p0"]["co2mass_ppm"], dtype=float)
        c4 = np.array(exps["esm-up2p0-gwl4p0"]["co2mass_ppm"], dtype=float)

        # Match branch index in ramp-up by co2mass continuity
        b2 = int(np.argmin(np.abs(cr - c2[0])))
        b4 = int(np.argmin(np.abs(cr - c4[0])))
        # Stitch ramp-up [:b] + branch [:]
        t2_s = np.concatenate([tr[:b2], t2])
        t4_s = np.concatenate([tr[:b4], t4])
        c2_s = np.concatenate([cr[:b2], c2])
        c4_s = np.concatenate([cr[:b4], c4])

        T_pi = float(np.mean(tp))
        pi_slope = float(np.polyfit(np.arange(len(tp)), tp, 1)[0])  # K/yr
        C_pi = float(np.mean(cp))

        # Primary baseline: 31-yr centered mean at cessation ([-15, +15])
        base2_31c = centered_window_mean(t2_s, b2, 15)
        base4_31c = centered_window_mean(t4_s, b4, 15)
        T0_2 = base2_31c - T_pi
        T0_4 = base4_31c - T_pi

        # Also check CO2 at cessation (mean of first year vs 31-yr centered? Use year 0 for F0 jump)
        C0_2 = float(c2[0])
        C0_4 = float(c4[0])

        # Compute primary ZEC and dZEC curves
        zec2, zec4, dzec, dzec_norm = {}, {}, {}, {}
        iv_sd = {}
        all_eval = EVAL_YEARS_ALL9 + EVAL_YEARS_8 + EVAL_YEARS_LONG3
        for y in all_eval:
            z2 = eval_zec_at_year(t2_s, b2, base2_31c, y, half_w=15)
            z4 = eval_zec_at_year(t4_s, b4, base4_31c, y, half_w=15)
            zec2[y] = z2
            zec4[y] = z4
            dzec[y] = float(z4 - z2) if (np.isfinite(z2) and np.isfinite(z4)) else np.nan
            dzec_norm[y] = float((z4 - z2) / (T0_4 - T0_2)) if np.isfinite(dzec[y]) else np.nan
            sd_s, sd_no = picontrol_iv_sd(tp, y, base_hw=15, eval_hw=15)
            # If piControl is too short for 31-yr windows at large y (e.g. NorESM2-LM, n=250 at y=250), use max available lag <= y
            iv_flag = "exact"
            if not np.isfinite(sd_s) and y >= 200:
                max_lag = len(tp) - 62  # ensure >= 30 sliding windows for reliable SD
                if max_lag >= 50:
                    sd_s, sd_no = picontrol_iv_sd(tp, max_lag, base_hw=15, eval_hw=15)
                    iv_flag = f"lag{max_lag}"
            iv_sd[y] = {"zec_sd_slide": sd_s, "dzec_sd_slide": float(np.sqrt(2.0) * sd_s) if np.isfinite(sd_s) else np.nan,
                        "dzec_sd_nonoverlap": float(np.sqrt(2.0) * sd_no) if np.isfinite(sd_no) else np.nan,
                        "iv_source": iv_flag}

        # Carbon budget (GtC relative to branch start yr 0)
        def get_cum_flux(exp_name, var_key, pi_subtract=False):
            if var_key not in exps[exp_name]:
                return None
            arr = np.array(exps[exp_name][var_key], dtype=float)
            if pi_subtract and var_key in exps["esm-piControl"]:
                arr = arr - float(np.mean(exps["esm-piControl"][var_key]))
            return np.concatenate([[0.0], np.cumsum(arr[:-1])])

        def get_stock_anom(exp_name, var_key):
            if var_key not in exps[exp_name]:
                return None
            arr = np.array(exps[exp_name][var_key], dtype=float)
            return arr - arr[0]

        cbud = {}
        for lbl, exp_name, c_arr in [("2C", "esm-up2p0-gwl2p0", c2), ("4C", "esm-up2p0-gwl4p0", c4)]:
            dCatm = (c_arr - c_arr[0]) * GTC_PER_PPM
            dCocn_raw = get_cum_flux(exp_name, "fgco2_GtC_yr", pi_subtract=False)
            dCocn_pid = get_cum_flux(exp_name, "fgco2_GtC_yr", pi_subtract=True)
            dClnd_nbp = get_cum_flux(exp_name, "nbp_GtC_yr", pi_subtract=False)
            dClnd_stk = get_stock_anom(exp_name, "cLand_GtC")
            cv = get_stock_anom(exp_name, "cVeg_GtC")
            cs = get_stock_anom(exp_name, "cSoil_GtC")
            dClnd_vs = (cv + cs) if (cv is not None and cs is not None) else None
            # Best closed land carbon estimate (priority: cLand stock > cVeg+cSoil > nbp > budget residual)
            if m == "EC-Earth3-ESM-1" and dClnd_stk is not None:
                dClnd_best, src = dClnd_stk, "cLand_stock"
            elif m == "IPSL-CM6-ESMCO2" and dClnd_stk is not None:
                dClnd_best, src = dClnd_stk, "cLand_stock"
            elif m == "ACCESS-ESM1-5" and dClnd_vs is not None:
                dClnd_best, src = dClnd_vs, "cVeg+cSoil"
            elif dClnd_nbp is not None:
                dClnd_best, src = dClnd_nbp, "cum_nbp"
            else:
                dClnd_best, src = -(dCatm + dCocn_raw), "budget_residual"
            # Budget residual at yr 250 using best land estimate
            resid_250 = float(dCatm[250] + dCocn_raw[250] + dClnd_best[250])
            cbud[lbl] = {
                "dCatm": dCatm, "dCocn": dCocn_raw, "dCocn_pid": dCocn_pid,
                "dClnd_best": dClnd_best, "dClnd_src": src,
                "dClnd_nbp": dClnd_nbp, "dClnd_stk": dClnd_stk, "dClnd_vs": dClnd_vs,
                "resid_250_GtC": resid_250,
            }

        # AMOC if available
        amoc_info = None
        if "amoc_Sv" in tip["models"][m]:
            am2 = np.array(tip["models"][m]["amoc_Sv"].get("esm-up2p0-gwl2p0", []), dtype=float)
            am4 = np.array(tip["models"][m]["amoc_Sv"].get("esm-up2p0-gwl4p0", []), dtype=float)
            amp = np.array(tip["models"][m]["amoc_Sv"].get("esm-piControl", []), dtype=float)
            if len(am2) > 260 and len(am4) > 260 and len(amp) > 10:
                amoc_pi = float(np.mean(amp))
                amoc_info = {
                    "pi_Sv": amoc_pi,
                    "2C_y0": float(np.mean(am2[:11])),
                    "2C_y250": float(np.mean(am2[235:266])),
                    "4C_y0": float(np.mean(am4[:11])),
                    "4C_y250": float(np.mean(am4[235:266])),
                    "dAMOC_2C": float(np.mean(am2[235:266]) - amoc_pi),
                    "dAMOC_4C": float(np.mean(am4[235:266]) - amoc_pi),
                    "ddAMOC_250": float(np.mean(am4[235:266]) - np.mean(am2[235:266])),
                }

        data_m[m] = {
            "tp": tp, "tr": tr, "t2": t2, "t4": t4, "t2_s": t2_s, "t4_s": t4_s,
            "cp": cp, "cr": cr, "c2": c2, "c4": c4, "c2_s": c2_s, "c4_s": c4_s,
            "b2": b2, "b4": b4, "T_pi": T_pi, "pi_slope_K_yr": pi_slope, "C_pi": C_pi,
            "base2_31c": base2_31c, "base4_31c": base4_31c, "T0_2": T0_2, "T0_4": T0_4,
            "C0_2": C0_2, "C0_4": C0_4, "zec2": zec2, "zec4": zec4, "dzec": dzec,
            "dzec_norm": dzec_norm, "iv_sd": iv_sd, "cbud": cbud, "amoc": amoc_info,
        }
        print(f"  {m:16s} b=({b2:3d},{b4:3d}) GWL=({T0_2:.2f},{T0_4:.2f})K "
              f"C0=({C0_2:.0f},{C0_4:.0f})ppm | ZEC50=({zec2[50]:+.2f},{zec4[50]:+.2f}) "
              f"dZEC(50,150,250)=({dzec[50]:+.2f},{dzec[150]:+.2f},{dzec[250]:+.2f})K "
              f"±{iv_sd[250]['dzec_sd_slide']:.2f} | norm250={dzec_norm[250]:+.3f} K/K")

    # Summary statistics across horizons
    print("\n=== 3. MULTI-MODEL SUMMARY: ZEC(2C), ZEC(4C), dZEC(4C-2C), S(dZEC/dT0) ===")
    summary_horizons = {}
    for y in EVAL_YEARS_ALL9 + EVAL_YEARS_8 + EVAL_YEARS_LONG3:
        s2 = summarize_ensemble([data_m[m]["zec2"][y] for m in MODELS])
        s4 = summarize_ensemble([data_m[m]["zec4"][y] for m in MODELS])
        sdz = summarize_ensemble([data_m[m]["dzec"][y] for m in MODELS])
        snorm = summarize_ensemble([data_m[m]["dzec_norm"][y] for m in MODELS])
        # Pooled IV SD of ensemble mean (assuming independent internal variability across models)
        ivs = [data_m[m]["iv_sd"][y]["dzec_sd_slide"] for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
        iv_mean_sd = float(np.sqrt(np.sum(np.square(ivs))) / len(ivs)) if ivs else np.nan
        # Leave-one-out range of mean dZEC
        dz_vals = [data_m[m]["dzec"][y] for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
        if len(dz_vals) >= 3:
            loo = [float(np.mean(dz_vals[:i] + dz_vals[i+1:])) for i in range(len(dz_vals))]
            loo_min, loo_max = min(loo), max(loo)
        else:
            loo_min, loo_max = np.nan, np.nan
        summary_horizons[str(y)] = {
            "ZEC_2C": s2, "ZEC_4C": s4, "dZEC": sdz, "dZEC_per_K": snorm,
            "iv_sd_ensemble_mean": iv_mean_sd,
            "loo_mean_range": [loo_min, loo_max],
        }
        print(f"  yr {y:3d} (n={sdz['n']}): ZEC2={s2['mean']:+.3f}±{s2['sd']:.3f} [{s2['min']:+.2f},{s2['max']:+.2f}] | "
              f"ZEC4={s4['mean']:+.3f}±{s4['sd']:.3f} [{s4['min']:+.2f},{s4['max']:+.2f}] | "
              f"dZEC={sdz['mean']:+.3f}±{sdz['sd']:.3f} (IV={iv_mean_sd:.3f}, med={sdz['median']:+.3f}, "
              f"[{sdz['min']:+.2f},{sdz['max']:+.2f}], pos={sdz['n_pos']}/{sdz['n']}, p={sdz['p_binom_gt0']:.4f}) | "
              f"S={snorm['mean']:+.3f}±{snorm['sd']:.3f} K/K")

    # ------------------------------------------------------------------
    # 4. Exact Two-Layer EBM Decomposition (Multiple Parameter Variants + RF Sensitivity)
    # ------------------------------------------------------------------
    def decompose_all(param_dict, rf_mode="meinshausen2020", label=""):
        res_m = {}
        for m in MODELS:
            dm = data_m[m]
            p = param_dict[m]
            lam, gam, C_ml, C_deep, eps = p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"]
            F2x = p.get("F2x", 3.70)
            C_pi = dm["C_pi"]
            b2, b4 = dm["b2"], dm["b4"]

            def rf_fn(C):
                if rf_mode == "meinshausen2020":
                    return rf_meinshausen2020_co2(C, C_pi)
                elif rf_mode == "etminan2016":
                    return rf_etminan2016_co2(C, C_pi)
                elif rf_mode == "log_model_F2x":
                    return rf_log_co2(C, C_pi, F2x=F2x)
                elif rf_mode == "log_3.7":
                    return rf_log_co2(C, C_pi, F2x=3.70)
                raise ValueError(rf_mode)

            F2_tot = rf_fn(dm["c2_s"])
            F4_tot = rf_fn(dm["c4_s"])
            F2_const = F2_tot.copy()
            F2_const[b2:] = F2_tot[b2]
            F4_const = F4_tot.copy()
            F4_const[b4:] = F4_tot[b4]
            F2_draw = F2_tot - F2_const
            F4_draw = F4_tot - F4_const

            # Counterfactual: 4C branch has SAME fractional CO2 drawdown as 2C branch (under pure log RF!)
            n_common = min(len(dm["c2"]), len(dm["c4"]))
            frac_ratio_2 = dm["c2"][:n_common] / dm["c2"][0]
            frac_ratio_4 = dm["c4"][:n_common] / dm["c4"][0]
            # Pure log drawdown forcing for 2C and 4C using model-matching alpha at C0_2
            # Wait: decompose F4_draw - F2_draw EXACTLY as:
            #   F4_draw - F2_draw = [F4_draw - rf_log_same_alpha(C4/C4_0)] + [rf_log_same_alpha(C4/C4_0) - rf_log_same_alpha(C2/C2_0)]
            #                     + [rf_log_same_alpha(C2/C2_0) - F2_draw]
            # Equivalently, define F4_draw_samefrac = rf_fn(C0_4 * frac_ratio_2) - rf_fn(C0_4)
            # Then:
            #   (a) nonlog_effect  = [rf_fn(C0_4 * frac_ratio_2) - rf_fn(C0_4)] - F2_draw[:n_common]
            #       (difference purely from C0_4 > C0_2 in state-dep CO2 RF at IDENTICAL fractional drawdown!)
            #   (b) sink_sat_effect = F4_draw[:n_common] - [rf_fn(C0_4 * frac_ratio_2) - rf_fn(C0_4)]
            #       (difference purely from C4/C4_0 != C2/C2_0, evaluated at C0_4!)
            # Check sum: nonlog + sink_sat = F4_draw - F2_draw identically!
            C4_samefrac = np.concatenate([dm["c4_s"][:b4], dm["c4"][0] * frac_ratio_2])
            F4_draw_samefrac = rf_fn(C4_samefrac) - F4_const[:b4 + n_common]
            F2_draw_cmp = np.concatenate([np.zeros(b4), F2_draw[b2:b2 + n_common]])
            F_nonlog = F4_draw_samefrac - F2_draw_cmp
            F_sinksat = F4_draw[:b4 + n_common] - F4_draw_samefrac

            # Split sink_sat into LAND vs OCEAN carbon-sink saturation!
            # Fractional drawdown f_b(t) = -(dC_land_b + dC_ocn_b) / C_atm0_b
            # Counterfactual C4 with 2C fractional LAND uptake: dC_land_4_cf = (dC_land_2 / C_atm0_2) * C_atm0_4
            # Wait: ocean uptake is also responsive, so this is a direct first-order bookkeeping attribution:
            Catm0_2 = dm["c2"][0] * GTC_PER_PPM
            Catm0_4 = dm["c4"][0] * GTC_PER_PPM
            cb2, cb4 = dm["cbud"]["2C"], dm["cbud"]["4C"]
            dL_frac_diff = cb4["dClnd_best"][:n_common] / Catm0_4 - cb2["dClnd_best"][:n_common] / Catm0_2
            dO_frac_diff = cb4["dCocn"][:n_common] / Catm0_4 - cb2["dCocn"][:n_common] / Catm0_2
            # Reconstructed C4 replacing only land fractional uptake with 2C's (holding ocean at 4C)
            C4_land_cf_br = dm["c4"][:n_common] + dL_frac_diff * Catm0_4 / GTC_PER_PPM
            # Ensure positive concentration
            C4_land_cf_br = np.maximum(C4_land_cf_br, 100.0)
            F_land_sat = np.concatenate([np.zeros(b4), rf_fn(dm["c4"][:n_common]) - rf_fn(C4_land_cf_br)])
            F_ocn_sat_resid = F_sinksat - F_land_sat  # ocean + tiny budget residual

            # Run exact 2-layer EBM on every component
            T2_tot, Td2_tot, N2_tot = run_ebm_exact(F2_tot, lam, gam, C_ml, C_deep, eps)
            T2_thm, _, _ = run_ebm_exact(F2_const, lam, gam, C_ml, C_deep, eps)
            T2_crb, _, _ = run_ebm_exact(F2_draw, lam, gam, C_ml, C_deep, eps)

            T4_tot, Td4_tot, N4_tot = run_ebm_exact(F4_tot, lam, gam, C_ml, C_deep, eps)
            T4_thm, _, _ = run_ebm_exact(F4_const, lam, gam, C_ml, C_deep, eps)
            T4_crb, _, _ = run_ebm_exact(F4_draw, lam, gam, C_ml, C_deep, eps)

            T_nonlog, _, _ = run_ebm_exact(F_nonlog, lam, gam, C_ml, C_deep, eps)
            T_sinksat, _, _ = run_ebm_exact(F_sinksat, lam, gam, C_ml, C_deep, eps)
            T_land_sat, _, _ = run_ebm_exact(F_land_sat, lam, gam, C_ml, C_deep, eps)
            T_ocn_sat, _, _ = run_ebm_exact(F_ocn_sat_resid, lam, gam, C_ml, C_deep, eps)

            # Verify exact linearity
            lin_err = max(
                float(np.max(np.abs(T2_tot - (T2_thm + T2_crb)))),
                float(np.max(np.abs(T4_tot - (T4_thm + T4_crb)))),
            )
            assert lin_err < 1e-10, f"Linearity check failed for {m}: {lin_err}"

            # Evaluate ZEC components using the EXACT same 31-yr centered windows!
            def z(arr, b):
                base = centered_window_mean(arr, b, 15)
                return {y: eval_zec_at_year(arr, b, base, y, half_w=15) for y in EVAL_YEARS_ALL9 + EVAL_YEARS_8 + EVAL_YEARS_LONG3}

            z2_tot, z2_thm, z2_crb = z(T2_tot, b2), z(T2_thm, b2), z(T2_crb, b2)
            z4_tot, z4_thm, z4_crb = z(T4_tot, b4), z(T4_thm, b4), z(T4_crb, b4)
            z_nl, z_ss, z_ls, z_os = z(T_nonlog, b4), z(T_sinksat, b4), z(T_land_sat, b4), z(T_ocn_sat, b4)

            comp_y = {}
            for y in EVAL_YEARS_ALL9 + EVAL_YEARS_8 + EVAL_YEARS_LONG3:
                if not np.isfinite(dm["dzec"][y]):
                    continue
                d_tot = z4_tot[y] - z2_tot[y]
                d_thm = z4_thm[y] - z2_thm[y]
                d_crb = z4_crb[y] - z2_crb[y]
                d_res = dm["dzec"][y] - d_tot
                comp_y[y] = {
                    "esm_2C": dm["zec2"][y], "esm_4C": dm["zec4"][y], "esm_dZEC": dm["dzec"][y],
                    "ebm_2C": z2_tot[y], "thm_2C": z2_thm[y], "crb_2C": z2_crb[y],
                    "ebm_4C": z4_tot[y], "thm_4C": z4_thm[y], "crb_4C": z4_crb[y],
                    "ebm_dZEC": d_tot, "d_thm": d_thm, "d_crb": d_crb,
                    "d_nonlog": z_nl[y], "d_sinksat": z_ss[y],
                    "d_land_sat": z_ls[y], "d_ocn_sat": z_os[y],
                    "d_resid": d_res,
                    "resid_2C": dm["zec2"][y] - z2_tot[y],
                    "resid_4C": dm["zec4"][y] - z4_tot[y],
                }
            res_m[m] = {
                "linearity_err_K": lin_err,
                "T0_2_ebm": float(centered_window_mean(T2_tot, b2, 15)),
                "T0_4_ebm": float(centered_window_mean(T4_tot, b4, 15)),
                "F0_2": float(F2_tot[b2]), "F0_4": float(F4_tot[b4]),
                "dF_draw_2_y250": float(F2_tot[b2 + 250] - F2_tot[b2]),
                "dF_draw_4_y250": float(F4_tot[b4 + 250] - F4_tot[b4]),
                "N2_y0": float(N2_tot[b2]), "N2_y250": float(N2_tot[b2 + 250]),
                "N4_y0": float(N4_tot[b4]), "N4_y250": float(N4_tot[b4 + 250]),
                "by_year": comp_y,
                "T2_tot": T2_tot, "T4_tot": T4_tot, "N2_tot": N2_tot, "N4_tot": N4_tot,
                "F2_tot": F2_tot, "F4_tot": F4_tot,
            }
        # Print year 50, 150, 250 multi-model mean summary
        print(f"\n--- Decomposition [{label}] (RF={rf_mode}) ---")
        for y in [50, 100, 150, 250]:
            vals = [res_m[m]["by_year"][y] for m in MODELS if y in res_m[m]["by_year"]]
            def ms(k):
                a = np.array([v[k] for v in vals])
                return f"{np.mean(a):+.3f}±{np.std(a,ddof=1):.3f}"
            print(f"  yr {y:3d}: ESM={ms('esm_dZEC')} | EBM={ms('ebm_dZEC')} | "
                  f"thm={ms('d_thm')} | crb={ms('d_crb')} "
                  f"[nl={ms('d_nonlog')}, land={ms('d_land_sat')}, ocn={ms('d_ocn_sat')}] | resid={ms('d_resid')}")
        return res_m

    # Variant A: Model-specific CMIP6 abrupt-4xCO2 fits (Meinshausen 2020)
    dec_A = decompose_all(ebm_cmip, rf_mode="meinshausen2020", label="A: CMIP6 abrupt-4xCO2 fits")
    # Variant A-etm: Etminan 2016 RF
    dec_A_etm = decompose_all(ebm_cmip, rf_mode="etminan2016", label="A-etm: CMIP6 fits + Etminan 2016")
    # Variant A-log: pure log RF with model-specific F2x
    dec_A_log = decompose_all(ebm_cmip, rf_mode="log_model_F2x", label="A-log: CMIP6 fits + pure log model F2x")

    # Variant A-150: uniform 150-yr CMIP6 abrupt-4xCO2 fits across ALL 9 models (Geoffroy 2013 window)
    ebm_cmip_150 = {}
    for m in MODELS:
        cd = cmip["models"][m]
        fw = fit_cmip6_abrupt4xco2(np.array(cd["tas"], dtype=float), np.array(cd["N"], dtype=float), max_years=150)
        fw["cmip6_model"] = cd["cmip6_model"]
        ebm_cmip_150[m] = fw
    dec_A150 = decompose_all(ebm_cmip_150, rf_mode="meinshausen2020", label="A-150: Uniform 150-yr CMIP6 fits")

    # Variant B: TIPMIP-direct lambda_0 fit (keeping C_ml, C_deep, gam, eps from CMIP6)
    print("\n=== 4b. TIPMIP-DIRECT LAMBDA_0 CALIBRATION (OUT-OF-SAMPLE CHECK ON 4C!) ===")
    tip_params = {}
    tip_oos = {}
    for m in MODELS:
        dm = data_m[m]
        F_r = rf_meinshausen2020_co2(dm["cr"], dm["C_pi"])
        F_2 = rf_meinshausen2020_co2(dm["c2"], dm["C_pi"])
        F_4 = rf_meinshausen2020_co2(dm["c4"], dm["C_pi"])
        Tr_o = dm["tr"] - dm["T_pi"]
        T2_o = dm["t2"] - dm["T_pi"]
        T4_o = dm["t4"] - dm["T_pi"]
        # Train on ramp + 2C ONLY, test out-of-sample on 4C!
        fit_oos = fit_tipmip_lambda(F_r, F_2, F_4, Tr_o, T2_o, T4_o, dm["b2"], dm["b4"],
                                    ebm_cmip[m], fit_gam=False, train_only_2c=True)
        fit_all = fit_tipmip_lambda(F_r, F_2, F_4, Tr_o, T2_o, T4_o, dm["b2"], dm["b4"],
                                    ebm_cmip[m], fit_gam=False, train_only_2c=False)
        fit_all["F2x"] = ebm_cmip[m]["F2x"]
        tip_params[m] = fit_all
        tip_oos[m] = fit_oos
        print(f"  {m:16s}: lam_CMIP6={ebm_cmip[m]['lam']:+.3f} -> lam_2C={fit_oos['lam']:+.3f} (OOS 4C rmse={fit_oos['rmse_4c']:.3f}K) "
              f"| lam_all={fit_all['lam']:+.3f} (rmse ramp={fit_all['rmse_ramp']:.3f}, 2C={fit_all['rmse_2c']:.3f}, 4C={fit_all['rmse_4c']:.3f}K)")
    dec_B = decompose_all(tip_params, rf_mode="meinshausen2020", label="B: TIPMIP-calibrated lambda_0")

    # Variant C: Common ensemble-mean parameters
    dec_C = decompose_all({m: common_params for m in MODELS}, rf_mode="meinshausen2020", label="C: Common ensemble-mean EBM")
    # Variant D: UKESM1.0-LL Armour 2024 parameters (used in Gibbs et al. 2026)
    dec_D = decompose_all({m: ukesm_armour for m in MODELS}, rf_mode="log_3.7", label="D: Common Armour2024 (UKESM1.0-LL, log F2x=3.7)")

    print("\n=== 4c. AMOC AT 26.5N SUMMARY (8 MODELS) ===")
    for m in MODELS:
        if data_m[m]["amoc"] is not None:
            a = data_m[m]["amoc"]
            print(f"  [AMOC] {m:16s}: pi={a['pi_Sv']:.2f} | 2C y0={a['2C_y0']:.2f} -> y250={a['2C_y250']:.2f} ({a['dAMOC_2C']:+.2f}) | 4C y0={a['4C_y0']:.2f} -> y250={a['4C_y250']:.2f} ({a['dAMOC_4C']:+.2f}) | diff={a['ddAMOC_250']:+.2f} Sv")
    print("\n=== 5. PER-MODEL YEAR-250 DECOMPOSITION (Variant A: CMIP6 fits, Meinshausen 2020) ===")
    print(f"  {'Model':16s} {'ZEC2':>6s} {'ZEC4':>6s} {'dZEC':>6s} {'EBM':>6s} {'d_thm':>6s} {'d_crb':>6s} {'d_nl':>6s} {'d_lnd':>6s} {'d_ocn':>6s} {'resid':>6s} {'IV_sd':>6s}")
    for m in MODELS:
        v = dec_A[m]["by_year"][250]
        iv = data_m[m]["iv_sd"][250]["dzec_sd_slide"]
        print(f"  {m:16s} {v['esm_2C']:+6.2f} {v['esm_4C']:+6.2f} {v['esm_dZEC']:+6.2f} "
              f"{v['ebm_dZEC']:+6.2f} {v['d_thm']:+6.2f} {v['d_crb']:+6.2f} "
              f"{v['d_nonlog']:+6.2f} {v['d_land_sat']:+6.2f} {v['d_ocn_sat']:+6.2f} {v['d_resid']:+6.2f} {iv:6.2f}")

    # ------------------------------------------------------------------
    # 6. Carbon budget summary + AMOC & Cross-model correlations
    # ------------------------------------------------------------------
    print("\n=== 6. CARBON BUDGET AT YEAR 250 (GtC) & FRACTIONAL CO2 DRAWDOWN ===")
    cb_table = {}
    for m in MODELS:
        dm = data_m[m]
        c2, c4 = dm["cbud"]["2C"], dm["cbud"]["4C"]
        f2 = 1.0 - dm["c2"][250] / dm["c2"][0]
        f4 = 1.0 - dm["c4"][250] / dm["c4"][0]
        cb_table[m] = {
            "C0_2_ppm": float(dm["c2"][0]), "C0_4_ppm": float(dm["c4"][0]),
            "dC_2_ppm": float(dm["c2"][250] - dm["c2"][0]), "dC_4_ppm": float(dm["c4"][250] - dm["c4"][0]),
            "f_draw_2": float(f2), "f_draw_4": float(f4), "df_draw": float(f4 - f2),
            "2C_dCatm": float(c2["dCatm"][250]), "2C_dCocn": float(c2["dCocn"][250]),
            "2C_dClnd": float(c2["dClnd_best"][250]), "2C_lnd_src": c2["dClnd_src"],
            "2C_resid": c2["resid_250_GtC"],
            "4C_dCatm": float(c4["dCatm"][250]), "4C_dCocn": float(c4["dCocn"][250]),
            "4C_dClnd": float(c4["dClnd_best"][250]), "4C_lnd_src": c4["dClnd_src"],
            "4C_resid": c4["resid_250_GtC"],
            "dClnd_shift_GtC": float(c4["dClnd_best"][250] - c2["dClnd_best"][250]),
        }
        print(f"  {m:16s} fdraw=({100*f2:4.1f}%,{100*f4:4.1f}%) | "
              f"2C:(A={c2['dCatm'][250]:+6.1f},O={c2['dCocn'][250]:+6.1f},L={c2['dClnd_best'][250]:+6.1f},res={c2['resid_250_GtC']:+5.1f}) | "
              f"4C:(A={c4['dCatm'][250]:+6.1f},O={c4['dCocn'][250]:+6.1f},L={c4['dClnd_best'][250]:+6.1f},res={c4['resid_250_GtC']:+5.1f}) [{c4['dClnd_src']}]")

    print("\n=== 7. CROSS-MODEL CORRELATIONS AT YEAR 250 (n=9) ===")
    corr_out = {}
    dz250 = np.array([data_m[m]["dzec"][250] for m in MODELS])
    for name, vec in [
        ("d_thm_A", [dec_A[m]["by_year"][250]["d_thm"] for m in MODELS]),
        ("d_crb_A", [dec_A[m]["by_year"][250]["d_crb"] for m in MODELS]),
        ("d_land_sat_A", [dec_A[m]["by_year"][250]["d_land_sat"] for m in MODELS]),
        ("d_ocn_sat_A", [dec_A[m]["by_year"][250]["d_ocn_sat"] for m in MODELS]),
        ("d_nonlog_A", [dec_A[m]["by_year"][250]["d_nonlog"] for m in MODELS]),
        ("ebm_dZEC_A", [dec_A[m]["by_year"][250]["ebm_dZEC"] for m in MODELS]),
        ("ebm_dZEC_B", [dec_B[m]["by_year"][250]["ebm_dZEC"] for m in MODELS]),
        ("df_draw", [cb_table[m]["df_draw"] for m in MODELS]),
        ("ECS_CMIP6", [ebm_cmip[m]["ECS"] for m in MODELS]),
        ("lam_CMIP6", [ebm_cmip[m]["lam"] for m in MODELS]),
        ("C0_4_ppm", [cb_table[m]["C0_4_ppm"] for m in MODELS]),
    ]:
        r, p = pearsonr(dz250, vec)
        rs, ps = spearmanr(dz250, vec)
        corr_out[name] = {"r": float(r), "p": float(p), "rho": float(rs), "p_spearman": float(ps)}
        print(f"  corr(dZEC_250, {name:14s}): r={r:+.3f} (p={p:.4f}), rho={rs:+.3f} (p={ps:.4f})")

    # Sensitivity correlations: uniform 150-yr (n=9), A no-NorESM (n=8), B (n=9 and n=8), C (n=9)
    mods8 = [m for m in MODELS if m != "NorESM2-LM"]
    dz8 = np.array([data_m[m]["dzec"][250] for m in mods8])
    sens_corrs = {}
    for tag, dec_obj, mlist, dzv in [
        ("A_full_n9", dec_A, MODELS, dz250),
        ("A_full_no_NorESM_n8", dec_A, mods8, dz8),
        ("A150_n9", dec_A150, MODELS, dz250),
        ("B_n9", dec_B, MODELS, dz250),
        ("B_no_NorESM_n8", dec_B, mods8, dz8),
        ("C_n9", dec_C, MODELS, dz250),
    ]:
        re_, pe_ = pearsonr(dzv, [dec_obj[m]["by_year"][250]["ebm_dZEC"] for m in mlist])
        rt_, pt_ = pearsonr(dzv, [dec_obj[m]["by_year"][250]["d_thm"] for m in mlist])
        sens_corrs[tag] = {"n": len(mlist), "r_ebm": float(re_), "p_ebm": float(pe_), "r_thm": float(rt_), "p_thm": float(pt_)}
        print(f"  [corr sens] {tag:22s}: r_ebm={re_:+.3f} (p={pe_:.4f}), r_thm={rt_:+.3f} (p={pt_:.4f})")
    corr_out["sensitivity_correlations_y250"] = sens_corrs

    # AMOC correlation on the 8 models with AMOC
    am_mods = [m for m in MODELS if data_m[m]["amoc"] is not None]
    r_am, p_am = pearsonr([data_m[m]["dzec"][250] for m in am_mods],
                          [data_m[m]["amoc"]["ddAMOC_250"] for m in am_mods])
    r_res_am, p_res_am = pearsonr([dec_A[m]["by_year"][250]["d_resid"] for m in am_mods],
                                  [data_m[m]["amoc"]["ddAMOC_250"] for m in am_mods])
    corr_out["ddAMOC_250_vs_dZEC"] = {"n": len(am_mods), "r": float(r_am), "p": float(p_am)}
    corr_out["ddAMOC_250_vs_d_resid_A"] = {"n": len(am_mods), "r": float(r_res_am), "p": float(p_res_am)}
    print(f"  corr(dZEC_250, ddAMOC_250, n={len(am_mods)}): r={r_am:+.3f} (p={p_am:.4f}) | vs resid_A: r={r_res_am:+.3f} (p={p_res_am:.4f})")

    # ------------------------------------------------------------------
    # 8. Protocol/Definition Sensitivity Table
    # ------------------------------------------------------------------
    print("\n=== 8. PROTOCOL & DEFINITION SENSITIVITY (MULTI-MODEL MEAN dZEC) ===")
    def run_def(base_mode, eval_hw, drift_corr=False, y_list=(50, 150, 250)):
        out = {}
        for y in y_list:
            vals = []
            for m in MODELS:
                dm = data_m[m]
                t2_s, t4_s = dm["t2_s"].copy(), dm["t4_s"].copy()
                if drift_corr:
                    t2_s = t2_s - dm["pi_slope_K_yr"] * np.arange(len(t2_s))
                    t4_s = t4_s - dm["pi_slope_K_yr"] * np.arange(len(t4_s))
                b2, b4 = dm["b2"], dm["b4"]
                def get_b(ts, b):
                    if base_mode == "31c": return np.mean(ts[b-15:b+16])
                    if base_mode == "31b": return np.mean(ts[b-31:b])
                    if base_mode == "20f": return np.mean(ts[b:b+20])
                    if base_mode == "11f": return np.mean(ts[b:b+11])
                    if base_mode == "yr0": return ts[b]
                bb2, bb4 = get_b(t2_s, b2), get_b(t4_s, b4)
                z2 = np.mean(t2_s[b2+y-eval_hw:b2+y+eval_hw+1]) - bb2
                z4 = np.mean(t4_s[b4+y-eval_hw:b4+y+eval_hw+1]) - bb4
                vals.append(z4 - z2)
            out[str(y)] = {"mean": float(np.mean(vals)), "sd": float(np.std(vals, ddof=1)),
                           "min": float(np.min(vals)), "max": float(np.max(vals))}
        return out

    sens_out = {}
    for label, bm, hw, dc in [
        ("31c_eval31_nodrift (PRIMARY)", "31c", 15, False),
        ("31c_eval31_piDrift", "31c", 15, True),
        ("31c_eval21_nodrift", "31c", 10, False),
        ("31c_eval11_nodrift", "31c", 5, False),
        ("31b_eval31_nodrift", "31b", 15, False),
        ("20f_eval21_nodrift (Gibbs2026-like)", "20f", 10, False),
        ("11f_eval21_nodrift", "11f", 10, False),
        ("yr0_eval31_nodrift", "yr0", 15, False),
    ]:
        so = run_def(bm, hw, dc)
        sens_out[label] = so
        print(f"  {label:36s}: y50={so['50']['mean']:+.3f}±{so['50']['sd']:.3f} | "
              f"y150={so['150']['mean']:+.3f}±{so['150']['sd']:.3f} | y250={so['250']['mean']:+.3f}±{so['250']['sd']:.3f}")

    # ------------------------------------------------------------------
    # 9. UKESM1.2 3-Member Multi-GWL Validation (1.5K - 5.0K, Gibbs et al. 2026 repo)
    # ------------------------------------------------------------------
    print("\n=== 9. UKESM1.2 3-MEMBER MULTI-GWL VALIDATION (15 RUNS) ===")
    uk_out = {}
    for gwl, sdict in uk["suites"].items():
        z50, z150, z250, ebm150, ebm250 = [], [], [], [], []
        for s, d in sdict.items():
            t = np.array(d["tas_K"], dtype=float)
            c = np.array(d["co2_GtC"], dtype=float)
            b = float(np.mean(t[:20]))
            z50.append(float(np.mean(t[40:60]) - b))
            z150.append(float(np.mean(t[140:160]) - b))
            z250.append(float(np.mean(t[240:260]) - b))
        uk_out[gwl] = {
            "Z50_mean": float(np.mean(z50)), "Z50_sd": float(np.std(z50, ddof=1)),
            "Z150_mean": float(np.mean(z150)), "Z150_sd": float(np.std(z150, ddof=1)),
            "Z250_mean": float(np.mean(z250)), "Z250_sd": float(np.std(z250, ddof=1)),
            "members_Z150": [round(x, 4) for x in z150],
            "members_Z250": [round(x, 4) for x in z250],
        }
        print(f"  {gwl}: Z50={np.mean(z50):+.3f}±{np.std(z50,ddof=1):.3f} | "
              f"Z150={np.mean(z150):+.3f}±{np.std(z150,ddof=1):.3f} | "
              f"Z250={np.mean(z250):+.3f}±{np.std(z250,ddof=1):.3f}")
    # Real 3-member dZEC(4K-2K) SD = sqrt(sd_2^2/3 + sd_4^2/3) for mean, sqrt(sd_2^2 + sd_4^2) for single pair!
    uk_dz_250 = uk_out["4.0K"]["Z250_mean"] - uk_out["2.0K"]["Z250_mean"]
    uk_dz_250_pair_sd = float(np.hypot(uk_out["2.0K"]["Z250_sd"], uk_out["4.0K"]["Z250_sd"]))
    uk_pi_sd = data_m["UKESM1-2"]["iv_sd"][250]["dzec_sd_slide"]
    print(f"  UKESM 3-member dZEC(4K-2K) at y250 = {uk_dz_250:+.3f} K; single-pair IV SD={uk_dz_250_pair_sd:.3f} K vs piControl estimate={uk_pi_sd:.3f} K")

    # ------------------------------------------------------------------
    # 9b. Approximate Ocean Heat Uptake Check from vertical_profiles/thetao
    # ------------------------------------------------------------------
    print("\n=== 9b. OCEAN HEAT UPTAKE CHECK: THETAO OHC vs 2-LAYER EBM N(t) ===")
    ohc_check = {}
    ohc_dict = tip.get("ohc_approx", {})
    for m in sorted(ohc_dict.keys()):
        ohc_check[m] = {}
        op = np.array(ohc_dict[m]["esm-piControl"]["ohc_hyp_GJm2"], dtype=float)
        op_u = np.array(ohc_dict[m]["esm-piControl"]["ohc_unif_GJm2"], dtype=float)
        drift_h = float(np.polyfit(np.arange(len(op)), op, 1)[0]) * 1e9 / SEC_PER_YR
        drift_u = float(np.polyfit(np.arange(len(op_u)), op_u, 1)[0]) * 1e9 / SEC_PER_YR
        for br, lbl in [("esm-up2p0-gwl2p0", "2C"), ("esm-up2p0-gwl4p0", "4C")]:
            oh = np.array(ohc_dict[m][br]["ohc_hyp_GJm2"], dtype=float)
            ou = np.array(ohc_dict[m][br]["ohc_unif_GJm2"], dtype=float)
            # Mean N (W m-2) over yr [0,30] and yr [200,250], piControl-drift-corrected
            def n_wm2(arr, s, e, dr):
                return float(np.polyfit(np.arange(e - s), arr[s:e], 1)[0]) * 1e9 / SEC_PER_YR - dr
            n_h_early, n_h_late = n_wm2(oh, 0, 30, drift_h), n_wm2(oh, 200, 250, drift_h)
            n_u_early, n_u_late = n_wm2(ou, 0, 30, drift_u), n_wm2(ou, 200, 250, drift_u)
            b = data_m[m]["b2"] if lbl == "2C" else data_m[m]["b4"]
            neb = dec_A[m]["N2_tot"] if lbl == "2C" else dec_A[m]["N4_tot"]
            ne_early, ne_late = float(np.mean(neb[b:b+30])), float(np.mean(neb[b+200:b+250]))
            ohc_check[m][lbl] = {
                "pi_drift_hyp_Wm2": drift_h,
                "thetao_hyp_y0_30": n_h_early, "thetao_hyp_y200_250": n_h_late,
                "thetao_unif_y0_30": n_u_early, "thetao_unif_y200_250": n_u_late,
                "ebmA_y0_30": ne_early, "ebmA_y200_250": ne_late,
            }
        c2, c4 = ohc_check[m]["2C"], ohc_check[m]["4C"]
        print(f"  {m:16s} (drift={c2['pi_drift_hyp_Wm2']:+.2f}): "
              f"2C y0-30={c2['thetao_hyp_y0_30']:.2f}[{c2['thetao_unif_y0_30']:.2f}] (EBM {c2['ebmA_y0_30']:.2f}) -> "
              f"y200-250={c2['thetao_hyp_y200_250']:.2f}[{c2['thetao_unif_y200_250']:.2f}] (EBM {c2['ebmA_y200_250']:.2f}) | "
              f"4C y0-30={c4['thetao_hyp_y0_30']:.2f}[{c4['thetao_unif_y0_30']:.2f}] (EBM {c4['ebmA_y0_30']:.2f}) -> "
              f"y200-250={c4['thetao_hyp_y200_250']:.2f}[{c4['thetao_unif_y200_250']:.2f}] (EBM {c4['ebmA_y200_250']:.2f}) | "
              f"N4/N2_late={c4['thetao_hyp_y200_250']/c2['thetao_hyp_y200_250']:.2f} (EBM {c4['ebmA_y200_250']/c2['ebmA_y200_250']:.2f})")

    # Also check NorESM2-LM CMIP6 fit sensitivity with fixed C_ml=8.0, eps=1.2
    noresm_fixed = None
    cd_nr = cmip["models"]["NorESM2-LM"]
    tas_nr, N_nr = np.array(cd_nr["tas"], dtype=float), np.array(cd_nr["N"], dtype=float)
    def resid_nr(p):
        lam, gam, C_deep, F4x = p
        A, B = ebm_matrix(lam, gam, 8.0, C_deep, 1.2)
        M = np.zeros((3, 3)); M[:2,:2] = A; M[:2,2] = B
        Ph, Po = expm(M*0.5), expm(M*1.0)
        z = Ph @ np.array([0., 0., F4x])
        Tm = np.empty(len(tas_nr)); Td = np.empty(len(tas_nr))
        Tm[0], Td[0] = z[0], z[1]
        for i in range(1, len(tas_nr)):
            z = Po @ z; Tm[i], Td[i] = z[0], z[1]
        Nm = F4x + lam*Tm - (1.2-1.0)*gam*(Tm - Td)
        return np.concatenate([(Tm - tas_nr)/0.15, (Nm - N_nr)/0.40])
    rn = least_squares(resid_nr, [-0.8, 0.7, 120.0, 6.2], bounds=([-2.5,0.2,30,4.5],[-0.2,2.0,300,10.0]))
    noresm_fixed = {"lam": float(rn.x[0]), "gam": float(rn.x[1]), "C_ml": 8.0, "C_deep": float(rn.x[2]), "eps": 1.2, "F4x": float(rn.x[3]), "F2x": float(rn.x[3]/2), "ECS": float(-(rn.x[3]/2)/rn.x[0])}
    print(f"  NorESM2-LM fixed(Cml=8,eps=1.2) check: { {k:round(v,3) for k,v in noresm_fixed.items()} }")
    ebm_cmip_nrfix = dict(ebm_cmip); ebm_cmip_nrfix["NorESM2-LM"] = noresm_fixed
    dec_A_nrfix = decompose_all(ebm_cmip_nrfix, rf_mode="meinshausen2020", label="A-nrfix: NorESM2-LM fixed(Cml=8,eps=1.2)")

    # ------------------------------------------------------------------
    # 10. Williams et al. (2025) Normalized Framework at yr 50, 100, 250
    # ------------------------------------------------------------------
    print("\n=== 10. WILLIAMS ET AL. (2025) NORMALIZED DECOMPOSITION (using EBM Variant A N/F) ===")
    williams_out = {}
    for y in [50, 100, 250]:
        williams_out[str(y)] = {}
        for br, lbl in [("2", "2C"), ("4", "4C")]:
            g_zec, g_thm, g_rad, g_crb, g_rf, g_linv = [], [], [], [], [], []
            for m in MODELS:
                dm = data_m[m]
                da = dec_A[m]
                p = ebm_cmip[m]
                b = dm["b2"] if br == "2" else dm["b4"]
                ts = dm["t2_s"] if br == "2" else dm["t4_s"]
                cs = dm["c2_s"] if br == "2" else dm["c4_s"]
                Fs = da["F2_tot"] if br == "2" else da["F4_tot"]
                Ns = da["N2_tot"] if br == "2" else da["N4_tot"]
                T0 = centered_window_mean(ts, b, 15) - dm["T_pi"]
                Tt = centered_window_mean(ts, b + y, 15) - dm["T_pi"]
                I0 = centered_window_mean(cs, b, 15) - dm["C_pi"]
                It = centered_window_mean(cs, b + y, 15) - dm["C_pi"]
                F0 = centered_window_mean(Fs, b, 15)
                Ft = centered_window_mean(Fs, b + y, 15)
                N0 = centered_window_mean(Ns, b, 15)
                Nt = centered_window_mean(Ns, b + y, 15)
                # Geometric identity: (T/T0) = [(T/F)/(T0/F0)] * [(F/I)/(F0/I0)] * (I/I0)
                # Thermal = (R/F)/(R0/F0) * (lam_eff^-1 / lam_eff0^-1), where R = F - N!
                R0, Rt = F0 - N0, Ft - Nt
                g_zec.append(Tt / T0)
                g_thm.append((Tt / Ft) / (T0 / F0))
                g_rad.append((Ft / It) / (F0 / I0))
                g_crb.append(It / I0)
                g_rf.append((Rt / Ft) / (R0 / F0))
                # Use EBM T to verify exact identity on lam_eff
                g_linv.append(((Tt / Rt) / (T0 / R0)))
            williams_out[str(y)][lbl] = {
                "geom_ZEC": summarize_ensemble(g_zec),
                "thermal": summarize_ensemble(g_thm),
                "radiative": summarize_ensemble(g_rad),
                "carbon": summarize_ensemble(g_crb),
                "R_over_F": summarize_ensemble(g_rf),
                "inv_lambda_eff": summarize_ensemble(g_linv),
            }
            print(f"  yr {y:3d} {lbl}: geomZEC={np.mean(g_zec):.3f}±{np.std(g_zec,ddof=1):.3f} | "
                  f"thm={np.mean(g_thm):.3f}±{np.std(g_thm,ddof=1):.3f} [R/F={np.mean(g_rf):.3f}, 1/lam={np.mean(g_linv):.3f}] | "
                  f"rad={np.mean(g_rad):.3f}±{np.std(g_rad,ddof=1):.3f} | carb={np.mean(g_crb):.3f}±{np.std(g_crb,ddof=1):.3f}")

    # ------------------------------------------------------------------
    # 11. Numerical Convergence Table (dt, Euler vs RK4 vs exact matrix exp)
    # ------------------------------------------------------------------
    print("\n=== 11. NUMERICAL CONVERGENCE TABLE (2-LAYER EBM INTEGRATION) ===")
    conv_table = []
    # Reference: exact matrix exponential with substeps=20 (dt=0.05 yr)
    ref_dz, ref_t = {}, {}
    for m in MODELS:
        dm = data_m[m]
        p = ebm_cmip[m]
        F2 = rf_meinshausen2020_co2(dm["c2_s"], dm["C_pi"])
        F4 = rf_meinshausen2020_co2(dm["c4_s"], dm["C_pi"])
        T2r, _, _ = run_ebm_exact(F2, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"], substeps=20)
        T4r, _, _ = run_ebm_exact(F4, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"], substeps=20)
        ref_t[m] = (T2r, T4r)
        b2, b4 = dm["b2"], dm["b4"]
        ref_dz[m] = (eval_zec_at_year(T4r, b4, centered_window_mean(T4r, b4, 15), 250)
                     - eval_zec_at_year(T2r, b2, centered_window_mean(T2r, b2, 15), 250))

    for scheme in ["euler", "rk4", "exact_pwl"]:
        for sub in [1, 2, 4, 8, 16]:
            if scheme == "exact_pwl" and sub > 8:
                continue
            max_T_err = 0.0
            max_dz_err = 0.0
            for m in MODELS:
                dm = data_m[m]
                p = ebm_cmip[m]
                F2 = rf_meinshausen2020_co2(dm["c2_s"], dm["C_pi"])
                F4 = rf_meinshausen2020_co2(dm["c4_s"], dm["C_pi"])
                fn = {"euler": run_ebm_euler, "rk4": run_ebm_rk4, "exact_pwl": run_ebm_exact}[scheme]
                T2, _, _ = fn(F2, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"], substeps=sub)
                T4, _, _ = fn(F4, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"], substeps=sub)
                max_T_err = max(max_T_err, float(np.max(np.abs(T2 - ref_t[m][0]))),
                                float(np.max(np.abs(T4 - ref_t[m][1]))))
                b2, b4 = dm["b2"], dm["b4"]
                dz = (eval_zec_at_year(T4, b4, centered_window_mean(T4, b4, 15), 250)
                      - eval_zec_at_year(T2, b2, centered_window_mean(T2, b2, 15), 250))
                max_dz_err = max(max_dz_err, abs(dz - ref_dz[m]))
            row = {"scheme": scheme, "dt_yr": 1.0 / sub, "substeps": sub,
                   "max_T_err_K": max_T_err, "max_dZEC250_err_K": max_dz_err}
            conv_table.append(row)
            print(f"  {scheme:10s} dt={1.0/sub:6.4f} yr: max|T-Tref|={max_T_err:.3e} K | max|dZEC250-ref|={max_dz_err:.3e} K")

    # ------------------------------------------------------------------
    # Save compact full results JSON
    # ------------------------------------------------------------------
    def clean_decomp(dec):
        return {
            m: {
                "linearity_err_K": dec[m]["linearity_err_K"],
                "T0_2_ebm": dec[m]["T0_2_ebm"], "T0_4_ebm": dec[m]["T0_4_ebm"],
                "F0_2": dec[m]["F0_2"], "F0_4": dec[m]["F0_4"],
                "dF_draw_2_y250": dec[m]["dF_draw_2_y250"],
                "dF_draw_4_y250": dec[m]["dF_draw_4_y250"],
                "N2_y0": dec[m]["N2_y0"], "N2_y250": dec[m]["N2_y250"],
                "N4_y0": dec[m]["N4_y0"], "N4_y250": dec[m]["N4_y250"],
                "by_year": {str(y): v for y, v in dec[m]["by_year"].items()},
            }
            for m in MODELS
        }

    # Add multi-model summary for Variant A/B/C/D at key years
    def decomp_summary(dec):
        out = {}
        for y in [20, 30, 50, 100, 150, 200, 250, 280, 300, 400, 480]:
            vals = [dec[m]["by_year"][y] for m in MODELS if y in dec[m]["by_year"]]
            if not vals:
                continue
            out[str(y)] = {k: summarize_ensemble([v[k] for v in vals])
                           for k in ["esm_dZEC", "ebm_dZEC", "d_thm", "d_crb", "d_nonlog", "d_sinksat", "d_land_sat", "d_ocn_sat", "d_resid", "thm_2C", "crb_2C", "thm_4C", "crb_4C", "resid_2C", "resid_4C"]}
        return out

    payload = {
        "models": MODELS,
        "cmip6_ebm_fits": ebm_cmip,
        "cmip6_fit_window_conv": ebm_conv_window,
        "common_ebm_params": common_params,
        "ukesm_armour_params": ukesm_armour,
        "tipmip_direct_fits": tip_params,
        "tipmip_oos_4C_check": tip_oos,
        "per_model_protocol": {
            m: {
                "b2": data_m[m]["b2"], "b4": data_m[m]["b4"],
                "T_pi_K": data_m[m]["T_pi"], "pi_slope_K_century": 100.0 * data_m[m]["pi_slope_K_yr"],
                "C_pi_ppm": data_m[m]["C_pi"],
                "T0_2_K": data_m[m]["T0_2"], "T0_4_K": data_m[m]["T0_4"],
                "C0_2_ppm": data_m[m]["C0_2"], "C0_4_ppm": data_m[m]["C0_4"],
                "zec2": {str(k): (None if not np.isfinite(v) else v) for k, v in data_m[m]["zec2"].items()},
                "zec4": {str(k): (None if not np.isfinite(v) else v) for k, v in data_m[m]["zec4"].items()},
                "dzec": {str(k): (None if not np.isfinite(v) else v) for k, v in data_m[m]["dzec"].items()},
                "dzec_norm": {str(k): (None if not np.isfinite(v) else v) for k, v in data_m[m]["dzec_norm"].items()},
                "iv_sd": {str(k): {kk: (vv if isinstance(vv, str) else (None if not np.isfinite(vv) else vv)) for kk, vv in v.items()} for k, v in data_m[m]["iv_sd"].items()},
                "amoc": data_m[m]["amoc"],
            }
            for m in MODELS
        },
        "summary_horizons": summary_horizons,
        "carbon_budget_y250": cb_table,
        "correlations_y250": corr_out,
        "protocol_sensitivity": sens_out,
        "ukesm12_3member": uk_out,
        "ukesm12_dzec_250_pair_sd": uk_dz_250_pair_sd,
        "williams2025_normalized": williams_out,
        "decomposition_A_summary": decomp_summary(dec_A),
        "decomposition_A_etm_summary": decomp_summary(dec_A_etm),
        "decomposition_A_log_summary": decomp_summary(dec_A_log),
        "decomposition_B_summary": decomp_summary(dec_B),
        "decomposition_C_summary": decomp_summary(dec_C),
        "decomposition_D_summary": decomp_summary(dec_D),
        "cmip6_ebm_fits_150yr": ebm_cmip_150,
        "decomposition_A150_summary": decomp_summary(dec_A150),
        "decomposition_A150_per_model": clean_decomp(dec_A150),
        "ohc_thetao_check": ohc_check,
        "noresm_fixed_cmip6_fit": noresm_fixed,
        "decomposition_A_nrfix_summary": decomp_summary(dec_A_nrfix),
        "decomposition_A_per_model": clean_decomp(dec_A),
        "decomposition_B_per_model": clean_decomp(dec_B),
        "convergence_ebm_dt": conv_table,
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(payload, fp, indent=2)
    print(f"\nSaved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
