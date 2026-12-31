#!/usr/bin/env python3
"""
PC-009916: Dependence of zero-emissions temperature commitment on prior warming
across TIPMIP Phase 1 Earth System Models:
  - 9 ESMs with raw annual NetCDF time series and full carbon/physical
    diagnostics from eikekoehn/TIPMIP_carbon_cycle (exact raw-annual 31c
    commitment, two-layer EBM decomposition, carbon-budget attribution,
    approximate thetao OHC, AMOC, and Williams 2025 diagnostics);
  - 10-model extension adding CNRM-ESM2-2 either directly from the raw annual
    Zenodo CSV (--cnrm-csv / data/GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv,
    when available on an unblocked network) or, as fallback when Zenodo returns
    HTTP 403 anti-bot restriction, from Jones et al. (2026) Figs. 3-4
    (exact common-filter LOWESS comparison + qualified 31c figure reconstruction
    with blind 8-model spectral/trough/zero-crossing resolution bounds).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 analyze_tipmip_zec.py [--cnrm-csv PATH] [--cnrm-b2 99] [--cnrm-b4 194]
"""
import argparse
import csv
import hashlib
import json
import os
import re
import numpy as np
from scipy.linalg import expm, svd, svdvals
from scipy.optimize import least_squares
from scipy.stats import binomtest, pearsonr, spearmanr, ttest_1samp, wilcoxon, t as tdist

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "analysis_outputs.json")
DEFAULT_CNRM_CSV = os.path.join(DATA_DIR, "GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv")

# Physical constants
SEC_PER_YR = 365.25 * 86400.0
GTC_PER_PPM = 2.124
N2O_PI_PPB = 270.0  # Fixed preindustrial N2O for pure-CO2 forcing

# 9 ESMs with full raw annual + carbon/physical diagnostics in tipmip_annual_data.json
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
MODELS_10 = MODELS + ["CNRM-ESM2-2"]

# 8 ESMs overlapping between tipmip_annual_data.json and Jones et al. (2026) Figs. 3-4
JONES_OVERLAP_8 = {
    "ACCESS-ESM1-5": (500, 500),
    "CESM2": (300, 300),
    "EC-Earth3-ESM-1": (300, 300),
    "GFDL-ESM2M": (500, 500),
    "GISSE2.1-G-CC2": (300, 300),
    "MIROC-ES2L": (300, 300),
    "NorESM2-LM": (300, 300),
    "UKESM1-2": (501, 501),
}


def lowess_1d(y, frac=0.20, it=3):
    """Exact Cleveland (1979) LOWESS matching statsmodels.lowess(..., frac=0.20, it=3)."""
    y = np.asarray(y, dtype=float)
    n = len(y)
    x = np.arange(n, dtype=float)
    r = min(n - 1, max(2, int(frac * n + 1e-10)))
    h = np.array([np.sort(np.abs(x - xi))[r] for xi in x])
    w = np.clip(np.abs((x[:, None] - x[None, :]) / np.maximum(h[:, None], 1e-12)), 0.0, 1.0)
    w = (1.0 - w ** 3) ** 3
    yest = np.zeros(n)
    delta = np.ones(n)
    for _ in range(it + 1):
        for i in range(n):
            wi = delta * w[i]
            b0 = np.sum(wi)
            b1 = np.sum(wi * x)
            b2 = np.sum(wi * y)
            b3 = np.sum(wi * x * y)
            b4 = np.sum(wi * x * x)
            den = b0 * b4 - b1 * b1
            yest[i] = ((b4 * b2 - b1 * b3) + (b0 * b3 - b1 * b2) * x[i]) / den
        if it == 0:
            break
        res = y - yest
        s = np.median(np.abs(res))
        if s < 1e-12:
            break
        delta = np.clip(res / (6.0 * s), -1.0, 1.0)
        delta = (1.0 - delta ** 2) ** 2
    return yest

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


def _parse_float_cell(val):
    if val is None:
        return np.nan
    s = str(val).strip().strip('"').strip("'")
    if not s or s.lower() in ("nan", "na", "n/a", "none", "null", "--", "-"):
        return np.nan
    try:
        x = float(s)
        return np.nan if (not np.isfinite(x) or abs(x) > 1e10) else x
    except ValueError:
        return np.nan


def _parse_year_cell(val):
    """Parse numeric year or ISO date string (YYYY-MM-DD / YYYY/MM/DD / YYYY-MM) to float year."""
    x = _parse_float_cell(val)
    if np.isfinite(x):
        return x
    if val is None:
        return np.nan
    s = str(val).strip().strip('"').strip("'")
    m = re.match(r"^(\d{1,4})[-/](\d{1,2})(?:[-/](\d{1,2}))?(?:[tT\s].*)?$", s)
    if m:
        yr = float(m.group(1))
        mo = float(m.group(2))
        dy = float(m.group(3)) if m.group(3) else 15.0
        return yr + (mo - 1.0 + (dy - 1.0) / 30.0) / 12.0
    return np.nan


def _classify_cnrm_column(col_name):
    c = re.sub(r"[^a-z0-9]+", "_", col_name.strip().lower()).strip("_")
    if not c or c in ("year", "yr", "years", "time", "t", "date", "dates", "index", "unnamed_0"):
        return None
    # Exclude ramp-down / reversal / non-2C/4C GWL branches and pre-smoothed/uncertainty columns
    if re.search(
        r"(?:^|_)(?:dn2p0|rampdown|ramp_down|down|rev|reversal|overshoot|50y|100y|"
        r"gwl1p5|gwl1|1p5|gwl3p0|gwl3|3p0|gwl5p0|gwl5|5p0|"
        r"lowess|smooth|smoothed|rolling|running|ma31|31yr|std|sd|err|error|ci|min|max)(?:_|$)",
        c,
    ):
        return None
    if re.search(r"(gwl4|gwl_4|4p0|4deg|4_deg|4_0deg|4_0_deg|4c|4_c|4_0c|4_0_c|4k|4_k|4_0k|4_0_k|stab4|zec4|ze4|branch_4)", c):
        return "4c"
    if re.search(r"(gwl2|gwl_2|2deg|2_deg|2_0deg|2_0_deg|2c|2_c|2_0c|2_0_c|2k|2_k|2_0k|2_0_k|stab2|zec2|ze2|branch_2)", c):
        return "2c"
    if re.search(r"(?<!up)2p0", c):
        return "2c"
    if re.search(r"(picontrol|pi_control|pi_ctrl|pictrl|preindustrial|pre_industrial|^pi$|_pi$|control)", c):
        return "pi"
    if re.search(r"(up2p0|ramp|up_2|esm_up|emission|forcing)", c):
        return "ramp"
    return None


def _is_time_col_name(col_name):
    c = re.sub(r"[^a-z0-9]+", "_", col_name.strip().lower()).strip("_")
    return bool(re.match(r"^(year|yr|years|time|t|date|dates)(_[a-z0-9_]+)?$", c))


def _is_numeric_row(row):
    n_num = sum(1 for cell in row if np.isfinite(_parse_year_cell(cell)))
    return n_num >= max(1, len(row) // 3)


def load_cnrm_annual_csv(csv_path, b2=None, b4=None, col_pi=None, col_ramp=None, col_2c=None, col_4c=None):
    """
    Parse annual GMSAT CSV/ASCII file for CNRM-ESM2-2 (e.g. Bossert 2025 Zenodo
    record 17055322 GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv).

    Supports:
      - Wide columnar CSV/TSV/semicolon/whitespace tables (branches starting at
        row 0, offset-aligned with leading NaNs/blanks, or paired with separate
        per-experiment year/time/ISO-date columns),
      - Optional leading metadata preamble lines and non-numeric units sub-header rows,
      - Transposed row-oriented tables (one experiment per row),
      - Tidy long-format tables (experiment, year/date, value) with year-offset inference.
    """
    h = hashlib.sha256()
    with open(csv_path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    sha256 = h.hexdigest()

    with open(csv_path, "r", encoding="utf-8-sig", newline="") as fp:
        raw_lines = [ln for ln in fp if ln.strip() and not ln.lstrip().startswith("#")]
    if len(raw_lines) < 3:
        raise ValueError(f"CNRM CSV {csv_path} has too few data lines ({len(raw_lines)}).")

    # Detect delimiter from the first line with >=3 fields (skipping 1-2 col metadata preamble if present)
    delim = None
    start_line_idx = 0
    for idx_ln in range(min(10, len(raw_lines))):
        ln_try = raw_lines[idx_ln]
        for cand in (",", ";", "\t"):
            if len(next(csv.reader([ln_try], delimiter=cand))) >= 3:
                delim = cand
                start_line_idx = idx_ln
                break
        if delim is not None:
            break
    if delim is not None:
        rows = list(csv.reader(raw_lines[start_line_idx:], delimiter=delim))
    else:
        rows = [ln.strip().split() for ln in raw_lines]

    overrides = {"pi": col_pi, "ramp": col_ramp, "2c": col_2c, "4c": col_4c}
    header = [c.strip() for c in rows[0]]
    body = rows[1:]
    # Skip optional non-numeric units/metadata sub-header rows (e.g. "units, K, K, K, K")
    while body and len(rows) > 10 and not _is_numeric_row(body[0]):
        body = body[1:]

    # Detect transposed / row-oriented layout: few rows (<= 15) and many columns (>= 50),
    # with experiment names in column 0.
    is_transposed = (len(rows) <= 15 and max(len(r) for r in rows) >= 50)
    series_raw = {}
    if is_transposed:
        # Optional numeric/ISO-date year header in row 0
        yr_hdr = np.array([_parse_year_cell(c) for c in rows[0][1:]], dtype=float)
        has_yr_hdr = np.sum(np.isfinite(yr_hdr)) >= 20
        data_rows = rows[1:] if has_yr_hdr else rows
        for r in data_rows:
            if len(r) < 20:
                continue
            key = r[0].strip()
            role = next((rl for rl, ov in overrides.items() if ov and ov == key), None)
            if role is None:
                role = _classify_cnrm_column(key)
            if role is not None and role not in series_raw:
                vals = np.array([_parse_float_cell(c) for c in r[1:]], dtype=float)
                yrs = yr_hdr[: len(vals)] if has_yr_hdr else np.arange(len(vals), dtype=float)
                series_raw[role] = (key, vals, yrs)
    else:
        # Detect tidy/long format: an experiment-label column + numeric value column
        exp_col_idx = None
        val_col_idx = None
        for idx, name in enumerate(header):
            nl = name.strip().lower()
            if nl in ("experiment", "experiment_id", "scenario", "run", "simulation", "branch"):
                exp_col_idx = idx
            elif nl in ("gmsat", "gmst", "gsat", "tas", "tas_k", "tas_c", "tas_anom", "gmsat_k",
                        "gmsat_c", "gmsat_anom", "temp", "temperature", "value", "dgmsat", "anomaly", "ts", "t_global"):
                val_col_idx = idx

        if exp_col_idx is not None and val_col_idx is not None:
            yr_col_idx = next((i for i, n in enumerate(header) if n.strip().lower() in ("year", "yr", "years", "time", "t", "date", "dates")), None)
            grouped = {}
            for r in body:
                if len(r) <= max(exp_col_idx, val_col_idx):
                    continue
                key = r[exp_col_idx].strip()
                val = _parse_float_cell(r[val_col_idx])
                yr = _parse_year_cell(r[yr_col_idx]) if (yr_col_idx is not None and len(r) > yr_col_idx) else np.nan
                grouped.setdefault(key, []).append((yr, val))
            for key, pairs in grouped.items():
                role = next((rl for rl, ov in overrides.items() if ov and ov == key), None)
                if role is None:
                    role = _classify_cnrm_column(key)
                if role is not None:
                    if all(np.isfinite(p[0]) for p in pairs):
                        pairs = sorted(pairs, key=lambda p: p[0])
                    series_raw[role] = (key, np.array([p[1] for p in pairs], dtype=float),
                                        np.array([p[0] for p in pairs], dtype=float))
        else:
            col_map = {}
            for role, ov in overrides.items():
                if ov is not None:
                    if ov not in header:
                        raise ValueError(f"Requested column '{ov}' for {role} not found in {header}")
                    col_map[role] = header.index(ov)
            for idx, name in enumerate(header):
                if _is_time_col_name(name):
                    continue
                role = _classify_cnrm_column(name)
                if role is not None and role not in col_map:
                    col_map[role] = idx
            shared_yr_idx = next((i for i, n in enumerate(header) if n.strip().lower() in ("year", "yr", "years", "time", "t", "date", "dates")), None)
            shared_yr = np.array([_parse_year_cell(r[shared_yr_idx]) if (shared_yr_idx is not None and len(r) > shared_yr_idx) else float(k)
                                  for k, r in enumerate(body)], dtype=float)
            for role, idx in col_map.items():
                vals = np.array([_parse_float_cell(r[idx]) if len(r) > idx else np.nan for r in body], dtype=float)
                # Check for paired immediately-preceding per-experiment year/time/date column (e.g., year_2C, branch_2C)
                if idx > 0 and _is_time_col_name(header[idx - 1]) and (idx - 1) != shared_yr_idx:
                    yrs = np.array([_parse_year_cell(r[idx - 1]) if len(r) > (idx - 1) else np.nan for r in body], dtype=float)
                else:
                    yrs = shared_yr
                series_raw[role] = (header[idx], vals, yrs)

    for req in ("ramp", "2c", "4c"):
        if req not in series_raw:
            raise ValueError(f"Could not identify required '{req}' series in {csv_path}; found header={header}, mapped={list(series_raw.keys())}")

    def extract_finite_block(vals, yrs):
        fin = np.where(np.isfinite(vals))[0]
        if len(fin) == 0:
            raise ValueError(f"Series in {csv_path} contains no finite values.")
        i0, i1 = int(fin[0]), int(fin[-1])
        seg = vals[i0 : i1 + 1]
        if not np.all(np.isfinite(seg)):
            raise ValueError(f"Series in {csv_path} contains interior NaN gaps between indices {i0} and {i1}.")
        y0 = float(yrs[i0]) if (yrs is not None and i0 < len(yrs) and np.isfinite(yrs[i0])) else np.nan
        return seg, i0, y0

    t_ramp, r0, yr_r0 = extract_finite_block(series_raw["ramp"][1], series_raw["ramp"][2])
    t_2c, i0_2, yr_20 = extract_finite_block(series_raw["2c"][1], series_raw["2c"][2])
    t_4c, i0_4, yr_40 = extract_finite_block(series_raw["4c"][1], series_raw["4c"][2])
    t_pi = None
    if "pi" in series_raw:
        t_pi, _, _ = extract_finite_block(series_raw["pi"][1], series_raw["pi"][2])

    # Determine branch indices b2, b4:
    # Priority: explicit CLI override > leading-NaN offset > year-column offset > standard CNRM-ESM2-2 (99, 194)
    def resolve_b(cli_val, i0_b, yr_b0, default_val):
        if cli_val is not None:
            return int(cli_val), "cli"
        if i0_b > r0:
            return int(i0_b - r0), "leading_nan_offset"
        if np.isfinite(yr_r0) and np.isfinite(yr_b0):
            dy = int(round(yr_b0 - yr_r0))
            if 15 <= dy <= len(t_ramp):
                return dy, "year_column_offset"
        return int(default_val), f"default_{default_val}"

    b2_eff, b2_src = resolve_b(b2, i0_2, yr_20, 99)
    b4_eff, b4_src = resolve_b(b4, i0_4, yr_40, 194)

    if b2_eff < 15 or b4_eff < 15 or b2_eff > len(t_ramp) or b4_eff > len(t_ramp):
        raise ValueError(f"Invalid branch indices b2={b2_eff}, b4={b4_eff} for ramp length {len(t_ramp)}.")

    return {
        "csv_path": os.path.abspath(csv_path),
        "csv_basename": os.path.basename(csv_path),
        "csv_sha256": sha256,
        "columns_mapped": {k: v[0] for k, v in series_raw.items()},
        "b2": b2_eff,
        "b4": b4_eff,
        "b2_source": b2_src,
        "b4_source": b4_src,
        "t_pi": t_pi,
        "t_ramp": t_ramp,
        "t_2c": t_2c,
        "t_4c": t_4c,
    }


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description="TIPMIP Phase 1 ZEC multi-model analysis and two-layer EBM decomposition.")
    ap.add_argument("--cnrm-csv", default=None, help="Path to raw annual CNRM-ESM2-2 GMSAT CSV from Zenodo 10.5281/zenodo.17055322.")
    ap.add_argument("--cnrm-b2", type=int, default=None, help="Integer 2 C branch start index in ramp-up (default: auto offset or 99).")
    ap.add_argument("--cnrm-b4", type=int, default=None, help="Integer 4 C branch start index in ramp-up (default: auto offset or 194).")
    ap.add_argument("--cnrm-col-pi", default=None, help="Explicit CSV column/experiment name for CNRM-ESM2-2 piControl.")
    ap.add_argument("--cnrm-col-ramp", default=None, help="Explicit CSV column/experiment name for CNRM-ESM2-2 ramp-up.")
    ap.add_argument("--cnrm-col-2c", default=None, help="Explicit CSV column/experiment name for CNRM-ESM2-2 2 C branch.")
    ap.add_argument("--cnrm-col-4c", default=None, help="Explicit CSV column/experiment name for CNRM-ESM2-2 4 C branch.")
    ap.add_argument("--out", default=OUT_JSON, help="Output JSON path (default: analysis_outputs.json).")
    ap.add_argument("--print-summary-md", action="store_true", help="Print Markdown summary tables for 10-model 31c and CNRM-ESM2-2.")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    out_json_path = args.out
    cnrm_csv_path = args.cnrm_csv
    if cnrm_csv_path is None and os.path.isfile(DEFAULT_CNRM_CSV):
        cnrm_csv_path = DEFAULT_CNRM_CSV

    with open(os.path.join(DATA_DIR, "tipmip_annual_data.json")) as fp:
        tip = json.load(fp)
    with open(os.path.join(DATA_DIR, "cmip6_abrupt4xco2.json")) as fp:
        cmip = json.load(fp)
    with open(os.path.join(DATA_DIR, "ukesm12_multigwl.json")) as fp:
        uk = json.load(fp)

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
        paired_m = [m for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
        s2 = summarize_ensemble([data_m[m]["zec2"][y] for m in paired_m])
        s4 = summarize_ensemble([data_m[m]["zec4"][y] for m in paired_m])
        sdz = summarize_ensemble([data_m[m]["dzec"][y] for m in paired_m])
        snorm = summarize_ensemble([data_m[m]["dzec_norm"][y] for m in paired_m])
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

    # Exact PRIMARY 31c stitched 3-member validation for UKESM1.2 (pairing each ramp to its 2.0K/4.0K branches via co2_GtC)
    uk_31c_pairs = [("cx209", "cy838", "cz376"), ("cw988", "cz855", "db723"), ("cw989", "da266", "db733")]
    uk_31c_members = {}
    for rk, m2, m4 in uk_31c_pairs:
        tr_u = np.array(uk["ramps"][rk]["tas_K"], dtype=float)
        cr_u = np.array(uk["ramps"][rk]["co2_GtC"], dtype=float)
        t2_u = np.array(uk["suites"]["2.0K"][m2]["tas_K"], dtype=float)
        c2_u = np.array(uk["suites"]["2.0K"][m2]["co2_GtC"], dtype=float)
        t4_u = np.array(uk["suites"]["4.0K"][m4]["tas_K"], dtype=float)
        c4_u = np.array(uk["suites"]["4.0K"][m4]["co2_GtC"], dtype=float)
        b2_u = int(np.argmin(np.abs(cr_u - c2_u[0])))
        b4_u = int(np.argmin(np.abs(cr_u - c4_u[0])))
        t2s_u = np.concatenate([tr_u[:b2_u], t2_u])
        t4s_u = np.concatenate([tr_u[:b4_u], t4_u])
        bb2_u = centered_window_mean(t2s_u, b2_u, 15)
        bb4_u = centered_window_mean(t4s_u, b4_u, 15)
        uk_31c_members[rk] = {
            "b2": b2_u, "b4": b4_u, "m2": m2, "m4": m4,
            "by_year": {
                str(y): {
                    "zec2": eval_zec_at_year(t2s_u, b2_u, bb2_u, y, 15),
                    "zec4": eval_zec_at_year(t4s_u, b4_u, bb4_u, y, 15),
                    "dzec": eval_zec_at_year(t4s_u, b4_u, bb4_u, y, 15) - eval_zec_at_year(t2s_u, b2_u, bb2_u, y, 15),
                }
                for y in [30, 50, 100, 150, 200, 250, 280]
            },
        }
    uk_31c_summary = {}
    for y in [30, 50, 100, 150, 200, 250, 280]:
        ys = str(y)
        z2s_u = [uk_31c_members[rk]["by_year"][ys]["zec2"] for rk, _, _ in uk_31c_pairs]
        z4s_u = [uk_31c_members[rk]["by_year"][ys]["zec4"] for rk, _, _ in uk_31c_pairs]
        dzs_u = [uk_31c_members[rk]["by_year"][ys]["dzec"] for rk, _, _ in uk_31c_pairs]
        uk_31c_summary[ys] = {
            "zec2_mean": float(np.mean(z2s_u)), "zec2_sd": float(np.std(z2s_u, ddof=1)),
            "zec4_mean": float(np.mean(z4s_u)), "zec4_sd": float(np.std(z4s_u, ddof=1)),
            "dzec_mean": float(np.mean(dzs_u)), "dzec_sd": float(np.std(dzs_u, ddof=1)),
            "indep_pair_sd": float(np.hypot(np.std(z2s_u, ddof=1), np.std(z4s_u, ddof=1))),
            "members_dzec": [float(v) for v in dzs_u],
        }
    uk_31c_9mod_y250_mean = float(np.mean([
        uk_31c_summary["250"]["dzec_mean"] if m == "UKESM1-2" else data_m[m]["dzec"][250]
        for m in MODELS
    ]))
    uk_31c_out = {
        "members": uk_31c_members,
        "summary_by_year": uk_31c_summary,
        "impact_on_9mod_y250_mean_K": uk_31c_9mod_y250_mean,
    }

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
    # 12. 10-Model Extension Including CNRM-ESM2-2
    #     (Raw annual Zenodo CSV when supplied/present; otherwise Jones et al. 2026 Figs. 3-4 fallback)
    # ------------------------------------------------------------------
    with open(os.path.join(DATA_DIR, "cnrm_esm2_2_jones2026_digitized.json")) as fp:
        cnrm_raw = json.load(fp)
    cd = cnrm_raw["cnrm_esm2_2"]
    al = cd["f03b_alignment"]
    f4_2 = np.array(cd["f04c_2C_K"], dtype=float)       # length 301 (elapsed yr 0..300)
    f4_4 = np.array(cd["f04c_4C_K"], dtype=float)
    r_3b = np.array(cd["f03b_ramp_dGMSAT_K"], dtype=float)  # length 201 (t=0..200)
    b2_c, Tst2_c = float(al["b2_yr"]), float(al["T_branch2_start_K"])
    b4_c, Tst4_c = float(al["b4_yr"]), float(al["T_branch4_start_K"])

    def interp_ramp(t_val):
        return float(np.interp(t_val, np.arange(len(r_3b), dtype=float), r_3b))

    def cnrm_reconstruct(b2_val, b4_val, tst2_val, tst4_val):
        # Stitched 31c baseline: 15 ramp years [b-15..b-1] + 16 branch years [0..15]
        base2_31c = (15.0 * np.mean([interp_ramp(b2_val - k) for k in range(1, 16)])
                     + 16.0 * np.mean(tst2_val + f4_2[:16])) / 31.0
        base4_31c = (15.0 * np.mean([interp_ramp(b4_val - k) for k in range(1, 16)])
                     + 16.0 * np.mean(tst4_val + f4_4[:16])) / 31.0
        base2_31b = float(np.mean([interp_ramp(b2_val - k) for k in range(1, 32)]))
        base4_31b = float(np.mean([interp_ramp(b4_val - k) for k in range(1, 32)]))
        base2_20f = float(np.mean(tst2_val + f4_2[:20]))
        base4_20f = float(np.mean(tst4_val + f4_4[:20]))
        return {
            "31c": (float(base2_31c), float(base4_31c)),
            "31b": (base2_31b, base4_31b),
            "20f": (base2_20f, base4_20f),
            "f04_lowess_t0": (float(tst2_val), float(tst4_val)),
        }

    # Blind 8-model validation of LOWESS(frac=0.20, it=3) -> 31c stitched reconstruction & piControl IV scaling
    val8_horizons = EVAL_YEARS_ALL9 + EVAL_YEARS_8
    val8_errs = {y: [] for y in val8_horizons}
    val8_31b_errs = {y: [] for y in [50, 150, 250]}
    val8_20f_errs = {y: [] for y in [50, 150, 250]}
    pi_lowess_ratios = {y: [] for y in val8_horizons}
    pi_lowess_sds = {}
    for m, (n2_j, n4_j) in JONES_OVERLAP_8.items():
        dm = data_m[m]
        lr = lowess_1d(dm["tr"][: dm["b4"] + 1], frac=0.20, it=3)
        l2 = lowess_1d(dm["t2"][: min(len(dm["t2"]), n2_j)], frac=0.20, it=3)
        l4 = lowess_1d(dm["t4"][: min(len(dm["t4"]), n4_j)], frac=0.20, it=3)
        rb2 = (np.sum(lr[dm["b2"] - 15 : dm["b2"]]) + np.sum(l2[:16])) / 31.0
        rb4 = (np.sum(lr[dm["b4"] - 15 : dm["b4"]]) + np.sum(l4[:16])) / 31.0
        rb2_31b = float(np.mean(lr[dm["b2"] - 31 : dm["b2"]]))
        rb4_31b = float(np.mean(lr[dm["b4"] - 31 : dm["b4"]]))
        rb2_20f = float(np.mean(l2[:20]))
        rb4_20f = float(np.mean(l4[:20]))
        tb2_31b = float(np.mean(dm["t2_s"][dm["b2"] - 31 : dm["b2"]]))
        tb4_31b = float(np.mean(dm["t4_s"][dm["b4"] - 31 : dm["b4"]]))
        tb2_20f = float(np.mean(dm["t2_s"][dm["b2"] : dm["b2"] + 20]))
        tb4_20f = float(np.mean(dm["t4_s"][dm["b4"] : dm["b4"] + 20]))
        lpi = lowess_1d(dm["tp"][: min(len(dm["tp"]), 450)], frac=0.20, it=3)
        lpi_sd = float(np.std(lpi, ddof=1))
        pi_lowess_sds[m] = lpi_sd
        for y in val8_horizons:
            if np.isfinite(dm["dzec"][y]) and y < len(l2) and y < len(l4):
                rec_dz = (l4[y] - rb4) - (l2[y] - rb2)
                val8_errs[y].append(float(rec_dz - dm["dzec"][y]))
            if np.isfinite(dm["iv_sd"][y]["dzec_sd_slide"]):
                pi_lowess_ratios[y].append(dm["iv_sd"][y]["dzec_sd_slide"] / lpi_sd)
        for y in [50, 150, 250]:
            t_31b = (np.mean(dm["t4_s"][dm["b4"] + y - 15 : dm["b4"] + y + 16]) - tb4_31b) - (np.mean(dm["t2_s"][dm["b2"] + y - 15 : dm["b2"] + y + 16]) - tb2_31b)
            r_31b = (l4[y] - rb4_31b) - (l2[y] - rb2_31b)
            val8_31b_errs[y].append(float(r_31b - t_31b))
            t_20f = (np.mean(dm["t4_s"][dm["b4"] + y - 10 : dm["b4"] + y + 11]) - tb4_20f) - (np.mean(dm["t2_s"][dm["b2"] + y - 10 : dm["b2"] + y + 11]) - tb2_20f)
            r_20f = (l4[y] - rb4_20f) - (l2[y] - rb2_20f)
            val8_20f_errs[y].append(float(r_20f - t_20f))

    val8_summary = {}
    cnrm_pi_lowess_sd = float(cd["f03b_piControl"]["sd_lowess_K"])
    cnrm_iv_est = {}
    for y in val8_horizons:
        ea = np.array(val8_errs[y])
        rms_y = float(np.sqrt(np.mean(ea ** 2)))
        rat = np.array(pi_lowess_ratios[y])
        est_iv = float(cnrm_pi_lowess_sd * np.mean(rat))
        cnrm_iv_est[str(y)] = {
            "dzec_sd_calibrated_K": est_iv,
            "ratio_mean_8mod": float(np.mean(rat)),
            "ratio_sd_8mod": float(np.std(rat, ddof=1)),
        }
        val8_summary[str(y)] = {
            "n": int(len(ea)),
            "bias_K": float(np.mean(ea)),
            "rms_K": rms_y,
            "max_abs_K": float(np.max(np.abs(ea))),
            "propagated_10mod_mean_err_K": rms_y / 10.0,
        }

    cnrm_csv_meta = None
    cnrm_iv_source_by_y = {}
    if cnrm_csv_path is not None:
        cnrm_source_mode = "raw_annual_csv"
        print(f"\n=== 12. 10-MODEL EXTENSION: ADDING CNRM-ESM2-2 (RAW ANNUAL CSV: {cnrm_csv_path}) ===")
        csv_d = load_cnrm_annual_csv(
            cnrm_csv_path, b2=args.cnrm_b2, b4=args.cnrm_b4,
            col_pi=args.cnrm_col_pi, col_ramp=args.cnrm_col_ramp,
            col_2c=args.cnrm_col_2c, col_4c=args.cnrm_col_4c,
        )
        b2_csv, b4_csv = csv_d["b2"], csv_d["b4"]
        tr_csv, t2_csv, t4_csv, tp_csv = csv_d["t_ramp"], csv_d["t_2c"], csv_d["t_4c"], csv_d["t_pi"]
        t2_csv_s = np.concatenate([tr_csv[:b2_csv], t2_csv])
        t4_csv_s = np.concatenate([tr_csv[:b4_csv], t4_csv])
        if tp_csv is not None:
            T_pi_csv = float(np.mean(tp_csv))
        elif abs(float(np.mean(tr_csv[:min(10, len(tr_csv))]))) < 10.0:
            T_pi_csv = 0.0
        else:
            T_pi_csv = float(tr_csv[0])
        base2_csv_31c = centered_window_mean(t2_csv_s, b2_csv, 15)
        base4_csv_31c = centered_window_mean(t4_csv_s, b4_csv, 15)
        cnrm_T0_2 = float(base2_csv_31c - T_pi_csv)
        cnrm_T0_4 = float(base4_csv_31c - T_pi_csv)
        cnrm_dT0 = float(cnrm_T0_4 - cnrm_T0_2)
        cnrm_max_y = min(len(t2_csv), len(t4_csv)) - 16
        cnrm_zec2_all = np.full(max(301, cnrm_max_y + 1), np.nan)
        cnrm_zec4_all = np.full(max(301, cnrm_max_y + 1), np.nan)
        cnrm_dzec_all = np.full(max(301, cnrm_max_y + 1), np.nan)
        for y in range(0, cnrm_max_y + 1):
            z2_y = eval_zec_at_year(t2_csv_s, b2_csv, base2_csv_31c, y, half_w=15)
            z4_y = eval_zec_at_year(t4_csv_s, b4_csv, base4_csv_31c, y, half_w=15)
            cnrm_zec2_all[y], cnrm_zec4_all[y], cnrm_dzec_all[y] = z2_y, z4_y, z4_y - z2_y

        # Exact LOWESS(0.20, it=3) from raw annual CSV branches
        l2_csv = lowess_1d(t2_csv[: min(len(t2_csv), 300)], frac=0.20, it=3); l2_csv -= l2_csv[0]
        l4_csv = lowess_1d(t4_csv[: min(len(t4_csv), 300)], frac=0.20, it=3); l4_csv -= l4_csv[0]
        l2_csv_full = lowess_1d(t2_csv, frac=0.20, it=3); l2_csv_full -= l2_csv_full[0]
        l4_csv_full = lowess_1d(t4_csv, frac=0.20, it=3); l4_csv_full -= l4_csv_full[0]

        # Baseline sensitivity directly from raw annual CSV
        cnrm_base_sens = {}
        csv_defs = [
            ("31c", float(base2_csv_31c), float(base4_csv_31c), 15),
            ("31b", float(np.mean(t2_csv_s[b2_csv - 31 : b2_csv])), float(np.mean(t4_csv_s[b4_csv - 31 : b4_csv])), 15),
            ("20f", float(np.mean(t2_csv_s[b2_csv : b2_csv + 20])), float(np.mean(t4_csv_s[b4_csv : b4_csv + 20])), 10),
        ]
        for bname, bb2, bb4, hw_b in csv_defs:
            by_y = {}
            for y in [10, 20, 30, 50, 100, 150, 200, 250, 280]:
                if y <= cnrm_max_y:
                    z2v = eval_zec_at_year(t2_csv_s, b2_csv, bb2, y, half_w=hw_b)
                    z4v = eval_zec_at_year(t4_csv_s, b4_csv, bb4, y, half_w=hw_b)
                    by_y[str(y)] = {"zec2": float(z2v), "zec4": float(z4v), "dzec": float(z4v - z2v)}
            dz_scan = {y: eval_zec_at_year(t4_csv_s, b4_csv, bb4, y, half_w=hw_b) - eval_zec_at_year(t2_csv_s, b2_csv, bb2, y, half_w=hw_b)
                       for y in range(20, min(286, cnrm_max_y + 1))}
            negs_285 = [int(y) for y, v in dz_scan.items() if v <= 0.0]
            negs_250 = [int(y) for y, v in dz_scan.items() if y <= 250 and v <= 0.0]
            min_y = min(dz_scan, key=lambda y: dz_scan[y])
            cnrm_base_sens[bname] = {
                "T0_2_K": float(bb2 - T_pi_csv), "T0_4_K": float(bb4 - T_pi_csv),
                "by_year": by_y,
                "min_dzec_20_285_K": float(dz_scan[min_y]),
                "min_dzec_year": int(min_y),
                "years_le0_in_20_250": negs_250,
                "years_le0_in_20_285": negs_285,
            }
        # Also include f04_lowess_t0 from raw annual CSV LOWESS (guarding unequal 2C/4C branch lengths)
        n_l_csv = min(len(l2_csv), len(l4_csv))
        dz_l_csv = l4_csv[:n_l_csv] - l2_csv[:n_l_csv]
        negs_l285 = [int(y) for y in range(20, min(286, n_l_csv)) if dz_l_csv[y] <= 0.0]
        negs_l250 = [int(y) for y in range(20, min(251, n_l_csv)) if dz_l_csv[y] <= 0.0]
        min_ly = 20 + int(np.argmin(dz_l_csv[20:min(286, n_l_csv)]))
        cnrm_base_sens["f04_lowess_t0"] = {
            "T0_2_K": float(t2_csv[0] - T_pi_csv), "T0_4_K": float(t4_csv[0] - T_pi_csv),
            "by_year": {str(y): {"zec2": float(l2_csv[y]), "zec4": float(l4_csv[y]), "dzec": float(dz_l_csv[y])}
                        for y in [10, 20, 30, 50, 100, 150, 200, 250, 280] if y < n_l_csv},
            "min_dzec_20_285_K": float(dz_l_csv[min_ly]),
            "min_dzec_year": int(min_ly),
            "years_le0_in_20_250": negs_l250,
            "years_le0_in_20_285": negs_l285,
        }

        # Exact piControl IV SD if piControl is present in CSV; else fallback to calibrated Fig. 3b IV
        cnrm_iv_by_y = {}
        for y in val8_horizons:
            if tp_csv is not None and len(tp_csv) >= 80:
                sd_s, sd_no = picontrol_iv_sd(tp_csv, y, base_hw=15, eval_hw=15)
                iv_src = "raw_csv_piControl_exact"
                if not np.isfinite(sd_s) and y >= 200:
                    max_lag = len(tp_csv) - 62
                    if max_lag >= 50:
                        sd_s, sd_no = picontrol_iv_sd(tp_csv, max_lag, base_hw=15, eval_hw=15)
                        iv_src = f"raw_csv_piControl_lag{max_lag}"
                if np.isfinite(sd_s):
                    cnrm_iv_by_y[y] = float(np.sqrt(2.0) * sd_s)
                    cnrm_iv_source_by_y[str(y)] = iv_src
                    continue
            cnrm_iv_by_y[y] = cnrm_iv_est[str(y)]["dzec_sd_calibrated_K"]
            cnrm_iv_source_by_y[str(y)] = "fig3b_lowess_calibrated"

        cnrm_csv_meta = {
            "csv_basename": csv_d["csv_basename"],
            "csv_sha256": csv_d["csv_sha256"],
            "columns_mapped": csv_d["columns_mapped"],
            "b2": b2_csv, "b4": b4_csv,
            "b2_source": csv_d["b2_source"], "b4_source": csv_d["b4_source"],
            "lengths": {"pi": (None if tp_csv is None else int(len(tp_csv))), "ramp": int(len(tr_csv)),
                        "2c": int(len(t2_csv)), "4c": int(len(t4_csv))},
            "T_pi_K": T_pi_csv,
            "continuity_jump_2c_K": (float(t2_csv[0] - tr_csv[b2_csv]) if b2_csv < len(tr_csv) else None),
            "continuity_jump_4c_K": (float(t4_csv[0] - tr_csv[b4_csv]) if b4_csv < len(tr_csv) else None),
            "iv_source_by_year": cnrm_iv_source_by_y,
        }
        cnrm_lowess_unif = (l2_csv, l4_csv)
        cnrm_lowess_full = (l2_csv_full, l4_csv_full)
        print(f"  CNRM-ESM2-2 raw CSV: b=({b2_csv},{b4_csv}), GWL=({cnrm_T0_2:.2f},{cnrm_T0_4:.2f})K, "
              f"dZEC(50,100,150,200,250)=({cnrm_dzec_all[50]:+.3f},{cnrm_dzec_all[100]:+.3f},{cnrm_dzec_all[150]:+.3f},{cnrm_dzec_all[200]:+.3f},{cnrm_dzec_all[250]:+.3f})K")
    else:
        cnrm_source_mode = "digitized_figures_fallback"
        print("\n=== 12. 10-MODEL EXTENSION: ADDING CNRM-ESM2-2 (JONES ET AL. 2026 FIGS. 3-4 FALLBACK) ===")
        cnrm_bases = cnrm_reconstruct(b2_c, b4_c, Tst2_c, Tst4_c)
        cnrm_T0_2, cnrm_T0_4 = cnrm_bases["31c"]
        cnrm_dT0 = cnrm_T0_4 - cnrm_T0_2
        cnrm_max_y = 284

        # CNRM curves at every integer year 0..300 under reconstructed 31c
        cnrm_zec2_all = (Tst2_c + f4_2) - cnrm_T0_2
        cnrm_zec4_all = (Tst4_c + f4_4) - cnrm_T0_4
        cnrm_dzec_all = cnrm_zec4_all - cnrm_zec2_all
        cnrm_lowess_unif = (f4_2[:300], f4_4[:300])
        cnrm_lowess_full = (f4_2[:300], f4_4[:300])
        cnrm_iv_by_y = {y: cnrm_iv_est[str(y)]["dzec_sd_calibrated_K"] for y in val8_horizons}
        cnrm_iv_source_by_y = {str(y): "fig3b_lowess_calibrated" for y in val8_horizons}

        # CNRM baseline-dependence table
        cnrm_base_sens = {}
        print("  CNRM-ESM2-2 baseline dependence (reconstructed from Jones et al. 2026 Figs. 3b & 4c):")
        for bname, (bb2, bb4) in cnrm_bases.items():
            z2_b = (Tst2_c + f4_2) - bb2
            z4_b = (Tst4_c + f4_4) - bb4
            dz_b = z4_b - z2_b
            negs_20_285 = [int(y) for y in range(20, 286) if dz_b[y] <= 0.0]
            negs_20_250 = [int(y) for y in range(20, 251) if dz_b[y] <= 0.0]
            min_idx = 20 + int(np.argmin(dz_b[20:286]))
            cnrm_base_sens[bname] = {
                "T0_2_K": bb2, "T0_4_K": bb4,
                "by_year": {str(y): {"zec2": float(z2_b[y]), "zec4": float(z4_b[y]), "dzec": float(dz_b[y])}
                            for y in [10, 20, 30, 50, 100, 150, 200, 250, 280]},
                "min_dzec_20_285_K": float(dz_b[min_idx]),
                "min_dzec_year": int(min_idx),
                "years_le0_in_20_250": negs_20_250,
                "years_le0_in_20_285": negs_20_285,
            }
            rng_s = f"{negs_20_250[0]}-{negs_20_250[-1]} (n={len(negs_20_250)})" if negs_20_250 else "NONE"
            print(f"    {bname:14s}: y50={dz_b[50]:+.3f}, y100={dz_b[100]:+.3f}, y150={dz_b[150]:+.3f}, "
                  f"y200={dz_b[200]:+.3f}, y250={dz_b[250]:+.3f}, y280={dz_b[280]:+.3f} | min={dz_b[min_idx]:+.3f} (yr {min_idx}), <=0 in 20-250: {rng_s}")

    print("  8-model blind validation of LOWESS->31c reconstruction & CNRM IV calibration:")
    for y in val8_horizons:
        vs = val8_summary[str(y)]
        print(f"    yr {y:3d} (n={vs['n']}): bias={vs['bias_K']:+.4f} K, RMS={vs['rms_K']:.4f} K (10-mod mean err={vs['propagated_10mod_mean_err_K']:.4f} K) | CNRM cal IV SD={cnrm_iv_est[str(y)]['dzec_sd_calibrated_K']:.3f} K")

    # 10-model summary across all horizons
    print(f"\n  10-MODEL MULTI-MODEL SUMMARY (9 raw-annual ESMs + CNRM-ESM2-2 [{cnrm_source_mode}]):")
    summary_horizons_10 = {}
    for y in EVAL_YEARS_ALL9 + EVAL_YEARS_8 + EVAL_YEARS_LONG3:
        paired_m = [m for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
        v2 = [data_m[m]["zec2"][y] for m in paired_m]
        v4 = [data_m[m]["zec4"][y] for m in paired_m]
        vdz = [data_m[m]["dzec"][y] for m in paired_m]
        vnm = [data_m[m]["dzec_norm"][y] for m in paired_m]
        ivs = [data_m[m]["iv_sd"][y]["dzec_sd_slide"] for m in paired_m]
        if y <= cnrm_max_y:
            v2.append(float(cnrm_zec2_all[y]))
            v4.append(float(cnrm_zec4_all[y]))
            vdz.append(float(cnrm_dzec_all[y]))
            vnm.append(float(cnrm_dzec_all[y] / cnrm_dT0))
            ivs_10 = ivs + [cnrm_iv_by_y[y]]
        else:
            ivs_10 = ivs
        s2 = summarize_ensemble(v2)
        s4 = summarize_ensemble(v4)
        sdz = summarize_ensemble(vdz)
        snm = summarize_ensemble(vnm)
        iv_mean_10 = float(np.sqrt(np.sum(np.square(ivs_10))) / len(ivs_10)) if ivs_10 else np.nan
        dz_fin = [x for x in vdz if np.isfinite(x)]
        loo = [float(np.mean(dz_fin[:i] + dz_fin[i + 1 :])) for i in range(len(dz_fin))] if len(dz_fin) >= 3 else [np.nan]
        summary_horizons_10[str(y)] = {
            "ZEC_2C": s2, "ZEC_4C": s4, "dZEC": sdz, "dZEC_per_K": snm,
            "iv_sd_ensemble_mean_incl_cnrm_cal": iv_mean_10,
            "loo_mean_range": [min(loo), max(loo)],
            "includes_cnrm": bool(y <= cnrm_max_y),
        }
        print(f"    yr {y:3d} (n={sdz['n']:2d}): ZEC2={s2['mean']:+.3f}±{s2['sd']:.3f} | ZEC4={s4['mean']:+.3f}±{s4['sd']:.3f} | "
              f"dZEC={sdz['mean']:+.3f}±{sdz['sd']:.3f} (med={sdz['median']:+.3f}, [{sdz['min']:+.2f},{sdz['max']:+.2f}], "
              f"LOO=[{min(loo):+.3f},{max(loo):+.3f}], IV10={iv_mean_10:.3f}, pos={sdz['n_pos']}/{sdz['n']}, p={sdz['p_binom_gt0']:.4f}) | "
              f"S={snm['mean']:+.3f}±{snm['sd']:.3f}")

    # Every-integer-year sign check (both 9-model raw-annual and 10-model including CNRM-ESM2-2)
    int_sign_9 = {}
    int_sign_10 = {}
    for y in range(20, 486):
        dz9_y = []
        for m in MODELS:
            dm = data_m[m]
            z2 = eval_zec_at_year(dm["t2_s"], dm["b2"], dm["base2_31c"], y, half_w=15)
            z4 = eval_zec_at_year(dm["t4_s"], dm["b4"], dm["base4_31c"], y, half_w=15)
            if np.isfinite(z2) and np.isfinite(z4):
                dz9_y.append((m, float(z4 - z2)))
        neg9 = [m for m, v in dz9_y if v <= 0.0]
        int_sign_9[y] = {"n": len(dz9_y), "n_pos": len(dz9_y) - len(neg9), "neg_models": neg9}
        dz10_y = list(dz9_y)
        if y <= cnrm_max_y:
            dz10_y.append(("CNRM-ESM2-2", float(cnrm_dzec_all[y])))
        neg10 = [m for m, v in dz10_y if v <= 0.0]
        int_sign_10[y] = {"n": len(dz10_y), "n_pos": len(dz10_y) - len(neg10), "neg_models": neg10}

    all_pos_9_23_254 = all(int_sign_9[y]["n"] == 9 and int_sign_9[y]["n_pos"] == 9 for y in range(23, 255))
    all_pos_9_255_284 = all(int_sign_9[y]["n"] == 8 and int_sign_9[y]["n_pos"] == 8 for y in range(255, 285))
    all_pos_3_285_484 = all(int_sign_9[y]["n"] == 3 and int_sign_9[y]["n_pos"] == 3 for y in range(285, 485))
    neg_10_23_254 = [y for y in range(23, 255) if int_sign_10[y]["n_pos"] < 10]
    all_pos_10_255_284 = all(int_sign_10[y]["n"] == 9 and int_sign_10[y]["n_pos"] == 9 for y in range(255, 285))
    print(f"  Integer-year sign check: 9-mod 9/9 yr 23-254={all_pos_9_23_254}, 8/8 yr 255-284={all_pos_9_255_284}, 3/3 yr 285-484={all_pos_3_285_484}")
    print(f"  Integer-year sign check ({cnrm_source_mode}): 10-mod non-10/10 in yr 23-254 = {neg_10_23_254}; 9/9 in yr 255-284 = {all_pos_10_255_284}")

    # 10-model protocol/baseline sensitivity (31c, 31b, 20f) AND exact apple-to-apple LOWESS(frac=0.20, it=3)
    sens_out_10 = {}
    for label, bm, hw, c_key in [
        ("31c_eval31_nodrift (PRIMARY)", "31c", 15, "31c"),
        ("31b_eval31_nodrift", "31b", 15, "31b"),
        ("20f_eval21_nodrift (Gibbs2026-like)", "20f", 10, "20f"),
    ]:
        out_b = {}
        for y in (50, 150, 250):
            vals = []
            for m in MODELS:
                dm = data_m[m]
                b2, b4 = dm["b2"], dm["b4"]
                def gb(ts, b):
                    if bm == "31c": return np.mean(ts[b - 15 : b + 16])
                    if bm == "31b": return np.mean(ts[b - 31 : b])
                    if bm == "20f": return np.mean(ts[b : b + 20])
                z2 = np.mean(dm["t2_s"][b2 + y - hw : b2 + y + hw + 1]) - gb(dm["t2_s"], b2)
                z4 = np.mean(dm["t4_s"][b4 + y - hw : b4 + y + hw + 1]) - gb(dm["t4_s"], b4)
                vals.append(float(z4 - z2))
            vals.append(cnrm_base_sens[c_key]["by_year"][str(y)]["dzec"])
            out_b[str(y)] = summarize_ensemble(vals)
        sens_out_10[label] = out_b
        print(f"  [10-mod def] {label:36s}: y50={out_b['50']['mean']:+.3f}±{out_b['50']['sd']:.3f} ({out_b['50']['n_pos']}/10) | "
              f"y150={out_b['150']['mean']:+.3f}±{out_b['150']['sd']:.3f} ({out_b['150']['n_pos']}/10) | "
              f"y250={out_b['250']['mean']:+.3f}±{out_b['250']['sd']:.3f} [{out_b['250']['min']:+.2f},{out_b['250']['max']:+.2f}] ({out_b['250']['n_pos']}/10)")

    # Exact apple-to-apple 10-model LOWESS (frac=0.20, it=3, branch-start baseline = Jones et al. 2026 Fig. 4c)
    lowess_10_per_model = {}
    lowess_10_fullbranch = {}
    for m in MODELS:
        dm = data_m[m]
        l2 = lowess_1d(dm["t2"][: min(len(dm["t2"]), 300)], frac=0.20, it=3)
        l4 = lowess_1d(dm["t4"][: min(len(dm["t4"]), 300)], frac=0.20, it=3)
        lowess_10_per_model[m] = (l2 - l2[0], l4 - l4[0])
        lf2 = lowess_1d(dm["t2"], frac=0.20, it=3)
        lf4 = lowess_1d(dm["t4"], frac=0.20, it=3)
        lowess_10_fullbranch[m] = (lf2 - lf2[0], lf4 - lf4[0])
    lowess_10_per_model["CNRM-ESM2-2"] = cnrm_lowess_unif
    lowess_10_fullbranch["CNRM-ESM2-2"] = cnrm_lowess_full

    lowess_10_summary = {}
    lowess_10_fullbranch_summary = {}
    print("  Exact apple-to-apple 10-model Jones et al. (2026) Fig. 4c LOWESS(frac=0.20, it=3) comparison:")
    for y in [10, 20, 30, 50, 100, 150, 200, 250, 280]:
        ms_u = [m for m in MODELS_10 if y < len(lowess_10_per_model[m][0]) and y < len(lowess_10_per_model[m][1])]
        dz10_l = [float(lowess_10_per_model[m][1][y] - lowess_10_per_model[m][0][y]) for m in ms_u]
        dz9_l = [float(lowess_10_per_model[m][1][y] - lowess_10_per_model[m][0][y]) for m in ms_u if m != "CNRM-ESM2-2"]
        s10 = summarize_ensemble(dz10_l)
        s9 = summarize_ensemble(dz9_l)
        cnrm_l_y = (float(lowess_10_per_model["CNRM-ESM2-2"][1][y] - lowess_10_per_model["CNRM-ESM2-2"][0][y])
                    if (y < len(lowess_10_per_model["CNRM-ESM2-2"][0]) and y < len(lowess_10_per_model["CNRM-ESM2-2"][1])) else None)
        lowess_10_summary[str(y)] = {"all10": s10, "raw9": s9, "cnrm_dzec": cnrm_l_y}

        ms_f = [m for m in MODELS_10 if y < len(lowess_10_fullbranch[m][0]) and y < len(lowess_10_fullbranch[m][1])]
        dz10_lf = [float(lowess_10_fullbranch[m][1][y] - lowess_10_fullbranch[m][0][y]) for m in ms_f]
        lowess_10_fullbranch_summary[str(y)] = summarize_ensemble(dz10_lf)
        if y in [30, 50, 100, 150, 200, 250, 280]:
            cnrm_s = "n/a" if cnrm_l_y is None else f"{cnrm_l_y:+.3f}"
            print(f"    yr {y:3d} (n={s10['n']:2d}): 10-mod={s10['mean']:+.3f}±{s10['sd']:.3f} [{s10['min']:+.2f},{s10['max']:+.2f}] "
                  f"pos={s10['n_pos']}/{s10['n']} (CNRM={cnrm_s}) | full-br={lowess_10_fullbranch_summary[str(y)]['mean']:+.3f}±{lowess_10_fullbranch_summary[str(y)]['sd']:.3f}")

    # Integer-year sign intervals on uniform<=300-yr common-filter LOWESS(0.20, it=3)
    lowess_nonpos_by_model = {}
    for m in MODELS_10:
        l2_m, l4_m = lowess_10_per_model[m]
        lim = min(len(l2_m), len(l4_m), 285)
        negs_m = [int(y) for y in range(20, lim) if (l4_m[y] - l2_m[y]) <= 0.0]
        if negs_m:
            lowess_nonpos_by_model[m] = negs_m
    lowess_int_sign = {
        "raw9_all_pos_20_269": all(m not in lowess_nonpos_by_model for m in MODELS),
        "all10_pos_years_in_20_269_count": int(sum(
            1 for y in range(20, 270)
            if all((lowess_10_per_model[m][1][y] - lowess_10_per_model[m][0][y]) > 0.0
                   for m in MODELS_10 if y < len(lowess_10_per_model[m][0]) and y < len(lowess_10_per_model[m][1]))
        )),
        "nonpos_years_20_284_by_model": lowess_nonpos_by_model,
        "all9_pos_270_284_excl_GFDL": bool(all(
            (lowess_10_per_model[m][1][y] - lowess_10_per_model[m][0][y]) > 0.0
            for y in range(270, 285) for m in MODELS_10
            if m != "GFDL-ESM2M" and y < len(lowess_10_per_model[m][0]) and y < len(lowess_10_per_model[m][1])
        )),
    }

    # 12b. Tikhonov Deconvolution Sensitivity Check (LOWESS(0.20) -> 31c boxcar)
    def build_lowess_matrix(n_len, frac=0.20):
        xx = np.arange(n_len, dtype=float)
        rr = min(n_len - 1, max(2, int(frac * n_len + 1e-10)))
        Lmat = np.zeros((n_len, n_len))
        for i in range(n_len):
            hh = np.sort(np.abs(xx - xx[i]))[rr]
            ww = np.clip(np.abs((xx - xx[i]) / max(hh, 1e-12)), 0.0, 1.0)
            ww = (1.0 - ww ** 3) ** 3
            b0 = np.sum(ww); b1 = np.sum(ww * xx); b4 = np.sum(ww * xx * xx)
            Lmat[i, :] = ww * ((b4 - b1 * xx) + (b0 * xx - b1) * xx[i]) / (b0 * b4 - b1 * b1)
        return Lmat

    L300 = build_lowess_matrix(300, 0.20)
    D2 = np.zeros((298, 300))
    for i in range(298):
        D2[i, i : i + 3] = [1.0, -2.0, 1.0]
    B31 = np.zeros((300, 300))
    for i in range(15, 285):
        B31[i, i - 15 : i + 16] = 1.0 / 31.0
    fig_T0_2_c, fig_T0_4_c = cnrm_reconstruct(b2_c, b4_c, Tst2_c, Tst4_c)["31c"]
    bshift_cnrm_31c = (Tst4_c - fig_T0_4_c) - (Tst2_c - fig_T0_2_c)
    deconv_check = {}
    rng_dec = np.random.default_rng(42)
    for alpha in [5.0, 20.0]:
        K_dec = B31 @ np.linalg.solve(L300.T @ L300 + alpha * (D2.T @ D2), L300.T)
        er_raw, er_dec = [], []
        for m in JONES_OVERLAP_8:
            dm = data_m[m]
            if len(dm["t2"]) < 300 or len(dm["t4"]) < 300:
                continue
            t2_3, t4_3 = dm["t2"][:300], dm["t4"][:300]
            l2_n = lowess_1d(t2_3, 0.20, 3) + rng_dec.normal(0.0, 0.003, 300)
            l4_n = lowess_1d(t4_3, 0.20, 3) + rng_dec.normal(0.0, 0.003, 300)
            d2_h, d4_h = K_dec @ l2_n, K_dec @ l4_n
            for y in [50, 100, 150, 200, 250]:
                td = float(np.mean(t4_3[y - 15 : y + 16]) - np.mean(t2_3[y - 15 : y + 16]))
                er_raw.append(float((l4_n[y] - l2_n[y]) - td))
                er_dec.append(float((d4_h[y] - d2_h[y]) - td))
        dz_dec_cnrm = (K_dec @ (f4_4[:300] - f4_2[:300])) + bshift_cnrm_31c
        negs_dec = [int(y) for y in range(20, 255) if dz_dec_cnrm[y] <= 0.0]
        deconv_check[f"alpha_{int(alpha)}"] = {
            "val7_raw_lowess_rms_K": float(np.sqrt(np.mean(np.square(er_raw)))),
            "val7_deconv_rms_K": float(np.sqrt(np.mean(np.square(er_dec)))),
            "cnrm_dzec_by_year": {str(y): float(dz_dec_cnrm[y]) for y in [50, 100, 150, 200, 250]},
            "cnrm_min_120_160_K": float(np.min(dz_dec_cnrm[120:161])),
            "cnrm_years_le0_20_254": negs_dec,
        }
        rng_dec_s = f"{negs_dec[0]}-{negs_dec[-1]}" if negs_dec else "NONE"
        print(f"  [Deconv alpha={int(alpha):2d}] 7-mod RMS raw={np.sqrt(np.mean(np.square(er_raw))):.4f} -> dec={np.sqrt(np.mean(np.square(er_dec))):.4f} K | "
              f"CNRM y50={dz_dec_cnrm[50]:+.3f}, y100={dz_dec_cnrm[100]:+.3f}, y150={dz_dec_cnrm[150]:+.3f}, y200={dz_dec_cnrm[200]:+.3f}, y250={dz_dec_cnrm[250]:+.3f} | <=0: {rng_dec_s}")

    # 12c. Independent f03_b-only cross-check RMS vs primary CNRM-ESM2-2 31c
    f03b_only_summary = {}
    for lbl, info in cnrm_raw["cnrm_f03b_only_crosscheck"].items():
        diffs = [info["dzec_by_year"][str(y)] - float(cnrm_dzec_all[y]) for y in [50, 100, 150, 200, 250, 280] if y <= cnrm_max_y]
        f03b_only_summary[lbl] = {
            "b2_yr": info["b2_yr"], "b4_yr": info["b4_yr"],
            "dzec_by_year": info["dzec_by_year"],
            "rms_vs_primary_K": float(np.sqrt(np.mean(np.square(diffs)))),
        }

    # 12d. Spread Variance Decomposition (Total SD vs piControl IV Noise Floor -> Forced Inter-Model SD) + Bootstrap 95% CIs
    print("  10-model & 9-model spread variance decomposition (Total SD vs piControl IV Floor -> Forced SD) & Bootstrap 95% CIs:")
    rng_bs = np.random.default_rng(2026009916)
    rng_bs9 = np.random.default_rng(2026009916)
    spread_decomp_10 = {}
    spread_decomp_9 = {}
    for y in EVAL_YEARS_ALL9 + EVAL_YEARS_8:
        v9 = [data_m[m]["dzec"][y] for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
        iv9 = [data_m[m]["iv_sd"][y]["dzec_sd_slide"] for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
        v10 = np.array(v9 + ([float(cnrm_dzec_all[y])] if y <= cnrm_max_y else []), dtype=float)
        iv10 = np.array(iv9 + ([cnrm_iv_by_y[y]] if y <= cnrm_max_y else []), dtype=float)
        n = len(v10)
        var_tot = float(np.var(v10, ddof=1))
        var_iv = float(np.mean(iv10 ** 2))
        var_forced = max(0.0, var_tot - var_iv)
        sd_tot = float(np.sqrt(var_tot))
        rms_iv = float(np.sqrt(var_iv))
        sd_forced = float(np.sqrt(var_forced))
        frac_forced = float(var_forced / var_tot) if var_tot > 0 else 0.0
        idx = rng_bs.integers(0, n, size=(10000, n))
        bs = v10[idx]
        m_ci = [float(x) for x in np.percentile(bs.mean(axis=1), [2.5, 97.5])]
        s_ci = [float(x) for x in np.percentile(bs.std(axis=1, ddof=1), [2.5, 97.5])]

        v9a, iv9a = np.array(v9, dtype=float), np.array(iv9, dtype=float)
        n9 = len(v9a)
        vt9 = float(np.var(v9a, ddof=1))
        vi9 = float(np.mean(iv9a ** 2))
        vf9 = max(0.0, vt9 - vi9)
        idx9 = rng_bs9.integers(0, n9, size=(10000, n9))
        bs9 = v9a[idx9]
        m_ci9 = [float(x) for x in np.percentile(bs9.mean(axis=1), [2.5, 97.5])]
        s_ci9 = [float(x) for x in np.percentile(bs9.std(axis=1, ddof=1), [2.5, 97.5])]
        sd_forced_raw = float(np.sqrt(vf9))
        spread_decomp_9[str(y)] = {
            "n": n9, "mean_K": float(v9a.mean()), "mean_boot95_CI": m_ci9,
            "sd_total_K": float(np.sqrt(vt9)), "sd_boot95_CI": s_ci9,
            "rms_iv_single_member_K": float(np.sqrt(vi9)),
            "sd_forced_debiased_K": sd_forced_raw,
            "forced_variance_fraction": float(vf9 / vt9) if vt9 > 0 else 0.0,
        }
        spread_decomp_10[str(y)] = {
            "n": n, "mean_K": float(v10.mean()), "mean_boot95_CI": m_ci,
            "sd_total_K": sd_tot, "sd_boot95_CI": s_ci,
            "rms_iv_single_member_K": rms_iv,
            "sd_forced_debiased_K": sd_forced,
            "forced_variance_fraction": frac_forced,
            "sd_forced_raw_subensemble_K": sd_forced_raw,
        }
        print(f"    yr {y:3d} (n={n:2d}): mean={v10.mean():+.3f} [{m_ci[0]:+.3f},{m_ci[1]:+.3f}] | "
              f"SD_tot={sd_tot:.3f} [{s_ci[0]:.3f},{s_ci[1]:.3f}] | RMS_IV={rms_iv:.3f} | "
              f"SD_forced={sd_forced:.3f} ({100*frac_forced:4.1f}% var; raw-sub={sd_forced_raw:.3f})")

    # 12e. Multi-century growth rates (yr 50-250), GWL-confounding check, exact 2^n permutation / t-test, and integer-year 95% t-CI
    growth_10 = {}
    dT0_vec, dz250_vec = [], []
    for m in MODELS_10:
        if m != "CNRM-ESM2-2":
            dm = data_m[m]
            d_m = {y: float(dm["dzec"][y]) for y in [50, 100, 150, 200, 250]}
            dT0_m = float(dm["T0_4"] - dm["T0_2"])
        else:
            d_m = {y: float(cnrm_dzec_all[y]) for y in [50, 100, 150, 200, 250]}
            dT0_m = float(cnrm_dT0)
        slp_cy = float(np.polyfit([50, 100, 150, 200, 250], [d_m[50], d_m[100], d_m[150], d_m[200], d_m[250]], 1)[0]) * 100.0
        growth_10[m] = {
            "rate_0_100_K_cy": d_m[100],
            "rate_100_250_K_cy": (d_m[250] - d_m[100]) / 1.5,
            "ols_50_250_K_cy": slp_cy,
            "ratio_y250_over_y50": d_m[250] / d_m[50],
            "dT0_K": dT0_m,
        }
        dT0_vec.append(dT0_m)
        dz250_vec.append(d_m[250])
    r_dt0_10, p_dt0_10 = pearsonr(dT0_vec, dz250_vec)
    growth_10_summary = {
        "per_model": growth_10,
        "ols_50_250_K_cy": summarize_ensemble([growth_10[m]["ols_50_250_K_cy"] for m in MODELS_10]),
        "rate_100_250_K_cy": summarize_ensemble([growth_10[m]["rate_100_250_K_cy"] for m in MODELS_10]),
        "ratio_y250_over_y50": summarize_ensemble([growth_10[m]["ratio_y250_over_y50"] for m in MODELS_10]),
        "corr_dT0_vs_dZEC250": {"n": 10, "r": float(r_dt0_10), "p": float(p_dt0_10)},
    }

    multi_test_10 = {}
    for y in EVAL_YEARS_ALL9 + EVAL_YEARS_8:
        v_y = np.array([data_m[m]["dzec"][y] for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
                       + ([float(cnrm_dzec_all[y])] if y <= cnrm_max_y else []))
        n_y = len(v_y)
        t_st, p_tt = ttest_1samp(v_y, 0.0)
        _, p_wx = wilcoxon(v_y)
        signs = ((np.arange(1 << n_y)[:, None] >> np.arange(n_y)) & 1) * 2 - 1
        p_pm = float(np.mean(np.abs((signs * v_y[None, :]).mean(axis=1)) >= abs(np.mean(v_y)) - 1e-15))
        multi_test_10[str(y)] = {"n": n_y, "t_stat": float(t_st), "p_ttest": float(p_tt), "p_perm_exact": p_pm, "p_wilcoxon": float(p_wx)}

    # Check every-integer-year 95% t-CI of the 10-model (n=10/9) ensemble mean over yr 20..284
    min_lo_20_254 = (1e9, -1, 0.0)
    min_mean_130_150 = (1e9, -1, 0.0)
    all_tci_pos_20_284 = True
    for y in range(20, 285):
        vs = []
        for m in MODELS:
            dm = data_m[m]
            z2 = eval_zec_at_year(dm["t2_s"], dm["b2"], dm["base2_31c"], y, half_w=15)
            z4 = eval_zec_at_year(dm["t4_s"], dm["b4"], dm["base4_31c"], y, half_w=15)
            if np.isfinite(z2) and np.isfinite(z4):
                vs.append(float(z4 - z2))
        if y <= cnrm_max_y:
            vs.append(float(cnrm_dzec_all[y]))
        va = np.array(vs)
        mu = float(va.mean())
        lo = mu - float(tdist.ppf(0.975, len(va) - 1)) * float(va.std(ddof=1) / np.sqrt(len(va)))
        if lo <= 0.0:
            all_tci_pos_20_284 = False
        if y <= 254 and lo < min_lo_20_254[0]:
            min_lo_20_254 = (lo, y, mu)
        if 130 <= y <= 150 and mu < min_mean_130_150[0]:
            min_mean_130_150 = (mu, y, lo)
    tci_check_10 = {
        "all_95_tCI_pos_20_284": all_tci_pos_20_284,
        "min_lo_20_254_K": min_lo_20_254[0], "min_lo_20_254_yr": min_lo_20_254[1],
        "min_mean_130_150_K": min_mean_130_150[0], "min_mean_130_150_yr": min_mean_130_150[1],
        "min_mean_130_150_lo_K": min_mean_130_150[2],
    }
    print(f"  10-mod century growth: OLS(50-250)={growth_10_summary['ols_50_250_K_cy']['mean']:+.3f}±{growth_10_summary['ols_50_250_K_cy']['sd']:.3f} K/cy "
          f"({growth_10_summary['ols_50_250_K_cy']['n_pos']}/10 > 0), r(100-250) {growth_10_summary['rate_100_250_K_cy']['n_pos']}/10 > 0 | "
          f"corr(dT0,dZEC250)={r_dt0_10:+.3f} (p={p_dt0_10:.4f}) | all 95% t-CI>0 (20-284)={all_tci_pos_20_284}")

    # 12f. Monte Carlo propagation of CNRM-ESM2-2 end-to-end PNG uncertainty into 10-model metrics
    #      & quadratic-detrended piControl IV / UKESM1-2 3-member 2K vs 4K IV damping check
    rng_mc = np.random.default_rng(9916)
    e2e_h = cnrm_raw["end_to_end_png_only_validation_6models"]["by_horizon"]
    cnrm_mc_prop = {}
    for y in [50, 100, 150, 200, 250]:
        v9_y = np.array([data_m[m]["dzec"][y] for m in MODELS], dtype=float)
        sig_y = float(e2e_h[str(y)]["rms_K"])
        draws = float(cnrm_dzec_all[y]) + rng_mc.normal(0.0, sig_y, size=50000)
        M_mc = np.column_stack([np.tile(v9_y, (50000, 1)), draws])
        means_mc = M_mc.mean(axis=1)
        sds_mc = M_mc.std(axis=1, ddof=1)
        meds_mc = np.median(M_mc, axis=1)
        mins_mc = M_mc.min(axis=1)
        cnrm_mc_prop[str(y)] = {
            "cnrm_sigma_e2e_K": sig_y,
            "mean_mc_sd_K": float(means_mc.std()),
            "sd_mc_sd_K": float(sds_mc.std()),
            "median_mc_sd_K": float(meds_mc.std()),
            "min_mc_95_CI": [float(np.percentile(mins_mc, 2.5)), float(np.percentile(mins_mc, 97.5))],
            "prob_all10_pos": float(np.mean(np.all(M_mc > 0.0, axis=1))),
        }

    # Quadratic-detrended piControl IV sensitivity (9 raw-annual ESMs) & UKESM1-2 3-member 2K vs 4K SDs
    def iv_sd_quad(tas_pi, lag):
        t_idx = np.arange(len(tas_pi), dtype=float)
        arr_q = tas_pi - np.polyval(np.polyfit(t_idx, tas_pi, 2), t_idx)
        diffs = [np.mean(arr_q[t0 + lag - 15 : t0 + lag + 16]) - np.mean(arr_q[t0 - 15 : t0 + 16])
                 for t0 in range(15, len(arr_q) - lag - 15)]
        return float(np.sqrt(2.0) * np.std(diffs, ddof=1)) if len(diffs) >= 2 else np.nan

    quad_iv_9 = {}
    for y in [50, 250]:
        iv_q = [iv_sd_quad(data_m[m]["tp"], y if len(data_m[m]["tp"]) >= y + 62 else len(data_m[m]["tp"]) - 62) for m in MODELS]
        v9_y = np.array([data_m[m]["dzec"][y] for m in MODELS], dtype=float)
        rms_q = float(np.sqrt(np.mean(np.square(iv_q))))
        var_tot_9 = float(np.var(v9_y, ddof=1))
        var_f_q = max(0.0, var_tot_9 - rms_q ** 2)
        quad_iv_9[str(y)] = {
            "rms_iv_quad_K": rms_q,
            "sd_forced_quad_K": float(np.sqrt(var_f_q)),
            "forced_var_frac_quad": float(var_f_q / var_tot_9),
        }

    uk_iv_by_y = {}
    s2_uk = [np.array(d["tas_K"], dtype=float) for d in uk["suites"]["2.0K"].values()]
    s4_uk = [np.array(d["tas_K"], dtype=float) for d in uk["suites"]["4.0K"].values()]
    for y in [30, 50, 100, 150, 200, 250]:
        z2_u = [float(np.mean(r[y - 10 : y + 10]) - np.mean(r[:20])) for r in s2_uk]
        z4_u = [float(np.mean(r[y - 10 : y + 10]) - np.mean(r[:20])) for r in s4_uk]
        uk_iv_by_y[str(y)] = {
            "sd_2K": float(np.std(z2_u, ddof=1)),
            "sd_4K": float(np.std(z4_u, ddof=1)),
            "pair_sd": float(np.hypot(np.std(z2_u, ddof=1), np.std(z4_u, ddof=1))),
            "piControl_raw_sd": float(data_m["UKESM1-2"]["iv_sd"][y]["dzec_sd_slide"]),
            "piControl_quad_sd": iv_sd_quad(data_m["UKESM1-2"]["tp"], y),
        }

    # 12e. Distributional robustness of 10-model spread (IQR, 10% trimmed mean,
    #      non-parametric Hodges-Lehmann & exact Walsh CI, and Jones-9 vs Raw-9 subsets)
    dist_rob_10 = {}
    for y in [30, 50, 100, 150, 200, 250, 280]:
        vals_10 = [float(data_m[m]["dzec"][y]) for m in MODELS if np.isfinite(data_m[m]["dzec"][y])] + ([float(cnrm_dzec_all[y])] if y <= cnrm_max_y else [])
        vals_j9 = [float(data_m[m]["dzec"][y]) for m in MODELS if m != "IPSL-CM6-ESMCO2" and np.isfinite(data_m[m]["dzec"][y])] + ([float(cnrm_dzec_all[y])] if y <= cnrm_max_y else [])
        a = np.sort(np.array(vals_10, dtype=float))
        n_a = len(a)
        q25, q50, q75 = np.percentile(a, [25.0, 50.0, 75.0])
        walsh = np.sort([(a[i] + a[j]) / 2.0 for i in range(n_a) for j in range(i, n_a)])
        k_w = 8 if n_a == 10 else (5 if n_a == 9 else 3)  # exact two-sided Wilcoxon alpha<=0.05 (95.1% n=10, 96.1% n=9/8)
        dist_rob_10[str(y)] = {
            "n": n_a,
            "iqr_K": float(q75 - q25),
            "q25_K": float(q25),
            "q75_K": float(q75),
            "trimmed_mean_drop_minmax_K": float(np.mean(a[1:-1])),
            "trimmed_sd_drop_minmax_K": float(np.std(a[1:-1], ddof=1)),
            "hodges_lehmann_K": float(np.median(walsh)),
            "walsh_ci_exact_K": [float(walsh[k_w]), float(walsh[-(k_w + 1)])],
            "walsh_ci_coverage": 0.9512 if n_a == 10 else 0.9609,
            "skewness": float(np.mean(((a - np.mean(a)) / np.std(a, ddof=0)) ** 3)),
            "jones9_mean_K": float(np.mean(vals_j9)),
            "jones9_sd_K": float(np.std(vals_j9, ddof=1)),
        }

    # 12f. CNRM-ESM2-2 integer branch-year sensitivity & exact LOWESS(0.20) vs 31c transfer function
    cnrm_timing_sens = {}
    for lbl, b2v, b4v in [
        ("primary_99p4_194p8", b2_c, b4_c),
        ("integer_99_195", 99.0, 195.0),
        ("integer_100_195", 100.0, 195.0),
        ("integer_99_194", 99.0, 194.0),
        ("shift_m1_m1", b2_c - 1.0, b4_c - 1.0),
        ("shift_p1_p1", b2_c + 1.0, b4_c + 1.0),
        ("shift_m1_p1", b2_c - 1.0, b4_c + 1.0),
        ("shift_p1_m1", b2_c + 1.0, b4_c - 1.0),
    ]:
        bb2, bb4 = cnrm_reconstruct(b2v, b4v, Tst2_c, Tst4_c)["31c"]
        dz_v = (Tst4_c + f4_4 - bb4) - (Tst2_c + f4_2 - bb2)
        negs_v = [int(t) for t in range(20, 255) if dz_v[t] <= 0.0]
        cnrm_timing_sens[lbl] = {
            "b2_yr": float(b2v), "b4_yr": float(b4v),
            "T0_2_K": bb2, "T0_4_K": bb4,
            "by_year": {str(y): float(dz_v[y]) for y in [50, 100, 150, 200, 250, 280]},
            "years_le0_in_20_254": negs_v,
        }

    t_tf = np.arange(300, dtype=float)
    lowess_vs_31c_tf = {}
    for per in [35, 40, 50, 60, 70, 80, 100, 120, 150, 200]:
        s_per = np.cos(2.0 * np.pi * (t_tf - 150.0) / float(per))
        g_low = float(lowess_1d(s_per, frac=0.20, it=3)[150])
        g_box = float(np.convolve(s_per, np.ones(31) / 31.0, mode="same")[150])
        lowess_vs_31c_tf[str(per)] = {
            "gain_31c": g_box,
            "gain_lowess020": g_low,
            "ratio_lowess_over_31c": g_low / g_box,
        }

    # 12f2. Operator singular-value & blind 8-model continuous-year trough/crossing resolution limits
    sv_low = svdvals(L300[15:285, :])
    sv_box = svdvals(B31[15:285, :])
    res_per_model = {}
    ys_cont = np.arange(20, 255)
    sel_det = (ys_cont >= 50) & (ys_cont <= 230)
    ys_det = ys_cont[sel_det]
    for m, (n2_j, n4_j) in sorted(JONES_OVERLAP_8.items()):
        dm = data_m[m]
        dz_ex = np.array([
            eval_zec_at_year(dm["t4_s"], dm["b4"], dm["base4_31c"], int(y), 15)
            - eval_zec_at_year(dm["t2_s"], dm["b2"], dm["base2_31c"], int(y), 15)
            for y in ys_cont
        ], dtype=float)
        lr = lowess_1d(dm["tr"][: dm["b4"] + 1], frac=0.20, it=3)
        l2 = lowess_1d(dm["t2"][: min(len(dm["t2"]), n2_j)], frac=0.20, it=3)
        l4 = lowess_1d(dm["t4"][: min(len(dm["t4"]), n4_j)], frac=0.20, it=3)
        rb2 = (np.sum(lr[dm["b2"] - 15 : dm["b2"]]) + np.sum(l2[:16])) / 31.0
        rb4 = (np.sum(lr[dm["b4"] - 15 : dm["b4"]]) + np.sum(l4[:16])) / 31.0
        dz_rc = np.array([(l4[y] - rb4) - (l2[y] - rb2) for y in ys_cont], dtype=float)
        err_c = dz_rc - dz_ex
        p_lin = np.polyfit(ys_det, dz_ex[sel_det], 1)
        ex_det = dz_ex[sel_det] - np.polyval(p_lin, ys_det)
        rc_det = dz_rc[sel_det] - np.polyval(p_lin, ys_det)
        i_min_ex = int(np.argmin(ex_det)); i_min_rc = int(np.argmin(rc_det))
        i_max_ex = int(np.argmax(ex_det)); i_max_rc = int(np.argmax(rc_det))
        theta_c = float(ex_det[i_min_ex] + 0.035)
        w_ex = int(np.sum(ex_det <= theta_c))
        w_rc = int(np.sum(rc_det <= theta_c))
        e_base = float(-((rb4 - rb2) - (dm["base4_31c"] - dm["base2_31c"])))
        e_eval = err_c - e_base
        res_per_model[m] = {
            "cont_rms_20_254_K": float(np.sqrt(np.mean(err_c ** 2))),
            "cont_max_abs_20_254_K": float(np.max(np.abs(err_c))),
            "cont_max_abs_year": int(ys_cont[int(np.argmax(np.abs(err_c)))]),
            "baseline_stitch_err_K": e_base,
            "eval_passband_rms_20_254_K": float(np.sqrt(np.mean(e_eval ** 2))),
            "eval_passband_max_abs_K": float(np.max(np.abs(e_eval))),
            "det_trough_min_exact_K": float(ex_det[i_min_ex]),
            "det_trough_min_exact_yr": int(ys_det[i_min_ex]),
            "det_trough_min_lowess_K": float(rc_det[i_min_rc]),
            "det_trough_min_lowess_yr": int(ys_det[i_min_rc]),
            "trough_shallowing_K": float(rc_det[i_min_rc] - ex_det[i_min_ex]),
            "peak_damping_K": float(ex_det[i_max_ex] - rc_det[i_max_rc]),
            "shallow_dip_width_exact_yr": w_ex,
            "shallow_dip_width_lowess_yr": w_rc,
            "shallow_dip_width_diff_yr": int(w_rc - w_ex),
        }

    # Three-way error separation (baseline-stitch vs eval-passband vs PNG pixel) + unforced piControl passband check
    base_e_vec = np.array([res_per_model[m]["baseline_stitch_err_K"] for m in sorted(JONES_OVERLAP_8)], dtype=float)
    eval_r_vec = np.array([res_per_model[m]["eval_passband_rms_20_254_K"] for m in sorted(JONES_OVERLAP_8)], dtype=float)
    tot_r_vec = np.array([res_per_model[m]["cont_rms_20_254_K"] for m in sorted(JONES_OVERLAP_8)], dtype=float)
    iv250_8_vec = np.array([data_m[m]["iv_sd"][250]["dzec_sd_slide"] for m in sorted(JONES_OVERLAP_8)], dtype=float)
    r_tot_iv, p_tot_iv = pearsonr(iv250_8_vec, tot_r_vec)

    pictrl_passband = {}
    for m in MODELS:
        tp_m = data_m[m]["tp"]
        if len(tp_m) < 350:
            continue
        em_rms, em_max = [], []
        for s0 in range(0, len(tp_m) - 300 + 1, 50):
            seg = tp_m[s0 : s0 + 300]
            l_seg = lowess_1d(seg, 0.20, 3)
            b_seg = np.convolve(seg, np.ones(31) / 31.0, mode="valid")[5:240]  # indices 20..254
            diff = np.sqrt(2.0) * (l_seg[20:255] - b_seg)
            em_rms.append(float(np.sqrt(np.mean(diff ** 2))))
            em_max.append(float(np.max(np.abs(diff))))
        pictrl_passband[m] = {
            "n_windows": int(len(em_rms)),
            "mean_pair_passband_rms_K": float(np.mean(em_rms)),
            "mean_pair_max_abs_K": float(np.mean(em_max)),
            "worst_pair_max_abs_K": float(np.max(em_max)),
        }

    # Constructive sub-pixel non-identifiability certificate (linear near-nullspace + exact nonlinear LOWESS(0.20, it=3))
    U_L, s_L, Vt_L = svd(L300, full_matrices=True)
    k_null_L = int(np.sum(s_L >= 0.015))
    P_null_L = Vt_L[k_null_L:].T @ Vt_L[k_null_L:]
    v_lin_138 = P_null_L @ B31[138]
    v_lin_unit = v_lin_138 * (0.05 / float(np.std(v_lin_138)))
    lin_cert_b31_138 = float(B31[138] @ v_lin_unit)
    lin_cert_max_L = float(np.max(np.abs(L300 @ v_lin_unit)))

    K_cert = np.linalg.solve(L300.T @ L300 + 2.0 * (D2.T @ D2), L300.T)
    u2_cert = K_cert @ f4_2[:300]
    u4_cert = K_cert @ f4_4[:300]
    U25_L, s25_L, Vt25_L = U_L[:, :25], s_L[:25], Vt_L[:25, :]

    def _fit_cert_preimage(f_tgt, y_init, n_iter=45):
        yc = y_init.copy()
        for _ in range(n_iter):
            ly = lowess_1d(yc, 0.20, 3)
            yc = yc - ly[0]
            ly = ly - ly[0]
            coeffs = (U25_L.T @ (f_tgt - ly)) / np.maximum(s25_L, 0.12)
            yc = yc + 0.5 * (Vt25_L.T @ coeffs)
        ly = lowess_1d(yc, 0.20, 3)
        yc = yc - ly[0]
        ly = ly - ly[0]
        return yc, ly

    rng_cert = np.random.default_rng(202609916)

    def _ar1_cert(nn, phi=0.35, sd=0.12):
        e = rng_cert.normal(size=nn)
        z = np.zeros(nn)
        for ii in range(1, nn):
            z[ii] = phi * z[ii - 1] + e[ii]
        z -= np.mean(z)
        return z * (sd / np.std(z))

    c0_cert, c1_cert = _ar1_cert(300), _ar1_cert(300)
    y2_c0, ref2_c = _fit_cert_preimage(f4_2[:300], u2_cert + P_null_L @ c0_cert)
    y4_c0, ref4_c = _fit_cert_preimage(f4_4[:300], u4_cert + P_null_L @ c1_cert)
    delta_cert = v_lin_138 * (0.045 / float(B31[138] @ v_lin_138))
    y2_cA, l2_cA = _fit_cert_preimage(ref2_c, y2_c0 - 0.5 * delta_cert)
    y4_cA, l4_cA = _fit_cert_preimage(ref4_c, y4_c0 + 0.5 * delta_cert)
    y2_cB, l2_cB = _fit_cert_preimage(ref2_c, y2_c0 + 0.5 * delta_cert)
    y4_cB, l4_cB = _fit_cert_preimage(ref4_c, y4_c0 - 0.5 * delta_cert)
    dz_lA_c, dz_lB_c = l4_cA - l2_cA, l4_cB - l2_cB
    dz_f4_c = f4_4[:300] - f4_2[:300]
    b31_cA = (B31 @ (y4_cA - y2_cA))[15:285] + bshift_cnrm_31c
    b31_cB = (B31 @ (y4_cB - y2_cB))[15:285] + bshift_cnrm_31c
    neg_cA = [int(15 + ii) for ii in range(5, 240) if b31_cA[ii] <= 0.0]
    neg_cB = [int(15 + ii) for ii in range(5, 240) if b31_cB[ii] <= 0.0]
    cert_subpixel = {
        "linear_operator_near_nullspace": {
            "sv_threshold": 0.015,
            "n_sv_ge_threshold": k_null_L,
            "near_nullspace_dim_of_300": int(300 - k_null_L),
            "mode_annual_sd_K": 0.05,
            "max_abs_L_delta_K": lin_cert_max_L,
            "fig4c_pixel_size_K": 0.00187,
            "b31_yr138_shift_K": lin_cert_b31_138,
        },
        "nonlinear_lowess_subpixel_witness_pair": {
            "pair_A_vs_B_lowess_max_abs_K": float(np.max(np.abs(dz_lA_c - dz_lB_c))),
            "pair_A_vs_B_lowess_rms_K": float(np.sqrt(np.mean((dz_lA_c - dz_lB_c) ** 2))),
            "pair_A_vs_fig4c_rms_K": float(np.sqrt(np.mean((dz_lA_c - dz_f4_c) ** 2))),
            "pair_B_vs_fig4c_rms_K": float(np.sqrt(np.mean((dz_lB_c - dz_f4_c) ** 2))),
            "pair_A_annual_pair_diff_sd_K": float(np.std((y4_cA - y2_cA) - (u4_cert - u2_cert))),
            "pair_B_annual_pair_diff_sd_K": float(np.std((y4_cB - y2_cB) - (u4_cert - u2_cert))),
            "zero_baseline_stitch_err_31c": {
                "yr138_pair_A_K": float(b31_cA[138 - 15]),
                "yr138_pair_B_K": float(b31_cB[138 - 15]),
                "yr138_swing_K": float(b31_cA[138 - 15] - b31_cB[138 - 15]),
                "yr150_pair_A_K": float(b31_cA[150 - 15]),
                "yr150_pair_B_K": float(b31_cB[150 - 15]),
                "pair_A_min_20_254_K": float(np.min(b31_cA[5:240])),
                "pair_B_min_20_254_K": float(np.min(b31_cB[5:240])),
                "pair_A_nonpos_count_20_254": int(len(neg_cA)),
                "pair_A_nonpos_span_20_254": [neg_cA[0], neg_cA[-1]] if neg_cA else [],
                "pair_B_nonpos_count_20_254": int(len(neg_cB)),
                "pair_B_nonpos_span_20_254": [neg_cB[0], neg_cB[-1]] if neg_cB else [],
            },
        },
    }

    lowess_resolution_limits = {
        "operator_n300_interior_15_284": {
            "lowess020_sv_gt_0p5": int(np.sum(sv_low > 0.5)),
            "lowess020_sv_gt_0p1": int(np.sum(sv_low > 0.1)),
            "lowess020_sv_gt_0p01": int(np.sum(sv_low > 0.01)),
            "lowess020_eff_rank_sum_sv": float(np.sum(sv_low)),
            "boxcar31c_sv_gt_0p5": int(np.sum(sv_box > 0.5)),
            "boxcar31c_sv_gt_0p1": int(np.sum(sv_box > 0.1)),
            "boxcar31c_sv_gt_0p01": int(np.sum(sv_box > 0.01)),
            "boxcar31c_eff_rank_sum_sv": float(np.sum(sv_box)),
        },
        "constructive_subpixel_nonidentifiability_certificate": cert_subpixel,
        "error_separation_8models": {
            "pooled_baseline_stitch_rms_K": float(np.sqrt(np.mean(base_e_vec ** 2))),
            "pooled_eval_passband_rms_K": float(np.sqrt(np.mean(eval_r_vec ** 2))),
            "pooled_combined_lowess_rms_K": float(np.sqrt(np.mean(tot_r_vec ** 2))),
            "pure_png_pixel_rms_K": float(cnrm_raw["png_digitization_validation_8models"]["overall_rms_K"]),
            "quadrature_3way_rms_K": float(np.sqrt(
                np.mean(base_e_vec ** 2) + np.mean(eval_r_vec ** 2)
                + float(cnrm_raw["png_digitization_validation_8models"]["overall_rms_K"]) ** 2
            )),
            "corr_total_rms_vs_iv250": {"r": float(r_tot_iv), "p": float(p_tot_iv)},
            "picontrol_unforced_passband_8models": {
                "per_model": pictrl_passband,
                "mean_pair_passband_rms_K": float(np.mean([v["mean_pair_passband_rms_K"] for v in pictrl_passband.values()])),
                "range_pair_passband_rms_K": [
                    float(min(v["mean_pair_passband_rms_K"] for v in pictrl_passband.values())),
                    float(max(v["mean_pair_passband_rms_K"] for v in pictrl_passband.values())),
                ],
                "worst_window_max_abs_K": float(max(v["worst_pair_max_abs_K"] for v in pictrl_passband.values())),
            },
        },
        "blind_8model_continuous_20_254": {
            "per_model": res_per_model,
            "mean_cont_rms_K": float(np.mean([v["cont_rms_20_254_K"] for v in res_per_model.values()])),
            "range_cont_rms_K": [float(min(v["cont_rms_20_254_K"] for v in res_per_model.values())),
                                 float(max(v["cont_rms_20_254_K"] for v in res_per_model.values()))],
            "range_max_abs_err_K": [float(min(v["cont_max_abs_20_254_K"] for v in res_per_model.values())),
                                    float(max(v["cont_max_abs_20_254_K"] for v in res_per_model.values()))],
            "max_trough_shallowing_K": float(max(v["trough_shallowing_K"] for v in res_per_model.values())),
            "mean_peak_damping_K": float(np.mean([v["peak_damping_K"] for v in res_per_model.values()])),
            "range_shallow_dip_width_diff_yr": [int(min(v["shallow_dip_width_diff_yr"] for v in res_per_model.values())),
                                                int(max(v["shallow_dip_width_diff_yr"] for v in res_per_model.values()))],
        },
    }

    # 12f3. Continuous emergence year of forced spread (9 raw-annual ESMs, yr 20..254)
    #       and exact thermal-vs-carbon EBM crossover timing (Variants A, A-150, B)
    pi_ma31_raw, pi_ma31_quad = {}, {}
    for m in MODELS:
        tp_m = data_m[m]["tp"]
        ti = np.arange(len(tp_m), dtype=float)
        tp_q = tp_m - np.polyval(np.polyfit(ti, tp_m, 2), ti)
        pi_ma31_raw[m] = np.convolve(tp_m, np.ones(31) / 31.0, mode="valid")
        pi_ma31_quad[m] = np.convolve(tp_q, np.ones(31) / 31.0, mode="valid")

    last_raw_zero, last_quad_zero = 19, 19
    first_raw_gt50, first_quad_gt50 = None, None
    emerge_samples = {}
    for y in range(20, 255):
        dzs_y = np.array([
            eval_zec_at_year(data_m[m]["t4_s"], data_m[m]["b4"], data_m[m]["base4_31c"], y, 15)
            - eval_zec_at_year(data_m[m]["t2_s"], data_m[m]["b2"], data_m[m]["base2_31c"], y, 15)
            for m in MODELS
        ], dtype=float)
        vr_list, vq_list = [], []
        for m in MODELS:
            n_tp = len(data_m[m]["tp"])
            lag = y if n_tp >= y + 62 else n_tp - 62
            dr = pi_ma31_raw[m][lag:] - pi_ma31_raw[m][:-lag]
            dq = pi_ma31_quad[m][lag:] - pi_ma31_quad[m][:-lag]
            vr_list.append(2.0 * float(np.var(dr, ddof=1)))
            vq_list.append(2.0 * float(np.var(dq, ddof=1)))
        vt_y = float(np.var(dzs_y, ddof=1))
        vr_y = float(np.mean(vr_list))
        vq_y = float(np.mean(vq_list))
        fr_y = max(0.0, vt_y - vr_y) / vt_y
        fq_y = max(0.0, vt_y - vq_y) / vt_y
        if fr_y == 0.0:
            last_raw_zero = y
        if fq_y == 0.0:
            last_quad_zero = y
        if fr_y >= 0.50 and first_raw_gt50 is None:
            first_raw_gt50 = y
        if fq_y >= 0.50 and first_quad_gt50 is None:
            first_quad_gt50 = y
        if y in (150, 175, 200, 225, 250):
            emerge_samples[str(y)] = {
                "sd_tot_K": float(np.sqrt(vt_y)),
                "raw_rms_iv_K": float(np.sqrt(vr_y)),
                "raw_forced_var_frac": fr_y,
                "quad_rms_iv_K": float(np.sqrt(vq_y)),
                "quad_forced_var_frac": fq_y,
            }
    forced_spread_emergence_9 = {
        "raw_piControl_persistent_gt0_from_yr": int(last_raw_zero + 1),
        "raw_piControl_crosses_50pct_yr": int(first_raw_gt50),
        "quad_piControl_persistent_gt0_from_yr": int(last_quad_zero + 1),
        "quad_piControl_crosses_50pct_yr": int(first_quad_gt50),
        "samples": emerge_samples,
    }

    ebm_crossover_9 = {}
    for vtag, pdict in [("Variant_A", ebm_cmip), ("Variant_A150", ebm_cmip_150), ("Variant_B", tip_params)]:
        thm_y = np.zeros(251)
        crb_y = np.zeros(251)
        for m in MODELS:
            dm = data_m[m]
            p = pdict[m]
            b2, b4 = dm["b2"], dm["b4"]
            F2 = rf_meinshausen2020_co2(dm["c2_s"], dm["C_pi"])
            F4 = rf_meinshausen2020_co2(dm["c4_s"], dm["C_pi"])
            F2c = F2.copy(); F2c[b2:] = F2[b2]
            F4c = F4.copy(); F4c[b4:] = F4[b4]
            T2t, _, _ = run_ebm_exact(F2c, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"])
            T2k, _, _ = run_ebm_exact(F2 - F2c, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"])
            T4t, _, _ = run_ebm_exact(F4c, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"])
            T4k, _, _ = run_ebm_exact(F4 - F4c, p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"])
            b2t, b2k = centered_window_mean(T2t, b2, 15), centered_window_mean(T2k, b2, 15)
            b4t, b4k = centered_window_mean(T4t, b4, 15), centered_window_mean(T4k, b4, 15)
            for y in range(20, 251):
                thm_y[y] += (eval_zec_at_year(T4t, b4, b4t, y, 15) - eval_zec_at_year(T2t, b2, b2t, y, 15)) / 9.0
                crb_y[y] += (eval_zec_at_year(T4k, b4, b4k, y, 15) - eval_zec_at_year(T2k, b2, b2k, y, 15)) / 9.0
        cross_y = next((int(y) for y in range(20, 251) if thm_y[y] > crb_y[y]), None)
        ebm_crossover_9[vtag] = {
            "crossover_yr_thm_gt_crb": cross_y,
            "by_year": {str(y): {"d_thm_K": float(thm_y[y]), "d_crb_K": float(crb_y[y])} for y in (50, 100, 150, 200, 250)},
        }

    # 12g. Cross-model ZEC_2 vs ZEC_4 correlation & variance cancellation (10 models AND 9 raw-annual models)
    #      and 9-model distributional robustness & EBM leave-one-out / surrogate-exclusion stability
    var_cancel_10 = {}
    var_cancel_9 = {}
    dist_rob_9 = {}
    multi_test_9 = {}
    for y in [30, 50, 100, 150, 200, 250, 280]:
        paired_m = [m for m in MODELS if np.isfinite(data_m[m]["dzec"][y])]
        z2_9 = np.array([data_m[m]["zec2"][y] for m in paired_m], dtype=float)
        z4_9 = np.array([data_m[m]["zec4"][y] for m in paired_m], dtype=float)
        dz_9 = z4_9 - z2_9
        sd2_9, sd4_9, sdd_9 = float(np.std(z2_9, ddof=1)), float(np.std(z4_9, ddof=1)), float(np.std(dz_9, ddof=1))
        r_24_9, p_24_9 = pearsonr(z2_9, z4_9)
        sdu_9 = float(np.hypot(sd2_9, sd4_9))
        var_cancel_9[str(y)] = {
            "n": int(len(dz_9)),
            "sd_zec2_K": sd2_9, "sd_zec4_K": sd4_9, "sd_dzec_K": sdd_9,
            "smaller_than_both": bool(sdd_9 < min(sd2_9, sd4_9)),
            "r_zec2_zec4": float(r_24_9), "p_zec2_zec4": float(p_24_9),
            "uncorr_sd_K": sdu_9,
            "variance_reduction_frac": float(1.0 - (sdd_9 ** 2) / (sdu_9 ** 2)),
        }
        a9 = np.sort(dz_9)
        n9_a = len(a9)
        q25_9, q50_9, q75_9 = np.percentile(a9, [25.0, 50.0, 75.0])
        walsh9 = np.sort([(a9[i] + a9[j]) / 2.0 for i in range(n9_a) for j in range(i, n9_a)])
        k_w9 = 5 if n9_a == 9 else 3
        dist_rob_9[str(y)] = {
            "n": n9_a,
            "iqr_K": float(q75_9 - q25_9),
            "q25_K": float(q25_9), "q75_K": float(q75_9),
            "trimmed_mean_drop_minmax_K": float(np.mean(a9[1:-1])),
            "trimmed_sd_drop_minmax_K": float(np.std(a9[1:-1], ddof=1)),
            "hodges_lehmann_K": float(np.median(walsh9)),
            "walsh_ci_exact_K": [float(walsh9[k_w9]), float(walsh9[-(k_w9 + 1)])],
            "walsh_ci_coverage": 0.9609 if n9_a == 9 else 0.9609,
        }
        t_st9, p_tt9 = ttest_1samp(dz_9, 0.0)
        _, p_wx9 = wilcoxon(dz_9)
        signs9 = ((np.arange(1 << n9_a)[:, None] >> np.arange(n9_a)) & 1) * 2 - 1
        p_pm9 = float(np.mean(np.abs((signs9 * dz_9[None, :]).mean(axis=1)) >= abs(np.mean(dz_9)) - 1e-15))
        multi_test_9[str(y)] = {"n": n9_a, "t_stat": float(t_st9), "p_ttest": float(p_tt9), "p_perm_exact": p_pm9, "p_wilcoxon": float(p_wx9)}

        z2_a = np.array(list(z2_9) + ([float(cnrm_zec2_all[y])] if y <= cnrm_max_y else []), dtype=float)
        z4_a = np.array(list(z4_9) + ([float(cnrm_zec4_all[y])] if y <= cnrm_max_y else []), dtype=float)
        dz_a = z4_a - z2_a
        sd2, sd4, sdd = float(np.std(z2_a, ddof=1)), float(np.std(z4_a, ddof=1)), float(np.std(dz_a, ddof=1))
        r_24, p_24 = pearsonr(z2_a, z4_a)
        sd_uncorr = float(np.hypot(sd2, sd4))
        var_cancel_10[str(y)] = {
            "n": int(len(dz_a)),
            "sd_zec2_K": sd2, "sd_zec4_K": sd4, "sd_dzec_K": sdd,
            "smaller_than_both": bool(sdd < min(sd2, sd4)),
            "r_zec2_zec4": float(r_24), "p_zec2_zec4": float(p_24),
            "uncorr_sd_K": sd_uncorr,
            "variance_reduction_frac": float(1.0 - (sdd ** 2) / (sd_uncorr ** 2)),
        }

    ebm_loo_stab = {}
    sub7_nosurr = [m for m in MODELS if m not in ("NorESM2-LM", "GFDL-ESM2M")]
    exact5_cmip = ["ACCESS-ESM1-5", "CESM2", "MIROC-ES2L", "NorESM2-LM", "UKESM1-2"]
    for vlbl, dec_obj in [("Variant_A", dec_A), ("Variant_A150", dec_A150)]:
        th = {m: float(dec_obj[m]["by_year"][250]["d_thm"]) for m in MODELS}
        cr = {m: float(dec_obj[m]["by_year"][250]["d_crb"]) for m in MODELS}
        nl = {m: float(dec_obj[m]["by_year"][250]["d_nonlog"]) for m in MODELS}
        rs = {m: float(dec_obj[m]["by_year"][250]["d_resid"]) for m in MODELS}
        loo_th = [float(np.mean([th[m2] for m2 in MODELS if m2 != m])) for m in MODELS]
        loo_cr = [float(np.mean([cr[m2] for m2 in MODELS if m2 != m])) for m in MODELS]
        loo_nl = [float(np.mean([nl[m2] for m2 in MODELS if m2 != m])) for m in MODELS]
        ebm_loo_stab[vlbl] = {
            "loo_d_thm_range_K": [min(loo_th), max(loo_th)],
            "loo_d_crb_range_K": [min(loo_cr), max(loo_cr)],
            "loo_d_nonlog_range_K": [min(loo_nl), max(loo_nl)],
            "thm_gt_crb_all9_loo": bool(all(a > b for a, b in zip(loo_th, loo_cr))),
            "excl_NorESM_GFDL_n7": {
                "d_thm_K": float(np.mean([th[m] for m in sub7_nosurr])),
                "d_crb_K": float(np.mean([cr[m] for m in sub7_nosurr])),
                "d_resid_K": float(np.mean([rs[m] for m in sub7_nosurr])),
            },
            "exact_sibling_cmip6_n5": {
                "d_thm_K": float(np.mean([th[m] for m in exact5_cmip])),
                "d_crb_K": float(np.mean([cr[m] for m in exact5_cmip])),
                "d_resid_K": float(np.mean([rs[m] for m in exact5_cmip])),
            },
        }

    # 12h. Long-run composition shift vs within-model yr 250->480 growth, continuous
    #      exponential/logarithmic temporal fits, CV(t), model-independent CNRM CO2 RF check,
    #      and UKESM1-2 5-GWL piecewise secant slopes
    long3_m = ["ACCESS-ESM1-5", "EC-Earth3-ESM-1", "UKESM1-2"]
    other7_m = [m for m in MODELS_10 if m not in long3_m]

    def dz_m_y(m, y):
        return float(cnrm_dzec_all[y]) if m == "CNRM-ESM2-2" else float(data_m[m]["dzec"][y])

    comp_shift = {}
    for y in [50, 100, 150, 200, 250]:
        v3 = [dz_m_y(m, y) for m in long3_m]
        v7 = [dz_m_y(m, y) for m in other7_m]
        comp_shift[str(y)] = {
            "long3_mean_K": float(np.mean(v3)), "long3_sd_K": float(np.std(v3, ddof=1)),
            "other7_mean_K": float(np.mean(v7)), "other7_sd_K": float(np.std(v7, ddof=1)),
            "diff_long3_minus_other7_K": float(np.mean(v3) - np.mean(v7)),
        }
    within3_250_480 = {}
    for m in long3_m:
        d250, d300, d480 = dz_m_y(m, 250), dz_m_y(m, 300), dz_m_y(m, 480)
        within3_250_480[m] = {
            "y250_K": d250, "y300_K": d300, "y480_K": d480,
            "gain_250_to_480_K": d480 - d250, "rel_gain_250_to_480_frac": (d480 / d250) - 1.0,
        }
    m3_250 = float(np.mean([within3_250_480[m]["y250_K"] for m in long3_m]))
    m3_480 = float(np.mean([within3_250_480[m]["y480_K"] for m in long3_m]))
    within3_250_480["mean_3models"] = {
        "y250_K": m3_250, "y480_K": m3_480,
        "gain_250_to_480_K": m3_480 - m3_250, "rel_gain_250_to_480_frac": (m3_480 / m3_250) - 1.0,
    }

    ts10 = np.arange(20, 255, dtype=float)
    mu10_t = np.array([
        np.mean([eval_zec_at_year(data_m[m]["t4_s"], data_m[m]["b4"], data_m[m]["base4_31c"], int(t), 15)
                 - eval_zec_at_year(data_m[m]["t2_s"], data_m[m]["b2"], data_m[m]["base2_31c"], int(t), 15) for m in MODELS]
                + [float(cnrm_dzec_all[int(t)])])
        for t in ts10
    ])
    ts3 = np.arange(20, 485, dtype=float)
    mu3_t = np.array([
        np.mean([eval_zec_at_year(data_m[m]["t4_s"], data_m[m]["b4"], data_m[m]["base4_31c"], int(t), 15)
                 - eval_zec_at_year(data_m[m]["t2_s"], data_m[m]["b2"], data_m[m]["base2_31c"], int(t), 15) for m in long3_m])
        for t in ts3
    ])

    def fit_exp_log(ts, yv, p0):
        res_e = least_squares(lambda p: p[0] * (1.0 - np.exp(-ts / p[1])) - yv, p0, bounds=([0.0, 5.0], [5.0, 2000.0]))
        Ae, taue = float(res_e.x[0]), float(res_e.x[1])
        rmse_e = float(np.sqrt(np.mean(res_e.fun ** 2)))
        b_l, a_l = np.polyfit(np.log(ts), yv, 1)
        rmse_l = float(np.sqrt(np.mean((a_l + b_l * np.log(ts) - yv) ** 2)))
        return {"exp_A_K": Ae, "exp_tau_yr": taue, "exp_rmse_K": rmse_e,
                "log_a_K": float(a_l), "log_b_K": float(b_l), "log_rmse_K": rmse_l}

    temp_evol_10 = {
        "composition_shift_long3_vs_other7": comp_shift,
        "within_long3_growth_250_to_480": within3_250_480,
        "cv_sd_over_mean": {
            str(y): float(summary_horizons_10[str(y)]["dZEC"]["sd"] / summary_horizons_10[str(y)]["dZEC"]["mean"])
            for y in [30, 50, 100, 150, 200, 250, 280, 300, 400, 480]
        },
        "fit_10models_t20_254": fit_exp_log(ts10, mu10_t, [0.55, 120.0]),
        "fit_long3_t20_484": fit_exp_log(ts3, mu3_t, [0.80, 160.0]),
    }

    # Model-independent Meinshausen (2020) yr-250 CO2 drawdown RF difference (CNRM vs 9 raw ESMs)
    rf_draw_cmp = {}
    for m in MODELS:
        cb = cb_table[m]
        Cpi = data_m[m]["C_pi"]
        C02, C04 = cb["C0_2_ppm"], cb["C0_4_ppm"]
        C250_2, C250_4 = C02 + cb["dC_2_ppm"], C04 + cb["dC_4_ppm"]
        dF2 = float(rf_meinshausen2020_co2(C250_2, Cpi) - rf_meinshausen2020_co2(C02, Cpi))
        dF4 = float(rf_meinshausen2020_co2(C250_4, Cpi) - rf_meinshausen2020_co2(C04, Cpi))
        dF4_sf = float(rf_meinshausen2020_co2(C04 * (C250_2 / C02), Cpi) - rf_meinshausen2020_co2(C04, Cpi))
        rf_draw_cmp[m] = {"dF_draw_2C_Wm2": dF2, "dF_draw_4C_Wm2": dF4, "ddF_draw_Wm2": dF4 - dF2,
                          "ddF_nonlog_Wm2": dF4_sf - dF2, "ddF_sinksat_Wm2": dF4 - dF4_sf}
    f2_c = float(cd["f04_co2_samples"]["f_draw_2C_y250"])
    f4_c = float(cd["f04_co2_samples"]["f_draw_4C_y250"])
    Cpi_c = 284.3
    dC4_250 = float(cd["f04_co2_samples"]["abs_dCO2_ppm"]["250"][0])  # ~ -131.2 ppm
    C04_c = abs(dC4_250) / f4_c
    # C02_c from Fig. 4a/4b (533.6 ppm) vs Fig. 3a-aligned (520.2 ppm)
    C02_c = 533.6
    dF2_c = float(rf_meinshausen2020_co2(C02_c * (1.0 - f2_c), Cpi_c) - rf_meinshausen2020_co2(C02_c, Cpi_c))
    dF4_c = float(rf_meinshausen2020_co2(C04_c * (1.0 - f4_c), Cpi_c) - rf_meinshausen2020_co2(C04_c, Cpi_c))
    dF4_csf = float(rf_meinshausen2020_co2(C04_c * (1.0 - f2_c), Cpi_c) - rf_meinshausen2020_co2(C04_c, Cpi_c))
    rf_draw_cmp["CNRM-ESM2-2_fig4_est"] = {
        "C0_2_est_ppm": C02_c, "C0_4_est_ppm": C04_c, "f_draw_2C": f2_c, "f_draw_4C": f4_c,
        "dF_draw_2C_Wm2": dF2_c, "dF_draw_4C_Wm2": dF4_c, "ddF_draw_Wm2": dF4_c - dF2_c,
        "ddF_nonlog_Wm2": dF4_csf - dF2_c, "ddF_sinksat_Wm2": dF4_c - dF4_csf,
    }

    # UKESM1-2 5-GWL piecewise secant slopes S_250
    gwls_uk = [1.5, 2.0, 3.0, 4.0, 5.0]
    uk_pw_slopes = {}
    for i in range(len(gwls_uk) - 1):
        g0, g1 = gwls_uk[i], gwls_uk[i + 1]
        dz_g = float(uk_out[f"{g1}K"]["Z250_mean"] - uk_out[f"{g0}K"]["Z250_mean"])
        se_g = float(np.hypot(uk_out[f"{g1}K"]["Z250_sd"], uk_out[f"{g0}K"]["Z250_sd"]) / np.sqrt(3.0))
        uk_pw_slopes[f"{g0}_to_{g1}K"] = {"dZEC_250_K": dz_g, "se_K": se_g, "slope_S250_K_per_K": dz_g / (g1 - g0)}
    uk_pw_slopes["2.0_to_4.0K"] = {
        "dZEC_250_K": float(uk_out["4.0K"]["Z250_mean"] - uk_out["2.0K"]["Z250_mean"]),
        "slope_S250_K_per_K": float((uk_out["4.0K"]["Z250_mean"] - uk_out["2.0K"]["Z250_mean"]) / 2.0),
    }

    # 12i. Model-family independence sensitivity (shared CAM/CLM, Met Office UM, NEMO lineages)
    fam_defs = {
        "9_families_merge_CESM_NorESM": [
            ["ACCESS-ESM1-5"], ["CESM2", "NorESM2-LM"], ["CNRM-ESM2-2"],
            ["EC-Earth3-ESM-1"], ["GFDL-ESM2M"], ["GISSE2.1-G-CC2"],
            ["IPSL-CM6-ESMCO2"], ["MIROC-ES2L"], ["UKESM1-2"],
        ],
        "8_families_also_merge_UM": [
            ["ACCESS-ESM1-5", "UKESM1-2"], ["CESM2", "NorESM2-LM"], ["CNRM-ESM2-2"],
            ["EC-Earth3-ESM-1"], ["GFDL-ESM2M"], ["GISSE2.1-G-CC2"],
            ["IPSL-CM6-ESMCO2"], ["MIROC-ES2L"],
        ],
        "6_families_also_merge_NEMO": [
            ["ACCESS-ESM1-5", "UKESM1-2"], ["CESM2", "NorESM2-LM"],
            ["CNRM-ESM2-2", "EC-Earth3-ESM-1", "IPSL-CM6-ESMCO2"],
            ["GFDL-ESM2M"], ["GISSE2.1-G-CC2"], ["MIROC-ES2L"],
        ],
    }
    fam_sens = {}
    for fname, groups in fam_defs.items():
        fam_sens[fname] = {}
        for y in [50, 100, 150, 200, 250]:
            fv = [float(np.mean([dz_m_y(m, y) for m in g])) for g in groups]
            fam_sens[fname][str(y)] = summarize_ensemble(fv)

    # 12j. Two-layer EBM eigen-timescales (tau_fast, tau_slow) & asymptotic thermal realization
    ebm_eigen = {}
    for vlbl, fp_dict, dec_obj in [("Variant_A", ebm_cmip, dec_A), ("Variant_A150", ebm_cmip_150, dec_A150)]:
        pm_eig = {}
        for m in MODELS:
            p = fp_dict[m]
            lam, gam, Cml, Cd, eps = p["lam"], p["gam"], p["C_ml"], p["C_deep"], p["eps"]
            A_mat = np.array([[(lam - eps * gam) / Cml, (eps * gam) / Cml], [gam / Cd, -gam / Cd]])
            ev = np.sort(np.linalg.eigvals(A_mat).real)
            dm = dec_obj[m]
            dz_inf = ((-dm["F0_4"] / lam) - dm["T0_4_ebm"]) - ((-dm["F0_2"] / lam) - dm["T0_2_ebm"])
            dz_250 = float(dm["by_year"][250]["d_thm"])
            dz_480 = float(dm["by_year"][480]["d_thm"]) if 480 in dm["by_year"] else None
            pm_eig[m] = {
                "tau_fast_yr": float(-1.0 / ev[0]),
                "tau_slow_yr": float(-1.0 / ev[1]),
                "dT_thm_y250_K": dz_250,
                "dT_thm_inf_K": float(dz_inf),
                "realized_frac_y250": float(dz_250 / dz_inf),
                "realized_frac_y480": (None if dz_480 is None else float(dz_480 / dz_inf)),
            }
        ebm_eigen[vlbl] = {
            "per_model": pm_eig,
            "tau_fast_mean_sd": [float(np.mean([pm_eig[m]["tau_fast_yr"] for m in MODELS])),
                                 float(np.std([pm_eig[m]["tau_fast_yr"] for m in MODELS], ddof=1))],
            "tau_slow_mean_sd": [float(np.mean([pm_eig[m]["tau_slow_yr"] for m in MODELS])),
                                 float(np.std([pm_eig[m]["tau_slow_yr"] for m in MODELS], ddof=1))],
            "dT_thm_inf_mean_K": float(np.mean([pm_eig[m]["dT_thm_inf_K"] for m in MODELS])),
            "ratio_of_means_y250": float(np.mean([pm_eig[m]["dT_thm_y250_K"] for m in MODELS]) / np.mean([pm_eig[m]["dT_thm_inf_K"] for m in MODELS])),
        }

    # 12k. Inter-horizon rank-order predictability (yr 30..200 vs yr 250/280) across 10 ESMs
    v250_10 = np.array([dz_m_y(m, 250) for m in MODELS_10], dtype=float)
    rank_pred_10 = {"vs_y250_n10": {}, "vs_y280_n9": {}}
    for t_h in [30, 50, 100, 150, 200]:
        vt_10 = np.array([dz_m_y(m, t_h) for m in MODELS_10], dtype=float)
        r_p, p_p = pearsonr(vt_10, v250_10)
        rho_s, p_s = spearmanr(vt_10, v250_10)
        rank_pred_10["vs_y250_n10"][str(t_h)] = {
            "pearson_r": float(r_p), "pearson_p": float(p_p),
            "spearman_rho": float(rho_s), "spearman_p": float(p_s),
        }
    m9_280 = [m for m in MODELS_10 if m != "GFDL-ESM2M" and (m != "CNRM-ESM2-2" or 280 <= cnrm_max_y)]
    v280_9 = np.array([dz_m_y(m, 280) for m in m9_280], dtype=float)
    for t_h in [50, 100, 150, 200, 250]:
        vt_9 = np.array([dz_m_y(m, t_h) for m in m9_280], dtype=float)
        r_p, p_p = pearsonr(vt_9, v280_9)
        rho_s, p_s = spearmanr(vt_9, v280_9)
        rank_pred_10["vs_y280_n9"][str(t_h)] = {
            "pearson_r": float(r_p), "pearson_p": float(p_p),
            "spearman_rho": float(rho_s), "spearman_p": float(p_s),
        }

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
        "models_10": MODELS_10,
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
        "ukesm12_3member_31c": uk_31c_out,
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
        "cnrm_source_mode": cnrm_source_mode,
        "cnrm_esm2_2_summary": {
            "source_mode": cnrm_source_mode,
            "csv_metadata": cnrm_csv_meta,
            "source_provenance": cnrm_raw["provenance"],
            "alignment": al,
            "T0_2_K": cnrm_T0_2,
            "T0_4_K": cnrm_T0_4,
            "dT0_K": cnrm_dT0,
            "piControl_lowess_sd_K": cnrm_pi_lowess_sd,
            "iv_sd_used_by_year_K": {str(y): float(cnrm_iv_by_y[y]) for y in val8_horizons},
            "iv_source_by_year": cnrm_iv_source_by_y,
            "iv_sd_calibrated": cnrm_iv_est,
            "co2_drawdown_fig4": cd["f04_co2_samples"],
            "baseline_sensitivity": cnrm_base_sens,
            "by_year_31c": {
                str(y): {
                    "zec2": float(cnrm_zec2_all[y]),
                    "zec4": float(cnrm_zec4_all[y]),
                    "dzec": float(cnrm_dzec_all[y]),
                    "dzec_norm": float(cnrm_dzec_all[y] / cnrm_dT0),
                }
                for y in EVAL_YEARS_ALL9 + EVAL_YEARS_8
                if y <= cnrm_max_y
            },
        },
        "summary_horizons_10models": summary_horizons_10,
        "protocol_sensitivity_10models": sens_out_10,
        "lowess_10models_fig4c": lowess_10_summary,
        "lowess_10models_fullbranch_fig4c": lowess_10_fullbranch_summary,
        "lowess_10models_integer_sign_check": lowess_int_sign,
        "cnrm_reconstruction_validation_8models": {
            "lowess_to_31c_by_horizon": val8_summary,
            "lowess_to_31b_rms_y50_150_250": [float(np.sqrt(np.mean(np.square(val8_31b_errs[y])))) for y in [50, 150, 250]],
            "lowess_to_20f_rms_y50_150_250": [float(np.sqrt(np.mean(np.square(val8_20f_errs[y])))) for y in [50, 150, 250]],
            "piControl_lowess_sd_8models": pi_lowess_sds,
            "pure_png_digitization_8models": cnrm_raw["png_digitization_validation_8models"],
            "end_to_end_png_only_6models": cnrm_raw["end_to_end_png_only_validation_6models"],
            "tikhonov_deconv_sensitivity": deconv_check,
            "cnrm_f03b_only_crosscheck": f03b_only_summary,
            "lowess_to_31c_resolution_limits": lowess_resolution_limits,
        },
        "spread_variance_decomposition_9models": spread_decomp_9,
        "forced_spread_emergence_9models": forced_spread_emergence_9,
        "ebm_thermal_carbon_crossover_9models": ebm_crossover_9,
        "spread_variance_decomposition_10models": spread_decomp_10,
        "century_growth_10models": growth_10_summary,
        "multi_test_inference_9models": multi_test_9,
        "multi_test_inference_10models": multi_test_10,
        "integer_year_mean_tCI_check_10models": tci_check_10,
        "cnrm_mc_uncertainty_propagation_10models": cnrm_mc_prop,
        "quad_detrended_iv_sensitivity_9models": quad_iv_9,
        "ukesm12_iv_damping_2K_vs_4K": uk_iv_by_y,
        "distributional_robustness_9models": dist_rob_9,
        "distributional_robustness_10models": dist_rob_10,
        "cnrm_timing_and_transfer_check": {
            "branch_year_sensitivity": cnrm_timing_sens,
            "lowess020_vs_31c_transfer_function": lowess_vs_31c_tf,
        },
        "zec2_zec4_variance_cancellation_9models": var_cancel_9,
        "zec2_zec4_variance_cancellation_10models": var_cancel_10,
        "ebm_loo_and_subset_stability_9models": ebm_loo_stab,
        "temporal_evolution_and_composition_10models": temp_evol_10,
        "model_independent_co2_rf_drawdown_y250": rf_draw_cmp,
        "ukesm12_piecewise_gwl_slopes_y250": uk_pw_slopes,
        "model_family_independence_sensitivity": fam_sens,
        "ebm_eigen_timescales_9models": ebm_eigen,
        "interhorizon_rank_stability_10models": rank_pred_10,
        "integer_year_sign_check": {
            "cnrm_source_mode": cnrm_source_mode,
            "raw9_all_pos_23_254": all_pos_9_23_254,
            "raw9_all_pos_255_284_n8": all_pos_9_255_284,
            "long3_all_pos_285_484": all_pos_3_285_484,
            "all10_nonpos_years_in_23_254": neg_10_23_254,
            "all10_all_pos_255_284_n9": all_pos_10_255_284,
            "all10_nonpos_detail_20_254": {str(y): int_sign_10[y] for y in range(20, 255) if int_sign_10[y]["n_pos"] < 10},
        },
    }
    with open(out_json_path, "w") as fp:
        json.dump(payload, fp, indent=2)
    print(f"\nSaved {out_json_path} ({os.path.getsize(out_json_path)/1024:.1f} KB)")

    if args.print_summary_md:
        print(f"\n### Markdown Summary ({cnrm_source_mode})")
        print("| Year | n | dZEC 10-model mean +/- SD [K] | Range [K] | CNRM-ESM2-2 [K] | Sign >0 |")
        print("|---:|---:|---:|---:|---:|---:|")
        for y in [30, 50, 100, 150, 200, 250, 280]:
            s = summary_horizons_10[str(y)]["dZEC"]
            cv_s = f"{cnrm_dzec_all[y]:+.3f}" if y <= cnrm_max_y else "n/a"
            print(f"| {y} | {s['n']} | {s['mean']:+.3f} +/- {s['sd']:.3f} | [{s['min']:+.2f}, {s['max']:+.2f}] | {cv_s} | {s['n_pos']}/{s['n']} |")
        print(f"Non-positive integer years in 23-254 ({cnrm_source_mode}): {neg_10_23_254}")


if __name__ == "__main__":
    main()
