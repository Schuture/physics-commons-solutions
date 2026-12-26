#!/usr/bin/env python3
"""PC-005124: Equilibrated warming difference between 2nd and 1st CO2 doublings.

Computes D = dT(2x->4x) - dT(1x->2x) = dT(1x->4x) - 2*dT(1x->2x) and
R = dT(1x->4x) / (2*dT(1x->2x)) across the 10 CMIP6 models with both
abrupt-2xCO2 and abrupt-4xCO2 (plus 7 with abrupt-0p5xCO2 and 8 with
piClim-4xCO2, and 3 additional GISS-E2-1-G variants).

Includes:
  1. Matched piControl drift subtraction (and sensitivity to drift method).
  2. Validation of 150-yr abrupt-4xCO2 Gregory metrics vs Zelinka et al. (2020) v2.2.
  3. Multiple equilibration estimators: Gregory OLS (multiple windows),
     Held/Geoffroy two-layer EBM (eps=1 and eps free, exact closed form),
     joint K-exponential fits (K=1, 2, 3), and piClim-4xCO2-constrained tail fits.
  4. Out-of-sample equilibration benchmark: train on yrs 1-150 of 999-yr CESM2 4x,
     900-yr IPSL-CM6A-LR 4x, and 250-yr MIROC6 (0.5x/2x/4x), evaluate vs full tail.
  5. Exact symmetric (Shapley) forcing-vs-feedback decomposition under 4 forcing
     specifications (model-diagnosed ERF, Meinshausen 2020, Byrne & Goldblatt 2014,
     He et al. 2023 state-dependent IRF->ERF propagation).
  6. Clear-sky vs CRE decomposition for the 6 models with rlutcs/rsutcs.
  7. Moving-block bootstrap uncertainties with block-size & N_boot convergence checks.
"""
import json
import os
import sys
import warnings
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)

DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-005124/data"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-005124/results"
os.makedirs(OUT_DIR, exist_ok=True)

FLAGSHIP = [
    ("CESM2", "r1i1p1f1"),
    ("CNRM-CM6-1", "r1i1p1f2"),
    ("CanESM5", "r1i1p2f1"),
    ("GISS-E2-1-G", "r1i1p1f1"),
    ("GISS-E2-1-H", "r1i1p1f1"),
    ("GISS-E2-2-G", "r1i1p1f1"),
    ("HadGEM3-GC31-LL", "r1i1p1f3"),
    ("IPSL-CM6A-LR", "r1i1p1f1"),
    ("MIROC6", "r1i1p1f1"),
    ("MRI-ESM2-0", "r1i1p1f1"),
]

EXTRA_GISS = [
    ("GISS-E2-1-G", "r1i1p3f1"),
    ("GISS-E2-1-G", "r1i1p5f1"),
    ("GISS-E2-1-G", "r102i1p1f1"),
]


# ---------------------------------------------------------------------------
# Spectroscopic CO2 forcing formulas (opened primary sources)
# ---------------------------------------------------------------------------
def meinshausen2020_co2_sarf(C, C0=277.15, N=273.87):
    """Meinshausen et al. (2020, GMD 13, 3571, Table 3) SARF relative to C0=277.15."""
    a1 = -2.4785e-7
    b1 = 0.00075906
    c1 = -0.0021492
    d1 = 5.2488
    C_max = C0 - b1 / (2.0 * a1)
    if C < C0:
        alpha_p = d1
    elif C <= C_max:
        alpha_p = d1 + a1 * (C - C0) ** 2 + b1 * (C - C0)
    else:
        alpha_p = d1 - b1 ** 2 / (4.0 * a1)
    alpha_n2o = c1 * np.sqrt(N)
    return (alpha_p + alpha_n2o) * np.log(C / C0)


def byrne_goldblatt2014_co2(C, C0=284.317):
    """Byrne & Goldblatt (2014, GRL 41, 152) quadratic-in-ln fit: 5.32*x + 0.39*x^2."""
    x = np.log(C / C0)
    return 5.32 * x + 0.39 * x ** 2


def forcing_ratios(C0_cmip6=284.317):
    """Compute r_F = F(2x->4x) / F(1x->2x) and r_05 = F(1x->2x) / F(0.5x->1x)."""
    # Meinshausen 2020 evaluated relative to 277.15 then differenced
    m0 = meinshausen2020_co2_sarf(C0_cmip6)
    m05 = meinshausen2020_co2_sarf(0.5 * C0_cmip6)
    m2 = meinshausen2020_co2_sarf(2.0 * C0_cmip6)
    m4 = meinshausen2020_co2_sarf(4.0 * C0_cmip6)
    m_f05 = m0 - m05
    m_f12 = m2 - m0
    m_f24 = m4 - m2

    # Also test C0 = 277.15 directly
    mc0 = 277.15
    mf12_277 = meinshausen2020_co2_sarf(2.0 * mc0)
    mf24_277 = meinshausen2020_co2_sarf(4.0 * mc0) - mf12_277

    # Byrne & Goldblatt 2014
    b05 = -byrne_goldblatt2014_co2(0.5 * C0_cmip6, C0_cmip6)
    b12 = byrne_goldblatt2014_co2(2.0 * C0_cmip6, C0_cmip6)
    b24 = byrne_goldblatt2014_co2(4.0 * C0_cmip6, C0_cmip6) - b12

    return {
        "pure_log": {"r_24_12": 1.0, "r_12_05": 1.0, "F12_ref": 3.70},
        "meinshausen2020_284": {
            "F05_1_sarf": float(m_f05),
            "F12_sarf": float(m_f12),
            "F24_sarf": float(m_f24),
            "r_24_12": float(m_f24 / m_f12),
            "r_12_05": float(m_f12 / m_f05),
            "F12_erf_1p05": float(1.05 * m_f12),
            "F24_erf_1p05": float(1.05 * m_f24),
        },
        "meinshausen2020_277": {
            "F12_sarf": float(mf12_277),
            "F24_sarf": float(mf24_277),
            "r_24_12": float(mf24_277 / mf12_277),
        },
        "byrne_goldblatt2014": {
            "F05_1": float(b05),
            "F12": float(b12),
            "F24": float(b24),
            "r_24_12": float(b24 / b12),
            "r_12_05": float(b12 / b05),
        },
        # He et al. (2023, Science abq6872 / arXiv:2210.12244):
        # IRF_2x increases +24% for 1st base-state doubling; IRF is ~2/3 of ERF
        # (and 76% of IRF delta propagates into total ERF in amip vs piClim-4x).
        # 24% * (2/3) = 16.0% central; bracket [12%, 20%].
        "he2023_irf_low": {"r_24_12": 1.12},
        "he2023_irf_central": {"r_24_12": 1.16},
        "he2023_irf_high": {"r_24_12": 1.20},
    }


# ---------------------------------------------------------------------------
# Branch-aligned piControl drift removal
# ---------------------------------------------------------------------------
def parse_branch_offset_years(rec):
    """Convert branch_time_in_parent to integer year offset in parent piControl."""
    bt = rec.get("branch_time_in_parent")
    if bt is None or (isinstance(bt, float) and np.isnan(bt)):
        return 0
    bt = float(bt)
    ptu = (rec.get("parent_time_units") or "").lower()
    cal = (rec.get("calendar") or "").lower()
    if "360" in cal:
        dpy = 360.0
    elif "365" in cal or "noleap" in cal:
        dpy = 365.0
    else:
        dpy = 365.2425
    if "day" in ptu:
        return int(round(bt / dpy))
    elif "year" in ptu:
        return int(round(bt))
    return 0


def load_run_anomaly(model, exp, member, meta_map, drift_mode="full_linear"):
    rec = meta_map.get((model, exp, member))
    if rec is None:
        return None
    df = pd.read_csv(os.path.join(DATA_DIR, f"{model}__{exp}__{member}.csv"))
    if exp == "piClim-4xCO2":
        # RFMIP ERF_4x MUST be differenced against piClim-control (not coupled piControl!)
        pc_path = os.path.join(DATA_DIR, f"{model}__piClim-control__{member}.csv")
        if not os.path.exists(pc_path):
            return None
        df_pc = pd.read_csv(pc_path)
        out = {"year": np.arange(1, len(df) + 1, dtype=np.float64), "b0": 0, "pi_member": member, "n_pi": len(df_pc)}
        for col in ["tas", "net_toa", "rlut", "rsdt", "rsut", "net_toa_cs", "cre_lw", "cre_sw", "cre_net"]:
            if col in df.columns and col in df_pc.columns:
                out[col] = df[col].values - float(df_pc[col].mean())
                out[f"{col}_pi_std"] = float(df_pc[col].std(ddof=1))
        return out
    # find parent piControl
    pvar = rec.get("parent_variant_label")
    pi_rec = None
    for cand_m in [pvar, member, "r1i1p1f1", "r1i1p1f2"]:
        if (model, "piControl", cand_m) in meta_map:
            pi_rec = meta_map[(model, "piControl", cand_m)]
            break
    if pi_rec is None:
        return None
    df_pi = pd.read_csv(os.path.join(DATA_DIR, f"{model}__piControl__{pi_rec['member']}.csv"))
    n = len(df)
    n_pi = len(df_pi)

    b0 = parse_branch_offset_years(rec)
    # Handle piControl that starts at a nonzero year offset (e.g., CanESM5 starts at yr 3700?)
    # Check time_coord difference if available
    if b0 < 0 or b0 >= n_pi:
        # fallback: use time_coord matching if same reference
        b0 = 0

    t_exp = np.arange(1, n + 1, dtype=np.float64) - 0.5  # mid-year
    t_pi = np.arange(1, n_pi + 1, dtype=np.float64) - 0.5

    if drift_mode == "matched_linear" and b0 + 30 <= n_pi:
        w0 = b0
        w1 = min(n_pi, b0 + max(n, 150))
        # if matched window shorter than n, fit over [max(0, n_pi-max(n,150)), n_pi]
        # Wait: for 999-yr CESM2 branched at yr 500 of 1200-yr piC, w0=500, w1=1200 (700 yrs!) -> linear fit extrapolates cleanly
        x_fit = t_pi[w0:w1]
        x_eval = t_pi[b0] + t_exp
    elif drift_mode == "full_linear":
        x_fit = t_pi
        x_eval = (t_pi[b0] if b0 < n_pi else 0.0) + t_exp
    elif drift_mode == "full_mean":
        x_fit = t_pi
        x_eval = None
    else:
        x_fit = t_pi
        x_eval = (t_pi[b0] if b0 < n_pi else 0.0) + t_exp

    out = {"year": np.arange(1, n + 1, dtype=np.float64), "b0": b0, "pi_member": pi_rec["member"], "n_pi": n_pi}
    for col in ["tas", "net_toa", "rlut", "rsdt", "rsut", "net_toa_cs", "cre_lw", "cre_sw", "cre_net"]:
        if col in df.columns and col in df_pi.columns:
            y_pi = df_pi[col].values
            if drift_mode == "matched_linear" and b0 + 30 <= n_pi:
                y_fit = y_pi[w0:w1]
            else:
                y_fit = y_pi
            if drift_mode == "full_mean":
                ref = np.mean(y_fit) * np.ones(n)
                slope = 0.0
            else:
                slope, intercept = np.polyfit(x_fit, y_fit, 1)
                ref = intercept + slope * x_eval
            out[col] = df[col].values - ref
            out[f"{col}_pi_slope_century"] = float(slope * 100.0)
            out[f"{col}_pi_mean"] = float(np.mean(y_fit))
            out[f"{col}_pi_std"] = float(np.std(y_fit, ddof=1))
    # Also store raw absolute tas mean of piC
    out["tas_abs"] = df["tas"].values
    out["tas_pi_ref"] = out["tas_abs"] - out["tas"]
    return out


# ---------------------------------------------------------------------------
# Equilibration estimators
# ---------------------------------------------------------------------------
def fit_gregory(dT, dN, yr_start=1, yr_end=None, fixed_F=None):
    if yr_end is None:
        yr_end = len(dT)
    sl = slice(yr_start - 1, min(yr_end, len(dT)))
    x = dT[sl]
    y = dN[sl]
    if fixed_F is None:
        A = np.column_stack([np.ones_like(x), x])
        beta, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
        F, alpha = float(beta[0]), float(beta[1])
    else:
        F = float(fixed_F)
        alpha = float(np.dot(x, y - F) / np.dot(x, x))
    Teq = -F / alpha if alpha < -1e-6 else np.nan
    resid = y - (F + alpha * x)
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    return {"F": F, "alpha": alpha, "Teq": float(Teq), "rmse_N": rmse, "n": len(x)}


def two_layer_exact(t, F, alpha, C, Cd, gamma, eps):
    """Exact analytical step-forcing solution of Held (2010) / Geoffroy (2013) 2L-EBM.

    Convention: alpha < 0 (W m^-2 K^-1), F > 0 for warming (or F < 0 for cooling).
    dT/dt  = (F + alpha*T - eps*gamma*(T - Td)) / C
    dTd/dt = gamma*(T - Td) / Cd
    N      = F + alpha*T - (eps - 1)*gamma*(T - Td)
    """
    lam = -alpha  # > 0
    b = (lam + eps * gamma) / C + gamma / Cd
    b_star = (lam + eps * gamma) / C - gamma / Cd
    delta = b * b - 4.0 * (lam * gamma) / (C * Cd)
    if delta <= 0:
        return None, None
    sdelta = np.sqrt(delta)
    tau_f = (2.0 * C * Cd) / (C * gamma + Cd * (lam + eps * gamma) + C * Cd * sdelta)
    # Wait: use exact eigenvalue form to avoid any typo!
    # Eigenvalues of A = [[-(lam+eps*gamma)/C, eps*gamma/C], [gamma/Cd, -gamma/Cd]]:
    # trace = -b, det = lam*gamma/(C*Cd)
    r1 = 0.5 * (b + sdelta)  # fast decay rate (>0)
    r2 = 0.5 * (b - sdelta)  # slow decay rate (>0)
    if r2 <= 0:
        return None, None
    # Exact matrix exponential via eigen-decomposition of 2x2:
    # Steady state: Ts = Td_s = F / lam. Anomaly u = [T - Ts, Td - Ts], u(0) = [-Ts, -Ts].
    # du/dt = A u. With (A + r1 I) v1 = 0:
    # (-(lam+eps*gamma)/C + r1) v1_0 + (eps*gamma/C) v1_1 = 0 => v1_0 = -eps*gamma/C, v1_1 = r1 - (lam+eps*gamma)/C
    # Easier: use exact Geoffroy (2013) a_f, a_s, phi_f, phi_s formulas AND verify ODE residual!
    # At t=0: T(0)=0, Td(0)=0 => T'(0) = F/C, Td'(0) = 0.
    # T(t) = Ts * (1 - cf * exp(-r1*t) - cs * exp(-r2*t))
    # T(0)=0 => cf + cs = 1
    # T'(0) = Ts * (cf*r1 + cs*r2) = F/C = lam*Ts/C => cf*r1 + (1-cf)*r2 = lam/C => cf = (lam/C - r2)/(r1 - r2)
    Ts = F / lam
    cf = (lam / C - r2) / (r1 - r2)
    cs = 1.0 - cf
    ef = np.exp(-r1 * t)
    es = np.exp(-r2 * t)
    T = Ts * (1.0 - cf * ef - cs * es)
    # From second ODE: gamma*(T - Td) = Cd * dTd/dt, and from first ODE:
    # eps*gamma*(T - Td) = F + alpha*T - C*dT/dt
    dTdt = Ts * (cf * r1 * ef + cs * r2 * es)
    H = (F + alpha * T - C * dTdt) / eps  # = gamma * (T - Td)
    N = F + alpha * T - (eps - 1.0) * H
    return T, N


def fit_two_layer(t, dT, dN, fix_eps=False, eps_init=1.2, sigma_T=None, sigma_N=None, n_starts=6):
    """Joint NLS fit of Geoffroy (2013) 2L-EBM to annual (dT, dN).

    Works for both warming (F > 0) and cooling (F < 0) runs.
    """
    sgn = 1.0 if np.mean(dT[-min(30, len(dT)):]) >= 0 else -1.0
    if sigma_T is None:
        # estimate interannual noise from first differences / sqrt(2)
        sigma_T = max(float(np.std(np.diff(dT)) / np.sqrt(2.0)), 0.05)
    if sigma_N is None:
        sigma_N = max(float(np.std(np.diff(dN)) / np.sqrt(2.0)), 0.15)

    g = fit_gregory(dT, dN)
    F0 = max(abs(g["F"]), 1.0)
    lam0 = np.clip(-g["alpha"], 0.3, 3.0)

    # Parameter vector: [F_mag, lam, C, log_Cd, gamma, (eps)]
    starts = [
        (F0, lam0, 7.0, np.log(100.0), 0.7, eps_init),
        (F0 * 1.1, lam0 * 0.85, 5.0, np.log(200.0), 0.6, 1.3),
        (F0 * 1.15, lam0 * 0.7, 8.0, np.log(350.0), 0.8, 1.6),
        (F0 * 0.95, lam0 * 1.1, 10.0, np.log(60.0), 1.0, 1.0),
        (F0 * 1.05, lam0 * 0.9, 6.0, np.log(120.0), 0.5, 0.9),
        (F0 * 1.2, lam0 * 0.6, 7.5, np.log(500.0), 0.7, 1.8),
    ][:n_starts]

    if fix_eps:
        lb = np.array([0.2, 0.1, 1.0, np.log(10.0), 0.05])
        ub = np.array([20.0, 5.0, 30.0, np.log(5000.0), 5.0])
    else:
        lb = np.array([0.2, 0.1, 1.0, np.log(10.0), 0.05, 0.5])
        ub = np.array([20.0, 5.0, 30.0, np.log(5000.0), 5.0, 3.0])

    def resid(p):
        F = sgn * p[0]
        lam, C, log_Cd, gamma = p[1], p[2], p[3], p[4]
        eps = 1.0 if fix_eps else p[5]
        Tm, Nm = two_layer_exact(t, F, -lam, C, np.exp(log_Cd), gamma, eps)
        if Tm is None or not (np.all(np.isfinite(Tm)) and np.all(np.isfinite(Nm))):
            return np.full(2 * len(t), 1e4)
        return np.concatenate([(Tm - dT) / sigma_T, (Nm - dN) / sigma_N])

    best = None
    for st in starts:
        p0 = np.array(st[:5] if fix_eps else st, dtype=np.float64)
        p0 = np.clip(p0, lb * 1.001, ub * 0.999)
        try:
            res = least_squares(resid, p0, bounds=(lb, ub), max_nfev=3000, ftol=1e-10, xtol=1e-10)
            if best is None or res.cost < best.cost:
                best = res
        except Exception:
            continue

    p = best.x
    F = sgn * float(p[0])
    alpha = -float(p[1])
    C = float(p[2])
    Cd = float(np.exp(p[3]))
    gamma = float(p[4])
    eps = 1.0 if fix_eps else float(p[5])
    Tm, Nm = two_layer_exact(t, F, alpha, C, Cd, gamma, eps)
    # eigenvalues for reporting timescales
    b = (p[1] + eps * gamma) / C + gamma / Cd
    sdelta = np.sqrt(max(b * b - 4.0 * p[1] * gamma / (C * Cd), 0.0))
    tau_f = 2.0 / (b + sdelta)
    tau_s = 2.0 / (b - sdelta)
    return {
        "F": F,
        "alpha": alpha,
        "Teq": float(-F / alpha),
        "C": C,
        "Cd": Cd,
        "gamma": gamma,
        "eps": eps,
        "tau_f": float(tau_f),
        "tau_s": float(tau_s),
        "rmse_T": float(np.sqrt(np.mean((Tm - dT) ** 2))),
        "rmse_N": float(np.sqrt(np.mean((Nm - dN) ** 2))),
        "cost": float(best.cost),
        "sigma_T": float(sigma_T),
        "sigma_N": float(sigma_N),
        "T_1000": float(two_layer_exact(np.array([1000.0]), F, alpha, C, Cd, gamma, eps)[0][0]),
        "T_5000": float(two_layer_exact(np.array([5000.0]), F, alpha, C, Cd, gamma, eps)[0][0]),
        "N_end": float(Nm[-1]),
        "T_end": float(Tm[-1]),
        "success": bool(best.success),
    }


def fit_k_exp(t, dT, dN, K=2, sigma_T=None, sigma_N=None, fixed_F=None):
    """Joint K-mode exponential fit sharing decay timescales tau_k across T(t) and N(t).

    T(t) = Teq - sum_k a_k exp(-t/tau_k)  (with sum a_k = Teq so T(0)=0)
    N(t) = sum_k b_k exp(-t/tau_k)
    Strictly ordered timescales tau_1 < tau_2 < ... < tau_K, positive a_k, b_k (times sign).
    If fixed_F is provided, enforces sum(b_k) = fixed_F (penalized tightly via soft
    constraint / exact reparameterization of b_K = fixed_F - sum_{k<K} b_k).
    """
    sgn = 1.0 if np.mean(dT[-min(30, len(dT)):]) >= 0 else -1.0
    if sigma_T is None:
        sigma_T = max(float(np.std(np.diff(dT)) / np.sqrt(2.0)), 0.05)
    if sigma_N is None:
        sigma_N = max(float(np.std(np.diff(dN)) / np.sqrt(2.0)), 0.15)
    g = fit_gregory(dT, dN)
    Teq0 = max(abs(g["Teq"]), 1.0)
    F0 = abs(fixed_F) if fixed_F is not None else max(abs(g["F"]), 1.0)

    if K == 1:
        tau_inits = [[10.0], [30.0], [100.0]]
        lb = np.array([0.5, 0.2, np.log(0.5)])
        ub = np.array([30.0, 20.0, np.log(3000.0)])
    elif K == 2:
        tau_inits = [[4.0, 200.0], [5.0, 500.0], [8.0, 1000.0], [3.0, 80.0]]
        lb = np.array([0.05, 0.05, 0.0, 0.0, np.log(0.5), np.log(20.0)])
        ub = np.array([25.0, 25.0, 20.0, 20.0, np.log(50.0), np.log(5000.0)])
    elif K == 3:
        tau_inits = [[3.0, 40.0, 500.0], [4.0, 100.0, 1200.0], [2.0, 25.0, 300.0]]
        lb = np.array([0.02, 0.02, 0.02, 0.0, 0.0, 0.0, np.log(0.5), np.log(15.0), np.log(150.0)])
        ub = np.array([20.0, 20.0, 20.0, 20.0, 20.0, 20.0, np.log(25.0), np.log(300.0), np.log(6000.0)])
    else:
        raise ValueError(K)

    def unpack(p):
        if K == 1:
            return p[0:1], p[1:2], np.exp(p[2:3])
        return p[0:K], p[K:2*K], np.exp(p[2*K:3*K])

    def resid(p):
        a, b, tau = unpack(p)
        if K > 1 and np.any(np.diff(tau) <= 0):
            return np.full(2 * len(t) + (1 if fixed_F is not None else 0), 1e4)
        E = np.exp(-t[:, None] / tau[None, :])
        Teq = sgn * a.sum()
        Tm = Teq - sgn * (E @ a)
        Nm = sgn * (E @ b)
        r = np.concatenate([(Tm - dT) / sigma_T, (Nm - dN) / sigma_N])
        if fixed_F is not None:
            r = np.concatenate([r, [1e3 * (b.sum() - F0) / sigma_N]])
        return r

    best = None
    for ti in tau_inits:
        if K == 1:
            p0 = np.array([Teq0, F0, np.log(ti[0])])
        elif K == 2:
            p0 = np.array([0.6 * Teq0, 0.4 * Teq0, 0.6 * F0, 0.4 * F0, np.log(ti[0]), np.log(ti[1])])
        else:
            p0 = np.array([0.45 * Teq0, 0.3 * Teq0, 0.25 * Teq0, 0.5 * F0, 0.3 * F0, 0.2 * F0, np.log(ti[0]), np.log(ti[1]), np.log(ti[2])])
        p0 = np.clip(p0, lb * 1.001 + 1e-6, ub * 0.999)
        res = least_squares(resid, p0, bounds=(lb, ub), max_nfev=4000, ftol=1e-10, xtol=1e-10)
        if best is None or res.cost < best.cost:
            best = res

    a, b, tau = unpack(best.x)
    Teq = float(sgn * a.sum())
    F = float(sgn * b.sum())
    alpha = float(-F / Teq) if abs(Teq) > 1e-6 else np.nan
    E = np.exp(-t[:, None] / tau[None, :])
    Tm = Teq - sgn * (E @ a)
    Nm = sgn * (E @ b)
    n_obs = 2 * len(t)
    k_par = 3 * K - (1 if fixed_F is not None else 0)
    data_cost = 0.5 * (np.sum(((Tm - dT) / sigma_T) ** 2) + np.sum(((Nm - dN) / sigma_N) ** 2))
    bic = n_obs * np.log(2.0 * data_cost / n_obs) + k_par * np.log(n_obs)
    return {
        "K": K,
        "F": F,
        "alpha": alpha,
        "Teq": Teq,
        "a": [float(x) for x in sgn * a],
        "b": [float(x) for x in sgn * b],
        "tau": [float(x) for x in tau],
        "rmse_T": float(np.sqrt(np.mean((Tm - dT) ** 2))),
        "rmse_N": float(np.sqrt(np.mean((Nm - dN) ** 2))),
        "cost": float(data_cost),
        "bic": float(bic),
    }


def block_bootstrap_gregory(dT, dN, block_len=10, n_boot=2000, seed=42, yr_start=1, yr_end=None):
    """Residual moving-block bootstrap for Gregory OLS regression.

    Resamples contiguous blocks of residuals r = dN - (F_hat + alpha_hat * dT)
    while keeping the non-stationary forcing-response design points dT fixed,
    preserving interannual/decadal autocorrelation without distorting curvature.
    """
    rng = np.random.default_rng(seed)
    if yr_end is None:
        yr_end = len(dT)
    x = dT[yr_start - 1 : min(yr_end, len(dT))]
    y = dN[yr_start - 1 : min(yr_end, len(dN))]
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = np.dot(x - xm, x - xm)
    slope0 = float(np.dot(x - xm, y - ym) / sxx)
    F0 = float(ym - slope0 * xm)
    yhat = F0 + slope0 * x
    resid = y - yhat
    n_blocks = int(np.ceil(n / block_len))
    starts_max = n - block_len + 1
    F_s = np.empty(n_boot)
    a_s = np.empty(n_boot)
    T_s = np.empty(n_boot)
    dx = x - xm
    for b in range(n_boot):
        st = rng.integers(0, starts_max, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in st])[:n]
        yb = yhat + resid[idx]
        ybm = yb.mean()
        slope = float(np.dot(dx, yb - ybm) / sxx)
        F = float(ybm - slope * xm)
        F_s[b] = F
        a_s[b] = slope
        T_s[b] = -F / slope if slope < -1e-6 else np.nan
    return F_s, a_s, T_s


def block_bootstrap_two_layer(t, dT, dN, p_fit, block_len=10, n_boot=300, seed=123, fix_eps=False):
    """Residual moving-block bootstrap for 2L-EBM preserving autocorrelation."""
    rng = np.random.default_rng(seed)
    Tm, Nm = two_layer_exact(t, p_fit["F"], p_fit["alpha"], p_fit["C"], p_fit["Cd"], p_fit["gamma"], p_fit["eps"])
    rT = dT - Tm
    rN = dN - Nm
    n = len(t)
    n_blocks = int(np.ceil(n / block_len))
    starts_max = max(1, n - block_len + 1)
    sT = p_fit["sigma_T"]
    sN = p_fit["sigma_N"]
    sgn = 1.0 if p_fit["F"] >= 0 else -1.0
    if fix_eps:
        lb = np.array([0.2, 0.1, 1.0, np.log(10.0), 0.05])
        ub = np.array([20.0, 5.0, 30.0, np.log(5000.0), 5.0])
        p_init = np.array([abs(p_fit["F"]), -p_fit["alpha"], p_fit["C"], np.log(p_fit["Cd"]), p_fit["gamma"]])
    else:
        lb = np.array([0.2, 0.1, 1.0, np.log(10.0), 0.05, 0.5])
        ub = np.array([20.0, 5.0, 30.0, np.log(5000.0), 5.0, 3.0])
        p_init = np.array([abs(p_fit["F"]), -p_fit["alpha"], p_fit["C"], np.log(p_fit["Cd"]), p_fit["gamma"], p_fit["eps"]])
    p_init = np.clip(p_init, lb * 1.001, ub * 0.999)

    F_s, a_s, T_s = [], [], []
    for _ in range(n_boot):
        st = rng.integers(0, starts_max, size=n_blocks)
        idx = np.concatenate([np.arange(s, s + block_len) for s in st])[:n]
        Tb = Tm + rT[idx]
        Nb = Nm + rN[idx]

        def resid(p):
            F = sgn * p[0]
            eps = 1.0 if fix_eps else p[5]
            tm, nm = two_layer_exact(t, F, -p[1], p[2], np.exp(p[3]), p[4], eps)
            if tm is None or not (np.all(np.isfinite(tm)) and np.all(np.isfinite(nm))):
                return np.full(2 * n, 1e4)
            return np.concatenate([(tm - Tb) / sT, (nm - Nb) / sN])

        res = least_squares(resid, p_init, bounds=(lb, ub), max_nfev=600, ftol=1e-7, xtol=1e-7)
        p = res.x
        F_s.append(sgn * float(p[0]))
        a_s.append(-float(p[1]))
        T_s.append(float(p[0] / p[1]))
    return np.array(F_s), np.array(a_s), np.array(T_s)


def shapley_decompose(F12, a12, F14, a14):
    """Exact symmetric Shapley decomposition of D = dT(2x->4x) - dT(1x->2x)."""
    dT12 = -F12 / a12
    dT14 = -F14 / a14
    dT24 = dT14 - dT12
    F24 = F14 - F12
    a24 = -F24 / dT24
    D = dT24 - dT12
    D_F = -0.5 * (1.0 / a12 + 1.0 / a24) * (F24 - F12)
    D_alpha = 0.5 * (F12 + F24) * (-1.0 / a24 + 1.0 / a12)
    return {
        "dT12": float(dT12),
        "dT14": float(dT14),
        "dT24": float(dT24),
        "D": float(D),
        "R": float(dT14 / (2.0 * dT12)),
        "shortfall_pct": float(100.0 * (1.0 - 2.0 * dT12 / dT14)),
        "F12": float(F12),
        "F14": float(F14),
        "F24": float(F24),
        "r_F": float(F24 / F12),
        "a12": float(a12),
        "a14": float(a14),
        "a24": float(a24),
        "dalpha_dT_eff": float((a14 - a12) / (0.5 * dT14)),
        "dalpha_dT_inc": float((a24 - a12) / (0.5 * dT14)),
        "D_F": float(D_F),
        "D_alpha": float(D_alpha),
        "identity_err": float(abs((D_F + D_alpha) - D)),
    }


def main():
    meta_list = json.load(open(os.path.join(DATA_DIR, "metadata.json")))
    meta_map = {(r["model"], r["experiment"], r["member"]): r for r in meta_list}

    fr = forcing_ratios(284.317)
    results = {"forcing_ratios": fr, "flagship": {}, "extra_giss": {}, "oos_benchmark": {}, "drift_sensitivity": {}, "convergence": {}, "clearsky": {}}

    # Load Zelinka table if present for cross-validation
    zel_path = os.path.join(DATA_DIR, "zelinka_cmip6_subset.json")
    zel_data = json.load(open(zel_path)) if os.path.exists(zel_path) else {}

    all_pairs = FLAGSHIP + EXTRA_GISS
    for model, mem in all_pairs:
        is_flag = (model, mem) in FLAGSHIP
        r2 = load_run_anomaly(model, "abrupt-2xCO2", mem, meta_map, "full_linear")
        r4 = load_run_anomaly(model, "abrupt-4xCO2", mem, meta_map, "full_linear")
        r05 = load_run_anomaly(model, "abrupt-0p5xCO2", mem, meta_map, "full_linear")
        r_pc = load_run_anomaly(model, "piClim-4xCO2", mem, meta_map, "full_mean")
        if r_pc is None and model == "GISS-E2-1-G":
            r_pc = load_run_anomaly(model, "piClim-4xCO2", "r1i1p1f2", meta_map, "full_mean")

        if r2 is None or r4 is None:
            print(f"[MISSING] {model} {mem}")
            continue

        # Time midpoints (yr 0.5, 1.5, ...)
        t2 = r2["year"] - 0.5
        t4 = r4["year"] - 0.5
        n2, n4 = len(t2), len(t4)

        # Common 150-yr Gregory (standard CMIP6)
        g2_150 = fit_gregory(r2["tas"], r2["net_toa"], 1, 150)
        g4_150 = fit_gregory(r4["tas"], r4["net_toa"], 1, 150)
        g2_21_150 = fit_gregory(r2["tas"], r2["net_toa"], 21, 150)
        g4_21_150 = fit_gregory(r4["tas"], r4["net_toa"], 21, 150)
        g2_1_20 = fit_gregory(r2["tas"], r2["net_toa"], 1, 20)
        g4_1_20 = fit_gregory(r4["tas"], r4["net_toa"], 1, 20)
        g2_full = fit_gregory(r2["tas"], r2["net_toa"], 1, n2)
        g4_full = fit_gregory(r4["tas"], r4["net_toa"], 1, n4)
        g2_21_full = fit_gregory(r2["tas"], r2["net_toa"], 21, n2)
        g4_21_full = fit_gregory(r4["tas"], r4["net_toa"], 21, n4)

        # Last-20-yr warming ratio (direct comparison to Poletti et al. 2024!)
        T2_last20 = float(np.mean(r2["tas"][130:150]))
        T4_last20 = float(np.mean(r4["tas"][130:150]))
        N2_last20 = float(np.mean(r2["net_toa"][130:150]))
        N4_last20 = float(np.mean(r4["net_toa"][130:150]))

        # Two-layer EBM fits (eps=1 and eps free) on full length AND on 1-150 yr
        ebm2_e1 = fit_two_layer(t2, r2["tas"], r2["net_toa"], fix_eps=True)
        ebm4_e1 = fit_two_layer(t4, r4["tas"], r4["net_toa"], fix_eps=True)
        ebm2_ef = fit_two_layer(t2, r2["tas"], r2["net_toa"], fix_eps=False)
        ebm4_ef = fit_two_layer(t4, r4["tas"], r4["net_toa"], fix_eps=False)

        # K-exp fits (K=1, 2, 3) on full length
        k2_1 = fit_k_exp(t2, r2["tas"], r2["net_toa"], K=1)
        k2_2 = fit_k_exp(t2, r2["tas"], r2["net_toa"], K=2)
        k2_3 = fit_k_exp(t2, r2["tas"], r2["net_toa"], K=3)
        k4_1 = fit_k_exp(t4, r4["tas"], r4["net_toa"], K=1)
        k4_2 = fit_k_exp(t4, r4["tas"], r4["net_toa"], K=2)
        k4_3 = fit_k_exp(t4, r4["tas"], r4["net_toa"], K=3)

        # piClim-4xCO2 fixed-SST ERF (if available)
        piclim = None
        if r_pc is not None:
            erf4_fsst = float(np.mean(r_pc["net_toa"]))
            se4_fsst = float(np.std(r_pc["net_toa"], ddof=1) / np.sqrt(len(r_pc["net_toa"])))
            dT4_land = float(np.mean(r_pc["tas"]))
            # Hansen (2005) / Smith (2020) land-warming adjustment check (~ -alpha * dT_land)
            erf4_adj = erf4_fsst - g4_150["alpha"] * dT4_land
            g4_pc_21_150 = fit_gregory(r4["tas"], r4["net_toa"], 21, 150, fixed_F=erf4_fsst)
            g4_pc_51_150 = fit_gregory(r4["tas"], r4["net_toa"], 51, 150, fixed_F=erf4_fsst)
            g4_pc_101_150 = fit_gregory(r4["tas"], r4["net_toa"], 101, 150, fixed_F=erf4_fsst)
            g4_pc_full = fit_gregory(r4["tas"], r4["net_toa"], 51, n4, fixed_F=erf4_fsst) if n4 > 150 else g4_pc_51_150
            g4_pca_51_150 = fit_gregory(r4["tas"], r4["net_toa"], 51, 150, fixed_F=erf4_adj)
            g4_pca_full = fit_gregory(r4["tas"], r4["net_toa"], 51, n4, fixed_F=erf4_adj) if n4 > 150 else g4_pca_51_150
            k4_3_pc = fit_k_exp(t4, r4["tas"], r4["net_toa"], K=3, fixed_F=erf4_fsst)
            piclim = {
                "n_years": len(r_pc["year"]),
                "erf4_fsst": erf4_fsst,
                "se_erf4": se4_fsst,
                "dT_land": dT4_land,
                "erf4_land_adj": float(erf4_adj),
                "g4_pc_21_150": g4_pc_21_150,
                "g4_pc_51_150": g4_pc_51_150,
                "g4_pc_101_150": g4_pc_101_150,
                "g4_pc_full": g4_pc_full,
                "g4_pca_51_150": g4_pca_51_150,
                "g4_pca_full": g4_pca_full,
                "k4_3_pc": k4_3_pc,
                "implied_rF_vs_g2": float(erf4_fsst / g2_150["F"] - 1.0),
                "implied_rF_vs_e1": float(erf4_fsst / ebm2_e1["F"] - 1.0),
            }

        # Tail estimates for long runs (>150 yr)
        tail = {}
        if n4 > 200:
            tail["g4_101_end"] = fit_gregory(r4["tas"], r4["net_toa"], 101, n4)
            tail["g4_151_end"] = fit_gregory(r4["tas"], r4["net_toa"], 151, n4)
            tail["T4_last50"] = float(np.mean(r4["tas"][-50:]))
            tail["N4_last50"] = float(np.mean(r4["net_toa"][-50:]))
            tail["Teq_last50_plus_resid"] = float(tail["T4_last50"] - tail["N4_last50"] / tail["g4_151_end"]["alpha"]) if tail["g4_151_end"]["alpha"] < -0.05 else np.nan
        if n4 > 600:
            tail["g4_301_end"] = fit_gregory(r4["tas"], r4["net_toa"], 301, n4)
            tail["g4_501_end"] = fit_gregory(r4["tas"], r4["net_toa"], 501, n4)
            tail["T4_last100"] = float(np.mean(r4["tas"][-100:]))
            tail["N4_last100"] = float(np.mean(r4["net_toa"][-100:]))
            tail["Teq_last100_plus_resid"] = float(tail["T4_last100"] - tail["N4_last100"] / tail["g4_301_end"]["alpha"]) if tail["g4_301_end"]["alpha"] < -0.05 else np.nan

        # 0.5xCO2 if present
        half = None
        if r05 is not None:
            t05 = r05["year"] - 0.5
            g05_150 = fit_gregory(r05["tas"], r05["net_toa"], 1, 150)
            g05_full = fit_gregory(r05["tas"], r05["net_toa"], 1, len(t05))
            ebm05_e1 = fit_two_layer(t05, r05["tas"], r05["net_toa"], fix_eps=True)
            ebm05_ef = fit_two_layer(t05, r05["tas"], r05["net_toa"], fix_eps=False)
            half = {"n_years": len(t05), "g_150": g05_150, "g_full": g05_full,
                    "ebm_e1": ebm05_e1, "ebm_ef": ebm05_ef,
                    "T_last20": float(np.mean(r05["tas"][130:150])), "N_last20": float(np.mean(r05["net_toa"][130:150])),
                    "dT_05_1_g150": -g05_150["Teq"], "dT_05_1_ebm_ef": -ebm05_ef["Teq"],
                    "D_05_1_2_g150": g2_150["Teq"] - (-g05_150["Teq"]),
                    "D_05_1_2_ebm_ef": ebm2_ef["Teq"] - (-ebm05_ef["Teq"])}

        # Shapley decompositions
        decomp = {
            "greg_150": shapley_decompose(g2_150["F"], g2_150["alpha"], g4_150["F"], g4_150["alpha"]),
            "greg_21_150": shapley_decompose(g2_21_150["F"], g2_21_150["alpha"], g4_21_150["F"], g4_21_150["alpha"]),
            "greg_full": shapley_decompose(g2_full["F"], g2_full["alpha"], g4_full["F"], g4_full["alpha"]),
            "ebm_e1": shapley_decompose(ebm2_e1["F"], ebm2_e1["alpha"], ebm4_e1["F"], ebm4_e1["alpha"]),
            "ebm_ef": shapley_decompose(ebm2_ef["F"], ebm2_ef["alpha"], ebm4_ef["F"], ebm4_ef["alpha"]),
        }
        # Fixed-forcing-ratio decompositions applied to equilibrated Teq from (a) Greg-150 and (b) 2L-EBM (eps free)
        for label, dT12_val, dT14_val, F12_ref in [
            ("greg150", g2_150["Teq"], g4_150["Teq"], g2_150["F"]),
            ("ebm_e1", ebm2_e1["Teq"], ebm4_e1["Teq"], ebm2_e1["F"]),
            ("ebm_ef", ebm2_ef["Teq"], ebm4_ef["Teq"], ebm2_ef["F"]),
        ]:
            for fkey, fval in [
                ("meinshausen2020", fr["meinshausen2020_284"]["r_24_12"]),
                ("byrne_goldblatt2014", fr["byrne_goldblatt2014"]["r_24_12"]),
                ("he2023_low", fr["he2023_irf_low"]["r_24_12"]),
                ("he2023_central", fr["he2023_irf_central"]["r_24_12"]),
                ("he2023_high", fr["he2023_irf_high"]["r_24_12"]),
            ]:
                F12_f = F12_ref
                F14_f = F12_f * (1.0 + fval)
                a12_f = -F12_f / dT12_val
                a14_f = -F14_f / dT14_val
                decomp[f"{label}__{fkey}"] = shapley_decompose(F12_f, a12_f, F14_f, a14_f)

        # Zelinka validation check (abrupt-4xCO2, yrs 1-150)
        zel_chk = None
        if model in zel_data and mem in zel_data[model]:
            z = zel_data[model][mem]
            zel_chk = {
                "zel_ECS": z["ECS"], "our_ECS": 0.5 * g4_150["Teq"], "diff_ECS": 0.5 * g4_150["Teq"] - z["ECS"],
                "zel_ERF2x": z["ERF2x"], "our_ERF2x": 0.5 * g4_150["F"], "diff_ERF2x": 0.5 * g4_150["F"] - z["ERF2x"],
                "zel_NET": z["NET"], "our_NET": g4_150["alpha"], "diff_NET": g4_150["alpha"] - z["NET"],
            }

        # Block bootstrap (flagship models only for 2L-EBM to keep runtime crisp)
        boot = {}
        if is_flag:
            F2b, a2b, T2b = block_bootstrap_gregory(r2["tas"], r2["net_toa"], block_len=10, n_boot=4000, seed=101, yr_start=1, yr_end=150)
            F4b, a4b, T4b = block_bootstrap_gregory(r4["tas"], r4["net_toa"], block_len=10, n_boot=4000, seed=202, yr_start=1, yr_end=150)
            Db = T4b - 2.0 * T2b
            Rb = T4b / (2.0 * T2b)
            boot["greg_150_B10_N4000"] = {
                "T2_ci95": [float(np.nanpercentile(T2b, 2.5)), float(np.nanpercentile(T2b, 97.5))],
                "T4_ci95": [float(np.nanpercentile(T4b, 2.5)), float(np.nanpercentile(T4b, 97.5))],
                "D_median": float(np.nanmedian(Db)),
                "D_ci68": [float(np.nanpercentile(Db, 16)), float(np.nanpercentile(Db, 84))],
                "D_ci95": [float(np.nanpercentile(Db, 2.5)), float(np.nanpercentile(Db, 97.5))],
                "R_ci95": [float(np.nanpercentile(Rb, 2.5)), float(np.nanpercentile(Rb, 97.5))],
                "P_D_gt_0": float(np.nanmean(Db > 0)),
                "nan_frac": float(np.mean(~np.isfinite(Db))),
            }
            # 2L-EBM (eps free) bootstrap (N=200 for speed on 1 CPU)
            _, _, T2eb = block_bootstrap_two_layer(t2, r2["tas"], r2["net_toa"], ebm2_ef, block_len=10, n_boot=200, seed=303, fix_eps=False)
            _, _, T4eb = block_bootstrap_two_layer(t4, r4["tas"], r4["net_toa"], ebm4_ef, block_len=10, n_boot=200, seed=404, fix_eps=False)
            Deb = T4eb - 2.0 * T2eb
            Reb = T4eb / (2.0 * T2eb)
            boot["ebm_ef_B10_N200"] = {
                "T2_ci68": [float(np.nanpercentile(T2eb, 16)), float(np.nanpercentile(T2eb, 84))],
                "T2_ci95": [float(np.nanpercentile(T2eb, 2.5)), float(np.nanpercentile(T2eb, 97.5))],
                "T4_ci68": [float(np.nanpercentile(T4eb, 16)), float(np.nanpercentile(T4eb, 84))],
                "T4_ci95": [float(np.nanpercentile(T4eb, 2.5)), float(np.nanpercentile(T4eb, 97.5))],
                "D_median": float(np.nanmedian(Deb)),
                "D_ci68": [float(np.nanpercentile(Deb, 16)), float(np.nanpercentile(Deb, 84))],
                "D_ci95": [float(np.nanpercentile(Deb, 2.5)), float(np.nanpercentile(Deb, 97.5))],
                "R_ci95": [float(np.nanpercentile(Reb, 2.5)), float(np.nanpercentile(Reb, 97.5))],
            }

        entry = {
            "model": model,
            "member": mem,
            "n_years_2x": n2,
            "n_years_4x": n4,
            "pi_member": r2["pi_member"],
            "b0_2x": r2["b0"],
            "b0_4x": r4["b0"],
            "pi_slope_net_toa_century": r2["net_toa_pi_slope_century"],
            "pi_slope_tas_century": r2["tas_pi_slope_century"],
            "tas_pi_mean_K": r2["tas_pi_mean"],
            "T2_last20": T2_last20,
            "T4_last20": T4_last20,
            "N2_last20": N2_last20,
            "N4_last20": N4_last20,
            "shortfall_last20_pct": float(100.0 * (1.0 - 2.0 * T2_last20 / T4_last20)),
            "g2_1_20": g2_1_20, "g4_1_20": g4_1_20,
            "g2_150": g2_150, "g4_150": g4_150,
            "g2_21_150": g2_21_150, "g4_21_150": g4_21_150,
            "g2_full": g2_full, "g4_full": g4_full,
            "g2_21_full": g2_21_full, "g4_21_full": g4_21_full,
            "ebm2_e1": ebm2_e1, "ebm4_e1": ebm4_e1,
            "ebm2_ef": ebm2_ef, "ebm4_ef": ebm4_ef,
            "k2_1": k2_1, "k2_2": k2_2, "k2_3": k2_3,
            "k4_1": k4_1, "k4_2": k4_2, "k4_3": k4_3,
            "piclim": piclim,
            "tail": tail,
            "half": half,
            "decomp": decomp,
            "zelinka_check": zel_chk,
            "boot": boot,
        }

        if is_flag:
            results["flagship"][model] = entry
        else:
            results["extra_giss"][f"{model}__{mem}"] = entry

        # Clear-sky vs CRE feedback change (where available)
        if is_flag and "net_toa_cs" in r2 and "net_toa_cs" in r4:
            cs2 = fit_gregory(r2["tas"], r2["net_toa_cs"], 1, 150)
            cs4 = fit_gregory(r4["tas"], r4["net_toa_cs"], 1, 150)
            clw2 = fit_gregory(r2["tas"], r2["cre_lw"], 1, 150)
            clw4 = fit_gregory(r4["tas"], r4["cre_lw"], 1, 150)
            csw2 = fit_gregory(r2["tas"], r2["cre_sw"], 1, 150)
            csw4 = fit_gregory(r4["tas"], r4["cre_sw"], 1, 150)
            cnet2 = fit_gregory(r2["tas"], r2["cre_net"], 1, 150)
            cnet4 = fit_gregory(r4["tas"], r4["cre_net"], 1, 150)
            results["clearsky"][model] = {
                "cs_a2": cs2["alpha"], "cs_a4": cs4["alpha"], "cs_da": cs4["alpha"] - cs2["alpha"],
                "cre_net_a2": cnet2["alpha"], "cre_net_a4": cnet4["alpha"], "cre_net_da": cnet4["alpha"] - cnet2["alpha"],
                "cre_lw_a2": clw2["alpha"], "cre_lw_a4": clw4["alpha"], "cre_lw_da": clw4["alpha"] - clw2["alpha"],
                "cre_sw_a2": csw2["alpha"], "cre_sw_a4": csw4["alpha"], "cre_sw_da": csw4["alpha"] - csw2["alpha"],
                "net_da": g4_150["alpha"] - g2_150["alpha"],
                "cs_F2": cs2["F"], "cs_F4": cs4["F"], "cs_rF": (cs4["F"] - cs2["F"]) / cs2["F"],
                "cre_net_F2": cnet2["F"], "cre_net_F4": cnet4["F"],
            }

        # Drift-mode sensitivity for flagship models
        if is_flag:
            ds = {}
            for dm in ["full_linear", "matched_linear", "full_mean"]:
                a2d = load_run_anomaly(model, "abrupt-2xCO2", mem, meta_map, dm)
                a4d = load_run_anomaly(model, "abrupt-4xCO2", mem, meta_map, dm)
                g2d = fit_gregory(a2d["tas"], a2d["net_toa"], 1, 150)
                g4d = fit_gregory(a4d["tas"], a4d["net_toa"], 1, 150)
                ds[dm] = {"dT12": g2d["Teq"], "dT14": g4d["Teq"], "D": g4d["Teq"] - 2.0 * g2d["Teq"]}
            results["drift_sensitivity"][model] = ds

        # Out-of-sample equilibration benchmark for long runs (>200 yr)
        if is_flag and n4 > 200:
            # Train ONLY on years 1..150, compare against full-run tail truth!
            truth_T_last50 = float(np.mean(r4["tas"][-50:]))
            truth_N_last50 = float(np.mean(r4["net_toa"][-50:]))
            truth_g_tail = fit_gregory(r4["tas"], r4["net_toa"], 151, n4)
            truth_Teq_ext = float(truth_T_last50 - truth_N_last50 / truth_g_tail["alpha"])
            t150 = t4[:150]
            T150, N150 = r4["tas"][:150], r4["net_toa"][:150]
            ebm_e1_150 = fit_two_layer(t150, T150, N150, fix_eps=True)
            ebm_ef_150 = fit_two_layer(t150, T150, N150, fix_eps=False)
            k2_150 = fit_k_exp(t150, T150, N150, K=2)
            k3_150 = fit_k_exp(t150, T150, N150, K=3)
            k3_pc_150 = fit_k_exp(t150, T150, N150, K=3, fixed_F=piclim["erf4_fsst"]) if piclim else None
            # Predict mean T over final 50 yrs of the actual simulation window
            t_tail = t4[-50:]
            p_e1_tail = float(np.mean(two_layer_exact(t_tail, ebm_e1_150["F"], ebm_e1_150["alpha"], ebm_e1_150["C"], ebm_e1_150["Cd"], ebm_e1_150["gamma"], 1.0)[0]))
            p_ef_tail = float(np.mean(two_layer_exact(t_tail, ebm_ef_150["F"], ebm_ef_150["alpha"], ebm_ef_150["C"], ebm_ef_150["Cd"], ebm_ef_150["gamma"], ebm_ef_150["eps"])[0]))
            p_k3pc_tail = None
            if k3_pc_150 is not None:
                E_tail = np.exp(-t_tail[:, None] / np.array(k3_pc_150["tau"])[None, :])
                p_k3pc_tail = float(np.mean(k3_pc_150["Teq"] - E_tail @ np.array(k3_pc_150["a"])))
            results["oos_benchmark"][f"{model}_4x"] = {
                "n_years_full": n4,
                "truth_T_last50": truth_T_last50,
                "truth_N_last50": truth_N_last50,
                "truth_g_tail": truth_g_tail,
                "truth_Teq_tail_adj": truth_Teq_ext,
                "truth_ebm_ef_Teq_full": ebm4_ef["Teq"],
                "truth_k3_Teq_full": k4_3["Teq"],
                "train150_greg_1_150": g4_150["Teq"],
                "train150_greg_21_150": g4_21_150["Teq"],
                "train150_ebm_e1_Teq": ebm_e1_150["Teq"],
                "train150_ebm_e1_Ttail": p_e1_tail,
                "train150_ebm_ef_Teq": ebm_ef_150["Teq"],
                "train150_ebm_ef_Ttail": p_ef_tail,
                "train150_k2_Teq": k2_150["Teq"],
                "train150_k3_Teq": k3_150["Teq"],
                "train150_k3_pc_Teq": k3_pc_150["Teq"] if k3_pc_150 else None,
                "train150_k3_pc_Ttail": p_k3pc_tail,
                "train150_piclim_51_150": piclim["g4_pc_51_150"]["Teq"] if piclim else None,
                "train150_piclim_101_150": piclim["g4_pc_101_150"]["Teq"] if piclim else None,
                "train150_piclim_adj_51_150": piclim["g4_pca_51_150"]["Teq"] if piclim else None,
            }
            # Also check window convergence 1-100, 1-150, 1-250, 1-500, 1-end!
            wconv = {}
            for w in [100, 150, 200, 250, 400, 600, 999]:
                if w <= n4:
                    gw = fit_gregory(r4["tas"], r4["net_toa"], 1, w)
                    ew = fit_two_layer(t4[:w], r4["tas"][:w], r4["net_toa"][:w], fix_eps=False)
                    wconv[str(w)] = {"greg_Teq": gw["Teq"], "ebm_ef_Teq": ew["Teq"], "ebm_ef_eps": ew["eps"], "ebm_ef_tau_s": ew["tau_s"]}
            if n4 not in [100, 150, 200, 250, 400, 600, 999]:
                gw = fit_gregory(r4["tas"], r4["net_toa"], 1, n4)
                wconv[str(n4)] = {"greg_Teq": gw["Teq"], "ebm_ef_Teq": ebm4_ef["Teq"], "ebm_ef_eps": ebm4_ef["eps"], "ebm_ef_tau_s": ebm4_ef["tau_s"]}
            results["convergence"][f"{model}_4x_window"] = wconv

        print(f"[DONE] {model:16s} {mem:10s} n2={n2:3d} n4={n4:3d} | "
              f"Greg150: dT2={g2_150['Teq']:.2f}, dT4={g4_150['Teq']:.2f}, D={g4_150['Teq']-2*g2_150['Teq']:+.2f} | "
              f"2L-ef: dT2={ebm2_ef['Teq']:.2f}, dT4={ebm4_ef['Teq']:.2f}, D={ebm4_ef['Teq']-2*ebm2_ef['Teq']:+.2f}", flush=True)

    # Bootstrap convergence check on CESM2 and MRI-ESM2-0 (block len 5, 10, 20; N=500, 2000, 4000, 8000)
    bconv = {}
    for m in ["CESM2", "MRI-ESM2-0", "CanESM5"]:
        if m not in results["flagship"]:
            continue
        mem = dict(FLAGSHIP)[m]
        r2 = load_run_anomaly(m, "abrupt-2xCO2", mem, meta_map, "full_linear")
        r4 = load_run_anomaly(m, "abrupt-4xCO2", mem, meta_map, "full_linear")
        rows = []
        for bl in [5, 10, 20, 30]:
            for nb in [500, 2000, 4000, 8000]:
                _, _, T2b = block_bootstrap_gregory(r2["tas"], r2["net_toa"], bl, nb, 101, 1, 150)
                _, _, T4b = block_bootstrap_gregory(r4["tas"], r4["net_toa"], bl, nb, 202, 1, 150)
                Db = T4b - 2.0 * T2b
                rows.append({"block_len": bl, "n_boot": nb, "D_med": float(np.nanmedian(Db)),
                             "D_lo": float(np.nanpercentile(Db, 2.5)), "D_hi": float(np.nanpercentile(Db, 97.5))})
        bconv[m] = rows
    results["convergence"]["bootstrap"] = bconv

    # Ensemble summary statistics across the 10 flagship models
    fg = results["flagship"]
    summary = {}
    for key in ["greg_150", "greg_21_150", "greg_full", "ebm_e1", "ebm_ef", "greg150__meinshausen2020", "greg150__he2023_central", "ebm_e1__meinshausen2020", "ebm_e1__he2023_central", "ebm_ef__meinshausen2020", "ebm_ef__byrne_goldblatt2014", "ebm_ef__he2023_low", "ebm_ef__he2023_central", "ebm_ef__he2023_high"]:
        Ds = np.array([fg[m]["decomp"][key]["D"] for m in fg])
        Rs = np.array([fg[m]["decomp"][key]["R"] for m in fg])
        DFs = np.array([fg[m]["decomp"][key]["D_F"] for m in fg])
        DAs = np.array([fg[m]["decomp"][key]["D_alpha"] for m in fg])
        w_stat, w_p = stats.wilcoxon(Ds)
        n_pos = int(np.sum(Ds > 0))
        sign_p = float(stats.binomtest(n_pos, len(Ds), 0.5).pvalue)
        summary[key] = {
            "n_models": int(len(Ds)),
            "D_mean": float(np.mean(Ds)), "D_std": float(np.std(Ds, ddof=1)),
            "D_median": float(np.median(Ds)), "D_iqr": [float(np.percentile(Ds, 25)), float(np.percentile(Ds, 75))],
            "D_min": float(np.min(Ds)), "D_max": float(np.max(Ds)),
            "n_D_gt_0": n_pos, "wilcoxon_p": float(w_p), "sign_test_p": sign_p,
            "R_mean": float(np.mean(Rs)), "R_median": float(np.median(Rs)),
            "R_min": float(np.min(Rs)), "R_max": float(np.max(Rs)),
            "DF_mean": float(np.mean(DFs)), "DF_median": float(np.median(DFs)),
            "DA_mean": float(np.mean(DAs)), "DA_median": float(np.median(DAs)),
            "DF_share_of_mean_pct": float(100.0 * np.mean(DFs) / np.mean(Ds)) if abs(np.mean(Ds)) > 1e-9 else np.nan,
            "DA_share_of_mean_pct": float(100.0 * np.mean(DAs) / np.mean(Ds)) if abs(np.mean(Ds)) > 1e-9 else np.nan,
        }
    # Also compute 9-model subset excluding MRI-ESM2-0 (2L-ef eps=0.50 bound hit) and 8-model subset excl. CESM2 & MRI-ESM2-0
    for sname, excl in [("ebm_e1_excl_MRI", {"MRI-ESM2-0"}), ("ebm_ef_excl_MRI", {"MRI-ESM2-0"}), ("greg_150_excl_CESM2_MRI", {"CESM2", "MRI-ESM2-0"}), ("ebm_e1_excl_CESM2_MRI", {"CESM2", "MRI-ESM2-0"})]:
        base_k = "greg_150" if "greg_150" in sname else ("ebm_e1" if "ebm_e1" in sname else "ebm_ef")
        ms = [m for m in fg if m not in excl]
        Ds = np.array([fg[m]["decomp"][base_k]["D"] for m in ms])
        Rs = np.array([fg[m]["decomp"][base_k]["R"] for m in ms])
        w_stat, w_p = stats.wilcoxon(Ds)
        summary[sname] = {
            "n_models": int(len(Ds)),
            "D_mean": float(np.mean(Ds)), "D_std": float(np.std(Ds, ddof=1)),
            "D_median": float(np.median(Ds)), "D_min": float(np.min(Ds)), "D_max": float(np.max(Ds)),
            "n_D_gt_0": int(np.sum(Ds > 0)), "wilcoxon_p": float(w_p),
            "R_median": float(np.median(Rs)),
        }
    results["summary"] = summary

    # Save full JSON + concise summary CSV
    with open(os.path.join(OUT_DIR, "pc005124_results.json"), "w") as f:
        json.dump(results, f, indent=2)

    rows = []
    for m, e in fg.items():
        dg = e["decomp"]["greg_150"]
        de = e["decomp"]["ebm_ef"]
        d1 = e["decomp"]["ebm_e1"]
        dm = e["decomp"]["ebm_ef__meinshausen2020"]
        dh = e["decomp"]["ebm_ef__he2023_central"]
        rows.append({
            "model": m, "member": e["member"], "n2": e["n_years_2x"], "n4": e["n_years_4x"],
            "shortfall_last20_pct": e["shortfall_last20_pct"],
            "dT12_g150": dg["dT12"], "dT14_g150": dg["dT14"], "dT24_g150": dg["dT24"], "D_g150": dg["D"], "R_g150": dg["R"],
            "D_g150_lo95": e["boot"]["greg_150_B10_N4000"]["D_ci95"][0], "D_g150_hi95": e["boot"]["greg_150_B10_N4000"]["D_ci95"][1],
            "dT12_ebm_e1": d1["dT12"], "dT14_ebm_e1": d1["dT14"], "D_ebm_e1": d1["D"],
            "dT12_ebm_ef": de["dT12"], "dT14_ebm_ef": de["dT14"], "dT24_ebm_ef": de["dT24"], "D_ebm_ef": de["D"], "R_ebm_ef": de["R"],
            "D_ebm_ef_lo95": e["boot"]["ebm_ef_B10_N200"]["D_ci95"][0], "D_ebm_ef_hi95": e["boot"]["ebm_ef_B10_N200"]["D_ci95"][1],
            "rF_g150": dg["r_F"], "DF_g150": dg["D_F"], "DA_g150": dg["D_alpha"],
            "rF_ebm_ef": de["r_F"], "DF_ebm_ef": de["D_F"], "DA_ebm_ef": de["D_alpha"],
            "DF_ebm_M20": dm["D_F"], "DA_ebm_M20": dm["D_alpha"],
            "DF_ebm_He23": dh["D_F"], "DA_ebm_He23": dh["D_alpha"],
        })
    pd.DataFrame(rows).to_csv(os.path.join(OUT_DIR, "summary_10models.csv"), index=False, float_format="%.4f")
    print(f"Saved results to {OUT_DIR}")


if __name__ == "__main__":
    main()
