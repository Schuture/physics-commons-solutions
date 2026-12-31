#!/usr/bin/env python3
"""
PC-001184: Cross-sectional and longitudinal scaling of urban street-network length
in England and Wales (2005-2025).

Self-contained reproducible analysis script operating on compact official-source datasets
in data/:
  1. Official data validation (DfT RDL0202 vs OS Open Roads; 2006/2017/2022 revision audit)
  2. Synthetic analytical ground-truth verification (Bettencourt 2D, Molinero-Thurner 3D,
     homogeneous power-law limits + exact trend-adjusted Mundlak/Marquis-Barthelemy identity)
  3. Fixed-boundary Arcaute et al. (2015) density + commuting clustering across full
     (rho0, t0, N_min) grid, 2011 vs 2021 commuting baseline, strict vs 500m adjacency,
     total vs urban vs minor vs major roads, with/without London, 4 temporal windows,
     4 cross-sectional estimators (OLS/WLS/Theil-Sen/Leitao MLE) & 4 longitudinal estimators
     (TWFE, FD, Long-Diff, Empirical-Bayes vs raw Ribeiro 2020 ratios)
  4. MSOA (7,264 units) vs UTLA (170 units) spatial aggregation audit using OS Open Roads
  5. Out-of-sample predictive models & strict ablations separating:
       (a) baselines (M0 pop-only, Null_18_noise, M1 fixed boundary area + common theta_0)
       (b) road-free accessibility models (Census commuting + DfT JTS; zero road features, zero density)
       (c) non-D_infra graph topology + accessibility models (zero D_infra, zero link length, zero density)
       (d) target-geometry & density-proxy diagnostics (Area+D_infra, Area+MSOA density, +D_infra)
     plus formal within-city slope skill audit (vs common training-set slope theta_0 and 20 noise seeds)
     and D_infra ablation / London LRO extrapolation audit.
  6. Publication-quality diagnostic figures in figures/.

Reproduce:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 analyze_pc001184.py
"""
import os, json, warnings
from collections import deque
import numpy as np
import pandas as pd
from scipy import stats, optimize
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import KFold
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore", category=RuntimeWarning)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# 0. Core Statistical & Econometric Estimators
# ---------------------------------------------------------------------------
def ols_slope(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = np.sum((x - xm) ** 2)
    b = np.sum((x - xm) * (y - ym)) / sxx
    a = ym - b * xm
    resid = y - (a + b * x)
    s2 = np.sum(resid ** 2) / max(n - 2, 1)
    se = np.sqrt(s2 / sxx)
    # HC3 heteroskedasticity-robust SE
    h = 1.0 / n + (x - xm) ** 2 / sxx
    hc3 = np.sum(((x - xm) ** 2) * (resid ** 2) / np.maximum((1.0 - h) ** 2, 1e-6)) / (sxx ** 2)
    r2 = 1.0 - np.sum(resid ** 2) / np.sum((y - ym) ** 2)
    return {"beta": float(b), "alpha": float(a), "se": float(se), "se_hc3": float(np.sqrt(hc3)), "r2": float(r2), "n": int(n)}

def wls_slope(x, y, w):
    x, y, w = np.asarray(x, float), np.asarray(y, float), np.asarray(w, float)
    w = w / np.sum(w)
    xm = np.sum(w * x)
    ym = np.sum(w * y)
    b = np.sum(w * (x - xm) * (y - ym)) / np.sum(w * (x - xm) ** 2)
    a = ym - b * xm
    return float(b), float(a)

def theil_sen_slope(x, y):
    res = stats.theilslopes(y, x)
    return float(res.slope), float(res.intercept)

def leitao_heteroskedastic_mle(x, y):
    """
    Exact Leitao et al. (2016, R. Soc. Open Sci. 3:150649) heteroskedastic log-normal MLE:
      E[Y|N] = exp(a) * N^beta,  Var(Y|N) = gamma * N^delta
      => ln Y | N ~ Normal(a + beta * ln N - 0.5 * sigma_i^2, sigma_i^2),
      where sigma_i^2 = ln(1 + c0 * exp((delta - 2*beta) * (ln N - mean(ln N)))).
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    xc = x - x.mean()
    init = ols_slope(x, y)
    s2_init = max(float(np.var(y - (init["alpha"] + init["beta"] * x))), 1e-4)
    c0_init = max(np.exp(s2_init) - 1.0, 1e-4)

    def nll(p):
        a, b, log_c0, delta = p
        if abs(delta) > 4.0 or log_c0 < -12.0 or log_c0 > 6.0:
            return 1e12
        arg = log_c0 + (delta - 2.0 * b) * xc
        arg = np.clip(arg, -30.0, 30.0)
        sig2 = np.log1p(np.exp(arg))
        sig2 = np.maximum(sig2, 1e-10)
        mu = a + b * x - 0.5 * sig2
        resid = y - mu
        return 0.5 * float(np.sum(np.log(sig2) + (resid ** 2) / sig2))

    best_res = None
    for d0 in [2.0 * init["beta"], 1.5, 1.0]:
        res = optimize.minimize(
            nll,
            [init["alpha"] + 0.5 * s2_init, init["beta"], np.log(c0_init), d0],
            method="L-BFGS-B",
            bounds=[(None, None), (-2.0, 4.0), (-11.5, 5.5), (0.0, 4.0)],
        )
        if best_res is None or res.fun < best_res.fun:
            best_res = res
    a, b, log_c0, delta = best_res.x
    return {"beta": float(b), "alpha": float(a), "delta": float(delta), "log_c0": float(log_c0)}

def twfe_panel(df, y_col="y", x_col="x", id_col="metro", t_col="year"):
    """
    Two-way fixed effects: y_it = alpha_i + delta_t + beta_within * x_it + eps_it.
    Returns exact beta_within, metro-clustered SE, alpha_i, delta_t (normalized sum=0),
    and full city-specific detrended OLS + Empirical Bayes shrinkage slopes.
    """
    d = df[[id_col, t_col, x_col, y_col]].copy().reset_index(drop=True)
    # Iterative alternating projection (exact even for unbalanced panels; 1-step exact if balanced)
    ids = d[id_col].values
    ts = d[t_col].values
    uniq_i, inv_i = np.unique(ids, return_inverse=True)
    uniq_t, inv_t = np.unique(ts, return_inverse=True)
    M, T = len(uniq_i), len(uniq_t)
    x = d[x_col].values.astype(float)
    y = d[y_col].values.astype(float)

    def demean_2way(v):
        r = v.copy()
        for _ in range(15):
            mi = np.bincount(inv_i, weights=r, minlength=M) / np.maximum(np.bincount(inv_i, minlength=M), 1)
            r = r - mi[inv_i]
            mt = np.bincount(inv_t, weights=r, minlength=T) / np.maximum(np.bincount(inv_t, minlength=T), 1)
            r = r - mt[inv_t]
            if np.max(np.abs(mi)) < 1e-13 and np.max(np.abs(mt)) < 1e-13:
                break
        return r

    xd = demean_2way(x)
    yd = demean_2way(y)
    sxx = float(np.sum(xd ** 2))
    beta = float(np.sum(xd * yd) / sxx)
    resid = yd - beta * xd

    # Cluster-robust SE (Arellano / Liang-Zeger by metro i, small-sample CR1 correction)
    u_sum = np.bincount(inv_i, weights=xd * resid, minlength=M)
    N_obs = len(d)
    cr1 = (M / max(M - 1, 1)) * ((N_obs - 1) / max(N_obs - M - T, 1))
    se_cluster = float(np.sqrt(cr1 * np.sum(u_sum ** 2)) / sxx)
    r2_within = float(1.0 - np.sum(resid ** 2) / max(np.sum(yd ** 2), 1e-15))

    # Recover exact alpha_i and delta_t (with mean(delta_t) = 0)
    z = y - beta * x
    # Solve alpha_i + delta_t = z via alternating projection
    alpha_i = np.zeros(M)
    delta_t = np.zeros(T)
    cnt_i = np.maximum(np.bincount(inv_i, minlength=M), 1)
    cnt_t = np.maximum(np.bincount(inv_t, minlength=T), 1)
    for _ in range(30):
        alpha_i = np.bincount(inv_i, weights=z - delta_t[inv_t], minlength=M) / cnt_i
        delta_t = np.bincount(inv_t, weights=z - alpha_i[inv_i], minlength=T) / cnt_t
        mean_dt = delta_t.mean()
        delta_t -= mean_dt
        alpha_i += mean_dt

    # City-specific detrended OLS slopes & Empirical Bayes shrinkage
    y_detr = y - delta_t[inv_t]
    city_slopes = []
    for k in range(M):
        m = (inv_i == k)
        xk = x[m]
        yk = y_detr[m]
        yk_raw = y[m]
        tk = ts[m]
        ord_t = np.argsort(tk)
        dx_tot = float(xk[ord_t[-1]] - xk[ord_t[0]])
        dy_tot = float(yk_raw[ord_t[-1]] - yk_raw[ord_t[0]])
        dy_detr_tot = float(yk[ord_t[-1]] - yk[ord_t[0]])
        sxx_k = float(np.sum((xk - xk.mean()) ** 2))
        if sxx_k > 1e-10 and len(xk) >= 3:
            bk = float(np.sum((xk - xk.mean()) * (yk - yk.mean())) / sxx_k)
            ak = float(yk.mean() - bk * xk.mean())
            res_k = yk - (ak + bk * xk)
            s2_k = float(np.sum(res_k ** 2) / max(len(xk) - 2, 1))
            var_bk = s2_k / sxx_k
        else:
            bk, ak, var_bk = np.nan, np.nan, np.nan
        # Raw Ribeiro 2020 ratio (without detrending)
        b_rib_raw = dy_tot / dx_tot if abs(dx_tot) > 1e-6 else np.nan
        b_rib_detr = dy_detr_tot / dx_tot if abs(dx_tot) > 1e-6 else np.nan
        city_slopes.append({
            "metro": uniq_i[k], "alpha_twfe": float(alpha_i[k]),
            "x_mean": float(xk.mean()), "y_mean": float(yk_raw.mean()),
            "dx_tot": dx_tot, "dy_tot": dy_tot, "sxx_k": sxx_k,
            "beta_i_ols": bk, "alpha_i_het": ak, "var_beta_i": var_bk,
            "beta_ribeiro_raw": b_rib_raw, "beta_ribeiro_detr": b_rib_detr,
        })
    cs_df = pd.DataFrame(city_slopes)

    # Empirical Bayes (DerSimonian-Laird) shrinkage of city-specific slopes beta_i_ols
    valid_cs = cs_df["beta_i_ols"].notna() & cs_df["var_beta_i"].notna() & (cs_df["var_beta_i"] > 1e-10)
    if valid_cs.sum() >= 5:
        b_v = cs_df.loc[valid_cs, "beta_i_ols"].values
        v_v = cs_df.loc[valid_cs, "var_beta_i"].values
        w_fe = 1.0 / v_v
        mu_fe = np.sum(w_fe * b_v) / np.sum(w_fe)
        Q_stat = np.sum(w_fe * (b_v - mu_fe) ** 2)
        C_dl = np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe)
        tau2 = max((Q_stat - (len(b_v) - 1)) / max(C_dl, 1e-12), 0.0)
        w_re = 1.0 / (v_v + tau2)
        mu_re = float(np.sum(w_re * b_v) / np.sum(w_re))
        se_re = float(np.sqrt(1.0 / np.sum(w_re)))
        shrink = tau2 / (tau2 + v_v)
        b_eb = mu_re + shrink * (b_v - mu_re)
        cs_df.loc[valid_cs, "beta_i_eb"] = b_eb
    else:
        tau2, mu_re, se_re = np.nan, np.nan, np.nan
        cs_df["beta_i_eb"] = np.nan

    return {
        "beta_within": beta, "se_cluster": se_cluster, "r2_within": r2_within,
        "M": int(M), "T": int(T), "N_obs": int(N_obs),
        "alpha_map": dict(zip(uniq_i, alpha_i)),
        "delta_map": dict(zip(uniq_t, delta_t)),
        "city_df": cs_df,
        "eb_mean": mu_re, "eb_se": se_re, "eb_tau": float(np.sqrt(tau2)) if np.isfinite(tau2) else np.nan,
    }

def fd_and_ld_estimators(df, y_col="y", x_col="x", id_col="metro", t_col="year"):
    """First-Difference (with year FEs) and Long-Difference estimators."""
    d = df.sort_values([id_col, t_col]).copy()
    d["dx"] = d.groupby(id_col)[x_col].diff()
    d["dy"] = d.groupby(id_col)[y_col].diff()
    fd = d.dropna(subset=["dx", "dy"]).copy()
    # Demean by year to remove common trend Delta delta_t
    dxd = fd["dx"] - fd.groupby(t_col)["dx"].transform("mean")
    dyd = fd["dy"] - fd.groupby(t_col)["dy"].transform("mean")
    b_fd = float(np.sum(dxd * dyd) / np.sum(dxd ** 2))
    res_fd = dyd - b_fd * dxd
    fd["xe"] = dxd * res_fd
    M = fd[id_col].nunique()
    s_meat = float(np.sum(fd.groupby(id_col)["xe"].sum() ** 2))
    se_fd = float(np.sqrt((M / max(M - 1, 1)) * s_meat) / np.sum(dxd ** 2))

    # Long difference (first year -> last year)
    yr0, yr1 = int(d[t_col].min()), int(d[t_col].max())
    d0 = d[d[t_col] == yr0].set_index(id_col)
    d1 = d[d[t_col] == yr1].set_index(id_col)
    common = d0.index.intersection(d1.index)
    ld_x = (d1.loc[common, x_col] - d0.loc[common, x_col]).values
    ld_y = (d1.loc[common, y_col] - d0.loc[common, y_col]).values
    ld_res = ols_slope(ld_x, ld_y)
    return {
        "beta_fd": b_fd, "se_fd": se_fd,
        "beta_ld": ld_res["beta"], "se_ld": ld_res["se_hc3"], "ld_r2": ld_res["r2"],
        "ld_years": f"{yr0}-{yr1}",
    }

def exact_covariance_bridge(df, twfe_res, year_ref):
    """
    Verify exact trend-adjusted cross-vs-within bridge identity at year t = year_ref:
      (1) Homogeneous within slope: beta_cross(t) = beta_within + Cov(x, alpha_i)/Var(x) + Cov(x, eps_it)/Var(x)
      (2) Heterogeneous Marquis-Barthelemy (2026) with common trend delta_t:
          beta_cross(t) = <beta_i> + Cov(x, alpha_i_het)/Var(x) + Cov(x, (beta_i - <beta_i>)*x)/Var(x) + Cov(x, e_it)/Var(x)
    """
    sub = df[df["year"] == year_ref].copy()
    x = sub["x"].values
    y = sub["y"].values
    vx = float(np.var(x, ddof=1))
    b_cross = float(np.cov(x, y, ddof=1)[0, 1] / vx)

    # (1) Homogeneous TWFE bridge
    bw = twfe_res["beta_within"]
    alpha = sub["metro"].map(twfe_res["alpha_map"]).values
    dt = twfe_res["delta_map"][year_ref]
    eps = y - (alpha + dt + bw * x)
    cov_alpha = float(np.cov(x, alpha, ddof=1)[0, 1] / vx)
    cov_eps = float(np.cov(x, eps, ddof=1)[0, 1] / vx)
    err_hom = abs(b_cross - (bw + cov_alpha + cov_eps))

    # (2) Heterogeneous trend-adjusted Marquis-Barthelemy bridge
    cs = twfe_res["city_df"].set_index("metro")
    valid = sub["metro"].isin(cs[cs["beta_i_ols"].notna()].index)
    sub2 = sub[valid].copy()
    x2, y2 = sub2["x"].values, sub2["y"].values
    vx2 = float(np.var(x2, ddof=1))
    bc2 = float(np.cov(x2, y2, ddof=1)[0, 1] / vx2)
    bi = sub2["metro"].map(cs["beta_i_ols"]).values
    ai = sub2["metro"].map(cs["alpha_i_het"]).values
    e2 = y2 - (ai + dt + bi * x2)
    mean_bi = float(np.mean(bi))
    term_a = float(np.cov(x2, ai, ddof=1)[0, 1] / vx2)
    term_bx = float(np.cov(x2, (bi - mean_bi) * x2, ddof=1)[0, 1] / vx2)
    term_e = float(np.cov(x2, e2, ddof=1)[0, 1] / vx2)
    err_het = abs(bc2 - (mean_bi + term_a + term_bx + term_e))

    return {
        "year": int(year_ref),
        "beta_cross": b_cross, "beta_within": bw, "gap": b_cross - bw,
        "cov_alpha_over_varx": cov_alpha, "cov_eps_over_varx": cov_eps,
        "identity_err_hom": float(err_hom),
        "het_mean_bi": mean_bi, "het_term_alpha": term_a,
        "het_term_slope_x": term_bx, "het_term_eps": term_e,
        "identity_err_het": float(err_het),
    }

def bootstrap_gap_ci(df, year_ref, n_boot=1000, seed=42):
    """Fast vectorized city-cluster block bootstrap 95% CI for beta_cross, beta_within, and gap."""
    rng = np.random.default_rng(seed)
    piv_x = df.pivot(index="metro", columns="year", values="x")
    piv_y = df.pivot(index="metro", columns="year", values="y")
    X = piv_x.values  # (M, T)
    Y = piv_y.values  # (M, T)
    M, T = X.shape
    t_idx = list(piv_x.columns).index(year_ref)
    bc_b = np.empty(n_boot)
    bw_b = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, M, size=M)
        Xb = X[idx]
        Yb = Y[idx]
        xr, yr = Xb[:, t_idx], Yb[:, t_idx]
        xrc, yrc = xr - xr.mean(), yr - yr.mean()
        bc_b[b] = np.sum(xrc * yrc) / np.sum(xrc ** 2)
        Xd = Xb - Xb.mean(axis=1, keepdims=True) - Xb.mean(axis=0, keepdims=True) + Xb.mean()
        Yd = Yb - Yb.mean(axis=1, keepdims=True) - Yb.mean(axis=0, keepdims=True) + Yb.mean()
        bw_b[b] = np.sum(Xd * Yd) / np.sum(Xd ** 2)
    gap_b = bc_b - bw_b
    return {
        "bc_ci95": [float(np.percentile(bc_b, 2.5)), float(np.percentile(bc_b, 97.5))],
        "bw_ci95": [float(np.percentile(bw_b, 2.5)), float(np.percentile(bw_b, 97.5))],
        "gap_ci95": [float(np.percentile(gap_b, 2.5)), float(np.percentile(gap_b, 97.5))],
        "gap_se_boot": float(np.std(gap_b, ddof=1)),
    }

# ---------------------------------------------------------------------------
# 1. Synthetic Analytical Limiting-Case Verification (No Real Data Yet!)
# ---------------------------------------------------------------------------
def verify_synthetic_limits():
    """
    Verify estimator accuracy & exact covariance bridge on 3 theoretical ground-truth regimes
    with strong common time trend delta_t:
      A. Bettencourt (2013) 2D fixed-area densification: Y = c0(t) A^(1/2) N^(1/2), A ~ N^(2/3)
         => exact beta_cross = 5/6 (0.8333), beta_within = 1/2 (0.5000), Delta_beta = 1/3 (0.3333)
      B. Molinero-Thurner (2021) 3D infill saturation: Y = c0(t) A^(D_i/2) (fixed footprint), A ~ N^(2/D_p)
         => exact beta_cross = D_i/D_p (0.8600), beta_within = 0.0000, Delta_beta = 0.8600
      C. Homogeneous universal scaling + macro drift: Y = c0(t) N^0.85
         => exact beta_cross = 0.8500, beta_within = 0.8500, Delta_beta = 0.0000
    """
    rng = np.random.default_rng(12345)
    M, T = 80, 15
    yrs = np.arange(2005, 2005 + T)
    N0 = np.exp(rng.normal(12.0, 1.0, size=M))
    g_i = rng.normal(0.01, 0.005, size=M)
    delta_true = 0.015 * (yrs - 2005) + 0.03 * (yrs >= 2012)  # strong trend + step jump!
    out = {}
    for name, cfg in [
        ("Bettencourt_2D_fixed_area", {"phi_A": 0.5, "theta": 0.5, "alpha_A": 2.0/3.0, "exp_bc": 5.0/6.0, "exp_bw": 0.5}),
        ("Molinero_Thurner_3D_infill", {"phi_A": 0.86, "theta": 0.0, "alpha_A": 1.0, "exp_bc": 0.86, "exp_bw": 0.0}),
        ("Homogeneous_universal_drift", {"phi_A": 0.0, "theta": 0.85, "alpha_A": 2.0/3.0, "exp_bc": 0.85, "exp_bw": 0.85}),
    ]:
        A_i = np.power(N0, cfg["alpha_A"])
        recs = []
        for i in range(M):
            for ti, yr in enumerate(yrs):
                Nit = N0[i] * np.exp(g_i[i] * ti)
                yit = delta_true[ti] + cfg["phi_A"] * np.log(A_i[i]) + cfg["theta"] * np.log(Nit)
                recs.append({"metro": i, "year": int(yr), "x": np.log(Nit), "y": yit})
        sdf = pd.DataFrame(recs)
        tw = twfe_panel(sdf)
        br = exact_covariance_bridge(sdf, tw, 2011)
        out[name] = {
            "expected_bc": round(cfg["exp_bc"], 6), "measured_bc": round(br["beta_cross"], 6),
            "expected_bw": round(cfg["exp_bw"], 6), "measured_bw": round(tw["beta_within"], 6),
            "expected_gap": round(cfg["exp_bc"] - cfg["exp_bw"], 6), "measured_gap": round(br["gap"], 6),
            "identity_err_hom": br["identity_err_hom"],
            "identity_err_het": br["identity_err_het"],
        }
    return out

# ---------------------------------------------------------------------------
# 2. Load Official Harmonized England & Wales Datasets
# ---------------------------------------------------------------------------
print("Loading harmonized England & Wales datasets...")
panel = pd.read_csv(os.path.join(DATA_DIR, "ew_utla_panel_2005_2025.csv"))
od11 = pd.read_csv(os.path.join(DATA_DIR, "commuting_od_2011_utla.csv"))
od21 = pd.read_csv(os.path.join(DATA_DIR, "commuting_od_2021_utla.csv"))
comm_jts = pd.read_csv(os.path.join(DATA_DIR, "ew_utla_commuting_jts_features.csv"))
os_utla = pd.read_csv(os.path.join(DATA_DIR, "ew_utla_os_roads_features.csv"))
msoa_grid = pd.read_csv(os.path.join(DATA_DIR, "msoa2021_arcaute_grid.csv"))
with open(os.path.join(DATA_DIR, "ew_utla_adj.json")) as f:
    adj_all = json.load(f)

# Fill 2 disclosure-merged CMLAD self-shares (City of London & Isles of Scilly) from 2021 OD
comm_jts["comm_self_share_11"] = comm_jts["comm_self_share_11"].fillna(comm_jts["comm_self_share_21"])

# Merge static territory-level connectivity & accessibility table (170 territories)
base11 = panel[panel["year"] == 2011][["cid", "name", "region", "pop", "area_km2", "density_ha", "total_km", "urban_km"]].copy()
base11 = base11.rename(columns={"pop": "pop11", "density_ha": "density_ha_11", "total_km": "total_km_11", "urban_km": "urban_km_11"})
static_utla = base11.merge(comm_jts, on="cid", how="left").merge(os_utla, on="cid", how="left")

# ---------------------------------------------------------------------------
# 3. Official Data Validation: DfT RDL0202 vs Ordnance Survey Open Roads
# ---------------------------------------------------------------------------
p25 = panel[panel["year"] == 2025][["cid", "total_km", "major_km", "minor_km", "urban_km"]].merge(
    os_utla[["cid", "os_public_km", "os_total_km", "os_arterial_km"]], on="cid"
)
v_pub = ols_slope(np.log(p25["os_public_km"]), np.log(p25["total_km"]))
v_all = ols_slope(np.log(p25["os_total_km"]), np.log(p25["total_km"]))
v_art = ols_slope(np.log(np.maximum(p25["os_arterial_km"], 0.1)), np.log(np.maximum(p25["major_km"], 0.1)))
validation_summary = {
    "dft2025_vs_os_public_log_r2": v_pub["r2"],
    "dft2025_vs_os_public_slope": v_pub["beta"],
    "dft2025_vs_os_public_pearson_r": float(np.corrcoef(np.log(p25["os_public_km"]), np.log(p25["total_km"]))[0, 1]),
    "dft2025_vs_os_public_median_ratio": float(np.median(p25["total_km"] / p25["os_public_km"])),
    "dft2025_vs_os_total_log_r2": v_all["r2"],
    "dft2025_sum_total_km": float(p25["total_km"].sum()),
    "os_sum_public_km": float(p25["os_public_km"].sum()),
    "os_sum_total_km": float(p25["os_total_km"].sum()),
    "dft2025_major_vs_os_arterial_log_r2": v_art["r2"],
}
print("\n=== Official Data Cross-Validation: DfT RDL0202 (2025) vs OS Open Roads ===")
for k, v in validation_summary.items():
    print(f"  {k}: {v:.4f}" if isinstance(v, float) else f"  {k}: {v}")

# Verify synthetic limits
synth_res = verify_synthetic_limits()
print("\n=== Synthetic Limiting-Case & Exact Identity Verification ===")
for k, v in synth_res.items():
    print(f"  {k}: {v}")

# ---------------------------------------------------------------------------
# 4. Arcaute et al. (2015) Fixed-Boundary Metropolitan Clustering Helper
# ---------------------------------------------------------------------------
cids_all = sorted(base11["cid"].tolist())
dens11_map = base11.set_index("cid")["density_ha_11"].to_dict()
pop11_map = base11.set_index("cid")["pop11"].to_dict()
dens05_map = panel[panel["year"] == 2005].set_index("cid")["density_ha"].to_dict()
pop05_map = panel[panel["year"] == 2005].set_index("cid")["pop"].to_dict()

def build_arcaute_clusters(rho0, t0_pct, n_min=50000, od_df=od11, adj_key="buffer500m",
                           baseline_year=2011, merge_adjacent=True):
    """
    Construct fixed-boundary metropolitan clusters using Arcaute et al. (2015) algorithm:
      1. Select units with baseline density >= rho0.
      2. If merge_adjacent=True, take connected components (+ fill single-cluster holes).
         If merge_adjacent=False, each unit >= rho0 is its own fixed authority (unmerged benchmark).
      3. Keep hubs with baseline pop >= n_min; dissolve smaller cores.
      4. Assign unassigned units to hub receiving max commuting share if >= t0_pct/100.
    Returns dict {cid -> metro_id}.
    """
    dens = dens11_map if baseline_year == 2011 else dens05_map
    pops = pop11_map if baseline_year == 2011 else pop05_map
    adj = adj_all[adj_key]

    if not merge_adjacent:
        kept = [c for c in cids_all if dens[c] >= rho0 and pops[c] >= n_min]
        return {c: i for i, c in enumerate(kept)}

    above = {c for c in cids_all if dens[c] >= rho0}
    comp = {}
    cid_num = 0
    for c in cids_all:
        if c in above and c not in comp:
            q = deque([c])
            comp[c] = cid_num
            while q:
                u = q.popleft()
                for v in adj[u]:
                    if v in above and v not in comp:
                        comp[v] = cid_num
                        q.append(v)
            cid_num += 1
    # Fill single-cluster enclosed holes
    for c in cids_all:
        if c not in comp and adj[c]:
            nbrs = {comp.get(v, -1) for v in adj[c]}
            if len(nbrs) == 1:
                only = next(iter(nbrs))
                if only >= 0:
                    comp[c] = only
    # Core pop filter
    cp = {}
    for c, k in comp.items():
        cp[k] = cp.get(k, 0.0) + pops[c]
    valid = [k for k, p in cp.items() if p >= n_min]
    remap = {k: i for i, k in enumerate(sorted(valid))}
    core = {c: remap[k] for c, k in comp.items() if k in remap}
    final = dict(core)
    if t0_pct < 100.0 and len(valid) > 0:
        thresh = t0_pct / 100.0
        tot_out = od_df.groupby("orig_cid")["all_commuters"].sum().to_dict()
        # Pre-group OD for speed
        for c in cids_all:
            if c in final or tot_out.get(c, 0) <= 0:
                continue
            sub = od_df[od_df["orig_cid"] == c]
            hub_f = {}
            for dc, fl in zip(sub["dest_cid"].values, sub["all_commuters"].values):
                h = core.get(dc)
                if h is not None:
                    hub_f[h] = hub_f.get(h, 0.0) + fl
            if hub_f:
                best_h, best_f = max(hub_f.items(), key=lambda kv: kv[1])
                if best_f / tot_out[c] >= thresh:
                    final[c] = best_h
    return final

def aggregate_metro_panel_and_features(cluster_map, y_col="total_km", years=None, od_df=od11):
    """
    Aggregate panel (Y_i(t), N_i(t), A_i) AND all strictly non-leaky connectivity & accessibility
    features physically onto fixed metropolitan boundaries defined by cluster_map.
    """
    sub = panel[panel["cid"].isin(cluster_map.keys())].copy()
    if years is not None:
        sub = sub[sub["year"].isin(years)]
    sub["metro"] = sub["cid"].map(cluster_map)
    mp = sub.groupby(["year", "metro"], as_index=False).agg(
        Y=(y_col, "sum"), N=("pop", "sum"), A=("area_km2", "sum")
    )
    # Drop any metro that ever has Y <= 0 (e.g., Isles of Scilly for urban_km)
    bad_m = mp[mp["Y"] <= 0]["metro"].unique()
    mp = mp[~mp["metro"].isin(bad_m)].copy()
    mp["x"] = np.log(mp["N"])
    mp["y"] = np.log(mp["Y"])

    # Aggregate static features physically for each metro
    st = static_utla[static_utla["cid"].isin(cluster_map.keys())].copy()
    st["metro"] = st["cid"].map(cluster_map)
    st = st[~st["metro"].isin(bad_m)].copy()

    # Exact OD self-containment at metro level
    od_m = od_df.copy()
    od_m["om"] = od_m["orig_cid"].map(cluster_map)
    od_m["dm"] = od_m["dest_cid"].map(cluster_map)
    od_m_orig = od_m[od_m["om"].notna()]
    tot_comm_m = od_m_orig.groupby("om")["all_commuters"].sum().to_dict()
    self_comm_m = od_m_orig[od_m_orig["om"] == od_m_orig["dm"]].groupby("om")["all_commuters"].sum().to_dict()

    # Representative region (largest pop constituent) and metro label
    feat_rows = []
    for m, grp in st.groupby("metro"):
        w_pop = grp["pop11"].values
        w_pop_s = w_pop / w_pop.sum()
        w_node = np.maximum(grp["os_v_topo"].values.astype(float), 1.0)
        w_node_s = w_node / w_node.sum()
        # Exact summed topological graph counts (degree-2 contracted)
        v_topo = float(grp["os_v_topo"].sum())
        e_topo = float(grp["os_e_topo"].sum())
        v_k1 = float(grp["os_v_k1"].sum())
        v_k3 = float(grp["os_v_k3"].sum())
        v_k4p = float(grp["os_v_k4p"].sum())
        sum_deg = float(np.sum(grp["mean_k_topo"].values * grp["os_v_topo"].values))
        mean_k = sum_deg / max(v_topo, 1.0)
        f_k1 = v_k1 / max(v_topo, 1.0)
        f_k4p = v_k4p / max(v_topo, 1.0)
        meshedness = (e_topo - v_topo + 1.0) / max(2.0 * v_topo - 5.0, 1.0)
        # Strictly intensive mean topological link length (length / e_topo -> block grain in meters!)
        # Wait: note mean_link_len_topo_m = os_total_m / e_topo; to be 100% immune to any Y-scale concern,
        # we check both WITH and WITHOUT mean_link_len_topo_m!
        mean_link_len = float(np.sum(grp["mean_link_len_topo_m"].values * grp["os_e_topo"].values) / max(e_topo, 1.0))
        d_infra = float(np.sum(w_node_s * grp["d_infra_4"].values))
        circuity = float(np.sum(w_node_s * grp["circuity_med"].fillna(grp["circuity_med"].median()).values))
        art_link_share = float(np.sum(w_node_s * grp["arterial_link_share"].values))

        # Accessibility features (population-weighted across constituent units)
        pt_share = float(np.sum(w_pop_s * grp["pt_mode_share_11"].values))
        car_share = float(np.sum(w_pop_s * grp["car_mode_share_11"].values))
        act_share = float(np.sum(w_pop_s * grp["active_mode_share_11"].values))
        mean_comm_dist = float(np.sum(w_pop_s * grp["mean_comm_dist_km_11"].values))
        comm_decay = float(np.sum(w_pop_s * grp["comm_dist_decay_slope_11"].values))
        grav_pot = float(np.sum(w_pop_s * grp["regional_grav_potential"].values))
        self_share = self_comm_m.get(m, 0.0) / max(tot_comm_m.get(m, 1.0), 1.0)
        if tot_comm_m.get(m, 0.0) <= 0:
            self_share = float(np.sum(w_pop_s * grp["comm_self_share_11"].values))

        # Fine-scale MSOA lived density & urban concentration (strictly independent of Y and admin A!)
        pw_dens = float(np.sum(w_pop_s * grp["pw_density_ha_11"].values))
        urb14_sh = float(np.sum(w_pop_s * grp["urb14_pop_share_11"].values))
        msoa_gini = float(np.sum(w_pop_s * grp["msoa_spatial_gini_11"].values))

        # DfT JTS travel times (England; NaN if purely Welsh metro)
        eng_mask = grp["jts_car_min_14"].notna().values
        if np.any(eng_mask):
            we = w_pop[eng_mask] / w_pop[eng_mask].sum()
            jts_car14 = float(np.sum(we * grp["jts_car_min_14"].values[eng_mask]))
            jts_pt14 = float(np.sum(we * grp["jts_pt_min_14"].values[eng_mask]))
            jts_car19 = float(np.sum(we * grp["jts_car_min_19"].values[eng_mask]))
            emp_car14 = float(np.sum(we * grp["emp500_car_14"].values[eng_mask]))
            town_car14 = float(np.sum(we * grp["town_car_14"].values[eng_mask]))
            jts_pt_car_r = jts_pt14 / max(jts_car14, 0.1)
        else:
            jts_car14 = jts_pt14 = jts_car19 = emp_car14 = town_car14 = jts_pt_car_r = np.nan

        top_row = grp.loc[grp["pop11"].idxmax()]
        A_tot = float(grp["area_km2"].sum())
        N_11 = float(grp["pop11"].sum())
        feat_rows.append({
            "metro": int(m),
            "label": top_row["name"] + (f" (+{len(grp)-1})" if len(grp) > 1 else ""),
            "region": top_row["region"],
            "n_utlas": len(grp),
            "pop11": N_11,
            "area_km2": A_tot,
            "log_A": np.log(A_tot),
            "log_rho11": np.log(N_11 / (A_tot * 100.0)),
            # Group A: strictly scale-free OS topological connectivity
            "mean_k_topo": mean_k,
            "frac_deadend": f_k1,
            "frac_4way": f_k4p,
            "meshedness": meshedness,
            "log_link_len_m": np.log(max(mean_link_len, 1.0)),
            "d_infra": d_infra,
            "log_circuity": np.log(max(circuity, 1.0)),
            "arterial_link_share": art_link_share,
            # Group B: independently measured spatial accessibility (commuting + DfT JTS)
            "pt_mode_share": pt_share,
            "car_mode_share": car_share,
            "active_mode_share": act_share,
            "log_pt_share": np.log(max(pt_share, 1e-4)),
            "log_act_share": np.log(max(act_share, 1e-4)),
            "log_comm_dist": np.log(max(mean_comm_dist, 0.5)),
            "comm_decay": comm_decay,
            "comm_self_share": self_share,
            "log_grav_pot": np.log(max(grav_pot, 1.0)),
            "jts_log_car14": np.log(jts_car14) if np.isfinite(jts_car14) else np.nan,
            "jts_log_pt14": np.log(jts_pt14) if np.isfinite(jts_pt14) else np.nan,
            "jts_log_emp14": np.log(emp_car14) if np.isfinite(emp_car14) else np.nan,
            "jts_log_town14": np.log(town_car14) if np.isfinite(town_car14) else np.nan,
            "jts_pt_car_ratio": jts_pt_car_r,
            # Group C: fine-scale MSOA lived density (independent of admin A & road Y)
            "log_pw_dens": np.log(max(pw_dens, 0.1)),
            "urb14_pop_share": urb14_sh,
            "msoa_gini": msoa_gini,
        })
    mf = pd.DataFrame(feat_rows)
    return mp, mf

# ---------------------------------------------------------------------------
# 5. Full Sensitivity Grid over Boundary Thresholds, Road Types & Time Windows
# ---------------------------------------------------------------------------
WINDOWS = {
    "clean_06_16": list(range(2006, 2017)),       # 11 revision-free consecutive years
    "pre22_06_21": list(range(2006, 2022)),       # 16 consecutive years pre-R199b
    "post17_17_25": [2017, 2018, 2019, 2020, 2021, 2022, 2023, 2025],
    "post17_clean_17_21": [2017, 2018, 2019, 2020, 2021],
    "full_05_25": None,                           # all 20 waves (2005-2023, 2025)
}

print("\nRunning full boundary-threshold sensitivity grid...")
grid_rows = []
for y_col in ["urban_km", "total_km"]:
    for rho0 in [3.0, 5.0, 7.5, 10.0, 14.0, 20.0]:
        for t0_pct in [10.0, 15.0, 20.0, 30.0, 50.0, 100.0]:
            for n_min in [50000, 100000]:
                cmap = build_arcaute_clusters(rho0, t0_pct, n_min=n_min, od_df=od11, adj_key="buffer500m")
                mp_c, mf_c = aggregate_metro_panel_and_features(cmap, y_col=y_col, years=WINDOWS["clean_06_16"])
                M = mp_c["metro"].nunique()
                if M < 12:
                    continue
                sub11 = mp_c[mp_c["year"] == 2011]
                bc_ols = ols_slope(sub11["x"], sub11["y"])
                bc_ts, _ = theil_sen_slope(sub11["x"], sub11["y"])
                bc_mle = leitao_heteroskedastic_mle(sub11["x"], sub11["y"])
                a_area = ols_slope(sub11["x"], np.log(sub11["A"]))["beta"]
                tw_c = twfe_panel(mp_c)
                fd_c = fd_and_ld_estimators(mp_c)

                # Also full 2005-2025 and post-2017 (2017-2025)
                mp_f, _ = aggregate_metro_panel_and_features(cmap, y_col=y_col, years=WINDOWS["full_05_25"])
                tw_f = twfe_panel(mp_f)
                mp_p, _ = aggregate_metro_panel_and_features(cmap, y_col=y_col, years=WINDOWS["post17_17_25"])
                tw_p = twfe_panel(mp_p)
                mp_p5, _ = aggregate_metro_panel_and_features(cmap, y_col=y_col, years=WINDOWS["post17_clean_17_21"])
                tw_p5 = twfe_panel(mp_p5)

                # Dragon-king check: exclude London (largest pop metro)
                lon_id = int(sub11.loc[sub11["N"].idxmax(), "metro"])
                sub11_nl = sub11[sub11["metro"] != lon_id]
                bc_nl = ols_slope(sub11_nl["x"], sub11_nl["y"])["beta"]
                tw_nl = twfe_panel(mp_c[mp_c["metro"] != lon_id])

                grid_rows.append({
                    "y_col": y_col, "rho0": rho0, "t0_pct": t0_pct, "n_min": n_min, "M": M,
                    "pop_cov_pct": 100.0 * sub11["N"].sum() / base11["pop11"].sum(),
                    "alpha_area": a_area,
                    "beta_cross_11_ols": bc_ols["beta"], "se_cross_11": bc_ols["se_hc3"], "r2_cross_11": bc_ols["r2"],
                    "beta_cross_11_ts": bc_ts, "beta_cross_11_mle": bc_mle["beta"],
                    "beta_cross_11_nolon": bc_nl,
                    "beta_within_06_16": tw_c["beta_within"], "se_within_06_16": tw_c["se_cluster"],
                    "gap_06_16": bc_ols["beta"] - tw_c["beta_within"],
                    "beta_within_06_16_nolon": tw_nl["beta_within"], "se_within_06_16_nolon": tw_nl["se_cluster"],
                    "beta_fd_06_16": fd_c["beta_fd"], "beta_ld_06_16": fd_c["beta_ld"],
                    "beta_within_05_25": tw_f["beta_within"], "se_within_05_25": tw_f["se_cluster"],
                    "gap_05_25": bc_ols["beta"] - tw_f["beta_within"],
                    "beta_within_17_25": tw_p["beta_within"], "se_within_17_25": tw_p["se_cluster"],
                    "beta_within_17_21": tw_p5["beta_within"], "se_within_17_21": tw_p5["se_cluster"],
                    "eb_mean_06_16": tw_c["eb_mean"], "eb_tau_06_16": tw_c["eb_tau"],
                })

grid_df = pd.DataFrame(grid_rows)
grid_df.to_csv(os.path.join(RES_DIR, "boundary_sensitivity_grid.csv"), index=False)
print(f"Saved boundary_sensitivity_grid.csv ({len(grid_df)} realizations)")

# Also check additional robustness axes on canonical metro benchmark (rho0=5, t0=15% & rho0=14, t0=30%)
# + Urbanized unmerged authorities (rho0>=5, M=116) + All 170 fixed authorities + excl. micro-authorities + Minor/Major roads + 2021 commuting + strict adj
MICRO_EXCL = {"E06000053", "E09000001", "E06000017"}  # Isles of Scilly, City of London, Rutland
BENCHMARKS = {
    "Metros_rho5_t15": build_arcaute_clusters(5.0, 15.0, n_min=50000, od_df=od11, adj_key="buffer500m"),
    "Metros_rho14_t30": build_arcaute_clusters(14.0, 30.0, n_min=50000, od_df=od11, adj_key="buffer500m"),
    "Metros_rho5_t15_strict": build_arcaute_clusters(5.0, 15.0, n_min=50000, od_df=od11, adj_key="strict"),
    "Metros_rho5_t15_od21": build_arcaute_clusters(5.0, 15.0, n_min=50000, od_df=od21, adj_key="buffer500m"),
    "Metros_rho5_t15_base05": build_arcaute_clusters(5.0, 15.0, n_min=50000, od_df=od11, adj_key="buffer500m", baseline_year=2005),
    "UrbanAuth_rho5_unmerged": build_arcaute_clusters(5.0, 100.0, n_min=50000, merge_adjacent=False),
    "AllAuth_170_unmerged": {c: i for i, c in enumerate(cids_all)},
    "AllAuth_167_noMicro": {c: i for i, c in enumerate([c for c in cids_all if c not in MICRO_EXCL])},
}

bench_summary = []
for bname, cmap in BENCHMARKS.items():
    for y_col in ["urban_km", "total_km", "minor_km", "major_km"]:
        if bname.endswith(("strict", "od21", "base05")) and y_col in ("minor_km", "major_km"):
            continue
        for wname, yrs in [("clean_06_16", WINDOWS["clean_06_16"]), ("full_05_25", WINDOWS["full_05_25"]),
                           ("post17_clean_17_21", WINDOWS["post17_clean_17_21"]), ("post17_17_25", WINDOWS["post17_17_25"])]:
            if y_col in ("minor_km", "major_km") and wname not in ("clean_06_16", "full_05_25"):
                continue
            mp, mf = aggregate_metro_panel_and_features(cmap, y_col=y_col, years=yrs)
            yr_ref = 2011 if 2011 in mp["year"].values else int(mp["year"].median())
            sub_r = mp[mp["year"] == yr_ref]
            bc = ols_slope(sub_r["x"], sub_r["y"])
            bc_wls, _ = wls_slope(sub_r["x"], sub_r["y"], sub_r["N"])
            bc_ts, _ = theil_sen_slope(sub_r["x"], sub_r["y"])
            bc_mle = leitao_heteroskedastic_mle(sub_r["x"], sub_r["y"])
            tw = twfe_panel(mp)
            fd = fd_and_ld_estimators(mp)
            br = exact_covariance_bridge(mp, tw, yr_ref)
            # Bootstrap CI on primary benchmarks
            bci = bootstrap_gap_ci(mp, yr_ref, n_boot=5000, seed=42) if (wname in ("clean_06_16", "full_05_25") and y_col in ("urban_km", "total_km") and bname in ("Metros_rho5_t15", "Metros_rho14_t30", "UrbanAuth_rho5_unmerged", "AllAuth_170_unmerged", "AllAuth_167_noMicro")) else None
            # Raw Ribeiro (2020) unadjusted ratio median & IQR
            cs = tw["city_df"]
            rib_raw = cs["beta_ribeiro_raw"].dropna()
            rib_hi = cs[cs["dx_tot"] > cs["dx_tot"].quantile(0.75)]["beta_ribeiro_detr"].dropna()
            bench_summary.append({
                "benchmark": bname, "y_col": y_col, "window": wname, "M": tw["M"], "T": tw["T"],
                "beta_cross_ols": bc["beta"], "se_cross_ols": bc["se_hc3"], "r2_cross": bc["r2"],
                "beta_cross_wls": bc_wls, "beta_cross_ts": bc_ts, "beta_cross_mle": bc_mle["beta"],
                "beta_within_twfe": tw["beta_within"], "se_within_twfe": tw["se_cluster"],
                "beta_fd": fd["beta_fd"], "se_fd": fd["se_fd"],
                "beta_ld": fd["beta_ld"], "se_ld": fd["se_ld"],
                "gap": br["gap"],
                "gap_ci_lo": bci["gap_ci95"][0] if bci else np.nan,
                "gap_ci_hi": bci["gap_ci95"][1] if bci else np.nan,
                "cov_alpha_share": br["cov_alpha_over_varx"] / max(abs(br["gap"]), 1e-9),
                "identity_err_hom": br["identity_err_hom"],
                "identity_err_het": br["identity_err_het"],
                "ribeiro_raw_median": float(np.median(rib_raw)) if len(rib_raw) else np.nan,
                "ribeiro_hi_growth_detr_med": float(np.median(rib_hi)) if len(rib_hi) else np.nan,
                "eb_mean": tw["eb_mean"], "eb_tau": tw["eb_tau"],
            })

bench_df = pd.DataFrame(bench_summary)
bench_df.to_csv(os.path.join(RES_DIR, "benchmark_scaling_summary.csv"), index=False)

# Also compute year-by-year beta_cross(t) and common trend delta(t) for canonical benchmarks
yr_series_rows = []
for bname in ["Metros_rho5_t15", "Metros_rho14_t30", "UrbanAuth_rho5_unmerged", "AllAuth_170_unmerged"]:
    cmap = BENCHMARKS[bname]
    for y_col in ["urban_km", "total_km"]:
        mp, _ = aggregate_metro_panel_and_features(cmap, y_col=y_col, years=None)
        tw = twfe_panel(mp)
        for yr in sorted(mp["year"].unique()):
            s = mp[mp["year"] == yr]
            bc = ols_slope(s["x"], s["y"])
            yr_series_rows.append({
                "benchmark": bname, "y_col": y_col, "year": int(yr),
                "beta_cross": bc["beta"], "se_cross": bc["se_hc3"], "r2_cross": bc["r2"],
                "delta_t": tw["delta_map"][yr], "beta_within": tw["beta_within"],
                "gap_t": bc["beta"] - tw["beta_within"],
            })
yr_series_df = pd.DataFrame(yr_series_rows)
yr_series_df.to_csv(os.path.join(RES_DIR, "yearly_cross_and_trend.csv"), index=False)

# ---------------------------------------------------------------------------
# 6. TWO-STAGE STRUCTURAL PREDICTIVE MODELS & STRICT ABLATIONS (HELD-OUT CITIES & YEARS)
# ---------------------------------------------------------------------------
"""
Two-stage structural model fitted ONLY on training data in every fold:
  Stage 1 (Within-city slope from temporal changes ONLY):
    y_ddot_it = (theta_0 + w^T z_tilde_i) * x_ddot_it + eps_ddot_it  [or homogeneous theta_0 when slope_cols=[]]
    + common trend delta_t
  Stage 2 (Structural level residual at training mean log-pop x_center = mean(x_train),
           decoupling baseline alpha_i from slope heterogeneity theta_i):
    r_i = mean_t(y_it - delta_t - theta_i * (x_it - x_center))
    r_i = mu_0 + psi^T f_i
  Out-of-sample prediction on unseen test cities j (or unseen future years t):
    y_hat_jt = delta_hat_t + mu_hat_0 + psi_hat^T f_j + theta_hat_j * (x_jt - x_center)

Feature-independence tiers (enforced programmatically below):
  Tier 0 (Baselines / Negative Controls):
    M0_pop_only                    : Universal single-slope scaling (predicts Delta_beta ~ 0)
    Null_18_noise                  : 18 iid N(0,1) noise features (4 noise slope moderators)
    M1_area_only                   : Boundary area log_A ONLY + common training slope theta_0 (NO log_rho11!)
  Tier 1 (Strictly Road-Free & Density-Free Accessibility -- ZERO OS road features, ZERO density):
    M2_access_only                 : Census commuting accessibility only (no A, no roads, no density)
    M3_area_access_only            : log_A + Census commuting accessibility (no roads, no density)
    M3_area_access_homog           : log_A + Census commuting accessibility + common theta_0
    (+ DfT JTS travel times on England subsets: M2_jts_access_only, M3_area_jts_access_only)
  Tier 2 (Non-D_infra Graph Topology + Accessibility -- ZERO D_infra, ZERO link length, ZERO density):
    M2_topo_noD                    : Dimensionless OS graph topology w/o D_infra or link length (no A, no density)
    M2_zero_length_noA_noD         : Graph topology (no D_infra) + zero-length commuting (no A, no density)
    M2_conn_acc_noA_noD            : Graph topology (no D_infra) + full commuting (no A, no density)
    M3_area_topo_noD               : log_A + graph topology w/o D_infra (no density)
    M3_area_conn_acc_noDens_noD    : log_A + graph topology (no D_infra) + commuting (NO log_rho11, NO density!)
    M3_area_conn_acc_noDens_noD_hom: Same with common training-set slope theta_0 (slope_cols=[])
    (+ DfT JTS on England subsets: M2_conn_jts_noA_noD, M3_area_conn_jts_noDens_noD, M3_area_conn_jts_noDens_noD_hom)
  Tier 3 (Target-Geometry & Density-Proxy Diagnostics -- NOT claimed as target-independent or density-free!):
    Diag_area_plus_Dinfra          : log_A + D_infra ONLY (+ common theta_0) -- box-counting dimension of target road network
    Diag_area_pwDens               : log_A + MSOA lived density (+ common theta_0) -- density-based population proxy
    Diag_area_conn_acc_withD_noDens: log_A + topology WITH D_infra + commuting (strictly density-free: NO log_rho11!)
    Diag_full_withD_and_dens       : Upper-bound diagnostic including D_infra, mean link length, and density features
    (+ DfT JTS on England subsets: Diag_area_conn_jts_withD_noDens, Diag_full_jts_withD_and_dens)
"""

TOPO_NOD = ["mean_k_topo", "frac_deadend", "frac_4way", "meshedness", "log_circuity", "arterial_link_share"]
TOPO_WITHD = TOPO_NOD + ["d_infra"]
ACC_ZLEN = ["pt_mode_share", "active_mode_share", "comm_decay", "comm_self_share", "log_grav_pot"]
ACC_FULL = ["pt_mode_share", "active_mode_share", "log_comm_dist", "comm_decay", "comm_self_share", "log_grav_pot"]
ACC_LOG = ["log_pt_share", "log_act_share", "log_comm_dist", "comm_decay", "comm_self_share", "log_grav_pot"]
JTS_COLS = ["jts_log_car14", "jts_log_pt14", "jts_log_emp14", "jts_log_town14"]
DENS_COLS = ["log_pw_dens", "urb14_pop_share", "msoa_gini"]

SLOPE_ACC = ["pt_mode_share", "log_comm_dist", "comm_self_share"]
SLOPE_TOPO_NOD = ["meshedness", "frac_deadend", "log_circuity"]
SLOPE_NOD_NODENS = ["meshedness", "frac_deadend", "log_circuity", "pt_mode_share", "log_comm_dist"]
SLOPE_WITHD_NODENS = ["meshedness", "frac_deadend", "d_infra", "log_circuity", "pt_mode_share", "log_comm_dist"]

FEAT_SETS = {
    # Tier 0 baseline (fixed area + common training-set slope theta_0; zero density features)
    "M1_area_only":                    (["log_A"], []),
    # Tier 1: Strictly road-free & density-free accessibility
    "M2_access_only":                  (ACC_FULL, SLOPE_ACC),
    "M2_access_log":                   (ACC_LOG, []),
    "M3_area_access_only":             (["log_A"] + ACC_FULL, SLOPE_ACC),
    "M3_area_access_homog":            (["log_A"] + ACC_FULL, []),
    "M3_area_access_log":              (["log_A"] + ACC_LOG, []),
    # Tier 2: Non-D_infra graph topology + accessibility (strictly zero D_infra, zero link length, zero density)
    "M2_topo_noD":                     (TOPO_NOD, SLOPE_TOPO_NOD),
    "M2_zero_length_noA_noD":          (TOPO_NOD + ACC_ZLEN, SLOPE_TOPO_NOD + ["pt_mode_share", "comm_self_share"]),
    "M2_conn_acc_noA_noD":             (TOPO_NOD + ACC_FULL, SLOPE_NOD_NODENS),
    "M3_area_topo_noD":                (["log_A"] + TOPO_NOD, SLOPE_TOPO_NOD),
    "M3_area_conn_acc_noDens_noD":     (["log_A"] + TOPO_NOD + ACC_FULL, SLOPE_NOD_NODENS),
    "M3_area_conn_acc_noDens_noD_hom": (["log_A"] + TOPO_NOD + ACC_FULL, []),
    "M3_area_conn_acc_log_noDens_noD": (["log_A"] + TOPO_NOD + ACC_LOG, []),
    # Tier 3: Target-geometry & density-proxy diagnostics (NOT independent / zero-leakage)
    "Diag_area_plus_Dinfra":           (["log_A", "d_infra"], []),
    "Diag_area_pwDens":                (["log_A"] + DENS_COLS, []),
    "Diag_area_conn_acc_withD_noDens": (["log_A"] + TOPO_WITHD + ACC_FULL, SLOPE_WITHD_NODENS),
    "Diag_full_withD_and_dens":        (["log_A"] + TOPO_WITHD + ["log_link_len_m"] + ACC_FULL + DENS_COLS,
                                        ["log_rho11"] + SLOPE_WITHD_NODENS + ["log_pw_dens"]),
}

FEAT_SETS_ENG_JTS = {
    "M2_jts_access_only":              (ACC_FULL + JTS_COLS, SLOPE_ACC + ["jts_log_car14", "jts_log_pt14"]),
    "M3_area_jts_access_only":         (["log_A"] + ACC_FULL + JTS_COLS, SLOPE_ACC + ["jts_log_car14", "jts_log_pt14"]),
    "M3_area_jts_access_homog":        (["log_A"] + ACC_FULL + JTS_COLS, []),
    "M3_area_jts_access_log":          (["log_A"] + ACC_LOG + JTS_COLS, []),
    "M2_conn_jts_noA_noD":             (TOPO_NOD + ACC_FULL + JTS_COLS, SLOPE_NOD_NODENS + ["jts_log_car14", "jts_log_pt14"]),
    "M3_area_conn_jts_noDens_noD":     (["log_A"] + TOPO_NOD + ACC_FULL + JTS_COLS, SLOPE_NOD_NODENS + ["jts_log_car14", "jts_log_pt14"]),
    "M3_area_conn_jts_noDens_noD_hom": (["log_A"] + TOPO_NOD + ACC_FULL + JTS_COLS, []),
    "M3_area_conn_jts_log_noDens_noD": (["log_A"] + TOPO_NOD + ACC_LOG + JTS_COLS, []),
    "Diag_area_conn_jts_withD_noDens": (["log_A"] + TOPO_WITHD + ACC_FULL + JTS_COLS, SLOPE_WITHD_NODENS + ["jts_log_car14", "jts_log_pt14"]),
    "Diag_full_jts_withD_and_dens":    (FEAT_SETS["Diag_full_withD_and_dens"][0] + JTS_COLS,
                                        FEAT_SETS["Diag_full_withD_and_dens"][1] + ["jts_log_car14", "jts_log_pt14"]),
}

# Programmatic leakage-tier assertions (guaranteeing zero accidental density / D_infra / road-feature leaks!)
_DENS_FORBIDDEN = {"log_rho11", "log_pw_dens", "urb14_pop_share", "msoa_gini", "pop11"}
_ROAD_LEN_D_FORBIDDEN = {"d_infra", "log_link_len_m"}
_ALL_OS_ROADS = set(TOPO_WITHD + ["log_link_len_m"])
for _mname, (_lc, _sc) in {**FEAT_SETS, **FEAT_SETS_ENG_JTS}.items():
    _all_c = set(_lc) | set(_sc)
    if ("noDens" in _mname) or _mname.startswith(("M1_", "M2_", "M3_")) or _mname == "Diag_area_plus_Dinfra":
        assert _all_c.isdisjoint(_DENS_FORBIDDEN), f"Density feature leaked into {_mname}: {_all_c & _DENS_FORBIDDEN}"
    if _mname.endswith(("_noD", "_noD_hom")) or ("access" in _mname) or (_mname == "M1_area_only"):
        assert _all_c.isdisjoint(_ROAD_LEN_D_FORBIDDEN), f"D_infra/link_len leaked into {_mname}: {_all_c & _ROAD_LEN_D_FORBIDDEN}"
    if "access" in _mname:
        assert _all_c.isdisjoint(_ALL_OS_ROADS), f"OS road feature leaked into road-free {_mname}: {_all_c & _ALL_OS_ROADS}"

ALPHAS_RIDGE = np.logspace(-2, 3.5, 25)

def fit_predict_structural(train_panel, test_panel, mf_df, level_cols, slope_cols,
                           hetero_slope=True, center_x=True):
    """
    Fit two-stage structural model on train_panel, predict on test_panel.
    Zero access to test_panel y or test_panel x_bar during training.
    When center_x=True (default), Stage 2 predicts baseline r_i at the training mean
    x_center = mean(x_train), preventing Stage-1 slope heterogeneity theta_i from shifting
    Stage-2 intercepts by -theta_i * x_bar (~ -12.5 * theta_i). (For homogeneous slope_cols=[],
    center_x=True and center_x=False are mathematically identical.)
    """
    mf_idx = mf_df.set_index("metro")
    # --- Stage 1: Within-city slope + common time trend delta_t on TRAIN ONLY ---
    tw_tr = twfe_panel(train_panel)
    delta_tr = tw_tr["delta_map"]
    theta_0 = tw_tr["beta_within"]
    x_center = float(train_panel["x"].mean()) if center_x else 0.0

    # Build train demeaned panel for heterogeneous slope interaction fit
    tr = train_panel.copy()
    tr["xd"] = tr["x"] - tr.groupby("metro")["x"].transform("mean") - tr.groupby("year")["x"].transform("mean") + tr["x"].mean()
    tr["yd"] = tr["y"] - tr.groupby("metro")["y"].transform("mean") - tr.groupby("year")["y"].transform("mean") + tr["y"].mean()

    tr_metros = np.sort(train_panel["metro"].unique())
    te_metros = np.sort(test_panel["metro"].unique())

    if hetero_slope and len(slope_cols) > 0 and len(tr_metros) >= 15:
        sc_s = StandardScaler()
        Z_tr_m = sc_s.fit_transform(mf_idx.loc[tr_metros, slope_cols].values)
        Z_te_m = sc_s.transform(mf_idx.loc[te_metros, slope_cols].values)
        z_map_tr = {m: Z_tr_m[i] for i, m in enumerate(tr_metros)}
        z_map_te = {m: Z_te_m[i] for i, m in enumerate(te_metros)}
        Z_row = np.vstack([z_map_tr[m] for m in tr["metro"].values])
        # Penalize ONLY interaction weights w (keep theta_0 unpenalized by centering yd - theta_0 * xd)
        y_rem = tr["yd"].values - theta_0 * tr["xd"].values
        X_int = tr["xd"].values[:, None] * Z_row
        ridge_w = RidgeCV(alphas=np.logspace(0, 4.5, 20), fit_intercept=False)
        ridge_w.fit(X_int, y_rem)
        w_hat = ridge_w.coef_
        y_adj = tr["yd"].values - X_int @ w_hat
        theta_0 = float(np.sum(tr["xd"].values * y_adj) / np.sum(tr["xd"].values ** 2))
        theta_tr = {m: float(np.clip(theta_0 + z_map_tr[m] @ w_hat, 0.0, 1.0)) for m in tr_metros}
        theta_te = {m: float(np.clip(theta_0 + z_map_te[m] @ w_hat, 0.0, 1.0)) for m in te_metros}
    else:
        theta_tr = {m: float(np.clip(theta_0, 0.0, 1.0)) for m in tr_metros}
        theta_te = {m: float(np.clip(theta_0, 0.0, 1.0)) for m in te_metros}

    # Recompute exact train structural level residual r_i = mean_t(y_it - delta_t - theta_i * (x_it - x_center))
    tr_d = train_panel.copy()
    tr_d["dt"] = tr_d["year"].map(delta_tr)
    tr_d["th"] = tr_d["metro"].map(theta_tr)
    tr_d["r_it"] = tr_d["y"] - tr_d["dt"] - tr_d["th"] * (tr_d["x"] - x_center)
    r_tr = tr_d.groupby("metro")["r_it"].mean().loc[tr_metros].values

    # --- Stage 2: Predict structural level r_i from level_cols ONLY (ZERO x_bar, ZERO Y!) ---
    sc_l = StandardScaler()
    F_tr = sc_l.fit_transform(mf_idx.loc[tr_metros, level_cols].values)
    F_te = sc_l.transform(mf_idx.loc[te_metros, level_cols].values)
    if len(level_cols) == 1:
        ols_l = ols_slope(F_tr[:, 0], r_tr)
        alpha_hat_te = {m: float(ols_l["alpha"] + ols_l["beta"] * F_te[i, 0]) for i, m in enumerate(te_metros)}
    else:
        ridge_l = RidgeCV(alphas=ALPHAS_RIDGE, fit_intercept=True)
        ridge_l.fit(F_tr, r_tr)
        pred_te = ridge_l.predict(F_te)
        alpha_hat_te = {m: float(pred_te[i]) for i, m in enumerate(te_metros)}

    # Handle unseen years (temporal holdout): linear extrapolation of delta_t from train years
    tr_yrs = np.array(sorted(delta_tr.keys()), dtype=float)
    tr_dts = np.array([delta_tr[int(y)] for y in tr_yrs])
    dt_slope_obj = ols_slope(tr_yrs, tr_dts)
    def get_dt(yr):
        if yr in delta_tr:
            return delta_tr[yr]
        return dt_slope_obj["alpha"] + dt_slope_obj["beta"] * float(yr)

    # Predict on test_panel
    te = test_panel.copy()
    te["y_hat"] = [
        get_dt(int(yr)) + alpha_hat_te[int(m)] + theta_te[int(m)] * (float(xv) - x_center)
        for yr, m, xv in zip(te["year"].values, te["metro"].values, te["x"].values)
    ]
    te["theta_hat"] = te["metro"].map(theta_te)
    te["alpha_hat"] = te["metro"].map(alpha_hat_te)
    return te, {"theta_0": theta_0, "x_center": x_center}

def evaluate_spatial_cv(mp_df, mf_df, feat_dict, cv_mode="5fold", year_ref=2011,
                        include_noise=True, center_x=True):
    """
    Evaluate M0 (pop-only) + Null_18_noise + all structural models on HELD-OUT CITIES
    via either 5-fold stratified spatial CV or Leave-Region-Out CV.
    """
    metros = np.sort(mp_df["metro"].unique())
    mf_aug = mf_df[mf_df["metro"].isin(metros)].copy()
    noise_cols = [f"noise_{k}" for k in range(18)]
    if include_noise:
        rng_n = np.random.default_rng(2026)
        for nc in noise_cols:
            mf_aug[nc] = rng_n.normal(0.0, 1.0, size=len(mf_aug))
    mf_sub = mf_aug.set_index("metro")
    M = len(metros)

    if cv_mode == "leave_region_out":
        regions = mf_sub.loc[metros, "region"].values
        uniq_r = np.unique(regions)
        splits = [(metros[regions != r], metros[regions == r]) for r in uniq_r if np.sum(regions == r) >= 1]
    else:
        # Stratified by baseline population rank (every fold spans full city-size range!)
        order = np.argsort(mf_sub.loc[metros, "pop11"].values)
        sorted_m = metros[order]
        n_splits = min(5, M // 4)
        folds = [sorted_m[k::n_splits] for k in range(n_splits)]
        splits = [(np.setdiff1d(metros, f), f) for f in folds]

    # Observed truth on full set
    sub_obs = mp_df[mp_df["year"] == year_ref]
    bc_obs = ols_slope(sub_obs["x"], sub_obs["y"])["beta"]
    tw_obs = twfe_panel(mp_df)
    bw_obs = tw_obs["beta_within"]
    gap_obs = bc_obs - bw_obs
    mp_eval = mp_df.copy()
    mp_eval["yd_obs"] = mp_eval["y"] - mp_eval.groupby("metro")["y"].transform("mean") - mp_eval.groupby("year")["y"].transform("mean") + mp_eval["y"].mean()

    results = []

    # Model M0: Population-only universal scaling (fitted cross-sectionally on train cities)
    oof_m0 = []
    for tr_m, te_m in splits:
        tr_p = mp_df[mp_df["metro"].isin(tr_m)]
        te_p = mp_df[mp_df["metro"].isin(te_m)].copy()
        tx = tr_p["x"].values - tr_p.groupby("year")["x"].transform("mean").values
        ty = tr_p["y"].values - tr_p.groupby("year")["y"].transform("mean").values
        b_pool = float(np.sum(tx * ty) / np.sum(tx ** 2))
        dt_map = (tr_p["y"] - b_pool * tr_p["x"]).groupby(tr_p["year"]).mean().to_dict()
        te_p["y_hat"] = [dt_map[int(yr)] + b_pool * float(xv) for yr, xv in zip(te_p["year"], te_p["x"])]
        oof_m0.append(te_p)
    oof_m0 = pd.concat(oof_m0, ignore_index=True)
    results.append(summarize_oof("M0_pop_only", oof_m0, mp_eval, bc_obs, bw_obs, gap_obs, year_ref))

    run_dict = dict(feat_dict)
    if include_noise:
        run_dict["Null_18_noise"] = (noise_cols, noise_cols[:4])

    for mname, (lcols, scols) in run_dict.items():
        if mf_sub.loc[metros, lcols + scols].isna().any().any():
            continue
        oof_parts = []
        for tr_m, te_m in splits:
            tr_p = mp_df[mp_df["metro"].isin(tr_m)]
            te_p = mp_df[mp_df["metro"].isin(te_m)]
            pred_te, _ = fit_predict_structural(
                tr_p, te_p, mf_aug, lcols, scols,
                hetero_slope=(len(scols) > 0), center_x=center_x,
            )
            oof_parts.append(pred_te)
        oof_df = pd.concat(oof_parts, ignore_index=True)
        results.append(summarize_oof(mname, oof_df, mp_eval, bc_obs, bw_obs, gap_obs, year_ref))
    return pd.DataFrame(results)

def summarize_oof(mname, oof_df, mp_eval, bc_obs, bw_obs, gap_obs, year_ref):
    m = oof_df.merge(mp_eval[["metro", "year", "yd_obs"]], on=["metro", "year"], how="inner")
    # Level OOS metrics
    y, yh = m["y"].values, m["y_hat"].values
    rmse_y = float(np.sqrt(np.mean((y - yh) ** 2)))
    r2_y = float(1.0 - np.sum((y - yh) ** 2) / np.sum((y - y.mean()) ** 2))
    # Within-city demeaned OOS metrics
    yh_d = m["y_hat"] - m.groupby("metro")["y_hat"].transform("mean") - m.groupby("year")["y_hat"].transform("mean") + m["y_hat"].mean()
    yd_o = m["yd_obs"].values
    rmse_within = float(np.sqrt(np.mean((yd_o - yh_d.values) ** 2)))
    r2_within = float(1.0 - np.sum((yd_o - yh_d.values) ** 2) / max(np.sum(yd_o ** 2), 1e-12))
    # Predicted cross-sectional, within-city, and gap slopes on HELD-OUT predictions!
    s_ref = m[m["year"] == year_ref]
    bc_pred = float(ols_slope(s_ref["x"], s_ref["y_hat"])["beta"])
    tw_pred = twfe_panel(m.rename(columns={"y": "y_orig", "y_hat": "y"}))
    bw_pred = float(tw_pred["beta_within"])
    gap_pred = bc_pred - bw_pred
    # Cross-sectional residual correlation: how well does predicted alpha_i correlate with observed alpha_i?
    return {
        "model": mname,
        "oos_r2_logY": r2_y, "oos_rmse_logY": rmse_y,
        "oos_r2_within": r2_within, "oos_rmse_within": rmse_within,
        "bc_obs": bc_obs, "bc_pred": bc_pred, "bc_err": bc_pred - bc_obs,
        "bw_obs": bw_obs, "bw_pred": bw_pred, "bw_err": bw_pred - bw_obs,
        "gap_obs": gap_obs, "gap_pred": gap_pred, "gap_err": gap_pred - gap_obs,
        "gap_abs_err": abs(gap_pred - gap_obs),
    }

def evaluate_temporal_holdout(mp_df, mf_df, feat_dict, train_yrs, test_yrs):
    """
    Temporal forward-holdout validation:
    Fit strictly on train_yrs (ALL features measured at baseline <= 2011/2014!),
    predict on future test_yrs. Evaluate BOTH:
      (a) Level accuracy & future beta_cross(t) on held-out years
      (b) Future within-city slope beta_within & gap Delta_beta on held-out years
      (c) City-specific relative trajectory RMSE (demeaned by year to remove unforecastable macro/reporting shifts)
    """
    tr_p = mp_df[mp_df["year"].isin(train_yrs)].copy()
    te_p = mp_df[mp_df["year"].isin(test_yrs)].copy()
    last_yr = max(test_yrs)
    s_obs = te_p[te_p["year"] == last_yr]
    bc_obs = ols_slope(s_obs["x"], s_obs["y"])["beta"]
    tw_obs = twfe_panel(te_p)
    bw_obs = tw_obs["beta_within"]
    gap_obs = bc_obs - bw_obs
    te_eval = te_p.copy()
    te_eval["yd_obs"] = te_eval["y"] - te_eval.groupby("metro")["y"].transform("mean") - te_eval.groupby("year")["y"].transform("mean") + te_eval["y"].mean()

    rows = []
    # M0: population-only universal scaling trained on train_yrs
    tx = tr_p["x"].values - tr_p.groupby("year")["x"].transform("mean").values
    ty = tr_p["y"].values - tr_p.groupby("year")["y"].transform("mean").values
    b_pool = float(np.sum(tx * ty) / np.sum(tx ** 2))
    dt_tr = (tr_p["y"] - b_pool * tr_p["x"]).groupby(tr_p["year"]).mean()
    dt_line = ols_slope(dt_tr.index.values.astype(float), dt_tr.values)
    te_m0 = te_p.copy()
    te_m0["y_hat"] = [dt_line["alpha"] + dt_line["beta"] * float(yr) + b_pool * float(xv)
                      for yr, xv in zip(te_m0["year"], te_m0["x"])]
    rows.append(summarize_oof("M0_pop_only", te_m0, te_eval, bc_obs, bw_obs, gap_obs, last_yr))

    # Structural models across all feature-independence tiers
    for mname, (lcols, scols) in feat_dict.items():
        metros = np.sort(tr_p["metro"].unique())
        if mf_df[mf_df["metro"].isin(metros)][lcols + scols].isna().any().any():
            continue
        pred_te, _ = fit_predict_structural(
            tr_p, te_p, mf_df, lcols, scols,
            hetero_slope=(len(scols) > 0), center_x=True,
        )
        rows.append(summarize_oof(mname, pred_te, te_eval, bc_obs, bw_obs, gap_obs, last_yr))
    return pd.DataFrame(rows)

# Run spatial & temporal CV across key spatial systems
print("\nRunning spatial CV (held-out cities/regions) & temporal holdout (held-out years)...")
all_cv_tables = {}
for sys_name, y_col, win_key in [
    ("Metros_rho5_t15", "urban_km", "clean_06_16"),
    ("Metros_rho5_t15", "total_km", "clean_06_16"),
    ("Metros_rho14_t30", "urban_km", "clean_06_16"),
    ("UrbanAuth_rho5_unmerged", "urban_km", "clean_06_16"),
    ("UrbanAuth_rho5_unmerged", "total_km", "clean_06_16"),
    ("AllAuth_170_unmerged", "total_km", "clean_06_16"),
    ("AllAuth_170_unmerged", "total_km", "full_05_25"),
]:
    mp, mf = aggregate_metro_panel_and_features(BENCHMARKS[sys_name], y_col=y_col, years=WINDOWS[win_key])
    tag = f"{sys_name}__{y_col}__{win_key}"
    cv5 = evaluate_spatial_cv(mp, mf, FEAT_SETS, cv_mode="5fold", year_ref=2011)
    cv5["eval_type"] = "spatial_5fold"
    cv5["system"] = tag
    cv_lro = evaluate_spatial_cv(mp, mf, FEAT_SETS, cv_mode="leave_region_out", year_ref=2011)
    cv_lro["eval_type"] = "leave_region_out"
    cv_lro["system"] = tag
    all_cv_tables[tag + "__5fold"] = cv5
    all_cv_tables[tag + "__lro"] = cv_lro

# Non-London All-137 diagnostic (isolating London LRO extrapolation)
nonlon_cids = [c for c in cids_all if base11.set_index("cid").loc[c, "region"] != "London"]
mp_nl137, mf_nl137 = aggregate_metro_panel_and_features(
    {c: i for i, c in enumerate(nonlon_cids)}, y_col="total_km", years=WINDOWS["clean_06_16"]
)
for cvm, etype in [("5fold", "spatial_5fold"), ("leave_region_out", "leave_region_out")]:
    cv_nl = evaluate_spatial_cv(mp_nl137, mf_nl137, FEAT_SETS, cv_mode=cvm, year_ref=2011)
    cv_nl["eval_type"] = etype
    cv_nl["system"] = "AllAuth_137_noLondon__total_km__clean_06_16"
    all_cv_tables[f"AllAuth_137_noLondon__total_km__clean_06_16__{'5fold' if cvm=='5fold' else 'lro'}"] = cv_nl

# England-only with DfT Journey Time Statistics (M=148 all England, M=96 urban England, M=26 English Metros)
eng_cids = [c for c in cids_all if c.startswith("E") or c.startswith("COMP_")]
eng_urban_cids = [c for c in eng_cids if dens11_map[c] >= 5.0 and pop11_map[c] >= 50000]
fdict_e = {**FEAT_SETS, **FEAT_SETS_ENG_JTS}
for ename, ec_list, y_col in [
    ("England_All148_JTS", eng_cids, "total_km"),
    ("England_Urban_JTS", eng_urban_cids, "urban_km"),
]:
    cmap_e = {c: i for i, c in enumerate(ec_list)}
    mp_e, mf_e = aggregate_metro_panel_and_features(cmap_e, y_col=y_col, years=WINDOWS["clean_06_16"])
    for cvm, etype, suf in [("5fold", "spatial_5fold", "5fold"), ("leave_region_out", "leave_region_out", "lro")]:
        cv_e = evaluate_spatial_cv(mp_e, mf_e, fdict_e, cv_mode=cvm, year_ref=2011)
        cv_e["eval_type"] = etype
        cv_e["system"] = ename
        all_cv_tables[f"{ename}__{suf}"] = cv_e

# English Metros (M=26 with DfT JTS)
mp_m28, mf_m28 = aggregate_metro_panel_and_features(BENCHMARKS["Metros_rho5_t15"], y_col="urban_km", years=WINDOWS["clean_06_16"])
eng_m_ids = mf_m28[mf_m28["jts_log_car14"].notna()]["metro"].values
mp_m26e = mp_m28[mp_m28["metro"].isin(eng_m_ids)].copy()
mf_m26e = mf_m28[mf_m28["metro"].isin(eng_m_ids)].copy()
cv_m26e = evaluate_spatial_cv(mp_m26e, mf_m26e, fdict_e, cv_mode="5fold", year_ref=2011)
cv_m26e["eval_type"] = "spatial_5fold"
cv_m26e["system"] = "Metros_Eng26_JTS__urban_km__clean_06_16"
all_cv_tables["Metros_Eng26_JTS__urban_km__clean_06_16__5fold"] = cv_m26e

# Temporal forward holdouts!
temp_rows = []
for sys_name, y_col in [("Metros_rho5_t15", "urban_km"), ("Metros_rho5_t15", "total_km"),
                        ("UrbanAuth_rho5_unmerged", "urban_km"), ("AllAuth_170_unmerged", "total_km")]:
    mp_full, mf_full = aggregate_metro_panel_and_features(BENCHMARKS[sys_name], y_col=y_col, years=None)
    for split_lbl, tr_y, te_y in [
        ("clean_tr06_11_te12_16", list(range(2006, 2012)), list(range(2012, 2017))),
        ("cross17_tr06_16_te17_21", list(range(2006, 2017)), list(range(2017, 2022))),
        ("long_tr05_15_te16_25", list(range(2005, 2016)), [2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2025]),
    ]:
        tdf = evaluate_temporal_holdout(mp_full, mf_full, FEAT_SETS, tr_y, te_y)
        tdf["eval_type"] = split_lbl
        tdf["system"] = f"{sys_name}__{y_col}"
        temp_rows.append(tdf)

# Joint Spatio-Temporal Holdout (unseen cities/regions AND unseen future years 2006-2011 -> 2012-2016)
def evaluate_joint_spatiotemporal(mp_df, mf_df, feat_dict, train_yrs, test_yrs, cv_mode="5fold"):
    metros = np.sort(mp_df["metro"].unique())
    mf_aug = mf_df[mf_df["metro"].isin(metros)].copy()
    rng_n = np.random.default_rng(2026)
    noise_cols = [f"noise_{k}" for k in range(18)]
    for nc in noise_cols:
        mf_aug[nc] = rng_n.normal(0.0, 1.0, size=len(mf_aug))
    mf_sub = mf_aug.set_index("metro")
    M = len(metros)
    if cv_mode == "leave_region_out":
        regions = mf_sub.loc[metros, "region"].values
        splits = [(metros[regions != r], metros[regions == r]) for r in np.unique(regions)]
    else:
        order = np.argsort(mf_sub.loc[metros, "pop11"].values)
        sm = metros[order]
        n_splits = min(5, M // 4)
        folds = [sm[k::n_splits] for k in range(n_splits)]
        splits = [(np.setdiff1d(metros, f), f) for f in folds]
    te_all = mp_df[mp_df["year"].isin(test_yrs)].copy()
    last_yr = max(test_yrs)
    s_obs = te_all[te_all["year"] == last_yr]
    bc_obs = ols_slope(s_obs["x"], s_obs["y"])["beta"]
    bw_obs = twfe_panel(te_all)["beta_within"]
    gap_obs = bc_obs - bw_obs
    te_eval = te_all.copy()
    te_eval["yd_obs"] = te_eval["y"] - te_eval.groupby("metro")["y"].transform("mean") - te_eval.groupby("year")["y"].transform("mean") + te_eval["y"].mean()

    fdict_run = {**feat_dict, "Null_18_noise": (noise_cols, noise_cols[:4])}
    rows = []
    for mname, (lcols, scols) in fdict_run.items():
        if mf_sub.loc[metros, lcols + scols].isna().any().any():
            continue
        parts = []
        for tr_m, te_m in splits:
            tr_p = mp_df[mp_df["metro"].isin(tr_m) & mp_df["year"].isin(train_yrs)]
            te_p = mp_df[mp_df["metro"].isin(te_m) & mp_df["year"].isin(test_yrs)]
            p_te, _ = fit_predict_structural(
                tr_p, te_p, mf_aug, lcols, scols,
                hetero_slope=(len(scols) > 0), center_x=True,
            )
            parts.append(p_te)
        oof = pd.concat(parts, ignore_index=True)
        rows.append(summarize_oof(mname, oof, te_eval, bc_obs, bw_obs, gap_obs, last_yr))
    return pd.DataFrame(rows)

jst_rows = []
for sys_name, y_col, cvm in [
    ("Metros_rho5_t15", "urban_km", "5fold"),
    ("UrbanAuth_rho5_unmerged", "urban_km", "leave_region_out"),
    ("AllAuth_170_unmerged", "total_km", "leave_region_out"),
    ("AllAuth_170_unmerged", "total_km", "5fold"),
]:
    mp_c, mf_c = aggregate_metro_panel_and_features(BENCHMARKS[sys_name], y_col=y_col, years=WINDOWS["clean_06_16"])
    jdf = evaluate_joint_spatiotemporal(mp_c, mf_c, FEAT_SETS, list(range(2006, 2012)), list(range(2012, 2017)), cv_mode=cvm)
    jdf["system"] = f"{sys_name}__{y_col}"
    jdf["cv_mode"] = cvm
    jst_rows.append(jdf)
jst_df = pd.concat(jst_rows, ignore_index=True)
jst_df.to_csv(os.path.join(RES_DIR, "oos_joint_spatiotemporal_ablations.csv"), index=False)

# ---------------------------------------------------------------------------
# 6b. Dedicated Audits: Within-City Slope Skill (vs Homog_theta0 & 20 Noise Seeds)
#     and D_infra Target-Dependence / Centering / London LRO Extrapolation Audit
# ---------------------------------------------------------------------------
print("\nRunning dedicated within-city skill audit (20 noise seeds + cluster bootstrap) and D_infra audit...")

def run_within_skill_audit(mp_df, mf_df, cv_mode, sys_label, n_noise=20):
    metros = np.sort(mp_df["metro"].unique())
    mf_sub = mf_df[mf_df["metro"].isin(metros)].set_index("metro")
    M = len(metros)
    if cv_mode == "leave_region_out":
        regions = mf_sub.loc[metros, "region"].values
        splits = [(metros[regions != r], metros[regions == r]) for r in np.unique(regions)]
    else:
        order = np.argsort(mf_sub.loc[metros, "pop11"].values)
        sm = metros[order]
        n_splits = min(5, M // 4)
        folds = [sm[k::n_splits] for k in range(n_splits)]
        splits = [(np.setdiff1d(metros, f), f) for f in folds]

    mp_eval = mp_df.copy()
    mp_eval["yd_obs"] = mp_eval["y"] - mp_eval.groupby("metro")["y"].transform("mean") - mp_eval.groupby("year")["y"].transform("mean") + mp_eval["y"].mean()
    bw_obs = twfe_panel(mp_df)["beta_within"]

    def eval_s(scols, hetero, mf_use=mf_df):
        parts = []
        for tr_m, te_m in splits:
            p_te, _ = fit_predict_structural(
                mp_df[mp_df["metro"].isin(tr_m)], mp_df[mp_df["metro"].isin(te_m)],
                mf_use, ["log_A"], scols, hetero_slope=hetero, center_x=True,
            )
            parts.append(p_te)
        oof = pd.concat(parts, ignore_index=True).merge(mp_eval[["metro", "year", "yd_obs"]], on=["metro", "year"])
        yh_d = oof["y_hat"] - oof.groupby("metro")["y_hat"].transform("mean") - oof.groupby("year")["y_hat"].transform("mean") + oof["y_hat"].mean()
        oof["sq_err_w"] = (oof["yd_obs"] - yh_d) ** 2
        r2_w = float(1.0 - oof["sq_err_w"].sum() / np.sum(oof["yd_obs"] ** 2))
        rmse_w = float(np.sqrt(oof["sq_err_w"].mean()))
        bw_p = float(twfe_panel(oof.rename(columns={"y": "y_orig", "y_hat": "y"}))["beta_within"])
        return oof, r2_w, rmse_w, bw_p

    m_hom, r2_hom, rmse_hom, bw_hom = eval_s([], False)
    hom_by_m = m_hom.groupby("metro")["sq_err_w"].sum()

    # 20 random-noise sets (18 level noise features, 4 slope noise features -- matching Null_18_noise)
    noise_bw, noise_r2 = [], []
    for sd in range(n_noise):
        rng_s = np.random.default_rng(1000 + sd)
        mf_n = mf_df[mf_df["metro"].isin(metros)].copy()
        ncols = [f"n{k}" for k in range(18)]
        for nc in ncols:
            mf_n[nc] = rng_s.normal(size=len(mf_n))
        _, r2n, _, bwn = eval_s(ncols[:4], True, mf_use=mf_n)
        noise_bw.append(bwn)
        noise_r2.append(r2n)

    out_rows = [{
        "system": sys_label, "cv_mode": cv_mode, "M": int(M), "model": "Homog_theta0",
        "bw_obs": bw_obs, "bw_pred": bw_hom, "oos_r2_within": r2_hom, "oos_rmse_within": rmse_hom,
        "delta_r2_vs_homog": 0.0, "boot_p_vs_homog": np.nan,
        "noise_bw_min": float(min(noise_bw)), "noise_bw_max": float(max(noise_bw)),
        "noise_r2_med": float(np.median(noise_r2)), "noise_r2_p95": float(np.percentile(noise_r2, 95)),
        "noise_r2_max": float(max(noise_r2)),
    }]

    slope_tests = [
        ("Slope_access_only", SLOPE_ACC),
        ("Slope_topo_noD", SLOPE_TOPO_NOD),
        ("Slope_conn_acc_noD_noDens", SLOPE_NOD_NODENS),
    ]
    if not mf_sub.loc[metros, ["jts_log_car14", "jts_log_pt14"]].isna().any().any():
        slope_tests.append(("Slope_jts_only", ["jts_log_car14", "jts_log_pt14"]))
        slope_tests.append(("Slope_acc_jts", SLOPE_ACC + ["jts_log_car14", "jts_log_pt14"]))

    rng_b = np.random.default_rng(42)
    for sname, scols in slope_tests:
        m_mod, r2_mod, rmse_mod, bw_mod = eval_s(scols, True)
        diff_m = (hom_by_m - m_mod.groupby("metro")["sq_err_w"].sum()).values
        boots = [diff_m[rng_b.integers(0, M, size=M)].sum() for _ in range(2000)]
        p_boot = float(np.mean(np.array(boots) <= 0.0))
        out_rows.append({
            "system": sys_label, "cv_mode": cv_mode, "M": int(M), "model": sname,
            "bw_obs": bw_obs, "bw_pred": bw_mod, "oos_r2_within": r2_mod, "oos_rmse_within": rmse_mod,
            "delta_r2_vs_homog": r2_mod - r2_hom, "boot_p_vs_homog": p_boot,
            "noise_bw_min": float(min(noise_bw)), "noise_bw_max": float(max(noise_bw)),
            "noise_r2_med": float(np.median(noise_r2)), "noise_r2_p95": float(np.percentile(noise_r2, 95)),
            "noise_r2_max": float(max(noise_r2)),
        })
    return out_rows

within_audit_rows = []
mp_u116, mf_u116 = aggregate_metro_panel_and_features(BENCHMARKS["UrbanAuth_rho5_unmerged"], y_col="urban_km", years=WINDOWS["clean_06_16"])
mp_a170, mf_a170 = aggregate_metro_panel_and_features(BENCHMARKS["AllAuth_170_unmerged"], y_col="total_km", years=WINDOWS["clean_06_16"])
mp_a170_p17, mf_a170_p17 = aggregate_metro_panel_and_features(BENCHMARKS["AllAuth_170_unmerged"], y_col="total_km", years=WINDOWS["post17_clean_17_21"])
mp_e148, mf_e148 = aggregate_metro_panel_and_features({c: i for i, c in enumerate(eng_cids)}, y_col="total_km", years=WINDOWS["clean_06_16"])

for sys_lbl, mp_cur, mf_cur, cvm in [
    ("Metros_28_urban_06_16", mp_m28, mf_m28, "5fold"),
    ("Urban_116_urban_06_16", mp_u116, mf_u116, "5fold"),
    ("Urban_116_urban_06_16", mp_u116, mf_u116, "leave_region_out"),
    ("All_170_total_06_16", mp_a170, mf_a170, "5fold"),
    ("All_170_total_06_16", mp_a170, mf_a170, "leave_region_out"),
    ("All_137_noLondon_06_16", mp_nl137, mf_nl137, "5fold"),
    ("All_137_noLondon_06_16", mp_nl137, mf_nl137, "leave_region_out"),
    ("All_170_total_17_21", mp_a170_p17, mf_a170_p17, "5fold"),
    ("England_148_total_06_16", mp_e148, mf_e148, "5fold"),
    ("England_148_total_06_16", mp_e148, mf_e148, "leave_region_out"),
]:
    within_audit_rows.extend(run_within_skill_audit(mp_cur, mf_cur, cvm, sys_lbl, n_noise=20))
within_audit_df = pd.DataFrame(within_audit_rows)
within_audit_df.to_csv(os.path.join(RES_DIR, "oos_within_skill_audit.csv"), index=False)

# D_infra target-dependence & uncentered-vs-centered ablation audit (reproducing reviewer check verbatim)
s11_m28 = mp_m28[mp_m28["year"] == 2011].merge(mf_m28, on="metro")
s11_a170 = mp_a170[mp_a170["year"] == 2011].merge(mf_a170, on="metro")
d_infra_corr_metros_ya = float(np.corrcoef(s11_m28["d_infra"], np.log(s11_m28["Y"] / s11_m28["A"]))[0, 1])
d_infra_corr_all170_ya = float(np.corrcoef(s11_a170["d_infra"], np.log(s11_a170["Y"] / s11_a170["A"]))[0, 1])

_orig_l_withD = ["log_A"] + TOPO_WITHD + ACC_FULL
_orig_l_noD = ["log_A"] + TOPO_NOD + ACC_FULL
_orig_s_withD_rho = ["log_rho11"] + SLOPE_WITHD_NODENS
_orig_s_noD_rho = ["log_rho11"] + SLOPE_NOD_NODENS
d_audit_rows = []
for sys_lbl, mp_cur, mf_cur, cvm in [
    ("Metros_28_urban_5fold", mp_m28, mf_m28, "5fold"),
    ("All_170_total_LRO", mp_a170, mf_a170, "leave_region_out"),
    ("All_170_total_5fold", mp_a170, mf_a170, "5fold"),
    ("All_137_noLondon_LRO", mp_nl137, mf_nl137, "leave_region_out"),
    ("Urban_116_urban_LRO", mp_u116, mf_u116, "leave_region_out"),
]:
    for spec_name, lc, sc, cx in [
        ("M1_area_only", ["log_A"], [], True),
        ("Diag_area_plus_Dinfra", ["log_A", "d_infra"], [], True),
        ("Orig_uncent_withD_withRho", _orig_l_withD, _orig_s_withD_rho, False),
        ("Orig_uncent_dropD_withRho", _orig_l_noD, _orig_s_noD_rho, False),
        ("Uncent_dropD_noRho", _orig_l_noD, SLOPE_NOD_NODENS, False),
        ("Centered_noDens_noD_het", _orig_l_noD, SLOPE_NOD_NODENS, True),
        ("Centered_noDens_noD_homog", _orig_l_noD, [], True),
        ("Centered_noDens_withD_het", _orig_l_withD, SLOPE_WITHD_NODENS, True),
        ("RoadFree_area_access_only", ["log_A"] + ACC_FULL, SLOPE_ACC, True),
        ("LogSpace_roadFree_access", ["log_A"] + ACC_LOG, [], True),
        ("LogSpace_noDens_noD", ["log_A"] + TOPO_NOD + ACC_LOG, [], True),
    ]:
        r_tab = evaluate_spatial_cv(mp_cur, mf_cur, {spec_name: (lc, sc)}, cv_mode=cvm, year_ref=2011, include_noise=False, center_x=cx)
        row = r_tab[r_tab["model"] == spec_name].iloc[0].to_dict()
        row["system"] = sys_lbl
        row["center_x"] = cx
        d_audit_rows.append(row)
d_audit_df = pd.DataFrame(d_audit_rows)
d_audit_df.to_csv(os.path.join(RES_DIR, "d_infra_ablation_audit.csv"), index=False)

# Paired city-cluster bootstrap significance vs M1_area_only + fine-scale 115-MSOA OOS check
def run_cross_bootstrap_vs_m1(mp_df, mf_df, fsets, cv_mode, sys_label, n_boot=2000):
    metros = np.sort(mp_df["metro"].unique())
    mf_s = mf_df[mf_df["metro"].isin(metros)].set_index("metro")
    M = len(metros)
    if cv_mode == "leave_region_out":
        regs = mf_s.loc[metros, "region"].values
        splits = [(metros[regs != r], metros[regs == r]) for r in np.unique(regs)]
    else:
        order = np.argsort(mf_s.loc[metros, "pop11"].values)
        sm = metros[order]
        n_sp = min(5, M // 4)
        folds = [sm[k::n_sp] for k in range(n_sp)]
        splits = [(np.setdiff1d(metros, f), f) for f in folds]
    oofs = {}
    for mname, (lc, sc) in fsets.items():
        if mf_s.loc[metros, lc + sc].isna().any().any():
            continue
        parts = []
        for tr_m, te_m in splits:
            p_te, _ = fit_predict_structural(
                mp_df[mp_df["metro"].isin(tr_m)], mp_df[mp_df["metro"].isin(te_m)],
                mf_df, lc, sc, hetero_slope=(len(sc) > 0), center_x=True,
            )
            parts.append(p_te)
        oofs[mname] = pd.concat(parts, ignore_index=True)
    se_m1 = oofs["M1_area_only"].assign(se=(oofs["M1_area_only"]["y"] - oofs["M1_area_only"]["y_hat"]) ** 2).groupby("metro")["se"].sum()
    rng_cb = np.random.default_rng(42)
    out = []
    for mname, oof in oofs.items():
        r2 = float(1.0 - np.sum((oof["y"] - oof["y_hat"]) ** 2) / np.sum((oof["y"] - oof["y"].mean()) ** 2))
        rmse = float(np.sqrt(np.mean((oof["y"] - oof["y_hat"]) ** 2)))
        s11 = oof[oof["year"] == 2011]
        bco = ols_slope(s11["x"], s11["y"])["beta"]
        bcp = ols_slope(s11["x"], s11["y_hat"])["beta"]
        if mname == "M1_area_only":
            pval = np.nan
        else:
            se_m = oof.assign(se=(oof["y"] - oof["y_hat"]) ** 2).groupby("metro")["se"].sum()
            diff = (se_m1 - se_m).values
            boots = [diff[rng_cb.integers(0, M, size=M)].sum() for _ in range(n_boot)]
            pval = float(np.mean(np.array(boots) <= 0.0))
        out.append({"system": sys_label, "cv_mode": cv_mode, "M": int(M), "model": mname,
                    "oos_r2_logY": r2, "oos_rmse_logY": rmse, "bc_obs": bco, "bc_pred": bcp, "boot_p_vs_M1": pval})
    return out

mp_r14, mf_r14 = aggregate_metro_panel_and_features(BENCHMARKS["Metros_rho14_t30"], y_col="urban_km", years=WINDOWS["clean_06_16"])
mp_m26_jts, mf_m26_jts = aggregate_metro_panel_and_features(
    {c: m for c, m in BENCHMARKS["Metros_rho5_t15"].items() if c in set(eng_cids)},
    y_col="urban_km", years=WINDOWS["clean_06_16"],
)
_good_m26 = mf_m26_jts.dropna(subset=JTS_COLS)["metro"].unique()
mp_m26_jts, mf_m26_jts = mp_m26_jts[mp_m26_jts["metro"].isin(_good_m26)], mf_m26_jts[mf_m26_jts["metro"].isin(_good_m26)]

_cb_base = {
    "M1_area_only": (["log_A"], []),
    "M3_area_access_homog": (["log_A"] + ACC_FULL, []),
    "M3_area_access_log": (["log_A"] + ACC_LOG, []),
    "M3_area_conn_acc_noDens_noD_hom": (["log_A"] + TOPO_NOD + ACC_FULL, []),
    "M3_area_conn_acc_log_noDens_noD": (["log_A"] + TOPO_NOD + ACC_LOG, []),
    "Diag_area_plus_Dinfra": (["log_A", "d_infra"], []),
}
_cb_jts = {
    "M1_area_only": (["log_A"], []),
    "M3_area_jts_access_homog": (["log_A"] + ACC_FULL + JTS_COLS, []),
    "M3_area_jts_access_log": (["log_A"] + ACC_LOG + JTS_COLS, []),
    "M3_area_conn_jts_log_noDens_noD": (["log_A"] + TOPO_NOD + ACC_LOG + JTS_COLS, []),
    "Diag_area_plus_Dinfra": (["log_A", "d_infra"], []),
}
cb_rows = []
for sl, mpc, mfc, cvm, fs in [
    ("Metros_28_urban_06_16", mp_m28, mf_m28, "5fold", _cb_base),
    ("Metros_28_urban_06_16", mp_m28, mf_m28, "leave_region_out", _cb_base),
    ("Metros_Eng26_JTS_06_16", mp_m26_jts, mf_m26_jts, "5fold", _cb_jts),
    ("Metros_R14_urban_06_16", mp_r14, mf_r14, "5fold", _cb_base),
    ("Metros_R14_urban_06_16", mp_r14, mf_r14, "leave_region_out", _cb_base),
    ("All_170_total_06_16", mp_a170, mf_a170, "5fold", _cb_base),
    ("All_170_total_06_16", mp_a170, mf_a170, "leave_region_out", _cb_base),
    ("All_137_noLondon_06_16", mp_nl137, mf_nl137, "leave_region_out", _cb_base),
    ("Urban_116_urban_06_16", mp_u116, mf_u116, "5fold", _cb_base),
    ("England_148_JTS_06_16", mp_e148, mf_e148, "leave_region_out", _cb_jts),
]:
    cb_rows.extend(run_cross_bootstrap_vs_m1(mpc, mfc, fs, cvm, sl, n_boot=2000))

# Fine-scale 115-MSOA cross-sectional 5-fold OOS validation (msoa2021_canonical_rho14_t30.csv)
msoa_can_df = pd.read_csv(os.path.join(DATA_DIR, "msoa2021_canonical_rho14_t30.csv"))
msoa_can_df["log_N"] = np.log(msoa_can_df["pop"])
msoa_can_df["log_Y"] = np.log(msoa_can_df["os_public_km"])
msoa_can_df["log_A"] = np.log(msoa_can_df["area_km2"])
_ms_ord = np.argsort(msoa_can_df["pop"].values)
_ms_folds = [_ms_ord[k::5] for k in range(5)]
_bc_obs_ms = ols_slope(msoa_can_df["log_N"], msoa_can_df["log_Y"])["beta"]
_ms_se = {}
for _mlbl, _mcols in [("M1_area_only", ["log_A"]), ("M3_area_topo_noD", ["log_A", "mean_k", "f_deadend", "f_4way", "meshedness"])]:
    _yh = np.zeros(len(msoa_can_df))
    for _f in _ms_folds:
        _tr = np.setdiff1d(np.arange(len(msoa_can_df)), _f)
        _sc = StandardScaler()
        _Xtr = _sc.fit_transform(msoa_can_df.iloc[_tr][_mcols].values)
        _Xte = _sc.transform(msoa_can_df.iloc[_f][_mcols].values)
        _mod = RidgeCV(alphas=ALPHAS_RIDGE).fit(_Xtr, msoa_can_df.iloc[_tr]["log_Y"].values)
        _yh[_f] = _mod.predict(_Xte)
    _se_i = (msoa_can_df["log_Y"].values - _yh) ** 2
    _ms_se[_mlbl] = _se_i
    _r2 = float(1.0 - np.sum(_se_i) / np.sum((msoa_can_df["log_Y"].values - msoa_can_df["log_Y"].mean()) ** 2))
    _rmse = float(np.sqrt(np.mean(_se_i)))
    _bcp = ols_slope(msoa_can_df["log_N"].values, _yh)["beta"]
    if _mlbl == "M1_area_only":
        _pv = np.nan
    else:
        _rng_ms = np.random.default_rng(42)
        _d = _ms_se["M1_area_only"] - _se_i
        _pv = float(np.mean([_d[_rng_ms.integers(0, len(_d), size=len(_d))].sum() <= 0.0 for _ in range(2000)]))
    cb_rows.append({"system": "MSOA2021_canonical_rho14_t30", "cv_mode": "5fold", "M": int(len(msoa_can_df)),
                    "model": _mlbl, "oos_r2_logY": _r2, "oos_rmse_logY": _rmse,
                    "bc_obs": _bc_obs_ms, "bc_pred": _bcp, "boot_p_vs_M1": _pv})
pd.DataFrame(cb_rows).to_csv(os.path.join(RES_DIR, "oos_cross_bootstrap_and_msoa.csv"), index=False)

# Boundary-threshold grid OOS persistence (urban_km, M >= 20, 5-fold CV, zero D_infra & zero density)
grid_oos_rows = []
for _rho0 in [3.0, 5.0, 7.5, 10.0, 14.0]:
    for _t0 in [10.0, 15.0, 20.0, 30.0, 50.0, 100.0]:
        _cm = build_arcaute_clusters(_rho0, _t0, n_min=50000, adj_key="buffer500m")
        _mp_g, _mf_g = aggregate_metro_panel_and_features(_cm, y_col="urban_km", years=WINDOWS["clean_06_16"])
        if len(_mf_g) < 20:
            continue
        _rt = evaluate_spatial_cv(_mp_g, _mf_g, {
            "M1_area_only": (["log_A"], []),
            "M3_area_access_homog": (["log_A"] + ACC_FULL, []),
            "M3_area_access_log": (["log_A"] + ACC_LOG, []),
            "M3_area_conn_acc_log_noDens_noD": (["log_A"] + TOPO_NOD + ACC_LOG, []),
            "Diag_area_plus_Dinfra": (["log_A", "d_infra"], []),
        }, cv_mode="5fold", year_ref=2011, include_noise=False, center_x=True).set_index("model")
        grid_oos_rows.append({
            "rho0": _rho0, "t0_pct": _t0, "M": int(len(_mf_g)), "bc_obs": float(_rt.loc["M1_area_only", "bc_obs"]),
            "r2_m1": float(_rt.loc["M1_area_only", "oos_r2_logY"]), "bc_m1": float(_rt.loc["M1_area_only", "bc_pred"]),
            "r2_acc_lin": float(_rt.loc["M3_area_access_homog", "oos_r2_logY"]), "bc_acc_lin": float(_rt.loc["M3_area_access_homog", "bc_pred"]),
            "r2_acc_log": float(_rt.loc["M3_area_access_log", "oos_r2_logY"]), "bc_acc_log": float(_rt.loc["M3_area_access_log", "bc_pred"]),
            "r2_conn_log": float(_rt.loc["M3_area_conn_acc_log_noDens_noD", "oos_r2_logY"]), "bc_conn_log": float(_rt.loc["M3_area_conn_acc_log_noDens_noD", "bc_pred"]),
            "r2_D": float(_rt.loc["Diag_area_plus_Dinfra", "oos_r2_logY"]), "bc_D": float(_rt.loc["Diag_area_plus_Dinfra", "bc_pred"]),
        })
pd.DataFrame(grid_oos_rows).to_csv(os.path.join(RES_DIR, "oos_boundary_grid_persistence.csv"), index=False)

# Within-city split-half temporal reliability (2006-2011 vs 2012-2016) & own-city-slope benchmark
rel_rows = []
for _rlbl, _rmp in [
    ("Metros_28_urban_06_16", mp_m28),
    ("Metros_R14_urban_06_16", mp_r14),
    ("Urban_116_urban_06_16", mp_u116),
    ("All_170_total_06_16", mp_a170),
    ("All_137_noLondon_06_16", mp_nl137),
]:
    def _city_sl(sub_df):
        s = sub_df.copy()
        s["xd"] = s["x"] - s.groupby("metro")["x"].transform("mean") - s.groupby("year")["x"].transform("mean") + s["x"].mean()
        s["yd"] = s["y"] - s.groupby("metro")["y"].transform("mean") - s.groupby("year")["y"].transform("mean") + s["y"].mean()
        out = {}
        for mm, gg in s.groupby("metro"):
            sxx = float(np.sum(gg["xd"] ** 2))
            bb = float(np.sum(gg["xd"] * gg["yd"]) / max(sxx, 1e-12))
            res = gg["yd"].values - bb * gg["xd"].values
            ar1 = float(np.corrcoef(res[:-1], res[1:])[0, 1]) if len(res) >= 4 and np.std(res) > 1e-12 else np.nan
            out[int(mm)] = (bb, sxx, ar1)
        return out, s
    _sl_full, _sf = _city_sl(_rmp)
    _sl_h1, _ = _city_sl(_rmp[_rmp["year"] <= 2011])
    _sl_h2, _sh2 = _city_sl(_rmp[_rmp["year"] >= 2012])
    _ms_k = sorted(_sl_full.keys())
    _b1 = np.array([_sl_h1[m][0] for m in _ms_k])
    _b2 = np.array([_sl_h2[m][0] for m in _ms_k])
    _w12 = np.array([min(_sl_h1[m][1], _sl_h2[m][1]) for m in _ms_k])
    _w = _w12 / max(_w12.sum(), 1e-12)
    _m1, _m2 = float(np.sum(_w * _b1)), float(np.sum(_w * _b2))
    _rw = float(np.sum(_w * (_b1 - _m1) * (_b2 - _m2)) / max(np.sqrt(np.sum(_w * (_b1 - _m1) ** 2) * np.sum(_w * (_b2 - _m2) ** 2)), 1e-12))
    _rhos, _ps = stats.spearmanr(_b1, _b2)
    _th0_f = twfe_panel(_rmp)["beta_within"]
    _r2_hom_in = float(1.0 - np.sum((_sf["yd"] - _th0_f * _sf["xd"]) ** 2) / np.sum(_sf["yd"] ** 2))
    _y_orc = np.array([_sl_full[int(m)][0] * xv for m, xv in zip(_sf["metro"], _sf["xd"])])
    _r2_orc_in = float(1.0 - np.sum((_sf["yd"].values - _y_orc) ** 2) / np.sum(_sf["yd"].values ** 2))
    _th0_h1 = twfe_panel(_rmp[_rmp["year"] <= 2011])["beta_within"]
    _y_h2_hom = _th0_h1 * _sh2["xd"].values
    _y_h2_own = np.array([np.clip(_sl_h1[int(m)][0], 0.0, 1.0) * xv for m, xv in zip(_sh2["metro"], _sh2["xd"])])
    _r2_h2_hom = float(1.0 - np.sum((_sh2["yd"].values - _y_h2_hom) ** 2) / np.sum(_sh2["yd"].values ** 2))
    _r2_h2_own = float(1.0 - np.sum((_sh2["yd"].values - _y_h2_own) ** 2) / np.sum(_sh2["yd"].values ** 2))
    rel_rows.append({
        "system": _rlbl, "M": int(len(_ms_k)),
        "split_half_pearson_r": float(np.corrcoef(_b1, _b2)[0, 1]),
        "split_half_weighted_r": _rw, "split_half_spearman_rho": float(_rhos), "split_half_spearman_p": float(_ps),
        "median_resid_ar1": float(np.nanmedian([_sl_full[m][2] for m in _ms_k])),
        "insample_r2_within_homog": _r2_hom_in, "insample_r2_within_oracle": _r2_orc_in,
        "forward_0611_to_1216_r2w_common": _r2_h2_hom, "forward_0611_to_1216_r2w_own_slope": _r2_h2_own,
    })
pd.DataFrame(rel_rows).to_csv(os.path.join(RES_DIR, "within_split_half_reliability.csv"), index=False)

# 20-year (2005-2025 total_km) TWFE & 19-year Long-Difference (2006->2025) within-city OOS audit + 10-year split-half
_all_cids_sorted = sorted(panel["cid"].unique())
_base11_idx = base11.set_index("cid")
_nomicro_cids = [c for c in _all_cids_sorted if c not in MICRO_EXCL]
_nl_nomicro_cids = [c for c in _nomicro_cids if _base11_idx.loc[c, "region"] != "London"]
ld20_rows = []
for _lbl20, _cmap20 in [
    ("Metros_28_total_05_25", BENCHMARKS["Metros_rho5_t15"]),
    ("All_167_noMicro_total_05_25", {c: i for i, c in enumerate(_nomicro_cids)}),
    ("All_135_noLonNoMic_05_25", {c: i for i, c in enumerate(_nl_nomicro_cids)}),
]:
    _mp20, _mf20 = aggregate_metro_panel_and_features(_cmap20, y_col="total_km", years=WINDOWS["full_05_25"])
    _ms20 = np.sort(_mp20["metro"].unique())
    _mfs20 = _mf20.set_index("metro")
    _ord20 = np.argsort(_mfs20.loc[_ms20, "pop11"].values)
    _sm20 = _ms20[_ord20]
    _f20 = [_sm20[k::5] for k in range(5)]
    _sp20 = [(np.setdiff1d(_ms20, f), f) for f in _f20]

    def _tw_sl20(sub_df):
        s = sub_df.copy()
        s["xd"] = s["x"] - s.groupby("metro")["x"].transform("mean") - s.groupby("year")["x"].transform("mean") + s["x"].mean()
        s["yd"] = s["y"] - s.groupby("metro")["y"].transform("mean") - s.groupby("year")["y"].transform("mean") + s["y"].mean()
        return {int(mm): float(np.sum(gg["xd"] * gg["yd"]) / max(np.sum(gg["xd"] ** 2), 1e-12)) for mm, gg in s.groupby("metro")}, s

    _sl10a, _ = _tw_sl20(_mp20[_mp20["year"] <= 2015])
    _sl10b, _s10b = _tw_sl20(_mp20[_mp20["year"] >= 2016])
    _b10a = np.array([_sl10a[int(m)] for m in _ms20])
    _b10b = np.array([_sl10b[int(m)] for m in _ms20])
    _rho10, _p10 = stats.spearmanr(_b10a, _b10b)
    _th0_10a = twfe_panel(_mp20[_mp20["year"] <= 2015])["beta_within"]
    _r2_10b_hom = float(1.0 - np.sum((_s10b["yd"].values - _th0_10a * _s10b["xd"].values) ** 2) / np.sum(_s10b["yd"].values ** 2))
    _r2_10b_own = float(1.0 - np.sum((_s10b["yd"].values - np.array([np.clip(_sl10a[int(m)], 0.0, 1.0) * xv for m, xv in zip(_s10b["metro"], _s10b["xd"])])) ** 2) / np.sum(_s10b["yd"].values ** 2))

    _mpe20 = _mp20.copy()
    _mpe20["yd_obs"] = _mpe20["y"] - _mpe20.groupby("metro")["y"].transform("mean") - _mpe20.groupby("year")["y"].transform("mean") + _mpe20["y"].mean()
    _bw20_obs = twfe_panel(_mp20)["beta_within"]

    def _eval_tw20(scols):
        parts = []
        for tr_m, te_m in _sp20:
            p, _ = fit_predict_structural(
                _mp20[_mp20["metro"].isin(tr_m)], _mp20[_mp20["metro"].isin(te_m)],
                _mf20, ["log_A"], scols, hetero_slope=(len(scols) > 0), center_x=True,
            )
            parts.append(p)
        oof = pd.concat(parts, ignore_index=True).merge(_mpe20[["metro", "year", "yd_obs"]], on=["metro", "year"])
        yh_d = oof["y_hat"] - oof.groupby("metro")["y_hat"].transform("mean") - oof.groupby("year")["y_hat"].transform("mean") + oof["y_hat"].mean()
        r2w = float(1.0 - np.sum((oof["yd_obs"] - yh_d) ** 2) / np.sum(oof["yd_obs"] ** 2))
        bwp = twfe_panel(oof.rename(columns={"y": "yo", "y_hat": "y"}))["beta_within"]
        return r2w, bwp

    _p06 = _mp20[_mp20["year"] == 2006].set_index("metro")
    _p25 = _mp20[_mp20["year"] == 2025].set_index("metro")
    _ld_df = pd.DataFrame({"dx": _p25["x"] - _p06["x"], "dy": _p25["y"] - _p06["y"]})

    def _eval_ld19(scols):
        yh = {}
        for tr_m, te_m in _sp20:
            dx_tr = _ld_df.loc[tr_m, "dx"].values; dy_tr = _ld_df.loc[tr_m, "dy"].values
            dx_te = _ld_df.loc[te_m, "dx"].values
            dxt = dx_tr - dx_tr.mean(); dyt = dy_tr - dy_tr.mean()
            th0 = float(np.sum(dxt * dyt) / np.sum(dxt ** 2))
            dt0 = float(dy_tr.mean() - th0 * dx_tr.mean())
            if len(scols) == 0:
                for m, xv in zip(te_m, dx_te):
                    yh[int(m)] = dt0 + th0 * xv
            else:
                sc = StandardScaler()
                Ztr = sc.fit_transform(_mfs20.loc[tr_m, scols].values)
                Zte = sc.transform(_mfs20.loc[te_m, scols].values)
                mod = RidgeCV(alphas=np.logspace(-1, 4.5, 25), fit_intercept=False).fit(dxt[:, None] * Ztr, dyt - th0 * dxt)
                for ii, (m, xv) in enumerate(zip(te_m, dx_te)):
                    yh[int(m)] = dt0 + float(np.clip(th0 + Zte[ii] @ mod.coef_, 0.0, 1.0)) * xv
        yp = np.array([yh[int(m)] for m in _ms20])
        dy_a = _ld_df.loc[_ms20, "dy"].values
        return float(1.0 - np.sum((dy_a - yp) ** 2) / np.sum((dy_a - dy_a.mean()) ** 2))

    _tw_h, _bwh = _eval_tw20([])
    _tw_a, _bwa = _eval_tw20(SLOPE_ACC)
    _tw_c, _bwc = _eval_tw20(SLOPE_NOD_NODENS)
    ld20_rows.append({
        "system": _lbl20, "M": int(len(_ms20)), "bw_obs_05_25": float(_bw20_obs),
        "median_abs_dx_06_25": float(np.median(np.abs(_ld_df["dx"].values))),
        "split10y_pearson_r": float(np.corrcoef(_b10a, _b10b)[0, 1]),
        "split10y_spearman_rho": float(_rho10), "split10y_spearman_p": float(_p10),
        "fwd10y_r2w_common": _r2_10b_hom, "fwd10y_r2w_own_slope": _r2_10b_own,
        "twfe20y_r2w_homog": _tw_h, "twfe20y_bw_homog": float(_bwh),
        "twfe20y_r2w_access": _tw_a, "twfe20y_bw_access": float(_bwa),
        "twfe20y_r2w_conn_acc": _tw_c, "twfe20y_bw_conn_acc": float(_bwc),
        "ld19y_r2_homog": _eval_ld19([]), "ld19y_r2_access": _eval_ld19(SLOPE_ACC),
        "ld19y_r2_conn_acc": _eval_ld19(SLOPE_NOD_NODENS),
    })
pd.DataFrame(ld20_rows).to_csv(os.path.join(RES_DIR, "within_20yr_and_longdiff_audit.csv"), index=False)

# Exact algebraic cross-sectional slope decomposition: beta_cross_fit = theta_0 + sum_k psi_k * Cov(x, z_k)/Var(x)
decomp_rows = []
for _dlbl, _dmp, _dmf, _dlcols in [
    ("Metros_28__M3_area_access_log", mp_m28, mf_m28, ["log_A"] + ACC_LOG),
    ("Metros_Eng26__M3_area_jts_access_log", mp_m26_jts, mf_m26_jts, ["log_A"] + ACC_LOG + JTS_COLS),
    ("All_170__M3_area_access_log", mp_a170, mf_a170, ["log_A"] + ACC_LOG),
    ("All_170__M3_area_conn_acc_log_noDens_noD", mp_a170, mf_a170, ["log_A"] + TOPO_NOD + ACC_LOG),
]:
    _dmf_c = _dmf.dropna(subset=_dlcols)
    _dmp_c = _dmp[_dmp["metro"].isin(_dmf_c["metro"])]
    _th0 = twfe_panel(_dmp_c)["beta_within"]
    _xc = float(_dmp_c["x"].mean())
    _dt = (_dmp_c["y"] - _th0 * (_dmp_c["x"] - _xc)).groupby(_dmp_c["year"]).mean().to_dict()
    _rm = _dmp_c.assign(r=_dmp_c["y"] - _dmp_c["year"].map(_dt) - _th0 * (_dmp_c["x"] - _xc)).groupby("metro")["r"].mean()
    _mfs = _dmf_c.set_index("metro")
    _mso = sorted(_mfs.index)
    _sc = StandardScaler()
    _X = _sc.fit_transform(_mfs.loc[_mso, _dlcols].values)
    _mod = RidgeCV(alphas=ALPHAS_RIDGE).fit(_X, _rm.loc[_mso].values)
    _s11 = _dmp_c[_dmp_c["year"] == 2011].set_index("metro").loc[_mso]
    _x11, _y11 = _s11["x"].values, _s11["y"].values
    _bco = ols_slope(_x11, _y11)["beta"]
    _bcf = ols_slope(_x11, _dt[2011] + _mod.predict(_X) + _th0 * (_x11 - _xc))["beta"]
    _vx = float(np.var(_x11))
    decomp_rows.append({"model_spec": _dlbl, "component": "theta_0_within", "std_coef_psi": np.nan, "slope_z_on_x": np.nan, "slope_contrib": float(_th0), "bc_obs": float(_bco), "bc_fit": float(_bcf)})
    _alg_sum = float(_th0)
    for _kk, _fn in enumerate(_dlcols):
        _bfx = float(np.cov(_x11, _X[:, _kk], bias=True)[0, 1] / _vx)
        _con = float(_mod.coef_[_kk] * _bfx)
        _alg_sum += _con
        decomp_rows.append({"model_spec": _dlbl, "component": _fn, "std_coef_psi": float(_mod.coef_[_kk]), "slope_z_on_x": _bfx, "slope_contrib": _con, "bc_obs": float(_bco), "bc_fit": float(_bcf)})
    assert abs(_bcf - _alg_sum) < 1e-12, f"Slope decomposition mismatch: {_bcf} vs {_alg_sum}"
    decomp_rows.append({"model_spec": _dlbl, "component": "residual_obs_minus_fit", "std_coef_psi": np.nan, "slope_z_on_x": np.nan, "slope_contrib": float(_bco - _bcf), "bc_obs": float(_bco), "bc_fit": float(_bcf)})
pd.DataFrame(decomp_rows).to_csv(os.path.join(RES_DIR, "cross_slope_algebraic_decomp.csv"), index=False)

# Exact Leave-One-Metro-Out CV (LOOCV -- zero pop11 used even in fold splitting!)
def run_loocv_audit(mp_df, mf_df, fsets, sys_label):
    metros = np.sort(mp_df["metro"].unique())
    mf_aug = mf_df[mf_df["metro"].isin(metros)].copy()
    rng_n = np.random.default_rng(2026)
    ncols = [f"noise_{k}" for k in range(18)]
    for nc in ncols:
        mf_aug[nc] = rng_n.normal(size=len(mf_aug))
    run_f = {**fsets, "Null_18_noise": (ncols, ncols[:4])}
    mp_e = mp_df.copy()
    mp_e["yd_obs"] = mp_e["y"] - mp_e.groupby("metro")["y"].transform("mean") - mp_e.groupby("year")["y"].transform("mean") + mp_e["y"].mean()
    lon_m = int(mf_aug.loc[mf_aug["pop11"].idxmax(), "metro"])
    oofs = {}
    for mname, (lc, sc) in run_f.items():
        if mf_aug.set_index("metro").loc[metros, lc + sc].isna().any().any():
            continue
        parts = []
        for m_te in metros:
            tr_m = metros[metros != m_te]
            p, _ = fit_predict_structural(
                mp_df[mp_df["metro"].isin(tr_m)], mp_df[mp_df["metro"] == m_te],
                mf_aug, lc, sc, hetero_slope=(len(sc) > 0), center_x=True,
            )
            parts.append(p)
        oofs[mname] = pd.concat(parts, ignore_index=True)
    se_m1 = oofs["M1_area_only"].assign(se=(oofs["M1_area_only"]["y"] - oofs["M1_area_only"]["y_hat"]) ** 2).groupby("metro")["se"].sum()
    rng_b = np.random.default_rng(42)
    M = len(metros)
    rows = []
    for mname, oof in oofs.items():
        m = oof.merge(mp_e[["metro", "year", "yd_obs"]], on=["metro", "year"])
        r2 = float(1.0 - np.sum((m["y"] - m["y_hat"]) ** 2) / np.sum((m["y"] - m["y"].mean()) ** 2))
        rmse = float(np.sqrt(np.mean((m["y"] - m["y_hat"]) ** 2)))
        yh_d = m["y_hat"] - m.groupby("metro")["y_hat"].transform("mean") - m.groupby("year")["y_hat"].transform("mean") + m["y_hat"].mean()
        r2w = float(1.0 - np.sum((m["yd_obs"] - yh_d) ** 2) / np.sum(m["yd_obs"] ** 2))
        s11 = m[m["year"] == 2011]
        bco = ols_slope(s11["x"], s11["y"])["beta"]
        bcp = ols_slope(s11["x"], s11["y_hat"])["beta"]
        bwp = twfe_panel(m.rename(columns={"y": "yo", "y_hat": "y"}))["beta_within"]
        lrow = s11[s11["metro"] == lon_m].iloc[0]
        lon_err = float(lrow["y_hat"] - lrow["y"])
        m_nl = m[m["metro"] != lon_m]
        r2_nl = float(1.0 - np.sum((m_nl["y"] - m_nl["y_hat"]) ** 2) / np.sum((m_nl["y"] - m_nl["y"].mean()) ** 2))
        if mname == "M1_area_only":
            pv = np.nan
        else:
            se_m = m.assign(se=(m["y"] - m["y_hat"]) ** 2).groupby("metro")["se"].sum()
            diff = (se_m1 - se_m).values
            pv = float(np.mean([diff[rng_b.integers(0, M, size=M)].sum() <= 0.0 for _ in range(2000)]))
        rows.append({
            "system": sys_label, "M": int(M), "model": mname,
            "oos_r2_logY": r2, "oos_r2_noLondon": r2_nl, "oos_rmse_logY": rmse,
            "bc_obs": float(bco), "bc_pred": float(bcp), "bw_pred": float(bwp),
            "oos_r2_within": r2w, "heldout_london_err": lon_err, "boot_p_vs_M1": pv,
        })
    return rows

_loocv_fs = {
    "M1_area_only": (["log_A"], []),
    "M2_access_log": (ACC_LOG, []),
    "M3_area_access_only": (["log_A"] + ACC_FULL, SLOPE_ACC),
    "M3_area_access_log": (["log_A"] + ACC_LOG, []),
    "M3_area_conn_acc_noDens_noD": (["log_A"] + TOPO_NOD + ACC_FULL, SLOPE_NOD_NODENS),
    "M3_area_conn_acc_log_noDens_noD": (["log_A"] + TOPO_NOD + ACC_LOG, []),
    "Diag_area_plus_Dinfra": (["log_A", "d_infra"], []),
}
_loocv_jts = {
    "M1_area_only": (["log_A"], []),
    "M3_area_jts_access_homog": (["log_A"] + ACC_FULL + JTS_COLS, []),
    "M3_area_jts_access_log": (["log_A"] + ACC_LOG + JTS_COLS, []),
    "M3_area_conn_jts_log_noDens_noD": (["log_A"] + TOPO_NOD + ACC_LOG + JTS_COLS, []),
    "Diag_area_plus_Dinfra": (["log_A", "d_infra"], []),
}
loocv_rows = []
loocv_rows.extend(run_loocv_audit(mp_m28, mf_m28, _loocv_fs, "Metros_28_urban_06_16"))
loocv_rows.extend(run_loocv_audit(mp_r14, mf_r14, _loocv_fs, "Metros_R14_urban_06_16"))
loocv_rows.extend(run_loocv_audit(mp_m26_jts, mf_m26_jts, _loocv_jts, "Metros_Eng26_JTS_06_16"))
pd.DataFrame(loocv_rows).to_csv(os.path.join(RES_DIR, "oos_loocv_metros_audit.csv"), index=False)

# AR(1) Monte Carlo statistical power & minimum-detectable-signal analysis for within-city slopes
pwr_rows = []
for _plbl, _pmp, _pmf, _ntrials in [
    ("Metros_28_urban_06_16", mp_m28, mf_m28, 120),
    ("All_137_noLondon_06_16", mp_nl137, mf_nl137, 80),
]:
    _pms = np.sort(_pmp["metro"].unique())
    _pyrs = np.sort(_pmp["year"].unique())
    _M, _T = len(_pms), len(_pyrs)
    _th0 = twfe_panel(_pmp)["beta_within"]
    _dfp = _pmp.sort_values(["metro", "year"]).copy()
    _dfp["xd"] = _dfp["x"] - _dfp.groupby("metro")["x"].transform("mean") - _dfp.groupby("year")["x"].transform("mean") + _dfp["x"].mean()
    _dfp["yd"] = _dfp["y"] - _dfp.groupby("metro")["y"].transform("mean") - _dfp.groupby("year")["y"].transform("mean") + _dfp["y"].mean()
    _dfp["res"] = _dfp["yd"] - _th0 * _dfp["xd"]
    _rp, _rc = [], []
    for _, _gg in _dfp.groupby("metro"):
        _rv = _gg["res"].values
        _rp.append(_rv[:-1]); _rc.append(_rv[1:])
    _rho1 = float(np.clip(np.corrcoef(np.concatenate(_rp), np.concatenate(_rc))[0, 1], 0.0, 0.9))
    _sigr = float(np.std(_dfp["res"].values, ddof=1))
    _sigi = _sigr * np.sqrt(max(1.0 - _rho1 ** 2, 0.05))
    _Xmat = _dfp.pivot(index="metro", columns="year", values="x").loc[_pms, _pyrs].values
    _ordp = np.argsort(_pmf.set_index("metro").loc[_pms, "pop11"].values)
    _foldsp = [_ordp[k::5] for k in range(5)]
    _splitsp = [(np.setdiff1d(np.arange(_M), f), f) for f in _foldsp]
    _rngp = np.random.default_rng(123)
    for _kap in [1.0, 2.0]:
        _Xk = _Xmat[:, 0:1] + _kap * (_Xmat - _Xmat[:, 0:1])
        _null_p95 = 0.0
        for _sigth in [0.0, 0.05, 0.10, 0.15, 0.20, 0.30]:
            _dr2s = []
            for _ in range(_ntrials):
                _Z = _rngp.normal(size=(_M, 3))
                _Z = (_Z - _Z.mean(axis=0)) / _Z.std(axis=0)
                _tht = np.clip(_th0 + _sigth * _Z[:, 0], 0.0, 1.0)
                _E = np.zeros((_M, _T))
                _E[:, 0] = _rngp.normal(0.0, _sigr, size=_M)
                for _tt in range(1, _T):
                    _E[:, _tt] = _rho1 * _E[:, _tt - 1] + _rngp.normal(0.0, _sigi, size=_M)
                _Y = _tht[:, None] * (_Xk - _Xk[:, 0:1]) + _E
                _Yd = _Y - _Y.mean(axis=1, keepdims=True) - _Y.mean(axis=0, keepdims=True) + _Y.mean()
                _yh_h = np.zeros((_M, _T)); _yh_m = np.zeros((_M, _T))
                for _tr, _te in _splitsp:
                    _Xtr, _Ytr = _Xk[_tr], _Y[_tr]
                    _Xdtr = _Xtr - _Xtr.mean(axis=1, keepdims=True) - _Xtr.mean(axis=0, keepdims=True) + _Xtr.mean()
                    _Ydtr = _Ytr - _Ytr.mean(axis=1, keepdims=True) - _Ytr.mean(axis=0, keepdims=True) + _Ytr.mean()
                    _t0h = float(np.sum(_Xdtr * _Ydtr) / np.sum(_Xdtr ** 2))
                    _ztr = (_Z[_tr] - _Z[_tr].mean(axis=0)) / np.maximum(_Z[_tr].std(axis=0), 1e-9)
                    _zte = (_Z[_te] - _Z[_tr].mean(axis=0)) / np.maximum(_Z[_tr].std(axis=0), 1e-9)
                    _Xint = (_Xdtr[:, :, None] * _ztr[:, None, :]).reshape(-1, 3)
                    _rw = RidgeCV(alphas=np.logspace(0, 4.5, 15), fit_intercept=False).fit(_Xint, (_Ydtr - _t0h * _Xdtr).ravel())
                    _thte = np.clip(_t0h + _zte @ _rw.coef_, 0.0, 1.0)
                    _yh_h[_te] = _t0h * (_Xk[_te] - _Xk[_te, 0:1])
                    _yh_m[_te] = _thte[:, None] * (_Xk[_te] - _Xk[_te, 0:1])
                _yhhd = _yh_h - _yh_h.mean(axis=1, keepdims=True) - _yh_h.mean(axis=0, keepdims=True) + _yh_h.mean()
                _yhmd = _yh_m - _yh_m.mean(axis=1, keepdims=True) - _yh_m.mean(axis=0, keepdims=True) + _yh_m.mean()
                _sst = float(np.sum(_Yd ** 2))
                _dr2s.append((1.0 - float(np.sum((_Yd - _yhmd) ** 2)) / _sst) - (1.0 - float(np.sum((_Yd - _yhhd) ** 2)) / _sst))
            _arr = np.array(_dr2s)
            if _sigth == 0.0:
                _null_p95 = float(np.percentile(_arr, 95))
            pwr_rows.append({
                "system": _plbl, "M": int(_M), "emp_sig_res": _sigr, "emp_rho1": _rho1,
                "growth_mult": _kap, "sigma_theta_true": _sigth, "n_trials": _ntrials,
                "med_delta_r2_within": float(np.median(_arr)),
                "prob_beat_homog": float(np.mean(_arr > 0.0)),
                "power_beat_noise95": float(np.mean(_arr > _null_p95)),
            })
pd.DataFrame(pwr_rows).to_csv(os.path.join(RES_DIR, "within_ar1_power_audit.csv"), index=False)

# Bootstrap convergence table (B = 500, 1000, 2000, 5000, 10000) on canonical Metros_rho5_t15 urban_km
mp_m5 = mp_m28
boot_conv = []
for B in [500, 1000, 2000, 5000, 10000]:
    r_b = bootstrap_gap_ci(mp_m5, 2011, n_boot=B, seed=42)
    boot_conv.append({"B": B, "gap_ci_lo": r_b["gap_ci95"][0], "gap_ci_hi": r_b["gap_ci95"][1], "gap_se": r_b["gap_se_boot"]})
boot_conv_df = pd.DataFrame(boot_conv)
boot_conv_df.to_csv(os.path.join(RES_DIR, "bootstrap_convergence.csv"), index=False)

spatial_cv_all = pd.concat(all_cv_tables.values(), ignore_index=True)
temporal_cv_all = pd.concat(temp_rows, ignore_index=True)
spatial_cv_all.to_csv(os.path.join(RES_DIR, "oos_spatial_cv_ablations.csv"), index=False)
temporal_cv_all.to_csv(os.path.join(RES_DIR, "oos_temporal_holdout_ablations.csv"), index=False)

# ---------------------------------------------------------------------------
# 7. Mechanistic Slope-Heterogeneity Analysis: What Drives Within-City beta_within,i?
# ---------------------------------------------------------------------------
# Direct TWFE interaction test: y_ddot_it = (theta_0 + w_z * z_i_std) * x_ddot_it + eps_it
# Tested one-by-one (marginal physical interpretation) AND jointly on UrbanAuth (M=116) & AllAuth (M=170) & Metros_rho5_t15 (M=28)
het_rows = []
test_mods = [
    ("log_rho11", "Baseline admin density ln(N/A)"),
    ("log_pw_dens", "MSOA lived density ln(rho_pw)"),
    ("urb14_pop_share", "Urbanized MSOA pop share (>=14/ha)"),
    ("meshedness", "OS street meshedness mu"),
    ("frac_deadend", "OS dead-end share f_{k=1}"),
    ("frac_4way", "OS 4+-way intersection share f_{k>=4}"),
    ("mean_k_topo", "OS mean topological degree <k>"),
    ("d_infra", "OS street fractal dim D_infra"),
    ("log_circuity", "OS network circuity ln(Q)"),
    ("pt_mode_share", "Public-transport commuting share"),
    ("car_mode_share", "Car commuting share"),
    ("log_comm_dist", "Mean commuting distance ln(d_comm)"),
    ("comm_self_share", "Commuting self-containment"),
    ("jts_log_car14", "DfT JTS car travel time ln(tau_car)"),
    ("jts_log_pt14", "DfT JTS PT travel time ln(tau_PT)"),
]

for sys_name, y_col in [("Metros_rho5_t15", "urban_km"), ("UrbanAuth_rho5_unmerged", "urban_km"),
                        ("AllAuth_170_unmerged", "total_km")]:
    mp, mf = aggregate_metro_panel_and_features(BENCHMARKS[sys_name], y_col=y_col, years=WINDOWS["clean_06_16"])
    mf_i = mf.set_index("metro")
    xd = mp["x"] - mp.groupby("metro")["x"].transform("mean") - mp.groupby("year")["x"].transform("mean") + mp["x"].mean()
    yd = mp["y"] - mp.groupby("metro")["y"].transform("mean") - mp.groupby("year")["y"].transform("mean") + mp["y"].mean()
    mp = mp.copy()
    mp["xd"], mp["yd"] = xd, yd
    for col, desc in test_mods:
        vals = mp["metro"].map(mf_i[col])
        mask = vals.notna()
        if mask.sum() < 50:
            continue
        sub = mp[mask].copy()
        zv = vals[mask].values
        # Standardize across unique metros (1 SD = 1 SD across cities)
        m_vals = mf_i.loc[sub["metro"].unique(), col].dropna()
        z_std = (zv - m_vals.mean()) / max(m_vals.std(ddof=1), 1e-9)
        X = np.column_stack([sub["xd"].values, sub["xd"].values * z_std])
        y_v = sub["yd"].values
        coef = np.linalg.lstsq(X, y_v, rcond=None)[0]
        res = y_v - X @ coef
        # Cluster-robust SE by metro
        XtX_inv = np.linalg.inv(X.T @ X)
        M_u = sub["metro"].nunique()
        meat = np.zeros((2, 2))
        for _, grp_idx in sub.groupby("metro").groups.items():
            pos = sub.index.get_indexer(grp_idx)
            s_i = X[pos].T @ res[pos]
            meat += np.outer(s_i, s_i)
        cr1 = (M_u / max(M_u - 1, 1)) * ((len(sub) - 1) / max(len(sub) - M_u - 12, 1))
        V_cl = cr1 * (XtX_inv @ meat @ XtX_inv)
        se_int = float(np.sqrt(V_cl[1, 1]))
        t_int = float(coef[1] / se_int)
        p_int = float(2.0 * stats.t.sf(abs(t_int), df=max(M_u - 2, 1)))
        # Also report low-tercile vs high-tercile within-city slope
        q33, q67 = np.percentile(m_vals, [33.3, 66.7])
        lo_m = m_vals[m_vals <= q33].index
        hi_m = m_vals[m_vals >= q67].index
        bw_lo = twfe_panel(sub[sub["metro"].isin(lo_m)])["beta_within"]
        bw_hi = twfe_panel(sub[sub["metro"].isin(hi_m)])["beta_within"]
        het_rows.append({
            "system": f"{sys_name}__{y_col}", "moderator": col, "description": desc,
            "theta_0": float(coef[0]), "interaction_per_1sd": float(coef[1]), "se_cluster": se_int,
            "t_stat": t_int, "p_val": p_int, "bw_low_tercile": bw_lo, "bw_high_tercile": bw_hi,
        })
het_df = pd.DataFrame(het_rows)
het_df.to_csv(os.path.join(RES_DIR, "within_slope_moderators.csv"), index=False)

# ---------------------------------------------------------------------------
# 8. Print Comprehensive Quantitative Summary to Stdout & Save Key JSON
# ---------------------------------------------------------------------------
print("\n" + "="*88)
print("BENCHMARK SUMMARY: CROSS-SECTIONAL vs FIXED-BOUNDARY WITHIN-CITY SCALING (E&W)")
print("="*88)
cols_show = ["benchmark", "y_col", "window", "M", "beta_cross_ols", "beta_within_twfe", "se_within_twfe", "gap", "beta_fd", "beta_ld"]
print(bench_df[bench_df["window"].isin(["clean_06_16", "full_05_25", "post17_clean_17_21"])][cols_show].to_string(index=False, float_format=lambda v: f"{v:7.4f}"))

print("\n" + "="*88)
print("OUT-OF-SAMPLE SPATIAL CV ABLATIONS (HELD-OUT CITIES / REGIONS)")
print("="*88)
for key in ["Metros_rho5_t15__urban_km__clean_06_16__5fold",
            "Metros_Eng26_JTS__urban_km__clean_06_16__5fold",
            "UrbanAuth_rho5_unmerged__urban_km__clean_06_16__5fold",
            "UrbanAuth_rho5_unmerged__urban_km__clean_06_16__lro",
            "AllAuth_170_unmerged__total_km__clean_06_16__5fold",
            "AllAuth_170_unmerged__total_km__clean_06_16__lro",
            "AllAuth_137_noLondon__total_km__clean_06_16__lro",
            "England_All148_JTS__lro"]:
    if key in all_cv_tables:
        print(f"\n--- {key} ---")
        t = all_cv_tables[key]
        print(t[["model", "oos_r2_logY", "oos_r2_within", "bc_obs", "bc_pred", "bw_obs", "bw_pred", "gap_obs", "gap_pred", "gap_abs_err"]].to_string(index=False, float_format=lambda v: f"{v:7.4f}"))

print("\n" + "="*88)
print("D_INFRA TARGET-DEPENDENCE & CENTERING AUDIT")
print("="*88)
print(f"corr(D_infra, ln(urban_km/A)) on Metros M=28 : {d_infra_corr_metros_ya:.4f}")
print(f"corr(D_infra, ln(total_km/A)) on All-170     : {d_infra_corr_all170_ya:.4f}")
print(d_audit_df[["system", "model", "center_x", "oos_r2_logY", "bc_obs", "bc_pred", "bw_obs", "bw_pred"]].to_string(index=False, float_format=lambda v: f"{v:7.4f}"))

print("\n" + "="*88)
print("WITHIN-CITY SLOPE OOS SKILL AUDIT (vs Homog_theta0 & 20 Noise Seeds)")
print("="*88)
print(within_audit_df[["system", "cv_mode", "model", "bw_obs", "bw_pred", "oos_r2_within", "delta_r2_vs_homog", "boot_p_vs_homog", "noise_r2_p95"]].to_string(index=False, float_format=lambda v: f"{v:7.4f}"))

print("\n" + "="*88)
print("TEMPORAL FORWARD HOLDOUT (HELD-OUT YEARS)")
print("="*88)
for sys_t in ["Metros_rho5_t15__urban_km", "UrbanAuth_rho5_unmerged__urban_km", "AllAuth_170_unmerged__total_km"]:
    sub_t = temporal_cv_all[(temporal_cv_all["system"] == sys_t) & (temporal_cv_all["eval_type"].isin(["clean_tr06_11_te12_16", "cross17_tr06_16_te17_21"]))]
    print(f"\n--- {sys_t} ---")
    print(sub_t[["eval_type", "model", "oos_r2_logY", "bc_obs", "bc_pred", "bw_obs", "bw_pred", "gap_obs", "gap_pred"]].to_string(index=False, float_format=lambda v: f"{v:7.4f}"))

print("\n" + "="*88)
print("WITHIN-CITY ELASTICITY MODERATORS (TWFE INTERACTIONS, 2006-2016 CLEAN)")
print("="*88)
for sys_h in ["UrbanAuth_rho5_unmerged__urban_km", "AllAuth_170_unmerged__total_km", "Metros_rho5_t15__urban_km"]:
    sh = het_df[het_df["system"] == sys_h].sort_values("p_val")
    print(f"\n--- {sys_h} ---")
    print(sh[["moderator", "interaction_per_1sd", "se_cluster", "t_stat", "p_val", "bw_low_tercile", "bw_high_tercile"]].head(10).to_string(index=False, float_format=lambda v: f"{v:7.4f}"))

# Save canonical metro roster & inspect exact composition
_, mf_rho5 = aggregate_metro_panel_and_features(BENCHMARKS["Metros_rho5_t15"], y_col="urban_km", years=WINDOWS["clean_06_16"])
mf_rho5.sort_values("pop11", ascending=False).to_csv(os.path.join(RES_DIR, "metros_rho5_t15_roster.csv"), index=False)

# Also evaluate homogeneous vs bounded-heterogeneous Stage-1 within-city OOS R^2/RMSE on AllAuth_170
mp_170_c, mf_170_c = mp_a170, mf_a170
metros_170 = np.sort(mp_170_c["metro"].unique())
ord_170 = np.argsort(mf_170_c.set_index("metro").loc[metros_170, "pop11"].values)
sm170 = metros_170[ord_170]
folds170 = [sm170[k::5] for k in range(5)]
mp_170_eval = mp_170_c.copy()
mp_170_eval["yd_obs"] = mp_170_eval["y"] - mp_170_eval.groupby("metro")["y"].transform("mean") - mp_170_eval.groupby("year")["y"].transform("mean") + mp_170_eval["y"].mean()
het_oof_comp = []
for het_flag, lbl, fkey in [
    (False, "M3_noDens_noD_homog_theta", "M3_area_conn_acc_noDens_noD"),
    (True,  "M3_noDens_noD_hetero_theta", "M3_area_conn_acc_noDens_noD"),
    (True,  "M3_roadFree_access_hetero_theta", "M3_area_access_only"),
]:
    parts = []
    for f in folds170:
        tr_p = mp_170_c[~mp_170_c["metro"].isin(f)]
        te_p = mp_170_c[mp_170_c["metro"].isin(f)]
        p_te, _ = fit_predict_structural(
            tr_p, te_p, mf_170_c, FEAT_SETS[fkey][0], FEAT_SETS[fkey][1],
            hetero_slope=het_flag, center_x=True,
        )
        parts.append(p_te)
    oof = pd.concat(parts, ignore_index=True)
    sub_obs = mp_170_c[mp_170_c["year"] == 2011]
    het_oof_comp.append(summarize_oof(lbl, oof, mp_170_eval,
                                      ols_slope(sub_obs["x"], sub_obs["y"])["beta"],
                                      twfe_panel(mp_170_c)["beta_within"],
                                      ols_slope(sub_obs["x"], sub_obs["y"])["beta"] - twfe_panel(mp_170_c)["beta_within"],
                                      2011))
het_oof_df = pd.DataFrame(het_oof_comp)
het_oof_df.to_csv(os.path.join(RES_DIR, "oos_within_homog_vs_hetero.csv"), index=False)
print("\n=== OOS Within-City Prediction: Homogeneous vs Heterogeneous (AllAuth 170, 5-fold CV, density-free & no D_infra) ===")
print(het_oof_df[["model", "oos_r2_logY", "oos_r2_within", "oos_rmse_within", "bc_obs", "bc_pred", "bw_obs", "bw_pred", "gap_obs", "gap_pred"]].to_string(index=False, float_format=lambda v: f"{v:7.4f}"))

# Also check within-slope moderators on post-2017 clean window (2017-2021) for robustness!
het_post_rows = []
for sys_name, y_col in [("AllAuth_170_unmerged", "total_km"), ("UrbanAuth_rho5_unmerged", "urban_km")]:
    mp_p, mf_p = aggregate_metro_panel_and_features(BENCHMARKS[sys_name], y_col=y_col, years=WINDOWS["post17_clean_17_21"])
    mf_i = mf_p.set_index("metro")
    xd = mp_p["x"] - mp_p.groupby("metro")["x"].transform("mean") - mp_p.groupby("year")["x"].transform("mean") + mp_p["x"].mean()
    yd = mp_p["y"] - mp_p.groupby("metro")["y"].transform("mean") - mp_p.groupby("year")["y"].transform("mean") + mp_p["y"].mean()
    mp_p = mp_p.copy(); mp_p["xd"], mp_p["yd"] = xd, yd
    for col, desc in test_mods:
        vals = mp_p["metro"].map(mf_i[col])
        mask = vals.notna()
        if mask.sum() < 50: continue
        sub = mp_p[mask].copy()
        m_vals = mf_i.loc[sub["metro"].unique(), col].dropna()
        z_std = (vals[mask].values - m_vals.mean()) / max(m_vals.std(ddof=1), 1e-9)
        X = np.column_stack([sub["xd"].values, sub["xd"].values * z_std])
        y_v = sub["yd"].values
        coef = np.linalg.lstsq(X, y_v, rcond=None)[0]
        res = y_v - X @ coef
        XtX_inv = np.linalg.inv(X.T @ X)
        M_u = sub["metro"].nunique()
        meat = np.zeros((2, 2))
        for _, grp_idx in sub.groupby("metro").groups.items():
            pos = sub.index.get_indexer(grp_idx)
            s_i = X[pos].T @ res[pos]
            meat += np.outer(s_i, s_i)
        cr1 = (M_u / max(M_u - 1, 1)) * ((len(sub) - 1) / max(len(sub) - M_u - 6, 1))
        se_int = float(np.sqrt(cr1 * (XtX_inv @ meat @ XtX_inv)[1, 1]))
        t_int = float(coef[1] / se_int)
        p_int = float(2.0 * stats.t.sf(abs(t_int), df=max(M_u - 2, 1)))
        het_post_rows.append({"system": f"{sys_name}__{y_col}__17_21", "moderator": col,
                              "interaction_per_1sd": float(coef[1]), "se_cluster": se_int, "t_stat": t_int, "p_val": p_int})
het_post_df = pd.DataFrame(het_post_rows)
het_post_df.to_csv(os.path.join(RES_DIR, "within_slope_moderators_post17.csv"), index=False)

# ---------------------------------------------------------------------------
# 9. Publication-Quality Figures (Polished!)
# ---------------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

# Fig 1: Cross-sectional vs Fixed-Boundary Within-City Slopes over Time & Common Trend
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))
sub_m = yr_series_df[(yr_series_df["benchmark"] == "Metros_rho5_t15") & (yr_series_df["y_col"] == "urban_km")]
sub_a = yr_series_df[(yr_series_df["benchmark"] == "AllAuth_170_unmerged") & (yr_series_df["y_col"] == "total_km")]
xt_yrs = [2005, 2009, 2013, 2017, 2021, 2025]

ax = axes[0]
ax.errorbar(sub_m["year"], sub_m["beta_cross"], yerr=1.96*sub_m["se_cross"], fmt="o-", ms=4, color="#1f77b4", label=r"Cross-sect. $\beta_{\rm cross}(t)$ (Metros, urban)")
ax.errorbar(sub_a["year"], sub_a["beta_cross"], yerr=1.96*sub_a["se_cross"], fmt="s--", ms=3.5, alpha=0.8, color="#ff7f0e", label=r"Cross-sect. $\beta_{\rm cross}(t)$ (All 170, total)")
ax.axhline(5.0/6.0, color="gray", ls=":", lw=1.2, label=r"Bettencourt cross-sectional ($5/6$)")
ax.axhline(0.5, color="purple", ls=":", lw=1.2, label=r"Bettencourt fixed-area within ($1/2$)")
b_in_m = bench_df[(bench_df["benchmark"]=="Metros_rho5_t15")&(bench_df["y_col"]=="urban_km")&(bench_df["window"]=="clean_06_16")].iloc[0]
ax.axhspan(b_in_m["beta_within_twfe"]-1.96*b_in_m["se_within_twfe"], b_in_m["beta_within_twfe"]+1.96*b_in_m["se_within_twfe"], color="crimson", alpha=0.18)
ax.axhline(b_in_m["beta_within_twfe"], color="crimson", lw=2, label=rf"Within-city $\beta_{{\rm within}} = {b_in_m['beta_within_twfe']:.2f} \pm {b_in_m['se_within_twfe']:.2f}$ (06-16)")
ax.axvline(2016.5, color="k", ls="--", alpha=0.35, lw=1)
ax.set_xticks(xt_yrs); ax.set_xticklabels([str(y) for y in xt_yrs])
ax.set_xlabel("Year"); ax.set_ylabel(r"Scaling exponent $\beta$"); ax.set_title("(a) Cross-Sectional vs Within-City Slopes")
ax.set_ylim(-0.02, 1.15); ax.legend(fontsize=7.3, loc="center left", framealpha=0.92)

ax = axes[1]
ax.plot(sub_m["year"], sub_m["delta_t"] - sub_m["delta_t"].iloc[0], "o-", ms=4, color="#1f77b4", label="Metros (urban roads)")
ax.plot(sub_a["year"], sub_a["delta_t"] - sub_a["delta_t"].iloc[0], "s--", ms=4, color="#ff7f0e", label="All 170 auth. (total roads)")
ax.axvline(2016.5, color="k", ls="--", alpha=0.5, label="2017 DfT GeoPlace/urban update")
ax.axvline(2021.5, color="#d97706", ls="--", alpha=0.7, label="2022 R199b minor-road audit")
ax.set_xticks(xt_yrs); ax.set_xticklabels([str(y) for y in xt_yrs])
ax.set_xlabel("Year"); ax.set_ylabel(r"Common trend $\hat{\delta}_t - \hat{\delta}_{2005}$ (log km)")
ax.set_title("(b) Separately Estimated Common Trend")
ax.legend(fontsize=7.8, loc="lower left", framealpha=0.92)

ax = axes[2]
g_urb = grid_df[(grid_df["y_col"] == "urban_km") & (grid_df["n_min"] == 50000)]
piv = g_urb.pivot(index="t0_pct", columns="rho0", values="gap_06_16")
im = ax.imshow(piv.values, origin="lower", aspect="auto", cmap="viridis", vmin=0.55, vmax=0.95)
ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels([f"{c:g}" for c in piv.columns])
ax.set_yticks(range(len(piv.index))); ax.set_yticklabels([f"{int(r)}%" for r in piv.index])
for ii in range(piv.shape[0]):
    for jj in range(piv.shape[1]):
        val = piv.values[ii, jj]
        if np.isfinite(val):
            ax.text(jj, ii, f"{val:.2f}", ha="center", va="center", color="white" if val < 0.78 else "black", fontsize=8.5)
plt.colorbar(im, ax=ax, label=r"Gap $\Delta\beta = \beta_{\rm cross} - \beta_{\rm within}$")
ax.set_xlabel(r"Baseline density threshold $\rho_0$ (prs/ha)")
ax.set_ylabel(r"Commuting threshold $t_0$")
ax.set_title(r"(c) Persistence of Gap $\Delta\beta$ Across Boundaries")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig1_cross_vs_within_and_sensitivity.png"), dpi=200)
plt.close()

# Fig 2: Out-of-Sample Ablations Separating Non-D_infra Models, Target-Geometry Diagnostics, and Within-City Skill Audit
fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.8))
keep_models = [
    "M0_pop_only", "Null_18_noise", "M1_area_only",
    "M2_access_log", "M2_conn_acc_noA_noD",
    "M3_area_access_only", "M3_area_access_log",
    "M3_area_conn_acc_noDens_noD", "M3_area_conn_acc_log_noDens_noD",
    "Diag_area_plus_Dinfra", "Diag_area_pwDens",
]
short_lbl = {
    "M0_pop_only": "M0: Pop only",
    "Null_18_noise": "Null: 18 noise features",
    "M1_area_only": "M1: Area A + common $\\theta_0$",
    "M2_access_log": "M2: Commuting Acc (log, no A)",
    "M2_conn_acc_noA_noD": "M2: Topo(no $D$) + Acc (no A)",
    "M3_area_access_only": "M3: Area + Acc (linear, road-free)",
    "M3_area_access_log": "M3: Area + Acc (log, road-free)",
    "M3_area_conn_acc_noDens_noD": "M3: Area+Topo(no $D$)+Acc (lin)",
    "M3_area_conn_acc_log_noDens_noD": "M3: Area+Topo(no $D$)+Acc (log)",
    "Diag_area_plus_Dinfra": "Diag: Area + $D_{\\rm infra}$ only",
    "Diag_area_pwDens": "Diag: Area + MSOA density",
}
for idx_a, (ax, key, title) in enumerate([
    (axes[0], "Metros_rho5_t15__urban_km__clean_06_16__5fold", "(a) Held-Out Metros (M=28, 5-fold)"),
    (axes[1], "AllAuth_170_unmerged__total_km__clean_06_16__lro", "(b) Held-Out Regions (All 170, LRO)"),
]):
    t = all_cv_tables[key]
    t = t[t["model"].isin(keep_models)].copy()
    t["ord"] = t["model"].map({m: i for i, m in enumerate(keep_models)})
    t = t.sort_values("ord")
    y_pos = np.arange(len(t))
    ax.barh(y_pos - 0.18, t["bc_pred"], height=0.34, color="#2b6cb0", label=r"Predicted $\hat{\beta}_{\rm cross}$ (OOS)")
    ax.barh(y_pos + 0.18, t["bw_pred"], height=0.34, color="#e53e3e", label=r"Predicted $\hat{\beta}_{\rm within}$ (OOS)")
    ax.axvline(t["bc_obs"].iloc[0], color="#1a365d", ls="--", lw=1.8, label=r"Observed $\beta_{\rm cross}$")
    ax.axvline(t["bw_obs"].iloc[0], color="#9b2c2c", ls=":", lw=2.0, label=r"Observed $\beta_{\rm within}$")
    ax.axhline(8.5, color="#4a5568", ls="-.", lw=1.0, alpha=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([short_lbl[m] for m in t["model"]] if idx_a == 0 else [""] * len(t), fontsize=8.1)
    ax.set_xlabel(r"Scaling exponent $\beta$"); ax.set_title(title, fontsize=10); ax.invert_yaxis()
    ax.set_xlim(-0.06, 1.25)
    for yi, r2v in zip(y_pos, t["oos_r2_logY"].values):
        ax.text(1.23, yi, f"$R^2$={r2v:.2f}", ha="right", va="center", fontsize=7.5, color="#2d3748")

# Panel (c): Within-city OOS skill audit: Delta R^2_within over Homog_theta0 vs 20-seed noise
ax = axes[2]
audit_panels = [
    ("Metros_28_urban_06_16", "5fold", "Metros (M=28, 5-fold)"),
    ("Urban_116_urban_06_16", "5fold", "Urban Auth (M=116, 5-fold)"),
    ("All_170_total_06_16", "5fold", "All E&W (M=170, 5-fold)"),
    ("All_170_total_06_16", "leave_region_out", "All E&W (M=170, LRO)"),
    ("All_137_noLondon_06_16", "5fold", "Excl. London (M=137, 5-fold)"),
    ("All_137_noLondon_06_16", "leave_region_out", "Excl. London (M=137, LRO)"),
    ("All_170_total_17_21", "5fold", "All E&W 2017-21 (5-fold)"),
]
yp3 = np.arange(len(audit_panels))
d_acc, d_conn, d_noise95 = [], [], []
for sl, cm, _ in audit_panels:
    sub_w = within_audit_df[(within_audit_df["system"] == sl) & (within_audit_df["cv_mode"] == cm)]
    r_hom = sub_w[sub_w["model"] == "Homog_theta0"].iloc[0]
    r_acc = sub_w[sub_w["model"] == "Slope_access_only"].iloc[0]
    r_con = sub_w[sub_w["model"] == "Slope_conn_acc_noD_noDens"].iloc[0]
    d_acc.append(r_acc["delta_r2_vs_homog"])
    d_conn.append(r_con["delta_r2_vs_homog"])
    d_noise95.append(r_hom["noise_r2_p95"] - r_hom["oos_r2_within"])
ax.barh(yp3 - 0.17, d_acc, height=0.32, color="#2f855a", label=r"Road-free Acc. $\Delta R^2_{\rm within}$")
ax.barh(yp3 + 0.17, d_conn, height=0.32, color="#805ad5", label=r"Topo(no $D$)+Acc $\Delta R^2_{\rm within}$")
ax.scatter(d_noise95, yp3, marker="x", s=45, color="#1a202c", zorder=6, label="20-seed noise 95th pct")
ax.axvline(0.0, color="black", ls="--", lw=1.1)
ax.set_yticks(yp3); ax.set_yticklabels([x[2] for x in audit_panels], fontsize=8.3)
ax.invert_yaxis()
ax.set_xlabel(r"Within-city $\Delta R^2_{\rm within}$ vs common $\hat{\theta}_0$")
ax.set_title("(c) Within-City Skill Over Common $\\hat{\\theta}_0$", fontsize=10)
ax.legend(fontsize=7.3, loc="lower right", framealpha=0.92)

handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=4, fontsize=8.8, frameon=True, bbox_to_anchor=(0.38, 0.99))
plt.tight_layout(rect=[0, 0, 1, 0.92])
plt.savefig(os.path.join(FIG_DIR, "fig2_oos_model_ablations.png"), dpi=200)
plt.close()

# Fig 3: MSOA vs UTLA Granularity Audit + Within-City Elasticity Moderation
fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.9))
ax = axes[0]
mg50 = msoa_grid[msoa_grid["n_min"] == 50000]
for t0v, mk in [(15.0, "o-"), (30.0, "s--"), (100.0, "^:")]:
    s_m = mg50[mg50["t0_pct"] == t0v]
    ax.errorbar(s_m["rho0_ha"], s_m["beta_os_public"], yerr=1.96*s_m["se_os_public"], fmt=mk, capsize=2, label=f"MSOA (7,264 units, OS roads) $t_0$={int(t0v)}%")
g_u50 = grid_df[(grid_df["y_col"]=="urban_km") & (grid_df["n_min"]==50000) & (grid_df["t0_pct"]==30.0)]
ax.errorbar(g_u50["rho0"], g_u50["beta_cross_11_ols"], yerr=1.96*g_u50["se_cross_11"], fmt="D-", color="black", lw=2, capsize=2, label="UTLA (170 units, DfT urban) $t_0$=30%")
ax.axhline(5.0/6.0, color="gray", ls=":", label="Bettencourt 5/6 (0.833)")
ax.set_xlabel(r"Baseline density threshold $\rho_0$ (prs/ha)")
ax.set_ylabel(r"Cross-sectional exponent $\beta_{\rm cross}$")
ax.set_title("(a) MSOA vs UTLA Aggregation Effect")
ax.legend(fontsize=8, loc="lower right")

ax = axes[1]
sh_a = het_df[het_df["system"] == "AllAuth_170_unmerged__total_km"].copy()
keep_mods = ["jts_log_pt14", "jts_log_car14", "log_comm_dist", "comm_self_share", "car_mode_share",
             "urb14_pop_share", "log_pw_dens", "pt_mode_share", "log_rho11", "d_infra"]
sh_a = sh_a[sh_a["moderator"].isin(keep_mods)].sort_values("interaction_per_1sd")
yp = np.arange(len(sh_a))
colors = ["#c53030" if p < 0.01 else ("#dd6b20" if p < 0.05 else "#718096") for p in sh_a["p_val"]]
ax.errorbar(sh_a["interaction_per_1sd"], yp, xerr=1.96*sh_a["se_cluster"], fmt="none", ecolor="#4a5568", capsize=3, lw=1.4)
ax.scatter(sh_a["interaction_per_1sd"], yp, c=colors, s=60, zorder=5)
ax.axvline(0.0, color="black", ls="--", lw=1)
ax.set_yticks(yp); ax.set_yticklabels(sh_a["description"], fontsize=8.5)
ax.set_xlabel(r"In-sample effect on within-city slope $\partial \beta_{\rm within}/\partial z$ (per +1 SD)")
ax.set_title("(b) In-Sample Within-City Moderators (All E&W, M=170)")
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig3_msoa_audit_and_moderators.png"), dpi=200)
plt.close()

# Save master JSON summary
master_json = {
    "validation_dft_vs_os": validation_summary,
    "synthetic_limits": synth_res,
    "d_infra_corr_metros_urban_ya": d_infra_corr_metros_ya,
    "d_infra_corr_all170_total_ya": d_infra_corr_all170_ya,
    "n_grid_realizations": int(len(grid_df)),
    "n_msoa_realizations": int(len(msoa_grid)),
}
with open(os.path.join(RES_DIR, "master_summary.json"), "w") as f:
    json.dump(master_json, f, indent=2)

print("\nALL ANALYSES AND FIGURES COMPLETE -> results/ & figures/")
