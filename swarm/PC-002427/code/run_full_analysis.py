"""
Comprehensive analysis for PC-002427:
Asymptotic wall-normal scaling of high-order streamwise velocity moments in
pipe, channel, and zero-pressure-gradient turbulent boundary layer (ZPG TBL).

Pure single-threaded numpy/scipy/sympy/h5py. Outputs JSON + CSV summaries in
results/.
"""
import os, json, math, warnings
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize
from scipy.interpolate import UnivariateSpline
from scipy.signal import savgol_filter
from scipy.special import gamma as gamma_fn
import sympy as sp

from explore_and_audit import (
    load_piro_pipe, load_piro_pipe_tke, load_piro_chan, load_torroja_chan,
    load_hoyas_10k, load_superpipe, load_melb_tbl, load_torroja_tbl,
    load_torroja_tbl_pdf, load_numeric_rows, DATA
)

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
os.makedirs(OUT, exist_ok=True)


# ---------- Helpers ----------
def boxcox_power(Y, a, b, g):
    """M(Y) = a - b * (Y^g - 1)/g  (continuous limit at g=0: a - b ln Y)."""
    if abs(g) < 1e-7:
        ly = np.log(Y)
        return a - b * (ly + 0.5 * g * ly**2 + (g**2 / 6.0) * ly**3)
    return a - b * (np.power(Y, g) - 1.0) / g


def fit_model(Y, yp, M, model, sigma=None):
    """Fit competing models by (weighted) least squares. Returns dict with params, rmse, rss, k, aic, bic."""
    n = len(Y)
    w = np.ones(n) if sigma is None else 1.0 / sigma
    ly = np.log(Y)

    def linear_fit(X):
        Xw = X * w[:, None]
        yw = M * w
        beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        pred = X @ beta
        res = (M - pred) * w
        rss = float(np.sum(res**2))
        rmse = float(np.sqrt(np.mean((M - pred)**2)))
        return beta, pred, rss, rmse, X.shape[1]

    if model == "M0_log":
        X = np.column_stack([np.ones(n), -ly])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"B": float(beta[0]), "A": float(beta[1])}
    elif model == "M1_BD025":
        X = np.column_stack([np.ones(n), -Y**0.25])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"alpha": float(beta[0]), "beta": float(beta[1])}
    elif model == "M2_P018":
        X = np.column_stack([np.ones(n), -Y**0.18])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"alpha": float(beta[0]), "beta": float(beta[1])}
    elif model == "M4_log_lin":
        X = np.column_stack([np.ones(n), -ly, -Y])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"B": float(beta[0]), "A": float(beta[1]), "C": float(beta[2])}
    elif model == "M5_BD_lin":
        X = np.column_stack([np.ones(n), -Y**0.25, -Y])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"alpha": float(beta[0]), "beta": float(beta[1]), "C": float(beta[2])}
    elif model == "M6_log_invyp":
        X = np.column_stack([np.ones(n), -ly, -1.0 / yp])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"B": float(beta[0]), "A": float(beta[1]), "D": float(beta[2])}
    elif model == "M7_BD_invyp":
        X = np.column_stack([np.ones(n), -Y**0.25, -1.0 / yp])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"alpha": float(beta[0]), "beta": float(beta[1]), "D": float(beta[2])}
    elif model == "M3_free_pow":
        def fun(p):
            return (M - boxcox_power(Y, p[0], p[1], p[2])) * w
        # Multi-start over gamma to avoid local minima
        best = None
        for g0 in [-0.3, 0.0, 0.2, 0.4, 0.8]:
            # Init (a,b) linearly at g0
            phi = ly if abs(g0) < 1e-7 else (Y**g0 - 1.0) / g0
            X = np.column_stack([np.ones(n), -phi])
            b0, *_ = np.linalg.lstsq(X * w[:, None], M * w, rcond=None)
            res = least_squares(fun, [b0[0], b0[1], g0], bounds=([-np.inf, -np.inf, -2.0], [np.inf, np.inf, 3.0]), max_nfev=2000)
            if best is None or res.cost < best.cost:
                best = res
        p = best.x
        pred = boxcox_power(Y, p[0], p[1], p[2])
        rss = float(np.sum(((M - pred) * w)**2))
        rmse = float(np.sqrt(np.mean((M - pred)**2)))
        k = 3
        g = float(p[2])
        if abs(g) > 1e-5:
            alpha = float(p[0] + p[1] / g)
            beta_p = float(p[1] / g)
        else:
            alpha, beta_p = float("nan"), float("nan")
        params = {"a": float(p[0]), "b": float(p[1]), "gamma": g, "alpha_eq": alpha, "beta_eq": beta_p}
    elif model == "M8_log_lin_invyp":
        X = np.column_stack([np.ones(n), -ly, -Y, -1.0 / yp])
        beta, pred, rss, rmse, k = linear_fit(X)
        params = {"B": float(beta[0]), "A": float(beta[1]), "C": float(beta[2]), "D": float(beta[3])}
    else:
        raise ValueError(model)

    # Gaussian-residual AIC/BIC (valid for relative comparison at fixed N; also note autocorrelation caveat!)
    if sigma is None:
        ll_term = n * math.log(max(rss / n, 1e-30))
    else:
        ll_term = rss
    aic = ll_term + 2 * k
    aicc = aic + (2 * k * (k + 1)) / max(n - k - 1, 1)
    bic = ll_term + k * math.log(max(n, 2))
    # Residual lag-1 autocorrelation
    r = M - pred
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1]) if n > 3 and np.std(r) > 0 else float("nan")
    return dict(model=model, n=n, k=k, params=params, rmse=rmse, rss=rss,
                aic=aic, aicc=aicc, bic=bic, ac1=ac1, pred=pred)


def profile_gamma_ci(Y, M, g_grid=np.linspace(-0.8, 1.5, 231), alpha_sig=0.05):
    """Profile F-test 95% CI for gamma in M = a - b (Y^g - 1)/g (also return lag-1-corrected neff CI)."""
    n = len(Y)
    rss_grid = np.empty(len(g_grid))
    ly = np.log(Y)
    for i, g in enumerate(g_grid):
        phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
        X = np.column_stack([np.ones(n), -phi])
        b, *_ = np.linalg.lstsq(X, M, rcond=None)
        rss_grid[i] = np.sum((M - X @ b)**2)
    i0 = int(np.argmin(rss_grid))
    rss_min = rss_grid[i0]
    g_hat = float(g_grid[i0])
    # Compute ac1 at best fit for effective sample size adjustment
    g = g_hat
    phi = ly if abs(g) < 1e-7 else (Y**g - 1.0) / g
    X = np.column_stack([np.ones(n), -phi])
    b, *_ = np.linalg.lstsq(X, M, rcond=None)
    r = M - X @ b
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1]) if n > 4 and np.std(r) > 0 else 0.0
    ac1_pos = max(0.0, min(ac1, 0.95))
    # Naive F-threshold (1 df, chi2_1 = 3.841 for 95%): rss <= rss_min * (1 + 3.841/(n-3))
    thresh_naive = rss_min * (1.0 + 3.8414588 / max(n - 3, 1))
    # Neff-adjusted (Bartlett): neff = n * (1 - ac1)/(1 + ac1)
    neff = max(4.0, n * (1.0 - ac1_pos) / (1.0 + ac1_pos))
    thresh_neff = rss_min * (1.0 + 3.8414588 / max(neff - 3.0, 1.0))

    def interval(thr):
        ok = g_grid[rss_grid <= thr]
        if len(ok) == 0:
            return [g_hat, g_hat]
        return [float(ok[0]), float(ok[-1])]

    return dict(gamma_hat=g_hat, ci95_naive=interval(thresh_naive),
                ci95_neff=interval(thresh_neff), ac1=ac1, neff=float(neff),
                rss_min=float(rss_min),
                rss_g0=float(np.interp(0.0, g_grid, rss_grid)),
                rss_g018=float(np.interp(0.18, g_grid, rss_grid)),
                rss_g025=float(np.interp(0.25, g_grid, rss_grid)))


def local_derivatives_logY(Y, M, s_factor=None, win_frac=0.18):
    """
    Compute first and second derivatives with respect to t = ln Y using TWO independent methods:
    (1) Local quadratic WLS regression in t = ln Y with Gaussian kernel bandwidth h = win_frac (robust on nonuniform grids!).
    (2) Cubic smoothing spline M(t) (with smoothing parameter s if given).
    Returns zeta_log = dM/dt = Y dM/dY, and gamma_eff = (d^2M/dt^2) / (dM/dt) = 1 + Y M''(Y)/M'(Y).
    Check identity: M(Y) = a - b (Y^g - 1)/g = a - b(e^{gt}-1)/g => dM/dt = -b e^{gt}, d^2M/dt^2 = -b g e^{gt}
    => (d^2M/dt^2)/(dM/dt) = g identically!
    """
    t = np.log(Y)
    # (1) Local cubic regression in t (gives unbiased 2nd derivative of quadratic + cubic terms!)
    zeta = np.full_like(Y, np.nan)
    geff = np.full_like(Y, np.nan)
    d2 = np.full_like(Y, np.nan)
    for i, t0 in enumerate(t):
        dt = t - t0
        w = np.exp(-0.5 * (dt / win_frac)**2)
        mask = w > 1e-3
        if np.sum(mask) < 6:
            continue
        dm = dt[mask]
        wm = np.sqrt(w[mask])
        X = np.column_stack([np.ones(len(dm)), dm, 0.5 * dm**2, (1.0 / 6.0) * dm**3])
        beta, *_ = np.linalg.lstsq(X * wm[:, None], M[mask] * wm, rcond=None)
        zeta[i] = beta[1]
        d2[i] = beta[2]
        if abs(beta[1]) > 1e-6:
            geff[i] = beta[2] / beta[1]
    return zeta, d2, geff


def local_derivatives_spline(Y, M, s_rel=1e-5):
    t = np.log(Y)
    order = np.argsort(t)
    ts, Ms = t[order], M[order]
    # Remove exact duplicates
    uniq = np.concatenate([[True], np.diff(ts) > 1e-9])
    ts, Ms = ts[uniq], Ms[uniq]
    s = s_rel * len(ts) * np.var(Ms)
    spl = UnivariateSpline(ts, Ms, k=4, s=s)
    z = spl.derivative(1)(t)
    d2 = spl.derivative(2)(t)
    geff = np.where(np.abs(z) > 1e-6, d2 / z, np.nan)
    return z, d2, geff


def local_window_gamma(Y, M, half_width_dec=0.25):
    """Exact Box-Cox nonlinear fit in sliding log10 windows [t0 - hw, t0 + hw] (offset-free!)."""
    lt = np.log10(Y)
    centers, gammas, slopes = [], [], []
    # Evaluate on a clean grid
    lo, hi = lt.min() + half_width_dec, lt.max() - half_width_dec
    if hi <= lo:
        return np.array([]), np.array([]), np.array([])
    for c in np.linspace(lo, hi, 30):
        m = (lt >= c - half_width_dec) & (lt <= c + half_width_dec)
        if np.sum(m) < 8:
            continue
        f = fit_model(Y[m], Y[m] * 0 + 1000.0, M[m], "M3_free_pow")
        centers.append(10**c)
        gammas.append(f["params"]["gamma"])
        slopes.append(f["params"]["b"])
    return np.array(centers), np.array(gammas), np.array(slopes)


# =====================================================================
# PART A: Exact Audit of arXiv:2611.20578 & arXiv:2406.18711
# =====================================================================
def run_part_a(piro_pipe, piro_chan, hoyas, torroja_pdfs):
    print("\n================ PART A: AUDIT OF CS2026 & CS2025 ================")
    res = {}

    # A1. Symbolic check of KH Eq. (4.19)
    A, B, g = sp.symbols("A B g", real=True)
    sol = sp.solve([sp.Eq(3 * A - B, g), sp.Eq(2 * A - 2 * B, g)], [A, B])
    res["kh_eq419_general"] = {str(k): str(v) for k, v in sol.items()}

    # A2. Reynolds shear stress deviation: actual vs true overlap vs CS Eq. (3.7)
    kappa = 0.39  # typical channel/pipe; check sensitivity to 0.38..0.41
    stress_rows = []
    for d in [piro_pipe["12000"], piro_pipe["6000"], piro_chan["4000"]]:
        retau = d["retau"]
        cs_dev = 1.0 / math.sqrt(kappa * retau)
        for Yt in [0.02, 0.05, 0.10, 0.20, 0.30, 0.50]:
            i = int(np.argmin(np.abs(d["Y"] - Yt)))
            Y = float(d["Y"][i]); yp = float(d["yp"][i])
            actual = float(1.0 - d["uv"][i])
            mmb_pred = float(1.0 / (kappa * yp) + Y)
            stress_rows.append(dict(
                dataset=d["name"], retau=retau, Y=Y, yp=yp,
                actual_1_minus_uv=actual,
                overlap_mmb_pred=mmb_pred,
                cs_eq37_peak_only=cs_dev,
                ratio_actual_to_cs=actual / cs_dev,
                ratio_actual_to_mmb=actual / mmb_pred,
            ))
    # Also Hoyas 10k from P10k.txt col 6 (-uv'+)
    P = hoyas["P"]
    retau = hoyas["retau"]
    cs_dev = 1.0 / math.sqrt(kappa * retau)
    for Yt in [0.02, 0.05, 0.10, 0.20, 0.30, 0.50]:
        i = int(np.argmin(np.abs(P[:, 0] - Yt)))
        Y = float(P[i, 0]); yp = float(P[i, 1])
        actual = float(1.0 - (-P[i, 6]))  # check sign of P[:,6]
        mmb_pred = float(1.0 / (kappa * yp) + Y)
        stress_rows.append(dict(
            dataset="HoyasChan_10k", retau=retau, Y=Y, yp=yp,
            actual_1_minus_uv=actual,
            overlap_mmb_pred=mmb_pred,
            cs_eq37_peak_only=cs_dev,
            ratio_actual_to_cs=actual / cs_dev,
            ratio_actual_to_mmb=actual / mmb_pred,
        ))
    df_stress = pd.DataFrame(stress_rows)
    df_stress.to_csv(f"{OUT}/audit_reynolds_stress.csv", index=False)
    print("\nA2. Reynolds shear stress deviation 1 - <-uv>+ (kappa=0.39):")
    print(df_stress[df_stress["dataset"].isin(["HoyasChan_10k", "PiroPipe_12000"])].to_string(index=False))

    # A3. Component isotropy check in Eq. (5.3): <|du|^2>/(4<uu>) -> <uu+vv+ww>/(2<uu>) as r->inf
    comp_rows = []
    for d in [piro_pipe["12000"], piro_chan["4000"]]:
        for Yt in [0.02, 0.05, 0.10, 0.20, 0.30, 0.50, 0.70]:
            i = int(np.argmin(np.abs(d["Y"] - Yt)))
            uu, vv, ww = float(d["uu"][i]), float(d["vv"][i]), float(d["ww"][i])
            comp_rows.append(dict(
                dataset=d["name"], retau=d["retau"], Y=float(d["Y"][i]),
                uu=uu, vv=vv, ww=ww,
                ratio_q_to_2uu=(uu + vv + ww) / (2.0 * uu),
                vv_over_uu=vv / uu, ww_over_uu=ww / uu,
            ))
    # Hoyas 10k: P[:,3]=u', P[:,4]=v', P[:,5]=w'
    for Yt in [0.02, 0.05, 0.10, 0.20, 0.30, 0.50, 0.70]:
        i = int(np.argmin(np.abs(P[:, 0] - Yt)))
        uu, vv, ww = float(P[i, 3]**2), float(P[i, 4]**2), float(P[i, 5]**2)
        comp_rows.append(dict(
            dataset="HoyasChan_10k", retau=retau, Y=float(P[i, 0]),
            uu=uu, vv=vv, ww=ww,
            ratio_q_to_2uu=(uu + vv + ww) / (2.0 * uu),
            vv_over_uu=vv / uu, ww_over_uu=ww / uu,
        ))
    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(f"{OUT}/audit_component_ratio.csv", index=False)
    print("\nA3. Component ratio (<uu>+<vv>+<ww>)/(2<uu>) (CS Eq. 5.3 sets = 1):")
    print(df_comp[df_comp["dataset"].isin(["HoyasChan_10k", "PiroPipe_12000"])].to_string(index=False))

    # A4. Production vs Dissipation theta = eps / P in Pirozzoli pipe TKE budget
    tke_rows = []
    for tag in ["500", "1140", "2000", "3000", "6000", "12000"]:
        d = piro_pipe[tag]
        _, arr = load_piro_pipe_tke(tag)
        yp_b = arr[:, 0]
        Yb = yp_b / d["retau"]
        # cols: y+, P+, -eps+, viscous_diff?, turb_trans?, dU/dy? -> inspect from values!
        # Earlier sample at Y=0.1: [1201, 1.985e-3, 1.944e-3, 8.32e-7, -1.944e-3, 4.154]
        # col 1 = P+, col 2 = eps+ (or col 4 = -eps+? Note col1=1.985e-3, col2=1.944e-3, col4=-1.944e-3, col5=4.154=1/(kappa*0.1)*? No, 1/(0.39*1201)=2.1e-3! Check y+ * col1!)
        # Actually col 1 ≈ P+, col 2 ≈ P+visc or -dissip? Let's print ratios carefully using README/header
        for Yt in [0.05, 0.10, 0.20, 0.30, 0.50]:
            if Yt < Yb.min() or Yt > Yb.max():
                continue
            j = int(np.argmin(np.abs(Yb - Yt)))
            tke_rows.append(dict(
                tag=tag, retau=d["retau"], Y=float(Yb[j]), yp=float(yp_b[j]),
                c1_prod=float(arr[j, 1]), c2_epsplus=float(arr[j, 2]), c3=float(arr[j, 3]),
                c4_Vplus=float(arr[j, 4]), c5_kplus=float(arr[j, 5]),
                theta_abs=float(arr[j, 2] / max(abs(arr[j, 1]), 1e-30)),
            ))
    df_tke = pd.DataFrame(tke_rows)
    df_tke.to_csv(f"{OUT}/audit_tke_theta.csv", index=False)
    print("\nA4. Pipe TKE budget theta = |eps+| / P+ across Re_tau (and P+ * y+):")
    print(df_tke[df_tke["Y"].between(0.095, 0.105) | df_tke["Y"].between(0.295, 0.305)].to_string(index=False))

    # A5. Hoyas 10k P10k.uu vs H_U1_Moments c2 consistency
    m_ov = (hoyas["Y"] >= 0.01) & (hoyas["Y"] <= 0.7)
    uu_P = hoyas["P"][:, 3]**2
    rel_diff_c2 = np.abs(hoyas["c2"][m_ov] - uu_P[m_ov]) / uu_P[m_ov]
    res["hoyas_c2_vs_P_max_rel_diff"] = float(np.max(rel_diff_c2))
    res["hoyas_c2_vs_P_med_rel_diff"] = float(np.median(rel_diff_c2))
    print(f"\nA5. Hoyas10k c2 (from H_U1_Moments) vs P10k u'^2 on Y in [0.01,0.7]: "
          f"median rel diff = {res['hoyas_c2_vs_P_med_rel_diff']:.3e}, max = {res['hoyas_c2_vs_P_max_rel_diff']:.3e}")

    # A6. Monte Carlo exact decimal-truncation error propagation for Hoyas 10k c2, c4, c6
    rng = np.random.default_rng(20261225)
    H = hoyas["H"]
    m_cols = H[:, 2:8]  # shape (ny, 6), printed to 9 sig figs -> half-ULP <= 5e-9 relative
    n_mc = 400
    c2_mc = np.empty((n_mc, len(H)))
    c4_mc = np.empty((n_mc, len(H)))
    c6_mc = np.empty((n_mc, len(H)))
    for s in range(n_mc):
        # Uniform rounding noise [-0.5 ULP, +0.5 ULP] at 9 significant digits (10^-8 precision)
        pert = m_cols * (1.0 + rng.uniform(-5e-9, 5e-9, size=m_cols.shape))
        m1, m2, m3, m4, m5, m6 = [pert[:, j] for j in range(6)]
        c2_mc[s] = m2 - m1**2
        c4_mc[s] = m4 - 4*m3*m1 + 6*m2*m1**2 - 3*m1**4
        c6_mc[s] = m6 - 6*m5*m1 + 15*m4*m1**2 - 20*m3*m1**3 + 15*m2*m1**4 - 5*m1**6
    # MC std for M_q = c_{2q}^{1/q}
    mc_sig_M1 = np.std(c2_mc, axis=0)
    mc_sig_M2 = np.std(np.sqrt(np.maximum(c4_mc, 1e-30)), axis=0)
    mc_sig_M3 = np.std(np.cbrt(np.maximum(c6_mc, 1e-30)), axis=0)
    mc_neg_c6 = np.mean(c6_mc <= 0, axis=0)
    # Save Hoyas processed moments table
    df_h = pd.DataFrame(dict(
        Y=hoyas["Y"], yp=hoyas["yp"],
        M1=hoyas["c2"], sig_M1_mc=mc_sig_M1,
        M2=np.sqrt(np.maximum(hoyas["c4"], 0)), sig_M2_mc=mc_sig_M2,
        M3=np.cbrt(np.maximum(hoyas["c6"], 0)), sig_M3_mc=mc_sig_M3,
        rel_sig_M3_pct=100.0 * mc_sig_M3 / np.maximum(np.cbrt(np.maximum(hoyas["c6"], 1e-30)), 1e-30),
        frac_neg_c6=mc_neg_c6,
        kurtosis=hoyas["c4"] / np.maximum(hoyas["c2"]**2, 1e-30),
        F6=hoyas["c6"] / np.maximum(hoyas["c2"]**3, 1e-30),
    ))
    df_h.to_csv(f"{OUT}/hoyas10k_moments_mc.csv", index=False)
    print("\nA6. Hoyas10k MC rounding error (9 sig figs, 400 draws):")
    for Yt in [0.02, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.70]:
        r = df_h.iloc[int(np.argmin(np.abs(df_h["Y"] - Yt)))]
        print(f"  Y={r['Y']:.3f} y+={r['yp']:6.1f} | M1={r['M1']:.4f}±{r['sig_M1_mc']:.1e} | "
              f"M2={r['M2']:.4f}±{r['sig_M2_mc']:.1e} | M3={r['M3']:.3f}±{r['sig_M3_mc']:.3f} ({r['rel_sig_M3_pct']:.2f}%) | K={r['kurtosis']:.3f}")

    # A7. Audit of CS2025 Eq. (4.3) LQNG vs Gaussian vs Generalized-Gaussian (Weibull) tail
    # For P(|u'|) ~ exp(-|u'/s|^eta): <(u')^{2q}>^{1/q} / <u'^2> = [Gamma((2q+1)/eta)/Gamma(1/eta)]^{1/q} / [Gamma(3/eta)/Gamma(1/eta)]
    def gg_ratio(q, eta):
        return (gamma_fn((2*q + 1) / eta) / gamma_fn(1 / eta))**(1 / q) / (gamma_fn(3 / eta) / gamma_fn(1 / eta))

    def gauss_ratio(q):
        return float(np.prod(np.arange(1, 2*q, 2)))**(1 / q)

    def lqng_ratio(q, mu=5.5, sig=5.0):
        return (mu + sig * q) / (mu + sig)

    # Extract M_1..M_5 from Torroja TBL pdf_u_6500.h5 + check log-normal test on ln(u'^2)!
    dp = torroja_pdfs[6500]
    bins, pdf = dp["bins"], dp["pdf"]
    w = np.zeros_like(bins)
    w[:, 1:-1] = 0.5 * (bins[:, 2:] - bins[:, :-2])
    w[:, 0] = 0.5 * (bins[:, 1] - bins[:, 0])
    w[:, -1] = 0.5 * (bins[:, -1] - bins[:, -2])
    norm = np.sum(pdf * w, axis=1)
    bmean = np.sum(bins * pdf * w, axis=1) / norm
    u = bins - bmean[:, None]
    Mq_tbl = np.zeros((len(dp["Y"]), 5))
    for q in range(1, 6):
        Mq_tbl[:, q - 1] = np.sum((u**(2*q)) * pdf * w, axis=1) / norm
        Mq_tbl[:, q - 1] = Mq_tbl[:, q - 1]**(1.0 / q)

    # Fit generalized-Gaussian eta(Y) to M_q/M_1 (q=2..5) and compare with LQNG & Gaussian!
    # Also test exact lognormal of phi=u^2: <phi^q>^{1/q} = exp(mu + sig q) -> log(M_q) = mu + sig q
    qvec = np.arange(1, 6, dtype=float)
    mom_rows = []
    for Yt in [0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        ip = int(np.argmin(np.abs(dp["Y"] - Yt)))
        ratios = Mq_tbl[ip] / Mq_tbl[ip, 0]
        # Fit Weibull/GG eta to q=2..5
        def err_eta(eta):
            return np.array([gg_ratio(q, eta[0]) - ratios[int(q)-1] for q in [2, 3, 4, 5]])
        sol_eta = least_squares(err_eta, [2.5], bounds=([0.5], [10.0]))
        eta_hat = float(sol_eta.x[0])
        # Fit linear M_q = mu + sig*q (CS2025 LQNG form)
        X_lin = np.column_stack([np.ones(5), qvec])
        b_lin, *_ = np.linalg.lstsq(X_lin, Mq_tbl[ip], rcond=None)
        rmse_lin = float(np.sqrt(np.mean((Mq_tbl[ip] - X_lin @ b_lin)**2)))
        # Fit exponential M_q = exp(mu + sig*q) (TRUE lognormal!)
        b_exp, *_ = np.linalg.lstsq(X_lin, np.log(Mq_tbl[ip]), rcond=None)
        rmse_exp = float(np.sqrt(np.mean((Mq_tbl[ip] - np.exp(X_lin @ b_exp))**2)))
        # GG RMSE on M_q
        pred_gg = Mq_tbl[ip, 0] * np.array([gg_ratio(q, eta_hat) for q in qvec])
        rmse_gg = float(np.sqrt(np.mean((Mq_tbl[ip] - pred_gg)**2)))
        # Check skewness & excess kurtosis of u' itself (and kurtosis of ln(u'^2)!)
        m3 = np.sum(u[ip]**3 * pdf[ip] * w[ip]) / norm[ip]
        skew = float(m3 / Mq_tbl[ip, 0]**1.5)
        lqng_pred = Mq_tbl[ip, 0] * np.array([lqng_ratio(q) for q in qvec])
        rmse_lqng_fixed = float(np.sqrt(np.mean((Mq_tbl[ip] - lqng_pred)**2)))
        mom_rows.append(dict(
            Y=float(dp["Y"][ip]), yp=float(dp["yp"][ip]),
            M1=float(Mq_tbl[ip, 0]), M2_M1=float(ratios[1]), M3_M1=float(ratios[2]),
            M4_M1=float(ratios[3]), M5_M1=float(ratios[4]),
            K=float(ratios[1]**2), skew=skew,
            eta_gg=eta_hat, rmse_gg=rmse_gg,
            lin_mu=float(b_lin[0]), lin_sig=float(b_lin[1]), rmse_lin_free=rmse_lin,
            rmse_lqng_55_5=rmse_lqng_fixed,
            rmse_true_lognormal=rmse_exp,
        ))
    df_mom = pd.DataFrame(mom_rows)
    df_mom.to_csv(f"{OUT}/audit_lqng_tbl6500.csv", index=False)
    print("\nA7. Moment-order law M_q(q) in Torroja TBL Re_theta=6500 (q=1..5):")
    print("  Refs: Gaussian M_q/M_1 =", [round(gauss_ratio(q), 3) for q in range(1, 6)], "K=3.000")
    print("        CS LQNG (5.5+5q) =", [round(lqng_ratio(q), 3) for q in range(1, 6)], f"K={lqng_ratio(2)**2:.3f}")
    print(df_mom[["Y", "yp", "M2_M1", "M3_M1", "M4_M1", "M5_M1", "K", "skew", "eta_gg", "rmse_gg", "rmse_lin_free", "rmse_true_lognormal"]].to_string(index=False))

    # Also check actual PDF kurtosis/skewness in Hoyas 10k vs LQNG (5.5+5q)
    print("  Hoyas10k (q=1..3) M_q/M_1 vs CS LQNG (1.000, 1.476, 1.952) and Gaussian (1.000, 1.732, 2.466):")
    for Yt in [0.02, 0.05, 0.10, 0.20, 0.30]:
        r = df_h.iloc[int(np.argmin(np.abs(df_h["Y"] - Yt)))]
        print(f"    Y={r['Y']:.3f} y+={r['yp']:6.1f}: M2/M1={r['M2']/r['M1']:.3f}, M3/M1={r['M3']/r['M1']:.3f} (K={r['kurtosis']:.3f})")

    # Verify CS2025 Eq. (4.2)->(4.3) in SymPy: under CS25's postulated reflection symmetry
    # E o Q(phi) = Q o E(kappa) with kappa ~ N(mu, 2 sigma), applying E^{-1} = ln yields
    # Q(phi) = ln[<exp(q kappa)>^{1/q}] = mu + sigma*q exactly (no algebra error; it is a
    # phenomenological postulate rather than a lognormal identity phi = e^kappa, which would give exp(mu+sigma*q)).
    # Also check Hamburger moment positivity / Stieltjes determinant for m_q = (5.5 + 5q)^q (q=0,1,2,3,4,5)
    m_lqng = [sp.Rational(55, 10)**0] + [(sp.Rational(55, 10) + 5*q)**q for q in range(1, 6)]
    H3 = sp.Matrix([[m_lqng[i+j] for j in range(3)] for i in range(3)])
    H3_shift = sp.Matrix([[m_lqng[i+j+1] for j in range(3)] for i in range(3)])
    res["lqng_hankel3_det"] = float(H3.det())
    res["lqng_shifted_hankel3_det"] = float(H3_shift.det())
    print(f"  Stieltjes check for m_q=(5.5+5q)^q: det H_3={res['lqng_hankel3_det']:.3e}, det H_3^(1)={res['lqng_shifted_hankel3_det']:.3e}")

    with open(f"{OUT}/part_a_summary.json", "w") as f:
        json.dump(res, f, indent=2)
    return df_h, Mq_tbl, dp


# =====================================================================
# PART B: Exact Discriminability Bound & Log+Linear Trap Theorem
# =====================================================================
def run_part_b():
    print("\n================ PART B: DISCRIMINABILITY THEORY ================")
    t, W, g, c0, c1 = sp.symbols("t W g c0 c1", real=True)
    # Exact continuum Gram matrix for {1, -t, -(1/2) t^2} on [-W/2, W/2]:
    basis = [sp.Integer(1), -t, -t**2 / 2]
    G = sp.Matrix([[sp.integrate(b1 * b2, (t, -W/2, W/2)) / W for b2 in basis] for b1 in basis])
    Ginv = sp.simplify(G.inv())
    print("Continuum Gram^-1 diag for (c0, c1, gamma*c1):", [sp.simplify(Ginv[i, i]) for i in range(3)])
    # Var(gamma_hat) = sigma^2 / (N * c1^2) * Ginv[2,2]
    # Note Ginv[2,2] = 720 / W^4 -> std(gamma_hat) = 12 * sqrt(5) * sigma / (sqrt(N) * c1 * W^2)
    # Wait! Let's check the factor: 12*sqrt(5) = sqrt(720) = 26.8328! Good thing we used sympy!
    var_g_sym = sp.simplify(Ginv[2, 2])
    print("EXACT Ginv[2,2] =", var_g_sym, " -> std(gamma) = sqrt(720) * sigma / (sqrt(N)*c1*W^2) =",
          float(sp.sqrt(720)), "* sigma / (sqrt(N)*c1*W^2)")

    # Verify against numerical nonlinear least squares Fisher matrix + Monte Carlo (1000 trials)!
    rng = np.random.default_rng(42)
    mc_check = []
    for W_val in [1.0, 2.0, 3.0]:
        N = 100
        Y0 = 0.05
        Y = Y0 * np.exp(np.linspace(-W_val / 2, W_val / 2, N))
        c1_val = 1.25
        sig_val = 0.02
        g_true = 0.0
        # Exact Fisher matrix at g_true = 0 using finite-diff Jacobian of boxcox_power
        eps = 1e-6
        J = np.column_stack([
            np.ones(N),
            -np.log(Y),
            -(boxcox_power(Y, 0, c1_val, eps) - boxcox_power(Y, 0, c1_val, -eps)) / (2 * eps)
        ])
        F = (J.T @ J) / sig_val**2
        sig_fisher = float(np.sqrt(np.linalg.inv(F)[2, 2]))
        sig_asymp = float(math.sqrt(720.0) * sig_val / (math.sqrt(N) * c1_val * W_val**2))
        # MC check (300 trials)
        ghats = []
        M_clean = boxcox_power(Y, 5.0, c1_val, g_true)
        for _ in range(300):
            M_obs = M_clean + rng.normal(0.0, sig_val, N)
            f = fit_model(Y, Y * 1e4, M_obs, "M3_free_pow")
            ghats.append(f["params"]["gamma"])
        mc_check.append(dict(W=W_val, N=N, sigma_over_c1=sig_val/c1_val,
                             sig_asymp_720=sig_asymp, sig_exact_fisher=sig_fisher,
                             sig_mc=float(np.std(ghats)), mean_mc=float(np.mean(ghats))))
    df_mc = pd.DataFrame(mc_check)
    df_mc.to_csv(f"{OUT}/discriminability_mc_check.csv", index=False)
    print("\nMC & Fisher verification of Cramér-Rao bound (NOTE: sqrt(720)=26.833, NOT 24*sqrt(5)!):")
    print(df_mc.to_string(index=False))

    # Minimum Re_tau table for 3-sigma separation (assuming overlap [y+_min, Y_max] -> W = ln(Y_max * Re_tau / y+_min))
    req_rows = []
    for label, dg in [("log(0) vs BD(0.25)", 0.25), ("log(0) vs P(0.18)", 0.18), ("P(0.18) vs BD(0.25)", 0.07)]:
        for neff, sig_rel in [(20, 0.02), (50, 0.01), (100, 0.005)]:
            # 3*sigma(gamma) = dg -> W_min = (3 * sqrt(720) * sig_rel / (dg * sqrt(neff)))^(1/2)
            W_min = (3.0 * math.sqrt(720.0) * sig_rel / (dg * math.sqrt(neff)))**0.5
            for yp_min, Y_max in [(400, 0.3), (1000, 0.3), (400, 0.15)]:
                retau_min = (yp_min / Y_max) * math.exp(W_min)
                req_rows.append(dict(comparison=label, dgamma=dg, neff=neff, sig_over_c1=sig_rel,
                                     W_min=W_min, decades_min=W_min/math.log(10),
                                     yp_min=yp_min, Y_max=Y_max, Retau_min_3sig=retau_min))
    df_req = pd.DataFrame(req_rows)
    df_req.to_csv(f"{OUT}/discriminability_retau_min.csv", index=False)
    print("\nMinimum log-width W & Re_tau for 3-sigma discrimination (white-noise CRLB, optimistic!):")
    print(df_req[(df_req["yp_min"] == 400) & (df_req["Y_max"] == 0.3)].to_string(index=False))

    # Also quantify the Log+Linear trap: M = B - A ln Y - C Y -> gamma_eff(Y) = C Y / (A + C Y)
    # Show over Y in [0.3, 0.7] how close gamma_eff(Y) stays to 0.25!
    trap = []
    for c_over_a in [0.5, 0.67, 0.8, 1.0]:
        vals = {f"Y={y}": round(c_over_a * y / (1.0 + c_over_a * y), 3) for y in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7]}
        # Also fit M = a - b Y^g on [0.3, 0.7] and [0.05, 0.3]!
        Y_out = np.linspace(0.3, 0.7, 80)
        M_out = 2.0 - np.log(Y_out) - c_over_a * Y_out
        f_out = fit_model(Y_out, Y_out * 1e4, M_out, "M3_free_pow")
        Y_in = np.geomspace(0.05, 0.3, 80)
        M_in = 2.0 - np.log(Y_in) - c_over_a * Y_in
        f_in = fit_model(Y_in, Y_in * 1e4, M_in, "M3_free_pow")
        trap.append(dict(C_over_A=c_over_a, **vals,
                         g_fit_03_07=round(f_out["params"]["gamma"], 3),
                         rmse_03_07=round(f_out["rmse"], 5),
                         g_fit_005_03=round(f_in["params"]["gamma"], 3)))
    df_trap = pd.DataFrame(trap)
    df_trap.to_csv(f"{OUT}/log_lin_trap.csv", index=False)
    print("\nLog+Linear trap (M = B - A ln Y - C Y -> gamma_eff = CY/(A+CY)):")
    print(df_trap.to_string(index=False))

    # Also compute exact analytical trap for quadratic wake: M = B - A ln Y - C Y^2
    # dM/dt = -A - 2C Y^2, d^2M/dt^2 = -4C Y^2 -> gamma_eff = 4 C Y^2 / (A + 2 C Y^2)
    # Check: if gamma_eff = 0.25 at Y=0.5, C/A = 1/14? No: 4C(0.25)/(A+2C(0.25))=C/(A+0.5C)=0.25 => C/A=2/7!
    # At Y=0.3: 0.36*2/7 / (1 + 0.18*2/7) = 0.098; at Y=0.7: 0.453 (much steeper drift than linear!)
    with open(f"{OUT}/part_b_theory.json", "w") as f:
        json.dump(dict(Ginv_22=str(var_g_sym), crlb_const=float(sp.sqrt(720))), f, indent=2)


# =====================================================================
# PART C & D: Cross-Geometry Indicator Functions, Model Selection & OOS
# =====================================================================
def run_part_cd(piro_pipe, piro_chan, torroja_chan, hoyas, df_h, superpipe, melb_tbl, torroja_tbl, Mq_tbl, dp_6500):
    print("\n================ PART C & D: CROSS-GEOMETRY DISCRIMINATION ================")

    # Build unified list of profile dicts: each has name, geom, src, retau, q, Y, yp, M, sigma(opt)
    profiles = []
    for tag in ["1140", "2000", "3000", "6000", "12000"]:
        d = piro_pipe[tag]
        profiles.append(dict(name=d["name"], geom="pipe", src="DNS", retau=d["retau"], q=1,
                             Y=d["Y"], yp=d["yp"], M=d["uu"], sig=None))
    for c in superpipe:
        profiles.append(dict(name=c["name"], geom="pipe", src="EXP", retau=c["retau"], q=1,
                             Y=c["Y"], yp=c["yp"], M=c["uu"], sig=None))
    for re_tag in ["1000", "2000", "4000"]:
        d = piro_chan[re_tag]
        profiles.append(dict(name=d["name"], geom="channel", src="DNS", retau=d["retau"], q=1,
                             Y=d["Y"], yp=d["yp"], M=d["uu"], sig=None))
    for re_tag in ["2000", "4200"]:
        d = torroja_chan[re_tag]
        profiles.append(dict(name=d["name"], geom="channel", src="DNS", retau=d["retau"], q=1,
                             Y=d["Y"], yp=d["yp"], M=d["uu"], sig=None))
    # Hoyas 10k q=1, 2, 3 (note mask Y where c6 MC relative error > 2% for q=3!)
    profiles.append(dict(name="HoyasChan_10k_q1", geom="channel", src="DNS", retau=hoyas["retau"], q=1,
                         Y=df_h["Y"].values, yp=df_h["yp"].values, M=df_h["M1"].values, sig=df_h["sig_M1_mc"].values))
    profiles.append(dict(name="HoyasChan_10k_q2", geom="channel", src="DNS", retau=hoyas["retau"], q=2,
                         Y=df_h["Y"].values, yp=df_h["yp"].values, M=df_h["M2"].values, sig=df_h["sig_M2_mc"].values))
    ok_q3 = df_h["rel_sig_M3_pct"].values < 2.0
    profiles.append(dict(name="HoyasChan_10k_q3_clean", geom="channel", src="DNS", retau=hoyas["retau"], q=3,
                         Y=df_h["Y"].values[ok_q3], yp=df_h["yp"].values[ok_q3],
                         M=df_h["M3"].values[ok_q3], sig=df_h["sig_M3_mc"].values[ok_q3]))
    # Melbourne TBL q=1
    for c in melb_tbl:
        profiles.append(dict(name=c["name"], geom="tbl", src="EXP", retau=c["retau"], q=1,
                             Y=c["Y"], yp=c["yp"], M=c["uu"], sig=None))
    # Torroja TBL DNS q=1..5 (from pdf_u_6500.h5)
    for q in range(1, 6):
        profiles.append(dict(name=f"TorrojaTBL_6500_q{q}", geom="tbl", src="DNS",
                             retau=float(np.mean(dp_6500["retau"])), q=q,
                             Y=dp_6500["Y"], yp=dp_6500["yp"], M=Mq_tbl[:, q - 1], sig=None))

    # --- C1: Local effective exponent gamma_eff(Y) across Y for high-Re DNS + EXP! ---
    geff_rows = []
    targets = ["PiroPipe_6000", "PiroPipe_12000", "PiroChan_4000", "TorrojaChan_4200",
               "HoyasChan_10k_q1", "HoyasChan_10k_q2", "HoyasChan_10k_q3_clean",
               "Superpipe_C5", "Superpipe_C7", "Superpipe_C9",
               "MelbTBL_14k", "MelbTBL_20k",
               "TorrojaTBL_6500_q1", "TorrojaTBL_6500_q2", "TorrojaTBL_6500_q3", "TorrojaTBL_6500_q5"]
    pmap = {p["name"]: p for p in profiles}
    Y_eval = [0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.70]
    for name in targets:
        p = pmap[name]
        # Restrict to y+ >= 150, Y <= 0.85 to avoid buffer-layer peak bleeding into local cubic kernel
        m = (p["yp"] >= 150.0) & (p["Y"] <= 0.85) & (p["Y"] > 0) & np.isfinite(p["M"])
        if np.sum(m) < 12:
            continue
        Y, M = p["Y"][m], p["M"][m]
        z, d2, g_loc = local_derivatives_logY(Y, M, win_frac=0.35 if p["src"] == "EXP" else 0.22)
        z_b, _, g_loc_b = local_derivatives_logY(Y, M, win_frac=0.50 if p["src"] == "EXP" else 0.35)
        for Yt in Y_eval:
            if Yt < Y.min() * 1.15 or Yt > Y.max() * 0.90:
                continue
            if Yt * p["retau"] < 200:
                continue
            i = int(np.argmin(np.abs(Y - Yt)))
            geff_rows.append(dict(
                name=name, geom=p["geom"], src=p["src"], retau=p["retau"], q=p["q"],
                Y=float(Y[i]), yp=float(Y[i] * p["retau"]),
                zeta_log=float(z[i]), zeta_BD=float(4 * Y[i]**(-0.25) * z[i]),
                zeta_P018=float(Y[i]**(-0.18) * z[i]),
                gamma_eff=float(g_loc[i]), gamma_eff_wide=float(g_loc_b[i]),
            ))
    df_geff = pd.DataFrame(geff_rows)
    df_geff.to_csv(f"{OUT}/local_gamma_eff.csv", index=False)

    print("\nC1. Local effective exponent gamma_eff(Y) = d^2M/d(ln Y)^2 / (dM/d ln Y) (0=log, 0.18=Pirozzoli, 0.25=BD):")
    piv = df_geff[df_geff["q"] == 1].pivot_table(index="name", columns=df_geff["Y"].round(2), values="gamma_eff")
    cols_show = [c for c in [0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70] if c in piv.columns]
    # Bin Y nicely for printing
    df_geff["Y_bin"] = df_geff["Y"].apply(lambda y: min(Y_eval, key=lambda yt: abs(yt - y)))
    piv_q1 = df_geff[df_geff["q"] == 1].pivot_table(index="name", columns="Y_bin", values="gamma_eff")
    print(piv_q1[[c for c in [0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70] if c in piv_q1.columns]].round(3).to_string())

    print("\nC1b. High-order moments gamma_eff(Y) (Hoyas 10k q=1..3 & Torroja TBL 6500 q=1..5):")
    piv_hq = df_geff[df_geff["name"].str.contains("Hoyas|TorrojaTBL")].pivot_table(index="name", columns="Y_bin", values="gamma_eff")
    print(piv_hq[[c for c in [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70] if c in piv_hq.columns]].round(3).to_string())

    print("\nC1c. Indicator functions zeta_log = Y dM/dY and zeta_BD = 4 Y^{3/4} dM/dY for Hoyas10k_q1 & PiroPipe_12000:")
    sub = df_geff[df_geff["name"].isin(["HoyasChan_10k_q1", "PiroPipe_12000", "Superpipe_C9", "MelbTBL_20k"])]
    print(sub[["name", "Y", "yp", "zeta_log", "zeta_BD", "gamma_eff", "gamma_eff_wide"]].round(3).to_string(index=False))

    # --- C2: Smoothing-bandwidth sensitivity convergence table (Hoyas10k_q1 & PiroPipe_12000) ---
    bw_rows = []
    for name in ["HoyasChan_10k_q1", "PiroPipe_12000", "HoyasChan_10k_q2"]:
        p = pmap[name]
        m = (p["yp"] >= 150.0) & (p["Y"] <= 0.85)
        Y, M = p["Y"][m], p["M"][m]
        for h in [0.12, 0.18, 0.25, 0.35, 0.45]:
            _, _, gl = local_derivatives_logY(Y, M, win_frac=h)
            row = dict(name=name, method=f"local_cubic_h={h}")
            for Yt in [0.05, 0.10, 0.20, 0.30, 0.50]:
                i = int(np.argmin(np.abs(Y - Yt)))
                row[f"Y={Yt}"] = round(float(gl[i]), 3)
            bw_rows.append(row)
        for srel in [1e-7, 1e-6, 1e-5, 1e-4]:
            _, _, gs = local_derivatives_spline(Y, M, s_rel=srel)
            row = dict(name=name, method=f"spline_s={srel:.0e}")
            for Yt in [0.05, 0.10, 0.20, 0.30, 0.50]:
                i = int(np.argmin(np.abs(Y - Yt)))
                row[f"Y={Yt}"] = round(float(gs[i]), 3)
            bw_rows.append(row)
    df_bw = pd.DataFrame(bw_rows)
    df_bw.to_csv(f"{OUT}/bandwidth_convergence.csv", index=False)
    print("\nC2. Smoothing-bandwidth convergence check for gamma_eff:")
    print(df_bw.to_string(index=False))

    # --- D1: Systematic multi-window model comparison ---
    windows = [
        ("inner_400_0.15", 400.0, 0.15, None),
        ("inner_400_0.25", 400.0, 0.25, None),
        ("inner_400_0.30", 400.0, 0.30, None),
        ("inner_200_0.30", 200.0, 0.30, None),
        ("inner_1000_0.30", 1000.0, 0.30, None),
        ("mid_400_0.50", 400.0, 0.50, None),
        ("mid_1000_0.70", 1000.0, 0.70, None),
        ("outer_0.30_0.70", 0.0, 0.70, 0.30),
        ("wide_200_0.70", 200.0, 0.70, None),
    ]
    models = ["M0_log", "M1_BD025", "M2_P018", "M3_free_pow", "M4_log_lin", "M5_BD_lin", "M6_log_invyp"]
    fit_rows = []
    fit_targets = [
        "PiroPipe_3000", "PiroPipe_6000", "PiroPipe_12000",
        "Superpipe_C5", "Superpipe_C6", "Superpipe_C7", "Superpipe_C8", "Superpipe_C9",
        "PiroChan_4000", "TorrojaChan_4200",
        "HoyasChan_10k_q1", "HoyasChan_10k_q2", "HoyasChan_10k_q3_clean",
        "MelbTBL_10k", "MelbTBL_14k", "MelbTBL_20k",
        "TorrojaTBL_6500_q1", "TorrojaTBL_6500_q2", "TorrojaTBL_6500_q3", "TorrojaTBL_6500_q4", "TorrojaTBL_6500_q5",
    ]
    for name in fit_targets:
        p = pmap[name]
        for wname, yp_min, Y_max, Y_min_fix in windows:
            if Y_min_fix is not None:
                m = (p["Y"] >= Y_min_fix) & (p["Y"] <= Y_max) & (p["yp"] >= 100.0)
            else:
                m = (p["yp"] >= yp_min) & (p["Y"] <= Y_max)
            m = m & np.isfinite(p["M"])
            if np.sum(m) < 8:
                continue
            Ym, ypm, Mm = p["Y"][m], p["yp"][m], p["M"][m]
            # Unweighted fits for fair cross-dataset AIC/BIC comparison (and record neff!)
            mfits = [fit_model(Ym, ypm, Mm, mod, sigma=None) for mod in models]
            min_aicc = min(f["aicc"] for f in mfits)
            min_bic = min(f["bic"] for f in mfits)
            pg = profile_gamma_ci(Ym, Mm)
            best_2p = min([f for f in mfits if f["k"] == 2], key=lambda x: x["rmse"])
            best_all = min(mfits, key=lambda x: x["aicc"])
            f_map = {f["model"]: f for f in mfits}
            fit_rows.append(dict(
                name=name, geom=p["geom"], src=p["src"], retau=p["retau"], q=p["q"],
                window=wname, n=int(len(Ym)), Y_lo=float(Ym.min()), Y_hi=float(Ym.max()),
                decades=float(math.log10(Ym.max() / Ym.min())),
                rmse_log=f_map["M0_log"]["rmse"],
                rmse_BD=f_map["M1_BD025"]["rmse"],
                rmse_P018=f_map["M2_P018"]["rmse"],
                rmse_free=f_map["M3_free_pow"]["rmse"],
                rmse_loglin=f_map["M4_log_lin"]["rmse"],
                rmse_BDlin=f_map["M5_BD_lin"]["rmse"],
                rmse_loginv=f_map["M6_log_invyp"]["rmse"],
                dBIC_log=f_map["M0_log"]["bic"] - min_bic,
                dBIC_BD=f_map["M1_BD025"]["bic"] - min_bic,
                dBIC_P018=f_map["M2_P018"]["bic"] - min_bic,
                dBIC_free=f_map["M3_free_pow"]["bic"] - min_bic,
                dBIC_loglin=f_map["M4_log_lin"]["bic"] - min_bic,
                dBIC_BDlin=f_map["M5_BD_lin"]["bic"] - min_bic,
                best_2p=best_2p["model"], best_aicc=best_all["model"],
                gamma_hat=pg["gamma_hat"],
                gamma_ci_lo_naive=pg["ci95_naive"][0], gamma_ci_hi_naive=pg["ci95_naive"][1],
                gamma_ci_lo_neff=pg["ci95_neff"][0], gamma_ci_hi_neff=pg["ci95_neff"][1],
                ac1=pg["ac1"], neff=pg["neff"],
                log_A=f_map["M0_log"]["params"]["A"], log_B=f_map["M0_log"]["params"]["B"],
                BD_alpha=f_map["M1_BD025"]["params"]["alpha"], BD_beta=f_map["M1_BD025"]["params"]["beta"],
                ll_A=f_map["M4_log_lin"]["params"]["A"], ll_C=f_map["M4_log_lin"]["params"]["C"],
                ll_B=f_map["M4_log_lin"]["params"]["B"],
                b_free=f_map["M3_free_pow"]["params"]["b"],
                alpha_free=f_map["M3_free_pow"]["params"]["alpha_eq"],
            ))
    df_fit = pd.DataFrame(fit_rows)
    df_fit.to_csv(f"{OUT}/model_comparison_all_windows.csv", index=False)

    print("\nD1a. High-Re q=1 model comparison — INNER overlap window (y+>=400, Y<=0.30):")
    sub1 = df_fit[(df_fit["window"] == "inner_400_0.30") & (df_fit["q"] == 1)]
    print(sub1[["name", "n", "Y_lo", "Y_hi", "rmse_log", "rmse_P018", "rmse_BD", "rmse_loglin", "rmse_BDlin",
                "gamma_hat", "gamma_ci_lo_neff", "gamma_ci_hi_neff", "best_2p", "best_aicc"]].round(4).to_string(index=False))

    print("\nD1b. High-Re q=1 model comparison — OUTER window (0.30 <= Y <= 0.70, cf. Nagib+2024):")
    sub2 = df_fit[(df_fit["window"] == "outer_0.30_0.70") & (df_fit["q"] == 1)]
    print(sub2[["name", "n", "rmse_log", "rmse_P018", "rmse_BD", "rmse_loglin", "rmse_BDlin",
                "gamma_hat", "gamma_ci_lo_neff", "gamma_ci_hi_neff", "best_2p", "best_aicc"]].round(4).to_string(index=False))

    print("\nD1c. High-Re q=1 model comparison — SMALL-Y window (y+>=400, Y<=0.15):")
    sub3 = df_fit[(df_fit["window"] == "inner_400_0.15") & (df_fit["q"] == 1)]
    print(sub3[["name", "n", "Y_lo", "Y_hi", "rmse_log", "rmse_P018", "rmse_BD", "rmse_loglin",
                "gamma_hat", "gamma_ci_lo_neff", "gamma_ci_hi_neff", "best_2p"]].round(4).to_string(index=False))

    print("\nD1d. High-Re q=1 model comparison — WIDE window (y+>=200, Y<=0.70):")
    sub4 = df_fit[(df_fit["window"] == "wide_200_0.70") & (df_fit["q"] == 1)]
    print(sub4[["name", "n", "rmse_log", "rmse_P018", "rmse_BD", "rmse_loglin", "rmse_BDlin",
                "gamma_hat", "best_2p", "best_aicc", "ll_A", "ll_C", "BD_alpha", "BD_beta"]].round(4).to_string(index=False))

    print("\nD1e. High-order moments q=1..3 (Hoyas 10k) and q=1..5 (Torroja TBL 6500):")
    sub_hq = df_fit[(df_fit["name"].str.contains("Hoyas|TorrojaTBL")) & (df_fit["window"].isin(["inner_400_0.30", "inner_200_0.30", "wide_200_0.70", "outer_0.30_0.70"]))]
    print(sub_hq[["name", "window", "n", "rmse_log", "rmse_P018", "rmse_BD", "rmse_loglin",
                  "gamma_hat", "gamma_ci_lo_neff", "gamma_ci_hi_neff", "best_2p", "best_aicc", "BD_alpha", "log_A"]].round(4).to_string(index=False))

    # --- D2: Window-drift test of gamma_hat(Y_hi) at fixed y+_min=400! ---
    print("\nD2. Window-drift of fitted gamma_hat for top datasets (does gamma_hat -> 0 as Y_hi shrinks?):")
    for nm in ["PiroPipe_12000", "HoyasChan_10k_q1", "HoyasChan_10k_q2", "Superpipe_C9", "MelbTBL_20k"]:
        s = df_fit[(df_fit["name"] == nm) & (df_fit["window"].isin(["inner_400_0.15", "inner_400_0.25", "inner_400_0.30", "mid_400_0.50", "wide_200_0.70", "outer_0.30_0.70"]))]
        if len(s):
            vals = ", ".join(f"{r['window']}: g={r['gamma_hat']:.3f} [{r['gamma_ci_lo_neff']:.2f},{r['gamma_ci_hi_neff']:.2f}]" for _, r in s.iterrows())
            print(f"  {nm:18s}: {vals}")

    # --- D3: Superpipe C7 vs C8 direct experimental noise floor ---
    c7, c8 = pmap["Superpipe_C7"], pmap["Superpipe_C8"]
    m7 = (c7["yp"] >= 200) & (c7["Y"] <= 0.7)
    u8_interp = np.interp(np.log(c7["Y"][m7]), np.log(c8["Y"]), c8["M"])
    exp_diff = c7["M"][m7] - u8_interp
    exp_noise_sigma = float(np.std(exp_diff) / math.sqrt(2.0))
    print(f"\nD3. Superpipe repeat noise floor (Case 7 vs Case 8 at Re_tau~68.3k, y+>=200, Y<=0.7): "
          f"sigma_exp = {exp_noise_sigma:.4f} (relative {100*exp_noise_sigma/np.mean(c7['M'][m7]):.2f}%), "
          f"mean bias = {np.mean(exp_diff):+.4f}")

    # --- D4: Out-of-sample cross-Re_tau prediction! ---
    oos_rows = []
    oos_suites = [
        ("Pipe_DNS", ["PiroPipe_1140", "PiroPipe_2000", "PiroPipe_3000", "PiroPipe_6000"], "PiroPipe_12000"),
        ("Pipe_Superpipe", ["Superpipe_C3", "Superpipe_C4", "Superpipe_C5", "Superpipe_C6"], "Superpipe_C9"),
        ("Chan_DNS", ["PiroChan_1000", "PiroChan_2000", "PiroChan_4000"], "HoyasChan_10k_q1"),
        ("TBL_EXP", ["MelbTBL_6k", "MelbTBL_10k", "MelbTBL_14k"], "MelbTBL_20k"),
    ]
    for sname, train_names, test_name in oos_suites:
        if "Superpipe_C3" not in pmap:
            continue
        for wname, yp_min, Y_max in [("inner_400_0.30", 400, 0.30), ("wide_200_0.70", 200, 0.70), ("inner_400_0.25", 400, 0.25)]:
            Yt, ypt, Mt = [], [], []
            for tn in train_names:
                p = pmap[tn]
                m = (p["yp"] >= yp_min) & (p["Y"] <= Y_max)
                Yt.append(p["Y"][m]); ypt.append(p["yp"][m]); Mt.append(p["M"][m])
            Yt, ypt, Mt = np.concatenate(Yt), np.concatenate(ypt), np.concatenate(Mt)
            pte = pmap[test_name]
            mt = (pte["yp"] >= yp_min) & (pte["Y"] <= Y_max)
            Yte, ypte, Mte = pte["Y"][mt], pte["yp"][mt], pte["M"][mt]
            if len(Yt) < 8 or len(Yte) < 5:
                continue
            row = dict(suite=sname, test=test_name, window=wname, n_train=len(Yt), n_test=len(Yte))
            for mod in ["M0_log", "M1_BD025", "M2_P018", "M3_free_pow", "M4_log_lin", "M5_BD_lin", "M6_log_invyp"]:
                f = fit_model(Yt, ypt, Mt, mod)
                p_par = f["params"]
                if mod == "M0_log":
                    pred = p_par["B"] - p_par["A"] * np.log(Yte)
                elif mod == "M1_BD025":
                    pred = p_par["alpha"] - p_par["beta"] * Yte**0.25
                elif mod == "M2_P018":
                    pred = p_par["alpha"] - p_par["beta"] * Yte**0.18
                elif mod == "M3_free_pow":
                    pred = boxcox_power(Yte, p_par["a"], p_par["b"], p_par["gamma"])
                    row["train_gamma"] = round(p_par["gamma"], 3)
                elif mod == "M4_log_lin":
                    pred = p_par["B"] - p_par["A"] * np.log(Yte) - p_par["C"] * Yte
                elif mod == "M5_BD_lin":
                    pred = p_par["alpha"] - p_par["beta"] * Yte**0.25 - p_par["C"] * Yte
                elif mod == "M6_log_invyp":
                    pred = p_par["B"] - p_par["A"] * np.log(Yte) - p_par["D"] / ypte
                row[f"oos_{mod}"] = float(np.sqrt(np.mean((Mte - pred)**2)))
            oos_rows.append(row)
    df_oos = pd.DataFrame(oos_rows)
    df_oos.to_csv(f"{OUT}/oos_cross_retau.csv", index=False)
    print("\nD4. Out-of-sample cross-Re_tau RMSE (train lower Re_tau -> predict highest Re_tau):")
    print(df_oos.round(4).to_string(index=False))

    # --- D5: Grid & Box-size sensitivity check (Pirozzoli 1140 vs FY, L, LL) ---
    base = piro_pipe["1140"]
    sens_rows = []
    for tag in ["1140_FY", "1140_L", "1140_LL"]:
        d = piro_pipe[tag]
        m = (base["yp"] >= 100) & (base["Y"] <= 0.7)
        uu_i = np.interp(base["Y"][m], d["Y"], d["uu"])
        sens_rows.append(dict(variant=tag, retau=d["retau"],
                              uu_max_diff=float(d["uu"].max() - base["uu"].max()),
                              overlap_rmse=float(np.sqrt(np.mean((uu_i - base["uu"][m])**2))),
                              overlap_max_abs=float(np.max(np.abs(uu_i - base["uu"][m])))))
    # Also Torroja 4200 vs PiroChan 4000 (independent codes, spectral vs FD!)
    tc, pc = torroja_chan["4200"], piro_chan["4000"]
    m_c = (pc["yp"] >= 200) & (pc["Y"] <= 0.7)
    uu_tc = np.interp(pc["Y"][m_c], tc["Y"], tc["uu"])
    sens_rows.append(dict(variant="Torroja4200_vs_Piro4107", retau=tc["retau"],
                          uu_max_diff=float(tc["uu"].max() - pc["uu"].max()),
                          overlap_rmse=float(np.sqrt(np.mean((uu_tc - pc["uu"][m_c])**2))),
                          overlap_max_abs=float(np.max(np.abs(uu_tc - pc["uu"][m_c])))))
    df_sens = pd.DataFrame(sens_rows)
    df_sens.to_csv(f"{OUT}/dns_sensitivity.csv", index=False)
    print("\nD5. DNS grid/box/code sensitivity (error floor for DNS profiles):")
    print(df_sens.round(5).to_string(index=False))

    # --- D6: Inner peak u_max^2(Re_tau) scaling across all 3 geometries ---
    peak_rows = []
    for tag in ["500", "1140", "2000", "3000", "6000", "12000"]:
        d = piro_pipe[tag]
        peak_rows.append(dict(geom="pipe", src="DNS", name=d["name"], retau=d["retau"], uu_max=float(d["uu"].max())))
    for tag in ["180", "550", "1000", "2000", "4000"]:
        d = piro_chan[tag]
        peak_rows.append(dict(geom="channel", src="DNS", name=d["name"], retau=d["retau"], uu_max=float(d["uu"].max())))
    peak_rows.append(dict(geom="channel", src="DNS", name="HoyasChan_10k", retau=hoyas["retau"], uu_max=float((hoyas["P"][:, 3]**2).max())))
    for c in melb_tbl:
        peak_rows.append(dict(geom="tbl", src="EXP", name=c["name"], retau=c["retau"], uu_max=float(c["uu"].max())))
    for rt in [4000, 5000, 6000, 6500]:
        d = torroja_tbl[rt]
        peak_rows.append(dict(geom="tbl", src="DNS", name=d["name"], retau=d["retau"], uu_max=float(d["uu"].max())))
    df_pk = pd.DataFrame(peak_rows)
    df_pk.to_csv(f"{OUT}/inner_peaks.csv", index=False)
    print("\nD6. Inner-peak <u'^2>_max(Re_tau) fits (log vs Re_tau^-0.25 vs Re_tau^-0.18 vs free alpha):")
    for geom in ["pipe", "channel", "tbl"]:
        s = df_pk[df_pk["geom"] == geom].sort_values("retau")
        R = s["retau"].values; Um = s["uu_max"].values
        X_log = np.column_stack([np.ones(len(R)), np.log(R)])
        bl, *_ = np.linalg.lstsq(X_log, Um, rcond=None)
        rm_log = float(np.sqrt(np.mean((Um - X_log @ bl)**2)))
        X_25 = np.column_stack([np.ones(len(R)), -R**(-0.25)])
        b25, *_ = np.linalg.lstsq(X_25, Um, rcond=None)
        rm_25 = float(np.sqrt(np.mean((Um - X_25 @ b25)**2)))
        X_18 = np.column_stack([np.ones(len(R)), -R**(-0.18)])
        b18, *_ = np.linalg.lstsq(X_18, Um, rcond=None)
        rm_18 = float(np.sqrt(np.mean((Um - X_18 @ b18)**2)))
        # free alpha via boxcox on 1/R
        f_fr = fit_model(1.0 / R, R, Um, "M3_free_pow")
        print(f"  {geom:8s} (n={len(R)}, Re_tau={R.min():.0f}..{R.max():.0f}): "
              f"log RMSE={rm_log:.4f} (slope={bl[1]:.3f}) | "
              f"BD(0.25) RMSE={rm_25:.4f} (A={b25[0]:.2f},B={b25[1]:.2f}) | "
              f"P(0.18) RMSE={rm_18:.4f} (A={b18[0]:.2f},B={b18[1]:.2f}) | "
              f"free g={f_fr['params']['gamma']:.3f} RMSE={f_fr['rmse']:.4f}")

    # Save JSON summary of key scalar checks
    with open(f"{OUT}/part_cd_summary.json", "w") as f:
        json.dump(dict(superpipe_c7_c8_sigma_exp=exp_noise_sigma), f, indent=2)


if __name__ == "__main__":
    piro_pipe = {t: load_piro_pipe(t) for t in ["500", "1140", "2000", "3000", "6000", "12000", "1140_FY", "1140_L", "1140_LL"]}
    piro_chan = {t: load_piro_chan(t) for t in ["180", "550", "1000", "2000", "4000"]}
    torroja_chan = {t: load_torroja_chan(t) for t in ["180", "550", "950", "2000", "4200"]}
    hoyas = load_hoyas_10k()
    superpipe = load_superpipe()
    melb_tbl = load_melb_tbl()
    torroja_tbl = {rt: load_torroja_tbl(rt) for rt in [4000, 5000, 6000, 6500]}
    torroja_pdfs = {rt: load_torroja_tbl_pdf(rt) for rt in [4000, 5000, 6500]}

    # Add Superpipe C3..C9 into pmap implicitly via run_part_cd
    df_h, Mq_tbl, dp_6500 = run_part_a(piro_pipe, piro_chan, hoyas, torroja_pdfs)
    run_part_b()
    run_part_cd(piro_pipe, piro_chan, torroja_chan, hoyas, df_h, superpipe, melb_tbl, torroja_tbl, Mq_tbl, dp_6500)
    print("\nALL DONE ->", OUT)
