#!/usr/bin/env python3
"""
Unified reproducible analysis & plotting script for PC-003924:
  - Section 1: Rigorous statistical reanalysis of Scalliet et al. (2022) 2D chord-length dataset
               (individual-T curvature, AICc/BIC, window-cutoff sweep, Boolean de-merging,
               leave-one-temperature-out CV, A(T) scaling anomaly vs Eq. (30) of 2603.05209,
               and panel (c) P(ell,t) calibration + comparison to HB 2024 z(T)).
  - Section 2: 2D Thermal Tensorial & Scalar Elastoplastic Model sweep (L=32, 64; T=0.050..0.014)
               testing Eq. (8) of 2305.00219 directly against chord length <ell>, de-merged <ell>,
               <ell | ell>=2>, exp-tail ell_exp, and Gavazzoni <l^3>/<l^2>, plus alpha_bp, gamma, E_c.
  - Section 3: Our 2D polydisperse soft-particle swap-MC + physical MD (N=2000, 4000;
               T=0.150, 0.125, 0.115, 0.110, 0.105) testing multi-grid cell size a=0.5,1.0,2.0,
               threshold 0.5 vs 0.7, finite-size convergence, and compact vs fractal P(1).
  - Generates 4 publication-grade figures in figures/ and data/results_summary.json.
"""
import json, math, os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import special
from scipy.optimize import least_squares, minimize

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
FIGS = os.path.join(BASE, "figures")
os.makedirs(FIGS, exist_ok=True)


def aicc(rss, n, k):
    if n <= k + 1:
        return float("inf")
    return float(n * math.log(max(rss, 1e-18) / n) + 2 * k + 2 * k * (k + 1) / (n - k - 1))


def bic(rss, n, k):
    return float(n * math.log(max(rss, 1e-18) / n) + k * math.log(n))


def M_bool_x(x, beta=0.6):
    eta = np.maximum(np.asarray(x, dtype=float)**beta, 1e-12)
    return (np.exp(eta) - 1.0) / eta


def M_bool_phi(phi):
    p = np.clip(np.asarray(phi, dtype=float), 1e-9, 1.0 - 1e-9)
    return p / ((1.0 - p) * (-np.log(1.0 - p)))


def _durbin_watson(resid):
    r = np.asarray(resid, dtype=float)
    denom = float(np.sum(r * r))
    if len(r) < 2 or denom <= 1e-18:
        return float("nan")
    return float(np.sum(np.diff(r) ** 2) / denom)


def _fit_free_offset_pl(x, y):
    """Global-optimum log-residual fit for 3-parameter offset power law y = a + c * x^b (a >= 0)."""
    lx, ly = np.log(x), np.log(y)
    ymin = float(np.min(y))
    n = len(x)
    best_rss, best_p = 1e30, None
    b_grid = np.concatenate([np.geomspace(0.01, 0.2, 10), np.linspace(0.22, 2.0, 22), np.linspace(2.2, 4.5, 6)])
    for b in b_grid:
        xb = x ** b
        ac, _, _, _ = np.linalg.lstsq(np.vstack([np.ones(n), xb]).T, y, rcond=None)
        a_init = max(0.0, float(ac[0]))
        c_init = max(float(ac[1]), 1e-12)
        pred = a_init + c_init * xb
        if np.all(pred > 1e-12):
            rss = float(np.sum((ly - np.log(pred)) ** 2))
            if rss < best_rss:
                best_rss, best_p = rss, [a_init, math.log(c_init), float(b)]
    starts = [best_p] if best_p is not None else []
    for a0 in [0.0, 0.7 * ymin, 0.95 * ymin, ymin]:
        rem = np.maximum(y - min(a0, 0.97 * ymin), 1e-4)
        b0 = float(np.clip(np.polyfit(lx, np.log(rem), 1)[0], 0.02, 3.5))
        starts.append([a0, float(np.mean(np.log(rem) - b0 * lx)), b0])
    hi_a = max(2.0 * ymin, 1e-3)
    for st in starts:
        st_c = [float(np.clip(st[0], 1e-9, hi_a - 1e-9)),
                float(np.clip(st[1], -29.0, 29.0)),
                float(np.clip(st[2], 0.005, 5.9))]
        def resid(p):
            pred = p[0] + np.exp(p[1] + p[2] * lx)
            return np.full(n, 1e4) if np.any(pred <= 1e-12) else (ly - np.log(pred))
        res = least_squares(resid, st_c, bounds=([0.0, -30.0, 0.002], [hi_a, 30.0, 6.0]),
                            ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=4000)
        rss = float(np.sum(res.fun ** 2))
        if rss < best_rss:
            best_rss, best_p = rss, res.x.tolist()
    a_opt, lc_opt, b_opt = best_p
    r_opt = ly - np.log(np.maximum(a_opt + np.exp(lc_opt + b_opt * lx), 1e-12))
    return {
        "a": float(a_opt), "c": float(math.exp(lc_opt)), "b": float(b_opt), "z": float(1.0 / b_opt),
        "rss": float(best_rss), "rms": math.sqrt(best_rss / n),
        "bic": bic(best_rss, n, 3), "aicc": aicc(best_rss, n, 3), "dw": _durbin_watson(r_opt),
    }


def _fit_free_offset_epm(x, y):
    """Global-optimum log-residual fit for 3-parameter offset inverse-log y = a + C * [ln(1/x)]^(-nu) (a >= 0)."""
    ly, u = np.log(y), -np.log(x)
    lu = np.log(u)
    ymin = float(np.min(y))
    n = len(x)
    best_rss, best_p = 1e30, None
    nu_grid = np.concatenate([np.linspace(0.05, 3.0, 30), np.linspace(3.2, 10.0, 10)])
    for nu in nu_grid:
        ub = u ** (-nu)
        ac, _, _, _ = np.linalg.lstsq(np.vstack([np.ones(n), ub]).T, y, rcond=None)
        a_init = max(0.0, float(ac[0]))
        c_init = max(float(ac[1]), 1e-12)
        pred = a_init + c_init * ub
        if np.all(pred > 1e-12):
            rss = float(np.sum((ly - np.log(pred)) ** 2))
            if rss < best_rss:
                best_rss, best_p = rss, [a_init, math.log(c_init), float(nu)]
    starts = [best_p] if best_p is not None else []
    for a0 in [0.0, 0.7 * ymin, 0.95 * ymin, ymin]:
        rem = np.maximum(y - min(a0, 0.97 * ymin), 1e-4)
        nu0 = float(np.clip(-np.polyfit(lu, np.log(rem), 1)[0], 0.05, 10.0))
        starts.append([a0, float(np.mean(np.log(rem) + nu0 * lu)), nu0])
    hi_a = max(2.0 * ymin, 1e-3)
    for st in starts:
        st_c = [float(np.clip(st[0], 1e-9, hi_a - 1e-9)),
                float(np.clip(st[1], -29.0, 29.0)),
                float(np.clip(st[2], 0.01, 24.9))]
        def resid(p):
            pred = p[0] + np.exp(p[1] - p[2] * lu)
            return np.full(n, 1e4) if np.any(pred <= 1e-12) else (ly - np.log(pred))
        res = least_squares(resid, st_c, bounds=([0.0, -30.0, 0.005], [hi_a, 30.0, 25.0]),
                            ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=4000)
        rss = float(np.sum(res.fun ** 2))
        if rss < best_rss:
            best_rss, best_p = rss, res.x.tolist()
    a_opt, lc_opt, nu_opt = best_p
    r_opt = ly - np.log(np.maximum(a_opt + np.exp(lc_opt - nu_opt * lu), 1e-12))
    return {
        "a": float(a_opt), "C": float(math.exp(lc_opt)), "nu": float(nu_opt),
        "rss": float(best_rss), "rms": math.sqrt(best_rss / n),
        "bic": bic(best_rss, n, 3), "aicc": aicc(best_rss, n, 3), "dw": _durbin_watson(r_opt),
    }


def _fit_offset_free_increments(x, y, step=2):
    """Unbiased non-overlapping relative-increment comparison eliminating any additive offset a
    identically and reducing serial correlation:
      PL increment (k=2):  dy_j = c * (x_{j+s}^b - x_j^b)
      EPM increment (k=2): dy_j = C * (u_{j+s}^(-nu) - u_j^(-nu))
    weighted by 2/(y_{j+s} + y_j) to match constant relative error."""
    idx = np.arange(0, len(x) - step, step)
    x1, x2 = x[idx], x[idx + step]
    y1, y2 = y[idx], y[idx + step]
    dy = y2 - y1
    w = 2.0 / (y1 + y2)
    u1, u2 = -np.log(x1), -np.log(x2)
    n_inc = len(dy)
    best_pl = (1e30, 1e-6, 0.5)
    for b in np.linspace(0.05, 2.5, 120):
        f = x2 ** b - x1 ** b
        wf = w * f
        c = float(np.dot(wf, w * dy) / max(np.dot(wf, wf), 1e-30))
        if c > 0:
            rss = float(np.sum((w * (dy - c * f)) ** 2))
            if rss < best_pl[0]:
                best_pl = (rss, c, float(b))
    sol_pl = least_squares(
        lambda p: w * (dy - math.exp(p[0]) * (x2 ** p[1] - x1 ** p[1])),
        [math.log(max(best_pl[1], 1e-12)), best_pl[2]],
        bounds=([-30.0, 0.01], [30.0, 5.0]), ftol=1e-12, xtol=1e-12,
    )
    rss_pl = float(np.sum(sol_pl.fun ** 2))
    best_epm = (1e30, 1e-6, 1.0)
    for nu in np.linspace(0.05, 4.0, 160):
        f = u2 ** (-nu) - u1 ** (-nu)
        wf = w * f
        C = float(np.dot(wf, w * dy) / max(np.dot(wf, wf), 1e-30))
        if C > 0:
            rss = float(np.sum((w * (dy - C * f)) ** 2))
            if rss < best_epm[0]:
                best_epm = (rss, C, float(nu))
    sol_epm = least_squares(
        lambda p: w * (dy - math.exp(p[0]) * (u2 ** (-p[1]) - u1 ** (-p[1]))),
        [math.log(max(best_epm[1], 1e-12)), best_epm[2]],
        bounds=([-30.0, 0.01], [30.0, 6.0]), ftol=1e-12, xtol=1e-12,
    )
    rss_epm = float(np.sum(sol_epm.fun ** 2))
    return {
        "n": int(n_inc), "b_pl": float(sol_pl.x[1]), "rms_pl": math.sqrt(rss_pl / n_inc),
        "dw_pl": _durbin_watson(sol_pl.fun),
        "nu_epm": float(sol_epm.x[1]), "rms_epm": math.sqrt(rss_epm / n_inc),
        "dw_epm": _durbin_watson(sol_epm.fun),
        "dbic_pl_minus_epm": float(n_inc * math.log(max(rss_pl, 1e-30) / max(rss_epm, 1e-30))),
    }


def fit_curve_models(x, y, a_floor=1.0, nu_ref=0.9):
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (x < 0.8) & (y > 0)
    x, y = x[m], y[m]
    n = len(x)
    if n < 5:
        return None
    lx, ly, u = np.log(x), np.log(y), -np.log(x)
    sc = lx - lx.mean()
    u0 = float(-lx.mean())
    dec = float(np.ptp(lx) / math.log(10.0))
    # Curvature
    p2 = np.polyfit(sc, ly, 2)
    rss2 = float(np.sum((ly - np.polyval(p2, sc))**2))
    X = np.vstack([sc**2, sc, np.ones(n)]).T
    se2 = float(math.sqrt(max((rss2 / max(n - 3, 1)) * np.linalg.inv(X.T @ X)[0, 0], 0.0)))
    # PL (k=2)
    b, a = np.polyfit(lx, ly, 1)
    rss_pl = float(np.sum((ly - (a + b * lx))**2))
    # EPM fixed nu=0.9 (k=1) and nu=1.0 (k=1)
    a09 = float(np.mean(ly + nu_ref * np.log(u)))
    rss_e09 = float(np.sum((ly - (a09 - nu_ref * np.log(u)))**2))
    a10 = float(np.mean(ly + np.log(u)))
    rss_e10 = float(np.sum((ly - (a10 - np.log(u)))**2))
    # EPM free nu (k=2)
    sl, af = np.polyfit(np.log(u), ly, 1)
    res_ef = ly - (af + sl * np.log(u))
    rss_ef = float(np.sum(res_ef**2))
    bic_ef = bic(rss_ef, n, 2)
    aicc_ef = aicc(rss_ef, n, 2)
    # HB log (k=2)
    bh, ah = np.polyfit(lx, y, 1)
    rss_hb = float(np.sum((ly - np.log(np.maximum(ah + bh * lx, 1e-6)))**2))
    # PL + a_floor (k=2)
    if a_floor > 0:
        sp = least_squares(lambda p: ly - np.log(a_floor + np.exp(p[0] + p[1] * lx)),
                           [0.0, 0.3], bounds=([-15, 0.005], [15, 4.0]))
        rss_pla = float(np.sum(sp.fun**2))
        z_pla = float(1.0 / sp.x[1])
    else:
        rss_pla, z_pla = float("nan"), float("nan")
    # Free-offset PL a + c*x^b (k=3) and free-offset EPM a + C*[ln(1/x)]^(-nu) (k=3)
    pl3 = _fit_free_offset_pl(x, y)
    epm3 = _fit_free_offset_epm(x, y)
    return {
        "n": int(n), "dec": dec, "u0": u0, "y_min": float(y.min()), "y_max": float(y.max()),
        "c2": float(p2[0]), "se_c2": se2, "t_c2": float(p2[0] / se2) if se2 > 0 else 0.0,
        "c2_epm09": float(0.9 / (2 * u0 * u0)), "c2_epm10": float(1.0 / (2 * u0 * u0)),
        "z_pl": float(1.0 / b), "rms_pl": math.sqrt(rss_pl / n), "bic_pl": bic(rss_pl, n, 2), "aicc_pl": aicc(rss_pl, n, 2),
        "rms_e09": math.sqrt(rss_e09 / n), "bic_e09": bic(rss_e09, n, 1), "aicc_e09": aicc(rss_e09, n, 1),
        "rms_e10": math.sqrt(rss_e10 / n), "bic_e10": bic(rss_e10, n, 1), "aicc_e10": aicc(rss_e10, n, 1),
        "nu_epm": float(-sl), "C_epm": float(math.exp(af)), "rms_ef": math.sqrt(rss_ef / n), "bic_ef": bic_ef, "aicc_ef": aicc_ef,
        "dw_ef": _durbin_watson(res_ef),
        "rms_hb": math.sqrt(rss_hb / n), "bic_hb": bic(rss_hb, n, 2),
        "z_pla": z_pla, "rms_pla": math.sqrt(rss_pla / n) if np.isfinite(rss_pla) else float("nan"),
        "bic_pla": bic(rss_pla, n, 2) if np.isfinite(rss_pla) else float("nan"),
        "aicc_pla": aicc(rss_pla, n, 2) if np.isfinite(rss_pla) else float("nan"),
        "pl3_a": pl3["a"], "pl3_c": pl3["c"], "pl3_b": pl3["b"], "pl3_z": pl3["z"],
        "rms_pl3": pl3["rms"], "bic_pl3": pl3["bic"], "aicc_pl3": pl3["aicc"], "dw_pl3": pl3["dw"],
        "epm3_a": epm3["a"], "epm3_C": epm3["C"], "epm3_nu": epm3["nu"],
        "rms_epm3": epm3["rms"], "bic_epm3": epm3["bic"], "aicc_epm3": epm3["aicc"], "dw_epm3": epm3["dw"],
        "dbic_pl3_minus_ef": float(pl3["bic"] - bic_ef),
        "daicc_pl3_minus_ef": float(pl3["aicc"] - aicc_ef),
        "dbic_pl3_minus_epm3": float(pl3["bic"] - epm3["bic"]),
        "C_nu1": float(math.exp(a10)), "C_nu09": float(math.exp(a09)),
    }


def analyze_published():
    d = json.load(open(os.path.join(DATA, "published_scalliet2022.json")))
    hb = json.load(open(os.path.join(DATA, "hb2024_z2d.json")))
    Ts = [0.15, 0.125, 0.11, 0.095, 0.0853, 0.0775]
    curves = {T: (np.array(d["fig18"]["chord_mean"][str(T)])[:, 0],
                  np.array(d["fig18"]["chord_mean"][str(T)])[:, 1]) for T in Ts}

    # 1. Arrhenius check of 2D tau_alpha(T)
    invT_all = np.array([r[1] for r in d["fig2b_data"] + d["fig2b_tts"]])
    lr_all = np.array([r[2] for r in d["fig2b_data"] + d["fig2b_tts"]])
    ml = invT_all >= 8.3
    sl_a, ic_a = np.polyfit(invT_all[ml], lr_all[ml], 1)

    # 2. Individual-T fits (raw & Boolean de-merged; x<=0.20 keeps T=0.15 with n=5)
    indiv_raw, indiv_dm = {}, {}
    for T in Ts:
        x, y = curves[T]
        m = (x <= 0.20) & (y >= 1.15)
        if m.sum() >= 5:
            indiv_raw[str(T)] = fit_curve_models(x[m], y[m], a_floor=1.0)
            indiv_dm[str(T)] = fit_curve_models(x[m], y[m] / M_bool_x(x[m]), a_floor=1.0)

    # 3. T=0.095 window-cutoff sweep
    x95, y95 = curves[0.095]
    sweep95 = []
    for xmax in [0.16, 0.08, 0.04, 0.02, 0.01, 0.005, 0.002]:
        m = x95 <= xmax
        if m.sum() < 6:
            continue
        r = fit_curve_models(x95[m], y95[m], a_floor=1.0)
        r["xmax"] = xmax
        r["M_bool_max"] = float(M_bool_x(xmax))
        sweep95.append(r)

    # 4. Panel (c) calibration
    tau_cb_095 = float(1e7 / x95[-1])
    calib95 = []
    for t, lbl in [(2.4e5, "t=2.4e5"), (2.4e6, "t=2.4e6"), (1e7, "t=1e7")]:
        pts = np.array(d["fig18"]["chord_dist_T0095"][lbl])
        ml_c = float(np.sum(pts[:, 0] * pts[:, 1]) / np.sum(pts[:, 1]))
        xx = t / tau_cb_095
        yl_d = float(np.exp(np.interp(np.log(xx), np.log(x95), np.log(y95))))
        mc = pts[:, 0] >= 2.5
        sl_e, _ = np.polyfit(pts[mc, 0], np.log(pts[mc, 1]), 1)
        calib95.append({"label": lbl, "t": t, "x": xx, "mean_c": ml_c, "mean_d": yl_d, "P1": float(pts[0, 1]), "ell_exp": float(-1.0 / sl_e)})

    # 5. Joint multi-T comparison (T <= 0.11, x <= 0.16, ell >= 1.15)
    Ts4 = [0.11, 0.095, 0.0853, 0.0775]
    aT, ax, ay, at = [], [], [], []
    for T in Ts4:
        x, y = curves[T]
        m = (x <= 0.16) & (y >= 1.15)
        tau = d["tau_alpha_2d"][str(T)]["tau_alpha"]
        aT.extend([T] * m.sum()); ax.extend(x[m]); ay.extend(y[m]); at.extend(x[m] * tau)
    aT, ax, ay, at = map(np.array, (aT, ax, ay, at))
    aly, au = np.log(ay), -np.log(ax)
    N = len(ay)

    def idx_T(arr):
        return np.array([Ts4.index(v) for v in arr])
    ti = idx_T(aT)

    joint = {}
    p0 = float(np.mean(aly + 0.9 * np.log(aT * au)))
    rss = float(np.sum((aly - (p0 - 0.9 * np.log(aT * au)))**2))
    joint["J1_fix_c0_Tu_m09"] = {"k": 1, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 1), "aicc": aicc(rss, N, 1), "c0": math.exp(p0)}

    s = least_squares(lambda p: aly - (p[0] - p[1] * np.log(aT * au)), [0, 0.9])
    rss = float(np.sum(s.fun**2))
    joint["J1_c0_Tu_mnu"] = {"k": 2, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 2), "aicc": aicc(rss, N, 2), "c0": math.exp(s.x[0]), "nu": float(s.x[1])}

    s = least_squares(lambda p: aly - (p[0] - p[1] * np.log(aT) - p[2] * np.log(au)), [0, 1.9, 1.0])
    rss = float(np.sum(s.fun**2))
    joint["J2_c0_Tma_umnu"] = {"k": 3, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 3), "aicc": aicc(rss, N, 3), "c0": math.exp(s.x[0]), "alpha_T": float(s.x[1]), "nu": float(s.x[2])}

    s = least_squares(lambda p: aly - (p[ti] - 0.9 * np.log(au)), [1, 1, 1, 1])
    rss = float(np.sum(s.fun**2))
    joint["J3c_CT_um09"] = {"k": 4, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 4), "aicc": aicc(rss, N, 4), "C_T": [float(math.exp(v)) for v in s.x]}

    s = least_squares(lambda p: aly - (p[ti] - p[4] * np.log(au)), [1, 1, 1, 1, 1.0])
    rss = float(np.sum(s.fun**2))
    joint["J3d_CT_umnu"] = {"k": 5, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 5), "aicc": aicc(rss, N, 5), "nu": float(s.x[4]), "C_T": [float(math.exp(v)) for v in s.x[:4]]}

    s = least_squares(lambda p: aly - (p[ti] + p[4 + ti] * np.log(ax)), [1, 1, 1, 1, 0.2, 0.2, 0.2, 0.2])
    rss = float(np.sum(s.fun**2))
    joint["J3e_cT_xzT"] = {"k": 8, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 8), "aicc": aicc(rss, N, 8), "z_T": [float(1.0 / v) for v in s.x[4:]]}

    s = least_squares(lambda p: aly - (p[ti] + (aT / p[4]) * np.log(at)), [0, 0, 0, 0, 0.5])
    rss = float(np.sum(s.fun**2))
    joint["J3b_cT_tTA"] = {"k": 5, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 5), "aicc": aicc(rss, N, 5), "A": float(s.x[4])}

    s = least_squares(lambda p: aly - np.log(1.0 + np.exp(p[0] + (aT / p[1]) * (np.log(at) - p[2]))), [-1, 0.22, -8])
    rss = float(np.sum(s.fun**2))
    joint["J6_1p_c0_tt0_TA"] = {"k": 3, "rms": math.sqrt(rss / N), "bic": bic(rss, N, 3), "aicc": aicc(rss, N, 3), "c0": float(math.exp(s.x[0])), "A": float(s.x[1]), "ln_t0": float(s.x[2])}

    # Also test all 6 T joint collapse + leave-one-T-out CV (global k<=3 models!)
    aT6, ax6, ay6, at6 = [], [], [], []
    for T in Ts:
        x, y = curves[T]
        m = (x <= 0.16)
        tau = d["tau_alpha_2d"][str(T)]["tau_alpha"]
        aT6.extend([T] * m.sum()); ax6.extend(x[m]); ay6.extend(y[m]); at6.extend(x[m] * tau)
    aT6, ax6, ay6, at6 = map(np.array, (aT6, ax6, ay6, at6))
    aly6, au6 = np.log(ay6), -np.log(ax6)
    loto = {"J1_Tu_mnu": [], "J2_Tma_umnu": [], "J6_1p_PL_TA": []}
    for Th in Ts:
        tr, te = (aT6 != Th), (aT6 == Th)
        s1 = least_squares(lambda p: aly6[tr] - (p[0] - p[1] * np.log(aT6[tr] * au6[tr])), [0, 0.9])
        loto["J1_Tu_mnu"].append(float(np.mean((aly6[te] - (s1.x[0] - s1.x[1] * np.log(aT6[te] * au6[te])))**2)))
        s2 = least_squares(lambda p: aly6[tr] - (p[0] - p[1] * np.log(aT6[tr]) - p[2] * np.log(au6[tr])), [0, 1.9, 1.0])
        loto["J2_Tma_umnu"].append(float(np.mean((aly6[te] - (s2.x[0] - s2.x[1] * np.log(aT6[te]) - s2.x[2] * np.log(au6[te])))**2)))
        s6 = least_squares(lambda p: aly6[tr] - np.log(1.0 + np.exp(p[0] + (aT6[tr] / p[1]) * (np.log(at6[tr]) - p[2]))), [-1, 0.22, -8])
        loto["J6_1p_PL_TA"].append(float(np.mean((aly6[te] - np.log(1.0 + np.exp(s6.x[0] + (aT6[te] / s6.x[1]) * (np.log(at6[te]) - s6.x[2]))))**2)))
    loto_rms = {k: float(math.sqrt(np.mean(v))) for k, v in loto.items()}

    # 6. A(T) anomaly check from Tahaei 2023 caption & our C_T(nu=1) fit
    A_paper = {0.15: 0.6, 0.125: 0.7, 0.11: 0.9, 0.095: 1.1, 0.0853: 1.2, 0.0775: 1.3}
    # Also update fig1/fig2 lookup safely and notice EPM pers-field tau=2.00 -> Reg II/III boundary!
    Ts_ct = [T for T in Ts if str(T) in indiv_raw and indiv_raw[str(T)] is not None]
    CTs = [indiv_raw[str(T)]["C_nu1"] for T in Ts_ct]
    alpha_all6 = float(-np.polyfit(np.log(Ts_ct), np.log(CTs), 1)[0])
    CT_low = [indiv_raw[str(T)]["C_nu1"] for T in Ts[2:] if str(T) in indiv_raw]
    Ts_low = [T for T in Ts[2:] if str(T) in indiv_raw]
    alpha_low4 = float(-np.polyfit(np.log(Ts_low), np.log(CT_low), 1)[0])
    CT09 = [indiv_raw[str(T)]["C_nu09"] for T in Ts_low]
    alpha09_low4 = float(-np.polyfit(np.log(Ts_low), np.log(CT09), 1)[0])
    # Check bootstrap CI on alpha_low4 and nu in J3d (i.i.d. and stratified within-T block bootstrap b=4)
    rng = np.random.default_rng(42)
    boot_nu = []
    for _ in range(400):
        idx = rng.integers(0, N, size=N)
        ti_b = ti[idx]
        if len(set(ti_b)) < 4:
            continue
        sb = least_squares(lambda p: aly[idx] - (p[ti_b] - p[4] * np.log(au[idx])), [1, 1, 1, 1, 1.0])
        boot_nu.append(float(sb.x[4]))
    nu_j3d_ci = [float(np.percentile(boot_nu, 2.5)), float(np.percentile(boot_nu, 97.5))]

    # Stratified within-T block bootstrap (b=4, 1000 reps)
    by_t_blocks = []
    off_b = 0
    for ti_idx, T in enumerate(Ts4):
        x_t, y_t = curves[T]
        m_t = (x_t <= 0.16) & (y_t >= 1.15)
        nt = int(m_t.sum())
        blks = [list(range(off_b + i, off_b + min(i + 4, nt))) for i in range(0, nt, 4)]
        by_t_blocks.append(blks)
        off_b += nt
    rng_bb = np.random.default_rng(42)
    bboot_nu = []
    for _ in range(1000):
        idxs = []
        for ti_idx in range(4):
            blks = by_t_blocks[ti_idx]
            chosen = rng_bb.integers(0, len(blks), size=len(blks))
            for c_i in chosen:
                idxs.extend(blks[c_i])
        idxs = np.array(idxs)
        ti_b = ti[idxs]
        sb = least_squares(lambda p: aly[idxs] - (p[ti_b] - p[4] * np.log(au[idxs])), [1, 1, 1, 1, 1.0])
        bboot_nu.append(float(sb.x[4]))
    nu_j3d_blockboot_ci = [float(np.percentile(bboot_nu, 2.5)), float(np.percentile(bboot_nu, 97.5))]

    # 7. Autocorrelation & tau_CB calibration robustness for T=0.095
    lx95, ly95, u95 = np.log(x95), np.log(y95), -np.log(x95)
    sc95 = lx95 - lx95.mean()
    n95 = len(x95)
    X95 = np.vstack([sc95**2, sc95, np.ones(n95)]).T
    beta95 = np.linalg.lstsq(X95, ly95, rcond=None)[0]
    res95 = ly95 - X95 @ beta95
    c2_95 = float(beta95[0])
    XtX_inv95 = np.linalg.inv(X95.T @ X95)
    se_ols95 = float(math.sqrt((np.sum(res95**2) / (n95 - 3)) * XtX_inv95[0, 0]))
    dw_c2_95 = float(np.sum(np.diff(res95)**2) / np.sum(res95**2))
    lag1_c2_95 = float(np.corrcoef(res95[:-1], res95[1:])[0, 1])

    nw_t_raw, nw_t_dof = {}, {}
    for L_nw in [2, 3, 4, 5, 6, 8]:
        S_nw = np.zeros((3, 3))
        for i_nw in range(n95):
            S_nw += (res95[i_nw]**2) * np.outer(X95[i_nw], X95[i_nw])
        for l_nw in range(1, L_nw + 1):
            w_nw = 1.0 - l_nw / (L_nw + 1.0)
            for i_nw in range(l_nw, n95):
                S_nw += w_nw * res95[i_nw] * res95[i_nw - l_nw] * (
                    np.outer(X95[i_nw], X95[i_nw - l_nw]) + np.outer(X95[i_nw - l_nw], X95[i_nw])
                )
        cov_raw = XtX_inv95 @ S_nw @ XtX_inv95
        cov_dof = cov_raw * (n95 / (n95 - 3))
        nw_t_raw[str(L_nw)] = float(c2_95 / math.sqrt(cov_raw[0, 0]))
        nw_t_dof[str(L_nw)] = float(c2_95 / math.sqrt(cov_dof[0, 0]))

    bjk_floor, bjk_ceil = {}, {}
    for b_jk in [3, 5, 7]:
        K_fl = n95 // b_jk
        vals_fl = []
        for k_i in range(K_fl):
            keep = [i_k for i_k in range(n95) if not (k_i * b_jk <= i_k < (k_i + 1) * b_jk)]
            xk = lx95[keep] - lx95[keep].mean()
            vals_fl.append(float(np.polyfit(xk, ly95[keep], 2)[0]))
        vals_fl = np.array(vals_fl)
        se_fl = math.sqrt((K_fl - 1) / K_fl * np.sum((vals_fl - vals_fl.mean())**2))
        bjk_floor[str(b_jk)] = {"K": int(K_fl), "se": float(se_fl), "t": float(c2_95 / se_fl)}

        blks_ce = [list(range(i_k, min(i_k + b_jk, n95))) for i_k in range(0, n95, b_jk)]
        K_ce = len(blks_ce)
        vals_ce = []
        for k_i in range(K_ce):
            keep = [i_k for i_k in range(n95) if i_k not in blks_ce[k_i]]
            xk = lx95[keep] - lx95[keep].mean()
            vals_ce.append(float(np.polyfit(xk, ly95[keep], 2)[0]))
        vals_ce = np.array(vals_ce)
        se_ce = math.sqrt((K_ce - 1) / K_ce * np.sum((vals_ce - vals_ce.mean())**2))
        bjk_ceil[str(b_jk)] = {"K": int(K_ce), "se": float(se_ce), "t": float(c2_95 / se_ce)}

    idx_sub3 = np.arange(0, n95, 3)
    sc_sub3 = lx95[idx_sub3] - lx95[idx_sub3].mean()
    X_sub3 = np.vstack([sc_sub3**2, sc_sub3, np.ones(len(idx_sub3))]).T
    b_sub3 = np.linalg.lstsq(X_sub3, ly95[idx_sub3], rcond=None)[0]
    r_sub3 = ly95[idx_sub3] - X_sub3 @ b_sub3
    se_sub3 = float(math.sqrt((np.sum(r_sub3**2) / (len(idx_sub3) - 3)) * np.linalg.inv(X_sub3.T @ X_sub3)[0, 0]))
    dw_sub3 = float(np.sum(np.diff(r_sub3)**2) / np.sum(r_sub3**2))

    a10_95 = float(np.mean(ly95 + np.log(u95)))
    res_e10_95 = ly95 - (a10_95 - np.log(u95))
    r1_e10_95 = float(np.corrcoef(res_e10_95[:-1], res_e10_95[1:])[0, 1])
    dw_e10_95 = float(np.sum(np.diff(res_e10_95)**2) / np.sum(res_e10_95**2))
    neff_e10_95 = float(n95 * (1.0 - r1_e10_95) / (1.0 + r1_e10_95))

    sp_95 = least_squares(lambda p: ly95 - np.log(1.0 + np.exp(p[0] + p[1] * lx95)), [0.0, 0.3], bounds=([-15, 0.005], [15, 4.0]))
    res_pl1_95 = sp_95.fun
    r1_pl1_95 = float(np.corrcoef(res_pl1_95[:-1], res_pl1_95[1:])[0, 1])
    dw_pl1_95 = float(np.sum(np.diff(res_pl1_95)**2) / np.sum(res_pl1_95**2))
    neff_pl1_95 = float(n95 * (1.0 - r1_pl1_95) / (1.0 + r1_pl1_95))

    pl3_95 = _fit_free_offset_pl(x95, y95)
    tau_shift_95 = {}
    for fac in [0.85, 0.90, 0.93, 0.95, 1.00, 1.05, 1.15, 1.50, 2.00]:
        uf = -np.log(x95 / fac)
        a1f = float(np.mean(ly95 + np.log(uf)))
        rss1f = float(np.sum((ly95 - (a1f - np.log(uf)))**2))
        rms1f = float(math.sqrt(rss1f / n95))
        bic1f = bic(rss1f, n95, 1)
        slf, aff = np.polyfit(np.log(uf), ly95, 1)
        rssff = float(np.sum((ly95 - (aff + slf * np.log(uf)))**2))
        rmsff = float(math.sqrt(rssff / n95))
        bicff = bic(rssff, n95, 2)
        tau_shift_95[f"{fac:.2f}"] = {
            "rms_e10": rms1f, "nu_epm": float(-slf), "rms_ef": rmsff,
            "dbic_e10_minus_pl3": float(bic1f - pl3_95["bic"]),
            "dbic_ef_minus_pl3": float(bicff - pl3_95["bic"]),
        }

    inc_95 = {f"step{st}": _fit_offset_free_increments(x95, y95, step=st) for st in (1, 2, 3)}
    robustness_95 = {
        "c2_ols": c2_95, "se_ols": se_ols95, "t_ols": float(c2_95 / se_ols95),
        "c2_dw": dw_c2_95, "c2_lag1": lag1_c2_95,
        "newey_west_t_raw": nw_t_raw, "newey_west_t_dof": nw_t_dof,
        "block_jackknife_floorK": bjk_floor, "block_jackknife_ceilK": bjk_ceil,
        "subsampled_every3": {"n": int(len(idx_sub3)), "c2": float(b_sub3[0]), "se": se_sub3, "t": float(b_sub3[0] / se_sub3), "dw": dw_sub3},
        "epm1_resid": {"dw": dw_e10_95, "lag1": r1_e10_95, "n_eff": neff_e10_95},
        "pl1_resid": {"dw": dw_pl1_95, "lag1": r1_pl1_95, "n_eff": neff_pl1_95},
        "tau_cb_shift": tau_shift_95,
        "offset_free_increments": inc_95,
    }

    return {
        "arrhenius_Ea": float(sl_a * math.log(10)), "tau_cb_095": tau_cb_095,
        "indiv_raw": indiv_raw, "indiv_demerged": indiv_dm, "sweep_T0095": sweep95,
        "calib_T0095": calib95, "joint_N": N, "joint": joint, "joint_nu_95CI": nu_j3d_ci,
        "joint_nu_blockboot_95CI": nu_j3d_blockboot_ci,
        "robustness_T0095": robustness_95,
        "loto_rms_6T": loto_rms, "A_paper": {str(k): v for k, v in A_paper.items()},
        "C_T_nu1": {str(T): c for T, c in zip(Ts_ct, CTs)},
        "alpha_CT_nu1_all6": alpha_all6, "alpha_CT_nu1_low4": alpha_low4, "alpha_CT_nu09_low4": alpha09_low4,
        "hb2024": hb,
    }


def _hurwitz_zeta_mle(s, smin):
    """Exact discrete untruncated power-law MLE on [smin, inf) using Hurwitz zeta."""
    sm = s[s >= smin]
    n = len(sm)
    if n < 15:
        return None, None, int(n)
    sum_logs = float(np.sum(np.log(sm)))
    def nll(tau_arr):
        t = tau_arr[0]
        if t <= 1.001 or t > 6.0:
            return 1e30
        return t * sum_logs + n * math.log(float(special.zeta(t, smin)))
    res = minimize(nll, [1.8], method="Nelder-Mead", options={"xatol": 1e-6})
    t_hat = float(res.x[0])
    h = 1e-4
    d2 = (math.log(float(special.zeta(t_hat + h, smin)))
          - 2.0 * math.log(float(special.zeta(t_hat, smin)))
          + math.log(float(special.zeta(t_hat - h, smin)))) / (h * h)
    se = float(1.0 / math.sqrt(max(n * d2, 1e-12)))
    return t_hat, se, int(n)


def _trunc_discrete_mle(s, smin, smax):
    """Exact discrete truncated power-law MLE on [smin, smax]."""
    sm = s[(s >= smin) & (s <= smax)]
    n = len(sm)
    if n < 15 or smax <= smin + 2:
        return None, int(n)
    sum_logs = float(np.sum(np.log(sm)))
    grid = np.arange(smin, int(smax) + 1, dtype=float)
    lgrid = np.log(grid)
    def nll(tau_arr):
        t = tau_arr[0]
        if t < 0.1 or t > 6.0:
            return 1e30
        lw = -t * lgrid
        m = float(np.max(lw))
        return t * sum_logs + n * (m + math.log(float(np.sum(np.exp(lw - m)))))
    res = minimize(nll, [1.7], method="Nelder-Mead", options={"xatol": 1e-6})
    return float(res.x[0]), int(n)


def _pl_exp_discrete_mle(s, smin):
    """Exact discrete power-law + exponential cutoff MLE P(s) ~ s^(-tau)*exp(-s/sc) on s >= smin."""
    sm = s[s >= smin]
    n = len(sm)
    if n < 20:
        return None, None, None
    sum_logs = float(np.sum(np.log(sm)))
    sum_s = float(np.sum(sm))
    grid = np.arange(smin, max(int(sm.max() * 15), 30000), dtype=float)
    lgrid = np.log(grid)
    def nll(p):
        t, lsc = p
        sc = math.exp(lsc)
        if t < 0.2 or t > 4.0 or sc < 2.0 or sc > 1e7:
            return 1e30
        lw = -t * lgrid - grid / sc
        m = float(np.max(lw))
        return t * sum_logs + sum_s / sc + n * (m + math.log(float(np.sum(np.exp(lw - m)))))
    best = None
    for t0 in [1.3, 1.7, 2.0]:
        for sc0 in [max(sm.max() * 0.3, 5.0), max(sm.max() * 1.0, 10.0), max(sm.max() * 5.0, 20.0)]:
            r = minimize(nll, [t0, math.log(sc0)], method="Nelder-Mead",
                         options={"xatol": 1e-5, "fatol": 1e-7, "maxiter": 1500})
            if best is None or r.fun < best.fun:
                best = r
    t_hat, sc_hat = float(best.x[0]), math.exp(float(best.x[1]))
    t_pl, _, _ = _hurwitz_zeta_mle(s, smin)
    if t_pl is not None:
        nll_pl = t_pl * sum_logs + n * math.log(float(special.zeta(t_pl, smin)))
        lr2 = float(max(2.0 * (nll_pl - best.fun), 0.0))
    else:
        lr2 = None
    return t_hat, sc_hat, lr2


def _log_binned_fit(s, smin, smax=None, base=1.5, min_count=1, weighted=False):
    """Integer-aligned log-binned power-law fit (OLS or Poisson WLS)."""
    sm = s[s >= smin]
    if smax is not None:
        sm = sm[sm <= smax]
    if len(sm) < 15:
        return None, 0
    hi = int(smax) if smax is not None else int(sm.max())
    edges = [smin - 0.5]
    cur = float(smin)
    while edges[-1] < hi + 0.5:
        nxt = max(cur * base, math.floor(edges[-1] + 0.5) + 1.0)
        edges.append(math.floor(nxt) - 0.5)
        cur = nxt
    edges = np.array(edges)
    counts, _ = np.histogram(sm, bins=edges)
    widths = np.diff(edges)
    lo_int = np.ceil(edges[:-1])
    hi_int = np.floor(edges[1:])
    centers = np.sqrt(lo_int * hi_int)
    m = counts >= min_count
    if m.sum() < 3:
        return None, int(m.sum())
    x = np.log(centers[m])
    y = np.log(counts[m] / (widths[m] * len(sm)))
    if weighted:
        slope = np.polyfit(x, y, 1, w=np.sqrt(counts[m]))[0]
    else:
        slope = np.polyfit(x, y, 1)[0]
    return float(-slope), int(m.sum())


def _pl_exp_profile_ci_and_ks(s, smin, t_hat, sc_hat, t_zeta):
    """Profile-likelihood 95% CI for tau in discrete PL+exp MLE, plus KS distances for PL+exp vs Zeta PL."""
    sm = s[s >= smin]
    n = len(sm)
    sum_logs = float(np.sum(np.log(sm)))
    sum_s = float(np.sum(sm))
    grid = np.arange(smin, max(int(sm.max() * 15), 30000), dtype=float)
    lgrid = np.log(grid)
    def nll_t_sc(t, lsc):
        sc = math.exp(lsc)
        lw = -t * lgrid - grid / sc
        m = float(np.max(lw))
        return t * sum_logs + sum_s / sc + n * (m + math.log(float(np.sum(np.exp(lw - m)))))
    nll_min = nll_t_sc(t_hat, math.log(sc_hat))
    thresh = nll_min + 1.9207294  # 0.5 * chi2_{1, 0.95}
    def prof_nll(t):
        best_v = 1e30
        for sc0 in [max(sm.max() * 0.3, 5.0), max(sm.max() * 1.0, 10.0), max(sm.max() * 4.0, 20.0), 1e6]:
            r = minimize(lambda x: nll_t_sc(t, x[0]) if 0.5 < x[0] < 16.5 else 1e30,
                         [math.log(sc0)], method="Nelder-Mead", options={"xatol": 1e-4})
            if r.fun < best_v:
                best_v = float(r.fun)
        return best_v
    ts = np.linspace(max(0.3, t_hat - 0.7), min(3.0, t_hat + 0.7), 57)
    vals = np.array([prof_nll(t) for t in ts])
    inside = ts[vals <= thresh]
    ci = [float(inside.min()), float(inside.max())] if len(inside) > 0 else [t_hat, t_hat]
    s_u = np.sort(sm)
    ecdf = np.arange(1, n + 1) / n
    lw = -t_hat * lgrid - grid / sc_hat
    w = np.exp(lw - np.max(lw)); w /= np.sum(w)
    ks_exp = float(np.max(np.abs(ecdf - np.cumsum(w)[(s_u - smin).astype(int)])))
    wz = (grid**(-t_zeta)) / float(special.zeta(t_zeta, smin))
    ks_zeta = float(np.max(np.abs(ecdf - np.cumsum(wz)[(s_u - smin).astype(int)])))
    return ci, ks_exp, ks_zeta


def _cluster_sensitivity_block(sub_df, with_profile_ci=False):
    """Full sensitivity analysis of cluster-size exponent tau_tilde to smin, estimator, binning, and cutoff."""
    s = sub_df["size"].values
    p = sub_df["perim"].values
    out = {
        "n_total": int(len(s)),
        "s_max": int(s.max()) if len(s) > 0 else 0,
        "frac_area_s1": float(s[s == 1].sum() / s.sum()) if len(s) > 0 else None,
        "frac_perim_s1": float(p[s == 1].sum() / p.sum()) if len(s) > 0 else None,
        "frac_area_s_le5": float(s[s <= 5].sum() / s.sum()) if len(s) > 0 else None,
        "frac_perim_s_le5": float(p[s <= 5].sum() / p.sum()) if len(s) > 0 else None,
        "alpha_bp": {},
        "by_smin": {},
    }
    for smin in [4, 6, 10]:
        m = s >= smin
        if m.sum() >= 15:
            out["alpha_bp"][f"s>={smin}"] = float(np.polyfit(np.log(s[m]), np.log(p[m]), 1)[0])
    for smin in [2, 4, 6, 10]:
        tz, sez, n_s = _hurwitz_zeta_mle(s, smin)
        if n_s < 20:
            continue
        tt_all, _ = _trunc_discrete_mle(s, smin, int(s.max()))
        tt_200, _ = _trunc_discrete_mle(s, smin, min(200, int(s.max())))
        te, sce, lr2 = _pl_exp_discrete_mle(s, smin)
        lb15_1, nb15_1 = _log_binned_fit(s, smin, None, 1.5, 1, False)
        lb15_5, nb15_5 = _log_binned_fit(s, smin, None, 1.5, 5, False)
        lb15_w, _ = _log_binned_fit(s, smin, None, 1.5, 1, True)
        lb20_1, nb20_1 = _log_binned_fit(s, smin, None, 2.0, 1, False)
        lb20_5, nb20_5 = _log_binned_fit(s, smin, None, 2.0, 5, False)
        entry = {
            "n": n_s,
            "tau_zeta_mle": tz, "se_zeta_mle": sez,
            "tau_trunc_smax": tt_all, "tau_trunc_200": tt_200,
            "tau_pl_exp": te, "sc_pl_exp": sce, "lr2_pl_exp": lr2,
            "tau_lb_b15_c1": lb15_1, "nbins_b15_c1": nb15_1,
            "tau_lb_b15_c5": lb15_5, "nbins_b15_c5": nb15_5,
            "tau_lb_b15_wls": lb15_w,
            "tau_lb_b20_c1": lb20_1, "nbins_b20_c1": nb20_1,
            "tau_lb_b20_c5": lb20_5, "nbins_b20_c5": nb20_5,
        }
        if with_profile_ci and smin in (6, 10) and te is not None and tz is not None:
            ci95, ks_exp, ks_z = _pl_exp_profile_ci_and_ks(s, smin, te, sce, tz)
            entry["tau_pl_exp_prof_95CI"] = ci95
            entry["ks_pl_exp"] = ks_exp
            entry["ks_zeta_mle"] = ks_z
        out["by_smin"][str(smin)] = entry
    return out


def _discrete_dist_model_selection(s, smin=2):
    """Compare discrete PL (k=1), PL+exp (k=2), LogNormal (k=2), StretchedExp (k=2), and BrokenPL+exp (k=4) via BIC."""
    sm = s[s >= smin]
    n = len(sm)
    if n < 30:
        return {}
    grid = np.arange(smin, max(int(sm.max() * 10), 25000), dtype=float)
    lgrid = np.log(grid)
    lsm = np.log(sm)
    sum_l = float(np.sum(lsm))
    sum_s = float(np.sum(sm))
    out = {}
    # 1. Pure Zeta PL (k=1)
    rz = minimize(lambda p: p[0] * sum_l + n * math.log(float(special.zeta(p[0], smin))) if 1.001 < p[0] < 5.0 else 1e30,
                  [1.8], method="Nelder-Mead")
    out["PL"] = {"k": 1, "nll": float(rz.fun), "bic": float(2.0 * rz.fun + math.log(n)), "tau": float(rz.x[0])}
    # 2. PL + exp cutoff (k=2)
    def nll_ple(p):
        t, lsc = p; sc = math.exp(lsc)
        if not (0.2 < t < 4.0 and 2.0 < sc < 1e7):
            return 1e30
        lw = -t * lgrid - grid / sc; m = float(np.max(lw))
        return t * sum_l + sum_s / sc + n * (m + math.log(float(np.sum(np.exp(lw - m)))))
    b_ple = min((minimize(nll_ple, [t0, math.log(max(sc0, 5.0))], method="Nelder-Mead")
                 for t0 in [1.3, 1.8] for sc0 in [sm.max() * 0.4, sm.max() * 2.0, 1e5]), key=lambda r: r.fun)
    out["PL_exp"] = {"k": 2, "nll": float(b_ple.fun), "bic": float(2.0 * b_ple.fun + 2.0 * math.log(n)),
                     "tau": float(b_ple.x[0]), "sc": float(math.exp(b_ple.x[1]))}
    # 3. Discrete Log-Normal (k=2)
    def nll_ln(p):
        mu, lsig = p; sig = math.exp(lsig)
        if not (-10.0 < mu < 10.0 and 0.1 < sig < 10.0):
            return 1e30
        lw = -lgrid - 0.5 * ((lgrid - mu) / sig) ** 2; m = float(np.max(lw))
        logZ = m + math.log(float(np.sum(np.exp(lw - m))))
        return float(np.sum(lsm + 0.5 * ((lsm - mu) / sig) ** 2)) + n * logZ
    b_ln = minimize(nll_ln, [float(lsm.mean()), math.log(max(float(lsm.std()), 0.5))], method="Nelder-Mead")
    out["LogNormal"] = {"k": 2, "nll": float(b_ln.fun), "bic": float(2.0 * b_ln.fun + 2.0 * math.log(n)),
                        "mu": float(b_ln.x[0]), "sigma": float(math.exp(b_ln.x[1]))}
    # 4. Discrete Stretched Exponential (k=2)
    def nll_se(p):
        lb, ls0 = p; beta, s0 = math.exp(lb), math.exp(ls0)
        if not (0.05 < beta < 2.0 and 0.1 < s0 < 1e5):
            return 1e30
        lw = (beta - 1.0) * lgrid - (grid / s0) ** beta; m = float(np.max(lw))
        logZ = m + math.log(float(np.sum(np.exp(lw - m))))
        return float(np.sum((1.0 - beta) * lsm + (sm / s0) ** beta)) + n * logZ
    b_se = min((minimize(nll_se, [math.log(b0), math.log(s0)], method="Nelder-Mead")
                for b0 in [0.25, 0.5] for s0 in [5.0, 50.0]), key=lambda r: r.fun)
    out["StretchedExp"] = {"k": 2, "nll": float(b_se.fun), "bic": float(2.0 * b_se.fun + 2.0 * math.log(n)),
                           "beta": float(math.exp(b_se.x[0])), "s0": float(math.exp(b_se.x[1]))}
    # 5. Broken Power Law + exp cutoff (k=4, only for smin==2)
    if smin == 2:
        def nll_bpl(p):
            t1, t2, lsb, lsc = p; sb, sc = math.exp(lsb), math.exp(lsc)
            if not (1.0 < t1 < 4.0 and 0.5 < t2 < 3.0 and 3.0 < sb < 40.0 and 20.0 < sc < 1e6):
                return 1e30
            lw = np.where(grid <= sb, -t1 * (lgrid - lsb), -t2 * (lgrid - lsb)) - grid / sc
            m = float(np.max(lw)); logZ = m + math.log(float(np.sum(np.exp(lw - m))))
            lsm_w = np.where(sm <= sb, t1 * (lsm - lsb), t2 * (lsm - lsb)) + sm / sc
            return float(np.sum(lsm_w)) + n * logZ
        b_bpl = min((minimize(nll_bpl, [2.3, 1.4, math.log(sb0), math.log(250.0)],
                              method="Nelder-Mead", options={"maxiter": 1500})
                     for sb0 in [6.0, 12.0]), key=lambda r: r.fun)
        out["BrokenPL_exp"] = {
            "k": 4, "nll": float(b_bpl.fun), "bic": float(2.0 * b_bpl.fun + 4.0 * math.log(n)),
            "tau1": float(b_bpl.x[0]), "tau2": float(b_bpl.x[1]),
            "s_break": float(math.exp(b_bpl.x[2])), "sc": float(math.exp(b_bpl.x[3])),
        }
    best_bic = min(v["bic"] for v in out.values())
    for v in out.values():
        v["dbic_vs_best"] = float(v["bic"] - best_bic)
    return out


def _discrete_bpl_stereology(s, p, bpl, inv_sig=1.75):
    """Evaluate exact discrete stereology <ell> and lc_gav for P(1)=f1 + BrokenPL+exp(s>=2) with p(s)=cp*s^abp."""
    f1 = float((s == 1).mean())
    m4 = s >= 4
    abp, logc = np.polyfit(np.log(s[m4]), np.log(p[m4]), 1)
    cp = float(math.exp(logc))
    def eval_at(Sc):
        sg = np.arange(2, max(int(Sc * 25), 20000), dtype=float)
        lw = np.where(sg <= bpl["s_break"], -bpl["tau1"] * np.log(sg / bpl["s_break"]),
                      -bpl["tau2"] * np.log(sg / bpl["s_break"])) - sg / Sc
        w = np.exp(lw - np.max(lw))
        w = (1.0 - f1) * w / np.sum(w)
        A = f1 + float(np.sum(w * sg))
        P = 4.0 * f1 + float(np.sum(w * cp * (sg ** abp)))
        S32 = f1 + float(np.sum(w * (sg ** 1.5)))
        return 4.0 * A / P, S32 / A
    def slopes_at(Sc):
        eps = 1e-3
        e1, g1 = eval_at(Sc * math.exp(-eps))
        e2, g2 = eval_at(Sc * math.exp(+eps))
        de = (math.log(e2) - math.log(e1)) / (2.0 * eps)
        dg = (math.log(g2) - math.log(g1)) / (2.0 * eps)
        e0, g0 = eval_at(Sc)
        return {"ell_pred": e0, "lc_gav_pred": g0, "nu_chord_pred": de * inv_sig,
                "nu_gav_pred": dg * inv_sig, "ratio_gav_over_chord": dg / de}
    return {
        "f1": f1, "alpha_bp": float(abp), "c_p": cp,
        "ell_emp": float(4.0 * s.sum() / p.sum()),
        "lc_gav_emp": float(np.sum(s ** 1.5) / np.sum(s)),
        "at_sc": slopes_at(bpl["sc"]),
        "at_0p4_sc": slopes_at(0.4 * bpl["sc"]),
    }


def analyze_epm():
    epm_dir = os.path.join(DATA, "epm")
    res = {"runs": {}, "scaling": {}}
    for path in sorted(glob.glob(os.path.join(epm_dir, "*.csv"))):
        name = os.path.basename(path)
        if name.endswith(("_dist.csv", "_hist.csv", "_px.csv")):
            continue
        tag = name[:-4]
        df = pd.read_csv(path)
        m = (df["phi"] >= 0.005) & (df["phi"] <= 0.25) & (df["n_hit"] >= 3)
        sub = df[m]
        x = sub["t_over_tau"].values
        phi = sub["phi"].values
        Mb = M_bool_phi(phi)
        rel_stereo = np.abs(sub["ell_pooled"].values - sub["stereo_ell"].values) / np.maximum(sub["ell_pooled"].values, 1e-12)
        early = df[(df["phi"] > 0.0) & (df["phi"] < 0.005) & (df["n_hit"] >= 3)]
        le_sub, lg_sub = np.log(sub["ell_pooled"].values), np.log(sub["lc_gav"].values)
        sl_ge, ic_ge = np.polyfit(le_sub, lg_sub, 1)
        r2_ge = float(1.0 - np.sum((lg_sub - (ic_ge + sl_ge * le_sub)) ** 2) / max(np.sum((lg_sub - lg_sub.mean()) ** 2), 1e-18))
        # Linear-space OLS BIC check (PL3 vs EPM2)
        lin_bic = {}
        lx_s, u_s = np.log(x), -np.log(x)
        for col_l in ("ell_pooled", "lc_gav"):
            yl = sub[col_l].values
            nl = len(yl)
            re_l = least_squares(lambda p: yl - np.exp(p[0] - p[1] * np.log(u_s)), [0.5, 0.5])
            rp_l = least_squares(lambda p: yl - (p[0] + np.exp(p[1] + p[2] * lx_s)),
                                 [float(yl.min()), 0.0, 0.6], bounds=([0.0, -25.0, 0.01], [float(yl.max()) * 2.0, 25.0, 5.0]))
            lin_bic[col_l] = float(bic(float(np.sum(rp_l.fun ** 2)), nl, 3) - bic(float(np.sum(re_l.fun ** 2)), nl, 2))
        r = {
            "tau_alpha": float(np.interp(1 - math.exp(-1), df["phi"], df["t"])),
            "chi4_max": float(df["chi4"].max()),
            "ell_raw": fit_curve_models(x, sub["ell_pooled"].values, a_floor=1.0),
            "ell_stereo": fit_curve_models(x, sub["stereo_ell"].values, a_floor=1.0),
            "ell_demerged": fit_curve_models(x, sub["ell_pooled"].values / Mb, a_floor=1.0),
            "ell_ge2": fit_curve_models(x, sub["ell_ge2"].values, a_floor=1.0),
            "ell_exp": fit_curve_models(x, sub["ell_exp"].values, a_floor=0.0),
            "lc_gav": fit_curve_models(x, sub["lc_gav"].values, a_floor=0.0),
            "dln_gav_dln_ell": float(sl_ge),
            "dln_gav_dln_ell_r2": r2_ge,
            "early_ell_mean": float(early["ell_pooled"].mean()) if len(early) > 0 else float("nan"),
            "early_lc_gav_mean": float(early["lc_gav"].mean()) if len(early) > 0 else float("nan"),
            "linear_ols_dbic_pl3_minus_ef": lin_bic,
            "p1_range": [float(sub["p1"].max()), float(sub["p1"].min())],
            "ell_ge2_lt2_count": int((sub["ell_ge2"] < 2.0).sum()),
            "ell_pooled_vs_stereo_max_rel_diff": float(np.max(rel_stereo)),
        }
        # Exact Corollary 1.1 discrete min-L2 RMS between zero-offset EPM(cond. nu) and PL3 on this grid
        for obs_lbl, nu_obs in [("ell", r["ell_raw"]["nu_epm"]), ("gav", r["lc_gav"]["nu_epm"])]:
            g_obs = -nu_obs * np.log(-lx_s)
            W_o = float(lx_s.max() - lx_s.min())
            u0_o = float(-0.5 * (lx_s.max() + lx_s.min()))
            rho_o = W_o / (2.0 * u0_o)
            yn_o = (lx_s + u0_o) / (0.5 * W_o)
            p0_o = nu_obs / (1.0 + nu_obs)
            sol_c = least_squares(
                lambda pp: g_obs - (pp[0] + np.log((1.0 - 1.0 / (1.0 + math.exp(-pp[1]))) + (1.0 / (1.0 + math.exp(-pp[1]))) * np.exp(math.exp(pp[2]) * yn_o))),
                [float(np.mean(g_obs)), math.log(p0_o / (1.0 - p0_o)), math.log((1.0 + nu_obs) * rho_o)],
                ftol=1e-13, xtol=1e-13, gtol=1e-13,
            )
            r[f"pl3_corollary_min_rms_{obs_lbl}"] = float(math.sqrt(np.mean(sol_c.fun ** 2)))
        hp = path[:-4] + "_hist.csv"
        if os.path.exists(hp):
            hf = pd.read_csv(hp)
            h1 = hf[(hf["x_target"] == 1e-1) & (hf["ell"] >= 2) & (hf["count"] >= 5)]
            if len(h1) >= 4:
                lv = h1["ell"].values.astype(float)
                pv = h1["count"].values / hf[hf["x_target"] == 1e-1]["count"].sum()
                lp = np.log(pv)
                denom = float(np.sum((lp - lp.mean())**2))
                r["p_ell_ge2_r2_exp"] = float(1.0 - np.sum((lp - np.polyval(np.polyfit(lv, lp, 1), lv))**2) / denom)
                r["p_ell_ge2_r2_pl"] = float(1.0 - np.sum((lp - np.polyval(np.polyfit(np.log(lv), lp, 1), np.log(lv)))**2) / denom)
        dp = path[:-4] + "_dist.csv"
        if os.path.exists(dp):
            dd = pd.read_csv(dp)
            cl = {}
            for xt, g in dd.groupby("x_target"):
                s = g["size"].values; p = g["perim"].values
                m4 = s >= 4; m2 = s >= 2
                alpha_bp = float(np.polyfit(np.log(s[m4]), np.log(p[m4]), 1)[0]) if m4.sum() >= 20 else None
                tau_mle = float(1.0 + m2.sum() / np.sum(np.log(s[m2] / 1.5))) if m2.sum() >= 20 else None
                cl[f"{xt:.0e}"] = {"n_cl": int(len(s)), "s_max": int(s.max()), "alpha_bp": alpha_bp, "tau_mle": tau_mle, "stereo_4AP": float(4 * s.sum() / p.sum())}
            r["clusters"] = cl
            do_prof = tag in ("ten_L64_T0.017", "ten_L64_T0.014", "sca_L64_T0.017")
            r["cluster_tau_sensitivity"] = {
                "x_1e-1": _cluster_sensitivity_block(dd[dd["x_target"] == 1e-1], with_profile_ci=do_prof),
                "pooled": _cluster_sensitivity_block(dd, with_profile_ci=do_prof),
            }
            if do_prof:
                s_all, p_all = dd["size"].values, dd["perim"].values
                m4_all = s_all >= 4
                abp_g, logc_g = np.polyfit(np.log(s_all[m4_all]), np.log(p_all[m4_all]), 1)
                cp_g = float(math.exp(logc_g))
                prep = {"alpha_bp_global": float(abp_g), "c_p": cp_g, "by_snapshot": {}}
                for xt_v, g_v in dd.groupby("x_target"):
                    sv, pv = g_v["size"].values, g_v["perim"].values
                    el_ex = float(4.0 * sv.sum() / pv.sum())
                    p_hyb = np.where(sv == 1, 4.0, cp_g * (sv.astype(float) ** abp_g))
                    el_hyb = float(4.0 * sv.sum() / p_hyb.sum())
                    prep["by_snapshot"][f"{xt_v:.0e}"] = {
                        "exact_4AP": el_ex, "hybrid_pred": el_hyb,
                        "rel_err": float((el_hyb - el_ex) / el_ex),
                    }
                r["perimeter_replacement_check"] = prep
        pxp = path[:-4] + "_px.csv"
        if os.path.exists(pxp):
            px = pd.read_csv(pxp); px = px[px["frac"] > 0]
            r["x_low1pct"] = float(px[px["frac"].cumsum() >= 0.01]["x_mid"].iloc[0])
            r["x_mode"] = float(px.loc[px["frac"].idxmax(), "x_mid"])
        res["runs"][tag] = r

    for mode in ["ten", "sca"]:
        tags = sorted([k for k in res["runs"] if k.startswith(f"{mode}_L64_T")])
        Ts = np.array([float(k.split("_T")[1]) for k in tags])
        chi4s = np.array([res["runs"][k]["chi4_max"] for k in tags])
        taus = np.array([res["runs"][k]["tau_alpha"] for k in tags])
        gam = float(-np.polyfit(np.log(Ts), np.log(chi4s), 1)[0])
        Ec = float(np.polyfit(1.0 / Ts, np.log(taus), 1)[0])
        res["scaling"][mode] = {"gamma": gam, "E_c": Ec, "x_c": float(Ec**(2.0 / 3.0))}

    # Cross-run audit summary across all 12 EPM runs
    all_tags = sorted(res["runs"].keys())
    l64_tags = [k for k in all_tags if "_L64_" in k]
    pla_better = [
        {"run": k, "rms_ef": res["runs"][k]["ell_raw"]["rms_ef"], "rms_pla": res["runs"][k]["ell_raw"]["rms_pla"]}
        for k in all_tags if res["runs"][k]["ell_raw"]["rms_pla"] < res["runs"][k]["ell_raw"]["rms_ef"]
    ]
    ell_epm2_better_pl3 = [
        {"run": k, "rms_ef": res["runs"][k]["ell_raw"]["rms_ef"], "rms_pl3": res["runs"][k]["ell_raw"]["rms_pl3"],
         "dbic": res["runs"][k]["ell_raw"]["dbic_pl3_minus_ef"]}
        for k in all_tags if res["runs"][k]["ell_raw"]["bic_pl3"] >= res["runs"][k]["ell_raw"]["bic_ef"]
    ]
    gav_epm2_better_pl3 = [
        {"run": k, "rms_ef": res["runs"][k]["lc_gav"]["rms_ef"], "rms_pl3": res["runs"][k]["lc_gav"]["rms_pl3"],
         "dbic": res["runs"][k]["lc_gav"]["dbic_pl3_minus_ef"]}
        for k in all_tags if res["runs"][k]["lc_gav"]["bic_pl3"] >= res["runs"][k]["lc_gav"]["bic_ef"]
    ]
    res["audit_summary"] = {
        "n_runs": len(all_tags),
        "ell_epm_beats_pl_count": sum(1 for k in all_tags if res["runs"][k]["ell_raw"]["rms_ef"] < res["runs"][k]["ell_raw"]["rms_pl"]),
        "ell_epm_beats_pla_count": sum(1 for k in all_tags if res["runs"][k]["ell_raw"]["rms_ef"] < res["runs"][k]["ell_raw"]["rms_pla"]),
        "ell_pla_better_runs": pla_better,
        "ell_pl3_beats_epm2_bic_count": sum(1 for k in all_tags if res["runs"][k]["ell_raw"]["bic_pl3"] < res["runs"][k]["ell_raw"]["bic_ef"]),
        "ell_pl3_beats_epm2_aicc_count": sum(1 for k in all_tags if res["runs"][k]["ell_raw"]["aicc_pl3"] < res["runs"][k]["ell_raw"]["aicc_ef"]),
        "ell_epm2_better_than_pl3_runs": ell_epm2_better_pl3,
        "ell_pl3_beats_epm3_bic_count": sum(1 for k in all_tags if res["runs"][k]["ell_raw"]["bic_pl3"] < res["runs"][k]["ell_raw"]["bic_epm3"]),
        "stereo_epm_beats_pl_count": sum(1 for k in all_tags if res["runs"][k]["ell_stereo"]["rms_ef"] < res["runs"][k]["ell_stereo"]["rms_pl"]),
        "stereo_epm_beats_pla_count": sum(1 for k in all_tags if res["runs"][k]["ell_stereo"]["rms_ef"] < res["runs"][k]["ell_stereo"]["rms_pla"]),
        "stereo_pl3_beats_epm2_bic_count": sum(1 for k in all_tags if res["runs"][k]["ell_stereo"]["bic_pl3"] < res["runs"][k]["ell_stereo"]["bic_ef"]),
        "demerged_pl3_beats_epm2_bic_count": sum(1 for k in all_tags if res["runs"][k]["ell_demerged"]["bic_pl3"] < res["runs"][k]["ell_demerged"]["bic_ef"]),
        "nu_stereo_range_L64": [
            min(res["runs"][k]["ell_stereo"]["nu_epm"] for k in l64_tags),
            max(res["runs"][k]["ell_stereo"]["nu_epm"] for k in l64_tags),
        ],
        "lc_gav_epm_beats_pl_count": sum(1 for k in all_tags if res["runs"][k]["lc_gav"]["rms_ef"] < res["runs"][k]["lc_gav"]["rms_pl"]),
        "lc_gav_pl3_beats_epm2_bic_count": sum(1 for k in all_tags if res["runs"][k]["lc_gav"]["bic_pl3"] < res["runs"][k]["lc_gav"]["bic_ef"]),
        "lc_gav_pl3_beats_epm2_aicc_count": sum(1 for k in all_tags if res["runs"][k]["lc_gav"]["aicc_pl3"] < res["runs"][k]["lc_gav"]["aicc_ef"]),
        "lc_gav_epm2_better_than_pl3_runs": gav_epm2_better_pl3,
        "lc_gav_pl3_beats_epm3_bic_count": sum(1 for k in all_tags if res["runs"][k]["lc_gav"]["bic_pl3"] < res["runs"][k]["lc_gav"]["bic_epm3"]),
        "lc_gav_epm3_beats_pl3_bic_count": sum(1 for k in all_tags if res["runs"][k]["lc_gav"]["bic_epm3"] < res["runs"][k]["lc_gav"]["bic_pl3"]),
        "linear_ols_ell_pl3_beats_epm2_count": sum(1 for k in all_tags if res["runs"][k]["linear_ols_dbic_pl3_minus_ef"]["ell_pooled"] < 0.0),
        "linear_ols_gav_pl3_beats_epm2_count": sum(1 for k in all_tags if res["runs"][k]["linear_ols_dbic_pl3_minus_ef"]["lc_gav"] < 0.0),
        "ell_exp_pl_beats_epm_count": sum(1 for k in all_tags if res["runs"][k]["ell_exp"]["rms_pl"] < res["runs"][k]["ell_exp"]["rms_ef"]),
        "ell_exp_neg_c2_count": sum(1 for k in all_tags if res["runs"][k]["ell_exp"]["c2"] < 0),
        "ell_exp_nu_range": [
            min(res["runs"][k]["ell_exp"]["nu_epm"] for k in all_tags),
            max(res["runs"][k]["ell_exp"]["nu_epm"] for k in all_tags),
        ],
        "nu_chord_range_all12": [
            min(res["runs"][k]["ell_raw"]["nu_epm"] for k in all_tags),
            max(res["runs"][k]["ell_raw"]["nu_epm"] for k in all_tags),
        ],
        "nu_chord_range_L64": [
            min(res["runs"][k]["ell_raw"]["nu_epm"] for k in l64_tags),
            max(res["runs"][k]["ell_raw"]["nu_epm"] for k in l64_tags),
        ],
        "nu_chord_epm3_range_all12": [
            min(res["runs"][k]["ell_raw"]["epm3_nu"] for k in all_tags),
            max(res["runs"][k]["ell_raw"]["epm3_nu"] for k in all_tags),
        ],
        "nu_gav_range_all12": [
            min(res["runs"][k]["lc_gav"]["nu_epm"] for k in all_tags),
            max(res["runs"][k]["lc_gav"]["nu_epm"] for k in all_tags),
        ],
        "nu_gav_range_L64": [
            min(res["runs"][k]["lc_gav"]["nu_epm"] for k in l64_tags),
            max(res["runs"][k]["lc_gav"]["nu_epm"] for k in l64_tags),
        ],
        "nu_gav_epm3_range_all12": [
            min(res["runs"][k]["lc_gav"]["epm3_nu"] for k in all_tags),
            max(res["runs"][k]["lc_gav"]["epm3_nu"] for k in all_tags),
        ],
        "dln_gav_dln_ell_range_all12": [
            min(res["runs"][k]["dln_gav_dln_ell"] for k in all_tags),
            max(res["runs"][k]["dln_gav_dln_ell"] for k in all_tags),
        ],
        "dln_gav_dln_ell_range_L64": [
            min(res["runs"][k]["dln_gav_dln_ell"] for k in l64_tags),
            max(res["runs"][k]["dln_gav_dln_ell"] for k in l64_tags),
        ],
        "pl3_corollary_min_rms_range_ell": [
            min(res["runs"][k]["pl3_corollary_min_rms_ell"] for k in all_tags),
            max(res["runs"][k]["pl3_corollary_min_rms_ell"] for k in all_tags),
        ],
        "pl3_corollary_min_rms_range_gav": [
            min(res["runs"][k]["pl3_corollary_min_rms_gav"] for k in all_tags),
            max(res["runs"][k]["pl3_corollary_min_rms_gav"] for k in all_tags),
        ],
    }

    # Window sensitivity of 12-run chord-length & lc_gav comparisons
    win_sens = {}
    for pmin, pmax in [(0.005, 0.25), (0.005, 0.20), (0.005, 0.15), (0.010, 0.25), (0.010, 0.20)]:
        w_pl, w_pla, exc_raw, wd_pla, exc_dm = 0, 0, [], 0, []
        w_pl3, wd_pl3, ws_pl3, wg_pl3, w_pl3_e3, wg_pl3_e3 = 0, 0, 0, 0, 0, 0
        for k in all_tags:
            df_w = pd.read_csv(os.path.join(epm_dir, f"{k}.csv"))
            sub_w = df_w[(df_w["phi"] >= pmin) & (df_w["phi"] <= pmax) & (df_w["n_hit"] >= 3)]
            xw = sub_w["t_over_tau"].values
            yw = sub_w["ell_pooled"].values
            ys = sub_w["stereo_ell"].values
            yg = sub_w["lc_gav"].values
            Mbw = M_bool_phi(sub_w["phi"].values)
            fr = fit_curve_models(xw, yw, a_floor=1.0)
            fd = fit_curve_models(xw, yw / Mbw, a_floor=1.0)
            fs = fit_curve_models(xw, ys, a_floor=1.0)
            fg = fit_curve_models(xw, yg, a_floor=0.0)
            if fr["rms_ef"] < fr["rms_pl"]: w_pl += 1
            if fr["rms_ef"] < fr["rms_pla"]: w_pla += 1
            else: exc_raw.append(k)
            if fd["rms_ef"] < fd["rms_pla"]: wd_pla += 1
            else: exc_dm.append(k)
            if fr["bic_pl3"] < fr["bic_ef"]: w_pl3 += 1
            if fd["bic_pl3"] < fd["bic_ef"]: wd_pl3 += 1
            if fs["bic_pl3"] < fs["bic_ef"]: ws_pl3 += 1
            if fg["bic_pl3"] < fg["bic_ef"]: wg_pl3 += 1
            if fr["bic_pl3"] < fr["bic_epm3"]: w_pl3_e3 += 1
            if fg["bic_pl3"] < fg["bic_epm3"]: wg_pl3_e3 += 1
        win_sens[f"phi_{pmin:.3f}_{pmax:.2f}"] = {
            "raw_epm_beats_pl": w_pl, "raw_epm_beats_pla": w_pla, "raw_exceptions": exc_raw,
            "demerged_epm_beats_pla": wd_pla, "demerged_exceptions": exc_dm,
            "raw_pl3_beats_epm2_bic": w_pl3, "demerged_pl3_beats_epm2_bic": wd_pl3,
            "stereo_pl3_beats_epm2_bic": ws_pl3, "lc_gav_pl3_beats_epm2_bic": wg_pl3,
            "raw_pl3_beats_epm3_bic": w_pl3_e3, "lc_gav_pl3_beats_epm3_bic": wg_pl3_e3,
        }
    res["window_sensitivity"] = win_sens

    # Extended robustness checks: equal-parameter (k=2) pre-window baseline a0, autocorrelation-reduced BIC,
    # ultra-dilute window (phi >= 0.001, n_hit >= 10), and 2/3-to-1/3 out-of-sample extrapolation
    def _fit_fixed_a(xv, yv, a_fix, mode="pl"):
        lxv, lyv, uv = np.log(xv), np.log(yv), -np.log(xv)
        luv = np.log(uv)
        rem = np.maximum(yv - min(a_fix, 0.97 * float(yv.min())), 1e-4)
        if mode == "pl":
            b0 = float(np.clip(np.polyfit(lxv, np.log(rem), 1)[0], 0.02, 3.0))
            lc0 = float(np.mean(np.log(rem) - b0 * lxv))
            r_opt = least_squares(lambda p: lyv - np.log(np.maximum(a_fix + np.exp(p[0] + p[1] * lxv), 1e-12)),
                                  [lc0, b0], bounds=([-30.0, 0.005], [30.0, 5.0]), ftol=1e-12, xtol=1e-12)
        else:
            nu0 = float(np.clip(-np.polyfit(luv, np.log(rem), 1)[0], 0.05, 8.0))
            lc0 = float(np.mean(np.log(rem) + nu0 * luv))
            r_opt = least_squares(lambda p: lyv - np.log(np.maximum(a_fix + np.exp(p[0] - p[1] * luv), 1e-12)),
                                  [lc0, nu0], bounds=([-30.0, 0.01], [30.0, 20.0]), ftol=1e-12, xtol=1e-12)
        return float(math.sqrt(np.mean(r_opt.fun ** 2)))

    ext_rob = {}
    for col_e, af_e in [("ell_pooled", 1.0), ("lc_gav", 0.0)]:
        k2_vs_e2, k2_vs_ea = 0, 0
        sub3_wins, neff_wins = 0, 0
        ultradil_p3_e2, ultradil_p3_e3 = 0, 0
        fwd_p3_e2, bwd_p3_e2 = 0, 0
        fwd_errs, bwd_errs = {"epm2": [], "pl3": [], "epm3": []}, {"epm2": [], "pl3": [], "epm3": []}
        inc_wins = {1: 0, 2: 0, 3: 0}
        inc2_dw_pl, inc2_dw_epm, inc2_nus = [], [], []
        for k in all_tags:
            df_e = pd.read_csv(os.path.join(epm_dir, f"{k}.csv"))
            sub_e = df_e[(df_e["phi"] >= 0.005) & (df_e["phi"] <= 0.25) & (df_e["n_hit"] >= 3)]
            xe, ye = sub_e["t_over_tau"].values, sub_e[col_e].values
            # 1. Equal-parameter k=2 pre-window fixed offset a0 = mean(phi in [0.001, 0.005))
            pre_e = df_e[(df_e["phi"] >= 0.001) & (df_e["phi"] < 0.005) & (df_e["n_hit"] >= 3)]
            a0 = float(pre_e[col_e].mean()) if len(pre_e) > 0 else float(df_e[(df_e["phi"] > 0) & (df_e["phi"] < 0.005) & (df_e["n_hit"] >= 3)][col_e].mean())
            f_full = fit_curve_models(xe, ye, a_floor=af_e)
            rms_pl_a0 = _fit_fixed_a(xe, ye, a0, "pl")
            rms_epm_a0 = _fit_fixed_a(xe, ye, a0, "epm")
            if rms_pl_a0 < f_full["rms_ef"]: k2_vs_e2 += 1
            if rms_pl_a0 < rms_epm_a0: k2_vs_ea += 1
            # 2. Autocorrelation-reduced BIC: every-3rd-point subsampling & n_eff-adjusted BIC
            f_s3 = fit_curve_models(xe[::3], ye[::3], a_floor=af_e)
            if f_s3["bic_pl3"] < f_s3["bic_ef"]: sub3_wins += 1
            res_p3 = np.log(ye) - np.log(np.maximum(f_full["pl3_a"] + f_full["pl3_c"] * (xe ** f_full["pl3_b"]), 1e-12))
            r1 = max(0.0, float(np.corrcoef(res_p3[:-1], res_p3[1:])[0, 1]))
            neff = max(4.0, len(xe) * (1.0 - r1) / (1.0 + r1))
            if (neff * math.log(max(f_full["rms_pl3"] ** 2, 1e-18)) + 3.0 * math.log(neff)
                    < neff * math.log(max(f_full["rms_ef"] ** 2, 1e-18)) + 2.0 * math.log(neff)):
                neff_wins += 1
            # 3. Extended ultra-dilute window phi in [0.001, 0.25], n_hit >= 10
            sub_u = df_e[(df_e["phi"] >= 0.001) & (df_e["phi"] <= 0.25) & (df_e["n_hit"] >= 10)]
            fu = fit_curve_models(sub_u["t_over_tau"].values, sub_u[col_e].values, a_floor=af_e)
            if fu["bic_pl3"] < fu["bic_ef"]: ultradil_p3_e2 += 1
            if fu["bic_pl3"] < fu["bic_epm3"]: ultradil_p3_e3 += 1
            # 4. Out-of-sample 2/3 -> 1/3 extrapolation (forward & backward)
            ne = len(xe); sp = int(round(2 * ne / 3))
            for is_fwd, sl_tr, sl_te in [(True, slice(0, sp), slice(sp, ne)), (False, slice(ne - sp, ne), slice(0, ne - sp))]:
                ft = fit_curve_models(xe[sl_tr], ye[sl_tr], a_floor=af_e)
                xv, lyv = xe[sl_te], np.log(ye[sl_te])
                uv = -np.log(xv)
                ee2 = float(math.sqrt(np.mean((lyv - np.log(np.maximum(ft["C_epm"] * (uv ** (-ft["nu_epm"])), 1e-12))) ** 2)))
                ep3 = float(math.sqrt(np.mean((lyv - np.log(np.maximum(ft["pl3_a"] + ft["pl3_c"] * (xv ** ft["pl3_b"]), 1e-12))) ** 2)))
                ee3 = float(math.sqrt(np.mean((lyv - np.log(np.maximum(ft["epm3_a"] + ft["epm3_C"] * (uv ** (-ft["epm3_nu"])), 1e-12))) ** 2)))
                if is_fwd:
                    if ep3 < ee2: fwd_p3_e2 += 1
                    fwd_errs["epm2"].append(ee2); fwd_errs["pl3"].append(ep3); fwd_errs["epm3"].append(ee3)
                else:
                    if ep3 < ee2: bwd_p3_e2 += 1
                    bwd_errs["epm2"].append(ee2); bwd_errs["pl3"].append(ep3); bwd_errs["epm3"].append(ee3)
            # 5. Unbiased offset-free non-overlapping relative-increment comparison (equal k=2)
            for st_i in (1, 2, 3):
                ri = _fit_offset_free_increments(xe, ye, step=st_i)
                if ri["rms_pl"] < ri["rms_epm"]:
                    inc_wins[st_i] += 1
                if st_i == 2:
                    inc2_dw_pl.append(ri["dw_pl"]); inc2_dw_epm.append(ri["dw_epm"]); inc2_nus.append(ri["nu_epm"])
        ext_rob[col_e] = {
            "k2_prewindow_a0_pl_beats_epm2": k2_vs_e2,
            "k2_prewindow_a0_pl_beats_epm_a0": k2_vs_ea,
            "subsampled_every3_pl3_beats_epm2_bic": sub3_wins,
            "neff_adjusted_pl3_beats_epm2_bic": neff_wins,
            "ultradilute_phi0001_pl3_beats_epm2_bic": ultradil_p3_e2,
            "ultradilute_phi0001_pl3_beats_epm3_bic": ultradil_p3_e3,
            "oos_fwd_pl3_beats_epm2": fwd_p3_e2,
            "oos_fwd_median_rms": {k_m: float(np.median(v_m)) for k_m, v_m in fwd_errs.items()},
            "oos_bwd_pl3_beats_epm2": bwd_p3_e2,
            "oos_bwd_median_rms": {k_m: float(np.median(v_m)) for k_m, v_m in bwd_errs.items()},
            "offset_free_increments": {
                "step1_pl_beats_epm": inc_wins[1],
                "step2_pl_beats_epm": inc_wins[2],
                "step3_pl_beats_epm": inc_wins[3],
                "step2_median_dw_pl": float(np.median(inc2_dw_pl)),
                "step2_median_dw_epm": float(np.median(inc2_dw_epm)),
                "step2_epm_nu_range": [float(min(inc2_nus)), float(max(inc2_nus))],
            },
        }
    res["extended_offset_robustness"] = ext_rob

    # Joint multi-temperature comparison across L=64 tensor (6 T) and scalar (4 T) sweeps
    joint_epm = {}
    for mode_j, Ts_j in [("ten", ["0.050", "0.040", "0.030", "0.022", "0.017", "0.014"]),
                         ("sca", ["0.040", "0.030", "0.022", "0.017"])]:
        joint_epm[mode_j] = {}
        M_j = len(Ts_j)
        for col_j in ("ell_pooled", "lc_gav"):
            aT_j, ax_j, ay_j, ti_j = [], [], [], []
            for idx_j, Tstr_j in enumerate(Ts_j):
                df_j = pd.read_csv(os.path.join(epm_dir, f"{mode_j}_L64_T{Tstr_j}.csv"))
                sub_j = df_j[(df_j["phi"] >= 0.005) & (df_j["phi"] <= 0.25) & (df_j["n_hit"] >= 3)]
                nt_j = len(sub_j)
                aT_j.extend([float(Tstr_j)] * nt_j)
                ax_j.extend(sub_j["t_over_tau"].values)
                ay_j.extend(sub_j[col_j].values)
                ti_j.extend([idx_j] * nt_j)
            aT_j, ax_j, ay_j, ti_j = map(np.array, (aT_j, ax_j, ay_j, ti_j))
            aly_j, alx_j, au_j = np.log(ay_j), np.log(ax_j), -np.log(ax_j)
            alu_j = np.log(au_j)
            N_j = len(ay_j)
            s2_j = least_squares(lambda p: aly_j - (p[ti_j] - p[M_j] * alu_j), [0.5] * M_j + [0.5])
            r2_j = float(np.sum(s2_j.fun ** 2))
            s3_j = least_squares(lambda p: aly_j - (p[ti_j] - p[M_j + ti_j] * alu_j), [0.5] * M_j + [0.5] * M_j)
            r3_j = float(np.sum(s3_j.fun ** 2))
            p0_4j = [float(ay_j[ti_j == i].min() * 0.95) for i in range(M_j)] + [0.0] * M_j + [0.7]
            lo4_j = [0.0] * M_j + [-20.0] * M_j + [0.02]
            hi4_j = [float(ay_j[ti_j == i].min() * 1.5) for i in range(M_j)] + [20.0] * M_j + [4.0]
            s4_j = least_squares(lambda p: aly_j - np.log(np.maximum(p[ti_j] + np.exp(p[M_j + ti_j] + p[2 * M_j] * alx_j), 1e-12)),
                                 p0_4j, bounds=(lo4_j, hi4_j), ftol=1e-11, xtol=1e-11)
            r4_j = float(np.sum(s4_j.fun ** 2))
            s5_j = least_squares(lambda p: aly_j - np.log(np.maximum(p[ti_j] + np.exp(p[M_j + ti_j] + p[2 * M_j + ti_j] * alx_j), 1e-12)),
                                 list(s4_j.x[:2 * M_j]) + [float(s4_j.x[2 * M_j])] * M_j,
                                 bounds=(lo4_j[:2 * M_j] + [0.02] * M_j, hi4_j[:2 * M_j] + [4.0] * M_j), ftol=1e-11, xtol=1e-11)
            r5_j = float(np.sum(s5_j.fun ** 2))
            p0_6j = [float(ay_j[ti_j == i].min() * 0.75) for i in range(M_j)] + [1.0] * M_j + [1.2]
            lo6_j = [0.0] * M_j + [-20.0] * M_j + [0.05]
            hi6_j = [float(ay_j[ti_j == i].min() * 1.5) for i in range(M_j)] + [20.0] * M_j + [10.0]
            s6_j = least_squares(lambda p: aly_j - np.log(np.maximum(p[ti_j] + np.exp(p[M_j + ti_j] - p[2 * M_j] * alu_j), 1e-12)),
                                 p0_6j, bounds=(lo6_j, hi6_j), ftol=1e-11, xtol=1e-11)
            r6_j = float(np.sum(s6_j.fun ** 2))
            s7_j = least_squares(lambda p: aly_j - np.log(np.maximum(p[ti_j] + np.exp(p[M_j + ti_j] - p[2 * M_j + ti_j] * alu_j), 1e-12)),
                                 list(s6_j.x[:2 * M_j]) + [float(s6_j.x[2 * M_j])] * M_j,
                                 bounds=(lo6_j[:2 * M_j] + [0.05] * M_j, hi6_j[:2 * M_j] + [10.0] * M_j), ftol=1e-11, xtol=1e-11)
            r7_j = float(np.sum(s7_j.fun ** 2))
            joint_epm[mode_j][col_j] = {
                "N": int(N_j), "n_T": int(M_j),
                "epm2_shared_nu": {"k": M_j + 1, "nu": float(s2_j.x[M_j]), "rms": math.sqrt(r2_j / N_j), "bic": bic(r2_j, N_j, M_j + 1)},
                "epm2_free_nu": {"k": 2 * M_j, "rms": math.sqrt(r3_j / N_j), "bic": bic(r3_j, N_j, 2 * M_j)},
                "pl3_shared_b": {"k": 2 * M_j + 1, "b": float(s4_j.x[2 * M_j]), "rms": math.sqrt(r4_j / N_j), "bic": bic(r4_j, N_j, 2 * M_j + 1)},
                "pl3_free_b": {"k": 3 * M_j, "rms": math.sqrt(r5_j / N_j), "bic": bic(r5_j, N_j, 3 * M_j)},
                "epm3_shared_nu": {"k": 2 * M_j + 1, "nu": float(s6_j.x[2 * M_j]), "rms": math.sqrt(r6_j / N_j), "bic": bic(r6_j, N_j, 2 * M_j + 1)},
                "epm3_free_nu": {"k": 3 * M_j, "rms": math.sqrt(r7_j / N_j), "bic": bic(r7_j, N_j, 3 * M_j)},
            }
    res["joint_multiT"] = joint_epm

    # Formal discrete distribution model selection (Point 3) on flagship L=64 snapshots
    dist_ms = {}
    for k in ["ten_L64_T0.017", "ten_L64_T0.014", "sca_L64_T0.017"]:
        dd_k = pd.read_csv(os.path.join(epm_dir, f"{k}_dist.csv"))
        g_k = dd_k[dd_k["x_target"] == 1e-1]
        sk = g_k["size"].values; pk = g_k["perim"].values
        ms2 = _discrete_dist_model_selection(sk, 2)
        dist_ms[k] = {
            "s>=2": ms2,
            "s>=6": _discrete_dist_model_selection(sk, 6),
            "bpl_stereology": _discrete_bpl_stereology(sk, pk, ms2["BrokenPL_exp"]),
        }
    res["cluster_dist_model_selection"] = dist_ms
    return res


def analyze_epm_diag():
    diag_dir = os.path.join(DATA, "epm_diag")
    if not os.path.isdir(diag_dir):
        return {}
    out = {}
    for ts_path in sorted(glob.glob(os.path.join(diag_dir, "*_ts.csv"))):
        tag = os.path.basename(ts_path)[:-7]
        df = pd.read_csv(ts_path)
        m = (df["phi"] >= 0.005) & (df["phi"] <= 0.25) & (df["n_hit"] >= 3)
        sub = df[m]
        x = sub["t_over_tau"].values
        le_d, lg_d = np.log(sub["ell_pooled"].values), np.log(sub["lc_gav"].values)
        sl_gd, ic_gd = np.polyfit(le_d, lg_d, 1)
        r2_gd = float(1.0 - np.sum((lg_d - (ic_gd + sl_gd * le_d)) ** 2) / max(np.sum((lg_d - lg_d.mean()) ** 2), 1e-18))
        r = {
            "tau_alpha": float(np.interp(1.0 - math.exp(-1.0), df["phi"], df["t"])),
            "chi4_max": float(df["chi4"].max()),
            "n_zero_eexp_snaps": int(sub["n_zero_eexp"].sum()),
            "n_total_snaps": int(sub["n_hit"].sum()),
            "frac_zero_eexp": float(sub["n_zero_eexp"].sum() / max(sub["n_hit"].sum(), 1)),
            "dln_gav_dln_ell": float(sl_gd),
            "dln_gav_dln_ell_r2": r2_gd,
            "fits": {
                "ell_pooled": fit_curve_models(x, sub["ell_pooled"].values, a_floor=1.0),
                "lc_gav": fit_curve_models(x, sub["lc_gav"].values, a_floor=0.0),
                "ell_exp_snap": fit_curve_models(x, sub["ell_exp_snap"].values, a_floor=0.0),
                "ell_exp_pool": fit_curve_models(x, sub["ell_exp_pool"].values, a_floor=0.0),
                "ell_exp3_pool": fit_curve_models(x, sub["ell_exp3_pool"].values, a_floor=0.0),
            },
        }
        aval_path = os.path.join(diag_dir, f"{tag}_aval.csv")
        if os.path.exists(aval_path):
            av = pd.read_csv(aval_path)
            frag = {}
            for lo, hi in [(1, 1), (2, 5), (6, 15), (16, 40), (41, 100)]:
                g = av[(av["s_area"] >= lo) & (av["s_area"] <= hi)]
                if len(g) > 0:
                    frag[f"{lo}-{hi}"] = {
                        "n": int(len(g)),
                        "mean_n_comp": float(g["n_comp"].mean()),
                        "mean_s_largest_frac": float((g["s_largest"] / g["s_area"]).mean()),
                        "mean_n_iso_frac": float((g["n_iso"] / g["s_area"]).mean()),
                    }
            r["avalanche_fragmentation"] = {
                "n_avals": int(len(av)),
                "max_s_ev": int(av["s_ev"].max()),
                "max_s_area": int(av["s_area"].max()),
                "single_cascade_stereo_4AP": float(4.0 * av["s_area"].sum() / av["perim"].sum()),
                "bins": frag,
            }
        dist_path = os.path.join(diag_dir, f"{tag}_dist.csv")
        if os.path.exists(dist_path):
            dd = pd.read_csv(dist_path)
            snaps = {}
            for xt, idx_row in [(1e-3, 48), (1e-2, 60), (1e-1, 72)]:
                g = dd[dd["x_target"] == xt]
                if len(g) == 0:
                    continue
                blk = _cluster_sensitivity_block(g, with_profile_ci=False)
                # Also add s>=20 when enough clusters exist
                s_arr = g["size"].values
                if (s_arr >= 20).sum() >= 25:
                    tz20, se20, n20 = _hurwitz_zeta_mle(s_arr, 20)
                    tt20, _ = _trunc_discrete_mle(s_arr, 20, int(s_arr.max()))
                    te20, sc20, lr20 = _pl_exp_discrete_mle(s_arr, 20)
                    lb20_1, nb20_1 = _log_binned_fit(s_arr, 20, None, 1.5, 1, False)
                    lb20_5, nb20_5 = _log_binned_fit(s_arr, 20, None, 1.5, 5, False)
                    blk["by_smin"]["20"] = {
                        "n": n20, "tau_zeta_mle": tz20, "se_zeta_mle": se20,
                        "tau_trunc_smax": tt20, "tau_pl_exp": te20, "sc_pl_exp": sc20, "lr2_pl_exp": lr20,
                        "tau_lb_b15_c1": lb20_1, "nbins_b15_c1": nb20_1,
                        "tau_lb_b15_c5": lb20_5, "nbins_b15_c5": nb20_5,
                    }
                blk["true_t_over_tau"] = float(df.iloc[idx_row]["t_over_tau"])
                blk["true_phi"] = float(df.iloc[idx_row]["phi"])
                blk["true_ell_pooled"] = float(df.iloc[idx_row]["ell_pooled"])
                snaps[f"{xt:.0e}"] = blk
            r["persistence_snapshots"] = snaps
            # Formal discrete model selection on the dilute pre-merging snapshot
            dil_xt = 1e-2 if "L128" in tag else 1e-1
            g_dil = dd[dd["x_target"] == dil_xt]
            s_dil = g_dil["size"].values; p_dil = g_dil["perim"].values
            if len(s_dil) >= 50:
                ms2_d = _discrete_dist_model_selection(s_dil, 2)
                bpl_st = _discrete_bpl_stereology(s_dil, p_dil, ms2_d["BrokenPL_exp"])
                dms_block = {
                    "x_target": dil_xt,
                    "s>=2": ms2_d,
                    "s>=6": _discrete_dist_model_selection(s_dil, 6),
                    "bpl_stereology": bpl_st,
                }
                if tag == "diag_L128_T0.017":
                    # Noiseless pure-inverse-log Sc(t) = c_S * [ln(tau/t)]^(-1.75) passed through exact discrete stereology
                    bpl_p = ms2_d["BrokenPL_exp"]
                    f1_c, abp_c, cp_c = bpl_st["f1"], bpl_st["alpha_bp"], bpl_st["c_p"]
                    sg_c = np.arange(2, 30000, dtype=float)
                    lw_base_c = np.where(sg_c <= bpl_p["s_break"],
                                         -bpl_p["tau1"] * np.log(sg_c / bpl_p["s_break"]),
                                         -bpl_p["tau2"] * np.log(sg_c / bpl_p["s_break"]))
                    u_ref_c = -math.log(snaps[f"{dil_xt:.0e}"]["true_t_over_tau"])
                    c_S_c = bpl_p["sc"] * (u_ref_c ** 1.75)
                    xs_c = np.geomspace(3e-4, 0.20, 32)
                    ells_c, gavs_c = [], []
                    for sc_v in c_S_c * ((-np.log(xs_c)) ** (-1.75)):
                        lwc = lw_base_c - sg_c / sc_v
                        wc = np.exp(lwc - np.max(lwc))
                        wc = (1.0 - f1_c) * wc / np.sum(wc)
                        Ac = f1_c + float(np.sum(wc * sg_c))
                        Pc = 4.0 * f1_c + float(np.sum(wc * cp_c * (sg_c ** abp_c)))
                        S32c = f1_c + float(np.sum(wc * (sg_c ** 1.5)))
                        ells_c.append(4.0 * Ac / Pc)
                        gavs_c.append(S32c / Ac)
                    dms_block["pure_invlog_stereology_control"] = {
                        "window": [3e-4, 0.20], "n": int(len(xs_c)), "inv_sigma": 1.75,
                        "ell_fit": fit_curve_models(xs_c, np.array(ells_c), a_floor=1.0),
                        "lc_gav_fit": fit_curve_models(xs_c, np.array(gavs_c), a_floor=0.0),
                    }
                r["dilute_dist_model_selection"] = dms_block
        out[tag] = r
    return out


def analyze_md():
    md_dir = os.path.join(DATA, "md")
    res = {}
    for path in sorted(glob.glob(os.path.join(md_dir, "*.csv"))):
        tag = os.path.basename(path)[:-4]
        df = pd.read_csv(path)
        c = df["cpsi"].values; ts = df["t"].values
        tau_psi = float("nan")
        for i in range(1, len(c)):
            if c[i - 1] >= math.exp(-1) and c[i] < math.exp(-1):
                f = (math.exp(-1) - c[i - 1]) / (c[i] - c[i - 1])
                tau_psi = float(math.exp(math.log(ts[i - 1]) + f * (math.log(ts[i]) - math.log(ts[i - 1]))))
                break
        cb_end = float(df["cb"].iloc[-1]); t_end = float(df["t"].iloc[-1])
        tau_cb_est = float(t_end / ((-math.log(max(cb_end, 1e-6)))**(1.0 / 0.6)))
        sub = df[df["phi_10"] >= 0.005]
        r = {"tau_psi": tau_psi, "tau_cb_est": tau_cb_est, "cb_end": cb_end, "t_end": t_end, "phi10_end": float(df["phi_10"].iloc[-1]), "fits": {}}
        if len(sub) >= 6:
            t = sub["t"].values
            x = np.minimum(t / tau_cb_est, 0.99)
            r["p1_10_range"] = [float(sub["p1_10"].max()), float(sub["p1_10"].min())]
            for col, af in [("ell_05", 0.5), ("ell_10", 1.0), ("ell_20", 2.0), ("ell_10_th07", 1.0), ("gav_lc", 0.0)]:
                if col not in sub.columns:
                    continue
                y = sub[col].values
                m = y > (af * 1.05 if af > 0 else 0.5)
                if m.sum() >= 6:
                    r["fits"][col] = fit_curve_models(x[m], y[m], a_floor=af)
            # Sensitivity of EPM fit to tau_cb extrapolation factor in [0.5, 1.0, 2.0, 4.0]
            sens = {}
            y10 = sub["ell_10"].values
            m10 = y10 > 1.05
            if m10.sum() >= 6:
                for fac in [0.5, 1.0, 2.0, 4.0]:
                    xf = np.minimum(t[m10] / (fac * tau_cb_est), 0.99)
                    ff = fit_curve_models(xf, y10[m10], a_floor=1.0)
                    if ff:
                        sens[str(fac)] = {"nu_epm": ff["nu_epm"], "rms_ef": ff["rms_ef"], "rms_pl": ff["rms_pl"]}
            r["tau_cb_sensitivity_ell10"] = sens
        res[tag] = r
    return res


def make_figures(pub, epm, md, dist_res, epm_diag=None):
    plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 8.5, "figure.dpi": 140})
    d = json.load(open(os.path.join(DATA, "published_scalliet2022.json")))
    Ts = [0.15, 0.125, 0.11, 0.095, 0.0853, 0.0775]

    # Fig 1: Scalliet 2022 T=0.095 model comparison + residual panel + cutoff sweep
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    x95, y95 = np.array(d["fig18"]["chord_mean"]["0.095"])[:, 0], np.array(d["fig18"]["chord_mean"]["0.095"])[:, 1]
    lx, ly, u = np.log(x95), np.log(y95), -np.log(x95)
    b_pl, a_pl = np.polyfit(lx, ly, 1)
    y_pl = np.exp(a_pl + b_pl * lx)
    a10 = np.mean(ly + np.log(u)); y_e10 = np.exp(a10 - np.log(u))
    sp = least_squares(lambda p: ly - np.log(1 + np.exp(p[0] + p[1] * lx)), [2, 0.38])
    y_pl1 = 1 + np.exp(sp.x[0] + sp.x[1] * lx)
    b_hb, a_hb = np.polyfit(lx, y95, 1); y_hb = np.maximum(a_hb + b_hb * lx, 0.1)

    ax = axes[0]
    ax.loglog(x95, y95, "ko", ms=4, label="Scalliet 2022 (T=0.095)")
    ax.loglog(x95, y_pl, "--", color="C3", lw=1.6, label=f"Power law z={1/b_pl:.2f}")
    ax.loglog(x95, y_e10, "-", color="C0", lw=1.6, label=r"EPM $[\ln(\tau_\alpha/t)]^{-1}$")
    ax.loglog(x95, y_pl1, "-.", color="C2", lw=1.6, label=f"1+PL z={1/sp.x[1]:.2f}")
    ax.loglog(x95, y_hb, ":", color="C4", lw=1.6, label="HB log")
    ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel(r"$\langle \ell \rangle$")
    ax.set_title("(a) T=0.095 chord length fits (3.24 dec)"); ax.legend(frameon=False)

    ax = axes[1]
    ax.semilogx(x95, ly - np.log(y_pl), "--", color="C3", lw=1.4, label="PL (rms=0.089)")
    ax.semilogx(x95, ly - np.log(y_e10), "-", color="C0", lw=1.6, label="EPM nu=1 (rms=0.019)")
    ax.semilogx(x95, ly - np.log(y_pl1), "-.", color="C2", lw=1.4, label="1+PL (rms=0.021)")
    ax.axhline(0, color="k", lw=0.6, alpha=0.5)
    ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel(r"$\Delta \ln \langle \ell \rangle$ (data - fit)")
    ax.set_title("(b) Log-residuals (PL vs EPM vs 1+PL)"); ax.legend(frameon=False)

    ax = axes[2]
    sw = pub["sweep_T0095"]
    xmaxs = [r["xmax"] for r in sw]
    ax.semilogx(xmaxs, [r["z_pl"] for r in sw], "s-", color="C3", label=r"Bare PL $z_{\rm eff}$")
    ax.semilogx(xmaxs, [r["z_pla"] for r in sw], "^-.", color="C2", label=r"1+PL $z$")
    ax.semilogx(xmaxs, [r["u0"] for r in sw], "--", color="C0", alpha=0.8, label=r"EPM pred $\ln(\tau_\alpha/t_{\rm mid})$")
    ax2 = ax.twinx()
    ax2.semilogx(xmaxs, [r["nu_epm"] for r in sw], "o-", color="C0", label=r"EPM $\nu_{\rm fit}$ (right)")
    ax2.set_ylim(0.5, 1.5); ax2.set_ylabel(r"Fitted $\nu$", color="C0")
    ax.set_xlabel(r"Upper cutoff $x_{\max} = t_{\max}/\tau_\alpha$")
    ax.set_ylabel(r"Effective exponent $z$")
    ax.set_title(r"(c) T=0.095 window-cutoff drift")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", frameon=False, fontsize=7.0)
    fig.tight_layout(); fig.savefig(os.path.join(FIGS, "fig1_scalliet_reanalysis.png")); plt.close(fig)

    # Fig 2: Prefactor A(T)*T anomaly & Theorem 1 distinguishability map
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    CTs = [pub["C_T_nu1"][str(T)] for T in Ts]
    ax.loglog(Ts, CTs, "ko-", ms=5, label=r"Fit $C_T$ ($\nu=1$)")
    tline = np.array([0.072, 0.16])
    ax.loglog(tline, 0.094 * tline**(-2.0), "--", color="C3", label=r"$\propto T^{-2.0}$ (obs)")
    ax.loglog(tline, 0.85 * tline**(-1.0), ":", color="C0", label=r"$\propto T^{-1.0}$ (Eq. 30 pred)")
    ax.set_xticks([0.08, 0.10, 0.12, 0.15])
    ax.set_xticklabels(["0.08", "0.10", "0.12", "0.15"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.invert_xaxis(); ax.set_xlabel("T"); ax.set_ylabel(r"$C_T$ in $\langle\ell\rangle = C_T[\ln(\tau_\alpha/t)]^{-1}$")
    ax.set_title(r"(a) Prefactor $C_T$ vs Eq. (30)"); ax.legend(frameon=False)

    ax = axes[1]
    u_cuts = sorted(float(k) for k in dist_res["D_min_5sig_nu09"].keys())
    for sig, col in [("0.005", "C0"), ("0.01", "C2"), ("0.02", "C1"), ("0.03", "C3")]:
        ax.plot(u_cuts, [dist_res["D_min_5sig_nu09"][str(u) if str(u) in dist_res["D_min_5sig_nu09"] else f"{u:.1f}"][sig] for u in u_cuts],
                "o-", color=col, ms=4, label=rf"bare PL, $\sigma={float(sig)*100:.1f}\%$")
    if "D_min_5sig_pl3_nu09" in dist_res:
        for sig, col in [("0.01", "C2"), ("0.02", "C1")]:
            ax.plot(u_cuts, [dist_res["D_min_5sig_pl3_nu09"][str(u) if str(u) in dist_res["D_min_5sig_pl3_nu09"] else f"{u:.1f}"][sig] for u in u_cuts],
                    "s--", color=col, ms=3.5, lw=1.4, label=rf"$a+c\,t^b$, $\sigma={float(sig)*100:.1f}\%$")
    # Plot Scalliet points
    ann_offs = {"0.11": (6, -6), "0.095": (-2, 7), "0.0853": (5, 4), "0.0775": (4, 4)}
    for T_str in ["0.11", "0.095", "0.0853", "0.0775"]:
        a = dist_res["scalliet_audit"][T_str]
        ax.scatter([a["u_cut"]], [a["D"]], marker="*", s=110, color="k", zorder=5)
        ax.annotate(f"T={T_str}", (a["u_cut"], a["D"]), textcoords="offset points", xytext=ann_offs[T_str], fontsize=7.5)
    ax.set_ylim(0.2, 10.7)
    ax.set_xlabel(r"$u_{\rm cut} = \ln(\tau_\alpha/t_{\max})$"); ax.set_ylabel(r"Min window $D_{\min}$ (decades)")
    ax.set_title(r"(b) 5$\sigma$ window: EPM($\nu$=0.9) vs PL / $a+ct^b$"); ax.legend(frameon=False, fontsize=6.7, loc="upper left")

    ax = axes[2]
    # Curvature c2 across T: Scalliet raw, Scalliet de-merged, EPM theory, HB theory
    Ts_c = [0.11, 0.095, 0.0853, 0.0775]
    c2_raw = [pub["indiv_raw"][str(T)]["c2"] for T in Ts_c]
    se_raw = [pub["indiv_raw"][str(T)]["se_c2"] for T in Ts_c]
    c2_dm = [pub["indiv_demerged"][str(T)]["c2"] for T in Ts_c]
    c2_epm = [pub["indiv_raw"][str(T)]["c2_epm10"] for T in Ts_c]
    ax.errorbar(Ts_c, c2_raw, yerr=se_raw, fmt="ko-", capsize=3, label="Scalliet raw")
    ax.plot(Ts_c, c2_dm, "s--", color="C2", label="Boolean de-merged")
    ax.plot(Ts_c, c2_epm, "^:", color="C0", label=r"EPM $+\nu/(2u_0^2)$")
    ax.axhline(0, color="C3", lw=1.0, ls="--", label="PL (0)")
    ax.invert_xaxis(); ax.set_xlabel("T"); ax.set_ylabel(r"$c_2 = \frac{1}{2} d^2\ln\langle\ell\rangle/d(\ln t)^2$")
    ax.set_title("(c) Curvature discriminant"); ax.legend(frameon=False, fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(FIGS, "fig2_scaling_and_bounds.png")); plt.close(fig)

    # Fig 3: 2D Thermal Elastoplastic Model (Theorem 2, offset-PL vs inverse-log comparison & cluster-size sensitivity)
    fig, axes = plt.subplots(2, 3, figsize=(15.2, 8.2))
    ax = axes[0, 0]
    for T, col in [("0.050", "C0"), ("0.030", "C1"), ("0.017", "C2"), ("0.014", "C3")]:
        df = pd.read_csv(os.path.join(DATA, "epm", f"ten_L64_T{T}.csv"))
        m = (df["phi"] >= 0.005) & (df["phi"] <= 0.25)
        ax.loglog(df.loc[m, "t_over_tau"], df.loc[m, "ell_pooled"], "o-", ms=3, color=col, label=f"T={T} <ell>")
        ax.loglog(df.loc[m, "t_over_tau"], df.loc[m, "lc_gav"], "--", lw=1.2, color=col, alpha=0.8)
    ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel(r"$\langle \ell \rangle$ (solid), $l_c^{\rm Gav}$ (dash)")
    ax.set_title("(a) Tensor EPM L=64 coarsening"); ax.legend(frameon=False, fontsize=7.8)

    ax = axes[0, 1]
    Ts_e = ["0.050", "0.040", "0.030", "0.022", "0.017", "0.014"]
    tv = [float(t) for t in Ts_e]
    nu_ell = [epm["runs"][f"ten_L64_T{t}"]["ell_raw"]["nu_epm"] for t in Ts_e]
    nu_gav = [epm["runs"][f"ten_L64_T{t}"]["lc_gav"]["nu_epm"] for t in Ts_e]
    ax.plot(tv, nu_ell, "o-", color="C0", lw=1.6, label=r"Chord $\langle\ell\rangle$ (cond. $\nu_{\rm chord}$)")
    ax.plot(tv, nu_gav, "s-", color="C3", lw=1.6, label=r"Cluster $l_c^{\rm Gav}$ (cond. $\nu_{\rm Gav}$)")
    ax.axhline(0.90, color="k", ls=":", lw=1.0, label=r"Tahaei $\nu=0.90$")
    ax.axhspan(0.18, 0.35, color="C0", alpha=0.14, label=r"Thm 2 finite-$S_c$ band ($\tilde\tau\in[1.45,1.95]$)")
    ax.invert_xaxis(); ax.set_xlabel("T"); ax.set_ylabel(r"Conditional inverse-log $\nu$ (zero-offset)")
    ax.set_ylim(0.10, 1.45)
    ax.set_title(r"(b) Conditional $\nu$ assuming inverse-log (ten $L=64$)")
    ax.legend(frameon=False, fontsize=7.3, loc="center left", bbox_to_anchor=(0.01, 0.48))

    ax = axes[0, 2]
    df14 = pd.read_csv(os.path.join(DATA, "epm", "ten_L64_T0.014.csv"))
    df32 = pd.read_csv(os.path.join(DATA, "epm", "ten_L32_T0.017.csv"))
    df17 = pd.read_csv(os.path.join(DATA, "epm", "ten_L64_T0.017.csv"))
    for df_, lbl, col, ls in [(df32, "L=32 T=0.017", "C1", "--"), (df17, "L=64 T=0.017", "C0", "-"), (df14, "L=64 T=0.014", "C3", "-.")]:
        m = (df_["phi"] >= 0.005) & (df_["phi"] <= 0.25)
        ax.loglog(df_.loc[m, "t_over_tau"], df_.loc[m, "ell_pooled"], ls, color=col, lw=1.5, label=lbl)
    ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel(r"$\langle \ell \rangle$")
    ax.set_title("(c) EPM FSS (L=32 vs L=64)"); ax.legend(frameon=False, fontsize=8.0)

    ax = axes[1, 0]
    dfs17 = pd.read_csv(os.path.join(DATA, "epm", "sca_L64_T0.017.csv"))
    ms17 = (dfs17["phi"] >= 0.005) & (dfs17["phi"] <= 0.25) & (dfs17["n_hit"] >= 3)
    xs17 = dfs17.loc[ms17, "t_over_tau"].values
    ys17 = dfs17.loc[ms17, "ell_pooled"].values
    fs17 = epm["runs"]["sca_L64_T0.017"]["ell_raw"]
    us17 = -np.log(xs17)
    y_e2 = fs17["C_epm"] * (us17 ** (-fs17["nu_epm"]))
    y_p3 = fs17["pl3_a"] + fs17["pl3_c"] * (xs17 ** fs17["pl3_b"])
    y_e3 = fs17["epm3_a"] + fs17["epm3_C"] * (us17 ** (-fs17["epm3_nu"]))
    sp17 = least_squares(lambda p: np.log(ys17) - np.log(1.0 + np.exp(p[0] + p[1] * np.log(xs17))), [0.0, 0.3], bounds=([-15, 0.005], [15, 4.0]))
    y_p1 = 1.0 + np.exp(sp17.x[0] + sp17.x[1] * np.log(xs17))
    ax.loglog(xs17, ys17, "ko", ms=3.5, label=r"sca $L=64, T=0.017$ $\langle\ell\rangle$")
    ax.loglog(xs17, y_p3, "-", color="C2", lw=1.8, label=rf"$a+c t^b$ ($a={fs17['pl3_a']:.2f}$, rms={fs17['rms_pl3']:.4f})")
    ax.loglog(xs17, y_e3, ":", color="C4", lw=1.6, label=rf"$a+C[\ln]^{{-\nu}}$ (rms={fs17['rms_epm3']:.4f})")
    ax.loglog(xs17, y_e2, "--", color="C0", lw=1.4, label=rf"EPM2 (rms={fs17['rms_ef']:.4f})")
    ax.loglog(xs17, y_p1, "-.", color="C3", lw=1.2, label=rf"$1+\mathrm{{PL}}$ (rms={fs17['rms_pla']:.4f})")
    ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel(r"$\langle \ell \rangle$")
    ax.set_title(r"(d) Offset PL vs inverse-log (sca $L=64, T=0.017$)")
    ax.legend(frameon=False, fontsize=7.0, loc="upper left")

    ax = axes[1, 1]
    order_tags = [
        "ten_L64_T0.050", "ten_L64_T0.040", "ten_L64_T0.030", "ten_L64_T0.022", "ten_L64_T0.017", "ten_L64_T0.014",
        "ten_L32_T0.030", "ten_L32_T0.017",
        "sca_L64_T0.040", "sca_L64_T0.030", "sca_L64_T0.022", "sca_L64_T0.017",
    ]
    short_lbl = ["t64 .05", "t64 .04", "t64 .03", "t64 .022", "t64 .017", "t64 .014",
                 "t32 .03", "t32 .017", "s64 .04", "s64 .03", "s64 .022", "s64 .017"]
    db_ell = [epm["runs"][k]["ell_raw"]["dbic_pl3_minus_ef"] for k in order_tags]
    db_gav = [epm["runs"][k]["lc_gav"]["dbic_pl3_minus_ef"] for k in order_tags]
    y_idx = np.arange(len(order_tags))
    h_bar = 0.38
    ax.barh(y_idx - h_bar / 2, db_ell, height=h_bar, color="C0", alpha=0.88, label=r"$\langle\ell\rangle$ (10/12 $< 0$)")
    ax.barh(y_idx + h_bar / 2, db_gav, height=h_bar, color="C3", alpha=0.82, label=r"$l_c^{\rm Gav}$ (11/12 $< 0$)")
    ax.axvline(0.0, color="k", lw=1.0, ls="--")
    ax.set_yticks(y_idx); ax.set_yticklabels(short_lbl, fontsize=7.5)
    ax.set_ylim(len(order_tags) + 1.1, -0.7)
    ax.set_xlabel(r"$\Delta\mathrm{BIC} = \mathrm{BIC}(a+c t^b) - \mathrm{BIC}(\mathrm{EPM2})$")
    ax.set_title(r"(e) $a+c t^b$ beats EPM2 (<0 favors $a+c t^b$)")
    ax.legend(frameon=False, fontsize=7.4, ncol=2, loc="lower center")

    ax = axes[1, 2]
    smins = [2, 4, 6, 10]
    for tag, col, mk, lbl in [("ten_L64_T0.017", "C0", "o", "ten T=0.017"),
                              ("ten_L64_T0.014", "C3", "s", "ten T=0.014"),
                              ("sca_L64_T0.017", "C2", "^", "sca T=0.017")]:
        sens_p = epm["runs"][tag]["cluster_tau_sensitivity"]["pooled"]["by_smin"]
        sens_1 = epm["runs"][tag]["cluster_tau_sensitivity"]["x_1e-1"]["by_smin"]
        ax.plot(smins, [sens_p[str(sm)]["tau_zeta_mle"] for sm in smins], f"{mk}-", color=col, lw=1.4,
                label=f"{lbl}: Zeta MLE (pooled)")
        ax.plot(smins, [sens_1[str(sm)]["tau_pl_exp"] for sm in smins], f"{mk}--", color=col, lw=1.3, alpha=0.8,
                label=f"{lbl}: PL+exp MLE ($x=10^{{-1}}$)")
    ax.axhline(1.77, color="k", ls=":", lw=1.2, label=r"Regime I/II boundary $1+\alpha_{\rm bp}\approx 1.77$")
    ax.axhline(2.00, color="gray", ls="-.", lw=1.0, label=r"Regime II/III boundary $\tilde\tau=2$")
    ax.set_xticks(smins); ax.set_xlabel(r"Lower cluster-size limit $s_{\min}$")
    ax.set_ylabel(r"Fitted persistence cluster exponent $\tilde\tau$")
    ax.set_ylim(0.82, 2.28)
    ax.set_title(r"(f) Cluster $\tilde\tau$ sensitivity (cutoff & $s_{\min}$)")
    ax.legend(frameon=False, fontsize=6.4, ncol=2, loc="lower left")
    fig.tight_layout(); fig.savefig(os.path.join(FIGS, "fig3_epm_stereology.png")); plt.close(fig)

    # Fig 4: Our 2D polydisperse soft-sphere MD multi-grid & FSS check
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    for tag, lbl, col in [("md_N2000_T0.125", "N=2000 T=0.125", "C0"),
                          ("md_N4000_T0.125", "N=4000 T=0.125", "C1"),
                          ("md_N2000_T0.115", "N=2000 T=0.115", "C2"),
                          ("md_N4000_T0.115", "N=4000 T=0.115", "C3"),
                          ("md_N2000_T0.110", "N=2000 T=0.110", "C4"),
                          ("md_N2000_T0.105", "N=2000 T=0.105", "C5")]:
        p = os.path.join(DATA, "md", f"{tag}.csv")
        if not os.path.exists(p):
            continue
        df = pd.read_csv(p)
        m = df["phi_10"] >= 0.005
        ax.loglog(df.loc[m, "t"], df.loc[m, "ell_10"], "o-", ms=3, color=col, label=lbl)
    ax.set_xlabel("t (LJ units)"); ax.set_ylabel(r"$\langle \ell \rangle$ ($a=1.0, th=0.5$)")
    ax.set_title("(a) New 2D MD chord lengths & FSS"); ax.legend(frameon=False, fontsize=7.5)

    ax = axes[1]
    pick = "md_N4000_T0.115" if os.path.exists(os.path.join(DATA, "md", "md_N4000_T0.115.csv")) else "md_N2000_T0.115"
    dfp = pd.read_csv(os.path.join(DATA, "md", f"{pick}.csv"))
    mp = dfp["phi_10"] >= 0.005
    ax.loglog(dfp.loc[mp, "t"], dfp.loc[mp, "ell_05"], "o-", ms=3, label="a=0.5, th=0.5")
    ax.loglog(dfp.loc[mp, "t"], dfp.loc[mp, "ell_10"], "s-", ms=3, label="a=1.0, th=0.5")
    ax.loglog(dfp.loc[mp, "t"], dfp.loc[mp, "ell_20"], "^-", ms=3, label="a=2.0, th=0.5")
    ax.loglog(dfp.loc[mp, "t"], dfp.loc[mp, "ell_10_th07"], "d--", ms=3, label="a=1.0, th=0.7")
    ax.set_xlabel("t (LJ units)"); ax.set_ylabel(r"$\langle \ell \rangle_a$")
    ax.set_title(f"(b) Grid/threshold test ({pick})"); ax.legend(frameon=False, fontsize=7.5)

    ax = axes[2]
    # Compare P(1) vs phi between compact MD and rough EPM!
    for tag, lbl, col, mk in [("md_N2000_T0.125", "MD T=0.125", "C0", "o"),
                              ("md_N2000_T0.115", "MD T=0.115", "C2", "s"),
                              ("md_N2000_T0.110", "MD T=0.110", "C4", "^")]:
        p = os.path.join(DATA, "md", f"{tag}.csv")
        if os.path.exists(p):
            dfm = pd.read_csv(p); mm = (dfm["phi_10"] >= 0.01) & (dfm["phi_10"] <= 0.25)
            ax.plot(dfm.loc[mm, "phi_10"], dfm.loc[mm, "p1_10"], f"{mk}-", color=col, ms=4, label=lbl)
    dfe = pd.read_csv(os.path.join(DATA, "epm", "ten_L64_T0.014.csv"))
    me = (dfe["phi"] >= 0.01) & (dfe["phi"] <= 0.25)
    ax.plot(dfe.loc[me, "phi"], dfe.loc[me, "p1"], "d--", color="k", ms=3.5, label="EPM tensor T=0.014")
    ax.set_xlabel(r"Mobile fraction $\phi$"); ax.set_ylabel(r"Fraction of length-1 chords $P(1)$")
    ax.set_title("(c) Compact MD vs rough EPM domains"); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(FIGS, "fig4_md2d_multigrid.png")); plt.close(fig)

    # Fig 5: Supplementary EPM diagnostics (de-biased pooled ell_exp, Eshelby fragmentation, L=128 broken PL)
    if epm_diag and "diag_L128_T0.017" in epm_diag and "diag_L64_T0.017" in epm_diag:
        fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
        diag_dir = os.path.join(DATA, "epm_diag")

        ax = axes[0]
        df64 = pd.read_csv(os.path.join(diag_dir, "diag_L64_T0.017_ts.csv"))
        df128 = pd.read_csv(os.path.join(diag_dir, "diag_L128_T0.017_ts.csv"))
        m64 = (df64["phi"] >= 0.005) & (df64["phi"] <= 0.25) & (df64["n_hit"] >= 3)
        m128 = (df128["phi"] >= 0.005) & (df128["phi"] <= 0.25) & (df128["n_hit"] >= 3)
        ax.loglog(df64.loc[m64, "t_over_tau"], df64.loc[m64, "ell_exp_snap"], "o--", ms=3, color="C3",
                  label=r"$L=64$ snap $\ell_{\rm exp}$ (16.7% zero, cond. $\nu=0.86$)")
        ax.loglog(df64.loc[m64, "t_over_tau"], df64.loc[m64, "ell_exp_pool"], "s-", ms=3, color="C0",
                  label=r"$L=64$ pool $\ell_{\rm exp}$ (cond. $\nu=0.48$)")
        ax.loglog(df128.loc[m128, "t_over_tau"], df128.loc[m128, "ell_exp_pool"], "^-", ms=3.5, color="C2",
                  label=r"$L=128$ pool $\ell_{\rm exp}$ (cond. $\nu=0.43$)")
        ax.loglog(df128.loc[m128, "t_over_tau"], df128.loc[m128, "lc_gav"], "k:", lw=1.6,
                  label=r"$L=128$ $l_c^{\rm Gav}$ (cond. $\nu=1.30$)")
        ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel("Length scale (lattice units)")
        ax.set_title(r"(a) De-biased pooled $\ell_{\rm exp}$ ($T=0.017$)")
        ax.legend(frameon=False, fontsize=7.2, loc="upper left")

        ax = axes[1]
        bins_f = ["1-1", "2-5", "6-15", "16-40"]
        x_pos = np.arange(len(bins_f))
        for dtag, col, mk, lbl in [("diag_L64_T0.017", "C0", "o", "L=64 T=0.017"),
                                   ("diag_L128_T0.022", "C1", "s", "L=128 T=0.022"),
                                   ("diag_L128_T0.017", "C3", "^", "L=128 T=0.017")]:
            bf = epm_diag[dtag]["avalanche_fragmentation"]["bins"]
            ys = [bf[b]["mean_n_comp"] for b in bins_f]
            ax.plot(x_pos, ys, f"{mk}-", color=col, lw=1.6, ms=5, label=lbl)
        ax.set_xticks(x_pos); ax.set_xticklabels(bins_f)
        ax.set_xlabel(r"Mechanical cascade area $S_{\rm area}$")
        ax.set_ylabel(r"Mean 4-connected fragments $\langle n_{\rm comp} \rangle$")
        ax.set_title("(b) Eshelby cascade fragmentation")
        ax.legend(frameon=False, fontsize=8, loc="upper left")

        ax = axes[2]
        dd128 = pd.read_csv(os.path.join(diag_dir, "diag_L128_T0.017_dist.csv"))
        s128 = dd128[dd128["x_target"] == 1e-2]["size"].values
        s128_ge2 = s128[s128 >= 2]
        edges = [1.5]; cur = 2.0
        while edges[-1] < s128_ge2.max() + 0.5:
            nxt = max(cur * 1.45, math.floor(edges[-1] + 0.5) + 1.0)
            edges.append(math.floor(nxt) - 0.5); cur = nxt
        edges = np.array(edges); cnts, _ = np.histogram(s128_ge2, bins=edges); w = np.diff(edges)
        ctr = np.sqrt(np.ceil(edges[:-1]) * np.floor(edges[1:]))
        mp = cnts >= 1
        pdf_emp = cnts[mp] / (w[mp] * len(s128_ge2))
        ax.loglog(ctr[mp], pdf_emp, "ko", ms=4, label=r"$L=128, T=0.017$ ($t/\tau_\alpha=0.068$)")
        # Plot pure PL vs BrokenPL+exp curves from model selection
        ms_d = epm_diag["diag_L128_T0.017"]["dilute_dist_model_selection"]["s>=2"]
        sg = np.geomspace(2.0, float(s128_ge2.max()), 300)
        t_pl = ms_d["PL"]["tau"]
        p_pl = (sg ** (-t_pl)) / float(special.zeta(t_pl, 2))
        bpl = ms_d["BrokenPL_exp"]
        s_int = np.arange(2, 30000, dtype=float)
        w_bpl_int = np.where(s_int <= bpl["s_break"], (s_int / bpl["s_break"]) ** (-bpl["tau1"]),
                             (s_int / bpl["s_break"]) ** (-bpl["tau2"])) * np.exp(-s_int / bpl["sc"])
        Z_bpl = float(np.sum(w_bpl_int))
        p_bpl = np.where(sg <= bpl["s_break"], (sg / bpl["s_break"]) ** (-bpl["tau1"]),
                         (sg / bpl["s_break"]) ** (-bpl["tau2"])) * np.exp(-sg / bpl["sc"]) / Z_bpl
        ax.loglog(sg, p_pl, "--", color="C3", lw=1.4, label=rf"Pure PL $\tilde\tau={t_pl:.2f}$ ($\Delta\mathrm{{BIC}}=+{ms_d['PL']['dbic_vs_best']:.1f}$)")
        ax.loglog(sg, p_bpl, "-", color="C0", lw=1.8,
                  label=rf"BrokenPL+exp ($\tilde\tau_1={bpl['tau1']:.2f}\to\tilde\tau_2={bpl['tau2']:.2f}, s_b={bpl['s_break']:.1f}$)")
        ax.set_xlabel(r"Persistence cluster size $s$"); ax.set_ylabel(r"$P_{\rm pers}(s \mid s \geq 2)$")
        ax.set_title(r"(c) Curved $P_{\rm pers}(s)$ at $L=128$")
        ax.legend(frameon=False, fontsize=7.0, loc="lower left")
        fig.tight_layout(); fig.savefig(os.path.join(FIGS, "fig5_epm_diagnostics.png")); plt.close(fig)


def main():
    pub = analyze_published()
    epm = analyze_epm()
    epm_diag = analyze_epm_diag()
    md = analyze_md()
    dist_res = json.load(open(os.path.join(DATA, "distinguishability_results.json")))
    make_figures(pub, epm, md, dist_res, epm_diag=epm_diag)
    summary = {"published": pub, "epm": epm, "epm_diag": epm_diag, "md": md}
    json.dump(summary, open(os.path.join(DATA, "results_summary.json"), "w"), indent=2)
    print("=== SUMMARY ===")
    print(f"Published T=0.095: c2={pub['indiv_raw']['0.095']['c2']:+.5f}±{pub['indiv_raw']['0.095']['se_c2']:.5f}, "
          f"PL rms={pub['indiv_raw']['0.095']['rms_pl']:.4f} vs EPM-1.0={pub['indiv_raw']['0.095']['rms_e10']:.4f} "
          f"(dBIC={pub['indiv_raw']['0.095']['bic_e10']-pub['indiv_raw']['0.095']['bic_pl']:+.2f}) vs PL+1={pub['indiv_raw']['0.095']['rms_pla']:.4f}")
    print(f"Joint 4-T (N={pub['joint_N']}): nu={pub['joint']['J3d_CT_umnu']['nu']:.3f} (95% CI {pub['joint_nu_95CI']}), "
          f"alpha_T(nu=1, low4)={pub['alpha_CT_nu1_low4']:.3f}, alpha_T(nu=0.9, low4)={pub['alpha_CT_nu09_low4']:.3f}")
    print(f"EPM tensor scaling (L=64): gamma={epm['scaling']['ten']['gamma']:.3f}, E_c={epm['scaling']['ten']['E_c']:.4f}, x_c={epm['scaling']['ten']['x_c']:.4f}")
    aud = epm["audit_summary"]
    print(f"EPM chord <ell> EPM2 beats PL: {aud['ell_epm_beats_pl_count']}/{aud['n_runs']}; "
          f"beats 1+PL: {aud['ell_epm_beats_pla_count']}/{aud['n_runs']}; "
          f"a+c*t^b (PL3) beats EPM2 (BIC): {aud['ell_pl3_beats_epm2_bic_count']}/{aud['n_runs']} "
          f"(PL3 beats EPM3: {aud['ell_pl3_beats_epm3_bic_count']}/{aud['n_runs']})")
    print(f"EPM lc_gav EPM2 beats PL: {aud['lc_gav_epm_beats_pl_count']}/{aud['n_runs']}; "
          f"a+c*t^b (PL3) beats EPM2 (BIC): {aud['lc_gav_pl3_beats_epm2_bic_count']}/{aud['n_runs']} "
          f"(EPM3 beats PL3: {aud['lc_gav_epm3_beats_pl3_bic_count']}/{aud['n_runs']}); "
          f"d(ln lc_gav)/d(ln <ell>)={aud['dln_gav_dln_ell_range_all12'][0]:.2f}..{aud['dln_gav_dln_ell_range_all12'][1]:.2f}")
    print(f"EPM ell_exp PL beats EPM: {aud['ell_exp_pl_beats_epm_count']}/{aud['n_runs']} (neg c2: {aud['ell_exp_neg_c2_count']}/{aud['n_runs']}, nu={aud['ell_exp_nu_range'][0]:.2f}..{aud['ell_exp_nu_range'][1]:.2f})")
    for tag in ["ten_L64_T0.017", "ten_L64_T0.014", "sca_L64_T0.017"]:
        s6p = epm["runs"][tag]["cluster_tau_sensitivity"]["pooled"]["by_smin"]["6"]
        s61 = epm["runs"][tag]["cluster_tau_sensitivity"]["x_1e-1"]["by_smin"]["6"]
        print(f"Cluster tau (s>=6) {tag}: pooled ZetaMLE={s6p['tau_zeta_mle']:.2f} LB1.5={s6p['tau_lb_b15_c1']:.2f} LB2.0={s6p['tau_lb_b20_c1']:.2f} PL+exp={s6p['tau_pl_exp']:.2f} | x=1e-1 PL+exp={s61['tau_pl_exp']:.2f} LB1.5(c>=5)={s61['tau_lb_b15_c5']:.2f}")
    if epm_diag:
        for dtag, dr in sorted(epm_diag.items()):
            f_el = dr["fits"]["ell_pooled"]; f_gv = dr["fits"]["lc_gav"]
            f_es = dr["fits"]["ell_exp_snap"]; f_ep = dr["fits"]["ell_exp_pool"]
            print(f"EPM diag {dtag}: cond nu_chord={f_el['nu_epm']:.2f} (EPM2 {f_el['rms_ef']:.4f} vs PL3 {f_el['rms_pl3']:.4f} dBIC={f_el['dbic_pl3_minus_ef']:+.2f} vs EPM3 {f_el['rms_epm3']:.4f}), "
                  f"cond nu_gav={f_gv['nu_epm']:.2f} (EPM2 {f_gv['rms_ef']:.4f} vs PL3 {f_gv['rms_pl3']:.4f} dBIC={f_gv['dbic_pl3_minus_ef']:+.2f}), "
                  f"dlnG/dlnE={dr['dln_gav_dln_ell']:.2f}, ell_exp_snap nu={f_es['nu_epm']:.2f} vs pool nu={f_ep['nu_epm']:.2f} (zero={dr['frac_zero_eexp']*100:.1f}%)")
    print(f"MD datasets analyzed: {list(md.keys())}")
    print("Saved data/results_summary.json and figures/fig1..fig5.png")


if __name__ == "__main__":
    main()
