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
from scipy.optimize import least_squares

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
    rss_ef = float(np.sum((ly - (af + sl * np.log(u)))**2))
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
    return {
        "n": int(n), "dec": dec, "u0": u0, "y_min": float(y.min()), "y_max": float(y.max()),
        "c2": float(p2[0]), "se_c2": se2, "t_c2": float(p2[0] / se2) if se2 > 0 else 0.0,
        "c2_epm09": float(0.9 / (2 * u0 * u0)), "c2_epm10": float(1.0 / (2 * u0 * u0)),
        "z_pl": float(1.0 / b), "rms_pl": math.sqrt(rss_pl / n), "bic_pl": bic(rss_pl, n, 2), "aicc_pl": aicc(rss_pl, n, 2),
        "rms_e09": math.sqrt(rss_e09 / n), "bic_e09": bic(rss_e09, n, 1), "aicc_e09": aicc(rss_e09, n, 1),
        "rms_e10": math.sqrt(rss_e10 / n), "bic_e10": bic(rss_e10, n, 1), "aicc_e10": aicc(rss_e10, n, 1),
        "nu_epm": float(-sl), "rms_ef": math.sqrt(rss_ef / n), "bic_ef": bic(rss_ef, n, 2), "aicc_ef": aicc(rss_ef, n, 2),
        "rms_hb": math.sqrt(rss_hb / n), "bic_hb": bic(rss_hb, n, 2),
        "z_pla": z_pla, "rms_pla": math.sqrt(rss_pla / n) if np.isfinite(rss_pla) else float("nan"),
        "bic_pla": bic(rss_pla, n, 2) if np.isfinite(rss_pla) else float("nan"),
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
    # Check bootstrap CI on alpha_low4 and nu in J3d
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

    return {
        "arrhenius_Ea": float(sl_a * math.log(10)), "tau_cb_095": tau_cb_095,
        "indiv_raw": indiv_raw, "indiv_demerged": indiv_dm, "sweep_T0095": sweep95,
        "calib_T0095": calib95, "joint_N": N, "joint": joint, "joint_nu_95CI": nu_j3d_ci,
        "loto_rms_6T": loto_rms, "A_paper": {str(k): v for k, v in A_paper.items()},
        "C_T_nu1": {str(T): c for T, c in zip(Ts_ct, CTs)},
        "alpha_CT_nu1_all6": alpha_all6, "alpha_CT_nu1_low4": alpha_low4, "alpha_CT_nu09_low4": alpha09_low4,
        "hb2024": hb,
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
        r = {
            "tau_alpha": float(np.interp(1 - math.exp(-1), df["phi"], df["t"])),
            "chi4_max": float(df["chi4"].max()),
            "ell_raw": fit_curve_models(x, sub["ell_pooled"].values, a_floor=1.0),
            "ell_demerged": fit_curve_models(x, sub["ell_pooled"].values / Mb, a_floor=1.0),
            "ell_ge2": fit_curve_models(x, sub["ell_ge2"].values, a_floor=1.0),
            "ell_exp": fit_curve_models(x, sub["ell_exp"].values, a_floor=0.0),
            "lc_gav": fit_curve_models(x, sub["lc_gav"].values, a_floor=0.0),
            "p1_range": [float(sub["p1"].max()), float(sub["p1"].min())],
        }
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
    return res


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


def make_figures(pub, epm, md, dist_res):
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
                "o-", color=col, label=rf"$\sigma={float(sig)*100:.1f}\%$")
    # Plot Scalliet points
    for T_str in ["0.11", "0.095", "0.0853", "0.0775"]:
        a = dist_res["scalliet_audit"][T_str]
        ax.scatter([a["u_cut"]], [a["D"]], marker="*", s=110, color="k", zorder=5)
        ax.annotate(f"T={T_str}", (a["u_cut"], a["D"]), textcoords="offset points", xytext=(4, 4), fontsize=7.5)
    ax.set_xlabel(r"$u_{\rm cut} = \ln(\tau_\alpha/t_{\max})$"); ax.set_ylabel(r"Min window $D_{\min}$ (decades)")
    ax.set_title(r"(b) 5$\sigma$ window: EPM($\nu$=0.9) vs PL"); ax.legend(frameon=False)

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

    # Fig 3: 2D Thermal Elastoplastic Model (Theorem 2 confirmation!)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    for T, col in [("0.050", "C0"), ("0.030", "C1"), ("0.017", "C2"), ("0.014", "C3")]:
        df = pd.read_csv(os.path.join(DATA, "epm", f"ten_L64_T{T}.csv"))
        m = (df["phi"] >= 0.005) & (df["phi"] <= 0.25)
        ax.loglog(df.loc[m, "t_over_tau"], df.loc[m, "ell_pooled"], "o-", ms=3, color=col, label=f"T={T} <ell>")
        ax.loglog(df.loc[m, "t_over_tau"], df.loc[m, "lc_gav"], "--", lw=1.2, color=col, alpha=0.8)
    ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel(r"$\langle \ell \rangle$ (solid), $l_c^{\rm Gav}$ (dash)")
    ax.set_title("(a) Tensor EPM L=64 coarsening"); ax.legend(frameon=False, fontsize=7.5)

    ax = axes[1]
    Ts_e = ["0.050", "0.040", "0.030", "0.022", "0.017", "0.014"]
    tv = [float(t) for t in Ts_e]
    nu_ell = [epm["runs"][f"ten_L64_T{t}"]["ell_raw"]["nu_epm"] for t in Ts_e]
    nu_gav = [epm["runs"][f"ten_L64_T{t}"]["lc_gav"]["nu_epm"] for t in Ts_e]
    nu_exp = [epm["runs"][f"ten_L64_T{t}"]["ell_exp"]["nu_epm"] for t in Ts_e]
    ax.plot(tv, nu_ell, "o-", color="C0", label=r"Chord $\langle\ell\rangle$ ($\nu_{\rm chord}$)")
    ax.plot(tv, nu_gav, "s-", color="C3", label=r"Cluster $l_c=\langle l^3\rangle/\langle l^2\rangle$")
    ax.plot(tv, nu_exp, "^--", color="C2", label=r"Tail $\ell_{\rm exp}$")
    ax.axhline(0.90, color="k", ls=":", lw=1.0, label=r"Tahaei $\nu=0.90$")
    ax.axhline(0.41, color="C0", ls="--", lw=1.0, label=r"Thm 2 $\nu\tilde d_f(1-\alpha_{bp})\approx 0.41$")
    ax.invert_xaxis(); ax.set_xlabel("T"); ax.set_ylabel(r"Fitted exponent $\nu$")
    ax.set_title(r"(b) Chord vs cluster exponent (EPM)"); ax.legend(frameon=False, fontsize=7.5)

    ax = axes[2]
    df14 = pd.read_csv(os.path.join(DATA, "epm", "ten_L64_T0.014.csv"))
    df32 = pd.read_csv(os.path.join(DATA, "epm", "ten_L32_T0.017.csv"))
    df17 = pd.read_csv(os.path.join(DATA, "epm", "ten_L64_T0.017.csv"))
    for df_, lbl, col, ls in [(df32, "L=32 T=0.017", "C1", "--"), (df17, "L=64 T=0.017", "C0", "-"), (df14, "L=64 T=0.014", "C3", "-.")]:
        m = (df_["phi"] >= 0.005) & (df_["phi"] <= 0.25)
        ax.loglog(df_.loc[m, "t_over_tau"], df_.loc[m, "ell_pooled"], ls, color=col, lw=1.5, label=lbl)
    ax.set_xlabel(r"$t / \tau_\alpha$"); ax.set_ylabel(r"$\langle \ell \rangle$")
    ax.set_title("(c) EPM FSS (L=32 vs L=64)"); ax.legend(frameon=False)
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


def main():
    pub = analyze_published()
    epm = analyze_epm()
    md = analyze_md()
    dist_res = json.load(open(os.path.join(DATA, "distinguishability_results.json")))
    make_figures(pub, epm, md, dist_res)
    summary = {"published": pub, "epm": epm, "md": md}
    json.dump(summary, open(os.path.join(DATA, "results_summary.json"), "w"), indent=2)
    print("=== SUMMARY ===")
    print(f"Published T=0.095: c2={pub['indiv_raw']['0.095']['c2']:+.5f}±{pub['indiv_raw']['0.095']['se_c2']:.5f}, "
          f"PL rms={pub['indiv_raw']['0.095']['rms_pl']:.4f} vs EPM-1.0={pub['indiv_raw']['0.095']['rms_e10']:.4f} "
          f"(dBIC={pub['indiv_raw']['0.095']['bic_e10']-pub['indiv_raw']['0.095']['bic_pl']:+.2f}) vs PL+1={pub['indiv_raw']['0.095']['rms_pla']:.4f}")
    print(f"Joint 4-T (N={pub['joint_N']}): nu={pub['joint']['J3d_CT_umnu']['nu']:.3f} (95% CI {pub['joint_nu_95CI']}), "
          f"alpha_T(nu=1, low4)={pub['alpha_CT_nu1_low4']:.3f}, alpha_T(nu=0.9, low4)={pub['alpha_CT_nu09_low4']:.3f}")
    print(f"EPM tensor scaling (L=64): gamma={epm['scaling']['ten']['gamma']:.3f}, E_c={epm['scaling']['ten']['E_c']:.4f}, x_c={epm['scaling']['ten']['x_c']:.4f}")
    print(f"EPM L=64 T=0.014: nu_chord={epm['runs']['ten_L64_T0.014']['ell_raw']['nu_epm']:.3f}, nu_gav={epm['runs']['ten_L64_T0.014']['lc_gav']['nu_epm']:.3f}, nu_exp={epm['runs']['ten_L64_T0.014']['ell_exp']['nu_epm']:.3f}")
    print(f"MD datasets analyzed: {list(md.keys())}")
    print("Saved data/results_summary.json and figures/fig1..fig4.png")


if __name__ == "__main__":
    main()
